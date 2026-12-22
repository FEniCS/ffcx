# Copyright (C) 2026 Jørgen S. Dokken and Paul T. Kühner
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Code generation for the sub-kernels a kernel calls.

A sub-kernel is generated ahead of the kernels that call it, in the same file,
see `ffcx.analysis.analyze_ufl_objects`. Integral and expression kernels call
their sub-kernels before anything that reads what they build:

- A proxy coefficient takes the place of an interpolation of an expression. Each
  sub-element of the target element, or the target element itself if it is not
  mixed, has a sub-kernel that evaluates the components of the expression that
  it takes at its own interpolation points. Its degrees of freedom are its
  interpolation matrix applied to the values the sub-kernel writes.
- An interpolation of an expression that is only linear in an argument has its
  element table built for each cell, by contracting the values its sub-kernel
  writes for each degree of freedom of the argument with the target element
  table.
"""

from __future__ import annotations

import typing

import basix.ufl
import numpy as np
import ufl

import ffcx.codegeneration.lnodes as L
from ffcx.analysis import ProxyBlock

if typing.TYPE_CHECKING:
    from ffcx.codegeneration.backend import FFCXBackend
    from ffcx.ir.elementtables import InterpolatedTableT
    from ffcx.ir.representation import SubKernelIR


def generate_sub_kernels(
    sub_kernels: list[SubKernelIR],
    backend: FFCXBackend,
    interpolated_tables: dict[str, InterpolatedTableT],
) -> list[L.LNode]:
    """Generate the calls to the sub-kernels of a kernel, and what they build.

    Args:
        sub_kernels: The sub-kernels the kernel calls.
        backend: The backend of the kernel.
        interpolated_tables: The element tables built for each cell, by name.

    Returns:
        Code to place before anything that reads a proxy coefficient or an
        element table built for each cell.
    """
    proxies: list[SubKernelIR] = []
    tables: list[SubKernelIR] = []
    for kernel in sub_kernels:
        if isinstance(kernel.target, ProxyBlock):
            proxies.append(kernel)
        else:
            tables.append(kernel)
    return _proxy_coefficients(proxies, backend) + _interpolated_tables(
        tables, backend, interpolated_tables
    )


def _call_kernel(
    kernel: SubKernelIR, label: str, backend: FFCXBackend, side: int = 0
) -> tuple[L.Symbol, list[L.Declaration], list[L.LNode]]:
    """Call a sub-kernel.

    The coefficients and constants that the kernel reads are packed into arrays
    of their own, in the order that the kernel reads them.

    Args:
        kernel: The kernel to call.
        label: Prefix of the names of the arrays declared.
        backend: The backend of the calling kernel.
        side: The cell to evaluate on, 0 or, on an interior facet, 1 for the
            cell restricted to '-'.

    Returns:
        The array the kernel writes, ``[point][component][dof]...``, and the
        declarations and statements that fill it.
    """
    symbols = backend.symbols
    index = L.Symbol("ai", dtype=L.DataType.INT)
    declarations: list[L.Declaration] = []
    statements: list[L.LNode] = []

    def pack(name: str, source: L.Symbol, blocks: list[tuple[int, int]]) -> L.Symbol:
        """Copy blocks ``(offset, size)`` of ``source`` one after the other."""
        array = L.Symbol(name, dtype=L.DataType.SCALAR)
        size = sum(size for _, size in blocks)
        # A zero length array is not valid C, and is never read
        declarations.append(L.ArrayDecl(array, sizes=max(size, 1), values=None if size else [0.0]))
        position = 0
        for offset, size in blocks:
            copy = L.Assign(array[position + index], source[offset + index])
            statements.append(L.ForRange(index, 0, size, [copy]))
            position += size
        return array

    coefficients = pack(
        f"{label}_w",
        symbols.coefficients,
        [
            (symbols.coefficient_offsets[c] + side * c.ufl_element().dim, c.ufl_element().dim)
            for c in kernel.coefficients
        ],
    )
    constants = pack(
        f"{label}_c",
        symbols.constants,
        [
            (symbols.original_constant_offsets[c], int(np.prod(c.ufl_shape, dtype=int)))
            for c in kernel.constants
        ],
    )

    values = L.Symbol(f"{label}_values", dtype=L.DataType.SCALAR)
    size = int(np.prod(kernel.shape))
    declarations.append(L.ArrayDecl(values, sizes=size))
    # A kernel adds to the tensor it writes
    statements.append(L.ForRange(index, 0, size, [L.Assign(values[index], 0.0)]))
    statements.append(
        L.Statement(
            L.CallOp(
                kernel.name,
                (
                    values,
                    coefficients,
                    constants,
                    _shift(symbols.coordinate_dofs, side * _num_coordinate_dofs(kernel, backend)),
                    _shift(symbols.entity_local_index, side),
                    _shift(symbols.quadrature_permutation, side),
                    L.Symbol("custom_data", dtype=L.DataType.SCALAR),
                ),
            )
        )
    )
    return values, declarations, statements


def _shift(pointer: L.Symbol, offset: int) -> L.LExpr:
    """The pointer advanced by ``offset`` entries, to the data of the second cell."""
    return pointer if offset == 0 else L.Add(pointer, offset)


def _num_coordinate_dofs(kernel: SubKernelIR, backend: FFCXBackend) -> int:
    """The number of entries of `coordinate_dofs` for one cell, three per node.

    The layout is that of the calling kernel, whose integration domain differs
    from the domain of the target space when that is a submesh of facets.
    """
    element = backend.access.integration_domain_coordinate_element
    if element is None:
        target = kernel.target.proxy if isinstance(kernel.target, ProxyBlock) else kernel.target
        domain = ufl.domain.extract_unique_domain(target)
        assert isinstance(domain, ufl.Mesh)
        element = domain.ufl_coordinate_element()
    assert isinstance(element, basix.ufl._ElementBase)
    return 3 * element.basix_element.dim


def _proxy_coefficients(kernels: list[SubKernelIR], backend: FFCXBackend) -> list[L.LNode]:
    """Generate the degrees of freedom of the proxy coefficients.

    They are written where they are read from, see
    `ffcx.codegeneration.symbols.FFCXBackendSymbols.coefficient_dof_access`.
    """
    if not kernels:
        return []
    pw = backend.symbols.proxy_coefficients
    offsets = backend.symbols.proxy_coefficient_offsets
    # On an interior facet the dofs are built for both cells, the second
    # after the first, as the coefficients are passed.
    sides = 2 if backend.access.integral_type.startswith("interior_facet") else 1
    size = max(offset + sides * proxy.ufl_element().dim for proxy, offset in offsets.items())

    parts: list[L.LNode] = [L.ArrayDecl(pw, sizes=size)]
    for i, kernel in enumerate(kernels):
        block = kernel.target
        assert isinstance(block, ProxyBlock)
        for side in range(sides):
            label = f"proxy{i}" if side == 0 else f"proxy{i}_{side}"
            values, declarations, statements = _call_kernel(kernel, label, backend, side)
            offset = offsets[block.proxy] + side * block.proxy.ufl_element().dim + block.dof_offset
            statements += _interpolate(block.element, values, pw, offset, label, declarations)
            parts.append(
                L.Section(f"Proxy coefficient {i}", statements, declarations, input=[], output=[])
            )
    return parts


def _interpolate(
    element: basix.ufl._ElementBase,
    values: L.Symbol,
    dofs: L.Symbol,
    offset: int,
    label: str,
    declarations: list[L.Declaration],
) -> list[L.LNode]:
    """Apply the interpolation matrix of the target element.

    Args:
        element: The finite element interpolated into, which is not mixed.
        values: The values of the interpolated expression at the interpolation
            points, ``[point][component][block component]``.
        dofs: The array to write the degrees of freedom to.
        offset: Where the degrees of freedom of the element start in ``dofs``.
        label: Prefix of the names of the arrays declared.
        declarations: Declarations to add to.
    """
    j = L.Symbol("aj", dtype=L.DataType.INT)
    # The dofs of a quadrature element are its values at its points, and so
    # are those of a scalar element interpolating by point evaluation
    if element.has_custom_quadrature or (
        element.basix_element.interpolation_is_identity and element.basix_element.value_size == 1
    ):
        return [L.ForRange(j, 0, element.dim, [L.Assign(dofs[offset + j], values[j])])]

    # For a blocked element, this is the scalar sub-element that each block
    # component is interpolated with.
    basix_element = element.basix_element
    block_size = element.block_size

    # The matrix is ordered [dof][component][point], while the values are
    # [point][component][block component].
    matrix = basix_element.interpolation_matrix
    num_dofs = matrix.shape[0]
    value_size = basix_element.value_size
    matrix = matrix.reshape(num_dofs, value_size, -1).transpose(0, 2, 1).reshape(num_dofs, -1)
    M = L.Symbol(f"{label}_M", dtype=L.DataType.REAL)
    declarations.append(L.ArrayDecl(M, values=matrix, const=True))

    k = L.Symbol("ak", dtype=L.DataType.INT)
    b = L.Symbol("ab", dtype=L.DataType.INT)
    if block_size == 1:
        dof, value = dofs[offset + j], values[k]
    else:
        dof, value = dofs[offset + j * block_size + b], values[k * block_size + b]
    body: list[L.LNode] = [
        L.Assign(dof, 0.0),
        L.ForRange(k, 0, matrix.shape[1], [L.AssignAdd(dof, M[j][k] * value)]),
    ]
    if block_size > 1:
        body = [L.ForRange(b, 0, block_size, body)]
    return [L.ForRange(j, 0, num_dofs, body)]


def _interpolated_tables(
    kernels: list[SubKernelIR],
    backend: FFCXBackend,
    interpolated_tables: dict[str, InterpolatedTableT],
) -> list[L.LNode]:
    """Generate the element tables that are built for each cell.

    Interpolating an expression that is only linear in an argument brings
    coefficients into the interpolation, so the argument's table depends on the
    cell. The expression kernel evaluates the interpolated expression at the
    target element's interpolation points for each dof of the argument, and
    that is contracted with the target element table times the interpolation
    matrix.
    """
    needed = {table.interpolation for table in interpolated_tables.values()}
    parts: list[L.LNode] = []
    evaluated = {}
    for i, kernel in enumerate(kernels):
        if kernel.target not in needed:
            continue
        values, declarations, statements = _call_kernel(kernel, f"interpolation{i}", backend)
        evaluated[kernel.target] = (values, kernel.shape)
        parts.append(
            L.Section(
                f"Evaluate interpolated expression {i}",
                statements,
                declarations,
                input=[],
                output=[],
            )
        )

    for name, data in sorted(interpolated_tables.items()):
        values, (_, value_size, *dof_dims) = evaluated[data.interpolation]
        # The contraction has a column for each component and point
        num_quadrature_points, num_columns = data.contraction.shape
        num_components = len(data.components)
        num_points = num_columns // num_components

        table = L.Symbol(name, dtype=L.DataType.SCALAR)
        backend.symbols.element_tables[name] = table
        contraction = L.Symbol(f"{name}_M", dtype=L.DataType.REAL)

        aq = L.Symbol("aq", dtype=L.DataType.INT)
        ap = L.Symbol("ap", dtype=L.DataType.INT)
        ac = L.Symbol("ac", dtype=L.DataType.INT)
        component: L.LExpr | int
        if num_components == 1:
            (component,), column = data.components, ap
        else:
            # The contraction runs over the components, then the points
            first = data.components[0]
            assert data.components == tuple(range(first, first + num_components))
            component, column = (first + ac if first else ac), ac * num_points + ap
        point = ap + data.point_offset if data.point_offset else ap
        dof_indices = [L.Symbol(f"ad{axis}", dtype=L.DataType.INT) for axis in range(len(dof_dims))]
        table_sizes: tuple[int, ...]
        # The kernel writes the expression as [point][component][dof]... .
        block = int(np.prod(dof_dims))
        flat_index = point * (value_size * block) + component * block
        stride = block
        for index, dim in zip(dof_indices, dof_dims):
            stride //= dim
            flat_index = flat_index + index * stride

        if len(dof_dims) == 1:
            # Read back through `table_access`, which indexes a table by
            # permutation and entity first. Both are singletons here: the
            # table is the same for every entity and is not permuted.
            entry = table[0][0][aq]
            table_sizes = (1, 1, num_quadrature_points, *dof_dims)
        else:
            # A dense element tensor block, read directly in `get_arg_factors`
            # by quadrature point and one index per argument.
            entry = table[aq]
            table_sizes = (num_quadrature_points, *dof_dims)
        for index in dof_indices:
            entry = entry[index]

        term: L.LNode = L.ForRange(
            ap, 0, num_points, [L.AssignAdd(entry, contraction[aq][column] * values[flat_index])]
        )
        if num_components > 1:
            term = L.ForRange(ac, 0, num_components, [term])
        body: list[L.LNode] = [L.Assign(entry, 0.0), term]
        for index, dim in zip(reversed(dof_indices), reversed(dof_dims)):
            body = [L.ForRange(index, 0, dim, body)]
        parts.append(
            L.Section(
                name=f"Build interpolated table {name}",
                statements=[L.ForRange(aq, 0, num_quadrature_points, body)],
                declarations=[
                    L.ArrayDecl(contraction, values=data.contraction, const=True),
                    L.ArrayDecl(table, sizes=table_sizes),
                ],
                input=[],
                output=[],
            )
        )

    return parts
