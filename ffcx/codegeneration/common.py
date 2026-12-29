# Copyright (C) 2025 Paul T. Kühner
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later

"""Common code for backend implemenations."""

import string
from functools import singledispatch
from typing import NamedTuple

import basix
import numpy as np
import ufl

from ffcx.ir.representation import ExpressionIR, FormIR, IntegralIR


def template_keys(template: str) -> set[str]:
    """Set of expected data keys of a template."""
    return set(fname for _, fname, _, _ in string.Formatter().parse(template) if fname)


def has_complex_literal(ir: IntegralIR | ExpressionIR) -> bool:
    """Check if a kernel, or a sub-kernel it calls, has a complex literal."""
    if any(
        isinstance(node["expression"], ufl.classes.ComplexValue)
        for integrand in ir.expression.integrand.values()
        for node in integrand["factorization"].nodes.values()
    ):
        return True
    operands = (
        t.ufl_operands[0] if isinstance(t, ufl.Interpolate) else t.operand
        for t in (sub_kernel.target for sub_kernel in ir.sub_kernels)
    )
    return any(
        isinstance(e, ufl.classes.ComplexValue)
        for operand in operands
        for e in ufl.corealg.traversal.unique_pre_traversal(operand)
    )


class IntegralData(NamedTuple):
    """Sorted integral data."""

    names: list[str]
    ids: list[int]
    offsets: list[int]
    domains: list[set[basix.CellType]]


def integral_data(ir: FormIR) -> IntegralData:
    """Extracts sorted integral data from form."""
    names: list[str] = []
    ids: list[int] = []
    domains: list[set[basix.CellType]] = []
    offsets = [0]
    # Note: the order of this list is defined by the enum ufcx_integral_type in ufcx.h
    for itg_type in ("cell", "exterior_facet", "interior_facet", "vertex", "ridge"):
        _ids = ir.subdomain_ids[itg_type]
        id_sort = np.argsort(_ids)

        ids += [_ids[i] for i in id_sort]
        names += [ir.integral_names[itg_type][i] for i in id_sort]
        type_domains = [ir.integral_domains[itg_type][i] for i in id_sort]
        domains += type_domains

        # There is an integral for each domain, e.g. each facet type of a prism
        offsets.append(offsets[-1] + sum(len(d) for d in type_domains))

    return IntegralData(names, ids, offsets, domains)


class KernelTensorSizes(NamedTuple):
    """Size information of kernel input data."""

    A: int
    w: int
    c: int
    coords: int
    local_index: int
    permutation: int


@singledispatch
def tensor_sizes(ir: IntegralIR | ExpressionIR) -> KernelTensorSizes:
    """Compute tensor sizes given IR type."""
    raise NotImplementedError


@tensor_sizes.register
def _(ir: IntegralIR) -> KernelTensorSizes:
    """Compute tensor sizes of integral IR input data."""
    A = np.prod(ir.expression.tensor_shape, dtype=int)
    w = sum(coeff.ufl_element().dim for coeff in ir.expression.coefficient_offsets.keys())
    c = sum(
        np.prod(constant.ufl_shape, dtype=int)
        for constant in ir.expression.original_constant_offsets.keys()
    )
    coords = ir.expression.number_coordinate_dofs * 3
    local_index = 2  # TODO: this is just an upper bound, harmful?
    permutation = 2 if ir.expression.needs_facet_permutations else 0

    return KernelTensorSizes(A, w, c, coords, local_index, permutation)


@tensor_sizes.register
def _(ir: ExpressionIR) -> KernelTensorSizes:
    """Compute tensor sizes of expression IR input data."""
    num_points = next(iter(ir.expression.integrand))[1].points.shape[0]
    num_components = np.prod(ir.expression.shape, dtype=np.int32)
    num_argument_dofs = np.prod(ir.expression.tensor_shape, dtype=np.int32)
    A = num_points * num_components * num_argument_dofs  # ref. ufcx.h
    w = sum(coeff.ufl_element().dim for coeff in ir.expression.coefficient_offsets.keys())
    c = sum(
        np.prod(constant.ufl_shape, dtype=int)
        for constant in ir.expression.original_constant_offsets.keys()
    )
    coords = ir.expression.number_coordinate_dofs * 3
    local_index = 2  # TODO: this is just an upper bound, harmful?
    permutation = 2 if ir.expression.needs_facet_permutations else 0

    return KernelTensorSizes(A, w, c, coords, local_index, permutation)
