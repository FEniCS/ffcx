# Copyright (C) 2011-2023 Martin Sandve Alnæs, Igor A. Baratta
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""FFCx/UFCx specific symbol naming."""

import ufl

import ffcx.codegeneration.lnodes as L
from ffcx.analysis import ProxyCoefficient
from ffcx.definitions import entity_types
from ffcx.ir.analysis.modified_terminals import ModifiedTerminal
from ffcx.ir.elementtables import UniqueTableReferenceT
from ffcx.ir.representationutils import QuadratureRule


def ufcx_restriction_postfix(restriction: str | None) -> str:
    """Get restriction postfix."""
    # TODO: Get restriction postfix from somewhere central
    if restriction == "+":
        res = "_0"
    elif restriction == "-":
        res = "_1"
    else:
        res = ""
    return res


def format_mt_name(basename: str, mt: ModifiedTerminal) -> str:
    """Format variable name for modified terminal."""
    access = basename

    # Add averaged state to name
    if mt.averaged is not None:
        avg = f"_a{mt.averaged}"
        access += avg

    # Format restriction
    res = ufcx_restriction_postfix(mt.restriction).replace("_", "_r")
    access += res

    # Format global derivatives
    if mt.global_derivatives:
        assert basename == "J"
        der = f"_deriv_{''.join(map(str, mt.global_derivatives))}"
        access += der

    # Format local derivatives
    if mt.local_derivatives:
        # Convert "listing" derivative multindex into "counting" representation
        gdim = ufl.domain.extract_unique_domain(mt.terminal).geometric_dimension
        ld_counting = tuple(mt.local_derivatives.count(i) for i in range(gdim))
        der = f"_d{''.join(map(str, ld_counting))}"
        access += der

    # Add flattened component to name
    if mt.component:
        comp = f"_c{mt.flat_component}"
        access += comp

    return access


def table_dtype(ttype: str | None) -> L.DataType:
    """Get the data type of a table of type ``ttype``."""
    # A quadrature permutation table holds point indices, not values
    return L.DataType.INT if ttype == "index" else L.DataType.REAL


class FFCXBackendSymbols:
    """FFCx specific symbol definitions. Provides non-ufl symbols."""

    def __init__(
        self,
        coefficient_numbering: dict[ufl.Coefficient, int],
        coefficient_offsets: dict[ufl.Coefficient, int],
        original_constant_offsets: dict[ufl.Constant, int],
        proxy_coefficient_numbering: dict[ProxyCoefficient, int],
        proxy_coefficient_offsets: dict[ProxyCoefficient, int],
    ):
        """Initialise."""
        self.coefficient_numbering = coefficient_numbering
        self.coefficient_offsets = coefficient_offsets

        self.original_constant_offsets = original_constant_offsets

        self.proxy_coefficient_numbering = proxy_coefficient_numbering
        self.proxy_coefficient_offsets = proxy_coefficient_offsets

        # Keep tabs on tables, so the symbols can be reused
        self.quadrature_weight_tables: dict[str, L.Symbol] = {}
        self.element_tables: dict[str, L.Symbol] = {}

        # Reusing a single symbol for all quadrature loops, assumed not to be nested.
        self.quadrature_loop_index = L.Symbol("iq", dtype=L.DataType.INT)

        # Symbols for the tabulate_tensor function arguments
        self.element_tensor = L.Symbol("A", dtype=L.DataType.SCALAR)
        self.coefficients = L.Symbol("w", dtype=L.DataType.SCALAR)
        self.proxy_coefficients = L.Symbol("pw", dtype=L.DataType.SCALAR)
        self.constants = L.Symbol("c", dtype=L.DataType.SCALAR)
        self.coordinate_dofs = L.Symbol("coordinate_dofs", dtype=L.DataType.REAL)
        self.entity_local_index = L.Symbol("entity_local_index", dtype=L.DataType.INT)
        self.quadrature_permutation = L.Symbol("quadrature_permutation", dtype=L.DataType.INT)

        # Index for loops over coefficient dofs, assumed to never be used in two nested loops.
        self.coefficient_dof_sum_index = L.Symbol("ic", dtype=L.DataType.INT)

        # Table for chunk of custom quadrature weights (including cell measure scaling).
        self.custom_weights_table = L.Symbol("weights_chunk", dtype=L.DataType.REAL)

        # Table for chunk of custom quadrature points (physical coordinates).
        self.custom_points_table = L.Symbol("points_chunk", dtype=L.DataType.REAL)

    def entity(self, entity_type: entity_types, restriction: str | None) -> L.LExpr:
        """Entity index for lookup in element tables."""
        if entity_type == "cell":
            # Always 0 for cells (even with restriction)
            return L.LiteralInt(0)

        if entity_type == "facet":
            if restriction == "-":
                return self.entity_local_index[1]
            else:
                return self.entity_local_index[0]
        elif entity_type in ("vertex", "ridge", "peak"):
            return self.entity_local_index[0]
        else:
            raise ValueError(f"Unknown entity_type {entity_type}")

    def argument_loop_index(self, iarg: int) -> L.Symbol:
        """Loop index for argument iarg."""
        indices = ["i", "j", "k", "l"]
        return L.Symbol(indices[iarg], dtype=L.DataType.INT)

    def weights_table(self, quadrature_rule: QuadratureRule) -> L.Symbol:
        """Table of quadrature weights."""
        key = f"weights_{quadrature_rule.id()}"
        if key not in self.quadrature_weight_tables:
            self.quadrature_weight_tables[key] = L.Symbol(
                f"weights_{quadrature_rule.id()}", dtype=L.DataType.REAL
            )
        return self.quadrature_weight_tables[key]

    def computed_value(
        self,
        name: str,
        mt: ModifiedTerminal,
        tabledata: UniqueTableReferenceT | None,
        quadrature_rule: QuadratureRule | None,
        dtype: L.DataType,
    ) -> L.Symbol:
        """Symbol for a value the kernel computes from a table of a modified terminal.

        A varying value is computed inside the quadrature loop of its rule,
        a scope of its own. A piecewise value is computed before the loops,
        in the one scope the rules of the kernel share, and holds at the
        points of its rule only: under a rule with a single point every
        value is piecewise. Its name therefore carries the rule.

        Args:
            name: The name of the terminal, e.g. ``w0`` or ``x``.
            mt: The modified terminal.
            tabledata: The table the value is computed from, if any.
            quadrature_rule: The rule of the loop, or ``None`` outside of
                every loop of a kernel with one set of points.
            dtype: The data type of the value.
        """
        name = format_mt_name(name, mt)
        if (
            tabledata is not None
            and tabledata.is_piecewise
            and isinstance(quadrature_rule, QuadratureRule)
        ):
            name = f"{name}_Q{quadrature_rule.id()}"
        return L.Symbol(name, dtype=dtype)

    def x_component(
        self,
        mt: ModifiedTerminal,
        tabledata: UniqueTableReferenceT | None = None,
        quadrature_rule: QuadratureRule | None = None,
    ) -> L.Symbol:
        """Physical coordinate component."""
        return self.computed_value("x", mt, tabledata, quadrature_rule, L.DataType.REAL)

    def J_component(
        self,
        mt: ModifiedTerminal,
        tabledata: UniqueTableReferenceT | None = None,
        quadrature_rule: QuadratureRule | None = None,
    ) -> L.Symbol:
        """Jacobian component."""
        name = f"J{ufl.domain.extract_unique_domain(mt.expr).ufl_id()}"
        return self.computed_value(name, mt, tabledata, quadrature_rule, L.DataType.REAL)

    def domain_dof_access(
        self,
        dof: L.LExpr | int,
        component: int,
        gdim: int,
        num_scalar_dofs: int,
        restriction: str | None,
    ) -> L.ArrayAccess:
        """Domain DOF access."""
        # FIXME: Add domain number or offset!
        offset = 0
        if restriction == "-":
            offset = num_scalar_dofs * 3
        return self.coordinate_dofs[3 * dof + component + offset]

    def coefficient_dof_access(
        self, coefficient: ufl.Coefficient, dof_index: L.LExpr | int
    ) -> L.ArrayAccess:
        """Coefficient DOF access.

        The dofs of a proxy coefficient are not passed to the kernel, but built
        in it into an array of their own, see `ffcx.codegeneration.interpolation`.
        """
        if coefficient in self.proxy_coefficient_offsets:
            offset = self.proxy_coefficient_offsets[coefficient]
            return self.proxy_coefficients[offset + dof_index]
        offset = self.coefficient_offsets[coefficient]
        return self.coefficients[offset + dof_index]

    def coefficient_dof_access_blocked(
        self, coefficient: ufl.Coefficient, index: L.LExpr | int, block_size: int, dof_offset: int
    ) -> tuple[L.ArrayAccess, L.ArrayAccess]:
        """Blocked coefficient DOF access."""
        coeff_offset = self.coefficient_offsets[coefficient]
        w = self.coefficients
        _w = L.Symbol(f"_w_{coeff_offset}_{dof_offset}", dtype=L.DataType.SCALAR)
        unit_stride_access = _w[index]
        original_access = w[coeff_offset + index * block_size + dof_offset]
        return unit_stride_access, original_access

    def coefficient_value(
        self,
        mt: ModifiedTerminal,
        tabledata: UniqueTableReferenceT | None = None,
        quadrature_rule: QuadratureRule | None = None,
    ) -> L.Symbol:
        """Symbol for variable holding value or derivative component of coefficient."""
        if mt.terminal in self.proxy_coefficient_numbering:
            name = f"pw{self.proxy_coefficient_numbering[mt.terminal]:d}"
        else:
            name = f"w{self.coefficient_numbering[mt.terminal]:d}"
        return self.computed_value(name, mt, tabledata, quadrature_rule, L.DataType.SCALAR)

    def constant_index_access(self, constant: ufl.Constant, index: int) -> L.ArrayAccess:
        """Constant index access."""
        offset = self.original_constant_offsets[constant]
        c = self.constants
        return c[offset + index]

    def entity_permutation(self, restriction: str | None) -> L.ArrayAccess:
        """Access the quadrature permutation value for a given restriction."""
        if restriction == "-":
            return self.quadrature_permutation[1]
        return self.quadrature_permutation[0]

    def canonical_point(
        self, tabledata: UniqueTableReferenceT, qp: L.LExpr | int, iq: L.LExpr | int
    ) -> tuple[L.LExpr | int, L.LExpr | int]:
        """Get the permutation and point to read a table at.

        A table with a quadrature permutation table holds only the canonical
        points, so point ``iq`` of permutation ``qp`` is read at its canonical
        point in permutation 0.

        Args:
            tabledata: The table to read.
            qp: The quadrature permutation.
            iq: The quadrature point.

        Returns:
            The permutation and point to index the values of ``tabledata`` with.
        """
        qpt = tabledata.quadrature_permutation_table
        if qpt is None:
            return qp, iq
        return 0, self.element_tables[qpt.name][qp][iq]

    # TODO: Remove this, use table_access instead
    def element_table(
        self, tabledata: UniqueTableReferenceT, entity_type: entity_types, restriction: str | None
    ) -> L.ArrayAccess:
        """Get an element table."""
        if tabledata.is_uniform:
            entity: L.LExpr | int = 0
        else:
            entity = self.entity(entity_type, restriction)

        if tabledata.is_piecewise:
            iq = 0
        else:
            iq = self.quadrature_loop_index

        if tabledata.is_permuted:
            qp = self.entity_permutation(restriction)
        else:
            qp = 0

        qp, iq = self.canonical_point(tabledata, qp, iq)

        # Return direct access to element table, reusing symbol if possible
        if tabledata.name not in self.element_tables:
            self.element_tables[tabledata.name] = L.Symbol(tabledata.name, dtype=L.DataType.REAL)
        return self.element_tables[tabledata.name][qp][entity][iq]
