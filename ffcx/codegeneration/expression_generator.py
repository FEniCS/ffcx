# Copyright (C) 2019 Michal Habera
#
# This file is part of FFCx.(https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Expression generator."""

import collections
import logging
from itertools import pairwise, product
from typing import Any

import ufl

import ffcx.codegeneration.lnodes as L
from ffcx.codegeneration import geometry
from ffcx.codegeneration.backend import FFCXBackend
from ffcx.codegeneration.integral_generator import set_element_tensor
from ffcx.codegeneration.interpolation import generate_sub_kernels
from ffcx.codegeneration.optimizer import prune_unused_tables
from ffcx.ir.analysis.graph import ExpressionGraph
from ffcx.ir.integral import BlockDataT
from ffcx.ir.representation import ExpressionIR

logger = logging.getLogger("ffcx")


class ExpressionGenerator:
    """Expression generator."""

    def __init__(self, ir: ExpressionIR, backend: FFCXBackend):
        """Initialise."""
        if len(list(ir.expression.integrand.keys())) != 1:
            raise RuntimeError("Only one set of points allowed for expression evaluation")

        self.ir = ir
        self.backend = backend
        self.scope: dict[ufl.core.expr.Expr, L.LExpr] = {}
        self.symbol_counters: collections.defaultdict[Any, int] = collections.defaultdict(int)
        self.quadrature_rule = next(iter(self.ir.expression.integrand.keys()))

    def generate(self) -> L.StatementList:
        """Generate."""
        parts: list[L.LNode] = []
        parts += self.generate_element_tables()

        # Generate the tables of geometry data that are needed
        parts += geometry.static_tables(
            self.ir.expression.entity_type,
            self.ir.expression.integrand.values(),
            self.ir.expression.integration_domain_coordinate_element,
        )

        # Call the sub-kernels, for the proxy coefficients and the element
        # tables that are built for each cell
        parts += generate_sub_kernels(
            self.ir.sub_kernels,
            self.backend,
            self.ir.expression.interpolated_tables.get(self.quadrature_rule[0], {}),
        )

        parts += self.generate_piecewise_partition()

        # Collect parts before and during the points loop
        preparts, quadparts = self.generate_quadrature_loop()
        parts.extend(preparts)
        parts.extend(quadparts)

        size = (
            self.quadrature_rule[1].points.shape[0]
            * ufl.product(self.ir.expression.shape)
            * ufl.product(self.ir.expression.tensor_shape)
        )
        parts = set_element_tensor(parts, self.backend.symbols.element_tensor, size)
        return L.StatementList(prune_unused_tables(parts))

    def generate_element_tables(self) -> list[L.LNode]:
        """Generate tables of FE basis evaluated at specified points."""
        parts: list[L.LNode] = []

        tables = self.ir.expression.unique_tables[self.quadrature_rule[0]]
        # Tables built for each cell are declared and filled by
        # `generate_sub_kernels` instead.
        interpolated = self.ir.expression.interpolated_tables.get(self.quadrature_rule[0], {})
        table_names = sorted(name for name in tables if name not in interpolated)

        for name in table_names:
            table = tables[name]
            symbol = L.Symbol(name, dtype=L.DataType.REAL)
            self.backend.symbols.element_tables[name] = symbol
            decl = L.ArrayDecl(symbol, sizes=table.shape, values=table, const=True)
            parts += [decl]

        # Add leading comment if there are any tables
        parts = L.commented_code_list(
            parts,
            [
                "Precomputed values of basis functions",
                "FE* dimensions: [permutation][entities][points][dofs]",
            ],
        )
        return parts

    def generate_quadrature_loop(self) -> tuple[list[L.LNode], list[L.LNode]]:
        """Generate quadrature loop for this quadrature rule.

        Each point sets its own entries of the tensor.
        """
        # Generate varying partition
        body = self.generate_varying_partition()
        body = L.commented_code_list(
            body, f"Points loop body setup quadrature loop {self.quadrature_rule[1].id()}"
        )

        # Generate dofblock parts, some of this
        # will be placed before or after quadloop
        preparts, quadparts = self.generate_dofblock_partition()
        body += quadparts

        # Wrap body in loop or scope
        if not body:
            # Could happen for integral with everything zero and optimized away
            return preparts, []
        iq = self.backend.symbols.quadrature_loop_index
        num_points = self.quadrature_rule[1].points.shape[0]
        return preparts, [L.ForRange(iq, 0, num_points, body=body)]

    def generate_varying_partition(self) -> list[L.LNode]:
        """Generate factors of blocks which are not cellwise constant."""
        # Get annotated graph of factorisation
        F = self.ir.expression.integrand[self.quadrature_rule]["factorization"]

        arraysymbol = L.Symbol(f"sv_{self.quadrature_rule[1].id()}", dtype=L.DataType.SCALAR)
        parts = self.generate_partition(arraysymbol, F, "varying")
        parts = L.commented_code_list(
            parts,
            f"Unstructured varying computations for quadrature rule {self.quadrature_rule[1].id()}",
        )
        return parts

    def generate_piecewise_partition(self) -> list[L.LNode]:
        """Generate factors of blocks which are constant.

        I.e. do not depend on quadrature points).
        """
        # Get annotated graph of factorisation
        F = self.ir.expression.integrand[self.quadrature_rule]["factorization"]

        arraysymbol = L.Symbol("sp", dtype=L.DataType.SCALAR)
        parts = self.generate_partition(arraysymbol, F, "piecewise")
        parts = L.commented_code_list(parts, "Unstructured piecewise computations")
        return parts

    def generate_dofblock_partition(self) -> tuple[list[L.LNode], list[L.LNode]]:
        """Generate assignments of blocks multiplied with their factors into final tensor A."""
        block_contributions = self.ir.expression.integrand[self.quadrature_rule][
            "block_contributions"
        ]

        preparts = []
        quadparts = []

        blocks = [
            (blockmap, blockdata)
            for blockmap, contributions in sorted(block_contributions.items())
            for blockdata in contributions
        ]

        for blockmap, blockdata in blocks:
            # Define code for block depending on mode
            block_preparts, block_quadparts = self.generate_block_parts(blockmap, blockdata)

            # Add definitions
            preparts.extend(block_preparts)

            # Add computations
            quadparts.extend(block_quadparts)

        return preparts, quadparts

    def generate_block_parts(
        self, blockmap: tuple[tuple[int, ...], ...], blockdata: BlockDataT
    ) -> tuple[list[L.LNode], list[L.LNode]]:
        """Generate and return code parts for a given block."""
        # The parts to return
        preparts: list[L.LNode] = []
        quadparts: list[L.LNode] = []

        block_rank = len(blockmap)
        blockdims = tuple(len(dofmap) for dofmap in blockmap)

        ttypes = blockdata.ttypes
        if "zeros" in ttypes:
            raise RuntimeError("Not expecting zero arguments to be left in dofblock generation.")

        arg_indices = tuple(self.backend.symbols.argument_loop_index(i) for i in range(block_rank))

        F = self.ir.expression.integrand[self.quadrature_rule]["factorization"]

        assert not blockdata.transposed, "Not handled yet"
        components = ufl.product(self.ir.expression.shape)

        num_points = self.quadrature_rule[1].points.shape[0]
        A_shape = [num_points, components] + list(self.ir.expression.tensor_shape)
        A = self.backend.symbols.element_tensor
        iq = self.backend.symbols.quadrature_loop_index

        # Check if DOFs in dofrange are equally spaced.
        expand_loop = False
        for bm in blockmap:
            for a, b in pairwise(bm):
                if b - a != bm[1] - bm[0]:
                    expand_loop = True
                    break
            else:
                continue
            break

        if expand_loop:
            # If DOFs in dofrange are not equally spaced, then expand out the for loop
            for A_indices, B_indices in zip(
                product(*blockmap), product(*[range(len(b)) for b in blockmap])
            ):
                B_indices = (iq, *B_indices)
                A_indices = (iq, *A_indices)
                for fi_ci in blockdata.factor_indices_comp_indices:
                    f = self.get_var(F.nodes[fi_ci[0]]["expression"])
                    arg_factors = self.get_arg_factors(blockdata, block_rank, B_indices)
                    Brhs = L.float_product([f] + arg_factors)
                    multi_index = L.MultiIndex([A_indices[0], fi_ci[1], *A_indices[1:]], A_shape)
                    quadparts.append(L.AssignAdd(A[multi_index], Brhs))
        else:
            # Prepend dimensions of dofmap block with free index
            # for quadrature points and expression components
            B_indices = tuple([iq] + list(arg_indices))

            # Fetch code to access modified arguments
            # An access to FE table data
            arg_factors = self.get_arg_factors(blockdata, block_rank, B_indices)

            # TODO: handle non-contiguous dof ranges

            A_indices = []
            for bm, index in zip(blockmap, arg_indices):
                # TODO: switch order here? (optionally)
                offset = bm[0]
                if len(bm) == 1:
                    A_indices.append(index + offset)
                else:
                    block_size = bm[1] - bm[0]
                    A_indices.append(block_size * index + offset)
            A_indices = tuple([iq] + A_indices)

            # Multiply collected factors
            # For each component of the factor expression
            # add result inside quadloop
            body: list[L.LNode] = []

            for fi_ci in blockdata.factor_indices_comp_indices:
                f = self.get_var(F.nodes[fi_ci[0]]["expression"])
                Brhs = L.float_product([f] + arg_factors)
                indices = [A_indices[0], fi_ci[1]] + list(A_indices[1:])
                multi_index = L.MultiIndex(indices, A_shape)
                body.append(L.AssignAdd(A[multi_index], Brhs))

            for i in reversed(range(block_rank)):
                body = [L.ForRange(B_indices[i + 1], 0, blockdims[i], body=body)]
            quadparts += body

        return preparts, quadparts

    def get_arg_factors(
        self, blockdata: BlockDataT, block_rank: int, indices: tuple[L.LExpr | int, ...]
    ) -> list[L.LExpr]:
        """Get argument factors (i.e. blocks).

        Args:
            blockdata: block data
            block_rank: block rank
            indices: Indices used to index element tables
        """
        arg_factors: list[L.LExpr] = []
        for i in range(block_rank):
            mad = blockdata.ma_data[i]
            td = mad.tabledata
            mt = self.ir.expression.integrand[self.quadrature_rule]["modified_arguments"][
                mad.ma_index
            ]

            table = self.backend.symbols.element_table(
                td, self.ir.expression.entity_type, mt.restriction
            )

            assert td.ttype != "zeros"

            if td.interpolation is not None and len(td.interpolation.dof_dims) > 1:
                # An interpolation of an expression linear in several arguments
                # is one table spanning every argument axis, not a factor per
                # axis, so contribute it once at its first slot.
                if i > 0 and blockdata.ma_data[i - 1].ma_index == mad.ma_index:
                    continue
                access = self.backend.symbols.element_tables[td.name][indices[0]]
                for index in indices[1 : 1 + len(td.interpolation.dof_dims)]:
                    access = access[index]
                arg_factors.append(access)
                continue

            if td.ttype == "ones":
                arg_factor = L.LiteralFloat(1.0)
            else:
                arg_factor = table[indices[i + 1]]
            arg_factors.append(arg_factor)
        return arg_factors

    def new_temp_symbol(self, basename: str) -> L.Symbol:
        """Create a new code symbol named basename + running counter."""
        name = f"{basename}{self.symbol_counters[basename]:d}"
        self.symbol_counters[basename] += 1
        return L.Symbol(name, dtype=L.DataType.SCALAR)

    def get_var(self, v: ufl.core.expr.Expr) -> L.LExpr:
        """Get a variable."""
        if v._ufl_is_literal_:
            return L.ufl_to_lnodes(v)
        return self.scope[v]

    def generate_partition(self, symbol: L.Symbol, F: ExpressionGraph, mode: str) -> list[L.LNode]:
        """Generate computations of factors of blocks."""
        definitions: list[L.LNode] = []
        intermediates: list[L.LNode] = []

        for _, attr in F.nodes.items():
            if attr["status"] != mode:
                continue
            v = attr["expression"]
            mt = attr.get("mt")

            if v._ufl_is_literal_:
                vaccess = L.ufl_to_lnodes(v)
            elif mt is not None:
                # All finite element based terminals have table data, as well
                # as some, but not all, of the symbolic geometric terminals
                tabledata = attr.get("tr")

                # Expressions use a single set of evaluation points.
                vaccess = self.backend.access.get(mt, tabledata, None)
                for section in self.backend.definitions.get(mt, tabledata, None, vaccess):
                    definitions.extend(section.declarations)
                    definitions.extend(section.statements)
            else:
                # Get previously visited operands
                vops = [self.get_var(op) for op in v.ufl_operands]

                vexpr = L.ufl_to_lnodes(v, *vops)

                is_cond = isinstance(v, ufl.classes.Condition)
                is_real = isinstance(v, (ufl.classes.Real, ufl.classes.Imag))
                if is_cond:
                    dtype = L.DataType.BOOL
                elif is_real:
                    dtype = L.DataType.REAL
                else:
                    dtype = L.DataType.SCALAR

                j = len(intermediates)
                vaccess = L.Symbol(f"{symbol.name}_{j}", dtype=dtype)
                intermediates.append(L.VariableDecl(vaccess, vexpr))

            # Store access node for future reference
            self.scope[v] = vaccess

        return definitions + intermediates
