# Copyright (C) 2015-2024 Martin Sandve Alnæs, Michal Habera, Igor Baratta, Chris Richardson
#
# Modified by Jørgen S. Dokken, 2024, 2026
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Integral generator."""

import collections
import copy
import itertools
import logging
import math
import platform
import sys
import typing
from collections.abc import Callable, Collection, Iterable, Sequence
from typing import cast

import basix
import numpy as np
import numpy.typing as npt
import ufl

import ffcx.codegeneration.lnodes as L
from ffcx.codegeneration import geometry
from ffcx.codegeneration.backend import FFCXBackend
from ffcx.codegeneration.definitions import create_dof_index, create_quadrature_index
from ffcx.codegeneration.interpolation import generate_sub_kernels
from ffcx.codegeneration.optimizer import (
    children,
    expr_key,
    factor_scalar_sums,
    optimize,
    power_of_two_cse_statements,
    prune_dead_scalars,
    prune_unused_tables,
    reciprocal_cse_statements,
    referenced_symbol_names,
    scalar_declaration_names,
    substitute,
    unroll_loop,
)
from ffcx.codegeneration.optimizer import (
    map_expressions as _map_expressions,
)
from ffcx.ir.analysis.graph import ExpressionGraph
from ffcx.ir.elementtables import UniqueTableReferenceT, piecewise_ttypes
from ffcx.ir.integral import BlockDataT, CommonExpressionIR, TensorPart
from ffcx.ir.representation import IntegralIR
from ffcx.ir.representationutils import QuadratureRule
from ffcx.ir.sumfactorisation import (
    ContractionGroup,
    ContractionRow,
    ContractionTerm,
    SumFactorisationPlan,
    constant_arguments,
    contraction_stage_size,
    outer_tables,
    unrolls_matrix_contraction,
)

logger = logging.getLogger("ffcx")

_Key = tuple[object, ...]
_BlockMap = tuple[tuple[int, ...], ...]
_BlockLayout = tuple[tuple[int, int], ...]
_ReferenceKey = tuple[tuple[int, ...], tuple[L.LExpr, ...]]
_ReferenceTerm = tuple[L.LExpr, npt.NDArray[np.float64]]
_BlockedUpdate = tuple[_BlockLayout, L.LExpr, list[_ReferenceTerm]]
_Polynomial = dict[tuple[int, ...], complex | float | int]
_ContractionKey = tuple[int, str, str]
_RowSignature = tuple[tuple[_ContractionKey, int], ...]


class _Stage:
    """A stage of a sum-factorised contraction: an array, read from an offset and maybe scaled."""

    def __init__(self, array: L.Symbol, offset: L.LExpr | int = 0, scale: L.LExpr | None = None):
        self.array, self.offset, self.scale = array, offset, scale

    def __getitem__(self, index: L.LExpr | int) -> L.LExpr:
        value = self.array[self._add(index)]
        return value if self.scale is None else L.Mul(self.scale, value)

    def shifted(self, delta: L.LExpr) -> "_Stage":
        """Return the stage read from further along its array."""
        return _Stage(self.array, self._add(delta), self.scale)

    def _add(self, index: L.LExpr | int) -> L.LExpr | int:
        if isinstance(self.offset, int) and self.offset == 0:
            return index
        return self.offset + index


class _RowUpdate(typing.NamedTuple):
    """A row of a sum-factorised contraction, as reduced by the integrand's symmetry."""

    row: ContractionRow  # With the contributions the row sums
    transposed: list[ContractionTerm]  # A term of each block updated with the row's transpose
    halved: set[int]  # Ids of the contributions counted half
    symmetric: bool  # The row sums half its value, and adds it and its transpose


def _table_names(term: ContractionTerm) -> tuple[str, ...]:
    """Return the names of a contraction term's argument tables."""
    return tuple(td.name for td in term.tables)


class _RowClass(typing.NamedTuple):
    """Rows of a contraction with the same tables, contracted in one loop nest."""

    rows: list[int]  # Positions in the group's reduced rows
    counter: L.Symbol  # Runs over the rows


_FW_CACHE_BUDGET_BYTES = 32768
_MAX_LOCAL_TENSOR_BYTES = 65536
_MAX_SYMMETRIC_LOCAL_BYTES = 8192
# A sum-factorised contraction sums half of a symmetric row and adds it and
# its transpose to the row's blocks only if that drops at least this many
# contributions to each entry, counting each point of the last direction,
# per block (see IntegralGenerator._sum_factorised_contraction)
_SYMMETRIC_ROW_SAVING = 6

# Row groups of a symmetric point-varying block computed on and above its
# diagonal. Each group is a separate loop nest in the generated code, and
# with fewer groups the saving does not pay for the extra loops.
_MIN_SYMMETRIC_ROW_GROUPS = 4
_MAX_SYMMETRIC_ROW_GROUPS = 16
_LOCAL_TENSOR_ALIGNMENT_BYTES = 32
_INTEGRAND_FACTORS_DESCRIPTION = (
    "Compute scalar integrand factors independent of the argument basis tables."
)
_TENSOR_COMPUTATION_DESCRIPTION = (
    "Contract argument basis values or derivatives and accumulate the element tensor."
)
_MAX_PREINTEGRATED_TABLE_BYTES = 65536
_MIN_PARTIAL_PREINTEGRATION_WORK = 64
_FW_CACHE_BYTES_PER_SCALAR = 16
_UNSUPPORTED_VECTOR_MATH_MIN_CONTRACTION_WORK = 256
# GCC can lower these calls to glibc libmvec on supported x86-64 Linux
# targets. Other hosts commonly keep scalar libm calls, in which case a
# second loop and an fw cache are pure overhead.
_VECTORIZABLE_MATH_FUNCTIONS = frozenset(
    {
        "acos",
        "acosh",
        "asin",
        "asinh",
        "atan",
        "atanh",
        "cos",
        "cosh",
        "erf",
        "exp",
        "ln",
        "sin",
        "sinh",
        "tan",
        "tanh",
    }
)


def _fw_cache_tile_size(n_fw: int, num_points: int) -> int | None:
    """Return a cache-tile length that stays within the fixed stack budget.

    ``None`` means that even one cached value per intermediate would exceed
    the budget, so the quadrature loop should remain fused.
    """
    assert n_fw > 0
    assert num_points > 0

    max_tile = _FW_CACHE_BUDGET_BYTES // (n_fw * _FW_CACHE_BYTES_PER_SCALAR)
    if max_tile == 0:
        return None
    if num_points <= max_tile:
        return num_points

    tile = min(max_tile, num_points)
    # Round down to a SIMD-friendly width when it still fits the budget.
    if tile >= 8:
        tile = tile // 8 * 8
    return tile


def extract_dtype(v: ufl.core.expr.Expr, vops: Sequence[L.LExpr]) -> L.DataType:
    """Extract dtype from ufl expression v and its operands."""
    if isinstance(v, ufl.classes.Condition):
        return L.DataType.BOOL
    if isinstance(v, (ufl.classes.Real, ufl.classes.Imag)):
        return L.DataType.REAL
    return L.merge_dtypes([op.dtype for op in vops])


def _contains_vectorizable_mathfunction(node: object) -> bool:
    """Return whether *node* contains a math call targeted by libmvec."""
    if isinstance(node, list):
        return any(_contains_vectorizable_mathfunction(n) for n in node)
    if isinstance(node, L.MathFunction):
        return node.function in _VECTORIZABLE_MATH_FUNCTIONS or any(
            _contains_vectorizable_mathfunction(arg) for arg in node.args
        )
    if isinstance(node, (L.StatementList, L.Section)):
        return _contains_vectorizable_mathfunction(node.statements)
    if isinstance(node, L.ForRange):
        return _contains_vectorizable_mathfunction(node.body)
    if isinstance(node, L.VariableDecl):
        return node.value is not None and _contains_vectorizable_mathfunction(node.value)
    if isinstance(node, (L.ArrayDecl, L.Comment)):
        return False
    if isinstance(node, L.Statement):
        return _contains_vectorizable_mathfunction(node.expr)
    if isinstance(node, L.NaryOp):
        return any(_contains_vectorizable_mathfunction(a) for a in node.args)
    if isinstance(node, L.BinOp):
        return _contains_vectorizable_mathfunction(node.lhs) or _contains_vectorizable_mathfunction(
            node.rhs
        )
    if isinstance(node, L.PrefixUnaryOp):
        return _contains_vectorizable_mathfunction(node.arg)
    return False


# Math functions that remain library calls in C rather than single
# instructions. Without -ffast-math (which declares the glibc SIMD variants
# and drops errno), a call stops the vectorisation of its whole loop.
_LIBRARY_MATH_FUNCTIONS = frozenset(
    _VECTORIZABLE_MATH_FUNCTIONS | {"sqrt", "power", "atan_2", "bessel_j", "bessel_y"}
)


def _library_calls(node: object) -> list[L.MathFunction]:
    """Return the library math calls in an expression, outermost first."""
    if isinstance(node, L.MathFunction) and node.function in _LIBRARY_MATH_FUNCTIONS:
        return [node]
    return [call for child in children(node) for call in _library_calls(child)]


def _strided_update(outer: L.ForRange, inner: L.ForRange, tensor: str) -> bool:
    """Whether ``inner`` updates ``tensor`` at a stride along both loop indices.

    Then vectorising either loop accesses the tensor at a stride, and the
    inner loop, with the shorter stride, is the better choice.
    """
    if not (isinstance(outer.index, L.Symbol) and isinstance(inner.index, L.Symbol)):
        return False
    loop_names = [inner.index.name, outer.index.name]
    for statement in _flat_statements(inner.body.statements):
        expr = statement.expr if type(statement) is L.Statement else statement
        if not (
            isinstance(expr, L.AssignAdd)
            and isinstance(expr.lhs, L.ArrayAccess)
            and expr.lhs.array.name == tensor
        ):
            continue
        indices, names = expr.lhs.indices, referenced_symbol_names(list(expr.lhs.indices))
        try:
            strides = [
                abs(
                    _evaluate_index(indices, {n: int(n == name) for n in names})
                    - _evaluate_index(indices, dict.fromkeys(names, 0))
                )
                for name in loop_names
            ]
        except (KeyError, TypeError, ValueError):
            continue
        if all(stride > 1 for stride in strides):
            return True
    return False


def _keep_outer_loops_scalar(
    node: object, indices: frozenset[str], min_inner: int, tensor: str
) -> int:
    """Mark loops whose inner loops should vectorise instead of themselves.

    Clang may vectorise a loop across its inner loops. That suits short
    inner loops, but turns long contiguous ones into gathers and scatters.
    A loop over ``indices`` (quadrature points) is marked when it contains a
    loop of at least ``min_inner`` iterations, and any loop is marked when
    an inner loop updates ``tensor`` at a stride along both of their
    indices (see _strided_update). Loops marked as vectorising across
    their inner loops are exempt. Returns the longest constant trip count
    of the loops in ``node``.
    """
    if isinstance(node, list):
        return max(
            [_keep_outer_loops_scalar(n, indices, min_inner, tensor) for n in node], default=0
        )
    if isinstance(node, L.ForRange):
        inner = _keep_outer_loops_scalar(node.body.statements, indices, min_inner, tensor)
        name = getattr(node.index, "name", None)
        strided = any(
            isinstance(child, L.ForRange) and _strided_update(node, child, tensor)
            for child in _flat_statements(node.body.statements)
        )
        if not node.vectorize_across and (strided or (inner >= min_inner and name in indices)):
            node.no_vectorize = True
        trips = 0
        if isinstance(node.begin, L.LiteralInt) and isinstance(node.end, L.LiteralInt):
            trips = node.end.value - node.begin.value
        return max(inner, trips)
    if isinstance(node, (L.Section, L.StatementList)):
        return _keep_outer_loops_scalar(list(node.statements), indices, min_inner, tensor)
    return 0


def _allow_vectorizing_across(node: object) -> None:
    """Exempt every loop in a code tree from _keep_outer_loops_scalar."""
    if isinstance(node, list):
        for n in node:
            _allow_vectorizing_across(n)
    elif isinstance(node, L.ForRange):
        node.vectorize_across = True
        _allow_vectorizing_across(list(node.body.statements))
    elif isinstance(node, L.Section):
        _allow_vectorizing_across(list(node.statements))
    elif isinstance(node, L.StatementList):
        _allow_vectorizing_across(list(node.statements))


def _supports_vector_math_loop_split() -> bool:
    """Return whether the current JIT host has the required vector libm ABI."""
    return sys.platform.startswith("linux") and platform.machine().lower() in {"amd64", "x86_64"}


def _flat_statements(statements: Iterable[L.LNode]) -> list[L.LNode]:
    """Flatten nested statement lists into one list of statements."""
    out: list[L.LNode] = []
    for s in statements:
        if isinstance(s, L.StatementList):
            out += _flat_statements(s.statements)
        else:
            out.append(s)
    return out


def _references(node: object, symbol: L.Symbol) -> bool:
    """Return whether *node* refers to *symbol* anywhere."""
    if isinstance(node, L.Symbol):
        return node.name == symbol.name
    return any(_references(child, symbol) for child in children(node))


def _writes_symbol(node: object, symbol: L.Symbol) -> bool:
    """Return whether *node* assigns to an entry of the array *symbol*."""
    if isinstance(node, L.AssignOp):
        return isinstance(node.lhs, L.ArrayAccess) and node.lhs.array == symbol
    return any(_writes_symbol(child, symbol) for child in children(node))


def _is_index(node: object, index: L.Symbol) -> bool:
    """Return whether *node* is the loop index itself.

    Accepts the index wrapped as a one-term sum, or as a product with unit
    literals, as flattened multi-indices produce.
    """
    if isinstance(node, L.MultiIndex):
        return node.dim == 1 and _is_index(node.symbols[0], index)
    if isinstance(node, (L.Sum, L.Product)):
        unit = isinstance(node, L.Product)
        args = [a for a in node.args if not (unit and isinstance(a, L.LiteralInt) and a.value == 1)]
        return len(args) == 1 and _is_index(args[0], index)
    if isinstance(node, L.Mul):
        for a, b in ((node.lhs, node.rhs), (node.rhs, node.lhs)):
            if isinstance(a, L.LiteralInt) and a.value == 1:
                return _is_index(b, index)
        return False
    return isinstance(node, L.Symbol) and node.name == index.name


def _tables_indexed_last_by(
    exprs: list[L.LExpr], index: L.Symbol, tables: Collection[str]
) -> set[str] | None:
    """Return element tables read with *index* as their final subscript.

    ``None`` means *index* is also used another way, so padding the loop
    over *index* past the table extent would not be safe.
    """
    found: set[str] = set()

    def visit(node: object) -> bool:
        if isinstance(node, L.Symbol):
            return node.name != index.name
        if isinstance(node, L.ArrayAccess) and _references(node, index):
            name = node.array.name
            if (
                name not in tables
                or not _is_index(node.indices[-1], index)
                or any(_references(i, index) for i in node.indices[:-1])
            ):
                return False
            found.add(name)
            return True
        return all(visit(child) for child in children(node))

    return found if all(visit(e) for e in exprs) else None


def _contraction_nest(
    section: L.Section, A: L.Symbol, arguments: list[L.Symbol]
) -> tuple[int, list[L.Symbol], dict[L.Symbol, int], list[tuple[L.ArrayAccess, L.LExpr]]] | None:
    """Return the loop nest of a contraction section that updates A.

    Returns ``(position, indices, ranges, updates)`` for a section whose only
    update of A is one perfect nest of one or two zero-based loops with
    ``A[...] += expr`` statements, with ``indices`` ordered (test, trial).
    Each update is an array access paired with the expression added to it.
    Returns ``None`` for any other form.
    """
    nests = [
        (n, s)
        for n, s in enumerate(section.statements)
        if isinstance(s, L.ForRange) and _writes_symbol(s, A)
    ]
    if len(nests) != 1 or any(
        _writes_symbol(s, A) for s in section.statements if not isinstance(s, L.ForRange)
    ):
        return None
    position, loop = nests[0]
    ranges: dict[L.Symbol, int] = {}
    for depth in range(2):
        index, begin, end = loop.index, loop.begin, loop.end
        if (
            not isinstance(index, L.Symbol)
            or not isinstance(begin, L.LiteralInt)
            or begin.value != 0
            or not isinstance(end, L.LiteralInt)
        ):
            return None
        ranges[index] = end.value
        statements = _flat_statements(loop.body.statements)
        if len(statements) != 1 or not isinstance(statements[0], L.ForRange):
            break
        loop = statements[0]
    else:
        return None

    if depth == 0:
        indices = list(ranges)
    elif set(ranges) == set(arguments):
        indices = list(arguments)
    else:
        return None

    updates = []
    for statement in statements:
        if not isinstance(statement, L.Statement) or not isinstance(statement.expr, L.AssignAdd):
            return None
        lhs, rhs = statement.expr.lhs, statement.expr.rhs
        if not isinstance(lhs, L.ArrayAccess) or lhs.array != A or _references(rhs, A):
            return None
        updates.append((lhs, rhs))
    return position, indices, ranges, updates


def _evaluate_index(
    node: object, values: dict[str, typing.Any], tables: dict[str, np.ndarray] | None = None
) -> typing.Any:
    """Evaluate an integer index expression for given loop index values.

    Loop index values are integers, or integer arrays to evaluate the
    expression at many points at once. ``tables`` maps names of constant
    integer arrays that the expression may index to their values.
    """

    def evaluate(node: object) -> typing.Any:
        if isinstance(node, (list, tuple)):
            if len(node) != 1:
                raise ValueError("Expecting a flattened index.")
            return evaluate(node[0])
        if isinstance(node, L.LiteralInt):
            return node.value
        if isinstance(node, L.Symbol):
            return values[node.name]
        if isinstance(node, L.MultiIndex):
            return evaluate(node.global_index)
        if isinstance(node, L.Sum):
            return sum(evaluate(a) for a in node.args)
        if isinstance(node, L.Product):
            return math.prod(evaluate(a) for a in node.args)
        if isinstance(node, L.Add):
            return evaluate(node.lhs) + evaluate(node.rhs)
        if isinstance(node, L.Sub):
            return evaluate(node.lhs) - evaluate(node.rhs)
        if isinstance(node, L.Mul):
            return evaluate(node.lhs) * evaluate(node.rhs)
        if isinstance(node, L.Neg):
            return -evaluate(node.arg)
        if isinstance(node, L.ArrayAccess) and tables and node.array.name in tables:
            return tables[node.array.name].ravel()[evaluate(node.indices)]
        raise ValueError(f"Cannot evaluate index {node!r}.")

    return evaluate(node)


def _signed_column(values: Iterable[float]) -> tuple[int, tuple[float, ...]]:
    """Return the sign of the first nonzero value and the values scaled to make it positive."""
    column = tuple(float(x) for x in values)
    sign = -1 if next((v for v in column if v), 1) < 0 else 1
    return sign, tuple(sign * v for v in column)


def _blocked_rows(
    layouts: list[tuple[int, int, int, int]],
) -> tuple[int, int, dict[int, dict[int, int]]] | None:
    """Group blocked updates of a rank-two tensor by rows.

    Each layout is ``(row step, row offset, column step, column offset)`` of
    one update, whose entries are ``(step * i + offset, step * j + offset)``.
    Returns ``(row step, column step, {row offset: {column offset: update}})``
    when all updates share the steps, the column step exceeds one, and every
    row offset has updates for one contiguous range of column step offsets.
    """
    if len({lay[0] for lay in layouts}) != 1 or len({lay[2] for lay in layouts}) != 1:
        return None
    bs0, bs1 = layouts[0][0], layouts[0][2]
    if bs1 < 2:
        return None
    rows: dict[int, dict[int, int]] = collections.defaultdict(dict)
    for k, (_, row, _, column) in enumerate(layouts):
        if column in rows[row]:
            return None
        rows[row][column] = k
    for columns in rows.values():
        base = min(columns)
        if sorted(columns) != list(range(base, base + bs1)):
            return None
    return bs0, bs1, dict(rows)


def _mirror_lower(local: L.Symbol, indices: list[L.Symbol], n: int, width: int) -> list[L.LNode]:
    """Copy the upper entries of a symmetric local array below row groups.

    Rows ``r`` to ``r + width - 1`` lack the columns before ``r``.
    """
    test, trial = indices
    return [
        L.ForRange(
            test,
            start,
            min(start + width, n),
            [
                L.ForRange(
                    trial,
                    0,
                    start,
                    [
                        L.Assign(
                            L.ArrayAccess(local, [test, trial]), L.ArrayAccess(local, [trial, test])
                        )
                    ],
                )
            ],
        )
        for start in range(width, n, width)
    ]


def _repeated_work(node: object, work: Callable[[object], int], declarations: bool) -> int | None:
    """Sum the work of statements in a code tree, repeated by literal loop trip counts.

    Returns None for a node that is not a list, section or loop, and 0 for
    a loop without literal bounds.
    """
    if isinstance(node, list):
        return sum(work(child) for child in node)
    if isinstance(node, L.Section):
        if declarations:
            return work(node.declarations) + work(node.statements)
        return work(node.statements)
    if isinstance(node, L.StatementList):
        return work(node.statements)
    if isinstance(node, L.ForRange):
        if not isinstance(node.begin, L.LiteralInt) or not isinstance(node.end, L.LiteralInt):
            return 0
        return max(0, node.end.value - node.begin.value) * work(node.body)
    return None


def _contraction_work(node: object) -> int:
    """Estimate statically repeated scalar statements in a contraction tree."""
    work = _repeated_work(node, _contraction_work, declarations=False)
    return int(isinstance(node, L.Statement)) if work is None else work


def _arithmetic_work(node: object) -> int:
    """Estimate scalar arithmetic in one evaluation of a generated section."""
    work = _repeated_work(node, _arithmetic_work, declarations=True)
    if work is not None:
        return work
    if isinstance(node, L.VariableDecl):
        return _arithmetic_work(node.value)
    if isinstance(node, (L.ArrayDecl, L.Comment)):
        return 0
    if isinstance(node, L.Statement):
        return _arithmetic_work(node.expr)
    if isinstance(node, L.Assign):
        return _arithmetic_work(node.rhs)
    if isinstance(node, L.BinOp):
        return 1 + _arithmetic_work(node.lhs) + _arithmetic_work(node.rhs)
    if isinstance(node, L.NaryOp):
        return max(0, len(node.args) - 1) + sum(_arithmetic_work(arg) for arg in node.args)
    if isinstance(node, L.MathFunction):
        return 1 + sum(_arithmetic_work(arg) for arg in node.args)
    if isinstance(node, L.PrefixUnaryOp):
        return _arithmetic_work(node.arg)
    if isinstance(node, L.Conditional):
        return _arithmetic_work(node.condition) + max(
            _arithmetic_work(node.true), _arithmetic_work(node.false)
        )
    return 0


# Most separate runs of element tensor entries zeroed by a kernel
_MAX_ZERO_RUNS = 4


def _integer_tables(node: object) -> dict[str, np.ndarray]:
    """Return the values of the constant integer arrays declared in a code tree."""
    if isinstance(node, L.ArrayDecl):
        values = node.values
        if node.const and isinstance(values, np.ndarray) and values.dtype.kind in "iu":
            return {node.symbol.name: values}
        return {}
    return {k: v for child in children(node) for k, v in _integer_tables(child).items()}


def _tensor_entries(
    node: L.LNode, A: L.Symbol, tables: dict[str, np.ndarray]
) -> list[tuple[L.Statement, np.ndarray]] | None:
    """Return the entries of ``A`` each update in a statement writes.

    Returns, for each ``A[...] += expr`` or ``A[...] = expr`` statement in
    ``node``, the flat entries it writes over all iterations of the
    enclosing loops. Returns ``None`` if ``node`` refers to ``A`` other than
    through such statements, inside loops with constant bounds, with indices
    that depend only on the loop indices and the constant integer arrays
    ``tables``.
    """
    ranges: dict[str, np.ndarray] = {}
    found: list[tuple[L.Statement, np.ndarray]] = []

    def visit(node: L.LNode) -> bool:
        if isinstance(node, L.StatementList):
            return all(visit(s) for s in node.statements)
        if isinstance(node, L.ForRange):
            if not (
                isinstance(node.index, L.Symbol)
                and isinstance(node.begin, L.LiteralInt)
                and isinstance(node.end, L.LiteralInt)
            ):
                return False
            name = node.index.name
            ranges[name] = np.arange(node.begin.value, node.end.value)
            ok = all(visit(s) for s in node.body.statements)
            del ranges[name]
            return ok
        if not _references(node, A):
            return True
        if not (type(node) is L.Statement and isinstance(node.expr, (L.Assign, L.AssignAdd))):
            return False
        lhs, rhs = node.expr.lhs, node.expr.rhs
        if not (isinstance(lhs, L.ArrayAccess) and lhs.array == A) or _references(rhs, A):
            return False
        names = list(ranges)
        grids = np.meshgrid(*(ranges[n] for n in names), indexing="ij", sparse=True)
        try:
            entries = _evaluate_index(lhs.indices, dict(zip(names, grids)), tables)
        except (IndexError, KeyError, TypeError, ValueError):
            return False
        shape = tuple(len(ranges[n]) for n in names)
        found.append((node, np.broadcast_to(entries, shape).ravel()))
        return True

    return found if visit(node) else None


def set_element_tensor(parts: list[L.LNode], A: L.Symbol, size: int) -> list[L.LNode]:
    """Make a kernel body set ``A`` rather than add into it.

    Kernels are called with ``A`` uninitialised. The first update of an
    entry becomes an assignment where every entry a statement updates is
    first written by it, once. Other entries that are added into, and those
    never written, are zeroed at the start of the kernel. Code this cannot
    analyse is preceded by zeroing all entries not yet written.
    """
    written = np.zeros(size, dtype=bool)
    zero = np.zeros(size, dtype=bool)
    tables = _integer_tables(parts)

    def to_assign(node: L.LNode, updates: set[int]) -> L.LNode:
        if id(node) in updates:
            assert isinstance(node, L.Statement) and isinstance(node.expr, L.AssignOp)
            return L.Statement(L.Assign(node.expr.lhs, node.expr.rhs))
        if isinstance(node, (L.StatementList, L.Section)):
            node = copy.copy(node)
            node.statements = [to_assign(s, updates) for s in node.statements]
        elif isinstance(node, L.ForRange):
            node = copy.copy(node)
            node.body = copy.copy(node.body)
            node.body.statements = [to_assign(s, updates) for s in node.body.statements]
        return node

    def visit(node: L.LNode) -> L.LNode:
        if isinstance(node, (L.Section, L.StatementList)):
            node = copy.copy(node)
            node.statements = [visit(s) for s in node.statements]
            return node
        if not _references(node, A):
            return node
        updates = _tensor_entries(node, A, tables)
        entries = np.concatenate([e for _, e in updates or []] or [np.zeros(0, int)])
        if updates is None or (entries.size and (entries.min() < 0 or entries.max() >= size)):
            zero[~written] = True
            written[:] = True
            return node
        counts = np.bincount(entries, minlength=size)
        if not written[entries].any() and counts.max(initial=0) <= 1:
            written[entries] = True
            return to_assign(node, {id(s) for s, e in updates if e.size})
        assigned = np.concatenate(
            [e for s, e in updates if isinstance(s.expr, L.Assign)] or [np.zeros(0, int)]
        )
        added = np.setdiff1d(entries, assigned)
        zero[added[~written[added]]] = True
        written[entries] = True
        return node

    first = next((n for n, p in enumerate(parts) if _references(p, A)), len(parts))
    body = [visit(p) for p in parts]
    zero |= ~written
    # One loop per run of entries to zero, or one over their span if there
    # are many runs: entries set later are then overwritten.
    edges = np.flatnonzero(np.diff(np.concatenate(([0], zero.astype(np.int8), [0]))))
    if len(edges) > 2 * _MAX_ZERO_RUNS:
        edges = edges[[0, -1]]
    i = L.Symbol("i_zero", L.DataType.INT)
    init: list[L.LNode] = [
        L.ForRange(i, int(begin), int(end), [L.Assign(A[i], 0.0)])
        if end - begin > 1
        else L.Statement(L.Assign(A[int(begin)], 0.0))
        for begin, end in zip(edges[::2], edges[1::2])
    ]
    return body[:first] + init + body[first:]


class IntegralGenerator:
    """Integral generator."""

    def __init__(self, ir: IntegralIR, backend: FFCXBackend):
        """Initialise."""
        # Store ir
        self.ir = ir

        # Backend specific plugin with attributes
        # - symbols: for translating ufl operators to target language
        # - definitions: for defining backend specific variables
        # - access: for accessing backend specific variables
        self.backend = backend

        # Initialize lookup tables for variable scopes
        self.init_scopes()

        # Cache
        self.temp_symbols: dict[_Key, L.Symbol] = {}

        # Scalar symbol name -> (lhs, rhs) of its defining two-factor
        # product, if any. Lets generate_block_parts spot several block
        # entries sharing one factor (e.g. several metric-tensor entries all
        # scaled by |det J|) and fuse it with the quadrature weight once.
        self._scalar_mul_operands: dict[str, tuple[L.LExpr, L.LExpr]] = {}

        # Set of counters used for assigning names to intermediate
        # variables
        self.symbol_counters: dict[str, int] = collections.defaultdict(int)

        # Table name -> padded length of its final axis, zero-filled when the
        # table is declared: the dofs of element tables read by padded
        # contiguous loops, and the points of weights read across padded points.
        self._padded_tables: dict[str, int] = {}
        # Element dofs of the tensor product indices of elements numbering
        # their dofs by entity, by the bytes of the map
        self._dof_maps: dict[bytes, tuple[L.Symbol, npt.NDArray[np.int32]]] = {}
        # Symmetric local arrays contracted on and above the diagonal, in row
        # groups of one SIMD width
        self._upper_locals: set[str] = set()

        # Element table name -> padded point count of a copy with point and
        # dof axes exchanged, read by loops that vectorise across points.
        self._transposed_tables: dict[str, int] = {}

        # Scalar symbol name -> id of its value, equal for symbols with
        # structurally identical definitions (see _value_key). Used to prove
        # that two factors are identical.
        self._value_ids: dict[str, int] = {}
        # Reduced rows of each sum-factorised contraction group, and classes
        # of them contracted in one loop nest, by id of the group
        self._contraction_row_plans: dict[int, list[_RowUpdate]] = {}
        self._row_classes: dict[int, list[_RowClass]] = {}
        # Integrand factors cached in arrays stacked over a class of rows:
        # the array, the factor's row in it and the number of rows
        self._stacked_caches: dict[int, tuple[L.Symbol, int, int]] = {}
        self._interned: dict[_Key, int] = {}
        self._polynomials: dict[str, dict[str, _Polynomial]] = {}

    def init_scopes(self) -> None:
        """Initialize variable scope dicts."""
        # One scope per quadrature rule. The piecewise values of a rule hold
        # at the points of that rule only, so no rule reads another's scope.
        self.scopes: dict[
            tuple[basix.CellType | str, QuadratureRule], dict[ufl.core.expr.Expr, L.LExpr]
        ] = {quadrature_rule: {} for quadrature_rule in self.ir.expression.integrand.keys()}

    def set_var(
        self,
        quadrature_rule: QuadratureRule,
        domain: basix.CellType,
        v: ufl.core.expr.Expr,
        vaccess: L.LExpr,
    ) -> None:
        """Set a new variable in variable scope dicts.

        Args:
            quadrature_rule: The quadrature rule whose partition defines v
            domain: The domain of the integral
            v: the ufl expression
            vaccess: the LNodes expression to access the value in the code
        """
        self.scopes[(domain, quadrature_rule)][v] = vaccess

    def get_var(
        self, quadrature_rule: QuadratureRule, domain: basix.CellType, v: ufl.core.expr.Expr
    ) -> L.LExpr | None:
        """Lookup ufl expression v in the scope of a quadrature rule.

        Returns the LNodes expression to access the value in the code, or
        None if the partitions of the rule have not defined v.
        """
        if v._ufl_is_literal_:
            return L.ufl_to_lnodes(v)
        return self.scopes[(domain, quadrature_rule)].get(v)

    def new_temp_symbol(self, basename: str, dtype: L.DataType = L.DataType.SCALAR) -> L.Symbol:
        """Create a new code symbol named basename + running counter."""
        name = f"{basename}{self.symbol_counters[basename]:d}"
        self.symbol_counters[basename] += 1
        return L.Symbol(name, dtype=dtype)

    def get_temp_symbol(self, tempname: str, key: _Key) -> tuple[L.Symbol, bool]:
        """Get a temporary symbol."""
        key = (tempname,) + key
        s = self.temp_symbols.get(key)
        defined = s is not None
        if s is None:
            s = self.new_temp_symbol(tempname)
            self.temp_symbols[key] = s
        return s, defined

    def generate(self, domain: basix.CellType) -> L.StatementList:
        """Generate entire tabulate_tensor body.

        Assumes that the code returned from here will be wrapped in a
        context that matches a suitable version of the UFC
        tabulate_tensor signatures.
        """
        # Assert that scopes are empty: expecting this to be called only
        # once
        assert not any(d for d in self.scopes.values())

        # Loop generation reads tables through their symbols, and records
        # the padding and transposed copies the loops need. Tables are
        # declared afterwards, once those are known.
        self.register_tables(domain)

        # Loop generation code will produce parts to go before
        # quadloops, to define the quadloops, and to go after the
        # quadloops
        all_preparts: list[L.LNode] = []
        all_quadparts: list[L.LNode] = []

        # Call the sub-kernels, for the proxy coefficients and the element
        # tables that are built for each cell
        all_preparts += generate_sub_kernels(
            self.ir.sub_kernels,
            self.backend,
            self.ir.expression.interpolated_tables.get(domain, {}),
        )

        # Pre-definitions are collected across all quadrature loops to
        # improve re-use and avoid name clashes
        for cell, rule in self.ir.expression.integrand.keys():
            if domain == cell:
                # Generate code to compute piecewise constant scalar factors
                for partition in self.generate_piecewise_partition(rule, cell):
                    all_preparts.extend(partition)

                # Generate code to integrate reusable blocks of final
                # element tensor
                all_quadparts += self.generate_quadrature_loop(rule, cell)

        parts: list[L.LNode] = [
            L.Comment("Set A to this integral; its entries on entry are not read.")
        ]

        # Generate the tables of quadrature points and weights
        parts += self.generate_quadrature_tables(domain, self.ir.expression)

        # Generate the tables of basis function values and
        # pre-integrated blocks
        parts += self.generate_element_tables(domain)
        parts += self.generate_transposed_tables(domain)
        parts += [
            L.ArrayDecl(symbol, values=permutation, const=True)
            for symbol, permutation in self._dof_maps.values()
        ]

        # Generate the tables of geometry data that are needed
        parts += geometry.static_tables(
            self.ir.expression.entity_type,
            self.ir.expression.integrand.values(),
            self.ir.expression.integration_domain_coordinate_element,
        )

        # Collect parts before, during, and after quadrature loops
        parts += all_preparts
        parts += all_quadparts

        # Drop every unread scalar declaration now the kernel body is whole.
        # Done on the LNode tree, before formatting, so it respects scopes
        # and is shared by all backends.
        parts = prune_dead_scalars(parts, scalar_declaration_names(parts))
        parts = prune_unused_tables(parts)
        _keep_outer_loops_scalar(
            parts,
            frozenset({self.backend.symbols.quadrature_loop_index.name}),
            3 * self._simd_width,
            self.backend.symbols.element_tensor.name,
        )
        parts = self._annotate_weighted_tables(domain, parts)
        parts = set_element_tensor(
            parts,
            self.backend.symbols.element_tensor,
            math.prod(self.ir.expression.tensor_shape),
        )

        return L.StatementList(parts)

    def _annotate_weighted_tables(
        self, domain: basix.CellType, code: list[L.LNode]
    ) -> list[L.LNode]:
        """Describe surviving weighted tables using their contraction-plan metadata."""
        descriptions: dict[str, list[L.LNode]] = {}
        for (cell, _), integrand in self.ir.expression.integrand.items():
            plan = integrand["sum_factorisation"]
            if cell != domain or plan is None:
                continue
            uses: dict[str, list[tuple[int, tuple[str, ...]]]] = collections.defaultdict(list)
            for (direction, factors), name in plan.table_names.items():
                uses[name].append((direction, factors))
            for name, references in uses.items():
                factors = references[0][1]
                directions = sorted({direction for direction, _ in references})
                axes = "[q]" + "".join(f"[i{a}]" for a in range(len(factors)))
                layout = "[1D quadrature point]" + "".join(
                    f"[argument {a} dof]" for a in range(len(factors))
                )
                product = " * ".join(
                    ["w_d[q]", *[f"{factor}[0][0][q][i{a}]" for a, factor in enumerate(factors)]]
                )
                descriptions[name] = [
                    L.Comment(f"--- Weighted 1D basis product: {name} ---"),
                    L.Comment(
                        f"Layout: {layout}; shape {list(plan.tables[name].shape)}. "
                        "The last dof index is contiguous; there are no permutation or entity axes."
                    ),
                    L.Comment(
                        f"Used for reference directions d = {directions}; "
                        "q and each dof index belong to that one direction, not the full cell."
                    ),
                    L.Comment(f"{name}{axes} = {product}."),
                    L.Comment(
                        "w_d is the 1D quadrature weight. Source FE_TF tables may be folded "
                        "into this product rather than emitted separately."
                    ),
                ]
        annotated: list[L.LNode] = []
        for node in code:
            if isinstance(node, L.ArrayDecl):
                annotated += descriptions.get(node.symbol.name, [])
            annotated.append(node)
        return annotated

    def generate_quadrature_tables(
        self, domain: basix.CellType, expression: CommonExpressionIR
    ) -> list[L.LNode]:
        """Generate static tables of quadrature points and weights."""
        parts: list[L.LNode] = []
        # No quadrature tables for custom (given argument)
        skip = ufl.custom_integral_types
        if expression.integral_type in skip:
            return parts

        # Loop over quadrature rules
        for (cell, quadrature_rule), integrand in expression.integrand.items():
            if domain != cell:
                continue
            plan = integrand["sum_factorisation"]
            if plan is None:
                if self._quadrature_invariant(quadrature_rule, domain):
                    continue
                # Generate quadrature weights array
                wsym = self.backend.symbols.weights_table(quadrature_rule)
                parts += [
                    L.ArrayDecl(
                        wsym, values=self._padded(wsym.name, quadrature_rule.weights), const=True
                    )
                ]
            else:
                # A sum-factorised contraction folds the weights into products
                # of 1D tables, [points][dofs of each argument]
                for name, table in plan.tables.items():
                    parts += self.declare_table(name, table)

        # Add leading comment if there are any tables
        parts = L.commented_code_list(
            parts,
            [
                "Reference quadrature weights and weighted one-dimensional basis products.",
                "Geometry and coefficient factors are applied separately during tensor assembly.",
            ],
        )
        return parts

    def generate_element_tables(self, domain: basix.CellType) -> list[L.LNode]:
        """Generate static tables.

        With precomputed element basis function values in quadrature points.
        """
        parts: list[L.LNode] = []
        tables = self.ir.expression.unique_tables[domain]
        # Tables built for each cell are declared and filled by
        # `generate_sub_kernels` instead.
        interpolated = self.ir.expression.interpolated_tables.get(domain, {})
        for name in self._element_table_names(domain):
            if name not in interpolated:
                parts += self.declare_table(name, tables[name])

        # Add leading comment if there are any tables
        parts = L.commented_code_list(
            parts,
            [
                "Precomputed reference basis values and derivatives.",
                "Element tables, including FE_TF*: [permutation][entity][point][dof].",
                "For bilinear forms, argument 0 is the test function "
                "and argument 1 is the trial function.",
            ],
        )
        return parts

    def _element_table_names(self, domain: basix.CellType) -> list[str]:
        """Return the names of the element tables to define."""
        tables = self.ir.expression.unique_tables[domain]
        if self.ir.expression.integral_type in ufl.custom_integral_types:
            # Define only piecewise tables
            table_types = self.ir.expression.unique_table_types[domain]
            return [name for name in sorted(tables) if table_types[name] in piecewise_ttypes]
        return sorted(tables)

    def _static_tables(self) -> set[str]:
        """Return the names of element tables declared with static values.

        Interpolated tables are built for each cell, so they can be neither
        padded nor copied when the kernel is generated.
        """
        interpolated: set[str] = set().union(*self.ir.expression.interpolated_tables.values())
        tables: dict[str, L.Symbol] = self.backend.symbols.element_tables
        return tables.keys() - interpolated

    def register_tables(self, domain: basix.CellType) -> None:
        """Register the symbols of element tables and weighted 1D tables."""
        names = self._element_table_names(domain)
        if self.ir.expression.integral_type not in ufl.custom_integral_types:
            for (cell, _), integrand in self.ir.expression.integrand.items():
                if cell == domain and integrand["sum_factorisation"] is not None:
                    names += list(integrand["sum_factorisation"].tables)
        for name in names:
            self.backend.symbols.element_tables[name] = L.Symbol(name, dtype=L.DataType.REAL)

    def _padded(self, name: str, values: npt.ArrayLike) -> npt.NDArray[np.float64]:
        """Return table values zero-padded along the last axis as loops require."""
        values = np.asarray(values)
        size = self._padded_tables.get(name, values.shape[-1])
        return np.pad(values, [(0, 0)] * (values.ndim - 1) + [(0, size - values.shape[-1])])

    def declare_table(self, name: str, table: npt.ArrayLike) -> list[L.ArrayDecl]:
        """Declare a registered table, padded as the loops reading it require."""
        table_symbol = self.backend.symbols.element_tables[name]
        return [L.ArrayDecl(table_symbol, values=self._padded(name, table), const=True)]

    def generate_transposed_tables(self, domain: basix.CellType) -> list[L.LNode]:
        """Declare point-major copies of tables for loops across quadrature points.

        Padded points repeat the last point, so every value stays finite.
        """
        transposed: list[L.LNode] = []
        unique_tables = self.ir.expression.unique_tables[domain]
        for name, points in sorted(self._transposed_tables.items()):
            values = np.swapaxes(np.asarray(unique_tables[name]), -1, -2)
            pad = [(0, 0)] * (values.ndim - 1) + [(0, points - values.shape[-1])]
            symbol = L.Symbol(f"{name}_T", dtype=L.DataType.REAL)
            transposed.append(
                L.ArrayDecl(symbol, values=np.pad(values, pad, mode="edge"), const=True)
            )
        transposed = L.commented_code_list(
            transposed,
            [
                "Point-major copies of tables for evaluation across points.",
                "FE*_T dimensions: [permutation][entities][dofs][points]; points past the",
                "rule repeat its last point.",
            ],
        )
        return transposed

    def _generate_preintegrated_tensor(
        self, quadrature_rule: QuadratureRule, domain: basix.CellType
    ) -> tuple[list[L.LNode], set[int]] | None:
        """Precompute reference contractions for blocks with point-independent factors.

        Each table holds an argument table or product of two tables summed over
        quadrature points. Runtime assembly contracts these reference tensors
        with the cellwise factors, avoiding repeated output updates for each
        point. Contributions sharing a factor and output map are added into one
        reference table. The table budget bounds data for large argument spaces.
        Return the generated code and identities of the integrated IR blocks so
        the remaining quadrature contraction can omit those exact contributions.
        """
        if (
            self.ir.expression.integral_type != "cell"
            or self.ir.part != TensorPart.full
            or quadrature_rule.has_tensor_factors
            or quadrature_rule.weights.size < 2
            or self._quadrature_invariant(quadrature_rule, domain)
        ):
            return None
        integrand = self.ir.expression.integrand[(domain, quadrature_rule)]
        blocks = [
            b
            for contributions in integrand["block_contributions"].values()
            for b in contributions
            if len(b.ma_data) in (1, 2)
            and b.all_factors_piecewise
            and not b.transposed
            and len(b.factor_indices_comp_indices) == 1
            and all(
                not ma.tabledata.has_tensor_factorisation
                and not ma.tabledata.is_permuted
                and ma.tabledata.values.shape[:2] == (1, 1)
                # An interpolated table is built for each cell, so its values
                # are unknown when the kernel is generated.
                and ma.tabledata.interpolation is None
                for ma in b.ma_data
            )
        ]
        if not blocks:
            return None
        # A partial contraction adds another pass over the output. Keep small
        # mixed forms with varying argument tables fused unless enough terms
        # are removed to pay for that pass and the reference-table reads.
        # Point-independent argument tables can always collapse their loop.
        num_blocks = sum(
            len(contributions) for contributions in integrand["block_contributions"].values()
        )
        if (
            len(blocks) < num_blocks
            and len(blocks) * (quadrature_rule.weights.size - 1) < _MIN_PARTIAL_PREINTEGRATION_WORK
            and any(not ma.tabledata.is_piecewise for block in blocks for ma in block.ma_data)
        ):
            return None
        pairs = {
            tuple(ma.tabledata.name for ma in b.ma_data): tuple(ma.tabledata for ma in b.ma_data)
            for b in blocks
        }
        table_bytes = sum(
            math.prod(t.values.shape[-1] for t in pair) * 8 for pair in pairs.values()
        )
        if table_bytes > _MAX_PREINTEGRATED_TABLE_BYTES:
            return None

        tables: dict[tuple[str, ...], np.ndarray] = {}
        for names, pair in pairs.items():
            argument_values = [
                np.broadcast_to(
                    table.values[0, 0], (len(quadrature_rule.weights), table.values.shape[-1])
                )
                for table in pair
            ]
            contraction = "q,qi->i" if len(pair) == 1 else "q,qi,qj->ij"
            tables[names] = np.einsum(contraction, quadrature_rule.weights, *argument_values)

        groups: dict[_ReferenceKey, dict[_Key, _ReferenceTerm]] = collections.defaultdict(dict)
        term_counts: collections.Counter[_Key] = collections.Counter()
        layouts: dict[_ReferenceKey, _BlockLayout] = {}
        F = integrand["factorization"]
        A = self.backend.symbols.element_tensor
        shape = self.ir.expression.tensor_shape
        indices = [self.backend.symbols.argument_loop_index(k) for k in range(len(shape))]
        for block in blocks:
            data = [ma.tabledata for ma in block.ma_data]
            factor = self.get_var(
                quadrature_rule,
                domain,
                F.nodes[block.factor_indices_comp_indices[0][0]]["expression"],
            )
            assert factor is not None
            sizes = tuple(t.values.shape[-1] for t in data)
            layout = tuple((t.block_size, t.offset) for t in data)
            output = tuple(bs * index + offset for (bs, offset), index in zip(layout, indices))
            values = tables[tuple(t.name for t in data)]
            # A shared cellwise factor can multiply the sum of reference tables.
            # Merge only contributions with the same output map and dimensions.
            entries = groups[sizes, output]
            term_counts[sizes, output] += 1
            layouts[sizes, output] = layout
            key = expr_key(factor)
            # Preserve the unrolling of small constant-argument updates when
            # they are followed by a remaining quadrature contraction.
            if len(blocks) < num_blocks and all(t.is_piecewise for t in data):
                key = (key, term_counts[sizes, output])
            if key in entries:
                previous_factor, previous_values = entries[key]
                entries[key] = (previous_factor, previous_values + values)
            else:
                entries[key] = (factor, values)

        declarations: list[L.LNode] = []
        symbols: dict[_Key, L.Symbol] = {}
        loops: dict[tuple[int, ...], list[L.LNode]] = collections.defaultdict(list)
        # Unflattened updates with their (block size, offset) per argument
        updates: dict[tuple[int, ...], list[_BlockedUpdate]] = collections.defaultdict(list)
        table_bytes = 0
        for (sizes, output), entries in groups.items():
            # A full contiguous tensor has no row boundaries to preserve. One
            # linear loop lets vectorizers use contiguous loads and stores.
            # Keep existing loops for unmerged contractions: flattening can
            # worsen unrolling for small mass tensors or many table streams.
            flat = (
                sizes == tuple(shape)
                and output == tuple(indices)
                and 1 < len(entries) < term_counts[sizes, output]
            )
            table_indices = [indices[0]] if flat else indices
            terms = []
            for factor, values in entries.values():
                if flat:
                    values = values.ravel()
                key = (values.shape, values.tobytes())
                if key not in symbols:
                    symbol = L.Symbol(f"RI_{quadrature_rule.id()}_{len(symbols)}", L.DataType.REAL)
                    symbols[key] = symbol
                    declarations.append(L.ArrayDecl(symbol, values=values, const=True))
                    table_bytes += values.nbytes
                terms.append(factor * L.ArrayAccess(symbols[key], table_indices))
            target = A[indices[0]] if flat else A[L.MultiIndex(list(output), shape)]
            loop_sizes = (math.prod(sizes),) if flat else sizes
            loops[loop_sizes].append(L.AssignAdd(target, L.Sum(terms)))
            if not flat:
                contributions = list(entries.values())
                updates[loop_sizes].append((layouts[sizes, output], L.Sum(terms), contributions))
        if table_bytes > _MAX_PREINTEGRATED_TABLE_BYTES:
            return None
        tables_by_name = {
            symbol.name: decl.values
            for decl in declarations
            if isinstance(decl, L.ArrayDecl)
            for symbol in [decl.symbol]
        }
        flat_tables: dict[str, L.Symbol] = {}

        def flat_table(symbol: L.Symbol) -> L.Symbol:
            # A one-dimensional copy of a reference table, for flat loops.
            if symbol.name not in flat_tables:
                flat = L.Symbol(f"{symbol.name}_flat", L.DataType.REAL)
                values = np.asarray(tables_by_name[symbol.name]).ravel()
                declarations.append(L.ArrayDecl(flat, values=values, const=True))
                flat_tables[symbol.name] = flat
            return flat_tables[symbol.name]

        code: list[L.LNode] = []
        for sizes, body in loops.items():
            block_updates = updates.get(sizes, [])
            layout = None
            if len(sizes) == 2:
                layout = _blocked_rows([(*lay[0], *lay[1]) for lay, *_ in block_updates])
            rows = self._symmetric_blocked_contraction(
                indices, sizes, block_updates, layout, flat_table
            )
            if rows is None:
                rows = self._row_blocked_contraction(indices, sizes, block_updates, layout)
            if rows is not None:
                code.extend(rows)
                continue
            for index, size in reversed(list(zip(indices, sizes))):
                body = [L.ForRange(index, 0, size, body)]
            if len(sizes) == 1 and len(shape) == 2:
                comment = "Traverse the full tensor in contiguous storage order."
            else:
                comment = "Map argument dof indices to element tensor entries."
            code.extend([L.Comment(comment), *body])
        declarations = L.commented_code_list(
            declarations,
            [
                "Reference integrals (RI_*): argument basis values or products integrated",
                "with quadrature weights at code generation time.",
                "Contributions sharing a scalar factor and output map may share a summed table.",
            ],
        )
        code = L.commented_code_list(
            code,
            "Contract reference integrals with factors constant over quadrature points; add to A.",
        )
        return declarations + code, {id(block) for block in blocks}

    def _row_blocked_contraction(
        self,
        indices: list[L.Symbol],
        sizes: tuple[int, ...],
        updates: list[_BlockedUpdate],
        layout: tuple[int, int, dict[int, dict[int, int]]] | None,
    ) -> list[L.LNode] | None:
        """Contract a blocked rank-two tensor one test dof at a time.

        Updates of a blocked trial space interleave their components in each
        row of A, so updating A directly stores at a stride. Instead, for each
        test dof, every component block row is computed contiguously into a
        small local array, and the rows of A are then updated through a row
        buffer (see _row_buffer_updates). Returns ``None`` unless the blocks
        fill whole contiguous row ranges of A, or if there are fewer than three
        blocks, where a strided update of A is cheaper than the row buffer.
        """
        if len(updates) < 3 or layout is None:
            return None
        test, trial = indices
        n0, n1 = sizes
        local = self.new_temp_symbol("A_rows_")
        rows: dict[int, dict[int, L.LExpr]] = {
            row: {o: L.ArrayAccess(local, [L.LiteralInt(k), trial]) for o, k in cols.items()}
            for row, cols in layout[2].items()
        }
        compute = L.ForRange(
            trial,
            0,
            n1,
            [
                L.Assign(L.ArrayAccess(local, [L.LiteralInt(k), trial]), rhs)
                for k, (_, rhs, _) in enumerate(updates)
            ],
        )
        declarations, updates_of_A = self._row_buffer_updates(indices, sizes, layout, rows)
        return [
            L.Comment("Evaluate each block row contiguously for one test dof, then interleave"),
            L.Comment("each row of A in a buffer and add it to A contiguously."),
            L.ArrayDecl(local, sizes=[len(updates), n1]),
            *declarations,
            L.ForRange(test, 0, n0, [compute, *updates_of_A]),
        ]

    def _symmetric_blocked_contraction(
        self,
        indices: list[L.Symbol],
        sizes: tuple[int, ...],
        updates: list[_BlockedUpdate],
        layout: tuple[int, int, dict[int, dict[int, int]]] | None,
        flat_table: Callable[[L.Symbol], L.Symbol],
    ) -> list[L.LNode] | None:
        """Contract a symmetric blocked rank-two tensor from its upper blocks.

        When each block (q, p) of argument components equals the transpose of
        block (p, q), only blocks with p <= q are computed, into local arrays
        that are then read transposed for the others. Symmetry requires each
        factor value to multiply, in total, the transposed reference tables of
        the mirrored block, up to rounding of the tables. Used for at least
        three mirrored blocks whose local arrays fit in a small budget, so the
        saved arithmetic pays for the extra pass. Returns ``None`` otherwise.
        """
        if layout is None or sizes[0] != sizes[1] or layout[0] != layout[1]:
            return None
        bs, _, rows = layout
        if len(rows) != bs:
            return None
        row_base, column_base = min(rows), min(min(c) for c in rows.values())
        blocks = {
            (row - row_base, column - column_base): k
            for row, columns in rows.items()
            for column, k in columns.items()
        }
        if set(blocks) != {(p, q) for p in range(bs) for q in range(bs)}:
            return None
        n = sizes[0]
        kept = [(p, q) for p, q in sorted(blocks) if p <= q]
        if bs * (bs - 1) // 2 < 3 or len(kept) * n * n * 8 > _MAX_SYMMETRIC_LOCAL_BYTES:
            return None

        def totals(k: int) -> dict[int, npt.NDArray[np.float64]]:
            out: dict[int, np.ndarray] = {}
            for factor, values in updates[k][2]:
                key = self._value_key(factor)
                out[key] = out.get(key, 0) + np.asarray(values)
            return out

        for p, q in kept:
            if p == q:
                continue
            upper, lower = totals(blocks[p, q]), totals(blocks[q, p])
            if set(upper) != set(lower) or not all(
                np.allclose(lower[k], upper[k].T, rtol=1e-12, atol=1e-14 * np.abs(upper[k]).max())
                for k in upper
            ):
                return None

        test, trial = indices
        # Compute each kept block in one contiguous loop over all its entries.
        entry = L.Symbol(f"{test.name}{trial.name}", L.DataType.INT)

        def flatten(node: L.LNode) -> L.LExpr | None:
            if (
                isinstance(node, L.ArrayAccess)
                and node.array.name.startswith("RI_")
                and len(node.indices) == 2
                and _is_index(node.indices[0], test)
                and _is_index(node.indices[1], trial)
            ):
                return L.ArrayAccess(flat_table(node.array), [entry])
            return None

        rhs = {pq: _map_expressions(updates[blocks[pq]][1], flatten) for pq in kept}
        if any(_references(r, test) or _references(r, trial) for r in rhs.values()):
            return None
        locals_ = {pq: self.new_temp_symbol("A_block_") for pq in kept}
        compute = L.ForRange(
            entry,
            0,
            n * n,
            [L.Assign(L.ArrayAccess(locals_[pq], [entry]), rhs[pq]) for pq in kept],
        )
        values: dict[int, dict[int, L.LExpr]] = {}
        for row, columns in rows.items():
            values[row] = {}
            for column in columns:
                p, q = row - row_base, column - column_base
                if p <= q:
                    values[row][column] = L.ArrayAccess(locals_[p, q], [n * test + trial])
                else:
                    values[row][column] = L.ArrayAccess(locals_[q, p], [n * trial + test])
        declarations, update_rows = self._row_buffer_updates(indices, sizes, layout, values)
        return [
            L.Comment("The tensor is symmetric: compute blocks of argument components on and"),
            L.Comment("above the diagonal, and read them transposed for blocks below it."),
            *[L.ArrayDecl(local, sizes=[n * n]) for local in locals_.values()],
            *declarations,
            compute,
            L.ForRange(test, 0, n, update_rows),
        ]

    def _row_buffer_updates(
        self,
        indices: list[L.Symbol],
        sizes: tuple[int, ...],
        layout: tuple[int, int, dict[int, dict[int, int]]],
        rows: dict[int, dict[int, L.LExpr]],
    ) -> tuple[list[L.LNode], list[L.LNode]]:
        """Add blocked rows of A for one test dof through a row buffer.

        ``rows`` maps each row offset of A, then each column offset, to the
        value for test and trial dofs ``indices``. Each row is interleaved in
        a buffer and then added to A contiguously, avoiding strided updates.
        Returns the buffer declaration and the updates, to place inside a
        loop over test dofs.
        """
        shape = self.ir.expression.tensor_shape
        bs0, bs1, _ = layout
        test, trial = indices
        n1 = sizes[1]
        buffer = self.new_temp_symbol("A_row_")
        column = L.Symbol(f"{trial.name}b", L.DataType.INT)
        code: list[L.LNode] = []
        for row in sorted(rows):
            base = min(rows[row])
            code.append(
                L.ForRange(
                    trial,
                    0,
                    n1,
                    [
                        L.Assign(L.ArrayAccess(buffer, [bs1 * trial + (offset - base)]), value)
                        for offset, value in sorted(rows[row].items())
                    ],
                )
            )
            target = L.MultiIndex([bs0 * test + row, column + base], shape)
            code.append(
                L.ForRange(
                    column,
                    0,
                    bs1 * n1,
                    [L.AssignAdd(self.backend.symbols.element_tensor[target], buffer[column])],
                )
            )
        return [L.ArrayDecl(buffer, sizes=[bs1 * n1])], code

    def generate_quadrature_loop(
        self, quadrature_rule: QuadratureRule, domain: basix.CellType
    ) -> list[L.LNode]:
        """Generate quadrature loop with for this quadrature_rule."""
        preintegrated = self._generate_preintegrated_tensor(quadrature_rule, domain)
        preintegrated_code, preintegrated_blocks = preintegrated or ([], set())
        blocks = self.ir.expression.integrand[(domain, quadrature_rule)]["block_contributions"]
        if preintegrated_blocks and all(
            id(block) in preintegrated_blocks
            for contributions in blocks.values()
            for block in contributions
        ):
            return preintegrated_code

        # Generate varying partition
        definitions, intermediates_0 = self.generate_varying_partition(quadrature_rule, domain)

        plan = self.ir.expression.integrand[(domain, quadrature_rule)]["sum_factorisation"]
        if plan is not None:
            return self._sum_factorised_quadrature_loop(
                definitions, intermediates_0, quadrature_rule, domain, plan
            )

        # Generate dofblock parts, some of this will be placed before or after quadloop
        tensor_comp, intermediates_fw = self.generate_dofblock_partition(
            quadrature_rule, domain, preintegrated_blocks
        )

        invariant = self._quadrature_invariant(quadrature_rule, domain)
        prologue: list[L.LNode] = []
        epilogue: list[L.LNode] = []
        if not invariant:
            tensor_comp, prologue, epilogue = self._localize_tensor_updates(tensor_comp)
            # Blocks recovered by symmetry no longer read their factors.
            needed = referenced_symbol_names(list(tensor_comp))
            kept = []
            for fw in reversed(intermediates_fw):
                if fw.symbol.name in needed:
                    kept.append(fw)
                    needed |= referenced_symbol_names([fw])
            intermediates_fw = kept[::-1]

        # Check if we only have Section objects
        inputs: list[L.Symbol] = []
        for definition in definitions:
            assert isinstance(definition, L.Section)
            inputs += definition.output

        # Create intermediates section
        output: list[L.Symbol] = []
        declarations: list[L.Declaration] = []
        for fw in intermediates_fw:
            output += [fw.symbol]
            # No initialiser: it's unconditionally assigned below, so one
            # would be a dead store. Declared here rather than at that
            # assignment because fw must stay visible to the "Tensor
            # Computation" section that follows, outside this block's scope.
            declarations += [L.VariableDecl(fw.symbol)]
            assert fw.value is not None
            intermediates_0 += [L.Assign(fw.symbol, fw.value)]
        intermediates = [
            L.Section(
                "Integrand factors",
                intermediates_0,
                declarations,
                inputs,
                output,
                description=_INTEGRAND_FACTORS_DESCRIPTION,
            )
        ]

        iq_symbol = self.backend.symbols.quadrature_loop_index
        iq = create_quadrature_index(quadrature_rule, iq_symbol)

        code = definitions + intermediates + tensor_comp
        code = optimize(code, quadrature_rule)
        code = self._split_upper_rows(code)

        if invariant:
            return preintegrated_code + L.commented_code_list(
                code,
                [
                    "The integrand is constant across quadrature points.",
                    "Apply the summed quadrature weight once, without a point loop.",
                ],
            )

        split = self._split_quadrature_loop(code, iq, intermediates_fw, quadrature_rule)
        if split is not None:
            return preintegrated_code + prologue + split + epilogue

        return (
            preintegrated_code
            + prologue
            + [
                L.Comment(
                    f"Quadrature rule {quadrature_rule.id()}: evaluate and accumulate at "
                    f"{quadrature_rule.weights.size} points."
                ),
                L.create_nested_for_loops([iq], code),
            ]
            + epilogue
        )

    def _localize_tensor_updates(
        self, sections: list[L.Section]
    ) -> tuple[list[L.Section], list[L.LNode], list[L.LNode]]:
        """Accumulate quadrature-loop tensor updates in local arrays.

        For contractions updating several blocks of A, such as the
        components of blocked elements, updates of each block accumulate into
        their own zero-initialised array, with the trial (or only) argument
        index innermost and contiguous. Blocked elements otherwise update
        interleaved entries of A at a stride, which defeats vectorisation, and
        every quadrature point would read and write A again. After the
        quadrature loop, one pass adds the local arrays into A. Performing
        the arithmetic before touching A also lets it overlap with any memory
        traffic for A. The inner loop runs to a 32-byte multiple when every
        read indexed by it is a zero-padded element table.

        A block is skipped if its terms are exactly those of another block,
        or those with test and trial tables exchanged while its entries are
        the transposed entries of that block, with identical scalar factors
        (see _equivalent_blocks). Its update of A then reads the other local
        array, transposed if required.

        Returns the transformed sections, declarations to place before the
        quadrature loop and the final update of A to place after it.
        Sections with fewer than three distinct blocks or without a plain
        contraction loop nest are kept, and all sections are kept if the
        local arrays exceed a fixed stack budget.
        """
        A = self.backend.symbols.element_tensor
        arguments = [self.backend.symbols.argument_loop_index(k) for k in range(2)]
        scalar_bytes = np.dtype(self.backend.access.options["scalar_type"]).itemsize
        width = self._simd_width

        out: list[L.Section] = []
        prologue: list[L.LNode] = []
        epilogue: list[L.LNode] = []
        padded: dict[str, int] = {}
        total_bytes = 0
        static_tables = self._static_tables()
        for section in sections:
            nest = _contraction_nest(section, A, arguments)
            if nest is None:
                out.append(section)
                continue
            position, indices, ranges, updates = nest

            # Group the updates by element tensor entry map
            groups: dict[_Key, tuple[L.ArrayAccess, list[L.LExpr]]] = {}
            for lhs, rhs in updates:
                groups.setdefault(expr_key(lhs), (lhs, []))[1].append(rhs)
            equivalent, symmetric = self._equivalent_blocks(list(groups.values()), indices, ranges)
            if len(groups) - len(equivalent) < 3:
                # A single block already updates contiguous rows of A, in a
                # loop order chosen for it. A few blocks leave too little work
                # per entry to pay for the extra pass over local arrays, and
                # small loop bodies can lead compilers to vectorise across
                # rows with gathers and scatters.
                out.append(section)
                continue

            innermost = indices[-1]
            tables = _tables_indexed_last_by([rhs for _, rhs in updates], innermost, static_tables)
            size = ranges[innermost]
            if tables is not None and size % width:
                size += width - size % width
                for name in tables:
                    padded[name] = max(padded.get(name, 0), size)
            sizes = [ranges[index] for index in indices[:-1]] + [size]
            total_bytes += (len(groups) - len(equivalent)) * math.prod(sizes) * scalar_bytes
            if total_bytes > _MAX_LOCAL_TENSOR_BYTES:
                return sections, [], []

            body: list[L.LNode] = []
            scatter: list[L.LNode] = []
            locals_: dict[int, L.Symbol] = {}
            names = [index.name for index in indices]
            entries = [self._describe_entries(lhs, indices) for lhs, _ in groups.values()]
            for g, (lhs, rhs) in enumerate(groups.values()):
                if g in equivalent:
                    continue
                local = self.new_temp_symbol("A_local_")
                locals_[g] = local
                label = f"{local.name}[{']['.join(names)}]"
                prologue.append(L.Comment(f"{label} accumulates {entries[g]}."))
                for h, (source, transpose) in equivalent.items():
                    if source == g:
                        kind = "transpose also gives" if transpose else "values also give"
                        prologue.append(L.Comment(f"Its {kind} {entries[h]}."))
                # A single initial value, nested to the array rank, zero-fills
                # the whole array.
                prologue.append(L.ArrayDecl(local, sizes=sizes, values=np.zeros((1,) * len(sizes))))
                body += [L.AssignAdd(L.ArrayAccess(local, indices), r) for r in rhs]
            if size > ranges[innermost]:
                prologue += [
                    L.Comment(
                        f"Entries with {innermost.name} >= {ranges[innermost]} pad the loop "
                        "to whole SIMD vectors;"
                    ),
                    L.Comment("they read zero table entries and never reach A."),
                ]
            values: list[L.LExpr] = []
            for g, (lhs, _) in enumerate(groups.values()):
                source, transpose = equivalent.get(g, (g, False))
                values.append(
                    L.ArrayAccess(locals_[source], indices[::-1] if transpose else indices)
                )
                scatter.append(L.AssignAdd(lhs, values[-1]))
            n = ranges[indices[0]]
            if (
                symmetric
                and _MIN_SYMMETRIC_ROW_GROUPS * width <= n <= _MAX_SYMMETRIC_ROW_GROUPS * width
            ):
                # Split into row groups after optimisation (see _split_upper_rows)
                self._upper_locals.update(locals_[g].name for g in symmetric)
                symmetric_locals = ", ".join(locals_[g].name for g in sorted(symmetric))
                prologue += [
                    L.Comment(f"Symmetric blocks ({symmetric_locals}) are accumulated"),
                    L.Comment(f"only from the {width}-column group holding the diagonal onwards,"),
                    L.Comment("and mirrored after the loop."),
                ]
                epilogue += [
                    L.Comment("Complete symmetric blocks from their upper groups of columns."),
                    *[
                        node
                        for g in sorted(symmetric)
                        for node in _mirror_lower(locals_[g], indices, n, width)
                    ],
                ]
            for index, end in reversed(list(zip(indices, sizes))):
                body = [L.ForRange(index, 0, end, body)]
            layouts = [self._block_layout(lhs, indices) for lhs, _ in groups.values()]
            layout = None
            if len(indices) == 2 and None not in layouts:
                layout = _blocked_rows(cast(list[tuple[int, int, int, int]], layouts))
            if layout is not None:
                # Interleave rows of A in a buffer, then add them contiguously.
                rows = {
                    row: {column: values[g] for column, g in columns.items()}
                    for row, columns in layout[2].items()
                }
                shape_ = (ranges[indices[0]], ranges[indices[1]])
                declarations, scatter = self._row_buffer_updates(indices, shape_, layout, rows)
                prologue += declarations
                scatter = [L.ForRange(indices[0], 0, ranges[indices[0]], scatter)]
            else:
                for index in reversed(indices):
                    scatter = [L.ForRange(index, 0, ranges[index], scatter)]
            if any(transpose for _, transpose in equivalent.values()):
                epilogue += [
                    L.Comment("Blocks equal to the transpose of a computed block, by symmetry"),
                    L.Comment("of the integrand, read that block transposed."),
                ]
            epilogue += scatter
            statements = list(section.statements)
            statements[position] = body[0]
            out.append(
                L.Section(
                    section.name,
                    statements,
                    section.declarations,
                    section.input,
                    list(locals_.values()),
                    section.annotations,
                    section.description,
                )
            )

        if not prologue:
            return sections, [], []
        for name, size in padded.items():
            self._padded_tables[name] = max(self._padded_tables.get(name, 0), size)
        prologue = L.commented_code_list(
            prologue,
            [
                "Local blocks of the element tensor, one per block of argument components,",
                "accumulated over quadrature points and added into A after the loop.",
            ],
        )
        epilogue = L.commented_code_list(
            epilogue, "Add the local blocks into A in a single pass after the quadrature loop."
        )
        return out, prologue, epilogue

    def _split_upper_rows(self, code: list[L.LNode]) -> list[L.LNode]:
        """Contract symmetric local blocks only on and above their diagonal.

        Applies to optimised contraction nests over a test index ``i`` with a
        single trial loop over ``j`` updating a symmetric local array recorded
        by _localize_tensor_updates. Rows are taken in groups of one SIMD
        vector width ``w``. For the group starting at row ``r``, updates of
        other arrays run over all columns, while those of symmetric arrays
        run only over columns from ``r``. Every loop keeps constant bounds and
        all blocks still share their table loads. The epilogue mirrors the
        omitted entries.
        """
        if not self._upper_locals:
            return code

        def split(node: L.LNode) -> list[L.LNode]:
            if not (
                isinstance(node, L.ForRange)
                and isinstance(node.begin, L.LiteralInt)
                and node.begin.value == 0
                and isinstance(node.end, L.LiteralInt)
                and len(node.body.statements) == 1
                and isinstance(node.body.statements[0], L.ForRange)
            ):
                return [node]
            inner = node.body.statements[0]
            statements = inner.body.statements
            updates = [s.expr if isinstance(s, L.Statement) else s for s in statements]
            names = []
            for update in updates:
                if not isinstance(update, L.AssignAdd) or not isinstance(update.lhs, L.ArrayAccess):
                    return [node]
                names.append(update.lhs.array.name)
            upper = [s for s, a in zip(statements, names) if a in self._upper_locals]
            full = [s for s, a in zip(statements, names) if a not in self._upper_locals]
            if not upper or not isinstance(inner.end, L.LiteralInt):
                return [node]
            width = self._simd_width
            n, size = node.end.value, inner.end.value
            loops: list[L.LNode] = []
            for start in range(0, n, width):
                rows: list[L.LNode] = []
                if start > 0 and full:
                    rows.append(L.ForRange(inner.index, 0, start, full))
                rows.append(L.ForRange(inner.index, start, size, full + upper))
                loops.append(L.ForRange(node.index, start, min(start + width, n), rows))
            return loops

        out: list[L.LNode] = []
        for node in code:
            if isinstance(node, L.Section):
                statements = [s for statement in node.statements for s in split(statement)]
                node = L.Section(
                    node.name,
                    statements,
                    node.declarations,
                    node.input,
                    node.output,
                    node.annotations,
                    node.description,
                )
            out.append(node)
        return out

    @property
    def _simd_width(self) -> int:
        """Real scalars in one aligned SIMD vector."""
        scalar_type = np.dtype(self.backend.access.options["scalar_type"])
        real_bytes = scalar_type.itemsize
        if np.issubdtype(scalar_type, np.complexfloating):
            real_bytes //= 2
        return _LOCAL_TENSOR_ALIGNMENT_BYTES // real_bytes

    def _block_layout(
        self, lhs: L.ArrayAccess, indices: list[L.Symbol]
    ) -> tuple[int, int, int, int] | None:
        """Return (row step, row offset, column step, column offset) of a block.

        The flat entries of A updated by ``lhs`` must be affine in the test
        and trial dof indices, each within its own tensor axis.
        """
        shape = self.ir.expression.tensor_shape
        if len(shape) != 2 or len(indices) != 2:
            return None
        names = [index.name for index in indices]
        try:
            zero = dict.fromkeys(names, 0)
            base = _evaluate_index(lhs.indices, zero)
            steps = [_evaluate_index(lhs.indices, {**zero, n: 1}) - base for n in names]
            check = _evaluate_index(lhs.indices, dict.fromkeys(names, 2)) - base
        except (KeyError, TypeError, ValueError):
            return None
        if check != 2 * sum(steps) or steps[0] % shape[1] or not 0 < steps[1] < shape[1]:
            return None
        row, column = divmod(base, shape[1])
        return steps[0] // shape[1], row, steps[1], column

    def _describe_entries(self, lhs: L.ArrayAccess, indices: list[L.Symbol]) -> str:
        """Describe the entries of A updated by a block, for code comments."""
        names = [index.name for index in indices]
        # Express the flat entry as (row, column) for a rank-two tensor.
        layout = self._block_layout(lhs, indices)
        if layout is not None:
            row_step, row, column_step, column = layout
            terms = [(row_step, names[0], row), (column_step, names[1], column)]
        else:
            try:
                zero = dict.fromkeys(names, 0)
                base = _evaluate_index(lhs.indices, zero)
                steps = [_evaluate_index(lhs.indices, {**zero, n: 1}) - base for n in names]
            except (KeyError, TypeError, ValueError):
                return "a block of A"
            if len(names) > 1:
                flat = " + ".join(
                    [n if s == 1 else f"{s}*{n}" for s, n in zip(steps, names) if s]
                    + ([str(base)] if base else [])
                )
                return f"flat A entries ({flat})"
            terms = [(steps[0], names[0], base)]

        def affine(scale: int, name: str, offset: int) -> str:
            text = name if scale == 1 else f"{scale}*{name}"
            return f"{text} + {offset}" if offset else text

        return f"A entries ({', '.join(affine(*t) for t in terms)})"

    def _record_value(self, symbol: L.Symbol, value: L.LExpr, level: str = "varying") -> None:
        """Record the definition of a scalar symbol for value comparisons.

        Small polynomial definitions are expanded over their atoms, so equal
        polynomials evaluated in different orders share an id. Coefficients
        must match exactly. Expansions substitute only definitions of the
        same ``level``; symbols of other levels, such as cellwise values in
        point-varying definitions, stay atoms to bound the expansion.
        Definitions are recorded in order, so operands already have ids and
        keys never recurse through chains of definitions.
        """
        polynomial = self._polynomial(value, level)
        if polynomial is None:
            self._value_ids[symbol.name] = self._value_key(value)
        elif list(polynomial.values()) == [1] and len(monomial := next(iter(polynomial))) == 1:
            # A single atom, such as an alias, keeps the id of that atom.
            self._value_ids[symbol.name] = monomial[0]
        else:
            self._polynomials.setdefault(level, {})[symbol.name] = polynomial
            terms = sorted((monomial, repr(c)) for monomial, c in polynomial.items())
            self._value_ids[symbol.name] = self._intern(("polynomial", *terms))

    def _polynomial(self, node: L.LNode, level: str) -> _Polynomial | None:
        """Expand an expression into a polynomial over atom ids, if small.

        Returns ``{monomial: coefficient}``, with sorted atom ids as the
        monomial, or ``None`` when the expansion exceeds a fixed size.
        """
        max_terms = 64
        polynomials = self._polynomials.get(level, {})

        def add(a: _Polynomial, b: _Polynomial, sign: int = 1) -> _Polynomial:
            out = dict(a)
            for k, v in b.items():
                out[k] = out.get(k, 0) + sign * v
            return {k: v for k, v in out.items() if v != 0}

        def mul(a: _Polynomial, b: _Polynomial) -> _Polynomial | None:
            if len(a) * len(b) > max_terms:
                return None
            out: _Polynomial = {}
            for ka, va in a.items():
                for kb, vb in b.items():
                    k = tuple(sorted(ka + kb))
                    out[k] = out.get(k, 0) + va * vb
            return {k: v for k, v in out.items() if v != 0}

        def expand(node: L.LNode) -> _Polynomial | None:
            if isinstance(node, (L.LiteralFloat, L.LiteralInt)):
                return {(): node.value} if node.value != 0 else {}
            if isinstance(node, L.Symbol) and node.name in polynomials:
                return polynomials[node.name]
            if isinstance(node, (L.Add, L.Sub, L.Sum)):
                args = node.args if isinstance(node, L.Sum) else [node.lhs, node.rhs]
                total: _Polynomial = {}
                for k, arg in enumerate(args):
                    term = expand(arg)
                    if term is None:
                        return None
                    total = add(total, term, -1 if isinstance(node, L.Sub) and k else 1)
                return total if len(total) <= max_terms else None
            if isinstance(node, L.Neg):
                term = expand(node.arg)
                return None if term is None else {k: -v for k, v in term.items()}
            if isinstance(node, (L.Mul, L.Product)):
                args = node.args if isinstance(node, L.Product) else [node.lhs, node.rhs]
                out: _Polynomial | None = {(): 1}
                for arg in args:
                    term = expand(arg)
                    if term is None or out is None:
                        return None
                    out = mul(out, term)
                return out
            if isinstance(node, L.Div) and isinstance(node.rhs, (L.LiteralFloat, L.LiteralInt)):
                term = expand(node.lhs)
                return None if term is None else {k: v / node.rhs.value for k, v in term.items()}
            return {(self._value_key(node),): 1}

        result: _Polynomial | None = expand(node)
        return result

    def _value_key(self, node: L.LNode) -> int:
        """Return an id shared by structurally identical expressions.

        Recorded scalar symbols take the id of their definition, and the
        operands of commutative operations are ordered. Ids are interned so
        large expression graphs are keyed in linear time.
        """
        if isinstance(node, L.Symbol):
            if node.name not in self._value_ids:
                self._value_ids[node.name] = self._intern(("symbol", node.name))
            return self._value_ids[node.name]
        if isinstance(node, (L.LiteralFloat, L.LiteralInt)):
            return self._intern(("literal", node.value))
        keys = [self._value_key(c) for c in children(node)]
        if isinstance(node, (L.Sum, L.Product, L.Add, L.Mul)):
            keys.sort()
        return self._intern((type(node).__name__, getattr(node, "function", None), *keys))

    def _intern(self, key: _Key) -> int:
        """Return a unique integer for a hashable key."""
        return self._interned.setdefault(key, len(self._interned))

    def _equivalent_blocks(
        self,
        groups: list[tuple[L.ArrayAccess, list[L.LExpr]]],
        indices: list[L.Symbol],
        ranges: dict[L.Symbol, int],
    ) -> tuple[dict[int, tuple[int, bool]], set[int]]:
        """Map blocks equal to an earlier block, or its transpose, to that block.

        Values are compared through their terms, each a product of scalar
        factors, one test table and one trial table, so two blocks are equal
        when their terms are the same and transposed when their tables are
        exchanged. A transposed block also needs a square tensor, with entry
        maps evaluated for every dof pair to check that they are transposed.
        A block whose entries and terms are both unchanged by transposition
        is symmetric.
        Returns ``{block: (earlier block, transposed)}`` and the symmetric
        blocks.
        """
        if len(indices) != 2 or self.ir.part != TensorPart.full:
            return {}, set()
        test, trial = indices
        tables = self.backend.symbols.element_tables

        def table_key(node: L.LExpr, index: L.Symbol) -> tuple[str | int, ...] | None:
            if (
                isinstance(node, L.ArrayAccess)
                and node.array.name in tables
                and _references(node.indices[-1], index)
                and not any(_references(i, index) for i in node.indices[:-1])
            ):
                return (node.array.name, *(self._value_key(i) for i in node.indices[:-1]))
            return None

        def signature(rhs: list[L.LExpr]) -> collections.Counter[_Key] | None:
            terms: collections.Counter[_Key] = collections.Counter()
            for term in rhs:
                if not isinstance(term, L.Product):
                    return None
                rows: list[tuple[str | int, ...] | None] = []
                cols: list[tuple[str | int, ...] | None] = []
                scalars: list[int] = []
                for arg in term.args:
                    if _references(arg, test):
                        rows.append(table_key(arg, test))
                    elif _references(arg, trial):
                        cols.append(table_key(arg, trial))
                    else:
                        scalars.append(self._value_key(arg))
                if len(rows) != 1 or len(cols) != 1 or None in rows + cols:
                    return None
                terms[(tuple(sorted(scalars)), rows[0], cols[0])] += 1
            return terms

        signatures = [signature(rhs) for _, rhs in groups]
        if any(s is None for s in signatures):
            return {}, set()
        equivalent: dict[int, tuple[int, bool]] = {}
        for h, sh in enumerate(signatures):
            for g in range(h):
                if g not in equivalent and signatures[g] == sh:
                    equivalent[h] = (g, False)
                    break

        shape = self.ir.expression.tensor_shape
        n = ranges[test]
        if len(shape) != 2 or shape[0] != shape[1] or ranges[trial] != n or n > 64:
            return equivalent, set()

        def entries(lhs: L.ArrayAccess) -> tuple[tuple[int, int], ...] | None:
            try:
                return tuple(
                    divmod(_evaluate_index(lhs.indices, {test.name: i, trial.name: j}), shape[1])
                    for i in range(n)
                    for j in range(n)
                )
            except (KeyError, TypeError, ValueError):
                return None

        maps: list[tuple[tuple[int, int], ...]] = []
        for lhs, _ in groups:
            entry_map = entries(lhs)
            if entry_map is None:
                return equivalent, set()
            maps.append(entry_map)
        # Entries of a block's transpose, in the same (test, trial) dof order
        transposed: dict[tuple[tuple[int, int], ...], int] = {}
        for g, m in enumerate(maps):
            t = tuple((m[j * n + i][1], m[j * n + i][0]) for i in range(n) for j in range(n))
            transposed.setdefault(t, g)
        symmetric: set[int] = set()
        for h, m in enumerate(maps):
            source = transposed.get(m)
            if source is None or source > h or source in equivalent or h in equivalent:
                continue
            sg, sh = signatures[source], signatures[h]
            assert sg is not None and sh is not None
            swapped = collections.Counter({(s, c, r): k for (s, r, c), k in sg.items()})
            if swapped == sh:
                if source == h:
                    symmetric.add(h)
                else:
                    equivalent[h] = (source, True)
                    # Blocks equal to h are transposes of source too
                    for k, (s, transpose) in list(equivalent.items()):
                        if s == h:
                            equivalent[k] = (source, not transpose)
        return equivalent, symmetric

    def _quadrature_invariant(
        self, quadrature_rule: QuadratureRule, domain: basix.CellType
    ) -> bool:
        """Check whether every block is independent of the quadrature point."""
        if self.ir.expression.integral_type in ufl.custom_integral_types:
            return False
        integrand = self.ir.expression.integrand[(domain, quadrature_rule)]
        blocks = [b for values in integrand["block_contributions"].values() for b in values]
        return bool(blocks) and all(
            b.all_factors_piecewise and all(t in piecewise_ttypes for t in b.ttypes) for b in blocks
        )

    def _sum_factorised_quadrature_loop(
        self,
        definitions: list[L.LNode],
        intermediates: list[L.LNode],
        quadrature_rule: QuadratureRule,
        domain: basix.CellType,
        plan: SumFactorisationPlan,
    ) -> list[L.LNode]:
        """Evaluate the integrand on the tensor product rule, then contract one direction at a time.

        The fused loop updates every entry of the element tensor at every
        quadrature point, costing O(Q^d N^(rd)) for rank r and dimension d.
        With the integrand factors f cached on the whole tensor product
        rule, each direction can be contracted in turn: in 2D, for a
        bilinear form with 1D weights w0 and w1,

            g[iq1] = sum_iq0 f[iq0, iq1] w0[iq0] u0[iq0, i0] v0[iq0, j0]
            A[i0 i1, j0 j1] += sum_iq1 g[iq1] w1[iq1] u1[iq1, i1] v1[iq1, j1]

        which costs O(N^2 Q^2 + N^4 Q). Products of argument tables and the
        1D weights are precomputed in the IR. Definitions annotated with
        `factorize` are evaluated on the whole rule before the integrand.
        """
        integrand = self.ir.expression.integrand[(domain, quadrature_rule)]
        F = integrand["factorization"]
        iq = create_quadrature_index(quadrature_rule, self.backend.symbols.quadrature_loop_index)
        rule_id = quadrature_rule.id()

        prior: list[L.LNode] = []
        pointwise: list[L.Section] = []
        for definition in definitions:
            assert isinstance(definition, L.Section)
            if L.Annotation.factorize in definition.annotations:
                prior += definition.statements
            else:
                pointwise.append(definition)
        inputs = [symbol for definition in pointwise for symbol in definition.output]

        # Each batch caches its integrand factors on the whole rule, then
        # contracts them. Batches evaluate the integrand anew, each pruned to
        # what it caches, in a scope that lets the next reuse its stack.
        batched = len(plan.batches) > 1
        code = list(prior)
        if prior:
            code = [
                L.Comment("=== Sum factorisation: geometry and coefficient evaluation ==="),
                L.Comment(
                    "Replace one dof index at a time by a quadrature-point index "
                    "using one-dimensional contractions."
                ),
                *code,
            ]
        caches: dict[int, L.Symbol] = {}
        # Cached integrand factors, by factorisation graph node
        factor_exprs: dict[int, L.LExpr] = {}
        # Caches and stage arrays store the last direction padded to whole
        # SIMD vectors (see _padded_point_sizes); padding entries stay zero.
        padded = self._padded_point_sizes(iq.sizes)
        self._sum_factorisation_sizes = padded
        cache_index = L.MultiIndex([iq.local_index(d) for d in range(iq.dim)], padded)
        groups = itertools.count()
        self._contraction_row_plans = {}
        self._row_classes = {}
        self._stacked_caches = {}
        num_cached = math.prod(padded)
        for batch in plan.batches:
            new: list[int] = []
            for group in batch:
                for term in group.terms:
                    if term.factor not in caches and term.factor not in factor_exprs:
                        node = F.nodes[term.factor]["expression"]
                        factor_expr = self.get_var(quadrature_rule, domain, node)
                        assert factor_expr is not None
                        factor_exprs[term.factor] = factor_expr
                        new.append(term.factor)
            self._plan_row_classes(batch, iq, rule_id, factor_exprs)
            stores: list[tuple[L.Symbol, L.LNode]] = []
            sizes: dict[str, int] = {}
            for factor in new:
                if factor in self._stacked_caches:
                    cache, row, num_rows = self._stacked_caches[factor]
                    # The rows lie side by side before the points of the last direction
                    points = [iq.local_index(d) for d in range(iq.dim)]
                    index = L.MultiIndex(
                        [*points[:-1], row, points[-1]], [*padded[:-1], num_rows, padded[-1]]
                    ).global_index
                else:
                    cache = L.Symbol(f"fq{len(caches)}_{rule_id}", dtype=L.DataType.SCALAR)
                    caches[factor] = cache
                    index = cache_index.global_index
                sizes[cache.name] = sizes.get(cache.name, 0) + num_cached
                stores.append((cache, L.Assign(cache[index], factor_exprs[factor])))
            contractions: list[L.LNode] = []
            for group in batch:
                contractions += self._sum_factorised_contraction(
                    plan, group, iq, caches, factor_exprs, next(groups)
                )
            # Factors only blocks recovered by symmetry read are not cached
            read = referenced_symbol_names(contractions)
            kept = [(cache, assign) for cache, assign in stores if cache.name in read]
            batch_caches = list({cache.name: cache for cache, _ in kept}.values())
            store = [assign for _, assign in kept]
            pruned = len(kept) < len(stores)

            evaluation: list[L.LNode] = [
                *pointwise,
                L.Section(
                    "Integrand factors",
                    intermediates + store,
                    [],
                    inputs,
                    batch_caches,
                    description=_INTEGRAND_FACTORS_DESCRIPTION,
                ),
            ]
            if batched or pruned:
                evaluation = copy.deepcopy(evaluation)
            evaluation = optimize(evaluation, quadrature_rule)
            if batched or pruned:
                evaluation = prune_dead_scalars(evaluation, scalar_declaration_names(evaluation))

            batch_code: list[L.LNode] = [
                L.Comment("=== Cached integrand factors ==="),
                L.Comment(
                    "fq* contains geometry and coefficient factors; argument basis tables "
                    "and one-dimensional quadrature weights enter the contractions below."
                ),
                L.Comment(f"Point-grid shape: {iq.sizes}; the last direction is contiguous."),
            ]
            if padded != iq.sizes:
                batch_code.append(
                    L.Comment(
                        f"Stored with the last direction padded to {padded[-1]} points, "
                        "zero beyond the rule, so contractions run over whole SIMD vectors."
                    )
                )
            batch_code += [
                L.ArrayDecl(
                    cache,
                    sizes=sizes[cache.name],
                    values=np.zeros((1,)) if padded != iq.sizes else None,
                )
                for cache in batch_caches
            ]
            batch_code += [
                L.Comment("=== Pointwise geometry and integrand evaluation ==="),
                L.Comment(
                    "Read the evaluated fields, compute scalar integrand factors "
                    "at each quadrature point, and store them in fq*."
                ),
                self._point_loop(iq, cache_index, evaluation),
                *contractions,
            ]
            code += [L.Scope(batch_code)] if batched else batch_code
        # Clang's vectorisation of loops across their inner loops is left to
        # its own judgement here: it helps as often as it hurts
        _allow_vectorizing_across(code)
        # The stack limit applies to each rule, so a scope per rule lets the
        # next reuse the stack of this one's arrays
        return [L.Scope(code)]

    def _point_loop(
        self, iq: L.MultiIndex, cache_index: L.MultiIndex, evaluation: list[L.LNode]
    ) -> L.LNode:
        """Loop over the points of a tensor-product rule, flattened if possible.

        The evaluation usually reads its tables and stores its factors at the
        flattened point index. Then one loop over all points replaces the
        nest over the directions, whose innermost loop over a few points of
        one direction is too short to vectorise. Otherwise, e.g. when the
        cached factors are stored padded or the rule fits one SIMD vector,
        the nest is kept.
        """
        nested: L.LNode = L.create_nested_for_loops([iq], evaluation)
        if cache_index.sizes != iq.sizes or math.prod(iq.sizes) <= self._simd_width:
            return nested
        point = self.backend.symbols.quadrature_loop_index
        keys = {expr_key(iq.global_index), expr_key(cache_index.global_index)}
        directions = {iq.loop_index(d).name for d in range(iq.dim)}

        def flatten(node: L.LNode) -> L.LExpr | None:
            if isinstance(node, L.MultiIndex) and [
                s.name for s in node.symbols if isinstance(s, L.Symbol)
            ] == sorted(directions):
                return point
            if (
                isinstance(node, L.LExpr)
                and not isinstance(node, L.Symbol)
                and expr_key(node) in keys
            ):
                return point
            return None

        flat = _map_expressions(evaluation, flatten)
        if directions & referenced_symbol_names(flat):
            return nested
        return L.ForRange(point, 0, math.prod(iq.sizes), flat, vectorize_across=True)

    def _whole_vectors(self, length: int) -> bool:
        """Whether a loop of this length runs as whole SIMD vectors.

        Such loops are kept rolled: unrolled completely, the compiler may
        leave them scalar, while shorter or ragged ones gain nothing from it.
        """
        return length % self._simd_width == 0

    def _padded_point_sizes(self, sizes: list[int]) -> list[int]:
        """Pad the contiguous last direction of a point grid to whole SIMD vectors.

        Contractions loop over the stored points of the later directions; a
        last direction of, say, 7 points leaves a scalar remainder in every
        such loop. Padding is applied when the last direction already
        exceeds one vector and costs at most a quarter more storage.
        """
        width = self._simd_width
        n = sizes[-1]
        if len(sizes) < 2 or n <= width or n % width == 0:
            return list(sizes)
        padded = n + width - n % width
        if 4 * (padded - n) > n:
            return list(sizes)
        return [*sizes[:-1], padded]

    def _sum_factorised_constant_direction(
        self,
        plan: SumFactorisationPlan,
        group: ContractionGroup,
        iq: L.MultiIndex,
        caches: dict[int, L.Symbol],
    ) -> list[L.LNode] | None:
        """Contract small linear forms through point-independent directions first.

        When B0 is independent of q0, first sum f(q0, q1) over q0,
        project that sum onto B1(q1, j1), and multiply by B0(j0) only
        when updating A. The scalar expansion is bounded by four points
        and four argument dofs per contribution.
        """
        if iq.dim != 2 or len(group.terms[0].tables) != 1 or math.prod(iq.sizes) > 4:
            return None
        terms = {term.stage_keys[-1]: term for term in group.terms}
        tables: dict[_Key, list[npt.NDArray[np.float64]]] = {}
        constant: dict[_Key, list[int]] = {}
        for key, term in terms.items():
            basis_tables = [plan.tables[plan.weighted_table(d, term.tables)] for d in range(iq.dim)]
            if math.prod(table.shape[1] for table in basis_tables) > 4:
                return None
            axes = [d for d, table in enumerate(basis_tables) if np.all(table == table[:1])]
            if not axes:
                return None
            tables[key], constant[key] = basis_tables, axes

        code: list[L.LNode] = [
            L.Comment("=== Sum factorisation: linear-form contractions ==="),
            L.Comment("Contract a linear form through point-independent basis directions first."),
            L.Comment(
                "sf_sum* sums cached integrand values over those directions; "
                "sf_projection* applies the remaining weighted basis tables."
            ),
        ]
        projected = {}
        for key, term in terms.items():
            active = [d for d in range(iq.dim) if d not in constant[key]]
            sizes = [1 if d in constant[key] else iq.sizes[d] for d in range(iq.dim)]
            values = {}
            for index in itertools.product(*(range(n) for n in sizes)):
                points = [
                    range(iq.sizes[d]) if d in constant[key] else [index[d]] for d in range(iq.dim)
                ]
                summands = [
                    caches[term.factor][L.MultiIndex(list(point), iq.sizes)]
                    for point in itertools.product(*points)
                ]
                symbol = self.new_temp_symbol("sf_sum")
                code.append(L.VariableDecl(symbol, L.Sum(summands)))
                values[index] = symbol
            for d in active:
                previous, sizes = sizes, list(sizes)
                sizes[d] = tables[key][d].shape[1]
                next_values = {}
                for index in itertools.product(*(range(n) for n in sizes)):
                    summands = []
                    for point in range(previous[d]):
                        source_index = list(index)
                        source_index[d] = point
                        summands.append(
                            values[tuple(source_index)]
                            * L.LiteralFloat(float(tables[key][d][point, index[d]]))
                        )
                    symbol = self.new_temp_symbol("sf_projection")
                    code.append(L.VariableDecl(symbol, L.Sum(summands)))
                    next_values[index] = symbol
                values = next_values
            projected[key] = values

        code += [
            L.Comment("--- Element tensor updates ---"),
            L.Comment(
                "Multiply by the constant-direction weighted basis factors "
                "and add the contributions to A."
            ),
        ]
        for row in group.rows:
            sizes = [table.shape[1] for table in tables[row.single[0].stage_keys[-1]]]
            for index in itertools.product(*(range(n) for n in sizes)):
                summands = []
                for term in row.single:
                    key = term.stage_keys[-1]
                    projection_index = tuple(
                        0 if d in constant[key] else index[d] for d in range(iq.dim)
                    )
                    scale = math.prod(tables[key][d][0, index[d]] for d in constant[key])
                    summands.append(projected[key][projection_index] * L.LiteralFloat(float(scale)))
                value = self.new_temp_symbol("sf_value")
                code.append(L.VariableDecl(value, L.Sum(summands)))
                dofs = [L.MultiIndex([L.LiteralInt(i) for i in index], sizes)]
                for target in row.targets:
                    code.append(L.AssignAdd(self._element_tensor_entry(target, dofs), value))
        return [L.Scope(code)]

    def _sum_factorised_small_matrix(
        self,
        plan: SumFactorisationPlan,
        group: ContractionGroup,
        iq: L.MultiIndex,
        caches: dict[int, L.Symbol],
    ) -> list[L.LNode] | None:
        """Share signed basis columns in Q1 matrix contractions on two-point rules.

        Expand at most eight points and eight dofs per argument. Cache each
        directional projection by its actual table columns, with signs
        moved to the final sum. Repeated columns and matrix entries then
        share work, including symmetric entries without assuming symmetry
        of the form. Directions with fewer distinct signed columns are
        contracted first. Higher-degree contractions retain their loops.
        """
        # Constant derivative directions offer substantial column reuse.
        # Pure value tables already work well with the loop contraction,
        # and a large expansion overflows the instruction cache.
        if not unrolls_matrix_contraction(group, iq.sizes):
            return None
        sizes = [
            create_dof_index(td, self.backend.symbols.argument_loop_index(i)).sizes
            for i, td in enumerate(group.terms[0].tables)
        ]
        code: list[L.LNode] = [
            L.Comment("=== Sum factorisation: Q1 matrix contractions and tensor updates ==="),
            L.Comment(
                "Each sf_projection* sums one reference direction, including its "
                "quadrature weights and argument basis values or derivatives."
            ),
            L.Comment(
                "Columns equal up to sign share projections; signs are restored in sf_value*. "
                "Identical entry sums are reused, including matching transposed entries."
            ),
        ]
        stages: dict[_Key, L.Symbol] = {}

        def project(
            factor: int,
            columns: tuple[tuple[float, ...], ...],
            points: tuple[int, ...],
            order: tuple[int, ...],
        ) -> L.Symbol:
            key = (factor, columns, points, order)
            if key in stages:
                return stages[key]
            assert columns
            summands = []
            constant = len(set(columns[-1])) == 1
            for q, weight in enumerate(columns[-1]):
                if weight:
                    value = (
                        project(factor, columns[:-1], (q, *points), order)
                        if len(columns) > 1
                        else caches[factor][
                            L.MultiIndex(
                                [dict(zip(order, [q, *points]))[d] for d in range(iq.dim)], iq.sizes
                            )
                        ]
                    )
                    summands.append(value if constant else value * L.LiteralFloat(weight))
            symbol: L.Symbol = self.new_temp_symbol("sf_projection")
            code.append(
                L.Comment(
                    f"Project {caches[factor].name} over direction {order[len(columns) - 1]}; "
                    f"stage {len(columns)} of contraction order {order}."
                )
            )
            value = L.Sum(summands)
            if constant:
                value = value * L.LiteralFloat(columns[-1][0])
            code.append(L.VariableDecl(symbol, value))
            stages[key] = symbol
            return symbol

        basis_tables: dict[_Key, list[npt.NDArray[np.float64]]] = {}
        orders: dict[_Key, tuple[int, ...]] = {}
        for term in group.terms:
            key = term.stage_keys[-1]
            tables = []
            counts = []
            for d in range(iq.dim):
                try:
                    table = plan.tables[plan.weighted_table(d, term.tables)]
                except KeyError:
                    outer = plan.tables[plan.weighted_table(d, term.tables[:1])]
                    factors = term.tables[1].tensor_factors
                    assert factors is not None
                    table = outer[:, :, None] * factors[d].array.reshape((2, 1, 2))
                tables.append(table)
                canonical = set()
                for i, j in itertools.product(range(2), repeat=2):
                    canonical.add(_signed_column(table[:, i, j])[1])
                counts.append(len(canonical))
            basis_tables[key] = tables
            orders[key] = tuple(sorted(range(iq.dim), key=lambda d: (counts[d], -d)))

        values = {}
        for row in group.rows:
            terms = row.contributions
            for indices in itertools.product(*(range(math.prod(shape)) for shape in sizes)):
                dofs = [tuple(np.unravel_index(i, shape)) for i, shape in zip(indices, sizes)]
                contributions: collections.Counter[L.Symbol] = collections.Counter()
                for term in terms:
                    columns: list[tuple[float, ...]] = []
                    sign = 1
                    order = orders[term.stage_keys[-1]]
                    for d in order:
                        table = basis_tables[term.stage_keys[-1]][d]
                        column_sign, column = _signed_column(table[:, dofs[0][d], dofs[1][d]])
                        sign *= column_sign
                        columns.append(column)
                    projection = project(term.factor, tuple(columns), (), order)
                    contributions[projection] += sign
                key = tuple(sorted(((v.name, n) for v, n in contributions.items() if n)))
                if key not in values:
                    value = self.new_temp_symbol("sf_value")
                    summands = [v * L.LiteralFloat(float(n)) for v, n in contributions.items() if n]
                    code.append(
                        L.Comment(
                            f"--- Matrix entry {tuple(indices)}: combine contributions "
                            "and accumulate into A ---"
                        )
                    )
                    code.append(L.VariableDecl(value, L.Sum(summands)))
                    values[key] = value
                value = values[key]
                B_indices = [
                    L.MultiIndex([L.LiteralInt(int(i)) for i in dof], shape)
                    for dof, shape in zip(dofs, sizes)
                ]
                for target in row.targets:
                    code.append(L.AssignAdd(self._element_tensor_entry(target, B_indices), value))
        return [L.Scope(code)]

    def _sum_factorised_contraction(
        self,
        plan: SumFactorisationPlan,
        group: ContractionGroup,
        iq: L.MultiIndex,
        caches: dict[int, L.Symbol],
        factor_exprs: dict[int, L.LExpr],
        group_id: int,
    ) -> list[L.LNode]:
        """Contract cached integrand factors with the argument 1D tables, direction by direction.

        All terms share the same dof loops. Stage arrays shared by several
        terms are computed once. In the last direction, each element tensor
        entry is a sum over the points of the terms' contributions; terms
        sharing the 1D tables of all but the last argument, such as the
        cross terms of a Laplacian on a non-affine cell, are first combined
        over the last argument's table,

            h[q, j] = sum_t g_t[q] B_t[q, j]
            A[i, j] += sum_q Bw[q, i] h[q, j]

        so each entry takes one product per group of terms instead of two
        per term. Blocks receiving the same contributions, such as the
        components of a vector Laplacian, share one sum.
        """
        constant_direction = self._sum_factorised_constant_direction(plan, group, iq, caches)
        if constant_direction is not None:
            return constant_direction
        small_matrix = self._sum_factorised_small_matrix(plan, group, iq, caches)
        if small_matrix is not None:
            return small_matrix
        B_indices = [
            create_dof_index(td, self.backend.symbols.argument_loop_index(i))
            for i, td in enumerate(group.terms[0].tables)
        ]

        # Rows equal to the transpose of an earlier row are not contracted:
        # that row's sums also update their blocks, with the test and trial
        # dofs exchanged. Stages only they read are not formed.
        rows = self._contraction_rows(group, iq, factor_exprs)
        classes = self._row_classes.get(id(group), [])
        dim = iq.dim
        outer_indices, inner_index = B_indices[:-1], B_indices[-1]
        last = dim - 1
        num_points = iq.sizes[last]
        num_inner = inner_index.sizes[last]
        q, j = iq.loop_index(last), inner_index.loop_index(last)

        def dof_loops(
            direction: int, body: list[L.LNode], indices: list[L.MultiIndex]
        ) -> list[L.LNode]:
            # Last argument innermost, so the innermost loop is contiguous in A
            for B_index in reversed(indices):
                index = B_index.loop_index(direction)
                if direction == last and num_points <= 3 and B_index.sizes[direction] <= 3:
                    body = unroll_loop(body, index, B_index.sizes[direction])
                    continue
                body = [L.ForRange(index, 0, B_index.sizes[direction], body)]
            return body

        def weighted(
            direction: int,
            tables: list[UniqueTableReferenceT],
            quadrature_index: L.LExpr,
            dof_indices: Sequence[L.LExpr],
        ) -> L.ArrayAccess:
            """Access the product of 1D tables and the 1D quadrature weights."""
            table = self.backend.symbols.element_tables[plan.weighted_table(direction, tables)]
            return table[(quadrature_index, *dof_indices)]

        def factor(
            td: UniqueTableReferenceT, direction: int, quadrature_index: L.LExpr, dof_index: L.LExpr
        ) -> L.ArrayAccess:
            """Access a 1D table."""
            access, _ = self.backend.access.tensor_factor_access(
                td, direction, quadrature_index, dof_index
            )
            return access

        def total(values: list[L.LExpr]) -> L.LExpr:
            return values[0] if len(values) == 1 else L.Sum(values)

        def nest(row_ids: list[int], cls: _RowClass | None) -> tuple[list[L.LNode], list[L.LNode]]:
            """Contract some rows in one loop nest.

            For a class of rows (see `_plan_row_classes`), contract its first
            row's terms, reading each row's factors from stacked caches and
            updating its blocks through tables of their offsets in A.
            """
            # Stages only rows recovered by symmetry read are not formed
            contributions = {
                term.stage_keys[-1] for k in row_ids for term in rows[k].row.contributions
            }
            contracted = [term for term in group.terms if term.stage_keys[-1] in contributions]
            num_rows = 1 if cls is None else len(cls.rows)

            def base(term: ContractionTerm) -> _Stage:
                """Return the cache of a term's integrand factor on the whole rule."""
                if cls is not None:
                    return _Stage(self._stacked_caches[term.factor][0])
                return _Stage(caches[term.factor])

            def entry(k: int, t: int, transpose: bool) -> L.ArrayAccess:
                """Return the entry of A that row k's t-th block, or transposed block, updates."""
                indices = B_indices[::-1] if transpose else B_indices
                targets = rows[k].transposed if transpose else rows[k].row.targets
                if cls is None:
                    return self._element_tensor_entry(targets[t], indices)
                members = [
                    (rows[m].transposed if transpose else rows[m].row.targets)[t] for m in cls.rows
                ]
                offsets = self._class_offsets(members, cls.counter)
                return self._element_tensor_entry(targets[t], indices, offsets)

            # level_code[s] runs inside the dof loops of directions <= s, and
            # pre_code before those of direction 0. A stage array g_s holds a
            # cache contracted over directions < s, on the points of directions
            # >= s. Where some arguments' tables are constant in direction s,
            # the stage leaves them out and holds, for every dof of the other
            # arguments, a sum that the constant tables then scale. It is
            # contracted once, before the dof loops of direction s, rather than
            # again for each dof of the constant arguments.
            level_code: list[list[L.LNode]] = [[] for _ in range(dim)]
            pre_code: list[L.LNode] = []
            declarations: list[L.LNode] = []
            stages: dict[_Key, _Stage] = {}
            for term in contracted:
                stage = base(term)
                keys = term.stage_keys
                for s in range(last):
                    if keys[s + 1] not in stages:
                        stride = num_rows * contraction_stage_size(s, self._sum_factorisation_sizes)
                        constant = constant_arguments(term.tables, s)
                        varying = [a for a in range(len(term.tables)) if a not in constant]
                        dof_indices = [B_indices[a].loop_index(s) for a in varying]
                        num_dofs = [B_indices[a].sizes[s] for a in varying]
                        # Where the stage holds each varying dof's sum, the current one
                        start: L.LExpr | int = 0
                        if constant:
                            for index, n in zip(dof_indices, num_dofs):
                                start = start * n + index
                            start = start * stride
                        array = L.Symbol(
                            f"{stage.array.name}_{group_id}_g{s + 1}_{len(stages)}",
                            dtype=L.DataType.SCALAR,
                        )
                        declarations.append(
                            L.ArrayDecl(
                                array, sizes=math.prod(num_dofs) * stride if constant else stride
                            )
                        )
                        m = L.Symbol(f"iqm{s}", dtype=L.DataType.INT)
                        qs = iq.loop_index(s)
                        scale = self.new_temp_symbol("basis", dtype=L.DataType.REAL)
                        basis = weighted(s, [term.tables[a] for a in varying], qs, dof_indices)
                        # Accumulate independent entries along the contiguous
                        # remaining points, preserving the quadrature order of
                        # each entry. When they fill whole SIMD vectors and the
                        # direction has a vector's worth of points, one plain
                        # loop kept rolled vectorises whole; otherwise the
                        # entries of each last-direction row are written out.
                        # The rows of a class lie side by side in each last-direction
                        # stretch: written out together, their entries pack into
                        # whole vectors scaled by the same table value.
                        rolled = (
                            num_rows == 1
                            and self._whole_vectors(stride)
                            and iq.sizes[s] >= self._simd_width
                        )
                        width = 1 if rolled else num_rows * self._sum_factorisation_sizes[-1]
                        indices = [m * width + lane for lane in range(width)]
                        # The long written-out stages of a class of rows each
                        # begin at a compiler barrier: their input is complete
                        # there, and the barrier saves compile time. Outside
                        # classes, kernels are short and timing shows barriers
                        # slow them.
                        description = (
                            f"{array.name}: sum {stage.array.name} over reference direction {s} "
                            "with its quadrature weights and argument basis products."
                        )
                        code: list[L.LNode] = [
                            L.CompilerBarrier(description)
                            if num_rows > 1
                            else L.Comment(description)
                        ]
                        first_point = iq.sizes[s] == 3
                        if first_point:
                            # Initialise a three-point reduction from its first
                            # point, leaving a two-point loop and no zeroing pass.
                            initial_basis = substitute(basis, qs, L.LiteralInt(0))
                            code += [
                                L.VariableDecl(scale, initial_basis),
                                L.ForRange(
                                    m,
                                    0,
                                    stride // width,
                                    [
                                        L.Assign(array[start + index], stage[index] * scale)
                                        for index in indices
                                    ],
                                    keep_rolled=rolled,
                                ),
                            ]
                        else:
                            code.append(
                                L.ForRange(
                                    m,
                                    0,
                                    stride,
                                    [L.Assign(array[start + m], 0.0)],
                                    keep_rolled=rolled,
                                )
                            )
                        scale_assignment = L.Assign if first_point else L.VariableDecl
                        code.append(
                            L.ForRange(
                                qs,
                                int(first_point),
                                iq.sizes[s],
                                [
                                    scale_assignment(scale, basis),
                                    L.ForRange(
                                        m,
                                        0,
                                        stride // width,
                                        [
                                            L.AssignAdd(
                                                array[start + index],
                                                stage[qs * stride + index] * scale,
                                            )
                                            for index in indices
                                        ],
                                        keep_rolled=rolled,
                                    ),
                                ],
                            )
                        )
                        if constant:
                            code.insert(
                                1,
                                L.Comment(
                                    "The tables of arguments "
                                    + ", ".join(str(a) for a in constant)
                                    + " are constant in this direction; they scale the sum "
                                    "where it is read, so it is formed once for all their dofs."
                                ),
                            )
                            for index, n in reversed(list(zip(dof_indices, num_dofs))):
                                code[2:] = [L.ForRange(index, 0, n, code[2:])]
                            (level_code[s - 1] if s > 0 else pre_code).extend(code)
                            factors = [
                                factor(
                                    term.tables[a], s, L.LiteralInt(0), B_indices[a].local_index(s)
                                )
                                for a in constant
                            ]
                            stages[keys[s + 1]] = _Stage(array, start, L.float_product(factors))
                        else:
                            level_code[s].extend(code)
                            stages[keys[s + 1]] = _Stage(array)
                    stage = stages[keys[s + 1]]

            def last_stage(term: ContractionTerm) -> _Stage:
                """Return the cache of a term contracted over all but the last direction."""
                stage = stages[term.stage_keys[last]] if last > 0 else base(term)
                if cls is None:
                    return stage
                # A class's stages hold its rows before the last direction's points
                return stage.shifted(cls.counter * self._sum_factorisation_sizes[-1])

            # pre_rows runs inside the dof loops of directions < last, before
            # the last direction's; row_code inside those of the other arguments
            pre_rows: list[L.LNode] = []
            row_code: list[L.LNode] = []

            def stage_value(term: ContractionTerm, halved: set[int]) -> L.LExpr:
                # Contributions with equal test and trial tables count half in S.
                # Scaling the stage keeps the product independent of the last dof.
                value = last_stage(term)[q]
                return (
                    L.float_product([L.LiteralFloat(0.5), value]) if id(term) in halved else value
                )

            for k in row_ids:
                row, transposed, halved, symmetric = rows[k]
                combined = []
                for members in row.combined:
                    tables = members[0].tables
                    outer = [
                        weighted(last, tables[:1], q, [outer_indices[0].local_index(last)]),
                        *[
                            factor(td, last, q, index.local_index(last))
                            for td, index in zip(tables[1:-1], outer_indices[1:])
                        ],
                    ]
                    # h[q, j] = sum over the group of stage[q] * table[q, j]
                    h = self.new_temp_symbol("h")
                    declarations.append(L.ArrayDecl(h, sizes=num_points * num_inner))
                    value = total(
                        [
                            stage_value(member, halved) * factor(member.tables[-1], last, q, j)
                            for member in members
                        ]
                    )
                    pre_rows.append(
                        L.Comment(
                            f"{h.name}[q,j] combines terms sharing outer-argument tables: "
                            "sum_t g_t[q] B_t[q,j] in the final direction."
                        )
                    )
                    pre_rows.append(
                        L.ForRange(
                            q,
                            0,
                            num_points,
                            [
                                L.ForRange(
                                    j,
                                    0,
                                    num_inner,
                                    [L.Assign(h[q * num_inner + j], value)],
                                    keep_rolled=self._whole_vectors(num_inner)
                                    and num_points >= self._simd_width,
                                )
                            ],
                        )
                    )
                    combined.append((outer, h))

                def update(dof: L.LExpr) -> L.LExpr:
                    """Return one entry's contribution at the current quadrature point."""
                    values = [
                        L.float_product([*outer, h[q * num_inner + dof]]) for outer, h in combined
                    ]
                    indices = [index.local_index(last) for index in outer_indices] + [dof]
                    values += [
                        stage_value(term, halved) * weighted(last, term.tables, q, indices)
                        for term in row.single
                    ]
                    return total(values)

                acc = self.new_temp_symbol("acc")
                declarations.append(L.ArrayDecl(acc, sizes=num_inner))
                # Each dof has an independent accumulator. Exposing the fixed-size
                # row lets the compiler pack the updates without reassociating sums.
                row_body: list[L.LNode] = []
                if num_points <= 3:
                    # Expose short quadrature reductions so each row entry can
                    # stay in a register under ordinary optimisation flags.
                    for point in range(num_points):
                        value = L.LiteralInt(point)
                        for dof in range(num_inner):
                            contribution = substitute(update(L.LiteralInt(dof)), q, value)
                            assign = L.Assign if point == 0 else L.AssignAdd
                            row_body.append(assign(acc[dof], contribution))
                elif num_points > self._simd_width and self._whole_vectors(num_inner):
                    # A row filling whole SIMD vectors accumulates as vectors in a
                    # loop kept rolled. Written out per entry over a quadrature
                    # loop too long to unroll, the compiler keeps scalar
                    # accumulators in memory whose stores the vector update of A
                    # then cannot forward.
                    row_body += [
                        L.ForRange(
                            j,
                            0,
                            num_inner,
                            [L.Assign(acc[j], L.LiteralFloat(0.0))],
                            keep_rolled=True,
                        ),
                        L.ForRange(
                            q,
                            0,
                            num_points,
                            [
                                L.ForRange(
                                    j,
                                    0,
                                    num_inner,
                                    [L.AssignAdd(acc[j], update(j))],
                                    keep_rolled=True,
                                )
                            ],
                        ),
                    ]
                else:
                    row_body += [
                        L.ForRange(j, 0, num_inner, [L.Assign(acc[j], L.LiteralFloat(0.0))]),
                        L.ForRange(
                            q,
                            0,
                            num_points,
                            [
                                L.AssignAdd(acc[dof], update(L.LiteralInt(dof)))
                                for dof in range(num_inner)
                            ],
                        ),
                    ]
                store = [L.AssignAdd(entry(k, t, False), acc[j]) for t in range(len(row.targets))]
                store += [L.AssignAdd(entry(k, t, True), acc[j]) for t in range(len(transposed))]
                row_body.append(L.ForRange(j, 0, num_inner, store))
                notes = []
                if symmetric:
                    notes.append(
                        "By symmetry of the integrand, the row sums half of each block, "
                        "and adds it and its transpose to the blocks."
                    )
                elif transposed:
                    notes.append(
                        "By symmetry of the integrand, the row also gives blocks equal "
                        "to its transpose, with test and trial dofs exchanged."
                    )
                row_code += [
                    L.Comment("--- Final-direction contraction and element tensor updates ---"),
                    L.Comment(
                        f"Contract the final reference direction {last} into {acc.name}; "
                        "each entry sums contributions at its quadrature points."
                    ),
                    L.Comment(
                        "Add the resulting dof row to A in flattened argument order; "
                        "reuse the row for blocks with identical contributions."
                    ),
                    *(L.Comment(note) for note in notes),
                    *row_body,
                ]

            body = pre_rows + dof_loops(last, row_code, outer_indices)
            if cls is not None:
                body = [L.ForRange(cls.counter, 0, num_rows, body)]
            if num_points <= 3:
                # Literal dof and point indices expose exact zeros and units in
                # the small weighted tables. Remove those products here rather
                # than relying on reassociation flags in the native compiler.
                def fold(node: L.LNode) -> L.LExpr | None:
                    if getattr(node, "dtype", None) == L.DataType.INT:
                        return None
                    if isinstance(node, L.ArrayAccess) and node.array.name in plan.tables:
                        try:
                            indices = tuple(_evaluate_index(index, {}) for index in node.indices)
                        except (KeyError, ValueError):
                            return None
                        value = float(plan.tables[node.array.name][indices])
                        return L.LiteralFloat(value) if value in (-1.0, 0.0, 1.0) else None
                    if isinstance(node, (L.Mul, L.Product)):
                        args = node.args if isinstance(node, L.Product) else [node.lhs, node.rhs]
                        values = [_map_expressions(arg, fold) for arg in args]
                        if any(L.is_zero_lexpr(value) for value in values):
                            return L.LiteralFloat(0.0)
                        if any(L.is_one_lexpr(value) for value in values):
                            return L.float_product(values)
                        return L.Product(values) if isinstance(node, L.Product) else L.Mul(*values)
                    if isinstance(node, (L.Add, L.Sum)):
                        args = node.args if isinstance(node, L.Sum) else [node.lhs, node.rhs]
                        values = [_map_expressions(arg, fold) for arg in args]
                        values = [value for value in values if not L.is_zero_lexpr(value)]
                        if not values:
                            return L.LiteralFloat(0.0)
                        if len(values) == 1:
                            return values[0]
                        return L.Sum(values) if isinstance(node, L.Sum) else L.Add(*values)
                    return None

                body = _map_expressions(body, fold)
            for s in reversed(range(last)):
                body = dof_loops(s, level_code[s] + body, B_indices)
            body = pre_code + body
            return declarations, body

        in_classes = {k for cls in classes for k in cls.rows}
        others = [k for k in range(len(rows)) if k not in in_classes]
        declarations, body = nest(others, None) if others else ([], [])
        for cls in classes:
            class_declarations, class_body = nest(cls.rows[:1], cls)
            declarations += class_declarations
            body += [
                L.Comment(
                    f"--- {len(cls.rows)} rows with the same tables, side by side in their "
                    f"caches and stages; {cls.counter.name} runs over them in the last "
                    "direction ---"
                ),
                *class_body,
            ]
        # A scope per group lets the next reuse the stack of its arrays
        return [
            L.Scope(
                [
                    L.Comment("=== Sum factorisation: directional contractions ==="),
                    L.Comment(
                        "Each stage sums one quadrature direction against its weighted "
                        "argument basis products, retaining the remaining point indices."
                    ),
                    *declarations,
                    *body,
                ]
            )
        ]

    def _plan_row_classes(
        self,
        batch: list[ContractionGroup],
        iq: L.MultiIndex,
        rule_id: str,
        factor_exprs: dict[int, L.LExpr],
    ) -> None:
        """Find classes of rows to contract in one loop nest, and stack their caches.

        Rows of a bilinear contraction with the same tables in the same
        order, the same halved contributions and the same layout of blocks,
        such as the blocks of each pair of components of a vector argument,
        differ only in their integrand factors and the offsets of their
        blocks in A. A class of them is contracted in one loop nest, so its
        code is generated once. Each factor of the class is cached in an
        array stacked over the rows, which lie side by side before the
        points of the last direction. Each stage of the class then sums all
        its rows in one stretch with the same table value, and only the
        last direction loops over the rows. A factor any other term reads
        keeps its row out of classes.

        Classes are formed on hexahedra only: on quadrilaterals the stages
        are too short for the longer stretches to pay, and timing shows the
        kernels slow down.
        """

        def layout(term: ContractionTerm) -> tuple[tuple[int, int | None, bytes | None], ...]:
            return tuple(
                (
                    len(term.blockmap[i]),
                    md.tabledata.block_size,
                    None
                    if md.tabledata.tensor_permutation is None
                    else md.tabledata.tensor_permutation.tobytes(),
                )
                for i, md in enumerate(term.blockdata.ma_data)
            )

        general = [
            group
            for group in batch
            if iq.dim > 2
            and len(group.terms[0].tables) == 2
            and not unrolls_matrix_contraction(group, iq.sizes)
        ]
        # A factor read by more than one contracted row, or by a group
        # without classes, keeps its rows out of classes
        readers: collections.Counter[int] = collections.Counter()
        unclassed: set[int] = set()
        for group in batch:
            if any(group is g for g in general):
                for r in self._contraction_rows(group, iq, factor_exprs):
                    readers.update(t.factor for t in r.row.contributions)
            else:
                unclassed.update(t.factor for t in group.terms)
        shared = unclassed | {factor for factor, count in readers.items() if count > 1}
        for group in general:
            rows = self._contraction_rows(group, iq, factor_exprs)
            by_signature: dict[_Key, list[int]] = collections.defaultdict(list)
            for k, (row, transposed, halved, symmetric) in enumerate(rows):
                if any(t.factor in shared for t in row.contributions):
                    continue
                signature = (
                    symmetric,
                    tuple((_table_names(t), id(t) in halved) for t in row.single),
                    tuple(
                        tuple((_table_names(m), id(m) in halved) for m in ms) for ms in row.combined
                    ),
                    tuple(layout(t) for t in row.targets),
                    tuple(layout(t) for t in transposed),
                )
                by_signature[signature].append(k)
            classes = []
            for members in by_signature.values():
                if len(members) < 2:
                    continue
                counter = L.Symbol(
                    f"sf_row{len(self._stacked_caches)}_{rule_id}", dtype=L.DataType.INT
                )
                terms = [rows[k].row.contributions for k in members]
                for position in range(len(terms[0])):
                    array = L.Symbol(
                        f"fqs{len(self._stacked_caches)}_{rule_id}", dtype=L.DataType.SCALAR
                    )
                    for row_index, row_terms in enumerate(terms):
                        self._stacked_caches[row_terms[position].factor] = (
                            array,
                            row_index,
                            len(members),
                        )
                classes.append(_RowClass(members, counter))
            self._row_classes[id(group)] = classes

    def _contraction_rows(
        self, group: ContractionGroup, iq: L.MultiIndex, factor_exprs: dict[int, L.LExpr]
    ) -> list[_RowUpdate]:
        """Return the rows a sum-factorised contraction sums (see `_row_symmetries`).

        Contributions of a row are ordered by their tables, so rows with the
        same tables list them in the same order.
        """
        key = id(group)
        if key not in self._contraction_row_plans:

            def last_key(members: list[ContractionTerm]) -> tuple[str, ...]:
                return outer_tables(members[0].stage_keys[-1])

            self._contraction_row_plans[key] = [
                r._replace(
                    row=r.row._replace(
                        single=sorted(r.row.single, key=_table_names),
                        combined=sorted(
                            (sorted(m, key=_table_names) for m in r.row.combined), key=last_key
                        ),
                    )
                )
                for r in self._row_symmetries(group, iq, factor_exprs)
            ]
        return self._contraction_row_plans[key]

    def _row_symmetries(
        self, group: ContractionGroup, iq: L.MultiIndex, factor_exprs: dict[int, L.LExpr]
    ) -> list[_RowUpdate]:
        """Reduce the rows of a group by the symmetry of the integrand.

        A row's value is the sum of its contributions, each an integrand
        factor times a test table and a trial table. Exchanging the tables
        of every contribution transposes it, so a row whose contributions
        are those of an earlier row with the tables exchanged, and factors
        of the same value (see `_value_key`), holds that row's transpose.
        Elasticity operators couple each pair of components of a vector
        argument in two blocks, one the transpose of the other.

        A row equal to its own transpose, such as a Laplacian on a
        non-affine cell, pairs each contribution with exchanged tables with
        its transpose. One of each pair, and half of each contribution with
        the same test and trial table, sum to a matrix S whose sum with its
        transpose is the row's value.

        Both need the test and trial dofs to run over the same ranges.
        Returns the rows to contract, without those equal to the transpose
        of an earlier row, whose blocks the earlier row updates.
        """
        rows = [_RowUpdate(row, [], set(), False) for row in group.rows]
        tables = group.terms[0].tables
        if len(tables) != 2 or self.ir.part != TensorPart.full:
            return rows
        sizes = [[int(f.values.shape[-1]) for f in td.tensor_factors or []] for td in tables]
        if not sizes[0] or sizes[0] != sizes[1] or len(sizes[0]) != iq.dim:
            return rows
        values = {term.factor: self._value_key(factor_exprs[term.factor]) for term in group.terms}

        def key(term: ContractionTerm, swap: bool = False) -> _ContractionKey:
            names = (term.tables[0].name, term.tables[1].name)
            return (values[term.factor], *(names[::-1] if swap else names))

        def signature(row: ContractionRow, swap: bool) -> _RowSignature:
            counts = collections.Counter(key(t, swap) for t in row.contributions)
            return tuple(sorted(counts.items(), key=repr))

        updates: dict[int, _RowUpdate] = {}
        seen: dict[_Key, int] = {}
        for k, row in enumerate(group.rows):
            plain, swapped = signature(row, False), signature(row, True)
            if swapped != plain:
                if swapped in seen:
                    updates[seen[swapped]].transposed.extend(row.targets)
                else:
                    seen.setdefault(plain, k)
                    updates[k] = rows[k]
                continue
            # Keep one of each pair of contributions with exchanged tables
            terms = row.contributions
            unmatched: collections.Counter[_ContractionKey] = collections.Counter()
            kept: list[ContractionTerm] = []
            halved: set[int] = set()
            for t in terms:
                if t.tables[0].name == t.tables[1].name:
                    kept.append(t)
                    halved.add(id(t))
                elif unmatched[transpose := key(t, True)] > 0:
                    unmatched[transpose] -= 1
                else:
                    kept.append(t)
                    unmatched[key(t)] += 1
            # Halving a symmetric row saves, for each entry of its blocks, the
            # contributions dropped at each point of the last direction, and
            # costs an update of each block's transposed entry, strided in A.
            # Timing shows that pays only if it saves several times that, and a
            # third of the contributions, as for a Laplacian on a hexahedron:
            # on a quadrilateral it saves one of four.
            dropped = len(terms) - len(kept)
            if 3 * dropped < len(terms) or dropped * iq.sizes[-1] < _SYMMETRIC_ROW_SAVING * len(
                row.targets
            ):
                updates[k] = rows[k]
                continue
            # Keep the row's grouping, whose weighted tables the plan holds
            ids = {id(t) for t in kept}
            combined = [[m for m in members if id(m) in ids] for members in row.combined]
            row = row._replace(
                single=[t for t in row.single if id(t) in ids],
                combined=[members for members in combined if members],
            )
            updates[k] = _RowUpdate(row, list(row.targets), halved, True)
        return list(updates.values())

    def _element_tensor_indices(
        self,
        blockmap: _BlockMap,
        blockdata: BlockDataT,
        B_indices: list[L.MultiIndex],
        offsets: list[L.LExpr | int] | None = None,
    ) -> list[L.LExpr]:
        """Return the indices into the element tensor of a block's argument dofs.

        Each argument's offset is its table's, or the given expression.
        """
        A_indices: list[L.LExpr] = []
        for i, index in enumerate(B_indices):
            tabledata = blockdata.ma_data[i].tabledata
            offset: L.LExpr | int = tabledata.offset if offsets is None else offsets[i]
            scale = 1 if len(blockmap[i]) == 1 else tabledata.block_size
            permutation = tabledata.tensor_permutation
            values = index.literal_values()
            if values is not None:
                dof = np.ravel_multi_index(values, index.sizes)
                if permutation is not None:
                    dof = permutation[dof]
                # Class offsets apply to loop indices only
                assert isinstance(offset, int)
                A_indices.append(L.LiteralInt(int(scale * dof + offset)))
                continue
            dof_index: L.LExpr = index.global_index
            if permutation is not None:
                dof_index = self._dof_map(permutation)[dof_index]
            if scale == 1:
                A_indices.append(dof_index + offset)
            else:
                A_indices.append(scale * dof_index + offset)
        return A_indices

    def _class_offsets(
        self, targets: list[ContractionTerm], index: L.Symbol
    ) -> list[L.LExpr | int]:
        """Return each argument's offset in A of the blocks of a class of rows.

        The blocks are the targets of the rows, in order. An offset the
        same for all is a literal; others are read from a table at the row.
        """
        offsets: list[L.LExpr | int] = []
        for slot in range(len(targets[0].blockdata.ma_data)):
            values = [t.blockdata.ma_data[slot].tabledata.offset for t in targets]
            if len(set(values)) == 1:
                offsets.append(values[0])
            else:
                table = self._dof_map(np.array(values, dtype=np.int32), "sf_offsets")
                offsets.append(table[index])
        return offsets

    def _dof_map(self, permutation: npt.NDArray[np.int32], prefix: str = "tp_dofs") -> L.Symbol:
        """Return a table of the element dof of each tensor product index, or other integers."""
        key = prefix.encode() + permutation.tobytes()
        if key not in self._dof_maps:
            symbol = L.Symbol(f"{prefix}{len(self._dof_maps)}", dtype=L.DataType.INT)
            self._dof_maps[key] = (symbol, permutation)
        return self._dof_maps[key][0]

    def _element_tensor_entry(
        self,
        target: ContractionTerm,
        B_indices: list[L.MultiIndex],
        offsets: list[L.LExpr | int] | None = None,
    ) -> L.ArrayAccess:
        """Return the element tensor entry updated by a block at given argument dofs."""
        indices = self._element_tensor_indices(
            target.blockmap, target.blockdata, B_indices, offsets
        )
        A = self.backend.symbols.element_tensor
        return L.ArrayAccess(A, L.MultiIndex(indices, self.ir.expression.tensor_shape))

    def _split_quadrature_loop(
        self,
        code: list[L.LNode],
        iq: L.MultiIndex,
        intermediates_fw: list[L.VariableDecl],
        quadrature_rule: QuadratureRule,
    ) -> list[L.LNode] | None:
        """Split the quadrature loop into evaluation and contraction loops.

        The fused loop interleaves evaluation of the varying quantities
        (which carries any math functions of the spatial coordinate) with
        the tensor contraction, whose strided table reads stop the compiler
        vectorising the loop -- leaving calls to `sin` and friends scalar.
        Caching the `fw` values and contracting in a second loop leaves the
        evaluation loop free of those reads, so it vectorises onto the SIMD
        math library. For sufficiently large unrolled geometry evaluations,
        the same separation permits SIMD arithmetic across quadrature points
        without interleaved tensor updates.

        The `fw` cache is tiled, not sized to the full point count: a form
        with many `fw` values and a large rule could otherwise put megabytes
        on the stack. Tiling bounds stack use to a fixed budget and keeps
        each tile resident in L1d across both passes.

        Returns `None` if the split does not apply, in which case the
        caller emits a single fused loop.
        """
        if quadrature_rule is None or not intermediates_fw:
            return None

        # Only single-index (non tensor-product) rules for now
        if quadrature_rule.has_tensor_factors or iq.dim != 1:
            return None

        evaluation = [c for c in code if getattr(c, "name", None) != "Tensor Computation"]
        contraction = [c for c in code if getattr(c, "name", None) == "Tensor Computation"]
        if not contraction or not evaluation:
            return None
        contraction_inputs = referenced_symbol_names(contraction)
        intermediates_fw = [fw for fw in intermediates_fw if fw.symbol.name in contraction_inputs]
        if not intermediates_fw:
            return None

        contraction_work = _contraction_work(contraction)
        if not _contains_vectorizable_mathfunction(evaluation):
            # Separate unrolled geometry evaluation so SIMD can run across
            # points. Tiny rules, retained reductions and contractions that
            # dominate evaluation do not amortise the additional cache pass.
            reductions = [
                section
                for section in evaluation
                if getattr(section, "name", None) in ("Jacobian", "Coefficient")
            ]
            names = {getattr(section, "name", None) for section in reductions}
            evaluation_work = _arithmetic_work(evaluation)
            if (
                "Jacobian" not in names
                or quadrature_rule.weights.size < 8
                or len(intermediates_fw) > 12
                or any(_contraction_work(section) for section in reductions)
                or evaluation_work < contraction_work
                # A cheap coefficient evaluation followed by a tiny load
                # does not reliably amortise the extra cache pass.
                or ("Coefficient" in names and evaluation_work < 64 and contraction_work < 16)
            ):
                return None
        # On x86-64 Linux the evaluation loop can call libmvec. Elsewhere,
        # only split when the contraction is expensive enough to amortise
        # the fw cache without that benefit.
        if (
            not _supports_vector_math_loop_split()
            and contraction_work < _UNSUPPORTED_VECTOR_MATH_MIN_CONTRACTION_WORK
        ):
            return None

        num_points = quadrature_rule.weights.size
        index = iq.loop_index(0)

        # Budget the whole fw cache at 32 KiB, comfortably inside a typical
        # L1d, using a conservative 16 bytes/scalar (covers complex128).
        n_fw = len(intermediates_fw)
        tile = _fw_cache_tile_size(n_fw, num_points)
        if tile is None:
            return None

        evaluation, paddable, transposed = self._point_major(evaluation, index, quadrature_rule)
        points = num_points
        width = self._simd_width
        padded = -(-num_points // width) * width
        # Run whole SIMD vectors across points. Factors at the padded points
        # are cached but never contracted. Limit the padding, since a loop
        # that keeps scalar math calls evaluates every padded point.
        affordable = 4 * (padded - num_points) <= num_points
        if tile >= num_points and paddable and transposed and affordable:
            points = padded
            weights = self.backend.symbols.weights_table(quadrature_rule)
            self._padded_tables[weights.name] = points
        for name in transposed:
            self._transposed_tables[name] = max(self._transposed_tables.get(name, 0), points)

        caches = {
            fw.symbol.name: L.Symbol(f"{fw.symbol.name}_q", fw.symbol.dtype)
            for fw in intermediates_fw
        }
        cache_size = points if tile >= num_points else tile
        declarations: list[L.LNode] = [
            L.ArrayDecl(cache, sizes=cache_size) for cache in caches.values()
        ]

        if tile >= num_points:
            # Whole rule fits in one tile: no need for an outer tiling loop.
            store = [
                L.Assign(L.ArrayAccess(caches[fw.symbol.name], [index]), fw.symbol)
                for fw in intermediates_fw
            ]
            load = [
                L.VariableDecl(fw.symbol, L.ArrayAccess(caches[fw.symbol.name], [index]))
                for fw in intermediates_fw
            ]
            prelude: list[L.LNode] = []
            body: list[L.LNode] = [*evaluation, *store]
            isolated = self._isolate_library_calls(evaluation, index, points)
            if isolated is not None:
                prelude, evaluation, loaded = isolated
                # Values loaded only to form a call's argument are now unread
                body = prune_dead_scalars([*evaluation, *store], loaded)
            evaluate = ["Evaluate and cache weighted scalar factors at quadrature points."]
            if points > num_points:
                extra = (
                    f"Point {num_points} repeats"
                    if points - num_points == 1
                    else f"Points {num_points} to {points - 1} repeat"
                )
                evaluate += [
                    f"{extra} the last point with zero weight to fill whole SIMD",
                    f"vectors; only the first {num_points} points are contracted below.",
                ]
            return declarations + [
                *prelude,
                *[L.Comment(c) for c in evaluate],
                L.ForRange(index, 0, points, body, vectorize_across=True),
                L.Comment("Reuse cached factors to contract argument tables."),
                L.create_nested_for_loops([iq], load + contraction),
            ]

        num_tiles = -(-num_points // tile)  # ceil division
        tile_index = L.Symbol(f"{index.name}_tile", L.DataType.INT)
        tile_base = L.Symbol(f"{index.name}_base", L.DataType.INT)
        tile_end = L.Symbol(f"{index.name}_end", L.DataType.INT)
        local_offset = L.Sub(index, tile_base)

        tile_end_expr = L.Conditional(
            L.LT(L.Add(tile_base, L.LiteralInt(tile)), L.LiteralInt(num_points)),
            L.Add(tile_base, L.LiteralInt(tile)),
            L.LiteralInt(num_points),
        )
        setup: list[L.LNode] = [
            L.VariableDecl(tile_base, L.Mul(tile_index, L.LiteralInt(tile))),
            L.VariableDecl(tile_end, tile_end_expr),
        ]

        store = [
            L.Assign(L.ArrayAccess(caches[fw.symbol.name], [local_offset]), fw.symbol)
            for fw in intermediates_fw
        ]
        load = [
            L.VariableDecl(fw.symbol, L.ArrayAccess(caches[fw.symbol.name], [local_offset]))
            for fw in intermediates_fw
        ]

        tile_body = setup + [
            L.Comment("Evaluate weighted scalar factors for the current tile of points."),
            L.ForRange(index, tile_base, tile_end, evaluation + store, vectorize_across=True),
            L.Comment("Reuse the tile cache to contract argument tables."),
            L.ForRange(index, tile_base, tile_end, load + contraction),
        ]
        return declarations + [
            L.Comment("Tile quadrature points to bound temporary storage for weighted factors."),
            L.ForRange(tile_index, 0, num_tiles, tile_body),
        ]

    def _isolate_library_calls(
        self, evaluation: list[L.LNode], index: L.Symbol, points: int
    ) -> tuple[list[L.LNode], list[L.LNode], set[str]] | None:
        """Move library math calls out of a loop over quadrature points.

        A call such as log(J) keeps the whole evaluation loop scalar unless
        the native compiler may vectorise it, which for GCC needs
        -ffast-math. Instead, a first loop evaluates each call's arguments
        at every point, recomputing the statements they depend on, and a
        second applies the function. The evaluation loop then reads the
        results from an array and vectorises under any flags; only the
        short call loop may stay scalar.

        Returns the loops to place before the evaluation loop, the rewritten
        evaluation and the scalars it now loads, which may have no reader
        left; or ``None`` if the loop has no calls, statements other than
        scalar definitions, or nested calls.
        """
        flat: list[L.LNode] = []

        def walk(node: L.LNode | list[L.LNode]) -> None:
            if isinstance(node, list):
                for n in node:
                    walk(n)
            elif isinstance(node, L.Section):
                walk(list(node.declarations))
                walk(list(node.statements))
            elif isinstance(node, L.StatementList):
                walk(list(node.statements))
            else:
                flat.append(node)

        walk(evaluation)
        definitions: dict[str, tuple[int, L.Symbol, L.LExpr]] = {}
        calls: dict[_Key, tuple[int, L.MathFunction]] = {}
        for position, node in enumerate(flat):
            if isinstance(node, L.Comment):
                continue
            if isinstance(node, L.VariableDecl):
                if node.value is None:
                    continue
                symbol, value = node.symbol, node.value
            elif (
                type(node) is L.Statement
                and type(node.expr) is L.Assign
                and isinstance(node.expr.lhs, L.Symbol)
            ):
                symbol, value = node.expr.lhs, node.expr.rhs
            else:
                return None
            if symbol.name in definitions:
                return None
            definitions[symbol.name] = (position, symbol, value)
            for call in _library_calls(value):
                if any(_library_calls(arg) for arg in call.args):
                    return None
                calls.setdefault(expr_key(call), (position, call))
        if not calls:
            return None

        results: dict[_Key, L.ArrayAccess] = {}

        def use_results(node: L.LNode) -> L.ArrayAccess | None:
            if isinstance(node, L.MathFunction) and expr_key(node) in results:
                return results[expr_key(node)]
            return None

        # Values computed for the arguments are stored at each point and
        # loaded, not recomputed, by later argument loops and the evaluation.
        stored: dict[str, L.Symbol] = {}
        loops: list[L.LNode] = []
        for key, (position, call) in calls.items():
            # The statements the arguments depend on, in program order
            needed: set[str] = set()
            pending = [name for arg in call.args for name in referenced_symbol_names([arg])]
            while pending:
                name = pending.pop()
                if name in needed or name not in definitions:
                    continue
                needed.add(name)
                if name not in stored:
                    pending += referenced_symbol_names([definitions[name][2]])

            def from_arrays(node: L.LNode) -> L.ArrayAccess | None:
                # Argument loops read earlier values from their arrays, so
                # they declare no scalars of their own
                if isinstance(node, L.Symbol) and node.name in stored:
                    return stored[node.name][index]
                return use_results(node)

            slice_: list[L.LNode] = []
            for _, symbol, value in sorted(definitions[n] for n in needed):
                if symbol.name in stored:
                    continue
                value = _map_expressions(value, from_arrays)
                if _library_calls(value):
                    return None
                array = self.new_temp_symbol("call_input", dtype=symbol.dtype)
                loops.append(L.ArrayDecl(array, sizes=points))
                slice_.append(L.Assign(array[index], value))
                stored[symbol.name] = array
            arguments: list[L.LExpr] = []
            for arg in call.args:
                arg = _map_expressions(arg, from_arrays)
                if isinstance(arg, L.ArrayAccess):
                    arguments.append(arg)
                elif isinstance(arg, (L.LiteralFloat, L.LiteralInt)):
                    arguments.append(arg)
                else:
                    array = self.new_temp_symbol("call_arg", dtype=L.DataType.SCALAR)
                    loops.append(L.ArrayDecl(array, sizes=points))
                    slice_.append(L.Assign(array[index], arg))
                    arguments.append(array[index])
            value = self.new_temp_symbol("call_value", dtype=L.DataType.SCALAR)
            loops += [
                L.ArrayDecl(value, sizes=points),
                L.ForRange(index, 0, points, slice_, vectorize_across=True),
                L.ForRange(
                    index,
                    0,
                    points,
                    [L.Assign(value[index], L.MathFunction(call.function, arguments))],
                    vectorize_across=True,
                ),
            ]
            results[key] = value[index]
        # Bound the stack taken by the stored values, as for the fw cache
        if len(stored) * points * _FW_CACHE_BYTES_PER_SCALAR > _FW_CACHE_BUDGET_BYTES:
            return None

        def load(node: L.LNode) -> L.LNode | None:
            if isinstance(node, L.VariableDecl) and node.symbol.name in stored:
                return L.VariableDecl(node.symbol, stored[node.symbol.name][index])
            if (
                type(node) is L.Statement
                and type(node.expr) is L.Assign
                and isinstance(node.expr.lhs, L.Symbol)
                and node.expr.lhs.name in stored
            ):
                return L.Statement(L.Assign(node.expr.lhs, stored[node.expr.lhs.name][index]))
            return use_results(node)

        return (
            [
                L.Comment("Apply library math functions in loops of their own, evaluating"),
                L.Comment("their arguments first, so that the evaluation loop vectorises."),
                *loops,
            ],
            _map_expressions(evaluation, load),
            set(stored),
        )

    def _point_major(
        self, evaluation: list[L.LNode], index: L.Symbol, quadrature_rule: QuadratureRule
    ) -> tuple[list[L.LNode], bool, set[str]]:
        """Read element tables point-major in a loop over quadrature points.

        Table reads ``FE[...][iq][k]`` become ``FE_T[...][k][iq]``, so
        consecutive points are contiguous for SIMD across points. Returns
        the rewritten code, whether every read indexed by the point is a
        table or the weights (so the loop may run past the last point), and
        the transposed table names.
        """
        tables = self._static_tables()
        weights = None
        if self.ir.expression.integral_type not in ufl.custom_integral_types:
            weights = self.backend.symbols.weights_table(quadrature_rule).name
        paddable = True
        transposed: set[str] = set()

        def replace(node: L.LNode) -> L.LExpr | None:
            nonlocal paddable
            if isinstance(node, L.Symbol) and node.name == index.name:
                paddable = False
                return node
            if not isinstance(node, L.ArrayAccess) or not _references(node, index):
                return None
            name = node.array.name
            *outer, point, dof = node.indices if len(node.indices) >= 2 else (None, None)
            if (
                name in tables
                and point is not None
                and dof is not None
                and _is_index(point, index)
                and not _references(dof, index)
                and not any(_references(i, index) for i in outer)
            ):
                transposed.add(name)
                table = L.Symbol(f"{name}_T", dtype=L.DataType.REAL)
                return L.ArrayAccess(table, [*outer, dof, point])
            if not (name == weights and len(node.indices) == 1):
                paddable = False
            return node

        return _map_expressions(evaluation, replace), paddable, transposed

    def generate_piecewise_partition(
        self, quadrature_rule: QuadratureRule, domain: basix.CellType
    ) -> tuple[list[L.LNode], list[L.LNode]]:
        """Generate a piecewise partition."""
        # Get annotated graph of factorisation
        F = self.ir.expression.integrand[(domain, quadrature_rule)]["factorization"]
        arraysymbol = L.Symbol(f"sp_{quadrature_rule.id()}", dtype=L.DataType.SCALAR)
        definitions, intermediates = self.generate_partition(
            arraysymbol, F, "piecewise", quadrature_rule, domain
        )
        intermediates = L.commented_code_list(
            intermediates,
            [
                "Scalar factors (sp_*): geometry transforms, coefficient expressions and other",
                "quantities constant across quadrature points of this integration entity.",
            ],
        )
        return definitions, intermediates

    def generate_varying_partition(
        self, quadrature_rule: QuadratureRule, domain: basix.CellType
    ) -> tuple[list[L.LNode], list[L.LNode]]:
        """Generate a varying partition."""
        # Get annotated graph of factorisation
        F = self.ir.expression.integrand[(domain, quadrature_rule)]["factorization"]
        arraysymbol = L.Symbol(f"sv_{quadrature_rule.id()}", dtype=L.DataType.SCALAR)
        return self.generate_partition(arraysymbol, F, "varying", quadrature_rule, domain)

    def generate_partition(
        self,
        symbol: L.Symbol,
        F: ExpressionGraph,
        mode: str,
        quadrature_rule: QuadratureRule,
        domain: basix.CellType,
    ) -> tuple[list[L.LNode], list[L.LNode]]:
        """Generate a partition."""
        definitions: list[L.LNode] = []
        intermediates: list[L.LNode] = []

        for attr in F.nodes.values():
            if attr["status"] != mode:
                continue
            v = attr["expression"]

            # Literals are translated directly when read.
            if v._ufl_is_literal_ or self.get_var(quadrature_rule, domain, v) is not None:
                continue
            if mt := attr.get("mt"):
                tabledata = attr.get("tr")

                # Piecewise values are read at the first point of their rule
                # and defined before the quadrature loops.
                vaccess = self.backend.access.get(mt, tabledata, quadrature_rule)
                sections = self.backend.definitions.get(mt, tabledata, quadrature_rule, vaccess)
                for section in sections:
                    if section not in definitions:
                        definitions.append(section)
            else:
                vops = []
                for op in v.ufl_operands:
                    operand = self.get_var(quadrature_rule, domain, op)
                    assert operand is not None
                    vops.append(operand)
                dtype = extract_dtype(v, vops)
                vexpr = L.ufl_to_lnodes(v, *vops)
                vaccess = L.Symbol(f"{symbol.name}_{len(intermediates)}", dtype=dtype)
                intermediates.append(L.VariableDecl(vaccess, vexpr))

            self.set_var(quadrature_rule, domain, v, vaccess)

        # Optimize definitions
        definitions = optimize(definitions, quadrature_rule)

        # Fold scalar chains that round-trip through exact powers of two
        # (e.g. a symmetric gradient's 1/2 undoing an earlier *2) into a
        # plain alias. Must run before reciprocal-CSE, which would otherwise
        # hide the power-of-two divisors this looks for behind a symbol.
        intermediates = power_of_two_cse_statements(intermediates)

        # Collapse repeated divisions by the same divisor (e.g. an affine
        # cell's pseudo-inverse Jacobian dividing every entry by the same
        # determinant) into one reciprocal and a multiply each.
        intermediates = reciprocal_cse_statements(intermediates, name_prefix=f"recip_{symbol.name}")

        # Record each two-factor product so generate_block_parts
        # can fuse a shared factor across block entries with the quadrature
        # weight once (see _scalar_mul_operands). Read after the CSE
        # passes so a reciprocal-CSE-rewritten division counts too.
        for stmt in intermediates:
            if isinstance(stmt, L.VariableDecl) and isinstance(stmt.value, L.Mul):
                self._scalar_mul_operands[stmt.symbol.name] = (
                    stmt.value.lhs,
                    stmt.value.rhs,
                )

        intermediates = factor_scalar_sums(intermediates)

        # Record scalar definitions so the tensor contraction can recognise
        # factors with identical values.
        for stmt in intermediates:
            if isinstance(stmt, L.VariableDecl) and stmt.value is not None:
                self._record_value(stmt.symbol, stmt.value, mode)

        return definitions, intermediates

    def generate_dofblock_partition(
        self,
        quadrature_rule: QuadratureRule,
        domain: basix.CellType,
        preintegrated_blocks: set[int],
    ) -> tuple[list[L.Section], list[L.VariableDecl]]:
        """Generate a dofblock partition, excluding already integrated blocks."""
        block_contributions = self.ir.expression.integrand[(domain, quadrature_rule)][
            "block_contributions"
        ]
        quadparts = []
        blocks = [
            (blockmap, blockdata)
            for blockmap, contributions in sorted(block_contributions.items())
            for blockdata in contributions
            if id(blockdata) not in preintegrated_blocks
        ]

        block_groups = collections.defaultdict(list)

        # Group loops by blockmap, in Vector elements each component has
        # a different blockmap
        for blockmap, blockdata in blocks:
            scalar_blockmap = []
            assert len(blockdata.ma_data) == len(blockmap)
            for i, b in enumerate(blockmap):
                bs = blockdata.ma_data[i].tabledata.block_size
                offset = blockdata.ma_data[i].tabledata.offset
                b = tuple([(idx - offset) // bs for idx in b])
                scalar_blockmap.append(b)
            block_groups[tuple(scalar_blockmap)].append(blockdata)

        intermediates: list[L.VariableDecl] = []
        for blockmap in block_groups:
            block_quadparts, intermediate = self.generate_block_parts(
                quadrature_rule,
                domain,
                blockmap,
                block_groups[blockmap],
            )
            intermediates += intermediate

            # Add computations
            quadparts.extend(block_quadparts)

        return quadparts, intermediates

    def get_arg_factors(
        self,
        blockdata: BlockDataT,
        block_rank: int,
        quadrature_rule: QuadratureRule,
        domain: basix.CellType,
        iq: L.MultiIndex,
        indices: list[L.MultiIndex],
    ) -> tuple[list[L.LExpr], list[L.Symbol]]:
        """Get arg factors."""
        arg_factors: list[L.LExpr] = []
        tables: list[L.Symbol] = []
        for i in range(block_rank):
            mad = blockdata.ma_data[i]
            td = mad.tabledata
            scope = self.ir.expression.integrand[(domain, quadrature_rule)]["modified_arguments"]
            mt = scope[mad.ma_index]

            # Translate modified terminal to code
            # TODO: Move element table access out of backend?
            #       Not using self.backend.access.argument() here
            #       now because it assumes too much about indices.

            assert td.ttype != "zeros"

            if td.interpolation is not None and len(td.interpolation.dof_dims) > 1:
                # An interpolation of an expression linear in several arguments
                # is one table spanning every element tensor axis, not a factor
                # per axis, so contribute it once at its first slot.
                if i > 0 and blockdata.ma_data[i - 1].ma_index == mad.ma_index:
                    continue
                table = self.backend.symbols.element_tables[td.name]
                access = table[iq.global_index]
                for index in indices[: len(td.interpolation.dof_dims)]:
                    access = access[index.global_index]
                arg_factors.append(access)
                tables.append(table)
                continue

            if td.ttype == "ones":
                arg_factor = L.LiteralFloat(1.0)
            else:
                # Assuming B sparsity follows element table sparsity
                arg_factor, arg_tables = self.backend.access.table_access(
                    td, self.ir.expression.entity_type, mt.restriction, iq, indices[i]
                )

                tables.extend(arg_tables)
            arg_factors.append(arg_factor)

        return arg_factors, tables

    def generate_block_parts(
        self,
        quadrature_rule: QuadratureRule,
        domain: basix.CellType,
        blockmap: _BlockMap,
        blocklist: list[BlockDataT],
    ) -> tuple[list[L.Section], list[L.VariableDecl]]:
        """Generate and return code parts for a given block.

        Returns parts occurring before, inside, and after the quadrature
        loop identified by the quadrature rule.

        Should be called with quadrature_rule=None for
        quadloop-independent blocks.
        """
        # The parts to return
        quadparts: list[L.Section] = []
        intermediates: list[L.VariableDecl] = []
        tables: list[L.Symbol] = []
        vars: list[L.Symbol] = []

        # RHS expressions grouped by LHS "dofmap"
        rhs_expressions: dict[tuple[L.LExpr, ...], list[L.LExpr]] = collections.defaultdict(list)

        block_rank = len(blockmap)
        iq_symbol = self.backend.symbols.quadrature_loop_index
        iq = create_quadrature_index(quadrature_rule, iq_symbol)

        A_shape = self.ir.expression.tensor_shape

        unroll = all(
            td.is_piecewise
            and td.is_uniform
            and not td.is_permuted
            and not td.has_tensor_factorisation
            and td.values.shape[-1] <= 4
            for b in blocklist
            for td in (ma.tabledata for ma in b.ma_data)
        )
        quadrature_invariant = self._quadrature_invariant(quadrature_rule, domain)

        # Detect block entries whose scalar values share one common
        # factor (e.g. several metric-tensor entries scaled by the same
        # |det J|). Multiplying that factor into the quadrature weight once,
        # rather than into every already-scaled entry, is cheaper whenever
        # there are more sharing entries than quadrature points. This is a
        # genuine re-association GCC can't perform itself without
        # -ffast-math, since it changes rounding.
        # Varying factors save a multiplication per sharing entry at every
        # point, so two entries suffice regardless of the rule size.
        #
        # Skip it when every argument table in this block is itself
        # quadrature-point-independent (piecewise_ttypes) and there is more
        # than one quadrature point: the per-entry values are then fully
        # loop-invariant, and GCC/clang hoist the unfused multiply-by-weight
        # out of the loop entirely -- an indirection this fusion adds (a
        # shared factor computed fresh each iteration) can stop the compiler
        # seeing that the whole loop is redundant, costing far more than the
        # fusion saves (see PR #865's hyperelasticity_residual_p1 finding).
        # With a single quadrature point there's no loop to hoist away, so
        # the fusion's reduced op count is a clean win regardless.
        fused_factor: dict[int, tuple[L.LExpr, L.LExpr]] = {}
        if (
            quadrature_rule is not None
            and self.ir.expression.integral_type not in ufl.custom_integral_types
            and (
                len(blocklist) > quadrature_rule.weights.size
                or (len(blocklist) > 1 and any(not b.all_factors_piecewise for b in blocklist))
            )
            and (
                quadrature_rule.weights.size == 1
                or any(not b.all_factors_piecewise for b in blocklist)
                or any(
                    ttype not in piecewise_ttypes
                    for blockdata in blocklist
                    for ttype in blockdata.ttypes
                )
            )
        ):
            F = self.ir.expression.integrand[(domain, quadrature_rule)]["factorization"]
            factor_indices = []
            decomps: list[tuple[L.LExpr, L.LExpr]] = []
            for blockdata in blocklist:
                if len(blockdata.factor_indices_comp_indices) > 1:
                    decomps = []
                    break
                factor_index = blockdata.factor_indices_comp_indices[0][0]
                v = F.nodes[factor_index]["expression"]
                f = self.get_var(quadrature_rule, domain, v)
                decomp = self._scalar_mul_operands.get(f.name) if isinstance(f, L.Symbol) else None
                if decomp is None:
                    decomps = []
                    break
                factor_indices.append(factor_index)
                decomps.append(decomp)

            if decomps:
                rhs_keys = {expr_key(d[1]) for d in decomps}
                lhs_keys = {expr_key(d[0]) for d in decomps}
                shared, bases = None, None
                if len(rhs_keys) == 1:
                    shared, bases = decomps[0][1], [d[0] for d in decomps]
                elif len(lhs_keys) == 1:
                    shared, bases = decomps[0][0], [d[1] for d in decomps]
                if shared is not None and bases is not None:
                    fused_factor = dict(zip(factor_indices, zip(bases, [shared] * len(bases))))

        B_indices: list[L.MultiIndex] = []
        for blockdata in blocklist:
            B_indices = []
            for i in range(block_rank):
                table_ref = blockdata.ma_data[i].tabledata
                symbol = self.backend.symbols.argument_loop_index(i)
                index = create_dof_index(table_ref, symbol, slot=i)
                B_indices.append(index)

            if self.ir.part == TensorPart.diagonal and block_rank == 2:
                assert len(A_shape) == 1
                B_indices = [B_indices[0], B_indices[0]]

            ttypes = blockdata.ttypes
            if "zeros" in ttypes:
                raise RuntimeError(
                    "Not expecting zero arguments to be left in dofblock generation."
                )

            if len(blockdata.factor_indices_comp_indices) > 1:
                raise RuntimeError("Code generation for non-scalar integrals unsupported")

            # We have scalar integrand here, take just the factor index
            factor_index = blockdata.factor_indices_comp_indices[0][0]

            # Get factor expression
            F = self.ir.expression.integrand[(domain, quadrature_rule)]["factorization"]

            v = F.nodes[factor_index]["expression"]
            f = self.get_var(quadrature_rule, domain, v)
            assert f is not None

            # Quadrature weight was removed in representation, add it back now
            if self.ir.expression.integral_type in ufl.custom_integral_types:
                weights = self.backend.symbols.custom_weights_table
                weight = weights[iq.global_index]
            elif quadrature_invariant:
                weight = L.LiteralFloat(math.fsum(quadrature_rule.weights))
            else:
                weights = self.backend.symbols.weights_table(quadrature_rule)
                weight = weights[iq.global_index]

            if factor_index in fused_factor:
                base, shared = fused_factor[factor_index]
                scale_key = (quadrature_rule, expr_key(shared))
                combined, defined = self.get_temp_symbol("fwscale", scale_key)
                if not defined:
                    value = L.float_product([shared, weight])
                    self._record_value(combined, value)
                    intermediates += [L.VariableDecl(combined, value)]
                f, weight = base, combined

            # Define fw = f * weight
            fw_rhs = L.float_product([f, weight])
            if not isinstance(fw_rhs, L.Product):
                fw = fw_rhs
            else:
                # Define and cache scalar temp variable
                key = (quadrature_rule, factor_index, blockdata.all_factors_piecewise)
                fw, defined = self.get_temp_symbol("fw", key)
                if not defined:
                    input = [f, weight]
                    # filter only L.Symbol in input
                    input = [i for i in input if isinstance(i, L.Symbol)]
                    output = [fw]

                    # assert input and output are Symbol objects
                    assert all(isinstance(i, L.Symbol) for i in input)
                    assert all(isinstance(o, L.Symbol) for o in output)

                    self._record_value(fw, fw_rhs)
                    intermediates += [L.VariableDecl(fw, fw_rhs)]

            # A factor folded to a literal (e.g. a constant on a point facet) has
            # no symbol to list as an input.
            if isinstance(fw, L.Symbol):
                vars.append(fw)
            elif isinstance(fw, L.ArrayAccess):
                vars.append(fw.array)
            assert not blockdata.transposed, "Not handled yet"

            if unroll:
                # Constant tables at literal dofs read as literal values
                for dofs in itertools.product(*(range(index.sizes[0]) for index in B_indices)):
                    if self.ir.part == TensorPart.diagonal and len(dofs) == 2:
                        if dofs[0] != dofs[1]:
                            continue
                    literal = [
                        L.MultiIndex([L.LiteralInt(i)], index.sizes)
                        for i, index in zip(dofs, B_indices)
                    ]
                    arg_factors, _ = self.get_arg_factors(
                        blockdata, block_rank, quadrature_rule, domain, iq, literal
                    )
                    if any(L.is_zero_lexpr(factor) for factor in arg_factors):
                        continue
                    if self.ir.part == TensorPart.diagonal:
                        literal = literal[:1]
                    A_indices = self._element_tensor_indices(blockmap, blockdata, literal)
                    rhs_expressions[tuple(A_indices)].append(L.float_product([fw, *arg_factors]))
                continue

            # Fetch code to access modified arguments
            arg_factors, table = self.get_arg_factors(
                blockdata, block_rank, quadrature_rule, domain, iq, B_indices
            )
            tables += table
            # Define B_rhs = fw * arg_factors
            insert_rank = block_rank
            if self.ir.part == TensorPart.diagonal:
                insert_rank = 1
                B_indices = [B_indices[0]]
            B_rhs = L.float_product([fw] + arg_factors)

            A_indices = self._element_tensor_indices(blockmap, blockdata, B_indices[:insert_rank])
            rhs_expressions[tuple(A_indices)].append(B_rhs)

        # List of statements to keep in the inner loop
        keep = collections.defaultdict(list)

        for indices in rhs_expressions:
            keep[indices] = rhs_expressions[indices]

        body: list[L.LNode] = []

        A = self.backend.symbols.element_tensor
        for indices in keep:
            multi_index = L.MultiIndex(list(indices), A_shape)
            if unroll or block_rank == 1:
                body.append(L.AssignAdd(A[multi_index], L.Sum(keep[indices])))
            else:
                for expression in keep[indices]:
                    body.append(L.AssignAdd(A[multi_index], expression))

        # Nest with the last tensor index innermost when an entry sums more
        # than one term (e.g. gradient-gradient) -- GCC's vectoriser wants
        # this. A single-term entry (e.g. a plain mass matrix) prefers the
        # opposite, row-innermost order instead.
        multi_term = any(len(v) > 1 for v in keep.values())
        nest_indices = B_indices if multi_term else B_indices[::-1]
        if not unroll:
            body = [L.create_nested_for_loops(nest_indices, body)]
        input = [*vars, *tables]
        output = [A]

        # Make sure we don't have repeated symbols in input
        input = list(set(input))

        # assert input and output are Symbol objects
        assert all(isinstance(i, L.Symbol) for i in input)
        assert all(isinstance(o, L.Symbol) for o in output)

        annotations = []
        if len(B_indices) > 1 and not unroll:
            annotations.append(L.Annotation.licm)

        quadparts += [
            L.Section(
                "Tensor Computation",
                body,
                [],
                input,
                output,
                annotations,
                _TENSOR_COMPUTATION_DESCRIPTION,
            )
        ]

        return quadparts, intermediates
