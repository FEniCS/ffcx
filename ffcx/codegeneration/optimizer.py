"""Optimizer."""

import math
import typing
from collections import Counter, defaultdict
from collections.abc import Callable, Sequence

import ffcx.codegeneration.lnodes as L
from ffcx.ir.representationutils import QuadratureRule


def _pow2_exponent(node: L.LExpr) -> int | None:
    """Return e such that node == 2**e, if node is an exact literal power of two."""
    if isinstance(node, (L.LiteralFloat, L.LiteralInt)):
        if isinstance(node.value, complex):
            return None
        value = float(node.value)
        if value <= 0.0:
            return None
        mantissa, exponent = math.frexp(value)
        if mantissa == 0.5:
            return exponent - 1
    return None


def optimize(code: list[L.LNode], quadrature_rule: QuadratureRule) -> list[L.LNode]:
    """Optimize code.

    Args:
        code: List of LNodes to optimize.
        quadrature_rule: TODO.

    Returns:
        Optimized list of LNodes.
    """
    # Fuse sections with the same name and same annotations
    code = fuse_sections(code, "Coefficient")
    code = fuse_sections(code, "Jacobian")
    for i, section in enumerate(code):
        if isinstance(section, L.Section):
            if section.name == "Jacobian":
                section = reciprocal_cse(section)
            if L.Annotation.fuse in section.annotations:
                section = fuse_loops(section)
            if L.Annotation.licm in section.annotations:
                section = licm(section, quadrature_rule)
            code[i] = section

    return code


def reciprocal_cse_statements(
    statements: list[L.LNode], name_prefix: str = "recip"
) -> list[L.LNode]:
    """Replace repeated divisions by the same divisor with one reciprocal and multiplies.

    N divisions by the same value cost more than one reciprocal plus N
    multiplications, since division is markedly more expensive than
    multiplication on typical hardware. This is the same reassociation
    `-ffast-math`/`-freciprocal-math` would apply automatically, done
    unconditionally here: `a * (1.0 / b)` is not in general bit-identical to
    `a / b` (two roundings instead of one) unless `b` is an exact power of
    two, but the difference is at the ULP level, negligible next to
    quadrature/discretisation error.

    Args:
        statements: A flat list of statements (no nested loops expected --
            this targets piecewise/varying scalar partitions, not quadrature
            loop bodies).
        name_prefix: Prefix for the generated reciprocal symbols, kept distinct
            per call site so two calls in the same kernel can't clash.

    Returns:
        A new statement list with repeated divisions rewritten.
    """
    # Keyed by the divisor's structural identity (`expr_key`), not the LExpr
    # itself: a literal divisor is a `LiteralFloat`, which has no `__hash__`.
    divisor_counts: dict[_FactorKey, int] = defaultdict(int)
    for stmt in statements:
        if isinstance(stmt, L.VariableDecl) and isinstance(stmt.value, L.Div):
            divisor_counts[expr_key(stmt.value.rhs)] += 1

    recip_symbols: dict[_FactorKey, L.Symbol] = {}
    counter = 0
    new_statements: list[L.LNode] = []
    for stmt in statements:
        if (
            isinstance(stmt, L.VariableDecl)
            and isinstance(stmt.value, L.Div)
            and divisor_counts[expr_key(stmt.value.rhs)] >= 2
        ):
            divisor = stmt.value.rhs
            divisor_key = expr_key(divisor)
            if divisor_key not in recip_symbols:
                recip_expr = L.Div(L.LiteralFloat(1.0), divisor)
                recip_symbol = L.Symbol(f"{name_prefix}_{counter}", recip_expr.dtype)
                counter += 1
                recip_symbols[divisor_key] = recip_symbol
                new_statements.append(L.VariableDecl(recip_symbol, recip_expr))
            recip_symbol = recip_symbols[divisor_key]
            new_statements.append(L.VariableDecl(stmt.symbol, L.Mul(stmt.value.lhs, recip_symbol)))
        else:
            new_statements.append(stmt)

    return new_statements


def reciprocal_cse(section: L.Section) -> L.Section:
    """Apply :func:`reciprocal_cse_statements` to a Section's statements in place."""
    section.statements = reciprocal_cse_statements(section.statements)
    return section


def children(node: object) -> list[L.LNode]:
    """Return the direct sub-nodes of a statement or expression."""
    if isinstance(node, list):
        return node
    if isinstance(node, L.Section):
        return [*node.declarations, *node.statements]
    if isinstance(node, L.StatementList):
        return list(node.statements)
    if isinstance(node, L.ForRange):
        return [node.begin, node.end, *node.body.statements]
    if isinstance(node, L.VariableDecl):
        return [] if node.value is None else [node.value]
    if isinstance(node, (L.ArrayDecl, L.Comment)):
        return []
    if isinstance(node, L.Statement):
        return [node.expr]
    if isinstance(node, L.ArrayAccess):
        return [node.array, *node.indices]
    if isinstance(node, L.MultiIndex):
        return list(node.symbols)
    if isinstance(node, L.BinOp):
        return [node.lhs, node.rhs]
    if isinstance(node, (L.NaryOp, L.MathFunction)):
        return list(node.args)
    if isinstance(node, L.PrefixUnaryOp):
        return [node.arg]
    if isinstance(node, L.Conditional):
        return [node.condition, node.true, node.false]
    return []


def power_of_two_cse_statements(
    statements: list[L.LNode], speculative_out: set[str] | None = None
) -> list[L.LNode]:
    """Fold scalar chains that round-trip through exact powers of two.

    UFL's expansion of e.g. a symmetric gradient introduces factors of 2 and
    1/2 from different places (Voigt-style off-diagonal terms, a doubled
    derivative later halved, etc.), so ordinary CSE doesn't recognise them
    as equal -- even though multiplying/dividing by an exact power of two
    never rounds in IEEE-754: ``(x + x) * 0.5`` is bit-identical to ``x``.
    This walks a flat statement list tracking, for each declared scalar, the
    (base symbol, power-of-two exponent) pair its value equals, and replaces
    a statement whose value is already known under a different name with a
    reference to that name.

    Rerouting a statement back to `base` (or an earlier scaled symbol) can
    leave the statement it depended on with no remaining reader -- dead
    code, which GCC rejects under ``-Werror=unused-variable``. Whether
    that's true can depend on code outside this statement list, so this
    function doesn't decide it: symbols kept only speculatively are recorded
    into `speculative_out` for the caller to check against the fully
    assembled kernel body, via :func:`prune_dead_scalars`.

    Args:
        statements: A flat list of statements (piecewise/varying partition,
            no nested loops).
        speculative_out: If given, updated with the names of symbols kept
            only speculatively by this call.

    Returns:
        A new statement list with round-trip duplicates folded to aliases.
    """
    if speculative_out is None:
        speculative_out = set()
    # symbol name -> (base symbol, exponent) with value == base * 2**exponent
    canonical: dict[str, tuple[L.Symbol, int]] = {}
    # (base symbol name, exponent) -> symbol already known to hold that value
    seen: dict[tuple[str, int], L.Symbol] = {}

    def resolve(node: L.LExpr) -> tuple[L.Symbol, int] | None:
        """Look up a symbol's tracked (base, exponent), if any."""
        if isinstance(node, L.Symbol) and node.name in canonical:
            return canonical[node.name]
        return None

    new_statements: list[L.LNode] = []
    for stmt in statements:
        if not isinstance(stmt, L.VariableDecl):
            new_statements.append(stmt)
            continue

        value = stmt.value
        result: tuple[L.Symbol, int] | None = None

        if isinstance(value, L.Add) and value.lhs == value.rhs:
            operand = resolve(value.lhs)
            if operand is not None:
                base, exponent = operand
                result = (base, exponent + 1)
        elif isinstance(value, L.Mul):
            for factor, other in ((value.lhs, value.rhs), (value.rhs, value.lhs)):
                exponent_shift = _pow2_exponent(other)
                operand = resolve(factor)
                if exponent_shift is not None and operand is not None:
                    base, exponent = operand
                    result = (base, exponent + exponent_shift)
                    break
        elif isinstance(value, L.Div):
            exponent_shift = _pow2_exponent(value.rhs)
            operand = resolve(value.lhs)
            if exponent_shift is not None and operand is not None:
                base, exponent = operand
                result = (base, exponent - exponent_shift)

        if result is not None:
            base, exponent = result
            canonical[stmt.symbol.name] = (base, exponent)
            key = (base.name, exponent)
            if exponent == 0:
                # Exactly equal to `base` itself: a pure alias.
                new_statements.append(L.VariableDecl(stmt.symbol, base))
                continue
            elif key in seen:
                # Exactly equal to some earlier scaled symbol: also an alias.
                new_statements.append(L.VariableDecl(stmt.symbol, seen[key]))
                continue
            else:
                seen[key] = stmt.symbol
                speculative_out.add(stmt.symbol.name)
        else:
            # Opaque: this symbol is its own base, unrelated to anything earlier.
            canonical[stmt.symbol.name] = (stmt.symbol, 0)
            seen.setdefault((stmt.symbol.name, 0), stmt.symbol)

        new_statements.append(stmt)

    return new_statements


def _collect_referenced_names(node: object, out: set[str]) -> None:
    """Recursively collect every symbol name read anywhere in a code tree."""
    if isinstance(node, L.Symbol):
        out.add(node.name)
    for child in children(node):
        _collect_referenced_names(child, out)


@typing.overload
def _drop_unreferenced(node: list[L.LNode], dead: set[str]) -> list[L.LNode]: ...


@typing.overload
def _drop_unreferenced(node: L.LNode, dead: set[str]) -> L.LNode: ...


def _drop_unreferenced(node: L.LNode | list[L.LNode], dead: set[str]) -> L.LNode | list[L.LNode]:
    """Recursively rebuild a code tree, dropping VariableDecls named in `dead`."""
    if isinstance(node, list):
        return [
            _drop_unreferenced(n, dead)
            for n in node
            if not (isinstance(n, L.VariableDecl) and n.symbol.name in dead)
        ]
    if isinstance(node, L.Section):
        node.declarations = [
            declaration
            for declaration in node.declarations
            if not (isinstance(declaration, L.VariableDecl) and declaration.symbol.name in dead)
        ]
        node.output = [symbol for symbol in node.output if symbol.name not in dead]
        node.statements = _drop_unreferenced(node.statements, dead)
    elif isinstance(node, L.StatementList):
        node.statements = _drop_unreferenced(node.statements, dead)
    elif isinstance(node, L.ForRange):
        # Mutate the existing StatementList's statements in place rather
        # than wrapping the result in a new one: `body` may itself be a
        # single-element list holding one multi-statement StatementList,
        # and re-wrapping that a second time is a shape `as_statement`
        # cannot unwrap again.
        node.body.statements = _drop_unreferenced(node.body.statements, dead)
    return node


def scalar_declaration_names(code: list[L.LNode]) -> set[str]:
    """Return the names of every scalar declaration in a code tree.

    Generated scalar declarations are pure computations, so an unread one can
    be removed safely. Keeping this analysis on LNodes, rather than parsing
    formatted C, preserves lexical structure and works for every backend.
    """
    names: set[str] = set()

    def visit(node: object) -> None:
        if isinstance(node, list):
            for child in node:
                visit(child)
        elif isinstance(node, L.VariableDecl):
            names.add(node.symbol.name)
        elif isinstance(node, L.Section):
            visit(node.declarations)
            visit(node.statements)
        elif isinstance(node, L.StatementList):
            visit(node.statements)
        elif isinstance(node, L.ForRange):
            visit(node.body)

    visit(code)
    return names


def referenced_symbol_names(code: list[L.LNode]) -> set[str]:
    """Return the symbols read in a code tree."""
    referenced: set[str] = set()
    _collect_referenced_names(code, referenced)
    return referenced


def prune_unused_tables(code: list[L.LNode]) -> list[L.LNode]:
    """Remove top-level constant tables without any remaining accesses."""
    referenced = referenced_symbol_names(code)
    return [
        node
        for node in code
        if not (isinstance(node, L.ArrayDecl) and node.const and node.symbol.name not in referenced)
    ]


def prune_dead_scalars(code: list[L.LNode], candidates: set[str]) -> list[L.LNode]:
    """Remove scalar declarations in `candidates` that end up with no reader.

    :func:`power_of_two_cse_statements` can reroute a statement past an
    earlier one it depended on, leaving that one dead -- code GCC rejects
    under ``-Werror=unused-variable``. Call this once the whole kernel body
    is assembled, so a declaration read only by code outside its own
    partition (e.g. the tensor contraction) is still recognised as live.

    Args:
        code: The complete generated kernel body.
        candidates: Names that are safe to drop if nothing reads them --
            i.e. ones `power_of_two_cse_statements` itself introduced
            speculatively, never anything the caller didn't flag as such.

    Returns:
        `code`, with any now-dead candidate declarations removed. `code`'s
        Sections/ForRanges are mutated in place; the returned list is a new
        top-level list.
    """
    candidates = set(candidates)
    while True:
        referenced: set[str] = set()
        _collect_referenced_names(code, referenced)
        dead = candidates - referenced
        if not dead:
            return code
        code = _drop_unreferenced(code, dead)
        candidates -= dead


def fuse_sections(code: list[L.LNode], name: str) -> list[L.LNode]:
    """Fuse sections with the same name.

    Args:
        code: List of LNodes to fuse.
        name: Common name used by the sections that should be fused

    Returns:
        Fused list of LNodes.
    """
    statements: list[L.LNode] = []
    indices: list[int] = []
    input: list[L.Symbol] = []
    output: list[L.Symbol] = []
    declarations: list[L.Declaration] = []
    annotations: list[L.Annotation] = []
    description = None

    for i, section in enumerate(code):
        if isinstance(section, L.Section):
            if section.name == name:
                declarations.extend(section.declarations)
                statements.extend(section.statements)
                indices.append(i)
                input.extend(section.input)
                output.extend(section.output)
                annotations = section.annotations
                description = section.description

    # Remove duplicated inputs
    input = list(set(input))
    # Remove duplicated outputs
    output = list(set(output))

    section = L.Section(name, statements, declarations, input, output, annotations, description)

    # Replace the first section with the fused section
    code = code.copy()
    if indices:
        code[indices[0]] = section
        # Remove the other sections
        code = [c for i, c in enumerate(code) if i not in indices[1:]]

    return code


def fuse_loops(code: L.Section) -> L.Section:
    """Fuse loops with the same range and same annotations.

    Args:
        code: List of LNodes to fuse.

    Returns:
        Fused list of LNodes.
    """
    loops = defaultdict(list)
    output_code = []
    for statement in code.statements:
        if isinstance(statement, L.ForRange):
            id = (statement.index, statement.begin, statement.end)
            loops[id].append(statement.body)
        else:
            output_code.append(statement)

    for range, body in loops.items():
        output_code.append(L.ForRange(*range, body))

    return L.Section(
        code.name,
        output_code,
        code.declarations,
        code.input,
        code.output,
        description=code.description,
    )


def get_statements(statement: L.Statement | L.StatementList) -> list[L.LNode]:
    """Get statements from a statement list.

    Args:
        statement: Statement list.

    Returns:
        List of statements.
    """
    if isinstance(statement, L.StatementList):
        return [typing.cast(L.Statement, child).expr for child in statement.statements]
    else:
        return [statement.expr]


def check_dependency(statement: L.LExpr, index: L.LExpr) -> bool:
    """Check if a statement depends on a given index.

    Args:
        statement: Statement to check.
        index: Index to check.

    Returns:
        True if statement depends on index, False otherwise.
    """
    if isinstance(statement, L.ArrayAccess):
        if index in statement.indices:
            return True
        else:
            for i in statement.indices:
                if isinstance(i, L.Sum) or isinstance(i, L.Product):
                    if index in i.args:
                        return True
    elif isinstance(statement, L.Symbol):
        return False
    elif isinstance(statement, L.LiteralFloat) or isinstance(statement, L.LiteralInt):
        return False
    else:
        raise NotImplementedError(f"Statement {statement} not supported.")

    return False


_FactorKey: typing.TypeAlias = tuple[object, ...]


def expr_key(expr: object) -> _FactorKey:
    """Hashable identity of an expression, used to recognise equal factors.

    LNodes expressions are not generally hashable, so build a structural key
    that compares equal exactly when two expressions are the same expression.

    Args:
        expr: Expression to key.

    Returns:
        Hashable structural key.
    """
    if isinstance(expr, L.ArrayAccess):
        return ("array", expr.array.name, *(expr_key(i) for i in expr.indices))
    elif isinstance(expr, L.Symbol):
        return ("symbol", expr.name)
    elif isinstance(expr, L.LiteralFloat | L.LiteralInt):
        return ("literal", expr.value)
    elif isinstance(expr, L.PrefixUnaryOp):
        # PrefixUnaryOp (Neg, Not) has no __repr__ override, so it would
        # otherwise fall through to the identity-based default below.
        return (type(expr).__name__, expr_key(expr.arg))
    elif isinstance(expr, L.MathFunction):
        return ("math", expr.function, *(expr_key(arg) for arg in expr.args))
    args = getattr(expr, "args", None)
    if args is not None:
        return (type(expr).__name__, *(expr_key(a) for a in args))
    return (type(expr).__name__, repr(expr))


def licm(section: L.Section, quadrature_rule: QuadratureRule) -> L.Section:
    """Perform loop invariant code motion.

    Args:
        section: List of LNodes to optimize.
        quadrature_rule: TODO.

    Returns:
        Optimized list of LNodes.
    """
    assert L.Annotation.licm in section.annotations

    counter = 0

    # Check depth of loops
    depth = L.depth(section.statements[0])
    if depth != 2:
        return section

    # Get statements in the inner loop
    outer_loop = section.statements[0]
    assert isinstance(outer_loop, L.ForRange)
    inner_loop = outer_loop.body.statements[0]
    assert isinstance(inner_loop, L.ForRange)

    # Collect all expressions in the inner loop by corresponding RHS
    expressions = defaultdict(list)
    for body in inner_loop.body.statements:
        assert isinstance(body, (L.Statement, L.StatementList))
        statements = get_statements(body)
        assert isinstance(statements, list)
        for statement in statements:
            assert isinstance(statement, L.AssignAdd)  # Expecting AssignAdd
            lhs = statement.lhs
            assert isinstance(lhs, L.ArrayAccess)  # Expecting ArrayAccess
            expressions[lhs].append(statement.rhs)

    pre_loop: list[L.LNode] = []
    inner_body: list[L.LNode] = []
    assert isinstance(outer_loop.begin, L.LiteralInt) and isinstance(outer_loop.end, L.LiteralInt)
    size = outer_loop.end.value - outer_loop.begin.value
    # Every hoisted temp's assignment is collected here and emitted as one
    # shared loop below, rather than one ForRange per temp -- many small
    # loops back to back give the vectoriser nothing to work with.
    hoist_loop_body: list[L.LNode] = []
    # Structural key of an already-hoisted expression -> its temp symbol, so
    # identical hoisted expressions (e.g. vector Poisson's diagonal blocks)
    # are computed once instead of once per block entry.
    seen_hoisted: dict[_FactorKey, L.Symbol] = {}
    for lhs, rhs in expressions.items():
        # Group terms by the factors that stay in the inner loop: terms
        # sharing them differ only in what's hoisted, so one temporary can
        # hold their sum and the entry needs a single update.
        groups: dict[tuple[_FactorKey, ...], tuple[list[L.LExpr], list[L.LExpr]]] = {}
        terms: list[L.LExpr] = []
        for r in rhs:
            hoist_candidates = []
            keep = []
            # A single factor (e.g. a constant point-cell table folded away)
            # has nothing to hoist and is kept unchanged below
            factors = r.args if isinstance(r, L.Product) else [r]
            for arg in factors:
                if check_dependency(arg, inner_loop.index):
                    keep.append(arg)
                else:
                    hoist_candidates.append(arg)
            if len(hoist_candidates) > 1:
                key = tuple(expr_key(k) for k in keep)
                groups.setdefault(key, (keep, []))[1].append(L.Product(hoist_candidates))
            else:
                # Nothing worth hoisting, keep the term unchanged
                terms.append(r)

        for keep, hoisted in groups.values():
            rhs_hoisted = hoisted[0] if len(hoisted) == 1 else L.Sum(hoisted)
            hoisted_key = expr_key(rhs_hoisted)
            temp = seen_hoisted.get(hoisted_key)
            if temp is None:
                # Create new temp holding the sum of the hoisted terms
                name = f"temp_{counter}"
                counter += 1
                temp = L.Symbol(name, L.DataType.SCALAR)
                # No initialiser: every entry is written unconditionally by
                # the loop just below (a plain Assign, not AssignAdd), so a
                # zero-fill here would be a pure dead store.
                pre_loop.append(L.ArrayDecl(temp, size))
                hoist_loop_body.append(
                    L.Assign(L.ArrayAccess(temp, [outer_loop.index]), rhs_hoisted)
                )
                seen_hoisted[hoisted_key] = temp
            access = L.ArrayAccess(temp, [outer_loop.index])
            terms.append(L.Product([*keep, access]))

        # One read-modify-write of the entry instead of one per term
        if terms:
            inner_body.append(L.AssignAdd(lhs, terms[0] if len(terms) == 1 else L.Sum(terms)))

    if hoist_loop_body:
        pre_loop.append(
            L.ForRange(outer_loop.index, outer_loop.begin, outer_loop.end, hoist_loop_body)
        )

    # Rebuild the loop nest around the regrouped body
    new_inner = L.ForRange(inner_loop.index, inner_loop.begin, inner_loop.end, inner_body)
    new_outer = L.ForRange(outer_loop.index, outer_loop.begin, outer_loop.end, [new_inner])
    section.statements = pre_loop + [new_outer] + section.statements[1:]

    return section


_Polynomial: typing.TypeAlias = dict[tuple[_FactorKey, ...], complex | float | int]


def factor_scalar_sums(statements: list[L.LNode]) -> list[L.LNode]:
    """Factor bounded scalar polynomials and reuse equivalent expressions.

    Expand single-use arithmetic temporaries and short products, then extract
    the most frequent factor from each sum. Shared sums stay as symbols, and
    expansion stops at 32 terms to bound work on large differentiated forms.
    Prefer factors used elsewhere when frequencies tie, exposing shared
    subexpressions to the native compiler. Sorted monomials make this
    independent of Python's hash seed.

    Like reciprocal CSE, this reassociates floating-point arithmetic and can
    change rounding. Calls, array accesses and nonliteral divisors are opaque.
    The caller must prune scalar declarations after assembling the whole body.
    """
    max_terms = 32
    max_factors = 8
    uses: Counter[str] = Counter()

    def count(expr: object) -> None:
        if isinstance(expr, L.Symbol):
            uses[expr.name] += 1
        for child in children(expr):
            count(child)

    for stmt in statements:
        if isinstance(stmt, L.VariableDecl):
            count(stmt.value)

    # A polynomial maps a sorted tuple of atomic factor keys to a coefficient.
    expanded: dict[str, _Polynomial] = {}
    atoms: dict[_FactorKey, L.LExpr] = {}
    output: list[L.LNode] = []
    seen: dict[_FactorKey, L.Symbol] = {}

    def atom(expr: L.LExpr) -> _Polynomial:
        key = expr_key(expr)
        atoms[key] = expr
        return {(key,): 1}

    def polynomial(expr: L.LExpr) -> _Polynomial:
        if isinstance(expr, L.Symbol):
            return expanded[expr.name] if expr.name in expanded else atom(expr)
        if isinstance(expr, L.LiteralInt | L.LiteralFloat):
            return {(): expr.value}
        if isinstance(expr, L.Neg):
            return {key: -value for key, value in polynomial(expr.arg).items()}
        if isinstance(expr, L.Add):
            result = polynomial(expr.lhs).copy()
            for key, value in polynomial(expr.rhs).items():
                result[key] = result.get(key, 0) + value
            if len(result) > max_terms:
                return atom(expr)
            return {key: value for key, value in result.items() if value != 0}
        if isinstance(expr, L.Mul):
            lhs, rhs = polynomial(expr.lhs), polynomial(expr.rhs)
            if len(lhs) * len(rhs) > max_terms:
                return atom(expr)
            result: _Polynomial = {}
            for lk, lv in lhs.items():
                for rk, rv in rhs.items():
                    key = tuple(sorted(lk + rk, key=repr))
                    result[key] = result.get(key, 0) + lv * rv
            return {key: value for key, value in result.items() if value != 0}
        if isinstance(expr, L.Div) and isinstance(expr.rhs, L.LiteralInt | L.LiteralFloat):
            return {key: value / expr.rhs.value for key, value in polynomial(expr.lhs).items()}
        return atom(expr)

    def literal(value: complex | float | int) -> L.LExpr:
        return L.LiteralFloat(value) if isinstance(value, complex) else L.as_lexpr(value)

    def product(args: list[L.LExpr]) -> L.LExpr:
        return L.float_product(args)

    def build(terms: _Polynomial) -> L.LExpr:
        if not terms:
            return L.LiteralFloat(0.0)
        if len(terms) == 1:
            ((key, value),) = terms.items()
            return product([literal(value), *[atoms[arg] for arg in key]])
        counts = Counter(arg for key in terms for arg in sorted(set(key), key=repr))

        def priority(key: _FactorKey) -> tuple[int, int]:
            factor = atoms[key]
            reuse = uses[factor.name] if isinstance(factor, L.Symbol) else 0
            return counts[key], reuse

        best = max(counts, key=priority, default=None)
        if best is not None and counts[best] > 1:
            group: _Polynomial = {}
            rest: _Polynomial = {}
            for key, value in terms.items():
                if best in key:
                    factors = list(key)
                    factors.remove(best)
                    group[tuple(factors)] = value
                else:
                    rest[key] = value
            term = product([atoms[best], build(group)])
            return L.Sum([term, build(rest)]) if rest else term
        return L.Sum(
            [
                product([literal(value), *[atoms[arg] for arg in key]])
                for key, value in terms.items()
            ]
        )

    for stmt in statements:
        if not isinstance(stmt, L.VariableDecl) or not isinstance(
            stmt.value, L.Add | L.Mul | L.Neg | L.Div
        ):
            output.append(stmt)
            continue
        terms = polynomial(stmt.value)
        value = build(terms)
        key = expr_key(value)
        if key in seen:
            value = seen[key]
        else:
            seen[key] = stmt.symbol
        output.append(L.VariableDecl(stmt.symbol, value))
        if (uses[stmt.symbol.name] == 1 and len(terms) <= max_terms) or (
            len(terms) == 1 and len(next(iter(terms))) <= max_factors
        ):
            expanded[stmt.symbol.name] = terms
    return output


@typing.overload
def map_expressions(node: L.LExpr, fn: Callable[[L.LNode], L.LNode | None]) -> L.LExpr: ...


@typing.overload
def map_expressions(node: L.LNode, fn: Callable[[L.LNode], L.LNode | None]) -> L.LNode: ...


@typing.overload
def map_expressions(
    node: Sequence[L.LNode], fn: Callable[[L.LNode], L.LNode | None]
) -> list[L.LNode]: ...


def map_expressions(
    node: L.LNode | Sequence[L.LNode], fn: Callable[[L.LNode], L.LNode | None]
) -> L.LNode | list[L.LNode]:
    """Rebuild a statement or expression tree, replacing nodes with ``fn``.

    ``fn`` returns a replacement for a node or ``None`` to keep it and
    rebuild its operands.
    """
    if isinstance(node, Sequence):
        return [map_expressions(n, fn) for n in node]
    replacement = fn(node)
    if replacement is not None:
        assert not isinstance(node, L.LExpr) or isinstance(replacement, L.LExpr)
        return replacement
    if isinstance(node, L.Section):
        return L.Section(
            node.name,
            map_expressions(list(node.statements), fn),
            typing.cast(list[L.Declaration], map_expressions(node.declarations, fn)),
            node.input,
            node.output,
            node.annotations,
            node.description,
        )
    if isinstance(node, L.StatementList):
        return type(node)(map_expressions(list(node.statements), fn))
    if isinstance(node, L.ForRange):
        return L.ForRange(
            node.index,
            node.begin,
            node.end,
            map_expressions(list(node.body.statements), fn),
            keep_rolled=node.keep_rolled,
            no_vectorize=node.no_vectorize,
            vectorize_across=node.vectorize_across,
        )
    if isinstance(node, L.VariableDecl):
        value = None if node.value is None else map_expressions(node.value, fn)
        return L.VariableDecl(node.symbol, value)
    if isinstance(node, (L.ArrayDecl, L.Comment)):
        return node
    if isinstance(node, L.Statement):
        return L.Statement(map_expressions(node.expr, fn))
    if isinstance(node, L.MultiIndex):
        return L.MultiIndex([map_expressions(i, fn) for i in node.symbols], node.sizes)
    if isinstance(node, L.ArrayAccess):
        return L.ArrayAccess(node.array, [map_expressions(i, fn) for i in node.indices])
    if isinstance(node, L.MathFunction):
        return L.MathFunction(node.function, [map_expressions(a, fn) for a in node.args])
    if isinstance(node, L.NaryOp):
        return type(node)([map_expressions(a, fn) for a in node.args])
    if isinstance(node, L.BinOp):
        return type(node)(map_expressions(node.lhs, fn), map_expressions(node.rhs, fn))
    if isinstance(node, L.PrefixUnaryOp):
        return type(node)(map_expressions(node.arg, fn))
    if isinstance(node, L.Conditional):
        return L.Conditional(
            map_expressions(node.condition, fn),
            map_expressions(node.true, fn),
            map_expressions(node.false, fn),
        )
    return node


@typing.overload
def substitute(node: L.LExpr, symbol: L.Symbol, value: L.LExpr) -> L.LExpr: ...


@typing.overload
def substitute(node: L.LNode, symbol: L.Symbol, value: L.LExpr) -> L.LNode: ...


@typing.overload
def substitute(node: Sequence[L.LNode], symbol: L.Symbol, value: L.LExpr) -> list[L.LNode]: ...


def substitute(
    node: L.LNode | Sequence[L.LNode], symbol: L.Symbol, value: L.LExpr
) -> L.LNode | list[L.LNode]:
    """Replace every occurrence of ``symbol`` in a statement or expression tree."""
    return map_expressions(
        node, lambda n: value if isinstance(n, L.Symbol) and n == symbol else None
    )


def unroll_loop(body: list[L.LNode], index: L.Symbol, extent: int) -> list[L.LNode]:
    """Return copies of a loop body for each literal value of its index."""
    return [s for k in range(extent) for s in substitute(body, index, L.LiteralInt(k))]
