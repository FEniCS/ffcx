# Copyright (C) 2011-2017 Martin Sandve Alnæs
#
# This file is part of FFCx.(https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Algorithms for factorizing argument dependent monomials."""

import logging
from collections.abc import Sequence
from functools import singledispatch

from ufl import as_ufl, conditional
from ufl.classes import (
    Conditional,
    Conj,
    Division,
    Expr,
    GeometricQuantity,
    Imag,
    Product,
    Real,
    RealValue,
    Sum,
    Zero,
)

from ffcx.ir.analysis.graph import ExpressionGraph
from ffcx.ir.analysis.modified_terminals import (
    _ArgumentOrderingKey,
    analyse_modified_terminal,
    modified_terminal_arguments,
    strip_modified_terminal,
)

logger = logging.getLogger("ffcx")


def build_argument_indices(S: ExpressionGraph) -> list[int]:
    """Build ordered list of indices to modified arguments."""
    arg_indices = []
    for i, v in S.nodes.items():
        arg = strip_modified_terminal(v["expression"])
        if arg is not None and modified_terminal_arguments(arg):
            arg_indices.append(i)

    # Make a canonical ordering of vertex indices for modified arguments
    def arg_ordering_key(i: int) -> _ArgumentOrderingKey:
        """Return a key for sorting argument vertex indices.

        Key is based on the properties of the modified terminal.
        """
        mt = analyse_modified_terminal(S.nodes[i]["expression"])
        return mt.argument_ordering_key()

    ordered_arg_indices = sorted(arg_indices, key=arg_ordering_key)
    return ordered_arg_indices


def graph_insert(F: ExpressionGraph, expr: Expr) -> int:
    """Add new expression expr to factorisation graph or return existing index."""
    fi = F.e2i.get(expr)
    if fi is None:
        fi = F.number_of_nodes()
        F.add_node(fi, expression=expr)
        F.e2i[expr] = fi
    return fi


def is_real(F: ExpressionGraph, expr: Expr) -> bool:
    """Check if an argument-free expression in the graph is real in complex mode.

    Must agree with ``extract_dtype`` in LNodes: a function of real operands
    is evaluated as a real function, but the absolute value of a complex
    operand has complex type, so that, e.g., the square root of an expression
    that holds it can be complex.
    """
    if (terminal := strip_modified_terminal(expr)) is not None:
        return isinstance(terminal, (GeometricQuantity, RealValue, Zero))
    if isinstance(expr, (Imag, Real)):
        return True
    node = F.nodes[F.e2i[expr]]
    if "real" not in node:
        # The type of a conditional is that of its two values
        operands = expr.ufl_operands[1:] if isinstance(expr, Conditional) else expr.ufl_operands
        node["real"] = all(is_real(F, o) for o in operands)
    return bool(node["real"])


_ArgumentFactors = dict[tuple[int, ...], int]

# Reuse the empty factor map for expressions without arguments.
noargs: _ArgumentFactors = {}


@singledispatch
def handler(
    v: Expr,
    fac: Sequence[_ArgumentFactors],
    sf: Sequence[Expr | None],
    F: ExpressionGraph,
) -> _ArgumentFactors:
    """Handler."""
    # Error checking
    if any(fac):
        raise RuntimeError(
            f"Assuming that a {type(v)} cannot be applied to arguments. "
            "If this is wrong please report a bug."
        )
    # Record non-argument subexpression
    raise RuntimeError("No arguments")


@handler.register(Sum)
def handle_sum(
    v: Sum,
    fac: Sequence[_ArgumentFactors],
    sf: Sequence[Expr | None],
    F: ExpressionGraph,
) -> _ArgumentFactors:
    """Handle a sum."""
    if len(fac) != 2:
        raise RuntimeError("Assuming binary sum here. This can be fixed if needed.")

    fac0 = fac[0]
    fac1 = fac[1]
    argkeys = set(fac0) | set(fac1)

    if argkeys:  # f*arg + g*arg = (f+g)*arg
        argkeys = sorted(argkeys)
        keylen = len(argkeys[0])
        factors = {}
        for argkey in argkeys:
            if len(argkey) != keylen:
                raise RuntimeError("Expecting equal argument rank terms among summands.")

            fi0 = fac0.get(argkey)
            fi1 = fac1.get(argkey)
            if fi0 is None:
                assert fi1 is not None
                fisum = fi1
            elif fi1 is None:
                fisum = fi0
            else:
                f0 = F.nodes[fi0]["expression"]
                f1 = F.nodes[fi1]["expression"]
                fisum = graph_insert(F, f0 + f1)
            factors[argkey] = fisum

    else:  # non-arg + non-arg
        raise RuntimeError("No arguments")

    return factors


@handler.register(Product)
def handle_product(
    v: Product,
    fac: Sequence[_ArgumentFactors],
    sf: Sequence[Expr | None],
    F: ExpressionGraph,
) -> _ArgumentFactors:
    """Handle a product."""
    if len(fac) != 2:
        raise RuntimeError("Assuming binary product here. This can be fixed if needed.")
    fac0 = fac[0]
    fac1 = fac[1]

    if not fac0 and not fac1:  # non-arg * non-arg
        raise RuntimeError("No arguments")

    elif not fac0:  # non-arg * arg
        # Record products of non-arg operand with each factor of arg-dependent operand
        f0 = sf[0]
        factors = {}
        for k1 in sorted(fac1):
            f1 = F.nodes[fac1[k1]]["expression"]
            factors[k1] = graph_insert(F, f0 * f1)

    elif not fac1:  # arg * non-arg
        # Record products of non-arg operand with each factor of arg-dependent operand
        f1 = sf[1]
        factors = {}
        for k0 in sorted(fac0):
            f0 = F.nodes[fac0[k0]]["expression"]
            factors[k0] = graph_insert(F, f1 * f0)

    else:  # arg * arg
        # Record products of each factor of arg-dependent operand
        factors = {}
        for k0 in sorted(fac0):
            f0 = F.nodes[fac0[k0]]["expression"]
            for k1 in sorted(fac1):
                f1 = F.nodes[fac1[k1]]["expression"]
                argkey = tuple(sorted(k0 + k1))  # sort key for canonical representation
                factors[argkey] = graph_insert(F, f0 * f1)

    return factors


@handler.register(Conj)
def handle_conj(
    v: Conj,
    fac: Sequence[_ArgumentFactors],
    sf: Sequence[Expr | None],
    F: ExpressionGraph,
) -> _ArgumentFactors:
    """Handle a conjugation."""
    operand_factors = fac[0]
    if operand_factors:
        factors = {}
        for k in operand_factors:
            fi = operand_factors[k]
            f0 = F.nodes[fi]["expression"]
            # Drop the conjugate of a real factor, e.g. geometry, so that
            # it is recognised as equal to the factor
            factors[k] = fi if is_real(F, f0) else graph_insert(F, Conj(f0))
    else:
        raise RuntimeError("No arguments")

    return factors


@handler.register(Division)
def handle_division(
    v: Division,
    fac: Sequence[_ArgumentFactors],
    sf: Sequence[Expr | None],
    F: ExpressionGraph,
) -> _ArgumentFactors:
    """Handle a division."""
    fac0 = fac[0]
    fac1 = fac[1]
    assert not fac1, "Cannot divide by arguments."

    if fac0:  # arg / non-arg
        # Record products of non-arg operand with each factor of arg-dependent operand
        f1 = sf[1]
        factors = {}
        for k0 in sorted(fac0):
            f0 = F.nodes[fac0[k0]]["expression"]
            factors[k0] = graph_insert(F, f0 / f1)

    else:  # non-arg / non-arg
        raise RuntimeError("No arguments")

    return factors


@handler.register(Conditional)
def handle_conditional(
    v: Conditional,
    fac: Sequence[_ArgumentFactors],
    sf: Sequence[Expr | None],
    F: ExpressionGraph,
) -> _ArgumentFactors:
    """Handle a conditional."""
    fac0 = fac[0]
    fac1 = fac[1]
    fac2 = fac[2]
    assert not fac0, "Cannot have argument in condition."

    if not (fac1 or fac2):  # non-arg ? non-arg : non-arg
        raise RuntimeError("No arguments")
    else:
        f0 = sf[0]
        f1 = sf[1]
        f2 = sf[2]

        # Term conditional(c, argument, non-argument) is not legal unless non-argument is 0.0
        assert fac1 or isinstance(f1, Zero)
        assert fac2 or isinstance(f2, Zero)
        assert () not in fac1
        assert () not in fac2

        z = as_ufl(0.0)

        # In general, can decompose like this:
        #    conditional(c, sum_i fi*ui, sum_j fj*uj) -> sum_i conditional(c, fi, 0)*ui
        #    + sum_j conditional(c, 0, fj)*uj
        mas = sorted(set(fac1.keys()) | set(fac2.keys()))
        factors = {}
        for k in mas:
            fi1 = fac1.get(k)
            fi2 = fac2.get(k)
            f1 = z if fi1 is None else F.nodes[fi1]["expression"]
            f2 = z if fi2 is None else F.nodes[fi2]["expression"]
            factors[k] = graph_insert(F, conditional(f0, f1, f2))

    return factors


def compute_argument_factorization(S: ExpressionGraph, rank: int) -> ExpressionGraph:
    """Factorize a scalar expression graph by its scalar argument components.

    The returned graph starts with the argument nodes and then contains the
    argument-independent factors. Each target factor records the arguments
    it multiplies and the expression components it contributes to.
    """
    # Extract argument component subgraph
    arg_indices = build_argument_indices(S)
    AV = [S.nodes[i]["expression"] for i in arg_indices]

    # Data structure for building non-argument factors
    F = ExpressionGraph()

    # Insert arguments as first entries in factorisation graph
    # They will not be connected to other nodes, but will be available
    # and referred to by the factorisation indices of the 'target' nodes.
    for v in AV:
        graph_insert(F, v)

    # Adding 1.0 as an expression allows avoiding special representation
    # of arguments when first visited by representing "v" as "1*v"
    one_index = graph_insert(F, as_ufl(1.0))

    # Intermediate factorization for each vertex in SV on the format
    # SV_factors[si] = None # if SV[si] does not depend on arguments
    # SV_factors[si] = { argkey: fi } # if SV[si] does depend on arguments, where:
    #   FV[fi] is the expression SV[si] with arguments factored out
    #   argkey is a tuple with indices into SV for each of the argument components SV[si] depends on
    # SV_factors[si] = { argkey1: fi1, argkey2: fi2, ... } # if SV[si]
    # is a linear combination of multiple argkey configurations

    # Factorize each subexpression in order:
    for si, attr in S.nodes.items():
        deps = S.out_edges[si]
        v = attr["expression"]

        if si in arg_indices:
            assert len(deps) == 0
            # v is a modified Argument. An interpolation stands for every
            # argument its expression is linear in, so it takes that many
            # element tensor axes: repeat the vertex once per axis.
            slots = len(modified_terminal_arguments(strip_modified_terminal(v)))
            factors = {(si,) * slots: one_index}
        else:
            fac = [S.nodes[d]["factors"] for d in deps]
            if not any(fac):
                # Entirely scalar (i.e. no arg factors)
                # Just add unchanged to F
                graph_insert(F, v)
                factors = noargs
            else:
                # Get scalar factors for dependencies
                # which do not have arg factors
                sf = []
                for i, d in enumerate(deps):
                    if fac[i]:
                        sf.append(None)
                    else:
                        sf.append(S.nodes[d]["expression"])
                # Use appropriate handler to deal with Sum, Product, etc.
                factors = handler(v, fac, sf, F)

        attr["factors"] = factors

    assert len(F.nodes) == len(F.e2i)

    # Prepare a mapping from component of expression to factors
    component_factors: dict[int, _ArgumentFactors] = {}
    S_targets = [i for i, v in S.nodes.items() if v.get("target", False)]

    for S_target in S_targets:
        # Get the factorizations of the target values
        if S.nodes[S_target]["factors"] == {}:
            if rank == 0:
                # Functionals and expressions: store as no args * factor
                for comp in S.nodes[S_target]["component"]:
                    component_factors[comp] = {(): F.e2i[S.nodes[S_target]["expression"]]}
            else:
                # Zero form of arity 1 or higher: make factors empty
                pass
        else:
            # Forms of arity 1 or higher:
            # Map argkeys from indices into SV to indices into AV,
            # and resort keys for canonical representation
            for argkey, fi in S.nodes[S_target]["factors"].items():
                ai_fi = {tuple(sorted(arg_indices.index(si) for si in argkey)): fi}
                for comp in S.nodes[S_target]["component"]:
                    if component_factors.get(comp):
                        component_factors[comp].update(ai_fi)
                    else:
                        component_factors[comp] = ai_fi

    # Indices into F that are needed for final result
    for comp, target in component_factors.items():
        for argkey, fi in target.items():
            F.nodes[fi]["target"] = F.nodes[fi].get("target", [])
            F.nodes[fi]["target"].append(argkey)

            F.nodes[fi]["component"] = F.nodes[fi].get("component", [])
            F.nodes[fi]["component"].append(comp)

    # Compute dependencies in FV
    for i, v in F.nodes.items():
        expr = v["expression"]
        if not expr._ufl_is_terminal_ and not expr._ufl_is_terminal_modifier_:
            for o in expr.ufl_operands:
                F.add_edge(i, F.e2i[o])

    return F
