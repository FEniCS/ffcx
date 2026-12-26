# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Tests for element tables."""

from unittest import mock

import basix
import basix.ufl
import numpy as np
import pytest
import ufl

import ffcx.ir.elementtables
import ffcx.options
from ffcx.compiler import compile_ufl_objects
from ffcx.ir.elementtables import (
    compute_quadrature_permutation_table,
    get_ffcx_table_values,
    permute_quadrature_interval,
    permute_quadrature_quadrilateral,
    permute_quadrature_triangle,
)


@pytest.mark.parametrize(
    "cell_name, average, entity_type",
    [("triangle", "cell", "cell"), ("triangle", "facet", "facet"), ("prism", "facet", "facet")],
)
def test_averaged_element_table(cell_name, average, entity_type):
    """Averaged basis tables reproduce the mean of a linear function on each entity."""
    cell = ufl.Cell(cell_name)
    cell_type = basix.CellType[cell_name]
    element = basix.ufl.element(
        "Lagrange", cell_name, 1, lagrange_variant=basix.LagrangeVariant.equispaced
    )
    tdim = cell.topological_dimension
    integral_type = "cell" if entity_type == "cell" else "exterior_facet"
    entity_dim = tdim if entity_type == "cell" else tdim - 1

    table = get_ffcx_table_values(
        np.empty((0, entity_dim)),
        cell,
        integral_type,
        element,
        average,
        entity_type,
        (0,) * tdim,
        0,
        0,
    )["array"]
    np.testing.assert_equal(table.shape, (1, cell.num_sub_entities(entity_dim), 1, element.dim))

    vertex_x = basix.geometry(cell_type)[:, 0]
    expected = [vertex_x[vertices].mean() for vertices in basix.topology(cell_type)[entity_dim]]
    coefficients = element.basix_element.points[:, 0]
    np.testing.assert_allclose(table[0, :, 0, :] @ coefficients, expected, atol=1e-12)


def test_mixed_element_table_offset():
    """Mixed element tables use Python integers for component offsets."""
    cell = ufl.Cell("triangle")
    rt = basix.ufl.element("RT", "triangle", 1)
    p = basix.ufl.element("DP", "triangle", 0)
    element = basix.ufl.mixed_element([rt, p])

    table = get_ffcx_table_values(
        np.array([[1 / 3, 1 / 3]]), cell, "cell", element, None, "cell", (0, 0), 2, 0
    )
    assert isinstance(table["offset"], int)
    assert table["offset"] == rt.dim


def test_table_tolerance_options(monkeypatch):
    """Every table comparison uses the table_rtol and table_atol options."""
    names = (
        "analyse_table_type",
        "is_permuted_table",
        "equal_tables",
        "compute_quadrature_permutation_table",
    )
    spies = {}
    for name in names:
        spies[name] = mock.Mock(wraps=getattr(ffcx.ir.elementtables, name))
        monkeypatch.setattr(ffcx.ir.elementtables, name, spies[name])

    domain = ufl.Mesh(basix.ufl.element("Lagrange", "quadrilateral", 1, shape=(2,)))
    V = ufl.FunctionSpace(domain, basix.ufl.element("Lagrange", "quadrilateral", 2))
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    # A sum factorised cell integral compares 1D factors; an interior facet
    # integral checks for permuted tables.
    form = u * v * ufl.dx + ufl.jump(u) * ufl.jump(v) * ufl.dS
    options = ffcx.options.get_options(
        {"sum_factorization": "always", "table_rtol": 1e-3, "table_atol": 1e-4}
    )
    compile_ufl_objects([form], options=options)

    for name in names:
        assert spies[name].call_args_list, name
        for call in spies[name].call_args_list:
            assert (call.kwargs["rtol"], call.kwargs["atol"]) == (1e-3, 1e-4), name


def quadrature_permutation_table(point_sets):
    options = ffcx.options.get_options()
    return compute_quadrature_permutation_table(
        point_sets, rtol=options["table_rtol"], atol=options["table_atol"]
    )


def interval_point_sets(rule, degree):
    points, _ = basix.make_quadrature(basix.CellType.interval, degree, rule=rule)
    return [permute_quadrature_interval(points, ref) for ref in range(2)]


def triangle_point_sets(rule, degree):
    points, _ = basix.make_quadrature(basix.CellType.triangle, degree, rule=rule)
    return [permute_quadrature_triangle(points, ref, rot) for rot in range(3) for ref in range(2)]


def quadrilateral_point_sets(rule, degree):
    points, _ = basix.make_quadrature(basix.CellType.quadrilateral, degree, rule=rule)
    return [
        permute_quadrature_quadrilateral(points, ref, rot) for rot in range(4) for ref in range(2)
    ]


@pytest.mark.parametrize("degree", range(10))
@pytest.mark.parametrize(
    "rule",
    [basix.QuadratureType.default, basix.QuadratureType.gauss_jacobi, basix.QuadratureType.gll],
)
def test_interval_rule_reorderable(rule, degree):
    """1D rules are symmetric about the midpoint, so a reordering exists."""
    point_sets = interval_point_sets(rule, degree)
    idx = quadrature_permutation_table(point_sets)
    assert idx is not None
    assert idx.shape == (2, point_sets[0].shape[0])


@pytest.mark.parametrize("degree", range(1, 10))
def test_triangle_xiao_gimbutas_reorderable(degree):
    """Xiao-Gimbutas triangle rules are invariant under the triangle's symmetries."""
    idx = quadrature_permutation_table(
        triangle_point_sets(basix.QuadratureType.xiao_gimbutas, degree)
    )
    assert idx is not None
    assert idx.shape[0] == 6


@pytest.mark.parametrize("degree", range(2, 10))
def test_triangle_gauss_jacobi_not_reorderable(degree):
    """The collapsed Gauss-Jacobi triangle rule is not symmetric from degree 2."""
    point_sets = triangle_point_sets(basix.QuadratureType.gauss_jacobi, degree)
    assert quadrature_permutation_table(point_sets) is None


@pytest.mark.parametrize("degree", range(13))
@pytest.mark.parametrize(
    "rule",
    [basix.QuadratureType.default, basix.QuadratureType.gauss_jacobi, basix.QuadratureType.gll],
)
def test_quadrilateral_rule_reorderable(rule, degree):
    """Tensor-product rules on the square are invariant under the square's symmetries."""
    idx = quadrature_permutation_table(quadrilateral_point_sets(rule, degree))
    assert idx is not None
    assert idx.shape[0] == 8


def test_asymmetric_point_set_not_reorderable():
    """No triangle symmetry maps an asymmetric point set to itself."""
    canonical = np.array([[0.1, 0.2], [0.7, 0.05], [0.3, 0.6]])
    permuted = permute_quadrature_triangle(canonical, reflections=1, rotations=1)
    assert quadrature_permutation_table([canonical, permuted]) is None


def test_many_to_one_match_not_reorderable():
    """Two points matching the same canonical point do not give a reordering."""
    canonical = np.array([[0.0], [0.5], [1.0]])
    permuted = np.array([[0.0], [0.0], [1.0]])
    assert quadrature_permutation_table([canonical, permuted]) is None


def test_quadrature_permutation_table_reorders_points():
    """Indexing the canonical points with the table gives each permuted point set."""
    points, _ = basix.make_quadrature(basix.CellType.triangle, 6)
    point_sets = [
        permute_quadrature_triangle(points, ref, rot) for rot in range(3) for ref in range(2)
    ]
    idx = quadrature_permutation_table(point_sets)
    assert idx is not None
    for v, permuted in enumerate(point_sets):
        np.testing.assert_allclose(point_sets[0][idx[v]], permuted)
