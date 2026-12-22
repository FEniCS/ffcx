# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Tests for element tables."""

import basix
import basix.ufl
import numpy as np
import pytest
import ufl

import ffcx.ir.elementtables
import ffcx.options
from ffcx.compiler import compile_ufl_objects
from ffcx.ir.elementtables import get_ffcx_table_values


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
    tolerances = []

    def record(function):
        def wrapped(*args, **kwargs):
            tolerances.append((function.__name__, kwargs.get("rtol"), kwargs.get("atol")))
            return function(*args, **kwargs)

        return wrapped

    for name in ("analyse_table_type", "is_permuted_table", "equal_tables"):
        monkeypatch.setattr(
            ffcx.ir.elementtables, name, record(getattr(ffcx.ir.elementtables, name))
        )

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

    assert {name for name, _, _ in tolerances} == {
        "analyse_table_type",
        "is_permuted_table",
        "equal_tables",
    }
    assert all((rtol, atol) == (1e-3, 1e-4) for _, rtol, atol in tolerances)
