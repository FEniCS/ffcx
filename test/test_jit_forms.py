# Copyright (C) 2018-2026 Garth N. Wells, Matthew Scroggs, Paul T. Kühner and Jørgen S. Dokken
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later

import ctypes
import importlib.util
import math
import os
import re
import sys
import typing

import basix.ufl
import numpy as np
import numpy.typing as npt
import pytest
import sympy
import ufl
from sympy.abc import x, y, z

import ffcx.codegeneration.jit
import ffcx.options
from ffcx.codegeneration.utils import dtype_to_c_type, dtype_to_scalar_dtype


@pytest.mark.parametrize(
    "dtype,expected_result",
    [
        (
            "float64",
            np.array([[1.0, -0.5, -0.5], [-0.5, 0.5, 0.0], [-0.5, 0.0, 0.5]], dtype=np.float64),
        ),
        pytest.param(
            "complex128",
            np.array(
                [
                    [1.0 + 0j, -0.5 + 0j, -0.5 + 0j],
                    [-0.5 + 0j, 0.5 + 0j, 0.0 + 0j],
                    [-0.5 + 0j, 0.0 + 0j, 0.5 + 0j],
                ],
                dtype=np.complex128,
            ),
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
    ],
)
def test_laplace_bilinear_form_2d(dtype, expected_result, compile_args):
    element = basix.ufl.element("Lagrange", "triangle", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    space = ufl.FunctionSpace(domain, element)
    kappa = ufl.Constant(domain, shape=(2, 2))
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)

    a = ufl.tr(kappa) * ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx
    forms = [a]
    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )

    for f, compiled_f in zip(forms, compiled_forms):
        assert compiled_f.rank == len(f.arguments())

    ffi = module.ffi
    form0 = compiled_forms[0]

    offsets = form0.form_integral_offsets
    cell = module.lib.cell
    assert offsets[cell + 1] - offsets[cell] == 1
    integral_id = form0.form_integral_ids[offsets[cell]]
    assert integral_id == -1

    default_integral = form0.form_integrals[offsets[cell]]

    assert domain.ufl_coordinate_element().basix_hash() == default_integral.coordinate_element_hash

    A = np.zeros((3, 3), dtype=dtype)
    w = np.array([], dtype=dtype)

    kappa_value = np.array([[1.0, 2.0], [3.0, 4.0]])
    c = np.array(kappa_value.flatten(), dtype=dtype)

    xdtype = dtype_to_scalar_dtype(dtype)
    coords = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=xdtype)

    c_type, c_xtype = dtype_to_c_type(dtype), dtype_to_c_type(xdtype)
    kernel = getattr(default_integral, f"tabulate_tensor_{dtype}")
    kernel(
        ffi.cast(f"{c_type} *", A.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )

    assert np.allclose(A, np.trace(kappa_value) * expected_result)


@pytest.mark.parametrize(
    "dtype,expected_result",
    [
        (
            np.float32,
            np.array(
                [
                    [1.0 / 12.0, 1.0 / 24.0, 1.0 / 24.0],
                    [1.0 / 24.0, 1.0 / 12.0, 1.0 / 24.0],
                    [1.0 / 24.0, 1.0 / 24.0, 1.0 / 12.0],
                ],
                dtype=np.float32,
            ),
        ),
        # ("longdouble",
        #  np.array(
        #      [[1.0 / 12.0, 1.0 / 24.0, 1.0 / 24.0], [1.0 / 24.0, 1.0 / 12.0, 1.0 / 24.0],
        #       [1.0 / 24.0, 1.0 / 24.0, 1.0 / 12.0]],
        #      dtype=np.longdouble)),
        (
            np.float64,
            np.array(
                [
                    [1.0 / 12.0, 1.0 / 24.0, 1.0 / 24.0],
                    [1.0 / 24.0, 1.0 / 12.0, 1.0 / 24.0],
                    [1.0 / 24.0, 1.0 / 24.0, 1.0 / 12.0],
                ],
                dtype=np.float64,
            ),
        ),
        pytest.param(
            np.complex128,
            np.array(
                [
                    [1.0 / 12.0, 1.0 / 24.0, 1.0 / 24.0],
                    [1.0 / 24.0, 1.0 / 12.0, 1.0 / 24.0],
                    [1.0 / 24.0, 1.0 / 24.0, 1.0 / 12.0],
                ],
                dtype=np.complex128,
            ),
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
        pytest.param(
            np.complex64,
            np.array(
                [
                    [1.0 / 12.0, 1.0 / 24.0, 1.0 / 24.0],
                    [1.0 / 24.0, 1.0 / 12.0, 1.0 / 24.0],
                    [1.0 / 24.0, 1.0 / 24.0, 1.0 / 12.0],
                ],
                dtype=np.complex64,
            ),
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
    ],
)
def test_mass_bilinear_form_2d(dtype, expected_result, compile_args):
    element = basix.ufl.element("Lagrange", "triangle", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    space = ufl.FunctionSpace(domain, element)
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    a = ufl.inner(u, v) * ufl.dx
    L = ufl.conj(v) * ufl.dx
    forms = [a, L]
    _compiled_forms, _module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )


@pytest.mark.parametrize(
    "dtype,expected_result",
    [
        (
            "float64",
            np.array([[1.0, -0.5, -0.5], [-0.5, 0.5, 0.0], [-0.5, 0.0, 0.5]], dtype=np.float64)
            - (1.0 / 24.0) * np.array([[2, 1, 1], [1, 2, 1], [1, 1, 2]], dtype=np.float64),
        ),
        pytest.param(
            "complex128",
            np.array([[1.0, -0.5, -0.5], [-0.5, 0.5, 0.0], [-0.5, 0.0, 0.5]], dtype=np.complex128)
            - (1.0j / 24.0) * np.array([[2, 1, 1], [1, 2, 1], [1, 1, 2]], dtype=np.complex128),
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
    ],
)
def test_helmholtz_form_2d(dtype, expected_result, compile_args):
    element = basix.ufl.element("Lagrange", "triangle", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    space = ufl.FunctionSpace(domain, element)
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    if np.issubdtype(dtype, np.complexfloating):
        k = ufl.constantvalue.ComplexValue(1j)
    elif np.issubdtype(dtype, np.floating):
        k = 1.0
    else:
        raise RuntimeError(
            "Unknown mode type",
        )

    a = (ufl.inner(ufl.grad(u), ufl.grad(v)) - ufl.inner(k * u, v)) * ufl.dx
    forms = [a]
    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )

    for f, compiled_f in zip(forms, compiled_forms):
        assert compiled_f.rank == len(f.arguments())

    form0 = compiled_forms[0].form_integrals[0]

    A = np.zeros((3, 3), dtype=dtype)
    w = np.array([], dtype=dtype)
    c = np.array([], dtype=dtype)

    ffi = module.ffi
    xdtype = dtype_to_scalar_dtype(dtype)
    coords = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=xdtype)

    c_type, c_xtype = dtype_to_c_type(dtype), dtype_to_c_type(xdtype)
    kernel = getattr(form0, f"tabulate_tensor_{dtype}")
    kernel(
        ffi.cast(f"{c_type} *", A.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )

    np.testing.assert_allclose(A, expected_result)


@pytest.mark.parametrize(
    "dtype,expected_result",
    [
        (
            "float64",
            np.array(
                [
                    [0.5, -1 / 6, -1 / 6, -1 / 6],
                    [-1 / 6, 1 / 6, 0.0, 0.0],
                    [-1 / 6, 0.0, 1 / 6, 0.0],
                    [-1 / 6, 0.0, 0.0, 1 / 6],
                ],
                dtype=np.float64,
            ),
        ),
        pytest.param(
            "complex128",
            np.array(
                [
                    [0.5 + 0j, -1 / 6 + 0j, -1 / 6 + 0j, -1 / 6 + 0j],
                    [-1 / 6 + 0j, 1 / 6 + 0j, 0.0 + 0j, 0.0 + 0j],
                    [-1 / 6 + 0j, 0.0 + 0j, 1 / 6 + 0j, 0.0 + 0j],
                    [-1 / 6 + 0j, 0.0 + 0j, 0.0 + 0j, 1 / 6 + 0j],
                ],
                dtype=np.complex128,
            ),
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
    ],
)
def test_laplace_bilinear_form_3d(dtype, expected_result, compile_args):
    element = basix.ufl.element("Lagrange", "tetrahedron", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)))
    space = ufl.FunctionSpace(domain, element)
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    a = ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx
    forms = [a]
    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )

    for f, compiled_f in zip(forms, compiled_forms):
        assert compiled_f.rank == len(f.arguments())

    form0 = compiled_forms[0].form_integrals[0]

    A = np.zeros((4, 4), dtype=dtype)
    w = np.array([], dtype=dtype)
    c = np.array([], dtype=dtype)

    ffi = module.ffi
    xdtype = dtype_to_scalar_dtype(dtype)
    coords = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0], dtype=xdtype)

    c_type, c_xtype = dtype_to_c_type(dtype), dtype_to_c_type(xdtype)
    kernel = getattr(form0, f"tabulate_tensor_{dtype}")
    kernel(
        ffi.cast(f"{c_type} *", A.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )

    assert np.allclose(A, expected_result)


def test_form_coefficient(compile_args):
    element = basix.ufl.element("Lagrange", "triangle", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    space = ufl.FunctionSpace(domain, element)
    u, v = ufl.TestFunction(space), ufl.TrialFunction(space)
    g = ufl.Coefficient(space)
    a = g * ufl.inner(u, v) * ufl.dx
    forms = [a]
    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, cffi_extra_compile_args=compile_args
    )

    for f, compiled_f in zip(forms, compiled_forms):
        assert compiled_f.rank == len(f.arguments())

    form0 = compiled_forms[0].form_integrals[0]
    A = np.zeros((3, 3), dtype=np.float64)
    w = np.array([1.0, 1.0, 1.0], dtype=np.float64)
    c = np.array([], dtype=np.float64)
    perm = np.array([0], dtype=np.uint8)

    ffi = module.ffi
    coords = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=np.float64)

    kernel = getattr(form0, "tabulate_tensor_float64")
    kernel(
        ffi.cast("double  *", A.ctypes.data),
        ffi.cast("double  *", w.ctypes.data),
        ffi.cast("double  *", c.ctypes.data),
        ffi.cast("double  *", coords.ctypes.data),
        ffi.NULL,
        ffi.cast("uint8_t *", perm.ctypes.data),
        ffi.NULL,
    )

    A_analytic = np.array([[2, 1, 1], [1, 2, 1], [1, 1, 2]], dtype=np.float64) / 24.0
    A_diff = A - A_analytic
    assert np.isclose(A_diff.max(), 0.0)
    assert np.isclose(A_diff.min(), 0.0)


def test_subdomains(compile_args):
    element = basix.ufl.element("Lagrange", "triangle", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    space = ufl.FunctionSpace(domain, element)
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    a0 = ufl.inner(u, v) * ufl.dx + ufl.inner(u, v) * ufl.dx(2)
    a1 = ufl.inner(u, v) * ufl.dx(2) + ufl.inner(u, v) * ufl.dx
    a2 = ufl.inner(u, v) * ufl.dx(2) + ufl.inner(u, v) * ufl.dx(1)
    a3 = ufl.inner(u, v) * ufl.ds(210) + ufl.inner(u, v) * ufl.ds(0)
    forms = [a0, a1, a2, a3]
    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, options={"scalar_type": "float64"}, cffi_extra_compile_args=compile_args
    )

    for f, compiled_f in zip(forms, compiled_forms):
        assert compiled_f.rank == len(f.arguments())

    form0 = compiled_forms[0]
    offsets = form0.form_integral_offsets
    cell = module.lib.cell
    ids = [form0.form_integral_ids[j] for j in range(offsets[cell], offsets[cell + 1])]
    assert ids[0] == -1 and ids[1] == 2

    form1 = compiled_forms[1]
    offsets = form1.form_integral_offsets
    ids = [form1.form_integral_ids[j] for j in range(offsets[cell], offsets[cell + 1])]
    assert ids[0] == -1 and ids[1] == 2

    form2 = compiled_forms[2]
    offsets = form2.form_integral_offsets
    ids = [form2.form_integral_ids[j] for j in range(offsets[cell], offsets[cell + 1])]
    assert ids[0] == 1 and ids[1] == 2

    form3 = compiled_forms[3]
    offsets = form3.form_integral_offsets
    assert offsets[cell + 1] - offsets[cell] == 0
    exf = module.lib.exterior_facet
    ids = [form3.form_integral_ids[j] for j in range(offsets[exf], offsets[exf + 1])]
    assert ids[0] == 0 and ids[1] == 210


@pytest.mark.parametrize(
    "dtype",
    [
        "float64",
        pytest.param(
            "complex128",
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
    ],
)
def test_interior_facet_integral(dtype, compile_args):
    element = basix.ufl.element("Lagrange", "triangle", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    space = ufl.FunctionSpace(domain, element)
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    a0 = ufl.inner(ufl.jump(ufl.grad(u)), ufl.jump(ufl.grad(v))) * ufl.dS
    forms = [a0]
    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )

    for f, compiled_f in zip(forms, compiled_forms):
        assert compiled_f.rank == len(f.arguments())

    ffi = module.ffi

    form0 = compiled_forms[0]

    ffi = module.ffi

    integral0 = form0.form_integrals[0]
    A = np.zeros((6, 6), dtype=dtype)
    w = np.array([], dtype=dtype)
    c = np.array([], dtype=dtype)

    facets = np.array([0, 2], dtype=np.intc)
    perms = np.array([0, 1], dtype=np.uint8)

    xdtype = dtype_to_scalar_dtype(dtype)
    coords = np.array(
        [
            [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0],
        ],
        dtype=xdtype,
    )

    c_type = dtype_to_c_type(dtype)
    c_xtype = dtype_to_c_type(xdtype)
    kernel = getattr(integral0, f"tabulate_tensor_{dtype}")
    kernel(
        ffi.cast(f"{c_type}  *", A.ctypes.data),
        ffi.cast(f"{c_type}  *", w.ctypes.data),
        ffi.cast(f"{c_type}  *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.cast("int *", facets.ctypes.data),
        ffi.cast("uint8_t *", perms.ctypes.data),
        ffi.NULL,
    )


def _interior_facet_permutation_reference(
    cellname, facet_cellname, facet_verts, uval, compile_args, dx_metadata=None
):
    """Independent reference for an interior-facet 'u(+) * u(-) * dS' probe.

    Returns the integral of u**2 over the shared facet, computed directly
    as a plain cell integral on a standalone mesh of the facet's own cell
    type -- this is what 'u(+) * u(-) * dS' *should* equal whenever the
    two sides' traces are correctly matched to the same physical points.

    `dx_metadata`, if given, is passed to the reference `dx` measure too,
    so a caller using a non-default quadrature rule for the interior-facet
    form under test can match it exactly here.
    """
    element = basix.ufl.element("Lagrange", facet_cellname, 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", facet_cellname, 1, shape=(3,)))
    space = ufl.FunctionSpace(domain, element)
    u = ufl.Coefficient(space)
    dx = ufl.Measure("dx", domain=domain, metadata=dx_metadata)
    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        [u * u * dx], options={"scalar_type": "float64"}, cffi_extra_compile_args=compile_args
    )
    integral0 = compiled_forms[0].form_integrals[0]
    kernel = getattr(integral0, "tabulate_tensor_float64")
    w = np.array([uval(p) for p in facet_verts], dtype="float64")
    c = np.array([], dtype="float64")
    coords = facet_verts.flatten().astype("float64")
    A = np.zeros(1, dtype="float64")
    ffi = module.ffi
    kernel(
        ffi.cast("double *", A.ctypes.data),
        ffi.cast("double *", w.ctypes.data),
        ffi.cast("double *", c.ctypes.data),
        ffi.cast("double *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )
    return A[0]


@pytest.mark.parametrize(
    "permutation,matches", list(enumerate([False, False, False, False, True, False]))
)
def test_interior_facet_integral_tetrahedron(permutation, matches, compile_args):
    """Interior-facet ('dS') regression oracle for a tetrahedron parent (nperm=6).

    The specific relative orientation tested here (which local facet
    vertex order the "-" cell uses for its shared facet, and which
    single `permutation` value out of 0..5 correctly reconciles it with
    the "+" cell's own, canonical order) was determined empirically
    against today's (pre-refactor) FFCx and is pinned as the expected
    behaviour going forward.
    """
    element = basix.ufl.element("Lagrange", "tetrahedron", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)))
    space = ufl.FunctionSpace(domain, element)
    u = ufl.Coefficient(space)
    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        [u("+") * u("-") * ufl.dS],
        options={"scalar_type": "float64"},
        cffi_extra_compile_args=compile_args,
    )
    integral0 = compiled_forms[0].form_integrals[0]
    kernel = getattr(integral0, "tabulate_tensor_float64")

    # "+" cell: the reference tetrahedron. Its facet 0 (basix convention:
    # local vertices [1, 2, 3]) is the shared facet.
    plus_verts = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    shared_pts = plus_verts[[1, 2, 3]]

    # "-" cell: shares the same 3 physical points on its own facet 0, but
    # assigns them to its local vertices [1, 2, 3] in a different (fixed,
    # deliberately non-identity) order, plus an arbitrary opposite vertex.
    minus_local123 = shared_pts[[2, 0, 1]]
    minus_v0 = np.array([1.0, 1.0, 1.0])
    minus_verts = np.vstack([minus_v0, minus_local123])

    def uval(p):
        return p[0] + 2 * p[1] + 3 * p[2]

    w = np.concatenate([[uval(p) for p in plus_verts], [uval(p) for p in minus_verts]]).astype(
        "float64"
    )
    c = np.array([], dtype="float64")
    coords = np.concatenate([plus_verts.flatten(), minus_verts.flatten()]).astype("float64")

    A = np.zeros(1, dtype="float64")
    facets = np.array([0, 0], dtype=np.intc)
    perms = np.array([0, permutation], dtype=np.uint8)
    ffi = module.ffi
    kernel(
        ffi.cast("double *", A.ctypes.data),
        ffi.cast("double *", w.ctypes.data),
        ffi.cast("double *", c.ctypes.data),
        ffi.cast("double *", coords.ctypes.data),
        ffi.cast("int *", facets.ctypes.data),
        ffi.cast("uint8_t *", perms.ctypes.data),
        ffi.NULL,
    )

    reference = _interior_facet_permutation_reference(
        "tetrahedron", "triangle", shared_pts, uval, compile_args
    )
    assert np.isclose(A[0], reference) == matches


@pytest.mark.parametrize(
    "permutation,matches", list(enumerate([True, False, False, False, False, False, False, False]))
)
def test_interior_facet_integral_hexahedron(permutation, matches, compile_args):
    """Interior-facet ('dS') regression oracle for a hexahedron parent (nperm=8).

    Here the "-" cell shares its facet 0 (basix
    convention: local vertices [0, 1, 2, 3]) with the "+" cell's own
    facet 0, using the *identity* physical-point assignment, so the
    correct permutation is 0 (verified empirically against today's
    pre-refactor FFCx).
    """
    element = basix.ufl.element("Lagrange", "hexahedron", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "hexahedron", 1, shape=(3,)))
    space = ufl.FunctionSpace(domain, element)
    u = ufl.Coefficient(space)
    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        [u("+") * u("-") * ufl.dS],
        options={"scalar_type": "float64"},
        cffi_extra_compile_args=compile_args,
    )
    integral0 = compiled_forms[0].form_integrals[0]
    kernel = getattr(integral0, "tabulate_tensor_float64")

    plus_verts = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
            [1.0, 1.0, 1.0],
        ]
    )
    shared_pts = plus_verts[[0, 1, 2, 3]]

    # "-" cell: shares facet 0 with the identity physical-point
    # assignment, offset along -z so it's a genuine, distinct cell.
    minus_verts = np.zeros((8, 3))
    minus_verts[[0, 1, 2, 3]] = shared_pts
    minus_verts[[4, 5, 6, 7]] = shared_pts + np.array([0.0, 0.0, -1.0])

    def uval(p):
        return p[0] + 2 * p[1] + 3 * p[2]

    w = np.concatenate([[uval(p) for p in plus_verts], [uval(p) for p in minus_verts]]).astype(
        "float64"
    )
    c = np.array([], dtype="float64")
    coords = np.concatenate([plus_verts.flatten(), minus_verts.flatten()]).astype("float64")

    A = np.zeros(1, dtype="float64")
    facets = np.array([0, 0], dtype=np.intc)
    perms = np.array([0, permutation], dtype=np.uint8)
    ffi = module.ffi
    kernel(
        ffi.cast("double *", A.ctypes.data),
        ffi.cast("double *", w.ctypes.data),
        ffi.cast("double *", c.ctypes.data),
        ffi.cast("double *", coords.ctypes.data),
        ffi.cast("int *", facets.ctypes.data),
        ffi.cast("uint8_t *", perms.ctypes.data),
        ffi.NULL,
    )

    reference = _interior_facet_permutation_reference(
        "hexahedron", "quadrilateral", shared_pts, uval, compile_args
    )
    assert np.isclose(A[0], reference) == matches


def test_interior_facet_integral_tetrahedron_gauss_jacobi_fallback(compile_args):
    """Test of permutation tables for non-symmetric quadrature rules.

    The element tabulation should fall back to storing all basis value
    tables for the "gauss_jacobi" rule on a triangle facet at degree >= 2.
    """
    metadata = {"quadrature_rule": "gauss_jacobi", "quadrature_degree": 3}
    element = basix.ufl.element("Lagrange", "tetrahedron", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)))
    space = ufl.FunctionSpace(domain, element)
    u = ufl.Coefficient(space)
    dS = ufl.Measure("dS", domain=domain, metadata=metadata)
    compiled_forms, module, code = ffcx.codegeneration.jit.compile_forms(
        [u("+") * u("-") * dS],
        options={"scalar_type": "float64"},
        cffi_extra_compile_args=compile_args,
    )
    # Confirm the fallback is actually reached, not just correct in theory:
    # no compact quadrature-permutation table ("QPT"-prefixed symbol) is
    # emitted for this rule.
    assert "QPT" not in code[1]

    integral0 = compiled_forms[0].form_integrals[0]
    kernel = getattr(integral0, "tabulate_tensor_float64")

    plus_verts = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    shared_pts = plus_verts[[1, 2, 3]]
    minus_local123 = shared_pts[[2, 0, 1]]
    minus_v0 = np.array([1.0, 1.0, 1.0])
    minus_verts = np.vstack([minus_v0, minus_local123])

    def uval(p):
        return p[0] + 2 * p[1] + 3 * p[2]

    w = np.concatenate([[uval(p) for p in plus_verts], [uval(p) for p in minus_verts]]).astype(
        "float64"
    )
    c = np.array([], dtype="float64")
    coords = np.concatenate([plus_verts.flatten(), minus_verts.flatten()]).astype("float64")
    ffi = module.ffi

    reference = _interior_facet_permutation_reference(
        "tetrahedron", "triangle", shared_pts, uval, compile_args, dx_metadata=metadata
    )
    for permutation in range(6):
        A = np.zeros(1, dtype="float64")
        facets = np.array([0, 0], dtype=np.intc)
        perms = np.array([0, permutation], dtype=np.uint8)
        kernel(
            ffi.cast("double *", A.ctypes.data),
            ffi.cast("double *", w.ctypes.data),
            ffi.cast("double *", c.ctypes.data),
            ffi.cast("double *", coords.ctypes.data),
            ffi.cast("int *", facets.ctypes.data),
            ffi.cast("uint8_t *", perms.ctypes.data),
            ffi.NULL,
        )
        assert np.isclose(A[0], reference) == (permutation == 4)


def test_interior_facet_integral_tetrahedron_custom_quadrature_fallback(compile_args):
    """Same as the `gauss_jacobi` fallback test above, but for a genuinely

    arbitrary `"custom"` quadrature rule with no structural guarantee
    whatsoever -- gatherability can never be assumed for a custom rule,
    only checked, and this proves the fallback is reachable and correct
    for that case specifically too, not just for `gauss_jacobi`.
    """
    # Points deliberately not respecting the triangle's own symmetry.
    metadata = {
        "quadrature_rule": "custom",
        "quadrature_points": np.array([[0.1, 0.2], [0.7, 0.05], [0.3, 0.6]]),
        "quadrature_weights": np.array([1.0 / 6, 1.0 / 6, 1.0 / 6]),
    }
    element = basix.ufl.element("Lagrange", "tetrahedron", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)))
    space = ufl.FunctionSpace(domain, element)
    u = ufl.Coefficient(space)
    dS = ufl.Measure("dS", domain=domain, metadata=metadata)
    compiled_forms, module, code = ffcx.codegeneration.jit.compile_forms(
        [u("+") * u("-") * dS],
        options={"scalar_type": "float64"},
        cffi_extra_compile_args=compile_args,
    )
    assert "QPT" not in code[1]

    integral0 = compiled_forms[0].form_integrals[0]
    kernel = getattr(integral0, "tabulate_tensor_float64")

    plus_verts = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    shared_pts = plus_verts[[1, 2, 3]]
    minus_local123 = shared_pts[[2, 0, 1]]
    minus_v0 = np.array([1.0, 1.0, 1.0])
    minus_verts = np.vstack([minus_v0, minus_local123])

    def uval(p):
        return p[0] + 2 * p[1] + 3 * p[2]

    w = np.concatenate([[uval(p) for p in plus_verts], [uval(p) for p in minus_verts]]).astype(
        "float64"
    )
    c = np.array([], dtype="float64")
    coords = np.concatenate([plus_verts.flatten(), minus_verts.flatten()]).astype("float64")
    ffi = module.ffi

    reference = _interior_facet_permutation_reference(
        "tetrahedron", "triangle", shared_pts, uval, compile_args, dx_metadata=metadata
    )
    for permutation in range(6):
        A = np.zeros(1, dtype="float64")
        facets = np.array([0, 0], dtype=np.intc)
        perms = np.array([0, permutation], dtype=np.uint8)
        kernel(
            ffi.cast("double *", A.ctypes.data),
            ffi.cast("double *", w.ctypes.data),
            ffi.cast("double *", c.ctypes.data),
            ffi.cast("double *", coords.ctypes.data),
            ffi.cast("int *", facets.ctypes.data),
            ffi.cast("uint8_t *", perms.ctypes.data),
            ffi.NULL,
        )
        assert np.isclose(A[0], reference) == (permutation == 4)


@pytest.mark.parametrize(
    "dtype",
    [
        "float64",
        pytest.param(
            "complex128",
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
    ],
)
def test_conditional(dtype, compile_args):
    element = basix.ufl.element("Lagrange", "triangle", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    space = ufl.FunctionSpace(domain, element)
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    x = ufl.SpatialCoordinate(domain)
    condition = ufl.Or(ufl.ge(ufl.real(x[0] + x[1]), 0.1), ufl.ge(ufl.real(x[1] + x[1] ** 2), 0.1))
    c1 = ufl.conditional(condition, 2.0, 1.0)
    a = c1 * ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx

    x1x2 = ufl.real(x[0] + ufl.as_ufl(2) * x[1])
    c2 = ufl.conditional(ufl.ge(x1x2, 0), 6.0, 0.0)
    b = c2 * ufl.conj(v) * ufl.dx

    forms = [a, b]

    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )

    form0 = compiled_forms[0].form_integrals[0]
    form1 = compiled_forms[1].form_integrals[0]

    ffi = module.ffi

    A1 = np.zeros((3, 3), dtype=dtype)
    w1 = np.array([1.0, 1.0, 1.0], dtype=dtype)
    c = np.array([], dtype=dtype)

    xdtype = dtype_to_scalar_dtype(dtype)
    coords = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=xdtype)

    c_type, c_xtype = dtype_to_c_type(dtype), dtype_to_c_type(xdtype)
    kernel0 = ffi.cast(
        f"ufcx_tabulate_tensor_{dtype} *", getattr(form0, f"tabulate_tensor_{dtype}")
    )
    kernel0(
        ffi.cast(f"{c_type} *", A1.ctypes.data),
        ffi.cast(f"{c_type} *", w1.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )

    expected_result = np.array([[2, -1, -1], [-1, 1, 0], [-1, 0, 1]], dtype=dtype)
    assert np.allclose(A1, expected_result)

    A2 = np.zeros(3, dtype=dtype)
    w2 = np.array([1.0, 1.0, 1.0], dtype=dtype)

    kernel1 = ffi.cast(
        f"ufcx_tabulate_tensor_{dtype} *", getattr(form1, f"tabulate_tensor_{dtype}")
    )
    kernel1(
        ffi.cast(f"{c_type} *", A2.ctypes.data),
        ffi.cast(f"{c_type} *", w2.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )

    expected_result = np.ones(3, dtype=dtype)
    assert np.allclose(A2, expected_result)


def test_custom_quadrature(compile_args):
    ve = basix.ufl.element("P", "triangle", 1, shape=(2,))
    mesh = ufl.Mesh(ve)

    e = basix.ufl.element("P", mesh.ufl_cell().cellname, 2)
    V = ufl.FunctionSpace(mesh, e)
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)

    points = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.5, 0.5], [0.0, 0.5], [0.5, 0.0]]
    weights = [1 / 12] * 6
    a = (
        u
        * v
        * ufl.dx(
            metadata={
                "quadrature_rule": "custom",
                "quadrature_points": points,
                "quadrature_weights": weights,
            }
        )
    )

    forms = [a]
    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, cffi_extra_compile_args=compile_args
    )

    ffi = module.ffi
    form = compiled_forms[0]
    default_integral = form.form_integrals[0]

    A = np.zeros((6, 6), dtype=np.float64)
    w = np.array([], dtype=np.float64)
    c = np.array([], dtype=np.float64)

    coords = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=np.float64)

    kernel = getattr(default_integral, "tabulate_tensor_float64")
    kernel(
        ffi.cast("double *", A.ctypes.data),
        ffi.cast("double *", w.ctypes.data),
        ffi.cast("double *", c.ctypes.data),
        ffi.cast("double *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )

    # Check that A is diagonal
    assert np.count_nonzero(A - np.diag(np.diagonal(A))) == 0


def test_curl_curl(compile_args):
    V = basix.ufl.element("N1curl", "triangle", 2)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    space = ufl.FunctionSpace(domain, V)
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    a = ufl.inner(ufl.curl(u), ufl.curl(v)) * ufl.dx

    forms = [a]
    _compiled_forms, _module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, cffi_extra_compile_args=compile_args
    )


def lagrange_triangle_symbolic(order, corners=((1, 0), (2, 0), (0, 1)), fun=lambda i: i):
    from sympy import S

    poly_basis = [x**i * y**j for i in range(order + 1) for j in range(order + 1 - i)]
    # vertices
    eval_points = [S(c) for c in corners]
    # edges
    for e in basix.topology(basix.CellType.triangle)[1]:
        p0 = corners[e[0]]
        p1 = corners[e[1]]
        if order > 3:
            raise NotImplementedError
        elif order == 3:
            eval_points += [
                tuple(S(a) + (b - a) * i for a, b in zip(p0, p1))
                for i in [(1 - 1 / sympy.sqrt(5)) / 2, (1 + 1 / sympy.sqrt(5)) / 2]
            ]
        else:
            eval_points += [
                tuple(S(a) + sympy.Rational((b - a) * i, order) for a, b in zip(p0, p1))
                for i in range(1, order)
            ]
    # face
    for f in basix.topology(basix.CellType.triangle)[2]:
        p0 = corners[f[0]]
        p1 = corners[f[1]]
        p2 = corners[f[2]]
        eval_points += [
            tuple(
                S(a) + sympy.Rational((b - a) * i, order) + sympy.Rational((c - a) * j, order)
                for a, b, c in zip(p0, p1, p2)
            )
            for i in range(1, order)
            for j in range(1, order - i)
        ]

    dual_mat = [[f.subs(x, p[0]).subs(y, p[1]) for p in eval_points] for f in poly_basis]
    dual_mat = sympy.Matrix(dual_mat)
    mat = dual_mat.inv()
    functions = [sum(i * j for i, j in zip(mat.row(k), poly_basis)) for k in range(mat.rows)]
    results = []
    for f in functions:
        integrand = fun(f)
        results.append(integrand.integrate((x, 1 - y, 2 - 2 * y), (y, 0, 1)))
    return results


@pytest.mark.parametrize("dtype", ["float64"])
@pytest.mark.parametrize(
    "sym_fun,ufl_fun",
    [
        (lambda i: i, lambda i: i),
        (lambda i: i.diff(x), lambda i: ufl.grad(i)[0]),
        (lambda i: i.diff(y), lambda i: ufl.grad(i)[1]),
    ],
)
@pytest.mark.parametrize("order", [1, 2, 3])
def test_lagrange_triangle(compile_args, order, dtype, sym_fun, ufl_fun):
    sym = lagrange_triangle_symbolic(order, fun=sym_fun)
    element = basix.ufl.element("Lagrange", "triangle", order)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    space = ufl.FunctionSpace(domain, element)
    v = ufl.TestFunction(space)

    a = ufl_fun(v) * ufl.dx
    forms = [a]
    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )

    ffi = module.ffi
    form0 = compiled_forms[0]

    assert form0.form_integral_offsets[module.lib.cell + 1] == 1
    default_integral = form0.form_integrals[0]

    b = np.zeros((order + 2) * (order + 1) // 2, dtype=dtype)
    w = np.array([], dtype=dtype)
    xdtype = dtype_to_scalar_dtype(dtype)
    coords = np.array([[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=xdtype)

    c_type, c_xtype = dtype_to_c_type(dtype), dtype_to_c_type(xdtype)
    kernel = getattr(default_integral, f"tabulate_tensor_{dtype}")
    kernel(
        ffi.cast(f"{c_type} *", b.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.NULL,
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )

    # Check that the result is the same as for sympy
    assert np.allclose(b, [float(i) for i in sym])


def lagrange_tetrahedron_symbolic(
    order, corners=((1, 0, 0), (2, 0, 0), (0, 1, 0), (0, 0, 1)), fun=lambda i: i
):
    from sympy import S

    poly_basis = [
        x**i * y**j * z**k
        for i in range(order + 1)
        for j in range(order + 1 - i)
        for k in range(order + 1 - i - j)
    ]
    # vertices
    eval_points = [S(c) for c in corners]
    # edges
    for e in basix.topology(basix.CellType.tetrahedron)[1]:
        p0 = corners[e[0]]
        p1 = corners[e[1]]
        if order > 3:
            raise NotImplementedError
        elif order == 3:
            eval_points += [
                tuple(S(a) + (b - a) * i for a, b in zip(p0, p1))
                for i in [(1 - 1 / sympy.sqrt(5)) / 2, (1 + 1 / sympy.sqrt(5)) / 2]
            ]
        else:
            eval_points += [
                tuple(S(a) + sympy.Rational((b - a) * i, order) for a, b in zip(p0, p1))
                for i in range(1, order)
            ]
    # face
    for f in basix.topology(basix.CellType.tetrahedron)[2]:
        p0 = corners[f[0]]
        p1 = corners[f[1]]
        p2 = corners[f[2]]
        eval_points += [
            tuple(
                S(a) + sympy.Rational((b - a) * i, order) + sympy.Rational((c - a) * j, order)
                for a, b, c in zip(p0, p1, p2)
            )
            for i in range(1, order)
            for j in range(1, order - i)
        ]
    # interior
    for v in [(0, 1, 2, 3)]:
        p0 = corners[v[0]]
        p1 = corners[v[1]]
        p2 = corners[v[2]]
        p3 = corners[v[3]]
        eval_points += [
            tuple(
                S(a)
                + sympy.Rational((b - a) * i, order)
                + sympy.Rational((c - a) * j, order)
                + sympy.Rational((d - a) * k, order)
                for a, b, c, d in zip(p0, p1, p2, p3)
            )
            for i in range(1, order)
            for j in range(1, order - i)
            for k in range(1, order - i - j)
        ]

    dual_mat = [
        [f.subs(x, p[0]).subs(y, p[1]).subs(z, p[2]) for p in eval_points] for f in poly_basis
    ]
    dual_mat = sympy.Matrix(dual_mat)
    mat = dual_mat.inv()
    functions = [sum(i * j for i, j in zip(mat.row(k), poly_basis)) for k in range(mat.rows)]
    results = []
    for f in functions:
        integrand = fun(f)
        results.append(
            integrand.integrate((x, 1 - y - z, 2 - 2 * y - 2 * z), (y, 0, 1 - z), (z, 0, 1))
        )
    return results


@pytest.mark.parametrize("dtype", ["float64"])
@pytest.mark.parametrize(
    "sym_fun,ufl_fun",
    [
        (lambda i: i, lambda i: i),
        (lambda i: i.diff(x), lambda i: ufl.grad(i)[0]),
        (lambda i: i.diff(y), lambda i: ufl.grad(i)[1]),
    ],
)
@pytest.mark.parametrize("order", [1, 2, 3])
def test_lagrange_tetrahedron(compile_args, order, dtype, sym_fun, ufl_fun):
    sym = lagrange_tetrahedron_symbolic(order, fun=sym_fun)
    element = basix.ufl.element("Lagrange", "tetrahedron", order)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)))
    space = ufl.FunctionSpace(domain, element)
    v = ufl.TestFunction(space)

    a = ufl_fun(v) * ufl.dx
    forms = [a]
    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )

    ffi = module.ffi
    form0 = compiled_forms[0]

    assert form0.form_integral_offsets[module.lib.cell + 1] == 1

    default_integral = form0.form_integrals[0]

    b = np.zeros((order + 3) * (order + 2) * (order + 1) // 6, dtype=dtype)
    w = np.array([], dtype=dtype)

    xdtype = dtype_to_scalar_dtype(dtype)
    coords = np.array([1.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0], dtype=xdtype)

    c_type, c_xtype = dtype_to_c_type(dtype), dtype_to_c_type(xdtype)
    kernel = getattr(default_integral, f"tabulate_tensor_{dtype}")
    kernel(
        ffi.cast(f"{c_type} *", b.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.NULL,
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )

    # Check that the result is the same as for sympy
    assert np.allclose(b, [float(i) for i in sym])


def test_prism(compile_args):
    element = basix.ufl.element("Lagrange", "prism", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "prism", 1, shape=(3,)))
    space = ufl.FunctionSpace(domain, element)
    v = ufl.TestFunction(space)
    L = v * ufl.dx
    forms = [L]
    compiled_forms, module, _ = ffcx.codegeneration.jit.compile_forms(
        forms, options={"scalar_type": "float64"}, cffi_extra_compile_args=compile_args
    )

    ffi = module.ffi
    form0 = compiled_forms[0]
    assert form0.form_integral_offsets[module.lib.cell + 1] == 1

    default_integral = form0.form_integrals[0]
    b = np.zeros(6, dtype=np.float64)
    coords = np.array(
        [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0],
        dtype=np.float64,
    )
    kernel = getattr(default_integral, "tabulate_tensor_float64")
    kernel(
        ffi.cast("double *", b.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.cast("double *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )

    assert np.isclose(sum(b), 0.5)


@pytest.mark.xfail(
    sys.platform.startswith("win32"), raises=NotImplementedError, reason="missing _Complex"
)
def test_complex_operations(compile_args):
    dtype = "complex128"
    cell = "triangle"
    c_element = basix.ufl.element("Lagrange", cell, 1, shape=(2,))
    mesh = ufl.Mesh(c_element)
    element = basix.ufl.element("DG", cell, 0, shape=(2,))
    V = ufl.FunctionSpace(mesh, element)
    u = ufl.Coefficient(V)
    J1 = ufl.real(u)[0] * ufl.imag(u)[1] * ufl.conj(u)[0] * ufl.dx
    J2 = ufl.real(u[0]) * ufl.imag(u[1]) * ufl.conj(u[0]) * ufl.dx
    forms = [J1, J2]

    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )

    form0 = compiled_forms[0].form_integrals[0]
    form1 = compiled_forms[1].form_integrals[0]

    ffi = module.ffi
    w1 = np.array([3 + 5j, 8 - 7j], dtype=dtype)
    c = np.array([], dtype=dtype)

    xdtype = dtype_to_scalar_dtype(dtype)
    coords = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=xdtype)
    J_1 = np.zeros((1), dtype=dtype)

    c_type, c_xtype = dtype_to_c_type(dtype), dtype_to_c_type(xdtype)
    kernel0 = ffi.cast(
        f"ufcx_tabulate_tensor_{dtype} *", getattr(form0, f"tabulate_tensor_{dtype}")
    )
    kernel0(
        ffi.cast(f"{c_type} *", J_1.ctypes.data),
        ffi.cast(f"{c_type} *", w1.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )

    expected_result = np.array(
        [0.5 * np.real(w1[0]) * np.imag(w1[1]) * (np.real(w1[0]) - 1j * np.imag(w1[0]))],
        dtype=dtype,
    )
    assert np.allclose(J_1, expected_result)

    J_2 = np.zeros((1), dtype=dtype)

    kernel1 = ffi.cast(
        f"ufcx_tabulate_tensor_{dtype} *", getattr(form1, f"tabulate_tensor_{dtype}")
    )
    kernel1(
        ffi.cast(f"{c_type} *", J_2.ctypes.data),
        ffi.cast(f"{c_type} *", w1.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )

    assert np.allclose(J_2, expected_result)

    assert np.allclose(J_1, J_2)


def test_invalid_function_name(compile_args):
    # Monkey patch to force invalid name
    old_str = ufl.Coefficient.__str__
    ufl.Coefficient.__str__ = lambda self: "invalid function name"

    V = basix.ufl.element("Lagrange", "triangle", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    space = ufl.FunctionSpace(domain, V)
    u = ufl.Coefficient(space)
    a = ufl.inner(u, u) * ufl.dx
    forms = [a]
    try:
        _compiled_forms, _module, _code = ffcx.codegeneration.jit.compile_forms(
            forms, cffi_extra_compile_args=compile_args
        )
    except ValueError:
        pass
    except Exception:
        raise RuntimeError("Compilation should fail with ValueError.")

    # Revert monkey patch for other tests
    ufl.Coefficient.__str__ = old_str


def _mass_matrix(compile_args, metadata):
    """Assemble a P2 mass matrix on a reference triangle with given metadata."""
    c_el = basix.ufl.element("Lagrange", "triangle", 1, shape=(2,))
    mesh = ufl.Mesh(c_el)
    space = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "triangle", 2))
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    a = ufl.inner(u, v) * ufl.Measure("dx", metadata=metadata)

    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        [a], cffi_extra_compile_args=compile_args
    )
    form = compiled_forms[0]
    offsets = form.form_integral_offsets
    integral = form.form_integrals[offsets[module.lib.cell]]

    ffi = module.ffi
    A = np.zeros((6, 6), dtype=np.float64)
    coords = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0], dtype=np.float64)
    integral.tabulate_tensor_float64(
        ffi.cast("double *", A.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.cast("double *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )
    return A


def test_max_quadrature_degree(compile_args):
    """Test that 'max_quadrature_degree' bounds the estimated degree.

    A P2 mass matrix has estimated degree 4. Capping below that changes
    the rule (and so the assembled matrix); capping above it does not.
    """
    A_estimated = _mass_matrix(compile_args, {})
    A_capped = _mass_matrix(compile_args, {"max_quadrature_degree": 1})
    A_not_binding = _mass_matrix(compile_args, {"max_quadrature_degree": 10})

    # A bound above the estimated degree leaves the rule unchanged
    assert np.allclose(A_not_binding, A_estimated)

    # A bound below it does not: degree 1 cannot integrate a P2 mass
    # matrix exactly
    assert not np.allclose(A_capped, A_estimated)


def test_max_quadrature_degree_invalid(compile_args):
    """Test rejection of contradictory or invalid quadrature degree bounds."""
    with pytest.raises(ValueError, match="Cannot set both"):
        _mass_matrix(compile_args, {"quadrature_degree": 2, "max_quadrature_degree": 4})

    with pytest.raises(ValueError, match="must be non-negative"):
        _mass_matrix(compile_args, {"max_quadrature_degree": -1})


def test_interval_vertex_quadrature(compile_args):
    c_el = basix.ufl.element("Lagrange", "interval", 1, shape=(1,))
    mesh = ufl.Mesh(c_el)

    x = ufl.SpatialCoordinate(mesh)
    dx = ufl.Measure("dx", metadata={"quadrature_rule": "vertex"})
    b = x[0] * dx

    forms = [b]
    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, cffi_extra_compile_args=compile_args
    )

    ffi = module.ffi
    form0 = compiled_forms[0]
    assert form0.form_integral_offsets[module.lib.cell + 1] == 1

    default_integral = form0.form_integrals[0]
    J = np.zeros(1, dtype=np.float64)
    a = np.pi
    b = np.exp(1)
    coords = np.array([a, 0.0, 0.0, b, 0.0, 0.0], dtype=np.float64)

    kernel = getattr(default_integral, "tabulate_tensor_float64")
    kernel(
        ffi.cast("double *", J.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.cast("double *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )
    assert np.isclose(J[0], (0.5 * a + 0.5 * b) * np.abs(b - a))


@pytest.mark.filterwarnings("ignore:Explicitly selected vertex")
@pytest.mark.parametrize(
    "cellname,gdim,vertices",
    [
        ("triangle", 2, [(0.0, 0.0), (2.0, 0.0), (0.0, 3.0)]),
        ("tetrahedron", 3, [(0.0, 0.0, 0.0), (2.0, 0.0, 0.0), (0.0, 3.0, 0.0), (0.0, 0.0, 4.0)]),
    ],
)
def test_cell_vertex_quadrature(compile_args, cellname, gdim, vertices):
    """Test vertex quadrature on simplex cell integrals.

    The vertex (trapezoidal) rule places one point at each vertex of the
    cell with equal weight, so for any integrand it returns
    ``|K| / num_vertices * sum_v f(v)``. That is exact when the integrand
    is affine on the cell, and inexact otherwise.
    """
    c_el = basix.ufl.element("Lagrange", cellname, 1, shape=(gdim,))
    mesh = ufl.Mesh(c_el)
    x = ufl.SpatialCoordinate(mesh)
    dx_vertex = ufl.Measure("dx", metadata={"quadrature_rule": "vertex"})

    # Affine and quadratic integrands with the vertex rule, and the
    # quadratic one again with the default rule for comparison
    forms = [x[0] * dx_vertex, x[0] ** 2 * dx_vertex, x[0] ** 2 * ufl.dx]
    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, cffi_extra_compile_args=compile_args
    )

    v = np.array(vertices, dtype=np.float64)
    # Coordinate dofs are always padded to three components per vertex
    coords = np.zeros((len(vertices), 3), dtype=np.float64)
    coords[:, :gdim] = v
    volume = abs(np.linalg.det(v[1:] - v[0])) / math.factorial(gdim)

    ffi = module.ffi
    results = []
    for form in compiled_forms:
        offsets = form.form_integral_offsets
        cell = module.lib.cell
        assert offsets[cell + 1] - offsets[cell] == 1
        integral = form.form_integrals[offsets[cell]]
        J = np.zeros(1, dtype=np.float64)
        integral.tabulate_tensor_float64(
            ffi.cast("double *", J.ctypes.data),
            ffi.NULL,
            ffi.NULL,
            ffi.cast("double *", coords.ctypes.data),
            ffi.NULL,
            ffi.NULL,
            ffi.NULL,
        )
        results.append(J[0])

    # The rule is the equal-weight sum over the cell vertices
    weight = volume / len(vertices)
    assert np.isclose(results[0], weight * np.sum(v[:, 0]))
    assert np.isclose(results[1], weight * np.sum(v[:, 0] ** 2))

    # It integrates the affine integrand exactly
    assert np.isclose(results[0], volume * np.mean(v[:, 0]))

    # The quadratic integrand is not integrated exactly, so the vertex
    # rule must differ from the (exact) default rule. This catches a
    # silent fall back to the default rule.
    assert not np.isclose(results[1], results[2])


@pytest.mark.filterwarnings("ignore:Explicitly selected vertex")
def test_facet_vertex_quadrature(compile_args):
    """Test facet vertex quadrature"""
    c_el = basix.ufl.element("Lagrange", "quadrilateral", 1, shape=(2,))
    mesh = ufl.Mesh(c_el)

    x = ufl.SpatialCoordinate(mesh)
    ds = ufl.Measure("ds", metadata={"quadrature_rule": "vertex"})
    expr = x[0] + ufl.cos(x[1])
    b1 = expr * ds
    ds_c = ufl.Measure(
        "ds",
        metadata={
            "quadrature_rule": "custom",
            "quadrature_points": np.array([[0.0], [1.0]]),
            "quadrature_weights": np.array([1.0 / 2.0, 1.0 / 2.0]),
        },
    )
    b2 = expr * ds_c
    forms = [b1, b2]
    compiled_forms, module, _ = ffcx.codegeneration.jit.compile_forms(
        forms, cffi_extra_compile_args=compile_args
    )

    ffi = module.ffi
    assert len(compiled_forms) == 2
    solutions = []
    for form in compiled_forms:
        offsets = form.form_integral_offsets
        exf = module.lib.exterior_facet
        assert offsets[exf + 1] - offsets[exf] == 1

        default_integral = form.form_integrals[offsets[exf]]
        J = np.zeros(1, dtype=np.float64)
        a = np.pi
        b = np.exp(1)
        coords = np.array(
            [a, 0.1, 0.0, a + b, 0.0, 0.0, a, a, 0.0, a + 2 * b, a, 0.0], dtype=np.float64
        )
        # First facet is between vertex 0 and 1 in coords
        facets = np.array([0], dtype=np.intc)

        kernel = getattr(default_integral, "tabulate_tensor_float64")
        kernel(
            ffi.cast("double *", J.ctypes.data),
            ffi.NULL,
            ffi.NULL,
            ffi.cast("double *", coords.ctypes.data),
            ffi.cast("int *", facets.ctypes.data),
            ffi.NULL,
            ffi.NULL,
        )
        solutions.append(J[0])
        # Test against exact result
        assert np.isclose(
            J[0], (0.5 * (a + np.cos(0.1)) + 0.5 * (a + b + np.cos(0))) * np.sqrt(b**2 + 0.1**2)
        )

    # Compare custom quadrature with vertex quadrature
    assert np.isclose(solutions[0], solutions[1])


def test_manifold_derivatives(compile_args):
    """Test higher order derivatives on manifolds"""
    c_el = basix.ufl.element("Lagrange", "interval", 1, shape=(2,))
    mesh = ufl.Mesh(c_el)

    x = ufl.SpatialCoordinate(mesh)
    dx = ufl.Measure("dx", domain=mesh)
    order = 4
    el = basix.ufl.element("Lagrange", "interval", order)
    V = ufl.FunctionSpace(mesh, el)

    u = ufl.Coefficient(V)
    d = 5.3
    f_ex = d * order * (order - 1) * x[1] ** (order - 2)
    expr = u.dx(1).dx(1) - f_ex
    J = expr * expr * dx

    compiled_forms, module, _ = ffcx.codegeneration.jit.compile_forms(
        [J], cffi_extra_compile_args=compile_args
    )

    default_integral = compiled_forms[0].form_integrals[0]
    scale = 2.5
    coords = np.array([0.0, 0.0, 0.0, 0.0, scale, 0.0], dtype=np.float64)
    dof_coords = scale * el._element.points.reshape(-1)

    w = np.array([d * d_c**order for d_c in dof_coords], dtype=np.float64)
    c = np.array([], dtype=np.float64)
    perm = np.array([0], dtype=np.uint8)

    ffi = module.ffi
    J = np.zeros(1, dtype=np.float64)
    kernel = getattr(default_integral, "tabulate_tensor_float64")
    kernel(
        ffi.cast("double *", J.ctypes.data),
        ffi.cast("double  *", w.ctypes.data),
        ffi.cast("double  *", c.ctypes.data),
        ffi.cast("double  *", coords.ctypes.data),
        ffi.NULL,
        ffi.cast("uint8_t *", perm.ctypes.data),
        ffi.NULL,
    )

    assert np.isclose(J[0], 0.0)


def test_integral_grouping(compile_args):
    """We group integrals with common integrands to avoid duplicated
    integration kernels. This means that `inner(u, v)*dx((1,2,3))  +
    inner(grad(u), grad(v))*dx(2) + inner(u,v)*dx` is grouped as
    1. `inner(u,v)*dx(("everywhere", 1, 3))`
    2. `(inner(grad(u), grad(v)) + inner(u, v))*dx(2)`
    Each of the forms has one generated `tabulate_tensor_*` function,
    which is referred to multiple times in `integrals_` and
    `integral_ids_`

    """
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    V = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "triangle", 1))
    u = ufl.TrialFunction(V)
    v = ufl.TestFunction(V)
    a = (
        ufl.inner(u, v) * ufl.dx((1, 2, 3))
        + ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx(2)
        + ufl.inner(u, v) * ufl.dx
    )
    compiled_forms, module, _ = ffcx.codegeneration.jit.compile_forms(
        [a], cffi_extra_compile_args=compile_args
    )
    # NOTE: This assumes that the first integral type is cell integrals, see UFCx.h
    cell = module.lib.cell
    num_integrals = (
        compiled_forms[0].form_integral_offsets[cell + 1]
        - compiled_forms[0].form_integral_offsets[cell]
    )
    assert num_integrals == 4
    unique_integrals = set(
        [
            compiled_forms[0].form_integrals[compiled_forms[0].form_integral_offsets[cell] + i]
            for i in range(num_integrals)
        ]
    )
    assert len(unique_integrals) == 2


def test_derivative_domains(compile_args):
    """Test a form with derivatives on two different domains will generate valid code."""

    V_ele = basix.ufl.element("Lagrange", "triangle", 2)
    W_ele = basix.ufl.element("Lagrange", "interval", 1)

    gdim = 2
    V_domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(gdim,)))
    W_domain = ufl.Mesh(basix.ufl.element("Lagrange", "interval", 1, shape=(gdim,)))

    V = ufl.FunctionSpace(V_domain, V_ele)
    W = ufl.FunctionSpace(W_domain, W_ele)

    u = ufl.TrialFunction(V)
    q = ufl.TestFunction(W)

    ds = ufl.Measure("ds", domain=V_domain)

    forms = [ufl.inner(u.dx(0), q.dx(0)) * ds]
    _compiled_forms, _module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, options={"scalar_type": np.float64}, cffi_extra_compile_args=compile_args
    )


@pytest.mark.parametrize("dtype", ["float64"])
@pytest.mark.parametrize("permutation", [[0], [1]])
def test_mixed_dim_form(compile_args, dtype, permutation):
    """Test that the local element tensor corresponding to a mixed-dimensional form is correct.
    The form involves an integral over a facet of the cell. The trial function and a coefficient f
    are of codim 0. The test function and a coefficient g are of codim 1. We compare against another
    form where the test function and g are codim 0 but have the same trace on the facet.
    """

    facet_index = basix.topology(basix.CellType.triangle)[1].index([1, 2])

    def tabulate_tensor(ele_type, V_cell_type, W_cell_type, coeffs):
        "Helper function to create a form and compute the local element tensor"
        V_ele = basix.ufl.element(ele_type, V_cell_type, 2)
        W_ele = basix.ufl.element(ele_type, W_cell_type, 1)

        gdim = 2
        V_domain = ufl.Mesh(basix.ufl.element("Lagrange", V_cell_type, 1, shape=(gdim,)))
        W_domain = ufl.Mesh(basix.ufl.element("Lagrange", W_cell_type, 1, shape=(gdim,)))

        V = ufl.FunctionSpace(V_domain, V_ele)
        W = ufl.FunctionSpace(W_domain, W_ele)

        u = ufl.TrialFunction(V)
        q = ufl.TestFunction(W)

        f = ufl.Coefficient(V)
        g = ufl.Coefficient(W)

        ds = ufl.Measure("ds", domain=V_domain)

        n = ufl.FacetNormal(V_domain)
        forms = [ufl.inner(f * g * ufl.grad(u), n * q) * ds]
        compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
            forms, options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
        )
        form0 = compiled_forms[0]
        default_integral = form0.form_integrals[0]
        kernel = getattr(default_integral, f"tabulate_tensor_{dtype}")

        A = np.zeros((W_ele.dim, V_ele.dim), dtype=dtype)
        w = np.array(coeffs, dtype=dtype)
        c = np.array([], dtype=dtype)
        facet = np.array([facet_index], dtype=np.intc)
        perm = np.array(permutation, dtype=np.uint8)

        xdtype = dtype_to_scalar_dtype(dtype)
        coords = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=xdtype)

        c_type = dtype_to_c_type(dtype)
        c_xtype = dtype_to_c_type(xdtype)

        ffi = module.ffi
        kernel(
            ffi.cast(f"{c_type}  *", A.ctypes.data),
            ffi.cast(f"{c_type}  *", w.ctypes.data),
            ffi.cast(f"{c_type}  *", c.ctypes.data),
            ffi.cast(f"{c_xtype} *", coords.ctypes.data),
            ffi.cast("int *", facet.ctypes.data),
            ffi.cast("uint8_t *", perm.ctypes.data),
            ffi.NULL,
        )

        return A

    # Define the element type
    ele_type = "Lagrange"
    # Define the cell type for each space
    V_cell_type = "triangle"
    Vbar_cell_type = "interval"

    # Coefficient data
    # f is a quadratic on each edge that is 0 at the vertices and 1 at the midpoint
    f_data = [0, 0, 0, 1, 1, 1]
    # g is a linear function along the edge that is 0 at one vertex and 1 at the other
    g_data = [0, 1]
    # Collect coefficient data
    coeffs = f_data + g_data

    # Tabulate the tensor for the mixed-dimensional form
    A = tabulate_tensor(ele_type, V_cell_type, Vbar_cell_type, coeffs)

    # Compare to a reference result. Here, we compare against the same kernel but with
    # the interval element replaced with a triangle.
    # We create some data for g on the triangle whose trace coincides with g on the interval
    g_data = [0, 0, 1]
    coeffs_ref = f_data + g_data
    A_ref = tabulate_tensor(ele_type, V_cell_type, V_cell_type, coeffs_ref)
    # Remove the entries for the extra test DOF on the triangle element
    A_ref = A_ref[1:][:]

    # The orientation of the interval is assumed to be fixed (since it is given uniquely
    # by its global orientation in the mesh). Let us focus on the local facet between vertices
    # 1 and 2. It can have two possible orientations depending on the cell topology:
    #
    # 2   1          1   1
    # | \  \         | \  \
    # |  \  \   or   |  \  \
    # 0---1  0       0---2  0
    #
    # In the second case, the local facet is flipped relative to the interval. If we look at
    # the degrees of freedom second-order Lagrange on the triangle and first-order Lagrange
    # on the interval, we have
    #
    # 2    1           1    1
    # | \   \          | \   \
    # B  C   \         A  C   \
    # |    \  \    or  |    \  \
    # 0--A--1  0       0--B--2  0
    #
    # Since the trial function is defined on the triangle, the second case (where the
    # permutation is 1) is thus the same as swapping cols 1 and 2 and cols A and B of the
    # first case result.
    # NOTE: Although we choose to fix the orientation of the interval, the same result
    # can be obtained by fixing the triangle and considering flipping the interval.
    if permutation[0] == 1:
        A_ref[:, [1, 2]] = A_ref[:, [2, 1]]
        p2_edge_dofs = basix.ufl.element(ele_type, V_cell_type, 2).entity_dofs[1]
        edge_dofs = [p2_edge_dofs[e][0] for e in range(3) if e != facet_index]
        A_ref[:, edge_dofs] = A_ref[:, edge_dofs[::-1]]

    assert np.allclose(A, A_ref)


@pytest.mark.parametrize("dtype", ["float64"])
def test_ds_prism(compile_args, dtype):
    element = basix.ufl.element("Lagrange", "prism", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "prism", 1, shape=(3,)))
    space = ufl.FunctionSpace(domain, element)
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)

    a = ufl.inner(u, v) * ufl.ds
    forms = [a]
    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )

    for f, compiled_f in zip(forms, compiled_forms):
        assert compiled_f.rank == len(f.arguments())

    ffi = module.ffi
    form0 = compiled_forms[0]

    offsets = form0.form_integral_offsets
    cell = module.lib.cell
    exterior_facet = module.lib.exterior_facet
    interior_facet = module.lib.interior_facet
    assert offsets[cell + 1] - offsets[cell] == 0
    assert offsets[exterior_facet + 1] - offsets[exterior_facet] == 2
    assert offsets[interior_facet + 1] - offsets[interior_facet] == 0

    integral_id0 = form0.form_integral_ids[offsets[exterior_facet]]
    integral_id1 = form0.form_integral_ids[offsets[exterior_facet] + 1]
    assert integral_id0 == integral_id1 == -1

    integral0 = form0.form_integrals[offsets[exterior_facet]]
    integral1 = form0.form_integrals[offsets[exterior_facet] + 1]

    if basix.CellType(integral0.domain) == basix.CellType.triangle:
        assert basix.CellType(integral1.domain) == basix.CellType.quadrilateral
        integral_tri = integral0
        integral_quad = integral1
    else:
        assert basix.CellType(integral0.domain) == basix.CellType.quadrilateral
        assert basix.CellType(integral1.domain) == basix.CellType.triangle
        integral_tri = integral1
        integral_quad = integral0

    w = np.array([], dtype=dtype)
    c = np.array([], dtype=dtype)
    entity_perm = np.array([0], dtype=np.uint8)

    # Test integral over triangle (facet 0)
    A = np.zeros((6, 6), dtype=dtype)
    entity_index = np.array([0], dtype=np.intc)

    xdtype = dtype_to_scalar_dtype(dtype)
    coords = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
        ],
        dtype=xdtype,
    )

    c_type, c_xtype = dtype_to_c_type(dtype), dtype_to_c_type(xdtype)

    kernel = getattr(integral_tri, f"tabulate_tensor_{dtype}")

    kernel(
        ffi.cast(f"{c_type} *", A.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.cast("int *", entity_index.ctypes.data),
        ffi.cast("uint8_t *", entity_perm.ctypes.data),
        ffi.NULL,
    )

    assert np.allclose(
        A,
        np.array(
            [
                [1 / 12, 1 / 24, 1 / 24, 0, 0, 0],
                [1 / 24, 1 / 12, 1 / 24, 0, 0, 0],
                [1 / 24, 1 / 24, 1 / 12, 0, 0, 0],
                [0, 0, 0, 0, 0, 0],
                [0, 0, 0, 0, 0, 0],
                [0, 0, 0, 0, 0, 0],
            ]
        ),
    )

    # Test integral over quadrilateral (facet 1)
    A = np.zeros((6, 6), dtype=dtype)
    entity_index = np.array([1], dtype=np.intc)

    xdtype = dtype_to_scalar_dtype(dtype)
    coords = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
        ],
        dtype=xdtype,
    )

    c_type, c_xtype = dtype_to_c_type(dtype), dtype_to_c_type(xdtype)

    kernel = getattr(integral_quad, f"tabulate_tensor_{dtype}")

    kernel(
        ffi.cast(f"{c_type} *", A.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.cast("int *", entity_index.ctypes.data),
        ffi.cast("uint8_t *", entity_perm.ctypes.data),
        ffi.NULL,
    )

    assert np.allclose(
        A,
        np.array(
            [
                [1 / 9, 1 / 18, 0, 1 / 18, 1 / 36, 0],
                [1 / 18, 1 / 9, 0, 1 / 36, 1 / 18, 0],
                [0, 0, 0, 0, 0, 0],
                [1 / 18, 1 / 36, 0, 1 / 9, 1 / 18, 0],
                [1 / 36, 1 / 18, 0, 1 / 18, 1 / 9, 0],
                [0, 0, 0, 0, 0, 0],
            ]
        ),
    )


@pytest.mark.parametrize("geometry", [("interval", 1), ("triangle", 2), ("tetrahedron", 3)])
@pytest.mark.parametrize("rank", [0, 1, 2])
@pytest.mark.parametrize(
    "dtype",
    [
        np.float32,
        np.float64,
        pytest.param(
            np.complex64,
            marks=pytest.mark.skipif(
                os.name == "nt", reason="win32 platform does not support C99 _Complex numbers"
            ),
        ),
        pytest.param(
            np.complex128,
            marks=pytest.mark.skipif(
                os.name == "nt", reason="win32 platform does not support C99 _Complex numbers"
            ),
        ),
    ],
)
@pytest.mark.parametrize("element_type", ["Lagrange", "Discontinuous Lagrange"])
def test_vertex_integral(compile_args, geometry, rank, dtype, element_type):
    cell, gdim = geometry
    rdtype = np.real(dtype(0)).dtype
    domain = ufl.Mesh(basix.ufl.element("Lagrange", cell, 1, shape=(gdim,), dtype=rdtype))
    element = basix.ufl.element(element_type, cell, 1)
    dP = ufl.Measure("dP")
    x = ufl.SpatialCoordinate(domain)
    V = ufl.FunctionSpace(domain, element)
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    # With a Lagrange space for test and trial functions, all these forms should evaluate as the
    # x-coordinate times an indicator for alignment between the argument(s) and the vertices.
    if rank == 0:
        F = x[0] * dP
    elif rank == 1:
        F = x[0] * ufl.conj(v) * dP
    else:
        F = x[0] * u * ufl.conj(v) * dP

    if element.discontinuous:
        if rank == 0:
            # No elements involved in assembly.
            return

        with pytest.raises(TypeError):
            ffcx.codegeneration.jit.compile_forms(
                [F], options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
            )
        return

    (form0,), module, _ = ffcx.codegeneration.jit.compile_forms(
        [F], options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )
    assert form0.rank == rank

    ffi = module.ffi
    kernel = getattr(
        form0.form_integrals[0],
        f"tabulate_tensor_{dtype().dtype.name}",
    )

    vertex_count = domain.ufl_coordinate_element().basix_element.points.shape[0]

    for a, b in np.array([(0, 1), (1, 0), (2, 0), (5, -2)], dtype=rdtype):
        # General geometry for simplices of gdim 1,2 and 3.
        # gdim 1: creates the interval (a, b)
        # gdim 2: creates the triangle with vertices (a, 0), (b, 0), (0,0)
        # gdim 3: creates the tetrahedron with vertices (a, 0, 0), (b, 0, 0), (0, 0, 0), (0, 0, 1)
        coords = np.array([a, 0.0, 0.0, b, 0.0, 0.0, 0, 0, 0, 0, 0, 1], dtype=rdtype)

        for vertex in range(vertex_count):
            J = np.zeros(vertex_count**2, dtype=dtype)
            e = np.array([vertex], dtype=np.int32)
            kernel(
                ffi.cast(f"{dtype_to_c_type(dtype)} *", J.ctypes.data),
                ffi.NULL,
                ffi.NULL,
                ffi.cast(f"{dtype_to_c_type(rdtype)} *", coords.ctypes.data),
                ffi.cast("int *", e.ctypes.data),
                ffi.NULL,
                ffi.NULL,
            )
            idx = (rank > 0) * vertex + (rank > 1) * vertex * vertex_count
            assert np.isclose(coords[vertex * 3], J[idx], atol=1e2 * np.finfo(dtype).eps)
            # Check all other entries are not touched
            assert np.allclose(np.delete(J, [idx]), 0)


@pytest.mark.parametrize(
    "dtype",
    [
        "float64",
        pytest.param(
            "complex128",
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
    ],
)
def test_vertex_mesh(compile_args, dtype):
    """Test that a mesh with only vertices can be created and used."""

    xdtype = dtype_to_scalar_dtype(dtype)

    cell = basix.CellType.point
    c_el = basix.ufl.element("Lagrange", cell, 0, shape=(2,), discontinuous=True, dtype=xdtype)
    msh = ufl.Mesh(c_el)

    el = basix.ufl.element("Lagrange", cell, 0, discontinuous=True, dtype=xdtype)
    V = ufl.FunctionSpace(msh, el)
    u = ufl.Coefficient(V)
    dx = ufl.Measure("dx", domain=msh)
    Jh = u * dx

    forms = [Jh]
    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )

    ffi = module.ffi
    form0 = compiled_forms[0]
    assert form0.form_integral_offsets[module.lib.cell + 1] == 1
    default_integral = form0.form_integrals[0]
    J = np.zeros(1, dtype=dtype)
    coords = np.array([2.0, 3.0, 0.0], dtype=xdtype)
    coeffs = np.array([-5.2], dtype=dtype)
    w = np.array(coeffs, dtype=dtype)
    c = np.array([], dtype=dtype)

    c_type = dtype_to_c_type(dtype)
    c_xtype = dtype_to_c_type(xdtype)
    kernel = getattr(default_integral, f"tabulate_tensor_{dtype}")
    kernel(
        ffi.cast(f"{c_type}  *", J.ctypes.data),
        ffi.cast(f"{c_type}  *", w.ctypes.data),
        ffi.cast(f"{c_type}  *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )

    assert np.isclose(J[0], coeffs[0])


@pytest.mark.parametrize("dtype", ["float64"])
@pytest.mark.parametrize("permutation", [[0], [1]])
@pytest.mark.parametrize("local_entity_index", [0, 1, 2, 3, 4, 5])
def test_mixed_dim_form_codim2(compile_args, dtype, permutation, local_entity_index):
    """Test that the local element tensor corresponding to a mixed-dimensional
    form of codim 2 is correct. The form involves an integral over an edge of
    the cell. The trial function and a coefficient `f` are of codim 0.
    The test function is of codim 2.
    """

    def tabulate_tensor(ele_type, V_cell_type, W_cell_type, coeffs, l_i):
        V_ele = basix.ufl.element(ele_type, V_cell_type, 2)
        W_ele = basix.ufl.element(ele_type, W_cell_type, 1)

        gdim = 3
        V_domain = ufl.Mesh(basix.ufl.element("Lagrange", V_cell_type, 1, shape=(gdim,)))
        W_domain = ufl.Mesh(basix.ufl.element("Lagrange", W_cell_type, 1, shape=(gdim,)))

        V = ufl.FunctionSpace(V_domain, V_ele)
        W = ufl.FunctionSpace(W_domain, W_ele)

        u = ufl.TrialFunction(V)
        q = ufl.TestFunction(W)

        f = ufl.Coefficient(V)

        dr = ufl.Measure("dr", domain=V_domain)
        forms = [u.dx(0) * f * q * dr]

        compiled_forms, module, _ = ffcx.codegeneration.jit.compile_forms(
            forms, options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
        )
        form0 = compiled_forms[0]
        default_integral = form0.form_integrals[0]
        kernel = getattr(default_integral, f"tabulate_tensor_{dtype}")

        A = np.zeros((W_ele.dim, V_ele.dim), dtype=dtype)
        w = np.array(coeffs, dtype=dtype)
        c = np.array([], dtype=dtype)
        edge = np.array([l_i], dtype=np.intc)
        perm = np.array(permutation, dtype=np.uint8)

        xdtype = dtype_to_scalar_dtype(dtype)
        coords = np.array(
            [[0.0, 0.0, 0.0], [2.5, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 1.3]], dtype=xdtype
        )

        c_type = dtype_to_c_type(dtype)
        c_xtype = dtype_to_c_type(xdtype)

        ffi = module.ffi
        kernel(
            ffi.cast(f"{c_type}  *", A.ctypes.data),
            ffi.cast(f"{c_type}  *", w.ctypes.data),
            ffi.cast(f"{c_type}  *", c.ctypes.data),
            ffi.cast(f"{c_xtype} *", coords.ctypes.data),
            ffi.cast("int *", edge.ctypes.data),
            ffi.cast("uint8_t *", perm.ctypes.data),
            ffi.NULL,
        )

        return A

    # Define the element type
    ele_type = "Lagrange"
    # Define the cell type for each space
    V_cell_type = "tetrahedron"
    Vbar_cell_type = "interval"

    # Coefficient data
    f_data = [5.0, 6.0, 7.0, -1.0, 2.0, 3.0, 5.0, 5.0, 6.0, 2.0]
    coeff_data = f_data

    # Tabulate the tensor for the mixed-dimensional form
    A = tabulate_tensor(ele_type, V_cell_type, Vbar_cell_type, coeff_data, local_entity_index)

    # Compare to a reference result. Here, we compare against the same form but with
    # the interval element replaced with a triangle.
    A_ref = tabulate_tensor(ele_type, V_cell_type, V_cell_type, coeff_data, local_entity_index)

    # Map from local edge index to (local) DOF indices on that edge
    local_index_to_slice = basix.ufl.element(ele_type, V_cell_type, 1).entity_closure_dofs[1]

    A_ref = A_ref[local_index_to_slice[local_entity_index]]

    # See test_mixed_dim_form for an explanation of the permutation logic. Here, for simplicity,
    # we choose to fix the orientation of the tet and flip the interval.
    if permutation[0] == 1:
        A_ref[[0, 1], :] = A_ref[[1, 0], :]

    assert np.allclose(A, A_ref)


@pytest.mark.parametrize("dtype", ["float64"])
@pytest.mark.parametrize("local_entity_index", [0, 1, 2])
def test_mixed_dim_form_codim2_2D(compile_args, dtype, local_entity_index):
    """Test that mixed assembly between 2D and 0D gives a consistent result"""

    # Define the element type
    ele_type = "Lagrange"
    # Define the cell type for each space
    V_cell_type = "triangle"
    W_cell_type = "point"

    # Coefficient data
    coeffs = [3, 4, 7, 8, 5, 2]

    # Tabulate the tensor for the mixed-dimensional form
    V_ele = basix.ufl.element(ele_type, V_cell_type, 2)
    W_ele = basix.ufl.element(ele_type, W_cell_type, 0, discontinuous=True)

    gdim = 2
    V_domain = ufl.Mesh(basix.ufl.element("Lagrange", V_cell_type, 1, shape=(gdim,)))
    W_domain = ufl.Mesh(
        basix.ufl.element("Lagrange", W_cell_type, 0, shape=(gdim,), discontinuous=True)
    )

    V = ufl.FunctionSpace(V_domain, V_ele)
    W = ufl.FunctionSpace(W_domain, W_ele)

    u = ufl.TrialFunction(V)
    q = ufl.TestFunction(W)

    f = ufl.Coefficient(V)

    dr = ufl.Measure("dr", domain=V_domain)
    x = ufl.SpatialCoordinate(V_domain)
    forms = [u.dx(0) * f * q * x[1] * dr]

    compiled_forms, module, _ = ffcx.codegeneration.jit.compile_forms(
        forms, options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )
    form0 = compiled_forms[0]
    default_integral = form0.form_integrals[0]
    kernel = getattr(default_integral, f"tabulate_tensor_{dtype}")

    A = np.zeros((W_ele.dim, V_ele.dim), dtype=dtype)
    w = np.array(coeffs, dtype=dtype)
    c = np.array([], dtype=dtype)
    edge = np.array([local_entity_index], dtype=np.intc)
    perm = np.zeros(1, dtype=np.uint8)

    xdtype = dtype_to_scalar_dtype(dtype)
    coords = np.array([[-0.1, 0.2, 0.0], [2.5, 0.0, 0.0], [0.0, 2.0, 0.0]], dtype=xdtype)

    c_type = dtype_to_c_type(dtype)
    c_xtype = dtype_to_c_type(xdtype)

    ffi = module.ffi
    kernel(
        ffi.cast(f"{c_type}  *", A.ctypes.data),
        ffi.cast(f"{c_type}  *", w.ctypes.data),
        ffi.cast(f"{c_type}  *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.cast("int *", edge.ctypes.data),
        ffi.cast("uint8_t *", perm.ctypes.data),
        ffi.NULL,
    )

    # Tabulate reference solution, equivalent of assembling a vector with the same spaces from V
    # and vertex quadrature
    vertices = basix.topology(basix.cell.CellType.triangle)[0]
    vertex_coords = basix.geometry(basix.cell.CellType.triangle)
    qp = np.array(vertex_coords[vertices[local_entity_index]])
    qw = np.ones(qp.shape[0], dtype=xdtype)
    assert len(qw) == 1
    dx = ufl.Measure(
        "dx",
        domain=V_domain,
        metadata={"quadrature_rule": "custom", "quadrature_points": qp, "quadrature_weights": qw},
    )
    forms = [u.dx(0) * f * x[1] / abs(ufl.JacobianDeterminant(V_domain)) * dx]
    compiled_forms, module, _ = ffcx.codegeneration.jit.compile_forms(
        forms, options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )
    form0 = compiled_forms[0]
    default_integral = form0.form_integrals[0]
    kernel = getattr(default_integral, f"tabulate_tensor_{dtype}")

    b = np.zeros(V_ele.dim, dtype=dtype)
    ffi = module.ffi
    kernel(
        ffi.cast(f"{c_type}  *", b.ctypes.data),
        ffi.cast(f"{c_type}  *", w.ctypes.data),
        ffi.cast(f"{c_type}  *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.cast("int *", edge.ctypes.data),
        ffi.cast("uint8_t *", perm.ctypes.data),
        ffi.NULL,
    )
    np.testing.assert_allclose(A[0, :], b)


@pytest.mark.parametrize("dtype", ["float64"])
@pytest.mark.parametrize("permutation", [[0], [1]])
def test_ridge_integral(compile_args, dtype, permutation):
    """Test that one can assemble a ridge integral on a single domain."""
    y_ext = 1.7
    z_ext = 1.3

    def tabulate_tensor(ele_type, V_cell_type, l_i):
        V_ele = basix.ufl.element(ele_type, V_cell_type, 1)

        gdim = 3
        domain = ufl.Mesh(basix.ufl.element("Lagrange", V_cell_type, 1, shape=(gdim,)))

        V = ufl.FunctionSpace(domain, V_ele)
        x = ufl.SpatialCoordinate(domain)
        u = ufl.TestFunction(V)

        dr = ufl.Measure("dr", domain=domain)
        forms = [u * x[2] * dr]

        compiled_forms, module, _ = ffcx.codegeneration.jit.compile_forms(
            forms, options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
        )
        form0 = compiled_forms[0]
        default_integral = form0.form_integrals[0]
        kernel = getattr(default_integral, f"tabulate_tensor_{dtype}")

        A = np.zeros((V_ele.dim,), dtype=dtype)
        w = np.array([], dtype=dtype)
        c = np.array([], dtype=dtype)
        edge = np.array([l_i], dtype=np.intc)
        perm = np.array(permutation, dtype=np.uint8)

        xdtype = dtype_to_scalar_dtype(dtype)
        coords = np.array(
            [[0.0, 0.0, 0.0], [2.5, 0.0, 0.0], [0.0, y_ext, 0.0], [0.0, 0.0, z_ext]], dtype=xdtype
        )

        c_type = dtype_to_c_type(dtype)
        c_xtype = dtype_to_c_type(xdtype)

        ffi = module.ffi
        kernel(
            ffi.cast(f"{c_type}  *", A.ctypes.data),
            ffi.cast(f"{c_type}  *", w.ctypes.data),
            ffi.cast(f"{c_type}  *", c.ctypes.data),
            ffi.cast(f"{c_xtype} *", coords.ctypes.data),
            ffi.cast("int *", edge.ctypes.data),
            ffi.cast("uint8_t *", perm.ctypes.data),
            ffi.NULL,
        )

        return A

    # Define the element type
    ele_type = "Lagrange"
    # Define the cell type for each space
    V_cell_type = "tetrahedron"

    # Tabulate the tensor for the mixed-dimensional form
    ridge_index = basix.topology(basix.CellType.tetrahedron)[1].index([2, 3])
    b = tabulate_tensor(ele_type, V_cell_type, ridge_index)

    # Ref first ridge integral length
    rl = np.sqrt(y_ext**2 + z_ext**2) / y_ext

    # Compute z as a function of y along the ridge
    y = sympy.Symbol("y")
    z = z_ext - z_ext / y_ext * y
    # Define the test functions along the ridge
    phi_2 = y / y_ext
    phi_3 = 1 - y / y_ext

    # Use sympy for numerical integration
    b_2 = sympy.integrate(phi_2 * z * rl, (y, 0, y_ext))
    b_3 = sympy.integrate(phi_3 * z * rl, (y, 0, y_ext))
    b_ref = np.array([0, 0, b_2, b_3], dtype=b.dtype)
    np.testing.assert_allclose(b_ref, b, atol=1e-10)


@pytest.mark.parametrize(
    "dtype",
    [
        "float64",
        pytest.param(
            "complex128",
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
    ],
)
def test_diagonal_form(dtype, compile_args):
    element = basix.ufl.element("Lagrange", "tetrahedron", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)))
    space = ufl.FunctionSpace(domain, element)
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    a = (
        ufl.inner(u.dx(0), v.dx(2)) * ufl.dx
        - ufl.inner(u, v) * ufl.dx
        + ufl.inner(u.dx(0), v) * ufl.dx
    )
    forms = [a]
    compiled_diag_forms, diag_module, _ = ffcx.codegeneration.jit.compile_forms(
        forms,
        options={"scalar_type": dtype, "part": "diagonal"},
        cffi_extra_compile_args=compile_args,
    )

    for _, compiled_f in zip(forms, compiled_diag_forms):
        assert compiled_f.rank == 1
    diag_form0 = compiled_diag_forms[0].form_integrals[0]

    A_diag = np.zeros((4,), dtype=dtype)
    A = np.zeros((4, 4), dtype=dtype)
    w = np.array([], dtype=dtype)
    c = np.array([], dtype=dtype)

    ffi = diag_module.ffi
    xdtype = dtype_to_scalar_dtype(dtype)
    coords = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0], dtype=xdtype)

    c_type, c_xtype = dtype_to_c_type(dtype), dtype_to_c_type(xdtype)
    diag_kernel = getattr(diag_form0, f"tabulate_tensor_{dtype}")
    diag_kernel(
        ffi.cast(f"{c_type} *", A_diag.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )

    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )
    ffi = module.ffi

    form0 = compiled_forms[0].form_integrals[0]
    kernel = getattr(form0, f"tabulate_tensor_{dtype}")
    kernel(
        ffi.cast(f"{c_type} *", A.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )
    np.testing.assert_allclose(A_diag, np.diag(A))


@pytest.mark.parametrize(
    "dtype",
    [
        "float64",
        pytest.param(
            "complex128",
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
    ],
)
def test_diagonal_mixed_form(dtype, compile_args):
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)))

    element_u = basix.ufl.element("Lagrange", "tetrahedron", 3, shape=(3,))
    element_p = basix.ufl.element("Lagrange", "tetrahedron", 2)
    element = basix.ufl.mixed_element([element_u, element_p])
    space = ufl.FunctionSpace(domain, element)
    u, p = ufl.TrialFunctions(space)
    v, q = ufl.TestFunctions(space)
    a = (
        ufl.inner(ufl.grad(u), ufl.grad(v))
        - ufl.inner(p, ufl.div(v))
        + ufl.inner(ufl.div(u), q)
        + ufl.inner(p.dx(0), q.dx(1))
    ) * ufl.dx
    forms = [a]
    compiled_diag_forms, diag_module, _ = ffcx.codegeneration.jit.compile_forms(
        forms,
        options={"scalar_type": dtype, "part": "diagonal"},
        cffi_extra_compile_args=compile_args,
    )

    for _, compiled_f in zip(forms, compiled_diag_forms):
        assert compiled_f.rank == 1
    diag_form0 = compiled_diag_forms[0].form_integrals[0]

    A_diag = np.zeros((element.dim,), dtype=dtype)
    A = np.zeros((element.dim, element.dim), dtype=dtype)
    w = np.array([], dtype=dtype)
    c = np.array([], dtype=dtype)

    ffi = diag_module.ffi
    xdtype = dtype_to_scalar_dtype(dtype)
    coords = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0], dtype=xdtype)

    c_type, c_xtype = dtype_to_c_type(dtype), dtype_to_c_type(xdtype)
    diag_kernel = getattr(diag_form0, f"tabulate_tensor_{dtype}")
    diag_kernel(
        ffi.cast(f"{c_type} *", A_diag.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )

    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )
    ffi = module.ffi

    form0 = compiled_forms[0].form_integrals[0]
    kernel = getattr(form0, f"tabulate_tensor_{dtype}")
    kernel(
        ffi.cast(f"{c_type} *", A.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )
    np.testing.assert_allclose(A_diag, np.diag(A))


@pytest.mark.parametrize("shape", [(2,), (3,), (2, 2), (3, 3), (), (1,), (1, 1)])
@pytest.mark.parametrize(
    "dtype",
    [
        "float64",
        pytest.param(
            "complex128",
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
    ],
)
def test_diagonal_mixed_block(dtype, compile_args, shape):
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)))

    element_u = basix.ufl.element("Lagrange", "tetrahedron", 2, shape=shape)
    element_v = basix.ufl.element("Lagrange", "tetrahedron", 2, shape=shape)
    element = basix.ufl.mixed_element([element_u, element_v])
    space = ufl.FunctionSpace(domain, element)

    u, p = ufl.TrialFunctions(space)
    v, q = ufl.TestFunctions(space)
    a = (ufl.inner(ufl.grad(u), ufl.grad(v)) - ufl.inner(p, v) + ufl.inner(u, q)) * ufl.dx
    forms = [a]
    compiled_diag_forms, diag_module, _ = ffcx.codegeneration.jit.compile_forms(
        forms,
        options={"scalar_type": dtype, "part": "diagonal"},
        cffi_extra_compile_args=compile_args,
    )

    for _, compiled_f in zip(forms, compiled_diag_forms):
        assert compiled_f.rank == 1
    diag_form0 = compiled_diag_forms[0].form_integrals[0]

    A_diag = np.zeros((element.dim,), dtype=dtype)
    A = np.zeros((element.dim, element.dim), dtype=dtype)
    w = np.array([], dtype=dtype)
    c = np.array([], dtype=dtype)

    ffi = diag_module.ffi
    xdtype = dtype_to_scalar_dtype(dtype)
    coords = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0], dtype=xdtype)

    c_type, c_xtype = dtype_to_c_type(dtype), dtype_to_c_type(xdtype)
    diag_kernel = getattr(diag_form0, f"tabulate_tensor_{dtype}")
    diag_kernel(
        ffi.cast(f"{c_type} *", A_diag.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )

    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )
    ffi = module.ffi

    form0 = compiled_forms[0].form_integrals[0]
    kernel = getattr(form0, f"tabulate_tensor_{dtype}")
    kernel(
        ffi.cast(f"{c_type} *", A.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )
    np.testing.assert_allclose(A_diag, np.diag(A))


@pytest.mark.parametrize(
    "dtype",
    [
        "float64",
        pytest.param(
            "complex128",
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
    ],
)
def test_multiple_integrands_same_quadrature(compile_args, dtype):
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "quadrilateral", 1, shape=(2,)))

    element = basix.ufl.element("Lagrange", "quadrilateral", 1)
    space = ufl.FunctionSpace(domain, element)

    u = ufl.TrialFunction(space)
    v = ufl.TestFunction(space)

    q_4 = basix.quadrature.make_quadrature(basix.CellType.quadrilateral, 4)
    q_5 = basix.quadrature.make_quadrature(basix.CellType.quadrilateral, 5)
    np.testing.assert_allclose(q_4[0], q_5[0])
    np.testing.assert_allclose(q_4[1], q_5[1])
    dx_4 = ufl.Measure("dx", domain=domain, metadata={"quadrature_degree": 4})
    a4 = ufl.inner(ufl.grad(u), ufl.grad(v)) * dx_4

    dx_5 = ufl.Measure("dx", domain=domain, metadata={"quadrature_degree": 5})
    a5 = ufl.inner(u, v) * dx_5

    ref4 = (ufl.inner(ufl.grad(u), ufl.grad(v)) + ufl.inner(u, v)) * dx_4

    forms = [a4 + a5, ref4]
    compiled_forms, diag_module, _ = ffcx.codegeneration.jit.compile_forms(
        forms,
        options={"scalar_type": dtype},
        cffi_extra_compile_args=compile_args,
    )

    A_mixed = np.zeros((element.dim, element.dim), dtype=dtype)
    w = np.array([], dtype=dtype)
    c = np.array([], dtype=dtype)

    ffi = diag_module.ffi
    xdtype = dtype_to_scalar_dtype(dtype)
    coords = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
        ],
        dtype=xdtype,
    )
    c_type, c_xtype = dtype_to_c_type(dtype), dtype_to_c_type(xdtype)
    kernel = getattr(compiled_forms[0].form_integrals[0], f"tabulate_tensor_{dtype}")
    kernel(
        ffi.cast(f"{c_type} *", A_mixed.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )

    A_ref = np.zeros_like(A_mixed)
    ref_kernel = getattr(compiled_forms[1].form_integrals[0], f"tabulate_tensor_{dtype}")
    ref_kernel(
        ffi.cast(f"{c_type} *", A_ref.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )
    np.testing.assert_allclose(A_mixed, A_ref)


@pytest.mark.parametrize(
    "dtype, operator",
    [
        ("float64", ufl.real),
        ("float32", ufl.real),
        pytest.param(
            "complex128",
            ufl.real,
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
        pytest.param(
            "complex128",
            ufl.imag,
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
        pytest.param(
            "complex64",
            ufl.real,
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
        pytest.param(
            "complex64",
            ufl.imag,
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
    ],
)
def test_ufl_complex_extraction(
    compile_args: list[str],
    dtype: npt.DTypeLike,
    operator: typing.Callable[[typing.Any], typing.Any],
) -> None:
    xdtype = dtype_to_scalar_dtype(dtype)
    c_el = basix.ufl.element("Lagrange", "interval", 1, shape=(1,), dtype=xdtype)
    mesh = ufl.Mesh(c_el)
    el = basix.ufl.element("DG", "interval", 0, shape=())
    V = ufl.FunctionSpace(mesh, el)
    u = ufl.Coefficient(V)

    dx = ufl.Measure("dx")
    b = ufl.conditional(ufl.gt(operator(u), 0), u, -u) * dx
    val = 5 + 6j if "complex" in dtype else 5
    w = np.array([val], dtype=dtype)
    forms = [b]
    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, cffi_extra_compile_args=compile_args, options={"scalar_type": dtype}
    )

    ffi = module.ffi
    form0 = compiled_forms[0]

    assert form0.form_integral_offsets[module.lib.cell + 1] == 1

    default_integral = form0.form_integrals[0]
    J = np.zeros(1, dtype=dtype)
    coords = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0], dtype=xdtype)

    c_type, c_xtype = dtype_to_c_type(dtype), dtype_to_c_type(xdtype)

    kernel = getattr(default_integral, f"tabulate_tensor_{dtype}")
    kernel(
        ffi.cast(f"{c_type} *", J.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.NULL,
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )
    assert np.isclose(J[0], val)


@pytest.mark.parametrize(
    "dtype",
    [
        "float64",
        pytest.param(
            "complex128",
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
    ],
)
def test_mixed_constants(compile_args, dtype):
    """Check that you can use constants from different meshes in a single form."""
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "quadrilateral", 1, shape=(3,)))
    domain2 = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(3,)))
    domain3 = ufl.Mesh(basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)))

    c = ufl.Constant(domain)
    c2 = ufl.Constant(domain2)
    c3 = ufl.Constant(domain3)
    J = c * c2 * c3 * ufl.dx(domain=domain)
    forms = [J]
    compiled_forms, module, _ = ffcx.codegeneration.jit.compile_forms(
        forms,
        options={"scalar_type": dtype},
        cffi_extra_compile_args=compile_args,
    )

    ffi = module.ffi
    form = compiled_forms[0]
    default_integral = form.form_integrals[0]

    xdtype = dtype_to_scalar_dtype(dtype)

    J = np.zeros(1, dtype=dtype)
    coords = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 1.0, 2.0, 0.0], dtype=xdtype)

    c_type, c_xtype = dtype_to_c_type(dtype), dtype_to_c_type(xdtype)

    c = np.array([4.0, 3.0, 2.1], dtype=dtype)

    kernel = getattr(default_integral, f"tabulate_tensor_{dtype}")
    kernel(
        ffi.cast(f"{c_type} *", J.ctypes.data),
        ffi.NULL,
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )
    assert np.isclose(J[0], 2 * np.prod(c))


@pytest.mark.parametrize(
    "dtype",
    [
        "float64",
        pytest.param(
            "complex128",
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
    ],
)
@pytest.mark.parametrize("gdim", [1, 2, 3])
def test_point_mesh(compile_args, dtype, gdim):
    """Check spatial coordinates on a point mesh compiles."""
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "point", 0, shape=(gdim,), discontinuous=True))
    x = ufl.SpatialCoordinate(domain)

    def f(x):
        return sum((i + 1) * x[i] ** (i + 1) for i in range(gdim))

    J = f(x) * ufl.dx(domain=domain)
    forms = [J]
    compiled_forms, module, _ = ffcx.codegeneration.jit.compile_forms(
        forms,
        options={"scalar_type": dtype},
        cffi_extra_compile_args=compile_args,
    )

    ffi = module.ffi
    form = compiled_forms[0]
    default_integral = form.form_integrals[0]
    xdtype = dtype_to_scalar_dtype(dtype)

    J = np.zeros(1, dtype=dtype)

    # Coordinate dofs are always three-dimensional, independent of gdim
    coords = np.array([1.3, 2.4, 0.8], dtype=xdtype)

    c_type, c_xtype = dtype_to_c_type(dtype), dtype_to_c_type(xdtype)

    c = np.array([], dtype=dtype)

    kernel = getattr(default_integral, f"tabulate_tensor_{dtype}")
    kernel(
        ffi.cast(f"{c_type} *", J.ctypes.data),
        ffi.NULL,
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )
    assert np.isclose(J[0], f(coords))


@pytest.mark.parametrize(
    "mixed_dimensional,expected_variants",
    [(False, {1}), (True, {1, 2})],
    ids=["single_domain", "mixed_dimensional"],
)
def test_ridge_table_permutation_variants(compile_args, mixed_dimensional, expected_variants):
    """Regression: a single-domain ridge integral emitted a permuted table.

    Its element tables carried two quadrature permutation variants while the
    integral reported ``needs_facet_permutations = False``, so an assembler
    that trusts the flag could never select the second variant and the table
    was twice the size it needed to be. A mixed-dimensional ridge integral
    does need the second variant, because the parent cell may see the ridge
    oriented opposite to the submesh cell.
    """
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)))
    if mixed_dimensional:
        codomain = ufl.Mesh(basix.ufl.element("Lagrange", "interval", 1, shape=(3,)))
        space = ufl.FunctionSpace(codomain, basix.ufl.element("Lagrange", "interval", 1))
        integrand = ufl.Coefficient(space) * ufl.SpatialCoordinate(domain)[0]
    else:
        space = ufl.FunctionSpace(domain, basix.ufl.element("Lagrange", "tetrahedron", 1))
        integrand = ufl.Coefficient(space) * ufl.SpatialCoordinate(domain)[0]

    _, _, (_, implementation) = ffcx.codegeneration.jit.compile_forms(
        [integrand * ufl.Measure("ridge", domain=domain)],
        options={"scalar_type": "float64"},
        cffi_extra_compile_args=compile_args,
    )

    # Element tables are declared as [permutation][entities][points][dofs],
    # or with one permutation and a quadrature permutation table
    # [permutation][points] of point indices when the permuted points
    # reorder the canonical ones. Match the declaration only, so that
    # indexing into a table is not counted.
    variants = {int(n) for n in re.findall(r"(?:double FE|int QPT)\w*\[(\d+)\]", implementation)}
    assert variants, "no element tables were generated"
    assert variants == expected_variants


@pytest.mark.parametrize("measure", ["dx", "ds"])
def test_form_rejects_ridge_geometry_outside_ridge_integral(measure):
    """Ridge geometry is only allowed in a ridge integral.

    UFL checks facet geometry against the integral type, but not ridge
    geometry, so this is caught in FFCx. Previously a cell integral compiled
    to a read through a NULL entity index, and a facet integral indexed the
    ridge table by a facet index.
    """
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)))
    space = ufl.FunctionSpace(domain, basix.ufl.element("Lagrange", "tetrahedron", 1))
    integrand = ufl.geometry.CellRidgeJacobian(domain)[0, 0] * ufl.TestFunction(space)
    with pytest.raises(RuntimeError, match="CellRidgeJacobian is only defined on a ridge"):
        ffcx.codegeneration.jit.compile_forms([integrand * ufl.Measure(measure, domain=domain)])


@pytest.mark.parametrize("dtype", ["float64", "complex128"])
@pytest.mark.parametrize("cell", ["triangle", "tetrahedron"])
@pytest.mark.parametrize("symmetric", [False, True])
@pytest.mark.parametrize("varying", [False, True])
@pytest.mark.parametrize("degree", [2, 3])
def test_blocked_contraction(dtype, cell, symmetric, varying, degree, compile_args):
    """Check blocked contractions, reusing only symmetric component blocks.

    A point-varying factor accumulates local blocks over quadrature points,
    and a cellwise factor contracts preintegrated reference tensors. Large
    symmetric point-varying blocks are contracted on and above the diagonal.
    """
    if sys.platform.startswith("win32") and "complex" in dtype:
        pytest.skip("C99 complex kernels are unavailable on Windows")
    dim = 2 if cell == "triangle" else 3
    coordinate_element = basix.ufl.element("Lagrange", cell, 1, shape=(dim,))
    domain = ufl.Mesh(coordinate_element)
    element = basix.ufl.element("Lagrange", cell, degree, shape=(dim,))
    scalar = basix.ufl.element("Lagrange", cell, degree)
    space = ufl.FunctionSpace(domain, element)
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    coefficient_element = basix.ufl.element("DG", cell, 1 if varying else 0)
    f = ufl.Coefficient(ufl.FunctionSpace(domain, coefficient_element))
    rng = np.random.default_rng(23)
    C = rng.standard_normal((dim,) * 4)
    if symmetric:
        C += C.transpose(2, 3, 0, 1)
    i, j, k, m = ufl.indices(4)
    points, weights = basix.make_quadrature(getattr(basix.CellType, cell), 4)
    measure = ufl.dx(
        metadata={
            "quadrature_rule": "custom",
            "quadrature_points": points,
            "quadrature_weights": weights,
        }
    )
    tensor = ufl.as_tensor(C.tolist())
    form = (ufl.exp(f) * tensor[i, j, k, m] * u[k].dx(m) * ufl.conj(v[i].dx(j))) * measure
    compiled, module, (_, implementation) = ffcx.codegeneration.jit.compile_forms(
        [form], options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )
    # Symmetric blocks are recovered from transposed local blocks.
    blocks = dim * (dim + 1) // 2 if symmetric else dim * dim
    if varying:
        assert len(re.findall(r"\bA_local_\d+\[\d+\]\[\d+\] =", implementation)) == blocks
        split = symmetric and scalar.dim >= 16
        assert ("Complete symmetric blocks" in implementation) == split
    elif symmetric and dim == 3 and degree == 2:
        assert len(re.findall(r"\bA_block_\d+\[\d+\];", implementation)) == blocks
    else:
        assert "A_block_" not in implementation
        assert "A_rows_" in implementation

    values = np.linspace(-0.4, 0.5, coefficient_element.dim).astype(dtype)
    if dtype == "complex128":
        values *= 1 + 0.3j
    coords = np.array([[0, 0, 0], [1.1, 0.03, 0.02], [0.1, 0.92, 0.05], [0.04, 0.08, 1.2]])
    coords = np.ascontiguousarray(coords[: dim + 1])
    if dim == 2:
        coords[:, 2] = 0
    J = (coords[1:, :dim] - coords[0, :dim]).T
    derivatives = scalar.basix_element.tabulate(1, points)[1 : dim + 1, :, :, 0]
    gradients = np.einsum("dqn,dc->qnc", derivatives, np.linalg.inv(J))
    factor = weights * abs(np.linalg.det(J))
    factor = factor * np.exp(
        coefficient_element.basix_element.tabulate(0, points)[0, :, :, 0] @ values
    )
    expected = np.einsum("q,ijkm,qaj,qbm->aibk", factor, C, gradients, gradients)
    expected = expected.reshape(element.dim, element.dim)

    A = np.zeros((element.dim, element.dim), dtype=dtype)
    ctype = dtype_to_c_type(dtype)
    getattr(compiled[0].form_integrals[0], f"tabulate_tensor_{dtype}")(
        module.ffi.cast(f"{ctype} *", A.ctypes.data),
        module.ffi.cast(f"{ctype} *", values.ctypes.data),
        module.ffi.NULL,
        module.ffi.cast("double *", coords.ctypes.data),
        module.ffi.NULL,
        module.ffi.NULL,
        module.ffi.NULL,
    )
    np.testing.assert_allclose(A, expected, rtol=1e-11, atol=1e-12)


@pytest.mark.parametrize("degree", [1, 2, 3])
def test_elasticity_tangent_and_residual(degree, compile_args):
    """Check the nonlinear tangent against finite differences and its linear limit."""
    element = basix.ufl.element("Lagrange", "tetrahedron", degree, shape=(3,))
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)))
    space = ufl.FunctionSpace(domain, element)
    state = ufl.Coefficient(space)
    trial, test = ufl.TrialFunction(space), ufl.TestFunction(space)
    F = ufl.Identity(3) + ufl.grad(state)
    J = ufl.det(F)
    energy = (ufl.inner(F, F) - 3) / 2 - ufl.ln(J) + 0.625 * ufl.ln(J) ** 2
    measure = ufl.dx(metadata={"quadrature_degree": 2 * degree})
    residual = ufl.derivative(energy * measure, state, test)
    tangent = ufl.derivative(residual, state, trial)
    linear = (
        2 * ufl.inner(ufl.sym(ufl.grad(trial)), ufl.sym(ufl.grad(test)))
        + 1.25 * ufl.div(trial) * ufl.div(test)
    ) * measure
    compiled, module, _ = ffcx.codegeneration.jit.compile_forms(
        [residual, tangent, linear], cffi_extra_compile_args=compile_args
    )
    n = element.dim
    coords = np.array([[0, 0, 0], [1.1, 0.03, 0.02], [0.1, 0.92, 0.05], [0.04, 0.08, 1.2]])
    rng = np.random.default_rng(371)
    displacement = 0.003 * rng.standard_normal(n)
    direction = rng.standard_normal(n)

    def evaluate(index, values):
        A = np.zeros(n if index == 0 else (n, n))
        kernel = compiled[index].form_integrals[0].tabulate_tensor_float64
        kernel(
            module.ffi.cast("double *", A.ctypes.data),
            module.ffi.cast("double *", values.ctypes.data),
            module.ffi.NULL,
            module.ffi.cast("double *", coords.ctypes.data),
            module.ffi.NULL,
            module.ffi.NULL,
            module.ffi.NULL,
        )
        return A

    np.testing.assert_allclose(evaluate(0, np.zeros(n)), 0, atol=1e-13)
    np.testing.assert_allclose(evaluate(1, np.zeros(n)), evaluate(2, np.zeros(n)), atol=1e-12)
    h = 1e-6
    difference = (
        evaluate(0, displacement + h * direction) - evaluate(0, displacement - h * direction)
    ) / (2 * h)
    jacobian = evaluate(1, displacement)
    np.testing.assert_allclose(jacobian, jacobian.T, atol=1e-12)
    np.testing.assert_allclose(jacobian @ direction, difference, atol=1e-8, rtol=1e-7)


_REAL_AND_COMPLEX = [
    "float64",
    pytest.param(
        "complex128",
        marks=pytest.mark.xfail(
            sys.platform.startswith("win32"),
            raises=NotImplementedError,
            reason="missing _Complex",
        ),
    ),
]


@pytest.mark.parametrize("dtype", _REAL_AND_COMPLEX)
@pytest.mark.parametrize("mode", ["constant", "varying", "budget"])
def test_preintegrated_rectangular_tensor(dtype, mode, monkeypatch, compile_args):
    """Preserve rectangular spaces, signed custom weights and varying factors."""
    import ffcx.codegeneration.integral_generator as integral_generator

    if mode == "budget":
        monkeypatch.setattr(integral_generator, "_MAX_PREINTEGRATED_TABLE_BYTES", 0)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)))
    trial_element = basix.ufl.element("Lagrange", "tetrahedron", 2)
    test_element = basix.ufl.element("Lagrange", "tetrahedron", 3)
    coefficient_element = basix.ufl.element("DG", "tetrahedron", 1 if mode == "varying" else 0)
    trial = ufl.TrialFunction(ufl.FunctionSpace(domain, trial_element))
    test = ufl.TestFunction(ufl.FunctionSpace(domain, test_element))
    coefficient = ufl.Coefficient(ufl.FunctionSpace(domain, coefficient_element))
    points = np.array([[0.1, 0.1, 0.1], [0.2, 0.3, 0.1], [0.2, 0.1, 0.4]])
    weights = np.array([0.1, -0.05, 0.2])
    form = (
        coefficient
        * ufl.inner(trial, test)
        * ufl.dx(
            metadata={
                "quadrature_rule": "custom",
                "quadrature_points": points,
                "quadrature_weights": weights,
            }
        )
    )
    compiled, module, (_, implementation) = ffcx.codegeneration.jit.compile_forms(
        [form], options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )
    assert ("RI_" in implementation) == (mode == "constant")
    values = np.linspace(0.3, 1.2, coefficient_element.dim).astype(dtype)
    if dtype == "complex128":
        values *= 1 + 0.4j
    coords = np.array([[0, 0, 0], [1.1, 0.03, 0.02], [0.1, 0.92, 0.05], [0.04, 0.08, 1.2]])
    A = np.zeros((test_element.dim, trial_element.dim), dtype=dtype)
    kernel = getattr(compiled[0].form_integrals[0], f"tabulate_tensor_{dtype}")
    ctype = dtype_to_c_type(dtype)
    kernel(
        module.ffi.cast(f"{ctype} *", A.ctypes.data),
        module.ffi.cast(f"{ctype} *", values.ctypes.data),
        module.ffi.NULL,
        module.ffi.cast("double *", coords.ctypes.data),
        module.ffi.NULL,
        module.ffi.NULL,
        module.ffi.NULL,
    )
    trial_values = trial_element.basix_element.tabulate(0, points)[0, :, :, 0]
    test_values = test_element.basix_element.tabulate(0, points)[0, :, :, 0]
    coefficient_values = coefficient_element.basix_element.tabulate(0, points)[0, :, :, 0] @ values
    expected = np.einsum("q,qi,qj->ij", weights * coefficient_values, test_values, trial_values)
    expected *= abs(np.linalg.det((coords[1:] - coords[0]).T))
    np.testing.assert_allclose(A, expected, atol=1e-12)


@pytest.mark.parametrize("dtype", _REAL_AND_COMPLEX)
@pytest.mark.parametrize("cell", ["triangle", "tetrahedron"])
@pytest.mark.parametrize("mode", ["constant", "varying", "budget", "curved"])
@pytest.mark.parametrize("blocked", [False, True])
def test_preintegrated_linear_form(dtype, cell, mode, blocked, monkeypatch, compile_args):
    """Integrate values and gradients with signed weights and non-affine geometry."""
    import ffcx.codegeneration.integral_generator as integral_generator

    if mode == "budget":
        monkeypatch.setattr(integral_generator, "_MAX_PREINTEGRATED_TABLE_BYTES", 0)
    dim = 2 if cell == "triangle" else 3
    geometry_degree = 2 if mode == "curved" else 1
    coordinate_element = basix.ufl.element("Lagrange", cell, geometry_degree, shape=(dim,))
    domain = ufl.Mesh(coordinate_element)
    element = basix.ufl.element("Lagrange", cell, 3, shape=(dim,) if blocked else None)
    coefficient_element = basix.ufl.element("DG", cell, 1 if mode == "varying" else 0)
    v = ufl.TestFunction(ufl.FunctionSpace(domain, element))
    f = ufl.Coefficient(ufl.FunctionSpace(domain, coefficient_element))
    points = np.array([[0.1, 0.1, 0.1], [0.2, 0.3, 0.1], [0.2, 0.1, 0.4]])[:, :dim]
    weights = np.array([0.1, -0.05, 0.2])
    direction = np.arange(1, dim + 1, dtype=np.float64)
    measure = ufl.dx(
        metadata={
            "quadrature_rule": "custom",
            "quadrature_points": points,
            "quadrature_weights": weights,
        }
    )
    scalar_test = ufl.dot(ufl.as_vector(direction), v) if blocked else v
    form = (
        f
        * ufl.conj(scalar_test + ufl.dot(ufl.as_vector(direction), ufl.grad(scalar_test)))
        * measure
    )
    compiled, module, (_, implementation) = ffcx.codegeneration.jit.compile_forms(
        [form], options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )
    assert ("RI_" in implementation) == (mode == "constant")
    values = np.linspace(0.3, 1.2, coefficient_element.dim).astype(dtype)
    if dtype == "complex128":
        values *= 1 + 0.4j
    nodes = coordinate_element.basix_element.points
    coords = np.zeros((len(nodes), 3))
    coords[:, :dim] = nodes @ (np.eye(dim) + 0.1).T
    if mode == "curved":
        coords[:, :dim] += 0.07 * nodes**2
    geometry = coordinate_element.basix_element.tabulate(1, points)
    jacobians = np.einsum("dqj,jc->qcd", geometry[1 : dim + 1, :, :, 0], coords[:, :dim])
    basis = element.basix_element.tabulate(1, points)
    gradients = np.einsum("dqi,qdc->qic", basis[1 : dim + 1, :, :, 0], np.linalg.inv(jacobians))
    coefficient = coefficient_element.basix_element.tabulate(0, points)[0, :, :, 0] @ values
    expected = np.einsum(
        "q,qi->i",
        weights * coefficient * np.abs(np.linalg.det(jacobians)),
        basis[0, :, :, 0] + gradients @ direction,
    )
    if blocked:
        expected = (expected[:, None] * direction).ravel()
    A = np.zeros(element.dim, dtype=dtype)
    ctype = dtype_to_c_type(dtype)
    getattr(compiled[0].form_integrals[0], f"tabulate_tensor_{dtype}")(
        module.ffi.cast(f"{ctype} *", A.ctypes.data),
        module.ffi.cast(f"{ctype} *", values.ctypes.data),
        module.ffi.NULL,
        module.ffi.cast("double *", coords.ctypes.data),
        module.ffi.NULL,
        module.ffi.NULL,
        module.ffi.NULL,
    )
    np.testing.assert_allclose(A, expected, atol=1e-12)


@pytest.mark.parametrize("dtype", _REAL_AND_COMPLEX)
@pytest.mark.parametrize("family", ["Lagrange", "RT", "N1curl"])
def test_preintegrated_constant_blocks_in_varying_form(dtype, family, monkeypatch, compile_args):
    """Preintegrate constant blocks while retaining point-dependent contractions."""
    import ffcx.codegeneration.integral_generator as integral_generator

    domain = ufl.Mesh(basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)))
    element = basix.ufl.element(family, "tetrahedron", 1 if family == "N1curl" else 2)
    space = ufl.FunctionSpace(domain, element)
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    f = ufl.Coefficient(ufl.FunctionSpace(domain, basix.ufl.element("DG", "tetrahedron", 1)))
    operator = {"Lagrange": ufl.grad, "RT": ufl.div, "N1curl": ufl.curl}[family]
    form = (f * ufl.inner(u, v) + ufl.inner(operator(u), operator(v))) * ufl.dx
    optimized, module, (_, implementation) = ffcx.codegeneration.jit.compile_forms(
        [form], options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )
    assert "RI_" in implementation
    assert "for (int iq" in implementation
    monkeypatch.setattr(integral_generator, "_MAX_PREINTEGRATED_TABLE_BYTES", 0)
    # A fresh temporary cache directory compiles the fallback independently.
    reference, reference_module, (_, reference_code) = ffcx.codegeneration.jit.compile_forms(
        [form],
        options={"scalar_type": dtype},
        cffi_extra_compile_args=compile_args,
        cache_dir=None,
    )
    assert "RI_" not in reference_code
    coords = np.array([[0, 0, 0], [1.1, 0.03, 0.02], [0.1, 0.92, 0.05], [0.04, 0.08, 1.2]])
    values = np.array([0.7, 0.8, 1.1, 0.9], dtype=dtype)
    if dtype == "complex128":
        values *= 1 + 0.4j
    tensors = []
    ctype = dtype_to_c_type(dtype)
    for compiled, m in [(optimized, module), (reference, reference_module)]:
        A = np.zeros((element.dim, element.dim), dtype=dtype)
        getattr(compiled[0].form_integrals[0], f"tabulate_tensor_{dtype}")(
            m.ffi.cast(f"{ctype} *", A.ctypes.data),
            m.ffi.cast(f"{ctype} *", values.ctypes.data),
            m.ffi.NULL,
            m.ffi.cast("double *", coords.ctypes.data),
            m.ffi.NULL,
            m.ffi.NULL,
            m.ffi.NULL,
        )
        tensors.append(A)
    np.testing.assert_allclose(tensors[0], tensors[1], atol=1e-12)


@pytest.mark.parametrize("dtype", _REAL_AND_COMPLEX)
@pytest.mark.parametrize("cell", ["triangle", "tetrahedron", "quadrilateral", "hexahedron"])
@pytest.mark.parametrize("family", ["Lagrange", "RT", "N1curl"])
@pytest.mark.parametrize("coefficient_degree", [0, 1])
def test_nonaffine_cell_operators(dtype, cell, family, coefficient_degree, compile_args):
    """Check curved geometry and commuting Piola maps against direct quadrature."""
    dim = 2 if cell in ("triangle", "quadrilateral") else 3
    simplex = cell in ("triangle", "tetrahedron")
    coordinate_element = basix.ufl.element(
        "Lagrange",
        cell,
        2 if simplex else 1,
        shape=(dim,),
        lagrange_variant=basix.LagrangeVariant.equispaced,
    )
    mesh = ufl.Mesh(coordinate_element)
    element = basix.ufl.element(family, cell, 2 if simplex or family == "Lagrange" else 1)
    space = ufl.FunctionSpace(mesh, element)
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    coefficient_element = basix.ufl.element("DG", cell, coefficient_degree)
    f = ufl.Coefficient(ufl.FunctionSpace(mesh, coefficient_element))
    points, weights = basix.make_quadrature(getattr(basix.CellType, cell), 6)
    measure = ufl.dx(
        metadata={
            "quadrature_rule": "custom",
            "quadrature_points": points,
            "quadrature_weights": weights,
        }
    )
    operator = {"Lagrange": ufl.grad, "RT": ufl.div, "N1curl": ufl.curl}[family]
    form = (f * ufl.inner(u, v) + ufl.inner(operator(u), operator(v))) * measure
    compiled, module, _ = ffcx.codegeneration.jit.compile_forms(
        [form], options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )
    nodes = coordinate_element.basix_element.points
    coords = np.zeros((len(nodes), 3))
    coords[:, :dim] = nodes @ (np.eye(dim) + 0.08).T
    for j in range(dim):
        coords[:, j] += 0.07 * nodes[:, j] * nodes[:, (j + 1) % dim]
    derivatives = coordinate_element.basix_element.tabulate(1, points)[1 : dim + 1, :, :, 0]
    J = np.einsum("dqn,nc->qcd", derivatives, coords[:, :dim])
    det = np.linalg.det(J)
    assert np.all(det > 0)
    assert np.ptp(det) > 0.01
    basis = element.basix_element.tabulate(1, points)
    derivative = basis[1 : dim + 1]
    if family == "Lagrange":
        values = basis[0, :, :, 0]
        differentiated = np.einsum("dqi,qdc->qic", derivative[:, :, :, 0], np.linalg.inv(J))
    elif family == "RT":
        values = np.einsum("qcd,qnd->qnc", J, basis[0]) / det[:, None, None]
        differentiated = np.einsum("dqnd->qn", derivative) / det[:, None]
    else:
        values = np.einsum("qdc,qnd->qnc", np.linalg.inv(J), basis[0])
        if dim == 2:
            differentiated = (derivative[0, :, :, 1] - derivative[1, :, :, 0]) / det[:, None]
        else:
            curl = np.stack(
                [
                    derivative[1, :, :, 2] - derivative[2, :, :, 1],
                    derivative[2, :, :, 0] - derivative[0, :, :, 2],
                    derivative[0, :, :, 1] - derivative[1, :, :, 0],
                ],
                axis=-1,
            )
            differentiated = np.einsum("qcd,qnd->qnc", J, curl) / det[:, None, None]
    coefficient = np.linspace(0.8, 1.3, coefficient_element.dim).astype(dtype)
    if dtype == "complex128":
        coefficient *= 1 + 0.3j
    coefficient_values = (
        coefficient_element.basix_element.tabulate(0, points)[0, :, :, 0] @ coefficient
    )

    def integrate(table, factor=1):
        contraction = "q,qi,qj->ij" if table.ndim == 2 else "q,qic,qjc->ij"
        return np.einsum(contraction, weights * det * factor, table, table)

    initial = 0.15 * np.eye(element.dim, dtype=dtype)
    expected = initial + integrate(values, coefficient_values) + integrate(differentiated)
    A = initial.copy()
    ctype = dtype_to_c_type(dtype)
    getattr(compiled[0].form_integrals[0], f"tabulate_tensor_{dtype}")(
        module.ffi.cast(f"{ctype} *", A.ctypes.data),
        module.ffi.cast(f"{ctype} *", coefficient.ctypes.data),
        module.ffi.NULL,
        module.ffi.cast("double *", coords.ctypes.data),
        module.ffi.NULL,
        module.ffi.NULL,
        module.ffi.NULL,
    )
    np.testing.assert_allclose(A, expected, rtol=2e-11, atol=2e-11)


@pytest.mark.parametrize("dtype", ["float32", "float64", "complex64", "complex128"])
@pytest.mark.parametrize("cell", ["triangle", "tetrahedron"])
@pytest.mark.parametrize("blocked", [False, True])
@pytest.mark.parametrize("rectangular", [False, True])
def test_preintegrated_gradient_tensor(dtype, cell, blocked, rectangular, compile_args):
    """Check merged gradient contractions, rectangular spaces and component maps."""
    if sys.platform.startswith("win32") and "complex" in dtype:
        pytest.skip("C99 complex kernels are unavailable on Windows")
    dim = 2 if cell == "triangle" else 3
    domain = ufl.Mesh(basix.ufl.element("Lagrange", cell, 1, shape=(dim,)))
    trial_scalar = basix.ufl.element("Lagrange", cell, 2)
    test_scalar = basix.ufl.element("Lagrange", cell, 3 if rectangular else 2)
    trial_element = basix.ufl.blocked_element(trial_scalar, shape=(2,)) if blocked else trial_scalar
    test_element = basix.ufl.blocked_element(test_scalar, shape=(2,)) if blocked else test_scalar
    trial = ufl.TrialFunction(ufl.FunctionSpace(domain, trial_element))
    test = ufl.TestFunction(ufl.FunctionSpace(domain, test_element))
    coefficient = ufl.Constant(domain)
    integrand = ufl.inner(ufl.grad(trial), ufl.grad(test))
    if blocked:
        integrand += 0.25 * ufl.inner(ufl.grad(trial[0]), ufl.grad(test[1]))
    points = np.array([[0.1, 0.1, 0.1], [0.2, 0.3, 0.1], [0.2, 0.1, 0.4]])[:, :dim]
    weights = np.array([0.1, -0.05, 0.2])
    form = (
        coefficient
        * integrand
        * ufl.dx(
            metadata={
                "quadrature_rule": "custom",
                "quadrature_points": points,
                "quadrature_weights": weights,
            }
        )
    )
    compiled, module, _ = ffcx.codegeneration.jit.compile_forms(
        [form], options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )
    coords = np.array(
        [[0, 0, 0], [1.1, 0.03, 0.02], [0.1, 0.92, 0.05], [0.04, 0.08, 1.2]],
        dtype=dtype_to_scalar_dtype(dtype),
    )[: dim + 1].copy()
    value = np.array([1.2 + 0.3j if "complex" in dtype else 1.2], dtype=dtype)
    A = np.full((test_element.dim, trial_element.dim), 0.17, dtype=dtype)
    ctype = dtype_to_c_type(dtype)
    real_ctype = dtype_to_c_type(dtype_to_scalar_dtype(dtype))
    getattr(compiled[0].form_integrals[0], f"tabulate_tensor_{dtype}")(
        module.ffi.cast(f"{ctype} *", A.ctypes.data),
        module.ffi.NULL,
        module.ffi.cast(f"{ctype} *", value.ctypes.data),
        module.ffi.cast(f"{real_ctype} *", coords.ctypes.data),
        module.ffi.NULL,
        module.ffi.NULL,
        module.ffi.NULL,
    )
    J = (coords[1:, :dim] - coords[0, :dim]).T.astype(np.float64)
    inverse = np.linalg.inv(J)
    trial_derivatives = trial_scalar.basix_element.tabulate(1, points)[1 : dim + 1, :, :, 0]
    test_derivatives = test_scalar.basix_element.tabulate(1, points)[1 : dim + 1, :, :, 0]
    trial_gradients = np.einsum("dqi,dc->qic", trial_derivatives, inverse)
    test_gradients = np.einsum("dqi,dc->qic", test_derivatives, inverse)
    expected = np.einsum("q,qic,qjc->ij", weights, test_gradients, trial_gradients)
    expected *= abs(np.linalg.det(J))
    if blocked:
        expected = np.kron(expected, np.array([[1, 0], [0.25, 1]]))
    tolerance = 3e-5 if dtype in ("float32", "complex64") else 1e-11
    np.testing.assert_allclose(A, 0.17 + value[0] * expected, atol=tolerance, rtol=tolerance)


@pytest.mark.filterwarnings("ignore:Explicitly selected vertex")
def test_bessel_functions(compile_args):
    """Test integer-order Bessel functions in generated code.

    Uses the vertex rule so the kernel evaluates the integrand at the two
    endpoints, giving a closed form to check against. Also checks that the
    generated source maps jn/yn to the MSVC CRT names, which are spelled
    with a leading underscore there.
    """
    c_el = basix.ufl.element("Lagrange", "interval", 1, shape=(1,))
    mesh = ufl.Mesh(c_el)
    x = ufl.SpatialCoordinate(mesh)
    dx_vertex = ufl.Measure("dx", metadata={"quadrature_rule": "vertex"})
    forms = [(ufl.bessel_J(1, x[0]) + ufl.bessel_Y(1, x[0])) * dx_vertex]

    compiled_forms, module, code = ffcx.codegeneration.jit.compile_forms(
        forms, cffi_extra_compile_args=compile_args
    )

    # MSVC deprecates the POSIX spellings in favour of _jn/_yn
    assert "#if defined(_MSC_VER)" in code[1]
    assert "#define jn(n, x) _jn((n), (x))" in code[1]
    assert "#define yn(n, x) _yn((n), (x))" in code[1]

    form = compiled_forms[0]
    offsets = form.form_integral_offsets
    integral = form.form_integrals[offsets[module.lib.cell]]

    a, b = 1.0, 2.0
    ffi = module.ffi
    J = np.zeros(1, dtype=np.float64)
    coords = np.array([a, 0.0, 0.0, b, 0.0, 0.0], dtype=np.float64)
    integral.tabulate_tensor_float64(
        ffi.cast("double *", J.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.cast("double *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )

    def f(t):
        return float(sympy.besselj(1, t).evalf()) + float(sympy.bessely(1, t).evalf())

    # Vertex rule on [a, b]: (b - a) / 2 * (f(a) + f(b))
    assert np.isclose(J[0], 0.5 * (b - a) * (f(a) + f(b)))


def test_point_facet_constant_factor(compile_args):
    """A constant factor on a point facet folds to a literal weighted factor."""
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "interval", 1, shape=(1,)))
    form = ufl.FacetArea(domain) * ufl.ds(domain=domain)
    compiled, module, _ = ffcx.codegeneration.jit.compile_forms(
        [form], options={"scalar_type": "float64"}, cffi_extra_compile_args=compile_args
    )
    J = np.zeros(1)
    coords = np.array([0.2, 0.0, 0.0, 0.7, 0.0, 0.0])
    facet = np.array([1], dtype=np.intc)
    compiled[0].form_integrals[0].tabulate_tensor_float64(
        module.ffi.cast("double *", J.ctypes.data),
        module.ffi.NULL,
        module.ffi.NULL,
        module.ffi.cast("double *", coords.ctypes.data),
        module.ffi.cast("int *", facet.ctypes.data),
        module.ffi.NULL,
        module.ffi.NULL,
    )
    assert np.isclose(J[0], 1.0)


def test_interior_facet_blocks_equal_to_transposes(tmp_path, monkeypatch, compile_args):
    """Blocks equal to a block that is itself a transposed block reuse the original.

    In the jump of a vector argument, a block may equal another whose values
    are the transpose of a third; local accumulation must match the plain loops.
    """
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    space = ufl.FunctionSpace(domain, basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    form = ufl.inner(ufl.jump(u), ufl.jump(v)) * ufl.dS

    coords = np.array(
        [
            [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.1, 1.2, 0.0],
        ]
    )
    facets = np.array([0, 2], dtype=np.intc)
    perms = np.array([0, 1], dtype=np.uint8)

    def tabulate(cache):
        compiled, module, _ = ffcx.codegeneration.jit.compile_forms(
            [form],
            options={"scalar_type": "float64"},
            cache_dir=tmp_path / cache,
            cffi_extra_compile_args=compile_args,
        )
        A = np.zeros((12, 12))
        compiled[0].form_integrals[0].tabulate_tensor_float64(
            module.ffi.cast("double *", A.ctypes.data),
            module.ffi.NULL,
            module.ffi.NULL,
            module.ffi.cast("double *", coords.ctypes.data),
            module.ffi.cast("int *", facets.ctypes.data),
            module.ffi.cast("uint8_t *", perms.ctypes.data),
            module.ffi.NULL,
        )
        return A

    A = tabulate("local")
    import ffcx.codegeneration.integral_generator as integral_generator

    monkeypatch.setattr(
        integral_generator.IntegralGenerator,
        "_localize_tensor_updates",
        lambda self, sections: (sections, [], []),
    )
    reference = tabulate("plain")
    assert np.abs(reference).max() > 0
    np.testing.assert_allclose(A, reference, rtol=1e-13, atol=1e-14)


def create_custom_measure(measure_name, points, weights):
    """Create a measure with a custom quadrature rule.

    Args:
        measure_name: The name of the measure, e.g. ``"dx"`` or ``"ds"``.
        points: The points of the rule on the reference entity of the measure.
        weights: The weights of the rule.

    Returns:
        The measure.
    """
    metadata = {
        "quadrature_rule": "custom",
        "quadrature_points": np.array(points),
        "quadrature_weights": np.array(weights),
    }
    return ufl.Measure(measure_name, metadata=metadata)


def create_forms(rules, u, v, measure_name, dimension):
    """Create two linear forms of one integral type with different rules.

    FFCx orders the rules of a kernel by their integrands. The kernel
    computes the piecewise values of the first rule, and runs its loop,
    before it does so for the second rule.

    Args:
        rules: The kind of rules:

            - ``"one point first"``: a rule of degree one, which comes first,
              and a rule of degree two.
            - ``"several points first"``: a rule of degree two, which comes
              first, and a rule of degree one.
            - ``"two single points"``: the rule of degree one and a custom
              rule at another point.
            - ``"points on two lines"``: two custom rules with points on
              lines of constant y.
        u: The coefficient.
        v: The test function, with two components.
        measure_name: The name of the measures.
        dimension: The dimension of the entities the measures integrate over.

    Returns:
        The two forms.
    """
    domain = ufl.domain.extract_unique_domain(u)
    measure = ufl.Measure(measure_name, domain=domain)
    # In the second form, the coefficient is a factor of both blocks of the
    # element vector. The kernel multiplies that factor by the weight once.
    first, second = u * v[0], u * (v[0] + v[1])
    if rules == "one point first":
        return [first * measure(degree=2), (second + u * v[1].dx(0)) * measure(degree=1)]
    if rules == "several points first":
        return [first * measure(degree=2), second * measure(degree=1)]
    if rules == "two single points":
        point = [0.2, 0.3, 0.1][:dimension]
        custom = create_custom_measure(measure_name, [point], [0.5])
        return [first * measure(degree=1), second * custom(domain=domain)]
    other_coordinates = [0.2] * (dimension - 2)
    first_measure, second_measure = (
        create_custom_measure(
            measure_name,
            [[0.2, y, *other_coordinates], [0.6, y, *other_coordinates]],
            [0.25, 0.25],
        )(domain=domain)
        for y in (0.25, 0.6)
    )
    return [first * first_measure, second * second_measure]


def create_element_vectors(forms, backend, compile_args, tmp_path):
    """Create the element vector of each form on one or two cells.

    Args:
        forms: Linear forms in one coefficient, with one integral type each.
        backend: The language of the kernels, ``"C"`` or ``"numba"``.
        compile_args: Arguments for the C compiler.
        tmp_path: A directory for the module of the numba kernels.

    Returns:
        The element vector of each form, on the cells of
        ``cell_coordinates`` and with the coefficients ``(1, ..., 25)``.
    """
    if backend == "C":
        compiled_forms, module, _ = ffcx.codegeneration.jit.compile_forms(
            forms, cffi_extra_compile_args=compile_args
        )
        ffi = module.ffi
        kernels = [form.form_integrals[0].tabulate_tensor_float64 for form in compiled_forms]

        c_types = {np.float64: "double", np.intc: "int", np.uint8: "uint8_t"}

        def pointer(array):
            return ffi.cast(f"{c_types[array.dtype.type]} *", array.ctypes.data)

        null = ffi.NULL
    else:
        numba = pytest.importorskip("numba")
        from ffcx.codegeneration.numba.utils import ufcx_kernel_signature
        from ffcx.compiler import compile_ufl_objects

        options = ffcx.options.get_options({"language": "numba", "scalar_type": "float64"})
        names = {id(form): f"form{i}" for i, form in enumerate(forms)}
        (source,), (suffix,) = compile_ufl_objects(
            forms, options, object_names=names, namespace="rules"
        )
        path = tmp_path / f"rules{suffix}"
        path.write_text(source)
        spec = importlib.util.spec_from_file_location(path.stem, path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        signature = ufcx_kernel_signature(np.float64, np.float64)
        kernels = [
            numba.cfunc(signature, nopython=True)(
                getattr(module, f"form_rules_{names[id(form)]}").form_integrals[0].tabulate_tensor
            ).ctypes
            for form in forms
        ]

        def pointer(array):
            return array.ctypes.data_as(ctypes.POINTER(np.ctypeslib.as_ctypes_type(array.dtype)))

        null = None

    integral_type = forms[0].integrals()[0].integral_type()
    (argument,) = forms[0].arguments()
    domain = ufl.domain.extract_unique_domain(argument)
    num_cells = 2 if integral_type == "interior_facet" else 1
    num_dofs = num_cells * argument.ufl_element().dim
    coefficients = np.linspace(1.0, 5.0, num_dofs) ** 2

    # Coordinates of two neighbouring cells. Only interior facets use the
    # second cell. The quadrilaterals and hexahedra are not parallelepipeds,
    # so their Jacobians vary.
    cell_coordinates = {
        "triangle": [
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.2, 1.1, 0.0]],
        ],
        "quadrilateral": [
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.3, 1.2, 0.0]],
            [[1.0, 0.0, 0.0], [2.1, 0.2, 0.0], [1.3, 1.2, 0.0], [2.0, 1.5, 0.0]],
        ],
        "tetrahedron": [
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.1, 1.2, 1.3]],
        ],
        "hexahedron": [
            [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 1.0],
                [0.0, 1.0, 1.0],
                [1.2, 1.3, 1.1],
            ],
            [
                [1.0, 0.0, 0.0],
                [2.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [2.1, 1.2, 0.0],
                [1.0, 0.0, 1.0],
                [2.0, 0.0, 1.0],
                [1.2, 1.3, 1.1],
                [2.2, 1.1, 1.3],
            ],
        ],
    }
    coords = np.array(cell_coordinates[domain.ufl_cell().cellname][:num_cells])
    entities = np.array([0, 1], dtype=np.intc)
    permutations = np.zeros(2, dtype=np.uint8)

    vectors = []
    for kernel in kernels:
        A = np.zeros(num_dofs)
        kernel(
            pointer(A),
            pointer(coefficients),
            null,
            pointer(coords),
            pointer(entities),
            pointer(permutations),
            null,
        )
        vectors.append(A)
    return vectors


# The codimension of the entities each measure integrates over
MEASURE_CODIMENSIONS = {"dx": 0, "ds": 1, "dS": 1, "dr": 2}

# Each cell with each measure and each kind of rules. Only cells in 3D have
# ridges. Points on lines of constant y only give piecewise tables that
# differ between the rules in quadrilaterals and hexahedra.
RULE_CASES = [
    (cell, measure_name, rules)
    for cell in ["triangle", "quadrilateral", "tetrahedron", "hexahedron"]
    for measure_name in MEASURE_CODIMENSIONS
    for rules in [
        "one point first",
        "several points first",
        "two single points",
        "points on two lines",
    ]
    if MEASURE_CODIMENSIONS[measure_name] < ufl.Cell(cell).topological_dimension
    and (
        rules != "points on two lines"
        or (cell in ("quadrilateral", "hexahedron") and measure_name == "dx")
    )
]


@pytest.mark.parametrize("backend", ["C", "numba"])
@pytest.mark.parametrize(("cell", "measure_name", "rules"), RULE_CASES)
def test_rules_do_not_share_values_at_their_points(
    compile_args, backend, cell, measure_name, rules, tmp_path
):
    """Test that the kernel of a sum of forms with two rules equals the sum of their kernels.

    A piecewise table has equal values at the points of its rule, but can
    have other values at the points of another rule. Every table of a rule
    with a single point is piecewise. On points along a line of constant y,
    the derivative in x of a bilinear function is piecewise. The other rule
    must not reuse these values. In numba, which has no block scope, the
    values also need their own names, or the loop of the other rule
    overwrites them.
    """
    tdim = ufl.Cell(cell).topological_dimension
    domain = ufl.Mesh(basix.ufl.element("Lagrange", cell, 1, shape=(tdim,)))
    space = ufl.FunctionSpace(domain, basix.ufl.element("Lagrange", cell, 1))
    test_space = ufl.FunctionSpace(domain, basix.ufl.element("Lagrange", cell, 1, shape=(2,)))
    u, v = ufl.Coefficient(space), ufl.TestFunction(test_space)
    if measure_name == "dS":
        u, v = u("+"), v("+")
    dimension = tdim - MEASURE_CODIMENSIONS[measure_name]
    forms = create_forms(rules, u, v, measure_name, dimension)

    combined, *separate = create_element_vectors(
        [forms[0] + forms[1], *forms], backend, compile_args, tmp_path
    )
    np.testing.assert_allclose(combined, sum(separate), rtol=1e-13)
