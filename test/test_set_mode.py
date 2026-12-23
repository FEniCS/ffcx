# Copyright (C) 2019 Chris Richardson
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later

import sys

import basix.ufl
import numpy as np
import pytest
import ufl

import ffcx.codegeneration.jit
from ffcx.codegeneration.utils import dtype_to_c_type, dtype_to_scalar_dtype


@pytest.mark.parametrize(
    "dtype",
    [
        "float32",
        "float64",
        pytest.param(
            "complex64",
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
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
def test_set_facet_integral(dtype, compile_args):
    element = basix.ufl.element("Lagrange", "triangle", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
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

    integral_offsets = form0.form_integral_offsets
    ex = module.lib.exterior_facet
    assert integral_offsets[ex + 1] - integral_offsets[ex] == 1
    integral_id = form0.form_integral_ids[integral_offsets[ex]]
    assert integral_id == -1

    default_integral = form0.form_integrals[integral_offsets[ex]]

    A = np.full((3, 3), np.nan, dtype=dtype)
    w = np.array([], dtype=dtype)
    c = np.array([], dtype=dtype)
    facets = np.array([0], dtype=np.int32)
    perm = np.array([0], dtype=np.uint8)

    xdtype = dtype_to_scalar_dtype(dtype)
    coords = np.array(
        [0.0, 2.0, 0.0, np.sqrt(3.0), -1.0, 0.0, -np.sqrt(3.0), -1.0, 0.0], dtype=xdtype
    )

    kernel = getattr(default_integral, f"tabulate_tensor_{dtype}")

    c_type, c_xtype = dtype_to_c_type(dtype), dtype_to_c_type(xdtype)
    for i in range(3):
        facets[0] = i
        kernel(
            ffi.cast(f"{c_type} *", A.ctypes.data),
            ffi.cast(f"{c_type} *", w.ctypes.data),
            ffi.cast(f"{c_type} *", c.ctypes.data),
            ffi.cast(f"{c_xtype} *", coords.ctypes.data),
            ffi.cast("int *", facets.ctypes.data),
            ffi.cast("uint8_t *", perm.ctypes.data),
            ffi.NULL,
        )
        assert np.isclose(A.sum(), np.sqrt(12))


@pytest.mark.parametrize(
    "dtype",
    [
        "float32",
        "float64",
        pytest.param(
            "complex64",
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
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
def test_set_cell_integral(dtype, compile_args):
    element = basix.ufl.element("Lagrange", "triangle", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    space = ufl.FunctionSpace(domain, element)
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    a = ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx
    forms = [a]
    compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )

    for f, compiled_f in zip(forms, compiled_forms):
        assert compiled_f.rank == len(f.arguments())

    ffi = module.ffi
    form0 = compiled_forms[0]

    cell = module.lib.cell
    offsets = form0.form_integral_offsets
    num_integrals = offsets[cell + 1] - offsets[cell]
    assert num_integrals == 1
    integral_id = form0.form_integral_ids[offsets[cell]]
    assert integral_id == -1

    default_integral = form0.form_integrals[offsets[cell]]

    A = np.full((3, 3), np.nan, dtype=dtype)
    w = np.array([], dtype=dtype)
    c = np.array([], dtype=dtype)

    xdtype = dtype_to_scalar_dtype(dtype)
    coords = np.array(
        [0.0, 2.0, 0.0, np.sqrt(3.0), -1.0, 0.0, -np.sqrt(3.0), -1.0, 0.0], dtype=xdtype
    )

    kernel = getattr(default_integral, f"tabulate_tensor_{dtype}")

    c_type, c_xtype = dtype_to_c_type(dtype), dtype_to_c_type(xdtype)
    kernel(
        ffi.cast(f"{c_type} *", A.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )

    A0 = np.array(A)
    assert np.all(np.isfinite(A0))
    for i in range(3):
        kernel(
            ffi.cast(f"{c_type} *", A.ctypes.data),
            ffi.cast(f"{c_type} *", w.ctypes.data),
            ffi.cast(f"{c_type} *", c.ctypes.data),
            ffi.cast(f"{c_xtype} *", coords.ctypes.data),
            ffi.NULL,
            ffi.NULL,
            ffi.NULL,
        )

        assert np.all(np.isclose(A, A0))


def _tabulate(kernel, ffi, size, coefficients, num_entities):
    """Tabulate a float64 kernel on one triangle into A prefilled with several values."""
    coords = np.array([[0.1, 0.2, 0.0], [2.0, 0.3, 0.0], [0.4, 1.7, 0.0]] * num_entities)
    w = np.asarray(coefficients, dtype=np.float64)
    c = np.array([0.5])
    entities = np.array([0, 2][:num_entities], dtype=np.intc)
    perm = np.zeros(num_entities, dtype=np.uint8)
    tensors = []
    for initial in (np.nan, 0.0, 1.0):
        A = np.full(size, initial)
        kernel(
            ffi.cast("double *", A.ctypes.data),
            ffi.cast("double *", w.ctypes.data),
            ffi.cast("double *", c.ctypes.data),
            ffi.cast("double *", coords.ctypes.data),
            ffi.cast("int *", entities.ctypes.data),
            ffi.cast("uint8_t *", perm.ctypes.data),
            ffi.NULL,
        )
        tensors.append(A)
    return tensors


@pytest.mark.parametrize("measure", ["dx", "dS"])
def test_set_ignores_initial_values(measure, compile_args):
    """Kernels set every entry: zero blocks, several rules and one-sided terms."""
    cell = "triangle"
    domain = ufl.Mesh(basix.ufl.element("Lagrange", cell, 1, shape=(2,)))
    P2 = basix.ufl.element("Lagrange", cell, 2, shape=(2,))
    P1 = basix.ufl.element("Lagrange", cell, 1)
    W = ufl.FunctionSpace(domain, basix.ufl.mixed_element([P2, P1]))
    (u, p), (v, q) = ufl.TrialFunctions(W), ufl.TestFunctions(W)
    if measure == "dx":
        a = (
            ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx
            + ufl.inner(u, v) * ufl.dx(degree=1)
            - ufl.div(v) * p * ufl.dx
            - q * ufl.div(u) * ufl.dx
        )
    else:
        a = ufl.inner(ufl.jump(u), ufl.jump(v)) * ufl.dS(degree=1) + p("+") * q("+") * ufl.dS
    compiled, module, _ = ffcx.codegeneration.jit.compile_forms(
        [a], options={"scalar_type": "float64"}, cffi_extra_compile_args=compile_args
    )
    form = compiled[0]
    itype = module.lib.cell if measure == "dx" else module.lib.interior_facet
    integral = form.form_integrals[form.form_integral_offsets[itype]]
    num_entities = 1 if measure == "dx" else 2
    size = (num_entities * W.ufl_element().dim) ** 2
    A_nan, A_zero, A_one = _tabulate(
        integral.tabulate_tensor_float64, module.ffi, size, [], num_entities
    )
    assert np.all(np.isfinite(A_nan))
    assert np.any(A_zero == 0.0)
    np.testing.assert_array_equal(A_nan, A_zero)
    np.testing.assert_array_equal(A_one, A_zero)


def test_set_expression_ignores_initial_values(compile_args):
    """Expression kernels set every entry."""
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    V = ufl.FunctionSpace(domain, basix.ufl.element("Lagrange", "triangle", 2))
    f = ufl.Coefficient(V)
    expr = ufl.as_vector([ufl.Constant(domain) * f, 0.0, f.dx(0)])
    points = np.array([[0.0, 0.0], [0.5, 0.25], [0.0, 1.0]])
    compiled, module, _ = ffcx.codegeneration.jit.compile_expressions(
        [(expr, points)], cffi_extra_compile_args=compile_args
    )
    A_nan, A_zero, A_one = _tabulate(
        compiled[0].tabulate_tensor_float64, module.ffi, 3 * 3, np.linspace(1, 2, 6), 1
    )
    assert np.all(np.isfinite(A_nan))
    np.testing.assert_array_equal(A_nan, A_zero)
    np.testing.assert_array_equal(A_one, A_zero)
