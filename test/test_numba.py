# Copyright (C) 2025-2026 Paul T. Kühner
#
# This file is part of FFCx.(https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later

import ctypes
import importlib.util
from pathlib import Path
from types import ModuleType

import basix.ufl
import numpy as np
import numpy.typing as npt
import pytest
import ufl

import ffcx.codegeneration.jit
import ffcx.main
import ffcx.options
from ffcx.codegeneration.numba.utils import ufcx_kernel_signature
from ffcx.codegeneration.utils import dtype_to_c_type, dtype_to_scalar_dtype
from ffcx.compiler import compile_ufl_objects

numba = pytest.importorskip("numba")


def wrap_kernel(scalar_type, real_type):
    c_signature = ufcx_kernel_signature(scalar_type, real_type)
    return numba.cfunc(c_signature, nopython=True)


def as_C_array(np_array: npt.NDArray):
    dtype_C = np.ctypeslib.as_ctypes_type(np_array.dtype)
    return np_array.ctypes.data_as(ctypes.POINTER(dtype_C))


def load_module(path: Path) -> ModuleType:
    """Load a generated module from an explicit file path."""
    spec = importlib.util.spec_from_file_location(path.stem, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_external_module(tmp_path: Path):
    """Inject ffcx.codegeneration.numba as external module, to test support for custom backends."""
    opts = "--language ffcx.codegeneration.numba --scalar_type float64"
    dir = Path(__file__).parent
    args = [str(dir / "poisson.py"), *opts.split(" "), "--dir", str(tmp_path)]
    assert ffcx.main.main(args) == 0


@pytest.fixture(scope="module")
def generate_poisson(tmp_path_factory: pytest.TempPathFactory) -> ModuleType:
    """Generate the numba Poisson module and load it.

    The module is generated into a pytest temporary directory and loaded
    from that path, rather than written to and imported by name from the
    current working directory. A shared file in the working directory is
    racy when tests run in parallel (``pytest-xdist``): one worker can
    import the module while another is still writing it.

    Module-scoped so the generation runs once rather than once per test.
    The tests only read from the module, so sharing one instance is safe.
    ``tmp_path_factory`` is used because the function-scoped ``tmp_path``
    cannot be requested from a module-scoped fixture.
    """
    tmp_path = tmp_path_factory.mktemp("numba")
    dir = Path(__file__).parent
    args = [str(dir / "poisson.py"), "--language", "numba", "--dir", str(tmp_path)]
    assert ffcx.main.main(args) == 0
    return load_module(tmp_path / "poisson_numba.py")


@pytest.mark.parametrize("scalar_type", ["float32", "float64"])  # TODO: complex limited by ctypes
def test_integral(scalar_type: str, generate_poisson: ModuleType) -> None:
    poisson = generate_poisson

    dtype = np.dtype(scalar_type).type
    dtype_r = dtype_to_scalar_dtype(dtype)

    kernel_a = wrap_kernel(dtype, dtype_r)(poisson.form_poisson_a.form_integrals[0].tabulate_tensor)

    A = np.zeros((3, 3), dtype=dtype)
    w = np.array([], dtype=dtype)
    kappa_value = np.array([[1.0, 2.0], [3.0, 4.0]])
    c = np.array(kappa_value.flatten(), dtype=dtype)
    coords = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=dtype_r)
    empty = np.empty((0,), dtype=dtype_r)

    kernel_a(
        as_C_array(A),
        as_C_array(w),
        as_C_array(c),
        as_C_array(coords),
        as_C_array(empty),
        as_C_array(empty),
        0,
    )
    A_expected = np.array(
        [[1.0, -0.5, -0.5], [-0.5, 0.5, 0.0], [-0.5, 0.0, 0.5]], dtype=scalar_type
    )

    assert np.allclose(A, np.trace(kappa_value) * A_expected)

    kernel_L = wrap_kernel(dtype, dtype_r)(poisson.form_poisson_L.form_integrals[0].tabulate_tensor)

    b = np.zeros((3,), dtype=dtype)
    w = np.full((3,), 0.5, dtype=dtype)
    c = np.empty((0,), dtype=dtype)
    coords = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=dtype_r)
    empty = np.empty((0,), dtype=dtype_r)

    kernel_L(
        as_C_array(b),
        as_C_array(w),
        as_C_array(c),
        as_C_array(coords),
        as_C_array(empty),
        as_C_array(empty),
        0,
    )

    b_expected = np.full((3,), 1 / 6, dtype=np.float64)
    assert np.allclose(b, 0.5 * b_expected)


@pytest.mark.parametrize("scalar_type", ["float32", "float64"])  # TODO: complex limited by ctypes
def test_expression(scalar_type: str, generate_poisson: ModuleType) -> None:
    poisson = generate_poisson

    dtype = np.dtype(scalar_type).type
    dtype_r = dtype_to_scalar_dtype(dtype)

    kernel_expr = wrap_kernel(dtype, dtype_r)(poisson.expression_poisson_0.tabulate_tensor)

    e = np.zeros((6 * 3,), dtype=dtype)
    w = np.array(
        [1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11], dtype=dtype
    )
    kappa_value = np.array([[1.0, 2.0], [3.0, 4.0]])
    c = np.array(kappa_value.flatten(), dtype=dtype)
    coords = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=dtype_r)
    empty = np.empty((0,), dtype=dtype_r)

    kernel_expr(
        as_C_array(e),
        as_C_array(w),
        as_C_array(c),
        as_C_array(coords),
        as_C_array(empty),
        as_C_array(empty),
        0,
    )
    e_expected = np.array(
        [5, 7, 8, 11, 15, 18, 14, 16, 17, 32, 36, 39, 23, 25, 26, 53, 57, 60], dtype=dtype
    )
    assert np.allclose(e, e_expected)


@pytest.mark.parametrize("dtype", ["float32", "float64"])  # TODO: complex limited by ctypes
@pytest.mark.parametrize("element", [("Lagrange", 1), ("DG", 0)], ids=["P1", "DG0"])
def test_interpolation(dtype: str, element: tuple[str, int], tmp_path: Path) -> None:
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    V = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "triangle", 2))
    W = ufl.FunctionSpace(mesh, basix.ufl.element(element[0], "triangle", element[1]))

    u = ufl.Coefficient(V)
    J = ufl.Interpolate(u**2, W) * ufl.dx
    dJ = ufl.derivative(J, u, ufl.TestFunction(V))

    options = ffcx.options.get_options({"language": "numba", "scalar_type": dtype})
    (source,), (suffix,) = compile_ufl_objects(
        [J, dJ], options, object_names={id(J): "J", id(dJ): "dJ"}, namespace="interpolation"
    )
    path = tmp_path / f"interpolation{suffix}"
    path.write_text(source)
    module = load_module(path)

    dtype_r = dtype_to_scalar_dtype(dtype)
    w = np.array([0.5, -1.0, 2.0, 0.3, 0.7, -0.2], dtype=dtype)
    coords = np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 3.0, 0.0]], dtype=dtype_r)

    element_V = V.ufl_element().basix_element
    element_W = W.ufl_element().basix_element
    phi_V = element_V.tabulate(0, element_W.points)[0, :, :, 0]
    u_x = phi_V @ w.astype(np.float64)
    points, weights = basix.make_quadrature(element_W.cell_type, element_W.degree)
    det_J = abs(np.linalg.det(coords[1:, :2] - coords[0, :2]))
    int_phi_W = det_J * weights @ element_W.tabulate(0, points)[0, :, :, 0]
    expected = {
        "J": np.atleast_1d(int_phi_W @ u_x**2),
        "dJ": int_phi_W @ (2 * u_x[:, None] * phi_V),
    }

    c = np.empty((0,), dtype=dtype)
    entity_local_index = np.zeros((2,), dtype=np.intc)
    quadrature_permutation = np.zeros((2,), dtype=np.uint8)
    for name, values in expected.items():
        A = np.zeros(np.shape(values), dtype=dtype)
        integral = getattr(module, f"form_interpolation_{name}").form_integrals[0]
        kernel = wrap_kernel(dtype, dtype_r)(integral.tabulate_tensor)
        kernel.ctypes(
            as_C_array(A),
            as_C_array(w),
            as_C_array(c),
            as_C_array(coords),
            as_C_array(entity_local_index),
            as_C_array(quadrature_permutation),
            None,
        )
        np.testing.assert_allclose(A, values, atol=10 * np.finfo(dtype).eps)


@pytest.mark.parametrize("dtype", ["float32", "float64"])  # TODO: complex limited by ctypes
def test_interpolation_on_interior_facet(dtype: str, compile_args, tmp_path: Path) -> None:
    """Interpolations on both cells of an interior facet agree with the C kernel."""
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    V = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "triangle", 2))
    Q = ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "triangle", 1))
    v, f, x = ufl.TestFunction(V), ufl.Coefficient(Q), ufl.SpatialCoordinate(mesh)
    interpolation = ufl.Interpolate(f * x[0] ** 2, V)
    form = (interpolation("-") + 2 * interpolation("+")) * (v("+") + v("-")) * ufl.dS

    options = ffcx.options.get_options({"language": "numba", "scalar_type": dtype})
    (source,), (suffix,) = compile_ufl_objects(
        [form], options, object_names={id(form): "form"}, namespace="facet"
    )
    path = tmp_path / f"facet{suffix}"
    path.write_text(source)
    module = load_module(path)
    integral = module.form_facet_form.form_integrals[0]
    kernel = wrap_kernel(dtype, dtype_to_scalar_dtype(dtype))(integral.tabulate_tensor)
    (compiled,), module_c, _ = ffcx.codegeneration.jit.compile_forms(
        [form], options={"scalar_type": dtype}, cffi_extra_compile_args=compile_args
    )

    # Two triangles of different shape, sharing the facet (1, 0) -> (0, 1), which
    # is local facet 0 of the first and 2 of the second
    coords = np.array(
        [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 0, 0], [0, 1, 0], [1.2, 1.1, 0]],
        dtype=dtype_to_scalar_dtype(dtype),
    )
    w = np.array([0.5, 1.5, -1.0, 1.5, -1.0, 2.0], dtype=dtype)
    c = np.zeros(0, dtype=dtype)
    entity_local_index = np.array([0, 2], dtype=np.intc)
    quadrature_permutation = np.zeros(2, dtype=np.uint8)
    arrays = (w, c, coords, entity_local_index, quadrature_permutation)

    A = np.zeros(2 * V.ufl_element().dim, dtype=dtype)
    kernel.ctypes(as_C_array(A), *(as_C_array(a) for a in arrays), None)
    A_c = np.zeros_like(A)
    ffi = module_c.ffi
    c_types = (dtype_to_c_type(dtype),) * 2 + (dtype_to_c_type(coords.dtype), "int", "uint8_t")
    getattr(compiled.form_integrals[0], f"tabulate_tensor_{dtype}")(
        ffi.cast(f"{dtype_to_c_type(dtype)} *", A_c.ctypes.data),
        *(ffi.cast(f"{t} *", a.ctypes.data) for t, a in zip(c_types, arrays)),
        ffi.NULL,
    )
    assert np.abs(A_c).max() > 0.1
    np.testing.assert_allclose(A, A_c, rtol=0, atol=50 * np.finfo(dtype).eps)
