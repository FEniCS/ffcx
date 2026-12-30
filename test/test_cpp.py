# Copyright (C) 2026 Garth N. Wells
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Tests of the C++ backend against the C backend."""

import ctypes
import os
import re
import shutil
import subprocess
import sys
import sysconfig

import basix.ufl
import numpy as np
import pytest
import ufl

import ffcx.codegeneration.lnodes as L
from ffcx.codegeneration import get_include_path, integral_generator
from ffcx.codegeneration.cpp import Formatter
from ffcx.codegeneration.jit import _compilation_signature, compile_expressions, compile_forms
from ffcx.codegeneration.utils import dtype_to_c_type, dtype_to_scalar_dtype
from ffcx.compiler import compile_ufl_objects
from ffcx.options import get_options

# These compare with kernels generated as C
no_complex = pytest.mark.skipif(sys.platform.startswith("win32"), reason="missing _Complex")
dtypes = [
    "float32",
    "float64",
    pytest.param("complex64", marks=no_complex),
    pytest.param("complex128", marks=no_complex),
]

domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
V = ufl.FunctionSpace(domain, basix.ufl.element("Lagrange", "triangle", 2))
u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
f = ufl.Coefficient(V)
k = ufl.Constant(domain)
x = ufl.SpatialCoordinate(domain)
f_re = ufl.real(f)

coefficients = {
    "arithmetic": 2 * f + 1 / f - f / 3 + k,
    "power": f**2 + f**7 + f**2.5 + f**-1,
    "elementary": ufl.exp(f) + ufl.ln(f) + ufl.sqrt(f) + abs(f),
    "trigonometric": ufl.sin(f) * ufl.cos(x[0]) + ufl.atan(f) + ufl.tanh(f),
    "real_only": ufl.erf(f_re) + ufl.atan2(f_re, x[0] + 1) + ufl.bessel_J(1, f_re),
    "min_max": ufl.max_value(f_re, 1) + ufl.min_value(f_re, x[1]),
    "conditional": ufl.conditional(ufl.gt(f_re, 1), f, 0),
}


def kernel_data(dtype):
    """Coefficients, constants and coordinates to call kernels with."""
    w = np.linspace(0.5, 1.5, 6).astype(dtype)
    c = np.array([1.5], dtype=dtype)
    if np.issubdtype(dtype, np.complexfloating):
        w += 0.25j
        c -= 0.5j
    xtype = dtype_to_scalar_dtype(dtype)
    return w, c, np.array([[0, 0, 0], [1, 0.1, 0], [0.2, 0.9, 0]], dtype=xtype)


def tabulate(obj, module, dtype, shape):
    """Call the kernel held by a UFCx integral or expression."""
    ffi = module.ffi
    A = np.zeros(shape, dtype=dtype)
    w, c, coords = kernel_data(dtype)
    T, U = dtype_to_c_type(dtype), dtype_to_c_type(coords.dtype)
    getattr(obj, f"tabulate_tensor_{dtype}")(
        ffi.cast(f"{T}*", A.ctypes.data),
        ffi.cast(f"{T}*", w.ctypes.data),
        ffi.cast(f"{T}*", c.ctypes.data),
        ffi.cast(f"{U}*", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )
    return A


def cpp_source(objects, scalar_type, **kwargs):
    """C++ source generated for forms and expressions."""
    options = get_options({"scalar_type": scalar_type, "language": "C++"})
    (_, source), _ = compile_ufl_objects(objects, options=options, **kwargs)
    return source


def assert_close(A, B):
    assert np.linalg.norm(A) > 0
    rtol = 100 * np.finfo(A.dtype).eps
    np.testing.assert_allclose(A, B, rtol=0, atol=rtol * np.abs(A).max())


@pytest.mark.parametrize("dtype", dtypes)
def test_forms(dtype, compile_args):
    """Kernels generated as C and C++ compute the same element tensors."""
    is_complex = "complex" in dtype
    forms = {n: g * ufl.conj(v) * ufl.dx for n, g in coefficients.items()}
    forms["bilinear"] = f * ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx
    if is_complex:
        forms["complex_literal"] = (1 + 2j) * f * ufl.conj(v) * ufl.dx
        forms["complex_parts"] = (ufl.conj(f) * ufl.imag(f) + f_re) * ufl.conj(v) * ufl.dx

    results = {}
    for language in ("C", "C++"):
        objs, module, code = compile_forms(
            list(forms.values()),
            options={"scalar_type": dtype, "language": language},
            cffi_extra_compile_args=compile_args,
        )
        assert ("std::complex" in code[1]) == (is_complex and language == "C++")
        results[language] = [
            tabulate(obj.form_integrals[0], module, dtype, (6,) * obj.rank) for obj in objs
        ]
    for A, B in zip(results["C"], results["C++"], strict=True):
        assert_close(A, B)


@pytest.mark.parametrize("dtype", dtypes)
def test_isolated_library_calls(dtype, compile_args, monkeypatch):
    """Library calls moved out of a loop store real results as real numbers."""
    # By default only on hosts whose compiler can call vector math functions
    monkeypatch.setattr(integral_generator, "_supports_vector_math_loop_split", lambda: True)
    g = ufl.exp(x[0] + 1) * ufl.exp(k * x[1]) * ufl.grad(f)
    form = ufl.inner(g, ufl.grad(v)) * ufl.dx(metadata={"quadrature_degree": 8})

    A = []
    for language in ("C", "C++"):
        (compiled,), module, (_, source) = compile_forms(
            [form],
            options={"scalar_type": dtype, "language": language},
            cffi_extra_compile_args=compile_args,
        )
        assert "call_value1" in source
        A.append(tabulate(compiled.form_integrals[0], module, dtype, 6))
    assert_close(*A)


@pytest.mark.parametrize("language", ["C", "C++", "numba"])
def test_isolated_library_call_integer_argument(language, monkeypatch):
    """The result of a library call with an integer argument is not an integer."""
    monkeypatch.setattr(integral_generator, "_supports_vector_math_loop_split", lambda: True)
    g = ufl.exp(ufl.conditional(ufl.gt(x[0], 0.4), 1, 2)) * ufl.grad(f)
    form = ufl.inner(g, ufl.grad(v)) * ufl.dx(metadata={"quadrature_degree": 8})
    code, _ = compile_ufl_objects([form], options=get_options({"language": language}))
    # The array is declared before it is assigned to
    declaration = next(line for line in code[-1].splitlines() if "call_value0" in line)
    assert ("float64" if language == "numba" else "double") in declaration


@pytest.mark.parametrize("dtype", dtypes)
def test_isolated_power_integer_base(dtype, compile_args, monkeypatch):
    """A power with an integer base has the type of its exponent."""
    monkeypatch.setattr(integral_generator, "_supports_vector_math_loop_split", lambda: True)
    g = ufl.exp(x[0] + 1) * 2 ** (k * x[0]) * ufl.grad(f)
    form = ufl.inner(g, ufl.grad(v)) * ufl.dx(metadata={"quadrature_degree": 8})

    A = []
    for language in ("C", "C++"):
        (compiled,), module, (_, source) = compile_forms(
            [form],
            options={"scalar_type": dtype, "language": language},
            cffi_extra_compile_args=compile_args,
        )
        assert re.search(r"call_value\d\[iq\] = .*pow", source)
        A.append(tabulate(compiled.form_integrals[0], module, dtype, 6))
    assert_close(*A)


@pytest.mark.parametrize("dtype", dtypes)
def test_interpolation_on_interior_facet(dtype, compile_args):
    """Sub-kernels are called with pointers to the data of the second cell."""
    form = ufl.interpolate(f**2, V)("-") * ufl.conj(v("+")) * ufl.dS
    for language in ("C", "C++"):
        _, _, (_, source) = compile_forms(
            [form],
            options={"scalar_type": dtype, "language": language},
            cffi_extra_compile_args=compile_args,
        )
        assert "coordinate_dofs + 9, entity_local_index + 1" in source


@pytest.mark.parametrize("dtype", dtypes)
def test_expression(dtype, compile_args):
    """Expression kernels generated as C and C++ compute the same values."""
    points = np.array([[0.2, 0.3], [0.5, 0.1]])
    results = []
    for language in ("C", "C++"):
        objs, module, _ = compile_expressions(
            [(k * ufl.exp(f) * ufl.grad(f), points)],
            options={"scalar_type": dtype, "language": language},
            cffi_extra_compile_args=compile_args,
        )
        results.append(tabulate(objs[0], module, dtype, (2, 2)))
    assert_close(*results)


@pytest.mark.parametrize("defines", [[], ["-D__STDC_NO_COMPLEX__"]])
@pytest.mark.parametrize("dtype", ["complex64", "complex128"])
def test_complex_values(dtype, defines, compile_args):
    """Complex C++ kernels compute the right values, on all platforms.

    With MSVC the complex types of ``ufcx.h`` are structs, as they are
    elsewhere if ``__STDC_NO_COMPLEX__`` is defined.
    """
    kwargs = {
        "options": {"scalar_type": dtype, "language": "C++"},
        "cffi_extra_compile_args": compile_args + defines,
    }

    # f is constant on the cell, so each integral is a value times the area
    Q = ufl.FunctionSpace(domain, basix.ufl.element("DG", "triangle", 0))
    f, v = ufl.Coefficient(Q), ufl.TestFunction(Q)
    f0, k0 = 0.5 + 0.25j, 1.5 - 0.5j
    values = [
        (2 * f + 1 / f - k * f / 3, 2 * f0 + 1 / f0 - k0 * f0 / 3),
        (f**2 + f**2.5 + f**-1, f0**2 + f0**2.5 + f0**-1),
        (ufl.exp(f) * ufl.sin(f) + ufl.sqrt(f), np.exp(f0) * np.sin(f0) + np.sqrt(f0)),
        (ufl.ln(f) + ufl.tanh(f) + ufl.acos(f), np.log(f0) + np.tanh(f0) + np.arccos(f0)),
        ((1 + 2j) * ufl.conj(f) * ufl.imag(f) + abs(f), (1 + 2j) * f0.conjugate() / 4 + abs(f0)),
        (ufl.max_value(ufl.real(f), 0.1) + ufl.atan2(ufl.real(f), 2), 0.5 + np.arctan2(0.5, 2)),
    ]
    forms, module, _ = compile_forms([g * ufl.conj(v) * ufl.dx for g, _ in values], **kwargs)
    area = 0.5 * (1 * 0.9 - 0.1 * 0.2)
    rtol = 100 * np.finfo(dtype).eps
    for form, (_, value) in zip(forms, values, strict=True):
        b = tabulate(form.form_integrals[0], module, dtype, 1)
        np.testing.assert_allclose(b, value * area, rtol=rtol)

    (expr,), module, _ = compile_expressions([(k * f, np.array([[0.2, 0.3]]))], **kwargs)
    np.testing.assert_allclose(tabulate(expr, module, dtype, 1), k0 * f0, rtol=rtol)


def test_cache(tmp_path, compile_args, monkeypatch):
    """C and C++ kernels, and those of different C++ compilers, share a cache."""

    def name(language):
        options = {"language": language}
        args = {"cache_dir": tmp_path, "cffi_extra_compile_args": compile_args}
        first = compile_forms([f * v * ufl.dx], options=options, **args)
        # The second call is a cache hit, which returns no code
        second = compile_forms([f * v * ufl.dx], options=options, **args)
        assert second[1] is first[1] and second[2] == (None, None)
        return first[1].__name__

    c, cpp = name("C"), name("C++")
    assert c != cpp
    assert (tmp_path / f"{cpp}.cpp").stat().st_size > 0

    signatures = {"C": set(), "C++": set()}
    for cxx in ("g++", "clang++"):
        monkeypatch.setenv("CXX", cxx)
        for language, s in signatures.items():
            s.add(_compilation_signature([], False, get_options({"language": language})))
    assert len(signatures["C"]) == 1
    assert len(signatures["C++"]) == 2


def test_jit_unsupported_language():
    """The JIT rejects languages that it cannot compile."""
    with pytest.raises(ValueError, match="numba"):
        compile_forms([f * v * ufl.dx], options={"language": "numba"})


@pytest.mark.parametrize("dtype", ["complex64", np.complex128])
def test_complex_c_on_windows(dtype, monkeypatch):
    """The error for complex C kernels on Windows names the alternative."""
    # Loads and caches the configuration of the real platform
    sysconfig.get_config_vars()
    monkeypatch.setattr(sys, "platform", "win32")
    with pytest.raises(NotImplementedError, match=r"'C\+\+'"):
        compile_forms([f * ufl.conj(v) * ufl.dx], options={"scalar_type": dtype})


def test_kernel_declaration():
    """A named complex kernel is declared with the type it is defined with."""
    form = f * ufl.conj(v) * ufl.dx(metadata={"ffcx_kernel_name": "my_kernel"})
    options = get_options({"scalar_type": "complex128", "language": "C++"})
    (header, source), suffixes = compile_ufl_objects([form], options=options, namespace="ns")
    assert suffixes == (".h", ".cpp")
    assert "void my_kernel(std::complex<double>* __restrict A," in header
    assert "void my_kernel(std::complex<double>* restrict A," in source


def test_formatter_integers():
    """Integers are made real only where combined with a real or complex number."""
    format = Formatter(np.complex64)
    w = L.Symbol("w", L.DataType.SCALAR)
    i = L.Symbol("i", L.DataType.INT)
    assert format(L.LiteralInt(1) / w) == "1.0f / w"
    assert format(L.Mul(i, w)) == "static_cast<ffcx_real_t<T>>(i) * w"
    assert format(L.Mul(L.LiteralInt(3), i)) == "3 * i"
    assert format(L.LiteralFloat(1 + 2j)) == "std::complex<float>(1.0f, 2.0f)"


@pytest.mark.parametrize("scalar_type", ["float64", "complex128"])
@pytest.mark.parametrize(
    "g, cmath",
    [(1, False), (abs(f), False), (ufl.sqrt(f), True), (ufl.bessel_J(1, f_re), True)],
)
def test_includes(g, cmath, scalar_type):
    """Only the headers that the kernels need are included."""
    source = cpp_source([g * ufl.conj(v) * ufl.dx], scalar_type)
    assert ("#include <cmath>" in source) == cmath
    assert ("#include <complex>" in source) == ("complex" in scalar_type)
    assert "#include <cstdlib>" in source


@pytest.mark.parametrize("scalar_type, real", [("complex64", "float"), ("complex128", "double")])
def test_geometry_type(scalar_type, real):
    """The geometry type of a kernel is the real type of its scalar type."""
    source = cpp_source([f * ufl.conj(v) * ufl.dx], scalar_type)
    assert source.index("using ffcx_real_t =") < source.index('extern "C"')
    assert "const ffcx_real_t<T>* restrict coordinate_dofs" in source
    assert f"_triangle<std::complex<{real}>>)" in source


@pytest.mark.parametrize("g, uses_conj", [(f, False), (ufl.conj(f), True)])
def test_conj(g, uses_conj):
    """The conjugate helper is defined, outside of extern "C", only if needed."""
    source = cpp_source([g * ufl.conj(v) * ufl.dx], "complex128")
    assert "std::conj(w" not in source
    assert ("#include <type_traits>" in source) == uses_conj
    assert ("ffcx_conj(w" in source) == uses_conj
    if uses_conj:
        assert source.index("constexpr T ffcx_conj(T x)") < source.index('extern "C"')
    else:
        assert "ffcx_conj" not in source


@pytest.mark.parametrize("scalar_type", ["float64", "complex128"])
def test_uninitialised_arrays(scalar_type):
    """Work arrays are not set to zero by the constructor of std::complex."""
    form = f * ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx
    source = cpp_source([form], scalar_type)
    is_complex = "complex" in scalar_type
    assert ("T (&temp_0)[6] = reinterpret_cast<T (&)[6]>(temp_0_storage);" in source) == is_complex
    assert ("double temp_0[6];" in source) != is_complex
    assert ("#include <cstddef>" in source) == is_complex


def test_scalar_assignment():
    """Scalars are added and copied in the forms that compilers optimise well."""
    format = Formatter(np.complex128)
    A, a, b = (L.Symbol(name, L.DataType.SCALAR) for name in "Aab")
    x = L.Symbol("x", L.DataType.REAL)
    i = L.Symbol("i", L.DataType.INT)
    assert format(L.AssignAdd(a[i], b[i] * x)) == "ffcx_add<T>(a[i], b[i] * x);\n"
    assert format(L.AssignAdd(A[i], b[i] * x)) == "A[i] += b[i] * x;\n"
    assert format(L.AssignAdd(a, b[i] * x)) == "a += b[i] * x;\n"
    assert format(L.Assign(a[i], b[i])) == "a[i] = ffcx_copy(b[i]);\n"
    assert format(L.Assign(a[i], x[i])) == "a[i] = x[i];\n"
    # Only for kernels that are templates
    format = Formatter(np.float64)
    assert format(L.AssignAdd(a[i], b[i])) == "a[i] += b[i];\n"
    assert format(L.Assign(a[i], b[i])) == "a[i] = b[i];\n"


def test_assignment_helpers():
    """The helpers are defined, outside of extern "C", only if needed."""
    W = ufl.FunctionSpace(domain, basix.ufl.element("Lagrange", "triangle", 2, shape=(2,)))
    p, q = ufl.TrialFunction(W), ufl.TestFunction(W)
    elasticity = ufl.inner(ufl.sym(ufl.grad(p)), ufl.sym(ufl.grad(q))) * ufl.dx
    hexahedron = ufl.Mesh(basix.ufl.element("Lagrange", "hexahedron", 1, shape=(3,)))
    Q = ufl.FunctionSpace(hexahedron, basix.ufl.element("Lagrange", "hexahedron", 3))
    laplace = ufl.inner(ufl.grad(ufl.TrialFunction(Q)), ufl.grad(ufl.TestFunction(Q))) * ufl.dx
    for form, copy, add in (
        (ufl.inner(f, v) * ufl.dx, False, False),
        (elasticity, True, False),
        (laplace, False, True),
    ):
        source = cpp_source([form], "complex128")
        assert ("= ffcx_copy(" in source) == copy
        assert ("  ffcx_add<T>(" in source) == add
        assert ("#include <type_traits>" in source) == (copy or add)
        for used, name in ((copy, "T ffcx_copy("), (add, "void ffcx_add(")):
            assert (name in source) == used
            assert not used or source.index(name) < source.index('extern "C"')


@pytest.mark.parametrize("scalar_type", ["complex64", "complex128"])
def test_instantiation(scalar_type):
    """Kernels are instantiated for the requested scalar type only."""
    points = np.array([[0.2, 0.3]])
    source = cpp_source([f * ufl.conj(v) * ufl.dx, (ufl.grad(f), points)], scalar_type)
    for name in ("float32", "float64", "complex64", "complex128"):
        pointers = re.findall(rf"\.tabulate_tensor_{name} = (.*),", source)
        assert len(pointers) == 2
        assert all((pointer != "NULL") == (name == scalar_type) for pointer in pointers)


@pytest.mark.parametrize("dtype, real", [("complex64", "float32"), ("complex128", "float64")])
@no_complex
def test_real_instantiation(dtype, real, compile_args, tmp_path):
    """The template for complex scalars can be instantiated for real scalars."""
    cxx = os.environ.get("CXX", "c++")
    if shutil.which(cxx) is None:
        pytest.skip("no C++ compiler found.")

    forms = [g * ufl.conj(v) * ufl.dx for g in coefficients.values()]
    forms += [
        f * ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx,
        ufl.inner(f * u, f * v) * ufl.dx,
        (ufl.conj(f) * f + f_re) * ufl.conj(v) * ufl.dx,
        ufl.interpolate(f**2, V) * ufl.conj(v) * ufl.dx,
        f * ufl.conj(v) * ufl.dx(metadata={"ffcx_kernel_name": "named"}),
    ]
    expression = (k * ufl.exp(f) * ufl.grad(f), np.array([[0.2, 0.3], [0.5, 0.1]]))
    objects = [*forms, expression]
    shapes = [(6,) * len(form.arguments()) for form in forms] + [(2, 2)]

    # Instantiate the templates in one file that holds all generated code
    U = dtype_to_c_type(real)
    source = ""
    for i, obj in enumerate(objects):
        code = cpp_source([obj], dtype, namespace=f"n{i}")
        (name,) = re.findall(r"^void (\w+)\(T\*", code, re.MULTILINE)
        source += code + (
            f'extern "C" void kernel{i}({U}* A, const {U}* w, const {U}* c, const {U}* x)\n'
            f"{{ {name}<{U}>(A, w, c, x, nullptr, nullptr, nullptr); }}\n"
        )
    (tmp_path / "kernels.cpp").write_text(source)
    cmd = [cxx, "-std=c++20", *compile_args, f"-I{get_include_path()}", "-shared", "-fPIC"]
    library = tmp_path / "kernels.so"
    subprocess.run([*cmd, "-o", library, tmp_path / "kernels.cpp"], check=True)
    kernels = ctypes.CDLL(str(library))

    # Compare with kernels generated for real scalars
    kwargs = {
        "options": {"scalar_type": real, "language": "C++"},
        "cffi_extra_compile_args": compile_args,
    }
    compiled, form_module, _ = compile_forms(forms, **kwargs)
    expected = [
        tabulate(obj.form_integrals[0], form_module, real, shape)
        for obj, shape in zip(compiled, shapes)
    ]
    compiled, expression_module, _ = compile_expressions([expression], **kwargs)
    expected.append(tabulate(compiled[0], expression_module, real, shapes[-1]))

    data = kernel_data(real)
    for i, B in enumerate(expected):
        A = np.zeros_like(B)
        args = (ctypes.c_void_p(a.ctypes.data) for a in (A, *data))
        getattr(kernels, f"kernel{i}")(*args)
        assert_close(A, B)
