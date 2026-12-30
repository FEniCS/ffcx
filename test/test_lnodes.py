import importlib
import re

import basix.ufl
import numpy as np
import pytest
import ufl
from cffi import FFI

import ffcx.codegeneration.jit
from ffcx.codegeneration import integral_generator
from ffcx.codegeneration import lnodes as L
from ffcx.codegeneration.C import Formatter
from ffcx.codegeneration.integral_generator import _library_calls
from ffcx.codegeneration.utils import dtype_to_c_type
from ffcx.compiler import compile_ufl_objects
from ffcx.options import get_options


def _power_lnode(exponent):
    """Translate ``base**exponent`` through ufl_to_lnodes, given a symbolic base.

    Uses ufl.variable to stop UFL constant-folding the power away before it
    reaches ufl_to_lnodes.
    """
    x = ufl.variable(ufl.constantvalue.FloatValue(3.0))
    op = x**exponent
    base = L.Symbol("x", L.DataType.SCALAR)
    exponent_lnode = L.ufl_to_lnodes(op.ufl_operands[1])
    return L.ufl_to_lnodes(op, base, exponent_lnode)


@pytest.mark.parametrize(
    "exponent,expected_type",
    # Exponent 0 and 1 aren't tested: UFL itself constant-folds/simplifies
    # x**0 and x**1 away before a Power node ever reaches ufl_to_lnodes.
    [(2, L.Mul), (3, L.Mul), (-1, L.Div), (-2, L.Div)],
)
def test_power_expansion_small_integer_exponents(exponent, expected_type):
    """Small integer powers expand to multiplications/a reciprocal, not pow()."""
    result = _power_lnode(exponent)
    assert isinstance(result, expected_type)
    assert not isinstance(result, L.MathFunction)


@pytest.mark.parametrize("exponent", [5, -5, 0.5])
def test_power_expansion_falls_back_to_pow_outside_small_range(exponent):
    """Exponents outside the small integer range still emit a pow() call."""
    result = _power_lnode(exponent)
    assert isinstance(result, L.MathFunction)
    assert result.function == "power"


@pytest.mark.parametrize("dtype,function", [("complex64", "cpowf"), ("complex128", "cpow")])
def test_power_real_base_complex_exponent(dtype, function):
    """A real base raised to a complex exponent is a complex power."""
    x, k = L.Symbol("x", L.DataType.REAL), L.Symbol("k", L.DataType.SCALAR)
    assert Formatter(dtype=dtype)(L.MathFunction("power", [x, k])) == f"{function}(x, k)"


def test_squared_coefficient_generates_no_pow_call(compile_args):
    """A squared term in a form compiles without a pow() call in the generated code.

    Also matters beyond the arithmetic: a stray pow() call can make the
    vector-math split treat the kernel as containing a transcendental call,
    despite there being no useful vectorised function to expose.
    """
    element = basix.ufl.element("Lagrange", "triangle", 2)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    space = ufl.FunctionSpace(domain, element)
    u = ufl.Coefficient(space)
    v = ufl.TestFunction(space)
    form = (u**2) * v * ufl.dx

    _, _, (_, impl) = ffcx.codegeneration.jit.compile_forms(
        [form], options={"scalar_type": "float64"}, cffi_extra_compile_args=compile_args
    )
    assert "pow(" not in impl


@pytest.mark.parametrize("dtype,function", [("float32", "atan2f"), ("float64", "atan2")])
def test_atan2_matches_scalar_type(dtype, function):
    """atan2 is called at the precision of the scalar type, and as a library call."""
    y, x = L.Symbol("y", L.DataType.SCALAR), L.Symbol("x", L.DataType.SCALAR)
    op = ufl.atan2(ufl.variable(1.0), ufl.variable(2.0))
    call = L.ufl_to_lnodes(op, y, x)
    assert Formatter(dtype=dtype)(call) == f"{function}(y, x)"
    assert _library_calls(call) == [call]


@pytest.mark.parametrize("dtype", ["float64", "complex128"])
def test_isolated_atan2_numba(dtype, monkeypatch):
    """atan2 moved out of the evaluation loop gives valid, real-valued Numba code."""
    monkeypatch.setattr(integral_generator, "_supports_vector_math_loop_split", lambda: True)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    V = ufl.FunctionSpace(domain, basix.ufl.element("Lagrange", "triangle", 2))
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    x = ufl.SpatialCoordinate(domain)
    # exp, cos and atan2 share arguments, and sin takes the value of atan2
    theta = ufl.atan2(x[1], x[0])
    f = ufl.exp(x[0]) * ufl.cos(x[1]) * ufl.sin(theta)
    form = f * ufl.inner(u, v) * ufl.dx(degree=8)

    options = get_options({"scalar_type": dtype, "language": "numba"})
    code, _ = compile_ufl_objects([form], options=options)
    source = "\n".join(code)
    compile(source, "kernel", "exec")
    declarations = re.findall(r"call_value\d+ = np\.empty.*", source)
    assert len(declarations) == 4
    assert all("np.float64" in line for line in declarations)


@pytest.mark.parametrize("dtype", ("float32", "float64", "intc"))
def test_gemm(dtype):
    # Test LNodes simple matrix-matrix multiply in C
    p, q, r = 5, 16, 12

    A = L.Symbol("A", dtype=L.DataType.SCALAR)
    B = L.Symbol("B", dtype=L.DataType.SCALAR)
    C = L.Symbol("C", dtype=L.DataType.SCALAR)
    code = [L.Comment(f"Matrix multiply A{p, r} = B{p, q} * C{q, r}")]

    i = L.Symbol("i", dtype=L.DataType.INT)
    j = L.Symbol("j", dtype=L.DataType.INT)
    k = L.Symbol("k", dtype=L.DataType.INT)
    m_ij = L.MultiIndex([i, j], [p, q])
    m_ik = L.MultiIndex([i, k], [p, r])
    m_jk = L.MultiIndex([j, k], [q, r])

    body = [L.AssignAdd(A[m_ik], B[m_ij] * C[m_jk])]
    body = [L.ForRange(i, 0, p, body=body)]
    body = [L.ForRange(j, 0, q, body=body)]
    code += [L.ForRange(k, 0, r, body=body)]

    # Format into C and compile with CFFI
    format = Formatter(dtype=dtype)
    c_scalar = dtype_to_c_type(dtype)
    decl = f"void gemm({c_scalar} *A, {c_scalar} *B, {c_scalar} *C)"
    c_code = decl + "{\n" + format(L.StatementList(code)) + "\n}\n"

    ffibuilder = FFI()
    ffibuilder.cdef(decl + ";")
    ffibuilder.set_source(f"_gemm_{c_scalar}", c_code)
    ffibuilder.compile(verbose=True)
    _gemm = importlib.import_module(f"_gemm_{c_scalar}")
    gemm = _gemm.lib.gemm
    ffi = _gemm.ffi

    A = np.zeros((p, r), dtype=dtype)
    B = np.ones((p, q), dtype=dtype)
    C = np.ones((q, r), dtype=dtype)
    pA = ffi.cast(f"{c_scalar} *", A.ctypes.data)
    pB = ffi.cast(f"{c_scalar} *", B.ctypes.data)
    pC = ffi.cast(f"{c_scalar} *", C.ctypes.data)

    gemm(pA, pB, pC)
    assert np.all(A == q)


@pytest.mark.parametrize("dtype", ("float32", "float64", "intc"))
def test_gemv(dtype):
    # Test LNodes simple matvec multiply in C
    p, q = 5, 16

    y = L.Symbol("y", dtype=L.DataType.SCALAR)
    A = L.Symbol("A", dtype=L.DataType.SCALAR)
    x = L.Symbol("x", dtype=L.DataType.SCALAR)
    code = [L.Comment(f"Matrix-vector multiply y({p}) = A{p, q} * x({q})")]

    i = L.Symbol("i", dtype=L.DataType.INT)
    j = L.Symbol("j", dtype=L.DataType.INT)
    m_ij = L.MultiIndex([i, j], [p, q])

    body = [L.AssignAdd(y[i], A[m_ij] * x[j])]
    body = [L.ForRange(i, 0, p, body=body)]
    code += [L.ForRange(j, 0, q, body=body)]

    # Format into C and compile with CFFI
    format = Formatter(dtype=dtype)
    c_scalar = dtype_to_c_type(dtype)
    decl = f"void gemm({c_scalar} *y, {c_scalar} *A, {c_scalar} *x)"
    c_code = decl + "{\n" + format(L.StatementList(code)) + "\n}\n"

    ffibuilder = FFI()
    ffibuilder.cdef(decl + ";")
    ffibuilder.set_source(f"_gemv_{c_scalar}", c_code)
    ffibuilder.compile(verbose=True)
    _gemv = importlib.import_module(f"_gemv_{c_scalar}")
    gemv = _gemv.lib.gemm
    ffi = _gemv.ffi

    y = np.arange(p, dtype=dtype)
    x = np.arange(q, dtype=dtype)
    A = np.outer(y, x)

    py = ffi.cast(f"{c_scalar} *", y.ctypes.data)
    pA = ffi.cast(f"{c_scalar} *", A.ctypes.data)
    px = ffi.cast(f"{c_scalar} *", x.ctypes.data)

    # Compute expected result
    s2 = q * (q - 1) * (2 * q - 1) // 6 + 1
    result = np.arange(p, dtype=dtype) * s2

    gemv(py, pA, px)
    assert np.all(y == result)


@pytest.mark.parametrize(
    "dtype,suffix",
    [("float32", "f"), ("complex64", "f"), ("float64", ""), ("complex128", "")],
)
def test_float_literals_suffixed_for_float_real_type(dtype, suffix):
    """Float literals carry an 'f' suffix when the real type is 'float'.

    An unsuffixed literal is a 'double' in C, so assigning it to a float
    is a narrowing conversion that compilers warn about once per table
    entry (MSVC C4305/C4244).
    """
    fmt = Formatter(np.dtype(dtype))

    value = L.LiteralFloat(0.5)
    assert fmt(value) == f"0.5{suffix}"

    # Table initialisers go through a separate path
    array = L.ArrayDecl(
        L.Symbol("table", L.DataType.REAL), sizes=(2,), values=np.array([0.5, 1.5]), const=True
    )
    assert f"0.5{suffix}" in fmt(array)
    assert f"1.5{suffix}" in fmt(array)

    # Integer literals are never suffixed
    assert fmt(L.LiteralInt(2)) == "2"


@pytest.mark.parametrize(
    "dtype,function",
    [("float32", "erff"), ("complex64", "erff"), ("float64", "erf"), ("complex128", "erf")],
)
def test_erf_matches_real_type(dtype, function):
    """The error function is called at the precision of the real type."""
    call = L.MathFunction("erf", [L.Symbol("x", L.DataType.SCALAR)])
    assert Formatter(np.dtype(dtype))(call) == f"{function}(x)"
