# Copyright (C) 2026 Garth N. Wells
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""C++ formatter."""

import sys
from functools import singledispatchmethod

import numpy as np
import numpy.typing as npt

import ffcx.codegeneration.lnodes as L
from ffcx.codegeneration.C.formatter import Formatter as CFormatter
from ffcx.codegeneration.C.formatter import math_table

if sys.version_info >= (3, 12):
    from typing import override
else:
    from typing_extensions import override

# Most functions have the name of C's function for double, with overloads
_functions = {name: f"std::{c_name}" for name, c_name in math_table["float64"].items()} | {
    "abs": "std::abs",
    "real": "std::real",
    "imag": "std::imag",
    "conj": "ffcx_conj",
    # The Bessel functions are POSIX, not C++, so are not in std::
    "bessel_y": "yn",
    "bessel_j": "jn",
}

# Functions without overloads for complex arguments
_real_functions = {"erf", "atan2", "min_value", "max_value", "bessel_y", "bessel_j"}

# Functions that need <cmath>. The others are in <cstdlib> and <complex>,
# or defined in the generated file.
cmath_functions = {*_functions.values()} - {"std::abs", "std::real", "std::imag", "ffcx_conj"}


class Formatter(CFormatter):
    """C++ formatter.

    Formats as C, except that complex numbers are ``std::complex``.
    Unlike C's complex types, it has no operators that mix it with
    integers and does not convert to a real number.

    Kernels for a complex scalar type are templates over the scalar type
    ``T``, instantiated for the complex type only. The geometry type is the
    real type of ``T``. The templates are valid for real ``T`` of the same
    precision too, unless the kernel has a complex literal.
    """

    @override
    def __init__(self, dtype: npt.DTypeLike) -> None:
        """Initialise."""
        super().__init__(dtype)
        self.is_template = np.issubdtype(self.scalar_type, np.complexfloating)
        if self.is_template:
            self.scalar_name, self.real_name = "T", "ffcx_real_t<T>"
            self.interface_scalar_name = f"std::complex<{self.interface_real_name}>"

    @override
    def kernel_definition(self, definition: str) -> str:
        """Finish the definition of a kernel."""
        if not self.is_template:
            return definition
        # The generated code is in an extern "C" block, which cannot have templates
        return f'extern "C++"\n{{\ntemplate <typename T>\n{definition}\n}}'

    @override
    def kernel_declaration(self, name: str) -> str:
        """Declare a kernel."""
        if not self.is_template:
            return super().kernel_declaration(name)
        # The kernel type in ufcx.h is not in terms of std::complex. Qualify
        # the pointers as in the definition: __restrict is part of the
        # parameter type with MSVC.
        T, U = self.interface_scalar_name, self.interface_real_name
        return (
            f"void {name}({T}* __restrict A, const {T}* __restrict w,\n"
            f"    const {T}* __restrict c, const {U}* __restrict coordinate_dofs,\n"
            "    const int* __restrict entity_local_index,\n"
            "    const uint8_t* __restrict quadrature_permutation, void* custom_data);"
        )

    @override
    def kernel_pointer(self, name: str) -> str:
        """Pointer to a kernel, of the type held by the UFCx structs."""
        if not self.is_template:
            return super().kernel_pointer(name)
        # std::complex has the same layout as the complex types of ufcx.h
        kernel = f"{name}<{self.interface_scalar_name}>"
        return f"reinterpret_cast<ufcx_tabulate_tensor_{self.scalar_type.name}*>({kernel})"

    @override
    def _format_complex(self, real: str, imag: str) -> str:
        """Format a complex literal from its formatted parts."""
        return f"{self.interface_scalar_name}({real}, {imag})"

    @override
    def _format_operands(self, *operands: L.LExpr) -> list[str]:
        """Format operands, making integers real if any other is not an integer."""
        if any(o.dtype in (L.DataType.REAL, L.DataType.SCALAR) for o in operands):
            return [self._format_real(o) for o in operands]
        return super()._format_operands(*operands)

    def _format_real(self, operand: L.LExpr) -> str:
        """Format an operand, converting it to the real type if an integer."""
        if isinstance(operand, L.LiteralInt):
            return self._format_number(float(operand.value))
        if operand.dtype == L.DataType.INT:
            return f"static_cast<{self.real_name}>({self(operand)})"
        return self(operand)

    @singledispatchmethod
    @override
    def __call__(self, obj: L.LNode) -> str:
        """Format an L Node, as in C unless there is a handler below."""
        return super().__call__(obj)

    @__call__.register
    def _format_array_decl(self, arr: L.ArrayDecl) -> str:
        """Format an array declaration.

        The constructor of ``std::complex`` would set an array without
        values to zero, so declare storage for it. The array is a reference
        rather than a pointer to keep its size, which GCC uses to vectorise
        loops.
        """
        if not self.is_template or arr.values is not None or arr.symbol.dtype != L.DataType.SCALAR:
            return super().__call__(arr)
        T, name = self.scalar_name, self(arr.symbol)
        dims = "".join(f"[{i}]" for i in arr.sizes)
        return (
            f"alignas({T}) std::byte {name}_storage[sizeof({T}{dims})];\n"
            f"{T} (&{name}){dims} = reinterpret_cast<{T} (&){dims}>({name}_storage);\n"
        )

    @__call__.register
    def _format_assign(self, expr: L.Assign) -> str:
        """Format an assignment.

        A copy of a ``std::complex`` array entry is a copy of a struct, which
        compilers can fail to vectorise. Unary plus returns the entry by value,
        so that the real and imaginary parts are copied as numbers.
        """
        is_copy = isinstance(expr.rhs, L.ArrayAccess) and expr.rhs.dtype == L.DataType.SCALAR
        if not self.is_template or expr.lhs.dtype != L.DataType.SCALAR or not is_copy:
            return super().__call__(expr)
        return f"{self(expr.lhs)} {expr.op} +{self(expr.rhs)};\n"

    @__call__.register
    def _format_assign_add(self, expr: L.AssignAdd) -> str:
        """Format an update.

        ``a += b`` stores the real part of a ``std::complex`` before it reads
        the imaginary part, and ``a = a + b`` reads both parts first, as C
        does. Clang can fail to vectorise the first form. GCC generates slower
        code for the second form if ``b`` is a product.
        """
        is_product = isinstance(expr.rhs, L.Mul | L.Product)
        is_scalar = expr.lhs.dtype == expr.rhs.dtype == L.DataType.SCALAR
        if not self.is_template or not is_scalar or is_product:
            return super().__call__(expr)
        return self(L.Assign(expr.lhs, L.Add(expr.lhs, expr.rhs)))

    @__call__.register
    def _format_kernel_call(self, call: L.CallOp) -> str:
        """Format a call to a (sub-)kernel."""
        # The arguments are pointers, possibly advanced by an integer offset
        args = [
            f"{self(arg.lhs)} + {self(arg.rhs)}" if isinstance(arg, L.Add) else self(arg)
            for arg in call.args
        ]
        return f"tabulate_tensor_{call.func}({', '.join(args)});\n"

    @__call__.register
    def _format_math_function(self, c: L.MathFunction) -> str:
        """Format a call to a mathematical function."""
        args = [self._format_real(arg) for arg in c.args]
        if c.function in ("bessel_y", "bessel_j"):
            # The order is an integer
            args[0] = self(c.args[0])

        if self.is_template and c.function in _real_functions:
            args = [
                f"std::real({arg})" if a.dtype == L.DataType.SCALAR else arg
                for a, arg in zip(c.args, args)
            ]
        return f"{_functions[c.function]}({', '.join(args)})"
