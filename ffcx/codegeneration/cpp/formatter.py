# Copyright (C) 2026 Garth N. Wells
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""C++ formatter."""

import sys

import numpy as np

import ffcx.codegeneration.lnodes as L
from ffcx.codegeneration.C.formatter import Formatter as CFormatter

if sys.version_info >= (3, 12):
    from typing import override
else:
    from typing_extensions import override

# Functions with std:: overloads for real and complex arguments
_std_functions = {
    "sqrt": "std::sqrt",
    "abs": "std::abs",
    "cos": "std::cos",
    "sin": "std::sin",
    "tan": "std::tan",
    "acos": "std::acos",
    "asin": "std::asin",
    "atan": "std::atan",
    "cosh": "std::cosh",
    "sinh": "std::sinh",
    "tanh": "std::tanh",
    "acosh": "std::acosh",
    "asinh": "std::asinh",
    "atanh": "std::atanh",
    "power": "std::pow",
    "exp": "std::exp",
    "ln": "std::log",
    "real": "std::real",
    "imag": "std::imag",
    "conj": "std::conj",
}

# Functions of real arguments only. The Bessel functions are POSIX, not
# C++, so are not in std::.
_real_functions = {
    "erf": "std::erf",
    "atan2": "std::atan2",
    "min_value": "std::fmin",
    "max_value": "std::fmax",
    "bessel_y": "yn",
    "bessel_j": "jn",
}

# Functions that need <cmath>. The others are in <cstdlib> and <complex>.
cmath_functions = {*_std_functions.values(), *_real_functions.values()} - {
    "std::abs",
    "std::real",
    "std::imag",
    "std::conj",
}


class Formatter(CFormatter):
    """C++ formatter.

    Formats as C, except that complex numbers are ``std::complex``.
    Unlike C's complex types, it has no operators that mix it with
    integers and does not convert to a real number.
    """

    # The base method is a singledispatchmethod, called in the same way
    @override
    def __call__(self, obj: L.LNode) -> str:  # pyrefly: ignore[bad-override]
        """Format an L Node."""
        if isinstance(obj, L.MathFunction):
            return self._format_math_function(obj)
        if isinstance(obj, L.CallOp):
            return self._format_kernel_call(obj)
        return super().__call__(obj)

    @property
    def _is_complex(self) -> bool:
        return np.issubdtype(self.scalar_type, np.complexfloating)

    @property
    @override
    def scalar_name(self) -> str:
        """Name of the scalar type in generated code."""
        return f"std::complex<{self.real_name}>" if self._is_complex else super().scalar_name

    @override
    def kernel_declaration(self, name: str) -> str:
        """Declare a kernel."""
        if not self._is_complex:
            return super().kernel_declaration(name)
        # The kernel type in ufcx.h is not in terms of std::complex. Qualify
        # the pointers as in the definition: __restrict is part of the
        # parameter type with MSVC.
        T, U = self.scalar_name, self.real_name
        return (
            f"void {name}({T}* __restrict A, const {T}* __restrict w,\n"
            f"    const {T}* __restrict c, const {U}* __restrict coordinate_dofs,\n"
            "    const int* __restrict entity_local_index,\n"
            "    const uint8_t* __restrict quadrature_permutation, void* custom_data);"
        )

    @override
    def kernel_pointer(self, name: str) -> str:
        """Pointer to a kernel, of the type held by the UFCx structs."""
        if not self._is_complex:
            return super().kernel_pointer(name)
        # std::complex has the same layout as the complex types of ufcx.h
        return f"reinterpret_cast<ufcx_tabulate_tensor_{self.scalar_type.name}*>({name})"

    @override
    def _format_complex(self, real: str, imag: str) -> str:
        """Format a complex literal from its formatted parts."""
        return f"{self.scalar_name}({real}, {imag})"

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

    def _format_kernel_call(self, call: L.CallOp) -> str:
        """Format a call to a (sub-)kernel."""
        # The arguments are pointers, possibly advanced by an integer offset
        args = [
            f"{self(arg.lhs)} + {self(arg.rhs)}" if isinstance(arg, L.Add) else self(arg)
            for arg in call.args
        ]
        return f"tabulate_tensor_{call.func}({', '.join(args)});\n"

    def _format_math_function(self, c: L.MathFunction) -> str:
        """Format a call to a mathematical function."""
        args = [self._format_real(arg) for arg in c.args]
        if c.function in ("bessel_y", "bessel_j"):
            # The order is an integer
            args[0] = self(c.args[0])

        if c.function in _std_functions:
            return f"{_std_functions[c.function]}({', '.join(args)})"

        if self._is_complex:
            args = [
                f"std::real({arg})" if a.dtype == L.DataType.SCALAR else arg
                for a, arg in zip(c.args, args)
            ]
        return f"{_real_functions[c.function]}({', '.join(args)})"
