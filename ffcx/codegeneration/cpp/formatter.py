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
    "conj": "ffcx_conj",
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

# Functions that need <cmath>. The others are in <cstdlib> and <complex>,
# or defined in the generated file.
cmath_functions = {*_std_functions.values(), *_real_functions.values()} - {
    "std::abs",
    "std::real",
    "std::imag",
    "ffcx_conj",
}


class Formatter(CFormatter):
    """C++ formatter.

    Formats as C, except that complex numbers are ``std::complex``.
    Unlike C's complex types, it has no operators that mix it with
    integers and does not convert to a real number.

    Kernels for a complex scalar type are templates over the scalar type
    ``T``, and are for real scalars of the same precision too. The geometry
    type is the real type of ``T``.
    """

    # The base method is a singledispatchmethod, called in the same way
    @override
    def __call__(self, obj: L.LNode) -> str:  # pyrefly: ignore[bad-override]
        """Format an L Node."""
        if isinstance(obj, L.MathFunction):
            return self._format_math_function(obj)
        if isinstance(obj, L.CallOp):
            return self._format_kernel_call(obj)
        if isinstance(obj, L.ArrayDecl) and self._is_complex:
            if obj.values is None and obj.symbol.dtype == L.DataType.SCALAR:
                return self._format_uninitialised_array(obj)
        if isinstance(obj, L.Assign | L.AssignAdd) and self._is_complex:
            if obj.lhs.dtype == L.DataType.SCALAR:
                return self._format_scalar_assignment(obj)
        return super().__call__(obj)

    @property
    def _is_complex(self) -> bool:
        return np.issubdtype(self.scalar_type, np.complexfloating)

    @property
    @override
    def scalar_name(self) -> str:
        """Name of the scalar type in generated code."""
        return "T" if self._is_complex else super().scalar_name

    @property
    @override
    def interface_scalar_name(self) -> str:
        """Name of the scalar type in the signature of a named kernel."""
        if not self._is_complex:
            return super().scalar_name
        return f"std::complex<{self.interface_real_name}>"

    @property
    @override
    def real_name(self) -> str:
        """Name of the real (geometry) type in generated code."""
        return "ffcx_real_t<T>" if self._is_complex else super().real_name

    @property
    @override
    def interface_real_name(self) -> str:
        """Name of the real (geometry) type in the signature of a named kernel."""
        return super().real_name

    @property
    @override
    def is_template(self) -> bool:
        """Whether kernels are function templates over the scalar type."""
        return self._is_complex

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
        if not self._is_complex:
            return super().kernel_declaration(name)
        # The kernel type in ufcx.h is in terms of _Complex
        T, U = self.interface_scalar_name, self.interface_real_name
        return (
            f"void {name}({T}* A, const {T}* w, const {T}* c, const {U}* coordinate_dofs,\n"
            "    const int* entity_local_index, const uint8_t* quadrature_permutation,\n"
            "    void* custom_data);"
        )

    @override
    def kernel_pointer(self, name: str) -> str:
        """Pointer to a kernel, of the type held by the UFCx structs."""
        if not self._is_complex:
            return super().kernel_pointer(name)
        # std::complex<T> and T _Complex have the same layout
        kernel = f"{name}<{self.interface_scalar_name}>"
        return f"reinterpret_cast<ufcx_tabulate_tensor_{self.scalar_type.name}*>({kernel})"

    @override
    def kernel_pointers(self, name: str, complex_only: bool = False) -> dict[str, str]:
        """Values of the kernel pointer members of the UFCx structs."""
        pointers = super().kernel_pointers(name)
        if self.is_template and not complex_only:
            kernel = f"{name}<{self.interface_real_name}>"
            pointers[f"tabulate_tensor_{self.real_type.name}"] = kernel
        return pointers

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

    def _format_uninitialised_array(self, arr: L.ArrayDecl) -> str:
        """Format the declaration of a scalar array without values.

        The constructor of ``std::complex`` would set the array to zero, so
        declare storage for it. The array is a reference rather than a
        pointer to keep its size, which GCC uses to vectorise loops.
        """
        T, name = self.scalar_name, self(arr.symbol)
        dims = "".join(f"[{i}]" for i in arr.sizes)
        return (
            f"alignas({T}) std::byte {name}_storage[sizeof({T}{dims})];\n"
            f"{T} (&{name}){dims} = reinterpret_cast<{T} (&){dims}>({name}_storage);\n"
        )

    def _format_scalar_assignment(self, expr: L.Assign | L.AssignAdd) -> str:
        """Format an assignment to a scalar.

        Compilers can generate slower code for ``std::complex`` than for C's
        complex types. For work arrays, operating on the real and imaginary
        parts avoids this: Clang is slower for ``a += b``, and GCC for a copy.
        For the element tensor ``A``, ``+=`` is the faster form.
        """
        lhs, rhs = self._format_operands(expr.lhs, expr.rhs)
        if isinstance(expr, L.AssignAdd):
            if isinstance(expr.lhs, L.ArrayAccess) and expr.lhs.array.name != "A":
                return f"ffcx_add<{self.scalar_name}>({lhs}, {rhs});\n"
        elif isinstance(expr.rhs, L.ArrayAccess) and expr.rhs.dtype == L.DataType.SCALAR:
            rhs = f"ffcx_copy({rhs})"
        return f"{lhs} {expr.op} {rhs};\n"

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
