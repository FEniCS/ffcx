# Copyright (C) 2026 Garth N. Wells
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Generate a file."""

import re
from collections.abc import Sequence

import numpy as np

from ffcx.codegeneration.C import file
from ffcx.codegeneration.cpp.formatter import cmath_functions
from ffcx.options import Options

suffixes = (".h", ".cpp")


_cmath_call = re.compile(rf"\b(?:{'|'.join(sorted(cmath_functions))})\(")

# Type of the geometry in kernels that are templates over the scalar type
_real_t = """

#ifndef FFCX_REAL_T
#define FFCX_REAL_T
// Real type of a scalar type, which is T itself if T is real
template <typename T>
using ffcx_real_t = decltype(std::real(T()));
#endif"""

# std::conj of a real number is complex, so select on the type at compile
# time. The guard allows several generated files in one translation unit.
_conj = """

#ifndef FFCX_CONJ
#define FFCX_CONJ
// Complex conjugate, which is x itself if x is real
template <typename T>
constexpr T ffcx_conj(T x)
{
  if constexpr (std::is_floating_point_v<T>)
    return x;
  else
    return std::conj(x);
}
#endif"""

# Compilers can generate slower code for operations on std::complex than for the
# same operations on its real and imaginary parts
_add = """

#ifndef FFCX_ADD
#define FFCX_ADD
// Add b to a, by real and imaginary parts if complex
template <typename T>
constexpr void ffcx_add(T& a, const T& b)
{
  if constexpr (std::is_floating_point_v<T>)
    a += b;
  else
    a = T(std::real(a) + std::real(b), std::imag(a) + std::imag(b));
}
#endif"""

_copy = """

#ifndef FFCX_COPY
#define FFCX_COPY
// Copy of x, by real and imaginary parts if complex
template <typename T>
constexpr T ffcx_copy(const T& x)
{
  if constexpr (std::is_floating_point_v<T>)
    return x;
  else
    return T(std::real(x), std::imag(x));
}
#endif"""


def generator(options: Options, kernels: Sequence[str]) -> tuple[tuple[str, str], tuple[str, str]]:
    """Generate UFCx code for file output."""
    cmath = ["cmath"] if any(_cmath_call.search(kernel) for kernel in kernels) else []
    # Named complex kernels are declared in terms of std::complex
    complex_ = ["complex"] if np.issubdtype(options["scalar_type"], np.complexfloating) else []
    helpers = [
        definition
        for call, definition in (
            ("ffcx_conj(", _conj),
            ("ffcx_add<", _add),
            ("ffcx_copy(", _copy),
        )
        if any(call in kernel for kernel in kernels)
    ]
    type_traits = ["type_traits"] if helpers else []
    cstddef = ["cstddef"] if any("std::byte" in kernel for kernel in kernels) else []
    # <cstdlib> has std::abs and NULL
    c_includes = [*cmath, *complex_, *cstddef, "cstdlib", *type_traits, "ufcx.h"]
    # Kernels for complex scalars are templates
    preamble = "".join([_real_t, *helpers] if complex_ else helpers)
    return file.generate(options, complex_, c_includes, preamble)
