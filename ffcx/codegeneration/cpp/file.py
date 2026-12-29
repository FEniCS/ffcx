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


def generator(options: Options, kernels: Sequence[str]) -> tuple[tuple[str, str], tuple[str, str]]:
    """Generate UFCx code for file output."""
    cmath = ["cmath"] if any(_cmath_call.search(kernel) for kernel in kernels) else []
    # Named complex kernels are declared in terms of std::complex
    complex_ = ["complex"] if np.issubdtype(options["scalar_type"], np.complexfloating) else []
    uses_conj = any("ffcx_conj(" in kernel for kernel in kernels)
    type_traits = ["type_traits"] if uses_conj else []
    cstddef = ["cstddef"] if any("std::byte" in kernel for kernel in kernels) else []
    # <cstdlib> has std::abs and NULL
    c_includes = [*cmath, *complex_, *cstddef, "cstdlib", *type_traits, "ufcx.h"]
    # Kernels for complex scalars are templates
    preamble = (_real_t if complex_ else "") + (_conj if uses_conj else "")
    return file.generate(options, complex_, c_includes, preamble)
