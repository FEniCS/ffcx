# Copyright (C) 2026 Garth N. Wells
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Generate a file."""

from collections.abc import Sequence

import numpy as np

from ffcx.codegeneration.C import file
from ffcx.codegeneration.cpp.formatter import cmath_functions
from ffcx.options import Options

suffixes = (".h", ".cpp")

# Type of the geometry in kernels that are templates over the scalar type
_real_t = """// Real type of a scalar type, which is T itself if T is real
template <typename T>
using ffcx_real_t = decltype(std::real(T()));"""

# std::conj of a real number is complex, so select on the type at compile time
_conj = """// Complex conjugate, which is x itself if x is real
template <typename T>
constexpr T ffcx_conj(T x)
{
  if constexpr (std::is_floating_point_v<T>)
    return x;
  else
    return std::conj(x);
}"""


def _guard(name: str, definition: str) -> str:
    """Guard a definition, as several generated files can be in one translation unit."""
    macro = name.upper()
    return f"\n\n#ifndef {macro}\n#define {macro}\n{definition}\n#endif"


def generator(options: Options, kernels: Sequence[str]) -> tuple[tuple[str, str], tuple[str, str]]:
    """Generate UFCx code for file output."""

    def used(name: str) -> bool:
        return any(name in kernel for kernel in kernels)

    cmath = ["cmath"] if any(used(f"{name}(") for name in cmath_functions) else []
    cstddef = ["cstddef"] if used("std::byte") else []
    complex_: list[str] = []
    type_traits: list[str] = []
    preamble = ""
    if np.issubdtype(options["scalar_type"], np.complexfloating):
        # Named complex kernels are declared in terms of std::complex
        complex_ = ["complex"]
        # Kernels for complex scalars are templates
        preamble = _guard("ffcx_real_t", _real_t)
        if used("ffcx_conj"):
            type_traits = ["type_traits"]
            preamble += _guard("ffcx_conj", _conj)
    # <cstdlib> has std::abs and NULL
    c_includes = [*cmath, *complex_, *cstddef, "cstdlib", *type_traits, "ufcx.h"]
    return file.generate(options, complex_, c_includes, preamble)
