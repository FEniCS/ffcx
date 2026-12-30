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

# Functions in and not in std::. Searching for the common prefix is much
# faster than for the full names, and kernels can be megabytes of tables.
_std_names = [f.removeprefix("std::") for f in cmath_functions if f.startswith("std::")]
_other_names = [f for f in cmath_functions if not f.startswith("std::")]
_std_call = re.compile(rf"std::(?:{'|'.join(sorted(_std_names))})\(")

# Type of the geometry in kernels that are templates over the scalar type
_real_t = """// Real type of a scalar type, which is T itself if T is real
template <typename T>
using ffcx_real_t = decltype(std::real(T()));"""

# Functions that are defined in the files that use them
_helpers = {
    # std::conj of a real number is complex, so select on the type at compile
    # time
    "ffcx_conj": """// Complex conjugate, which is x itself if x is real
template <typename T>
constexpr T ffcx_conj(T x)
{
  if constexpr (std::is_floating_point_v<T>)
    return x;
  else
    return std::conj(x);
}""",
    # Compilers can generate slower code for operations on std::complex than
    # for the same operations on its real and imaginary parts
    "ffcx_add": """// Add b to a, by real and imaginary parts if complex
template <typename T>
constexpr void ffcx_add(T& a, const T& b)
{
  if constexpr (std::is_floating_point_v<T>)
    a += b;
  else
    a = T(std::real(a) + std::real(b), std::imag(a) + std::imag(b));
}""",
    "ffcx_copy": """// Copy of x, by real and imaginary parts if complex
template <typename T>
constexpr T ffcx_copy(const T& x)
{
  if constexpr (std::is_floating_point_v<T>)
    return x;
  else
    return T(std::real(x), std::imag(x));
}""",
}


def _guard(name: str, definition: str) -> str:
    """Guard a definition, as several generated files can be in one translation unit."""
    macro = name.upper()
    return f"\n\n#ifndef {macro}\n#define {macro}\n{definition}\n#endif"


def _calls_cmath(kernel: str) -> bool:
    """Whether a kernel calls a function from <cmath>."""
    return bool(_std_call.search(kernel)) or any(f"{name}(" in kernel for name in _other_names)


def generator(options: Options, kernels: Sequence[str]) -> tuple[tuple[str, str], tuple[str, str]]:
    """Generate UFCx code for file output."""
    cmath = ["cmath"] if any(_calls_cmath(kernel) for kernel in kernels) else []
    # Named complex kernels are declared in terms of std::complex
    complex_ = ["complex"] if np.issubdtype(options["scalar_type"], np.complexfloating) else []
    helpers = [
        _guard(name, definition)
        for name, definition in _helpers.items()
        if any(name in kernel for kernel in kernels)
    ]
    type_traits = ["type_traits"] if helpers else []
    cstddef = ["cstddef"] if any("std::byte" in kernel for kernel in kernels) else []
    # <cstdlib> has std::abs and NULL
    c_includes = [*cmath, *complex_, *cstddef, "cstdlib", *type_traits, "ufcx.h"]
    # Kernels for complex scalars are templates
    preamble = "".join([_guard("ffcx_real_t", _real_t), *helpers] if complex_ else helpers)
    return file.generate(options, complex_, c_includes, preamble)
