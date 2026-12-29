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


def generator(options: Options, kernels: Sequence[str]) -> tuple[tuple[str, str], tuple[str, str]]:
    """Generate UFCx code for file output."""
    cmath = ["cmath"] if any(_cmath_call.search(kernel) for kernel in kernels) else []
    # Named complex kernels are declared in terms of std::complex
    complex_ = ["complex"] if np.issubdtype(options["scalar_type"], np.complexfloating) else []
    # <cstdlib> has std::abs and NULL
    return file.generate(options, complex_, [*cmath, *complex_, "cstdlib", "ufcx.h"])
