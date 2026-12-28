# Copyright (C) 2026 Garth N. Wells
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Generate a file."""

import numpy as np

from ffcx.codegeneration.C import file
from ffcx.options import Options

suffixes = (".h", ".cpp")


def generator(options: Options) -> tuple[tuple[str, str], tuple[str, str]]:
    """Generate UFCx code for file output."""
    # Named complex kernels are declared in terms of std::complex
    complex_ = ["complex"] if np.issubdtype(options["scalar_type"], np.complexfloating) else []
    # <cmath> has the Bessel functions, and <cstdlib> has std::abs and NULL
    return file.generate(options, complex_, ["cmath", *complex_, "cstdlib", "ufcx.h"])
