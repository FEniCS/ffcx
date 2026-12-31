# Copyright (C) 2026 Garth N. Wells
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Generate UFCx code for an integral."""

import basix

from ffcx.codegeneration.C import integral
from ffcx.codegeneration.cpp.formatter import Formatter
from ffcx.ir.representation import IntegralIR
from ffcx.options import Options


def generator(ir: IntegralIR, domain: basix.CellType, options: Options) -> tuple[str, str]:
    """Generate C++ code for an integral."""
    return integral.generator(ir, domain, options, Formatter)
