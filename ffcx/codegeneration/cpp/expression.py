# Copyright (C) 2026 Garth N. Wells
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Generate UFCx code for an expression."""

from ffcx.codegeneration.C import expression
from ffcx.codegeneration.cpp.formatter import Formatter
from ffcx.ir.representation import ExpressionIR
from ffcx.options import Options


def generator(ir: ExpressionIR, options: Options) -> tuple[str, str]:
    """Generate C++ code for an expression."""
    return expression.generator(ir, options, Formatter)
