"""Generation of C++ code.

The generated code has the C interface of ``ufcx.h``, and differs from
that of the C backend only where C++ does. The C templates and generators
are therefore shared.
"""

from typing import TYPE_CHECKING

from ffcx.codegeneration import interface
from ffcx.codegeneration.C import form
from ffcx.codegeneration.cpp import expression, file, integral

from .formatter import Formatter

__all__ = [
    "Formatter",
    "expression",
    "file",
    "form",
    "integral",
]

if TYPE_CHECKING:
    # ensure protocol compliance
    import numpy as np

    _formatter: interface.Formatter = Formatter(np.float64)
    _expression: interface.expression_generator = expression.generator
    _file: interface.file_generator = file.generator
    _form: interface.form_generator = form.generator
    _integral: interface.integral_generator = integral.generator
