# Copyright (C) 2009-2018 Anders Logg, Martin Sandve Alnæs and Garth N. Wells
#
# This file is part of FFCx.(https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
#
# Note: Most of the code in this file is a direct translation from the
# old implementation in FFC
"""Generate a file."""

import logging
import pprint
import textwrap
from collections.abc import Sequence

import numpy as np

from ffcx import __version__ as FFCX_VERSION
from ffcx.codegeneration import __version__ as UFC_VERSION
from ffcx.codegeneration.C import file_template
from ffcx.options import Options

suffixes = (".h", ".c")

logger = logging.getLogger("ffcx")


def generator(options: Options, kernels: Sequence[str]) -> tuple[tuple[str, str], tuple[str, str]]:
    """Generate UFCx code for file output."""
    is_complex = np.issubdtype(options["scalar_type"], np.complexfloating)
    c_includes = ["math.h", "stdalign.h", "stdlib.h", "string.h", "ufcx.h"]
    return generate(options, [], c_includes + (["complex.h"] if is_complex else []))


def generate(
    options: Options, h_includes: list[str], c_includes: list[str], preamble: str = ""
) -> tuple[tuple[str, str], tuple[str, str]]:
    """Generate UFCx code for file output, with the given includes.

    Args:
        options: Options to record in the generated files.
        h_includes: Headers for the declarations, in addition to ``ufcx.h``.
        c_includes: Headers for the implementation.
        preamble: Code to place after the headers of the implementation.

    Returns:
        Code before and after the generated objects, each a tuple of
        declaration (header) and implementation (source) strings.
    """
    logger.info("Generating code for file")

    # Attributes
    d = {"ffcx_version": FFCX_VERSION, "ufcx_version": UFC_VERSION}
    d["options"] = textwrap.indent(pprint.pformat(options), "//  ")
    d["extra_h_includes"] = "".join(f"#include <{header}>\n" for header in h_includes)
    d["c_includes"] = "\n".join(f"#include <{header}>" for header in c_includes) + preamble

    # Format declaration code
    code_pre = (
        file_template.declaration_pre.format_map(d),
        file_template.implementation_pre.format_map(d),
    )

    # Format implementation code
    code_post = (
        file_template.declaration_post.format_map(d),
        file_template.implementation_post.format_map(d),
    )

    return code_pre, code_post
