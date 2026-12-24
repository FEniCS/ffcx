# Copyright (C) 2019 Michal Habera
#
# This file is part of FFCx.(https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Generate UFCx code for an expression."""

from __future__ import annotations

import logging
import textwrap

import numpy as np

from ffcx.codegeneration.backend import FFCXBackend
from ffcx.codegeneration.C import expression_template
from ffcx.codegeneration.C.formatter import Formatter
from ffcx.codegeneration.common import template_keys
from ffcx.codegeneration.expression_generator import ExpressionGenerator
from ffcx.ir.representation import ExpressionIR
from ffcx.options import Options

logger = logging.getLogger("ffcx")


def generator(
    ir: ExpressionIR, options: Options, formatter: type[Formatter] = Formatter
) -> tuple[str, str]:
    """Generate UFCx code for an expression.

    Args:
        ir: IR of the expression
        options: dict of kernel generation options
        formatter: Formatter for the C dialect to generate

    Returns:
        Tuple of declaration (header) and implementation (source) strings.
    """
    logger.info("Generating code for expression:")
    assert len(ir.expression.integrand) == 1, "Expressions only support single quadrature rule"
    points = next(iter(ir.expression.integrand))[1].points
    logger.info(f"--- points: {points}")
    factory_name = ir.expression.name
    logger.info(f"--- name: {factory_name}")

    # Format declaration
    declaration = expression_template.declaration.format(
        factory_name=factory_name, name_from_uflfile=ir.name_from_uflfile
    )

    backend = FFCXBackend(ir, options)
    eg = ExpressionGenerator(ir, backend)

    d: dict[str, str | int] = {}
    d["name_from_uflfile"] = ir.name_from_uflfile
    d["factory_name"] = factory_name
    parts = eg.generate()

    scalar_type = options["scalar_type"]
    format = formatter(scalar_type)
    d["tabulate_expression"] = textwrap.indent(format(parts), "  ")
    d["scalar_type"] = format.scalar_name
    d["geom_type"] = format.real_name

    if ir.is_sub_kernel:
        # Called by name from the kernels that hold the proxy coefficient,
        # which are generated after it in the same file, so nothing is declared.
        d = {key: d[key] for key in template_keys(expression_template.sub_kernel)}
        return "", expression_template.sub_kernel.format_map(d)

    if len(ir.original_coefficient_positions) > 0:
        d["original_coefficient_positions"] = f"original_coefficient_positions_{factory_name}"
        values = ", ".join(str(i) for i in ir.original_coefficient_positions)
        sizes = len(ir.original_coefficient_positions)
        d["original_coefficient_positions_init"] = (
            f"static int original_coefficient_positions_{factory_name}[{sizes}] = {{{values}}};"
        )
    else:
        d["original_coefficient_positions"] = "NULL"
        d["original_coefficient_positions_init"] = ""

    if points.size > 0:
        values = ", ".join(str(p) for p in points.flatten())
        sizes = points.size
        d["points_init"] = f"static double points_{factory_name}[{sizes}] = {{{values}}};"
        d["points"] = f"points_{factory_name}"
    else:
        # An entity with topological dimension 0 (vertex) has a reference point with
        # 0 components. A zero-length array is not VALID C, and MSVC rejects it.
        d["points_init"] = ""
        d["points"] = "NULL"

    if len(ir.expression.shape) > 0:
        values = ", ".join(str(i) for i in ir.expression.shape)
        sizes = len(ir.expression.shape)
        d["value_shape_init"] = f"static int value_shape_{factory_name}[{sizes}] = {{{values}}};"
        d["value_shape"] = f"value_shape_{factory_name}"
    else:
        d["value_shape_init"] = ""
        d["value_shape"] = "NULL"
    d["num_components"] = len(ir.expression.shape)
    d["num_coefficients"] = len(ir.expression.coefficient_numbering)
    d["num_constants"] = len(ir.constant_names)
    d["num_points"] = points.shape[0]
    d["entity_dimension"] = points.shape[1]
    for name in ("float32", "float64", "complex64", "complex128"):
        d[f"tabulate_tensor_{name}"] = "NULL"
    d[f"tabulate_tensor_{np.dtype(scalar_type).name}"] = format.kernel_pointer(
        f"tabulate_tensor_{factory_name}"
    )

    d["rank"] = len(ir.expression.tensor_shape)

    if len(ir.coefficient_names) > 0:
        values = ", ".join(f'"{name}"' for name in ir.coefficient_names)
        sizes = len(ir.coefficient_names)
        d["coefficient_names_init"] = (
            f"static const char* coefficient_names_{factory_name}[{sizes}] = {{{values}}};"
        )
        d["coefficient_names"] = f"coefficient_names_{factory_name}"
    else:
        d["coefficient_names_init"] = ""
        d["coefficient_names"] = "NULL"

    if len(ir.constant_names) > 0:
        values = ", ".join(f'"{name}"' for name in ir.constant_names)
        sizes = len(ir.constant_names)
        d["constant_names_init"] = (
            f"static const char* constant_names_{factory_name}[{sizes}] = {{{values}}};"
        )
        d["constant_names"] = f"constant_names_{factory_name}"
    else:
        d["constant_names_init"] = ""
        d["constant_names"] = "NULL"

    d["coordinate_element_hash"] = f"UINT64_C({ir.expression.coordinate_element_hash})"

    # Format implementation code
    assert set(d.keys()) == template_keys(expression_template.factory)
    implementation = expression_template.factory.format_map(d)

    return declaration, implementation
