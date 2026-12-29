# Copyright (C) 2015-2026 Martin Sandve Alnæs, Michal Habera, Igor Baratta,
# Garth N. Wells
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Generate UFCx code for an integral."""

import logging
import textwrap

import basix

from ffcx.codegeneration.backend import FFCXBackend
from ffcx.codegeneration.C import integral_template as ufcx_integrals
from ffcx.codegeneration.C.formatter import Formatter
from ffcx.codegeneration.common import has_complex_literal
from ffcx.codegeneration.integral_generator import IntegralGenerator
from ffcx.ir.representation import IntegralIR
from ffcx.options import Options

logger = logging.getLogger("ffcx")


def generator(
    ir: IntegralIR,
    domain: basix.CellType,
    options: Options,
    formatter: type[Formatter] = Formatter,
) -> tuple[str, str]:
    """Generate C code for an integral.

    Args:
        ir: IR of the integral
        domain: basix cell type
        options: dict of kernel generation options
        formatter: Formatter for the C dialect to generate

    Returns:
        Tuple of declaration (header) and implementation (source) strings.

    """
    logger.info("Generating code for integral:")
    logger.info(f"--- type: {ir.expression.integral_type}")
    logger.info(f"--- name: {ir.expression.name}")

    factory_name = f"{ir.expression.name}_{domain.name}"
    hashed_kernel_name = f"tabulate_tensor_{factory_name}"
    if ir.kernel_name is None:
        kernel_name = hashed_kernel_name
    elif ir.kernel_name_is_explicit:
        kernel_name = ir.kernel_name
    else:
        kernel_name = f"tabulate_tensor_{ir.kernel_name}_{domain.name}"
    format = formatter(options["scalar_type"])

    # Format declaration
    kernel_declaration = (
        format.kernel_declaration(kernel_name) if ir.kernel_name is not None else ""
    )
    declaration = ufcx_integrals.declaration.format(
        factory_name=factory_name, kernel_declaration=kernel_declaration
    )

    # Create FFCx backend
    backend = FFCXBackend(ir, options)

    # Configure kernel generator
    ig = IntegralGenerator(ir, backend)

    # Generate code ast for the tabulate_tensor body
    parts = ig.generate(domain)

    # Format code as string
    body = textwrap.indent(format(parts), "  ")

    # Generate generic FFCx code snippets and add specific parts
    code = {}

    if len(ir.enabled_coefficients) > 0:
        values = ", ".join("1" if i else "0" for i in ir.enabled_coefficients)
        sizes = len(ir.enabled_coefficients)
        code["enabled_coefficients_init"] = (
            f"bool enabled_coefficients_{ir.expression.name}_{domain.name}[{sizes}] = {{{values}}};"
        )
        code["enabled_coefficients"] = f"enabled_coefficients_{ir.expression.name}_{domain.name}"
    else:
        code["enabled_coefficients_init"] = ""
        code["enabled_coefficients"] = "NULL"

    scalar_type, geom_type = format.interface_scalar_name, format.interface_real_name
    # A template cannot have the C interface of a named kernel, which calls
    # it instead
    definition_name, alias_name = kernel_name, hashed_kernel_name
    if format.is_template:
        definition_name, alias_name = alias_name, definition_name
    kernel = ufcx_integrals.kernel.format(
        kernel_name=definition_name,
        scalar_type=format.scalar_name,
        geom_type=format.real_name,
        tabulate_tensor=body,
    )
    if definition_name == alias_name:
        kernel_alias = ""
    else:
        kernel_alias = f"""void {alias_name}({scalar_type}* restrict A,
                                    const {scalar_type}* restrict w,
                                    const {scalar_type}* restrict c,
                                    const {geom_type}* restrict coordinate_dofs,
                                    const int* restrict entity_local_index,
                                    const uint8_t* restrict quadrature_permutation,
                                    void* custom_data)
{{
  {definition_name}(A, w, c, coordinate_dofs, entity_local_index,
                quadrature_permutation, custom_data);
}}"""

    assert ir.expression.coordinate_element_hash is not None
    implementation = ufcx_integrals.factory.format(
        factory_name=factory_name,
        enabled_coefficients=code["enabled_coefficients"],
        enabled_coefficients_init=code["enabled_coefficients_init"],
        kernel=format.kernel_definition(kernel),
        needs_facet_permutations="true" if ir.expression.needs_facet_permutations else "false",
        coordinate_element_hash=f"UINT64_C({ir.expression.coordinate_element_hash})",
        **format.kernel_pointers(definition_name, has_complex_literal(ir)),
        kernel_alias=kernel_alias,
        domain=int(domain),
    )

    # TODO: Check that no keys are redundant or have been missed (ref. numba/integrals.py)
    # assert set(d.keys()) == template_keys(ufcx_integrals.factory)

    return declaration, implementation
