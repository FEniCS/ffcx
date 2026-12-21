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
import numpy as np
from numpy import typing as npt

from ffcx.codegeneration.backend import FFCXBackend
from ffcx.codegeneration.C import integral_template as ufcx_integrals
from ffcx.codegeneration.C.formatter import Formatter
from ffcx.codegeneration.integral_generator import IntegralGenerator
from ffcx.codegeneration.utils import dtype_to_c_type, dtype_to_scalar_dtype
from ffcx.ir.representation import IntegralIR

logger = logging.getLogger("ffcx")


def generator(
    ir: IntegralIR, domain: basix.CellType, options: dict[str, int | float | npt.DTypeLike]
) -> tuple[str, str]:
    """Generate C code for an integral.

    Args:
        ir: IR of the integral
        domain: basix cell type
        options: dict of kernel generation options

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
    np_scalar_type = np.dtype(options["scalar_type"]).name  # type: ignore

    # Format declaration
    kernel_declaration = (
        f"extern ufcx_tabulate_tensor_{np_scalar_type} {kernel_name};"
        if ir.kernel_name is not None
        else ""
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
    format = Formatter(options["scalar_type"])  # type: ignore
    body = textwrap.indent(format(parts), "  ")

    if ir.is_sub_kernel:
        # Called by name from the kernels that hold the proxy coefficient,
        # which are generated after it in the same file, so nothing is declared.
        return "", ufcx_integrals.sub_kernel.format(
            factory_name=factory_name,
            scalar_type=dtype_to_c_type(options["scalar_type"]),  # type: ignore
            geom_type=dtype_to_c_type(dtype_to_scalar_dtype(options["scalar_type"])),  # type: ignore
            tabulate_tensor=body,
        )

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

    code["tabulate_tensor"] = body

    code["tabulate_tensor_float32"] = ".tabulate_tensor_float32 = NULL,"
    code["tabulate_tensor_float64"] = ".tabulate_tensor_float64 = NULL,"
    # The complex members only exist when the compiler supports C99
    # complex numbers, so the generated code guards them the same way
    # ufcx.h declares them. The guard is evaluated where the code is
    # compiled, which need not be where it was generated.
    code["tabulate_tensor_complex64"] = ".tabulate_tensor_complex64 = NULL,"
    code["tabulate_tensor_complex128"] = ".tabulate_tensor_complex128 = NULL,"
    code[f"tabulate_tensor_{np_scalar_type}"] = (
        f".tabulate_tensor_{np_scalar_type} = {kernel_name},"
    )

    if kernel_name == hashed_kernel_name:
        kernel_alias = ""
    else:
        scalar_type = dtype_to_c_type(options["scalar_type"])  # type: ignore
        geom_type = dtype_to_c_type(dtype_to_scalar_dtype(options["scalar_type"]))  # type: ignore
        kernel_alias = f"""void {hashed_kernel_name}({scalar_type}* restrict A,
                                    const {scalar_type}* restrict w,
                                    const {scalar_type}* restrict c,
                                    const {geom_type}* restrict coordinate_dofs,
                                    const int* restrict entity_local_index,
                                    const uint8_t* restrict quadrature_permutation,
                                    void* custom_data)
{{
  {kernel_name}(A, w, c, coordinate_dofs, entity_local_index,
                quadrature_permutation, custom_data);
}}"""

    assert ir.expression.coordinate_element_hash is not None
    implementation = ufcx_integrals.factory.format(
        factory_name=factory_name,
        enabled_coefficients=code["enabled_coefficients"],
        enabled_coefficients_init=code["enabled_coefficients_init"],
        tabulate_tensor=code["tabulate_tensor"],
        needs_facet_permutations="true" if ir.expression.needs_facet_permutations else "false",
        scalar_type=dtype_to_c_type(options["scalar_type"]),  # type: ignore
        geom_type=dtype_to_c_type(dtype_to_scalar_dtype(options["scalar_type"])),  # type: ignore
        coordinate_element_hash=f"UINT64_C({ir.expression.coordinate_element_hash})",
        tabulate_tensor_float32=code["tabulate_tensor_float32"],
        tabulate_tensor_float64=code["tabulate_tensor_float64"],
        tabulate_tensor_complex64=code["tabulate_tensor_complex64"],
        tabulate_tensor_complex128=code["tabulate_tensor_complex128"],
        kernel_alias=kernel_alias,
        kernel_name=kernel_name,
        domain=int(domain),
    )

    # TODO: Check that no keys are redundant or have been missed (ref. numba/integrals.py)
    # assert set(d.keys()) == template_keys(ufcx_integrals.factory)

    return declaration, implementation
