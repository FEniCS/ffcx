# Copyright (C) 2007-2026 Anders Logg, Martin Alnaes, Kristian B. Oelgaard,
#                         Michal Habera, Jørgen S. Dokken, Paul T. Kühner, and others
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Compiler stage 1: Analysis.

This module implements the analysis/preprocessing of variational forms,
including automatic selection of elements, degrees and form
representation type.
"""

from __future__ import annotations

import functools
import itertools
import logging
import typing
from functools import singledispatchmethod

if typing.TYPE_CHECKING:
    from ufl.algorithms.formdata import FormData

import basix.ufl
import numpy as np
import numpy.typing as npt
import ufl.algorithms
from ufl.algorithms.apply_derivatives import apply_derivatives
from ufl.algorithms.apply_geometry_lowering import apply_geometry_lowering
from ufl.algorithms.renumbering import renumber_indices
from ufl.corealg.dag_traverser import DAGTraverser
from ufl.corealg.traversal import unique_pre_traversal
from ufl.utils.sorting import sorted_by_count

logger = logging.getLogger("ffcx")


#: An expression after processing, with its evaluation points and the
#: expression it was processed from
ProcessedExpression = tuple[ufl.core.expr.Expr, npt.NDArray[np.floating], ufl.core.expr.Expr]


class SubKernel(typing.NamedTuple):
    """A kernel called by the kernels that hold what it builds.

    It builds the degrees of freedom of a proxy coefficient, or the table of
    an interpolation built for each cell. An interpolation is compiled as an
    expression kernel, evaluated at the interpolation points of its target
    element, and an integral as the cell kernel of its linear form. Exactly
    one of `expression` and `form_data` is set.
    """

    #: What the sub-kernel builds: the degrees of freedom of a proxy
    #: coefficient, or the table of an interpolation built for each cell
    target: ProxyCoefficient | ufl.Interpolate
    #: The processed expression, its evaluation points and the expression on
    #: the reference cell it was processed from, of an interpolation
    expression: ProcessedExpression | None = None
    #: The form data of the linear form whose vector is the degrees of freedom,
    #: of an integral
    form_data: FormData | None = None


class UFLData(typing.NamedTuple):
    """UFL data."""

    #: FormData objects
    form_data: tuple[FormData, ...]
    #: Unique elements across all forms and expressions
    unique_elements: list[basix.ufl._ElementBase]
    #: Mapping to unique numbers for all elements
    element_numbers: dict[basix.ufl._ElementBase, int]
    #: Unique coordinate elements across all forms and expressions
    unique_coordinate_elements: list[basix.ufl._ElementBase]
    #: The expressions asked for, after post-processing, with evaluation
    #: points and original expression
    expressions: list[ProcessedExpression]
    #: The sub-kernels of the proxy coefficients of the forms and expressions,
    #: and of the interpolations whose table is built for each cell, each
    #: ahead of the kernels that call it
    sub_kernels: list[SubKernel]


def sub_kernel_targets(
    expressions: typing.Iterable[ufl.core.expr.Expr],
) -> list[ProxyCoefficient | ufl.Interpolate]:
    """Collect what needs a sub-kernel called in the kernel of some expressions.

    A proxy coefficient always needs one: its degrees of freedom are built per
    cell by evaluating the interpolated expression, or by assembling the
    integrated form. An interpolation that survived into the expressions, which
    is one holding an argument, needs one too, unless its expression is the
    argument itself and the table is known at compile time. Whatever is nested
    in the expression of such an interpolation is evaluated by its kernel, so it
    needs none here.

    Args:
        expressions: Processed expressions, such as the integrands of a form.

    Returns:
        The proxy coefficients, ordered by count, followed by the interpolations
        whose table is built for each cell, in the order they are met.
    """
    proxies: set[ProxyCoefficient] = set()
    tables: list[ufl.Interpolate] = []
    # `unique_pre_traversal`, not descending into an interpolation whose table
    # is built for each cell
    visited: set[ufl.core.expr.Expr] = set()
    lifo = [expression for expression in expressions if expression not in visited]
    visited.update(lifo)
    while lifo:
        node = lifo.pop()
        if isinstance(node, ProxyCoefficient):
            proxies.add(node)
        elif isinstance(node, ufl.Interpolate) and interpolation_has_runtime_table(node):
            tables.append(node)
            continue
        for operand in node.ufl_operands:
            if operand not in visited:
                lifo.append(operand)
                visited.add(operand)
    collected: list[ProxyCoefficient | ufl.Interpolate] = list(sorted_by_count(proxies))
    collected.extend(tables)
    return collected


def integral_sub_kernel_targets(
    itg_data: ufl.algorithms.domain_analysis.IntegralData,
) -> list[ProxyCoefficient | ufl.Interpolate]:
    """Collect what needs a sub-kernel called in an integral.

    See `sub_kernel_targets`. The proxy coefficients come first, ordered by
    count, which is also the order they are numbered in within the kernel.

    Args:
        itg_data: The integral data of a form analysed by `_analyze_form`,
            whose integrands hold the proxy coefficients.
    """
    return sub_kernel_targets(integral.integrand() for integral in itg_data.integrals)


def required_coefficients(expression: ufl.core.expr.Expr | ufl.Form) -> list[ufl.Coefficient]:
    """Get the coefficients that evaluating an expression, or a form, reads, sorted by count.

    A proxy coefficient is built from the coefficients of the expression it
    interpolates or the form it integrates, so it stands for those rather than
    for itself.

    Args:
        expression: An expression or a form.
    """
    coefficients: set[ufl.Coefficient] = set()
    for coefficient in ufl.algorithms.extract_coefficients(expression):
        if isinstance(coefficient, ProxyCoefficient):
            coefficients.update(required_coefficients(coefficient.source))
        else:
            coefficients.add(coefficient)
    return typing.cast(list[ufl.Coefficient], sorted_by_count(coefficients))


def required_constants(expression: ufl.core.expr.Expr | ufl.Form) -> list[ufl.Constant]:
    """Get the constants that evaluating an expression, or a form, reads, sorted by count.

    Args:
        expression: An expression or a form.
    """
    constants = set(ufl.algorithms.analysis.extract_constants(expression))
    for coefficient in ufl.algorithms.extract_coefficients(expression):
        if isinstance(coefficient, ProxyCoefficient):
            constants.update(required_constants(coefficient.source))
    return typing.cast(list[ufl.Constant], sorted_by_count(constants))


def _sub_kernel_source(
    target: ProxyCoefficient | ufl.Interpolate,
) -> ufl.core.expr.Expr | ufl.Form:
    """Get what the sub-kernel of a proxy coefficient or an interpolation reads.

    Args:
        target: A `ProxyCoefficient`, or a `ufl.Interpolate` whose table is
            built for each cell.

    Returns:
        The interpolated expression, or the form that a proxy coefficient of
        an integral integrates.
    """
    if isinstance(target, ProxyCoefficient):
        return target.source
    return interpolated_expression(target)


def sub_kernel_coefficients(target: ProxyCoefficient | ufl.Interpolate) -> list[ufl.Coefficient]:
    """Get the coefficients that the sub-kernel of a proxy coefficient or an interpolation reads.

    They are passed to the kernel in this order. They are taken from the
    expression or form as given rather than as compiled, which may have lost
    some, so that two proxies that differ only in their coefficients share one
    kernel.

    Args:
        target: A `ProxyCoefficient`, or a `ufl.Interpolate` whose table is
            built for each cell.
    """
    return required_coefficients(_sub_kernel_source(target))


def sub_kernel_constants(target: ProxyCoefficient | ufl.Interpolate) -> list[ufl.Constant]:
    """Get the constants that the sub-kernel of a proxy coefficient or an interpolation reads.

    They are passed to the kernel in this order, see `sub_kernel_coefficients`.

    Args:
        target: See `sub_kernel_coefficients`.
    """
    return required_constants(_sub_kernel_source(target))


def interpolated_expression(
    interpolation: ProxyCoefficient | ufl.Interpolate,
) -> ufl.core.expr.Expr:
    """Get the expression that an interpolation or proxy coefficient evaluates.

    Args:
        interpolation: A `ProxyCoefficient` or a `ufl.Interpolate`.
    """
    if isinstance(interpolation, ProxyCoefficient):
        return interpolation.operand
    (operand,) = interpolation.ufl_operands
    return operand


def interpolation_arguments(
    interpolation: ProxyCoefficient | ufl.Interpolate,
) -> tuple[ufl.Argument, ...]:
    """Get the arguments that an interpolated expression is linear in, by number.

    Args:
        interpolation: A `ProxyCoefficient` or a `ufl.Interpolate`.
    """
    arguments = ufl.algorithms.extract_arguments(interpolated_expression(interpolation))
    return tuple(sorted(arguments, key=lambda argument: argument.number()))


def interpolated_argument(interpolation: ufl.Interpolate) -> ufl.Argument | None:
    """Get the argument that an analysed interpolation maps directly, if it maps one.

    The analysis rewrites the operand of each interpolation of an argument
    itself into the argument's reference value, see `_classify_interpolation`,
    so after it this is an exact comparison.

    Args:
        interpolation: A `ufl.Interpolate`, from an analysed form or expression.

    Returns:
        The argument, or None if the operand is not its reference value.
    """
    arguments = interpolation_arguments(interpolation)
    if len(arguments) != 1:
        return None
    (argument,) = arguments
    if interpolated_expression(interpolation) != ufl.classes.ReferenceValue(argument):
        return None
    return argument


class _Processing(typing.NamedTuple):
    """How an expression holding interpolations has been processed.

    An interpolation in it is classified against an interpolation of the
    argument itself processed the same way, see `_processed_argument`.
    """

    #: As the integrand of a form, by `_compute_form_data`, rather than as an
    #: expression, by `_process_expression`
    form: bool
    #: For a complex scalar type
    complex_mode: bool
    #: With Jacobian products cancelled, which only applies to a form
    do_cancel_jacobian_products: bool = False


@functools.lru_cache(maxsize=128)
def _processed_argument(
    space: ufl.FunctionSpace, part: int | None, target: ufl.FunctionSpace, processing: _Processing
) -> tuple[ufl.Argument, ufl.core.expr.Expr]:
    """Get what interpolating an argument itself is processed into.

    The interpolation of an argument into the target space is processed the
    way that `processing` describes, so that it carries what UFL makes of it:
    the pull backs mapping it onto the reference cell of the target element,
    their lowered geometry and, if enabled, cancelled Jacobian products.

    Args:
        space: The space of the argument.
        part: The part of the argument.
        target: The space interpolated into.
        processing: How to process the interpolation.

    Returns:
        The argument it is built with, and the operand of the processed
        interpolation, with its indices renumbered.
    """
    # Numbered 1, which a form may hold on its own and unconjugated in
    # complex mode.
    argument = ufl.Argument(space, 1, part)
    interpolation = ufl.Interpolate(argument, target)
    if processing.form:
        shape = interpolation.ufl_shape
        components = itertools.product(*(range(n) for n in shape))
        integrand = sum(interpolation[c] for c in components) if shape else interpolation
        # Restrictions are applied to an interpolation rather than into its
        # operand, and the scaling to the integrand, so a cell integral
        # processes it as an integral of any type does.
        form_data = _compute_form_data(
            integrand * ufl.Measure("dx", domain=target.ufl_domain()),
            processing.complex_mode,
            processing.do_cancel_jacobian_products,
        )
        expressions = [
            integral.integrand()
            for integral_data in form_data.integral_data
            for integral in integral_data.integrals
        ]
    else:
        expressions = [_process_expression(interpolation, processing.complex_mode)]
    (processed,) = {
        node
        for expression in expressions
        for node in unique_pre_traversal(expression)
        if isinstance(node, ufl.Interpolate)
    }
    return argument, renumber_indices(interpolated_expression(processed))


def _classify_interpolation(
    interpolation: ufl.Interpolate, processing: _Processing | None
) -> ufl.Argument | None:
    """Get the argument that a processed interpolation maps directly, if it maps one.

    After processing, the operand of an interpolation of an argument itself is
    the argument mapped by its own pull back and the inverse of the target
    element's, with the geometry lowered, so it is compared against an
    interpolation of the argument processed the same way. Cancelling Jacobian
    products in a form reduces it to the argument's reference value when the
    two pull backs are the same, which is compared against directly.

    Args:
        interpolation: A `ufl.Interpolate` from a processed expression.
        processing: How the expression has been processed, or None if its
            interpolations have already been classified.
    """
    argument = interpolated_argument(interpolation)
    if argument is not None or processing is None:
        return argument
    arguments = interpolation_arguments(interpolation)
    if len(arguments) != 1:
        return None
    (argument,) = arguments
    source = argument.ufl_function_space()
    target = interpolation_target_space(interpolation)
    # The table of an argument itself maps between the reference elements,
    # which needs them on the same cells and with the same value shape. Only
    # then can the interpolation of the argument be built to compare against.
    if source.ufl_domain() != target.ufl_domain() or source.value_shape != target.value_shape:
        return None
    built, processed = _processed_argument(source, argument.part(), target, processing)
    operand = renumber_indices(interpolated_expression(interpolation))
    return argument if operand == ufl.replace(processed, {built: argument}) else None


def interpolation_has_runtime_table(interpolation: ufl.Interpolate) -> bool:
    """Whether an interpolation's element table has to be built for each cell.

    Interpolating an argument itself is a fixed map between the reference
    elements, so the table is known at compile time. Interpolating an expression
    that is merely linear in the argument, as differentiating a non-linear
    interpolated expression produces, brings in coefficients, so the table
    depends on the cell.

    Args:
        interpolation: A `ufl.Interpolate`, from an analysed form or expression.
    """
    return interpolated_argument(interpolation) is None


def check_interpolation(interpolation: ufl.Interpolate, argument: ufl.Argument | None) -> None:
    """Check that an interpolation holding an argument can be turned into a table.

    Args:
        interpolation: A `ufl.Interpolate`.
        argument: The argument it maps directly, or None if it interpolates an
            expression merely linear in its arguments.
    """
    target = interpolation_target_space(interpolation).ufl_element()
    if argument is not None:
        # The argument's reference basis is pushed straight through the
        # interpolation, so the table is known at compile time. That needs the
        # Jacobian factors of the two pull backs to cancel and the block
        # structures to line up.
        source = argument.ufl_function_space().ufl_element()
        if source.pullback != target.pullback:
            raise NotImplementedError(
                f"Interpolation of an argument from {source.pullback} to "
                f"{target.pullback} is not supported."
            )
        if source.block_size != target.block_size:
            raise NotImplementedError(
                f"Interpolation of an argument from a block size {source.block_size} "
                f"space into a block size {target.block_size} space is not supported."
            )
    else:
        # The table has to be built for each cell from an expression kernel, see
        # `ffcx.codegeneration.integral_generator.IntegralGenerator`.
        _check_target_element(target)
        if target.pullback != ufl.pullback.identity_pullback:
            raise NotImplementedError(
                f"Interpolating an expression into a {target.pullback} space is "
                "only supported when the expression is the argument itself."
            )
        if target.block_size != target.reference_value_size:
            raise NotImplementedError(
                "Interpolating an expression into a non-blocked vector valued "
                "space is only supported when the expression is the argument itself."
            )


def _check_target_element(element: ufl.AbstractFiniteElement) -> None:
    """Check that an expression can be interpolated into an element.

    The expression is evaluated at the interpolation points of the element by
    a kernel that `ffcx.codegeneration.interpolation` builds from a single
    basix element without symmetry, which a mixed, symmetric, quadrature or
    real space lacks.

    Args:
        element: The element of the target space.
    """
    if (
        not isinstance(element, (basix.ufl._BasixElement, basix.ufl._BlockedElement))
        or element.is_symmetric
    ):
        raise NotImplementedError(
            f"Interpolating an expression into a {element} space is not supported."
        )


def check_proxy_targets(o: ufl.Form | ufl.core.expr.Expr) -> None:
    """Check that each interpolation of an expression lands in a supported space.

    Such an interpolation becomes a `ProxyCoefficient`, whose dofs are built by
    `ffcx.codegeneration.interpolation`. This is checked before UFL maps the
    interpolations onto their reference cells. An interpolation holding an
    argument is checked by `check_interpolation` once it is classified.

    Args:
        o: A form or an expression, as given.
    """
    expressions = [itg.integrand() for itg in o.integrals()] if isinstance(o, ufl.Form) else [o]
    for expression in expressions:
        for node in unique_pre_traversal(expression):
            if isinstance(node, ufl.Interpolate) and not interpolation_arguments(node):
                _check_target_element(node.ufl_element())


def interpolation_target_space(
    interpolation: ProxyCoefficient | ufl.Interpolate,
) -> ufl.FunctionSpace:
    """Get the function space that an interpolation lands in.

    Args:
        interpolation: A `ProxyCoefficient` or a `ufl.Interpolate`.
    """
    if isinstance(interpolation, ProxyCoefficient):
        return typing.cast(ufl.FunctionSpace, interpolation.ufl_function_space())
    # `ufl_function_space()` is the dual of the source space for an interpolation
    # of a test function, so build the target space from the target element. Its
    # domain is that of the dual slot, which differs from the domain of the
    # operand when interpolating into a space on a submesh.
    domain = interpolation.argument_slots()[0].ufl_function_space().ufl_domain()
    return ufl.FunctionSpace(domain, interpolation.ufl_element())


def analyze_ufl_objects(
    ufl_objects: list[
        ufl.form.Form
        | basix.ufl._ElementBase
        | ufl.Mesh
        | tuple[ufl.core.expr.Expr, npt.NDArray[np.floating]]
    ],
    scalar_type: npt.DTypeLike,
    do_cancel_jacobian_products: bool = True,
) -> UFLData:
    """Analyze ufl object(s).

    Args:
        ufl_objects: UFL objects
        scalar_type: Scalar type that should be used for the analysis
        do_cancel_jacobian_products: Whether to cancel jacobian products.

    Returns:
        A named tuple :class:`UFLData`.
    """
    logger.info(79 * "*")
    logger.info("Compiler stage 1: Analyzing UFL objects")
    logger.info(79 * "*")

    elements: list[basix.ufl._ElementBase] = []
    coordinate_elements: list[basix.ufl._ElementBase] = []

    # Group objects by types
    forms: list[ufl.form.Form] = []
    expressions: list[tuple[ufl.core.expr.Expr, npt.NDArray[np.floating]]] = []
    processed_expressions: list[ProcessedExpression] = []

    for ufl_object in ufl_objects:
        if isinstance(ufl_object, ufl.form.Form):
            forms.append(ufl_object)
        elif isinstance(ufl_object, ufl.AbstractFiniteElement):
            elements.append(ufl_object)
        elif isinstance(ufl_object, ufl.Mesh):
            coordinate_elements.append(ufl_object.ufl_coordinate_element())
        elif isinstance(ufl_object[0], ufl.core.expr.Expr):
            original_expression = ufl_object[0]
            points = np.asarray(ufl_object[1])
            expressions.append((original_expression, points))
        else:
            raise TypeError("UFL objects not recognised.")

    form_data = tuple(
        _analyze_form(form, scalar_type, do_cancel_jacobian_products) for form in forms
    )
    for data in form_data:
        elements += data.unique_sub_elements
        coordinate_elements += data.coordinate_elements

    # Each proxy coefficient, and each interpolation whose table is built for
    # each cell, has its sub-kernel compiled as a form or an expression of its
    # own. A sub-kernel is added before the kernels that call it, including
    # those of the targets nested in its own form or expression, so that it is
    # generated first.
    sub_kernels: list[SubKernel] = []
    targets_added: set[ProxyCoefficient | ufl.Interpolate] = set()

    def add_sub_kernels(targets: typing.Iterable[ProxyCoefficient | ufl.Interpolate]) -> None:
        for target in targets:
            if target in targets_added:
                continue
            targets_added.add(target)
            # A proxy coefficient is not a coefficient of the form, so its
            # element is not among those of the form data.
            element = target.ufl_element()
            assert isinstance(element, basix.ufl._ElementBase)
            elements.append(element)
            if isinstance(target, ProxyCoefficient) and not target.is_interpolation:
                # The integrand is on the reference cell already, see
                # `IntermediateCoefficientReplacer`, so the form is not pulled back.
                data = _analyze_form(
                    target.form,
                    scalar_type,
                    do_cancel_jacobian_products,
                    do_apply_function_pullbacks=False,
                )
                elements.extend(data.unique_sub_elements)
                # The kernel is passed the coefficients of the form as given,
                # whether or not it still reads them, see `sub_kernel_coefficients`.
                elements.extend(c.ufl_element() for c in required_coefficients(target.form))
                for itg_data in data.integral_data:
                    for integral in itg_data.integrals:
                        elements.extend(ufl.algorithms.extract_elements(integral.integrand()))
                    add_sub_kernels(integral_sub_kernel_targets(itg_data))
                sub_kernels.append(SubKernel(target, form_data=data))
            else:
                processed, points, mapped = _analyze_interpolation(target, scalar_type)
                elements.extend(ufl.algorithms.extract_elements(mapped))
                elements.extend(ufl.algorithms.extract_elements(processed))
                add_sub_kernels(sub_kernel_targets([processed]))
                sub_kernels.append(SubKernel(target, expression=(processed, points, mapped)))

    # The coefficients that the sub-kernels read are coefficients of the form,
    # which UFL collects from inside the interpolations and averages it processed.
    for data in form_data:
        for itg_data in data.integral_data:
            add_sub_kernels(integral_sub_kernel_targets(itg_data))

    for original_expression, points in expressions:
        processed_expression = _analyze_expression(original_expression, scalar_type)
        # Taken from the processed expression: in the original, UFL counts the
        # coargument of an interpolation that is not inside another expression
        # as a free argument, which clashes with those of nested ones.
        elements += ufl.algorithms.extract_elements(processed_expression)
        add_sub_kernels(sub_kernel_targets([processed_expression]))
        processed_expressions += [(processed_expression, points, original_expression)]

    elements += ufl.algorithms.analysis.extract_sub_elements(elements)

    # Sort elements so sub-elements come before mixed elements
    unique_elements = ufl.algorithms.sort_elements(set(elements))
    unique_coordinate_element_list = sorted(set(coordinate_elements), key=lambda x: repr(x))

    for e in unique_elements:
        assert isinstance(e, basix.ufl._ElementBase)

    # Compute dict (map) from element to index
    element_numbers = {element: i for i, element in enumerate(unique_elements)}

    return UFLData(
        form_data=form_data,
        unique_elements=unique_elements,
        element_numbers=element_numbers,
        unique_coordinate_elements=unique_coordinate_element_list,
        expressions=processed_expressions,
        sub_kernels=sub_kernels,
    )


def _analyze_interpolation(
    interpolation: ProxyCoefficient | ufl.Interpolate, scalar_type: npt.DTypeLike
) -> tuple[ufl.core.expr.Expr, npt.NDArray[np.floating], ufl.core.expr.Expr]:
    """Analyze the expression that an interpolation evaluates at interpolation points.

    Args:
        interpolation: A `ProxyCoefficient` or a `ufl.Interpolate`.
        scalar_type: The scalar type to compile for.

    Returns:
        The processed expression, the interpolation points of the target
        element, and the expression on the reference cell of the target element.
    """
    # `apply_function_pullbacks` has mapped the expression onto the reference
    # cell of the target element, which is what its dual basis evaluates, and
    # represented what it holds in reference value.
    expression = interpolated_expression(interpolation)
    processed = _analyze_expression(expression, scalar_type, do_apply_function_pullbacks=False)
    element = interpolation.ufl_element()
    assert isinstance(element, basix.ufl._ElementBase)
    return processed, element.basix_element.points, expression


def _analyze_expression(
    expression: ufl.core.expr.Expr,
    scalar_type: npt.DTypeLike,
    do_apply_function_pullbacks: bool = True,
) -> ufl.core.expr.Expr:
    """Analyzes and preprocesses expressions.

    Args:
        expression: The expression to process.
        scalar_type: The scalar type to compile for.
        do_apply_function_pullbacks: Evaluate the interpolations on the
            reference cells of their target elements, and represent the form
            arguments and coefficients in reference value. This is already done
            for the expression an interpolation interpolates, which is taken
            from a processed form or expression, and whose interpolations have
            been classified with it.
    """
    complex_mode = bool(np.issubdtype(scalar_type, np.complexfloating))
    expression = _process_expression(expression, complex_mode, do_apply_function_pullbacks)
    processing = None
    if do_apply_function_pullbacks:
        processing = _Processing(form=False, complex_mode=complex_mode)
    replacer = IntermediateCoefficientReplacer(processing)
    return typing.cast(ufl.core.expr.Expr, replacer(expression))


def _process_expression(
    expression: ufl.core.expr.Expr, complex_mode: bool, do_apply_function_pullbacks: bool = True
) -> ufl.core.expr.Expr:
    """Process an expression, as `ufl.algorithms.compute_form_data` does a form.

    Args:
        expression: The expression to process.
        complex_mode: Whether to process it for a complex scalar type.
        do_apply_function_pullbacks: See `_analyze_expression`.
    """
    preserve_geometry_types = (ufl.classes.Jacobian,)
    lowered = ufl.algorithms.apply_algebra_lowering.apply_algebra_lowering(expression)
    assert isinstance(lowered, ufl.core.expr.Expr)
    # An interpolation is linear in the expression it interpolates, so UFL
    # pushes a derivative into it.
    expression = apply_derivatives(lowered)
    if do_apply_function_pullbacks:
        check_proxy_targets(expression)
        # The same passes, in the same order, as `ufl.algorithms.compute_form_data`
        expression = ufl.algorithms.apply_function_pullbacks.apply_function_pullbacks(expression)
    expression = apply_geometry_lowering(expression, preserve_geometry_types)
    expression = apply_derivatives(expression)
    expression = apply_geometry_lowering(expression, preserve_geometry_types)
    expression = apply_derivatives(expression)

    # Remove complex nodes if scalar type is real valued
    if not complex_mode:
        expression = ufl.algorithms.remove_complex_nodes.remove_complex_nodes(expression)
    return expression


def _compute_form_data(
    form: ufl.Form,
    complex_mode: bool,
    do_cancel_jacobian_products: bool,
    do_apply_function_pullbacks: bool = True,
) -> FormData:
    """Process a form with the options FFCx compiles forms with.

    Args:
        form: The form.
        complex_mode: Whether to process it for a complex scalar type.
        do_cancel_jacobian_products: Whether to cancel Jacobian products.
        do_apply_function_pullbacks: See `_analyze_form`.
    """
    return ufl.algorithms.compute_form_data(
        form,
        do_apply_function_pullbacks=do_apply_function_pullbacks,
        do_apply_integral_scaling=True,
        do_apply_geometry_lowering=True,
        preserve_geometry_types=(ufl.classes.Jacobian,),
        do_apply_restrictions=True,
        do_append_everywhere_integrals=False,  # do not add dx integrals to dx(i) in UFL
        do_cancel_jacobian_products=do_cancel_jacobian_products,
        complex_mode=complex_mode,
    )


def _analyze_form(
    form: ufl.Form,
    scalar_type: npt.DTypeLike,
    do_cancel_jacobian_products: bool,
    do_apply_function_pullbacks: bool = True,
) -> FormData:
    """Analyzes UFL form and attaches metadata.

    Args:
        form: forms
        scalar_type: Scalar type used for form. This is used to simplify
            real valued forms.
        do_cancel_jacobian_products: Whether to cancel jacobian products.
        do_apply_function_pullbacks: Evaluate the interpolations on the
            reference cells of their target elements, and represent the form
            arguments and coefficients in reference value. This is already
            done for the form of an integral proxy coefficient, whose
            integrand is taken from a processed form or expression, see
            `IntermediateCoefficientReplacer`.

    Returns:
        Form data computed by UFL with metadata attached

    Note:
        The main workload of this function is extraction of
        unique/default metadata from options, integral metadata or
        inherited from UFL (in case of quadrature degree).
    """
    if form.empty():
        raise RuntimeError(f"Form ({form}) seems to be zero: cannot compile it.")
    if _has_custom_integrals(form):
        raise RuntimeError(f"Form ({form}) contains unsupported custom integrals.")

    # Check that coordinate element is based on basix.ufl._ElementBase
    for _integral in form._integrals:
        assert isinstance(_integral.ufl_domain().ufl_coordinate_element(), basix.ufl._ElementBase)

    # Check for complex mode
    complex_mode = bool(np.issubdtype(scalar_type, np.complexfloating))

    # Interpolations of an expression are left in the form for UFL to process,
    # so that it accounts for the coefficients they read, and replaced by proxy
    # coefficients below. Fail early for the ones that cannot be.
    if do_apply_function_pullbacks:
        check_proxy_targets(form)

    # Compute form metadata
    form_data = _compute_form_data(
        form, complex_mode, do_cancel_jacobian_products, do_apply_function_pullbacks
    )

    # Shared between the integrals, so that an interpolation they share is
    # replaced by the same proxy coefficient
    replacer = IntermediateCoefficientReplacer(
        _Processing(
            form=True,
            complex_mode=complex_mode,
            do_cancel_jacobian_products=do_cancel_jacobian_products,
        )
    )

    # Determine unique quadrature degree and quadrature scheme
    # per each integral data
    for id, integral_data in enumerate(form_data.integral_data):
        # Iterate through groups of integral data. There is one integral
        # data for all integrals with same domain, itype, subdomain_id
        # (but possibly different metadata).
        #
        # Quadrature degree and quadrature scheme must be the same for
        # all integrals in this integral data group, i.e. must be the
        # same for for the same (domain, itype, subdomain_id)

        for i, integral in enumerate(integral_data.integrals):
            metadata = integral.metadata()

            # Interpolations of an expression become proxy coefficients, and
            # those holding an argument are classified. UFL has mapped each
            # onto the reference cell of its target element, and represented
            # what it reads in reference value.
            integrand = typing.cast(ufl.core.expr.Expr, replacer(integral.integrand()))

            # Extract from the integrand, an expression, so that the
            # Coargument of an interpolation in it counts as bound, as it is
            # in the form. Passed the integral, UFL takes it for a free
            # argument, which clashes with the form's own argument of that
            # number once a derivative has been pushed into the interpolation.
            elements = ufl.algorithms.extract_elements(integrand)

            # Vertex integrals do not support discontinuous integrands. A
            # proxy coefficient is built for the cell, so its element being
            # discontinuous does not make the integrand so.
            if integral.integral_type() == "vertex":
                fields = [
                    *ufl.algorithms.extract_arguments(integrand),
                    *(
                        c
                        for c in ufl.algorithms.extract_coefficients(integrand)
                        if not isinstance(c, ProxyCoefficient)
                    ),
                ]
                if any(f.ufl_element().discontinuous for f in fields):
                    raise TypeError("Vertex integrals not supported for discontinuous elements.")

            # If form contains a quadrature element, use the custom
            # quadrature scheme
            custom_q = None
            for e in elements:
                if e.has_custom_quadrature:
                    if custom_q is None:
                        custom_q = e.custom_quadrature()
                    else:
                        p, w = e.custom_quadrature()
                        assert np.allclose(p, custom_q[0])
                        assert np.allclose(w, custom_q[1])

            if custom_q is None:
                # Extract quadrature degree
                qd = -1
                if "quadrature_degree" in metadata.keys():
                    qd = metadata["quadrature_degree"]

                # An upper bound on the estimated degree. It caps the
                # degree that UFL estimates, and is contradictory if the
                # degree has also been set explicitly.
                qd_max = metadata.get("max_quadrature_degree")
                if qd_max is not None:
                    if qd >= 0:
                        raise ValueError(
                            "Cannot set both 'quadrature_degree' and "
                            "'max_quadrature_degree' in integral metadata. "
                            "'max_quadrature_degree' bounds the estimated degree, "
                            "so it has no effect when the degree is given explicitly."
                        )
                    if int(qd_max) < 0:
                        raise ValueError(
                            f"'max_quadrature_degree' must be non-negative, got {qd_max}."
                        )

                # Sending in a negative quadrature degree means that we want to be
                # able to customize it at a later stage.
                if qd < 0:
                    qd = int(np.max(integral.metadata()["estimated_polynomial_degree"]))
                    if qd_max is not None:
                        qd = min(qd, int(qd_max))
                # Extract quadrature rule
                qr = integral.metadata().get("quadrature_rule", "default")

                logger.info(f"Integral {i}, integral group {id}:")
                logger.info(f"--- quadrature rule: {qr}")
                logger.info(f"--- quadrature degree: {qd}")

                metadata.update({"quadrature_degree": qd, "quadrature_rule": qr})
            else:
                metadata.update(
                    {
                        "quadrature_points": custom_q[0],
                        "quadrature_weights": custom_q[1],
                        "quadrature_rule": "custom",
                    }
                )

            integral_data.integrals[i] = integral.reconstruct(
                integrand=integrand, metadata=metadata
            )

    return form_data


def _has_custom_integrals(
    o: ufl.integral.Integral | ufl.classes.Form | list | tuple,
) -> bool:
    """Check for custom integrals."""
    if isinstance(o, ufl.integral.Integral):
        return o.integral_type() in ufl.custom_integral_types
    elif isinstance(o, ufl.classes.Form):
        return any(_has_custom_integrals(itg) for itg in o.integrals())
    elif isinstance(o, list | tuple):
        return any(_has_custom_integrals(itg) for itg in o)
    else:
        raise NotImplementedError


class ProxyCoefficient(ufl.Coefficient):
    """A coefficient that stands for an interpolation, or an integral, of an expression.

    Its degrees of freedom are built in the kernel by a sub-kernel of its own,
    see `ffcx.codegeneration.interpolation`. For an interpolation, the
    sub-kernel evaluates the expression at the interpolation points of the
    target element, and the interpolation matrix of the element is applied to
    the values. For an integral, the sub-kernel assembles the vector of a
    linear form over the cell, which is the degrees of freedom of the P0 space
    the form is tested with.
    """

    _operator: ufl.Interpolate | ufl.Form

    def __init__(self, V: ufl.FunctionSpace, operator: ufl.Interpolate | ufl.Form):
        """Initialise.

        Args:
            V: The space interpolated into, or the P0 space the form is tested
                with.
            operator: The interpolation, of an expression already mapped onto
                the reference cell of the target element, or the linear form,
                with its integrand on the reference cell.
        """
        self._operator = operator
        super().__init__(V)

    @property
    def operator(self) -> ufl.Interpolate | ufl.Form:
        """The interpolation or the linear form that this proxy coefficient stands for."""
        return self._operator

    @property
    def is_interpolation(self) -> bool:
        """Whether this proxy coefficient stands for an interpolation, rather than an integral."""
        return isinstance(self._operator, ufl.Interpolate)

    @property
    def operand(self) -> ufl.core.expr.Expr:
        """The expression interpolated, on the reference cell of the target element."""
        assert isinstance(self._operator, ufl.Interpolate)
        return self._operator.ufl_operands[0]

    @property
    def form(self) -> ufl.Form:
        """The linear form integrated, with its integrand on the reference cell."""
        assert isinstance(self._operator, ufl.Form)
        return self._operator

    @property
    def source(self) -> ufl.core.expr.Expr | ufl.Form:
        """What the sub-kernel reads: the interpolated expression, or the integrated form."""
        return self.operand if self.is_interpolation else self.form


class _RestrictionStripper(DAGTraverser):
    """Strip the restrictions of an expression, collecting the sides stripped."""

    def __init__(self) -> None:
        """Initialise."""
        super().__init__()
        self.sides: set[str] = set()

    @singledispatchmethod
    def process(self, o: ufl.core.expr.Expr) -> ufl.core.expr.Expr:
        """Strip the restrictions of an expression.

        Args:
            o: The expression.
        """
        return typing.cast(ufl.core.expr.Expr, super().process(o))

    @process.register(ufl.classes.Restricted)
    @DAGTraverser.postorder
    def _(self, o: ufl.classes.Restricted, operand: ufl.core.expr.Expr) -> ufl.core.expr.Expr:
        """Handle a restriction."""
        self.sides.add(o.side())
        return operand

    @process.register(ufl.core.expr.Expr)
    def _(self, o: ufl.core.expr.Expr) -> ufl.core.expr.Expr:
        """Handle anything else."""
        return self.reuse_if_untouched(o)


class IntermediateCoefficientReplacer(DAGTraverser):
    """Replace interpolations and cell averages of an expression by proxy coefficients.

    A cell average is the ratio of two integrals over the cell ``K``,

        cell_avg(f) = (∫_K f dx) / (∫_K 1 dx),

    each replaced by a proxy coefficient of its own. An integral is the vector
    of the linear form that tests the integrand with the basis function of a
    P0 space, which is one on the cell: the proxy coefficient is a function of
    that space, whose degrees of freedom the vector is, and the form is
    assembled by a sub-kernel of its own. The integrand is taken from the
    expression as processed, already on the reference cell, so the form is
    processed without pull backs. The averages on a domain share the volume.

    An interpolation holding an argument is left in place: it is a modified
    terminal, see `ffcx.ir.analysis.modified_terminals`. If it interpolates the
    argument itself, its operand is rewritten into the argument's reference
    value, which `interpolated_argument` recognises from then on. Interpolations
    and averages nested in the expression or form of a replaced one are left
    too, and replaced when that is compiled into a kernel of its own.
    """

    def __init__(self, processing: _Processing | None = None):
        """Initialise.

        Args:
            processing: How the expressions to replace in have been
                processed, to classify their interpolations by, or None if
                they have already been classified.
        """
        super().__init__()
        self._processing = processing
        #: The proxy coefficient of each integral replaced, by integrand and domain
        self._integrals: dict[tuple[ufl.core.expr.Expr, ufl.Mesh], ProxyCoefficient] = {}

    @singledispatchmethod
    def process(self, o: ufl.core.expr.Expr) -> ufl.core.expr.Expr:
        """Replace the interpolations of an expression.

        Args:
            o: The expression.
        """
        return typing.cast(ufl.core.expr.Expr, super().process(o))

    @process.register(ufl.Interpolate)
    def _(self, o: ufl.Interpolate) -> ufl.core.expr.Expr:
        """Handle an interpolation."""
        if not interpolation_arguments(o):
            return ProxyCoefficient(interpolation_target_space(o), o)
        # An interpolation nested in an expression merely linear in an argument
        # is classified along with it, from the same processing.
        o = typing.cast(ufl.Interpolate, self.reuse_if_untouched(o))
        argument = _classify_interpolation(o, self._processing)
        check_interpolation(o, argument)
        if argument is None:
            return o
        # Interpolating the argument itself is a fixed map between the
        # reference elements, by the same pull back.
        return typing.cast(
            ufl.core.expr.Expr, o._ufl_expr_reconstruct_(ufl.classes.ReferenceValue(argument))
        )

    @process.register(ufl.classes.CellAvg)
    def _(self, o: ufl.classes.CellAvg) -> ufl.core.expr.Expr:
        """Handle a cell average, as the ratio of two integrals over the cell."""
        (operand,) = o.ufl_operands
        if ufl.algorithms.extract_arguments(operand):
            raise NotImplementedError(
                "Averaging an expression holding an argument is not supported."
            )
        domain = ufl.domain.extract_unique_domain(operand)
        if domain is None:
            raise ValueError(f"Cannot average {operand}: it has no domain to average on.")
        assert isinstance(domain, ufl.Mesh)
        # On an interior facet the restrictions have been propagated into the
        # operand, while the integrals are over the cell on one side, which
        # the proxy coefficients are read on.
        stripper = _RestrictionStripper()
        operand = stripper(operand)
        if len(stripper.sides) > 1:
            raise ValueError(f"Cannot average {operand}: it is restricted to both sides.")
        side = next(iter(stripper.sides), None)
        integral = self._integral(operand, domain, side)
        volume = self._integral(ufl.as_ufl(1), domain, side)
        return typing.cast(ufl.core.expr.Expr, integral / volume)

    def _integral(
        self, integrand: ufl.core.expr.Expr, domain: ufl.Mesh, side: str | None
    ) -> ufl.core.expr.Expr:
        """Replace the integral of an expression over the cell by a proxy coefficient.

        The proxy coefficient is a function of the P0 space with the shape of
        the integrand, whose degrees of freedom are the integral per component.

        Args:
            integrand: The expression, on the reference cell.
            domain: The domain of the cell.
            side: The side of an interior facet the proxy is read on, or None.

        Returns:
            The proxy coefficient, read as UFL reads a coefficient after its
            pull back, the identity here.
        """
        key = (integrand, domain)
        proxy = self._integrals.get(key)
        if proxy is None:
            cellname = domain.ufl_cell().cellname
            element = basix.ufl.element("DG", cellname, 0, shape=integrand.ufl_shape or None)
            space = ufl.FunctionSpace(domain, element)
            # The test function is read in reference value, as the integrand
            # is on the reference cell already.
            v = ufl.classes.ReferenceValue(ufl.TestFunction(space))
            form = ufl.inner(integrand, v) * ufl.dx(domain)
            proxy = self._integrals[key] = ProxyCoefficient(space, form)
        value = ufl.classes.ReferenceValue(proxy)
        return typing.cast(ufl.core.expr.Expr, value(side) if side else value)

    @process.register(ufl.core.expr.Expr)
    def _(self, o: ufl.core.expr.Expr) -> ufl.core.expr.Expr:
        """Handle anything else."""
        return self.reuse_if_untouched(o)
