# Copyright (C) 2009-2026 Anders Logg, Martin Sandve Alnæs, Marie E. Rognes,
#   Kristian B. Oelgaard, Matthew W. Scroggs, Chris Richardson, Jørgen S. Dokken,
#   Paul T. Kühner, and others
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Compiler stage 2: Code representation.

Module computes intermediate representations of forms. For each UFC
function, we extract the data needed for code generation at a later
stage.

The representation should conform strictly to the naming and order of
functions in UFC. Thus, for code generation of the function "foo", one
should only need to use the data stored in the intermediate
representation under the key "foo".
"""

from __future__ import annotations

import itertools
import logging
import numbers
import re
import typing

if typing.TYPE_CHECKING:
    from ufl.algorithms.formdata import FormData
    from ufl.core.expr import Expr
import warnings

import basix
import basix.ufl
import numpy as np
import numpy.typing as npt
import ufl.algorithms
from ufl.classes import Integral
from ufl.sorting import sorted_expr_sum

from ffcx import naming
from ffcx.analysis import (
    ProxyCoefficient,
    UFLData,
    integral_sub_kernel_targets,
    required_coefficients,
    required_constants,
    sub_kernel_coefficients,
    sub_kernel_constants,
    sub_kernel_targets,
)
from ffcx.definitions import entity_types, supported_integral_types
from ffcx.element_interface import tensor_product_factorisation
from ffcx.ir.elementtables import interpolated_elements
from ffcx.ir.integral import CommonExpressionIR, TensorPart, compute_integral_ir
from ffcx.ir.representationutils import (
    QuadratureRule,
    create_quadrature_points_and_weights,
    integral_type_to_entity_dim,
)
from ffcx.options import Options

logger = logging.getLogger("ffcx")


def basix_cell_from_string(string: str) -> basix.CellType:
    """Convert a string to a Basix CellType."""
    # Note: vertex -> point, rest identity
    match string:
        case "vertex":
            return basix.CellType.point
        case "interval":
            return basix.CellType.interval
        case "triangle":
            return basix.CellType.triangle
        case "tetrahedron":
            return basix.CellType.tetrahedron
        case "quadrilateral":
            return basix.CellType.quadrilateral
        case "hexahedron":
            return basix.CellType.hexahedron
        case "prism":
            return basix.CellType.prism
        case "pyramid":
            return basix.CellType.pyramid
        case _:
            raise KeyError(f"Can not map '{string}' to a basix type.")


class FormIR(typing.NamedTuple):
    """Intermediate representation of a form."""

    id: int
    name: str
    signature: str
    rank: int
    num_coefficients: int
    name_from_uflfile: str
    original_coefficient_positions: list[int]
    coefficient_names: list[str]
    num_constants: int
    constant_ranks: list[int]
    constant_shapes: list[list[int]]
    constant_names: list[str]
    finite_element_hashes: list[int]
    integral_names: dict[str, list[str]]
    integral_domains: dict[str, list[set[basix.CellType]]]
    subdomain_ids: dict[str, list[int]]


class QuadratureIR(typing.NamedTuple):
    """Intermediate representation of a quadrature rule."""

    cell_shape: str
    points: npt.NDArray[np.float64]
    weights: npt.NDArray[np.float64]


class SubKernelIR(typing.NamedTuple):
    """Intermediate representation of a call to a sub-kernel.

    The kernel is passed the coefficients and constants it reads packed into
    contiguous arrays. The sub-kernel of an interpolation evaluates the
    interpolated expression at the interpolation points of the target element,
    and writes ``[point][component][dof]...``, with one dof axis for each
    argument the expression is linear in.
    """

    #: What the sub-kernel builds: the degrees of freedom of a proxy
    #: coefficient, or the table of an interpolation built for each cell
    target: ProxyCoefficient | ufl.Interpolate
    #: Name of the sub-kernel, which each backend names its function from
    name: str
    #: The coefficients the kernel reads, in the order it reads them
    coefficients: list[ufl.Coefficient]
    #: The constants the kernel reads, in the order it reads them
    constants: list[ufl.Constant]
    #: Shape of the values the kernel writes: the number of points, the
    #: reference value size and the number of dofs of each argument
    shape: tuple[int, ...]


class IntegralIR(typing.NamedTuple):
    """Intermediate representation of an integral."""

    expression: CommonExpressionIR
    rank: int
    enabled_coefficients: list[bool]
    part: TensorPart
    #: The sub-kernels the kernel calls, for its proxy coefficients and the
    #: tables it builds for each cell
    sub_kernels: list[SubKernelIR]
    kernel_name: str | None
    kernel_name_is_explicit: bool


class ExpressionIR(typing.NamedTuple):
    """Intermediate representation of a DOLFINx Expression."""

    expression: CommonExpressionIR
    original_coefficient_positions: list[int]
    coefficient_names: list[str]
    constant_names: list[str]
    name_from_uflfile: str
    #: The sub-kernels the kernel calls, see `IntegralIR`
    sub_kernels: list[SubKernelIR]
    #: Whether it evaluates an interpolation for the kernels that hold it,
    #: rather than being an expression asked for. Such a kernel is internal to
    #: the generated code, and not exported as an expression.
    is_sub_kernel: bool


class DataIR(typing.NamedTuple):
    """Intermediate representation of data."""

    integrals: list[IntegralIR]
    forms: list[FormIR]
    expressions: list[ExpressionIR]


def _integration_entity_types(integral_type: str, ufl_cell: ufl.Cell) -> list[basix.CellType]:
    """The cell types of the entities that an integral integrates over.

    Args:
        integral_type: The type of (FFCx) integral.
        ufl_cell: The UFL cell of the integration domain.

    Returns:
        The cell types of the entities, e.g. an interval for the facets of a
        triangle, and a triangle and a quadrilateral for the facets of a prism.
    """
    cell_type = basix_cell_from_string(ufl_cell.cellname)
    entity_dim = integral_type_to_entity_dim(integral_type, ufl_cell.topological_dimension)
    return sorted(set(basix.cell.subentity_types(cell_type)[entity_dim]), key=lambda t: t.value)


def _group_integrands_by_quadrature_rule(
    integrals: list[ufl.Integral],
    argument_elements: tuple[basix.ufl._ElementBase, ...],
    integral_type: supported_integral_types,
    ufl_cell: ufl.Cell,
    sum_factorization: bool,
) -> dict[basix.CellType, dict[QuadratureRule, list[Expr]]]:
    """Group integrands with the same quadrature rule.

    Given a sequence of integrals, group them by the quadrature
    (after explicit computation of it).
    The grouping is nested, meaning that it is first grouped
    by the cell type of the entities that the rule integrates over, e.g. an
    interval for the facets of a triangle, and then by the rule.

    Args:
        integrals: List of itegrals to group
        argument_elements: The finite elements for the arguments in the form.
            Used to get the correct polyset type in the case of tensor-factorization
            of the element ad thus the quadrature rule.
        integral_type: Type of (FFCx) integral that is performed (not UFL integral type)
        ufl_cell: UFL cell for the integration domain.
        sum_factorization: If True use sum factorization.

    Returns:
        A nested dictionary over integrands[cell type of quadrature][quadrature_rule].
    """
    #
    grouped_integrands: dict[basix.CellType, dict[QuadratureRule, list[Expr]]] = {}
    # A tensor product rule is only useful if every argument factorises,
    # otherwise the integral is not sum factorised
    use_sum_factorization = (
        sum_factorization
        and integral_type == "cell"
        and len(argument_elements) > 0
        and all(tensor_product_factorisation(e) is not None for e in argument_elements)
    )
    for integral in integrals:
        md = integral.metadata() or {}
        scheme = md["quadrature_rule"]
        tensor_factors = None
        rules = {}
        if scheme == "custom":
            # The points are on the reference entity of the integral. One set
            # of points and weights cannot fit entities of several types,
            # e.g. the triangles and quadrilaterals of a prism.
            entity_types = _integration_entity_types(integral_type, ufl_cell)
            if len(entity_types) != 1:
                raise ValueError(
                    f"A custom quadrature rule needs entities of one type, but the entities of "
                    f"{integral_type} integrals on a {ufl_cell.cellname} are of the types "
                    f"{', '.join(entity_type.name for entity_type in entity_types)}."
                )
            rules[entity_types[0]] = (md["quadrature_points"], md["quadrature_weights"], None)
        elif scheme == "vertex":
            # The vertex scheme, i.e., averaging the function value in the
            # vertices and multiplying with the entity volume, is only of
            # order 1 and inferior to other generic schemes in terms of
            # error reduction. Equation systems generated with the vertex
            # scheme have some properties that other schemes lack, e.g., the
            # mass matrix is a simple diagonal matrix. This may be
            # prescribed in certain cases.

            degree = md["quadrature_degree"]
            if degree > 1:
                warnings.warn(
                    "Explicitly selected vertex quadrature (degree 1), "
                    f"but requested degree is {degree}."
                )
            for entity_type in _integration_entity_types(integral_type, ufl_cell):
                points = basix.cell.geometry(entity_type)
                volume = basix.cell.volume(entity_type)
                weights = np.full(points.shape[0], volume / points.shape[0], dtype=points.dtype)
                rules[entity_type] = (points, weights, None)
        else:
            degree = md["quadrature_degree"]
            points, weights, tensor_factors = create_quadrature_points_and_weights(
                integral_type,
                ufl_cell,
                degree,
                scheme,
                argument_elements,
                use_sum_factorization,
            )
            rules = {
                basix_cell_from_string(i): (
                    points[i],
                    weights[i],
                    tensor_factors[i] if i in tensor_factors else None,
                )
                for i in points
            }

        for entity_type, (points, weights, tensor_factors) in rules.items():
            rule = QuadratureRule(np.asarray(points), np.asarray(weights), tensor_factors)
            rules_of_entity = grouped_integrands.setdefault(entity_type, {})
            rules_of_entity.setdefault(rule, []).append(integral.integrand())
    return grouped_integrands


def compute_ir(
    analysis: UFLData,
    object_names: dict[int, str],
    prefix: str,
    options: Options,
    visualise: str | None,
) -> DataIR:
    """Compute intermediate representation."""
    logger.info(79 * "*")
    logger.info("Compiler stage 2: Computing intermediate representation of objects")
    logger.info(79 * "*")

    # Compute object names
    # NOTE: This is done here for performance reasons, because repeated
    # calls within each IR computation would be expensive due to UFL
    # signature computations.
    integral_names = {}
    form_names = {}
    for fd_index, fd in enumerate(analysis.form_data):
        form_names[fd_index] = naming.form_name(fd.original_form, fd_index, prefix)
        for itg_index, itg_data in enumerate(fd.integral_data):
            integral_names[(fd_index, itg_index)] = naming.integral_name(
                fd.original_form,
                itg_data.integral_type,
                fd_index,
                itg_data.subdomain_id,
                prefix,
            )

    # The sub-kernels of the proxy coefficients are named apart from the
    # expressions that were asked for, which they could otherwise share a
    # signature with while being compiled differently. Interpolations that
    # differ only in their coefficients share a kernel.
    kernel_indices = set(analysis.sub_kernels.values())
    expression_names = [
        naming.expression_name(
            (org_expr, points), f"{prefix}_sub_kernel" if i in kernel_indices else prefix
        )
        for i, (_, points, org_expr) in enumerate(analysis.expressions)
    ]
    sub_kernel_names = {target: expression_names[i] for target, i in analysis.sub_kernels.items()}
    irs = [
        _compute_integral_ir(
            fd,
            i,
            analysis.element_numbers.keys(),
            integral_names,
            sub_kernel_names,
            object_names,
            prefix,
            options,
            visualise,
        )
        for (i, fd) in enumerate(analysis.form_data)
    ]
    ir_integrals = list(itertools.chain(*irs))

    # A kernel name must identify one generated kernel in an output file.
    kernel_names: set[str] = set()
    for integral_ir in ir_integrals:
        if integral_ir.kernel_name is None:
            continue
        for domain in {i[0] for i in integral_ir.expression.integrand}:
            kernel_name = (
                integral_ir.kernel_name
                if integral_ir.kernel_name_is_explicit
                else f"tabulate_tensor_{integral_ir.kernel_name}_{domain.name}"
            )
            if kernel_name in kernel_names:
                raise ValueError(f"Duplicate FFCx kernel name '{kernel_name}'.")
            kernel_names.add(kernel_name)

    integral_domains = {
        i.expression.name: set(j[0] for j in i.expression.integrand.keys()) for a in irs for i in a
    }
    diagonalise = TensorPart.from_str(options["part"])
    ir_forms = [
        _compute_form_ir(
            fd,
            i,
            prefix,
            form_names,
            integral_names,
            integral_domains,
            object_names,
            diagonalise,
        )
        for (i, fd) in enumerate(analysis.form_data)
    ]
    ir_expressions = []
    generated: set[str] = set()
    for i, expr in enumerate(analysis.expressions):
        if expression_names[i] in generated:
            # Generated once, before any kernel that calls it
            continue
        generated.add(expression_names[i])
        ir_expressions.append(
            _compute_expression_ir(
                expr,
                i,
                expression_names[i],
                i in kernel_indices,
                prefix,
                analysis,
                options,
                visualise,
                object_names,
                sub_kernel_names,
            )
        )
    return DataIR(
        integrals=ir_integrals,
        forms=ir_forms,
        expressions=ir_expressions,
    )


def _compute_integral_ir(
    form_data: FormData,
    form_index: int,
    unique_elements: typing.Iterable[basix.ufl._ElementBase],
    integral_names: dict[tuple[int, int], str],
    kernel_names: dict[ProxyCoefficient | ufl.Interpolate, str],
    object_names: dict[int, str],
    prefix: str,
    options: Options,
    visualise: str | None,
) -> list[IntegralIR]:
    """Compute intermediate representation for form integrals.

    Args:
        form_data: Data from UFL analysis of the form
        form_index: Index of form in the sequence of forms.
        unique_elements: Set of unique elements in the form.
        integral_names: Map from `(form_index, integral_index)` to the name of the integral.
        kernel_names: Map from a proxy coefficient, or an interpolation whose table is
            built for each cell, to the name of its sub-kernel.
        object_names: Map from object Python id to object name.
        prefix: Namespace prefix for generated code.
        options: Options for the intermediate representation. 'part': If the full tensor or
            the diagonal of the tensor should be generated. Only valid for bi-linear forms.
            'sum_factorization': When sum factorization should be used: 'always', 'never' or
            'auto' (where estimated to pay). Only has an effect on cell integrals. 'table_atol',
            `table_rtol': Absolute and relative tolerance for clamping table values at -1, 0
            or 1.
        visualise: If set, the image format in which to store the graph
            representation of each integrand, e.g. "pdf" or "png"

    Returns:
         A list of intermediate representations for each integral of the Form.
    """
    _entity_types: dict[supported_integral_types, entity_types] = {
        "cell": "cell",
        "exterior_facet": "facet",
        "interior_facet": "facet",
        "vertex": "vertex",
        "ridge": "ridge",
    }

    # Iterate over groups of integrals
    irs = []
    for itg_data_index, itg_data in enumerate(form_data.integral_data):
        logger.info(f"Computing IR for integral in integral group {itg_data_index}")

        # Cast integral type as long as we are using strings and not StringEnums
        integral_type = typing.cast(supported_integral_types, itg_data.integral_type)

        # Determine what kind of integral we are considering, as well checking that each integrand
        # in the integral is associated with a domain of the same topological dimensio.
        entity_type = _entity_types[integral_type]
        ufl_cell = itg_data.domain.ufl_cell()
        cell_type = basix_cell_from_string(ufl_cell.cellname)
        tdim = ufl_cell.topological_dimension
        assert all(tdim == itg.ufl_domain().topological_dimension for itg in itg_data.integrals)

        # Initial population of what will become a CommonExpressionIR
        expression_ir = {
            "integral_type": integral_type,
            "entity_type": entity_type,
            "shape": (),
            "coordinate_element_hash": itg_data.domain.ufl_coordinate_element().basix_hash(),
            "number_coordinate_dofs": itg_data.domain.ufl_coordinate_element().dim,
            "integration_domain_coordinate_element": itg_data.domain.ufl_coordinate_element(),
        }
        # Initial population of what will become the IntegralIR
        ir = {
            "rank": form_data.rank,
            "enabled_coefficients": itg_data.enabled_coefficients,
            "part": TensorPart.from_str(options["part"]),
        }

        # Use an explicit metadata name when supplied. Otherwise, derive a
        # stable name from the form variable in the UFL file. Forms compiled
        # through the API without an object name retain hash-based names.
        metadata_kernel_names = []
        for integral in itg_data.integrals:
            name = integral.metadata().get("ffcx_kernel_name")
            if name is not None and not isinstance(name, str):
                raise ValueError("'ffcx_kernel_name' metadata must be a string.")
            metadata_kernel_names.append(name)

        unique_kernel_names = set(metadata_kernel_names)
        if len(unique_kernel_names) != 1:
            raise ValueError(
                "Integrals grouped into one FFCx kernel must use the same "
                "'ffcx_kernel_name' metadata."
            )

        metadata_kernel_name = unique_kernel_names.pop()

        form_name = object_names.get(id(form_data.original_form))
        name_parts: tuple[str, ...]
        if metadata_kernel_name is not None:
            name_parts = (metadata_kernel_name,)
            ir["kernel_name_is_explicit"] = True
        elif form_name is not None:
            name_parts = (prefix, form_name, integral_type, str(itg_data_index))
            ir["kernel_name_is_explicit"] = False
        else:
            name_parts = ()
            ir["kernel_name_is_explicit"] = False

        kernel_name = "_".join(name for name in name_parts if name)
        if kernel_name and re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", kernel_name) is None:
            raise ValueError(
                f"Invalid FFCx kernel name '{kernel_name}'. Kernel names must contain only "
                "letters, digits and underscores, and must not start with a digit."
            )
        ir["kernel_name"] = kernel_name or None

        # Determine if the form compiler has been asked to diagonalize a
        # bilinear form (by only assembling the diagonal entries, modify rank if True)
        diagonalise = False
        if form_data.rank == 2 and ir["part"] == TensorPart.diagonal:
            diagonalise = True
            ir["rank"] = 1
            assert form_data.argument_elements[0] == form_data.argument_elements[1], (
                "Can only diagonalise forms with identical arguments."
            )

        # Pre-compute the dimension number of dofs in each local element.
        # Used to compute the shape of the locally assembled tensor, as well the
        # coefficient offset
        element_dimensions = {element: element.dim for element in unique_elements}

        # Create dimensions of primary indices, needed to reset the argument
        # 'A' given to tabulate_tensor() by the assembler.
        argument_dimensions = [
            element_dimensions[element] for element in form_data.argument_elements
        ]

        # Compute shape of element tensor
        if expression_ir["integral_type"] == "interior_facet":
            expression_ir["tensor_shape"] = [2 * dim for dim in argument_dimensions]
        else:
            expression_ir["tensor_shape"] = argument_dimensions

        if diagonalise:  # Modify output tensor shape if diagonalizing
            expression_ir["tensor_shape"] = expression_ir["tensor_shape"][:1]

        sum_factorization = options["sum_factorization"]
        if sum_factorization not in ("auto", "always", "never"):
            raise ValueError(
                f"Unknown sum_factorization value: {sum_factorization!r}. "
                "Use 'auto', 'always' or 'never'."
            )

        # Group integrals by quadrature rule by splitting them into separate integrands
        grouped_integrands = _group_integrands_by_quadrature_rule(
            itg_data.integrals,
            form_data.argument_elements,
            integral_type,
            ufl_cell,
            # Assembling the diagonal of a bilinear form uses ordinary quadrature
            sum_factorization != "never" and not diagonalise,
        )

        # Sum up all integrands for a given quadrature rule
        sorted_integrals: dict[basix.CellType, dict[QuadratureRule, Integral]] = {
            cell_type: {} for cell_type in grouped_integrands
        }
        for cell_type, integrands_by_cell in grouped_integrands.items():
            for rule, integrands in integrands_by_cell.items():
                integrands_summed = sorted_expr_sum(integrands)

                integral_new = Integral(
                    integrands_summed,
                    itg_data.integral_type,
                    itg_data.domain,
                    itg_data.subdomain_id,
                    {},
                    None,
                )
                sorted_integrals[cell_type][rule] = integral_new

        # Build coefficient numbering for UFCx interface here, to avoid
        # renumbering in UFL and application of replace mapping.
        # We extract a map from the original coefficients to their
        # new index in the form, as well as where in the flattened
        # input coefficient data a coefficient should start.
        coefficient_numbering: dict[ufl.Coefficient, int] = {}
        coefficient_offsets: dict[ufl.Coefficient, int] = {}
        _offset = 0
        width = 2 if integral_type in ("interior_facet") else 1
        for i, (coeff, el) in enumerate(
            zip(form_data.reduced_coefficients, form_data.coefficient_elements)
        ):
            coefficient_numbering[coeff] = i
            coefficient_offsets[coeff] = _offset
            _offset += width * element_dimensions[el]

        # The proxy coefficients are not coefficients of the form, but built in
        # the kernel into an array of their own, see
        # `ffcx.codegeneration.interpolation`.
        targets = integral_sub_kernel_targets(itg_data)
        proxy_coefficient_numbering: dict[ProxyCoefficient, int] = {}
        proxy_coefficient_offsets: dict[ProxyCoefficient, int] = {}
        _offset = 0
        for i, proxy in enumerate(t for t in targets if isinstance(t, ProxyCoefficient)):
            proxy_coefficient_numbering[proxy] = i
            proxy_coefficient_offsets[proxy] = _offset
            _offset += width * element_dimensions[proxy.ufl_element()]

        # Add Coefficient numbering and offsets to IR
        expression_ir["coefficient_numbering"] = coefficient_numbering
        expression_ir["coefficient_offsets"] = coefficient_offsets
        expression_ir["proxy_coefficient_numbering"] = proxy_coefficient_numbering
        expression_ir["proxy_coefficient_offsets"] = proxy_coefficient_offsets

        # Similar procedure with constants, but they are not removed
        # as they usually contain very little data.
        original_constant_offsets = {}
        _offset = 0
        for constant in form_data.original_form.constants():
            original_constant_offsets[constant] = _offset
            _offset += np.prod(constant.ufl_shape, dtype=int)

        expression_ir["original_constant_offsets"] = original_constant_offsets

        # Create map from number of quadrature points -> integrand
        integrand_map: dict[basix.CellType | str, dict[QuadratureRule, Expr]] = {
            cell_type: {rule: integral.integrand() for rule, integral in cell_integrals.items()}
            for cell_type, cell_integrals in sorted_integrals.items()
        }

        # Build more specific intermediate representation
        integral_ir = compute_integral_ir(
            itg_data.domain.ufl_cell(),
            integral_type,
            entity_type,
            integrand_map,
            tuple(expression_ir["tensor_shape"]),
            options,
            visualise,
            integral_names[(form_index, itg_data_index)],
        )

        # The sub-kernels called in this integral, in the order their targets
        # were collected in `ffcx.analysis.analyze_ufl_objects`.
        ir["sub_kernels"] = _compute_sub_kernel_irs(targets, kernel_names)

        expression_ir.update(integral_ir)

        # Fetch name
        expression_ir["name"] = integral_names[(form_index, itg_data_index)]
        # pyrefly: ignore
        ir["expression"] = CommonExpressionIR(**expression_ir)
        # pyrefly: ignore[missing-argument]
        irs.append(IntegralIR(**ir))

    return irs


def _compute_sub_kernel_irs(
    targets: typing.Iterable[ProxyCoefficient | ufl.Interpolate],
    kernel_names: dict[ProxyCoefficient | ufl.Interpolate, str],
) -> list[SubKernelIR]:
    """Compute intermediate representation of the sub-kernels a kernel calls.

    Args:
        targets: The proxy coefficients and the interpolations whose table is
            built for each cell.
        kernel_names: Map from a target to the name of its sub-kernel.
    """
    sub_kernels: list[SubKernelIR] = []
    for target in targets:
        element = target.ufl_element()
        assert isinstance(element, basix.ufl._ElementBase)
        # The values of the expression at the points of the target element
        shape: tuple[int, ...] = (
            element.basix_element.points.shape[0],
            element.reference_value_size,
        )
        if isinstance(target, ufl.Interpolate):
            # One dof axis for each argument the expression is linear in
            shape += tuple(e.dim for e in interpolated_elements(target))
        sub_kernels.append(
            SubKernelIR(
                target=target,
                name=kernel_names[target],
                coefficients=sub_kernel_coefficients(target),
                constants=sub_kernel_constants(target),
                shape=shape,
            )
        )
    return sub_kernels


def _compute_form_ir(
    form_data: FormData,
    form_id: int,
    prefix: str,
    form_names: dict[int, str],
    integral_names: dict[tuple[int, int], str],
    integral_domains: dict[str, set[basix.CellType]],
    object_names: dict[int, str],
    tensor_part: TensorPart,
) -> FormIR:
    """Compute intermediate representation of form."""
    logger.info(f"Computing IR for form {form_id}")

    form = form_data.original_form
    args = form.arguments()
    if tensor_part == TensorPart.diagonal and len(args) == 2:
        assert args[0].ufl_function_space() == args[1].ufl_function_space(), (
            "Can only diagonalise forms with identical arguments."
        )
        rank = 1
    else:
        rank = len(args)

    constants = form.constants()
    form_name = object_names.get(id(form), form_id)

    # Store names of integrals and subdomain_ids for this form, grouped
    # by integral types since form points to all integrals it contains,
    # it has to know their names for codegen phase
    ufcx_integral_types = (
        "cell",
        "exterior_facet",
        "interior_facet",
        "vertex",
        "ridge",
    )
    subdomain_ids_by_type: dict[str, list[int]] = {itg_type: [] for itg_type in ufcx_integral_types}
    names_by_type: dict[str, list[str]] = {itg_type: [] for itg_type in ufcx_integral_types}
    domains_by_type: dict[str, list[set[basix.CellType]]] = {
        itg_type: [] for itg_type in ufcx_integral_types
    }
    for itg_index, itg_data in enumerate(form_data.integral_data):
        # UFL is using "otherwise" for default integrals (over whole mesh)
        # but FFCx needs integers, so otherwise = -1
        integral_type = itg_data.integral_type
        subdomain_ids = [sid if sid != "otherwise" else -1 for sid in itg_data.subdomain_id]

        if not all(isinstance(sid, numbers.Integral) for sid in subdomain_ids):
            raise ValueError(
                f"Integral subdomain IDs must be integers, got {itg_data.subdomain_id}."
            )
        if min(subdomain_ids) < -1:
            raise ValueError("Integral subdomain IDs must be non-negative.")
        subdomain_ids_by_type[integral_type] += subdomain_ids
        for _ in range(len(subdomain_ids)):
            iname = integral_names[(form_id, itg_index)]
            names_by_type[integral_type].append(iname)
            domains_by_type[integral_type].append(integral_domains[iname])

    return FormIR(
        id=form_id,
        name=form_names[form_id],
        signature=form.signature(),
        rank=rank,
        num_coefficients=len(form_data.original_coefficient_positions),
        coefficient_names=[
            object_names.get(id(obj), f"w{j}")
            for j, obj in enumerate(form_data.reduced_coefficients)
        ],
        num_constants=len(constants),
        constant_ranks=[len(obj.ufl_shape) for obj in constants],
        constant_shapes=[obj.ufl_shape for obj in constants],
        constant_names=[object_names.get(id(obj), f"c{j}") for j, obj in enumerate(constants)],
        original_coefficient_positions=form_data.original_coefficient_positions,
        # One hash for each of the `rank` arguments, then the coefficients. The
        # arguments share an element if only the diagonal is assembled.
        finite_element_hashes=[
            e.basix_hash()
            for e in form_data.argument_elements[:rank] + form_data.coefficient_elements
        ],
        name_from_uflfile=f"form_{prefix}_{form_name}",
        integral_names=names_by_type,
        integral_domains=domains_by_type,
        subdomain_ids=subdomain_ids_by_type,
    )


def _compute_expression_ir(
    analysis_expr: tuple[ufl.core.expr.Expr, np.ndarray, ufl.core.expr.Expr],
    index: int,
    name: str,
    is_sub_kernel: bool,
    prefix: str,
    analysis: UFLData,
    options: Options,
    visualise: str | None,
    object_names: dict[int, str],
    kernel_names: dict[ProxyCoefficient | ufl.Interpolate, str],
) -> ExpressionIR:
    """Compute intermediate representation of an Expression.

    Args:
        analysis_expr: The processed expression, its evaluation points and the
            expression it was processed from.
        index: Index of the expression in `analysis.expressions`.
        name: Name of the expression kernel.
        is_sub_kernel: Whether the expression evaluates an interpolation, for
            the kernels of the integrals and expressions that hold it, rather
            than being an expression asked for.
        prefix: Namespace prefix for generated code.
        analysis: The analysed UFL objects.
        options: Options for the intermediate representation.
        visualise: If set, the image format in which to store the graph
            representation of the expression.
        object_names: Map from object Python id to object name.
        kernel_names: Map from a sub-kernel's target to its name, see `_compute_integral_ir`.
    """
    logger.info(f"Computing IR for Expression {index}")

    # Compute representation
    ir: dict[str, typing.Any] = {}
    base_ir: dict[str, typing.Any] = {}

    base_ir["name"] = name

    original_expr = analysis_expr[2]
    points = analysis_expr[1]
    expr = analysis_expr[0]

    expr_domain = max(
        ufl.domain.extract_domains(expr), default=None, key=lambda d: d.topological_dimension
    )
    assert expr_domain is None or isinstance(expr_domain, ufl.Mesh)
    cell = expr_domain.ufl_cell() if expr_domain else None

    # Prepare dimensions of all unique element in expression, including
    # elements for arguments, coefficients and coordinate mappings
    element_dimensions = {element: element.dim for element in analysis.unique_elements}

    # Extract dimensions for elements of arguments only
    arguments = ufl.algorithms.extract_arguments(expr)
    argument_elements = tuple(f.ufl_function_space().ufl_element() for f in arguments)
    argument_dimensions = tuple(element_dimensions[element] for element in argument_elements)

    tensor_shape = argument_dimensions
    base_ir["tensor_shape"] = tensor_shape

    base_ir["shape"] = list(expr.ufl_shape)

    expr_name = object_names.get(id(original_expr), index)
    ir["name_from_uflfile"] = f"expression_{prefix}_{expr_name}"

    if len(argument_elements) > 2:
        raise RuntimeError("Expression with more than two Arguments not implemented.")

    # The coefficients passed to the kernel. Those of a proxy coefficient are
    # passed in its place, to evaluate it from. A sub-kernel reads them in the
    # order that its callers pack them, see `ffcx.analysis.sub_kernel_coefficients`.
    original_coefficients = required_coefficients(original_expr)
    coefficients = original_coefficients if is_sub_kernel else required_coefficients(expr)
    targets = sub_kernel_targets([expr])
    proxies = [c for c in targets if isinstance(c, ProxyCoefficient)]

    coefficient_numbering: dict[ufl.Coefficient, int] = {}
    coefficient_offsets: dict[ufl.Coefficient, int] = {}
    proxy_coefficient_numbering: dict[ProxyCoefficient, int] = {}
    proxy_coefficient_offsets: dict[ProxyCoefficient, int] = {}
    _offset = 0
    for i, coeff in enumerate(coefficients):
        coefficient_numbering[coeff] = i
        coefficient_offsets[coeff] = _offset
        _offset += element_dimensions[coeff.ufl_element()]
    _offset = 0
    for i, proxy in enumerate(proxies, start=len(coefficients)):
        proxy_coefficient_numbering[proxy] = i
        proxy_coefficient_offsets[proxy] = _offset
        _offset += element_dimensions[proxy.ufl_element()]

    ir["original_coefficient_positions"] = [original_coefficients.index(c) for c in coefficients]
    base_ir["coefficient_numbering"] = coefficient_numbering
    base_ir["coefficient_offsets"] = coefficient_offsets
    base_ir["proxy_coefficient_numbering"] = proxy_coefficient_numbering
    base_ir["proxy_coefficient_offsets"] = proxy_coefficient_offsets

    base_ir["integral_type"] = "expression"
    ir["coefficient_names"] = [
        object_names.get(id(obj), f"w{j}") for j, obj in enumerate(coefficients)
    ]
    ir["sub_kernels"] = _compute_sub_kernel_irs(targets, kernel_names)

    if cell is not None:
        if (tdim := cell.topological_dimension) == (pdim := points.shape[1]):
            base_ir["entity_type"] = "cell"
        elif tdim - 1 == pdim:
            base_ir["entity_type"] = "facet"
        elif tdim - 2 == pdim:
            base_ir["entity_type"] = "ridge"
        elif tdim - 3 == pdim:
            base_ir["entity_type"] = "peak"
        else:
            raise ValueError(
                f"Expression on domain with topological dimension {tdim} "
                f"with points of dimension {pdim} not supported."
            )
    else:
        # For spatially invariant expressions, all expressions are evaluated in the cell
        base_ir["entity_type"] = "cell"

    # Build offsets for Constants, which are passed for those of an
    # interpolation too, as for the coefficients
    constants = required_constants(original_expr)
    ir["constant_names"] = [object_names.get(id(obj), f"c{j}") for j, obj in enumerate(constants)]
    original_constant_offsets = {}
    _offset = 0
    for constant in constants:
        original_constant_offsets[constant] = _offset
        _offset += np.prod(constant.ufl_shape, dtype=int)

    base_ir["original_constant_offsets"] = original_constant_offsets
    base_ir["coordinate_element_hash"] = (
        expr_domain.ufl_coordinate_element().basix_hash() if expr_domain is not None else 0
    )
    base_ir["number_coordinate_dofs"] = (
        0 if expr_domain is None else expr_domain.ufl_coordinate_element().dim
    )
    base_ir["integration_domain_coordinate_element"] = (
        None if expr_domain is None else expr_domain.ufl_coordinate_element()
    )

    weights = np.array([1.0] * points.shape[0])
    rule = QuadratureRule(points, weights)
    integrands: dict[basix.CellType | str, dict[QuadratureRule, ufl.core.expr.Expr]] = {
        "": {rule: expr}
    }

    if cell is None:
        assert (
            len(ir["original_coefficient_positions"]) == 0
            and len(base_ir["original_constant_offsets"]) == 0
        )
    expression_ir = compute_integral_ir(
        cell,
        base_ir["integral_type"],
        base_ir["entity_type"],
        integrands,
        tensor_shape,
        options,
        visualise,
        base_ir["name"],
    )

    base_ir.update(expression_ir)
    ir["expression"] = CommonExpressionIR(**base_ir)
    ir["is_sub_kernel"] = is_sub_kernel
    return ExpressionIR(**ir)
