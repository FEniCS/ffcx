# Copyright (C) 2013-2026 Martin Sandve Alnæs, Jørgen S. Dokken and Paul T. Kühner
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Tools for precomputed tables of terminal values."""

import functools
import logging
import math
import typing
from collections.abc import Iterable, Sequence

import basix
import basix.ufl
import numpy as np
import numpy.typing as npt
import ufl

from ffcx.analysis import interpolation_has_runtime_table
from ffcx.definitions import entity_types, supported_integral_types
from ffcx.element_interface import basix_index, tensor_product_factorisation
from ffcx.ir.analysis.modified_terminals import ModifiedTerminal, modified_terminal_arguments
from ffcx.ir.representationutils import (
    QuadratureRule,
    create_quadrature_points_and_weights,
    integral_type_to_entity_dim,
    map_integral_points,
)

logger = logging.getLogger("ffcx")

table_types = typing.Literal[
    "piecewise",
    "fixed",
    "ones",
    "zeros",
    "uniform",
    "quadrature",
    "varying",
    "tensor_factor",
    "index",
]
piecewise_ttypes = ("piecewise", "fixed", "ones", "zeros")
uniform_ttypes = ("fixed", "ones", "zeros", "uniform")


class ModifiedTerminalElement(typing.NamedTuple):
    """Modified terminal element."""

    element: basix.ufl._ElementBase
    averaged: str | None
    local_derivatives: tuple[int, ...]
    fc: int


class InterpolatedTableT(typing.NamedTuple):
    """Data for an element table that has to be built for each cell.

    Interpolating an expression that is only linear in an argument brings
    coefficients into the interpolation, so the argument's table depends on the
    cell. It is ``table[q, j...] = sum_p contraction[q, p] * E[p, flat_component, j...]``,
    where ``E`` is the interpolated expression evaluated at the target element's
    interpolation points for each dof of each argument it is linear in. There is
    one dof axis per argument, so an expression bilinear in two arguments gives
    a table that is a dense element tensor block.
    """

    #: The interpolation the table stands for.
    interpolation: ufl.Interpolate
    #: The target element table contracted with the interpolation matrix.
    contraction: npt.NDArray[np.float64]
    #: Component of the interpolated expression that the table takes.
    flat_component: int
    #: Number of degrees of freedom on each dof axis, one per argument.
    dof_dims: tuple[int, ...] = ()


# Values of a table, or the point indices of a quadrature permutation table
TableArray: typing.TypeAlias = npt.NDArray[np.float64] | npt.NDArray[np.int32]


class UniqueTableReferenceT(typing.NamedTuple):
    """Unique table reference."""

    name: str
    values: "TableArray | TensorProductTablePlaceholder"
    is_permuted: (
        bool  # If table is permuted (integral over interior facets) or mixed dimensional integrals.
    )
    ttype: table_types
    # Position and stride of the dofs in the element's dof layout, left at
    # their defaults for 1D tensor-factor tables
    offset: int = 0
    block_size: int = 1
    tensor_factors: list["UniqueTableReferenceT"] | None = None
    # Element dof of each flat tensor product index, if not the index itself
    tensor_permutation: np.typing.NDArray[np.int32] | None = None
    # If not None, `values` holds only the canonical (unpermuted) table,
    # and this table (ttype "index", shape (nperm, num_points), dtype
    # int32) maps (quadrature_permutation value, permuted-point-index) to
    # canonical-point-index -- see `compute_quadrature_permutation_table`.
    # `None` means either not permuted, or permuted but no valid mapping
    # was found (in which case `values` holds the full per-permutation
    # stack directly, exactly as when this field was first introduced).
    quadrature_permutation_table: "UniqueTableReferenceT | None" = None
    #: Set when the table has to be built for each cell rather than tabulated.
    interpolation: InterpolatedTableT | None = None

    @property
    def array(self) -> TableArray:
        """Return the values of a table that has been formed."""
        assert isinstance(self.values, np.ndarray)
        return self.values

    @property
    def has_tensor_factorisation(self) -> bool:
        """If table is a tensor factorization."""
        return self.tensor_factors is not None

    @property
    def is_piecewise(self) -> bool:
        """If constant for each point, but can differ for each entity."""
        return self.ttype in piecewise_ttypes

    @property
    def is_uniform(self) -> bool:
        """If constant for all points and all entities."""
        return self.ttype in uniform_ttypes


def equal_tables(a: npt.ArrayLike, b: npt.ArrayLike, *, rtol: float, atol: float) -> bool:
    """Check if two tables are equal."""
    a = np.asarray(a)
    b = np.asarray(b)
    if a.shape != b.shape:
        return False
    else:
        return np.allclose(a, b, rtol=rtol, atol=atol)


_Scalar = typing.TypeVar("_Scalar", bound=np.generic)


def clamp_table_small_numbers(
    table: npt.NDArray[_Scalar],
    *,
    rtol: float,
    atol: float,
    numbers: Iterable[float] = (-1.0, 0.0, 1.0),
) -> npt.NDArray[_Scalar]:
    """Clamp almost 0,1,-1 values to integers. Returns new table."""
    # Get shape of table and number of columns, defined as the last axis
    table = np.array(table)
    for n in numbers:
        table[np.where(np.isclose(table, n, rtol=rtol, atol=atol))] = n
    return table


# Integral type whose points an expression on each entity type is mapped like
_EXPRESSION_INTEGRAL_TYPES = {
    "cell": "cell",
    "facet": "exterior_facet",
    "ridge": "ridge",
    "peak": "vertex",
}

# Codimension of each entity type an expression can be evaluated on
_ENTITY_CODIM = {"cell": 0, "facet": 1, "ridge": 2, "peak": 3}


class TableValues(typing.TypedDict):
    """Tabulated values of an element, with the component's offset and stride."""

    array: npt.NDArray[np.float64]
    offset: int
    stride: int


def get_ffcx_table_values(
    points: npt.NDArray[np.float64],
    cell: ufl.Cell,
    integral_type: str,
    element: basix.ufl._ElementBase,
    avg: str | None,
    entity_type: entity_types,
    derivative_counts: tuple[int, ...],
    flat_component: int,
    codim: int,
) -> TableValues:
    """Extract values from FFCx element table.

    The returned table contains the values, component offset and stride.
    Its value axes are permutation, entity, quadrature point and dof.
    There is one permutation and, for averages, one value per entity and dof.
    """
    deriv_order = sum(derivative_counts)

    weights = None
    average_points = average_weights = None
    if integral_type in ufl.custom_integral_types:
        # Use quadrature points on cell for analysis in custom integral types
        integral_type = "cell"
        assert not avg

    if integral_type == "expression":
        # Tabulate an expression as the integral over its entity whose points
        # are mapped the same way. A peak, only reachable on a 3D cell, maps
        # as the vertex of a vertex integral.
        integral_type = _EXPRESSION_INTEGRAL_TYPES[entity_type]

    if avg in ("cell", "facet"):
        # Redefine points to compute average tables

        # Make sure this is not called with points, that doesn't make sense
        # assert points is None

        # Not expecting derivatives of averages
        assert not any(derivative_counts)
        assert deriv_order == 0

        # Doesn't matter if it's exterior or interior facet integral,
        # just need a valid integral type to create quadrature rule
        if avg == "cell":
            integral_type = "cell"
        elif avg == "facet":
            integral_type = "exterior_facet"

        if isinstance(element, basix.ufl._QuadratureElement):
            points = element._points
            weights = element._weights
        else:
            # Make quadrature rule and get points and weights
            average_points, average_weights, _ = create_quadrature_points_and_weights(
                integral_type,
                cell,
                element.embedded_superdegree,
                "default",
                [element],
            )

    # Tabulate table of basis functions and derivatives in points for each entity
    tdim = cell.topological_dimension
    entity_dim = integral_type_to_entity_dim(integral_type, tdim)
    num_entities = cell.num_sub_entities(entity_dim)

    # Extract arrays for the right scalar component
    component_tables = []
    component_element, offset, stride = element.get_component_element(flat_component)
    for entity in range(num_entities):
        rule_points, rule_weights = points, weights
        if average_points is not None and average_weights is not None:
            entity_cell = cell.sub_entities(entity_dim)[entity].cellname
            rule_points, rule_weights = average_points[entity_cell], average_weights[entity_cell]
        if codim == 0:
            entity_points = map_integral_points(rule_points, integral_type, cell, entity)
        else:
            # The element is on the entity, whose reference cell holds the points
            entity_points = rule_points
        tbl = component_element.tabulate(deriv_order, entity_points)
        tbl = tbl[basix_index(derivative_counts)]
        if rule_weights is not None:
            tbl = (rule_weights @ tbl / np.sum(rule_weights)).reshape(1, tbl.shape[1])
        component_tables.append(tbl)

    # Loop over entities and fill table blockwise (each block = points x dofs)
    # Reorder axes as (points, dofs) instead of (dofs, points)
    assert len(component_tables) == num_entities
    num_points, num_dofs = component_tables[0].shape
    shape = (1, num_entities, num_points, num_dofs)
    res = np.zeros(shape)
    for entity in range(num_entities):
        res[:, entity, :, :] = component_tables[entity]

    # Basix can return a NumPy integer for mixed-element offsets.
    # pyrefly: ignore[unnecessary-type-conversion]
    return {"array": res, "offset": int(offset), "stride": int(stride)}


def generate_psi_table_name(
    quadrature_rule: QuadratureRule,
    element_counter: int,
    averaged: str | None,
    entity_type: entity_types,
    derivative_counts: tuple[int, ...],
    flat_component: int,
    interpolated_from: int | None = None,
) -> str:
    """Generate a name for the psi table.

    Format:
        FE#[_I#]_C#_D###[_AC|_AF|][_F|V][_Q#], where '#' will be an integer value and:
        - FE is a simple counter to distinguish the various bases, it will be
          assigned in an arbitrary fashion.
        - I marks that the table is an interpolation into FE#, numbered by the
          order the interpolations appear in the integral. Two interpolations
          into the same space would otherwise share a name.
        - C is the component number if any (this does not yet take into account
          tensor valued functions)
        - D is the number of derivatives in each spatial direction if any.
          If the element is defined in 3D, then D012 means d^3(*)/dydz^2.
        - AC marks that the element values are averaged over the cell
        - AF marks that the element values are averaged over the facet
        - F marks that the first array dimension enumerates facets on the cell
        - V marks that the first array dimension enumerates vertices on the cell
        - Q unique ID of quadrature rule, to distinguish between tables
          in a mixed quadrature rule setting
    Args:
        quadrature_rule: The quadrature rule the table is evaluated at.
        element_counter: The number of the element the table is for.
        averaged: The entity the values are averaged over, ``"cell"`` or ``"facet"``,
            or ``None``.
        entity_type: The type of entity the table is evaluated on.
        derivative_counts: The number of derivatives in each reference direction.
        flat_component: The flat component of the table, or ``None``.
        interpolated_from: The number of the interpolation the table is for, or
            ``None`` if it is not for an interpolation.

    Returns:
        The table name.
    """
    name = f"FE{element_counter:d}"
    if interpolated_from is not None:
        name += f"_I{interpolated_from:d}"
    if flat_component is not None:
        name += f"_C{flat_component:d}"
    if any(derivative_counts):
        name += "_D" + "".join(str(d) for d in derivative_counts)
    name += {None: "", "cell": "_AC", "facet": "_AF"}[averaged]
    name += {"cell": "", "facet": "_F", "vertex": "_V", "ridge": "_R", "peak": "_P"}[entity_type]
    name += f"_Q{quadrature_rule.id()}"
    return name


def get_modified_terminal_element(mt: ModifiedTerminal) -> ModifiedTerminalElement | None:
    """Get modified terminal element."""
    terminal = mt.terminal
    gd = mt.global_derivatives
    ld = mt.local_derivatives
    domain = ufl.domain.extract_unique_domain(terminal)
    # Extract element from FormArguments and relevant GeometricQuantities
    # `FormArgument` does not declare `ufl_element`, but its subclasses do.
    if isinstance(terminal, ufl.Argument | ufl.Coefficient | ufl.Interpolate):
        if gd and mt.reference_value:
            raise RuntimeError("Global derivatives of reference values not defined.")
        elif ld and not mt.reference_value:
            raise RuntimeError("Local derivatives of global values not defined.")
        # An interpolation is tabulated in the space it interpolates into. The
        # resulting table is contracted with the interpolation operator in
        # `build_optimized_tables`.
        element = terminal.ufl_element()
        fc = mt.flat_component
    elif isinstance(terminal, ufl.classes.SpatialCoordinate):
        if mt.reference_value:
            raise RuntimeError("Not expecting reference value of x.")
        if gd:
            raise RuntimeError("Not expecting global derivatives of x.")
        assert isinstance(domain, ufl.Mesh)
        element = domain.ufl_coordinate_element()
        if not ld:
            fc = mt.flat_component
        else:
            # Actually the Jacobian expressed as reference_grad(x)
            fc = mt.flat_component  # x-component
            assert len(mt.component) == 1
            assert mt.component[0] == mt.flat_component
    elif isinstance(terminal, ufl.classes.Jacobian):
        if mt.reference_value:
            raise RuntimeError("Not expecting reference value of J.")
        if gd:
            raise RuntimeError("Not expecting global derivatives of J.")
        assert isinstance(domain, ufl.Mesh)
        element = domain.ufl_coordinate_element()
        assert len(mt.component) == 2
        # Translate component J[i,d] to x element context rgrad(x[i])[d]
        fc, d = mt.component  # x-component, derivative
        ld = tuple(sorted((d,) + ld))
    else:
        return None

    assert (mt.averaged is None) or not (ld or gd)
    assert isinstance(domain, ufl.Mesh)
    assert isinstance(element, basix.ufl._ElementBase)

    # Change derivatives format for table lookup
    tdim = domain.topological_dimension
    # The input `ld` is a tuple containing the index access of a recursive application of
    # reference gradient, e.g. [0, 1, 2] means that the modified terminal is
    # a reference_grad(reference_grad(reference_grad(expr)))[0][1][2],
    # we have a derivative in each direction (x, y, z).
    # This is converted into a tuple indicating the counts of derivatives in each direction.
    # This means that if we have a reference_value as a modified terminal, the
    # local_derivatives that we store in the `ModifiedTerminalElement` should be a tuple of
    # length topological dimension with only zeros. This is later used to access the correct
    # table values from `basix.tabulate`.
    # To access the correct table values for a 0D domains, we need this index to be `(0, )`,
    # as `basix.index` does not exist for 0D domains.
    num_derivatives_per_ref_component = 1 if tdim == 0 else tdim
    local_derivatives: tuple[int, ...] = tuple(
        ld.count(i) for i in range(num_derivatives_per_ref_component)
    )
    return ModifiedTerminalElement(element, mt.averaged, local_derivatives, fc)


def permute_quadrature_interval(
    points: npt.NDArray[np.float64], reflections: int = 0
) -> npt.NDArray[np.float64]:
    """Permute quadrature points for an interval."""
    output = points.copy()
    for p in output:
        assert len(p) < 2 or np.isclose(p[1], 0)
        assert len(p) < 3 or np.isclose(p[2], 0)
    for _ in range(reflections):
        for n, p in enumerate(output):
            output[n] = [1 - p[0]]
    return output


def permute_quadrature_triangle(
    points: npt.NDArray[np.float64], reflections: int = 0, rotations: int = 0
) -> npt.NDArray[np.float64]:
    """Permute quadrature points for a triangle."""
    output = points.copy()
    for p in output:
        assert len(p) < 3 or np.isclose(p[2], 0)
    for _ in range(rotations):
        for n, p in enumerate(output):
            output[n] = [p[1], 1 - p[0] - p[1]]
    for _ in range(reflections):
        for n, p in enumerate(output):
            output[n] = [p[1], p[0]]
    return output


def permute_quadrature_quadrilateral(
    points: npt.NDArray[np.float64], reflections: int = 0, rotations: int = 0
) -> npt.NDArray[np.float64]:
    """Permute quadrature points for a quadrilateral."""
    output = points.copy()
    for p in output:
        assert len(p) < 3 or np.isclose(p[2], 0)
    for _ in range(rotations):
        for n, p in enumerate(output):
            output[n] = [p[1], 1 - p[0]]
    for _ in range(reflections):
        for n, p in enumerate(output):
            output[n] = [p[1], p[0]]
    return output


def compute_quadrature_permutation_table(
    permuted_point_sets: Sequence[npt.NDArray[np.float64]], *, rtol: float, atol: float
) -> npt.NDArray[np.int32] | None:
    """Try to express every permuted quadrature-point set as a reordering of the first.

    `permuted_point_sets[0]` is taken as the canonical (unpermuted) point
    set -- true by construction for every caller here, since each of
    `permute_quadrature_interval`/`_triangle`/`_quadrilateral` is a no-op
    at reflections=rotations=0, which is always the first entry.

    Args:
        permuted_point_sets: One point array per orientation variant.
        rtol: Relative tolerance for matching points.
        atol: Absolute tolerance for matching points.

    Returns:
        An `int32[nperm, num_points]` array `idx` such that
        `permuted_point_sets[v][i]` is numerically equal to
        `permuted_point_sets[0][idx[v, i]]`, or `None` if no such mapping
        exists for some variant -- either because some point has no
        (unique) match, or because the matches for a variant are not a
        bijection (which would otherwise silently corrupt the resulting
        table: two distinct permuted points tolerance-matching the same
        canonical point, while some other canonical point goes unmatched).
        `None` means the caller must fall back to tabulating every
        variant directly instead of reconstructing it from the first.
    """
    canonical_points = permuted_point_sets[0]
    num_points = canonical_points.shape[0]
    out = np.empty((len(permuted_point_sets), num_points), dtype=np.int32)
    for v, points in enumerate(permuted_point_sets):
        if points.shape != canonical_points.shape:
            return None
        # close[i, j] is True iff points[i] matches canonical_points[j];
        # one broadcasted comparison for the whole variant instead of one
        # np.isclose call per point.
        close = np.all(
            np.isclose(points[:, None, :], canonical_points[None, :, :], rtol=rtol, atol=atol),
            axis=-1,
        )
        if np.any(close.sum(axis=1) != 1):
            return None
        matches = np.argmax(close, axis=1)
        # A genuine reordering must hit every canonical index exactly once.
        if not np.array_equal(np.sort(matches), np.arange(num_points)):
            return None
        out[v] = matches
    return out


def _tabulate_permutation_group(
    cell: ufl.Cell,
    integral_type: str,
    element: basix.ufl._ElementBase,
    avg: str | None,
    entity_type: entity_types,
    local_derivatives: tuple[int, ...],
    flat_component: int,
    codim: int,
    point_sets: Sequence[npt.NDArray[np.float64]],
    quadrature_permutation_table: "UniqueTableReferenceT | None",
) -> TableValues:
    """Tabulate one canonical table, or every orientation variant, as needed.

    `point_sets[0]` (the canonical, unpermuted points) is always
    tabulated. If `quadrature_permutation_table` is not `None`, that
    canonical table alone is returned (the reordering for every other
    variant is reconstructed later via a cheap gather, see
    `_finalize_table`); this is the whole point of the optimization --
    the expensive re-tabulation of every other variant is skipped
    entirely. Otherwise (the permanent fallback for a quadrature rule
    with no valid reordering, e.g. an explicit `gauss_jacobi` triangle
    rule at degree >= 2, or an arbitrary `"custom"` rule), every variant
    is tabulated and stacked, exactly as before this optimization existed.
    """
    canonical = get_ffcx_table_values(
        point_sets[0],
        cell,
        integral_type,
        element,
        avg,
        entity_type,
        local_derivatives,
        flat_component,
        codim,
    )
    if quadrature_permutation_table is not None:
        return canonical
    variants = [canonical] + [
        get_ffcx_table_values(
            points,
            cell,
            integral_type,
            element,
            avg,
            entity_type,
            local_derivatives,
            flat_component,
            codim,
        )
        for points in point_sets[1:]
    ]
    t = variants[0]
    t["array"] = np.vstack([v["array"] for v in variants])
    return t


def _finalize_table(
    t: TableValues,
    quadrature_permutation_table: UniqueTableReferenceT | None,
    *,
    rtol: float,
    atol: float,
) -> tuple[npt.NDArray[np.float64], table_types, bool, UniqueTableReferenceT | None]:
    """Clamp, classify, and reduce a table's axes.

    `t["array"]` holds either the full `(nperm, entities, points, dofs)`
    stack (when `quadrature_permutation_table` is `None`), or just the
    canonical `(1, entities, points, dofs)` table (when it is not
    `None`). In the latter case, the full stack is reconstructed here via
    a cheap numpy gather -- not by re-tabulating -- purely so the
    classification below (`analyse_table_type`/`is_permuted_table`) runs
    on numerically-identical data to what a real re-tabulation would
    produce: a valid `quadrature_permutation_table` means every permuted
    variant's points are exact reorderings of the canonical points, and
    evaluating any basis function at the same (reordered) input always
    gives the same output, so the gathered reconstruction and a true
    re-tabulation agree by construction, not by approximation.

    Returns the (possibly axis-reduced) table, its ttype, whether it is
    genuinely permuted, and the `quadrature_permutation_table` to keep
    (dropped, i.e. returned as `None`, if the table turned out not to be
    permuted after all -- e.g. a low-order table whose single quadrature
    point is invariant under every orientation variant).
    """
    array = clamp_table_small_numbers(t["array"], rtol=rtol, atol=atol)
    if quadrature_permutation_table is None:
        full = array
    else:
        idx = quadrature_permutation_table.values
        full = array[0][:, idx, :].transpose(1, 0, 2, 3)
    tabletype = analyse_table_type(full, rtol=rtol, atol=atol)

    if tabletype in piecewise_ttypes:
        # Reduce table to dimension 1 along num_points axis in generated code
        array = array[:, :, :1, :]
        full = full[:, :, :1, :]
    if tabletype in uniform_ttypes:
        # Reduce table to dimension 1 along num_entities axis in generated code
        array = array[:, :1, :, :]
        full = full[:, :1, :, :]
    is_permuted = is_permuted_table(full, rtol=rtol, atol=atol)
    if not is_permuted:
        # Reduce table along num_perms axis
        array = array[:1, :, :, :]
        quadrature_permutation_table = None
    return array, tabletype, is_permuted, quadrature_permutation_table


def interpolated_elements(interpolation: ufl.Interpolate) -> tuple[basix.ufl._ElementBase, ...]:
    """Get the elements whose dofs the tables of an interpolation are indexed by.

    One for each argument the interpolated expression is linear in, ordered by
    argument number, see `modified_terminal_arguments`.

    Args:
        interpolation: The interpolation.
    """
    elements = []
    for argument in modified_terminal_arguments(interpolation):
        element = argument.ufl_function_space().ufl_element()
        assert isinstance(element, basix.ufl._ElementBase)
        elements.append(element)
    return tuple(elements)


def _interpolation_operator(
    interpolation: ufl.Interpolate, flat_component: int
) -> npt.NDArray[np.float64]:
    """Build the reference interpolation operator of an interpolation.

    Args:
        interpolation: The interpolation.
        flat_component: The flat component the table is for, of the target and,
            as both have the same block size, of the source.

    Returns:
        The matrix mapping the dofs a component table of the source element is
        indexed by onto those of the interpolation target element.
    """
    target_element = interpolation.ufl_element()
    assert isinstance(target_element, basix.ufl._ElementBase)
    # The elements whose dofs the component tables are indexed by. Compile-time
    # tables are rank 1, and source and target have the same block size.
    (dof_element,) = interpolated_elements(interpolation)
    source, _, _ = dof_element.get_component_element(flat_component)
    target, _, _ = target_element.get_component_element(flat_component)
    return basix.compute_interpolation_operator(source.basix_element, target.basix_element)


def _tabulate_tensor_product_table(
    points: npt.NDArray[np.float64],
    cell: ufl.Cell,
    element: basix.ufl._ElementBase,
    local_derivatives: tuple[int, ...],
    flat_component: int,
    rtol: float,
    atol: float,
) -> npt.NDArray[np.float64]:
    """Build a deferred cell table in the element's own dof order."""
    table = get_ffcx_table_values(
        points, cell, "cell", element, None, "cell", local_derivatives, flat_component, 0
    )
    return clamp_table_small_numbers(table["array"], rtol=rtol, atol=atol)


def build_optimized_tables(
    quadrature_rule: QuadratureRule,
    cell: ufl.Cell | None,
    integral_type: supported_integral_types | typing.Literal["expression"],
    entity_type: entity_types,
    modified_terminals: typing.Iterable[ModifiedTerminal],
    existing_tables: dict[str, TableArray],
    use_sum_factorization: bool,
    is_mixed_dim: bool,
    *,
    rtol: float,
    atol: float,
) -> dict[str | ModifiedTerminal, UniqueTableReferenceT]:
    """Build the element tables needed for a list of modified terminals.

    Args:
        quadrature_rule: The quadrature rule used for the tables.
        cell: The cell type of the domain the tables will be used with.
        entity_type: The entity type (vertex,edge,facet,cell) that the tables are evaluated for.
        integral_type: The type of integral the tables are used for.
        modified_terminals: Ordered sequence of unique modified terminals
        existing_tables: Register of tables that already exist and reused.
        use_sum_factorization: Use sum factorization for tensor product elements.
        is_mixed_dim: Mixed dimensionality of the domain.
        rtol: Relative tolerance for comparing table values, and for
            clamping them to -1, 0 or 1.
        atol: Absolute tolerance for comparing table values, and for
            clamping them to -1, 0 or 1.

    Returns:
        Dictionary mapping each modified terminal to the a unique table reference.
        If ``use_sum_factorization`` is turned on, the map also contains the map
        from the unique table reference for the tensor product factorization
        to the name of the modified terminal.
    """
    # Add to element tables
    analysis = {}
    for mt in modified_terminals:
        res = get_modified_terminal_element(mt)
        if res:
            analysis[mt] = res
    if cell is None:
        # An expression without a domain, such as a literal, needs no tables
        if analysis:
            raise ValueError("Element tables are needed, but there is no cell to evaluate them on.")
        return {}
    # Build element numbering using topological ordering so subelements
    # get priority
    all_elements = [res[0] for res in analysis.values()]
    # Number the interpolations by the order they appear in, so that two
    # interpolations into the same space get different table names.
    interpolations = dict.fromkeys(
        mt.terminal for mt in modified_terminals if isinstance(mt.terminal, ufl.Interpolate)
    )
    interpolation_numbers = {interpolation: i for i, interpolation in enumerate(interpolations)}

    unique_elements = ufl.algorithms.sort_elements(
        set(ufl.algorithms.analysis.extract_sub_elements(all_elements))
    )
    element_numbers = {element: i for i, element in enumerate(unique_elements)}
    mt_tables: dict[str | ModifiedTerminal, UniqueTableReferenceT] = {}

    _existing_tables = existing_tables.copy()

    all_tensor_factors: list[UniqueTableReferenceT] = []
    deferred_tables: dict[tuple[tuple[str, ...], bytes | None], UniqueTableReferenceT] = {}
    quadrature_factors = quadrature_rule.tensor_factors
    tensor_n = 0

    # Memoized per call: `cell`/`entity_type`/`quadrature_rule` are fixed
    # for the whole call, and exactly one of the branches below (keyed by
    # `cache_key`) is reachable for any given call, so every modified
    # terminal that reaches a given branch shares the identical
    # quadrature-permutation table.
    _quadrature_permutation_tables: dict[str, UniqueTableReferenceT | None] = {}

    def _get_quadrature_permutation_table(
        cache_key: str, point_sets: Sequence[npt.NDArray[np.float64]]
    ) -> UniqueTableReferenceT | None:
        if cache_key not in _quadrature_permutation_tables:
            idx = compute_quadrature_permutation_table(point_sets, rtol=rtol, atol=atol)
            if idx is None:
                qpt = None
            else:
                qpt = UniqueTableReferenceT(
                    name=f"QPT{quadrature_rule.id()}",
                    values=idx,
                    is_permuted=False,
                    ttype="index",
                )
                mt_tables[qpt.name] = qpt
            _quadrature_permutation_tables[cache_key] = qpt
        return _quadrature_permutation_tables[cache_key]

    for mt, (element, avg, local_derivatives, flat_component) in analysis.items():
        # Generate table and store table name with modified terminal

        # The element whose dofs the table is indexed by. For an interpolation
        # this is the argument's element, not the element that is tabulated.
        interpolation = mt.terminal if isinstance(mt.terminal, ufl.Interpolate) else None
        dof_elements = () if interpolation is None else interpolated_elements(interpolation)
        dof_element = element if interpolation is None else dof_elements[0]
        interpolated_from = None if interpolation is None else interpolation_numbers[interpolation]
        # Offset of the dofs restricted to "-". For an interpolation these are
        # the dofs of the argument it interpolates.
        cell_offset = 0
        if mt.restriction == "-" and isinstance(
            mt.terminal, ufl.classes.FormArgument | ufl.Interpolate
        ):
            cell_offset = dof_element.dim

        # Build name for this particular table
        element_number = element_numbers[element]
        name = generate_psi_table_name(
            quadrature_rule,
            element_number,
            avg,
            entity_type,
            local_derivatives,
            flat_component,
            interpolated_from,
        )

        # FIXME - currently just recalculate the tables every time,
        # only reusing them if they match numerically.
        # It should be possible to reuse the cached tables by name, but
        # the dofmap offset may differ due to restriction.

        tdim = cell.topological_dimension
        codim = tdim - element.cell.topological_dimension
        assert codim >= 0
        if integral_type == "expression":
            # An evaluation entity maps to a *cell* of the element's mesh
            entity_codim = _ENTITY_CODIM[entity_type]
            if codim not in (0, entity_codim):
                raise ValueError(
                    f"Cannot evaluate an expression on {entity_type}s (codimension "
                    f"{entity_codim}) with data on a mesh of codimension {codim}. Data "
                    "on another mesh must live on the entities evaluated over."
                )
        elif codim > 2:
            raise RuntimeError("Codimension > 2 isn't supported.")

        tensor_factors: list[UniqueTableReferenceT] | None = None
        unclamped_factors: list[npt.NDArray[np.float64]] = []
        tensor_perm = None
        if (
            use_sum_factorization
            and quadrature_factors is not None
            # The table of an interpolation is contracted with the
            # interpolation operator, which the 1D tables of its target
            # element leave out, so it is accessed whole.
            and interpolation is None
            and (factorisation := tensor_product_factorisation(element)) is not None
        ):
            factors, tensor_perm = factorisation
            factors_for_mt: list[UniqueTableReferenceT] = []
            for i, factor in enumerate(factors):
                pts = quadrature_factors[i][0]
                d = local_derivatives[i]
                # Basix converts the points to the element's dtype.
                sub_tbl = factor.tabulate(d, pts)[d]  # pyrefly: ignore [bad-argument-type]
                sub_tbl = sub_tbl.reshape(1, 1, sub_tbl.shape[0], sub_tbl.shape[1])
                unclamped_factors.append(sub_tbl)
                # Apply the full table's tolerances to its factors too, so
                # tabulation round-off does not hide exact zeros and units.
                sub_tbl = clamp_table_small_numbers(sub_tbl, rtol=rtol, atol=atol)
                for tensor_factor in all_tensor_factors:
                    if equal_tables(tensor_factor.values, sub_tbl, rtol=rtol, atol=atol):
                        factors_for_mt.append(tensor_factor)
                        break
                else:
                    ut = UniqueTableReferenceT(
                        name=f"FE_TF{tensor_n}_Q{quadrature_rule.id()}",
                        values=sub_tbl,
                        ttype="tensor_factor",
                        is_permuted=False,
                    )
                    all_tensor_factors.append(ut)
                    factors_for_mt.append(ut)
                    mt_tables[ut.name] = ut
                    tensor_n += 1
            tensor_factors = factors_for_mt

        if (
            tensor_factors is not None
            and integral_type == "cell"
            and codim == 0
            and not avg
            and not is_mixed_dim
        ):
            # Derive the type and shape from the 1D factors. Tabulate the full
            # table only if a kernel ends up accessing it without its factors.
            _, offset, stride = element.get_component_element(flat_component)
            offset += cell_offset
            # Share identical deferred tables across components just as for
            # ordinary tables. Include the dof order for whole-table accesses.
            permutation = None if tensor_perm is None else tensor_perm.tobytes()
            signature = (tuple(f.name for f in tensor_factors), permutation)
            if (reference := deferred_tables.get(signature)) is not None:
                mt_tables[mt] = reference._replace(offset=offset, block_size=stride)
                continue
            # Clamping the factors isn't clamping their product, so derive the
            # type from the unclamped factors.
            tabletype = analyse_tensor_product_table_type(
                unclamped_factors,
                tensor_perm is not None,
                rtol=rtol,
                atol=atol,
            )
            points = quadrature_rule.points
            if tabletype in piecewise_ttypes:
                points = points[:1]
            shape = (1, 1, points.shape[0], math.prod(f.values.shape[-1] for f in tensor_factors))
            tabulate = functools.partial(
                _tabulate_tensor_product_table,
                points,
                cell,
                element,
                local_derivatives,
                flat_component,
                rtol,
                atol,
            )
            mt_tables[mt] = UniqueTableReferenceT(
                name=name,
                values=TensorProductTablePlaceholder(shape, tabulate),
                offset=offset,
                block_size=stride,
                ttype=tabletype,
                is_permuted=False,
                tensor_factors=tensor_factors,
                tensor_permutation=tensor_perm,
            )
            deferred_tables[signature] = mt_tables[mt]
            continue

        t: TableValues
        # Only permute quadrature rules for interior facets integrals and for
        # the codim zero element in mixed-dimensional integrals. The latter is
        # needed because a cell may see its sub-entities as being oriented
        # differently to their global orientation
        quadrature_permutation_table = None
        if (
            integral_type == "interior_facet"
            or integral_type == "ridge"
            or (is_mixed_dim and codim == 0)
            or (integral_type == "expression" and entity_type in ("facet", "ridge"))
        ):
            if entity_type == "facet":
                if tdim == 1 or codim == 1:
                    # Do not add permutations if codim-1 as facets have already gotten a global
                    # orientation in DOLFINx
                    t = get_ffcx_table_values(
                        quadrature_rule.points,
                        cell,
                        integral_type,
                        element,
                        avg,
                        entity_type,
                        local_derivatives,
                        flat_component,
                        codim,
                    )
                elif tdim == 2:
                    point_sets = [
                        permute_quadrature_interval(quadrature_rule.points, ref) for ref in range(2)
                    ]
                    quadrature_permutation_table = _get_quadrature_permutation_table(
                        "facet_interval", point_sets
                    )
                    t = _tabulate_permutation_group(
                        cell,
                        integral_type,
                        element,
                        avg,
                        entity_type,
                        local_derivatives,
                        flat_component,
                        codim,
                        point_sets,
                        quadrature_permutation_table,
                    )
                elif tdim == 3:
                    cell_type = cell.cellname
                    if cell_type == "tetrahedron":
                        point_sets = [
                            permute_quadrature_triangle(quadrature_rule.points, ref, rot)
                            for rot in range(3)
                            for ref in range(2)
                        ]
                        quadrature_permutation_table = _get_quadrature_permutation_table(
                            "facet_triangle", point_sets
                        )
                        t = _tabulate_permutation_group(
                            cell,
                            integral_type,
                            element,
                            avg,
                            entity_type,
                            local_derivatives,
                            flat_component,
                            codim,
                            point_sets,
                            quadrature_permutation_table,
                        )
                    elif cell_type == "hexahedron":
                        point_sets = [
                            permute_quadrature_quadrilateral(quadrature_rule.points, ref, rot)
                            for rot in range(4)
                            for ref in range(2)
                        ]
                        quadrature_permutation_table = _get_quadrature_permutation_table(
                            "facet_quadrilateral", point_sets
                        )
                        t = _tabulate_permutation_group(
                            cell,
                            integral_type,
                            element,
                            avg,
                            entity_type,
                            local_derivatives,
                            flat_component,
                            codim,
                            point_sets,
                            quadrature_permutation_table,
                        )
                    else:
                        raise NotImplementedError(
                            f"Cannot build a permuted element table for a facet of a {cell_type}."
                        )
                else:
                    raise NotImplementedError(
                        f"Cannot build a permuted element table for a facet at tdim {tdim}."
                    )
            elif entity_type == "ridge":
                if tdim < 3 or codim == 2 or (integral_type == "ridge" and not is_mixed_dim):
                    # No permutation is needed when the ridge is a vertex
                    # (tdim < 3), when the element is on the ridges
                    # themselves (codim 2, the entity is the cell), or for
                    # a single-domain ridge integral, where each ridge is
                    # integrated once and there is no other ordering to
                    # agree with. An expression is excluded: its caller
                    # chooses the entities, so its points follow the global
                    # ridge orientation as they do for facets.
                    t = get_ffcx_table_values(
                        quadrature_rule.points,
                        cell,
                        integral_type,
                        element,
                        avg,
                        entity_type,
                        local_derivatives,
                        flat_component,
                        codim,
                    )
                else:
                    point_sets = [
                        permute_quadrature_interval(quadrature_rule.points, ref) for ref in range(2)
                    ]
                    quadrature_permutation_table = _get_quadrature_permutation_table(
                        "ridge_interval", point_sets
                    )
                    t = _tabulate_permutation_group(
                        cell,
                        integral_type,
                        element,
                        avg,
                        entity_type,
                        local_derivatives,
                        flat_component,
                        codim,
                        point_sets,
                        quadrature_permutation_table,
                    )
            elif entity_type == "peak":
                # A vertex has a single orientation, so nothing to permute
                t = get_ffcx_table_values(
                    quadrature_rule.points,
                    cell,
                    integral_type,
                    element,
                    avg,
                    entity_type,
                    local_derivatives,
                    flat_component,
                    codim,
                )
            else:
                raise NotImplementedError(
                    f"Cannot build a permuted element table for integral type {integral_type!r} "
                    f"with entity type {entity_type!r} at codimension {codim}."
                )
        else:
            t = get_ffcx_table_values(
                quadrature_rule.points,
                cell,
                integral_type,
                element,
                avg,
                entity_type,
                local_derivatives,
                flat_component,
                codim,
            )
        if interpolation is not None and interpolation_has_runtime_table(interpolation):
            # The interpolated expression brings coefficients along, so the
            # table is only known per cell. Contract the target table with the
            # interpolation matrix here; the generated code contracts that with
            # the expression evaluated at the interpolation points.
            # The contraction is that of the first entity, which only holds
            # for tables evaluated in the cell.
            if entity_type != "cell" or integral_type not in ("cell", "expression"):
                raise NotImplementedError(
                    "Interpolating an expression that is only linear in the argument is "
                    "only supported in cell integrals and in expressions evaluated in "
                    f"cells, not for {integral_type} on {entity_type}s."
                )
            # The table is read by quadrature point, see `ttype` below, which
            # the single row of an averaged table has none of.
            if avg:
                raise NotImplementedError(
                    "Averaging an interpolation of an expression that is only linear "
                    "in the argument is not supported."
                )
            component_element, _, _ = element.get_component_element(flat_component)
            interpolation_matrix = component_element.basix_element.interpolation_matrix
            contraction = t["array"][0, 0] @ interpolation_matrix
            dof_dims = tuple(dof.dim for dof in dof_elements)
            mt_tables[mt] = UniqueTableReferenceT(
                name=name,
                # A placeholder of the leading dof axis' extent: the values are
                # filled per cell, and a rank 2 table is read directly rather
                # than through `table_access`.
                values=np.zeros((1, 1, contraction.shape[0], dof_dims[0])),
                offset=0,
                block_size=1,
                # Same for every entity, but varies with the quadrature point.
                ttype="uniform",
                is_permuted=False,
                interpolation=InterpolatedTableT(
                    interpolation, contraction, flat_component, dof_dims
                ),
            )
            continue

        if interpolation is not None:
            # Interpolation is linear in the argument, so its table is the
            # target space table contracted with the reference interpolation
            # operator. The dof axis then runs over the argument's own dofs, so
            # the offset and stride into the dof array are its element's.
            _, source_offset, source_stride = dof_element.get_component_element(flat_component)
            t = {
                "array": t["array"] @ _interpolation_operator(interpolation, flat_component),
                "offset": source_offset,
                "stride": source_stride,
            }

        # Clean up, classify, and reduce axes -- see `_finalize_table` for
        # why this gives identical results whether or not
        # `quadrature_permutation_table` is in play.
        tbl, tabletype, is_permuted, quadrature_permutation_table = _finalize_table(
            t, quadrature_permutation_table, rtol=rtol, atol=atol
        )

        # Check for existing identical table
        is_new_table = True
        for table_name in _existing_tables:
            if equal_tables(tbl, _existing_tables[table_name], rtol=rtol, atol=atol):
                name = table_name
                tbl = _existing_tables[name]
                is_new_table = False
                break

        if is_new_table:
            _existing_tables[name] = tbl

        offset = cell_offset + t["offset"]
        block_size = t["stride"]
        # tables is just np.arrays, mt_tables hold metadata too
        mt_tables[mt] = UniqueTableReferenceT(
            name=name,
            values=tbl,
            offset=offset,
            block_size=block_size,
            ttype=tabletype,
            is_permuted=is_permuted,
            tensor_factors=tensor_factors,
            tensor_permutation=tensor_perm,
            quadrature_permutation_table=quadrature_permutation_table,
        )
    return mt_tables


def is_zeros_table(table: npt.NDArray[np.floating], *, rtol: float, atol: float) -> bool:
    """Check if table values are all zero."""
    return bool(
        np.prod(table.shape) == 0 or np.allclose(table, np.zeros(table.shape), rtol=rtol, atol=atol)
    )


def is_ones_table(table: npt.NDArray[np.floating], *, rtol: float, atol: float) -> bool:
    """Check if table values are all one."""
    return np.allclose(table, np.ones(table.shape), rtol=rtol, atol=atol)


def is_quadrature_table(table: npt.NDArray[np.floating], *, rtol: float, atol: float) -> bool:
    """Check if table is a quadrature table."""
    _, num_entities, num_points, num_dofs = table.shape
    Id = np.eye(num_points)
    return num_points == num_dofs and all(
        np.allclose(table[0, i, :, :], Id, rtol=rtol, atol=atol) for i in range(num_entities)
    )


def is_permuted_table(table: npt.NDArray[np.floating], *, rtol: float, atol: float) -> bool:
    """Check if table is permuted."""
    return not all(
        np.allclose(table[0, :, :, :], table[i, :, :, :], rtol=rtol, atol=atol)
        for i in range(1, table.shape[0])
    )


def is_piecewise_table(table: npt.NDArray[np.floating], *, rtol: float, atol: float) -> bool:
    """Check if table is piecewise."""
    return all(
        np.allclose(table[0, :, 0, :], table[0, :, i, :], rtol=rtol, atol=atol)
        for i in range(1, table.shape[2])
    )


def is_uniform_table(table: npt.NDArray[np.floating], *, rtol: float, atol: float) -> bool:
    """Check if table is uniform."""
    return all(
        np.allclose(table[0, 0, :, :], table[0, i, :, :], rtol=rtol, atol=atol)
        for i in range(1, table.shape[1])
    )


def analyse_tensor_product_table_type(
    factors: Sequence[npt.NDArray[np.float64]],
    permuted_dofs: bool = False,
    *,
    rtol: float,
    atol: float,
) -> table_types:
    """Analyse the type of a cell table from the 1D tables it's the tensor product of.

    Gives the type `analyse_table_type` would find for the full table,
    which has a single entity and permutation, after clamping, without
    forming it. The factors must not be clamped: a product of entries can
    exceed the tolerance even when one of them is below it. A factor counts
    as constant, or as the identity, only within a tolerance tight enough
    for the full table, so in borderline cases the result may be "uniform"
    where the full table would be piecewise. If the full table's dofs are
    permuted from the factors' order, it is not a quadrature table.
    """
    maxima = [float(np.max(np.abs(factor), initial=0.0)) for factor in factors]
    # Every product clamps to zero if the largest one does
    if math.prod(maxima) <= atol:
        return "zeros"
    # A change in one factor changes the product by at most that change times
    # the other factors' maxima. Bound each factor's change so the product's
    # total change, over all factors, is within atol.
    tolerances = [
        atol / (len(factors) * math.prod(maxima[:i] + maxima[i + 1 :])) for i in range(len(factors))
    ]
    if all(
        is_piecewise_table(factor, rtol=0.0, atol=tol)
        for factor, tol in zip(factors, tolerances, strict=True)
    ):
        # The full table is constant over the points, with this row
        row = np.ones(1)
        for factor in factors:
            row = np.kron(row, factor[0, 0, 0, :])
        return analyse_table_type(row.reshape(1, 1, 1, -1), rtol=rtol, atol=atol)
    if not permuted_dofs and all(
        is_quadrature_table(factor, rtol=0.0, atol=tol)
        for factor, tol in zip(factors, tolerances, strict=True)
    ):
        return "quadrature"
    return "uniform"


class TensorProductTablePlaceholder:
    """Stand-in for a tensor product table that isn't formed.

    It has the shape of the table, but reading its values raises: code
    generation reads the values of the 1D tensor factors instead.
    """

    def __init__(
        self, shape: tuple[int, ...], tabulate: typing.Callable[[], npt.NDArray[np.float64]]
    ):
        """Initialise."""
        self.shape = shape
        self._tabulate = tabulate

    def materialize(self) -> npt.NDArray[np.float64]:
        """Tabulate the full table when the kernel needs it."""
        table = self._tabulate()
        assert table.shape == self.shape
        return table

    def _values_not_formed(self) -> typing.NoReturn:
        raise RuntimeError(
            "The values of a tensor product table aren't formed; use its tensor factors."
        )

    def __array__(self, *args: object, **kwargs: object) -> typing.NoReturn:
        """Raise: the values aren't formed."""
        self._values_not_formed()

    def __getitem__(self, key: object) -> typing.NoReturn:
        """Raise: the values aren't formed."""
        self._values_not_formed()


def analyse_table_type(table: npt.NDArray[np.floating], *, rtol: float, atol: float) -> table_types:
    """Analyse table type."""
    if is_zeros_table(table, rtol=rtol, atol=atol):
        # Table is empty or all values are 0.0
        ttype = "zeros"
    elif is_ones_table(table, rtol=rtol, atol=atol):
        # All values are 1.0
        ttype = "ones"
    elif is_quadrature_table(table, rtol=rtol, atol=atol):
        # Identity matrix mapping points to dofs (separately on each entity)
        ttype = "quadrature"
    else:
        # Equal for all points on a given entity
        piecewise = is_piecewise_table(table, rtol=rtol, atol=atol)
        uniform = is_uniform_table(table, rtol=rtol, atol=atol)

        if piecewise and uniform:
            # Constant for all points and all entities
            ttype = "fixed"
        elif piecewise:
            # Constant for all points on each entity separately
            ttype = "piecewise"
        elif uniform:
            # Equal on all entities
            ttype = "uniform"
        else:
            # Varying over points and entities
            ttype = "varying"
    return ttype
