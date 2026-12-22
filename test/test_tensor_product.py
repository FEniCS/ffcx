# Copyright (C) 2023 Igor A. Baratta
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later

import itertools
import math
import re
import sys

import basix.ufl
import numpy as np
import pytest
import ufl

import ffcx.analysis
import ffcx.codegeneration.jit
import ffcx.compiler
import ffcx.ir.elementtables
import ffcx.ir.representation
import ffcx.options
from ffcx.codegeneration.utils import dtype_to_c_type, dtype_to_scalar_dtype
from ffcx.compiler import compile_ufl_objects
from ffcx.element_interface import basix_index
from ffcx.ir.elementtables import (
    TensorProductTablePlaceholder,
    analyse_table_type,
    analyse_tensor_product_table_type,
    clamp_table_small_numbers,
)

# Defaults of the table_rtol and table_atol options
TABLE_TOL = {"rtol": 1e-6, "atol": 1e-9}


def cell_to_gdim(cell_type):
    """Return geometric dimension of cell."""
    if cell_type == basix.CellType.quadrilateral:
        return 2
    elif cell_type == basix.CellType.hexahedron:
        return 3
    else:
        raise NotImplementedError


def create_tensor_product_element(cell_type, degree, variant, shape=None):
    """Create tensor product element."""
    family = basix.ElementFamily.P
    return basix.ufl.element(
        family,
        cell_type,
        degree,
        variant,
        shape=shape,
        dof_ordering=basix.finite_element.tp_dof_ordering(family, cell_type, degree),
    )


# Sum factorise whenever possible, however few the dofs, to test the contraction
FORCE_SUM_FACTORISATION = {"sum_factorization": "always"}


def jit_compile(forms, options, compile_args, cache_dir):
    """Compile forms into a module."""
    compiled_forms, module, _ = ffcx.codegeneration.jit.compile_forms(
        forms, cache_dir=cache_dir, options=options, cffi_extra_compile_args=compile_args or []
    )
    for f, compiled_f in zip(forms, compiled_forms):
        assert compiled_f.rank == len(f.arguments())
    return compiled_forms, module


def generate_kernel(forms, dtype, options, compile_args=None, cache_dir=None):
    """Generate the kernel of the first of some forms."""
    if cache_dir is None:
        # use a different cache directory for each option
        sf = ffcx.options.get_options(options)["sum_factorization"]
        cache_dir = f"./ffcx-cache-{sf}"
    compiled_forms, module = jit_compile(forms, options, compile_args, cache_dir)
    return cell_kernel(compiled_forms[0], module, dtype), module


def cell_kernel(compiled_form, module, dtype):
    """Return the kernel of the default cell integral of a compiled form."""
    offsets = compiled_form.form_integral_offsets
    cell = module.lib.cell
    assert offsets[cell + 1] - offsets[cell] == 1
    assert compiled_form.form_integral_ids[offsets[cell]] == -1
    return getattr(compiled_form.form_integrals[offsets[cell]], f"tabulate_tensor_{dtype}")


@pytest.mark.parametrize("dtype", ["float32", "float64"])
@pytest.mark.parametrize("P", [1, 2, 3])
@pytest.mark.parametrize("cell_type", [basix.CellType.quadrilateral, basix.CellType.hexahedron])
def test_bilinear_form(dtype, P, cell_type):
    gdim = cell_to_gdim(cell_type)
    element = create_tensor_product_element(cell_type, P, basix.LagrangeVariant.gll_warped)
    coords = create_tensor_product_element(
        cell_type, 1, basix.LagrangeVariant.gll_warped, shape=(gdim,)
    )
    mesh = ufl.Mesh(coords)
    V = ufl.FunctionSpace(mesh, element)

    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    a = ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx

    ndofs = element.dim

    A = np.zeros((ndofs, ndofs), dtype=dtype)
    w = np.array([], dtype=dtype)
    c = np.array([], dtype=dtype)

    xdtype = dtype_to_scalar_dtype(dtype)
    if cell_type == basix.CellType.quadrilateral:
        coords = np.array(
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]], dtype=xdtype
        )
    elif cell_type == basix.CellType.hexahedron:
        coords = np.array(
            [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 1.0],
                [0.0, 1.0, 1.0],
                [1.0, 1.0, 1.0],
            ],
            dtype=xdtype,
        )

    c_type = dtype_to_c_type(dtype)
    c_xtype = dtype_to_c_type(xdtype)
    kernel, module = generate_kernel(
        [a], dtype, options={"scalar_type": dtype, "sum_factorization": "never"}
    )
    ffi = module.ffi
    kernel(
        ffi.cast(f"{c_type} *", A.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )

    # Use sum factorization
    A1 = np.zeros((ndofs, ndofs), dtype=dtype)
    kernel, module = generate_kernel(
        [a], dtype, options={"scalar_type": dtype, "sum_factorization": "always"}
    )
    ffi = module.ffi
    kernel(
        ffi.cast(f"{c_type} *", A1.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )

    np.testing.assert_allclose(A, A1, rtol=1e-6, atol=1e-6)


def distorted_cell(cell_type, dtype):
    """Vertices of a non-affine cell."""
    if cell_type == basix.CellType.quadrilateral:
        coords = [[0.0, 0.0, 0.0], [1.2, 0.1, 0.0], [0.1, 0.9, 0.0], [1.3, 1.4, 0.0]]
    else:
        coords = [
            [x + 0.1 * y * z, y + 0.05 * x, z + 0.1 * x * y]
            for z in (0, 1)
            for y in (0, 1)
            for x in (0, 1)
        ]
    return np.array(coords, dtype=dtype)


def sum_factorisation_forms(cell_type, P, entity_ordered=False):
    """Forms covering the cases of a sum-factorised contraction.

    With entity_ordered, the elements number their dofs by entity, as
    `basix.ufl.element` does, instead of in tensor product order.

    Returns a map from name to form and the number of coefficient values.
    """
    gdim = cell_to_gdim(cell_type)
    variant = basix.LagrangeVariant.gll_warped

    def element(degree, shape=None):
        if entity_ordered:
            return basix.ufl.element("P", cell_type, degree, lagrange_variant=variant, shape=shape)
        return create_tensor_product_element(cell_type, degree, variant, shape)

    mesh = ufl.Mesh(element(1, (gdim,)))
    V = ufl.FunctionSpace(mesh, element(P))
    W = ufl.FunctionSpace(mesh, element(P, (gdim,)))
    Q = ufl.FunctionSpace(mesh, element(P + 1))
    DG0 = ufl.FunctionSpace(mesh, basix.ufl.element("DG", cell_type.name, 0))
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    uw, vw = ufl.TrialFunction(W), ufl.TestFunction(W)
    f = ufl.Coefficient(V)
    fw = ufl.Coefficient(W)
    g = ufl.Coefficient(Q)
    x = ufl.SpatialCoordinate(mesh)
    nf = V.ufl_element().dim
    return {
        "mass": (u * v * ufl.dx, 0),
        "laplace": (ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx, 0),
        "mixed_derivative": (ufl.inner(u.dx(0), v.dx(gdim - 1)) * ufl.dx, 0),
        "coefficient_mass": (ufl.inner(f * u, v) * ufl.dx, nf),
        "sin_coefficient": (ufl.sin(f) * u.dx(0) * v * ufl.dx, nf),
        "vector_laplace": (ufl.inner(ufl.grad(uw), ufl.grad(vw)) * ufl.dx, 0),
        "elasticity": (
            ufl.inner(ufl.sym(ufl.grad(uw)), ufl.sym(ufl.grad(vw))) * ufl.dx
            + ufl.div(uw) * ufl.div(vw) * ufl.dx,
            0,
        ),
        "mixed_spaces": (ufl.TrialFunction(Q) * v * ufl.dx, 0),
        "linear": (ufl.sin(x[0]) * f * v * ufl.dx, nf),
        "linear_gradient": (ufl.inner(ufl.grad(f), ufl.grad(v)) * ufl.dx, nf),
        "vector_coefficient_gradient": (
            ufl.inner(ufl.grad(fw), ufl.grad(vw)) * ufl.dx,
            W.ufl_element().dim,
        ),
        "two_coefficients": (ufl.inner(f * g, v) * ufl.dx, nf + Q.ufl_element().dim),
        # The value and derivative of f share a stage of their evaluation
        "coefficient_and_derivative": ((f + f.dx(0)) * v * ufl.dx, nf),
        "non_tensor_product_argument": (ufl.TrialFunction(DG0) * v * ufl.dx, 0),
    }


def tabulate_kernel(kernel, module, form, num_coefficients, cell_type, dtype, w=None):
    """Tabulate the cell integral kernel of a form on a distorted cell.

    The coefficient values are ``w``, or spread over [0.3, 1.7] if not given.
    """
    xdtype = dtype_to_scalar_dtype(dtype)
    coords = distorted_cell(cell_type, xdtype)
    coordinate_element = form.ufl_domain().ufl_coordinate_element().sub_elements[0].basix_element
    if coordinate_element.degree > 1:
        # The Q1 map of the distorted cell, at the coordinate element's nodes
        q1 = basix.create_element(basix.ElementFamily.P, cell_type, 1)
        phi = q1.tabulate(0, coordinate_element.points)[0, :, :, 0]
        coords = np.ascontiguousarray(phi @ coords, dtype=xdtype)
    A = np.zeros(
        math.prod(a.ufl_function_space().ufl_element().dim for a in form.arguments()), dtype
    )
    if w is None:
        w = np.linspace(0.3, 1.7, max(num_coefficients, 1))
    w = np.asarray(w).astype(dtype)
    c = np.zeros(1, dtype=dtype)
    ffi = module.ffi
    c_type, c_xtype = dtype_to_c_type(dtype), dtype_to_c_type(xdtype)
    kernel(
        ffi.cast(f"{c_type} *", A.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.NULL,
        ffi.NULL,
        ffi.NULL,
    )
    return A


def assert_close(A, A_ref):
    """Check an element tensor matches a reference."""
    np.testing.assert_allclose(A, A_ref, rtol=1e-12, atol=1e-12 * np.max(np.abs(A_ref)))


def assert_kernels_match(kernels, form, num_coefficients, cell_type, dtype):
    """Check the kernels of a cell integral, by the fused loop and by sum factorisation, match."""
    A_ref, A = (
        tabulate_kernel(kernel, module, form, num_coefficients, cell_type, dtype)
        for kernel, module in kernels
    )
    assert_close(A, A_ref)


def assert_matches_fused_loop(args, compile_args, tmp_path, options=None):
    """Check a cell integral tabulated with sum factorisation matches the fused loop."""
    form, num_coefficients, cell_type, dtype = args
    kernels = [
        generate_kernel(
            [form], dtype, {"scalar_type": dtype, **options}, compile_args, tmp_path / cache_dir
        )
        for options, cache_dir in (
            ({"sum_factorization": "never"}, "ref"),
            ({**FORCE_SUM_FACTORISATION, **(options or {})}, "sf"),
        )
    ]
    assert_kernels_match(kernels, form, num_coefficients, cell_type, dtype)


def integrands(form, dtype, **options):
    """Return the quadrature rules and IR of the integrands of a form."""
    options = ffcx.options.get_options({"scalar_type": dtype, **FORCE_SUM_FACTORISATION, **options})
    analysis = ffcx.analysis.analyze_ufl_objects(
        [form], dtype, do_cancel_jacobian_products=options["do_cancel_jacobian_products"]
    )
    ir = ffcx.ir.representation.compute_ir(analysis, {}, "", options, None)
    return [
        (rule, integrand)
        for integral in ir.integrals
        for (_, rule), integrand in integral.expression.integrand.items()
    ]


def sum_factorisation_plans(form, dtype, **options):
    """Return the plans of the integrands of a form contracted one direction at a time."""
    return [
        integrand["sum_factorisation"]
        for _, integrand in integrands(form, dtype, **options)
        if integrand["sum_factorisation"] is not None
    ]


def sum_factorised(form, dtype, **options):
    """Check if the integrals of a form are contracted one direction at a time."""
    return len(sum_factorisation_plans(form, dtype, **options)) > 0


# Forms of `sum_factorisation_forms` compiled together into one module
CONTRACTION_FORMS = (
    "mass",
    "laplace",
    "mixed_derivative",
    "coefficient_mass",
    "sin_coefficient",
    "vector_laplace",
    "elasticity",
    "mixed_spaces",
    "linear",
    "linear_gradient",
    "vector_coefficient_gradient",
    "two_coefficients",
    "coefficient_and_derivative",
    "non_tensor_product_argument",
)
COMPLEX_FORMS = (
    "coefficient_mass",
    "vector_laplace",
    "vector_coefficient_gradient",
    "two_coefficients",
)
VECTOR_FORMS = ("vector_laplace", "elasticity")


def cell_degrees(degrees):
    """Parametrise over cells and degrees, grouping tests that share compiled forms.

    With ``pytest -n <workers> --dist loadgroup``, one worker compiles each module.
    """
    return [
        pytest.param(cell_type, P, marks=pytest.mark.xdist_group(f"{cell_type.name}_P{P}"))
        for cell_type in (basix.CellType.quadrilateral, basix.CellType.hexahedron)
        for P in degrees
    ]


@pytest.fixture(scope="module")
def compiled_forms(tmp_path_factory, compile_args):
    """Compile forms of `sum_factorisation_forms` into one module, once for all tests using them."""
    modules = {}

    def compile(names, cell_type, P, dtype, sum_factorization, entity_ordered=False):
        key = (names, cell_type, P, dtype, sum_factorization, entity_ordered)
        if key not in modules:
            forms = sum_factorisation_forms(cell_type, P, entity_ordered)
            options = {"scalar_type": dtype, "sum_factorization": sum_factorization}
            compiled, module = jit_compile(
                [forms[name][0] for name in names],
                options,
                compile_args,
                tmp_path_factory.mktemp("forms"),
            )
            modules[key] = forms, compiled, module
        return modules[key]

    return compile


def check_form(compiled_forms, names, name, P, cell_type, dtype, entity_ordered=False):
    """Check a form of `sum_factorisation_forms` matches the fused loop.

    Returns whether it is contracted one direction at a time.
    """
    kernels = []
    for sum_factorization in ("never", "always"):
        forms, compiled, module = compiled_forms(
            names, cell_type, P, dtype, sum_factorization, entity_ordered
        )
        kernels.append((cell_kernel(compiled[names.index(name)], module, dtype), module))
    form, num_coefficients = forms[name]
    assert_kernels_match(kernels, form, num_coefficients, cell_type, dtype)
    return sum_factorised(form, dtype)


@pytest.mark.parametrize(
    "sum_factorization,expected", [("auto", True), ("always", True), ("never", False)]
)
@pytest.mark.parametrize("cell_type", [basix.CellType.quadrilateral, basix.CellType.hexahedron])
def test_sum_factorisation_default_and_opt_out(sum_factorization, expected, cell_type):
    assert ffcx.options.get_options()["sum_factorization"] == "auto"
    form, _ = sum_factorisation_forms(cell_type, 2)["mass"]
    assert sum_factorised(form, "float64", sum_factorization=sum_factorization) == expected


@pytest.mark.parametrize("sum_factorization,replacement", [(True, "always"), (False, "never")])
def test_sum_factorisation_bool_deprecated(sum_factorization, replacement):
    """The former bool values still work, with a deprecation warning."""
    with pytest.warns(FutureWarning, match=f"use '{replacement}'"):
        options = ffcx.options.get_options({"sum_factorization": sum_factorization})
    assert options["sum_factorization"] == replacement
    form, _ = sum_factorisation_forms(basix.CellType.quadrilateral, 2)["mass"]
    with pytest.warns(FutureWarning):
        assert sum_factorised(form, "float64", sum_factorization=sum_factorization) == (
            sum_factorised(form, "float64", sum_factorization=replacement)
        )


@pytest.mark.parametrize("sum_factorization", ["on", None])
def test_sum_factorisation_unknown_value(sum_factorization):
    form, _ = sum_factorisation_forms(basix.CellType.quadrilateral, 2)["mass"]
    with pytest.raises(ValueError, match="sum_factorization"):
        sum_factorised(form, "float64", sum_factorization=sum_factorization)


@pytest.mark.parametrize(
    "name,P,expected",
    [("laplace", 1, False), ("laplace", 2, True), ("mass", 1, True), ("linear", 1, True)],
)
def test_sum_factorisation_min_speedup(name, P, expected):
    """With 'auto', bilinear forms with too few dofs to save enough work use ordinary quadrature.

    'always' uses sum factorisation whatever the estimated cost.
    """
    form, _ = sum_factorisation_forms(basix.CellType.quadrilateral, P)[name]
    assert sum_factorised(form, "float64", sum_factorization="auto") == expected
    assert sum_factorised(form, "float64", sum_factorization="always")


@pytest.mark.parametrize("cell_type", [basix.CellType.quadrilateral, basix.CellType.hexahedron])
@pytest.mark.parametrize("entity_ordered", [False, True])
@pytest.mark.parametrize("scales,transposed", [((2.0, 2.0), True), ((2.0, 3.0), False)])
def test_sum_factorisation_transposed_rows(
    cell_type, entity_ordered, scales, transposed, compile_args, tmp_path
):
    """A block equal to the transpose of another is updated from that block's sums.

    The blocks coupling components 0 and 1 have exchanged tables. With equal
    scales they are transposes of each other; with different scales they
    are not, and each is contracted.
    """
    form, _ = sum_factorisation_forms(cell_type, 2, entity_ordered)["vector_laplace"]
    uw, vw = form.arguments()[::-1]
    a, b = scales
    form = (
        ufl.inner(ufl.grad(uw), ufl.grad(vw))
        + a * uw[0].dx(1) * vw[1].dx(0)
        + b * uw[1].dx(0) * vw[0].dx(1)
    ) * ufl.dx
    options = ffcx.options.get_options({"scalar_type": "float64", **FORCE_SUM_FACTORISATION})
    (_, source), _ = ffcx.compiler.compile_ufl_objects([form], options=options)
    assert ("row also gives blocks equal to its transpose" in source) == transposed
    args = (form, 0, cell_type, "float64")
    assert_matches_fused_loop(args, compile_args, tmp_path)


@pytest.mark.parametrize(
    "name,cell_type,P,halved",
    [
        ("laplace", basix.CellType.hexahedron, 2, True),
        ("laplace", basix.CellType.hexahedron, 3, True),
        ("coefficient_mass", basix.CellType.hexahedron, 2, False),
        # Halving saves one of four terms, too little for the transposed updates
        ("laplace", basix.CellType.quadrilateral, 3, False),
        ("laplace", basix.CellType.quadrilateral, 4, False),
        # The row updates three blocks
        ("vector_laplace", basix.CellType.hexahedron, 2, False),
    ],
)
@pytest.mark.parametrize("entity_ordered", [False, True])
def test_sum_factorisation_symmetric_rows(
    name, cell_type, P, halved, entity_ordered, compile_args, tmp_path
):
    """A symmetric block sums half its terms and adds that and its transpose."""
    form, num_coefficients = sum_factorisation_forms(cell_type, P, entity_ordered)[name]
    options = ffcx.options.get_options({"scalar_type": "float64", **FORCE_SUM_FACTORISATION})
    (_, source), _ = ffcx.compiler.compile_ufl_objects([form], options=options)
    assert ("the row sums half of each block" in source) == halved
    args = (form, num_coefficients, cell_type, "float64")
    assert_matches_fused_loop(args, compile_args, tmp_path)


@pytest.mark.parametrize(
    "cell_type,P,classes",
    [
        (basix.CellType.hexahedron, 1, True),
        (basix.CellType.hexahedron, 2, True),
        (basix.CellType.hexahedron, 3, True),
        # Stages on quadrilaterals are too short to pay
        (basix.CellType.quadrilateral, 2, False),
    ],
)
@pytest.mark.parametrize("entity_ordered", [False, True])
def test_sum_factorisation_row_classes(
    cell_type, P, classes, entity_ordered, compile_args, tmp_path
):
    """Component blocks with the same tables share one loop nest over stacked factors."""
    form, num_coefficients = sum_factorisation_forms(cell_type, P, entity_ordered)["elasticity"]
    options = ffcx.options.get_options({"scalar_type": "float64", **FORCE_SUM_FACTORISATION})
    (_, source), _ = ffcx.compiler.compile_ufl_objects([form], options=options)
    assert ("rows with the same tables" in source) == classes
    # Their stages begin at compiler barriers
    assert ("FFCX_COMPILER_BARRIER;" in source) == classes
    args = (form, num_coefficients, cell_type, "float64")
    assert_matches_fused_loop(args, compile_args, tmp_path)


@pytest.mark.parametrize(
    "name,cell_type,unrolled",
    [
        ("laplace", basix.CellType.quadrilateral, True),
        ("elasticity", basix.CellType.quadrilateral, True),
        ("laplace", basix.CellType.hexahedron, True),
        ("elasticity", basix.CellType.hexahedron, False),
    ],
)
@pytest.mark.parametrize("entity_ordered", [False, True])
def test_sum_factorisation_unrolled_degree_1(
    name, cell_type, unrolled, entity_ordered, compile_args, tmp_path
):
    """With 'auto', degree 1 contractions on two-point rules expanded into scalar code pay.

    Expanding hexahedral elasticity would overflow the instruction cache,
    so it uses ordinary quadrature, and loops if sum factorisation is
    requested.
    """
    form, _ = sum_factorisation_forms(cell_type, 1, entity_ordered)[name]
    form = sum(i.integrand() for i in form.integrals()) * ufl.dx(degree=2)
    assert sum_factorised(form, "float64", sum_factorization="auto") == unrolled
    options = ffcx.options.get_options({"scalar_type": "float64", **FORCE_SUM_FACTORISATION})
    (_, source), _ = ffcx.compiler.compile_ufl_objects([form], options=options)
    assert ("Q1 matrix contractions" in source) == unrolled
    args = (form, 0, cell_type, "float64")
    assert_matches_fused_loop(args, compile_args, tmp_path)


@pytest.mark.parametrize("cell_type", [basix.CellType.quadrilateral, basix.CellType.hexahedron])
def test_sum_factorisation_diagonal(cell_type):
    """Assembling only the diagonal uses ordinary quadrature."""
    form, _ = sum_factorisation_forms(cell_type, 2)["laplace"]
    assert not sum_factorised(form, "float64", part="diagonal")


@pytest.mark.parametrize("rule", ["custom", "vertex"])
@pytest.mark.parametrize("cell_type", [basix.CellType.quadrilateral, basix.CellType.hexahedron])
def test_sum_factorisation_unfactorised_rule(rule, cell_type, compile_args, tmp_path):
    """A rule without tensor factors uses ordinary quadrature by default."""
    form, _ = sum_factorisation_forms(cell_type, 2)["mass"]
    metadata = {"quadrature_rule": rule, "quadrature_degree": 1}
    if rule == "custom":
        points, weights = basix.make_quadrature(cell_type, 4)
        metadata.update(quadrature_points=points, quadrature_weights=weights)
    form = form.integrals()[0].integrand() * ufl.dx(metadata=metadata)
    assert_matches_fused_loop((form, 0, cell_type, "float64"), compile_args, tmp_path)
    assert not sum_factorised(form, "float64")


@pytest.mark.parametrize("cell_type", [basix.CellType.quadrilateral, basix.CellType.hexahedron])
def test_sum_factorisation_unfactorised_coefficient(cell_type, compile_args, tmp_path):
    """Ordinary coefficient and geometry tables work with tensor-product argument tables."""
    gdim = cell_to_gdim(cell_type)
    mesh = ufl.Mesh(basix.ufl.element("P", cell_type, 1, shape=(gdim,)))
    V = ufl.FunctionSpace(
        mesh, create_tensor_product_element(cell_type, 2, basix.LagrangeVariant.gll_warped)
    )
    Q = ufl.FunctionSpace(mesh, basix.ufl.element("P", cell_type, 2))
    w, v = ufl.Coefficient(Q), ufl.TestFunction(V)
    form = (w * v + ufl.inner(ufl.grad(w), ufl.grad(v))) * ufl.dx
    args = (form, Q.ufl_element().dim, cell_type, "float64")
    assert_matches_fused_loop(args, compile_args, tmp_path)
    assert sum_factorised(form, "float64")


@pytest.mark.parametrize("name", CONTRACTION_FORMS)
@pytest.mark.parametrize("cell_type,P", cell_degrees([1, 2, 3]))
def test_sum_factorised_contraction(name, P, cell_type, compiled_forms):
    contracted = check_form(compiled_forms, CONTRACTION_FORMS, name, P, cell_type, "float64")
    # A table without a tensor factorisation falls back to the fused loop
    assert contracted == (name != "non_tensor_product_argument")


@pytest.mark.parametrize("name", CONTRACTION_FORMS)
@pytest.mark.parametrize("cell_type,P", cell_degrees([1, 2, 3]))
def test_sum_factorised_contraction_entity_ordered(name, P, cell_type, compiled_forms):
    """Elements numbering their dofs by entity are sum factorised too.

    Their dofs are read, and their element tensor entries written, through
    the element dof of each product of 1D basis functions.
    """
    contracted = check_form(
        compiled_forms, CONTRACTION_FORMS, name, P, cell_type, "float64", entity_ordered=True
    )
    assert contracted == (name != "non_tensor_product_argument")


@pytest.mark.xfail(
    sys.platform.startswith("win32"), raises=NotImplementedError, reason="missing _Complex"
)
@pytest.mark.parametrize("name", COMPLEX_FORMS)
@pytest.mark.parametrize("cell_type,P", cell_degrees([1, 2]))
def test_sum_factorised_contraction_complex(name, cell_type, P, compiled_forms):
    assert check_form(compiled_forms, COMPLEX_FORMS, name, P, cell_type, "complex128")


@pytest.mark.parametrize("cell_type", [basix.CellType.quadrilateral, basix.CellType.hexahedron])
@pytest.mark.parametrize(
    "dtype",
    [
        "float32",
        pytest.param(
            "complex64",
            marks=pytest.mark.xfail(
                sys.platform.startswith("win32"),
                raises=NotImplementedError,
                reason="missing _Complex",
            ),
        ),
    ],
)
@pytest.mark.parametrize(
    "name", ["coefficient_mass", "linear_gradient", "laplace", "mixed_derivative"]
)
@pytest.mark.parametrize("degree,quadrature_degree", [(1, 2), (2, 4)])
def test_sum_factorisation_short_rules_low_precision(
    name, dtype, cell_type, degree, quadrature_degree, compile_args, tmp_path
):
    """Short reductions and exact basis zeros preserve single-precision accuracy."""
    form, num_coefficients = sum_factorisation_forms(cell_type, degree)[name]
    form = form.integrals()[0].integrand() * ufl.dx(
        metadata={"quadrature_degree": quadrature_degree}
    )
    assert sum_factorised(form, dtype)
    tensors = []
    for enabled in ("never", "always"):
        kernel, module = generate_kernel(
            [form],
            dtype,
            {"scalar_type": dtype, "sum_factorization": enabled},
            compile_args,
            tmp_path / str(enabled),
        )
        tensors.append(tabulate_kernel(kernel, module, form, num_coefficients, cell_type, dtype))
    tolerance = 64 * np.finfo(tensors[0].real.dtype).eps
    np.testing.assert_allclose(
        tensors[1],
        tensors[0],
        rtol=tolerance,
        atol=tolerance * np.max(np.abs(tensors[0])),
    )


@pytest.mark.parametrize("name", VECTOR_FORMS)
@pytest.mark.parametrize("cell_type,P", cell_degrees([2, 4]))
def test_sum_factorised_contraction_vector(name, P, cell_type, compiled_forms):
    """Vector-valued forms, whose blocks share contributions, at even degree.

    An even degree gives an odd number of dofs and points per direction.
    """
    assert check_form(compiled_forms, VECTOR_FORMS, name, P, cell_type, "float64")


@pytest.mark.parametrize(
    "quadrature_degree,dtype",
    [
        (8, "float64"),
        (22, "float64"),
        (22, "complex128"),
        (34, "float64"),
    ],
)
def test_sum_factorised_contraction_large_rule(quadrature_degree, dtype):
    """Without a stack limit, large rules keep directional contractions."""
    form, _ = sum_factorisation_forms(basix.CellType.hexahedron, 1)["laplace"]
    integrand = form.integrals()[0].integrand()
    a = integrand * ufl.dx(metadata={"quadrature_degree": quadrature_degree})
    assert sum_factorised(a, dtype, sum_factorization_stack_limit=0)


@pytest.mark.parametrize(
    "cell_type,name,limit",
    [
        (basix.CellType.quadrilateral, "elasticity", 2048),
        (basix.CellType.quadrilateral, "elasticity", 1024),
        (basix.CellType.quadrilateral, "vector_laplace", 768),
        (basix.CellType.hexahedron, "elasticity", 16384),
    ],
)
def test_sum_factorisation_batches(cell_type, name, limit, compile_args, tmp_path):
    """A stack limit splits the integrand factors into batches, contracted in turn."""
    form, num_coefficients = sum_factorisation_forms(cell_type, 2)[name]
    options = {"sum_factorization_stack_limit": limit}
    (plan,) = sum_factorisation_plans(form, "float64", **options)
    assert len(plan.batches) > 1
    args = (form, num_coefficients, cell_type, "float64")
    assert_matches_fused_loop(args, compile_args, tmp_path, options)


@pytest.mark.parametrize("cell_type", [basix.CellType.quadrilateral, basix.CellType.hexahedron])
def test_sum_factorisation_stack_limit_fallback(cell_type, compile_args, tmp_path):
    """Ordinary quadrature is used if one integrand factor doesn't fit the stack limit."""
    form, num_coefficients = sum_factorisation_forms(cell_type, 2)["elasticity"]
    options = {"sum_factorization_stack_limit": 256}
    assert not sum_factorised(form, "float64", **options)
    # The tensor product rule is used as an ordinary rule
    assert all(not rule.has_tensor_factors for rule, _ in integrands(form, "float64", **options))
    args = (form, num_coefficients, cell_type, "float64")
    assert_matches_fused_loop(args, compile_args, tmp_path, options)


@pytest.mark.parametrize("P", [7, 8])
def test_sum_factorised_contraction_high_degree_elasticity(P):
    """Hex elasticity keeps directional contractions beyond the former buffer limit."""
    form, _ = sum_factorisation_forms(basix.CellType.hexahedron, P)["elasticity"]
    assert sum_factorised(form, "float64")


@pytest.mark.parametrize("name", ["two_quadrature_degrees", "piecewise_coefficient", "linear"])
@pytest.mark.parametrize("cell_type", [basix.CellType.quadrilateral, basix.CellType.hexahedron])
def test_sum_factorisation_quadrature_rules(name, cell_type, compile_args, tmp_path):
    """Integrals with several or one point rules.

    Each rule has its own 1D tables, and a one point rule makes the
    tables of coefficients piecewise.
    """
    gdim = cell_to_gdim(cell_type)
    variant = basix.LagrangeVariant.gll_warped
    mesh = ufl.Mesh(create_tensor_product_element(cell_type, 1, variant, shape=(gdim,)))
    V = ufl.FunctionSpace(mesh, create_tensor_product_element(cell_type, 2, variant))
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    f = ufl.Coefficient(V)
    one_point = ufl.dx(metadata={"quadrature_degree": 1})
    form, num_coefficients = {
        "two_quadrature_degrees": (
            u * v * ufl.dx(degree=2) + ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx(degree=5),
            0,
        ),
        "piecewise_coefficient": (f * u * v * one_point, V.ufl_element().dim),
        "linear": (f * v * one_point, V.ufl_element().dim),
    }[name]
    args = (form, num_coefficients, cell_type, "float64")
    assert_matches_fused_loop(args, compile_args, tmp_path)


@pytest.mark.parametrize("cell_type", [basix.CellType.quadrilateral, basix.CellType.hexahedron])
@pytest.mark.parametrize("quadrature_degree,padded", [(6, False), (12, True)])
def test_sum_factorised_vector_loops(cell_type, quadrature_degree, padded, compile_args, tmp_path):
    """Contractions filling whole SIMD vectors keep their loops rolled.

    A four-point rule fills a vector of doubles; a seven-point rule is
    stored padded to eight points, with the padding never reaching A.
    """
    form, num_coefficients = sum_factorisation_forms(cell_type, 3)["coefficient_mass"]
    integrand = form.integrals()[0].integrand()
    form = integrand * ufl.dx(metadata={"quadrature_degree": quadrature_degree})
    (_, source), _ = ffcx.compiler.compile_ufl_objects(
        [form], options=ffcx.options.get_options({"scalar_type": "float64"})
    )
    assert "FFCX_KEEP_ROLLED\nfor" in source.replace("  ", "")
    assert ("padded to 8 points" in source) == padded
    args = (form, num_coefficients, cell_type, "float64")
    assert_matches_fused_loop(args, compile_args, tmp_path)


@pytest.mark.parametrize("cell_type", [basix.CellType.quadrilateral, basix.CellType.hexahedron])
def test_sum_factorised_flat_point_loop(cell_type, compile_args, tmp_path):
    """Integrand factors are evaluated in one loop over all points of the rule.

    The derivatives of a quadratic coordinate map vary in every direction,
    so the evaluation reads every cached value at the flattened point index.
    """
    gdim = cell_to_gdim(cell_type)
    mesh = ufl.Mesh(basix.ufl.element("P", cell_type, 2, shape=(gdim,)))
    V = ufl.FunctionSpace(
        mesh, create_tensor_product_element(cell_type, 2, basix.LagrangeVariant.gll_warped)
    )
    u, v, w = ufl.TrialFunction(V), ufl.TestFunction(V), ufl.Coefficient(V)
    form = (1 + w**2) * ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx(degree=4)
    (_, source), _ = ffcx.compiler.compile_ufl_objects(
        [form], options=ffcx.options.get_options({"scalar_type": "float64"})
    )
    assert f"for (int iq = 0; iq < {3**gdim}; ++iq)" in source
    args = (form, V.ufl_element().dim, cell_type, "float64")
    assert_matches_fused_loop(args, compile_args, tmp_path)


@pytest.mark.parametrize("cell_type", [basix.CellType.quadrilateral, basix.CellType.hexahedron])
def test_sum_factorised_constant_tables(cell_type, compile_args, tmp_path):
    """A stage over a direction in which an argument's table is constant is formed once.

    The derivative of a degree 1 basis is the same at every point of its
    own direction, so it scales the stage's sum instead of being summed.
    """
    gdim = cell_to_gdim(cell_type)
    mesh = ufl.Mesh(basix.ufl.element("P", cell_type, 1, shape=(gdim,)))
    V = ufl.FunctionSpace(
        mesh, create_tensor_product_element(cell_type, 1, basix.LagrangeVariant.gll_warped)
    )
    u, v, w = ufl.TrialFunction(V), ufl.TestFunction(V), ufl.Coefficient(V)
    form = (1 + w**2) * ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx(degree=4)
    options = {"scalar_type": "float64", **FORCE_SUM_FACTORISATION}
    (_, source), _ = ffcx.compiler.compile_ufl_objects(
        [form], options=ffcx.options.get_options(options)
    )
    assert "are constant in this direction" in source
    args = (form, V.ufl_element().dim, cell_type, "float64")
    assert_matches_fused_loop(args, compile_args, tmp_path)


@pytest.mark.parametrize("cell_type", [basix.CellType.quadrilateral, basix.CellType.hexahedron])
def test_sum_factorised_interpolation(cell_type, compile_args, tmp_path):
    """An interpolation into a tensor product space is evaluated one direction at a time.

    The interpolation becomes a proxy coefficient, whose dofs are built in the
    kernel. The space is nodal, so the dofs of the interpolation of sin(f) are
    sin of the dofs of f, and the kernel matches one given those as an ordinary
    coefficient.
    """
    gdim = cell_to_gdim(cell_type)
    variant = basix.LagrangeVariant.gll_warped
    mesh = ufl.Mesh(create_tensor_product_element(cell_type, 1, variant, shape=(gdim,)))
    V = ufl.FunctionSpace(mesh, create_tensor_product_element(cell_type, 2, variant))
    f, g, h = ufl.Coefficient(V), ufl.Coefficient(V), ufl.Coefficient(V)
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)

    def form(p):
        """A form reading the value and a derivative of p, next to a coefficient."""
        return (h * p + p.dx(0)) * u * v * ufl.dx

    proxy_form, reference_form = form(ufl.Interpolate(ufl.sin(f), V)), form(g)
    assert sum_factorised(proxy_form, "float64")

    # The coefficients are numbered in order of creation: (f, h) and (g, h)
    dim = V.ufl_element().dim
    w_f, w_h = np.linspace(0.3, 1.7, dim), np.linspace(-0.4, 0.9, dim)
    tensors = [
        tabulate_kernel(
            *generate_kernel(
                [a],
                "float64",
                {"scalar_type": "float64", "sum_factorization": sum_factorization},
                compile_args,
                tmp_path / name,
            ),
            a,
            2 * dim,
            cell_type,
            "float64",
            w=np.concatenate([w, w_h]),
        )
        for name, a, w, sum_factorization in (
            ("reference", reference_form, np.sin(w_f), "always"),
            ("fused_loop", proxy_form, w_f, "never"),
            ("sum_factorised", proxy_form, w_f, "always"),
        )
    ]
    for A in tensors[1:]:
        assert_close(A, tensors[0])

    # The proxy coefficient is evaluated in the same section as the coefficient
    code, _ = compile_ufl_objects([proxy_form], options=ffcx.options.get_options({}))
    sections = re.findall(
        r"// Section: Coefficient\n\s*// Inputs: .*\n\s*// Outputs: (.*)", code[1]
    )
    outputs = [output.split(", ") for output in sections]
    assert any(
        any(o.startswith("pw") for o in output) and any(o.startswith("w") for o in output)
        for output in outputs
    )


@pytest.mark.parametrize("P", [1, 2, 3])
@pytest.mark.parametrize("cell_type", [basix.CellType.quadrilateral, basix.CellType.hexahedron])
def test_tensor_product_table_type(cell_type, P):
    """The table type derived from the 1D factors matches the one of the full table."""
    d = cell_to_gdim(cell_type)
    element = create_tensor_product_element(
        cell_type, P, basix.LagrangeVariant.gll_warped
    ).basix_element
    factor = element.get_tensor_product_representation()[0][0]
    rules = [basix.make_quadrature(basix.CellType.interval, q)[0] for q in (0, 1, 2 * P)]
    # Collocated with the dofs, giving quadrature tables
    rules.append(basix.create_lattice(basix.CellType.interval, P, basix.LatticeType.gll, True))
    for x in rules:
        points = np.array(list(itertools.product(*[x[:, 0]] * d)))
        for derivatives in itertools.product(range(3), repeat=d):
            if sum(derivatives) > 2:
                continue
            table = element.tabulate(sum(derivatives), points)[basix_index(derivatives)][..., 0]
            table = clamp_table_small_numbers(table.reshape(1, 1, *table.shape), **TABLE_TOL)
            factors = [
                factor.tabulate(n, x)[n][..., 0].reshape(1, 1, x.shape[0], -1) for n in derivatives
            ]
            assert analyse_tensor_product_table_type(factors, **TABLE_TOL) == analyse_table_type(
                table, **TABLE_TOL
            )


def test_tensor_product_table_type_clamped_to_zero():
    """Factors whose products all clamp to zero give a zero table."""
    rng = np.random.default_rng(0)
    factors = [1e-5 * (1 + rng.random((1, 1, 3, 2))) for _ in range(2)]
    full = np.einsum("pi,qj->pqij", factors[0][0, 0], factors[1][0, 0]).reshape(1, 1, 9, 4)
    assert analyse_table_type(clamp_table_small_numbers(full, **TABLE_TOL), **TABLE_TOL) == "zeros"
    assert analyse_tensor_product_table_type(factors, **TABLE_TOL) == "zeros"


def test_tensor_product_table_type_small_factor():
    """A factor entry below the tolerance can give a product above it."""
    factors = [np.full((1, 1, 2, 1), 1e-10), np.full((1, 1, 2, 1), 1e2)]
    full = np.full((1, 1, 4, 1), 1e-8)
    assert analyse_table_type(clamp_table_small_numbers(full, **TABLE_TOL), **TABLE_TOL) == "fixed"
    assert analyse_tensor_product_table_type(factors, **TABLE_TOL) == "fixed"


def test_tensor_product_table_type_varying_factor():
    """A factor varying within the tolerance can give a product varying beyond it."""
    factors = [np.array([0.0, 1e-9]).reshape(1, 1, 2, 1), np.full((1, 1, 1, 1), 1e2)]
    full = np.array([0.0, 1e-7]).reshape(1, 1, 2, 1)
    assert (
        analyse_table_type(clamp_table_small_numbers(full, **TABLE_TOL), **TABLE_TOL) == "uniform"
    )
    assert analyse_tensor_product_table_type(factors, **TABLE_TOL) == "uniform"


def test_deferred_table_type_from_unclamped_factors(monkeypatch):
    """Clamping the tensor factors leaves the factors the table type is derived from."""
    form, _ = sum_factorisation_forms(basix.CellType.quadrilateral, 2)["coefficient_mass"]
    clamp = ffcx.ir.elementtables.clamp_table_small_numbers
    analyse = ffcx.ir.elementtables.analyse_tensor_product_table_type
    clamped = []
    analysed = []

    def record_clamp(*args, **kwargs):
        table = clamp(*args, **kwargs)
        clamped.append(table)
        return table

    def record_analyse(factors, *args, **kwargs):
        analysed.extend(factors)
        return analyse(factors, *args, **kwargs)

    monkeypatch.setattr(ffcx.ir.elementtables, "clamp_table_small_numbers", record_clamp)
    monkeypatch.setattr(ffcx.ir.elementtables, "analyse_tensor_product_table_type", record_analyse)
    assert sum_factorised(form, "float64")
    assert analysed
    assert not any(np.shares_memory(a, c) for a in analysed for c in clamped)


def test_tensor_product_table_placeholder():
    """The placeholder of a table that isn't formed has a shape but no values."""
    table = TensorProductTablePlaceholder((1, 1, 9, 4), lambda: np.zeros((1, 1, 9, 4)))
    assert table.shape == (1, 1, 9, 4)
    with pytest.raises(RuntimeError):
        np.asarray(table)
    with pytest.raises(RuntimeError):
        table[0]


def test_sum_factorisation_defers_full_tables(monkeypatch):
    """The tensor product basis is tabulated whole only for the fused-loop fallback."""
    cell_type = basix.CellType.quadrilateral
    form, _ = sum_factorisation_forms(cell_type, 3)["coefficient_mass"]
    original_tabulation = ffcx.ir.elementtables.get_ffcx_table_values
    tabulated_basis_points = []

    def record_tabulation(points, cell, integral_type, element, *args):
        if element == form.arguments()[0].ufl_element():
            tabulated_basis_points.append(len(points))
        return original_tabulation(points, cell, integral_type, element, *args)

    monkeypatch.setattr(ffcx.ir.elementtables, "get_ffcx_table_values", record_tabulation)
    assert sum_factorised(form, "float64")
    assert not tabulated_basis_points

    assert not sum_factorised(form, "float64", sum_factorization_stack_limit=1)
    assert tabulated_basis_points and min(tabulated_basis_points) > 1
