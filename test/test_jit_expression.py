# Copyright (C) 2019-2024 Michal Habera and Jørgen S. Dokken
#
# This file is part of FFCx.(https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later

import sys

import basix
import basix.ufl
import cffi
import numpy as np
import pytest
import ufl

import ffcx.analysis
import ffcx.codegeneration.jit
import ffcx.ir.representation
import ffcx.options
from ffcx.codegeneration.utils import dtype_to_c_type


def test_matvec(compile_args):
    """Test evaluation of linear rank-0 form.

    Evaluates expression c * A_ij * f_j where c is a Constant,
    A_ij is a user specified constant matrix and f_j is j-th component
    of user specified vector-valued finite element function (in P1 space).

    """
    e = basix.ufl.element("P", "triangle", 1, shape=(2,))
    mesh = ufl.Mesh(e)
    V = ufl.FunctionSpace(mesh, e)
    f = ufl.Coefficient(V)

    a_mat = np.array([[1.0, 2.0], [1.0, 1.0]])
    a = ufl.as_matrix(a_mat)
    expr = ufl.Constant(mesh) * ufl.dot(a, f)

    points = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
    obj, _module, _code = ffcx.codegeneration.jit.compile_expressions(
        [(expr, points)], cffi_extra_compile_args=compile_args
    )

    ffi = cffi.FFI()
    expression = obj[0]

    assert mesh.ufl_coordinate_element().basix_hash() == expression.coordinate_element_hash

    dtype = np.float64
    c_type = "double"
    xdtype = np.float64
    c_xtype = "double"

    A = np.zeros((3, 2), dtype=dtype)
    f_mat = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])

    # Coefficient storage XYXYXY
    w = np.array(f_mat.T.flatten(), dtype=dtype)
    c = np.array([0.5], dtype=dtype)
    entity_index = np.array([0], dtype=np.intc)
    quad_perm = np.array([0], dtype=np.dtype("uint8"))

    # Coords storage XYZXYZXYZ
    coords = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=xdtype)
    expression.tabulate_tensor_float64(
        ffi.cast(f"{c_type} *", A.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.cast("int *", entity_index.ctypes.data),
        ffi.cast("uint8_t *", quad_perm.ctypes.data),
        ffi.NULL,
    )

    # Check the computation against correct NumPy value
    assert np.allclose(A, 0.5 * np.dot(a_mat, f_mat).T)

    # Prepare NumPy array of points attached to the expression
    length = expression.num_points * expression.entity_dimension
    points_kernel = np.frombuffer(
        ffi.buffer(expression.points, length * ffi.sizeof("double")), np.double
    )
    points_kernel = points_kernel.reshape(points.shape)
    assert np.allclose(points, points_kernel)

    # Check the value shape attached to the expression
    value_shape = np.frombuffer(
        ffi.buffer(expression.value_shape, expression.num_components * ffi.sizeof("int")), np.intc
    )
    assert np.allclose(expr.ufl_shape, value_shape)


def test_rank1(compile_args):
    """Tests evaluation of rank-1 form.

    Builds a linear operator which takes vector-valued functions in P1 space
    and evaluates expression [u_y, u_x] + grad(u_x) at specified points.

    """
    e = basix.ufl.element("P", "triangle", 1, shape=(2,))
    mesh = ufl.Mesh(e)

    V = ufl.FunctionSpace(mesh, e)
    u = ufl.TrialFunction(V)

    expr = ufl.as_vector([u[1], u[0]]) + ufl.grad(u[0])

    points = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
    obj, _module, _code = ffcx.codegeneration.jit.compile_expressions(
        [(expr, points)], cffi_extra_compile_args=compile_args
    )

    ffi = cffi.FFI()
    expression = obj[0]

    dtype = np.float64
    c_type = "double"
    xdtype = np.float64
    c_xtype = "double"

    # 2 components for vector components of expression
    # 3 points of evaluation
    # 6 degrees of freedom for rank1 form
    A = np.zeros((3, 2, 6), dtype=dtype)

    # Coefficient storage XYXYXY
    w = np.array([0.0], dtype=dtype)
    c = np.array([0.0], dtype=dtype)
    entity_index = np.array([0], dtype=np.intc)
    quad_perm = np.array([0], dtype=np.dtype("uint8"))

    # Coords storage XYZXYZXYZ
    coords = np.zeros((points.shape[0], 3), dtype=xdtype)
    coords[:, :2] = points
    expression.tabulate_tensor_float64(
        ffi.cast(f"{c_type} *", A.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.cast("int *", entity_index.ctypes.data),
        ffi.cast("uint8_t *", quad_perm.ctypes.data),
        ffi.NULL,
    )

    f = np.array([[1.0, 2.0, 3.0], [-4.0, -5.0, 6.0]])

    # Apply the operator on some test input data
    u_ffcx = np.einsum("ijk,k", A, f.T.flatten())

    # Compute the correct values using NumPy
    # Gradf0 is gradient of f[0], each component of the gradient is constant
    gradf0 = np.array(
        [
            [f[0, 1] - f[0, 0], f[0, 1] - f[0, 0], f[0, 1] - f[0, 0]],
            [f[0, 2] - f[0, 0], f[0, 2] - f[0, 0], f[0, 2] - f[0, 0]],
        ]
    )

    u_correct = np.array([f[1], f[0]]) + gradf0
    assert np.allclose(u_ffcx, u_correct.T)


def test_elimiate_zero_tables_tensor(compile_args):
    """Test elimination of tensor-valued expressions with zero tables"""
    cell = "tetrahedron"
    c_el = basix.ufl.element("P", cell, 1, shape=(3,))
    mesh = ufl.Mesh(c_el)

    e = basix.ufl.element("P", cell, 1)
    V = ufl.FunctionSpace(mesh, e)
    u = ufl.Coefficient(V)
    expr = ufl.sym(ufl.as_tensor([[u, u.dx(0).dx(0), 0], [u.dx(1), u.dx(1), 0], [0, 0, 0]]))

    # Get vertices of cell
    # Coords storage XYZXYZXYZ
    basix_c_e = basix.create_element(
        basix.ElementFamily.P, basix.CellType[cell], 1, discontinuous=False
    )
    coords = basix_c_e.points

    # Using same basix element for coordinate element and coefficient
    coeff_points = basix_c_e.points

    # Compile expression at interpolation points of second order Lagrange space
    b_el = basix.create_element(basix.ElementFamily.P, basix.CellType[cell], 0, discontinuous=True)
    points = b_el.points
    obj, _module, _code = ffcx.codegeneration.jit.compile_expressions(
        [(expr, points)], cffi_extra_compile_args=compile_args
    )

    ffi = cffi.FFI()
    expression = obj[0]

    dtype = np.float64
    c_type = "double"
    c_xtype = "double"

    output = np.zeros(9 * points.shape[0], dtype=dtype)

    # Define coefficients for u = x + 2 * y
    u_coeffs = u_coeffs = coeff_points.T[0] + 2 * coeff_points.T[1]
    consts = np.array([], dtype=dtype)
    entity_index = np.array([0], dtype=np.intc)
    quad_perm = np.array([0], dtype=np.dtype("uint8"))

    expression.tabulate_tensor_float64(
        ffi.cast(f"{c_type} *", output.ctypes.data),
        ffi.cast(f"{c_type} *", u_coeffs.ctypes.data),
        ffi.cast(f"{c_type} *", consts.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.cast("int *", entity_index.ctypes.data),
        ffi.cast("uint8_t *", quad_perm.ctypes.data),
        ffi.NULL,
    )

    def exact_expr(x):
        val = np.zeros((9, x.shape[1]), dtype=dtype)
        val[0] = x[0] + 2 * x[1]
        val[1] = 0 + 0.5 * 2
        val[3] = 0.5 * 2 + 0
        val[4] = 2
        return val.T

    exact = exact_expr(points.T)

    assert np.allclose(exact, output)


def test_grad_constant(compile_args):
    """Test constant numbering.

    Test if numbering of constants are correct after UFL eliminates the
    constant inside the gradient.
    """
    c_el = basix.ufl.element("Lagrange", "triangle", 1, shape=(2,))
    mesh = ufl.Mesh(c_el)

    x = ufl.SpatialCoordinate(mesh)
    first_constant = ufl.Constant(mesh)
    second_constant = ufl.Constant(mesh)
    expr = second_constant * ufl.Dx(x[0] ** 2 + first_constant, 0)

    dtype = np.float64
    points = np.array([[0.33, 0.25]], dtype=dtype)

    obj, _, _ = ffcx.codegeneration.jit.compile_expressions(
        [(expr, points)], cffi_extra_compile_args=compile_args
    )

    ffi = cffi.FFI()
    expression = obj[0]

    c_type = "double"
    c_xtype = "double"

    output = np.zeros(1, dtype=dtype)

    # Define constants
    coords = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=dtype)
    u_coeffs = np.array([], dtype=dtype)
    consts = np.array([3, 7], dtype=dtype)
    entity_index = np.array([0], dtype=np.intc)
    quad_perm = np.array([0], dtype=np.dtype("uint8"))

    expression.tabulate_tensor_float64(
        ffi.cast(f"{c_type} *", output.ctypes.data),
        ffi.cast(f"{c_type} *", u_coeffs.ctypes.data),
        ffi.cast(f"{c_type} *", consts.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.cast("int *", entity_index.ctypes.data),
        ffi.cast("uint8_t *", quad_perm.ctypes.data),
        ffi.NULL,
    )

    assert output[0] == pytest.approx(consts[1] * 2 * points[0, 0])


def test_facet_expression(compile_args):
    """Test facet expression containing a facet normal on a manifold."""
    c_el = basix.ufl.element("Lagrange", "triangle", 1, shape=(3,))
    mesh = ufl.Mesh(c_el)

    n = ufl.FacetNormal(mesh)
    expr = n

    dtype = np.float64
    points = np.array([[0.5]], dtype=dtype)

    obj, _, _ = ffcx.codegeneration.jit.compile_expressions(
        [(expr, points)], cffi_extra_compile_args=compile_args
    )

    ffi = cffi.FFI()
    expression = obj[0]

    c_type = "double"
    c_xtype = "double"

    output = np.zeros(3, dtype=dtype)

    # Define constants
    coords = np.array([[0.3, 0.6, 0.1], [1.2, 0.4, 0.2], [1.3, 1.4, 0.3]], dtype=dtype)
    u_coeffs = np.array([], dtype=dtype)
    consts = np.array([], dtype=dtype)
    entity_index = np.array([0], dtype=np.intc)
    quad_perm = np.array([0], dtype=np.dtype("uint8"))

    edges = basix.topology(basix.CellType.triangle)[1]
    tangents = np.array([coords[j] - coords[i] for i, j in edges])
    midpoints = np.array([(coords[i] + coords[j]) / 2 for i, j in edges])

    for i, (tangent, midpoint) in enumerate(zip(tangents, midpoints)):
        # normalize tangent
        tangent /= np.linalg.norm(tangent)
        # Tabulate facet normal
        output[:] = 0
        entity_index[0] = i
        expression.tabulate_tensor_float64(
            ffi.cast(f"{c_type} *", output.ctypes.data),
            ffi.cast(f"{c_type} *", u_coeffs.ctypes.data),
            ffi.cast(f"{c_type} *", consts.ctypes.data),
            ffi.cast(f"{c_xtype} *", coords.ctypes.data),
            ffi.cast("int *", entity_index.ctypes.data),
            ffi.cast("uint8_t *", quad_perm.ctypes.data),
            ffi.NULL,
        )
        # Assert that facet normal is perpendicular to tangent
        assert np.isclose(np.dot(output, tangent), 0)

        # Check that norm of facet normal is 1
        assert np.isclose(np.linalg.norm(output), 1)

        # Check that facet normal is pointing out of the cell
        assert np.dot(midpoint - coords.mean(axis=0), output) > 0


def test_facet_geometry_expressions(compile_args):
    """Test various geometrical quantities for facet expressions."""
    cell = basix.CellType.triangle
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", cell, 1, shape=(2,)))
    dtype = np.float64
    points = np.array([[0.5]], dtype=dtype)
    c_type = "double"
    c_xtype = "double"
    ffi = cffi.FFI()

    # Prepare reference geometry and working arrays
    coords = np.array([[1, 0, 0], [3, 0, 0], [0, 2, 0]], dtype=dtype)
    u_coeffs = np.array([], dtype=dtype)
    consts = np.array([], dtype=dtype)
    entity_index = np.empty(1, dtype=np.intc)
    quad_perm = np.array([0], dtype=np.dtype("uint8"))
    ffi_data = {
        "const": ffi.cast(f"{c_type} *", consts.ctypes.data),
        "coeff": ffi.cast(f"{c_type} *", u_coeffs.ctypes.data),
        "coords": ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        "entity_index": ffi.cast("int *", entity_index.ctypes.data),
        "quad_perm": ffi.cast("uint8_t *", quad_perm.ctypes.data),
    }

    def check_expression(expression_class, output_shape, entity_values, reference_values):
        obj = ffcx.codegeneration.jit.compile_expressions(
            [(expression_class(mesh), points)], cffi_extra_compile_args=compile_args
        )[0][0]
        output = np.zeros(output_shape, dtype=dtype)
        for i, ref_val in enumerate(reference_values):
            output[:] = 0
            entity_index[0] = i
            obj.tabulate_tensor_float64(
                ffi.cast(f"{c_type} *", output.ctypes.data),
                ffi_data["coeff"],
                ffi_data["const"],
                ffi_data["coords"],
                ffi_data["entity_index"],
                ffi_data["quad_perm"],
                ffi.NULL,
            )
            np.testing.assert_allclose(output, ref_val)

    check_expression(
        ufl.geometry.CellFacetJacobian, (2, 1), entity_index, basix.cell.facet_jacobians(cell)
    )
    check_expression(
        ufl.geometry.ReferenceFacetVolume,
        (1,),
        entity_index,
        basix.cell.facet_reference_volumes(cell),
    )
    check_expression(
        ufl.geometry.ReferenceCellEdgeVectors,
        (3, 2),
        entity_index,
        np.array(
            [
                [
                    basix.geometry(cell)[j] - basix.geometry(cell)[i]
                    for i, j in basix.topology(cell)[1]
                ]
            ]
        ),
    )


def test_facet_geometry_expressions_3D(compile_args):
    cell = basix.CellType.tetrahedron
    c_el = basix.ufl.element("Lagrange", cell, 1, shape=(3,))
    mesh = ufl.Mesh(c_el)
    dtype = np.float64
    points = np.array([[0.33, 0.33]], dtype=dtype)
    c_type = "double"
    c_xtype = "double"
    ffi = cffi.FFI()

    # Prepare reference geometry and working arrays
    coords = np.array([[1, 0, 0], [3, 0, 0], [0, 2, 0], [0, 0, 1]], dtype=dtype)
    u_coeffs = np.array([], dtype=dtype)
    consts = np.array([], dtype=dtype)
    entity_index = np.empty(1, dtype=np.intc)
    quad_perm = np.array([0], dtype=np.dtype("uint8"))

    # Check ReferenceFacetEdgeVectors
    output = np.zeros((3, 3))
    triangle_edges = basix.topology(basix.CellType.triangle)[1]
    ref_fev = []
    topology = basix.topology(cell)
    geometry = basix.geometry(cell)
    for facet in topology[-2]:
        ref_fev += [geometry[facet[j]] - geometry[facet[i]] for i, j in triangle_edges]

    ref_fev_code = ffcx.codegeneration.jit.compile_expressions(
        [(ufl.geometry.ReferenceFacetEdgeVectors(mesh), points)],
        cffi_extra_compile_args=compile_args,
    )[0][0]
    ref_fev_code.tabulate_tensor_float64(
        ffi.cast(f"{c_type} *", output.ctypes.data),
        ffi.cast(f"{c_type} *", u_coeffs.ctypes.data),
        ffi.cast(f"{c_type} *", consts.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.cast("int *", entity_index.ctypes.data),
        ffi.cast("uint8_t *", quad_perm.ctypes.data),
        ffi.NULL,
    )
    np.testing.assert_allclose(output, np.asarray(ref_fev)[:3, :])


def test_coordinate_free_expression(compile_args):
    """Test evaluation of expressions that do not have a coordinate element (a domain)."""
    # Test simple constant vector
    expr = ufl.as_vector([1.0, 0.0])

    points = np.array([[0.0, 0.0], [0.1, 0.1], [0.0, 1.0]])
    obj, _module, _code = ffcx.codegeneration.jit.compile_expressions(
        [(expr, points)], cffi_extra_compile_args=compile_args
    )

    ffi = cffi.FFI()
    expression = obj[0]

    dtype = np.float64
    c_type = "double"

    # 2 components for vector, 3 evaluation points
    A = np.zeros((3, 2), dtype=dtype)

    # No coefficients or constants needed for this domainless expression
    w = np.array([], dtype=dtype)
    c = np.array([], dtype=dtype)
    entity_index = np.array([0], dtype=np.intc)
    quad_perm = np.array([0], dtype=np.dtype("uint8"))

    # Coordinates are not used for domainless expressions but still required
    coords = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=dtype)

    expression.tabulate_tensor_float64(
        ffi.cast(f"{c_type} *", A.ctypes.data),
        ffi.cast(f"{c_type} *", w.ctypes.data),
        ffi.cast(f"{c_type} *", c.ctypes.data),
        ffi.cast(f"{c_type} *", coords.ctypes.data),
        ffi.cast("int *", entity_index.ctypes.data),
        ffi.cast("uint8_t *", quad_perm.ctypes.data),
        ffi.NULL,
    )

    # Check that the expression evaluates to [1, 0] at all points
    expected = np.array([[1.0, 0.0], [1.0, 0.0], [1.0, 0.0]])
    assert np.allclose(A, expected)


def test_mixed_mesh_expression(compile_args):
    """Test facet expression containing quantities from parent and facet mesh."""
    c_el = basix.ufl.element("Lagrange", "triangle", 1, shape=(2,))
    mesh = ufl.Mesh(c_el)

    f_c_el = basix.ufl.element("Lagrange", "interval", 1, shape=(2,))
    facet_mesh = ufl.Mesh(f_c_el)
    f_el = basix.ufl.element("P", "interval", 1)
    V = ufl.FunctionSpace(facet_mesh, f_el)
    c = ufl.Coefficient(V)

    n = ufl.FacetNormal(mesh)
    expr = c * n

    dtype = np.float64
    points = np.array([[0.3], [0.5], [0.8]], dtype=dtype)

    obj, _, _ = ffcx.codegeneration.jit.compile_expressions(
        [(expr, points)], cffi_extra_compile_args=compile_args
    )

    ffi = cffi.FFI()
    expression = obj[0]

    c_type = "double"
    c_xtype = "double"

    output = np.zeros(points.shape[0] * 2, dtype=dtype)

    # Define mesh
    coords = np.array([[0.1, 0.3, 0], [2, 0, 0.0], [0, 1, 0.0]], dtype=dtype)

    # Define exact normals
    face_normal = np.array([0.0, 0.0, 1.0])
    edges = basix.topology(basix.CellType.triangle)[1]
    tangents = np.array([coords[j] - coords[i] for i, j in edges])
    edge_normals = np.cross(tangents, face_normal)[:, :2]
    # Orient outwards: away from the centroid
    outwards = np.array([(coords[i] + coords[j]) / 2 for i, j in edges]) - coords.mean(axis=0)
    edge_normals *= np.sign(np.sum(edge_normals * outwards[:, :2], axis=1))[:, None]
    norms = np.linalg.norm(edge_normals, axis=1, keepdims=True)
    edge_normals_normalized = edge_normals / norms

    # Pack coefficients, constants, and other data for expression evaluation
    u_coeffs = np.array([0.1, 0.5], dtype=dtype)
    consts = np.array([], dtype=dtype)
    entity_index = np.array([0], dtype=np.intc)
    quad_perm = np.array([0], dtype=np.uint8)

    ref_coeff = u_coeffs[0] + points[:, 0] * (u_coeffs[1] - u_coeffs[0])
    for i, normal in enumerate(edge_normals_normalized):
        # Tabulate facet normal
        output[:] = 0
        entity_index[0] = i
        expression.tabulate_tensor_float64(
            ffi.cast(f"{c_type} *", output.ctypes.data),
            ffi.cast(f"{c_type} *", u_coeffs.ctypes.data),
            ffi.cast(f"{c_type} *", consts.ctypes.data),
            ffi.cast(f"{c_xtype} *", coords.ctypes.data),
            ffi.cast("int *", entity_index.ctypes.data),
            ffi.cast("uint8_t *", quad_perm.ctypes.data),
            ffi.NULL,
        )
        ref_sol = ref_coeff.reshape(-1, 1) * normal

        np.testing.assert_allclose(output, ref_sol.flatten())


@pytest.mark.parametrize("facet_perm", [0, 1], ids=["no_perm", "perm"])
@pytest.mark.parametrize("local_index", [0, 1, 2], ids=["facet0", "facet1", "facet2"])
def test_expression_facet_perm(compile_args, facet_perm, local_index):
    c_el = basix.ufl.element("Lagrange", "triangle", 1, shape=(2,))
    mesh = ufl.Mesh(c_el)
    expr = ufl.SpatialCoordinate(mesh)

    dtype = np.float64
    points = np.array([[0.2], [0.93], [0.99]], dtype=dtype)

    obj, _, _ = ffcx.codegeneration.jit.compile_expressions(
        [(expr, points)], cffi_extra_compile_args=compile_args
    )

    ffi = cffi.FFI()
    expression = obj[0]

    c_type = "double"
    c_xtype = "double"

    output = np.zeros((points.shape[0], 2), dtype=dtype)

    # Define single cell (local order)
    # 1----2
    # |  /
    # | /
    # 0
    coords = np.array([[0.3, 0.0, 0], [0.3, 2.0, 0.0], [1.1, 2.0, 0.0]], dtype=dtype)

    u_coeffs = np.array([], dtype=dtype)
    consts = np.array([], dtype=dtype)
    entity_index = np.array([local_index], dtype=np.intc)

    # Perm 0, means that global facet is ordered as
    # 0----1
    # and quadrature point is not reflected
    # Perm 1, means that global facet is ordered as
    # 1----0
    # and quadrature point should be reflected
    quad_perm = np.array([facet_perm], dtype=np.uint8)

    # Tabulate facet normal
    output[:] = 0
    entity_index[0] = local_index
    expression.tabulate_tensor_float64(
        ffi.cast(f"{c_type} *", output.ctypes.data),
        ffi.cast(f"{c_type} *", u_coeffs.ctypes.data),
        ffi.cast(f"{c_type} *", consts.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.cast("int *", entity_index.ctypes.data),
        ffi.cast("uint8_t *", quad_perm.ctypes.data),
        ffi.NULL,
    )

    ordered_points = points * (facet_perm == 0) + (1 - points) * (facet_perm == 1)
    facet = coords[basix.topology(basix.CellType.triangle)[1][local_index], :2]
    edge = facet[1] - facet[0]
    exact_value = facet[0] + ordered_points * edge
    np.testing.assert_allclose(output, exact_value, rtol=1e-10)


@pytest.mark.parametrize("ridge_perm", [0, 1], ids=["no_perm", "perm"])
@pytest.mark.parametrize("local_index", range(6), ids=[f"ridge{i}" for i in range(6)])
def test_expression_ridge_perm(compile_args, ridge_perm, local_index):
    """Test an expression evaluated on the ridges (edges) of a tetrahedron."""
    c_el = basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,))
    mesh = ufl.Mesh(c_el)
    expr = ufl.SpatialCoordinate(mesh)

    dtype = np.float64
    points = np.array([[0.2], [0.93], [0.99]], dtype=dtype)

    obj, _, _ = ffcx.codegeneration.jit.compile_expressions(
        [(expr, points)], cffi_extra_compile_args=compile_args
    )

    ffi = cffi.FFI()
    expression = obj[0]

    c_type = "double"
    c_xtype = "double"

    output = np.zeros((points.shape[0], 3), dtype=dtype)
    coords = np.array(
        [[0.3, 0.0, 0.1], [1.3, 0.2, 0.0], [0.4, 2.0, 0.3], [0.1, 0.5, 1.7]], dtype=dtype
    )

    u_coeffs = np.array([], dtype=dtype)
    consts = np.array([], dtype=dtype)
    entity_index = np.array([local_index], dtype=np.intc)

    # Perm 1 means that the ridge is ordered opposite to the cell-local
    # ordering, so the quadrature points are reflected
    quad_perm = np.array([ridge_perm], dtype=np.uint8)

    expression.tabulate_tensor_float64(
        ffi.cast(f"{c_type} *", output.ctypes.data),
        ffi.cast(f"{c_type} *", u_coeffs.ctypes.data),
        ffi.cast(f"{c_type} *", consts.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.cast("int *", entity_index.ctypes.data),
        ffi.cast("uint8_t *", quad_perm.ctypes.data),
        ffi.NULL,
    )

    ordered_points = points if ridge_perm == 0 else 1 - points
    v0, v1 = (coords[v] for v in basix.topology(basix.CellType.tetrahedron)[1][local_index])
    np.testing.assert_allclose(output, v0 + ordered_points * (v1 - v0))


def test_mixed_mesh_ridge_expression(compile_args):
    """Test a ridge expression with a coefficient on the ridge mesh."""
    c_el = basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,))
    mesh = ufl.Mesh(c_el)

    r_c_el = basix.ufl.element("Lagrange", "interval", 1, shape=(3,))
    ridge_mesh = ufl.Mesh(r_c_el)
    r_el = basix.ufl.element("P", "interval", 1)
    V = ufl.FunctionSpace(ridge_mesh, r_el)
    c = ufl.Coefficient(V)

    expr = c * ufl.SpatialCoordinate(mesh)

    dtype = np.float64
    points = np.array([[0.3], [0.5], [0.8]], dtype=dtype)

    obj, _, _ = ffcx.codegeneration.jit.compile_expressions(
        [(expr, points)], cffi_extra_compile_args=compile_args
    )

    ffi = cffi.FFI()
    expression = obj[0]

    c_type = "double"
    c_xtype = "double"

    output = np.zeros(points.shape[0] * 3, dtype=dtype)
    coords = np.array(
        [[0.3, 0.0, 0.1], [1.3, 0.2, 0.0], [0.4, 2.0, 0.3], [0.1, 0.5, 1.7]], dtype=dtype
    )

    # Degrees of freedom of the P1 coefficient on the ridge
    u_coeffs = np.array([0.1, 0.5], dtype=dtype)
    consts = np.array([], dtype=dtype)
    entity_index = np.array([0], dtype=np.intc)
    quad_perm = np.array([0], dtype=np.uint8)

    ref_coeff = u_coeffs[0] + points * (u_coeffs[1] - u_coeffs[0])
    for local_index, ridge in enumerate(basix.topology(basix.CellType.tetrahedron)[1]):
        output[:] = 0
        entity_index[0] = local_index
        expression.tabulate_tensor_float64(
            ffi.cast(f"{c_type} *", output.ctypes.data),
            ffi.cast(f"{c_type} *", u_coeffs.ctypes.data),
            ffi.cast(f"{c_type} *", consts.ctypes.data),
            ffi.cast(f"{c_xtype} *", coords.ctypes.data),
            ffi.cast("int *", entity_index.ctypes.data),
            ffi.cast("uint8_t *", quad_perm.ctypes.data),
            ffi.NULL,
        )

        v0, v1 = (coords[v] for v in ridge)
        x = v0 + points * (v1 - v0)
        np.testing.assert_allclose(output, (ref_coeff * x).flatten())


@pytest.mark.parametrize("ridge_perm", [0, 1], ids=["no_perm", "perm"])
@pytest.mark.parametrize("local_index", range(3), ids=[f"ridge{i}" for i in range(3)])
def test_expression_vertex_ridge(compile_args, ridge_perm, local_index):
    """Test an expression evaluated on the ridges (vertices) of a triangle.

    A vertex has no interior, so the points array has zero columns, and
    no orientation, so the quadrature permutation is ignored.
    """
    c_el = basix.ufl.element("Lagrange", "triangle", 1, shape=(2,))
    mesh = ufl.Mesh(c_el)
    expr = ufl.SpatialCoordinate(mesh)

    dtype = np.float64
    points = np.zeros((1, 0), dtype=dtype)

    obj, _, _ = ffcx.codegeneration.jit.compile_expressions(
        [(expr, points)], cffi_extra_compile_args=compile_args
    )

    ffi = cffi.FFI()
    expression = obj[0]

    c_type = "double"
    c_xtype = "double"

    output = np.zeros((1, 2), dtype=dtype)
    coords = np.array([[0.3, 0.0, 0.0], [1.3, 0.2, 0.0], [0.4, 2.0, 0.0]], dtype=dtype)

    u_coeffs = np.array([], dtype=dtype)
    consts = np.array([], dtype=dtype)
    entity_index = np.array([local_index], dtype=np.intc)
    quad_perm = np.array([ridge_perm], dtype=np.uint8)

    expression.tabulate_tensor_float64(
        ffi.cast(f"{c_type} *", output.ctypes.data),
        ffi.cast(f"{c_type} *", u_coeffs.ctypes.data),
        ffi.cast(f"{c_type} *", consts.ctypes.data),
        ffi.cast(f"{c_xtype} *", coords.ctypes.data),
        ffi.cast("int *", entity_index.ctypes.data),
        ffi.cast("uint8_t *", quad_perm.ctypes.data),
        ffi.NULL,
    )

    np.testing.assert_allclose(output[0], coords[local_index][:2])


def _tabulate_geometry_expression(expr, points, coords, output, local_index, compile_args):
    """Compile `expr` and evaluate it on one local entity of a single cell."""
    obj, _, _ = ffcx.codegeneration.jit.compile_expressions(
        [(expr, points)], cffi_extra_compile_args=compile_args
    )
    ffi = cffi.FFI()
    empty = np.array([], dtype=np.float64)
    entity_index = np.array([local_index], dtype=np.intc)
    quad_perm = np.array([0], dtype=np.uint8)
    obj[0].tabulate_tensor_float64(
        ffi.cast("double *", output.ctypes.data),
        ffi.cast("double *", empty.ctypes.data),
        ffi.cast("double *", empty.ctypes.data),
        ffi.cast("double *", coords.ctypes.data),
        ffi.cast("int *", entity_index.ctypes.data),
        ffi.cast("uint8_t *", quad_perm.ctypes.data),
        ffi.NULL,
    )


# A tetrahedron with no symmetry, so a wrong entity index cannot pass by luck
_TET_COORDS = np.array([[1.0, 0.0, 0.0], [3.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 1.0]])


@pytest.mark.parametrize("local_index", range(4), ids=[f"facet{i}" for i in range(4)])
def test_facet_edge_vectors_expression(compile_args, local_index):
    """Regression: the expression generator asked for a table name that does not exist.

    ``FacetEdgeVectors`` was mapped to ``facet_edge_vectors`` rather than
    ``facet_edge_vertices``, so building the table raised ``ValueError``.
    Form kernels were unaffected.
    """
    cell = basix.CellType.tetrahedron
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", cell, 1, shape=(3,)))

    output = np.zeros((3, 3))
    _tabulate_geometry_expression(
        ufl.geometry.FacetEdgeVectors(mesh),
        np.array([[0.33, 0.33]]),
        _TET_COORDS,
        output,
        local_index,
        compile_args,
    )

    # `access.py` builds this as `vertex0 - vertex1`, the opposite sign to
    # `ReferenceFacetEdgeVectors`, which `geometry.py` builds as
    # `vertex1 - vertex0`. That convention is shared with form kernels, so it
    # is pinned here as it stands rather than assumed.
    facet = basix.topology(cell)[-2][local_index]
    triangle_edges = basix.topology(basix.CellType.triangle)[1]
    exact = [_TET_COORDS[facet[i]] - _TET_COORDS[facet[j]] for i, j in triangle_edges]
    np.testing.assert_allclose(output, exact)


@pytest.mark.parametrize("local_index", range(6), ids=[f"ridge{i}" for i in range(6)])
def test_cell_ridge_jacobian_expression(compile_args, local_index):
    """Regression: ``CellRidgeJacobian`` was missing from the expression generator.

    No table was emitted, but the access layer still referenced it, so the
    generated C failed to compile. Form kernels were unaffected.
    """
    cell = basix.CellType.tetrahedron
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", cell, 1, shape=(3,)))

    output = np.zeros((3, 1))
    _tabulate_geometry_expression(
        ufl.geometry.CellRidgeJacobian(mesh),
        np.array([[0.3]]),
        _TET_COORDS,
        output,
        local_index,
        compile_args,
    )

    np.testing.assert_allclose(output, basix.cell.edge_jacobians(cell)[local_index])


@pytest.mark.parametrize("local_index", range(4), ids=[f"facet{i}" for i in range(4)])
def test_facet_orientation_expression(compile_args, local_index):
    """Regression: ``FacetOrientation`` was missing from the expression generator.

    Same failure mode as ``CellRidgeJacobian``: an undeclared table in the
    generated C. Form kernels were unaffected.
    """
    cell = basix.CellType.tetrahedron
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", cell, 1, shape=(3,)))

    output = np.zeros(1)
    _tabulate_geometry_expression(
        ufl.geometry.FacetOrientation(mesh),
        np.array([[0.33, 0.33]]),
        _TET_COORDS,
        output,
        local_index,
        compile_args,
    )

    assert output[0] == basix.cell.facet_orientations(cell)[local_index]


@pytest.mark.parametrize(
    "quantity,points",
    [
        # Ridge geometry outside a ridge: a cell kernel would dereference a
        # NULL entity index, a facet kernel would read the wrong table row
        (ufl.geometry.CellRidgeJacobian, [[0.2, 0.2, 0.2]]),
        (ufl.geometry.CellRidgeJacobian, [[0.3, 0.3]]),
        # Facet geometry outside a facet: in a ridge kernel the entity index
        # runs past the end of the facet table
        (ufl.geometry.FacetOrientation, [[0.3]]),
        (ufl.geometry.FacetOrientation, [[0.2, 0.2, 0.2]]),
    ],
    ids=["ridge_on_cell", "ridge_on_facet", "facet_on_ridge", "facet_on_cell"],
)
def test_expression_rejects_geometry_of_another_entity(quantity, points):
    """Geometry of a sub-entity is only allowed in a kernel over that entity."""
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)))
    q = quantity(mesh)
    expr = q[(0,) * len(q.ufl_shape)] if q.ufl_shape else q
    with pytest.raises(RuntimeError, match=f"{quantity.__name__} is only defined on a"):
        ffcx.codegeneration.jit.compile_expressions([(expr, np.array(points))])


@pytest.mark.parametrize(
    "quantity", [ufl.geometry.ReferenceCellVolume, ufl.geometry.ReferenceCellEdgeVectors]
)
def test_cell_geometry_in_cell_expression(compile_args, quantity):
    """Geometry of the whole cell is allowed in a cell expression."""
    cell = basix.CellType.tetrahedron
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", cell, 1, shape=(3,)))
    q = quantity(mesh)

    output = np.zeros(q.ufl_shape or (1,))
    _tabulate_geometry_expression(
        q, np.array([[0.2, 0.2, 0.2]]), _TET_COORDS, output, 0, compile_args
    )

    if quantity is ufl.geometry.ReferenceCellVolume:
        exact = [basix.cell.volume(cell)]
    else:
        geometry = basix.geometry(cell)
        exact = [geometry[j] - geometry[i] for i, j in basix.topology(cell)[1]]
    np.testing.assert_allclose(output, exact)


@pytest.mark.parametrize(
    "cellname", ["interval", "triangle", "quadrilateral", "tetrahedron", "hexahedron"]
)
def test_expression_entity_type_from_point_dimension(cellname):
    """Points of dimension tdim to tdim - 3 give a cell, facet, ridge or peak
    Expression. Zero-dimensional points are a facet on a 1D cell and a ridge on
    a 2D cell, so only a 3D cell has peaks. Points of dimension above tdim are
    rejected.
    """
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", cellname, 1, shape=(3,)))
    tdim = mesh.ufl_cell().topological_dimension
    x = ufl.SpatialCoordinate(mesh)
    options = ffcx.options.get_options()

    def entity_type(pdim):
        points = np.zeros((1, pdim))
        analysis = ffcx.analysis.analyze_ufl_objects([(x[0], points)], options["scalar_type"])
        ir = ffcx.ir.representation.compute_ir(analysis, {}, "", options, False)
        return ir.expressions[0].expression.entity_type

    for pdim in range(tdim + 1):
        assert entity_type(pdim) == ("cell", "facet", "ridge", "peak")[tdim - pdim]

    with pytest.raises(
        ValueError, match=f"dimension {tdim} with points of dimension {tdim + 1} not supported"
    ):
        entity_type(tdim + 1)


def _tabulate_at_vertices(expression, value_size, coeffs, coords):
    """Tabulate a single-point peak expression at each vertex of a cell."""
    ffi = cffi.FFI()
    empty = np.zeros(0, dtype=np.float64)
    quad_perm = np.zeros(1, dtype=np.uint8)
    values = []
    for local_index in range(coords.shape[0]):
        output = np.zeros(value_size, dtype=np.float64)
        entity_index = np.array([local_index], dtype=np.intc)
        expression.tabulate_tensor_float64(
            ffi.cast("double *", output.ctypes.data),
            ffi.cast("double *", coeffs.ctypes.data),
            ffi.cast("double *", empty.ctypes.data),
            ffi.cast("double *", coords.ctypes.data),
            ffi.cast("int *", entity_index.ctypes.data),
            ffi.cast("uint8_t *", quad_perm.ctypes.data),
            ffi.NULL,
        )
        values.append(output)
    return np.array(values)


@pytest.mark.parametrize(
    "cellname,coords",
    [
        ("tetrahedron", [[0.3, 0.1, 0.0], [1.3, 0.2, 0.1], [0.4, 2.0, 0.3], [0.2, 0.5, 1.7]]),
        (
            "hexahedron",
            [
                [0.1, 0.0, 0.0],
                [1.2, 0.1, 0.0],
                [0.0, 1.1, 0.2],
                [1.3, 1.0, 0.1],
                [0.0, 0.2, 1.0],
                [1.1, 0.0, 1.2],
                [0.2, 1.0, 1.1],
                [1.0, 1.3, 1.0],
            ],
        ),
    ],
)
def test_expression_peak(compile_args, cellname, coords):
    """Test an expression evaluated on the peaks (vertices) of a 3D cell.

    A vertex has no interior, so the points array has zero columns.
    """
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", cellname, 1, shape=(3,)))
    obj, _, _ = ffcx.codegeneration.jit.compile_expressions(
        [(ufl.SpatialCoordinate(mesh), np.zeros((1, 0)))], cffi_extra_compile_args=compile_args
    )
    assert obj[0].entity_dimension == 0

    coords = np.array(coords, dtype=np.float64)
    values = _tabulate_at_vertices(obj[0], 3, np.zeros(0), coords)
    np.testing.assert_allclose(values, coords)


def test_expression_peak_coefficient_gradient(compile_args):
    """A P2 coefficient and its gradient at the peaks of an affine tetrahedron."""
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)))
    element = basix.ufl.element("Lagrange", "tetrahedron", 2)
    u = ufl.Coefficient(ufl.FunctionSpace(mesh, element))
    expr = ufl.as_vector([u, *ufl.grad(u)])

    obj, _, _ = ffcx.codegeneration.jit.compile_expressions(
        [(expr, np.zeros((1, 0)))], cffi_extra_compile_args=compile_args
    )

    def f(x):
        return 1 + x[0] + 2 * x[1] * x[2] - x[0] ** 2 + 0.5 * x[2]

    def grad_f(x):
        return np.array([1 - 2 * x[0], 2 * x[2], 2 * x[1] + 0.5])

    coords = np.array(
        [[0.3, 0.1, 0.0], [1.3, 0.2, 0.1], [0.4, 2.0, 0.3], [0.2, 0.5, 1.7]], dtype=np.float64
    )
    # P2 interpolates a quadratic exactly; its dofs are point evaluations
    X = element.basix_element.points
    x = coords[0] + X @ (coords[1:] - coords[0])
    u_dofs = np.array([f(p) for p in x])

    values = _tabulate_at_vertices(obj[0], 4, u_dofs, coords)
    exact = np.array([[f(v), *grad_f(v)] for v in coords])
    np.testing.assert_allclose(values, exact, atol=1e-12)


def test_mixed_mesh_peak_expression(compile_args):
    """A peak expression with data on the parent and on the peak mesh."""
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)))
    point_mesh = ufl.Mesh(basix.ufl.element("Lagrange", "point", 0, shape=(3,), discontinuous=True))
    c = ufl.Coefficient(ufl.FunctionSpace(point_mesh, basix.ufl.element("Lagrange", "point", 0)))
    u = ufl.Coefficient(ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "tetrahedron", 1)))
    expr = c * u * ufl.SpatialCoordinate(point_mesh)

    obj, _, _ = ffcx.codegeneration.jit.compile_expressions(
        [(expr, np.zeros((1, 0)))], cffi_extra_compile_args=compile_args
    )

    coords = np.array(
        [[0.3, 0.1, 0.0], [1.3, 0.2, 0.1], [0.4, 2.0, 0.3], [0.2, 0.5, 1.7]], dtype=np.float64
    )
    c_dof = 1.5
    u_dofs = np.array([0.2, -1.0, 0.7, 2.0])
    values = _tabulate_at_vertices(obj[0], 3, np.array([c_dof, *u_dofs]), coords)
    np.testing.assert_allclose(values, c_dof * u_dofs[:, None] * coords, atol=1e-12)


@pytest.mark.parametrize("cellname", ["triangle", "interval"])
def test_peak_expression_rejects_data_on_entities_of_other_dimension(cellname):
    """A peak maps to a cell of a coefficient's mesh, so a facet or edge mesh is rejected."""
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)))
    sub_mesh = ufl.Mesh(basix.ufl.element("Lagrange", cellname, 1, shape=(3,)))
    c = ufl.Coefficient(ufl.FunctionSpace(sub_mesh, basix.ufl.element("Lagrange", cellname, 1)))
    expr = c * ufl.SpatialCoordinate(mesh)[0]
    with pytest.raises(ValueError, match="Cannot evaluate an expression on peaks"):
        ffcx.codegeneration.jit.compile_expressions([(expr, np.zeros((1, 0)))])


def test_expression_without_domain(compile_args):
    # A literal has no domain, so no cell, and needs no element tables
    points = np.array([[0.0, 0.0], [1.0, 0.0]])
    obj, _, _ = ffcx.codegeneration.jit.compile_expressions(
        [(ufl.as_ufl(2.0), points)], cffi_extra_compile_args=compile_args
    )
    assert obj[0] is not None


def test_element_tables_need_a_cell():
    from ffcx.ir.analysis.modified_terminals import analyse_modified_terminal
    from ffcx.ir.elementtables import build_optimized_tables
    from ffcx.ir.representationutils import QuadratureRule

    e = basix.ufl.element("P", "triangle", 1)
    mesh = ufl.Mesh(basix.ufl.element("P", "triangle", 1, shape=(2,)))
    f = ufl.Coefficient(ufl.FunctionSpace(mesh, e))
    mt = analyse_modified_terminal(ufl.classes.ReferenceValue(f))
    rule = QuadratureRule(np.array([[1 / 3, 1 / 3]]), np.array([0.5]))
    hash(rule)  # rules are hashed as dict keys before their tables are built
    with pytest.raises(ValueError, match="no cell"):
        build_optimized_tables(
            rule, None, "cell", "cell", [mt], {}, False, False, rtol=1e-6, atol=1e-9
        )


skip_complex_windows = pytest.mark.skipif(
    sys.platform.startswith("win32"), reason="missing _Complex not supported on Windows"
)


def check_constant_value(value, expected, dtype, compile_args):
    """Check a value that is constant on the cell, in an expression and in a form."""
    mesh = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    v = ufl.TestFunction(ufl.FunctionSpace(mesh, basix.ufl.element("Lagrange", "triangle", 1)))

    options = {"scalar_type": dtype}
    expressions, module, _ = ffcx.codegeneration.jit.compile_expressions(
        [(value(mesh), np.array([[0.3, 0.3]]))],
        options=options,
        cffi_extra_compile_args=compile_args,
    )
    forms, form_module, _ = ffcx.codegeneration.jit.compile_forms(
        [value(mesh) * ufl.conj(v) * ufl.dx], options=options, cffi_extra_compile_args=compile_args
    )

    c_type = dtype_to_c_type(dtype)
    coords = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    for ffi, kernels, reference in (
        (module.ffi, expressions[0], [expected]),
        (form_module.ffi, forms[0].form_integrals[0], [expected / 6] * 3),
    ):
        A = np.zeros(len(reference), dtype=dtype)
        getattr(kernels, f"tabulate_tensor_{dtype}")(
            ffi.cast(f"{c_type} *", A.ctypes.data),
            ffi.NULL,
            ffi.NULL,
            ffi.cast("double *", coords.ctypes.data),
            ffi.NULL,
            ffi.NULL,
            ffi.NULL,
        )
        assert np.allclose(A, reference)


@pytest.mark.parametrize(
    "dtype", ["float64", pytest.param("complex128", marks=skip_complex_windows)]
)
def test_integer_operands_are_not_truncated(compile_args, dtype):
    """Division of integer values is not integer division."""

    def value(mesh):
        return ufl.conditional(ufl.gt(ufl.SpatialCoordinate(mesh)[0], 5), 2, 1) / 2

    check_constant_value(value, 0.5, dtype, compile_args)


@skip_complex_windows
def test_real_base_with_complex_exponent(compile_args):
    """The imaginary part of the exponent of a real base is kept."""

    # A literal, as UFL does not return from its check of comparisons in a
    # complex form for an exponent that is a Constant or Coefficient
    exponent = 2 + 1j

    def value(mesh):
        return (1 + ufl.CellVolume(mesh)) ** exponent

    check_constant_value(value, 1.5**exponent, "complex128", compile_args)
