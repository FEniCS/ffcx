# Copyright (C) 2023 Igor A. Baratta
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Mass action demo."""

import basix.ufl
import ufl

P = 3
cell_type = basix.CellType.hexahedron
# create element with tensor product order
family = basix.ElementFamily.P
dof_ordering = basix.finite_element.tp_dof_ordering(family, cell_type, P)
element = basix.ufl.wrap_element(
    basix.create_element(
        family, cell_type, P, basix.LagrangeVariant.gll_warped, dof_ordering=dof_ordering
    )
)

coords = basix.ufl.element(basix.ElementFamily.P, cell_type, 1, shape=(3,))
mesh = ufl.Mesh(coords)
V = ufl.FunctionSpace(mesh, element)
x = ufl.SpatialCoordinate(mesh)

v = ufl.TestFunction(V)
u = ufl.TrialFunction(V)
a = ufl.inner(u, v) * ufl.dx

w = ufl.Coefficient(V)
L = ufl.action(a, w)
