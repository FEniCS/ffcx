Sum factorisation
=================

FFCx uses sum factorisation by default wherever the elements and
quadrature rule support it and it is estimated to pay. The
``sum_factorization`` code-generation option takes three values:

- ``"auto"`` (the default): use sum factorisation where it is supported,
  except for bilinear forms with too few DOFs for it to pay (see
  `Automatic fallback`_).
- ``"always"``: use sum factorisation wherever it is supported.
- ``"never"``: always use ordinary quadrature.

The former values ``True`` and ``False`` are deprecated. They mean
``"always"`` and ``"never"``, with a ``FutureWarning``.

Applications do not need to set it explicitly.

For eligible cell integrals, FFCx evaluates coefficients, the spatial
coordinate and the cell Jacobian on the tensor-product quadrature rule, then
contracts the argument tables one direction at a time. This reduces the
work for a bilinear form of degree :math:`p` in dimension :math:`d` from
:math:`O(p^{3d})` to :math:`O(p^{2d+1})` when the number of quadrature points
per direction grows proportionally to :math:`p`.

The contraction uses the symmetry of the integrand. A block of the element
tensor equal to the transpose of another, such as the blocks coupling two
components of the displacement in an elasticity operator, is not
contracted: the other block's sums also update it. A block equal to its own
transpose, such as a Laplacian on a hexahedron with a non-affine geometry,
contracts one of each pair of terms with exchanged test and trial
derivatives, and adds the result and its transpose to the element tensor,
where that saves enough work to pay for the transposed updates.

On hexahedra, blocks contracted with the same basis tables, such as the
diagonal component blocks of an elasticity operator, are contracted
together in one loop nest. Their integrand factors are stored side by side
before the points of the last direction, so each contraction stage sums
all the blocks in one contiguous stretch with the same table value. This
gives longer vector loops and generates the code for those blocks once.
Each stage of such a nest begins at a compiler barrier
(``FFCX_COMPILER_BARRIER``, which GCC and Clang define as an empty
assembly statement that clobbers memory). The stage's input is complete at
the barrier, so the kernel is unchanged, but GCC's analysis of each load
no longer searches the earlier stages, which otherwise dominates its
compile time.

Element and quadrature requirements
-----------------------------------

Directional contractions require cell integrals on quadrilaterals or
hexahedra, with argument elements whose basis tables admit a supported
tensor-product representation and a tensor-product quadrature rule.
FFCx constructs tensor-product rules for the supported quadrature schemes
on these cells.

Lagrange and discontinuous Lagrange elements created with
``basix.ufl.element`` are sum factorised. They number their degrees of
freedom (DOFs) by mesh entity, so the generated kernel reorders the DOFs
it reads into tensor-product order and maps its contributions back to the
element's DOFs. FFCx preserves the supplied element's DOF ordering.
Passing the ordering from Basix's ``tp_dof_ordering`` to
``create_element`` numbers the DOFs in tensor-product order, which avoids
the reordering:

.. code-block:: python

   import basix
   import basix.ufl

   family, cell_type, degree = basix.ElementFamily.P, basix.CellType.hexahedron, 4
   element = basix.ufl.wrap_element(
       basix.create_element(
           family,
           cell_type,
           degree,
           lagrange_variant=basix.LagrangeVariant.gll_warped,
           dof_ordering=basix.finite_element.tp_dof_ordering(family, cell_type, degree),
       )
   )

Use ``basix.CellType.quadrilateral`` for a quad mesh. Vector and tensor
spaces can be built from this scalar element using
``basix.ufl.blocked_element``.

In DOLFINx, create the function space using this element and compile the
form normally. Given a hexahedral mesh ``mesh``:

.. code-block:: python

   import ufl
   from dolfinx import fem

   V = fem.functionspace(mesh, element)
   u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
   a = ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx
   compiled_a = fem.form(a)

With the direct FFCx JIT interface, the same default applies:

.. code-block:: python

   from ffcx.codegeneration.jit import compile_forms

   compiled_forms, module, code = compile_forms([a])

Automatic fallback
------------------

FFCx uses ordinary quadrature when the integral cannot use directional
contractions. This includes other cell types, facet integrals, argument
tables without supported tensor factors, assembly of only the diagonal
(``part="diagonal"``), and custom or vertex quadrature rules without
tensor-product information. These cases do not require
disabling the option. A coefficient or geometry table without tensor
factors can still be evaluated normally inside a supported contraction.
FFCx also uses ordinary quadrature when a kernel's arrays would not fit the
stack limit described below.

With few DOFs, contracting one direction at a time saves little work, and
its loops cost more per operation than ordinary quadrature's. For a
bilinear form, and with ``sum_factorization`` left at ``"auto"``, FFCx
estimates the multiply-adds that contracting the argument tables takes each
way, and uses sum factorisation only if it cuts them by at least the factor
``sum_factorization_min_speedup``, which defaults to ``1.33``. Low degree
forms with several terms, such as a Poisson operator with degree 1 elements
on quadrilaterals, then use ordinary quadrature. Linear forms are always sum factorised, since evaluating their
coefficients one direction at a time pays even at low degree. So are
bilinear forms with degree 1 arguments on a rule with two points in each
direction (``quadrature_degree`` 2 or 3) whose terms each contain a
derivative, such as Poisson and elasticity operators: FFCx then expands the
contraction into scalar code that shares equal sums, which does much less
work than the estimate assumes. The expansion is limited to keep the kernel
within the instruction cache, so elasticity on hexahedra keeps ordinary
quadrature, and uses the loop contraction if sum factorisation is
requested. Set
``sum_factorization`` to ``"always"`` to use sum factorisation wherever it
is available.

Stack usage
-----------

A sum-factorised kernel evaluates the integrand, coefficients and geometry
at every point of the quadrature rule and keeps these values in arrays on
the stack. The space they take grows with the number of quadrature points,
so cubically with the degree on hexahedra, and with the number of terms in
the integrand. For example, an elasticity form on hexahedra takes about
126 KiB of stack per kernel call at degree 4 and about 510 KiB at degree 8.

The main thread of a program usually has 8 MiB of stack, but other threads
can have much less: 512 KiB for secondary threads on macOS, and 128 KiB for
threads on musl-based systems such as Alpine Linux. A kernel that exceeds
its thread's stack crashes the program.

The ``sum_factorization_stack_limit`` option bounds this space, in bytes.
It defaults to 256 KiB. When a kernel's arrays would exceed it, FFCx splits
the terms of the integrand into batches and evaluates and contracts one
batch at a time, so that each batch's arrays fit. This costs some speed:
the integrand is evaluated once per batch, and the element tensor is
updated once per batch. If even a single term does not fit, for example
with very large quadrature rules, FFCx uses ordinary quadrature for that
integral. Set the option to ``0`` for no limit.

With the FFCx JIT:

.. code-block:: python

   compiled_forms, module, code = compile_forms(
       [a], options={"sum_factorization_stack_limit": 96 * 1024}
   )

With DOLFINx:

.. code-block:: python

   compiled_a = fem.form(
       a, form_compiler_options={"sum_factorization_stack_limit": 96 * 1024}
   )

From the command line:

.. code-block:: console

   ffcx --sum_factorization_stack_limit 98304 forms.py

Lower the limit if kernels run on threads with small stacks: about 96 KiB is
safe for 128 KiB threads. Raise it, or set it to ``0``, if kernels only run on
threads with large stacks, such as the main thread, and the fastest kernels
at high degree matter more.

Requiring or disabling sum factorisation
----------------------------------------

To use ordinary quadrature explicitly with the FFCx JIT:

.. code-block:: python

   compiled_forms, module, code = compile_forms(
       [a], options={"sum_factorization": "never"}
   )

With DOLFINx, set the corresponding form compiler option:

.. code-block:: python

   compiled_a = fem.form(
       a, form_compiler_options={"sum_factorization": "never"}
   )

From the command line:

.. code-block:: console

   ffcx --sum_factorization never forms.py

Pass ``"always"`` in place of ``"never"`` to use sum factorisation wherever
it is supported, whatever the estimated cost.

This option controls kernel generation. C compiler flags are configured
separately; see :doc:`compiler-flags` for suggested optimization and FMA
settings.
