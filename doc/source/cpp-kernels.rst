C++ kernels
===========

FFCx generates C kernels by default. Set the ``language`` option to ``C++``
to generate C++ source instead, for example to build a project with a C++
compiler only, or so that link-time optimisation can inline kernels into
C++ code:

.. code-block:: console

   ffcx --language C++ poisson.py

This writes ``poisson.h`` and ``poisson.cpp``, which requires C++20. The
kernels and UFCx objects have C linkage and the interface of ``ufcx.h``, so
they are used in the same way as those generated as C.

Complex kernels use ``std::complex``. The generated header declares named
complex kernels with ``std::complex`` arguments, so it can be included in
C++ only. Complex kernels are not supported with MSVC, for which ``ufcx.h``
does not declare them.

Common kernels for real and complex scalars
-------------------------------------------

With a complex scalar type, each kernel is a function template over the
scalar type, and is used for real scalars of the same precision too. The type
of ``coordinate_dofs`` is the real type of the scalar type. For example, ``--scalar_type complex128`` sets both ``tabulate_tensor_complex128``
and ``tabulate_tensor_float64``:

.. code-block:: console

   ffcx --language C++ --scalar_type complex128 poisson.py

The form must be valid for complex scalars, i.e. antilinear in the test
function, for example by using ``ufl.inner(u, v)``. The kernel for real scalars
is null if the integral contains a complex number such as ``1j``. With a real
scalar type, kernels are generated for that type only.

Just-in-time compilation
------------------------

The same option selects C++ in the JIT interface:

.. code-block:: python

   compiled_forms, module, code = compile_forms([a], options={"language": "C++"})

or, with DOLFINx, ``form_compiler_options={"language": "C++"}``. Set the
compiler through the build environment, for example ``CXX=clang++``. Extra
compiler arguments are passed as for C, see :doc:`compiler-flags`.
