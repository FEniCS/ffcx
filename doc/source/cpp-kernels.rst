C++ kernels
===========

FFCx generates C kernels by default. Set the ``language`` option to ``C++``
to generate C++ source instead, for example to use complex numbers on
Windows, to build a project with a C++ compiler only, or so that link-time
optimisation can inline kernels into C++ code:

.. code-block:: console

   ffcx --language C++ poisson.py

This writes ``poisson.h`` and ``poisson.cpp``, which requires C++20. The
kernels and UFCx objects have C linkage and the interface of ``ufcx.h``, so
they are used in the same way as those generated as C.

Complex kernels use ``std::complex``. The generated header declares named
complex kernels with ``std::complex`` arguments, so it can be included in
C++ only.

With a complex scalar type, each kernel is a function template over the scalar
type, which is instantiated for the requested type only. The type of
``coordinate_dofs`` is the real type of the scalar type. The template can also
be instantiated for the real type of the same precision by C++ code that
includes ``poisson.cpp``, unless the form contains a complex number such as
``1j``. With a real scalar type, kernels are not templates.

Complex numbers on Windows
--------------------------

The Microsoft compiler does not support the C99 complex types, so on Windows
complex kernels must be generated as C++. JIT compilation of a complex form
as C raises ``NotImplementedError``. DOLFINx selects C++ for complex forms on
Windows.

``ufcx.h`` names the scalar types of the complex kernels ``ufcx_complex64``
and ``ufcx_complex128``. With the Microsoft compiler these are structs that
hold the real and imaginary parts, and otherwise ``float _Complex`` and
``double _Complex``. All have the memory layout of ``std::complex``. In
Python, CFFI uses ``float _Complex`` and ``double _Complex`` on all platforms.

Performance of complex kernels
------------------------------

Complex C++ kernels are on average as fast as C kernels, and need no extra
compiler options. Generated code writes some operations on ``std::complex`` in
a form that compilers optimise better:

- ``a = +b`` copies an array entry. GCC does not vectorise ``a = b``, which
  copies a struct.
- ``a = a + b`` updates an entry, unless ``b`` is a product. Clang does not
  vectorise some loops with ``a += b``.

In tests on an Arm64 CPU with Clang at ``-O2``, no kernel was more than about
10% slower than C. Individual kernels can differ more with GCC: one was 20%
slower at ``-O2``, and 90% slower in single precision at ``-O3``.

Just-in-time compilation
------------------------

The same option selects C++ in the JIT interface:

.. code-block:: python

   compiled_forms, module, code = compile_forms([a], options={"language": "C++"})

or, with DOLFINx, ``form_compiler_options={"language": "C++"}``. Set the
compiler through the build environment, for example ``CXX=clang++``. Extra
compiler arguments are passed as for C, see :doc:`compiler-flags`. For C++
kernels the JIT signature also includes the ``CXX``, ``CXXFLAGS`` and
``LDCXXSHARED`` environment variables.
