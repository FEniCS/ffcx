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

Clang can generate slower code for sums of ``std::complex`` than for sums of
C complex numbers. Most complex C++ kernels are as fast as C, but in tests on
an Arm64 CPU a few were 20% to 40% slower at ``-O2``. Allowing Clang to
reorder floating-point additions removes most of this difference:

.. code-block:: console

   clang++ -std=c++20 -O2 -ffp-contract=fast \
       -fassociative-math -fno-signed-zeros -fno-trapping-math -c poisson.cpp

``-ffast-math`` includes the last three options. It has a similar effect, but
also lets the compiler assume that there are no NaNs or infinities. Either
choice changes results in their last bits, and also makes C kernels faster.
See :doc:`compiler-flags` before using them.

GCC does not need extra options. On average, its complex C++ kernels were as
fast as C at ``-O2`` and ``-O3``, although individual kernels differ.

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
