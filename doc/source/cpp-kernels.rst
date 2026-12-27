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

Just-in-time compilation
------------------------

The same option selects C++ in the JIT interface:

.. code-block:: python

   compiled_forms, module, code = compile_forms([a], options={"language": "C++"})

or, with DOLFINx, ``form_compiler_options={"language": "C++"}``. Set the
compiler through the build environment, for example ``CXX=clang++``. Extra
compiler arguments are passed as for C, see :doc:`compiler-flags`.
