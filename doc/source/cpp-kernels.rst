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

Just-in-time compilation
------------------------

The same option selects C++ in the JIT interface:

.. code-block:: python

   compiled_forms, module, code = compile_forms([a], options={"language": "C++"})

or, with DOLFINx, ``form_compiler_options={"language": "C++"}``. Set the
compiler through the build environment, for example ``CXX=clang++``. Extra
compiler arguments are passed as for C, see :doc:`compiler-flags`.
