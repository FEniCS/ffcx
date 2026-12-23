# Copyright (C) 2004-2026 Garth N. Wells and Jack S. Hale
#
# This file is part of FFCx.(https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Just-in-time compilation."""

from __future__ import annotations

import importlib.machinery
import importlib.util
import io
import logging
import os
import re
import sys
import sysconfig
import tempfile
import time
from collections.abc import Sequence
from contextlib import redirect_stdout
from pathlib import Path
from types import ModuleType

import cffi
import numpy as np
import numpy.typing as npt
import ufl

import ffcx
import ffcx.naming
from ffcx.codegeneration import get_include_path
from ffcx.codegeneration.C.file_template import libraries as _libraries
from ffcx.options import Options, _OptionValue

logger = logging.getLogger("ffcx")
root_logger = logging.getLogger()

# Get declarations directly from ufcx.h
file_dir = os.path.dirname(os.path.abspath(__file__))
with open(file_dir + "/ufcx.h") as f:
    ufcx_h = "".join(f.readlines())

# Emulate C preprocessor on UFCX_NO_COMPLEX.
# On win32, strip complex declarations so that CFFI's generated C wrapper
# does not contain "double _Complex" which MSVC cannot compile in C17 mode.
# Complex win32 kernels add their own declarations (using double_Complex)
# inside _compile_objects.
if sys.platform.startswith("win32"):
    ufcx_h_no_complex = re.sub(
        r"\#ifndef UFCX_NO_COMPLEX.*?\#endif // UFCX_NO_COMPLEX",
        "",
        ufcx_h,
        flags=re.DOTALL,
    )
    ufcx_h = ufcx_h_no_complex
else:
    ufcx_h = ufcx_h.replace("#ifndef UFCX_NO_COMPLEX", "")
    ufcx_h = ufcx_h.replace("#endif // UFCX_NO_COMPLEX", "")
    # Strip the MSVC branch (#else ... #endif), keeping only the C99
    # (float _Complex) typedef so CFFI's regex only finds one declaration.
    ufcx_h = re.sub(
        r"#else  // UFCX_MSVC_COMPLEX_SUPPORT.*?#endif // UFCX_MSVC_COMPLEX_SUPPORT\n",
        "",
        ufcx_h,
        flags=re.DOTALL,
    )
    ufcx_h = ufcx_h.replace("#if !defined(UFCX_MSVC_COMPLEX_SUPPORT)\n", "")

# Build win32-safe complex declarations for use in CFFI cdef when compiling
# a complex kernel: same content as the full ufcx.h but with MSVC-compatible
# double_Complex / float_Complex names, preceded by struct typedefs that
# tell CFFI the layout of those types.
if sys.platform.startswith("win32"):
    with open(file_dir + "/ufcx.h") as _f:
        _ufcx_h_cx = _f.read()
    _ufcx_h_cx = _ufcx_h_cx.replace("#ifndef UFCX_NO_COMPLEX", "")
    _ufcx_h_cx = _ufcx_h_cx.replace("#endif // UFCX_NO_COMPLEX", "")
    # Strip the C99 branch (#if !defined(UFCX_MSVC_COMPLEX_SUPPORT) ... #else)
    # from the cdef copy of ufcx.h, keeping the MSVC float_Complex branch.
    import re as _re

    _ufcx_h_cx = _re.sub(
        r"#if !defined\(UFCX_MSVC_COMPLEX_SUPPORT\).*?#else  // UFCX_MSVC_COMPLEX_SUPPORT\n",
        "",
        _ufcx_h_cx,
        flags=_re.DOTALL,
    )
    _ufcx_h_cx = _ufcx_h_cx.replace("#endif // UFCX_MSVC_COMPLEX_SUPPORT\n", "")
    _ufcx_h_cx = _ufcx_h_cx.replace("double _Complex", "double_Complex")
    _ufcx_h_cx = _ufcx_h_cx.replace("float _Complex", "float_Complex")
    # Layout-compatible struct definitions so CFFI understands the types
    _cx_type_decls = (
        "typedef struct { float real; float imag; } float_Complex;\n"
        "typedef struct { double real; double imag; } double_Complex;\n"
    )
    UFC_INTEGRAL_DECL_WIN32_COMPLEX = (
        _cx_type_decls
        + "\n".join(
            re.findall(
                r"typedef void ?\(ufcx_tabulate_tensor_float32\).*?\);", _ufcx_h_cx, re.DOTALL
            )
        )
        + "\n".join(
            re.findall(
                r"typedef void ?\(ufcx_tabulate_tensor_float64\).*?\);", _ufcx_h_cx, re.DOTALL
            )
        )
        + "\n".join(
            re.findall(
                r"typedef void ?\(ufcx_tabulate_tensor_complex64\).*?\);", _ufcx_h_cx, re.DOTALL
            )
        )
        + "\n".join(
            re.findall(
                r"typedef void ?\(ufcx_tabulate_tensor_complex128\).*?\);", _ufcx_h_cx, re.DOTALL
            )
        )
        + "\n".join(
            re.findall(r"typedef struct ufcx_integral.*?ufcx_integral;", _ufcx_h_cx, re.DOTALL)
        )
    )

header = ufcx_h.split("<HEADER_DECL>")[1].split("</HEADER_DECL>")[0].strip(" /\n")
header = header.replace("{", "{{").replace("}", "}}")
UFC_HEADER_DECL = header + "\n"

UFC_FORM_DECL = "\n".join(re.findall("typedef struct ufcx_form.*?ufcx_form;", ufcx_h, re.DOTALL))

UFC_INTEGRAL_DECL = "\n".join(
    re.findall(r"typedef void ?\(ufcx_tabulate_tensor_float32\).*?\);", ufcx_h, re.DOTALL)
)
UFC_INTEGRAL_DECL += "\n".join(
    re.findall(r"typedef void ?\(ufcx_tabulate_tensor_float64\).*?\);", ufcx_h, re.DOTALL)
)
UFC_INTEGRAL_DECL += "\n".join(
    re.findall(r"typedef void ?\(ufcx_tabulate_tensor_complex64\).*?\);", ufcx_h, re.DOTALL)
)
UFC_INTEGRAL_DECL += "\n".join(
    re.findall(r"typedef void ?\(ufcx_tabulate_tensor_complex128\).*?\);", ufcx_h, re.DOTALL)
)

UFC_INTEGRAL_DECL += "\n".join(
    re.findall("typedef struct ufcx_integral.*?ufcx_integral;", ufcx_h, re.DOTALL)
)

UFC_EXPRESSION_DECL = "\n".join(
    re.findall("typedef struct ufcx_expression.*?ufcx_expression;", ufcx_h, re.DOTALL)
)


def _compute_option_signature(options: Options) -> str:
    """Return options signature (some options should not affect signature)."""
    return str(sorted(options.items()))


# Modules imported in this process, keyed by (module name, cache directory).
# A module name signs the forms, options and compilation flags, so a repeat
# lookup is the same generated code. The extension stays mapped once
# imported, so an entry costs only a dict slot.
_CompiledModule = tuple[list[object], ModuleType]
_JitResult = tuple[list[object], ModuleType, tuple[str | None, str | None]]
_Expression = tuple[ufl.core.expr.Expr, npt.NDArray[np.floating]]
_loaded_modules: dict[tuple[str, str], _CompiledModule] = {}


def _load_extension_module(module_name: str, cache_dir: Path) -> ModuleType | None:
    """Import a compiled extension module from ``cache_dir`` by name.

    The file name follows from the module name, so probe the candidate
    suffixes rather than scan the directory. A scan costs a ``listdir``
    of a directory that grows with every form ever compiled, on every
    cache hit.

    Args:
        module_name: Module name, without extension suffix.
        cache_dir: Directory holding the compiled module.

    Returns:
        The imported module, or ``None`` if absent.
    """
    for suffix in importlib.machinery.EXTENSION_SUFFIXES:
        path = cache_dir / (module_name + suffix)
        if not path.is_file():
            continue
        spec = importlib.util.spec_from_file_location(module_name, path)
        if spec is None or spec.loader is None:
            continue
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module
    return None


def get_cached_module(
    module_name: str, object_names: Sequence[str], cache_dir: str | os.PathLike[str], timeout: int
) -> _CompiledModule | tuple[None, None]:
    """Look for an existing C file and wait for compilation, or if it does not exist, create it."""
    cache_dir = Path(cache_dir)

    # Re-use an imported module rather than repeating the
    # module_from_spec/exec_module round trip on every hit.
    key = (module_name, str(cache_dir))
    if (cached := _loaded_modules.get(key)) is not None:
        return cached

    c_filename = cache_dir.joinpath(module_name).with_suffix(".c")
    ready_name = c_filename.with_suffix(".c.cached")

    # Ensure cache dir exists
    cache_dir.mkdir(exist_ok=True, parents=True)

    try:
        # Create C file with exclusive access
        with open(c_filename, "x"):
            pass
        return None, None
    except FileExistsError:
        logger.info("Cached C file already exists: " + str(c_filename))

        # Now, wait for ready
        for i in range(timeout):
            if os.path.exists(ready_name):
                compiled_module = _load_extension_module(module_name, cache_dir)
                if compiled_module is None:
                    raise ModuleNotFoundError("Unable to find JIT module.")

                compiled_objects = [getattr(compiled_module.lib, name) for name in object_names]
                _loaded_modules[key] = (compiled_objects, compiled_module)
                return compiled_objects, compiled_module

            logger.info(f"Waiting for {ready_name} to appear.")
            time.sleep(1)
        raise TimeoutError(
            "JIT compilation timed out, probably due to a failed previous compile. "
            f"Try cleaning cache (e.g. remove {c_filename}) or increase timeout option."
        )


def _compilation_signature(cffi_extra_compile_args: list[str], cffi_debug: bool) -> str:
    """Compute the compilation-inputs part of the signature.

    Used to avoid cache conflicts across Python versions, architectures, installs.

    - ``EXT_SUFFIX`` gives the implementation, Python version and ABI
      flags, e.g. ``.cpython-312-darwin.so``.
    - ``get_platform`` gives the architecture and, on macOS, the
      deployment target.
    """
    return (
        str(cffi_extra_compile_args)
        + str(cffi_debug)
        + sysconfig.get_platform()
        + str(sysconfig.get_config_var("EXT_SUFFIX"))
    )


def compile_forms(
    forms: list[ufl.Form],
    options: Options | dict[str, _OptionValue] | None = None,
    cache_dir: Path | None = None,
    timeout: int = 10,
    cffi_extra_compile_args: list[str] | None = None,
    cffi_verbose: bool = False,
    cffi_debug: bool = False,
    cffi_libraries: list[str] | None = None,
    visualise: bool | str | None = False,
) -> _JitResult:
    """Compile a list of UFL forms into UFCx Python objects.

    Args:
        forms: List of ufl.form to compile.
        options: Options
        cache_dir: Cache directory
        timeout: Timeout
        cffi_extra_compile_args: Extra compilation args for CFFI
        cffi_verbose: Use verbose compile
        cffi_debug: Use compiler debug mode
        cffi_libraries: libraries to use with compiler
        visualise: If set, the image format in which to store the IR
            graphs, e.g. "pdf" or "png". `True` means "pdf".
    """
    p = ffcx.options.get_options(options)
    cffi_extra_compile_args = cffi_extra_compile_args or []
    cffi_libraries = cffi_libraries or []

    # If requested, replace bi-linear forms by their diagonal part
    if p["part"] == "diagonal":
        for i, form in enumerate(forms):
            arguments = form.arguments()
            numbers = tuple(sorted(set(a.number() for a in arguments)))
            arity = len(numbers)
            if arity == 2:
                blocked_form = ufl.extract_blocks(form, replace_argument=False)
                if isinstance(blocked_form, ufl.form.Form):
                    # If there are no sub-elements, continue
                    continue
                diagonal_form = ufl.ZeroBaseForm(())
                for j, row in enumerate(blocked_form):
                    assert isinstance(row, tuple)
                    block = row[j]
                    if block is not None:
                        diagonal_form += block
                if diagonal_form == 0:
                    raise RuntimeError("Diagonal form seems to be zero.")
                forms[i] = diagonal_form

    # Get a signature for these forms
    module_name = "libffcx_forms_" + ffcx.naming.compute_signature(
        forms,
        _compute_option_signature(p) + _compilation_signature(cffi_extra_compile_args, cffi_debug),
    )

    form_names = [ffcx.naming.form_name(form, i, module_name) for i, form in enumerate(forms)]

    persistent_cache = cache_dir is not None
    if cache_dir is not None:
        cache_dir = Path(cache_dir)
        obj, mod = get_cached_module(module_name, form_names, cache_dir, timeout)
        if obj is not None:
            assert mod is not None
            return obj, mod, (None, None)
    else:
        cache_dir = Path(tempfile.mkdtemp())

    try:
        _is_complex = np.issubdtype(p["scalar_type"], np.complexfloating) or (
            isinstance(p["scalar_type"], str) and "complex" in p["scalar_type"]
        )
        _integral_decl = (
            UFC_INTEGRAL_DECL_WIN32_COMPLEX
            if sys.platform.startswith("win32") and _is_complex
            else UFC_INTEGRAL_DECL
        )
        decl = (
            UFC_HEADER_DECL.format(np.dtype(p["scalar_type"]).name) + _integral_decl + UFC_FORM_DECL
        )

        form_template = "extern ufcx_form {name};\n"
        for name in form_names:
            decl += form_template.format(name=name)

        impl = _compile_objects(
            decl,
            forms,
            form_names,
            module_name,
            p,
            cache_dir,
            cffi_extra_compile_args,
            cffi_verbose,
            cffi_debug,
            cffi_libraries,
            visualise=visualise,
        )
    except Exception as e:
        try:
            # remove c file so that it will not timeout next time
            c_filename = cache_dir.joinpath(module_name + ".c")
            os.replace(c_filename, c_filename.with_suffix(".c.failed"))
        except Exception:
            pass
        raise e

    obj, module = _load_objects(cache_dir, module_name, form_names, persistent_cache)
    return obj, module, (decl, impl)


def compile_expressions(
    expressions: list[_Expression],
    options: Options | dict[str, _OptionValue] | None = None,
    cache_dir: Path | None = None,
    timeout: int = 10,
    cffi_extra_compile_args: list[str] | None = None,
    cffi_verbose: bool = False,
    cffi_debug: bool = False,
    cffi_libraries: list[str] = [],
    visualise: bool | str | None = False,
) -> _JitResult:
    """Compile a list of UFL expressions into UFCx Python objects.

    Args:
        expressions: List of (UFL expression, evaluation points).
        options: Options
        cache_dir: Cache directory
        timeout: Timeout
        cffi_extra_compile_args: Extra compilation args for CFFI
        cffi_verbose: Use verbose compile
        cffi_debug: Use compiler debug mode
        cffi_libraries: libraries to use with compiler
        visualise: If set, the image format in which to store the IR
            graphs, e.g. "pdf" or "png". `True` means "pdf".
    """
    p = ffcx.options.get_options(options)
    cffi_extra_compile_args = cffi_extra_compile_args or []

    module_name = "libffcx_expressions_" + ffcx.naming.compute_signature(
        expressions,
        _compute_option_signature(p) + _compilation_signature(cffi_extra_compile_args, cffi_debug),
    )
    expr_names = [
        ffcx.naming.expression_name(expression, module_name) for expression in expressions
    ]

    persistent_cache = cache_dir is not None
    if cache_dir is not None:
        cache_dir = Path(cache_dir)
        obj, mod = get_cached_module(module_name, expr_names, cache_dir, timeout)
        if obj is not None:
            assert mod is not None
            return obj, mod, (None, None)
    else:
        cache_dir = Path(tempfile.mkdtemp())

    try:
        _is_complex = np.issubdtype(p["scalar_type"], np.complexfloating) or (
            isinstance(p["scalar_type"], str) and "complex" in p["scalar_type"]
        )
        _integral_decl = (
            UFC_INTEGRAL_DECL_WIN32_COMPLEX
            if sys.platform.startswith("win32") and _is_complex
            else UFC_INTEGRAL_DECL
        )
        decl = (
            UFC_HEADER_DECL.format(np.dtype(p["scalar_type"]).name)
            + _integral_decl
            + UFC_FORM_DECL
            + UFC_EXPRESSION_DECL
        )

        expression_template = "extern ufcx_expression {name};\n"
        for name in expr_names:
            decl += expression_template.format(name=name)

        impl = _compile_objects(
            decl,
            expressions,
            expr_names,
            module_name,
            p,
            cache_dir,
            cffi_extra_compile_args,
            cffi_verbose,
            cffi_debug,
            cffi_libraries,
            visualise=visualise,
        )
    except Exception as e:
        try:
            # remove c file so that it will not timeout next time
            c_filename = cache_dir.joinpath(module_name + ".c")
            os.replace(c_filename, c_filename.with_suffix(".c.failed"))
        except Exception:
            pass
        raise e

    obj, module = _load_objects(cache_dir, module_name, expr_names, persistent_cache)
    return obj, module, (decl, impl)


def _compile_objects(
    decl: str,
    ufl_objects: list[ufl.Form] | list[_Expression],
    object_names: list[str],
    module_name: str,
    options: Options,
    cache_dir: Path,
    cffi_extra_compile_args: list[str],
    cffi_verbose: bool,
    cffi_debug: bool,
    cffi_libraries: list[str] | None,
    visualise: bool | str | None = False,
) -> str:
    import ffcx.compiler

    libraries = _libraries + cffi_libraries if cffi_libraries is not None else _libraries

    # JIT uses module_name as prefix, which is needed to make names of all struct/function
    # unique across modules
    code, _ = ffcx.compiler.compile_ufl_objects(
        ufl_objects, namespace=module_name, options=options, visualise=visualise
    )
    code_body = code[1]

    # Compile in C17 mode.  On win32 with complex types, the kernel must be
    # compiled as C++ because MSVC does not support _Complex in C mode and
    # std::complex<double> operator overloading requires C++.  CFFI always
    # generates a .c source file and passes /Tc<file> (compile-as-C) which
    # overrides the /TP global flag.  To force C++, we emit the CFFI source
    # to a .cpp file so distutils uses /Tp<file> (compile-as-C++) instead.
    if sys.platform.startswith("win32"):
        is_complex = np.issubdtype(options["scalar_type"], np.complexfloating) or (
            isinstance(options["scalar_type"], str) and "complex" in options["scalar_type"]
        )
        # Complex kernels are compiled as C++ (.cpp); use C++20 mode.
        # Non-complex kernels stay in C17 mode.
        cffi_base_compile_args = ["/std:c++20"] if is_complex else ["-std:c17"]
    else:
        is_complex = False
        cffi_base_compile_args = ["-std=c17"]

    cffi_final_compile_args = cffi_base_compile_args + cffi_extra_compile_args

    ffibuilder = cffi.FFI()

    ffibuilder.set_source(
        module_name,
        code_body,
        include_dirs=[get_include_path()],
        extra_compile_args=cffi_final_compile_args,
        libraries=libraries,
    )

    ffibuilder.cdef(decl)

    c_filename = cache_dir.joinpath(module_name + ".c")
    ready_name = c_filename.with_suffix(".c.cached")

    # Compile (ensuring that compile dir exists)
    cache_dir.mkdir(exist_ok=True, parents=True)

    logger.info(79 * "#")
    logger.info("Calling JIT C compiler")
    logger.info(79 * "#")

    t0 = time.time()
    f = io.StringIO()
    # Temporarily set root logger handlers to string buffer only
    # since CFFI logs into root logger
    old_handlers = root_logger.handlers.copy()
    root_logger.handlers = [logging.StreamHandler(f)]
    if sys.platform.startswith("win32") and is_complex:
        # Emit CFFI source to a .cpp file so MSVC uses /Tp<file> (C++) not /Tc<file> (C)

        import shutil
        import tempfile

        import cffi.ffiplatform as ffiplatform

        # Use a short OS temp dir for the .cpp and .obj so the total path
        # length stays below Windows MAX_PATH (260 chars). The resulting
        # DLL is then moved into cache_dir for caching.
        with tempfile.TemporaryDirectory() as _short_build:
            cpp_filename = Path(_short_build) / (module_name + ".cpp")
            ffibuilder.emit_c_code(str(cpp_filename))
            ext = ffiplatform.get_extension(
                str(cpp_filename),
                module_name,
                include_dirs=[get_include_path()],
                extra_compile_args=cffi_final_compile_args,
                libraries=libraries or [],
            )
            with redirect_stdout(f):
                sofilename = ffiplatform.compile(
                    _short_build, ext, compiler_verbose=True, debug=cffi_debug
                )
            # Move the DLL into cache_dir
            cache_dir.mkdir(exist_ok=True, parents=True)
            dest = cache_dir / Path(sofilename).name
            shutil.move(sofilename, str(dest))
    else:
        with redirect_stdout(f):
            ffibuilder.compile(tmpdir=os.fspath(cache_dir), verbose=True, debug=cffi_debug)
    s = f.getvalue()
    if cffi_verbose or sys.platform.startswith("win32"):
        print(s, flush=True)

    logger.info(f"JIT C compiler finished in {time.time() - t0:.4f}")

    # Create a "status ready" file. If this fails, it is an error,
    # because it should not exist yet.
    # Copy the stdout verbose output of the build into the ready file
    fd = open(ready_name, "x")
    fd.write(s)
    fd.close()

    # Copy back the original handlers (in case someone is logging into
    # root logger and has custom handlers)
    root_logger.handlers = old_handlers

    return code_body


def _load_objects(
    cache_dir: str | os.PathLike[str],
    module_name: str,
    object_names: Sequence[str],
    memoise: bool = False,
) -> _CompiledModule:
    """Import a freshly compiled module and pull out its objects.

    Args:
        cache_dir: Directory holding the compiled module.
        module_name: Name of the module, without an extension suffix.
        object_names: Names of the objects to extract from the module.
        memoise: Record the module for later lookups. Set only for a
            caller-supplied cache directory; the per-call temporary
            directory used when none is configured can never be hit again.

    Returns:
        The extracted objects and the module holding them.
    """
    compiled_module = _load_extension_module(module_name, Path(cache_dir))
    if compiled_module is None:
        raise ModuleNotFoundError("Unable to find JIT module.")

    compiled_objects = []
    for name in object_names:
        obj = getattr(compiled_module.lib, name)
        compiled_objects.append(obj)

    if memoise:
        _loaded_modules[(module_name, str(cache_dir))] = (compiled_objects, compiled_module)

    return compiled_objects, compiled_module
