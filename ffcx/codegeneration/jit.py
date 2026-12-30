# Copyright (C) 2004-2026 Garth N. Wells and Jack S. Hale
#
# This file is part of FFCx.(https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Just-in-time compilation."""

from __future__ import annotations

import functools
import importlib.machinery
import importlib.util
import io
import itertools
import logging
import os
import platform
import re
import subprocess
import sys
import sysconfig
import tempfile
import time
from collections.abc import Sequence
from contextlib import redirect_stdout
from importlib import import_module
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
from ffcx.options import Options, _OptionValue, get_language

logger = logging.getLogger("ffcx")
root_logger = logging.getLogger()

# Get declarations directly from ufcx.h
file_dir = os.path.dirname(os.path.abspath(__file__))
with open(file_dir + "/ufcx.h") as f:
    ufcx_h = "".join(f.readlines())

# Emulate C preprocessor on UFCX_NO_COMPLEX
if sys.platform.startswith("win32"):
    # Remove macro statements and content
    ufcx_h = re.sub(
        r"\#ifndef UFCX_NO_COMPLEX.*?\#endif // UFCX_NO_COMPLEX",
        "",
        ufcx_h,
        flags=re.DOTALL,
    )
else:
    # Remove only macros keeping content
    ufcx_h = ufcx_h.replace("#ifndef UFCX_NO_COMPLEX", "")
    ufcx_h = ufcx_h.replace("#endif // UFCX_NO_COMPLEX", "")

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


def _cache_markers(cache_dir: str | os.PathLike[str], module_name: str) -> tuple[Path, Path]:
    """Get the files that lock a cache entry while it compiles, and mark it compiled."""
    cache_dir = Path(cache_dir)
    return cache_dir / f"{module_name}.lock", cache_dir / f"{module_name}.ready"


def get_cached_module(
    module_name: str, object_names: Sequence[str], cache_dir: str | os.PathLike[str], timeout: int
) -> _CompiledModule | tuple[None, None]:
    """Wait for a cache entry to compile, or lock it if it does not exist."""
    cache_dir = Path(cache_dir)

    # Re-use an imported module rather than repeating the
    # module_from_spec/exec_module round trip on every hit.
    key = (module_name, str(cache_dir))
    if (cached := _loaded_modules.get(key)) is not None:
        return cached

    lock_name, ready_name = _cache_markers(cache_dir, module_name)

    # Ensure cache dir exists
    cache_dir.mkdir(exist_ok=True, parents=True)

    try:
        # Lock with exclusive access
        with open(lock_name, "x"):
            pass
        return None, None
    except FileExistsError:
        logger.info("Cache entry is locked: " + str(lock_name))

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
            f"Try cleaning cache (e.g. remove {lock_name}) or increase timeout option."
        )


# Standard of the languages that can be compiled, by source suffix
_standards = {".c": "c17", ".cpp": "c++20"}


def _source_suffix(options: Options) -> str:
    """Return the suffix of the generated source, which selects the compiler."""
    suffix = import_module(get_language(options)).file.suffixes[-1]
    if suffix not in _standards:
        raise ValueError(f"JIT cannot compile code for language '{options['language']}'.")
    return suffix


# Environment variables that setuptools reads to build an extension, by source
# suffix (ARCHFLAGS on macOS only). Depending on its version, it reads some of
# those for C also for C++.
_C_VARIABLES = ("ARCHFLAGS", "CC", "CFLAGS", "CPPFLAGS", "LDFLAGS", "LDSHARED")
_BUILD_VARIABLES = {
    ".c": _C_VARIABLES,
    ".cpp": (*_C_VARIABLES, "CXX", "CXXFLAGS", "LDCXXSHARED"),
}


# Flags that select the CPU of the machine that compiles, e.g.
# -march=native, -mcpu=native and -xHost (Intel)
_HOST_CPU_FLAG = re.compile(r"=native\b|[-/]Q?xHost\b")

# Entries of /proc/cpuinfo that identify the type of a CPU and its
# instruction sets. The names depend on the architecture.
_CPUINFO_KEYS = {
    "vendor_id",
    "cpu family",
    "model",
    "flags",
    "CPU implementer",
    "CPU part",
    "Features",
    "features",
    "cpu",
    "isa",
    "uarch",
}


@functools.cache
def _host_cpu() -> str:
    """Identify the type of the host CPU and its instruction sets."""
    cpu = ""
    if sys.platform == "linux":
        with open("/proc/cpuinfo") as f:
            # The first block describes the first core
            core = itertools.takewhile(str.strip, f)
            cpu = "".join(x for x in core if x.partition(":")[0].strip() in _CPUINFO_KEYS)
    elif sys.platform == "darwin":
        # The model name implies the instruction sets
        command = ["/usr/sbin/sysctl", "-n", "machdep.cpu.brand_string"]
        cpu = subprocess.run(command, capture_output=True, text=True).stdout.strip()
    return cpu or platform.processor()


def _compilation_signature(
    cffi_extra_compile_args: list[str], cffi_debug: bool, options: Options
) -> str:
    """Compute the compilation-inputs part of the signature.

    Used to avoid cache conflicts across Python versions, architectures, installs.

    - ``EXT_SUFFIX`` gives the implementation, Python version and ABI
      flags, e.g. ``.cpython-312-darwin.so``.
    - ``get_platform`` gives the architecture and, on macOS, the
      deployment target.
    - The build variables select the compiler and its flags. They are read
      from the environment, not from ``sysconfig``, where setuptools
      rewrites them on macOS.
    - The host CPU is included only if a flag selects it, e.g.
      ``-march=native``. The flag is the same on every machine, but the
      compiled code may not run on a different CPU. Without such a flag,
      machines with different CPUs can share modules.
    """
    variables = [os.environ.get(name) for name in _BUILD_VARIABLES[_source_suffix(options)]]
    # setuptools also uses the flags that Python was built with
    flags = str([cffi_extra_compile_args, variables, sysconfig.get_config_var("CFLAGS")])
    host_cpu = _host_cpu() if _HOST_CPU_FLAG.search(flags) else ""
    return (
        str(cffi_extra_compile_args)
        + str(cffi_debug)
        + sysconfig.get_platform()
        + str(sysconfig.get_config_var("EXT_SUFFIX"))
        + str(variables)
        + host_cpu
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
        _compute_option_signature(p)
        + _compilation_signature(cffi_extra_compile_args, cffi_debug, p),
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
        decl = (
            UFC_HEADER_DECL.format(np.dtype(p["scalar_type"]).name)
            + UFC_INTEGRAL_DECL
            + UFC_FORM_DECL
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
            # Unlock, so that the next compilation does not time out
            lock_name, _ = _cache_markers(cache_dir, module_name)
            os.replace(lock_name, lock_name.with_suffix(".failed"))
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
        _compute_option_signature(p)
        + _compilation_signature(cffi_extra_compile_args, cffi_debug, p),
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
        decl = (
            UFC_HEADER_DECL.format(np.dtype(p["scalar_type"]).name)
            + UFC_INTEGRAL_DECL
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
            # Unlock, so that the next compilation does not time out
            lock_name, _ = _cache_markers(cache_dir, module_name)
            os.replace(lock_name, lock_name.with_suffix(".failed"))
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
    code, suffixes = ffcx.compiler.compile_ufl_objects(
        ufl_objects, namespace=module_name, options=options, visualise=visualise
    )
    source_suffix = suffixes[-1]
    std = _standards[source_suffix]
    code_body = code[1]

    # Raise error immediately prior to compilation if no support for C99
    # _Complex. Doing this here allows FFCx to be used for complex codegen on
    # Windows.
    if sys.platform.startswith("win32"):
        if np.issubdtype(options["scalar_type"], np.complexfloating):
            raise NotImplementedError("win32 platform does not support C99 _Complex numbers")
        elif isinstance(options["scalar_type"], str) and "complex" in options["scalar_type"]:
            raise NotImplementedError("win32 platform does not support C99 _Complex numbers")

    if sys.platform.startswith("win32"):
        cffi_base_compile_args = [f"-std:{std}"]
    else:
        cffi_base_compile_args = [f"-std={std}"]

    cffi_final_compile_args = cffi_base_compile_args + cffi_extra_compile_args

    ffibuilder = cffi.FFI()

    ffibuilder.set_source(
        module_name,
        code_body,
        include_dirs=[get_include_path()],
        extra_compile_args=cffi_final_compile_args,
        libraries=libraries,
        source_extension=source_suffix,
    )

    ffibuilder.cdef(decl)

    _, ready_name = _cache_markers(cache_dir, module_name)

    # Compile (ensuring that compile dir exists)
    cache_dir.mkdir(exist_ok=True, parents=True)

    logger.info(79 * "#")
    logger.info(f"Calling JIT {options['language']} compiler")
    logger.info(79 * "#")

    t0 = time.perf_counter()
    f = io.StringIO()
    # Temporarily set root logger handlers to string buffer only
    # since CFFI logs into root logger
    old_handlers = root_logger.handlers.copy()
    root_logger.handlers = [logging.StreamHandler(f)]
    with redirect_stdout(f):
        ffibuilder.compile(tmpdir=os.fspath(cache_dir), verbose=True, debug=cffi_debug)
    s = f.getvalue()
    if cffi_verbose:
        print(s)

    logger.info(f"JIT compiler finished in {time.perf_counter() - t0:.4f}")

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
