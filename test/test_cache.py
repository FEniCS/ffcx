# Copyright (C) 2019-2026 Chris Richardson and Jack S. Hale
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later

import importlib._bootstrap_external
import itertools
import os
import sys
import sysconfig
from pathlib import Path
from unittest import mock

import basix
import basix.ufl
import pytest
import ufl

import ffcx.codegeneration.jit
import ffcx.naming


def test_cache_modes(compile_args):
    element = basix.ufl.element("Lagrange", "triangle", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    space = ufl.FunctionSpace(domain, element)
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    a = ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx
    forms = [a]

    # Load form from /tmp
    _compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, cffi_extra_compile_args=compile_args
    )
    tmpname = module.__name__
    tmpfile = module.__file__
    print(tmpname, tmpfile)
    del sys.modules[tmpname]

    # Load form from cache
    _compiled_forms, module, _code = ffcx.codegeneration.jit.compile_forms(
        forms, cache_dir="./compile-cache", cffi_extra_compile_args=compile_args
    )
    newname = module.__name__
    newfile = module.__file__
    print(newname, newfile)

    assert newname == tmpname
    assert newfile != tmpfile


def test_cache_hit_does_not_scan_cache_dir(compile_args, tmp_path):
    """A cache hit must not list the cache directory.

    The finder previously used listed the whole directory on every hit,
    and the cache grows by four files per form ever compiled.

    ``importlib._bootstrap_external`` binds ``listdir`` at import time,
    so intercept it there rather than on ``os``.
    """
    bootstrap = importlib._bootstrap_external
    if not hasattr(bootstrap, "_os") or not hasattr(bootstrap._os, "listdir"):
        pytest.skip("cannot intercept the import system's directory listing")

    element = basix.ufl.element("Lagrange", "triangle", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    space = ufl.FunctionSpace(domain, element)
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    forms = [ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx]

    cache_dir = tmp_path / "cache"
    _, module, _ = ffcx.codegeneration.jit.compile_forms(
        forms, cache_dir=cache_dir, cffi_extra_compile_args=compile_args
    )
    del sys.modules[module.__name__]
    # Drop the memo so the lookup reaches the file system.
    ffcx.codegeneration.jit._loaded_modules.clear()

    listed = []
    real_listdir = bootstrap._os.listdir

    def counting_listdir(path="."):
        listed.append(os.fspath(path))
        return real_listdir(path)

    with mock.patch.object(bootstrap._os, "listdir", counting_listdir):
        _, cached, _ = ffcx.codegeneration.jit.compile_forms(
            forms, cache_dir=cache_dir, cffi_extra_compile_args=compile_args
        )

    assert cached.__name__ == module.__name__
    scanned = [p for p in listed if Path(p).resolve() == cache_dir.resolve()]
    assert not scanned, f"cache hit listed the cache directory {len(scanned)} time(s)"


def test_loaded_module_reused_in_process(compile_args, tmp_path):
    """A module already imported in this process is not imported again.

    The round trip costs a ``module_from_spec``/``exec_module`` pair plus
    several stats, paid on every hit for an already-mapped module.
    """
    element = basix.ufl.element("Lagrange", "triangle", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    space = ufl.FunctionSpace(domain, element)
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    forms = [ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx]

    cache_dir = tmp_path / "cache"
    ffcx.codegeneration.jit._loaded_modules.clear()
    objects, module, _ = ffcx.codegeneration.jit.compile_forms(
        forms, cache_dir=cache_dir, cffi_extra_compile_args=compile_args
    )

    with mock.patch.object(ffcx.codegeneration.jit, "_load_extension_module") as load:
        again_objects, again, _ = ffcx.codegeneration.jit.compile_forms(
            forms, cache_dir=cache_dir, cffi_extra_compile_args=compile_args
        )
    load.assert_not_called()
    assert again is module
    assert again_objects == objects


def test_loaded_module_not_reused_across_cache_dirs(compile_args, tmp_path):
    """The memo is per cache directory, so a second cache still compiles."""
    element = basix.ufl.element("Lagrange", "triangle", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    space = ufl.FunctionSpace(domain, element)
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    forms = [ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx]

    ffcx.codegeneration.jit._loaded_modules.clear()
    _, first, _ = ffcx.codegeneration.jit.compile_forms(
        forms, cache_dir=tmp_path / "a", cffi_extra_compile_args=compile_args
    )
    _, second, _ = ffcx.codegeneration.jit.compile_forms(
        forms, cache_dir=tmp_path / "b", cffi_extra_compile_args=compile_args
    )
    assert first.__name__ == second.__name__
    assert Path(first.__file__).parent != Path(second.__file__).parent


def test_repeated_compiles_hit_cache(compile_args, tmp_path):
    """One form must compile once, even as the build variables change.

    On macOS setuptools rewrites the sysconfig build variables in place on
    every compile, so a signature built from them changes as compilation
    proceeds and no cache entry is ever found again.
    """
    osx_support = pytest.importorskip("_osx_support")
    real = sysconfig.get_config_var
    reads = itertools.count()

    def drifting(name):
        if name in osx_support._UNIVERSAL_CONFIG_VARS:
            return f"{real(name)} -arch arm64{' ' * next(reads)}"
        return real(name)

    element = basix.ufl.element("Lagrange", "triangle", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    space = ufl.FunctionSpace(domain, element)
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    forms = [ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx]

    ffcx.codegeneration.jit._loaded_modules.clear()
    compiled = []
    real_compile = ffcx.codegeneration.jit._compile_objects

    def counting_compile(*args, **kwargs):
        compiled.append(args[3])
        return real_compile(*args, **kwargs)

    with (
        mock.patch.object(sysconfig, "get_config_var", drifting),
        mock.patch.object(ffcx.codegeneration.jit, "_compile_objects", counting_compile),
    ):
        for _ in range(5):
            _, module, _ = ffcx.codegeneration.jit.compile_forms(
                forms, cache_dir=tmp_path / "cache", cffi_extra_compile_args=compile_args
            )

    assert compiled == [module.__name__]


@pytest.mark.parametrize("name", ["ARCHFLAGS", "CC", "CFLAGS", "CPPFLAGS", "LDFLAGS", "LDSHARED"])
def test_signature_depends_on_build_variables(name, monkeypatch):
    """Changing the compiler or its flags must not reuse a cached module."""
    signature = ffcx.codegeneration.jit._compilation_signature
    monkeypatch.delenv(name, raising=False)
    unset = signature([], False)
    monkeypatch.setenv(name, "first")
    first = signature([], False)
    monkeypatch.setenv(name, "second")
    second = signature([], False)
    assert len({unset, first, second}) == 3


@pytest.mark.parametrize(
    "flag, host",
    [
        ("-march=native", True),
        ("-mcpu=native", True),
        ("-xHost", True),
        ("-O2", False),
        ("-march=haswell", False),
    ],
)
@pytest.mark.parametrize("source", ["argument", "environment", "python"])
def test_signature_depends_on_host_cpu(flag, host, source, monkeypatch):
    """Code for the host CPU must not be reused on a different CPU.

    Code for any other target can be shared between CPUs.
    """
    jit = ffcx.codegeneration.jit
    for name in jit._BUILD_VARIABLES:
        monkeypatch.delenv(name, raising=False)
    if source == "environment":
        monkeypatch.setenv("CFLAGS", f"-g {flag}")
    real = sysconfig.get_config_var
    python_flags = flag if source == "python" else ""
    monkeypatch.setattr(
        sysconfig, "get_config_var", lambda name: python_flags if name == "CFLAGS" else real(name)
    )
    args = [flag] if source == "argument" else []

    signatures = set()
    for cpu in ("first", "second"):
        monkeypatch.setattr(jit, "_host_cpu", lambda cpu=cpu: cpu)
        signatures.add(jit._compilation_signature(args, False))
    assert len(signatures) == (2 if host else 1)


def test_host_cpu():
    """The CPU can be identified on the platform that runs the tests."""
    assert ffcx.codegeneration.jit._host_cpu()


def test_host_cpu_linux(monkeypatch):
    """The CPU type and features identify a CPU, but not its current state."""
    host_cpu = ffcx.codegeneration.jit._host_cpu.__wrapped__
    monkeypatch.setattr(sys, "platform", "linux")

    def identify(mhz, flags):
        core = f"processor\t: 0\nmodel\t\t: 85\ncpu MHz\t\t: {mhz}\nflags\t\t: {flags}\n\n"
        with mock.patch("builtins.open", mock.mock_open(read_data=2 * core)):
            return host_cpu()

    assert identify(1200, "fma avx2") == "model:85;flags:fma avx2"
    assert identify(3000, "fma avx2") == identify(1200, "fma avx2")
    assert identify(1200, "fma avx2 avx512f") != identify(1200, "fma avx2")


@pytest.mark.parametrize("module", [basix, ufl])
def test_signature_depends_on_dependency_version(module):
    element = basix.ufl.element("Lagrange", "triangle", 1)
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)))
    space = ufl.FunctionSpace(domain, element)
    u, v = ufl.TrialFunction(space), ufl.TestFunction(space)
    a = ufl.inner(ufl.grad(u), ufl.grad(v)) * ufl.dx

    signature = ffcx.naming.compute_signature([a], "")
    with mock.patch.object(module, "__version__", module.__version__ + "+changed"):
        assert ffcx.naming.compute_signature([a], "") != signature
    assert ffcx.naming.compute_signature([a], "") == signature
