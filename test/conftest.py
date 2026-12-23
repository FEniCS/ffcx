# Copyright (C) 2020 Michal Habera
#
# This file is part of FFCx.(https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Test configuration."""

import os
import sys

import pytest

from ffcx.codegeneration.jit import ComplexKernelsUnsupportedError


@pytest.fixture(autouse=True, scope="session")
def add_cwd_to_syspath():
    """Ensure the current working directory is in sys.path.

    CFFI compiles files into CWD by default. Without this,
    importlib.import_module cannot find those files when ``pytest`` is
    invoked from a directory that is not already on sys.path (e.g. the
    project root rather than the test/ subdirectory).
    """
    cwd = os.getcwd()
    if cwd not in sys.path:
        sys.path.append(cwd)


@pytest.fixture(scope="module")
def compile_args():
    """Compiler arguments."""
    if sys.platform.startswith("win32"):
        return ["-Od"]
    else:
        return ["-O1", "-Wall", "-Werror"]


def _skip_without_complex_kernels():
    """Run a test phase, skipping the test if it needs a complex kernel on Windows."""
    try:
        return (yield)
    except ComplexKernelsUnsupportedError as error:
        pytest.skip(str(error))


@pytest.hookimpl(wrapper=True)
def pytest_runtest_setup(item):
    """Skip a test whose fixtures compile a complex kernel on Windows."""
    return (yield from _skip_without_complex_kernels())


@pytest.hookimpl(wrapper=True)
def pytest_runtest_call(item):
    """Skip a test that compiles a complex kernel on Windows.

    Complex scalar types need no marker: a test is skipped exactly when FFCx
    refuses to compile one of its kernels, so a test that only generates code
    for a complex type still runs.
    """
    return (yield from _skip_without_complex_kernels())
