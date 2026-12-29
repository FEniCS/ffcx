"""Test demos."""

import functools
import os
import subprocess
import sys
from pathlib import Path

import pytest

demo_dir = Path(__file__).parent

ufl_files = [
    f
    for f in demo_dir.iterdir()
    if f.suffix == ".py" and not f.stem.endswith("_numba") and f != Path(__file__)
]

skip_complex = ["BiharmonicHHJ", "BiharmonicRegge", "StabilisedStokes"]


def skip_unsupported(test):
    """Decorate test case to skip unsupported cases."""

    @functools.wraps(test)
    def check_skip(file, scalar_type, **kwargs):
        """Skip scalar_type file combinations not supported."""
        if "complex" in scalar_type and file.stem in skip_complex:
            pytest.skip(reason="Not implemented for complex types")
        elif "Complex" in file.stem and scalar_type in ["float64", "float32"]:
            pytest.skip(reason="Not implemented for real types")

        return test(file, scalar_type, **kwargs)

    return check_skip


@pytest.mark.parametrize("file", ufl_files)
@pytest.mark.parametrize("scalar_type", ["float64", "float32", "complex128", "complex64"])
@skip_unsupported
def test_C(file, scalar_type, tmp_path):
    """Test a demo."""
    if sys.platform.startswith("win32") and "complex" in scalar_type:
        # Skip complex demos on win32
        pytest.skip(reason="_Complex not supported on Windows")

    subprocess.run(["ffcx", "--scalar_type", scalar_type, file], cwd=tmp_path, check=True)

    if sys.platform.startswith("win32"):
        extra_flags = "/std:c17"
        for compiler in ["cl.exe", "clang-cl.exe"]:
            subprocess.run(
                [
                    compiler,
                    "/I",
                    f"{demo_dir.parent / 'ffcx/codegeneration'}",
                    *extra_flags.split(" "),
                    "/c",
                    f"{file.stem}.c",
                ],
                cwd=tmp_path,
                check=True,
            )
    else:
        cc = os.environ.get("CC", "cc")
        extra_flags = "-std=c17 -pedantic-errors -Wall -Werror -fPIC"
        subprocess.run(
            [
                cc,
                f"-I{demo_dir.parent / 'ffcx/codegeneration'}",
                *extra_flags.split(" "),
                "-c",
                f"{file.stem}.c",
            ],
            cwd=tmp_path,
            check=True,
        )


@pytest.mark.parametrize("file", ufl_files)
@pytest.mark.parametrize("scalar_type", ["float64", "float32", "complex128", "complex64"])
@skip_unsupported
def test_cpp(file, scalar_type, tmp_path):
    """Test C++ generation, including the generated header."""
    if sys.platform.startswith("win32") and "complex" in scalar_type:
        pytest.skip(reason="_Complex not supported on Windows")

    include = demo_dir.parent / "ffcx/codegeneration"
    opts = ["--language", "C++", "--scalar_type", scalar_type]
    subprocess.run(["ffcx", *opts, file], cwd=tmp_path, check=True)
    (tmp_path / "main.cpp").write_text(f'#include "{file.stem}.h"\n#include "{file.stem}.cpp"\n')
    if sys.platform.startswith("win32"):
        cmd = ["cl.exe", "/std:c++20", "/EHsc", "/I", str(include), "/c", "main.cpp"]
    else:
        cxx = os.environ.get("CXX", "c++")
        # Unused parameters are fixed by the UFCx interface
        warnings = ["-Wall", "-Wextra", "-Wno-unused-parameter", "-Werror"]
        cmd = [cxx, "-std=c++20", *warnings, f"-I{include}", "-c", "main.cpp"]
    subprocess.run(cmd, cwd=tmp_path, check=True)


@pytest.mark.parametrize("file", ufl_files)
@pytest.mark.parametrize("scalar_type", ["float64", "float32", "complex128", "complex64"])
@skip_unsupported
def test_numba(file, scalar_type, tmp_path):
    """Test numba generation."""
    opts = f"--language numba --scalar_type {scalar_type}"
    subprocess.run(["ffcx", *opts.split(" "), file], cwd=tmp_path, check=True)
    subprocess.run(["python", file], cwd=tmp_path, check=True)
