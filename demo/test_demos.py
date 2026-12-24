"""Test demos."""

import os
import subprocess
import sys
import tempfile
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

    def check_skip(file, scalar_type):
        """Skip scalar_type file combinations not supported."""
        if "complex" in scalar_type and file.stem in skip_complex:
            pytest.skip(reason="Not implemented for complex types")
        elif "Complex" in file.stem and scalar_type in ["float64", "float32"]:
            pytest.skip(reason="Not implemented for real types")

        return test(file, scalar_type)

    return check_skip


@pytest.mark.parametrize("file", ufl_files)
@pytest.mark.parametrize("scalar_type", ["float64", "float32", "complex128", "complex64"])
@skip_unsupported
def test_C(file, scalar_type):
    """Test a demo."""
    if sys.platform.startswith("win32") and "complex" in scalar_type:
        # Skip complex demos on win32
        pytest.skip(reason="_Complex not supported on Windows")

    subprocess.run(["ffcx", "--scalar_type", scalar_type, file], cwd=demo_dir, check=True)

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
                    file.with_suffix(".c"),
                ],
                cwd=demo_dir,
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
                file.with_suffix(".c"),
            ],
            cwd=demo_dir,
            check=True,
        )


@pytest.mark.parametrize("file", ufl_files)
@pytest.mark.parametrize("scalar_type", ["float64", "float32", "complex128", "complex64"])
@skip_unsupported
def test_cpp(file, scalar_type):
    """Test C++ generation, including the generated header."""
    if sys.platform.startswith("win32") and "complex" in scalar_type:
        pytest.skip(reason="_Complex not supported on Windows")

    include = demo_dir.parent / "ffcx/codegeneration"
    # Not in the demo directory, where test_C writes a header of the same name
    with tempfile.TemporaryDirectory() as dir:
        opts = ["--language", "C++", "--scalar_type", scalar_type, "-d", dir]
        subprocess.run(["ffcx", *opts, file], check=True)
        (Path(dir) / "main.cpp").write_text(
            f'#include "{file.stem}.h"\n#include "{file.stem}.cpp"\n'
        )
        if sys.platform.startswith("win32"):
            cmd = ["cl.exe", "/std:c++20", "/EHsc", "/I", str(include), "/c", "main.cpp"]
        else:
            cxx = os.environ.get("CXX", "c++")
            # Unused parameters are fixed by the UFCx interface
            warnings = ["-Wall", "-Wextra", "-Wno-unused-parameter", "-Werror"]
            cmd = [cxx, "-std=c++20", *warnings, f"-I{include}", "-c", "main.cpp"]
        subprocess.run(cmd, cwd=dir, check=True)


@pytest.mark.parametrize("file", ufl_files)
@pytest.mark.parametrize("scalar_type", ["float64", "float32", "complex128", "complex64"])
@skip_unsupported
def test_numba(file, scalar_type):
    """Test numba generation."""
    opts = f"--language numba --scalar_type {scalar_type}"
    subprocess.run(["ffcx", *opts.split(" "), file], cwd=demo_dir, check=True)
    subprocess.run(["python", file], cwd=demo_dir, check=True)
