# Copyright (C) 2018-2025 Chris N. Richardson and Paul T. Kühner
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later

import importlib
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

import ffcx.codegeneration


def test_cmdline_simple():
    dir = Path(__file__).parent
    subprocess.run(["ffcx", "-o", dir, dir / "poisson.py"], check=True)


@pytest.mark.skipif(
    importlib.util.find_spec("pygraphviz") is None, reason="pygraphviz not installed."
)
@pytest.mark.parametrize("args,suffix", [([], "pdf"), (["--visualise-format", "png"], "png")])
def test_visualise(tmp_path, args, suffix):
    """Each integrand's graphs are named after the integral they belong to.

    The graphs are written relative to the working directory, so the
    command is run inside `tmp_path`.
    """
    dir = Path(__file__).parent
    subprocess.run(
        ["ffcx", "-d", str(tmp_path), "--visualise", *args, str(dir / "poisson.py")],
        check=True,
        cwd=tmp_path,
    )
    s_graphs = sorted(tmp_path.glob(f"*_S.{suffix}"))
    f_graphs = sorted(tmp_path.glob(f"*_F.{suffix}"))
    assert len(s_graphs) == len(f_graphs) > 0

    # poisson.py holds a bilinear and a linear form, which must not
    # overwrite each other's graphs
    assert len(s_graphs) > 1
    assert all(p.stat().st_size > 0 for p in s_graphs + f_graphs)

    # The old, fixed names are no longer used
    assert not (tmp_path / f"S.{suffix}").exists()


def test_visualise_format_normalisation():
    """`True` is still accepted, and means the default format."""
    from ffcx.compiler import _visualise_format

    assert _visualise_format(True) == "pdf"
    assert _visualise_format(False) is None
    assert _visualise_format(None) is None
    assert _visualise_format("png") == "png"


def _find_compiler(cpp: bool) -> str | None:
    """Find a C or C++ compiler, preferring MSVC on Windows."""
    names = ["cl"] if sys.platform == "win32" else []
    names += ["c++", "g++", "clang++"] if cpp else ["cc", "gcc", "clang"]
    return next((n for n in names if shutil.which(n)), None)


def _compile(compiler: str, source: Path, include_dirs: list[Path], defines: list[str], std: str):
    if Path(compiler).stem == "cl":
        cmd = [compiler, "/nologo", "/c", f"/std:{std}", f"/Fo{source.with_suffix('.obj')}"]
        cmd += [f"/I{d}" for d in include_dirs] + [f"/D{d}" for d in defines]
    else:
        cmd = [compiler, "-c", f"-std={std}", "-o", str(source.with_suffix(".o"))]
        cmd += [f"-I{d}" for d in include_dirs] + [f"-D{d}" for d in defines]
    result = subprocess.run([*cmd, str(source)], capture_output=True, text=True)
    if result.returncode != 0:
        pytest.fail(f"{' '.join(cmd)} failed:\n{result.stdout}{result.stderr}")


@pytest.fixture(scope="module")
def poisson_dir(tmp_path_factory) -> Path:
    """Directory holding the code generated for poisson.py and MathFunctions.py."""
    out = tmp_path_factory.mktemp("poisson")
    dir = Path(__file__).parent
    forms = [dir / "poisson.py", dir.parent / "demo" / "MathFunctions.py"]
    subprocess.run(["ffcx", "-d", str(out), *map(str, forms)], check=True)
    return out


def test_generated_code_without_complex(poisson_dir):
    """Generated code must compile where C99 complex is unavailable.

    `ufcx.h` declares the complex kernel members only when the compiler
    supports them, so the generated initialisers have to be guarded the
    same way. MSVC is the case that matters.
    """
    cc = _find_compiler(cpp=False)
    if cc is None:
        pytest.skip("no C compiler found.")

    include = Path(ffcx.codegeneration.__file__).parent
    msvc = Path(cc).stem == "cl"
    for defines in [[]] if msvc else [[], ["__STDC_NO_COMPLEX__"]]:
        _compile(cc, poisson_dir / "poisson.c", [include, poisson_dir], defines, "c17")


def test_generated_code_included_in_cpp(poisson_dir):
    """Generated code must compile when included in C++.

    DOLFINx's custom kernel demo includes generated C in a C++ file. MSVC
    has no `_Complex`, and `__STDC_NO_COMPLEX__` takes the same path on
    other compilers.
    """
    cxx = _find_compiler(cpp=True)
    if cxx is None:
        pytest.skip("no C++ compiler found.")

    wrapper = poisson_dir / "wrapper.cpp"
    wrapper.write_text('#include "poisson.h"\n#include "poisson.c"\n')

    include = Path(ffcx.codegeneration.__file__).parent
    msvc = Path(cxx).stem == "cl"
    for defines in [[]] if msvc else [[], ["__STDC_NO_COMPLEX__"]]:
        _compile(cxx, wrapper, [include, poisson_dir], defines, "c++20")


def test_generated_source_compiled_as_cpp(poisson_dir, tmp_path):
    """Generated source must compile and link as C++ on its own.

    Compiling the kernels with the C++ compiler lets link-time optimisation
    inline them into C++ code; GCC does not inline across C and C++.
    """
    cxx = _find_compiler(cpp=True)
    if cxx is None or Path(cxx).stem == "cl":
        pytest.skip("no GCC-compatible C++ compiler found.")

    # Call a kernel through the C header, so that a linkage mismatch fails
    # at link time
    main = tmp_path / "main.cpp"
    main.write_text(
        '#include "poisson.h"\n'
        "int main() {\n"
        "  double A[9] = {}, kappa[4] = {1, 0, 0, 1};\n"
        "  double coords[9] = {0, 0, 0, 1, 0, 0, 0, 1, 0};\n"
        "  tabulate_tensor_poisson_a_cell_0_triangle(\n"
        "      A, nullptr, kappa, coords, nullptr, nullptr, nullptr);\n"
        "  return A[0] > 0 ? 0 : 1;\n"
        "}\n"
    )
    include = Path(ffcx.codegeneration.__file__).parent
    exe = tmp_path / "main"
    cmd = [cxx, "-std=c++20", f"-I{include}", f"-I{poisson_dir}", "-x", "c++"]
    cmd += [str(poisson_dir / "poisson.c"), str(main), "-o", str(exe)]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        pytest.fail(f"{' '.join(cmd)} failed:\n{result.stdout}{result.stderr}")
    assert subprocess.run([str(exe)]).returncode == 0

    # The Bessel functions jn/yn must be declared without C's XSI request
    cmd = [cxx, "-std=c++20", f"-I{include}", f"-I{poisson_dir}", "-x", "c++", "-c"]
    cmd += [str(poisson_dir / "MathFunctions.c"), "-o", str(tmp_path / "math.o")]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        pytest.fail(f"{' '.join(cmd)} failed:\n{result.stdout}{result.stderr}")


def test_restrict_in_cpp(poisson_dir):
    """Kernel arguments are still restrict-qualified when compiled as C++.

    Some system headers, e.g. on macOS, define `__restrict` to nothing in
    C++, which is not an error but makes the kernels slower.
    """
    cxx = _find_compiler(cpp=True)
    if cxx is None or Path(cxx).stem == "cl":
        pytest.skip("no GCC-compatible C++ compiler found.")

    include = Path(ffcx.codegeneration.__file__).parent
    cmd = [cxx, "-std=c++20", f"-I{include}", "-x", "c++", "-E", str(poisson_dir / "poisson.c")]
    source = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    # The kernel types in ufcx.h, and a generated kernel
    assert "double* __restrict__ A, const double* __restrict__ w" in source
    assert "_triangle(double* __restrict__ A," in source


@pytest.mark.parametrize("value", ["auto", "always", "never"])
def test_sum_factorization_flag(value):
    """The sum factorisation option takes one of its modes on the command line."""
    from ffcx.main import parser

    assert parser.parse_args(["--sum_factorization", value, "forms.py"]).sum_factorization == value
    # Left out, the option takes its default from the option system
    assert parser.parse_args(["forms.py"]).sum_factorization is None
    with pytest.raises(SystemExit):
        parser.parse_args(["--sum_factorization", "on", "forms.py"])
