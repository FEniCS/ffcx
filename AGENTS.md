# AGENTS.md

Conventions for working in the FFCx repository.

## Checks

Run what CI runs before calling a change done:

```sh
ruff check . && ruff format --check .
pyrefly check
python -m pytest -n auto test/
python -m pytest -n auto -W error demo/test_demos.py
```

- The type checker is `pyrefly`, not `mypy`.
- Tests may import only packages listed in the `test` extra in
  `pyproject.toml`. This includes indirect needs: UFL needs SciPy to
  evaluate Bessel functions.

## Code generation

- The generators build LNodes, which the C, C++ and Numba formatters print.
  LNodes must not assume C semantics: `pointer + n` is an offset in C, but
  adds `n` to every entry of a Numba array.
- A new or changed LNode needs support in every formatter.
- Test a kernel by running it and comparing values, with another backend or
  a known result. Checking the generated text does not show that it is right.
- For a change that should not affect generated code, compare the output for
  the demos before and after, in all four scalar types. Set
  `PYTHONHASHSEED=0`, as the output order can depend on it.
- Support performance claims with timings from both GCC and Clang.

## Interface with DOLFINx

- `ufcx.h` is the interface to DOLFINx. A change to it usually needs a
  matching DOLFINx change.
- The JIT passes the text between the `HEADER_DECL` markers in `ufcx.h` to
  CFFI. Keep preprocessor directives out of it.
- MSVC has no C99 `_Complex`. Complex kernels on Windows must be C++.

## Style

- Python: `ruff` formatting, line length 100, Google-style docstrings.
- Keep comments short, and explain why rather than what.
- LLMs must not add themselves, their model names or their providers as
  copyright owners.
