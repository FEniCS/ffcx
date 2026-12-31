# Copyright (C) 2005-2020 Anders Logg, Michal Habera, Jack S. Hale
#
# This file is part of FFCx. (https://www.fenicsproject.org)
#
# SPDX-License-Identifier:    LGPL-3.0-or-later
"""Options."""

from __future__ import annotations

import functools
import json
import logging
import os
import os.path
import pprint
import typing
import warnings
from collections.abc import Collection
from pathlib import Path

import numpy.typing as npt

logger = logging.getLogger("ffcx")

_OptionValue = int | float | npt.DTypeLike


class Options(typing.TypedDict):
    """Merged option values, as returned by `get_options`.

    One key for each entry of `FFCX_DEFAULT_OPTIONS`.
    """

    language: str
    scalar_type: npt.DTypeLike
    sum_factorization: str
    sum_factorization_stack_limit: int
    sum_factorization_min_speedup: float
    table_rtol: float
    table_atol: float
    verbosity: int
    part: str
    do_cancel_jacobian_products: bool


FFCX_DEFAULT_OPTIONS = {
    "language": (
        str,
        "C",
        "Language to output kernel in: 'C', 'C++', 'numba' or the name of a backend module",
        None,
    ),
    "scalar_type": (
        str,
        "float64",
        "Scalar type to use in generated code.",
        ("float32", "float64", "complex64", "complex128"),
    ),
    "sum_factorization": (
        str,
        "auto",
        "When to use sum factorization for cell integrals of tensor product elements: tabulate "
        "on a tensor product quadrature rule and contract one direction at a time, at a cost of "
        "O(P^(2d+1)) for a bilinear form of degree P in dimension d. 'always' uses it wherever "
        "available, 'never' never, and 'auto' where available and, for a bilinear form, "
        "estimated to pay (see sum_factorization_min_speedup). The former values True and "
        "False are deprecated, and mean 'always' and 'never'.",
        ("auto", "always", "never"),
    ),
    "sum_factorization_stack_limit": (
        int,
        262144,
        "Bytes of stack the arrays of a sum-factorised kernel may take. The integrand factors are "
        "cached and contracted in batches to stay within it, and ordinary quadrature is used if "
        "a single factor doesn't fit. 0 for no limit.",
        None,
    ),
    "sum_factorization_min_speedup": (
        float,
        1.33,
        "With sum_factorization 'auto', use sum factorization for a bilinear form only if it is "
        "estimated to cut the multiply-adds contracting the integrand with the argument tables "
        "by at least this factor. Its loops cost more per operation, so with few dofs ordinary "
        "quadrature is faster. Degree 1 contractions on two-point rules expanded into scalar code "
        "always pay.",
        None,
    ),
    "table_rtol": (
        float,
        1e-6,
        "Relative tolerance for finite element table values. Values within it of -1, 0 or 1 "
        "are clamped to them, and tables, or a table's values across points, entities or facet "
        "permutations, that agree within it are treated as equal. Loosening it shares and "
        "reduces tables more, at the cost of accuracy.",
        None,
    ),
    "table_atol": (
        float,
        1e-9,
        "Absolute tolerance for finite element table values. Values within it of -1, 0 or 1 "
        "are clamped to them, and tables, or a table's values across points, entities or facet "
        "permutations, that agree within it are treated as equal. Loosening it shares and "
        "reduces tables more, at the cost of accuracy.",
        None,
    ),
    "verbosity": (
        int,
        30,
        "Logger verbosity, follows standard library levels, i.e. INFO=20, DEBUG=10, etc.",
        None,
    ),
    "part": (str, "full", "Part of bilinear tensor to assemble", ("full", "diagonal")),
    "do_cancel_jacobian_products": (
        bool,
        True,
        "Cancel contractions of the Jacobian with its inverse in form integrands.",
        None,
    ),
}


def _check_option_keys(options: Collection[str], source: str) -> None:
    """Check that all keys are recognised FFCx options.

    Args:
        options: Option values to check.
        source: Description of where the options came from, used in the
            error message.

    Raises:
        ValueError: If any key is not in `FFCX_DEFAULT_OPTIONS`.
    """
    unknown = sorted(set(options) - set(FFCX_DEFAULT_OPTIONS))
    if unknown:
        known = ", ".join(sorted(FFCX_DEFAULT_OPTIONS))
        raise ValueError(
            f"Unknown FFCx option(s) in {source}: {', '.join(unknown)}. "
            f"Available options are: {known}."
        )


@functools.cache
def _load_options() -> tuple[dict[str, _OptionValue], dict[str, _OptionValue]]:
    """Load options from JSON files."""
    user_config_file = os.getenv("XDG_CONFIG_HOME", default=Path.home().joinpath(".config")) / Path(
        "ffcx", "ffcx_options.json"
    )
    user_options: dict[str, _OptionValue]
    try:
        with open(user_config_file) as f:
            user_options = json.load(f)
    except FileNotFoundError:
        user_options = {}

    pwd_config_file = Path.cwd().joinpath("ffcx_options.json")
    pwd_options: dict[str, _OptionValue]
    try:
        with open(pwd_config_file) as f:
            pwd_options = json.load(f)
    except FileNotFoundError:
        pwd_options = {}

    return (user_options, pwd_options)


def get_options(
    priority_options: Options | dict[str, _OptionValue] | None = None,
) -> Options:
    """Return (a copy of) the merged option values for FFCX.

    Args:
        priority_options: take priority over all other option values (see notes)

    Returns:
        merged option values

    Note:
        This function sets the log level from the merged option values prior to
        returning.

        The `ffcx_options.json` files are cached on the first call. Subsequent
        calls to this function use this cache.

        Priority ordering of options from highest to lowest is:

        -  **priority_options** (API and command line options)
        -  **$PWD/ffcx_options.json** (local options)
        -  **$XDG_CONFIG_HOME/ffcx/ffcx_options.json** (user options)
        -  **FFCX_DEFAULT_OPTIONS** in `ffcx.options`

        `XDG_CONFIG_HOME` is `~/.config/` if the environment variable is not set.

        A key that is not in `FFCX_DEFAULT_OPTIONS` raises `ValueError`,
        from whichever of these sources it came.

        Example `ffcx_options.json` file:

          { "table_atol": 1e-10 }

    """
    options: dict[str, object] = {}

    for opt, (_, value, _, _) in FFCX_DEFAULT_OPTIONS.items():
        options[opt] = value

    # NOTE: _load_options uses functools.lru_cache
    user_options, pwd_options = _load_options()

    # Reject unrecognised keys. An unknown key would otherwise be merged
    # in silently: it has no effect on the generated code, but it does
    # change the JIT cache signature, so the form is recompiled and the
    # option appears to have been applied.
    _check_option_keys(user_options, "$XDG_CONFIG_HOME/ffcx/ffcx_options.json")
    _check_option_keys(pwd_options, "$PWD/ffcx_options.json")
    if priority_options is not None:
        _check_option_keys(priority_options, "the options passed to FFCx")

    options.update(user_options)
    options.update(pwd_options)
    if priority_options is not None:
        options.update(priority_options)

    # sum_factorization was a bool, True for 'always' and False for 'never'
    sum_factorization = options["sum_factorization"]
    if isinstance(sum_factorization, bool):
        replacement = "always" if sum_factorization else "never"
        warnings.warn(
            f"sum_factorization={sum_factorization} is deprecated: use '{replacement}'.",
            FutureWarning,
            stacklevel=2,
        )
        options["sum_factorization"] = replacement

    # Values from JSON files and callers are unchecked: convert numeric
    # options to their declared type, as Options states
    for name, (kind, *_) in FFCX_DEFAULT_OPTIONS.items():
        if kind is int or kind is float:
            value = options[name]
            if not isinstance(value, int | float | str):
                raise TypeError(f"FFCx option {name} must be a number, not {value!r}.")
            options[name] = kind(value)

    # Every key is now a known option, set from the defaults if not elsewhere
    merged = typing.cast(Options, options)
    logger.setLevel(merged["verbosity"])
    # pformat dominates this function and runs on every JIT cache hit.
    if logger.isEnabledFor(logging.INFO):
        logger.info("Final option values")
        logger.info(pprint.pformat(merged))

    return merged


def get_language(options: Options) -> str:
    """Retrieve the language option from the options database.

    Applies for internal languages the alias conversion.
    """
    lang = options.get("language", FFCX_DEFAULT_OPTIONS["language"][1])
    return {
        "C": "ffcx.codegeneration.C",
        "C++": "ffcx.codegeneration.cpp",
        "numba": "ffcx.codegeneration.numba",
    }.get(lang, lang)
