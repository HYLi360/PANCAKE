#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Nei-Gojobori (1986) synonymous/nonsynonymous distances.

This is the classic counting method, not a likelihood model: sites and
differences are counted codon by codon (averaged over shortest paths,
stop intermediates discarded), corrected with the Jukes-Cantor formula
``d = -3/4 ln(1 - 4/3 p)``. Saturation (``p >= 0.75``) yields NaN
rather than an infinite distance. The result is a *pairwise* estimate
intended for Ks peak/epoch ordering; it carries no confidence interval.

The hot counting and alignment loops are implemented in the compiled
Cython extension ``pancake.ks._ng86`` with ``nogil`` batch execution so
:func:`ng86_cds_batch` scales across worker threads. When the extension
is unavailable, this module falls back loudly (via ``warnings.warn`` and
``logger.warning``) to the pure-Python reference implementation.
"""

from __future__ import annotations

import logging
import math
import warnings
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from typing import Iterable, Sequence

from pancake.ks.codons import (
    CODON_TO_INDEX,
    NONSYNONYMOUS_DIFFERENCES,
    NONSYNONYMOUS_SITES,
    SYNONYMOUS_DIFFERENCES,
    SYNONYMOUS_SITES,
)
from pancake.runtime import resolve_threads

logger = logging.getLogger(__name__)

_PARALLEL_MIN_PAIRS = 16


@dataclass(frozen=True)
class Ng86Result:
    """One pairwise NG86 estimate plus the counts it was derived from."""

    ka: float
    ks: float
    codons: int
    syn_sites: float
    non_sites: float
    syn_diffs: float
    non_diffs: float
    note: str


def _jukes_cantor(proportion: float) -> float:
    if proportion >= 0.75:
        return math.nan
    if proportion == 0.0:
        return 0.0
    return -0.75 * math.log(1.0 - 4.0 * proportion / 3.0)


def _result_from_counts(
    used: int,
    syn_sites: float,
    non_sites: float,
    syn_diffs: float,
    non_diffs: float,
) -> Ng86Result:
    if used == 0:
        return Ng86Result(
            ka=math.nan,
            ks=math.nan,
            codons=0,
            syn_sites=0.0,
            non_sites=0.0,
            syn_diffs=0.0,
            non_diffs=0.0,
            note="no_valid_codons",
        )

    notes: list[str] = []
    if syn_sites == 0.0:
        ks = math.nan
        notes.append("no_synonymous_sites")
    else:
        ks = _jukes_cantor(syn_diffs / syn_sites)
        if math.isnan(ks):
            notes.append("saturated_ks")
    if non_sites == 0.0:
        ka = math.nan
        notes.append("no_nonsynonymous_sites")
    else:
        ka = _jukes_cantor(non_diffs / non_sites)
        if math.isnan(ka):
            notes.append("saturated_ka")
    if not notes and syn_diffs == 0.0 and non_diffs == 0.0:
        notes.append("identical")
    return Ng86Result(
        ka=ka,
        ks=ks,
        codons=used,
        syn_sites=syn_sites,
        non_sites=non_sites,
        syn_diffs=syn_diffs,
        non_diffs=non_diffs,
        note=";".join(notes) if notes else "ok",
    )


def _count_codon_pairs_py(
    codon_pairs: Iterable[tuple[str | None, str | None]],
) -> tuple[int, float, float, float, float]:
    """Pure-Python counting core; behavior reference for ``_ng86``."""
    syn_sites = 0.0
    non_sites = 0.0
    syn_diffs = 0.0
    non_diffs = 0.0
    used = 0
    for first, second in codon_pairs:
        if first is None or second is None:
            continue
        first_index = CODON_TO_INDEX.get(first)
        second_index = CODON_TO_INDEX.get(second)
        if first_index is None or second_index is None:
            continue
        first_syn = SYNONYMOUS_SITES[first_index]
        first_non = NONSYNONYMOUS_SITES[first_index]
        second_syn = SYNONYMOUS_SITES[second_index]
        second_non = NONSYNONYMOUS_SITES[second_index]
        syn_difference = SYNONYMOUS_DIFFERENCES[first_index, second_index]
        non_difference = NONSYNONYMOUS_DIFFERENCES[first_index, second_index]
        if (
            math.isnan(first_syn)
            or math.isnan(first_non)
            or math.isnan(second_syn)
            or math.isnan(second_non)
            or math.isnan(syn_difference)
            or math.isnan(non_difference)
        ):
            continue
        syn_sites += (first_syn + second_syn) / 2.0
        non_sites += (first_non + second_non) / 2.0
        syn_diffs += syn_difference
        non_diffs += non_difference
        used += 1
    return used, syn_sites, non_sites, syn_diffs, non_diffs


def _count_equal_cds_py(
    first_cds: str, second_cds: str
) -> tuple[int, float, float, float, float]:
    """Pure-Python equal-length CDS counter; reference for ``_ng86``."""
    first = first_cds.upper()
    second = second_cds.upper()
    n1 = len(first) // 3
    n2 = len(second) // 3
    if n1 != n2:
        raise ValueError(
            f"count_equal_cds requires equal codon counts, got {n1} and {n2}"
        )
    return _count_codon_pairs_py(
        (first[i * 3 : i * 3 + 3], second[i * 3 : i * 3 + 3])
        for i in range(n1)
    )


def _count_cds_pair_py(
    first_cds: str, second_cds: str
) -> tuple[int, float, float, float, float]:
    """Pure-Python CDS pair counter; always uses protein-guided alignment (no equal-length skip)."""
    from pancake.ks.align import align_codons

    return _count_codon_pairs_py(align_codons(first_cds, second_cds))


def _count_cds_batch_py(
    pairs: list[tuple[str, str]],
) -> list[tuple[int, float, float, float, float]]:
    return [_count_cds_pair_py(first, second) for first, second in pairs]


def _warn_fallback(exc: BaseException) -> None:
    message = (
        f"Cython extension 'pancake.ks._ng86' is unavailable ({exc}); "
        "falling back to the pure-Python NG86 implementation, which is "
        "significantly slower. Build the extension with "
        "`python setup.py build_ext --inplace` or `uv pip install -e .`."
    )
    logger.warning(message)
    warnings.warn(message, RuntimeWarning, stacklevel=3)


try:
    from pancake.ks._ng86 import (
        count_cds_batch as _count_cds_batch_impl,
        count_cds_pair as _count_cds_pair_impl,
        count_codon_pairs as _count_codon_pairs_impl,
        count_equal_cds as _count_equal_cds_impl,
    )

    _BACKEND = "cython"
except ImportError as _import_exc:
    _BACKEND = "python"
    _count_codon_pairs_impl = _count_codon_pairs_py
    _count_equal_cds_impl = _count_equal_cds_py
    _count_cds_pair_impl = _count_cds_pair_py
    _count_cds_batch_impl = _count_cds_batch_py
    _warn_fallback(_import_exc)


def _ng86_py(
    codon_pairs: Iterable[tuple[str | None, str | None]],
) -> Ng86Result:
    """Pure-Python NG86 estimator; readable reference and parity baseline."""
    return _result_from_counts(*_count_codon_pairs_py(codon_pairs))


def _ng86_equal_cds(first_cds: str, second_cds: str) -> Ng86Result:
    """Compute NG86 directly from two equal-codon-count CDS strings."""
    return _result_from_counts(*_count_equal_cds_impl(first_cds, second_cds))


def ng86_cds(first_cds: str, second_cds: str) -> Ng86Result:
    """Compute NG86 directly from two CDS strings (equal or unequal length)."""
    return _result_from_counts(*_count_cds_pair_impl(first_cds, second_cds))


def ng86_cds_batch(
    cds_pairs: Sequence[tuple[str, str]],
    *,
    threads: int | None = None,
) -> list[Ng86Result]:
    """Compute NG86 for a batch of ``(first_cds, second_cds)`` pairs.

    Uses ``nogil`` Cython worker chunks across a ``ThreadPoolExecutor`` when
    the compiled extension is active and ``resolve_threads(threads) > 1``.
    Results are returned in the exact input order and are bit-identical across
    thread counts.
    """
    n_threads = resolve_threads(threads)
    pairs = list(cds_pairs)
    n = len(pairs)
    if n == 0:
        return []
    if n_threads <= 1 or _BACKEND != "cython" or n < _PARALLEL_MIN_PAIRS:
        return [_result_from_counts(*counts) for counts in _count_cds_batch_impl(pairs)]

    n_chunks = min(n, n_threads * 4)
    chunk_size = (n + n_chunks - 1) // n_chunks
    chunks = [pairs[start : start + chunk_size] for start in range(0, n, chunk_size)]
    results: list[Ng86Result] = []
    with ThreadPoolExecutor(max_workers=n_threads) as pool:
        for chunk_counts in pool.map(_count_cds_batch_impl, chunks):
            results.extend(_result_from_counts(*counts) for counts in chunk_counts)
    return results


def ng86(
    codon_pairs: Iterable[tuple[str | None, str | None]],
) -> Ng86Result:
    """Compute Ka/Ks over an aligned sequence of codon pairs.

    Gap columns are removed pairwise (a codon present on one side only
    carries no comparison), as are stop and ambiguous codons. The site
    denominator is the mean of the two sequences' site counts, the
    standard NG86 convention.
    """
    return _result_from_counts(*_count_codon_pairs_impl(codon_pairs))


__all__ = ["Ng86Result", "ng86", "ng86_cds", "ng86_cds_batch"]
