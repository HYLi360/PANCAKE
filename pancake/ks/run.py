#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Compute NG86 Ka/Ks for the anchor pairs of collinearity blocks.

The output table starts with the WGDI ``-ks`` columns
(``id1 id2 ka_NG86 ks_NG86``), so :func:`pancake.coll.blockinfo.read_ks_table`
and every consumer built on it — ``collfilter --ks``, ``ghm --ks``,
``family --ks`` — accepts the file unchanged. Additional count/audit
columns (``codons``, site and difference totals, source block, note)
make unevaluable pairs explicit instead of silently dropping them.
"""

from __future__ import annotations

import logging
import math
from collections import Counter
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Iterable, Sequence

import pandas as pd

from pancake.ks.io import CdsSource, CollPair, read_coll_pairs
from pancake.ks.ng86 import Ng86Result, ng86_cds, ng86_cds_batch
from pancake.runtime import resolve_threads

logger = logging.getLogger(__name__)

KS_COLUMNS = [
    "id1",
    "id2",
    "ka_NG86",
    "ks_NG86",
    "codons",
    "syn_sites",
    "non_sites",
    "syn_diffs",
    "non_diffs",
    "block",
    "note",
]


@dataclass(frozen=True)
class KsConfig:
    """Pair acceptance policy; no filtering happens inside the estimator."""

    min_codons: int = 30
    threads: int | None = None

    def __post_init__(self) -> None:
        if self.min_codons < 1:
            raise ValueError("min_codons must be >= 1")
        if self.threads is not None:
            resolve_threads(self.threads)


@dataclass(frozen=True)
class KsPairResult:
    """One output row; NaN estimates keep their counts and a reason."""

    id1: str
    id2: str
    ka_NG86: float
    ks_NG86: float
    codons: int
    syn_sites: float
    non_sites: float
    syn_diffs: float
    non_diffs: float
    block: str
    note: str


def _empty_result(
    id1: str, id2: str, block: str, note: str, codons: int = 0
) -> KsPairResult:
    nan = math.nan
    return KsPairResult(
        id1=id1,
        id2=id2,
        ka_NG86=nan,
        ks_NG86=nan,
        codons=codons,
        syn_sites=nan,
        non_sites=nan,
        syn_diffs=nan,
        non_diffs=nan,
        block=block,
        note=note,
    )


def _pair_result_from_ng86(
    pair: CollPair, result: Ng86Result, config: KsConfig
) -> KsPairResult:
    note = result.note
    if result.codons < config.min_codons:
        note = "too_few_codons" if note == "ok" else f"too_few_codons;{note}"
        return KsPairResult(
            id1=pair.id1,
            id2=pair.id2,
            ka_NG86=math.nan,
            ks_NG86=math.nan,
            codons=result.codons,
            syn_sites=result.syn_sites,
            non_sites=result.non_sites,
            syn_diffs=result.syn_diffs,
            non_diffs=result.non_diffs,
            block=pair.block,
            note=note,
        )
    return KsPairResult(
        id1=pair.id1,
        id2=pair.id2,
        ka_NG86=result.ka,
        ks_NG86=result.ks,
        codons=result.codons,
        syn_sites=result.syn_sites,
        non_sites=result.non_sites,
        syn_diffs=result.syn_diffs,
        non_diffs=result.non_diffs,
        block=pair.block,
        note=note,
    )


def _prescreen_pair(
    pair: CollPair,
    source1: CdsSource,
    source2: CdsSource,
    config: KsConfig,
) -> tuple[KsPairResult | None, tuple[str, str] | None]:
    sequence1 = source1.get(pair.id1)
    if sequence1 is None:
        return _empty_result(pair.id1, pair.id2, pair.block, "missing_id1"), None
    sequence2 = source2.get(pair.id2)
    if sequence2 is None:
        return _empty_result(pair.id1, pair.id2, pair.block, "missing_id2"), None
    codon_count1 = len(sequence1) // 3
    codon_count2 = len(sequence2) // 3
    if codon_count1 < config.min_codons or codon_count2 < config.min_codons:
        return (
            _empty_result(
                pair.id1,
                pair.id2,
                pair.block,
                "short_cds",
                codons=min(codon_count1, codon_count2),
            ),
            None,
        )
    if sequence1.upper() == sequence2.upper():
        return (
            KsPairResult(
                id1=pair.id1,
                id2=pair.id2,
                ka_NG86=0.0,
                ks_NG86=0.0,
                codons=codon_count1,
                syn_sites=math.nan,
                non_sites=math.nan,
                syn_diffs=0.0,
                non_diffs=0.0,
                block=pair.block,
                note="identical",
            ),
            None,
        )
    return None, (sequence1, sequence2)


def compute_pair(
    pair: CollPair,
    source1: CdsSource,
    source2: CdsSource,
    config: KsConfig,
) -> KsPairResult:
    """Compute one pair, retaining every reason a value is unavailable."""
    immediate, sequences = _prescreen_pair(pair, source1, source2, config)
    if immediate is not None:
        return immediate
    assert sequences is not None
    return _pair_result_from_ng86(pair, ng86_cds(*sequences), config)


def compute_pairs(
    pairs: Sequence[CollPair],
    source1: CdsSource,
    source2: CdsSource,
    config: KsConfig,
) -> list[KsPairResult]:
    """Compute a batch of anchor pairs, parallelizing NG86 across threads."""
    results: list[KsPairResult | None] = [None] * len(pairs)
    pending_indices: list[int] = []
    pending_sequences: list[tuple[str, str]] = []

    for index, pair in enumerate(pairs):
        immediate, sequences = _prescreen_pair(pair, source1, source2, config)
        if immediate is not None:
            results[index] = immediate
        else:
            assert sequences is not None
            pending_indices.append(index)
            pending_sequences.append(sequences)

    if pending_sequences:
        ng86_results = ng86_cds_batch(pending_sequences, threads=config.threads)
        for index, ng86_result in zip(pending_indices, ng86_results, strict=True):
            results[index] = _pair_result_from_ng86(
                pairs[index], ng86_result, config
            )

    return [result for result in results if result is not None]


def _orient_pairs(
    pairs: list[CollPair], source1: CdsSource, source2: CdsSource
) -> tuple[list[CollPair], bool]:
    """Match the .coll's sides to the supplied CDS sources.

    A collinearity job keeps its own query/subject orientation; the
    user's ``--fasta/--gff`` and ``--fasta2/--gff2`` may name the sides
    the other way round. The orientation that resolves more pairs wins,
    mirroring the collinearity CLI's automatic side alignment.
    """
    if source1 is source2:
        return pairs, False
    direct = sum(
        source1.has(pair.id1) and source2.has(pair.id2) for pair in pairs
    )
    flipped = sum(
        source1.has(pair.id2) and source2.has(pair.id1) for pair in pairs
    )
    if flipped > direct:
        return [
            CollPair(id1=pair.id2, id2=pair.id1, block=pair.block)
            for pair in pairs
        ], True
    return pairs, False


def run_ks(
    coll_paths: Iterable[str | Path],
    source1: CdsSource,
    source2: CdsSource,
    out_path: str | Path,
    *,
    config: KsConfig | None = None,
) -> dict:
    """Compute every anchor pair and write the WGDI-compatible table."""
    config = config or KsConfig()
    pairs = read_coll_pairs(coll_paths)
    if source1 is source2:
        # A self-comparison's diagonal pairs measure one gene against
        # itself. Shared gene ids across two distinct genomes are real
        # orthologs (the simulator's convention), so this filter waits
        # until the sources are known.
        pairs = [pair for pair in pairs if pair.id1 != pair.id2]
    pairs, swapped = _orient_pairs(pairs, source1, source2)
    results = compute_pairs(pairs, source1, source2, config)
    logger.info("ks: %d/%d pairs", len(results), len(pairs))

    target = Path(out_path)
    target.parent.mkdir(parents=True, exist_ok=True)
    frame = pd.DataFrame([asdict(result) for result in results])
    if frame.empty:
        frame = pd.DataFrame(columns=KS_COLUMNS)
    frame = frame[KS_COLUMNS]
    frame.to_csv(target, sep="\t", index=False, float_format="%.6g")

    notes = Counter(result.note for result in results)
    ks_values = frame["ks_NG86"].dropna()
    summary = {
        "out": target,
        "pairs": len(results),
        "computed": int(ks_values.size),
        "median_ks": float(ks_values.median()) if ks_values.size else math.nan,
        "mean_ks": float(ks_values.mean()) if ks_values.size else math.nan,
        "notes": dict(sorted(notes.items())),
        "swapped": swapped,
    }
    return summary


__all__ = [
    "KS_COLUMNS",
    "KsConfig",
    "KsPairResult",
    "compute_pair",
    "compute_pairs",
    "run_ks",
]
