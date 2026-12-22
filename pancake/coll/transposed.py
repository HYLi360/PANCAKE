#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Displaced-duplicate detection after a collinearity run.

Follows the MCScanX-transposed scheme (Bioinformatics 2013,
DOI 10.1093/bioinformatics/btt150): duplicate pairs that the primary
collinearity blocks do not cover are classified positionally —
``tandem`` (same molecule within the tandem window), ``displaced``
(same molecule, farther apart) and ``transposed`` (different
molecules) — and a second engine run over only those candidates asks
whether they still carry residual collinearity. Pairs whose secondary
blocks recover them are recent duplications (``recent`` epoch: the
collinear trace is not lost, the primary run just missed or rejected
it); pairs the secondary run cannot chain either are ancient ones
whose collinear signature decayed (``ancient``).

The candidates are the primary engine's graded pairs (its post-run
``blast`` frame), i.e. pairs the grader kept that no block chained;
below-grading weak pairs are out of scope. Self-collinearity mode
only: transposed duplicates are within-genome events.
"""

from __future__ import annotations

import logging
from typing import Any, Callable

import polars as pl

logger = logging.getLogger(__name__)


def _loc_gene_map(
    bed: pl.DataFrame, chr_col: str, gene_col: str, loc_col: str
) -> dict[tuple[str, int], set[str]]:
    """(molecule, rank) -> gene ids (a rank can be shared by bed rows)."""
    mapping: dict[tuple[str, int], set[str]] = {}
    for chr_v, gene_v, loc_v in zip(
        bed[chr_col].to_list(), bed[gene_col].to_list(), bed[loc_col].to_list()
    ):
        mapping.setdefault((str(chr_v), int(loc_v)), set()).add(str(gene_v))
    return mapping


def covered_pairs(engine) -> set[tuple[str, str]]:
    """Gene pairs carrying a block anchor, unordered-normalized."""
    g1 = _loc_gene_map(engine.bed1, "chr1", "gene1", "loc1")
    g2 = _loc_gene_map(engine.bed2, "chr2", "gene2", "loc2")
    covered: set[tuple[str, str]] = set()
    for res in engine.resls:
        for j in range(len(res)):
            for a, b in zip(
                res.loc1ls[j].tolist(), res.loc2ls[j].tolist(), strict=True
            ):
                for ga in g1.get((res.chr1, int(a)), ()):
                    for gb in g2.get((res.chr2, int(b)), ()):
                        covered.add((ga, gb) if ga <= gb else (gb, ga))
    return covered


def run_transposed(
    make_engine: Callable[[pl.DataFrame], Any],
    primary_engine,
    tandem_window: int,
) -> pl.DataFrame:
    """Classify the duplicate pairs the primary blocks do not cover.

    ``make_engine`` rebuilds an engine of the primary's class and
    parameters on new blast frames (the secondary run uses the
    candidate set alone). Returns one row per duplicate pair — the
    higher-bitscore direction of each unordered pair — sorted by the
    ``gene1`` name, locus and rank, then its partner.
    """
    covered = covered_pairs(primary_engine)
    graded = primary_engine.blast
    best: dict[tuple[str, str], tuple] = {}
    for g1, g2, c1, c2, l1, l2, bit in zip(
        graded["gene1"].to_list(),
        graded["gene2"].to_list(),
        graded["chr1"].to_list(),
        graded["chr2"].to_list(),
        graded["loc1"].to_list(),
        graded["loc2"].to_list(),
        graded["bitscore"].to_list(),
    ):
        if g1 == g2:
            continue
        pair = (g1, g2) if g1 <= g2 else (g2, g1)
        if pair in covered:
            continue
        row = (g1, c1, int(l1), g2, c2, int(l2), float(bit))
        prev = best.get(pair)
        if prev is None or row[6] > prev[6]:
            best[pair] = row

    classified: list[tuple] = []
    residual: set[tuple[str, str]] = set()
    if best:
        for (g1, g2), (a_g1, c1, l1, a_g2, c2, l2, bit) in best.items():
            if c1 == c2 and abs(l1 - l2) <= tandem_window:
                cls = "tandem"
            elif c1 == c2:
                cls = "displaced"
            else:
                cls = "transposed"
            classified.append((g1, c1, l1, g2, c2, l2, cls, bit))

        cand_pl = pl.from_dicts(
            ({"gene1": r[0], "gene2": r[3], "bitscore": r[7]} for r in classified),
            schema={"gene1": pl.String, "gene2": pl.String, "bitscore": pl.Float64},
        )
        secondary = make_engine(cand_pl)
        secondary.run()
        residual = covered_pairs(secondary)
        logger.info(
            "Secondary run over %d candidate pairs: %d carry residual collinearity.",
            len(classified),
            len(residual),
        )

    rows = [
        (
            g1,
            c1,
            l1,
            g2,
            c2,
            l2,
            cls,
            "recent" if ((g1, g2) if g1 <= g2 else (g2, g1)) in residual else "ancient",
            bit,
        )
        for g1, c1, l1, g2, c2, l2, cls, bit in sorted(classified)
    ]
    return pl.DataFrame(
        rows,
        schema=[
            ("gene1", pl.String),
            ("chr1", pl.String),
            ("rank1", pl.Int64),
            ("gene2", pl.String),
            ("chr2", pl.String),
            ("rank2", pl.Int64),
            ("class", pl.String),
            ("epoch", pl.String),
            ("bitscore", pl.Float64),
        ],
        orient="row",
    )
