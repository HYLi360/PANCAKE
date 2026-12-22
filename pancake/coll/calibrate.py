#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Permutation calibration for the power3 engine (i-ADHoRe 3.0).

Generates ``n`` randomized replicates of the input and reports how often
the engine still reports blocks — the false-positive rate of the chosen
parameter set, usable both for parameter selection and for confidence
statements about real runs.

Randomization protocol (i-ADHoRe 3.0, PMC3258164):

* tandem-array hits are collapsed first (the A1 contraction with the
  engine's window) so the randomized background keeps a comparable
  homology-family density — tandem arrays would otherwise survive the
  shuffle as duplicated-gene clusters;
* gene order is then permuted independently within every chromosome
  (gene content, chromosome membership and chromosome sizes are
  conserved; the blast pair set is untouched and re-anchors to the
  shuffled positions);
* gene strands are deliberately left in place: the engine derives block
  direction from the DP pass rather than the strand columns, so
  randomizing strands cannot change block discovery, only plus/minus
  labels.

Each replicate runs the full power3 pipeline (grading, DP, extraction,
optional FDR) with the caller's parameters except the contraction
window, which is consumed by the pre-shuffle collapse. One seeded RNG
threads through all replicates, so a (seed, n, params) tuple fully
reproduces a report.
"""

from __future__ import annotations

import logging
from typing import Any

import numpy as np
import polars as pl

from pancake.coll import io
from pancake.coll.power3 import Collinearity
from pancake.coll.powercoll import _collapse_tandems

logger = logging.getLogger(__name__)


def shuffle_bed(bed: Any, rng: np.random.Generator) -> Any:
    """Permute gene order within every chromosome (pandas bed in/out).

    Row order within a chromosome is the engine's gene rank (run()
    re-derives it per chromosome), so a row permutation is a gene-order
    permutation; an ``order`` column, when present, is rebuilt as the
    new row rank. Per-chromosome gene multisets and chromosome sizes
    are conserved.
    """
    import pandas as pd

    chrom_col = "chr" if "chr" in bed.columns else "chrom"
    parts = []
    for _chrom, sub in bed.groupby(chrom_col, sort=False):
        perm = rng.permutation(len(sub))
        part = sub.iloc[perm].copy()
        if "order" in part.columns:
            part["order"] = np.arange(1, len(part) + 1)
        parts.append(part)
    return pd.concat(parts).reset_index(drop=True)


def _bed_key_frame(bed: Any, side: int, position: str) -> pl.DataFrame:
    """Mirror the engine's run() prep for one bed: rename to the joined
    frame's key columns and rebuild the loc (row rank, or the end
    coordinate under ``position="end"``)."""
    s = str(side)
    bed_pl = io.to_power_bed(io.bed_to_polars(bed)).rename(
        {"chrom": f"chr{s}", "name": f"gene{s}"}
    )
    if position == "end":
        bed_pl = bed_pl.rename({"chromEnd": f"loc{s}"})
    else:
        bed_pl = bed_pl.with_columns(
            pl.col(f"chr{s}").cum_count().over(f"chr{s}").alias(f"loc{s}")
        )
    return bed_pl.select(f"gene{s}", f"chr{s}", f"loc{s}")


def _contract_tandems(
    bed1: Any, bed2: Any, blast: Any, window: int, position: str
) -> pl.DataFrame:
    """Collapse tandem-array hits once, before any shuffling.

    Mirrors the join the engine performs inside ``run`` (bed order is
    still the original one at this point) and applies the two
    MCScanX ``filter_matches_*`` passes. The join columns are dropped
    again so replicates re-anchor the pair set to their shuffled beds
    exactly like a fresh blast table (same columns, no stale locs).
    """
    blast_pl = pl.from_dicts(blast.to_dict(orient="records")).with_row_index("_src_row")
    blast_pl = blast_pl.join(_bed_key_frame(bed1, 1, position), on="gene1", how="inner")
    blast_pl = blast_pl.join(_bed_key_frame(bed2, 2, position), on="gene2", how="inner")
    collapsed = _collapse_tandems(blast_pl, window)
    logger.info(
        "Tandem collapse before shuffling (window %d): %d -> %d hits.",
        window,
        blast_pl.height,
        collapsed.height,
    )
    return collapsed.drop("chr1", "loc1", "chr2", "loc2", "_src_row")


def run_calibration(
    bed1: Any,
    bed2: Any,
    blast: Any,
    n: int,
    seed: int,
    engine_params: dict[str, Any],
) -> dict:
    """Run ``n`` randomized replicates and summarize the FP rate.

    ``engine_params`` carries every power3 constructor argument except
    ``tandem_window``, which is taken from the dict (default 5) and
    consumed by the pre-shuffle tandem collapse; replicates run with
    the contraction disabled. Returns the report dict the CLI writes
    as JSON.
    """
    params = dict(engine_params)
    window = int(params.pop("tandem_window", 5) or 0)
    position = str(params.get("position", "order"))
    self_mode = bed2 is bed1 or bed2.equals(bed1)
    if window > 0:
        blast_for_replicates = _contract_tandems(bed1, bed2, blast, window, position)
    else:
        blast_for_replicates = pl.from_dicts(blast.to_dict(orient="records"))

    rng = np.random.default_rng(seed)
    replicates = []
    for i in range(n):
        shuffled1 = shuffle_bed(bed1, rng)
        if self_mode:
            shuffled2 = shuffled1
        else:
            shuffled2 = shuffle_bed(bed2, rng)
        bed1_pl = io.to_power_bed(io.bed_to_polars(shuffled1))
        bed2_pl = io.to_power_bed(io.bed_to_polars(shuffled2))
        engine = Collinearity(
            bed1=bed1_pl,
            bed2=bed2_pl,
            blast=blast_for_replicates,
            tandem_window=0,
            **params,
        )
        engine.run()
        blocks = sum(len(res) for res in engine.resls)
        anchors = sum(
            len(res.loc1ls[j]) for res in engine.resls for j in range(len(res))
        )
        replicates.append({"replicate": i, "blocks": blocks, "anchors": anchors})
        logger.info(
            "Replicate %d/%d: %d blocks, %d anchors.", i + 1, n, blocks, anchors
        )

    counts = [r["blocks"] for r in replicates]
    fp_hits = sum(1 for c in counts if c > 0)
    report = {
        "method": "per-chromosome gene-order shuffle after tandem collapse "
        "(i-ADHoRe 3.0); strands left in place (direction comes from the DP pass)",
        "n": n,
        "seed": seed,
        "self_mode": self_mode,
        "tandem_window_collapsed": window,
        "engine_params": {k: _jsonable(v) for k, v in params.items()},
        "replicates": replicates,
        "summary": {
            "fp_rate": fp_hits / n if n else 0.0,
            "replicates_with_blocks": fp_hits,
            "mean_blocks": float(np.mean(counts)) if counts else 0.0,
            "max_blocks": int(max(counts)) if counts else 0,
            "total_anchors": int(sum(r["anchors"] for r in replicates)),
        },
    }
    return report


def _jsonable(value: Any) -> Any:
    """Best-effort JSON-safe projection of engine parameters."""
    if isinstance(value, tuple):
        return list(value)
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return float(value)
    return value
