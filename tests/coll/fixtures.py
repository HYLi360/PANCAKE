#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Deterministic synthetic fixtures for the collinearity package.

The builders return *fresh* objects on every call because the standby
implementations mutate the frames they are handed. Data is fully
explicit (no RNG) so golden files stay reproducible.

Every fixture carries the three frames both engines consume, built from
the same raw rows:

* ``bed1``/``bed2``/``blast`` — pandas frames (suncoll, simplified-GFF
  bed: chr, gene_id, start, end, strand, order);
* ``bed1_pl``/``bed2_pl``/``blast_pl`` — Polars frames (powercoll;
  convert with :func:`to_power_bed` for its BED column names).

Blast carries the columns the engines grade on: ``gene1``, ``gene2``,
``bitscore``.
"""

from __future__ import annotations

import pandas as pd
import polars as pl

BED_GFF_COLUMNS = ("chr", "gene_id", "start", "end", "strand", "order")
BED_POWER_RENAME = {
    "chr": "chrom",
    "gene_id": "name",
    "start": "chromStart",
    "end": "chromEnd",
}


def _bed_rows(chr_name: str, genes: int, strands: str, prefix: str) -> dict[str, list]:
    """Simplified-GFF bed rows: chr, gene_id, start, end, strand, order."""
    return {
        "chr": [chr_name] * genes,
        "gene_id": [f"{prefix}_{i + 1:03d}" for i in range(genes)],
        "start": [i * 1000 for i in range(genes)],
        "end": [i * 1000 + 900 for i in range(genes)],
        "strand": [strands[i % len(strands)] for i in range(genes)],
        "order": list(range(1, genes + 1)),
    }


def _pairs_frame(
    pairs: list[tuple[str, str, int]],
) -> tuple[pd.DataFrame, pl.DataFrame]:
    blast = pd.DataFrame(pairs, columns=["gene1", "gene2", "bitscore"])
    blast = blast.sort_values(["gene1", "gene2"]).reset_index(drop=True)
    blast_pl = pl.DataFrame(
        {
            "gene1": blast["gene1"].tolist(),
            "gene2": blast["gene2"].tolist(),
            "bitscore": blast["bitscore"].tolist(),
        }
    )
    return blast, blast_pl


def _bed_frames(rows: dict[str, list]) -> tuple[pd.DataFrame, pl.DataFrame]:
    return pd.DataFrame(rows), pl.DataFrame(rows)


def _flip(pairs: list[tuple[int, int, int]], span: int) -> list[tuple[int, int, int]]:
    """Mirror the second coordinate so the chain runs inverted."""
    return [(i, span - j, score) for i, j, score in pairs]


def to_power_bed(df: pd.DataFrame | pl.DataFrame) -> pd.DataFrame | pl.DataFrame:
    """Convert a simplified-GFF bed to the column names powercoll expects."""
    if isinstance(df, pl.DataFrame):
        return df.rename(BED_POWER_RENAME).drop("order")
    return df.rename(columns=BED_POWER_RENAME).drop(columns=["order"])


def _combined_rows(*row_dicts: dict[str, list]) -> dict[str, list]:
    keys = row_dicts[0].keys()
    return {k: [v for rd in row_dicts for v in rd[k]] for k in keys}


def fixture_f1() -> dict:
    """Cross-genome fixture: one plus block, one minus block, noise, short block.

    chrA1 (60 genes) vs chrB1 (50 genes):
      * plus block  gA1_001..020  <->  gB1_001..020, bitscores 301..320
      * minus block gA1_021..040  <->  gB1_040..021, bitscores 251..270
      * scattered low bitscores whose affine slopes form peripheral chains
      * one over-ranked gene1 (gA1_001 gets 13 hits, the tail drops to 0)
    chrA2 (12 genes) vs chrB2 (12 genes):
      * short block gA2_001..005 <-> gB2_001..005 (5 < over_gap=15: dropped)
    All strands are "+": suncoll's strand-vote mark therefore reports
    ``plus`` even for the inverted block, powercoll reports ``minus``.
    """
    bed1, bed1_pl = _bed_frames(
        _combined_rows(
            _bed_rows("chrA1", 60, "+", "gA1"), _bed_rows("chrA2", 12, "+", "gA2")
        )
    )
    bed2, bed2_pl = _bed_frames(
        _combined_rows(
            _bed_rows("chrB1", 50, "+", "gB1"), _bed_rows("chrB2", 12, "+", "gB2")
        )
    )
    pairs: list[tuple[str, str, int]] = []
    # plus block
    pairs += [("gA1_%03d" % x, "gB1_%03d" % x, 300 + x) for x in range(1, 21)]
    # minus block (mirrored on 41 -> chrB1 genes 40..21)
    pairs += [
        ("gA1_%03d" % x, "gB1_%03d" % (41 - (x - 20)), 250 + (x - 20))
        for x in range(21, 41)
    ]
    # scattered noise, blue/gray grading (affine slopes chain peripherally)
    pairs += [
        ("gA1_%03d" % x, "gB1_%03d" % ((x * 7) % 50 + 1), 40) for x in range(1, 21)
    ]
    pairs += [
        ("gA1_%03d" % x, "gB1_%03d" % ((x * 13) % 50 + 1), 30) for x in range(1, 21)
    ]
    # over-ranked gene1: 13 hits for gA1_001, repeat_number drops the tail
    pairs += [("gA1_001", "gB1_%03d" % (40 + t), 25 - t) for t in range(1, 11)]
    # short block on the second chromosomes (below over_gap)
    pairs += [("gA2_%03d" % x, "gB2_%03d" % x, 90 + x) for x in range(1, 6)]
    blast, blast_pl = _pairs_frame(pairs)
    return {
        "bed1": bed1,
        "bed2": bed2,
        "blast": blast,
        "bed1_pl": bed1_pl,
        "bed2_pl": bed2_pl,
        "blast_pl": blast_pl,
        "name": "f1",
    }


def fixture_f2() -> dict:
    """Self-collinearity fixture (bed1 is bed2): genome-internal WGD shape.

    chrA1 (60 genes) blasted against itself:
      * self hits (diagonal, best bitscores) — powercoll's export drops
        the resulting block because its loc1 equals loc2 throughout
      * duplication block gA1_001..025 <-> gA1_031..055 (parallel)
      * mirrored duplication gA1_001..010 <-> gA1_060..051 (inverted)
      * scattered noise
    Mixed strands: even genes '+', odd genes '-'.
    """
    bed, bed_pl = _bed_frames(_bed_rows("chrA1", 60, "+-", "gA1"))
    pairs: list[tuple[str, str, int]] = []
    pairs += [("gA1_%03d" % x, "gA1_%03d" % x, 980 + x) for x in range(1, 61)]
    pairs += [("gA1_%03d" % x, "gA1_%03d" % (x + 30), 500 + x) for x in range(1, 26)]
    pairs += [("gA1_%03d" % x, "gA1_%03d" % (61 - x), 210 + x) for x in range(1, 11)]
    pairs += [
        ("gA1_%03d" % x, "gA1_%03d" % ((x * 11) % 60 + 1), 45) for x in range(1, 26)
    ]
    blast, blast_pl = _pairs_frame(pairs)
    return {
        "bed1": bed.copy(),
        "bed2": bed.copy(),
        "blast": blast,
        "bed1_pl": bed_pl.clone(),
        "bed2_pl": bed_pl.clone(),
        "blast_pl": blast_pl,
        "name": "f2",
    }


def fixture_f3() -> dict:
    """Tie-heavy fixture: equal bitscores, duplicate pairs, tandem clusters.

    chrA1 (40 genes) vs chrB1 (40 genes):
      * plus block   gA1_001..015 <-> gB1_001..015, bitscores 401..415
      * tandem run   gA1_020 hits the adjacent gB1_020..024 with tied
        bitscores (300/300/299/298/298) plus a duplicated row
      * mirrored run gA1_030..034 (adjacent) all hit gB1_030, ties again
      * inverted block gA1_035..039 <-> gB1_040..036, bitscores 150..154
      * scattered noise with identical bitscores (60) inside one gene1
    Grading and DP meet exact ties everywhere, so any non-deterministic
    ordering in the frame layer shows up as run-to-run differences.
    """
    bed1, bed1_pl = _bed_frames(_bed_rows("chrA1", 40, "+", "gA1"))
    bed2, bed2_pl = _bed_frames(_bed_rows("chrB1", 40, "+", "gB1"))
    pairs: list[tuple[str, str, int]] = []
    pairs += [("gA1_%03d" % x, "gB1_%03d" % x, 400 + x) for x in range(1, 16)]
    pairs += [
        ("gA1_020", "gB1_020", 300),
        ("gA1_020", "gB1_020", 300),
        ("gA1_020", "gB1_021", 300),
        ("gA1_020", "gB1_022", 299),
        ("gA1_020", "gB1_023", 298),
        ("gA1_020", "gB1_024", 298),
    ]
    pairs += [("gA1_%03d" % x, "gB1_030", 250 - (x - 30)) for x in range(30, 35)]
    pairs += [
        ("gA1_%03d" % x, "gB1_%03d" % (40 - (x - 35)), 150 + (x - 35))
        for x in range(35, 40)
    ]
    pairs += [
        ("gA1_%03d" % x, "gB1_%03d" % ((x * 7) % 40 + 1), 60) for x in range(1, 21)
    ]
    pairs += [
        ("gA1_%03d" % x, "gB1_%03d" % ((x * 13) % 40 + 1), 60) for x in range(1, 21)
    ]
    blast, blast_pl = _pairs_frame(pairs)
    return {
        "bed1": bed1,
        "bed2": bed2,
        "blast": blast,
        "bed1_pl": bed1_pl,
        "bed2_pl": bed2_pl,
        "blast_pl": blast_pl,
        "name": "f3",
    }


def all_fixtures() -> list[dict]:
    return [fixture_f1(), fixture_f2(), fixture_f3()]
