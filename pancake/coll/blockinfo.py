#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Per-block statistics (blockinfo) and the readers around them.

Thor's counterpart of WGDI's ``wgdi/blockinfo.py`` (``-bi``; BSD-2-Clause,
https://github.com/SunPengChuan/wgdi): one row per collinearity block
carrying everything the downstream selection and rendering steps filter
on — engine statistics (pvalue, length, densities), dot-colour homology
scores (``homo1``..``homo5``) and the tandem-repeat ratio. Two deliberate
deviations from the reference format:

* the layout is machine-native — a plain TSV whose first line is the
  column header, then one row per block with one value per cell, keyed
  by the ``alignment`` column (the ``# Alignment N`` number of the
  sibling ``.coll`` file); WGDI's list-in-a-cell ``block1`` / ``block2``
  / ``ks`` columns stay in the ``.coll`` itself. There is no comment
  preamble (files written earlier carried one; every reader here still
  skips ``#`` lines, so they stay readable);
* Ks is never baked in: consumers join an external WGDI ``-ks`` table
  (:func:`read_ks_table`) on demand.

WGDI ``-bi`` CSV output is still accepted as input wherever a blockinfo
file is read (:func:`read_wgdi_blockinfo`, dispatched by
:func:`read_info`); its rows join to the ``.coll`` blocks by position —
the WGDI row order follows the source file's alignment numbering.
"""

from __future__ import annotations

import logging
import re
import statistics
from pathlib import Path

import pandas as pd
import polars as pl

from pancake.coll.io import read_table

logger = logging.getLogger(__name__)

BLOCKINFO_COLUMNS = (
    "alignment",
    "chrom1",
    "chrom2",
    "direction",
    "score",
    "pvalue",
    "dense1",
    "dense2",
    "length",
    "loc1startorder",
    "loc1endorder",
    "loc2startorder",
    "loc2endorder",
    "loc1startbase",
    "loc1endbase",
    "loc2startbase",
    "loc2endbase",
    "homo1",
    "homo2",
    "homo3",
    "homo4",
    "homo5",
    "tandem_ratio",
)

_ALIGNMENT_RE = re.compile(r"^# Alignment (\d+):")


def homo_score_index(blast: pl.DataFrame) -> dict[tuple[int, int], list[float]]:
    """Per-pair dot-colour homology scores, keyed by ``(loc1, loc2)``.

    Every graded hit is ranked within its ``gene1`` group (bitscore
    descending, input row order breaking ties — the ``grade_hits``
    convention of the GHM plot); for ``multiple`` = 1..5 the pair scores
    1 when its rank fits the red bucket (rank <= multiple), 0 in the
    blue bucket (rank <= multiple + 4) and -1 in the gray tail. The
    block-level ``homo1``..``homo5`` values are the per-block means of
    these scores. Duplicate ``(loc1, loc2)`` pairs keep their first
    (highest-ranked) row.
    """
    if blast.height == 0:
        return {}
    ranked = blast.sort(
        ["gene1", "bitscore", "_src_row"], descending=[False, True, False]
    ).with_columns(pl.col("gene1").cum_count().over("gene1").alias("_rank"))
    index: dict[tuple[int, int], list[float]] = {}
    for loc1, loc2, rank in ranked.select("loc1", "loc2", "_rank").iter_rows():
        key = (int(loc1), int(loc2))
        if key in index:
            continue
        index[key] = [
            1.0 if rank <= m else 0.0 if rank <= m + 4 else -1.0
            for m in range(1, 6)
        ]
    return index


def tandem_gene_set(
    blast: pl.DataFrame, bed1: pl.DataFrame, bed2: pl.DataFrame, tandem_length: int
) -> set[str]:
    """Genes with a paralogous hit within ``tandem_length`` gene orders.

    A gene is tandem-flagged when the blast frame carries a hit between
    two different genes on the same chromosome whose gene-order distance
    does not exceed ``tandem_length``. Only within-genome hits carry this
    information, so the caller disables the statistic for cross-genome
    comparisons (``tandem_length`` 0). Runs on the blast frame *before*
    tandem contraction — after it the evidence is gone by construction.
    """
    order1 = "order" if "order" in bed1.columns else "loc1"
    order2 = "order" if "order" in bed2.columns else "loc2"
    same = (
        blast.join(
            bed1.select("gene1", order1).rename({order1: "_order1"}), on="gene1"
        )
        .join(bed2.select("gene2", order2).rename({order2: "_order2"}), on="gene2")
        .filter(
            (pl.col("chr1") == pl.col("chr2"))
            & (pl.col("gene1") != pl.col("gene2"))
            & (
                (
                    pl.col("_order1").cast(pl.Int64)
                    - pl.col("_order2").cast(pl.Int64)
                ).abs()
                <= tandem_length
            )
        )
    )
    return set(same["gene1"].to_list()) | set(same["gene2"].to_list())


def read_blockinfo(info_path: str | Path) -> pd.DataFrame:
    """Read a native Thor ``.blockinfo`` file (chromosome names as text)."""
    return read_table(info_path, ("chrom1", "chrom2", "direction"), comment="#")


def read_wgdi_blockinfo(info_path: str | Path) -> pd.DataFrame:
    """Read a WGDI ``-bi`` blockinfo CSV, normalized to native columns.

    The join key ``alignment`` is the 1-based row position: WGDI emits
    its rows in the source collinearity file's block order. Columns the
    reference format does not carry are absent from the result; the
    list-in-a-cell ``block1``/``block2``/``ks`` columns are dropped.
    """
    frame = read_table(info_path, ("chr1", "chr2"), sep=",")
    out = pd.DataFrame({"alignment": range(1, len(frame) + 1)})
    mapping = {
        "chr1": "chrom1",
        "chr2": "chrom2",
        "pvalue": "pvalue",
        "length": "length",
        "density1": "dense1",
        "density2": "dense2",
        "tandem_ratio": "tandem_ratio",
        "ks_median": "ks_median",
        "ks_average": "ks_average",
    }
    for m in range(1, 6):
        mapping[f"homo{m}"] = f"homo{m}"
    for source, target in mapping.items():
        if source in frame.columns:
            out[target] = frame[source]
    return out


def is_native_info(info_path: str | Path) -> bool:
    """True when the blockinfo file carries the native Thor header."""
    with open(info_path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            return line.startswith("alignment\t")
    raise ValueError(f"empty blockinfo file: {info_path}")


def read_info(info_path: str | Path) -> pd.DataFrame:
    """Read a blockinfo file in either format, dispatched by its header."""
    if is_native_info(info_path):
        return read_blockinfo(info_path)
    return read_wgdi_blockinfo(info_path)


def read_ks_table(ks_path: str | Path, ks_col: str = "ks_NG86") -> dict:
    """Read a WGDI ``-ks`` result table into a bidirectional pair index.

    The file is a TSV headed ``id1 id2 ka_NG86 ks_NG86 ka_YN00 ks_YN00``
    (wgdi/ks.py); ``ks_col`` picks the estimate column. Returns a dict
    mapping ``(id1, id2)`` — in both orientations — to the Ks value;
    pairs without a value are absent.
    """
    frame = read_table(ks_path, ("id1", "id2"))
    missing = {"id1", "id2", ks_col} - set(frame.columns)
    if missing:
        raise ValueError(
            f"{ks_path}: missing column(s) {sorted(missing)} — expected a "
            f"WGDI -ks table (id1, id2, ka_NG86, ks_NG86, ka_YN00, ks_YN00)"
        )
    index: dict[tuple[str, str], float] = {}
    for id1, id2, value in frame[["id1", "id2", ks_col]].itertuples(index=False):
        if pd.isna(value):
            continue
        key = (str(id1), str(id2))
        if key in index:
            continue
        index[key] = float(value)
        index[(key[1], key[0])] = float(value)
    logger.info("Read %d Ks pairs (%s) from %s.", len(index) // 2, ks_col, ks_path)
    return index


def read_coll_block_anchors(coll_path: str | Path) -> dict[int, list[tuple[str, str]]]:
    """Collect the (gene1, gene2) anchor pairs of a .coll file per block.

    Returns a dict keyed by the ``# Alignment N`` number; blocks with a
    header but no anchor rows appear with an empty list, so the keys
    always match the file's numbering.
    """
    blocks: dict[int, list[tuple[str, str]]] = {}
    current: int | None = None
    with open(coll_path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                match = _ALIGNMENT_RE.match(line)
                current = int(match.group(1)) if match else None
                if current is not None:
                    blocks[current] = []
                continue
            fields = line.split("\t")
            if len(fields) >= 4 and current is not None:
                blocks[current].append((fields[0], fields[2]))
    return blocks


def block_ks_medians(
    blocks: dict[int, list[tuple[str, str]]], ks_index: dict
) -> dict[int, float]:
    """Median Ks of every block's anchor pairs; blocks without any Ks
    value are absent from the result."""
    medians: dict[int, float] = {}
    for number, pairs in blocks.items():
        values = [
            ks_index[pair] for pair in pairs if pair in ks_index  # type: ignore[index]
        ]
        if values:
            medians[number] = statistics.median(values)
    return medians
