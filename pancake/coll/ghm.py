#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Gene Homology Matrix (GHM) dot plot.

A matplotlib rendering of the graded homology hits between two genomes,
following WGDI's ``wgdi/dotplot.py`` (BSD-2-Clause,
https://github.com/SunPengChuan/wgdi): genes sit on a 0-1 axis ordered
by chromosomal position, chromosomes are separated by grid lines and
labelled at their centres, and every graded hit is a small dot coloured
red (best ``multiple`` hits), blue (next hits) or gray (the tail of the
``repeat_number`` best hits per query gene).

Two deliberate deviations from the reference: the blue bucket boundary
follows the collinearity engines' convention (``4 + multiple``, dotplot
uses ``5 + multiple``) so the plot shows exactly what the engines grade,
and the plot never calls ``plt.show()``.

A second input mode covers genomes without annotation: ``--paf`` reads a
minimap2-style whole-genome alignment and renders it on base-pair axes
(:func:`read_paf`, :func:`plot_ghm_paf`) — no gene models, no protein
alignment, sequence lengths recovered from the PAF itself.
"""

from __future__ import annotations

import logging
import re
import statistics
from math import hypot
from pathlib import Path

import pandas as pd

logger = logging.getLogger(__name__)

_COLOR_RED, _COLOR_BLUE, _COLOR_GRAY = "red", "blue", "gray"


def grade_hits(
    blast: pd.DataFrame,
    multiple: int = 1,
    repeat_number: int = 20,
    score: int = 100,
    evalue: float = 1e-5,
    blast_reverse: bool = False,
) -> pd.DataFrame:
    """Filter a blast frame and assign dotplot colors to its hits.

    Returns the filtered frame with an added ``color`` column (the caller
    maps ``loc1``/``loc2`` afterwards); self hits, hits below the score or
    above the e-value threshold, duplicate pairs and the hits beyond the
    ``repeat_number`` best per query gene are dropped.
    """
    blast = blast.copy()
    if blast_reverse:
        blast[["gene1", "gene2"]] = blast[["gene2", "gene1"]]
    if "evalue" in blast.columns:
        blast = blast[(blast["bitscore"] >= score) & (blast["evalue"] < evalue)]
    else:
        blast = blast[blast["bitscore"] >= score]
    blast = blast[blast["gene1"] != blast["gene2"]]
    blast = blast.drop_duplicates(subset=["gene1", "gene2"], keep="first")
    bluenum = 4 + int(multiple)

    blast["color"] = ""
    index = [
        group.sort_values(by=["bitscore"], ascending=[False], kind="mergesort")[
            :repeat_number
        ].index.tolist()
        for _, group in blast.groupby(["gene1"], sort=False)
    ]
    red = [k[:multiple] for k in index]
    blue = [k[multiple:bluenum] for k in index]
    gray = [k[bluenum:repeat_number] for k in index]
    flat_red = [idx for k in red for idx in k]
    flat_blue = [idx for k in blue for idx in k]
    flat_gray = [idx for k in gray for idx in k]
    blast.loc[flat_red, "color"] = _COLOR_RED
    blast.loc[flat_blue, "color"] = _COLOR_BLUE
    blast.loc[flat_gray, "color"] = _COLOR_GRAY
    return blast[blast["color"] != ""]


def _natural_key(name: str) -> list:
    """Digit-aware sort key: runs of digits compare numerically, text
    lower-cased; digits sort before text at equal positions."""
    return [
        (0, int(part)) if part.isdigit() else (1, part.lower())
        for part in re.split(r"(\d+)", name)
    ]


def gene_locations(
    bed: pd.DataFrame, axis_order: str = "input"
) -> tuple[pd.Series, pd.Series]:
    """Map a simplified-GFF bed onto a 0-1 axis.

    Returns ``(loc, lens)`` where ``loc`` indexes by gene id and ``lens``
    holds the gene count per chromosome. ``axis_order`` picks the
    chromosome sequence on the axis: ``input`` keeps first-appearance
    order of the bed rows, ``length`` sorts by gene count descending,
    ``natural`` sorts the molecule names digit-aware (chr2 before
    chr10).
    """
    lens = bed.groupby("chr", sort=False)["order"].max()
    if axis_order == "length":
        lens = lens.sort_values(ascending=False, kind="stable")
    elif axis_order == "natural":
        lens = lens.reindex(sorted(lens.index, key=_natural_key))
    step = 1.0 / float(lens.sum())
    offsets = lens.cumsum().shift(fill_value=0)
    loc = pd.Series(
        (bed["chr"].map(offsets) + bed["order"]).to_numpy() * step,
        index=bed["gene_id"],
    )
    return loc, lens


def read_coll_anchors(coll_path: str | Path) -> set[tuple[str, str]]:
    """Collect the (gene1, gene2) anchor pairs of a .coll file."""
    anchors: set[tuple[str, str]] = set()
    with open(coll_path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) >= 4:
                anchors.add((fields[0], fields[2]))
    return anchors


def read_paf(
    paf_path: str | Path, min_alen: int = 1000, min_mapq: int = 0
) -> pd.DataFrame:
    """Read a minimap2 PAF whole-genome alignment for the bare-genome GHM.

    No gene annotation or protein alignment required: sequences and their
    lengths are recovered from the PAF ``qlen``/``tlen`` fields, so the
    input is the alignment file alone. Rows below ``min_alen`` (alignment
    block length) or ``min_mapq`` are dropped. Returns one row per
    alignment with the coordinates of both sides, the strand, the block
    length, the mapping quality and the gap-compressed identity
    (``nmatch / alen``).
    """
    rows = []
    with open(paf_path, encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n\r").split("\t")
            if len(fields) < 12:
                continue
            alen = int(fields[10])
            mapq = int(fields[11])
            if alen < min_alen or mapq < min_mapq:
                continue
            rows.append(
                (
                    fields[0],
                    int(fields[1]),
                    int(fields[2]),
                    int(fields[3]),
                    fields[4],
                    fields[5],
                    int(fields[6]),
                    int(fields[7]),
                    int(fields[8]),
                    int(fields[9]) / alen if alen else 0.0,
                    alen,
                    mapq,
                )
            )
    paf = pd.DataFrame(
        rows,
        columns=[
            "qname",
            "qlen",
            "qstart",
            "qend",
            "strand",
            "tname",
            "tlen",
            "tstart",
            "tend",
            "identity",
            "alen",
            "mapq",
        ],
    )
    if paf.empty:
        raise RuntimeError(
            f"no usable PAF alignments in {paf_path}: check the "
            "--min-alen/--min-mapq thresholds"
        )
    return paf


def _sequence_axis(
    lengths: dict[str, int],
    axis_order: str = "length",
) -> tuple[dict[str, tuple[float, float]], list[str]]:
    """Map sequences onto a 0-1 axis proportional to their lengths.

    ``axis_order`` picks the sequence order: ``length`` sorts by
    sequence length descending (ties by name), ``natural`` sorts the
    names digit-aware, ``input`` keeps the dict's insertion order (the
    caller controls it — the PAF's first-appearance order). Returns
    ``(spans, names)`` where ``spans`` maps a sequence name to its
    ``(start, end)`` on the axis.
    """
    if axis_order == "length":
        names = sorted(lengths, key=lambda n: (-lengths[n], n))
    elif axis_order == "natural":
        names = sorted(lengths, key=_natural_key)
    else:
        names = list(lengths)
    total = float(sum(lengths.values()))
    spans: dict[str, tuple[float, float]] = {}
    offset = 0.0
    for name in names:
        span = lengths[name] / total
        spans[name] = (offset, offset + span)
        offset += span
    return spans, names


def plot_ghm_paf(
    paf: pd.DataFrame,
    out_path: str | Path,
    *,
    genome1_name: str = "Genome 1",
    genome2_name: str = "Genome 2",
    identity_bounds: tuple[float, float] = (0.9, 0.7),
    linewidth: float = 0.8,
    dpi: int = 300,
    max_labels: int = 60,
    axis_order: str = "length",
) -> Path:
    """Render a bare-genome GHM from PAF alignments as a PNG segment plot.

    The layout follows the gene-order GHM (genome 1 = query = y axis,
    top-down; genome 2 = target = x axis; grid lines at sequence
    boundaries, labels at midpoints) but the axes are base-pair
    proportional and every alignment is a line segment — anti-diagonal
    for ``-`` strand. Segments are coloured by identity: red above the
    upper bound, gray below the lower one, blue between. ``axis_order``
    picks the sequence order (``_sequence_axis``).
    """
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.collections import LineCollection
    except ImportError as error:  # pragma: no cover - dependency guarded
        raise RuntimeError(
            "GHM plotting requires matplotlib (pip install matplotlib)"
        ) from error

    qspans, qnames = _sequence_axis(
        paf.groupby("qname", sort=False)["qlen"].max().to_dict(), axis_order
    )
    tspans, tnames = _sequence_axis(
        paf.groupby("tname", sort=False)["tlen"].max().to_dict(), axis_order
    )

    hi, lo = identity_bounds
    px_per_unit = 10.0 * dpi  # the figure is a fixed 10x10 inches
    seg_lengths: list[float] = []
    segments: dict[str, list] = {_COLOR_RED: [], _COLOR_BLUE: [], _COLOR_GRAY: []}
    centres: dict[str, list] = {_COLOR_RED: [], _COLOR_BLUE: [], _COLOR_GRAY: []}
    for row in paf.itertuples():
        q0, q1 = qspans[row.qname]
        t0, t1 = tspans[row.tname]
        q_lo = q0 + (row.qstart / row.qlen) * (q1 - q0)
        q_hi = q0 + (row.qend / row.qlen) * (q1 - q0)
        t_lo = t0 + (row.tstart / row.tlen) * (t1 - t0)
        t_hi = t0 + (row.tend / row.tlen) * (t1 - t0)
        color = (
            _COLOR_RED
            if row.identity >= hi
            else (_COLOR_BLUE if row.identity >= lo else _COLOR_GRAY)
        )
        segments[color].append(
            [(t_lo, q_hi), (t_hi, q_lo)]
            if row.strand == "-"
            else [(t_lo, q_lo), (t_hi, q_hi)]
        )
        centres[color].append(((t_lo + t_hi) / 2, (q_lo + q_hi) / 2))
        seg_lengths.append(
            hypot((t_hi - t_lo) * px_per_unit, (q_hi - q_lo) * px_per_unit)
        )

    # A whole-genome axis makes short alignments sub-pixel: when the
    # median segment cannot span a single pixel the segment plot would
    # come out empty, so fall back to alignment centres as points
    # (same identity colours).
    point_mode = statistics.median(seg_lengths) < 1.0
    if point_mode:
        logger.warning(
            "median alignment spans %.0f bp — below one pixel on this "
            "axis; rendering alignment centres as points instead of "
            "segments",
            statistics.median(paf["alen"]),
        )

    fig, ax = plt.subplots(figsize=(10.0, 10.0))
    for boundary in [qspans[n][1] for n in qnames[:-1]]:
        ax.axhline(y=boundary, alpha=0.8, color="black", lw=0.5)
    for boundary in [tspans[n][1] for n in tnames[:-1]]:
        ax.axvline(x=boundary, alpha=0.8, color="black", lw=0.5)
    if len(qnames) <= max_labels:
        ax.set_yticks([(qspans[n][0] + qspans[n][1]) / 2 for n in qnames])
        ax.set_yticklabels(qnames, fontsize=13)
    if len(tnames) <= max_labels:
        ax.set_xticks([(tspans[n][0] + tspans[n][1]) / 2 for n in tnames])
        ax.set_xticklabels(tnames, fontsize=13, rotation=90)
    ax.xaxis.set_ticks_position("none")
    ax.yaxis.set_ticks_position("none")
    ax.set_ylabel(genome1_name, fontsize=15, weight="bold", style="italic", labelpad=14)
    ax.set_xlabel(genome2_name, fontsize=15, weight="bold", style="italic", labelpad=14)

    if point_mode:
        for color in (_COLOR_GRAY, _COLOR_BLUE, _COLOR_RED):
            if centres[color]:
                xs, ys = zip(*centres[color])
                ax.scatter(xs, ys, s=6, c=color, alpha=0.6, linewidths=0)
    else:
        for color in (_COLOR_GRAY, _COLOR_BLUE, _COLOR_RED):
            if segments[color]:
                ax.add_collection(
                    LineCollection(
                        segments[color], colors=color, alpha=0.6, linewidths=linewidth
                    )
                )

    ax.set_xlim(0, 1)
    ax.set_ylim(1, 0)  # first sequence of genome 1 at the top
    ax.tick_params(
        axis="both", which="both", bottom=False, top=False, left=False, right=False
    )
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    logger.info("Wrote %s.", out_path)
    return out_path


def plot_ghm(
    bed1: pd.DataFrame,
    bed2: pd.DataFrame,
    blast: pd.DataFrame,
    out_path: str | Path,
    *,
    multiple: int = 1,
    repeat_number: int = 20,
    score: int = 100,
    evalue: float = 1e-5,
    genome1_name: str = "Genome 1",
    genome2_name: str = "Genome 2",
    coll_file: str | Path | None = None,
    ks_file: str | Path | None = None,
    ks_col: str = "ks_NG86",
    ks_range: tuple[float, float] | None = None,
    blast_reverse: bool = False,
    markersize: float = 0.5,
    dpi: int = 300,
    max_labels: int = 60,
    axis_order: str = "input",
) -> Path:
    """Render the Gene Homology Matrix of two genomes as a PNG dot plot.

    Layout and coloring follow WGDI's dotplot (genome 1 on the y axis,
    drawn top-down; genome 2 on the x axis). When ``coll_file`` is given,
    the collinear anchors of the .coll file are overdrawn in black —
    or, with ``ks_file`` (a WGDI ``-ks`` table), coloured by their
    block's median Ks like WGDI's blockks (``-bk``): ``ks_range`` then
    fixes the colormap window and blocks whose median falls outside it
    are not drawn.
    """
    try:
        import matplotlib
        from matplotlib import colors as mcolors

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as error:  # pragma: no cover - dependency guarded
        raise RuntimeError(
            "GHM plotting requires matplotlib (pip install matplotlib)"
        ) from error

    graded = grade_hits(blast, multiple, repeat_number, score, evalue, blast_reverse)
    loc1, lens1 = gene_locations(bed1, axis_order)
    loc2, lens2 = gene_locations(bed2, axis_order)
    graded = graded[graded["gene1"].isin(loc1.index)]
    graded = graded[graded["gene2"].isin(loc2.index)]
    if graded.empty:
        raise RuntimeError(
            "no graded hits left after filtering: check the score/evalue "
            "thresholds and that the blast ids match the gene models"
        )
    graded = graded.assign(
        loc1=graded["gene1"].map(loc1), loc2=graded["gene2"].map(loc2)
    )

    total1, total2 = float(lens1.sum()), float(lens2.sum())
    step1, step2 = 1.0 / total1, 1.0 / total2
    fig, ax = plt.subplots(figsize=(10.0, 10.0 * total1 / total2))

    # frame: chromosome borders and labels (genome 1 = y, top-down)
    for boundary in lens1.cumsum()[:-1] * step1:
        ax.axhline(y=boundary, alpha=0.8, color="black", lw=0.5)
    for boundary in lens2.cumsum()[:-1] * step2:
        ax.axvline(x=boundary, alpha=0.8, color="black", lw=0.5)
    if len(lens1) <= max_labels:
        ax.set_yticks(lens1.cumsum() * step1 - 0.5 * lens1 * step1)
        ax.set_yticklabels(lens1.index, fontsize=13)
    if len(lens2) <= max_labels:
        ax.set_xticks(lens2.cumsum() * step2 - 0.5 * lens2 * step2)
        ax.set_xticklabels(lens2.index, fontsize=13, rotation=90)
    ax.xaxis.set_ticks_position("none")
    ax.yaxis.set_ticks_position("none")
    # genome names as axis labels: matplotlib places them outside the
    # chromosome tick labels automatically (genome 1 = y axis, genome 2
    # = x axis)
    ax.set_ylabel(genome1_name, fontsize=15, weight="bold", style="italic", labelpad=14)
    ax.set_xlabel(genome2_name, fontsize=15, weight="bold", style="italic", labelpad=14)

    for color in (_COLOR_GRAY, _COLOR_BLUE, _COLOR_RED):
        part = graded[graded["color"] == color]
        ax.scatter(
            part["loc2"],
            part["loc1"],
            s=markersize,
            c=color,
            alpha=0.5,
            edgecolors=None,
            linewidths=0,
            marker="o",
        )
    if coll_file is not None and ks_file is None:
        anchors = read_coll_anchors(coll_file)
        coll_hits = graded[
            [(g1, g2) in anchors for g1, g2 in zip(graded["gene1"], graded["gene2"])]
        ]
        ax.scatter(
            coll_hits["loc2"],
            coll_hits["loc1"],
            s=markersize * 2,
            c="black",
            alpha=0.9,
            edgecolors=None,
            linewidths=0,
            marker="o",
        )
        logger.info("Overdrew %d collinear anchors.", len(coll_hits))
    elif coll_file is not None:
        # WGDI blockks (-bk) style: every block's anchors coloured by the
        # block's median Ks; blocks outside ks_range are skipped, blocks
        # without Ks values keep the plain black overlay.
        from pancake.coll.blockinfo import (
            block_ks_medians,
            read_coll_block_anchors,
            read_ks_table,
        )

        blocks = read_coll_block_anchors(coll_file)
        medians = block_ks_medians(blocks, read_ks_table(ks_file, ks_col))
        if ks_range is not None:
            lo, hi = ks_range
        elif medians:
            lo, hi = min(medians.values()), max(medians.values())
        else:
            lo, hi = 0.0, 1.0
        norm = mcolors.Normalize(vmin=lo, vmax=hi)
        cmap = plt.get_cmap("jet")
        black_x: list[float] = []
        black_y: list[float] = []
        ks_x: list[float] = []
        ks_y: list[float] = []
        ks_c: list[float] = []
        for number, pairs in blocks.items():
            median = medians.get(number)
            if median is not None and not lo <= median <= hi:
                continue
            target = (ks_x, ks_y) if median is not None else (black_x, black_y)
            for gene1, gene2 in pairs:
                if gene1 in loc1.index and gene2 in loc2.index:
                    target[0].append(loc2[gene2])
                    target[1].append(loc1[gene1])
                    if median is not None:
                        ks_c.append(median)
        if black_x:
            ax.scatter(
                black_x,
                black_y,
                s=markersize * 2,
                c="black",
                alpha=0.9,
                edgecolors=None,
                linewidths=0,
                marker="o",
            )
        if ks_x:
            scatter = ax.scatter(
                ks_x,
                ks_y,
                s=markersize * 2,
                c=ks_c,
                cmap=cmap,
                norm=norm,
                alpha=0.9,
                edgecolors=None,
                linewidths=0,
                marker="o",
            )
            fig.colorbar(scatter, ax=ax, shrink=0.6, label=ks_col)
        logger.info(
            "Overdrew %d Ks-coloured and %d plain anchors.", len(ks_x), len(black_x)
        )

    ax.set_xlim(0, 1)
    ax.set_ylim(1, 0)  # first chromosome of genome 1 at the top
    ax.tick_params(
        axis="both", which="both", bottom=False, top=False, left=False, right=False
    )
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    logger.info("Wrote %s.", out_path)
    return out_path
