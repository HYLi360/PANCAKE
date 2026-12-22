#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Karyotype painting ideogram (the visual companion of ``karyotype``).

Reads the reports of a ``karyotype`` run and renders one track stack
per centre chromosome: each painted genome gets a track where every
painted axis gene is a tick above (plus) or below (minus) the track
centre in that genome's colour, the optional ``self_block`` column adds
a grey paralog-class track, and the consensus segments are drawn as
thick bars above/below their track. Fragmented assemblies show up at a
glance: their ticks scatter across many centre chromosomes, and random
scaffold orientation shows as ticks on both sides of the centre line.

Pure read-and-render: only the ``.paint.tsv`` (and optionally the
``.consensus.tsv``) of a finished karyotype run are consumed.
"""

from __future__ import annotations

import logging
from pathlib import Path

from pancake.coll.io import read_table

logger = logging.getLogger(__name__)

_BASE_COLUMNS = {"chr", "order", "gene_id", "self_block"}
# Text columns of the two reports; order / gene counts stay numeric.
_PAINT_LABELS = ("chr", "gene_id", "self_block")
_CONSENSUS_LABELS = ("segment", "center_chr", "orientation", "genomes")
_PALETTE = (
    "#d62728",  # red
    "#1f77b4",  # blue
    "#2ca02c",  # green
    "#ff7f0e",  # orange
    "#9467bd",  # purple
    "#8c564b",  # brown
    "#e377c2",  # pink
    "#17becf",  # cyan
)
_SELF_COLOR = "#7f7f7f"
_CONSENSUS_COLOR = "#4b0082"


def _read_paint(paint_path: str | Path):
    """Paint frame + ordered genome labels + whether self blocks exist."""
    paint = read_table(paint_path, _PAINT_LABELS, dtype=str)
    labels = [c for c in paint.columns if c not in _BASE_COLUMNS]
    if not labels:
        raise RuntimeError(f"no genome columns in {paint_path}")
    paint["order"] = paint["order"].astype(int)
    return paint, labels, "self_block" in paint.columns


def plot_karyotype(
    paint_path: str | Path,
    consensus_path: str | Path | None,
    out: str | Path,
    *,
    min_genes: int = 1,
    dpi: int = 300,
    figwidth: float = 12.0,
) -> Path:
    """Render the karyotype painting ideogram to *out*.

    ``min_genes`` drops centre chromosomes shorter than that many genes
    (organelle stubs with no painting disappear). Returns the output
    path. Track order: per chromosome, one track per genome in
    ``.paint.tsv`` column order, then the self-block track, then the
    consensus track.
    """
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.collections import LineCollection
    except ImportError as error:  # pragma: no cover - dependency present
        raise RuntimeError(
            "karyoplot requires matplotlib (pip install matplotlib)"
        ) from error

    paint, labels, has_self = _read_paint(paint_path)
    consensus = (
        read_table(consensus_path, _CONSENSUS_LABELS)
        if consensus_path is not None
        else None
    )

    chromosomes = [
        (chr_v, int(sub["order"].max()))
        for chr_v, sub in paint.groupby("chr", sort=False)
    ]
    chromosomes = [(c, n) for c, n in chromosomes if n >= min_genes]
    if not chromosomes:
        raise RuntimeError(
            f"no centre chromosome with >= {min_genes} genes in {paint_path}"
        )
    x_max = max(n for _c, n in chromosomes)

    gap = 1.2
    # y centres, top to bottom
    bands: dict[str, dict[str, float]] = {}
    y = 0.0
    for chr_v, _n in chromosomes:
        centres: dict[str, float] = {}
        for label in labels:
            centres[label] = y
            y -= 1.0
        if has_self:
            centres["self"] = y
            y -= 1.0
        if consensus is not None:
            centres["consensus"] = y
            y -= 1.0
        bands[chr_v] = centres
        y -= gap
    y_min = y + gap - 0.6

    figheight = max(2.5, 0.32 * (-y_min) + 1.2)
    fig, ax = plt.subplots(figsize=(figwidth, figheight))

    for chr_v, n_genes in chromosomes:
        centres = bands[chr_v]
        band_top = max(centres.values()) + 0.5
        band_bottom = min(centres.values()) - 0.5
        # chromosome baseline and label
        ax.plot(
            [1, n_genes],
            [band_bottom - 0.25, band_bottom - 0.25],
            color="#bbbbbb",
            lw=1.2,
            solid_capstyle="butt",
        )
        ax.text(
            -0.012 * x_max,
            (band_top + band_bottom) / 2,
            chr_v,
            ha="right",
            va="center",
            fontsize=5,
        )
        sub = paint[paint["chr"] == chr_v]
        for label in labels:
            y_c = centres[label]
            ticks = []
            for order_v, cell in zip(sub["order"], sub[label]):
                if isinstance(cell, str) and cell:
                    orient = cell.rsplit(":", 2)[1]
                    tip = y_c + 0.38 if orient == "+" else y_c - 0.38
                    ticks.append([(order_v, y_c), (order_v, tip)])
            color = _PALETTE[labels.index(label) % len(_PALETTE)]
            ax.plot([1, n_genes], [y_c, y_c], color="#e0e0e0", lw=0.4, zorder=1)
            if ticks:
                ax.add_collection(
                    LineCollection(ticks, colors=color, linewidths=0.5, zorder=2)
                )
            ax.text(
                x_max * 1.008,
                y_c,
                label,
                ha="left",
                va="center",
                fontsize=4,
                color=color,
            )
        if has_self:
            y_c = centres["self"]
            ticks = [
                [(order_v, y_c - 0.3), (order_v, y_c + 0.3)]
                for order_v, cell in zip(sub["order"], sub["self_block"])
                if isinstance(cell, str) and cell
            ]
            ax.plot([1, n_genes], [y_c, y_c], color="#e0e0e0", lw=0.4, zorder=1)
            if ticks:
                ax.add_collection(
                    LineCollection(ticks, colors=_SELF_COLOR, linewidths=0.5, zorder=2)
                )
            ax.text(
                x_max * 1.008,
                y_c,
                "self",
                ha="left",
                va="center",
                fontsize=4,
                color=_SELF_COLOR,
            )
        if consensus is not None:
            y_c = centres["consensus"]
            bars = [
                [
                    (
                        int(row.start_order),
                        y_c + (0.22 if row.orientation == "+" else -0.22),
                    ),
                    (
                        int(row.end_order),
                        y_c + (0.22 if row.orientation == "+" else -0.22),
                    ),
                ]
                for row in consensus.itertuples(index=False)
                if str(row.center_chr) == chr_v
            ]
            ax.plot([1, n_genes], [y_c, y_c], color="#e0e0e0", lw=0.4, zorder=1)
            if bars:
                ax.add_collection(
                    LineCollection(
                        bars,
                        colors=_CONSENSUS_COLOR,
                        linewidths=1.6,
                        zorder=3,
                        capstyle="butt",
                    )
                )
            ax.text(
                x_max * 1.008,
                y_c,
                "consensus",
                ha="left",
                va="center",
                fontsize=4,
                color=_CONSENSUS_COLOR,
            )

    ax.set_xlim(-0.16 * x_max, x_max * 1.12)
    ax.set_ylim(y_min, 0.6)
    ax.set_xlabel("gene order along the centre chromosome", fontsize=7)
    ax.tick_params(axis="x", labelsize=6)
    ax.set_yticks([])
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()

    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=dpi)
    plt.close(fig)
    logger.info("karyoplot: wrote %s (%d chromosomes)", out, len(chromosomes))
    return out
