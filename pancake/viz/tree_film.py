#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Karyotype film strip: a true-state snapshot at every tree node."""

from __future__ import annotations

import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib import patches  # noqa: E402

from pancake.sim.model import gene_family  # noqa: E402
from pancake.sim.tree import TreeNode  # noqa: E402
from pancake.viz import palette  # noqa: E402
from pancake.viz._savefig import (  # noqa: E402
    DEFAULT_MAX_RASTER_DIM,
    DEFAULT_MAX_RASTER_PIXELS,
    safe_savefig,
)
from pancake.viz.karyotype_tree import (  # noqa: E402
    _boxes_overlap as _boxes_overlap,
    _draw_edge_arrow,
    _edge_label_alignment,
    _edge_normal,
    _event_label_boxes as _kt_event_label_boxes,
    _layout_radial as _kt_layout_radial,
    _rerooted,
    _text_width as _kt_text_width,
)

COL_PITCH = 0.48
BAR_WIDTH = 0.16
PANEL_HEIGHT = 3.0
CEN_HALF_HEIGHT = 0.06
PANEL_GAP = 0.50
EDGE_LENGTH = 3.2
UNIT_IN = 0.22
LABEL_PAD = 0.12
LABEL_HEIGHT = 0.55
PANEL_BOX_HEIGHT = PANEL_HEIGHT + LABEL_PAD + LABEL_HEIGHT
EVENT_LABEL_OFFSET = 10.0
EVENT_ABBREVIATIONS = {"Inversion": "INV", "Fission": "FIS"}
BAR_EDGE = "#333333"


def read_node_karyotypes(path: str | Path) -> dict[str, dict[str, list[tuple[str, str]]]]:
    frame = pd.read_csv(
        path,
        sep="\t",
        names=["label", "chr", "genes"],
        dtype=str,
        keep_default_na=False,
    )
    out: dict[str, dict[str, list[tuple[str, str]]]] = {}
    for row in frame.itertuples(index=False):
        items = [
            (tok, "+") if tok in ("^", "~") else ((tok[:-1], "-") if tok.endswith("-") else (tok, "+"))
            for tok in str(row.genes).split(",") if tok
        ]
        out.setdefault(row.label, {})[row.chr] = items
    return out


def read_event_labels(path: str | Path) -> dict[str, str]:
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    labels: dict[str, list[str]] = {}
    for row in frame.itertuples(index=False):
        if row.event == "PreWGD" or str(row.position) == "Skipped":
            continue
        ev = EVENT_ABBREVIATIONS.get(str(row.event).strip(), str(row.event).strip())
        if ev == "WGD":
            lbl = "WGD"
        else:
            raw_chr = str(row.chromosomes).strip()
            chroms = "" if not raw_chr else re.sub(r"\s*,\s*", ",", raw_chr)
            lbl = f"{chroms}-{ev}" if chroms else ev
        labels.setdefault(row.node, []).append(lbl)
    return {node: ";".join(items) for node, items in labels.items()}


def _natural_key(text: str) -> list:
    return [int(p) if p.isdigit() else p for p in re.split(r"(\d+)", text)]


def _panel_width(n_chromosomes: int) -> float:
    return max(0, n_chromosomes - 1) * COL_PITCH + 3 * BAR_WIDTH


def _panel_box(node, pos, widths) -> tuple[float, float, float, float]:
    x, y = pos[id(node)]
    hw = widths[id(node)] / 2
    return (x - hw, y - PANEL_HEIGHT / 2, x + hw, y + PANEL_HEIGHT / 2 + LABEL_PAD + LABEL_HEIGHT)


def _event_label_boxes(nodes, pos, event_labels: dict[int, str], fontsize: float) -> dict[int, tuple[float, float, float, float]]:
    return _kt_event_label_boxes(nodes, pos, event_labels, fontsize, unit_in=UNIT_IN, event_offset=EVENT_LABEL_OFFSET, fs_delta=0.5)


def _layout_radial(display_root: TreeNode, widths: dict[int, float], event_labels: dict[int, str] | None = None, fontsize: float = 7.5) -> dict[int, tuple[float, float]]:
    return _kt_layout_radial(
        display_root,
        {k: (w, PANEL_HEIGHT) for k, w in widths.items()},
        event_labels,
        fontsize,
        edge_length=EDGE_LENGTH,
        panel_gap=PANEL_GAP,
        label_pad=LABEL_PAD,
        label_height=LABEL_HEIGHT,
        start_angle=0.0,
        unit_in=UNIT_IN,
        event_offset=EVENT_LABEL_OFFSET,
        fs_delta=0.5,
        strict_events=True,
    )


def _rect_boundary(cx: float, cy: float, w: float, h: float, dx: float, dy: float) -> tuple[float, float]:
    steps = ([(w / 2) / abs(dx)] if dx else []) + ([(h / 2) / abs(dy)] if dy else [])
    t = min(steps) if steps else 0.0
    return cx + dx * t, cy + dy * t


def _draw_panel(ax, cx: float, cy: float, karyo: dict[str, list[tuple[str, str]]], key_colors: dict[str, str]) -> None:
    cids = sorted(karyo, key=_natural_key)
    gene_counts = {cid: sum(name not in ("^", "~") for name, _ in karyo[cid]) for cid in cids}
    max_genes = max(gene_counts.values(), default=1) or 1
    first_col = cx - (len(cids) - 1) * COL_PITCH / 2
    for i, cid in enumerate(cids):
        total = gene_counts[cid]
        if not total:
            continue
        col_x = first_col + i * COL_PITCH
        scale = PANEL_HEIGHT / max_genes
        bar_top = cy - total * scale / 2
        blocks, cens, run_fam, run_start, seen = [], [], None, 0, 0
        for name, _ in karyo[cid]:
            if name == "^":
                if run_fam is not None:
                    blocks.append((run_fam, run_start, seen))
                    run_fam = None
                cens.append(seen)
            elif name != "~":
                fam = gene_family(name)
                if fam != run_fam:
                    if run_fam is not None:
                        blocks.append((run_fam, run_start, seen))
                    run_fam, run_start = fam, seen
                seen += 1
        if run_fam is not None:
            blocks.append((run_fam, run_start, seen))
        y_blocks = [(f, bar_top + s * scale, bar_top + e * scale) for f, s, e in blocks]
        for off in cens:
            cut = bar_top + off * scale
            opened = []
            for f, y1, y2 in y_blocks:
                if y2 <= cut - CEN_HALF_HEIGHT or y1 >= cut + CEN_HALF_HEIGHT:
                    opened.append((f, y1, y2))
                else:
                    if y1 < cut - CEN_HALF_HEIGHT:
                        opened.append((f, y1, cut - CEN_HALF_HEIGHT))
                    if y2 > cut + CEN_HALF_HEIGHT:
                        opened.append((f, cut + CEN_HALF_HEIGHT, y2))
            y_blocks = opened
        for f, y1, y2 in y_blocks:
            ax.add_patch(patches.Rectangle((col_x - BAR_WIDTH / 2, y1), BAR_WIDTH, y2 - y1, facecolor=key_colors.get(f, palette.GAP_COLOR), edgecolor=BAR_EDGE, linewidth=0.2))
        hw = BAR_WIDTH / 2
        for off in cens:
            cut = bar_top + off * scale
            for by in (cut - CEN_HALF_HEIGHT, cut + CEN_HALF_HEIGHT):
                ax.add_patch(patches.Polygon([(col_x - hw, by), (col_x + hw, by), (col_x, cut)], closed=True, facecolor="black", edgecolor="none", zorder=3))


def plot_tree_film(
    tree_newick: str,
    node_karyotypes_path: str | Path,
    out: str | Path,
    events_path: str | Path | None = None,
    root_node: str | None = None,
    *,
    dpi: int = 200,
    fontsize: float = 7.5,
    max_raster_pixels: int | None = DEFAULT_MAX_RASTER_PIXELS,
    max_raster_dim: int | None = DEFAULT_MAX_RASTER_DIM,
) -> Path:
    """Render the unrooted-style tree with a true-karyogram per node."""
    karyos = read_node_karyotypes(node_karyotypes_path)
    tree = TreeNode.from_newick(tree_newick).ensure_node_names()
    if missing := [n.name for n in tree.traverse() if n.name not in karyos]:
        raise ValueError(f"no karyotype in {node_karyotypes_path} for nodes: {missing}")
    event_labels = read_event_labels(events_path) if events_path is not None else {}
    families = sorted({gene_family(nm) for chs in karyos.values() for items in chs.values() for nm, _ in items if nm not in ("^", "~")})
    key_colors = palette.assign_key_colors(families)
    orig_parents = {ch.name: n.name for n in tree.traverse() for ch in n.children}
    display_root = _rerooted(tree, root_node)
    nodes = list(display_root.traverse())
    labels = {id(n): f"{n.name} (n={len(karyos[n.name])})" for n in nodes}
    widths = {id(n): max(_panel_width(len(karyos[n.name])), _kt_text_width(labels[id(n)], fontsize, UNIT_IN)) for n in nodes}
    edge_dirs, branch_labels = {}, {}
    for n in nodes:
        if n.is_root():
            continue
        if orig_parents.get(n.name) == n.parent.name:
            edge_dirs[id(n)], ev_node = 1, n.name
        else:
            edge_dirs[id(n)], ev_node = -1, n.parent.name
        if ev_node in event_labels:
            branch_labels[id(n)] = event_labels[ev_node]
    pos = _layout_radial(display_root, widths, branch_labels, fontsize)
    eboxes = _event_label_boxes(nodes, pos, branch_labels, fontsize)
    x_min = min([pos[id(n)][0] - widths[id(n)] / 2 for n in nodes] + [b[0] for b in eboxes.values()]) - 0.2
    x_max = max([pos[id(n)][0] + widths[id(n)] / 2 for n in nodes] + [b[2] for b in eboxes.values()]) + 0.2
    y_min = min([pos[id(n)][1] - PANEL_HEIGHT / 2 for n in nodes] + [b[1] for b in eboxes.values()]) - 0.2
    y_max = max([pos[id(n)][1] + PANEL_HEIGHT / 2 + LABEL_PAD + LABEL_HEIGHT for n in nodes] + [b[3] for b in eboxes.values()]) + 0.2
    plot_w, plot_h = (x_max - x_min) * UNIT_IN, (y_max - y_min) * UNIT_IN
    legend_in = 0.22 * (-(-len(key_colors) // 12) if key_colors else 0) + 0.16
    margin_in, top_in = 0.25, 0.20
    fig_w, fig_h = plot_w + 2 * margin_in, plot_h + legend_in + top_in
    fig = plt.figure(figsize=(fig_w, fig_h))
    ax = fig.add_axes([margin_in / fig_w, legend_in / fig_h, plot_w / fig_w, plot_h / fig_h])
    ax.set_xlim(x_min, x_max)
    ax.set_ylim(y_min, y_max)
    ax.set_aspect("equal", adjustable="box")
    ax.set_axis_off()
    for n in display_root.traverse("preorder"):
        if n.is_root():
            continue
        px, py = pos[id(n.parent)]
        cx, cy = pos[id(n)]
        dx, dy = cx - px, cy - py
        x1, y1 = _rect_boundary(px, py, widths[id(n.parent)], PANEL_HEIGHT, dx, dy)
        x2, y2 = _rect_boundary(cx, cy, widths[id(n)], PANEL_HEIGHT, -dx, -dy)
        ax.plot([x1, x2], [y1, y2], color=palette.TREE_LINE, lw=0.9, zorder=1)
        mx, my = (px + cx) / 2, (py + cy) / 2
        _draw_edge_arrow(ax, mx, my, dx * edge_dirs[id(n)], dy * edge_dirs[id(n)], palette.TREE_LINE)
        if id(n) in branch_labels:
            nx, ny = _edge_normal(dx, dy)
            ha, va = _edge_label_alignment(nx, ny)
            ax.annotate(branch_labels[id(n)], xy=(mx, my), xytext=(nx * EVENT_LABEL_OFFSET, ny * EVENT_LABEL_OFFSET), textcoords="offset points", ha=ha, va=va, fontsize=fontsize - 0.5, color="#333333", zorder=4, bbox=dict(facecolor="white", edgecolor="none", pad=0.6, alpha=0.92))
    for n in display_root.traverse("preorder"):
        cx, cy = pos[id(n)]
        _draw_panel(ax, cx, cy, karyos[n.name], key_colors)
        ax.text(cx, cy + PANEL_HEIGHT / 2 + LABEL_PAD, labels[id(n)], ha="center", va="bottom", fontsize=fontsize, fontstyle="italic" if n.is_leaf() else "normal", bbox=dict(facecolor="white", edgecolor="none", pad=0.5, alpha=0.85))
    handles = [patches.Patch(facecolor=c, edgecolor=BAR_EDGE, label=f) for f, c in key_colors.items()]
    fig.legend(handles=handles, loc="lower center", ncol=min(len(handles), 12), fontsize=6, frameon=False)
    out = Path(out)
    try:
        safe_savefig(
            fig,
            out,
            dpi=dpi,
            max_raster_pixels=max_raster_pixels,
            max_raster_dim=max_raster_dim,
        )
    finally:
        plt.close(fig)
    return out
