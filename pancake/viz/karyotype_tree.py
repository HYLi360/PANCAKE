#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Unrooted-style karyotype evolution tree with branch intermediate states (§2.6)."""

from __future__ import annotations

from collections.abc import Sequence
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import patches  # noqa: E402

from pancake.ancestral.multigenome_bridge import (  # noqa: E402
    MultigenomeKaryotypeResult,
    UNKNOWN_COLOR,
)
from pancake.sim.tree import TreeNode  # noqa: E402
from pancake.viz import palette  # noqa: E402
from pancake.viz._savefig import (  # noqa: E402
    DEFAULT_MAX_RASTER_DIM,
    DEFAULT_MAX_RASTER_PIXELS,
    safe_savefig,
)

COL_PITCH = 0.40
BAR_WIDTH = 0.17
ROW_HEIGHT_SINGLE = 2.75
ROW_HEIGHT_DOUBLE = 1.65
ROW_GAP = 0.28
INTERMEDIATE_SCALE = 0.84
PANEL_PAD_X = 0.34
PANEL_PAD_Y = 0.26
PANEL_GAP = 0.48
EDGE_LENGTH = 2.8
UNIT_IN = 0.26
LABEL_PAD = 0.14
LABEL_HEIGHT = 0.48
ARROW_LENGTH = 0.32
ARROW_HALF_WIDTH = 0.12
EVENT_LABEL_OFFSET = 9.0
BAR_EDGE = "#333333"
ACCENT = "#1d4f7a"
ANCESTOR_BG = "#fafafa"
ANCESTOR_EDGE = "#b0b0b0"
INTER_BG = "#f5f8fb"
INTER_EDGE = "#1d4f7a"


def _as_payload(source: MultigenomeKaryotypeResult | dict | str | Path) -> dict:
    if isinstance(source, MultigenomeKaryotypeResult):
        return source.to_json_dict()
    return source if isinstance(source, dict) else json.loads(Path(source).read_text(encoding="utf-8"))


def _build_expanded_tree(payload: dict, *, include_intermediates: bool = True) -> tuple[TreeNode, dict[tuple[str, str], str]]:
    base = TreeNode.from_newick(payload["tree_newick"]).ensure_node_names()
    branch_map = {(b["parent"], b["child"]): b for b in payload.get("branches", [])}
    edge_labels: dict[tuple[str, str], str] = {}

    def clone(node: TreeNode) -> TreeNode:
        copy = TreeNode(name=node.name, dist=node.dist)
        for child in node.children:
            branch = branch_map.get((node.name, child.name))
            inters = list(branch.get("intermediate_ids", [])) if (include_intermediates and branch) else []
            child_clone = clone(child)
            if not inters:
                copy.add_child(child_clone)
                if branch and branch.get("summary_label"):
                    edge_labels[(node.name, child.name)] = branch["summary_label"]
            else:
                cur, prev_name, applied_fus = copy, node.name, 0
                for iid in inters:
                    hop = TreeNode(name=iid, dist=0.5)
                    cur.add_child(hop)
                    idata = payload["nodes"][iid]
                    applied_fus += int(idata.get("applied_fusions") or 0)
                    if step := idata.get("step_label") or idata.get("phase", ""):
                        edge_labels[(prev_name, iid)] = step
                    cur, prev_name = hop, iid
                cur.add_child(child_clone)
                rem = []
                if branch:
                    if (rf := max(0, int(branch.get("n_fusions") or 0) - applied_fus)):
                        rem.append(f"+{rf} FUS")
                    if branch.get("n_family_losses"):
                        rem.append(f"-{branch['n_family_losses']} LOSS")
                    if branch.get("ambiguous_characters"):
                        rem.append(f"?{len(branch['ambiguous_characters'])} ambig")
                if rem:
                    edge_labels[(prev_name, child.name)] = " · ".join(rem)
        return copy

    return clone(base), edge_labels


def _rerooted(root: TreeNode, centre: str | None) -> TreeNode:
    if centre is None or centre == root.name:
        return root
    target = next((n for n in root.traverse() if n.name == centre), None)
    if target is None:
        raise ValueError(f"no node named {centre!r} in tree")
    adj: dict[int, list[TreeNode]] = {}
    for node in root.traverse():
        adj.setdefault(id(node), [])
        for ch in node.children:
            adj[id(node)].append(ch)
            adj.setdefault(id(ch), []).append(node)
    visited = {id(target)}
    new_root = TreeNode(name=target.name)
    stack = [(new_root, target)]
    while stack:
        nn, orig = stack.pop()
        for nb in adj[id(orig)]:
            if id(nb) not in visited:
                visited.add(id(nb))
                ch = TreeNode(name=nb.name, dist=nb.dist)
                nn.add_child(ch)
                stack.append((ch, nb))
    return new_root


def _text_width(text: str, fontsize: float, unit_in: float = UNIT_IN) -> float:
    return len(text) * fontsize * 0.52 / 72 / unit_in


def _panel_geometry(node_data: dict, label: str, fontsize: float) -> tuple[float, float, int, float]:
    n_chrs = max(1, len(node_data.get("chromosomes", [])))
    is_inter = node_data.get("kind") == "intermediate"
    scale = INTERMEDIATE_SCALE if is_inter else 1.0
    n_rows = 2 if n_chrs > 16 else 1
    cols = math.ceil(n_chrs / n_rows)
    row_h = (ROW_HEIGHT_DOUBLE if n_rows == 2 else ROW_HEIGHT_SINGLE) * scale
    pitch = COL_PITCH * (0.90 if is_inter else 1.0)
    bars_w = max(0, cols - 1) * pitch + BAR_WIDTH * scale
    bars_h = n_rows * row_h + (n_rows - 1) * (ROW_GAP * scale)
    pad_x = PANEL_PAD_X if node_data.get("kind") != "leaf" else 0.16
    pad_y = PANEL_PAD_Y if node_data.get("kind") != "leaf" else 0.06
    return max(bars_w + 2 * pad_x, _text_width(label, fontsize) + 0.18), bars_h + 2 * pad_y, n_rows, row_h


def _edge_normal(dx: float, dy: float) -> tuple[float, float]:
    length = math.hypot(dx, dy)
    if not length:
        return 0.0, 1.0
    nx, ny = -dy / length, dx / length
    return (-nx, -ny) if (ny < 0 or (ny == 0 and nx < 0)) else (nx, ny)


def _edge_label_alignment(nx: float, ny: float) -> tuple[str, str]:
    if abs(nx) > abs(ny):
        return ("left" if nx > 0 else "right"), "center"
    return "center", ("bottom" if ny > 0 else "top")


def _boxes_overlap(left: tuple[float, float, float, float], right: tuple[float, float, float, float], clearance: float) -> bool:
    return not (left[2] + clearance <= right[0] or right[2] + clearance <= left[0] or left[3] + clearance <= right[1] or right[3] + clearance <= left[1])


def _event_label_boxes(
    nodes: list[TreeNode],
    pos: dict[int, tuple[float, float]],
    branch_labels: dict[int, str],
    fontsize: float,
    *,
    unit_in: float = UNIT_IN,
    event_offset: float = EVENT_LABEL_OFFSET,
    fs_delta: float = 0.8,
) -> dict[int, tuple[float, float, float, float]]:
    ev_fs, pad = fontsize - fs_delta, 0.10
    height = ev_fs * 1.35 / 72 / unit_in + pad
    offset = event_offset / 72 / unit_in
    boxes: dict[int, tuple[float, float, float, float]] = {}
    for node in nodes:
        if node.is_root() or id(node) not in branch_labels:
            continue
        px, py = pos[id(node.parent)]
        cx, cy = pos[id(node)]
        nx, ny = _edge_normal(cx - px, cy - py)
        ax, ay = (px + cx) / 2 + nx * offset, (py + cy) / 2 + ny * offset
        w = _text_width(branch_labels[id(node)], ev_fs, unit_in) + pad
        ha, va = _edge_label_alignment(nx, ny)
        x0, x1 = (ax, ax + w) if ha == "left" else ((ax - w, ax) if ha == "right" else (ax - w / 2, ax + w / 2))
        y0, y1 = (ay, ay + height) if va == "bottom" else ((ay - height, ay) if va == "top" else (ay - height / 2, ay + height / 2))
        boxes[id(node)] = (x0, y0, x1, y1)
    return boxes


def _layout_radial(
    display_root: TreeNode,
    dims: dict[int, tuple[float, float]],
    branch_labels: dict[int, str] | None,
    fontsize: float,
    *,
    edge_length: float = EDGE_LENGTH,
    panel_gap: float = PANEL_GAP,
    label_pad: float = LABEL_PAD,
    label_height: float = LABEL_HEIGHT,
    start_angle: float = -math.pi * 0.25,
    unit_in: float = UNIT_IN,
    event_offset: float = EVENT_LABEL_OFFSET,
    fs_delta: float = 0.8,
    strict_events: bool = False,
) -> dict[int, tuple[float, float]]:
    counts: dict[int, int] = {}
    for node in display_root.traverse("postorder"):
        counts[id(node)] = 1 if node.is_leaf() else sum(counts[id(c)] for c in node.children)
    pos: dict[int, tuple[float, float]] = {id(display_root): (0.0, 0.0)}

    def place(node: TreeNode, start: float, end: float) -> None:
        span, cursor = end - start, start
        for ch in node.children:
            cend = cursor + span * counts[id(ch)] / counts[id(node)]
            angle = (cursor + cend) / 2
            x, y = pos[id(node)]
            pos[id(ch)] = (x + math.cos(angle) * edge_length, y + math.sin(angle) * edge_length)
            place(ch, cursor, cend)
            cursor = cend

    place(display_root, start_angle, start_angle + 2 * math.pi)
    nodes = list(display_root.traverse())
    scale = 1.0
    for i, left in enumerate(nodes):
        lx, ly = pos[id(left)]
        lw, lh = dims[id(left)]
        for right in nodes[i + 1 :]:
            rx, ry = pos[id(right)]
            rw, rh = dims[id(right)]
            dx, dy = abs(rx - lx), abs(ry - ly)
            nx = ((lw + rw) / 2 + panel_gap) / dx if dx > 1e-9 else math.inf
            ny = ((lh + rh) / 2 + label_pad + label_height + panel_gap) / dy if dy > 1e-9 else math.inf
            scale = max(scale, min(nx, ny))
    if scale > 1.0:
        pos = {k: (x * scale, y * scale) for k, (x, y) in pos.items()}
    if branch_labels:
        base = pos

        def clear(factor: float) -> bool:
            scaled = {k: (x * factor, y * factor) for k, (x, y) in base.items()}
            eboxes = _event_label_boxes(nodes, scaled, branch_labels, fontsize, unit_in=unit_in, event_offset=event_offset, fs_delta=fs_delta)
            pboxes = {id(n): (scaled[id(n)][0] - dims[id(n)][0] / 2, scaled[id(n)][1] - dims[id(n)][1] / 2, scaled[id(n)][0] + dims[id(n)][0] / 2, scaled[id(n)][1] + dims[id(n)][1] / 2 + label_pad + label_height) for n in nodes}
            vals = list(eboxes.values())
            for i, box in enumerate(vals):
                if any(_boxes_overlap(box, p, label_pad) for p in pboxes.values()) or any(_boxes_overlap(box, r, label_pad) for r in vals[i + 1 :]):
                    return False
            return True

        if not clear(1.0):
            lo, hi = 1.0, 2.0
            for _ in range(8):
                if clear(hi):
                    break
                lo, hi = hi, hi * (2.0 if strict_events else 1.8)
            else:
                if strict_events:
                    raise ValueError("event labels are too crowded to lay out")
            for _ in range(28):
                mid = (lo + hi) / 2
                if clear(mid):
                    hi = mid
                else:
                    lo = mid
            pos = {k: (x * hi, y * hi) for k, (x, y) in base.items()}
    return pos


def _rect_boundary(cx: float, cy: float, w: float, h: float, dx: float, dy: float) -> tuple[float, float]:
    steps = []
    if abs(dx) > 1e-9:
        steps.append((w / 2 + 0.06) / abs(dx))
    if dy > 1e-9:
        steps.append((h / 2 + LABEL_PAD + LABEL_HEIGHT + 0.06) / dy)
    elif dy < -1e-9:
        steps.append((h / 2 + 0.06) / (-dy))
    t = min(steps) if steps else 0.0
    return cx + dx * t, cy + dy * t


def _draw_edge_arrow(ax, x: float, y: float, dx: float, dy: float, color: str) -> None:
    length = math.hypot(dx, dy)
    if not length:
        return
    ux, uy = dx / length, dy / length
    nx, ny = -uy, ux
    tip = (x + ux * ARROW_LENGTH / 2, y + uy * ARROW_LENGTH / 2)
    bx, by = x - ux * ARROW_LENGTH / 2, y - uy * ARROW_LENGTH / 2
    ax.add_patch(patches.Polygon([tip, (bx + nx * ARROW_HALF_WIDTH, by + ny * ARROW_HALF_WIDTH), (bx - nx * ARROW_HALF_WIDTH, by - ny * ARROW_HALF_WIDTH)], closed=True, facecolor=color, edgecolor="none", zorder=3))


def _draw_node_panel(ax, cx: float, cy: float, node_data: dict, pw: float, ph: float, n_rows: int, row_h: float, key_colors: dict[str, str]) -> None:
    kind = node_data.get("kind", "leaf")
    is_inter = kind == "intermediate"
    scale = INTERMEDIATE_SCALE if is_inter else 1.0
    if kind in ("root", "internal"):
        ax.add_patch(patches.Rectangle((cx - pw / 2, cy - ph / 2), pw, ph, facecolor=ANCESTOR_BG, edgecolor=ANCESTOR_EDGE, linewidth=0.8, zorder=1))
    elif is_inter:
        ax.add_patch(patches.Rectangle((cx - pw / 2, cy - ph / 2), pw, ph, facecolor=INTER_BG, edgecolor=INTER_EDGE, linewidth=0.85, linestyle=(0, (3.5, 2.2)), zorder=1))
    chroms = node_data.get("chromosomes", [])
    if not chroms:
        return
    max_span = max((c.get("total_span", 1) for c in chroms), default=1) or 1
    cols = math.ceil(len(chroms) / n_rows)
    pitch, bar_w, row_gap = COL_PITCH * (0.90 if is_inter else 1.0), BAR_WIDTH * scale, ROW_GAP * scale
    top_y = cy + (n_rows * row_h + (n_rows - 1) * row_gap) / 2
    for idx, chrom in enumerate(chroms):
        row, col = idx // cols, idx % cols
        row_cnt = min(cols, len(chroms) - row * cols)
        col_x = cx - (row_cnt - 1) * pitch / 2 + col * pitch
        row_cy = top_y - row * (row_h + row_gap) - row_h / 2
        span = max(1, chrom.get("total_span", 1))
        bar_h = (span / max_span) * row_h
        y_top, y_bot = row_cy + bar_h / 2, row_cy - bar_h / 2
        is_acen = chrom.get("centromere_status") == "acentric_fragment"
        ax.add_patch(patches.Rectangle((col_x - bar_w / 2, y_bot), bar_w, bar_h, facecolor=UNKNOWN_COLOR, edgecolor=ACCENT if chrom.get("highlight") else BAR_EDGE, linewidth=0.85 if chrom.get("highlight") else (0.55 if is_acen else 0.25), linestyle=(0, (2.0, 1.5)) if is_acen else "solid", zorder=2))
        cen_set, cen_drawn = set(chrom.get("centromere_msus") or ()), False
        for blk in chrom.get("blocks", []):
            bs, be = max(1, int(blk["start"])), max(1, int(blk["end"]))
            be = max(bs, be)
            by_hi, by_lo = y_top - ((bs - 1) / span) * bar_h, y_top - min(1.0, be / span) * bar_h
            raw_h = by_hi - by_lo
            ax.add_patch(patches.Rectangle((col_x - bar_w / 2, by_lo), bar_w, max(0.002, raw_h), facecolor=key_colors.get(blk.get("color_key", "unknown"), UNKNOWN_COLOR), edgecolor=BAR_EDGE, linewidth=0.16 if raw_h >= 0.008 else 0.0, zorder=3))
            if not cen_drawn and blk.get("msu_id") in cen_set:
                ax.plot([col_x], [0.5 * (by_lo + by_hi)], marker="o", markersize=2.1 * scale, markerfacecolor="white", markeredgecolor="#1a1a1a", markeredgewidth=0.55, zorder=5)
                cen_drawn = True
        for side_key, y_end in (("telomere_left", y_top), ("telomere_right", y_bot)):
            if chrom.get(side_key) == "present":
                ax.plot([col_x - bar_w * 0.55, col_x + bar_w * 0.55], [y_end, y_end], color="#1a1a1a", linewidth=0.85 * scale, solid_capstyle="butt", zorder=5)
        if chrom.get("highlight"):
            ax.add_patch(patches.Rectangle((col_x - bar_w / 2, y_top + 0.04), bar_w, 0.06, facecolor=ACCENT, edgecolor="none", zorder=4))


def plot_karyotype_tree(
    source: MultigenomeKaryotypeResult | dict | str | Path,
    out: str | Path,
    *,
    root_node: str | None = None,
    include_intermediates: bool = True,
    dpi: int = 220,
    fontsize: float = 7.5,
    extra_outs: Sequence[str | Path] = (),
    max_raster_pixels: int | None = DEFAULT_MAX_RASTER_PIXELS,
    max_raster_dim: int | None = DEFAULT_MAX_RASTER_DIM,
) -> Path:
    """Render an unrooted Lysak-style karyotype evolution tree (SVG or PNG)."""
    payload = _as_payload(source)
    key_colors = dict(payload.get("key_colors", {}))
    tree, edge_labels = _build_expanded_tree(payload, include_intermediates=include_intermediates)
    orig_parents = {ch.name: n.name for n in tree.traverse() for ch in n.children}
    display_root = _rerooted(tree, root_node)
    nodes = list(display_root.traverse())
    labels, geoms, dims = {}, {}, {}
    for node in nodes:
        nd = payload["nodes"][node.name]
        n_chrs, n_mono, n_acen = nd.get("n_chromosomes", len(nd.get("chromosomes", []))), nd.get("n_monocentric"), nd.get("n_acentric_fragments")
        if nd.get("kind") == "intermediate":
            lbl = f"{nd.get('step_label') or nd.get('phase')} (n={n_chrs})"
        elif nd.get("kind") in ("root", "internal") and n_mono is not None and n_acen:
            lbl = f"{nd.get('label', node.name)} (n={n_mono}+{n_acen}f)"
        else:
            lbl = f"{nd.get('label', node.name)} (n={n_chrs})"
        labels[id(node)] = lbl
        geom = _panel_geometry(nd, lbl, fontsize)
        geoms[id(node)], dims[id(node)] = geom, (geom[0], geom[1])

    edge_dirs, branch_labels = {}, {}
    for node in nodes:
        if node.is_root():
            continue
        p, c = node.parent.name, node.name
        if orig_parents.get(c) == p:
            edge_dirs[id(node)], lbl = 1, edge_labels.get((p, c))
        else:
            edge_dirs[id(node)], lbl = -1, edge_labels.get((c, p))
        if lbl:
            branch_labels[id(node)] = lbl

    pos = _layout_radial(display_root, dims, branch_labels, fontsize)
    eboxes = _event_label_boxes(nodes, pos, branch_labels, fontsize)
    x_min = min([pos[id(n)][0] - dims[id(n)][0] / 2 for n in nodes] + [b[0] for b in eboxes.values()]) - 0.35
    x_max = max([pos[id(n)][0] + dims[id(n)][0] / 2 for n in nodes] + [b[2] for b in eboxes.values()]) + 0.35
    y_min = min([pos[id(n)][1] - dims[id(n)][1] / 2 for n in nodes] + [b[1] for b in eboxes.values()]) - 0.35
    y_max = max([pos[id(n)][1] + dims[id(n)][1] / 2 + LABEL_PAD + LABEL_HEIGHT for n in nodes] + [b[3] for b in eboxes.values()]) + 0.35

    plot_w, plot_h = (x_max - x_min) * UNIT_IN, (y_max - y_min) * UNIT_IN
    legend_in = 0.24 * max(1, math.ceil((len(key_colors) + 1) / 13)) + 0.32
    header_in, margin_in = 0.36, 0.24
    fig_w, fig_h = max(8.0, plot_w + 2 * margin_in), plot_h + legend_in + header_in
    fig = plt.figure(figsize=(fig_w, fig_h), facecolor="white")
    ax = fig.add_axes([(fig_w - plot_w) / (2 * fig_w), legend_in / fig_h, plot_w / fig_w, plot_h / fig_h])
    ax.set_xlim(x_min, x_max)
    ax.set_ylim(y_min, y_max)
    ax.set_aspect("equal", adjustable="box")
    ax.set_axis_off()
    fig.text(margin_in / fig_w, 1.0 - 0.14 / fig_h, f"PANCAKE Karyotype Evolution · {payload.get('dataset', '')}", fontsize=9.5, fontweight="bold", color="#1a1a1a", va="top")
    fig.text(1.0 - margin_in / fig_w, 1.0 - 0.15 / fig_h, f"Color frame: {payload.get('color_frame_label', '')} · Solid = Ancestor · Dashed = Intermediate (parsimonious trajectory)", fontsize=7.0, color="#555555", ha="right", va="top")

    for node in display_root.traverse("preorder"):
        if node.is_root():
            continue
        px, py = pos[id(node.parent)]
        cx, cy = pos[id(node)]
        pw, ph = dims[id(node.parent)]
        cw, ch = dims[id(node)]
        dx, dy = cx - px, cy - py
        x1, y1 = _rect_boundary(px, py, pw, ph, dx, dy)
        x2, y2 = _rect_boundary(cx, cy, cw, ch, -dx, -dy)
        is_ie = payload["nodes"][node.name].get("kind") == "intermediate" or payload["nodes"][node.parent.name].get("kind") == "intermediate"
        lc = ACCENT if is_ie else palette.TREE_LINE
        ax.plot([x1, x2], [y1, y2], color=lc, lw=0.95, linestyle="--" if is_ie else "-", zorder=1)
        mx, my = (x1 + x2) / 2, (y1 + y2) / 2
        _draw_edge_arrow(ax, mx, my, dx * edge_dirs[id(node)], dy * edge_dirs[id(node)], lc)
        if id(node) in branch_labels:
            nx, ny = _edge_normal(dx, dy)
            ha, va = _edge_label_alignment(nx, ny)
            ax.annotate(branch_labels[id(node)], xy=(mx, my), xytext=(nx * EVENT_LABEL_OFFSET, ny * EVENT_LABEL_OFFSET), textcoords="offset points", ha=ha, va=va, fontsize=fontsize - 0.8, color=ACCENT if is_ie else "#333333", zorder=5, bbox=dict(facecolor="white", edgecolor="none", pad=0.5, alpha=0.92))

    for node in display_root.traverse("preorder"):
        cx, cy = pos[id(node)]
        nd = payload["nodes"][node.name]
        pw, ph, n_rows, row_h = geoms[id(node)]
        _draw_node_panel(ax, cx, cy, nd, pw, ph, n_rows, row_h, key_colors)
        kind = nd.get("kind", "leaf")
        ax.text(cx, cy + ph / 2 + LABEL_PAD, labels[id(node)], ha="center", va="bottom", fontsize=fontsize - (0.6 if kind == "intermediate" else 0.0), fontweight="bold" if kind in ("root", "internal") else "normal", fontstyle="italic" if kind == "leaf" else "normal", color=ACCENT if kind == "intermediate" else "#1a1a1a", zorder=5, bbox=dict(facecolor="white", edgecolor="none", pad=0.4, alpha=0.88))

    handles = [patches.Patch(facecolor=c, edgecolor=BAR_EDGE, linewidth=0.4, label=k) for k, c in key_colors.items()] + [patches.Patch(facecolor=UNKNOWN_COLOR, edgecolor=BAR_EDGE, linewidth=0.4, label="unknown")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.015), ncol=min(len(handles), 13), fontsize=6.5, frameon=False, handlelength=1.1, columnspacing=0.9, handletextpad=0.35)
    out_path = Path(out)
    try:
        for target in (out_path, *(Path(p) for p in extra_outs)):
            safe_savefig(
                fig,
                target,
                dpi=dpi,
                max_raster_pixels=max_raster_pixels,
                max_raster_dim=max_raster_dim,
            )
    finally:
        plt.close(fig)
    return out_path


__all__ = ["plot_karyotype_tree"]
