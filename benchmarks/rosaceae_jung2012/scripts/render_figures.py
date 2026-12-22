#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Render Jung et al. (2012) Figure 4 and Figure 5 analogues.

Figure 4 is a left-to-right karyotype evolution diagram: the nine Rosaceae
ancestral chromosomes are segmented into CARs, and the Fragaria (n=7),
Prunus (n=8) and Malus (n=17, post-WGD) chromosomes are painted with the same
CAR colours.  Figure 5 is a concentric-circle view of the same reconstruction,
with rings coloured by the nine ancestral chromosomes.  Both figures consume
the ``karyotype_evolution.json`` written by the ancestral bridge; no
reconstruction is repeated here.
"""

from __future__ import annotations

import argparse
import colorsys
import csv
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Rectangle  # noqa: E402

REPO = Path(__file__).resolve().parents[4]
BENCH = Path(__file__).resolve().parents[1]

LABEL_MAP = {
    "Fve": lambda name: f"FC{name.removeprefix('LG')}",
    "Ppe": lambda name: f"PC{int(name.removeprefix('Pp'))}",
    "Mdo": lambda name: f"MC{name}",
}

def natural_key(text: str) -> list:
    import re

    return [int(part) if part.isdigit() else part for part in re.split(r"(\d+)", str(text))]


def car_palette(n: int) -> list[str]:
    """Distinct qualitative colours, with a deterministic golden-angle tail."""
    base = list(plt.get_cmap("tab20").colors) + list(plt.get_cmap("tab20b").colors)
    if n <= len(base):
        return [matplotlib.colors.to_hex(color) for color in base[:n]]
    out = [matplotlib.colors.to_hex(color) for color in base]
    for index in range(len(base), n):
        hue = ((index - len(base)) * 0.61803398875) % 1.0
        rgb = colorsys.hsv_to_rgb(hue, 0.62, 0.82)
        out.append(matplotlib.colors.to_hex(rgb))
    return out


def assembly_maps() -> tuple[dict, dict]:
    name = {}
    length = {}
    with (BENCH / "inputs/assembly_chromosome_map.tsv").open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            name[(row["label"], row["refseq_accession"])] = row["chr_name"]
            length[(row["label"], row["chr_name"])] = int(row["length_bp"])
    return name, length


def load_payload(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def chromosome_name(genome: str, chr_id: str, names: dict) -> str:
    return names.get((genome, chr_id), chr_id)


def sorted_chromosomes(node: dict, genome: str, names: dict) -> list[dict]:
    def key(chromosome):
        return natural_key(chromosome_name(genome, chromosome["chr_id"], names))

    return sorted(node["chromosomes"], key=key)


def genome_view(nodes: dict, genome: str) -> dict:
    matching = [
        node for node_id, node in nodes.items()
        if node_id == genome or node_id.startswith(f"{genome}__sub_")
    ]
    if not matching:
        raise ValueError(f"no reconstructed leaf for {genome}")
    return {"chromosomes": [chromosome for node in matching for chromosome in node["chromosomes"]]}


def select_top_cars(payload: dict, n: int = 24) -> tuple[dict[str, str], set[str]]:
    records = sorted(
        payload["msus"],
        key=lambda row: (-int(row["ref_columns"]), row["msu_id"]),
    )
    top = [row["msu_id"] for row in records[:n]]
    colors = car_palette(len(top))
    mapping = {msu: color for msu, color in zip(top, colors)}
    return mapping, set(top)


def msu_to_ancestral(root: dict) -> dict[str, str]:
    mapping = {}
    for index, chromosome in enumerate(root["chromosomes"], start=1):
        for msu in chromosome["msu_order"]:
            mapping.setdefault(msu, f"A{index}")
    return mapping


def draw_chromosome(
    ax,
    x: float,
    y: float,
    length: float,
    height: float,
    chromosome: dict,
    color_for_msu,
    label: str,
    *,
    label_side: str = "left",
    label_size: float = 8.0,
    edge: bool = True,
) -> None:
    total = max(1, int(chromosome.get("total_span") or 1))
    if edge:
        ax.add_patch(
            Rectangle((x, y), length, height, facecolor="white",
                      edgecolor="#222222", linewidth=0.8, zorder=2)
        )
    cursor = x
    for block in chromosome["blocks"]:
        span = max(0, int(block["end"]) - int(block["start"]) + 1)
        width = length * span / total
        if width <= 0:
            continue
        color = color_for_msu(block)
        ax.add_patch(
            Rectangle(
                (cursor, y + 0.008),
                max(width - 0.004, 0.002),
                height - 0.016,
                facecolor=color,
                edgecolor="none",
                zorder=3,
            )
        )
        cursor += width
    if label_side == "left":
        ax.text(x - 0.08, y + height / 2, label, ha="right", va="center",
                fontsize=label_size, fontweight="bold")
    elif label_side == "right":
        ax.text(x + length + 0.08, y + height / 2, label, ha="left", va="center",
                fontsize=label_size, fontweight="bold")
    else:
        ax.text(x + length / 2, y + height + 0.035, label, ha="center", va="bottom",
                fontsize=label_size, fontweight="bold")


def car_color_for(car_colors: dict[str, str], msu: str) -> str:
    return car_colors.get(msu, "#d9d9d9")


def draw_figure4(payload: dict, summary: dict, out_prefix: Path) -> Path:
    names, _ = assembly_maps()
    nodes = payload["nodes"]
    root = nodes["Rosaceae"]
    car_colors, top_cars = select_top_cars(payload, 24)

    fig, ax = plt.subplots(figsize=(17.0, 14.0))
    ax.set_xlim(0, 19.5)
    ax.set_ylim(-0.9, 15.6)
    ax.axis("off")

    root_n = len(root["chromosomes"])
    ancestral_colors = car_palette(root_n)
    anc_x, anc_len, anc_h = 0.3, 3.0, 0.22
    anc_top = 13.9
    for index, chromosome in enumerate(root["chromosomes"], start=1):
        y = anc_top - index * 0.48
        draw_chromosome(
            ax, anc_x, y, anc_len, anc_h, chromosome,
            lambda block: car_color_for(car_colors, block["msu_id"]),
            f"A{index}", label_side="left", label_size=10,
        )
    ax.text(anc_x, anc_top + 0.45, f"Rosaceae ancestor (n={root_n})",
            fontsize=14, fontweight="bold")
    placed = sum(len(c["msu_order"]) for c in root["chromosomes"])
    ax.text(
        anc_x, anc_top + 0.15,
        f"{placed} placed CARs; top {len(top_cars)} by ref_columns coloured",
        fontsize=8.5, color="#555555",
    )

    # Tree skeleton and branch labels.
    trunk_x = 4.7
    anc_mid = anc_top - (root_n + 1) * 0.48 / 2 - 0.11
    spira_y = 7.2
    ax.plot([anc_x + anc_len + 0.3, trunk_x], [anc_mid, anc_mid],
            color="#333333", linewidth=1.4)
    ax.plot([trunk_x, trunk_x], [anc_mid, spira_y],
            color="#333333", linewidth=1.4)
    ax.plot([trunk_x, 7.0], [anc_mid, 12.9], color="#333333", linewidth=1.4)
    ax.plot([trunk_x, 7.0], [spira_y, 7.2], color="#333333", linewidth=1.4)
    ax.plot([trunk_x, 7.0], [spira_y, 2.0], color="#333333", linewidth=1.4)
    ax.plot([trunk_x], [spira_y], marker="o", markersize=4, color="#333333")
    ax.text(trunk_x - 0.12, (anc_mid + spira_y) / 2, "Spiraeoideae",
            fontsize=8.5, rotation=90, va="center", ha="right", color="#444444")

    branches = summary.get("branches", {})
    paper = summary.get("paper_targets", {}).get("reported_events", {})

    def branch_text(key: str, paper_key: str) -> str:
        row = branches.get(key, {})
        paper_row = paper.get(paper_key, {})
        parts = []
        if row.get("has_wgd"):
            parts.append("WGD 2x")
        parts.append(f"+{row.get('n_fusions', 0)} FUS")
        parts.append(f"-{row.get('n_fissions', 0)} FIS")
        text = "  ".join(parts)
        paper_text = []
        if paper_row.get("wgd"):
            paper_text.append("WGD")
        if "fusion_min" in paper_row:
            paper_text.append(f">={paper_row['fusion_min']} FUS")
        elif "fusion" in paper_row:
            paper_text.append(f"{paper_row['fusion']} FUS")
        if "fission_min" in paper_row:
            paper_text.append(f">={paper_row['fission_min']} FIS")
        elif "fission" in paper_row:
            paper_text.append(f"{paper_row['fission']} FIS")
        if paper_text:
            text += f"\n(paper: {' / '.join(paper_text)})"
        return text

    ax.text(3.45, 12.85, branch_text("Rosaceae->Fve", "Fragaria"),
            fontsize=7.5, color="#333333", ha="left", va="top")
    ax.text(3.45, 7.45, branch_text("Spiraeoideae->Ppe", "Prunus"),
            fontsize=7.5, color="#333333", ha="left", va="top")
    ax.text(3.45, 2.05, branch_text("Spiraeoideae->Mdo", "Malus"),
            fontsize=7.5, color="#333333", ha="left", va="top")
    ax.text(3.45, 4.65, branch_text("Rosaceae->Spiraeoideae", "Malus"),
            fontsize=7.0, color="#666666", ha="left", va="top")

    # Fragaria (n=7).
    fve_chroms = sorted_chromosomes(nodes["Fve"], "Fve", names)
    x0, length, h = 7.0, 4.8, 0.22
    top = 13.4
    for chromosome in fve_chroms:
        y = top - fve_chroms.index(chromosome) * 0.55
        draw_chromosome(
            ax, x0, y, length, h, chromosome,
            lambda block: car_color_for(car_colors, block["msu_id"]),
            LABEL_MAP["Fve"](chromosome_name("Fve", chromosome["chr_id"], names)),
            label_side="left", label_size=9,
        )
    ax.text(x0, top + 0.30, "Fragaria (n=7)", fontsize=11, fontweight="bold",
            color="#2ca02c")

    # Prunus (n=8).
    ppe_chroms = sorted_chromosomes(nodes["Ppe"], "Ppe", names)
    top = 8.2
    for index, chromosome in enumerate(ppe_chroms):
        y = top - index * 0.52
        draw_chromosome(
            ax, x0, y, length, h, chromosome,
            lambda block: car_color_for(car_colors, block["msu_id"]),
            LABEL_MAP["Ppe"](chromosome_name("Ppe", chromosome["chr_id"], names)),
            label_side="left", label_size=9,
        )
    ax.text(x0, top + 0.30, "Prunus (n=8)", fontsize=11, fontweight="bold",
            color="#9467bd")

    # Malus (n=17), two columns.
    mdo_chroms = sorted_chromosomes(genome_view(nodes, "Mdo"), "Mdo", names)
    left, right = mdo_chroms[:9], mdo_chroms[9:]
    for column, (chroms, x, side) in enumerate(
        ((left, 7.0, "left"), (right, 12.3, "right"))
    ):
        top = 3.6
        for index, chromosome in enumerate(chroms):
            y = top - index * 0.40
            draw_chromosome(
                ax, x, y, 3.8, 0.19, chromosome,
                lambda block: car_color_for(car_colors, block["msu_id"]),
                LABEL_MAP["Mdo"](chromosome_name("Mdo", chromosome["chr_id"], names)),
                label_side=side, label_size=7.5,
            )
    ax.text(7.0, 3.95, "Malus (n=17, post-WGD; two homoeologous blocks)",
            fontsize=10.5, fontweight="bold", color="#d62728")

    # Legend.
    legend_x = 0.4
    legend_y = -0.75
    ax.add_patch(Rectangle((legend_x, legend_y), 4.0, 0.62, facecolor="white",
                           edgecolor="#555555", linewidth=0.8))
    ax.add_patch(FancyArrowPatch((legend_x + 0.15, legend_y + 0.44),
                                 (legend_x + 0.50, legend_y + 0.44),
                                 arrowstyle="-|>", mutation_scale=12,
                                 color="#d62728", linewidth=1.6))
    ax.text(legend_x + 0.58, legend_y + 0.44, "fusion", va="center", fontsize=8)
    ax.add_patch(FancyArrowPatch((legend_x + 0.15, legend_y + 0.22),
                                 (legend_x + 0.50, legend_y + 0.22),
                                 arrowstyle="-|>", mutation_scale=12,
                                 color="#d62728", linewidth=1.6))
    ax.text(legend_x + 0.58, legend_y + 0.22, "fission", va="center", fontsize=8)
    ax.add_patch(FancyArrowPatch((legend_x + 0.15, legend_y + 0.05),
                                 (legend_x + 0.50, legend_y + 0.18),
                                 arrowstyle="-|>", mutation_scale=10,
                                 color="#2ca02c", linewidth=1.2,
                                 connectionstyle="arc3,rad=0.5"))
    ax.text(legend_x + 0.58, legend_y + 0.05, "intrachromosomal", va="center",
            fontsize=8)
    ax.text(legend_x + 4.15, legend_y + 0.30,
            "Colours are CAR identities (top 24 by ref_columns); grey = other CARs.",
            fontsize=8, va="center")

    # Ancestral chromosome key.
    strip_x = 14.6
    strip_y = 14.6
    ax.text(strip_x, strip_y + 0.30, "Ancestral chromosome key", fontsize=8)
    for index in range(root_n):
        row, column = divmod(index, 10)
        x = strip_x + column * 0.32
        y = strip_y - row * 0.42
        ax.add_patch(Rectangle((x, y), 0.30, 0.18,
                               facecolor=ancestral_colors[index], edgecolor="none"))
        ax.text(x + 0.15, y - 0.12, f"A{index + 1}",
                ha="center", va="top", fontsize=6.5)

    fig.suptitle(
        f"Figure 4 analogue - Rosaceae karyotype evolution (recovered n={root_n}; "
        f"paper: {summary['paper_n']} chromosomes built from top 24 of {summary['paper_cars']} CARs)",
        fontsize=13.5, y=0.985,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    out = out_prefix.with_suffix(".png")
    fig.savefig(out, dpi=220)
    fig.savefig(out_prefix.with_suffix(".svg"))
    fig.savefig(out_prefix.with_suffix(".pdf"))
    plt.close(fig)
    return out


def draw_figure5(payload: dict, summary: dict, out_prefix: Path) -> Path:
    names, _ = assembly_maps()
    nodes = payload["nodes"]
    root = nodes["Rosaceae"]
    root_n = len(root["chromosomes"])
    ancestral_colors = car_palette(root_n)
    msu_anc = msu_to_ancestral(root)
    anc_index = {f"A{i}": i - 1 for i in range(1, root_n + 1)}

    fig = plt.figure(figsize=(10.5, 10.5))
    ax = fig.add_axes([0.02, 0.02, 0.96, 0.90], projection="polar")
    ax.set_theta_offset(np.pi / 2)
    ax.set_theta_direction(-1)
    ax.set_axis_off()
    ax.set_rlim(0, 2.05)

    # Innermost disk: reconstructed ancestral CARs.
    for index in range(root_n):
        theta = 2 * np.pi * index / root_n
        ax.bar(theta, 0.62, width=2 * np.pi / root_n * 0.94, bottom=0.02,
               color=ancestral_colors[index], edgecolor="white", linewidth=1.2)
        ax.text(theta + np.pi / root_n, 0.72, f"A{index + 1}", ha="center", va="center",
                fontsize=8.5, fontweight="bold")
    fig.text(0.5, 0.50, f"Rosaceae\nn={root_n}", ha="center", va="center", fontsize=12,
             fontweight="bold")

    rings = (
        ("Ppe", 0.86, 0.15, "Prunus n=8"),
        ("Mdo", 1.24, 0.15, "Malus n=17"),
        ("Fve", 1.62, 0.15, "Fragaria n=7"),
    )
    ring_labels = {
        "Ppe": (0.0, 1.02),
        "Mdo": (2.1, 1.40),
        "Fve": (4.2, 1.78),
    }
    for genome, radius, height, label in rings:
        node = genome_view(nodes, genome)
        chroms = sorted_chromosomes(node, genome, names)
        total_span = sum(max(1, int(c["total_span"])) for c in chroms)
        gap = 0.035
        available = 2 * np.pi - gap * len(chroms)
        theta = 0.0
        for chromosome in chroms:
            width = available * max(1, int(chromosome["total_span"])) / total_span
            ax.bar(theta + width / 2, height, width=width, bottom=radius,
                   color="#e8e8e8", edgecolor="white", linewidth=0.4)
            total = max(1, int(chromosome["total_span"]))
            cursor = theta
            for block in chromosome["blocks"]:
                span = max(0, int(block["end"]) - int(block["start"]) + 1)
                seg = width * span / total
                if seg <= 0:
                    continue
                anc = msu_anc.get(block["msu_id"], "unknown")
                color = (
                    ancestral_colors[anc_index[anc]]
                    if anc in anc_index
                    else "#bdbdbd"
                )
                ax.bar(cursor + seg / 2, height, width=seg, bottom=radius,
                       color=color, edgecolor="none")
                cursor += seg
            mid = theta + width / 2
            name = chromosome_name(genome, chromosome["chr_id"], names)
            ax.text(mid, radius + height + 0.035,
                    LABEL_MAP[genome](name).replace("FC", "").replace("PC", "").replace("MC", ""),
                    ha="center", va="center", fontsize=4.8, color="#444444")
            theta += width + gap
        angle, text_radius = ring_labels[genome]
        ax.text(angle, text_radius, label, ha="center", va="center",
                fontsize=8.5, fontweight="bold", color="#222222",
                bbox=dict(boxstyle="round,pad=0.22", facecolor="white",
                          edgecolor="none", alpha=0.85))

    fig.suptitle(
        "Figure 5 analogue - concentric Rosaceae genomes "
        f"(inner n={root_n}; rings: Prunus 8, Malus 17, Fragaria 7)",
        fontsize=11.5, y=0.975,
    )
    out = out_prefix.with_suffix(".png")
    fig.savefig(out, dpi=220)
    fig.savefig(out_prefix.with_suffix(".svg"))
    fig.savefig(out_prefix.with_suffix(".pdf"))
    plt.close(fig)
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--summary", type=Path, default=None)
    parser.add_argument("--ancestral", type=Path, default=None)
    parser.add_argument("--out", type=Path, default=None)
    args = parser.parse_args(argv)
    summary_path = args.summary or (BENCH / "results" / args.tag / "summary.json")
    ancestral = (
        args.ancestral
        or (BENCH / "results" / args.tag / "ancestral/karyotype_evolution.json")
    )
    out = args.out or (BENCH / "figures" / args.tag)
    out.mkdir(parents=True, exist_ok=True)
    payload = load_payload(ancestral)
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    fig4 = draw_figure4(payload, summary, out / "figure4_analogue")
    fig5 = draw_figure5(payload, summary, out / "figure5_analogue")
    print(json.dumps({"figure4": str(fig4), "figure5": str(fig5)}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
