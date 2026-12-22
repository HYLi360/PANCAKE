#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Render 4-panel diagnostic summary figure for the Damas et al. (2018) avian benchmark."""

from __future__ import annotations

import csv
import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib_pancake")

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

BENCH = Path(__file__).resolve().parents[1]
RESULTS = BENCH / "results"
FIGURES = BENCH / "figures"


def _load(name: str) -> dict:
    return json.loads((RESULTS / name).read_text(encoding="utf-8"))


def _read_tsv(name: str) -> list[dict[str, str]]:
    with (RESULTS / name).open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main() -> int:
    FIGURES.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.size": 9,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(2, 2, figsize=(14.5, 10.5), dpi=180)
    fig.subplots_adjust(hspace=0.36, wspace=0.26)

    # ------------------------------------------------------------------
    # Panel A: Microchromosome retention vs min_block_columns (120/60/30/15) & scale (k8/k4)
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    sweep_specs = [
        ("k8 m=120\n(default)", "eval_full_k8_oq_m120_rec.json"),
        ("k8 m=60", "eval_full_k8_oq_m60_rec.json"),
        ("k8 m=30", "eval_full_k8_oq_m30_rec.json"),
        ("k8 m=15", "eval_full_k8_oq_m15_rec.json"),
        ("k4 m=30", "eval_full_k4_oq_m30_rec.json"),
        ("k4 m=15", "eval_full_k4_oq_m15_rec.json"),
        ("k8 dens\nm=30", "eval_full_k8_dn_m30_rec.json"),
    ]
    x = np.arange(len(sweep_specs))
    w = 0.20
    tiers = [
        ("macro", "Macro (AVI1–9, Z; n=10)", "#1f5a8a"),
        ("micro_damas", "Damas Micro (4A, 10–28; n=18)", "#e07a24"),
        ("ultra_micro_damas", "Ultra-Micro (21–28; n=7)", "#c0392b"),
        ("micro_vgp", "VGP-New Micro (16, 25, 29–37; n=11)", "#7d3c98"),
    ]
    for idx, (tk, lbl, col) in enumerate(tiers):
        vals = []
        for _, jf in sweep_specs:
            d = _load(jf)
            t = d["nodes"]["AVI"]["tiers"][tk]
            vals.append(100.0 * t["chr_recovery_rate"])
        bars = ax.bar(x + (idx - 1.5) * w, vals, width=w, label=lbl, color=col, alpha=0.92)
        for b, v in zip(bars, vals):
            if v > 0:
                ax.text(b.get_x() + b.get_width() / 2, v + 1.5, f"{v:.0f}", ha="center", va="bottom", fontsize=6.5)
    ax.set_xticks(x)
    ax.set_xticklabels([s[0] for s in sweep_specs], fontsize=8)
    ax.set_ylabel("AVI Chromosomes Recovered (%)")
    ax.set_ylim(0, 128)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_title("A. Macro vs Microchromosome Recovery Across Thresholds")
    ax.legend(frameon=False, fontsize=7.5, loc="upper left", ncol=2)
    ax.grid(axis="y", linestyle="--", alpha=0.35)

    # ------------------------------------------------------------------
    # Panel B: Per-chromosome gene survival (m=120 default vs m=30 vs chrom-only m=30)
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    rows_m120 = {r["avi_chr"]: r for r in _read_tsv("eval_full_k8_oq_m120_rec_chr_retention.tsv") if r["node_id"] == "AVI"}
    rows_m30 = {r["avi_chr"]: r for r in _read_tsv("eval_full_k8_oq_m30_rec_chr_retention.tsv") if r["node_id"] == "AVI"}
    rows_chr30 = {r["avi_chr"]: r for r in _read_tsv("eval_chrom_k8_oq_m30_rec_chr_retention.tsv") if r["node_id"] == "AVI"}

    chr_order = [
        "1", "2", "3", "4", "5", "6", "7", "8", "9", "Z",
        "4A", "10", "11", "12", "13", "14", "15", "17", "18", "19", "20",
        "21", "22", "23", "24", "26", "27", "28",
        "25", "29", "30", "31", "34", "35", "36",
    ]
    chr_order = [c for c in chr_order if c in rows_m30]
    mat = np.zeros((3, len(chr_order)))
    for j, c in enumerate(chr_order):
        mat[0, j] = 100.0 * float(rows_m120[c]["node_survival"])
        mat[1, j] = 100.0 * float(rows_m30[c]["node_survival"])
        mat[2, j] = 100.0 * float(rows_chr30[c]["node_survival"]) if c in rows_chr30 else 0.0

    im = ax.imshow(mat, aspect="auto", cmap="YlGnBu", vmin=0, vmax=100)
    ax.set_yticks([0, 1, 2])
    ax.set_yticklabels(["Full 20\nm=120 (def)", "Full 20\nm=30", "Chrom-12\nm=30"], fontsize=8)
    ax.set_xticks(range(len(chr_order)))
    ax.set_xticklabels(chr_order, rotation=90, fontsize=6.8)
    ax.axvline(9.5, color="#e74c3c", linewidth=1.2, linestyle="--")
    ax.axvline(20.5, color="#e74c3c", linewidth=1.0, linestyle=":")
    ax.axvline(27.5, color="#8e44ad", linewidth=1.2, linestyle="--")
    ax.text(4.5, -0.62, "Macro", ha="center", va="bottom", fontsize=7.5, color="#1f5a8a", fontweight="bold")
    ax.text(15.0, -0.62, "Mid-Micro", ha="center", va="bottom", fontsize=7.5, color="#d35400", fontweight="bold")
    ax.text(24.0, -0.62, "Ultra", ha="center", va="bottom", fontsize=7.5, color="#c0392b", fontweight="bold")
    ax.text(31.0, -0.62, "VGP", ha="center", va="bottom", fontsize=7.5, color="#7d3c98", fontweight="bold")
    cbar = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
    cbar.set_label("AVI Placed Orthologs (%)", fontsize=8)
    ax.set_title("B. Per-Chromosome AVI Ortholog Survival (Macro → VGP Micro)", pad=26)

    # ------------------------------------------------------------------
    # Panel C: Fragmented-Assembly Impact & Scaffold Auto-Detect Ablation
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    ablation_specs = [
        ("Chrom-12\n(0% scaff)", "eval_chrom_k8_oq_m30_rec.json"),
        ("Full-20\nauto scaff", "eval_full_k8_oq_m30_rec.json"),
        ("Full-20\ndisabled", "eval_full_k8_oq_m30_scaff_disabled.json"),
        ("HighScaff-15\nauto (58%)", "eval_highscaff_k8_oq_m30_auto.json"),
        ("Damas-70%\nauto FAIL", "eval_damas70_k8_oq_m30_auto.json"),
        ("Damas-70%\nexplicit", "eval_damas70_k8_oq_m30_explicit.json"),
    ]
    x2 = np.arange(len(ablation_specs))
    w2 = 0.20
    metrics = [
        ("Macro Block Purity", lambda d: 100.0 * float(d["nodes"]["AVI"]["purity"]["weighted_block_chr_purity_macro"]), "#1f5a8a"),
        ("Micro Block Purity", lambda d: 100.0 * float(d["nodes"]["AVI"]["purity"]["weighted_block_chr_purity_micro"]), "#2e8b57"),
        ("AVI ARI (×100)", lambda d: 100.0 * float(d["nodes"]["AVI"]["purity"]["ari_all"]), "#8e44ad"),
        ("Signed Adj Recall", lambda d: 100.0 * float(d["nodes"]["AVI"]["adjacency"]["signed_recall"]) if isinstance(d["nodes"]["AVI"]["adjacency"]["signed_recall"], (int, float)) else 0.0, "#d35400"),
    ]
    for idx, (mlbl, fn, col) in enumerate(metrics):
        vals = [fn(_load(jf)) for _, jf in ablation_specs]
        bars = ax.bar(x2 + (idx - 1.5) * w2, vals, width=w2, label=mlbl, color=col, alpha=0.9)
        for b, v in zip(bars, vals):
            ax.text(b.get_x() + b.get_width() / 2, v + 1.2, f"{v:.1f}", ha="center", va="bottom", fontsize=6.2, rotation=90)
    ax.set_xticks(x2)
    ax.set_xticklabels([s[0] for s in ablation_specs], fontsize=7.8)
    ax.set_ylabel("Score (%)")
    ax.set_ylim(0, 118)
    ax.set_title("C. Fragmented-Assembly Impact & Scaffold-Detection Ablation (m=30)")
    ax.legend(frameon=False, fontsize=7.5, loc="lower left", ncol=2)
    ax.grid(axis="y", linestyle="--", alpha=0.35)

    # ------------------------------------------------------------------
    # Panel D: Phylogeny Trajectory (AVI -> ETF): CARs vs Damas RACFs & Signed Adjacency Recall
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    paper_t = json.loads((BENCH / "inputs/paper_targets.json").read_text(encoding="utf-8"))["table1_ancestors_jarvis_tent"]
    d_m30 = _load("eval_full_k8_oq_m30_rec.json")
    d_m120 = _load("eval_full_k8_oq_m120_rec.json")
    backbone_nodes = [n for n in ("AVI", "NEO", "NEA", "TAG", "TAE", "TEL", "EUF", "PSI", "PAE", "PAR", "PPA", "ETF") if n in d_m30["nodes"]]
    xn = np.arange(len(backbone_nodes))

    racfs = [paper_t[n]["racfs"] for n in backbone_nodes]
    curated = [paper_t[n]["curated_total_incl_Z"] for n in backbone_nodes]
    cars_m30 = [d_m30["nodes"][n]["n_car"] for n in backbone_nodes]
    cars_m120 = [d_m120["nodes"][n]["n_car"] for n in backbone_nodes]
    s_rec = [
        100.0 * float(d_m30["nodes"][n]["adjacency"]["signed_recall"])
        if isinstance(d_m30["nodes"][n]["adjacency"]["signed_recall"], (int, float))
        else np.nan
        for n in backbone_nodes
    ]

    l1, = ax.plot(xn, racfs, "s--", color="#7f8c8d", label="Damas 2018 DESCHRAMBLER RACFs", linewidth=1.6, markersize=5)
    l2, = ax.plot(xn, curated, ":", color="#2c3e50", label="Damas 2018 Curated Chrs (28–29)", linewidth=1.6)
    l3, = ax.plot(xn, cars_m30, "o-", color="#1f5a8a", label="PANCAKE Full-20 CARs (m=30)", linewidth=2.0, markersize=5.5)
    l4, = ax.plot(xn, cars_m120, "^-", color="#e67e22", label="PANCAKE Full-20 CARs (m=120 def)", linewidth=1.6, markersize=5)
    ax.set_xticks(xn)
    ax.set_xticklabels(backbone_nodes, rotation=35, fontsize=8)
    ax.set_ylabel("CAR / RACF / Chromosome Count")
    ax.set_ylim(0, max(max(racfs), max(cars_m30)) * 1.18)
    ax.grid(axis="y", linestyle="--", alpha=0.35)

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    l5, = ax2.plot(xn, s_rec, "d-", color="#27ae60", label="Signed Adjacency Recall % (m=30)", linewidth=1.8, markersize=5)
    ax2.set_ylabel("Signed Adjacency Recall (%)", color="#27ae60")
    ax2.tick_params(axis="y", labelcolor="#27ae60")
    ax2.set_ylim(0, 105)

    lines = [l1, l2, l3, l4, l5]
    ax.legend(lines, [l.get_label() for l in lines], frameon=False, fontsize=7.2, loc="upper right")
    ax.set_title("D. Ancestral Karyotype Trajectory Across Avian Phylogeny (AVI → ETF)")

    fig.suptitle(
        "PANCAKE Independent Benchmark on Damas et al. (2018) Avian Ancestral Karyotypes\n"
        "(Macro vs Microchromosomes, Threshold Sensitivity & Fragmented-Assembly Stress Test)",
        fontsize=12.5,
        fontweight="bold",
        y=0.98,
    )
    out_png = FIGURES / "avian_damas2018_summary.png"
    out_svg = FIGURES / "avian_damas2018_summary.svg"
    fig.savefig(out_png, bbox_inches="tight")
    fig.savefig(out_svg, bbox_inches="tight")
    plt.close(fig)
    print(f"Rendered {out_png} and {out_svg}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
