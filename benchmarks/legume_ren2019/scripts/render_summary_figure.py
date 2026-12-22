#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Render a 4-panel quantitative benchmark summary figure for Ren et al. (2019)."""

from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BENCH = Path(__file__).resolve().parents[1]
RESULTS = BENCH / "results"
FIGURES = BENCH / "figures"

NODES = ["A8", "A7", "A6", "A5", "A4", "A3", "A2", "A1"]
PAPER_N = [9, 9, 9, 9, 10, 9, 9, 10]
S1_CERT_SEGS = [58, 27, 25, 22, 39, 38, 24, 36]


def load_eval(name: str) -> dict:
    return json.loads((RESULTS / f"{name}.json").read_text(encoding="utf-8"))


def per_species_purity(name: str) -> dict[str, tuple[float, int]]:
    rows = [
        r for r in csv.DictReader((RESULTS / f"{name}_block_purity.tsv").open(encoding="utf-8"), delimiter="\t")
        if r["node_id"] == "A8"
    ]
    num = defaultdict(int)
    den = defaultdict(int)
    for r in rows:
        bd = json.loads(r["species_chr_breakdown"])
        for sp, val in bd.items():
            frac = val.split("(")[1].rstrip(")")
            a, b = map(int, frac.split("/"))
            num[sp] += a
            den[sp] += b
    return {sp: (100.0 * num[sp] / den[sp] if den[sp] else 0.0, den[sp]) for sp in ("Pv", "Vr", "Ad", "Ai", "Mt", "Ca", "Lj", "Cc")}


def main() -> int:
    oq_nospan = load_eval("eval_k8_orthquota_contiguous_clsb_nospan")
    oq_span = load_eval("eval_k8_orthquota_contiguous_clsb_span")
    oq_rec = load_eval("eval_k8_orthquota_contiguous_clsb_span_rec")
    den_nospan = load_eval("eval_k8_density_contiguous_clsb_nospan")
    den_rec = load_eval("eval_k8_density_contiguous_clsb_span_rec")
    den_leg = load_eval("eval_k8_density_legacy_msu")

    fig, axes = plt.subplots(2, 2, figsize=(16.2, 10.4), dpi=180)
    plt.subplots_adjust(hspace=0.34, wspace=0.42, left=0.06, right=0.97, top=0.91, bottom=0.08)

    # Panel A: CAR counts across A8..A1 vs Paper & Table S1 Parsimony Segments
    ax = axes[0, 0]
    x = np.arange(len(NODES))
    ax.plot(x, S1_CERT_SEGS, "--o", color="#94a3b8", lw=1.6, ms=5, label="Table S1 parsimony segments (no closure)")
    ax.plot(x, [oq_nospan["nodes"][n]["n_car"] for n in NODES], ":s", color="#f97316", lw=1.6, ms=5, label="k8 orthquota (no-span)")
    ax.plot(x, [oq_rec["nodes"][n]["n_car"] for n in NODES], "-o", color="#2563eb", lw=2.2, ms=6, label="k8 orthquota (CLSB+span+rec)")
    ax.plot(x, [den_rec["nodes"][n]["n_car"] for n in NODES], "-^", color="#059669", lw=2.2, ms=6, label="k8 density=0.5 (CLSB+span+rec)")
    ax.plot(x, [den_leg["nodes"][n]["n_car"] for n in NODES], "-d", color="#7c3aed", lw=1.8, ms=5, label="k8 density=0.5 (legacy_msu)")
    ax.plot(x, PAPER_N, "-*", color="#dc2626", lw=2.2, ms=9, label="Ren et al. 2019 (MLGO)")
    ax.set_xticks(x)
    ax.set_xticklabels(NODES)
    ax.set_ylabel("CAR / Chromosome / Segment Count")
    ax.set_title("A. Ancestral CAR Count Across A8–A1 (vs Paper & Table S1 Backbone)", fontweight="bold", fontsize=10.5)
    ax.grid(axis="y", alpha=0.28)
    ax.legend(fontsize=7.8, loc="upper right", frameon=True)

    # Panel B: Signed Inter-Block Adjacency Recall Across A8..A1
    ax = axes[0, 1]
    w = 0.2
    y_oq_no = [100 * oq_nospan["nodes"][n]["adjacency"]["signed_recall"] for n in NODES]
    y_oq_sp = [100 * oq_span["nodes"][n]["adjacency"]["signed_recall"] for n in NODES]
    y_oq_rc = [100 * oq_rec["nodes"][n]["adjacency"]["signed_recall"] for n in NODES]
    y_dn_rc = [100 * den_rec["nodes"][n]["adjacency"]["signed_recall"] for n in NODES]
    ax.bar(x - 1.5 * w, y_oq_no, w, color="#fdba74", label="orthquota (no-span)")
    ax.bar(x - 0.5 * w, y_oq_sp, w, color="#60a5fa", label="orthquota (+span)")
    ax.bar(x + 0.5 * w, y_oq_rc, w, color="#1d4ed8", label="orthquota (+span+rec)")
    ax.bar(x + 1.5 * w, y_dn_rc, w, color="#059669", label="density=0.5 (+span+rec)")
    ax.set_xticks(x)
    ax.set_xticklabels(NODES)
    ax.set_ylim(0, 105)
    ax.set_ylabel("Signed Inter-Block Adjacency Recall (%)")
    ax.set_title("B. Parsimony-Certified Signed Adjacency Recall (Table S1)", fontweight="bold", fontsize=10.5)
    ax.grid(axis="y", alpha=0.28)
    ax.legend(fontsize=8.0, loc="lower left", frameon=True)

    # Panel C: Per-Species A8 Block Purity & Table S1 Gene Recovery (orthquota vs density)
    ax = axes[1, 0]
    sps = ["Pv", "Vr", "Ad", "Ai", "Mt", "Ca", "Lj", "Cc"]
    p_oq = per_species_purity("eval_k8_orthquota_contiguous_clsb_span_rec")
    p_dn = per_species_purity("eval_k8_density_contiguous_clsb_span_rec")
    xs = np.arange(len(sps))
    ax.bar(xs - 0.18, [p_oq[s][0] for s in sps], 0.34, color="#2563eb", alpha=0.88, label="orthquota Purity (%)")
    ax.bar(xs + 0.18, [p_dn[s][0] for s in sps], 0.34, color="#059669", alpha=0.88, label="density=0.5 Purity (%)")
    ax.set_ylim(72, 103)
    ax.set_xticks(xs)
    ax.set_xticklabels(sps)
    ax.set_ylabel("A8 Macroblock Chromosome Purity (%)")
    ax.set_title("C. Per-Species A8 Block Purity & Table S1 Gene Recovery", fontweight="bold", fontsize=10.5)
    ax.grid(axis="y", alpha=0.28)
    ax2 = ax.twinx()
    ax2.plot(xs - 0.18, [p_oq[s][1] for s in sps], "o--", color="#1e3a8a", lw=1.4, ms=5, label="orthquota S1 genes")
    ax2.plot(xs + 0.18, [p_dn[s][1] for s in sps], "^:", color="#064e3b", lw=1.4, ms=5, label="density=0.5 S1 genes")
    ax2.set_ylabel("Covered Table S1 Gene Entries in A8", color="#334155")
    ax2.set_ylim(0, 5200)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7.6, loc="lower left", frameon=True)

    # Panel D: Top 14 A8 CARs vs Phaseolus vulgaris (Pv01-Pv11) Painting Matrix (orthquota)
    ax = axes[1, 1]
    car_rows = [
        r for r in csv.DictReader((RESULTS / "eval_k8_orthquota_contiguous_clsb_span_rec_car_composition.tsv").open(encoding="utf-8"), delimiter="\t")
        if r["node_id"] == "A8"
    ]
    car_rows.sort(key=lambda r: -int(r["total_span"]))
    top_cars = car_rows[:14]
    pv_chrs = [f"Pv{i:02d}" for i in range(1, 12)]
    mat = np.zeros((len(top_cars), len(pv_chrs)), dtype=float)
    ylabels = []
    for i, r in enumerate(top_cars):
        ext = json.loads(r["extant_s1_chr_distribution"])
        pv = ext.get("Pv", {})
        tot = sum(pv.values()) or 1
        for j, pc in enumerate(pv_chrs):
            mat[i, j] = pv.get(pc, 0)
        ylabels.append(f"{r['car_id']} ({r['n_blocks']}b, {r['total_span']})")
    im = ax.imshow(mat, aspect="auto", cmap="YlGnBu")
    ax.set_xticks(np.arange(len(pv_chrs)))
    ax.set_xticklabels(pv_chrs, rotation=35, ha="right", fontsize=8.5)
    ax.set_yticks(np.arange(len(top_cars)))
    ax.set_yticklabels(ylabels, fontsize=8)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            if mat[i, j] >= 15:
                color = "white" if mat[i, j] > 280 else "#0f172a"
                ax.text(j, i, f"{int(mat[i, j])}", ha="center", va="center", fontsize=7, color=color)
    ax.set_title("D. Top-14 A8 CARs vs P. vulgaris Chromosomes (Table S1 Genes)", fontweight="bold", fontsize=10.5)
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cbar.set_label("Table S1 Genes", fontsize=8)

    fig.suptitle(
        "PANCAKE Independent Reproduction of Ren et al. (2019) Legume Ancestral Karyotype Benchmark",
        fontsize=13, fontweight="bold", y=0.97,
    )
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / "legume_ren2019_summary.png", dpi=180)
    fig.savefig(FIGURES / "legume_ren2019_summary.svg")
    plt.close(fig)
    print("Saved figures/legume_ren2019_summary.{png,svg}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
