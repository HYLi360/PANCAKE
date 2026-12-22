#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Render a 4-panel quantitative benchmark summary figure for Murat et al. (2010):
  A. NG86 Ks distributions detecting Maize recent WGD, Grass rho-WGD, and Ananas sigma/tau.
  B. Multi-config structural & evolutionary fidelity (d=0.50 protocol default vs d=0.25 rescue).
  C. AGK12 CARs (n=12) vs Murat A1-A12 protochromosomes painting matrix (4-grass d=0.25).
  D. Diploid Nested Chromosome Fusion (9/9 NCFs) ideogram on Bd01-Bd05 & Sb01-Sb02.
"""

from __future__ import annotations

import csv
import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib_pancake")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

BENCH = Path(__file__).resolve().parents[1]
RESULTS = BENCH / "results"
FIGURES = BENCH / "figures"

AGK_ORDER = [f"A{i}" for i in range(1, 13)]
AGK_COLORS = {
    "A1": "#f472b6",   # pink
    "A2": "#86efac",   # light green
    "A3": "#ef4444",   # red
    "A4": "#15803d",   # dark green
    "A5": "#8b5cf6",   # violet
    "A6": "#22c55e",   # green
    "A7": "#f97316",   # orange
    "A8": "#eab308",   # yellow
    "A9": "#fde047",   # light yellow
    "A10": "#92400e",  # brown
    "A11": "#2563eb",  # blue
    "A12": "#38bdf8",  # light blue
}


def load_json(name: str) -> dict:
    return json.loads((RESULTS / name).read_text(encoding="utf-8"))


def main() -> int:
    ks = load_json("ks_wgd_summary.json")
    eval_4g_oq50 = load_json("eval_4grass_k8_orthquota_contiguous_clsb_span_rec.json")
    eval_4g_dn50 = load_json("eval_4grass_k8_density_contiguous_clsb_span_rec.json")
    eval_5p_oq50 = load_json("eval_5poales_k8_orthquota_contiguous_clsb_span_rec.json")
    eval_4g_oq25 = load_json("eval_4grass_k8_orthquota_d0p25_contiguous_clsb_span_rec.json")
    eval_5p_oq25 = load_json("eval_5poales_k8_orthquota_d0p25_contiguous_clsb_span_rec.json")
    eval_4g_leg25 = load_json("eval_4grass_k8_orthquota_d0p25_legacy_msu.json")

    fig, axes = plt.subplots(2, 2, figsize=(18.2, 11.4), dpi=180)
    plt.subplots_adjust(hspace=0.34, wspace=0.44, left=0.10, right=0.97, top=0.91, bottom=0.07)

    # Panel A: NG86 Ks WGD detection (Maize recent WGD, Grass rho-WGD, Ananas non-rho control)
    ax = axes[0, 0]
    bins = np.arange(0.025, 3.0, 0.05)
    series = [
        ("Zea_mays__Zea_mays", "Zea mays self (maize WGD 0.225 + ρ 0.925)", "#dc2626", "-", 2.2),
        ("Oryza_sativa__Oryza_sativa", "Oryza sativa self (grass ρ 0.825 + A11-A12 BGC)", "#2563eb", "-", 2.0),
        ("Sorghum_bicolor__Sorghum_bicolor", "Sorghum bicolor self (grass ρ 0.875)", "#059669", "--", 1.8),
        ("Brachypodium_distachyon__Brachypodium_distachyon", "Brachypodium self (grass ρ 0.825)", "#7c3aed", "-.", 1.6),
        ("Ananas_comosus__Ananas_comosus", "Ananas comosus self (σ/τ 1.13–1.68, no ρ)", "#64748b", ":", 1.9),
    ]
    for key, label, color, ls, lw in series:
        hist = ks["pairs"].get(key, {}).get("anchor_ks", {}).get("histogram_bin0p05")
        if not hist:
            continue
        arr = np.array(hist, dtype=float)
        norm = arr / max(1.0, arr[1:].sum()) * 100.0
        ax.plot(bins[1:], norm[1:], ls=ls, color=color, lw=lw, label=label)
    ax.axvspan(0.10, 0.32, color="#fecaca", alpha=0.35, label="Maize recent WGD window")
    ax.axvspan(0.75, 1.10, color="#bfdbfe", alpha=0.30, label="Grass ρ-WGD window")
    ax.annotate(
        "Os11–Os12 BGC\n(Ks=0.104, 294 anchors)",
        xy=(0.11, 2.5), xytext=(0.45, 14.0),
        arrowprops=dict(arrowstyle="->", color="#1d4ed8", lw=1.1),
        fontsize=7.8, color="#1e3a8a", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", fc="#eff6ff", ec="#93c5fd"),
    )
    ax.set_xlim(0.05, 2.45)
    ax.set_xlabel("Synonymous Substitution Rate (Ks, NG86)")
    ax.set_ylabel("Collinear Anchor Share (% per 0.05 Ks bin)")
    ax.set_title("A. NG86 Ks Detection of Maize WGD, Grass ρ-WGD & A11–A12 BGC", fontweight="bold", fontsize=10.5)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.4, loc="upper right", frameon=True)

    # Panel B: Multi-config comparison (d=0.50 protocol default vs d=0.25 rescue)
    ax = axes[0, 1]
    configs = [
        ("4g oq\nd=0.50", eval_4g_oq50),
        ("4g dn\nd=0.50", eval_4g_dn50),
        ("5p oq\nd=0.50", eval_5p_oq50),
        ("4g oq\nd=0.25", eval_4g_oq25),
        ("5p oq\nd=0.25", eval_5p_oq25),
        ("4g leg\nd=0.25", eval_4g_leg25),
    ]
    x = np.arange(len(configs))
    w = 0.19
    y_pur = [100 * c["nodes"]["AGK12"]["purity"]["weighted_block_diploid_chr_purity"] for _, c in configs]
    y_ori = [100 * c["nodes"]["AGK12"]["adjacency"]["within_block_ori_fidelity"] for _, c in configs]
    y_ncf = [100 * c["diploid_ncf_audit"]["ncf_recovery_rate"] for _, c in configs]
    y_dcs = [100 * c["maize_dcs_audit"]["dcs_2copy_block_rate"] for _, c in configs]
    ax.bar(x - 1.5 * w, y_pur, w, color="#2563eb", label="AGK12 Block Purity (%)")
    ax.bar(x - 0.5 * w, y_ori, w, color="#0ea5e9", label="Within-Block Ori Fidelity (%)")
    ax.bar(x + 0.5 * w, y_ncf, w, color="#059669", label="Diploid NCF Recovery (/9, %)")
    ax.bar(x + 1.5 * w, y_dcs, w, color="#f97316", label="Maize 2× DCS Recovery (%)")
    for idx, (_, c) in enumerate(configs):
        nc = c["nodes"]["AGK12"]["n_car"]
        pc = c["nodes"]["Panicoideae"]["n_car"]
        ari = c["nodes"]["AGK12"]["purity"]["protochromosome_ari"]
        ax.text(idx, 102.0, f"CAR {nc}/{pc}\nARI {ari:.2f}", ha="center", va="bottom", fontsize=7.2, color="#334155")
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for lbl, _ in configs], fontsize=8.3)
    ax.set_ylim(0, 118)
    ax.set_ylabel("Score (%)")
    ax.set_title("B. Protocol Default (d=0.50) vs Divergence-Adapted (d=0.25) Trade-Off", fontweight="bold", fontsize=10.5)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=7.6, loc="lower left", frameon=True, ncol=2)

    # Panel C: All 12 AGK12 CARs vs Murat A1-A12 protochromosomes (4-grass orthquota d=0.25)
    ax = axes[1, 0]
    car_rows = [
        r for r in csv.DictReader(
            (RESULTS / "eval_4grass_k8_orthquota_d0p25_contiguous_clsb_span_rec_car_composition.tsv").open(encoding="utf-8"),
            delimiter="\t",
        )
        if r["node_id"] == "AGK12"
    ]
    # Order rows by dominant AGK12 chromosome number so diagonal is crystal clear
    car_rows.sort(key=lambda r: (int(r["dominant_agk12"][1:]) if r["dominant_agk12"].startswith("A") else 99, -int(r["total_span"])))
    mat = np.zeros((len(car_rows), len(AGK_ORDER)), dtype=float)
    ylabels = []
    for i, r in enumerate(car_rows):
        adist = json.loads(r["agk12_distribution"])
        for j, agk in enumerate(AGK_ORDER):
            mat[i, j] = adist.get(agk, 0)
        ylabels.append(f"{r['car_id']} ({r['n_blocks']}b, {r['total_span']})")
    im = ax.imshow(mat, aspect="auto", cmap="YlGnBu")
    ax.set_xticks(np.arange(len(AGK_ORDER)))
    ax.set_xticklabels(AGK_ORDER, fontsize=8.5)
    ax.set_yticks(np.arange(len(car_rows)))
    ax.set_yticklabels(ylabels, fontsize=8.0)
    vmax = float(mat.max()) if mat.size else 1.0
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            if mat[i, j] >= 15:
                col = "white" if mat[i, j] > 0.50 * vmax else "#0f172a"
                ax.text(j, i, f"{int(mat[i, j])}", ha="center", va="center", fontsize=7.0, color=col)
    ax.set_title("C. AGK12 CARs (n=12) vs Murat A1–A12 Protochromosomes (4-Grass d=0.25)", fontweight="bold", fontsize=10.5)
    cbar = fig.colorbar(im, ax=ax, fraction=0.044, pad=0.025)
    cbar.set_label("3-Subfamily RBH Genes", fontsize=8)

    # Panel D: Diploid NCF Ideogram on Bd01-Bd05 & Sb01-Sb02 (4-grass orthquota d=0.25: 9/9 NCFs!)
    ax = axes[1, 1]
    ncf = eval_4g_oq25["diploid_ncf_audit"]
    chr_list = [
        ("Bd01 (NCF#1,2)\nA3–A7–A6–A7–A3", ncf["bd_chr_agk_runs"].get("Bd01", [])),
        ("Bd02 (NCF#3)\nA1–A5–A1", ncf["bd_chr_agk_runs"].get("Bd02", [])),
        ("Bd03 (NCF#4,5)\nA2–A8–A10–A8–A2", ncf["bd_chr_agk_runs"].get("Bd03", [])),
        ("Bd04 (NCF#6,7)\nA11–A12–A9–A12", ncf["bd_chr_agk_runs"].get("Bd04", [])),
        ("Bd05 (Intact)\nA4", ncf["bd_chr_agk_runs"].get("Bd05", [])),
        ("Sb01 (NCF#8)\nA3–A10–A3", ncf["sb_chr_agk_runs"].get("Sb01", [])),
        ("Sb02 (NCF#9)\nA7–A9–A7", ncf["sb_chr_agk_runs"].get("Sb02", [])),
    ]
    for y_idx, (_label, runs) in enumerate(chr_list):
        if not runs:
            continue
        seg_w = 1.0 / len(runs)
        for s_idx, agk in enumerate(runs):
            color = AGK_COLORS.get(agk, "#cbd5e1")
            rect = mpatches.FancyBboxPatch(
                (s_idx * seg_w + 0.004, y_idx - 0.32),
                max(0.01, seg_w - 0.008),
                0.64,
                boxstyle="round,pad=0.004,rounding_size=0.01",
                facecolor=color,
                edgecolor="#1e293b",
                linewidth=0.7,
            )
            ax.add_patch(rect)
            if seg_w >= 0.075:
                txt_col = "white" if agk in {"A3", "A4", "A5", "A10", "A11"} else "#0f172a"
                ax.text(
                    (s_idx + 0.5) * seg_w, y_idx, agk,
                    ha="center", va="center", fontsize=7.6, fontweight="bold", color=txt_col,
                )
    ax.set_xlim(-0.01, 1.01)
    ax.set_ylim(-0.65, len(chr_list) - 0.25)
    ax.invert_yaxis()
    ax.set_yticks(np.arange(len(chr_list)))
    ax.set_yticklabels([lbl for lbl, _ in chr_list], fontsize=8.0)
    ax.set_xticks([])
    ax.set_title(
        f"D. PANCAKE Recovery of Diploid NCFs at d=0.25 ({ncf['n_diploid_ncfs_recovered']}/{ncf['n_diploid_ncfs_total']} NCFs, "
        f"{ncf['n_observed_transitions']}/{ncf['n_expected_transitions']} Transitions)",
        fontweight="bold", fontsize=10.5,
    )
    for spine in ("top", "right", "bottom"):
        ax.spines[spine].set_visible(False)

    fig.suptitle(
        "PANCAKE Independent Reproduction of Murat et al. (2010) Ancestral Grass Karyotype Benchmark",
        fontsize=13.5, fontweight="bold", y=0.97,
    )
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / "grass_murat2010_summary.png", dpi=180)
    fig.savefig(FIGURES / "grass_murat2010_summary.svg")
    plt.close(fig)
    print("Saved figures/grass_murat2010_summary.{png,svg}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
