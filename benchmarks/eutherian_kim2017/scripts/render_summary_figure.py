#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Render 4-panel summary figure for the Kim et al. (2017) eutherian benchmark."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BENCH = Path(__file__).resolve().parents[1]
RESULTS = BENCH / "results"
FIGURES = BENCH / "figures"
ANCESTORS = ("EUT", "BOR", "EUA", "SIM", "CAT", "GAP", "HUC")


def _f(v, default=0.0) -> float:
    return float(v) if isinstance(v, (int, float)) else default


def main() -> int:
    oq_rec = json.loads((RESULTS / "eval_k8_orthquota_contiguous_clsb_span_rec.json").read_text())
    dn_rec = json.loads((RESULTS / "eval_k8_density_contiguous_clsb_span_rec.json").read_text())

    configs = [
        ("OQ\n+span+rec", "eval_k8_orthquota_contiguous_clsb_span_rec.json"),
        ("OQ\n+span", "eval_k8_orthquota_contiguous_clsb_span.json"),
        ("OQ\nno-span", "eval_k8_orthquota_contiguous_clsb_nospan.json"),
        ("OQ\nno-CLSB", "eval_k8_orthquota_contiguous_noclsb.json"),
        ("OQ\nlegacy", "eval_k8_orthquota_legacy_msu.json"),
        ("DN\n+span+rec", "eval_k8_density_contiguous_clsb_span_rec.json"),
        ("DN\n+span", "eval_k8_density_contiguous_clsb_span.json"),
        ("DN\nlegacy", "eval_k8_density_legacy_msu.json"),
    ]
    loaded = [(lbl, json.loads((RESULTS / fn).read_text())) for lbl, fn in configs if (RESULTS / fn).is_file()]

    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(2, 2, figsize=(15.5, 11.0), dpi=180)
    fig.subplots_adjust(hspace=0.34, wspace=0.25)

    # Panel A: Raw RACFs vs Curated Complete Chromosomes vs PANCAKE CARs across EUT..HUC
    ax = axes[0, 0]
    x = np.arange(len(ANCESTORS))
    raw_racf = [oq_rec["nodes"][a]["raw_racf_evaluation"]["paper_raw_racf_count"] for a in ANCESTORS]
    cur_chr = [oq_rec["nodes"][a]["curated_chromosome_evaluation"]["paper_curated_non_y_count"] for a in ANCESTORS]
    oq_car = [oq_rec["nodes"][a]["n_pancake_car"] for a in ANCESTORS]
    dn_car = [dn_rec["nodes"][a]["n_pancake_car"] for a in ANCESTORS]

    ax.plot(x, cur_chr, "s--", color="#2E7D32", lw=2.0, ms=6.5, label="Paper curated complete chrs (non-Y)")
    ax.plot(x, raw_racf, "o-", color="#1565C0", lw=2.2, ms=6.5, label="Kim 2017 DESCHRAMBLER raw RACFs")
    ax.plot(x, oq_car, "^-", color="#E65100", lw=2.2, ms=6.5, label="PANCAKE k8_orthquota CARs")
    ax.plot(x, dn_car, "D-", color="#6A1B9A", lw=2.0, ms=6.0, label="PANCAKE k8_density CARs")
    for xi, v1, v2 in zip(x, oq_car, raw_racf):
        ax.annotate(str(v1), (xi, v1), textcoords="offset points", xytext=(0, 6), ha="center", fontsize=8, color="#E65100")
        ax.annotate(str(v2), (xi, v2), textcoords="offset points", xytext=(0, -12), ha="center", fontsize=8, color="#1565C0")
    ax.set_xticks(x)
    ax.set_xticklabels(ANCESTORS)
    ax.set_ylim(19.5, 44.5)
    ax.set_ylabel("Fragment / Chromosome Count")
    ax.set_title("A. Raw Fragments (RACFs/CARs) vs Curated Chromosomes")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(frameon=False, fontsize=8.0, loc="upper right", ncol=1)

    # Panel B: Multi-dimensional EUT accuracy across configurations
    ax = axes[0, 1]
    cx = np.arange(len(loaded))
    w = 0.19
    pur = [_f(d["nodes"]["EUT"]["raw_racf_evaluation"]["block_purity"]["weighted_purity"]) * 100 for _, d in loaded]
    sadj = [_f(d["nodes"]["EUT"]["adjacency"]["all_sf_adjs"]["signed_recall"]) * 100 for _, d in loaded]
    ori = [_f(d["nodes"]["EUT"]["order_and_orientation"]["orientation_concordance"]) * 100 for _, d in loaded]
    ari = [_f(d["nodes"]["EUT"]["raw_racf_evaluation"]["car_clustering"]["ari"]) * 100 for _, d in loaded]

    ax.bar(cx - 1.5 * w, pur, w, color="#1976D2", label="Block purity vs raw RACF (%)")
    ax.bar(cx - 0.5 * w, ori, w, color="#2E7D32", label="Block orientation concordance (%)")
    ax.bar(cx + 0.5 * w, sadj, w, color="#EF6C00", label="Signed SF adj recall (%)")
    ax.bar(cx + 1.5 * w, ari, w, color="#8E24AA", label="Raw-RACF CAR ARI (x100)")
    ax.set_xticks(cx)
    ax.set_xticklabels([lbl for lbl, _ in loaded], fontsize=8.0)
    ax.set_ylim(0, 122)
    ax.set_ylabel("Score (%)")
    ax.set_title("B. Multi-Dimensional EUT Structural Accuracy Across Configs")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(frameon=False, fontsize=8.0, ncol=2, loc="upper center")

    # Panel C: Per-Curated-Chromosome Recovery in EUT (EUT1..EUT20 + EUTX)
    ax = axes[1, 0]
    eut_cur = oq_rec["nodes"]["EUT"]["curated_chromosome_evaluation"]["per_curated_chr"]
    cur_order = [f"EUT{i}" for i in range(1, 21)] + ["EUTX"]
    cur_present = [c for c in cur_order if c in eut_cur]
    dom_fracs = [eut_cur[c]["dominant_car_frac"] * 100 for c in cur_present]
    n_cars = [eut_cur[c]["n_cars_ge5pct"] for c in cur_present]
    cy = np.arange(len(cur_present))
    colors = ["#2E7D32" if nc == 1 else ("#FB8C00" if nc == 2 else "#C62828") for nc in n_cars]
    ax.barh(cy, dom_fracs, color=colors, alpha=0.88)
    for yi, df, nc in zip(cy, dom_fracs, n_cars):
        ax.text(min(df + 1.2, 99), yi, f"{df:.0f}% ({nc} CAR)", va="center", fontsize=7.4)
    ax.set_yticks(cy)
    ax.set_yticklabels(cur_present, fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlim(0, 118)
    ax.set_xlabel("Dominant PANCAKE CAR Coverage of Curated EUT Chromosome (%)")
    ax.set_title("C. Curated EUT1-20+X Recovery (k8_orthquota; green=1 CAR, orange=2, red>=3)")
    ax.grid(axis="x", alpha=0.25)

    # Panel D: Branch Breakpoint Concordance (PANCAKE vs Kim 2017 Fig. 1)
    ax = axes[1, 1]
    bp = oq_rec["branch_breakpoints"]
    brs = bp["branches"]
    kx = [b["kim_fig1_ebrs"] for b in brs]
    py = [b["pancake_signed_adj_symdiff"] for b in brs]
    ax.scatter(kx, py, s=55, color="#1565C0", alpha=0.85, edgecolors="white", lw=0.6)
    offsets = {
        "EUT->BOR": (-2, 10),
        "BOR->EUA": (4, -12),
        "CAT->GAP": (6, -3),
        "GAP->PAB": (6, 4),
        "HUC->HSA": (6, 3),
        "SIM->CAT": (6, 2),
        "GAP->HUC": (-42, 6),
        "EUA->SIM": (6, 3),
        "HUC->PTR": (6, 2),
        "SIM->CJA": (-46, -12),
        "CAT->MMU": (-52, 6),
    }
    for b in brs:
        short = b["branch"].replace("Homo_sapiens", "HSA").replace("Pan_troglodytes", "PTR").replace("Pongo_abelii", "PAB").replace("Macaca_mulatta", "MMU").replace("Callithrix_jacchus", "CJA")
        dx, dy = offsets.get(short, (4, 3))
        ax.annotate(short, (b["kim_fig1_ebrs"], b["pancake_signed_adj_symdiff"]), textcoords="offset points", xytext=(dx, dy), fontsize=7.8)
    ax.set_xlim(0, 134)
    ax.set_ylim(0, 36)
    ax.set_xlabel("Kim et al. (2017) Fig. 1 Breakpoints (300 Kbp)")
    ax.set_ylabel("PANCAKE Signed Adjacency Breakpoints (symdiff)")
    sp_r = bp["spearman_kim_ebrs_vs_pancake_signed_adj_diff"]
    pe_r = bp["pearson_kim_ebrs_vs_pancake_signed_adj_diff"]
    ax.set_title(f"D. Branch Breakpoint Concordance (Spearman={sp_r}, Pearson={pe_r})")
    ax.grid(alpha=0.25)

    fig.suptitle(
        "Kim et al. (2017) Ancestral Eutherian Karyotype Benchmark (21 Genomes, 231 Pairs)",
        fontsize=12.5, fontweight="bold", y=0.98,
    )
    FIGURES.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "svg"):
        out = FIGURES / f"eutherian_kim2017_summary.{ext}"
        fig.savefig(out, bbox_inches="tight")
        print(f"Wrote {out}")
    plt.close(fig)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
