#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Render multi-panel summary figure for the Deakin et al. (2013) marsupial
ancestral karyotype benchmark (PNG + SVG).
"""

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

MARSUPIAL_NODES = [
    "Marsupialia",
    "Ameridelphia",
    "Australidelphia",
    "Eometatheria",
    "Dasyuridae",
    "Diprotodontia",
    "Theria",
]


def _load(name: str) -> dict:
    return json.loads((RESULTS / name).read_text(encoding="utf-8"))


def main() -> int:
    FIGURES.mkdir(parents=True, exist_ok=True)
    oq = _load("eval_k8_orthquota_contiguous_clsb_span_rec.json")
    dn = _load("eval_k8_density_contiguous_clsb_span_rec.json")
    oq_nospan = _load("eval_k8_orthquota_contiguous_clsb_nospan.json")
    oq_noclsb = _load("eval_k8_orthquota_contiguous_noclsb.json")
    oq_msu = _load("eval_k8_orthquota_legacy_msu.json")
    dn_msu = _load("eval_k8_density_legacy_msu.json")
    p3 = _load("eval_paper3_k8_orthquota_contiguous_clsb_span_rec.json")

    fig, axes = plt.subplots(2, 2, figsize=(15, 11), dpi=180)
    fig.patch.set_facecolor("white")

    # Panel A: Cross-configuration Marsupialia multi-dimensional comparison
    ax = axes[0, 0]
    configs = [
        ("k8_oq\nCLSB+span+rec", oq),
        ("k8_oq\nno-span", oq_nospan),
        ("k8_oq\nno-CLSB", oq_noclsb),
        ("k8_oq\nlegacy_msu", oq_msu),
        ("k8_dn\nCLSB+span+rec", dn),
        ("k8_dn\nlegacy_msu", dn_msu),
        ("paper3\n(3 mars)", p3),
    ]
    x = np.arange(len(configs))
    w = 0.20
    ext_pur = [c["nodes"]["Marsupialia"]["extant_purity"]["weighted_block_marsupial_chr_purity"] * 100 for _, c in configs]
    m_pur = [c["nodes"]["Marsupialia"]["whole_genome_ancestral_M"]["car_purity_vs_M1_MX"] * 100 for _, c in configs]
    m_coh = [c["nodes"]["Marsupialia"]["whole_genome_ancestral_M"]["ancestral_M_cohesion_in_car"] * 100 for _, c in configs]
    fish_coh = [c["nodes"]["Marsupialia"]["fish_evaluation"]["fish_segment_cohesion_in_car"] * 100 for _, c in configs]

    ax.bar(x - 1.5 * w, ext_pur, w, label="Extant chr purity", color="#2B6CB0")
    ax.bar(x - 0.5 * w, m_pur, w, label="CAR purity vs M1–MX", color="#2F855A")
    ax.bar(x + 0.5 * w, m_coh, w, label="M1–MX cohesion", color="#D69E2E")
    ax.bar(x + 1.5 * w, fish_coh, w, label="FISH C1–C19 cohesion", color="#C53030")
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for lbl, _ in configs], fontsize=8)
    ax.set_ylim(0, 112)
    ax.set_ylabel("Percentage (%)")
    ax.set_title("A. Marsupialia Ancestral Reconstruction Across Configs", fontweight="bold", loc="left")
    ax.grid(axis="y", alpha=0.3)
    ax.legend(fontsize=7.5, loc="lower left", ncol=2, frameon=True)
    for i, (_, c) in enumerate(configs):
        ncar = c["nodes"]["Marsupialia"]["n_car"]
        ax.text(i, 103, f"CAR={ncar}", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#2D3748")

    # Panel B: Per-ancestral-chromosome (M1-M6, MX) cohesion & CAR breakdown
    ax = axes[0, 1]
    anc_ms = ["M1", "M2", "M3", "M4", "M5", "M6", "MX"]
    oq_m = oq["nodes"]["Marsupialia"]["whole_genome_ancestral_M"]["by_ancestral_M"]
    dn_m = dn["nodes"]["Marsupialia"]["whole_genome_ancestral_M"]["by_ancestral_M"]
    x2 = np.arange(len(anc_ms))
    w2 = 0.35
    oq_vals = [oq_m.get(m, {}).get("cohesion", 0) * 100 for m in anc_ms]
    dn_vals = [dn_m.get(m, {}).get("cohesion", 0) * 100 for m in anc_ms]
    bars1 = ax.bar(x2 - w2 / 2, oq_vals, w2, label="k8_orthquota (CLSB+span+rec)", color="#3182CE")
    bars2 = ax.bar(x2 + w2 / 2, dn_vals, w2, label="k8_density d=0.5 (CLSB+span+rec)", color="#38A169")
    for b, m in zip(bars1, anc_ms):
        nc = oq_m.get(m, {}).get("n_cars", 0)
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 1.5, f"{nc}c", ha="center", va="bottom", fontsize=7.5, color="#2B6CB0")
    for b, m in zip(bars2, anc_ms):
        nc = dn_m.get(m, {}).get("n_cars", 0)
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 1.5, f"{nc}c", ha="center", va="bottom", fontsize=7.5, color="#276749")
    ax.set_xticks(x2)
    ax.set_xticklabels([f"{m}\n({['C1-6','C7-9','C10-12','C13-14','C15-16','C17-18','C19'][i]})" for i, m in enumerate(anc_ms)], fontsize=8.5)
    ax.set_ylim(0, 115)
    ax.set_ylabel("Dominant-CAR Cohesion (%)")
    ax.set_title("B. Per-Ancestral-Chromosome Cohesion (2n=14 M1–MX; #CARs)", fontweight="bold", loc="left")
    ax.grid(axis="y", alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")

    # Panel C: Per-node signed & unsigned certified adjacency recall + CAR counts
    ax = axes[1, 0]
    nodes_present = [n for n in MARSUPIAL_NODES if n in oq["nodes"]]
    x3 = np.arange(len(nodes_present))
    oq_s = [
        (oq["nodes"][n]["certified_block_adjacency"]["signed_recall"] or 0) * 100
        if isinstance(oq["nodes"][n]["certified_block_adjacency"]["signed_recall"], (int, float))
        else 0
        for n in nodes_present
    ]
    dn_s = [
        (dn["nodes"][n]["certified_block_adjacency"]["signed_recall"] or 0) * 100
        if isinstance(dn["nodes"][n]["certified_block_adjacency"]["signed_recall"], (int, float))
        else 0
        for n in nodes_present
    ]
    oq_u = [
        (oq["nodes"][n]["certified_block_adjacency"]["unsigned_recall"] or 0) * 100
        if isinstance(oq["nodes"][n]["certified_block_adjacency"]["unsigned_recall"], (int, float))
        else 0
        for n in nodes_present
    ]
    ax.plot(x3, oq_s, "o-", color="#2B6CB0", lw=2, label="k8_orthquota signed recall")
    ax.plot(x3, oq_u, "s--", color="#63B3ED", lw=1.8, label="k8_orthquota unsigned recall")
    ax.plot(x3, dn_s, "^-", color="#2F855A", lw=2, label="k8_density signed recall")
    for i, n in enumerate(nodes_present):
        c_oq = oq["nodes"][n]["n_car"]
        c_dn = dn["nodes"][n]["n_car"]
        p_n = oq["nodes"][n]["paper_n_chr"]
        ax.text(i, max(oq_s[i], dn_s[i], oq_u[i]) + 2.5, f"{c_oq}/{c_dn}\n(p={p_n})", ha="center", va="bottom", fontsize=7, color="#4A5568")
    ax.set_xticks(x3)
    ax.set_xticklabels(nodes_present, rotation=22, ha="right", fontsize=8.5)
    ax.set_ylim(0, 118)
    ax.set_ylabel("Certified Adjacency Recall (%)")
    ax.set_title("C. Per-Node Certified Block Adjacency Recall (CAR oq/dn vs paper)", fontweight="bold", loc="left")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="lower left")

    # Panel D: 12 Deakin 2013 ancestral inter-segment joins status + per-species purity
    ax = axes[1, 1]
    sp_data = oq["nodes"]["Marsupialia"]["extant_purity"]["by_species"]
    dn_sp = dn["nodes"]["Marsupialia"]["extant_purity"]["by_species"]
    sp_order = [
        ("Monodelphis_domestica", "Mdo (2n=18)"),
        ("Gracilinanus_agilis", "Gag (2n=14)"),
        ("Dromiciops_gliroides", "Dgl (2n=14)"),
        ("Sarcophilus_harrisii", "Sha (2n=14)"),
        ("Sminthopsis_crassicaudata", "Scr (2n=14)"),
        ("Notamacropus_eugenii", "Meu (2n=16)"),
        ("Trichosurus_vulpecula", "Tvu (2n=20)"),
    ]
    y4 = np.arange(len(sp_order))
    oq_p = [sp_data.get(s, {}).get("weighted_chr_purity", 0) * 100 for s, _ in sp_order]
    dn_p = [dn_sp.get(s, {}).get("weighted_chr_purity", 0) * 100 for s, _ in sp_order]
    ax.barh(y4 - 0.18, oq_p, 0.34, label="k8_orthquota", color="#3182CE")
    ax.barh(y4 + 0.18, dn_p, 0.34, label="k8_density (d=0.5)", color="#38A169")
    for i, (s, _) in enumerate(sp_order):
        ng = sp_data.get(s, {}).get("n_genes_in_blocks", 0)
        ax.text(oq_p[i] + 0.3, i - 0.18, f"{oq_p[i]:.1f}% ({ng:,}g)", va="center", fontsize=7.5, color="#2B6CB0")
        ng2 = dn_sp.get(s, {}).get("n_genes_in_blocks", 0)
        ax.text(dn_p[i] + 0.3, i + 0.18, f"{dn_p[i]:.1f}% ({ng2:,}g)", va="center", fontsize=7.5, color="#276749")
    ax.set_yticks(y4)
    ax.set_yticklabels([lbl for _, lbl in sp_order], fontsize=8.5)
    ax.set_xlim(75, 108)
    ax.set_xlabel("Weighted Macroblock Chromosome Purity (%)")
    ax.set_title("D. Per-Marsupial Macroblock Purity & Gene Coverage", fontweight="bold", loc="left")
    ax.grid(axis="x", alpha=0.3)
    ax.legend(fontsize=8, loc="lower left")

    fig.suptitle(
        "PANCAKE Independent Reconstruction Benchmark: Deakin et al. (2013) Ancestral Marsupial Karyotype (2n=14, C1–C19)",
        fontsize=12.5,
        fontweight="bold",
        y=0.98,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(FIGURES / "marsupial_deakin2013_summary.png", dpi=180)
    fig.savefig(FIGURES / "marsupial_deakin2013_summary.svg")
    plt.close(fig)
    print(f"Wrote {FIGURES / 'marsupial_deakin2013_summary.png'} and .svg")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
