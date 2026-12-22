#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Render 4-panel publication-grade diagnostic summary figure for the
Damas et al. (2022) 34-genome mammalian ancestral karyotype benchmark.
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

HUMAN_NODES = ["aMAM", "aTHE", "aEUT", "aBOR", "aEUA", "aEUC", "aPMT", "aPRT"]
NODE_MYA = [177, 159, 106, 97, 90, 82, 76, 7]


def load_json(name: str) -> dict | None:
    p = RESULTS / name
    return json.loads(p.read_text(encoding="utf-8")) if p.is_file() else None


def main() -> int:
    oq = load_json("eval_full_k8_orthquota_contiguous_clsb_span_rec.json")
    dn = load_json("eval_full_k8_density_contiguous_clsb_span_rec.json")
    if oq is None:
        raise SystemExit("Missing primary evaluation JSON")

    FIGURES.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.size": 9,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(2, 2, figsize=(14.5, 10.2), dpi=180)
    fig.suptitle(
        "PANCAKE Independent Reconstruction Benchmark — Damas et al. (2022) Mammalian Phylogeny (34 Genomes, 177 Mya)",
        fontsize=12.5,
        fontweight="bold",
        y=0.985,
    )

    # Panel A: Deep evolutionary trajectory across 8 human-lineage ancestors
    ax = axes[0, 0]
    xs = np.arange(len(HUMAN_NODES))
    blk_pur = [oq["nodes"][n]["purity"]["weighted_block_anc_chr_purity"] * 100 for n in HUMAN_NODES]
    car_pur = [oq["nodes"][n]["purity"]["weighted_car_anc_chr_purity"] * 100 for n in HUMAN_NODES]
    wracf_srec = [(oq["nodes"][n]["adjacency"]["signed_recall_within_racf"] or 0) * 100 for n in HUMAN_NODES]
    all_urec = [(oq["nodes"][n]["adjacency"]["unsigned_recall_all"] or 0) * 100 for n in HUMAN_NODES]
    ari_chr = [oq["nodes"][n]["purity"]["anc_chr_ari"] * 100 for n in HUMAN_NODES]

    ax.plot(xs, blk_pur, "o-", lw=2.2, color="#1f77b4", label="Block purity vs curated chr (%)")
    ax.plot(xs, car_pur, "s-", lw=2.2, color="#2ca02c", label="CAR purity vs curated chr (%)")
    ax.plot(xs, wracf_srec, "^-", lw=2.0, color="#d62728", label="Signed adj recall within RACF (%)")
    ax.plot(xs, all_urec, "v--", lw=1.8, color="#ff7f0e", label="Unsigned adj recall all chr (%)")
    ax.plot(xs, ari_chr, "D:", lw=1.8, color="#9467bd", label="CAR vs curated chr ARI (×100)")
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{n}\n({m} Ma)" for n, m in zip(HUMAN_NODES, NODE_MYA)], fontsize=8)
    ax.set_ylim(0, 108)
    ax.set_ylabel("Percentage / Score (×100)")
    ax.set_title("A. Accuracy Across 177 Mya Mammalian Depth (34 Genomes, k8 orthquota)")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="lower right", fontsize=7.5, frameon=True)

    # Panel B: Multi-config comparison at aMAM & aEUT
    ax = axes[0, 1]
    configs = [
        ("oq\nCLSB+span+rec", "eval_full_k8_orthquota_contiguous_clsb_span_rec.json"),
        ("oq\nCLSB+span", "eval_full_k8_orthquota_contiguous_clsb_span.json"),
        ("oq\nno-span", "eval_full_k8_orthquota_contiguous_clsb_nospan.json"),
        ("oq\nno-CLSB", "eval_full_k8_orthquota_contiguous_noclsb.json"),
        ("oq\nlegacy", "eval_full_k8_orthquota_legacy_msu.json"),
        ("dn\nCLSB+span+rec", "eval_full_k8_density_contiguous_clsb_span_rec.json"),
        ("chr25\noq+rec", "eval_n24_chr_k8_orthquota_contiguous_clsb_span_rec.json"),
    ]
    labels_b, amam_pur, aeut_ari, aeut_srec, hsa_ret = [], [], [], [], []
    for lbl, fname in configs:
        d = load_json(fname)
        if d is None:
            continue
        labels_b.append(lbl)
        amam_pur.append(d["nodes"]["aMAM"]["purity"]["weighted_car_anc_chr_purity"] * 100)
        aeut_ari.append(d["nodes"]["aEUT"]["purity"]["anc_chr_ari"] * 100)
        sr = d["nodes"]["aEUT"]["adjacency"]["signed_recall_within_racf"]
        if sr is None:
            sr = d["nodes"]["aEUT"]["adjacency"]["unsigned_recall_within_racf"]
        aeut_srec.append((sr or 0) * 100)
        hsa_ret.append(d["model_overview"]["hsa_gene_retention"]["in_aMAM_rate"] * 100)

    xb = np.arange(len(labels_b))
    w = 0.2
    ax.bar(xb - 1.5 * w, amam_pur, w, color="#2ca02c", label="aMAM CAR purity (%)")
    ax.bar(xb - 0.5 * w, aeut_ari, w, color="#9467bd", label="aEUT ARI (×100)")
    ax.bar(xb + 0.5 * w, aeut_srec, w, color="#d62728", label="aEUT wRACF adj rec (%)")
    ax.bar(xb + 1.5 * w, hsa_ret, w, color="#1f77b4", label="HSA gene retention (%)")
    ax.set_xticks(xb)
    ax.set_xticklabels(labels_b, fontsize=7.8)
    ax.set_ylim(0, 122)
    ax.set_ylabel("Percentage / Score (×100)")
    ax.set_title("B. Multi-Configuration & Ablation Comparison (aMAM & aEUT)")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="upper right", fontsize=7.3, ncol=2, frameon=True)

    # Panel C: Scaling behavior (n=8 -> 16 -> 25 chr-only -> 34 full)
    ax = axes[1, 0]
    scale_files = [
        ("n=8\n(36 pairs)", "eval_n8_k8_orthquota_contiguous_clsb_span_rec.json"),
        ("n=16\n(136 pairs)", "eval_n16_k8_orthquota_contiguous_clsb_span_rec.json"),
        ("n=25 chr\n(325 pairs)", "eval_n24_chr_k8_orthquota_contiguous_clsb_span_rec.json"),
        ("n=34 full\n(595 pairs)", "eval_full_k8_orthquota_contiguous_clsb_span_rec.json"),
    ]
    s_lbl, s_time, s_rss, s_ret = [], [], [], []
    for lbl, fname in scale_files:
        d = load_json(fname)
        if d is None:
            continue
        perf = d.get("multigenome_perf", {})
        s_lbl.append(lbl)
        s_time.append(perf.get("total_seconds", 0.0))
        s_rss.append(perf.get("peak_rss_mb", 0.0) / 1024.0)
        s_ret.append(d["model_overview"]["hsa_gene_retention"]["in_aMAM_rate"] * 100)

    if s_lbl:
        xc = np.arange(len(s_lbl))
        ax2 = ax.twinx()
        l1 = ax.plot(xc, s_time, "o-", lw=2.2, color="#d62728", label="Multigenome runtime (s)")
        l2 = ax2.plot(xc, s_rss, "s--", lw=2.2, color="#1f77b4", label="Peak RSS (GiB)")
        l3 = ax2.plot(xc, [r / 10.0 for r in s_ret], "^:", lw=1.8, color="#2ca02c", label="HSA retention (×10%)")
        ax.set_xticks(xc)
        ax.set_xticklabels(s_lbl, fontsize=8.5)
        ax.set_ylabel("Multigenome Wall Time (seconds)", color="#d62728")
        ax2.set_ylabel("Peak RSS (GiB) / Retention (×10%)", color="#1f77b4")
        ax2.set_ylim(0, 8.8)
        ax.set_title("C. Multigenome Scaling Behavior (8 → 34 Vertebrate Genomes)")
        ax.grid(axis="y", alpha=0.25)
        lines = l1 + l2 + l3
        ax.legend(lines, [l.get_label() for l in lines], loc="center left", fontsize=7.8, frameon=True)

    # Panel D: Evolutionary rearrangement rate concordance vs Damas 2022 Table S6
    ax = axes[1, 1]
    br_data = oq.get("branch_rate_concordance", {})
    h_br = [b for b in br_data.get("human_lineage", {}).get("branches", []) if b.get("pancake_struct_events") is not None]
    c_br = [b for b in br_data.get("cattle_lineage", {}).get("branches", []) if b.get("pancake_struct_events") is not None]
    if h_br:
        ax.scatter(
            [b["paper_ebrs"] for b in h_br],
            [b["pancake_struct_events"] for b in h_br],
            s=55, color="#1f77b4", alpha=0.85,
            label=f"Human lineage (ρ={br_data['human_lineage'].get('spearman_ebr_vs_struct_events')})",
        )
        for b in h_br:
            short = b["branch"].replace("Homo_sapiens", "HSA")
            ax.annotate(short, (b["paper_ebrs"], b["pancake_struct_events"]), fontsize=6.8, xytext=(3, 3), textcoords="offset points", color="#1f77b4")
    if c_br:
        ax.scatter(
            [b["paper_ebrs"] for b in c_br],
            [b["pancake_struct_events"] for b in c_br],
            s=55, marker="s", color="#d62728", alpha=0.85,
            label=f"Cattle lineage (ρ={br_data['cattle_lineage'].get('spearman_ebr_vs_struct_events')})",
        )
        for b in c_br:
            if b["paper_ebrs"] >= 20 or b["branch"] == "aEUT->aBOR":
                short = b["branch"].replace("Bos_taurus", "BTA")
                ax.annotate(short, (b["paper_ebrs"], b["pancake_struct_events"]), fontsize=6.8, xytext=(3, -8), textcoords="offset points", color="#d62728")
    ax.set_xlabel("Damas 2022 Table S6 Branch EBRs (count)")
    ax.set_ylabel("PANCAKE Structural Rearrangement Events (count)")
    ax.set_title("D. Branch Rearrangement Concordance (Human & Cattle Lineages)")
    ax.grid(alpha=0.25)
    ax.legend(loc="upper left", fontsize=8, frameon=True)

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(FIGURES / "mammal_damas2022_summary.png", dpi=180)
    fig.savefig(FIGURES / "mammal_damas2022_summary.svg")
    plt.close(fig)
    print(f"Saved {FIGURES / 'mammal_damas2022_summary.png'} and .svg")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
