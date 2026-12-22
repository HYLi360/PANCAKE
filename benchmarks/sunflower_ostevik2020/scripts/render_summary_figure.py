#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Render publication-grade multi-panel summary figures for the Ostevik et al.
(2020) Sunflower Ancestral Karyotype Benchmark:

1. ``figures/sunflower_ostevik2020_summary.{png,svg}`` — 4-panel overview:
   - Panel A: Threshold stability curves (scale k & min_block_columns) on the
     6-genome real-assembly panel (A_Hel CAR count, block purity, signed adj
     recall, and H_annuus gene retention for orthology_quota vs density=0.5).
   - Panel B: Cross-threshold CAR partition stability heatmap (pairwise ARI
     across scale k, min_block_columns, filter, CLSB/spanning, legacy_msu).
   - Panel C: Per-species block purity & Ostevik 2020 9-collinear vs 8-hotspot
     translocation chromosome separation across Track 1 (real assemblies) &
     Track 2 (exact 5 Ostevik taxa).
   - Panel D: Top A_Hel CARs painted onto H_annuus chromosomes (Han01-Han17),
     highlighting the 9 stable collinear chromosomes vs 8 translocation hotspots.

2. ``figures/sunflower_ostevik5_stability.{png,svg}`` — 4-panel Track 2 summary
   for the exact 5 Ostevik 2020 taxa (ANN, ARG, NIV, PET, FAL):
   - Panel A: Scale-k & min_block_columns stability curves (A_hel CAR, purity,
     Ostevik BG signed/unsigned adjacency recall).
   - Panel B: Per-node signed & unsigned adjacency recall across A_hel,
     A_ann_arg, A_pet_niv, A_pet vs Ostevik BG/MC/AK.
   - Panel C: 17-chromosome translocation hotspot incidence matrix across
     ARG, NIV, PET, FAL (PANCAKE vs Ostevik BG).
   - Panel D: Cross-threshold CAR partition ARI heatmap for Track 2.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BENCH = Path(__file__).resolve().parents[1]
RESULTS = BENCH / "results"
FIGURES = BENCH / "figures"

HOTSPOT_NUMS = {4, 6, 7, 12, 13, 15, 16, 17}


def load_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def safe_float(val, default=0.0) -> float:
    try:
        return float(val)
    except (TypeError, ValueError):
        return default


def render_assemblies_figure(stab: dict) -> None:
    asm = stab["assemblies"]
    rows_by_tag = {r["tag"]: r for r in asm["rows"]}

    fig, axes = plt.subplots(2, 2, figsize=(16.8, 10.8), dpi=180)
    plt.subplots_adjust(hspace=0.36, wspace=0.34, left=0.06, right=0.97, top=0.91, bottom=0.08)

    # Panel A: Scale-k & min_block_columns stability curves (orthquota vs density)
    ax = axes[0, 0]
    sweep_specs = [
        ("k4", "eval_asm_k4_orthquota_clsb_span_rec", "eval_asm_k4_density_clsb_span_rec"),
        ("k6", "eval_asm_k6_orthquota_clsb_span_rec", "eval_asm_k6_density_clsb_span_rec"),
        ("k8", "eval_asm_k8_orthquota_clsb_span_rec", "eval_asm_k8_density_clsb_span_rec"),
        ("k12", "eval_asm_k12_orthquota_clsb_span_rec", "eval_asm_k12_density_clsb_span_rec"),
        ("k16", "eval_asm_k16_orthquota_clsb_span_rec", "eval_asm_k16_density_clsb_span_rec"),
        ("m50", "eval_asm_k8_orthquota_m50", "eval_asm_k8_density_m50"),
        ("m200", "eval_asm_k8_orthquota_m200", "eval_asm_k8_density_m200"),
        ("m400", "eval_asm_k8_orthquota_m400", "eval_asm_k8_density_m400"),
    ]
    labels = [s[0] for s in sweep_specs if s[1] in rows_by_tag]
    x = np.arange(len(labels))
    oq_car = [rows_by_tag[s[1]]["n_car"] for s in sweep_specs if s[1] in rows_by_tag]
    dn_car = [rows_by_tag[s[2]]["n_car"] for s in sweep_specs if s[1] in rows_by_tag and s[2] in rows_by_tag]
    oq_pur = [100.0 * safe_float(rows_by_tag[s[1]]["block_purity"]) for s in sweep_specs if s[1] in rows_by_tag]
    oq_adj = [100.0 * safe_float(rows_by_tag[s[1]]["signed_adj_recall"]) for s in sweep_specs if s[1] in rows_by_tag]
    oq_cov = [100.0 * safe_float(rows_by_tag[s[1]]["ann_gene_survival"]) for s in sweep_specs if s[1] in rows_by_tag]

    ax.plot(x, oq_pur, "-o", color="#059669", lw=2.0, ms=5.5, label="orthquota block purity (%)")
    ax.plot(x, oq_adj, "-s", color="#2563eb", lw=2.0, ms=5.5, label="orthquota signed adj recall (%)")
    ax.plot(x, oq_cov, "--^", color="#7c3aed", lw=1.8, ms=5.0, label="orthquota H. annuus gene survival (%)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=9)
    ax.set_ylim(0, 105)
    ax.set_ylabel("Purity / Adjacency Recall / Survival (%)")
    ax.set_title("A. Real-Assembly Threshold Sweep (Scale k & min_block_columns)", fontweight="bold", fontsize=10.5)
    ax.grid(axis="y", alpha=0.28)
    ax2 = ax.twinx()
    ax2.plot(x, oq_car, ":D", color="#dc2626", lw=1.8, ms=5.5, label="orthquota A_Hel CARs")
    if len(dn_car) == len(x):
        ax2.plot(x, dn_car, ":v", color="#f97316", lw=1.6, ms=5.0, label="density A_Hel CARs")
    ax2.axhline(17, color="#dc2626", ls="--", alpha=0.4, lw=1.2, label="Ostevik n=17")
    ax2.set_ylabel("A_Hel Ancestral CAR Count", color="#991b1b")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7.2, loc="lower left", frameon=True, ncol=2)

    # Panel B: Pairwise CAR partition ARI stability heatmap across key configs
    ax = axes[0, 1]
    key_tags = [
        ("k4_oq", "eval_asm_k4_orthquota_clsb_span_rec"),
        ("k6_oq", "eval_asm_k6_orthquota_clsb_span_rec"),
        ("k8_oq", "eval_asm_k8_orthquota_clsb_span_rec"),
        ("k12_oq", "eval_asm_k12_orthquota_clsb_span_rec"),
        ("k16_oq", "eval_asm_k16_orthquota_clsb_span_rec"),
        ("k8_m200", "eval_asm_k8_orthquota_m200"),
        ("k8_dn", "eval_asm_k8_density_clsb_span_rec"),
        ("k8_nospan", "eval_asm_k8_orthquota_clsb_nospan"),
        ("k8_noclsb", "eval_asm_k8_orthquota_noclsb"),
        ("k8_msu", "eval_asm_k8_orthquota_legacy_msu"),
    ]
    ari_map = asm["pairwise_car_ari"]
    present = [(lbl, t) for lbl, t in key_tags if t in ari_map]
    m = np.zeros((len(present), len(present)))
    for i, (_, t1) in enumerate(present):
        for j, (_, t2) in enumerate(present):
            m[i, j] = ari_map[t1].get(t2, 0.0)
    im = ax.imshow(m, cmap="viridis", vmin=0.4, vmax=1.0, aspect="auto")
    ax.set_xticks(np.arange(len(present)))
    ax.set_xticklabels([p[0] for p in present], rotation=35, ha="right", fontsize=8.2)
    ax.set_yticks(np.arange(len(present)))
    ax.set_yticklabels([p[0] for p in present], fontsize=8.2)
    for i in range(len(present)):
        for j in range(len(present)):
            col = "white" if m[i, j] < 0.72 else "#0f172a"
            ax.text(j, i, f"{m[i, j]:.2f}", ha="center", va="center", fontsize=7.0, color=col)
    ax.set_title("B. Cross-Threshold CAR Partition Stability (Pairwise ARI on H. annuus)", fontweight="bold", fontsize=10.5)
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cbar.set_label("Adjusted Rand Index (ARI)", fontsize=8)

    # Panel C: Per-species purity & coverage (orthquota vs density at k8)
    ax = axes[1, 0]
    oq_p = RESULTS / "eval_asm_k8_orthquota_clsb_span_rec.json"
    dn_p = RESULTS / "eval_asm_k8_density_clsb_span_rec.json"
    oq_d = load_json(oq_p)
    dn_d = load_json(dn_p)
    sps = ["H_annuus", "H_argophyllus", "H_anomalus", "H_debilis"]
    sp_short = ["H. annuus\n(RefSeq)", "H. argophyllus\n(HargH1 Hi-C)", "H. anomalus\n(Hanom1.0)", "H. debilis\n(28 scaffs)"]
    xs = np.arange(len(sps))
    oq_sp_pur = [100.0 * safe_float(oq_d["nodes"]["A_Hel"]["purity"]["per_species"][s]["purity"]) for s in sps]
    dn_sp_pur = [100.0 * safe_float(dn_d["nodes"]["A_Hel"]["purity"]["per_species"][s]["purity"]) for s in sps]
    oq_sp_gen = [oq_d["nodes"]["A_Hel"]["purity"]["per_species"][s]["genes_covered"] for s in sps]
    dn_sp_gen = [dn_d["nodes"]["A_Hel"]["purity"]["per_species"][s]["genes_covered"] for s in sps]
    ax.bar(xs - 0.18, oq_sp_pur, 0.34, color="#2563eb", alpha=0.88, label="orthquota Purity (%)")
    ax.bar(xs + 0.18, dn_sp_pur, 0.34, color="#059669", alpha=0.88, label="density=0.5 Purity (%)")
    ax.set_ylim(70, 104)
    ax.set_xticks(xs)
    ax.set_xticklabels(sp_short, fontsize=8.8)
    ax.set_ylabel("A_Hel Macroblock Chromosome Purity (%)")
    ax.set_title("C. Per-Species A_Hel Block Purity & Gene Coverage (k8)", fontweight="bold", fontsize=10.5)
    ax.grid(axis="y", alpha=0.28)
    ax2 = ax.twinx()
    ax2.plot(xs - 0.18, oq_sp_gen, "o--", color="#1e3a8a", lw=1.6, ms=6, label="orthquota genes")
    ax2.plot(xs + 0.18, dn_sp_gen, "^:", color="#064e3b", lw=1.6, ms=6, label="density genes")
    ax2.set_ylabel("Genes Placed in A_Hel Macroblocks", color="#334155")
    ax2.set_ylim(0, max(oq_sp_gen + dn_sp_gen + [1000]) * 1.18)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7.6, loc="lower left", frameon=True)

    # Panel D: Top A_Hel CARs vs H_annuus chromosomes (Han01-Han17), flagging 8 Ostevik hotspots
    ax = axes[1, 1]
    car_tsv = RESULTS / "eval_asm_k8_orthquota_clsb_span_rec_car_composition.tsv"
    car_rows = [r for r in csv.DictReader(car_tsv.open(encoding="utf-8"), delimiter="\t") if r["node_id"] == "A_Hel"]
    car_rows.sort(key=lambda r: -int(r["total_span"]))
    top_cars = car_rows[:20]
    han_chrs = [f"Han{i:02d}" for i in range(1, 18)]
    mat = np.zeros((len(top_cars), 17))
    ylabels = []
    for i, r in enumerate(top_cars):
        ext = json.loads(r["extant_chr_distribution"])
        hd = ext.get("H_annuus", {})
        for j, hc in enumerate(han_chrs):
            mat[i, j] = hd.get(hc, 0)
        ylabels.append(f"{r['car_id']} ({r['n_blocks']}b)")
    im = ax.imshow(mat, aspect="auto", cmap="YlGnBu")
    xlabels = [f"{i:02d}*" if i in HOTSPOT_NUMS else f"{i:02d}" for i in range(1, 18)]
    ax.set_xticks(np.arange(17))
    ax.set_xticklabels(xlabels, fontsize=8.3)
    for tick, i in zip(ax.get_xticklabels(), range(1, 18)):
        if i in HOTSPOT_NUMS:
            tick.set_color("#b91c1c")
            tick.set_fontweight("bold")
    ax.set_yticks(np.arange(len(top_cars)))
    ax.set_yticklabels(ylabels, fontsize=7.6)
    vmax = mat.max() if mat.size else 1
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            if mat[i, j] >= 80:
                col = "white" if mat[i, j] > vmax * 0.55 else "#0f172a"
                ax.text(j, i, f"{int(mat[i, j])}", ha="center", va="center", fontsize=6.4, color=col)
    ax.set_xlabel("H. annuus Chromosome (* red = Ostevik 2020 8 translocation hotspots)", fontsize=8.5)
    ax.set_title("D. Top-20 A_Hel CARs vs H. annuus Chromosomes (k8 orthquota)", fontweight="bold", fontsize=10.5)
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cbar.set_label("H. annuus Genes", fontsize=8)

    fig.suptitle(
        "PANCAKE Sunflower Benchmark (Ostevik et al. 2020) — Track 1: 6-Genome Real Assembly Panel",
        fontsize=13, fontweight="bold", y=0.97,
    )
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / "sunflower_ostevik2020_summary.png", dpi=180)
    fig.savefig(FIGURES / "sunflower_ostevik2020_summary.svg")
    plt.close(fig)
    print("Saved figures/sunflower_ostevik2020_summary.{png,svg}")


def render_ostevik5_figure(stab: dict) -> None:
    ost = stab["ostevik5"]
    if not ost["rows"]:
        return
    rows_by_tag = {r["tag"]: r for r in ost["rows"]}

    fig, axes = plt.subplots(2, 2, figsize=(16.8, 10.6), dpi=180)
    plt.subplots_adjust(hspace=0.36, wspace=0.36, left=0.11, right=0.96, top=0.91, bottom=0.08)

    # Panel A: Scale-k & min_block_columns sweep on exact 5 Ostevik taxa
    ax = axes[0, 0]
    sweep = [
        ("k2", "eval_ost5_k2_orthquota_clsb_span"),
        ("k3", "eval_ost5_k3_orthquota_clsb_span"),
        ("k4", "eval_ost5_k4_orthquota_clsb_span"),
        ("k6", "eval_ost5_k6_orthquota_clsb_span"),
        ("k8", "eval_ost5_k8_orthquota_clsb_span"),
        ("m5", "eval_ost5_k3_orthquota_m5"),
        ("m10", "eval_ost5_k3_orthquota_m10"),
        ("m20", "eval_ost5_k3_orthquota_m20"),
        ("m40", "eval_ost5_k3_orthquota_m40"),
    ]
    present = [(lbl, t) for lbl, t in sweep if t in rows_by_tag]
    x = np.arange(len(present))
    ax.plot(x, [100 * safe_float(rows_by_tag[t]["block_purity"]) for _, t in present], "-o", color="#059669", lw=2, label="Overall block purity (%)")
    ax.plot(x, [100 * safe_float(rows_by_tag[t]["col9_purity"]) for _, t in present], "--^", color="#2563eb", lw=2, label="Collinear-9 purity (%)")
    ax.plot(x, [100 * safe_float(rows_by_tag[t]["hot8_purity"]) for _, t in present], "-s", color="#f97316", lw=1.8, label="Hotspot-8 purity (%)")
    ax.plot(x, [100 * safe_float(rows_by_tag[t]["ann_ari"]) for _, t in present], ":*", color="#7c3aed", lw=1.8, ms=7, label="Overall ARI (%)")
    ax.set_xticks(x)
    ax.set_xticklabels([p[0] for p in present], fontsize=9)
    ax.set_ylim(60, 104)
    ax.set_ylabel("Purity / ARI (%)")
    ax.set_title("A. Track 2 (5-Taxon Genetic Maps): Threshold Stability Sweep", fontweight="bold", fontsize=10.5)
    ax.grid(axis="y", alpha=0.28)
    ax2 = ax.twinx()
    ax2.plot(x, [rows_by_tag[t]["n_car"] for _, t in present], ":D", color="#dc2626", lw=1.8, label="A_hel CAR count")
    ax2.axhline(17, color="#dc2626", ls="--", alpha=0.45, lw=1.2, label="Ostevik n=17")
    ax2.set_ylim(8, 18.5)
    ax2.set_ylabel("A_hel Ancestral CAR Count", color="#991b1b")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7.2, loc="lower left", frameon=True, ncol=2)

    # Panel B: Per-Node Ostevik BG/MC/AK Certified Same-CAR Concordance (Track 2 k2)
    ax = axes[0, 1]
    best_p = RESULTS / "eval_ost5_k2_orthquota_clsb_span.json"
    bd = load_json(best_p)
    nodes = [n for n in ("A_hel", "A_ann_arg", "A_pet_niv", "A_pet") if n in bd["nodes"]]
    xn = np.arange(len(nodes))
    w = 0.25
    y_bg = [100 * safe_float(bd["nodes"][n].get("ostevik_mgr_projection", {}).get("BG", {}).get("same_car_rate")) for n in nodes]
    y_mc = [100 * safe_float(bd["nodes"][n].get("ostevik_mgr_projection", {}).get("MC", {}).get("same_car_rate")) for n in nodes]
    y_ak = [100 * safe_float(bd["nodes"][n].get("ostevik_mgr_projection", {}).get("AK", {}).get("same_car_rate")) for n in nodes]
    ax.bar(xn - w, y_bg, w, color="#1d4ed8", label="Ostevik BG (97 blks) cert same-CAR")
    ax.bar(xn, y_mc, w, color="#059669", label="Ostevik MC (67 blks) cert same-CAR")
    ax.bar(xn + w, y_ak, w, color="#0ea5e9", label="Ostevik AK (76 blks) cert same-CAR")
    for i in range(len(nodes)):
        ax.text(xn[i] - w, y_bg[i] + 1.2, f"{y_bg[i]:.0f}%", ha="center", fontsize=7.8)
        ax.text(xn[i], y_mc[i] + 1.2, f"{y_mc[i]:.0f}%", ha="center", fontsize=7.8)
        ax.text(xn[i] + w, y_ak[i] + 1.2, f"{y_ak[i]:.0f}%", ha="center", fontsize=7.8)
    ax.set_xticks(xn)
    ax.set_xticklabels(nodes)
    ax.set_ylim(0, 112)
    ax.set_ylabel("Certified Adjacency Same-CAR Rate (%)")
    ax.set_title("B. Per-Node Ostevik BG / MC / AK Certified Same-CAR Rate (k2)", fontweight="bold", fontsize=10.5)
    ax.grid(axis="y", alpha=0.28)
    ax.legend(fontsize=7.8, loc="lower left", frameon=True)

    # Panel C: 17-chromosome translocation hotspot incidence — Ostevik BG (5 taxa) vs PANCAKE Track 1 Real Assemblies!
    ax = axes[1, 0]
    ost_bg = load_json(BENCH / "inputs/ostevik_mgr_karyotypes.json")["BG"]["taxa_summary"]
    asm_scaff = load_json(RESULTS / "eval_asm_k8_orthquota_scaff_hdeb.json")["translocation_hotspots"]["per_taxon"]
    rows_spec = [
        ("ARG (Ostevik BG)", {int(c[1:]) for m in ost_bg["H_argophyllus"]["translocated_chromosomes"] for c in m["ann_chrs"]}, 1),
        ("ARG (PANCAKE HargH1)", {int(c[1:]) for c in asm_scaff["H_argophyllus"]["translocating_ann_chrs"]}, 2),
        ("NIV (Ostevik BG)", {int(c[1:]) for m in ost_bg["H_niveus"]["translocated_chromosomes"] for c in m["ann_chrs"]}, 1),
        ("PET (Ostevik BG)", {int(c[1:]) for m in ost_bg["H_petiolaris_pet"]["translocated_chromosomes"] for c in m["ann_chrs"]}, 1),
        ("FAL (Ostevik BG)", {int(c[1:]) for m in ost_bg["H_petiolaris_fal"]["translocated_chromosomes"] for c in m["ann_chrs"]}, 1),
        ("H. anomalus (PANCAKE)", {int(c[1:]) for c in asm_scaff["H_anomalus"]["translocating_ann_chrs"]}, 2),
        ("H. debilis (PANCAKE)", {int(c[1:]) for c in asm_scaff["H_debilis"]["translocating_ann_chrs"]}, 2),
    ]
    mat_t = np.zeros((len(rows_spec), 17))
    row_lbls = []
    for idx, (lbl, chrs, code) in enumerate(rows_spec):
        for c in chrs:
            mat_t[idx, c - 1] = code
        row_lbls.append(lbl)
    from matplotlib.colors import ListedColormap
    cmap = ListedColormap(["#f1f5f9", "#f97316", "#2563eb"])
    ax.imshow(mat_t, aspect="auto", cmap=cmap, vmin=0, vmax=2)
    xlabels = [f"{i:02d}*" if i in HOTSPOT_NUMS else f"{i:02d}" for i in range(1, 18)]
    ax.set_xticks(np.arange(17))
    ax.set_xticklabels(xlabels, fontsize=8.5)
    for tick, i in zip(ax.get_xticklabels(), range(1, 18)):
        if i in HOTSPOT_NUMS:
            tick.set_color("#b91c1c")
            tick.set_fontweight("bold")
    ax.set_yticks(np.arange(len(row_lbls)))
    ax.set_yticklabels(row_lbls, fontsize=8.0)
    for y in range(1, len(row_lbls)):
        ax.axhline(y - 0.5, color="white", lw=1.8)
    ax.set_xlabel("H. annuus Chromosome (* red = Ostevik 2020 8 translocation hotspots)", fontsize=8.5)
    ax.set_title("C. 8-vs-9 Translocation Hotspots (Orange=Ostevik BG, Blue=PANCAKE Track 1)", fontweight="bold", fontsize=10.2)

    # Panel D: Track 2 pairwise ARI stability heatmap
    ax = axes[1, 1]
    ari_map = ost["pairwise_car_ari"]
    p2 = [(lbl, t) for lbl, t in present if t in ari_map]
    m2 = np.zeros((len(p2), len(p2)))
    for i, (_, t1) in enumerate(p2):
        for j, (_, t2) in enumerate(p2):
            m2[i, j] = ari_map[t1].get(t2, 0.0)
    im = ax.imshow(m2, cmap="viridis", vmin=0.4, vmax=1.0, aspect="auto")
    ax.set_xticks(np.arange(len(p2)))
    ax.set_xticklabels([p[0] for p in p2], rotation=35, ha="right", fontsize=8.5)
    ax.set_yticks(np.arange(len(p2)))
    ax.set_yticklabels([p[0] for p in p2], fontsize=8.5)
    for i in range(len(p2)):
        for j in range(len(p2)):
            col = "white" if m2[i, j] < 0.72 else "#0f172a"
            ax.text(j, i, f"{m2[i, j]:.2f}", ha="center", va="center", fontsize=7.2, color=col)
    ax.set_title("D. Track 2 Cross-Threshold CAR Partition Stability (ARI)", fontweight="bold", fontsize=10.5)
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cbar.set_label("Adjusted Rand Index (ARI)", fontsize=8)

    fig.suptitle(
        "PANCAKE Sunflower Benchmark (Ostevik et al. 2020) — Track 2 Genetic-Map Stability & 8-vs-9 Hotspot Concordance",
        fontsize=12.6, fontweight="bold", y=0.97,
    )
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / "sunflower_ostevik5_stability.png", dpi=180)
    fig.savefig(FIGURES / "sunflower_ostevik5_stability.svg")
    plt.close(fig)
    print("Saved figures/sunflower_ostevik5_stability.{png,svg}")


def main() -> int:
    stab = load_json(RESULTS / "stability_analysis.json")
    render_assemblies_figure(stab)
    render_ostevik5_figure(stab)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
