#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Compute cross-threshold stability matrices (pairwise CAR-partition ARI on
shared H_annuus genes/loci, CAR count trajectory, purity/coverage Pareto curves,
and hotspot-8 vs collinear-9 stability) across all evaluation JSONs in ``results/``.
"""

from __future__ import annotations

import csv
import itertools
import json
from collections import Counter
import os
from pathlib import Path


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

BENCH = Path(__file__).resolve().parents[1]
RESULTS = BENCH / "results"
PART_DIR = Path(os.environ.get("SUNFLOWER_CACHE", str(_resolve_data_root() / "sunflower_ostevik2020"))).expanduser() / "partitions"


def adjusted_rand_index(labels_a: list[str], labels_b: list[str]) -> float:
    n = len(labels_a)
    if n < 2:
        return 0.0
    comb2 = lambda k: k * (k - 1) / 2.0
    nij = Counter(zip(labels_a, labels_b))
    ai = Counter(labels_a)
    bj = Counter(labels_b)
    sum_nij = sum(comb2(v) for v in nij.values())
    sum_ai = sum(comb2(v) for v in ai.values())
    sum_bj = sum(comb2(v) for v in bj.values())
    total = comb2(n)
    if total == 0:
        return 0.0
    expected = (sum_ai * sum_bj) / total
    denom = 0.5 * (sum_ai + sum_bj) - expected
    return round((sum_nij - expected) / denom, 6) if denom != 0 else 0.0


def analyze_track(prefix: str) -> dict:
    eval_files = sorted(RESULTS.glob(f"{prefix}*.json"))
    eval_files = [p for p in eval_files if not p.name.endswith("_ann_partition.json")]
    rows = []
    partitions: dict[str, dict[str, str]] = {}

    for p in eval_files:
        tag = p.stem
        d = json.loads(p.read_text(encoding="utf-8"))
        focal = d["focal_root"]
        fn = d["nodes"][focal]
        pur = fn["purity"]
        adj = fn["adjacency"]
        th = d["translocation_hotspots"]
        surv = d["gene_survival"]
        rows.append({
            "tag": tag,
            "run_dir": Path(d["config"]["run_dir"]).name,
            "route": d["config"]["route"],
            "clsb": d["config"]["clsb"],
            "spanning": d["config"]["spanning"],
            "outgroup_recovery": d["config"]["outgroup_recovery"],
            "min_block_columns": d["config"]["min_block_columns"],
            "n_macroblocks": d["model_overview"]["n_macroblocks"],
            "focal_node": focal,
            "n_car": fn["n_car"],
            "n_main_car": fn["n_main_car"],
            "n_singleton_car": fn["n_singleton_car"],
            "car_edge_mismatch": fn["car_edge_mismatch"],
            "n_ambiguous": fn["n_ambiguous"],
            "n_conflicts": fn["n_adjacency_conflicts"],
            "block_purity": pur["weighted_block_helianthus_chr_purity"],
            "col9_purity": pur["collinear_9_block_purity"],
            "hot8_purity": pur["hotspot_8_block_purity"],
            "ann_ari": pur["ann_chr_vs_car_ari"],
            "col9_ari": pur["ann_collinear9_vs_car_ari"],
            "col9_intact_1car": pur["collinear9_intact_single_car_count"],
            "col9_cohesion": pur["collinear9_mean_car_cohesion"],
            "hot8_cohesion": pur["hotspot8_mean_car_cohesion"],
            "signed_adj_recall": adj["signed_recall"],
            "unsigned_adj_recall": adj["unsigned_recall"],
            "n_signed_shared": adj["n_signed_shared"],
            "n_signed_ref": adj["n_signed_reference"],
            "hot8_hit": th["hotspot8_hit_count"],
            "col9_fp": th["collinear9_false_translocation_count"],
            "hot8_pair_frac": th["all_pairs_hotspot8_fraction"],
            "root_gene_survival": surv["root_placed_rate"],
            "ann_gene_survival": surv["per_species"].get("H_annuus", {}).get("root_placed_rate", "unknown"),
        })
        part_p = PART_DIR / f"{tag}_ann_partition.json"
        if not part_p.is_file():
            part_p = p.with_name(f"{tag}_ann_partition.json")
        if part_p.is_file():
            partitions[tag] = json.loads(part_p.read_text(encoding="utf-8"))

    # Pairwise stability ARI matrix across configs on shared H_annuus genes/loci
    tags = [r["tag"] for r in rows if r["tag"] in partitions]
    ari_matrix: dict[str, dict[str, float]] = {t: {} for t in tags}
    for t in tags:
        ari_matrix[t][t] = 1.0
    for t1, t2 in itertools.combinations(tags, 2):
        p1, p2 = partitions[t1], partitions[t2]
        shared = sorted(set(p1) & set(p2))
        val = adjusted_rand_index([p1[g] for g in shared], [p2[g] for g in shared]) if len(shared) >= 2 else 0.0
        ari_matrix[t1][t2] = val
        ari_matrix[t2][t1] = val

    out_tsv = RESULTS / f"stability_summary_{prefix.rstrip('_')}.tsv"
    if rows:
        with out_tsv.open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    return {"prefix": prefix, "n_configs": len(rows), "rows": rows, "pairwise_car_ari": ari_matrix}


def main() -> int:
    summary = {
        "assemblies": analyze_track("eval_asm_"),
        "ostevik5": analyze_track("eval_ost5_"),
    }
    out_json = RESULTS / "stability_analysis.json"
    out_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    for k, d in summary.items():
        print(f"Stability [{k}]: {d['n_configs']} configs summarized -> results/stability_summary_{d['prefix'].rstrip('_')}.tsv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
