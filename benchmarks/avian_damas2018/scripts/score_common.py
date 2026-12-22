#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Score PANCAKE and external AGORA 3.1 (vertebrates + basic + OrthoFinder HOG)
bundles on the common avian_damas2018_v1.0 resolution-independent RI_100 scoreboard."""

from __future__ import annotations

import csv
import json
import os
import sys
import warnings
from pathlib import Path


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

BENCH = Path(__file__).resolve().parents[1]
REPO = BENCH.parents[2]
STORAGE = _resolve_data_root()
CACHE = Path(os.environ.get("AVIAN_CACHE", str(STORAGE / "avian_damas2018")))
SCORED = BENCH / "results/scored/common"
SCRIPTS = BENCH / "scripts"

if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from score_rubric import evaluate_avian_run  # noqa: E402


def summarize(rep: dict, *, tool: str, workflow: str, input_class: str) -> dict:
    sc = rep["scores"]
    mt = rep["metrics"]
    d3_avi = mt["adjacencies_marker_order"]["AVI"]
    p_avi = mt["partition_by_node"]["AVI"]
    p_euf = mt["partition_by_node"]["EUF"]
    t_mac = mt["tiers"]["macro"]
    t_mic = mt["tiers"]["micro_damas"]
    t_vgp6 = mt["tiers"]["vgp_core6"]
    return {
        "tag": rep["tag"],
        "tool": tool,
        "panel": rep["panel"],
        "workflow": workflow,
        "atom_order": rep["block_atom_order"],
        "input_class": input_class,
        "status": rep["status"],
        "RI_100": sc["RI_100"],
        "normalized_100": sc["normalized_100"],
        "total_raw": sc["total_raw"],
        "max_evaluable": sc["max_evaluable"],
        "D1_20": sc["D1_block_purity"]["score"],
        "D1_2_8": sc["D1_block_purity"]["D1_2_three_clade_coassignment"],
        "D2_25": sc["D2_ancestral_partition"]["score"],
        "D3_25": sc["D3_adjacency_and_orientation"]["score"],
        "D4": sc["D4_microchromosomes_and_avian_landmarks"]["score"],
        "D4_max": sc["D4_microchromosomes_and_avian_landmarks"]["max_evaluable"],
        "D5": sc["D5_cohesion_and_robustness"]["score"],
        "D5_max": sc["D5_cohesion_and_robustness"]["max_evaluable"],
        "avi_car": mt["avi_n_car"],
        "euf_car": mt["euf_n_car"],
        "orth_cov": mt["avi_ortholog_coverage"],
        "avi_ari": p_avi["ari"],
        "euf_ari": p_euf["ari"],
        "avi_sF1": d3_avi["signed_f1"],
        "avi_subst_share": mt["robustness"]["avi_substantial_anchor_share"],
        "damas_mac": f"{t_mac['n_recovered']}/{t_mac['n_total']}",
        "damas_mic": f"{t_mic['n_recovered']}/{t_mic['n_total']}",
        "vgp6": f"{t_vgp6['n_recovered']}/{t_vgp6['n_total']}",
        "lm1": mt["landmarks"]["lm1_euf_avi1_fission"]["score"],
        "scaff_drop_ari": mt["robustness"]["scaffold_drop_ari"],
        "determinism": mt["robustness"]["determinism_pass"],
    }


def main() -> int:
    SCORED.mkdir(parents=True, exist_ok=True)
    coll = CACHE / "coll_view"
    runs = CACHE / "runs"
    r_full_k8 = runs / "multigenome_full_k8_orthquota"
    r_full_k4 = runs / "multigenome_full_k4_orthquota"
    r_chr_k8 = runs / "multigenome_chrom_k8_orthquota"
    r_chr_k4 = runs / "multigenome_chrom_k4_orthquota"

    rows = []
    pancake_runs = [
        ("pancake_full_k8_oq_m120", "full", "contiguous k8 oq m120 CLSB+span+rec + medoid", r_full_k8, r_chr_k8, 120, "medoid"),
        ("pancake_full_k8_oq_m120_ref", "full", "contiguous k8 oq m120 CLSB+span+rec + reference", r_full_k8, r_chr_k8, 120, "reference"),
        ("pancake_full_k4_oq_m120", "full", "contiguous k4 oq m120 CLSB+span+rec + medoid", r_full_k4, r_chr_k4, 120, "medoid"),
        ("pancake_chrom_k8_oq_m120", "chrom_only", "contiguous k8 oq m120 (12g chrom_only)", r_chr_k8, None, 120, "medoid"),
        ("pancake_chrom_k4_oq_m120", "chrom_only", "contiguous k4 oq m120 (12g chrom_only)", r_chr_k4, None, 120, "medoid"),
    ]
    for tag, panel, wf, rdir, rcmp, mbc, aord in pancake_runs:
        if not rdir.is_dir():
            continue
        with warnings.catch_warnings():
            if aord == "reference":
                warnings.simplefilter("ignore", DeprecationWarning)
            rep = evaluate_avian_run(
                rdir,
                tag=tag,
                panel=panel,
                skeleton="contiguous",
                coll_dir=coll,
                min_block_columns=mbc,
                outgroup_recovery=True,
                scaffold_mode="auto",
                compare_chrom_run_dir=rcmp if (rcmp and rcmp.is_dir()) else None,
                block_atom_order=aord,
                check_determinism=True,
                out_dir=SCORED / tag,
            )
        rows.append(summarize(rep, tool="PANCAKE", workflow=wf, input_class="native_raw_DIAMOND"))

    for panel in ("full", "chrom_only"):
        for workflow in ("vertebrates", "basic"):
            export = BENCH / f"results/scored/agora_of_{workflow}_{panel}/standard_export"
            if not export.is_dir():
                continue
            export_chr = (
                BENCH / f"results/scored/agora_of_{workflow}_chrom_only/standard_export"
                if panel == "full"
                else None
            )
            replicate = BENCH / f"results/scored/agora_of_{workflow}_{panel}_rep2/standard_export"
            tag = f"agora_of_{workflow}_{panel}"
            rep = evaluate_avian_run(
                None,
                tag=tag,
                panel=panel,
                export_dir=export,
                compare_chrom_export_dir=export_chr if (export_chr and export_chr.is_dir()) else None,
                replicate_export_dir=replicate if replicate.is_dir() else None,
                out_dir=SCORED / tag,
            )
            rows.append(
                summarize(
                    rep,
                    tool="AGORA",
                    workflow=f"{workflow} + OrthoFinder HOG",
                    input_class="independent_HOG_formal",
                )
            )

    panel_order = {"full": 0, "chrom_only": 1}
    input_order = {"native_raw_DIAMOND": 0, "independent_HOG_formal": 1}
    rows.sort(
        key=lambda r: (
            panel_order.get(r["panel"], 9),
            input_order.get(r["input_class"], 9),
            -float(r["RI_100"]),
        )
    )
    fields = list(rows[0])
    with (SCORED / "scoreboard.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    (SCORED / "scoreboard.json").write_text(
        json.dumps({"rubric_version": "avian_damas2018_v1.0_common", "rows": rows}, indent=2)
        + "\n",
        encoding="utf-8",
    )
    for r in rows:
        print(
            f"[{r['status']:7s}] {r['tag']:30s} ({r['panel']:10s}) RI={r['RI_100']:6.2f} "
            f"raw={r['total_raw']:5.2f}/{r['max_evaluable']:.0f} "
            f"D1={r['D1_20']:5.2f} D2={r['D2_25']:5.2f} D3={r['D3_25']:5.2f} "
            f"D4={r['D4']:5.2f}/{r['D4_max']:.0f} D5={r['D5']:4.2f}/{r['D5_max']:.0f} "
            f"CAR={r['avi_car']}/{r['euf_car']} ARI={r['avi_ari']:.3f}/{r['euf_ari']:.3f} "
            f"sF1={r['avi_sF1']} subst={r['avi_subst_share']:.3f} vgp6={r['vgp6']} "
            f"lm1={r['lm1']} scDrop={r['scaff_drop_ari']} det={r['determinism']}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
