#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Score PANCAKE and external AGORA 3.1 (vertebrates + basic + OrthoFinder HOG)
bundles on the common eutherian_kim2017_v1.0 resolution-independent RI_100 scoreboard."""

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
SHARED = STORAGE / "shared_vertebrates"
CACHE = Path(os.environ.get("EUTHERIAN_CACHE", str(STORAGE / "eutherian_kim2017")))
SCORED = BENCH / "results/scored/common"
SCRIPTS = BENCH / "scripts"

if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from score_rubric import evaluate_eutherian_run  # noqa: E402


def summarize(rep: dict, *, tool: str, workflow: str, input_class: str) -> dict:
    sc = rep["scores"]
    mt = rep["metrics"]
    d3_eut = mt["adjacencies_sf_order"]["EUT"]
    p_eut = mt["partition_by_node"]["EUT"]
    p_bor = mt["partition_by_node"]["BOR"]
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
        "D1_2_8": sc["D1_block_purity"]["D1_2_three_superorder_coassignment"],
        "D2_25": sc["D2_ancestral_partition"]["score"],
        "D3_25": sc["D3_adjacency_and_orientation"]["score"],
        "D4_20": sc["D4_fish_cytogenetics_and_eutherian_landmarks"]["score"],
        "D5": sc["D5_cohesion_and_robustness"]["score"],
        "D5_max": sc["D5_cohesion_and_robustness"]["max_evaluable"],
        "eut_car": mt["eut_n_car"],
        "huc_car": mt["huc_n_car"],
        "eut_cov": mt["eut_sf_human_gene_coverage"],
        "eut_raw_ari": p_eut["raw_racf_ari"],
        "eut_cur_ari": p_eut.get("curated_ari", "unknown"),
        "bor_raw_ari": p_bor["raw_racf_ari"],
        "eut_sF1": d3_eut["signed_f1"],
        "eut_subst_share": mt["robustness"]["eut_substantial_anchor_share"],
        "fish14": f"{mt['fish14']['n_hits']}/{mt['fish14']['n_total']}",
        "hsa2_sep": f"{mt['hsa2_2A_2B_separation']['n_separated']}/{mt['hsa2_2A_2B_separation']['n_total']}",
        "og_drop_ari": mt["robustness"]["outgroup_drop_no_gallus_ari"],
        "determinism": mt["robustness"]["determinism_pass"],
    }


def main() -> int:
    SCORED.mkdir(parents=True, exist_ok=True)
    coll = SHARED / "coll"
    runs = CACHE / "runs"
    r_oq = runs / "multigenome_k8_orthquota"
    r_dn = runs / "multigenome_k8_density_d0p5"
    r_20g = runs / "multigenome_20g_no_gallus_k8_orthquota"

    rows = []
    pancake_runs = [
        ("pancake_21g_k8_oq", "21g", "contiguous k8 oq CLSB+span+rec + medoid", r_oq, r_20g, "medoid"),
        ("pancake_21g_k8_oq_ref", "21g", "contiguous k8 oq CLSB+span+rec + reference", r_oq, r_20g, "reference"),
        ("pancake_21g_k8_dn", "21g", "contiguous k8 density CLSB+span+rec + medoid", r_dn, None, "medoid"),
        ("pancake_20g_no_gallus_k8_oq", "20g_no_gallus", "contiguous k8 oq (20g no-Gallus)", r_20g, None, "medoid"),
    ]
    for tag, panel, wf, rdir, rcmp, aord in pancake_runs:
        if not rdir.is_dir():
            continue
        with warnings.catch_warnings():
            if aord == "reference":
                warnings.simplefilter("ignore", DeprecationWarning)
            rep = evaluate_eutherian_run(
                rdir,
                tag=tag,
                panel=panel,
                skeleton="contiguous",
                coll_dir=coll,
                min_block_columns=120,
                outgroup_recovery=True,
                compare_20g_run_dir=rcmp if (rcmp and rcmp.is_dir()) else None,
                block_atom_order=aord,
                check_determinism=True,
                out_dir=SCORED / tag,
            )
        rows.append(summarize(rep, tool="PANCAKE", workflow=wf, input_class="native_raw_DIAMOND"))

    for panel in ("21g", "20g_no_gallus"):
        for workflow in ("vertebrates", "basic"):
            export = BENCH / f"results/scored/agora_of_{workflow}_{panel}/standard_export"
            if not export.is_dir():
                continue
            export_20 = (
                BENCH / f"results/scored/agora_of_{workflow}_20g_no_gallus/standard_export"
                if panel == "21g"
                else None
            )
            replicate = BENCH / f"results/scored/agora_of_{workflow}_{panel}_rep2/standard_export"
            tag = f"agora_of_{workflow}_{panel}"
            rep = evaluate_eutherian_run(
                None,
                tag=tag,
                panel=panel,
                export_dir=export,
                compare_20g_export_dir=export_20 if (export_20 and export_20.is_dir()) else None,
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

    panel_order = {"21g": 0, "20g_no_gallus": 1}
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
        json.dumps({"rubric_version": "eutherian_kim2017_v1.0_common", "rows": rows}, indent=2)
        + "\n",
        encoding="utf-8",
    )
    for r in rows:
        print(
            f"[{r['status']:7s}] {r['tag']:28s} ({r['panel']:13s}) RI={r['RI_100']:6.2f} "
            f"raw={r['total_raw']:5.2f}/{r['max_evaluable']:.0f} "
            f"D1={r['D1_20']:5.2f} D2={r['D2_25']:5.2f} D3={r['D3_25']:5.2f} "
            f"D4={r['D4_20']:5.2f} D5={r['D5']:4.2f}/{r['D5_max']:.0f} "
            f"CAR={r['eut_car']}/{r['huc_car']} ARI={r['eut_raw_ari']:.3f}/{r['eut_cur_ari']:.3f} "
            f"sF1={r['eut_sF1']} subst={r['eut_subst_share']:.3f} fish={r['fish14']} "
            f"hsa2={r['hsa2_sep']} ogDrop={r['og_drop_ari']} det={r['determinism']}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
