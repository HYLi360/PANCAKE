#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Score PANCAKE and external AGORA bundles on the common marsupial_deakin2013_v1.0
resolution-independent RI_100 scoreboard."""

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
CACHE = Path(os.environ.get("MARSUPIAL_CACHE", str(_resolve_data_root() / "marsupial_deakin2013"))).expanduser()
SCORED = BENCH / "results/scored/common"
SCRIPTS = BENCH / "scripts"

if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from score_rubric import evaluate_marsupial_run  # noqa: E402


def summarize(rep: dict, *, tool: str, workflow: str, input_class: str) -> dict:
    sc = rep["scores"]
    mt = rep["metrics"]
    d3m = mt["adjacencies_marker_order"]["Marsupialia"]
    d3a = mt["adjacencies_marker_order"]["Australidelphia"]
    fish = mt["fish_and_landmarks"]["curated_fish"]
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
        "D1_2_8": sc["D1_block_purity"]["D1_2_four_clade_coassignment"],
        "D2_25": sc["D2_ancestral_partition"]["score"],
        "D3_25": sc["D3_adjacency_and_orientation"]["score"],
        "D4_20": sc["D4_fish_and_landmarks"]["score"],
        "D5": sc["D5_cohesion_and_robustness"]["score"],
        "D5_max": sc["D5_cohesion_and_robustness"]["max_evaluable"],
        "mars_car": mt["marsupialia_n_car"],
        "aust_car": mt["australidelphia_n_car"],
        "core3_cov": mt["core3_marker_coverage"],
        "mars_ari": mt["marsupialia_partition"]["clustering"]["ari"],
        "aust_ari": mt["australidelphia_partition"]["clustering"]["ari"],
        "mars_signed_f1": d3m["signed_f1"],
        "aust_signed_f1": d3a["signed_f1"],
        "mars_major_share": mt["robustness"]["marsupialia_major_anchor_share"],
        "fish_seg_coh": fish["fish_segment_cohesion"],
        "fish_M_ari": fish["fish_M_ari"],
        "paper3_ari": mt["robustness"]["taxon_sampling_paper3_ari"],
        "determinism": mt["robustness"]["determinism_pass"],
    }


def main() -> int:
    SCORED.mkdir(parents=True, exist_ok=True)
    coll_dir = CACHE / "coll"
    rows = []

    pancake_runs = [
        (
            "pancake_10g_k8_oq",
            "10g",
            "contiguous k8 oq CLSB+span+rec + medoid",
            CACHE / "multigenome_k8_orthquota",
            CACHE / "multigenome_paper3_k8_orthquota",
            "medoid",
        ),
        (
            "pancake_10g_k8_oq_ref",
            "10g",
            "contiguous k8 oq CLSB+span+rec + reference",
            CACHE / "multigenome_k8_orthquota",
            CACHE / "multigenome_paper3_k8_orthquota",
            "reference",
        ),
        (
            "pancake_10g_k4_oq",
            "10g",
            "contiguous k4 oq CLSB+span+rec + medoid",
            CACHE / "multigenome_k4_orthquota",
            None,
            "medoid",
        ),
        (
            "pancake_paper3_k8_oq",
            "paper3",
            "contiguous k8 oq (paper3 5g)",
            CACHE / "multigenome_paper3_k8_orthquota",
            None,
            "medoid",
        ),
    ]
    for tag, panel, wf, rdir, rp3, aord in pancake_runs:
        if not rdir.is_dir():
            continue
        with warnings.catch_warnings():
            if aord == "reference":
                warnings.simplefilter("ignore", DeprecationWarning)
            rep = evaluate_marsupial_run(
                rdir,
                tag=tag,
                panel=panel,
                skeleton="contiguous",
                coll_dir=coll_dir,
                min_block_columns=120,
                compare_paper3_run_dir=rp3 if (rp3 and rp3.is_dir()) else None,
                block_atom_order=aord,
                check_determinism=True,
                out_dir=SCORED / tag,
            )
        rows.append(summarize(rep, tool="PANCAKE", workflow=wf, input_class="native_raw_DIAMOND"))

    for panel in ("10g", "paper3"):
        for workflow in ("vertebrates", "basic", "plants"):
            export = BENCH / f"results/scored/agora_of_{workflow}_{panel}/standard_export"
            if not export.is_dir():
                continue
            export_p3 = (
                BENCH / f"results/scored/agora_of_{workflow}_paper3/standard_export"
                if panel == "10g"
                else None
            )
            replicate = BENCH / f"results/scored/agora_of_{workflow}_{panel}_rep2/standard_export"
            tag = f"agora_of_{workflow}_{panel}"
            rep = evaluate_marsupial_run(
                None,
                tag=tag,
                panel=panel,
                export_dir=export,
                compare_paper3_export_dir=export_p3 if (export_p3 and export_p3.is_dir()) else None,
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

    panel_order = {"10g": 0, "paper3": 1}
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
        json.dumps({"rubric_version": "marsupial_deakin2013_v1.0_common", "rows": rows}, indent=2)
        + "\n",
        encoding="utf-8",
    )
    for r in rows:
        print(
            f"[{r['status']:7s}] {r['tag']:26s} ({r['panel']:6s}) RI={r['RI_100']:6.2f} "
            f"raw={r['total_raw']:5.2f}/{r['max_evaluable']:.0f} "
            f"D1={r['D1_20']:5.2f} D2={r['D2_25']:5.2f} D3={r['D3_25']:5.2f} "
            f"D4={r['D4_20']:5.2f} D5={r['D5']:4.2f}/{r['D5_max']:.0f} "
            f"CAR={r['mars_car']}/{r['aust_car']} ARI={r['mars_ari']:.4f}/{r['aust_ari']:.4f} "
            f"sF1={r['mars_signed_f1']}/{r['aust_signed_f1']} maj={r['mars_major_share']:.3f} "
            f"FISH={r['fish_seg_coh']:.3f} P3={r['paper3_ari']} det={r['determinism']}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
