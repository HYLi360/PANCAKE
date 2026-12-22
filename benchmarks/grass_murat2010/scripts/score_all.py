#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Run the grass_murat2010_v1.0 five-dimension rubric scoring matrix across
all cached PANCAKE configurations and verify standard_export bundle round-trip."""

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
CACHE = Path(os.environ.get("GRASS_CACHE", str(_resolve_data_root() / "grass_murat2010"))).expanduser()
SCORED = BENCH / "results/scored"

if str(BENCH / "scripts") not in sys.path:
    sys.path.insert(0, str(BENCH / "scripts"))
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from score_rubric import evaluate_grass_run  # noqa: E402

# (tag, run_name, panel, skeleton, min_cols, use_ploidy, atom_order, cmp_5p, cmp_3g, check_det)
MATRIX = [
    (
        "4g_k8_oq_d0p50",
        "multigenome_4grass_k8_orthquota",
        "4grass",
        "contiguous",
        120,
        True,
        "medoid",
        "multigenome_5poales_k8_orthquota",
        "multigenome_3grass_k8_orthquota",
        True,
    ),
    (
        "4g_k8_oq_d0p50_ref",
        "multigenome_4grass_k8_orthquota",
        "4grass",
        "contiguous",
        120,
        True,
        "reference",
        "multigenome_5poales_k8_orthquota",
        "multigenome_3grass_k8_orthquota",
        False,
    ),
    (
        "4g_k8_oq_d0p50_blind",
        "multigenome_4grass_k8_orthquota",
        "4grass",
        "contiguous",
        120,
        False,
        "medoid",
        None,
        "multigenome_3grass_k8_orthquota",
        False,
    ),
    (
        "4g_k4_oq_d0p50",
        "multigenome_4grass_k4_orthquota",
        "4grass",
        "contiguous",
        120,
        True,
        "medoid",
        None,
        "multigenome_3grass_k4_orthquota",
        True,
    ),
    (
        "4g_k8_oq_d0p25",
        "multigenome_4grass_k8_orthquota_d0p25",
        "4grass",
        "contiguous",
        120,
        True,
        "medoid",
        "multigenome_5poales_k8_orthquota_d0p25",
        "multigenome_3grass_k8_orthquota_d0p25",
        True,
    ),
    (
        "4g_k8_oq_ks_ploidy",
        "multigenome_4grass_k8_orthquota_ks_ploidy",
        "4grass",
        "contiguous",
        120,
        True,
        "medoid",
        "multigenome_5poales_k8_orthquota_ks_ploidy",
        None,
        True,
    ),
    (
        "4g_k8_dn_d0p50",
        "multigenome_4grass_k8_density_d0p5",
        "4grass",
        "contiguous",
        120,
        True,
        "medoid",
        "multigenome_5poales_k8_density_d0p5",
        None,
        True,
    ),
    (
        "4g_k8_oq_d0p50_msu",
        "multigenome_4grass_k8_orthquota",
        "4grass",
        "msu",
        120,
        True,
        "medoid",
        None,
        "multigenome_3grass_k8_orthquota",
        True,
    ),
    (
        "4g_k8_oq_d0p25_msu",
        "multigenome_4grass_k8_orthquota_d0p25",
        "4grass",
        "msu",
        120,
        True,
        "medoid",
        None,
        "multigenome_3grass_k8_orthquota_d0p25",
        False,
    ),
    (
        "5p_k8_oq_d0p50",
        "multigenome_5poales_k8_orthquota",
        "5poales",
        "contiguous",
        120,
        True,
        "medoid",
        None,
        None,
        True,
    ),
    (
        "5p_k8_oq_d0p25",
        "multigenome_5poales_k8_orthquota_d0p25",
        "5poales",
        "contiguous",
        120,
        True,
        "medoid",
        None,
        None,
        True,
    ),
    (
        "5p_k8_oq_ks_ploidy",
        "multigenome_5poales_k8_orthquota_ks_ploidy",
        "5poales",
        "contiguous",
        120,
        True,
        "medoid",
        None,
        None,
        True,
    ),
    (
        "5p_k8_dn_d0p50",
        "multigenome_5poales_k8_density_d0p5",
        "5poales",
        "contiguous",
        120,
        True,
        "medoid",
        None,
        None,
        False,
    ),
]


def main() -> int:
    SCORED.mkdir(parents=True, exist_ok=True)
    coll_dir = CACHE / "coll"
    rows = []
    reports: dict[str, dict] = {}
    for (
        tag,
        run_name,
        panel,
        skel,
        min_cols,
        use_ploidy,
        atom_order,
        cmp_5p,
        cmp_3g,
        check_det,
    ) in MATRIX:
        run_dir = CACHE / run_name
        if not run_dir.is_dir():
            print(f"[SKIP] missing {run_dir}", flush=True)
            continue
        c5 = (CACHE / cmp_5p) if (cmp_5p and (CACHE / cmp_5p).is_dir()) else None
        c3 = (CACHE / cmp_3g) if (cmp_3g and (CACHE / cmp_3g).is_dir()) else None
        with warnings.catch_warnings():
            if atom_order == "reference":
                warnings.simplefilter("ignore", DeprecationWarning)
            rep = evaluate_grass_run(
                run_dir,
                tag=tag,
                panel=panel,
                skeleton=skel,
                coll_dir=coll_dir,
                min_block_columns=min_cols,
                clsb=True,
                spanning=True,
                outgroup_recovery=True,
                use_ploidy=use_ploidy,
                block_atom_order=atom_order,
                compare_5p_run_dir=c5,
                compare_3g_run_dir=c3,
                check_determinism=check_det,
                out_dir=SCORED / tag,
            )
        reports[tag] = rep
        sc = rep["scores"]
        mt = rep["metrics"]
        d3_agk = mt["adjacencies_marker_order"]["AGK12"]
        d3_pan = mt["adjacencies_marker_order"]["Panicoideae"]
        print(
            f"[{rep['status']:7s}] {tag:22s} | RI={sc['RI_100']:6.2f} raw={sc['normalized_100']:6.2f} "
            f"| D1={sc['D1_block_purity']['score']:5.2f} D2={sc['D2_ancestral_partition']['score']:5.2f} "
            f"D3={sc['D3_adjacency_and_orientation']['score']:5.2f} D4={sc['D4_polyploidy_and_landmarks']['score']:5.2f} "
            f"D5={sc['D5_cohesion_and_robustness']['score']:4.2f}/{sc['D5_cohesion_and_robustness']['max_evaluable']:.0f} "
            f"| CAR={mt['agk12_n_car']:2d}/{mt['panicoideae_n_car']:2d} cov={mt['three_subfamily_coverage']:.1%} "
            f"ARI={mt['agk12_partition']['clustering']['ari']:.4f}/{mt['panicoideae_partition']['clustering']['ari']:.4f} "
            f"FF={mt['agk12_partition']['n_false_fusions']}/{mt['panicoideae_partition']['n_false_fusions']} "
            f"sF1={d3_agk['signed_f1']}/{d3_pan['signed_f1']} "
            f"NCF={mt['wgd_and_landmarks']['diploid_ncf_audit']['n_diploid_ncfs_recovered']}/9 "
            f"DCS={mt['wgd_and_landmarks']['rbh_dcs_215_same_car_rate']:.3f}({mt['wgd_and_landmarks']['rbh_dcs_215_coverage']:.1%})",
            flush=True,
        )
        rows.append(
            {
                "tag": tag,
                "panel": panel,
                "skeleton": skel,
                "atom_order": atom_order,
                "use_ploidy": int(use_ploidy),
                "status": rep["status"],
                "passes_65pct": int(rep["gate0"]["G3_min_anchor_coverage"]["passes_alt_65pct"]),
                "RI_100": sc["RI_100"],
                "normalized_100": sc["normalized_100"],
                "ranked_score": sc["ranked_score"],
                "D1_20": sc["D1_block_purity"]["score"],
                "D1_2_8": sc["D1_block_purity"]["D1_2_cross_subfamily_coassignment"],
                "D2_25": sc["D2_ancestral_partition"]["score"],
                "D3_25": sc["D3_adjacency_and_orientation"]["score"],
                "D4_20": sc["D4_polyploidy_and_landmarks"]["score"],
                "D5": sc["D5_cohesion_and_robustness"]["score"],
                "D5_max": sc["D5_cohesion_and_robustness"]["max_evaluable"],
                "agk12_car": mt["agk12_n_car"],
                "bop_car": mt["bop_n_car"],
                "pan_car": mt["panicoideae_n_car"],
                "three_sub_cov": mt["three_subfamily_coverage"],
                "ingroup_blk_purity": mt["diploid_block_purity"]["weighted_block_purity"],
                "agk12_ari": mt["agk12_partition"]["clustering"]["ari"],
                "pan_ari": mt["panicoideae_partition"]["clustering"]["ari"],
                "agk12_ff": mt["agk12_partition"]["n_false_fusions"],
                "pan_ff": mt["panicoideae_partition"]["n_false_fusions"],
                "agk12_signed_f1": d3_agk["signed_f1"],
                "pan_signed_f1": d3_pan["signed_f1"],
                "ncf_9": mt["wgd_and_landmarks"]["diploid_ncf_audit"]["n_diploid_ncfs_recovered"],
                "wgd_detected": int(mt["wgd_and_landmarks"]["target_wgd_branch_detected"]),
                "rbh_dcs_cov": mt["wgd_and_landmarks"]["rbh_dcs_215_coverage"],
                "rbh_dcs_acc": mt["wgd_and_landmarks"]["rbh_dcs_215_same_car_rate"],
                "zm_leaf_2copy": mt["wgd_and_landmarks"]["maize_dcs_audit"]["agk12_dcs_2copy_rate"],
                "zm_hom_purity": mt["wgd_and_landmarks"]["maize_dcs_audit"]["maize_revised_homoeolog_chr_purity"],
                "outgroup_ari": mt["robustness"]["outgroup_5poales_ari"],
                "lmo_ari": mt["robustness"]["leave_maize_out_3grass_ari"],
                "determinism": mt["robustness"]["determinism_pass"],
            }
        )

    # Verify standard_export round-trip identity on the primary run
    if "4g_k8_oq_d0p50" in reports:
        base_rep = reports["4g_k8_oq_d0p50"]
        rt_rep = evaluate_grass_run(
            None,
            tag="4g_k8_oq_d0p50_bundle_rt",
            panel="4grass",
            export_dir=SCORED / "4g_k8_oq_d0p50" / "standard_export",
            compare_5p_export_dir=SCORED / "5p_k8_oq_d0p50" / "standard_export",
            replicate_export_dir=SCORED / "4g_k8_oq_d0p50" / "standard_export",
            out_dir=None,
        )
        for key in (
            ("D1_block_purity", "score"),
            ("D2_ancestral_partition", "score"),
            ("D3_adjacency_and_orientation", "score"),
            ("D4_polyploidy_and_landmarks", "score"),
        ):
            v1 = base_rep["scores"][key[0]][key[1]]
            v2 = rt_rep["scores"][key[0]][key[1]]
            assert abs(v1 - v2) <= 0.02, f"bundle round-trip mismatch on {key}: {v1} vs {v2}"
        print(
            f"[OK] standard_export round-trip verified on 4g_k8_oq_d0p50 "
            f"(D1={rt_rep['scores']['D1_block_purity']['score']}, "
            f"D2={rt_rep['scores']['D2_ancestral_partition']['score']}, "
            f"D3={rt_rep['scores']['D3_adjacency_and_orientation']['score']}, "
            f"D4={rt_rep['scores']['D4_polyploidy_and_landmarks']['score']})",
            flush=True,
        )

    out_tsv = SCORED / "scoreboard.tsv"
    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    (SCORED / "scoreboard.json").write_text(
        json.dumps({"rubric_version": "grass_murat2010_v1.0", "rows": rows}, indent=2) + "\n",
        encoding="utf-8",
    )
    print(f"wrote {out_tsv}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
