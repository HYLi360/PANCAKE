#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Run the marsupial_deakin2013_v1.0 five-dimension rubric scoring matrix across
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
CACHE = Path(os.environ.get("MARSUPIAL_CACHE", str(_resolve_data_root() / "marsupial_deakin2013"))).expanduser()
SCORED = BENCH / "results/scored"

if str(BENCH / "scripts") not in sys.path:
    sys.path.insert(0, str(BENCH / "scripts"))
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from score_rubric import evaluate_marsupial_run  # noqa: E402

# (tag, run_name, panel, skeleton, min_cols, clsb, span, rec, atom_order, refine_nodes, cmp_p3, check_det)
MATRIX = [
    (
        "10g_k8_oq_clsb_span_rec",
        "multigenome_k8_orthquota",
        "10g",
        "contiguous",
        120,
        True,
        True,
        True,
        "medoid",
        (),
        "multigenome_paper3_k8_orthquota",
        True,
    ),
    (
        "10g_k8_oq_clsb_span_rec_ref",
        "multigenome_k8_orthquota",
        "10g",
        "contiguous",
        120,
        True,
        True,
        True,
        "reference",
        (),
        "multigenome_paper3_k8_orthquota",
        False,
    ),
    (
        "10g_k8_oq_clsb_span_m200",
        "multigenome_k8_orthquota",
        "10g",
        "contiguous",
        200,
        True,
        True,
        False,
        "medoid",
        (),
        "multigenome_paper3_k8_orthquota",
        False,
    ),
    (
        "10g_k8_oq_clsb_nospan",
        "multigenome_k8_orthquota",
        "10g",
        "contiguous",
        120,
        True,
        False,
        False,
        "medoid",
        (),
        None,
        False,
    ),
    (
        "10g_k8_oq_noclsb",
        "multigenome_k8_orthquota",
        "10g",
        "contiguous",
        120,
        False,
        False,
        False,
        "medoid",
        (),
        None,
        False,
    ),
    (
        "10g_k4_oq_clsb_span_rec",
        "multigenome_k4_orthquota",
        "10g",
        "contiguous",
        120,
        True,
        True,
        True,
        "medoid",
        (),
        None,
        True,
    ),
    (
        "10g_k8_dn_clsb_span_rec",
        "multigenome_k8_density_d0p5",
        "10g",
        "contiguous",
        120,
        True,
        True,
        True,
        "medoid",
        (),
        None,
        True,
    ),
    (
        "10g_k8_dn_clsb_span_m200",
        "multigenome_k8_density_d0p5",
        "10g",
        "contiguous",
        200,
        True,
        True,
        False,
        "medoid",
        (),
        None,
        False,
    ),
    (
        "10g_k4_dn_clsb_span_rec",
        "multigenome_k4_density_d0p5",
        "10g",
        "contiguous",
        120,
        True,
        True,
        True,
        "medoid",
        (),
        None,
        False,
    ),
    (
        "10g_k8_oq_legacy_msu",
        "multigenome_k8_orthquota",
        "10g",
        "msu",
        120,
        False,
        False,
        False,
        "medoid",
        (),
        None,
        True,
    ),
    (
        "10g_k8_dn_legacy_msu",
        "multigenome_k8_density_d0p5",
        "10g",
        "msu",
        120,
        False,
        False,
        False,
        "medoid",
        (),
        None,
        False,
    ),
    (
        "paper3_k8_oq_clsb_span_rec",
        "multigenome_paper3_k8_orthquota",
        "paper3",
        "contiguous",
        120,
        True,
        True,
        True,
        "medoid",
        (),
        None,
        True,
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
        clsb,
        span,
        rec,
        atom_order,
        refine_nodes,
        cmp_p3,
        check_det,
    ) in MATRIX:
        run_dir = CACHE / run_name
        if not run_dir.is_dir():
            print(f"[SKIP] missing {run_dir}", flush=True)
            continue
        cp3 = (CACHE / cmp_p3) if (cmp_p3 and (CACHE / cmp_p3).is_dir()) else None
        with warnings.catch_warnings():
            if atom_order == "reference":
                warnings.simplefilter("ignore", DeprecationWarning)
            rep = evaluate_marsupial_run(
                run_dir,
                tag=tag,
                panel=panel,
                skeleton=skel,
                coll_dir=coll_dir,
                min_block_columns=min_cols,
                clsb=clsb,
                spanning=span,
                outgroup_recovery=rec,
                block_atom_order=atom_order,
                refine_nodes=refine_nodes,
                compare_paper3_run_dir=cp3,
                check_determinism=check_det,
                out_dir=SCORED / tag,
            )
        reports[tag] = rep
        sc = rep["scores"]
        mt = rep["metrics"]
        d3m = mt["adjacencies_marker_order"]["Marsupialia"]
        d3a = mt["adjacencies_marker_order"]["Australidelphia"]
        fish = mt["fish_and_landmarks"]["curated_fish"]
        print(
            f"[{rep['status']:7s}] {tag:28s} | RI={sc['RI_100']:6.2f} raw={sc['normalized_100']:6.2f} "
            f"| D1={sc['D1_block_purity']['score']:5.2f} D2={sc['D2_ancestral_partition']['score']:5.2f} "
            f"D3={sc['D3_adjacency_and_orientation']['score']:5.2f} D4={sc['D4_fish_and_landmarks']['score']:5.2f} "
            f"D5={sc['D5_cohesion_and_robustness']['score']:4.2f}/{sc['D5_cohesion_and_robustness']['max_evaluable']:.0f} "
            f"| CAR={mt['marsupialia_n_car']:2d}/{mt['australidelphia_n_car']:2d} cov={mt['core3_marker_coverage']:.1%} "
            f"ARI={mt['marsupialia_partition']['clustering']['ari']:.4f}/{mt['australidelphia_partition']['clustering']['ari']:.4f} "
            f"sF1={d3m['signed_f1']}/{d3a['signed_f1']} FISH_coh={fish['fish_segment_cohesion']:.3f}",
            flush=True,
        )
        rows.append(
            {
                "tag": tag,
                "panel": panel,
                "skeleton": skel,
                "atom_order": atom_order,
                "status": rep["status"],
                "RI_100": sc["RI_100"],
                "normalized_100": sc["normalized_100"],
                "ranked_score": sc["ranked_score"],
                "D1_20": sc["D1_block_purity"]["score"],
                "D1_2_8": sc["D1_block_purity"]["D1_2_four_clade_coassignment"],
                "D2_25": sc["D2_ancestral_partition"]["score"],
                "D3_25": sc["D3_adjacency_and_orientation"]["score"],
                "D4_20": sc["D4_fish_and_landmarks"]["score"],
                "D5": sc["D5_cohesion_and_robustness"]["score"],
                "D5_max": sc["D5_cohesion_and_robustness"]["max_evaluable"],
                "mars_car": mt["marsupialia_n_car"],
                "aust_car": mt["australidelphia_n_car"],
                "dasy_car": mt["dasyuridae_n_car"],
                "theria_car": mt["theria_n_car"],
                "core3_cov": mt["core3_marker_coverage"],
                "four_clade_acc": mt["four_clade_same_car_rate"],
                "ingroup_blk_purity": mt["ingroup_block_purity"]["weighted_block_purity"],
                "mars_ari": mt["marsupialia_partition"]["clustering"]["ari"],
                "aust_ari": mt["australidelphia_partition"]["clustering"]["ari"],
                "mars_ff": mt["marsupialia_partition"]["n_false_fusions"],
                "aust_ff": mt["australidelphia_partition"]["n_false_fusions"],
                "mars_signed_f1": d3m["signed_f1"],
                "aust_signed_f1": d3a["signed_f1"],
                "fish_cov": fish["fish_coverage"],
                "fish_seg_coh": fish["fish_segment_cohesion"],
                "fish_M_ari": fish["fish_M_ari"],
                "mars_joins": mt["fish_and_landmarks"]["diagnostic_joins_and_polarity"]["marsupialia_join_score"],
                "aust_joins": mt["fish_and_landmarks"]["diagnostic_joins_and_polarity"]["australidelphia_join_score"],
                "paper3_ari": mt["robustness"]["taxon_sampling_paper3_ari"],
                "determinism": mt["robustness"]["determinism_pass"],
            }
        )

    if "10g_k8_oq_clsb_span_rec" in reports:
        base_rep = reports["10g_k8_oq_clsb_span_rec"]
        rt_rep = evaluate_marsupial_run(
            None,
            tag="10g_k8_oq_bundle_rt",
            panel="10g",
            export_dir=SCORED / "10g_k8_oq_clsb_span_rec" / "standard_export",
            compare_paper3_export_dir=SCORED / "paper3_k8_oq_clsb_span_rec" / "standard_export",
            replicate_export_dir=SCORED / "10g_k8_oq_clsb_span_rec" / "standard_export",
            out_dir=None,
        )
        for key in (
            ("D1_block_purity", "score"),
            ("D2_ancestral_partition", "score"),
            ("D3_adjacency_and_orientation", "score"),
            ("D4_fish_and_landmarks", "score"),
            ("D5_cohesion_and_robustness", "score"),
        ):
            v1 = base_rep["scores"][key[0]][key[1]]
            v2 = rt_rep["scores"][key[0]][key[1]]
            assert abs(v1 - v2) <= 0.02, f"bundle round-trip mismatch on {key}: {v1} vs {v2}"
        print(
            f"[OK] standard_export round-trip verified on 10g_k8_oq_clsb_span_rec "
            f"(RI={rt_rep['scores']['RI_100']}, D1={rt_rep['scores']['D1_block_purity']['score']}, "
            f"D2={rt_rep['scores']['D2_ancestral_partition']['score']}, "
            f"D3={rt_rep['scores']['D3_adjacency_and_orientation']['score']}, "
            f"D4={rt_rep['scores']['D4_fish_and_landmarks']['score']}, "
            f"D5={rt_rep['scores']['D5_cohesion_and_robustness']['score']})",
            flush=True,
        )

    out_tsv = SCORED / "scoreboard.tsv"
    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    (SCORED / "scoreboard.json").write_text(
        json.dumps({"rubric_version": "marsupial_deakin2013_v1.0", "rows": rows}, indent=2) + "\n",
        encoding="utf-8",
    )
    print(f"wrote {out_tsv}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
