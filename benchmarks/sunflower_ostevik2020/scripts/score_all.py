#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Score the full PANCAKE sunflower_ostevik2020 Track 1 assembly matrix and
verify standard_export round-trip equivalence."""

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
CACHE = Path(os.environ.get("SUNFLOWER_CACHE", str(_resolve_data_root() / "sunflower_ostevik2020"))).expanduser()
SCORED = BENCH / "results/scored"
SCRIPTS = BENCH / "scripts"

if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from score_rubric import evaluate_sunflower_run  # noqa: E402


def summarize(rep: dict) -> dict:
    sc = rep["scores"]
    mt = rep["metrics"]
    d3h = mt["adjacencies_marker_order"]["A_Hel"]
    d3a = mt["adjacencies_marker_order"]["A_ann_arg"]
    d3p = mt["adjacencies_marker_order"]["A_pet_clade"]
    hs = mt["hotspots"]
    return {
        "tag": rep["tag"],
        "panel": rep["panel"],
        "skeleton": rep["skeleton"],
        "atom_order": rep["block_atom_order"],
        "status": rep["status"],
        "RI_100": sc["RI_100"],
        "normalized_100": sc["normalized_100"],
        "ranked_score": sc["ranked_score"],
        "D1_20": sc["D1_block_purity"]["score"],
        "D1_2_8": sc["D1_block_purity"]["D1_2_four_helianthus_coassignment"],
        "D2_25": sc["D2_ancestral_partition"]["score"],
        "D3_25": sc["D3_adjacency_and_orientation"]["score"],
        "D4_20": sc["D4_hotspots_polarity_and_wgd"]["score"],
        "D5": sc["D5_cohesion_and_robustness"]["score"],
        "D5_max": sc["D5_cohesion_and_robustness"]["max_evaluable"],
        "ahel_car": mt["a_hel_n_car"],
        "aag_car": mt["a_ann_arg_n_car"],
        "apet_car": mt["a_pet_clade_n_car"],
        "cov_4hel": mt["four_helianthus_marker_coverage"],
        "ingroup_purity": mt["ingroup_block_purity"],
        "ahel_cert15_ari": mt["a_hel_cert15_partition"]["clustering"]["ari"],
        "aag_ari": mt["a_ann_arg_partition"]["clustering"]["ari"],
        "apet_ari": mt["a_pet_clade_partition"]["clustering"]["ari"],
        "col9_ari": rep["diagnostics_zero_weight"]["a_hel_collinear9_ari"],
        "ff_ahel": mt["a_hel_cert15_partition"]["n_false_merges"],
        "ahel_sF1": d3h["signed_f1"],
        "aag_sF1": d3a["signed_f1"],
        "apet_sF1": d3p["signed_f1"],
        "hot8_hit": hs["hotspot8_hit_count"],
        "col9_fp": hs["collinear9_false_translocation_count"],
        "arg3_f1": hs["arg_paper3_f1"],
        "ahel_joins": mt["outgroup_polarized_joins"]["a_hel_join_unit"],
        "og5_ari": mt["robustness"]["outgroup_drop_5g_ari"],
        "determinism": mt["robustness"]["determinism_pass"],
    }


def main() -> int:
    SCORED.mkdir(parents=True, exist_ok=True)
    coll = CACHE / "coll"
    r5g = CACHE / "multigenome_5g_no_lactuca_k8_orthquota"

    configs = [
        ("6g_k8_oq_clsb_span_rec", "6g", CACHE / "multigenome_k8_orthquota", dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=120, block_atom_order="medoid", compare_5g_run_dir=r5g if r5g.is_dir() else None, check_determinism=True, write_export=True)),
        ("6g_k8_oq_clsb_span_rec_ref", "6g", CACHE / "multigenome_k8_orthquota", dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=120, block_atom_order="reference", compare_5g_run_dir=r5g if r5g.is_dir() else None, check_determinism=True)),
        ("6g_k8_oq_m200", "6g", CACHE / "multigenome_k8_orthquota", dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=200, block_atom_order="medoid", compare_5g_run_dir=r5g if r5g.is_dir() else None)),
        ("6g_k8_oq_m50", "6g", CACHE / "multigenome_k8_orthquota", dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=50, block_atom_order="medoid")),
        ("6g_k4_oq_clsb_span_rec", "6g", CACHE / "multigenome_k4_orthquota", dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=120, block_atom_order="medoid", check_determinism=True)),
        ("6g_k6_oq_clsb_span_rec", "6g", CACHE / "multigenome_k6_orthquota", dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=120, block_atom_order="medoid")),
        ("6g_k12_oq_clsb_span_rec", "6g", CACHE / "multigenome_k12_orthquota", dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=120, block_atom_order="medoid")),
        ("6g_k16_oq_clsb_span_rec", "6g", CACHE / "multigenome_k16_orthquota", dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=120, block_atom_order="medoid")),
        ("6g_k8_oq_nospan", "6g", CACHE / "multigenome_k8_orthquota", dict(use_clsb=True, use_spanning=False, outgroup_recovery=False, min_block_columns=120, block_atom_order="medoid")),
        ("6g_k8_oq_noclsb", "6g", CACHE / "multigenome_k8_orthquota", dict(use_clsb=False, use_spanning=False, outgroup_recovery=False, min_block_columns=120, block_atom_order="medoid")),
        ("6g_k8_oq_legacy_msu", "6g", CACHE / "multigenome_k8_orthquota", dict(skeleton="msu", check_determinism=True)),
        ("6g_k8_dn_clsb_span_rec", "6g", CACHE / "multigenome_k8_density", dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=120, block_atom_order="medoid")),
        ("6g_k4_dn_clsb_span_rec", "6g", CACHE / "multigenome_k4_density", dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=120, block_atom_order="medoid")),
        ("5g_no_lactuca_k8_oq", "5g_no_lactuca", r5g, dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=120, block_atom_order="medoid", check_determinism=True)),
    ]

    rows = []
    for tag, panel, rdir, kwargs in configs:
        if not rdir.is_dir():
            continue
        with warnings.catch_warnings():
            if kwargs.get("block_atom_order") == "reference":
                warnings.simplefilter("ignore", DeprecationWarning)
            rep = evaluate_sunflower_run(
                rdir,
                tag=tag,
                panel=panel,
                coll_dir=coll,
                out_dir=SCORED / tag,
                **kwargs,
            )
        rows.append(summarize(rep))

    # Round-trip check on primary export bundle
    primary_export = SCORED / "6g_k8_oq_clsb_span_rec/standard_export"
    if primary_export.is_dir():
        rt = evaluate_sunflower_run(
            None,
            tag="6g_k8_oq_roundtrip",
            panel="6g",
            export_dir=primary_export,
            out_dir=SCORED / "6g_k8_oq_roundtrip",
        )
        orig = json.loads((SCORED / "6g_k8_oq_clsb_span_rec/rubric_report.json").read_text())
        for dim in ("D1_block_purity", "D2_ancestral_partition", "D3_adjacency_and_orientation", "D4_hotspots_polarity_and_wgd"):
            assert rt["scores"][dim]["score"] == orig["scores"][dim]["score"], (
                f"round-trip mismatch in {dim}: {rt['scores'][dim]} vs {orig['scores'][dim]}"
            )
        print("Round-trip standard_export verification: EXACT MATCH across D1-D4!", flush=True)

    rows.sort(key=lambda r: (0 if r["panel"] == "6g" else 1, 0 if r["status"] == "VALID" else 1, -float(r["RI_100"])))
    fields = list(rows[0])
    with (SCORED / "scoreboard.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    (SCORED / "scoreboard.json").write_text(
        json.dumps({"rubric_version": "sunflower_ostevik2020_v1.0", "rows": rows}, indent=2) + "\n",
        encoding="utf-8",
    )
    for r in rows:
        print(
            f"[{r['status']:7s}] {r['tag']:26s} ({r['panel']:13s}) RI={r['RI_100']:6.2f} "
            f"D1={r['D1_20']:5.2f} D2={r['D2_25']:5.2f} D3={r['D3_25']:5.2f} D4={r['D4_20']:5.2f} "
            f"D5={r['D5']:4.2f}/{r['D5_max']:.0f} CAR={r['ahel_car']}/{r['aag_car']}/{r['apet_car']} "
            f"cov={r['cov_4hel']:.3f} ARI={r['ahel_cert15_ari']:.3f}/{r['aag_ari']:.3f}/{r['apet_ari']:.3f} "
            f"hot8={r['hot8_hit']}/8(fp={r['col9_fp']}) sF1={r['ahel_sF1']} OG5={r['og5_ari']}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
