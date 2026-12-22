#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Score the full PANCAKE legume_ren2019 matrix and verify standard_export
round-trip equivalence."""

from __future__ import annotations

import csv
import json
import os
import sys
import warnings
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1]
REPO = BENCH.parents[2]
CACHE = Path(os.environ.get("LEGUME_CACHE", str(REPO / "data/_cache/legume_ren2019")))
SCORED = BENCH / "results/scored"
SCRIPTS = BENCH / "scripts"

if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from score_rubric import evaluate_legume_run  # noqa: E402


def summarize(rep: dict) -> dict:
    sc = rep["scores"]
    mt = rep["metrics"]
    d3_a8 = mt["adjacencies_marker_order"]["A8"]
    d3_a7 = mt["adjacencies_marker_order"]["A7"]
    dcs = mt["glycine_dcs"]
    dcs_a5 = dcs["A5"]["same_car_precision"] if isinstance(dcs, dict) and "A5" in dcs else "not_applicable"
    dcs_a5_cov = dcs["A5"]["both_coverage"] if isinstance(dcs, dict) and "A5" in dcs else "not_applicable"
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
        "D1_2_8": sc["D1_block_purity"]["D1_2_three_clade_coassignment"],
        "D2_25": sc["D2_ancestral_partition"]["score"],
        "D3_25": sc["D3_adjacency_and_orientation"]["score"],
        "D4": sc["D4_wgd_dcs_and_panlegume_landmarks"]["score"],
        "D4_max": sc["D4_wgd_dcs_and_panlegume_landmarks"]["max_evaluable"],
        "D5": sc["D5_cohesion_and_robustness"]["score"],
        "D5_max": sc["D5_cohesion_and_robustness"]["max_evaluable"],
        "a8_car": mt["a8_n_car"],
        "a7_car": mt["a7_n_car"],
        "s1_cov": mt["table_s1_marker_coverage"],
        "clean7_pur": mt["clean7_diploid_block_purity"],
        "a8_ari": mt["partition_by_node"]["A8"]["ari"],
        "a7_ari": mt["partition_by_node"]["A7"]["ari"],
        "a8_coh": mt["partition_by_node"]["A8"]["reference_cohesion"],
        "a8_sF1": d3_a8["signed_f1"],
        "a7_sF1": d3_a7["signed_f1"],
        "gm_dcs_prec": dcs_a5,
        "gm_dcs_cov": dcs_a5_cov,
        "mt_cov": mt["medicago_marker_coverage_a8"],
        "lgo_ari": mt["robustness"]["lgo_glycine_drop_ari"],
        "determinism": mt["robustness"]["determinism_pass"],
    }


def main() -> int:
    SCORED.mkdir(parents=True, exist_ok=True)
    coll = CACHE / "coll"
    r9g = CACHE / "multigenome_9g_no_glycine_k8_orthquota"
    r9g_k4 = CACHE / "multigenome_9g_no_glycine_k4_orthquota"

    configs = [
        ("10g_k8_oq_clsb_span_rec", "10g", CACHE / "multigenome_k8_orthquota", dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=120, block_atom_order="medoid", compare_9g_run_dir=r9g if r9g.is_dir() else None, check_determinism=True, write_export=True)),
        ("10g_k8_oq_clsb_span_rec_ref", "10g", CACHE / "multigenome_k8_orthquota", dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=120, block_atom_order="reference", compare_9g_run_dir=r9g if r9g.is_dir() else None, check_determinism=True)),
        ("10g_k8_oq_clsb_span", "10g", CACHE / "multigenome_k8_orthquota", dict(use_clsb=True, use_spanning=True, outgroup_recovery=False, min_block_columns=120, block_atom_order="medoid")),
        ("10g_k8_oq_m200", "10g", CACHE / "multigenome_k8_orthquota", dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=200, block_atom_order="medoid")),
        ("10g_k8_oq_nospan", "10g", CACHE / "multigenome_k8_orthquota", dict(use_clsb=True, use_spanning=False, outgroup_recovery=False, min_block_columns=120, block_atom_order="medoid")),
        ("10g_k8_oq_noclsb", "10g", CACHE / "multigenome_k8_orthquota", dict(use_clsb=False, use_spanning=False, outgroup_recovery=False, min_block_columns=120, block_atom_order="medoid")),
        ("10g_k4_oq_clsb_span_rec", "10g", CACHE / "multigenome_k4_orthquota", dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=120, block_atom_order="medoid", compare_9g_run_dir=r9g_k4 if r9g_k4.is_dir() else None, check_determinism=True)),
        ("10g_k8_oq_legacy_msu", "10g", CACHE / "multigenome_k8_orthquota", dict(skeleton="msu", check_determinism=True)),
        ("10g_k8_dn_clsb_span_rec", "10g", CACHE / "multigenome_k8_density_d0p5", dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=120, block_atom_order="medoid", check_determinism=True)),
        ("10g_k4_dn_clsb_span_rec", "10g", CACHE / "multigenome_k4_density_d0p5", dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=120, block_atom_order="medoid")),
        ("10g_k8_dn_legacy_msu", "10g", CACHE / "multigenome_k8_density_d0p5", dict(skeleton="msu")),
        ("9g_no_glycine_k8_oq", "9g_no_glycine", r9g, dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=120, block_atom_order="medoid", check_determinism=True)),
        ("9g_no_glycine_k4_oq", "9g_no_glycine", r9g_k4, dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=120, block_atom_order="medoid", check_determinism=True)),
    ]

    rows = []
    for tag, panel, rdir, kwargs in configs:
        if not rdir.is_dir():
            continue
        with warnings.catch_warnings():
            if kwargs.get("block_atom_order") == "reference":
                warnings.simplefilter("ignore", DeprecationWarning)
            rep = evaluate_legume_run(
                rdir,
                tag=tag,
                panel=panel,
                coll_dir=coll,
                out_dir=SCORED / tag,
                **kwargs,
            )
        rows.append(summarize(rep))

    primary_export = SCORED / "10g_k8_oq_clsb_span_rec/standard_export"
    if primary_export.is_dir():
        rt = evaluate_legume_run(
            None,
            tag="10g_k8_oq_roundtrip",
            panel="10g",
            export_dir=primary_export,
            out_dir=SCORED / "10g_k8_oq_roundtrip",
        )
        orig = json.loads((SCORED / "10g_k8_oq_clsb_span_rec/rubric_report.json").read_text())
        for dim in ("D1_block_purity", "D2_ancestral_partition", "D3_adjacency_and_orientation", "D4_wgd_dcs_and_panlegume_landmarks"):
            assert rt["scores"][dim]["score"] == orig["scores"][dim]["score"], (
                f"round-trip mismatch in {dim}: {rt['scores'][dim]} vs {orig['scores'][dim]}"
            )
        print("Round-trip standard_export verification: EXACT MATCH across D1-D4!", flush=True)

    rows.sort(key=lambda r: (0 if r["panel"] == "10g" else 1, 0 if r["status"] == "VALID" else 1, -float(r["RI_100"])))
    fields = list(rows[0])
    with (SCORED / "scoreboard.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    (SCORED / "scoreboard.json").write_text(
        json.dumps({"rubric_version": "legume_ren2019_v1.0", "rows": rows}, indent=2) + "\n",
        encoding="utf-8",
    )
    for r in rows:
        print(
            f"[{r['status']:7s}] {r['tag']:27s} ({r['panel']:13s}) RI={r['RI_100']:6.2f} "
            f"D1={r['D1_20']:5.2f} D2={r['D2_25']:5.2f} D3={r['D3_25']:5.2f} "
            f"D4={r['D4']:5.2f}/{r['D4_max']:.0f} D5={r['D5']:4.2f}/{r['D5_max']:.0f} "
            f"CAR={r['a8_car']}/{r['a7_car']} cov={r['s1_cov']:.3f} ARI={r['a8_ari']:.3f}/{r['a7_ari']:.3f} "
            f"sF1={r['a8_sF1']} DCS={r['gm_dcs_prec']}({r['gm_dcs_cov']}) Mt={r['mt_cov']:.3f} LGO={r['lgo_ari']}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
