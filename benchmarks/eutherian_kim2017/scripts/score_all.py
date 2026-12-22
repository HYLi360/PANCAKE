#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Score the full PANCAKE eutherian_kim2017 matrix and verify standard_export
round-trip equivalence across D1-D4."""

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
SCORED = BENCH / "results/scored"
SCRIPTS = BENCH / "scripts"

if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from score_rubric import evaluate_eutherian_run  # noqa: E402


def summarize(rep: dict) -> dict:
    sc = rep["scores"]
    mt = rep["metrics"]
    d3_eut = mt["adjacencies_sf_order"]["EUT"]
    p_eut = mt["partition_by_node"]["EUT"]
    p_bor = mt["partition_by_node"]["BOR"]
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
        "D1_2_8": sc["D1_block_purity"]["D1_2_three_superorder_coassignment"],
        "D2_25": sc["D2_ancestral_partition"]["score"],
        "D3_25": sc["D3_adjacency_and_orientation"]["score"],
        "D4_20": sc["D4_fish_cytogenetics_and_eutherian_landmarks"]["score"],
        "D5": sc["D5_cohesion_and_robustness"]["score"],
        "D5_max": sc["D5_cohesion_and_robustness"]["max_evaluable"],
        "eut_car": mt["eut_n_car"],
        "huc_car": mt["huc_n_car"],
        "eut_cov": mt["eut_sf_human_gene_coverage"],
        "blk_pur": mt["chrom16_eutherian_block_purity"],
        "eut_raw_ari": p_eut["raw_racf_ari"],
        "eut_cur_ari": p_eut.get("curated_ari", "unknown"),
        "bor_raw_ari": p_bor["raw_racf_ari"],
        "eut_sF1": d3_eut["signed_f1"],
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

    configs = [
        ("21g_k8_oq_clsb_span_rec", "21g", r_oq, dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=120, block_atom_order="medoid", compare_20g_run_dir=r_20g if r_20g.is_dir() else None, check_determinism=True, write_export=True)),
        ("21g_k8_oq_clsb_span_rec_ref", "21g", r_oq, dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=120, block_atom_order="reference", compare_20g_run_dir=r_20g if r_20g.is_dir() else None, check_determinism=True)),
        ("21g_k8_oq_clsb_span", "21g", r_oq, dict(use_clsb=True, use_spanning=True, outgroup_recovery=False, min_block_columns=120, block_atom_order="medoid")),
        ("21g_k8_oq_m200", "21g", r_oq, dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=200, block_atom_order="medoid")),
        ("21g_k8_oq_nospan", "21g", r_oq, dict(use_clsb=True, use_spanning=False, outgroup_recovery=False, min_block_columns=120, block_atom_order="medoid")),
        ("21g_k8_oq_noclsb", "21g", r_oq, dict(use_clsb=False, use_spanning=False, outgroup_recovery=False, min_block_columns=120, block_atom_order="medoid")),
        ("21g_k8_dn_clsb_span_rec", "21g", r_dn, dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=120, block_atom_order="medoid", check_determinism=True)),
        ("21g_k8_dn_m200", "21g", r_dn, dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=200, block_atom_order="medoid")),
        ("21g_k8_oq_legacy_msu", "21g", r_oq, dict(skeleton="msu", check_determinism=True)),
        ("21g_k8_dn_legacy_msu", "21g", r_dn, dict(skeleton="msu")),
        ("20g_no_gallus_k8_oq", "20g_no_gallus", r_20g, dict(use_clsb=True, use_spanning=True, outgroup_recovery=True, min_block_columns=120, block_atom_order="medoid", check_determinism=True)),
    ]

    rows = []
    for tag, panel, rdir, kwargs in configs:
        if not rdir.is_dir():
            continue
        with warnings.catch_warnings():
            if kwargs.get("block_atom_order") == "reference":
                warnings.simplefilter("ignore", DeprecationWarning)
            rep = evaluate_eutherian_run(
                rdir,
                tag=tag,
                panel=panel,
                coll_dir=coll,
                out_dir=SCORED / tag,
                **kwargs,
            )
        rows.append(summarize(rep))

    primary_export = SCORED / "21g_k8_oq_clsb_span_rec/standard_export"
    if primary_export.is_dir():
        rt = evaluate_eutherian_run(
            None,
            tag="21g_k8_oq_roundtrip",
            panel="21g",
            export_dir=primary_export,
            out_dir=SCORED / "21g_k8_oq_roundtrip",
        )
        orig = json.loads((SCORED / "21g_k8_oq_clsb_span_rec/rubric_report.json").read_text())
        for dim in (
            "D1_block_purity",
            "D2_ancestral_partition",
            "D3_adjacency_and_orientation",
            "D4_fish_cytogenetics_and_eutherian_landmarks",
        ):
            assert rt["scores"][dim]["score"] == orig["scores"][dim]["score"], (
                f"round-trip mismatch in {dim}: {rt['scores'][dim]} vs {orig['scores'][dim]}"
            )
        print("Round-trip standard_export verification: EXACT MATCH across D1-D4!", flush=True)

    rows.sort(key=lambda r: (0 if r["panel"] == "21g" else 1, 0 if r["status"] == "VALID" else 1, -float(r["RI_100"])))
    fields = list(rows[0])
    with (SCORED / "scoreboard.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    (SCORED / "scoreboard.json").write_text(
        json.dumps({"rubric_version": "eutherian_kim2017_v1.0", "rows": rows}, indent=2) + "\n",
        encoding="utf-8",
    )
    for r in rows:
        print(
            f"[{r['status']:7s}] {r['tag']:28s} ({r['panel']:13s}) RI={r['RI_100']:6.2f} "
            f"D1={r['D1_20']:5.2f} D2={r['D2_25']:5.2f} D3={r['D3_25']:5.2f} "
            f"D4={r['D4_20']:5.2f} D5={r['D5']:4.2f}/{r['D5_max']:.0f} "
            f"CAR={r['eut_car']}/{r['huc_car']} cov={r['eut_cov']:.3f} "
            f"ARI={r['eut_raw_ari']:.3f}/{r['eut_cur_ari']} sF1={r['eut_sF1']} "
            f"fish={r['fish14']} hsa2={r['hsa2_sep']} ogDrop={r['og_drop_ari']}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
