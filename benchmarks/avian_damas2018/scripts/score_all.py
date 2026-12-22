#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Score the full PANCAKE avian_damas2018 matrix and verify standard_export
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
CACHE = Path(os.environ.get("AVIAN_CACHE", str(STORAGE / "avian_damas2018")))
SCORED = BENCH / "results/scored"
SCRIPTS = BENCH / "scripts"

if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from score_rubric import evaluate_avian_run  # noqa: E402


def summarize(rep: dict) -> dict:
    sc = rep["scores"]
    mt = rep["metrics"]
    d3_avi = mt["adjacencies_marker_order"]["AVI"]
    p_avi = mt["partition_by_node"]["AVI"]
    p_euf = mt["partition_by_node"].get("EUF")
    t_mac = mt["tiers"]["macro"]
    t_mic = mt["tiers"]["micro_damas"]
    t_vgp6 = mt["tiers"]["vgp_core6"]
    t_vgp11 = mt["tiers"]["vgp_all11"]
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
        "D4": sc["D4_microchromosomes_and_avian_landmarks"]["score"],
        "D4_max": sc["D4_microchromosomes_and_avian_landmarks"]["max_evaluable"],
        "D5": sc["D5_cohesion_and_robustness"]["score"],
        "D5_max": sc["D5_cohesion_and_robustness"]["max_evaluable"],
        "avi_car": mt["avi_n_car"],
        "euf_car": mt["euf_n_car"],
        "orth_cov": mt["avi_ortholog_coverage"],
        "blk_pur": mt["chrom_bird_block_purity"],
        "avi_ari": p_avi["ari"],
        "euf_ari": p_euf["ari"] if p_euf else "unknown",
        "avi_sF1": d3_avi["signed_f1"],
        "damas_mac": f"{t_mac['n_recovered']}/{t_mac['n_total']}",
        "damas_mic": f"{t_mic['n_recovered']}/{t_mic['n_total']}",
        "vgp6": f"{t_vgp6['n_recovered']}/{t_vgp6['n_total']}",
        "vgp11": f"{t_vgp11['n_recovered']}/{t_vgp11['n_total']}",
        "lm1": mt["landmarks"]["lm1_euf_avi1_fission"]["score"],
        "scaff_drop_ari": mt["robustness"]["scaffold_drop_ari"],
        "determinism": mt["robustness"]["determinism_pass"],
    }


def main() -> int:
    SCORED.mkdir(parents=True, exist_ok=True)
    coll = CACHE / "coll_view"
    runs = CACHE / "runs"

    r_full_k8_oq = runs / "multigenome_full_k8_orthquota"
    r_full_k4_oq = runs / "multigenome_full_k4_orthquota"
    r_full_k8_dn = runs / "multigenome_full_k8_density"
    r_full_k4_dn = runs / "multigenome_full_k4_density"
    r_chr_k8_oq = runs / "multigenome_chrom_k8_orthquota"
    r_chr_k4_oq = runs / "multigenome_chrom_k4_orthquota"
    r_hs_k8_oq = runs / "multigenome_highscaff_k8_orthquota"

    configs = [
        ("full_k8_oq_m120_rec", "full", r_full_k8_oq, dict(min_block_columns=120, outgroup_recovery=True, scaffold_mode="auto", block_atom_order="medoid", compare_chrom_run_dir=r_chr_k8_oq, check_determinism=True, write_export=True)),
        ("full_k8_oq_m120_rec_ref", "full", r_full_k8_oq, dict(min_block_columns=120, outgroup_recovery=True, scaffold_mode="auto", block_atom_order="reference", compare_chrom_run_dir=r_chr_k8_oq, check_determinism=True)),
        ("full_k8_oq_m120_auto", "full", r_full_k8_oq, dict(min_block_columns=120, outgroup_recovery=False, scaffold_mode="auto", block_atom_order="medoid")),
        ("full_k8_oq_m60_rec", "full", r_full_k8_oq, dict(min_block_columns=60, outgroup_recovery=True, scaffold_mode="auto", block_atom_order="medoid")),
        ("full_k8_oq_m30_rec", "full", r_full_k8_oq, dict(min_block_columns=30, outgroup_recovery=True, scaffold_mode="auto", block_atom_order="medoid", compare_chrom_run_dir=r_chr_k8_oq, check_determinism=True)),
        ("full_k8_oq_m30_nospan", "full", r_full_k8_oq, dict(min_block_columns=30, use_spanning=False, outgroup_recovery=False, scaffold_mode="auto", block_atom_order="medoid")),
        ("full_k8_oq_m30_noclsb", "full", r_full_k8_oq, dict(min_block_columns=30, use_clsb=False, use_spanning=False, outgroup_recovery=False, scaffold_mode="auto", block_atom_order="medoid")),
        ("full_k8_oq_m30_scaff_disabled", "full", r_full_k8_oq, dict(min_block_columns=30, outgroup_recovery=True, scaffold_mode="disabled", block_atom_order="medoid")),
        ("full_k4_oq_m120_rec", "full", r_full_k4_oq, dict(min_block_columns=120, outgroup_recovery=True, scaffold_mode="auto", block_atom_order="medoid", compare_chrom_run_dir=r_chr_k4_oq, check_determinism=True)),
        ("full_k4_oq_m30_rec", "full", r_full_k4_oq, dict(min_block_columns=30, outgroup_recovery=True, scaffold_mode="auto", block_atom_order="medoid", compare_chrom_run_dir=r_chr_k4_oq, check_determinism=True)),
        ("full_k8_dn_m120_rec", "full", r_full_k8_dn, dict(min_block_columns=120, outgroup_recovery=True, scaffold_mode="auto", block_atom_order="medoid", check_determinism=True)),
        ("full_k4_dn_m30_rec", "full", r_full_k4_dn, dict(min_block_columns=30, outgroup_recovery=True, scaffold_mode="auto", block_atom_order="medoid")),
        ("full_k8_oq_legacy_msu", "full", r_full_k8_oq, dict(skeleton="msu", check_determinism=True)),
        ("chrom_k8_oq_m120_rec", "chrom_only", r_chr_k8_oq, dict(min_block_columns=120, outgroup_recovery=True, scaffold_mode="auto", block_atom_order="medoid", check_determinism=True)),
        ("chrom_k8_oq_m30_rec", "chrom_only", r_chr_k8_oq, dict(min_block_columns=30, outgroup_recovery=True, scaffold_mode="auto", block_atom_order="medoid", check_determinism=True)),
        ("chrom_k4_oq_m120_rec", "chrom_only", r_chr_k4_oq, dict(min_block_columns=120, outgroup_recovery=True, scaffold_mode="auto", block_atom_order="medoid", check_determinism=True)),
        ("chrom_k4_oq_m30_rec", "chrom_only", r_chr_k4_oq, dict(min_block_columns=30, outgroup_recovery=True, scaffold_mode="auto", block_atom_order="medoid", check_determinism=True)),
        ("highscaff_k8_oq_m30_auto", "high_scaffold", r_hs_k8_oq, dict(min_block_columns=30, outgroup_recovery=True, scaffold_mode="auto", block_atom_order="medoid")),
        ("damas70_k8_oq_m30_auto", "damas70", r_full_k8_oq, dict(min_block_columns=30, outgroup_recovery=True, scaffold_mode="auto", block_atom_order="medoid")),
    ]

    rows = []
    for tag, panel, rdir, kwargs in configs:
        if not rdir.is_dir():
            continue
        with warnings.catch_warnings():
            if kwargs.get("block_atom_order") == "reference":
                warnings.simplefilter("ignore", DeprecationWarning)
            rep = evaluate_avian_run(
                rdir,
                tag=tag,
                panel=panel,
                coll_dir=coll,
                out_dir=SCORED / tag,
                **kwargs,
            )
        rows.append(summarize(rep))

    primary_export = SCORED / "full_k8_oq_m120_rec/standard_export"
    if primary_export.is_dir():
        rt = evaluate_avian_run(
            None,
            tag="full_k8_oq_m120_roundtrip",
            panel="full",
            export_dir=primary_export,
            out_dir=SCORED / "full_k8_oq_m120_roundtrip",
        )
        orig = json.loads((SCORED / "full_k8_oq_m120_rec/rubric_report.json").read_text())
        for dim in (
            "D1_block_purity",
            "D2_ancestral_partition",
            "D3_adjacency_and_orientation",
            "D4_microchromosomes_and_avian_landmarks",
        ):
            assert rt["scores"][dim]["score"] == orig["scores"][dim]["score"], (
                f"round-trip mismatch in {dim}: {rt['scores'][dim]} vs {orig['scores'][dim]}"
            )
        print("Round-trip standard_export verification: EXACT MATCH across D1-D4!", flush=True)

    panel_rank = {"full": 0, "chrom_only": 1, "high_scaffold": 2, "damas70": 3}
    rows.sort(key=lambda r: (panel_rank.get(r["panel"], 9), 0 if r["status"] == "VALID" else 1, -float(r["RI_100"])))
    fields = list(rows[0])
    with (SCORED / "scoreboard.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    (SCORED / "scoreboard.json").write_text(
        json.dumps({"rubric_version": "avian_damas2018_v1.0", "rows": rows}, indent=2) + "\n",
        encoding="utf-8",
    )
    for r in rows:
        print(
            f"[{r['status']:7s}] {r['tag']:30s} ({r['panel']:13s}) RI={r['RI_100']:6.2f} "
            f"D1={r['D1_20']:5.2f} D2={r['D2_25']:5.2f} D3={r['D3_25']:5.2f} "
            f"D4={r['D4']:5.2f}/{r['D4_max']:.0f} D5={r['D5']:4.2f}/{r['D5_max']:.0f} "
            f"CAR={r['avi_car']}/{r['euf_car']} cov={r['orth_cov']:.3f} ARI={r['avi_ari']:.3f}/{r['euf_ari']} "
            f"sF1={r['avi_sF1']} vgp6={r['vgp6']} lm1={r['lm1']} scDrop={r['scaff_drop_ari']}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
