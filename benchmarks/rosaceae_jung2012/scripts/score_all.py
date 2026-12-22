#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Run the Rosaceae rubric scoring matrix across mainline contiguous and legacy MSU runs."""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1]
REPO = BENCH.parents[2]
CACHE = REPO / "data/_cache/rosaceae_jung2012"
SCORED = BENCH / "results/scored"

if str(BENCH / "scripts") not in sys.path:
    sys.path.insert(0, str(BENCH / "scripts"))
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from evaluate_structure import evaluate_pancake_run  # noqa: E402

MATRIX = [
    ("contig_k4_d0_m120", "multigenome_k4_d0", "contiguous", 120, None, True, "multigenome_k4_3g_d0", True),
    ("contig_k4_d0_m210", "multigenome_k4_d0", "contiguous", 210, None, True, "multigenome_k4_3g_d0", True),
    ("contig_k4_d0_m60", "multigenome_k4_d0", "contiguous", 60, None, True, "multigenome_k4_3g_d0", False),
    ("contig_k8_d0_m120", "multigenome_k8_d0", "contiguous", 120, None, True, None, True),
    ("contig_k8_d0_m120_blind", "multigenome_k8_d0", "contiguous", 120, None, False, None, False),
    ("contig_k8_d0_m60", "multigenome_k8_d0", "contiguous", 60, None, True, None, False),
    ("contig_k120_d05_m120", "multigenome_k120", "contiguous", 120, None, True, None, False),
    ("msu_k4_d0_m210", "multigenome_k4_d0", "msu", 210, 45, True, "multigenome_k4_3g_d0", True),
    ("msu_k4_d0_m70_l20", "multigenome_k4_d0", "msu", 70, 20, True, None, False),
    ("msu_k8_d0_m120", "multigenome_k8_d0", "msu", 120, 45, True, None, True),
    ("msu_k120_d05_m120", "multigenome_k120", "msu", 120, 45, True, None, False),
]


def main() -> int:
    SCORED.mkdir(parents=True, exist_ok=True)
    rows = []
    for tag, run_name, skel, m, ml, use_ploidy, g3_name, check_det in MATRIX:
        run_dir = CACHE / run_name
        g3_dir = (CACHE / g3_name) if g3_name else None
        rep = evaluate_pancake_run(
            run_dir,
            tag=tag,
            skeleton=skel,
            min_block_columns=m,
            min_locus_columns=ml,
            use_ploidy=use_ploidy,
            compare_3g_run_dir=g3_dir,
            check_determinism=check_det,
            block_atom_order="reference",
            out_dir=SCORED / tag,
        )
        sc = rep["scores"]
        mt = rep["metrics"]
        print(
            f"[{rep['status']:7s}] {tag:24s} | Norm100={sc['normalized_100']:6.2f} "
            f"| D1={sc['D1_block_purity']['score']:5.2f}/20 D2={sc['D2_ancestral_partition']['score']:5.2f}/25 "
            f"D3={sc['D3_adjacency_and_orientation']['score']:5.2f}/25 D4={sc['D4_polyploidy_and_landmarks']['score']:5.2f}/20 "
            f"D5={sc['D5_cohesion_and_robustness']['score']:4.2f}/{sc['D5_cohesion_and_robustness']['max_evaluable']:.0f} "
            f"| CAR={mt['root_n_car']:2d} 3g_cov={mt['cross_genus_orthologs']['coverage']:.1%} "
            f"ARK9_ARI={mt['ark9_curated']['clustering']['ari']}"
        )
        rows.append(
            {
                "tag": tag,
                "skeleton": skel,
                "use_ploidy": int(use_ploidy),
                "status": rep["status"],
                "gate0_g1": int(rep["gate0"]["G1_graph_invariants"]["pass"]),
                "gate0_g2": int(rep["gate0"]["G2_extant_chromosomes"]["pass"]),
                "gate0_g3": int(rep["gate0"]["G3_min_anchor_coverage"]["pass"]),
                "normalized_100": sc["normalized_100"],
                "ranked_score": sc["ranked_score"],
                "D1_20": sc["D1_block_purity"]["score"],
                "D2_25": sc["D2_ancestral_partition"]["score"],
                "D3_25": sc["D3_adjacency_and_orientation"]["score"],
                "D4_20": sc["D4_polyploidy_and_landmarks"]["score"],
                "D5": sc["D5_cohesion_and_robustness"]["score"],
                "D5_max": sc["D5_cohesion_and_robustness"]["max_evaluable"],
                "root_n_car": mt["root_n_car"],
                "three_genus_cov": mt["cross_genus_orthologs"]["coverage"],
                "ingroup_blk_purity": mt["diploid_block_purity"]["weighted_block_purity"],
                "ark9_ari": mt["ark9_curated"]["clustering"]["ari"],
                "jung2012_raw_ari": rep["diagnostics_zero_weight"]["jung2012_fig4_raw_clustering"]["ari"],
                "rbh_wgd_acc": mt["wgd_and_landmarks"]["rbh_wgd_479_same_car_rate"],
                "rbh_wgd_cov": mt["wgd_and_landmarks"]["rbh_wgd_479_coverage"],
                "s1_wgd_acc": mt["wgd_and_landmarks"]["wgd_dcs_565_same_car_rate"],
                "s1_wgd_cov": mt["wgd_and_landmarks"]["wgd_dcs_565_coverage"],
                "n_chimeric_edges": mt["adjacencies_rosaceae"]["n_chimeric_cross_ark9"],
                "lmo_ari": mt["robustness"]["leave_malus_out_ari"],
                "determinism": mt["robustness"]["determinism_pass"],
            }
        )

    out_tsv = SCORED / "scoreboard.tsv"
    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    (SCORED / "scoreboard.json").write_text(
        json.dumps({"rubric_version": "rosaceae_jung2012_v1.0", "rows": rows}, indent=2) + "\n",
        encoding="utf-8",
    )
    print(f"wrote {out_tsv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
