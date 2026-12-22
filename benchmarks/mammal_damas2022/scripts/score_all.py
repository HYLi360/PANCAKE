#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Score the PANCAKE mammal_damas2022 ablation & scaling matrix under
mammal_damas2022_v1.0 + RI_100 and verify exact D1-D4 standard_export round-trip."""

from __future__ import annotations

import csv
import json
import os
import sys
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
CACHE = STORAGE / "mammal_damas2022" / "cache"
SHARED = STORAGE / "shared_vertebrates"

if str(BENCH / "scripts") not in sys.path:
    sys.path.insert(0, str(BENCH / "scripts"))

from score_rubric import load_reference, score_run  # noqa: E402


def main() -> int:
    out_root = BENCH / "results/scored"
    out_root.mkdir(parents=True, exist_ok=True)
    ref = load_reference()
    coll_dir = SHARED / "coll"

    run_oq = CACHE / "multigenome_full_k8_orthquota"
    run_dn = CACHE / "multigenome_full_k8_density_d0p5"
    run_sp = CACHE / "multigenome_full_sparse_clade_hub_k8_orthquota"
    run_d25 = CACHE / "multigenome_full_k8_orthquota_d0p25"
    run_noiso = CACHE / "multigenome_full_k8_orthquota_noiso"
    run_n24 = CACHE / "multigenome_n24_chr_k8_orthquota"

    configs = [
        # Primary full 34g configs (with n24_chr stability + determinism + standard_export)
        {
            "label": "full_k8_oq_clsb_span_rec",
            "run_dir": run_oq,
            "panel": "full",
            "skeleton": "contiguous",
            "use_clsb": True,
            "use_spanning": True,
            "outgroup_recovery": True,
            "min_block_columns": 120,
            "block_atom_order": "medoid",
            "stability_run_dir": run_n24,
            "check_determinism": True,
            "write_export": True,
        },
        {
            "label": "full_k8_oq_clsb_span_rec_ref",
            "run_dir": run_oq,
            "panel": "full",
            "skeleton": "contiguous",
            "use_clsb": True,
            "use_spanning": True,
            "outgroup_recovery": True,
            "min_block_columns": 120,
            "block_atom_order": "reference",
            "stability_run_dir": run_n24,
            "check_determinism": True,
            "write_export": False,
        },
        {
            "label": "full_k8_dn_clsb_span_rec",
            "run_dir": run_dn,
            "panel": "full",
            "skeleton": "contiguous",
            "use_clsb": True,
            "use_spanning": True,
            "outgroup_recovery": True,
            "min_block_columns": 120,
            "block_atom_order": "medoid",
            "stability_run_dir": run_n24,
            "check_determinism": True,
            "write_export": True,
        },
        {
            "label": "full_sparse_clade_hub_k8_oq",
            "run_dir": run_sp,
            "panel": "full",
            "skeleton": "contiguous",
            "use_clsb": True,
            "use_spanning": True,
            "outgroup_recovery": True,
            "min_block_columns": 120,
            "block_atom_order": "medoid",
            "stability_run_dir": run_n24,
            "check_determinism": True,
            "write_export": True,
        },
        # Ablations on full 34g
        {
            "label": "full_k8_oq_nospan",
            "run_dir": run_oq,
            "panel": "full",
            "skeleton": "contiguous",
            "use_clsb": True,
            "use_spanning": False,
            "outgroup_recovery": False,
            "min_block_columns": 120,
            "block_atom_order": "medoid",
            "stability_run_dir": None,
            "check_determinism": False,
            "write_export": False,
        },
        {
            "label": "full_k8_oq_noclsb",
            "run_dir": run_oq,
            "panel": "full",
            "skeleton": "contiguous",
            "use_clsb": False,
            "use_spanning": False,
            "outgroup_recovery": False,
            "min_block_columns": 120,
            "block_atom_order": "medoid",
            "stability_run_dir": None,
            "check_determinism": False,
            "write_export": False,
        },
        {
            "label": "full_k8_oq_d0p25",
            "run_dir": run_d25,
            "panel": "full",
            "skeleton": "contiguous",
            "use_clsb": True,
            "use_spanning": True,
            "outgroup_recovery": True,
            "min_block_columns": 120,
            "block_atom_order": "medoid",
            "stability_run_dir": None,
            "check_determinism": False,
            "write_export": False,
        },
        {
            "label": "full_k8_oq_noiso",
            "run_dir": run_noiso,
            "panel": "full",
            "skeleton": "contiguous",
            "use_clsb": True,
            "use_spanning": True,
            "outgroup_recovery": True,
            "min_block_columns": 120,
            "block_atom_order": "medoid",
            "stability_run_dir": None,
            "check_determinism": False,
            "write_export": False,
        },
        {
            "label": "full_k8_oq_legacy_msu",
            "run_dir": run_oq,
            "panel": "full",
            "skeleton": "msu",
            "use_clsb": False,
            "use_spanning": False,
            "outgroup_recovery": False,
            "min_block_columns": 120,
            "block_atom_order": "medoid",
            "stability_run_dir": None,
            "check_determinism": False,
            "write_export": False,
        },
        # Scaffold-drop 25 chr-level panel
        {
            "label": "n24_chr_k8_oq_clsb_span_rec",
            "run_dir": run_n24,
            "panel": "n24_chr",
            "skeleton": "contiguous",
            "use_clsb": True,
            "use_spanning": True,
            "outgroup_recovery": True,
            "min_block_columns": 120,
            "block_atom_order": "medoid",
            "stability_run_dir": None,
            "check_determinism": True,
            "write_export": True,
        },
    ]

    reports = []
    rows = []
    for cfg in configs:
        if not cfg["run_dir"].is_dir():
            print(f"SKIP missing {cfg['run_dir']}", flush=True)
            continue
        out_dir = out_root / cfg["label"]
        rep = score_run(
            run_dir=cfg["run_dir"],
            panel=cfg["panel"],
            skeleton=cfg["skeleton"],
            coll_dir=coll_dir,
            use_clsb=cfg["use_clsb"],
            use_spanning=cfg["use_spanning"],
            outgroup_recovery=cfg["outgroup_recovery"],
            min_block_columns=cfg["min_block_columns"],
            block_atom_order=cfg["block_atom_order"],
            stability_run_dir=cfg["stability_run_dir"],
            check_determinism=cfg["check_determinism"],
            write_export=cfg["write_export"],
            out_dir=out_dir,
            label=cfg["label"],
            ref=ref,
        )
        reports.append(rep)
        sc = rep["scores"]
        m2 = rep["metrics"]["D2"]["by_node"]
        m3 = rep["metrics"]["D3"]
        m4 = rep["metrics"]["D4"]
        m5 = rep["metrics"]["D5"]
        rows.append(
            {
                "label": cfg["label"],
                "panel": cfg["panel"],
                "status": rep["status"],
                "RI_100": f"{sc['RI_100']:.2f}",
                "RI_raw": f"{sc['RI_raw']:.2f}/{sc['RI_max']:.0f}",
                "native_100": f"{sc['native_100']:.2f}",
                "D1": f"{sc['D1']:.2f}",
                "D1_2": f"{sc['D1_2_four_clade_coassignment']:.2f}",
                "D2": f"{sc['D2']:.2f}",
                "D3": f"{sc['D3']:.2f}",
                "D4": f"{sc['D4']:.2f}",
                "D5": f"{sc['D5']:.2f}",
                "aMAM_cov": f"{rep['gate0']['G3_min_anchor_coverage']['aMAM_human_gene_coverage']:.4f}",
                "aEUT_cov": f"{rep['gate0']['G3_min_anchor_coverage']['aEUT_human_gene_coverage']:.4f}",
                "aMAM_CAR": m2["aMAM"]["n_cars"],
                "aEUT_CAR": m2["aEUT"]["n_cars"],
                "aMAM_racfARI": f"{m2['aMAM']['raw_racf_ari']:.4f}",
                "aEUT_ARI": f"{m2['aEUT']['curated_ari']:.4f}",
                "aBOR_ARI": f"{m2['aBOR']['curated_ari']:.4f}",
                "aPRT_ARI": f"{m2['aPRT']['curated_ari']:.4f}",
                "msHSB_sF1": f"{m3['weighted_signed_f1']:.4f}",
                "msHSB_ori": f"{m3['weighted_ori_concordance']:.4f}",
                "msHSB_car": f"{m4['mshsb_integrity']['single_car_rate']:.4f}",
                "T1_coh": f"{m4['table1_single_gga']['mean_cohesion']:.4f}",
                "HSA2_sep": f"{m4['hsa2_separation']['n_separated']}/{m4['hsa2_separation']['n_nodes']}",
                "scDrop_ARI": (
                    f"{m5['stability_n24_chr']['mean_ari']:.4f}"
                    if m5["stability_n24_chr"].get("status") == "evaluated"
                    else "n/a"
                ),
            }
        )
        print(
            f"{cfg['label']:32s} {rep['status']:7s} RI={sc['RI_100']:6.2f} "
            f"D1.2={sc['D1_2_four_clade_coassignment']:4.2f} D2={sc['D2']:5.2f} "
            f"D3={sc['D3']:5.2f} D4={sc['D4']:5.2f} D5={sc['D5']:5.2f} | "
            f"aEUT_CAR={m2['aEUT']['n_cars']} aEUT_ARI={m2['aEUT']['curated_ari']:.3f} "
            f"aMAM_rARI={m2['aMAM']['raw_racf_ari']:.3f} sF1={m3['weighted_signed_f1']:.3f}",
            flush=True,
        )

    # Exact D1-D4 round-trip assertion on primary standard_export
    prim_dir = out_root / "full_k8_oq_clsb_span_rec"
    prim_native = json.loads((prim_dir / "score.json").read_text(encoding="utf-8"))
    prim_rt = score_run(
        export_dir=prim_dir / "standard_export",
        panel="full",
        stability_export_dir=out_root / "n24_chr_k8_oq_clsb_span_rec" / "standard_export",
        external_determinism="exact",
        label="full_k8_oq_roundtrip",
        ref=ref,
    )
    for k in (
        "D1_2_four_clade_coassignment",
        "D2",
        "D3",
        "D4",
        "D5",
        "RI_100",
    ):
        v_nat = prim_native["scores"][k]
        v_rt = prim_rt["scores"][k]
        assert abs(v_nat - v_rt) <= 1e-4, f"Round-trip mismatch on {k}: native={v_nat} vs export={v_rt}"
    print(
        f"ROUND-TRIP VERIFIED EXACT: full_k8_oq native RI_100={prim_native['scores']['RI_100']:.4f} "
        f"== standard_export RI_100={prim_rt['scores']['RI_100']:.4f}",
        flush=True,
    )

    fields = list(rows[0].keys())
    with (out_root / "scoreboard.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    (out_root / "scoreboard.json").write_text(
        json.dumps({"rubric_version": "mammal_damas2022_v1.0", "runs": reports}, indent=2) + "\n",
        encoding="utf-8",
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
