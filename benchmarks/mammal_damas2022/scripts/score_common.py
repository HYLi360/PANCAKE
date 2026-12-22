#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Score PANCAKE and AGORA 3.1 (OrthoFinder 3.1.5 HOGs) side-by-side on the
exact same standard_export contract for mammal_damas2022 (full 34g + n24_chr 25g)."""

from __future__ import annotations

import csv
import hashlib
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
STORAGE = _resolve_data_root()
CACHE = STORAGE / "mammal_damas2022"

if str(BENCH / "scripts") not in sys.path:
    sys.path.insert(0, str(BENCH / "scripts"))

from score_rubric import load_reference, score_run  # noqa: E402


def verify_agora_native_determinism(workflow: str, panel: str) -> str:
    d1 = CACHE / "agora" / f"of_{workflow}_{panel}_rep1" / f"ancGenomes/{workflow}-workflow"
    d2 = CACHE / "agora" / f"of_{workflow}_{panel}_rep2" / f"ancGenomes/{workflow}-workflow"
    if not d1.is_dir() or not d2.is_dir():
        return "unknown"
    f1 = sorted(p.name for p in d1.glob("ancGenome.*.list*"))
    f2 = sorted(p.name for p in d2.glob("ancGenome.*.list*"))
    if not f1 or f1 != f2:
        return "failed"
    for name in f1:
        h1 = hashlib.sha256((d1 / name).read_bytes()).hexdigest()
        h2 = hashlib.sha256((d2 / name).read_bytes()).hexdigest()
        if h1 != h2:
            return "failed"
    return "exact"


def main() -> int:
    out_root = BENCH / "results/scored/common"
    out_root.mkdir(parents=True, exist_ok=True)
    ref = load_reference()

    pan_full_oq = BENCH / "results/scored/full_k8_oq_clsb_span_rec/standard_export"
    pan_full_dn = BENCH / "results/scored/full_k8_dn_clsb_span_rec/standard_export"
    pan_full_sp = BENCH / "results/scored/full_sparse_clade_hub_k8_oq/standard_export"
    pan_n24_oq = BENCH / "results/scored/n24_chr_k8_oq_clsb_span_rec/standard_export"

    ag_vert_full = CACHE / "agora/exports/of_vertebrates_full_rep1"
    ag_basic_full = CACHE / "agora/exports/of_basic_full_rep1"
    ag_vert_n24 = CACHE / "agora/exports/of_vertebrates_n24_chr_rep1"
    ag_basic_n24 = CACHE / "agora/exports/of_basic_n24_chr_rep1"

    entries = [
        # Full 34g
        ("PANCAKE_full_k8_oq", "full", pan_full_oq, pan_n24_oq, "exact"),
        ("PANCAKE_full_k8_dn", "full", pan_full_dn, pan_n24_oq, "exact"),
        ("PANCAKE_full_sparse_clade_hub", "full", pan_full_sp, pan_n24_oq, "exact"),
        (
            "AGORA_vertebrates_full",
            "full",
            ag_vert_full,
            ag_vert_n24 if ag_vert_n24.is_dir() else None,
            verify_agora_native_determinism("vertebrates", "full"),
        ),
        (
            "AGORA_basic_full",
            "full",
            ag_basic_full,
            ag_basic_n24 if ag_basic_n24.is_dir() else None,
            verify_agora_native_determinism("basic", "full"),
        ),
        # n24_chr 25g (chromosome-level)
        ("PANCAKE_n24_chr_k8_oq", "n24_chr", pan_n24_oq, None, "exact"),
        (
            "AGORA_vertebrates_n24_chr",
            "n24_chr",
            ag_vert_n24,
            None,
            verify_agora_native_determinism("vertebrates", "n24_chr"),
        ),
        (
            "AGORA_basic_n24_chr",
            "n24_chr",
            ag_basic_n24,
            None,
            verify_agora_native_determinism("basic", "n24_chr"),
        ),
    ]

    reports = []
    rows = []
    for label, panel, exp_dir, stab_dir, det in entries:
        if not exp_dir.is_dir():
            print(f"SKIP missing {label}: {exp_dir}", flush=True)
            continue
        rep = score_run(
            export_dir=exp_dir,
            panel=panel,
            stability_export_dir=stab_dir,
            external_determinism=det,
            out_dir=out_root / label,
            label=label,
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
                "label": label,
                "panel": panel,
                "status": rep["status"],
                "RI_100": f"{sc['RI_100']:.2f}",
                "RI_raw": f"{sc['RI_raw']:.2f}/{sc['RI_max']:.0f}",
                "D1_2": f"{sc['D1_2_four_clade_coassignment']:.2f}",
                "D2": f"{sc['D2']:.2f}",
                "D3": f"{sc['D3']:.2f}",
                "D4": f"{sc['D4']:.2f}",
                "D5": f"{sc['D5']:.2f}",
                "aMAM_cov": f"{rep['gate0']['G3_min_anchor_coverage']['aMAM_human_gene_coverage']:.4f}",
                "aEUT_cov": f"{rep['gate0']['G3_min_anchor_coverage']['aEUT_human_gene_coverage']:.4f}",
                "aMAM_CAR": m2["aMAM"]["n_cars"],
                "aEUT_CAR": m2["aEUT"]["n_cars"],
                "aMAM_rARI": f"{m2['aMAM']['raw_racf_ari']:.4f}",
                "aEUT_ARI": f"{m2['aEUT']['curated_ari']:.4f}",
                "aBOR_ARI": f"{m2['aBOR']['curated_ari']:.4f}",
                "aPRT_ARI": f"{m2['aPRT']['curated_ari']:.4f}",
                "msHSB_sF1": f"{m3['weighted_signed_f1']:.4f}",
                "msHSB_ori": f"{m3['weighted_ori_concordance']:.4f}",
                "msHSB_car": f"{m4['mshsb_integrity']['single_car_rate']:.4f}",
                "T1_coh": f"{m4['table1_single_gga']['mean_cohesion']:.4f}",
                "HSA2_sep": f"{m4['hsa2_separation']['n_separated']}/{m4['hsa2_separation']['n_nodes']}",
                "aEUT_subShare": f"{m5['aEUT_substantial_share']:.4f}",
                "scDrop_ARI": (
                    f"{m5['stability_n24_chr']['mean_ari']:.4f}"
                    if m5["stability_n24_chr"].get("status") == "evaluated"
                    else "n/a"
                ),
                "det": det,
            }
        )
        print(
            f"{label:32s} {rep['status']:7s} RI={sc['RI_100']:6.2f} "
            f"D1.2={sc['D1_2_four_clade_coassignment']:4.2f} D2={sc['D2']:5.2f} "
            f"D3={sc['D3']:5.2f} D4={sc['D4']:5.2f} D5={sc['D5']:5.2f} | "
            f"aEUT_CAR={m2['aEUT']['n_cars']} aEUT_ARI={m2['aEUT']['curated_ari']:.3f} "
            f"sF1={m3['weighted_signed_f1']:.3f} subShare={m5['aEUT_substantial_share']:.3f} det={det}",
            flush=True,
        )

    if rows:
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
