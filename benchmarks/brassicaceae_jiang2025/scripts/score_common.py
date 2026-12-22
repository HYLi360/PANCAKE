#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Score PANCAKE and AGORA 3.1 (OrthoFinder 3.1.5 HOGs) side-by-side on the
exact same standard_export contract for brassicaceae_jiang2025 (expanded34 + expanded26)."""

from __future__ import annotations

import csv
import hashlib
import json
import sys
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1]
REPO = BENCH.parents[2]
CACHE = REPO / "data/_cache/brassicaceae_jiang2025"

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
    ref34 = load_reference("expanded34")

    pan34 = BENCH / "results/scored/exp34_k8_oq_clsb_span/standard_export"
    pan34_blind = BENCH / "results/scored/exp34_k8_oq_blind_noploidy/standard_export"
    pan26 = BENCH / "results/scored/exp26_k8_oq_clsb_span/standard_export"

    ag_pl34 = CACHE / "agora/exports/of_plants_expanded34_rep1"
    ag_ba34 = CACHE / "agora/exports/of_basic_expanded34_rep1"
    ag_pl26 = CACHE / "agora/exports/of_plants_expanded26_rep1"
    ag_ba26 = CACHE / "agora/exports/of_basic_expanded26_rep1"

    entries = [
        # expanded34 (34g with 8 polyploids + 2 scaffolds)
        ("PANCAKE_exp34_k8_oq", "expanded34", pan34, pan26, "exact"),
        ("PANCAKE_exp34_k8_oq_blind", "expanded34", pan34_blind, pan26, "exact"),
        (
            "AGORA_plants_exp34",
            "expanded34",
            ag_pl34,
            ag_pl26 if ag_pl26.is_dir() else None,
            verify_agora_native_determinism("plants", "expanded34"),
        ),
        (
            "AGORA_basic_exp34",
            "expanded34",
            ag_ba34,
            ag_ba26 if ag_ba26.is_dir() else None,
            verify_agora_native_determinism("basic", "expanded34"),
        ),
        # expanded26 (26g clean diploid core)
        ("PANCAKE_exp26_k8_oq", "expanded26", pan26, None, "exact"),
        (
            "AGORA_plants_exp26",
            "expanded26",
            ag_pl26,
            None,
            verify_agora_native_determinism("plants", "expanded26"),
        ),
        (
            "AGORA_basic_exp26",
            "expanded26",
            ag_ba26,
            None,
            verify_agora_native_determinism("basic", "expanded26"),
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
            ref=ref34,
        )
        reports.append(rep)
        sc = rep["scores"]
        m2 = rep["metrics"]["D2"]["by_ancestor"]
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
                "D1_2": f"{sc['D1_2_three_lineage_coassignment']:.2f}",
                "D2": f"{sc['D2']:.2f}",
                "D3": f"{sc['D3']:.2f}",
                "D4": f"{sc['D4']:.2f}",
                "D5": f"{sc['D5']:.2f}",
                "ACBK_cov": f"{rep['gate0']['G3_min_anchor_coverage']['ACBK_mappable_coverage']:.4f}",
                "ACBK_CAR": m2["ACBK"]["n_cars"],
                "AKI_CAR": m2["AKI"]["n_cars"],
                "AKII_CAR": m2["AKII"]["n_cars"],
                "ACBK_ARI": f"{m2['ACBK']['ari']:.4f}",
                "AKI_ARI": f"{m2['AKI']['ari']:.4f}",
                "AKII_ARI": f"{m2['AKII']['ari']:.4f}",
                "win_sF1": f"{m3['mean_signed_f1']:.4f}",
                "win_ori": f"{m3['mean_ori_concordance']:.4f}",
                "ACBK_8chr": f"{m4['acbk_distinct_dom_cars']}/8",
                "tAKI_sep": f"{sum(m4['taki_separation_hits'].values())}/6",
                "subShare": f"{m5['mean_sub_share']:.4f}",
                "drop_ARI": (
                    f"{m5['stability_34_vs_26']['mean_ari']:.4f}"
                    if m5["stability_34_vs_26"].get("status") == "evaluated"
                    else "n/a"
                ),
                "det": det,
            }
        )
        print(
            f"{label:28s} {rep['status']:7s} RI={sc['RI_100']:6.2f} "
            f"D1.2={sc['D1_2_three_lineage_coassignment']:4.2f} D2={sc['D2']:5.2f} "
            f"D3={sc['D3']:5.2f} D4={sc['D4']:5.2f} D5={sc['D5']:5.2f} | "
            f"ACBK={m2['ACBK']['n_cars']}(ARI={m2['ACBK']['ari']:.3f}) "
            f"sF1={m3['mean_signed_f1']:.3f} subShare={m5['mean_sub_share']:.3f} det={det}",
            flush=True,
        )

    if rows:
        fields = list(rows[0].keys())
        with (out_root / "scoreboard.tsv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        (out_root / "scoreboard.json").write_text(
            json.dumps({"rubric_version": "brassicaceae_jiang2025_v1.0", "runs": reports}, indent=2) + "\n",
            encoding="utf-8",
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
