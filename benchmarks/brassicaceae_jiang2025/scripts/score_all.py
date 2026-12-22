#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Score the PANCAKE brassicaceae_jiang2025 panel & ablation matrix (expanded34,
expanded34 blind no-ploidy, expanded29, expanded26, ablations, legacy_msu) under
brassicaceae_jiang2025_v1.0 + RI_100 and verify exact D1-D4 round-trip."""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1]
REPO = BENCH.parents[2]
CACHE = REPO / "data/_cache/brassicaceae_jiang2025"

if str(BENCH / "scripts") not in sys.path:
    sys.path.insert(0, str(BENCH / "scripts"))

from score_rubric import load_reference, score_run  # noqa: E402


def main() -> int:
    out_root = BENCH / "results/scored"
    out_root.mkdir(parents=True, exist_ok=True)
    ref34 = load_reference("expanded34")

    run34 = CACHE / "multigenome_k8_expanded34_orthquota_v3"
    run29 = CACHE / "multigenome_k8_expanded29_orthquota_v3"
    run26 = CACHE / "multigenome_k8_expanded26_orthquota_v3"

    configs = [
        # Primary 34-species panel (with 26g stability + determinism + standard_export)
        {
            "label": "exp34_k8_oq_clsb_span",
            "run_dir": run34,
            "panel": "expanded34",
            "skeleton": "contiguous",
            "use_ploidy": True,
            "use_clsb": True,
            "use_spanning": True,
            "outgroup_recovery": False,
            "block_atom_order": "medoid",
            "stability_run_dir": run26,
            "check_determinism": True,
            "write_export": True,
        },
        {
            "label": "exp34_k8_oq_clsb_span_ref",
            "run_dir": run34,
            "panel": "expanded34",
            "skeleton": "contiguous",
            "use_ploidy": True,
            "use_clsb": True,
            "use_spanning": True,
            "outgroup_recovery": False,
            "block_atom_order": "reference",
            "stability_run_dir": run26,
            "check_determinism": True,
            "write_export": False,
        },
        {
            "label": "exp34_k8_oq_blind_noploidy",
            "run_dir": run34,
            "panel": "expanded34",
            "skeleton": "contiguous",
            "use_ploidy": False,
            "use_clsb": True,
            "use_spanning": True,
            "outgroup_recovery": False,
            "block_atom_order": "medoid",
            "stability_run_dir": run26,
            "check_determinism": True,
            "write_export": True,
        },
        {
            "label": "exp34_k8_oq_nospan",
            "run_dir": run34,
            "panel": "expanded34",
            "skeleton": "contiguous",
            "use_ploidy": True,
            "use_clsb": True,
            "use_spanning": False,
            "outgroup_recovery": False,
            "block_atom_order": "medoid",
            "stability_run_dir": None,
            "check_determinism": False,
            "write_export": False,
        },
        {
            "label": "exp34_k8_oq_noclsb",
            "run_dir": run34,
            "panel": "expanded34",
            "skeleton": "contiguous",
            "use_ploidy": True,
            "use_clsb": False,
            "use_spanning": False,
            "outgroup_recovery": False,
            "block_atom_order": "medoid",
            "stability_run_dir": None,
            "check_determinism": False,
            "write_export": False,
        },
        {
            "label": "exp34_k8_oq_legacy_msu",
            "run_dir": run34,
            "panel": "expanded34",
            "skeleton": "msu",
            "use_ploidy": True,
            "use_clsb": False,
            "use_spanning": False,
            "outgroup_recovery": False,
            "block_atom_order": "medoid",
            "stability_run_dir": None,
            "check_determinism": False,
            "write_export": False,
        },
        # 29-species panel
        {
            "label": "exp29_k8_oq_clsb_span",
            "run_dir": run29,
            "panel": "expanded29",
            "skeleton": "contiguous",
            "use_ploidy": True,
            "use_clsb": True,
            "use_spanning": True,
            "outgroup_recovery": False,
            "block_atom_order": "medoid",
            "stability_run_dir": None,
            "check_determinism": True,
            "write_export": False,
        },
        # 26-species clean diploid core panel
        {
            "label": "exp26_k8_oq_clsb_span",
            "run_dir": run26,
            "panel": "expanded26",
            "skeleton": "contiguous",
            "use_ploidy": True,
            "use_clsb": True,
            "use_spanning": True,
            "outgroup_recovery": False,
            "block_atom_order": "medoid",
            "stability_run_dir": None,
            "check_determinism": True,
            "write_export": True,
        },
        {
            "label": "exp26_k8_oq_clsb_span_ref",
            "run_dir": run26,
            "panel": "expanded26",
            "skeleton": "contiguous",
            "use_ploidy": True,
            "use_clsb": True,
            "use_spanning": True,
            "outgroup_recovery": False,
            "block_atom_order": "reference",
            "stability_run_dir": None,
            "check_determinism": True,
            "write_export": False,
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
            use_ploidy=cfg["use_ploidy"],
            use_clsb=cfg["use_clsb"],
            use_spanning=cfg["use_spanning"],
            outgroup_recovery=cfg["outgroup_recovery"],
            block_atom_order=cfg["block_atom_order"],
            stability_run_dir=cfg["stability_run_dir"],
            check_determinism=cfg["check_determinism"],
            write_export=cfg["write_export"],
            out_dir=out_dir,
            label=cfg["label"],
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
                "label": cfg["label"],
                "panel": cfg["panel"],
                "status": rep["status"],
                "RI_100": f"{sc['RI_100']:.2f}",
                "RI_raw": f"{sc['RI_raw']:.2f}/{sc['RI_max']:.0f}",
                "native_100": f"{sc['native_100']:.2f}",
                "D1": f"{sc['D1']:.2f}",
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
                "poly_cov": f"{m4['mean_polyploid_acbk_coverage']:.4f}",
                "drop_ARI": (
                    f"{m5['stability_34_vs_26']['mean_ari']:.4f}"
                    if m5["stability_34_vs_26"].get("status") == "evaluated"
                    else "n/a"
                ),
            }
        )
        print(
            f"{cfg['label']:28s} {rep['status']:7s} RI={sc['RI_100']:6.2f} "
            f"D1.2={sc['D1_2_three_lineage_coassignment']:4.2f} D2={sc['D2']:5.2f} "
            f"D3={sc['D3']:5.2f} D4={sc['D4']:5.2f} D5={sc['D5']:5.2f} | "
            f"ACBK={m2['ACBK']['n_cars']}(ARI={m2['ACBK']['ari']:.3f}) "
            f"AKII={m2['AKII']['n_cars']}(ARI={m2['AKII']['ari']:.3f}) sF1={m3['mean_signed_f1']:.3f}",
            flush=True,
        )

    # Exact D1-D4 round-trip assertion on primary standard_export
    prim_dir = out_root / "exp34_k8_oq_clsb_span"
    prim_native = json.loads((prim_dir / "score.json").read_text(encoding="utf-8"))
    prim_rt = score_run(
        export_dir=prim_dir / "standard_export",
        panel="expanded34",
        stability_export_dir=out_root / "exp26_k8_oq_clsb_span" / "standard_export",
        external_determinism="exact",
        label="exp34_k8_oq_roundtrip",
        ref=ref34,
    )
    for k in (
        "D1_2_three_lineage_coassignment",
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
        f"ROUND-TRIP VERIFIED EXACT: exp34_k8_oq native RI_100={prim_native['scores']['RI_100']:.4f} "
        f"== standard_export RI_100={prim_rt['scores']['RI_100']:.4f}",
        flush=True,
    )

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
