#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Collect the Rosaceae scale/threshold sweep into one table."""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1]
RESULTS = BENCH / "results"


def main() -> int:
    rows = []
    for summary_path in sorted(RESULTS.glob("*/summary.json")):
        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        params = summary.get("parameters")
        if not params:
            continue
        if "Mdo" not in (params.get("genomes") or []):
            continue
        # m70/m70_l20 are CAR-count diagnostics, not part of the scale sweep.
        if summary["tag"].startswith("k4_d0_m70"):
            continue
        s1 = summary["s1"]
        table4 = summary["table4"]
        per = summary["root"]["cars_per_chromosome"]
        rows.append(
            {
                "tag": summary["tag"],
                "scale": params.get("scale"),
                "min_block_density": params.get("min_block_density"),
                "min_msu_columns": params.get("min_msu_columns"),
                "root_n": summary["root_n"],
                "major": sum(1 for value in per if value >= 2),
                "fragments": sum(1 for value in per if value == 1),
                "catalog": summary.get("meta", {}).get("n_msus"),
                "root_car_distinct": summary["root_car_distinct"],
                "s1_coverage": s1["coverage_fraction"],
                "s1_same_msu": s1["same_msu_fraction_of_covered"],
                "s1_same_ancestral": s1["same_ancestral_fraction_of_covered"],
                "fve_breaks": table4["Fve"]["pancake_car_breaks"],
                "ppe_breaks": table4["Ppe"]["pancake_car_breaks"],
                "mdo_breaks": table4["Mdo"]["pancake_car_breaks"],
                "fve_msu_order_breaks": table4["Fve"].get("pancake_msu_order_breaks"),
                "ppe_msu_order_breaks": table4["Ppe"].get("pancake_msu_order_breaks"),
                "mdo_msu_order_breaks": table4["Mdo"].get("pancake_msu_order_breaks"),
            }
        )
    rows.sort(
        key=lambda row: (
            int(row["scale"] or 0),
            float(row["min_block_density"] or 0),
            int(row["min_msu_columns"] or 0),
        )
    )
    out = RESULTS / "scale_sweep.tsv"
    fields = list(rows[0]) if rows else [
        "tag", "scale", "min_block_density", "min_msu_columns", "root_n",
        "major", "fragments", "catalog", "root_car_distinct", "s1_coverage",
        "s1_same_msu", "s1_same_ancestral", "fve_breaks", "ppe_breaks",
        "mdo_breaks", "fve_msu_order_breaks", "ppe_msu_order_breaks",
        "mdo_msu_order_breaks",
    ]
    with out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {out} ({len(rows)} runs)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
