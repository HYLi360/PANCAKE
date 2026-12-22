#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Compare Rosaceae OR assignments with the frozen a2a041b structural reference."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from pancake.evaluate.structure import DEFAULT_UNASSIGNED_LABELS, compute_partition_clustering

BENCH = Path(__file__).resolve().parents[1]


def read_tsv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def evaluate(tag: str, side: str = "mdo") -> dict:
    result_dir = BENCH / "results" / tag
    summary = json.loads((result_dir / "summary.json").read_text(encoding="utf-8"))
    scale = summary["parameters"]["scale"]
    baseline_path = BENCH / "inputs" / "baseline_a2a041b" / f"k{scale}_{side}_ancestral.tsv"
    column = f"{side}_ancestral"
    output = {
        "tag": tag,
        "reference": "a2a041b",
        "reference_path": str(baseline_path),
        "side": side,
        "status": "unknown",
    }
    if not baseline_path.is_file():
        output["reason"] = "baseline_not_available_for_scale"
        return output
    baseline = {
        row["or_id"]: row[column]
        for row in read_tsv(baseline_path)
        if row[column] not in DEFAULT_UNASSIGNED_LABELS
    }
    labels_true, labels_pred = [], []
    for row in read_tsv(result_dir / "s1_validation.tsv"):
        current = row[column]
        if row["or_id"] in baseline and current not in DEFAULT_UNASSIGNED_LABELS:
            labels_true.append(baseline[row["or_id"]])
            labels_pred.append(current)
    output["n_baseline_mapped"] = len(baseline)
    output["n_compared"] = len(labels_true)
    if not labels_true:
        output["reason"] = "no_comparable_observed_ors"
        output["clustering"] = compute_partition_clustering([], [])
        return output
    output["status"] = "evaluated"
    output["clustering"] = compute_partition_clustering(labels_true, labels_pred)
    return output


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--side", choices=("mdo", "fve"), default="mdo")
    args = parser.parse_args(argv)
    output = evaluate(args.tag, args.side)
    out = BENCH / "results" / args.tag / "baseline_structure.json"
    out.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    clustering = output.get("clustering", {})
    print(
        f"{args.tag}: status={output['status']} compared={output.get('n_compared', 0)} "
        f"ARI={clustering.get('ari', 'unknown')} "
        f"purity={clustering.get('weighted_pred_purity', 'unknown')} "
        f"completeness={clustering.get('completeness', 'unknown')}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
