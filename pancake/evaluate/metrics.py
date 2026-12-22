#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Truth-channel scoring metrics (ARCHITECTURE §4)."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


@dataclass
class TelomereScore:
    precision: float
    recall: float
    n_matched: int
    n_predicted: int
    n_boundary_artifacts: int


def load_scaffold_map(
    truth_dir: str | Path, genome: str
) -> dict[str, tuple[str, int, int]]:
    path = Path(truth_dir) / f"{genome}.scaffolds.tsv"
    mapping: dict[str, tuple[str, int, int]] = {}
    if not path.is_file():
        return mapping
    with open(path, encoding="utf-8") as handle:
        header = handle.readline().split("\t")
        if not header or header[0].strip() != "scaffold":
            return mapping
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 4:
                mapping[fields[0]] = (fields[1], int(fields[2]), int(fields[3]))
    return mapping


def telomere_pr(
    predicted_bed: str | Path,
    truth_bed: str | Path,
    scaffold_map: dict[str, tuple[str, int, int]] | None = None,
    tolerance: int = 2000,
) -> TelomereScore:
    def _read(path: str | Path) -> list[tuple[str, int, int]]:
        rows = []
        with open(path, encoding="utf-8") as fh:
            for line in fh:
                fields = line.rstrip("\n").split("\t")[:3]
                if line.strip() and len(fields) == 3:
                    rows.append((fields[0], int(fields[1]), int(fields[2])))
        return rows

    predicted, truth = _read(predicted_bed), _read(truth_bed)
    truth_lengths: dict[str, int] = {}
    for chrom, _s, end in truth:
        truth_lengths[chrom] = max(truth_lengths.get(chrom, 0), end)
    truth_index: dict[tuple[str, str], int] = {}
    for chrom, start, end in truth:
        chr_len = truth_lengths.get(chrom)
        if chr_len is None:
            continue
        side = "L" if start <= chr_len - end else "R"
        dist = start if side == "L" else chr_len - end
        truth_index[(chrom, side)] = min(truth_index.get((chrom, side), 10**18), dist)

    n_matched = n_predicted = n_boundary = n_scored = 0
    candidates: list[tuple[float, str, int, int, tuple[str, str]]] = []
    for chrom, start, end in predicted:
        entry = (scaffold_map or {}).get(chrom)
        true_chr, offset, scaffold_len = (chrom, 0, None) if entry is None else entry
        t_start, t_end = start + offset, end + offset
        chr_len = truth_lengths.get(true_chr)
        if chr_len is None:
            continue
        side = "L" if t_start <= (chr_len - t_end) else "R"
        dist = t_start if side == "L" else chr_len - t_end
        key = (true_chr, side)
        is_true = key in truth_index and dist <= truth_index[key] + tolerance
        if scaffold_len is not None and (start == 0 or end == scaffold_len) and not is_true:
            n_boundary += 1
            continue
        n_predicted += 1
        n_scored += 1
        if is_true:
            candidates.append((float(dist), chrom, start, end, key))

    matched_truth: set[tuple[str, str]] = set()
    for _dist, _chrom, _start, _end, key in sorted(candidates):
        if key in matched_truth:
            continue
        matched_truth.add(key)
        n_matched += 1
    precision = n_matched / n_scored if n_scored else 0.0
    recall = len(matched_truth) / len(truth_index) if truth_index else 0.0
    return TelomereScore(precision, recall, n_matched, n_predicted, n_boundary)
