#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Closed loop over the OBSERVABLE channel with observation errors on."""

from pathlib import Path

import pytest

from pancake.cli import main
from pancake.coll.io import bed_from_gff
from pancake.evaluate import load_scaffold_map, telomere_pr
from pancake.evidence import EvidenceConfig, scan_genome, write_telomeres_bed


def _sim_with_errors(tmp_path: Path) -> Path:
    out = tmp_path / "scenario"
    assert main([
        "sim", "--out", str(out), "--seed", "15", "--species", "3",
        "--chromosomes", "4", "--min-genes", "40", "--max-genes", "70",
        "--wgd-prob", "0",
        "--inversion-prob", "0.5", "--rct-prob", "0.15",
        "--ncf-prob", "0.1", "--eej-prob", "0.15", "--fission-prob", "0.0",
        "--gene-len", "200", "--spacer-len", "120", "--telomere-repeats", "20",
        "--divergence", "0.02", "--gene-missing", "0.1",
        "--fragment-breaks", "25", "--its-noise", "3",
        "--telomere-trim", "0.2",
    ]) == 0
    return out


def test_evidence_on_observable_channel_scores_against_truth(tmp_path):
    out = _sim_with_errors(tmp_path)
    for label in ("Sp1", "Sp2", "Sp3"):
        bed = bed_from_gff(out / f"{label}.gff3")
        bed_path = tmp_path / f"{label}.bed"
        bed.to_csv(bed_path, sep="\t", index=False)
        report = scan_genome(
            out / f"{label}.fasta",
            EvidenceConfig(genome_label=label, assembly_level="chromosome"),
            bed_path=bed_path,
        )
        pred_bed = tmp_path / f"{label}.predicted_telomeres.bed"
        write_telomeres_bed(report, pred_bed)
        score = telomere_pr(
            pred_bed,
            out / "truth" / f"{label}.telomeres.bed",
            scaffold_map=load_scaffold_map(out / "truth", label),
        )
        assert score.precision == 1.0, f"{label}: non-boundary false terminals {score.precision}"
        assert score.recall >= 0.5, f"{label}: telomere recall {score.recall:.2f}"


def test_telomere_pr_matches_each_truth_end_once(tmp_path):
    truth = tmp_path / "truth.bed"
    truth.write_text("chr1\t0\t70\tL\nchr1\t930\t1000\tR\n", encoding="utf-8")
    rows = [
        "chr1\t0\t70\tclosest_left\n",
        "chr1\t10\t80\tduplicate_left\n",
        "chr1\t930\t1000\tright\n",
    ]
    first = tmp_path / "first.bed"
    second = tmp_path / "second.bed"
    first.write_text("".join(rows), encoding="utf-8")
    second.write_text("".join(reversed(rows)), encoding="utf-8")

    score = telomere_pr(first, truth)
    reversed_score = telomere_pr(second, truth)
    assert score == reversed_score
    assert score.n_matched == 2
    assert score.n_predicted == 3
    assert score.precision == pytest.approx(2 / 3)
    assert score.recall == 1.0
