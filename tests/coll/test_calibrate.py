#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Permutation calibration for the power3 engine.

The randomization conserves per-chromosome gene content and chromosome
sizes (order permutation only), threads one seeded RNG through all
replicates, and reports the false-positive rate of the chosen
parameter set. These tests pin the shuffle invariants, report
structure and seed determinism.
"""

from __future__ import annotations


import numpy as np

import conftest
from pancake.coll.calibrate import run_calibration, shuffle_bed


def test_shuffle_bed_preserves_chromosome_content():
    fixture = conftest.all_fixtures()[0]
    bed = fixture["bed1"]  # simplified-GFF schema: chr, gene_id, ..., order
    rng = np.random.default_rng(7)
    shuffled = shuffle_bed(bed, rng)

    assert set(shuffled["chr"]) == set(bed["chr"])
    assert len(shuffled) == len(bed)
    assert list(shuffled.columns) == list(bed.columns)
    for chrom in bed["chr"].unique():
        original = sorted(bed.loc[bed["chr"] == chrom, "gene_id"])
        shuf = sorted(shuffled.loc[shuffled["chr"] == chrom, "gene_id"])
        assert original == shuf  # same genes, same chromosome
    # the order column is the new per-chromosome row rank
    for chrom in bed["chr"].unique():
        orders = shuffled.loc[shuffled["chr"] == chrom, "order"].tolist()
        assert orders == list(range(1, len(orders) + 1))
    # chromosomes stay grouped (the engine derives ranks per chromosome)
    n_groups = int((shuffled["chr"] != shuffled["chr"].shift()).sum())
    assert n_groups == bed["chr"].nunique()


def test_calibration_report_is_deterministic():
    fixture = conftest.all_fixtures()[0]
    params = {"repeat_number": 10, "tandem_window": 5, "pvalue_min": 1.0}
    first = run_calibration(
        fixture["bed1"], fixture["bed2"], fixture["blast"], 3, 11, params
    )
    second = run_calibration(
        fixture["bed1"], fixture["bed2"], fixture["blast"], 3, 11, params
    )
    assert first == second
    other_seed = run_calibration(
        fixture["bed1"], fixture["bed2"], fixture["blast"], 3, 12, params
    )
    assert (
        other_seed["replicates"] != first["replicates"]
        or other_seed["seed"] != first["seed"]
    )


def test_calibration_report_structure():
    fixture = conftest.all_fixtures()[0]
    report = run_calibration(
        fixture["bed1"],
        fixture["bed2"],
        fixture["blast"],
        2,
        0,
        {"repeat_number": 10, "tandem_window": 5, "pvalue_min": 1.0},
    )
    assert report["n"] == 2
    assert report["seed"] == 0
    assert len(report["replicates"]) == 2
    for rep in report["replicates"]:
        assert rep["blocks"] >= 0
        assert rep["anchors"] >= 0
    s = report["summary"]
    assert 0.0 <= s["fp_rate"] <= 1.0
    assert s["replicates_with_blocks"] <= 2
    assert s["max_blocks"] == max(r["blocks"] for r in report["replicates"])
    assert s["total_anchors"] == sum(r["anchors"] for r in report["replicates"])
    assert report["tandem_window_collapsed"] == 5
    # engine params land in the report for reproducibility
    assert report["engine_params"]["pvalue_min"] == 1.0


def test_calibration_fdr_params_reach_replicates():
    """--fdr bh --pvalue-min 0.05 must flow into every replicate run."""
    fixture = conftest.all_fixtures()[0]
    report = run_calibration(
        fixture["bed1"],
        fixture["bed2"],
        fixture["blast"],
        2,
        0,
        {
            "repeat_number": 10,
            "tandem_window": 5,
            "fdr_method": "bh",
            "pvalue_min": 0.05,
        },
    )
    assert report["engine_params"]["fdr_method"] == "bh"
    assert report["engine_params"]["pvalue_min"] == 0.05


def test_cli_calibrate_rejects_tandem_length(tmp_path):
    """--tandem-length only affects .blockinfo export, which --calibrate omits."""
    import pytest
    from pancake.cli import main

    fixture = conftest.all_fixtures()[0]
    bed_path = tmp_path / "b1.bed"
    blast_path = tmp_path / "blast.tsv"
    fixture["bed1"].to_csv(bed_path, sep="\t", index=False)
    outfmt = fixture["blast"][["gene1", "gene2", "bitscore"]].copy()
    outfmt.insert(2, "pident", 100.0)
    outfmt.insert(3, "length", 100)
    outfmt.insert(4, "mismatch", 0)
    outfmt.insert(5, "gapopen", 0)
    outfmt.insert(6, "qstart", 1)
    outfmt.insert(7, "qend", 100)
    outfmt.insert(8, "sstart", 1)
    outfmt.insert(9, "send", 100)
    outfmt.insert(10, "evalue", 0.0)
    outfmt.to_csv(blast_path, sep="\t", header=False, index=False)

    with pytest.raises(SystemExit, match="--tandem-length.*--calibrate"):
        main(
            [
                "coll",
                "--impl",
                "power3",
                "--bed",
                str(bed_path),
                "--blast-file",
                str(blast_path),
                "--calibrate",
                "2",
                "--tandem-length",
                "50",
                "--out-prefix",
                str(tmp_path / "cal"),
            ]
        )
