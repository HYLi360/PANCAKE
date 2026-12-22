#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Ks orchestration: table shape, notes, side orientation and the CLI."""

import math

import pandas as pd
import pytest

from pancake.cli import main
from pancake.coll.blockinfo import read_ks_table
from pancake.ks.io import CdsSource, CollPair
from pancake.ks.run import KsConfig, compute_pair, run_ks


def _source(sequences: dict[str, str]) -> CdsSource:
    return CdsSource(sequences=sequences, source="test")


def _write_coll(path, pairs) -> None:
    path.write_text(
        "# Alignment 1: score=9 pvalue=0.0 N={} chrA&chrB plus\n".format(
            len(pairs)
        )
        + "".join(
            f"{first}\t{i}\t{second}\t{i}\t1\n"
            for i, (first, second) in enumerate(pairs, start=1)
        )
    )


def _long(sequence: str, count: int = 60) -> str:
    return sequence * count


def test_run_ks_writes_a_wgdi_compatible_table(tmp_path):
    coll = tmp_path / "x.coll"
    _write_coll(coll, [("g1", "g2"), ("g1", "g3")])
    source = _source(
        {
            "g1": _long("GCT"),
            "g2": _long("GCT")[:-3] + "GCC",
            "g3": "ATG" * 10,  # too short
        }
    )
    summary = run_ks(
        [coll], source, source, tmp_path / "ks.tsv",
        config=KsConfig(min_codons=30),
    )
    assert summary["pairs"] == 2
    assert summary["computed"] == 1
    assert summary["notes"]["ok"] == 1
    assert summary["notes"]["short_cds"] == 1
    frame = pd.read_csv(tmp_path / "ks.tsv", sep="\t")
    assert list(frame.columns) == [
        "id1", "id2", "ka_NG86", "ks_NG86", "codons", "syn_sites",
        "non_sites", "syn_diffs", "non_diffs", "block", "note",
    ]
    assert frame.loc[0, "ks_NG86"] > 0
    index = read_ks_table(tmp_path / "ks.tsv")
    assert ("g1", "g2") in index
    assert ("g2", "g1") in index


def test_missing_sequence_is_reported_not_dropped(tmp_path):
    coll = tmp_path / "x.coll"
    _write_coll(coll, [("g1", "absent")])
    source = _source({"g1": _long("GCT")})
    summary = run_ks([coll], source, source, tmp_path / "ks.tsv")
    assert summary["computed"] == 0
    assert summary["notes"] == {"missing_id2": 1}
    row = pd.read_csv(tmp_path / "ks.tsv", sep="\t").iloc[0]
    assert row["note"] == "missing_id2"
    assert math.isnan(row["ks_NG86"])


def test_sides_are_transposed_when_the_coll_is_flipped(tmp_path):
    coll = tmp_path / "x.coll"
    _write_coll(coll, [("g1", "h1")])
    source1 = _source({"h1": _long("GCT")})
    source2 = _source({"g1": _long("GCT")[:-3] + "GCC"})
    summary = run_ks([coll], source1, source2, tmp_path / "ks.tsv")
    assert summary["swapped"] is True
    assert summary["computed"] == 1
    row = pd.read_csv(tmp_path / "ks.tsv", sep="\t").iloc[0]
    assert row["id1"] == "h1"
    assert row["id2"] == "g1"


def test_identical_pair_is_zero(tmp_path):
    coll = tmp_path / "x.coll"
    _write_coll(coll, [("g1", "g2")])
    source = _source({"g1": _long("GCT"), "g2": _long("GCT")})
    result = compute_pair(
        CollPair("g1", "g2", "x.coll:1"), source, source, KsConfig(30)
    )
    assert result.ks_NG86 == 0.0
    assert result.ka_NG86 == 0.0
    assert result.note == "identical"


def test_self_comparison_drops_diagonal_pairs(tmp_path):
    coll = tmp_path / "x.coll"
    _write_coll(coll, [("g1", "g1"), ("g1", "g2")])
    source = _source({"g1": _long("GCT"), "g2": _long("GCC")})
    summary = run_ks([coll], source, source, tmp_path / "ks.tsv")
    assert summary["pairs"] == 1
    row = pd.read_csv(tmp_path / "ks.tsv", sep="\t").iloc[0]
    assert (row["id1"], row["id2"]) == ("g1", "g2")


def test_shared_ids_across_distinct_sources_are_real_pairs(tmp_path):
    """Simulator-style genomes reuse gene ids across species; a cross-
    genome pair with id1 == id2 must still be measured."""
    coll = tmp_path / "x.coll"
    _write_coll(coll, [("g1", "g1")])
    source1 = _source({"g1": _long("GCT")})
    source2 = _source({"g1": _long("GCT")[:-3] + "GCC"})
    summary = run_ks([coll], source1, source2, tmp_path / "ks.tsv")
    assert summary["pairs"] == 1
    assert summary["computed"] == 1
    row = pd.read_csv(tmp_path / "ks.tsv", sep="\t").iloc[0]
    assert row["id1"] == row["id2"] == "g1"
    assert row["ks_NG86"] > 0


def test_ks_cli_from_genome_and_gff(tmp_path):
    gene = "ATG" + "GCT" * 20
    genome = tmp_path / "g.fa"
    genome.write_text(">chr1\n" + gene + "C" * 10 + gene + "\n")
    gff = tmp_path / "g.gff3"
    gff.write_text(
        f"chr1\t.\tmRNA\t1\t{len(gene)}\t.\t+\t.\tID=g1\n"
        f"chr1\t.\tCDS\t1\t{len(gene)}\t.\t+\t0\tID=cds1;Parent=g1\n"
        f"chr1\t.\tmRNA\t{len(gene) + 11}\t{2 * len(gene) + 10}"
        "\t.\t+\t.\tID=g2\n"
        f"chr1\t.\tCDS\t{len(gene) + 11}\t{2 * len(gene) + 10}"
        "\t.\t+\t0\tID=cds2;Parent=g2\n"
    )
    coll = tmp_path / "x.coll"
    _write_coll(coll, [("g1", "g2")])
    assert main(
        [
            "ks",
            "--fasta", str(genome),
            "--gff", str(gff),
            "--coll", str(coll),
            "--out", str(tmp_path / "ks.tsv"),
            "--min-codons", "10",
        ]
    ) == 0
    row = pd.read_csv(tmp_path / "ks.tsv", sep="\t").iloc[0]
    assert row["note"] == "identical"
    assert row["ks_NG86"] == 0.0


def test_ks_cli_rejects_conflicting_sequence_sources(tmp_path):
    coll = tmp_path / "x.coll"
    _write_coll(coll, [("g1", "g2")])
    cds = tmp_path / "cds.fa"
    cds.write_text(">g1\nATGGCT\n>g2\nATGGCC\n")
    with pytest.raises(SystemExit, match="replaces"):
        main(
            [
                "ks",
                "--cds", str(cds),
                "--fasta", str(cds),
                "--gff", str(cds),
                "--coll", str(coll),
                "--out", str(tmp_path / "ks.tsv"),
            ]
        )
