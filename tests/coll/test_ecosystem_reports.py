#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""E-group ecosystem features: depth, transposed, GFA, consistency.

E1 (duplication depth), E2 (MCScanX-transposed displaced-duplicate
classification with the secondary-run epoch call), E3 (pangenome-graph
skeleton) and E4 (hierarchical-consistency QC) each get behavioural
tests on hand-built inputs.
"""

from __future__ import annotations

import polars as pl
import pytest

import conftest
from pancake.coll import power3
from pancake.coll.consistency import consistency_report
from pancake.cli import main


def _build(fixture, **kwargs):
    return power3.Collinearity(
        bed1=conftest.to_power_bed(fixture["bed1_pl"].clone()),
        bed2=conftest.to_power_bed(fixture["bed2_pl"].clone()),
        blast=fixture["blast_pl"].clone(),
        **kwargs,
    )


# ----------------------------------------------------------------- E1 depth
def test_depth_report_totals_match_coverage():
    """Per chromosome, summing the depth histogram over levels must give
    the gene total, and the depth>=1 rows must equal the anchored-gene
    count of the coverage report (same anchors, two views)."""
    fixture = conftest.all_fixtures()[0]
    engine = _build(fixture)
    engine.run()
    depth = [
        r for r in engine.depth_report().iter_rows(named=True) if r["chr"] != "ALL"
    ]
    coverage = {
        (r["genome"], r["chr"]): r
        for r in engine.coverage_report().iter_rows(named=True)
        if r["chr"] != "ALL"
    }
    assert depth
    for key, cov in coverage.items():
        rows = [r for r in depth if r["genome"] == key[0] and r["chr"] == key[1]]
        assert rows, key
        assert sum(r["genes"] for r in rows) == cov["genes_total"]
        anchored = sum(r["genes"] for r in rows if r["depth"] >= 1)
        assert anchored == cov["genes_anchored"]


# --------------------------------------------------------- E2 transposed
def _self_inputs(tmp_path):
    """A self-comparison genome: two 8-gene chromosomes; the primary
    block links chrA1-5 to chrB1-5; the uncovered candidates cover the
    tandem/displaced/transposed classes and a 3-anchor transposed chain
    the secondary run can recover."""
    bed_lines = ["chr\tgene_id\tstart\tend\tstrand\torder"]
    for prefix, chrom, n in (("A", "chrA", 8), ("B", "chrB", 12)):
        for i in range(1, n + 1):
            bed_lines.append(
                f"{chrom}\tg{prefix}{i}\t{i * 1000}\t{i * 1000 + 800}\t+\t{i}"
            )
    bed = tmp_path / "self.bed"
    bed.write_text("\n".join(bed_lines) + "\n")
    blast_lines = []

    def row(g1, g2, bit, ev="1e-50"):
        return f"{g1}\t{g2}\t100\t100\t0\t0\t1\t100\t1\t100\t{ev}\t{bit}"

    # primary block: chrA x chrB 1-5 (graded, chained)
    for i in range(1, 6):
        blast_lines.append(row(f"gA{i}", f"gB{i}", 500 + i))
    # candidates: tandem (rank gap 1), displaced (rank gap 6), and a
    # transposed chain of 3 whose targets sit outside the tandem window
    # of the primary block (rank distance 6) so the contraction keeps
    # them and the secondary run can recover the chain
    blast_lines += [
        row("gA2", "gA3", 420),
        row("gA1", "gA7", 300),
        row("gB2", "gB8", 300),
        row("gA1", "gB7", 350),
        row("gA2", "gB8", 340),
        row("gA3", "gB9", 330),
    ]
    blast = tmp_path / "self.blast.tsv"
    blast.write_text("\n".join(blast_lines) + "\n")
    return bed, blast


def _cmd(bed, blast, tmp_path):
    """The self-mode coll invocation."""
    return [
        "coll",
        "--bed",
        str(bed),
        "--blast-file",
        str(blast),
        "--impl",
        "power3",
        "--over-gap",
        "3",
        "--transposed-report",
        "--out-prefix",
        str(tmp_path / "self"),
    ]


def test_transposed_report_classes_and_epochs(tmp_path):
    bed, blast = _self_inputs(tmp_path)
    code = main(_cmd(bed, blast, tmp_path))
    assert code == 0
    report = pl.read_csv(tmp_path / "self.transposed.tsv", separator="\t")
    got = {
        (r["gene1"], r["gene2"]): (r["class"], r["epoch"])
        for r in report.iter_rows(named=True)
    }
    assert got[("gA2", "gA3")] == ("tandem", "ancient")
    assert got[("gA1", "gA7")] == ("displaced", "ancient")
    assert got[("gB2", "gB8")] == ("displaced", "ancient")
    for pair in (("gA1", "gB7"), ("gA2", "gB8"), ("gA3", "gB9")):
        assert got[pair] == ("transposed", "recent"), pair


def test_transposed_report_requires_self_mode(tmp_path):
    bed, blast = _self_inputs(tmp_path)
    with pytest.raises(SystemExit, match="self-collinearity"):
        main(
            _cmd(bed, blast, tmp_path)
            + ["--bed2", str(bed), "--out-prefix", str(tmp_path / "x")]
        )


# ----------------------------------------------------------------- E3 GFA
def test_gfa_export_merges_cross_genome_homologs():
    fixture = conftest.all_fixtures()[0]
    engine = _build(fixture)
    engine.run()
    lines = engine.gfa_export().splitlines()
    assert lines[0] == "H\tVN:Z:1.0"
    paths = {
        line.split("\t")[1]: line.split("\t")[2]
        for line in lines
        if line.startswith("P\t")
    }
    chrs1 = set(fixture["bed1_pl"]["chr"].to_list())
    chrs2 = set(fixture["bed2_pl"]["chr"].to_list())

    def refs(chrs):
        flat = set()
        for chr_v, segs in paths.items():
            if chr_v in chrs:
                flat.update(s.rstrip("+") for s in segs.rstrip("*").split(","))
        return flat

    # block-paired homologs share one segment across the two paths
    shared = refs(chrs1) & refs(chrs2)
    assert shared, "cross-genome anchors must merge into shared segments"


def test_gfa_export_self_mode_keeps_genes_private():
    fixture = conftest.all_fixtures()[0]
    bed = conftest.to_power_bed(fixture["bed1_pl"].clone())
    blast = pl.DataFrame(
        {
            "gene1": ["gA1_001", "gA1_002", "gA1_003"],
            "gene2": ["gA1_005", "gA1_006", "gA1_007"],
            "bitscore": [300.0, 300.0, 300.0],
        }
    )
    engine = power3.Collinearity(bed1=bed, bed2=bed.clone(), blast=blast)
    engine.run()
    lines = engine.gfa_export().splitlines()
    segments = {line.split("\t")[1] for line in lines if line.startswith("S\t")}
    assert segments == set(fixture["bed1_pl"]["gene_id"].to_list())


# ----------------------------------------------------------- E4 consistency
def _write_coll(path, blocks):
    rows = []
    for i, (chr1, chr2, anchors) in enumerate(blocks, 1):
        rows.append(
            f"# Alignment {i}: score=100 pvalue=0.01 N={len(anchors)} {chr1}&{chr2} plus"
        )
        rows.extend(anchors)
    path.write_text("\n".join(rows) + "\n")


def test_consistency_verdict_equal_and_partial(tmp_path):
    a = tmp_path / "a.coll"
    b = tmp_path / "b.coll"
    identical = [f"gA{i}\t{i}\tgB{i}\t{i}\t1" for i in range(1, 6)]
    shifted = [f"gA{i}\t{i}\tgB{i}\t{i}\t1" for i in range(2, 7)]
    overlapping = [f"gA{i}\t{i}\tgB{i}\t{i}\t1" for i in range(3, 8)]
    _write_coll(a, [("c1", "c2", identical), ("c1", "c2", shifted)])
    _write_coll(b, [("c1", "c2", identical), ("c1", "c2", overlapping)])
    report, summary = consistency_report(a, b)
    relations = report["relation"].to_list()
    assert relations.count("equal") == 1
    assert relations.count("partial") == 1
    assert summary["equal"] == 1
    assert summary["partial"] == 1


def test_consistency_unmatched_blocks(tmp_path):
    a = tmp_path / "a.coll"
    b = tmp_path / "b.coll"
    anchors = [f"gA{i}\t{i}\tgB{i}\t{i}\t1" for i in range(1, 6)]
    _write_coll(a, [("c1", "c2", anchors)])
    _write_coll(b, [("c9", "c8", anchors)])  # different molecules entirely
    report, summary = consistency_report(a, b)
    assert report["relation"].to_list() == ["unmatched"]
    assert summary["unmatched_a"] == 1
