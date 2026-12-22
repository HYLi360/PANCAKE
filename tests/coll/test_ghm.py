#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Tests for the Gene Homology Matrix dot plot (wgdi dotplot-style)."""

from __future__ import annotations

import conftest
from pancake.coll import io
from pancake.coll.ghm import (
    gene_locations,
    grade_hits,
    plot_ghm,
    read_coll_anchors,
)


def _fixture_blast():
    import conftest as c

    return c.all_fixtures()[0]["blast"]  # f1


def test_grade_hits_colors_follow_engine_convention():
    """One red hit (best), blue up to 4+multiple, gray to repeat_number;
    self hits and duplicate pairs are dropped."""
    blast = _fixture_blast()
    graded = grade_hits(blast, multiple=1, repeat_number=10, score=0, evalue=1e9)
    assert set(graded["color"]) <= {"red", "blue", "gray"}
    reds = graded[graded["color"] == "red"]
    assert (reds.groupby("gene1").size() <= 1).all()
    # best hit per query gene is red and carries the top bitscore
    best = graded[graded["gene1"] == "gA1_001"].sort_values("bitscore").iloc[-1]
    assert best["color"] == "red"
    # no self hits survive
    assert (graded["gene1"] != graded["gene2"]).all()


def test_grade_hits_filters_score_and_duplicates():
    blast = _fixture_blast()
    graded = grade_hits(blast, score=1000, evalue=1e9)
    assert graded.empty
    graded = grade_hits(blast, score=0, evalue=1e9)
    assert not graded.duplicated(subset=["gene1", "gene2"]).any()


def test_grade_hits_blast_reverse_swaps():
    blast = _fixture_blast()
    forward = grade_hits(blast, score=0, evalue=1e9)
    reverse = grade_hits(blast, score=0, evalue=1e9, blast_reverse=True)
    assert set(zip(forward["gene1"], forward["gene2"])) == set(
        zip(reverse["gene2"], reverse["gene1"])
    )


def test_gene_locations_cover_unit_interval():
    fixture = conftest.all_fixtures()[0]
    loc, lens = gene_locations(fixture["bed1"])
    assert abs(float(loc.max()) - 1.0) < 1e-9
    assert lens.sum() == len(fixture["bed1"])
    assert list(lens.index) == ["chrA1", "chrA2"]


def test_read_coll_anchors(tmp_path):
    coll = tmp_path / "x.coll"
    coll.write_text(
        "# Alignment 1: score=100 pvalue=0.01 N=2 chrA&chrB plus\n"
        "gA1\t1\tgB1\t1\t1\n"
        "gA2\t2\tgB2\t2\t1\n"
    )
    assert read_coll_anchors(coll) == {("gA1", "gB1"), ("gA2", "gB2")}


def test_plot_ghm_writes_png(tmp_path):
    fixture = conftest.all_fixtures()[0]
    out = plot_ghm(
        fixture["bed1"],
        fixture["bed2"],
        fixture["blast"],
        tmp_path / "ghm.png",
        score=0,
        evalue=1e9,
        genome1_name="A",
        genome2_name="B",
    )
    assert out.exists()
    assert out.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


def test_ghm_subset_chromosomes(tmp_path):
    """Subsetting bed frames to selected chromosomes plots cleanly."""
    fixture = conftest.all_fixtures()[0]
    bed1 = fixture["bed1"][fixture["bed1"]["chr"].isin(["chrA1"])].reset_index(drop=True)
    bed2 = fixture["bed2"][fixture["bed2"]["chr"].isin(["chrB1", "chrB2"])].reset_index(drop=True)
    out = plot_ghm(
        bed1,
        bed2,
        fixture["blast"],
        tmp_path / "analysis" / "coll" / "ghm_chr.png",
        score=0,
        evalue=1e9,
    )
    assert out.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


def test_plot_ghm_from_disk_tables(tmp_path):
    fixture = conftest.all_fixtures()[0]
    bed_path = tmp_path / "bed.tsv"
    fixture["bed1"].to_csv(bed_path, sep="\t", index=False)
    bed2_path = tmp_path / "bed2.tsv"
    fixture["bed2"].to_csv(bed2_path, sep="\t", index=False)
    blast_path = tmp_path / "blast.tsv"
    with blast_path.open("w") as handle:
        for gene1, gene2, bitscore in zip(
            fixture["blast"]["gene1"],
            fixture["blast"]["gene2"],
            fixture["blast"]["bitscore"],
            strict=True,
        ):
            handle.write(
                f"{gene1}\t{gene2}\t100.0\t300\t0\t0\t1\t300\t1\t300\t1e-20\t{bitscore}\n"
            )
    out = plot_ghm(
        io.read_bed(bed_path),
        io.read_bed(bed2_path),
        io.blast_from_tsv(blast_path),
        tmp_path / "analysis" / "coll" / "ghm.png",
        score=0,
        evalue=1e9,
    )
    assert out.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


def _export_f1_coll(tmp_path):
    """Run the power3 engine on f1 and return the .coll path."""
    engine = conftest.build_power3(conftest.all_fixtures()[0])
    engine.run()
    engine.export("f1", str(tmp_path))
    return tmp_path / "f1.coll"


def _write_ks_for_coll(coll_path, ks_path, base=0.5):
    """A WGDI -ks table covering every anchor pair of the .coll file."""
    from pancake.coll.blockinfo import read_coll_block_anchors

    blocks = read_coll_block_anchors(coll_path)
    with open(ks_path, "w") as handle:
        handle.write("id1\tid2\tka_NG86\tks_NG86\tka_YN00\tks_YN00\n")
        for number, pairs in blocks.items():
            for gene1, gene2 in pairs:
                handle.write(f"{gene1}\t{gene2}\t0.1\t{base * number}\t0.1\t0.6\n")


def test_plot_ghm_ks_colors_blocks(tmp_path):
    """With --ks the block anchors are coloured by the block's median Ks
    (WGDI -bk style); --ks-range skips the blocks outside the window."""
    fixture = conftest.all_fixtures()[0]
    coll = _export_f1_coll(tmp_path)
    ks = tmp_path / "ks.tsv"
    _write_ks_for_coll(coll, ks)
    out = plot_ghm(
        fixture["bed1"],
        fixture["bed2"],
        fixture["blast"],
        tmp_path / "ghm_ks.png",
        score=0,
        evalue=1e9,
        coll_file=coll,
        ks_file=ks,
    )
    assert out.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
    # a window excluding every block still renders (base layers only)
    out2 = plot_ghm(
        fixture["bed1"],
        fixture["bed2"],
        fixture["blast"],
        tmp_path / "ghm_ks_empty.png",
        score=0,
        evalue=1e9,
        coll_file=coll,
        ks_file=ks,
        ks_range=(10.0, 20.0),
    )
    assert out2.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
