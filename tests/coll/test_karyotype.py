#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""karyotype: centre-axis painting, segments, summary, consensus vote.

The fixture is a two-chromosome axis (chrA a01..a10, chrB b01..b10) and
three genomes: g1 and g2 paint chrA plus, g3 paints it minus (the 2/3
majority-vote case); on chrB all three paint minus, but g2 comes in two
scaffold halves (gS1/gS2) — the fragmented-assembly segment split. A
self-collinearity block pairs chrA with chrB for the paralog class.
"""

from __future__ import annotations

import pandas as pd
import pytest

from pancake.coll import io
from pancake.coll.karyotype import run_karyotype


def _center_bed(tmp_path):
    bed = pd.DataFrame(
        {
            "chr": ["chrA"] * 10 + ["chrB"] * 10,
            "gene_id": [f"a{i:02d}" for i in range(1, 11)]
            + [f"b{i:02d}" for i in range(1, 11)],
            "start": list(range(100, 10100, 1000)) * 2,
            "end": list(range(900, 10900, 1000)) * 2,
            "strand": ["+"] * 20,
            "order": list(range(1, 11)) * 2,
        }
    )
    path = tmp_path / "center.bed"
    bed.to_csv(path, sep="\t", index=False)
    return bed, path


def _write_coll(path, blocks):
    """blocks: list of (chr1, chr2, direction, [(gene1, gene2), ...])."""
    with open(path, "w", encoding="utf-8") as handle:
        for i, (chr1, chr2, direction, anchors) in enumerate(blocks, start=1):
            handle.write(
                f"# Alignment {i}: score=100.0 pvalue=0.001 N={len(anchors)} "
                f"{chr1}&{chr2} {direction}\n"
            )
            for loc, (gene1, gene2) in enumerate(anchors, start=1):
                handle.write(f"{gene1}\t{loc}\t{gene2}\t{loc}\t1\n")
    return path


def _coll_files(tmp_path):
    a_pairs = [(f"a{i:02d}", f"x{i:02d}") for i in range(1, 9)]
    b_pairs = [(f"b{i:02d}", f"y{i:02d}") for i in range(1, 11)]
    g1 = _write_coll(
        tmp_path / "g1.coll",
        [
            ("chrA", "gX", "plus", a_pairs),
            ("chrB", "gY", "minus", b_pairs),
        ],
    )
    g2 = _write_coll(
        tmp_path / "g2.coll",
        [
            ("chrA", "gP", "plus", a_pairs),
            ("chrB", "gS1", "minus", b_pairs[:5]),
            ("chrB", "gS2", "minus", b_pairs[5:]),
        ],
    )
    g3 = _write_coll(
        tmp_path / "g3.coll",
        [
            ("chrA", "gQ", "minus", a_pairs),
            ("chrB", "gY", "minus", b_pairs),
        ],
    )
    return [("g1", g1), ("g2", g2), ("g3", g3)]


def _self_coll(tmp_path):
    pairs = [(f"a{i:02d}", f"b{i:02d}") for i in range(1, 6)]
    return _write_coll(tmp_path / "self.coll", [("chrA", "chrB", "plus", pairs)])


def _run(tmp_path, with_self=True, **kwargs):
    bed, _path = _center_bed(tmp_path)
    summary = run_karyotype(
        bed,
        _coll_files(tmp_path),
        _self_coll(tmp_path) if with_self else None,
        tmp_path / "k",
        **kwargs,
    )
    return summary


def _rows(path):
    lines = path.read_text().splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]]


def test_paint_table_cells(tmp_path):
    _run(tmp_path)
    rows = _rows(tmp_path / "k.paint.tsv")
    assert len(rows) == 20
    by_gene = {r["gene_id"]: r for r in rows}
    assert by_gene["a01"]["g1"] == "gX:+:B1"
    assert by_gene["a01"]["g2"] == "gP:+:B1"
    assert by_gene["a01"]["g3"] == "gQ:-:B1"
    assert by_gene["a01"]["self_block"] == "B1"
    assert by_gene["b01"]["g1"] == "gY:-:B2"
    # a09/a10 are anchored by no block of any genome
    assert by_gene["a09"]["g1"] == ""
    assert by_gene["a09"]["self_block"] == ""


def test_segments_split_fragmented_scaffolds(tmp_path):
    _run(tmp_path)
    rows = _rows(tmp_path / "k.segments.tsv")
    g2_chrB = [r for r in rows if r["genome"] == "g2" and r["center_chr"] == "chrB"]
    # one scaffold half per segment: the fragmented assembly splits
    assert [r["target_chr"] for r in g2_chrB] == ["gS1", "gS2"]
    assert g2_chrB[0]["start_order"] == "1" and g2_chrB[0]["end_order"] == "5"
    assert g2_chrB[1]["start_order"] == "6" and g2_chrB[1]["end_order"] == "10"
    g1_chrB = [r for r in rows if r["genome"] == "g1" and r["center_chr"] == "chrB"]
    assert len(g1_chrB) == 1
    assert g1_chrB[0]["orientation"] == "-"
    assert g1_chrB[0]["n_genes"] == "10"


def test_chr_summary(tmp_path):
    _run(tmp_path)
    rows = _rows(tmp_path / "k.chr_summary.tsv")
    by_pair = {(r["center_chr"], r["genome"]): r for r in rows}
    chrA_g1 = by_pair[("chrA", "g1")]
    assert chrA_g1["genes_total"] == "10"
    assert chrA_g1["genes_painted"] == "8"
    assert chrA_g1["painted_fraction"] == "0.8000"
    assert chrA_g1["orientation_concordance"] == "1.0000"
    assert by_pair[("chrB", "g2")]["n_segments"] == "2"
    assert by_pair[("chrB", "g1")]["n_segments"] == "1"


def test_consensus_majority_vote(tmp_path):
    summary = _run(tmp_path)
    assert summary["vote_threshold"] == 2  # 2/3 of 3 genomes
    rows = _rows(tmp_path / "k.consensus.tsv")
    by_chr = {r["center_chr"]: r for r in rows}
    # chrA: g1+g2 plus vs g3 minus -> plus with two supporters
    assert by_chr["chrA"]["orientation"] == "+"
    assert by_chr["chrA"]["n_support"] == "2"
    assert by_chr["chrA"]["genomes"] == "g1,g2"
    assert by_chr["chrA"]["n_genes"] == "8"
    # chrB: all three minus
    assert by_chr["chrB"]["orientation"] == "-"
    assert by_chr["chrB"]["n_support"] == "3"


def test_consensus_absorbs_nonconsensus_gaps(tmp_path):
    bed, _path = _center_bed(tmp_path)
    # a04/a05 painted by g1 alone (below the 2/3 vote): a non-consensus
    # gap inside an otherwise solid plus run
    g1 = _write_coll(
        tmp_path / "g1.coll",
        [("chrA", "gX", "plus", [(f"a{i:02d}", f"x{i:02d}") for i in range(1, 9)])],
    )
    g2 = _write_coll(
        tmp_path / "g2.coll",
        [
            (
                "chrA",
                "gP",
                "plus",
                [(f"a{i:02d}", f"p{i:02d}") for i in (1, 2, 3, 6, 7, 8)],
            )
        ],
    )
    specs = [("g1", g1), ("g2", g2), ("g3", g2)]
    run_karyotype(bed, specs, None, tmp_path / "k")
    rows = _rows(tmp_path / "k.consensus.tsv")
    chrA = [r for r in rows if r["center_chr"] == "chrA"]
    assert len(chrA) == 1  # the 2-order gap is absorbed
    assert chrA[0]["start_order"] == "1" and chrA[0]["end_order"] == "8"
    assert chrA[0]["n_genes"] == "6"
    run_karyotype(bed, specs, None, tmp_path / "k2", segment_gap=2)
    rows = _rows(tmp_path / "k2.consensus.tsv")
    chrA = [r for r in rows if r["center_chr"] == "chrA"]
    assert len(chrA) == 2  # gap 3 > segment_gap 2: the run splits


def test_self_coll_optional_degrades_to_painting(tmp_path):
    _run(tmp_path, with_self=False)
    header = (tmp_path / "k.paint.tsv").read_text().splitlines()[0]
    assert header == "chr\torder\tgene_id\tg1\tg2\tg3"


def test_flipped_coll_sides_are_oriented(tmp_path):
    bed, _path = _center_bed(tmp_path)
    # centre genes sit on side 2; minus flips to plus
    flipped = _write_coll(
        tmp_path / "gf.coll",
        [
            (
                "gZ",
                "chrA",
                "minus",
                [(f"z{i:02d}", f"a{i:02d}") for i in range(1, 9)],
            )
        ],
    )
    run_karyotype(bed, [("gf", flipped)], None, tmp_path / "f")
    rows = _rows(tmp_path / "f.paint.tsv")
    by_gene = {r["gene_id"]: r for r in rows}
    assert by_gene["a01"]["gf"] == "gZ:+:B1"


def test_reports_are_deterministic(tmp_path):
    _run(tmp_path)
    other = tmp_path / "again"
    other.mkdir()
    _run(other)
    for suffix in ("paint", "segments", "chr_summary", "consensus"):
        assert (tmp_path / f"k.{suffix}.tsv").read_bytes() == (
            other / f"k.{suffix}.tsv"
        ).read_bytes()


def test_duplicate_labels_rejected(tmp_path):
    bed, _path = _center_bed(tmp_path)
    colls = _coll_files(tmp_path)
    with pytest.raises(RuntimeError, match="duplicate"):
        run_karyotype(bed, [colls[0], ("g1", colls[1][1])], None, tmp_path / "d")


def test_karyotype_from_bed_file(tmp_path):
    _bed, bed_path = _center_bed(tmp_path)
    colls = _coll_files(tmp_path)
    prefix = tmp_path / "out"
    summary = run_karyotype(io.read_bed(bed_path), colls, None, prefix)
    assert summary["axis_genes"] == 20
    assert (tmp_path / "out.consensus.tsv").is_file()
