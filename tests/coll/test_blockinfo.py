#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Tests for the blockinfo statistics module (compute + readers)."""

from __future__ import annotations

import pandas as pd
import polars as pl
import pytest
import conftest
from pancake.coll.blockinfo import (
    BLOCKINFO_COLUMNS,
    block_ks_medians,
    homo_score_index,
    is_native_info,
    read_blockinfo,
    read_coll_block_anchors,
    read_info,
    read_ks_table,
    read_wgdi_blockinfo,
    tandem_gene_set,
)


def _power3_export(fixture: dict, tmp_path):
    engine = conftest.build_power3(fixture)
    engine.run()
    engine.export(fixture["name"], str(tmp_path))
    return tmp_path / f"{fixture['name']}.blockinfo"


def test_export_writes_native_blockinfo(tmp_path):
    """The export writes one row per .coll block, keyed by alignment."""
    fixture = conftest.all_fixtures()[0]  # f1
    info_path = _power3_export(fixture, tmp_path)
    info = read_blockinfo(info_path)
    assert tuple(info.columns) == BLOCKINFO_COLUMNS
    assert info["alignment"].tolist() == [1, 2]
    # the join key matches the .coll header numbering
    blocks = read_coll_block_anchors(tmp_path / "f1.coll")
    assert sorted(blocks) == info["alignment"].tolist()
    assert info["length"].tolist() == [len(blocks[1]), len(blocks[2])]
    # the plus block is all best-hit anchors: every homo mean is 1
    plus = info[info["direction"] == "plus"].iloc[0]
    assert plus[["homo1", "homo2", "homo3", "homo4", "homo5"]].tolist() == [1.0] * 5
    # f1 is cross-genome with disjoint chromosome names: no tandem evidence
    assert (info["tandem_ratio"] == 0).all()


def test_native_blockinfo_starts_at_the_header(tmp_path):
    """A native .blockinfo is a plain TSV: the column header is its first
    line. There is no comment preamble (it used to be six lines of
    ``pd.read_csv`` advice)."""
    info_path = _power3_export(conftest.all_fixtures()[0], tmp_path)
    lines = info_path.read_text().splitlines()
    assert lines[0] == "\t".join(BLOCKINFO_COLUMNS)
    assert not any(line.startswith("#") for line in lines)
    assert is_native_info(info_path)


# The comment preamble of files written before it was dropped.
_LEGACY_PREAMBLE = (
    "# This is a standard TSV file.\n"
    "# Please use this to read if you're using Python:\n"
    "# ```\n"
    "# import pandas as pd\n"
    "# blockinfo = pd.read_csv(blockinfo_path_here, sep='\\t', comment='#')\n"
    "# ```\n"
)


def test_legacy_preamble_still_reads(tmp_path):
    """Stored .blockinfo files that carry the old preamble stay
    readable and dispatch as native; the rows are the current file's."""
    info_path = _power3_export(conftest.all_fixtures()[0], tmp_path)
    legacy = tmp_path / "legacy.blockinfo"
    legacy.write_text(_LEGACY_PREAMBLE + info_path.read_text())
    assert is_native_info(legacy)
    pd.testing.assert_frame_equal(read_info(legacy), read_info(info_path))


def test_export_tandem_ratio_self_mode(tmp_path):
    """Self-collinearity flags the adjacent paralog pairs as tandem."""
    fixture = conftest.all_fixtures()[1]  # f2
    rows = [
        (g1, g2, bits)
        for (g1, g2, bits) in fixture["blast"].values.tolist()
        if g1 != g2
    ]
    blast_pl = pl.DataFrame(
        rows,
        schema={"gene1": pl.String, "gene2": pl.String, "bitscore": pl.Float64},
        orient="row",
    )
    engine = conftest.build_power3({**fixture, "blast_pl": blast_pl})
    engine.run()
    assert engine._tandem_genes  # f2 embeds adjacent paralog hits
    engine.export("f2", str(tmp_path))
    info = read_blockinfo(tmp_path / "f2.blockinfo")
    assert (info["tandem_ratio"] > 0).any()


def test_homo_score_index_buckets():
    """rank <= m scores 1, rank <= m+4 scores 0, the gray tail scores -1."""
    blast = pl.DataFrame(
        {
            "gene1": ["g1"] * 8,
            "gene2": [f"gB{i}" for i in range(8)],
            "bitscore": [800, 700, 600, 500, 400, 300, 200, 100],
            "loc1": [1] * 8,
            "loc2": list(range(1, 9)),
            "_src_row": list(range(8)),
        }
    )
    index = homo_score_index(blast)
    # rank 1: red for every m; rank 2: red from m=2; rank 7: blue from
    # m=3 (the blue bucket reaches m+4), never red; rank 8 likewise.
    assert index[(1, 1)] == [1.0] * 5
    assert index[(1, 2)] == [0.0, 1.0, 1.0, 1.0, 1.0]
    assert index[(1, 7)] == [-1.0, -1.0, 0.0, 0.0, 0.0]
    assert index[(1, 8)] == [-1.0, -1.0, -1.0, 0.0, 0.0]


def test_tandem_gene_set_window():
    """Only same-chromosome paralogs within the order window flag."""
    bed1 = pl.DataFrame({"gene1": ["g1", "g2", "g3"], "order": [1, 2, 3]})
    bed2 = pl.DataFrame({"gene2": ["g1", "g2", "g3"], "order": [1, 2, 3]})
    blast = pl.DataFrame(
        {
            "gene1": ["g1", "g1"],
            "gene2": ["g2", "g3"],
            "chr1": ["c", "c"],
            "chr2": ["c", "c"],
        }
    )
    assert tandem_gene_set(blast, bed1, bed2, tandem_length=1) == {"g1", "g2"}
    assert tandem_gene_set(blast, bed1, bed2, tandem_length=2) == {"g1", "g2", "g3"}


def _write_ks(path, rows):
    with open(path, "w") as handle:
        handle.write("id1\tid2\tka_NG86\tks_NG86\tka_YN00\tks_YN00\n")
        for row in rows:
            handle.write("\t".join(str(v) for v in row) + "\n")


def test_read_ks_table_bidirectional(tmp_path):
    ks_path = tmp_path / "ks.tsv"
    _write_ks(ks_path, [("gA1", "gB1", 0.1, 0.5, 0.1, 0.6), ("gA2", "gB2", 0.2, 1.5, 0.2, 1.7)])
    index = read_ks_table(ks_path)
    assert index[("gA1", "gB1")] == 0.5
    assert index[("gB1", "gA1")] == 0.5
    index_yn = read_ks_table(ks_path, ks_col="ks_YN00")
    assert index_yn[("gA2", "gB2")] == 1.7
    with pytest.raises(ValueError, match="missing column"):
        read_ks_table(ks_path, ks_col="ks_XX")


def test_read_wgdi_blockinfo_normalizes(tmp_path):
    """The WGDI -bi CSV is normalized to native column names, joined by
    row position; the list-in-a-cell columns are dropped."""
    wgdi_csv = tmp_path / "wgdi.csv"
    wgdi_csv.write_text(
        "id,chr1,chr2,start1,end1,start2,end2,pvalue,length,ks_median,ks_average,"
        "homo1,homo2,homo3,homo4,homo5,block1,block2,ks,tandem_ratio,density1,"
        "density2,class1,class2\n"
        "b1,chrA,chrB,1,900,1,900,0.001,6,0.5,0.51,1.0,1.0,1.0,1.0,1.0,"
        "\"gA1,gA2\",\"gB1,gB2\",\"0.5,0.5\",0.1,0.7,0.8,x,y\n"
        "b2,chrA,chrC,1,900,1,900,0.3,3,1.5,1.6,0.2,0.4,0.6,0.8,1.0,"
        "\"gA3\",\"gC1\",\"1.5\",0.9,0.5,0.4,x,y\n"
    )
    info = read_wgdi_blockinfo(wgdi_csv)
    assert info["alignment"].tolist() == [1, 2]
    assert info["pvalue"].tolist() == [0.001, 0.3]
    assert info["ks_median"].tolist() == [0.5, 1.5]
    assert info["dense1"].tolist() == [0.7, 0.5]
    assert "block1" not in info.columns
    assert info["homo1"].tolist() == [1.0, 0.2]


def test_read_info_dispatches(tmp_path):
    fixture = conftest.all_fixtures()[0]
    info_path = _power3_export(fixture, tmp_path)
    assert is_native_info(info_path)
    native = read_info(info_path)
    assert tuple(native.columns) == BLOCKINFO_COLUMNS

    wgdi_csv = tmp_path / "wgdi.csv"
    wgdi_csv.write_text("id,chr1,chr2,pvalue,length\nb1,chrA,chrB,0.001,6\n")
    assert not is_native_info(wgdi_csv)
    assert read_info(wgdi_csv)["alignment"].tolist() == [1]


def test_read_coll_block_anchors_keeps_numbering(tmp_path):
    coll = tmp_path / "x.coll"
    coll.write_text(
        "# Alignment 1: score=100 pvalue=0.01 N=2 chrA&chrB plus\n"
        "gA1\t1\tgB1\t1\t1\n"
        "gA2\t2\tgB2\t2\t1\n"
        "# Alignment 2: score=50 pvalue=0.5 N=1 chrA&chrC minus\n"
        "# Alignment 3: score=80 pvalue=0.02 N=1 chrA&chrD plus\n"
        "gA9\t9\tgD9\t9\t1\n"
    )
    blocks = read_coll_block_anchors(coll)
    assert blocks[1] == [("gA1", "gB1"), ("gA2", "gB2")]
    assert blocks[2] == []  # header-only blocks keep their number
    assert blocks[3] == [("gA9", "gD9")]


def test_block_ks_medians():
    ks_index = {("gA1", "gB1"): 0.4, ("gA2", "gB2"): 0.6}
    blocks = {1: [("gA1", "gB1"), ("gA2", "gB2")], 2: [("gA9", "gB9")]}
    medians = block_ks_medians(blocks, ks_index)
    assert medians == {1: 0.5}  # block 2 has no Ks data at all


# Regressed on genomes with numeric labels: the readers inferred chromosome
# and gene ids as numbers, while every .coll consumer compares them with
# the file text.
def test_blockinfo_readers_keep_numeric_labels_as_text(tmp_path):
    info_path = tmp_path / "x.blockinfo"
    info_path.write_text(
        "\t".join(BLOCKINFO_COLUMNS)
        + "\n"
        + "1\t1\t10\tplus\t100\t0.0100\t1.00\t1.00\t3\t1\t3\t1\t3\t100\t900\t100\t900"
        "\t1.0000\t1.0000\t1.0000\t1.0000\t1.0000\t0.0000\n"
    )
    info = read_blockinfo(info_path)
    assert info["chrom1"].tolist() == ["1"]
    assert info["chrom2"].tolist() == ["10"]
    assert info["direction"].tolist() == ["plus"]
    # the join key and the statistics stay numeric
    assert info["alignment"].tolist() == [1]
    assert info["length"].tolist() == [3]
    assert info["homo1"].tolist() == [1.0]

    wgdi_csv = tmp_path / "wgdi.csv"
    wgdi_csv.write_text("id,chr1,chr2,pvalue,length\nb1,1,10,0.001,6\n")
    info = read_wgdi_blockinfo(wgdi_csv)
    assert info["chrom1"].tolist() == ["1"]
    assert info["chrom2"].tolist() == ["10"]
    assert info["pvalue"].tolist() == [0.001]
    assert info["length"].tolist() == [6]


def test_read_ks_table_keeps_ids_as_their_text(tmp_path):
    """The keys are the literal ids the .coll files carry, whether they
    look like numbers or like missing-value tokens."""
    ks_path = tmp_path / "ks.tsv"
    _write_ks(ks_path, [(1, 10, 0.1, 0.5, 0.1, 0.6), ("1e3", "NA", 0.2, 1.5, 0.2, 1.7)])
    index = read_ks_table(ks_path)
    assert index[("1", "10")] == 0.5
    assert index[("10", "1")] == 0.5
    assert index[("1e3", "NA")] == 1.5
    assert len(index) == 4
