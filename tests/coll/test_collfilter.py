#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Tests for the collfilter block-level filter (WGDI -c's counterpart)."""

from __future__ import annotations

import pytest
from pancake.coll.collfilter import parse_coll, run_collfilter
from pancake.coll.ghm import read_coll_anchors
from pancake.coll.profile import read_coll_blocks


def _write_coll(path) -> None:
    """Three blocks: a long clean one, a short weak one, a long other one."""
    path.write_text(
        "# Alignment 1: score=500.0 pvalue=0.0010 N=6 chrA&chrB plus\n"
        + "".join(f"gA{i}\t{i}\tgB{i}\t{i}\t1\n" for i in range(1, 7))
        + "# Alignment 2: score=100.0 pvalue=0.3000 N=3 chrA&chrC minus\n"
        + "".join(f"gA{i}\t{i}\tgC{i}\t{i}\t-1\n" for i in range(1, 4))
        + "# Alignment 3: score=200.0 pvalue=0.0100 N=8 chrA&chrD plus\n"
        + "".join(f"gA{i}\t{i}\tgD{i}\t{i}\t1\n" for i in range(1, 9))
    )


def _write_native_info(path) -> None:
    """Native blockinfo for _write_coll's three blocks."""
    path.write_text(
        "# comment\n"
        "alignment\tchrom1\tchrom2\tdirection\tscore\tpvalue\tdense1\tdense2\tlength\t"
        "loc1startorder\tloc1endorder\tloc2startorder\tloc2endorder\t"
        "loc1startbase\tloc1endbase\tloc2startbase\tloc2endbase\t"
        "homo1\thomo2\thomo3\thomo4\thomo5\ttandem_ratio\n"
        "1\tchrA\tchrB\tplus\t500.0\t0.0010\t0.90\t0.90\t6\t1\t6\t1\t6\t"
        "0\t5900\t0\t5900\t1.0000\t1.0000\t1.0000\t1.0000\t1.0000\t0.1000\n"
        "2\tchrA\tchrC\tminus\t100.0\t0.3000\t0.60\t0.60\t3\t1\t3\t1\t3\t"
        "0\t2900\t0\t2900\t-1.0000\t-1.0000\t-0.5000\t0.0000\t0.5000\t0.9000\n"
        "3\tchrA\tchrD\tplus\t200.0\t0.0100\t0.80\t0.80\t8\t1\t8\t1\t8\t"
        "0\t7900\t0\t7900\t0.5000\t0.7500\t1.0000\t1.0000\t1.0000\t0.0500\n"
    )


def _write_ks(path) -> None:
    """Ks ~0.5 for block 1's pairs, ~1.5 for block 3's; block 2 uncovered."""
    with open(path, "w") as handle:
        handle.write("id1\tid2\tka_NG86\tks_NG86\tka_YN00\tks_YN00\n")
        for i in range(1, 7):
            handle.write(f"gA{i}\tgB{i}\t0.1\t{0.5 + i * 0.01}\t0.1\t0.6\n")
        for i in range(1, 9):
            handle.write(f"gA{i}\tgD{i}\t0.3\t{1.5 + i * 0.01}\t0.3\t1.6\n")


def test_parse_coll_keeps_verbatim_rows(tmp_path):
    coll = tmp_path / "x.coll"
    _write_coll(coll)
    blocks = parse_coll(coll)
    assert [b.number for b in blocks] == [1, 2, 3]
    assert blocks[1].pvalue == 0.3
    assert blocks[1].n == 3
    assert blocks[0].rows[0] == "gA1\t1\tgB1\t1\t1"


def test_default_filter_drops_short_blocks(tmp_path):
    coll = tmp_path / "x.coll"
    _write_coll(coll)
    summary = run_collfilter(coll, tmp_path / "out")
    assert summary["kept"] == 2
    assert summary["dropped"]["length"] == 1
    out = (tmp_path / "out.coll").read_text()
    # renumbered 1..2, statistics and rows verbatim
    assert "# Alignment 1: score=500.0 pvalue=0.0010 N=6 chrA&chrB plus" in out
    assert "# Alignment 2: score=200.0 pvalue=0.0100 N=8 chrA&chrD plus" in out
    assert "gD8\t8" in out
    assert "gC1" not in out
    # the output is a real .coll: downstream readers consume it unchanged
    assert len(read_coll_blocks(tmp_path / "out.coll")) == 2
    assert ("gA1", "gB1") in read_coll_anchors(tmp_path / "out.coll")


def test_pvalue_filter(tmp_path):
    coll = tmp_path / "x.coll"
    _write_coll(coll)
    summary = run_collfilter(coll, tmp_path / "out", pvalue=0.2, min_length=1)
    assert summary["kept"] == 2
    assert summary["dropped"]["pvalue"] == 1


def test_ks_range_filter(tmp_path):
    coll = tmp_path / "x.coll"
    _write_coll(coll)
    ks = tmp_path / "ks.tsv"
    _write_ks(ks)
    summary = run_collfilter(
        coll, tmp_path / "out", ks_path=ks, ks_range=(0.0, 1.0), min_length=1
    )
    # block 1's median ~0.53 passes; block 3's ~1.54 fails; block 2 has
    # no Ks data at all and is dropped by the active filter
    assert summary["kept"] == 1
    assert summary["dropped"]["ks"] == 2
    assert "gB1" in (tmp_path / "out.coll").read_text()


def test_homo_and_tandem_filters_need_info(tmp_path):
    coll = tmp_path / "x.coll"
    _write_coll(coll)
    with pytest.raises(ValueError, match="--info"):
        run_collfilter(coll, tmp_path / "out", homo=(0.0, 1.0))
    with pytest.raises(ValueError, match="--info"):
        run_collfilter(coll, tmp_path / "out", drop_tandem=True)


def test_homo_filter_with_native_info(tmp_path):
    coll = tmp_path / "x.coll"
    _write_coll(coll)
    info = tmp_path / "x.blockinfo"
    _write_native_info(info)
    # homo1 >= 0 keeps blocks 1 (1.0) and 3 (0.5), drops 2 (-1.0)
    summary = run_collfilter(
        coll, tmp_path / "out", info_path=info, homo=(0.0, 1.0), min_length=1
    )
    assert summary["kept"] == 2
    assert summary["dropped"]["homo"] == 1
    # --multiple selects the homo column: homo4 of block 2 is 0.0 -> kept
    summary = run_collfilter(
        coll, tmp_path / "out2", info_path=info, homo=(0.0, 1.0), multiple=4,
        min_length=1,
    )
    assert summary["kept"] == 3
    # the filtered native blockinfo is written alongside, renumbered in step
    filtered = (tmp_path / "out.blockinfo").read_text()
    assert filtered.startswith("alignment\t")  # a plain TSV: no preamble
    # ... and the comment line of the input file is not carried over
    assert not any(ln.startswith("#") for ln in filtered.splitlines())
    lines = [ln for ln in filtered.splitlines() if ln and not ln.startswith("#")]
    assert [ln.split("\t")[0] for ln in lines[1:]] == ["1", "2"]
    assert "chrC" not in filtered


def test_drop_tandem(tmp_path):
    coll = tmp_path / "x.coll"
    _write_coll(coll)
    info = tmp_path / "x.blockinfo"
    _write_native_info(info)
    summary = run_collfilter(
        coll, tmp_path / "out", info_path=info, drop_tandem=True, min_length=1
    )
    assert summary["dropped"]["tandem"] == 1  # block 2, tandem_ratio 0.9
    assert summary["kept"] == 2


def test_ks_range_via_wgdi_info(tmp_path):
    """A WGDI -bi CSV drives the Ks window through its ks_median column."""
    coll = tmp_path / "x.coll"
    _write_coll(coll)
    wgdi_csv = tmp_path / "wgdi.csv"
    wgdi_csv.write_text(
        "id,chr1,chr2,pvalue,length,ks_median,ks_average,homo1,tandem_ratio\n"
        "b1,chrA,chrB,0.001,6,0.5,0.51,1.0,0.1\n"
        "b2,chrA,chrC,0.3,3,1.5,1.6,0.2,0.9\n"
        "b3,chrA,chrD,0.01,8,1.5,1.6,0.5,0.05\n"
    )
    summary = run_collfilter(
        coll, tmp_path / "out", info_path=wgdi_csv, ks_range=(0.0, 1.0),
        min_length=1,
    )
    assert summary["kept"] == 1
    # no native .blockinfo is written for a WGDI-format info
    assert summary["blockinfo"] is None
    assert not (tmp_path / "out.blockinfo").exists()


def test_ks_range_requires_a_source(tmp_path):
    coll = tmp_path / "x.coll"
    _write_coll(coll)
    with pytest.raises(ValueError, match="--ks"):
        run_collfilter(coll, tmp_path / "out", ks_range=(0.0, 1.0))


def test_info_block_number_mismatch_raises(tmp_path):
    """An --info from another run would silently misalign the row-keyed
    statistics (homo/tandem/ks); a block-number set mismatch is a hard
    error, in both directions."""
    coll = tmp_path / "blocks.coll"
    _write_coll(coll)
    info = tmp_path / "short.blockinfo"
    _write_native_info(info)
    lines = info.read_text().splitlines(keepends=True)
    info.write_text("".join(lines[:-1]))  # 3 blocks, 2 info rows
    with pytest.raises(ValueError, match="does not describe"):
        run_collfilter(coll, tmp_path / "out", info_path=info)

    two_blocks = tmp_path / "two.coll"
    two_blocks.write_text(
        "# Alignment 1: score=500.0 pvalue=0.0010 N=6 chrA&chrB plus\n"
        + "".join(f"gA{i}\t{i}\tgB{i}\t{i}\t1\n" for i in range(1, 7))
        + "# Alignment 2: score=100.0 pvalue=0.3000 N=3 chrA&chrC minus\n"
        + "".join(f"gA{i}\t{i}\tgC{i}\t{i}\t-1\n" for i in range(1, 4))
    )
    full_info = tmp_path / "full.blockinfo"
    _write_native_info(full_info)
    with pytest.raises(ValueError, match="does not describe"):
        run_collfilter(two_blocks, tmp_path / "out2", info_path=full_info)


def test_collfilter_end_to_end_and_homo_requires_info(tmp_path):
    coll = tmp_path / "x.coll"
    _write_coll(coll)
    summary = run_collfilter(coll, tmp_path / "out")
    assert summary["kept"] == 2
    assert (tmp_path / "out.coll").is_file()
    with pytest.raises(ValueError, match="--info"):
        run_collfilter(coll, tmp_path / "bad", homo=(0.0, 1.0))
