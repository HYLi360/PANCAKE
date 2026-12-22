#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Multiplicon assembly + profile rescan (i-ADHoRe-style iteration).

The synthetic triplication fixture is the acceptance case: copy1<->copy2
form a clean 40-anchor block, copy3 has degenerated to 14 scattered
anchors (below over_gap, so no pairwise block exists) — the profile
rescan must recover copy3 as a third level through the blast alphabet.
"""

from __future__ import annotations

import pandas as pd
import polars as pl

import conftest
from pancake.coll import io, power3
from pancake.coll.profile import (
    assemble_multiplicons,
    read_coll_blocks,
    run_multiplicon,
)
from pancake.cli import main

N = 40
DEGEN_IDX = list(range(1, N + 1, 3))  # 14 scattered surviving anchors


def _triplication():
    """chrT1/chrT2/chrT3: two clean copies, one degenerated third copy."""
    bed_pl = pl.DataFrame(
        {
            "chr": [f"chrT{c}" for c in (1, 2, 3) for _ in range(N)],
            "gene_id": [f"t{c}_{i:03d}" for c in (1, 2, 3) for i in range(1, N + 1)],
            "start": [i * 1000 for _ in (1, 2, 3) for i in range(N)],
            "end": [i * 1000 + 900 for _ in (1, 2, 3) for i in range(N)],
            "strand": ["+"] * (3 * N),
            "order": list(range(1, N + 1)) * 3,
        }
    )
    pairs = [(f"t1_{i:03d}", f"t2_{i:03d}", 500) for i in range(1, N + 1)]
    pairs += [(f"t1_{i:03d}", f"t3_{i:03d}", 400) for i in DEGEN_IDX]
    pairs.sort()
    blast_pl = pl.DataFrame(
        {
            "gene1": [p[0] for p in pairs],
            "gene2": [p[1] for p in pairs],
            "bitscore": [p[2] for p in pairs],
        }
    )
    blast_pd = pd.DataFrame(pairs, columns=["gene1", "gene2", "bitscore"])
    bed_pd = pd.DataFrame(
        {
            "chr": bed_pl["chr"].to_list(),
            "gene_id": bed_pl["gene_id"].to_list(),
            "start": bed_pl["start"].to_list(),
            "end": bed_pl["end"].to_list(),
            "strand": bed_pl["strand"].to_list(),
            "order": bed_pl["order"].to_list(),
        }
    )
    return bed_pd, bed_pl, blast_pd, blast_pl


def _run_power3_coll(tmp_path):
    """Run power3 on the triplication and return (bed_pd, blast_pd, coll)."""
    bed_pd, bed_pl, blast_pd, blast_pl = _triplication()
    engine = power3.Collinearity(
        bed1=conftest.to_power_bed(bed_pl.clone()),
        bed2=conftest.to_power_bed(bed_pl.clone()),
        blast=blast_pl,
        tandem_window=0,
    )
    engine.run()
    # sanity: exactly one pairwise block (the clean copy pair); the
    # degenerated copy stays below over_gap and forms none
    assert sum(len(res) for res in engine.resls) == 1
    engine.export("tri", tmp_path)
    return bed_pd, blast_pd, tmp_path / "tri.coll"


def test_profile_rescan_recovers_degenerated_third_copy(tmp_path):
    bed_pd, blast_pd, coll = _run_power3_coll(tmp_path)
    out = tmp_path / "tri.multiplicons.tsv"
    multiplicons = run_multiplicon(bed_pd, None, blast_pd, coll, out)

    assert len(multiplicons) == 1
    rows = [
        dict(zip(out.read_text().splitlines()[0].split("\t"), line.split("\t")))
        for line in out.read_text().splitlines()[1:]
    ]
    by_chr = {r["chr"]: r for r in rows}
    assert set(by_chr) == {"chrT1", "chrT2", "chrT3"}
    assert by_chr["chrT1"]["source"] == "block"
    assert by_chr["chrT2"]["source"] == "block"
    # the recovered third level: the full degenerate span, all 14 anchors
    assert by_chr["chrT3"]["source"] == "round1"
    assert by_chr["chrT3"]["start_order"] == "1"
    assert by_chr["chrT3"]["end_order"] == str(N)
    assert by_chr["chrT3"]["n_anchors"] == str(len(DEGEN_IDX))
    # level numbering follows (chr, start)
    assert [r["level"] for r in rows] == ["1", "2", "3"]


def test_rescan_disabled_with_zero_rounds(tmp_path):
    bed_pd, blast_pd, coll = _run_power3_coll(tmp_path)
    out = tmp_path / "tri.multiplicons.tsv"
    multiplicons = run_multiplicon(bed_pd, None, blast_pd, coll, out, max_rounds=0)
    assert len(multiplicons) == 1
    lines = out.read_text().strip().split("\n")
    assert len(lines) == 1 + 2  # header + the two block levels only


def test_multiplicon_report_is_deterministic(tmp_path):
    bed_pd, blast_pd, coll = _run_power3_coll(tmp_path)
    a = tmp_path / "a.tsv"
    b = tmp_path / "b.tsv"
    run_multiplicon(bed_pd, None, blast_pd, coll, a)
    run_multiplicon(bed_pd, None, blast_pd, coll, b)
    assert a.read_bytes() == b.read_bytes()


def test_read_coll_blocks_and_assembly(tmp_path):
    """Parser mechanics + region merging: two blocks whose chrA spans
    overlap merge into one locus, so the component has 2 levels."""
    coll = tmp_path / "mini.coll"
    coll.write_text(
        "# Alignment 1: score=100 pvalue=0.01 N=2 chrA&chrB plus\n"
        "gA1\t1\tgB1\t1\t1\n"
        "gA2\t2\tgB2\t2\t1\n"
        "# Alignment 2: score=90 pvalue=0.02 N=2 chrA&chrC plus\n"
        "gA2\t2\tgC1\t5\t1\n"
        "gA3\t3\tgC2\t6\t1\n"
    )
    blocks = read_coll_blocks(coll)
    assert len(blocks) == 2
    assert (blocks[0].chr1, blocks[0].chr2) == ("chrA", "chrB")
    assert blocks[1].anchors[0] == ("gA2", 2, "gC1", 5)

    multiplicons = assemble_multiplicons(blocks, region_overlap=0.5)
    # chrA regions 1-2 and 2-3 overlap >= 50% of the shorter -> one locus;
    # the two blocks connect it to chrB and chrC: one multiplicon, 3 loci
    assert len(multiplicons) == 1
    assert len(multiplicons[0]["locus_ids"]) == 3
    assert {lc["chr"] for lc in multiplicons[0]["loci"]} == {"chrA", "chrB", "chrC"}


def test_cli_multiplicon_end_to_end(tmp_path):
    bed_pd, _bed_pl, blast_pd, _blast_pl = _triplication()
    bed_path = tmp_path / "bed.tsv"
    bed_pd.to_csv(bed_path, sep="\t", index=False)
    blast_path = tmp_path / "blast.tsv"
    with blast_path.open("w") as handle:
        for g1, g2, bits in blast_pd.itertuples(index=False):
            handle.write(
                f"{g1}\t{g2}\t100.0\t300\t0\t0\t1\t300\t1\t300\t1e-20\t{bits}\n"
            )

    coll_prefix = tmp_path / "tri"
    code = main(
        [
            "coll",
            "--bed",
            str(bed_path),
            "--blast-file",
            str(blast_path),
            "--impl",
            "power3",
            "--tandem-window",
            "0",
            "--out-prefix",
            str(coll_prefix),
        ]
    )
    assert code == 0

    out = tmp_path / "tri.multiplicons.tsv"
    run_multiplicon(
        io.read_bed(bed_path),
        None,
        io.blast_from_tsv(blast_path, exclude_self=True),
        tmp_path / "tri.coll",
        out,
    )
    text = out.read_text()
    assert "round1" in text
    assert "chrT3" in text
