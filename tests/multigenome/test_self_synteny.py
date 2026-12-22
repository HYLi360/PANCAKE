#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

from __future__ import annotations

import csv

from pancake.multigenome import (
    Gene,
    Panel,
    SelfSyntenyConfig,
    scan_intrachromosomal_self_synteny,
    write_self_synteny_tsv,
)


def _make_chrom_panel(genome: str, chrom_sizes: dict[str, int]) -> Panel:
    genes = []
    for chrom, n in chrom_sizes.items():
        for i in range(1, n + 1):
            genes.append(Gene(genome, f"{chrom}_g{i:04d}", chrom, i))
    return Panel(genes)


def test_recovers_plus_and_minus_intrachromosomal_ncf_paralogs_and_skips_diagonal():
    """Recovers NCF-fused intrachromosomal paralogs on same chromosome in both
    plus and minus orientations while excluding diagonal & local tandems."""
    panel = _make_chrom_panel("Bd", {"Bd02": 300, "Bd04": 300})
    hits: list[tuple[str, str, float, float]] = []

    # Self-diagonal hits (must be skipped)
    for i in range(1, 301):
        hits.append((f"Bd02_g{i:04d}", f"Bd02_g{i:04d}", 500.0, 0.0))

    # Local tandem array within gap < 50 on Bd02 (orders 10..25 vs 15..30 -> diff=5, must be skipped)
    for i in range(10, 26):
        hits.append((f"Bd02_g{i:04d}", f"Bd02_g{i + 5:04d}", 300.0, 1e-40))

    # True co-linear (+) NCF-fused ancient paralog on Bd02: [20..39] <-> [180..199] (20 anchors)
    for k in range(20):
        g1 = f"Bd02_g{20 + k:04d}"
        g2 = f"Bd02_g{180 + k:04d}"
        hits.append((g1, g2, 220.0, 1e-30))
        hits.append((g2, g1, 220.0, 1e-30))  # reverse direction deduplicated into upper triangle

    # True inverted (-) NCF-fused ancient paralog on Bd04: [10..27] <-> [250..233] (18 anchors)
    for k in range(18):
        g1 = f"Bd04_g{10 + k:04d}"
        g2 = f"Bd04_g{250 - k:04d}"
        hits.append((g1, g2, 210.0, 1e-25))

    ks_index = {
        (("Bd", f"Bd02_g{20 + k:04d}"), ("Bd", f"Bd02_g{180 + k:04d}")): 0.85
        for k in range(20)
    }

    res = scan_intrachromosomal_self_synteny(
        panel,
        hits,
        "Bd",
        config=SelfSyntenyConfig(min_gap=50, max_gap=20, min_anchors=5),
        ks_index=ks_index,
    )

    assert len(res.blocks) == 2
    by_chr = {b.chromosome1: b for b in res.blocks}
    assert set(by_chr) == {"Bd02", "Bd04"}

    b2 = by_chr["Bd02"]
    assert b2.genome1 == "Bd" and b2.genome2 == "Bd"
    assert b2.chromosome1 == "Bd02" and b2.chromosome2 == "Bd02"
    assert b2.direction == "plus"
    assert b2.n_anchors == 20
    assert b2.pvalue is not None and b2.pvalue < 1e-6

    b4 = by_chr["Bd04"]
    assert b4.direction == "minus"
    assert b4.n_anchors == 18

    stats_by_chr = {s["chromosome"]: s for s in res.block_stats}
    assert stats_by_chr["Bd02"]["ks_status"] == "evaluated"
    assert stats_by_chr["Bd02"]["median_ks"] == 0.85
    # Bd04 had no Ks values -> must carry explicit "unknown" (Hard Rule #4)
    assert stats_by_chr["Bd04"]["ks_status"] == "unknown"
    assert stats_by_chr["Bd04"]["median_ks"] is None
    assert res.summary["n_diagonal_or_tandem_skipped"] >= 316


def test_self_synteny_bed_blast_files_literal_labels_and_determinism(tmp_path):
    """BED/BLAST file I/O keeps literal text chromosome/gene IDs ('01', 'NA') per Rule #8
    and yields byte-identical deterministic results across runs (Rule #3)."""
    bed_path = tmp_path / "Sp.bed"
    lines = ["chr\tgene_id\tstart\tend\tstrand\torder\n"]
    for chrom in ("01", "NA"):
        for i in range(1, 161):
            gid = f"{chrom}_{i:03d}"
            lines.append(f"{chrom}\t{gid}\t{i * 100}\t{i * 100 + 80}\t+\t{i}\n")
    bed_path.write_text("".join(lines), encoding="utf-8")

    blast_path = tmp_path / "Sp.blast"
    blast_rows = []
    for k in range(12):
        q = f"01_{10 + k:03d}"
        s = f"01_{110 + k:03d}"
        blast_rows.append(f"{q}\t{s}\t85.0\t200\t10\t0\t1\t200\t1\t200\t1e-30\t250.0\n")
        # Tandem neighbor within window=5 should collapse rather than double-count
        s_tan = f"01_{111 + k:03d}"
        blast_rows.append(f"{q}\t{s_tan}\t70.0\t200\t20\t0\t1\t200\t1\t200\t1e-20\t180.0\n")
    for k in range(10):
        q = f"NA_{5 + k:03d}"
        s = f"NA_{130 - k:03d}"
        blast_rows.append(f"{q}\t{s}\t82.0\t200\t12\t0\t1\t200\t1\t200\t1e-28\t240.0\n")
    blast_path.write_text("".join(blast_rows), encoding="utf-8")

    r1 = scan_intrachromosomal_self_synteny(bed_path, blast_path, "Sp")
    r2 = scan_intrachromosomal_self_synteny(bed_path, blast_path, "Sp")
    assert [b.block_id for b in r1.blocks] == [b.block_id for b in r2.blocks]
    assert {b.chromosome1 for b in r1.blocks} == {"01", "NA"}

    tsv_path = tmp_path / "self_synteny.tsv"
    write_self_synteny_tsv(r1, tsv_path)
    with tsv_path.open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 2
    assert {row["chromosome"] for row in rows} == {"01", "NA"}
    assert all(row["median_ks"] == "unknown" for row in rows)
