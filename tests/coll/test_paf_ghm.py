#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Bare-genome GHM: minimap2 PAF input on base-pair axes.

No gene annotation, no protein alignment: the PAF carries the sequence
lengths (qlen/tlen), the plot maps each alignment to a strand-aware
segment coloured by gap-compressed identity."""

from __future__ import annotations

import pytest

from pancake.coll.ghm import plot_ghm_paf, read_paf


def _write_paf(tmp_path) -> "object":
    """Synthetic PAF: a high-identity diagonal, a '-' strand anti-diagonal,
    a mid-identity segment, and rows the filters must drop."""
    lines = [
        # qname qlen qstart qend strand tname tlen tstart tend nmatch alen mapq
        "qA\t10000\t1000\t4000\t+\ttA\t20000\t2000\t5000\t2950\t3000\t60",  # red
        "qA\t10000\t6000\t9000\t-\ttB\t8000\t1000\t4000\t2700\t3000\t60",  # red, anti
        "qB\t5000\t500\t3500\t+\ttA\t20000\t10000\t13000\t2400\t3000\t60",  # blue (0.8)
        "qB\t5000\t3500\t4500\t+\ttB\t8000\t6000\t7000\t500\t1000\t60",  # gray (0.5)
        "qA\t10000\t0\t500\t+\ttB\t8000\t7000\t7500\t480\t500\t60",  # too short
        "qA\t10000\t0\t2000\t+\ttB\t8000\t0\t2000\t1900\t2000\t10",  # low mapq
        "# a comment line",
        "",
    ]
    path = tmp_path / "aln.paf"
    path.write_text("\n".join(lines) + "\n")
    return path


def test_read_paf_parsing_and_filters(tmp_path):
    paf = read_paf(_write_paf(tmp_path))
    assert len(paf) == 5  # only the too-short row is dropped by default
    row = paf.iloc[0]
    assert row["qname"] == "qA" and row["tname"] == "tA"
    assert row["identity"] == pytest.approx(2950 / 3000)
    # lengths recovered from the PAF itself
    assert set(paf["qlen"]) <= {10000, 5000}


def test_read_paf_thresholds(tmp_path):
    path = _write_paf(tmp_path)
    assert len(read_paf(path, min_alen=2500)) == 3
    assert len(read_paf(path, min_mapq=60)) == 4  # the mapq=10 row drops out
    with pytest.raises(RuntimeError, match="no usable PAF"):
        read_paf(path, min_alen=10**9)


def test_plot_ghm_paf_writes_png_and_is_deterministic(tmp_path):
    from pancake.coll.ghm import plot_ghm_paf

    paf = read_paf(_write_paf(tmp_path))
    out1 = plot_ghm_paf(paf, tmp_path / "a.png", dpi=80)
    out2 = plot_ghm_paf(read_paf(_write_paf(tmp_path)), tmp_path / "b.png", dpi=80)
    assert out1.stat().st_size > 1000
    assert out1.read_bytes() == out2.read_bytes()


def test_plot_ghm_paf_custom_labels(tmp_path):
    out = plot_ghm_paf(
        read_paf(_write_paf(tmp_path)),
        tmp_path / "ghm.png",
        genome1_name="Query",
        genome2_name="Target",
        dpi=80,
    )
    assert out.stat().st_size > 1000


def _write_divergent_paf(tmp_path) -> "object":
    """Whole-genome scale: huge sequences, kb-scale alignments whose
    segments cannot span a single pixel of the base-pair axis."""
    lines = []
    qlen, tlen = 300_000_000, 200_000_000
    for i in range(20):
        qs = i * 10_000_000 + 1000
        ts = i * 7_000_000 + 2000
        lines.append(
            f"qC\t{qlen}\t{qs}\t{qs + 5000}\t+\ttC\t{tlen}\t{ts}\t{ts + 5000}"
            f"\t2500\t5000\t60"
        )
    path = tmp_path / "wgs.paf"
    path.write_text("\n".join(lines) + "\n")
    return path


def test_plot_ghm_paf_falls_back_to_points_at_genome_scale(tmp_path, caplog):
    from pancake.coll.ghm import plot_ghm_paf

    paf = read_paf(_write_divergent_paf(tmp_path))
    with caplog.at_level("WARNING", logger="pancake.coll.ghm"):
        out1 = plot_ghm_paf(paf, tmp_path / "wgs.png", dpi=80)
        out2 = plot_ghm_paf(
            read_paf(_write_divergent_paf(tmp_path)), tmp_path / "wgs2.png", dpi=80
        )
    assert any("below one pixel" in r.message for r in caplog.records)
    assert out1.stat().st_size > 1000
    assert out1.read_bytes() == out2.read_bytes()


def test_plot_ghm_paf_keeps_segments_when_visible(tmp_path, caplog):
    from pancake.coll.ghm import plot_ghm_paf

    paf = read_paf(_write_paf(tmp_path))
    with caplog.at_level("WARNING", logger="pancake.coll.ghm"):
        plot_ghm_paf(paf, tmp_path / "seg.png", dpi=80)
    assert not any("below one pixel" in r.message for r in caplog.records)


# --------------------------------------------------------------- axis order
def test_natural_key_sorts_digits_numerically():
    from pancake.coll.ghm import _natural_key

    names = ["chr10", "chr2", "NC_081823.1", "NC_081805.1", "scaffold_2"]
    ordered = sorted(names, key=_natural_key)
    assert ordered == [
        "chr2",
        "chr10",
        "NC_081805.1",
        "NC_081823.1",
        "scaffold_2",
    ]


def test_sequence_axis_orders(tmp_path):
    from pancake.coll.ghm import _sequence_axis

    lengths = {"big": 5000, "small": 100, "chr2": 900, "chr10": 900}
    spans_len, names_len = _sequence_axis(lengths, "length")
    assert names_len == ["big", "chr10", "chr2", "small"]  # length desc, name ties
    _, names_nat = _sequence_axis(lengths, "natural")
    assert names_nat == ["big", "chr2", "chr10", "small"]
    _, names_in = _sequence_axis(lengths, "input")
    assert names_in == list(lengths)  # insertion order preserved


def test_gene_locations_axis_orders():
    import pandas as pd

    from pancake.coll.ghm import gene_locations

    bed = pd.DataFrame(
        {
            "chr": ["sB", "sB", "sA", "sA", "sA", "sC"],
            "gene_id": ["b1", "b2", "a1", "a2", "a3", "c1"],
            "order": [1, 2, 1, 2, 3, 1],
        }
    )
    loc_input, lens_input = gene_locations(bed, "input")
    assert lens_input.index.tolist() == ["sB", "sA", "sC"]  # first appearance
    loc_len, lens_len = gene_locations(bed, "length")
    assert lens_len.index.tolist() == ["sA", "sB", "sC"]  # 3 > 2 > 1 genes
    assert loc_len["a1"] < loc_len["b1"]  # sA now precedes sB on the axis


def test_plot_ghm_paf_natural_axis(tmp_path):
    out = plot_ghm_paf(
        read_paf(_write_paf(tmp_path)),
        tmp_path / "nat.png",
        axis_order="natural",
        dpi=80,
    )
    assert out.stat().st_size > 1000
