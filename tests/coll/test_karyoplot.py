#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""karyoplot: ideogram rendering of a karyotype run's reports."""

from __future__ import annotations

import pytest

from pancake.coll.karyoplot import plot_karyotype


def _paint_file(tmp_path, with_self=True):
    lines = [
        "chr\torder\tgene_id\t{}g1\tg2".format("self_block\t" if with_self else "")
    ]
    for chr_v, n in (("chrA", 30), ("chrB", 20)):
        for i in range(1, n + 1):
            self_cell = "B1" if with_self and i <= 5 else ""
            g1 = f"gX:{('+' if i % 3 else '-')}:B1" if i % 2 else ""
            g2 = "gP:+:B2" if i % 4 else ""
            row = [chr_v, str(i), f"{chr_v}_{i:02d}"]
            if with_self:
                row.append(self_cell)
            lines.append("\t".join(row + [g1, g2]))
    path = tmp_path / "k.paint.tsv"
    path.write_text("\n".join(lines) + "\n")
    return path


def _consensus_file(tmp_path):
    path = tmp_path / "k.consensus.tsv"
    path.write_text(
        "segment\tcenter_chr\tstart_order\tend_order\tn_genes\torientation"
        "\tn_support\tgenomes\n"
        "C1\tchrA\t2\t24\t12\t+\t2\tg1,g2\n"
        "C2\tchrB\t5\t18\t7\t-\t2\tg1,g2\n"
    )
    return path


def test_plot_renders_png(tmp_path):
    out = plot_karyotype(
        _paint_file(tmp_path), _consensus_file(tmp_path), tmp_path / "k.png"
    )
    assert out.is_file()
    assert out.stat().st_size > 3000


def test_plot_without_consensus_and_self_column(tmp_path):
    out = plot_karyotype(
        _paint_file(tmp_path, with_self=False), None, tmp_path / "plain.png"
    )
    assert out.is_file()
    assert out.stat().st_size > 3000


def test_plot_is_deterministic(tmp_path):
    paint = _paint_file(tmp_path)
    consensus = _consensus_file(tmp_path)
    a = plot_karyotype(paint, consensus, tmp_path / "a.png")
    b = plot_karyotype(paint, consensus, tmp_path / "b.png")
    assert a.read_bytes() == b.read_bytes()


def test_min_genes_filters_and_rejects_empty(tmp_path):
    paint = _paint_file(tmp_path)
    # chrB (20 genes) drops out; the render still works
    out = plot_karyotype(paint, None, tmp_path / "f.png", min_genes=25)
    assert out.is_file()
    with pytest.raises(RuntimeError, match="no centre chromosome"):
        plot_karyotype(paint, None, tmp_path / "x.png", min_genes=100)


# Regressed on numeric labels: pd.read_csv inferred the centre chromosome
# names as numbers and read a name such as NA as a missing value, which
# dropped the chromosome from the figure.
def test_numeric_and_na_like_chromosome_names(tmp_path):
    """Chromosomes named 1, 10, 2 and NA come back as the literal text in
    the paint table's order, with the consensus report beside them."""
    lines = ["chr\torder\tgene_id\tself_block\tg1"]
    for chr_v, n in (("1", 30), ("10", 20), ("2", 20), ("NA", 12)):
        for i in range(1, n + 1):
            self_cell = "B1" if i <= 3 else ""
            g1 = "10:+:B1" if i % 2 else ""
            lines.append(f"{chr_v}\t{i}\t{chr_v}_{i:02d}\t{self_cell}\t{g1}")
    paint = tmp_path / "k.paint.tsv"
    paint.write_text("\n".join(lines) + "\n")
    consensus = tmp_path / "k.consensus.tsv"
    consensus.write_text(
        "segment\tcenter_chr\tstart_order\tend_order\tn_genes\torientation"
        "\tn_support\tgenomes\n"
        "C1\t10\t2\t20\t10\t+\t1\tg1\n"
        "C2\t1\t4\t30\t14\t-\t1\tg1\n"
    )
    out = plot_karyotype(paint, consensus, tmp_path / "k.png")
    assert out.is_file()

    from pancake.coll.karyoplot import _read_paint

    frame, labels, has_self = _read_paint(paint)
    assert frame["chr"].drop_duplicates().tolist() == ["1", "10", "2", "NA"]
    assert frame["order"].tolist()[:4] == [1, 2, 3, 4]
    assert labels == ["g1"] and has_self
