#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Regression tests for signed gene-order arithmetic in tandem_gene_set."""

from __future__ import annotations

import polars as pl

from pancake.coll.blockinfo import tandem_gene_set


def test_tandem_gene_set_handles_asymmetric_uint32_orders_without_underflow():
    """Asymmetric same-chromosome hits with order1 < order2 must not wrap in UInt32."""
    bed1 = pl.DataFrame(
        {
            "gene1": ["g1", "g2", "g3", "g4"],
            "chr1": ["chr1", "chr1", "chr1", "chr1"],
            "order": pl.Series([1, 5, 10, 500], dtype=pl.UInt32),
        }
    )
    bed2 = bed1.rename({"gene1": "gene2", "chr1": "chr2"})
    # Strictly one-directional hits where order1 < order2:
    # (g1, g2) distance = 4 <= 200 -> tandem
    # (g2, g3) distance = 5 <= 200 -> tandem
    # (g3, g4) distance = 490 > 200 -> not tandem
    blast = pl.DataFrame(
        {
            "gene1": ["g1", "g2", "g3"],
            "gene2": ["g2", "g3", "g4"],
            "chr1": ["chr1", "chr1", "chr1"],
            "chr2": ["chr1", "chr1", "chr1"],
        }
    )

    tandem = tandem_gene_set(blast, bed1, bed2, tandem_length=200)
    assert tandem == {"g1", "g2", "g3"}
