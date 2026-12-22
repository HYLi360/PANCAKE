#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Prove the ported core scan is semantics-identical to WGDI upstream.

Runs the vendored ``wgdi/collinearity.py`` class and the ported
``_corecoll.DoCollinearity`` on identical points and compares the
blocks they produce (chain rows, score, p-value).
"""

from __future__ import annotations

import pandas as pd

import _wgdi_reference
from pancake.coll import _corecoll

# options as WGDI's config loader would hand them over (strings for the
# comma-separated ones)
WGDI_OPTIONS = [
    ("gap_penalty", -1),
    ("over_length", 0),
    ("pvalue", 1),
    ("over_gap", 5),
    ("coverage_ratio", 0.9),
    ("grading", "50,40,25"),
    ("mg", "40,40"),
]

CORE_OPTIONS = dict(
    gap_penalty=-1,
    over_length=0,
    pvalue_min=1,
    over_gap=5,
    coverage_ratio=0.9,
    grading=(50, 40, 25),
    mg=(40, 40),
)


def _direct_points() -> pd.DataFrame:
    """A hand-built points frame: one plus chain, one minus chain, noise."""
    points = []
    grading = 50
    # plus chain: loc1 asc, loc2 asc
    for i in range(1, 21):
        points.append((i, i, grading))
    # minus chain: loc1 asc, loc2 desc
    for i in range(21, 41):
        points.append((i, 61 - i, grading))
    # blue noise, scattered
    for i in range(1, 41, 2):
        points.append((i, (i * 7) % 60 + 1, 40))
    frame = pd.DataFrame(points, columns=["loc1", "loc2", "grading"])
    return frame.sort_values(["loc1", "loc2"], kind="mergesort").reset_index(drop=True)


def _blocks_from_reference(points: pd.DataFrame) -> list[tuple]:
    reference = _wgdi_reference.collinearity(WGDI_OPTIONS, points.copy())
    blocks = []
    for path, pvalue, score in reference.run():
        rows = sorted(zip(path["loc1"], path["loc2"]))
        blocks.append((rows, score, pvalue))
    return blocks


def _blocks_from_ported(points: pd.DataFrame) -> list[tuple]:
    engine = _corecoll.DoCollinearity(
        points=points.copy(), chr_tuple=("c1", "c2"), **CORE_OPTIONS
    )
    result = engine.run()
    blocks = []
    for i in range(result.len):
        block, pvalue, score = result.get_block(i)
        rows = sorted(zip(block["loc1"], block["loc2"]))
        blocks.append((rows, score, pvalue))
    return blocks


def test_corecoll_matches_wgdi_on_direct_points():
    points = _direct_points()
    assert _blocks_from_ported(points) == _blocks_from_reference(points)


def _points_from_fixture_pipeline(fixture) -> pd.DataFrame:
    """Rebuild the points frame the wrapper feeds the core, from fixture f1."""
    import conftest

    engine = conftest.build_sun(fixture, str(conftest.golden("__unused__")))
    bed1 = fixture["bed1"].copy()
    bed1["strand"] = bed1["strand"].map({"+": 1, "-": -1})
    cols1 = bed1[["gene_id", "order", "chr"]].rename(
        columns={"gene_id": "gene1", "order": "loc1", "chr": "chr1"}
    )
    bed2 = fixture["bed2"].copy()
    bed2["strand"] = bed2["strand"].map({"+": 1, "-": -1})
    cols2 = bed2[["gene_id", "order", "chr"]].rename(
        columns={"gene_id": "gene2", "order": "loc2", "chr": "chr2"}
    )
    blast = fixture["blast"].merge(cols1, on="gene1", how="left")
    blast = blast.merge(cols2, on="gene2", how="left")
    graded = engine._deal_blast_for_genomes(blast, 1, 10)
    return graded[graded["chr1"] == "chrA1"][["loc1", "loc2", "grading"]].sort_values(
        ["loc1", "loc2"], kind="mergesort"
    )


def test_corecoll_matches_wgdi_on_fixture_pipeline_points():
    import conftest

    fixture = conftest.all_fixtures()[0]  # f1
    points = _points_from_fixture_pipeline(fixture)
    assert not points.empty
    assert _blocks_from_ported(points) == _blocks_from_reference(points)
