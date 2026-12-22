#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

import json

import pandas as pd

from pancake.adjacency import JunctionRecord, stable_junction_id, write_junctions
from pancake.contracts import STATUS_PRESENT, EvidenceRef, MarkerEnd


def _sample_junction() -> JunctionRecord:
    left_end = MarkerEnd("g1", "t")
    right_end = MarkerEnd("g2", "t")
    jid = stable_junction_id("G", "chr1", "Ref:R1", "Ref:R2", left_end, right_end, 200, 250)
    return JunctionRecord(
        junction_id=jid,
        genome="G",
        chromosome="chr1",
        left_key="Ref:R1",
        right_key="Ref:R2",
        left_end=left_end,
        right_end=right_end,
        breakpoint_order=2,
        breakpoint_start=200,
        breakpoint_end=250,
        status=STATUS_PRESENT,
        order_status=STATUS_PRESENT,
        physical_status=STATUS_PRESENT,
        evidence=(EvidenceRef(source="test", block_id="b1", genome_a="G", direction="untyped"),),
    )


def test_stable_junction_id_is_symmetric_and_deterministic():
    j = _sample_junction()
    swapped = stable_junction_id(
        "G", "chr1", "Ref:R2", "Ref:R1", MarkerEnd("g2", "t"), MarkerEnd("g1", "t"), 200, 250
    )
    assert j.junction_id.startswith("J")
    assert j.junction_id == swapped


def test_junction_writer_determinism(tmp_path):
    output = tmp_path / "junction.junctions.tsv"
    junctions = [_sample_junction()]
    write_junctions(junctions, output)
    report = pd.read_csv(output, sep="\t")
    assert len(report) == 1
    row = report.iloc[0]
    assert row["left_key"] == "Ref:R1" and row["right_key"] == "Ref:R2"
    assert row["candidate_types"] == "unknown"
    assert row["breakpoint_start"] == 200 and row["breakpoint_end"] == 250
    evidence = json.loads(row["evidence_refs"])
    assert evidence[0]["direction"] == "untyped"
    first = output.read_bytes()
    write_junctions(junctions, output)
    assert output.read_bytes() == first
