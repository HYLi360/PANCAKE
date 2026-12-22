#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

from dataclasses import replace

import pandas as pd

from pancake.adjacency import (
    JunctionRecord,
    SequenceEvidenceRecord,
    audit_its_near_misses,
    associate_junction_evidence,
    load_chromosome_map,
    load_sequence_evidence,
    write_junction_evidence,
)
from pancake.contracts import STATUS_ABSENT, STATUS_PRESENT, STATUS_UNKNOWN


def _junction():
    return JunctionRecord(
        junction_id="J1",
        genome="G",
        chromosome="chr1",
        left_key="A",
        right_key="B",
        left_end=None,
        right_end=None,
        breakpoint_order=2,
        breakpoint_start=200,
        breakpoint_end=250,
        status=STATUS_PRESENT,
        order_status=STATUS_PRESENT,
        physical_status=STATUS_PRESENT,
    )


def _evidence(evidence_id, status=STATUS_PRESENT, strand="+", purity=0.8, start=220):
    return SequenceEvidenceRecord(
        evidence_id=evidence_id,
        genome="G",
        chromosome="chr1",
        start=start,
        end=start + 20,
        kind="its_candidate",
        status=status,
        source="test_scan",
        motif="TTTAGGG",
        strand=strand,
        purity=purity,
        n_units=4,
    )


def test_positive_local_its_evidence_has_traceable_support():
    result = associate_junction_evidence(
        _junction(),
        [_evidence("its+"), _evidence("its-", strand="-", purity=0.6, start=250)],
        max_distance_bp=1000,
    )
    assert result.status == STATUS_PRESENT
    assert result.scar_score == 0.8
    assert result.opposite_strand
    assert [item.record.evidence_id for item in result.its] == ["its+", "its-"]
    assert all(item.distance_bp == 0 for item in result.its)
    assert result.its[0].ref.source == "its_candidate:test_scan"


def test_absent_unknown_distant_and_unmapped_evidence_never_refute():
    for record in (
        _evidence("absent", status=STATUS_ABSENT),
        _evidence("unknown", status=STATUS_UNKNOWN),
        _evidence("distant", start=5000),
    ):
        result = associate_junction_evidence(_junction(), [record], max_distance_bp=1000)
        assert result.status == STATUS_UNKNOWN
        assert result.scar_score is None
        assert not result.its
    unmapped = replace(
        _junction(),
        physical_status=STATUS_UNKNOWN,
        breakpoint_start=None,
        breakpoint_end=None,
    )
    result = associate_junction_evidence(unmapped, [_evidence("present")])
    assert result.status == STATUS_UNKNOWN and not result.its


def test_evidence_loaders_and_writer(tmp_path):
    its_path = tmp_path / "G.its_candidates.tsv"
    its_path.write_text(
        "evidence_id\tgenome\tchr\tstart\tend\tcoordinate_system\tmotif\tstrand\t"
        "length\tn_units\tn_exact_units\tpurity\tread_support\tstatus\tsource\n"
        "its1\toriginal\tchr1\t220\t240\tbp\tTTTAGGG\t+\t20\t4\t4\t0.8\tunknown\tpresent\tfasta_scan\n"
    )
    telomere_path = tmp_path / "G.telomeres.bed"
    telomere_path.write_text(
        "chr1\t0\t35\ttelomere_1\tTTTAGGG\t+\t5\t1.000\tpresent\tfasta_scan\n"
    )
    its = load_sequence_evidence(its_path, "G", "its_candidate")
    telomeres = load_sequence_evidence(telomere_path, "G", "telomere_terminal")
    assert its[0].genome == "G" and its[0].purity == 0.8
    assert telomeres[0].n_units == 5
    result = associate_junction_evidence(
        _junction(), its + telomeres, max_distance_bp=100
    )
    assert len(result.its) == 1 and len(result.telomeres) == 0
    output = tmp_path / "junction_evidence.tsv"
    write_junction_evidence([result], output)
    frame = pd.read_csv(output, sep="\t")
    assert frame.iloc[0]["junction_id"] == "J1"
    assert frame.iloc[0]["its_count"] == 1
    assert frame.iloc[0]["status"] == STATUS_PRESENT


def test_assembly_crosswalk_maps_accession_to_coll_chromosome(tmp_path):
    path = tmp_path / "crosswalk.tsv"
    path.write_text(
        "genome_code\treference_chromosome\tncbi_accession\tstatus\n"
        "chi2s\t1\tOY743214.1\tmatch\n"
        "aly1s\t1\tNW_003302555.1\tmatch\n"
    )
    assert load_chromosome_map(path, "chi2s") == {"OY743214.1": "chi2s_1"}
    assert load_chromosome_map(path, "aly1s") == {"NW_003302555.1": "aly1s_1"}


def test_its_near_miss_audit_keeps_threshold_unchanged():
    near = audit_its_near_misses(
        [_junction()], [_evidence("far", start=6000)], max_distance_bp=5000
    )[0]
    assert near.nearest_its_id == "far"
    assert near.distance_bp == 5750
    assert near.within_max_distance is False
    assert near.physical_status == STATUS_PRESENT


def test_its_near_miss_audit_handles_unknown_geometry():
    junction = replace(
        _junction(), physical_status=STATUS_UNKNOWN,
        breakpoint_start=None, breakpoint_end=None,
    )
    near = audit_its_near_misses(
        [junction], [_evidence("its")], max_distance_bp=5000
    )[0]
    assert near.nearest_its_id == ""
    assert near.distance_bp is None
    assert near.within_max_distance is False
