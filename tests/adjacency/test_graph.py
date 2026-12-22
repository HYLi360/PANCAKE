#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

import pandas as pd

from pancake.adjacency import (
    build_gene_adjacencies,
    build_segment_adjacencies,
    canonical_adjacency_key,
    reverse_adjacency,
)
from pancake.contracts import (
    STATUS_PARTIAL,
    STATUS_PRESENT,
    STATUS_UNKNOWN,
    SegmentRecord,
)


def test_gene_adjacencies_use_strand_and_optional_telomere_caps():
    bed = pd.DataFrame(
        [
            {"chr": "chr1", "gene_id": "g1", "start": 100, "end": 200, "strand": "+", "order": 1},
            {"chr": "chr1", "gene_id": "g2", "start": 250, "end": 350, "strand": "-", "order": 2},
            {"chr": "chr1", "gene_id": "g3", "start": 360, "end": 460, "strand": "+", "order": 3},
        ]
    )
    records = build_gene_adjacencies(bed, "G")
    assert len(records) == 4
    assert records[0].left is None and str(records[0].right) == "g1:h"
    assert str(records[1].left) == "g1:t" and str(records[1].right) == "g2:t"
    assert str(records[2].left) == "g2:h" and str(records[2].right) == "g3:h"
    assert str(records[3].left) == "g3:t" and records[3].right is None
    assert canonical_adjacency_key(records[1]) == canonical_adjacency_key(
        reverse_adjacency(records[1])
    )
    assert len(build_gene_adjacencies(bed, "G", capped_ends=False)) == 2


def _segment(segment_id, start, end, orientation="+", status=STATUS_PRESENT):
    return SegmentRecord(
        segment_id=segment_id,
        family_id=segment_id.split(":")[0],
        copy_id="",
        genome="G",
        chromosome="chr1",
        start_order=start,
        end_order=end,
        n_genes=end - start + 1,
        orientation=orientation,
        status=status,
    )


def test_segment_adjacency_uses_relative_orientation():
    build = build_segment_adjacencies([_segment("F1:1", 1, 10), _segment("F2:1", 11, 20)])
    assert len(build.adjacencies) == 1 and not build.conflicts
    adjacency = build.adjacencies[0]
    assert str(adjacency.record.left) == "F1:1:t"
    assert str(adjacency.record.right) == "F2:1:h"
    assert adjacency.status == STATUS_PRESENT
    assert canonical_adjacency_key(adjacency.record) == canonical_adjacency_key(
        reverse_adjacency(adjacency.record)
    )


def test_segment_adjacency_gap_and_partial_status():
    gapped = build_segment_adjacencies([_segment("F1:1", 1, 10), _segment("F2:1", 12, 20)])
    assert gapped.adjacencies[0].status == STATUS_UNKNOWN
    partial = build_segment_adjacencies(
        [_segment("F1:1", 1, 10, status=STATUS_PARTIAL), _segment("F2:1", 11, 20)]
    )
    assert partial.adjacencies[0].status == STATUS_PARTIAL


def test_segment_overlap_is_a_conflict_not_a_forced_adjacency():
    build = build_segment_adjacencies([_segment("F1:1", 1, 10), _segment("F2:1", 10, 20)])
    assert not build.adjacencies
    assert len(build.conflicts) == 1
    assert build.conflicts[0]["reason"] == "overlapping_segments"
    assert build.conflicts[0]["status"] == STATUS_UNKNOWN
