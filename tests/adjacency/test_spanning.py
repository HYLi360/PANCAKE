#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Spanning-block test for shared fusion breakpoints."""

import pytest

from pancake.adjacency import spanning


def _write_library(tmp_path):
    """Two markers: seedA's M1 (2 left + 2 right), seedB's M2 (2 + 2)."""
    path = tmp_path / "fusion_breakpoints.gff"
    rows = []
    for order, gene in enumerate(
        ["seedA1g0001", "seedA1g0002", "seedA1g0003", "seedA1g0004"], start=1
    ):
        rows.append(f"M1\tM1s01g{order:03d}\t1\t2\t+\t{order}\t{gene}")
    for order, gene in enumerate(
        ["seedB1g0001", "seedB1g0002", "seedB1g0003", "seedB1g0004"], start=1
    ):
        rows.append(f"M2\tM2s01g{order:03d}\t1\t2\t+\t{order}\t{gene}")
    path.write_text("\n".join(rows) + "\n")
    return path


def _write_seed_files(tmp_path):
    (tmp_path / "seedA.txt").write_text("1\t100\tM1\n")
    (tmp_path / "seedB.txt").write_text("2\t200\tM2\n")


def _write_coll(tmp_path, name, blocks):
    lines = []
    for index, (chr1, chr2, anchors) in enumerate(blocks, start=1):
        lines.append(
            f"# Alignment {index}: score=1 pvalue=0.1 N={len(anchors)} "
            f"{chr1}&{chr2} plus"
        )
        for g1, l1, g2, l2 in anchors:
            lines.append(f"{g1}\t{l1}\t{g2}\t{l2}\t1")
    path = tmp_path / name
    path.write_text("\n".join(lines) + "\n")
    return path


def _markers(tmp_path):
    _write_seed_files(tmp_path)
    seed_genomes = spanning.read_marker_seed_genomes(tmp_path)
    return spanning.read_fusion_markers(
        _write_library(tmp_path), seed_genomes
    )


def test_marker_flanks_split_at_the_midpoint(tmp_path):
    markers = _markers(tmp_path)
    assert set(markers) == {"M1", "M2"}
    assert markers["M1"].seed_genome == "seedA"
    assert markers["M1"].left_genes == frozenset({"seedA1g0001", "seedA1g0002"})
    assert markers["M1"].right_genes == frozenset({"seedA1g0003", "seedA1g0004"})


def test_one_block_spanning_both_flanks_is_shared(tmp_path):
    markers = _markers(tmp_path)
    coll = _write_coll(
        tmp_path, "seedA_query.coll",
        [("query_1", "seedA_1", [
            ("query1g0001", 1, "seedA1g0001", 11),
            ("query1g0002", 2, "seedA1g0002", 12),
            ("query1g0003", 3, "seedA1g0003", 13),
            ("query1g0004", 4, "seedA1g0004", 14),
        ])],
    )
    result = spanning.test_fusion_library(
        markers, {("seedA", "query"): coll}, min_genes_per_side=2
    )
    assert [hit.marker for hit in result.hits] == ["M1"]
    hit = result.hits[0]
    assert (hit.left_anchors, hit.right_anchors) == (2, 2)
    assert hit.query_chromosomes == ("query_1",)


def test_flanks_in_separate_blocks_are_not_shared(tmp_path):
    markers = _markers(tmp_path)
    coll = _write_coll(
        tmp_path, "seedA_query.coll",
        [
            ("query_1", "seedA_1", [
                ("query1g0001", 1, "seedA1g0001", 11),
                ("query1g0002", 2, "seedA1g0002", 12),
            ]),
            ("query_1", "seedA_1", [
                ("query1g0003", 3, "seedA1g0003", 13),
                ("query1g0004", 4, "seedA1g0004", 14),
            ]),
        ],
    )
    result = spanning.test_fusion_library(
        markers, {("seedA", "query"): coll}, min_genes_per_side=2
    )
    assert result.hits == []
    assert result.observed_markers("query") == {"M1"}


def test_min_genes_per_side_is_enforced(tmp_path):
    markers = _markers(tmp_path)
    coll = _write_coll(
        tmp_path, "seedA_query.coll",
        [("query_1", "seedA_1", [
            ("query1g0001", 1, "seedA1g0001", 11),
            ("query1g0002", 2, "seedA1g0002", 12),
            ("query1g0003", 3, "seedA1g0003", 13),
        ])],
    )
    strict = spanning.test_fusion_library(
        markers, {("seedA", "query"): coll}, min_genes_per_side=2
    )
    assert strict.hits == []
    lenient = spanning.test_fusion_library(
        markers, {("seedA", "query"): coll}, min_genes_per_side=1
    )
    assert [hit.marker for hit in lenient.hits] == ["M1"]


def test_one_file_serves_both_orientations(tmp_path):
    """The same .coll must be usable as seed->query and as query->seed."""
    markers = _markers(tmp_path)
    _write_seed_files(tmp_path)
    (tmp_path / "query.txt").write_text("1\t50\tM3\n")
    library = tmp_path / "fusion_breakpoints.gff"
    rows = library.read_text().splitlines()
    for order, gene in enumerate(
        ["query1g0001", "query1g0002", "query1g0003", "query1g0004"], start=1
    ):
        rows.append(f"M3\tM3s01g{order:03d}\t1\t2\t+\t{order}\t{gene}")
    library.write_text("\n".join(rows) + "\n")
    markers = spanning.read_fusion_markers(
        library, spanning.read_marker_seed_genomes(tmp_path)
    )
    anchors = [
        ("seedA1g0001", 11, "query1g0001", 1),
        ("seedA1g0002", 12, "query1g0002", 2),
        ("seedA1g0003", 13, "query1g0003", 3),
        ("seedA1g0004", 14, "query1g0004", 4),
    ]
    coll = _write_coll(
        tmp_path, "query_seedA.coll", [("Q1_1", "seedA_1", anchors)]
    )
    forward = spanning.test_fusion_library(
        markers, {("seedA", "query"): coll}, min_genes_per_side=2
    )
    reverse = spanning.test_fusion_library(
        markers, {("query", "seedA"): coll}, min_genes_per_side=2
    )
    assert [hit.marker for hit in forward.hits] == ["M1"]
    assert [hit.marker for hit in reverse.hits] == ["M3"]
    assert forward.hits[0].query_genome == "query"
    assert reverse.hits[0].query_genome == "seedA"


def test_repeated_marker_keeps_the_strongest_block(tmp_path):
    markers = _markers(tmp_path)
    coll = _write_coll(
        tmp_path, "seedA_query.coll",
        [
            ("query_1", "seedA_1", [
                ("query1g0001", 1, "seedA1g0001", 11),
                ("query1g0003", 3, "seedA1g0003", 13),
            ]),
            ("query_2", "seedA_1", [
                ("query2g0001", 1, "seedA1g0001", 11),
                ("query2g0002", 2, "seedA1g0002", 12),
                ("query2g0003", 3, "seedA1g0003", 13),
                ("query2g0004", 4, "seedA1g0004", 14),
            ]),
        ],
    )
    result = spanning.test_fusion_library(
        markers, {("seedA", "query"): coll}, min_genes_per_side=1
    )
    assert len(result.hits) == 1
    assert result.hits[0].query_chromosomes == ("query_2",)
    assert (result.hits[0].left_anchors, result.hits[0].right_anchors) == (2, 2)


def test_anchor_for_another_genome_is_ignored(tmp_path):
    markers = _markers(tmp_path)
    coll = _write_coll(
        tmp_path, "seedA_other.coll",
        [("other_1", "seedA_1", [
            ("other1g0001", 1, "seedA1g0001", 11),
            ("other1g0002", 2, "seedA1g0002", 12),
            ("other1g0003", 3, "seedA1g0003", 13),
            ("other1g0004", 4, "seedA1g0004", 14),
        ])],
    )
    bed_query = tmp_path / "query.bed"
    bed_query.write_text(
        "chr\tgene_id\tstart\tend\tstrand\torder\n"
        "q1\tquery1g0001\t1\t10\t+\t1\n"
        "q1\tquery1g0002\t11\t20\t+\t2\n"
        "q1\tquery1g0003\t21\t30\t+\t3\n"
        "q1\tquery1g0004\t31\t40\t+\t4\n",
        encoding="utf-8",
    )
    genome_genes = spanning.load_bed_genes({"query": bed_query})
    result = spanning.test_fusion_library(
        markers,
        {("seedA", "query"): coll},
        min_genes_per_side=2,
        genome_genes=genome_genes,
    )
    assert result.hits == []


def test_standard_phytozome_and_expanded34_gene_ids_are_not_dropped(tmp_path):
    """scientific genome names with <prefix><chr>g<digits> gene IDs must never be dropped."""
    markers = _markers(tmp_path)
    cases = [
        ("Boechera_stricta", ["bst1s1g00001", "bst1s1g00002", "bst1s1g00003", "bst1s1g00004"]),
        ("Oryza_sativa", ["Os01g0100100", "Os01g0100200", "Os01g0100300", "Os01g0100400"]),
        ("Solanum_lycopersicum", ["Solyc01g005000", "Solyc01g005010", "Solyc01g005020", "Solyc01g005030"]),
        ("Vitis_vinifera", ["Vitvi01g00001", "Vitvi01g00002", "Vitvi01g00003", "Vitvi01g00004"]),
    ]
    for query_genome, qgenes in cases:
        coll = _write_coll(
            tmp_path,
            f"seedA__{query_genome}.coll",
            [("chr1", "seedA_1", [
                (qgenes[0], 1, "seedA1g0001", 11),
                (qgenes[1], 2, "seedA1g0002", 12),
                (qgenes[2], 3, "seedA1g0003", 13),
                (qgenes[3], 4, "seedA1g0004", 14),
            ])],
        )
        # Without genome_genes: pairwise .coll must NOT drop anchors by regex prefix
        res_plain = spanning.test_fusion_library(
            markers, {("seedA", query_genome): coll}, min_genes_per_side=2
        )
        assert [h.marker for h in res_plain.hits] == ["M1"], query_genome

        # With BED-backed genome_genes: exact match accepts query genome and rejects third genome
        bed = tmp_path / f"{query_genome}.bed"
        bed.write_text(
            "chr\tgene_id\tstart\tend\tstrand\torder\n"
            + "".join(
                f"chr1\t{gid}\t{i * 100}\t{i * 100 + 50}\t+\t{i}\n"
                for i, gid in enumerate(qgenes, start=1)
            ),
            encoding="utf-8",
        )
        gmap = spanning.load_bed_genes({query_genome: bed})
        res_bed = spanning.test_fusion_library(
            markers,
            {("seedA", query_genome): coll},
            min_genes_per_side=2,
            genome_genes=gmap,
        )
        assert [h.marker for h in res_bed.hits] == ["M1"], query_genome


def test_gene_genome_parses_panel_ids():
    assert spanning._gene_genome("chi2s3g02208") == "chi2s"
    assert spanning._gene_genome("Nicotiana_tabacum_1") == ""
    assert spanning._gene_genome("Ath1s1g00001") == "Ath1s"
    assert spanning._gene_genome("query1g0001") == "query"


def test_invalid_minimum_raises(tmp_path):
    markers = _markers(tmp_path)
    with pytest.raises(ValueError):
        spanning.test_fusion_library(
            markers, {}, min_genes_per_side=0
        )


def test_paralogous_spanning_block_is_rejected_when_flanks_disagree(tmp_path):
    """A block may span while each flank's orthologues sit elsewhere."""
    markers = _markers(tmp_path)
    coll = _write_coll(
        tmp_path, "seedA_query.coll",
        [
            # each flank's dominant copy is on a different chromosome
            ("query_1", "seedA_1", [
                ("query1g0001", 1, "seedA1g0001", 11),
                ("query1g0002", 2, "seedA1g0002", 12),
            ]),
            ("query_2", "seedA_1", [
                ("query2g0003", 3, "seedA1g0003", 13),
                ("query2g0004", 4, "seedA1g0004", 14),
            ]),
            # a paralogous block on a third chromosome spans both windows
            ("query_3", "seedA_1", [
                ("query3g0001", 1, "seedA1g0001", 11),
                ("query3g0002", 2, "seedA1g0002", 12),
                ("query3g0003", 3, "seedA1g0003", 13),
                ("query3g0004", 4, "seedA1g0004", 14),
            ]),
        ],
    )
    strict = spanning.test_fusion_library(
        markers, {("seedA", "query"): coll}, min_genes_per_side=2
    )
    assert strict.hits == []
    lenient = spanning.test_fusion_library(
        markers, {("seedA", "query"): coll}, min_genes_per_side=2,
        require_consistent_flanks=False,
    )
    assert [hit.marker for hit in lenient.hits] == ["M1"]
    assert lenient.hits[0].query_chromosomes == ("query_3",)


def test_consistent_flanks_are_reported(tmp_path):
    markers = _markers(tmp_path)
    coll = _write_coll(
        tmp_path, "seedA_query.coll",
        [("query_1", "seedA_1", [
            ("query1g0001", 1, "seedA1g0001", 11),
            ("query1g0002", 2, "seedA1g0002", 12),
            ("query1g0003", 3, "seedA1g0003", 13),
            ("query1g0004", 4, "seedA1g0004", 14),
        ])],
    )
    result = spanning.test_fusion_library(
        markers, {("seedA", "query"): coll}, min_genes_per_side=2
    )
    hit = result.hits[0]
    assert hit.flanks_consistent is True
    assert hit.left_chromosome == hit.right_chromosome == "query_1"


def test_split_blocks_are_accepted_only_within_the_gap(tmp_path):
    """AK2_1_1-style split: two blocks, same chromosome, small gap."""
    markers = _markers(tmp_path)
    near = _write_coll(
        tmp_path, "seedA_near.coll",
        [
            ("query_1", "seedA_1", [
                ("query1g0001", 1, "seedA1g0001", 11),
                ("query1g0002", 2, "seedA1g0002", 12),
            ]),
            ("query_1", "seedA_1", [
                ("query1g0203", 203, "seedA1g0003", 13),
                ("query1g0204", 204, "seedA1g0004", 14),
            ]),
        ],
    )
    default = spanning.test_fusion_library(
        markers, {("seedA", "query"): near}, min_genes_per_side=2
    )
    assert default.hits == []

    relaxed = spanning.test_fusion_library(
        markers, {("seedA", "query"): near}, min_genes_per_side=2,
        max_split_gap=250,
    )
    assert [hit.marker for hit in relaxed.hits] == ["M1"]
    hit = relaxed.hits[0]
    assert hit.status == "split_block"
    assert hit.left_chromosome == hit.right_chromosome == "query_1"
    assert 195 <= (hit.split_gap or 0) <= 205

    distant = _write_coll(
        tmp_path, "seedA_distant.coll",
        [
            ("query_1", "seedA_1", [
                ("query1g0001", 1, "seedA1g0001", 11),
                ("query1g0002", 2, "seedA1g0002", 12),
            ]),
            ("query_1", "seedA_1", [
                ("query1g2003", 2003, "seedA1g0003", 13),
                ("query1g2004", 2004, "seedA1g0004", 14),
            ]),
        ],
    )
    refused = spanning.test_fusion_library(
        markers, {("seedA", "query"): distant}, min_genes_per_side=2,
        max_split_gap=250,
    )
    assert refused.hits == []


def test_negative_split_gap_raises(tmp_path):
    markers = _markers(tmp_path)
    with pytest.raises(ValueError):
        spanning.test_fusion_library(
            markers, {}, min_genes_per_side=1, max_split_gap=-1
        )


def test_phase_adjacency_requires_agreeing_direction(tmp_path):
    """Consecutive phases pass; a direction disagreement does not."""
    markers = _markers(tmp_path)
    forward = _write_coll(
        tmp_path, "seedA_forward.coll",
        [
            ("query_1", "seedA_1", [
                ("query1g0001", 1, "seedA1g0001", 11),
                ("query1g0002", 2, "seedA1g0002", 12),
            ]),
            ("query_1", "seedA_1", [
                ("query1g0003", 3, "seedA1g0003", 13),
                ("query1g0004", 4, "seedA1g0004", 14),
            ]),
        ],
    )
    kept = spanning.test_fusion_library(
        markers, {("seedA", "query"): forward}, min_genes_per_side=2,
        require_phase_adjacency=True, max_phase_jump=10,
    )
    assert [hit.marker for hit in kept.hits] == ["M1"]
    assert kept.hits[0].status == "phase_block"
    # blocks touch in both orders, so the jump is zero
    assert kept.hits[0].split_gap == 0

    # Query order runs forward while seed order runs backward: two different
    # collinear runs, not one phase block split.
    crossing = _write_coll(
        tmp_path, "seedA_crossing.coll",
        [
            ("query_1", "seedA_1", [
                ("query1g0001", 1, "seedA1g0004", 14),
                ("query1g0002", 2, "seedA1g0003", 13),
            ]),
            ("query_1", "seedA_1", [
                ("query1g0003", 3, "seedA1g0002", 12),
                ("query1g0004", 4, "seedA1g0001", 11),
            ]),
        ],
    )
    dropped = spanning.test_fusion_library(
        markers, {("seedA", "query"): crossing}, min_genes_per_side=2,
        require_phase_adjacency=True, max_phase_jump=10,
    )
    assert dropped.hits == []


def test_phase_jump_threshold_is_enforced(tmp_path):
    markers = _markers(tmp_path)
    coll = _write_coll(
        tmp_path, "seedA_gap.coll",
        [
            ("query_1", "seedA_1", [
                ("query1g0001", 1, "seedA1g0001", 11),
                ("query1g0002", 2, "seedA1g0002", 12),
            ]),
            ("query_1", "seedA_1", [
                ("query1g0403", 403, "seedA1g0003", 13),
                ("query1g0404", 404, "seedA1g0004", 14),
            ]),
        ],
    )
    strict = spanning.test_fusion_library(
        markers, {("seedA", "query"): coll}, min_genes_per_side=2,
        require_phase_adjacency=True, max_phase_jump=10,
    )
    assert strict.hits == []
    loose = spanning.test_fusion_library(
        markers, {("seedA", "query"): coll}, min_genes_per_side=2,
        require_phase_adjacency=True, max_phase_jump=500,
    )
    assert [hit.marker for hit in loose.hits] == ["M1"]


def test_negative_phase_jump_raises(tmp_path):
    markers = _markers(tmp_path)
    with pytest.raises(ValueError):
        spanning.test_fusion_library(
            markers, {}, min_genes_per_side=1, max_phase_jump=-1
        )


def test_write_spanning_hits(tmp_path):
    markers = _markers(tmp_path)
    coll = _write_coll(
        tmp_path, "seedA_query.coll",
        [("query_1", "seedA_1", [
            ("query1g0001", 1, "seedA1g0001", 11),
            ("query1g0002", 2, "seedA1g0002", 12),
            ("query1g0003", 3, "seedA1g0003", 13),
            ("query1g0004", 4, "seedA1g0004", 14),
        ])],
    )
    result = spanning.test_fusion_library(
        markers, {("seedA", "query"): coll}, min_genes_per_side=2
    )
    out = tmp_path / "hits.tsv"
    spanning.write_spanning_hits(result, out)
    lines = out.read_text().splitlines()
    assert lines[0].split("\t") == spanning.SPANNING_COLUMNS
    assert lines[1].split("\t")[:3] == ["M1", "seedA", "query"]
