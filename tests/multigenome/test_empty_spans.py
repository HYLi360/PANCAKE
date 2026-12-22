#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

from __future__ import annotations

import itertools
import json

from pancake.multigenome.atoms import _adaptive_empty_limit
from pancake.multigenome.channels import dual_channels
from pancake.multigenome.model import Gene, Panel, make_block
from pancake.multigenome.pipeline import run_multigenome


GENOMES = ("A", "B", "C", "D")


def _panel() -> Panel:
    return Panel(
        Gene(genome, f"{genome}_{index}", "chr", index)
        for genome in GENOMES
        for index in range(1, 107)
    )


def _blocks(panel: Panel, *, joined: bool):
    blocks = []
    for first, second in itertools.combinations(GENOMES, 2):
        if joined:
            indices = (1, 2, 3, 104, 105, 106)
            anchors = [
                (f"{first}_{index}", f"{second}_{index}") for index in indices
            ]
            blocks.append(make_block(panel, first, second, "chr", "chr", anchors))
            continue
        for indices in ((1, 2, 3), (104, 105, 106)):
            anchors = [
                (f"{first}_{index}", f"{second}_{index}") for index in indices
            ]
            blocks.append(make_block(panel, first, second, "chr", "chr", anchors))
    return blocks


def _run(*, joined: bool, atom_gap: int = 6):
    panel = _panel()
    return run_multigenome(
        panel,
        _blocks(panel, joined=joined),
        list(itertools.combinations(GENOMES, 2)),
        min_block_anchors=1,
        min_block_density=0.0,
        max_rounds=0,
        cut_rule="backbone",
        min_segment_columns=3,
        atom_gap=atom_gap,
    )


def test_unsupported_empty_span_is_unknown_not_plain_segment(tmp_path):
    result = _run(joined=False)
    instances = [
        instance
        for family in result.atoms.families
        for instance in family.instances
    ]

    assert len(result.atoms.empty_spans) == 4
    assert {row["empty_genes"] for row in result.atoms.empty_spans} == {100}
    assert {row["allowed_empty_genes"] for row in result.atoms.empty_spans} == {6}
    assert {row["max_no_anchor_gap"] for row in result.atoms.empty_spans} == {100}
    assert {row["nested_raw_anchors"] for row in result.atoms.empty_spans} == {0}
    assert {instance.unit_status for instance in instances} == {"unknown"}
    assert all(
        instance.partition_reasons == ("empty_span_exceeds_local_scale",)
        for instance in instances
    )
    assert result.atoms.cuts == {}
    channels = dual_channels(result, require_unique_partition=True)
    assert channels.partition_violations == {}
    assert channels.full.unit_count == 4
    # Both dense flanks (1..3 and 104..106) satisfy >= K=3 columns and stay in plain,
    # while the 100-gene desert (4..103) is notched out as an explicit unknown gap.
    assert channels.plain.unit_count == 8
    for genome in GENOMES:
        entries = channels.plain.sequences[genome]["chr"]
        assert [(e["kind"], e["start_order"], e["end_order"], e.get("reason")) for e in entries] == [
            ("atom", 1, 3, None),
            ("gap", 4, 103, "unsupported_internal_span"),
            ("atom", 104, 106, None),
        ]
        assert entries[0]["atom_id"] == entries[2]["atom_id"]
        assert entries[0]["subspan_of"] == entries[2]["subspan_of"]

    result.write(tmp_path)
    manifest = json.loads((tmp_path / "run_manifest.json").read_text())
    assert "empty_spans.tsv" in {row["path"] for row in manifest["outputs"]}
    rows = (tmp_path / "empty_spans.tsv").read_text().splitlines()
    assert len(rows) == 5
    assert "coordinate_system" in rows[0].split("\t")
    assert rows[1].split("\t")[6] == "gene_order"
    audit = json.loads((tmp_path / "backbone.json").read_text())
    assert audit["empty_spans"] == {
        "policy": "local_k_trimmed_mean_split_v3",
        "unknown_instances": 4,
        "unknown_gaps": 4,
        "plain_subspans": 8,
        "subscale_flanks": 0,
        "by_genome": {genome: 1 for genome in GENOMES},
    }


def test_raw_block_continuation_does_not_override_pure_no_anchor_desert():
    result = _run(joined=True)

    assert len(result.atoms.empty_spans) == 4
    assert all(row["continuation_blocks"] for row in result.atoms.empty_spans)
    assert {row["max_no_anchor_gap"] for row in result.atoms.empty_spans} == {100}
    instances = [
        instance
        for family in result.atoms.families
        for instance in family.instances
    ]
    assert {instance.unit_status for instance in instances} == {"unknown"}
    channels = dual_channels(result, require_unique_partition=True)
    assert channels.full.unit_count == 4
    assert channels.plain.unit_count == 8
    for genome in GENOMES:
        gaps = [
            entry
            for entry in channels.plain.sequences[genome]["chr"]
            if entry.get("reason") == "unsupported_internal_span"
        ]
        assert [(g["start_order"], g["end_order"]) for g in gaps] == [(4, 103)]


def test_subscale_flanks_around_desert_become_unknown_gaps_in_plain():
    panel = _panel()
    blocks = []
    for first, second in itertools.combinations(GENOMES, 2):
        anchors = [
            (f"{first}_{index}", f"{second}_{index}")
            for index in (1, 2, 105, 106)
        ]
        blocks.append(make_block(panel, first, second, "chr", "chr", anchors))
    result = run_multigenome(
        panel,
        blocks,
        list(itertools.combinations(GENOMES, 2)),
        min_block_anchors=1,
        min_block_density=0.0,
        max_rounds=0,
        cut_rule="backbone",
        min_segment_columns=3,
        atom_gap=6,
    )
    channels = dual_channels(result, require_unique_partition=True)
    assert channels.full.unit_count == 4
    assert channels.plain.unit_count == 0
    for genome in GENOMES:
        entries = channels.plain.sequences[genome]["chr"]
        assert [(e["kind"], e["start_order"], e["end_order"], e.get("reason")) for e in entries] == [
            ("gap", 1, 2, "subscale_plain_subspan"),
            ("gap", 3, 104, "unsupported_internal_span"),
            ("gap", 105, 106, "subscale_plain_subspan"),
        ]


def test_nested_filled_continuation_hole_stays_plain_while_desert_splits():
    # A 12-gene retained gap filled by raw-anchored nested overlays (max no-anchor gap <= 2)
    # with a spanning raw continuation block stays plain; without continuation it splits.
    from pancake.multigenome.atoms import AtomInstance, _empty_span_records

    instance = AtomInstance(
        instance_id="SI_test",
        atom_id="S_test",
        genome="A",
        chromosome="chr",
        start_order=1,
        end_order=20,
        columns=(1, 2, 3, 4, 5, 6),
        genes=tuple(("A", f"A_{i}") for i in (1, 2, 3, 16, 17, 18)),
        orientation="+",
        unit_status="segment",
    )
    anchors = [
        (1, 1, ("A", "A_1")),
        (2, 2, ("A", "A_2")),
        (3, 3, ("A", "A_3")),
        (16, 4, ("A", "A_16")),
        (17, 5, ("A", "A_17")),
        (18, 6, ("A", "A_18")),
    ]
    dense_nested_raw = [1, 2, 3, 6, 9, 12, 15, 16, 17, 18]
    cont = {frozenset((3, 4)): {"B_span"}}

    # Filled by nested anchors + continuation -> exempted
    rec_exempt, splits_exempt = _empty_span_records(
        instance, anchors, allowed=8, raw_orders=dense_nested_raw, continuations=cont
    )
    assert rec_exempt == []
    assert splits_exempt == []

    # Same nested anchors WITHOUT continuation -> NOT exempted
    rec_nocont, splits_nocont = _empty_span_records(
        instance, anchors, allowed=8, raw_orders=dense_nested_raw, continuations={}
    )
    assert len(rec_nocont) == 1
    assert rec_nocont[0]["nested_raw_anchors"] == 4
    assert rec_nocont[0]["max_no_anchor_gap"] == 2
    assert len(splits_nocont) == 1

    # Pure desert WITH continuation -> NOT exempted
    rec_desert, _ = _empty_span_records(
        instance, anchors, allowed=8, raw_orders=[1, 2, 3, 16, 17, 18], continuations=cont
    )
    assert len(rec_desert) == 1
    assert rec_desert[0]["max_no_anchor_gap"] == 12


def test_short_empty_span_with_continuation_stays_plain():
    result = _run(joined=True, atom_gap=101)

    assert result.atoms.empty_spans == []
    instances = [
        instance
        for family in result.atoms.families
        for instance in family.instances
    ]
    assert {instance.unit_status for instance in instances} == {"segment"}
    channels = dual_channels(result, require_unique_partition=True)
    assert channels.full.unit_count == channels.plain.unit_count == 4


def test_empty_span_inside_tandem_occurrence_is_split_in_plain():
    panel = _panel()
    blocks = []
    for first, second in itertools.permutations(GENOMES, 2):
        anchors = [
            (f"{first}_{index}", f"{second}_{index}")
            for index in (1, 2, 3, 21, 22, 23, 24, 25, 26)
        ]
        anchors.append((f"{first}_20", f"{second}_3"))
        blocks.append(make_block(panel, first, second, "chr", "chr", anchors))

    result = run_multigenome(
        panel,
        blocks,
        list(itertools.combinations(GENOMES, 2)),
        min_block_anchors=1,
        min_block_density=0.0,
        max_rounds=0,
        allow_copies=True,
        copy_genomes=panel.genomes,
        cut_rule="backbone",
        min_segment_columns=3,
    )

    assert {row["empty_genes"] for row in result.atoms.empty_spans} == {16}
    assert {row["allowed_empty_genes"] for row in result.atoms.empty_spans} == {6}
    instances = [
        instance
        for family in result.atoms.families
        for instance in family.instances
    ]
    assert {instance.unit_status for instance in instances} == {"unknown"}
    channels = dual_channels(result, require_unique_partition=True)
    assert channels.plain.unit_count == 8
    for genome in GENOMES:
        entries = channels.plain.sequences[genome]["chr"]
        assert [(e["kind"], e["start_order"], e["end_order"], e.get("reason")) for e in entries] == [
            ("atom", 1, 3, None),
            ("gap", 4, 19, "unsupported_internal_span"),
            ("atom", 20, 26, None),
            ("gap", 27, 106, None),
        ]


def test_empty_span_limit_uses_local_anchor_spacing():
    sequences = [
        (0, ("G", "g1"), 1),
        (0, ("G", "g2"), 2),
        (0, ("G", "g3"), 5),
        (0, ("G", "g4"), 9),
        (0, ("G", "g5"), 20),
    ]
    assert _adaptive_empty_limit(sequences, scale=3, atom_gap=6) == 8
    assert _adaptive_empty_limit(sequences[:2], scale=3, atom_gap=6) == 18
    # >50% adjacent anchors with sparse gaps still adapts above scale=8
    mixed = [(0, ("G", f"g{i}"), order) for i, order in enumerate(
        [1, 2, 3, 4, 5, 6, 10, 11, 15, 16, 20, 21, 25, 26, 30, 31], start=1
    )]
    assert _adaptive_empty_limit(mixed, scale=8, atom_gap=6) > 8
