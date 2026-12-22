#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

from __future__ import annotations

import itertools


from pancake.multigenome.atoms import AtomFamily, AtomInstance, diff_atoms
from pancake.multigenome.model import Gene, Panel, make_block
from pancake.multigenome.pipeline import run_multigenome

GENOMES = ("A", "B", "C")


def _panel(orders):
    return Panel(
        Gene(genome, gene_id, chromosome, order)
        for genome, chromosomes in orders.items()
        for chromosome, genes in chromosomes.items()
        for order, gene_id in enumerate(genes, start=1)
    )


def _linear_orders():
    return {
        genome: {"chr": [f"{genome}_{index:03d}" for index in range(1, 101)]}
        for genome in GENOMES
    }


def _block(panel, first, second, first_chromosome, second_chromosome, indices):
    return make_block(
        panel,
        first,
        second,
        first_chromosome,
        second_chromosome,
        [
            (f"{first}_{index:03d}", f"{second}_{index:03d}")
            for index in indices
        ],
    )


def _pairs():
    return list(itertools.combinations(GENOMES, 2))


def _family_with_gene(result, gene):
    return next(
        family
        for family in result.atoms.families
        if any(gene in instance.genes for instance in family.instances)
    )


def _atom_signature(result):
    return [
        (
            family.atom_id,
            family.canonical_column_ids,
            tuple(
                sorted(
                    (
                        instance.genome,
                        instance.chromosome,
                        instance.start_order,
                        instance.end_order,
                        instance.orientation,
                        instance.copy_status,
                        instance.status,
                        instance.boundary_evidence,
                        instance.conflict_status,
                        instance.unit_status,
                        instance.repeat_profile_id,
                        instance.column_multiplicity,
                    )
                    for instance in family.instances
                )
            ),
        )
        for family in result.atoms.families
    ]


def test_acceptance_fragmented_linear_without_rearrangement():
    panel = _panel(_linear_orders())
    blocks = [
        _block(panel, first, second, "chr", "chr", range(1, 101))
        for first, second in _pairs()
    ]
    blocks.extend(
        (
            _block(panel, "B", "C", "chr", "chr", range(1, 51)),
            _block(panel, "B", "C", "chr", "chr", range(51, 101)),
        )
    )

    result = run_multigenome(panel, blocks, _pairs(), max_rounds=0)

    assert len(result.atoms.families) == 1
    assert len(result.atoms.families[0].column_ids) == 100
    assert result.atoms.cuts == {}


def test_sparse_uniform_linear_observation_with_density_disabled_is_deterministic():
    panel = _panel(
        {
            genome: {"chr": [f"{genome}_{index:03d}" for index in range(1, 91)]}
            for genome in GENOMES
        }
    )
    observed = range(1, 91, 3)
    blocks = [
        _block(panel, first, second, "chr", "chr", observed)
        for first, second in _pairs()
    ]

    first = run_multigenome(
        panel, blocks, _pairs(), max_rounds=0, min_block_density=0.0
    )
    second = run_multigenome(
        panel, blocks, _pairs(), max_rounds=0, min_block_density=0.0
    )

    assert len(first.atoms.families) == 1
    assert len(first.atoms.families[0].column_ids) == 30
    assert first.atoms.cuts == {}
    assert _atom_signature(first) == _atom_signature(second)


def _refinement_inputs(after=False):
    orders = {}
    for genome in GENOMES:
        second = list(range(31, 61))
        if after and genome == "C":
            second = (
                list(range(31, 41))
                + list(range(50, 40, -1))
                + list(range(51, 61))
            )
        orders[genome] = {
            "chr1": [f"{genome}_{index:03d}" for index in range(1, 31)],
            "chr2": [f"{genome}_{index:03d}" for index in second],
        }
    panel = _panel(orders)
    blocks = []
    for first, second in _pairs():
        blocks.append(_block(panel, first, second, "chr1", "chr1", range(1, 31)))
        if after and "C" in (first, second) and {first, second} != {"A", "B"}:
            for indices in (range(31, 41), range(41, 51), range(51, 61)):
                blocks.append(_block(panel, first, second, "chr2", "chr2", indices))
        else:
            blocks.append(_block(panel, first, second, "chr2", "chr2", range(31, 61)))
    return panel, blocks


def _refinement_results(cut_rule="order"):
    before_panel, before_blocks = _refinement_inputs()
    after_panel, after_blocks = _refinement_inputs(after=True)
    before = run_multigenome(
        before_panel, before_blocks, _pairs(), max_rounds=0, cut_rule=cut_rule
    )
    after = run_multigenome(
        after_panel, after_blocks, _pairs(), max_rounds=0, cut_rule=cut_rule
    )
    return before, after


def test_acceptance_new_evidence_only_splits_affected_chromosome():
    before, after = _refinement_results()
    repeated_before, repeated_after = _refinement_results()
    old_chr1 = _family_with_gene(before, ("A", "A_001"))
    old_chr2 = _family_with_gene(before, ("A", "A_031"))
    new_chr1 = _family_with_gene(after, ("A", "A_001"))

    assert old_chr1.atom_id == new_chr1.atom_id
    assert len(after.atoms.families) == 4
    assert _atom_signature(before) == _atom_signature(repeated_before)
    assert _atom_signature(after) == _atom_signature(repeated_after)
    events = diff_atoms(before.atoms.families, after.atoms.families)
    split = next(event for event in events if event["event"] == "split")
    assert split["old"] == [old_chr2.atom_id]
    assert len(split["new"]) == 3
    assert any(
        event["event"] == "unchanged"
        and event["old"] == [old_chr1.atom_id]
        and event["new"] == [old_chr1.atom_id]
        for event in events
    )


def test_acceptance_lineage_records_include_evidence_and_status():
    before, after = _refinement_results("order")
    events = diff_atoms(before.atoms.families, after.atoms.families)
    split = next(event for event in events if event["event"] == "split")

    assert split["evidence"]
    assert split["status"] == "observed"
    # C's order decides under the order rule.
    assert split["conflict_status"] == "uncontested"
    assert all(row["sources"] for row in split["evidence"])
    assert all(
        source.startswith("order_refuted:") for row in split["evidence"] for source in row["sources"]
    )


def test_repeated_columns_preclude_plain_segment_status():
    panel = _panel(
        {
            "A": {"chr": [f"A_{index:03d}" for index in range(1, 10)]},
            "B": {"chr": [f"B_{index:03d}" for index in range(1, 9)]},
        }
    )
    block = make_block(
        panel,
        "A",
        "B",
        "chr",
        "chr",
        [("A_001", "B_001"), ("A_002", "B_001")]
        + [
            (f"A_{index:03d}", f"B_{index - 1:03d}")
            for index in range(3, 10)
        ],
    )

    result = run_multigenome(
        panel,
        [block],
        [("A", "B")],
        max_rounds=0,
        cut_rule="order",
        allow_copies=True,
        copy_genomes={"A", "B"},
    )
    repeated = next(
        instance
        for family in result.atoms.families
        for instance in family.instances
        if instance.genome == "A"
    )

    assert len(repeated.columns) == 9
    assert len(set(repeated.columns)) == 8
    assert repeated.orientation in {"+", "-"}
    assert repeated.unit_status == "ambiguous"
    assert repeated.ambiguity_reasons == ("duplicate_columns",)
    assert repeated.repeat_profile_id != "unknown"
    assert max(dict(repeated.column_multiplicity).values()) == 2
    family = next(
        family
        for family in result.atoms.families
        if repeated in family.instances
    )
    assert repeated.repeat_profile_id in family.repeat_profile_ids

    repeated_result = run_multigenome(
        panel,
        [block],
        [("A", "B")],
        max_rounds=0,
        cut_rule="order",
        allow_copies=True,
        copy_genomes={"A", "B"},
    )
    repeated_again = next(
        instance
        for family in repeated_result.atoms.families
        for instance in family.instances
        if instance.genome == "A"
    )
    assert repeated_again.repeat_profile_id == repeated.repeat_profile_id
    assert repeated_again.column_multiplicity == repeated.column_multiplicity
    sequence_entry = next(
        entry
        for entry in result.atoms.sequences["A"]["chr"]
        if entry["kind"] == "atom"
    )
    assert sequence_entry["unit_status"] == "ambiguous"
    assert tuple(sequence_entry["ambiguity_reasons"]) == ("duplicate_columns",)
    assert sequence_entry["repeat_profile_id"] == repeated.repeat_profile_id
    assert max(dict(sequence_entry["column_multiplicity"]).values()) == 2


def test_multiplicity_change_is_not_reported_as_unchanged():
    def family(profile_id, count):
        instance = AtomInstance(
            instance_id=f"SI_{profile_id}",
            atom_id="S_shared",
            genome="A",
            chromosome="chr",
            start_order=1,
            end_order=count,
            columns=tuple(0 for _ in range(count)),
            genes=(),
            repeat_profile_id=profile_id,
            column_multiplicity=(("C_1", count),),
        )
        return AtomFamily(
            "S_shared", frozenset({"C_1"}), ("C_1",), [instance]
        )

    old = family("SR_old", 1)
    new = family("SR_new", 2)
    events = diff_atoms([old], [new])

    assert len(events) == 1
    event = events[0]
    assert event["event"] == "multiplicity_changed"
    assert event["old"] == event["new"] == ["S_shared"]
    assert event["status"] == "observed"
    assert event["conflict_status"] == "unknown"
    assert event["evidence"][0] == {
        "rule": "repeat_profile_content",
        "atom_id": "S_shared",
        "old": ["SR_old"],
        "new": ["SR_new"],
    }
    assert diff_atoms([old], [new]) == events
