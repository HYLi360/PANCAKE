#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Behavioral contracts for the independent signed-profile experiment."""

from __future__ import annotations

import itertools

import pytest

from pancake.multigenome.atoms import diff_atoms
from pancake.multigenome.model import Gene, Panel, make_block
from pancake.multigenome.pipeline import run_multigenome, validate_all_pairs
from pancake.multigenome.profile import ColumnModel


def _panel(orders: dict[str, dict[str, list[str]]]) -> Panel:
    return Panel(
        Gene(genome, gene_id, chromosome, order)
        for genome, chromosomes in orders.items()
        for chromosome, genes in chromosomes.items()
        for order, gene_id in enumerate(genes, start=1)
    )


def _linear_orders(genomes: tuple[str, ...], total: int = 60):
    return {
        genome: {"chr": [f"{genome}_{index:03d}" for index in range(1, total + 1)]}
        for genome in genomes
    }


def _pairs(genomes: tuple[str, ...]):
    return list(itertools.combinations(sorted(genomes), 2))


def _full_blocks(panel: Panel, first: str, second: str, total: int = 60):
    return make_block(
        panel,
        first,
        second,
        "chr",
        "chr",
        [
            (f"{first}_{index:03d}", f"{second}_{index:03d}")
            for index in range(1, total + 1)
        ],
    )


def test_signed_profile_recovers_degenerate_reverse_level_with_noise():
    total = 40
    surviving = set(range(1, total + 1, 3))
    panel = _panel(
        {
            "G1": {"chr": [f"G1_{i:03d}" for i in range(1, total + 1)]},
            "G2": {"chr": [f"G2_{i:03d}" for i in range(total, 0, -1)]},
            "G3": {"chr": [f"G3_{i:03d}" for i in range(total, 0, -1)]},
        }
    )
    block = make_block(
        panel,
        "G1",
        "G2",
        "chr",
        "chr",
        [(f"G1_{i:03d}", f"G2_{i:03d}") for i in range(1, total + 1)],
    )
    homology = []
    for first, second in itertools.combinations(("G1", "G2", "G3"), 2):
        for index in range(1, total + 1):
            if "G3" in (first, second) and index not in surviving:
                continue
            homology.append(
                ((first, f"{first}_{index:03d}"), (second, f"{second}_{index:03d}"))
            )
    for index in range(1, 61):
        false_index = (index * 7) % total + 1
        if false_index in surviving:
            continue
        homology.append(
            (("G1", f"G1_{index % total + 1:03d}"), ("G3", f"G3_{false_index:03d}"))
        )

    result = run_multigenome(
        panel,
        [block],
        _pairs(("G1", "G2", "G3")),
        homology,
        min_match=8,
        max_rounds=3,
    )
    profile = result.profile.profiles[0]
    levels = {(level.genome, level.source): level for level in profile.levels}
    direct_forward = levels[("G1", "block")]
    direct_reverse = levels[("G2", "block")]
    recovered = levels[("G3", "round1")]
    assert direct_forward.orientation != direct_reverse.orientation
    assert recovered.orientation == direct_reverse.orientation
    assert recovered.n_anchors == len(surviving)
    assert recovered.n_new == len(surviving)
    assert {int(gene[1].rsplit("_", 1)[1]) for _column, gene in recovered.hits} == surviving
    assert len(result.atoms.families) == 1
    instances = {
        instance.genome: instance
        for instance in result.atoms.families[0].instances
    }
    assert instances["G2"].orientation == instances["G3"].orientation
    assert instances["G1"].orientation != instances["G2"].orientation


def test_fused_chromosome_keeps_two_ancestral_atoms():
    orders = {
        "A": {
            "chr1": [f"A_{i:03d}" for i in range(1, 41)],
            "chr2": [f"A_{i:03d}" for i in range(41, 81)],
        },
        "B": {"chrF": [f"B_{i:03d}" for i in range(1, 81)]},
        "C": {"chrF": [f"C_{i:03d}" for i in range(1, 81)]},
        "D": {
            "chr1": [f"D_{i:03d}" for i in range(1, 41)],
            "chr2": [f"D_{i:03d}" for i in range(41, 81)],
        },
    }
    panel = _panel(orders)
    loci = {
        genome: (
            ["chr1", "chr2"] if genome in ("A", "D") else ["chrF", "chrF"]
        )
        for genome in orders
    }
    blocks = []
    for first, second in _pairs(tuple(orders)):
        if {first, second} == {"B", "C"}:
            blocks.append(
                make_block(
                    panel,
                    first,
                    second,
                    "chrF",
                    "chrF",
                    [(f"{first}_{i:03d}", f"{second}_{i:03d}") for i in range(1, 81)],
                )
            )
            continue
        for half, (start, end) in enumerate(((1, 40), (41, 80))):
            blocks.append(
                make_block(
                    panel,
                    first,
                    second,
                    loci[first][half],
                    loci[second][half],
                    [
                        (f"{first}_{i:03d}", f"{second}_{i:03d}")
                        for i in range(start, end + 1)
                    ],
                )
            )
    result = run_multigenome(
        panel, blocks, _pairs(tuple(orders)), max_rounds=0
    )
    assert len(result.atoms.families) == 2
    assert sorted(len(family.column_ids) for family in result.atoms.families) == [40, 40]
    fused = [
        entry
        for entry in result.atoms.sequences["B"]["chrF"]
        if entry["kind"] == "atom"
    ]
    assert len(fused) == 2
    assert [entry["n_columns"] for entry in fused] == [40, 40]
    atom_chromosomes = {
        instance.chromosome
        for family in result.atoms.families
        for instance in family.instances
        if instance.genome == "A"
    }
    assert atom_chromosomes == {"chr1", "chr2"}


def test_new_breakpoints_split_the_old_atom_and_flip_the_middle():
    genomes = ("G1", "G2", "G3")
    before_panel = _panel(_linear_orders(genomes))
    before_blocks = [
        _full_blocks(before_panel, first, second)
        for first, second in _pairs(genomes)
    ]
    before = run_multigenome(
        before_panel, before_blocks, _pairs(genomes), max_rounds=0
    )
    assert len(before.atoms.families) == 1
    old_atom = before.atoms.families[0]

    after_orders = _linear_orders(genomes)
    middle = [f"G3_{index:03d}" for index in range(21, 41)]
    after_orders["G3"]["chr"] = (
        [f"G3_{index:03d}" for index in range(1, 21)]
        + list(reversed(middle))
        + [f"G3_{index:03d}" for index in range(41, 61)]
    )
    after_panel = _panel(after_orders)
    after_blocks = [_full_blocks(after_panel, "G1", "G2")]
    for first in ("G1", "G2"):
        bridge_indices = list(range(1, 22)) + list(range(41, 61))
        for indices in (bridge_indices, list(range(21, 41))):
            after_blocks.append(
                make_block(
                    after_panel,
                    first,
                    "G3",
                    "chr",
                    "chr",
                    [
                        (f"{first}_{index:03d}", f"G3_{index:03d}")
                        for index in indices
                    ],
                )
            )
    after = run_multigenome(
        after_panel, after_blocks, _pairs(genomes), max_rounds=0
    )
    assert len(after.atoms.families) == 3
    assert sorted(len(family.column_ids) for family in after.atoms.families) == [20, 20, 20]
    events = diff_atoms(before.atoms.families, after.atoms.families)
    split = next(event for event in events if event["event"] == "split")
    assert split["old"] == [old_atom.atom_id]
    assert len(split["new"]) == 3

    middle_family = next(
        family
        for family in after.atoms.families
        if any(
            gene == ("G1", "G1_021")
            for instance in family.instances
            for gene in instance.genes
        )
    )
    orientations = {
        instance.genome: instance.orientation for instance in middle_family.instances
    }
    assert orientations["G3"] != orientations["G1"]
    assert orientations["G3"] != orientations["G2"]
    assert "ambiguous" not in orientations.values()


def test_all_pairs_is_mandatory_even_for_empty_comparisons():
    with pytest.raises(ValueError, match="all-pairs is mandatory"):
        validate_all_pairs(("A", "B", "C"), [("A", "B"), ("A", "C")])
    assert validate_all_pairs(
        ("A", "B", "C"), [("B", "C"), ("A", "C"), ("B", "A")]
    ) == (("A", "B"), ("A", "C"), ("B", "C"))


def test_max_gap_gate_accepts_sparse_uniform_blocks_and_rejects_islands():
    """The gap criterion separates "gene-sparse but continuous" from "islands".

    A block anchoring every third gene is one continuous homologous segment:
    its internal gap is 2, so it survives a gap gate even though its density
    (1/3) is far below the retired 0.5 density threshold.  A block that glues
    two distant islands has a large internal gap and is rejected.  The gate is
    opt-in (``max_block_gap=0`` disables it) because on the ACK panel blocks of
    every gap size have identical direction and collinearity quality.  These
    scenarios explicitly disable the independent density gate.
    """
    total = 40
    panel = _panel(
        {
            "G1": {"chr": [f"G1_{i:03d}" for i in range(1, total + 1)]},
            "G2": {"chr": [f"G2_{i:03d}" for i in range(total, 0, -1)]},
        }
    )
    uniform = make_block(
        panel,
        "G1",
        "G2",
        "chr",
        "chr",
        [
            (f"G1_{index:03d}", f"G2_{index:03d}")
            for index in range(1, total + 1, 3)
        ],
    )
    accepted = run_multigenome(
        panel,
        [uniform],
        [("G1", "G2")],
        max_rounds=0,
        max_block_gap=10,
        min_block_density=0.0,
    )
    assert accepted.active_blocks == [uniform]
    assert accepted.rejected_blocks == []
    assert accepted.profile.profiles != []

    island = make_block(
        panel,
        "G1",
        "G2",
        "chr",
        "chr",
        [(f"G1_{i:03d}", f"G2_{i:03d}") for i in range(1, 9)]
        + [(f"G1_{i:03d}", f"G2_{i:03d}") for i in range(33, 41)],
    )
    rejected = run_multigenome(
        panel,
        [island],
        [("G1", "G2")],
        max_rounds=0,
        max_block_gap=10,
        min_block_density=0.0,
    )
    assert rejected.active_blocks == []
    assert rejected.rejected_blocks[0]["reasons"] == ["internal_gap"]
    assert rejected.rejected_blocks[0]["gap1"] == 24
    assert rejected.profile.profiles == []
    assert rejected.atoms.families == []

    off = run_multigenome(
        panel, [island], [("G1", "G2")], max_rounds=0, min_block_density=0.0
    )
    assert off.active_blocks == [island]


def test_default_density_gate_rejects_sparse_block():
    """The library default rejects sparse blocks without a test-only override."""
    total = 40
    panel = _panel(
        {
            "G1": {"chr": [f"G1_{i:03d}" for i in range(1, total + 1)]},
            "G2": {"chr": [f"G2_{i:03d}" for i in range(total, 0, -1)]},
        }
    )
    block = make_block(
        panel,
        "G1",
        "G2",
        "chr",
        "chr",
        [
            (f"G1_{index:03d}", f"G2_{index:03d}")
            for index in range(1, total + 1, 3)
        ],
    )
    result = run_multigenome(
        panel,
        [block],
        [("G1", "G2")],
        max_rounds=0,
    )
    assert result.active_blocks == []
    assert result.rejected_blocks[0]["reasons"] == ["low_density"]


def test_wgd_position_columns_recover_a_second_fractionated_copy():
    total = 40
    surviving = set(range(1, total + 1, 3))
    names = {
        "O": {"o": {i: f"O_o_{i:03d}" for i in range(1, total + 1)}},
        "D": {
            copy: {i: f"D_{copy}_{i:03d}" for i in range(1, total + 1)}
            for copy in ("a", "b")
        },
        "E": {
            copy: {i: f"E_{copy}_{i:03d}" for i in range(1, total + 1)}
            for copy in ("a", "b")
        },
    }
    chromosomes = {
        "O": {"O_chr": "o"},
        "D": {"D_chrA": "a", "D_chrB": "b"},
        "E": {"E_chrA": "a", "E_chrB": "b"},
    }
    panel = Panel(
        Gene(
            genome,
            names[genome][copy][index],
            chromosome,
            total - index + 1 if genome == "E" and copy == "b" else index,
        )
        for genome, loci in chromosomes.items()
        for chromosome, copy in loci.items()
        for index in range(1, total + 1)
    )
    blocks = []

    def add_block(first, first_copy, second, second_copy, indices=range(1, 41)):
        first_locus = next(
            chromosome
            for chromosome, copy in chromosomes[first].items()
            if copy == first_copy
        )
        second_locus = next(
            chromosome
            for chromosome, copy in chromosomes[second].items()
            if copy == second_copy
        )
        blocks.append(
            make_block(
                panel,
                first,
                second,
                first_locus,
                second_locus,
                [
                    (names[first][first_copy][i], names[second][second_copy][i])
                    for i in indices
                ],
            )
        )

    add_block("O", "o", "D", "a")
    add_block("O", "o", "D", "b")
    add_block("O", "o", "E", "a")
    add_block("D", "a", "E", "a")
    add_block("D", "b", "E", "a")
    add_block("D", "a", "D", "b")
    pairs = list(itertools.combinations_with_replacement(("D", "E", "O"), 2))
    homology = []
    for index in surviving:
        observed = [
            ("O", "o"),
            ("D", "a"),
            ("D", "b"),
            ("E", "a"),
            ("E", "b"),
        ]
        for left, right in itertools.combinations(observed, 2):
            homology.append(
                (
                    (left[0], names[left[0]][left[1]][index]),
                    (right[0], names[right[0]][right[1]][index]),
                )
            )
    result = run_multigenome(
        panel,
        blocks,
        pairs,
        homology,
        require_self=True,
        allow_copies=True,
        copy_epochs={"D": "WGD1", "E": "WGD1"},
        min_support=2,
        max_rounds=3,
    )
    assert len(result.atoms.families) == 1
    family = result.atoms.families[0]
    assert family.copy_counts == {"D": 2, "E": 2, "O": 1}
    second_e_positions = set()
    for column in result.profile.model.columns.values():
        assert len(column.members["O"]) == 1
        assert len(column.members["D"]) == 2
        second_e = {
            gene for gene in column.members["E"] if gene[1].startswith("E_b_")
        }
        assert len(column.members["E"]) == 1 + bool(second_e)
        second_e_positions.update(
            int(gene[1].rsplit("_", 1)[1]) for gene in second_e
        )
    assert second_e_positions == surviving
    recovered = [
        level
        for profile in result.profile.profiles
        for level in profile.levels
        if level.genome == "E"
        and level.chromosome == "E_chrB"
        and level.source == "round1"
    ]
    assert len(recovered) == 1
    assert recovered[0].n_new == len(surviving)
    instances = {genome: [] for genome in names}
    for instance in family.instances:
        instances[instance.genome].append(instance)
    assert instances["O"][0].copy_status == "single"
    assert instances["O"][0].epoch == "unknown"
    for genome in ("D", "E"):
        assert {instance.copy_status for instance in instances[genome]} == {"ambiguous"}
        assert {instance.epoch for instance in instances[genome]} == {"WGD1"}
        assert len({instance.copy_id for instance in instances[genome]}) == 2
    second_e = next(
        instance for instance in instances["E"] if instance.chromosome == "E_chrB"
    )
    assert second_e.status == "partial"
    assert len(second_e.columns) == len(surviving)
    first_e = next(
        instance for instance in instances["E"] if instance.chromosome == "E_chrA"
    )
    assert second_e.orientation != first_e.orientation
    assert recovered[0].orientation == second_e.orientation
    assert not [
        conflict
        for conflict in result.profile.conflicts
        if conflict["type"].startswith("copy_conflicting")
    ]


def test_wgd_mode_requires_self_pairs():
    with pytest.raises(ValueError, match="all-pairs is mandatory"):
        validate_all_pairs(
            ("A", "B"), [("A", "B")], require_self=True
        )
    assert validate_all_pairs(
        ("A", "B"),
        [("A", "A"), ("B", "B"), ("B", "A")],
        require_self=True,
    ) == (("A", "A"), ("A", "B"), ("B", "B"))


def test_copy_merging_cannot_duplicate_an_unannotated_outgroup():
    panel = _panel(
        {
            "O": {"chr": ["O_1", "O_2"]},
            "D": {"chrA": ["D_a1", "D_a2"], "chrB": ["D_b1"]},
        }
    )
    good = make_block(
        panel,
        "O",
        "D",
        "chr",
        "chrA",
        [("O_1", "D_a1"), ("O_2", "D_a2")],
    )
    second_copy = make_block(
        panel, "O", "D", "chr", "chrB", [("O_1", "D_b1")]
    )
    false_bridge = make_block(
        panel, "D", "O", "chrA", "chr", [("D_a1", "O_2")]
    )
    model = ColumnModel(
        [good, second_copy, false_bridge],
        allow_copies=True,
        copy_genomes={"D"},
    )
    assert len(model.columns) == 2
    first = model.columns[model.gene_column[("O", "O_1")]]
    second = model.columns[model.gene_column[("O", "O_2")]]
    assert first.members["O"] == {("O", "O_1")}
    assert first.members["D"] == {("D", "D_a1"), ("D", "D_b1")}
    assert second.members["O"] == {("O", "O_2")}
    assert second.members["D"] == {("D", "D_a2")}
    assert len(model.conflicts) == 1
    assert model.conflicts[0]["unannotated_genomes"] == ["O"]


def test_copy_specific_inversion_splits_atoms_without_flipping_other_copies():
    total = 60
    names = {
        genome: {
            copy: {index: f"{genome}_{copy}_{index:03d}" for index in range(1, 61)}
            for copy in copies
        }
        for genome, copies in (("O", "o"), ("D", "ab"), ("E", "ab"))
    }
    chromosomes = {
        "O": {"O_chr": "o"},
        "D": {"D_chrA": "a", "D_chrB": "b"},
        "E": {"E_chrA": "a", "E_chrB": "b"},
    }
    genes = []
    for genome, loci in chromosomes.items():
        for chromosome, copy in loci.items():
            indices = list(range(1, total + 1))
            if genome == "E" and copy == "b":
                indices = list(range(1, 21)) + list(range(40, 20, -1)) + list(range(41, 61))
            for order, index in enumerate(indices, start=1):
                genes.append(Gene(genome, names[genome][copy][index], chromosome, order))
    panel = Panel(genes)
    blocks = []

    def add_block(first, first_copy, second, second_copy, indices):
        first_locus = next(
            chromosome
            for chromosome, copy in chromosomes[first].items()
            if copy == first_copy
        )
        second_locus = next(
            chromosome
            for chromosome, copy in chromosomes[second].items()
            if copy == second_copy
        )
        blocks.append(
            make_block(
                panel,
                first,
                second,
                first_locus,
                second_locus,
                [
                    (names[first][first_copy][i], names[second][second_copy][i])
                    for i in indices
                ],
            )
        )

    add_block("O", "o", "D", "a", range(1, 61))
    add_block("O", "o", "D", "b", range(1, 61))
    add_block("O", "o", "E", "a", range(1, 61))
    add_block("D", "a", "D", "b", range(1, 61))
    for start, end in ((1, 20), (21, 40), (41, 60)):
        indices = range(start, end + 1)
        add_block("O", "o", "E", "b", indices)
        add_block("E", "a", "E", "b", indices)
    result = run_multigenome(
        panel,
        blocks,
        itertools.combinations_with_replacement(("D", "E", "O"), 2),
        require_self=True,
        allow_copies=True,
        copy_epochs={"D": "WGD1", "E": "WGD1"},
        cut_rule="order",
        max_rounds=0,
    )
    assert len(result.atoms.families) == 3
    assert sorted(len(family.column_ids) for family in result.atoms.families) == [20, 20, 20]
    for family in result.atoms.families:
        assert family.copy_counts == {"D": 2, "E": 2, "O": 1}
    middle = next(
        family
        for family in result.atoms.families
        if any(
            gene == ("O", "O_o_021")
            for instance in family.instances
            for gene in instance.genes
        )
    )
    by_locus = {
        (instance.genome, instance.chromosome): instance
        for instance in middle.instances
    }
    expected = by_locus[("O", "O_chr")].orientation
    assert by_locus[("D", "D_chrA")].orientation == expected
    assert by_locus[("D", "D_chrB")].orientation == expected
    assert by_locus[("E", "E_chrA")].orientation == expected
    assert by_locus[("E", "E_chrB")].orientation != expected
    assert by_locus[("E", "E_chrB")].copy_status == "ambiguous"


def test_nested_wgd_paths_preserve_four_copies_and_flag_incomplete_models():
    total = 40
    copies = {"O": "o", "D": "ab", "E": "abcd"}
    names = {
        genome: {
            copy: {index: f"{genome}_{copy}_{index:03d}" for index in range(1, 41)}
            for copy in genome_copies
        }
        for genome, genome_copies in copies.items()
    }
    chromosomes = {
        genome: {
            f"{genome}_chr{copy.upper()}": copy for copy in genome_copies
        }
        for genome, genome_copies in copies.items()
    }
    panel = Panel(
        Gene(genome, names[genome][copy][index], chromosome, index)
        for genome, loci in chromosomes.items()
        for chromosome, copy in loci.items()
        for index in range(1, total + 1)
    )
    blocks = []
    for genome in ("D", "E"):
        for chromosome, copy in chromosomes[genome].items():
            blocks.append(
                make_block(
                    panel,
                    "O",
                    genome,
                    "O_chrO",
                    chromosome,
                    [
                        (names["O"]["o"][index], names[genome][copy][index])
                        for index in range(1, total + 1)
                    ],
                )
            )

    def run(e_path):
        return run_multigenome(
            panel,
            blocks,
            itertools.combinations_with_replacement(("D", "E", "O"), 2),
            require_self=True,
            allow_copies=True,
            copy_epochs={"D": "WGD1", "E": e_path},
            max_rounds=0,
        )

    nested = run(("WGD1", "WGD2"))
    assert len(nested.atoms.families) == 1
    family = nested.atoms.families[0]
    assert family.copy_counts == {"D": 2, "E": 4, "O": 1}
    e_instances = [instance for instance in family.instances if instance.genome == "E"]
    assert len(e_instances) == 4
    assert {instance.epoch for instance in e_instances} == {"WGD1>WGD2"}
    assert {instance.copy_model_status for instance in e_instances} == {
        "within_annotated_ploidy"
    }
    assert not [
        conflict
        for conflict in nested.atoms.conflicts
        if conflict["type"] == "copy_number_exceeds_epoch_model"
    ]

    incomplete = run("WGD1")
    incomplete_family = incomplete.atoms.families[0]
    assert incomplete_family.copy_counts == {"D": 2, "E": 4, "O": 1}
    incomplete_e = [
        instance for instance in incomplete_family.instances if instance.genome == "E"
    ]
    assert len(incomplete_e) == 4
    assert {instance.copy_model_status for instance in incomplete_e} == {
        "exceeds_annotated_ploidy"
    }
    conflicts = [
        conflict
        for conflict in incomplete.atoms.conflicts
        if conflict["type"] == "copy_number_exceeds_epoch_model"
    ]
    assert len(conflicts) == 1
    assert conflicts[0]["genome"] == "E"
    assert conflicts[0]["n_copies"] == 4
    assert conflicts[0]["max_copies"] == 2
