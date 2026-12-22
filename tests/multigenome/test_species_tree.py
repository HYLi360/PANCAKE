#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

from __future__ import annotations

import pytest

from pancake.multigenome.model import Gene, Panel, make_block
from pancake.multigenome.pipeline import run_multigenome
from pancake.multigenome.tree import SpeciesTree


SOLANACEAE = (
    "(Solanum_lycopersicum_1,(Nicotiana_sylvestris_2,"
    "Nicotiana_tomentosiformis_3,Nicotiana_tabacum_1)Nicotiana)Solanaceae;"
)
GENOMES = (
    "Nicotiana_sylvestris_2",
    "Nicotiana_tomentosiformis_3",
    "Nicotiana_tabacum_1",
    "Solanum_lycopersicum_1",
)


def test_species_tree_accepts_polytomy_and_propagates_nested_epochs():
    tree = SpeciesTree.from_newick(SOLANACEAE, GENOMES)

    paths = tree.propagate_epochs(
        {
            "Nicotiana": ("WGD_N",),
            "Nicotiana_tabacum_1": ("WGD_T",),
        }
    )

    assert paths == {
        "Nicotiana_sylvestris_2": ("WGD_N",),
        "Nicotiana_tomentosiformis_3": ("WGD_N",),
        "Nicotiana_tabacum_1": ("WGD_N", "WGD_T"),
    }
    assert tree.leaves_below("Nicotiana") == frozenset(GENOMES[:3])


def test_tree_ploidy_propagates_internal_node_epochs_to_leaves():
    tree = SpeciesTree.from_newick("(A,B)Root;", {"A", "B"})

    assert tree.propagate_epochs(
        {"Root": ("WGD_root",), "A": ("WGD_A",)}
    ) == {"A": ("WGD_root", "WGD_A"), "B": ("WGD_root",)}


def test_species_tree_rejects_panel_mismatches_and_duplicate_labels():
    with pytest.raises(ValueError, match="missing=.*extra="):
        SpeciesTree.from_newick("(A,B)R;", {"A", "C"})
    with pytest.raises(ValueError, match="duplicate species tree leaves"):
        SpeciesTree.from_newick("(A,A)R;", {"A"})
    with pytest.raises(ValueError, match="duplicate species tree node labels"):
        SpeciesTree.from_newick("((A,B)X,C)X;", {"A", "B", "C"})
    tree = SpeciesTree.from_newick("(A,B)R;", {"A", "B"})
    with pytest.raises(ValueError, match="outside the species tree"):
        tree.propagate_epochs({"unknown": ("WGD1",)})


def test_multigenome_tree_input_expands_ploidy_and_records_provenance():
    panel = Panel(
        Gene(genome, f"{genome}_{index}", "chr", index)
        for genome in ("A", "B")
        for index in range(1, 9)
    )
    block = make_block(
        panel,
        "A",
        "B",
        "chr",
        "chr",
        [
            ((f"A_{index}"), (f"B_{index}"))
            for index in range(1, 9)
        ],
    )
    result = run_multigenome(
        panel,
        [block],
        [("A", "B")],
        max_rounds=0,
        allow_copies=True,
        tree_newick="(A,B)Root;",
        copy_epochs={"Root": "WGD1"},
    )

    assert result.species_tree is not None
    assert "tree_weighting" not in result.parameters
    assert result.parameters["copy_epochs"] == {
        "A": ["WGD1"],
        "B": ["WGD1"],
    }
    assert result.parameters["copy_epoch_declarations"] == {"Root": ["WGD1"]}
    assert result.parameters["tree_newick"] == "(A:0,B:0)Root:0;"
    assert len(result.parameters["tree_sha256"]) == 64
    instances = [
        instance
        for family in result.atoms.families
        for instance in family.instances
    ]
    assert instances
    assert {instance.epoch_path for instance in instances} == {("WGD1",)}
    assert {instance.copy_model_status for instance in instances} == {
        "within_annotated_ploidy"
    }
    with pytest.raises(ValueError, match="tree_weighting requires tree_newick"):
        run_multigenome(
            panel,
            [block],
            [("A", "B")],
            tree_weighting="root_clade",
        )


def test_species_tree_weights_root_child_clades_and_detects_clean_splits():
    tree = SpeciesTree.from_newick(SOLANACEAE, GENOMES)
    nicotiana = GENOMES[:3]
    tomato = GENOMES[3]

    assert tree.independent_support(nicotiana, [tomato]) == (1, 1)
    assert tree.independent_support(nicotiana, nicotiana[1:]) == (1, 1)
    assert tree.is_clade_specific(tomato, [], nicotiana)
    assert tree.is_clade_specific(nicotiana[0], nicotiana[1:2], [tomato])
    assert not tree.is_clade_specific(
        nicotiana[0], nicotiana[1:2], nicotiana[2:]
    )
