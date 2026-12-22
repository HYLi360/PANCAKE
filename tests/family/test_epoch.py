#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

from pancake.family.epoch import load_ploidy_annotations


def test_ploidy_model_assigns_only_declared_terminal_epochs(tmp_path):
    path = tmp_path / "ploidy.tsv"
    path.write_text(
        "parent_node\tchild_node\tevent\tepoch\tcopies\tsource\n"
        "root\tW1\tWGD\tpost_WGD\t2\ttest\n"
        "W1\tW2\tWGT\tpost_WGT\t4\ttest\n"
    )
    model = load_ploidy_annotations(path)
    assert model.family_epoch("W1", "root") == ("post_WGD", "WGD@root->W1")
    assert model.family_epoch("W2", "root") == ("post_WGT", "WGT@W1->W2")
    assert model.family_epoch("other", "root") == ("root", "default_epoch")


def test_tree_aware_epoch_propagates_to_descendant_leaves(tmp_path):
    path = tmp_path / "ploidy.tsv"
    path.write_text(
        "parent_node\tchild_node\tevent\tepoch\tcopies\tsource\n"
        "Y\tX\tWGD\tpost_WGD\t2\ttest\n"
    )
    model = load_ploidy_annotations(path)
    mapping = model.genome_epochs("(A,(B,(C,D)X)Y)Z;")
    assert mapping["C"] == ("post_WGD", "WGD@Y->X")
    assert mapping["D"] == ("post_WGD", "WGD@Y->X")
    assert "A" not in mapping and "B" not in mapping
    assert model.family_epoch("A", "root", mapping) == ("root", "default_epoch")
    assert model.family_epoch("C", "root", mapping)[0] == "post_WGD"


def test_tree_aware_deepest_event_wins(tmp_path):
    path = tmp_path / "ploidy.tsv"
    path.write_text(
        "parent_node\tchild_node\tevent\tepoch\tcopies\tsource\n"
        "Y\tX\tWGD\told_epoch\t2\ttest\n"
        "X\tC\tWGT\tterminal_epoch\t4\ttest\n"
    )
    model = load_ploidy_annotations(path)
    mapping = model.genome_epochs("(A,(B,(C,D)X)Y)Z;")
    assert mapping["C"][0] == "terminal_epoch"
    assert mapping["D"][0] == "old_epoch"


def test_tree_aware_panel_ancestral_epoch_applies_to_all_leaves(tmp_path):
    path = tmp_path / "ploidy.tsv"
    path.write_text(
        "label\tscope\tevent\tevent_epoch\tsource\n"
        "Z\tancestral_node\tAt-alpha WGD\tshared_history\ttest\n"
    )
    model = load_ploidy_annotations(path)
    mapping = model.genome_epochs("(A,(B,C)Y)Z;")
    assert {leaf: epoch for leaf, (epoch, _reason) in mapping.items()} == {
        "A": "shared_history",
        "B": "shared_history",
        "C": "shared_history",
    }


def test_internal_branch_wgd_genome_copies_and_lca_pairwise_quotas():
    from pancake.family.epoch import PloidyModel, WGDEvent

    tree = "(Ananas,((Os,Bd)BOP,(Sb,Zm)Panicoideae)AGK12)Poales;"
    model = PloidyModel(
        (
            WGDEvent("Poales", "AGK12", "WGD", "Poaceae_rho", 2, "murat2010"),
            WGDEvent("Panicoideae", "Zm", "WGD", "Zea_mays_alpha", 2, "murat2010"),
        )
    )

    assert model.node_branch_multipliers(tree)["AGK12"] == 2
    assert model.node_branch_multipliers(tree)["Zm"] == 2
    assert model.node_branch_multipliers(tree)["Os"] == 1

    # Cumulative from root Poales: 1x Ananas, 2x diploid grasses, 4x maize.
    assert model.genome_copies(tree) == {
        "Ananas": 1,
        "Bd": 2,
        "Os": 2,
        "Sb": 2,
        "Zm": 4,
    }
    # Anchored at AGK12: 1x diploid grasses, 2x maize.
    assert model.genome_copies(tree, anchor_node="AGK12") == {
        "Bd": 1,
        "Os": 1,
        "Sb": 1,
        "Zm": 2,
    }

    # LCA-relative pairwise quotas (default self_scope="terminal"):
    pq = model.pairwise_quotas(tree)
    assert pq[("Ananas", "Os")] == (2, 1)  # 1:2 Ananas -> rice
    assert pq[("Os", "Ananas")] == (1, 2)
    assert pq[("Ananas", "Zm")] == (4, 1)  # 1:4 Ananas -> maize
    assert pq[("Os", "Sb")] == (1, 1)      # post-rho diploids stay 1:1
    assert pq[("Sb", "Zm")] == (2, 1)      # 1:2 Sorghum -> maize
    assert pq[("Os", "Os")] == (0, 0)      # diploid relative to AGK12 (blocks ancient rho self)
    assert pq[("Zm", "Zm")] == (1, 1)      # terminal maize WGD

    # Root-scoped self quotas include shared internal WGDs.
    pq_root = model.pairwise_quotas(tree, self_scope="root")
    assert pq_root[("Ananas", "Ananas")] == (0, 0)
    assert pq_root[("Os", "Os")] == (1, 1)
    assert pq_root[("Zm", "Zm")] == (3, 3)

    assert model.copy_epoch_declarations() == {
        "AGK12": ("Poaceae_rho",),
        "Zm": ("Zea_mays_alpha",),
    }


def test_internal_branch_wgt_and_cli_resolve_wgd_copies(tmp_path):
    from pancake.cli import _resolve_wgd_copies

    tree = "(Out,((A,B)Clade,(C,D)Hex)Crown)Root;"
    path = tmp_path / "ploidy.tsv"
    path.write_text(
        "parent_node\tchild_node\tevent\tepoch\tcopies\tsource\n"
        "Root\tCrown\tWGD\tcrown_wgd\t2\ttest\n"
        "Crown\tHex\tWGT\thex_wgt\t3\ttest\n"
        "*\tD\tWGD\td_wgd\t2\ttest\n",
        encoding="utf-8",
    )
    copies = _resolve_wgd_copies({"Out", "A", "B", "C", "D"}, str(path), tree, [])
    assert copies == {"Out": 1, "A": 2, "B": 2, "C": 6, "D": 12}


def test_label_scope_format_parses_allotetraploidy_and_wgt_copies_accurately(tmp_path):
    """allotetraploidy (2x) without 'WGD' substring is parsed and WGT maps to 3x, not 4x."""
    path = tmp_path / "ploidy_label_scope.tsv"
    path.write_text(
        "label\tscope\tevent\tevent_epoch\tsource\n"
        "SpTet\tterminal_branch\tallotetraploidy\tpost_allo\ttest\n"
        "SpHex\tancestral_node\tBrassica WGT\tpost_wgt\ttest\n"
        "SpOct\tterminal_branch\tallooctoploidy\tpost_oct\ttest\n"
        "SpDip\tterminal_branch\tnone\tdiploid\ttest\n",
        encoding="utf-8",
    )
    model = load_ploidy_annotations(path)
    by_child = {e.child_node: e for e in model.events}
    assert set(by_child) == {"SpTet", "SpHex", "SpOct"}
    assert by_child["SpTet"].copies == 2
    assert by_child["SpHex"].copies == 3
    assert by_child["SpOct"].copies == 4


def test_atoms_assign_copies_respects_wgt_3x_multiplicity():
    """_assign_copies uses multiplicative genome_copies (3x for WGT), not hardcoded 2**len(path)."""
    from pancake.multigenome.atoms import AtomFamily, AtomInstance, _assign_copies

    insts = [
        AtomInstance(
            instance_id=f"I{k}",
            atom_id="S1",
            genome="Brapa",
            chromosome=f"c{k}",
            start_order=1,
            end_order=10,
            columns=(1, 2),
            genes=(("Brapa", f"g{k}_1"), ("Brapa", f"g{k}_2")),
        )
        for k in (1, 2, 3)
    ]
    fam = AtomFamily(
        atom_id="S1",
        column_ids=frozenset(("C1", "C2")),
        canonical_column_ids=("C1", "C2"),
        instances=insts,
    )
    conflicts: list[dict] = []
    _assign_copies(
        fam,
        epoch_paths={"Brapa": ("Brassica_WGT",)},
        conflicts=conflicts,
        genome_copies={"Brapa": 3},
    )
    assert conflicts == []
    assert all(i.copy_model_status == "within_annotated_ploidy" for i in fam.instances)

    # 4th copy exceeds 3x WGT -> reported with max_copies=3
    fam.instances.append(
        AtomInstance(
            instance_id="I4",
            atom_id="S1",
            genome="Brapa",
            chromosome="c4",
            start_order=1,
            end_order=10,
            columns=(1, 2),
            genes=(("Brapa", "g4_1"), ("Brapa", "g4_2")),
        )
    )
    _assign_copies(
        fam,
        epoch_paths={"Brapa": ("Brassica_WGT",)},
        conflicts=conflicts,
        genome_copies={"Brapa": 3},
    )
    assert len(conflicts) == 1
    assert conflicts[0]["max_copies"] == 3


