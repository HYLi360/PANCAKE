#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Tests for the multigenome -> pancake.ancestral bridge and karyotype_tree viz."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from pancake.ancestral import (
    reconstruct_multigenome_karyotypes,
    write_multigenome_ancestral,
)
from pancake.viz import plot_karyotype_tree


def _make_synthetic_run(tmp_path: Path) -> tuple[Path, Path]:
    """Create a minimal 4-genome multigenome run directory with a WGD and RCT."""
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    tree_nwk = "(Out,(DipA,DipB,PolyC)CladeAB)Root;"
    ploidy_path = tmp_path / "ploidy.tsv"
    ploidy_path.write_text(
        "label\tscope\tevent\tevent_epoch\n"
        "PolyC\tterminal_branch\trecent allotetraploidy/WGD\tpost_WGD\n",
        encoding="utf-8",
    )

    manifest = {
        "run_id": "testrun01",
        "genomes": ["Out", "DipA", "DipB", "PolyC"],
        "parameters": {"tree_newick": tree_nwk, "ks_status": "unknown"},
    }
    (run_dir / "run_manifest.json").write_text(
        json.dumps(manifest), encoding="utf-8"
    )

    # 3 ancestral chromosomes (M1+M2, M3+M4, M5); DipB has an RCT swapping M2 & M4;
    # PolyC is a 2x allotetraploid carrying both DipA & DipB chromosomes.
    rows = []

    def add(aid, g, c, s, e, nc=200, slot="unknown"):
        rows.append(
            {
                "atom_id": aid,
                "instance_id": f"{aid}_{g}_{c}_{s}",
                "genome": g,
                "chromosome": c,
                "start_order": str(s),
                "end_order": str(e),
                "n_columns": str(nc),
                "orientation": "+",
                "copy_id": "c1",
                "copy_index": "1",
                "copy_status": "phased" if slot != "unknown" else "single",
                "copy_slot_id": slot,
                "epoch": "base",
                "epoch_path": "[]",
                "copy_model_status": "ok",
                "status": "present",
                "unit_status": "segment",
                "ambiguity_reasons": "[]",
                "repeat_profile_id": "",
                "column_multiplicity": "{}",
                "coordinate_system": "gene_order",
                "column_ids": "[]",
                "genes": "[]",
            }
        )

    # Out & DipA: chr1 = [A1, A2], chr2 = [A3, A4], chr3 = [A5]
    for g in ("Out", "DipA"):
        add("S1", g, "chr1", 1, 200)
        add("S2", g, "chr1", 201, 400)
        add("S3", g, "chr2", 1, 200)
        add("S4", g, "chr2", 201, 400)
        add("S5", g, "chr3", 1, 250)

    # DipB: RCT swaps S2 & S4 -> chr1 = [S1, S4], chr2 = [S3, S2], chr3 = [S5]
    add("S1", "DipB", "chr1", 1, 200)
    add("S4", "DipB", "chr1", 201, 400)
    add("S3", "DipB", "chr2", 1, 200)
    add("S2", "DipB", "chr2", 201, 400)
    add("S5", "DipB", "chr3", 1, 250)

    # PolyC: 6 chromosomes (copy of DipA + copy of DipB)
    add("S1", "PolyC", "chr1A", 1, 200, slot="SLOT_A1")
    add("S2", "PolyC", "chr1A", 201, 400, slot="SLOT_A1")
    add("S3", "PolyC", "chr2A", 1, 200, slot="SLOT_A2")
    add("S4", "PolyC", "chr2A", 201, 400, slot="SLOT_A2")
    add("S5", "PolyC", "chr3A", 1, 250, slot="SLOT_A3")
    add("S1", "PolyC", "chr1B", 1, 200, slot="SLOT_B1")
    add("S4", "PolyC", "chr1B", 201, 400, slot="SLOT_B1")
    add("S3", "PolyC", "chr2B", 1, 200, slot="SLOT_B2")
    add("S2", "PolyC", "chr2B", 201, 400, slot="SLOT_B2")
    add("S5", "PolyC", "chr3B", 1, 250, slot="SLOT_B3")

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    return run_dir, ploidy_path


def _write_copy_slots(run_dir: Path, parents: dict[str, str]) -> None:
    """Write copy_slots.tsv with each slot resolved to a parental genome."""
    with (run_dir / "copy_slots.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(
            ["copy_slot_id", "genome", "parent_genome", "n_instances",
             "n_families", "chromosomes", "evidence", "atom_ids", "instance_ids"]
        )
        for slot, parent in sorted(parents.items()):
            writer.writerow(
                [slot, "PolyC", parent, 1, 1, "[]", "[]", "[]", "[]"]
            )


def test_medoid_block_reference_rejects_single_leaf_micro_inversion():
    from collections import Counter
    from pancake.ancestral.contiguous import _select_block_canonical_ref

    aids = ["A", "B", "C"]
    orders = {
        "Fve": ["A", "C", "B"],
        "Ppe": ["A", "B", "C"],
        "ZRef": ["A", "B", "C"],
        "Mdo": ["A", "B", "C"],
        "Vvi": ["C", "B", "A"],
    }
    fam_ref_pos = {}
    by_fam = {}
    for aid in aids:
        fam_ref_pos[aid] = {}
        by_fam[aid] = {}
        for genome, order in orders.items():
            position = float(order.index(aid) + 1)
            fam_ref_pos[aid][genome] = ("chr1", position, "+", 10)
            by_fam[aid][genome] = Counter({"chr1": 10})
    kwargs = {
        "ref_genomes": ["Fve", "Ppe", "ZRef"],
        "fam_ref_pos": fam_ref_pos,
        "by_fam": by_fam,
    }
    assert _select_block_canonical_ref(
        aids, {"Fve": "chr1", "Ppe": "chr1", "ZRef": "chr1"}, strategy="reference", **kwargs
    ) == "Fve"
    assert _select_block_canonical_ref(
        aids, {"Fve": "chr1", "Ppe": "chr1", "ZRef": "chr1"}, strategy="medoid", **kwargs
    ) == "Ppe"


def test_ancestor_atom_order_interpolates_missing_and_locks_polarity():
    from pancake.ancestral.contiguous import _apply_ancestor_atom_order

    projection = ["A", "B", "C", "D", "E"]
    rec = {
        "atom_ids": list(projection),
        "atom_orientations": {a: "-" if a == "B" else "+" for a in projection},
        "signature": {"R": "chr1"},
    }
    atoms = []
    for position, (aid, orientation) in enumerate((("E", "+"), ("C", "-"), ("A", "+")), start=1):
        atoms.append(
            {
                "atom_id": aid,
                "genome": "R",
                "chromosome": "chr1",
                "start_order": position,
                "end_order": position,
                "n_columns": 10,
                "orientation": orientation,
            }
        )
    _apply_ancestor_atom_order([rec], atoms, ["R"], strategy="medoid")
    assert rec["projection_atom_ids"] == projection
    assert rec["atom_ids"] == ["A", "D", "C", "B", "E"]
    assert rec["ancestor_order_polarity"] == "reversed_to_projection"
    assert rec["ancestor_order_kendall"] == {"concordant": 7, "discordant": 3}
    assert rec["atom_orientations"] == {
        "A": "-",
        "B": "+",
        "C": "+",
        "D": "-",
        "E": "-",
    }


def test_ghost_signature_merges_only_paralog_flips(tmp_path: Path):
    """A one-genome multi-copy flip is absorbed; real single-copy
    translocations and third-chromosome copies stay separate."""
    from collections import Counter
    from pancake.ancestral.legacy.msu_blocks import _consolidate_ghost_signatures

    refs = ["G1", "G2", "G3", "G4", "G5"]
    sig_a = ("c1",) * 5
    sig_b = ("c1", "c1", "c1", "c1", "c2")
    by_fam = {
        "A1": {g: Counter({"c1": 100}) for g in refs},
        "A2": {g: Counter({"c1": 90}) for g in refs},
        # B flips to c2 in G5 but keeps a secondary c1 copy there.
        "B1": {
            **{g: Counter({"c1": 20}) for g in refs[:4]},
            "G5": Counter({"c1": 15, "c2": 25}),
        },
    }
    full_sigs = {sig_a: ["A1", "A2"], sig_b: ["B1"]}
    consolidated, merged = _consolidate_ghost_signatures(
        dict(full_sigs), by_fam, refs
    )
    assert sig_b not in consolidated
    assert "B1" in consolidated[sig_a]
    assert merged[0]["differing_genomes"] == ["G5"]

    # A single-copy family that changes chromosome is a real lineage-specific
    # translocation, not a copy-number ghost: do not merge it.
    single = {
        "A1": {g: Counter({"c1": 100}) for g in refs},
        "A2": {g: Counter({"c1": 90}) for g in refs},
        "B1": {
            **{g: Counter({"c1": 20}) for g in refs[:4]},
            "G5": Counter({"c2": 25}),
        },
    }
    kept, merged = _consolidate_ghost_signatures(
        {sig_a: ["A1", "A2"], sig_b: ["B1"]}, single, refs
    )
    assert sig_b in kept and not merged

    # A third chromosome means the copy is not a simple main/ghost flip.
    third = {
        "A1": {g: Counter({"c1": 100}) for g in refs},
        "A2": {g: Counter({"c1": 90}) for g in refs},
        "B1": {
            **{g: Counter({"c1": 20}) for g in refs[:4]},
            "G5": Counter({"c1": 15, "c3": 25}),
        },
    }
    kept, merged = _consolidate_ghost_signatures(
        {sig_a: ["A1", "A2"], sig_b: ["B1"]}, third, refs
    )
    assert sig_b in kept and not merged


def test_spatial_reassignment_resolves_only_same_flank_holes():
    """A missing-genome family between two copies of one MSU is resolved; one
    between two different MSUs stays unknown (§0.5)."""
    from collections import Counter
    from pancake.ancestral.legacy.msu_blocks import (
        _spatially_reassign_partial_families,
    )

    refs = ["G1", "G2", "G3"]
    by_fam = {
        "A1": {g: Counter({"c1": 100}) for g in refs},
        "A2": {g: Counter({"c1": 100}) for g in refs},
        "B1": {
            "G1": Counter({"c1": 100}),
            "G2": Counter({"c1": 100}),
            "G3": Counter({"c2": 100}),
        },
        "F": {"G1": Counter({"c1": 50}), "G2": Counter({"c1": 50})},
        "H": {"G1": Counter({"c1": 50}), "G2": Counter({"c1": 50})},
    }
    msu_signature = {
        "M01": {"G1": "c1", "G2": "c1", "G3": "c1"},
        "M02": {"G1": "c1", "G2": "c1", "G3": "c2"},
    }
    fam_to_msu = {"A1": "M01", "A2": "M01", "B1": "M02"}

    def row(aid, start, end, mid):
        return {
            "start": start,
            "end": end,
            "n_columns": 50,
            "msu_id": mid,
            "atom_id": aid,
            "copy_slot_id": "single",
            "parent_genome": "unknown",
            "unit_status": "segment",
        }

    by_locus_raw = {
        ("G1", "c1"): [
            row("A1", 1, 100, "M01"),
            row("F", 101, 150, "unknown"),
            row("A2", 151, 250, "M01"),
            row("H", 251, 300, "unknown"),
            row("B1", 301, 400, "M02"),
        ],
        ("G2", "c1"): [
            row("A1", 1, 100, "M01"),
            row("F", 101, 150, "unknown"),
            row("A2", 151, 250, "M01"),
            row("H", 251, 300, "unknown"),
            row("B1", 301, 400, "M02"),
        ],
    }
    resolved, stats = _spatially_reassign_partial_families(
        dict(fam_to_msu),
        by_fam,
        by_locus_raw,
        msu_signature,
        refs,
        {},
        min_locus_msu_fraction=0.25,
        min_locus_msu_columns=45,
    )
    assert resolved["F"] == "M01"
    assert "H" not in resolved  # between M01 and M02: genuinely ambiguous
    assert stats["resolved_both_flanks"] == 1
    assert stats["remaining_unknown"] == 1


def test_color_frame_covers_filtered_and_unplaced_msus():
    """A leaf frame colours an MSU present on the frame genome but filtered
    from its local composition; an internal frame lends a neighbour colour to
    a descendant-only MSU."""
    from types import SimpleNamespace
    from pancake.ancestral.multigenome_bridge import _select_color_frame
    from pancake.sim.tree import TreeNode

    root = TreeNode.from_newick("(A,B)Root;")
    nodes_result = SimpleNamespace(
        nodes={"Root": SimpleNamespace(chromosomes=[])}
    )
    leaf_compositions = {"A": {"c1": ["M01"], "c2": []}}
    signatures = {"M01": {"A": "c1"}, "M02": {"A": "c2"}}
    chosen, _label, mapping = _select_color_frame(
        root, nodes_result, leaf_compositions, "A", msu_signatures=signatures
    )
    assert chosen == "A"
    assert mapping["M01"] == "P01"
    assert mapping["M02"] == "P02"  # filtered from c2, still on the genome

    # Internal frame: M03 is not on the ancestral chromosome, but M01 is its
    # physical neighbour on both leaves, so it inherits A01 instead of grey.
    nodes_result = SimpleNamespace(
        nodes={"Root": SimpleNamespace(chromosomes=[["M01"]])}
    )
    leaf_compositions = {
        "A": {"c1": ["M01", "M03"]},
        "B": {"c1": ["M01", "M03"]},
    }
    signatures = {"M01": {"A": "c1", "B": "c1"}, "M03": {"A": "c1", "B": "c1"}}
    _chosen, _label, mapping = _select_color_frame(
        root, nodes_result, leaf_compositions, "Root", msu_signatures=signatures
    )
    assert mapping["M01"] == "A01"
    assert mapping["M03"] == "A01"


def test_partial_seed_recovers_locus_missing_one_genome(tmp_path: Path):
    """A two-family locus absent from one of five genomes becomes an MSU;
    disabling partial seeds leaves it unmapped."""
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    tree = "((G1,G2),(G3,(G4,G5)))Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps(
            {
                "run_id": "partial01",
                "genomes": ["G1", "G2", "G3", "G4", "G5"],
                "parameters": {"tree_newick": tree},
            }
        ),
        encoding="utf-8",
    )
    fields = [
        "atom_id", "genome", "chromosome", "start_order", "end_order",
        "n_columns", "copy_slot_id", "unit_status",
    ]
    rows = []
    for g in ("G1", "G2", "G3", "G4", "G5"):
        rows.append(
            {
                "atom_id": "A1", "genome": g, "chromosome": "c1",
                "start_order": "1", "end_order": "100", "n_columns": "200",
                "copy_slot_id": "single", "unit_status": "segment",
            }
        )
        rows.append(
            {
                "atom_id": "A2", "genome": g, "chromosome": "c1",
                "start_order": "101", "end_order": "200", "n_columns": "200",
                "copy_slot_id": "single", "unit_status": "segment",
            }
        )
    for g in ("G1", "G2", "G3", "G4"):
        rows.append(
            {
                "atom_id": "B1", "genome": g, "chromosome": "c2",
                "start_order": "1", "end_order": "100", "n_columns": "200",
                "copy_slot_id": "single", "unit_status": "segment",
            }
        )
        rows.append(
            {
                "atom_id": "B2", "genome": g, "chromosome": "c2",
                "start_order": "101", "end_order": "200", "n_columns": "200",
                "copy_slot_id": "single", "unit_status": "segment",
            }
        )
    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    enabled = reconstruct_multigenome_karyotypes(
        run_dir, min_msu_columns=100, min_locus_msu_columns=45, skeleton="msu"
    )
    assert enabled.meta["partial_seed_created"] == 1
    assert enabled.meta["n_msus"] == 2
    a_msu = {m["msu_id"] for m in enabled.msus if "A1" in m["atom_ids"]}
    b_msu = {m["msu_id"] for m in enabled.msus if "B1" in m["atom_ids"]}
    assert len(a_msu) == 1 and len(b_msu) == 1 and a_msu != b_msu

    disabled = reconstruct_multigenome_karyotypes(
        run_dir,
        min_msu_columns=100,
        min_locus_msu_columns=45,
        allow_partial_seeds=False,
        skeleton="msu",
    )
    assert disabled.meta["partial_seed_created"] == 0
    assert disabled.meta["n_msus"] == 1
    assert all("B1" not in m["atom_ids"] for m in disabled.msus)


def test_catalog_input_freezes_alphabet_and_panel_views(tmp_path: Path) -> None:
    """A frozen catalog keeps one MSU alphabet across panel views."""
    run_dir, ploidy_path = _make_synthetic_run(tmp_path)
    full = reconstruct_multigenome_karyotypes(run_dir, ploidy_path=ploidy_path, skeleton="msu")
    write_multigenome_ancestral(full, tmp_path / "catalog")

    view = reconstruct_multigenome_karyotypes(
        run_dir,
        ploidy_path=ploidy_path,
        tree_newick="(DipA,DipB)CladeAB;",
        panel_leaves=["DipA", "DipB"],
        catalog_dir=tmp_path / "catalog",
        skeleton="msu",
    )
    # The catalog's alphabet is reproduced verbatim: same MSU ids, same
    # atom grouping, same signature ref set policy of record.
    cat_map = {r["msu_id"]: sorted(r["atom_ids"]) for r in full.msus}
    view_map = {r["msu_id"]: sorted(r["atom_ids"]) for r in view.msus}
    assert view_map == cat_map
    assert view.meta["catalog"]["n_catalog_msus"] == len(full.msus)
    assert view.meta["ref_genome_selection"]["reason"] == "catalog_frozen"
    assert view.meta["catalog"]["source_run_id"] == "testrun01"
    # The view is scoped to the panel leaves and rooted at the panel tree.
    leaf_names = {name for name, n in view.nodes.items() if n.kind == "leaf"}
    assert leaf_names == {"DipA", "DipB"}
    assert view.root == "CladeAB"
    # In-run condensation on the full run stays unchanged by the catalog run.
    assert full.meta["ref_genome_selection"]["reason"] != "catalog_frozen"
    # A second identical view is deterministic.
    view2 = reconstruct_multigenome_karyotypes(
        run_dir,
        ploidy_path=ploidy_path,
        tree_newick="(DipA,DipB)CladeAB;",
        panel_leaves=["DipA", "DipB"],
        catalog_dir=tmp_path / "catalog",
        skeleton="msu",
    )
    assert view2.meta["n_msus"] == view.meta["n_msus"]
    assert view2.root == view.root
    assert view2.meta["n_mapped_families"] == view.meta["n_mapped_families"]


def test_panel_leaves_subset_without_catalog_condenses_on_subset(
    tmp_path: Path,
) -> None:
    """``panel_leaves`` alone filters atoms and validates the tree leaves."""
    run_dir, ploidy_path = _make_synthetic_run(tmp_path)
    view = reconstruct_multigenome_karyotypes(
        run_dir,
        ploidy_path=ploidy_path,
        tree_newick="(DipA,DipB)CladeAB;",
        panel_leaves=["DipA", "DipB"],
    )
    leaf_names = {name for name, n in view.nodes.items() if n.kind == "leaf"}
    assert leaf_names == {"DipA", "DipB"}
    assert view.meta["panel_leaves"] == ["DipA", "DipB"]


def test_panel_view_rejects_unknown_leaves_and_mismatched_tree(
    tmp_path: Path,
) -> None:
    run_dir, _ = _make_synthetic_run(tmp_path)
    with pytest.raises(ValueError, match="absent from run"):
        reconstruct_multigenome_karyotypes(run_dir, panel_leaves=["Nope"])
    with pytest.raises(ValueError, match="panel tree leaves"):
        reconstruct_multigenome_karyotypes(
            run_dir,
            panel_leaves=["DipA", "DipB"],
            tree_newick="(DipA,Out)X;",
        )


def test_catalog_loader_requires_msu_map(tmp_path: Path) -> None:
    run_dir, _ = _make_synthetic_run(tmp_path)
    missing = tmp_path / "empty"
    missing.mkdir()
    with pytest.raises(ValueError, match="MSU catalog not found"):
        reconstruct_multigenome_karyotypes(run_dir, catalog_dir=missing, skeleton="msu")


def test_basal_outgroup_detection_is_conservative():
    """Only a unique basal leaf/clade counts as an outgroup; polytomies and
    balanced roots are left unclassified."""
    from pancake.ancestral.multigenome_bridge import _basal_outgroup_leaves
    from pancake.sim.tree import TreeNode

    genomes = {"Out", "A", "B", "C", "D"}
    assert _basal_outgroup_leaves(
        TreeNode.from_newick("(Out,(A,B)Ingroup)Root;"), genomes
    ) == ["Out"]
    assert _basal_outgroup_leaves(
        TreeNode.from_newick("(Out1,Out2,(A,B))Root;"), genomes
    ) == []
    assert _basal_outgroup_leaves(
        TreeNode.from_newick("((A,B),(C,D))Root;"), genomes
    ) == []
    # A small basal clade is accepted only when it is strictly smaller.
    assert _basal_outgroup_leaves(
        TreeNode.from_newick("((Out,A),(B,(C,D)))Root;"), genomes
    ) == ["Out", "A"]


def test_low_coverage_basal_outgroup_leaves_signature_refs(tmp_path: Path):
    """A low-coverage basal outgroup is removed from signature ref_genomes but
    stays in the tree and in the output nodes."""
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    tree = "(Out,(G1,G2,G3,G4)Ingroup)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps(
            {
                "run_id": "outgroup01",
                "genomes": ["Out", "G1", "G2", "G3", "G4"],
                "parameters": {"tree_newick": tree},
            }
        ),
        encoding="utf-8",
    )
    fields = [
        "atom_id", "genome", "chromosome", "start_order", "end_order",
        "n_columns", "copy_slot_id", "unit_status",
    ]
    rows = []
    for genome, columns in [
        ("Out", 20), ("G1", 200), ("G2", 200), ("G3", 200), ("G4", 200)
    ]:
        rows.append(
            {
                "atom_id": "A1", "genome": genome, "chromosome": "c1",
                "start_order": "1", "end_order": "100",
                "n_columns": str(columns), "copy_slot_id": "single",
                "unit_status": "segment",
            }
        )
    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    res = reconstruct_multigenome_karyotypes(
        run_dir, min_msu_columns=100, min_locus_msu_columns=45, skeleton="msu"
    )
    selection = res.meta["ref_genome_selection"]
    assert selection["excluded_outgroups"] == ["Out"]
    assert selection["reason"] == "excluded_low_coverage_basal_outgroup"
    assert "Out" not in res.meta["ref_genomes"]
    assert "Out" in res.nodes  # still present for phylogenetic polarization
    assert "Out" in selection["all_genomes"]

    kept = reconstruct_multigenome_karyotypes(
        run_dir,
        min_msu_columns=100,
        min_locus_msu_columns=45,
        auto_exclude_outgroup_refs=False,
        skeleton="msu",
    )
    assert "Out" in kept.meta["ref_genomes"]
    assert kept.meta["ref_genome_selection"]["excluded_outgroups"] == []
    assert kept.meta["ref_genome_selection"]["reason"] == "disabled"


def test_multigenome_bridge_intermediates_and_determinism(tmp_path: Path):
    run_dir, ploidy_path = _make_synthetic_run(tmp_path)
    res1 = reconstruct_multigenome_karyotypes(
        run_dir, ploidy_path=ploidy_path, min_msu_columns=100, min_locus_msu_columns=50,
        skeleton="msu",
    )
    res2 = reconstruct_multigenome_karyotypes(
        run_dir, ploidy_path=ploidy_path, min_msu_columns=100, min_locus_msu_columns=50,
        skeleton="msu",
    )
    assert res1.to_json_dict() == res2.to_json_dict()

    # Exact observed leaf chromosome counts preserved
    assert len(res1.nodes["Out"].chromosomes) == 3
    assert len(res1.nodes["DipA"].chromosomes) == 3
    assert len(res1.nodes["DipB"].chromosomes) == 3
    assert len(res1.nodes["PolyC"].chromosomes) == 6

    # Root & CladeAB recover ancestral n=3
    assert len(res1.nodes["Root"].chromosomes) == 3
    assert len(res1.nodes["CladeAB"].chromosomes) == 3

    # DipB RCT branch has an explicit post-fission intermediate state
    assert "DipB__post_fission" in res1.nodes
    dipb_inter = res1.nodes["DipB__post_fission"]
    assert dipb_inter.kind == "intermediate"
    assert dipb_inter.ordering_status == "parsimonious_trajectory"
    assert len(dipb_inter.chromosomes) == 5  # 2 chromosomes cut into 4 arms + chr3

    # PolyC WGD branch has an explicit post-WGD intermediate state
    assert "PolyC__post_wgd" in res1.nodes
    poly_inter = res1.nodes["PolyC__post_wgd"]
    assert poly_inter.kind == "intermediate"
    assert poly_inter.phase == "post_wgd"
    assert len(poly_inter.chromosomes) == 6

    # Pending evidence stays explicit "unknown" (absent != unknown)
    assert res1.meta["dual_end_status"] == "unknown"
    assert res1.meta["sequence_evidence_input"] == "unknown"
    assert res1.meta["centromere_evidence"] == "unknown"

    written = write_multigenome_ancestral(res1, tmp_path / "ancestral")
    for path in written.values():
        assert Path(path).is_file()


def test_allopolyploid_splits_into_subgenome_leaves(tmp_path: Path):
    """A resolved allopolyploid must not vote as a third independent lineage."""
    run_dir, ploidy_path = _make_synthetic_run(tmp_path)
    _write_copy_slots(
        run_dir,
        {
            "SLOT_A1": "DipA", "SLOT_A2": "DipA", "SLOT_A3": "DipA",
            "SLOT_B1": "DipB", "SLOT_B2": "DipB", "SLOT_B3": "DipB",
        },
    )
    res = reconstruct_multigenome_karyotypes(
        run_dir, ploidy_path=ploidy_path, min_msu_columns=100, min_locus_msu_columns=50,
        skeleton="msu",
    )

    # The polyploid leaf is gone; each subgenome nests beside its own parent.
    assert "PolyC" not in res.nodes
    assert res.tree_newick == (
        "(Out:0,((DipA:0,PolyC__sub_DipA:0)DipA__lineage:0,"
        "(DipB:0,PolyC__sub_DipB:0)DipB__lineage:0)CladeAB:0)Root:0;"
    )

    decomposition = res.meta["subgenome_decomposition"]
    assert sorted(decomposition["PolyC__sub_DipA"]["chromosomes"]) == [
        "chr1A", "chr2A", "chr3A",
    ]
    assert sorted(decomposition["PolyC__sub_DipB"]["chromosomes"]) == [
        "chr1B", "chr2B", "chr3B",
    ]
    assert decomposition["PolyC__sub_DipA"]["parent_genome"] == "DipA"
    assert res.meta["withheld_chromosomes"] == {}

    # Every observed chromosome still renders, split across the two leaves
    assert len(res.nodes["PolyC__sub_DipA"].chromosomes) == 3
    assert len(res.nodes["PolyC__sub_DipB"].chromosomes) == 3

    # The declared WGD names a node that no longer exists: reported, not
    # silently applied to some other branch.
    assert res.nodes_result.unused_annotations == ["PolyC"]


def test_unresolved_polyploid_chromosomes_stay_on_original_leaf(tmp_path: Path):
    """Partial parent evidence must not delete the polyploid or its unknown chromosomes."""
    run_dir, ploidy_path = _make_synthetic_run(tmp_path)
    _write_copy_slots(run_dir, {"SLOT_A1": "DipA", "SLOT_A2": "DipA"})
    res = reconstruct_multigenome_karyotypes(
        run_dir, ploidy_path=ploidy_path, min_msu_columns=100, min_locus_msu_columns=50,
        skeleton="msu",
    )

    assert "PolyC" in res.nodes
    assert len(res.nodes["PolyC"].chromosomes) == 6
    assert "PolyC__sub_DipA" not in res.nodes
    assert res.meta["subgenome_decomposition"] == {}
    assert res.meta["withheld_chromosomes"] == {}
    assert res.meta["unresolved_subgenome_chromosomes"] == {
        "PolyC": ["chr1B", "chr2B", "chr3A", "chr3B"],
    }
    assert res.nodes_result.unused_annotations == []


def test_dual_end_evidence_only_closes_genuine_ties():
    """Corroborated pairs resolve a tie; undecided pairs stay ambiguous."""
    from pancake.ancestral.nodes import _sankoff
    from pancake.sim.tree import TreeNode

    # Root tie: both dips carry the pair, Out does not.  One gain at CladeAB
    # and one loss at Out cost the same, so the root is undecided.
    root = TreeNode.from_newick("(Out,(DipA,DipB)CladeAB)Root;")
    leaf_states = {"Out": False, "DipA": True, "DipB": True}

    assert _sankoff(root, leaf_states)[0]["Root"] is False
    assert _sankoff(root, leaf_states, tiebreak=True)[0]["Root"] is True

    # Subtree tie: Clade carries the pair in two of three leaves, which is
    # exactly the shape that gets reported as an ambiguous branch.
    mixed = TreeNode.from_newick("(Out,(DipA,DipB,DipC)Clade)Root;")
    mixed_states = {"Out": False, "DipA": True, "DipB": True, "DipC": False}

    _states, ambiguous = _sankoff(mixed, mixed_states)
    assert len(ambiguous) == 1
    assert ambiguous[0]["parent"] == "Root"
    assert ambiguous[0]["child"] == "Clade"

    corroborated, ambiguous = _sankoff(mixed, mixed_states, tiebreak=True)
    assert ambiguous == []
    assert corroborated["Clade"] is True

    # A decided character is untouched by the evidence: present everywhere
    # costs 0 at the root, so there is no tie for the evidence to close.
    unanimous = {"Out": True, "DipA": True, "DipB": True}
    assert _sankoff(root, unanimous)[0]["Root"] is True
    assert _sankoff(root, unanimous, tiebreak=True)[0]["Root"] is True


def test_dual_end_evidence_never_overrides_observed_leaves():
    """A corroborated pair must not invent a state no leaf observed."""
    from pancake.ancestral.nodes import reconstruct_nodes

    tree = "(Out,(DipA,DipB)CladeAB)Root;"
    composition = {
        "Out:chr1": ["A", "B"],
        "DipA:chr1": ["A", "B"],
        "DipB:chr1": ["A", "B"],
    }
    result = reconstruct_nodes(
        tree,
        composition=composition,
    )
    # Absent everywhere: parsimony already decides, and corroboration for an
    # unseen pair must not create an adjacency out of nothing.
    with_evidence = reconstruct_nodes(
        tree,
        composition=composition,
        adjacency_evidence=[frozenset(("A", "B"))],
    )
    assert (
        len(with_evidence.nodes["Root"].adjacencies)
        == len(result.nodes["Root"].adjacencies)
    )


def test_unassessed_leaf_neither_votes_nor_forces_an_event():
    """A leaf with no evidence costs 0 both ways and inherits its parent."""
    from pancake.ancestral.nodes import _sankoff
    from pancake.sim.tree import TreeNode

    root = TreeNode.from_newick("(Out,(DipA,DipB)CladeAB)Root;")

    # DipB unassessed: Out and DipA alone decide, and DipB must not be read
    # as a third observation of anything.
    states, ambiguous = _sankoff(root, {"Out": True, "DipA": True, "DipB": None})
    assert states["Root"] is True
    assert states["CladeAB"] is True
    assert states["DipB"] is True  # inherited, not observed
    assert ambiguous == []

    # The same leaves all assessed make DipB a real third vote.
    assessed, _amb = _sankoff(root, {"Out": True, "DipA": True, "DipB": False})
    assert assessed["CladeAB"] is True


def test_pair_with_no_junction_anywhere_is_unassessed():
    """Positional neighbours with no junction are not an adjacency reading."""
    from pancake.ancestral.nodes import reconstruct_nodes

    tree = "(Out,(DipA,DipB)CladeAB)Root;"
    # A/B are neighbours on every leaf; C/D only on Out.
    composition = {
        "Out:chr1": ["A", "B", "C", "D"],
        "DipA:chr1": ["A", "B"],
        "DipB:chr1": ["A", "B"],
    }
    # No junction joins A/B anywhere: the pair is unassessed on all leaves.
    unassessed = reconstruct_nodes(
        tree,
        composition=composition,
        adjacency_support={
            frozenset(("A", "B")): set(),
            frozenset(("C", "D")): {"Out"},
        },
    )
    characters = [row["character"] for row in unassessed.unassessed_characters]
    assert characters == ["adjacency:A~B"]
    assert frozenset(("A", "B")) not in unassessed.nodes["Root"].adjacencies
    # C/D has a junction on Out, so it keeps its reading and is not reported.
    assert frozenset(("C", "D")) in unassessed.nodes["Out"].adjacencies

    # Without the map the pair is read as an ordinary adjacency, as before.
    plain = reconstruct_nodes(tree, composition=composition)
    assert plain.unassessed_characters == []
    assert frozenset(("A", "B")) in plain.nodes["Root"].adjacencies


def test_junction_chain_bridges_unmapped_but_not_broken_gaps(tmp_path: Path):
    """Unmapped anchor blocks in a continuous junction chain preserve support;
    a broken junction chain does not bridge across the gap (§0.5)."""
    from pancake.ancestral.legacy.msu_blocks import _junction_supported_pairs

    adj_dir = tmp_path / "adjacency_plain"
    adj_dir.mkdir()
    with (adj_dir / "junctions.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["genome", "chromosome", "left_key", "right_key", "breakpoint_order"])
        # chr1: continuous chain F1 -> U1 -> U2 -> F2 (U1, U2 unmapped)
        writer.writerow(["G1", "chr1", "F1", "U1", "10"])
        writer.writerow(["G1", "chr1", "U1", "U2", "20"])
        writer.writerow(["G1", "chr1", "U2", "F2", "30"])
        # chr2: broken chain F1 -> U1 // (gap) // U2 -> F3 (U1 != U2)
        writer.writerow(["G1", "chr2", "F1", "U1", "10"])
        writer.writerow(["G1", "chr2", "U2", "F3", "30"])
        # chr3: intervening mapped MSU F2 between F1 and F3
        writer.writerow(["G1", "chr3", "F1", "F2", "10"])
        writer.writerow(["G1", "chr3", "F2", "F3", "20"])

    fam_to_msu = {"F1": "M01", "F2": "M02", "F3": "M03"}
    sup = _junction_supported_pairs(tmp_path, fam_to_msu)
    assert frozenset(("M01", "M02")) in sup[("G1", "chr1")]
    assert frozenset(("M01", "M03")) not in sup.get(("G1", "chr2"), set())
    assert sup[("G1", "chr3")] == {
        frozenset(("M01", "M02")),
        frozenset(("M02", "M03")),
    }


def test_missing_endpoint_leaf_is_unassessed_not_absent():
    """A leaf lacking one endpoint of an adjacency must not vote absent (§0.5)."""
    from pancake.ancestral.nodes import reconstruct_nodes

    tree = "(Out,((DipA,SubA)LinA,(DipB,SubB)LinB)Clade)Root;"
    # Clade shares A~B across DipA, SubA, DipB; SubB lost (or withheld) B.
    composition = {
        "Out:c1": ["A"],
        "Out:c2": ["B"],
        "DipA:c1": ["A", "B"],
        "SubA:c1": ["A", "B"],
        "DipB:c1": ["A", "B"],
        "SubB:c1": ["A"],
    }
    res = reconstruct_nodes(tree, composition=composition)
    assert frozenset(("A", "B")) in res.nodes["Clade"].adjacencies
    assert frozenset(("A", "B")) in res.nodes["LinB"].adjacencies
    assert frozenset(("A", "B")) not in res.nodes["SubB"].adjacencies
    assert res.ambiguous_branches == []


def test_wagner_copy_counts_and_cooccurrence_prevent_cross_copy_chimera():
    """Single-leaf copy loss preserves ancestral 2-copy state and avoids fusing
    unrelated chromosomes that share a duplicated family."""
    from pancake.ancestral.nodes import reconstruct_nodes

    tree = "(Out,((DipA,SubA)LinA,(DipB,SubB)LinB)Clade)Root;"
    # Family D has 2 copies everywhere except SubA (1 copy lost).
    # Copy 1 sits with A on chr1; Copy 2 sits with B on chr2 (A and B never co-occur).
    composition = {
        "Out:c1": ["A", "D"],
        "Out:c2": ["B", "D"],
        "DipA:c1": ["A", "D"],
        "DipA:c2": ["B", "D"],
        "SubA:c1": ["A", "D"],
        "SubA:c2": ["B"],
        "DipB:c1": ["A", "D"],
        "DipB:c2": ["B", "D"],
        "SubB:c1": ["A", "D"],
        "SubB:c2": ["B", "D"],
    }
    res = reconstruct_nodes(tree, composition=composition)
    for node in ("Root", "Clade", "LinA", "LinB"):
        assert res.nodes[node].copy_counts["D"] == 2
        chrs = sorted(sorted(c) for c in res.nodes[node].chromosomes)
        assert chrs == [["A", "D"], ["B", "D"]], (node, chrs)

    # Genuine doubled chromosome [A, D, B] x 2 (where A and B DO co-occur)
    # must stay intact on both copies.
    doubled = {
        "Out:c1": ["A", "D", "B"],
        "Out:c2": ["A", "D", "B"],
        "DipA:c1": ["A", "D", "B"],
        "DipA:c2": ["A", "D", "B"],
        "SubA:c1": ["A", "D", "B"],
        "SubA:c2": ["A", "D", "B"],
        "DipB:c1": ["A", "D", "B"],
        "DipB:c2": ["A", "D", "B"],
        "SubB:c1": ["A", "D", "B"],
        "SubB:c2": ["A", "D", "B"],
    }
    res_dbl = reconstruct_nodes(tree, composition=doubled)
    assert len(res_dbl.nodes["Root"].chromosomes) == 2
    assert all(len(c) == 3 for c in res_dbl.nodes["Root"].chromosomes)


def test_embedded_msu_linearization_and_paralog_shadow_filter(tmp_path: Path):
    """Nested MSUs keep physical adjacencies instead of centroid artifacts, and
    tiny secondary paralog shadows are filtered without dropping real copies."""
    from collections import Counter
    from pancake.ancestral.legacy.msu_blocks import _linearize_locus_msus

    # A encloses B, and A directly touches C (A-B-A-C): centroid puts [A, B, C]
    # which invents B~C, whereas physical transitions are A~B and A~C -> [B, A, C].
    centroid_items = [(200.0, "M01", 600), (250.0, "M02", 200), (450.0, "M03", 150)]
    phys_edges = Counter({frozenset(("M01", "M02")): 2, frozenset(("M01", "M03")): 1})
    order = _linearize_locus_msus(centroid_items, phys_edges)
    assert order == ["M02", "M01", "M03"] or order == ["M03", "M01", "M02"]

    # Paralog shadow filtering inside reconstruct_multigenome_karyotypes:
    # add a tiny 5% shadow of S1 (50 cols vs 1000 primary cols) onto chr3 in DipA
    run_dir, ploidy_path = _make_synthetic_run(tmp_path)
    atoms_path = run_dir / "atoms.tsv"
    with atoms_path.open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
        fieldnames = list(rows[0].keys())
    for r in rows:
        if r["atom_id"] == "S1":
            r["n_columns"] = "1000"
    shadow = dict(rows[0])
    shadow.update(
        {
            "atom_id": "S1",
            "instance_id": "S1_shadow_DipA_chr3",
            "genome": "DipA",
            "chromosome": "chr3",
            "start_order": "260",
            "end_order": "310",
            "n_columns": "50",
        }
    )
    rows.append(shadow)
    with atoms_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    res = reconstruct_multigenome_karyotypes(
        run_dir, ploidy_path=ploidy_path, min_msu_columns=100, min_locus_msu_columns=45,
        skeleton="msu",
    )
    assert res.meta["paralog_shadows_filtered"] >= 1
    dip_a_chr3 = next(c for c in res.nodes["DipA"].chromosomes if c.chr_id == "chr3")
    assert len(dip_a_chr3.msu_order) == 1
    # The rejected secondary copy is a paralog shadow, not an M01 stripe: the
    # leaf track must not paint it, while the primary chr1 copy stays.
    assert res.meta["leaf_block_filter"]["shadow_atoms_skipped"] >= 1
    assert all(block.msu_id != "M01" for block in dip_a_chr3.blocks)
    dip_a_chr1 = next(c for c in res.nodes["DipA"].chromosomes if c.chr_id == "chr1")
    assert any(block.msu_id == "M01" for block in dip_a_chr1.blocks)


def test_dollo_tiebreak_prefers_single_origin_never_closes_one_clade_root():
    """Dollo multi-subtree tie-breaking resolves >=2-subtree exact ties toward
    a single ancestral origin, but never closes a 1-clade binary root tie."""
    from pancake.ancestral.nodes import _sankoff
    from pancake.sim.tree import TreeNode

    # 1. 1-clade binary root tie: only Clade carries True -> Root MUST stay False
    root_1c = TreeNode.from_newick("(Out,(DipA,DipB)Clade)Root;")
    states_1c, _amb = _sankoff(
        root_1c, {"Out": False, "DipA": True, "DipB": True}, dollo_tiebreak=True
    )
    assert states_1c["Root"] is False
    assert states_1c["Clade"] is True

    # 2. 2-subtree exact tie inside Clade (e.g. Lycium + Solanum vs Capsicum=False):
    #    1 origin at Clade + 1 loss in TribeB beats 2 independent convergent gains.
    tree_sub = TreeNode.from_newick("(Out,(TribeA,(TribeB,TribeC)SubBC)Clade)Root;")
    ls_sub = {"Out": False, "TribeA": True, "TribeB": False, "TribeC": True}
    plain, plain_amb = _sankoff(tree_sub, ls_sub, dollo_tiebreak=False)
    assert plain["Clade"] is False
    assert len(plain_amb) == 1
    dollo, dollo_amb = _sankoff(tree_sub, ls_sub, dollo_tiebreak=True)
    assert dollo["Root"] is False  # non-tie at Root (cost F=2 < cost T=3)
    assert dollo["Clade"] is True
    assert dollo["SubBC"] is True
    assert dollo_amb == []

    # 3. 2-subtree exact tie at Root: both CladeA and CladeB carry True -> Root=True
    tree_root = TreeNode.from_newick("((A1,A2)CladeA,(B1,B2)CladeB)Root;")
    ls_root = {"A1": True, "A2": False, "B1": False, "B2": True}
    plain_r, _amb = _sankoff(tree_root, ls_root, dollo_tiebreak=False)
    assert plain_r["Root"] is False
    dollo_r, _amb = _sankoff(tree_root, ls_root, dollo_tiebreak=True)
    assert dollo_r["Root"] is True

    # 4. Parent=True inheritance across a pectinate stem (e.g. Brassicoideae ->
    #    Core_L1_L4 -> Core_L1_L3 -> ACBK): breaking to False on an exact tie
    #    when the child subtree still contains True forces a 1->0->1 convergent
    #    re-origin.  Dollo tie-break keeps True along the stem (0 regains).
    tree_stem = TreeNode.from_newick("(Out,(S1,(S2,(In1,In2)Inner)Mid)Stem)Root;")
    ls_stem = {"Out": True, "S1": False, "S2": False, "In1": True, "In2": True}
    plain_s, plain_s_amb = _sankoff(tree_stem, ls_stem, dollo_tiebreak=False)
    assert plain_s["Root"] is False
    assert plain_s["Stem"] is False
    dollo_s, dollo_s_amb = _sankoff(tree_stem, ls_stem, dollo_tiebreak=True)
    assert dollo_s["Root"] is True
    assert dollo_s["Stem"] is True
    assert dollo_s["Mid"] is True
    assert dollo_s["Inner"] is True
    assert dollo_s_amb == []

    # 5. Same inheritance with unassessed (None) leaves (missing MSU in a sister):
    #    Out=True, S1=None, S2=False, (In1=None, In2=True)Inner, Sib=False
    tree_na = TreeNode.from_newick(
        "(Out,(S1,(S2,((In1,In2)Inner,Sib)Clade)Mid)Stem)Root;"
    )
    ls_na = {
        "Out": True,
        "S1": None,
        "S2": False,
        "In1": None,
        "In2": True,
        "Sib": False,
    }
    dollo_na, dollo_na_amb = _sankoff(tree_na, ls_na, dollo_tiebreak=True)
    assert dollo_na["Root"] is True
    assert dollo_na["Stem"] is True
    assert dollo_na["Mid"] is True
    assert dollo_na["Clade"] is True
    assert dollo_na["Inner"] is True
    assert dollo_na_amb == []

    # 6. Parent=True must NOT keep True on a child with NO True descendants
    #    (False + unassessed None), and must NOT override a strict non-tie.
    tree_none = TreeNode.from_newick("(Out1,(Out2,(N1,N2)EmptySub)Inner)Root;")
    ls_none = {"Out1": True, "Out2": True, "N1": False, "N2": None}
    dollo_none, _amb = _sankoff(tree_none, ls_none, dollo_tiebreak=True)
    assert dollo_none["Root"] is True
    assert dollo_none["Inner"] is True
    assert dollo_none["EmptySub"] is False

    # Strict non-tie: 3 losses (S1, S2, S3) vs 1 loss + 1 regain (cost 2 < 3)
    tree_deep = TreeNode.from_newick(
        "(Out,(S1,(S2,(S3,(In1,In2)Inner)D3)D2)D1)Root;"
    )
    ls_deep = {
        "Out": True,
        "S1": False,
        "S2": False,
        "S3": False,
        "In1": True,
        "In2": True,
    }
    dollo_deep, _amb = _sankoff(tree_deep, ls_deep, dollo_tiebreak=True)
    assert dollo_deep["D1"] is False  # strict parsimony (cost 2 < 3) preserved


def test_plot_karyotype_tree_renders_svg_and_png(tmp_path: Path):
    run_dir, ploidy_path = _make_synthetic_run(tmp_path)
    res = reconstruct_multigenome_karyotypes(
        run_dir, ploidy_path=ploidy_path, min_msu_columns=100, min_locus_msu_columns=50
    )
    svg_out = plot_karyotype_tree(
        res, tmp_path / "evo.svg", root_node="CladeAB", include_intermediates=True
    )
    png_out = plot_karyotype_tree(
        res, tmp_path / "evo.png", root_node="Root", include_intermediates=False
    )
    assert svg_out.is_file() and svg_out.stat().st_size > 1000
    assert png_out.is_file() and png_out.stat().st_size > 1000


def test_nested_interval_expansion_keeps_degree3_endpoint():
    """A degree-3 star M30~M02~{M21,M10} becomes M30-M02-M21-M02-M10 when
    M21 is the chain middle; a genuine triangle is not expanded."""
    from pancake.ancestral.nodes import _assemble_chromosomes

    adj = {
        frozenset(("M02", "M10")),
        frozenset(("M02", "M21")),
        frozenset(("M02", "M30")),
    }
    fams = {"M02", "M10", "M21", "M30"}
    cooccur = {
        frozenset(("M21", "M10")),
        frozenset(("M21", "M30")),
        frozenset(("M10", "M30")),  # same chromosome, never touching
    }
    adjacent = {
        frozenset(("M21", "M10")),
        frozenset(("M21", "M30")),
    }
    chains = _assemble_chromosomes(
        adj, fams, cooccurring_pairs=cooccur, adjacent_pairs=adjacent
    )
    assert chains == [["M10", "M02", "M21", "M02", "M30"]]

    # All three neighbours touch: this is a triangle, not a nested interval.
    # Do not duplicate the centre.
    triangle = adjacent | {frozenset(("M10", "M30"))}
    chains = _assemble_chromosomes(
        adj, fams, cooccurring_pairs=cooccur, adjacent_pairs=triangle
    )
    assert all(chain.count("M02") <= 1 for chain in chains)
    assert len(chains) >= 2

    # Without adjacency evidence the assembler keeps its old behaviour.
    chains = _assemble_chromosomes(adj, fams, cooccurring_pairs=cooccur)
    assert all(chain.count("M02") <= 1 for chain in chains)


def test_assemble_chromosomes_centromere_and_weight_resolve_degree3_bridge():
    """At a degree-3 bridge between two chromosomes (like ACBK M16~M18),
    centromere monocentric conservation + adjacency support prevent the
    arbitrary alphabetical walk from creating an acentric chromosome."""
    from pancake.ancestral.nodes import _assemble_chromosomes

    # True structure: chrA = [M09, M16, M24] (cen=M24), chrB = [M05, M18, M03] (cen=M05)
    # Cross-bridge M16~M18 creates degree-3 at M16 and M18.
    adjs = {
        frozenset(("M09", "M16")),
        frozenset(("M16", "M24")),
        frozenset(("M16", "M18")),
        frozenset(("M05", "M18")),
        frozenset(("M18", "M03")),
    }
    fams = {"M03", "M05", "M09", "M16", "M18", "M24"}
    # Without evidence: alphabetical picks M03->M18->M05? No, M05 < M16 so from M09->M16->M18
    # Let's force starting at M09 by making M09 telomere-capped or checking both orders:
    plain = _assemble_chromosomes(adjs, fams)
    guided = _assemble_chromosomes(
        adjs,
        fams,
        centromere_families={"M05", "M24"},
        telomere_families={"M09", "M03"},
        adjacency_weights={
            frozenset(("M09", "M16")): 5.0,
            frozenset(("M16", "M24")): 8.0,
            frozenset(("M16", "M18")): 6.0,
            frozenset(("M05", "M18")): 5.0,
            frozenset(("M18", "M03")): 9.0,
        },
    )
    assert len(guided) == 2
    guided_sets = {frozenset(c) for c in guided}
    assert guided_sets == {frozenset({"M09", "M16", "M24"}), frozenset({"M05", "M18", "M03"})}
    assert len(plain) >= 2


def test_multigenome_bridge_wires_sequence_evidence_and_rejects_mismatch(tmp_path: Path):
    run_dir, ploidy_path = _make_synthetic_run(tmp_path)
    panel_root = tmp_path / "panel"
    beds_dir = panel_root / "beds_main"
    ev_dir = tmp_path / "evidence"
    beds_dir.mkdir(parents=True)
    ev_dir.mkdir(parents=True)

    # Record panel root in atlas_meta.json
    meta_path = run_dir / "atlas_meta.json"
    meta = json.loads(meta_path.read_text(encoding="utf-8")) if meta_path.is_file() else {}
    meta["panel"] = str(panel_root)
    meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")

    # Build matching BED + evidence for DipA, DipB; incompatible length for Out
    for sp, chrs, mismatch in [
        ("DipA", ["chr1", "chr2"], False),
        ("DipB", ["chr1", "chr2"], False),
        ("Out", ["chr1", "chr2"], True),
    ]:
        bed_lines = ["chr\tgene_id\tstart\tend\tstrand\torder"]
        qc_lines = [
            "genome\tchr\tlength\tn_genes\tn_n_gaps\tn_n_bases\ttelomere_left\ttelomere_right\tcoordinate_system"
        ]
        cen_lines = [
            "evidence_id\tgenome\tchr\tstart\tend\tcoordinate_system\tmotif\tstrand\tlength\tn_units\tn_exact_units\tpurity\tread_support\tstatus\tsource"
        ]
        its_lines = list(cen_lines)
        for cid in chrs:
            for order in range(1, 301):
                s = order * 10_000
                e = s + 2_000
                bed_lines.append(f"{cid}\t{sp}_{cid}_g{order}\t{s}\t{e}\t+\t{order}")
            fa_len = 500_000 if mismatch else 3_100_000
            qc_lines.append(
                f"{sp}\t{cid}\t{fa_len}\t300\t0\t0\tpresent\tpresent\tbp"
            )
            cen_lines.append(
                f"c1\t{sp}\t{cid}\t1000000\t1050000\tbp\t{'ACGT'*40}\t+\t50000\t200\t100\t0.900\tunknown\tpresent\tde_novo_satellite"
            )
            its_lines.append(
                f"i1\t{sp}\t{cid}\t1500000\t1500200\tbp\tTTTAGGG\t+\t200\t28\t25\t0.893\tunknown\tpresent\tfasta_scan"
            )
        (beds_dir / f"{sp}.bed").write_text("\n".join(bed_lines) + "\n", encoding="utf-8")
        (ev_dir / f"{sp}.assembly_qc.tsv").write_text("\n".join(qc_lines) + "\n", encoding="utf-8")
        (ev_dir / f"{sp}.centromere_candidates.tsv").write_text("\n".join(cen_lines) + "\n", encoding="utf-8")
        (ev_dir / f"{sp}.its_candidates.tsv").write_text("\n".join(its_lines) + "\n", encoding="utf-8")

    res = reconstruct_multigenome_karyotypes(
        run_dir,
        ploidy_path=ploidy_path,
        evidence_dir=ev_dir,
        min_msu_columns=100,
        min_locus_msu_columns=50,
    )
    assert res.meta["sequence_evidence_input"] == "loaded"
    assert res.meta["centromere_evidence"] == "loaded"
    summary = res.meta["sequence_evidence_summary"]
    assert "DipA" in summary["compatible_genomes"]
    assert "DipB" in summary["compatible_genomes"]
    assert summary["skipped_genomes"].get("Out") == "assembly_mismatch"
    assert res.nodes["Out"].n_monocentric is None
    assert res.nodes["DipA"].n_monocentric is not None
    assert res.nodes["CladeAB"].n_monocentric is not None


def test_deferred_partial_assignment_prevents_full_seed_stealing_from_partial_seed(
    tmp_path: Path,
):
    """Partial seeds must be created before unambiguous partial assignment so
    a full seed cannot steal clade-specific families from a partial-seed MSU."""
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    tree = "((G1,G2)CladeA,(G3,(G4,G5)CladeB)CladeBC)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps(
            {
                "run_id": "defer01",
                "genomes": ["G1", "G2", "G3", "G4", "G5"],
                "parameters": {"tree_newick": tree},
            }
        ),
        encoding="utf-8",
    )
    fields = [
        "atom_id", "genome", "chromosome", "start_order", "end_order",
        "n_columns", "copy_slot_id", "unit_status",
    ]
    rows = []

    def add(aid, g, c, s, e, nc=200):
        rows.append(
            {
                "atom_id": aid, "genome": g, "chromosome": c,
                "start_order": str(s), "end_order": str(e),
                "n_columns": str(nc), "copy_slot_id": "single",
                "unit_status": "segment",
            }
        )

    # Full seed M_full: on c1 in G1,G2,G3,G4,G5
    for g in ("G1", "G2", "G3", "G4", "G5"):
        add("F1", g, "c1", 500, 700, 200)
        add("F2", g, "c1", 701, 900, 200)
    # Partial seed M_part (absent in G3): on c1 in G1,G2 (fused with M_full),
    # on c2 in G4,G5 (conflicts=2 >= 2 with M_full).
    for g, c in (("G1", "c1"), ("G2", "c1"), ("G4", "c2"), ("G5", "c2")):
        add("P1", g, c, 1, 150, 200)
        add("P2", g, c, 250, 400, 200)
    # CladeA-specific family sitting inside M_part's interval [151, 249] on c1
    for g in ("G1", "G2"):
        add("C1", g, "c1", 151, 249, 60)

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    res = reconstruct_multigenome_karyotypes(
        run_dir,
        min_msu_columns=100,
        min_locus_msu_columns=45,
        auto_exclude_sparse_refs=False,
        skeleton="msu",
    )
    assert res.meta["partial_seed_created"] == 1
    assert res.meta["n_msus"] == 2
    # C1 must NOT be stolen into M_full's strict atom_ids
    full_msu = next(m for m in res.msus if "F1" in m["atom_ids"])
    part_msu = next(m for m in res.msus if "P1" in m["atom_ids"])
    assert "C1" not in full_msu["atom_ids"]
    # On G1:c1, C1 is resolved to part_msu by flanking P1/P2 -> clean 2-block chr
    g1_c1 = next(c for c in res.nodes["G1"].chromosomes if c.chr_id == "c1")
    present_order = [b.msu_id for b in g1_c1.blocks if b.status == "present"]
    assert present_order == [part_msu["msu_id"], full_msu["msu_id"]]
    assert res.meta["spatial_contiguity"]["topological_interleave"]["extra_breaks"] == 0


def test_intrachrom_paralog_shadow_filter_cleans_fused_homeolog_arms(tmp_path: Path):
    """When two paleopolyploid homeologous arms fuse onto one chromosome,
    multi-copy paralog shadows on the opposite arm are removed without
    touching single-copy families or tandem duplicates."""
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    tree = "((G1,G2),(G3,G4))Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps(
            {
                "run_id": "intra01",
                "genomes": ["G1", "G2", "G3", "G4"],
                "parameters": {"tree_newick": tree},
            }
        ),
        encoding="utf-8",
    )
    fields = [
        "atom_id", "genome", "chromosome", "start_order", "end_order",
        "n_columns", "copy_slot_id", "unit_status",
    ]
    rows = []

    def add(aid, g, c, s, e, nc=100):
        rows.append(
            {
                "atom_id": aid, "genome": g, "chromosome": c,
                "start_order": str(s), "end_order": str(e),
                "n_columns": str(nc), "copy_slot_id": "single",
                "unit_status": "segment",
            }
        )

    # G1, G2, G3: Arm A on c1, Arm B on c2.  G4: fused c1 = [Arm A | Arm B].
    for g in ("G1", "G2", "G3"):
        add("A1", g, "c1", 1, 100, 120)
        add("A2", g, "c1", 200, 300, 120)
        add("B1", g, "c2", 1, 100, 120)
        add("B2", g, "c2", 200, 300, 120)
        # Multi-copy homeolog family H_A (primary on Arm A, paralog on Arm B)
        add("H_A", g, "c1", 110, 190, 90)
        add("H_A", g, "c2", 110, 190, 40)

    # G4 fused c1: Arm A [1..300], Arm B [500..800]; H_A appears on BOTH arms.
    add("A1", "G4", "c1", 1, 100, 120)
    add("H_A", "G4", "c1", 110, 190, 90)
    add("A2", "G4", "c1", 200, 300, 120)
    add("B1", "G4", "c1", 500, 600, 120)
    add("H_A", "G4", "c1", 610, 690, 40)  # intra-chr paralog shadow inside Arm B!
    add("B2", "G4", "c1", 700, 800, 120)

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    cleaned_p1 = reconstruct_multigenome_karyotypes(
        run_dir,
        min_msu_columns=100,
        min_locus_msu_columns=45,
        instance_level_reassignment=False,
        skeleton="msu",
    )
    g4_c1 = next(c for c in cleaned_p1.nodes["G4"].chromosomes if c.chr_id == "c1")
    present_ids = [b.msu_id for b in g4_c1.blocks if b.status == "present"]
    assert len(present_ids) == 2  # Clean [Arm A, Arm B], no A-B-A-B stripe!
    assert cleaned_p1.meta["leaf_block_filter"]["intrachrom_shadow_atoms_skipped"] >= 1
    assert cleaned_p1.meta["spatial_contiguity"]["topological_interleave"]["extra_breaks"] == 0

    # With instance-level re-binding enabled (default), the homeolog
    # shadow on Arm B re-binds cleanly onto Arm B while keeping 2 clean blocks.
    cleaned_p2 = reconstruct_multigenome_karyotypes(
        run_dir, min_msu_columns=100, min_locus_msu_columns=45, skeleton="msu"
    )
    g4_p2 = next(c for c in cleaned_p2.nodes["G4"].chromosomes if c.chr_id == "c1")
    assert len([b for b in g4_p2.blocks if b.status == "present"]) == 2
    assert cleaned_p2.meta["instance_reassignment"]["rebound_homeolog_shadows"] >= 1
    assert cleaned_p2.meta["spatial_contiguity"]["topological_interleave"]["extra_breaks"] == 0

    # Disabling the intra-chromosomal filter reproduces the A-B-A stripe.
    unfiltered = reconstruct_multigenome_karyotypes(
        run_dir,
        min_msu_columns=100,
        min_locus_msu_columns=45,
        filter_intrachrom_shadows=False,
        skeleton="msu",
    )
    g4_raw = next(c for c in unfiltered.nodes["G4"].chromosomes if c.chr_id == "c1")
    assert len([b for b in g4_raw.blocks if b.status == "present"]) == 4


def test_multicopy_spatial_reassignment_recovers_flipped_homeolog_with_flanks():
    """A multi-copy family whose primary copy flips in >=2 genomes but keeps a
    copy on M01 in every genome is recovered when flanked by M01, and stays
    unknown when sitting between two different MSUs."""
    from collections import Counter
    from pancake.ancestral.legacy.msu_blocks import (
        _spatially_reassign_partial_families,
    )

    refs = ["G1", "G2", "G3", "G4"]
    by_fam = {
        "A1": {g: Counter({"c1": 100}) for g in refs},
        "A2": {g: Counter({"c1": 100}) for g in refs},
        "B1": {g: Counter({"c2": 100}) for g in refs},
        # Flips primary to c2 in G3 and G4 (2 conflicts > max_mismatch=1),
        # yet still has a real copy on c1 in ALL 4 genomes!
        "MC_OK": {
            "G1": Counter({"c1": 40, "c2": 20}),
            "G2": Counter({"c1": 40, "c2": 20}),
            "G3": Counter({"c1": 20, "c2": 40}),
            "G4": Counter({"c1": 20, "c2": 40}),
        },
        # Same signature, but sits between M01 and M02 (ambiguous flank)
        "MC_AMBIG": {
            "G1": Counter({"c1": 40, "c2": 20}),
            "G2": Counter({"c1": 40, "c2": 20}),
            "G3": Counter({"c1": 20, "c2": 40}),
            "G4": Counter({"c1": 20, "c2": 40}),
        },
    }
    msu_sig = {
        "M01": {g: "c1" for g in refs},
        "M02": {g: "c2" for g in refs},
    }
    fam_to_msu = {"A1": "M01", "A2": "M01", "B1": "M02"}

    def row(aid, s, e, mid):
        return {
            "start": s, "end": e, "n_columns": 40, "msu_id": mid,
            "atom_id": aid, "copy_slot_id": "single",
            "parent_genome": "unknown", "unit_status": "segment",
        }

    by_locus_raw = {
        ("G1", "c1"): [
            row("A1", 1, 100, "M01"),
            row("MC_OK", 101, 140, "unknown"),
            row("A2", 141, 240, "M01"),
            row("MC_AMBIG", 241, 280, "unknown"),
        ],
        ("G2", "c1"): [
            row("A1", 1, 100, "M01"),
            row("MC_OK", 101, 140, "unknown"),
            row("A2", 141, 240, "M01"),
            row("MC_AMBIG", 241, 280, "unknown"),
            row("B1", 281, 380, "M02"),
        ],
    }
    resolved, stats = _spatially_reassign_partial_families(
        dict(fam_to_msu),
        by_fam,
        by_locus_raw,
        msu_sig,
        refs,
        {},
        min_locus_msu_fraction=0.25,
        min_locus_msu_columns=45,
        multicopy_consistent_candidates=True,
    )
    assert resolved["MC_OK"] == "M01"
    assert "MC_AMBIG" not in resolved
    assert stats["resolved_multicopy_flanks"] == 1


def test_sparse_ingroup_ref_excluded_and_three_layer_contiguity_reported(
    tmp_path: Path,
):
    """An ultra-sparse non-outgroup genome (<25% median columns) is excluded
    from signature ref_genomes while staying in the tree, and spatial_contiguity
    separates atom gaps from topological interleaving."""
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    tree = "((G1,G2),((G3,G4),Sparse))Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps(
            {
                "run_id": "sparse01",
                "genomes": ["G1", "G2", "G3", "G4", "Sparse"],
                "parameters": {"tree_newick": tree},
            }
        ),
        encoding="utf-8",
    )
    fields = [
        "atom_id", "genome", "chromosome", "start_order", "end_order",
        "n_columns", "copy_slot_id", "unit_status",
    ]
    rows = []
    # Two atoms of the same MSU separated by a 50-gene bare gap (1..100, 150..250)
    for g in ("G1", "G2", "G3", "G4"):
        rows.append(
            {
                "atom_id": "A1", "genome": g, "chromosome": "c1",
                "start_order": "1", "end_order": "100", "n_columns": "200",
                "copy_slot_id": "single", "unit_status": "segment",
            }
        )
        rows.append(
            {
                "atom_id": "A2", "genome": g, "chromosome": "c1",
                "start_order": "150", "end_order": "250", "n_columns": "200",
                "copy_slot_id": "single", "unit_status": "segment",
            }
        )
    # Ultra-sparse ingroup genome with only 15 columns (3.75% of 400)
    rows.append(
        {
            "atom_id": "A1", "genome": "Sparse", "chromosome": "c1",
            "start_order": "1", "end_order": "20", "n_columns": "15",
            "copy_slot_id": "single", "unit_status": "segment",
        }
    )
    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    res = reconstruct_multigenome_karyotypes(
        run_dir, min_msu_columns=100, min_locus_msu_columns=10, skeleton="msu"
    )
    sel = res.meta["ref_genome_selection"]
    assert sel["excluded_sparse_refs"] == ["Sparse"]
    assert "Sparse" not in res.meta["ref_genomes"]
    assert "Sparse" in res.nodes
    # Atom gap sees 4 multi-run instances (gap 100..150), while topological
    # interleave and block_with_unknown cleanly report 0 multi-run instances!
    sc = res.meta["spatial_contiguity"]
    assert sc["primary_metric"] == "topological_interleave"
    assert sc["atom_gap"]["multi_run_instances"] == 4
    assert sc["block_with_unknown"]["multi_run_instances"] == 0
    assert sc["topological_interleave"]["multi_run_instances"] == 0


def test_instance_level_binding_resolves_symmetric_multicopy_homeologs(tmp_path: Path):
    """A symmetric 2-copy WGD family tied between M01 and M02 at family level
    binds each copy to its own flanked homeolog arm at instance level."""
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    tree = "((G1,G2),(G3,G4))Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps(
            {
                "run_id": "sym_mc01",
                "genomes": ["G1", "G2", "G3", "G4"],
                "parameters": {"tree_newick": tree},
            }
        ),
        encoding="utf-8",
    )
    fields = [
        "atom_id", "genome", "chromosome", "start_order", "end_order",
        "n_columns", "copy_slot_id", "unit_status",
    ]
    rows = []

    def add(aid, g, c, s, e, nc=120):
        rows.append(
            {
                "atom_id": aid, "genome": g, "chromosome": c,
                "start_order": str(s), "end_order": str(e),
                "n_columns": str(nc), "copy_slot_id": "single",
                "unit_status": "segment",
            }
        )

    for g in ("G1", "G2", "G3", "G4"):
        add("A1", g, "c1", 1, 100, 150)
        add("A2", g, "c1", 200, 300, 150)
        add("B1", g, "c2", 1, 100, 150)
        add("B2", g, "c2", 200, 300, 150)
    # Symmetric 2-copy family H_SYM: total ref weight 80 < min_msu_columns=100,
    # primary on c1 in G1,G2 and c2 in G3,G4 -> conflicts=2 with both M01 & M02,
    # and exact flank tie across c1/c2 at family level!
    for g, c1_col, c2_col in (
        ("G1", 20, 10), ("G2", 20, 10), ("G3", 10, 20), ("G4", 10, 20)
    ):
        add("H_SYM", g, "c1", 120, 180, c1_col)
        add("H_SYM", g, "c2", 120, 180, c2_col)

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    res_p1 = reconstruct_multigenome_karyotypes(
        run_dir,
        min_msu_columns=100,
        min_locus_msu_columns=45,
        instance_level_reassignment=False,
        skeleton="msu",
    )
    assert res_p1.meta["leaf_block_filter"]["unknown_blocks"] == 8

    res_p2 = reconstruct_multigenome_karyotypes(
        run_dir,
        min_msu_columns=100,
        min_locus_msu_columns=45,
        instance_level_reassignment=True,
        skeleton="msu",
    )
    assert res_p2.meta["leaf_block_filter"]["unknown_blocks"] == 0
    assert res_p2.meta["instance_reassignment"]["resolved_instance_homeolog"] == 8
    # Strict tree inference stays untouched (display-layer separation §0.5)
    assert res_p2.meta["n_mapped_families"] == res_p1.meta["n_mapped_families"]


def test_instance_level_single_shift_conserved_vs_shifted_and_unknown_reasons(
    tmp_path: Path,
):
    """Conserved copies of a small 1-genome shifted family bind to their
    flanking MSU while the 1 shifted genome stays honest ``unknown`` with
    ``unknown_reason='lineage_shifted_small'``; private & boundary atoms get
    explicit reasons."""
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    tree = "((G1,G2),(G3,G4))Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps(
            {
                "run_id": "shift01",
                "genomes": ["G1", "G2", "G3", "G4"],
                "parameters": {"tree_newick": tree},
            }
        ),
        encoding="utf-8",
    )
    fields = [
        "atom_id", "genome", "chromosome", "start_order", "end_order",
        "n_columns", "copy_slot_id", "unit_status",
    ]
    rows = []

    def add(aid, g, c, s, e, nc=120):
        rows.append(
            {
                "atom_id": aid, "genome": g, "chromosome": c,
                "start_order": str(s), "end_order": str(e),
                "n_columns": str(nc), "copy_slot_id": "single",
                "unit_status": "segment",
            }
        )

    for g in ("G1", "G2", "G3", "G4"):
        add("A1", g, "c1", 1, 100, 150)
        add("A2", g, "c1", 200, 300, 150)
        add("B1", g, "c2", 1, 100, 150)
        add("B2", g, "c2", 200, 300, 150)
    # Small 1-genome shifted family: inside M01 on G1,G2,G3; shifted to c2 on G4
    for g in ("G1", "G2", "G3"):
        add("SH1", g, "c1", 120, 160, 20)
    add("SH1", "G4", "c2", 120, 160, 20)
    # Lineage-private family present only in G1 on an unmapped scaffold c3
    add("PRIV1", "G1", "c3", 1, 30, 15)

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    res = reconstruct_multigenome_karyotypes(
        run_dir, min_msu_columns=100, min_locus_msu_columns=45, skeleton="msu"
    )
    # G1, G2, G3 c1 copies of SH1 are cleanly bound to M01 (0 unknown on c1)
    for g in ("G1", "G2", "G3"):
        c1 = next(c for c in res.nodes[g].chromosomes if c.chr_id == "c1")
        assert all(b.status == "present" for b in c1.blocks)
        assert all(b.unknown_reason == "not_applicable" for b in c1.blocks)
    # G4 c2 carries the honest shifted unknown block
    g4_c2 = next(c for c in res.nodes["G4"].chromosomes if c.chr_id == "c2")
    g4_unks = [b for b in g4_c2.blocks if b.status == "unknown"]
    assert len(g4_unks) == 1
    assert g4_unks[0].unknown_reason == "lineage_shifted_small"
    # G1 c3 carries the honest lineage_private unknown block
    g1_c3 = next(c for c in res.nodes["G1"].chromosomes if c.chr_id == "c3")
    g1_unks = [b for b in g1_c3.blocks if b.status == "unknown"]
    assert len(g1_unks) == 1
    assert g1_unks[0].unknown_reason == "lineage_private"
    assert res.meta["instance_reassignment"]["resolved_instance_single_shift"] == 3
    assert res.meta["unknown_breakdown"]["blocks_by_reason"] == {
        "lineage_private": 1,
        "lineage_shifted_small": 1,
    }


def test_instance_level_rebinds_homeolog_shadow_onto_partner_arm(tmp_path: Path):
    """A skipped WGD paralog shadow sitting strictly inside its verified
    homeolog partner arm re-binds to that arm instead of leaving a bare gap."""
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    tree = "((G1,G2),(G3,G4))Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps(
            {
                "run_id": "rebind01",
                "genomes": ["G1", "G2", "G3", "G4"],
                "parameters": {"tree_newick": tree},
            }
        ),
        encoding="utf-8",
    )
    fields = [
        "atom_id", "genome", "chromosome", "start_order", "end_order",
        "n_columns", "copy_slot_id", "unit_status",
    ]
    rows = []

    def add(aid, g, c, s, e, nc=120):
        rows.append(
            {
                "atom_id": aid, "genome": g, "chromosome": c,
                "start_order": str(s), "end_order": str(e),
                "n_columns": str(nc), "copy_slot_id": "single",
                "unit_status": "segment",
            }
        )

    for g in ("G1", "G2", "G3", "G4"):
        add("A1", g, "c1", 1, 100, 150)
        add("A2", g, "c1", 200, 300, 150)
        add("B1", g, "c2", 1, 100, 150)
        add("B2", g, "c2", 200, 300, 150)
        # H_A primary on c1 (M01), verified homeolog shadow inside c2 (M02)
        add("H_A", g, "c1", 110, 190, 90)
        add("H_A", g, "c2", 110, 190, 40)

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    res_no = reconstruct_multigenome_karyotypes(
        run_dir,
        min_msu_columns=100,
        min_locus_msu_columns=45,
        instance_level_reassignment=False,
        skeleton="msu",
    )
    res_yes = reconstruct_multigenome_karyotypes(
        run_dir,
        min_msu_columns=100,
        min_locus_msu_columns=45,
        instance_level_reassignment=True,
        skeleton="msu",
    )
    assert res_yes.meta["instance_reassignment"]["rebound_homeolog_shadows"] == 4
    assert (
        res_yes.meta["leaf_block_filter"]["valid_atoms"]
        == res_no.meta["leaf_block_filter"]["valid_atoms"] + 4
    )
    assert res_yes.meta["leaf_block_filter"]["shadow_atoms_skipped"] == 0
    assert res_yes.meta["spatial_contiguity"]["topological_interleave"]["extra_breaks"] == 0


def test_opt_in_single_copy_partial_seed_recovers_large_shift_without_ghosts(
    tmp_path: Path,
):
    """Opt-in ``allow_single_copy_partial_seeds=True`` promotes a large
    single-copy 1-genome translocation missing one genome into an MSU, while
    still rejecting a multi-copy paralog flip."""
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    tree = "((G1,G2),(G3,(G4,G5)))Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps(
            {
                "run_id": "sc_seed01",
                "genomes": ["G1", "G2", "G3", "G4", "G5"],
                "parameters": {"tree_newick": tree},
            }
        ),
        encoding="utf-8",
    )
    fields = [
        "atom_id", "genome", "chromosome", "start_order", "end_order",
        "n_columns", "copy_slot_id", "unit_status",
    ]
    rows = []

    def add(aid, g, c, s, e, nc=200):
        rows.append(
            {
                "atom_id": aid, "genome": g, "chromosome": c,
                "start_order": str(s), "end_order": str(e),
                "n_columns": str(nc), "copy_slot_id": "single",
                "unit_status": "segment",
            }
        )

    for g in ("G1", "G2", "G3", "G4", "G5"):
        add("A1", g, "c1", 1, 100, 200)
        add("A2", g, "c1", 101, 200, 200)
    # Single-copy 1-genome shift (G4 moved c1 -> c2), absent in G5
    for g, c in (("G1", "c1"), ("G2", "c1"), ("G3", "c1"), ("G4", "c2")):
        add("T1", g, c, 210, 300, 120)
        add("T2", g, c, 310, 400, 120)

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    default_res = reconstruct_multigenome_karyotypes(
        run_dir,
        min_msu_columns=100,
        min_locus_msu_columns=45,
        auto_exclude_sparse_refs=False,
        skeleton="msu",
    )
    assert default_res.meta["single_copy_partial_seed_created"] == 0
    assert default_res.meta["n_msus"] == 1

    opt_in = reconstruct_multigenome_karyotypes(
        run_dir,
        min_msu_columns=100,
        min_locus_msu_columns=45,
        auto_exclude_sparse_refs=False,
        allow_single_copy_partial_seeds=True,
        skeleton="msu",
    )
    assert opt_in.meta["single_copy_partial_seed_created"] == 1
    assert opt_in.meta["n_msus"] == 2


def test_spatial_msu_split_linearizes_conserved_ncf_and_ignores_single_genome_inversion(
    tmp_path: Path,
):
    """A conserved nested insertion (A_L - B - A_R across genomes, even with
    reversed chromosome orientation) splits A into two linear sub-MSUs, while
    a single-genome inversion (C - D -> C1 - D - C2 in 1 genome) is NOT split."""
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    tree = "((G1,G2),(G3,G4))Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps(
            {
                "run_id": "split01",
                "genomes": ["G1", "G2", "G3", "G4"],
                "parameters": {"tree_newick": tree},
            }
        ),
        encoding="utf-8",
    )
    fields = [
        "atom_id", "genome", "chromosome", "start_order", "end_order",
        "n_columns", "copy_slot_id", "unit_status",
    ]
    rows = []

    def add(aid, g, c, s, e, nc=100):
        rows.append(
            {
                "atom_id": aid, "genome": g, "chromosome": c,
                "start_order": str(s), "end_order": str(e),
                "n_columns": str(nc), "copy_slot_id": "single",
                "unit_status": "segment",
            }
        )

    # Chr1: conserved NCF A_L(A1,A2) - B(B1,B2) - A_R(A3,A4) in G1,G2,G3
    # (G2 reversed!), while G4 keeps B on a separate chr3 (justifying B's own signature).
    for g, rev in (("G1", False), ("G2", True), ("G3", False)):
        seq = [
            ("A1", 1, 80), ("A2", 81, 160),
            ("B1", 161, 240), ("B2", 241, 320),
            ("A3", 321, 400), ("A4", 401, 480),
        ]
        if rev:
            seq = [(aid, 500 - e, 500 - s) for aid, s, e in reversed(seq)]
        for aid, s, e in seq:
            add(aid, g, "c1", s, e, 80)
    # G4: A1,A2,A3,A4 contiguous on c1; B1,B2 on c3
    add("A1", "G4", "c1", 1, 80, 80)
    add("A2", "G4", "c1", 81, 160, 80)
    add("A3", "G4", "c1", 161, 240, 80)
    add("A4", "G4", "c1", 241, 320, 80)
    add("B1", "G4", "c3", 1, 80, 80)
    add("B2", "G4", "c3", 81, 160, 80)

    # Chr2: C(C1,C2) and D(D1) are adjacent in G1,G2,G3 (D on c4 in G4),
    # with a single-genome inversion C1 - D1 - C2 ONLY in G1.
    add("C1", "G1", "c2", 1, 80, 80)
    add("D1", "G1", "c2", 81, 160, 80)
    add("C2", "G1", "c2", 161, 240, 80)
    for g in ("G2", "G3"):
        add("C1", g, "c2", 1, 80, 80)
        add("C2", g, "c2", 81, 160, 80)
        add("D1", g, "c2", 161, 240, 80)
    add("C1", "G4", "c2", 1, 80, 80)
    add("C2", "G4", "c2", 81, 160, 80)
    add("D1", "G4", "c4", 1, 80, 80)

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    no_split = reconstruct_multigenome_karyotypes(
        run_dir,
        min_msu_columns=100,
        min_locus_msu_columns=45,
        split_interleaved_msus=False,
        skeleton="msu",
    )
    assert no_split.meta["spatial_msu_splits_count"] == 0
    assert no_split.meta["n_msus"] == 4
    # 3 A-B-A breaks on c1 (G1,G2,G3) + 1 C-D-C break on G1:c2 = 4 breaks
    assert no_split.meta["spatial_contiguity"]["topological_interleave"]["extra_breaks"] == 4

    with_split = reconstruct_multigenome_karyotypes(
        run_dir,
        min_msu_columns=100,
        min_locus_msu_columns=45,
        split_interleaved_msus=True,
        skeleton="msu",
    )
    # Only A splits (into A_L and A_R); single-genome C-D-C stays unsplit!
    assert with_split.meta["spatial_msu_splits_count"] == 1
    assert with_split.meta["n_msus"] == 5
    # Only the 1 genuine single-genome C-D-C break on G1:c2 remains!
    assert with_split.meta["spatial_contiguity"]["topological_interleave"]["extra_breaks"] == 1

    # Catalog portability: writing and reloading the split catalog reproduces
    # the exact split sub-MSUs on a subpanel view.
    cat_dir = tmp_path / "catalog"
    write_multigenome_ancestral(with_split, cat_dir)
    view = reconstruct_multigenome_karyotypes(
        run_dir,
        tree_newick="(G1,G2)Clade12;",
        panel_leaves=["G1", "G2"],
        catalog_dir=cat_dir,
        min_msu_columns=100,
        min_locus_msu_columns=45,
        skeleton="msu",
    )
    assert len(view.msus) == 5
    g2_c1 = next(c for c in view.nodes["G2"].chromosomes if c.chr_id == "c1")
    present_msus = [b.msu_id for b in g2_c1.blocks if b.status == "present"]
    assert len(present_msus) == 3 and len(set(present_msus)) == 3


def test_inherit_neighbour_colors_reaches_fixed_point_independent_of_msu_id_order():
    """An uncoloured MSU whose ID sorts earlier than its uncoloured bridge
    neighbour (e.g. M05 -> M17 -> M01) must still inherit via multi-wave
    fixed-point propagation, while truly disconnected MSUs stay unknown."""
    from pancake.ancestral.multigenome_bridge import _inherit_neighbour_colors

    msu_to_key = {"M20": "A01"}
    msu_signatures = {
        "M05": {"G1": "c1"},
        "M17": {"G1": "c1"},
        "M20": {"G1": "c1"},
        "M99": {"G1": "c2"},
    }
    leaf_compositions = {
        "G1": {
            "c1": ["M05", "M17", "M20"],  # M05 < M17 < M20 alphabetically
            "c2": ["M99"],  # disconnected island
        }
    }
    _inherit_neighbour_colors(msu_to_key, msu_signatures, leaf_compositions)
    assert msu_to_key["M17"] == "A01"
    assert msu_to_key["M05"] == "A01"  # Wave 2 inherits from M17 regardless of ID order
    assert "M99" not in msu_to_key  # Disconnected MSU stays honest unknown


def test_multicopy_triple_guard_blocks_cross_lineage_terminal_chimera():
    """A 2-copy terminal marker (e.g. M29 on Chr4 and Chr5) must not bridge two
    separate chromosomes even when their adjacent markers co-occur on one
    chromosome in a different lineage without forming the triple (M08, M29, M07)."""
    from pancake.ancestral.nodes import reconstruct_nodes

    tree = "(Out,((A1,A2)CladeA,(B1,B2)CladeB)Ingroup)Root;"
    composition = {
        "Out:c1": ["M07", "M29"],
        "Out:c2": ["M08", "M29"],
        "A1:c1": ["M07", "M29"],
        "A1:c2": ["M08", "M29"],
        "A2:c1": ["M07", "M29"],
        "A2:c2": ["M08", "M29"],
        # Unrelated lineage fuses M07 and M08 next to each other (not flanking M29)
        "B1:c1": ["M07", "M08", "M29"],
        "B1:c2": ["M09", "M29"],
        "B2:c1": ["M07", "M29"],
        "B2:c2": ["M08", "M29"],
    }
    res = reconstruct_nodes(tree, composition=composition)
    clade_a_chrs = sorted(sorted(c) for c in res.nodes["CladeA"].chromosomes)
    assert clade_a_chrs == [["M07", "M29"], ["M08", "M29"]], clade_a_chrs


def test_positive_only_outgroup_polarizes_without_shattering_conserved_ingroup():
    """A distant/WGD basal outgroup in ``positive_only_leaves`` polarizes an
    ingroup conflict when it retains the ancestral adjacency (green check),
    never shatters conserved ingroup adjacencies or hides >=2-subtree Dollo
    support when absent, and still never closes a 1-clade binary tie."""
    from pancake.ancestral.nodes import reconstruct_nodes

    tree = "(Out,(Sub1,(Sub2a,(Sub2b,Sub2c)Deep)Mid)Ingroup)Root;"
    composition = {
        # Out retains A~B (green check), lacks conserved C~D and lacks E~F
        "Out:c1": ["A", "B"],
        "Out:c2": ["C"],
        "Out:c3": ["D"],
        "Out:c4": ["E"],
        "Out:c5": ["F"],
        # Sub1: has A~B, C~D, E~F, and private X~Y
        "Sub1:c1": ["A", "B"],
        "Sub1:c2": ["C", "D"],
        "Sub1:c3": ["E", "F"],
        "Sub1:c4": ["X", "Y"],
        # Sub2a: rearranged A~X (loses A~B), keeps C~D, loses E~F
        "Sub2a:c1": ["A"],
        "Sub2a:c2": ["B"],
        "Sub2a:c3": ["C", "D"],
        "Sub2a:c4": ["E"],
        "Sub2a:c5": ["F"],
        "Sub2a:c6": ["X"],
        "Sub2a:c7": ["Y"],
        # Sub2b & Sub2c: keep C~D and E~F (so E~F is in Sub1 + Deep -> Dollo >=2 subtrees),
        # lack A~B and lack X~Y
        "Sub2b:c1": ["A"],
        "Sub2b:c2": ["B"],
        "Sub2b:c3": ["C", "D"],
        "Sub2b:c4": ["E", "F"],
        "Sub2b:c5": ["X"],
        "Sub2b:c6": ["Y"],
        "Sub2c:c1": ["A"],
        "Sub2c:c2": ["B"],
        "Sub2c:c3": ["C", "D"],
        "Sub2c:c4": ["E", "F"],
        "Sub2c:c5": ["X"],
        "Sub2c:c6": ["Y"],
    }
    res = reconstruct_nodes(
        tree,
        composition=composition,
        positive_only_leaves={"Out"},
    )
    # 1) Green check in Out polarizes A~B at Root and Ingroup
    assert frozenset(("A", "B")) in res.nodes["Root"].adjacencies
    assert frozenset(("A", "B")) in res.nodes["Ingroup"].adjacencies
    # 2) Conserved C~D is NOT shattered by Out lacking it (no fake Root->Ingroup fusion)
    assert frozenset(("C", "D")) in res.nodes["Root"].adjacencies
    assert frozenset(("C", "D")) in res.nodes["Ingroup"].adjacencies
    # 3) Dollo >=2-subtree E~F (Sub1 + Deep) is NOT hidden by unassessed Out
    assert frozenset(("E", "F")) in res.nodes["Ingroup"].adjacencies
    # 4) 1-clade tie X~Y (only in Sub1) stays conservative absent
    assert frozenset(("X", "Y")) not in res.nodes["Ingroup"].adjacencies
    assert frozenset(("X", "Y")) not in res.nodes["Root"].adjacencies


def test_coupled_rct_tiebreak_closes_partner_half_only_on_strict_direct_child_split():
    """When one half (A~B) of a 2-break RCT {A~B, C~D} <-> {A~C, B~D} is
    polarized ancestral by an outgroup while C~D is unassessed in the outgroup,
    coupled 2-break resolution closes C~D at the split node; an unpolarized
    binary root without a 3rd branch stays open."""
    from pancake.ancestral.nodes import reconstruct_nodes

    # Polarized by Out retaining A~B (but missing C, D -> C~D tied at Ingroup)
    tree = "(Out,(AncChild,DerChild)Ingroup)Root;"
    composition = {
        "Out:c1": ["A", "B"],
        "AncChild:c1": ["A", "B"],
        "AncChild:c2": ["C", "D"],
        "DerChild:c1": ["A", "C"],
        "DerChild:c2": ["B", "D"],
    }
    res = reconstruct_nodes(
        tree,
        composition=composition,
        positive_only_leaves={"Out"},
        coupled_rct_tiebreak=True,
    )
    assert frozenset(("A", "B")) in res.nodes["Ingroup"].adjacencies
    assert frozenset(("C", "D")) in res.nodes["Ingroup"].adjacencies
    assert len(res.coupled_rct_resolutions) == 1
    assert res.coupled_rct_resolutions[0]["node"] == "Ingroup"
    assert res.coupled_rct_resolutions[0]["resolved_pair"] == ["C", "D"]

    # Unpolarized binary root (no Out): neither pair is polarized, must NOT close
    bin_tree = "(AncChild,DerChild)Root;"
    bin_comp = {k: v for k, v in composition.items() if not k.startswith("Out:")}
    res_bin = reconstruct_nodes(
        bin_tree,
        composition=bin_comp,
        coupled_rct_tiebreak=True,
    )
    assert res_bin.coupled_rct_resolutions == []
    assert res_bin.nodes["Root"].adjacencies == set()


def test_directed_dollo_per_node_mutual_exclusion_and_path_bridging():
    """Pass-2a resolves per-node free Dollo ties without alphabetical bias and Pass-2b
    bridges ancestor-to-descendant Dollo paths without fabricating origins above True nodes."""
    from pancake.ancestral.nodes import canonical_directed_adjacency, reconstruct_directed_nodes

    # 1. Strict Dollo path bridging: join A:t~B:h is True at Anc1 (via Out1 + G1) and
    #    True at LeafD1/LeafD2 (clade D), while lost in two rearranged intermediates (X, Y).
    #    Pass-2b bridges Mid so A:t~B:h is not lost and identically re-invented.
    tree = "(Out1,(G1,(X,(Y,(D1,D2)D)Mid)Inner)Anc1)Root;"
    j_ab = canonical_directed_adjacency(("A", "t"), ("B", "h"))
    fams = {g: {"A", "B", "C"} for g in ("Out1", "G1", "X", "Y", "D1", "D2")}
    adjs = {
        "Out1": {j_ab},
        "G1": {j_ab},
        "X": set(),
        "Y": set(),
        "D1": {j_ab},
        "D2": {j_ab},
    }
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=adjs,
        leaf_families=fams,
        dollo_tiebreak=True,
    )
    assert j_ab in res.nodes["Anc1"].directed_adjacencies
    assert j_ab in res.nodes["Inner"].directed_adjacencies
    assert j_ab in res.nodes["Mid"].directed_adjacencies

    # 2. Mutual-exclusion guard: two competing Dollo candidates on A:t at an ancestor
    #    must both remain open rather than choosing by block-ID alphabetical order.
    tree2 = "(Out,((L1,L2)C1,(R1,R2)C2)Crown)Root;"
    j_ab2 = canonical_directed_adjacency(("A", "t"), ("B", "h"))
    j_ac2 = canonical_directed_adjacency(("A", "t"), ("C", "h"))
    fams2 = {g: {"A", "B", "C"} for g in ("Out", "L1", "L2", "R1", "R2")}
    adjs2 = {
        "Out": set(),
        "L1": {j_ab2},
        "L2": {j_ac2},
        "R1": {j_ab2},
        "R2": {j_ac2},
    }
    res2 = reconstruct_directed_nodes(
        tree2,
        leaf_directed_adjacencies=adjs2,
        leaf_families=fams2,
        dollo_tiebreak=True,
    )
    assert j_ab2 not in res2.nodes["Crown"].directed_adjacencies
    assert j_ac2 not in res2.nodes["Crown"].directed_adjacencies


def test_directed_coupled_rct_local_tie_below_false_parent():
    """Locally tied 2-break partner closes at an internal split even when parent is False."""
    from pancake.ancestral.nodes import canonical_directed_adjacency, reconstruct_directed_nodes

    tree = "(Out,(Sis,((A1,A2)Anc,(D1,D2)Der)Split)Inner)Root;"
    j_ab = canonical_directed_adjacency(("A", "t"), ("B", "h"))
    j_cd = canonical_directed_adjacency(("C", "t"), ("D", "h"))
    j_ac = canonical_directed_adjacency(("A", "t"), ("C", "t"))
    j_bd = canonical_directed_adjacency(("B", "h"), ("D", "h"))
    fams = {g: {"A", "B", "C", "D"} for g in ("Out", "Sis", "A1", "A2", "D1", "D2")}
    # Out and Sis carry A:t~B:h (polarizing A~B=True at Split) but do NOT have C:t~D:h
    # (so Inner=False, Split is locally tied on C:t~D:h between Anc and Der).
    adjs = {
        "Out": {j_ab},
        "Sis": {j_ab},
        "A1": {j_ab, j_cd},
        "A2": {j_ab, j_cd},
        "D1": {j_ac, j_bd},
        "D2": {j_ac, j_bd},
    }
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=adjs,
        leaf_families=fams,
        coupled_rct_tiebreak=True,
    )
    assert j_ab in res.nodes["Split"].directed_adjacencies
    assert j_cd in res.nodes["Split"].directed_adjacencies
    assert any(r["node"] == "Split" for r in res.coupled_rct_resolutions)


def test_classify_coupled_branch_events_groups_rct_inversion_and_eej():
    from pancake.ancestral.multigenome_bridge import _classify_coupled_branch_events

    parent_chrs = [
        ["A", "B"],
        ["C", "D"],
        ["E", "F", "G", "H"],
        ["I"],
        ["J"],
    ]
    fissions = [("A", "B"), ("C", "D"), ("E", "F"), ("G", "H")]
    fusions = [("A", "C"), ("B", "D"), ("E", "G"), ("F", "H"), ("I", "J")]
    coupled, label = _classify_coupled_branch_events(parent_chrs, fissions, fusions)
    kinds = sorted(ev["kind"] for ev in coupled)
    assert kinds == ["eej", "inversion_2break", "rct"]
    assert label == "1 RCT · 1 INV · 1 EEJ"


def test_legacy_msu_large_n_guard_emits_warning_and_audit_flag(tmp_path: Path, caplog):
    """legacy_msu emits a structured UserWarning + audit flag on N>=15 panels recommending contiguous."""
    import warnings
    from pancake.ancestral.multigenome_bridge import (
        LEGACY_MSU_LARGE_N_THRESHOLD,
        reconstruct_multigenome_karyotypes,
    )

    def _make_panel(name: str, n_genomes: int) -> Path:
        run_dir = tmp_path / name
        (run_dir / "adjacency_plain").mkdir(parents=True)
        leaves = [f"G{i:02d}" for i in range(1, n_genomes + 1)]
        mid = len(leaves) // 2
        tree = f"(({','.join(leaves[:mid])})C1,({','.join(leaves[mid:])})C2)Root;"
        (run_dir / "run_manifest.json").write_text(
            json.dumps({"run_id": name, "parameters": {"tree_newick": tree}}),
            encoding="utf-8",
        )
        fields = [
            "atom_id", "genome", "chromosome", "start_order", "end_order",
            "n_columns", "orientation", "unit_status",
        ]
        rows = []
        for g in leaves:
            rows.append({
                "atom_id": "A1", "genome": g, "chromosome": "c1",
                "start_order": 1, "end_order": 100, "n_columns": 100,
                "orientation": "+", "unit_status": "segment",
            })
            rows.append({
                "atom_id": "A2", "genome": g, "chromosome": "c2",
                "start_order": 1, "end_order": 100, "n_columns": 100,
                "orientation": "+", "unit_status": "segment",
            })
        with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
            w.writeheader()
            w.writerows(rows)
        return run_dir

    assert LEGACY_MSU_LARGE_N_THRESHOLD == 15

    # Small panel (N=6 < 15): status="ok", no warning emitted
    small_dir = _make_panel("small_6", 6)
    with warnings.catch_warnings(record=True) as w_small:
        warnings.simplefilter("always")
        res_small = reconstruct_multigenome_karyotypes(
            small_dir, skeleton="msu", min_msu_columns=80, min_locus_msu_columns=30,
        )
    assert not [w for w in w_small if "legacy_msu_large_n_warning" in str(w.message)]
    guard_small = res_small.meta["legacy_msu_large_n_guard"]
    assert guard_small["triggered"] is False
    assert guard_small["status"] == "ok"
    assert guard_small["n_genomes"] == 6
    assert guard_small["threshold"] == 15
    assert guard_small["recommended_route"] == "contiguous"
    assert res_small.meta["warnings"] == []

    # Large panel (N=15 >= 15): emits UserWarning + logger warning + structured audit flag
    large_dir = _make_panel("large_15", 15)
    caplog.clear()
    with warnings.catch_warnings(record=True) as w_large:
        warnings.simplefilter("always")
        res_large = reconstruct_multigenome_karyotypes(
            large_dir, skeleton="msu", min_msu_columns=80, min_locus_msu_columns=30,
        )
    matched = [w for w in w_large if "legacy_msu_large_n_warning" in str(w.message)]
    assert len(matched) == 1
    assert issubclass(matched[0].category, UserWarning)
    assert "contiguous" in str(matched[0].message)
    assert any("legacy_msu_large_n_warning" in rec.message for rec in caplog.records)
    guard_large = res_large.meta["legacy_msu_large_n_guard"]
    assert guard_large["triggered"] is True
    assert guard_large["status"] == "warning_large_panel"
    assert guard_large["n_genomes"] == 15
    assert guard_large["threshold"] == 15
    assert guard_large["recommended_route"] == "contiguous"
    assert len(res_large.meta["warnings"]) == 1

