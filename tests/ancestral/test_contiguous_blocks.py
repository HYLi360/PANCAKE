#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Tests for contiguous directed macro-block condensation and reconstruction."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from pancake.ancestral import (
    KaryotypeConfig,
    condense_contiguous_blocks,
    reconstruct_contiguous_karyotypes,
    reconstruct_multigenome_karyotypes,
    write_multigenome_ancestral,
)
from pancake.ancestral.contiguous import _weighted_kendall_orientation
from pancake.ancestral.nodes import canonical_directed_adjacency
from pancake.sim.tree import TreeNode


def test_weighted_kendall_orientation_ignores_internal_micro_inversion():
    """Macroscopic descending order returns '-' even when one small internal atom is flipped."""
    rank = {"a1": 0, "a2": 1, "a3": 2, "a4": 3}
    ref_ori = {"a1": "+", "a2": "+", "a3": "+", "a4": "+"}
    # Leaf carries a4, a3, a1, a2 (macroscopically reversed, with a small local flip a1-a2).
    rows = [
        {"atom_id": "a4", "n_columns": 40, "orientation": "-"},
        {"atom_id": "a3", "n_columns": 40, "orientation": "-"},
        {"atom_id": "a1", "n_columns": 10, "orientation": "+"},
        {"atom_id": "a2", "n_columns": 10, "orientation": "+"},
    ]
    assert _weighted_kendall_orientation(rows, rank, ref_ori) == "-"


def test_contiguous_reconstruction_end_to_end_and_bridge_dispatch(tmp_path: Path):
    """excludes basal outgroup from alphabet, preserves orientation, and exports cleanly."""
    run_dir = tmp_path / "mg_s3"
    (run_dir / "adjacency_plain").mkdir(parents=True)
    tree = "((G1:1,(G2:1,G3:1)Clade23:1)Crown:1,Out:1)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "test_s3", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    fields = ["atom_id", "genome", "chromosome", "start_order", "end_order", "n_columns", "orientation", "unit_status"]
    rows = []

    def add(aid, g, c, s, e, nc, ori="+"):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": s, "end_order": e, "n_columns": nc,
            "orientation": ori, "unit_status": "segment",
        })

    # Two macro-blocks: B01 (A1,A2) and B02 (B1,B2).
    # G1 has B01 on c1 and B02 on c2 (fission); G2 and G3 share +B01 -- +B02 on c1
    # (G3 has whole-chromosome reverse orientation -B02 -- -B01 with an internal micro-inversion in B01).
    add("A1", "G1", "c1", 1, 50, 50, "+")
    add("A2", "G1", "c1", 51, 100, 50, "+")
    add("B1", "G1", "c2", 1, 50, 50, "+")
    add("B2", "G1", "c2", 51, 100, 50, "+")
    add("A1", "G2", "c1", 1, 50, 50, "+")
    add("A2", "G2", "c1", 51, 100, 50, "+")
    add("B1", "G2", "c1", 101, 150, 50, "+")
    add("B2", "G2", "c1", 151, 200, 50, "+")
    # G3 is reversed (-B02 followed by -B01) with a small internal micro-inversion in B01
    add("B2", "G3", "c1", 1, 50, 50, "-")
    add("B1", "G3", "c1", 51, 100, 50, "-")
    add("A2", "G3", "c1", 101, 150, 50, "-")
    add("A1", "G3", "c1", 151, 200, 50, "+")  # micro-inversion inside B01!
    # Outgroup has B01 and B02 on separate chromosomes
    add("A1", "Out", "o1", 1, 50, 50, "+")
    add("A2", "Out", "o1", 51, 100, 50, "+")
    add("B1", "Out", "o2", 1, 50, 50, "+")
    add("B2", "Out", "o2", 51, 100, 50, "+")

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    res = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30),
    )
    assert res.meta["skeleton_mode"] == "contiguous"
    assert res.meta["ref_genomes"] == ["G1", "G2", "G3"]  # Out excluded from alphabet
    assert len(res.msus) == 2
    for block in res.msus:
        assert set(block["atom_orientations"]) == set(block["atom_ids"])
        assert set(block["atom_orientations"].values()) <= {"+", "-"}
    assert len(res.nodes["Clade23"].chromosomes) == 1
    assert len(res.nodes["Clade23"].chromosomes[0].msu_order) == 2
    assert len(res.nodes["Crown"].chromosomes) == 2  # G1=0 vs Clade23=1 is a Clade23 fusion

    # Medoid catalog ordering preserves every CAR and signed block boundary;
    # legacy "reference" ordering stays reproducibility-only and emits a DeprecationWarning.
    with pytest.warns(DeprecationWarning, match="legacy"):
        legacy_cfg = KaryotypeConfig(
            min_block_columns=80,
            min_locus_columns=30,
            block_atom_order="reference",
        )
    reference = reconstruct_contiguous_karyotypes(run_dir, config=legacy_cfg)
    for nid, state in res.nodes_result.nodes.items():
        ref_state = reference.nodes_result.nodes[nid]
        assert state.chromosomes == ref_state.chromosomes
        assert state.directed_adjacencies == ref_state.directed_adjacencies

    # Dispatch via reconstruct_multigenome_karyotypes(skeleton="contiguous") matches identically
    via_bridge = reconstruct_multigenome_karyotypes(
        run_dir,
        skeleton="contiguous",
        min_msu_columns=80,
        min_locus_msu_columns=30,
    )
    assert len(via_bridge.nodes["Clade23"].chromosomes) == 1
    assert len(via_bridge.nodes["Crown"].chromosomes) == 2
    written = write_multigenome_ancestral(via_bridge, tmp_path / "export")
    assert written and all(Path(p).is_file() for p in written.values())
    assert (tmp_path / "export" / "msu_map.tsv").is_file()
    assert (tmp_path / "export" / "adjacency_conflicts.tsv").is_file()


def test_clsb_merges_leaf_private_fission_preserves_clade_boundary(tmp_path: Path):
    """CLSB merges an uncontested clade-spanning join broken in one leaf, without erasing clade splits."""
    run_dir = tmp_path / "mg_clsb"
    (run_dir / "adjacency_plain").mkdir(parents=True)
    tree = "(((G1:1,G2:1)C1:1,(G3:1,G4:1)C2:1)Crown:1,Out:1)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "test_clsb", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    fields = ["atom_id", "genome", "chromosome", "start_order", "end_order", "n_columns", "orientation", "unit_status"]
    rows = []

    def add(aid, g, c, s, e, nc, ori="+"):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": s, "end_order": e, "n_columns": nc,
            "orientation": ori, "unit_status": "segment",
        })

    # G1, G2 (C1) and G3 (C2) keep A+B intact on c1; ONLY G4 has a leaf-private fission (A on c1, B on c2).
    # Because G1, G2, G3 span both C1 and C2 (3/4 = 75% >= 60%, uncontested), CLSB merges A+B into 1 block.
    for g in ("G1", "G2", "G3"):
        add("A1", g, "c1", 1, 50, 50, "+")
        add("A2", g, "c1", 51, 100, 50, "+")
        add("B1", g, "c1", 101, 150, 50, "+")
        add("B2", g, "c1", 151, 200, 50, "+")
    add("A1", "G4", "c1", 1, 50, 50, "+")
    add("A2", "G4", "c1", 51, 100, 50, "+")
    add("B1", "G4", "c2", 1, 50, 50, "+")
    add("B2", "G4", "c2", 51, 100, 50, "+")
    add("A1", "Out", "o1", 1, 50, 50, "+")
    add("A2", "Out", "o1", 51, 100, 50, "+")
    add("B1", "Out", "o1", 101, 150, 50, "+")
    add("B2", "Out", "o1", 151, 200, 50, "+")

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    no_clsb = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30, clsb_merge=False),
    )
    with_clsb = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30, clsb_merge=True),
    )
    assert len(no_clsb.msus) == 2
    assert len(with_clsb.msus) == 1
    assert with_clsb.meta["clsb_audit"]["n_merges"] == 1
    assert len(with_clsb.nodes["Crown"].chromosomes) == 1


def test_condense_retains_cross_clade_partial_signatures_with_audit(tmp_path: Path):
    """Half-reference atoms need two independent clades; sparse evidence stays unknown."""
    tree = TreeNode.from_newick(
        "(((G1:1,G2:1)C1:1,(G3:1,G4:1)C2:1)Crown:1,Out:1)Root;"
    )
    rows = []

    def add(aid, genomes):
        for index, genome in enumerate(genomes, start=1):
            rows.append({
                "atom_id": aid,
                "genome": genome,
                "chromosome": f"c{index}",
                "start_order": 1,
                "end_order": 30,
                "n_columns": "30",
                "orientation": "+",
            })

    add("CORE", ["G1", "G2", "G3", "G4"])
    add("PARTIAL", ["G1", "G3"])
    add("SINGLE_CLADE", ["G1", "G2"])
    add("SPARSE", ["G1"])
    result = condense_contiguous_blocks(
        rows,
        tree,
        None,
        tmp_path,
        config=KaryotypeConfig(min_block_columns=40, clsb_merge=False),
    )

    assert set(result["fam_to_blk"]) == {"CORE", "PARTIAL"}
    partial_id = result["fam_to_blk"]["PARTIAL"]
    partial = result["blk_by_id"][partial_id]
    assert partial.evidence_class == "clade_partial"
    assert partial.n_ref_genomes == 2
    assert partial.n_ref_clades == 2
    audit = result["atom_retention"]
    assert audit["n_retained"] == 2
    assert audit["retained_by_class"] == {"clade_partial": 1, "core": 1}
    reasons = {row["atom_id"]: row["reason"] for row in audit["atoms"]}
    assert reasons["SINGLE_CLADE"] == "insufficient_independent_clades"
    assert reasons["SPARSE"] == "insufficient_reference_support"
    statuses = {row["atom_id"]: row["status"] for row in audit["atoms"]}
    assert statuses["SINGLE_CLADE"] == statuses["SPARSE"] == "unknown"


def test_condense_splits_noncontiguous_interleaved_groups_without_fake_cycles(tmp_path: Path):
    """Disjoint runs sharing a global signature split into contiguous blocks with no 2-block leaf cycles."""
    tree = "(((G1:1,G2:1)C1:1,(G3:1,G4:1)C2:1)Crown:1,Out:1)Root;"
    rows = []

    def add(aid, g, c, s, e, nc=50, ori="+"):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": str(s), "end_order": str(e),
            "n_columns": str(nc), "orientation": ori,
        })

    # A1 and A2 share the same signature (c1 across all 4 refs), while B1 (c1 in G1-G3, c2 in G4)
    # sits strictly between A1 and A2 in G1/G2/G3 -> A must split into two contiguous blocks.
    for g in ("G1", "G2", "G3"):
        add("A1", g, "c1", 1, 50)
        add("B1", g, "c1", 51, 100)
        add("A2", g, "c1", 101, 150)
    add("A1", "G4", "c1", 1, 50)
    add("A2", "G4", "c1", 101, 150)
    add("B1", "G4", "c2", 1, 50)
    add("B1", "Out", "o1", 51, 100)

    res = condense_contiguous_blocks(
        rows,
        TreeNode.from_newick(tree),
        None,
        tmp_path,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30, clsb_merge=False),
    )
    assert res["split_audit"]["n_groups_split"] == 1
    assert res["fam_to_blk"]["A1"] != res["fam_to_blk"]["A2"]
    assert len(res["blocks"]) == 3
    # Each leaf must emit only linear adjacencies (at most 1 edge per unordered block pair).
    for g, adjs in res["leaf_dir_adjs"].items():
        unordered = [frozenset((e1[0], e2[0])) for e1, e2 in adjs]
        assert len(unordered) == len(set(unordered)), f"2-block cycle emitted on {g}: {adjs}"


def test_clsb_protects_single_clade_interchromosomal_rearrangement(tmp_path: Path):
    """CLSB never welds blocks split across chromosomes in a >=2-genome clade (e.g., clade RCT)."""
    tree = "(((A1:1,A2:1)CladeA:1,((B1:1,B2:1)CladeB:1,(C1:1,C2:1)CladeC:1)BC:1)Crown:1,Out:1)Root;"
    rows = []

    def add(aid, g, c, s, e, nc=50, ori="+"):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": str(s), "end_order": str(e),
            "n_columns": str(nc), "orientation": ori,
        })

    # CladeB + CladeC (4/6 = 67%, 2 clades) keep X+Y together on c1 and U+V together on c2.
    # CladeA (2/6, 1 clade) underwent an RCT: X+V on c1 and U+Y on c2.
    for g in ("B1", "B2", "C1", "C2"):
        add("X", g, "c1", 1, 50)
        add("Y", g, "c1", 51, 100)
        add("U", g, "c2", 1, 50)
        add("V", g, "c2", 51, 100)
    for g in ("A1", "A2"):
        add("X", g, "c1", 1, 50)
        add("V", g, "c1", 51, 100)
        add("U", g, "c2", 1, 50)
        add("Y", g, "c2", 51, 100)
    for aid, c, s, e in (("X", "o1", 1, 50), ("Y", "o1", 51, 100), ("U", "o2", 1, 50), ("V", "o2", 51, 100)):
        add(aid, "Out", c, s, e)

    res = condense_contiguous_blocks(
        rows,
        TreeNode.from_newick(tree),
        None,
        tmp_path,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30, clsb_merge=True),
    )
    assert res["clsb_audit"]["n_merges"] == 0
    assert len({res["fam_to_blk"][a] for a in ("X", "Y", "U", "V")}) == 4


def test_stem_outgroup_sisters_walks_pectinate_stem():
    """Pectinate stem outgroups each pair strictly with their own sister clade."""
    from pancake.ancestral.outgroup import _stem_outgroup_sisters

    tree = TreeNode.from_newick(
        "(Out1,(Out2,((A1,A2)CladeA,(B1,B2)CladeB)Crown)Inner)Root;"
    )
    genomes = {"Out1", "Out2", "A1", "A2", "B1", "B2"}
    sisters = _stem_outgroup_sisters(tree, genomes)
    assert sisters == {
        "Out1": {"Out2", "A1", "A2", "B1", "B2"},
        "Out2": {"A1", "A2", "B1", "B2"},
    }


def test_stem_outgroup_sisters_walks_two_leaf_basal_clades():
    """Asymmetric 2-leaf basal clades remain stem outgroups until a balanced crown split."""
    from pancake.ancestral.outgroup import _stem_outgroup_sisters

    tree = TreeNode.from_newick(
        "(Out1,((M1,M2)Basal2,((A1,A2,A3)CladeA,(B1,B2,B3)CladeB)Crown)Inner)Root;"
    )
    genomes = {"Out1", "M1", "M2", "A1", "A2", "A3", "B1", "B2", "B3"}
    sisters = _stem_outgroup_sisters(tree, genomes)
    crown = {"A1", "A2", "A3", "B1", "B2", "B3"}
    assert sisters == {
        "Out1": {"M1", "M2"} | crown,
        "M1": crown,
        "M2": crown,
    }




def _make_outgroup_recovery_run(
    tmp_path: Path, *, phase: bool = True, seeds: tuple[str, ...] = ("G1", "G3"),
    opposite: bool = False,
):
    run_dir = tmp_path / "mg_outgroup_recovery"
    (run_dir / "adjacency_plain").mkdir(parents=True)
    tree = "(((G1:1,G2:1)C12:1,(G3:1,G4:1)C34:1)Crown:1,Out:1)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "test_outgroup_recovery", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    fields = [
        "atom_id", "genome", "chromosome", "start_order", "end_order",
        "n_columns", "orientation", "unit_status", "genes",
    ]
    rows = []

    def add(aid, genome, chrom, start, end, n_columns, genes, orientation="+"):
        rows.append({
            "atom_id": aid, "genome": genome, "chromosome": chrom,
            "start_order": start, "end_order": end, "n_columns": n_columns,
            "orientation": orientation, "unit_status": "segment",
            "genes": json.dumps([[genome, gene] for gene in genes]),
        })

    for genome in ("G1", "G2", "G3", "G4"):
        add("A", genome, "c1", 1, 50, 50, [f"A{i}" for i in range(1, 51)])
        add("B", genome, "c2", 101, 150, 50, [f"B{i}" for i in range(1, 51)])
        if genome in seeds:
            add(
                "B", genome, "c1", 51, 60, 10, [f"B{i}" for i in range(51, 61)],
                orientation="-" if opposite and genome == "G3" else "+",
            )
    add("A", "Out", "o1", 1, 50, 50, [f"OA{i}" for i in range(1, 51)])
    add("B", "Out", "o2", 1, 50, 50, [f"OB{i}" for i in range(1, 51)])
    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    coll_dir = tmp_path / "coll_recovery"
    coll_dir.mkdir()
    for seed in seeds:
        lines = ["# Alignment 1: score=20 pvalue=0.01 N=20 c1&o1 plus"]
        for order in range(41, 51):
            lines.append(f"A{order}\t{order}\tO{order}\t{order}\t1")
        lines.append("# Alignment 2: score=10 pvalue=0.01 N=10 c1&o1 plus")
        for offset, gene_order in enumerate(range(51, 61), start=51):
            seed_order = gene_order if phase else gene_order - 50
            lines.append(f"B{gene_order}\t{seed_order}\tO{offset}\t{offset}\t1")
        (coll_dir / f"{seed}__Out.coll").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return run_dir, coll_dir


def test_node_relative_outgroup_recovery_restores_only_strict_directed_evidence(tmp_path: Path):
    run_dir, coll_dir = _make_outgroup_recovery_run(tmp_path)
    baseline = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30),
        spanning_coll_dir=coll_dir,
    )
    recovered = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(
            min_block_columns=80, min_locus_columns=30, outgroup_recovery=True,
        ),
        spanning_coll_dir=coll_dir,
    )

    assert len(baseline.nodes["Root"].chromosomes) == 2
    assert len(recovered.nodes["Root"].chromosomes) == 1
    audit = recovered.meta["outgroup_recovery"]
    assert audit["status"] == "evaluated"
    assert audit["n_recovered_seed_joins"] == 2
    assert audit["recovered_seed_genomes"] == ["G1", "G3"]
    assert audit["recovered_outgroups"] == ["Out"]
    assert recovered.meta["config"]["outgroup_recovery"] is True
    assert baseline.meta["outgroup_recovery"]["status"] == "disabled"


def test_outgroup_recovery_rejects_noncontiguous_phase(tmp_path: Path):
    run_dir, coll_dir = _make_outgroup_recovery_run(tmp_path, phase=False)
    result = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(
            min_block_columns=80, min_locus_columns=30, outgroup_recovery=True,
        ),
        spanning_coll_dir=coll_dir,
    )

    assert len(result.nodes["Root"].chromosomes) == 2
    assert result.meta["outgroup_recovery"]["n_recovered_seed_joins"] == 0
    assert result.meta["outgroup_recovery"]["n_recovered_outgroup_joins"] == 0


def test_outgroup_recovery_does_not_restore_single_clade_seed(tmp_path: Path):
    run_dir, coll_dir = _make_outgroup_recovery_run(tmp_path, seeds=("G1",))
    result = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(
            min_block_columns=80, min_locus_columns=30, outgroup_recovery=True,
        ),
        spanning_coll_dir=coll_dir,
    )

    audit = result.meta["outgroup_recovery"]
    assert result.nodes_result.nodes["G1"].directed_adjacencies == set()
    assert audit["n_recovered_seed_joins"] == 0
    assert audit["n_recovered_outgroup_joins"] == 1
    assert audit["n_seed_evidence_below_clade_gate"] == 1


def test_outgroup_recovery_keeps_direction_tie_unresolved(tmp_path: Path):
    run_dir, coll_dir = _make_outgroup_recovery_run(tmp_path, opposite=True)
    result = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(
            min_block_columns=80, min_locus_columns=30, outgroup_recovery=True,
        ),
        spanning_coll_dir=coll_dir,
    )

    audit = result.meta["outgroup_recovery"]
    assert audit["corroborated_directed_by_outgroup"] == {}
    assert audit["n_corroborated_seed_joins"] == 0
    assert audit["n_recovered_seed_joins"] == 0
    assert audit["n_recovered_outgroup_joins"] == 0
    assert result.nodes_result.nodes["G1"].directed_adjacencies == set()
    assert result.nodes_result.nodes["G3"].directed_adjacencies == set()


def test_ref_clade_map_expands_strict_majority_crown_superclade():
    """Comb trees with a small basal clade do not lump two major crown clades into one."""
    from pancake.ancestral.contiguous import _ref_clade_map

    # Mirrors Brassicaceae topology: basal singleton + 2-leaf LineageIII sister to
    # a 7-leaf crown superclade (CrownA[3] + CrownB[4], where CrownB is pectinate).
    tree = TreeNode.from_newick(
        "(Out,(Basal,((L3a,L3b)LineageIII,((A1,A2,A3)CrownA,(B1,(B2,(B3,B4)B34)B234)CrownB)SuperCrown)Core)Ingroup)Root;"
    )
    refs = ["Basal", "L3a", "L3b", "A1", "A2", "A3", "B1", "B2", "B3", "B4"]
    clade_of = _ref_clade_map(tree, refs)
    assert clade_of["Basal"] == "Basal"
    assert clade_of["L3a"] == clade_of["L3b"] == "LineageIII"
    assert clade_of["A1"] == clade_of["A2"] == clade_of["A3"] == "CrownA"
    # CrownB is a pectinate singleton chain, so it stays intact as CrownB rather than shattering
    assert clade_of["B1"] == clade_of["B2"] == clade_of["B3"] == clade_of["B4"] == "CrownB"


def test_partial_signature_unique_full_absorption_and_contradiction_guard(tmp_path: Path):
    """Multi-missing partial atoms absorb into a unique full_sig unless contradicted."""
    tree = TreeNode.from_newick(
        "(((G1:1,G2:1)C1:1,(G3:1,G4:1)C2:1,(G5:1,G6:1)C3:1)Crown:1,Out:1)Root;"
    )
    rows = []

    def add(aid, g, c, s, e, nc=40, ori="+"):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": str(s), "end_order": str(e),
            "n_columns": str(nc), "orientation": ori,
        })

    # Core arm X on c1 across all 6 refs: atoms X1 (1..40) and X2 (81..120).
    for g in ("G1", "G2", "G3", "G4", "G5", "G6"):
        add("X1", g, "c1", 1, 40)
        add("X2", g, "c1", 81, 120)
    # Partial atom P_clean sits between X1 and X2 on c1 in G1..G4 (missing 2 refs: G5, G6),
    # matching X's full signature uniquely with no contradicting signature -> absorbed into X.
    for g in ("G1", "G2", "G3", "G4"):
        add("P_clean", g, "c1", 41, 80)

    # Core arm Y on c2 across all 6 refs; partial atom P_contra is on c2 in G1..G4 and
    # on c3 in G5 (creating a contradicting partial signature vs Y), so P_ambig (c2 in G1..G4,
    # missing G5, G6) must NOT be absorbed into Y.
    for g in ("G1", "G2", "G3", "G4", "G5", "G6"):
        add("Y1", g, "c2", 1, 40)
    for g in ("G1", "G2", "G3", "G4"):
        add("P_contra", g, "c2", 41, 80)
        add("P_ambig", g, "c2", 81, 120)
    add("P_contra", "G5", "c3", 1, 40)

    res = condense_contiguous_blocks(
        rows, tree, None, tmp_path,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30, clsb_merge=False),
    )
    # P_clean absorbed into X without shattering X1 and X2
    assert res["fam_to_blk"]["P_clean"] == res["fam_to_blk"]["X1"] == res["fam_to_blk"]["X2"]
    # P_ambig kept separate from Y1 because P_contra contradicts Y1 on G5
    assert res["fam_to_blk"]["P_ambig"] != res["fam_to_blk"]["Y1"]
    assert res["atom_retention"]["n_partial_absorbed_to_core"] == 1


def test_clsb_absence_aware_contest_merges_partial_bridge_without_welding_rct(tmp_path: Path):
    """Transitive skip edges where an intervening partial block is absent do not block CLSB."""
    tree = TreeNode.from_newick(
        "(((G1:1,G2:1)C1:1,(G3:1,G4:1)C2:1,(G5:1,G6:1)C3:1)Crown:1,Out:1)Root;"
    )
    rows = []

    def add(aid, g, c, s, e, nc=50, ori="+"):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": str(s), "end_order": str(e),
            "n_columns": str(nc), "orientation": ori,
        })

    # G2, G3 have linear chain A -- P -- B on c1;
    # G1 has a single-leaf fission of A to c9 (leaving P -- B on c1);
    # G4 has a single-leaf fission of B to c2 (leaving A -- P on c1);
    # G5 and G6 (2 refs in C3) lack P, so they emit the transitive skip A -- B on c1.
    # Because P differs from A on G1 and from B on G4, P stays an independent clade_partial
    # block prior to CLSB, and G5/G6's skip edge A~B would falsely contest A~P and P~B
    # without absence-aware contest checking.
    add("A", "G1", "c9", 1, 50)
    add("P", "G1", "c1", 51, 100)
    add("B", "G1", "c1", 101, 150)
    for g in ("G2", "G3"):
        add("A", g, "c1", 1, 50)
        add("P", g, "c1", 51, 100)
        add("B", g, "c1", 101, 150)
    add("A", "G4", "c1", 1, 50)
    add("P", "G4", "c1", 51, 100)
    add("B", "G4", "c2", 1, 50)
    for g in ("G5", "G6"):
        add("A", g, "c1", 1, 50)
        add("B", g, "c1", 101, 150)

    res = condense_contiguous_blocks(
        rows, tree, None, tmp_path,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30, clsb_merge=True),
    )
    # A, P, B should merge into a single CLSB block (skip A~B in G5,G6 has 0 refs where P is present)
    assert len({res["fam_to_blk"]["A"], res["fam_to_blk"]["P"], res["fam_to_blk"]["B"]}) == 1
    assert res["clsb_audit"]["n_merges"] == 2
    assert res["clsb_audit"]["n_rounds"] >= 1


def test_leaf_projection_audit_records_filtered_reasons_and_zero_leaf_blocks(tmp_path: Path):
    """Leaf projection audits every filtered (block, locus) and flags zero-leaf blocks."""
    run_dir = tmp_path / "mg_proj_audit"
    (run_dir / "adjacency_plain").mkdir(parents=True)
    tree = "(((G1:1,G2:1)C1:1,(G3:1,G4:1)C2:1)Crown:1,Out:1)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "test_proj_audit", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    fields = ["atom_id", "genome", "chromosome", "start_order", "end_order", "n_columns", "orientation", "unit_status"]
    rows = []

    def add(aid, g, c, s, e, nc):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": s, "end_order": e, "n_columns": nc,
            "orientation": "+", "unit_status": "segment",
        })

    # Big block BIG (100 cols/ref -> passes leaf projection on G1..G4) + tiny shadow on G1 c2 (off-signature)
    for g in ("G1", "G2", "G3", "G4"):
        add("BIG", g, "c1", 1, 100, 100)
        # Small block SMALL (25 cols/ref -> tot_cols=100 >= 80, but < min_locus_columns=45 on all leaves!)
        add("SMALL", g, "c2", 1, 25, 25)
    add("BIG", "G1", "c2", 50, 60, 10)  # off-signature shadow
    add("BIG", "Out", "o1", 1, 10, 10)  # below_min_locus_columns on Out

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    res = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=45, clsb_merge=False),
    )
    pa = res.meta["leaf_projection_audit"]
    assert pa["n_locus_instances_total"] == 10
    assert pa["n_locus_instances_retained"] == 4
    assert pa["n_locus_instances_filtered"] == 6
    assert pa["filtered_reasons"]["off_signature_chromosome"] == 1
    assert pa["filtered_reasons"]["below_min_locus_columns"] == 5
    assert pa["n_zero_leaf_blocks"] == 1
    assert len(pa["zero_leaf_blocks"]) == 1


def test_filtered_leaf_blocks_treated_as_unknown_not_absent(tmp_path: Path):
    """Blocks observed in atoms.tsv below min_locus_columns are unknown (None), not absent (False)."""
    run_dir = tmp_path / "mg_unknown_not_absent"
    (run_dir / "adjacency_plain").mkdir(parents=True)
    tree = "(Out,((G1,G2)C1,(G3,G4)C2)Crown)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "test_unknown_not_absent", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    fields = ["atom_id", "genome", "chromosome", "start_order", "end_order", "n_columns", "orientation", "unit_status"]
    rows = []

    def add(aid, g, c, s, e, nc):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": s, "end_order": e, "n_columns": nc,
            "orientation": "+", "unit_status": "segment",
        })

    # Core flanking blocks A, B on all 5 genomes; bridge block MID is >=45 in G1 and G3,
    # observed at 25 cols (<45) in G2, G4, Out (filtered below threshold -> unknown, NOT absent!).
    for g in ("Out", "G1", "G2", "G3", "G4"):
        add("A", g, "c1", 1, 100, 100)
        add("B", g, "c1", 200, 300, 100)
        add("MID", g, "c1", 110, 180, 60 if g in {"G1", "G3"} else 25)

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    res = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=45, clsb_merge=False),
    )
    mid_bid = next(m["msu_id"] for m in res.msus if "MID" in m["atom_ids"])
    # Because G2, G4, Out are unknown (not False), MID must stay present at Crown and Root
    assert mid_bid in res.nodes_result.nodes["Crown"].families
    assert mid_bid in res.nodes_result.nodes["Root"].families


def test_anonymous_newick_assigns_neutral_node_ids_and_reconstructs(tmp_path: Path):
    """Pure anonymous Newick (zero internal node labels) reconstructs cleanly with neutral N01.. IDs."""
    run_dir = tmp_path / "mg_anon_tree"
    (run_dir / "adjacency_plain").mkdir(parents=True)
    anon_tree = "(Out,((G1,G2),(G3,G4)));"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "test_anon_tree", "parameters": {"tree_newick": anon_tree}}),
        encoding="utf-8",
    )
    fields = ["atom_id", "genome", "chromosome", "start_order", "end_order", "n_columns", "orientation", "unit_status"]
    rows = []
    for g in ("Out", "G1", "G2", "G3", "G4"):
        rows.append({"atom_id": "A", "genome": g, "chromosome": "c1", "start_order": 1, "end_order": 80, "n_columns": 80, "orientation": "+", "unit_status": "segment"})
        rows.append({"atom_id": "B", "genome": g, "chromosome": "c1", "start_order": 90, "end_order": 170, "n_columns": 80, "orientation": "+", "unit_status": "segment"})
    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    res = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=45, clsb_merge=False),
    )
    assert {"N01", "N02", "N03", "N04"}.issubset(res.nodes)
    assert all(len(res.nodes[nid].chromosomes) == 1 for nid in ("N01", "N02", "N03", "N04"))


def test_adaptive_floor_retains_established_small_block_and_blocks_false_shortcut(tmp_path: Path):
    """Established macro-blocks scale their per-leaf floor; filtered active blocks never induce A~B shortcuts."""
    tree = TreeNode.from_newick("(Out,((G1,G2)C1,(G3,G4,G5)C2)Crown)Root;")
    rows = []

    def add(aid, g, c, s, e, nc):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": str(s), "end_order": str(e),
            "n_columns": str(nc), "orientation": "+",
        })

    # A (100c) -- M (80c in G1,G2,G3; 33c in G4; 10c in G5) -- B (100c) on c1.
    # Give M a distinct signature (G1 has M on c2) so M stays a separate macro-block from A and B.
    for g in ("Out", "G1", "G2", "G3", "G4", "G5"):
        add("A", g, "c1", 1, 100, 100)
        add("B", g, "c1", 200, 300, 100)
    add("M", "G1", "c2", 1, 80, 80)
    add("M", "G2", "c1", 110, 190, 80)
    add("M", "G3", "c1", 110, 190, 80)
    add("M", "G4", "c1", 110, 129, 19)  # >=25% of M's ref_columns (~60) and >=15 established floor -> must be retained
    add("M", "G5", "c1", 110, 120, 10)  # <15 floor -> filtered as unknown; must NOT fabricate A:t~B:h shortcut

    cond = condense_contiguous_blocks(
        rows, tree, None, tmp_path,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=45, clsb_merge=False),
    )
    a_bid = cond["fam_to_blk"]["A"]
    m_bid = cond["fam_to_blk"]["M"]
    b_bid = cond["fam_to_blk"]["B"]
    assert len({a_bid, m_bid, b_bid}) == 3
    # G4 retains M via established-block adaptive floor (33 cols >= max(20, ceil(0.25 * ref_c)))
    assert m_bid in cond["leaf_fams"]["G4"]
    # G5 filters M as unknown and must NOT emit the false shortcut (A:t, B:h) across M
    assert m_bid in cond["unknown_leaf_fams"]["G5"]
    shortcut = canonical_directed_adjacency((a_bid, "t"), (b_bid, "h"))
    assert shortcut not in cond["leaf_dir_adjs"].get("G5", set())


def test_coupled_rct_propagates_to_strict_true_pref_child_and_chains_postorder():
    """Postorder coupled 2-break resolves parent+strictly-True-preferring child and chains to grandparent."""
    from pancake.ancestral.nodes import reconstruct_directed_nodes

    tree = "(Out,(((Meg,Poly)N09,(Isa,Eut)N10)N08,(Car,Ery)N13)N07)N01;"
    fams_all = {"B07", "B12", "B16", "B40", "B18", "B44"}
    leaf_fams = {
        "Out": {"B07", "B12", "B16", "B18", "B44"},  # B40 absent in outgroup
        "Meg": set(fams_all),
        "Poly": set(fams_all),
        "Isa": set(fams_all),
        "Eut": set(fams_all),
        "Car": set(fams_all),
        "Ery": set(fams_all),
    }

    def j(a, ae, b, be):
        return canonical_directed_adjacency((a, ae), (b, be))

    leaf_adjs = {
        "Out": {j("B07", "h", "B12", "t"), j("B18", "t", "B44", "t")},
        "Car": {j("B07", "h", "B12", "t"), j("B16", "t", "B40", "h"), j("B18", "t", "B44", "t")},
        "Ery": {j("B07", "h", "B12", "t"), j("B16", "t", "B40", "h"), j("B18", "t", "B44", "t")},
        "Meg": {j("B12", "t", "B40", "h"), j("B07", "h", "B16", "t"), j("B18", "t", "B44", "t")},
        "Poly": {j("B12", "t", "B40", "h")},  # post-WGD reshuffled polyploid (positive_only)
        "Isa": {j("B12", "t", "B40", "h"), j("B07", "h", "B18", "t"), j("B16", "t", "B44", "t")},
        "Eut": {j("B12", "t", "B40", "h"), j("B07", "h", "B18", "t"), j("B16", "t", "B44", "t")},
    }

    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=leaf_adjs,
        leaf_families=leaf_fams,
        positive_only_leaves=["Out", "Poly"],
        dollo_tiebreak=True,
        coupled_rct_tiebreak=True,
    )
    # N08 resolves B07:h~B16:t (propagated to N09), making N08->N10 an exact 2-break RCT
    assert frozenset(("B07", "B16")) in res.nodes["N08"].adjacencies
    assert frozenset(("B07", "B16")) in res.nodes["N09"].adjacencies
    n08_n10_kinds = [e.kind for e in res.events if e.parent == "N08" and e.child == "N10"]
    assert n08_n10_kinds == ["rct"]
    # Postorder chaining immediately resolves B16:t~B40:h at N07, making N07->N08 an exact 2-break RCT
    assert frozenset(("B16", "B40")) in res.nodes["N07"].adjacencies
    n07_n08_kinds = [e.kind for e in res.events if e.parent == "N07" and e.child == "N08"]
    assert n07_n08_kinds == ["rct"]


def test_empirical_polyploid_detection_preserves_both_subgenomes_without_ploidy_file(tmp_path: Path):
    """Undeclared tetraploids are empirically excluded from single-chr ref_genomes so blind WGD detection works."""
    run_dir = tmp_path / "mg_blind_wgd"
    (run_dir / "adjacency_plain").mkdir(parents=True)
    tree = "(Out,((Dip1,Poly1)C1,(Dip2,Dip3)C2)Crown)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "test_blind_wgd", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    fields = ["atom_id", "genome", "chromosome", "start_order", "end_order", "n_columns", "orientation", "unit_status"]
    rows = []

    def add(aid, g, c, s, e, nc=80):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": s, "end_order": e, "n_columns": nc,
            "orientation": "+", "unit_status": "segment",
        })

    # 6 distinct chromosomes (A1..A6) on diploids; Poly1 has 2 duplicated chromosomes (a1/b1 .. a6/b6) per block
    for i in range(1, 7):
        for g in ("Out", "Dip1", "Dip2", "Dip3"):
            add(f"A{i}", g, f"c{i}", 1, 80, 80)
        add(f"A{i}", "Poly1", f"a{i}", 1, 70, 70)
        add(f"A{i}", "Poly1", f"b{i}", 1, 65, 65)

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    res = reconstruct_contiguous_karyotypes(
        run_dir,
        ploidy_path=None,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=45, clsb_merge=False),
    )
    wgd_edges = [(e.parent, e.child) for e in res.nodes_result.events if e.kind == "wgd"]
    assert wgd_edges == [("C1", "Poly1")]
    assert all(c == 2 for c in res.nodes_result.nodes["Poly1"].copy_counts.values())
    assert all(c == 1 for c in res.nodes_result.nodes["C1"].copy_counts.values())


def test_asymmetric_copy_count_sankoff_separates_independent_neopolyploids_from_shared_wgd():
    """Independent terminal tetraploids do not collapse into a spurious ancestral WGD, while shared clade WGDs still fire."""
    from pancake.ancestral.nodes import reconstruct_directed_nodes

    fams = {f"F{i}" for i in range(1, 7)}
    # Case 1: 3 independent terminal tetraploids nested around diploids (Cardamineae + Lepidium geometry)
    tree_indep = "(Out,((PolyA,(Dip1,PolyB)N15)N14,(PolyC,(Dip2,Dip3)N17)N16)N13)Root;"
    counts_indep = {
        g: {f: (2 if g.startswith("Poly") else 1) for f in fams}
        for g in ("Out", "PolyA", "Dip1", "PolyB", "PolyC", "Dip2", "Dip3")
    }
    res_indep = reconstruct_directed_nodes(
        tree_indep,
        leaf_directed_adjacencies={g: set() for g in counts_indep},
        leaf_families={g: set(fams) for g in counts_indep},
        leaf_copy_counts=counts_indep,
        wgd_annotations=None,
    )
    wgd_indep = sorted((e.parent, e.child) for e in res_indep.events if e.kind == "wgd")
    assert wgd_indep == [("N14", "PolyA"), ("N15", "PolyB"), ("N16", "PolyC")]
    assert all(c == 1 for c in res_indep.nodes["N13"].copy_counts.values())

    # Case 2: Genuine shared clade WGD where both daughters of CladePoly are 2x
    tree_shared = "(Out,(Dip1,(PolyA,PolyB)CladePoly)Crown)Root;"
    counts_shared = {
        g: {f: (2 if g.startswith("Poly") else 1) for f in fams}
        for g in ("Out", "Dip1", "PolyA", "PolyB")
    }
    res_shared = reconstruct_directed_nodes(
        tree_shared,
        leaf_directed_adjacencies={g: set() for g in counts_shared},
        leaf_families={g: set(fams) for g in counts_shared},
        leaf_copy_counts=counts_shared,
        wgd_annotations=None,
    )
    wgd_shared = sorted((e.parent, e.child) for e in res_shared.events if e.kind == "wgd")
    assert wgd_shared == [("Crown", "CladePoly")]
    assert all(c == 2 for c in res_shared.nodes["CladePoly"].copy_counts.values())


def test_split_block_atom_overlap_copy_depth_prevents_false_wgd_and_copy_conflicts(tmp_path: Path):
    """Disjoint split chunks of single-copy blocks keep copy_count=1, while true duplicated paralogs keep copy_count=2."""
    run_dir = tmp_path / "mg_copy_depth"
    (run_dir / "adjacency_plain").mkdir(parents=True)
    tree = "(Out,((G1,G2)C1,(G3,(SplitDip,TruePoly)C3)C2)Crown)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "test_copy_depth", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    fields = ["atom_id", "genome", "chromosome", "start_order", "end_order", "n_columns", "orientation", "unit_status"]
    rows = []

    def add(aid, g, c, s, e, nc=80):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": s, "end_order": e, "n_columns": nc,
            "orientation": "+", "unit_status": "segment",
        })

    # 6 chromosomes, each with 4 consecutive atoms (A{ci}_1..4).
    # CLSB merges each chromosome's 2 halves across G1/G2/G3 into 6 macro-blocks;
    # SplitDip carries disjoint halves on two scaffolds/chromosomes (1-2 on c_a, 3-4 on c_b)
    # while TruePoly genuinely duplicates all 4 atoms onto both paralogs (p_a and p_b).
    for ci in range(1, 7):
        for pi in range(1, 5):
            aid = f"A{ci}_{pi}"
            s = (pi - 1) * 100 + 1
            e = s + 79
            for g in ("Out", "G1", "G2", "G3"):
                add(aid, g, f"c{ci}", s, e, 80)
            half = f"c{ci}_a" if pi <= 2 else f"c{ci}_b"
            add(aid, "SplitDip", half, s, e, 80)
            add(aid, "TruePoly", f"p{ci}_a", s, e, 70)
            add(aid, "TruePoly", f"p{ci}_b", s, e, 65)

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    res = reconstruct_contiguous_karyotypes(
        run_dir,
        ploidy_path=None,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=45, clsb_merge=True),
    )
    # CLSB merged all 6 chromosomes into 6 blocks, so SplitDip hits 2 loci per block
    assert len(res.msus) == 6
    # TruePoly must be detected as a 2x WGD; SplitDip must NEVER trigger a false WGD or copy_conflict!
    wgd_edges = [(e.parent, e.child) for e in res.nodes_result.events if e.kind == "wgd"]
    assert wgd_edges == [("C3", "TruePoly")]
    assert all(c == 1 for c in res.nodes_result.nodes["SplitDip"].copy_counts.values())
    assert all(c == 2 for c in res.nodes_result.nodes["TruePoly"].copy_counts.values())
    assert [
        c for c in res.nodes_result.nodes["SplitDip"].adjacency_conflicts
        if c.get("reason") == "copy_conflict"
    ] == []


def test_scaffold_free_end_censoring_masks_gaps_but_preserves_internal_negatives():
    """Free-end censoring masks scaffold-boundary breaks as unknown without losing intra-scaffold negatives."""
    from pancake.ancestral.nodes import reconstruct_directed_nodes

    def j(a, ae, b, be):
        return canonical_directed_adjacency((a, ae), (b, be))

    tree = "(Out,((A,ScafB)N1,(C,D)N2)Crown)Root;"
    fams = {"B1", "B2", "B3", "B4"}
    leaf_fams = {g: set(fams) for g in ("Out", "A", "ScafB", "C", "D")}
    leaf_adjs = {
        "Out": {j("B1", "t", "B2", "h"), j("B2", "t", "B3", "h"), j("B3", "t", "B4", "h")},
        "A": {j("B1", "t", "B2", "h"), j("B2", "t", "B3", "h"), j("B3", "t", "B4", "h")},
        "ScafB": {j("B1", "t", "B2", "h"), j("B3", "t", "B4", "h")},
        "C": {j("B1", "t", "B3", "h"), j("B2", "t", "B4", "h")},
        "D": {j("B1", "t", "B3", "h"), j("B2", "t", "B4", "h")},
    }
    bare = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=leaf_adjs,
        leaf_families=leaf_fams,
        positive_only_leaves=["Out"],
        dollo_tiebreak=True,
    )
    assert len([e for e in bare.events if e.child == "ScafB" and e.kind == "fission"]) >= 1

    censored = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=leaf_adjs,
        leaf_families=leaf_fams,
        positive_only_leaves=["Out"],
        censored_leaf_extremities={"ScafB": {("B1", "h"), ("B2", "t"), ("B3", "h"), ("B4", "t")}},
        dollo_tiebreak=True,
    )
    assert frozenset(("B2", "B3")) in censored.nodes["N1"].adjacencies
    assert frozenset(("B2", "B3")) in censored.nodes["Crown"].adjacencies
    assert [e for e in censored.events if e.child == "ScafB" and e.kind == "fission"] == []
    assert frozenset(("B1", "B3")) not in censored.nodes["N1"].adjacencies


def test_empirical_scaffold_detection_excludes_fragmented_diploid_from_refs(tmp_path: Path):
    """Fragmented diploid with L95 >= max(12, ceil(1.8*base)) is auto-excluded from ref_genomes without shattering blocks."""
    run_dir = tmp_path / "mg_scaf_detect"
    (run_dir / "adjacency_plain").mkdir(parents=True)
    tree = "(Out,((G1,G2)C1,(G3,Scaf4)C2)Crown)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "test_scaf_detect", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    fields = ["atom_id", "genome", "chromosome", "start_order", "end_order", "n_columns", "orientation", "unit_status"]
    rows = []

    def add(aid, g, c, s, e, nc=80):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": s, "end_order": e, "n_columns": nc,
            "orientation": "+", "unit_status": "segment",
        })

    for ci in range(1, 7):
        for pi in range(1, 4):
            aid = f"A{ci}_{pi}"
            s = (pi - 1) * 100 + 1
            e = s + 79
            for g in ("Out", "G1", "G2", "G3"):
                add(aid, g, f"c{ci}", s, e, 80)
            add(aid, "Scaf4", f"scf{ci}_{pi}", 1, 80, 80)

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    res_bare = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(
            min_block_columns=80, min_locus_columns=45, clsb_merge=False, scaffold_auto_detect=False,
        ),
    )
    assert "Scaf4" in res_bare.meta["ref_genomes"]
    assert len(res_bare.msus) == 18

    res_def = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(
            min_block_columns=80, min_locus_columns=45, clsb_merge=False, scaffold_auto_detect=True,
        ),
    )
    assert "Scaf4" not in res_def.meta["ref_genomes"]
    assert res_def.meta["ref_genome_selection"]["empirical_scaffold_genomes"] == ["Scaf4"]
    assert len(res_def.msus) == 6
    assert len(res_def.nodes["C2"].chromosomes) == 6
    assert len(res_def.nodes["Crown"].chromosomes) == 6
    assert [e for e in res_def.nodes_result.events if e.child == "Scaf4" and e.kind == "fission"] == []
    assert [e for e in res_def.nodes_result.events if e.kind == "wgd"] == []
    assert all(c == 1 for c in res_def.nodes_result.nodes["Scaf4"].copy_counts.values())
    assert res_def.nodes_result.nodes["Scaf4"].adjacency_conflicts == []


def test_min_locus_columns_auto_couples_to_min_block_columns():
    """Unspecified min_locus_columns auto-couples as min(45, max(5, min_block_columns // 2))."""
    assert KaryotypeConfig().min_locus_columns == 45
    assert KaryotypeConfig(min_block_columns=120).min_locus_columns == 45
    assert KaryotypeConfig(min_block_columns=60).min_locus_columns == 30
    assert KaryotypeConfig(min_block_columns=30).min_locus_columns == 15
    assert KaryotypeConfig(min_block_columns=10).min_locus_columns == 5
    assert KaryotypeConfig(min_block_columns=4).min_locus_columns == 5
    assert KaryotypeConfig(min_block_columns=30, min_locus_columns=45).min_locus_columns == 45


def test_relative_coverage_retains_microchromosomes_without_lowering_macro_floor(tmp_path: Path):
    """Short whole-microchromosome blocks are retained via relative chr coverage while macrochromosome fragments stay filtered."""
    tree = TreeNode.from_newick("(Out,((G1,G2)C1,(G3,G4)C2)Crown)Root;")
    rows = []

    def add(aid, g, c, s, e, nc):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": str(s), "end_order": str(e),
            "n_columns": str(nc), "orientation": "+",
        })

    for g in ("Out", "G1", "G2", "G3", "G4"):
        # Macrochromosome c1 (300 cols >= 2 * 120)
        add("MAC_MAIN", g, "c1", 1, 280, 280)
        # Tiny 18-col macrochromosome fragment on c1 (different signature on G1 -> separate sig group, tot=72 < 120)
        add("MAC_FRAG", g, "c1" if g != "G1" else "c1_frag", 281, 298, 18)
        # Whole microchromosome micro1 (18 cols total, 100% covered across all refs, tot=72 < 120)
        add("MICRO1", g, "micro1", 1, 18, 18)
    # Give c1_frag on G1 enough other cols so c1_frag is also a macrochromosome (not a microchromosome)
    add("MAC_MAIN2", "G1", "c1_frag", 1, 260, 260)

    cond = condense_contiguous_blocks(
        rows, tree, None, tmp_path,
        config=KaryotypeConfig(min_block_columns=120, clsb_merge=False),
    )
    assert "MAC_MAIN" in cond["fam_to_blk"]
    assert "MICRO1" in cond["fam_to_blk"]
    assert "MAC_FRAG" not in cond["fam_to_blk"]
    micro_bid = cond["fam_to_blk"]["MICRO1"]
    assert cond["blk_by_id"][micro_bid].is_small_chr_block is True
    for g in ("G1", "G2", "G3", "G4"):
        assert micro_bid in cond["leaf_fams"][g]


def test_large_panel_ref_scale_prevents_zero_leaf_cliff(tmp_path: Path):
    """On large multi-reference panels (N_refs > 12), conserved 30-col/ref core blocks survive leaf projection."""
    c1_leaves = [f"A{i}" for i in range(1, 14)]
    c2_leaves = [f"B{i}" for i in range(1, 14)]
    tree_str = f"(Out,(({','.join(c1_leaves)})C1,({','.join(c2_leaves)})C2)Crown)Root;"
    tree = TreeNode.from_newick(tree_str)
    rows = []
    for g in ("Out", *c1_leaves, *c2_leaves):
        rows.append({
            "atom_id": "BIG", "genome": g, "chromosome": "c1",
            "start_order": "1", "end_order": "100", "n_columns": "100", "orientation": "+",
        })
        rows.append({
            "atom_id": "MED30", "genome": g, "chromosome": "c2",
            "start_order": "1", "end_order": "30", "n_columns": "30", "orientation": "+",
        })

    cond_no_scale = condense_contiguous_blocks(
        rows, tree, None, tmp_path,
        config=KaryotypeConfig(
            min_block_columns=120, min_locus_columns=45,
            clsb_merge=False, relative_coverage_rescue=False, large_panel_ref_scale=False,
        ),
    )
    assert cond_no_scale["leaf_projection_audit"]["n_zero_leaf_blocks"] == 1

    cond_scaled = condense_contiguous_blocks(
        rows, tree, None, tmp_path,
        config=KaryotypeConfig(
            min_block_columns=120, min_locus_columns=45,
            clsb_merge=False, relative_coverage_rescue=False, large_panel_ref_scale=True,
        ),
    )
    assert cond_scaled["leaf_projection_audit"]["n_zero_leaf_blocks"] == 0
    med_bid = cond_scaled["fam_to_blk"]["MED30"]
    assert all(med_bid in cond_scaled["leaf_fams"][g] for g in c1_leaves + c2_leaves)


def test_composite_scaffold_detector_handles_1pct_to_90pct_ratios():
    """Composite scaffold detector works at 70-80% scaffolds, 1/5 minority arm scaffolds, and 0% grass diploids."""
    from collections import Counter
    from pancake.ancestral.contiguous import _detect_scaffold_genomes

    # 1. Damas-70% geometry (3 chr-level + 7 scaffold-level)
    damas_seqs = {}
    for g, n_c in (("Str", 29), ("Gal", 26), ("Tgu", 28)):
        damas_seqs[g] = Counter({f"c{i}": 350 for i in range(n_c)})
    for g, n_s in (("Man", 80), ("Hal", 140), ("Cor", 160), ("Geo", 165), ("Apt", 210), ("Cha", 220), ("Egr", 230)):
        damas_seqs[g] = Counter({f"s{i}": 40 for i in range(n_s)})
    flagged_d70, audit_d70 = _detect_scaffold_genomes(sorted(damas_seqs), damas_seqs)
    assert flagged_d70 == {"Man", "Hal", "Cor", "Geo", "Apt", "Cha", "Egr"}
    assert "bimodal_l95_log_gap" in audit_d70["rules_triggered"]

    # 2. Sunflower 1/5 minority arm-level scaffold (H_debilis: 28 seqs, L95=25 vs 4x L95=16)
    sun_seqs = {
        "Han": Counter({f"c{i}": 1900 for i in range(17)}),
        "Harg": Counter({f"c{i}": 1800 for i in range(17)}),
        "Hano": Counter({f"c{i}": 1300 for i in range(17)}),
        "Mik": Counter({f"c{i}": 650 for i in range(17)}),
        "Hdeb": Counter({f"s{i}": 950 for i in range(28)}),
    }
    flagged_sun, audit_sun = _detect_scaffold_genomes(sorted(sun_seqs), sun_seqs)
    assert flagged_sun == {"Hdeb"}
    assert "tight_cluster_minority_outlier" in audit_sun["rules_triggered"]

    # 3. Grass diploids with 2x karyotype difference (Bd=5, Sb=10, Os=12): ZERO false positives
    grass_seqs = {
        "Bd": Counter({f"c{i}": 3200 for i in range(5)}),
        "Sb": Counter({f"c{i}": 1900 for i in range(10)}),
        "Os": Counter({f"c{i}": 1400 for i in range(12)}),
    }
    flagged_grass, _ = _detect_scaffold_genomes(sorted(grass_seqs), grass_seqs)
    assert flagged_grass == set()

    # 4. Mammal moderate high-N50 scaffold (Condylura=56 seqs, med=190) vs chr-level rhino (42 seqs, med=320)
    mam_chr_counts = [16, 18, 20, 22, 24, 27, 30, 34, 38]
    mam_seqs = {
        f"M{i}": Counter({f"c{j}": 500 for j in range(nc)})
        for i, nc in enumerate(mam_chr_counts, start=1)
    }
    mam_seqs["Rhino"] = Counter({f"c{j}": 320 for j in range(42)})
    mam_seqs["Condylura"] = Counter({f"s{j}": 190 for j in range(56)})
    mam_seqs["Galeopterus"] = Counter({f"s{j}": 18 for j in range(140)})
    flagged_mam, _ = _detect_scaffold_genomes(sorted(mam_seqs), mam_seqs)
    assert flagged_mam == {"Condylura", "Galeopterus"}


def test_extreme_scaffold_sister_cannot_pull_derived_fusions_to_parent():
    """Unassessed extreme-scaffold sister (e.g. Galeopterus) must not pull child-clade fusions up to aPMT."""
    from pancake.ancestral.nodes import reconstruct_directed_nodes

    def j(a, ae, b, be):
        return canonical_directed_adjacency((a, ae), (b, be))

    tree = "(Out,(Tup,(Gal,(Homo,Pan)aPRT)aPMT)aEUC)Root;"
    fams = {"B1", "B2", "B3"}
    leaf_fams = {g: set(fams) for g in ("Out", "Tup", "Homo", "Pan")}
    leaf_fams["Gal"] = {"B1"}  # extreme scaffold missing B2, B3
    leaf_adjs = {
        "Out": set(),
        "Tup": set(),
        "Gal": set(),
        "Homo": {j("B1", "t", "B2", "h")},
        "Pan": {j("B1", "t", "B2", "h")},
    }
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=leaf_adjs,
        leaf_families=leaf_fams,
        positive_only_leaves=["Out", "Gal"],
        leaf_weights={"Out": 1.0, "Tup": 1.0, "Homo": 1.0, "Pan": 1.0, "Gal": 0.1},
        dollo_tiebreak=True,
    )
    # Derived Homo+Pan fusion belongs at aPRT, NOT pulled up into aPMT!
    assert frozenset(("B1", "B2")) in res.nodes["aPRT"].adjacencies
    assert frozenset(("B1", "B2")) not in res.nodes["aPMT"].adjacencies
    assert frozenset(("B1", "B2")) not in res.nodes["aEUC"].adjacencies
    # And Gal's missing blocks do not trigger fake family_loss on aPMT -> Gal
    assert [e for e in res.events if e.child == "Gal" and e.kind == "family_loss"] == []


def test_inject_free_leaf_adjacencies_guards_occupied_cycles_and_ties():
    """Physical leaf adjacencies outrank spanning/recovery; cycles and competing ties are never forced."""
    from pancake.ancestral.contiguous import _inject_free_leaf_adjacencies

    def j(a, ae, b, be):
        return canonical_directed_adjacency((a, ae), (b, be))

    # Diploid leaf with physical chain B1(+) -- B2(+) and isolated B3, B4, B5, B6.
    leaf_adjs = {j("B1", "t", "B2", "h")}
    candidates = [
        j("B1", "t", "B3", "h"),  # blocked: B1:t already physically occupied
        j("B1", "h", "B2", "t"),  # blocked: closes cycle on B1--B2 chain
        j("B3", "t", "B4", "h"),  # blocked: competes with B3:t~B5:h on free B3:t (Rule #7)
        j("B3", "t", "B5", "h"),  # blocked: competes with B3:t~B4:h on free B3:t (Rule #7)
        j("B2", "t", "B6", "h"),  # accepted: both B2:t and B6:h free, acyclic, uncontested
    ]
    injected, stats = _inject_free_leaf_adjacencies(
        leaf_adjs, candidates, is_polyploid=False,
    )
    assert injected == {j("B2", "t", "B6", "h")}
    assert j("B2", "t", "B6", "h") in leaf_adjs
    assert j("B1", "t", "B3", "h") not in leaf_adjs
    assert j("B1", "h", "B2", "t") not in leaf_adjs
    assert j("B3", "t", "B4", "h") not in leaf_adjs
    assert j("B3", "t", "B5", "h") not in leaf_adjs
    assert stats == {
        "n_injected": 1,
        "n_skipped_occupied_extremity": 1,
        "n_skipped_competing_injection": 2,
        "n_skipped_cycle": 1,
    }

    # Polyploid leaf (copy capacity 2) allows a second join on B1:t, blocks a third.
    poly_adjs = {j("B1", "t", "B2", "h")}
    poly_injected, poly_stats = _inject_free_leaf_adjacencies(
        poly_adjs,
        [j("B1", "t", "B3", "h")],
        is_polyploid=True,
        copy_caps={"B1": 2, "B2": 2, "B3": 2},
    )
    assert poly_injected == {j("B1", "t", "B3", "h")}
    assert poly_stats["n_injected"] == 1
    poly_injected2, poly_stats2 = _inject_free_leaf_adjacencies(
        poly_adjs,
        [j("B1", "t", "B4", "h")],
        is_polyploid=True,
        copy_caps={"B1": 2, "B2": 2, "B3": 2, "B4": 2},
    )
    assert poly_injected2 == set()
    assert poly_stats2["n_skipped_occupied_extremity"] == 1


def test_spanning_and_recovery_never_inject_onto_occupied_diploid_extremity(tmp_path: Path):
    """Conflicting spanning/recovery hits on occupied diploid stem-outgroup extremities yield 0 conflicts."""
    run_dir = tmp_path / "mg_span_guard"
    (run_dir / "adjacency_plain").mkdir(parents=True)
    # Arachis-like geometry: 2-leaf stem clade (S1, S2) sister to 4-leaf crown ((C1,C2),(C3,C4)).
    tree = "(Out,((S1,S2)StemClade,((C1,C2)CrownA,(C3,C4)CrownB)Crown)Ingroup)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "test_span_guard", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    fields = [
        "atom_id", "genome", "chromosome", "start_order", "end_order",
        "n_columns", "orientation", "unit_status", "genes",
    ]
    rows = []

    def add(aid, genome, chrom, start, end, n_columns, genes, orientation="+"):
        rows.append({
            "atom_id": aid, "genome": genome, "chromosome": chrom,
            "start_order": start, "end_order": end, "n_columns": n_columns,
            "orientation": orientation, "unit_status": "segment",
            "genes": json.dumps([[genome, gene] for gene in genes]),
        })

    # Crown leaves have A--B on c1 and C on c2; StemClade (S1, S2) has A--C on c1 and B on c2.
    # Thus A:t is ALREADY physically occupied by A:t~C:h on S1 and S2!
    for g in ("C1", "C2", "C3", "C4"):
        add("A", g, "c1", 1, 50, 50, [f"A{i}" for i in range(1, 51)])
        add("B", g, "c1", 51, 100, 50, [f"B{i}" for i in range(1, 51)])
        add("C", g, "c2", 1, 50, 50, [f"C{i}" for i in range(1, 51)])
    for g in ("S1", "S2"):
        add("A", g, "c1", 1, 50, 50, [f"A{i}" for i in range(1, 51)])
        add("C", g, "c1", 51, 100, 50, [f"C{i}" for i in range(1, 51)])
        add("B", g, "c2", 1, 50, 50, [f"B{i}" for i in range(1, 51)])
    add("A", "Out", "o1", 1, 50, 50, [f"OA{i}" for i in range(1, 51)])
    add("B", "Out", "o2", 1, 50, 50, [f"OB{i}" for i in range(1, 51)])
    add("C", "Out", "o3", 1, 50, 50, [f"OC{i}" for i in range(1, 51)])

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    # Spurious/paralogous spanning .coll hit claiming C1/C3's A--B spans S1 and S2.
    coll_dir = tmp_path / "coll_guard"
    coll_dir.mkdir()
    for seed in ("C1", "C3"):
        for og in ("S1", "S2"):
            lines = ["# Alignment 1: score=30 pvalue=0.01 N=20 c1&c1 plus"]
            for i in range(41, 51):
                lines.append(f"A{i}\t{i}\tSA{i}\t{i}\t1")
            for idx, i in enumerate(range(1, 11), start=51):
                lines.append(f"B{i}\t{idx}\tSB{i}\t{idx}\t1")
            (coll_dir / f"{seed}__{og}.coll").write_text("\n".join(lines) + "\n", encoding="utf-8")

    res = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(
            min_block_columns=80, min_locus_columns=30, clsb_merge=False, outgroup_recovery=True,
        ),
        spanning_coll_dir=coll_dir,
    )
    assert res.nodes_result.nodes["S1"].adjacency_conflicts == []
    assert res.nodes_result.nodes["S2"].adjacency_conflicts == []
    assert res.nodes_result.nodes["StemClade"].adjacency_conflicts == []
    assert res.meta["spanning_arbitration"]["n_skipped_occupied_extremity"] >= 2
    assert res.meta["outgroup_recovery"]["n_skipped_occupied_extremity"] >= 2


def test_aba_nested_and_displaced_satellites_preserve_conserved_endpoints_and_emit_events(tmp_path: Path):
    """Nested and displaced A-B-A micro-satellites preserve conserved trunk endpoints and emit inversion events."""
    run_dir = tmp_path / "mg_aba_sat"
    (run_dir / "adjacency_plain").mkdir(parents=True)
    tree = "(Out,((G1,G2)C1,(G3,G4)C2)Crown)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "test_aba_sat", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    fields = [
        "atom_id", "genome", "chromosome", "start_order", "end_order",
        "n_columns", "orientation", "unit_status",
    ]
    rows = []

    def add(aid, g, c, s, e, nc, ori="+"):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": s, "end_order": e, "n_columns": nc,
            "orientation": ori, "unit_status": "segment",
        })

    # Conserved chromosome c1: X (200c) -- A (A1 200c + A2 200c) -- Y (Y1 165c + Y2 35c)
    # Give X, A, Y distinct signatures via G4 having X on c3 and G2 having Y on c4 so they stay separate blocks.
    # Small block S (40c) sits on c2 in G2/G3/G4/Out, but is privately nested & inverted inside A on G1 c1.
    # G3 has Y2 (35c, inverted) privately displaced before A on c1 (displaced minor satellite run of Y).
    for g in ("Out", "G1", "G2", "G3", "G4"):
        if g == "G4":
            add("X1", g, "c3", 1, 200, 200, "+")
        else:
            add("X1", g, "c1", 1, 200, 200, "+")

        if g == "G1":
            add("A1", g, "c1", 210, 410, 200, "+")
            add("S1", g, "c1", 420, 460, 40, "-")  # nested inverted satellite inside A!
            add("A2", g, "c1", 470, 670, 200, "+")
        elif g == "G3":
            add("Y2", g, "c1", 205, 240, 35, "-")  # displaced minor satellite run of Y!
            add("A1", g, "c1", 250, 450, 200, "+")
            add("A2", g, "c1", 460, 660, 200, "+")
        else:
            add("A1", g, "c1", 210, 410, 200, "+")
            add("A2", g, "c1", 420, 620, 200, "+")

        if g == "G2":
            add("Y1", g, "c4", 1, 165, 165, "+")
            add("Y2", g, "c4", 166, 200, 35, "+")
        elif g == "G3":
            add("Y1", g, "c1", 670, 835, 165, "+")
        else:
            add("Y1", g, "c1", 680, 845, 165, "+")
            add("Y2", g, "c1", 846, 880, 35, "+")

        if g != "G1":
            add("S1", g, "c2", 1, 40, 40, "+")

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    res = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(
            min_block_columns=120, min_locus_columns=30, clsb_merge=False,
            satellite_interleaving_filter=True,
        ),
    )
    a_bid = next(m["msu_id"] for m in res.msus if "A1" in m["atom_ids"])
    x_bid = next(m["msu_id"] for m in res.msus if "X1" in m["atom_ids"])
    y_bid = next(m["msu_id"] for m in res.msus if "Y1" in m["atom_ids"])
    s_bid = next(m["msu_id"] for m in res.msus if "S1" in m["atom_ids"])

    # G1 keeps conserved exterior trunk X--A--Y (nested S does not displace A's endpoints)
    g1_c1 = next(c for c in res.nodes["G1"].chromosomes if c.chr_id == "c1")
    assert g1_c1.msu_order == [x_bid, a_bid, y_bid]
    # S is still physically rendered on G1 c1 and present in G1's families (no false family_loss)
    assert s_bid in {b.msu_id for b in g1_c1.blocks}
    assert s_bid in res.nodes_result.nodes["G1"].families

    # G3 keeps trunk order X--A--Y (displaced Y2 does not drag Y ahead of A)
    g3_c1 = next(c for c in res.nodes["G3"].chromosomes if c.chr_id == "c1")
    assert g3_c1.msu_order == [x_bid, a_bid, y_bid]

    # Crown recovers intact X--A--Y CAR with zero conflicts
    assert res.nodes_result.nodes["Crown"].adjacency_conflicts == []
    assert any(
        ch in ([x_bid, a_bid, y_bid], [y_bid, a_bid, x_bid])
        for ch in res.nodes_result.nodes["Crown"].chromosomes
    )

    # events.py annotates both local satellite micro-inversions explicitly on terminal branches
    br_g1 = next(b for b in res.branches if b.child == "G1")
    br_g3 = next(b for b in res.branches if b.child == "G3")
    assert any(
        ev.get("kind") == "inversion"
        and ev.get("subtype") == "satellite_micro_inversion"
        and ev["satellite"]["satellite_block_id"] == s_bid
        and ev["satellite"]["host_block_id"] == a_bid
        for ev in br_g1.events
    )
    assert any(
        ev.get("kind") == "inversion"
        and ev.get("subtype") == "satellite_micro_inversion"
        and ev["satellite"]["kind"] == "displaced_satellite"
        and ev["satellite"]["satellite_block_id"] == y_bid
        and ev["satellite"]["relative_orientation"] == "inverted"
        for ev in br_g3.events
    )
    assert not any(ev.get("kind") == "family_loss" and s_bid in ev.get("families", ()) for ev in br_g1.events)


def test_split_noncontiguous_keeps_minor_satellite_run_attached_to_main_trunk():
    """_split_noncontiguous_sig_groups ignores tiny minor displaced runs without breaking balanced splits."""
    from collections import Counter
    from pancake.ancestral.contiguous import _split_noncontiguous_sig_groups

    refs = ["G1", "G2", "G3", "G4"]
    # Group A (A_main=300c, A_sat=30c) has A_sat displaced past B (150c) in G1 and G2 -> stays 1 group.
    raw_blocks = [
        (1320, "core", ("c1", "c1", "c1", "c1"), ["A_main", "A_sat"]),
        (600, "core", ("c1", "c1", "c2", "c2"), ["B1"]),
    ]
    fam_ref_pos = {
        "A_main": {g: ("c1", 100.0, "+", 300) for g in refs},
        "A_sat": {
            "G1": ("c1", 500.0, "-", 30),
            "G2": ("c1", 500.0, "-", 30),
            "G3": ("c1", 260.0, "+", 30),
            "G4": ("c1", 260.0, "+", 30),
        },
        "B1": {
            "G1": ("c1", 350.0, "+", 150),
            "G2": ("c1", 350.0, "+", 150),
            "G3": ("c2", 100.0, "+", 150),
            "G4": ("c2", 100.0, "+", 150),
        },
    }
    by_fam = {
        aid: {g: Counter({pos[0]: pos[3]}) for g, pos in gmap.items()}
        for aid, gmap in fam_ref_pos.items()
    }
    res_filt, audit_filt = _split_noncontiguous_sig_groups(
        raw_blocks, refs, fam_ref_pos, by_fam,
        satellite_interleaving_filter=True,
        nested_satellite_max_ratio=0.25,
        max_satellite_columns=120,
    )
    assert audit_filt["n_groups_split"] == 0
    assert audit_filt["n_satellite_interruptions_ignored"] == 2
    assert len(res_filt) == 2

    res_off, audit_off = _split_noncontiguous_sig_groups(
        raw_blocks, refs, fam_ref_pos, by_fam,
        satellite_interleaving_filter=False,
    )
    assert audit_off["n_groups_split"] == 1
    assert len(res_off) == 3


def test_multi_leaf_basal_outgroup_parity_across_ancestral_and_multigenome():
    """outgroup.py, multigenome/tree.py, and multigenome/pairing.py agree on 2- and 3-leaf basal outgroups."""
    from pancake.ancestral.outgroup import _basal_outgroup_leaves, _stem_outgroup_sisters
    from pancake.multigenome.pairing import _basal_outgroup_leaves as pairing_basal
    from pancake.multigenome.tree import SpeciesTree

    # 1. 2-leaf Sauropsida sister to mammalian clade (Damas 2022 geometry)
    nwk_2 = "((Gallus_gallus,Alligator_sinensis)Sauropsida,(Oan,(Mdo,(Hsa,Mmu)Eut)The)aMAM)Amniota;"
    t2 = TreeNode.from_newick(nwk_2)
    g2 = {"Gallus_gallus", "Alligator_sinensis", "Oan", "Mdo", "Hsa", "Mmu"}
    assert _basal_outgroup_leaves(t2, g2) == ["Gallus_gallus", "Alligator_sinensis"]
    assert pairing_basal(t2, g2) == ["Gallus_gallus", "Alligator_sinensis"]
    assert sorted(SpeciesTree(t2, g2).basal_outgroup_leaves()) == ["Alligator_sinensis", "Gallus_gallus"]

    # 2. Missing one leaf from 2-leaf outgroup clade still detects surviving outgroup leaf
    g2_partial = g2 - {"Alligator_sinensis"}
    assert _basal_outgroup_leaves(t2, g2_partial) == ["Gallus_gallus"]
    assert pairing_basal(t2, g2_partial) == ["Gallus_gallus"]

    # 3. 3-leaf strongly asymmetric basal outgroup clade vs 12 ingroup leaves
    in12 = ",".join(f"I{i}" for i in range(1, 13))
    nwk_3 = f"((O1,(O2,O3)O23)Out3,({in12})Ingroup)Root;"
    t3 = TreeNode.from_newick(nwk_3)
    g3 = {"O1", "O2", "O3"} | {f"I{i}" for i in range(1, 13)}
    assert _basal_outgroup_leaves(t3, g3) == ["O1", "O2", "O3"]
    assert pairing_basal(t3, g3) == ["O1", "O2", "O3"]
    assert sorted(SpeciesTree(t3, g3).basal_outgroup_leaves()) == ["O1", "O2", "O3"]
    sisters3 = _stem_outgroup_sisters(t3, g3)
    assert set(sisters3) == {"O1", "O2", "O3"}

    # 4. Balanced 3-vs-5 crown split must NOT be misclassified as a basal outgroup
    nwk_bal = "((A1,A2,A3)C1,(B1,B2,B3,B4,B5)C2)Root;"
    t_bal = TreeNode.from_newick(nwk_bal)
    g_bal = {"A1", "A2", "A3", "B1", "B2", "B3", "B4", "B5"}
    assert _basal_outgroup_leaves(t_bal, g_bal) == []
    assert pairing_basal(t_bal, g_bal) == []
    assert SpeciesTree(t_bal, g_bal).basal_outgroup_leaves() == frozenset()


def test_scaffold_detector_does_not_flag_chromosome_level_high_n_sister_clades():
    """Rule 2a protects high-n chromosome clades while Rule 2b still flags minority arm-scaffolds."""
    from collections import Counter
    from pancake.ancestral.contiguous import _detect_scaffold_genomes

    # 1. Marsupial-like bimodal high-n chromosome clades (full 7-marsupial and tight 4-dasyurid): NOT flagged
    seqs = {
        f"Mars{i}": Counter({f"c{j}": 2000 for j in range(7 + (i % 3))})
        for i in range(1, 8)
    }
    seqs["Homo_sapiens"] = Counter({f"c{j}": 650 for j in range(24)})
    seqs["Ornithorhynchus_anatinus"] = Counter({f"c{j}": 400 for j in range(31)})
    flagged, _ = _detect_scaffold_genomes(sorted(seqs), seqs)
    assert flagged == set()

    tight_mars = {
        f"Das{i}": Counter({f"c{j}": 2500 for j in range(7)})
        for i in range(1, 5)
    }
    tight_mars["Homo_sapiens"] = Counter({f"c{j}": 600 for j in range(23)})
    tight_mars["Ornithorhynchus_anatinus"] = Counter({f"c{j}": 470 for j in range(26)})
    flagged_tight, _ = _detect_scaffold_genomes(sorted(tight_mars), tight_mars)
    assert flagged_tight == set()

    # 2. Sunflower-like tight-cluster minority arm-scaffold (H_debilis n=28, L95=25, med=862
    #    against 3x n=17/L95=16 + Mikania n=19/L95=18): IS flagged via Rule 2b!
    sun_seqs = {
        "H_annuus": Counter({f"c{j}": 1875 for j in range(17)}),
        "H_anomalus": Counter({f"c{j}": 1410 for j in range(17)}),
        "H_argophyllus": Counter({f"c{j}": 1810 for j in range(17)}),
        "Mikania_micrantha": Counter({f"c{j}": 701 for j in range(19)}),
        "H_debilis": Counter({f"s{j}": 862 for j in range(28)}),
    }
    flagged_sun, audit_sun = _detect_scaffold_genomes(sorted(sun_seqs), sun_seqs)
    assert flagged_sun == {"H_debilis"}
    assert audit_sun["rules_triggered"] == ["tight_cluster_minority_outlier"]


def test_node_scoped_refinement_and_top_level_basal_outgroups(tmp_path: Path):
    """Top-level meta['basal_outgroups'] tracks multi-leaf outgroups and refine_nodes scopes alphabets cleanly."""
    from pancake.ancestral import reconstruct_node_scoped_karyotype

    run_dir = tmp_path / "mg_node_scope"
    (run_dir / "adjacency_plain").mkdir(parents=True)
    tree = "((Og1,Og2)OutClade,(Sister,((M1,M2)C1,(M3,M4)C2)Crown)DeepNode)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "test_node_scope", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    fields = [
        "atom_id", "genome", "chromosome", "start_order", "end_order",
        "n_columns", "orientation", "unit_status",
    ]
    rows = []

    def add(aid, g, c, s, e, nc=100):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": s, "end_order": e, "n_columns": nc,
            "orientation": "+", "unit_status": "segment",
        })

    # Crown (M1..M4): A+B+C fused on c1
    for g in ("M1", "M2", "M3", "M4"):
        add("A", g, "c1", 1, 100)
        add("B", g, "c1", 101, 200)
        add("C", g, "c1", 201, 300)
    # Sister: A on s1, B+C on s2
    add("A", "Sister", "s1", 1, 100)
    add("B", "Sister", "s2", 1, 100)
    add("C", "Sister", "s2", 101, 200)
    # 2-leaf basal OutClade (Og1, Og2): A, B, C on 3 separate chromosomes
    for g in ("Og1", "Og2"):
        add("A", g, "o1", 1, 100)
        add("B", g, "o2", 1, 100)
        add("C", g, "o3", 1, 100)

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    res = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(
            min_block_columns=80, min_locus_columns=30, clsb_merge=False,
            refine_nodes=("Root", "Crown"),
        ),
    )
    # Multi-leaf basal outgroup exposed at top level of result.meta
    assert res.meta["basal_outgroups"] == ["Og1", "Og2"]
    assert res.meta["ref_genome_selection"]["basal_outgroups"] == ["Og1", "Og2"]
    # Default run excludes Og1/Og2 -> Sister splits A vs (B+C) = 2 blocks
    assert len(res.msus) == 2

    # Node-scoped refinement on Root releases OutClade isolation -> all 3 blocks (A, B, C)
    refs = res.meta["node_scoped_refinements"]
    assert refs["Root"]["status"] == "refined"
    assert refs["Root"]["n_blocks"] == 3
    assert set(refs["Root"]["ref_genomes"]) == {"Og1", "Og2", "Sister", "M1", "M2", "M3", "M4"}

    # Node-scoped refinement on Crown scopes strictly to M1..M4 -> 1 unified crown block
    assert refs["Crown"]["status"] == "refined"
    assert refs["Crown"]["n_blocks"] == 1
    assert refs["Crown"]["n_chromosomes"] == 1
    assert set(refs["Crown"]["ref_genomes"]) == {"M1", "M2", "M3", "M4"}

    # Direct reconstruct_node_scoped_karyotype returns a full result colored on target_node
    root_scoped = reconstruct_node_scoped_karyotype(
        run_dir,
        "Root",
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30, clsb_merge=False),
    )
    assert root_scoped.meta["node_scoped_target"] == "Root"
    assert root_scoped.meta["basal_outgroups"] == []
    assert len(root_scoped.msus) == 3
    assert root_scoped.color_frame_node == "Root"


def test_split_noncontiguous_splits_conserved_interior_block_and_prevents_nested_orphan(tmp_path: Path):
    """Conserved A_L - S - A_R interleaving splits for CLSB and never turns S into a degree-0 orphan CAR."""
    from collections import Counter
    from pancake.ancestral.contiguous import _split_noncontiguous_sig_groups

    refs = ["G1", "G2", "G3", "G4", "G5", "G6"]
    # A_left (400c) and A_right (50c) are separated by S (60c) in ALL 6 references (0 contiguous).
    raw_blocks = [
        (2700, "core", ("c1",) * 6, ["A_left", "A_right"]),
        (300, "clade_partial", ("c1", "c1", "c1", "c1", "c1", None), ["S1"]),
    ]
    fam_ref_pos = {
        "A_left": {g: ("c1", 100.0, "+", 400) for g in refs},
        "S1": {g: ("c1", 320.0, "+", 60) for g in refs[:5]},
        "A_right": {g: ("c1", 400.0, "+", 50) for g in refs},
    }
    by_fam = {
        aid: {g: Counter({pos[0]: pos[3]}) for g, pos in gmap.items()}
        for aid, gmap in fam_ref_pos.items()
    }
    split_res, audit = _split_noncontiguous_sig_groups(
        raw_blocks, refs, fam_ref_pos, by_fam,
        satellite_interleaving_filter=True,
        nested_satellite_max_ratio=0.25,
        max_satellite_columns=120,
    )
    assert audit["n_groups_split"] == 1
    assert len(split_res) == 3

    # Also test Pass-2 conserved-nested orphan guard end-to-end when S sits inside A across all leaves
    run_dir = tmp_path / "mg_conserved_nested"
    (run_dir / "adjacency_plain").mkdir(parents=True)
    tree = "(Out,((G1,G2)C1,(G3,G4)C2)Crown)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "test_conserved_nested", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    fields = ["atom_id", "genome", "chromosome", "start_order", "end_order", "n_columns", "orientation", "unit_status"]
    rows = []
    for g in ("Out", "G1", "G2", "G3", "G4"):
        rows.append({"atom_id": "A1", "genome": g, "chromosome": "c1", "start_order": 1, "end_order": 200, "n_columns": 200, "orientation": "+", "unit_status": "segment"})
        if g != "Out":
            rows.append({"atom_id": "S1", "genome": g, "chromosome": "c1", "start_order": 210, "end_order": 245, "n_columns": 35, "orientation": "+", "unit_status": "segment"})
        rows.append({"atom_id": "A2", "genome": g, "chromosome": "c1", "start_order": 260, "end_order": 460, "n_columns": 200, "orientation": "+", "unit_status": "segment"})
    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    res = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(min_block_columns=120, min_locus_columns=30, clsb_merge=True, satellite_interleaving_filter=True),
    )
    assert len(res.nodes["Crown"].chromosomes) == 1


def test_scaffold_detector_rule2d_catches_tree_nested_scaffolds_while_protecting_outgroup_clades():
    """Rule 2d flags moderate-N50 scaffolds nested inside a low-n clade while protecting external high-n clades."""
    from collections import Counter
    from pancake.ancestral.contiguous import _detect_scaffold_genomes
    from pancake.sim.tree import TreeNode

    # Brassicaceae-like panel: 10 diploids (n=5..8), external Aethionema (n=11),
    # and 2 tree-nested scaffold assemblies (Conringia L95=14/n=17, Myagrum L95=19/n=25).
    tree = TreeNode.from_newick(
        "(Aethionema,((D1,(D2,(D3,D4))),((D5,D6),((D7,D8),((D9,D10),(Conringia,Myagrum))))));"
    )
    seqs = {
        "D1": Counter({f"c{j}": 4000 for j in range(5)}),
        "D2": Counter({f"c{j}": 3000 for j in range(6)}),
        "D3": Counter({f"c{j}": 2200 for j in range(7)}),
        "D4": Counter({f"c{j}": 2100 for j in range(7)}),
        "D5": Counter({f"c{j}": 2100 for j in range(7)}),
        "D6": Counter({f"c{j}": 2000 for j in range(7)}),
        "D7": Counter({f"c{j}": 2000 for j in range(8)}),
        "D8": Counter({f"c{j}": 1900 for j in range(8)}),
        "D9": Counter({f"c{j}": 2200 for j in range(8)}),
        "D10": Counter({f"c{j}": 2000 for j in range(8)}),
        "Aethionema": Counter({f"c{j}": 950 for j in range(11)}),
        "Conringia": Counter({**{f"s{j}": 900 for j in range(14)}, **{f"t{j}": 100 for j in range(3)}}),
        "Myagrum": Counter({**{f"s{j}": 800 for j in range(19)}, **{f"t{j}": 90 for j in range(6)}}),
    }
    flagged, audit = _detect_scaffold_genomes(sorted(seqs), seqs, tree_root=tree)
    assert flagged == {"Conringia", "Myagrum"}
    assert "tree_nested_minority_scaffold" in audit["rules_triggered"]

    # Marsupial-like tree: Homo (n=23) and Ornithorhynchus (n=26) are EXTERNAL to MRCA(marsupials)
    mars_tree = TreeNode.from_newick(
        "(Ornithorhynchus,(Homo,((M1,M2),(M3,(M4,(M5,(M6,M7)))))));"
    )
    mars_seqs = {
        f"M{i}": Counter({f"c{j}": 2200 for j in range(6 + (i % 3))})
        for i in range(1, 8)
    }
    mars_seqs["Homo"] = Counter({**{f"c{j}": 600 for j in range(20)}, **{f"x{j}": 80 for j in range(3)}})
    mars_seqs["Ornithorhynchus"] = Counter({**{f"c{j}": 470 for j in range(23)}, **{f"x{j}": 60 for j in range(3)}})
    flagged_mars, _ = _detect_scaffold_genomes(sorted(mars_seqs), mars_seqs, tree_root=mars_tree)
    assert flagged_mars == set()


def test_basal_outgroup_exact_signed_corroboration_recovers_deep_join_and_blocks_inverted(
    tmp_path: Path,
):
    """Basal outgroup physical directed macro-block joins missing from
    extremity_transitions.tsv are kept when >=2 non-basal genomes share the exact
    signed extremities, while opposite-orientation or 1-genome coincidences stay blocked."""
    run_dir = tmp_path / "mg_basal_signed"
    (run_dir / "adjacency_plain").mkdir(parents=True)
    tree = "(Out,((I1,I2)C1,(I3,I4)C2)Crown)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "test_basal_signed", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    fields = [
        "atom_id", "genome", "chromosome", "start_order", "end_order",
        "n_columns", "orientation", "unit_status",
    ]
    rows = []

    def add(aid, g, c, s, e, ori="+", nc=120):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": s, "end_order": e, "n_columns": nc,
            "orientation": ori, "unit_status": "segment",
        })

    # Three blocks A1, A2, A3; plus A4, A5 where Out has opposite orientation vs ingroup.
    # C1 (I1, I2) has A1(+)~A2(+); C2 (I3, I4) split A1 and A2; Out has A1(+)~A2(+)
    # (exact signed match to >=2 non-basal genomes, absent from extremity_transitions.tsv).
    # For A3~A4: I1 has A3(+)~A4(+), I2/I3/I4 split, Out has A3(+)~A4(+) (only 1 ingroup -> blocked).
    # For A5~A6: I1,I2 have A5(+)~A6(+), I3,I4 split, Out has A5(+)~A6(-) (inverted -> blocked).
    for g in ("I1", "I2"):
        add("A1", g, "c1", 1, 120, "+")
        add("A2", g, "c1", 121, 240, "+")
        add("A5", g, "c5", 1, 120, "+")
        add("A6", g, "c5", 121, 240, "+")
    for g in ("I3", "I4"):
        add("A1", g, "c1", 1, 120, "+")
        add("A2", g, "c2", 1, 120, "+")
        add("A5", g, "c5", 1, 120, "+")
        add("A6", g, "c6", 1, 120, "+")
    # A3, A4: only I1 joins them
    add("A3", "I1", "c3", 1, 120, "+")
    add("A4", "I1", "c3", 121, 240, "+")
    for g in ("I2", "I3", "I4"):
        add("A3", g, "c3", 1, 120, "+")
        add("A4", g, "c4", 1, 120, "+")
    # Outgroup: A1(+)~A2(+) (exact >=2), A3(+)~A4(+) (only 1 ingroup), A5(+)~A6(-) (inverted)
    add("A1", "Out", "o1", 1, 120, "+")
    add("A2", "Out", "o1", 121, 240, "+")
    add("A3", "Out", "o3", 1, 120, "+")
    add("A4", "Out", "o3", 121, 240, "+")
    add("A5", "Out", "o5", 1, 120, "+")
    add("A6", "Out", "o5", 121, 240, "-")

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    # Empty extremity_transitions.tsv simulates deep divergence breaking atom-boundary entries
    with (run_dir / "adjacency_plain" / "extremity_transitions.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=["transition_id", "end_a", "end_b", "n_support_genomes", "independent_clades", "support_genomes"],
            delimiter="\t",
        )
        w.writeheader()

    res = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(
            min_block_columns=100,
            min_locus_columns=80,
            clsb_merge=False,
            signed_outgroup_corroboration=True,
        ),
    )
    atom_to_blk = {a: m["msu_id"] for m in res.msus for a in m["atom_ids"]}
    b1, b2 = atom_to_blk["A1"], atom_to_blk["A2"]
    b3, b4 = atom_to_blk["A3"], atom_to_blk["A4"]
    b5, b6 = atom_to_blk["A5"], atom_to_blk["A6"]
    crown_adjs = res.nodes_result.nodes["Crown"].adjacencies
    # Exact signed match to >=2 ingroups (A1~A2) polarizes Crown!
    assert frozenset((b1, b2)) in crown_adjs
    # 1-ingroup-only (A3~A4) and inverted outgroup (A5~A6) stay unpolarized (open)!
    assert frozenset((b3, b4)) not in crown_adjs
    assert frozenset((b5, b6)) not in crown_adjs


def test_spanning_corroboration_uses_dominant_exterior_run_boundaries(tmp_path: Path):
    """Exterior dominant-run boundaries of multi-run blocks emit spanning markers,
    while interior/interleaved or minority-satellite boundaries remain excluded."""
    from pancake.ancestral.outgroup import _spanning_outgroup_corroboration

    coll_dir = tmp_path / "coll"
    coll_dir.mkdir()
    # Build atoms on (G1, c1):
    #   [B1_sat (4 genes)] [B9 (10 genes)] [B1_dom (16 genes)] [B2_dom (16 genes)] [B3_sat (4 genes)] [B4 (10 genes)] [B3_dom (16 genes)]
    # Boundary B1_dom -> B2_dom is exterior (last B1, first B2) and dominant (>=50% each) -> MUST emit marker.
    # Boundary B1_sat -> B9 is interior/minority -> MUST NOT emit marker.
    # Boundary B2_dom -> B3_sat is minority for B3 (4 < 10) -> MUST NOT emit marker.
    def _genes(prefix: str, n: int) -> str:
        return json.dumps([[i + 1, f"{prefix}_{i + 1}"] for i in range(n)])

    atoms = [
        {"atom_id": "a1s", "genome": "G1", "chromosome": "c1", "start_order": "1", "end_order": "4", "genes": _genes("g1s", 4)},
        {"atom_id": "a9", "genome": "G1", "chromosome": "c1", "start_order": "5", "end_order": "14", "genes": _genes("g9", 10)},
        {"atom_id": "a1d", "genome": "G1", "chromosome": "c1", "start_order": "15", "end_order": "30", "genes": _genes("g1d", 16)},
        {"atom_id": "a2d", "genome": "G1", "chromosome": "c1", "start_order": "31", "end_order": "46", "genes": _genes("g2d", 16)},
        {"atom_id": "a3s", "genome": "G1", "chromosome": "c1", "start_order": "47", "end_order": "50", "genes": _genes("g3s", 4)},
        {"atom_id": "a4", "genome": "G1", "chromosome": "c1", "start_order": "51", "end_order": "60", "genes": _genes("g4", 10)},
        {"atom_id": "a3d", "genome": "G1", "chromosome": "c1", "start_order": "61", "end_order": "76", "genes": _genes("g3d", 16)},
    ]
    fam_to_blk = {"a1s": "B1", "a1d": "B1", "a9": "B9", "a2d": "B2", "a3s": "B3", "a3d": "B3", "a4": "B4"}
    valid_by_loc = {("G1", "c1"): {"B1", "B2", "B3", "B4", "B9"}}
    ori_by_loc = {("G1", "c1"): {"B1": "+", "B2": "+", "B3": "+", "B4": "+", "B9": "+"}}
    cands = {
        frozenset(("B1", "B2")),
        frozenset(("B1", "B9")),
        frozenset(("B2", "B3")),
    }
    # Write G1__Out.coll with one collinear block spanning ALL of c1 -> Out o1
    lines = ["# Alignment 1: score=1000 pvalue=0.0 N=76 c1&o1 plus\n"]
    idx = 1
    for pref, cnt in (("g1s", 4), ("g9", 10), ("g1d", 16), ("g2d", 16), ("g3s", 4), ("g4", 10), ("g3d", 16)):
        for k in range(1, cnt + 1):
            lines.append(f"{pref}_{k}\t{idx}\tog_{idx}\t{idx}\t1\n")
            idx += 1
    (coll_dir / "G1__Out.coll").write_text("".join(lines), encoding="utf-8")

    corrob, audit = _spanning_outgroup_corroboration(
        coll_dir,
        atoms,
        fam_to_blk,
        valid_by_loc,
        cands,
        {"Out"},
        block_ori_by_loc=ori_by_loc,
        seed_genomes_by_outgroup={"Out": {"G1"}},
    )
    assert frozenset(("B1", "B2")) in corrob
    assert frozenset(("B1", "B9")) not in corrob
    assert frozenset(("B2", "B3")) not in corrob
    assert [[["B1", "t"], ["B2", "h"]]] == audit["corroborated_directed"]


def test_diploid_paralog_shadow_does_not_suppress_physical_adjacency(tmp_path: Path):
    """On a diploid leaf, a below-threshold paralog shadow of block M already
    validly placed on another chromosome must not suppress physical adjacency A~B,
    whereas a genuinely absent below-threshold block U still prevents shortcuts."""
    run_dir = tmp_path / "mg_shadow"
    (run_dir / "adjacency_plain").mkdir(parents=True)
    tree = "(Out,((G1,G2)C1,(G3,G4)C2)Crown)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "test_shadow", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    fields = [
        "atom_id", "genome", "chromosome", "start_order", "end_order",
        "n_columns", "orientation", "unit_status",
    ]
    rows = []

    def add(aid, g, c, s, e, nc=120):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": s, "end_order": e, "n_columns": nc,
            "orientation": "+", "unit_status": "segment",
        })

    # Blocks A, B, M, X, Y, U:
    # - In G1, G2: A~B on c1, M on c2 (plus tiny 5-col paralog shadow of M between A and B on c1 in G1!)
    # - In G3, G4: A on c1, B on c3, M on c2
    # - For X, U, Y: G1 has X (1..120), below-threshold U (125..130, nc=5, absent from G1 valid fams), Y (140..260);
    #   G2/G3/G4 have X, U, Y validly on c4. G1 must NOT emit false shortcut X~Y!
    for g in ("Out", "G1", "G2"):
        add("A", g, "c1", 1, 120, 120)
        add("B", g, "c1", 150, 270, 120)
        add("M", g, "c2", 1, 120, 120)
    add("M", "G1", "c1", 125, 130, 5)  # tiny paralog shadow of M on c1 in G1
    for g in ("G3", "G4"):
        add("A", g, "c1", 1, 120, 120)
        add("B", g, "c3", 1, 120, 120)
        add("M", g, "c2", 1, 120, 120)
    for g in ("Out", "G2", "G3", "G4"):
        add("X", g, "c4", 1, 120, 120)
        add("U", g, "c4", 121, 240, 120)
        add("Y", g, "c4", 241, 360, 120)
    add("X", "G1", "c4", 1, 120, 120)
    add("U", "G1", "c4", 125, 130, 5)  # genuinely absent from G1 valid fams
    add("Y", "G1", "c4", 140, 260, 120)

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    res = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(min_block_columns=100, min_locus_columns=45, clsb_merge=False),
    )
    atom_to_blk = {a: m["msu_id"] for m in res.msus for a in m["atom_ids"]}
    ba, bb = atom_to_blk["A"], atom_to_blk["B"]
    bx, by = atom_to_blk["X"], atom_to_blk["Y"]
    g1_adjs = res.nodes_result.nodes["G1"].adjacencies
    assert frozenset((ba, bb)) in g1_adjs
    assert frozenset((bx, by)) not in g1_adjs


def test_inject_free_leaf_adjacencies_polyploid_cap2_no_double_counting():
    """Polyploid cap=2 extremity with 2 non-competing eligible candidates must
    accept both instead of double-counting ext_deg + ext_demand after the first."""
    from pancake.ancestral.contiguous import _inject_free_leaf_adjacencies

    leaf_adjs: set = set()
    j1 = canonical_directed_adjacency(("A", "t"), ("B", "h"))
    j2 = canonical_directed_adjacency(("A", "t"), ("C", "h"))
    injected, stats = _inject_free_leaf_adjacencies(
        leaf_adjs,
        [j1, j2],
        is_polyploid=True,
        copy_caps={"A": 2, "B": 1, "C": 1},
    )
    assert injected == {j1, j2}
    assert stats["n_injected"] == 2
    assert stats["n_skipped_competing_injection"] == 0


def test_internal_branch_wgd_and_wgt_propagate_to_descendant_leaves(tmp_path: Path):
    """internal-branch WGT propagates to descendant leaves while shared ingroup-root WGD keeps diploid refs intact."""
    from pancake.ancestral.contiguous import _resolved_leaf_ploidy
    from pancake.family.epoch import PloidyModel, WGDEvent

    # Case 1: Subclade 3x WGT (Brassicaceae -> Brassica) propagates to Brapa & Boleracea
    tree_wgt = TreeNode.from_newick("(Out,((Dip1,Dip2)DipClade,(Brapa,Boleracea)Brassica)Crown)Root;")
    pm_wgt = PloidyModel((WGDEvent("Crown", "Brassica", "WGT", "Br_alpha", 3, "test"),))
    rel, cum, poly = _resolved_leaf_ploidy(
        tree_wgt, pm_wgt, ["Out", "Dip1", "Dip2", "Brapa", "Boleracea"], {"Out"}
    )
    assert cum == {"Boleracea": 3, "Brapa": 3, "Dip1": 1, "Dip2": 1, "Out": 1}
    assert rel == {"Boleracea": 3, "Brapa": 3, "Dip1": 1, "Dip2": 1, "Out": 1}
    assert poly == {"Brapa", "Boleracea"}

    # Case 2: Shared ingroup-root WGD (Poales -> AGK12) + terminal Zm WGD
    tree_grass = TreeNode.from_newick("(Ananas,((Os,Bd)BOP,(Sb,Zm)Pan)AGK12)Poales;")
    pm_grass = PloidyModel((
        WGDEvent("Poales", "AGK12", "WGD", "rho", 2, "test"),
        WGDEvent("Pan", "Zm", "WGD", "zm_alpha", 2, "test"),
    ))
    rel_g, cum_g, poly_g = _resolved_leaf_ploidy(
        tree_grass, pm_grass, ["Ananas", "Os", "Bd", "Sb", "Zm"], {"Ananas"}
    )
    assert cum_g == {"Ananas": 1, "Bd": 2, "Os": 2, "Sb": 2, "Zm": 4}
    assert rel_g == {"Ananas": 1, "Bd": 1, "Os": 1, "Sb": 1, "Zm": 2}
    assert poly_g == {"Zm"}


def test_medoid_pre_reconstruction_is_invariant_to_species_renaming_and_inverted_first_genome(tmp_path: Path):
    """default medoid order applies BEFORE projection/orientation/Sankoff and is invariant to genome renaming."""
    def _run_with_names(name_map: dict[str, str], sub: str):
        run_dir = tmp_path / sub
        (run_dir / "adjacency_plain").mkdir(parents=True)
        o, g1, g2, g3, g4 = (name_map[k] for k in ("Out", "G1", "G2", "G3", "G4"))
        tree = f"({o}:1,(({g1}:1,{g2}:1)C1:1,({g3}:1,{g4}:1)C2:1)Crown:1)Root;"
        (run_dir / "run_manifest.json").write_text(
            json.dumps({"run_id": sub, "parameters": {"tree_newick": tree}}),
            encoding="utf-8",
        )
        fields = ["atom_id", "genome", "chromosome", "start_order", "end_order", "n_columns", "orientation", "unit_status"]
        rows = []

        def add(aid, g, c, s, e, nc=40, ori="+"):
            rows.append({
                "atom_id": aid, "genome": g, "chromosome": c,
                "start_order": s, "end_order": e, "n_columns": nc,
                "orientation": ori, "unit_status": "segment",
            })

        # G1 has a large internal inversion [a3, a2, a1, a4] inside Block A!
        # G2, G3, G4 all share the true ancestral order [a1, a2, a3, a4].
        # Block B = [b1, b2] is fused to A(+) in C1 (G1, G2) and separate in C2 (G3, G4).
        # Regardless of whether G1 is named 'AAA_inv' (alphabetically first!) or 'ZZZ_inv',
        # medoid must pick [a1, a2, a3, a4] BEFORE orientation so G1 is oriented '+' consistently.
        inv_seq = [("a3", "-"), ("a2", "-"), ("a1", "-"), ("a4", "+")]
        std_seq = [("a1", "+"), ("a2", "+"), ("a3", "+"), ("a4", "+")]
        for k, seq in (("G1", inv_seq), ("G2", std_seq), ("G3", std_seq), ("G4", std_seq), ("Out", std_seq)):
            gn = name_map[k]
            cur = 1
            for aid, ori in seq:
                add(aid, gn, "c1", cur, cur + 39, 40, ori)
                cur += 40
            if k in ("G1", "G2"):
                add("b1", gn, "c1", cur, cur + 39, 40, "+")
                add("b2", gn, "c1", cur + 40, cur + 79, 40, "+")
            else:
                add("b1", gn, "c2", 1, 40, 40, "+")
                add("b2", gn, "c2", 41, 80, 40, "+")

        with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
            w.writeheader()
            w.writerows(rows)
        return reconstruct_contiguous_karyotypes(
            run_dir,
            config=KaryotypeConfig(min_block_columns=100, min_locus_columns=40, clsb_merge=False),
        )

    res_a = _run_with_names(
        {"Out": "Out", "G1": "AAA_inv", "G2": "MMM_ref2", "G3": "NNN_ref3", "G4": "PPP_ref4"},
        "perm_a",
    )
    res_b = _run_with_names(
        {"Out": "Z_Out", "G1": "ZZZ_inv", "G2": "A_ref2", "G3": "B_ref3", "G4": "C_ref4"},
        "perm_b",
    )
    # Block atom order & canonical orientation must pick [a1, a2, a3, a4] in BOTH permutations
    a_blk_a = next(m for m in res_a.msus if "a1" in m["atom_ids"])
    a_blk_b = next(m for m in res_b.msus if "a1" in m["atom_ids"])
    assert a_blk_a["atom_ids"] == ["a1", "a2", "a3", "a4"]
    assert a_blk_b["atom_ids"] == ["a1", "a2", "a3", "a4"]
    assert a_blk_a["msu_id"] == a_blk_b["msu_id"]
    for nid in ("Root", "Crown", "C1", "C2"):
        assert res_a.nodes_result.nodes[nid].chromosomes == res_b.nodes_result.nodes[nid].chromosomes
        assert (
            res_a.nodes_result.nodes[nid].directed_adjacencies
            == res_b.nodes_result.nodes[nid].directed_adjacencies
        )


def test_explicit_outgroups_override_and_no_outgroup_disable(tmp_path: Path):
    """explicit outgroups=() disables asymmetric basal-clade exile; explicit outgroups=(...) overrides."""
    run_dir = tmp_path / "mg_og_explicit"
    (run_dir / "adjacency_plain").mkdir(parents=True)
    # Asymmetric ingroup-only tree: 2-leaf Afrotheria sister to 5-leaf Boreoeutheria
    tree = "((Afr1,Afr2)Afrotheria,((Bor1,Bor2)B1,(Bor3,(Bor4,Bor5)B45)B2)Boreo)Eutheria;"
    genomes = ["Afr1", "Afr2", "Bor1", "Bor2", "Bor3", "Bor4", "Bor5"]
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "test_og_explicit", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    fields = ["atom_id", "genome", "chromosome", "start_order", "end_order", "n_columns", "orientation", "unit_status"]
    rows = [
        {"atom_id": "X1", "genome": g, "chromosome": "c1", "start_order": 1, "end_order": 100, "n_columns": 100, "orientation": "+", "unit_status": "segment"}
        for g in genomes
    ]
    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    res_auto = reconstruct_contiguous_karyotypes(
        run_dir, config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30)
    )
    assert res_auto.meta["basal_outgroups"] == ["Afr1", "Afr2"]
    assert res_auto.meta["ref_genome_selection"]["outgroup_mode"] == "auto"

    res_disabled = reconstruct_contiguous_karyotypes(
        run_dir, config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30, outgroups=())
    )
    assert res_disabled.meta["basal_outgroups"] == []
    assert set(res_disabled.meta["ref_genomes"]) == set(genomes)
    assert res_disabled.meta["ref_genome_selection"]["outgroup_mode"] == "disabled"

    res_explicit = reconstruct_contiguous_karyotypes(
        run_dir, config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30, outgroups=("Bor5",))
    )
    assert res_explicit.meta["basal_outgroups"] == ["Bor5"]
    assert "Bor5" not in res_explicit.meta["ref_genomes"]
    assert res_explicit.meta["ref_genome_selection"]["outgroup_mode"] == "explicit"


def test_scope_panel_ploidy_is_in_memory_without_temp_files(tmp_path: Path):
    """_scope_panel_ploidy must not leak temporary files into /tmp."""
    from pancake.ancestral.outgroup import _scope_panel_ploidy
    from pancake.family.epoch import PloidyModel, WGDEvent

    src = tmp_path / "ploidy.tsv"
    src.write_text("parent_node\tchild_node\tevent\tepoch\tcopies\tsource\n", encoding="utf-8")
    pm = PloidyModel((
        WGDEvent("Root", "Crown", "WGD", "old", 2, "t"),
        WGDEvent("Crown", "LeafA", "WGD", "young", 2, "t"),
    ))
    resolved, scoped_model, note = _scope_panel_ploidy(src, pm, "Crown")
    assert resolved == src
    assert scoped_model is not None
    assert [e.child_node for e in scoped_model.events] == ["LeafA"]
    assert note is not None and len(note["dropped_events"]) == 1








