#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Tests for directed signed-extremity reconstruction."""

from __future__ import annotations

from pancake.ancestral import (
    canonical_directed_adjacency,
    directed_adjacencies_from_oriented,
    reconstruct_directed_nodes,
)


def test_directed_nodes_classifies_inversion_without_false_fusions():
    """An intrachromosomal inversion flips extremity joins into an atomic 2-break inversion."""
    tree = "((A:1,B:1)AB:1,C:1)Root;"
    oriented = {
        "A": [[("X", "+"), ("Z", "-"), ("Y", "-"), ("W", "+")]],
        "B": [[("X", "+"), ("Y", "+"), ("Z", "+"), ("W", "+")]],
        "C": [[("X", "+"), ("Y", "+"), ("Z", "+"), ("W", "+")]],
    }
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=directed_adjacencies_from_oriented(oriented),
        leaf_families={g: {"X", "Y", "Z", "W"} for g in oriented},
    )
    assert res.nodes["AB"].chromosomes == [["W", "Z", "Y", "X"]]
    assert res.nodes["AB"].oriented_chromosomes == [[("W", "-"), ("Z", "-"), ("Y", "-"), ("X", "-")]]
    ab_to_a = [ev for ev in res.events if ev.parent == "AB" and ev.child == "A"]
    assert [ev.kind for ev in ab_to_a] == ["inversion"]
    assert sorted(ab_to_a[0].families) == ["W", "X", "Y", "Z"]


def test_directed_nodes_classifies_rct_as_atomic_two_break():
    """An interchromosomal reciprocal translocation is classified as a single atomic rct."""
    tree = "((A:1,B:1)AB:1,C:1)Root;"
    oriented = {
        "A": [[("M1", "+"), ("M4", "+")], [("M3", "+"), ("M2", "+")]],
        "B": [[("M1", "+"), ("M2", "+")], [("M3", "+"), ("M4", "+")]],
        "C": [[("M1", "+"), ("M2", "+")], [("M3", "+"), ("M4", "+")]],
    }
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=directed_adjacencies_from_oriented(oriented),
        leaf_families={g: {"M1", "M2", "M3", "M4"} for g in oriented},
    )
    assert sorted(res.nodes["AB"].chromosomes) == [["M1", "M2"], ["M3", "M4"]]
    ab_to_a = [ev for ev in res.events if ev.parent == "AB" and ev.child == "A"]
    assert [ev.kind for ev in ab_to_a] == ["rct"]
    assert sorted(ab_to_a[0].families) == ["M1", "M2", "M3", "M4"]


def test_directed_nodes_prevents_false_undirected_extremity_collision():
    """Different extremity joins on the same block pair do not collide as a shared ancestral edge."""
    tree = "((Fve:1,(Ppe:1,Mdo:1)Spir:1)Ros:1,Vvi:1)Root;"
    leaf_dir = {
        "Fve": {canonical_directed_adjacency(("M1", "t"), ("M2", "h"))},
        "Ppe": set(),
        "Mdo": set(),
        "Vvi": {canonical_directed_adjacency(("M1", "h"), ("M2", "t"))},
    }
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=leaf_dir,
        leaf_families={g: {"M1", "M2"} for g in leaf_dir},
        dollo_tiebreak=False,
    )
    assert sorted(res.nodes["Ros"].chromosomes) == [["M1"], ["M2"]]


def test_directed_nodes_events_use_only_adjacencies_accepted_into_cars():
    """A losing extremity competitor is audited, not emitted as a root-to-leaf fission."""
    xy = canonical_directed_adjacency(("X", "t"), ("Y", "h"))
    xz = canonical_directed_adjacency(("X", "t"), ("Z", "h"))
    res = reconstruct_directed_nodes(
        "((A:1,B:1)AB:1,(D:1,E:1)DE:1,C:1)Root;",
        leaf_directed_adjacencies={
            "A": {xy, xz},
            "B": {xy, xz},
            "D": {xy, xz},
            "E": {xy, xz},
            "C": {xy},
        },
        leaf_families={g: {"X", "Y", "Z"} for g in ("A", "B", "D", "E", "C")},
    )

    root = res.nodes["Root"]
    assert root.proposed_directed_adjacencies == {xy, xz}
    assert root.directed_adjacencies == {xy}
    assert len(root.adjacency_conflicts) == 1
    conflict = root.adjacency_conflicts[0]
    assert conflict["reason"] == "extremity_degree_conflict"
    assert conflict["adjacency"] == [["X", "t"], ["Z", "h"]]
    assert conflict["accepted_alternatives"] == [[["X", "t"], ["Y", "h"]]]
    assert not [ev for ev in res.events if ev.parent == "Root" and ev.child == "C"]
    assert res.adjacency_conflicts


def test_directed_nodes_reports_copy_conflict_without_wgd_scope():
    res = reconstruct_directed_nodes(
        "(A:1,B:1)Root;",
        leaf_directed_adjacencies={"A": set(), "B": set()},
        leaf_families={"A": {"X"}, "B": {"X"}},
        leaf_copy_counts={"A": {"X": 2}, "B": {"X": 2}},
    )

    conflict = next(
        row for row in res.nodes["Root"].adjacency_conflicts
        if row["reason"] == "copy_conflict"
    )
    assert conflict["family"] == "X"
    assert conflict["observed_copies"] == 2
    assert conflict["wgd_scope"] is False


def test_directed_nodes_clade_weights_and_preserves_exact_ties():
    """Oversampled clades cannot outvote sister clades; exact ties stay open and audited."""
    xy = canonical_directed_adjacency(("X", "t"), ("Y", "h"))
    xz = canonical_directed_adjacency(("X", "t"), ("Z", "h"))

    # Big clade (5 leaves): 5/5 have xz, 3/5 have xy; Small (1 leaf) has both; C (1 leaf) has xy.
    # Both xy and xz are proposed ON at Root by Sankoff.
    # Raw leaf counts favor xz (6 vs 5), while clade-normalized weights favor xy (2.6 vs 2.0).
    res = reconstruct_directed_nodes(
        "((A1:1,A2:1,A3:1,A4:1,A5:1)Big:1,B1:1,C:1)Root;",
        leaf_directed_adjacencies={
            "A1": {xy, xz}, "A2": {xy, xz}, "A3": {xy, xz}, "A4": {xz}, "A5": {xz},
            "B1": {xy, xz}, "C": {xy},
        },
        leaf_families={g: {"X", "Y", "Z"} for g in ("A1", "A2", "A3", "A4", "A5", "B1", "C")},
    )
    assert res.nodes["Root"].proposed_directed_adjacencies == {xy, xz}
    assert res.nodes["Root"].directed_adjacencies == {xy}
    assert any(c["reason"] == "extremity_degree_conflict" for c in res.nodes["Root"].adjacency_conflicts)

    # Exact symmetric tie (2.0 vs 2.0 at Root): neither competitor may be forced alphabetically.
    tied = reconstruct_directed_nodes(
        "((A:1,B:1)AB:1,(C:1,D:1)CD:1)Root;",
        leaf_directed_adjacencies={
            "A": {xy, xz}, "B": {xy, xz}, "C": {xy, xz}, "D": {xy, xz},
        },
        leaf_families={g: {"X", "Y", "Z"} for g in ("A", "B", "C", "D")},
    )
    assert tied.nodes["Root"].directed_adjacencies == set()
    assert len(tied.nodes["Root"].adjacency_conflicts) == 2


def test_directed_nodes_classifies_multi_block_terminal_inversion() -> None:
    """Flipping a 2-block terminal suffix emits one 1-break inversion instead of fission+fusion."""
    tree = "((A:1,B:1)AB:1,C:1)Root;"
    oriented = {
        "A": [[("B1", "+"), ("B3", "-"), ("B2", "-")]],  # terminal suffix [B2+, B3+] flipped
        "B": [[("B1", "+"), ("B2", "+"), ("B3", "+")]],
        "C": [[("B1", "+"), ("B2", "+"), ("B3", "+")]],
    }
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=directed_adjacencies_from_oriented(oriented),
        leaf_families={g: {"B1", "B2", "B3"} for g in oriented},
    )
    ab_to_a = [ev for ev in res.events if ev.parent == "AB" and ev.child == "A"]
    assert [ev.kind for ev in ab_to_a] == ["inversion"]
    assert "1-break terminal inversion" in ab_to_a[0].detail


def test_directed_nodes_preserves_unpolarized_intrachromosomal_inversion_tie() -> None:
    """When parent provides no relative-sign polarization for M, Pass 2c leaves the tie open (Rule #7)."""
    tree = "(((C1:1,C2:1)Mid:1,Out1:1)Inner:1,Out2:1)Root;"
    oriented = {
        "C1": [[("U", "+"), ("M", "+"), ("V", "+")]],
        "C2": [[("U", "+"), ("M", "-"), ("V", "+")]],
        "Out1": [[("U", "+")], [("M", "+")], [("V", "+")]],
        "Out2": [[("U", "+")], [("M", "+")], [("V", "+")]],
    }
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=directed_adjacencies_from_oriented(oriented),
        leaf_families={g: {"U", "M", "V"} for g in oriented},
    )
    # No ancestor links M with U or V -> exact symmetric tie -> must stay open at Mid!
    assert len(res.nodes["Mid"].chromosomes) == 3




def test_corroborated_join_resolves_tie_without_forcing_every_leaf():
    """External positive evidence arbitrates ancestors while observed negatives stay observed."""
    join = canonical_directed_adjacency(("A", "t"), ("B", "h"))
    kwargs = dict(
        tree_newick="(Out,(G1,G2)Crown)Root;",
        leaf_directed_adjacencies={"Out": set(), "G1": {join}, "G2": set()},
        leaf_families={g: {"A", "B"} for g in ("Out", "G1", "G2")},
        positive_only_leaves=["Out"],
    )
    bare = reconstruct_directed_nodes(**kwargs)
    corroborated = reconstruct_directed_nodes(
        **kwargs,
        corroborated_directed={join},
    )

    assert bare.nodes["Crown"].chromosomes == [["A"], ["B"]]
    assert corroborated.nodes["Crown"].chromosomes == [["A", "B"]]
    assert corroborated.nodes["Crown"].directed_adjacencies == {join}
    assert corroborated.nodes["G2"].directed_adjacencies == set()


def test_staged_dollo_recovers_multi_clade_join_lost_in_nested_ties_without_mrca_overshoot():
    """Staged asymmetric Dollo (2:1 -> 3:1) recovers signed joins conserved across
    multiple clades that unit-cost 1:1 Sankoff drops, without ever pulling a
    single-clade derived join above its MRCA."""
    tree = "(Out,((A1,A2)CladeA,((B1,B2)CladeB,(C1,C2)CladeC)CladeBC)Crown)Root;"
    xy = canonical_directed_adjacency(("X", "t"), ("Y", "h"))
    zw = canonical_directed_adjacency(("Z", "t"), ("W", "h"))
    leaves = ("Out", "A1", "A2", "B1", "B2", "C1", "C2")
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies={
            "Out": set(),
            "A1": {xy},
            "A2": set(),
            "B1": {xy, zw},
            "B2": {zw},
            "C1": {xy},
            "C2": set(),
        },
        leaf_families={g: {"X", "Y", "Z", "W"} for g in leaves},
    )
    # Multi-clade conserved join xy (present in CladeA, CladeB, CladeC) is recovered
    # at Crown and CladeBC, while Root (strictly above MRCA of carriers) stays False.
    assert xy in res.nodes["Crown"].directed_adjacencies
    assert xy in res.nodes["CladeBC"].directed_adjacencies
    assert xy not in res.nodes["Root"].directed_adjacencies
    # Single-clade join zw (only CladeB) never leaks above CladeB.
    assert zw in res.nodes["CladeB"].directed_adjacencies
    assert zw not in res.nodes["CladeBC"].directed_adjacencies
    assert zw not in res.nodes["Crown"].directed_adjacencies
    assert zw not in res.nodes["Root"].directed_adjacencies


def test_pass2_corroborated_outgroup_joins_polarize_internal_ancestor_without_mutating_leaf():
    """Validated per-outgroup spanning corroboration polarizes free ancestral
    extremities in Pass 2 even when occupied leaf extremities veto leaf injection."""
    tree = "(Out1,(Out2,((M1,M2)Meta,(E1,E2)Eut)Theria)Mam)Root;"
    xy = canonical_directed_adjacency(("X", "t"), ("Y", "h"))
    xz = canonical_directed_adjacency(("X", "t"), ("Z", "h"))
    xw = canonical_directed_adjacency(("X", "t"), ("W", "h"))
    leaves = ("Out1", "Out2", "M1", "M2", "E1", "E2")
    l_dir = {
        "Out1": set(),
        "Out2": {xw},  # X:t occupied on Out2 -> physical leaf graph must stay {xw}
        "M1": {xz},
        "M2": {xz},
        "E1": {xy},
        "E2": {xy},
    }
    l_fams = {g: {"X", "Y", "Z", "W"} for g in leaves}

    bare = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=l_dir,
        leaf_families=l_fams,
        positive_only_leaves=["Out1"],
        corroborated_directed={xy},
    )
    # Without per-outgroup evidence, Out2 votes False -> Mam is strictly False -> Theria stays open!
    assert xy not in bare.nodes["Theria"].directed_adjacencies

    pol = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=l_dir,
        leaf_families=l_fams,
        positive_only_leaves=["Out1"],
        corroborated_directed={xy},
        corroborated_outgroup_joins={"Out2": {xy}},
    )
    assert xy in pol.nodes["Theria"].directed_adjacencies
    assert xy in pol.nodes["Mam"].directed_adjacencies
    # Out2's physical leaf graph stays completely unmodified.
    assert pol.nodes["Out2"].directed_adjacencies == {xw}


def test_pass2a_stage4_recovers_deep_caterpillar_multi_clade_and_rejects_single_leaf_homoplasy():
    """Stage 4 (6:1, >=2 multi-species sides) bridges deep caterpillar losses
    connecting two >=2-species clades while rejecting 1+2 single-leaf homoplasy
    and never lifting above the carriers' MRCA."""
    tree = (
        "(Out,(Afro,("
        "(L0,((L1,L2)LC1,(L3,(L4,L5)LP)LZ)LF)Laur,"
        "((G0,(G1,(G2,G3)GM)GR)Glires,(P0,(P1,(P2,(P3,P4)HUC)GAP)CAT)SIM)EUA"
        ")BOR)EUT)Root;"
    )
    ab = canonical_directed_adjacency(("A", "t"), ("B", "h"))
    cd = canonical_directed_adjacency(("C", "t"), ("D", "h"))
    leaves = (
        "Out", "Afro",
        "L0", "L1", "L2", "L3", "L4", "L5",
        "G0", "G1", "G2", "G3", "P0", "P1", "P2", "P3", "P4",
    )
    # A:t~B:h carried by 2+2=4 Laurasiatheria (L1,L2,L4,L5) + 3 GAP (P2,P3,P4),
    # with 5 scattered losses along the spine (L0, L3, Glires, P0, P1) -> fails 3:1
    # (1+5 losses vs 2 gains+1 loss) but passes Stage 4 (sides [4, 3] at BOR).
    # C:t~D:h carried by 1 nested Glires leaf (G1) + 2 CAT (P1, P2) -> fails 3:1
    # (4 losses) and MUST also be rejected by Stage 4 (only 1 carrier on Glires side).
    ab_carriers = {"L1", "L2", "L4", "L5", "P2", "P3", "P4"}
    cd_carriers = {"G1", "P1", "P2"}
    l_dir = {
        g: ({ab} if g in ab_carriers else set()) | ({cd} if g in cd_carriers else set())
        for g in leaves
    }
    l_fams = {g: {"A", "B", "C", "D"} for g in leaves}

    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=l_dir,
        leaf_families=l_fams,
        positive_only_leaves=["Out"],
    )
    for nid in ("BOR", "Laur", "EUA", "SIM", "CAT", "GAP", "HUC"):
        assert ab in res.nodes[nid].directed_adjacencies, nid
    # Strictly bounded <= MRCA(carriers) = BOR: must never leak to EUT or Root.
    assert ab not in res.nodes["EUT"].directed_adjacencies
    assert ab not in res.nodes["Root"].directed_adjacencies
    # 1+2 single-leaf homoplasy (G0 + P1,P2) must NOT be accepted at EUA.
    assert cd not in res.nodes["EUA"].directed_adjacencies


def test_pass2c_terminal_inversion_polarity_polarized_vs_unpolarized():
    """Pass 2c resolves terminal single-block inversions when an ancestor strictly
    polarizes the relative strand sign, and keeps unpolarized ties open (Rule #7)."""
    tree = "(Out,(Sister,(C1,C2)Sub)Crown)Root;"
    # Polarized case: Out and Sister carry A(+)-B(+) (relative sign +1);
    # C1 has A:t~B:h (+1) while C2 inverted terminal B to A:t~B:t (-1).
    ab_plus = canonical_directed_adjacency(("A", "t"), ("B", "h"))
    ab_minus = canonical_directed_adjacency(("A", "t"), ("B", "t"))
    # Unpolarized case: X and Y are absent/disconnected in Out and Sister;
    # C1 has X:t~Y:h while C2 has X:t~Y:t -> no ancestor strand sign -> stays open!
    xy_plus = canonical_directed_adjacency(("X", "t"), ("Y", "h"))
    xy_minus = canonical_directed_adjacency(("X", "t"), ("Y", "t"))
    xa_other = canonical_directed_adjacency(("A", "h"), ("Z", "t"))

    leaves = ("Out", "Sister", "C1", "C2")
    l_fams = {g: {"A", "B", "X", "Y", "Z"} for g in leaves}
    l_dir = {
        "Out": {ab_plus, xa_other},
        "Sister": {ab_plus, xa_other},
        "C1": {ab_plus, xa_other, xy_plus},
        "C2": {ab_minus, xa_other, xy_minus},
    }
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=l_dir,
        leaf_families=l_fams,
        positive_only_leaves=["Out"],
    )
    assert ab_plus in res.nodes["Sub"].directed_adjacencies
    assert ab_minus not in res.nodes["Sub"].directed_adjacencies
    # Unpolarized terminal inversion X~Y stays strictly open at Sub.
    assert xy_plus not in res.nodes["Sub"].directed_adjacencies
    assert xy_minus not in res.nodes["Sub"].directed_adjacencies


def test_select_directed_joins_dynamic_tiers_unblock_consumed_competitors():
    """A lower-weight join whose only equal-weight competitor at extremity E was
    already rendered infeasible by a strictly higher-weight join must NOT be
    blocked by a stale static tie, while exact feasible ties remain open (Rule #7)."""
    from pancake.ancestral.nodes import _select_directed_joins

    # A:t~B:h (w=3.0) wins A:t. At B:t (cap=1), B:t~C:h and B:t~D:h both have w=1.0
    # -> exact feasible tie -> both stay open.
    # At E:h (cap=1), A:t~E:h (w=2.0) and E:h~F:t (w=2.0) tie statically, EXCEPT
    # A:t is ALREADY consumed by A:t~B:h (w=3.0), so E:h~F:t is uncontested at w=2.0!
    j_ab = canonical_directed_adjacency(("A", "t"), ("B", "h"))
    j_ae = canonical_directed_adjacency(("A", "t"), ("E", "h"))
    j_ef = canonical_directed_adjacency(("E", "h"), ("F", "t"))
    j_bc = canonical_directed_adjacency(("B", "t"), ("C", "h"))
    j_bd = canonical_directed_adjacency(("B", "t"), ("D", "h"))

    chosen = _select_directed_joins(
        {j_ab, j_ae, j_ef, j_bc, j_bd},
        weights={j_ab: 3.0, j_ae: 2.0, j_ef: 2.0, j_bc: 1.0, j_bd: 1.0},
        capacities={"A": 1, "B": 1, "C": 1, "D": 1, "E": 1, "F": 1},
    )
    assert j_ab in chosen
    assert j_ef in chosen
    assert j_ae not in chosen
    assert j_bc not in chosen and j_bd not in chosen


def test_coupled_2break_ignores_imputed_leaf_corroboration_and_cascades():
    """Physical derived 2-break joins on a leaf must not be masked when
    corroborated_leaf_joins causes Pass-1 Sankoff to impute the ancestral join
    on that leaf, and post-Pass-2a coupled resolution must fire without stale ties."""
    tree = "(Out,(Mono,(Dasy,(Koala,Wombat)Dipro)Austr)Meta)Root;"
    # Ancestral pair: B:t~C:h (present in Out + Koala + Wombat) and A:h~B:h (present in Dasy + Koala).
    # Mono inverted B: A:h~B:t and B:h~C:h physically, while B:t~C:h is in corroborated_leaf_joins[Mono].
    bc = canonical_directed_adjacency(("B", "t"), ("C", "h"))
    ab = canonical_directed_adjacency(("A", "h"), ("B", "h"))
    x1 = canonical_directed_adjacency(("A", "h"), ("B", "t"))
    x2 = canonical_directed_adjacency(("B", "h"), ("C", "h"))

    leaves = ("Out", "Mono", "Dasy", "Koala", "Wombat")
    l_fams = {g: {"A", "B", "C"} for g in leaves}
    l_dir = {
        "Out": {bc},
        "Mono": {x1, x2},
        "Dasy": {ab},
        "Koala": {bc, ab},
        "Wombat": {bc},
    }
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=l_dir,
        leaf_families=l_fams,
        corroborated_directed={bc},
        corroborated_leaf_joins={"Mono": {bc}},
    )
    assert bc in res.nodes["Meta"].directed_adjacencies
    assert ab in res.nodes["Meta"].directed_adjacencies


def test_pass2c_multiblock_car_terminal_and_interior_inversion_polarity():
    """Pass 2c generalizes to multi-block single-copy linear components (k >= 2)
    for both interior two-flank and terminal one-flank inversions."""
    tree = "(Out,(Sister,(C1,C2)Sub)Crown)Root;"
    # Multi-block segment S = [B1(+), B2(+)] (B1:t~B2:h conserved everywhere).
    # Interior case: U:t ~ S(+) ~ V:h in Out, Sister, C1; U:t ~ S(-) ~ V:h in C2.
    # Terminal case: W:t ~ T(+) where T = [T1(+), T2(+)] in Out, Sister, C1; W:t ~ T(-) in C2.
    s_int = canonical_directed_adjacency(("B1", "t"), ("B2", "h"))
    u_b1 = canonical_directed_adjacency(("U", "t"), ("B1", "h"))
    b2_v = canonical_directed_adjacency(("B2", "t"), ("V", "h"))
    u_b2 = canonical_directed_adjacency(("U", "t"), ("B2", "t"))
    b1_v = canonical_directed_adjacency(("B1", "h"), ("V", "h"))

    t_int = canonical_directed_adjacency(("T1", "t"), ("T2", "h"))
    w_t1 = canonical_directed_adjacency(("W", "t"), ("T1", "h"))
    w_t2 = canonical_directed_adjacency(("W", "t"), ("T2", "t"))

    leaves = ("Out", "Sister", "C1", "C2")
    l_fams = {g: {"U", "B1", "B2", "V", "W", "T1", "T2"} for g in leaves}
    l_dir = {
        "Out": {s_int, u_b1, b2_v, t_int, w_t1},
        "Sister": {s_int, u_b1, b2_v, t_int, w_t1},
        "C1": {s_int, u_b1, b2_v, t_int, w_t1},
        "C2": {s_int, u_b2, b1_v, t_int, w_t2},
    }
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=l_dir,
        leaf_families=l_fams,
        positive_only_leaves=["Out"],
    )
    assert u_b1 in res.nodes["Sub"].directed_adjacencies
    assert b2_v in res.nodes["Sub"].directed_adjacencies
    assert w_t1 in res.nodes["Sub"].directed_adjacencies
    assert u_b2 not in res.nodes["Sub"].directed_adjacencies
    assert w_t2 not in res.nodes["Sub"].directed_adjacencies


def test_reconstruct_copy_counts_treats_unknown_leaf_families_as_wildcard():
    """Hard Rule #4: a family filtered below threshold (unknown_leaf_families)
    must act as wildcard in copy-count Sankoff rather than hard copy=0."""
    tree = "(Out,(A,B)AB)Root;"
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies={"Out": set(), "A": set(), "B": set()},
        leaf_families={"Out": {"F"}, "A": {"F"}, "B": set()},
        unknown_leaf_families={"B": {"F"}},
        leaf_copy_counts={"Out": {"F": 1}, "A": {"F": 2}, "B": {}},
        wgd_annotations=["AB"],
    )
    # With B unknown (wildcard) and A=2 below WGD at AB, AB must retain copy=2 (not 1/0).
    assert res.nodes["AB"].copy_counts["F"] == 2


def test_pure_cycle_pruning_unblocks_acyclic_linear_join_in_pass2():
    """A Pass-1 cycle-closing join (zero competing edges at its extremities) must
    be pruned from occ_ext before Pass 2 so a valid acyclic linear join can take
    its place without being blocked by an impossible circular chromosome."""
    tree = "(Out,((A1,(A2,A3)CA2)CA,(B1,(B2,B3)CB2)CB)Crown)Root;"
    # Strong chain A-B-C across ALL leaves: A:t~B:h and B:t~C:h (weight 2.0 each).
    # Cycle-closing C:t~A:h appears in Out, A1, B1 -> Pass-1 True at Crown
    # -> rejected by _select_directed_joins ONLY because it closes A-B-C-A cycle.
    # Valid acyclic linear join C:t~D:h appears in A2, A3, B2, B3 (2 multi-species
    # clades -> Pass-2a Dollo True at Crown) -> MUST succeed once pure cycle is pruned!
    ab = canonical_directed_adjacency(("A", "t"), ("B", "h"))
    bc = canonical_directed_adjacency(("B", "t"), ("C", "h"))
    ca_cyc = canonical_directed_adjacency(("C", "t"), ("A", "h"))
    cd_lin = canonical_directed_adjacency(("C", "t"), ("D", "h"))

    leaves = ("Out", "A1", "A2", "A3", "B1", "B2", "B3")
    l_fams = {g: {"A", "B", "C", "D"} for g in leaves}
    l_dir = {
        "Out": {ab, bc, ca_cyc},
        "A1": {ab, bc, ca_cyc},
        "A2": {ab, bc, cd_lin},
        "A3": {ab, bc, cd_lin},
        "B1": {ab, bc, ca_cyc},
        "B2": {ab, bc, cd_lin},
        "B3": {ab, bc, cd_lin},
    }
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=l_dir,
        leaf_families=l_fams,
    )
    crown_adjs = res.nodes["Crown"].directed_adjacencies
    assert ab in crown_adjs and bc in crown_adjs
    assert ca_cyc not in crown_adjs
    assert cd_lin in crown_adjs
    assert not any(
        c["reason"] == "path_or_copy_capacity_conflict"
        for c in res.nodes["Crown"].adjacency_conflicts
    )


def test_preorder_parent_to_child_bridge_uses_corrob_og_by_leaf():
    """When parent already carries join J and a child clade's leaves carry J in
    corroborated_outgroup_joins (free extremities at the child internal node),
    the preorder parent-to-child bridge propagates J cleanly into the child node."""
    tree = "(Out,((I1,I2)Ing,(A1,A2)Sub)Crown)Root;"
    # J = X:t~Y:h is present in Out, I1, I2 (-> Crown=True), and in corrob_og_by_leaf[A1, A2].
    # At Sub, A1 has competing physical X:h~Y:h while A2 has Z:h~Y:h, so Pass-2a Stage 1
    # leaves Y:h free at Sub; preorder bridge from Crown + corrob_og resolves X:t~Y:h at Sub.
    xy = canonical_directed_adjacency(("X", "t"), ("Y", "h"))
    xy_inv = canonical_directed_adjacency(("X", "h"), ("Y", "h"))
    zy = canonical_directed_adjacency(("Z", "h"), ("Y", "h"))

    leaves = ("Out", "I1", "I2", "A1", "A2")
    l_fams = {g: {"X", "Y", "Z"} for g in leaves}
    l_dir = {
        "Out": {xy},
        "I1": {xy},
        "I2": {xy},
        "A1": {xy_inv},
        "A2": {zy},
    }
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=l_dir,
        leaf_families=l_fams,
        corroborated_directed={xy},
        corroborated_leaf_joins={"A1": {xy}, "A2": {xy}},
        corroborated_outgroup_joins={"A1": {xy}, "A2": {xy}},
    )
    assert xy in res.nodes["Crown"].directed_adjacencies
    assert xy in res.nodes["Sub"].directed_adjacencies



