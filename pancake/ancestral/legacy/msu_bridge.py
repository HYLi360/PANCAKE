#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""[LEGACY] MSU + 8-round patch-chain multigenome bridge (ARCHITECTURE §2.6).

Frozen maintenance-only orchestration for ``skeleton='msu'`` and
``skeleton='hierarchical'``.  Primary reconstruction lives in
:mod:`pancake.ancestral.contiguous`.
"""

from __future__ import annotations

import logging
import warnings
from collections import Counter, defaultdict
from pathlib import Path

from pancake.ancestral.events import (
    _centromere_status_from_loci,
    _count_centromere_loci,
    _load_sequence_evidence,
    build_branch_trajectories,
)
from pancake.ancestral.legacy.msu_blocks import (
    _classify_unknown_reason,
    _decompose_allopolyploids,
    _intrachrom_paralog_shadow_indices,
    _junction_supported_pairs,
    _dual_end_corroborated_pairs,
    _linearize_locus_msus,
    _load_msu_catalog,
    _locus_msu_from_raw,
    _locus_valid_sets,
    _resolve_leaf_instances,
    _spatially_reassign_partial_families,
    condense_msus,
)
from pancake.ancestral.nodes import (
    DirectedAdjacency,
    canonical_directed_adjacency,
    reconstruct_directed_nodes,
    reconstruct_nodes,
)
from pancake.ancestral.outgroup import (
    _basal_outgroup_leaves,
    _scope_panel_ploidy,
    _signed_extremity_corroborated_pairs,
    _spanning_outgroup_corroboration,
)
from pancake.ancestral.skeleton import (
    _load_hierarchical_blocks,
    _read_tsv,
    _skeleton_reconstruction_payload,
)
from pancake.multigenome._io import read_json_auto, resolve_output_path
from pancake.ancestral.views import (
    MultigenomeKaryotypeResult,
    _assign_palette,
    _natural_key,
    _select_color_frame,
    build_karyotype_nodes,
    compute_spatial_contiguity,
)
from pancake.family.epoch import load_ploidy_annotations
from pancake.sim.tree import TreeNode

LEGACY_MSU_LARGE_N_THRESHOLD = 15


def reconstruct_legacy_msu_karyotypes(
    run_dir: str | Path,
    *,
    tree_newick: str | None = None,
    ploidy_path: str | Path | None = None,
    evidence_dir: str | Path | None = None,
    color_frame: str = "auto",
    min_msu_columns: int = 120,
    min_locus_msu_columns: int = 45,
    min_locus_msu_fraction: float = 0.25,
    consolidate_ghost_msus: bool = True,
    ghost_flip_tolerance: int = 1,
    allow_partial_seeds: bool = True,
    allow_single_copy_partial_seeds: bool = False,
    defer_partial_assignment: bool = True,
    split_interleaved_msus: bool = True,
    auto_exclude_outgroup_refs: bool = True,
    outgroup_ref_min_fraction: float = 0.5,
    auto_exclude_sparse_refs: bool = True,
    sparse_ref_min_fraction: float = 0.25,
    spatial_reassignment: bool = True,
    spatial_max_mismatch: int = 1,
    multicopy_spatial_reassignment: bool = True,
    instance_level_reassignment: bool = True,
    filter_leaf_shadows: bool = True,
    filter_intrachrom_shadows: bool = True,
    dollo_tiebreak: bool = True,
    outgroup_positive_only: bool = True,
    coupled_rct_tiebreak: bool = True,
    signed_outgroup_corroboration: bool = True,
    adjacency_mode: str = "undirected",
    spanning_coll_dir: str | Path | None = None,
    include_intermediates: bool = True,
    catalog_dir: str | Path | None = None,
    panel_leaves: list[str] | None = None,
    skeleton: str = "msu",
    skeleton_view: str = "root",
) -> MultigenomeKaryotypeResult:
    """Legacy MSU + 8-round patch-chain karyotype reconstruction."""
    root_dir = Path(run_dir)
    if adjacency_mode not in {"undirected", "directed"}:
        raise ValueError(f"unknown adjacency_mode: {adjacency_mode!r} (expected 'undirected' or 'directed')")
    if skeleton == "hierarchical" and resolve_output_path(root_dir / "hierarchical_blocks.json") is None:
        raise ValueError(f"skeleton='hierarchical' requires hierarchical_blocks.json in {root_dir}; regenerate the run with a species tree and cut_rule='backbone'")

    manifest = read_json_auto(root_dir / "run_manifest.json")
    atlas_meta_path = resolve_output_path(root_dir / "atlas_meta.json")
    atlas_meta = read_json_auto(atlas_meta_path) if atlas_meta_path is not None else {}
    atoms = _read_tsv(root_dir / "atoms.tsv")
    run_genomes = sorted({r["genome"] for r in atoms})
    if panel_leaves is not None:
        panel_set = set(panel_leaves)
        if unknown := sorted(panel_set - set(run_genomes)):
            raise ValueError(f"panel leaves absent from run {root_dir}: {unknown} (run genomes: {run_genomes})")
        atoms = [r for r in atoms if r["genome"] in panel_set]
    copy_slots_path = resolve_output_path(root_dir / "copy_slots.tsv")
    slot_parent = {r["copy_slot_id"]: (r.get("parent_genome") or "unknown") for r in _read_tsv(copy_slots_path)} if copy_slots_path is not None else {}

    resolved_tree = tree_newick or manifest.get("parameters", {}).get("tree_newick")
    if not resolved_tree and atlas_meta.get("tree_path") and Path(atlas_meta["tree_path"]).is_file():
        resolved_tree = Path(atlas_meta["tree_path"]).read_text(encoding="utf-8").strip()
    if not resolved_tree:
        raise ValueError(f"species tree Newick required (not found in {root_dir} or arguments)")
    panel_root_name = ""
    if panel_leaves is not None:
        pt = TreeNode.from_newick(resolved_tree)
        panel_root_name = pt.name
        t_leaves = {n.name for n in pt.traverse("preorder") if n.is_leaf()}
        if t_leaves != set(panel_leaves):
            raise ValueError(f"panel tree leaves must equal panel_leaves: tree-only={sorted(t_leaves - set(panel_leaves))} leaves-only={sorted(set(panel_leaves) - t_leaves)}")

    resolved_ploidy = Path(ploidy_path) if ploidy_path else (Path(atlas_meta["ploidy_path"]) if atlas_meta.get("ploidy_path") and Path(atlas_meta["ploidy_path"]).is_file() else None)
    ploidy_model = load_ploidy_annotations(resolved_ploidy) if resolved_ploidy else None
    ploidy_scope_note = None
    if panel_leaves is not None:
        resolved_ploidy, ploidy_model, ploidy_scope_note = _scope_panel_ploidy(resolved_ploidy, ploidy_model, panel_root_name)
    poly_genomes = {e.child_node for e in ploidy_model.events if e.copies > 1} if ploidy_model else set()
    all_genomes = sorted({r["genome"] for r in atoms})
    n_panel_genomes = len(all_genomes)
    large_n_triggered = n_panel_genomes >= LEGACY_MSU_LARGE_N_THRESHOLD
    large_n_warning_msg = (
        f"legacy_msu_large_n_warning: legacy_msu invoked on "
        f"N={n_panel_genomes} >= {LEGACY_MSU_LARGE_N_THRESHOLD} genomes; strict "
        f"full-intersection MSUs suffer severe gene-survival collapse (empirically "
        f"12%-39% on N>=15 panels). Use skeleton='contiguous' "
        f"(reconstruct_contiguous_karyotypes) instead."
        if large_n_triggered
        else ""
    )
    if large_n_triggered:
        logging.getLogger(__name__).warning("%s", large_n_warning_msg)
        warnings.warn(large_n_warning_msg, UserWarning, stacklevel=2)
    large_n_guard = {
        "triggered": large_n_triggered,
        "status": "warning_large_panel" if large_n_triggered else "ok",
        "n_genomes": n_panel_genomes,
        "threshold": LEGACY_MSU_LARGE_N_THRESHOLD,
        "recommended_route": "contiguous",
        "message": large_n_warning_msg,
    }

    unit_status_rows: Counter[str] = Counter()
    by_fam: dict[str, dict[str, Counter]] = defaultdict(lambda: defaultdict(Counter))
    fam_spans_all: dict[str, list[int]] = defaultdict(list)
    for row in atoms:
        unit_status_rows[row.get("unit_status", "unknown")] += 1
        by_fam[row["atom_id"]][row["genome"]][row["chromosome"]] += int(row["n_columns"])
        fam_spans_all[row["atom_id"]].append(int(row["end_order"]) - int(row["start_order"]) + 1)

    catalog_info = None
    if catalog_dir is not None:
        ref_genomes, excl_out, ref_sel, fam_to_msu, msu_records, msu_signature, msu_spans, catalog_info = _load_msu_catalog(catalog_dir, run_id=manifest.get("run_id", ""))
        ghost_merges, partial_seed_created, sc_partial_created, spatial_splits, n_before_ghost = [], 0, 0, [], len(msu_records)
    else:
        cond = condense_msus(
            atoms, by_fam, fam_spans_all, all_genomes, poly_genomes, resolved_tree, root_dir,
            min_msu_columns=min_msu_columns, min_locus_msu_columns=min_locus_msu_columns,
            min_locus_msu_fraction=min_locus_msu_fraction, consolidate_ghost_msus=consolidate_ghost_msus,
            ghost_flip_tolerance=ghost_flip_tolerance, allow_partial_seeds=allow_partial_seeds,
            allow_single_copy_partial_seeds=allow_single_copy_partial_seeds, defer_partial_assignment=defer_partial_assignment,
            split_interleaved_msus=split_interleaved_msus, auto_exclude_outgroup_refs=auto_exclude_outgroup_refs,
            outgroup_ref_min_fraction=outgroup_ref_min_fraction, auto_exclude_sparse_refs=auto_exclude_sparse_refs,
            sparse_ref_min_fraction=sparse_ref_min_fraction, filter_leaf_shadows=filter_leaf_shadows,
            filter_intrachrom_shadows=filter_intrachrom_shadows,
        )
        ref_genomes, excl_out, ref_sel = cond["ref_genomes"], cond["excluded_outgroups"], cond["ref_genome_selection"]
        fam_to_msu, msu_records, msu_signature, msu_spans = cond["fam_to_msu"], cond["msu_records"], cond["msu_signature"], cond["msu_spans"]
        ghost_merges, partial_seed_created, sc_partial_created = cond["ghost_merges"], cond["partial_seed_created"], cond["single_copy_partial_seed_created"]
        spatial_splits, n_before_ghost = cond["spatial_msu_splits"], cond["n_msus_before_consolidation"]

    by_locus_msu: dict[tuple[str, str], dict[str, list[tuple[float, int, int]]]] = defaultdict(lambda: defaultdict(list))
    by_locus_raw: dict[tuple[str, str], list[dict]] = defaultdict(list)
    locus_max_order: dict[tuple[str, str], int] = defaultdict(int)
    locus_parent_votes: dict[tuple[str, str], Counter] = defaultdict(Counter)
    for row in atoms:
        g, c, s, e, nc = row["genome"], row["chromosome"], int(row["start_order"]), int(row["end_order"]), int(row["n_columns"])
        slot = row.get("copy_slot_id") or "unknown"
        pg = slot_parent.get(slot, "unknown")
        mid = fam_to_msu.get(row["atom_id"], "unknown")
        locus_max_order[(g, c)] = max(locus_max_order[(g, c)], e)
        locus_parent_votes[(g, c)][pg] += nc
        by_locus_raw[(g, c)].append({"start": s, "end": e, "n_columns": nc, "msu_id": mid, "atom_id": row["atom_id"], "orientation": row.get("orientation") or "ambiguous", "copy_slot_id": slot, "parent_genome": pg, "unit_status": row.get("unit_status", "unknown")})
        if mid != "unknown":
            by_locus_msu[(g, c)][mid].append((0.5 * (s + e), nc, e - s + 1))
    locus_parent = {loc: v.most_common(1)[0][0] for loc, v in locus_parent_votes.items() if v}

    tree_root, subgenome, subgenome_labels, unresolved_chroms = _decompose_allopolyploids(TreeNode.from_newick(resolved_tree).ensure_node_names(), locus_parent, poly_genomes)
    resolved_tree = tree_root.write_newick()

    spatial_stats: dict = {"enabled": False}
    view_raw = by_locus_raw
    if spatial_reassignment:
        view_raw = {loc: [dict(r) for r in rows] for loc, rows in by_locus_raw.items()}
        fam_to_view, spatial_stats = _spatially_reassign_partial_families(
            dict(fam_to_msu), by_fam, view_raw, msu_signature, ref_genomes, subgenome,
            min_locus_msu_fraction=min_locus_msu_fraction, min_locus_msu_columns=min_locus_msu_columns,
            max_mismatch=spatial_max_mismatch, multicopy_consistent_candidates=multicopy_spatial_reassignment,
        )
        spatial_stats.update({"enabled": True, "n_view_mapped_families": len(fam_to_view)})
        view_valid, _, _ = _locus_valid_sets(_locus_msu_from_raw(view_raw), subgenome, min_locus_msu_fraction=min_locus_msu_fraction, min_locus_msu_columns=min_locus_msu_columns)
    valid_by_loc, centroids, shadows_filtered = _locus_valid_sets(by_locus_msu, subgenome, min_locus_msu_fraction=min_locus_msu_fraction, min_locus_msu_columns=min_locus_msu_columns)
    if not spatial_reassignment:
        view_valid = valid_by_loc

    instance_stats: dict = {"enabled": False}
    if instance_level_reassignment:
        if view_raw is by_locus_raw:
            view_raw = {loc: [dict(r) for r in rows] for loc, rows in by_locus_raw.items()}
        instance_stats = _resolve_leaf_instances(
            view_raw, view_valid, by_fam, msu_signature, ref_genomes,
            filter_leaf_shadows=filter_leaf_shadows, filter_intrachrom_shadows=filter_intrachrom_shadows,
            rebind_homeolog_shadows=filter_leaf_shadows,
        )

    composition: dict[str, list[str]] = {}
    leaf_comp_by_genome: dict[str, dict[str, list[str]]] = defaultdict(dict)
    leaf_phys_adj: dict[str, set[frozenset[str]]] = defaultdict(set)
    junc_sup = _junction_supported_pairs(root_dir, fam_to_msu, valid_msus_by_locus=valid_by_loc)
    supported_by: dict[frozenset[str], set[str]] = defaultdict(set)
    positional_by: dict[frozenset[str], set[str]] = defaultdict(set)
    for (g, c), kept in sorted(centroids.items()):
        valid = valid_by_loc[(g, c)]
        raw_s = sorted(by_locus_raw[(g, c)], key=lambda r: (r["start"], r["end"]))
        skip_phys = _intrachrom_paralog_shadow_indices(raw_s, g, c, valid, by_fam, msu_signature, ref_genomes) if (filter_leaf_shadows and filter_intrachrom_shadows) else set()
        msu_run: list[str] = []
        for idx_r, rr in enumerate(raw_s):
            if idx_r not in skip_phys and (mid := rr["msu_id"]) in valid and (not msu_run or msu_run[-1] != mid):
                msu_run.append(mid)
        phys_edges = Counter(frozenset((a, b)) for a, b in zip(msu_run, msu_run[1:]) if a != b)
        order = _linearize_locus_msus(kept, phys_edges)
        leaf = subgenome.get((g, c), g)
        composition[f"{leaf}:{c}"] = order
        leaf_comp_by_genome[g][c] = order
        leaf_phys_adj[leaf].update(phys_edges)
        joined = junc_sup.get((g, c), set())
        for pair in ({frozenset((a, b)) for a, b in zip(order, order[1:]) if a != b} | set(phys_edges)):
            (supported_by if pair in joined else positional_by)[pair].add(leaf)

    panel_root = Path(atlas_meta["panel"]) if atlas_meta.get("panel") else None
    ev_dir = Path(evidence_dir) if evidence_dir else (
        Path(atlas_meta["evidence_dir"]) if atlas_meta.get("evidence_dir") and Path(atlas_meta["evidence_dir"]).is_dir()
        else (panel_root / "evidence" if panel_root and (panel_root / "evidence").is_dir() else None)
    )
    seq_ev = _load_sequence_evidence(ev_dir, panel_root, all_genomes, by_locus_raw, leaf_comp_by_genome)
    ev_loaded = bool(seq_ev.get("loaded"))
    conserved_cen = seq_ev.get("conserved_cen_msus", set()) if ev_loaded else set()
    conserved_telo = seq_ev.get("conserved_telo_msus", set()) if ev_loaded else set()
    obs_pairs = set(supported_by) | set(positional_by)
    basal_out_all = _basal_outgroup_leaves(tree_root, set(all_genomes))
    signed_ext = _signed_extremity_corroborated_pairs(root_dir, fam_to_msu)
    signed_outgroup_audit: dict = {"enabled": signed_outgroup_corroboration, "status": "unavailable"}
    explicit_adj_leaves: list[str] = []
    if signed_outgroup_corroboration and signed_ext is not None and basal_out_all:
        mg_pairs = signed_ext["multi_genome_pairs"]
        filtered_counts: dict[str, dict[str, int]] = {}
        for og in basal_out_all:
            if og not in leaf_phys_adj:
                continue
            ok_pairs = {p for p, gs in mg_pairs.items() if og in gs and len(gs - {og}) >= 1}
            before_n = len(leaf_phys_adj[og])
            leaf_phys_adj[og] = {p for p in leaf_phys_adj[og] if p in ok_pairs}
            for p in list(supported_by):
                if og in supported_by[p] and p not in ok_pairs:
                    supported_by[p].discard(og)
            explicit_adj_leaves.append(og)
            filtered_counts[og] = {"before": before_n, "after": len(leaf_phys_adj[og])}
        signed_outgroup_audit = {"enabled": True, "status": "applied", "outgroups": filtered_counts}

    pair_weights = {p: float(len(supported_by.get(p, set())) + 0.5 * len(positional_by.get(p, set()))) for p in obs_pairs} if ev_loaded else None
    dual_end_pairs = _dual_end_corroborated_pairs(root_dir, fam_to_msu) & obs_pairs
    spanning_pairs: set[frozenset[str]] = set()
    spanning_audit: dict = {"status": "disabled", "corroborated_pairs": []}
    if spanning_coll_dir is not None and basal_out_all:
        spanning_pairs, spanning_audit = _spanning_outgroup_corroboration(
            Path(spanning_coll_dir), atoms, fam_to_msu, valid_by_loc,
            obs_pairs, set(basal_out_all),
        )
    corroborated_pairs = dual_end_pairs | spanning_pairs
    pos_only_out = sorted(g for g in basal_out_all if g not in set(ref_genomes)) if outgroup_positive_only else []

    if adjacency_mode == "directed":
        leaf_dir_adjs: dict[str, set[DirectedAdjacency]] = defaultdict(set)
        leaf_fams_dir: dict[str, set[str]] = defaultdict(set)
        leaf_counts_dir: dict[str, Counter[str]] = defaultdict(Counter)
        mg_pairs_dir = signed_ext["multi_genome_pairs"] if signed_ext is not None else {}
        for (g, c), kept in sorted(centroids.items()):
            valid = valid_by_loc[(g, c)]
            raw_s = sorted(by_locus_raw[(g, c)], key=lambda r: (r["start"], r["end"]))
            skip_phys = _intrachrom_paralog_shadow_indices(raw_s, g, c, valid, by_fam, msu_signature, ref_genomes) if (filter_leaf_shadows and filter_intrachrom_shadows) else set()
            ori_votes: dict[str, Counter[str]] = defaultdict(Counter)
            msu_run = []
            for idx_r, rr in enumerate(raw_s):
                if idx_r in skip_phys:
                    continue
                mid = rr["msu_id"]
                if mid not in valid:
                    continue
                ori = rr.get("orientation", "ambiguous")
                if ori in ("+", "-"):
                    ori_votes[mid][ori] += rr["n_columns"]
                if not msu_run or msu_run[-1] != mid:
                    msu_run.append(mid)
            leaf = subgenome.get((g, c), g)
            order = composition.get(f"{leaf}:{c}", [])
            for m in order:
                leaf_fams_dir[leaf].add(m)
                leaf_counts_dir[leaf][m] += 1
            msu_ori = {
                m: (v.most_common(1)[0][0] if v else "+")
                for m, v in ori_votes.items()
            }
            for seq in (order, msu_run):
                for a, b in zip(seq, seq[1:]):
                    if a == b:
                        continue
                    if leaf in explicit_adj_leaves:
                        gs_ok = mg_pairs_dir.get(frozenset((a, b)), set())
                        if leaf not in gs_ok or len(gs_ok - {leaf}) < 1:
                            continue
                    oa, ob = msu_ori.get(a, "+"), msu_ori.get(b, "+")
                    e1 = (a, "t" if oa == "+" else "h")
                    e2 = (b, "h" if ob == "+" else "t")
                    leaf_dir_adjs[leaf].add(canonical_directed_adjacency(e1, e2))
        nodes_result = reconstruct_directed_nodes(
            resolved_tree,
            leaf_directed_adjacencies=dict(leaf_dir_adjs),
            leaf_families=dict(leaf_fams_dir),
            leaf_copy_counts={g: dict(c) for g, c in leaf_counts_dir.items()},
            wgd_annotations=ploidy_model,
            dollo_tiebreak=dollo_tiebreak,
            coupled_rct_tiebreak=coupled_rct_tiebreak,
            positive_only_leaves=pos_only_out or None,
        )
    else:
        nodes_result = reconstruct_nodes(
            resolved_tree, composition=composition, wgd_annotations=ploidy_model,
            adjacency_evidence=corroborated_pairs,
            adjacency_support={p: supported_by.get(p, set()) for p in obs_pairs} if junc_sup else None,
            leaf_adjacencies=dict(leaf_phys_adj), dollo_tiebreak=dollo_tiebreak,
            centromere_families=conserved_cen if ev_loaded else None,
            telomere_families=conserved_telo if ev_loaded else None,
            adjacency_weights=pair_weights, positive_only_leaves=pos_only_out or None,
            coupled_rct_tiebreak=coupled_rct_tiebreak,
            explicit_leaf_adjacencies=explicit_adj_leaves or None,
        )
    skel_payload = (
        _skeleton_reconstruction_payload(
            _load_hierarchical_blocks(root_dir), atoms, subgenome, root_dir, resolved_tree,
            {n.name for n in tree_root.traverse("preorder") if n.is_leaf()},
            ploidy_model, pos_only_out, view_node_id=skeleton_view,
            dollo_tiebreak=dollo_tiebreak, coupled_rct_tiebreak=coupled_rct_tiebreak,
        )
        if skeleton == "hierarchical" else None
    )

    frame_node, frame_label, primary_map = _select_color_frame(tree_root, nodes_result, leaf_comp_by_genome, color_frame, msu_signatures=msu_signature, excluded_leaves=set(excl_out))
    primary_keys = sorted(set(primary_map.values()), key=_natural_key)
    primary_pal = _assign_palette(primary_keys)
    color_frames = {"primary": dict(primary_map)}
    color_frame_palettes = {"primary": dict(primary_pal)}
    alt_cands = [n.name for n in tree_root.traverse("preorder") if not n.is_leaf() and n.name != frame_node and n.name in nodes_result.nodes and 2 <= len(nodes_result.nodes[n.name].chromosomes) <= 20]
    if alt_cands:
        _, _, alt_map = _select_color_frame(tree_root, nodes_result, leaf_comp_by_genome, alt_cands[0], msu_signatures=msu_signature, excluded_leaves=set(excl_out))
        color_frames[alt_cands[0]] = alt_map
        color_frame_palettes[alt_cands[0]] = _assign_palette(list(alt_map.values()))
    msu_direct = {m["msu_id"]: m["msu_id"] for m in msu_records}
    color_frames["msu"] = msu_direct
    color_frame_palettes["msu"] = _assign_palette(list(msu_direct.values()))
    for rec in msu_records:
        rec["color_key"] = primary_map.get(rec["msu_id"], "unknown")

    parent_of: dict[str, str | None] = {tree_root.name: None}
    for n in tree_root.traverse("preorder"):
        for ch in n.children:
            parent_of[ch.name] = n.name
    leaf_genome, leaf_parent = {}, {}
    leaf_loci: dict[str, list[str]] = defaultdict(list)
    for (g, c), lf in sorted(subgenome.items()):
        leaf_genome[lf], leaf_parent[lf] = g, locus_parent[(g, c)]
        leaf_loci[lf].append(c)
    amb_by_branch: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for item in nodes_result.ambiguous_branches:
        amb_by_branch[(item["parent"], item["child"])].append(item)

    karyo_nodes, node_msu_lists, view_stats = build_karyotype_nodes(
        tree_root, nodes_result, parent_of, subgenome_labels, leaf_genome, leaf_loci,
        by_locus_raw, view_raw, view_valid, by_fam, msu_signature, ref_genomes, msu_spans,
        primary_map, leaf_comp_by_genome, locus_max_order, locus_parent, amb_by_branch, seq_ev,
        filter_leaf_shadows=filter_leaf_shadows, filter_intrachrom_shadows=filter_intrachrom_shadows,
        classify_unknown_fn=_classify_unknown_reason, intrachrom_shadow_fn=_intrachrom_paralog_shadow_indices,
        count_cen_fn=_count_centromere_loci, cen_status_fn=_centromere_status_from_loci,
    )
    branches = build_branch_trajectories(
        tree_root, nodes_result, karyo_nodes, node_msu_lists, msu_spans, primary_map,
        amb_by_branch, seq_ev, include_intermediates=include_intermediates,
    )
    hier_path = resolve_output_path(root_dir / "hierarchical_blocks.json")
    hier_summary = read_json_auto(hier_path).get("summary") if hier_path is not None else None
    adj_path = resolve_output_path(root_dir / "adjacency_plain" / "adjacency_export.json")
    adj_summary = read_json_auto(adj_path).get("summary") if adj_path is not None else None

    meta = {
        "route": "legacy_msu",
        "legacy_msu_large_n_guard": large_n_guard,
        "warnings": [large_n_warning_msg] if large_n_triggered else [],
        "basal_outgroups": list(basal_out_all),
        "ref_genomes": ref_genomes, "ref_genome_selection": ref_sel, "catalog": catalog_info,
        "panel_leaves": sorted(set(panel_leaves)) if panel_leaves is not None else None,
        "ploidy_scope": ploidy_scope_note, "polyploid_genomes": sorted(poly_genomes),
        "subgenome_decomposition": {lf: {"genome": leaf_genome[lf], "parent_genome": leaf_parent[lf], "chromosomes": sorted(leaf_loci[lf], key=_natural_key)} for lf in sorted(leaf_loci)},
        "withheld_chromosomes": {},
        "unresolved_subgenome_chromosomes": {g: sorted(cs, key=_natural_key) for g, cs in sorted(unresolved_chroms.items())},
        "n_msus": len(msu_records), "n_msus_before_ghost_consolidation": n_before_ghost,
        "ghost_msus_merged": len(ghost_merges), "ghost_msu_merge_details": ghost_merges,
        "partial_seed_created": partial_seed_created, "single_copy_partial_seed_created": sc_partial_created,
        "spatial_msu_splits_count": len(spatial_splits), "spatial_msu_splits": spatial_splits,
        "spatial_reassignment": spatial_stats, "instance_reassignment": instance_stats,
        **view_stats,
        "n_atom_families": len(by_fam), "n_mapped_families": sum(aid in fam_to_msu for aid in by_fam),
        "unit_status_rows": dict(sorted(unit_status_rows.items())),
        "min_msu_columns": min_msu_columns, "min_locus_msu_columns": min_locus_msu_columns,
        "min_locus_msu_fraction": min_locus_msu_fraction, "paralog_shadows_filtered": shadows_filtered,
        "spatial_contiguity": compute_spatial_contiguity(karyo_nodes, view_raw, view_valid),
        "dollo_tiebreak": dollo_tiebreak, "outgroup_positive_only": outgroup_positive_only,
        "positive_only_outgroups": pos_only_out, "coupled_rct_tiebreak": coupled_rct_tiebreak,
        "coupled_rct_resolutions": list(nodes_result.coupled_rct_resolutions),
        "ks_status": manifest.get("parameters", {}).get("ks_status", "unknown"),
        "tree_status": atlas_meta.get("tree_status", "loaded"),
        "ploidy_status": atlas_meta.get("ploidy_status", "loaded" if resolved_ploidy else "unknown"),
        "dual_end_status": (adj_summary or {}).get("dual_end_status", "unknown"),
        "dual_end_corroborated_msu_pairs": sorted("~".join(sorted(p)) for p in dual_end_pairs),
        "adjacency_mode": adjacency_mode,
        "signed_outgroup_corroboration": signed_outgroup_audit,
        "spanning_arbitration": spanning_audit,
        "adjacency_support": {
            "pairs_total": len(obs_pairs), "pairs_junction_supported": len(supported_by),
            "pairs_positional_only": len(set(positional_by) - set(supported_by)),
            "leaf_observations": {"junction_supported": sum(len(v) for v in supported_by.values()), "positional_only": sum(len(v) for v in positional_by.values())},
            "unassessed_characters": list(nodes_result.unassessed_characters),
        },
        "sequence_evidence_input": "loaded" if ev_loaded else (adj_summary or {}).get("sequence_evidence_input", "unknown"),
        "assembly_gap_input": "loaded" if ev_loaded else (adj_summary or {}).get("assembly_gap_input", "unknown"),
        "centromere_evidence": "loaded" if ev_loaded else "unknown",
        "sequence_evidence_summary": (
            {
                "evidence_dir": seq_ev["evidence_dir"], "compatible_genomes": seq_ev["compatible_genomes"],
                "skipped_genomes": seq_ev["skipped_genomes"],
                "conserved_centromere_msus": sorted(conserved_cen), "conserved_telomere_msus": sorted(conserved_telo),
                "total_n_gaps": seq_ev["total_n_gaps"], "fusions_total": sum(b.n_fusions for b in branches),
                "fusions_its_corroborated": sum(ev["kind"] == "fusion" and ev.get("evidence", {}).get("its_scar") == "present" for b in branches for ev in b.events),
                "fusions_centromere_corroborated": sum(ev["kind"] == "fusion" and ev.get("evidence", {}).get("centromere_proximity") == "present" for b in branches for ev in b.events),
            }
            if ev_loaded else None
        ),
        "hierarchical_summary": hier_summary, "adjacency_summary": adj_summary, "skeleton": skel_payload,
    }
    return MultigenomeKaryotypeResult(
        atlas_meta.get("dataset", root_dir.name), manifest.get("run_id", ""), tree_root.name,
        resolved_tree, frame_node, frame_label, primary_keys, primary_pal,
        color_frames, color_frame_palettes, msu_records, karyo_nodes, branches, nodes_result, meta,
    )
