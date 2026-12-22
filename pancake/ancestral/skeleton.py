#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Top-down skeleton reconstruction over hierarchical-block views (ARCHITECTURE §2.6)."""

from __future__ import annotations

import statistics
from collections import Counter, defaultdict
from pathlib import Path

from pancake.ancestral.nodes import NodesResult, reconstruct_nodes
from pancake.family.epoch import PloidyModel
from pancake.multigenome._io import read_json_auto, read_tsv_auto, resolve_output_path
from pancake.multigenome.tree import SpeciesTree
from pancake.sim.tree import TreeNode


def _read_tsv(path: Path) -> list[dict[str, str]]:
    return read_tsv_auto(path)


def _load_hierarchical_blocks(root_dir: Path) -> dict:
    return read_json_auto(root_dir / "hierarchical_blocks.json")


def _canonical_directed_join(left: tuple[str, str], right: tuple[str, str]) -> tuple[tuple[str, str], tuple[str, str]]:
    return min((left, right), (right, left))


def _select_skeleton_view(hb: dict, view_node_id: str) -> dict:
    views = hb.get("nodes", [])
    if view_node_id == "root":
        cands = [v for v in views if v.get("is_root")]
        if not cands:
            raise ValueError("hierarchical_blocks.json has no root node view")
        return cands[0]
    cands = [v for v in views if v.get("node_id") == view_node_id]
    if not cands:
        raise ValueError(f"unknown skeleton_view {view_node_id!r}; available views: {sorted(v.get('node_id', '?') for v in views)}")
    return cands[0]


def _view_fam_blocks(view: dict) -> dict[str, frozenset[str]]:
    mapping: dict[str, set[str]] = defaultdict(set)
    for blk in view.get("blocks", []):
        for entry in blk.get("canonical_chain", []):
            mapping[entry["atom_id"]].add(blk["block_id"])
    return {fam: frozenset(blks) for fam, blks in mapping.items()}


def _skeleton_leaf_compositions(hb: dict, atom_rows: list[dict], subgenome: dict[tuple[str, str], str], view_node_id: str = "root"):
    view = _select_skeleton_view(hb, view_node_id)
    spans: dict[tuple[str, str], list[dict]] = defaultdict(list)
    orient_hist: Counter[str] = Counter()
    for blk in view.get("blocks", []):
        bid = blk["block_id"]
        for inst in blk.get("instances", []):
            spans[(inst["genome"], inst["chromosome"])].append({**inst, "block_id": bid})
            orient_hist[inst.get("orientation") or "ambiguous"] += 1

    composition: dict[str, list[str]] = {}
    leaf_adj: dict[str, set[frozenset[str]]] = defaultdict(set)
    oriented_runs: dict[str, list[tuple[str, str]]] = {}
    dir_obs: dict[str, set[tuple[tuple[str, str], tuple[str, str]]]] = defaultdict(set)
    leaf_segs: dict[str, list[dict]] = defaultdict(list)
    run_lens: list[int] = []
    for (g, c), insts in sorted(spans.items()):
        insts = sorted(insts, key=lambda r: (r["start_order"], r["end_order"]))
        leaf = subgenome.get((g, c), g)
        key = f"{leaf}:{c}"
        run, oriented = [], []
        for inst in insts:
            bid, ori = inst["block_id"], inst.get("orientation") or "ambiguous"
            if not run or run[-1] != bid:
                run.append(bid)
                oriented.append((bid, ori))
            leaf_segs[key].append({"block_id": bid, "start_order": inst["start_order"], "end_order": inst["end_order"], "orientation": ori, "coordinate_system": "gene_order"})
        if key in composition:
            raise ValueError(f"skeleton leaf key collision: {key}")
        composition[key], oriented_runs[key] = run, oriented
        run_lens.append(len(run))
        leaf_adj[leaf].update(frozenset((a, b)) for a, b in zip(run, run[1:]) if a != b)
        for (x, ox), (y, oy) in zip(oriented, oriented[1:]):
            if ox != "ambiguous" and oy != "ambiguous" and x != y:
                dir_obs[leaf].add(_canonical_directed_join((x, "t" if ox == "+" else "h"), (y, "h" if oy == "+" else "t")))

    cov_cols = tot_cols = 0
    cols_by_g: dict[str, list[int]] = defaultdict(lambda: [0, 0])
    for row in atom_rows:
        g, c, s, e, nc = row["genome"], row["chromosome"], int(row["start_order"]), int(row["end_order"]), int(row["n_columns"])
        tot_cols += nc
        cols_by_g[g][1] += nc
        if any(s >= i["start_order"] and e <= i["end_order"] for i in spans.get((g, c), ())):
            cov_cols += nc
            cols_by_g[g][0] += nc

    audit = {
        "view_node_id": view.get("node_id"), "view_is_root": bool(view.get("is_root")),
        "view_boundary_closure_fraction": view.get("boundary_closure_fraction"),
        "view_leaves": sorted(view.get("leaves", [])), "view_outgroup": sorted(view.get("outgroup", [])),
        "alphabet_size": len(view.get("blocks", [])), "n_leaf_chromosomes": len(composition),
        "blocks_per_chromosome_median": float(statistics.median(run_lens)) if run_lens else 0.0,
        "atom_columns_total": tot_cols, "atom_columns_covered": cov_cols,
        "atom_columns_covered_fraction": round(cov_cols / tot_cols, 4) if tot_cols else 0.0,
        "atom_columns_covered_fraction_by_genome": {g: round(cv / tot, 4) if tot else 0.0 for g, (cv, tot) in sorted(cols_by_g.items())},
        "orientation_histogram": dict(sorted(orient_hist.items())),
    }
    skel_data = {
        "oriented_runs": oriented_runs, "directed_observations": dir_obs, "leaf_segments": leaf_segs,
        "locus_block_spans": {
            loc: [{"block_id": i["block_id"], "start_order": i["start_order"], "end_order": i["end_order"]} for i in sorted(insts, key=lambda r: (r["start_order"], r["end_order"]))]
            for loc, insts in sorted(spans.items())
        },
    }
    return composition, leaf_adj, audit, skel_data


def _resolve_directed_pair_states(nodes_result: NodesResult, dir_obs: dict[str, set[tuple]]):
    forms_by_key: dict[frozenset[str], set[tuple]] = defaultdict(set)
    for lforms in dir_obs.values():
        for form in lforms:
            forms_by_key[frozenset((form[0][0], form[1][0]))].add(form)
    per_node: dict[str, dict[frozenset[str], tuple]] = {}
    ambiguous: dict[str, list[dict]] = defaultdict(list)
    for nid, st in sorted(nodes_result.nodes.items()):
        forms = {}
        for pair in sorted(sorted(p) for p in st.adjacencies):
            key = frozenset(pair)
            obs = forms_by_key.get(key, set())
            if len(obs) == 1:
                forms[key] = next(iter(obs))
            elif len(obs) > 1:
                ambiguous[nid].append({"pair": sorted(key), "forms": sorted(str(f) for f in obs)})
        per_node[nid] = forms
    return per_node, ambiguous


def _classify_skeleton_structural_events(
    parent_name: str, child_name: str, parent_chains: list[list[str]],
    parent_dir: dict[frozenset[str], tuple], child_dir: dict[frozenset[str], tuple],
) -> list[dict]:
    chain_idx: dict[frozenset[str], int] = {}
    term_blks: dict[str, list[int]] = defaultdict(list)
    for idx, ch in enumerate(parent_chains):
        for a, b in zip(ch, ch[1:]):
            chain_idx.setdefault(frozenset((a, b)), idx)
        if ch:
            term_blks[ch[0]].append(idx)
            term_blks[ch[-1]].append(idx)
    lost, gained = {}, {}
    for key in sorted(parent_dir.keys() | child_dir.keys(), key=sorted):
        pf, cf = parent_dir.get(key), child_dir.get(key)
        if pf != cf:
            if pf is not None:
                lost[pf] = key
            if cf is not None:
                gained[cf] = key
    events, used_l, used_g = [], set(), set()
    lost_forms, gained_forms = sorted(lost, key=repr), sorted(gained, key=repr)
    for i, l1 in enumerate(lost_forms):
        e1, e2 = l1
        for l2 in lost_forms[i + 1 :]:
            e3, e4 = l2
            if len({e1, e2, e3, e4}) != 4:
                continue
            c1, c2 = chain_idx.get(lost[l1]), chain_idx.get(lost[l2])
            if c1 is None or c2 is None:
                continue
            for pairing in ({frozenset((e1, e3)), frozenset((e2, e4))}, {frozenset((e1, e4)), frozenset((e2, e3))}):
                matched = [g for g in gained_forms if g not in used_g and {g[0], g[1]} in pairing]
                if len(matched) == 2 and {frozenset(matched[0]), frozenset(matched[1])} == pairing:
                    kind = "INV" if c1 == c2 else "RCT"
                    lo, hi = sorted((c1, c2))
                    suffix = f"{lo + 1}_{hi + 1}" if kind == "RCT" else str(c1 + 1)
                    events.append({"parent": parent_name, "child": child_name, "name": f"{parent_name}/{suffix}/{kind}", "type": kind, "typing": "structural", "blocks": sorted(lost[l1] | lost[l2]), "lost_joins": [[list(e1), list(e2)], [list(e3), list(e4)]], "gained_joins": [list(g) for g in matched]})
                    used_l.update((l1, l2))
                    used_g.update(matched)
                    break
    rem_g = [g for g in gained_forms if g not in used_g]
    for i, g1 in enumerate(rem_g):
        b1 = {g1[0][0], g1[1][0]}
        for g2 in rem_g[i + 1 :]:
            blks = b1 | {g2[0][0], g2[1][0]}
            if len(blks) != 4:
                continue
            cs = [sorted(set(term_blks.get(b, ()))) for b in sorted(blks)]
            if all(len(m) == 1 for m in cs):
                flat = [m[0] for m in cs]
                if len(set(flat)) == 2 and flat.count(flat[0]) == 2:
                    lo, hi = sorted(set(flat))
                    events.append({"parent": parent_name, "child": child_name, "name": f"{parent_name}/{lo + 1}_{hi + 1}/RCT", "type": "RCT", "typing": "structural", "blocks": sorted(blks), "lost_joins": [], "gained_joins": [list(g1), list(g2)]})
                    used_g.update((g1, g2))
                    break
    for g in gained_forms:
        if g in used_g:
            continue
        (bx, ex), (by, ey) = g
        cxm, cym = term_blks.get(bx, []), term_blks.get(by, [])
        if cxm and cym and cxm[0] != cym[0]:
            events.append({"parent": parent_name, "child": child_name, "name": f"{parent_name}/{cxm[0] + 1}_{cym[0] + 1}/EEJ", "type": "EEJ", "typing": "structural", "blocks": sorted((bx, by)), "lost_joins": [], "gained_joins": [[(bx, ex), (by, ey)]]})
            used_g.add(g)
    for lf in lost_forms:
        if lf not in used_l and (idx := chain_idx.get(lost[lf])) is not None:
            events.append({"parent": parent_name, "child": child_name, "name": f"{parent_name}/{idx + 1}/FIS", "type": "FIS", "typing": "structural", "blocks": sorted(lost[lf]), "lost_joins": [[list(lf[0]), list(lf[1])]], "gained_joins": []})
    return events


def _locus_fam_blocks(atom_rows: list[dict], locus_block_spans: dict[tuple[str, str], list[dict]]) -> dict[tuple[str, str], dict[str, str]]:
    out: dict[tuple[str, str], dict[str, str]] = defaultdict(dict)
    for row in atom_rows:
        loc = (row["genome"], row["chromosome"])
        if not (spans := locus_block_spans.get(loc)):
            continue
        s, e = int(row["start_order"]), int(row["end_order"])
        hit = {seg["block_id"] for seg in spans if s >= seg["start_order"] and e <= seg["end_order"]}
        if len(hit) == 1:
            out[loc][row["atom_id"]] = next(iter(hit))
    return out


def _skeleton_junction_supported_pairs(root_dir: Path, locus_fam_blocks: dict[tuple[str, str], dict[str, str]]) -> dict[tuple[str, str], set[frozenset[str]]]:
    path = resolve_output_path(root_dir / "adjacency_plain" / "junctions.tsv")
    if path is None:
        return {}
    by_loc: dict[tuple[str, str], list[tuple[int, int, dict[str, str]]]] = defaultdict(list)
    for idx, row in enumerate(_read_tsv(path)):
        bp_raw = row.get("breakpoint_order", "")
        by_loc[(row["genome"], row["chromosome"])].append((int(bp_raw) if str(bp_raw).strip().lstrip("-").isdigit() else idx, idx, row))
    out: dict[tuple[str, str], set[frozenset[str]]] = defaultdict(set)
    for loc, entries in by_loc.items():
        entries.sort(key=lambda x: (x[0], x[1]))
        fblks = locus_fam_blocks.get(loc, {})
        last_b = prev_r = None
        for _, _, row in entries:
            lk, rk = row.get("left_key", ""), row.get("right_key", "")
            if prev_r is not None and lk != prev_r:
                last_b = None
            for k in (lk, rk):
                if (blk := fblks.get(k)) is not None:
                    if last_b is not None and last_b != blk:
                        out[loc].add(frozenset((last_b, blk)))
                    last_b = blk
            prev_r = rk
    return dict(out)


def _dual_end_corroborated_block_pairs(root_dir: Path, fam_blocks: dict[str, frozenset[str]], species_tree: SpeciesTree | None) -> tuple[set[frozenset[str]], dict]:
    path = resolve_output_path(root_dir / "adjacency_plain" / "adjacency_export.json")
    if path is None:
        return set(), {"dual_end_block_pairs": 0}
    grouped: dict[frozenset[str], set[str]] = defaultdict(set)
    dropped_unkeyed = 0
    for tr in read_json_auto(path).get("transitions", []):
        if not (tr.get("multi_lineage_supported") and tr.get("dual_end_structural_prefilter")):
            continue
        ends = [b if len(b := fam_blocks.get(str(tr.get(k, "")).rsplit(":", 1)[0], frozenset())) == 1 else None for k in ("end_a", "end_b")]
        if ends[0] is None or ends[1] is None or ends[0] == ends[1]:
            dropped_unkeyed += 1
            continue
        pair = frozenset((next(iter(ends[0])), next(iter(ends[1]))))
        for occ in tr.get("occurrences", []):
            if occ.get("genome"):
                grouped[pair].add(occ["genome"])
    out: set[frozenset[str]] = set()
    known = set(species_tree.genomes) if species_tree is not None else None
    for pair in sorted(grouped, key=sorted):
        gs = grouped[pair] & known if known is not None else grouped[pair]
        if len(gs) >= 2 and (species_tree is None or len(species_tree.independent_clades(gs)) >= 2):
            out.add(pair)
    return out, {"dual_end_block_pairs": len(out), "dual_end_block_pairs_dropped_unkeyed": dropped_unkeyed, "dual_end_block_pairs_dropped_single_clade": len(grouped) - len(out)}


def _skeleton_reconstruction_payload(
    hb: dict, atom_rows: list[dict], subgenome: dict[tuple[str, str], str],
    root_dir: Path, tree_newick: str, tree_leaves: set[str],
    ploidy_model: PloidyModel | None, positive_only_outgroups: list[str],
    *, view_node_id: str = "root", dollo_tiebreak: bool, coupled_rct_tiebreak: bool,
) -> dict:
    composition, leaf_adj, audit, skel_data = _skeleton_leaf_compositions(hb, atom_rows, subgenome, view_node_id)
    unassessed = sorted(tree_leaves - {k.partition(":")[0] for k in composition})
    fam_blocks = _view_fam_blocks(_select_skeleton_view(hb, view_node_id))
    junc_pairs = _skeleton_junction_supported_pairs(root_dir, _locus_fam_blocks(atom_rows, skel_data["locus_block_spans"]))
    supported_by: dict[frozenset[str], set[str]] = defaultdict(set)
    positional_by: dict[frozenset[str], set[str]] = defaultdict(set)
    for loc in skel_data["locus_block_spans"]:
        leaf = subgenome.get(loc, loc[0])
        comp = composition.get(f"{leaf}:{loc[1]}", ())
        joined = junc_pairs.get(loc, set())
        for pair in {frozenset((a, b)) for a, b in zip(comp, comp[1:]) if a != b}:
            (supported_by if pair in joined else positional_by)[pair].add(leaf)
    try:
        stree = SpeciesTree.from_newick(tree_newick, tree_leaves)
    except ValueError:
        stree = None
    dual_end_pairs, dual_end_audit = _dual_end_corroborated_block_pairs(root_dir, fam_blocks, stree)
    obs_pairs = set(supported_by) | set(positional_by)
    dual_end_pairs &= obs_pairs
    junc_backed = bool(junc_pairs)
    ev_state = "junction+dual_end_rekeyed" if (junc_pairs and dual_end_pairs) else ("junction_rekeyed" if junc_pairs else ("dual_end_rekeyed" if dual_end_pairs else "none_yet"))

    nodes_result = reconstruct_nodes(
        tree_newick, composition=composition, wgd_annotations=ploidy_model,
        leaf_adjacencies=dict(leaf_adj), adjacency_evidence=dual_end_pairs or None,
        adjacency_support={p: supported_by.get(p, set()) for p in obs_pairs} if junc_backed else None,
        adjacency_weights={p: float(len(supported_by.get(p, ())) + 0.5 * len(positional_by.get(p, ()))) for p in obs_pairs} if junc_backed else None,
        dollo_tiebreak=dollo_tiebreak, positive_only_leaves=positive_only_outgroups or None,
        coupled_rct_tiebreak=coupled_rct_tiebreak, unassessed_leaves=unassessed or None,
    )
    dir_states, dir_amb = _resolve_directed_pair_states(nodes_result, skel_data["directed_observations"])
    struct_evs: list[dict] = []
    tree_root_named = TreeNode.from_newick(tree_newick).ensure_node_names()
    tree_newick = tree_root_named.write_newick()
    for node in tree_root_named.traverse("preorder"):
        for ch in node.children:
            struct_evs.extend(
                _classify_skeleton_structural_events(
                    node.name, ch.name, [list(u) for u in nodes_result.nodes[node.name].chromosomes],
                    dir_states.get(node.name, {}), dir_states.get(ch.name, {}),
                )
            )
    struct_evs.sort(key=lambda ev: (ev["parent"], ev["child"], ev["name"]))
    return {
        "mode": "hierarchical", "alphabet": "hierarchical_view_blocks", "evidence": ev_state,
        "evidence_counts": {"junction_block_pairs": len({p for ps in junc_pairs.values() for p in ps}), **dual_end_audit},
        "view_node_id": audit["view_node_id"], "unassessed_leaves": unassessed, "tree_newick": tree_newick,
        "positive_only_outgroups": list(positive_only_outgroups), "audit": audit,
        "leaf_segments": {k: list(s) for k, s in sorted(skel_data["leaf_segments"].items())},
        "directed_ambiguous": {nid: r for nid, r in sorted(dir_amb.items())},
        "leaf_compositions": {k: list(u) for k, u in sorted(composition.items())},
        "nodes": {
            nid: {"chromosomes": [list(u) for u in st.chromosomes], "adjacencies": sorted(sorted(p) for p in st.adjacencies), "copy_counts": dict(sorted(st.copy_counts.items())), "families": sorted(st.families), "multiplicity": st.multiplicity}
            for nid, st in sorted(nodes_result.nodes.items())
        },
        "events": [{"parent": ev.parent, "child": ev.child, "kind": ev.kind, "families": list(ev.families), "detail": ev.detail} for ev in nodes_result.events],
        "ambiguous_branches": [dict(i) for i in nodes_result.ambiguous_branches],
        "unassessed_characters_count": len(nodes_result.unassessed_characters),
        "coupled_rct_resolutions": [dict(i) for i in nodes_result.coupled_rct_resolutions],
        "structural_events": struct_evs,
    }
