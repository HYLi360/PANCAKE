#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""[LEGACY] MSU condensation, frozen catalog loading, shadow filtering, and de-ghosting (§2.6).

Frozen maintenance-only module implementing the legacy unordered
global-signature MSU alphabet and 8-round de-ghosting / spatial-reassignment
patch chain.  New work should target :mod:`pancake.ancestral.contiguous`.
"""

from __future__ import annotations

import csv
import json
import statistics
from collections import Counter, defaultdict
from pathlib import Path

from pancake.ancestral.outgroup import (
    _basal_outgroup_leaves as _basal_outgroup_leaves,
    _signed_extremity_corroborated_pairs as _signed_extremity_corroborated_pairs,
)
from pancake.ancestral.skeleton import _read_tsv
from pancake.ancestral.views import _short_genome
from pancake.multigenome._io import read_json_auto, resolve_output_path
from pancake.sim.tree import TreeNode


def _decompose_allopolyploids(
    tree: TreeNode, locus_parent: dict[tuple[str, str], str], poly_genomes: set[str]
) -> tuple[TreeNode, dict[tuple[str, str], str], dict[str, str], dict[str, list[str]]]:
    leaf_names = {n.name for n in tree.traverse("preorder") if n.is_leaf()}

    def resolvable(locus: tuple[str, str]) -> bool:
        p = locus_parent[locus]
        return p in leaf_names and p != locus[0] and p not in poly_genomes

    by_genome: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for locus in locus_parent:
        if locus[0] in poly_genomes and locus[0] in leaf_names:
            by_genome[locus[0]].append(locus)
    donors: set[str] = set()
    unresolved: dict[str, list[str]] = {}
    for genome, loci in sorted(by_genome.items()):
        unknown = [locus[1] for locus in loci if not resolvable(locus)]
        parents = {locus_parent[locus] for locus in loci if resolvable(locus)}
        if unknown or len(parents) < 2:
            if unknown:
                unresolved[genome] = unknown
            continue
        donors.add(genome)
    if not donors:
        return tree, {}, {}, unresolved
    subgenome, labels = {}, {}
    for locus in sorted(locus_parent):
        g, c = locus
        if g not in donors:
            continue
        p = locus_parent[locus]
        leaf = f"{g}__sub_{p}"
        labels[leaf] = f"{_short_genome(g)} [{_short_genome(p)} subgenome]"
        subgenome[locus] = leaf
    if not subgenome:
        return tree, {}, {}, {}
    nested: dict[str, set[str]] = defaultdict(set)
    for locus, leaf in subgenome.items():
        nested[locus_parent[locus]].add(leaf)
    for p in nested:
        labels[f"{p}__lineage"] = f"{_short_genome(p)} lineage"

    def rebuild(node: TreeNode) -> TreeNode:
        copy = TreeNode(name=node.name, dist=node.dist)
        for child in node.children:
            if not child.is_leaf():
                copy.add_child(rebuild(child))
            elif child.name in nested:
                hub = TreeNode(name=f"{child.name}__lineage", dist=child.dist)
                hub.add_child(TreeNode(name=child.name, dist=child.dist))
                for leaf in sorted(nested[child.name]):
                    hub.add_child(TreeNode(name=leaf, dist=child.dist))
                copy.add_child(hub)
            elif child.name not in donors:
                copy.add_child(TreeNode(name=child.name, dist=child.dist))
        return copy

    return rebuild(tree), subgenome, labels, unresolved


def _junction_supported_pairs(
    root_dir: Path,
    fam_to_msu: dict[str, str],
    valid_msus_by_locus: dict[tuple[str, str], set[str]] | None = None,
) -> dict[tuple[str, str], set[frozenset[str]]]:
    path = resolve_output_path(root_dir / "adjacency_plain" / "junctions.tsv")
    if path is None:
        return {}
    by_locus: dict[tuple[str, str], list[tuple[int, int, dict[str, str]]]] = defaultdict(list)
    for idx, row in enumerate(_read_tsv(path)):
        bp_raw = row.get("breakpoint_order", "")
        bp = int(bp_raw) if str(bp_raw).strip().lstrip("-").isdigit() else idx
        by_locus[(row["genome"], row["chromosome"])].append((bp, idx, row))
    out: dict[tuple[str, str], set[frozenset[str]]] = defaultdict(set)
    for locus, entries in by_locus.items():
        entries.sort(key=lambda item: (item[0], item[1]))
        allowed = valid_msus_by_locus.get(locus) if valid_msus_by_locus is not None else None
        last_msu = prev_right = None
        for _, _, row in entries:
            lk, rk = row.get("left_key", ""), row.get("right_key", "")
            if prev_right is not None and lk != prev_right:
                last_msu = None
            for k in (lk, rk):
                mid = fam_to_msu.get(k)
                if mid is not None and (allowed is None or mid in allowed):
                    if last_msu is not None and last_msu != mid:
                        out[locus].add(frozenset((last_msu, mid)))
                    last_msu = mid
            prev_right = rk
    return dict(out)


def _linearize_locus_msus(centroid_items: list[tuple[float, str, int]], phys_edges: Counter[frozenset[str]]) -> list[str]:
    centroid_order = [it[1] for it in centroid_items]
    if len(centroid_order) <= 2 or not phys_edges:
        return centroid_order
    if {frozenset((a, b)) for a, b in zip(centroid_order, centroid_order[1:]) if a != b} <= set(phys_edges):
        return centroid_order
    wpos = {it[1]: it[0] for it in centroid_items}
    adj: dict[str, list[str]] = defaultdict(list)
    deg: Counter[str] = Counter()
    for pair in phys_edges:
        a, b = sorted(pair)
        adj[a].append(b)
        adj[b].append(a)
        deg[a] += 1
        deg[b] += 1
    visited, order = set(), []
    for start in sorted(centroid_order, key=lambda m: (deg[m] != 1, deg[m] == 0, wpos[m], m)):
        cur: str | None = start
        while cur is not None and cur not in visited:
            visited.add(cur)
            order.append(cur)
            cands = [n for n in adj[cur] if n not in visited]
            if not cands:
                break
            cands.sort(key=lambda n: (-phys_edges[frozenset((cur, n))], deg[n], abs(wpos[n] - wpos[cur]), n))
            cur = cands[0]
    return order


def _dual_end_corroborated_pairs(root_dir: Path, fam_to_msu: dict[str, str]) -> set[frozenset[str]]:
    path = resolve_output_path(root_dir / "adjacency_plain" / "adjacency_export.json")
    if path is None:
        return set()
    out: set[frozenset[str]] = set()
    for tr in read_json_auto(path).get("transitions", []):
        if tr.get("multi_lineage_supported") and tr.get("dual_end_structural_prefilter"):
            ma = fam_to_msu.get(str(tr.get("end_a", "")).rsplit(":", 1)[0])
            mb = fam_to_msu.get(str(tr.get("end_b", "")).rsplit(":", 1)[0])
            if ma and mb and ma != mb:
                out.add(frozenset((ma, mb)))
    return out


def _locus_msu_from_raw(by_locus_raw: dict[tuple[str, str], list[dict]]) -> dict[tuple[str, str], dict[str, list[tuple[float, int, int]]]]:
    out: dict[tuple[str, str], dict[str, list[tuple[float, int, int]]]] = defaultdict(lambda: defaultdict(list))
    for loc, rows in by_locus_raw.items():
        for rr in rows:
            if (mid := rr["msu_id"]) != "unknown":
                out[loc][mid].append((0.5 * (rr["start"] + rr["end"]), rr["n_columns"], rr["end"] - rr["start"] + 1))
    return out


def _locus_valid_sets(
    by_locus_msu: dict[tuple[str, str], dict[str, list[tuple[float, int, int]]]],
    subgenome: dict[tuple[str, str], str],
    *,
    min_locus_msu_fraction: float,
    min_locus_msu_columns: int,
) -> tuple[dict[tuple[str, str], set[str]], dict[tuple[str, str], list[tuple[float, str, int]]], int]:
    leaf_max: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for (g, c), mdict in by_locus_msu.items():
        leaf = subgenome.get((g, c), g)
        for mid, entries in mdict.items():
            tot = sum(x[1] for x in entries)
            if tot > leaf_max[leaf][mid]:
                leaf_max[leaf][mid] = tot
    valid_by_loc, centroids, filtered = {}, {}, 0
    for (g, c), mdict in sorted(by_locus_msu.items()):
        leaf = subgenome.get((g, c), g)
        items, raw_items = [], []
        for mid, entries in mdict.items():
            tot = sum(x[1] for x in entries)
            wpos = sum(x[0] * x[1] for x in entries) / max(1, tot)
            raw_items.append((wpos, mid, tot))
            m_in = leaf_max[leaf][mid]
            if min_locus_msu_fraction > 0.0 and m_in > 0 and tot < min_locus_msu_fraction * m_in:
                filtered += 1
                continue
            items.append((wpos, mid, tot))
        items = items or raw_items
        max_c = max(x[2] for x in items)
        kept = sorted((x for x in items if x[2] >= min_locus_msu_columns or x[2] == max_c), key=lambda x: (x[0], x[1]))
        centroids[(g, c)] = kept
        valid_by_loc[(g, c)] = {x[1] for x in kept}
    return valid_by_loc, centroids, filtered


def _intrachrom_paralog_shadow_indices(
    raw_rows: list[dict],
    genome: str,
    cid: str,
    valid_here: set[str],
    by_fam: dict[str, dict[str, Counter]],
    msu_signature: dict[str, dict[str, str | None]],
    ref_genomes: list[str],
) -> set[int]:
    cand_indices, present_msus, chr_fam_counts = [], set(), Counter()
    for idx, rr in enumerate(raw_rows):
        mid = rr["msu_id"]
        if mid == "unknown" or mid not in valid_here:
            continue
        sc = msu_signature.get(mid, {}).get(genome)
        if sc is not None and sc != cid:
            continue
        cand_indices.append(idx)
        present_msus.add(mid)
        chr_fam_counts[rr["atom_id"]] += 1
    if len(present_msus) <= 1:
        return set()

    def _is_mc(aid: str) -> bool:
        return chr_fam_counts[aid] >= 2 or any(len(ch) > 1 for ch in by_fam.get(aid, {}).values())

    strict_msus = {raw_rows[i]["msu_id"] for i in cand_indices if not _is_mc(raw_rows[i]["atom_id"])}
    n = len(raw_rows)
    anchors: list[str | None] = [None] * n
    for i in cand_indices:
        aid, mid = raw_rows[i]["atom_id"], raw_rows[i]["msu_id"]
        if not _is_mc(aid) or (mid not in strict_msus and chr_fam_counts[aid] == 1):
            anchors[i] = mid
    left_a: list[str | None] = [None] * n
    right_a: list[str | None] = [None] * n
    last = nxt = None
    for i in range(n):
        left_a[i] = last
        if anchors[i] is not None:
            last = anchors[i]
    for i in range(n - 1, -1, -1):
        right_a[i] = nxt
        if anchors[i] is not None:
            nxt = anchors[i]
    own_domain = {
        raw_rows[i]["atom_id"] for i in cand_indices
        if chr_fam_counts[raw_rows[i]["atom_id"]] >= 2 and raw_rows[i]["msu_id"] in (left_a[i], right_a[i])
    }
    pcache: dict[tuple[str, str, str], bool] = {}

    def _is_partner(aid: str, mid: str, other: str) -> bool:
        key = (aid, mid, other)
        if key not in pcache:
            sm, so, gmap = msu_signature.get(mid, {}), msu_signature.get(other, {}), by_fam.get(aid, {})
            pcache[key] = any(
                (cm := sm.get(g)) is not None and (co := so.get(g)) is not None and cm != co and gmap.get(g, {}).get(co, 0) > 0
                for g in ref_genomes
            )
        return pcache[key]

    shadows: set[int] = set()
    for i in cand_indices:
        aid, mid = raw_rows[i]["atom_id"], raw_rows[i]["msu_id"]
        if not _is_mc(aid) or mid in (left_a[i], right_a[i]):
            continue
        la, ra = left_a[i], right_a[i]
        if la is not None and la == ra and la != mid:
            if _is_partner(aid, mid, la) or (chr_fam_counts[aid] >= 2 and aid in own_domain):
                shadows.add(i)
        elif chr_fam_counts[aid] >= 2 and aid in own_domain:
            other = la if ra is None else (ra if la is None else None)
            if other is not None and other != mid and _is_partner(aid, mid, other):
                shadows.add(i)
    return shadows


def _consolidate_ghost_signatures(
    full_sigs: dict[tuple[str | None, ...], list[str]],
    by_fam: dict[str, dict[str, Counter]],
    ref_genomes: list[str],
    *,
    max_flip: int = 1,
) -> tuple[dict[tuple[str | None, ...], list[str]], list[dict]]:
    if max_flip <= 0 or len(ref_genomes) < 4 or len(full_sigs) < 2:
        return full_sigs, []

    def sig_weight(sig: tuple[str | None, ...], aids: list[str]) -> int:
        return sum(by_fam[a][g].get(sig[i], 0) for a in aids for i, g in enumerate(ref_genomes) if g in by_fam[a])

    def is_mc(aids: list[str]) -> bool:
        return any(len(by_fam[a][g]) > 1 for a in aids for g in ref_genomes if g in by_fam[a])

    merged, changed = [], True
    while changed:
        changed = False
        order = sorted(full_sigs, key=lambda s: (-len(full_sigs[s]), -sig_weight(s, full_sigs[s]), tuple(x or "" for x in s)))
        for i, sig_a in enumerate(order):
            if sig_a not in full_sigs:
                continue
            aids_a, wa = full_sigs[sig_a], sig_weight(sig_a, full_sigs[sig_a])
            for sig_b in order[i + 1 :]:
                if sig_b not in full_sigs:
                    continue
                aids_b = full_sigs[sig_b]
                common = [(g, x, y) for g, x, y in zip(ref_genomes, sig_a, sig_b) if x is not None and y is not None]
                if len(common) < max(3, len(ref_genomes) - 2):
                    continue
                differ = [(g, x, y) for g, x, y in common if x != y]
                if not differ:
                    continue
                wb = sig_weight(sig_b, aids_b)
                lone_mc = len(aids_b) == 1 and all(len(by_fam[aids_b[0]][g]) > 1 for g in ref_genomes if g in by_fam[aids_b[0]])
                eff_flip, ratio_lim = (max_flip + 1, 0.25) if lone_mc else (max_flip, 0.5)
                if len(differ) > eff_flip or wb > ratio_lim * wa or not is_mc(aids_b):
                    continue
                support, contained = 0, True
                for g, ca, cb in differ:
                    for aid in aids_b:
                        if g not in by_fam[aid]:
                            continue
                        ch = by_fam[aid][g]
                        if set(ch) - {ca, cb}:
                            contained = False
                            break
                        if ch.get(ca, 0) > 0:
                            support += 1
                    if not contained:
                        break
                if not contained or support == 0:
                    continue
                aids_a.extend(aids_b)
                merged.append(
                    {
                        "main_signature": {g: sig_a[j] for j, g in enumerate(ref_genomes) if sig_a[j] is not None},
                        "ghost_signature": {g: sig_b[j] for j, g in enumerate(ref_genomes) if sig_b[j] is not None},
                        "differing_genomes": [g for g, _, _ in differ],
                        "agreeing_genomes": len(common) - len(differ),
                        "ghost_families": len(aids_b), "ghost_columns": wb, "main_columns": wa,
                    }
                )
                del full_sigs[sig_b]
                changed = True
                break
            if changed:
                break
    return full_sigs, merged


def _spatially_reassign_partial_families(
    fam_to_msu: dict[str, str],
    by_fam: dict[str, dict[str, Counter]],
    by_locus_raw: dict[tuple[str, str], list[dict]],
    msu_signature: dict[str, dict[str, str | None]],
    ref_genomes: list[str],
    subgenome: dict[tuple[str, str], str],
    *,
    min_locus_msu_fraction: float,
    min_locus_msu_columns: int,
    max_mismatch: int = 1,
    max_passes: int = 4,
    multicopy_consistent_candidates: bool = True,
) -> tuple[dict[str, str], dict]:
    msu_sig_t = {mid: tuple(sig.get(g) for g in ref_genomes) for mid, sig in msu_signature.items()}
    sig_of = {aid: tuple(gm[g].most_common(1)[0][0] if g in gm else None for g in ref_genomes) for aid, gm in by_fam.items()}

    def consistent(aid: str, mid: str) -> bool:
        sig = msu_sig_t[mid]
        return all(sig[i] is None or g not in by_fam[aid] or by_fam[aid][g].get(sig[i], 0) > 0 for i, g in enumerate(ref_genomes))

    unresolved = sorted(a for a in by_fam if a not in fam_to_msu)
    stats = {
        "families_unassigned_before": len(unresolved), "resolved_unique_candidate": 0,
        "resolved_both_flanks": 0, "resolved_multicopy_flanks": 0, "passes": 0,
        "resolved_by_msu": {}, "remaining_unknown": len(unresolved),
    }
    resolved_counts: Counter[str] = Counter()
    for p_idx in range(max_passes):
        stats["passes"] = p_idx + 1
        valid, _, _ = _locus_valid_sets(_locus_msu_from_raw(by_locus_raw), subgenome, min_locus_msu_fraction=min_locus_msu_fraction, min_locus_msu_columns=min_locus_msu_columns)
        ordered_by_loc = {loc: sorted(rows, key=lambda r: (r["start"], r["end"])) for loc, rows in by_locus_raw.items()}
        context = {
            loc: [mid if (mid := fam_to_msu.get(r["atom_id"])) in valid.get(loc, set()) else None for r in rows]
            for loc, rows in ordered_by_loc.items()
        }
        new_assign: dict[str, str] = {}
        for aid in unresolved:
            if aid in fam_to_msu:
                continue
            sig = sig_of[aid]
            cands = sorted(
                mid for mid, other in msu_sig_t.items()
                if sum(a is not None and b is not None and a != b for a, b in zip(sig, other)) <= max_mismatch and consistent(aid, mid)
            )
            mc_fb = False
            if len(cands) == 1:
                new_assign[aid] = cands[0]
                stats["resolved_unique_candidate"] += 1
                continue
            if not cands and multicopy_consistent_candidates:
                n_ref = sum(g in by_fam[aid] for g in ref_genomes)
                if n_ref >= min(2, len(ref_genomes)) and any(len(by_fam[aid][g]) > 1 for g in ref_genomes if g in by_fam[aid]):
                    cands = sorted(mid for mid in msu_sig_t if consistent(aid, mid))
                    mc_fb = bool(cands)
            if not cands:
                continue
            scores, both_hits = Counter(), Counter()
            for loc, rows in ordered_by_loc.items():
                ctx = context[loc]
                for i, rr in enumerate(rows):
                    if rr["atom_id"] != aid:
                        continue
                    left = next((ctx[j] for j in range(i - 1, -1, -1) if ctx[j] is not None), None)
                    right = next((ctx[j] for j in range(i + 1, len(rows)) if ctx[j] is not None), None)
                    if left is not None and left == right:
                        if left in cands:
                            scores[left] += 4
                            both_hits[left] += 1
                    else:
                        for c in cands:
                            scores[c] += 2 * ((c == left) + (c == right))
            if not scores:
                continue
            best = max(scores.values())
            winners = sorted(m for m, s in scores.items() if s == best)
            if best >= 4 and len(winners) == 1 and (not mc_fb or both_hits[winners[0]] >= 1):
                new_assign[aid] = winners[0]
                stats["resolved_multicopy_flanks" if mc_fb else "resolved_both_flanks"] += 1
        if not new_assign:
            break
        for aid, mid in sorted(new_assign.items()):
            fam_to_msu[aid] = mid
            resolved_counts[mid] += 1
            for rows in by_locus_raw.values():
                for rr in rows:
                    if rr["atom_id"] == aid:
                        rr["msu_id"] = mid
        unresolved = [a for a in unresolved if a not in fam_to_msu]
    stats["remaining_unknown"] = len(unresolved)
    stats["resolved_by_msu"] = dict(sorted(resolved_counts.items()))
    return fam_to_msu, stats


def _classify_unknown_reason(aid: str, by_fam: dict[str, dict[str, Counter]], msu_signature: dict[str, dict[str, str | None]], ref_genomes: list[str]) -> str:
    gmap = by_fam.get(aid)
    if not gmap:
        return "unassigned"
    if sum(g in gmap for g in ref_genomes) <= 1:
        return "lineage_private"
    if not msu_signature:
        return "unassigned"
    min_c = min(
        sum(sig.get(g) is not None and g in gmap and gmap[g].get(sig[g], 0) <= 0 for g in ref_genomes)
        for sig in msu_signature.values()
    )
    return "ambiguous_flank" if min_c == 0 else ("lineage_shifted_small" if min_c == 1 else "divergent_signature")


def _resolve_leaf_instances(
    view_raw: dict[tuple[str, str], list[dict]],
    view_valid: dict[tuple[str, str], set[str]],
    by_fam: dict[str, dict[str, Counter]],
    msu_signature: dict[str, dict[str, str | None]],
    ref_genomes: list[str],
    *,
    filter_leaf_shadows: bool = True,
    filter_intrachrom_shadows: bool = True,
    rebind_homeolog_shadows: bool = True,
    max_passes: int = 2,
) -> dict:
    stats = {"enabled": True, "passes": 0, "resolved_instance_homeolog": 0, "resolved_instance_single_shift": 0, "rebound_homeolog_shadows": 0}
    if not msu_signature:
        return stats

    def _copy_conf(aid: str, mid: str) -> int:
        gm, sig = by_fam.get(aid, {}), msu_signature[mid]
        return sum(sig.get(g) is not None and g in gm and gm[g].get(sig[g], 0) <= 0 for g in ref_genomes)

    def _is_partner(aid: str, orig_m: str, tgt_m: str) -> bool:
        gm, so, st = by_fam.get(aid, {}), msu_signature.get(orig_m, {}), msu_signature.get(tgt_m, {})
        return any((co := so.get(g)) is not None and (ct := st.get(g)) is not None and co != ct and gm.get(g, {}).get(ct, 0) > 0 for g in ref_genomes)

    for p_idx in range(max_passes):
        stats["passes"] = p_idx + 1
        changed = 0
        for genome, cid in sorted(view_raw):
            rows = sorted(view_raw[(genome, cid)], key=lambda r: (r["start"], r["end"]))
            valid_here = view_valid.get((genome, cid), set())
            if not valid_here:
                continue
            intra = (
                _intrachrom_paralog_shadow_indices(rows, genome, cid, valid_here, by_fam, msu_signature, ref_genomes)
                if (filter_leaf_shadows and filter_intrachrom_shadows) else set()
            )
            chr_counts = Counter(r["atom_id"] for r in rows)
            ctx = [
                None if (
                    (mid := rr["msu_id"]) == "unknown" or mid not in valid_here
                    or (filter_leaf_shadows and (sc := msu_signature.get(mid, {}).get(genome)) is not None and sc != cid)
                    or idx in intra
                ) else mid
                for idx, rr in enumerate(rows)
            ]
            n = len(rows)
            lm, rm = [None] * n, [None] * n
            last = nxt = None
            for i in range(n):
                lm[i] = last
                if ctx[i] is not None:
                    last = ctx[i]
            for i in range(n - 1, -1, -1):
                rm[i] = nxt
                if ctx[i] is not None:
                    nxt = ctx[i]
            for idx, rr in enumerate(rows):
                la, ra = lm[idx], rm[idx]
                if la is None or la != ra:
                    continue
                if (tsc := msu_signature.get(la, {}).get(genome)) is not None and tsc != cid:
                    continue
                aid, cur_mid = rr["atom_id"], rr["msu_id"]
                gmap = by_fam.get(aid, {})
                n_ref = sum(g in gmap for g in ref_genomes)
                if cur_mid == "unknown":
                    if n_ref < min(2, len(ref_genomes)):
                        continue
                    cc = _copy_conf(aid, la)
                    if cc == 0:
                        rr["msu_id"], rr["instance_binding"] = la, "multicopy_homeolog_flank"
                        stats["resolved_instance_homeolog"] += 1
                        changed += 1
                    elif cc == 1 and n_ref >= min(3, len(ref_genomes)):
                        rr["msu_id"], rr["instance_binding"] = la, "conserved_flank_single_shift"
                        stats["resolved_instance_single_shift"] += 1
                        changed += 1
                elif rebind_homeolog_shadows and cur_mid != la:
                    so_c = msu_signature.get(cur_mid, {}).get(genome)
                    is_shadow = cur_mid not in valid_here or (so_c is not None and so_c != cid) or idx in intra
                    is_mc = chr_counts[aid] >= 2 or any(len(ch) > 1 for ch in gmap.values())
                    if is_shadow and is_mc and n_ref >= min(2, len(ref_genomes)) and _copy_conf(aid, la) <= 1 and _is_partner(aid, cur_mid, la):
                        rr["msu_id"], rr["instance_binding"] = la, "homeolog_shadow_rebound"
                        stats["rebound_homeolog_shadows"] += 1
                        changed += 1
        if changed == 0:
            break
    return stats


def _split_interleaved_msus(
    ordered_sigs: list[tuple[tuple[str | None, ...], list[str]]],
    atoms: list[dict[str, str]],
    by_fam: dict[str, dict[str, Counter]],
    ref_genomes: list[str],
    root_dir: Path,
    *,
    min_msu_columns: int,
    min_locus_msu_columns: int,
    min_locus_msu_fraction: float,
    filter_leaf_shadows: bool = True,
    filter_intrachrom_shadows: bool = True,
    basal_outgroups: set[str] | None = None,
) -> tuple[list[tuple[tuple[str | None, ...], list[str]]], list[dict]]:
    out_set = set(basal_outgroups or ())
    ingroup_refs = [g for g in ref_genomes if g not in out_set]
    if len(ingroup_refs) < 3 or len(ordered_sigs) < 2:
        return ordered_sigs, []
    ref_set = set(ref_genomes)
    t_fam_to_id, t_sig = {}, {}
    for idx, (sig, aids) in enumerate(ordered_sigs, start=1):
        tid = f"T{idx:03d}"
        t_sig[tid] = dict(zip(ref_genomes, sig))
        for a in aids:
            t_fam_to_id[a] = tid
    by_loc: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in atoms:
        if row["genome"] in ref_set:
            by_loc[(row["genome"], row["chromosome"])].append(
                {"start": int(row["start_order"]), "end": int(row["end_order"]), "n_columns": int(row["n_columns"]), "msu_id": t_fam_to_id.get(row["atom_id"], "unknown"), "atom_id": row["atom_id"]}
            )
    t_valid, _, _ = _locus_valid_sets(_locus_msu_from_raw(by_loc), {}, min_locus_msu_fraction=min_locus_msu_fraction, min_locus_msu_columns=min_locus_msu_columns)
    junc_sup = _junction_supported_pairs(root_dir, t_fam_to_id, valid_msus_by_locus=t_valid)

    runs_by_tid: dict[str, dict[str, list[set[str]]]] = defaultdict(dict)
    intervening: dict[str, Counter[str]] = defaultdict(Counter)
    for (g, c), rows in sorted(by_loc.items()):
        vh = t_valid.get((g, c), set())
        if len(vh) <= 1:
            continue
        ordered = sorted(rows, key=lambda r: (r["start"], r["end"]))
        intra = _intrachrom_paralog_shadow_indices(ordered, g, c, vh, by_fam, t_sig, ref_genomes) if (filter_leaf_shadows and filter_intrachrom_shadows) else set()
        runs: list[tuple[str, set[str]]] = []
        for idx_r, rr in enumerate(ordered):
            tid = rr["msu_id"]
            if tid == "unknown" or tid not in vh or idx_r in intra:
                continue
            if filter_leaf_shadows and (sc := t_sig.get(tid, {}).get(g)) is not None and sc != c:
                continue
            if runs and runs[-1][0] == tid:
                runs[-1][1].add(rr["atom_id"])
            else:
                runs.append((tid, {rr["atom_id"]}))
        by_t: dict[str, list[tuple[int, set[str]]]] = defaultdict(list)
        for i_run, (tid, aset) in enumerate(runs):
            by_t[tid].append((i_run, aset))
        for tid, entries in by_t.items():
            if t_sig.get(tid, {}).get(g) in (None, c):
                runs_by_tid[tid][g] = [aset for _, aset in entries]
                for (i1, _), (i2, _) in zip(entries, entries[1:]):
                    for j in range(i1 + 1, i2):
                        intervening[tid][runs[j][0]] += 1

    ingroup_set = set(ingroup_refs)
    min_split_g = max(2, len(ingroup_refs) // 3)
    new_groups, split_records = [], []
    for idx, (sig, aids_raw) in enumerate(ordered_sigs, start=1):
        tid = f"T{idx:03d}"
        aids = sorted(set(aids_raw))
        g_runs = runs_by_tid.get(tid, {})
        n_multi = sum(len(rl) >= 2 for g, rl in g_runs.items() if g in ingroup_set)
        if n_multi < min_split_g or len(aids) < 2:
            new_groups.append((sig, aids))
            continue
        same, sep = Counter(), Counter()
        for rlist in g_runs.values():
            aid_r: dict[str, set[int]] = defaultdict(set)
            for ri, aset in enumerate(rlist):
                for a in aset:
                    aid_r[a].add(ri)
            pres = sorted(aid_r)
            for i, u in enumerate(pres):
                for v in pres[i + 1 :]:
                    (same if (aid_r[u] & aid_r[v]) else sep)[(u, v)] += 1
        adj: dict[str, set[str]] = defaultdict(set)
        for i, u in enumerate(aids):
            for v in aids[i + 1 :]:
                if same[(u, v)] > 0 and not (sep[(u, v)] >= min_split_g and sep[(u, v)] > same[(u, v)]):
                    adj[u].add(v)
                    adj[v].add(u)
        seen, comps = set(), []
        for a in aids:
            if a in seen:
                continue
            stack, comp = [a], []
            while stack:
                cur = stack.pop()
                if cur not in seen:
                    seen.add(cur)
                    comp.append(cur)
                    stack.extend(sorted(adj[cur] - seen))
            comps.append(sorted(comp))

        def _metrics(comp: list[str]) -> tuple[int, float]:
            nz = [s for g in ref_genomes if (s := sum(by_fam[a][g].most_common(1)[0][1] for a in comp if g in by_fam[a])) > 0]
            return sum(nz), (float(statistics.median(nz)) if nz else 0.0)

        valid_comps, small_aids = [], []
        for comp in comps:
            tc, mc = _metrics(comp)
            (valid_comps.append(comp) if (tc >= min_msu_columns and mc >= min_locus_msu_columns) else small_aids.extend(comp))
        if len(valid_comps) < 2:
            new_groups.append((sig, aids))
            continue
        leftover = 0
        for a in sorted(small_aids):
            aff = sorted(((sum(same[(min(a, v), max(a, v))] for v in vc), ci) for ci, vc in enumerate(valid_comps)), reverse=True)
            if aff[0][0] > 0 and (len(aff) == 1 or aff[0][0] > aff[1][0]):
                valid_comps[aff[0][1]].append(a)
            else:
                leftover += 1
        interv_tids = set(intervening[tid])
        junc_g = {
            g for g in g_runs
            if (sc := t_sig[tid].get(g)) is not None and any(frozenset((tid, it)) in junc_sup.get((g, sc), set()) for it in interv_tids)
        }
        sub_meta = []
        for vc in valid_comps:
            vs = sorted(set(vc))
            tc, mc = _metrics(vs)
            new_groups.append((sig, vs))
            sub_meta.append({"atom_ids": vs, "n_families": len(vs), "ref_columns": tc, "median_locus_columns": round(mc, 1)})
        split_records.append(
            {
                "signature": dict(zip(ref_genomes, sig)), "n_sub_msus": len(valid_comps),
                "n_multi_run_ref_genomes": n_multi, "n_ref_genomes_observed": len(g_runs),
                "junction_corroborated_ref_genomes": len(junc_g),
                "unassigned_small_families": leftover, "sub_msus": sub_meta,
            }
        )
    new_groups.sort(
        key=lambda kv: (-sum(by_fam[a][g].most_common(1)[0][1] for a in kv[1] for g in ref_genomes if g in by_fam[a]), tuple(s or "" for s in kv[0]), tuple(kv[1]))
    )
    return new_groups, split_records


def _load_msu_catalog(catalog_dir: str | Path, *, run_id: str = ""):
    root = Path(catalog_dir)
    anc_dir = root if (root / "msu_map.tsv").is_file() else (root / "ancestral" if (root / "ancestral" / "msu_map.tsv").is_file() else None)
    if anc_dir is None:
        raise ValueError(f"MSU catalog not found under {root}: expected msu_map.tsv (directly or under ancestral/)")
    fam_to_msu, msu_records, msu_signature, msu_spans = {}, [], {}, {}
    with (anc_dir / "msu_map.tsv").open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            atom_ids, signature = json.loads(row["atom_ids"]), json.loads(row["signature"])
            rec = {"msu_id": row["msu_id"], "n_families": int(row["n_families"]), "ref_columns": int(row["ref_columns"]), "median_gene_span": int(row["median_gene_span"]), "signature": signature, "atom_ids": atom_ids}
            msu_records.append(rec)
            for aid in atom_ids:
                fam_to_msu[aid] = rec["msu_id"]
            msu_signature[rec["msu_id"]] = dict(signature)
            msu_spans[rec["msu_id"]] = rec["median_gene_span"]
    cat_run_id, cat_meta = run_id, {}
    if (evo_path := anc_dir / "karyotype_evolution.json").is_file():
        blob = json.loads(evo_path.read_text(encoding="utf-8"))
        cat_run_id, cat_meta = blob.get("run_id", run_id), blob.get("meta", {}) or {}
    sel = dict(cat_meta.get("ref_genome_selection", {}) or {})
    if not sel.get("ref_genomes"):
        sel = {"reason": "catalog_signatures_only", "ref_genomes": sorted({g for sig in msu_signature.values() for g in sig}), "excluded_outgroups": []}
    ref_genomes, excl_out = list(sel["ref_genomes"]), list(sel.get("excluded_outgroups", []))
    audit = {**sel, "reason": "catalog_frozen", "catalog_source": str(root.resolve()), "catalog_run_id": cat_run_id}
    cat_info = {"source_dir": str(root.resolve()), "source_run_id": cat_run_id, "n_catalog_msus": len(msu_records), "ref_genomes": ref_genomes, "excluded_outgroups": excl_out}
    return ref_genomes, excl_out, audit, fam_to_msu, msu_records, msu_signature, msu_spans, cat_info


def condense_msus(
    atoms: list[dict[str, str]],
    by_fam: dict[str, dict[str, Counter]],
    fam_spans_all: dict[str, list[int]],
    all_genomes: list[str],
    poly_genomes: set[str],
    resolved_tree: str,
    root_dir: Path,
    *,
    min_msu_columns: int,
    min_locus_msu_columns: int,
    min_locus_msu_fraction: float,
    consolidate_ghost_msus: bool,
    ghost_flip_tolerance: int,
    allow_partial_seeds: bool,
    allow_single_copy_partial_seeds: bool,
    defer_partial_assignment: bool,
    split_interleaved_msus: bool,
    auto_exclude_outgroup_refs: bool,
    outgroup_ref_min_fraction: float,
    auto_exclude_sparse_refs: bool,
    sparse_ref_min_fraction: float,
    filter_leaf_shadows: bool,
    filter_intrachrom_shadows: bool,
) -> dict:
    base_refs = [g for g in all_genomes if g not in poly_genomes] or all_genomes
    genome_cols: Counter[str] = Counter()
    for row in atoms:
        genome_cols[row["genome"]] += int(row["n_columns"])

    tree_obj = TreeNode.from_newick(resolved_tree)
    detected_out = _basal_outgroup_leaves(tree_obj, set(all_genomes))
    out_cands, excl_out, out_cols, in_med = [], [], None, None
    if auto_exclude_outgroup_refs:
        out_cands = [g for g in detected_out if g in set(base_refs)]
        if not detected_out:
            ref_reason = "no_unique_basal_outgroup"
        elif not out_cands:
            ref_reason = "already_polyploid_excluded"
        else:
            in_vals = [genome_cols[g] for g in base_refs if g not in out_cands and genome_cols[g] > 0]
            if in_vals:
                in_med = float(statistics.median(in_vals))
                out_cols = sum(genome_cols[g] for g in out_cands) / len(out_cands)
                if outgroup_ref_min_fraction > 0.0 and out_cols < outgroup_ref_min_fraction * in_med:
                    excl_out, ref_reason = list(out_cands), "excluded_low_coverage_basal_outgroup"
                else:
                    ref_reason = "candidate_kept_above_threshold"
            else:
                ref_reason = "no_ingroup_columns"
    else:
        detected_out, ref_reason = [], "disabled"

    rem_after = [g for g in base_refs if g not in set(excl_out)]
    excl_sparse, sparse_med = [], None
    if auto_exclude_sparse_refs and sparse_ref_min_fraction > 0.0 and len(rem_after) >= 4:
        det_set = set(_basal_outgroup_leaves(tree_obj, set(all_genomes)))
        rem_vals = [genome_cols[g] for g in rem_after if genome_cols[g] > 0]
        if rem_vals:
            sparse_med = float(statistics.median(rem_vals))
            scands = [g for g in rem_after if g not in det_set and genome_cols[g] < sparse_ref_min_fraction * sparse_med]
            if len(rem_after) - len(scands) >= 3:
                excl_sparse = sorted(scands)
    if excl_sparse:
        ref_reason = "excluded_outgroup_and_sparse_refs" if excl_out else ("excluded_sparse_ingroup_refs" if ref_reason != "disabled" else ref_reason)
    ref_genomes = [g for g in base_refs if g not in (set(excl_out) | set(excl_sparse))] or base_refs
    ref_selection = {
        "all_genomes": all_genomes, "polyploid_excluded": sorted(g for g in all_genomes if g in poly_genomes),
        "basal_outgroup_candidates": detected_out, "eligible_outgroup_candidates": out_cands,
        "excluded_outgroups": excl_out, "excluded_sparse_refs": excl_sparse,
        "sparse_ref_min_fraction": sparse_ref_min_fraction,
        "sparse_median_columns": round(sparse_med, 1) if sparse_med is not None else None,
        "outgroup_columns_per_genome": round(out_cols, 1) if out_cols is not None else None,
        "ingroup_median_columns": round(in_med, 1) if in_med is not None else None,
        "min_fraction": outgroup_ref_min_fraction, "reason": ref_reason, "ref_genomes": ref_genomes,
    }

    sig_fams: dict[tuple[str | None, ...], list[str]] = defaultdict(list)
    for aid, gm in by_fam.items():
        if sum(g in gm for g in ref_genomes) >= min(2, len(ref_genomes)):
            sig_fams[tuple(gm[g].most_common(1)[0][0] if g in gm else None for g in ref_genomes)].append(aid)

    def _weight(aids: list[str]) -> int:
        return sum(by_fam[a][g].most_common(1)[0][1] for a in aids for g in ref_genomes if g in by_fam[a])

    full_sigs = {sig: list(aids) for sig, aids in sig_fams.items() if None not in sig and _weight(aids) >= min_msu_columns}

    def _assign_partials(assigned: set[str]) -> None:
        for sig, aids in sig_fams.items():
            if None not in sig or sig in full_sigs or any(a in assigned for a in aids):
                continue
            matches = [fs for fs in full_sigs if all(a is None or b is None or a == b for a, b in zip(sig, fs))]
            if len(matches) == 1:
                full_sigs[matches[0]].extend(aids)
                assigned.update(aids)

    assigned_partial: set[str] = set()
    if not defer_partial_assignment:
        _assign_partials(assigned_partial)

    partial_seed_created = sc_partial_created = 0
    if allow_partial_seeds and len(ref_genomes) >= 4:
        pcands = []
        for sig, aids in sig_fams.items():
            if None not in sig or any(a in assigned_partial for a in aids) or sum(x is not None for x in sig) < len(ref_genomes) - 1:
                continue
            w, nf = _weight(aids), len(aids)
            if not ((nf >= 2 and w >= min_msu_columns) or (nf == 1 and w >= 2 * min_msu_columns)):
                continue
            confs = {fs: sum(a is not None and b is not None and a != b for a, b in zip(sig, fs)) for fs in full_sigs}
            min_conf = min(confs.values(), default=999)
            if min_conf == 0:
                continue
            is_sc = False
            if min_conf == 1:
                if not allow_single_copy_partial_seeds:
                    continue
                sc_ok = all(
                    len(by_fam[a].get(ref_genomes[ig], {})) <= 1 and by_fam[a].get(ref_genomes[ig], {}).get(cb, 0) == 0
                    for fs, c in confs.items() if c == 1
                    for ig, (ca, cb) in enumerate(zip(sig, fs)) if ca is not None and cb is not None and ca != cb
                    for a in aids
                )
                if not sc_ok:
                    continue
                is_sc = True
            pcands.append((w, sig, aids, is_sc))
        pcands.sort(key=lambda x: (-x[0], tuple(s or "" for s in x[1])))
        for _, sig, aids, is_sc in pcands:
            if any(a in assigned_partial for a in aids):
                continue
            matches = [fs for fs in full_sigs if all(a is None or b is None or a == b for a, b in zip(sig, fs))]
            if len(matches) == 1:
                full_sigs[matches[0]].extend(aids)
            elif not matches:
                full_sigs[sig] = list(aids)
                partial_seed_created += 1
                sc_partial_created += int(is_sc)
            else:
                continue
            assigned_partial.update(aids)

    if not full_sigs:
        full_sigs = {sig: list(aids) for sig, aids in sig_fams.items()}
    if defer_partial_assignment:
        _assign_partials(assigned_partial)

    n_before_ghost = len(full_sigs)
    ghost_merges: list[dict] = []
    if consolidate_ghost_msus:
        full_sigs, ghost_merges = _consolidate_ghost_signatures(full_sigs, by_fam, ref_genomes, max_flip=ghost_flip_tolerance)
    if defer_partial_assignment and ghost_merges:
        _assign_partials(assigned_partial)

    ordered_sigs = sorted(full_sigs.items(), key=lambda kv: (-_weight(kv[1]), tuple(s or "" for s in kv[0])))
    spatial_splits: list[dict] = []
    if split_interleaved_msus:
        basal_out_cands = set(ref_selection.get("basal_outgroup_candidates", ()))
        ordered_sigs, spatial_splits = _split_interleaved_msus(
            ordered_sigs, atoms, by_fam, ref_genomes, root_dir,
            min_msu_columns=min_msu_columns, min_locus_msu_columns=min_locus_msu_columns,
            min_locus_msu_fraction=min_locus_msu_fraction,
            filter_leaf_shadows=filter_leaf_shadows, filter_intrachrom_shadows=filter_intrachrom_shadows,
            basal_outgroups=basal_out_cands,
        )

    fam_to_msu, msu_records, msu_spans, atoms_to_mid = {}, [], {}, {}
    for idx, (sig, aids) in enumerate(ordered_sigs, start=1):
        mid = f"M{idx:02d}"
        aids_s = sorted(set(aids))
        atoms_to_mid[tuple(aids_s)] = mid
        for a in aids_s:
            fam_to_msu[a] = mid
        per_g: dict[str, int] = defaultdict(int)
        for a in aids_s:
            med_a = int(round(statistics.median(fam_spans_all[a])))
            for g in by_fam[a]:
                per_g[g] += med_a
        msu_spans[mid] = max(1, int(round(statistics.median(per_g.values()))) if per_g else 100)
        msu_records.append(
            {"msu_id": mid, "n_families": len(aids_s), "ref_columns": _weight(aids_s), "median_gene_span": msu_spans[mid], "signature": dict(zip(ref_genomes, sig)), "atom_ids": aids_s}
        )
    msu_signature = {r["msu_id"]: dict(r["signature"]) for r in msu_records}
    for srec in spatial_splits:
        for sub in srec["sub_msus"]:
            sub["msu_id"] = atoms_to_mid.get(tuple(sub.pop("atom_ids")), "unknown")
    return {
        "ref_genomes": ref_genomes, "excluded_outgroups": excl_out, "ref_genome_selection": ref_selection,
        "fam_to_msu": fam_to_msu, "msu_records": msu_records, "msu_signature": msu_signature,
        "msu_spans": msu_spans, "ghost_merges": ghost_merges, "partial_seed_created": partial_seed_created,
        "single_copy_partial_seed_created": sc_partial_created, "spatial_msu_splits": spatial_splits,
        "n_msus_before_consolidation": n_before_ghost,
    }
