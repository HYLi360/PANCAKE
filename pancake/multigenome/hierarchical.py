#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Tree-indexed hierarchical syntenic blocks over global atoms (ARCHITECTURE §0.5, §2.5)."""

from __future__ import annotations

import hashlib
import json
import statistics
from collections import defaultdict
from typing import TYPE_CHECKING

from pancake.multigenome.tree import SpeciesTree

if TYPE_CHECKING:
    from pancake.multigenome.atoms import AtomInstance, Atomization

Extremity = tuple[str, str]


def _digest(prefix: str, payload: object) -> str:
    text = json.dumps(payload, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return prefix + hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


def _flip(sign: str) -> str:
    return "-" if sign == "+" else "+"


def _canonical_adjacency(la: str, ls: str, ra: str, rs: str):
    fwd = ((la, ls), (ra, rs))
    rev = ((ra, _flip(rs)), (la, _flip(ls)))
    return fwd if fwd <= rev else rev


def _canonical_chain(chain: list[tuple[str, str]]) -> tuple[tuple[tuple[str, str], ...], str]:
    fwd = tuple(chain)
    rev = tuple((a, _flip(s)) for a, s in reversed(chain))
    return (rev, "-") if rev < fwd else (fwd, "+")


def build_hierarchical_blocks(atoms: Atomization, species_tree: SpeciesTree) -> dict:
    """Build postorder tree-indexed ancestral syntenic blocks over ``atoms``."""
    by_locus: dict[tuple[str, str], list[AtomInstance]] = defaultdict(list)
    for fam in atoms.families:
        for inst in fam.instances:
            by_locus[(inst.genome, inst.chromosome)].append(inst)
    for insts in by_locus.values():
        insts.sort(key=lambda x: (x.start_order, x.end_order, x.instance_id))

    locus_boundaries: dict[tuple[str, str], list[dict]] = {}
    for locus, insts in sorted(by_locus.items()):
        rows = []
        for left, right in zip(insts, insts[1:]):
            end_ev = next((b for b in left.boundary_evidence if b["boundary"] == "end"), None)
            sources = tuple(end_ev["sources"]) if end_ev is not None else ()
            definite = left.orientation in ("+", "-") and right.orientation in ("+", "-")
            rows.append(
                {
                    "left": left, "right": right,
                    "status": end_ev["status"] if end_ev is not None else "unknown",
                    "sources": sources,
                    "refuters": {s.split(":", 1)[1] for s in sources if s.startswith("order_refuted:")},
                    "consensus_refuted": "consensus_refuted" in sources,
                    "conflict_status": end_ev["conflict_status"] if end_ev is not None else "unknown",
                    "definite": definite,
                    "adj": _canonical_adjacency(left.atom_id, left.orientation, right.atom_id, right.orientation) if definite else None,
                    "left_ext": (left.atom_id, "tail" if left.orientation == "+" else "head") if definite else None,
                    "right_ext": (right.atom_id, "head" if right.orientation == "+" else "tail") if definite else None,
                }
            )
        locus_boundaries[locus] = rows

    node_views: list[dict] = []
    for node_id, subtree_leaves, outgroup_leaves, is_root in species_tree.internal_nodes():
        subtree_loci = sorted(loc for loc in by_locus if loc[0] in subtree_leaves)
        ext_partners: dict[Extremity, set[Extremity]] = defaultdict(set)
        adj_refuted: set = set()
        for locus in subtree_loci:
            for b in locus_boundaries[locus]:
                if not b["definite"]:
                    continue
                ext_partners[b["left_ext"]].add(b["right_ext"])
                ext_partners[b["right_ext"]].add(b["left_ext"])
                if (b["refuters"] & subtree_leaves) or b["consensus_refuted"] or b["conflict_status"] == "contested":
                    adj_refuted.add(b["adj"])

        tot_atoms = tot_hier = tot_bnds = closed_bnds = 0
        before_ch, after_ch = [], []
        grouped: dict[str, dict] = {}
        for locus in subtree_loci:
            insts, bnds = by_locus[locus], locus_boundaries[locus]
            tot_atoms += len(insts)
            before_ch.append(len(insts))
            tot_bnds += len(bnds)
            runs: list[tuple[list[AtomInstance], int]] = [([insts[0]], 0)]
            for b in bnds:
                can_close = (
                    not is_root and b["definite"] and b["adj"] not in adj_refuted
                    and ext_partners[b["left_ext"]] == {b["right_ext"]}
                    and ext_partners[b["right_ext"]] == {b["left_ext"]}
                    and (b["status"] == "projected" or (b["status"] == "observed" and bool(b["refuters"]) and b["refuters"] <= outgroup_leaves))
                )
                if can_close:
                    closed_bnds += 1
                    runs[-1][0].append(b["right"])
                    runs[-1] = (runs[-1][0], runs[-1][1] + 1)
                else:
                    runs.append(([b["right"]], 0))
            tot_hier += len(runs)
            after_ch.append(len(runs))
            for run_insts, n_closed in runs:
                chain = [(i.atom_id, i.orientation) for i in run_insts]
                canonical, orient = _canonical_chain(chain) if all(s in ("+", "-") for _, s in chain) else (tuple(chain), "ambiguous")
                bid = _digest("HB", [node_id, [[a, s] for a, s in canonical]])
                entry = grouped.setdefault(
                    bid,
                    {
                        "block_id": bid, "node_id": node_id,
                        "canonical_chain": [{"atom_id": a, "orientation": s} for a, s in canonical],
                        "n_atoms": len(canonical), "instances": [],
                    },
                )
                entry["instances"].append(
                    {
                        "genome": locus[0], "chromosome": locus[1],
                        "start_order": run_insts[0].start_order, "end_order": run_insts[-1].end_order,
                        "coordinate_system": "gene_order", "orientation": orient,
                        "n_atoms": len(run_insts), "closed_boundaries": n_closed,
                        "atom_ids": [i.atom_id for i in run_insts],
                        "instance_ids": [i.instance_id for i in run_insts],
                    }
                )
        blocks_list = []
        for bid in sorted(grouped):
            blk = grouped[bid]
            blk["instances"].sort(key=lambda x: (x["genome"], x["chromosome"], x["start_order"], x["end_order"]))
            blk["support_genomes"] = sorted({x["genome"] for x in blk["instances"]})
            blk["n_instances"] = len(blk["instances"])
            blocks_list.append(blk)
        blocks_list.sort(key=lambda x: (-len(x["support_genomes"]), -x["n_atoms"], x["block_id"]))
        node_views.append(
            {
                "node_id": node_id, "is_root": is_root,
                "leaves": sorted(subtree_leaves), "outgroup": sorted(outgroup_leaves),
                "atom_instances": tot_atoms, "hierarchical_instances": tot_hier,
                "hierarchical_blocks": len(blocks_list), "atom_boundaries": tot_bnds,
                "closed_boundaries": closed_bnds, "open_boundaries": tot_bnds - closed_bnds,
                "boundary_closure_fraction": round(closed_bnds / tot_bnds, 4) if tot_bnds else 0.0,
                "max_blocks_per_chromosome_before": max(before_ch) if before_ch else 0,
                "max_blocks_per_chromosome_after": max(after_ch) if after_ch else 0,
                "median_blocks_per_chromosome_before": float(statistics.median(before_ch)) if before_ch else 0.0,
                "median_blocks_per_chromosome_after": float(statistics.median(after_ch)) if after_ch else 0.0,
                "blocks": blocks_list,
            }
        )
    summary = {
        "policy": "tree_indexed_lazy_closure_v1",
        "tree_sha256": species_tree.sha256,
        "nodes": [{k: v for k, v in view.items() if k != "blocks"} for view in node_views],
    }
    return {
        "policy": "tree_indexed_lazy_closure_v1",
        "tree_newick": species_tree.newick,
        "tree_sha256": species_tree.sha256,
        "nodes": node_views,
        "summary": summary,
    }


__all__ = ["build_hierarchical_blocks"]
