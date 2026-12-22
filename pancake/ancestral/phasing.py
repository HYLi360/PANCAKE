#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Reference-guided polyploid copy-slot to subgenome copy_id phasing (ARCHITECTURE §2.4, §2.6).

Maps chromosome-local ``copy_slots`` and macro-block runs on polyploid leaves
to auditable ``copy_id`` trajectories under two explicit reference-guided
regimes while strictly preserving Hard Rules #3, #4, #7 and H2 / H5:

1. **``parental_reference``** (allopolyploid with ``>= 2`` diploid or
   lower-ploidy parental references in the panel, e.g. *B. napus* with
   *B. rapa*/*B. oleracea* or *N. tabacum* with *N. sylvestris*/*N. tomentosiformis*):
   combines upstream ``copy_slots.tsv`` parental affinity (Ks / anchor density)
   and diagnostic structural synteny (directed extremity joins + co-chromosomal
   block pairs), gated by a homeolog duplicate-parent collision check so a
   single closer diploid outgroup cannot hijack both subgenomes.
2. **``reference_fractionation``** (polyploid with close diploid reference(s)
   such as *Z. mays* with diploid *Sorghum*/*Oryza*): assigns dominant vs.
   fractionated subgenome trajectories (``SG1_dominant`` / ``SG2_fractionated``
   [/ ``SG3_fractionated``]) strictly when homeologous chromosomes sharing
   reference-anchored macro-blocks exhibit consistent, asymmetric column
   retention (``>= 1.25x`` and ``>= 15`` columns).

When no diploid/lower-ploidy reference exists, or when parental affinity /
retention support is tied, balanced, or chimeric, ``copy_id`` strictly remains
``"unknown"`` (never fabricated).  All confidence scores are explicitly tagged
``"uncalibrated_relative"`` (H5).
"""

from __future__ import annotations

import json
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
from itertools import combinations
from pathlib import Path
from typing import TYPE_CHECKING

from pancake.ancestral.nodes import (
    DirectedAdjacency,
    NodesResult,
    canonical_directed_adjacency,
)
from pancake.ancestral.skeleton import _read_tsv
from pancake.multigenome._io import resolve_output_path

if TYPE_CHECKING:
    from pancake.family.epoch import PloidyModel
    from pancake.sim.tree import TreeNode

CONFIDENCE_SCALE = "uncalibrated_relative"


@dataclass
class BlockSubgenomeCall:
    """Auditable subgenome call for one macro-block run on a polyploid chromosome."""

    genome: str
    chromosome: str
    run_index: int
    block_id: str
    start_order: int
    end_order: int
    n_columns: int
    copy_slot_id: str = "unknown"
    copy_id: str = "unknown"
    parent_genome: str = "unknown"
    phasing_mode: str = "unknown"
    status: str = "unknown"
    unknown_reason: str = "not_evaluated"
    confidence: float | None = None
    confidence_scale: str = CONFIDENCE_SCALE
    evidence: list[str] = field(default_factory=list)


@dataclass
class ChromosomeSubgenomeCall:
    """Auditable subgenome trajectory call for one polyploid chromosome."""

    genome: str
    chromosome: str
    copy_slot_id: str = "unknown"
    copy_slot_ids: list[str] = field(default_factory=list)
    copy_id: str = "unknown"
    parent_genome: str = "unknown"
    phasing_mode: str = "unknown"
    status: str = "unknown"
    unknown_reason: str = "not_evaluated"
    confidence: float | None = None
    confidence_scale: str = CONFIDENCE_SCALE
    reference_genomes: list[str] = field(default_factory=list)
    evidence: list[str] = field(default_factory=list)
    support_metrics: dict = field(default_factory=dict)
    block_calls: list[BlockSubgenomeCall] = field(default_factory=list)


@dataclass
class GenomeSubgenomePhasing:
    """Per-polyploid genome subgenome phasing summary and audit trail."""

    genome: str
    ploidy_source: str
    cumulative_copies: int
    reference_candidates: list[str]
    phasing_mode: str
    n_chromosomes: int
    n_phased_chromosomes: int
    n_ambiguous_chromosomes: int
    n_unknown_chromosomes: int
    copy_ids: list[str] = field(default_factory=list)
    chromosomes: dict[str, ChromosomeSubgenomeCall] = field(default_factory=dict)
    conflicts: list[dict] = field(default_factory=list)


@dataclass
class SubgenomePhasingResult:
    """Panel-level polyploid subgenome phasing bundle."""

    policy: str
    confidence_scale: str
    copy_slots_loaded: bool
    polyploid_genomes: list[str]
    diploid_reference_genomes: list[str]
    genomes: dict[str, GenomeSubgenomePhasing] = field(default_factory=dict)
    chrom_calls: dict[tuple[str, str], ChromosomeSubgenomeCall] = field(default_factory=dict)
    block_calls: dict[tuple[str, str, int], BlockSubgenomeCall] = field(default_factory=dict)

    def flat_records(self) -> list[dict]:
        rows: list[dict] = []
        for genome in sorted(self.genomes):
            gp = self.genomes[genome]
            for chrom in sorted(gp.chromosomes):
                cc = gp.chromosomes[chrom]
                rows.append({
                    "genome": cc.genome,
                    "chromosome": cc.chromosome,
                    "copy_id": cc.copy_id,
                    "parent_genome": cc.parent_genome,
                    "phasing_mode": cc.phasing_mode,
                    "status": cc.status,
                    "unknown_reason": cc.unknown_reason,
                    "confidence": cc.confidence,
                    "confidence_scale": cc.confidence_scale,
                    "copy_slot_id": cc.copy_slot_id,
                    "copy_slot_ids": list(cc.copy_slot_ids),
                    "reference_genomes": list(cc.reference_genomes),
                    "evidence": list(cc.evidence),
                    "support_metrics": dict(cc.support_metrics),
                })
        return rows

    def to_dict(self) -> dict:
        return {
            "policy": self.policy,
            "confidence_scale": self.confidence_scale,
            "copy_slots_loaded": self.copy_slots_loaded,
            "polyploid_genomes": list(self.polyploid_genomes),
            "diploid_reference_genomes": list(self.diploid_reference_genomes),
            "genomes": {
                g: {
                    "genome": gp.genome,
                    "ploidy_source": gp.ploidy_source,
                    "cumulative_copies": gp.cumulative_copies,
                    "reference_candidates": list(gp.reference_candidates),
                    "phasing_mode": gp.phasing_mode,
                    "n_chromosomes": gp.n_chromosomes,
                    "n_phased_chromosomes": gp.n_phased_chromosomes,
                    "n_ambiguous_chromosomes": gp.n_ambiguous_chromosomes,
                    "n_unknown_chromosomes": gp.n_unknown_chromosomes,
                    "copy_ids": list(gp.copy_ids),
                    "conflicts": list(gp.conflicts),
                    "chromosomes": {
                        c: asdict(cc) for c, cc in sorted(gp.chromosomes.items())
                    },
                }
                for g, gp in sorted(self.genomes.items())
            },
            "records": self.flat_records(),
        }


def _parse_json_list(raw: str | None) -> list[str]:
    if not raw:
        return []
    try:
        parsed = json.loads(raw)
    except (TypeError, ValueError):
        return []
    if isinstance(parsed, list):
        return [str(x) for x in parsed]
    return []


def load_copy_slots(root_dir: Path) -> tuple[dict[str, dict], bool]:
    """Load optional ``copy_slots.tsv`` from a multigenome run directory."""
    path = resolve_output_path(root_dir / "copy_slots.tsv")
    if path is None:
        return {}, False
    rows = _read_tsv(path)
    slots: dict[str, dict] = {}
    for row in rows:
        sid = row.get("copy_slot_id") or ""
        if not sid or sid == "unknown":
            continue
        slots[sid] = {
            "copy_slot_id": sid,
            "genome": row.get("genome") or "unknown",
            "parent_genome": row.get("parent_genome") or "unknown",
            "n_instances": int(row.get("n_instances") or 0),
            "n_families": int(row.get("n_families") or 0),
            "chromosomes": _parse_json_list(row.get("chromosomes")),
            "evidence": _parse_json_list(row.get("evidence")),
            "atom_ids": _parse_json_list(row.get("atom_ids")),
            "instance_ids": _parse_json_list(row.get("instance_ids")),
        }
    return slots, True


def _dominant_key(
    votes: Counter[str],
    *,
    min_fraction: float = 0.75,
    min_ratio: float = 1.5,
) -> tuple[str | None, float, str | None, int, int]:
    """Return ``(winner, top_frac, runner_up, top_val, second_val)`` or ``None`` on tie."""
    total = sum(votes.values())
    if total <= 0:
        return None, 0.0, None, 0, 0
    ranked = sorted(votes.items(), key=lambda kv: (-kv[1], kv[0]))
    top_k, top_v = ranked[0]
    sec_k, sec_v = ranked[1] if len(ranked) >= 2 else (None, 0)
    top_frac = top_v / total
    if sec_v > 0 and (top_v == sec_v or top_v < min_ratio * sec_v):
        return None, top_frac, sec_k, top_v, sec_v
    if top_frac < min_fraction:
        return None, top_frac, sec_k, top_v, sec_v
    return top_k, top_frac, sec_k, top_v, sec_v


def _tree_leaf_distances(tree_root: TreeNode) -> tuple[dict[tuple[str, str], int], dict[tuple[str, str], str], dict[str, str | None]]:
    """Compute pairwise undirected edge distances, MRCA names, and parent map for leaves."""
    parent_of: dict[str, str | None] = {tree_root.name: None}
    depth_of: dict[str, int] = {tree_root.name: 0}
    node_by_name: dict[str, TreeNode] = {}
    for node in tree_root.traverse("preorder"):
        node_by_name[node.name] = node
        for ch in node.children:
            parent_of[ch.name] = node.name
            depth_of[ch.name] = depth_of[node.name] + 1

    def _anc_chain(name: str) -> list[str]:
        chain: list[str] = []
        cur: str | None = name
        while cur is not None:
            chain.append(cur)
            cur = parent_of.get(cur)
        return chain

    leaves = sorted(n.name for n in tree_root.traverse("preorder") if n.is_leaf())
    chains = {lf: _anc_chain(lf) for lf in leaves}
    chain_sets = {lf: set(ch) for lf, ch in chains.items()}
    dist_map: dict[tuple[str, str], int] = {}
    mrca_map: dict[tuple[str, str], str] = {}
    for a, b in combinations(leaves, 2):
        mrca = tree_root.name
        for anc in chains[a]:
            if anc in chain_sets[b]:
                mrca = anc
                break
        d = (depth_of[a] - depth_of[mrca]) + (depth_of[b] - depth_of[mrca])
        dist_map[(a, b)] = d
        dist_map[(b, a)] = d
        mrca_map[(a, b)] = mrca
        mrca_map[(b, a)] = mrca
    return dist_map, mrca_map, parent_of


def phase_polyploid_subgenomes(
    root_dir: Path,
    atoms: list[dict[str, str]],
    cond: dict,
    tree_root: TreeNode,
    ploidy_model: PloidyModel | None,
    nodes_result: NodesResult,
    *,
    min_retention_ratio: float = 1.25,
    min_retention_block_delta: int = 10,
    min_retention_chrom_delta: int = 15,
) -> SubgenomePhasingResult:
    """Map polyploid copy_slots and macro-block runs to auditable copy_id calls.

    Never mutates tree topology, ancestral CARs, or branch events.
    """
    del ploidy_model

    slots_by_id, copy_slots_loaded = load_copy_slots(root_dir)
    tree_dists, tree_mrcas, tree_parent_of = _tree_leaf_distances(tree_root)
    panel_leaves = {n.name for n in tree_root.traverse("preorder") if n.is_leaf()}
    declared_poly = set(cond.get("declared_polyploid_genomes", ())) & panel_leaves
    empirical_poly = set(cond.get("empirical_polyploid_genomes", ())) & panel_leaves
    poly_leaves = sorted(declared_poly | empirical_poly)
    cum_copies: dict[str, int] = {
        str(k): int(v) for k, v in cond.get("declared_cumulative_copies", {}).items()
    }
    extreme_scaffolds = set(cond.get("extreme_scaffold_genomes", ()))
    basal_outgroups = set(cond.get("basal_outgroups", ()))
    ref_genomes_all = [
        g for g in cond.get("ref_genomes", ())
        if g in panel_leaves and g not in poly_leaves and g not in extreme_scaffolds
    ]

    fam_to_blk: dict[str, str] = cond.get("fam_to_blk", {})
    leaf_runs_by_loc: dict[tuple[str, str], list[dict]] = cond.get("leaf_runs_by_loc", {})
    leaf_order_by_loc: dict[tuple[str, str], list[tuple[str, str]]] = cond.get("leaf_order_by_loc", {})
    leaf_dir_adjs: dict[str, set[DirectedAdjacency]] = cond.get("leaf_dir_adjs", {})
    leaf_fams: dict[str, set[str]] = cond.get("leaf_fams", {})

    # Precompute co-chromosomal block pairs per genome for structural parental affinity.
    genome_cochr_pairs: dict[str, set[frozenset[str]]] = defaultdict(set)
    for (g, _c), ordered in leaf_order_by_loc.items():
        blks = sorted({b for b, _ in ordered})
        for a, b in combinations(blks, 2):
            genome_cochr_pairs[g].add(frozenset((a, b)))

    # Index atom-level copy_slot_id per (genome, chromosome) for polyploid leaves.
    poly_set = set(poly_leaves)
    atoms_by_poly_loc: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in atoms:
        g = row.get("genome") or ""
        if g not in poly_set:
            continue
        c = row.get("chromosome") or ""
        sid = row.get("copy_slot_id") or "unknown"
        if sid == "single":
            sid = "unknown"
        slot_info = slots_by_id.get(sid) if sid != "unknown" else None
        atoms_by_poly_loc[(g, c)].append({
            "atom_id": row.get("atom_id") or "",
            "block_id": fam_to_blk.get(row.get("atom_id") or "", "unknown"),
            "start": int(row.get("start_order") or 0),
            "end": int(row.get("end_order") or 0),
            "n_columns": int(row.get("n_columns") or 0),
            "copy_slot_id": sid,
            "slot_parent": (
                slot_info["parent_genome"]
                if slot_info is not None
                else "unknown"
            ),
            "slot_evidence": (
                list(slot_info["evidence"])
                if slot_info is not None
                else []
            ),
        })

    result = SubgenomePhasingResult(
        policy="reference_guided_subgenome_phasing_v1",
        confidence_scale=CONFIDENCE_SCALE,
        copy_slots_loaded=copy_slots_loaded,
        polyploid_genomes=poly_leaves,
        diploid_reference_genomes=sorted(ref_genomes_all),
    )

    for poly_g in poly_leaves:
        ploidy_source = (
            "declared_and_empirical"
            if (poly_g in declared_poly and poly_g in empirical_poly)
            else ("declared" if poly_g in declared_poly else "empirical")
        )
        def _eff_copies(g_name: str) -> int:
            return max(cum_copies.get(g_name, 1), 2 if g_name in poly_set else 1)

        poly_mult = _eff_copies(poly_g)
        # Valid reference candidates for poly_g: diploid panel leaves plus any
        # strictly lower-ploidy progenitor lineage (e.g. 3x B. rapa / B. oleracea
        # for 6x B. napus).  Exclude basal outgroups when ingroup diploid/lower-
        # ploidy candidates exist so an ancestral basal outgroup does not tie
        # with an unmodified ingroup parent (just like ref_genomes selection).
        all_ref_cands = sorted(
            g for g in panel_leaves
            if g != poly_g
            and g not in extreme_scaffolds
            and (g not in poly_set or _eff_copies(g) < poly_mult)
        )
        ingroup_ref_cands = [g for g in all_ref_cands if g not in basal_outgroups]
        ref_candidates = (
            ingroup_ref_cands
            if (poly_g not in basal_outgroups and ingroup_ref_cands)
            else all_ref_cands
        )
        ref_cand_set = set(ref_candidates)
        diploid_refs_for_g = [g for g in ref_genomes_all if g != poly_g]

        poly_chroms = sorted(c for g, c in leaf_runs_by_loc if g == poly_g)
        conflicts: list[dict] = []

        # Collect per-chromosome and per-run copy_slot summaries first.
        chr_slot_votes: dict[str, Counter[str]] = {}
        chr_parent_votes_1a: dict[str, Counter[str]] = {}
        chr_parent_ev_1a: dict[str, dict[str, set[str]]] = {}
        run_slot_info: dict[tuple[str, int], dict] = {}

        for chrom in poly_chroms:
            loc_atoms = atoms_by_poly_loc.get((poly_g, chrom), [])
            runs = leaf_runs_by_loc.get((poly_g, chrom), [])
            c_slots: Counter[str] = Counter()
            c_parents: Counter[str] = Counter()
            c_ev: dict[str, set[str]] = defaultdict(set)
            for arow in loc_atoms:
                nc = max(1, arow["n_columns"])
                sid = arow["copy_slot_id"]
                if sid != "unknown":
                    c_slots[sid] += nc
                sp = arow["slot_parent"]
                if sp != "unknown" and sp in ref_cand_set:
                    has_ks = "parental_ks_affinity" in arow["slot_evidence"]
                    if (
                        len(ref_candidates) > 4
                        and not has_ks
                        and tree_dists.get((poly_g, sp), 0) > 6
                    ):
                        continue
                    c_parents[sp] += nc
                    for ev in arow["slot_evidence"]:
                        c_ev[sp].add(f"copy_slot_{ev}")
            chr_slot_votes[chrom] = c_slots
            chr_parent_votes_1a[chrom] = c_parents
            chr_parent_ev_1a[chrom] = c_ev

            for r_idx, run in enumerate(runs):
                bid = run["block_id"]
                rs, re_ = run["start"], run["end"]
                r_slots: Counter[str] = Counter()
                r_parents: Counter[str] = Counter()
                r_ev: dict[str, set[str]] = defaultdict(set)
                for arow in loc_atoms:
                    if arow["block_id"] != bid:
                        continue
                    if arow["end"] < rs or arow["start"] > re_:
                        continue
                    nc = max(1, arow["n_columns"])
                    sid = arow["copy_slot_id"]
                    if sid != "unknown":
                        r_slots[sid] += nc
                    sp = arow["slot_parent"]
                    if sp != "unknown" and sp in ref_cand_set:
                        r_parents[sp] += nc
                        for ev in arow["slot_evidence"]:
                            r_ev[sp].add(f"copy_slot_{ev}")
                dom_sid, _, _, _, _ = _dominant_key(r_slots, min_fraction=0.75, min_ratio=1.5)
                dom_p, p_frac, _, p_top, p_sec = _dominant_key(r_parents, min_fraction=0.75, min_ratio=1.5)
                run_slot_info[(chrom, r_idx)] = {
                    "copy_slot_id": dom_sid or "unknown",
                    "parent_1a": dom_p,
                    "parent_1a_frac": p_frac,
                    "parent_1a_top": p_top,
                    "parent_1a_sec": p_sec,
                    "parent_1a_ev": sorted(r_ev.get(dom_p, set())) if dom_p else [],
                }

        # H2 strict guardrail: without any diploid / lower-ploidy reference in
        # the panel, every polyploid chromosome and block stays "unknown".
        if not ref_candidates:
            chrom_map: dict[str, ChromosomeSubgenomeCall] = {}
            for chrom in poly_chroms:
                dom_sid, _, _, _, _ = _dominant_key(chr_slot_votes[chrom], min_fraction=0.75, min_ratio=1.5)
                runs = leaf_runs_by_loc.get((poly_g, chrom), [])
                bcalls: list[BlockSubgenomeCall] = []
                for r_idx, run in enumerate(runs):
                    bc = BlockSubgenomeCall(
                        genome=poly_g,
                        chromosome=chrom,
                        run_index=r_idx,
                        block_id=run["block_id"],
                        start_order=run["start"],
                        end_order=run["end"],
                        n_columns=run["n_columns"],
                        copy_slot_id=run_slot_info[(chrom, r_idx)]["copy_slot_id"],
                        copy_id="unknown",
                        parent_genome="unknown",
                        phasing_mode="unknown",
                        status="unknown",
                        unknown_reason="no_diploid_reference",
                        confidence=None,
                    )
                    bcalls.append(bc)
                    result.block_calls[(poly_g, chrom, r_idx)] = bc
                cc = ChromosomeSubgenomeCall(
                    genome=poly_g,
                    chromosome=chrom,
                    copy_slot_id=dom_sid or "unknown",
                    copy_slot_ids=sorted(chr_slot_votes[chrom]),
                    copy_id="unknown",
                    parent_genome="unknown",
                    phasing_mode="unknown",
                    status="unknown",
                    unknown_reason="no_diploid_reference",
                    confidence=None,
                    reference_genomes=[],
                    evidence=[],
                    support_metrics={"n_reference_candidates": 0},
                    block_calls=bcalls,
                )
                chrom_map[chrom] = cc
                result.chrom_calls[(poly_g, chrom)] = cc
            result.genomes[poly_g] = GenomeSubgenomePhasing(
                genome=poly_g,
                ploidy_source=ploidy_source,
                cumulative_copies=poly_mult,
                reference_candidates=[],
                phasing_mode="unknown",
                n_chromosomes=len(chrom_map),
                n_phased_chromosomes=0,
                n_ambiguous_chromosomes=0,
                n_unknown_chromosomes=len(chrom_map),
                copy_ids=[],
                chromosomes=chrom_map,
                conflicts=[],
            )
            continue

        # ------------------------------------------------------------------
        # Regime 1: Multi-parent allopolyploid parental_reference phasing
        # ------------------------------------------------------------------
        cand_parent_1a: dict[str, tuple[str, float, dict, list[str]]] = {}
        chimeric_1a_chroms: set[str] = set()
        tied_1a_chroms: set[str] = set()

        for chrom in poly_chroms:
            pv = chr_parent_votes_1a[chrom]
            if not pv:
                continue
            winner, top_frac, runner_up, top_v, sec_v = _dominant_key(
                pv, min_fraction=0.75, min_ratio=1.5
            )
            if winner is not None:
                conf = min(
                    1.0,
                    round(
                        0.50
                        + 0.50
                        * min(1.0, max(0.0, (top_frac - 0.5) * 2.0))
                        * (1.0 - sec_v / max(1, top_v)),
                        4,
                    ),
                )
                evs = sorted(chr_parent_ev_1a[chrom].get(winner, set())) or [
                    "copy_slot_parental_affinity"
                ]
                cand_parent_1a[chrom] = (
                    winner,
                    conf,
                    {
                        "channel": "copy_slot_parent_affinity",
                        "parent_columns": top_v,
                        "runner_up_genome": runner_up or "none",
                        "runner_up_columns": sec_v,
                        "dominant_fraction": round(top_frac, 4),
                    },
                    evs,
                )
            elif len(pv) >= 2:
                # Check if distinct runs cleanly carry conflicting parents (chimera)
                # vs a balanced tie on the same block(s).
                run_parents = {
                    run_slot_info[(chrom, r_idx)]["parent_1a"]
                    for r_idx in range(len(leaf_runs_by_loc.get((poly_g, chrom), [])))
                    if run_slot_info[(chrom, r_idx)]["parent_1a"] is not None
                }
                if len(run_parents) >= 2:
                    chimeric_1a_chroms.add(chrom)
                    conflicts.append({
                        "type": "chimeric_parental_chromosome",
                        "genome": poly_g,
                        "chromosome": chrom,
                        "parents": sorted(run_parents),
                        "votes": dict(sorted(pv.items())),
                    })
                else:
                    tied_1a_chroms.add(chrom)

        cand_parent_1b: dict[str, tuple[str, float, dict, list[str]]] = {}
        tied_1b_chroms: set[str] = set()
        # In large multi-clade panels (>4 diploid references), restrict structural-only
        # Channel 1B candidates to phylogenetically proximate relatives (edge distance <= 4)
        # so distant tribes cannot randomly win on convergent rearrangements.  Candidates
        # strictly outside the closest clade (dist > d_min + 1) must additionally carry
        # >=1 derived (non-plesiomorphic) directed adjacency absent from the ancestor
        # above MRCA(poly_g, r), preventing ancestral outgroups (e.g. Capsella for
        # Camelina) from hijacking an unsampled subgenome via plesiomorphic edges.
        if len(ref_candidates) >= 2:
            dists_to_poly = {
                r: tree_dists.get((poly_g, r), 999) for r in ref_candidates
            }
            d_min = min(dists_to_poly.values())
            if len(ref_candidates) > 4:
                cands_1b = (
                    [r for r in ref_candidates if dists_to_poly[r] <= 4]
                    if d_min <= 3
                    else []
                )
            else:
                cands_1b = list(ref_candidates)
        else:
            dists_to_poly = {}
            d_min = 999
            cands_1b = []

        if len(cands_1b) >= 2:
            for chrom in poly_chroms:
                if chrom in cand_parent_1a or chrom in chimeric_1a_chroms or chrom in tied_1a_chroms:
                    continue
                ordered = leaf_order_by_loc.get((poly_g, chrom), [])
                if not ordered:
                    continue
                chr_dir: set[DirectedAdjacency] = set()
                for (a, oa), (b, ob) in zip(ordered, ordered[1:]):
                    if a == b or oa not in ("+", "-") or ob not in ("+", "-"):
                        continue
                    ea = (a, "t" if oa == "+" else "h")
                    eb = (b, "h" if ob == "+" else "t")
                    chr_dir.add(canonical_directed_adjacency(ea, eb))
                chr_blks = sorted({b for b, _ in ordered})
                chr_pairs = {frozenset((a, b)) for a, b in combinations(chr_blks, 2)}

                diag_adjs = {
                    da
                    for da in chr_dir
                    if any(da in leaf_dir_adjs.get(r, set()) for r in cands_1b)
                    and any(
                        da not in leaf_dir_adjs.get(r, set())
                        and da[0][0] in leaf_fams.get(r, set())
                        and da[1][0] in leaf_fams.get(r, set())
                        for r in cands_1b
                    )
                }
                diag_pairs = {
                    pr
                    for pr in chr_pairs
                    if any(pr in genome_cochr_pairs.get(r, set()) for r in cands_1b)
                    and any(
                        pr not in genome_cochr_pairs.get(r, set())
                        and all(b in leaf_fams.get(r, set()) for b in pr)
                        for r in cands_1b
                    )
                }
                if not diag_adjs and not diag_pairs:
                    continue
                scored: list[tuple[int, int, int, str]] = []
                for r in cands_1b:
                    n_adj = sum(1 for da in diag_adjs if da in leaf_dir_adjs.get(r, set()))
                    n_co = sum(1 for pr in diag_pairs if pr in genome_cochr_pairs.get(r, set()))
                    scored.append((2 * n_adj + n_co, n_adj, n_co, r))
                scored.sort(key=lambda x: (-x[0], -x[1], -x[2], x[3]))
                s1, adj1, co1, r1 = scored[0]
                s2, adj2, co2, r2 = scored[1]
                if s1 <= 0:
                    continue
                strict_margin = (s1 >= 2 and s1 > s2 and (s2 == 0 or s1 >= 2 * s2))
                if strict_margin:
                    # Plesiomorphy guard for strictly more distant candidates (e.g. sister genus)
                    if dists_to_poly.get(r1, 0) > d_min + 1:
                        mrca_pr = tree_mrcas.get((poly_g, r1), tree_root.name)
                        anc_ref = tree_parent_of.get(mrca_pr) or mrca_pr
                        anc_st = nodes_result.nodes.get(anc_ref)
                        anc_adjs = anc_st.directed_adjacencies if anc_st is not None else set()
                        derived_hits = [
                            da for da in diag_adjs
                            if da in leaf_dir_adjs.get(r1, set()) and da not in anc_adjs
                        ]
                        if not derived_hits:
                            continue
                    conf = min(
                        0.95,
                        round(0.45 + 0.50 * (s1 - s2) / max(1, s1 + s2), 4),
                    )
                    evs: list[str] = []
                    if adj1 > 0:
                        evs.append("diagnostic_directed_adjacencies")
                    if co1 > 0:
                        evs.append("diagnostic_cochromosomal_synteny")
                    cand_parent_1b[chrom] = (
                        r1,
                        conf,
                        {
                            "channel": "synteny_structural_affinity",
                            "diagnostic_score": s1,
                            "diagnostic_adjacencies": adj1,
                            "diagnostic_cochromosomal_pairs": co1,
                            "runner_up_genome": r2,
                            "runner_up_score": s2,
                            "tree_edge_distance": dists_to_poly.get(r1, -1),
                        },
                        evs,
                    )
                elif s1 == s2 and s1 >= 2:
                    tied_1b_chroms.add(chrom)

        # Combine Regime 1 candidates and enforce Homeolog Duplicate-Parent Collision Gate.
        cand_r1: dict[str, tuple[str, float, dict, list[str], str]] = {}
        for chrom, (p, c, m, e) in cand_parent_1a.items():
            cand_r1[chrom] = (p, c, m, e, "1a")
        for chrom, (p, c, m, e) in cand_parent_1b.items():
            cand_r1[chrom] = (p, c, m, e, "1b")

        block_to_chroms: dict[str, set[str]] = defaultdict(set)
        for chrom in poly_chroms:
            for r in leaf_runs_by_loc.get((poly_g, chrom), []):
                block_to_chroms[r["block_id"]].add(chrom)

        collided_chroms: set[str] = set()
        for bid, chrs in sorted(block_to_chroms.items()):
            if len(chrs) < 2:
                continue
            by_p: dict[str, list[str]] = defaultdict(list)
            for c in sorted(chrs):
                if c in cand_r1:
                    by_p[cand_r1[c][0]].append(c)
            for p_name, p_chrs in sorted(by_p.items()):
                if len(p_chrs) >= 2:
                    collided_chroms.update(p_chrs)
                    conflicts.append({
                        "type": "duplicate_parental_collision",
                        "genome": poly_g,
                        "block_id": bid,
                        "parent_genome": p_name,
                        "chromosomes": sorted(p_chrs),
                    })

        accepted_r1: dict[str, tuple[str, float, dict, list[str]]] = {}
        for chrom, (p, c, m, e, src) in cand_r1.items():
            if chrom in collided_chroms:
                continue
            accepted_r1[chrom] = (p, c, m, e)

        # Genome-level H2 parental-donor coherence gates (across BOTH 1a and 1b):
        # 1. Prune stray single-chromosome parental hits on multi-chromosome genomes
        #    (min_chrs_per_parent = 2 when len(poly_chroms) >= 6; also >=2 for 1b when >=4).
        # 2. Require >= 2 distinct surviving parental donors across the genome
        #    (a single diploid sister outgroup like Sorghum for Z. mays cannot phase
        #    an allopolyploid alone and must fall back cleanly to Regime 2 / unknown).
        # 3. Reject incoherent wide scatter across distant diploids: surviving donors
        #    must not exceed expected_subgenomes (poly_mult), and when raw votes scatter
        #    across > expected_subgenomes diploids, surviving donors must capture >= 70%
        #    of all Regime-1-voted chromosomes.
        scatter_rejected_chroms: set[str] = set()
        single_parent_rejected_chroms: set[str] = set()
        valid_r1_donors: set[str] = set()
        if accepted_r1:
            expected_subgenomes = max(2, poly_mult)
            raw_donor_counts = Counter(v[0] for v in accepted_r1.values())
            n_raw_r1 = sum(raw_donor_counts.values())
            min_chrs_1a = 2 if len(poly_chroms) >= 6 else 1
            min_chrs_1b = 2 if len(poly_chroms) >= 4 else 1

            donor_has_1a = {
                p for c, (p, _cf, _m, _e) in accepted_r1.items() if cand_r1[c][4] == "1a"
            }
            pruned_r1: dict[str, tuple[str, float, dict, list[str]]] = {}
            pruned_stray: list[str] = []
            for chrom, val in accepted_r1.items():
                p_name = val[0]
                req_min = min_chrs_1a if p_name in donor_has_1a else min_chrs_1b
                if raw_donor_counts[p_name] >= req_min:
                    pruned_r1[chrom] = val
                else:
                    pruned_stray.append(chrom)

            surviving_counts = Counter(v[0] for v in pruned_r1.values())
            n_surviving_donors = len(surviving_counts)
            concentration = sum(surviving_counts.values()) / max(1, n_raw_r1)

            if n_surviving_donors < 2:
                if len(raw_donor_counts) > expected_subgenomes:
                    scatter_rejected_chroms.update(accepted_r1.keys())
                    conflicts.append({
                        "type": "incoherent_parental_scatter",
                        "genome": poly_g,
                        "expected_subgenomes": expected_subgenomes,
                        "raw_donor_counts": dict(sorted(raw_donor_counts.items())),
                        "concentration": round(concentration, 4),
                    })
                else:
                    single_parent_rejected_chroms.update(accepted_r1.keys())
                    conflicts.append({
                        "type": "single_parent_insufficient",
                        "genome": poly_g,
                        "raw_donor_counts": dict(sorted(raw_donor_counts.items())),
                    })
                accepted_r1.clear()
            elif n_surviving_donors > expected_subgenomes or (
                len(raw_donor_counts) > expected_subgenomes and concentration < 0.70
            ):
                scatter_rejected_chroms.update(accepted_r1.keys())
                conflicts.append({
                    "type": "incoherent_parental_scatter",
                    "genome": poly_g,
                    "expected_subgenomes": expected_subgenomes,
                    "raw_donor_counts": dict(sorted(raw_donor_counts.items())),
                    "surviving_donor_counts": dict(sorted(surviving_counts.items())),
                    "concentration": round(concentration, 4),
                })
                accepted_r1.clear()
            else:
                if pruned_stray:
                    conflicts.append({
                        "type": "pruned_stray_parental_donors",
                        "genome": poly_g,
                        "chromosomes": sorted(pruned_stray),
                        "raw_donor_counts": dict(sorted(raw_donor_counts.items())),
                    })
                accepted_r1 = pruned_r1
                valid_r1_donors = set(surviving_counts)

        # ------------------------------------------------------------------
        # Regime 2: Close diploid-reference biased-fractionation phasing
        # ------------------------------------------------------------------
        accepted_r2: dict[str, tuple[str, float, dict, list[str]]] = {}
        r2_reason: dict[str, tuple[str, str]] = {}

        if diploid_refs_for_g:
            chr_blk_cols: dict[str, Counter[str]] = {}
            for chrom in poly_chroms:
                ccols: Counter[str] = Counter()
                for r in leaf_runs_by_loc.get((poly_g, chrom), []):
                    ccols[r["block_id"]] += int(r["n_columns"])
                chr_blk_cols[chrom] = ccols

            wins: dict[str, list[tuple[str, str, int, int]]] = defaultdict(list)
            losses: dict[str, list[tuple[str, str, int, int]]] = defaultdict(list)
            ties_cnt: Counter[str] = Counter()
            shared_participation: set[str] = set()
            pair_beats: set[tuple[str, str]] = set()

            for bid, chrs in sorted(block_to_chroms.items()):
                eligible_chrs = sorted(c for c in chrs if c not in accepted_r1 and c not in chimeric_1a_chroms)
                if len(eligible_chrs) < 2:
                    continue
                shared_participation.update(eligible_chrs)
                for c1, c2 in combinations(eligible_chrs, 2):
                    col1 = chr_blk_cols[c1][bid]
                    col2 = chr_blk_cols[c2][bid]
                    hi_c, lo_c, hi_v, lo_v = (
                        (c1, c2, col1, col2) if col1 >= col2 else (c2, c1, col2, col1)
                    )
                    if (
                        lo_v > 0
                        and hi_v >= min_retention_ratio * lo_v
                        and (hi_v - lo_v) >= min_retention_block_delta
                    ):
                        wins[hi_c].append((bid, lo_c, hi_v, lo_v))
                        losses[lo_c].append((bid, hi_c, lo_v, hi_v))
                        pair_beats.add((hi_c, lo_c))
                    else:
                        ties_cnt[c1] += 1
                        ties_cnt[c2] += 1

            # Classify clean 2-tier (SG1_dominant vs SG2_fractionated) or strict
            # 3-tier WGT (SG1_dominant > SG2_intermediate > SG3_fractionated).
            provisional_tier: dict[str, str] = {}
            for chrom in sorted(shared_participation):
                w_list = wins.get(chrom, [])
                l_list = losses.get(chrom, [])
                n_w, n_l = len(w_list), len(l_list)
                if n_w >= 1 and (n_l == 0 or (n_w >= 4 * n_l)):
                    sum_self = sum(x[2] for x in w_list)
                    sum_part = sum(x[3] for x in w_list)
                    ratio = sum_self / max(1, sum_part)
                    if ratio >= min_retention_ratio and (sum_self - sum_part) >= min_retention_chrom_delta:
                        provisional_tier[chrom] = "top"
                elif n_l >= 1 and (n_w == 0 or (n_l >= 4 * n_w)):
                    sum_self = sum(x[2] for x in l_list)
                    sum_part = sum(x[3] for x in l_list)
                    ratio = sum_part / max(1, sum_self)
                    if ratio >= min_retention_ratio and (sum_part - sum_self) >= min_retention_chrom_delta:
                        provisional_tier[chrom] = "bottom"

            # Detect clean strict 3-tier intermediate chromosomes: beaten ONLY by
            # "top" chromosomes and beating ONLY "bottom" chromosomes.
            mid_chroms: set[str] = set()
            has_three_tier = False
            for chrom in sorted(shared_participation):
                if chrom in provisional_tier:
                    continue
                w_list = wins.get(chrom, [])
                l_list = losses.get(chrom, [])
                if not w_list or not l_list:
                    continue
                w_partners = {x[1] for x in w_list}
                l_partners = {x[1] for x in l_list}
                if (
                    w_partners.isdisjoint(l_partners)
                    and all(provisional_tier.get(p) == "bottom" for p in w_partners)
                    and all(provisional_tier.get(p) == "top" for p in l_partners)
                ):
                    w_ratio = sum(x[2] for x in w_list) / max(1, sum(x[3] for x in w_list))
                    l_ratio = sum(x[3] for x in l_list) / max(1, sum(x[2] for x in l_list))
                    if w_ratio >= min_retention_ratio and l_ratio >= min_retention_ratio:
                        mid_chroms.add(chrom)
                        has_three_tier = True

            for chrom in sorted(shared_participation):
                w_list = wins.get(chrom, [])
                l_list = losses.get(chrom, [])
                n_w, n_l, n_t = len(w_list), len(l_list), ties_cnt[chrom]
                if provisional_tier.get(chrom) == "top":
                    sum_self = sum(x[2] for x in w_list)
                    sum_part = sum(x[3] for x in w_list)
                    ratio = sum_self / max(1, sum_part)
                    cons = n_w / max(1, n_w + n_l + n_t)
                    conf = min(0.90, round(0.40 + 0.50 * min(1.0, ratio - 1.0) * cons, 4))
                    accepted_r2[chrom] = (
                        "SG1_dominant",
                        conf,
                        {
                            "channel": "biased_fractionation_retention",
                            "n_dominant_blocks": n_w,
                            "n_fractionated_blocks": n_l,
                            "n_balanced_blocks": n_t,
                            "self_columns": sum_self,
                            "partner_columns": sum_part,
                            "retention_ratio": round(ratio, 4),
                            "partners": sorted({x[1] for x in w_list}),
                        },
                        ["biased_fractionation_retention"],
                    )
                elif chrom in mid_chroms:
                    w_ratio = sum(x[2] for x in w_list) / max(1, sum(x[3] for x in w_list))
                    l_ratio = sum(x[3] for x in l_list) / max(1, sum(x[2] for x in l_list))
                    min_step = min(w_ratio, l_ratio)
                    conf = min(0.85, round(0.40 + 0.45 * min(1.0, min_step - 1.0), 4))
                    accepted_r2[chrom] = (
                        "SG2_intermediate",
                        conf,
                        {
                            "channel": "biased_fractionation_retention",
                            "n_dominant_blocks": n_w,
                            "n_fractionated_blocks": n_l,
                            "n_balanced_blocks": n_t,
                            "win_ratio": round(w_ratio, 4),
                            "loss_ratio": round(l_ratio, 4),
                            "dominant_partners": sorted({x[1] for x in l_list}),
                            "fractionated_partners": sorted({x[1] for x in w_list}),
                        },
                        ["biased_fractionation_retention"],
                    )
                elif provisional_tier.get(chrom) == "bottom":
                    sum_self = sum(x[2] for x in l_list)
                    sum_part = sum(x[3] for x in l_list)
                    ratio = sum_part / max(1, sum_self)
                    cons = n_l / max(1, n_w + n_l + n_t)
                    conf = min(0.90, round(0.40 + 0.50 * min(1.0, ratio - 1.0) * cons, 4))
                    label = (
                        "SG3_fractionated"
                        if (has_three_tier and any((m, chrom) in pair_beats for m in mid_chroms))
                        else "SG2_fractionated"
                    )
                    accepted_r2[chrom] = (
                        label,
                        conf,
                        {
                            "channel": "biased_fractionation_retention",
                            "n_dominant_blocks": n_w,
                            "n_fractionated_blocks": n_l,
                            "n_balanced_blocks": n_t,
                            "self_columns": sum_self,
                            "partner_columns": sum_part,
                            "partner_to_self_ratio": round(ratio, 4),
                            "partners": sorted({x[1] for x in l_list}),
                        },
                        ["biased_fractionation_retention"],
                    )
                else:
                    if n_w > 0 and n_l > 0:
                        r2_reason[chrom] = ("ambiguous", "chimeric_conflict")
                    elif n_t > 0:
                        r2_reason[chrom] = ("ambiguous", "balanced_retention")
                    else:
                        r2_reason[chrom] = ("unknown", "insufficient_support")

        # ------------------------------------------------------------------
        # Assemble final ChromosomeSubgenomeCall & BlockSubgenomeCall records
        # ------------------------------------------------------------------
        chrom_map = {}
        n_phased = n_ambig = n_unk = 0
        observed_copy_ids: set[str] = set()
        used_modes: set[str] = set()

        for chrom in poly_chroms:
            dom_sid, _, _, _, _ = _dominant_key(chr_slot_votes[chrom], min_fraction=0.75, min_ratio=1.5)
            slot_ids = sorted(chr_slot_votes[chrom])
            runs = leaf_runs_by_loc.get((poly_g, chrom), [])

            if chrom in accepted_r1:
                p_gen, conf, metrics, evs = accepted_r1[chrom]
                c_id = f"sub_{p_gen}"
                mode = "parental_reference"
                status = "phased"
                u_reason = "not_applicable"
                refs_used = list(ref_candidates)
                n_phased += 1
                observed_copy_ids.add(c_id)
                used_modes.add(mode)
            elif chrom in accepted_r2:
                c_id, conf, metrics, evs = accepted_r2[chrom]
                p_gen = "unknown"
                mode = "reference_fractionation"
                status = "phased"
                u_reason = "not_applicable"
                refs_used = list(diploid_refs_for_g)
                n_phased += 1
                observed_copy_ids.add(c_id)
                used_modes.add(mode)
            else:
                c_id = "unknown"
                p_gen = "unknown"
                mode = "unknown"
                conf = None
                evs = []
                refs_used = list(ref_candidates)
                if chrom in chimeric_1a_chroms:
                    status, u_reason = "ambiguous", "chimeric_conflict"
                    metrics = {"parent_votes": dict(sorted(chr_parent_votes_1a[chrom].items()))}
                elif chrom in collided_chroms:
                    status, u_reason = "ambiguous", "duplicate_parental_collision"
                    metrics = {}
                elif chrom in scatter_rejected_chroms:
                    status, u_reason = "ambiguous", "incoherent_parental_scatter"
                    metrics = {}
                elif chrom in single_parent_rejected_chroms:
                    status, u_reason = "unknown", "single_parent_only"
                    metrics = {}
                elif chrom in tied_1a_chroms or chrom in tied_1b_chroms:
                    status, u_reason = "ambiguous", "tied_parental_affinity"
                    metrics = {}
                elif chrom in r2_reason:
                    status, u_reason = r2_reason[chrom]
                    metrics = {}
                else:
                    has_shared = any(
                        len(block_to_chroms[r["block_id"]]) >= 2 for r in runs
                    )
                    status = "unknown"
                    u_reason = "insufficient_support" if has_shared else "single_copy_locus"
                    metrics = {}
                if status == "ambiguous":
                    n_ambig += 1
                else:
                    n_unk += 1

            bcalls = []
            for r_idx, run in enumerate(runs):
                rsi = run_slot_info[(chrom, r_idx)]
                if (
                    chrom in chimeric_1a_chroms
                    and not scatter_rejected_chroms
                    and not single_parent_rejected_chroms
                    and rsi["parent_1a"] is not None
                    and (not valid_r1_donors or rsi["parent_1a"] in valid_r1_donors)
                ):
                    b_parent = rsi["parent_1a"]
                    b_copy_id = f"sub_{b_parent}"
                    b_mode = "parental_reference"
                    b_status = "phased"
                    b_reason = "not_applicable"
                    b_conf = min(
                        1.0,
                        round(
                            0.50
                            + 0.50
                            * min(1.0, max(0.0, (rsi["parent_1a_frac"] - 0.5) * 2.0))
                            * (1.0 - rsi["parent_1a_sec"] / max(1, rsi["parent_1a_top"])),
                            4,
                        ),
                    )
                    b_evs = list(rsi["parent_1a_ev"]) or ["copy_slot_parental_affinity"]
                    observed_copy_ids.add(b_copy_id)
                else:
                    b_parent = p_gen
                    b_copy_id = c_id
                    b_mode = mode
                    b_status = status
                    b_reason = u_reason
                    b_conf = conf
                    b_evs = list(evs)
                bc = BlockSubgenomeCall(
                    genome=poly_g,
                    chromosome=chrom,
                    run_index=r_idx,
                    block_id=run["block_id"],
                    start_order=run["start"],
                    end_order=run["end"],
                    n_columns=run["n_columns"],
                    copy_slot_id=rsi["copy_slot_id"],
                    copy_id=b_copy_id,
                    parent_genome=b_parent,
                    phasing_mode=b_mode,
                    status=b_status,
                    unknown_reason=b_reason,
                    confidence=b_conf,
                    evidence=b_evs,
                )
                bcalls.append(bc)
                result.block_calls[(poly_g, chrom, r_idx)] = bc

            cc = ChromosomeSubgenomeCall(
                genome=poly_g,
                chromosome=chrom,
                copy_slot_id=dom_sid or "unknown",
                copy_slot_ids=slot_ids,
                copy_id=c_id,
                parent_genome=p_gen,
                phasing_mode=mode,
                status=status,
                unknown_reason=u_reason,
                confidence=conf,
                reference_genomes=refs_used,
                evidence=evs,
                support_metrics=metrics,
                block_calls=bcalls,
            )
            chrom_map[chrom] = cc
            result.chrom_calls[(poly_g, chrom)] = cc

        genome_mode = (
            "mixed"
            if len(used_modes) >= 2
            else (next(iter(used_modes)) if used_modes else "unknown")
        )
        result.genomes[poly_g] = GenomeSubgenomePhasing(
            genome=poly_g,
            ploidy_source=ploidy_source,
            cumulative_copies=poly_mult,
            reference_candidates=ref_candidates,
            phasing_mode=genome_mode,
            n_chromosomes=len(chrom_map),
            n_phased_chromosomes=n_phased,
            n_ambiguous_chromosomes=n_ambig,
            n_unknown_chromosomes=n_unk,
            copy_ids=sorted(observed_copy_ids),
            chromosomes=chrom_map,
            conflicts=conflicts,
        )

    return result


__all__ = [
    "BlockSubgenomeCall",
    "CONFIDENCE_SCALE",
    "ChromosomeSubgenomeCall",
    "GenomeSubgenomePhasing",
    "SubgenomePhasingResult",
    "load_copy_slots",
    "phase_polyploid_subgenomes",
]
