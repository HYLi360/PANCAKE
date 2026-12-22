#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Intra-macro-block local gene/atom ordering and micro-inversion resolution (ARCHITECTURE §2.6).

Refines the internal atom order and per-atom local orientations inside
already-established contiguous macro-blocks *without* altering macro-block
boundaries, CAR partitions, or inter-block adjacencies:

1. **Phylogenetically-damped & quality-aware genome weighting**: assigns
   species-name-permutation-invariant clade weights via recursive
   ``n ** alpha`` (default ``alpha = 0.5``) splitting on the species tree so
   densely sampled crown clades cannot overwhelm basal lineages while no single
   basal leaf can unilaterally override the rest of the tree; downweights
   polyploids, scaffold assemblies, basal outgroups, and noisy drafts.
2. **Signed-extremity Sankoff tree parsimony**: scores every observed intra-block
   signed atom adjacency using asymmetric Dollo-like parsimony (``loss=1.0``,
   ``gain=2.0``) with explicit ``unknown`` (``?``) states for missing atoms,
   scaffold breaks, and ambiguous strands (Hard Rule #4), and strictly skips
   exact symmetric ties (Hard Rule #7).
3. **Conserved interval splicing**: splices clade-partial or unplaced contigs
   directly into missing-atom skip edges whenever both flanking signed
   adjacencies uniquely match.
4. **Weighted signed medoid & local orientation polishing**: orders and orients
   any remaining multi-contig segments using column-weighted signed Kendall +
   strand distance on each reference's dominant chromosome, polarity-aligned
   quantile insertion for missing segments, and conservative parsimony-backed
   single-contig orientation polishing.
5. **Global polarity lock**: locks each refined block's exterior polarity to
   its projection frame via column-weighted Kendall concordance (with strand
   tie-break), guaranteeing zero disruption to reconstructed CAR orientations.
"""

from __future__ import annotations

import math
import statistics
from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import asdict, dataclass, field
from typing import Any

from pancake.ancestral.nodes import DirectedAdjacency, Extremity, canonical_directed_adjacency
from pancake.sim.tree import TreeNode

SUPPORTED_LOCAL_ORDER_STRATEGIES: frozenset[str] = frozenset(
    {"reference", "medoid", "weighted_medoid", "parsimony_consensus"}
)


@dataclass(frozen=True)
class LocalOrderConfig:
    """Configuration for intra-macro-block local ordering and micro-inversion resolution."""

    strategy: str = "parsimony_consensus"
    clade_damping_alpha: float = 0.5
    loss_cost: float = 1.0
    gain_cost: float = 2.0
    diploid_weight: float = 1.0
    outgroup_weight: float = 0.5
    polyploid_weight: float = 0.25
    scaffold_weight: float = 0.15
    noisy_weight: float = 0.10
    min_foreign_gap_columns: int = 20
    signed_order_weight: float = 0.70
    signed_strand_weight: float = 0.30
    enable_interval_splicing: bool = True
    enable_contig_orientation_polish: bool = True
    use_outgroups: bool = True
    use_polyploids: bool = True
    use_scaffolds: bool = True

    def __post_init__(self) -> None:
        if self.strategy not in SUPPORTED_LOCAL_ORDER_STRATEGIES:
            raise ValueError(
                f"unsupported local order strategy {self.strategy!r}; "
                f"expected one of {sorted(SUPPORTED_LOCAL_ORDER_STRATEGIES)}"
            )
        if not 0.0 <= self.clade_damping_alpha <= 1.0:
            raise ValueError("clade_damping_alpha must be in [0.0, 1.0]")
        if self.loss_cost <= 0.0 or self.gain_cost <= 0.0:
            raise ValueError("loss_cost and gain_cost must be > 0")
        if self.min_foreign_gap_columns < 0:
            raise ValueError("min_foreign_gap_columns must be >= 0")


@dataclass(frozen=True)
class GenomeWeightInfo:
    """Quality and phylogenetic weights assigned to one panel genome."""

    genome: str
    role: str
    quality_weight: float
    phylo_weight: float
    eligible_template: bool


@dataclass
class BlockLocalOrderResult:
    """Refined intra-macro-block atom order, orientations, and audit trail."""

    atom_ids: list[str]
    atom_orientations: dict[str, str]
    order_ref: str
    polarity: str
    kendall: dict[str, float]
    audit: dict[str, Any] = field(default_factory=dict)


def _flip_ori(ori: str) -> str:
    if ori == "+":
        return "-"
    if ori == "-":
        return "+"
    return "unknown"


def _flip_end(end: str) -> str:
    return "t" if end == "h" else "h"


def _stable_sum(values: Iterable[float]) -> float:
    """Order-invariant floating-point sum (sorts magnitudes before accumulating)."""
    return math.fsum(sorted(values))


def _weighted_median(weighted_values: Sequence[tuple[float, float]]) -> float:
    """Compute a deterministic weighted median from ``(value, weight)`` pairs."""
    cleaned = sorted((float(v), float(w)) for v, w in weighted_values if float(w) > 0.0)
    if not cleaned:
        return 0.5
    tot = _stable_sum(w for _, w in cleaned)
    if tot <= 0.0:
        return float(statistics.median(v for v, _ in cleaned))
    half = 0.5 * tot
    cum = 0.0
    for idx, (val, w) in enumerate(cleaned):
        cum += w
        if cum > half + 1e-12:
            return val
        if abs(cum - half) <= 1e-12:
            if idx + 1 < len(cleaned):
                return 0.5 * (val + cleaned[idx + 1][0])
            return val
    return cleaned[-1][0]


def compute_genome_weights(
    genomes: Iterable[str],
    ref_genomes: Iterable[str],
    *,
    tree_root: TreeNode | None = None,
    polyploid_genomes: Iterable[str] = (),
    scaffold_genomes: Iterable[str] = (),
    basal_outgroups: Iterable[str] = (),
    noisy_genomes: Iterable[str] = (),
    config: LocalOrderConfig | None = None,
) -> dict[str, GenomeWeightInfo]:
    """Compute species-name-permutation-invariant quality and phylogenetic weights.

    Quality weights reflect biological/assembly reliability (clean diploid
    reference > basal outgroup > polyploid > scaffold > noisy draft).
    Phylogenetic weights distribute mass top-down across the species tree with
    ``n ** clade_damping_alpha`` clade splitting (``alpha = 0.5`` by default),
    preventing heavily sampled derived clades from outvoting ancestral clades
    while preventing single basal leaves from hijacking the root.
    """
    cfg = config or LocalOrderConfig()
    all_genomes = sorted({str(g) for g in genomes})
    ref_set = {str(g) for g in ref_genomes}
    poly_set = {str(g) for g in polyploid_genomes}
    scaf_set = {str(g) for g in scaffold_genomes}
    out_set = {str(g) for g in basal_outgroups}
    noisy_set = {str(g) for g in noisy_genomes}

    clean_refs = [g for g in ref_set if g not in noisy_set and g not in poly_set and g not in scaf_set]
    has_clean_refs = len(clean_refs) >= 2

    quality_of: dict[str, float] = {}
    role_of: dict[str, str] = {}
    template_ok: dict[str, bool] = {}

    for g in all_genomes:
        q = cfg.diploid_weight
        roles: list[str] = []
        if g in out_set:
            roles.append("basal_outgroup")
            q *= cfg.outgroup_weight if cfg.use_outgroups else 0.0
        if g in poly_set:
            roles.append("polyploid")
            q *= cfg.polyploid_weight if cfg.use_polyploids else 0.0
        if g in scaf_set:
            roles.append("scaffold")
            q *= cfg.scaffold_weight if cfg.use_scaffolds else 0.0
        if g in noisy_set:
            roles.append("noisy")
            q *= cfg.noisy_weight
        if not roles:
            role = "ref_diploid" if g in ref_set else "diploid"
        else:
            role = "+".join(roles)
        role_of[g] = role
        quality_of[g] = max(0.0, float(q))
        is_tpl = g in ref_set and (not has_clean_refs or g not in noisy_set)
        template_ok[g] = is_tpl

    active = [g for g in all_genomes if quality_of[g] > 0.0]
    phylo_of: dict[str, float] = {g: 0.0 for g in all_genomes}
    if not active:
        return {
            g: GenomeWeightInfo(g, role_of[g], quality_of[g], 0.0, template_ok[g])
            for g in all_genomes
        }

    if tree_root is None:
        tot_q = _stable_sum(quality_of[g] for g in active)
        for g in active:
            phylo_of[g] = quality_of[g] / tot_q if tot_q > 0.0 else 0.0
    else:
        leaf_nodes = {lf.name: lf for lf in tree_root.iter_leaves() if lf.name}
        active_in_tree = {g for g in active if g in leaf_nodes}
        if not active_in_tree:
            tot_q = _stable_sum(quality_of[g] for g in active)
            for g in active:
                phylo_of[g] = quality_of[g] / tot_q if tot_q > 0.0 else 0.0
        else:
            mass: dict[int, float] = {}
            for node in tree_root.traverse("postorder"):
                nid = id(node)
                if node.is_leaf():
                    mass[nid] = quality_of.get(str(node.name), 0.0) if str(node.name) in active_in_tree else 0.0
                else:
                    mass[nid] = _stable_sum(mass[id(ch)] for ch in node.children)

            node_weight: dict[int, float] = {id(tree_root): 1.0}
            alpha = cfg.clade_damping_alpha
            for node in tree_root.traverse("preorder"):
                nid = id(node)
                w_here = node_weight.get(nid, 0.0)
                if w_here <= 0.0 or node.is_leaf():
                    continue
                active_children = [ch for ch in node.children if mass[id(ch)] > 0.0]
                if not active_children:
                    continue
                shares = [mass[id(ch)] ** alpha for ch in active_children]
                denom = _stable_sum(shares)
                if denom <= 0.0:
                    continue
                for ch, sh in zip(active_children, shares):
                    node_weight[id(ch)] = w_here * (sh / denom)

            for g in active_in_tree:
                phylo_of[g] = node_weight.get(id(leaf_nodes[g]), 0.0)

            # Any active genomes absent from the tree receive proportional residual mass
            missing_tree = [g for g in active if g not in active_in_tree]
            if missing_tree:
                extra_q = _stable_sum(quality_of[g] for g in missing_tree)
                tree_q = _stable_sum(quality_of[g] for g in active_in_tree)
                scale_tree = tree_q / (tree_q + extra_q) if (tree_q + extra_q) > 0.0 else 1.0
                for g in active_in_tree:
                    phylo_of[g] *= scale_tree
                for g in missing_tree:
                    phylo_of[g] = (1.0 - scale_tree) * (quality_of[g] / extra_q) if extra_q > 0.0 else 0.0

    # Normalize strictly to sum to 1.0 over active genomes
    norm = _stable_sum(phylo_of[g] for g in active)
    if norm > 0.0:
        for g in active:
            phylo_of[g] /= norm

    return {
        g: GenomeWeightInfo(
            genome=g,
            role=role_of[g],
            quality_weight=quality_of[g],
            phylo_weight=phylo_of[g],
            eligible_template=template_ok[g],
        )
        for g in all_genomes
    }


def _index_atoms_by_locus(
    atoms: Sequence[Mapping[str, Any]],
) -> tuple[
    dict[tuple[str, str], list[tuple[int, int, str, int, str]]],
    dict[str, float],
]:
    """Pre-index all ``atoms.tsv`` rows per ``(genome, chromosome)`` and median atom columns."""
    by_loc: dict[tuple[str, str], list[tuple[int, int, str, int, str]]] = defaultdict(list)
    cols_by_atom: dict[str, list[int]] = defaultdict(list)
    for row in atoms:
        g = str(row["genome"])
        c = str(row["chromosome"])
        aid = str(row["atom_id"])
        s = int(row["start_order"])
        e = int(row["end_order"])
        nc = max(1, int(row["n_columns"]))
        raw_ori = str(row.get("orientation") or "")
        ori = raw_ori if raw_ori in {"+", "-"} else "unknown"
        by_loc[(g, c)].append((s, e, aid, nc, ori))
        cols_by_atom[aid].append(nc)

    for loc_rows in by_loc.values():
        loc_rows.sort(key=lambda item: (item[0], item[1], item[2]))

    atom_med_cols = {
        aid: float(statistics.median(vals)) for aid, vals in cols_by_atom.items()
    }
    return dict(by_loc), atom_med_cols


def _extract_block_chains(
    block_atoms: set[str],
    signature: Mapping[str, str],
    by_loc: Mapping[tuple[str, str], list[tuple[int, int, str, int, str]]],
    polyploid_genomes: set[str],
    min_foreign_gap_columns: int,
) -> tuple[
    dict[str, dict[str, list[list[tuple[str, str, float, int]]]]],
    dict[str, dict[str, tuple[str, float, str, int]]],
    dict[str, str],
]:
    """Extract clean per-``(genome, chromosome)`` sub-chains for one macro-block.

    Returns:
      - ``subchains_by_genome[g][chrom]``: list of foreign-gap-separated sub-chains,
        each a list of ``(atom_id, ori, mid_order, n_columns)`` with each atom
        occurring at most once per ``(g, chrom)``.
      - ``atom_pos_by_genome[g][atom_id]``: dominant ``(chrom, mid_order, ori, cols)``
        for genome ``g``.
      - ``dominant_chrom_of[g]``: genome ``g``'s highest-column chromosome for the block.
    """
    # Step 1: Collect per-(g, chrom) runs of block atoms and total block columns per (g, chrom)
    raw_loc_entries: dict[tuple[str, str], list[tuple[int, int, str, int, str]]] = {}
    chrom_block_cols: dict[str, Counter[str]] = defaultdict(Counter)
    atom_chrom_cols: dict[tuple[str, str], Counter[str]] = defaultdict(Counter)

    for (g, c), rows in by_loc.items():
        has_any = False
        for _, _, aid, nc, _ in rows:
            if aid in block_atoms:
                has_any = True
                chrom_block_cols[g][c] += nc
                atom_chrom_cols[(g, aid)][c] += nc
        if has_any:
            raw_loc_entries[(g, c)] = rows

    dominant_chrom_of: dict[str, str] = {}
    for g, cmap in chrom_block_cols.items():
        sig_c = signature.get(g)
        dominant_chrom_of[g] = min(
            cmap,
            key=lambda c: (-cmap[c], 0 if c == sig_c else 1, c),
        )

    # For diploid genomes, map each atom to its single primary chromosome to avoid
    # minor off-chromosome paralog shadows injecting false adjacencies.
    diploid_atom_primary_chr: dict[tuple[str, str], str] = {}
    for (g, aid), cmap in atom_chrom_cols.items():
        if g in polyploid_genomes:
            continue
        sig_c = signature.get(g)
        diploid_atom_primary_chr[(g, aid)] = min(
            cmap,
            key=lambda c: (
                -cmap[c],
                -chrom_block_cols[g].get(c, 0),
                0 if c == sig_c else 1,
                c,
            ),
        )

    subchains_by_genome: dict[str, dict[str, list[list[tuple[str, str, float, int]]]]] = defaultdict(dict)
    atom_pos_by_genome: dict[str, dict[str, tuple[str, float, str, int]]] = defaultdict(dict)

    for (g, c), rows in raw_loc_entries.items():
        # Collapse consecutive runs of the same block atom while tracking intervening
        # foreign column mass.
        collapsed: list[tuple[str, str, float, int, int, int]] = []
        # tuple: (atom_id, ori, mid_order, cols, start_order, foreign_before_cols)
        foreign_acc = 0
        idx = 0
        n_rows = len(rows)
        while idx < n_rows:
            s, e, aid, nc, ori = rows[idx]
            if aid not in block_atoms:
                foreign_acc += nc
                idx += 1
                continue
            if g not in polyploid_genomes and diploid_atom_primary_chr.get((g, aid)) != c:
                # Off-chromosome shadow in a diploid genome: do not treat as a foreign break
                idx += 1
                continue
            # Merge consecutive rows with the same atom_id
            run_s = s
            run_e = e
            run_cols = nc
            ori_w: Counter[str] = Counter()
            if ori in {"+", "-"}:
                ori_w[ori] += nc
            idx += 1
            while idx < n_rows and rows[idx][2] == aid:
                s2, e2, _, nc2, ori2 = rows[idx]
                run_e = max(run_e, e2)
                run_cols += nc2
                if ori2 in {"+", "-"}:
                    ori_w[ori2] += nc2
                idx += 1
            if ori_w:
                top_o, top_w = sorted(ori_w.items(), key=lambda kv: (-kv[1], kv[0]))[0]
                run_ori = top_o if top_w * 2 > sum(ori_w.values()) else "unknown"
            else:
                run_ori = "unknown"
            collapsed.append((aid, run_ori, 0.5 * (run_s + run_e), run_cols, run_s, foreign_acc))
            foreign_acc = 0

        if not collapsed:
            continue

        # Deduplicate repeated non-adjacent occurrences of the same atom on (g, c):
        # keep the highest-column occurrence (tie-break: earliest start_order).
        best_idx_for_atom: dict[str, int] = {}
        for pos_i, (aid, _, _, cols, start_o, _) in enumerate(collapsed):
            prev_i = best_idx_for_atom.get(aid)
            if prev_i is None:
                best_idx_for_atom[aid] = pos_i
            else:
                _, _, _, prev_cols, prev_start, _ = collapsed[prev_i]
                if (cols, -start_o) > (prev_cols, -prev_start):
                    best_idx_for_atom[aid] = pos_i

        # Split into sub-chains at substantial foreign gaps
        subchains: list[list[tuple[str, str, float, int]]] = []
        cur: list[tuple[str, str, float, int]] = []
        pending_foreign = 0
        for pos_i, (aid, run_ori, mid, cols, _, f_before) in enumerate(collapsed):
            pending_foreign += f_before
            if best_idx_for_atom[aid] != pos_i:
                # Dropped minor duplicate run on same chromosome
                pending_foreign += cols
                continue
            if cur and min_foreign_gap_columns > 0 and pending_foreign >= min_foreign_gap_columns:
                subchains.append(cur)
                cur = []
            cur.append((aid, run_ori, mid, cols))
            pending_foreign = 0

            prev_dom = atom_pos_by_genome[g].get(aid)
            if prev_dom is None or cols > prev_dom[3] or (
                cols == prev_dom[3] and c == dominant_chrom_of.get(g)
            ):
                atom_pos_by_genome[g][aid] = (c, mid, run_ori, cols)

        if cur:
            subchains.append(cur)
        if subchains:
            subchains_by_genome[g][c] = subchains

    return dict(subchains_by_genome), dict(atom_pos_by_genome), dominant_chrom_of


def _sankoff_binary_margin(
    tree_root: TreeNode | None,
    leaf_states: Mapping[str, int],
    genome_weights: Mapping[str, GenomeWeightInfo],
    *,
    loss_cost: float,
    gain_cost: float,
) -> tuple[float, float, float]:
    """Compute asymmetric Dollo-like Sankoff DP at ``tree_root`` for a binary character.

    ``leaf_states`` maps genome -> ``1`` (present) or ``0`` (absent); genomes not
    present in ``leaf_states`` are treated as ``unknown`` (``?``, zero cost).
    Returns ``(margin = dp0 - dp1, dp0, dp1)``.
    """
    if tree_root is None:
        w1 = _stable_sum(
            genome_weights[g].phylo_weight
            for g, st in leaf_states.items()
            if st == 1 and g in genome_weights
        )
        w0 = _stable_sum(
            genome_weights[g].phylo_weight
            for g, st in leaf_states.items()
            if st == 0 and g in genome_weights
        )
        dp0 = w1 * gain_cost
        dp1 = w0 * loss_cost
        return dp0 - dp1, dp0, dp1

    dp0_map: dict[int, float] = {}
    dp1_map: dict[int, float] = {}
    for node in tree_root.traverse("postorder"):
        nid = id(node)
        if node.is_leaf():
            g = str(node.name)
            st = leaf_states.get(g)
            gw = genome_weights.get(g)
            q = gw.quality_weight if gw is not None else 0.0
            if st is None or q <= 0.0:
                dp0_map[nid] = 0.0
                dp1_map[nid] = 0.0
            elif st == 1:
                dp0_map[nid] = q * gain_cost
                dp1_map[nid] = 0.0
            else:
                dp0_map[nid] = 0.0
                dp1_map[nid] = q * loss_cost
        else:
            c0_vals: list[float] = []
            c1_vals: list[float] = []
            for ch in node.children:
                cid = id(ch)
                if ch.is_leaf():
                    c0_vals.append(dp0_map[cid])
                    c1_vals.append(dp1_map[cid])
                else:
                    c0_vals.append(min(dp0_map[cid], gain_cost + dp1_map[cid]))
                    c1_vals.append(min(loss_cost + dp0_map[cid], dp1_map[cid]))
            dp0_map[nid] = _stable_sum(c0_vals)
            dp1_map[nid] = _stable_sum(c1_vals)

    rid = id(tree_root)
    return dp0_map[rid] - dp1_map[rid], dp0_map[rid], dp1_map[rid]


def _score_signed_adjacencies(
    subchains_by_genome: Mapping[str, Mapping[str, list[list[tuple[str, str, float, int]]]]],
    genome_weights: Mapping[str, GenomeWeightInfo],
    *,
    tree_root: TreeNode | None,
    polyploid_genomes: set[str],
    scaffold_genomes: set[str],
    config: LocalOrderConfig,
) -> dict[DirectedAdjacency, dict[str, Any]]:
    """Score every observed intra-block signed atom adjacency via Sankoff + phylogenetic weight."""
    observed_by_genome: dict[str, set[DirectedAdjacency]] = defaultdict(set)
    # Track which chromosomes carry each atom with a known ("+"/"-") orientation per genome
    atom_chrs_known: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))

    for g, ch_map in subchains_by_genome.items():
        gw = genome_weights.get(g)
        if gw is None or gw.quality_weight <= 0.0:
            continue
        for c, subchains in ch_map.items():
            for sc in subchains:
                for aid, ori, _, _ in sc:
                    if ori in {"+", "-"}:
                        atom_chrs_known[g][aid].add(c)
                for (a1, o1, _, _), (a2, o2, _, _) in zip(sc, sc[1:]):
                    if a1 == a2 or o1 not in {"+", "-"} or o2 not in {"+", "-"}:
                        continue
                    e1: Extremity = (a1, "t" if o1 == "+" else "h")
                    e2: Extremity = (a2, "h" if o2 == "+" else "t")
                    observed_by_genome[g].add(canonical_directed_adjacency(e1, e2))

    all_adjs: set[DirectedAdjacency] = set()
    for adjs in observed_by_genome.values():
        all_adjs.update(adjs)

    active_genomes = [g for g, gw in genome_weights.items() if gw.quality_weight > 0.0]
    scored: dict[DirectedAdjacency, dict[str, Any]] = {}

    for adj in sorted(all_adjs):
        u, v = adj[0][0], adj[1][0]
        leaf_states: dict[str, int] = {}
        sup_genomes: list[str] = []
        for g in active_genomes:
            if adj in observed_by_genome.get(g, ()):
                leaf_states[g] = 1
                sup_genomes.append(g)
                continue
            g_known = atom_chrs_known.get(g)
            if not g_known:
                continue
            ch_u = g_known.get(u)
            ch_v = g_known.get(v)
            if not ch_u or not ch_v:
                continue  # Missing atom or ambiguous strand -> unknown (?)
            if ch_u & ch_v:
                leaf_states[g] = 0  # Co-present on same chromosome but not adjacent
            elif g not in scaffold_genomes and g not in polyploid_genomes:
                leaf_states[g] = 0  # Chromosome-level diploid split across chromosomes
            # Else: scaffold break or polyploid across different chromosomes -> unknown (?)

        margin, dp0, dp1 = _sankoff_binary_margin(
            tree_root,
            leaf_states,
            genome_weights,
            loss_cost=config.loss_cost,
            gain_cost=config.gain_cost,
        )
        phylo_sup = _stable_sum(
            genome_weights[g].phylo_weight for g, st in leaf_states.items() if st == 1
        )
        phylo_cop = _stable_sum(genome_weights[g].phylo_weight for g in leaf_states)
        sup_frac = (phylo_sup / phylo_cop) if phylo_cop > 0.0 else 0.0
        scored[adj] = {
            "margin": margin,
            "dp0": dp0,
            "dp1": dp1,
            "phylo_support": phylo_sup,
            "phylo_copresent": phylo_cop,
            "support_fraction": sup_frac,
            "n_support_genomes": len(sup_genomes),
            "n_copresent_genomes": len(leaf_states),
        }
    return scored


def _assemble_oriented_contigs(
    aids: Sequence[str],
    adj_scores: Mapping[DirectedAdjacency, Mapping[str, Any]],
    *,
    has_tree: bool,
) -> tuple[list[list[tuple[str, str]]], dict[str, int]]:
    """Assemble conflict-free oriented linear contigs while keeping exact ties honest."""
    eligible: list[tuple[tuple[float, float, float], DirectedAdjacency]] = []
    for adj, info in adj_scores.items():
        margin = float(info["margin"])
        sup_frac = float(info["support_fraction"])
        phylo_sup = float(info["phylo_support"])
        if has_tree:
            ok = (margin > 1e-9) or (abs(margin) <= 1e-9 and sup_frac > 0.5 + 1e-9)
        else:
            ok = sup_frac > 0.5 + 1e-9
        if not ok:
            continue
        key = (round(margin, 9), round(sup_frac, 9), round(phylo_sup, 9))
        eligible.append((key, adj))

    # Group by exact priority key so competing edges with identical evidence are
    # skipped simultaneously (Hard Rule #7: never break exact ties arbitrarily).
    groups: dict[tuple[float, float, float], list[DirectedAdjacency]] = defaultdict(list)
    for key, adj in eligible:
        groups[key].append(adj)

    parent_uf = {a: a for a in aids}

    def find(x: str) -> str:
        while parent_uf[x] != x:
            parent_uf[x] = parent_uf[parent_uf[x]]
            x = parent_uf[x]
        return x

    used_ext: set[Extremity] = set()
    link_map: dict[Extremity, Extremity] = {}
    n_accepted = 0
    n_ties_skipped = 0
    n_cycles_skipped = 0

    for key in sorted(groups.keys(), reverse=True):
        batch = sorted(groups[key])
        avail = [
            da for da in batch
            if da[0] not in used_ext
            and da[1] not in used_ext
            and find(da[0][0]) != find(da[1][0])
        ]
        if not avail:
            continue
        ext_demand: Counter[Extremity] = Counter()
        for e1, e2 in avail:
            ext_demand[e1] += 1
            ext_demand[e2] += 1

        for da in avail:
            e1, e2 = da
            if ext_demand[e1] > 1 or ext_demand[e2] > 1:
                n_ties_skipped += 1
                continue
            if e1 in used_ext or e2 in used_ext:
                continue
            r1, r2 = find(e1[0]), find(e2[0])
            if r1 == r2:
                n_cycles_skipped += 1
                continue
            parent_uf[r2] = r1
            used_ext.add(e1)
            used_ext.add(e2)
            link_map[e1] = e2
            link_map[e2] = e1
            n_accepted += 1

    # Walk each linear contig deterministically from an unlinked extremity
    visited: set[str] = set()
    contigs: list[list[tuple[str, str]]] = []
    for a in sorted(aids):
        if a in visited:
            continue
        h_linked = (a, "h") in link_map
        t_linked = (a, "t") in link_map
        if h_linked and t_linked:
            continue
        contig: list[tuple[str, str]] = []
        cur_a = a
        cur_ori = "+" if not h_linked else "-"
        while True:
            visited.add(cur_a)
            contig.append((cur_a, cur_ori))
            exit_ext: Extremity = (cur_a, "t" if cur_ori == "+" else "h")
            if exit_ext not in link_map:
                break
            nxt_a, nxt_enter = link_map[exit_ext]
            if nxt_a in visited:
                break
            cur_a = nxt_a
            cur_ori = "+" if nxt_enter == "h" else "-"
        contigs.append(contig)

    return contigs, {
        "n_eligible_adjs": len(eligible),
        "n_accepted_adjs": n_accepted,
        "n_exact_ties_skipped": n_ties_skipped,
        "n_cycles_skipped": n_cycles_skipped,
        "n_contigs_initial": len(contigs),
    }


def _contig_endpoints(contig: Sequence[tuple[str, str]]) -> tuple[Extremity, Extremity]:
    first_a, first_o = contig[0]
    last_a, last_o = contig[-1]
    left_ext: Extremity = (first_a, "h" if first_o == "+" else "t")
    right_ext: Extremity = (last_a, "t" if last_o == "+" else "h")
    return left_ext, right_ext


def _reverse_contig(contig: Sequence[tuple[str, str]]) -> list[tuple[str, str]]:
    return [(a, _flip_ori(o)) for a, o in reversed(contig)]


def _splice_conserved_intervals(
    contigs: list[list[tuple[str, str]]],
    adj_scores: Mapping[DirectedAdjacency, Mapping[str, Any]],
    atom_med_cols: Mapping[str, float],
) -> tuple[list[list[tuple[str, str]]], int]:
    """Splice unplaced contigs into missing-atom skip edges with two-sided signed support."""
    if len(contigs) < 2:
        return contigs, 0

    work = [list(c) for c in contigs]
    n_spliced = 0

    def _edge_ok(e1: Extremity, e2: Extremity) -> tuple[bool, tuple[float, float, float]]:
        da = canonical_directed_adjacency(e1, e2)
        info = adj_scores.get(da)
        if info is None:
            return False, (0.0, 0.0, 0.0)
        sup_frac = float(info["support_fraction"])
        margin = float(info["margin"])
        phylo_sup = float(info["phylo_support"])
        ok = sup_frac > 0.5 + 1e-9 and margin >= -1e-9 and int(info["n_support_genomes"]) >= 1
        return ok, (round(sup_frac, 9), round(margin, 9), round(phylo_sup, 9))

    for _ in range(len(work)):
        if len(work) < 2:
            break
        # Order candidate contigs deterministically (largest first, genome-name-free)
        order_idxs = sorted(
            range(len(work)),
            key=lambda i: (
                -len(work[i]),
                -_stable_sum(atom_med_cols.get(a, 1.0) for a, _ in work[i]),
                tuple(work[i]),
            ),
        )
        spliced_this_round = False
        for c_idx in order_idxs:
            cand = work[c_idx]
            matches: list[tuple[tuple[float, float, float], int, int, list[tuple[str, str]]]] = []
            for oriented in (cand, _reverse_contig(cand)):
                c_left, c_right = _contig_endpoints(oriented)
                for h_idx, host in enumerate(work):
                    if h_idx == c_idx:
                        continue
                    for pos in range(len(host) - 1):
                        u, ou = host[pos]
                        v, ov = host[pos + 1]
                        u_exit: Extremity = (u, "t" if ou == "+" else "h")
                        v_enter: Extremity = (v, "h" if ov == "+" else "t")
                        ok_l, sc_l = _edge_ok(u_exit, c_left)
                        if not ok_l:
                            continue
                        ok_r, sc_r = _edge_ok(c_right, v_enter)
                        if not ok_r:
                            continue
                        comb = (
                            round(min(sc_l[0], sc_r[0]), 9),
                            round(sc_l[1] + sc_r[1], 9),
                            round(sc_l[2] + sc_r[2], 9),
                        )
                        matches.append((comb, h_idx, pos + 1, oriented))
            if not matches:
                continue
            matches.sort(key=lambda item: item[0], reverse=True)
            best_score = matches[0][0]
            top_matches = [m for m in matches if m[0] == best_score]
            # Rule #7: only splice when the top target is unique (no exact tie)
            if len(top_matches) != 1:
                continue
            _, h_idx, insert_pos, oriented = top_matches[0]
            work[h_idx] = work[h_idx][:insert_pos] + oriented + work[h_idx][insert_pos:]
            work.pop(c_idx)
            n_spliced += 1
            spliced_this_round = True
            break
        if not spliced_this_round:
            break

    return work, n_spliced


def _contig_orientation_on_locus(
    contig: Sequence[tuple[str, str]],
    obs_by_atom: Mapping[str, tuple[float, str, int]],
) -> str:
    """Compute a contig's orientation (``+``/``-``/``unknown``) on one chromosome locus."""
    present = [(idx, a, c_ori, obs_by_atom[a]) for idx, (a, c_ori) in enumerate(contig) if a in obs_by_atom]
    if not present:
        return "unknown"
    # Sort present atoms by their physical coordinate on the locus
    phys = sorted(present, key=lambda item: (item[3][0], item[1]))
    conc = 0.0
    disc = 0.0
    for i in range(len(phys)):
        ri, _, _, (_, _, wi) = phys[i]
        for j in range(i + 1, len(phys)):
            rj, _, _, (_, _, wj) = phys[j]
            if ri < rj:
                conc += wi * wj
            elif ri > rj:
                disc += wi * wj
    if conc > disc:
        return "+"
    if disc > conc:
        return "-"
    same_w = 0.0
    opp_w = 0.0
    for _, _, c_ori, (_, obs_ori, w) in phys:
        if c_ori in {"+", "-"} and obs_ori in {"+", "-"}:
            if c_ori == obs_ori:
                same_w += w
            else:
                opp_w += w
    if same_w > opp_w:
        return "+"
    if opp_w > same_w:
        return "-"
    return "unknown"


def _signed_sequence_distance(
    first: Sequence[tuple[int, str]],
    second: Sequence[tuple[int, str]],
    item_weights: Mapping[int, float],
    *,
    order_weight: float = 0.70,
    strand_weight: float = 0.30,
) -> tuple[float, int] | None:
    """Compute column-weighted signed distance and best polarity (+1/-1) between two sequences."""
    pos1 = {cid: idx for idx, (cid, _) in enumerate(first)}
    ori1 = {cid: o for cid, o in first}
    pos2 = {cid: idx for idx, (cid, _) in enumerate(second)}
    ori2 = {cid: o for cid, o in second}
    common = sorted(set(pos1) & set(pos2))
    if not common:
        return None
    if len(common) == 1:
        cid = common[0]
        o1, o2 = ori1[cid], ori2[cid]
        if o1 in {"+", "-"} and o2 in {"+", "-"}:
            return 0.0, (1 if o1 == o2 else -1)
        return None

    conc_w = 0.0
    disc_w = 0.0
    for i, a in enumerate(common):
        wa = item_weights.get(a, 1.0)
        for b in common[i + 1 :]:
            wb = item_weights.get(b, 1.0)
            prod = (pos1[a] - pos1[b]) * (pos2[a] - pos2[b])
            if prod > 0:
                conc_w += wa * wb
            elif prod < 0:
                disc_w += wa * wb
    tot_pair = conc_w + disc_w
    ord_disc_pos = (disc_w / tot_pair) if tot_pair > 0.0 else 0.0
    ord_disc_neg = (conc_w / tot_pair) if tot_pair > 0.0 else 0.0

    same_s = 0.0
    opp_s = 0.0
    for cid in common:
        o1, o2 = ori1[cid], ori2[cid]
        if o1 in {"+", "-"} and o2 in {"+", "-"}:
            w = item_weights.get(cid, 1.0)
            if o1 == o2:
                same_s += w
            else:
                opp_s += w
    tot_s = same_s + opp_s
    if tot_s > 0.0:
        str_disc_pos = opp_s / tot_s
        str_disc_neg = same_s / tot_s
        d_pos = order_weight * ord_disc_pos + strand_weight * str_disc_pos
        d_neg = order_weight * ord_disc_neg + strand_weight * str_disc_neg
    else:
        d_pos = ord_disc_pos
        d_neg = ord_disc_neg

    if d_pos <= d_neg:
        return d_pos, 1
    return d_neg, -1


def select_weighted_medoid_ref(
    contig_seqs_by_genome: Mapping[str, Sequence[tuple[int, str]]],
    contig_cols_by_genome: Mapping[str, float],
    contig_weights: Mapping[int, float],
    genome_weights: Mapping[str, GenomeWeightInfo],
    *,
    n_total_contigs: int,
    config: LocalOrderConfig | None = None,
) -> str | None:
    """Select the phylogenetically-weighted signed medoid genome (species-name-invariant)."""
    cfg = config or LocalOrderConfig()
    if not contig_seqs_by_genome:
        return None

    min_cov = max(2, math.ceil(0.5 * n_total_contigs)) if n_total_contigs >= 2 else 1
    eligible_templates = [
        g for g, seq in contig_seqs_by_genome.items()
        if len(seq) >= min_cov
        and g in genome_weights
        and genome_weights[g].eligible_template
    ]
    if not eligible_templates:
        eligible_templates = [
            g for g, seq in contig_seqs_by_genome.items()
            if len(seq) >= 1 and g in genome_weights and genome_weights[g].eligible_template
        ]
    if not eligible_templates:
        eligible_templates = [g for g, seq in contig_seqs_by_genome.items() if len(seq) >= 1]
    if not eligible_templates:
        return None

    peers = [
        g for g, seq in contig_seqs_by_genome.items()
        if len(seq) >= 2 and g in genome_weights and genome_weights[g].phylo_weight > 0.0
    ]

    scored: list[tuple[float, int, float, float, tuple[tuple[int, str], ...], str]] = []
    for g in eligible_templates:
        seq_g = tuple(contig_seqs_by_genome[g])
        weighted_dists: list[float] = []
        weight_sum: list[float] = []
        conc_w_list: list[float] = []
        for h in peers:
            if h == g:
                continue
            res = _signed_sequence_distance(
                seq_g,
                contig_seqs_by_genome[h],
                contig_weights,
                order_weight=cfg.signed_order_weight,
                strand_weight=cfg.signed_strand_weight,
            )
            if res is None:
                continue
            dist, pol = res
            wh = genome_weights[h].phylo_weight
            weighted_dists.append(wh * dist)
            weight_sum.append(wh)
            if pol > 0:
                conc_w_list.append(wh)
        denom = _stable_sum(weight_sum)
        mean_dist = (_stable_sum(weighted_dists) / denom) if denom > 0.0 else 0.0
        # Canonicalize sequence orientation for species-name-invariant tie-breaking
        rev_seq = tuple((cid, _flip_ori(o)) for cid, o in reversed(seq_g))
        canon_seq = min(seq_g, rev_seq)
        scored.append(
            (
                round(mean_dist, 12),
                -len(seq_g),
                -round(contig_cols_by_genome.get(g, 0.0), 6),
                -round(_stable_sum(conc_w_list), 12),
                canon_seq,
                g,
            )
        )
    scored.sort()
    return scored[0][5]


def _order_and_polish_contigs(
    contigs: list[list[tuple[str, str]]],
    subchains_by_genome: Mapping[str, Mapping[str, list[list[tuple[str, str, float, int]]]]],
    dominant_chrom_of: Mapping[str, str],
    atom_med_cols: Mapping[str, float],
    genome_weights: Mapping[str, GenomeWeightInfo],
    *,
    tree_root: TreeNode | None,
    projection_rank: Mapping[str, int],
    config: LocalOrderConfig,
) -> tuple[list[tuple[str, str]], str, dict[str, Any]]:
    """Order and orient multiple contigs via weighted signed medoid + orientation polishing."""
    n_contigs = len(contigs)
    if n_contigs == 1:
        # Pick representative medoid name for metadata consistency
        return list(contigs[0]), "parsimony_consensus", {
            "n_contigs_ordered": 1,
            "n_missing_contigs_inserted": 0,
            "n_contig_orientations_polished": 0,
        }

    contig_weights = {
        cid: max(1.0, _stable_sum(atom_med_cols.get(a, 1.0) for a, _ in contig))
        for cid, contig in enumerate(contigs)
    }
    atom_to_cid = {a: cid for cid, contig in enumerate(contigs) for a, _ in contig}

    # Build per-(genome, chrom) contig sequences
    dom_contig_seqs: dict[str, list[tuple[int, str]]] = {}
    dom_contig_cols: dict[str, float] = {}
    all_loc_contig_seqs: dict[str, list[list[tuple[int, str]]]] = defaultdict(list)

    for g, ch_map in subchains_by_genome.items():
        dom_c = dominant_chrom_of.get(g)
        for c, subchains in ch_map.items():
            obs_by_atom: dict[str, tuple[float, str, int]] = {}
            by_cid_atoms: dict[int, list[tuple[float, int]]] = defaultdict(list)
            for sc in subchains:
                for aid, ori, mid, cols in sc:
                    obs_by_atom[aid] = (mid, ori, cols)
                    cid = atom_to_cid.get(aid)
                    if cid is not None:
                        by_cid_atoms[cid].append((mid, cols))
            if not by_cid_atoms:
                continue
            c_entries: list[tuple[float, int, str, float]] = []
            for cid, pts in by_cid_atoms.items():
                med_pos = _weighted_median([(p, float(w)) for p, w in pts])
                c_ori = _contig_orientation_on_locus(contigs[cid], obs_by_atom)
                tot_c = _stable_sum(float(w) for _, w in pts)
                c_entries.append((med_pos, cid, c_ori, tot_c))
            c_entries.sort(key=lambda item: (item[0], item[1]))
            seq_c = [(cid, c_ori) for _, cid, c_ori, _ in c_entries]
            all_loc_contig_seqs[g].append(seq_c)
            if c == dom_c:
                dom_contig_seqs[g] = seq_c
                dom_contig_cols[g] = _stable_sum(item[3] for item in c_entries)

    medoid_ref = select_weighted_medoid_ref(
        dom_contig_seqs,
        dom_contig_cols,
        contig_weights,
        genome_weights,
        n_total_contigs=n_contigs,
        config=config,
    )

    if medoid_ref is None or medoid_ref not in dom_contig_seqs:
        # Fallback: order contigs by median projection rank
        ordered_cids = sorted(
            range(n_contigs),
            key=lambda cid: (
                statistics.median(projection_rank.get(a, 0) for a, _ in contigs[cid]),
                cid,
            ),
        )
        assembled_contigs = [(cid, "+") for cid in ordered_cids]
        medoid_label = "projection_fallback"
        n_missing = 0
    else:
        medoid_label = medoid_ref
        base_seq = list(dom_contig_seqs[medoid_ref])
        base_present = {cid for cid, _ in base_seq}
        base_q = {
            cid: (idx + 0.5) / len(base_seq) for idx, (cid, _) in enumerate(base_seq)
        }
        base_ori = {cid: o for cid, o in base_seq}

        missing_cids = [cid for cid in range(n_contigs) if cid not in base_present]
        n_missing = len(missing_cids)
        missing_q: dict[int, float] = {}
        missing_ori: dict[int, str] = {}

        if missing_cids:
            # Align every genome chromosome to base_seq's polarity BEFORE extracting
            # quantiles and orientations for missing contigs (eliminates mirror-image
            # teleportation and raw-strand flips).
            q_votes: dict[int, list[tuple[float, float]]] = defaultdict(list)
            o_votes: dict[int, dict[str, list[float]]] = defaultdict(lambda: {"+": [], "-": []})

            for g, loc_seqs in all_loc_contig_seqs.items():
                gw = genome_weights.get(g)
                if gw is None or gw.phylo_weight <= 0.0:
                    continue
                wg = gw.phylo_weight
                for loc_seq in loc_seqs:
                    if not any(cid in missing_cids for cid, _ in loc_seq):
                        continue
                    dist_pol = _signed_sequence_distance(
                        base_seq,
                        loc_seq,
                        contig_weights,
                        order_weight=config.signed_order_weight,
                        strand_weight=config.signed_strand_weight,
                    )
                    if dist_pol is None:
                        continue
                    _, pol = dist_pol
                    aligned = (
                        list(loc_seq)
                        if pol > 0
                        else [(cid, _flip_ori(o)) for cid, o in reversed(loc_seq)]
                    )
                    # Interpolate missing contig relative to its nearest shared anchors
                    # on `aligned` (projected onto `base_q`), falling back to global quantile.
                    shared_positions = [
                        (idx, base_q[cid])
                        for idx, (cid, _) in enumerate(aligned)
                        if cid in base_q
                    ]
                    n_al = len(aligned)
                    for idx, (cid, al_ori) in enumerate(aligned):
                        if cid in base_present:
                            continue
                        left_anchors = [p for p in shared_positions if p[0] < idx]
                        right_anchors = [p for p in shared_positions if p[0] > idx]
                        if left_anchors and right_anchors:
                            li, lq = left_anchors[-1]
                            ri, rq = right_anchors[0]
                            frac = (idx - li) / max(1, ri - li)
                            q_val = lq + frac * (rq - lq)
                        elif left_anchors:
                            li, lq = left_anchors[-1]
                            step = 1.0 / max(2, len(base_seq) + 1)
                            q_val = lq + min(0.25, (idx - li) * step * 0.5)
                        elif right_anchors:
                            ri, rq = right_anchors[0]
                            step = 1.0 / max(2, len(base_seq) + 1)
                            q_val = rq - min(0.25, (ri - idx) * step * 0.5)
                        else:
                            q_val = (idx + 0.5) / n_al
                        q_votes[cid].append((q_val, wg))
                        if al_ori in {"+", "-"}:
                            o_votes[cid][al_ori].append(wg)

            # Fallback for contigs never co-occurring with base_seq on any genome
            n_proj = max(1, len(projection_rank))
            for cid in missing_cids:
                if q_votes[cid]:
                    missing_q[cid] = _weighted_median(q_votes[cid])
                else:
                    # Align projection quantiles to base_seq polarity first!
                    proj_cids = sorted(
                        base_present,
                        key=lambda c: statistics.median(projection_rank.get(a, 0) for a, _ in contigs[c]),
                    )
                    p_conc = sum(
                        1
                        for i in range(len(proj_cids))
                        for j in range(i + 1, len(proj_cids))
                        if base_q[proj_cids[i]] < base_q[proj_cids[j]]
                    )
                    p_tot = len(proj_cids) * (len(proj_cids) - 1) // 2
                    p_raw = (
                        statistics.median(projection_rank.get(a, 0) for a, _ in contigs[cid]) + 0.5
                    ) / n_proj
                    missing_q[cid] = (1.0 - p_raw) if (p_tot > 0 and p_conc * 2 < p_tot) else p_raw

                w_plus = _stable_sum(o_votes[cid]["+"])
                w_minus = _stable_sum(o_votes[cid]["-"])
                if w_plus > w_minus + 1e-12:
                    missing_ori[cid] = "+"
                elif w_minus > w_plus + 1e-12:
                    missing_ori[cid] = "-"
                elif w_plus == 0.0 and w_minus == 0.0:
                    missing_ori[cid] = "unknown"
                else:
                    # Exact symmetric strand tie: preserve projection orientation if single-atom
                    missing_ori[cid] = "unknown" if len(contigs[cid]) == 1 else "+"

        all_cids = sorted(
            range(n_contigs),
            key=lambda cid: (
                round(base_q[cid] if cid in base_q else missing_q[cid], 12),
                0 if cid in base_present else 1,
                tuple(contigs[cid]),
            ),
        )
        assembled_contigs = [
            (cid, base_ori[cid] if cid in base_ori else missing_ori.get(cid, "+"))
            for cid in all_cids
        ]

    # Local Contig Orientation Polishing: catch private single-contig inversions
    # inherited from the medoid template when BOTH Sankoff parsimony and
    # phylogenetically-damped weight strictly favor flipping that contig.
    n_polished = 0
    if config.enable_contig_orientation_polish and len(assembled_contigs) >= 2:
        aligned_ori_by_cid: dict[int, dict[str, str]] = defaultdict(dict)
        for g, seq_g in dom_contig_seqs.items():
            gw = genome_weights.get(g)
            if gw is None or gw.quality_weight <= 0.0:
                continue
            dist_pol = _signed_sequence_distance(
                assembled_contigs,
                seq_g,
                contig_weights,
                order_weight=config.signed_order_weight,
                strand_weight=config.signed_strand_weight,
            )
            if dist_pol is None:
                continue
            _, pol = dist_pol
            for cid, o_g in seq_g:
                if o_g not in {"+", "-"}:
                    continue
                aligned_o = o_g if pol > 0 else _flip_ori(o_g)
                aligned_ori_by_cid[cid][g] = aligned_o

        polished_contigs: list[tuple[int, str]] = []
        for cid, cur_ori in assembled_contigs:
            obs_map = aligned_ori_by_cid.get(cid, {})
            if cur_ori not in {"+", "-"}:
                # Try resolving unknown orientation cleanly
                w_p = _stable_sum(
                    genome_weights[g].phylo_weight for g, o in obs_map.items() if o == "+"
                )
                w_m = _stable_sum(
                    genome_weights[g].phylo_weight for g, o in obs_map.items() if o == "-"
                )
                resolved_o = "+" if w_p > w_m + 1e-12 else ("-" if w_m > w_p + 1e-12 else "unknown")
                polished_contigs.append((cid, resolved_o))
                continue
            opp_ori = _flip_ori(cur_ori)
            w_keep = _stable_sum(
                genome_weights[g].phylo_weight for g, o in obs_map.items() if o == cur_ori
            )
            w_flip = _stable_sum(
                genome_weights[g].phylo_weight for g, o in obs_map.items() if o == opp_ori
            )
            if w_flip > w_keep + 1e-9:
                # Symmetric character parsimony (equal flip cost = 1.0) on the tree
                leaf_flip_states = {g: (1 if o == opp_ori else 0) for g, o in obs_map.items()}
                margin_flip, _, _ = _sankoff_binary_margin(
                    tree_root,
                    leaf_flip_states,
                    genome_weights,
                    loss_cost=1.0,
                    gain_cost=1.0,
                )
                if margin_flip > 1e-9:
                    polished_contigs.append((cid, opp_ori))
                    n_polished += 1
                    continue
            polished_contigs.append((cid, cur_ori))
        assembled_contigs = polished_contigs

    # Expand oriented contigs back into a flat signed atom sequence
    flat_atoms: list[tuple[str, str]] = []
    for cid, c_ori in assembled_contigs:
        c_atoms = contigs[cid]
        if c_ori == "-":
            flat_atoms.extend(_reverse_contig(c_atoms))
        elif c_ori == "unknown" and len(c_atoms) == 1:
            flat_atoms.append((c_atoms[0][0], "unknown"))
        else:
            flat_atoms.extend(c_atoms)

    return flat_atoms, medoid_label, {
        "n_contigs_ordered": n_contigs,
        "n_missing_contigs_inserted": n_missing,
        "n_contig_orientations_polished": n_polished,
    }


def _polarity_lock_to_projection(
    signed_atoms: list[tuple[str, str]],
    projection_atom_ids: Sequence[str],
    projection_atom_orientations: Mapping[str, str],
    atom_med_cols: Mapping[str, float],
) -> tuple[list[str], dict[str, str], str, dict[str, float]]:
    """Lock the refined block's global polarity to its projection coordinate frame."""
    new_aids = [a for a, _ in signed_atoms]
    new_oris = {a: o for a, o in signed_atoms}
    proj_rank = {a: idx for idx, a in enumerate(projection_atom_ids)}
    new_rank = {a: idx for idx, a in enumerate(new_aids)}

    conc = 0
    disc = 0
    conc_w = 0.0
    disc_w = 0.0
    for i, a in enumerate(projection_atom_ids):
        wa = atom_med_cols.get(a, 1.0)
        ra_p = proj_rank[a]
        ra_n = new_rank[a]
        for b in projection_atom_ids[i + 1 :]:
            wb = atom_med_cols.get(b, 1.0)
            delta = (ra_p - proj_rank[b]) * (ra_n - new_rank[b])
            if delta > 0:
                conc += 1
                conc_w += wa * wb
            elif delta < 0:
                disc += 1
                disc_w += wa * wb

    should_reverse = False
    if disc_w > conc_w + 1e-9:
        should_reverse = True
    elif abs(disc_w - conc_w) <= 1e-9:
        # Tie-break (including 1-atom blocks) by column-weighted strand agreement
        same_s = 0.0
        opp_s = 0.0
        for a in projection_atom_ids:
            o_p = projection_atom_orientations.get(a, "unknown")
            o_n = new_oris.get(a, "unknown")
            if o_p in {"+", "-"} and o_n in {"+", "-"}:
                w = atom_med_cols.get(a, 1.0)
                if o_p == o_n:
                    same_s += w
                else:
                    opp_s += w
        if opp_s > same_s + 1e-9:
            should_reverse = True

    polarity = "preserved"
    if should_reverse:
        new_aids.reverse()
        new_oris = {a: _flip_ori(o) for a, o in new_oris.items()}
        conc, disc = disc, conc
        conc_w, disc_w = disc_w, conc_w
        polarity = "reversed_to_projection"

    return (
        new_aids,
        new_oris,
        polarity,
        {
            "concordant": conc,
            "discordant": disc,
            "weighted_concordant": round(conc_w, 3),
            "weighted_discordant": round(disc_w, 3),
        },
    )


def refine_block_local_order(
    projection_atom_ids: Sequence[str],
    projection_atom_orientations: Mapping[str, str],
    signature: Mapping[str, str],
    *,
    by_loc: Mapping[tuple[str, str], list[tuple[int, int, str, int, str]]],
    atom_med_cols: Mapping[str, float],
    genome_weights: Mapping[str, GenomeWeightInfo],
    tree_root: TreeNode | None = None,
    polyploid_genomes: set[str] | frozenset[str] = frozenset(),
    scaffold_genomes: set[str] | frozenset[str] = frozenset(),
    config: LocalOrderConfig | None = None,
) -> BlockLocalOrderResult:
    """Refine intra-macro-block atom order and orientations for a single macro-block."""
    cfg = config or LocalOrderConfig()
    proj_ids = [str(a) for a in projection_atom_ids]
    proj_oris = {
        str(a): (
            str(projection_atom_orientations.get(a, "unknown"))
            if str(projection_atom_orientations.get(a, "unknown")) in {"+", "-"}
            else "unknown"
        )
        for a in proj_ids
    }
    if cfg.strategy == "reference" or len(proj_ids) <= 1:
        return BlockLocalOrderResult(
            atom_ids=list(proj_ids),
            atom_orientations=dict(proj_oris),
            order_ref="reference" if cfg.strategy == "reference" else "single_atom",
            polarity="preserved",
            kendall={"concordant": 0, "discordant": 0, "weighted_concordant": 0.0, "weighted_discordant": 0.0},
            audit={"strategy": cfg.strategy, "n_atoms": len(proj_ids), "status": "unchanged"},
        )

    block_atoms = set(proj_ids)
    poly_set = {str(g) for g in polyploid_genomes}
    scaf_set = {str(g) for g in scaffold_genomes}
    subchains_by_genome, atom_pos_by_genome, dominant_chrom_of = _extract_block_chains(
        block_atoms,
        {str(k): str(v) for k, v in signature.items()},
        by_loc,
        poly_set,
        cfg.min_foreign_gap_columns,
    )
    proj_rank = {a: idx for idx, a in enumerate(proj_ids)}

    if cfg.strategy in {"medoid", "weighted_medoid"}:
        # Treat every atom as a 1-atom contig and run the fixed signed medoid
        # + aligned missing-atom insertion. Plain "medoid" uses uniform diploid
        # reference weights without orientation polishing; "weighted_medoid" uses
        # damped phylogenetic/quality weights + local orientation polishing.
        if cfg.strategy == "medoid":
            eff_weights = {
                g: GenomeWeightInfo(
                    genome=gw.genome,
                    role=gw.role,
                    quality_weight=1.0 if gw.eligible_template else 0.0,
                    phylo_weight=1.0 if gw.eligible_template else 0.0,
                    eligible_template=gw.eligible_template,
                )
                for g, gw in genome_weights.items()
            }
            eff_cfg = LocalOrderConfig(
                strategy="medoid",
                clade_damping_alpha=1.0,
                min_foreign_gap_columns=cfg.min_foreign_gap_columns,
                signed_order_weight=cfg.signed_order_weight,
                signed_strand_weight=cfg.signed_strand_weight,
                enable_contig_orientation_polish=False,
            )
        else:
            eff_weights = genome_weights
            eff_cfg = cfg
        single_contigs = [[(a, "+")] for a in sorted(proj_ids)]
        flat_atoms, order_ref, ord_audit = _order_and_polish_contigs(
            single_contigs,
            subchains_by_genome,
            dominant_chrom_of,
            atom_med_cols,
            eff_weights,
            tree_root=tree_root,
            projection_rank=proj_rank,
            config=eff_cfg,
        )
        # Preserve explicit "unknown" when no genome observed a known strand;
        # otherwise fall back to projection orientation on ties.
        known_ori_atoms = {
            aid
            for g, amap in atom_pos_by_genome.items()
            if eff_weights.get(g) is not None and eff_weights[g].quality_weight > 0.0
            for aid, (_, _, ori, _) in amap.items()
            if ori in {"+", "-"}
        }
        resolved_flat = [
            (
                a,
                o
                if o in {"+", "-"}
                else (proj_oris.get(a, "unknown") if a in known_ori_atoms else "unknown"),
            )
            for a, o in flat_atoms
        ]
        new_aids, new_oris, polarity, kendall = _polarity_lock_to_projection(
            resolved_flat, proj_ids, proj_oris, atom_med_cols
        )
        return BlockLocalOrderResult(
            atom_ids=new_aids,
            atom_orientations=new_oris,
            order_ref=order_ref,
            polarity=polarity,
            kendall=kendall,
            audit={"strategy": cfg.strategy, "n_atoms": len(proj_ids), **ord_audit},
        )

    # Full "parsimony_consensus" pipeline
    adj_scores = _score_signed_adjacencies(
        subchains_by_genome,
        genome_weights,
        tree_root=tree_root,
        polyploid_genomes=poly_set,
        scaffold_genomes=scaf_set,
        config=cfg,
    )
    contigs, asm_audit = _assemble_oriented_contigs(
        proj_ids, adj_scores, has_tree=tree_root is not None
    )
    n_spliced = 0
    if cfg.enable_interval_splicing and len(contigs) >= 2:
        contigs, n_spliced = _splice_conserved_intervals(contigs, adj_scores, atom_med_cols)

    # For 1-atom contigs whose atom never appeared with a known orientation in any
    # genome, mark orientation explicitly as "unknown" (Hard Rule #4).
    known_ori_atoms: set[str] = set()
    for g, amap in atom_pos_by_genome.items():
        gw = genome_weights.get(g)
        if gw is None or gw.quality_weight <= 0.0:
            continue
        for aid, (_, _, ori, _) in amap.items():
            if ori in {"+", "-"}:
                known_ori_atoms.add(aid)

    cleaned_contigs: list[list[tuple[str, str]]] = []
    for contig in contigs:
        if len(contig) == 1 and contig[0][0] not in known_ori_atoms:
            cleaned_contigs.append([(contig[0][0], proj_oris.get(contig[0][0], "unknown"))])
        else:
            cleaned_contigs.append(contig)

    flat_atoms, order_ref, ord_audit = _order_and_polish_contigs(
        cleaned_contigs,
        subchains_by_genome,
        dominant_chrom_of,
        atom_med_cols,
        genome_weights,
        tree_root=tree_root,
        projection_rank=proj_rank,
        config=cfg,
    )
    new_aids, new_oris, polarity, kendall = _polarity_lock_to_projection(
        flat_atoms, proj_ids, proj_oris, atom_med_cols
    )
    audit = {
        "strategy": cfg.strategy,
        "n_atoms": len(proj_ids),
        "n_spliced_intervals": n_spliced,
        "n_contigs_after_splicing": len(cleaned_contigs),
        **asm_audit,
        **ord_audit,
    }
    return BlockLocalOrderResult(
        atom_ids=new_aids,
        atom_orientations=new_oris,
        order_ref=order_ref,
        polarity=polarity,
        kendall=kendall,
        audit=audit,
    )


def apply_local_order_refinement(
    records: list[dict[str, Any]],
    atoms: Sequence[Mapping[str, Any]],
    ref_genomes: Sequence[str],
    *,
    tree_root: TreeNode | None = None,
    polyploid_genomes: Iterable[str] = (),
    scaffold_genomes: Iterable[str] = (),
    basal_outgroups: Iterable[str] = (),
    noisy_genomes: Iterable[str] = (),
    strategy: str = "parsimony_consensus",
    config: LocalOrderConfig | None = None,
) -> dict[str, Any]:
    """Refine intra-macro-block ``atom_ids`` and ``atom_orientations`` on ``msu_records`` in-place.

    Designed as a minimal, zero-side-effect post-projection hook for
    :func:`pancake.ancestral.contiguous.reconstruct_contiguous_karyotypes`:
    macro-block membership, boundaries, CARs, and inter-block adjacencies are
    strictly preserved.
    """
    cfg = config or LocalOrderConfig(strategy=strategy)
    if cfg.strategy == "reference":
        return {
            "strategy": "reference",
            "n_blocks": len(records),
            "n_blocks_refined": 0,
            "genome_weights": {},
        }

    all_genomes = sorted({str(r["genome"]) for r in atoms} | {str(g) for g in ref_genomes})
    genome_weights = compute_genome_weights(
        all_genomes,
        ref_genomes,
        tree_root=tree_root,
        polyploid_genomes=polyploid_genomes,
        scaffold_genomes=scaffold_genomes,
        basal_outgroups=basal_outgroups,
        noisy_genomes=noisy_genomes,
        config=cfg,
    )
    by_loc, atom_med_cols = _index_atoms_by_locus(atoms)
    poly_set = {str(g) for g in polyploid_genomes}
    scaf_set = {str(g) for g in scaffold_genomes}

    n_refined = 0
    n_order_changed = 0
    n_ori_changed = 0
    total_spliced = 0
    total_polished = 0
    total_ties = 0

    for rec in records:
        proj_ids = list(rec.get("projection_atom_ids") or rec["atom_ids"])
        proj_oris = dict(rec.get("projection_atom_orientations") or rec.get("atom_orientations") or {})
        rec["projection_atom_ids"] = list(proj_ids)
        rec["projection_atom_orientations"] = dict(proj_oris)

        res = refine_block_local_order(
            proj_ids,
            proj_oris,
            rec.get("signature") or {},
            by_loc=by_loc,
            atom_med_cols=atom_med_cols,
            genome_weights=genome_weights,
            tree_root=tree_root,
            polyploid_genomes=poly_set,
            scaffold_genomes=scaf_set,
            config=cfg,
        )
        if res.atom_ids != proj_ids:
            n_order_changed += 1
        if res.atom_orientations != proj_oris:
            n_ori_changed += 1
        if len(proj_ids) >= 2:
            n_refined += 1
        total_spliced += int(res.audit.get("n_spliced_intervals", 0))
        total_polished += int(res.audit.get("n_contig_orientations_polished", 0))
        total_ties += int(res.audit.get("n_exact_ties_skipped", 0))

        rec["atom_ids"] = res.atom_ids
        rec["atom_orientations"] = res.atom_orientations
        rec["ancestor_order_ref"] = res.order_ref
        rec["ancestor_order_polarity"] = res.polarity
        rec["ancestor_order_kendall"] = res.kendall
        rec["local_order_audit"] = res.audit

    return {
        "strategy": cfg.strategy,
        "config": asdict(cfg),
        "n_blocks": len(records),
        "n_blocks_refined": n_refined,
        "n_blocks_order_changed_vs_projection": n_order_changed,
        "n_blocks_orientation_changed_vs_projection": n_ori_changed,
        "total_spliced_intervals": total_spliced,
        "total_contig_orientations_polished": total_polished,
        "total_exact_ties_skipped": total_ties,
        "genome_weights": {
            g: {
                "role": gw.role,
                "quality_weight": round(gw.quality_weight, 6),
                "phylo_weight": round(gw.phylo_weight, 6),
                "eligible_template": gw.eligible_template,
            }
            for g, gw in sorted(genome_weights.items())
        },
    }


__all__ = [
    "BlockLocalOrderResult",
    "GenomeWeightInfo",
    "LocalOrderConfig",
    "SUPPORTED_LOCAL_ORDER_STRATEGIES",
    "apply_local_order_refinement",
    "compute_genome_weights",
    "refine_block_local_order",
    "select_weighted_medoid_ref",
]
