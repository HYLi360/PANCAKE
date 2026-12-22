#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Evolutionary linkage & synteny-constraint biology over multigenome atoms (ARCHITECTURE §0.5, §2.5).

This module transforms any PANCAKE ``multigenome`` output directory (``atoms.tsv``,
``overlays.tsv``, ``refined_boundaries.tsv``, ``hierarchical_blocks.tsv``,
``copy_slots.tsv``, ``run_manifest.json``) plus optional observable inputs
(species tree Newick, simplified-GFF BED files, taxon-agnostic gene-annotation
tables) into statistically grounded evolutionary-genomics analyses across four
complementary pillars:

1. **Null-model conservation & synteny-constraint scoring for Atoms**:
   Exact discrete minimum-scale-conditioned broken-stick survival test
   (stars-and-bars via ``math.lgamma``) + deterministic Monte Carlo verification
   + genome-wide exponential-spacing null + physical-Mb broken-stick null (when
   BED coordinates are supplied), with Benjamini-Hochberg FDR control to detect
   statistically extreme Conserved Evolutionary Linkage Blocks (CELBs / GRB
   candidates).
2. **Phylogenetically-independent breakpoint reuse & linkage stratigraphy**:
   Separates ``observed`` local breaks from ``projected`` propagated boundaries,
   dates every focal Atom boundary along the species tree via
   ``hierarchical_blocks.tsv`` (``closure_node``, ``deepest_intact_node``,
   ``break_emergence_node``, and per-node linkage condensation curve), and
   computes exact polytomy-safe Sankoff/Fitch parsimony evolutionary transitions
   across Atom-extremity partner states with an observability-weighted
   conditional Binomial/Multinomial reuse null + BH-FDR.
3. **Backbone vs overlay local-dynamics & taxon-agnostic functional enrichment**:
   Decomposes ``overlays.tsv`` by ``micro_event`` and genomic locus density
   (exact right-tailed hypergeometric instability hotspot scan + BH-FDR) and
   provides a 100% taxon-agnostic Fisher exact enrichment engine (two-sided,
   right-tailed enriched, left-tailed depleted, exact odds ratio,
   Haldane-Anscombe log2 OR, log2 fold enrichment, BH-FDR) comparing overlays vs
   backbone Atoms and CELBs vs non-CELB backbone.
4. **Chromosome-scale structural regimes & polyploid copy retention**:
   Decomposes per-chromosome rearrangement into inter-chromosomal partner
   entropy / reciprocal 1-to-1 chromosome dominance / off-chromosome neighbor
   switching vs intra-chromosomal fragmentation and inversion rates (quantifying
   Ohno's Law chromosomes, intact stable microchromosomes, and size-regime
   correlations without hardcoding any chromosome names), plus per-genome
   polyploid multi-copy retention asymmetry and copy-slot dominance tests.

Compliance with PANCAKE Hard Rules:
- Hard Rule #1: Consumes strictly observable ``multigenome`` outputs; never
  accesses simulator ``truth/`` channels.
- Hard Rule #3: Fully deterministic given explicit ``seed`` (recorded in summary).
- Hard Rule #4: Missing optional inputs (tree, BED, annotations, overlays,
  hierarchical blocks) yield explicit ``"unknown"`` statuses rather than zeros.
- Hard Rule #5: Coordinates explicitly declare ``coordinate_system="gene_order"``
  (1-based) or ``physical_coordinate_system="bp"`` (0-based half-open).
- Hard Rule #7: Parsimony root ties and weak/insufficient regimes remain
  explicitly ``"ambiguous"`` / ``"unknown"`` (never forced).
- Hard Rule #8: All tabular inputs are read as literal UTF-8 text via
  ``csv.DictReader`` / ``pancake.multigenome._io`` (zero bare ``pd.read_csv``).
- H5: Heuristic composite scores and regime labels explicitly carry
  ``confidence_scale="uncalibrated_relative"``.
"""

from __future__ import annotations

import csv
import json
import math
import re
import statistics
from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import binom, binomtest, fisher_exact, hypergeom, mannwhitneyu, spearmanr

from pancake.multigenome._io import (
    open_text_auto,
    read_json_auto,
    read_tsv_auto,
    resolve_output_path,
    write_json_hashed,
    write_tsv_hashed,
)
from pancake.multigenome.assembly_qc import detect_panel_scaffold_genomes
from pancake.multigenome.tree import SpeciesTree

UNKNOWN = "unknown"
CONFIDENCE_SCALE = "uncalibrated_relative"

MICRO_EVENT_TYPES: tuple[str, ...] = (
    "micro_inversion",
    "transposed_insertion",
    "paralog_shadow",
    "breakpoint_region_residue",
    "unclassified_overlay",
)


# ---------------------------------------------------------------------------
# Configuration & Record Dataclasses
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class LinkageBiologyConfig:
    """Configuration for evolutionary linkage and synteny-constraint analysis."""

    fdr_alpha: float = 0.05
    n_mc_replicates: int = 2000
    celb_min_breadth: float = 0.50
    overlay_window_genes: int = 100
    min_category_genes: int = 3
    exclude_scaffold_comparators: bool = True
    exclude_basal_outgroups_in_chr_regimes: bool = True
    auto_discover_tree: bool = True
    min_polyploid_group_size: int = 5
    include_micro_event_enrichment: bool = True


@dataclass
class AtomConservationRecord:
    """Conservation, phylogenetic breadth, and null-model CELB statistics for one Atom family."""

    atom_id: str
    n_genomes: int
    total_genomes: int
    genome_fraction: float
    n_instances: int
    mean_copy_per_carrier: float
    max_copy_in_panel: int
    n_multi_copy_genomes: int
    single_copy_fraction: float
    consensus_n_columns: int
    median_n_columns: float
    phylo_diversity: float | str
    pd_fraction: float | str
    n_root_clades: int | str
    mrca_node: str
    spans_basal_outgroup: str
    focal_genome: str
    focal_chromosome: str
    focal_instance_id: str
    focal_n_columns: int | str
    focal_start_order: int | str
    focal_end_order: int | str
    focal_gene_span: int | str
    focal_column_density: float | str
    coordinate_system: str
    focal_start_bp: int | str
    focal_end_bp: int | str
    focal_span_bp: int | str
    focal_span_mb: float | str
    focal_cols_per_mb: float | str
    relative_intergenic_expansion: float | str
    physical_coordinate_system: str
    chr_atom_count: int | str
    chr_total_columns: int | str
    min_scale_k: int
    p_chr_broken_stick: float | str
    q_chr_bh: float | str
    p_mc_broken_stick: float | str
    p_genome_exp: float | str
    q_genome_bh: float | str
    p_chr_mb_broken_stick: float | str
    q_chr_mb_bh: float | str
    conservation_score: float
    confidence_scale: str
    celb_status: str
    null_model_status: str


@dataclass
class BreakpointReuseRecord:
    """Phylogenetically-independent breakpoint reuse statistics for one Atom extremity."""

    extremity_id: str
    atom_id: str
    end: str
    n_carrier_genomes: int
    carrier_pd_fraction: float | str
    n_distinct_partners: int
    n_non_terminal_partners: int
    partner_states: tuple[str, ...]
    n_observed_refined_genomes: int | str
    n_projected_refined_genomes: int | str
    n_observed_independent_clades: int | str
    n_parsimony_transitions: int | str
    n_independent_clades: int | str
    root_state_ambiguity: str
    excess_reuse_transitions: int | str
    p_reuse_exact: float | str
    q_reuse_bh: float | str
    p_reuse_mc: float | str
    reuse_class: str
    focal_genome: str
    focal_chromosome: str
    focal_boundary_order: int | str
    coordinate_system: str
    focal_boundary_bp: int | str
    physical_coordinate_system: str
    focal_refined_status: str


@dataclass
class BoundaryStratigraphyRecord:
    """Tree-dated linkage stratigraphy for one adjacent Atom boundary in the focal genome."""

    genome: str
    chromosome: str
    left_atom_id: str
    right_atom_id: str
    left_instance_id: str
    right_instance_id: str
    left_extremity: str
    right_extremity: str
    left_end_order: int
    right_start_order: int
    order_gap: int
    coordinate_system: str
    refined_boundary_status: str
    refined_left_order: int | str
    refined_right_order: int | str
    refined_width: int | str
    left_end_bp: int | str
    right_start_bp: int | str
    gap_bp: int | str
    physical_coordinate_system: str
    closure_node: str
    deepest_intact_node: str
    break_emergence_node: str
    n_intact_ancestors: int | str
    total_lineage_ancestors: int | str
    linkage_age_fraction: float | str
    extremity_reuse_class_left: str
    extremity_reuse_class_right: str
    max_extremity_transitions: int | str


@dataclass
class NodeCondensationRecord:
    """Per-node linkage condensation metrics across the species tree."""

    node_id: str
    is_root: bool
    n_leaves: int
    clade_pd: float | str
    pd_fraction: float | str
    atom_instances: int
    hierarchical_instances: int
    hierarchical_blocks: int
    atom_boundaries: int
    closed_boundaries: int
    open_boundaries: int
    boundary_closure_fraction: float
    condensation_ratio: float
    median_atoms_per_hb: float
    max_atoms_per_hb: int
    focal_in_clade: bool
    focal_hierarchical_instances: int | str
    focal_closed_boundaries: int | str
    focal_max_atoms_in_hb: int | str


@dataclass
class OverlayWindowHotspotRecord:
    """Genomic window local-instability / overlay enrichment record."""

    genome: str
    chromosome: str
    window_start_order: int
    window_end_order: int
    coordinate_system: str
    window_start_bp: int | str
    window_end_bp: int | str
    physical_coordinate_system: str
    n_backbone_genes: int
    n_overlay_genes: int
    overlay_fraction: float
    n_micro_inversion: int
    n_transposed_insertion: int
    n_paralog_shadow: int
    n_breakpoint_region_residue: int
    n_unclassified_overlay: int
    expected_overlay_rate: float
    fold_enrichment: float
    p_hotspot_exact: float
    q_hotspot_bh: float
    is_hotspot: bool


@dataclass
class FunctionalEnrichmentRecord:
    """Taxon-agnostic exact Fisher enrichment result for one category and contrast."""

    contrast: str
    category: str
    n_target_in_cat: int
    n_target_not_in_cat: int
    n_bg_in_cat: int
    n_bg_not_in_cat: int
    target_fraction: float
    bg_fraction: float
    fold_enrichment: float
    log2_fold_enrichment: float | str
    odds_ratio: float | str
    log2_odds_ratio_ha: float
    p_two_sided: float
    q_two_sided_bh: float
    p_enriched: float
    q_enriched_bh: float
    p_depleted: float
    q_depleted_bh: float
    direction: str


@dataclass
class ChromosomeRegimeRecord:
    """Inter- vs intra-chromosomal rearrangement decomposition for one focal chromosome."""

    genome: str
    chromosome: str
    n_atoms: int
    total_columns: int
    mean_cols_per_atom: float
    median_cols_per_atom: float
    max_atom_cols: int
    atoms_per_100_cols: float
    span_mb: float | str
    atoms_per_mb: float | str
    n_comparators_used: int
    n_draft_comparators_excluded: int
    inter_chr_partner_entropy: float | str
    inter_chr_partner_entropy_clade_weighted: float | str
    effective_partner_chromosomes: float | str
    forward_dominance: float | str
    reciprocal_dominance: float | str
    inter_chr_switch_rate: float | str
    intra_chr_rearrangement_rate: float | str
    intra_to_inter_ratio: float | str
    inter_conservation_zscore: float | str
    regime_class: str
    confidence_scale: str


@dataclass
class GenomePolyploidRetentionRecord:
    """Per-genome copy-number retention & biased-fractionation statistics."""

    genome: str
    n_atom_families: int
    n_atom_instances: int
    mean_copy_number: float
    max_copy_number: int
    n_single_copy_families: int
    n_multi_copy_families: int
    multi_copy_family_fraction: float
    copy_histogram: dict[str, int]
    median_cols_multi_copy: float | str
    median_cols_single_copy: float | str
    p_copy_length_mwu: float | str
    median_breadth_multi_copy: float | str
    median_breadth_single_copy: float | str
    p_copy_breadth_mwu: float | str
    mean_homeolog_asymmetry: float | str
    asymmetric_family_fraction: float | str
    copy_slot_dominance_status: str
    copy_slot_dominance_p: float | str
    dominant_copy_slot: str


@dataclass
class LinkageBiologyResult:
    """Complete structured output of :func:`analyze_linkage_biology`."""

    run_dir: str
    focal_genome: str
    focal_genome_selection: str
    seed: int
    tree_source: str
    bed_status: str
    annotation_status: str
    overlay_status: str
    hierarchical_status: str
    config: LinkageBiologyConfig
    panel_summary: dict[str, Any] = field(default_factory=dict)
    atom_conservation: list[AtomConservationRecord] = field(default_factory=list)
    breakpoint_reuse: list[BreakpointReuseRecord] = field(default_factory=list)
    boundary_stratigraphy: list[BoundaryStratigraphyRecord] = field(default_factory=list)
    node_condensation: list[NodeCondensationRecord] = field(default_factory=list)
    overlay_summary: dict[str, Any] = field(default_factory=dict)
    overlay_hotspots: list[OverlayWindowHotspotRecord] = field(default_factory=list)
    functional_enrichment: list[FunctionalEnrichmentRecord] = field(default_factory=list)
    chromosome_regimes: list[ChromosomeRegimeRecord] = field(default_factory=list)
    polyploid_retention: list[GenomePolyploidRetentionRecord] = field(default_factory=list)

    def to_summary_dict(self) -> dict[str, Any]:
        """Return a concise, JSON-serializable summary payload."""
        top_celbs = [
            asdict(r)
            for r in self.atom_conservation
            if r.celb_status == "celb_candidate"
        ][:25]
        top_hotspots = [
            asdict(r)
            for r in self.breakpoint_reuse
            if r.reuse_class == "breakpoint_reuse_hotspot"
        ][:25]
        top_ov_hotspots = [
            asdict(r) for r in self.overlay_hotspots if r.is_hotspot
        ][:25]
        sig_enrich = [
            asdict(r)
            for r in self.functional_enrichment
            if isinstance(r.q_two_sided_bh, (int, float))
            and r.q_two_sided_bh <= self.config.fdr_alpha
        ][:50]
        return {
            "schema_version": "linkage_biology_v1",
            "run_dir": self.run_dir,
            "focal_genome": self.focal_genome,
            "focal_genome_selection": self.focal_genome_selection,
            "seed": self.seed,
            "deterministic": True,
            "confidence_scale": CONFIDENCE_SCALE,
            "input_status": {
                "tree_source": self.tree_source,
                "bed_status": self.bed_status,
                "annotation_status": self.annotation_status,
                "overlay_status": self.overlay_status,
                "hierarchical_status": self.hierarchical_status,
            },
            "config": asdict(self.config),
            "panel_summary": self.panel_summary,
            "overlay_summary": self.overlay_summary,
            "node_condensation": [asdict(r) for r in self.node_condensation],
            "chromosome_regimes": [asdict(r) for r in self.chromosome_regimes],
            "polyploid_retention": [asdict(r) for r in self.polyploid_retention],
            "top_celb_candidates": top_celbs,
            "top_breakpoint_reuse_hotspots": top_hotspots,
            "top_overlay_hotspots": top_ov_hotspots,
            "significant_functional_enrichment": sig_enrich,
            "counts": {
                "atom_conservation": len(self.atom_conservation),
                "celb_candidates": sum(
                    r.celb_status == "celb_candidate" for r in self.atom_conservation
                ),
                "breakpoint_reuse_extremities": len(self.breakpoint_reuse),
                "breakpoint_reuse_hotspots": sum(
                    r.reuse_class == "breakpoint_reuse_hotspot"
                    for r in self.breakpoint_reuse
                ),
                "boundary_stratigraphy": len(self.boundary_stratigraphy),
                "node_condensation": len(self.node_condensation),
                "overlay_windows": len(self.overlay_hotspots),
                "overlay_hotspots": sum(r.is_hotspot for r in self.overlay_hotspots),
                "functional_enrichment_tests": len(self.functional_enrichment),
                "chromosome_regimes": len(self.chromosome_regimes),
                "polyploid_retention": len(self.polyploid_retention),
            },
        }

    def write(
        self, outdir: str | Path, *, gzip_outputs: bool = False
    ) -> dict[str, tuple[str, int]]:
        """Write deterministic TSV tables and JSON summary to ``outdir``."""
        return write_linkage_biology(self, outdir, gzip_outputs=gzip_outputs)


# ---------------------------------------------------------------------------
# Pure Statistical Primitives
# ---------------------------------------------------------------------------


def benjamini_hochberg(p_values: Sequence[float | str | None]) -> list[float | str]:
    """Benjamini-Hochberg step-up FDR q-values preserving ``"unknown"`` slots."""
    valid: list[tuple[int, float]] = []
    for idx, val in enumerate(p_values):
        if isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(val):
            clamped = min(1.0, max(0.0, float(val)))
            valid.append((idx, clamped))
    out: list[float | str] = [UNKNOWN] * len(p_values)
    m = len(valid)
    if m == 0:
        return out
    valid.sort(key=lambda pair: (pair[1], pair[0]))
    running_min = 1.0
    for rank_rev in range(m, 0, -1):
        idx, pval = valid[rank_rev - 1]
        qval = min(running_min, (m * pval) / rank_rev)
        running_min = min(1.0, qval)
        out[idx] = running_min
    return out


def broken_stick_discrete_sf(
    length: int, total_length: int, n_pieces: int, min_piece: int = 0
) -> float | None:
    """Exact discrete stars-and-bars minimum-scale-conditioned broken-stick survival P(L >= length).

    Under uniform random allocation of ``N = total_length - n_pieces * min_piece``
    excess units across ``n_pieces`` pieces each of size ``>= min_piece``:

        P(Y >= y | N, m) = C(N - y + m - 1, m - 1) / C(N + m - 1, m - 1)

    Returns ``None`` when ``n_pieces < 2`` or ``N <= 0`` (degenerate null).
    """
    if n_pieces < 2:
        return None
    n_excess = int(total_length) - int(n_pieces) * int(min_piece)
    if n_excess <= 0:
        return None
    y = int(length) - int(min_piece)
    if y <= 0:
        return 1.0
    if y > n_excess:
        return 0.0
    m = int(n_pieces)
    log_p = (
        math.lgamma(n_excess - y + m)
        - math.lgamma(n_excess - y + 1)
        - math.lgamma(n_excess + m)
        + math.lgamma(n_excess + 1)
    )
    return min(1.0, max(0.0, math.exp(log_p)))


def broken_stick_continuous_sf(
    length: float, total_length: float, n_pieces: int, min_piece: float = 0.0
) -> float | None:
    """Exact continuous broken-stick survival probability ``(1 - y / N)^(m - 1)``."""
    if n_pieces < 2:
        return None
    n_excess = float(total_length) - float(n_pieces) * float(min_piece)
    if n_excess <= 0.0:
        return None
    y = float(length) - float(min_piece)
    if y <= 0.0:
        return 1.0
    if y >= n_excess:
        return 0.0
    return min(1.0, max(0.0, (1.0 - y / n_excess) ** (n_pieces - 1)))


def _mc_broken_stick_pvalues(
    lengths: Sequence[int],
    total_length: int,
    min_piece: int,
    n_mc: int,
    rng: np.random.Generator,
) -> list[float | str]:
    """Deterministic Monte Carlo marginal broken-stick p-values for one chromosome."""
    m = len(lengths)
    if m < 2 or n_mc <= 0:
        return [UNKNOWN] * m
    n_excess = int(total_length) - m * int(min_piece)
    if n_excess <= 0:
        return [UNKNOWN] * m
    # Exact continuous Dirichlet(1, ..., 1) broken-stick draws for piece 0
    # (all m pieces are exchangeable, so piece 0 has the exact marginal Beta(1, m-1) law;
    # sampling Beta(1, m-1) directly is O(n_mc) instead of O(n_mc * m) and exact!).
    u = rng.beta(1.0, float(m - 1), size=n_mc)
    sim_excess = u * float(n_excess)
    out: list[float | str] = []
    for ell in lengths:
        y = float(ell - min_piece)
        if y <= 0.0:
            out.append(1.0)
        else:
            count = int(np.sum(sim_excess >= y))
            out.append((1.0 + count) / (1.0 + n_mc))
    return out


def sankoff_unit_parsimony(
    species_tree: SpeciesTree,
    leaf_states: Mapping[str, frozenset[str]],
) -> dict[str, Any]:
    """Exact polytomy-safe unit-cost Sankoff/Fitch parsimony on a rooted SpeciesTree.

    Parameters
    ----------
    species_tree:
        Rooted species tree (supports arbitrary polytomies).
    leaf_states:
        Mapping ``genome -> frozenset of observed character states`` for active
        (non-missing) leaves.  Genomes absent from ``leaf_states`` (or mapped to
        an empty set) are treated as missing ``?`` and contribute zero transitions.

    Returns
    -------
    dict with keys:
        - ``min_transitions``: exact minimum evolutionary state transitions (``int``)
        - ``n_independent_clades``: minimum count of phylogenetically disjoint
          transition branches across optimal root assignments (``int``)
        - ``min_derived_clade_size``: smallest leaf-set size below a single
          transition edge when ``min_transitions == 1`` (``int | None``)
        - ``max_derived_clade_size``: largest leaf-set size below a transition
          edge (``int | None``)
        - ``root_state_ambiguity``: ``"unique" | "ambiguous" | "unknown"``
        - ``optimal_root_states``: sorted tuple of optimal states at the active MRCA
    """
    alphabet = sorted({s for states in leaf_states.values() for s in states})
    if not alphabet:
        return {
            "min_transitions": 0,
            "n_independent_clades": 0,
            "min_derived_clade_size": None,
            "max_derived_clade_size": None,
            "root_state_ambiguity": UNKNOWN,
            "optimal_root_states": (),
        }
    if len(alphabet) == 1:
        return {
            "min_transitions": 0,
            "n_independent_clades": 0,
            "min_derived_clade_size": None,
            "max_derived_clade_size": None,
            "root_state_ambiguity": "unique",
            "optimal_root_states": (alphabet[0],),
        }

    inf = 10**9
    cost: dict[int, dict[str, int]] = {}
    min_cost: dict[int, int] = {}
    active_leaves_of: dict[int, int] = {}
    active_children: dict[int, list[Any]] = {}

    for node in species_tree.root.traverse("postorder"):
        nid = id(node)
        if node.is_leaf():
            sts = leaf_states.get(node.name)
            if not sts:
                continue
            c_map = {s: (0 if s in sts else inf) for s in alphabet}
            cost[nid] = c_map
            min_cost[nid] = 0
            active_leaves_of[nid] = 1
            active_children[nid] = []
        else:
            act_ch = [ch for ch in node.children if id(ch) in cost]
            if not act_ch:
                continue
            active_children[nid] = act_ch
            active_leaves_of[nid] = sum(active_leaves_of[id(ch)] for ch in act_ch)
            c_map = {}
            best = inf
            for s in alphabet:
                tot = 0
                for ch in act_ch:
                    cid = id(ch)
                    stay = cost[cid][s]
                    switch = min_cost[cid] + 1
                    tot += stay if stay <= switch else switch
                c_map[s] = tot
                if tot < best:
                    best = tot
            cost[nid] = c_map
            min_cost[nid] = best

    root_id = id(species_tree.root)
    if root_id not in cost:
        return {
            "min_transitions": 0,
            "n_independent_clades": 0,
            "min_derived_clade_size": None,
            "max_derived_clade_size": None,
            "root_state_ambiguity": UNKNOWN,
            "optimal_root_states": (),
        }

    opt_cost = min_cost[root_id]
    opt_roots = tuple(sorted(s for s, val in cost[root_id].items() if val == opt_cost))
    ambiguity = "unique" if len(opt_roots) == 1 else "ambiguous"

    # Top-down transition branch enumeration for each optimal root state.
    # For Hard Rule #7 conservatism on ties, take the minimum number of disjoint
    # transition clades across optimal root assignments.
    best_indep_clades: int | None = None
    min_branch_leaves: int | None = None
    max_branch_leaves: int | None = None

    for root_state in opt_roots:
        transition_nodes: list[Any] = []
        stack: list[tuple[Any, str]] = [(species_tree.root, root_state)]
        while stack:
            node, parent_state = stack.pop()
            for ch in active_children.get(id(node), ()):
                cid = id(ch)
                stay_c = cost[cid][parent_state]
                min_c = min_cost[cid]
                if stay_c <= min_c:
                    stack.append((ch, parent_state))
                else:
                    # Transition occurs on edge node -> ch.
                    # Choose lexicographically first optimal child state for determinism.
                    ch_state = min(s for s, val in cost[cid].items() if val == min_c)
                    transition_nodes.append(ch)
                    stack.append((ch, ch_state))
        n_clades = len(transition_nodes)
        if best_indep_clades is None or n_clades < best_indep_clades:
            best_indep_clades = n_clades
        if transition_nodes:
            leaf_counts = [active_leaves_of[id(n)] for n in transition_nodes]
            lo, hi = min(leaf_counts), max(leaf_counts)
            min_branch_leaves = lo if min_branch_leaves is None else min(min_branch_leaves, lo)
            max_branch_leaves = hi if max_branch_leaves is None else max(max_branch_leaves, hi)

    return {
        "min_transitions": int(opt_cost),
        "n_independent_clades": int(best_indep_clades or 0),
        "min_derived_clade_size": min_branch_leaves,
        "max_derived_clade_size": max_branch_leaves,
        "root_state_ambiguity": ambiguity,
        "optimal_root_states": opt_roots,
    }


def _count_observed_independent_clades(
    species_tree: SpeciesTree,
    carriers: set[str],
    observed_genomes: set[str],
) -> int:
    """Count phylogenetically independent clades carrying ``observed`` breaks.

    Evaluates exact unit-cost Sankoff parsimony on the binary character
    ``{"obs", "no"}`` over ``carriers`` and counts ``"no" -> "obs"`` gain edges
    plus 1 if the optimal root state itself is ``"obs"`` (minimized across
    optimal root states for Hard Rule #7 conservatism):

    - ``observed_genomes == empty`` -> ``0``
    - All carriers ``"obs"`` -> ``1`` (single crown clade, never ``0``)
    - 19/20 carriers ``"obs"`` with 1 ``"no"`` loss -> ``1`` (losses do not
      inflate gain count)
    - Dense single-clade ``"obs"`` (e.g. 5 rodents) -> ``1``
    - ``k`` disjoint clades ``"obs"`` -> ``k``
    """
    active_obs = observed_genomes & carriers
    if not active_obs:
        return 0
    if len(active_obs) == len(carriers):
        return 1

    inf = 10**9
    cost: dict[int, tuple[int, int]] = {}  # (cost_if_no, cost_if_obs)
    active_children: dict[int, list[Any]] = {}
    for node in species_tree.root.traverse("postorder"):
        nid = id(node)
        if node.is_leaf():
            if node.name not in carriers:
                continue
            cost[nid] = (inf, 0) if node.name in active_obs else (0, inf)
            active_children[nid] = []
        else:
            act_ch = [ch for ch in node.children if id(ch) in cost]
            if not act_ch:
                continue
            active_children[nid] = act_ch
            c0 = sum(min(cost[id(ch)][0], cost[id(ch)][1] + 1) for ch in act_ch)
            c1 = sum(min(cost[id(ch)][1], cost[id(ch)][0] + 1) for ch in act_ch)
            cost[nid] = (c0, c1)

    root_id = id(species_tree.root)
    if root_id not in cost:
        return 0
    c0_r, c1_r = cost[root_id]
    # Prefer ancestral "no" (unbroken) at the root unless ancestral "obs" is
    # strictly more parsimonious (c1_r < c0_r), preventing ties from fabricating
    # a root origin plus multiple secondary losses.
    root_st = 1 if c1_r < c0_r else 0
    gains = 1 if root_st == 1 else 0
    stack: list[tuple[Any, int]] = [(species_tree.root, root_st)]
    while stack:
        node, p_st = stack.pop()
        for ch in active_children.get(id(node), ()):
            cid = id(ch)
            c0, c1 = cost[cid]
            stay_c = c0 if p_st == 0 else c1
            flip_c = (c1 if p_st == 0 else c0) + 1
            if stay_c <= flip_c:
                ch_st = p_st
            else:
                ch_st = 1 - p_st
                if p_st == 0 and ch_st == 1:
                    gains += 1
            stack.append((ch, ch_st))
    return int(gains)


def fisher_enrichment_table(
    target_genes: set[str],
    background_genes: set[str],
    gene_to_categories: Mapping[str, set[str]],
    *,
    contrast: str,
    min_category_genes: int = 3,
) -> list[FunctionalEnrichmentRecord]:
    """Exact 2x2 Fisher test + odds ratio + log2 fold enrichment + BH-FDR.

    ``target_genes`` and ``background_genes`` are evaluated over their disjoint
    set difference (any gene present in both is excluded from background so the
    2x2 contingency table is strictly disjoint).
    """
    target = set(target_genes)
    bg = set(background_genes) - target
    universe = target | bg
    if not target or not bg:
        return []

    cat_members: dict[str, set[str]] = defaultdict(set)
    for gid in universe:
        for cat in gene_to_categories.get(gid, ()):
            cat_members[cat].add(gid)

    eligible_cats = sorted(
        cat for cat, members in cat_members.items() if len(members) >= min_category_genes
    )
    if not eligible_cats:
        return []

    n_target = len(target)
    n_bg = len(bg)
    n_total = n_target + n_bg

    raw_rows: list[dict[str, Any]] = []
    for cat in eligible_cats:
        members = cat_members[cat]
        a = len(target & members)
        b = n_target - a
        c = len(bg & members)
        d = n_bg - c
        table = [[a, b], [c, d]]
        or_val, p_two = fisher_exact(table, alternative="two-sided")
        _, p_gt = fisher_exact(table, alternative="greater")
        _, p_lt = fisher_exact(table, alternative="less")

        target_frac = a / n_target
        bg_frac = c / n_bg
        univ_frac = (a + c) / n_total
        fold = (target_frac / univ_frac) if univ_frac > 0.0 else 0.0
        log2_fold: float | str = math.log2(fold) if fold > 0.0 else UNKNOWN
        or_out: float | str = (
            float(or_val) if math.isfinite(float(or_val)) else "inf"
        )
        or_ha = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
        log2_or_ha = math.log2(or_ha)
        direction = (
            "enriched"
            if target_frac > bg_frac
            else "depleted"
            if target_frac < bg_frac
            else "neutral"
        )
        raw_rows.append(
            {
                "category": cat,
                "a": a,
                "b": b,
                "c": c,
                "d": d,
                "target_frac": target_frac,
                "bg_frac": bg_frac,
                "fold": fold,
                "log2_fold": log2_fold,
                "or_out": or_out,
                "log2_or_ha": log2_or_ha,
                "p_two": float(p_two),
                "p_gt": float(p_gt),
                "p_lt": float(p_lt),
                "direction": direction,
            }
        )

    q_two = benjamini_hochberg([r["p_two"] for r in raw_rows])
    q_gt = benjamini_hochberg([r["p_gt"] for r in raw_rows])
    q_lt = benjamini_hochberg([r["p_lt"] for r in raw_rows])

    records: list[FunctionalEnrichmentRecord] = []
    for row, qt, qg, ql in zip(raw_rows, q_two, q_gt, q_lt):
        records.append(
            FunctionalEnrichmentRecord(
                contrast=contrast,
                category=row["category"],
                n_target_in_cat=row["a"],
                n_target_not_in_cat=row["b"],
                n_bg_in_cat=row["c"],
                n_bg_not_in_cat=row["d"],
                target_fraction=round(row["target_frac"], 6),
                bg_fraction=round(row["bg_frac"], 6),
                fold_enrichment=round(row["fold"], 6),
                log2_fold_enrichment=(
                    round(row["log2_fold"], 6)
                    if isinstance(row["log2_fold"], float)
                    else row["log2_fold"]
                ),
                odds_ratio=(
                    round(row["or_out"], 6)
                    if isinstance(row["or_out"], float)
                    else row["or_out"]
                ),
                log2_odds_ratio_ha=round(row["log2_or_ha"], 6),
                p_two_sided=row["p_two"],
                q_two_sided_bh=float(qt),
                p_enriched=row["p_gt"],
                q_enriched_bh=float(qg),
                p_depleted=row["p_lt"],
                q_depleted_bh=float(ql),
                direction=row["direction"],
            )
        )
    records.sort(key=lambda r: (r.q_two_sided_bh, r.p_two_sided, r.category))
    return records


# ---------------------------------------------------------------------------
# Internal Loaders (100% Literal Text per Hard Rule #8)
# ---------------------------------------------------------------------------


def _parse_gene_list(raw: str) -> list[str]:
    """Extract literal gene IDs from JSON-encoded ``[[genome, gene_id], ...]``."""
    if not raw:
        return []
    parsed = json.loads(raw)
    out: list[str] = []
    for item in parsed:
        if isinstance(item, (list, tuple)) and len(item) >= 2:
            out.append(str(item[1]))
        else:
            out.append(str(item))
    return out


def _load_bed_coords(
    bed_source: str | Path, focal_genome: str
) -> tuple[dict[str, tuple[str, int, int, int]], dict[tuple[str, int], tuple[str, int, int]], str]:
    """Load literal-text 0-based half-open BED coordinates for ``focal_genome``.

    Returns ``(gene_to_coord, chr_order_to_coord, status)`` where:
    - ``gene_to_coord[gene_id] = (chr, start_bp, end_bp, order)``
    - ``chr_order_to_coord[(chr, order)] = (gene_id, start_bp, end_bp)``
    """
    src = Path(bed_source)
    bed_path: Path | None = None
    if src.is_file():
        bed_path = src
    elif src.is_dir():
        for cand in (
            src / f"{focal_genome}.bed",
            src / f"{focal_genome}.bed.gz",
            src / f"{focal_genome}.tsv",
            src / f"{focal_genome}.tsv.gz",
        ):
            if cand.is_file():
                bed_path = cand
                break
    if bed_path is None:
        return {}, {}, UNKNOWN

    gene_coords: dict[str, tuple[str, int, int, int]] = {}
    order_coords: dict[tuple[str, int], tuple[str, int, int]] = {}
    with open_text_auto(bed_path) as handle:
        first_line = ""
        for line in handle:
            if line.strip() and not line.lstrip().startswith("#"):
                first_line = line
                break
        if not first_line:
            return {}, {}, UNKNOWN
        header_tokens = [tok.strip() for tok in first_line.rstrip("\r\n").split("\t")]
        has_header = "gene_id" in header_tokens or "chr" in header_tokens
        if has_header:
            cols = header_tokens
            idx_chr = cols.index("chr") if "chr" in cols else 0
            idx_gid = cols.index("gene_id") if "gene_id" in cols else 1
            idx_start = cols.index("start") if "start" in cols else 2
            idx_end = cols.index("end") if "end" in cols else 3
            idx_order = cols.index("order") if "order" in cols else (5 if len(cols) >= 6 else -1)
        else:
            idx_chr, idx_gid, idx_start, idx_end = 0, 1, 2, 3
            idx_order = 5 if len(header_tokens) >= 6 else -1
            # Process first line as data row
            fields = header_tokens
            if len(fields) >= 4:
                ch = fields[idx_chr]
                gid = fields[idx_gid]
                st = int(fields[idx_start])
                en = int(fields[idx_end])
                od = int(fields[idx_order]) if idx_order >= 0 and len(fields) > idx_order else 1
                gene_coords[gid] = (ch, st, en, od)
                order_coords[(ch, od)] = (gid, st, en)

        per_chr_counter: Counter[str] = Counter()
        if not has_header and gene_coords:
            for ch, _, _, _ in gene_coords.values():
                per_chr_counter[ch] += 1

        for line in handle:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 4:
                continue
            ch = fields[idx_chr]
            gid = fields[idx_gid]
            st = int(fields[idx_start])
            en = int(fields[idx_end])
            if idx_order >= 0 and len(fields) > idx_order and fields[idx_order] != "":
                od = int(fields[idx_order])
            else:
                per_chr_counter[ch] += 1
                od = per_chr_counter[ch]
            gene_coords[gid] = (ch, st, en, od)
            order_coords[(ch, od)] = (gid, st, en)

    return gene_coords, order_coords, ("loaded" if gene_coords else UNKNOWN)


def _load_annotations(
    annotation_tsv: str | Path,
    focal_genome: str,
    *,
    category_rules: Sequence[tuple[str, str]] | Mapping[str, str] | None = None,
    gene_col: str | None = None,
    category_col: str | None = None,
    genome_col: str | None = None,
    delimiter: str = ";",
) -> tuple[dict[str, set[str]], str]:
    """Load taxon-agnostic ``gene_id -> set[category]`` mapping as literal text."""
    path = resolve_output_path(Path(annotation_tsv))
    if path is None:
        return {}, UNKNOWN

    compiled_rules: list[tuple[str, re.Pattern[str]]] | None = None
    if category_rules is not None:
        items = (
            list(category_rules.items())
            if isinstance(category_rules, Mapping)
            else list(category_rules)
        )
        compiled_rules = [(str(label), re.compile(str(pat))) for label, pat in items]

    gene_to_cats: dict[str, set[str]] = defaultdict(set)
    with open_text_auto(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            return {}, UNKNOWN
        fields = list(reader.fieldnames)

        g_col = gene_col or next(
            (c for c in ("gene_id", "gene", "id", "protein_id") if c in fields),
            None,
        )
        if g_col is None:
            raise ValueError(
                f"annotation_tsv {annotation_tsv} missing gene ID column; "
                f"found columns {fields!r} (pass annotation_gene_col=...)"
            )
        cat_candidates = (
            ("gene_symbol", "symbol", "category", "family", "gene_family", "term", "go_term", "go_terms", "group")
            if compiled_rules is not None
            else ("category", "family", "gene_family", "term", "go_term", "go_terms", "function", "pathway", "class", "group", "gene_symbol", "symbol")
        )
        c_col = category_col or next((c for c in cat_candidates if c in fields), None)
        if c_col is None:
            raise ValueError(
                f"annotation_tsv {annotation_tsv} missing category/symbol column; "
                f"found columns {fields!r} (pass annotation_category_col=...)"
            )
        gn_col = genome_col or next(
            (c for c in ("genome", "species") if c in fields),
            None,
        )

        for row in reader:
            if gn_col is not None:
                row_genome = row.get(gn_col, "")
                if row_genome and row_genome != focal_genome:
                    continue
            gid = row.get(g_col, "")
            raw_val = row.get(c_col, "")
            if not gid or not raw_val:
                continue
            if compiled_rules is not None:
                matched = False
                for label, rx in compiled_rules:
                    if rx.search(raw_val):
                        gene_to_cats[gid].add(label)
                        matched = True
                        break
                if not matched:
                    gene_to_cats[gid].add("Other")
            else:
                tokens = raw_val.split(delimiter) if delimiter else [raw_val]
                for tok in tokens:
                    clean = tok.strip()
                    if clean:
                        gene_to_cats[gid].add(clean)

    return dict(gene_to_cats), ("loaded" if gene_to_cats else UNKNOWN)


def _resolve_species_tree(
    tree_newick: str | Path | None,
    run_path: Path,
    genomes: Sequence[str],
    *,
    auto_discover: bool = True,
) -> tuple[SpeciesTree | None, str]:
    """Resolve optional ``SpeciesTree`` from explicit input or run metadata."""
    if tree_newick is not None:
        if isinstance(tree_newick, Path):
            text = tree_newick.read_text(encoding="utf-8").strip()
            return SpeciesTree.from_newick(text, genomes), "explicit_file"
        raw = str(tree_newick).strip()
        if raw and "(" not in raw and not raw.endswith(";") and Path(raw).is_file():
            text = Path(raw).read_text(encoding="utf-8").strip()
            return SpeciesTree.from_newick(text, genomes), "explicit_file"
        return SpeciesTree.from_newick(raw, genomes), "explicit_newick"

    if not auto_discover:
        return None, UNKNOWN

    manifest_path = resolve_output_path(run_path / "run_manifest.json")
    if manifest_path is not None:
        try:
            manifest = read_json_auto(manifest_path)
            nwk = (manifest.get("parameters") or {}).get("tree_newick")
            if nwk:
                return SpeciesTree.from_newick(str(nwk), genomes), "run_manifest"
        except Exception:
            pass

    hb_json_path = resolve_output_path(run_path / "hierarchical_blocks.json")
    if hb_json_path is not None:
        try:
            hb_data = read_json_auto(hb_json_path)
            nwk = hb_data.get("tree_newick")
            if nwk:
                return SpeciesTree.from_newick(str(nwk), genomes), "hierarchical_blocks"
        except Exception:
            pass

    return None, UNKNOWN


def _tree_mrca_node_id(species_tree: SpeciesTree, genomes: set[str]) -> str:
    """Return the deepest internal/leaf node ID covering all ``genomes``."""
    if not genomes:
        return UNKNOWN
    leaf_nodes = [
        lf for lf in species_tree.root.iter_leaves() if lf.name in genomes
    ]
    if not leaf_nodes:
        return UNKNOWN
    if len(leaf_nodes) == 1:
        return leaf_nodes[0].name
    mrca = species_tree.root.get_common_ancestor(*leaf_nodes)
    return species_tree._node_id.get(id(mrca), mrca.name or UNKNOWN)


def _lineage_internal_nodes_leaf_to_root(
    species_tree: SpeciesTree, genome: str
) -> list[str]:
    """Return internal node IDs from ``genome``'s immediate parent up to root."""
    leaf = next((lf for lf in species_tree.root.iter_leaves() if lf.name == genome), None)
    if leaf is None:
        return []
    out: list[str] = []
    cur = leaf.parent
    while cur is not None:
        out.append(species_tree._node_id[id(cur)])
        cur = cur.parent
    return out


# ---------------------------------------------------------------------------
# Main Analysis Engine
# ---------------------------------------------------------------------------


def analyze_linkage_biology(
    run_dir: str | Path,
    *,
    tree_newick: str | Path | None = None,
    bed_dir: str | Path | None = None,
    annotation_tsv: str | Path | None = None,
    focal_genome: str | None = None,
    seed: int = 0,
    config: LinkageBiologyConfig | None = None,
    category_rules: Sequence[tuple[str, str]] | Mapping[str, str] | None = None,
    annotation_gene_col: str | None = None,
    annotation_category_col: str | None = None,
    annotation_genome_col: str | None = None,
    annotation_delimiter: str = ";",
    outdir: str | Path | None = None,
) -> LinkageBiologyResult:
    """Run evolutionary linkage and synteny-constraint biology on a multigenome run.

    Parameters
    ----------
    run_dir:
        Directory containing ``atoms.tsv`` (and optionally ``overlays.tsv``,
        ``refined_boundaries.tsv``, ``hierarchical_blocks.tsv``,
        ``copy_slots.tsv``, ``run_manifest.json``; ``.gz`` supported).
    tree_newick:
        Optional rooted species tree Newick string or file path.  When omitted
        and ``config.auto_discover_tree`` is True, checks ``run_manifest.json``
        and ``hierarchical_blocks.json``; if unavailable, tree-dependent fields
        stay ``"unknown"`` (Hard Rule #4).
    bed_dir:
        Optional directory of simplified-GFF BED files (``<genome>.bed[.gz]``)
        or single BED path for ``focal_genome``.  When omitted, physical Mb/bp
        fields stay ``"unknown"``.
    annotation_tsv:
        Optional taxon-agnostic gene-annotation TSV (``gene_id`` + category /
        family / GO / symbol column).  When omitted, functional enrichment stays
        empty with ``annotation_status="unknown"``.
    focal_genome:
        Target reference genome for focal chromosome regimes, CELB broken-stick
        tests, stratigraphy, and enrichment.  Auto-selected deterministically
        when omitted.
    seed:
        Explicit deterministic seed for all Monte Carlo null tests (Hard Rule #3).
    config:
        Optional :class:`LinkageBiologyConfig` overrides.
    category_rules:
        Optional caller-supplied ``(label, regex)`` rules applied to the
        annotation category/symbol column (kept outside core ``pancake/`` to
        preserve 100% taxon agnosticism).
    outdir:
        If provided, writes all deterministic TSV/JSON outputs to ``outdir``.
    """
    cfg = config or LinkageBiologyConfig()
    run_path = Path(run_dir)
    atoms_path = resolve_output_path(run_path / "atoms.tsv")
    if atoms_path is None:
        raise FileNotFoundError(f"multigenome run_dir missing atoms.tsv: {run_path}")

    rng = np.random.default_rng(int(seed))

    # 1. Load atoms.tsv strictly as literal text (Hard Rule #8)
    raw_atoms = read_tsv_auto(atoms_path)
    if not raw_atoms:
        raise ValueError(f"atoms.tsv is empty: {atoms_path}")

    min_scale_k = 8
    manifest_path = resolve_output_path(run_path / "run_manifest.json")
    if manifest_path is not None:
        try:
            manifest = read_json_auto(manifest_path)
            params = manifest.get("parameters") or {}
            if "min_segment_columns" in params:
                min_scale_k = max(1, int(params["min_segment_columns"]))
        except Exception:
            pass

    # Structured atom instances
    instances: list[dict[str, Any]] = []
    by_atom: dict[str, list[dict[str, Any]]] = defaultdict(list)
    by_genome_chr: dict[str, dict[str, list[dict[str, Any]]]] = defaultdict(
        lambda: defaultdict(list)
    )
    seq_col_counts: dict[str, Counter[str]] = defaultdict(Counter)
    all_genomes_set: set[str] = set()
    observed_min_cols: int | None = None

    for row in raw_atoms:
        aid = str(row["atom_id"])
        iid = str(row["instance_id"])
        genome = str(row["genome"])
        chrom = str(row["chromosome"])
        start_o = int(row["start_order"])
        end_o = int(row["end_order"])
        n_cols = int(row["n_columns"])
        orient = str(row.get("orientation", "ambiguous"))
        copy_status = str(row.get("copy_status", UNKNOWN))
        copy_slot = str(row.get("copy_slot_id", UNKNOWN))
        genes = _parse_gene_list(row.get("genes", ""))
        rec = {
            "atom_id": aid,
            "instance_id": iid,
            "genome": genome,
            "chromosome": chrom,
            "start_order": start_o,
            "end_order": end_o,
            "n_columns": n_cols,
            "orientation": orient,
            "copy_status": copy_status,
            "copy_slot_id": copy_slot,
            "genes": genes,
        }
        instances.append(rec)
        by_atom[aid].append(rec)
        by_genome_chr[genome][chrom].append(rec)
        seq_col_counts[genome][chrom] += n_cols
        all_genomes_set.add(genome)
        if observed_min_cols is None or n_cols < observed_min_cols:
            observed_min_cols = n_cols

    # Ensure min_scale_k never exceeds the smallest observed atom column count
    if observed_min_cols is not None:
        min_scale_k = min(min_scale_k, observed_min_cols)

    all_genomes = sorted(all_genomes_set)
    n_total_genomes = len(all_genomes)
    for g_map in by_genome_chr.values():
        for lst in g_map.values():
            lst.sort(key=lambda r: (r["start_order"], r["end_order"], r["instance_id"]))

    # 2. Resolve species tree & detect scaffolds / basal outgroups
    species_tree, tree_source = _resolve_species_tree(
        tree_newick, run_path, all_genomes, auto_discover=cfg.auto_discover_tree
    )
    basal_outgroups: frozenset[str] = (
        species_tree.basal_outgroup_leaves() if species_tree is not None else frozenset()
    )
    total_tree_pd: float = (
        species_tree.phylogenetic_diversity(all_genomes) if species_tree is not None else 0.0
    )

    # Identify polyploid genomes empirically (for scaffold detection separation)
    genome_family_copy: dict[str, Counter[str]] = defaultdict(Counter)
    for inst in instances:
        genome_family_copy[inst["genome"]][inst["atom_id"]] += 1
    genome_mean_copy: dict[str, float] = {
        g: (sum(cnt.values()) / max(1, len(cnt))) for g, cnt in genome_family_copy.items()
    }
    emp_diploids = [g for g in all_genomes if genome_mean_copy.get(g, 1.0) <= 1.25]
    scaffold_genomes: set[str] = set()
    if len(emp_diploids) >= 2:
        scaffold_genomes, _ = detect_panel_scaffold_genomes(
            emp_diploids,
            {g: dict(seq_col_counts[g]) for g in emp_diploids},
            tree_root=(species_tree.root if species_tree is not None else None),
        )

    # 3. Select focal genome
    if focal_genome is not None:
        if focal_genome not in all_genomes_set:
            raise ValueError(
                f"focal_genome {focal_genome!r} not found in atoms.tsv genomes: {all_genomes}"
            )
        chosen_focal = str(focal_genome)
        focal_sel = "explicit"
    else:
        cands = [
            g
            for g in all_genomes
            if g not in scaffold_genomes and g not in basal_outgroups
        ]
        if not cands:
            cands = list(all_genomes)
        dip_cands = [g for g in cands if genome_mean_copy.get(g, 1.0) <= 1.25]
        pool = dip_cands or cands
        chosen_focal = sorted(
            pool,
            key=lambda g: (-sum(seq_col_counts[g].values()), len(seq_col_counts[g]), g),
        )[0]
        focal_sel = "auto_reference"

    # 4. Load optional BED coordinates for focal genome
    gene_coords: dict[str, tuple[str, int, int, int]] = {}
    order_coords: dict[tuple[str, int], tuple[str, int, int]] = {}
    bed_status = UNKNOWN
    if bed_dir is not None:
        gene_coords, order_coords, bed_status = _load_bed_coords(bed_dir, chosen_focal)

    # -----------------------------------------------------------------------
    # Pillar (a): Null-Model Conservation & CELB / GRB Detection
    # -----------------------------------------------------------------------
    focal_by_chr = by_genome_chr.get(chosen_focal, {})
    focal_primary_inst_by_atom: dict[str, dict[str, Any]] = {}
    for chrom in sorted(focal_by_chr):
        for inst in focal_by_chr[chrom]:
            aid = inst["atom_id"]
            prev = focal_primary_inst_by_atom.get(aid)
            if prev is None or (
                inst["n_columns"],
                -inst["start_order"],
            ) > (prev["n_columns"], -prev["start_order"]):
                focal_primary_inst_by_atom[aid] = inst

    # Precompute focal chromosome totals (columns and physical Mb) and MC p-values
    focal_chr_stats: dict[str, dict[str, Any]] = {}
    focal_inst_phys: dict[str, tuple[int, int, int, float]] = {}
    focal_chr_median_kb_per_gene: dict[str, float] = {}

    for chrom in sorted(focal_by_chr):
        lst = focal_by_chr[chrom]
        lengths = [int(r["n_columns"]) for r in lst]
        tot_cols = sum(lengths)
        mc_ps = _mc_broken_stick_pvalues(
            lengths, tot_cols, min_scale_k, cfg.n_mc_replicates, rng
        )
        mc_by_iid = {r["instance_id"]: p for r, p in zip(lst, mc_ps)}

        mb_spans: dict[str, float] = {}
        kb_per_gene_vals: list[float] = []
        if bed_status == "loaded":
            for r in lst:
                bps = [
                    (gene_coords[g][1], gene_coords[g][2])
                    for g in r["genes"]
                    if g in gene_coords
                ]
                if bps:
                    s_bp = min(x[0] for x in bps)
                    e_bp = max(x[1] for x in bps)
                    span_bp = max(0, e_bp - s_bp)
                    span_mb = span_bp / 1_000_000.0
                    focal_inst_phys[r["instance_id"]] = (s_bp, e_bp, span_bp, span_mb)
                    if span_mb > 0.0:
                        mb_spans[r["instance_id"]] = span_mb
                        gspan = max(1, r["end_order"] - r["start_order"] + 1)
                        kb_per_gene_vals.append((span_bp / 1000.0) / gspan)
        if kb_per_gene_vals:
            focal_chr_median_kb_per_gene[chrom] = float(statistics.median(kb_per_gene_vals))

        focal_chr_stats[chrom] = {
            "n_atoms": len(lst),
            "total_columns": tot_cols,
            "mc_by_iid": mc_by_iid,
            "mb_spans": mb_spans,
            "total_mb_in_atoms": sum(mb_spans.values()),
            "n_mb_atoms": len(mb_spans),
        }

    # Genome-wide exponential-spacing null mean excess across focal genome
    focal_all_insts = [r for lst in focal_by_chr.values() for r in lst]
    focal_total_cols = sum(r["n_columns"] for r in focal_all_insts)
    focal_n_atoms_total = len(focal_all_insts)
    genome_mean_excess = (
        (focal_total_cols - focal_n_atoms_total * min_scale_k) / focal_n_atoms_total
        if focal_n_atoms_total > 0
        else 0.0
    )

    atom_records_raw: list[AtomConservationRecord] = []
    for aid in sorted(by_atom):
        fam_insts = by_atom[aid]
        carriers = sorted({r["genome"] for r in fam_insts})
        n_g = len(carriers)
        g_frac = n_g / max(1, n_total_genomes)
        per_g_copies = Counter(r["genome"] for r in fam_insts)
        max_copy = max(per_g_copies.values())
        n_multi_g = sum(1 for v in per_g_copies.values() if v >= 2)
        single_frac = sum(1 for v in per_g_copies.values() if v == 1) / max(1, n_g)
        cols_list = [r["n_columns"] for r in fam_insts]
        cons_cols = max(cols_list)
        med_cols = float(statistics.median(cols_list))

        if species_tree is not None and total_tree_pd > 0.0:
            pd_val = species_tree.phylogenetic_diversity(carriers)
            pd_frac: float | str = round(pd_val / total_tree_pd, 6)
            pd_out: float | str = round(pd_val, 6)
            n_rc: int | str = len(species_tree.independent_clades(carriers))
            mrca = _tree_mrca_node_id(species_tree, set(carriers))
            spans_og = (
                "yes"
                if (basal_outgroups and bool(set(carriers) & basal_outgroups))
                else ("no" if basal_outgroups else UNKNOWN)
            )
            breadth_weight = float(pd_val / total_tree_pd)
        else:
            pd_out = UNKNOWN
            pd_frac = UNKNOWN
            n_rc = UNKNOWN
            mrca = UNKNOWN
            spans_og = UNKNOWN
            breadth_weight = g_frac

        f_inst = focal_primary_inst_by_atom.get(aid)
        if f_inst is not None:
            f_chr = f_inst["chromosome"]
            f_iid = f_inst["instance_id"]
            f_cols: int | str = int(f_inst["n_columns"])
            f_so: int | str = int(f_inst["start_order"])
            f_eo: int | str = int(f_inst["end_order"])
            f_gspan: int | str = int(f_eo - f_so + 1)
            f_cdens: float | str = round(f_cols / max(1, f_gspan), 6)
            cstats = focal_chr_stats[f_chr]
            c_m = cstats["n_atoms"]
            c_tot = cstats["total_columns"]
            p_bs = broken_stick_discrete_sf(f_cols, c_tot, c_m, min_scale_k)
            if c_m < 2:
                null_st = "single_atom_chromosome"
                p_bs_out: float | str = UNKNOWN
                p_mc_out: float | str = UNKNOWN
            elif p_bs is None:
                null_st = "no_excess_columns"
                p_bs_out = UNKNOWN
                p_mc_out = UNKNOWN
            else:
                null_st = "tested"
                p_bs_out = p_bs
                p_mc_out = cstats["mc_by_iid"].get(f_iid, UNKNOWN)

            if genome_mean_excess > 0.0:
                y_ex = max(0, f_cols - min_scale_k)
                p_gexp: float | str = math.exp(-y_ex / genome_mean_excess)
            else:
                p_gexp = UNKNOWN

            phys = focal_inst_phys.get(f_iid)
            if phys is not None:
                s_bp, e_bp, span_bp, span_mb = phys
                f_sbp: int | str = s_bp
                f_ebp: int | str = e_bp
                f_span_bp: int | str = span_bp
                f_span_mb: float | str = round(span_mb, 6)
                f_cpmb: float | str = (
                    round(f_cols / span_mb, 4) if span_mb > 0.0 else UNKNOWN
                )
                med_kb = focal_chr_median_kb_per_gene.get(f_chr, 0.0)
                if med_kb > 0.0 and span_bp > 0:
                    kb_per_g = (span_bp / 1000.0) / max(1, f_gspan)
                    rel_inter: float | str = round(kb_per_g / med_kb, 4)
                else:
                    rel_inter = UNKNOWN
                phys_cs = "bp"
                p_mb = (
                    broken_stick_continuous_sf(
                        span_mb,
                        cstats["total_mb_in_atoms"],
                        cstats["n_mb_atoms"],
                        0.0,
                    )
                    if span_mb > 0.0
                    else None
                )
                p_mb_out: float | str = p_mb if p_mb is not None else UNKNOWN
            else:
                f_sbp = f_ebp = f_span_bp = f_span_mb = f_cpmb = rel_inter = UNKNOWN
                phys_cs = UNKNOWN
                p_mb_out = UNKNOWN
        else:
            f_chr = UNKNOWN
            f_iid = UNKNOWN
            f_cols = f_so = f_eo = f_gspan = f_cdens = UNKNOWN
            c_m = c_tot = UNKNOWN
            p_bs_out = p_mc_out = p_gexp = p_mb_out = UNKNOWN
            f_sbp = f_ebp = f_span_bp = f_span_mb = f_cpmb = rel_inter = UNKNOWN
            phys_cs = UNKNOWN
            null_st = "absent_in_focal"

        # Heuristic uncalibrated composite conservation score (tagged per H5)
        cons_score = round(math.log1p(med_cols) * breadth_weight, 6)

        atom_records_raw.append(
            AtomConservationRecord(
                atom_id=aid,
                n_genomes=n_g,
                total_genomes=n_total_genomes,
                genome_fraction=round(g_frac, 6),
                n_instances=len(fam_insts),
                mean_copy_per_carrier=round(len(fam_insts) / max(1, n_g), 4),
                max_copy_in_panel=max_copy,
                n_multi_copy_genomes=n_multi_g,
                single_copy_fraction=round(single_frac, 6),
                consensus_n_columns=cons_cols,
                median_n_columns=round(med_cols, 3),
                phylo_diversity=pd_out,
                pd_fraction=pd_frac,
                n_root_clades=n_rc,
                mrca_node=mrca,
                spans_basal_outgroup=spans_og,
                focal_genome=chosen_focal,
                focal_chromosome=f_chr,
                focal_instance_id=f_iid,
                focal_n_columns=f_cols,
                focal_start_order=f_so,
                focal_end_order=f_eo,
                focal_gene_span=f_gspan,
                focal_column_density=f_cdens,
                coordinate_system="gene_order",
                focal_start_bp=f_sbp,
                focal_end_bp=f_ebp,
                focal_span_bp=f_span_bp,
                focal_span_mb=f_span_mb,
                focal_cols_per_mb=f_cpmb,
                relative_intergenic_expansion=rel_inter,
                physical_coordinate_system=phys_cs,
                chr_atom_count=c_m,
                chr_total_columns=c_tot,
                min_scale_k=min_scale_k,
                p_chr_broken_stick=p_bs_out,
                q_chr_bh=UNKNOWN,
                p_mc_broken_stick=p_mc_out,
                p_genome_exp=p_gexp,
                q_genome_bh=UNKNOWN,
                p_chr_mb_broken_stick=p_mb_out,
                q_chr_mb_bh=UNKNOWN,
                conservation_score=cons_score,
                confidence_scale=CONFIDENCE_SCALE,
                celb_status=UNKNOWN,
                null_model_status=null_st,
            )
        )

    q_chr_list = benjamini_hochberg([r.p_chr_broken_stick for r in atom_records_raw])
    q_gen_list = benjamini_hochberg([r.p_genome_exp for r in atom_records_raw])
    q_mb_list = benjamini_hochberg([r.p_chr_mb_broken_stick for r in atom_records_raw])

    celb_atom_ids: set[str] = set()
    for rec, qc, qg, qmb in zip(atom_records_raw, q_chr_list, q_gen_list, q_mb_list):
        rec.q_chr_bh = qc
        rec.q_genome_bh = qg
        rec.q_chr_mb_bh = qmb
        breadth_val = (
            float(rec.pd_fraction)
            if isinstance(rec.pd_fraction, (int, float))
            else float(rec.genome_fraction)
        )
        if rec.null_model_status == "single_atom_chromosome":
            rec.celb_status = "single_atom_chromosome"
        elif rec.null_model_status == "absent_in_focal":
            rec.celb_status = UNKNOWN
        elif (
            isinstance(qc, (int, float))
            and qc <= cfg.fdr_alpha
            and breadth_val >= cfg.celb_min_breadth
        ):
            rec.celb_status = "celb_candidate"
            celb_atom_ids.add(rec.atom_id)
        else:
            rec.celb_status = "background"

    atom_records_raw.sort(
        key=lambda r: (
            0 if r.celb_status == "celb_candidate" else 1,
            float(r.q_chr_bh) if isinstance(r.q_chr_bh, (int, float)) else 2.0,
            float(r.p_chr_broken_stick)
            if isinstance(r.p_chr_broken_stick, (int, float))
            else 2.0,
            -r.conservation_score,
            r.atom_id,
        )
    )

    # -----------------------------------------------------------------------
    # Pillar (b): Breakpoint Reuse & Linkage Stratigraphy
    # -----------------------------------------------------------------------
    # Load refined_boundaries.tsv (if present)
    refined_by_key: dict[tuple[str, str, str, str], dict[str, str]] = {}
    ext_refined_obs_genomes: dict[str, set[str]] = defaultdict(set)
    ext_refined_proj_genomes: dict[str, set[str]] = defaultdict(set)
    inst_by_id = {r["instance_id"]: r for r in instances}

    rb_path = resolve_output_path(run_path / "refined_boundaries.tsv")
    if rb_path is not None:
        for row in read_tsv_auto(rb_path):
            key = (
                str(row["genome"]),
                str(row["chromosome"]),
                str(row["left_instance_id"]),
                str(row["right_instance_id"]),
            )
            refined_by_key[key] = row
            st = str(row.get("boundary_status", UNKNOWN))
            li = inst_by_id.get(key[2])
            ri = inst_by_id.get(key[3])
            exts_here: list[str] = []
            if li is not None and li["orientation"] in {"+", "-"}:
                exts_here.append(
                    f"{li['atom_id']}:{'t' if li['orientation'] == '+' else 'h'}"
                )
            if ri is not None and ri["orientation"] in {"+", "-"}:
                exts_here.append(
                    f"{ri['atom_id']}:{'h' if ri['orientation'] == '+' else 't'}"
                )
            for ext in exts_here:
                if st == "observed":
                    ext_refined_obs_genomes[ext].add(key[0])
                elif st == "projected":
                    ext_refined_proj_genomes[ext].add(key[0])

    # Build extremity partner states across all genomes and chromosomes
    ext_leaf_states: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    ext_carriers: dict[str, set[str]] = defaultdict(set)
    focal_ext_loc: dict[str, tuple[str, int, str]] = {}

    for genome, ch_map in sorted(by_genome_chr.items()):
        is_scaf = genome in scaffold_genomes
        for chrom, lst in sorted(ch_map.items()):
            n_ch = len(lst)
            for idx, inst in enumerate(lst):
                ori = inst["orientation"]
                if ori not in {"+", "-"}:
                    continue
                left_end = "h" if ori == "+" else "t"
                right_end = "t" if ori == "+" else "h"
                left_ext = f"{inst['atom_id']}:{left_end}"
                right_ext = f"{inst['atom_id']}:{right_end}"
                ext_carriers[left_ext].add(genome)
                ext_carriers[right_ext].add(genome)

                # Left neighbor partner
                if idx > 0:
                    prev_i = lst[idx - 1]
                    if prev_i["orientation"] in {"+", "-"}:
                        prev_re = "t" if prev_i["orientation"] == "+" else "h"
                        ext_leaf_states[left_ext][genome].add(
                            f"{prev_i['atom_id']}:{prev_re}"
                        )
                    if genome == chosen_focal and left_ext not in focal_ext_loc:
                        rb = refined_by_key.get(
                            (genome, chrom, prev_i["instance_id"], inst["instance_id"])
                        )
                        if rb is not None:
                            rst = str(rb["boundary_status"])
                        elif rb_path is not None:
                            rst = "not_in_refined_boundaries"
                        else:
                            rst = UNKNOWN
                        focal_ext_loc[left_ext] = (chrom, inst["start_order"], rst)
                else:
                    if not is_scaf:
                        ext_leaf_states[left_ext][genome].add("TERMINAL")
                    if genome == chosen_focal and left_ext not in focal_ext_loc:
                        focal_ext_loc[left_ext] = (chrom, inst["start_order"], "terminal")

                # Right neighbor partner
                if idx + 1 < n_ch:
                    next_i = lst[idx + 1]
                    if next_i["orientation"] in {"+", "-"}:
                        next_le = "h" if next_i["orientation"] == "+" else "t"
                        ext_leaf_states[right_ext][genome].add(
                            f"{next_i['atom_id']}:{next_le}"
                        )
                    if genome == chosen_focal and right_ext not in focal_ext_loc:
                        rb = refined_by_key.get(
                            (genome, chrom, inst["instance_id"], next_i["instance_id"])
                        )
                        if rb is not None:
                            rst = str(rb["boundary_status"])
                        elif rb_path is not None:
                            rst = "not_in_refined_boundaries"
                        else:
                            rst = UNKNOWN
                        focal_ext_loc[right_ext] = (chrom, inst["end_order"], rst)
                else:
                    if not is_scaf:
                        ext_leaf_states[right_ext][genome].add("TERMINAL")
                    if genome == chosen_focal and right_ext not in focal_ext_loc:
                        focal_ext_loc[right_ext] = (chrom, inst["end_order"], "terminal")

    # Compute polytomy-safe Sankoff parsimony transitions for every extremity
    all_extremities = sorted(ext_carriers)
    ext_pars_info: dict[str, dict[str, Any]] = {}
    broken_exts: list[str] = []
    broken_weights: list[float] = []
    broken_excess: list[int] = []

    for ext in all_extremities:
        carriers = ext_carriers[ext]
        states_map = {
            g: frozenset(sts) for g, sts in ext_leaf_states.get(ext, {}).items() if sts
        }
        all_partners = sorted({s for sts in states_map.values() for s in sts})
        if species_tree is not None and states_map:
            pars = sankoff_unit_parsimony(species_tree, states_map)
            pd_c = species_tree.phylogenetic_diversity(states_map.keys())
            pd_frac_c = pd_c / total_tree_pd if total_tree_pd > 0.0 else 0.0
            t_val = int(pars["min_transitions"])
            ext_pars_info[ext] = {
                "partners": all_partners,
                "pars": pars,
                "pd_c": pd_c,
                "pd_frac": pd_frac_c,
            }
            if t_val >= 1 and pd_c > 0.0:
                broken_exts.append(ext)
                broken_weights.append(pd_c)
                broken_excess.append(max(0, t_val - 1))
        else:
            ext_pars_info[ext] = {
                "partners": all_partners,
                "pars": None,
                "pd_c": None,
                "pd_frac": None,
            }

    # Observability-weighted conditional reuse null (exact Binomial + chunked Multinomial MC)
    reuse_p_exact: dict[str, float | str] = {}
    reuse_p_mc: dict[str, float | str] = {}
    total_excess_r = sum(broken_excess)
    if broken_exts:
        w_sum = sum(broken_weights)
        probs = np.array([w / w_sum for w in broken_weights], dtype=np.float64)
        for idx_b, ext in enumerate(broken_exts):
            r_e = broken_excess[idx_b]
            if total_excess_r == 0 or r_e == 0:
                reuse_p_exact[ext] = 1.0
            else:
                reuse_p_exact[ext] = float(binom.sf(r_e - 1, total_excess_r, float(probs[idx_b])))

        if total_excess_r == 0 or cfg.n_mc_replicates <= 0:
            for ext in broken_exts:
                reuse_p_mc[ext] = 1.0 if total_excess_r == 0 else UNKNOWN
        else:
            obs_arr = np.array(broken_excess, dtype=np.int64)
            ge_counts = np.zeros(len(broken_exts), dtype=np.int64)
            chunk = max(1, min(cfg.n_mc_replicates, max(1, 2_000_000 // max(1, len(broken_exts)))))
            done = 0
            while done < cfg.n_mc_replicates:
                cur = min(chunk, cfg.n_mc_replicates - done)
                draws = rng.multinomial(total_excess_r, probs, size=cur)
                ge_counts += np.sum(draws >= obs_arr[None, :], axis=0)
                done += cur
            for idx_b, ext in enumerate(broken_exts):
                reuse_p_mc[ext] = (
                    1.0
                    if broken_excess[idx_b] == 0
                    else float((1.0 + ge_counts[idx_b]) / (1.0 + cfg.n_mc_replicates))
                )

    q_broken = benjamini_hochberg([reuse_p_exact[ext] for ext in broken_exts])
    reuse_q_bh: dict[str, float | str] = {
        ext: qv for ext, qv in zip(broken_exts, q_broken)
    }

    reuse_records: list[BreakpointReuseRecord] = []
    reuse_by_ext: dict[str, BreakpointReuseRecord] = {}
    for ext in all_extremities:
        atom_id, end_tag = ext.rsplit(":", 1)
        info = ext_pars_info[ext]
        partners = info["partners"]
        non_term_partners = [p for p in partners if p != "TERMINAL"]
        obs_g = ext_refined_obs_genomes.get(ext, set())
        proj_g = ext_refined_proj_genomes.get(ext, set())
        n_obs_out: int | str = len(obs_g) if rb_path is not None else UNKNOWN
        n_proj_out: int | str = len(proj_g) if rb_path is not None else UNKNOWN
        pars = info["pars"]

        if species_tree is not None and pars is not None:
            t_val = int(pars["min_transitions"])
            n_indep = int(pars["n_independent_clades"])
            r_amb = str(pars["root_state_ambiguity"])
            exc_r: int | str = max(0, t_val - 1)
            pd_f_out: float | str = round(float(info["pd_frac"]), 6)
            obs_clades_out: int | str = (
                _count_observed_independent_clades(species_tree, ext_carriers[ext], obs_g)
                if rb_path is not None
                else UNKNOWN
            )
            pe = reuse_p_exact.get(ext, UNKNOWN)
            qb = reuse_q_bh.get(ext, UNKNOWN)
            pmc = reuse_p_mc.get(ext, UNKNOWN)

            if t_val == 0:
                r_class = "conserved_or_projected_only"
            elif t_val == 1:
                if r_amb == "ambiguous":
                    # Hard Rule #7: never force-polarize a root-split tie into
                    # a private lineage break or clade-specific rearrangement.
                    r_class = "root_split_ambiguous"
                else:
                    min_sz = pars["min_derived_clade_size"]
                    if min_sz is not None and min_sz <= 1:
                        r_class = "private_lineage_break"
                    else:
                        r_class = "single_clade_rearrangement"
            else:
                if (
                    isinstance(qb, (int, float))
                    and qb <= cfg.fdr_alpha
                    and n_indep >= 2
                ):
                    r_class = "breakpoint_reuse_hotspot"
                else:
                    r_class = "multi_clade_reuse_unconfirmed"
        else:
            t_val = UNKNOWN  # type: ignore[assignment]
            n_indep = UNKNOWN  # type: ignore[assignment]
            r_amb = UNKNOWN
            exc_r = UNKNOWN
            pd_f_out = UNKNOWN
            obs_clades_out = UNKNOWN
            pe = qb = pmc = UNKNOWN
            r_class = UNKNOWN

        floc = focal_ext_loc.get(ext)
        if floc is not None:
            f_ch, f_ord, f_rst = floc
            oc = order_coords.get((f_ch, f_ord))
            if oc is not None:
                f_bp: int | str = oc[2] if end_tag == "t" else oc[1]
                f_pcs = "bp"
            else:
                f_bp = UNKNOWN
                f_pcs = UNKNOWN
        else:
            f_ch = UNKNOWN
            f_ord = UNKNOWN  # type: ignore[assignment]
            f_rst = "absent"
            f_bp = UNKNOWN
            f_pcs = UNKNOWN

        rec = BreakpointReuseRecord(
            extremity_id=ext,
            atom_id=atom_id,
            end=end_tag,
            n_carrier_genomes=len(ext_carriers[ext]),
            carrier_pd_fraction=pd_f_out,
            n_distinct_partners=len(partners),
            n_non_terminal_partners=len(non_term_partners),
            partner_states=tuple(partners),
            n_observed_refined_genomes=n_obs_out,
            n_projected_refined_genomes=n_proj_out,
            n_observed_independent_clades=obs_clades_out,
            n_parsimony_transitions=t_val,
            n_independent_clades=n_indep,
            root_state_ambiguity=r_amb,
            excess_reuse_transitions=exc_r,
            p_reuse_exact=pe,
            q_reuse_bh=qb,
            p_reuse_mc=pmc,
            reuse_class=r_class,
            focal_genome=chosen_focal,
            focal_chromosome=f_ch,
            focal_boundary_order=f_ord,
            coordinate_system="gene_order",
            focal_boundary_bp=f_bp,
            physical_coordinate_system=f_pcs,
            focal_refined_status=f_rst,
        )
        reuse_records.append(rec)
        reuse_by_ext[ext] = rec

    reuse_records.sort(
        key=lambda r: (
            0 if r.reuse_class == "breakpoint_reuse_hotspot" else 1,
            float(r.q_reuse_bh) if isinstance(r.q_reuse_bh, (int, float)) else 2.0,
            -(int(r.n_parsimony_transitions) if isinstance(r.n_parsimony_transitions, int) else -1),
            -r.n_distinct_partners,
            r.extremity_id,
        )
    )

    # Linkage Stratigraphy & Per-Node Condensation from hierarchical_blocks.tsv
    hb_tsv_path = resolve_output_path(run_path / "hierarchical_blocks.tsv")
    hierarchical_status = UNKNOWN
    node_condensation: list[NodeCondensationRecord] = []
    focal_closed_at_node: dict[str, set[tuple[str, str]]] = defaultdict(set)

    if hb_tsv_path is not None:
        hierarchical_status = "loaded"
        node_is_root: dict[str, bool] = {}
        node_leaves: dict[str, set[str]] = defaultdict(set)
        node_block_ids: dict[str, set[str]] = defaultdict(set)
        node_hier_insts: Counter[str] = Counter()
        node_atom_insts: Counter[str] = Counter()
        node_closed_bnds: Counter[str] = Counter()
        node_hb_sizes: dict[str, list[int]] = defaultdict(list)
        node_loci_seen: dict[str, set[tuple[str, str]]] = defaultdict(set)
        focal_node_insts: Counter[str] = Counter()
        focal_node_closed: Counter[str] = Counter()
        focal_node_max_atoms: dict[str, int] = defaultdict(int)

        with open_text_auto(hb_tsv_path) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                nid = str(row["node_id"])
                node_is_root[nid] = str(row.get("is_root", "false")).lower() == "true"
                bid = str(row["block_id"])
                n_at = int(row["n_atoms"])
                cl_b = int(row["closed_boundaries"])
                genome = str(row["genome"])
                chrom = str(row["chromosome"])

                node_leaves[nid].add(genome)
                node_block_ids[nid].add(bid)
                node_hier_insts[nid] += 1
                node_atom_insts[nid] += n_at
                node_closed_bnds[nid] += cl_b
                node_hb_sizes[nid].append(n_at)
                node_loci_seen[nid].add((genome, chrom))

                if genome == chosen_focal:
                    focal_node_insts[nid] += 1
                    focal_node_closed[nid] += cl_b
                    if n_at > focal_node_max_atoms[nid]:
                        focal_node_max_atoms[nid] = n_at
                    if n_at >= 2:
                        iids = json.loads(row["instance_ids"])
                        for a_id, b_id in zip(iids, iids[1:]):
                            focal_closed_at_node[nid].add((str(a_id), str(b_id)))

        # Compute per-node condensation records
        node_order: list[str]
        if species_tree is not None:
            tree_nodes = [nid for nid, _, _, _ in species_tree.internal_nodes()]
            node_order = [nid for nid in tree_nodes if nid in node_hier_insts]
            for extra in sorted(set(node_hier_insts) - set(node_order)):
                node_order.append(extra)
        else:
            node_order = sorted(
                node_hier_insts,
                key=lambda k: (node_is_root.get(k, False), len(node_leaves[k]), k),
            )

        tree_node_leaves_map: dict[str, frozenset[str]] = (
            {nid: lvs for nid, lvs, _, _ in species_tree.internal_nodes()}
            if species_tree is not None
            else {}
        )
        for nid in node_order:
            lvs = tree_node_leaves_map.get(nid, frozenset(node_leaves[nid]))
            n_at = node_atom_insts[nid]
            n_hi = node_hier_insts[nid]
            n_loci = len(node_loci_seen[nid])
            tot_bnds = max(0, n_at - n_loci)
            cl_bnds = node_closed_bnds[nid]
            open_bnds = max(0, tot_bnds - cl_bnds)
            if species_tree is not None and total_tree_pd > 0.0:
                cpd = species_tree.phylogenetic_diversity(lvs)
                cpd_out: float | str = round(cpd, 6)
                cpd_frac: float | str = round(cpd / total_tree_pd, 6)
            else:
                cpd_out = UNKNOWN
                cpd_frac = UNKNOWN
            focal_in = chosen_focal in lvs
            sizes = node_hb_sizes[nid]
            node_condensation.append(
                NodeCondensationRecord(
                    node_id=nid,
                    is_root=bool(node_is_root.get(nid, False)),
                    n_leaves=len(lvs),
                    clade_pd=cpd_out,
                    pd_fraction=cpd_frac,
                    atom_instances=n_at,
                    hierarchical_instances=n_hi,
                    hierarchical_blocks=len(node_block_ids[nid]),
                    atom_boundaries=tot_bnds,
                    closed_boundaries=cl_bnds,
                    open_boundaries=open_bnds,
                    boundary_closure_fraction=(
                        round(cl_bnds / tot_bnds, 6) if tot_bnds > 0 else 0.0
                    ),
                    condensation_ratio=round(n_at / max(1, n_hi), 4),
                    median_atoms_per_hb=round(float(statistics.median(sizes)), 3) if sizes else 0.0,
                    max_atoms_per_hb=max(sizes) if sizes else 0,
                    focal_in_clade=focal_in,
                    focal_hierarchical_instances=(
                        focal_node_insts[nid] if focal_in else UNKNOWN
                    ),
                    focal_closed_boundaries=(
                        focal_node_closed[nid] if focal_in else UNKNOWN
                    ),
                    focal_max_atoms_in_hb=(
                        focal_node_max_atoms[nid] if focal_in else UNKNOWN
                    ),
                )
            )

    # Boundary stratigraphy along focal genome chromosomes
    focal_lineage_nodes = (
        _lineage_internal_nodes_leaf_to_root(species_tree, chosen_focal)
        if species_tree is not None
        else []
    )
    stratigraphy_records: list[BoundaryStratigraphyRecord] = []
    for chrom in sorted(focal_by_chr):
        lst = focal_by_chr[chrom]
        for left, right in zip(lst, lst[1:]):
            l_ext = (
                f"{left['atom_id']}:{'t' if left['orientation'] == '+' else 'h'}"
                if left["orientation"] in {"+", "-"}
                else UNKNOWN
            )
            r_ext = (
                f"{right['atom_id']}:{'h' if right['orientation'] == '+' else 't'}"
                if right["orientation"] in {"+", "-"}
                else UNKNOWN
            )
            rb = refined_by_key.get(
                (chosen_focal, chrom, left["instance_id"], right["instance_id"])
            )
            if rb is not None:
                rb_st = str(rb["boundary_status"])
                ref_lo: int | str = int(rb["refined_left_order"])
                ref_hi: int | str = int(rb["refined_right_order"])
                ref_w: int | str = int(rb["refined_width"])
            else:
                rb_st = (
                    "not_in_refined_boundaries" if rb_path is not None else UNKNOWN
                )
                ref_lo = ref_hi = ref_w = UNKNOWN

            # Physical coordinates for boundary gap
            lo_ord_for_bp = int(ref_lo) if isinstance(ref_lo, int) else left["end_order"]
            hi_ord_for_bp = int(ref_hi) if isinstance(ref_hi, int) else right["start_order"]
            oc_l = order_coords.get((chrom, lo_ord_for_bp))
            oc_r = order_coords.get((chrom, hi_ord_for_bp))
            if oc_l is not None and oc_r is not None:
                l_bp: int | str = oc_l[2]
                r_bp: int | str = oc_r[1]
                g_bp: int | str = max(0, oc_r[1] - oc_l[2])
                p_cs = "bp"
            else:
                l_bp = r_bp = g_bp = UNKNOWN
                p_cs = UNKNOWN

            pair_key = (left["instance_id"], right["instance_id"])
            if hierarchical_status == "loaded" and focal_lineage_nodes:
                intact_idxs = [
                    i
                    for i, nid in enumerate(focal_lineage_nodes)
                    if pair_key in focal_closed_at_node.get(nid, set())
                ]
                tot_anc = len(focal_lineage_nodes)
                if intact_idxs:
                    closure_n = focal_lineage_nodes[intact_idxs[0]]
                    deepest_n = focal_lineage_nodes[intact_idxs[-1]]
                    next_idx = intact_idxs[-1] + 1
                    break_n = (
                        focal_lineage_nodes[next_idx]
                        if next_idx < tot_anc
                        else "above_root"
                    )
                    n_intact: int | str = len(intact_idxs)
                    age_frac: float | str = round(
                        (intact_idxs[-1] + 1) / max(1, tot_anc), 4
                    )
                else:
                    closure_n = "none"
                    deepest_n = "leaf_only"
                    break_n = focal_lineage_nodes[0]
                    n_intact = 0
                    age_frac = 0.0
                tot_anc_out: int | str = tot_anc
            else:
                closure_n = deepest_n = break_n = UNKNOWN
                n_intact = tot_anc_out = age_frac = UNKNOWN

            l_rec = reuse_by_ext.get(l_ext)
            r_rec = reuse_by_ext.get(r_ext)
            t_vals = [
                int(x.n_parsimony_transitions)
                for x in (l_rec, r_rec)
                if x is not None and isinstance(x.n_parsimony_transitions, int)
            ]
            max_t: int | str = max(t_vals) if t_vals else UNKNOWN

            stratigraphy_records.append(
                BoundaryStratigraphyRecord(
                    genome=chosen_focal,
                    chromosome=chrom,
                    left_atom_id=left["atom_id"],
                    right_atom_id=right["atom_id"],
                    left_instance_id=left["instance_id"],
                    right_instance_id=right["instance_id"],
                    left_extremity=l_ext,
                    right_extremity=r_ext,
                    left_end_order=left["end_order"],
                    right_start_order=right["start_order"],
                    order_gap=max(0, right["start_order"] - left["end_order"] - 1),
                    coordinate_system="gene_order",
                    refined_boundary_status=rb_st,
                    refined_left_order=ref_lo,
                    refined_right_order=ref_hi,
                    refined_width=ref_w,
                    left_end_bp=l_bp,
                    right_start_bp=r_bp,
                    gap_bp=g_bp,
                    physical_coordinate_system=p_cs,
                    closure_node=closure_n,
                    deepest_intact_node=deepest_n,
                    break_emergence_node=break_n,
                    n_intact_ancestors=n_intact,
                    total_lineage_ancestors=tot_anc_out,
                    linkage_age_fraction=age_frac,
                    extremity_reuse_class_left=(
                        l_rec.reuse_class if l_rec is not None else UNKNOWN
                    ),
                    extremity_reuse_class_right=(
                        r_rec.reuse_class if r_rec is not None else UNKNOWN
                    ),
                    max_extremity_transitions=max_t,
                )
            )

    # -----------------------------------------------------------------------
    # Pillar (c): Backbone vs Overlay Local-Dynamics & Functional Enrichment
    # -----------------------------------------------------------------------
    ov_path = resolve_output_path(run_path / "overlays.tsv")
    overlay_status = UNKNOWN
    overlay_summary: dict[str, Any] = {"status": UNKNOWN}
    overlay_hotspots: list[OverlayWindowHotspotRecord] = []

    focal_backbone_genes: set[str] = set()
    focal_celb_genes: set[str] = set()
    focal_non_celb_backbone_genes: set[str] = set()
    focal_backbone_gene_orders: dict[str, list[int]] = defaultdict(list)

    for chrom, lst in focal_by_chr.items():
        for inst in lst:
            gset = set(inst["genes"])
            focal_backbone_genes.update(gset)
            if inst["atom_id"] in celb_atom_ids:
                focal_celb_genes.update(gset)
            else:
                focal_non_celb_backbone_genes.update(gset)
            # Map each gene to its exact order (from BED if available, else linearly interpolated in instance span)
            n_g_inst = len(inst["genes"])
            for idx_g, gid in enumerate(inst["genes"]):
                if gid in gene_coords and gene_coords[gid][0] == chrom:
                    focal_backbone_gene_orders[chrom].append(gene_coords[gid][3])
                else:
                    approx = (
                        inst["start_order"]
                        + int(round((inst["end_order"] - inst["start_order"]) * idx_g / max(1, n_g_inst - 1)))
                        if n_g_inst > 1
                        else inst["start_order"]
                    )
                    focal_backbone_gene_orders[chrom].append(approx)

    focal_overlay_genes: set[str] = set()
    focal_overlay_genes_by_micro: dict[str, set[str]] = defaultdict(set)
    focal_overlay_gene_events: dict[str, list[tuple[int, str]]] = defaultdict(list)

    if ov_path is not None:
        overlay_status = "loaded"
        all_reason = Counter()
        all_micro = Counter()
        all_rel = Counter()
        focal_reason = Counter()
        focal_micro = Counter()
        focal_rel = Counter()
        focal_nested_host_stretches: Counter[str] = Counter()
        focal_nested_host_genes: Counter[str] = Counter()
        per_genome_ov_genes: Counter[str] = Counter()
        per_genome_bb_genes: Counter[str] = Counter()
        for inst in instances:
            per_genome_bb_genes[inst["genome"]] += len(inst["genes"])

        n_ov_rows = 0
        n_ov_genes_all = 0
        with open_text_auto(ov_path) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                n_ov_rows += 1
                genome = str(row["genome"])
                chrom = str(row["chromosome"])
                reason = str(row.get("reason", UNKNOWN))
                micro = str(row.get("micro_event", "unclassified_overlay"))
                rel = str(row.get("relation", UNKNOWN))
                genes = _parse_gene_list(row.get("genes", ""))
                n_g_row = len(genes)
                n_ov_genes_all += n_g_row
                per_genome_ov_genes[genome] += n_g_row
                all_reason[reason] += 1
                all_micro[micro] += 1
                all_rel[rel] += 1
                if genome == chosen_focal:
                    focal_reason[reason] += 1
                    focal_micro[micro] += 1
                    focal_rel[rel] += 1
                    host_aid = str(row.get("host_atom_id", "none"))
                    if rel == "nested" and host_aid not in ("none", "", UNKNOWN):
                        focal_nested_host_stretches[host_aid] += 1
                        focal_nested_host_genes[host_aid] += n_g_row
                    focal_overlay_genes.update(genes)
                    focal_overlay_genes_by_micro[micro].update(genes)
                    s_o = int(row["start_order"])
                    e_o = int(row["end_order"])
                    for idx_g, gid in enumerate(genes):
                        if gid in gene_coords and gene_coords[gid][0] == chrom:
                            ord_pos = gene_coords[gid][3]
                        else:
                            ord_pos = (
                                s_o + int(round((e_o - s_o) * idx_g / max(1, n_g_row - 1)))
                                if n_g_row > 1
                                else s_o
                            )
                        focal_overlay_gene_events[chrom].append((ord_pos, micro))

        per_genome_frac = {
            g: round(
                per_genome_ov_genes[g]
                / max(1, per_genome_ov_genes[g] + per_genome_bb_genes[g]),
                6,
            )
            for g in all_genomes
        }
        overlay_summary = {
            "status": "loaded",
            "total_overlay_stretches": n_ov_rows,
            "total_overlay_genes": n_ov_genes_all,
            "by_reason": dict(sorted(all_reason.items())),
            "by_micro_event": dict(sorted(all_micro.items())),
            "by_relation": dict(sorted(all_rel.items())),
            "focal_genome": chosen_focal,
            "focal_unique_overlay_genes": len(focal_overlay_genes),
            "focal_unique_backbone_genes": len(focal_backbone_genes),
            "focal_overlay_gene_fraction": round(
                len(focal_overlay_genes)
                / max(1, len(focal_overlay_genes) + len(focal_backbone_genes)),
                6,
            ),
            "focal_by_reason": dict(sorted(focal_reason.items())),
            "focal_by_micro_event": dict(sorted(focal_micro.items())),
            "focal_by_relation": dict(sorted(focal_rel.items())),
            "top_nested_overlay_host_atoms": [
                {
                    "atom_id": aid,
                    "n_nested_stretches": focal_nested_host_stretches[aid],
                    "n_nested_genes": cnt,
                }
                for aid, cnt in sorted(
                    focal_nested_host_genes.items(), key=lambda kv: (-kv[1], kv[0])
                )[:15]
            ],
            "per_genome_overlay_gene_fraction": per_genome_frac,
        }

        # Genomic-window local-instability hotspot scan (right-tailed hypergeometric + BH-FDR)
        win_size = max(10, int(cfg.overlay_window_genes))
        tot_bb_focal = sum(len(v) for v in focal_backbone_gene_orders.values())
        tot_ov_focal = sum(len(v) for v in focal_overlay_gene_events.values())
        tot_all_focal = tot_bb_focal + tot_ov_focal
        bg_rate_global = tot_ov_focal / tot_all_focal if tot_all_focal > 0 else 0.0

        raw_windows: list[dict[str, Any]] = []
        all_focal_chrs = sorted(
            set(focal_backbone_gene_orders) | set(focal_overlay_gene_events)
        )
        for chrom in all_focal_chrs:
            bb_ords = focal_backbone_gene_orders.get(chrom, [])
            ov_evs = focal_overlay_gene_events.get(chrom, [])
            all_ords = bb_ords + [o for o, _ in ov_evs]
            if not all_ords:
                continue
            max_ord = max(all_ords)
            bb_bins: Counter[int] = Counter((o - 1) // win_size for o in bb_ords if o >= 1)
            ov_bins: Counter[int] = Counter((o - 1) // win_size for o, _ in ov_evs if o >= 1)
            ov_micro_bins: dict[int, Counter[str]] = defaultdict(Counter)
            for o, micro in ov_evs:
                if o >= 1:
                    ov_micro_bins[(o - 1) // win_size][micro] += 1
            n_bins = (max_ord - 1) // win_size + 1
            for b_idx in range(n_bins):
                n_bb = bb_bins.get(b_idx, 0)
                n_ov = ov_bins.get(b_idx, 0)
                n_win = n_bb + n_ov
                if n_win < 5:
                    continue
                w_start = b_idx * win_size + 1
                w_end = (b_idx + 1) * win_size
                if n_ov > 0 and tot_all_focal > 0:
                    p_hot = float(hypergeom.sf(n_ov - 1, tot_all_focal, tot_ov_focal, n_win))
                else:
                    p_hot = 1.0
                ov_frac = n_ov / n_win
                fold = (ov_frac / bg_rate_global) if bg_rate_global > 0.0 else 0.0
                mc_c = ov_micro_bins.get(b_idx, Counter())

                # Physical coordinates if BED present
                w_sbp: int | str = UNKNOWN
                w_ebp: int | str = UNKNOWN
                w_pcs = UNKNOWN
                if bed_status == "loaded":
                    bps_w = [
                        (order_coords[(chrom, o)][1], order_coords[(chrom, o)][2])
                        for o in range(w_start, w_end + 1)
                        if (chrom, o) in order_coords
                    ]
                    if bps_w:
                        w_sbp = min(x[0] for x in bps_w)
                        w_ebp = max(x[1] for x in bps_w)
                        w_pcs = "bp"

                raw_windows.append(
                    {
                        "chrom": chrom,
                        "w_start": w_start,
                        "w_end": w_end,
                        "w_sbp": w_sbp,
                        "w_ebp": w_ebp,
                        "w_pcs": w_pcs,
                        "n_bb": n_bb,
                        "n_ov": n_ov,
                        "ov_frac": ov_frac,
                        "mc": mc_c,
                        "fold": fold,
                        "p_hot": p_hot,
                    }
                )

        q_wins = benjamini_hochberg([w["p_hot"] for w in raw_windows])
        for w, qw in zip(raw_windows, q_wins):
            q_val = float(qw) if isinstance(qw, (int, float)) else 1.0
            overlay_hotspots.append(
                OverlayWindowHotspotRecord(
                    genome=chosen_focal,
                    chromosome=w["chrom"],
                    window_start_order=w["w_start"],
                    window_end_order=w["w_end"],
                    coordinate_system="gene_order",
                    window_start_bp=w["w_sbp"],
                    window_end_bp=w["w_ebp"],
                    physical_coordinate_system=w["w_pcs"],
                    n_backbone_genes=w["n_bb"],
                    n_overlay_genes=w["n_ov"],
                    overlay_fraction=round(w["ov_frac"], 6),
                    n_micro_inversion=w["mc"].get("micro_inversion", 0),
                    n_transposed_insertion=w["mc"].get("transposed_insertion", 0),
                    n_paralog_shadow=w["mc"].get("paralog_shadow", 0),
                    n_breakpoint_region_residue=w["mc"].get(
                        "breakpoint_region_residue", 0
                    ),
                    n_unclassified_overlay=w["mc"].get("unclassified_overlay", 0),
                    expected_overlay_rate=round(bg_rate_global, 6),
                    fold_enrichment=round(w["fold"], 4),
                    p_hotspot_exact=w["p_hot"],
                    q_hotspot_bh=q_val,
                    is_hotspot=(q_val <= cfg.fdr_alpha and w["ov_frac"] > bg_rate_global),
                )
            )
        overlay_hotspots.sort(
            key=lambda r: (
                0 if r.is_hotspot else 1,
                r.q_hotspot_bh,
                r.p_hotspot_exact,
                -r.n_overlay_genes,
                r.chromosome,
                r.window_start_order,
            )
        )

    # Taxon-agnostic functional enrichment (when annotation_tsv provided)
    annotation_status = UNKNOWN
    functional_enrichment: list[FunctionalEnrichmentRecord] = []
    if annotation_tsv is not None:
        gene_to_cats, annotation_status = _load_annotations(
            annotation_tsv,
            chosen_focal,
            category_rules=category_rules,
            gene_col=annotation_gene_col,
            category_col=annotation_category_col,
            genome_col=annotation_genome_col,
            delimiter=annotation_delimiter,
        )
        if annotation_status == "loaded":
            if focal_overlay_genes and focal_backbone_genes:
                functional_enrichment.extend(
                    fisher_enrichment_table(
                        focal_overlay_genes,
                        focal_backbone_genes,
                        gene_to_cats,
                        contrast="overlays_vs_backbone",
                        min_category_genes=cfg.min_category_genes,
                    )
                )
            if focal_celb_genes and focal_non_celb_backbone_genes:
                functional_enrichment.extend(
                    fisher_enrichment_table(
                        focal_celb_genes,
                        focal_non_celb_backbone_genes,
                        gene_to_cats,
                        contrast="celb_vs_non_celb_backbone",
                        min_category_genes=cfg.min_category_genes,
                    )
                )
            if cfg.include_micro_event_enrichment and focal_backbone_genes:
                for micro_type in MICRO_EVENT_TYPES:
                    m_genes = focal_overlay_genes_by_micro.get(micro_type, set())
                    if len(m_genes) >= cfg.min_category_genes:
                        functional_enrichment.extend(
                            fisher_enrichment_table(
                                m_genes,
                                focal_backbone_genes,
                                gene_to_cats,
                                contrast=f"micro_event:{micro_type}_vs_backbone",
                                min_category_genes=cfg.min_category_genes,
                            )
                        )

    # -----------------------------------------------------------------------
    # Pillar (d): Chromosome-Scale Structural Regimes & Polyploid Retention
    # -----------------------------------------------------------------------
    # Choose comparator genomes (excluding focal, scaffolds, and optionally basal outgroups)
    non_focal = [g for g in all_genomes if g != chosen_focal]
    excluded_scaf = [
        g for g in non_focal if cfg.exclude_scaffold_comparators and g in scaffold_genomes
    ]
    comp_pool = [g for g in non_focal if g not in set(excluded_scaf)]
    if cfg.exclude_basal_outgroups_in_chr_regimes and basal_outgroups:
        ingroup_comp = [g for g in comp_pool if g not in basal_outgroups]
        if len(ingroup_comp) >= 2:
            comp_pool = ingroup_comp
    if not comp_pool:
        comp_pool = list(non_focal)

    # Pre-index per-comparator genome atom placements & directed adjacencies
    comp_atom_chrs: dict[str, dict[str, list[tuple[str, int, int]]]] = {}
    comp_chr_total_cols: dict[str, Counter[str]] = {}
    comp_directed_adjs: dict[str, set[tuple[str, str]]] = {}
    for g in comp_pool:
        amap: dict[str, list[tuple[str, int, int]]] = defaultdict(list)
        ctot: Counter[str] = Counter()
        dadjs: set[tuple[str, str]] = set()
        for ch, lst in by_genome_chr.get(g, {}).items():
            for inst in lst:
                amap[inst["atom_id"]].append((ch, inst["n_columns"], inst["start_order"]))
                ctot[ch] += inst["n_columns"]
            for left, right in zip(lst, lst[1:]):
                if left["orientation"] in {"+", "-"} and right["orientation"] in {"+", "-"}:
                    le = f"{left['atom_id']}:{'t' if left['orientation'] == '+' else 'h'}"
                    re_ = f"{right['atom_id']}:{'h' if right['orientation'] == '+' else 't'}"
                    dadjs.add((le, re_) if le <= re_ else (re_, le))
        comp_atom_chrs[g] = dict(amap)
        comp_chr_total_cols[g] = ctot
        comp_directed_adjs[g] = dadjs

    raw_chr_metrics: list[dict[str, Any]] = []
    for chrom in sorted(focal_by_chr):
        lst = focal_by_chr[chrom]
        n_at = len(lst)
        cols_arr = [r["n_columns"] for r in lst]
        tot_cols = sum(cols_arr)
        mean_c = tot_cols / max(1, n_at)
        med_c = float(statistics.median(cols_arr))
        max_c = max(cols_arr)
        atoms_per_100 = 100.0 * n_at / max(1, tot_cols)

        # Physical span of chromosome (from BED if available)
        chr_span_mb: float | str = UNKNOWN
        atoms_per_mb: float | str = UNKNOWN
        if bed_status == "loaded":
            chr_bps = [
                (focal_inst_phys[r["instance_id"]][0], focal_inst_phys[r["instance_id"]][1])
                for r in lst
                if r["instance_id"] in focal_inst_phys
            ]
            if chr_bps:
                span_bp = max(x[1] for x in chr_bps) - min(x[0] for x in chr_bps)
                if span_bp > 0:
                    chr_span_mb = round(span_bp / 1_000_000.0, 6)
                    atoms_per_mb = round(n_at / (span_bp / 1_000_000.0), 4)

        per_comp_H: dict[str, float] = {}
        per_comp_fdom: dict[str, float] = {}
        per_comp_rdom: dict[str, float] = {}
        per_comp_inter_sw: list[float] = []
        per_comp_intra_rearr: list[float] = []

        for g in comp_pool:
            amap = comp_atom_chrs[g]
            # Map focal chromosome columns to comparator chromosomes
            # For multi-copy atoms in g, split weight evenly across copies to avoid bias
            partner_cols: Counter[str] = Counter()
            shared_cols = 0.0
            for inst in lst:
                hits = amap.get(inst["atom_id"])
                if not hits:
                    continue
                w_each = inst["n_columns"] / len(hits)
                shared_cols += inst["n_columns"]
                for h_chr, _, _ in hits:
                    partner_cols[h_chr] += w_each
            if shared_cols <= 0.0:
                continue
            H_g = 0.0
            top_chr = ""
            top_w = -1.0
            for p_chr, w in sorted(partner_cols.items()):
                p = w / shared_cols
                if p > 0.0:
                    H_g -= p * math.log2(p)
                if w > top_w:
                    top_w = w
                    top_chr = p_chr
            fdom_g = top_w / shared_cols
            rev_denom = max(top_w, float(comp_chr_total_cols[g].get(top_chr, 0)))
            rdom_g = min(fdom_g, (top_w / rev_denom) if rev_denom > 0.0 else 0.0)
            per_comp_H[g] = max(0.0, H_g)
            per_comp_fdom[g] = fdom_g
            per_comp_rdom[g] = rdom_g

            # Adjacent-Atom inter-chr switching vs intra-chr rearrangement
            if n_at >= 2:
                dadjs = comp_directed_adjs[g]
                n_pairs_both = 0
                n_inter_sw = 0
                n_same_chr = 0
                n_intra_broken = 0
                for left, right in zip(lst, lst[1:]):
                    lh = amap.get(left["atom_id"])
                    rh = amap.get(right["atom_id"])
                    if not lh or not rh:
                        continue
                    n_pairs_both += 1
                    l_chrs = {x[0] for x in lh}
                    r_chrs = {x[0] for x in rh}
                    if not (l_chrs & r_chrs):
                        n_inter_sw += 1
                    else:
                        n_same_chr += 1
                        if left["orientation"] in {"+", "-"} and right["orientation"] in {"+", "-"}:
                            le = f"{left['atom_id']}:{'t' if left['orientation'] == '+' else 'h'}"
                            re_ = f"{right['atom_id']}:{'h' if right['orientation'] == '+' else 't'}"
                            adj_key = (le, re_) if le <= re_ else (re_, le)
                            if adj_key not in dadjs:
                                n_intra_broken += 1
                if n_pairs_both > 0:
                    per_comp_inter_sw.append(n_inter_sw / n_pairs_both)
                if n_same_chr > 0:
                    per_comp_intra_rearr.append(n_intra_broken / n_same_chr)

        n_used = len(per_comp_H)
        if n_used > 0:
            med_H = float(statistics.median(per_comp_H.values()))
            eff_k = 2.0 ** med_H
            med_fdom = float(statistics.median(per_comp_fdom.values()))
            med_rdom = float(statistics.median(per_comp_rdom.values()))
            if species_tree is not None:
                # Clade-balanced mean across root-child clades (or immediate clade groups)
                by_clade: dict[frozenset[str], list[float]] = defaultdict(list)
                for g, hv in per_comp_H.items():
                    by_clade[species_tree.root_clade(g)].append(hv)
                cw_H: float | str = round(
                    sum(statistics.mean(vs) for vs in by_clade.values())
                    / max(1, len(by_clade)),
                    6,
                )
            else:
                cw_H = UNKNOWN
        else:
            med_H = None
            eff_k = None
            med_fdom = None
            med_rdom = None
            cw_H = UNKNOWN

        inter_sw_val = (
            float(statistics.mean(per_comp_inter_sw)) if per_comp_inter_sw else None
        )
        intra_rearr_val = (
            float(statistics.mean(per_comp_intra_rearr))
            if per_comp_intra_rearr
            else None
        )

        raw_chr_metrics.append(
            {
                "chrom": chrom,
                "n_atoms": n_at,
                "total_columns": tot_cols,
                "mean_c": mean_c,
                "med_c": med_c,
                "max_c": max_c,
                "atoms_per_100": atoms_per_100,
                "span_mb": chr_span_mb,
                "atoms_per_mb": atoms_per_mb,
                "n_used": n_used,
                "med_H": med_H,
                "cw_H": cw_H,
                "eff_k": eff_k,
                "med_fdom": med_fdom,
                "med_rdom": med_rdom,
                "inter_sw": inter_sw_val,
                "intra_rearr": intra_rearr_val,
            }
        )

    # Standardize inter-chromosomal conservation z-score across focal chromosomes
    valid_H = [m["med_H"] for m in raw_chr_metrics if m["med_H"] is not None]
    mean_H = float(statistics.mean(valid_H)) if len(valid_H) >= 2 else None
    std_H = float(statistics.stdev(valid_H)) if len(valid_H) >= 2 else None

    chromosome_regimes: list[ChromosomeRegimeRecord] = []
    for m in raw_chr_metrics:
        med_H = m["med_H"]
        inter_sw = m["inter_sw"]
        intra_r = m["intra_rearr"]
        med_rdom = m["med_rdom"]

        if med_H is not None and mean_H is not None and std_H is not None and std_H > 0.0:
            z_cons: float | str = round((mean_H - med_H) / std_H, 4)
        else:
            z_cons = UNKNOWN

        if intra_r is not None and inter_sw is not None:
            ratio_out: float | str = round(intra_r / (inter_sw + 0.01), 4)
        else:
            ratio_out = UNKNOWN

        if m["n_used"] < 2 or m["total_columns"] < min_scale_k or med_H is None:
            regime = "insufficient_data"
        elif (
            med_H <= 0.15
            and (med_rdom is not None and med_rdom >= 0.85)
            and (inter_sw is None or inter_sw <= 0.05)
        ):
            if m["n_atoms"] <= 2 and (intra_r is None or intra_r <= 0.10):
                regime = "intact_stable_chromosome"
            else:
                regime = "ohno_conserved_chromosome"
        elif med_H >= 0.75 or (inter_sw is not None and inter_sw >= 0.25):
            regime = "rearrangement_active_chromosome"
        else:
            regime = "standard_chromosome"

        chromosome_regimes.append(
            ChromosomeRegimeRecord(
                genome=chosen_focal,
                chromosome=m["chrom"],
                n_atoms=m["n_atoms"],
                total_columns=m["total_columns"],
                mean_cols_per_atom=round(m["mean_c"], 3),
                median_cols_per_atom=round(m["med_c"], 3),
                max_atom_cols=m["max_c"],
                atoms_per_100_cols=round(m["atoms_per_100"], 4),
                span_mb=m["span_mb"],
                atoms_per_mb=m["atoms_per_mb"],
                n_comparators_used=m["n_used"],
                n_draft_comparators_excluded=len(excluded_scaf),
                inter_chr_partner_entropy=(
                    round(med_H, 6) if med_H is not None else UNKNOWN
                ),
                inter_chr_partner_entropy_clade_weighted=m["cw_H"],
                effective_partner_chromosomes=(
                    round(m["eff_k"], 4) if m["eff_k"] is not None else UNKNOWN
                ),
                forward_dominance=(
                    round(m["med_fdom"], 6) if m["med_fdom"] is not None else UNKNOWN
                ),
                reciprocal_dominance=(
                    round(med_rdom, 6) if med_rdom is not None else UNKNOWN
                ),
                inter_chr_switch_rate=(
                    round(inter_sw, 6) if inter_sw is not None else UNKNOWN
                ),
                intra_chr_rearrangement_rate=(
                    round(intra_r, 6) if intra_r is not None else UNKNOWN
                ),
                intra_to_inter_ratio=ratio_out,
                inter_conservation_zscore=z_cons,
                regime_class=regime,
                confidence_scale=CONFIDENCE_SCALE,
            )
        )

    # Quantitative chromosome-size vs stability tests (100% taxon-agnostic)
    chr_size_tests: dict[str, Any] = {"status": UNKNOWN}
    valid_chr_for_corr = [
        r
        for r in chromosome_regimes
        if isinstance(r.inter_chr_partner_entropy, (int, float))
    ]
    def _safe_spearman(xs: Sequence[float], ys: Sequence[float]) -> tuple[float | str, float | str]:
        if len(xs) < 3 or len(set(xs)) < 2 or len(set(ys)) < 2:
            return UNKNOWN, UNKNOWN
        rho, pval = spearmanr(xs, ys)
        if not (math.isfinite(float(rho)) and math.isfinite(float(pval))):
            return UNKNOWN, UNKNOWN
        return round(float(rho), 6), float(pval)

    if len(valid_chr_for_corr) >= 6:
        sizes_col = [float(r.total_columns) for r in valid_chr_for_corr]
        ent_vals = [float(r.inter_chr_partner_entropy) for r in valid_chr_for_corr]
        frag_vals = [float(r.atoms_per_100_cols) for r in valid_chr_for_corr]
        rho_ent, p_ent = _safe_spearman(sizes_col, ent_vals)
        rho_frag, p_frag = _safe_spearman(sizes_col, frag_vals)

        ordered_sz = sorted(valid_chr_for_corr, key=lambda r: (r.total_columns, r.chromosome))
        k_tertile = max(2, len(ordered_sz) // 3)
        small_grp = ordered_sz[:k_tertile]
        large_grp = ordered_sz[-k_tertile:]
        _, p_mwu_ent = mannwhitneyu(
            [float(r.inter_chr_partner_entropy) for r in small_grp],
            [float(r.inter_chr_partner_entropy) for r in large_grp],
            alternative="two-sided",
        )
        _, p_mwu_nat = mannwhitneyu(
            [float(r.n_atoms) for r in small_grp],
            [float(r.n_atoms) for r in large_grp],
            alternative="two-sided",
        )
        mb_valid = [
            r
            for r in valid_chr_for_corr
            if isinstance(r.span_mb, (int, float))
            and isinstance(r.atoms_per_mb, (int, float))
        ]
        if len(mb_valid) >= 6:
            mb_sizes = [float(r.span_mb) for r in mb_valid]
            mb_ents = [float(r.inter_chr_partner_entropy) for r in mb_valid]
            mb_apmb = [float(r.atoms_per_mb) for r in mb_valid]
            rho_mb_ent, p_mb_ent = _safe_spearman(mb_sizes, mb_ents)
            rho_mb_apmb, p_mb_apmb = _safe_spearman(mb_sizes, mb_apmb)
        else:
            rho_mb_ent = p_mb_ent = rho_mb_apmb = p_mb_apmb = UNKNOWN

        chr_size_tests = {
            "status": "tested",
            "n_chromosomes": len(valid_chr_for_corr),
            "spearman_size_vs_inter_entropy_rho": rho_ent,
            "spearman_size_vs_inter_entropy_p": p_ent,
            "spearman_size_vs_atoms_per_100cols_rho": rho_frag,
            "spearman_size_vs_atoms_per_100cols_p": p_frag,
            "spearman_span_mb_vs_inter_entropy_rho": rho_mb_ent,
            "spearman_span_mb_vs_inter_entropy_p": p_mb_ent,
            "spearman_span_mb_vs_atoms_per_mb_rho": rho_mb_apmb,
            "spearman_span_mb_vs_atoms_per_mb_p": p_mb_apmb,
            "tertile_size": k_tertile,
            "small_tertile_median_atoms": round(
                float(statistics.median(r.n_atoms for r in small_grp)), 3
            ),
            "large_tertile_median_atoms": round(
                float(statistics.median(r.n_atoms for r in large_grp)), 3
            ),
            "small_tertile_median_inter_entropy": round(
                float(statistics.median(float(r.inter_chr_partner_entropy) for r in small_grp)),
                6,
            ),
            "large_tertile_median_inter_entropy": round(
                float(statistics.median(float(r.inter_chr_partner_entropy) for r in large_grp)),
                6,
            ),
            "mwu_small_vs_large_inter_entropy_p": float(p_mwu_ent),
            "mwu_small_vs_large_n_atoms_p": float(p_mwu_nat),
        }

    # Polyploid Multi-Copy Retention & Copy-Slot Dominance Asymmetry
    atom_breadth_map: dict[str, float] = {
        r.atom_id: (
            float(r.pd_fraction)
            if isinstance(r.pd_fraction, (int, float))
            else float(r.genome_fraction)
        )
        for r in atom_records_raw
    }
    atom_med_cols_map: dict[str, float] = {
        r.atom_id: float(r.median_n_columns) for r in atom_records_raw
    }

    polyploid_records: list[GenomePolyploidRetentionRecord] = []
    for genome in all_genomes:
        g_by_atom: dict[str, list[dict[str, Any]]] = defaultdict(list)
        for ch_lst in by_genome_chr.get(genome, {}).values():
            for inst in ch_lst:
                g_by_atom[inst["atom_id"]].append(inst)

        n_fams = len(g_by_atom)
        n_inst = sum(len(v) for v in g_by_atom.values())
        hist: Counter[str] = Counter()
        single_fams: list[str] = []
        multi_fams: list[str] = []
        asym_ratios: list[float] = []
        n_asym = 0
        slot_pair_wins: Counter[str] = Counter()
        slot_pair_total = 0

        for aid, ilst in g_by_atom.items():
            k = len(ilst)
            hist["4+" if k >= 4 else str(k)] += 1
            if k == 1:
                single_fams.append(aid)
            else:
                multi_fams.append(aid)
                cs = sorted((int(x["n_columns"]) for x in ilst), reverse=True)
                hi_c, lo_c = cs[0], cs[-1]
                asym_ratios.append((hi_c - lo_c) / max(1, hi_c + lo_c))
                if hi_c > lo_c:
                    n_asym += 1
                # Copy-slot dominance across distinct non-unknown phased slots
                slotted = [
                    (x["copy_slot_id"], int(x["n_columns"]))
                    for x in ilst
                    if x["copy_slot_id"] not in (UNKNOWN, "single", "none", "")
                ]
                if len(slotted) >= 2:
                    by_slot: dict[str, int] = defaultdict(int)
                    for sl, nc in slotted:
                        by_slot[sl] += nc
                    if len(by_slot) >= 2:
                        top_two = sorted(by_slot.items(), key=lambda kv: (-kv[1], kv[0]))
                        if top_two[0][1] > top_two[1][1]:
                            slot_pair_wins[top_two[0][0]] += 1
                            slot_pair_total += 1

        max_cp = max((len(v) for v in g_by_atom.values()), default=0)
        if (
            len(multi_fams) >= cfg.min_polyploid_group_size
            and len(single_fams) >= cfg.min_polyploid_group_size
        ):
            mc_cols = [atom_med_cols_map[a] for a in multi_fams]
            sc_cols = [atom_med_cols_map[a] for a in single_fams]
            _, p_len = mannwhitneyu(mc_cols, sc_cols, alternative="two-sided")
            med_mc_c: float | str = round(float(statistics.median(mc_cols)), 3)
            med_sc_c: float | str = round(float(statistics.median(sc_cols)), 3)
            p_len_out: float | str = float(p_len)

            mc_br = [atom_breadth_map[a] for a in multi_fams]
            sc_br = [atom_breadth_map[a] for a in single_fams]
            _, p_br = mannwhitneyu(mc_br, sc_br, alternative="two-sided")
            med_mc_b: float | str = round(float(statistics.median(mc_br)), 6)
            med_sc_b: float | str = round(float(statistics.median(sc_br)), 6)
            p_br_out: float | str = float(p_br)
        else:
            med_mc_c = med_sc_c = p_len_out = UNKNOWN
            med_mc_b = med_sc_b = p_br_out = UNKNOWN

        if asym_ratios:
            mean_asym: float | str = round(float(statistics.mean(asym_ratios)), 6)
            asym_frac: float | str = round(n_asym / len(asym_ratios), 6)
        else:
            mean_asym = asym_frac = UNKNOWN

        if slot_pair_total >= cfg.min_polyploid_group_size:
            top_slot, top_wins = sorted(
                slot_pair_wins.items(), key=lambda kv: (-kv[1], kv[0])
            )[0]
            slot_p = float(binomtest(top_wins, slot_pair_total, 0.5, alternative="two-sided").pvalue)
            slot_st = "tested"
            dom_slot = top_slot
        elif slot_pair_total > 0:
            slot_st = "insufficient_paired_slots"
            slot_p = UNKNOWN
            dom_slot = UNKNOWN
        else:
            slot_st = "no_copy_slots"
            slot_p = UNKNOWN
            dom_slot = UNKNOWN

        polyploid_records.append(
            GenomePolyploidRetentionRecord(
                genome=genome,
                n_atom_families=n_fams,
                n_atom_instances=n_inst,
                mean_copy_number=round(n_inst / max(1, n_fams), 4),
                max_copy_number=max_cp,
                n_single_copy_families=len(single_fams),
                n_multi_copy_families=len(multi_fams),
                multi_copy_family_fraction=round(len(multi_fams) / max(1, n_fams), 6),
                copy_histogram={k: hist.get(k, 0) for k in ("1", "2", "3", "4+")},
                median_cols_multi_copy=med_mc_c,
                median_cols_single_copy=med_sc_c,
                p_copy_length_mwu=p_len_out,
                median_breadth_multi_copy=med_mc_b,
                median_breadth_single_copy=med_sc_b,
                p_copy_breadth_mwu=p_br_out,
                mean_homeolog_asymmetry=mean_asym,
                asymmetric_family_fraction=asym_frac,
                copy_slot_dominance_status=slot_st,
                copy_slot_dominance_p=slot_p,
                dominant_copy_slot=dom_slot,
            )
        )

    # Panel-level overview
    reuse_class_counts = Counter(r.reuse_class for r in reuse_records)
    regime_class_counts = Counter(r.regime_class for r in chromosome_regimes)
    panel_summary = {
        "n_genomes": n_total_genomes,
        "genomes": all_genomes,
        "n_atom_families": len(by_atom),
        "n_atom_instances": len(instances),
        "min_scale_k": min_scale_k,
        "total_tree_pd": round(total_tree_pd, 6) if species_tree is not None else UNKNOWN,
        "basal_outgroups": sorted(basal_outgroups),
        "detected_scaffold_genomes": sorted(scaffold_genomes),
        "comparator_genomes_for_chr_regimes": sorted(comp_pool),
        "celb_candidates": sum(r.celb_status == "celb_candidate" for r in atom_records_raw),
        "single_atom_chromosomes": sum(
            r.celb_status == "single_atom_chromosome" for r in atom_records_raw
        ),
        "reuse_class_counts": dict(sorted(reuse_class_counts.items())),
        "total_excess_reuse_transitions": (
            int(total_excess_r) if species_tree is not None else UNKNOWN
        ),
        "chromosome_regime_counts": dict(sorted(regime_class_counts.items())),
        "chromosome_size_regime_tests": chr_size_tests,
        "polyploid_genomes_detected": [
            r.genome for r in polyploid_records if r.multi_copy_family_fraction >= 0.15
        ],
    }

    result = LinkageBiologyResult(
        run_dir=str(run_path),
        focal_genome=chosen_focal,
        focal_genome_selection=focal_sel,
        seed=int(seed),
        tree_source=tree_source,
        bed_status=bed_status,
        annotation_status=annotation_status,
        overlay_status=overlay_status,
        hierarchical_status=hierarchical_status,
        config=cfg,
        panel_summary=panel_summary,
        atom_conservation=atom_records_raw,
        breakpoint_reuse=reuse_records,
        boundary_stratigraphy=stratigraphy_records,
        node_condensation=node_condensation,
        overlay_summary=overlay_summary,
        overlay_hotspots=overlay_hotspots,
        functional_enrichment=functional_enrichment,
        chromosome_regimes=chromosome_regimes,
        polyploid_retention=polyploid_records,
    )
    if outdir is not None:
        result.write(outdir)
    return result


# ---------------------------------------------------------------------------
# Deterministic TSV & JSON Exporters
# ---------------------------------------------------------------------------


def _fmt_cell(val: Any) -> str:
    if isinstance(val, bool):
        return "true" if val else "false"
    if isinstance(val, (list, tuple, dict)):
        return json.dumps(val, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    if isinstance(val, float):
        return f"{val:.6g}" if abs(val) < 1e-4 and val != 0.0 else str(round(val, 6))
    return str(val)


def write_linkage_biology(
    result: LinkageBiologyResult,
    outdir: str | Path,
    *,
    gzip_outputs: bool = False,
) -> dict[str, tuple[str, int]]:
    """Write all deterministic TSV tables and JSON summary to ``outdir``."""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    suffix = ".gz" if gzip_outputs else ""
    written: dict[str, tuple[str, int]] = {}

    def _dump_records(filename: str, records: Sequence[Any], fields: Sequence[str]) -> None:
        path = out / f"{filename}{suffix}"
        rows = (
            [_fmt_cell(getattr(r, f)) for f in fields]
            for r in records
        )
        written[path.name] = write_tsv_hashed(
            path, list(fields), rows, gzip_output=gzip_outputs
        )

    _dump_records(
        "atom_conservation.tsv",
        result.atom_conservation,
        [
            "atom_id", "n_genomes", "total_genomes", "genome_fraction", "n_instances",
            "mean_copy_per_carrier", "max_copy_in_panel", "n_multi_copy_genomes",
            "single_copy_fraction", "consensus_n_columns", "median_n_columns",
            "phylo_diversity", "pd_fraction", "n_root_clades", "mrca_node",
            "spans_basal_outgroup", "focal_genome", "focal_chromosome",
            "focal_instance_id", "focal_n_columns", "focal_start_order",
            "focal_end_order", "focal_gene_span", "focal_column_density",
            "coordinate_system", "focal_start_bp", "focal_end_bp", "focal_span_bp",
            "focal_span_mb", "focal_cols_per_mb", "relative_intergenic_expansion",
            "physical_coordinate_system", "chr_atom_count", "chr_total_columns",
            "min_scale_k", "p_chr_broken_stick", "q_chr_bh", "p_mc_broken_stick",
            "p_genome_exp", "q_genome_bh", "p_chr_mb_broken_stick", "q_chr_mb_bh",
            "conservation_score", "confidence_scale", "celb_status",
            "null_model_status",
        ],
    )
    _dump_records(
        "breakpoint_reuse.tsv",
        result.breakpoint_reuse,
        [
            "extremity_id", "atom_id", "end", "n_carrier_genomes",
            "carrier_pd_fraction", "n_distinct_partners", "n_non_terminal_partners",
            "partner_states", "n_observed_refined_genomes",
            "n_projected_refined_genomes", "n_observed_independent_clades",
            "n_parsimony_transitions", "n_independent_clades",
            "root_state_ambiguity", "excess_reuse_transitions", "p_reuse_exact",
            "q_reuse_bh", "p_reuse_mc", "reuse_class", "focal_genome",
            "focal_chromosome", "focal_boundary_order", "coordinate_system",
            "focal_boundary_bp", "physical_coordinate_system", "focal_refined_status",
        ],
    )
    _dump_records(
        "boundary_stratigraphy.tsv",
        result.boundary_stratigraphy,
        [
            "genome", "chromosome", "left_atom_id", "right_atom_id",
            "left_instance_id", "right_instance_id", "left_extremity",
            "right_extremity", "left_end_order", "right_start_order", "order_gap",
            "coordinate_system", "refined_boundary_status", "refined_left_order",
            "refined_right_order", "refined_width", "left_end_bp", "right_start_bp",
            "gap_bp", "physical_coordinate_system", "closure_node",
            "deepest_intact_node", "break_emergence_node", "n_intact_ancestors",
            "total_lineage_ancestors", "linkage_age_fraction",
            "extremity_reuse_class_left", "extremity_reuse_class_right",
            "max_extremity_transitions",
        ],
    )
    _dump_records(
        "node_condensation.tsv",
        result.node_condensation,
        [
            "node_id", "is_root", "n_leaves", "clade_pd", "pd_fraction",
            "atom_instances", "hierarchical_instances", "hierarchical_blocks",
            "atom_boundaries", "closed_boundaries", "open_boundaries",
            "boundary_closure_fraction", "condensation_ratio", "median_atoms_per_hb",
            "max_atoms_per_hb", "focal_in_clade", "focal_hierarchical_instances",
            "focal_closed_boundaries", "focal_max_atoms_in_hb",
        ],
    )
    _dump_records(
        "overlay_hotspots.tsv",
        result.overlay_hotspots,
        [
            "genome", "chromosome", "window_start_order", "window_end_order",
            "coordinate_system", "window_start_bp", "window_end_bp",
            "physical_coordinate_system", "n_backbone_genes", "n_overlay_genes",
            "overlay_fraction", "n_micro_inversion", "n_transposed_insertion",
            "n_paralog_shadow", "n_breakpoint_region_residue",
            "n_unclassified_overlay", "expected_overlay_rate", "fold_enrichment",
            "p_hotspot_exact", "q_hotspot_bh", "is_hotspot",
        ],
    )
    _dump_records(
        "functional_enrichment.tsv",
        result.functional_enrichment,
        [
            "contrast", "category", "n_target_in_cat", "n_target_not_in_cat",
            "n_bg_in_cat", "n_bg_not_in_cat", "target_fraction", "bg_fraction",
            "fold_enrichment", "log2_fold_enrichment", "odds_ratio",
            "log2_odds_ratio_ha", "p_two_sided", "q_two_sided_bh", "p_enriched",
            "q_enriched_bh", "p_depleted", "q_depleted_bh", "direction",
        ],
    )
    _dump_records(
        "chromosome_regimes.tsv",
        result.chromosome_regimes,
        [
            "genome", "chromosome", "n_atoms", "total_columns", "mean_cols_per_atom",
            "median_cols_per_atom", "max_atom_cols", "atoms_per_100_cols",
            "span_mb", "atoms_per_mb", "n_comparators_used",
            "n_draft_comparators_excluded", "inter_chr_partner_entropy",
            "inter_chr_partner_entropy_clade_weighted",
            "effective_partner_chromosomes", "forward_dominance",
            "reciprocal_dominance", "inter_chr_switch_rate",
            "intra_chr_rearrangement_rate", "intra_to_inter_ratio",
            "inter_conservation_zscore", "regime_class", "confidence_scale",
        ],
    )
    _dump_records(
        "polyploid_retention.tsv",
        result.polyploid_retention,
        [
            "genome", "n_atom_families", "n_atom_instances", "mean_copy_number",
            "max_copy_number", "n_single_copy_families", "n_multi_copy_families",
            "multi_copy_family_fraction", "copy_histogram", "median_cols_multi_copy",
            "median_cols_single_copy", "p_copy_length_mwu",
            "median_breadth_multi_copy", "median_breadth_single_copy",
            "p_copy_breadth_mwu", "mean_homeolog_asymmetry",
            "asymmetric_family_fraction", "copy_slot_dominance_status",
            "copy_slot_dominance_p", "dominant_copy_slot",
        ],
    )

    summary_path = out / f"linkage_biology_summary.json{suffix}"
    written[summary_path.name] = write_json_hashed(
        summary_path, result.to_summary_dict(), gzip_output=gzip_outputs
    )
    return written


__all__ = [
    "AtomConservationRecord",
    "BoundaryStratigraphyRecord",
    "BreakpointReuseRecord",
    "CONFIDENCE_SCALE",
    "ChromosomeRegimeRecord",
    "FunctionalEnrichmentRecord",
    "GenomePolyploidRetentionRecord",
    "LinkageBiologyConfig",
    "LinkageBiologyResult",
    "MICRO_EVENT_TYPES",
    "NodeCondensationRecord",
    "OverlayWindowHotspotRecord",
    "analyze_linkage_biology",
    "benjamini_hochberg",
    "broken_stick_continuous_sf",
    "broken_stick_discrete_sf",
    "fisher_enrichment_table",
    "sankoff_unit_parsimony",
    "write_linkage_biology",
]
