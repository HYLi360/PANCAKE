#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Per-genome assembly structural QC and noisy pseudo-chromosome detection (§2.4/§2.6).

L95-based scaffold detection identifies fragmented multi-scaffold assemblies
(e.g. hundreds of contigs), but misassembled draft pseudo-chromosomes with a
normal chromosome count (such as *Cajanus cajan* v1.0, ``n = 11``) bypass L95
filters while shattering high-quality references during signature bucketing.

This module computes two complementary, reference-free structural QC metrics
directly from multigenome atom/block chromosome sequences:

- **Private-breakpoint rate**: fraction of a genome's adjacent block pairs
  ``(a, b)`` that are absent as an adjacency in every other panel genome
  carrying both ``a`` and ``b``.  Clean scaffold breaks do *not* inflate this
  metric (scaffolds terminate rather than mis-stitching random contigs).
- **Conserved-block scatter rate**: fraction of panel-conserved block
  adjacencies (adjacent in ``>= 60%`` of eligible peer genomes carrying both
  blocks) whose two blocks land on *different chromosomes* in the target
  genome.

A diploid, non-scaffold, non-outgroup genome that simultaneously exhibits an
anomalously high private-breakpoint rate *and* an anomalously high conserved
inter-chromosomal scatter rate (both above absolute floors and above peer
medians) is flagged as ``noisy_pseudo_chromosome`` with an actionable warning.
"""

from __future__ import annotations

import math
import statistics
from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from typing import Any


def seq_l95(counts: Mapping[str, int]) -> int:
    """Fewest sequences accounting for >=95% of anchored genes/columns in one genome."""
    vals = sorted((int(v) for v in counts.values() if int(v) > 0), reverse=True)
    tot = sum(vals)
    if tot <= 0:
        return 0
    cum = 0
    for idx, val in enumerate(vals, start=1):
        cum += val
        if cum >= 0.95 * tot:
            return idx
    return len(vals)


def is_single_genome_scaffold(
    counts: Mapping[str, int],
    *,
    l95_threshold: int = 60,
    top40_chr_floor: float = 0.90,
) -> bool:
    """Classify one genome's BED/sequence counts as scaffold-level vs chromosome-level.

    Uses ``L95`` (sequences covering >=95% of genes) rather than raw sequence
    count so chromosome-level assemblies carrying minor unplaced contigs
    (e.g. 22 chromosomes with >=90% of genes plus 50 small unplaced contigs)
    are NOT falsely demoted to scaffolds.
    """
    vals = sorted((int(v) for v in counts.values() if int(v) > 0), reverse=True)
    n_seqs = len(vals)
    tot = sum(vals)
    if n_seqs == 0 or tot == 0:
        return False
    l95 = seq_l95(counts)
    if l95 > l95_threshold:
        return True
    if n_seqs <= l95_threshold:
        return False
    top40_frac = sum(vals[:40]) / tot
    return top40_frac < top40_chr_floor


def detect_panel_scaffold_genomes(
    cand_diploids: Sequence[str],
    seq_counts_by_genome: Mapping[str, Mapping[str, int]],
    *,
    tree_root: Any | None = None,
) -> tuple[set[str], dict[str, Any]]:
    """Unified panel-level scaffold detector shared by pairing and ancestral reconstruction.

    Identifies fragmented scaffold-level assemblies across 1%–90%+ scaffold ratios
    using distribution-robust contiguity metrics (L95, per-sequence column/gene
    density drop, sequence-count ratio, and optional phylogenetic nesting):
    1. Absolute low-contiguity floor (ratio-invariant up to >=90% scaffolds).
    2. Bimodal L95 log-gap confirmed by a mean per-sequence density drop.
    3. Tight lower-cluster minority outlier (catches arm-level draft scaffolds).
    4. High-N50 moderate scaffold catch (>=50 seqs with <50% median density).
    5. Tree-nested minority scaffold catch (flags fragmented drafts nested inside
       a tight low-chromosome clade while protecting external high-n sister clades).
    """
    cands = list(cand_diploids)
    if len(cands) < 2:
        return set(), {"method": "unified_contiguity_v2", "rules_triggered": [], "l95_by_genome": {}}

    l95_of: dict[str, int] = {}
    n_seqs_of: dict[str, int] = {}
    med_cols_of: dict[str, float] = {}
    mean_cols_of: dict[str, float] = {}
    for g in cands:
        cnt = {str(k): int(v) for k, v in seq_counts_by_genome.get(g, {}).items() if int(v) > 0}
        n_seqs = len(cnt)
        tot = sum(cnt.values())
        l95_of[g] = seq_l95(cnt)
        n_seqs_of[g] = n_seqs
        med_cols_of[g] = float(statistics.median(cnt.values())) if cnt else 0.0
        mean_cols_of[g] = tot / max(1, n_seqs)

    ordered = sorted(cands, key=lambda g: (l95_of[g], n_seqs_of[g], g))
    min_l95 = max(1, l95_of[ordered[0]])
    flagged: set[str] = set()
    rules_triggered: list[str] = []

    # Rule 1: Absolute low-contiguity floor (ratio-invariant)
    abs_l95_thresh = max(55, math.ceil(1.8 * min_l95))
    abs_flagged = {
        g for g in ordered
        if l95_of[g] >= abs_l95_thresh
        and (med_cols_of[g] < 120.0 or n_seqs_of[g] >= 80)
    }
    if abs_flagged:
        flagged.update(abs_flagged)
        rules_triggered.append("absolute_low_contiguity")

    # Rule 2a: Maximum bimodal L95 log-gap confirmed by contiguity drop
    best_split: tuple[float, int] | None = None
    if len(ordered) >= 3:
        for idx in range(len(ordered) - 1):
            v_lo = max(1, l95_of[ordered[idx]])
            v_hi = l95_of[ordered[idx + 1]]
            if v_hi < 12:
                continue
            ratio = v_hi / v_lo
            if ratio < 1.80:
                continue
            lo_mean = statistics.median(mean_cols_of[g] for g in ordered[: idx + 1])
            hi_mean = statistics.median(mean_cols_of[g] for g in ordered[idx + 1 :])
            if hi_mean >= 0.70 * lo_mean:
                continue
            upper_cands = ordered[idx + 1 :]
            if all(n_seqs_of[g] <= 45 and med_cols_of[g] >= 250.0 for g in upper_cands):
                continue
            if best_split is None or (ratio, idx) > best_split:
                best_split = (ratio, idx)
        if best_split is not None:
            flagged.update(ordered[best_split[1] + 1 :])
            rules_triggered.append("bimodal_l95_log_gap")

    # Rule 2b: Tight lower-cluster minority outlier (arm-level draft scaffolds)
    rem = [g for g in ordered if g not in flagged]
    if len(rem) >= 4:
        for idx in range(2, len(rem) - 1):
            lower = rem[: idx + 1]
            upper = rem[idx + 1 :]
            if len(upper) >= len(lower):
                continue
            lo_min = max(1, l95_of[lower[0]])
            lo_max = max(1, l95_of[lower[-1]])
            if lo_max / lo_min > 1.25:
                continue
            lo_med_l95 = max(1.0, float(statistics.median(l95_of[g] for g in lower)))
            hi_min = l95_of[upper[0]]
            if hi_min < 16 or hi_min / lo_med_l95 < 1.45 or hi_min / lo_max < 1.35:
                continue
            if lo_med_l95 <= 10.0 and all(
                n_seqs_of[g] <= 45 and med_cols_of[g] >= 250.0 for g in upper
            ):
                continue
            lo_med_nseqs = statistics.median(n_seqs_of[g] for g in lower)
            lo_med_mean = statistics.median(mean_cols_of[g] for g in lower)
            confirmed = {
                g for g in upper
                if n_seqs_of[g] >= 1.45 * lo_med_nseqs
                and mean_cols_of[g] < 0.85 * lo_med_mean
            }
            if confirmed:
                flagged.update(confirmed)
                rules_triggered.append("tight_cluster_minority_outlier")
                break

    # Rule 2c: High-N50 moderate scaffold catch
    rem = [g for g in ordered if g not in flagged]
    if len(rem) >= 4:
        rem_med_nseqs = statistics.median(n_seqs_of[g] for g in rem)
        rem_med_cols = statistics.median(med_cols_of[g] for g in rem)
        mod_flagged = {
            g for g in rem
            if n_seqs_of[g] >= 50
            and n_seqs_of[g] >= 2.0 * rem_med_nseqs
            and med_cols_of[g] < 0.50 * rem_med_cols
        }
        if mod_flagged and len(rem) - len(mod_flagged) >= 2:
            flagged.update(mod_flagged)
            rules_triggered.append("high_n50_moderate_scaffold")

    # Rule 2d: Tree-nested minority scaffold catch (protects external sister clades)
    rem = [g for g in ordered if g not in flagged]
    if tree_root is not None and len(rem) >= 4:
        leaf_by_name = {lf.name: lf for lf in tree_root.iter_leaves()}
        for idx in range(2, len(rem) - 1):
            lower = rem[: idx + 1]
            upper = rem[idx + 1 :]
            if len(upper) >= len(lower):
                continue
            lo_l95s = [l95_of[g] for g in lower]
            lo_q1 = max(1, lo_l95s[len(lo_l95s) // 4])
            lo_q3 = max(1, lo_l95s[(3 * len(lo_l95s)) // 4])
            if lo_q3 / lo_q1 > 1.35:
                continue
            lo_med_l95 = max(1.0, float(statistics.median(lo_l95s)))
            lo_med_nseqs = statistics.median(n_seqs_of[g] for g in lower)
            lo_med_mean = statistics.median(mean_cols_of[g] for g in lower)
            lo_leaves = [leaf_by_name[g] for g in lower if g in leaf_by_name]
            if len(lo_leaves) < 2:
                continue
            mrca = tree_root.get_common_ancestor(*lo_leaves)
            mrca_leaves = {lf.name for lf in mrca.iter_leaves()}
            nested_confirmed = {
                g for g in upper
                if g in mrca_leaves
                and l95_of[g] >= max(12, math.ceil(1.8 * lo_med_l95))
                and n_seqs_of[g] >= 1.8 * lo_med_nseqs
                and n_seqs_of[g] > l95_of[g]
                and mean_cols_of[g] < 0.60 * lo_med_mean
            }
            if nested_confirmed and len(nested_confirmed) == len(upper):
                flagged.update(nested_confirmed)
                rules_triggered.append("tree_nested_minority_scaffold")
                break

    audit = {
        "method": "unified_contiguity_v2",
        "rules_triggered": rules_triggered,
        "abs_l95_thresh": abs_l95_thresh,
        "bimodal_ratio": round(best_split[0], 3) if best_split is not None else None,
        "l95_by_genome": {g: l95_of[g] for g in ordered},
    }
    return flagged, audit


def sequences_from_atoms(
    atoms: Sequence[Mapping[str, Any]],
) -> dict[str, dict[str, list[str]]]:
    """Build collapsed per-chromosome ``atom_id`` chains from ``atoms.tsv`` rows."""
    by_locus: dict[tuple[str, str], list[tuple[int, int, str]]] = defaultdict(list)
    for row in atoms:
        genome = str(row["genome"])
        chrom = str(row["chromosome"])
        start = int(row["start_order"])
        end = int(row["end_order"])
        atom_id = str(row["atom_id"])
        by_locus[(genome, chrom)].append((start, end, atom_id))

    out: dict[str, dict[str, list[str]]] = defaultdict(dict)
    for (genome, chrom), items in sorted(by_locus.items()):
        items.sort(key=lambda item: (item[0], item[1], item[2]))
        chain: list[str] = []
        for _, _, atom_id in items:
            if not chain or chain[-1] != atom_id:
                chain.append(atom_id)
        if chain:
            out[genome][chrom] = chain
    return {g: dict(sorted(chrs.items())) for g, chrs in sorted(out.items())}


def sequences_from_full_sequences(
    sequences: Mapping[str, Mapping[str, Sequence[Mapping[str, Any]]]],
) -> dict[str, dict[str, list[str]]]:
    """Build collapsed per-chromosome ``atom_id`` chains from ``full_sequences.json``."""
    out: dict[str, dict[str, list[str]]] = {}
    for genome in sorted(sequences):
        chrom_map: dict[str, list[str]] = {}
        for chrom in sorted(sequences[genome]):
            chain: list[str] = []
            for entry in sequences[genome][chrom]:
                if entry.get("kind") != "atom":
                    continue
                atom_id = str(entry["atom_id"])
                if not chain or chain[-1] != atom_id:
                    chain.append(atom_id)
            if chain:
                chrom_map[str(chrom)] = chain
        out[str(genome)] = chrom_map
    return out


def assess_genome_assembly_qc(
    genome_chrom_sequences: Mapping[str, Mapping[str, Sequence[str]]],
    *,
    exclude_genomes: Iterable[str] = (),
    polyploid_genomes: Iterable[str] = (),
    scaffold_genomes: Iterable[str] = (),
    conserved_support_fraction: float = 0.60,
    min_conserved_others: int = 3,
    scatter_threshold: float = 0.15,
    private_bp_threshold: float = 0.35,
    min_scatter_ratio: float = 2.5,
    min_private_bp_ratio: float = 2.0,
    min_assessed_conserved: int = 20,
    min_adjacencies: int = 20,
) -> dict[str, Any]:
    """Evaluate per-genome private-breakpoint and conserved-block scatter QC.

    All genome, chromosome, and block labels are treated as literal strings
    (Hard Rule #8).  Genomes with insufficient peer support or too few
    adjacencies receive explicit ``assembly_qc_status = "unknown"`` (Hard Rule
    #4) and are never flagged.
    """
    genomes = sorted(str(g) for g in genome_chrom_sequences)
    exclude_set = {str(g) for g in exclude_genomes} & set(genomes)
    polyploid_set = {str(g) for g in polyploid_genomes} & set(genomes)
    scaffold_set = {str(g) for g in scaffold_genomes} & set(genomes)

    adj_by_g: dict[str, set[tuple[str, str]]] = {}
    present_by_g: dict[str, set[str]] = {}
    fam_chrs_by_g: dict[str, dict[str, set[str]]] = {}
    n_loci_by_g: dict[str, int] = {}

    for g in genomes:
        adjs: set[tuple[str, str]] = set()
        present: set[str] = set()
        fam_chrs: dict[str, set[str]] = defaultdict(set)
        non_empty_loci = 0
        for chrom, raw_seq in sorted(genome_chrom_sequences[g].items()):
            chrom_s = str(chrom)
            seq: list[str] = []
            for item in raw_seq:
                blk = str(item)
                fam_chrs[blk].add(chrom_s)
                if not seq or seq[-1] != blk:
                    seq.append(blk)
            if seq:
                non_empty_loci += 1
                present.update(seq)
                for a, b in zip(seq, seq[1:]):
                    if a != b:
                        adjs.add((a, b) if a < b else (b, a))
        adj_by_g[g] = adjs
        present_by_g[g] = present
        fam_chrs_by_g[g] = dict(fam_chrs)
        n_loci_by_g[g] = non_empty_loci

    # Pool used to define panel-conserved block adjacencies: exclude basal
    # outgroups and fragmented scaffolds when >=3 other genomes remain.
    non_scaf_ingroup = [
        g for g in genomes if g not in exclude_set and g not in scaffold_set
    ]
    conserved_pool = non_scaf_ingroup if len(non_scaf_ingroup) >= 3 else list(genomes)
    conserved_pool_set = set(conserved_pool)

    # Pre-index which genomes carry each block and each adjacency for O(N * E) speed.
    genomes_with_fam: dict[str, set[str]] = defaultdict(set)
    genomes_with_adj: dict[tuple[str, str], set[str]] = defaultdict(set)
    for g in genomes:
        for fam in present_by_g[g]:
            genomes_with_fam[fam].add(g)
        for pair in adj_by_g[g]:
            genomes_with_adj[pair].add(g)

    pool_pairs = sorted(
        pair for pair, gs in genomes_with_adj.items() if gs & conserved_pool_set
    )
    eff_min_others = min(min_conserved_others, max(2, len(conserved_pool) - 1))

    raw_metrics: dict[str, dict[str, Any]] = {}
    for g in genomes:
        adjs = adj_by_g[g]
        n_adj = len(adjs)
        priv_assessed = 0
        priv_count = 0
        for a, b in adjs:
            others_both = (genomes_with_fam[a] & genomes_with_fam[b]) - {g}
            if not others_both:
                continue
            priv_assessed += 1
            if not (genomes_with_adj[(a, b)] & others_both):
                priv_count += 1
        priv_rate = (priv_count / priv_assessed) if priv_assessed > 0 else None

        cons_assessed = 0
        cons_broken = 0
        cons_scattered = 0
        g_present = present_by_g[g]
        g_fam_chrs = fam_chrs_by_g[g]
        if len(conserved_pool) >= 3:
            for a, b in pool_pairs:
                if a not in g_present or b not in g_present:
                    continue
                others_both = (
                    genomes_with_fam[a] & genomes_with_fam[b] & conserved_pool_set
                ) - {g}
                if len(others_both) < eff_min_others:
                    continue
                n_sup = len(genomes_with_adj[(a, b)] & others_both)
                if (n_sup / len(others_both)) >= conserved_support_fraction:
                    cons_assessed += 1
                    if (a, b) not in adjs:
                        cons_broken += 1
                        if not (g_fam_chrs.get(a, set()) & g_fam_chrs.get(b, set())):
                            cons_scattered += 1

        break_rate = (cons_broken / cons_assessed) if cons_assessed > 0 else None
        scatter_rate = (cons_scattered / cons_assessed) if cons_assessed > 0 else None

        raw_metrics[g] = {
            "genome": g,
            "n_loci": n_loci_by_g[g],
            "n_adjacencies": n_adj,
            "private_breakpoints_assessed": priv_assessed,
            "private_breakpoints": priv_count,
            "private_breakpoint_rate": round(priv_rate, 4) if priv_rate is not None else None,
            "conserved_pairs_assessed": cons_assessed,
            "conserved_pairs_broken": cons_broken,
            "conserved_pairs_scattered": cons_scattered,
            "conserved_break_rate": round(break_rate, 4) if break_rate is not None else None,
            "conserved_scatter_rate": round(scatter_rate, 4) if scatter_rate is not None else None,
            "_priv_raw": priv_rate,
            "_scatter_raw": scatter_rate,
        }

    # Eligible diploid, non-scaffold, non-outgroup candidates for peer baselines
    # and noisy pseudo-chromosome flagging.
    flag_candidates = [
        g for g in genomes
        if g not in exclude_set and g not in scaffold_set and g not in polyploid_set
    ]
    assessed_candidates = [
        g for g in flag_candidates
        if raw_metrics[g]["n_adjacencies"] >= min_adjacencies
        and raw_metrics[g]["private_breakpoints_assessed"] >= min_adjacencies
        and raw_metrics[g]["conserved_pairs_assessed"] >= min_assessed_conserved
        and raw_metrics[g]["_priv_raw"] is not None
        and raw_metrics[g]["_scatter_raw"] is not None
    ]

    per_genome_out: dict[str, dict[str, Any]] = {}
    flagged_noisy: list[str] = []
    warnings: list[dict[str, Any]] = []

    for g in genomes:
        rec = dict(raw_metrics[g])
        priv_raw = rec.pop("_priv_raw")
        scatter_raw = rec.pop("_scatter_raw")

        if g in exclude_set:
            status = "basal_outgroup"
            peer_med_priv = None
            peer_med_scatter = None
            priv_ratio = None
            scatter_ratio = None
        elif g in scaffold_set:
            status = "scaffold"
            peer_med_priv = None
            peer_med_scatter = None
            priv_ratio = None
            scatter_ratio = None
        elif g in polyploid_set:
            status = "polyploid"
            peer_med_priv = None
            peer_med_scatter = None
            priv_ratio = None
            scatter_ratio = None
        elif g not in assessed_candidates or len(assessed_candidates) < 3:
            status = "unknown"
            peer_med_priv = None
            peer_med_scatter = None
            priv_ratio = None
            scatter_ratio = None
        else:
            peers = [p for p in assessed_candidates if p != g]
            peer_med_priv = float(
                statistics.median(raw_metrics[p]["_priv_raw"] for p in peers)
            )
            peer_med_scatter = float(
                statistics.median(raw_metrics[p]["_scatter_raw"] for p in peers)
            )
            priv_ratio = (
                round(priv_raw / peer_med_priv, 3) if peer_med_priv > 0.0 else None
            )
            scatter_ratio = (
                round(scatter_raw / peer_med_scatter, 3)
                if peer_med_scatter > 0.0
                else None
            )
            high_scatter = scatter_raw >= scatter_threshold and (
                peer_med_scatter <= 0.0
                or scatter_raw >= min_scatter_ratio * peer_med_scatter
            )
            high_priv = priv_raw >= private_bp_threshold and (
                peer_med_priv <= 0.0
                or priv_raw >= min_private_bp_ratio * peer_med_priv
            )
            if high_scatter and high_priv:
                status = "noisy_pseudo_chromosome"
                flagged_noisy.append(g)
                warnings.append({
                    "genome": g,
                    "code": "noisy_pseudo_chromosome",
                    "severity": "warn",
                    "n_loci": rec["n_loci"],
                    "private_breakpoint_rate": rec["private_breakpoint_rate"],
                    "conserved_scatter_rate": rec["conserved_scatter_rate"],
                    "peer_median_private_breakpoint_rate": round(peer_med_priv, 4),
                    "peer_median_conserved_scatter_rate": round(peer_med_scatter, 4),
                    "message": (
                        f"{g} has normal chromosome count ({rec['n_loci']} sequences) "
                        f"but severe internal mis-scaffolding "
                        f"(private_breakpoint_rate={rec['private_breakpoint_rate']:.1%}, "
                        f"conserved_scatter_rate={rec['conserved_scatter_rate']:.1%}); "
                        f"consider --downweight-noisy-genomes or --scaffold-genomes {g}"
                    ),
                })
            else:
                status = "ok"

        rec.update({
            "assembly_qc_status": status,
            "peer_median_private_breakpoint_rate": (
                round(peer_med_priv, 4) if peer_med_priv is not None else None
            ),
            "peer_median_conserved_scatter_rate": (
                round(peer_med_scatter, 4) if peer_med_scatter is not None else None
            ),
            "private_breakpoint_ratio_vs_median": priv_ratio,
            "conserved_scatter_ratio_vs_median": scatter_ratio,
        })
        per_genome_out[g] = rec

    if flagged_noisy:
        overall_status = "warn"
    elif len(assessed_candidates) >= 3:
        overall_status = "ok"
    else:
        overall_status = "unknown"

    return {
        "status": overall_status,
        "flagged_noisy_genomes": flagged_noisy,
        "warnings": warnings,
        "n_assessed_diploid_peers": len(assessed_candidates),
        "thresholds": {
            "conserved_support_fraction": conserved_support_fraction,
            "min_conserved_others": eff_min_others,
            "scatter_threshold": scatter_threshold,
            "private_bp_threshold": private_bp_threshold,
            "min_scatter_ratio": min_scatter_ratio,
            "min_private_bp_ratio": min_private_bp_ratio,
            "min_assessed_conserved": min_assessed_conserved,
            "min_adjacencies": min_adjacencies,
        },
        "per_genome": per_genome_out,
    }


__all__ = [
    "assess_genome_assembly_qc",
    "detect_panel_scaffold_genomes",
    "is_single_genome_scaffold",
    "seq_l95",
    "sequences_from_atoms",
    "sequences_from_full_sequences",
]
