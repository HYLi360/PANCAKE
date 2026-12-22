#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Contiguous directed macro-block condensation and reconstruction (ARCHITECTURE §2.6).

Uses single-pass, strand-aware condensation:

1. Select diploid ingroup reference genomes (excluding declared polyploids and
   basal outgroups when >=2 ingroup diploids exist) so deep outgroup
   fragmentation does not shatter the ingroup block alphabet.
2. Anchor each macro-block's canonical atom order to its primary reference
   chromosome and compute every leaf instance's macroscopic orientation
   (``+`` / ``-``) via column-weighted Kendall concordance — immune to internal
   micro-inversions. Export per-atom local orientations with the catalog. The
   default ``block_atom_order="medoid"`` reorders only the exported ancestral
   catalog after leaf projection, choosing among diploid reference genomes;
   ``"reference"`` is a legacy compatibility path pending deprecation
   (reproducibility-only, not exposed on the CLI). Missing atoms are inserted
   by projection quantile and the exported order is polarity-locked to the
   projection by Kendall concordance.
3. Project blocks onto every leaf (including polyploids with ploidy-scaled
   fraction thresholds and basal outgroups with signed-extremity corroboration)
   and reconstruct ancestral karyotypes natively via
   :func:`pancake.ancestral.nodes.reconstruct_directed_nodes`.
"""

from __future__ import annotations

import hashlib
import json
import math
import statistics
import warnings
from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import asdict, dataclass, field
from itertools import combinations
from pathlib import Path

from pancake.ancestral.outgroup import (
    _basal_outgroup_leaves,
    _resolve_outgroup_leaves,
    _scope_panel_ploidy,
    _signed_extremity_corroborated_pairs,
    _spanning_outgroup_corroboration,
    _stem_outgroup_sisters,
)
from pancake.ancestral.local_order import (
    SUPPORTED_LOCAL_ORDER_STRATEGIES,
    apply_local_order_refinement,
)
from pancake.ancestral.nodes import (
    DirectedAdjacency,
    NodesResult,
    canonical_directed_adjacency,
    reconstruct_directed_nodes,
)
from pancake.ancestral.phasing import phase_polyploid_subgenomes
from pancake.ancestral.skeleton import _read_tsv
from pancake.ancestral.views import (
    ChromosomeBlock,
    ChromosomeView,
    KaryotypeNode,
    MultigenomeKaryotypeResult,
    _assign_palette,
    _natural_key,
    _select_color_frame,
)
from pancake.ancestral.events import (
    _load_contiguous_sequence_evidence,
    ancestral_centromere_status,
    build_branch_trajectories,
    resolve_panel_bed_dirs,
)
from pancake.contracts import sha256_file
from pancake.family.epoch import PloidyModel, load_ploidy_annotations
from pancake.multigenome.assembly_qc import (
    assess_genome_assembly_qc,
    detect_panel_scaffold_genomes,
    seq_l95,
    sequences_from_atoms,
)
from pancake.sim.tree import TreeNode


@dataclass(frozen=True)
class KaryotypeConfig:
    """Core configuration knobs for contiguous directed reconstruction."""

    min_block_columns: int = 120
    min_locus_columns: int | None = None
    min_established_locus_columns: int = 15
    min_locus_fraction: float = 0.25
    polyploid_locus_fraction: float = 0.08
    signed_outgroup_corroboration: bool = True
    clsb_merge: bool = True
    partial_signature_min_fraction: float = 0.5
    partial_signature_min_refs: int = 2
    partial_signature_min_clades: int = 2
    outgroup_recovery: bool = False
    scaffold_genomes: tuple[str, ...] = ()
    scaffold_auto_detect: bool = True
    outgroups: tuple[str, ...] | None = None
    downweight_noisy_genomes: bool = False
    noisy_genome_scatter_threshold: float = 0.15
    noisy_genome_private_bp_threshold: float = 0.35
    relative_coverage_rescue: bool = True
    min_chr_coverage_fraction: float = 0.5
    min_chr_coverage_refs: int = 2
    min_relative_block_columns: int = 24
    min_relative_locus_columns: int = 5
    large_panel_ref_scale: bool = True
    large_panel_ref_anchor: int = 12
    satellite_interleaving_filter: bool = True
    satellite_max_fraction: float = 0.30
    nested_satellite_max_ratio: float = 0.25
    sequence_evidence_tiebreak: bool = False
    evidence_permutation_seed: int = 0
    # ``"medoid"`` is the production default. ``"reference"`` is a legacy
    # reproducibility-only compatibility path pending deprecation (no CLI flag).
    block_atom_order: str = "medoid"
    refine_nodes: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if self.min_locus_columns is None:
            coupled = min(45, max(5, self.min_block_columns // 2))
            object.__setattr__(self, "min_locus_columns", coupled)
        if self.block_atom_order not in SUPPORTED_LOCAL_ORDER_STRATEGIES:
            raise ValueError(
                f"block_atom_order must be one of {sorted(SUPPORTED_LOCAL_ORDER_STRATEGIES)}"
            )
        if self.block_atom_order == "reference":
            warnings.warn(
                "KaryotypeConfig.block_atom_order='reference' is legacy and pending "
                "deprecation (reproducibility-only, no CLI exposure); use the default "
                "'medoid' strategy.",
                DeprecationWarning,
                stacklevel=2,
            )


@dataclass(frozen=True)
class ContiguousBlock:
    """One canonically-oriented macro-block in the alphabet."""

    block_id: str
    signature: dict[str, str]
    atom_ids: tuple[str, ...]
    canonical_ref: str
    ref_columns: float
    median_gene_span: int
    evidence_class: str = "core"
    n_ref_genomes: int = 0
    n_ref_clades: int = 0
    is_small_chr_block: bool = False
    atom_orientations: dict[str, str] = field(default_factory=dict)


def _weighted_kendall_orientation(
    rows: list[dict],
    rank: dict[str, int],
    ref_ori: dict[str, str],
) -> str:
    """Determine macroscopic block orientation (``+`` or ``-``) on a leaf locus.

    Uses column-weighted Kendall concordance of atom canonical ranks along the
    locus; falls back to column-weighted relative strand for single-atom blocks.
    """
    conc = 0.0
    disc = 0.0
    n = len(rows)
    for i in range(n):
        ri = rank[rows[i]["atom_id"]]
        wi = rows[i]["n_columns"]
        for j in range(i + 1, n):
            rj = rank[rows[j]["atom_id"]]
            wj = rows[j]["n_columns"]
            if ri < rj:
                conc += wi * wj
            elif ri > rj:
                disc += wi * wj
    if conc > disc:
        return "+"
    if disc > conc:
        return "-"
    same_w = sum(r["n_columns"] for r in rows if r["orientation"] == ref_ori[r["atom_id"]])
    opp_w = sum(r["n_columns"] for r in rows if r["orientation"] != ref_ori[r["atom_id"]])
    return "+" if same_w >= opp_w else "-"


def _select_block_canonical_ref(
    aids: list[str],
    sig_map: dict[str, str],
    ref_genomes: list[str],
    fam_ref_pos: dict[str, dict[str, tuple[str, float, str, int]]],
    by_fam: dict[str, dict[str, Counter[str]]],
    *,
    strategy: str,
) -> str:
    def reference_choice() -> str:
        return min(
            (g for g in ref_genomes if g in sig_map),
            key=lambda g: (
                -sum(1 for a in aids if g in fam_ref_pos[a] and fam_ref_pos[a][g][0] == sig_map[g]),
                g,
            ),
        )

    if strategy == "reference" or len(aids) < 2:
        return reference_choice()
    if strategy != "medoid":
        raise ValueError(f"unsupported block atom order strategy: {strategy!r}")

    sequences: dict[str, tuple[str, ...]] = {}
    sequence_columns: dict[str, int] = {}
    min_coverage = max(2, math.ceil(0.5 * len(aids)))
    for genome in sorted(ref_genomes):
        chrom_columns: Counter[str] = Counter()
        for aid in aids:
            for chrom, columns in by_fam[aid].get(genome, {}).items():
                chrom_columns[chrom] += columns
        if not chrom_columns:
            continue
        dominant_chrom = min(chrom_columns, key=lambda c: (-chrom_columns[c], c))
        entries = []
        for aid in aids:
            pos = fam_ref_pos[aid].get(genome)
            if pos is not None and pos[0] == dominant_chrom:
                entries.append((pos[1], aid))
        if len(entries) >= min_coverage:
            entries.sort()
            sequences[genome] = tuple(aid for _, aid in entries)
            sequence_columns[genome] = sum(chrom_columns.values())
    if not sequences:
        return reference_choice()

    def signed_kendall_counts(first: tuple[str, ...], second: tuple[str, ...]) -> tuple[int, int]:
        common = sorted(set(first) & set(second))
        if len(common) < 2:
            return 0, 0
        rank1 = {aid: idx for idx, aid in enumerate(first)}
        rank2 = {aid: idx for idx, aid in enumerate(second)}
        conc = 0
        disc = 0
        for idx, a in enumerate(common):
            for b in common[idx + 1 :]:
                prod = (rank1[a] - rank1[b]) * (rank2[a] - rank2[b])
                if prod > 0:
                    conc += 1
                elif prod < 0:
                    disc += 1
        return conc, disc

    scored = []
    for genome, sequence in sequences.items():
        distances = []
        concordant_peers = 0
        for other, other_sequence in sequences.items():
            if other == genome:
                continue
            conc, disc = signed_kendall_counts(sequence, other_sequence)
            n_pairs = conc + disc
            if n_pairs > 0:
                distances.append(min(disc, n_pairs - disc) / n_pairs)
                if conc >= disc:
                    concordant_peers += 1
        if distances:
            scored.append(
                (
                    round(sum(distances) / len(distances), 12),
                    -len(sequence),
                    -sequence_columns[genome],
                    -concordant_peers,
                    sequence,
                    genome,
                )
            )
    if scored:
        return min(scored)[5]
    if sequences:
        return min(
            sequences,
            key=lambda g: (-len(sequences[g]), -sequence_columns[g], sequences[g], g),
        )
    return reference_choice()


def _apply_ancestor_atom_order(
    records: list[dict],
    atoms: list[dict],
    ref_genomes: list[str],
    *,
    strategy: str,
) -> None:
    if strategy == "reference":
        return
    fam_ref_pos: dict[str, dict[str, tuple[str, float, str, int]]] = defaultdict(dict)
    by_fam: dict[str, dict[str, Counter[str]]] = defaultdict(lambda: defaultdict(Counter))
    for row in atoms:
        aid, genome, chrom = row["atom_id"], row["genome"], row["chromosome"]
        columns = int(row["n_columns"])
        start, end = int(row["start_order"]), int(row["end_order"])
        by_fam[aid][genome][chrom] += columns
        previous = fam_ref_pos[aid].get(genome)
        if previous is None or columns > previous[3]:
            fam_ref_pos[aid][genome] = (
                chrom,
                0.5 * (start + end),
                row.get("orientation") or "+",
                columns,
            )
    for rec in records:
        aids = list(rec["atom_ids"])
        signature = dict(rec["signature"])
        order_ref = _select_block_canonical_ref(
            aids,
            signature,
            ref_genomes,
            fam_ref_pos,
            by_fam,
            strategy=strategy,
        )
        rec["projection_atom_ids"] = list(rec["atom_ids"])
        rec["projection_atom_orientations"] = dict(rec["atom_orientations"])
        projection = list(rec["projection_atom_ids"])
        projection_rank = {a: idx for idx, a in enumerate(projection)}
        present = sorted(
            (a for a in projection if order_ref in fam_ref_pos.get(a, {})),
            key=lambda a: (fam_ref_pos[a][order_ref][1], a),
        )
        if present:
            selected_quantile = {
                a: (idx + 0.5) / len(present) for idx, a in enumerate(present)
            }
            new_aids = sorted(
                projection,
                key=lambda a: (
                    selected_quantile[a]
                    if a in selected_quantile
                    else (projection_rank[a] + 0.5) / len(projection),
                    0 if a in selected_quantile else 1,
                    projection_rank[a],
                ),
            )
        else:
            new_aids = list(projection)
        atom_orientations = {
            a: (
                fam_ref_pos[a][order_ref][2]
                if order_ref in fam_ref_pos.get(a, {})
                else rec["projection_atom_orientations"].get(a, "unknown")
            )
            for a in projection
        }
        concordant = 0
        discordant = 0
        new_rank = {a: idx for idx, a in enumerate(new_aids)}
        for idx, a in enumerate(projection):
            for b in projection[idx + 1 :]:
                delta = (projection_rank[a] - projection_rank[b]) * (new_rank[a] - new_rank[b])
                concordant += int(delta > 0)
                discordant += int(delta < 0)
        polarity = "preserved"
        if concordant < discordant:
            new_aids.reverse()
            atom_orientations = {
                a: "+" if o == "-" else ("-" if o == "+" else "unknown")
                for a, o in atom_orientations.items()
            }
            concordant, discordant = discordant, concordant
            polarity = "reversed_to_projection"
        rec["atom_ids"] = new_aids
        rec["atom_orientations"] = atom_orientations
        rec["ancestor_order_ref"] = order_ref
        rec["ancestor_order_polarity"] = polarity
        rec["ancestor_order_kendall"] = {
            "concordant": concordant,
            "discordant": discordant,
        }


def _ref_clade_map(tree_root: TreeNode, ref_genomes: list[str]) -> dict[str, str]:
    """Map each diploid reference genome to its major clade under the ingroup MRCA.

    On pectinate (caterpillar) trees where a single basal leaf sits sister to a
    large crown clade (>=4 refs), walks down the large child until reaching a
    balanced split (>=2 children with >=2 refs).  If a child at a balanced split
    still holds a strict majority (>50%) of all reference genomes AND directly
    splits into >=2 multi-reference subclades (e.g., a small basal 2-leaf clade
    sister to a large crown superclade), expands that superclade into its direct
    children so crown subclades are not collapsed into one bucket.
    """
    ref_set = set(ref_genomes)
    cur = tree_root
    while True:
        moved = False
        for ch in cur.children:
            ch_leaves = {n.name for n in ch.traverse("preorder") if n.is_leaf()}
            if ref_set <= ch_leaves:
                cur = ch
                moved = True
                break
        if not moved:
            break

    clade_of: dict[str, str] = {}
    queue: list[TreeNode] = [cur]
    while queue:
        node = queue.pop(0)
        ch_refs = [
            (ch, [n.name for n in ch.traverse("preorder") if n.is_leaf() and n.name in ref_set])
            for ch in node.children
        ]
        ch_refs = [(ch, lvs) for ch, lvs in ch_refs if lvs]
        if len(ch_refs) < 2:
            for ch, lvs in ch_refs:
                for g in lvs:
                    clade_of[g] = ch.name
            continue
        multi = [(ch, lvs) for ch, lvs in ch_refs if len(lvs) >= 2]
        # Pectinate step: only one child has >=2 refs; if it has >=4 refs,
        # assign singletons their own clade labels and descend into the large child.
        if len(multi) == 1 and len(multi[0][1]) >= 4:
            big_ch, _ = multi[0]
            for ch, lvs in ch_refs:
                if ch is not big_ch:
                    for g in lvs:
                        clade_of[g] = ch.name
            queue.append(big_ch)
            continue
        # Balanced split (or small terminal split): expand any strict-majority child
        # that itself directly splits into >=2 multi-reference clades.
        for ch, lvs in ch_refs:
            if len(lvs) * 2 > len(ref_genomes):
                sub_multi = [
                    sc
                    for sc in ch.children
                    if sum(
                        1
                        for n in sc.traverse("preorder")
                        if n.is_leaf() and n.name in ref_set
                    )
                    >= 2
                ]
                if len(sub_multi) >= 2:
                    queue.append(ch)
                    continue
            for g in lvs:
                clade_of[g] = ch.name
    return clade_of


def _resolve_locus_trunk_and_satellites(
    genome: str,
    chrom: str,
    runs: list[tuple[str, list[dict]]],
    blk_rank: dict[str, dict[str, int]],
    blk_ref_ori: dict[str, dict[str, str]],
    *,
    enabled: bool = True,
    satellite_max_fraction: float = 0.30,
    nested_satellite_max_ratio: float = 0.25,
    max_satellite_columns: int = 120,
    protected_nested_blocks: set[str] | frozenset[str] = frozenset(),
) -> tuple[list[tuple[str, str]], dict[str, str], list[dict]]:
    """Separate continuous macro-block trunks from small displaced/nested satellite runs.

    Returns ``(trunk_oriented_order, block_orientations, satellite_records)``:
    - **Pass 1 (displaced minor satellite run)**: when a block ``A`` appears in
      multiple runs on ``(genome, chrom)`` and a secondary run ``r`` carries
      ``<= satellite_max_fraction`` of ``A``'s columns on the chromosome,
      ``<= 0.5 * main_run_cols``, ``<= max_satellite_columns``, and is separated
      from ``A``'s main trunk by other block(s) with total mass ``> r.cols``,
      ``r`` is classified as a ``displaced_satellite`` so it cannot drag ``A``'s
      trunk centroid or Kendall orientation across intervening blocks.
    - **Pass 2 (nested satellite block)**: when all trunk runs of a small block
      ``S`` lie strictly inside the span of a larger enclosing block ``A``'s
      flanking trunk runs with ``trunk_cols(S) <= nested_satellite_max_ratio * trunk_cols(A)``
      and ``trunk_cols(S) <= max_satellite_columns``, ``S`` is classified as a
      ``nested_satellite`` inside ``A`` and excluded from the linear exterior
      trunk sequence so ``A`` preserves its cross-clade conserved exterior
      endpoints without suppressing whole-chromosome NCF insertions.
    """
    all_b_rows: dict[str, list[dict]] = defaultdict(list)
    for b, rlist in runs:
        all_b_rows[b].extend(rlist)
    if not all_b_rows:
        return [], {}, []

    if not enabled or len(runs) <= 1:
        b_ori = {
            b: _weighted_kendall_orientation(rlist, blk_rank[b], blk_ref_ori[b])
            for b, rlist in all_b_rows.items()
        }
        b_centroid = {
            b: sum(0.5 * (r["start"] + r["end"]) * r["n_columns"] for r in rlist)
            / (sum(r["n_columns"] for r in rlist) or 1)
            for b, rlist in all_b_rows.items()
        }
        order = [(b, b_ori[b]) for b in sorted(all_b_rows, key=lambda b: (b_centroid[b], b))]
        return order, b_ori, []

    run_cols = [sum(r["n_columns"] for r in rlist) for _, rlist in runs]
    run_starts = [min(r["start"] for r in rlist) for _, rlist in runs]
    run_ends = [max(r["end"] for r in rlist) for _, rlist in runs]
    run_idxs_by_b: dict[str, list[int]] = defaultdict(list)
    for idx, (b, _) in enumerate(runs):
        run_idxs_by_b[b].append(idx)

    # Pass 1: Displaced minor satellite runs of a multi-run block
    displaced_run_idxs: set[int] = set()
    for b, idxs in run_idxs_by_b.items():
        if len(idxs) < 2:
            continue
        tot_b = sum(run_cols[i] for i in idxs)
        main_idx = max(idxs, key=lambda i: (run_cols[i], -i))
        main_cols = run_cols[main_idx]
        for i in idxs:
            if i == main_idx:
                continue
            rc = run_cols[i]
            if (
                rc > max_satellite_columns
                or rc > satellite_max_fraction * tot_b
                or rc > 0.5 * main_cols
            ):
                continue
            lo_i, hi_i = (i, main_idx) if i < main_idx else (main_idx, i)
            intervening_cols = sum(
                run_cols[k] for k in range(lo_i + 1, hi_i) if runs[k][0] != b
            )
            if intervening_cols > rc:
                displaced_run_idxs.add(i)

    b_trunk_rows: dict[str, list[dict]] = {}
    b_ori: dict[str, str] = {}
    b_centroid: dict[str, float] = {}
    b_trunk_cols: dict[str, int] = {}
    for b, idxs in run_idxs_by_b.items():
        kept_idxs = [i for i in idxs if i not in displaced_run_idxs] or list(idxs)
        rlist = [r for i in kept_idxs for r in runs[i][1]]
        b_trunk_rows[b] = rlist
        tot_w = sum(r["n_columns"] for r in rlist) or 1
        b_trunk_cols[b] = sum(r["n_columns"] for r in rlist)
        b_centroid[b] = sum(0.5 * (r["start"] + r["end"]) * r["n_columns"] for r in rlist) / tot_w
        b_ori[b] = _weighted_kendall_orientation(rlist, blk_rank[b], blk_ref_ori[b])

    satellites: list[dict] = []
    for i in sorted(displaced_run_idxs):
        b, rlist = runs[i]
        tot_b = sum(run_cols[k] for k in run_idxs_by_b[b])
        sat_ori = _weighted_kendall_orientation(rlist, blk_rank[b], blk_ref_ori[b])
        rel_ori = "inverted" if sat_ori != b_ori[b] else "collinear"
        satellites.append({
            "genome": genome,
            "chromosome": chrom,
            "host_block_id": b,
            "satellite_block_id": b,
            "kind": "displaced_satellite",
            "start_order": run_starts[i],
            "end_order": run_ends[i],
            "n_columns": run_cols[i],
            "orientation": sat_ori,
            "trunk_orientation": b_ori[b],
            "relative_orientation": rel_ori,
            "fraction_of_host": round(run_cols[i] / max(1, tot_b), 4),
            "coordinate_system": "gene_order",
            "detail": (
                f"displaced satellite run of {b} ({run_cols[i]}/{tot_b} cols, {rel_ori}) "
                f"on {chrom}:{run_starts[i]}-{run_ends[i]}"
            ),
        })

    # Pass 2: Small nested satellite blocks strictly enclosed inside a larger host block's trunk
    comp_runs: list[tuple[str, list[int]]] = []
    for i, (b, _) in enumerate(runs):
        if i in displaced_run_idxs:
            continue
        if comp_runs and comp_runs[-1][0] == b:
            comp_runs[-1][1].append(i)
        else:
            comp_runs.append((b, [i]))

    first_pos: dict[str, int] = {}
    last_pos: dict[str, int] = {}
    for pos, (b, _) in enumerate(comp_runs):
        first_pos.setdefault(b, pos)
        last_pos[b] = pos

    split_hosts = [b for b in first_pos if first_pos[b] < last_pos[b]]
    nested_blocks: dict[str, str] = {}
    for cand_s in sorted(first_pos):
        if cand_s in protected_nested_blocks:
            continue
        s_cols = b_trunk_cols[cand_s]
        if s_cols > max_satellite_columns:
            continue
        enclosing = [
            host
            for host in split_hosts
            if host != cand_s
            and first_pos[host] < first_pos[cand_s]
            and last_pos[cand_s] < last_pos[host]
            and s_cols <= nested_satellite_max_ratio * b_trunk_cols[host]
        ]
        if not enclosing:
            continue
        # Pick the tightest (innermost) enclosing host deterministically
        host = min(
            enclosing,
            key=lambda h: (last_pos[h] - first_pos[h], -b_trunk_cols[h], h),
        )
        nested_blocks[cand_s] = host

    for s_bid, host_bid in sorted(nested_blocks.items()):
        s_idxs = [i for i in run_idxs_by_b[s_bid] if i not in displaced_run_idxs]
        s_start = min(run_starts[i] for i in s_idxs)
        s_end = max(run_ends[i] for i in s_idxs)
        s_cols = b_trunk_cols[s_bid]
        host_cols = b_trunk_cols[host_bid]
        rel_ori = "inverted" if b_ori[s_bid] != b_ori[host_bid] else "collinear"
        satellites.append({
            "genome": genome,
            "chromosome": chrom,
            "host_block_id": host_bid,
            "satellite_block_id": s_bid,
            "kind": "nested_satellite",
            "start_order": s_start,
            "end_order": s_end,
            "n_columns": s_cols,
            "orientation": b_ori[s_bid],
            "trunk_orientation": b_ori[host_bid],
            "relative_orientation": rel_ori,
            "fraction_of_host": round(s_cols / max(1, host_cols), 4),
            "coordinate_system": "gene_order",
            "detail": (
                f"nested satellite {s_bid} ({s_cols} cols, {rel_ori}) inside "
                f"{host_bid} ({host_cols} cols) on {chrom}:{s_start}-{s_end}"
            ),
        })

    trunk_blocks = [b for b in all_b_rows if b not in nested_blocks]
    order = [(b, b_ori[b]) for b in sorted(trunk_blocks, key=lambda b: (b_centroid[b], b))]
    return order, b_ori, satellites


def _split_noncontiguous_sig_groups(
    raw_blocks: list[tuple[int, str, tuple[str | None, ...], list[str]]],
    ref_genomes: list[str],
    fam_ref_pos: dict[str, dict[str, tuple[str, float, str, int]]],
    by_fam: dict[str, dict[str, Counter[str]]],
    *,
    satellite_interleaving_filter: bool = True,
    nested_satellite_max_ratio: float = 0.25,
    max_satellite_columns: int = 120,
) -> tuple[list[tuple[int, str, tuple[str | None, ...], list[str]]], dict]:
    """Split global-signature groups whose atoms form disjoint interleaved runs.

    Two atoms ``u, v`` of the same signature group stay in one contiguous block
    unless ``>= 2`` diploid references (and at least half of shared references
    on their signature chromosome) place substantial atom(s) from another
    qualifying group between them.  Small enclosed micro-satellite interruptions
    (``<= nested_satellite_max_ratio`` of the host group's columns on that
    chromosome and ``<= max_satellite_columns``) are ignored so local nested
    micro-inversions do not shatter conserved blocks.
    """
    if len(raw_blocks) < 2:
        return raw_blocks, {
            "n_before": len(raw_blocks),
            "n_after": len(raw_blocks),
            "n_groups_split": 0,
            "n_satellite_interruptions_ignored": 0,
        }

    # Index surviving atoms per (ref_genome, signature_chromosome)
    loc_atoms: dict[tuple[str, str], list[tuple[float, str, int, int]]] = defaultdict(list)
    for gidx, (_, _, sig, aids) in enumerate(raw_blocks):
        for r_i, g in enumerate(ref_genomes):
            c = sig[r_i]
            if c is None:
                continue
            for aid in aids:
                pos = fam_ref_pos[aid].get(g)
                if pos is not None and pos[0] == c:
                    loc_atoms[(g, c)].append((pos[1], aid, gidx, pos[3]))

    shared: dict[int, Counter[tuple[str, str]]] = defaultdict(Counter)
    diff_run: dict[int, Counter[tuple[str, str]]] = defaultdict(Counter)
    diff_run_raw: dict[int, Counter[tuple[str, str]]] = defaultdict(Counter)
    n_sat_ignored = 0
    for entries in loc_atoms.values():
        if len(entries) < 2:
            continue
        entries.sort(key=lambda item: (item[0], item[1]))
        runs: list[tuple[int, list[str], int]] = []
        for _, aid, gidx, nc in entries:
            if runs and runs[-1][0] == gidx:
                runs[-1][1].append(aid)
                runs[-1] = (gidx, runs[-1][1], runs[-1][2] + nc)
            else:
                runs.append((gidx, [aid], nc))
        by_group: dict[int, list[tuple[int, list[str], int]]] = defaultdict(list)
        for run_pos, (gidx, r_aids, r_cols) in enumerate(runs):
            by_group[gidx].append((run_pos, r_aids, r_cols))
        for gidx, g_runs in by_group.items():
            all_a = [a for _, r_aids, _ in g_runs for a in r_aids]
            if len(all_a) < 2:
                continue
            sh = shared[gidx]
            for u, v in combinations(all_a, 2):
                sh[(u, v) if u < v else (v, u)] += 1
            if len(g_runs) >= 2:
                g_tot_cols = sum(rc for _, _, rc in g_runs)
                max_run_cols = max(rc for _, _, rc in g_runs)
                dr = diff_run[gidx]
                dr_raw = diff_run_raw[gidx]
                for i in range(len(g_runs)):
                    _, aids_i, cols_i = g_runs[i]
                    for j in range(i + 1, len(g_runs)):
                        _, aids_j, cols_j = g_runs[j]
                        for u in aids_i:
                            for v in aids_j:
                                dr_raw[(u, v) if u < v else (v, u)] += 1
                        if satellite_interleaving_filter:
                            minor_cols = min(cols_i, cols_j)
                            if (
                                minor_cols <= max_satellite_columns
                                and minor_cols <= nested_satellite_max_ratio * g_tot_cols
                                and minor_cols <= 0.5 * max_run_cols
                            ):
                                n_sat_ignored += 1
                                continue
                        for u in aids_i:
                            for v in aids_j:
                                dr[(u, v) if u < v else (v, u)] += 1

    split_blocks: list[tuple[int, str, tuple[str | None, ...], list[str]]] = []
    n_groups_split = 0
    for gidx, (tot_cols, evidence_class, sig, aids) in enumerate(raw_blocks):
        if len(aids) <= 1 or not diff_run_raw.get(gidx):
            split_blocks.append((tot_cols, evidence_class, sig, aids))
            continue
        sh = shared[gidx]
        dr = diff_run[gidx]
        dr_raw = diff_run_raw[gidx]
        adj: dict[str, set[str]] = {a: set() for a in aids}
        for u, v in combinations(aids, 2):
            key = (u, v) if u < v else (v, u)
            n_sh = sh.get(key, 0)
            n_dr = dr.get(key, 0)
            n_dr_raw = dr_raw.get(key, 0)
            # Only treat minor-run interruptions as displaced satellites when the two
            # atoms are actually contiguous in a meaningful share of references
            # (>=2 and >=25% of shared refs).  If they are separated across >=75% of
            # shared references (e.g., flanking a conserved clade_partial interior block),
            # split normally so CLSB can merge the linear chain A_L - S - A_R.
            n_contig = n_sh - n_dr_raw
            eff_dr = n_dr if (satellite_interleaving_filter and n_contig >= 1 and n_contig * 4 >= n_sh) else n_dr_raw
            if n_sh > 0 and not (eff_dr >= 2 and eff_dr * 2 >= n_sh):
                adj[u].add(v)
                adj[v].add(u)
        visited: set[str] = set()
        comps: list[list[str]] = []
        for a in sorted(aids):
            if a in visited:
                continue
            comp: list[str] = []
            stack = [a]
            visited.add(a)
            while stack:
                cur = stack.pop()
                comp.append(cur)
                for nxt in sorted(adj[cur]):
                    if nxt not in visited:
                        visited.add(nxt)
                        stack.append(nxt)
            comps.append(sorted(comp))
        if len(comps) > 1:
            n_groups_split += 1
        for comp in comps:
            comp_cols = sum(
                by_fam[a][g][c]
                for a in comp
                for g, c in zip(ref_genomes, sig)
                if c is not None and g in by_fam[a]
            )
            split_blocks.append((comp_cols, evidence_class, sig, comp))

    split_blocks.sort(key=lambda item: (-item[0], tuple(item[3]), item[1]))
    return split_blocks, {
        "n_before": len(raw_blocks),
        "n_after": len(split_blocks),
        "n_groups_split": n_groups_split,
        "n_satellite_interruptions_ignored": n_sat_ignored,
    }


def _merge_clsb_chains_pass(
    blocks: list[ContiguousBlock],
    blk_rank: dict[str, dict[str, int]],
    blk_ref_ori: dict[str, dict[str, str]],
    ref_genomes: list[str],
    tree_root: TreeNode,
    atoms: list[dict[str, str]],
    fam_to_blk: dict[str, str],
    by_fam: dict[str, dict[str, Counter[str]]],
    fam_spans_all: dict[str, list[int]],
    cfg: KaryotypeConfig,
) -> tuple[
    list[ContiguousBlock],
    dict[str, ContiguousBlock],
    dict[str, str],
    dict[str, dict[str, int]],
    dict[str, dict[str, str]],
    dict,
]:
    """Single pass of uncontested clade-spanning directed block merging."""
    blk_by_id = {b.block_id: b for b in blocks}
    if not cfg.clsb_merge or len(ref_genomes) < 3 or len(blocks) < 2:
        return blocks, blk_by_id, fam_to_blk, blk_rank, blk_ref_ori, {
            "enabled": cfg.clsb_merge,
            "n_before": len(blocks),
            "n_after": len(blocks),
            "n_merges": 0,
        }

    ref_set = set(ref_genomes)
    by_loc: dict[tuple[str, str], list[dict]] = defaultdict(list)
    g_blk_tot: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for row in atoms:
        g = row["genome"]
        if g not in ref_set:
            continue
        bid = fam_to_blk.get(row["atom_id"])
        if bid is None:
            continue
        nc = int(row["n_columns"])
        by_loc[(g, row["chromosome"])].append({
            "atom_id": row["atom_id"],
            "block_id": bid,
            "start": int(row["start_order"]),
            "end": int(row["end_order"]),
            "n_columns": nc,
            "orientation": row.get("orientation") or "+",
        })
        g_blk_tot[g][bid] += nc

    edge_support: dict[DirectedAdjacency, set[str]] = defaultdict(set)
    blk_present_refs: dict[str, set[str]] = defaultdict(set)
    blk_dom_chr: dict[str, dict[str, tuple[int, str]]] = defaultdict(dict)
    for (g, c), rows in sorted(by_loc.items()):
        rows.sort(key=lambda r: (r["start"], r["end"]))
        cols_by_b: Counter[str] = Counter()
        for r in rows:
            cols_by_b[r["block_id"]] += r["n_columns"]
        g_tot = g_blk_tot.get(g, {})
        valid = {
            b for b, nc in cols_by_b.items()
            if nc >= min(cfg.min_locus_columns, max(1, math.ceil(0.5 * blk_by_id[b].ref_columns)))
            and nc >= cfg.min_locus_fraction * max(1, g_tot.get(b, 0))
            and blk_by_id[b].signature.get(g) in (None, c)
        }
        for b in valid:
            blk_present_refs[b].add(g)
            prev = blk_dom_chr[g].get(b)
            if prev is None or cols_by_b[b] > prev[0]:
                blk_dom_chr[g][b] = (cols_by_b[b], c)
        if len(valid) < 2:
            continue
        clsb_runs: list[tuple[str, list[dict]]] = []
        for r in rows:
            b = r["block_id"]
            if b not in valid:
                continue
            if clsb_runs and clsb_runs[-1][0] == b:
                clsb_runs[-1][1].append(r)
            else:
                clsb_runs.append((b, [r]))
        trunk_order, b_ori, _ = _resolve_locus_trunk_and_satellites(
            g, c, clsb_runs, blk_rank, blk_ref_ori,
            enabled=cfg.satellite_interleaving_filter,
            satellite_max_fraction=cfg.satellite_max_fraction,
            nested_satellite_max_ratio=cfg.nested_satellite_max_ratio,
            max_satellite_columns=cfg.min_block_columns,
        )
        for (a, oa), (b, ob) in zip(trunk_order, trunk_order[1:]):
            if a == b:
                continue
            ea = (a, "t" if oa == "+" else "h")
            eb = (b, "h" if ob == "+" else "t")
            edge_support[canonical_directed_adjacency(ea, eb)].add(g)

    min_sup = max(2, math.ceil(0.6 * len(ref_genomes)))
    clade_of = _ref_clade_map(tree_root, ref_genomes)
    # Index all extremity-incident joins supported by >=2 diploid reference genomes.
    # A competing join other=(ext, e3) only genuinely contests da=(e1, e2) when >=2
    # diploid references exhibit `other` while the candidate's partner block is PRESENT;
    # transitive skip edges occurring strictly in genomes where the partner is absent
    # are not rearrangement conflicts.
    ext_edges: dict[tuple[str, str], list[tuple[DirectedAdjacency, set[str]]]] = defaultdict(list)
    for da, gs in edge_support.items():
        if len(gs) >= 2:
            ext_edges[da[0]].append((da, gs))
            ext_edges[da[1]].append((da, gs))

    candidates: list[tuple[int, DirectedAdjacency]] = []
    refusals: Counter[str] = Counter()
    for da, gs in edge_support.items():
        sup = len(gs)
        if sup < 2:
            continue
        b1, b2 = da[0][0], da[1][0]
        if b1 == b2:
            refusals["same_block_pair"] += 1
            continue
        co_refs = blk_present_refs.get(b1, set()) & blk_present_refs.get(b2, set())
        thr = max(2, math.ceil(0.6 * max(len(co_refs), sup)))
        if sup < thr:
            refusals["below_copresence_threshold"] += 1
            continue
        if len({clade_of.get(g, g) for g in gs}) < 2:
            refusals["single_clade_join"] += 1
            continue
        contested = False
        for ext, partner_b in ((da[0], b2), (da[1], b1)):
            partner_refs = blk_present_refs.get(partner_b, set())
            for other_da, other_gs in ext_edges[ext]:
                if other_da == da:
                    continue
                if len(other_gs & partner_refs) >= 2:
                    contested = True
                    break
            if contested:
                break
        if contested:
            refusals["contested_extremity"] += 1
            continue
        n_diff_chr = sum(
            1 for g in co_refs
            if g in blk_dom_chr
            and b1 in blk_dom_chr[g]
            and b2 in blk_dom_chr[g]
            and blk_dom_chr[g][b1][1] != blk_dom_chr[g][b2][1]
        )
        if n_diff_chr >= 2:
            refusals["split_across_chromosomes"] += 1
            continue
        candidates.append((sup, da))
    candidates.sort(key=lambda item: (-item[0], item[1]))

    # Build linear chains without cycles
    parent_uf = {b.block_id: b.block_id for b in blocks}

    def find(x: str) -> str:
        while parent_uf[x] != x:
            parent_uf[x] = parent_uf[parent_uf[x]]
            x = parent_uf[x]
        return x

    used_ext: set[tuple[str, str]] = set()
    link_map: dict[tuple[str, str], tuple[str, str]] = {}
    n_merges = 0
    for _, da in candidates:
        e1, e2 = da
        if e1 in used_ext or e2 in used_ext:
            continue
        r1, r2 = find(e1[0]), find(e2[0])
        if r1 == r2:
            continue
        parent_uf[r2] = r1
        used_ext.add(e1)
        used_ext.add(e2)
        link_map[e1] = e2
        link_map[e2] = e1
        n_merges += 1

    if n_merges == 0:
        return blocks, blk_by_id, fam_to_blk, blk_rank, blk_ref_ori, {
            "enabled": True,
            "n_before": len(blocks),
            "n_after": len(blocks),
            "n_merges": 0,
            "min_ref_support": min_sup,
            "refusals": dict(sorted(refusals.items())),
        }

    # Walk each linear chain from an unlinked extremity
    visited: set[str] = set()
    chains: list[list[tuple[str, str]]] = []
    for b in blocks:
        bid = b.block_id
        if bid in visited:
            continue
        h_linked = (bid, "h") in link_map
        t_linked = (bid, "t") in link_map
        if h_linked and t_linked:
            continue  # interior node; will be reached from an endpoint
        # Start walking from the unlinked side
        chain: list[tuple[str, str]] = []
        cur_b = bid
        cur_ori = "+" if not h_linked else "-"
        while True:
            visited.add(cur_b)
            chain.append((cur_b, cur_ori))
            exit_ext = (cur_b, "t" if cur_ori == "+" else "h")
            if exit_ext not in link_map:
                break
            nxt_b, nxt_enter = link_map[exit_ext]
            if nxt_b in visited:
                break
            cur_b = nxt_b
            cur_ori = "+" if nxt_enter == "h" else "-"
        chains.append(chain)

    # Rebuild merged ContiguousBlocks deterministically sorted by total columns
    merged_raw: list[tuple[float, list[tuple[str, str]], list[str], dict[str, str], dict[str, str]]] = []
    for chain in chains:
        merged_atoms: list[str] = []
        merged_ori: dict[str, str] = {}
        for bid, ori in chain:
            aids = list(blk_by_id[bid].atom_ids)
            if ori == "-":
                aids.reverse()
            for a in aids:
                merged_atoms.append(a)
                base_o = blk_ref_ori[bid][a]
                merged_ori[a] = base_o if ori == "+" else ("-" if base_o == "+" else "+")
        # Signature: keep chromosome c for genome g only if all constituent blocks agree on c
        merged_sig: dict[str, str] = {}
        for g in ref_genomes:
            cs = {blk_by_id[bid].signature.get(g) for bid, _ in chain if blk_by_id[bid].signature.get(g) is not None}
            if len(cs) == 1:
                merged_sig[g] = next(iter(cs))
        tot_ref_cols = sum(blk_by_id[bid].ref_columns for bid, _ in chain)
        merged_raw.append((tot_ref_cols, chain, merged_atoms, merged_sig, merged_ori))

    merged_raw.sort(key=lambda item: (-item[0], item[1][0][0]))
    new_blocks: list[ContiguousBlock] = []
    new_blk_by_id: dict[str, ContiguousBlock] = {}
    new_fam_to_blk: dict[str, str] = {}
    new_blk_rank: dict[str, dict[str, int]] = {}
    new_blk_ref_ori: dict[str, dict[str, str]] = {}

    for idx, (ref_cols, chain, aids_ordered, sig_map, ref_ori) in enumerate(merged_raw, start=1):
        bid = f"B{idx:02d}"
        canon_ref = blk_by_id[chain[0][0]].canonical_ref
        per_g_span: dict[str, int] = defaultdict(int)
        for a in aids_ordered:
            med_a = int(round(statistics.median(fam_spans_all[a])))
            for g in by_fam[a]:
                per_g_span[g] += med_a
        med_span = max(1, int(round(statistics.median(per_g_span.values()))) if per_g_span else 100)
        cb = ContiguousBlock(
            block_id=bid,
            signature=sig_map,
            atom_ids=tuple(aids_ordered),
            canonical_ref=canon_ref,
            ref_columns=ref_cols,
            median_gene_span=med_span,
            evidence_class=(
                "core" if all(blk_by_id[b0].evidence_class == "core" for b0, _ in chain)
                else "clade_partial"
            ),
            n_ref_genomes=len(sig_map),
            n_ref_clades=len({clade_of.get(g, g) for g in sig_map}),
            is_small_chr_block=all(blk_by_id[b0].is_small_chr_block for b0, _ in chain),
            atom_orientations=dict(ref_ori),
        )
        new_blocks.append(cb)
        new_blk_by_id[bid] = cb
        new_blk_rank[bid] = {a: i for i, a in enumerate(aids_ordered)}
        new_blk_ref_ori[bid] = ref_ori
        for a in aids_ordered:
            new_fam_to_blk[a] = bid

    return new_blocks, new_blk_by_id, new_fam_to_blk, new_blk_rank, new_blk_ref_ori, {
        "enabled": True,
        "n_before": len(blocks),
        "n_after": len(new_blocks),
        "n_merges": n_merges,
        "min_ref_support": min_sup,
        "refusals": dict(sorted(refusals.items())),
    }


def _merge_clsb_chains(
    blocks: list[ContiguousBlock],
    blk_rank: dict[str, dict[str, int]],
    blk_ref_ori: dict[str, dict[str, str]],
    ref_genomes: list[str],
    tree_root: TreeNode,
    atoms: list[dict[str, str]],
    fam_to_blk: dict[str, str],
    by_fam: dict[str, dict[str, Counter[str]]],
    fam_spans_all: dict[str, list[int]],
    cfg: KaryotypeConfig,
    *,
    max_rounds: int = 8,
) -> tuple[
    list[ContiguousBlock],
    dict[str, ContiguousBlock],
    dict[str, str],
    dict[str, dict[str, int]],
    dict[str, dict[str, str]],
    dict,
]:
    """Iteratively merge uncontested clade-spanning directed block joins into CLSB macro-blocks.

    A directed extremity join ``((b1, e1), (b2, e2))`` is merged into a single
    Chromosome-Like Synteny Block (CLSB) when:
    1. ``len(ref_genomes) >= 3`` and the exact directed join is observed in
       ``>= max(2, ceil(0.6 * obs))`` diploid reference genomes, where ``obs``
       is the number of diploid references carrying *both* endpoint blocks
       anywhere in the genome (not restricted to same-chromosome co-presence);
    2. Supporting references span ``>= 2`` independent major clades under the
       ingroup MRCA;
    3. Neither extremity has any competing directed join supported by ``>= 2``
       diploid reference genomes in which the candidate's partner block is
       present (preserves all clade-shared RCTs/EEJs without blocking on
       transitive skips over absent partial blocks);
    4. Fewer than ``2`` diploid references place ``b1`` and ``b2`` on different
       chromosomes (prevents welding across shared interchromosomal breakpoints);
    5. Merging does not close a cycle.
    """
    n_initial = len(blocks)
    blk_by_id = {b.block_id: b for b in blocks}
    if not cfg.clsb_merge or len(ref_genomes) < 3 or len(blocks) < 2:
        return blocks, blk_by_id, fam_to_blk, blk_rank, blk_ref_ori, {
            "enabled": cfg.clsb_merge,
            "n_before": n_initial,
            "n_after": n_initial,
            "n_merges": 0,
            "n_rounds": 0,
        }

    total_merges = 0
    rounds = 0
    last_audit: dict = {}
    for _ in range(max_rounds):
        rounds += 1
        blocks, blk_by_id, fam_to_blk, blk_rank, blk_ref_ori, audit = _merge_clsb_chains_pass(
            blocks, blk_rank, blk_ref_ori, ref_genomes, tree_root, atoms, fam_to_blk, by_fam, fam_spans_all, cfg,
        )
        total_merges += audit["n_merges"]
        last_audit = audit
        if audit["n_merges"] == 0:
            break
    last_audit["n_before"] = n_initial
    last_audit["n_after"] = len(blocks)
    last_audit["n_merges"] = total_merges
    last_audit["n_rounds"] = rounds
    return blocks, blk_by_id, fam_to_blk, blk_rank, blk_ref_ori, last_audit


def _seq_l95(counts: Counter[str]) -> int:
    """Fewest sequences accounting for >=95% of anchored columns in one genome."""
    return seq_l95(counts)


def _detect_scaffold_genomes(
    cand_diploids: list[str],
    seq_cols_by_genome: dict[str, Counter[str]],
    *,
    tree_root: TreeNode | None = None,
) -> tuple[set[str], dict]:
    """Delegate to the unified panel scaffold detector in ``assembly_qc``."""
    return detect_panel_scaffold_genomes(
        cand_diploids, seq_cols_by_genome, tree_root=tree_root
    )


def _resolved_leaf_ploidy(
    tree_root: TreeNode,
    ploidy_model: PloidyModel | None,
    genomes: Iterable[str],
    basal_outgroups: set[str],
) -> tuple[dict[str, int], dict[str, int], set[str]]:
    """Propagate branch/clade WGD/WGT annotations from ``ploidy_model`` to leaf genomes.

    Uses :meth:`PloidyModel.genome_copies` so internal-branch WGDs/WGTs
    propagate multiplicatively to every descendant leaf.  Relative to the
    ingroup baseline (minimum cumulative copies among non-basal ingroup
    leaves), leaves with strictly higher copy multiplicity are marked as
    declared ingroup polyploids (so a shared WGD on the ingroup root such as
    ``Poales -> AGK12`` does not strip every diploid grass from reference
    selection while still marking ``Zm`` as 2x relative to ``AGK12``, and any
    subclade WGD/WGT such as ``Brassicaceae -> Brassica (3x)`` properly
    propagates to every descendant leaf).

    Returns ``(relative_copies, cumulative_copies, declared_poly_leaves)``.
    """
    genome_list = sorted({str(g) for g in genomes})
    genome_set = set(genome_list)
    cum_copies: dict[str, int] = {g: 1 for g in genome_list}
    if ploidy_model is not None:
        tree_nwk = tree_root.write_newick()
        propagated = ploidy_model.genome_copies(tree_nwk)
        for g in genome_list:
            if g in propagated:
                cum_copies[g] = max(1, int(propagated[g]))
        # Also honor any leaf-only event whose child_node matches a leaf not matched above
        for ev in ploidy_model.events:
            if ev.child_node in genome_set and ev.child_node not in propagated:
                cum_copies[ev.child_node] = max(cum_copies[ev.child_node], int(ev.copies))

    ingroup = [g for g in genome_list if g not in basal_outgroups]
    ig_base = min((cum_copies[g] for g in ingroup), default=1)
    rel_copies: dict[str, int] = {}
    for g in genome_list:
        if g in basal_outgroups:
            rel_copies[g] = cum_copies[g]
        else:
            rel_copies[g] = max(1, math.ceil(cum_copies[g] / max(1, ig_base)))
    declared_poly = {g for g, mult in rel_copies.items() if mult > 1}
    return rel_copies, cum_copies, declared_poly


def condense_contiguous_blocks(
    atoms: list[dict[str, str]],
    tree_root: TreeNode,
    ploidy_model: PloidyModel | None,
    root_dir: Path,
    *,
    config: KaryotypeConfig | None = None,
    ref_scope_genomes: set[str] | None = None,
) -> dict:
    """Condense oriented atoms into canonically-oriented contiguous macro-blocks."""
    cfg = config or KaryotypeConfig()
    all_genomes = sorted({r["genome"] for r in atoms})
    basal_out_list, outgroup_mode = _resolve_outgroup_leaves(
        tree_root, set(all_genomes), explicit_outgroups=cfg.outgroups
    )
    basal_out = set(basal_out_list)
    scope_set = (set(ref_scope_genomes) & set(all_genomes)) if ref_scope_genomes is not None else None
    effective_basal_out = basal_out - scope_set if scope_set is not None else basal_out
    copies_of, cumulative_copies_of, poly_genomes = _resolved_leaf_ploidy(
        tree_root, ploidy_model, all_genomes, effective_basal_out
    )

    by_fam: dict[str, dict[str, Counter[str]]] = defaultdict(lambda: defaultdict(Counter))
    fam_ref_pos: dict[str, dict[str, tuple[str, float, str, int]]] = defaultdict(dict)
    fam_spans_all: dict[str, list[int]] = defaultdict(list)
    seq_cols_by_genome: dict[str, Counter[str]] = defaultdict(Counter)
    for row in atoms:
        aid, g, c = row["atom_id"], row["genome"], row["chromosome"]
        s, e, nc = int(row["start_order"]), int(row["end_order"]), int(row["n_columns"])
        ori = row.get("orientation") or "+"
        by_fam[aid][g][c] += nc
        seq_cols_by_genome[g][c] += nc
        fam_spans_all[aid].append(e - s + 1)
        prev = fam_ref_pos[aid].get(g)
        if prev is None or nc > prev[3]:
            fam_ref_pos[aid][g] = (c, 0.5 * (s + e), ori, nc)

    # Empirically detect undeclared multi-copy (polyploid) genomes directly from
    # multi-chromosome atom duplication so blind WGD detection never loses the
    # second subgenome to single-chromosome `off_signature_chromosome` filtering.
    min_atom_genomes = max(2, math.ceil(0.4 * len(all_genomes)))
    emp_total: Counter[str] = Counter()
    emp_multi: Counter[str] = Counter()
    for gmap in by_fam.values():
        if len(gmap) < min_atom_genomes:
            continue
        for g, cmap in gmap.items():
            top = cmap.most_common(2)
            if top[0][1] < 12:
                continue
            emp_total[g] += 1
            if len(top) >= 2 and top[1][1] >= max(12, 0.3 * top[0][1]):
                emp_multi[g] += 1
    empirical_poly_genomes = {
        g for g in all_genomes
        if (
            (emp_multi[g] >= 3 and emp_total[g] >= 5 and (emp_multi[g] / emp_total[g]) >= 0.15)
            or (emp_multi[g] >= 3 and emp_total[g] >= 3 and (emp_multi[g] / emp_total[g]) >= 0.50)
        )
    }
    effective_poly_genomes = poly_genomes | empirical_poly_genomes
    for g in empirical_poly_genomes:
        copies_of[g] = max(copies_of[g], 2)

    declared_scaffolds = set(cfg.scaffold_genomes) & set(all_genomes)

    empirical_scaffold_genomes: set[str] = set()
    scaffold_detection_audit: dict = {"method": "disabled"}
    if cfg.scaffold_auto_detect:
        cand_diploids = [
            g for g in all_genomes
            if g not in effective_poly_genomes
            and g not in effective_basal_out
            and g not in declared_scaffolds
            and (scope_set is None or g in scope_set)
        ]
        empirical_scaffold_genomes, scaffold_detection_audit = _detect_scaffold_genomes(
            cand_diploids, seq_cols_by_genome, tree_root=tree_root
        )
    effective_scaffold_genomes = declared_scaffolds | empirical_scaffold_genomes
    noisy_genome_audit = assess_genome_assembly_qc(
        sequences_from_atoms(atoms),
        exclude_genomes=effective_basal_out,
        polyploid_genomes=effective_poly_genomes,
        scaffold_genomes=effective_scaffold_genomes,
        scatter_threshold=cfg.noisy_genome_scatter_threshold,
        private_bp_threshold=cfg.noisy_genome_private_bp_threshold,
    )
    flagged_noisy_genomes = set(noisy_genome_audit.get("flagged_noisy_genomes", ()))
    noisy_downweighted_genomes: set[str] = set()
    if cfg.downweight_noisy_genomes and flagged_noisy_genomes:
        clean_ingroup_remaining = [
            g for g in all_genomes
            if g not in effective_poly_genomes
            and g not in effective_scaffold_genomes
            and g not in effective_basal_out
            and g not in flagged_noisy_genomes
            and (scope_set is None or g in scope_set)
        ]
        if len(clean_ingroup_remaining) >= 2:
            noisy_downweighted_genomes = set(flagged_noisy_genomes)
            effective_scaffold_genomes = effective_scaffold_genomes | noisy_downweighted_genomes

    if scope_set is not None:
        scoped_diploids = [
            g for g in all_genomes
            if g in scope_set
            and g not in effective_poly_genomes
            and g not in effective_scaffold_genomes
        ]
    else:
        scoped_diploids = []

    ingroup_diploids = [
        g for g in all_genomes
        if g not in effective_poly_genomes
        and g not in effective_scaffold_genomes
        and g not in effective_basal_out
    ]
    if len(scoped_diploids) >= 2:
        ref_genomes = scoped_diploids
        ref_reason = "node_scoped_diploids"
    elif len(ingroup_diploids) >= 2:
        ref_genomes = ingroup_diploids
        ref_reason = "ingroup_diploids"
    else:
        non_poly_complete = [
            g for g in all_genomes
            if g not in effective_poly_genomes and g not in effective_scaffold_genomes
        ]
        if len(non_poly_complete) >= 2:
            ref_genomes = non_poly_complete
            ref_reason = "fallback_non_polyploid"
        else:
            non_poly = [g for g in all_genomes if g not in effective_poly_genomes]
            ref_genomes = non_poly if len(non_poly) >= 2 else list(all_genomes)
            ref_reason = "fallback_non_polyploid"

    ref_tot_cols_med = (
        float(statistics.median(sum(seq_cols_by_genome[g].values()) for g in ref_genomes))
        if ref_genomes
        else 0.0
    )
    extreme_scaffold_genomes: set[str] = set()
    for g in sorted(effective_scaffold_genomes):
        cnt = seq_cols_by_genome[g]
        g_l95 = _seq_l95(cnt)
        g_tot = sum(cnt.values())
        g_mean = g_tot / max(1, len(cnt))
        if g_l95 >= 100 and (
            g_mean < 30.0 or (ref_tot_cols_med > 0 and g_tot < 0.50 * ref_tot_cols_med)
        ):
            extreme_scaffold_genomes.add(g)

    # Step 1: Preserve the near-full-reference core, then retain sufficiently
    # supported cross-clade partial signatures as independent blocks.
    min_refs = len(ref_genomes) if len(ref_genomes) <= 3 else max(2, len(ref_genomes) - 1)
    partial_min_refs = min(
        len(ref_genomes),
        max(
            cfg.partial_signature_min_refs,
            math.ceil(cfg.partial_signature_min_fraction * len(ref_genomes)),
        ),
    )
    clade_of = _ref_clade_map(tree_root, ref_genomes)
    full_sig_groups: dict[tuple[str | None, ...], list[str]] = defaultdict(list)
    near_full_atoms: list[tuple[tuple[str | None, ...], str]] = []
    atom_support: dict[str, dict] = {}
    core_atom_ids: set[str] = set()
    for aid, gmap in by_fam.items():
        present_refs = [g for g in ref_genomes if g in gmap]
        sig = tuple(gmap[g].most_common(1)[0][0] if g in gmap else None for g in ref_genomes)
        present_clades = {clade_of.get(g, g) for g in present_refs}
        atom_support[aid] = {
            "n_ref_genomes": len(present_refs),
            "n_ref_clades": len(present_clades),
            "n_ref_columns": sum(
                gmap[g][c] for g, c in zip(ref_genomes, sig) if c is not None
            ),
            "present_ref_genomes": present_refs,
        }
        if len(present_refs) < min_refs:
            continue
        core_atom_ids.add(aid)
        if None not in sig:
            full_sig_groups[sig].append(aid)
        else:
            near_full_atoms.append((sig, aid))

    sig_groups: dict[tuple[str, tuple[str | None, ...]], list[str]] = {
        ("core", sig): list(aids) for sig, aids in full_sig_groups.items()
    }
    full_sigs_list = sorted(full_sig_groups.keys())
    for psig, aid in near_full_atoms:
        matches = [
            fsig for fsig in full_sigs_list
            if all(p is None or p == f for p, f in zip(psig, fsig))
        ]
        target_sig = matches[0] if len(matches) == 1 else psig
        sig_groups.setdefault(("core", target_sig), []).append(aid)

    max_chr_cols_by_genome: dict[str, int] = {
        g: max(cnt.values(), default=0) for g, cnt in seq_cols_by_genome.items()
    }
    n_panel_clades = max(1, len(set(clade_of.values())))
    req_small_chr_clades = min(cfg.partial_signature_min_clades, n_panel_clades)

    def _small_chr_coverage_refs(
        sig: tuple[str | None, ...],
        aids: list[str],
    ) -> int:
        """Count ref genomes where ``aids`` cover >= min_chr_coverage_fraction of a small chromosome."""
        if not cfg.relative_coverage_rescue:
            return 0
        hits = 0
        for g, c in zip(ref_genomes, sig):
            if c is None:
                continue
            chr_tot = seq_cols_by_genome[g].get(c, 0)
            if chr_tot <= 0 or chr_tot >= cfg.min_block_columns:
                continue
            if max_chr_cols_by_genome.get(g, 0) < 2 * cfg.min_block_columns:
                continue
            g_cols = sum(by_fam[a][g][c] for a in aids if g in by_fam[a])
            if (
                g_cols >= cfg.min_relative_locus_columns
                and (g_cols / chr_tot) >= cfg.min_chr_coverage_fraction
            ):
                hits += 1
        return hits

    clade_partial_groups: dict[tuple[str | None, ...], list[str]] = defaultdict(list)
    partial_atoms: list[tuple[tuple[str | None, ...], str]] = []
    small_chr_partial_min_refs = max(cfg.min_chr_coverage_refs, min(3, partial_min_refs))
    for aid, gmap in sorted(by_fam.items()):
        if aid in core_atom_ids:
            continue
        support = atom_support[aid]
        sig = tuple(
            gmap[g].most_common(1)[0][0] if g in gmap else None
            for g in ref_genomes
        )
        passes_partial = (
            support["n_ref_genomes"] >= partial_min_refs
            and support["n_ref_clades"] >= cfg.partial_signature_min_clades
        )
        passes_small_chr_partial = (
            cfg.relative_coverage_rescue
            and support["n_ref_genomes"] >= small_chr_partial_min_refs
            and support["n_ref_clades"] >= req_small_chr_clades
            and _small_chr_coverage_refs(sig, [aid]) >= cfg.min_chr_coverage_refs
        )
        if passes_partial or passes_small_chr_partial:
            clade_partial_groups[sig].append(aid)
            partial_atoms.append((sig, aid))

    # Zero-contradiction unique full-signature absorption for qualifying partial atoms:
    # if a partial signature strictly matches a single full-reference signature `fsig`
    # and no other qualifying signature agrees with `psig` while contradicting `fsig`,
    # fold it into `("core", fsig)` before contiguity splitting (any physically disjoint
    # atom is still separated by `_split_noncontiguous_sig_groups`).
    all_qual_sigs = sorted(
        set(full_sigs_list)
        | {s for s, _ in near_full_atoms}
        | set(clade_partial_groups.keys()),
        key=lambda s: (-sum(x is not None for x in s), tuple(x or "" for x in s)),
    )

    def _sigs_compatible(s1: tuple[str | None, ...], s2: tuple[str | None, ...]) -> bool:
        return all(a is None or b is None or a == b for a, b in zip(s1, s2))

    n_partial_absorbed_to_core = 0
    for psig, aid in partial_atoms:
        f_matches = [
            fsig for fsig in full_sigs_list
            if all(p is None or p == f for p, f in zip(psig, fsig))
        ]
        if len(f_matches) == 1:
            fsig = f_matches[0]
            has_contradiction = any(
                osig != psig
                and _sigs_compatible(psig, osig)
                and not _sigs_compatible(osig, fsig)
                for osig in all_qual_sigs
            )
            if not has_contradiction:
                sig_groups.setdefault(("core", fsig), []).append(aid)
                n_partial_absorbed_to_core += 1
                continue
        sig_groups.setdefault(("clade_partial", psig), []).append(aid)

    raw_blocks: list[tuple[int, str, tuple[str | None, ...], list[str]]] = []
    min_rel_block_cols = min(cfg.min_block_columns, cfg.min_relative_block_columns)
    for (evidence_class, sig), aids in sorted(
        sig_groups.items(),
        key=lambda kv: (kv[0][0], tuple(s or "" for s in kv[0][1])),
    ):
        uniq_aids = sorted(set(aids))
        tot_cols = sum(
            by_fam[a][g][c]
            for a in uniq_aids
            for g, c in zip(ref_genomes, sig)
            if c is not None and g in by_fam[a]
        )
        passes_global = tot_cols >= cfg.min_block_columns
        sig_clades = len({clade_of.get(g, g) for g, c in zip(ref_genomes, sig) if c is not None})
        passes_relative = (
            cfg.relative_coverage_rescue
            and tot_cols >= min_rel_block_cols
            and sig_clades >= req_small_chr_clades
            and _small_chr_coverage_refs(sig, uniq_aids) >= cfg.min_chr_coverage_refs
        )
        if passes_global or passes_relative:
            raw_blocks.append((tot_cols, evidence_class, sig, uniq_aids))
    raw_blocks.sort(key=lambda item: (-item[0], tuple(item[3]), item[1]))
    raw_blocks, split_audit = _split_noncontiguous_sig_groups(
        raw_blocks,
        ref_genomes,
        fam_ref_pos,
        by_fam,
        satellite_interleaving_filter=cfg.satellite_interleaving_filter,
        nested_satellite_max_ratio=cfg.nested_satellite_max_ratio,
        max_satellite_columns=cfg.min_block_columns,
    )

    blocks: list[ContiguousBlock] = []
    fam_to_blk: dict[str, str] = {}
    blk_rank: dict[str, dict[str, int]] = {}
    blk_ref_ori: dict[str, dict[str, str]] = {}
    blk_by_id: dict[str, ContiguousBlock] = {}
    for idx, (tot_cols, evidence_class, sig, aids) in enumerate(raw_blocks, start=1):
        bid = f"B{idx:02d}"
        sig_map = {g: c for g, c in zip(ref_genomes, sig) if c is not None}
        pre_order_strategy = (
            "reference" if cfg.block_atom_order == "reference" else "medoid"
        )
        canon_ref = _select_block_canonical_ref(
            aids,
            sig_map,
            ref_genomes,
            fam_ref_pos,
            by_fam,
            strategy=pre_order_strategy,
        )
        if pre_order_strategy == "medoid":
            present_aids = sorted(
                (a for a in aids if canon_ref in fam_ref_pos[a]),
                key=lambda a: (fam_ref_pos[a][canon_ref][1], a),
            )
            if present_aids and len(present_aids) < len(aids):
                present_q = {
                    a: (i + 0.5) / len(present_aids) for i, a in enumerate(present_aids)
                }
                missing_q: dict[str, float] = {}
                for a in aids:
                    if a in present_q:
                        continue
                    qs: list[float] = []
                    for g in ref_genomes:
                        if g not in fam_ref_pos[a]:
                            continue
                        g_chr = sig_map.get(g)
                        g_items = sorted(
                            (fam_ref_pos[x][g][1], x)
                            for x in aids
                            if g in fam_ref_pos[x]
                            and (g_chr is None or fam_ref_pos[x][g][0] == g_chr)
                        )
                        if len(g_items) < 2:
                            continue
                        g_seq = [x for _, x in g_items]
                        shared_g = [x for x in g_seq if x in present_q]
                        if len(shared_g) >= 2:
                            conc = sum(
                                present_q[shared_g[i]] < present_q[shared_g[j]]
                                for i in range(len(shared_g))
                                for j in range(i + 1, len(shared_g))
                            )
                            disc = (len(shared_g) * (len(shared_g) - 1) // 2) - conc
                            if disc > conc:
                                g_seq.reverse()
                        if a in g_seq:
                            qs.append((g_seq.index(a) + 0.5) / len(g_seq))
                    missing_q[a] = statistics.median(qs) if qs else 0.5
                aids_ordered = sorted(
                    aids,
                    key=lambda a: (
                        present_q[a] if a in present_q else missing_q[a],
                        0 if a in present_q else 1,
                        a,
                    ),
                )
            else:
                aids_ordered = present_aids if present_aids else sorted(aids)
            ref_ori = {}
            for a in aids_ordered:
                if len(aids_ordered) == 1:
                    plus_n = sum(
                        1 for g in ref_genomes
                        if g in fam_ref_pos[a] and fam_ref_pos[a][g][2] == "+"
                    )
                    minus_n = sum(
                        1 for g in ref_genomes
                        if g in fam_ref_pos[a] and fam_ref_pos[a][g][2] == "-"
                    )
                    ref_ori[a] = "+" if plus_n >= minus_n else "-"
                elif canon_ref in fam_ref_pos[a]:
                    ref_ori[a] = fam_ref_pos[a][canon_ref][2]
                else:
                    plus_n = sum(
                        1 for g in ref_genomes
                        if g in fam_ref_pos[a] and fam_ref_pos[a][g][2] == "+"
                    )
                    minus_n = sum(
                        1 for g in ref_genomes
                        if g in fam_ref_pos[a] and fam_ref_pos[a][g][2] == "-"
                    )
                    ref_ori[a] = "+" if plus_n >= minus_n else "-"
        else:
            aids_ordered = sorted(
                aids,
                key=lambda a: (fam_ref_pos[a][canon_ref][1] if canon_ref in fam_ref_pos[a] else 0.0, a),
            )
            ref_ori = {
                a: (fam_ref_pos[a][canon_ref][2] if canon_ref in fam_ref_pos[a] else "+")
                for a in aids_ordered
            }
        rank = {a: i for i, a in enumerate(aids_ordered)}
        per_g_span: dict[str, int] = defaultdict(int)
        for a in aids_ordered:
            med_a = int(round(statistics.median(fam_spans_all[a])))
            for g in by_fam[a]:
                per_g_span[g] += med_a
        med_span = max(1, int(round(statistics.median(per_g_span.values()))) if per_g_span else 100)
        is_small_chr = (
            cfg.relative_coverage_rescue
            and _small_chr_coverage_refs(sig, aids_ordered) >= cfg.min_chr_coverage_refs
        )
        cb = ContiguousBlock(
            block_id=bid,
            signature=sig_map,
            atom_ids=tuple(aids_ordered),
            canonical_ref=canon_ref,
            ref_columns=tot_cols / max(1, len(sig_map)),
            median_gene_span=med_span,
            evidence_class=evidence_class,
            n_ref_genomes=len(sig_map),
            n_ref_clades=len({clade_of.get(g, g) for g in sig_map}),
            is_small_chr_block=is_small_chr,
            atom_orientations=dict(ref_ori),
        )
        blocks.append(cb)
        blk_by_id[bid] = cb
        blk_rank[bid] = rank
        blk_ref_ori[bid] = ref_ori
        for a in aids_ordered:
            fam_to_blk[a] = bid

    # Step 2: CLSB (Clade-Level Shared Boundary) merging of uncontested directed joins
    blocks, blk_by_id, fam_to_blk, blk_rank, blk_ref_ori, clsb_audit = _merge_clsb_chains(
        blocks, blk_rank, blk_ref_ori, ref_genomes, tree_root, atoms, fam_to_blk, by_fam, fam_spans_all, cfg
    )

    signed_ext = _signed_extremity_corroborated_pairs(root_dir, fam_to_blk)
    mg_pairs = signed_ext["multi_genome_pairs"] if signed_ext is not None else {}

    # Project blocks onto all leaves with unified shadow filter + macroscopic Kendall orientation
    by_loc: dict[tuple[str, str], list[dict]] = defaultdict(list)
    locus_max_order: dict[tuple[str, str], int] = defaultdict(int)
    for row in atoms:
        g, c, s, e, nc = row["genome"], row["chromosome"], int(row["start_order"]), int(row["end_order"]), int(row["n_columns"])
        locus_max_order[(g, c)] = max(locus_max_order[(g, c)], e)
        bid = fam_to_blk.get(row["atom_id"])
        if bid is None:
            continue
        by_loc[(g, c)].append({
            "atom_id": row["atom_id"],
            "block_id": bid,
            "start": s,
            "end": e,
            "n_columns": nc,
            "orientation": row.get("orientation") or "+",
        })

    ref_set = set(ref_genomes)
    leaf_dir_adjs: dict[str, set[DirectedAdjacency]] = defaultdict(set)
    leaf_dir_adj_mults: dict[str, Counter[DirectedAdjacency]] = defaultdict(Counter)
    leaf_fams: dict[str, set[str]] = defaultdict(set)
    filtered_leaf_fams: dict[str, set[str]] = defaultdict(set)
    filtered_below_thresh_by_loc: dict[tuple[str, str], set[str]] = defaultdict(set)
    leaf_counts: dict[str, Counter[str]] = defaultdict(Counter)
    leaf_runs_by_loc: dict[tuple[str, str], list[dict]] = {}
    leaf_runs_raw_by_loc: dict[tuple[str, str], list[tuple[str, list[dict]]]] = {}
    leaf_order_by_loc: dict[tuple[str, str], list[tuple[str, str]]] = {}
    leaf_recovery_order_by_loc: dict[tuple[str, str], list[tuple[str, str]]] = {}
    leaf_satellite_segments: dict[str, list[dict]] = defaultdict(list)
    proj_total_instances = 0
    proj_retained_instances = 0
    proj_filtered_reasons: Counter[str] = Counter()
    proj_filtered_by_block: Counter[str] = Counter()

    for (g, c), rows in sorted(by_loc.items()):
        rows.sort(key=lambda r: (r["start"], r["end"]))
        all_runs: list[tuple[str, list[dict]]] = []
        for r in rows:
            b = r["block_id"]
            if all_runs and all_runs[-1][0] == b:
                all_runs[-1][1].append(r)
            else:
                all_runs.append((b, [r]))
        rec_trunk_order, _, _ = _resolve_locus_trunk_and_satellites(
            g, c, all_runs, blk_rank, blk_ref_ori,
            enabled=cfg.satellite_interleaving_filter,
            satellite_max_fraction=cfg.satellite_max_fraction,
            nested_satellite_max_ratio=cfg.nested_satellite_max_ratio,
            max_satellite_columns=cfg.min_block_columns,
        )
        leaf_recovery_order_by_loc[(g, c)] = rec_trunk_order
        cols_by_b: Counter[str] = Counter()
        for r in rows:
            cols_by_b[r["block_id"]] += r["n_columns"]
        is_poly = copies_of.get(g, 1) > 1
        eff_min_locus = int(cfg.min_locus_columns)
        eff_frac = cfg.polyploid_locus_fraction if is_poly else cfg.min_locus_fraction
        eff_cols = max(min(20, eff_min_locus), eff_min_locus // copies_of.get(g, 1)) if is_poly else eff_min_locus
        est_floor = min(eff_cols, 20 if is_poly else cfg.min_established_locus_columns)
        # On large multi-reference panels (N_refs > anchor), clade-shared
        # rearrangements legitimately carve chromosomes into shorter multi-genome
        # synteny blocks; scale the established-block per-genome reference threshold
        # smoothly with N_refs so high-mass conserved blocks are not cliff-dropped.
        if cfg.large_panel_ref_scale and len(ref_genomes) > cfg.large_panel_ref_anchor:
            ref_scale = (cfg.large_panel_ref_anchor / len(ref_genomes)) ** 0.75
            est_ref_thresh = max(est_floor, round(eff_min_locus * ref_scale))
        else:
            est_ref_thresh = eff_min_locus
        chr_tot_cols = seq_cols_by_genome[g].get(c, 0)
        valid: set[str] = set()
        for b, nc in sorted(cols_by_b.items()):
            proj_total_instances += 1
            blk = blk_by_id[b]
            if g in ref_set and blk.signature.get(g) not in (None, c):
                proj_filtered_reasons["off_signature_chromosome"] += 1
                proj_filtered_by_block[b] += 1
                filtered_leaf_fams[g].add(b)
                continue
            ref_c = blk.ref_columns
            if blk.is_small_chr_block:
                rel_floor = min(eff_cols, max(cfg.min_relative_locus_columns, math.ceil(eff_frac * ref_c)))
                block_floor = rel_floor
            elif ref_c >= eff_min_locus or (
                cfg.large_panel_ref_scale
                and len(ref_genomes) > cfg.large_panel_ref_anchor
                and ref_c >= est_ref_thresh
                and blk.n_ref_genomes >= partial_min_refs
                and blk.ref_columns * blk.n_ref_genomes >= 3 * eff_min_locus
            ):
                block_floor = min(eff_cols, max(est_floor, math.ceil(eff_frac * ref_c)))
            else:
                block_floor = eff_min_locus
            if nc < block_floor:
                proj_filtered_reasons["below_min_locus_columns"] += 1
                proj_filtered_by_block[b] += 1
                filtered_leaf_fams[g].add(b)
                filtered_below_thresh_by_loc[(g, c)].add(b)
                continue
            chr_cov_ok = (
                blk.is_small_chr_block
                and chr_tot_cols > 0
                and (nc / chr_tot_cols) >= cfg.min_chr_coverage_fraction
            )
            if nc < eff_frac * ref_c and not chr_cov_ok:
                proj_filtered_reasons["below_min_locus_fraction"] += 1
                proj_filtered_by_block[b] += 1
                filtered_leaf_fams[g].add(b)
                filtered_below_thresh_by_loc[(g, c)].add(b)
                continue
            valid.add(b)
            proj_retained_instances += 1
        if not valid:
            continue

        runs: list[tuple[str, list[dict]]] = []
        for r in rows:
            b = r["block_id"]
            if b not in valid:
                continue
            if runs and runs[-1][0] == b:
                runs[-1][1].append(r)
            else:
                runs.append((b, [r]))

        leaf_runs_raw_by_loc[(g, c)] = runs
        trunk_order, b_ori, sat_recs = _resolve_locus_trunk_and_satellites(
            g, c, runs, blk_rank, blk_ref_ori,
            enabled=cfg.satellite_interleaving_filter,
            satellite_max_fraction=cfg.satellite_max_fraction,
            nested_satellite_max_ratio=cfg.nested_satellite_max_ratio,
            max_satellite_columns=cfg.min_block_columns,
        )
        leaf_order_by_loc[(g, c)] = trunk_order
        if sat_recs:
            leaf_satellite_segments[g].extend(sat_recs)
        leaf_runs_by_loc[(g, c)] = [
            {
                "block_id": b,
                "start": min(x["start"] for x in rlist),
                "end": max(x["end"] for x in rlist),
                "n_columns": sum(x["n_columns"] for x in rlist),
                "orientation": b_ori[b],
            }
            for b, rlist in runs
        ]
        for b in sorted(valid):
            leaf_fams[g].add(b)
            leaf_counts[g][b] += 1

    # Conserved interior-block guard: Pass 2 nested-satellite exclusion targets
    # private/minority nested insertions.  If a block is enclosed inside a host
    # across >=2 leaves and >=50% of the leaves where it is present, removing it
    # from trunk_order across the panel strips all its adjacencies and fabricates
    # a spurious degree-0 1-block CAR at ancestral nodes.  Re-resolve those loci
    # with such conserved blocks protected in trunk_order.
    if cfg.satellite_interleaving_filter and leaf_satellite_segments:
        nested_leaf_sets: dict[str, set[str]] = defaultdict(set)
        for g, recs in leaf_satellite_segments.items():
            for rec in recs:
                if rec["kind"] == "nested_satellite":
                    nested_leaf_sets[rec["satellite_block_id"]].add(g)
        present_leaf_counts = Counter(b for fams in leaf_fams.values() for b in fams)
        conserved_nested = {
            b for b, gs in nested_leaf_sets.items()
            if len(gs) >= 2 and len(gs) * 2 >= present_leaf_counts.get(b, 0)
        }
        if conserved_nested:
            for (g, c), runs in sorted(leaf_runs_raw_by_loc.items()):
                if not any(b in conserved_nested for b, _ in runs):
                    continue
                trunk_order, _, sat_recs = _resolve_locus_trunk_and_satellites(
                    g, c, runs, blk_rank, blk_ref_ori,
                    enabled=True,
                    satellite_max_fraction=cfg.satellite_max_fraction,
                    nested_satellite_max_ratio=cfg.nested_satellite_max_ratio,
                    max_satellite_columns=cfg.min_block_columns,
                    protected_nested_blocks=conserved_nested,
                )
                leaf_order_by_loc[(g, c)] = trunk_order
                leaf_satellite_segments[g] = [
                    r for r in leaf_satellite_segments.get(g, ())
                    if r["chromosome"] != c
                ]
                if sat_recs:
                    leaf_satellite_segments[g].extend(sat_recs)
                elif not leaf_satellite_segments.get(g):
                    leaf_satellite_segments.pop(g, None)

    # A single biological copy of a macro-block split across multiple loci (by
    # scaffold breaks or lineage-specific translocations/fissions) carries
    # disjoint atom subsets rather than duplicated paralogs.  Recompute multi-
    # locus copy counts from per-atom multi-locus overlap so split single-copy
    # blocks never fabricate copy_conflicts or spurious blind WGDs while true
    # polyploid paralogs keep their full copy multiplicity (2x, 3x, 4x, ...).
    intra_clsb_splits: dict[str, list[dict]] = defaultdict(list)
    for g, cnts in leaf_counts.items():
        for b, raw_c in list(cnts.items()):
            if raw_c <= 1:
                continue
            atom_depths: list[int] = []
            for aid in blk_by_id[b].atom_ids:
                cmap = by_fam.get(aid, {}).get(g)
                if not cmap:
                    continue
                depth = sum(1 for nc in cmap.values() if nc >= 12)
                if depth > 0:
                    atom_depths.append(depth)
            if not atom_depths:
                cnts[b] = 1
                true_copies = 1
            else:
                min_support = 1 if len(atom_depths) == 1 else max(2, math.ceil(0.25 * len(atom_depths)))
                true_copies = 1
                for k in range(2, max(atom_depths) + 1):
                    if sum(1 for d in atom_depths if d >= k) >= min_support:
                        true_copies = k
                cnts[b] = true_copies
            if raw_c > true_copies and g not in effective_scaffold_genomes:
                split_chrs = []
                for (lg, lc), runs_here in sorted(leaf_runs_by_loc.items()):
                    if lg != g:
                        continue
                    cols_here = sum(r["n_columns"] for r in runs_here if r["block_id"] == b)
                    if cols_here > 0:
                        split_chrs.append({"chr_id": lc, "n_columns": cols_here})
                if len(split_chrs) > true_copies:
                    intra_clsb_splits[g].append({
                        "block_id": b,
                        "chromosomes": split_chrs,
                        "copy_count": true_copies,
                        "n_extra_fissions": len(split_chrs) - true_copies,
                    })

    valid_leaf_counts = Counter(b for fams in leaf_fams.values() for b in fams)
    split_blocks_by_genome = {
        g: {rec["block_id"] for rec in recs}
        for g, recs in intra_clsb_splits.items()
    }
    # Emit directed leaf adjacencies without fabricating false shortcut edges across
    # an active (>=2 leaves) macro-block that is physically present on the same
    # chromosome between `a` and `b` but filtered below threshold (absent != unknown).
    # On diploid genomes, ignore below-threshold paralog shadows of blocks already
    # validly placed on another chromosome (unless genuinely split across chromosomes).
    # Process non-basal genomes first so basal-outgroup exact signed macro-block
    # adjacencies can be corroborated either by upstream atom-boundary transitions
    # (`mg_pairs`) or by exact signed extremity agreement across >=2 non-basal
    # genomes (recovering deep outgroup polarizations like 310 Mya Gallus chr 9
    # while still blocking opposite-orientation or 1-species coincidences).
    basal_pending: list[tuple[str, str, str, DirectedAdjacency]] = []
    for (g, c), oriented_order in sorted(leaf_order_by_loc.items()):
        rec_order = [b for b, _ in leaf_recovery_order_by_loc.get((g, c), ())]
        rec_pos = {b: idx for idx, b in enumerate(rec_order)}
        is_diploid_g = g not in effective_poly_genomes
        split_blks_g = split_blocks_by_genome.get(g, set())
        unk_on_loc = {
            m for m in filtered_below_thresh_by_loc.get((g, c), ())
            if valid_leaf_counts[m] >= 2
            and not (is_diploid_g and m in leaf_fams[g] and m not in split_blks_g)
        }
        for (a, oa), (b, ob) in zip(oriented_order, oriented_order[1:]):
            if a == b:
                continue
            if unk_on_loc and a in rec_pos and b in rec_pos:
                lo_i, hi_i = (rec_pos[a], rec_pos[b]) if rec_pos[a] < rec_pos[b] else (rec_pos[b], rec_pos[a])
                if any(rec_order[k] in unk_on_loc for k in range(lo_i + 1, hi_i)):
                    continue
            ea = (a, "t" if oa == "+" else "h")
            eb = (b, "h" if ob == "+" else "t")
            da = canonical_directed_adjacency(ea, eb)
            if cfg.signed_outgroup_corroboration and g in basal_out and signed_ext is not None:
                basal_pending.append((g, a, b, da))
            else:
                leaf_dir_adjs[g].add(da)
                leaf_dir_adj_mults[g][da] += 1
    if basal_pending:
        non_basal_dir_counts: Counter[DirectedAdjacency] = Counter(
            da
            for lg, adjs in leaf_dir_adjs.items()
            if lg not in basal_out
            for da in adjs
        )
        for g, a, b, da in basal_pending:
            gs_ok = mg_pairs.get(frozenset((a, b)), set())
            atom_corrob = g in gs_ok and len(gs_ok - {g}) >= 1
            if not atom_corrob and non_basal_dir_counts[da] < 2:
                continue
            leaf_dir_adjs[g].add(da)
            leaf_dir_adj_mults[g][da] += 1

    partial_candidate_ids = {
        aid for aids in clade_partial_groups.values() for aid in aids
    }
    retention_rows: list[dict] = []
    for aid, support in sorted(atom_support.items()):
        retained = aid in fam_to_blk
        if aid in core_atom_ids:
            evidence_class = "core"
        elif aid in partial_candidate_ids:
            evidence_class = "clade_partial"
        else:
            evidence_class = "sparse"
        if retained:
            reason = "not_applicable"
        elif evidence_class in ("core", "clade_partial"):
            reason = "below_min_block_columns"
        elif support["n_ref_genomes"] < partial_min_refs:
            reason = "insufficient_reference_support"
        else:
            reason = "insufficient_independent_clades"
        retention_rows.append({
            "atom_id": aid,
            "status": "retained" if retained else "unknown",
            "evidence_class": evidence_class,
            "block_id": fam_to_blk.get(aid, "unknown"),
            "reason": reason,
            **support,
        })
    retention_audit = {
        "n_atoms": len(retention_rows),
        "n_retained": sum(row["status"] == "retained" for row in retention_rows),
        "n_partial_absorbed_to_core": n_partial_absorbed_to_core,
        "retained_by_class": dict(sorted(Counter(
            row["evidence_class"] for row in retention_rows
            if row["status"] == "retained"
        ).items())),
        "excluded_reasons": dict(sorted(Counter(
            row["reason"] for row in retention_rows if row["status"] == "unknown"
        ).items())),
        "thresholds": {
            "core_min_refs": min_refs,
            "partial_min_refs": partial_min_refs,
            "partial_min_fraction": cfg.partial_signature_min_fraction,
            "partial_min_clades": cfg.partial_signature_min_clades,
            "min_block_columns": cfg.min_block_columns,
        },
        "atoms": retention_rows,
    }
    zero_leaf_blocks = [b.block_id for b in blocks if valid_leaf_counts[b.block_id] == 0]
    leaf_projection_audit = {
        "n_locus_instances_total": proj_total_instances,
        "n_locus_instances_retained": proj_retained_instances,
        "n_locus_instances_filtered": proj_total_instances - proj_retained_instances,
        "filtered_reasons": dict(sorted(proj_filtered_reasons.items())),
        "n_blocks": len(blocks),
        "n_zero_leaf_blocks": len(zero_leaf_blocks),
        "zero_leaf_blocks": zero_leaf_blocks,
        "filtered_instances_by_block": dict(sorted(proj_filtered_by_block.items())),
    }

    censored_leaf_extremities: dict[str, set[tuple[str, str]]] = {}
    for g in sorted(effective_scaffold_genomes):
        bonded_ext: set[tuple[str, str]] = set()
        for e1, e2 in leaf_dir_adjs.get(g, ()):
            bonded_ext.add(e1)
            bonded_ext.add(e2)
        free_ext = {
            (b, end)
            for b in leaf_fams.get(g, ())
            for end in ("h", "t")
            if (b, end) not in bonded_ext
        }
        if free_ext:
            censored_leaf_extremities[g] = free_ext

    # Identify satellite micro-inversions for terminal-branch event annotation:
    # every displaced minor satellite run, every inverted nested satellite, and
    # every leaf-private nested satellite (occurs in a single genome only).
    nested_pair_genomes: dict[tuple[str, str], set[str]] = defaultdict(set)
    for g, recs in leaf_satellite_segments.items():
        for rec in recs:
            if rec["kind"] == "nested_satellite":
                nested_pair_genomes[(rec["host_block_id"], rec["satellite_block_id"])].add(g)
    satellite_micro_inversions: dict[str, list[dict]] = defaultdict(list)
    for g, recs in sorted(leaf_satellite_segments.items()):
        for rec in recs:
            if (
                rec["kind"] == "displaced_satellite"
                or rec["relative_orientation"] == "inverted"
                or len(nested_pair_genomes.get((rec["host_block_id"], rec["satellite_block_id"]), ())) == 1
            ):
                satellite_micro_inversions[g].append(rec)

    return {
        "blocks": blocks,
        "blk_by_id": blk_by_id,
        "fam_to_blk": fam_to_blk,
        "ref_genomes": ref_genomes,
        "ref_reason": ref_reason,
        "basal_outgroups": sorted(effective_basal_out),
        "tree_basal_outgroups": sorted(basal_out),
        "outgroup_mode": outgroup_mode,
        "declared_polyploid_genomes": sorted(poly_genomes),
        "declared_cumulative_copies": dict(sorted(cumulative_copies_of.items())),
        "empirical_polyploid_genomes": sorted(empirical_poly_genomes),
        "scaffold_genomes": sorted(effective_scaffold_genomes),
        "empirical_scaffold_genomes": sorted(empirical_scaffold_genomes),
        "extreme_scaffold_genomes": sorted(extreme_scaffold_genomes),
        "noisy_downweighted_genomes": sorted(noisy_downweighted_genomes),
        "scaffold_detection_audit": scaffold_detection_audit,
        "noisy_genome_audit": noisy_genome_audit,
        "censored_leaf_extremities": censored_leaf_extremities,
        "leaf_dir_adjs": dict(leaf_dir_adjs),
        "leaf_dir_adj_mults": {g: dict(c) for g, c in leaf_dir_adj_mults.items()},
        "leaf_fams": dict(leaf_fams),
        "unknown_leaf_fams": {
            g: fs - leaf_fams.get(g, set())
            for g, fs in filtered_leaf_fams.items()
            if fs - leaf_fams.get(g, set())
        },
        "leaf_counts": {g: dict(c) for g, c in leaf_counts.items()},
        "intra_clsb_splits": {g: list(recs) for g, recs in sorted(intra_clsb_splits.items())},
        "leaf_satellite_segments": {g: list(recs) for g, recs in sorted(leaf_satellite_segments.items())},
        "satellite_micro_inversions": {g: list(recs) for g, recs in sorted(satellite_micro_inversions.items())},
        "leaf_runs_by_loc": leaf_runs_by_loc,
        "leaf_order_by_loc": leaf_order_by_loc,
        "leaf_recovery_order_by_loc": leaf_recovery_order_by_loc,
        "locus_max_order": dict(locus_max_order),
        "signed_ext_available": signed_ext is not None,
        "split_audit": split_audit,
        "clsb_audit": clsb_audit,
        "atom_retention": retention_audit,
        "leaf_projection_audit": leaf_projection_audit,
    }


def _inject_free_leaf_adjacencies(
    leaf_adjs: set[DirectedAdjacency],
    candidates: Iterable[DirectedAdjacency],
    *,
    is_polyploid: bool,
    copy_caps: Mapping[str, int] | None = None,
) -> tuple[set[DirectedAdjacency], dict[str, int]]:
    """Inject spanning/recovery joins onto a leaf without creating degree or cycle conflicts.

    Physical direct leaf adjacencies strictly outrank spanning/recovery injection:
    - On non-polyploid leaves (extremity capacity 1), any candidate touching an
      already-occupied extremity or closing a cycle within an existing linear
      chromosome component is skipped.
    - When multiple eligible candidates compete for the same free extremity
      (exceeding remaining capacity), all competing candidates for that
      extremity are skipped rather than broken by lexicographic order (Rule #7).
    """
    unique_cands = sorted(
        {
            da
            for da in candidates
            if da not in leaf_adjs and da[0][0] != da[1][0]
        }
    )
    stats = {
        "n_injected": 0,
        "n_skipped_occupied_extremity": 0,
        "n_skipped_competing_injection": 0,
        "n_skipped_cycle": 0,
    }
    if not unique_cands:
        return set(), stats

    ext_deg: Counter[tuple[str, str]] = Counter()
    parent_uf: dict[str, str] = {}

    def _find(x: str) -> str:
        parent_uf.setdefault(x, x)
        while parent_uf[x] != x:
            parent_uf[x] = parent_uf[parent_uf[x]]
            x = parent_uf[x]
        return x

    def _union(x: str, y: str) -> None:
        rx, ry = _find(x), _find(y)
        if rx != ry:
            parent_uf[ry] = rx

    for e1, e2 in leaf_adjs:
        ext_deg[e1] += 1
        ext_deg[e2] += 1
        if not is_polyploid:
            _union(e1[0], e2[0])

    def _cap(ext: tuple[str, str]) -> int:
        if not is_polyploid:
            return 1
        return max(1, int((copy_caps or {}).get(ext[0], 2)))

    eligible: list[DirectedAdjacency] = []
    for da in unique_cands:
        e1, e2 = da
        if ext_deg[e1] >= _cap(e1) or ext_deg[e2] >= _cap(e2):
            stats["n_skipped_occupied_extremity"] += 1
            continue
        if not is_polyploid and _find(e1[0]) == _find(e2[0]):
            stats["n_skipped_cycle"] += 1
            continue
        eligible.append(da)

    if not eligible:
        return set(), stats

    ext_demand: Counter[tuple[str, str]] = Counter()
    for e1, e2 in eligible:
        ext_demand[e1] += 1
        ext_demand[e2] += 1

    init_ext_deg = Counter(ext_deg)
    injected: set[DirectedAdjacency] = set()
    for da in eligible:
        e1, e2 = da
        if (
            init_ext_deg[e1] + ext_demand[e1] > _cap(e1)
            or init_ext_deg[e2] + ext_demand[e2] > _cap(e2)
        ):
            stats["n_skipped_competing_injection"] += 1
            continue
        if not is_polyploid and _find(e1[0]) == _find(e2[0]):
            stats["n_skipped_cycle"] += 1
            continue
        leaf_adjs.add(da)
        injected.add(da)
        ext_deg[e1] += 1
        ext_deg[e2] += 1
        if not is_polyploid:
            _union(e1[0], e2[0])

    stats["n_injected"] = len(injected)
    return injected, stats


def _known_input_hashes(root_dir: Path, manifest: dict) -> dict[str, str]:
    known: dict[str, str] = {}
    for record in manifest.get("inputs", ()):
        if not isinstance(record, dict):
            continue
        raw_path, digest = record.get("path"), record.get("sha256")
        if not raw_path or not digest:
            continue
        source = Path(raw_path)
        for candidate in (source, root_dir / source):
            try:
                known[str(candidate.resolve())] = str(digest)
            except OSError:
                continue
    return known


def _input_tree_provenance(
    path: str | Path | None,
    known_hashes: Mapping[str, str],
) -> dict | None:
    if path is None:
        return None
    source = Path(path)
    if not source.exists():
        return {"status": "missing", "n_files": 0}
    files = [source] if source.is_file() else sorted(
        candidate for candidate in source.rglob("*") if candidate.is_file()
    )
    records = []
    for candidate in files:
        relative = candidate.name if source.is_file() else candidate.relative_to(source).as_posix()
        resolved = str(candidate.resolve())
        digest = known_hashes.get(resolved) or sha256_file(candidate)
        records.append([relative, digest])
    canonical = json.dumps(records, sort_keys=True, separators=(",", ":"))
    return {
        "status": "present",
        "n_files": len(records),
        "sha256": hashlib.sha256(canonical.encode("utf-8")).hexdigest(),
    }


def reconstruct_contiguous_karyotypes(
    run_dir: str | Path,
    *,
    tree_newick: str | None = None,
    ploidy_path: str | Path | None = None,
    evidence_dir: str | Path | None = None,
    bed_dir: str | Path | Iterable[str | Path] | None = None,
    config: KaryotypeConfig | None = None,
    spanning_coll_dir: str | Path | None = None,
    panel_leaves: list[str] | None = None,
    color_frame: str = "auto",
    include_intermediates: bool = True,
    _ref_scope_genomes: set[str] | None = None,
    _target_node_label: str | None = None,
) -> MultigenomeKaryotypeResult:
    """End-to-end contiguous directed karyotype reconstruction (ARCHITECTURE §2.6)."""
    cfg = config or KaryotypeConfig()
    root_dir = Path(run_dir)
    manifest = json.loads((root_dir / "run_manifest.json").read_text(encoding="utf-8"))
    atlas_meta = json.loads((root_dir / "atlas_meta.json").read_text(encoding="utf-8")) if (root_dir / "atlas_meta.json").is_file() else {}
    atoms = _read_tsv(root_dir / "atoms.tsv")
    run_genomes = sorted({r["genome"] for r in atoms})
    if panel_leaves is not None:
        panel_set = set(panel_leaves)
        if unknown := sorted(panel_set - set(run_genomes)):
            raise ValueError(f"panel leaves absent from run {root_dir}: {unknown} (run genomes: {run_genomes})")
        atoms = [r for r in atoms if r["genome"] in panel_set]

    resolved_tree = tree_newick or manifest.get("parameters", {}).get("tree_newick")
    if not resolved_tree and atlas_meta.get("tree_path") and Path(atlas_meta["tree_path"]).is_file():
        resolved_tree = Path(atlas_meta["tree_path"]).read_text(encoding="utf-8").strip()
    if not resolved_tree:
        raise ValueError(f"species tree Newick required (not found in {root_dir} or arguments)")
    tree_root = TreeNode.from_newick(resolved_tree).ensure_node_names()
    resolved_tree = tree_root.write_newick()
    if panel_leaves is not None:
        t_leaves = {n.name for n in tree_root.traverse("preorder") if n.is_leaf()}
        if t_leaves != set(panel_leaves):
            raise ValueError(f"panel tree leaves must equal panel_leaves: tree-only={sorted(t_leaves - set(panel_leaves))} leaves-only={sorted(set(panel_leaves) - t_leaves)}")

    resolved_ploidy = Path(ploidy_path) if ploidy_path else (Path(atlas_meta["ploidy_path"]) if atlas_meta.get("ploidy_path") and Path(atlas_meta["ploidy_path"]).is_file() else None)
    ploidy_model = load_ploidy_annotations(resolved_ploidy) if resolved_ploidy else None
    ploidy_scope_note = None
    if panel_leaves is not None:
        resolved_ploidy, ploidy_model, ploidy_scope_note = _scope_panel_ploidy(resolved_ploidy, ploidy_model, tree_root.name)

    cond = condense_contiguous_blocks(
        atoms,
        tree_root,
        ploidy_model,
        root_dir,
        config=cfg,
        ref_scope_genomes=_ref_scope_genomes,
    )
    basal_out = cond["basal_outgroups"]
    panel_genomes = {r["genome"] for r in atoms}
    leaf_names = {n.name for n in tree_root.traverse("preorder") if n.is_leaf()}
    _, _, poly_leaves = _resolved_leaf_ploidy(
        tree_root, ploidy_model, leaf_names, set(basal_out)
    )
    effective_poly_leaves = poly_leaves | (set(cond.get("empirical_polyploid_genomes", ())) & leaf_names)
    stem_sisters = _stem_outgroup_sisters(
        tree_root, panel_genomes, explicit_outgroups=cfg.outgroups
    )
    diploid_stem_sisters = {
        og: (seeds - effective_poly_leaves) or seeds
        for og, seeds in stem_sisters.items()
    }
    resolved_bed_dirs = (
        resolve_panel_bed_dirs(
            root_dir, manifest, atlas_meta, explicit_bed_dir=bed_dir
        )
        if (spanning_coll_dir is not None or evidence_dir is not None)
        else []
    )

    spanning_audit: dict = {"status": "disabled", "corroborated_pairs": []}
    corrob_directed: set[DirectedAdjacency] = set()
    corrob_leaf_joins: dict[str, set[DirectedAdjacency]] = defaultdict(set)
    corrob_outgroup_joins: dict[str, set[DirectedAdjacency]] = defaultdict(set)
    if spanning_coll_dir is not None and diploid_stem_sisters:
        valid_by_loc = {loc: {b for b, _ in items} for loc, items in cond["leaf_order_by_loc"].items()}
        block_ori_by_loc = {loc: {b: o for b, o in items} for loc, items in cond["leaf_order_by_loc"].items()}
        obs_pairs: set[frozenset[str]] = set()
        for g, adjs in cond["leaf_dir_adjs"].items():
            if g in basal_out or g in effective_poly_leaves:
                continue
            for (b1, _), (b2, _) in adjs:
                if b1 != b2:
                    obs_pairs.add(frozenset((b1, b2)))
        _, spanning_audit = _spanning_outgroup_corroboration(
            Path(spanning_coll_dir), atoms, cond["fam_to_blk"], valid_by_loc,
            obs_pairs, set(diploid_stem_sisters),
            block_ori_by_loc=block_ori_by_loc,
            seed_genomes_by_outgroup=diploid_stem_sisters,
            bed_dirs=resolved_bed_dirs,
        )
        # Positive-only arbitration: inject each outgroup's own verified directed spanning hits
        # strictly onto free, non-competing leaf extremities (physical leaf adjacencies outrank).
        span_inj_totals = Counter()
        consec_pairs_by_genome: dict[str, set[frozenset[str]]] = defaultdict(set)
        for (lg, _), runs_here in cond["leaf_runs_by_loc"].items():
            for r1, r2 in zip(runs_here, runs_here[1:]):
                if r1["block_id"] != r2["block_id"]:
                    consec_pairs_by_genome[lg].add(frozenset((r1["block_id"], r2["block_id"])))
        for og, raw_das in spanning_audit.get("corroborated_directed_by_outgroup", {}).items():
            og_adjs = cond["leaf_dir_adjs"].setdefault(og, set())
            cands = [
                canonical_directed_adjacency(
                    (raw_da[0][0], raw_da[0][1]), (raw_da[1][0], raw_da[1][1])
                )
                for raw_da in raw_das
            ]
            # Node-relative outgroup evidence remains available to ancestral
            # tie-breaks when occupied leaf extremities veto graph injection.
            # When both blocks actually appear as consecutive physical runs on a
            # chromosome in `og` (e.g. an intra-block insertion split one block
            # into two runs and trunk collapsing hid their direct physical junction),
            # also record per-leaf corroboration so Sankoff treats `og` as unknown
            # rather than falsely absent, without letting distant/paralog hits
            # inject conflicts at internal nodes.
            corrob_directed.update(cands)
            corrob_outgroup_joins[og].update(cands)
            og_consec = consec_pairs_by_genome.get(og, set())
            for da in cands:
                if frozenset((da[0][0], da[1][0])) in og_consec:
                    corrob_leaf_joins[og].add(da)
            injected_og, inj_stats = _inject_free_leaf_adjacencies(
                og_adjs,
                cands,
                is_polyploid=og in effective_poly_leaves,
                copy_caps=cond["leaf_counts"].get(og),
            )
            og_mults = cond["leaf_dir_adj_mults"].setdefault(og, {})
            for da in injected_og:
                og_mults[da] = max(1, og_mults.get(da, 0))
            span_inj_totals.update(inj_stats)
        spanning_audit.update({
            "n_injected_outgroup_joins": span_inj_totals["n_injected"],
            "n_skipped_occupied_extremity": span_inj_totals["n_skipped_occupied_extremity"],
            "n_skipped_competing_injection": span_inj_totals["n_skipped_competing_injection"],
            "n_skipped_cycle": span_inj_totals["n_skipped_cycle"],
        })

    recovery_audit: dict = {
        "status": "disabled",
        "scope": "node_relative_raw_adjacency",
        "min_genes_per_side": 10,
        "require_phase_adjacency": True,
        "corroborated_pairs": [],
    }
    if cfg.outgroup_recovery and spanning_coll_dir is not None and stem_sisters:
        recovery_orders = cond["leaf_recovery_order_by_loc"]
        recovery_valid = {
            loc: {block for block, _ in items} for loc, items in recovery_orders.items()
        }
        recovery_ori = {
            loc: {block: orientation for block, orientation in items}
            for loc, items in recovery_orders.items()
        }
        recovery_pairs = {
            frozenset((left[0], right[0]))
            for items in recovery_orders.values()
            for left, right in zip(items, items[1:])
            if left[0] != right[0]
        }
        _, recovery_audit = _spanning_outgroup_corroboration(
            Path(spanning_coll_dir), atoms, cond["fam_to_blk"], recovery_valid,
            recovery_pairs, set(stem_sisters),
            flank_genes=50, min_genes_per_side=10,
            block_ori_by_loc=recovery_ori,
            seed_genomes_by_outgroup=stem_sisters,
            require_phase_adjacency=True,
            bed_dirs=resolved_bed_dirs,
        )
        recovery_audit.update({
            "scope": "node_relative_raw_adjacency",
            "n_candidate_pairs": len(recovery_pairs),
            "unmatched_status": "unknown",
        })
        accepted_by_outgroup = {
            og: {
                canonical_directed_adjacency(
                    (raw_da[0][0], raw_da[0][1]), (raw_da[1][0], raw_da[1][1])
                )
                for raw_da in raw_das
            }
            for og, raw_das in recovery_audit.get("corroborated_directed_by_outgroup", {}).items()
        }
        seed_evidence = set()
        for hit in recovery_audit.get("hits", []):
            raw_da = hit.get("directed_join")
            if raw_da is None:
                continue
            da = canonical_directed_adjacency(
                (raw_da[0][0], raw_da[0][1]), (raw_da[1][0], raw_da[1][1])
            )
            if da not in accepted_by_outgroup.get(hit["outgroup"], set()):
                continue
            seed_evidence.add((hit["outgroup"], hit["seed_genome"], da))
        corroborated_seed_joins = {(seed, da) for _, seed, da in seed_evidence}
        clade_of = _ref_clade_map(tree_root, cond["ref_genomes"])
        clades_by_da = defaultdict(set)
        for _, seed, da in seed_evidence:
            clades_by_da[da].add(clade_of.get(seed, seed))
        active_fams = {b for fs in cond["leaf_fams"].values() for b in fs}
        seed_cands_by_genome: dict[str, list[DirectedAdjacency]] = defaultdict(list)
        for og, seed, da in sorted(seed_evidence):
            if len(clades_by_da[da]) < 2:
                continue
            if da[0][0] not in active_fams or da[1][0] not in active_fams:
                continue
            seed_cands_by_genome[seed].append(da)
        recovered_seed_joins = set()
        seed_inj_totals = Counter()
        for seed, cands in sorted(seed_cands_by_genome.items()):
            seed_adjs = cond["leaf_dir_adjs"].setdefault(seed, set())
            injected, inj_stats = _inject_free_leaf_adjacencies(
                seed_adjs,
                cands,
                is_polyploid=seed in effective_poly_leaves,
                copy_caps=cond["leaf_counts"].get(seed),
            )
            seed_inj_totals.update(inj_stats)
            seed_mults = cond["leaf_dir_adj_mults"].setdefault(seed, {})
            for da in injected:
                seed_mults[da] = max(1, seed_mults.get(da, 0))
                recovered_seed_joins.add((seed, da))
        recovered_outgroup_joins = set()
        corroborated_outgroup_joins = set()
        og_inj_totals = Counter()
        for og, raw_das in recovery_audit.get("corroborated_directed_by_outgroup", {}).items():
            og_adjs = cond["leaf_dir_adjs"].setdefault(og, set())
            cands = [
                da
                for raw_da in raw_das
                for da in (
                    canonical_directed_adjacency(
                        (raw_da[0][0], raw_da[0][1]), (raw_da[1][0], raw_da[1][1])
                    ),
                )
                if da[0][0] in active_fams and da[1][0] in active_fams
            ]
            for da in cands:
                corroborated_outgroup_joins.add((og, da))
                corrob_directed.add(da)
                corrob_outgroup_joins[og].add(da)
            injected, inj_stats = _inject_free_leaf_adjacencies(
                og_adjs,
                cands,
                is_polyploid=og in effective_poly_leaves,
                copy_caps=cond["leaf_counts"].get(og),
            )
            og_inj_totals.update(inj_stats)
            og_mults = cond["leaf_dir_adj_mults"].setdefault(og, {})
            for da in injected:
                og_mults[da] = max(1, og_mults.get(da, 0))
                recovered_outgroup_joins.add((og, da))
        recovery_audit.update({
            "n_corroborated_seed_joins": len(corroborated_seed_joins),
            "n_corroborated_outgroup_joins": len(corroborated_outgroup_joins),
            "min_recovery_seed_clades": 2,
            "n_seed_evidence_below_clade_gate": sum(
                len(clades_by_da[da]) < 2 for _, _, da in seed_evidence
            ),
            "n_recovered_seed_joins": len(recovered_seed_joins),
            "n_recovered_outgroup_joins": len(recovered_outgroup_joins),
            "n_skipped_occupied_extremity": (
                seed_inj_totals["n_skipped_occupied_extremity"]
                + og_inj_totals["n_skipped_occupied_extremity"]
            ),
            "n_skipped_competing_injection": (
                seed_inj_totals["n_skipped_competing_injection"]
                + og_inj_totals["n_skipped_competing_injection"]
            ),
            "n_skipped_cycle": (
                seed_inj_totals["n_skipped_cycle"] + og_inj_totals["n_skipped_cycle"]
            ),
            "recovered_seed_genomes": sorted({genome for genome, _ in recovered_seed_joins}),
            "recovered_outgroups": sorted({genome for genome, _ in recovered_outgroup_joins}),
        })
    elif cfg.outgroup_recovery:
        recovery_audit["status"] = "no_outgroup_coll"

    pos_only_leaves = sorted(
        set(basal_out)
        | poly_leaves
        | (set(cond.get("empirical_polyploid_genomes", ())) & leaf_names)
        | (set(cond.get("extreme_scaffold_genomes", ())) & leaf_names)
    )
    scaf_set = set(cond.get("scaffold_genomes", ()))
    ext_scaf_set = set(cond.get("extreme_scaffold_genomes", ()))
    leaf_weights = (
        {
            g: (0.10 if g in ext_scaf_set else 0.25 if g in scaf_set else 1.0)
            for g in sorted(leaf_names)
        }
        if scaf_set
        else None
    )

    bed_dirs = resolved_bed_dirs if evidence_dir is not None else []
    seq_ev = _load_contiguous_sequence_evidence(
        Path(evidence_dir) if evidence_dir is not None else None,
        bed_dirs,
        sorted(leaf_names),
        cond["leaf_runs_by_loc"],
        cond["leaf_order_by_loc"],
        intra_clsb_splits=cond.get("intra_clsb_splits") or None,
        permutation_seed=cfg.evidence_permutation_seed,
    )
    ev_loaded = bool(seq_ev.get("loaded"))
    derived_eej_tiebreaks = (
        seq_ev.get("certified_derived_eej_joins")
        if (ev_loaded and cfg.sequence_evidence_tiebreak)
        else None
    )

    nodes_result: NodesResult = reconstruct_directed_nodes(
        resolved_tree,
        leaf_directed_adjacencies=cond["leaf_dir_adjs"],
        leaf_families=cond["leaf_fams"],
        unknown_leaf_families=cond["unknown_leaf_fams"],
        leaf_copy_counts=cond["leaf_counts"],
        leaf_directed_multiplicities=cond.get("leaf_dir_adj_mults"),
        wgd_annotations=ploidy_model,
        corroborated_directed=corrob_directed or None,
        corroborated_leaf_joins=corrob_leaf_joins or None,
        corroborated_outgroup_joins=corrob_outgroup_joins or None,
        dollo_tiebreak=True,
        coupled_rct_tiebreak=True,
        positive_only_leaves=pos_only_leaves or None,
        censored_leaf_extremities=cond.get("censored_leaf_extremities") or None,
        leaf_weights=leaf_weights,
        derived_eej_joins=derived_eej_tiebreaks or None,
    )
    subgenome_phasing = phase_polyploid_subgenomes(
        root_dir,
        atoms,
        cond,
        tree_root,
        ploidy_model,
        nodes_result,
    )

    blocks: list[ContiguousBlock] = cond["blocks"]
    blk_by_id: dict[str, ContiguousBlock] = cond["blk_by_id"]
    msu_signature = {b.block_id: dict(b.signature) for b in blocks}
    leaf_comp_by_genome: dict[str, dict[str, list[str]]] = defaultdict(dict)
    for (g, c), oriented in cond["leaf_order_by_loc"].items():
        leaf_comp_by_genome[g][c] = [b for b, _ in oriented]

    frame_node, frame_label, primary_map = _select_color_frame(
        tree_root, nodes_result, leaf_comp_by_genome, color_frame,
        msu_signatures=msu_signature, excluded_leaves=set(basal_out),
    )
    primary_keys = sorted(set(primary_map.values()), key=_natural_key)
    primary_pal = _assign_palette(primary_keys)
    color_frames = {"primary": dict(primary_map), "msu": {b.block_id: b.block_id for b in blocks}}
    color_frame_palettes = {"primary": dict(primary_pal), "msu": _assign_palette([b.block_id for b in blocks])}

    msu_records = [
        {
            "msu_id": b.block_id,
            "color_key": primary_map.get(b.block_id, "unknown"),
            "n_families": len(b.atom_ids),
            "ref_columns": int(round(b.ref_columns * max(1, len(b.signature)))),
            "median_gene_span": b.median_gene_span,
            "signature": dict(b.signature),
            "canonical_ref": b.canonical_ref,
            "ancestor_order_ref": b.canonical_ref,
            "atom_ids": list(b.atom_ids),
            "atom_orientations": {
                a: b.atom_orientations.get(a, "unknown") for a in b.atom_ids
            },
            "evidence_class": b.evidence_class,
            "n_ref_genomes": b.n_ref_genomes,
            "n_ref_clades": b.n_ref_clades,
        }
        for b in blocks
    ]
    local_order_audit = apply_local_order_refinement(
        msu_records,
        atoms,
        list(cond["ref_genomes"]),
        tree_root=tree_root,
        polyploid_genomes=(
            set(cond.get("declared_polyploid_genomes", ()))
            | set(cond.get("empirical_polyploid_genomes", ()))
        ),
        scaffold_genomes=set(cond.get("scaffold_genomes", ())),
        basal_outgroups=set(basal_out),
        noisy_genomes=(
            set(cond.get("noisy_downweighted_genomes", ()))
            | set(cond.get("noisy_genome_audit", {}).get("flagged_noisy_genomes", ()))
        ),
        strategy=cfg.block_atom_order,
    )

    # Build KaryotypeNodes for both internal nodes and leaves
    parent_of: dict[str, str | None] = {tree_root.name: None}
    for n in tree_root.traverse("preorder"):
        for ch in n.children:
            parent_of[ch.name] = n.name

    amb_by_branch: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for item in nodes_result.ambiguous_branches:
        amb_by_branch[(item["parent"], item["child"])].append(item)

    def n_ambiguous(nid: str) -> int:
        incoming = amb_by_branch.get((parent_of[nid] or "", nid), [])
        return len(incoming) + len(nodes_result.nodes[nid].adjacency_conflicts)

    compatible_ev_genomes = (
        set(seq_ev.get("compatible_genomes", ())) if ev_loaded else set()
    )
    conserved_telo_exts: set[tuple[str, str]] = (
        seq_ev.get("conserved_telo_extremities", set()) if ev_loaded else set()
    )
    conserved_telo_msus: set[str] = (
        seq_ev.get("conserved_telo_msus", set()) if ev_loaded else set()
    )

    karyo_nodes: dict[str, KaryotypeNode] = {}
    for n in tree_root.traverse("preorder"):
        nid = n.name
        st = nodes_result.nodes[nid]
        if n.is_leaf():
            cviews: list[ChromosomeView] = []
            sp_compat = ev_loaded and nid in compatible_ev_genomes
            n_mono = 0
            n_acen = 0
            n_telo = 0
            for (g, c), runs in sorted(cond["leaf_runs_by_loc"].items()):
                if g != nid:
                    continue
                chr_ph = subgenome_phasing.chrom_calls.get((g, c))
                cblocks = []
                for r_idx, r in enumerate(runs):
                    blk_ph = subgenome_phasing.block_calls.get((g, c, r_idx))
                    cblocks.append(
                        ChromosomeBlock(
                            msu_id=r["block_id"],
                            color_key=primary_map.get(r["block_id"], "unknown"),
                            start=r["start"],
                            end=r["end"],
                            n_columns=r["n_columns"],
                            copy_slot_id=(blk_ph.copy_slot_id if blk_ph is not None else "unknown"),
                            parent_genome=(blk_ph.parent_genome if blk_ph is not None else "unknown"),
                            status="present",
                            unknown_reason="not_applicable",
                            orientation=r.get("orientation", "unknown"),
                            copy_id=(blk_ph.copy_id if blk_ph is not None else "unknown"),
                            copy_phasing_mode=(
                                blk_ph.phasing_mode if blk_ph is not None else "not_applicable"
                            ),
                            copy_confidence=(blk_ph.confidence if blk_ph is not None else None),
                        )
                    )
                msu_order = [b for b, _ in cond["leaf_order_by_loc"][(g, c)]]
                tl, tr, cstat, cmsus, nloci = "unknown", "unknown", "unknown", [], None
                if sp_compat:
                    qc_row = seq_ev["leaf_qc"].get((g, c), {})
                    tl = qc_row.get("telomere_left", "unknown")
                    tr = qc_row.get("telomere_right", "unknown")
                    ncen = int(seq_ev["leaf_cen_counts"].get((g, c), 0))
                    cmsus = list(seq_ev["leaf_cen_blocks"].get((g, c), ()))
                    cstat = (
                        "monocentric"
                        if ncen == 1
                        else ("dicentric_candidate" if ncen > 1 else "unknown")
                    )
                    nloci = ncen
                    if cstat == "monocentric":
                        n_mono += 1
                    elif cstat == "acentric_fragment":
                        n_acen += 1
                    n_telo += (1 if tl == "present" else 0) + (1 if tr == "present" else 0)
                cviews.append(
                    ChromosomeView(
                        chr_id=c,
                        blocks=cblocks,
                        total_span=cond["locus_max_order"].get((g, c), max(r["end"] for r in runs)),
                        msu_order=msu_order,
                        copy_slot_id=(chr_ph.copy_slot_id if chr_ph is not None else "unknown"),
                        parent_genome=(chr_ph.parent_genome if chr_ph is not None else "unknown"),
                        role="extant",
                        centromere_status=cstat,
                        centromere_msus=cmsus,
                        n_centromere_loci=nloci,
                        telomere_left=tl,
                        telomere_right=tr,
                        copy_id=(chr_ph.copy_id if chr_ph is not None else "unknown"),
                        copy_phasing_mode=(
                            chr_ph.phasing_mode if chr_ph is not None else "not_applicable"
                        ),
                        copy_confidence=(chr_ph.confidence if chr_ph is not None else None),
                    )
                )
            karyo_nodes[nid] = KaryotypeNode(
                node_id=nid,
                label=nid,
                kind="leaf",
                chromosomes=cviews,
                multiplicity=st.multiplicity,
                parent=parent_of[nid],
                phase="observed",
                ordering_status="observed",
                n_msus=len({b.msu_id for cv in cviews for b in cv.blocks}),
                n_adjacencies=len(st.adjacencies),
                n_ambiguous=n_ambiguous(nid),
                n_adjacency_conflicts=len(st.adjacency_conflicts),
                n_monocentric=n_mono if sp_compat else None,
                n_acentric_fragments=n_acen if sp_compat else None,
                n_telomere_capped_ends=n_telo if sp_compat else None,
            )
        else:
            cviews = []
            orient_list = st.oriented_chromosomes
            n_mono = 0
            n_acen = 0
            n_telo = 0
            for idx, ch in enumerate(st.chromosomes, start=1):
                cursor = 1
                cblocks = []
                ch_orient = (
                    orient_list[idx - 1]
                    if idx - 1 < len(orient_list) and len(orient_list[idx - 1]) == len(ch)
                    else [(bid, "unknown") for bid in ch]
                )
                for bid, ori in ch_orient:
                    span = blk_by_id[bid].median_gene_span if bid in blk_by_id else 100
                    cblocks.append(
                        ChromosomeBlock(
                            msu_id=bid,
                            color_key=primary_map.get(bid, "unknown"),
                            start=cursor,
                            end=cursor + span - 1,
                            n_columns=span,
                            status="present",
                            unknown_reason="not_applicable",
                            orientation=ori,
                        )
                    )
                    cursor += span
                tl, tr, cstat, cmsus, nloci = "unknown", "unknown", "unknown", [], None
                if ev_loaded and ch_orient:
                    b0, o0 = ch_orient[0]
                    bk, ok_ori = ch_orient[-1]
                    if o0 in ("+", "-"):
                        tl = (
                            "present"
                            if (b0, "h" if o0 == "+" else "t") in conserved_telo_exts
                            else "unknown"
                        )
                    else:
                        tl = "present" if b0 in conserved_telo_msus else "unknown"
                    if ok_ori in ("+", "-"):
                        tr = (
                            "present"
                            if (bk, "t" if ok_ori == "+" else "h") in conserved_telo_exts
                            else "unknown"
                        )
                    else:
                        tr = "present" if bk in conserved_telo_msus else "unknown"
                    cstat, cmsus, nloci = ancestral_centromere_status(
                        list(ch), seq_ev, telomere_left=tl, telomere_right=tr
                    )
                    if cstat == "monocentric":
                        n_mono += 1
                    elif cstat == "acentric_fragment":
                        n_acen += 1
                    n_telo += (1 if tl == "present" else 0) + (1 if tr == "present" else 0)
                cviews.append(
                    ChromosomeView(
                        chr_id=f"{nid}_C{idx:02d}",
                        blocks=cblocks,
                        total_span=max(1, cursor - 1),
                        msu_order=list(ch),
                        role="ancestral",
                        centromere_status=cstat,
                        centromere_msus=cmsus,
                        n_centromere_loci=nloci,
                        telomere_left=tl,
                        telomere_right=tr,
                    )
                )
            karyo_nodes[nid] = KaryotypeNode(
                node_id=nid,
                label=nid,
                kind="root" if nid == tree_root.name else "internal",
                chromosomes=cviews,
                multiplicity=st.multiplicity,
                parent=parent_of[nid],
                phase="ancestral",
                ordering_status="ambiguous" if n_ambiguous(nid) else "reconstructed",
                n_msus=len({b.msu_id for cv in cviews for b in cv.blocks}),
                n_adjacencies=len(st.adjacencies),
                n_ambiguous=n_ambiguous(nid),
                n_adjacency_conflicts=len(st.adjacency_conflicts),
                n_monocentric=n_mono if ev_loaded else None,
                n_acentric_fragments=n_acen if ev_loaded else None,
                n_telomere_capped_ends=n_telo if ev_loaded else None,
            )

    node_msu_lists = {nid: [c.msu_order for c in kn.chromosomes] for nid, kn in karyo_nodes.items()}
    branches = build_branch_trajectories(
        tree_root, nodes_result, karyo_nodes, node_msu_lists,
        {b.block_id: b.median_gene_span for b in blocks},
        primary_map, amb_by_branch, seq_ev,
        include_intermediates=include_intermediates,
        satellite_micro_inversions=cond.get("satellite_micro_inversions") or None,
        scaffold_genomes=(
            set(cond.get("scaffold_genomes", ()))
            | set(cond.get("noisy_downweighted_genomes", ()))
        ),
        intra_clsb_splits=cond.get("intra_clsb_splits") or None,
    )
    seq_ev_summary = None
    if ev_loaded:
        all_ce = [ce for br in branches for ce in br.coupled_events]
        ncf_ces = [ce for ce in all_ce if ce.get("kind") == "ncf"]
        eej_ces = [ce for ce in all_ce if ce.get("kind") in ("eej", "fusion")]
        fis_ces = [
            ce
            for ce in all_ce
            if ce.get("kind") in ("fission", "fission_intra_block")
        ]
        rct_ces = [ce for ce in all_ce if ce.get("kind") == "rct"]
        seq_ev_summary = {
            "evidence_dir": seq_ev["evidence_dir"],
            "compatible_genomes": list(seq_ev["compatible_genomes"]),
            "skipped_genomes": dict(seq_ev["skipped_genomes"]),
            "cen_informative_genomes": list(seq_ev.get("cen_informative_genomes", [])),
            "conserved_centromere_msus": sorted(seq_ev["conserved_cen_msus"]),
            "conserved_telomere_msus": sorted(seq_ev["conserved_telo_msus"]),
            "conserved_telomere_extremities": sorted(
                f"{b}:{s}" for b, s in seq_ev.get("conserved_telo_extremities", set())
            ),
            "total_n_gaps": seq_ev["total_n_gaps"],
            "fusions_total": sum(b.n_fusions for b in branches),
            "fusions_its_corroborated": sum(
                ev["kind"] == "fusion"
                and ev.get("evidence", {}).get("its_scar") == "present"
                for b in branches
                for ev in b.events
            ),
            "fusions_centromere_corroborated": sum(
                ev["kind"] == "fusion"
                and ev.get("evidence", {}).get("centromere_proximity") == "present"
                for b in branches
                for ev in b.events
            ),
            "ncf_total": len(ncf_ces),
            "ncf_donor_centromere_supported": sum(
                ce.get("evidence", {}).get("donor_centromere") == "present"
                for ce in ncf_ces
            ),
            "ncf_its_supported": sum(
                ce.get("evidence", {}).get("its_scar") == "present"
                for ce in ncf_ces
            ),
            "eej_total": len(eej_ces),
            "eej_its_supported": sum(
                ce.get("evidence", {}).get("its_scar") == "present"
                for ce in eej_ces
            ),
            "eej_head_to_head_its_supported": sum(
                bool(ce.get("evidence", {}).get("its_head_to_head"))
                for ce in eej_ces
            ),
            "eej_telomere_ends_supported": sum(
                ce.get("evidence", {}).get("telomere_ends_consumed") == "present"
                for ce in eej_ces
            ),
            "fissions_total": len(fis_ces),
            "fissions_centric_supported": sum(
                ce.get("evidence", {}).get("centromere_proximity") == "present"
                for ce in fis_ces
            ),
            "fissions_telomere_healed": sum(
                ce.get("evidence", {}).get("telomere_healing") == "present"
                for ce in fis_ces
            ),
            "rct_total": len(rct_ces),
            "rct_centric_supported": sum(
                ce.get("evidence", {}).get("centromere_proximity") == "present"
                for ce in rct_ces
            ),
            "certified_derived_eej_joins": [
                f"{da[0][0]}:{da[0][1]}~{da[1][0]}:{da[1][1]}"
                for da in seq_ev.get("certified_derived_eej_joins", ())
            ],
            "background_null": seq_ev.get("background_null"),
            "sequence_evidence_tiebreak_enabled": bool(cfg.sequence_evidence_tiebreak),
        }
    meta = {
        "route": "contiguous",
        "skeleton_mode": "contiguous",
        "skeleton": None,
        "adjacency_mode": "directed",
        "panel_leaves": sorted(set(panel_leaves)) if panel_leaves is not None else None,
        "ploidy_scope": ploidy_scope_note,
        "config": asdict(cfg),
        "split_audit": cond["split_audit"],
        "clsb_audit": cond["clsb_audit"],
        "atom_retention": cond["atom_retention"],
        "leaf_projection_audit": cond["leaf_projection_audit"],
        "leaf_satellite_segments": cond.get("leaf_satellite_segments", {}),
        "satellite_micro_inversions": cond.get("satellite_micro_inversions", {}),
        "ref_genomes": cond["ref_genomes"],
        "basal_outgroups": basal_out,
        "ref_genome_selection": {
            "reason": cond["ref_reason"],
            "ref_genomes": cond["ref_genomes"],
            "basal_outgroups": basal_out,
            "tree_basal_outgroups": cond.get("tree_basal_outgroups", basal_out),
            "outgroup_mode": cond.get("outgroup_mode", "auto"),
            "declared_polyploid_genomes": cond.get("declared_polyploid_genomes", []),
            "declared_cumulative_copies": cond.get("declared_cumulative_copies", {}),
            "scaffold_genomes": cond.get("scaffold_genomes", []),
            "empirical_scaffold_genomes": cond.get("empirical_scaffold_genomes", []),
            "extreme_scaffold_genomes": cond.get("extreme_scaffold_genomes", []),
            "noisy_downweighted_genomes": cond.get("noisy_downweighted_genomes", []),
            "scaffold_detection_audit": cond.get("scaffold_detection_audit", {}),
            "noisy_genome_audit": cond.get("noisy_genome_audit", {}),
        },
        "assembly_qc_warnings": list(
            cond.get("noisy_genome_audit", {}).get("warnings", [])
        ),
        "n_msus": len(blocks),
        "n_atom_families": cond["atom_retention"]["n_atoms"],
        "n_mapped_families": len(cond["fam_to_blk"]),
        "ks_status": manifest.get("parameters", {}).get("ks_status", "unknown"),
        "tree_status": atlas_meta.get("tree_status", "loaded"),
        "ploidy_status": atlas_meta.get(
            "ploidy_status", "loaded" if resolved_ploidy else "unknown"
        ),
        "coupled_rct_resolutions": list(nodes_result.coupled_rct_resolutions),
        "sequence_evidence_input": "loaded" if ev_loaded else "unknown",
        "assembly_gap_input": "loaded" if ev_loaded else "unknown",
        "centromere_evidence": "loaded" if ev_loaded else "unknown",
        "sequence_evidence_summary": seq_ev_summary,
        "signed_outgroup_corroboration": {"enabled": cfg.signed_outgroup_corroboration, "available": cond["signed_ext_available"], "outgroups": basal_out},
        "adjacency_graph": {
            "event_source": "accepted_directed_adjacencies",
            "nodes": {
                nid: {
                    "n_proposed": len(st.proposed_directed_adjacencies),
                    "n_accepted": len(st.directed_adjacencies),
                    "n_conflicts": len(st.adjacency_conflicts),
                }
                for nid, st in sorted(nodes_result.nodes.items())
            },
            "conflicts": list(nodes_result.adjacency_conflicts),
        },
        "spanning_arbitration": spanning_audit,
        "outgroup_recovery": recovery_audit,
        "subgenome_phasing": subgenome_phasing.to_dict(),
        "local_order_audit": local_order_audit,
    }
    if _target_node_label is not None:
        meta["node_scoped_target"] = _target_node_label
        meta["node_scoped_ref_scope"] = sorted(_ref_scope_genomes or ())
    if cfg.refine_nodes and _ref_scope_genomes is None:
        node_by_name = {n.name: n for n in tree_root.traverse("preorder")}
        refinements: dict[str, dict] = {}
        for target_nid in cfg.refine_nodes:
            if target_nid not in node_by_name:
                raise ValueError(
                    f"refine_nodes target {target_nid!r} not found in species tree "
                    f"(available: {sorted(node_by_name)})"
                )
            sub_res = reconstruct_node_scoped_karyotype(
                root_dir,
                target_nid,
                tree_newick=resolved_tree,
                ploidy_path=resolved_ploidy,
                evidence_dir=evidence_dir,
                bed_dir=bed_dir,
                config=cfg,
                spanning_coll_dir=spanning_coll_dir,
                panel_leaves=panel_leaves,
                color_frame=target_nid if color_frame == "auto" else color_frame,
                include_intermediates=False,
            )
            st_sub = sub_res.nodes_result.nodes[target_nid]
            kn_sub = sub_res.nodes[target_nid]
            refinements[target_nid] = {
                "status": "refined",
                "node_id": target_nid,
                "ref_genomes": list(sub_res.meta["ref_genomes"]),
                "ref_scope": list(sub_res.meta.get("node_scoped_ref_scope", [])),
                "basal_outgroups": list(sub_res.meta.get("basal_outgroups", [])),
                "n_blocks": len(sub_res.msus),
                "n_chromosomes": len(st_sub.chromosomes),
                "chromosomes": [list(ch) for ch in st_sub.chromosomes],
                "oriented_chromosomes": [
                    [[b, o] for b, o in ch] for ch in st_sub.oriented_chromosomes
                ],
                "n_adjacencies": len(st_sub.adjacencies),
                "n_ambiguous": kn_sub.n_ambiguous,
                "n_adjacency_conflicts": len(st_sub.adjacency_conflicts),
            }
        meta["node_scoped_refinements"] = refinements
    upstream_run_id = str(manifest.get("run_id", ""))
    ploidy_sha = None
    if resolved_ploidy is not None and Path(resolved_ploidy).is_file():
        ploidy_sha = sha256_file(resolved_ploidy)
    known_hashes = _known_input_hashes(root_dir, manifest)
    spanning_provenance = _input_tree_provenance(spanning_coll_dir, known_hashes)
    evidence_provenance = _input_tree_provenance(evidence_dir, known_hashes)
    bed_provenance = sorted(
        (
            record
            for directory in bed_dirs
            if (record := _input_tree_provenance(directory, known_hashes)) is not None
        ),
        key=lambda record: (record.get("sha256", ""), record["n_files"]),
    )
    input_provenance = {
        "ploidy_sha256": ploidy_sha,
        "spanning": spanning_provenance,
        "evidence": evidence_provenance,
        "beds": bed_provenance,
    }
    contiguous_id_payload = {
        "stage": "contiguous_karyotype",
        "upstream_run_id": upstream_run_id,
        "tree_newick": resolved_tree,
        "config": asdict(cfg),
        "input_provenance": input_provenance,
        "panel_leaves": sorted(str(g) for g in panel_leaves) if panel_leaves is not None else None,
        "color_frame": color_frame,
        "include_intermediates": bool(include_intermediates),
        "ref_scope_genomes": (
            sorted(str(g) for g in _ref_scope_genomes)
            if _ref_scope_genomes is not None
            else None
        ),
        "target_node_label": _target_node_label,
    }
    contiguous_run_id = hashlib.sha256(
        json.dumps(contiguous_id_payload, sort_keys=True, separators=(",", ":"), default=str).encode("utf-8")
    ).hexdigest()[:16]
    meta["upstream_run_id"] = upstream_run_id
    meta["input_provenance"] = input_provenance
    return MultigenomeKaryotypeResult(
        atlas_meta.get("dataset", root_dir.name), contiguous_run_id, tree_root.name,
        resolved_tree, frame_node, frame_label, primary_keys, primary_pal,
        color_frames, color_frame_palettes, msu_records, karyo_nodes, branches, nodes_result, meta,
    )


def reconstruct_node_scoped_karyotype(
    run_dir: str | Path,
    target_node: str,
    *,
    tree_newick: str | None = None,
    ploidy_path: str | Path | None = None,
    evidence_dir: str | Path | None = None,
    bed_dir: str | Path | Iterable[str | Path] | None = None,
    config: KaryotypeConfig | None = None,
    spanning_coll_dir: str | Path | None = None,
    panel_leaves: list[str] | None = None,
    color_frame: str = "auto",
    include_intermediates: bool = True,
) -> MultigenomeKaryotypeResult:
    """Reconstruct a deep or clade-specific ancestral node with node-scoped macroblock refinement.

    Includes all non-polyploid, non-scaffold descendant leaves of ``target_node``
    in the macro-block reference alphabet (releasing basal-outgroup exclusion
    for lineages below ``target_node``) while keeping lineages outside
    ``target_node`` as positive-only spanning arbitrators.
    """
    root_dir = Path(run_dir)
    manifest = json.loads((root_dir / "run_manifest.json").read_text(encoding="utf-8"))
    atlas_meta = (
        json.loads((root_dir / "atlas_meta.json").read_text(encoding="utf-8"))
        if (root_dir / "atlas_meta.json").is_file()
        else {}
    )
    resolved_tree = tree_newick or manifest.get("parameters", {}).get("tree_newick")
    if not resolved_tree and atlas_meta.get("tree_path") and Path(atlas_meta["tree_path"]).is_file():
        resolved_tree = Path(atlas_meta["tree_path"]).read_text(encoding="utf-8").strip()
    if not resolved_tree:
        raise ValueError(f"species tree Newick required (not found in {root_dir} or arguments)")
    tree_root = TreeNode.from_newick(resolved_tree).ensure_node_names()
    node_by_name = {n.name: n for n in tree_root.traverse("preorder")}
    if target_node not in node_by_name:
        raise ValueError(
            f"target_node {target_node!r} not found in species tree "
            f"(available: {sorted(node_by_name)})"
        )
    target_obj = node_by_name[target_node]
    target_leaves = {n.name for n in target_obj.traverse("preorder") if n.is_leaf()}
    if panel_leaves is not None:
        target_leaves &= set(panel_leaves)
    if len(target_leaves) < 2:
        raise ValueError(
            f"target_node {target_node!r} has fewer than 2 descendant leaves ({sorted(target_leaves)})"
        )

    base_cfg = config or KaryotypeConfig()
    cfg_dict = asdict(base_cfg)
    cfg_dict["refine_nodes"] = ()
    sub_cfg = KaryotypeConfig(**cfg_dict)
    resolved_frame = target_node if color_frame == "auto" else color_frame
    return reconstruct_contiguous_karyotypes(
        root_dir,
        tree_newick=tree_root.write_newick(),
        ploidy_path=ploidy_path,
        evidence_dir=evidence_dir,
        bed_dir=bed_dir,
        config=sub_cfg,
        spanning_coll_dir=spanning_coll_dir,
        panel_leaves=panel_leaves,
        color_frame=resolved_frame,
        include_intermediates=include_intermediates,
        _ref_scope_genomes=target_leaves,
        _target_node_label=target_node,
    )
