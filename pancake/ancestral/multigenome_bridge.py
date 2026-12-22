#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Thin dispatcher bridging ``pancake.multigenome`` runs into ``pancake.ancestral`` (§2.6).

Primary route:
- ``skeleton="contiguous"`` — contiguous directed macro-blocks
  (:mod:`pancake.ancestral.contiguous`) with native signed-extremity 2-break
  reconstruction (:mod:`pancake.ancestral.nodes`) and ``-fd`` spanning
  outgroup arbitration (:mod:`pancake.ancestral.outgroup`).

Frozen legacy routes (isolated under :mod:`pancake.ancestral.legacy`):
- ``skeleton="msu"`` — legacy unordered global-signature MSU + 8-round patch chain.
- ``skeleton="hierarchical"`` — legacy MSU route with parallel hierarchical skeleton.
"""

from __future__ import annotations

from pathlib import Path

from pancake.ancestral.contiguous import (
    KaryotypeConfig,
    reconstruct_contiguous_karyotypes,
    reconstruct_node_scoped_karyotype,
)
from pancake.ancestral.events import (
    _classify_coupled_branch_events as _classify_coupled_branch_events,
)
from pancake.ancestral.legacy.msu_bridge import (
    LEGACY_MSU_LARGE_N_THRESHOLD as LEGACY_MSU_LARGE_N_THRESHOLD,
)
from pancake.ancestral.outgroup import (
    _basal_outgroup_leaves as _basal_outgroup_leaves,
)
from pancake.ancestral.skeleton import (
    _canonical_directed_join as _canonical_directed_join,
)
from pancake.ancestral.views import (
    LYSAK_12_COLORS,
    UNKNOWN_COLOR,
    BranchTrajectory,
    ChromosomeBlock,
    ChromosomeView,
    KaryotypeNode,
    MultigenomeKaryotypeResult,
    _inherit_neighbour_colors as _inherit_neighbour_colors,
    _select_color_frame as _select_color_frame,
    write_multigenome_ancestral,
)


def reconstruct_multigenome_karyotypes(
    run_dir: str | Path,
    *,
    tree_newick: str | None = None,
    ploidy_path: str | Path | None = None,
    evidence_dir: str | Path | None = None,
    bed_dir: str | Path | None = None,
    color_frame: str = "auto",
    min_msu_columns: int = 120,
    min_locus_msu_columns: int | None = None,
    min_locus_msu_fraction: float = 0.25,
    signed_outgroup_corroboration: bool = True,
    spanning_coll_dir: str | Path | None = None,
    outgroup_recovery: bool = False,
    scaffold_genomes: tuple[str, ...] | list[str] = (),
    scaffold_auto_detect: bool = True,
    outgroups: tuple[str, ...] | list[str] | None = None,
    downweight_noisy_genomes: bool = False,
    noisy_genome_scatter_threshold: float = 0.15,
    noisy_genome_private_bp_threshold: float = 0.35,
    satellite_interleaving_filter: bool = True,
    sequence_evidence_tiebreak: bool = False,
    evidence_permutation_seed: int = 0,
    refine_nodes: tuple[str, ...] | list[str] = (),
    include_intermediates: bool = True,
    panel_leaves: list[str] | None = None,
    skeleton: str = "contiguous",
    skeleton_view: str = "root",
    **legacy_kwargs,
) -> MultigenomeKaryotypeResult:
    """Dispatch a ``pancake.multigenome`` run directory into ``pancake.ancestral``."""
    if skeleton not in {"msu", "hierarchical", "contiguous"}:
        raise ValueError(
            f"unknown skeleton mode: {skeleton!r} (expected 'contiguous', 'msu', or 'hierarchical')"
        )
    if skeleton == "contiguous":
        return reconstruct_contiguous_karyotypes(
            run_dir,
            tree_newick=tree_newick,
            ploidy_path=ploidy_path,
            evidence_dir=evidence_dir,
            bed_dir=bed_dir,
            config=KaryotypeConfig(
                min_block_columns=min_msu_columns,
                min_locus_columns=min_locus_msu_columns,
                min_locus_fraction=min_locus_msu_fraction,
                signed_outgroup_corroboration=signed_outgroup_corroboration,
                outgroup_recovery=outgroup_recovery,
                scaffold_genomes=tuple(scaffold_genomes or ()),
                scaffold_auto_detect=scaffold_auto_detect,
                outgroups=(tuple(outgroups) if outgroups is not None else None),
                downweight_noisy_genomes=downweight_noisy_genomes,
                noisy_genome_scatter_threshold=noisy_genome_scatter_threshold,
                noisy_genome_private_bp_threshold=noisy_genome_private_bp_threshold,
                satellite_interleaving_filter=satellite_interleaving_filter,
                sequence_evidence_tiebreak=sequence_evidence_tiebreak,
                evidence_permutation_seed=evidence_permutation_seed,
                refine_nodes=tuple(refine_nodes or ()),
            ),
            spanning_coll_dir=spanning_coll_dir,
            panel_leaves=panel_leaves,
            color_frame=color_frame,
            include_intermediates=include_intermediates,
        )

    from pancake.ancestral.legacy.msu_bridge import reconstruct_legacy_msu_karyotypes

    resolved_locus_cols = (
        min(45, max(5, min_msu_columns // 2))
        if min_locus_msu_columns is None
        else min_locus_msu_columns
    )
    return reconstruct_legacy_msu_karyotypes(
        run_dir,
        tree_newick=tree_newick,
        ploidy_path=ploidy_path,
        evidence_dir=evidence_dir,
        color_frame=color_frame,
        min_msu_columns=min_msu_columns,
        min_locus_msu_columns=resolved_locus_cols,
        min_locus_msu_fraction=min_locus_msu_fraction,
        signed_outgroup_corroboration=signed_outgroup_corroboration,
        spanning_coll_dir=spanning_coll_dir,
        include_intermediates=include_intermediates,
        panel_leaves=panel_leaves,
        skeleton=skeleton,
        skeleton_view=skeleton_view,
        **legacy_kwargs,
    )


__all__ = [
    "BranchTrajectory",
    "ChromosomeBlock",
    "ChromosomeView",
    "KaryotypeConfig",
    "KaryotypeNode",
    "LEGACY_MSU_LARGE_N_THRESHOLD",
    "LYSAK_12_COLORS",
    "MultigenomeKaryotypeResult",
    "UNKNOWN_COLOR",
    "reconstruct_contiguous_karyotypes",
    "reconstruct_multigenome_karyotypes",
    "reconstruct_node_scoped_karyotype",
    "write_multigenome_ancestral",
]
