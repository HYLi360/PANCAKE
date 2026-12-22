#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Independent all-pairs, signed-profile and dynamic-atom experiment."""

from importlib import import_module
from typing import TYPE_CHECKING

from pancake.multigenome.assembly_qc import (
    assess_genome_assembly_qc,
    sequences_from_atoms,
    sequences_from_full_sequences,
)
from pancake.multigenome.atoms import AtomFamily, AtomInstance, atomize, diff_atoms
from pancake.multigenome.block_filter import (
    BlockFilterConfig,
    BlockFilterResult,
    filter_raw_blocks,
)
from pancake.multigenome.channels import (
    DualChannelResult,
    SegmentChannel,
    UniquePartitionError,
    dual_channels,
)
from pancake.multigenome.column_evidence import (
    detect_bimodal_ks_cutoff,
    load_ks_index,
)
from pancake.multigenome.geometry import (
    COPY_DEPTH_ABOVE_MODEL,
    COPY_DEPTH_SINGLE,
    COPY_DEPTH_UNKNOWN,
    COPY_DEPTH_WITHIN_MODEL,
    DosageProfile,
    copy_depth_status,
    dosage_by_family,
    dosage_vector,
    wgd_invariant,
)
from pancake.multigenome.linkage_biology import (
    AtomConservationRecord,
    BoundaryStratigraphyRecord,
    BreakpointReuseRecord,
    ChromosomeRegimeRecord,
    FunctionalEnrichmentRecord,
    GenomePolyploidRetentionRecord,
    LinkageBiologyConfig,
    LinkageBiologyResult,
    NodeCondensationRecord,
    OverlayWindowHotspotRecord,
    analyze_linkage_biology,
    write_linkage_biology,
)
from pancake.multigenome.model import (
    Gene,
    GeneKey,
    Panel,
    RawBlock,
    block_max_gaps,
    read_coll,
)
from pancake.multigenome.pairing import (
    GenomeSummary,
    PairGraphAudit,
    PairPlan,
    plan_pairs,
    plan_tree_free_stage2,
    read_pair_plan,
    read_pairs_tsv,
    summarize_bed,
    summarize_beds,
    validate_pair_graph,
    write_pair_plan,
)
from pancake.multigenome.pipeline import (
    MultiGenomeResult,
    run_multigenome,
    validate_sparse_pairs,
)
from pancake.multigenome.self_synteny import (
    SelfSyntenyConfig,
    SelfSyntenyResult,
    scan_intrachromosomal_self_synteny,
    write_self_synteny_tsv,
)
from pancake.multigenome.tree import SpeciesTree

if TYPE_CHECKING:
    from pancake.multigenome.adjacency_export import (
        AdjacencyExport,
        export_adjacency_graph,
        write_adjacency_export,
    )

_ADJACENCY_EXPORTS = frozenset(
    {"AdjacencyExport", "export_adjacency_graph", "write_adjacency_export"}
)


def __getattr__(name: str):
    if name not in _ADJACENCY_EXPORTS:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    value = getattr(import_module("pancake.multigenome.adjacency_export"), name)
    globals()[name] = value
    return value


def __dir__() -> list[str]:
    return sorted(set(globals()) | _ADJACENCY_EXPORTS)


__all__ = [
    "AdjacencyExport",
    "AtomConservationRecord",
    "AtomFamily",
    "AtomInstance",
    "BlockFilterConfig",
    "BlockFilterResult",
    "BoundaryStratigraphyRecord",
    "BreakpointReuseRecord",
    "COPY_DEPTH_ABOVE_MODEL",
    "COPY_DEPTH_SINGLE",
    "COPY_DEPTH_UNKNOWN",
    "COPY_DEPTH_WITHIN_MODEL",
    "ChromosomeRegimeRecord",
    "DosageProfile",
    "DualChannelResult",
    "FunctionalEnrichmentRecord",
    "Gene",
    "GeneKey",
    "GenomePolyploidRetentionRecord",
    "GenomeSummary",
    "LinkageBiologyConfig",
    "LinkageBiologyResult",
    "MultiGenomeResult",
    "NodeCondensationRecord",
    "OverlayWindowHotspotRecord",
    "PairGraphAudit",
    "PairPlan",
    "Panel",
    "RawBlock",
    "SegmentChannel",
    "SelfSyntenyConfig",
    "SelfSyntenyResult",
    "SpeciesTree",
    "UniquePartitionError",
    "analyze_linkage_biology",
    "assess_genome_assembly_qc",
    "atomize",
    "block_max_gaps",
    "copy_depth_status",
    "detect_bimodal_ks_cutoff",
    "diff_atoms",
    "dosage_by_family",
    "dosage_vector",
    "dual_channels",
    "export_adjacency_graph",
    "filter_raw_blocks",
    "load_ks_index",
    "plan_pairs",
    "plan_tree_free_stage2",
    "read_coll",
    "read_pair_plan",
    "read_pairs_tsv",
    "run_multigenome",
    "scan_intrachromosomal_self_synteny",
    "sequences_from_atoms",
    "sequences_from_full_sequences",
    "summarize_bed",
    "summarize_beds",
    "validate_pair_graph",
    "validate_sparse_pairs",
    "wgd_invariant",
    "write_adjacency_export",
    "write_linkage_biology",
    "write_pair_plan",
    "write_self_synteny_tsv",
]
