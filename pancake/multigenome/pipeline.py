#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""All-pairs-only orchestration and auditable multigenome outputs."""

from __future__ import annotations

import hashlib
import itertools
import json
import logging
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping

from pancake.diagnostics import TRACE
from pancake.family.epoch import PloidyModel, WGDEvent
from pancake.multigenome._io import (
    write_json_array_stream_hashed as _write_json_array_stream,
    write_json_hashed as _write_json,
    write_text_hashed as _write_text_hashed,
    write_tsv_hashed as _write_tsv,
)
from pancake.multigenome.atoms import Atomization, atomize
from pancake.multigenome.block_filter import (
    BlockFilterConfig,
    filter_raw_blocks,
)
from pancake.multigenome.channels import write_dual_channels
from pancake.multigenome.column_evidence import compute_panel_ks
from pancake.multigenome.memprobe import probe
from pancake.multigenome.model import (
    GeneKey,
    Panel,
    RawBlock,
    homology_neighbors,
)
from pancake.multigenome.pairing import PairGraphAudit, validate_pair_graph
from pancake.multigenome.profile import ProfileResult, run_profiles
from pancake.multigenome.tree import SpeciesTree

logger = logging.getLogger(__name__)


def validate_all_pairs(
    genomes: Iterable[str],
    provided_pairs: Iterable[tuple[str, str]],
    *,
    require_self: bool = False,
) -> tuple[tuple[str, str], ...]:
    genomes = tuple(sorted(genomes))
    required = set(itertools.combinations(genomes, 2))
    if require_self:
        required |= {(g, g) for g in genomes}
    provided_list = [tuple(sorted(p)) for p in provided_pairs]
    provided = set(provided_list)
    if len(provided) != len(provided_list):
        raise ValueError("duplicate pairwise coll input")
    if unknown := provided - required:
        raise ValueError(f"coll inputs outside the panel: {sorted(unknown)}")
    if missing := required - provided:
        raise ValueError(f"all-pairs is mandatory; missing {len(missing)} pairs: {sorted(missing)}")
    return tuple(sorted(required))


def validate_sparse_pairs(
    genomes: Iterable[str],
    provided_pairs: Iterable[tuple[str, str]],
    *,
    tree_newick: str | None = None,
    outgroups: Iterable[str] | None = None,
) -> tuple[tuple[str, str], PairGraphAudit]:
    """Validate a sparse pair set: unique panel pairs + single connected component."""
    genome_list = tuple(sorted(genomes))
    genome_set = set(genome_list)
    provided_list = [tuple(sorted((str(a), str(b)))) for a, b in provided_pairs]
    provided = set(provided_list)
    if len(provided) != len(provided_list):
        raise ValueError("duplicate pairwise coll input")
    unknown_pairs = sorted(
        p for p in provided if p[0] not in genome_set or p[1] not in genome_set
    )
    if unknown_pairs:
        raise ValueError(f"coll inputs outside the panel: {unknown_pairs}")
    audit = validate_pair_graph(
        genome_list,
        provided,
        tree_newick=tree_newick,
        outgroups=outgroups,
    )
    if not audit.is_connected:
        raise ValueError(
            f"sparse pair graph must form a single connected component across "
            f"{len(genome_list)} genomes; found {audit.n_components} components: "
            f"{[list(c) for c in audit.components]}"
        )
    return tuple(sorted(provided)), audit


def _normalize_epoch_paths(
    copy_epochs: Mapping[str, str | Iterable[str]] | None,
) -> dict[str, tuple[str, ...]]:
    paths = {}
    for genome, value in (copy_epochs or {}).items():
        path = (value,) if isinstance(value, str) else tuple(value)
        if not path or any(not isinstance(e, str) or not e for e in path):
            raise ValueError(f"invalid WGD epoch path for {genome}: {path}")
        paths[genome] = path
    return paths


@dataclass
class MultiGenomeResult:
    panel: Panel
    blocks: list[RawBlock]
    active_blocks: list[RawBlock]
    rejected_blocks: list[dict]
    pairs: tuple[tuple[str, str], ...]
    profile: ProfileResult
    atoms: Atomization
    parameters: dict
    species_tree: SpeciesTree | None = None
    block_filter_audit: dict | None = None
    pair_graph_audit: dict | None = None

    def write(self, outdir: str | Path, *, gzip_outputs: bool = False) -> None:
        write_result(self, outdir, gzip_outputs=gzip_outputs)

    def export_adjacency(
        self,
        *,
        channel: str = "plain",
        sequence_evidence=None,
        assembly_gaps=None,
        physical_coords=None,
        max_evidence_distance_bp: int = 500_000,
        require_unique_partition: bool = True,
    ):
        from pancake.multigenome.adjacency_export import export_adjacency_graph

        return export_adjacency_graph(
            self,
            channel=channel,
            sequence_evidence=sequence_evidence,
            assembly_gaps=assembly_gaps,
            physical_coords=physical_coords,
            max_evidence_distance_bp=max_evidence_distance_bp,
            require_unique_partition=require_unique_partition,
        )

    def analyze_linkage_biology(
        self,
        run_dir: str | Path,
        *,
        tree_newick: str | Path | None = None,
        bed_dir: str | Path | None = None,
        annotation_tsv: str | Path | None = None,
        focal_genome: str | None = None,
        seed: int = 0,
        config=None,
        category_rules=None,
        outdir: str | Path | None = None,
    ):
        """Run evolutionary linkage & synteny-constraint biology on written outputs."""
        from pancake.multigenome.linkage_biology import analyze_linkage_biology

        resolved_tree = (
            tree_newick
            if tree_newick is not None
            else (self.species_tree.newick if self.species_tree is not None else None)
        )
        return analyze_linkage_biology(
            run_dir,
            tree_newick=resolved_tree,
            bed_dir=bed_dir,
            annotation_tsv=annotation_tsv,
            focal_genome=focal_genome,
            seed=seed,
            config=config,
            category_rules=category_rules,
            outdir=outdir,
        )


def run_multigenome(
    panel: Panel,
    blocks: Iterable[RawBlock],
    provided_pairs: Iterable[tuple[str, str]],
    homology: Iterable[tuple[GeneKey, GeneKey]] = (),
    *,
    min_block_anchors: int = 8,
    min_block_density: float = 0.5,
    block_filter: str = "orthology_quota",
    block_filter_config: BlockFilterConfig | None = None,
    genome_copies: Mapping[str, int] | None = None,
    pair_quotas: Mapping[tuple[str, str], tuple[int, int]] | None = None,
    ploidy_model: PloidyModel | None = None,
    max_block_gap: int = 0,
    profile_gap: int = 6,
    atom_gap: int = 6,
    min_marker_genes: int = 1,
    cut_rule: str = "backbone",
    min_refuters: int = 1,
    split_unknown: bool = False,
    family_min_overlap: float = 0.5,
    min_segment_columns: int = 8,
    backbone_max_rounds: int = 100,
    filter_spanned_ends: bool = False,
    min_match: int = 8,
    min_support: int = 2,
    max_rounds: int = 3,
    require_self: bool = False,
    pair_strategy: str = "all_pairs",
    allow_copies: bool = False,
    copy_epochs: Mapping[str, str | Iterable[str]] | None = None,
    copy_genomes: Iterable[str] | None = None,
    tree_newick: str | None = None,
    tree_weighting: str = "off",
    isolate_basal_outgroups: bool = False,
    outgroups: Iterable[str] | None = None,
    column_merge_rule: str = "weighted",
    column_merge_fraction: float = 0.15,
    use_ks: bool = True,
    ks_index: Mapping[tuple[GeneKey, GeneKey], float] | None = None,
    cds_paths: Mapping[str, str | Path] | None = None,
    release_block_anchors: bool = False,
    outdir: str | Path | None = None,
    gzip_outputs: bool = False,
) -> MultiGenomeResult:
    if pair_strategy not in ("all_pairs", "sparse"):
        raise ValueError(
            f"unknown pair_strategy {pair_strategy!r}; expected 'all_pairs' or 'sparse'"
        )
    pair_graph_audit: dict | None = None
    if pair_strategy == "all_pairs":
        pairs = validate_all_pairs(panel.genomes, provided_pairs, require_self=require_self)
        declared_pairs_for_profile: tuple[tuple[str, str], ...] | None = None
    else:
        pairs, sparse_audit = validate_sparse_pairs(
            panel.genomes, provided_pairs, tree_newick=tree_newick, outgroups=outgroups
        )
        pair_graph_audit = sparse_audit.to_dict()
        declared_pairs_for_profile = pairs
        if sparse_audit.warnings:
            log = logging.getLogger(__name__)
            for warn_msg in sparse_audit.warnings:
                log.warning("sparse pair graph: %s", warn_msg)
    species_tree = SpeciesTree.from_newick(tree_newick, panel.genomes) if tree_newick is not None else None
    if tree_weighting not in ("off", "root_clade", "pd"):
        raise ValueError(f"unknown tree weighting: {tree_weighting}")
    if tree_weighting != "off" and species_tree is None:
        raise ValueError("tree_weighting requires tree_newick")
    if isolate_basal_outgroups and species_tree is None and outgroups is None:
        raise ValueError("isolate_basal_outgroups requires tree_newick or explicit outgroups")
    algorithm_tree = species_tree if tree_weighting != "off" else None
    if outgroups is not None:
        explicit_og = frozenset(str(g) for g in outgroups if str(g))
        if unknown_og := sorted(explicit_og - set(panel.genomes)):
            raise ValueError(f"outgroups outside the panel: {unknown_og}")
        isolated_outgroups = explicit_og if isolate_basal_outgroups else frozenset()
    else:
        isolated_outgroups = (
            species_tree.basal_outgroup_leaves()
            if isolate_basal_outgroups and species_tree is not None
            else frozenset()
        )
    if copy_epochs is None and ploidy_model is not None:
        raw_decls = ploidy_model.copy_epoch_declarations()
        valid_nodes = (
            set(species_tree._labels) if species_tree is not None else set(panel.genomes)
        )
        declared_epochs = {
            node: path for node, path in raw_decls.items() if node in valid_nodes
        }
    else:
        declared_epochs = _normalize_epoch_paths(copy_epochs)
    epoch_map = species_tree.propagate_epochs(declared_epochs) if species_tree is not None else declared_epochs
    if unknown_epochs := set(epoch_map) - set(panel.genomes):
        raise ValueError(f"copy epochs outside the panel: {sorted(unknown_epochs)}")
    copy_genome_set = set(epoch_map) if copy_genomes is None else set(copy_genomes)
    if unknown_copy := copy_genome_set - set(panel.genomes):
        raise ValueError(f"copy genomes outside the panel: {sorted(unknown_copy)}")
    blocks = list(blocks)
    for block in blocks:
        if block.pair not in pairs:
            raise ValueError(f"block pair was not declared: {block.pair}")
    if not 0 <= min_block_density <= 1:
        raise ValueError("min_block_density must be in [0, 1]")
    if max_block_gap < 0 or atom_gap < 0:
        raise ValueError("gap thresholds must be non-negative")
    if min_marker_genes < 1 or min_refuters < 1 or backbone_max_rounds < 1:
        raise ValueError("min_marker_genes, min_refuters, and backbone_max_rounds must be >= 1")
    if cut_rule not in ("order", "backbone"):
        raise ValueError(f"unknown cut rule: {cut_rule}")
    if not 0 < family_min_overlap <= 1 or not 0 < column_merge_fraction <= 1:
        raise ValueError("overlap and merge fractions must be in (0, 1]")
    if min_segment_columns < 2:
        raise ValueError("min_segment_columns must be at least two")
    if column_merge_rule not in ("weighted", "single_link"):
        raise ValueError(f"unknown column merge rule: {column_merge_rule}")

    if block_filter not in ("density", "orthology_quota"):
        raise ValueError(f"unknown block filter: {block_filter}")
    if genome_copies is not None:
        if unknown_gc := set(genome_copies) - set(panel.genomes):
            raise ValueError(f"genome_copies outside the panel: {sorted(unknown_gc)}")
        if any(int(v) < 1 for v in genome_copies.values()):
            raise ValueError("genome_copies values must be >= 1")
    if pair_quotas is not None:
        unknown_pq = sorted(
            {
                g
                for pair in pair_quotas
                for g in pair
                if g not in set(panel.genomes)
            }
        )
        if unknown_pq:
            raise ValueError(f"pair_quotas outside the panel: {unknown_pq}")

    resolved_pair_quotas: dict[tuple[str, str], tuple[int, int]] | None
    if pair_quotas is not None:
        resolved_pair_quotas = {
            (str(g1), str(g2)): (int(q1), int(q2))
            for (g1, g2), (q1, q2) in pair_quotas.items()
        }
    elif ploidy_model is not None and species_tree is not None and genome_copies is None:
        resolved_pair_quotas = ploidy_model.pairwise_quotas(
            species_tree.newick,
            panel.genomes,
            self_scope="terminal",
        )
    elif (
        species_tree is not None
        and genome_copies is None
        and any(node not in set(panel.genomes) for node in declared_epochs)
    ):
        inferred_events = tuple(
            WGDEvent(
                parent_node="",
                child_node=node,
                event="WGD",
                epoch=ep,
                copies=2,
                source="copy_epochs",
            )
            for node, eps in sorted(declared_epochs.items())
            for ep in eps
        )
        resolved_pair_quotas = PloidyModel(inferred_events).pairwise_quotas(
            species_tree.newick,
            panel.genomes,
            self_scope="terminal",
        )
    else:
        resolved_pair_quotas = None

    has_orthology_metadata = any(
        b.homo_scores is not None or b.score is not None for b in blocks
    )
    ploidy_copies: dict[str, int] = {}
    if ploidy_model is not None:
        if species_tree is not None:
            ploidy_copies = ploidy_model.genome_copies(species_tree.newick)
        else:
            ploidy_copies = {g: 1 for g in panel.genomes}
            for ev in ploidy_model.events:
                if ev.child_node in ploidy_copies:
                    ploidy_copies[ev.child_node] *= max(1, int(ev.copies))

    resolved_copies: dict[str, int] | None
    if (
        genome_copies is not None
        or ploidy_model is not None
        or resolved_pair_quotas is not None
        or has_orthology_metadata
    ):
        resolved_copies = {}
        for g in panel.genomes:
            if genome_copies is not None and g in genome_copies:
                resolved_copies[g] = int(genome_copies[g])
            elif g in ploidy_copies:
                resolved_copies[g] = int(ploidy_copies[g])
            elif g in epoch_map:
                resolved_copies[g] = 2 ** len(epoch_map[g])
            else:
                resolved_copies[g] = 1
    else:
        resolved_copies = None

    logger.info(
        "multigenome input: strategy=%s pairs=%d genomes=%d genes=%d "
        "chromosomes=%d blocks=%d",
        pair_strategy, len(pairs), len(panel.genomes), len(panel.genes),
        len(panel.chromosomes), len(blocks),
    )
    if logger.isEnabledFor(TRACE):
        directions = Counter(b.direction for b in blocks)
        conflicted = sum(1 for b in blocks if b.conflicts or b.order_mismatches)
        logger.log(
            TRACE,
            "multigenome input detail: directions=plus:%d minus:%d unknown:%d "
            "ambiguous:%d orthology_meta=%d conflicted=%d blocks_per_pair=%s "
            "copies=%s epochs=%s pair_quotas=%d",
            directions.get("plus", 0), directions.get("minus", 0),
            directions.get("unknown", 0), directions.get("ambiguous", 0),
            sum(1 for b in blocks if b.homo_scores is not None or b.score is not None),
            conflicted,
            _json({f"{g1}+{g2}": n for (g1, g2), n in sorted(Counter(b.pair for b in blocks).items())}),
            _json(resolved_copies or {}),
            _json({g: list(p) for g, p in sorted(epoch_map.items())}),
            len(resolved_pair_quotas) if resolved_pair_quotas is not None else 0,
        )

    if probe.enabled:
        probe.sample(
            "input:snapshot", genomes=len(panel.genomes), genes=len(panel.genes),
            chromosomes=len(panel.chromosomes), blocks=len(blocks),
        )

    if ks_index is not None and cds_paths is not None:
        raise ValueError("ks_index and cds_paths are mutually exclusive")
    if not use_ks and (ks_index is not None or cds_paths is not None):
        raise ValueError("Ks inputs require use_ks=True")
    if column_merge_rule == "single_link" and cds_paths is not None:
        raise ValueError("CDS-backed Ks requires the weighted merge rule")

    computed_ks: Mapping[tuple[GeneKey, GeneKey], float] | None = ks_index
    ks_audit: dict | None = None
    if use_ks and column_merge_rule == "weighted" and cds_paths is not None:
        # Pre-compute panel Ks once so both Stage 2 orthology_quota filtering
        # and Stage 3 ColumnModel share the exact same NG86 estimates.
        ks_blocks = [
            b
            for b in blocks
            if b.n_anchors >= min_block_anchors
            and (
                b.genome1 != b.genome2
                or (
                    resolved_pair_quotas[(b.genome1, b.genome1)][0] >= 1
                    if resolved_pair_quotas is not None and (b.genome1, b.genome1) in resolved_pair_quotas
                    else (
                        resolved_copies is None
                        or resolved_copies.get(b.genome1, 1) > 1
                    )
                )
            )
        ]
        computed_ks, ks_audit = compute_panel_ks(ks_blocks, panel, cds_paths)

    filter_result = filter_raw_blocks(
        blocks,
        panel,
        mode=block_filter,
        min_block_anchors=min_block_anchors,
        min_block_density=min_block_density,
        max_block_gap=max_block_gap,
        genome_copies=resolved_copies,
        pair_quotas=resolved_pair_quotas,
        config=block_filter_config,
        ks_index=computed_ks,
        use_ks=use_ks,
        include_accepted_audit=not release_block_anchors,
    )
    active_blocks = filter_result.active_blocks
    rejected_blocks = filter_result.rejected_blocks
    rejected_obj = filter_result.rejected_objects
    filter_summary = filter_result.summary
    del filter_result
    logger.info(
        "stage2 filter done: mode=%s input=%d active=%d rejected=%d tiers=%s reasons=%s",
        filter_summary["mode"], filter_summary.get("n_input", 0),
        filter_summary.get("n_active", 0), filter_summary.get("n_rejected", 0),
        _json(filter_summary.get("accepted_by_tier", {})),
        _json(filter_summary.get("rejected_by_reason", {})),
    )
    if probe.enabled:
        probe.sample(
            "blocks:filter_done", active=filter_summary.get("n_active", 0),
            rejected=filter_summary.get("n_rejected", 0),
        )
    # With release_block_anchors=True the input RawBlocks are consumed:
    # rejected blocks are never read again beyond block_id/conflicts/source,
    # so their anchor lists are dropped here to keep them off the backbone
    # peak.  Blocks must not be reused across runs afterwards.
    if release_block_anchors:
        for block in rejected_obj:
            block.anchors = []
        if probe.enabled:
            probe.sample("blocks:rejected_anchors_released", blocks=len(blocks), active=len(active_blocks))
    del rejected_obj

    neighbors = homology_neighbors(homology, panel, include_within_genome=allow_copies)
    profile = run_profiles(
        active_blocks, panel, neighbors,
        min_block_anchors=min_block_anchors, profile_gap=profile_gap,
        min_match=min_match, min_support=min_support, max_rounds=max_rounds,
        allow_copies=allow_copies, copy_genomes=copy_genome_set,
        merge_rule=column_merge_rule, merge_fraction=column_merge_fraction,
        use_ks=use_ks, ks_index=computed_ks, ks_audit=ks_audit,
        compact_conflicts=release_block_anchors,
        declared_pairs=declared_pairs_for_profile,
        isolated_outgroups=isolated_outgroups,
    )
    logger.info(
        "stage3 profiles done: columns=%d profiles=%d rounds=%d conflicts=%d",
        len(profile.model.columns), len(profile.profiles), profile.rounds_completed,
        len(profile.conflicts)
        + (len(profile._compact_model_conflicts) if profile._compact_model_conflicts is not None else 0),
    )
    if probe.enabled:
        probe.sample(
            "profiles:done", columns=len(profile.model.columns),
            profiles=len(profile.profiles), rounds=profile.rounds_completed,
        )
    if release_block_anchors and max_rounds == 0:
        profile.profiles.clear()
        if probe.enabled:
            probe.sample("profiles:released_unused", columns=len(profile.model.columns))
    atoms = atomize(
        panel, profile.model, active_blocks,
        min_block_anchors=min_block_anchors, atom_gap=atom_gap, min_marker_genes=min_marker_genes,
        copy_epochs=epoch_map, genome_copies=resolved_copies, cut_rule=cut_rule, min_refuters=min_refuters,
        split_unknown=split_unknown, family_min_overlap=family_min_overlap,
        min_segment_columns=min_segment_columns, backbone_max_rounds=backbone_max_rounds,
        species_tree=algorithm_tree, tree_weighting=tree_weighting, hierarchy_tree=species_tree,
        isolated_outgroups=isolated_outgroups,
        filter_spanned_ends=filter_spanned_ends,
    )
    logger.info(
        "stage4 atomize done: rule=%s families=%d instances=%d conflicts=%d "
        "unknown_cuts=%d",
        cut_rule, len(atoms.families),
        sum(len(f.instances) for f in atoms.families),
        len(atoms.conflicts), len(atoms.unknown_cuts),
    )
    if probe.enabled:
        probe.sample(
            "atoms:done", families=len(atoms.families),
            instances=sum(len(f.instances) for f in atoms.families),
        )
    # Atomization is the last consumer of block anchors; writing results, the
    # run manifest, and the adjacency export only read ids, conflicts, and
    # source paths.
    if release_block_anchors:
        for block in blocks:
            block.anchors = []
        if probe.enabled:
            probe.sample("blocks:active_anchors_released", families=len(atoms.families))
    params = {
        "strategy": pair_strategy, "pair_strategy": pair_strategy,
        "column_merge_rule": column_merge_rule,
        "column_merge_fraction": column_merge_fraction, "use_ks": use_ks,
        "ks_status": profile.model.audit["ks"]["status"], "min_block_anchors": min_block_anchors,
        "min_block_density": min_block_density, "block_filter": block_filter,
        "max_block_gap": max_block_gap,
        "profile_gap": profile_gap, "atom_gap": atom_gap, "min_marker_genes": min_marker_genes,
        "cut_rule": cut_rule, "min_refuters": min_refuters, "split_unknown": split_unknown,
        "family_min_overlap": family_min_overlap, "min_match": min_match,
        "min_support": min_support, "max_rounds": max_rounds, "require_self": require_self,
        "allow_copies": allow_copies, "copy_genomes": sorted(copy_genome_set),
        "copy_epochs": {g: list(p) for g, p in sorted(epoch_map.items())},
    }
    if species_tree is not None:
        params["tree_newick"] = species_tree.newick
        params["tree_sha256"] = species_tree.sha256
        params["copy_epoch_declarations"] = {n: list(p) for n, p in sorted(declared_epochs.items())}
    if algorithm_tree is not None:
        params["tree_weighting"] = "pd_v1" if tree_weighting == "pd" else "root_clade_v1"
    if isolate_basal_outgroups:
        params["isolate_basal_outgroups"] = True
        params["isolated_outgroups"] = sorted(isolated_outgroups)
    if cut_rule == "backbone":
        params["min_segment_columns"] = min_segment_columns
        params["backbone_max_rounds"] = backbone_max_rounds
        params["filter_spanned_ends"] = filter_spanned_ends
    result = MultiGenomeResult(
        panel=panel, blocks=blocks, active_blocks=active_blocks, rejected_blocks=rejected_blocks,
        pairs=pairs, profile=profile, atoms=atoms, parameters=params, species_tree=species_tree,
        block_filter_audit=filter_summary, pair_graph_audit=pair_graph_audit,
    )
    if outdir is not None:
        result.write(outdir, gzip_outputs=gzip_outputs)
    probe.flush()
    return result


def _json(value: object) -> str:
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def _tsv(header: list[str], rows: Iterable[Iterable[object]]) -> str:
    return "\n".join(["\t".join(header), *("\t".join(str(v) for v in row) for row in rows)]) + "\n"


def _sha256(path: Path) -> str:
    with path.open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def overlays_tsv(result: MultiGenomeResult) -> str:
    return _tsv(
        ["genome", "chromosome", "start_order", "end_order", "coordinate_system", "n_columns", "reason", "round", "relation", "micro_event", "host_atom_id", "host_instance_id", "home_atom_ids", "column_ids", "genes"],
        (
            [r["genome"], r["chromosome"], r["start_order"], r["end_order"], r["coordinate_system"], r["n_columns"], r["reason"], r["round"], r["relation"], r.get("micro_event", "unclassified_overlay"), r["host_atom_id"], r["host_instance_id"], _json(r["home_atom_ids"]), _json(r["column_ids"]), _json(r["genes"])]
            for r in result.atoms.overlays
        ),
    )


def refined_boundaries_tsv(result: MultiGenomeResult) -> str:
    return _tsv(
        ["genome", "chromosome", "left_atom_id", "right_atom_id", "left_instance_id", "right_instance_id", "boundary_status", "coordinate_system", "raw_left_order", "raw_right_order", "raw_width", "refined_left_order", "refined_right_order", "refined_width", "n_region_genes", "n_assigned_left", "n_assigned_right", "n_ambiguous", "refinement_status", "supporting_blocks"],
        (
            [r["genome"], r["chromosome"], r["left_atom_id"], r["right_atom_id"], r["left_instance_id"], r["right_instance_id"], r["boundary_status"], r["coordinate_system"], r["raw_left_order"], r["raw_right_order"], r["raw_width"], r["refined_left_order"], r["refined_right_order"], r["refined_width"], r["n_region_genes"], r["n_assigned_left"], r["n_assigned_right"], r["n_ambiguous"], r["refinement_status"], _json(r["supporting_blocks"])]
            for r in result.atoms.refined_boundaries
        ),
    )


def empty_spans_tsv(result: MultiGenomeResult) -> str:
    return _tsv(
        ["atom_id", "instance_id", "genome", "chromosome", "start_order", "end_order", "coordinate_system", "empty_genes", "allowed_empty_genes", "max_no_anchor_gap", "nested_raw_anchors", "continuation_blocks", "reason"],
        (
            [r["atom_id"], r["instance_id"], r["genome"], r["chromosome"], r["start_order"], r["end_order"], r["coordinate_system"], r["empty_genes"], r["allowed_empty_genes"], r.get("max_no_anchor_gap", r["empty_genes"]), r.get("nested_raw_anchors", 0), _json(r["continuation_blocks"]), r["reason"]]
            for r in result.atoms.empty_spans
        ),
    )


def copy_slots_tsv(result: MultiGenomeResult) -> str:
    ph = result.atoms.copy_phasing
    rows = (
        [r["copy_slot_id"], r["genome"], r["parent_genome"], r["n_instances"], r["n_families"], _json(r["chromosomes"]), _json(r["evidence"]), _json(r["atom_ids"]), _json(r["instance_ids"])]
        for r in (ph["slots"] if ph else ())
    )
    return _tsv(
        ["copy_slot_id", "genome", "parent_genome", "n_instances", "n_families", "chromosomes", "evidence", "atom_ids", "instance_ids"],
        rows,
    )


def write_overlays_tsv(result: MultiGenomeResult, out: str | Path) -> Path:
    path = Path(out) / "overlays.tsv"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(overlays_tsv(result), encoding="utf-8")
    return path


def write_result(
    result: MultiGenomeResult,
    outdir: str | Path,
    *,
    gzip_outputs: bool = False,
) -> None:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    if probe.enabled:
        probe.sample("export:start")
    output_meta: dict[Path, tuple[str, int]] = {}
    suffix = ".gz" if gzip_outputs else ""

    def write(name: str, text: str) -> None:
        path = out / f"{name}{suffix}"
        output_meta[path] = _write_text_hashed(path, text, gzip_output=gzip_outputs)

    def write_tsv_stream(name: str, header: list[str], rows: Iterable[Iterable[object]]) -> None:
        path = out / f"{name}{suffix}"
        output_meta[path] = _write_tsv(path, header, rows, gzip_output=gzip_outputs)

    def write_json_stream(name: str, payload: object) -> None:
        path = out / f"{name}{suffix}"
        output_meta[path] = _write_json(path, payload, gzip_output=gzip_outputs)

    model = result.profile.model
    write_tsv_stream(
        "columns.tsv",
        ["column_id", "n_members", "genomes", "seed_genes", "members", "member_sources"],
        (
            [
                c.column_id, sum(len(m) for m in c.members.values()), _json(sorted(c.members)),
                _json(sorted(c.seeds)), _json({g: sorted(c.members[g]) for g in sorted(c.members)}),
                _json([{"gene": g, "source": model.member_source[g]} for gn in sorted(c.members) for g in sorted(c.members[gn])]),
            ]
            for c in sorted(model.columns.values(), key=lambda x: x.column_id)
        ),
    )
    write_tsv_stream(
        "atoms.tsv",
        ["atom_id", "instance_id", "genome", "chromosome", "start_order", "end_order", "n_columns", "orientation", "copy_id", "copy_index", "copy_status", "copy_slot_id", "epoch", "epoch_path", "copy_model_status", "status", "unit_status", "ambiguity_reasons", "repeat_profile_id", "column_multiplicity", "coordinate_system", "column_ids", "genes"],
        (
            [
                f.atom_id, i.instance_id, i.genome, i.chromosome, i.start_order, i.end_order,
                len(i.columns), i.orientation, i.copy_id, i.copy_index, i.copy_status,
                i.copy_slot_id, i.epoch, _json(i.epoch_path), i.copy_model_status, i.status,
                i.unit_status, _json(i.ambiguity_reasons), i.repeat_profile_id,
                _json(i.column_multiplicity), i.coordinate_system,
                _json([model.columns[c].column_id for c in i.columns]), _json(i.genes),
            ]
            for f in result.atoms.families for i in f.instances
        ),
    )
    if result.parameters["cut_rule"] == "backbone":
        write("overlays.tsv", overlays_tsv(result))
        write("empty_spans.tsv", empty_spans_tsv(result))
        write("refined_boundaries.tsv", refined_boundaries_tsv(result))
        write("copy_slots.tsv", copy_slots_tsv(result))
        if result.atoms.hierarchical_blocks is not None:
            h = result.atoms.hierarchical_blocks
            write_tsv_stream(
                "hierarchical_blocks.tsv",
                ["node_id", "is_root", "block_id", "n_atoms", "support_genomes", "genome", "chromosome", "start_order", "end_order", "coordinate_system", "orientation", "closed_boundaries", "atom_ids", "instance_ids"],
                (
                    [nv["node_id"], str(nv["is_root"]).lower(), blk["block_id"], blk["n_atoms"], _json(blk["support_genomes"]), inst["genome"], inst["chromosome"], inst["start_order"], inst["end_order"], inst["coordinate_system"], inst["orientation"], inst["closed_boundaries"], _json(inst["atom_ids"]), _json(inst["instance_ids"])]
                    for nv in h["nodes"] for blk in nv["blocks"] for inst in blk["instances"]
                ),
            )
            write_json_stream("hierarchical_blocks.json", h)
        write_json_stream("backbone.json", result.atoms.backbone)

    seq_path = out / f"sequences.json{suffix}"
    seq_digest, seq_bytes = _write_json(seq_path, result.atoms.sequences, gzip_output=gzip_outputs)
    output_meta[seq_path] = (seq_digest, seq_bytes)

    conflict_stream = itertools.chain(
        (
            {"type": "block_direction", "block_id": b.block_id, "detail": d}
            for b in result.blocks
            for d in b.conflicts
        ),
        result.profile.iter_conflicts(),
        result.atoms.conflicts,
    )
    conflicts_path = out / f"conflicts.json{suffix}"
    output_meta[conflicts_path] = _write_json_array_stream(
        conflicts_path, conflict_stream, gzip_output=gzip_outputs
    )

    dual_paths = write_dual_channels(
        result,
        out,
        full_sequences_source=seq_path,
        output_hashes=output_meta,
        gzip_outputs=gzip_outputs,
    )
    for p in dual_paths:
        if p not in output_meta:
            output_meta[p] = (_sha256(p), p.stat().st_size)

    from pancake import __version__
    from pancake.contracts import (
        MANIFEST_SCHEMA_VERSION,
        _git_provenance,
        _runtime_provenance,
    )

    run_payload = {
        "command": "pancake.multigenome.run_multigenome",
        "strategy": result.parameters.get("strategy", "all_pairs"),
        "seed": None,
        "genomes": result.panel.genomes, "pairs": result.pairs,
        "block_ids": sorted(b.block_id for b in result.blocks),
        "active_block_ids": sorted(b.block_id for b in result.active_blocks),
        "rejected_block_ids": sorted(r["block_id"] for r in result.rejected_blocks),
        "parameters": result.parameters, "rounds_completed": result.profile.rounds_completed,
    }
    input_path_set: set[str] = {b.source for b in result.blocks if b.source}
    for b in result.blocks:
        if b.blockinfo_source:
            input_path_set.add(b.blockinfo_source)
        elif b.source:
            sib = Path(b.source).with_suffix(".blockinfo")
            if sib.is_file():
                input_path_set.add(str(sib))
    for bed_src in getattr(result.panel, "bed_sources", {}).values():
        if bed_src:
            input_path_set.add(str(bed_src))
    input_path_set |= set(model.audit["ks"].get("sources", {}).values())
    input_paths = sorted(input_path_set)
    output_records = [
        {
            "path": p.relative_to(out).as_posix(),
            "exists": True,
            "sha256": output_meta[p][0],
            "bytes": output_meta[p][1],
        }
        for p in sorted(output_meta)
    ]
    manifest = {
        "schema_version": MANIFEST_SCHEMA_VERSION,
        "pancake_version": __version__,
        "run_id": hashlib.sha256(_json(run_payload).encode("utf-8")).hexdigest()[:16],
        "deterministic": True,
        "git": _git_provenance(out),
        "runtime": _runtime_provenance(),
        **run_payload,
        "block_filter": result.block_filter_audit,
        "column_model": model.audit,
        "inputs": [
            {"path": s, "sha256": _sha256(Path(s)), "bytes": Path(s).stat().st_size}
            for s in input_paths
            if Path(s).is_file()
        ],
        "outputs": output_records,
        "output_files": output_records,
    }
    if result.pair_graph_audit is not None:
        manifest["pair_graph_audit"] = result.pair_graph_audit
    _write_json(out / "run_manifest.json", manifest)
    if probe.enabled:
        probe.sample("export:end", files=len(output_meta) + 1)
    logger.info(
        "export done: files=%d bytes=%d",
        len(output_meta) + 1,
        sum(size for _digest, size in output_meta.values()),
    )
    if logger.isEnabledFor(TRACE):
        logger.log(
            TRACE,
            "export files: %s",
            " ".join(
                f"{path.name}:{size}B"
                for path, (_digest, size) in sorted(output_meta.items())
            ),
        )
