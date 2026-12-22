#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Portable Ablation Harness: Ks stratification + multi-outgroup polarization + ancient-polyploid wgd_folding.

Evaluates five structured modes on ``legume_ren2019`` (primary) plus
``grass_murat2010`` and ``sunflower_ostevik2020`` references without touching
frozen blind-run defaults:

1. ``baseline``       — Frozen default blind-run (``use_ks=False``, legacy outgroup spanning).
2. ``use_ks``         — Bimodal Ks valley stratification via cached ``ks/*.ks.tsv`` or ``cds/``.
3. ``multi_outgroup`` — Clade-aware multi-outgroup adjacency polarization audit (1 vs 2 clades,
                        pair & extremity conflict honesty per Hard Rule #7).
4. ``wgd_folding``    — Legacy vs deepened ancient-polyploid ``fold_pre_wgd_protochromosomes``
                        (auto Ks epoch discovery, genome-balanced scoring, disjoint spans,
                        staggered-break bipartite groups, intrachromosomal self-synteny).
5. ``combined``       — End-to-end combination of ``use_ks`` (when available) +
                        ``multi_outgroup`` + deepened ``wgd_folding``.

Portability (Hard Rule #8):
- Zero hardcoded machine paths; all cache locations resolve from CLI flags
  (``--data-root`` / ``--bench-data-root``), environment variables
  (``PANCAKE_DATA_ROOT``, ``PANCAKE_EXTERNAL_ROOT``, ``PANCAKE_BENCH_DATA``,
  per-panel ``<PANEL>_CACHE`` / ``PANCAKE_<PANEL>_CACHE``), or repository-relative
  ``data/_cache[/pancake_benchmarks]/<benchmark>``.
- Missing optional inputs (e.g. absent Ks tables or absent external caches) are
  reported explicitly as ``"unknown"`` / ``"missing_inputs"`` (Hard Rule #4).
- All BED, ``.coll``, and Ks tables are loaded with literal text readers
  (``pancake.coll.io.read_bed``, ``read_coll``, ``load_ks_index``; never bare
  ``pd.read_csv``).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import os
import sys
import time
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any

BENCH_ROOT = Path(__file__).resolve().parents[1]
REPO = next(
    (p for p in (BENCH_ROOT, *BENCH_ROOT.parents) if (p / "pyproject.toml").is_file()),
    BENCH_ROOT.parent,
)
PROTOCOL_PATH = BENCH_ROOT / "scripts" / "frozen_backbone_protocol.json"

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.ancestral import (  # noqa: E402
    KaryotypeConfig,
    PreWGDFoldConfig,
    fold_pre_wgd_protochromosomes,
    gene_to_block_from_atoms,
)
from pancake.ancestral.contiguous import reconstruct_contiguous_karyotypes  # noqa: E402
from pancake.ancestral.outgroup import (  # noqa: E402
    MultiOutgroupPolarizationConfig,
    _spanning_outgroup_corroboration,
    node_relative_outgroup_clades,
    polarize_multi_outgroup_adjacencies,
)
from pancake.ancestral.skeleton import _read_tsv  # noqa: E402
from pancake.coll.io import read_bed  # noqa: E402
from pancake.multigenome import (  # noqa: E402
    Panel,
    SelfSyntenyConfig,
    load_ks_index,
    read_coll,
    run_multigenome,
    scan_intrachromosomal_self_synteny,
)
from pancake.multigenome.adjacency_export import write_adjacency_export  # noqa: E402
from pancake.sim.tree import TreeNode  # noqa: E402

FROZEN_KEYS = (
    "atom_gap",
    "backbone_max_rounds",
    "family_min_overlap",
    "max_block_gap",
    "max_rounds",
    "min_block_anchors",
    "min_marker_genes",
    "min_match",
    "min_refuters",
    "min_support",
    "profile_gap",
    "split_unknown",
)


@dataclass(frozen=True)
class PanelSpec:
    """Declarative specification for one ablation benchmark panel."""

    panel_id: str
    bench_dir_name: str
    env_cache_var: str
    tree_rel: str
    ploidy_rel: str
    target_node: str
    polarization_nodes: tuple[str, ...]
    default_mg_dir_candidates: tuple[str, ...]
    recent_polyploid_or_draft_genomes: tuple[str, ...]
    basal_outgroup_genomes: tuple[str, ...]
    default_fold_ks_window: tuple[float, float] | None
    min_fold_anchors: int = 15
    min_fold_genomes: int = 2


PANEL_SPECS: dict[str, PanelSpec] = {
    "legume": PanelSpec(
        panel_id="legume",
        bench_dir_name="legume_ren2019",
        env_cache_var="PANCAKE_LEGUME_CACHE",
        tree_rel="inputs/tree.nwk",
        ploidy_rel="inputs/ploidy.tsv",
        target_node="A8",
        polarization_nodes=("A8", "A7", "A6"),
        default_mg_dir_candidates=(
            "multigenome_k8_orthology_quota",
            "multigenome_k8_orthquota",
        ),
        recent_polyploid_or_draft_genomes=("Glycine_max", "Cajanus_cajan"),
        basal_outgroup_genomes=("Prunus_persica",),
        default_fold_ks_window=(0.35, 1.35),
        min_fold_anchors=15,
        min_fold_genomes=2,
    ),
    "grass": PanelSpec(
        panel_id="grass",
        bench_dir_name="grass_murat2010",
        env_cache_var="PANCAKE_GRASS_CACHE",
        tree_rel="inputs/tree_5poales.nwk",
        ploidy_rel="inputs/ploidy_5poales.tsv",
        target_node="AGK12",
        polarization_nodes=("AGK12", "BOP", "Panicoideae"),
        default_mg_dir_candidates=(
            "multigenome_5poales_k8_orthology_quota",
            "multigenome_5poales_k8_orthquota",
            "multigenome_4grass_k8_orthquota",
        ),
        recent_polyploid_or_draft_genomes=("Zea_mays",),
        basal_outgroup_genomes=("Ananas_comosus",),
        default_fold_ks_window=(0.40, 1.30),
        min_fold_anchors=30,
        min_fold_genomes=2,
    ),
    "sunflower": PanelSpec(
        panel_id="sunflower",
        bench_dir_name="sunflower_ostevik2020",
        env_cache_var="PANCAKE_SUNFLOWER_CACHE",
        tree_rel="inputs/tree_assemblies.nwk",
        ploidy_rel="inputs/ploidy_assemblies.tsv",
        target_node="A_Hel",
        polarization_nodes=("A_Hel", "A_ann_arg", "A_pet_clade"),
        default_mg_dir_candidates=(
            "multigenome_k8_orthology_quota",
            "multigenome_k8_orthquota",
        ),
        recent_polyploid_or_draft_genomes=("H_debilis",),
        basal_outgroup_genomes=("Lactuca_sativa",),
        default_fold_ks_window=(0.30, 1.20),
        min_fold_anchors=15,
        min_fold_genomes=2,
    ),
}


def resolve_panel_cache(
    spec: PanelSpec,
    *,
    explicit_cache: Path | None = None,
    bench_data_root: Path | None = None,
) -> Path:
    """Resolve benchmark cache path strictly via CLI flags, environment variables, or repo-relative paths."""
    if explicit_cache is not None:
        return explicit_cache.expanduser().resolve()
    short_env = f"{spec.panel_id.upper()}_CACHE"
    for var in (spec.env_cache_var, short_env):
        if env_dir := os.environ.get(var):
            return Path(env_dir).expanduser().resolve()
    if bench_data_root is not None:
        return (bench_data_root.expanduser().resolve() / spec.bench_dir_name)
    for root_var in (
        "PANCAKE_DATA_ROOT",
        "PANCAKE_EXTERNAL_ROOT",
        "PANCAKE_BENCH_DATA",
        "PANCAKE_BENCH_STORAGE",
    ):
        if env_root := os.environ.get(root_var):
            cand = Path(env_root).expanduser().resolve() / spec.bench_dir_name
            if cand.exists():
                return cand
    for rel_parent in (REPO / "data" / "_cache" / "pancake_benchmarks", REPO / "data" / "_cache"):
        cand = (rel_parent / spec.bench_dir_name).resolve()
        if cand.exists():
            return cand
    return (REPO / "data" / "_cache" / spec.bench_dir_name).resolve()


def _discover_ks_files(ks_dir: Path, labels: list[str]) -> dict[tuple[str, str], Path]:
    """Discover pairwise ``*.ks.tsv`` / ``*.ks`` tables for the given literal genome labels."""
    found: dict[tuple[str, str], Path] = {}
    if not ks_dir.is_dir():
        return found
    for g1, g2 in itertools.combinations_with_replacement(sorted(labels), 2):
        for name in (
            f"{g1}__{g2}.ks.tsv",
            f"{g2}__{g1}.ks.tsv",
            f"{g1}__{g2}.ks",
            f"{g2}__{g1}.ks",
        ):
            p = ks_dir / name
            if p.is_file():
                found[(g1, g2)] = p
                break
    return found


def _discover_cds_files(cds_dir: Path, labels: list[str]) -> dict[str, Path]:
    found: dict[str, Path] = {}
    if not cds_dir.is_dir():
        return found
    for g in sorted(labels):
        for ext in (".cds.fa", ".cds.fna", ".cds.fasta", ".fa", ".fna", ".fasta"):
            p = cds_dir / f"{g}{ext}"
            if p.is_file():
                found[g] = p
                break
    return found


def _load_panel_from_beds(beds_dir: Path, labels: list[str]) -> Panel:
    """Load Panel using literal-text ``pancake.coll.io.read_bed`` (Hard Rule #8)."""
    beds: dict[str, list[dict[str, Any]]] = {}
    bed_sources: dict[str, Path] = {}
    for label in sorted(labels):
        bed_path = beds_dir / f"{label}.bed"
        df = read_bed(bed_path)
        beds[label] = df.to_dict(orient="records")
        bed_sources[label] = bed_path
    return Panel.from_records(beds, bed_sources=bed_sources)


def _load_coll_blocks(
    coll_dir: Path,
    panel: Panel,
    labels: list[str],
    *,
    self_only: bool = False,
) -> tuple[list[Any], list[tuple[str, str]]]:
    pairs = (
        [(g, g) for g in sorted(labels)]
        if self_only
        else list(itertools.combinations_with_replacement(sorted(labels), 2))
    )
    blocks: list[Any] = []
    present_pairs: list[tuple[str, str]] = []
    for g1, g2 in pairs:
        p = coll_dir / f"{g1}__{g2}.coll"
        a, b = g1, g2
        if not p.is_file():
            p = coll_dir / f"{g2}__{g1}.coll"
            a, b = g2, g1
        if not p.is_file():
            continue
        present_pairs.append((g1, g2))
        blocks.extend(read_coll(p, a, b, panel, allow_order_mismatch=True))
    return blocks, present_pairs


def _load_copy_epochs(ploidy_path: Path, labels: list[str]) -> dict[str, str]:
    epochs: dict[str, str] = {}
    if not ploidy_path.is_file():
        return epochs
    with ploidy_path.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            child = (row.get("child_node") or "").strip()
            event = (row.get("event") or "").strip()
            if child in labels and ("WGD" in event or "WGT" in event):
                epochs[child] = "post_WGD"
    return epochs


def _find_cached_mg_dir(cache_dir: Path, spec: PanelSpec) -> Path | None:
    for cand_name in spec.default_mg_dir_candidates:
        cand = cache_dir / cand_name
        if (cand / "atoms.tsv").is_file() or (cand / "atoms.tsv.gz").is_file():
            return cand
    return None


def _run_kar_summary(
    mg_dir: Path,
    *,
    tree_path: Path,
    ploidy_path: Path,
    coll_dir: Path,
    beds_dir: Path,
    target_node: str,
    min_block_columns: int = 120,
    outgroup_recovery: bool = False,
    outgroups: tuple[str, ...] | None = None,
) -> tuple[Any, dict[str, Any]]:
    """Run contiguous karyotype reconstruction with frozen defaults and summarize key node stats."""
    cfg = KaryotypeConfig(
        min_block_columns=min_block_columns,
        clsb_merge=True,
        outgroup_recovery=outgroup_recovery,
        satellite_interleaving_filter=True,
        outgroups=outgroups,
        block_atom_order="medoid",
    )
    tree_newick = tree_path.read_text(encoding="utf-8").strip()
    res = reconstruct_contiguous_karyotypes(
        mg_dir,
        tree_newick=tree_newick,
        ploidy_path=ploidy_path if ploidy_path.is_file() else None,
        spanning_coll_dir=coll_dir if coll_dir.is_dir() else None,
        bed_dir=beds_dir if beds_dir.is_dir() else None,
        config=cfg,
    )
    node_stats: dict[str, Any] = {}
    for nid, k_node in sorted(res.nodes.items()):
        n_car = len(k_node.chromosomes)
        n_single = sum(1 for ch in k_node.chromosomes if len(ch.msu_order) == 1)
        node_stats[nid] = {
            "n_car": n_car,
            "n_non_singleton_car": n_car - n_single,
            "n_singleton_car": n_single,
            "n_blocks": sum(len(ch.msu_order) for ch in k_node.chromosomes),
        }
    target_info = node_stats.get(target_node, {"status": "missing_node"})
    return res, {
        "target_node": target_node,
        "target_stats": target_info,
        "n_macroblocks": len(res.msus),
        "basal_outgroups": list(res.meta.get("basal_outgroups", [])),
        "all_nodes": node_stats,
    }


def _audit_multi_outgroup(
    kar_res: Any,
    mg_dir: Path,
    coll_dir: Path,
    beds_dir: Path,
    tree: TreeNode,
    spec: PanelSpec,
) -> dict[str, Any]:
    """Compare legacy spanning corroboration vs clade-aware multi-outgroup polarization."""
    atoms_path = mg_dir / "atoms.tsv"
    if not atoms_path.is_file():
        atoms_path = mg_dir / "atoms.tsv.gz"
    if not atoms_path.is_file() or not coll_dir.is_dir():
        return {"status": "missing_inputs"}

    atoms = _read_tsv(atoms_path)
    fam_to_blk: dict[str, str] = {}
    for msu in kar_res.msus:
        bid = str(msu["msu_id"])
        for aid in msu["atom_ids"]:
            fam_to_blk[str(aid)] = bid

    valid_by_loc: dict[tuple[str, str], set[str]] = defaultdict(set)
    ori_by_loc: dict[tuple[str, str], dict[str, str]] = defaultdict(dict)
    candidate_pairs: set[frozenset[str]] = set()
    for genome, k_node in sorted(kar_res.nodes.items()):
        if getattr(k_node, "kind", "") != "leaf":
            continue
        for ch_view in k_node.chromosomes:
            loc = (str(genome), str(ch_view.chr_id))
            seq = [
                (str(blk.msu_id), str(blk.orientation))
                for blk in ch_view.blocks
                if blk.status == "present"
                and blk.msu_id
                and blk.msu_id != "unknown"
                and blk.orientation in {"+", "-"}
            ]
            for bid, ori in seq:
                valid_by_loc[loc].add(bid)
                ori_by_loc[loc][bid] = ori
            for (b1, _), (b2, _) in zip(seq, seq[1:]):
                if b1 != b2:
                    candidate_pairs.add(frozenset((b1, b2)))

    panel_genomes = {str(r["genome"]) for r in atoms}
    node_reports: dict[str, Any] = {}
    for target in spec.polarization_nodes:
        try:
            clades = node_relative_outgroup_clades(tree, target, panel_genomes)
        except ValueError:
            node_reports[target] = {"status": "node_absent_from_tree"}
            continue
        outgroup_set = {g for c in clades for g in c["leaves"]}
        if not outgroup_set:
            node_reports[target] = {"status": "no_outgroups"}
            continue
        ingroup_set = panel_genomes - outgroup_set - set(spec.recent_polyploid_or_draft_genomes)
        if not ingroup_set:
            ingroup_set = panel_genomes - outgroup_set
        seed_map = {og: set(ingroup_set) for og in sorted(outgroup_set)}

        # Legacy single-pass spanning corroboration
        _, leg_audit = _spanning_outgroup_corroboration(
            coll_dir,
            atoms,
            fam_to_blk,
            dict(valid_by_loc),
            candidate_pairs,
            outgroup_set,
            block_ori_by_loc=dict(ori_by_loc),
            seed_genomes_by_outgroup=seed_map,
            bed_dirs=[beds_dir] if beds_dir.is_dir() else None,
        )
        raw_by_og = {
            og: [((j[0][0], j[0][1]), (j[1][0], j[1][1])) for j in joins]
            for og, joins in leg_audit.get("corroborated_directed_by_outgroup", {}).items()
        }
        unassessed = leg_audit.get("outgroups_without_coll", [])
        pol_clade_q1 = polarize_multi_outgroup_adjacencies(
            raw_by_og,
            spanning_hits_list=leg_audit.get("hits", []),
            tree=tree,
            target_node=target,
            all_outgroups=outgroup_set,
            unassessed_outgroups=unassessed,
            config=MultiOutgroupPolarizationConfig(
                voting_mode="clade",
                min_supporting_clades=1,
                conflict_margin_ratio=0.70,
            ),
        )
        pol_clade_q2 = polarize_multi_outgroup_adjacencies(
            raw_by_og,
            spanning_hits_list=leg_audit.get("hits", []),
            tree=tree,
            target_node=target,
            all_outgroups=outgroup_set,
            unassessed_outgroups=unassessed,
            config=MultiOutgroupPolarizationConfig(
                voting_mode="clade",
                min_supporting_clades=2,
                conflict_margin_ratio=0.70,
            ),
        )
        node_reports[target] = {
            "status": "evaluated",
            "outgroup_clades": clades,
            "legacy_n_corroborated_directed": len(leg_audit.get("corroborated_directed", [])),
            "clade_q1_summary": pol_clade_q1.summary,
            "clade_q2_summary": pol_clade_q2.summary,
            "n_conflicts_resolved_as_ambiguous": len(pol_clade_q1.ambiguous_joins),
        }
    return {"status": "evaluated", "nodes": node_reports}


def _audit_wgd_folding(
    kar_res: Any,
    mg_dir: Path,
    panel: Panel,
    coll_dir: Path,
    blast_dir: Path,
    ks_index: dict[Any, float] | None,
    spec: PanelSpec,
) -> dict[str, Any]:
    """Run legacy vs deepened ancient-polyploid wgd_folding and check determinism."""
    if spec.target_node not in kar_res.nodes:
        return {"status": "target_node_absent"}
    atoms_path = mg_dir / "atoms.tsv"
    if not atoms_path.is_file():
        atoms_path = mg_dir / "atoms.tsv.gz"
    if not atoms_path.is_file():
        return {"status": "missing_atoms"}

    atoms = _read_tsv(atoms_path)
    g2b = gene_to_block_from_atoms(atoms, kar_res.msus)
    labels = sorted(panel.genomes)
    self_blocks, _ = _load_coll_blocks(coll_dir, panel, labels, self_only=True)

    # Optionally enrich with intrachromosomal off-diagonal self-synteny when self-BLAST is cached.
    n_intrachrom_blocks = 0
    if blast_dir.is_dir():
        for g in labels:
            if g in spec.basal_outgroup_genomes:
                continue
            for cand_name in (f"{g}__{g}.tsv", f"{g}__{g}.blast", f"{g}__{g}.outfmt6"):
                bp = blast_dir / cand_name
                if bp.is_file():
                    ss = scan_intrachromosomal_self_synteny(
                        panel,
                        bp,
                        g,
                        config=SelfSyntenyConfig(min_gap=50, min_anchors=5),
                        ks_index=ks_index,
                    )
                    self_blocks.extend(ss.blocks)
                    n_intrachrom_blocks += len(ss.blocks)
                    break

    target_node_obj = kar_res.nodes[spec.target_node]
    ks_min, ks_max = spec.default_fold_ks_window or (None, None)

    legacy_cfg = PreWGDFoldConfig(
        ks_min=ks_min if ks_index else None,
        ks_max=ks_max if ks_index else None,
        min_paralog_anchors=spec.min_fold_anchors,
        min_supporting_genomes=spec.min_fold_genomes,
    )
    deep_cfg = PreWGDFoldConfig.ancient_polyploid(
        ks_min=None,
        ks_max=None,
        exclude_genomes=spec.basal_outgroup_genomes,
        downweight_genomes=spec.recent_polyploid_or_draft_genomes,
        min_paralog_anchors=spec.min_fold_anchors,
        min_supporting_genomes=spec.min_fold_genomes,
        max_group_size=6,
    )

    res_legacy = fold_pre_wgd_protochromosomes(
        target_node_obj,
        g2b,
        self_blocks,
        ks_index=ks_index,
        config=legacy_cfg,
        node_id=spec.target_node,
        panel=panel,
    )
    res_deep_1 = fold_pre_wgd_protochromosomes(
        target_node_obj,
        g2b,
        self_blocks,
        ks_index=ks_index,
        config=deep_cfg,
        node_id=spec.target_node,
        panel=panel,
    )
    res_deep_2 = fold_pre_wgd_protochromosomes(
        target_node_obj,
        g2b,
        self_blocks,
        ks_index=ks_index,
        config=deep_cfg,
        node_id=spec.target_node,
        panel=panel,
    )
    h1 = hashlib.sha256(json.dumps(res_deep_1.to_dict(), sort_keys=True).encode("utf-8")).hexdigest()
    h2 = hashlib.sha256(json.dumps(res_deep_2.to_dict(), sort_keys=True).encode("utf-8")).hexdigest()

    return {
        "status": "evaluated",
        "ks_status": "loaded" if ks_index else "unknown",
        "n_self_coll_blocks": len(self_blocks) - n_intrachrom_blocks,
        "n_intrachromosomal_self_blocks": n_intrachrom_blocks,
        "determinism_sha256_equal": h1 == h2,
        "deep_result_sha256": h1,
        "legacy_summary": res_legacy.summary,
        "deep_summary": res_deep_1.summary,
        "deep_groups": [g.to_dict() for g in res_deep_1.groups],
        "deep_unresolved_ties": res_deep_1.unresolved_ties,
    }


def _portable_path(
    path: Path | str,
    *,
    cache_dir: Path | None = None,
    bench_dir_name: str | None = None,
    bench_data_root: Path | None = None,
) -> str:
    """Render ``path`` as a repo-relative or ``<PANCAKE_DATA_ROOT>/...`` portable string."""
    p = Path(path).expanduser()
    try:
        resolved = p.resolve()
    except OSError:
        resolved = p
    try:
        return resolved.relative_to(REPO.resolve()).as_posix()
    except ValueError:
        pass
    if cache_dir is not None and bench_dir_name:
        try:
            rel = resolved.relative_to(cache_dir.resolve()).as_posix()
            return (
                f"<PANCAKE_DATA_ROOT>/{bench_dir_name}"
                if rel == "."
                else f"<PANCAKE_DATA_ROOT>/{bench_dir_name}/{rel}"
            )
        except ValueError:
            pass
    root_candidates: list[Path] = []
    if bench_data_root is not None:
        root_candidates.append(bench_data_root.expanduser().resolve())
    for var in (
        "PANCAKE_DATA_ROOT",
        "PANCAKE_EXTERNAL_ROOT",
        "PANCAKE_BENCH_DATA",
        "PANCAKE_BENCH_STORAGE",
    ):
        if raw := os.environ.get(var):
            root_candidates.append(Path(raw).expanduser().resolve())
    for root in root_candidates:
        try:
            rel = resolved.relative_to(root).as_posix()
            return "<PANCAKE_DATA_ROOT>" if rel == "." else f"<PANCAKE_DATA_ROOT>/{rel}"
        except ValueError:
            continue
    return f"<EXTERNAL>/{resolved.name}"


def _sanitize_ks_audit(
    audit: dict[str, Any],
    *,
    cache_dir: Path,
    bench_dir_name: str,
) -> dict[str, Any]:
    out = dict(audit)
    if isinstance(out.get("sources"), dict):
        out["sources"] = {
            str(k): _portable_path(v, cache_dir=cache_dir, bench_dir_name=bench_dir_name)
            for k, v in sorted(out["sources"].items())
        }
    return out


def _run_use_ks_multigenome(
    panel: Panel,
    coll_dir: Path,
    tree_path: Path,
    ploidy_path: Path,
    ks_index: dict[Any, float] | None,
    cds_paths: dict[str, Path] | None,
    out_dir: Path,
    *,
    cache_dir: Path,
    bench_dir_name: str,
) -> dict[str, Any]:
    """Run multigenome with frozen protocol + ``use_ks=True`` into ``out_dir``."""
    if not ks_index and not cds_paths:
        return {"status": "unknown", "reason": "no_ks_tables_or_cds_available"}
    if not PROTOCOL_PATH.is_file():
        return {
            "status": "missing_protocol",
            "path": _portable_path(PROTOCOL_PATH),
        }

    labels = sorted(panel.genomes)
    blocks, pairs = _load_coll_blocks(coll_dir, panel, labels, self_only=False)
    proto = json.loads(PROTOCOL_PATH.read_text(encoding="utf-8"))
    frozen = proto["parameters"]["frozen"]
    params = {k: frozen[k] for k in FROZEN_KEYS if k in frozen}
    tree_newick = tree_path.read_text(encoding="utf-8").strip()
    epochs = _load_copy_epochs(ploidy_path, labels)

    out_dir.mkdir(parents=True, exist_ok=True)
    result = run_multigenome(
        panel=panel,
        blocks=blocks,
        provided_pairs=pairs,
        min_block_density=0.5,
        block_filter="orthology_quota",
        require_self=True,
        allow_copies=True,
        copy_genomes=labels,
        copy_epochs=epochs,
        tree_newick=tree_newick,
        tree_weighting="off",
        isolate_basal_outgroups=True,
        use_ks=True,
        ks_index=ks_index if ks_index else None,
        cds_paths=None if ks_index else cds_paths,
        cut_rule="backbone",
        min_segment_columns=8,
        release_block_anchors=True,
        outdir=out_dir,
        **params,
    )
    adj = result.export_adjacency(channel="plain")
    write_adjacency_export(adj, out_dir / "adjacency_plain")
    ks_profile_audit = (getattr(result.profile.model, "audit", None) or {}).get("ks", {})
    ks_block_filter_strat = (result.block_filter_audit or {}).get("ks_stratification", [])
    return {
        "status": "evaluated",
        "out_dir": _portable_path(
            out_dir, cache_dir=cache_dir, bench_dir_name=bench_dir_name
        ),
        "n_families": len(result.atoms.families),
        "ks_audit": _sanitize_ks_audit(
            ks_profile_audit,
            cache_dir=cache_dir,
            bench_dir_name=bench_dir_name,
        ),
        "block_filter_ks_stratification": ks_block_filter_strat,
    }


def evaluate_panel(
    spec: PanelSpec,
    *,
    cache_dir: Path,
    work_dir: Path,
    modes: set[str],
    dry_run: bool = False,
    bench_data_root: Path | None = None,
) -> dict[str, Any]:
    """Run requested ablation modes for one benchmark panel."""
    t0 = time.time()
    bench_dir = BENCH_ROOT / spec.bench_dir_name
    tree_path = bench_dir / spec.tree_rel
    ploidy_path = bench_dir / spec.ploidy_rel
    beds_dir = cache_dir / "beds"
    coll_dir = cache_dir / "coll"
    blast_dir = cache_dir / "blast"
    ks_dir = cache_dir / "ks"
    cds_dir = cache_dir / "cds"
    cached_mg = _find_cached_mg_dir(cache_dir, spec)

    layout = {
        "panel_id": spec.panel_id,
        "bench_dir": _portable_path(bench_dir),
        "cache_dir": _portable_path(
            cache_dir,
            cache_dir=cache_dir,
            bench_dir_name=spec.bench_dir_name,
            bench_data_root=bench_data_root,
        ),
        "tree_present": tree_path.is_file(),
        "ploidy_present": ploidy_path.is_file(),
        "beds_present": beds_dir.is_dir(),
        "coll_present": coll_dir.is_dir(),
        "blast_present": blast_dir.is_dir(),
        "ks_dir_present": ks_dir.is_dir(),
        "cds_dir_present": cds_dir.is_dir(),
        "cached_mg_dir": (
            _portable_path(
                cached_mg,
                cache_dir=cache_dir,
                bench_dir_name=spec.bench_dir_name,
                bench_data_root=bench_data_root,
            )
            if cached_mg is not None
            else "missing"
        ),
    }
    if dry_run:
        return {"status": "dry_run", "layout": layout}

    if not (tree_path.is_file() and beds_dir.is_dir() and coll_dir.is_dir() and cached_mg is not None):
        return {
            "status": "missing_inputs",
            "layout": layout,
            "note": (
                "Required benchmark cache inputs are absent; pass --bench-data-root or "
                f"set {spec.env_cache_var} to run this panel."
            ),
        }

    tree = TreeNode.from_newick(tree_path.read_text(encoding="utf-8").strip())
    labels = sorted(n.name for n in tree.traverse("preorder") if n.is_leaf())
    panel = _load_panel_from_beds(beds_dir, labels)

    ks_files = _discover_ks_files(ks_dir, labels)
    cds_files = _discover_cds_files(cds_dir, labels)
    ks_index = load_ks_index(ks_files, panel=panel) if ks_files else None

    report: dict[str, Any] = {
        "status": "evaluated",
        "layout": layout,
        "n_genomes": len(labels),
        "ks_input_status": (
            "precomputed_tsv" if ks_files else "cds_available" if cds_files else "unknown"
        ),
        "n_ks_tables": len(ks_files),
        "n_ks_pairs_loaded": len(ks_index) if ks_index else 0,
        "modes": {},
    }

    baseline_kar = None
    if modes & {"baseline", "multi_outgroup", "wgd_folding", "combined"}:
        baseline_kar, base_sum = _run_kar_summary(
            cached_mg,
            tree_path=tree_path,
            ploidy_path=ploidy_path,
            coll_dir=coll_dir,
            beds_dir=beds_dir,
            target_node=spec.target_node,
        )
        if "baseline" in modes:
            report["modes"]["baseline"] = base_sum

    if "multi_outgroup" in modes and baseline_kar is not None:
        report["modes"]["multi_outgroup"] = _audit_multi_outgroup(
            baseline_kar, cached_mg, coll_dir, beds_dir, tree, spec
        )

    if "wgd_folding" in modes and baseline_kar is not None:
        report["modes"]["wgd_folding"] = _audit_wgd_folding(
            baseline_kar, cached_mg, panel, coll_dir, blast_dir, ks_index, spec
        )

    ks_mg_dir: Path | None = None
    ks_kar = None
    if modes & {"use_ks", "combined"}:
        ks_out = work_dir / f"{spec.panel_id}_multigenome_use_ks"
        ks_mg_rep = _run_use_ks_multigenome(
            panel,
            coll_dir,
            tree_path,
            ploidy_path,
            ks_index=ks_index,
            cds_paths=cds_files or None,
            out_dir=ks_out,
            cache_dir=cache_dir,
            bench_dir_name=spec.bench_dir_name,
        )
        if ks_mg_rep.get("status") == "evaluated":
            ks_mg_dir = ks_out
            ks_kar, ks_kar_sum = _run_kar_summary(
                ks_mg_dir,
                tree_path=tree_path,
                ploidy_path=ploidy_path,
                coll_dir=coll_dir,
                beds_dir=beds_dir,
                target_node=spec.target_node,
            )
            ks_mg_rep["karyotype_summary"] = ks_kar_sum
        if "use_ks" in modes:
            report["modes"]["use_ks"] = ks_mg_rep

    if "combined" in modes:
        active_mg = ks_mg_dir if ks_mg_dir is not None else cached_mg
        active_kar = ks_kar if ks_kar is not None else baseline_kar
        assert active_kar is not None
        report["modes"]["combined"] = {
            "upstream_source": "use_ks" if ks_mg_dir is not None else "baseline_no_ks",
            "multi_outgroup": _audit_multi_outgroup(
                active_kar, active_mg, coll_dir, beds_dir, tree, spec
            ),
            "wgd_folding": _audit_wgd_folding(
                active_kar, active_mg, panel, coll_dir, blast_dir, ks_index, spec
            ),
        }

    report["elapsed_seconds"] = round(time.time() - t0, 2)
    return report


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--panels",
        nargs="+",
        choices=sorted(PANEL_SPECS),
        default=["legume", "grass", "sunflower"],
        help="Benchmark panels to evaluate (default: legume grass sunflower).",
    )
    parser.add_argument(
        "--modes",
        nargs="+",
        choices=("baseline", "use_ks", "multi_outgroup", "wgd_folding", "combined"),
        default=["baseline", "use_ks", "multi_outgroup", "wgd_folding", "combined"],
        help="Ablation modes to execute.",
    )
    parser.add_argument(
        "--data-root",
        "--bench-data-root",
        dest="bench_data_root",
        type=Path,
        default=None,
        help="Root directory holding benchmark cache folders (overrides PANCAKE_DATA_ROOT).",
    )
    parser.add_argument("--legume-cache", type=Path, default=None)
    parser.add_argument("--grass-cache", type=Path, default=None)
    parser.add_argument("--sunflower-cache", type=Path, default=None)
    parser.add_argument(
        "--work-dir",
        type=Path,
        default=BENCH_ROOT / "results" / "ablations" / "wgd_folding_work",
        help="Scratch directory for use_ks multigenome runs.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=BENCH_ROOT / "results" / "ablations" / "wgd_folding_ablation_report.json",
        help="Output JSON report path.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Inspect resolved paths and input availability without running pipelines.",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    explicit_map = {
        "legume": args.legume_cache,
        "grass": args.grass_cache,
        "sunflower": args.sunflower_cache,
    }
    mode_set = set(args.modes)
    results: dict[str, Any] = {
        "ablation": "wgd_folding_and_outgroup_ablation",
        "modes_requested": sorted(mode_set),
        "panels": {},
    }
    for pid in args.panels:
        spec = PANEL_SPECS[pid]
        cache_dir = resolve_panel_cache(
            spec,
            explicit_cache=explicit_map.get(pid),
            bench_data_root=args.bench_data_root,
        )
        results["panels"][pid] = evaluate_panel(
            spec,
            cache_dir=cache_dir,
            work_dir=args.work_dir,
            modes=mode_set,
            dry_run=args.dry_run,
            bench_data_root=args.bench_data_root,
        )

    if not args.dry_run:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
        print(f"Wrote ablation report: {args.out}", flush=True)
    else:
        print(json.dumps(results, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
