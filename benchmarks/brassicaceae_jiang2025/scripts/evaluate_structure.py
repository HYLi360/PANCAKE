#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Evaluate contiguous reconstruction against Jiang 2025 public ancestral structures."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import statistics
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
BENCH = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.ancestral import (  # noqa: E402
    KaryotypeConfig,
    canonical_directed_adjacency,
    directed_adjacencies_from_oriented,
    reconstruct_contiguous_karyotypes,
)
from pancake.sim.tree import TreeNode  # noqa: E402

REFERENCE_URL = "https://github.com/SunPengChuan/Ancestral_Brassicaceae_Karyotype"
CODE_TO_GENOME = {
    "aly1s": "Arabidopsis_lyrata",
    "ath1s": "Arabidopsis_thaliana",
    "bst1s": "Boechera_stricta",
    "chi1s": "Camelina_hispida",
    "chi2s": "Cardamine_hirsuta",
    "cla1s": "Crucihimalaya_lasiocarpa",
    "cne1s": "Camelina_neglecta",
    "cru1s": "Capsella_rubella",
    "esa1s": "Eutrema_salsugineum",
    "iin1s": "Isatis_indigotica",
    "mpy1s": "Megadenia_pygmaea",
    "tar1s": "Thlaspi_arvense",
}
def resolve_reference_nodes(tree_newick: str) -> tuple[dict[str, tuple[str, str]], dict[str, tuple[str, str]]]:
    """Resolve Jiang 2025 reference ancestors purely by extant-leaf clade MRCA.

    Works identically on anonymous (neutral ``N01..``) and named Newick trees
    without relying on any pre-baked literature labels in the input species tree.
    """
    root = TreeNode.from_newick(tree_newick).ensure_node_names()
    leaf_by_name = {n.name: n for n in root.iter_leaves()}

    def mrca(taxa: list[str]) -> TreeNode | None:
        present = [leaf_by_name[t] for t in taxa if t in leaf_by_name]
        return root.get_common_ancestor(*present) if len(present) >= 2 else None

    def clade_leaves(node: TreeNode) -> set[str]:
        return {lf.name for lf in node.iter_leaves()}

    # ACBK: MRCA of Camelinodae (A. thaliana) and Brassicodae (T. arvense)
    acbk = mrca(["Arabidopsis_thaliana", "Thlaspi_arvense"])
    # AKI: MRCA of Cardamineae (C. hirsuta) and Arabidopsideae (A. thaliana)
    aki = mrca(["Cardamine_hirsuta", "Arabidopsis_thaliana"])
    # tAKI: MRCA of Erysimeae + Camelineae + Arabidopsideae when Cardamine is outside it;
    # otherwise falls back to MRCA(Capsella, Arabidopsis) as shared_scope on legacy trees
    taki_full = mrca(["Erysimum_cheiranthoides", "Capsella_rubella", "Arabidopsis_thaliana"])
    if taki_full is not None and "Cardamine_hirsuta" not in clade_leaves(taki_full):
        taki_pair = (taki_full.name, "exact")
        aki_scope = "exact"
    else:
        taki_sub = mrca(["Capsella_rubella", "Arabidopsis_thaliana"])
        taki_pair = (taki_sub.name, "shared_scope") if taki_sub is not None else ("unknown", "unknown")
        aki_scope = "shared_scope"
    # AKII: MRCA of Brassicodae representatives
    akii = mrca(["Thlaspi_arvense", "Isatis_indigotica", "Eutrema_salsugineum"])
    # preAKII: MRCA of Heliophilodae (Megadenia) + Brassicodae (Thlaspi) when Camelinodae
    # is outside it (true nuclear tree); otherwise falls back to legacy approximate node
    preakii_exact = mrca(["Megadenia_pygmaea", "Thlaspi_arvense"])
    if preakii_exact is not None and "Arabidopsis_thaliana" not in clade_leaves(preakii_exact):
        preakii_pair = (preakii_exact.name, "exact")
    else:
        legacy_pre = mrca(["Arabis_alpina", "Arabidopsis_thaliana", "Thlaspi_arvense"])
        preakii_pair = (legacy_pre.name, "approximate") if legacy_pre is not None else ("unknown", "unknown")

    ref_nodes = {
        "ACBK": (acbk.name, "exact") if acbk is not None else ("unknown", "unknown"),
        "AKI": (aki.name, aki_scope) if aki is not None else ("unknown", "unknown"),
        "tAKI": taki_pair,
        "AKII": (akii.name, "exact") if akii is not None else ("unknown", "unknown"),
        "preAKII": preakii_pair,
    }
    camelina = mrca(["Camelina_laxa", "Camelina_neglecta", "Camelina_hispida"]) or mrca(
        ["Camelina_neglecta", "Camelina_hispida"]
    )
    event_nodes = {
        **ref_nodes,
        "Arabidopsis thaliana": ("Arabidopsis_thaliana", "exact"),
        "Camelina": (camelina.name, "exact") if camelina is not None else ("unknown", "unknown"),
    }
    return ref_nodes, event_nodes


REFERENCE_NODES = {
    "ACBK": ("ACBK", "exact"),
    "AKI": ("Camelinodae", "shared_scope"),
    "tAKI": ("Camelineae_Arabidopsideae", "shared_scope"),
    "AKII": ("Brassicodae", "exact"),
    "preAKII": ("Core_L1_L4", "approximate"),
}
EVENT_NODES = {
    **REFERENCE_NODES,
    "Arabidopsis thaliana": ("Arabidopsis_thaliana", "exact"),
    "Camelina": ("Camelina", "exact"),
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, fields: list[str], rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def gene_pair(value) -> tuple[str, str]:
    return (value[0], value[1]) if isinstance(value, list) else tuple(value)


def code_of(alias: str) -> str | None:
    return next((code for code in sorted(CODE_TO_GENOME, key=len, reverse=True) if alias.startswith(code)), None)


def load_bed(path: Path) -> list[dict[str, str]]:
    return read_tsv(path)


def build_alias_crosswalk(
    reference_dir: Path,
    alias_bed_dir: Path,
    bed_dir: Path,
    source_bed_dir: Path | None = None,
) -> tuple[dict[tuple[str, str], tuple[str, str]], dict[tuple[str, str], str]]:
    ancestors = reference_dir / "ancestors"
    mapped: dict[tuple[str, str], tuple[str, str]] = {}
    statuses: dict[tuple[str, str], str] = {}
    for code, genome in sorted(CODE_TO_GENOME.items()):
        current_path = bed_dir / f"{genome}.bed"
        source_path = (source_bed_dir or bed_dir) / f"{genome}.bed"
        if not current_path.is_file() or not source_path.is_file():
            continue
        current_rows = load_bed(current_path)
        source_rows = current_rows if source_path == current_path else load_bed(source_path)
        current_ids = {row["gene_id"] for row in current_rows}
        source_by_id = {row["gene_id"]: row for row in source_rows}
        by_locus: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
        for row in current_rows:
            by_locus[(row["chr"], row["strand"])].append(row)

        def representative(gene_id: str) -> str | None:
            if gene_id in current_ids:
                return gene_id
            source = source_by_id.get(gene_id)
            if source is None:
                return None
            start, end = int(source["start"]), int(source["end"])
            overlaps = [
                row["gene_id"]
                for row in by_locus[(source["chr"], source["strand"])]
                if int(row["start"]) < end and start < int(row["end"])
            ]
            return overlaps[0] if len(overlaps) == 1 else None

        native: dict[str, set[str]] = defaultdict(set)
        for path in sorted(ancestors.glob(f"*/{code}.gff")):
            with path.open(encoding="utf-8") as handle:
                for line in handle:
                    fields = line.rstrip("\n").split("\t")
                    if len(fields) < 7:
                        continue
                    alias, native_id = fields[1], fields[-1]
                    candidates = {native_id}
                    if code == "mpy1s":
                        candidates.add(native_id.replace("GWHTANWB", "GWHPANWB"))
                    native[alias].update(candidate for candidate in candidates if candidate in source_by_id)

        coordinate: dict[str, set[str]] = defaultdict(set)
        alias_path = alias_bed_dir / f"{code}.bed"
        if alias_path.is_file():
            exact_index: dict[tuple[str, str, str], set[str]] = defaultdict(set)
            start_index: dict[tuple[str, str], set[str]] = defaultdict(set)
            for row in source_rows:
                exact_index[(row["start"], row["end"], row["strand"])].add(row["gene_id"])
                start_index[(row["start"], row["strand"])].add(row["gene_id"])
            for row in load_bed(alias_path):
                exact = exact_index.get((row["start"], row["end"], row["strand"]), set())
                if len(exact) == 1:
                    coordinate[row["gene_id"]].update(exact)
                    continue
                start = start_index.get((row["start"], row["strand"]), set())
                if len(start) == 1:
                    coordinate[row["gene_id"]].update(start)

        aliases = set(native) | set(coordinate)
        for path in sorted(ancestors.glob("*/*.gff")):
            if path.stem in CODE_TO_GENOME or path.stem in {"all", "Figure"}:
                continue
            with path.open(encoding="utf-8") as handle:
                for line in handle:
                    fields = line.rstrip("\n").split("\t")
                    if len(fields) >= 7 and fields[-1].startswith(code):
                        aliases.add(fields[-1])
        for alias in sorted(aliases):
            source_candidates = native.get(alias, set()) | coordinate.get(alias, set())
            candidates = {
                representative_id
                for gene_id in source_candidates
                if (representative_id := representative(gene_id)) is not None
            }
            key = (code, alias)
            if len(candidates) == 1:
                mapped[key] = (genome, next(iter(candidates)))
                if native.get(alias) and coordinate.get(alias):
                    statuses[key] = "mapped_native_and_coordinate"
                elif native.get(alias):
                    statuses[key] = "mapped_native"
                else:
                    statuses[key] = "mapped_coordinate"
            elif candidates:
                statuses[key] = "ambiguous"
            else:
                statuses[key] = "unknown"
    return mapped, statuses


def load_model_occurrences(result, run_dir: Path) -> tuple[dict[tuple[str, str], list[dict]], dict[str, dict[str, int]]]:
    atom_to_block = {
        atom_id: record["msu_id"]
        for record in result.msus
        for atom_id in record["atom_ids"]
    }
    atom_rank = {
        record["msu_id"]: {atom_id: rank for rank, atom_id in enumerate(record["atom_ids"])}
        for record in result.msus
    }
    occurrences: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in read_tsv(run_dir / "atoms.tsv"):
        block_id = atom_to_block.get(row["atom_id"], "unknown")
        for value in json.loads(row["genes"]):
            occurrences[gene_pair(value)].append({
                "atom_id": row["atom_id"],
                "block_id": block_id,
                "orientation": row["orientation"],
            })
    return occurrences, atom_rank


def load_reference_genes(
    reference_name: str,
    reference_dir: Path,
    crosswalk: dict[tuple[str, str], tuple[str, str]],
    mapping_status: dict[tuple[str, str], str],
) -> list[dict]:
    path = reference_dir / "ancestors" / reference_name / f"{reference_name}.gff"
    genes = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 7:
                continue
            alias = fields[-1]
            code = code_of(alias)
            crosswalk_key = (code, alias) if code else None
            genes.append({
                "reference_gene_id": fields[1],
                "reference_chr": fields[0],
                "reference_order": int(fields[5]),
                "alias": alias,
                "genome_code": code or "unknown",
                "current_gene": crosswalk.get(crosswalk_key),
                "mapping_status": mapping_status.get(crosswalk_key, "unknown"),
            })
    return genes


def reference_adjacency_identity(reference_name: str, left: dict, right: dict) -> tuple[str, str]:
    record = [
        reference_name, left["reference_chr"], left["reference_gene_id"],
        right["reference_gene_id"], left["reference_order"], right["reference_order"],
    ]
    normalized = json.dumps(record, ensure_ascii=False, separators=(",", ":"))
    digest = hashlib.sha256(normalized.encode("utf-8")).hexdigest()[:16]
    label = (
        f"{reference_name}/{left['reference_chr']}:"
        f"{left['reference_order']}-{right['reference_order']}"
    )
    return f"RA{digest}", label


def orientation_by_block(
    genes: list[dict],
    occurrences: dict[tuple[str, str], list[dict]],
    atom_rank: dict[str, dict[str, int]],
) -> dict[tuple[str, str], str]:
    points: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
    for gene in genes:
        block_id = gene.get("node_block", "unknown")
        if block_id == "unknown" or not gene["current_gene"]:
            continue
        ranks = {
            atom_rank[block_id][occ["atom_id"]]
            for occ in occurrences[gene["current_gene"]]
            if occ["block_id"] == block_id and occ["atom_id"] in atom_rank[block_id]
        }
        if len(ranks) == 1:
            points[(block_id, gene["reference_chr"])].append((gene["reference_order"], next(iter(ranks))))
    orientations = {}
    for key, values in points.items():
        if len(values) < 2 or len({rank for _, rank in values}) < 2:
            orientations[key] = "unknown"
            continue
        values.sort()
        try:
            correlation = statistics.correlation([x for x, _ in values], [y for _, y in values])
        except statistics.StatisticsError:
            orientations[key] = "unknown"
            continue
        orientations[key] = "+" if correlation > 0 else "-" if correlation < 0 else "unknown"
    return orientations


def adjacency_payload(adjacency) -> str:
    return "~".join(f"{block}:{end}" for block, end in adjacency)


def evaluate_reference(
    reference_name: str,
    result,
    reference_dir: Path,
    crosswalk,
    mapping_status,
    occurrences,
    atom_rank,
) -> tuple[dict, list[dict], list[dict], list[dict]]:
    node_id, node_scope = REFERENCE_NODES[reference_name]
    node = result.nodes[node_id]
    state = result.nodes_result.nodes[node_id]
    node_blocks = {block for chromosome in node.chromosomes for block in chromosome.msu_order}
    genes = load_reference_genes(reference_name, reference_dir, crosswalk, mapping_status)
    block_votes: dict[str, Counter] = defaultdict(Counter)
    for gene in genes:
        key = gene["current_gene"]
        if key is None:
            gene["status"] = "unknown_mapping"
            gene["node_block"] = "unknown"
            continue
        all_blocks = {occ["block_id"] for occ in occurrences.get(key, ()) if occ["block_id"] != "unknown"}
        observed = all_blocks & node_blocks
        gene["all_blocks"] = sorted(all_blocks)
        if len(observed) == 1:
            gene["status"] = "covered"
            gene["node_block"] = next(iter(observed))
        elif observed:
            gene["status"] = "ambiguous_block"
            gene["node_block"] = "ambiguous"
        elif occurrences.get(key):
            gene["status"] = "not_in_node"
            gene["node_block"] = "unknown"
        else:
            gene["status"] = "not_retained"
            gene["node_block"] = "unknown"
        for block_id in observed:
            block_votes[block_id][gene["reference_chr"]] += 1

    chromosome_rows = []
    gap_rows = []
    for reference_chr in sorted({gene["reference_chr"] for gene in genes}, key=lambda value: int(value)):
        group = sorted((gene for gene in genes if gene["reference_chr"] == reference_chr), key=lambda gene: gene["reference_order"])
        counts = Counter(gene["status"] for gene in group)
        mappable = len(group) - counts["unknown_mapping"]
        covered = counts["covered"]
        blocks = []
        for block_id in sorted(node_blocks):
            votes = block_votes[block_id]
            if not votes[reference_chr]:
                continue
            blocks.append({
                "block_id": block_id,
                "n_anchors": votes[reference_chr],
                "purity": round(votes[reference_chr] / sum(votes.values()), 6),
                "labels": dict(sorted(votes.items())),
            })
        blocks.sort(key=lambda row: (-row["n_anchors"], row["block_id"]))
        chromosome_rows.append({
            "reference": reference_name,
            "node_id": node_id,
            "node_scope": node_scope,
            "reference_chr": reference_chr,
            "n_reference_genes": len(group),
            "n_mappable": mappable,
            "n_covered": covered,
            "coverage_of_mappable": round(covered / mappable, 6) if mappable else "unknown",
            "coverage_of_all_reference": round(covered / len(group), 6) if group else "unknown",
            "n_unknown_mapping": counts["unknown_mapping"],
            "n_not_retained": counts["not_retained"],
            "n_not_in_node": counts["not_in_node"],
            "n_ambiguous_block": counts["ambiguous_block"],
            "blocks": blocks,
        })
        run: list[dict] = []
        for gene in [*group, None]:
            category = (
                "end" if gene is None else
                "covered" if gene["status"] == "covered" else
                "unknown" if gene["status"] == "unknown_mapping" else
                "ambiguous" if gene["status"] == "ambiguous_block" else "gap"
            )
            if run and (gene is None or category != run[0]["category"]):
                if run[0]["category"] != "covered":
                    gap_rows.append({
                        "reference": reference_name,
                        "node_id": node_id,
                        "reference_chr": reference_chr,
                        "status": run[0]["category"],
                        "start_order": run[0]["reference_order"],
                        "end_order": run[-1]["reference_order"],
                        "n_genes": len(run),
                    })
                run = []
            if gene is not None:
                run.append({**gene, "category": category})
    for row in chromosome_rows:
        row["gap_runs"] = [gap for gap in gap_rows if gap["reference_chr"] == row["reference_chr"]]

    car_rows = []
    for index, chromosome in enumerate(node.chromosomes, start=1):
        votes = Counter()
        for block_id in chromosome.msu_order:
            votes.update(block_votes[block_id])
        total = sum(votes.values())
        dominant, dominant_count = (votes.most_common(1)[0] if votes else ("unknown", 0))
        car_rows.append({
            "reference": reference_name,
            "node_id": node_id,
            "node_scope": node_scope,
            "car_id": chromosome.chr_id,
            "car_index": index,
            "n_blocks": len(chromosome.msu_order),
            "block_ids": json.dumps(chromosome.msu_order),
            "n_anchors": total,
            "dominant_reference_chr": dominant,
            "purity": round(dominant_count / total, 6) if total else "unknown",
            "reference_labels": json.dumps(dict(sorted(votes.items()))),
            "status": "evaluable" if total else "unknown",
        })

    orientations = orientation_by_block(genes, occurrences, atom_rank)
    unsigned_reference = set()
    signed_reference = set()
    unsigned_reference_by_id = {}
    signed_reference_by_id = {}
    n_signed_unknown = 0
    observed_blocks = {gene["node_block"] for gene in genes if gene["status"] == "covered"}
    by_chr: dict[str, list[dict]] = defaultdict(list)
    for gene in genes:
        by_chr[gene["reference_chr"]].append(gene)
    for group in by_chr.values():
        group.sort(key=lambda gene: gene["reference_order"])
        for left, right in zip(group, group[1:]):
            if left["status"] != "covered" or right["status"] != "covered":
                continue
            b1, b2 = left["node_block"], right["node_block"]
            if b1 == b2:
                continue
            reference_adjacency_id, reference_adjacency_label = reference_adjacency_identity(
                reference_name, left, right,
            )
            unsigned_pair = frozenset((b1, b2))
            unsigned_reference.add(unsigned_pair)
            unsigned_reference_by_id[reference_adjacency_id] = unsigned_pair
            o1 = orientations.get((b1, left["reference_chr"]), "unknown")
            o2 = orientations.get((b2, right["reference_chr"]), "unknown")
            if o1 == "unknown" or o2 == "unknown":
                n_signed_unknown += 1
                continue
            e1 = (b1, "t" if o1 == "+" else "h")
            e2 = (b2, "h" if o2 == "+" else "t")
            signed_pair = canonical_directed_adjacency(e1, e2)
            signed_reference.add(signed_pair)
            signed_reference_by_id[reference_adjacency_id] = signed_pair

    model_signed = {
        adjacency for adjacency in state.directed_adjacencies
        if adjacency[0][0] in observed_blocks and adjacency[1][0] in observed_blocks
    }
    model_unsigned = {
        frozenset((adjacency[0][0], adjacency[1][0]))
        for adjacency in model_signed
    }
    adjacency_rows = []
    for reference_adjacency_id, adjacency in sorted(signed_reference_by_id.items()):
        in_model = adjacency in model_signed
        adjacency_rows.append({
            "reference": reference_name,
            "node_id": node_id,
            "mode": "signed",
            "reference_adjacency_id": reference_adjacency_id,
            "reference_adjacency_label": reference_adjacency_label,
            "adjacency": adjacency_payload(adjacency),
            "in_reference": True,
            "in_model": in_model,
            "status": "shared" if in_model else "reference_only",
        })
    for adjacency in sorted(model_signed - signed_reference):
        adjacency_rows.append({
            "reference": reference_name,
            "node_id": node_id,
            "mode": "signed",
            "reference_adjacency_id": "not_applicable",
            "reference_adjacency_label": "not_applicable",
            "adjacency": adjacency_payload(adjacency),
            "in_reference": False,
            "in_model": True,
            "status": "model_only",
        })
    for reference_adjacency_id, pair in sorted(unsigned_reference_by_id.items()):
        in_model = pair in model_unsigned
        adjacency_rows.append({
            "reference": reference_name,
            "node_id": node_id,
            "mode": "unsigned",
            "reference_adjacency_id": reference_adjacency_id,
            "reference_adjacency_label": reference_adjacency_label,
            "adjacency": "~".join(sorted(pair)),
            "in_reference": True,
            "in_model": in_model,
            "status": "shared" if in_model else "reference_only",
        })
    for pair in sorted(model_unsigned - unsigned_reference, key=lambda value: tuple(sorted(value))):
        adjacency_rows.append({
            "reference": reference_name,
            "node_id": node_id,
            "mode": "unsigned",
            "reference_adjacency_id": "not_applicable",
            "reference_adjacency_label": "not_applicable",
            "adjacency": "~".join(sorted(pair)),
            "in_reference": False,
            "in_model": True,
            "status": "model_only",
        })
    summary = {
        "reference": reference_name,
        "node_id": node_id,
        "node_scope": node_scope,
        "n_car": len(node.chromosomes),
        "n_reference_chromosomes": len(chromosome_rows),
        "n_proposed_adjacencies": len(state.proposed_directed_adjacencies),
        "n_accepted_adjacencies": len(state.directed_adjacencies),
        "n_adjacency_conflicts": len(state.adjacency_conflicts),
        "n_ambiguous": node.n_ambiguous,
        "reference_chromosomes": chromosome_rows,
        "car_purity": car_rows,
        "adjacency": {
            "n_signed_reference": len(signed_reference_by_id),
            "n_signed_model_comparable": len(model_signed),
            "n_signed_shared": sum(adjacency in model_signed for adjacency in signed_reference_by_id.values()),
            "n_signed_reference_only": sum(adjacency not in model_signed for adjacency in signed_reference_by_id.values()),
            "n_signed_model_only": len(model_signed - signed_reference),
            "n_signed_model_shared": len(signed_reference & model_signed),
            "n_signed_unknown": n_signed_unknown,
            "n_unsigned_reference": len(unsigned_reference_by_id),
            "n_unsigned_model_comparable": len(model_unsigned),
            "n_unsigned_shared": sum(pair in model_unsigned for pair in unsigned_reference_by_id.values()),
            "n_unsigned_reference_only": sum(pair not in model_unsigned for pair in unsigned_reference_by_id.values()),
            "n_unsigned_model_only": len(model_unsigned - unsigned_reference),
            "n_unsigned_model_shared": len(unsigned_reference & model_unsigned),
            "reference_adjacency_identity": "sha256(normalized_reference_record)[:16]",
            "model_only_interpretation": "unresolved_not_false_positive",
        },
    }
    return summary, chromosome_rows, car_rows, adjacency_rows


def marker_stage(key, occurrences, overlay_reasons, column_keys, raw_occurrences) -> str:
    if key is None:
        return "alias_unmapped"
    observed = occurrences.get(key, ())
    if any(occ["block_id"] != "unknown" for occ in observed):
        return "macroblock"
    if observed:
        return "atom_excluded"
    if key in overlay_reasons:
        return "overlay"
    if key in column_keys:
        return "column_only"
    if key in raw_occurrences:
        return "raw_block_only"
    return "not_observed_in_coll"


def evaluate_markers(
    manifest_path: Path,
    result,
    run_dir: Path,
    occurrences,
    crosswalk,
    mapping_status,
    structures: list[dict],
) -> tuple[list[dict], list[dict], dict]:
    markers = [row for row in read_tsv(manifest_path) if row["genome_code"] in CODE_TO_GENOME]
    target_keys = set()
    for row in markers:
        for side in ("left", "right"):
            key = (row["genome_code"], row[f"{side}_anchor_gene_id"])
            if key in crosswalk:
                target_keys.add(crosswalk[key])
    column_keys = set()
    with (run_dir / "columns.tsv").open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            for value in json.loads(row["seed_genes"]):
                key = gene_pair(value)
                if key in target_keys:
                    column_keys.add(key)
    overlay_reasons: dict[tuple[str, str], set[str]] = defaultdict(set)
    with (run_dir / "overlays.tsv").open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            for value in json.loads(row["genes"]):
                key = gene_pair(value)
                if key in target_keys:
                    overlay_reasons[key].add(row["reason"])
    raw_occurrences: dict[tuple[str, str], set[str]] = defaultdict(set)
    manifest = json.loads((run_dir / "run_manifest.json").read_text(encoding="utf-8"))
    for input_record in manifest["inputs"]:
        path = Path(input_record["path"])
        if path.suffix != ".coll" or not path.is_file():
            continue
        pair = path.stem.split("__")
        if len(pair) != 2:
            continue
        alignment = "unknown"
        with path.open(encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("#"):
                    alignment = line[1:].strip().split(":", 1)[0]
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 4:
                    continue
                for genome, gene in ((pair[0], fields[0]), (pair[1], fields[2])):
                    key = (genome, gene)
                    if key in target_keys:
                        raw_occurrences[key].add(f"{path.name}:{alignment}")

    output_rows = []
    for row in markers:
        out = {
            "reference_id": row["reference_id"],
            "event": row["event"],
            "event_type": row["event_type"],
            "trajectory_from": row["trajectory_from"],
            "trajectory_to": row["trajectory_to"],
            "mark": row["mark"],
            "genome_code": row["genome_code"],
            "genome": CODE_TO_GENOME[row["genome_code"]],
        }
        stages = []
        for side in ("left", "right"):
            alias_key = (row["genome_code"], row[f"{side}_anchor_gene_id"])
            key = crosswalk.get(alias_key)
            stage = marker_stage(key, occurrences, overlay_reasons, column_keys, raw_occurrences)
            stages.append(stage)
            block_ids = sorted({occ["block_id"] for occ in occurrences.get(key, ()) if occ["block_id"] != "unknown"}) if key else []
            atom_ids = sorted({occ["atom_id"] for occ in occurrences.get(key, ())}) if key else []
            out.update({
                f"{side}_alias": alias_key[1],
                f"{side}_mapping_status": mapping_status.get(alias_key, "unknown"),
                f"{side}_current_gene": key[1] if key else "unknown",
                f"{side}_stage": stage,
                f"{side}_raw_occurrences": json.dumps(sorted(raw_occurrences.get(key, ()))) if key else "[]",
                f"{side}_column_present": key in column_keys if key else "unknown",
                f"{side}_overlay_reasons": json.dumps(sorted(overlay_reasons.get(key, ()))) if key else "[]",
                f"{side}_atom_ids": json.dumps(atom_ids),
                f"{side}_block_ids": json.dumps(block_ids),
            })
        out["both_in_macroblocks"] = all(stage == "macroblock" for stage in stages)
        out["status"] = "evaluable" if all(stage != "alias_unmapped" for stage in stages) else "unknown"
        output_rows.append(out)

    event_rows = evaluate_key_events(result, markers, output_rows, structures)
    summary = {
        "n_rows": len(output_rows),
        "n_unknown_mapping": sum(row["status"] == "unknown" for row in output_rows),
        "n_evaluable": sum(row["status"] == "evaluable" for row in output_rows),
        "n_both_in_macroblocks": sum(row["both_in_macroblocks"] for row in output_rows),
        "side_stages": dict(sorted(Counter(row[f"{side}_stage"] for row in output_rows for side in ("left", "right")).items())),
    }
    return output_rows, event_rows, summary


def _normalized_model_event(event_payload: dict) -> dict | None:
    kind = event_payload["kind"].lower()
    if event_payload["source"] == "coupled":
        broken = sorted(tuple(sorted(pair)) for pair in event_payload.get("broken", []))
        gained = sorted(tuple(sorted(pair)) for pair in event_payload.get("gained", []))
    elif kind in {"rct", "inversion"}:
        before, _, after = event_payload.get("detail", "").partition(" -> ")
        broken = sorted(
            tuple(sorted((match[0], match[2])))
            for match in re.findall(r"(B\d+):([ht])~(B\d+):([ht])", before)
        )
        gained = sorted(
            tuple(sorted((match[0], match[2])))
            for match in re.findall(r"(B\d+):([ht])~(B\d+):([ht])", after)
        )
    elif kind == "fusion":
        broken, gained = [], [tuple(sorted(event_payload["families"]))]
    elif kind == "fission":
        broken, gained = [tuple(sorted(event_payload["families"]))], []
    else:
        return None
    return {
        "branch": event_payload["branch"],
        "kind": kind,
        "broken": [list(pair) for pair in broken],
        "gained": [list(pair) for pair in gained],
    }


def _dominant_reference_labels(structure: dict) -> dict[str, str | None]:
    votes: dict[str, Counter] = defaultdict(Counter)
    for chromosome in structure["reference_chromosomes"]:
        for block in chromosome["blocks"]:
            votes[block["block_id"]][chromosome["reference_chr"]] += block["n_anchors"]
    labels = {}
    for block_id, counter in votes.items():
        ranked = sorted(counter.items(), key=lambda item: (-item[1], item[0]))
        labels[block_id] = ranked[0][0] if len(ranked) == 1 or ranked[0][1] > ranked[1][1] else None
    return labels


def _simple_event_chromosomes(event: str) -> tuple[str, str, str] | None:
    match = re.fullmatch(r"[^/]+/(\d+)_(\d+)/(RCT|EEJ)", event)
    return (match.group(1), match.group(2), match.group(3)) if match else None


def _structural_event_support(candidate: dict, expected: tuple[str, str, str], labels: dict[str, str | None]) -> dict:
    first, second, kind = expected
    expected_chromosomes = sorted((first, second))
    broken = [
        labels.get(pair[0]) if labels.get(pair[0]) == labels.get(pair[1]) else None
        for pair in candidate["broken"]
    ]
    gained = [[labels.get(block) for block in pair] for pair in candidate["gained"]]
    supported = False
    if kind == "RCT":
        supported = len(broken) == 2 and sorted(broken, key=lambda value: value or "") == expected_chromosomes
    elif kind == "EEJ" and len(gained) == 1:
        supported = sorted(gained[0], key=lambda value: value or "") == expected_chromosomes
    return {
        "status": "supported" if supported else "not_matched",
        "broken_reference_chromosomes": [value or "unknown" for value in broken],
        "gained_reference_chromosomes": [[value or "unknown" for value in pair] for pair in gained],
    }


def evaluate_key_events(result, markers, marker_rows, structures) -> list[dict]:
    branches = {(branch.parent, branch.child): branch for branch in result.branches}
    tree = TreeNode.from_newick(result.tree_newick)
    parent_of = {tree.name: None}
    for node in tree.traverse("preorder"):
        for child in node.children:
            parent_of[child.name] = node.name
    structure_by_name = {structure["reference"]: structure for structure in structures}
    grouped_markers: dict[str, list[dict]] = defaultdict(list)
    for row in marker_rows:
        grouped_markers[row["event"]].append(row)

    def branch_path(from_node: str, to_node: str) -> list[tuple[str, str]] | None:
        path = []
        current = to_node
        while current != from_node:
            parent = parent_of.get(current)
            if parent is None:
                return None
            path.append((parent, current))
            current = parent
        return list(reversed(path))

    event_rows = []
    seen = set()
    for row in markers:
        event = row["event"]
        if event in seen:
            continue
        seen.add(event)
        source = EVENT_NODES.get(row["trajectory_from"])
        target = EVENT_NODES.get(row["trajectory_to"])
        expected = row["event_type"].lower()
        event_markers = grouped_markers[event]
        out = {
            "event": event,
            "event_type": row["event_type"],
            "trajectory_from": row["trajectory_from"],
            "trajectory_to": row["trajectory_to"],
            "n_marker_rows": len(event_markers),
            "n_marker_rows_both_in_macroblocks": sum(item["both_in_macroblocks"] for item in event_markers),
        }
        path = branch_path(source[0], target[0]) if source and target else None
        if path is None:
            reason = "unmapped_reference_branch" if source is None or target is None else "model_nodes_not_ancestor_descendant"
            out.update({
                "status": "unknown", "type_path_status": "unknown", "structure_status": "unknown",
                "reason": reason, "n_type_path_candidates": 0, "n_matching_candidates": 0,
                "type_path_model_events": "[]", "matched_model_events": "[]", "model_events": "[]",
            })
            event_rows.append(out)
            continue
        observed = []
        for edge in path:
            branch = branches[edge]
            observed.extend({**payload, "source": "adjacency", "branch": f"{edge[0]}->{edge[1]}"} for payload in branch.events)
            observed.extend({**payload, "source": "coupled", "branch": f"{edge[0]}->{edge[1]}"} for payload in branch.coupled_events)
        candidates = {}
        for payload in observed:
            normalized = _normalized_model_event(payload)
            if normalized is None or normalized["kind"] != expected:
                continue
            key = json.dumps(normalized, sort_keys=True)
            candidates.setdefault(key, {**normalized, "candidate_key": key, "model_events": []})["model_events"].append(payload)
        matching = list(candidates.values())
        simple = _simple_event_chromosomes(event)
        structure = structure_by_name.get(row["trajectory_from"])
        structural = []
        structure_reason = "not_applicable"
        if simple is not None and structure is not None:
            labels = _dominant_reference_labels(structure)
            for candidate in matching:
                support = _structural_event_support(candidate, simple, labels)
                if support["status"] == "supported":
                    structural.append({**candidate, "reference_support": support})
            structure_reason = "reference_chromosome_signature_not_matched" if not structural else "not_applicable"
        else:
            structure_reason = "derived_chromosome_crosswalk_unavailable" if simple is None else "reference_structure_unavailable"
        if structural:
            status, structure_status, reason = "structure_supported", "supported", "not_applicable"
        elif matching:
            status, structure_status, reason = "type_path_candidate", "not_matched" if simple else "unknown", structure_reason
        else:
            status, structure_status, reason = "not_observed", "not_observed", "no_type_path_candidate"
        out.update({
            "model_from": source[0],
            "model_to": target[0],
            "from_scope": source[1],
            "to_scope": target[1],
            "n_model_branches_in_path": len(path),
            "status": status,
            "type_path_status": "observed" if matching else "not_observed",
            "structure_status": structure_status,
            "reason": reason,
            "n_type_path_candidates": len(matching),
            "n_matching_candidates": len(structural),
            "type_path_model_events": json.dumps(matching, sort_keys=True),
            "matched_model_events": json.dumps(structural, sort_keys=True),
            "model_events": json.dumps(observed, sort_keys=True),
        })
        out["_structural_candidates"] = structural
        event_rows.append(out)

    uses: dict[str, list[str]] = defaultdict(list)
    for row in event_rows:
        for candidate in row.get("_structural_candidates", []):
            uses[candidate["candidate_key"]].append(row["event"])
    for row in event_rows:
        shared = sorted({event for candidate in row.get("_structural_candidates", []) for event in uses[candidate["candidate_key"]]})
        if len(shared) > 1:
            row.update({
                "status": "ambiguous", "structure_status": "ambiguous",
                "reason": "shared_structural_candidate", "shared_with_events": json.dumps(shared),
            })
        else:
            row["shared_with_events"] = "[]"
        row.pop("_structural_candidates", None)
    return event_rows


def _true(value) -> bool:
    return value is True or value == "True"


def compare_evaluation_runs(current, baseline_path: Path, adjacency_rows, marker_rows) -> dict:
    baseline = json.loads(baseline_path.read_text(encoding="utf-8"))
    prefix = baseline_path.with_suffix("")
    baseline_adjacencies = read_tsv(prefix.with_name(prefix.name + "_adjacencies.tsv"))
    baseline_markers = read_tsv(prefix.with_name(prefix.name + "_marker_survival.tsv"))
    if any("reference_adjacency_id" not in row for row in baseline_adjacencies):
        raise ValueError("baseline lacks stable reference_adjacency_id; regenerate it with the current evaluator")
    current_by_group: dict[tuple[str, str], dict[str, dict]] = defaultdict(dict)
    baseline_by_group: dict[tuple[str, str], dict[str, dict]] = defaultdict(dict)
    for row in adjacency_rows:
        if row["in_reference"]:
            current_by_group[(row["reference"], row["mode"])][row["reference_adjacency_id"]] = row
    for row in baseline_adjacencies:
        if _true(row["in_reference"]):
            baseline_by_group[(row["reference"], row["mode"])][row["reference_adjacency_id"]] = row
    adjacency_comparison = []
    for group in sorted(set(current_by_group) | set(baseline_by_group)):
        current_rows = current_by_group.get(group, {})
        baseline_rows = baseline_by_group.get(group, {})
        common = set(current_rows) & set(baseline_rows)
        adjacency_comparison.append({
            "reference": group[0], "mode": group[1],
            "n_current_reference": len(current_rows), "n_baseline_reference": len(baseline_rows),
            "n_common_reference": len(common),
            "n_current_shared_on_common": sum(_true(current_rows[key]["in_model"]) for key in common),
            "n_baseline_shared_on_common": sum(_true(baseline_rows[key]["in_model"]) for key in common),
            "n_recovered_on_common": sum(_true(current_rows[key]["in_model"]) and not _true(baseline_rows[key]["in_model"]) for key in common),
            "n_lost_on_common": sum(not _true(current_rows[key]["in_model"]) and _true(baseline_rows[key]["in_model"]) for key in common),
            "n_newly_observable": len(set(current_rows) - set(baseline_rows)),
            "n_no_longer_observable": len(set(baseline_rows) - set(current_rows)),
        })
    current_markers = {row["reference_id"]: row for row in marker_rows}
    old_markers = {row["reference_id"]: row for row in baseline_markers}
    common_evaluable = {
        key for key in set(current_markers) & set(old_markers)
        if current_markers[key]["status"] == "evaluable" and old_markers[key]["status"] == "evaluable"
    }
    marker_comparison = {
        "n_current_evaluable": sum(row["status"] == "evaluable" for row in marker_rows),
        "n_baseline_evaluable": sum(row["status"] == "evaluable" for row in baseline_markers),
        "n_common_evaluable": len(common_evaluable),
        "n_current_both_on_common": sum(_true(current_markers[key]["both_in_macroblocks"]) for key in common_evaluable),
        "n_baseline_both_on_common": sum(_true(old_markers[key]["both_in_macroblocks"]) for key in common_evaluable),
        "n_recovered_on_common": sum(_true(current_markers[key]["both_in_macroblocks"]) and not _true(old_markers[key]["both_in_macroblocks"]) for key in common_evaluable),
        "n_lost_on_common": sum(not _true(current_markers[key]["both_in_macroblocks"]) and _true(old_markers[key]["both_in_macroblocks"]) for key in common_evaluable),
        "n_mapping_recovered": sum(current_markers[key]["status"] == "evaluable" and old_markers[key]["status"] != "evaluable" for key in set(current_markers) & set(old_markers)),
        "n_mapping_lost": sum(current_markers[key]["status"] != "evaluable" and old_markers[key]["status"] == "evaluable" for key in set(current_markers) & set(old_markers)),
    }
    return {
        "baseline_run_dir": baseline["run_dir"], "baseline_run_id": baseline["run_id"],
        "current_run_id": current["run_id"], "adjacencies": adjacency_comparison,
        "marker_survival": marker_comparison,
    }


def evaluate_graph_invariants(result) -> dict:
    car_mismatches = []
    conflict_mismatches = []
    for node_id, state in result.nodes_result.nodes.items():
        car_adjacencies = directed_adjacencies_from_oriented({
            node_id: state.oriented_chromosomes,
        })[node_id]
        if car_adjacencies != state.directed_adjacencies:
            car_mismatches.append(node_id)
        audited = {
            canonical_directed_adjacency(
                tuple(row["adjacency"][0]), tuple(row["adjacency"][1]),
            )
            for row in state.adjacency_conflicts if row.get("adjacency")
        }
        dropped = state.proposed_directed_adjacencies - state.directed_adjacencies
        if dropped != audited:
            conflict_mismatches.append({
                "node_id": node_id,
                "unaudited": [adjacency_payload(row) for row in sorted(dropped - audited)],
                "unexpected": [adjacency_payload(row) for row in sorted(audited - dropped)],
            })

    event_violations = []
    for event in result.nodes_result.events:
        if event.kind not in {"fusion", "fission", "rct", "inversion"}:
            continue
        parent = result.nodes_result.nodes[event.parent].directed_adjacencies
        child = result.nodes_result.nodes[event.child].directed_adjacencies
        before, _, after = event.detail.partition(" -> ")

        def joins(text: str) -> set:
            return {
                canonical_directed_adjacency((match[0], match[1]), (match[2], match[3]))
                for match in re.findall(r"(B\d+):([ht])~(B\d+):([ht])", text)
            }

        lost = joins(before) if event.kind in {"fission", "rct", "inversion"} else set()
        gained = joins(after) if event.kind in {"rct", "inversion"} else joins(before) if event.kind == "fusion" else set()
        invalid = {
            "lost_not_in_parent": [adjacency_payload(row) for row in sorted(lost - parent)],
            "lost_still_in_child": [adjacency_payload(row) for row in sorted(lost & child)],
            "gained_not_in_child": [adjacency_payload(row) for row in sorted(gained - child)],
            "gained_already_in_parent": [adjacency_payload(row) for row in sorted(gained & parent)],
        }
        if any(invalid.values()):
            event_violations.append({
                "parent": event.parent,
                "child": event.child,
                "kind": event.kind,
                **invalid,
            })
    return {
        "status": "ok" if not (car_mismatches or conflict_mismatches or event_violations) else "conflict",
        "n_car_adjacency_mismatches": len(car_mismatches),
        "n_dropped_adjacency_audit_mismatches": len(conflict_mismatches),
        "n_event_adjacency_violations": len(event_violations),
        "car_adjacency_mismatches": car_mismatches,
        "dropped_adjacency_audit_mismatches": conflict_mismatches,
        "event_adjacency_violations": event_violations,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=REPO / "data/_cache/brassicaceae_jiang2025/multigenome_k8")
    parser.add_argument("--reference-dir", type=Path, required=True)
    parser.add_argument("--coll-dir", type=Path, default=REPO / "data/_cache/brassicaceae_jiang2025/coll")
    parser.add_argument("--spanning", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--bed-dir", type=Path, default=REPO / "data/_cache/brassicaceae_jiang2025/beds")
    parser.add_argument(
        "--source-bed-dir",
        type=Path,
        help="pre-deduplication BED directory for two-stage alias-to-locus crosswalks",
    )
    parser.add_argument("--alias-bed-dir", type=Path, default=REPO / "examples/03_ack_panel/inputs/beds")
    parser.add_argument("--marker-manifest", type=Path, default=REPO / "examples/03_ack_panel/validation/reference_manifest.tsv")
    parser.add_argument("--tree", type=Path, default=BENCH / "inputs/tree_expanded19.nwk")
    parser.add_argument("--ploidy", type=Path, default=BENCH / "inputs/ploidy_expanded19.tsv")
    parser.add_argument("--outgroup-recovery", action=argparse.BooleanOptionalAction, default=False)
    parser.add_argument("--out", type=Path, default=BENCH / "results/structure_evaluation.json")
    parser.add_argument(
        "--compare-to",
        type=Path,
        help="baseline structure_evaluation.json regenerated with stable reference IDs",
    )
    args = parser.parse_args()
    if not (args.reference_dir / "ancestors").is_dir():
        parser.error(f"reference ancestors directory not found: {args.reference_dir / 'ancestors'}")

    spanning_coll_dir = args.coll_dir if args.spanning and args.coll_dir.is_dir() else None
    result = reconstruct_contiguous_karyotypes(
        args.run_dir,
        tree_newick=args.tree.read_text(encoding="utf-8").strip(),
        ploidy_path=args.ploidy,
        config=KaryotypeConfig(outgroup_recovery=args.outgroup_recovery),
        spanning_coll_dir=spanning_coll_dir,
    )
    global REFERENCE_NODES, EVENT_NODES
    REFERENCE_NODES, EVENT_NODES = resolve_reference_nodes(result.tree_newick)
    crosswalk, mapping_status = build_alias_crosswalk(
        args.reference_dir, args.alias_bed_dir, args.bed_dir, args.source_bed_dir,
    )
    occurrences, atom_rank = load_model_occurrences(result, args.run_dir)
    structures = []
    chromosome_rows = []
    car_rows = []
    adjacency_rows = []
    for reference_name in REFERENCE_NODES:
        summary, chromosomes, cars, adjacencies = evaluate_reference(
            reference_name, result, args.reference_dir, crosswalk, mapping_status,
            occurrences, atom_rank,
        )
        structures.append(summary)
        chromosome_rows.extend(chromosomes)
        car_rows.extend(cars)
        adjacency_rows.extend(adjacencies)
    marker_rows, event_rows, marker_summary = evaluate_markers(
        args.marker_manifest, result, args.run_dir, occurrences, crosswalk, mapping_status, structures,
    )
    try:
        reference_commit = subprocess.check_output(
            ["git", "-C", str(args.reference_dir), "rev-parse", "HEAD"], text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        reference_commit = "unknown"
    payload = {
        "status": "ok",
        "reference": {"url": REFERENCE_URL, "commit": reference_commit},
        "run_dir": str(args.run_dir),
        "run_id": result.run_id,
        "route": (
            "contiguous_clsb_span_recovery" if args.outgroup_recovery and spanning_coll_dir
            else "contiguous_clsb_span" if spanning_coll_dir
            else "contiguous_clsb"
        ),
        "n_blocks": len(result.msus),
        "atom_retention": result.meta.get("atom_retention"),
        "spanning_arbitration": result.meta.get("spanning_arbitration"),
        "outgroup_recovery": result.meta.get("outgroup_recovery"),
        "adjacency_graph": result.meta["adjacency_graph"],
        "graph_invariants": evaluate_graph_invariants(result),
        "structures": structures,
        "marker_survival": marker_summary,
        "key_event_summary": {
            "n_events": len(event_rows),
            "status_counts": dict(sorted(Counter(row["status"] for row in event_rows).items())),
            "structure_status_counts": dict(sorted(Counter(row["structure_status"] for row in event_rows).items())),
            "n_type_path_candidates": sum(row["n_type_path_candidates"] for row in event_rows),
            "n_structure_supported_candidates": sum(row["n_matching_candidates"] for row in event_rows if row["status"] == "structure_supported"),
        },
        "crosswalk_statuses": dict(sorted(Counter(mapping_status.values()).items())),
        "limitations": [
            "Literature structures are sparse references, not complete gene-level truth.",
            "Model-only adjacencies are unresolved rather than automatically false positives.",
            "Approximate and shared-scope node mappings are not exact clade-equivalence claims.",
            "Type-and-path candidates are not event-level matches without an independent structural signature.",
        ],
    }
    if args.compare_to:
        payload["comparison"] = compare_evaluation_runs(
            payload, args.compare_to, adjacency_rows, marker_rows,
        )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    prefix = args.out.with_suffix("")
    write_tsv(prefix.with_name(prefix.name + "_reference_chromosomes.tsv"), ["reference", "node_id", "node_scope", "reference_chr", "n_reference_genes", "n_mappable", "n_covered", "coverage_of_mappable", "coverage_of_all_reference", "n_unknown_mapping", "n_not_retained", "n_not_in_node", "n_ambiguous_block"], chromosome_rows)
    write_tsv(prefix.with_name(prefix.name + "_car_purity.tsv"), ["reference", "node_id", "node_scope", "car_id", "n_blocks", "block_ids", "n_anchors", "dominant_reference_chr", "purity", "reference_labels", "status"], car_rows)
    write_tsv(prefix.with_name(prefix.name + "_adjacencies.tsv"), ["reference", "node_id", "mode", "reference_adjacency_id", "reference_adjacency_label", "adjacency", "in_reference", "in_model", "status"], adjacency_rows)
    marker_fields = list(marker_rows[0]) if marker_rows else ["reference_id", "status"]
    write_tsv(prefix.with_name(prefix.name + "_marker_survival.tsv"), marker_fields, marker_rows)
    write_tsv(prefix.with_name(prefix.name + "_key_events.tsv"), ["event", "event_type", "trajectory_from", "trajectory_to", "model_from", "model_to", "from_scope", "to_scope", "n_model_branches_in_path", "n_marker_rows", "n_marker_rows_both_in_macroblocks", "status", "type_path_status", "structure_status", "reason", "n_type_path_candidates", "n_matching_candidates", "shared_with_events", "type_path_model_events", "matched_model_events", "model_events"], event_rows)
    print(json.dumps({"out": str(args.out), "n_blocks": len(result.msus), "marker_survival": marker_summary}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
