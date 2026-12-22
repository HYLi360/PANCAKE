#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Pipeline-agnostic structural evaluator and rubric scorer for rosaceae_jung2012.

Implements the five-dimension Rosaceae scoring rubric
(``inputs/scoring_rubric.json``) with Gate 0 hard invariants, coverage-quality
coupling, dual-reference evaluation (``ark9_curated`` adopted from Jung et al.
2012 & revised per Ireland et al. 2021 PMC8644841 alongside raw Jung 2012 Fig. 4
``jung2012_fig4_raw``), zero-leakage parsimony-certified directed adjacencies,
curated 565-pair Malus WGD DCS fidelity, and zero-weight diagnostics.

Supports both:
1. Direct PANCAKE evaluation (``--run-dir`` with ``--skeleton contiguous|msu``),
   optionally checking blind WGD detection (``--no-ploidy``) and leave-Malus-out
   stability (``--compare-3g-run-dir``).
2. Generic external-pipeline evaluation via ``--export-dir`` containing the
   four standard text/JSON files (``leaf_blocks.tsv``,
   ``ancestral_karyotype.json``, ``branch_wgd.tsv`` and ``atoms.tsv``).
   ``atoms.tsv`` explicitly records every ``atom_id, block_id, genes`` member
   row; sparse intervals are never interpolated into gene membership.
3. Cross-granularity comparison via ``--resolution-independent-d3``: D3 uses
   the reconstructed order of independent markers, and RI_100 excludes native
   block purity D1.1 because singleton-gene blocks saturate it by construction.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import hashlib
import json
import math
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path
from types import SimpleNamespace
from typing import Any

REPO = Path(__file__).resolve().parents[4]
BENCH = Path(__file__).resolve().parents[1]
INPUTS = BENCH / "inputs"
CACHE = REPO / "data/_cache/rosaceae_jung2012"

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.ancestral import (  # noqa: E402
    KaryotypeConfig,
    canonical_directed_adjacency,
    reconstruct_contiguous_karyotypes,
    reconstruct_multigenome_karyotypes,
)
from pancake.evaluate.structure import (  # noqa: E402
    DEFAULT_UNASSIGNED_LABELS,
    build_certified_components,
    certified_ancestral_marker_adjacencies,
    check_node_graph_invariants,
    classify_model_only_edges,
    compute_block_species_purity,
    compute_dual_reference_purity,
    compute_partition_clustering,
    directed_adjacencies_from_marker_orders,
    evaluate_block_adjacencies,
    extract_leaf_block_orientations,
    infer_marker_block_relative_orientations,
    load_model_gene_occurrences,
    project_certified_adjacencies,
    split_d3_channels,
)

INGROUP_DIPLOID_SPECIES = ("Fve", "Ppe")
ALL_SPECIES = ("Fve", "Ppe", "Mdo", "Vvi")
EXPECTED_LEAVES = {"Fve": 7, "Ppe": 8, "Mdo": 17}
FOUR_CONSERVED_ARKS = ("ARK3", "ARK4", "ARK5", "ARK9")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, fields: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def coverage_factor(cov: float, c_ref: float = 0.80) -> float:
    if c_ref <= 0.0:
        return 1.0
    return min(1.0, max(0.0, cov / c_ref))


def car_band_score(n_car: int, lo: int = 8, hi: int = 12) -> float:
    if lo <= n_car <= hi:
        return 1.0
    if n_car > hi:
        return max(0.0, 1.0 - (n_car - hi) / 18.0)
    return max(0.0, 1.0 - (lo - n_car) / 4.0)


def load_reference_inputs() -> dict[str, Any]:
    rubric = json.loads((INPUTS / "scoring_rubric.json").read_text(encoding="utf-8"))
    markers = read_tsv(INPUTS / "independent_rbh_markers.tsv")
    marker_genes = read_tsv(INPUTS / "independent_rbh_genes.tsv")
    wgd_pairs = read_tsv(INPUTS / "wgd_dcs_pairs_curated.tsv")
    amap = read_tsv(INPUTS / "assembly_chromosome_map.tsv")
    tree_newick = (INPUTS / "tree.nwk").read_text(encoding="utf-8").strip()
    tree_3g_newick = (INPUTS / "tree_3genome.nwk").read_text(encoding="utf-8").strip()
    return {
        "rubric": rubric,
        "markers": markers,
        "marker_genes": marker_genes,
        "wgd_pairs": wgd_pairs,
        "amap": amap,
        "tree_newick": tree_newick,
        "tree_3g_newick": tree_3g_newick,
    }


def build_independent_certified_reference(markers: list[dict[str, str]], tree_newick: str) -> dict[str, Any]:
    raw: dict[str, dict[str, list[tuple[int, str, str]]]] = defaultdict(lambda: defaultdict(list))
    marker_sp_ori: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    for m in markers:
        mid = str(m["marker_id"])
        for slot, sp in (("Ppe", "Ppe"), ("Fve", "Fve"), ("Vvi", "Vvi"), ("Mdo1", "Mdo"), ("Mdo2", "Mdo")):
            ch = str(m[f"{slot}_chr"])
            ori = str(m[f"{slot}_ori"])
            if ch in DEFAULT_UNASSIGNED_LABELS or ori not in {"+", "-"}:
                continue
            raw[sp][ch].append((int(m[f"{slot}_order"]), mid, ori))
            marker_sp_ori[mid].append((sp, ch, ori))

    orders: dict[str, dict[str, list[tuple[str, str]]]] = {}
    for sp, chrs in raw.items():
        orders[sp] = {}
        for ch, items in chrs.items():
            items.sort(key=lambda x: (x[0], x[1]))
            orders[sp][ch] = [(mid, ori) for _, mid, ori in items]

    sp_adjs = directed_adjacencies_from_marker_orders(orders)
    certified_by_node = certified_ancestral_marker_adjacencies(
        tree_newick,
        sp_adjs,
        min_branches=2,
        include_root=False,
        enforce_degree_one=True,
    )
    comps_by_node = {
        node: build_certified_components(adjs, prefix=f"{node[:3].upper()}SEG")
        for node, adjs in certified_by_node.items()
    }
    return {
        "orders": orders,
        "species_adjs": sp_adjs,
        "certified_by_node": certified_by_node,
        "components_by_node": comps_by_node,
        "marker_species_orientations": dict(marker_sp_ori),
    }


def run_pancake_reconstruction(
    run_dir: Path,
    *,
    skeleton: str,
    tree_newick: str,
    ploidy_path: Path | None,
    min_block_columns: int,
    min_locus_columns: int | None,
    min_locus_fraction: float,
    block_atom_order: str,
    coll_dir: Path | None = None,
    outgroup_recovery: bool = False,
) -> Any:
    if skeleton == "contiguous":
        cfg_kwargs: dict[str, Any] = {
            "min_block_columns": min_block_columns,
            "min_locus_fraction": min_locus_fraction,
            "outgroup_recovery": outgroup_recovery,
            "block_atom_order": block_atom_order,
        }
        if min_locus_columns is not None:
            cfg_kwargs["min_locus_columns"] = min_locus_columns
        return reconstruct_contiguous_karyotypes(
            run_dir,
            tree_newick=tree_newick,
            ploidy_path=ploidy_path,
            config=KaryotypeConfig(**cfg_kwargs),
            spanning_coll_dir=coll_dir if (coll_dir and coll_dir.is_dir()) else None,
        )
    if skeleton == "msu":
        return reconstruct_multigenome_karyotypes(
            run_dir,
            tree_newick=tree_newick,
            ploidy_path=ploidy_path,
            color_frame="auto",
            include_intermediates=False,
            min_msu_columns=min_block_columns,
            min_locus_msu_columns=min_locus_columns if min_locus_columns is not None else 45,
            min_locus_msu_fraction=min_locus_fraction,
            skeleton="msu",
        )
    raise ValueError(f"unsupported skeleton: {skeleton!r}")


def _extract_model_edges(node_state: Any, node_view: Any) -> tuple[bool, set, set]:
    oriented_chrs = list(getattr(node_state, "oriented_chromosomes", ()) or ())
    directed_adjs = set(getattr(node_state, "directed_adjacencies", ()) or ())
    is_directed = bool(directed_adjs) or bool(oriented_chrs)
    if is_directed:
        mod_s = set(directed_adjs)
        mod_u = {frozenset((a[0][0], a[1][0])) for a in mod_s}
        return True, mod_s, mod_u
    mod_u = set()
    for ch in node_view.chromosomes:
        seq = [str(b) for b in ch.msu_order]
        for b1, b2 in zip(seq, seq[1:]):
            if b1 != b2:
                mod_u.add(frozenset((b1, b2)))
    return False, set(), mod_u


def _extant_block_adjacencies(result: Any, genomes: tuple[str, ...]) -> tuple[dict, dict]:
    signed_by_adj: dict[Any, set[str]] = defaultdict(set)
    unsigned_by_pair: dict[frozenset[str], set[str]] = defaultdict(set)
    for g in genomes:
        lnode = result.nodes.get(g)
        if lnode is None:
            continue
        for ch in lnode.chromosomes:
            # Collapse consecutive runs of the same block on physical chromosome
            runs: list[tuple[str, str]] = []
            for blk in ch.blocks:
                if getattr(blk, "status", "present") != "present":
                    continue
                bid = str(blk.msu_id)
                ori = str(getattr(blk, "orientation", "unknown"))
                if not runs or runs[-1][0] != bid:
                    runs.append((bid, ori))
            for (b1, o1), (b2, o2) in zip(runs, runs[1:]):
                if b1 == b2:
                    continue
                unsigned_by_pair[frozenset((b1, b2))].add(g)
                if o1 in {"+", "-"} and o2 in {"+", "-"}:
                    e1 = (b1, "t" if o1 == "+" else "h")
                    e2 = (b2, "h" if o2 == "+" else "t")
                    signed_by_adj[canonical_directed_adjacency(e1, e2)].add(g)
    return signed_by_adj, unsigned_by_pair


def _leaf_block_lookup(result: Any, genome: str) -> dict[str, tuple[list[int], list[Any]]]:
    node = result.nodes.get(genome)
    if node is None:
        return {}
    out: dict[str, tuple[list[int], list[Any]]] = {}
    for ch in node.chromosomes:
        blocks = sorted(
            (b for b in ch.blocks if getattr(b, "status", "present") == "present"),
            key=lambda b: (b.start, b.end),
        )
        out[str(ch.chr_id)] = ([b.start for b in blocks], blocks)
    return out


def _block_at_order(lookup: dict[str, tuple[list[int], list[Any]]], chrom: str, order: int) -> str:
    entry = lookup.get(chrom)
    if entry is None:
        return "unknown"
    starts, blocks = entry
    idx = bisect.bisect_right(starts, order) - 1
    if idx < 0:
        return "unknown"
    blk = blocks[idx]
    if blk.start <= order <= blk.end:
        return str(blk.msu_id)
    return "unknown"


def _modal(values: list[str]) -> str:
    cnt = Counter(v for v in values if v not in DEFAULT_UNASSIGNED_LABELS)
    if not cnt:
        return "unknown"
    return sorted(cnt.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]


def _canonical_karyotype_digest(result: Any, root_node: str, *, include_orientation: bool = False) -> str:
    node = result.nodes[root_node]
    state = result.nodes_result.nodes[root_node]
    oriented = list(getattr(state, "oriented_chromosomes", ()) or ()) if include_orientation else []
    if oriented:
        canon = []
        for och in oriented:
            forward = tuple((str(b), str(o)) for b, o in och)
            reverse = tuple(
                (str(b), "+" if o == "-" else ("-" if o == "+" else "unknown"))
                for b, o in reversed(forward)
            )
            canon.append(min(forward, reverse))
        canon.sort()
    else:
        canon = sorted(
            min(tuple(str(b) for b in ch.msu_order), tuple(reversed([str(b) for b in ch.msu_order])))
            for ch in node.chromosomes
        )
    payload = json.dumps(canon, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()[:16]


def export_standard_bundle(result: Any, run_dir: Path, out_dir: Path, root_node: str = "Rosaceae") -> None:
    """Write the pipeline-agnostic leaf/block/CAR/WGD/atom-membership bundle."""
    out_dir.mkdir(parents=True, exist_ok=True)
    leaf_rows = []
    for sp in sorted(result.nodes):
        node = result.nodes[sp]
        if getattr(node, "kind", "") != "leaf":
            continue
        for ch in node.chromosomes:
            for blk in ch.blocks:
                if getattr(blk, "status", "present") != "present":
                    continue
                leaf_rows.append(
                    {
                        "genome": sp,
                        "chr_id": str(ch.chr_id),
                        "start_order": int(blk.start),
                        "end_order": int(blk.end),
                        "block_id": str(blk.msu_id),
                        "orientation": str(getattr(blk, "orientation", "unknown")),
                        "n_columns": int(getattr(blk, "n_columns", 1)),
                    }
                )
    write_tsv(
        out_dir / "leaf_blocks.tsv",
        ["genome", "chr_id", "start_order", "end_order", "block_id", "orientation", "n_columns"],
        leaf_rows,
    )
    anc_nodes = {}
    for nid, node in sorted(result.nodes.items()):
        if getattr(node, "kind", "") == "leaf":
            continue
        state = result.nodes_result.nodes.get(nid) if getattr(result, "nodes_result", None) else None
        oriented = list(getattr(state, "oriented_chromosomes", ()) or ()) if state else []
        cars = []
        if oriented:
            for idx, och in enumerate(oriented, start=1):
                cars.append({"car_id": f"{nid}_C{idx:02d}", "blocks": [[str(b), str(o)] for b, o in och]})
        else:
            for idx, ch in enumerate(node.chromosomes, start=1):
                cars.append({"car_id": f"{nid}_C{idx:02d}", "blocks": [[str(b), "unknown"] for b in ch.msu_order]})
        anc_nodes[nid] = {"mode": "directed" if oriented else "undirected", "cars": cars}
    (out_dir / "ancestral_karyotype.json").write_text(
        json.dumps(
            {
                "format_version": "pancake_ancestral_bundle_v1.1",
                "coordinate_system": "gene_order",
                "gene_order_base": 1,
                "interval_convention": "inclusive",
                "root_node": root_node,
                "run_dir": str(run_dir),
                "nodes": anc_nodes,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    wgd_rows = [
        {"branch": f"{b.parent}->{b.child}", "has_wgd": int(bool(b.has_wgd)), "detail": str(getattr(b, "wgd_detail", ""))}
        for b in result.branches
    ]
    write_tsv(out_dir / "branch_wgd.tsv", ["branch", "has_wgd", "detail"], wgd_rows)

    atom_to_block = {
        str(atom_id): str(rec["msu_id"])
        for rec in result.msus
        for atom_id in rec["atom_ids"]
    }
    source_atoms: dict[str, list[dict[str, str]]] = defaultdict(list)
    with (Path(run_dir) / "atoms.tsv").open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            aid = str(row["atom_id"])
            if aid in atom_to_block:
                source_atoms[aid].append(row)
    atom_rows = []
    for rec in result.msus:
        bid = str(rec["msu_id"])
        for atom_id in rec["atom_ids"]:
            aid = str(atom_id)
            for row in source_atoms.get(aid, ()):
                atom_rows.append(
                    {
                        "atom_id": aid,
                        "block_id": bid,
                        "genes": row["genes"],
                        "orientation": str(row.get("orientation") or "unknown"),
                        "column_ids": row.get("column_ids") or "[]",
                        "canonical_column_ids": row.get("canonical_column_ids") or "",
                        "instance_id": str(row.get("instance_id") or "unknown"),
                        "atom_orientation": str((rec.get("atom_orientations") or {}).get(aid, "+")),
                    }
                )
    write_tsv(
        out_dir / "atoms.tsv",
        ["atom_id", "block_id", "genes", "orientation", "column_ids", "canonical_column_ids", "instance_id", "atom_orientation"],
        atom_rows,
    )


def load_standard_bundle(export_dir: Path) -> Any:
    """Load the common bundle into the duck-typed result used by the scorer."""
    payload = json.loads((export_dir / "ancestral_karyotype.json").read_text(encoding="utf-8"))
    coordinate_system = payload.get("coordinate_system", "gene_order")
    if coordinate_system != "gene_order" or int(payload.get("gene_order_base", 1)) != 1:
        raise ValueError("common bundles require 1-based gene_order coordinates")
    root_node = str(payload["root_node"])
    leaf_rows = read_tsv(export_dir / "leaf_blocks.tsv")
    leaf_by_sp_chr: dict[str, dict[str, list[dict[str, str]]]] = defaultdict(lambda: defaultdict(list))
    for row in leaf_rows:
        leaf_by_sp_chr[str(row["genome"])][str(row["chr_id"])].append(row)

    nodes = {}
    states = {}
    for sp in ALL_SPECIES:
        bed_path = CACHE / "beds" / f"{sp}.bed"
        chr_ids = list(dict.fromkeys(str(row["chr"]) for row in read_tsv(bed_path)))
        chromosomes = []
        for chr_id in chr_ids:
            rows = sorted(
                leaf_by_sp_chr.get(sp, {}).get(chr_id, ()),
                key=lambda row: (int(row["start_order"]), int(row["end_order"]), str(row["block_id"])),
            )
            blocks = [
                SimpleNamespace(
                    msu_id=str(row["block_id"]),
                    start=int(row["start_order"]),
                    end=int(row["end_order"]),
                    orientation=str(row.get("orientation") or "unknown"),
                    n_columns=int(row.get("n_columns") or 1),
                    status="present",
                )
                for row in rows
            ]
            chromosomes.append(
                SimpleNamespace(
                    chr_id=chr_id,
                    blocks=blocks,
                    msu_order=[str(row["block_id"]) for row in rows],
                )
            )
        nodes[sp] = SimpleNamespace(kind="leaf", node_id=sp, chromosomes=chromosomes)

    for nid, node_payload in sorted(payload["nodes"].items()):
        if nid in ALL_SPECIES:
            continue
        mode = str(node_payload.get("mode") or "undirected")
        cars = list(node_payload.get("cars") or ())
        chromosomes = []
        oriented = []
        undirected = []
        directed_adjs = set()
        for car in cars:
            seq = [(str(b), str(o)) for b, o in car.get("blocks", ())]
            chromosomes.append(
                SimpleNamespace(
                    chr_id=str(car.get("car_id") or f"{nid}_C{len(chromosomes) + 1:02d}"),
                    msu_order=[b for b, _ in seq],
                    blocks=[],
                )
            )
            undirected.append(tuple(b for b, _ in seq))
            if mode == "directed":
                oriented.append(seq)
                for (b1, o1), (b2, o2) in zip(seq, seq[1:]):
                    if o1 not in {"+", "-"} or o2 not in {"+", "-"}:
                        continue
                    e1 = (b1, "t" if o1 == "+" else "h")
                    e2 = (b2, "h" if o2 == "+" else "t")
                    directed_adjs.add(canonical_directed_adjacency(e1, e2))
        nodes[nid] = SimpleNamespace(
            kind="internal",
            node_id=nid,
            chromosomes=chromosomes,
            n_ambiguous=0,
        )
        states[nid] = SimpleNamespace(
            node=nid,
            oriented_chromosomes=oriented,
            chromosomes=undirected,
            directed_adjacencies=directed_adjs,
            proposed_directed_adjacencies=directed_adjs,
            adjacency_conflicts=[],
        )
    if root_node not in nodes:
        raise ValueError(f"root node {root_node!r} is absent from {export_dir}")

    atoms = read_tsv(export_dir / "atoms.tsv")
    atom_ids_by_block: dict[str, list[str]] = defaultdict(list)
    atom_orientations_by_block: dict[str, dict[str, str]] = defaultdict(dict)
    seen_atom_ids: dict[str, set[str]] = defaultdict(set)
    for row in atoms:
        bid = str(row["block_id"])
        aid = str(row["atom_id"])
        if aid not in seen_atom_ids[bid]:
            atom_ids_by_block[bid].append(aid)
            seen_atom_ids[bid].add(aid)
        atom_orientations_by_block[bid][aid] = str(row.get("atom_orientation") or "+")
    msus = [
        {
            "msu_id": bid,
            "atom_ids": atom_ids,
            "atom_orientations": atom_orientations_by_block.get(bid, {}),
        }
        for bid, atom_ids in sorted(atom_ids_by_block.items())
    ]
    branches = []
    for row in read_tsv(export_dir / "branch_wgd.tsv"):
        parent, child = str(row["branch"]).split("->", 1)
        branches.append(
            SimpleNamespace(
                parent=parent,
                child=child,
                has_wgd=str(row["has_wgd"]).strip().lower() in {"1", "true", "yes"},
                wgd_detail=str(row.get("detail") or ""),
            )
        )
    return SimpleNamespace(
        nodes=nodes,
        nodes_result=SimpleNamespace(nodes=states),
        msus=msus,
        branches=branches,
        root_node=root_node,
    )


def evaluate_marker_order_adjacencies(
    result: Any,
    *,
    root_node: str,
    genes_by_marker: dict[str, list[dict[str, str]]],
    gene_occ: dict[tuple[str, str], list[dict]],
    gene_to_placed_block: Any,
    block_to_car: dict[str, str],
    marker_dom_block: dict[str, str],
    marker_rel_ori: dict[str, str],
    atom_rank: dict[str, dict[str, int]],
    certified_adjs: set,
    marker_ark9: dict[str, str],
) -> dict[str, Any]:
    """Score directed marker order independently of native block granularity."""
    node = result.nodes[root_node]
    state = result.nodes_result.nodes[root_node]
    oriented = list(getattr(state, "oriented_chromosomes", ()) or ())
    is_directed = bool(oriented)
    car_sequences = {}
    if is_directed:
        for idx, seq in enumerate(oriented, start=1):
            normalized = [(str(b), str(o)) for b, o in seq]
            cid = block_to_car.get(normalized[0][0], f"CAR{idx:02d}") if normalized else f"CAR{idx:02d}"
            car_sequences[cid] = normalized
    else:
        for idx, ch in enumerate(node.chromosomes, start=1):
            car_sequences[f"CAR{idx:02d}"] = [(str(b), "unknown") for b in ch.msu_order]

    block_frames = {}
    for cid, seq in car_sequences.items():
        for idx, (bid, ori) in enumerate(seq):
            block_frames[(cid, bid)] = (idx, ori, max(1, len(atom_rank.get(bid, {}))))
    atom_orientations = {
        str(rec["msu_id"]): {str(a): str(o) for a, o in (rec.get("atom_orientations") or {}).items()}
        for rec in result.msus
    }

    positions_by_marker: dict[str, dict[str, Any]] = {}
    for mid, bid in sorted(marker_dom_block.items()):
        cid = block_to_car.get(bid)
        if cid is None:
            continue
        observations = []
        ppe_observations = []
        for gr in genes_by_marker.get(mid, ()):
            rank = int(gr["gene_rank"])
            for sp, col in (
                ("Ppe", "Ppe_gene"),
                ("Fve", "Fve_gene"),
                ("Mdo", "Mdo1_gene"),
                ("Mdo", "Mdo2_gene"),
            ):
                gid = str(gr[col])
                if gid in DEFAULT_UNASSIGNED_LABELS:
                    continue
                gb, _ = gene_to_placed_block(sp, gid)
                if gb == "unknown" or block_to_car.get(gb) != cid:
                    continue
                frame = block_frames.get((cid, gb))
                if frame is None:
                    continue
                block_idx, block_ori, n_atoms = frame
                for rec in gene_occ.get((sp, gid), ()):
                    if str(rec["block_id"]) != gb:
                        continue
                    atom_pos = atom_rank.get(gb, {}).get(str(rec["atom_id"]))
                    if atom_pos is None:
                        continue
                    column_rank = rec.get("column_rank")
                    atom_n_columns = int(rec.get("atom_n_columns") or 0)
                    within_atom = (
                        (float(column_rank) + 0.5) / atom_n_columns
                        if isinstance(column_rank, int) and atom_n_columns > 0
                        else 0.5
                    )
                    atom_ori = atom_orientations.get(gb, {}).get(str(rec["atom_id"]), "+")
                    if atom_ori == "-":
                        within_atom = 1.0 - within_atom
                    within = (float(atom_pos) + within_atom) / n_atoms
                    if block_ori == "-":
                        within = 1.0 - within
                    position = block_idx + within
                    observations.append((rank, position))
                    if sp == "Ppe":
                        ppe_observations.append((rank, position))
        if not observations:
            continue
        direction_votes = Counter()
        unique_obs = sorted(set(ppe_observations))
        for (r1, p1), (r2, p2) in zip(unique_obs, unique_obs[1:]):
            if r1 == r2 or p1 == p2:
                continue
            direction_votes["+" if (r2 - r1) * (p2 - p1) > 0 else "-"] += 1
        ori = "unknown"
        if direction_votes:
            top, count = sorted(direction_votes.items(), key=lambda kv: (-kv[1], kv[0]))[0]
            if count > sum(direction_votes.values()) / 2:
                ori = top
        if ori == "unknown" and is_directed:
            rel = marker_rel_ori.get(mid, "unknown")
            frame = block_frames.get((cid, bid))
            if rel in {"+", "-"} and frame is not None and frame[1] in {"+", "-"} and frame[2] > 1:
                if frame[1] == "+":
                    ori = rel
                else:
                    ori = "+" if rel == "-" else "-"
        positions_by_marker[mid] = {
            "car": cid,
            "position": statistics.median(p for _, p in observations),
            "orientation": ori,
            "n_observations": len(observations),
        }

    model_signed = set()
    model_unsigned = set()
    by_car: dict[str, list[tuple[float, str]]] = defaultdict(list)
    for mid, loc in positions_by_marker.items():
        by_car[str(loc["car"])].append((float(loc["position"]), mid))
    ambiguous_tied_boundaries = 0
    for cid, items in by_car.items():
        ordered = sorted(items, key=lambda item: (item[0], item[1]))
        groups: list[list[tuple[float, str]]] = []
        for item in ordered:
            if groups and groups[-1][0][0] == item[0]:
                groups[-1].append(item)
            else:
                groups.append([item])
        for group1, group2 in zip(groups, groups[1:]):
            if len(group1) != 1 or len(group2) != 1:
                ambiguous_tied_boundaries += 1
                continue
            (_, m1), (_, m2) = group1[0], group2[0]
            if m1 == m2:
                continue
            model_unsigned.add(frozenset((m1, m2)))
            o1 = str(positions_by_marker[m1]["orientation"])
            o2 = str(positions_by_marker[m2]["orientation"])
            if is_directed and o1 in {"+", "-"} and o2 in {"+", "-"}:
                e1 = (m1, "t" if o1 == "+" else "h")
                e2 = (m2, "h" if o2 == "+" else "t")
                model_signed.add(canonical_directed_adjacency(e1, e2))

    mapped = set(positions_by_marker)
    ref_signed = {
        adj for adj in certified_adjs
        if adj[0][0] in mapped and adj[1][0] in mapped
    }
    ref_unsigned = {frozenset((adj[0][0], adj[1][0])) for adj in ref_signed}
    n_cert_total = len(certified_adjs)
    n_cert_mapped = sum(
        1 for adj in certified_adjs if adj[0][0] in mapped and adj[1][0] in mapped
    )
    cert_cov = n_cert_mapped / max(1, n_cert_total)
    adj_eval = evaluate_block_adjacencies(
        ref_signed,
        ref_unsigned,
        model_signed,
        model_unsigned,
        is_directed=is_directed,
        block_dom_curated_chr=marker_ark9,
    )
    same_car = sum(
        1
        for adj in certified_adjs
        if adj[0][0] in mapped
        and adj[1][0] in mapped
        and positions_by_marker[adj[0][0]]["car"] == positions_by_marker[adj[1][0]]["car"]
    )
    relative_order_ok = 0
    relative_order_eval = 0
    for (m1, e1), (m2, e2) in ref_signed:
        loc1 = positions_by_marker[m1]
        loc2 = positions_by_marker[m2]
        if loc1["car"] != loc2["car"]:
            continue
        o1 = str(loc1["orientation"])
        o2 = str(loc2["orientation"])
        if o1 not in {"+", "-"} or o2 not in {"+", "-"}:
            continue
        effective_e1 = e1 if o1 == "+" else ("h" if e1 == "t" else "t")
        effective_e2 = e2 if o2 == "+" else ("h" if e2 == "t" else "t")
        p1 = float(loc1["position"])
        p2 = float(loc2["position"])
        if p1 == p2:
            continue
        relative_order_eval += 1
        if (
            (effective_e1 == "t" and effective_e2 == "h" and p1 <= p2)
            or (effective_e1 == "h" and effective_e2 == "t" and p1 >= p2)
        ):
            relative_order_ok += 1
    end_to_end_signed_recall = relative_order_ok / max(1, n_cert_mapped)
    end_to_end_unsigned_recall = same_car / max(1, n_cert_mapped)
    relative_order_fidelity = relative_order_ok / max(1, relative_order_eval)
    relative_order_coverage = relative_order_eval / max(1, n_cert_mapped)
    if is_directed:
        signed_f1 = float(adj_eval["signed_f1"]) if isinstance(adj_eval["signed_f1"], float) else 0.0
        s_d3_1 = 12.0 * coverage_factor(cert_cov, 0.75) * (
            0.6 * signed_f1 + 0.4 * end_to_end_signed_recall
        )
        s_d3_2 = 5.0 * coverage_factor(relative_order_coverage, 0.75) * relative_order_fidelity
    else:
        unsigned_f1 = float(adj_eval["unsigned_f1"]) if isinstance(adj_eval["unsigned_f1"], float) else 0.0
        s_d3_1 = 12.0 * 0.60 * coverage_factor(cert_cov, 0.75) * (
            0.6 * unsigned_f1 + 0.4 * end_to_end_unsigned_recall
        )
        s_d3_2 = 0.0
    n_model = len(model_signed) if is_directed else len(model_unsigned)
    n_chimeric = sum(
        1
        for pair in model_unsigned
        if len(pair) == 2
        and marker_ark9.get(tuple(pair)[0], "unknown") not in DEFAULT_UNASSIGNED_LABELS
        and marker_ark9.get(tuple(pair)[1], "unknown") not in DEFAULT_UNASSIGNED_LABELS
        and marker_ark9[tuple(pair)[0]] != marker_ark9[tuple(pair)[1]]
    )
    n_safety_evaluable = sum(
        1
        for pair in model_unsigned
        if len(pair) == 2
        and all(marker_ark9.get(mid, "unknown") not in DEFAULT_UNASSIGNED_LABELS for mid in pair)
    )
    safety_cov = n_safety_evaluable / max(1, len(model_unsigned))
    edge_safety = 1.0 - n_chimeric / max(1, n_safety_evaluable)
    s_d3_3 = 8.0 * safety_cov * edge_safety if n_model > 0 else 0.0
    return {
        "s_d3": s_d3_1 + s_d3_2 + s_d3_3,
        "s_d3_1": s_d3_1,
        "s_d3_2": s_d3_2,
        "s_d3_3": s_d3_3,
        "is_directed": is_directed,
        "n_mod_edges": n_model,
        "n_chimeric": n_chimeric,
        "edge_safety": edge_safety,
        "n_safety_evaluable": n_safety_evaluable,
        "ambiguous_tied_boundaries": ambiguous_tied_boundaries,
        "safety_coverage": safety_cov,
        "n_cert_mapped": n_cert_mapped,
        "cert_adj_cov": cert_cov,
        "adj_eval": adj_eval,
        "certified_same_car_rate": round(same_car / max(1, n_cert_mapped), 6),
        "end_to_end_signed_recall": round(end_to_end_signed_recall, 6),
        "end_to_end_unsigned_recall": round(end_to_end_unsigned_recall, 6),
        "relative_order_ok": relative_order_ok,
        "relative_order_eval": relative_order_eval,
        "relative_order_fidelity": round(relative_order_fidelity, 6),
        "relative_order_coverage": round(relative_order_coverage, 6),
        "positions_by_marker": positions_by_marker,
    }


def evaluate_pancake_run(
    run_dir: Path | None,
    *,
    tag: str,
    skeleton: str,
    min_block_columns: int,
    min_locus_columns: int | None = None,
    min_locus_fraction: float = 0.25,
    use_ploidy: bool = True,
    coll_dir: Path | None = None,
    outgroup_recovery: bool = False,
    compare_3g_run_dir: Path | None = None,
    compare_3g_export_dir: Path | None = None,
    export_dir: Path | None = None,
    replicate_export_dir: Path | None = None,
    resolution_independent_d3: bool = False,
    block_atom_order: str = "medoid",
    check_determinism: bool = False,
    out_dir: Path | None = None,
) -> dict[str, Any]:
    refs = load_reference_inputs()
    rubric = refs["rubric"]
    markers = refs["markers"]
    marker_genes = refs["marker_genes"]
    wgd_pairs = refs["wgd_pairs"]
    tree_newick = refs["tree_newick"]
    ploidy_path = (INPUTS / "ploidy.tsv") if use_ploidy else None

    if export_dir is not None:
        result = load_standard_bundle(export_dir)
        run_dir = export_dir
        skeleton = "external"
    else:
        if run_dir is None:
            raise ValueError("run_dir or export_dir is required")
        result = run_pancake_reconstruction(
            run_dir,
            skeleton=skeleton,
            tree_newick=tree_newick,
            ploidy_path=ploidy_path,
            min_block_columns=min_block_columns,
            min_locus_columns=min_locus_columns,
            min_locus_fraction=min_locus_fraction,
            block_atom_order=block_atom_order,
            coll_dir=coll_dir,
            outgroup_recovery=outgroup_recovery,
        )
    digest1 = _canonical_karyotype_digest(
        result, "Rosaceae", include_orientation=resolution_independent_d3
    )
    determinism_ok: bool | str = "unknown"
    if replicate_export_dir is not None:
        replicate = load_standard_bundle(replicate_export_dir)
        determinism_ok = digest1 == _canonical_karyotype_digest(
            replicate, "Rosaceae", include_orientation=resolution_independent_d3
        )
    elif check_determinism:
        if export_dir is not None:
            raise ValueError("external determinism checks require replicate_export_dir")
        result2 = run_pancake_reconstruction(
            run_dir,
            skeleton=skeleton,
            tree_newick=tree_newick,
            ploidy_path=ploidy_path,
            min_block_columns=min_block_columns,
            min_locus_columns=min_locus_columns,
            min_locus_fraction=min_locus_fraction,
            block_atom_order=block_atom_order,
            coll_dir=coll_dir,
            outgroup_recovery=outgroup_recovery,
        )
        determinism_ok = digest1 == _canonical_karyotype_digest(
            result2, "Rosaceae", include_orientation=resolution_independent_d3
        )

    if out_dir is not None and export_dir is None:
        export_standard_bundle(result, run_dir, out_dir / "standard_export", root_node="Rosaceae")

    cert_ref = build_independent_certified_reference(markers, tree_newick)
    ros_node = result.nodes["Rosaceae"]
    ros_state = result.nodes_result.nodes["Rosaceae"]
    inv = check_node_graph_invariants(ros_state, ros_node)

    # Map block -> Rosaceae CAR ID
    block_to_car: dict[str, str] = {}
    for idx, ch in enumerate(ros_node.chromosomes, start=1):
        cid = f"CAR{idx:02d}"
        for bid in ch.msu_order:
            block_to_car[str(bid)] = cid
    placed_blocks = set(block_to_car)

    # Load model gene occurrences from atoms.tsv (literal text labels, Hard Rule #8)
    # Strictly no gapped interval interpolation (prevents sparse collapses from inflating coverage).
    gene_occ, atom_rank = load_model_gene_occurrences(result, run_dir)

    def gene_to_placed_block(sp: str, gid: str) -> tuple[str, list[int]]:
        """Return (placed_block_id_or_unknown, atom_ranks_in_block) strictly from atoms.tsv."""
        occ_list = gene_occ.get((sp, gid), ())
        b_cnt: Counter[str] = Counter()
        ranks_by_b: dict[str, list[int]] = defaultdict(list)
        for rec in occ_list:
            bid = rec["block_id"]
            if bid in placed_blocks:
                b_cnt[bid] += 1
                rk = atom_rank.get(bid, {}).get(rec["atom_id"])
                if rk is not None:
                    ranks_by_b[bid].append(rk)
        if b_cnt:
            dom_b = sorted(b_cnt.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
            return dom_b, ranks_by_b[dom_b]
        return "unknown", []

    # ------------------------------------------------------------------
    # Map independent RBH markers & genes onto model blocks and CARs
    # ------------------------------------------------------------------
    genes_by_marker: dict[str, list[dict[str, str]]] = defaultdict(list)
    for gr in marker_genes:
        genes_by_marker[str(gr["marker_id"])].append(gr)

    marker_dom_block: dict[str, str] = {}
    marker_atom_ranks: dict[tuple[str, str], list[float]] = defaultdict(list)
    block_species_chr_votes: dict[str, dict[str, Counter[str]]] = defaultdict(lambda: defaultdict(Counter))

    # Marker-level 3-genus co-assignment (D1.2) and independent 479-marker RBH WGD DCS (D4.2)
    n_3genus_mapped = 0
    n_3genus_same_car = 0
    n_fp_marker_mapped = 0
    n_fp_marker_same_car = 0
    n_rbh_wgd_total = 0
    n_rbh_wgd_both = 0
    n_rbh_wgd_same_car = 0

    for m in markers:
        mid = str(m["marker_id"])
        grows = genes_by_marker[mid]
        blk_votes: Counter[str] = Counter()
        ranks_by_blk: dict[str, list[int]] = defaultdict(list)
        slot_votes: dict[str, Counter[str]] = defaultdict(Counter)

        for gr in grows:
            pb, prks = gene_to_placed_block("Ppe", gr["Ppe_gene"])
            fb, frks = gene_to_placed_block("Fve", gr["Fve_gene"])
            vb, vrks = ("unknown", [])
            if gr["Vvi_gene"] not in DEFAULT_UNASSIGNED_LABELS:
                vb, vrks = gene_to_placed_block("Vvi", gr["Vvi_gene"])
            m1b, _ = ("unknown", [])
            if gr["Mdo1_gene"] not in DEFAULT_UNASSIGNED_LABELS:
                m1b, _ = gene_to_placed_block("Mdo", gr["Mdo1_gene"])
            m2b, _ = ("unknown", [])
            if gr["Mdo2_gene"] not in DEFAULT_UNASSIGNED_LABELS:
                m2b, _ = gene_to_placed_block("Mdo", gr["Mdo2_gene"])

            if pb != "unknown":
                slot_votes["Ppe"][pb] += 1
                blk_votes[pb] += 1
                ranks_by_blk[pb].extend(prks)
                block_species_chr_votes[pb]["Ppe"][gr["Ppe_chr"]] += 1
            if fb != "unknown":
                slot_votes["Fve"][fb] += 1
                blk_votes[fb] += 1
                ranks_by_blk[fb].extend(frks)
                block_species_chr_votes[fb]["Fve"][gr["Fve_chr"]] += 1
            if vb != "unknown":
                slot_votes["Vvi"][vb] += 1
                blk_votes[vb] += 1
                ranks_by_blk[vb].extend(vrks)
                if m["Vvi_chr"] not in DEFAULT_UNASSIGNED_LABELS:
                    block_species_chr_votes[vb]["Vvi"][m["Vvi_chr"]] += 1
            if m1b != "unknown":
                slot_votes["Mdo1"][m1b] += 1
                blk_votes[m1b] += 1
            if m2b != "unknown":
                slot_votes["Mdo2"][m2b] += 1
                blk_votes[m2b] += 1

        def _top_blk(slot_name: str) -> str:
            c = slot_votes.get(slot_name)
            if not c:
                return "unknown"
            if resolution_independent_d3:
                car_votes: Counter[str] = Counter()
                for candidate_bid, count in c.items():
                    car_votes[block_to_car[candidate_bid]] += count
                dom_car = sorted(car_votes.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
                return sorted(
                    ((candidate_bid, count) for candidate_bid, count in c.items() if block_to_car[candidate_bid] == dom_car),
                    key=lambda kv: (-kv[1], kv[0]),
                )[0][0]
            return sorted(c.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]

        p_blk = _top_blk("Ppe")
        f_blk = _top_blk("Fve")
        m1_blk = _top_blk("Mdo1")
        m2_blk = _top_blk("Mdo2")
        m_any_blk = m1_blk if m1_blk != "unknown" else m2_blk

        if p_blk != "unknown" and f_blk != "unknown":
            n_fp_marker_mapped += 1
            if block_to_car[p_blk] == block_to_car[f_blk]:
                n_fp_marker_same_car += 1
            if m_any_blk != "unknown":
                n_3genus_mapped += 1
                if block_to_car[p_blk] == block_to_car[f_blk] == block_to_car[m_any_blk]:
                    n_3genus_same_car += 1

        if m["Mdo1_chr"] not in DEFAULT_UNASSIGNED_LABELS and m["Mdo2_chr"] not in DEFAULT_UNASSIGNED_LABELS:
            n_rbh_wgd_total += 1
            if m1_blk != "unknown" and m2_blk != "unknown":
                n_rbh_wgd_both += 1
                if block_to_car[m1_blk] == block_to_car[m2_blk]:
                    n_rbh_wgd_same_car += 1

        if blk_votes:
            if resolution_independent_d3:
                car_votes: Counter[str] = Counter()
                for candidate_bid, count in blk_votes.items():
                    car_votes[block_to_car[candidate_bid]] += count
                dom_car = sorted(car_votes.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
                dom_b = sorted(
                    ((candidate_bid, count) for candidate_bid, count in blk_votes.items() if block_to_car[candidate_bid] == dom_car),
                    key=lambda kv: (-kv[1], kv[0]),
                )[0][0]
            else:
                dom_b = sorted(blk_votes.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
            marker_dom_block[mid] = dom_b
            if ranks_by_blk[dom_b]:
                marker_atom_ranks[(mid, dom_b)] = [float(x) for x in ranks_by_blk[dom_b]]

    # ------------------------------------------------------------------
    # Gate 0: hard validity gates
    # ------------------------------------------------------------------
    leaf_chr_counts = {
        sp: len(result.nodes[sp].chromosomes) if sp in result.nodes else 0
        for sp in ALL_SPECIES
    }
    g1_ok = (
        inv.n_car_block_duplicates == 0
        and (inv.n_state_view_block_mismatch in (0, "unknown"))
        and (inv.is_valid if inv.mode == "directed" else inv.n_car_block_duplicates == 0)
    )
    g2_ok = all(leaf_chr_counts.get(sp, 0) == exp for sp, exp in EXPECTED_LEAVES.items())
    anchor_coverage = len(marker_dom_block) / max(1, len(markers))
    three_genus_cov = n_3genus_mapped / max(1, len(markers))
    g3_min = rubric["gate0"]["checks"]["G3_min_anchor_coverage"]["min_three_genus_marker_coverage"]
    g3_ok = three_genus_cov >= g3_min
    gate0_pass = bool(g1_ok and g2_ok and g3_ok)

    # ------------------------------------------------------------------
    # Dimension 1: Block Purity & Cross-Genus Ortholog Consistency (20)
    # ------------------------------------------------------------------
    blk_purity = compute_block_species_purity(
        block_species_chr_votes,
        species=INGROUP_DIPLOID_SPECIES,
        block_to_car=block_to_car,
    )
    n_eval_blks = int(blk_purity["n_blocks_evaluable"])
    n_clean_blks = n_eval_blks - int(blk_purity["n_blocks_any_species_lt80pct_chimeric"])
    clean_blk_rate = n_clean_blks / n_eval_blks if n_eval_blks > 0 else 0.0
    w_blk_purity = float(blk_purity["weighted_block_purity"]) if isinstance(blk_purity["weighted_block_purity"], float) else 0.0
    s_d1_1 = 12.0 * coverage_factor(anchor_coverage, 0.80) * (0.7 * w_blk_purity + 0.3 * clean_blk_rate)

    orth_cov = three_genus_cov
    orth_acc = n_3genus_same_car / max(1, n_3genus_mapped)
    s_d1_2 = 8.0 * coverage_factor(orth_cov, 0.75) * orth_acc
    s_d1 = s_d1_1 + s_d1_2

    # ------------------------------------------------------------------
    # Dimension 2: Ancestral Partition Quality (25)
    # ------------------------------------------------------------------
    marker_items = [
        (mid, bid, block_to_car[bid])
        for mid, bid in sorted(marker_dom_block.items())
    ]
    ref_ark9 = {str(m["marker_id"]): str(m["ark9_curated"]) for m in markers}
    ref_jung_raw = {str(m["marker_id"]): str(m["jung2012_fig4_raw"]) for m in markers}
    ref_cert_ros = cert_ref["components_by_node"]["Rosaceae"]

    dual_ref = compute_dual_reference_purity(
        marker_items,
        {
            "ark9_curated": ref_ark9,
            "jung2012_fig4_raw": ref_jung_raw,
            "certified_segments_rosaceae": ref_cert_ros,
        },
    )
    n_ark9_total = sum(1 for v in ref_ark9.values() if v not in DEFAULT_UNASSIGNED_LABELS)
    ark9_eval = dual_ref["ark9_curated"]
    ark9_cov = ark9_eval["n_items"] / max(1, n_ark9_total)
    ark9_clust = ark9_eval["car_clustering"]
    if ark9_clust["status"] == "evaluated":
        s_d2_1 = (
            15.0
            * coverage_factor(ark9_cov, 0.80)
            * (
                0.50 * max(0.0, float(ark9_clust["ari"]))
                + 0.25 * float(ark9_clust["homogeneity"])
                + 0.25 * float(ark9_clust["completeness"])
            )
        )
    else:
        s_d2_1 = 0.0

    n_cert_total = len(ref_cert_ros)
    cert_eval = dual_ref["certified_segments_rosaceae"]
    cert_cov = cert_eval["n_items"] / max(1, n_cert_total)
    cert_clust = cert_eval["car_clustering"]
    if cert_clust["status"] == "evaluated":
        s_d2_2 = (
            10.0
            * coverage_factor(cert_cov, 0.75)
            * (0.60 * float(cert_clust["v_measure"]) + 0.40 * float(cert_clust["reference_cohesion"]))
        )
    else:
        s_d2_2 = 0.0
    s_d2 = s_d2_1 + s_d2_2

    # ------------------------------------------------------------------
    # Dimension 3: Directed Adjacency & Orientation Fidelity (25)
    # ------------------------------------------------------------------
    leaf_chr_block_ori = extract_leaf_block_orientations(result, ALL_SPECIES)
    marker_rel_ori = infer_marker_block_relative_orientations(
        marker_dom_block,
        cert_ref["marker_species_orientations"],
        leaf_chr_block_ori,
    )
    proj_ros = project_certified_adjacencies(
        cert_ref["certified_by_node"]["Rosaceae"],
        marker_dom_block,
        marker_rel_ori,
        block_to_car=block_to_car,
        marker_atom_ranks=marker_atom_ranks,
    )
    is_directed, mod_s, mod_u = _extract_model_edges(ros_state, ros_node)
    ext_s, ext_u = _extant_block_adjacencies(result, ALL_SPECIES)
    block_dom_ark9 = ark9_eval.get("block_dominant_label", {})
    adj_eval = evaluate_block_adjacencies(
        proj_ros["ref_signed_inter"].keys(),
        proj_ros["ref_unsigned_inter"].keys(),
        mod_s,
        mod_u,
        is_directed=is_directed,
        block_dom_curated_chr=block_dom_ark9,
        extant_signed_by_blockpair=ext_s,
        extant_unsigned_by_blockpair=ext_u,
    )

    # Also compute marker-level end-to-end certified adjacency recovery (fair across
    # coarse contiguous blocks AND fine blocks: counts both within-block ori-OK and
    # inter-block signed-matched certified marker adjacencies).
    n_cert_ros = len(cert_ref["certified_by_node"]["Rosaceae"])
    n_cert_mapped = proj_ros["n_certified_both_mapped"]
    cert_adj_cov = n_cert_mapped / max(1, n_cert_ros)

    # Compute exact inter-block marker adjacency hits
    inter_signed_hits_markers = sum(
        len(v) for k, v in proj_ros["ref_signed_inter"].items() if k in mod_s
    ) if is_directed else 0
    inter_unsigned_hits_markers = sum(
        len(v) for k, v in proj_ros["ref_unsigned_inter"].items() if k in mod_u
    )
    within_ori_ok = int(proj_ros["within_block_ori_ok"])
    within_ori_eval = within_ori_ok + int(proj_ros["within_block_ori_conflict"])
    within_same_blk = int(proj_ros["n_certified_same_block"])

    # D3.1: certified adjacency F1
    # Use harmonic mean of:
    # - marker-level certified adjacency recall (within-block ori-OK + inter-block hit) / n_cert_mapped
    # - inter-block adjacency precision (or 1.0 if 0 false inter-block edges; capped at 0.60 if undirected)
    if is_directed:
        # Blend inter-block signed F1 with end-to-end marker adjacency recall so pipelines
        # that correctly merge whole chromosomes into single contiguous blocks aren't penalized
        # for having fewer inter-block boundaries.
        e2e_signed_recall = (
            (within_ori_ok + inter_signed_hits_markers) / max(1, within_ori_eval + sum(len(v) for v in proj_ros["ref_signed_inter"].values()))
            if (within_ori_eval + len(proj_ros["ref_signed_inter"])) > 0
            else 0.0
        )
        inter_s_f1 = float(adj_eval["signed_f1"]) if isinstance(adj_eval["signed_f1"], float) else 0.0
        # Cliff-free blend: always require inter-block F1 whenever inter-block reference edges exist;
        # only treat inter-block F1 as 1.0 if every certified adjacency is already absorbed inside
        # whole-chromosome blocks at high coverage (>=80% of total certified adjacencies).
        if adj_eval["n_signed_reference"] > 0:
            d3_1_metric = 0.6 * inter_s_f1 + 0.4 * e2e_signed_recall
        elif within_same_blk >= 0.80 * max(1, n_cert_ros):
            d3_1_metric = 0.6 * 1.0 + 0.4 * e2e_signed_recall
        else:
            d3_1_metric = 0.4 * e2e_signed_recall
        s_d3_1 = 12.0 * coverage_factor(cert_adj_cov, 0.75) * d3_1_metric
    else:
        u_f1 = float(adj_eval["unsigned_f1"]) if isinstance(adj_eval["unsigned_f1"], float) else 0.0
        e2e_u_recall = (within_same_blk + inter_unsigned_hits_markers) / max(1, n_cert_mapped)
        if adj_eval["n_unsigned_reference"] > 0:
            d3_1_metric = 0.6 * u_f1 + 0.4 * e2e_u_recall
        elif within_same_blk >= 0.80 * max(1, n_cert_ros):
            d3_1_metric = 0.6 * 1.0 + 0.4 * e2e_u_recall
        else:
            d3_1_metric = 0.4 * e2e_u_recall
        s_d3_1 = 12.0 * 0.60 * coverage_factor(cert_adj_cov, 0.75) * d3_1_metric

    # D3.2: within-block orientation fidelity (0 if undirected)
    if is_directed and isinstance(proj_ros["within_block_ori_fidelity"], float):
        ori_cov = within_ori_eval / max(1, within_same_blk)
        s_d3_2 = 5.0 * coverage_factor(ori_cov, 0.75) * float(proj_ros["within_block_ori_fidelity"])
    else:
        s_d3_2 = 0.0

    # D3.3: model edge safety (penalizes chimeric cross-ARK9 joins; 0 if 0 model edges!)
    n_mod_edges = len(mod_s) if is_directed else len(mod_u)
    if is_directed:
        n_chimeric = int(adj_eval["model_only_signed_breakdown"].get("chimeric_cross_chromosome", 0))
    else:
        # For undirected edges, count edges joining two blocks with distinct known ARK9 labels
        n_chimeric = sum(
            1
            for pair in mod_u
            if len(pair) == 2
            and block_dom_ark9.get(tuple(pair)[0], "unknown") not in DEFAULT_UNASSIGNED_LABELS
            and block_dom_ark9.get(tuple(pair)[1], "unknown") not in DEFAULT_UNASSIGNED_LABELS
            and block_dom_ark9[tuple(pair)[0]] != block_dom_ark9[tuple(pair)[1]]
        )
    if n_mod_edges > 0:
        edge_safety = 1.0 - n_chimeric / n_mod_edges
        s_d3_3 = 8.0 * edge_safety
    elif within_same_blk > 0 and anchor_coverage >= 0.50:
        # Zero inter-block edges but non-trivial single-block chromosomes: check block purity as safety proxy, capped at 0.5
        edge_safety = 0.5 * w_blk_purity
        s_d3_3 = 8.0 * edge_safety
    else:
        edge_safety = 0.0
        s_d3_3 = 0.0
    s_d3 = s_d3_1 + s_d3_2 + s_d3_3

    common_d3 = None
    if resolution_independent_d3:
        common_d3 = evaluate_marker_order_adjacencies(
            result,
            root_node="Rosaceae",
            genes_by_marker=genes_by_marker,
            gene_occ=gene_occ,
            gene_to_placed_block=gene_to_placed_block,
            block_to_car=block_to_car,
            marker_dom_block=marker_dom_block,
            marker_rel_ori=marker_rel_ori,
            atom_rank=atom_rank,
            certified_adjs=cert_ref["certified_by_node"]["Rosaceae"],
            marker_ark9=ref_ark9,
        )
        s_d3 = common_d3["s_d3"]
        s_d3_1 = common_d3["s_d3_1"]
        s_d3_2 = common_d3["s_d3_2"]
        s_d3_3 = common_d3["s_d3_3"]
        is_directed = common_d3["is_directed"]
        n_mod_edges = common_d3["n_mod_edges"]
        n_chimeric = common_d3["n_chimeric"]
        edge_safety = common_d3["edge_safety"]
        adj_eval = common_d3["adj_eval"]
        n_cert_mapped = common_d3["n_cert_mapped"]
        cert_adj_cov = common_d3["cert_adj_cov"]
        within_same_blk = 0
        within_ori_ok = 0
        within_ori_eval = 0
        proj_ros = dict(proj_ros)
        proj_ros.update(
            {
                "n_certified_both_mapped": n_cert_mapped,
                "certified_same_car_rate": common_d3["certified_same_car_rate"],
                "n_certified_same_block": 0,
                "within_block_ori_ok": 0,
                "within_block_ori_conflict": 0,
                "within_block_ori_fidelity": "not_applicable_marker_order",
            }
        )

    # ------------------------------------------------------------------
    branch_wgd = {f"{b.parent}->{b.child}": bool(b.has_wgd) for b in result.branches}
    target_wgd_ok = bool(branch_wgd.get("Spiraeoideae->Mdo", False))
    fp_wgd = sum(
        1
        for br in ("Rosaceae->Fve", "Rosaceae->Spiraeoideae", "Spiraeoideae->Ppe")
        if branch_wgd.get(br, False)
    )
    s_d4_1 = (3.0 if target_wgd_ok else 0.0) + max(0.0, 2.0 - 1.0 * fp_wgd)

    # D4.2: Curated 565-pair Malus WGD DCS consistency (exact MalDomGD1.0 coordinates)
    wgd_both = 0
    wgd_same_car = 0
    wgd_by_pair: dict[str, list[int]] = defaultdict(list)
    for row in wgd_pairs:
        g1_list = [] if row["mdo_genes_1"] == "unknown" else row["mdo_genes_1"].split(",")
        g2_list = [] if row["mdo_genes_2"] == "unknown" else row["mdo_genes_2"].split(",")
        c1_votes = [block_to_car[gene_to_placed_block("Mdo", g)[0]] for g in g1_list if gene_to_placed_block("Mdo", g)[0] != "unknown"]
        c2_votes = [block_to_car[gene_to_placed_block("Mdo", g)[0]] for g in g2_list if gene_to_placed_block("Mdo", g)[0] != "unknown"]
        c1 = _modal(c1_votes)
        c2 = _modal(c2_votes)
        if c1 != "unknown" and c2 != "unknown":
            wgd_both += 1
            same = int(c1 == c2)
            wgd_same_car += same
            wgd_by_pair[row["homoeolog_pair"]].append(same)
    wgd_cov = wgd_both / max(1, len(wgd_pairs))
    wgd_acc = wgd_same_car / max(1, wgd_both)
    rbh_wgd_cov = n_rbh_wgd_both / max(1, n_rbh_wgd_total)
    rbh_wgd_acc = n_rbh_wgd_same_car / max(1, n_rbh_wgd_both)
    s_d4_2 = (
        4.0 * coverage_factor(rbh_wgd_cov, 0.75) * rbh_wgd_acc
        + 4.0 * coverage_factor(wgd_cov, 0.50) * wgd_acc
    )

    # D4.3: Three evolutionary landmark checkpoints (7 points)
    ark9_breakdown = ark9_clust.get("per_true_breakdown", {}) if ark9_clust["status"] == "evaluated" else {}

    # 4.3.1 Pp01 fusion separation: ARK1 (Pp01 upper) and ARK2 (Pp01 lower) must have
    # distinct dominant CARs in Rosaceae root, weighted by their mean cohesion.
    ark1_info = ark9_breakdown.get("ARK1", {})
    ark2_info = ark9_breakdown.get("ARK2", {})
    pp01_separated = bool(
        ark1_info
        and ark2_info
        and ark1_info.get("dominant_pred") != ark2_info.get("dominant_pred")
    )
    if pp01_separated:
        pp01_cohesion = 0.5 * (float(ark1_info["cohesion"]) + float(ark2_info["cohesion"]))
        s_d4_3_pp01 = 2.5 * pp01_cohesion
    else:
        pp01_cohesion = 0.0
        s_d4_3_pp01 = 0.0

    # 4.3.2 Four conserved chromosomes (ARK3, ARK4, ARK5, ARK9) cohesion AND mutual separation
    dom_cars_4 = [ark9_breakdown.get(a, {}).get("dominant_pred") for a in FOUR_CONSERVED_ARKS if a in ark9_breakdown]
    dom_car_counts_4 = Counter(dom_cars_4)
    conserved_scores = []
    for a in FOUR_CONSERVED_ARKS:
        info = ark9_breakdown.get(a)
        if not info:
            conserved_scores.append(0.0)
            continue
        dom_c = info["dominant_pred"]
        # Penalize if two of the four conserved chromosomes were merged into the same CAR
        sep_factor = 1.0 / dom_car_counts_4[dom_c]
        conserved_scores.append(float(info["cohesion"]) * sep_factor)
    mean_conserved_cohesion = sum(conserved_scores) / len(FOUR_CONSERVED_ARKS)
    s_d4_3_conserved = 2.5 * mean_conserved_cohesion

    # 4.3.3 Pre-WGD Malus MC5/10 and MC3/11 pair symmetry (verified WGD pairing without
    # relying on Jung Fig. 4's contradictory 4-fis/3-fus step count)
    p5_10 = wgd_by_pair.get("5-10", [])
    p3_11 = wgd_by_pair.get("3-11", [])
    acc_5_10 = sum(p5_10) / len(p5_10) if p5_10 else 0.0
    acc_3_11 = sum(p3_11) / len(p3_11) if p3_11 else 0.0
    cov_5_10 = len(p5_10) / max(1, sum(1 for r in wgd_pairs if r["homoeolog_pair"] == "5-10"))
    cov_3_11 = len(p3_11) / max(1, sum(1 for r in wgd_pairs if r["homoeolog_pair"] == "3-11"))
    pre_wgd_sym = 0.5 * (coverage_factor(cov_5_10, 0.50) * acc_5_10 + coverage_factor(cov_3_11, 0.50) * acc_3_11)
    s_d4_3_prewgd = 2.0 * pre_wgd_sym

    s_d4_3 = s_d4_3_pp01 + s_d4_3_conserved + s_d4_3_prewgd
    s_d4 = s_d4_1 + s_d4_2 + s_d4_3

    # ------------------------------------------------------------------
    # Dimension 5: Cohesion & Robustness (10)
    # ------------------------------------------------------------------
    car_marker_counts = Counter(block_to_car[bid] for bid in marker_dom_block.values())
    total_placed_markers = sum(car_marker_counts.values())
    min_share = float(rubric["dimensions"]["D5_cohesion_and_robustness"]["items"]["D5_1_cohesion_and_car_band"]["major_car_min_share"])
    major_cars = [cid for cid, cnt in car_marker_counts.items() if total_placed_markers > 0 and (cnt / total_placed_markers) >= min_share]
    major_anchor_share = (
        sum(car_marker_counts[cid] for cid in major_cars) / total_placed_markers
        if total_placed_markers > 0
        else 0.0
    )
    band_sc = car_band_score(inv.n_car, 8, 12)
    s_d5_1 = 4.0 * major_anchor_share + 2.0 * band_sc

    # D5.2: Leave-Malus-out stability (3-genome Fve+Ppe+Vvi) + determinism
    lmo_ari: float | str = "unknown"
    lmo_n_compared = 0
    if compare_3g_export_dir is not None:
        res_3g = load_standard_bundle(compare_3g_export_dir)
    elif compare_3g_run_dir is not None and compare_3g_run_dir.is_dir():
        res_3g = run_pancake_reconstruction(
            compare_3g_run_dir,
            skeleton=skeleton,
            tree_newick=refs["tree_3g_newick"],
            ploidy_path=INPUTS / "ploidy_3genome.tsv",
            min_block_columns=min_block_columns,
            min_locus_columns=min_locus_columns,
            min_locus_fraction=min_locus_fraction,
            block_atom_order=block_atom_order,
            coll_dir=coll_dir,
            outgroup_recovery=outgroup_recovery,
        )
    else:
        res_3g = None
    if res_3g is not None:
        ros_3g = res_3g.nodes["Rosaceae"]
        b2c_3g = {
            str(bid): f"C3G{idx:02d}"
            for idx, ch in enumerate(ros_3g.chromosomes, start=1)
            for bid in ch.msu_order
        }
        occ_3g, _ = load_model_gene_occurrences(res_3g, compare_3g_export_dir or compare_3g_run_dir)
        lbl_4g, lbl_3g = [], []
        for m in markers:
            mid = str(m["marker_id"])
            if mid not in marker_dom_block:
                continue
            votes_3g: Counter[str] = Counter()
            for gr in genes_by_marker[mid]:
                for sp, col in (("Ppe", "Ppe_gene"), ("Fve", "Fve_gene")):
                    for rec in occ_3g.get((sp, gr[col]), ()):
                        if rec["block_id"] in b2c_3g:
                            votes_3g[b2c_3g[rec["block_id"]]] += 1
            if votes_3g:
                lbl_4g.append(block_to_car[marker_dom_block[mid]])
                lbl_3g.append(sorted(votes_3g.items(), key=lambda kv: (-kv[1], kv[0]))[0][0])
        lmo_n_compared = len(lbl_4g)
        if lmo_n_compared >= 2:
            lmo_ari = float(compute_partition_clustering(lbl_4g, lbl_3g)["ari"])

    s_d5_2_lmo = 3.0 * max(0.0, lmo_ari) if isinstance(lmo_ari, float) else "unknown"
    s_d5_2_det = (1.0 if determinism_ok is True else (0.0 if determinism_ok is False else "unknown"))
    s_d5_2_num = (s_d5_2_lmo if isinstance(s_d5_2_lmo, float) else 0.0) + (s_d5_2_det if isinstance(s_d5_2_det, float) else 0.0)
    missing_components: list[str] = []
    if not isinstance(s_d5_2_lmo, float):
        missing_components.append("D5_2_leave_malus_out")
    if not isinstance(s_d5_2_det, float):
        missing_components.append("D5_2_determinism")
    rubric_complete = len(missing_components) == 0
    s_d5 = s_d5_1 + s_d5_2_num

    # De-biased singleton-stripped CAR count (excluding 1-gene/1-column singleton CARs)
    _blk_sz = {
        str(m["msu_id"]): max(1, int(round(float(m.get("ref_columns") or len(m.get("atom_ids") or ()) or 1))))
        for m in result.msus
    }
    root_n_car_non_singleton = sum(
        1 for ch in ros_node.chromosomes if sum(_blk_sz.get(str(b), 1) for b in ch.msu_order) >= 2
    )
    band_sc_nonsing = car_band_score(root_n_car_non_singleton, 8, 12)
    s_d5_1_nonsing = 4.0 * major_anchor_share + 2.0 * band_sc_nonsing

    # Strict fixed full denominator (Hard Rule #4: never shrink RI_max on unknown)
    max_evaluable = 100.0
    total_raw = s_d1 + s_d2 + s_d3 + s_d4 + s_d5
    total_normalized_100 = round(100.0 * total_raw / max_evaluable, 2)
    resolution_independent_total = total_raw - s_d1_1
    resolution_independent_max = 88.0
    resolution_independent_100 = (
        round(100.0 * resolution_independent_total / resolution_independent_max, 2)
        if resolution_independent_d3
        else "not_applicable"
    )
    ri_nonsing_total = resolution_independent_total - s_d5_1 + s_d5_1_nonsing
    ri_100_singleton_debiased = (
        round(100.0 * ri_nonsing_total / resolution_independent_max, 2)
        if resolution_independent_d3
        else "not_applicable"
    )
    d3_channel_split = split_d3_channels(
        s_d3_1,
        s_d3_2,
        s_d3_3,
        ri_total_raw=resolution_independent_total,
        ri_max=resolution_independent_max,
        d2_parsimony_pts=s_d2_2,
        d2_parsimony_max=10.0,
        d3_3_source="published_curated_ARK9 (Jung 2012 + Ireland 2021)",
    )
    if not gate0_pass:
        run_status = "INVALID"
        ranked_score: float | str = "INVALID"
    elif not rubric_complete:
        run_status = "INCOMPLETE"
        ranked_score = "INCOMPLETE"
    else:
        run_status = "VALID"
        ranked_score = (
            resolution_independent_100
            if resolution_independent_d3
            else round(total_normalized_100, 2)
        )

    # Zero-weight diagnostics
    jung_raw_eval = dual_ref["jung2012_fig4_raw"]
    jung_raw_clust = jung_raw_eval["car_clustering"]

    report = {
        "rubric_version": rubric["rubric_version"] + ("_common_d3" if resolution_independent_d3 else ""),
        "tag": tag,
        "run_dir": str(run_dir),
        "export_dir": str(export_dir) if export_dir is not None else None,
        "skeleton": skeleton,
        "parameters": {
            "min_block_columns": min_block_columns,
            "min_locus_columns": min_locus_columns,
            "min_locus_fraction": min_locus_fraction,
            "use_ploidy": use_ploidy,
            "resolution_independent_d3": resolution_independent_d3,
            "block_atom_order": block_atom_order,
        },
        "status": run_status,
        "rubric_complete": rubric_complete,
        "missing_components": missing_components,
        "gate0": {
            "pass": gate0_pass,
            "G1_graph_invariants": {"pass": g1_ok, "report": inv.to_dict()},
            "G2_extant_chromosomes": {"pass": g2_ok, "observed": leaf_chr_counts, "expected": EXPECTED_LEAVES},
            "G3_min_anchor_coverage": {"pass": g3_ok, "observed_3genus_marker_cov": round(three_genus_cov, 4), "min_required": g3_min},
        },
        "scores": {
            "total_score": round(total_raw, 2),
            "max_evaluable": round(max_evaluable, 2),
            "normalized_100": total_normalized_100,
            "resolution_independent_total": round(resolution_independent_total, 2) if resolution_independent_d3 else "not_applicable",
            "resolution_independent_max": round(resolution_independent_max, 2) if resolution_independent_d3 else "not_applicable",
            "resolution_independent_100": resolution_independent_100,
            "RI_100_singleton_debiased": ri_100_singleton_debiased,
            "RI_100_independent_d3_only": d3_channel_split["RI_100_independent_d3_only"],
            "RI_100_strict_parsimony_free": d3_channel_split["RI_100_strict_parsimony_free"],
            "resolution_independent_note": "Excludes native-block D1.1 (12 points), which is trivially saturated by singleton-gene blocks; D3 uses marker order. Full denominator 88.0 is never shrunk on unknown items.",
            "ranked_score": ranked_score,
            "D1_block_purity": {
                "score": round(s_d1, 2),
                "max": 20.0,
                "D1_1_diploid_block_purity": round(s_d1_1, 2),
                "D1_2_cross_genus_ortholog": round(s_d1_2, 2),
            },
            "D2_ancestral_partition": {
                "score": round(s_d2, 2),
                "max": 25.0,
                "D2_1_ark9_curated": round(s_d2_1, 2),
                "D2_2_certified_segments": round(s_d2_2, 2),
            },
            "D3_adjacency_and_orientation": {
                "score": round(s_d3, 2),
                "max": 25.0,
                "mode": (
                    ("directed_marker_order" if is_directed else "undirected_marker_order_capped_0.60")
                    if resolution_independent_d3
                    else ("directed" if is_directed else "undirected_capped_0.60")
                ),
                "D3_1_certified_adjacency": round(s_d3_1, 2),
                "D3_2_within_block_orientation": round(s_d3_2, 2),
                "D3_3_model_edge_safety": round(s_d3_3, 2),
                "channel_split": d3_channel_split,
                "resolution": "independent_marker_order" if resolution_independent_d3 else "native_blocks",
                "safety_coverage": round(common_d3["safety_coverage"], 4) if common_d3 else None,
                "n_safety_evaluable": common_d3["n_safety_evaluable"] if common_d3 else None,
            },
            "D4_polyploidy_and_landmarks": {
                "score": round(s_d4, 2),
                "max": 20.0,
                "D4_1_wgd_branch": round(s_d4_1, 2),
                "D4_2_wgd_dcs_565": round(s_d4_2, 2),
                "D4_3_landmarks": {
                    "score": round(s_d4_3, 2),
                    "pp01_separation": round(s_d4_3_pp01, 2),
                    "four_conserved": round(s_d4_3_conserved, 2),
                    "pre_wgd_mc5_10_mc3_11": round(s_d4_3_prewgd, 2),
                },
            },
            "D5_cohesion_and_robustness": {
                "score": round(s_d5, 2),
                "max_evaluable": 10.0,
                "D5_1_cohesion_and_car_band": round(s_d5_1, 2),
                "D5_1_non_singleton_band": round(s_d5_1_nonsing, 2),
                "D5_2_leave_malus_out": round(s_d5_2_lmo, 2) if isinstance(s_d5_2_lmo, float) else "unknown",
                "D5_2_determinism": s_d5_2_det,
            },
        },
        "metrics": {
            "n_blocks_catalog": len(result.msus),
            "n_blocks_placed": len(placed_blocks),
            "root_n_car": inv.n_car,
            "root_n_car_non_singleton": root_n_car_non_singleton,
            "root_n_major_car_ge2pct": len(major_cars),
            "major_anchor_share": round(major_anchor_share, 4),
            "anchor_coverage": round(anchor_coverage, 4),
            "diploid_block_purity": {
                "weighted_block_purity": blk_purity["weighted_block_purity"],
                "mean_block_purity": blk_purity["mean_block_purity"],
                "n_blocks_evaluable": n_eval_blks,
                "clean_block_rate_ge80": round(clean_blk_rate, 4),
                "per_species": blk_purity["per_species"],
            },
            "cross_genus_orthologs": {
                "n_markers_total": len(markers),
                "n_3genus_mapped": n_3genus_mapped,
                "coverage": round(orth_cov, 4),
                "same_car_rate": round(orth_acc, 4),
                "fve_ppe_mapped": n_fp_marker_mapped,
                "fve_ppe_same_car_rate": round(n_fp_marker_same_car / max(1, n_fp_marker_mapped), 4),
            },
            "ark9_curated": {
                "coverage": round(ark9_cov, 4),
                "n_items": ark9_eval["n_items"],
                "weighted_block_purity": ark9_eval["weighted_block_purity"],
                "weighted_car_purity": ark9_eval["weighted_car_purity"],
                "clustering": ark9_clust,
            },
            "certified_segments_rosaceae": {
                "coverage": round(cert_cov, 4),
                "n_items": cert_eval["n_items"],
                "weighted_car_purity": cert_eval["weighted_car_purity"],
                "clustering": {k: v for k, v in cert_clust.items() if k != "per_true_breakdown"},
            },
            "adjacencies_rosaceae": {
                "certified_total": n_cert_ros,
                "certified_both_mapped": n_cert_mapped,
                "certified_same_car_rate": proj_ros["certified_same_car_rate"],
                "certified_same_block": within_same_blk,
                "within_block_ori_ok": within_ori_ok,
                "within_block_ori_conflict": proj_ros["within_block_ori_conflict"],
                "within_block_ori_fidelity": proj_ros["within_block_ori_fidelity"],
                "inter_block_eval": {k: v for k, v in adj_eval.items() if k != "model_only_signed_edges"},
                "n_chimeric_cross_ark9": n_chimeric,
                "edge_safety": round(edge_safety, 4),
                "resolution": "independent_marker_order" if resolution_independent_d3 else "native_blocks",
                "n_marker_positions": len(common_d3["positions_by_marker"]) if common_d3 else "unknown",
                "n_safety_evaluable": common_d3["n_safety_evaluable"] if common_d3 else "unknown",
                "safety_coverage": round(common_d3["safety_coverage"], 4) if common_d3 else "unknown",
                "end_to_end_signed_recall": common_d3["end_to_end_signed_recall"] if common_d3 else "unknown",
                "end_to_end_unsigned_recall": common_d3["end_to_end_unsigned_recall"] if common_d3 else "unknown",
                "relative_order_ok": common_d3["relative_order_ok"] if common_d3 else "unknown",
                "relative_order_eval": common_d3["relative_order_eval"] if common_d3 else "unknown",
                "relative_order_fidelity": common_d3["relative_order_fidelity"] if common_d3 else "unknown",
                "ambiguous_tied_boundaries": common_d3["ambiguous_tied_boundaries"] if common_d3 else "unknown",
            },
            "wgd_and_landmarks": {
                "branch_wgd": branch_wgd,
                "blind_wgd_run": not use_ploidy,
                "rbh_wgd_479_both_mapped": n_rbh_wgd_both,
                "rbh_wgd_479_coverage": round(rbh_wgd_cov, 4),
                "rbh_wgd_479_same_car_rate": round(rbh_wgd_acc, 4),
                "wgd_dcs_565_both_mapped": wgd_both,
                "wgd_dcs_565_coverage": round(wgd_cov, 4),
                "wgd_dcs_565_same_car_rate": round(wgd_acc, 4),
                "pp01_separated": pp01_separated,
                "pp01_mean_cohesion": round(pp01_cohesion, 4),
                "four_conserved_mean_cohesion": round(mean_conserved_cohesion, 4),
                "pre_wgd_5_10_acc": round(acc_5_10, 4),
                "pre_wgd_5_10_cov": round(cov_5_10, 4),
                "pre_wgd_3_11_acc": round(acc_3_11, 4),
                "pre_wgd_3_11_cov": round(cov_3_11, 4),
            },
            "robustness": {
                "leave_malus_out_ari": lmo_ari,
                "leave_malus_out_n_compared": lmo_n_compared,
                "determinism_pass": determinism_ok,
                "canonical_digest": digest1,
            },
        },
        "diagnostics_zero_weight": {
            "root_n_vs_9": {"root_n": inv.n_car, "delta_vs_9": inv.n_car - 9},
            "catalog_blocks_vs_49": {"catalog": len(result.msus), "placed": len(placed_blocks)},
            "jung2012_fig4_raw_clustering": {
                "ari": jung_raw_clust.get("ari"),
                "homogeneity": jung_raw_clust.get("homogeneity"),
                "completeness": jung_raw_clust.get("completeness"),
                "weighted_car_purity": jung_raw_eval.get("weighted_car_purity"),
                "note": "Raw Jung 2012 Fig. 4 A1-A9 (diagnostic only; merges Pp08+Pp01_lower and splits Gillenia Chr05)",
            },
        },
    }

    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "rubric_score.json").write_text(
            json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
        )
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--run-dir", type=Path)
    source.add_argument("--export-dir", type=Path)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--skeleton", choices=("contiguous", "msu"), default="contiguous")
    parser.add_argument("--min-block-columns", type=int, default=120)
    parser.add_argument("--min-locus-columns", type=int, default=None)
    parser.add_argument("--min-locus-fraction", type=float, default=0.25)
    parser.add_argument("--no-ploidy", action="store_true", help="Run blind WGD detection without ploidy.tsv")
    parser.add_argument("--compare-3g-run-dir", type=Path, default=None)
    parser.add_argument("--compare-3g-export-dir", type=Path, default=None)
    parser.add_argument("--replicate-export-dir", type=Path, default=None)
    parser.add_argument("--resolution-independent-d3", action="store_true")
    parser.add_argument("--block-atom-order", choices=("reference", "medoid"), default="medoid")
    parser.add_argument("--check-determinism", action="store_true")
    parser.add_argument("--out-dir", type=Path, default=None)
    args = parser.parse_args(argv)

    out_dir = args.out_dir or (BENCH / "results" / "scored" / args.tag)
    rep = evaluate_pancake_run(
        args.run_dir,
        tag=args.tag,
        skeleton=args.skeleton,
        min_block_columns=args.min_block_columns,
        min_locus_columns=args.min_locus_columns,
        min_locus_fraction=args.min_locus_fraction,
        use_ploidy=not args.no_ploidy,
        compare_3g_run_dir=args.compare_3g_run_dir,
        compare_3g_export_dir=args.compare_3g_export_dir,
        export_dir=args.export_dir,
        replicate_export_dir=args.replicate_export_dir,
        resolution_independent_d3=args.resolution_independent_d3,
        block_atom_order=args.block_atom_order,
        check_determinism=args.check_determinism,
        out_dir=out_dir,
    )
    sc = rep["scores"]
    m = rep["metrics"]
    print(
        f"[{rep['status']:7s}] {args.tag:24s} | Norm100={sc['normalized_100']:6.2f} "
        f"| D1={sc['D1_block_purity']['score']:5.2f}/20 D2={sc['D2_ancestral_partition']['score']:5.2f}/25 "
        f"D3={sc['D3_adjacency_and_orientation']['score']:5.2f}/25 D4={sc['D4_polyploidy_and_landmarks']['score']:5.2f}/20 "
        f"D5={sc['D5_cohesion_and_robustness']['score']:4.2f}/{sc['D5_cohesion_and_robustness']['max_evaluable']:.0f} "
        f"| CAR={m['root_n_car']:2d} 3g_cov={m['cross_genus_orthologs']['coverage']:.1%} ARK9_ARI={m['ark9_curated']['clustering']['ari']} "
        f"RBH_WGD={m['wgd_and_landmarks']['rbh_wgd_479_same_car_rate']:.1%}({m['wgd_and_landmarks']['rbh_wgd_479_coverage']:.1%})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
