#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Pipeline-agnostic five-dimension scoring rubric (sunflower_ostevik2020_v1.0
+ resolution-independent common_comparison_v1 RI_100) for the Ostevik et al.
(2020) sunflower benchmark.

Supports both direct PANCAKE runs (``--run-dir``) and external-tool common
4-file bundles (``--export-dir`` with ``leaf_blocks.tsv``,
``ancestral_karyotype.json``, ``branch_wgd.tsv``, ``atoms.tsv``).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path
from types import SimpleNamespace
from typing import Any


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

BENCH = Path(__file__).resolve().parents[1]
REPO = BENCH.parents[2]
INPUTS = BENCH / "inputs"
CACHE = Path(os.environ.get("SUNFLOWER_CACHE", str(_resolve_data_root() / "sunflower_ostevik2020"))).expanduser()

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
for _sp in sorted((REPO / ".venv" / "lib").glob("python*/site-packages")):
    if str(_sp) not in sys.path:
        sys.path.insert(0, str(_sp))

from pancake.ancestral import (  # noqa: E402
    KaryotypeConfig,
    canonical_directed_adjacency,
    reconstruct_contiguous_karyotypes,
    reconstruct_multigenome_karyotypes,
)
from pancake.evaluate.structure import (  # noqa: E402
    DEFAULT_UNASSIGNED_LABELS,
    certified_ancestral_marker_adjacencies,
    check_node_graph_invariants,
    compute_partition_clustering,
    directed_adjacencies_from_marker_orders,
    evaluate_block_adjacencies,
    extract_leaf_block_orientations,
    infer_marker_block_relative_orientations,
    load_model_gene_occurrences,
    split_d3_channels,
)

UNASSIGNED_LABELS = set(DEFAULT_UNASSIGNED_LABELS) | {
    "NA",
    "na",
    "unknown_unclassified",
    "open_tie_A04_A07",
}

HELIANTHUS_TAXA = ("H_annuus", "H_argophyllus", "H_anomalus", "H_debilis")
ALL_SPECIES = HELIANTHUS_TAXA + ("Mikania_micrantha", "Lactuca_sativa")
PANEL_SPECIES = {
    "6g": ALL_SPECIES,
    "5g_no_lactuca": HELIANTHUS_TAXA + ("Mikania_micrantha",),
}
PANEL_TREES = {
    "6g": INPUTS / "tree_assemblies.nwk",
    "5g_no_lactuca": INPUTS / "tree_5g_no_lactuca.nwk",
}
PANEL_PLOIDY = {
    "6g": INPUTS / "ploidy_assemblies.tsv",
    "5g_no_lactuca": INPUTS / "ploidy_5g_no_lactuca.tsv",
}
NODE_DESCENDANT_HEL = {
    "A_Hel": ("H_annuus", "H_argophyllus", "H_anomalus", "H_debilis"),
    "A_ann_arg": ("H_annuus", "H_argophyllus"),
    "A_pet_clade": ("H_anomalus", "H_debilis"),
}
COLLINEAR_NUMS = {1, 2, 3, 5, 8, 9, 10, 11, 14}
HOTSPOT_NUMS = {4, 6, 7, 12, 13, 15, 16, 17}
ARG_PAPER_PAIRS = {(4, 7), (6, 15), (12, 16)}
EXPECTED_WGD_BRANCH = {
    "6g": "Root->A_Heliantheae",
    "5g_no_lactuca": None,
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def coverage_factor(cov: float, target: float = 0.75) -> float:
    if target <= 0:
        return 1.0
    return min(1.0, max(0.0, cov / target))


def chr_num_from_han(chrom: str) -> int | None:
    if not chrom.startswith("Han"):
        return None
    digits = "".join(ch for ch in chrom if ch.isdigit())
    if not digits:
        return None
    val = int(digits)
    return val if 1 <= val <= 17 else None


def load_beds(panel: str) -> dict[str, dict[str, dict[str, Any]]]:
    beds: dict[str, dict[str, dict[str, Any]]] = {}
    for sp in PANEL_SPECIES[panel]:
        sp_map: dict[str, dict[str, Any]] = {}
        for r in read_tsv(CACHE / "beds" / f"{sp}.bed"):
            sp_map[str(r["gene_id"]).strip()] = {
                "chr": str(r["chr"]).strip(),
                "start": int(r["start"]),
                "end": int(r["end"]),
                "strand": str(r["strand"]).strip(),
                "order": int(r["order"]),
            }
        beds[sp] = sp_map
    return beds


def load_rbh_markers() -> tuple[list[dict[str, str]], dict[str, list[dict[str, str]]]]:
    markers = read_tsv(INPUTS / "independent_rbh_markers.tsv")
    genes_by_m: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in read_tsv(INPUTS / "independent_rbh_genes.tsv"):
        genes_by_m[row["marker_id"]].append(row)
    return markers, genes_by_m


def build_independent_certified_reference(
    markers: list[dict[str, str]],
    panel: str,
) -> dict[str, Any]:
    raw: dict[str, dict[str, list[tuple[int, str, str]]]] = defaultdict(lambda: defaultdict(list))
    marker_sp_ori: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    for m in markers:
        mid = str(m["marker_id"])
        for sp in PANEL_SPECIES[panel]:
            ch = str(m.get(f"{sp}_chr") or "").strip()
            ori = str(m.get(f"{sp}_ori") or "").strip()
            if not ch or ch in UNASSIGNED_LABELS or ori not in {"+", "-"}:
                continue
            raw[sp][ch].append((int(m[f"{sp}_order"]), mid, ori))
            marker_sp_ori[mid].append((sp, ch, ori))

    orders: dict[str, dict[str, list[tuple[str, str]]]] = {}
    for sp, chrs in raw.items():
        orders[sp] = {}
        for ch, items in chrs.items():
            items.sort(key=lambda x: (x[0], x[1]))
            orders[sp][ch] = [(mid, ori) for _, mid, ori in items]

    sp_adjs = directed_adjacencies_from_marker_orders(orders)
    tree_newick = PANEL_TREES[panel].read_text(encoding="utf-8").strip()
    certified_by_node = certified_ancestral_marker_adjacencies(
        tree_newick,
        sp_adjs,
        min_branches=2,
        include_root=False,
        enforce_degree_one=True,
    )
    return {
        "orders": orders,
        "species_adjs": sp_adjs,
        "certified_by_node": certified_by_node,
        "marker_species_orientations": dict(marker_sp_ori),
    }


def run_pancake_reconstruction(
    run_dir: Path,
    *,
    panel: str,
    skeleton: str,
    coll_dir: Path | None,
    min_block_columns: int,
    use_clsb: bool,
    use_spanning: bool,
    outgroup_recovery: bool,
    scaffold_genomes: tuple[str, ...],
    block_atom_order: str,
) -> Any:
    tree_newick = PANEL_TREES[panel].read_text(encoding="utf-8").strip()
    ploidy_path = PANEL_PLOIDY[panel]
    p_arg = ploidy_path if ploidy_path.is_file() else None
    if skeleton == "contiguous":
        cfg_kwargs: dict[str, Any] = {
            "min_block_columns": min_block_columns,
            "clsb_merge": use_clsb,
            "outgroup_recovery": outgroup_recovery,
            "block_atom_order": block_atom_order,
        }
        if scaffold_genomes:
            cfg_kwargs["scaffold_genomes"] = scaffold_genomes
        cfg = KaryotypeConfig(**cfg_kwargs)
        return reconstruct_contiguous_karyotypes(
            run_dir,
            tree_newick=tree_newick,
            ploidy_path=p_arg,
            config=cfg,
            spanning_coll_dir=coll_dir if (use_spanning and coll_dir and coll_dir.is_dir()) else None,
        )
    if skeleton == "msu":
        return reconstruct_multigenome_karyotypes(
            run_dir,
            tree_newick=tree_newick,
            ploidy_path=p_arg,
            color_frame="auto",
            include_intermediates=False,
            min_msu_columns=min_block_columns,
            skeleton="msu",
        )
    raise ValueError(f"unsupported skeleton: {skeleton!r}")


def _canonical_karyotype_digest(result: Any, nodes: tuple[str, ...]) -> str:
    payload_obj: dict[str, Any] = {}
    for nid in nodes:
        if nid not in result.nodes:
            continue
        node = result.nodes[nid]
        state = result.nodes_result.nodes.get(nid)
        oriented = list(getattr(state, "oriented_chromosomes", ()) or ()) if state is not None else []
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
                min(
                    tuple(str(b) for b in ch.msu_order),
                    tuple(reversed([str(b) for b in ch.msu_order])),
                )
                for ch in node.chromosomes
            )
        payload_obj[nid] = canon
    payload = json.dumps(payload_obj, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()[:16]


def export_standard_bundle(
    result: Any, run_dir: Path, out_dir: Path, root_node: str = "A_Hel"
) -> None:
    """Write the pipeline-agnostic 4-file common bundle."""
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
                cars.append(
                    {"car_id": f"{nid}_C{idx:02d}", "blocks": [[str(b), str(o)] for b, o in och]}
                )
        else:
            for idx, ch in enumerate(node.chromosomes, start=1):
                cars.append(
                    {
                        "car_id": f"{nid}_C{idx:02d}",
                        "blocks": [[str(b), "unknown"] for b in ch.msu_order],
                    }
                )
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
        {
            "branch": f"{b.parent}->{b.child}",
            "has_wgd": int(bool(b.has_wgd)),
            "detail": str(getattr(b, "wgd_detail", "")),
        }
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
        [
            "atom_id",
            "block_id",
            "genes",
            "orientation",
            "column_ids",
            "canonical_column_ids",
            "instance_id",
            "atom_orientation",
        ],
        atom_rows,
    )


def load_standard_bundle(export_dir: Path) -> Any:
    payload = json.loads((export_dir / "ancestral_karyotype.json").read_text(encoding="utf-8"))
    if payload.get("coordinate_system", "gene_order") != "gene_order" or int(
        payload.get("gene_order_base", 1)
    ) != 1:
        raise ValueError("common bundles require 1-based gene_order coordinates")
    root_node = str(payload.get("root_node") or "A_Hel")
    leaf_rows = read_tsv(export_dir / "leaf_blocks.tsv")
    leaf_by_sp_chr: dict[str, dict[str, list[dict[str, str]]]] = defaultdict(
        lambda: defaultdict(list)
    )
    present_leaf_species: set[str] = set()
    for row in leaf_rows:
        sp = str(row["genome"])
        present_leaf_species.add(sp)
        leaf_by_sp_chr[sp][str(row["chr_id"])].append(row)

    nodes: dict[str, Any] = {}
    states: dict[str, Any] = {}
    for sp in ALL_SPECIES:
        if sp not in present_leaf_species:
            continue
        bed_path = CACHE / "beds" / f"{sp}.bed"
        if bed_path.is_file():
            with bed_path.open(encoding="utf-8") as fh:
                chr_ids = list(
                    dict.fromkeys(
                        line.split("\t")[0]
                        for line in fh
                        if line.strip() and not line.startswith("#") and not line.startswith("chr\t")
                    )
                )
        else:
            chr_ids = sorted(leaf_by_sp_chr.get(sp, ()))
        chromosomes = []
        for chr_id in chr_ids:
            rows = sorted(
                leaf_by_sp_chr.get(sp, {}).get(chr_id, ()),
                key=lambda r: (int(r["start_order"]), int(r["end_order"]), str(r["block_id"])),
            )
            if not rows:
                continue
            blocks = [
                SimpleNamespace(
                    msu_id=str(r["block_id"]),
                    start=int(r["start_order"]),
                    end=int(r["end_order"]),
                    orientation=str(r.get("orientation") or "unknown"),
                    n_columns=int(r.get("n_columns") or 1),
                    status="present",
                )
                for r in rows
            ]
            chromosomes.append(
                SimpleNamespace(
                    chr_id=chr_id,
                    blocks=blocks,
                    msu_order=[str(r["block_id"]) for r in rows],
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
            kind="internal", node_id=nid, chromosomes=chromosomes, n_ambiguous=0
        )
        states[nid] = SimpleNamespace(
            node=nid,
            oriented_chromosomes=oriented,
            chromosomes=undirected,
            directed_adjacencies=directed_adjs,
            proposed_directed_adjacencies=directed_adjs,
            adjacency_conflicts=[],
        )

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


def _top_block_by_car(votes: Counter[str], block_to_car: dict[str, str]) -> str:
    if not votes:
        return "unknown"
    car_tot: Counter[str] = Counter()
    for b, c in votes.items():
        car_tot[block_to_car[b]] += c
    top_car, top_cnt = sorted(car_tot.items(), key=lambda kv: (-kv[1], kv[0]))[0]
    if top_cnt / sum(car_tot.values()) < 0.50:
        return "unknown"
    in_car = [(b, c) for b, c in votes.items() if block_to_car[b] == top_car]
    in_car.sort(key=lambda kv: (-kv[1], kv[0]))
    return in_car[0][0]


def _map_markers_at_node(
    node: Any,
    markers: list[dict[str, str]],
    genes_by_m: dict[str, list[dict[str, str]]],
    gene_occ: dict[tuple[str, str], list[dict]],
    active_taxa: tuple[str, ...],
) -> dict[str, Any]:
    block_to_car: dict[str, str] = {}
    for idx, ch in enumerate(node.chromosomes, start=1):
        cid = f"CAR{idx:04d}"
        for bid in ch.msu_order:
            block_to_car[str(bid)] = cid
    placed_blocks = set(block_to_car)

    def gene_to_placed_block(sp: str, gid: str) -> str:
        obs = {
            str(o["block_id"])
            for o in gene_occ.get((sp, gid), ())
            if str(o["block_id"]) in placed_blocks
        }
        return next(iter(obs)) if len(obs) == 1 else "unknown"

    marker_dom_block: dict[str, str] = {}
    marker_dom_car: dict[str, str] = {}
    n_4hel_mapped = 0
    n_4hel_same_car = 0

    for m in markers:
        mid = m["marker_id"]
        blk_votes: Counter[str] = Counter()
        sp_votes: dict[str, Counter[str]] = defaultdict(Counter)
        for gr in genes_by_m.get(mid, ()):
            for sp in active_taxa:
                gid = str(gr.get(sp) or "").strip()
                if not gid:
                    continue
                gb = gene_to_placed_block(sp, gid)
                if gb != "unknown":
                    blk_votes[gb] += 1
                    sp_votes[sp][gb] += 1

        sp_cars = []
        for sp in active_taxa:
            sb = _top_block_by_car(sp_votes[sp], block_to_car)
            if sb != "unknown":
                sp_cars.append(block_to_car[sb])
        if len(sp_cars) >= 2:
            n_4hel_mapped += 1
            if len(sp_cars) == len(active_taxa) and len(set(sp_cars)) == 1:
                n_4hel_same_car += 1

        dom_b = _top_block_by_car(blk_votes, block_to_car)
        if dom_b != "unknown":
            marker_dom_block[mid] = dom_b
            marker_dom_car[mid] = block_to_car[dom_b]

    return {
        "block_to_car": block_to_car,
        "placed_blocks": placed_blocks,
        "gene_to_placed_block": gene_to_placed_block,
        "marker_dom_block": marker_dom_block,
        "marker_dom_car": marker_dom_car,
        "n_taxa_mapped": n_4hel_mapped,
        "n_taxa_same_car": n_4hel_same_car,
    }


def _evaluate_marker_order_d3_node(
    result: Any,
    *,
    node_id: str,
    genes_by_m: dict[str, list[dict[str, str]]],
    gene_occ: dict[tuple[str, str], list[dict]],
    gene_to_placed_block: Any,
    block_to_car: dict[str, str],
    marker_dom_block: dict[str, str],
    marker_rel_ori: dict[str, str],
    atom_rank: dict[str, dict[str, int]],
    certified_adjs: set,
    marker_proto_label: dict[str, str],
    active_taxa: tuple[str, ...],
) -> dict[str, Any]:
    node = result.nodes[node_id]
    state = result.nodes_result.nodes[node_id]
    oriented = list(getattr(state, "oriented_chromosomes", ()) or ())
    is_directed = bool(oriented)
    car_sequences: dict[str, list[tuple[str, str]]] = {}
    if is_directed:
        for idx, seq in enumerate(oriented, start=1):
            normalized = [(str(b), str(o)) for b, o in seq]
            cid = block_to_car.get(normalized[0][0], f"CAR{idx:04d}") if normalized else f"CAR{idx:04d}"
            car_sequences[cid] = normalized
    else:
        for idx, ch in enumerate(node.chromosomes, start=1):
            car_sequences[f"CAR{idx:04d}"] = [(str(b), "unknown") for b in ch.msu_order]

    block_frames: dict[tuple[str, str], tuple[int, str, int]] = {}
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
        sp_observations: dict[str, list[tuple[int, float]]] = defaultdict(list)
        for rank_idx, gr in enumerate(genes_by_m.get(mid, ())):
            for sp in active_taxa:
                gid = str(gr.get(sp) or "").strip()
                if not gid:
                    continue
                gb = gene_to_placed_block(sp, gid)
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
                    observations.append((rank_idx, position))
                    sp_observations[sp].append((rank_idx, position))
        if not observations:
            continue

        chosen_obs: list[tuple[int, float]] = []
        for pref_sp in ("H_annuus", "H_argophyllus", "H_anomalus", "H_debilis"):
            uniq = sorted(set(sp_observations.get(pref_sp, ())))
            if len(uniq) >= 2:
                chosen_obs = uniq
                break
        direction_votes: Counter[str] = Counter()
        for (r1, p1), (r2, p2) in zip(chosen_obs, chosen_obs[1:]):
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
                ori = rel if frame[1] == "+" else ("+" if rel == "-" else "-")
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
        for g1, g2 in zip(groups, groups[1:]):
            if len(g1) != 1 or len(g2) != 1:
                ambiguous_tied_boundaries += 1
                continue
            (_, m1), (_, m2) = g1[0], g2[0]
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
    ref_signed = {adj for adj in certified_adjs if adj[0][0] in mapped and adj[1][0] in mapped}
    ref_unsigned = {frozenset((adj[0][0], adj[1][0])) for adj in ref_signed}
    n_cert_total = len(certified_adjs)
    n_cert_mapped = len(ref_signed)
    cert_cov = n_cert_mapped / max(1, n_cert_total)
    adj_eval = evaluate_block_adjacencies(
        ref_signed,
        ref_unsigned,
        model_signed,
        model_unsigned,
        is_directed=is_directed,
        block_dom_curated_chr=marker_proto_label,
    )
    same_car = sum(
        1
        for adj in ref_signed
        if positions_by_marker[adj[0][0]]["car"] == positions_by_marker[adj[1][0]]["car"]
    )
    rel_ok = 0
    rel_eval = 0
    for (m1, e1), (m2, e2) in ref_signed:
        loc1 = positions_by_marker[m1]
        loc2 = positions_by_marker[m2]
        if loc1["car"] != loc2["car"]:
            continue
        o1, o2 = str(loc1["orientation"]), str(loc2["orientation"])
        if o1 not in {"+", "-"} or o2 not in {"+", "-"}:
            continue
        eff_e1 = e1 if o1 == "+" else ("h" if e1 == "t" else "t")
        eff_e2 = e2 if o2 == "+" else ("h" if e2 == "t" else "t")
        p1, p2 = float(loc1["position"]), float(loc2["position"])
        if p1 == p2:
            continue
        rel_eval += 1
        if (eff_e1 == "t" and eff_e2 == "h" and p1 <= p2) or (
            eff_e1 == "h" and eff_e2 == "t" and p1 >= p2
        ):
            rel_ok += 1

    e2e_s = rel_ok / max(1, n_cert_mapped)
    e2e_u = same_car / max(1, n_cert_mapped)
    rel_fid = rel_ok / max(1, rel_eval)
    rel_cov = rel_eval / max(1, n_cert_mapped)
    if is_directed:
        sf1 = float(adj_eval["signed_f1"]) if isinstance(adj_eval["signed_f1"], float) else 0.0
        d3_1_u = coverage_factor(cert_cov, 0.75) * (0.6 * sf1 + 0.4 * e2e_s)
        d3_2_u = coverage_factor(rel_cov, 0.75) * rel_fid
    else:
        uf1 = float(adj_eval["unsigned_f1"]) if isinstance(adj_eval["unsigned_f1"], float) else 0.0
        d3_1_u = 0.60 * coverage_factor(cert_cov, 0.75) * (0.6 * uf1 + 0.4 * e2e_u)
        d3_2_u = 0.0

    n_chimeric = 0
    n_safety_eval = 0
    for pair in model_unsigned:
        if len(pair) != 2:
            continue
        a, b = tuple(pair)
        la = marker_proto_label.get(a, "unknown")
        lb = marker_proto_label.get(b, "unknown")
        if la in UNASSIGNED_LABELS or lb in UNASSIGNED_LABELS:
            continue
        n_safety_eval += 1
        if la != lb:
            n_chimeric += 1
    edge_safety = 1.0 - (n_chimeric / n_safety_eval) if n_safety_eval > 0 else 1.0
    d3_3_u = max(0.0, edge_safety)

    return {
        "node_id": node_id,
        "is_directed": is_directed,
        "d3_1_unit": round(d3_1_u, 6),
        "d3_2_unit": round(d3_2_u, 6),
        "d3_3_unit": round(d3_3_u, 6),
        "n_cert_total": n_cert_total,
        "n_cert_mapped": n_cert_mapped,
        "cert_cov": round(cert_cov, 6),
        "n_model_edges": len(model_signed) if is_directed else len(model_unsigned),
        "signed_f1": adj_eval["signed_f1"],
        "unsigned_f1": adj_eval["unsigned_f1"],
        "end_to_end_signed_recall": round(e2e_s, 6),
        "end_to_end_unsigned_recall": round(e2e_u, 6),
        "relative_order_fidelity": round(rel_fid, 6),
        "relative_order_coverage": round(rel_cov, 6),
        "n_chimeric": n_chimeric,
        "n_safety_evaluable": n_safety_eval,
        "edge_safety": round(edge_safety, 6),
        "ambiguous_tied_boundaries": ambiguous_tied_boundaries,
    }


def _detect_hotspots(
    result: Any,
    gene_occ: dict[tuple[str, str], list[dict]],
    beds: dict[str, dict[str, dict[str, Any]]],
    ahel_placed_blocks: set[str],
) -> dict[str, Any]:
    blk_han_votes: dict[str, Counter[str]] = defaultdict(Counter)
    for gid, meta in beds["H_annuus"].items():
        for rec in gene_occ.get(("H_annuus", gid), ()):
            bid = str(rec["block_id"])
            if bid in ahel_placed_blocks:
                blk_han_votes[bid][str(meta["chr"])] += 1

    blk_to_han_num: dict[str, int] = {}
    for bid, vc in blk_han_votes.items():
        tot = sum(vc.values())
        dom_c, dom_n = vc.most_common(1)[0]
        if dom_n / tot >= 0.80:
            cnum = chr_num_from_han(dom_c)
            if cnum is not None:
                blk_to_han_num[bid] = cnum

    per_taxon: dict[str, Any] = {}
    all_trans_nums: set[int] = set()
    all_pairs_in_hot8 = 0
    all_pairs_total = 0

    for sp in ("H_argophyllus", "H_anomalus", "H_debilis"):
        sp_node = result.nodes.get(sp)
        trans_pairs: set[tuple[int, int]] = set()
        trans_nums: set[int] = set()
        mixed_chrs = []
        if sp_node is not None:
            for ch in sp_node.chromosomes:
                wc: Counter[int] = Counter()
                bc: Counter[int] = Counter()
                for blk in ch.blocks:
                    if getattr(blk, "status", "present") != "present":
                        continue
                    cnum = blk_to_han_num.get(str(blk.msu_id))
                    if cnum is None:
                        continue
                    wc[cnum] += max(1, int(getattr(blk, "n_columns", 1)))
                    bc[cnum] += 1
                tot = sum(wc.values())
                if tot == 0:
                    continue
                partners = sorted(
                    cnum
                    for cnum, wv in wc.items()
                    if wv / tot >= 0.08 or (bc[cnum] >= 2 and wv / tot >= 0.05)
                )
                if len(partners) >= 2:
                    mixed_chrs.append(
                        {
                            "chr_id": str(ch.chr_id),
                            "ann_chrs": [f"A{n:02d}" for n in partners],
                            "weights": {f"A{n:02d}": wc[n] for n in partners},
                        }
                    )
                    trans_nums.update(partners)
                    for i in range(len(partners)):
                        for j in range(i + 1, len(partners)):
                            trans_pairs.add((partners[i], partners[j]))
        all_trans_nums.update(trans_nums)
        n_hot = sum(1 for a, b in trans_pairs if a in HOTSPOT_NUMS and b in HOTSPOT_NUMS)
        all_pairs_in_hot8 += n_hot
        all_pairs_total += len(trans_pairs)
        rec: dict[str, Any] = {
            "n_mixed_chromosomes": len(mixed_chrs),
            "translocating_ann_chrs": [f"A{n:02d}" for n in sorted(trans_nums)],
            "translocation_pairs": [[f"A{a:02d}", f"A{b:02d}"] for a, b in sorted(trans_pairs)],
            "pairs_in_hotspot8": f"{n_hot}/{len(trans_pairs)}",
        }
        if sp == "H_argophyllus":
            hit = trans_pairs & ARG_PAPER_PAIRS
            prec = len(hit) / len(trans_pairs) if trans_pairs else 0.0
            r_val = len(hit) / len(ARG_PAPER_PAIRS)
            f1 = 2 * prec * r_val / (prec + r_val) if (prec + r_val) > 0 else 0.0
            rec["arg_paper3_recall"] = round(r_val, 6)
            rec["arg_paper3_precision"] = round(prec, 6)
            rec["arg_paper3_f1"] = round(f1, 6)
        per_taxon[sp] = rec

    obs_hot = all_trans_nums & HOTSPOT_NUMS
    obs_col = all_trans_nums & COLLINEAR_NUMS
    return {
        "hotspot8_hit_count": len(obs_hot),
        "hotspot8_recall": round(len(obs_hot) / len(HOTSPOT_NUMS), 6),
        "collinear9_false_translocation_count": len(obs_col),
        "collinear9_specificity": round(1.0 - len(obs_col) / len(COLLINEAR_NUMS), 6),
        "all_pairs_hotspot8_fraction": (
            round(all_pairs_in_hot8 / all_pairs_total, 6) if all_pairs_total else 0.0
        ),
        "arg_paper3_f1": per_taxon["H_argophyllus"]["arg_paper3_f1"],
        "per_taxon": per_taxon,
    }


def _evaluate_outgroup_polarized_joins(
    markers: list[dict[str, str]],
    m2c_ahel: dict[str, str],
    m2c_aag: dict[str, str],
) -> dict[str, Any]:
    by_seg_ahel: dict[str, Counter[str]] = defaultdict(Counter)
    by_seg_aag: dict[str, Counter[str]] = defaultdict(Counter)
    for m in markers:
        seg = m["segment_id"]
        mid = m["marker_id"]
        if mid in m2c_ahel:
            by_seg_ahel[seg][m2c_ahel[mid]] += 1
        if mid in m2c_aag:
            by_seg_aag[seg][m2c_aag[mid]] += 1

    def dom_car(seg_map: dict[str, Counter[str]], seg: str) -> tuple[str | None, float]:
        vc = seg_map.get(seg)
        if not vc:
            return None, 0.0
        c, n = vc.most_common(1)[0]
        return c, n / sum(vc.values())

    def join_score(seg_map: dict[str, Counter[str]], seg_a: str, seg_b: str) -> dict[str, Any]:
        ca, coha = dom_car(seg_map, seg_a)
        cb, cohb = dom_car(seg_map, seg_b)
        if ca is None or cb is None:
            return {"pass": False, "score": 0.0, "cars": [ca, cb]}
        if ca == cb:
            return {"pass": True, "score": round(min(coha, cohb), 4), "cars": [ca, cb]}
        return {"pass": False, "score": 0.0, "cars": [ca, cb]}

    def separate_check(seg_map: dict[str, Counter[str]], seg_a: str, seg_b: str) -> dict[str, Any]:
        ca, _ = dom_car(seg_map, seg_a)
        cb, _ = dom_car(seg_map, seg_b)
        if ca is None or cb is None:
            return {"pass": False, "score": 0.0, "cars": [ca, cb]}
        ok = ca != cb
        return {"pass": ok, "score": 1.0 if ok else 0.0, "cars": [ca, cb]}

    ahel_joins = {
        "Anc06_Han06_Han15": join_score(by_seg_ahel, "S_Anc06_Han06", "S_Anc06_Han15"),
        "Anc15_Han15_Han06": join_score(by_seg_ahel, "S_Anc15_Han15", "S_Anc15_Han06"),
        "Anc12_Han12_Han16_Mmi09": join_score(by_seg_ahel, "S_Anc12_Han12", "S_Anc12_Han16"),
        "Anc16_Han17_Han16_Mmi18": join_score(by_seg_ahel, "S_Anc16_Han17", "S_Anc16_Han16"),
        "Anc17_Han17_Han12_Mmi05": join_score(by_seg_ahel, "S_Anc17_Han17", "S_Anc17_Han12"),
        "Anc13_Han13_Han07_Mmi03": join_score(by_seg_ahel, "S_Anc13_Han13", "S_Anc13_Han07"),
        "Anc04_Mmi07a_Mmi07b": join_score(by_seg_ahel, "S_Anc04_Mmi07a", "S_Anc04_Mmi07b"),
    }
    aag_joins = {
        "Anc06_at_A_ann_arg": join_score(by_seg_aag, "S_Anc06_Han06", "S_Anc06_Han15"),
        "Anc15_at_A_ann_arg": join_score(by_seg_aag, "S_Anc15_Han15", "S_Anc15_Han06"),
        "Anc12_at_A_ann_arg": join_score(by_seg_aag, "S_Anc12_Han12", "S_Anc12_Han16"),
        "Aag12_derived_at_A_ann_arg": join_score(by_seg_aag, "S_Anc16_Han16", "S_Anc17_Han12"),
        "Aag17_derived_at_A_ann_arg": join_score(by_seg_aag, "S_Anc16_Han17", "S_Anc17_Han17"),
        "Anc04_Mmi07_at_A_ann_arg": join_score(by_seg_aag, "S_Anc04_Mmi07a", "S_Anc04_Mmi07b"),
    }
    polarity_controls = {
        "no_derived_Han06_Han15_at_A_Hel": separate_check(by_seg_ahel, "S_Anc06_Han06", "S_Anc15_Han06"),
        "no_derived_Harg04_Harg07_at_A_Hel": separate_check(by_seg_ahel, "S_Anc07_Mmi14", "S_Anc04_Mmi07b"),
        "no_derived_Aag12_at_A_Hel": separate_check(by_seg_ahel, "S_Anc16_Han16", "S_Anc17_Han12"),
        "no_derived_Aag17_at_A_Hel": separate_check(by_seg_ahel, "S_Anc16_Han17", "S_Anc17_Han17"),
    }

    return {
        "a_hel_join_unit": round(statistics.mean(v["score"] for v in ahel_joins.values()), 6),
        "a_ann_arg_join_unit": round(statistics.mean(v["score"] for v in aag_joins.values()), 6),
        "polarity_control_unit": round(statistics.mean(v["score"] for v in polarity_controls.values()), 6),
        "a_hel_joins": ahel_joins,
        "a_ann_arg_joins": aag_joins,
        "polarity_controls": polarity_controls,
    }


def _count_false_merges(
    markers: list[dict[str, str]],
    m2c: dict[str, str],
    label_field: str,
    *,
    min_minor_markers: int = 3,
) -> tuple[int, list[dict[str, Any]]]:
    by_car: dict[str, Counter[str]] = defaultdict(Counter)
    for m in markers:
        mid = m["marker_id"]
        if mid not in m2c:
            continue
        lbl = m.get(label_field, "")
        if lbl in UNASSIGNED_LABELS:
            continue
        by_car[m2c[mid]][lbl] += 1
    bad = []
    for cid, vc in sorted(by_car.items()):
        sig = [(k, v) for k, v in vc.most_common() if v >= min_minor_markers]
        if len(sig) >= 2:
            bad.append({"car_id": cid, "classes": sig})
    return len(bad), bad


def evaluate_sunflower_run(
    run_dir: Path | None,
    *,
    tag: str,
    panel: str = "6g",
    skeleton: str = "contiguous",
    coll_dir: Path | None = None,
    use_clsb: bool = True,
    use_spanning: bool = True,
    outgroup_recovery: bool = True,
    min_block_columns: int = 120,
    scaffold_genomes: tuple[str, ...] = (),
    block_atom_order: str = "medoid",
    export_dir: Path | None = None,
    compare_5g_run_dir: Path | None = None,
    compare_5g_export_dir: Path | None = None,
    replicate_export_dir: Path | None = None,
    check_determinism: bool = False,
    write_export: bool = False,
    out_dir: Path | None = None,
) -> dict[str, Any]:
    beds = load_beds(panel)
    markers, genes_by_m = load_rbh_markers()
    cert_ref = build_independent_certified_reference(markers, panel)

    if export_dir is not None:
        result = load_standard_bundle(export_dir)
        atoms_root = export_dir
        atom_order_label = "not_applicable"
    else:
        assert run_dir is not None
        result = run_pancake_reconstruction(
            run_dir,
            panel=panel,
            skeleton=skeleton,
            coll_dir=coll_dir,
            min_block_columns=min_block_columns,
            use_clsb=use_clsb,
            use_spanning=use_spanning,
            outgroup_recovery=outgroup_recovery,
            scaffold_genomes=scaffold_genomes,
            block_atom_order=block_atom_order,
        )
        atoms_root = run_dir
        atom_order_label = block_atom_order

    if write_export and out_dir is not None and run_dir is not None:
        export_standard_bundle(result, run_dir, out_dir / "standard_export", root_node="A_Hel")

    gene_occ, atom_rank = load_model_gene_occurrences(result, atoms_root)

    # --- Gate 0 ---
    req_nodes = ("A_Hel", "A_ann_arg", "A_pet_clade")
    g1_nodes = {}
    g1_pass = True
    for nid in req_nodes:
        if nid not in result.nodes:
            g1_nodes[nid] = {"present": False, "pass": False}
            g1_pass = False
            continue
        state = result.nodes_result.nodes.get(nid)
        inv = check_node_graph_invariants(state, result.nodes[nid]).to_dict()
        is_dir = bool(getattr(state, "oriented_chromosomes", ()) or ()) if state else False
        ok = (
            is_dir
            and int(inv["n_car_block_duplicates"]) == 0
            and int(inv["n_state_view_block_mismatch"]) == 0
        )
        g1_nodes[nid] = {
            "present": True,
            "mode": "directed" if is_dir else "undirected",
            "n_car_block_duplicates": int(inv["n_car_block_duplicates"]),
            "n_state_view_block_mismatch": int(inv["n_state_view_block_mismatch"]),
            "n_adjacency_conflicts": inv["n_adjacency_conflicts"],
            "pass": ok,
        }
        if not ok:
            g1_pass = False

    g2_min = {"H_annuus": 17, "H_argophyllus": 17, "H_anomalus": 17, "H_debilis": 25}
    g2_obs = {
        sp: len(result.nodes[sp].chromosomes) if sp in result.nodes else 0
        for sp in HELIANTHUS_TAXA
    }
    g2_pass = all(g2_obs[sp] >= g2_min[sp] for sp in HELIANTHUS_TAXA)

    map_ahel = _map_markers_at_node(
        result.nodes["A_Hel"], markers, genes_by_m, gene_occ, NODE_DESCENDANT_HEL["A_Hel"]
    )
    map_aag = _map_markers_at_node(
        result.nodes["A_ann_arg"], markers, genes_by_m, gene_occ, NODE_DESCENDANT_HEL["A_ann_arg"]
    )
    map_apet = _map_markers_at_node(
        result.nodes["A_pet_clade"], markers, genes_by_m, gene_occ, NODE_DESCENDANT_HEL["A_pet_clade"]
    )

    m2c_ahel = map_ahel["marker_dom_car"]
    m2c_aag = map_aag["marker_dom_car"]
    m2c_apet = map_apet["marker_dom_car"]
    cov_4hel = len(m2c_ahel) / len(markers) if markers else 0.0
    g3_pass = cov_4hel >= 0.50
    gate0_pass = g1_pass and g2_pass and g3_pass
    status = "VALID" if gate0_pass else "INVALID"

    # --- D1: Block Purity (12 excluded in RI) + 4-Helianthus Co-Assignment (8) ---
    ahel_placed = map_ahel["placed_blocks"]
    blk_sp_chrs: dict[str, dict[str, Counter[str]]] = defaultdict(lambda: defaultdict(Counter))
    for sp in HELIANTHUS_TAXA:
        for gid, meta in beds[sp].items():
            gb = map_ahel["gene_to_placed_block"](sp, gid)
            if gb != "unknown":
                blk_sp_chrs[gb][sp][str(meta["chr"])] += 1
    pur_num = pur_den = 0
    for sp_map in blk_sp_chrs.values():
        for vc in sp_map.values():
            pur_num += vc.most_common(1)[0][1]
            pur_den += sum(vc.values())
    ingroup_purity = pur_num / pur_den if pur_den else 0.0
    d1_1 = 12.0 * max(0.0, min(1.0, (ingroup_purity - 0.80) / 0.20))

    coassign_mapped = (
        map_ahel["n_taxa_same_car"] / map_ahel["n_taxa_mapped"]
        if map_ahel["n_taxa_mapped"] > 0
        else 0.0
    )
    coassign_total = map_ahel["n_taxa_same_car"] / len(markers) if markers else 0.0
    d1_2 = 8.0 * (0.60 * coassign_mapped + 0.40 * min(1.0, coassign_total / 0.85))
    d1_score = d1_1 + d1_2

    # --- D2: Ancestral Partition (25 pts) ---
    def eval_part(m2c: dict[str, str], field: str) -> tuple[dict[str, Any], float]:
        tlist, plist = [], []
        for m in markers:
            lbl = m.get(field, "")
            mid = m["marker_id"]
            if lbl not in UNASSIGNED_LABELS and mid in m2c:
                tlist.append(lbl)
                plist.append(m2c[mid])
        cl = compute_partition_clustering(tlist, plist)
        u = (
            0.50 * max(0.0, float(cl["ari"]))
            + 0.30 * float(cl["v_measure"])
            + 0.20 * float(cl["reference_cohesion"])
            if cl["status"] == "evaluated"
            else 0.0
        )
        return cl, u

    cl_ahel, u_ahel = eval_part(m2c_ahel, "a_hel_cert15")
    cl_aag, u_aag = eval_part(m2c_aag, "a_ann_arg_chr")
    cl_apet, u_apet = eval_part(m2c_apet, "a_pet_clade_chr")
    d2_1 = 10.0 * u_ahel
    d2_2 = 4.0 * u_aag + 4.0 * u_apet

    ff_ahel, ff_ahel_det = _count_false_merges(markers, m2c_ahel, "a_hel_cert15")
    ff_aag, ff_aag_det = _count_false_merges(markers, m2c_aag, "a_ann_arg_chr")
    ff_apet, ff_apet_det = _count_false_merges(markers, m2c_apet, "a_pet_clade_chr")
    d2_3 = 4.0 * statistics.mean(
        [
            max(0.0, 1.0 - 0.12 * ff_ahel),
            max(0.0, 1.0 - 0.12 * ff_aag),
            max(0.0, 1.0 - 0.12 * ff_apet),
        ]
    )

    seg_votes: dict[str, Counter[str]] = defaultdict(Counter)
    for m in markers:
        seg = m["segment_id"]
        if seg in UNASSIGNED_LABELS:
            continue
        if m["marker_id"] in m2c_ahel:
            seg_votes[seg][m2c_ahel[m["marker_id"]]] += 1
    seg_cohs = {
        seg: vc.most_common(1)[0][1] / sum(vc.values())
        for seg, vc in sorted(seg_votes.items())
        if sum(vc.values()) >= 2
    }
    mean_seg_coh = statistics.mean(seg_cohs.values()) if seg_cohs else 0.0
    d2_4 = 3.0 * mean_seg_coh
    d2_score = d2_1 + d2_2 + d2_3 + d2_4

    # --- D3: Resolution-Independent Directed Adjacency & Orientation (25 pts) ---
    leaf_block_ori = extract_leaf_block_orientations(result, PANEL_SPECIES[panel])
    marker_rel_ori_ahel = infer_marker_block_relative_orientations(
        map_ahel["marker_dom_block"],
        cert_ref["marker_species_orientations"],
        leaf_block_ori,
    )
    marker_rel_ori_aag = infer_marker_block_relative_orientations(
        map_aag["marker_dom_block"],
        cert_ref["marker_species_orientations"],
        leaf_block_ori,
    )
    marker_rel_ori_apet = infer_marker_block_relative_orientations(
        map_apet["marker_dom_block"],
        cert_ref["marker_species_orientations"],
        leaf_block_ori,
    )
    d3_ahel = _evaluate_marker_order_d3_node(
        result,
        node_id="A_Hel",
        genes_by_m=genes_by_m,
        gene_occ=gene_occ,
        gene_to_placed_block=map_ahel["gene_to_placed_block"],
        block_to_car=map_ahel["block_to_car"],
        marker_dom_block=map_ahel["marker_dom_block"],
        marker_rel_ori=marker_rel_ori_ahel,
        atom_rank=atom_rank,
        certified_adjs=cert_ref["certified_by_node"].get("A_Hel", set()),
        marker_proto_label={m["marker_id"]: m["a_hel_cert15"] for m in markers},
        active_taxa=NODE_DESCENDANT_HEL["A_Hel"],
    )
    d3_aag = _evaluate_marker_order_d3_node(
        result,
        node_id="A_ann_arg",
        genes_by_m=genes_by_m,
        gene_occ=gene_occ,
        gene_to_placed_block=map_aag["gene_to_placed_block"],
        block_to_car=map_aag["block_to_car"],
        marker_dom_block=map_aag["marker_dom_block"],
        marker_rel_ori=marker_rel_ori_aag,
        atom_rank=atom_rank,
        certified_adjs=cert_ref["certified_by_node"].get("A_ann_arg", set()),
        marker_proto_label={m["marker_id"]: m["a_ann_arg_chr"] for m in markers},
        active_taxa=NODE_DESCENDANT_HEL["A_ann_arg"],
    )
    d3_apet = _evaluate_marker_order_d3_node(
        result,
        node_id="A_pet_clade",
        genes_by_m=genes_by_m,
        gene_occ=gene_occ,
        gene_to_placed_block=map_apet["gene_to_placed_block"],
        block_to_car=map_apet["block_to_car"],
        marker_dom_block=map_apet["marker_dom_block"],
        marker_rel_ori=marker_rel_ori_apet,
        atom_rank=atom_rank,
        certified_adjs=cert_ref["certified_by_node"].get("A_pet_clade", set()),
        marker_proto_label={m["marker_id"]: m["a_pet_clade_chr"] for m in markers},
        active_taxa=NODE_DESCENDANT_HEL["A_pet_clade"],
    )
    nw = {"A_Hel": 0.40, "A_ann_arg": 0.35, "A_pet_clade": 0.25}
    d3_map = {"A_Hel": d3_ahel, "A_ann_arg": d3_aag, "A_pet_clade": d3_apet}
    d3_1 = 12.0 * sum(nw[k] * float(d3_map[k]["d3_1_unit"]) for k in nw)
    d3_2 = 5.0 * sum(nw[k] * float(d3_map[k]["d3_2_unit"]) for k in nw)
    d3_3 = 8.0 * sum(nw[k] * float(d3_map[k]["d3_3_unit"]) for k in nw)
    d3_score = d3_1 + d3_2 + d3_3

    # --- D4: WGD Specificity (4) + Ostevik 8-vs-9 Hotspots (8) + Outgroup-Polarized Joins (8) ---
    wgd_branches = [f"{b.parent}->{b.child}" for b in result.branches if getattr(b, "has_wgd", False)]
    exp_wgd = EXPECTED_WGD_BRANCH[panel]
    if exp_wgd is None:
        wgd_tp = 1.0
        wgd_fp = len(wgd_branches)
    else:
        wgd_tp = 1.0 if exp_wgd in wgd_branches else 0.0
        wgd_fp = sum(1 for b in wgd_branches if b != exp_wgd)
    d4_1 = 4.0 * max(0.0, wgd_tp - 0.5 * wgd_fp)

    hotspots = _detect_hotspots(result, gene_occ, beds, ahel_placed)
    d4_2 = (
        3.0 * float(hotspots["hotspot8_recall"])
        + 3.0 * float(hotspots["collinear9_specificity"])
        + 2.0 * float(hotspots["arg_paper3_f1"])
    )

    joins_pol = _evaluate_outgroup_polarized_joins(markers, m2c_ahel, m2c_aag)
    d4_3 = (
        4.0 * joins_pol["a_hel_join_unit"]
        + 2.0 * joins_pol["a_ann_arg_join_unit"]
        + 2.0 * joins_pol["polarity_control_unit"]
    )
    d4_score = d4_1 + d4_2 + d4_3

    # --- D5: Cohesion & Band (4) + Outgroup-Drop Stability (4) + Determinism (2) ---
    ahel_n_car = len(result.nodes["A_Hel"].chromosomes)
    aag_n_car = len(result.nodes["A_ann_arg"].chromosomes)
    apet_n_car = len(result.nodes["A_pet_clade"].chromosomes)
    car_marker_counts = Counter(m2c_ahel.values())
    major_share = (
        sum(c for c in car_marker_counts.values() if c >= 5) / len(m2c_ahel)
        if m2c_ahel
        else 0.0
    )
    if 14 <= ahel_n_car <= 34:
        band_u = 1.0
    elif ahel_n_car < 14:
        band_u = max(0.0, ahel_n_car / 14.0)
    else:
        band_u = max(0.0, 1.0 / (1.0 + math.log10(ahel_n_car / 34.0) * 1.5))
    d5_1 = 2.5 * major_share + 1.5 * band_u

    d5_2: float | str = "unknown"
    og_drop_ari: float | str = "unknown"
    if panel == "6g" and (compare_5g_export_dir is not None or compare_5g_run_dir is not None):
        if compare_5g_export_dir is not None:
            r5 = load_standard_bundle(compare_5g_export_dir)
            a5_root = compare_5g_export_dir
        else:
            assert compare_5g_run_dir is not None
            r5 = run_pancake_reconstruction(
                compare_5g_run_dir,
                panel="5g_no_lactuca",
                skeleton=skeleton,
                coll_dir=coll_dir,
                min_block_columns=min_block_columns,
                use_clsb=use_clsb,
                use_spanning=use_spanning,
                outgroup_recovery=outgroup_recovery,
                scaffold_genomes=scaffold_genomes,
                block_atom_order=block_atom_order,
            )
            a5_root = compare_5g_run_dir
        gocc5, _ = load_model_gene_occurrences(r5, a5_root)
        map5 = _map_markers_at_node(
            r5.nodes["A_Hel"], markers, genes_by_m, gocc5, NODE_DESCENDANT_HEL["A_Hel"]
        )
        m2c_5g = map5["marker_dom_car"]
        shared_m = sorted(set(m2c_ahel) & set(m2c_5g))
        if len(shared_m) >= 20:
            cl_stab = compute_partition_clustering(
                [m2c_ahel[m] for m in shared_m],
                [m2c_5g[m] for m in shared_m],
            )
            og_drop_ari = round(float(cl_stab["ari"]), 6)
            d5_2 = 4.0 * max(0.0, float(og_drop_ari))

    d5_3: float | str = "unknown"
    det_pass: bool | str = "unknown"
    if replicate_export_dir is not None:
        rrep = load_standard_bundle(replicate_export_dir)
        det_pass = _canonical_karyotype_digest(result, req_nodes) == _canonical_karyotype_digest(
            rrep, req_nodes
        )
        d5_3 = 2.0 if det_pass else 0.0
    elif check_determinism and run_dir is not None:
        rrep = run_pancake_reconstruction(
            run_dir,
            panel=panel,
            skeleton=skeleton,
            coll_dir=coll_dir,
            min_block_columns=min_block_columns,
            use_clsb=use_clsb,
            use_spanning=use_spanning,
            outgroup_recovery=outgroup_recovery,
            scaffold_genomes=scaffold_genomes,
            block_atom_order=block_atom_order,
        )
        det_pass = _canonical_karyotype_digest(result, req_nodes) == _canonical_karyotype_digest(
            rrep, req_nodes
        )
        d5_3 = 2.0 if det_pass else 0.0

    d5_score = (
        d5_1
        + (d5_2 if isinstance(d5_2, float) else 0.0)
        + (d5_3 if isinstance(d5_3, float) else 0.0)
    )
    missing_components: list[str] = []
    if not isinstance(d5_2, float):
        missing_components.append("D5_2_outgroup_drop_stability")
    if not isinstance(d5_3, float):
        missing_components.append("D5_3_determinism")
    rubric_complete = len(missing_components) == 0

    _blk_sz = {
        str(m["msu_id"]): max(1, int(round(float(m.get("ref_columns") or len(m.get("atom_ids") or ()) or 1))))
        for m in result.msus
    }
    ahel_n_car_nonsing = sum(
        1 for ch in result.nodes["A_Hel"].chromosomes if sum(_blk_sz.get(str(b), 1) for b in ch.msu_order) >= 2
    )
    if 14 <= ahel_n_car_nonsing <= 34:
        band_u_nonsing = 1.0
    elif ahel_n_car_nonsing < 14:
        band_u_nonsing = max(0.0, ahel_n_car_nonsing / 14.0)
    else:
        band_u_nonsing = max(0.0, 1.0 / (1.0 + math.log10(ahel_n_car_nonsing / 34.0) * 1.5))
    d5_1_nonsing = 2.5 * major_share + 1.5 * band_u_nonsing

    # Strict fixed full denominator (Hard Rule #4: never shrink RI_max on unknown)
    d5_max = 10.0
    total_raw = d1_score + d2_score + d3_score + d4_score + d5_score
    max_eval = 100.0
    norm_100 = 100.0 * total_raw / max_eval
    common_raw = d1_2 + d2_score + d3_score + d4_score + d5_score
    common_max = 88.0
    ri_100 = 100.0 * common_raw / common_max
    ri_100_nonsing = 100.0 * (common_raw - d5_1 + d5_1_nonsing) / common_max
    d3_channel_split = split_d3_channels(
        d3_1,
        d3_2,
        d3_3,
        ri_total_raw=common_raw,
        ri_max=common_max,
        d2_parsimony_pts=d2_4,
        d2_parsimony_max=3.0,
        d3_3_source="outgroup_polarized_A_Hel_cert15_and_clades (Ostevik 2020 + Badouin 2017 + Liu 2020)",
    )
    if not gate0_pass:
        status = "INVALID"
        ranked: float | str = 0.0
    elif not rubric_complete:
        status = "INCOMPLETE"
        ranked = "INCOMPLETE"
    else:
        status = "VALID"
        ranked = round(ri_100, 2)

    # --- 0-weight diagnostics ---
    t_han_p = [m["H_annuus_chr"] for m in markers if m["marker_id"] in m2c_ahel]
    p_han_p = [m2c_ahel[m["marker_id"]] for m in markers if m["marker_id"] in m2c_ahel]
    cl_han_proxy = compute_partition_clustering(t_han_p, p_han_p)
    t_col9_p = [
        m["a_hel_chr"]
        for m in markers
        if m["ostevik_class"] == "collinear_9" and m["marker_id"] in m2c_ahel
    ]
    p_col9_p = [
        m2c_ahel[m["marker_id"]]
        for m in markers
        if m["ostevik_class"] == "collinear_9" and m["marker_id"] in m2c_ahel
    ]
    cl_col9 = compute_partition_clustering(t_col9_p, p_col9_p)

    report = {
        "rubric_version": "sunflower_ostevik2020_v1.0",
        "tag": tag,
        "panel": panel,
        "skeleton": skeleton if export_dir is None else "external_export",
        "block_atom_order": atom_order_label,
        "status": status,
        "rubric_complete": rubric_complete,
        "missing_components": missing_components,
        "gate0": {
            "pass": gate0_pass,
            "G1_graph_invariants": {"pass": g1_pass, "nodes": g1_nodes},
            "G2_extant_chromosomes": {"pass": g2_pass, "observed": g2_obs, "expected_min": g2_min},
            "G3_min_anchor_coverage": {
                "pass": g3_pass,
                "four_helianthus_marker_coverage": round(cov_4hel, 6),
                "min_required": 0.50,
            },
        },
        "scores": {
            "RI_100": round(ri_100, 2),
            "RI_100_singleton_debiased": round(ri_100_nonsing, 2),
            "RI_100_independent_d3_only": d3_channel_split["RI_100_independent_d3_only"],
            "RI_100_strict_parsimony_free": d3_channel_split["RI_100_strict_parsimony_free"],
            "normalized_100": round(norm_100, 2),
            "total_raw": round(total_raw, 2),
            "max_evaluable": round(max_eval, 1),
            "ranked_score": ranked,
            "D1_block_purity": {
                "score": round(d1_score, 2),
                "max": 20.0,
                "D1_1_ingroup_block_purity_excluded_in_RI": round(d1_1, 2),
                "D1_2_four_helianthus_coassignment": round(d1_2, 2),
            },
            "D2_ancestral_partition": {
                "score": round(d2_score, 2),
                "max": 25.0,
                "D2_1_a_hel_cert15_partition": round(d2_1, 2),
                "D2_2_clade_ancestors_17chr": round(d2_2, 2),
                "D2_3_false_merge_safety": round(d2_3, 2),
                "D2_4_certified_segment_cohesion": round(d2_4, 2),
            },
            "D3_adjacency_and_orientation": {
                "score": round(d3_score, 2),
                "max": 25.0,
                "D3_1_certified_adjacency_f1": round(d3_1, 2),
                "D3_2_orientation_fidelity": round(d3_2, 2),
                "D3_3_edge_safety": round(d3_3, 2),
                "channel_split": d3_channel_split,
            },
            "D4_hotspots_polarity_and_wgd": {
                "score": round(d4_score, 2),
                "max": 20.0,
                "D4_1_heliantheae_wgd_specificity": round(d4_1, 2),
                "D4_2_ostevik_8vs9_hotspots": round(d4_2, 2),
                "D4_3_outgroup_polarized_joins_and_polarity": round(d4_3, 2),
            },
            "D5_cohesion_and_robustness": {
                "score": round(d5_score, 2),
                "max_evaluable": round(d5_max, 1),
                "D5_1_cohesion_and_car_band": round(d5_1, 2),
                "D5_2_outgroup_drop_stability": round(d5_2, 2) if isinstance(d5_2, float) else "unknown",
                "D5_3_determinism": round(d5_3, 2) if isinstance(d5_3, float) else "unknown",
            },
        },
        "metrics": {
            "a_hel_n_car": ahel_n_car,
            "a_hel_n_car_non_singleton": ahel_n_car_nonsing,
            "a_ann_arg_n_car": aag_n_car,
            "a_pet_clade_n_car": apet_n_car,
            "four_helianthus_marker_coverage": round(cov_4hel, 6),
            "ingroup_block_purity": round(ingroup_purity, 6),
            "four_helianthus_coassignment_mapped": round(coassign_mapped, 6),
            "four_helianthus_coassignment_total": round(coassign_total, 6),
            "a_hel_cert15_partition": {
                "clustering": cl_ahel,
                "n_false_merges": ff_ahel,
                "false_merges": ff_ahel_det,
            },
            "a_ann_arg_partition": {
                "clustering": cl_aag,
                "n_false_merges": ff_aag,
                "false_merges": ff_aag_det,
            },
            "a_pet_clade_partition": {
                "clustering": cl_apet,
                "n_false_merges": ff_apet,
                "false_merges": ff_apet_det,
            },
            "certified_segment_cohesion": {
                "mean": round(mean_seg_coh, 6),
                "n_segments_evaluated": len(seg_cohs),
                "per_segment": {k: round(v, 4) for k, v in seg_cohs.items()},
            },
            "adjacencies_marker_order": {
                "A_Hel": d3_ahel,
                "A_ann_arg": d3_aag,
                "A_pet_clade": d3_apet,
            },
            "wgd": {
                "expected_branch": exp_wgd,
                "observed_wgd_branches": wgd_branches,
                "n_false_positive_wgd_branches": wgd_fp,
            },
            "hotspots": hotspots,
            "outgroup_polarized_joins": joins_pol,
            "robustness": {
                "a_hel_major_anchor_share": round(major_share, 6),
                "a_hel_car_band_unit": round(band_u, 6),
                "outgroup_drop_5g_ari": og_drop_ari,
                "determinism_pass": det_pass,
            },
        },
        "diagnostics_zero_weight": {
            "a_hel_collinear9_ari": cl_col9.get("ari", "unknown"),
            "a_hel_extant_H_annuus_proxy_ari": cl_han_proxy.get("ari", "unknown"),
            "a_heliantheae_n_car": len(result.nodes["A_Heliantheae"].chromosomes) if "A_Heliantheae" in result.nodes else 0,
            "root_n_car": len(result.nodes["Root"].chromosomes) if "Root" in result.nodes else 0,
        },
    }

    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "rubric_report.json").write_text(
            json.dumps(report, indent=2) + "\n", encoding="utf-8"
        )
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=None)
    parser.add_argument("--export-dir", type=Path, default=None)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--panel", choices=("6g", "5g_no_lactuca"), default="6g")
    parser.add_argument("--skeleton", choices=("contiguous", "msu"), default="contiguous")
    parser.add_argument("--coll-dir", type=Path, default=CACHE / "coll")
    parser.add_argument("--min-block-columns", type=int, default=120)
    parser.add_argument("--block-atom-order", choices=("medoid", "reference"), default="medoid")
    parser.add_argument("--compare-5g-run-dir", type=Path, default=None)
    parser.add_argument("--compare-5g-export-dir", type=Path, default=None)
    parser.add_argument("--replicate-export-dir", type=Path, default=None)
    parser.add_argument("--check-determinism", action="store_true")
    parser.add_argument("--write-export", action="store_true")
    parser.add_argument("--out-dir", type=Path, default=None)
    args = parser.parse_args(argv)

    rep = evaluate_sunflower_run(
        args.run_dir,
        tag=args.tag,
        panel=args.panel,
        skeleton=args.skeleton,
        coll_dir=args.coll_dir,
        min_block_columns=args.min_block_columns,
        block_atom_order=args.block_atom_order,
        export_dir=args.export_dir,
        compare_5g_run_dir=args.compare_5g_run_dir,
        compare_5g_export_dir=args.compare_5g_export_dir,
        replicate_export_dir=args.replicate_export_dir,
        check_determinism=args.check_determinism,
        write_export=args.write_export,
        out_dir=args.out_dir,
    )
    print(json.dumps(rep["scores"], indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
