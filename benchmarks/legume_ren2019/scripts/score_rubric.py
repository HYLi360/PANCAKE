#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Pipeline-agnostic five-dimension scoring rubric (legume_ren2019_v1.0
+ resolution-independent common_comparison_v1 RI_100) for Ren et al. (2019)
legumes.

Supports both direct PANCAKE runs (``--run-dir``) and external-tool common
4-file bundles (``--export-dir`` with ``leaf_blocks.tsv``,
``ancestral_karyotype.json``, ``branch_wgd.tsv``, ``atoms.tsv``).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import math
import os
import re
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path
from types import SimpleNamespace
from typing import Any

BENCH = Path(__file__).resolve().parents[1]
REPO = BENCH.parents[2]
INPUTS = BENCH / "inputs"
CACHE = Path(os.environ.get("LEGUME_CACHE", str(REPO / "data/_cache/legume_ren2019")))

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
    build_certified_components,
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

UNASSIGNED_LABELS = set(DEFAULT_UNASSIGNED_LABELS) | {"NA", "na", ""}

SLOT_TO_GENOME = {
    "Pv": "Phaseolus_vulgaris",
    "Ad": "Arachis_duranensis",
    "Ai": "Arachis_ipaensis",
    "Cc": "Cajanus_cajan",
    "Ca": "Cicer_arietinum",
    "Lj": "Lotus_japonicus",
    "Mt": "Medicago_truncatula",
    "Vr": "Vigna_radiata",
    "Gm1": "Glycine_max",
    "Gm2": "Glycine_max",
    "Pp": "Prunus_persica",
}
CLEAN7_DIPLOIDS = (
    "Phaseolus_vulgaris",
    "Vigna_radiata",
    "Arachis_duranensis",
    "Arachis_ipaensis",
    "Cicer_arietinum",
    "Medicago_truncatula",
    "Lotus_japonicus",
)
ALL8_DIPLOIDS = CLEAN7_DIPLOIDS + ("Cajanus_cajan",)
ALL_SPECIES = ALL8_DIPLOIDS + ("Glycine_max", "Prunus_persica")
PANEL_SPECIES = {
    "10g": ALL_SPECIES,
    "9g_no_glycine": ALL8_DIPLOIDS + ("Prunus_persica",),
}
PANEL_TREES = {
    "10g": INPUTS / "tree.nwk",
    "9g_no_glycine": INPUTS / "tree_9g_no_glycine.nwk",
}
PANEL_PLOIDY = {
    "10g": INPUTS / "ploidy.tsv",
    "9g_no_glycine": INPUTS / "ploidy_9g_no_glycine.tsv",
}
CORE_NODES = {
    "10g": ("A8", "A7", "A6", "A5", "A4", "A3", "A2", "A1"),
    "9g_no_glycine": ("A8", "A7", "A6", "A4", "A3", "A2", "A1"),
}
NODE_DESCENDANT_SLOTS = {
    "A8": ("Pv", "Vr", "Cc", "Ad", "Ai", "Mt", "Ca", "Lj", "Gm1", "Gm2"),
    "A7": ("Pv", "Vr", "Cc", "Mt", "Ca", "Lj", "Gm1", "Gm2"),
    "A6": ("Pv", "Vr", "Cc", "Gm1", "Gm2"),
    "A5": ("Pv", "Vr", "Gm1", "Gm2"),
    "A4": ("Pv", "Vr"),
    "A3": ("Mt", "Ca", "Lj"),
    "A2": ("Mt", "Ca"),
    "A1": ("Ad", "Ai"),
}
CLADE_SLOTS = {
    "Dalbergieae": ("Ad", "Ai"),
    "Phaseoleae": ("Pv", "Vr", "Cc"),
    "Hologalegina": ("Mt", "Ca", "Lj"),
}
D3_WEIGHTS = {
    "10g": {"A8": 0.25, "A7": 0.15, "A6": 0.15, "A5": 0.15, "A3": 0.15, "A1": 0.15},
    "9g_no_glycine": {"A8": 0.25, "A7": 0.15, "A6": 0.15, "A4": 0.15, "A3": 0.15, "A1": 0.15},
}
EXPECTED_WGD_BRANCH = {
    "10g": "A5->Glycine_max",
    "9g_no_glycine": None,
}
G2_MIN_CHRS = {
    "Phaseolus_vulgaris": 10,
    "Vigna_radiata": 10,
    "Arachis_duranensis": 10,
    "Arachis_ipaensis": 10,
    "Cicer_arietinum": 8,
    "Medicago_truncatula": 7,
    "Lotus_japonicus": 6,
    "Cajanus_cajan": 10,
    "Glycine_max": 18,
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
    return min(1.0, max(0.0, cov / target)) if target > 0 else 1.0


def build_bed_crosswalk(panel: str) -> dict[str, dict[str, Any]]:
    out: dict[str, dict[str, Any]] = {}
    for sp in PANEL_SPECIES[panel]:
        rows = read_tsv(CACHE / "beds" / f"{sp}.bed")
        id_map: dict[str, str] = {}
        by_chr: dict[str, list[tuple[int, int, str, int]]] = defaultdict(list)
        meta: dict[str, dict[str, Any]] = {}
        for r in rows:
            gid = str(r["gene_id"]).strip()
            ch = str(r["chr"]).strip()
            st, en, order = int(r["start"]), int(r["end"]), int(r["order"])
            meta[gid] = {"chr": ch, "start": st, "end": en, "order": order, "strand": str(r["strand"]).strip()}
            id_map[gid] = gid
            stem = re.sub(r"\.\d+$", "", gid)
            id_map.setdefault(stem, gid)
            id_map.setdefault(gid.replace("_", "."), gid)
            id_map.setdefault(stem.replace("_", "."), gid)
            by_chr[ch].append((st, en, gid, order))
        out[sp] = {"id_map": id_map, "by_chr": by_chr, "meta": meta}
    return out


def map_s1_gene(sp_idx: dict[str, Any], raw_gid: str, chrom: str, st: int, en: int) -> str | None:
    id_map = sp_idx["id_map"]
    stem = re.sub(r"\.\d+$", "", raw_gid)
    for cand in (raw_gid, stem, raw_gid.replace("_", "."), stem.replace("_", ".")):
        if cand in id_map:
            return id_map[cand]
    best = None
    best_ov = 0
    for s, e, gid, _order in sp_idx["by_chr"].get(chrom, ()):
        ov = min(e, en) - max(s, st)
        if ov > best_ov:
            best_ov = ov
            best = gid
    return best


def load_table_s1_s2(panel: str, bed_idx: dict[str, dict[str, Any]]) -> dict[str, Any]:
    markers = read_tsv(INPUTS / "paper_table_s1_markers.tsv")
    s2_markers = read_tsv(INPUTS / "paper_table_s2_markers.tsv")
    s2_pv_spans = [
        (str(r["Pv_chr"]), int(r["Pv_start"]), int(r["Pv_end"])) for r in s2_markers
    ]
    s2_s1_ids: set[str] = set()
    for m in markers:
        mc, ms, me = str(m["Pv_chr"]), int(m["Pv_start"]), int(m["Pv_end"])
        for sc, ss, se in s2_pv_spans:
            if mc == sc and min(me, se) > max(ms, ss):
                s2_s1_ids.add(m["marker_id"])
                break

    active_species = set(PANEL_SPECIES[panel])
    genes_by_m: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in read_tsv(INPUTS / "paper_table_s1_genes.tsv"):
        mid = str(row["marker_id"])
        slots: dict[str, tuple[str, str]] = {}
        for slot, sp in SLOT_TO_GENOME.items():
            if sp not in active_species:
                continue
            gid = str(row.get(f"{slot}_gene_id") or "NA").strip()
            if gid in UNASSIGNED_LABELS:
                continue
            ch = str(row[f"{slot}_chr"]).strip()
            st, en = int(row[f"{slot}_start"]), int(row[f"{slot}_end"])
            bed_gid = map_s1_gene(bed_idx[sp], gid, ch, st, en)
            if bed_gid is not None:
                slots[slot] = (sp, bed_gid)
        genes_by_m[mid].append({"marker_id": mid, "slots": slots})

    # Build Ren 2019 MLGO-rule (>=50% genes retained) extant marker orders
    raw: dict[str, dict[str, list[tuple[int, str, str]]]] = defaultdict(lambda: defaultdict(list))
    marker_sp_ori: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    for m in markers:
        mid = str(m["marker_id"])
        pv_n = max(1, int(m["Pv_n_genes"]))
        raw["Phaseolus_vulgaris"][str(m["Pv_chr"])].append((int(m["Pv_start"]), mid, "+"))
        marker_sp_ori[mid].append(("Phaseolus_vulgaris", str(m["Pv_chr"]), "+"))
        for slot, sp in SLOT_TO_GENOME.items():
            if slot == "Pv" or sp not in active_species:
                continue
            ch = str(m[f"{slot}_chr"])
            if ch in UNASSIGNED_LABELS:
                continue
            ng = int(m[f"{slot}_n_genes"])
            if ng / pv_n < 0.50:
                continue
            ori = str(m[f"{slot}_ori"])
            if ori not in {"+", "-"}:
                continue
            raw[sp][ch].append((int(m[f"{slot}_start"]), mid, ori))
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
    comps_by_node = {
        nid: build_certified_components(adjs, prefix=f"{nid}SEG")
        for nid, adjs in certified_by_node.items()
    }
    # Precompute extant clean-7-diploid marker-pair chromosome co-occurrence
    marker_clean7_chrs: dict[str, dict[str, str]] = {}
    for m in markers:
        mid = str(m["marker_id"])
        mc = {}
        for slot in ("Pv", "Vr", "Ad", "Ai", "Ca", "Mt", "Lj"):
            ch = str(m[f"{slot}_chr"])
            if ch not in UNASSIGNED_LABELS:
                mc[slot] = ch
        marker_clean7_chrs[mid] = mc

    return {
        "markers": markers,
        "s2_s1_ids": s2_s1_ids,
        "genes_by_m": dict(genes_by_m),
        "orders": orders,
        "species_adjs": sp_adjs,
        "certified_by_node": certified_by_node,
        "comps_by_node": comps_by_node,
        "marker_species_orientations": dict(marker_sp_ori),
        "marker_clean7_chrs": marker_clean7_chrs,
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
    block_atom_order: str,
    satellite_interleaving_filter: bool = True,
) -> Any:
    tree_newick = PANEL_TREES[panel].read_text(encoding="utf-8").strip()
    ploidy_path = PANEL_PLOIDY[panel]
    p_arg = ploidy_path if ploidy_path.is_file() else None
    if skeleton == "contiguous":
        cfg = KaryotypeConfig(
            min_block_columns=min_block_columns,
            clsb_merge=use_clsb,
            outgroup_recovery=outgroup_recovery,
            satellite_interleaving_filter=satellite_interleaving_filter,
            block_atom_order=block_atom_order,
        )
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


def export_standard_bundle(result: Any, run_dir: Path, out_dir: Path, root_node: str = "A8") -> None:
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
    root_node = str(payload.get("root_node") or "A8")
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
    genes_by_m: dict[str, list[dict[str, Any]]],
    gene_occ: dict[tuple[str, str], list[dict]],
    active_slots: tuple[str, ...],
) -> dict[str, Any]:
    block_to_car: dict[str, str] = {}
    for idx, ch in enumerate(node.chromosomes, start=1):
        cid = f"CAR{idx:05d}"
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
    slot_dom_car: dict[str, dict[str, str]] = defaultdict(dict)
    n_3clade_mapped = 0
    n_3clade_same_car = 0

    for m in markers:
        mid = str(m["marker_id"])
        blk_votes: Counter[str] = Counter()
        per_slot: dict[str, Counter[str]] = defaultdict(Counter)
        for gr in genes_by_m.get(mid, ()):
            for slot in active_slots:
                pair = gr["slots"].get(slot)
                if pair is None:
                    continue
                sp, gid = pair
                gb = gene_to_placed_block(sp, gid)
                if gb != "unknown":
                    blk_votes[gb] += 1
                    per_slot[slot][gb] += 1

        for slot in active_slots:
            sb = _top_block_by_car(per_slot[slot], block_to_car)
            if sb != "unknown":
                slot_dom_car[mid][slot] = block_to_car[sb]

        clade_cars = []
        for _cname, cslots in CLADE_SLOTS.items():
            cv: Counter[str] = Counter()
            for s in cslots:
                if s in active_slots:
                    cv.update(per_slot[s])
            cb = _top_block_by_car(cv, block_to_car)
            if cb != "unknown":
                clade_cars.append(block_to_car[cb])
        if len(clade_cars) == 3:
            n_3clade_mapped += 1
            if len(set(clade_cars)) == 1:
                n_3clade_same_car += 1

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
        "slot_dom_car": dict(slot_dom_car),
        "n_3clade_mapped": n_3clade_mapped,
        "n_3clade_same_car": n_3clade_same_car,
    }


def _evaluate_marker_order_d3_node(
    result: Any,
    *,
    node_id: str,
    genes_by_m: dict[str, list[dict[str, Any]]],
    gene_occ: dict[tuple[str, str], list[dict]],
    gene_to_placed_block: Any,
    block_to_car: dict[str, str],
    marker_dom_block: dict[str, str],
    marker_rel_ori: dict[str, str],
    atom_rank: dict[str, dict[str, int]],
    certified_adjs: set,
    marker_clean7_chrs: dict[str, dict[str, str]],
    active_slots: tuple[str, ...],
) -> dict[str, Any]:
    node = result.nodes[node_id]
    state = result.nodes_result.nodes[node_id]
    oriented = list(getattr(state, "oriented_chromosomes", ()) or ())
    is_directed = bool(oriented)
    car_sequences: dict[str, list[tuple[str, str]]] = {}
    if is_directed:
        for idx, seq in enumerate(oriented, start=1):
            normalized = [(str(b), str(o)) for b, o in seq]
            cid = block_to_car.get(normalized[0][0], f"CAR{idx:05d}") if normalized else f"CAR{idx:05d}"
            car_sequences[cid] = normalized
    else:
        for idx, ch in enumerate(node.chromosomes, start=1):
            car_sequences[f"CAR{idx:05d}"] = [(str(b), "unknown") for b in ch.msu_order]

    block_frames: dict[tuple[str, str], tuple[int, str, int]] = {}
    for cid, seq in car_sequences.items():
        for idx, (bid, ori) in enumerate(seq):
            block_frames[(cid, bid)] = (idx, ori, max(1, len(atom_rank.get(bid, {}))))
    atom_orientations = {
        str(rec["msu_id"]): {str(a): str(o) for a, o in (rec.get("atom_orientations") or {}).items()}
        for rec in result.msus
    }

    pref_order = ("Pv", "Vr", "Ad", "Ai", "Mt", "Ca", "Lj", "Cc", "Gm1", "Gm2")
    positions_by_marker: dict[str, dict[str, Any]] = {}
    for mid, bid in sorted(marker_dom_block.items()):
        cid = block_to_car.get(bid)
        if cid is None:
            continue
        observations = []
        slot_obs: dict[str, list[tuple[int, float]]] = defaultdict(list)
        for rank_idx, gr in enumerate(genes_by_m.get(mid, ())):
            for slot in active_slots:
                pair = gr["slots"].get(slot)
                if pair is None:
                    continue
                sp, gid = pair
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
                    pos = block_idx + within
                    observations.append((rank_idx, pos))
                    slot_obs[slot].append((rank_idx, pos))
        if not observations:
            continue

        chosen_obs: list[tuple[int, float]] = []
        for s in pref_order:
            uniq = sorted(set(slot_obs.get(s, ())))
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
    )
    same_car = sum(
        1
        for adj in ref_signed
        if positions_by_marker[adj[0][0]]["car"] == positions_by_marker[adj[1][0]]["car"]
    )
    rel_ok = 0
    rel_eval = 0
    for (m1, e1), (m2, e2) in ref_signed:
        loc1, loc2 = positions_by_marker[m1], positions_by_marker[m2]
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
        d3_1_u = coverage_factor(cert_cov, 0.70) * (0.6 * sf1 + 0.4 * e2e_s)
        d3_2_u = coverage_factor(rel_cov, 0.70) * rel_fid
    else:
        uf1 = float(adj_eval["unsigned_f1"]) if isinstance(adj_eval["unsigned_f1"], float) else 0.0
        d3_1_u = 0.60 * coverage_factor(cert_cov, 0.70) * (0.6 * uf1 + 0.4 * e2e_u)
        d3_2_u = 0.0

    # Edge safety: model marker-order edge is corroborated if >=1 clean diploid
    # legume places both markers on the same chromosome
    n_uncorroborated = 0
    n_safety_eval = 0
    for pair in model_unsigned:
        if len(pair) != 2:
            continue
        a, b = tuple(pair)
        ca = marker_clean7_chrs.get(a, {})
        cb = marker_clean7_chrs.get(b, {})
        shared_sp = set(ca) & set(cb)
        if not shared_sp:
            continue
        n_safety_eval += 1
        if not any(ca[s] == cb[s] for s in shared_sp):
            n_uncorroborated += 1
    edge_safety = 1.0 - (n_uncorroborated / n_safety_eval) if n_safety_eval > 0 else 1.0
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
        "n_uncorroborated_edges": n_uncorroborated,
        "n_safety_evaluable": n_safety_eval,
        "edge_safety": round(edge_safety, 6),
        "ambiguous_tied_boundaries": ambiguous_tied_boundaries,
    }


def _count_uncorroborated_segment_merges(
    m2c: dict[str, str],
    marker_to_seg: dict[str, str],
    marker_clean7_chrs: dict[str, dict[str, str]],
) -> tuple[int, int]:
    """Count pairs of certified segments placed in the same CAR that have ZERO
    same-chromosome support in any of the 7 clean diploid legumes."""
    seg_to_car_votes: dict[str, Counter[str]] = defaultdict(Counter)
    seg_chrs: dict[str, dict[str, Counter[str]]] = defaultdict(lambda: defaultdict(Counter))
    for mid, cid in m2c.items():
        seg = marker_to_seg.get(mid)
        if not seg:
            continue
        seg_to_car_votes[seg][cid] += 1
        for slot, ch in marker_clean7_chrs.get(mid, {}).items():
            seg_chrs[seg][slot][ch] += 1

    car_segs: dict[str, list[str]] = defaultdict(list)
    for seg, vc in seg_to_car_votes.items():
        if sum(vc.values()) < 3:
            continue
        dom_c, dom_n = vc.most_common(1)[0]
        if dom_n / sum(vc.values()) >= 0.50:
            car_segs[dom_c].append(seg)

    seg_dom_chr: dict[str, dict[str, str]] = {
        seg: {s: vc.most_common(1)[0][0] for s, vc in smap.items() if vc}
        for seg, smap in seg_chrs.items()
    }
    n_pairs = 0
    n_bad = 0
    for segs in car_segs.values():
        if len(segs) < 2:
            continue
        for s1, s2 in itertools.combinations(sorted(segs), 2):
            c1, c2 = seg_dom_chr.get(s1, {}), seg_dom_chr.get(s2, {})
            shared = set(c1) & set(c2)
            if not shared:
                continue
            n_pairs += 1
            if not any(c1[s] == c2[s] for s in shared):
                n_bad += 1
    return n_bad, n_pairs


def evaluate_legume_run(
    run_dir: Path | None,
    *,
    tag: str,
    panel: str = "10g",
    skeleton: str = "contiguous",
    coll_dir: Path | None = None,
    use_clsb: bool = True,
    use_spanning: bool = True,
    outgroup_recovery: bool = True,
    min_block_columns: int = 120,
    block_atom_order: str = "medoid",
    export_dir: Path | None = None,
    compare_9g_run_dir: Path | None = None,
    compare_9g_export_dir: Path | None = None,
    replicate_export_dir: Path | None = None,
    check_determinism: bool = False,
    write_export: bool = False,
    out_dir: Path | None = None,
) -> dict[str, Any]:
    bed_idx = build_bed_crosswalk(panel)
    s1 = load_table_s1_s2(panel, bed_idx)
    markers = s1["markers"]
    genes_by_m = s1["genes_by_m"]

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
            block_atom_order=block_atom_order,
        )
        atoms_root = run_dir
        atom_order_label = block_atom_order

    if write_export and out_dir is not None and run_dir is not None:
        export_standard_bundle(result, run_dir, out_dir / "standard_export", root_node="A8")

    gene_occ, atom_rank = load_model_gene_occurrences(result, atoms_root)

    # --- Gate 0 ---
    req_nodes = CORE_NODES[panel]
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

    g2_req_sp = [sp for sp in PANEL_SPECIES[panel] if sp in G2_MIN_CHRS]
    g2_obs = {
        sp: len(result.nodes[sp].chromosomes) if sp in result.nodes else 0
        for sp in g2_req_sp
    }
    g2_pass = all(g2_obs[sp] >= G2_MIN_CHRS[sp] for sp in g2_req_sp)

    node_maps: dict[str, dict[str, Any]] = {}
    for nid in req_nodes:
        if nid not in result.nodes:
            continue
        slots = tuple(
            s for s in NODE_DESCENDANT_SLOTS[nid] if SLOT_TO_GENOME[s] in PANEL_SPECIES[panel]
        )
        node_maps[nid] = _map_markers_at_node(
            result.nodes[nid], markers, genes_by_m, gene_occ, slots
        )

    map_a8 = node_maps["A8"]
    m2c_a8 = map_a8["marker_dom_car"]
    s1_cov = len(m2c_a8) / len(markers) if markers else 0.0
    g3_pass = s1_cov >= 0.50
    gate0_pass = g1_pass and g2_pass and g3_pass
    status = "VALID" if gate0_pass else "INVALID"

    # --- D1: Clean-7 Diploid Purity (12 excluded in RI) + 3-Clade Co-Assignment (8) ---
    blk_sp_chrs: dict[str, dict[str, Counter[str]]] = defaultdict(lambda: defaultdict(Counter))
    for sp in ALL8_DIPLOIDS:
        for gid, meta in bed_idx[sp]["meta"].items():
            gb = map_a8["gene_to_placed_block"](sp, gid)
            if gb != "unknown":
                blk_sp_chrs[gb][sp][str(meta["chr"])] += 1
    c7_num = c7_den = a8_num = a8_den = 0
    for sp_map in blk_sp_chrs.values():
        for sp, vc in sp_map.items():
            top_n = vc.most_common(1)[0][1]
            tot = sum(vc.values())
            a8_num += top_n
            a8_den += tot
            if sp in CLEAN7_DIPLOIDS:
                c7_num += top_n
                c7_den += tot
    clean7_purity = c7_num / c7_den if c7_den else 0.0
    all8_purity = a8_num / a8_den if a8_den else 0.0
    d1_1 = 12.0 * max(0.0, min(1.0, (clean7_purity - 0.80) / 0.20))

    c3_mapped_rate = (
        map_a8["n_3clade_same_car"] / map_a8["n_3clade_mapped"]
        if map_a8["n_3clade_mapped"] > 0
        else 0.0
    )
    c3_total_rate = map_a8["n_3clade_same_car"] / 607.0
    d1_2 = 8.0 * (0.60 * c3_mapped_rate + 0.40 * min(1.0, c3_total_rate / 0.75))
    d1_score = d1_1 + d1_2

    # --- D2: Certified-Segment Ancestral Partition across A8..A1 (25 pts) ---
    node_part: dict[str, dict[str, Any]] = {}
    node_part_unit: dict[str, float] = {}
    for nid in req_nodes:
        m2c = node_maps[nid]["marker_dom_car"]
        m2seg = s1["comps_by_node"].get(nid, {})
        tlist, plist = [], []
        for mid, seg in m2seg.items():
            if mid in m2c:
                tlist.append(seg)
                plist.append(m2c[mid])
        cl = compute_partition_clustering(tlist, plist)
        u = (
            0.40 * max(0.0, float(cl["ari"]))
            + 0.30 * float(cl["v_measure"])
            + 0.30 * float(cl["reference_cohesion"])
            if cl["status"] == "evaluated"
            else 0.0
        )
        node_part[nid] = cl
        node_part_unit[nid] = round(u, 6)

    d2_1 = 6.0 * node_part_unit.get("A8", 0.0)
    spine_nodes = [n for n in ("A7", "A6", "A5") if n in node_part_unit]
    d2_2 = 6.0 * (statistics.mean(node_part_unit[n] for n in spine_nodes) if spine_nodes else 0.0)
    clade_nodes = [n for n in ("A4", "A3", "A2", "A1") if n in node_part_unit]
    d2_3 = 6.0 * (statistics.mean(node_part_unit[n] for n in clade_nodes) if clade_nodes else 0.0)

    bad_a8, pairs_a8 = _count_uncorroborated_segment_merges(
        m2c_a8, s1["comps_by_node"].get("A8", {}), s1["marker_clean7_chrs"]
    )
    bad_a7, pairs_a7 = _count_uncorroborated_segment_merges(
        node_maps["A7"]["marker_dom_car"], s1["comps_by_node"].get("A7", {}), s1["marker_clean7_chrs"]
    )
    d2_4_u = statistics.mean(
        [
            1.0 - bad_a8 / max(1, pairs_a8) if pairs_a8 else 1.0,
            1.0 - bad_a7 / max(1, pairs_a7) if pairs_a7 else 1.0,
        ]
    )
    d2_4 = 4.0 * max(0.0, d2_4_u)

    # D2.5: Table S2 core-192 certified segment cohesion at A8 & A7 (3 pts)
    s2_ids = s1["s2_s1_ids"]
    s2_cohs = []
    for nid in ("A8", "A7"):
        m2c = node_maps[nid]["marker_dom_car"]
        m2seg = s1["comps_by_node"].get(nid, {})
        sv: dict[str, Counter[str]] = defaultdict(Counter)
        for mid in s2_ids:
            if mid in m2c and mid in m2seg:
                sv[m2seg[mid]][m2c[mid]] += 1
        vals = [vc.most_common(1)[0][1] / sum(vc.values()) for vc in sv.values() if sum(vc.values()) >= 2]
        if vals:
            s2_cohs.append(statistics.mean(vals))
    s2_coh_mean = statistics.mean(s2_cohs) if s2_cohs else 0.0
    d2_5 = 3.0 * s2_coh_mean
    d2_score = d2_1 + d2_2 + d2_3 + d2_4 + d2_5

    # --- D3: Resolution-Independent Directed Adjacency & Orientation (25 pts) ---
    leaf_block_ori = extract_leaf_block_orientations(result, PANEL_SPECIES[panel])
    d3_weights = D3_WEIGHTS[panel]
    d3_nodes: dict[str, dict[str, Any]] = {}
    for nid in d3_weights:
        slots = tuple(
            s for s in NODE_DESCENDANT_SLOTS[nid] if SLOT_TO_GENOME[s] in PANEL_SPECIES[panel]
        )
        nmap = node_maps[nid]
        mrel = infer_marker_block_relative_orientations(
            nmap["marker_dom_block"],
            s1["marker_species_orientations"],
            leaf_block_ori,
        )
        d3_nodes[nid] = _evaluate_marker_order_d3_node(
            result,
            node_id=nid,
            genes_by_m=genes_by_m,
            gene_occ=gene_occ,
            gene_to_placed_block=nmap["gene_to_placed_block"],
            block_to_car=nmap["block_to_car"],
            marker_dom_block=nmap["marker_dom_block"],
            marker_rel_ori=mrel,
            atom_rank=atom_rank,
            certified_adjs=s1["certified_by_node"].get(nid, set()),
            marker_clean7_chrs=s1["marker_clean7_chrs"],
            active_slots=slots,
        )
    d3_1 = 12.0 * sum(w * float(d3_nodes[n]["d3_1_unit"]) for n, w in d3_weights.items())
    d3_2 = 5.0 * sum(w * float(d3_nodes[n]["d3_2_unit"]) for n, w in d3_weights.items())
    d3_3 = 8.0 * sum(w * float(d3_nodes[n]["d3_3_unit"]) for n, w in d3_weights.items())
    d3_score = d3_1 + d3_2 + d3_3

    # --- D4: Glycine WGD (4) + 600 Gm1/Gm2 DCS (8) + Medicago Density Resilience & S2 Landmarks (8) ---
    wgd_branches = [f"{b.parent}->{b.child}" for b in result.branches if getattr(b, "has_wgd", False)]
    exp_wgd = EXPECTED_WGD_BRANCH[panel]
    if exp_wgd is None:
        wgd_tp = 1.0
        wgd_fp = len(wgd_branches)
    else:
        wgd_tp = 1.0 if exp_wgd in wgd_branches else 0.0
        wgd_fp = sum(1 for b in wgd_branches if b != exp_wgd)
    d4_1 = 4.0 * max(0.0, wgd_tp - 0.5 * wgd_fp)

    dcs_info: dict[str, Any]
    if panel == "10g":
        # 600 markers where Gm1 and Gm2 lie on distinct Glycine chromosomes
        gm_dcs_ids = [
            m["marker_id"]
            for m in markers
            if m["Gm1_chr"] not in UNASSIGNED_LABELS
            and m["Gm2_chr"] not in UNASSIGNED_LABELS
            and m["Gm1_chr"] != m["Gm2_chr"]
        ]
        dcs_by_node = {}
        for nid in ("A5", "A8"):
            sc = node_maps[nid]["slot_dom_car"]
            both = 0
            same = 0
            for mid in gm_dcs_ids:
                c1 = sc.get(mid, {}).get("Gm1")
                c2 = sc.get(mid, {}).get("Gm2")
                if c1 and c2:
                    both += 1
                    if c1 == c2:
                        same += 1
            prec = same / both if both > 0 else 0.0
            cov = both / len(gm_dcs_ids) if gm_dcs_ids else 0.0
            dcs_by_node[nid] = {
                "n_total": len(gm_dcs_ids),
                "n_both_mapped": both,
                "n_same_car": same,
                "same_car_precision": round(prec, 6),
                "both_coverage": round(cov, 6),
            }
        u_dcs = statistics.mean(
            [
                0.60 * dcs_by_node[n]["same_car_precision"]
                + 0.40 * min(1.0, dcs_by_node[n]["both_coverage"] / 0.70)
                for n in ("A5", "A8")
            ]
        )
        d4_2: float | str = 8.0 * u_dcs
        dcs_info = dcs_by_node
    else:
        d4_2 = "not_applicable"
        dcs_info = {"status": "not_applicable_9g"}

    # D4.3: Medicago high-gene-density survival resilience (4 pts) + S2 pan-legume cross-node coverage/cohesion (4 pts)
    mt_markers = [m["marker_id"] for m in markers if m["Mt_chr"] not in UNASSIGNED_LABELS]
    mt_placed_a8 = sum(1 for mid in mt_markers if "Mt" in map_a8["slot_dom_car"].get(mid, {}))
    mt_cov = mt_placed_a8 / len(mt_markers) if mt_markers else 0.0
    mt_resilience_u = min(1.0, mt_cov / 0.70)

    s2_placed_a8 = sum(1 for mid in s2_ids if mid in m2c_a8)
    s2_cov = s2_placed_a8 / len(s2_ids) if s2_ids else 0.0
    s2_landmark_u = 0.50 * min(1.0, s2_cov / 0.80) + 0.50 * s2_coh_mean
    d4_3 = 4.0 * mt_resilience_u + 4.0 * s2_landmark_u

    d4_max = 20.0 if isinstance(d4_2, float) else 12.0
    d4_score = d4_1 + (d4_2 if isinstance(d4_2, float) else 0.0) + d4_3

    # --- D5: Cohesion & Band (4) + LGO Glycine-Drop Stability (4) + Determinism (2) ---
    a8_n_car = len(result.nodes["A8"].chromosomes)
    a7_n_car = len(result.nodes["A7"].chromosomes)
    a5_n_car = len(result.nodes["A5"].chromosomes) if "A5" in result.nodes else len(result.nodes["A4"].chromosomes)
    car_marker_counts = Counter(m2c_a8.values())
    major_share = (
        sum(c for c in car_marker_counts.values() if c >= 3) / len(m2c_a8)
        if m2c_a8
        else 0.0
    )
    # Calibrated A8 CAR band (T6): Ren 2019 A8=7..9 -> tight [7, 18] cap (~2x protochromosomes)
    # Legacy permissive [7, 40] band retained only as 0-weight diagnostic.
    def _legume_band(n_car: int, hi_cap: int = 18) -> float:
        if 7 <= n_car <= hi_cap:
            return 1.0
        if n_car < 7:
            return max(0.0, n_car / 7.0)
        return max(0.0, 1.0 / (1.0 + math.log10(n_car / float(hi_cap)) * 1.5))

    band_u = _legume_band(a8_n_car, hi_cap=18)
    band_u_legacy40 = _legume_band(a8_n_car, hi_cap=40)
    _blk_sz = {
        str(m["msu_id"]): max(1, int(round(float(m.get("ref_columns") or len(m.get("atom_ids") or ()) or 1))))
        for m in result.msus
    }
    a8_n_car_nonsing = sum(
        1 for ch in result.nodes["A8"].chromosomes if sum(_blk_sz.get(str(b), 1) for b in ch.msu_order) >= 2
    )
    band_u_nonsing = _legume_band(a8_n_car_nonsing, hi_cap=18)
    d5_1 = 2.5 * major_share + 1.5 * band_u
    d5_1_nonsing = 2.5 * major_share + 1.5 * band_u_nonsing

    d5_2: float | str = "unknown"
    lgo_ari: float | str = "unknown"
    if panel == "10g" and (compare_9g_export_dir is not None or compare_9g_run_dir is not None):
        if compare_9g_export_dir is not None:
            r9 = load_standard_bundle(compare_9g_export_dir)
            a9_root = compare_9g_export_dir
        else:
            assert compare_9g_run_dir is not None
            r9 = run_pancake_reconstruction(
                compare_9g_run_dir,
                panel="9g_no_glycine",
                skeleton=skeleton,
                coll_dir=coll_dir,
                min_block_columns=min_block_columns,
                use_clsb=use_clsb,
                use_spanning=use_spanning,
                outgroup_recovery=outgroup_recovery,
                block_atom_order=block_atom_order,
            )
            a9_root = compare_9g_run_dir
        gocc9, _ = load_model_gene_occurrences(r9, a9_root)
        slots9 = tuple(s for s in NODE_DESCENDANT_SLOTS["A8"] if SLOT_TO_GENOME[s] != "Glycine_max")
        map9 = _map_markers_at_node(r9.nodes["A8"], markers, genes_by_m, gocc9, slots9)
        m2c_9g = map9["marker_dom_car"]
        shared = sorted(set(m2c_a8) & set(m2c_9g))
        if len(shared) >= 20:
            cl_lgo = compute_partition_clustering(
                [m2c_a8[m] for m in shared],
                [m2c_9g[m] for m in shared],
            )
            lgo_ari = round(float(cl_lgo["ari"]), 6)
            d5_2 = 4.0 * max(0.0, float(lgo_ari))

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
    if panel == "10g" and not isinstance(d5_2, float):
        missing_components.append("D5_2_lgo_glycine_drop_stability")
    if not isinstance(d5_3, float):
        missing_components.append("D5_3_determinism")
    rubric_complete = len(missing_components) == 0

    # Strict fixed full denominator (Hard Rule #4: never shrink RI_max on unknown)
    d5_max = 10.0 if panel == "10g" else 6.0
    total_raw = d1_score + d2_score + d3_score + d4_score + d5_score
    max_eval = 20.0 + 25.0 + 25.0 + d4_max + d5_max
    norm_100 = 100.0 * total_raw / max_eval if max_eval > 0 else 0.0
    common_raw = d1_2 + d2_score + d3_score + d4_score + d5_score
    common_max = max_eval - 12.0
    ri_100 = 100.0 * common_raw / common_max if common_max > 0 else 0.0
    ri_100_nonsing = (
        100.0 * (common_raw - d5_1 + d5_1_nonsing) / common_max if common_max > 0 else 0.0
    )
    d3_channel_split = split_d3_channels(
        d3_1,
        d3_2,
        d3_3,
        ri_total_raw=common_raw,
        ri_max=common_max,
        d2_parsimony_pts=d2_1 + d2_2 + d2_3,
        d2_parsimony_max=18.0,
        d3_3_source="parsimony_free_extant_clean7_cochromosomal_corroboration (Table S1 Ren 2019)",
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

    report = {
        "rubric_version": "legume_ren2019_v1.0",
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
            "G2_extant_chromosomes": {"pass": g2_pass, "observed": g2_obs, "expected_min": {sp: G2_MIN_CHRS[sp] for sp in g2_req_sp}},
            "G3_min_anchor_coverage": {
                "pass": g3_pass,
                "table_s1_marker_coverage": round(s1_cov, 6),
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
                "D1_1_clean7_diploid_block_purity_excluded_in_RI": round(d1_1, 2),
                "D1_2_three_clade_coassignment": round(d1_2, 2),
            },
            "D2_ancestral_partition": {
                "score": round(d2_score, 2),
                "max": 25.0,
                "D2_1_a8_certified_segments": round(d2_1, 2),
                "D2_2_millettioid_spine_A7_A6_A5": round(d2_2, 2),
                "D2_3_clade_ancestors_A4_A3_A2_A1": round(d2_3, 2),
                "D2_4_uncorroborated_false_merge_safety": round(d2_4, 2),
                "D2_5_table_s2_core192_cohesion": round(d2_5, 2),
            },
            "D3_adjacency_and_orientation": {
                "score": round(d3_score, 2),
                "max": 25.0,
                "D3_1_certified_adjacency_f1": round(d3_1, 2),
                "D3_2_orientation_fidelity": round(d3_2, 2),
                "D3_3_edge_safety": round(d3_3, 2),
                "channel_split": d3_channel_split,
            },
            "D4_wgd_dcs_and_panlegume_landmarks": {
                "score": round(d4_score, 2),
                "max_evaluable": round(d4_max, 1),
                "D4_1_glycine_wgd_specificity": round(d4_1, 2),
                "D4_2_glycine_600_dcs_homeologs": round(d4_2, 2) if isinstance(d4_2, float) else "not_applicable",
                "D4_3_medicago_density_resilience_and_s2_landmarks": round(d4_3, 2),
            },
            "D5_cohesion_and_robustness": {
                "score": round(d5_score, 2),
                "max_evaluable": round(d5_max, 1),
                "D5_1_cohesion_and_car_band": round(d5_1, 2),
                "D5_2_lgo_glycine_drop_stability": round(d5_2, 2) if isinstance(d5_2, float) else "unknown",
                "D5_3_determinism": round(d5_3, 2) if isinstance(d5_3, float) else "unknown",
            },
        },
        "metrics": {
            "a8_n_car": a8_n_car,
            "a8_n_car_non_singleton": a8_n_car_nonsing,
            "a7_n_car": a7_n_car,
            "a5_or_a4_n_car": a5_n_car,
            "table_s1_marker_coverage": round(s1_cov, 6),
            "clean7_diploid_block_purity": round(clean7_purity, 6),
            "all8_diploid_block_purity": round(all8_purity, 6),
            "three_clade_coassignment_mapped": round(c3_mapped_rate, 6),
            "three_clade_coassignment_total": round(c3_total_rate, 6),
            "partition_by_node": {
                nid: {
                    "ari": node_part[nid].get("ari", "unknown"),
                    "v_measure": node_part[nid].get("v_measure", "unknown"),
                    "reference_cohesion": node_part[nid].get("reference_cohesion", "unknown"),
                    "unit": node_part_unit[nid],
                }
                for nid in req_nodes
            },
            "uncorroborated_segment_merges": {
                "A8_bad": bad_a8,
                "A8_pairs": pairs_a8,
                "A7_bad": bad_a7,
                "A7_pairs": pairs_a7,
            },
            "adjacencies_marker_order": d3_nodes,
            "wgd": {
                "expected_branch": exp_wgd,
                "observed_wgd_branches": wgd_branches,
                "n_false_positive_wgd_branches": wgd_fp,
            },
            "glycine_dcs": dcs_info,
            "medicago_marker_coverage_a8": round(mt_cov, 6),
            "table_s2_coverage_a8": round(s2_cov, 6),
            "table_s2_segment_cohesion": round(s2_coh_mean, 6),
            "robustness": {
                "a8_major_anchor_share": round(major_share, 6),
                "a8_car_band_unit": round(band_u, 6),
                "lgo_glycine_drop_ari": lgo_ari,
                "determinism_pass": det_pass,
            },
        },
        "diagnostics_zero_weight": {
            "all8_diploid_block_purity_with_Cc": round(all8_purity, 6),
            "a8_car_band_legacy40": round(band_u_legacy40, 6),
            "a8_car_band_non_singleton": round(band_u_nonsing, 6),
            "node_n_car": {nid: len(result.nodes[nid].chromosomes) for nid in req_nodes if nid in result.nodes},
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
    parser.add_argument("--panel", choices=("10g", "9g_no_glycine"), default="10g")
    parser.add_argument("--skeleton", choices=("contiguous", "msu"), default="contiguous")
    parser.add_argument("--coll-dir", type=Path, default=CACHE / "coll")
    parser.add_argument("--min-block-columns", type=int, default=120)
    parser.add_argument("--block-atom-order", choices=("medoid", "reference"), default="medoid")
    parser.add_argument("--compare-9g-run-dir", type=Path, default=None)
    parser.add_argument("--compare-9g-export-dir", type=Path, default=None)
    parser.add_argument("--replicate-export-dir", type=Path, default=None)
    parser.add_argument("--check-determinism", action="store_true")
    parser.add_argument("--write-export", action="store_true")
    parser.add_argument("--out-dir", type=Path, default=None)
    args = parser.parse_args(argv)

    rep = evaluate_legume_run(
        args.run_dir,
        tag=args.tag,
        panel=args.panel,
        skeleton=args.skeleton,
        coll_dir=args.coll_dir,
        min_block_columns=args.min_block_columns,
        block_atom_order=args.block_atom_order,
        export_dir=args.export_dir,
        compare_9g_run_dir=args.compare_9g_run_dir,
        compare_9g_export_dir=args.compare_9g_export_dir,
        replicate_export_dir=args.replicate_export_dir,
        check_determinism=args.check_determinism,
        write_export=args.write_export,
        out_dir=args.out_dir,
    )
    print(json.dumps(rep["scores"], indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
