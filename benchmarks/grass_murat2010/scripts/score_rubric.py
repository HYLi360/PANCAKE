#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Pipeline-agnostic structural evaluator and five-dimension rubric scorer for
grass_murat2010 (Murat et al. 2010, revised per subsequent literature).

Implements ``inputs/scoring_rubric.json`` (``grass_murat2010_v1.0`` +
``common_comparison_v1`` ``RI_100``) with:
1. Gate 0 hard invariants across AGK12, BOP, and Panicoideae, extant leaf
   chromosome completeness (Os=12, Bd=5, Sb=10, Zm=10), and minimum 3-subfamily
   diploid marker coverage (default >= 50%, strict atoms.tsv membership).
2. Literature-audited reference targets:
   - Consensus post-rho AGK12 (n=12) and Panicoideae (n=10: A3+A10, A7+A9);
   - Revised Bd04 NCF#6 double-nested topology (IBI 2010 & Bd v3.0 synteny);
   - Revised A5 maize homoeologs including Zm10 (Schnable et al. 2011 & NAM-5.0);
   - Zero-leakage 509-marker diploid RBH reference (507 canonical AGK12 + 2
     explicit ``unknown_bgc_a11_a12`` markers);
   - Pre-rho AGK5/7, Poales root, paper_blocks, CI/maize-17 NCF counts, and bare
     n_car recorded strictly as 0-weight diagnostics.
3. Full common bundle support (``--export-dir`` with ``leaf_blocks.tsv``,
   ``ancestral_karyotype.json``, ``branch_wgd.tsv``, ``atoms.tsv``) and
   resolution-independent marker-order D3 via ``(atom_rank, canonical_column_rank)``.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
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

REPO = Path(__file__).resolve().parents[4]
BENCH = Path(__file__).resolve().parents[1]
INPUTS = BENCH / "inputs"
CACHE = Path(os.environ.get("GRASS_CACHE", str(_resolve_data_root() / "grass_murat2010"))).expanduser()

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
    compute_block_species_purity,
    compute_dual_reference_purity,
    compute_partition_clustering,
    directed_adjacencies_from_marker_orders,
    evaluate_block_adjacencies,
    extract_leaf_block_orientations,
    infer_marker_block_relative_orientations,
    load_model_gene_occurrences,
    split_d3_channels,
)

DIPLOID_SPECIES = ("Oryza_sativa", "Brachypodium_distachyon", "Sorghum_bicolor")
CORE_SPECIES = (
    "Oryza_sativa",
    "Brachypodium_distachyon",
    "Sorghum_bicolor",
    "Zea_mays",
)
ALL_SPECIES = (
    "Oryza_sativa",
    "Brachypodium_distachyon",
    "Sorghum_bicolor",
    "Zea_mays",
    "Ananas_comosus",
)
SLOT_TO_SPECIES = {
    "Os": "Oryza_sativa",
    "Bd": "Brachypodium_distachyon",
    "Sb": "Sorghum_bicolor",
    "Zm1": "Zea_mays",
    "Zm2": "Zea_mays",
    "Ac": "Ananas_comosus",
}
EXPECTED_LEAVES = {
    "Oryza_sativa": 12,
    "Brachypodium_distachyon": 5,
    "Sorghum_bicolor": 10,
    "Zea_mays": 10,
}
CORE_NODES = ("AGK12", "BOP", "Panicoideae")
UNASSIGNED_LABELS = frozenset(DEFAULT_UNASSIGNED_LABELS) | {
    "NA",
    "na",
    "unknown_bgc_a11_a12",
}
BD_NCF_PAIRS = (
    ("A7", "A6"),
    ("A3", "A7"),
    ("A1", "A5"),
    ("A8", "A10"),
    ("A2", "A8"),
    ("A11", "A12"),
    ("A9", "A12"),
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, fields: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(
            fh, fieldnames=fields, delimiter="\t", extrasaction="ignore", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def coverage_factor(cov: float, c_ref: float = 0.80) -> float:
    if c_ref <= 0.0:
        return 1.0
    return min(1.0, max(0.0, cov / c_ref))


def car_band_score(n_car: int, lo: int, hi: int) -> float:
    if lo <= n_car <= hi:
        return 1.0
    if n_car > hi:
        return max(0.0, 1.0 - (n_car - hi) / 18.0)
    return max(0.0, 1.0 - (lo - n_car) / 4.0)


def load_reference_inputs() -> dict[str, Any]:
    rubric = json.loads((INPUTS / "scoring_rubric.json").read_text(encoding="utf-8"))
    paper_ref = json.loads((INPUTS / "paper_murat2010_reference.json").read_text(encoding="utf-8"))
    markers = read_tsv(INPUTS / "agk12_rbh_markers.tsv")
    marker_genes = read_tsv(INPUTS / "agk12_rbh_genes.tsv")
    tree_4g = (INPUTS / "tree_4grass.nwk").read_text(encoding="utf-8").strip()
    tree_5p = (INPUTS / "tree_5poales.nwk").read_text(encoding="utf-8").strip()
    tree_3g = (INPUTS / "tree_3grass.nwk").read_text(encoding="utf-8").strip()
    return {
        "rubric": rubric,
        "paper_ref": paper_ref,
        "markers": markers,
        "marker_genes": marker_genes,
        "tree_4g": tree_4g,
        "tree_5p": tree_5p,
        "tree_3g": tree_3g,
    }


def build_independent_certified_reference(
    markers: list[dict[str, str]], tree_4g_newick: str
) -> dict[str, Any]:
    """Build fixed canonical 4-grass parsimony-certified marker adjacencies."""
    raw: dict[str, dict[str, list[tuple[int, str, str]]]] = defaultdict(lambda: defaultdict(list))
    marker_sp_ori: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    for m in markers:
        mid = str(m["marker_id"])
        for slot in ("Os", "Bd", "Sb", "Zm1", "Zm2"):
            ch = str(m[f"{slot}_chr"])
            ori = str(m[f"{slot}_ori"])
            if ch in UNASSIGNED_LABELS or ori not in {"+", "-"}:
                continue
            sp = SLOT_TO_SPECIES[slot]
            order_val = int(m.get(f"{slot}_order") or m[f"{slot}_start"])
            raw[sp][ch].append((order_val, mid, ori))
            marker_sp_ori[mid].append((sp, ch, ori))

    orders: dict[str, dict[str, list[tuple[str, str]]]] = {}
    for sp, chrs in raw.items():
        orders[sp] = {}
        for ch, items in chrs.items():
            items.sort(key=lambda x: (x[0], x[1]))
            orders[sp][ch] = [(mid, ori) for _, mid, ori in items]

    sp_adjs = directed_adjacencies_from_marker_orders(orders)
    certified_by_node = certified_ancestral_marker_adjacencies(
        tree_4g_newick,
        sp_adjs,
        min_branches=2,
        include_root=True,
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
    panel: str,
    skeleton: str,
    tree_newick: str,
    ploidy_path: Path | None,
    coll_dir: Path | None,
    min_block_columns: int,
    clsb: bool,
    spanning: bool,
    outgroup_recovery: bool,
    block_atom_order: str,
) -> Any:
    if skeleton == "contiguous":
        cfg = KaryotypeConfig(
            min_block_columns=min_block_columns,
            clsb_merge=clsb,
            outgroup_recovery=outgroup_recovery,
            block_atom_order=block_atom_order,
        )
        return reconstruct_contiguous_karyotypes(
            run_dir,
            tree_newick=tree_newick,
            ploidy_path=ploidy_path if (ploidy_path and ploidy_path.is_file()) else None,
            config=cfg,
            spanning_coll_dir=coll_dir if (spanning and coll_dir and coll_dir.is_dir()) else None,
        )
    if skeleton == "msu":
        return reconstruct_multigenome_karyotypes(
            run_dir,
            tree_newick=tree_newick,
            ploidy_path=ploidy_path if (ploidy_path and ploidy_path.is_file()) else None,
            color_frame="auto",
            include_intermediates=False,
            min_msu_columns=min_block_columns,
            skeleton="msu",
        )
    raise ValueError(f"unsupported skeleton: {skeleton!r}")


def _canonical_karyotype_digest(
    result: Any, nodes: tuple[str, ...], *, include_orientation: bool = True
) -> str:
    payload_obj: dict[str, Any] = {}
    for nid in nodes:
        if nid not in result.nodes:
            continue
        node = result.nodes[nid]
        state = result.nodes_result.nodes.get(nid)
        oriented = (
            list(getattr(state, "oriented_chromosomes", ()) or ())
            if (include_orientation and state is not None)
            else []
        )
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
    result: Any, run_dir: Path, out_dir: Path, root_node: str = "AGK12"
) -> None:
    """Write the pipeline-agnostic 4-file bundle matching rosaceae_jung2012."""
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
    """Load the 4-file common bundle into the duck-typed result consumed by the scorer."""
    payload = json.loads((export_dir / "ancestral_karyotype.json").read_text(encoding="utf-8"))
    coordinate_system = payload.get("coordinate_system", "gene_order")
    if coordinate_system != "gene_order" or int(payload.get("gene_order_base", 1)) != 1:
        raise ValueError("common bundles require 1-based gene_order coordinates")
    root_node = str(payload.get("root_node") or "AGK12")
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
        if sp not in present_leaf_species and sp not in CORE_SPECIES:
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


def _map_markers_at_node(
    node: Any,
    markers: list[dict[str, str]],
    genes_by_marker: dict[str, list[dict[str, str]]],
    gene_occ: dict[tuple[str, str], list[dict]],
    atom_rank: dict[str, dict[str, int]],
) -> dict[str, Any]:
    """Map independent diploid/maize markers onto a given ancestral node's CARs."""
    block_to_car: dict[str, str] = {}
    for idx, ch in enumerate(node.chromosomes, start=1):
        cid = f"CAR{idx:02d}"
        for bid in ch.msu_order:
            block_to_car[str(bid)] = cid
    placed_blocks = set(block_to_car)

    def gene_to_placed_block(sp: str, gid: str) -> str:
        occ_list = gene_occ.get((sp, gid), ())
        b_cnt: Counter[str] = Counter()
        for rec in occ_list:
            bid = str(rec["block_id"])
            if bid in placed_blocks:
                b_cnt[bid] += 1
        if not b_cnt:
            return "unknown"
        return sorted(b_cnt.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]

    def _top_block_by_car(votes: Counter[str]) -> str:
        if not votes:
            return "unknown"
        car_votes: Counter[str] = Counter()
        for bid, cnt in votes.items():
            car_votes[block_to_car[bid]] += cnt
        dom_car = sorted(car_votes.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
        return sorted(
            ((bid, cnt) for bid, cnt in votes.items() if block_to_car[bid] == dom_car),
            key=lambda kv: (-kv[1], kv[0]),
        )[0][0]

    marker_dom_block: dict[str, str] = {}
    marker_dom_car: dict[str, str] = {}
    block_species_chr_votes: dict[str, dict[str, Counter[str]]] = defaultdict(
        lambda: defaultdict(Counter)
    )
    block_agk_votes: dict[str, Counter[str]] = defaultdict(Counter)

    n_3sub_mapped = 0
    n_3sub_same_car = 0
    n_rbh_dcs_total = 0
    n_rbh_dcs_both = 0
    n_rbh_dcs_same_car = 0

    for m in markers:
        mid = str(m["marker_id"])
        agk = str(m["agk12_chr"])
        grows = genes_by_marker[mid]
        blk_votes: Counter[str] = Counter()
        slot_votes: dict[str, Counter[str]] = defaultdict(Counter)

        for gr in grows:
            for slot in ("Os", "Bd", "Sb"):
                gid = str(gr[f"{slot}_gene_id"])
                if gid in UNASSIGNED_LABELS:
                    continue
                sp = SLOT_TO_SPECIES[slot]
                bid = gene_to_placed_block(sp, gid)
                if bid != "unknown":
                    slot_votes[slot][bid] += 1
                    blk_votes[bid] += 1
                    block_species_chr_votes[bid][sp][str(gr[f"{slot}_chr"])] += 1
                    if agk not in UNASSIGNED_LABELS:
                        block_agk_votes[bid][agk] += 1
            for slot in ("Zm1", "Zm2"):
                gid = str(gr[f"{slot}_gene_id"])
                if gid in UNASSIGNED_LABELS:
                    continue
                bid = gene_to_placed_block("Zea_mays", gid)
                if bid != "unknown":
                    slot_votes[slot][bid] += 1
                    blk_votes[bid] += 1

        os_b = _top_block_by_car(slot_votes["Os"])
        bd_b = _top_block_by_car(slot_votes["Bd"])
        sb_b = _top_block_by_car(slot_votes["Sb"])
        z1_b = _top_block_by_car(slot_votes["Zm1"])
        z2_b = _top_block_by_car(slot_votes["Zm2"])

        if os_b != "unknown" and bd_b != "unknown" and sb_b != "unknown":
            n_3sub_mapped += 1
            if block_to_car[os_b] == block_to_car[bd_b] == block_to_car[sb_b]:
                n_3sub_same_car += 1

        if (
            str(m["Zm1_chr"]) not in UNASSIGNED_LABELS
            and str(m["Zm2_chr"]) not in UNASSIGNED_LABELS
        ):
            n_rbh_dcs_total += 1
            if z1_b != "unknown" and z2_b != "unknown":
                n_rbh_dcs_both += 1
                if block_to_car[z1_b] == block_to_car[z2_b]:
                    n_rbh_dcs_same_car += 1

        dom_b = _top_block_by_car(blk_votes)
        if dom_b != "unknown":
            marker_dom_block[mid] = dom_b
            marker_dom_car[mid] = block_to_car[dom_b]

    block_dom_agk: dict[str, str] = {}
    for bid, av in block_agk_votes.items():
        tot = sum(av.values())
        if tot >= 1:
            top_a, cnt = sorted(av.items(), key=lambda kv: (-kv[1], kv[0]))[0]
            if cnt / tot >= 0.70:
                block_dom_agk[bid] = top_a

    return {
        "block_to_car": block_to_car,
        "placed_blocks": placed_blocks,
        "gene_to_placed_block": gene_to_placed_block,
        "marker_dom_block": marker_dom_block,
        "marker_dom_car": marker_dom_car,
        "block_species_chr_votes": block_species_chr_votes,
        "block_dom_agk": block_dom_agk,
        "n_3sub_mapped": n_3sub_mapped,
        "n_3sub_same_car": n_3sub_same_car,
        "n_rbh_dcs_total": n_rbh_dcs_total,
        "n_rbh_dcs_both": n_rbh_dcs_both,
        "n_rbh_dcs_same_car": n_rbh_dcs_same_car,
    }


def _count_major_proto_merges(
    marker_dom_car: dict[str, str],
    marker_to_proto: dict[str, str],
    *,
    min_share: float = 0.25,
) -> tuple[int, list[str], dict[str, set[str]]]:
    """Count resolution-independent false merges between distinct protochromosomes.

    Two distinct expected protochromosomes (P1, P2) count as falsely merged if a
    single CAR captures >= ``min_share`` of placed markers of P1 AND >= ``min_share``
    of placed markers of P2 (or both share the exact same dominant CAR).
    """
    proto_car_counts: dict[str, Counter[str]] = defaultdict(Counter)
    proto_totals: Counter[str] = Counter()
    for mid, cid in marker_dom_car.items():
        p = marker_to_proto.get(mid, "unknown")
        if p in UNASSIGNED_LABELS:
            continue
        proto_car_counts[p][cid] += 1
        proto_totals[p] += 1

    proto_dom_car: dict[str, str] = {}
    car_major_protos: dict[str, set[str]] = defaultdict(set)
    for p, cnts in proto_car_counts.items():
        tot = proto_totals[p]
        if tot == 0:
            continue
        dom_c = sorted(cnts.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
        proto_dom_car[p] = dom_c
        car_major_protos[dom_c].add(p)
        for cid, c in cnts.items():
            if c / tot >= min_share and c >= 3:
                car_major_protos[cid].add(p)

    merged_pairs: set[tuple[str, str]] = set()
    for cid, pset in car_major_protos.items():
        if len(pset) >= 2:
            for p1, p2 in itertools.combinations(sorted(pset), 2):
                merged_pairs.add((p1, p2))
    pair_labels = sorted(f"{a}+{b}" for a, b in merged_pairs)
    return len(merged_pairs), pair_labels, dict(car_major_protos)


def evaluate_marker_order_adjacencies_node(
    result: Any,
    *,
    node_id: str,
    genes_by_marker: dict[str, list[dict[str, str]]],
    gene_occ: dict[tuple[str, str], list[dict]],
    gene_to_placed_block: Any,
    block_to_car: dict[str, str],
    marker_dom_block: dict[str, str],
    marker_rel_ori: dict[str, str],
    atom_rank: dict[str, dict[str, int]],
    certified_adjs: set,
    marker_proto_label: dict[str, str],
) -> dict[str, Any]:
    """Resolution-independent directed marker-order D3 at a single ancestral node."""
    node = result.nodes[node_id]
    state = result.nodes_result.nodes[node_id]
    oriented = list(getattr(state, "oriented_chromosomes", ()) or ())
    is_directed = bool(oriented)
    car_sequences: dict[str, list[tuple[str, str]]] = {}
    if is_directed:
        for idx, seq in enumerate(oriented, start=1):
            normalized = [(str(b), str(o)) for b, o in seq]
            cid = block_to_car.get(normalized[0][0], f"CAR{idx:02d}") if normalized else f"CAR{idx:02d}"
            car_sequences[cid] = normalized
    else:
        for idx, ch in enumerate(node.chromosomes, start=1):
            car_sequences[f"CAR{idx:02d}"] = [(str(b), "unknown") for b in ch.msu_order]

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
        for gr in genes_by_marker.get(mid, ()):
            rank = int(gr.get("gene_rank") or gr.get("Os_order") or 0)
            for sp, col in (
                ("Oryza_sativa", "Os_gene_id"),
                ("Brachypodium_distachyon", "Bd_gene_id"),
                ("Sorghum_bicolor", "Sb_gene_id"),
                ("Zea_mays", "Zm1_gene_id"),
                ("Zea_mays", "Zm2_gene_id"),
            ):
                gid = str(gr[col])
                if gid in UNASSIGNED_LABELS:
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
                    observations.append((rank, position))
                    if sp in DIPLOID_SPECIES:
                        sp_observations[sp].append((rank, position))
        if not observations:
            continue
        # Prefer Oryza_sativa gene ranks when present at this node (AGK12/BOP),
        # falling back to Sorghum_bicolor (Panicoideae) or Brachypodium_distachyon.
        # All three diploid columns share the exact same canonical marker gene_rank 1..n.
        chosen_obs: list[tuple[int, float]] = []
        for pref_sp in ("Oryza_sativa", "Sorghum_bicolor", "Brachypodium_distachyon"):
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
        adj for adj in certified_adjs if adj[0][0] in mapped and adj[1][0] in mapped
    }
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
        eff_e1 = e1 if o1 == "+" else ("h" if e1 == "t" else "t")
        eff_e2 = e2 if o2 == "+" else ("h" if e2 == "t" else "t")
        p1 = float(loc1["position"])
        p2 = float(loc2["position"])
        if p1 == p2:
            continue
        relative_order_eval += 1
        if (eff_e1 == "t" and eff_e2 == "h" and p1 <= p2) or (
            eff_e1 == "h" and eff_e2 == "t" and p1 >= p2
        ):
            relative_order_ok += 1

    e2e_signed_recall = relative_order_ok / max(1, n_cert_mapped)
    e2e_unsigned_recall = same_car / max(1, n_cert_mapped)
    rel_ori_fidelity = relative_order_ok / max(1, relative_order_eval)
    rel_ori_cov = relative_order_eval / max(1, n_cert_mapped)

    if is_directed:
        signed_f1 = float(adj_eval["signed_f1"]) if isinstance(adj_eval["signed_f1"], float) else 0.0
        d3_1_raw = coverage_factor(cert_cov, 0.75) * (0.6 * signed_f1 + 0.4 * e2e_signed_recall)
        d3_2_raw = coverage_factor(rel_ori_cov, 0.75) * rel_ori_fidelity
    else:
        unsigned_f1 = (
            float(adj_eval["unsigned_f1"]) if isinstance(adj_eval["unsigned_f1"], float) else 0.0
        )
        d3_1_raw = 0.60 * coverage_factor(cert_cov, 0.75) * (
            0.6 * unsigned_f1 + 0.4 * e2e_unsigned_recall
        )
        d3_2_raw = 0.0

    n_model = len(model_signed) if is_directed else len(model_unsigned)
    n_chimeric = sum(
        1
        for pair in model_unsigned
        if len(pair) == 2
        and marker_proto_label.get(tuple(pair)[0], "unknown") not in UNASSIGNED_LABELS
        and marker_proto_label.get(tuple(pair)[1], "unknown") not in UNASSIGNED_LABELS
        and marker_proto_label[tuple(pair)[0]] != marker_proto_label[tuple(pair)[1]]
    )
    n_safety_evaluable = sum(
        1
        for pair in model_unsigned
        if len(pair) == 2
        and all(marker_proto_label.get(mid, "unknown") not in UNASSIGNED_LABELS for mid in pair)
    )
    safety_cov = n_safety_evaluable / max(1, len(model_unsigned))
    edge_safety = 1.0 - n_chimeric / max(1, n_safety_evaluable)
    d3_3_raw = safety_cov * edge_safety if n_model > 0 else 0.0

    return {
        "node_id": node_id,
        "is_directed": is_directed,
        "d3_1_unit": d3_1_raw,
        "d3_2_unit": d3_2_raw,
        "d3_3_unit": d3_3_raw,
        "n_cert_total": n_cert_total,
        "n_cert_mapped": n_cert_mapped,
        "cert_cov": round(cert_cov, 6),
        "n_model_edges": n_model,
        "signed_f1": adj_eval["signed_f1"],
        "unsigned_f1": adj_eval["unsigned_f1"],
        "end_to_end_signed_recall": round(e2e_signed_recall, 6),
        "end_to_end_unsigned_recall": round(e2e_unsigned_recall, 6),
        "relative_order_ok": relative_order_ok,
        "relative_order_eval": relative_order_eval,
        "relative_order_fidelity": round(rel_ori_fidelity, 6),
        "relative_order_coverage": round(rel_ori_cov, 6),
        "n_chimeric_cross_proto": n_chimeric,
        "n_safety_evaluable": n_safety_evaluable,
        "edge_safety": round(edge_safety, 6),
        "ambiguous_tied_boundaries": ambiguous_tied_boundaries,
    }


def _audit_diploid_ncfs_and_maize_dcs(
    result: Any,
    paper_ref: dict[str, Any],
    agk_block_label: dict[str, str],
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Audit all 9 diploid NCFs (with revised Bd04 double-nested NCF#6) and
    maize leaf DCS (with revised A5->Zm10 homoeology)."""

    def leaf_chr_runs(sp: str) -> dict[str, list[dict]]:
        lnode = result.nodes.get(sp)
        if lnode is None:
            return {}
        out: dict[str, list[dict]] = {}
        for ch in lnode.chromosomes:
            runs: list[dict] = []
            for blk in ch.blocks:
                if getattr(blk, "status", "present") != "present":
                    continue
                agk = agk_block_label.get(str(blk.msu_id))
                if not agk:
                    continue
                if runs and runs[-1]["agk"] == agk:
                    runs[-1]["n_blocks"] += 1
                    runs[-1]["n_columns"] += max(1, int(getattr(blk, "n_columns", 1)))
                else:
                    runs.append(
                        {
                            "agk": agk,
                            "n_blocks": 1,
                            "n_columns": max(1, int(getattr(blk, "n_columns", 1))),
                        }
                    )
            out[str(ch.chr_id)] = runs
        return out

    bd_runs = leaf_chr_runs("Brachypodium_distachyon")
    sb_runs = leaf_chr_runs("Sorghum_bicolor")

    ncf_details = []
    n_recovered = 0
    n_exp_trans = 0
    n_obs_trans = 0
    bd04_a9_short_arm_resolved = False

    for ncf in paper_ref["diploid_ncfs"]:
        sp = ncf["genome"]
        chrom = ncf["chrom"]
        outer = ncf["outer"]
        inner = ncf["inner"]
        runs = (bd_runs if sp == "Brachypodium_distachyon" else sb_runs).get(chrom, [])
        if runs and len(runs) > 10 and max(r["n_columns"] for r in runs) >= 10:
            filtered_runs = [r for r in runs if r["n_columns"] >= 3]
            if filtered_runs:
                runs = filtered_runs
        seq = [k for k, _ in itertools.groupby(r["agk"] for r in runs)]
        inner_idxs = [i for i, a in enumerate(seq) if a == inner]
        outer_idxs = [i for i, a in enumerate(seq) if a == outer]
        adj_pairs = list(zip(seq, seq[1:]))

        if ncf["type"] == "nested":
            n_exp_trans += 2
            left_flank = any(oi < ii for oi in outer_idxs for ii in inner_idxs)
            right_flank = any(oi > ii for oi in outer_idxs for ii in inner_idxs)
            n_trans = sum(1 for a, b in adj_pairs if {a, b} == {outer, inner})
            n_obs_trans += min(2, n_trans)
            recovered = bool(left_flank and right_flank)
        elif ncf["type"] == "nested_in_a12_via_a9":
            n_exp_trans += 2
            a12_idxs = [i for i, a in enumerate(seq) if a == "A12"]
            a9_idxs = [i for i, a in enumerate(seq) if a == "A9"]
            a11_in_a12 = bool(
                inner_idxs
                and a12_idxs
                and any(ai < ii for ai in a12_idxs for ii in inner_idxs)
                and any(ai > ii for ai in a12_idxs for ii in inner_idxs)
            )
            a11_in_a9 = bool(
                inner_idxs
                and a9_idxs
                and any(ai < ii for ai in a9_idxs for ii in inner_idxs)
                and any(ai > ii for ai in a9_idxs for ii in inner_idxs)
            )
            bd04_a9_short_arm_resolved = a11_in_a9
            n_trans = sum(
                1 for a, b in adj_pairs if {a, b} in ({"A11", "A12"}, {"A11", "A9"})
            )
            n_obs_trans += min(2, n_trans)
            recovered = bool(a11_in_a12 or a11_in_a9)
        else:
            n_exp_trans += 1
            n_trans = sum(1 for a, b in adj_pairs if {a, b} == {outer, inner})
            n_obs_trans += min(1, n_trans)
            recovered = bool(inner_idxs and outer_idxs and n_trans >= 1)

        if recovered:
            n_recovered += 1
        ncf_details.append(
            {
                "id": ncf["id"],
                "chrom": chrom,
                "outer": outer,
                "inner": inner,
                "type": ncf["type"],
                "observed_agk_sequence": seq,
                "recovered_topology": recovered,
                "observed_transitions": n_trans,
            }
        )

    ncf_audit = {
        "n_diploid_ncfs_total": len(paper_ref["diploid_ncfs"]),
        "n_diploid_ncfs_recovered": n_recovered,
        "ncf_recovery_rate": round(n_recovered / max(1, len(paper_ref["diploid_ncfs"])), 6),
        "n_expected_transitions": n_exp_trans,
        "n_observed_transitions": n_obs_trans,
        "transition_recall": round(n_obs_trans / max(1, n_exp_trans), 6),
        "bd04_a9_short_arm_resolved": bd04_a9_short_arm_resolved,
        "details": ncf_details,
    }

    # Maize leaf DCS audit (resolution-agnostic by aggregating per AGK12 protochromosome
    # AND per annotated block so singleton-gene blocks and coarse macroblocks are both measured fairly)
    zm_node = result.nodes.get("Zea_mays")
    agk_orth = paper_ref["agk12_orthology"]
    block_zm_chrs: dict[str, Counter[str]] = defaultdict(Counter)
    proto_zm_chrs: dict[str, Counter[str]] = defaultdict(Counter)
    if zm_node is not None:
        for ch in zm_node.chromosomes:
            for blk in ch.blocks:
                if getattr(blk, "status", "present") != "present":
                    continue
                bid = str(blk.msu_id)
                if bid in agk_block_label:
                    agk = agk_block_label[bid]
                    w = max(1, int(getattr(blk, "n_columns", 1)))
                    block_zm_chrs[bid][str(ch.chr_id)] += w
                    proto_zm_chrs[agk][str(ch.chr_id)] += w

    n_agk_present_zm = 0
    n_agk_2copy_zm = 0
    n_col_total = 0
    n_col_expected = 0
    for agk, rec in agk_orth.items():
        zc = proto_zm_chrs.get(agk)
        if not zc:
            continue
        n_agk_present_zm += 1
        tot_c = sum(zc.values())
        sig_chrs = [c for c, v in zc.items() if v >= max(3, 0.08 * tot_c)]
        if len(sig_chrs) >= 2:
            n_agk_2copy_zm += 1
        exp_zm = set(rec["Zm"])
        for c, v in zc.items():
            n_col_total += v
            if c in exp_zm:
                n_col_expected += v

    n_blk_present = sum(1 for bid in agk_block_label if bid in block_zm_chrs)
    n_blk_2copy = 0
    for bid, zc in block_zm_chrs.items():
        tot_c = sum(zc.values())
        sig = [c for c, v in zc.items() if v >= max(5, 0.10 * tot_c)]
        if len(sig) >= 2:
            n_blk_2copy += 1

    maize_dcs_audit = {
        "n_agk12_protochromosomes_in_maize": n_agk_present_zm,
        "agk12_maize_coverage": round(n_agk_present_zm / 12.0, 6),
        "n_agk12_with_2plus_maize_chrs": n_agk_2copy_zm,
        "agk12_dcs_2copy_rate": round(n_agk_2copy_zm / 12.0, 6),
        "block_dcs_2copy_rate_diagnostic": round(n_blk_2copy / max(1, n_blk_present), 6),
        "maize_revised_homoeolog_chr_purity": round(n_col_expected / max(1, n_col_total), 6),
        "per_agk12_maize_chromosomes": {
            agk: dict(proto_zm_chrs[agk].most_common(5))
            for agk in sorted(agk_orth, key=lambda a: int(a[1:]))
        },
    }
    return ncf_audit, maize_dcs_audit


def _extract_marker_car_map(
    run_dir: Path | None,
    *,
    export_dir: Path | None,
    panel: str,
    skeleton: str,
    tree_newick: str,
    ploidy_path: Path | None,
    coll_dir: Path | None,
    min_block_columns: int,
    clsb: bool,
    spanning: bool,
    outgroup_recovery: bool,
    block_atom_order: str,
    markers: list[dict[str, str]],
    genes_by_marker: dict[str, list[dict[str, str]]],
) -> dict[str, str]:
    if export_dir is not None:
        res = load_standard_bundle(export_dir)
        occ_dir = export_dir
    else:
        assert run_dir is not None
        res = run_pancake_reconstruction(
            run_dir,
            panel=panel,
            skeleton=skeleton,
            tree_newick=tree_newick,
            ploidy_path=ploidy_path,
            coll_dir=coll_dir,
            min_block_columns=min_block_columns,
            clsb=clsb,
            spanning=spanning,
            outgroup_recovery=outgroup_recovery,
            block_atom_order=block_atom_order,
        )
        occ_dir = run_dir
    if "AGK12" not in res.nodes:
        return {}
    occ, arank = load_model_gene_occurrences(res, occ_dir)
    mapped = _map_markers_at_node(res.nodes["AGK12"], markers, genes_by_marker, occ, arank)
    return mapped["marker_dom_car"]


def evaluate_grass_run(
    run_dir: Path | None,
    *,
    tag: str,
    panel: str = "4grass",
    skeleton: str = "contiguous",
    coll_dir: Path | None = None,
    min_block_columns: int = 120,
    clsb: bool = True,
    spanning: bool = True,
    outgroup_recovery: bool = True,
    use_ploidy: bool = True,
    block_atom_order: str = "medoid",
    compare_5p_run_dir: Path | None = None,
    compare_5p_export_dir: Path | None = None,
    compare_3g_run_dir: Path | None = None,
    compare_3g_export_dir: Path | None = None,
    export_dir: Path | None = None,
    replicate_export_dir: Path | None = None,
    check_determinism: bool = False,
    min_coverage_gate: float | None = None,
    out_dir: Path | None = None,
) -> dict[str, Any]:
    refs = load_reference_inputs()
    rubric = refs["rubric"]
    paper_ref = refs["paper_ref"]
    markers = refs["markers"]
    marker_genes = refs["marker_genes"]

    tree_newick = refs["tree_5p"] if panel == "5poales" else refs["tree_4g"]
    ploidy_path = (INPUTS / f"ploidy_{panel}.tsv") if use_ploidy else None

    if export_dir is not None:
        result = load_standard_bundle(export_dir)
        occ_dir = export_dir
        skeleton = "external"
    else:
        if run_dir is None:
            raise ValueError("run_dir or export_dir is required")
        result = run_pancake_reconstruction(
            run_dir,
            panel=panel,
            skeleton=skeleton,
            tree_newick=tree_newick,
            ploidy_path=ploidy_path,
            coll_dir=coll_dir,
            min_block_columns=min_block_columns,
            clsb=clsb,
            spanning=spanning,
            outgroup_recovery=outgroup_recovery,
            block_atom_order=block_atom_order,
        )
        occ_dir = run_dir

    digest1 = _canonical_karyotype_digest(result, ("AGK12", "Panicoideae"), include_orientation=True)
    determinism_ok: bool | str = "unknown"
    if replicate_export_dir is not None:
        rep_res = load_standard_bundle(replicate_export_dir)
        determinism_ok = digest1 == _canonical_karyotype_digest(
            rep_res, ("AGK12", "Panicoideae"), include_orientation=True
        )
    elif check_determinism and export_dir is None and run_dir is not None:
        res2 = run_pancake_reconstruction(
            run_dir,
            panel=panel,
            skeleton=skeleton,
            tree_newick=tree_newick,
            ploidy_path=ploidy_path,
            coll_dir=coll_dir,
            min_block_columns=min_block_columns,
            clsb=clsb,
            spanning=spanning,
            outgroup_recovery=outgroup_recovery,
            block_atom_order=block_atom_order,
        )
        determinism_ok = digest1 == _canonical_karyotype_digest(
            res2, ("AGK12", "Panicoideae"), include_orientation=True
        )

    if out_dir is not None and export_dir is None and run_dir is not None:
        export_standard_bundle(
            result,
            run_dir,
            out_dir / "standard_export",
            root_node="Poales" if panel == "5poales" else "AGK12",
        )

    cert_ref = build_independent_certified_reference(markers, refs["tree_4g"])
    gene_occ, atom_rank = load_model_gene_occurrences(result, occ_dir)

    genes_by_marker: dict[str, list[dict[str, str]]] = defaultdict(list)
    for gr in marker_genes:
        genes_by_marker[str(gr["marker_id"])].append(gr)

    # Map markers at all 3 core ancestral nodes
    node_maps: dict[str, dict[str, Any]] = {}
    node_invs: dict[str, Any] = {}
    for nid in CORE_NODES:
        if nid not in result.nodes:
            continue
        node_invs[nid] = check_node_graph_invariants(
            result.nodes_result.nodes[nid], result.nodes[nid]
        )
        node_maps[nid] = _map_markers_at_node(
            result.nodes[nid], markers, genes_by_marker, gene_occ, atom_rank
        )

    agk_map = node_maps["AGK12"]
    pan_map = node_maps["Panicoideae"]
    bop_map = node_maps["BOP"]

    # ------------------------------------------------------------------
    # Gate 0: hard validity gates
    # ------------------------------------------------------------------
    g1_details = {}
    g1_ok = True
    for nid in CORE_NODES:
        inv = node_invs.get(nid)
        if inv is None:
            g1_ok = False
            g1_details[nid] = {"present": False, "pass": False}
            continue
        n_ok = (
            inv.n_car_block_duplicates == 0
            and (inv.n_state_view_block_mismatch in (0, "unknown"))
            and (inv.is_valid if inv.mode == "directed" else inv.n_car_block_duplicates == 0)
        )
        g1_ok = g1_ok and n_ok
        g1_details[nid] = {
            "present": True,
            "mode": inv.mode,
            "n_car_block_duplicates": inv.n_car_block_duplicates,
            "n_state_view_block_mismatch": inv.n_state_view_block_mismatch,
            "n_adjacency_conflicts": inv.n_adjacency_conflicts,
            "pass": n_ok,
        }

    leaf_chr_counts = {
        sp: len(result.nodes[sp].chromosomes) if sp in result.nodes else 0
        for sp in ALL_SPECIES
        if sp in result.nodes or sp in CORE_SPECIES
    }
    g2_ok = all(leaf_chr_counts.get(sp, 0) == exp for sp, exp in EXPECTED_LEAVES.items())

    n_markers_total = len(markers)
    anchor_cov_agk = len(agk_map["marker_dom_block"]) / max(1, n_markers_total)
    three_sub_cov = agk_map["n_3sub_mapped"] / max(1, n_markers_total)
    g3_min = (
        float(min_coverage_gate)
        if min_coverage_gate is not None
        else float(
            rubric["gate0"]["checks"]["G3_min_anchor_coverage"]["min_three_subfamily_marker_coverage"]
        )
    )
    g3_ok = three_sub_cov >= g3_min
    gate0_pass = bool(g1_ok and g2_ok and g3_ok)

    # ------------------------------------------------------------------
    # Dimension 1: Block Purity & Cross-Subfamily Ortholog Co-assignment (20)
    # ------------------------------------------------------------------
    blk_purity = compute_block_species_purity(
        agk_map["block_species_chr_votes"],
        species=DIPLOID_SPECIES,
        block_to_car=agk_map["block_to_car"],
    )
    n_eval_blks = int(blk_purity["n_blocks_evaluable"])
    n_clean_blks = n_eval_blks - int(blk_purity["n_blocks_any_species_lt80pct_chimeric"])
    clean_blk_rate = n_clean_blks / n_eval_blks if n_eval_blks > 0 else 0.0
    w_blk_purity = (
        float(blk_purity["weighted_block_purity"])
        if isinstance(blk_purity["weighted_block_purity"], float)
        else 0.0
    )
    s_d1_1 = 12.0 * coverage_factor(anchor_cov_agk, 0.80) * (
        0.7 * w_blk_purity + 0.3 * clean_blk_rate
    )
    orth_acc = agk_map["n_3sub_same_car"] / max(1, agk_map["n_3sub_mapped"])
    s_d1_2 = 8.0 * coverage_factor(three_sub_cov, 0.80) * orth_acc
    s_d1 = s_d1_1 + s_d1_2

    # ------------------------------------------------------------------
    # Dimension 2: Dual Consensus Ancestral Partition (25)
    # ------------------------------------------------------------------
    ref_agk12 = {str(m["marker_id"]): str(m["agk12_chr"]) for m in markers}
    ref_pan10 = {str(m["marker_id"]): str(m["panicoideae_chr"]) for m in markers}
    n_canon_markers = sum(1 for v in ref_agk12.values() if v not in UNASSIGNED_LABELS)

    agk_items = [
        (mid, bid, agk_map["block_to_car"][bid])
        for mid, bid in sorted(agk_map["marker_dom_block"].items())
    ]
    pan_items = [
        (mid, bid, pan_map["block_to_car"][bid])
        for mid, bid in sorted(pan_map["marker_dom_block"].items())
    ]
    agk_dual = compute_dual_reference_purity(
        agk_items,
        {
            "agk12": {k: v for k, v in ref_agk12.items() if v not in UNASSIGNED_LABELS},
            "certified_segments_agk12": cert_ref["components_by_node"]["AGK12"],
        },
    )
    pan_dual = compute_dual_reference_purity(
        pan_items,
        {
            "panicoideae": {k: v for k, v in ref_pan10.items() if v not in UNASSIGNED_LABELS},
            "certified_segments_pan": cert_ref["components_by_node"]["Panicoideae"],
        },
    )

    agk_eval = agk_dual["agk12"]
    agk_cov = agk_eval["n_items"] / max(1, n_canon_markers)
    agk_clust = agk_eval["car_clustering"]
    if agk_clust["status"] == "evaluated":
        s_d2_1 = (
            10.0
            * coverage_factor(agk_cov, 0.80)
            * (
                0.50 * max(0.0, float(agk_clust["ari"]))
                + 0.25 * float(agk_clust["homogeneity"])
                + 0.25 * float(agk_clust["completeness"])
            )
        )
    else:
        s_d2_1 = 0.0

    pan_eval = pan_dual["panicoideae"]
    pan_cov = pan_eval["n_items"] / max(1, n_canon_markers)
    pan_clust = pan_eval["car_clustering"]
    if pan_clust["status"] == "evaluated":
        s_d2_2 = (
            8.0
            * coverage_factor(pan_cov, 0.80)
            * (
                0.50 * max(0.0, float(pan_clust["ari"]))
                + 0.25 * float(pan_clust["homogeneity"])
                + 0.25 * float(pan_clust["completeness"])
            )
        )
    else:
        s_d2_2 = 0.0

    n_ff_agk, ff_agk_pairs, agk_car_protos = _count_major_proto_merges(
        agk_map["marker_dom_car"], ref_agk12
    )
    n_ff_pan, ff_pan_pairs, pan_car_protos = _count_major_proto_merges(
        pan_map["marker_dom_car"], ref_pan10
    )
    ff_cov_gate = 0.5 * (coverage_factor(agk_cov, 0.80) + coverage_factor(pan_cov, 0.80))
    s_d2_3 = (
        4.0
        * ff_cov_gate
        * (0.5 * math.exp(-0.75 * n_ff_agk) + 0.5 * math.exp(-0.75 * n_ff_pan))
    )

    cert_agk_eval = agk_dual["certified_segments_agk12"]
    cert_pan_eval = pan_dual["certified_segments_pan"]
    cert_agk_cov = cert_agk_eval["n_items"] / max(1, len(cert_ref["components_by_node"]["AGK12"]))
    cert_pan_cov = cert_pan_eval["n_items"] / max(
        1, len(cert_ref["components_by_node"]["Panicoideae"])
    )
    cert_agk_cl = cert_agk_eval["car_clustering"]
    cert_pan_cl = cert_pan_eval["car_clustering"]
    seg_agk_unit = (
        coverage_factor(cert_agk_cov, 0.75)
        * (0.60 * float(cert_agk_cl["v_measure"]) + 0.40 * float(cert_agk_cl["reference_cohesion"]))
        if cert_agk_cl["status"] == "evaluated"
        else 0.0
    )
    seg_pan_unit = (
        coverage_factor(cert_pan_cov, 0.75)
        * (0.60 * float(cert_pan_cl["v_measure"]) + 0.40 * float(cert_pan_cl["reference_cohesion"]))
        if cert_pan_cl["status"] == "evaluated"
        else 0.0
    )
    s_d2_4 = 3.0 * 0.5 * (seg_agk_unit + seg_pan_unit)
    s_d2 = s_d2_1 + s_d2_2 + s_d2_3 + s_d2_4

    # ------------------------------------------------------------------
    # Dimension 3: Resolution-Independent Directed Adjacency & Orientation (25)
    # ------------------------------------------------------------------
    leaf_chr_block_ori = extract_leaf_block_orientations(result, ALL_SPECIES)
    d3_nodes: dict[str, dict[str, Any]] = {}
    for nid, proto_ref in (("AGK12", ref_agk12), ("Panicoideae", ref_pan10), ("BOP", ref_agk12)):
        nmap = node_maps[nid]
        m_rel_ori = infer_marker_block_relative_orientations(
            nmap["marker_dom_block"],
            cert_ref["marker_species_orientations"],
            leaf_chr_block_ori,
        )
        d3_nodes[nid] = evaluate_marker_order_adjacencies_node(
            result,
            node_id=nid,
            genes_by_marker=genes_by_marker,
            gene_occ=gene_occ,
            gene_to_placed_block=nmap["gene_to_placed_block"],
            block_to_car=nmap["block_to_car"],
            marker_dom_block=nmap["marker_dom_block"],
            marker_rel_ori=m_rel_ori,
            atom_rank=atom_rank,
            certified_adjs=cert_ref["certified_by_node"][nid],
            marker_proto_label=proto_ref,
        )

    s_d3_1 = 12.0 * 0.5 * (d3_nodes["AGK12"]["d3_1_unit"] + d3_nodes["Panicoideae"]["d3_1_unit"])
    s_d3_2 = 5.0 * (
        d3_nodes["AGK12"]["d3_2_unit"]
        + d3_nodes["Panicoideae"]["d3_2_unit"]
        + d3_nodes["BOP"]["d3_2_unit"]
    ) / 3.0
    s_d3_3 = 8.0 * 0.5 * (d3_nodes["AGK12"]["d3_3_unit"] + d3_nodes["Panicoideae"]["d3_3_unit"])
    s_d3 = s_d3_1 + s_d3_2 + s_d3_3

    # ------------------------------------------------------------------
    # Dimension 4: Maize WGD / DCS & 9 Diploid NCF Landmarks (20)
    # ------------------------------------------------------------------
    branch_wgd = {f"{b.parent}->{b.child}": bool(b.has_wgd) for b in result.branches}
    branch_wgd_detail = {
        f"{b.parent}->{b.child}": str(getattr(b, "wgd_detail", "")) for b in result.branches
    }
    target_wgd_ok = bool(branch_wgd.get("Panicoideae->Zea_mays", False))
    non_wgd_branches = rubric["dimensions"]["D4_polyploidy_and_landmarks"]["items"][
        "D4_1_wgd_branch_detection"
    ]["non_wgd_branches"]
    fp_wgd = sum(1 for br in non_wgd_branches if branch_wgd.get(br, False))
    s_d4_1 = (3.0 if target_wgd_ok else 0.0) + max(0.0, 2.0 - 1.0 * fp_wgd)

    # D4.2: Maize WGD DCS fidelity (independent RBH 215-marker + leaf DCS)
    rbh_dcs_cov = pan_map["n_rbh_dcs_both"] / max(1, pan_map["n_rbh_dcs_total"])
    rbh_dcs_acc = pan_map["n_rbh_dcs_same_car"] / max(1, pan_map["n_rbh_dcs_both"])
    ncf_audit, maize_dcs_audit = _audit_diploid_ncfs_and_maize_dcs(
        result, paper_ref, agk_map["block_dom_agk"]
    )
    maize_leaf_cov_gate = coverage_factor(maize_dcs_audit["agk12_maize_coverage"], 0.75)
    s_d4_2 = 4.0 * coverage_factor(rbh_dcs_cov, 0.75) * rbh_dcs_acc + 3.0 * maize_leaf_cov_gate * (
        0.5 * maize_dcs_audit["agk12_dcs_2copy_rate"]
        + 0.5 * maize_dcs_audit["maize_revised_homoeolog_chr_purity"]
    )

    # D4.3: 9 Diploid NCF landmarks + evolutionary timing (8 pts)
    s_d4_3_leaf = 4.0 * (
        0.6 * ncf_audit["ncf_recovery_rate"] + 0.4 * ncf_audit["transition_recall"]
    )

    def _pair_in_same_car(car_protos: dict[str, set[str]], a: str, b: str) -> bool:
        return any(a in pset and b in pset for pset in car_protos.values())

    # For Panicoideae timing check, inspect AGK12 labels mapped onto Panicoideae CARs
    _, _, pan_agk12_car_protos = _count_major_proto_merges(pan_map["marker_dom_car"], ref_agk12)
    pan_ncf8_fused = _pair_in_same_car(pan_agk12_car_protos, "A3", "A10")
    pan_ncf9_fused = _pair_in_same_car(pan_agk12_car_protos, "A7", "A9")
    agk_ncf8_sep = not _pair_in_same_car(agk_car_protos, "A3", "A10")
    agk_ncf9_sep = not _pair_in_same_car(agk_car_protos, "A7", "A9")
    bd_false_in_anc = [
        f"{a}+{b}"
        for a, b in BD_NCF_PAIRS
        if _pair_in_same_car(agk_car_protos, a, b)
        or _pair_in_same_car(pan_agk12_car_protos, a, b)
    ]
    timing_raw = (
        (1.0 if pan_ncf8_fused else 0.0)
        + (1.0 if pan_ncf9_fused else 0.0)
        + (0.5 if agk_ncf8_sep else 0.0)
        + (0.5 if agk_ncf9_sep else 0.0)
        + 1.0 * (1.0 - len(bd_false_in_anc) / len(BD_NCF_PAIRS))
    )
    s_d4_3_timing = coverage_factor(agk_cov, 0.80) * timing_raw
    s_d4_3 = s_d4_3_leaf + s_d4_3_timing
    s_d4 = s_d4_1 + s_d4_2 + s_d4_3

    # ------------------------------------------------------------------
    # Dimension 5: Cohesion & Robustness (10)
    # ------------------------------------------------------------------
    min_share = float(
        rubric["dimensions"]["D5_cohesion_and_robustness"]["items"]["D5_1_cohesion_and_car_band"][
            "major_car_min_share"
        ]
    )

    def _major_share(nmap: dict[str, Any]) -> tuple[float, int]:
        cnts = Counter(nmap["marker_dom_car"].values())
        tot = sum(cnts.values())
        if tot == 0:
            return 0.0, 0
        maj = [c for c, v in cnts.items() if (v / tot) >= min_share]
        return sum(cnts[c] for c in maj) / tot, len(maj)

    agk_maj_share, agk_n_maj = _major_share(agk_map)
    pan_maj_share, pan_n_maj = _major_share(pan_map)
    agk_n_car = len(result.nodes["AGK12"].chromosomes)
    pan_n_car = len(result.nodes["Panicoideae"].chromosomes)
    bop_n_car = len(result.nodes["BOP"].chromosomes)
    mean_maj_share = 0.5 * (agk_maj_share + pan_maj_share)
    mean_band = 0.5 * (car_band_score(agk_n_car, 10, 14) + car_band_score(pan_n_car, 8, 12))
    s_d5_1 = 2.0 * mean_maj_share + 1.0 * mean_band

    d5_max = 3.0

    # D5.2: Outgroup (+Ananas) perturbation stability (3 pts)
    outgroup_ari: float | str = "unknown"
    s_d5_2 = 0.0
    if compare_5p_run_dir is not None or compare_5p_export_dir is not None:
        m5p = _extract_marker_car_map(
            compare_5p_run_dir,
            export_dir=compare_5p_export_dir,
            panel="5poales",
            skeleton=skeleton,
            tree_newick=refs["tree_5p"],
            ploidy_path=(INPUTS / "ploidy_5poales.tsv") if use_ploidy else None,
            coll_dir=coll_dir,
            min_block_columns=min_block_columns,
            clsb=clsb,
            spanning=spanning,
            outgroup_recovery=outgroup_recovery,
            block_atom_order=block_atom_order,
            markers=markers,
            genes_by_marker=genes_by_marker,
        )
        shared = sorted(set(agk_map["marker_dom_car"]) & set(m5p))
        if len(shared) >= 20:
            cl = compute_partition_clustering(
                [agk_map["marker_dom_car"][m] for m in shared],
                [m5p[m] for m in shared],
            )
            if cl["status"] == "evaluated":
                outgroup_ari = float(cl["ari"])
                s_d5_2 = 3.0 * max(0.0, outgroup_ari)
                d5_max += 3.0

    # D5.3: Leave-maize-out (3-diploid) stability (3 pts)
    lmo_ari: float | str = "unknown"
    s_d5_3 = 0.0
    if compare_3g_run_dir is not None or compare_3g_export_dir is not None:
        m3g = _extract_marker_car_map(
            compare_3g_run_dir,
            export_dir=compare_3g_export_dir,
            panel="3grass",
            skeleton=skeleton,
            tree_newick=refs["tree_3g"],
            ploidy_path=None,
            coll_dir=coll_dir,
            min_block_columns=min_block_columns,
            clsb=clsb,
            spanning=spanning,
            outgroup_recovery=outgroup_recovery,
            block_atom_order=block_atom_order,
            markers=markers,
            genes_by_marker=genes_by_marker,
        )
        shared = sorted(set(agk_map["marker_dom_car"]) & set(m3g))
        if len(shared) >= 20:
            cl = compute_partition_clustering(
                [agk_map["marker_dom_car"][m] for m in shared],
                [m3g[m] for m in shared],
            )
            if cl["status"] == "evaluated":
                lmo_ari = float(cl["ari"])
                s_d5_3 = 3.0 * max(0.0, lmo_ari)
                d5_max += 3.0

    # D5.4: Determinism (1 pt)
    s_d5_4 = 0.0
    if isinstance(determinism_ok, bool):
        s_d5_4 = 1.0 if determinism_ok else 0.0

    missing_components: list[str] = []
    if outgroup_ari == "unknown":
        missing_components.append("D5_2_outgroup_stability")
    if lmo_ari == "unknown":
        missing_components.append("D5_3_leave_maize_out_stability")
    if not isinstance(determinism_ok, bool):
        missing_components.append("D5_4_determinism")
    rubric_complete = len(missing_components) == 0

    _blk_sz = {
        str(m["msu_id"]): max(1, int(round(float(m.get("ref_columns") or len(m.get("atom_ids") or ()) or 1))))
        for m in result.msus
    }
    agk_n_car_nonsing = sum(
        1 for ch in result.nodes["AGK12"].chromosomes if sum(_blk_sz.get(str(b), 1) for b in ch.msu_order) >= 2
    )
    pan_n_car_nonsing = sum(
        1 for ch in result.nodes["Panicoideae"].chromosomes if sum(_blk_sz.get(str(b), 1) for b in ch.msu_order) >= 2
    )
    s_d5_1_nonsing = 2.0 * mean_maj_share + 1.0 * 0.5 * (
        car_band_score(agk_n_car_nonsing, 10, 14) + car_band_score(pan_n_car_nonsing, 8, 12)
    )

    s_d5 = s_d5_1 + s_d5_2 + s_d5_3 + s_d5_4

    # Strict fixed full denominator (Hard Rule #4: never shrink RI_max on unknown)
    d5_max = 10.0
    total_raw = s_d1 + s_d2 + s_d3 + s_d4 + s_d5
    max_evaluable = 100.0
    normalized_100 = 100.0 * total_raw / max_evaluable
    ri_100 = 100.0 * (total_raw - s_d1_1) / 88.0
    ri_100_nonsing = 100.0 * (total_raw - s_d1_1 - s_d5_1 + s_d5_1_nonsing) / 88.0
    d3_channel_split = split_d3_channels(
        s_d3_1,
        s_d3_2,
        s_d3_3,
        ri_total_raw=total_raw - s_d1_1,
        ri_max=88.0,
        d2_parsimony_pts=s_d2_4,
        d2_parsimony_max=3.0,
        d3_3_source="published_AGK12_and_Panicoideae (Murat 2010)",
    )
    if not gate0_pass:
        run_status = "INVALID"
        ranked_score: float | str = 0.0
    elif not rubric_complete:
        run_status = "INCOMPLETE"
        ranked_score = "INCOMPLETE"
    else:
        run_status = "VALID"
        ranked_score = round(ri_100, 2)

    report = {
        "rubric_version": rubric["rubric_version"],
        "tag": tag,
        "panel": panel,
        "skeleton": skeleton,
        "block_atom_order": block_atom_order if export_dir is None else "not_applicable",
        "use_ploidy": use_ploidy,
        "status": run_status,
        "rubric_complete": rubric_complete,
        "missing_components": missing_components,
        "gate0": {
            "pass": gate0_pass,
            "G1_graph_invariants": {"pass": g1_ok, "nodes": g1_details},
            "G2_extant_chromosomes": {
                "pass": g2_ok,
                "observed": leaf_chr_counts,
                "expected": EXPECTED_LEAVES,
            },
            "G3_min_anchor_coverage": {
                "pass": g3_ok,
                "three_subfamily_marker_coverage": round(three_sub_cov, 6),
                "min_required": g3_min,
                "passes_alt_65pct": three_sub_cov >= 0.65,
            },
        },
        "scores": {
            "RI_100": round(ri_100, 2),
            "RI_100_singleton_debiased": round(ri_100_nonsing, 2),
            "RI_100_independent_d3_only": d3_channel_split["RI_100_independent_d3_only"],
            "RI_100_strict_parsimony_free": d3_channel_split["RI_100_strict_parsimony_free"],
            "normalized_100": round(normalized_100, 2),
            "total_raw": round(total_raw, 2),
            "max_evaluable": round(max_evaluable, 2),
            "ranked_score": ranked_score,
            "D1_block_purity": {
                "score": round(s_d1, 2),
                "max": 20.0,
                "D1_1_diploid_block_purity_excluded_in_RI": round(s_d1_1, 2),
                "D1_2_cross_subfamily_coassignment": round(s_d1_2, 2),
            },
            "D2_ancestral_partition": {
                "score": round(s_d2, 2),
                "max": 25.0,
                "D2_1_agk12_partition": round(s_d2_1, 2),
                "D2_2_panicoideae_partition": round(s_d2_2, 2),
                "D2_3_false_fusion_safety": round(s_d2_3, 2),
                "D2_4_certified_segment_cohesion": round(s_d2_4, 2),
            },
            "D3_adjacency_and_orientation": {
                "score": round(s_d3, 2),
                "max": 25.0,
                "D3_1_certified_adjacency_f1": round(s_d3_1, 2),
                "D3_2_orientation_fidelity": round(s_d3_2, 2),
                "D3_3_edge_safety": round(s_d3_3, 2),
                "channel_split": d3_channel_split,
            },
            "D4_polyploidy_and_landmarks": {
                "score": round(s_d4, 2),
                "max": 20.0,
                "D4_1_wgd_branch_detection": round(s_d4_1, 2),
                "D4_2_maize_wgd_dcs_fidelity": round(s_d4_2, 2),
                "D4_3_diploid_ncf_landmarks": round(s_d4_3, 2),
                "D4_3a_leaf_ncf_topology": round(s_d4_3_leaf, 2),
                "D4_3b_ancestral_ncf_timing": round(s_d4_3_timing, 2),
            },
            "D5_cohesion_and_robustness": {
                "score": round(s_d5, 2),
                "max_evaluable": round(d5_max, 2),
                "D5_1_cohesion_and_car_band": round(s_d5_1, 2),
                "D5_2_outgroup_stability": round(s_d5_2, 2) if outgroup_ari != "unknown" else "unknown",
                "D5_3_leave_maize_out_stability": round(s_d5_3, 2) if lmo_ari != "unknown" else "unknown",
                "D5_4_determinism": round(s_d5_4, 2) if isinstance(determinism_ok, bool) else "unknown",
            },
        },
        "metrics": {
            "agk12_n_car": agk_n_car,
            "agk12_n_car_non_singleton": agk_n_car_nonsing,
            "bop_n_car": bop_n_car,
            "panicoideae_n_car": pan_n_car,
            "panicoideae_n_car_non_singleton": pan_n_car_nonsing,
            "poales_n_car": len(result.nodes["Poales"].chromosomes) if "Poales" in result.nodes else "not_applicable",
            "anchor_coverage_agk12": round(anchor_cov_agk, 6),
            "three_subfamily_coverage": round(three_sub_cov, 6),
            "three_subfamily_same_car_rate": round(orth_acc, 6),
            "diploid_block_purity": blk_purity,
            "agk12_partition": {
                "coverage": round(agk_cov, 6),
                "clustering": agk_clust,
                "n_false_fusions": n_ff_agk,
                "false_fusion_pairs": ff_agk_pairs,
            },
            "panicoideae_partition": {
                "coverage": round(pan_cov, 6),
                "clustering": pan_clust,
                "n_false_fusions": n_ff_pan,
                "false_fusion_pairs": ff_pan_pairs,
            },
            "adjacencies_marker_order": d3_nodes,
            "wgd_and_landmarks": {
                "target_wgd_branch_detected": target_wgd_ok,
                "target_wgd_detail": branch_wgd_detail.get("Panicoideae->Zea_mays", ""),
                "n_false_positive_wgd_branches": fp_wgd,
                "rbh_dcs_215_coverage": round(rbh_dcs_cov, 6),
                "rbh_dcs_215_same_car_rate": round(rbh_dcs_acc, 6),
                "maize_dcs_audit": maize_dcs_audit,
                "diploid_ncf_audit": ncf_audit,
                "ncf_timing": {
                    "panicoideae_ncf8_a3_a10_fused": pan_ncf8_fused,
                    "panicoideae_ncf9_a7_a9_fused": pan_ncf9_fused,
                    "agk12_a3_a10_separated": agk_ncf8_sep,
                    "agk12_a7_a9_separated": agk_ncf9_sep,
                    "bd_ncfs_falsely_fused_in_ancestors": bd_false_in_anc,
                },
            },
            "robustness": {
                "agk12_major_anchor_share": round(agk_maj_share, 6),
                "agk12_n_major_cars": agk_n_maj,
                "panicoideae_major_anchor_share": round(pan_maj_share, 6),
                "panicoideae_n_major_cars": pan_n_maj,
                "outgroup_5poales_ari": round(outgroup_ari, 6) if isinstance(outgroup_ari, float) else "unknown",
                "leave_maize_out_3grass_ari": round(lmo_ari, 6) if isinstance(lmo_ari, float) else "unknown",
                "determinism_pass": determinism_ok,
                "canonical_digest": digest1,
            },
        },
        "diagnostics_zero_weight": {
            "bare_agk12_n_car_vs_12": agk_n_car,
            "bare_bop_n_car_vs_12": bop_n_car,
            "bare_panicoideae_n_car_vs_10": pan_n_car,
            "poales_root_n_car": len(result.nodes["Poales"].chromosomes) if "Poales" in result.nodes else "not_applicable",
            "n_macroblocks_catalog": len(result.msus),
            "bd04_a9_short_arm_resolved": ncf_audit["bd04_a9_short_arm_resolved"],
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
    parser.add_argument("--replicate-export-dir", type=Path, default=None)
    parser.add_argument("--compare-5p-run-dir", type=Path, default=None)
    parser.add_argument("--compare-5p-export-dir", type=Path, default=None)
    parser.add_argument("--compare-3g-run-dir", type=Path, default=None)
    parser.add_argument("--compare-3g-export-dir", type=Path, default=None)
    parser.add_argument("--panel", choices=("4grass", "5poales"), default="4grass")
    parser.add_argument("--skeleton", choices=("contiguous", "msu"), default="contiguous")
    parser.add_argument("--coll-dir", type=Path, default=CACHE / "coll")
    parser.add_argument("--min-block-columns", type=int, default=120)
    parser.add_argument("--clsb", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--spanning", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--outgroup-recovery", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--ploidy", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--block-atom-order", choices=("medoid", "reference"), default="medoid")
    parser.add_argument("--check-determinism", action="store_true")
    parser.add_argument("--min-coverage-gate", type=float, default=None)
    parser.add_argument("--tag", default="grass_run")
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args(argv)

    rep = evaluate_grass_run(
        args.run_dir,
        tag=args.tag,
        panel=args.panel,
        skeleton=args.skeleton,
        coll_dir=args.coll_dir,
        min_block_columns=args.min_block_columns,
        clsb=args.clsb,
        spanning=args.spanning,
        outgroup_recovery=args.outgroup_recovery,
        use_ploidy=args.ploidy,
        block_atom_order=args.block_atom_order,
        compare_5p_run_dir=args.compare_5p_run_dir,
        compare_5p_export_dir=args.compare_5p_export_dir,
        compare_3g_run_dir=args.compare_3g_run_dir,
        compare_3g_export_dir=args.compare_3g_export_dir,
        export_dir=args.export_dir,
        replicate_export_dir=args.replicate_export_dir,
        check_determinism=args.check_determinism,
        min_coverage_gate=args.min_coverage_gate,
        out_dir=args.out_dir,
    )
    sc = rep["scores"]
    mt = rep["metrics"]
    print(
        f"[{rep['status']:7s}] {rep['tag']:32s} | RI_100={sc['RI_100']:6.2f} "
        f"(raw={sc['normalized_100']:6.2f}) | D1={sc['D1_block_purity']['score']:5.2f}/20 "
        f"D2={sc['D2_ancestral_partition']['score']:5.2f}/25 "
        f"D3={sc['D3_adjacency_and_orientation']['score']:5.2f}/25 "
        f"D4={sc['D4_polyploidy_and_landmarks']['score']:5.2f}/20 "
        f"D5={sc['D5_cohesion_and_robustness']['score']:4.2f}/{sc['D5_cohesion_and_robustness']['max_evaluable']:.0f} "
        f"| CAR={mt['agk12_n_car']}/{mt['panicoideae_n_car']} cov={mt['three_subfamily_coverage']:.1%} "
        f"AGK_ARI={mt['agk12_partition']['clustering']['ari']} PAN_ARI={mt['panicoideae_partition']['clustering']['ari']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
