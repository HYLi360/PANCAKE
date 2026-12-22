#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Pipeline-agnostic structural evaluator and five-dimension rubric scorer for
marsupial_deakin2013 (Deakin et al. 2013, PMC4222502, revised per subsequent
VGP/comparative marsupial literature).

Implements ``inputs/scoring_rubric.json`` (``marsupial_deakin2013_v1.0`` +
``common_comparison_v1`` ``RI_100``) supporting both direct PANCAKE runs
(``--run-dir``) and external-tool common bundles (``--export-dir`` with
``leaf_blocks.tsv``, ``ancestral_karyotype.json``, ``branch_wgd.tsv``, ``atoms.tsv``).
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
SHARED = Path(os.environ.get("SHARED_VERTEBRATES", str(_resolve_data_root() / "shared_vertebrates"))).expanduser()
CACHE = Path(os.environ.get("MARSUPIAL_CACHE", str(_resolve_data_root() / "marsupial_deakin2013"))).expanduser()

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

MARSUPIAL_SPECIES = (
    "Monodelphis_domestica",
    "Gracilinanus_agilis",
    "Dromiciops_gliroides",
    "Sarcophilus_harrisii",
    "Sminthopsis_crassicaudata",
    "Notamacropus_eugenii",
    "Trichosurus_vulpecula",
)
PAPER3_MARSUPIALS = (
    "Monodelphis_domestica",
    "Sarcophilus_harrisii",
    "Notamacropus_eugenii",
)
ALL_SPECIES = MARSUPIAL_SPECIES + (
    "Homo_sapiens",
    "Ornithorhynchus_anatinus",
    "Gallus_gallus",
)
SLOT_TO_SPECIES = {
    "Mdo": "Monodelphis_domestica",
    "Sha": "Sarcophilus_harrisii",
    "Meu": "Notamacropus_eugenii",
    "Gag": "Gracilinanus_agilis",
    "Dgl": "Dromiciops_gliroides",
    "Scr": "Sminthopsis_crassicaudata",
    "Tvu": "Trichosurus_vulpecula",
    "Hsa": "Homo_sapiens",
    "Oan": "Ornithorhynchus_anatinus",
    "Gga": "Gallus_gallus",
}
MARSUPIAL_CLADES = {
    "Ameridelphia": ("Mdo", "Gag"),
    "Microbiotheria": ("Dgl",),
    "Dasyuridae": ("Sha", "Scr"),
    "Diprotodontia": ("Meu", "Tvu"),
}
EXPECTED_MIN_CHRS = {
    "Monodelphis_domestica": 9,
    "Gracilinanus_agilis": 7,
    "Dromiciops_gliroides": 7,
    "Sarcophilus_harrisii": 7,
    "Sminthopsis_crassicaudata": 7,
    "Notamacropus_eugenii": 8,
    "Trichosurus_vulpecula": 10,
}
CORE_NODES_10G = (
    "Marsupialia",
    "Australidelphia",
    "Ameridelphia",
    "Eometatheria",
    "Dasyuridae",
    "Diprotodontia",
)
CORE_NODES_PAPER3 = ("Marsupialia", "Australidelphia")
UNASSIGNED_LABELS = frozenset(DEFAULT_UNASSIGNED_LABELS) | {"NA", "na"}

# 5 documented wallaby BAC-FISH vs VGP mMacEug1.pri_v2 discrepancies (fish_crosswalk_audit.json)
DISCORDANT_WALLABY_FISH_SYMBOLS = frozenset({"ANXA11", "DMRT1", "GAS2", "HNRNPM", "SYAP1"})

# 9 diagnostic ancestral joins / conserved chromosome checks across painting segments
DIAGNOSTIC_SEG_JOINS = (
    ("M1_C1_C2C3", "C1", "C2_C3"),
    ("M1_C2C3_C4C6", "C2_C3", "C4_C5_C6"),
    ("M2_C8C9_C7", "C8_C9", "C7"),
    ("M3_C10_C12", "C10", "C12"),
    ("M3_C12_C11C12", "C12", "C11_C12"),
    ("M4_C13C14_cohesion", "C13_C14", "C13_C14"),
    ("M5_C15C16_cohesion", "C15_C16", "C15_C16"),
    ("M6_C17_C18", "C17", "C18"),
    ("MX_C19_cohesion", "C19", "C19"),
)

# 5 derived fusions that must NOT be falsely merged in Marsupialia crown:
# 4 wallaby (Meu Chr1/3/6/7) + 1 possum (Tvu C10+C14 -> M3+M4)
DERIVED_FUSION_PAIRS_M = (
    ("M1", "M2"),  # Meu Chr1: C1 + C8/C9
    ("M1", "M5"),  # Meu Chr3: C2/C3 + C15/C16
    ("M3", "M6"),  # Meu Chr6: C10 + C18
    ("M2", "M6"),  # Meu Chr7: C7 + C17
    ("M3", "M4"),  # Tvu: C10 + C14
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


def car_band_score(n_car: int, lo: int = 6, hi: int = 10) -> float:
    if lo <= n_car <= hi:
        return 1.0
    if n_car > hi:
        return max(0.0, 1.0 - (n_car - hi) / 18.0)
    return max(0.0, 1.0 - (lo - n_car) / 4.0)


def load_reference_inputs() -> dict[str, Any]:
    rubric = json.loads((INPUTS / "scoring_rubric.json").read_text(encoding="utf-8"))
    paper_targets = json.loads((INPUTS / "paper_targets.json").read_text(encoding="utf-8"))
    markers = read_tsv(INPUTS / "independent_rbh_markers.tsv")
    marker_genes = read_tsv(INPUTS / "independent_rbh_genes.tsv")
    fish_rows = read_tsv(INPUTS / "paper_fish_genes.tsv")
    tree_10g = (INPUTS / "tree.nwk").read_text(encoding="utf-8").strip()
    tree_paper3 = (INPUTS / "tree_paper3.nwk").read_text(encoding="utf-8").strip()
    return {
        "rubric": rubric,
        "paper_targets": paper_targets,
        "markers": markers,
        "marker_genes": marker_genes,
        "fish_rows": fish_rows,
        "tree_10g": tree_10g,
        "tree_paper3": tree_paper3,
    }


def load_gene_symbol_maps(species_list: tuple[str, ...]) -> dict[str, dict[str, list[dict[str, str]]]]:
    by_sym: dict[str, dict[str, list[dict[str, str]]]] = {}
    for sp in species_list:
        smap: dict[str, list[dict[str, str]]] = defaultdict(list)
        p = SHARED / "gene_maps" / f"{sp}.tsv"
        if p.is_file():
            for row in read_tsv(p):
                sym = str(row.get("gene_symbol") or "").strip().upper()
                if sym:
                    smap[sym].append(row)
        by_sym[sp] = smap
    return by_sym


def build_independent_certified_reference(
    markers: list[dict[str, str]], tree_10g_newick: str
) -> dict[str, Any]:
    raw: dict[str, dict[str, list[tuple[int, str, str]]]] = defaultdict(lambda: defaultdict(list))
    marker_sp_ori: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    for m in markers:
        mid = str(m["marker_id"])
        for slot, sp in SLOT_TO_SPECIES.items():
            ch = str(m[f"{slot}_chr"])
            ori = str(m[f"{slot}_ori"])
            if ch in UNASSIGNED_LABELS or ori not in {"+", "-"}:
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
        tree_10g_newick,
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
    coll_dir: Path | None,
    min_block_columns: int,
    clsb: bool,
    spanning: bool,
    outgroup_recovery: bool,
    block_atom_order: str,
    refine_nodes: tuple[str, ...] = (),
) -> Any:
    if skeleton == "contiguous":
        cfg_kwargs: dict[str, Any] = {
            "min_block_columns": min_block_columns,
            "clsb_merge": clsb,
            "outgroup_recovery": outgroup_recovery,
            "block_atom_order": block_atom_order,
        }
        if refine_nodes:
            cfg_kwargs["refine_nodes"] = refine_nodes
        cfg = KaryotypeConfig(**cfg_kwargs)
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
    result: Any, run_dir: Path, out_dir: Path, root_node: str = "Marsupialia"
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
    root_node = str(payload.get("root_node") or "Marsupialia")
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
        bed_path = SHARED / "beds" / f"{sp}.bed"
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


def _map_markers_at_node(
    node: Any,
    markers: list[dict[str, str]],
    genes_by_marker: dict[str, list[dict[str, str]]],
    gene_occ: dict[tuple[str, str], list[dict]],
    active_marsupial_slots: tuple[str, ...],
) -> dict[str, Any]:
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
    n_core3_mapped = 0
    n_core3_same_car = 0
    n_4clade_mapped = 0
    n_4clade_same_car = 0

    for m in markers:
        mid = str(m["marker_id"])
        grows = genes_by_marker[mid]
        blk_votes: Counter[str] = Counter()
        slot_votes: dict[str, Counter[str]] = defaultdict(Counter)
        for gr in grows:
            for slot in active_marsupial_slots:
                gid = str(gr[f"{slot}_gene_id"])
                if gid in UNASSIGNED_LABELS:
                    continue
                sp = SLOT_TO_SPECIES[slot]
                bid = gene_to_placed_block(sp, gid)
                if bid != "unknown":
                    slot_votes[slot][bid] += 1
                    blk_votes[bid] += 1
                    block_species_chr_votes[bid][sp][str(gr[f"{slot}_chr"])] += 1

        core_blks = [_top_block_by_car(slot_votes[s]) for s in ("Mdo", "Sha", "Meu")]
        if all(b != "unknown" for b in core_blks):
            n_core3_mapped += 1
            if len({block_to_car[b] for b in core_blks}) == 1:
                n_core3_same_car += 1

        clade_cars = []
        for clade_name, cslots in MARSUPIAL_CLADES.items():
            c_votes: Counter[str] = Counter()
            for s in cslots:
                if s in active_marsupial_slots:
                    c_votes.update(slot_votes[s])
            cb = _top_block_by_car(c_votes)
            if cb != "unknown":
                clade_cars.append(block_to_car[cb])
        required_clades = 4 if len(active_marsupial_slots) >= 7 else 3
        if len(clade_cars) == required_clades:
            n_4clade_mapped += 1
            if len(set(clade_cars)) == 1:
                n_4clade_same_car += 1

        dom_b = _top_block_by_car(blk_votes)
        if dom_b != "unknown":
            marker_dom_block[mid] = dom_b
            marker_dom_car[mid] = block_to_car[dom_b]

    return {
        "block_to_car": block_to_car,
        "placed_blocks": placed_blocks,
        "gene_to_placed_block": gene_to_placed_block,
        "marker_dom_block": marker_dom_block,
        "marker_dom_car": marker_dom_car,
        "block_species_chr_votes": block_species_chr_votes,
        "n_core3_mapped": n_core3_mapped,
        "n_core3_same_car": n_core3_same_car,
        "n_4clade_mapped": n_4clade_mapped,
        "n_4clade_same_car": n_4clade_same_car,
    }


def _count_major_proto_merges(
    marker_dom_car: dict[str, str],
    marker_to_proto: dict[str, str],
    *,
    min_share: float = 0.25,
) -> tuple[int, list[str], dict[str, set[str]]]:
    proto_car_counts: dict[str, Counter[str]] = defaultdict(Counter)
    proto_totals: Counter[str] = Counter()
    for mid, cid in marker_dom_car.items():
        p = marker_to_proto.get(mid, "unknown")
        if p in UNASSIGNED_LABELS:
            continue
        proto_car_counts[p][cid] += 1
        proto_totals[p] += 1

    car_major_protos: dict[str, set[str]] = defaultdict(set)
    for p, cnts in proto_car_counts.items():
        tot = proto_totals[p]
        if tot == 0:
            continue
        dom_c = sorted(cnts.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
        car_major_protos[dom_c].add(p)
        for cid, c in cnts.items():
            if c / tot >= min_share and c >= 3:
                car_major_protos[cid].add(p)

    merged_pairs: set[tuple[str, str]] = set()
    for _cid, pset in car_major_protos.items():
        if len(pset) >= 2:
            for p1, p2 in itertools.combinations(sorted(pset), 2):
                merged_pairs.add((p1, p2))
    return len(merged_pairs), sorted(f"{a}+{b}" for a, b in merged_pairs), dict(car_major_protos)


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
            rank = int(gr.get("gene_rank") or gr.get("Mdo_order") or 0)
            for slot in active_slots:
                gid = str(gr[f"{slot}_gene_id"])
                if gid in UNASSIGNED_LABELS:
                    continue
                sp = SLOT_TO_SPECIES[slot]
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
                    sp_observations[sp].append((rank, position))
        if not observations:
            continue
        chosen_obs: list[tuple[int, float]] = []
        for pref_sp in (
            "Monodelphis_domestica",
            "Sarcophilus_harrisii",
            "Notamacropus_eugenii",
            "Dromiciops_gliroides",
            "Sminthopsis_crassicaudata",
            "Gracilinanus_agilis",
            "Trichosurus_vulpecula",
        ):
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
    rel_ok = 0
    rel_eval = 0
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

    n_model = len(model_signed) if is_directed else len(model_unsigned)
    n_chimeric = sum(
        1
        for pair in model_unsigned
        if len(pair) == 2
        and marker_proto_label.get(tuple(pair)[0], "unknown") not in UNASSIGNED_LABELS
        and marker_proto_label.get(tuple(pair)[1], "unknown") not in UNASSIGNED_LABELS
        and marker_proto_label[tuple(pair)[0]] != marker_proto_label[tuple(pair)[1]]
    )
    n_safety_eval = sum(
        1
        for pair in model_unsigned
        if len(pair) == 2
        and all(marker_proto_label.get(mid, "unknown") not in UNASSIGNED_LABELS for mid in pair)
    )
    safety_cov = n_safety_eval / max(1, len(model_unsigned))
    edge_safety = 1.0 - n_chimeric / max(1, n_safety_eval)
    d3_3_u = safety_cov * edge_safety if n_model > 0 else 0.0

    return {
        "node_id": node_id,
        "is_directed": is_directed,
        "d3_1_unit": d3_1_u,
        "d3_2_unit": d3_2_u,
        "d3_3_unit": d3_3_u,
        "n_cert_total": n_cert_total,
        "n_cert_mapped": n_cert_mapped,
        "cert_cov": round(cert_cov, 6),
        "n_model_edges": n_model,
        "signed_f1": adj_eval["signed_f1"],
        "unsigned_f1": adj_eval["unsigned_f1"],
        "end_to_end_signed_recall": round(e2e_s, 6),
        "end_to_end_unsigned_recall": round(e2e_u, 6),
        "relative_order_ok": rel_ok,
        "relative_order_eval": rel_eval,
        "relative_order_fidelity": round(rel_fid, 6),
        "relative_order_coverage": round(rel_cov, 6),
        "n_chimeric_cross_M": n_chimeric,
        "n_safety_evaluable": n_safety_eval,
        "edge_safety": round(edge_safety, 6),
        "ambiguous_tied_boundaries": ambiguous_tied_boundaries,
    }


def _evaluate_curated_fish(
    fish_rows: list[dict[str, str]],
    sym_maps: dict[str, dict[str, list[dict[str, str]]]],
    mars_map: dict[str, Any],
    active_marsupials: tuple[str, ...],
) -> dict[str, Any]:
    """Evaluate curated Deakin 2013 wet-lab FISH symbols on Marsupialia CARs,
    excluding documented wallaby VGP-discordant and opossum-discordant probes."""
    by_sym_unique: dict[str, dict[str, str]] = {}
    for r in fish_rows:
        sym = str(r["gene_symbol"]).strip().upper()
        if not sym or sym in by_sym_unique:
            continue
        by_sym_unique[sym] = r

    curated_rows = []
    n_excluded = 0
    mdo_sym_map = sym_maps.get("Monodelphis_domestica", {})
    for sym, r in sorted(by_sym_unique.items()):
        if sym in DISCORDANT_WALLABY_FISH_SYMBOLS:
            n_excluded += 1
            continue
        op_chr = str(r.get("opossum_monDom5_chr") or "unknown").strip()
        if op_chr not in UNASSIGNED_LABELS and sym in mdo_sym_map:
            mdo_chrs = {str(x["chr"]) for x in mdo_sym_map[sym]}
            if op_chr not in mdo_chrs:
                n_excluded += 1
                continue
        curated_rows.append((sym, r))

    seg_true = []
    seg_pred = []
    m_true = []
    m_pred = []
    n_matched_any = 0

    block_to_car = mars_map["block_to_car"]
    gene_to_placed = mars_map["gene_to_placed_block"]

    for sym, r in curated_rows:
        seg = str(r["conserved_segment"]).strip()
        anc_m = str(r["ancestral_chr"]).strip()
        car_votes: Counter[str] = Counter()
        for sp in active_marsupials:
            for rec in sym_maps.get(sp, {}).get(sym, ()):
                bid = gene_to_placed(sp, str(rec["gene_id"]))
                if bid != "unknown":
                    car_votes[block_to_car[bid]] += 1
        if not car_votes:
            continue
        n_matched_any += 1
        dom_c = sorted(car_votes.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
        if seg not in UNASSIGNED_LABELS:
            seg_true.append(seg)
            seg_pred.append(dom_c)
        if anc_m not in UNASSIGNED_LABELS:
            m_true.append(anc_m)
            m_pred.append(dom_c)

    n_curated = len(curated_rows)
    fish_cov = n_matched_any / max(1, n_curated)
    seg_cl = compute_partition_clustering(seg_true, seg_pred)
    m_cl = compute_partition_clustering(m_true, m_pred)

    return {
        "n_unique_fish_symbols": len(by_sym_unique),
        "n_excluded_discordant": n_excluded,
        "n_curated_fish_symbols": n_curated,
        "n_curated_mapped_in_marsupialia": n_matched_any,
        "fish_coverage": round(fish_cov, 6),
        "fish_segment_cohesion": seg_cl.get("reference_cohesion", 0.0) if seg_cl["status"] == "evaluated" else 0.0,
        "fish_segment_v_measure": seg_cl.get("v_measure", 0.0) if seg_cl["status"] == "evaluated" else 0.0,
        "fish_M_ari": m_cl.get("ari", 0.0) if m_cl["status"] == "evaluated" else 0.0,
        "fish_M_purity": m_cl.get("weighted_pred_purity", 0.0) if m_cl["status"] == "evaluated" else 0.0,
    }


def _evaluate_diagnostic_joins_and_polarity(
    mars_map: dict[str, Any],
    aust_map: dict[str, Any],
    markers: list[dict[str, str]],
    mars_car_protos: dict[str, set[str]],
) -> dict[str, Any]:
    ref_seg = {str(m["marker_id"]): str(m["conserved_seg"]) for m in markers}

    def _joins_for(nmap: dict[str, Any]) -> tuple[float, dict[str, Any]]:
        seg_car_votes: dict[str, Counter[str]] = defaultdict(Counter)
        for mid, cid in nmap["marker_dom_car"].items():
            s = ref_seg.get(mid, "unknown")
            if s not in UNASSIGNED_LABELS:
                seg_car_votes[s][cid] += 1
        seg_dom_car: dict[str, tuple[str, float]] = {}
        for s, cnts in seg_car_votes.items():
            tot = sum(cnts.values())
            dom_c, dom_n = sorted(cnts.items(), key=lambda kv: (-kv[1], kv[0]))[0]
            seg_dom_car[s] = (dom_c, dom_n / max(1, tot))

        scores = []
        details = {}
        for jid, s1, s2 in DIAGNOSTIC_SEG_JOINS:
            i1 = seg_dom_car.get(s1)
            i2 = seg_dom_car.get(s2)
            if not i1 or not i2:
                scores.append(0.0)
                details[jid] = {"pass": False, "score": 0.0}
                continue
            if s1 == s2:
                # Whole conserved segment cohesion (M4, M5, MX)
                sc = float(i1[1])
                scores.append(sc)
                details[jid] = {"pass": sc >= 0.80, "score": round(sc, 4), "car": i1[0]}
            else:
                same = i1[0] == i2[0]
                sc = 0.5 * (i1[1] + i2[1]) if same else 0.0
                scores.append(sc)
                details[jid] = {"pass": same, "score": round(sc, 4), "cars": [i1[0], i2[0]]}
        return sum(scores) / max(1, len(scores)), details

    mars_rate, mars_det = _joins_for(mars_map)
    aust_rate, aust_det = _joins_for(aust_map)

    # Derived fusion exclusion + MX sex-chromosome purity at Marsupialia
    false_derived = []
    for a, b in DERIVED_FUSION_PAIRS_M:
        if any(a in pset and b in pset for pset in mars_car_protos.values()):
            false_derived.append(f"{a}+{b}")
    excl_score = 1.0 - len(false_derived) / len(DERIVED_FUSION_PAIRS_M)

    mx_cars = [c for c, pset in mars_car_protos.items() if "MX" in pset]
    mx_pure = bool(mx_cars) and all(mars_car_protos[c] == {"MX"} for c in mx_cars)
    polarity_unit = 0.70 * excl_score + 0.30 * (1.0 if mx_pure else 0.0)

    return {
        "marsupialia_join_score": round(mars_rate, 6),
        "australidelphia_join_score": round(aust_rate, 6),
        "marsupialia_joins": mars_det,
        "australidelphia_joins": aust_det,
        "false_derived_fusions_in_marsupialia": false_derived,
        "mx_dedicated_pure_car": mx_pure,
        "polarity_unit": round(polarity_unit, 6),
    }


def _extract_marsupialia_marker_car_map(
    run_dir: Path | None,
    *,
    export_dir: Path | None,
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
    if "Marsupialia" not in res.nodes:
        return {}
    occ, _ = load_model_gene_occurrences(res, occ_dir)
    mapped = _map_markers_at_node(
        res.nodes["Marsupialia"], markers, genes_by_marker, occ, ("Mdo", "Sha", "Meu")
    )
    return mapped["marker_dom_car"]


def evaluate_marsupial_run(
    run_dir: Path | None,
    *,
    tag: str,
    panel: str = "10g",
    skeleton: str = "contiguous",
    coll_dir: Path | None = None,
    min_block_columns: int = 120,
    clsb: bool = True,
    spanning: bool = True,
    outgroup_recovery: bool = True,
    block_atom_order: str = "medoid",
    refine_nodes: tuple[str, ...] = (),
    compare_paper3_run_dir: Path | None = None,
    compare_paper3_export_dir: Path | None = None,
    export_dir: Path | None = None,
    replicate_export_dir: Path | None = None,
    check_determinism: bool = False,
    out_dir: Path | None = None,
) -> dict[str, Any]:
    refs = load_reference_inputs()
    rubric = refs["rubric"]
    markers = refs["markers"]
    marker_genes = refs["marker_genes"]
    fish_rows = refs["fish_rows"]

    tree_newick = refs["tree_paper3"] if panel == "paper3" else refs["tree_10g"]
    ploidy_path = INPUTS / "ploidy.tsv"
    active_marsupials = PAPER3_MARSUPIALS if panel == "paper3" else MARSUPIAL_SPECIES
    active_slots = ("Mdo", "Sha", "Meu") if panel == "paper3" else ("Mdo", "Sha", "Meu", "Gag", "Dgl", "Scr", "Tvu")
    core_nodes = CORE_NODES_PAPER3 if panel == "paper3" else CORE_NODES_10G

    if export_dir is not None:
        result = load_standard_bundle(export_dir)
        occ_dir = export_dir
        skeleton = "external"
    else:
        if run_dir is None:
            raise ValueError("run_dir or export_dir is required")
        result = run_pancake_reconstruction(
            run_dir,
            skeleton=skeleton,
            tree_newick=tree_newick,
            ploidy_path=ploidy_path,
            coll_dir=coll_dir,
            min_block_columns=min_block_columns,
            clsb=clsb,
            spanning=spanning,
            outgroup_recovery=outgroup_recovery,
            block_atom_order=block_atom_order,
            refine_nodes=refine_nodes,
        )
        occ_dir = run_dir

    digest1 = _canonical_karyotype_digest(
        result, ("Marsupialia", "Australidelphia"), include_orientation=True
    )
    determinism_ok: bool | str = "unknown"
    if replicate_export_dir is not None:
        rep_res = load_standard_bundle(replicate_export_dir)
        determinism_ok = digest1 == _canonical_karyotype_digest(
            rep_res, ("Marsupialia", "Australidelphia"), include_orientation=True
        )
    elif check_determinism and export_dir is None and run_dir is not None:
        res2 = run_pancake_reconstruction(
            run_dir,
            skeleton=skeleton,
            tree_newick=tree_newick,
            ploidy_path=ploidy_path,
            coll_dir=coll_dir,
            min_block_columns=min_block_columns,
            clsb=clsb,
            spanning=spanning,
            outgroup_recovery=outgroup_recovery,
            block_atom_order=block_atom_order,
            refine_nodes=refine_nodes,
        )
        determinism_ok = digest1 == _canonical_karyotype_digest(
            res2, ("Marsupialia", "Australidelphia"), include_orientation=True
        )

    if out_dir is not None and export_dir is None and run_dir is not None:
        export_standard_bundle(result, run_dir, out_dir / "standard_export", root_node="Marsupialia")

    cert_ref = build_independent_certified_reference(markers, refs["tree_10g"])
    gene_occ, atom_rank = load_model_gene_occurrences(result, occ_dir)
    sym_maps = load_gene_symbol_maps(active_marsupials)

    genes_by_marker: dict[str, list[dict[str, str]]] = defaultdict(list)
    for gr in marker_genes:
        genes_by_marker[str(gr["marker_id"])].append(gr)

    node_invs: dict[str, Any] = {}
    node_maps: dict[str, dict[str, Any]] = {}
    for nid in core_nodes:
        if nid not in result.nodes:
            continue
        node_invs[nid] = check_node_graph_invariants(
            result.nodes_result.nodes[nid], result.nodes[nid]
        )
        if nid in ("Marsupialia", "Australidelphia", "Dasyuridae"):
            node_maps[nid] = _map_markers_at_node(
                result.nodes[nid], markers, genes_by_marker, gene_occ, active_slots
            )

    mars_map = node_maps["Marsupialia"]
    aust_map = node_maps["Australidelphia"]

    # ------------------------------------------------------------------
    # Gate 0: hard validity gates
    # ------------------------------------------------------------------
    g1_details = {}
    g1_ok = True
    for nid in core_nodes:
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
        for sp in active_marsupials
    }
    g2_ok = all(leaf_chr_counts.get(sp, 0) >= EXPECTED_MIN_CHRS[sp] for sp in active_marsupials)

    n_markers_total = len(markers)
    anchor_cov_mars = len(mars_map["marker_dom_block"]) / max(1, n_markers_total)
    core3_cov = mars_map["n_core3_mapped"] / max(1, n_markers_total)
    g3_min = float(
        rubric["gate0"]["checks"]["G3_min_anchor_coverage"]["min_three_core_marker_coverage"]
    )
    g3_ok = core3_cov >= g3_min
    gate0_pass = bool(g1_ok and g2_ok and g3_ok)

    # ------------------------------------------------------------------
    # Dimension 1: Ingroup Marsupial Block Purity & 4-Clade Co-assignment (20)
    # ------------------------------------------------------------------
    blk_purity = compute_block_species_purity(
        mars_map["block_species_chr_votes"],
        species=active_marsupials,
        block_to_car=mars_map["block_to_car"],
    )
    n_eval_blks = int(blk_purity["n_blocks_evaluable"])
    n_clean_blks = n_eval_blks - int(blk_purity["n_blocks_any_species_lt80pct_chimeric"])
    clean_blk_rate = n_clean_blks / n_eval_blks if n_eval_blks > 0 else 0.0
    w_blk_purity = (
        float(blk_purity["weighted_block_purity"])
        if isinstance(blk_purity["weighted_block_purity"], float)
        else 0.0
    )
    s_d1_1 = 12.0 * coverage_factor(anchor_cov_mars, 0.80) * (
        0.7 * w_blk_purity + 0.3 * clean_blk_rate
    )
    four_clade_cov = mars_map["n_4clade_mapped"] / max(1, n_markers_total)
    four_clade_acc = mars_map["n_4clade_same_car"] / max(1, mars_map["n_4clade_mapped"])
    s_d1_2 = 8.0 * coverage_factor(four_clade_cov, 0.80) * four_clade_acc
    s_d1 = s_d1_1 + s_d1_2

    # ------------------------------------------------------------------
    # Dimension 2: Dual Consensus Ancestral Partition (25)
    # ------------------------------------------------------------------
    ref_m = {str(m["marker_id"]): str(m["anc_M"]) for m in markers}
    n_canon_m = sum(1 for v in ref_m.values() if v not in UNASSIGNED_LABELS)

    mars_items = [
        (mid, bid, mars_map["block_to_car"][bid])
        for mid, bid in sorted(mars_map["marker_dom_block"].items())
    ]
    aust_items = [
        (mid, bid, aust_map["block_to_car"][bid])
        for mid, bid in sorted(aust_map["marker_dom_block"].items())
    ]
    mars_dual = compute_dual_reference_purity(
        mars_items,
        {
            "anc_M": {k: v for k, v in ref_m.items() if v not in UNASSIGNED_LABELS},
            "certified_segments_mars": cert_ref["components_by_node"]["Marsupialia"],
        },
    )
    aust_dual = compute_dual_reference_purity(
        aust_items,
        {
            "anc_M": {k: v for k, v in ref_m.items() if v not in UNASSIGNED_LABELS},
            "certified_segments_aust": cert_ref["components_by_node"]["Australidelphia"],
        },
    )

    mars_eval = mars_dual["anc_M"]
    mars_cov = mars_eval["n_items"] / max(1, n_canon_m)
    mars_cl = mars_eval["car_clustering"]
    s_d2_1 = (
        11.0
        * coverage_factor(mars_cov, 0.80)
        * (
            0.50 * max(0.0, float(mars_cl["ari"]))
            + 0.25 * float(mars_cl["homogeneity"])
            + 0.25 * float(mars_cl["completeness"])
        )
        if mars_cl["status"] == "evaluated"
        else 0.0
    )

    aust_eval = aust_dual["anc_M"]
    aust_cov = aust_eval["n_items"] / max(1, n_canon_m)
    aust_cl = aust_eval["car_clustering"]
    s_d2_2 = (
        7.0
        * coverage_factor(aust_cov, 0.80)
        * (
            0.50 * max(0.0, float(aust_cl["ari"]))
            + 0.25 * float(aust_cl["homogeneity"])
            + 0.25 * float(aust_cl["completeness"])
        )
        if aust_cl["status"] == "evaluated"
        else 0.0
    )

    n_ff_mars, ff_mars_pairs, mars_car_protos = _count_major_proto_merges(
        mars_map["marker_dom_car"], ref_m
    )
    n_ff_aust, ff_aust_pairs, _ = _count_major_proto_merges(aust_map["marker_dom_car"], ref_m)
    ff_cov_gate = 0.5 * (coverage_factor(mars_cov, 0.80) + coverage_factor(aust_cov, 0.80))
    s_d2_3 = (
        4.0
        * ff_cov_gate
        * (0.5 * math.exp(-0.75 * n_ff_mars) + 0.5 * math.exp(-0.75 * n_ff_aust))
    )

    cm_eval = mars_dual["certified_segments_mars"]
    ca_eval = aust_dual["certified_segments_aust"]
    cm_cov = cm_eval["n_items"] / max(1, len(cert_ref["components_by_node"]["Marsupialia"]))
    ca_cov = ca_eval["n_items"] / max(1, len(cert_ref["components_by_node"]["Australidelphia"]))
    cm_cl = cm_eval["car_clustering"]
    ca_cl = ca_eval["car_clustering"]
    seg_m_u = (
        coverage_factor(cm_cov, 0.75)
        * (0.60 * float(cm_cl["v_measure"]) + 0.40 * float(cm_cl["reference_cohesion"]))
        if cm_cl["status"] == "evaluated"
        else 0.0
    )
    seg_a_u = (
        coverage_factor(ca_cov, 0.75)
        * (0.60 * float(ca_cl["v_measure"]) + 0.40 * float(ca_cl["reference_cohesion"]))
        if ca_cl["status"] == "evaluated"
        else 0.0
    )
    s_d2_4 = 3.0 * 0.5 * (seg_m_u + seg_a_u)
    s_d2 = s_d2_1 + s_d2_2 + s_d2_3 + s_d2_4

    # ------------------------------------------------------------------
    # Dimension 3: Resolution-Independent Directed Adjacency & Orientation (25)
    # ------------------------------------------------------------------
    leaf_chr_block_ori = extract_leaf_block_orientations(result, ALL_SPECIES)
    d3_target_nodes = (
        ("Marsupialia", "Australidelphia", "Dasyuridae")
        if "Dasyuridae" in node_maps
        else ("Marsupialia", "Australidelphia")
    )
    d3_nodes: dict[str, dict[str, Any]] = {}
    for nid in d3_target_nodes:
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
            marker_proto_label=ref_m,
            active_slots=active_slots,
        )

    s_d3_1 = 12.0 * 0.5 * (
        d3_nodes["Marsupialia"]["d3_1_unit"] + d3_nodes["Australidelphia"]["d3_1_unit"]
    )
    s_d3_2 = 5.0 * sum(d3_nodes[n]["d3_2_unit"] for n in d3_target_nodes) / len(d3_target_nodes)
    s_d3_3 = 8.0 * 0.5 * (
        d3_nodes["Marsupialia"]["d3_3_unit"] + d3_nodes["Australidelphia"]["d3_3_unit"]
    )
    s_d3 = s_d3_1 + s_d3_2 + s_d3_3

    # ------------------------------------------------------------------
    # Dimension 4: Zero-WGD, Wet-Lab FISH & Diagnostic Joins / Polarity (20)
    # ------------------------------------------------------------------
    mars_branch_nodes = set(core_nodes) | set(active_marsupials)
    fp_wgd = sum(
        1
        for b in result.branches
        if b.parent in mars_branch_nodes and b.child in mars_branch_nodes and bool(b.has_wgd)
    )
    s_d4_1 = 4.0 * max(0.0, 1.0 - 0.5 * fp_wgd)

    fish_eval = _evaluate_curated_fish(fish_rows, sym_maps, mars_map, active_marsupials)
    fcov = coverage_factor(fish_eval["fish_coverage"], 0.70)
    s_d4_2 = 4.0 * fcov * float(fish_eval["fish_segment_cohesion"]) + 4.0 * fcov * (
        0.5 * max(0.0, float(fish_eval["fish_M_ari"])) + 0.5 * float(fish_eval["fish_M_purity"])
    )

    joins_pol = _evaluate_diagnostic_joins_and_polarity(mars_map, aust_map, markers, mars_car_protos)
    s_d4_3_joins = 5.0 * 0.5 * (
        joins_pol["marsupialia_join_score"] + joins_pol["australidelphia_join_score"]
    )
    s_d4_3_pol = 3.0 * coverage_factor(mars_cov, 0.80) * joins_pol["polarity_unit"]
    s_d4_3 = s_d4_3_joins + s_d4_3_pol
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

    mars_maj, mars_n_maj = _major_share(mars_map)
    aust_maj, aust_n_maj = _major_share(aust_map)
    mars_n_car = len(result.nodes["Marsupialia"].chromosomes)
    aust_n_car = len(result.nodes["Australidelphia"].chromosomes)
    s_d5_1 = 2.5 * 0.5 * (mars_maj + aust_maj) + 1.5 * 0.5 * (
        car_band_score(mars_n_car, 6, 10) + car_band_score(aust_n_car, 6, 10)
    )
    d5_max = 4.0

    paper3_ari: float | str = "unknown"
    s_d5_2 = 0.0
    if compare_paper3_run_dir is not None or compare_paper3_export_dir is not None:
        mp3 = _extract_marsupialia_marker_car_map(
            compare_paper3_run_dir,
            export_dir=compare_paper3_export_dir,
            skeleton=skeleton,
            tree_newick=refs["tree_paper3"],
            ploidy_path=ploidy_path,
            coll_dir=coll_dir,
            min_block_columns=min_block_columns,
            clsb=clsb,
            spanning=spanning,
            outgroup_recovery=outgroup_recovery,
            block_atom_order=block_atom_order,
            markers=markers,
            genes_by_marker=genes_by_marker,
        )
        shared = sorted(set(mars_map["marker_dom_car"]) & set(mp3))
        if len(shared) >= 20:
            cl = compute_partition_clustering(
                [mars_map["marker_dom_car"][m] for m in shared],
                [mp3[m] for m in shared],
            )
            if cl["status"] == "evaluated":
                paper3_ari = float(cl["ari"])
                s_d5_2 = 4.0 * max(0.0, paper3_ari)
                d5_max += 4.0

    s_d5_3 = 0.0
    if isinstance(determinism_ok, bool):
        s_d5_3 = 2.0 if determinism_ok else 0.0

    missing_components: list[str] = []
    if paper3_ari == "unknown":
        missing_components.append("D5_2_taxon_sampling_stability")
    if not isinstance(determinism_ok, bool):
        missing_components.append("D5_3_determinism")
    rubric_complete = len(missing_components) == 0

    _blk_sz = {
        str(m["msu_id"]): max(1, int(round(float(m.get("ref_columns") or len(m.get("atom_ids") or ()) or 1))))
        for m in result.msus
    }
    mars_n_car_nonsing = sum(
        1 for ch in result.nodes["Marsupialia"].chromosomes if sum(_blk_sz.get(str(b), 1) for b in ch.msu_order) >= 2
    )
    aust_n_car_nonsing = sum(
        1 for ch in result.nodes["Australidelphia"].chromosomes if sum(_blk_sz.get(str(b), 1) for b in ch.msu_order) >= 2
    )
    s_d5_1_nonsing = 2.5 * 0.5 * (mars_maj + aust_maj) + 1.5 * 0.5 * (
        car_band_score(mars_n_car_nonsing, 6, 10) + car_band_score(aust_n_car_nonsing, 6, 10)
    )

    # Strict fixed full denominator (Hard Rule #4: never shrink RI_max on unknown)
    d5_max = 10.0
    s_d5 = s_d5_1 + s_d5_2 + s_d5_3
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
        d3_3_source="published_M1_M6_MX_curated_FISH (Deakin 2013)",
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
        "refine_nodes": list(refine_nodes),
        "status": run_status,
        "rubric_complete": rubric_complete,
        "missing_components": missing_components,
        "gate0": {
            "pass": gate0_pass,
            "G1_graph_invariants": {"pass": g1_ok, "nodes": g1_details},
            "G2_extant_chromosomes": {
                "pass": g2_ok,
                "observed": leaf_chr_counts,
                "expected_min": {sp: EXPECTED_MIN_CHRS[sp] for sp in active_marsupials},
            },
            "G3_min_anchor_coverage": {
                "pass": g3_ok,
                "three_core_marker_coverage": round(core3_cov, 6),
                "min_required": g3_min,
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
                "D1_1_ingroup_block_purity_excluded_in_RI": round(s_d1_1, 2),
                "D1_2_four_clade_coassignment": round(s_d1_2, 2),
            },
            "D2_ancestral_partition": {
                "score": round(s_d2, 2),
                "max": 25.0,
                "D2_1_marsupialia_partition": round(s_d2_1, 2),
                "D2_2_australidelphia_partition": round(s_d2_2, 2),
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
            "D4_fish_and_landmarks": {
                "score": round(s_d4, 2),
                "max": 20.0,
                "D4_1_zero_wgd_specificity": round(s_d4_1, 2),
                "D4_2_curated_wetlab_fish_concordance": round(s_d4_2, 2),
                "D4_3_diagnostic_joins_and_polarity": round(s_d4_3, 2),
                "D4_3a_diagnostic_joins": round(s_d4_3_joins, 2),
                "D4_3b_derived_polarity_and_MX": round(s_d4_3_pol, 2),
            },
            "D5_cohesion_and_robustness": {
                "score": round(s_d5, 2),
                "max_evaluable": round(d5_max, 2),
                "D5_1_cohesion_and_car_band": round(s_d5_1, 2),
                "D5_2_taxon_sampling_stability": round(s_d5_2, 2) if paper3_ari != "unknown" else "unknown",
                "D5_3_determinism": round(s_d5_3, 2) if isinstance(determinism_ok, bool) else "unknown",
            },
        },
        "metrics": {
            "marsupialia_n_car": mars_n_car,
            "marsupialia_n_car_non_singleton": mars_n_car_nonsing,
            "australidelphia_n_car": aust_n_car,
            "australidelphia_n_car_non_singleton": aust_n_car_nonsing,
            "dasyuridae_n_car": len(result.nodes["Dasyuridae"].chromosomes) if "Dasyuridae" in result.nodes else "not_applicable",
            "theria_n_car": len(result.nodes["Theria"].chromosomes) if "Theria" in result.nodes else "not_applicable",
            "anchor_coverage_marsupialia": round(anchor_cov_mars, 6),
            "core3_marker_coverage": round(core3_cov, 6),
            "four_clade_coverage": round(four_clade_cov, 6),
            "four_clade_same_car_rate": round(four_clade_acc, 6),
            "ingroup_block_purity": blk_purity,
            "marsupialia_partition": {
                "coverage": round(mars_cov, 6),
                "clustering": mars_cl,
                "n_false_fusions": n_ff_mars,
                "false_fusion_pairs": ff_mars_pairs,
            },
            "australidelphia_partition": {
                "coverage": round(aust_cov, 6),
                "clustering": aust_cl,
                "n_false_fusions": n_ff_aust,
                "false_fusion_pairs": ff_aust_pairs,
            },
            "adjacencies_marker_order": d3_nodes,
            "fish_and_landmarks": {
                "n_false_positive_wgd_branches": fp_wgd,
                "curated_fish": fish_eval,
                "diagnostic_joins_and_polarity": joins_pol,
            },
            "robustness": {
                "marsupialia_major_anchor_share": round(mars_maj, 6),
                "marsupialia_n_major_cars": mars_n_maj,
                "australidelphia_major_anchor_share": round(aust_maj, 6),
                "australidelphia_n_major_cars": aust_n_maj,
                "taxon_sampling_paper3_ari": round(paper3_ari, 6) if isinstance(paper3_ari, float) else "unknown",
                "determinism_pass": determinism_ok,
                "canonical_digest": digest1,
            },
        },
        "diagnostics_zero_weight": {
            "bare_marsupialia_n_car_vs_7": mars_n_car,
            "bare_australidelphia_n_car_vs_7": aust_n_car,
            "bare_dasyuridae_n_car_vs_7": len(result.nodes["Dasyuridae"].chromosomes) if "Dasyuridae" in result.nodes else "not_applicable",
            "theria_n_car_vs_19": len(result.nodes["Theria"].chromosomes) if "Theria" in result.nodes else "not_applicable",
            "mammalia_n_car": len(result.nodes["Mammalia"].chromosomes) if "Mammalia" in result.nodes else "not_applicable",
            "amniota_n_car": len(result.nodes["Amniota"].chromosomes) if "Amniota" in result.nodes else "not_applicable",
            "n_macroblocks_catalog": len(result.msus),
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
    parser.add_argument("--compare-paper3-run-dir", type=Path, default=None)
    parser.add_argument("--compare-paper3-export-dir", type=Path, default=None)
    parser.add_argument("--panel", choices=("10g", "paper3"), default="10g")
    parser.add_argument("--skeleton", choices=("contiguous", "msu"), default="contiguous")
    parser.add_argument("--coll-dir", type=Path, default=CACHE / "coll")
    parser.add_argument("--min-block-columns", type=int, default=120)
    parser.add_argument("--clsb", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--spanning", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--outgroup-recovery", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--block-atom-order", choices=("medoid", "reference"), default="medoid")
    parser.add_argument("--refine-nodes", nargs="*", default=[])
    parser.add_argument("--check-determinism", action="store_true")
    parser.add_argument("--tag", default="marsupial_run")
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args(argv)

    rep = evaluate_marsupial_run(
        args.run_dir,
        tag=args.tag,
        panel=args.panel,
        skeleton=args.skeleton,
        coll_dir=args.coll_dir,
        min_block_columns=args.min_block_columns,
        clsb=args.clsb,
        spanning=args.spanning,
        outgroup_recovery=args.outgroup_recovery,
        block_atom_order=args.block_atom_order,
        refine_nodes=tuple(args.refine_nodes),
        compare_paper3_run_dir=args.compare_paper3_run_dir,
        compare_paper3_export_dir=args.compare_paper3_export_dir,
        export_dir=args.export_dir,
        replicate_export_dir=args.replicate_export_dir,
        check_determinism=args.check_determinism,
        out_dir=args.out_dir,
    )
    sc = rep["scores"]
    mt = rep["metrics"]
    print(
        f"[{rep['status']:7s}] {rep['tag']:30s} | RI={sc['RI_100']:6.2f} raw={sc['normalized_100']:6.2f} "
        f"| D1={sc['D1_block_purity']['score']:5.2f} D2={sc['D2_ancestral_partition']['score']:5.2f} "
        f"D3={sc['D3_adjacency_and_orientation']['score']:5.2f} D4={sc['D4_fish_and_landmarks']['score']:5.2f} "
        f"D5={sc['D5_cohesion_and_robustness']['score']:4.2f}/{sc['D5_cohesion_and_robustness']['max_evaluable']:.0f} "
        f"| CAR={mt['marsupialia_n_car']}/{mt['australidelphia_n_car']} "
        f"ARI={mt['marsupialia_partition']['clustering']['ari']:.4f}/{mt['australidelphia_partition']['clustering']['ari']:.4f}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
