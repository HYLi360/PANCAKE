#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Pipeline-agnostic five-dimension scorer (`avian_damas2018_v1.0` + `RI_100`)
for Damas et al. (2018) Avian Ancestral Karyotypes.

Supports both native PANCAKE runs and the common 4-file bundle (`--export-dir`:
`leaf_blocks.tsv`, `ancestral_karyotype.json`, `branch_wgd.tsv`, `atoms.tsv`).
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
import warnings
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
STORAGE = _resolve_data_root()
CACHE = Path(os.environ.get("AVIAN_CACHE", str(STORAGE / "avian_damas2018")))
SHARED_CACHE = STORAGE / "shared_vertebrates"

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
    check_node_graph_invariants,
    compute_partition_clustering,
    extract_leaf_block_orientations,
    infer_marker_block_relative_orientations,
    load_model_gene_occurrences,
)
from pancake.sim.tree import TreeNode  # noqa: E402

DAMAS_MACRO = frozenset({"1", "2", "3", "4", "5", "6", "7", "8", "9", "Z"})
DAMAS_MICRO = frozenset({
    "4A", "10", "11", "12", "13", "14", "15", "17", "18", "19", "20",
    "21", "22", "23", "24", "26", "27", "28",
})
DAMAS_ULTRA_MICRO = frozenset({"21", "22", "23", "24", "26", "27", "28"})
DAMAS_28 = DAMAS_MACRO | DAMAS_MICRO
VGP_NEW_MICRO = frozenset({"16", "25", "29", "30", "31", "32", "33", "34", "35", "36", "37"})
VGP_CORE6_MICRO = frozenset({"25", "29", "30", "34", "35", "36"})

CHROM_BIRDS = (
    "Struthio_camelus",
    "Gallus_gallus",
    "Meleagris_gallopavo",
    "Anas_platyrhynchos",
    "Columba_livia",
    "Falco_peregrinus",
    "Melopsittacus_undulatus",
    "Ficedula_albicollis",
    "Taeniopygia_guttata",
)
SCAFFOLD_BIRDS = (
    "Charadrius_vociferus",
    "Aptenodytes_forsteri",
    "Egretta_garzetta",
    "Haliaeetus_leucocephalus",
    "Manacus_vitellinus",
    "Corvus_brachyrhynchos",
    "Geospiza_fortis",
)
ALL_SCAFFOLD_GENOMES = SCAFFOLD_BIRDS + ("Alligator_sinensis",)

CLADE_OF_BIRD = {
    "Struthio_camelus": "Palaeognathae",
    "Gallus_gallus": "Galloanserae",
    "Meleagris_gallopavo": "Galloanserae",
    "Anas_platyrhynchos": "Galloanserae",
    "Columba_livia": "Neoaves",
    "Falco_peregrinus": "Neoaves",
    "Melopsittacus_undulatus": "Neoaves",
    "Ficedula_albicollis": "Neoaves",
    "Taeniopygia_guttata": "Neoaves",
    "Charadrius_vociferus": "Neoaves",
    "Aptenodytes_forsteri": "Neoaves",
    "Egretta_garzetta": "Neoaves",
    "Haliaeetus_leucocephalus": "Neoaves",
    "Manacus_vitellinus": "Neoaves",
    "Corvus_brachyrhynchos": "Neoaves",
    "Geospiza_fortis": "Neoaves",
}

EXPECTED_MIN_CHROM_BIRDS = {
    "Struthio_camelus": 26,
    "Gallus_gallus": 26,
    "Meleagris_gallopavo": 26,
    "Anas_platyrhynchos": 26,
    "Columba_livia": 26,
    "Falco_peregrinus": 18,
    "Melopsittacus_undulatus": 20,
    "Ficedula_albicollis": 26,
    "Taeniopygia_guttata": 28,
}

PANEL_TREES = {
    "full": "tree.nwk",
    "chrom_only": "tree_chrom_only.nwk",
    "high_scaffold": "tree_high_scaffold.nwk",
    "damas70": "tree_damas70.nwk",
}

PRE_EUF_NODES = frozenset({
    "AVI", "NEO", "NEA", "TAG", "TAE", "TEL", "Galloanserae", "Galliformes", "Aequornithes",
})
POST_EUF_NODES = frozenset({"EUF", "PSI", "PAE", "PAR", "PPA", "ETF"})

CORE_NODES_BY_PANEL = {
    "full": ("AVI", "NEO", "NEA", "EUF", "PSI", "PAR"),
    "chrom_only": ("AVI", "NEO", "NEA", "EUF", "PSI", "PAR"),
    "high_scaffold": ("AVI", "NEO", "NEA", "TAE", "TEL"),
    "damas70": ("AVI", "NEO", "TAG", "TAE", "TEL"),
}

_REF_CACHE: dict[tuple[str, tuple[str, ...]], dict[str, Any]] = {}


def _clamp01(x: float) -> float:
    return max(0.0, min(1.0, float(x)))


def _scale_range(x: float, lo: float, hi: float) -> float:
    if hi <= lo:
        return 1.0 if x >= hi else 0.0
    return _clamp01((x - lo) / (hi - lo))


def _chr_sort_key(ch: str) -> tuple[int, int, str]:
    m = re.match(r"^(\d+)([A-Za-z]*)$", str(ch))
    if m:
        return (0, int(m.group(1)), m.group(2))
    return (1, 0, str(ch))


def avi_chr_for_tgu(tgu_chr: str, node_id: str = "AVI") -> str | None:
    if tgu_chr == "W":
        return None
    if tgu_chr == "1A":
        return "1" if node_id in PRE_EUF_NODES else "1A"
    return tgu_chr


def is_macro(avi_chr: str) -> bool:
    c = "1" if avi_chr == "1A" else avi_chr
    return c in DAMAS_MACRO


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def find_gene_map(sp: str) -> Path:
    for root in (CACHE, SHARED_CACHE):
        p = root / "gene_maps" / f"{sp}.tsv"
        if p.is_file():
            return p
    raise FileNotFoundError(f"Missing gene_maps/{sp}.tsv")


def _clean_symbol(sym: str) -> str | None:
    s = sym.strip().upper()
    if not s or s.startswith(("LOC", "GENE-", "XP_", "NP_", "XM_", "XR_", "ENS", "ORF")):
        return None
    if re.match(r"^C\d+H\d+ORF\d+$", s):
        return s
    if len(s) < 2:
        return None
    return s


def build_independent_ortholog_reference(panel: str) -> dict[str, Any]:
    tree_text = (INPUTS / PANEL_TREES[panel]).read_text(encoding="utf-8").strip()
    tree_root = TreeNode.from_newick(tree_text)
    panel_leaves = tuple(sorted(lf.name for lf in tree_root.iter_leaves()))
    cache_key = (panel, panel_leaves)
    if cache_key in _REF_CACHE:
        return _REF_CACHE[cache_key]

    avail_chrom_birds = tuple(s for s in CHROM_BIRDS if s in panel_leaves)
    sym_hits: dict[str, dict[str, list[dict[str, Any]]]] = {}
    gene_meta: dict[tuple[str, str], dict[str, Any]] = {}

    for sp in panel_leaves:
        rows = read_tsv(find_gene_map(sp))
        by_chr_rows: dict[str, list[dict[str, str]]] = defaultdict(list)
        for r in rows:
            by_chr_rows[str(r["chr"]).strip()].append(r)
        sh: dict[str, list[dict[str, Any]]] = defaultdict(list)
        for ch, crows in by_chr_rows.items():
            crows.sort(key=lambda x: (int(x["start"]), int(x["end"]), str(x["gene_id"])))
            for order, r in enumerate(crows, start=1):
                rec = {
                    "chr": ch,
                    "start": int(r["start"]),
                    "end": int(r["end"]),
                    "strand": str(r["strand"]).strip(),
                    "gene_id": str(r["gene_id"]).strip(),
                    "order": order,
                    "symbol": str(r["gene_symbol"]).strip(),
                }
                gene_meta[(sp, rec["gene_id"])] = rec
                csym = _clean_symbol(rec["symbol"])
                if csym is not None:
                    sh[csym].append(rec)
        sym_hits[sp] = sh

    tgu_syms = sym_hits["Taeniopygia_guttata"]
    orthologs: dict[str, dict[str, dict[str, Any]]] = {}
    for sym, trecs in tgu_syms.items():
        if len(trecs) != 1:
            continue
        trec = trecs[0]
        if trec["chr"] == "W":
            continue
        sp_map = {"Taeniopygia_guttata": trec}
        clades_hit = {"Neoaves"}
        n_chrom_birds = 1
        for sp in panel_leaves:
            if sp == "Taeniopygia_guttata":
                continue
            recs = sym_hits[sp].get(sym)
            if recs and len(recs) == 1:
                sp_map[sp] = recs[0]
                if sp in avail_chrom_birds:
                    n_chrom_birds += 1
                    clades_hit.add(CLADE_OF_BIRD[sp])
        min_cb = min(5, len(avail_chrom_birds))
        if n_chrom_birds >= min_cb and len(clades_hit) >= 2:
            orthologs[sym] = sp_map

    anchor_birds = [
        s
        for s in (
            "Struthio_camelus",
            "Gallus_gallus",
            "Anas_platyrhynchos",
            "Columba_livia",
            "Ficedula_albicollis",
        )
        if s in panel_leaves
    ]
    by_tgu_chr: dict[str, list[tuple[int, str]]] = defaultdict(list)
    for sym, smap in orthologs.items():
        trec = smap["Taeniopygia_guttata"]
        by_tgu_chr[trec["chr"]].append((trec["order"], sym))

    markers: list[dict[str, Any]] = []
    marker_idx = 0
    for tchr in sorted(by_tgu_chr, key=_chr_sort_key):
        seq = sorted(by_tgu_chr[tchr])
        if len(seq) < 3:
            continue
        runs: list[list[str]] = [[seq[0][1]]]
        for (_, prev_sym), (_, cur_sym) in zip(seq, seq[1:]):
            breaks = 0
            for ab in anchor_birds:
                r1 = orthologs[prev_sym].get(ab)
                r2 = orthologs[cur_sym].get(ab)
                if r1 and r2:
                    if r1["chr"] != r2["chr"] or abs(r2["order"] - r1["order"]) > 40:
                        breaks += 1
            if breaks >= 1 or len(runs[-1]) >= 25:
                runs.append([cur_sym])
            else:
                runs[-1].append(cur_sym)

        for run in runs:
            if len(run) < 3:
                continue
            marker_idx += 1
            mid = f"M{marker_idx:04d}"
            t_orders = [orthologs[s]["Taeniopygia_guttata"]["order"] for s in run]
            sp_locs: dict[str, dict[str, Any]] = {}
            for sp in panel_leaves:
                pts = []
                for idx_in_run, s in enumerate(run):
                    r = orthologs[s].get(sp)
                    if r is not None:
                        pts.append((idx_in_run, r["chr"], r["order"], r["start"], r["end"], r["gene_id"]))
                if len(pts) < max(2, math.ceil(0.5 * len(run))):
                    continue
                chr_cnt = Counter(p[1] for p in pts)
                dom_chr, dom_n = chr_cnt.most_common(1)[0]
                if dom_n / len(pts) < 0.7:
                    continue
                dom_pts = [p for p in pts if p[1] == dom_chr]
                inc = dec = 0
                for a, b in itertools.combinations(dom_pts, 2):
                    if a[0] < b[0]:
                        if b[2] > a[2]:
                            inc += 1
                        elif b[2] < a[2]:
                            dec += 1
                if inc == dec:
                    continue
                ori = "+" if inc > dec else "-"
                sp_locs[sp] = {
                    "chr": dom_chr,
                    "start": min(p[3] for p in dom_pts),
                    "end": max(p[4] for p in dom_pts),
                    "med_order": statistics.median(p[2] for p in dom_pts),
                    "ori": ori,
                    "n_genes": len(dom_pts),
                }
            if len(sp_locs) < 4:
                continue
            markers.append(
                {
                    "marker_id": mid,
                    "tgu_chr": tchr,
                    "tgu_med_order": statistics.median(t_orders),
                    "symbols": run,
                    "n_genes": len(run),
                    "sp_locs": sp_locs,
                }
            )

    sp_adjs: dict[str, set] = {}
    extant_unsigned_pairs: set[frozenset[str]] = set()
    for sp in panel_leaves:
        by_c: dict[str, list[tuple[float, str, str]]] = defaultdict(list)
        for m in markers:
            loc = m["sp_locs"].get(sp)
            if loc:
                by_c[loc["chr"]].append((loc["med_order"], m["marker_id"], loc["ori"]))
        adjs: set = set()
        for cseq in by_c.values():
            cseq.sort()
            for (_, m1, o1), (_, m2, o2) in zip(cseq, cseq[1:]):
                if m1 == m2:
                    continue
                e1 = (m1, "t" if o1 == "+" else "h")
                e2 = (m2, "h" if o2 == "+" else "t")
                adjs.add(canonical_directed_adjacency(e1, e2))
                extant_unsigned_pairs.add(frozenset((m1, m2)))
        sp_adjs[sp] = adjs

    all_leaves = set(panel_leaves)
    certified: dict[str, set] = {}
    for node in tree_root.traverse("preorder"):
        if node.is_leaf() or node.name == "Root":
            continue
        branch_sets = [{lf.name for lf in ch.iter_leaves()} for ch in node.children]
        node_leaves = set().union(*branch_sets)
        outside = all_leaves - node_leaves
        if outside:
            branch_sets.append(outside)
        adj_cnt: Counter = Counter()
        for b_leaves in branch_sets:
            b_adjs: set = set()
            for lf in b_leaves:
                b_adjs |= sp_adjs.get(lf, set())
            for adj in b_adjs:
                adj_cnt[adj] += 1
        raw_cert = {adj for adj, cnt in adj_cnt.items() if cnt >= 2}
        end_deg: Counter = Counter()
        for e1, e2 in raw_cert:
            end_deg[e1] += 1
            end_deg[e2] += 1
        certified[node.name] = {
            (e1, e2) for e1, e2 in raw_cert if end_deg[e1] == 1 and end_deg[e2] == 1
        }

    marker_sp_ori = {
        m["marker_id"]: [(sp, loc["chr"], loc["ori"]) for sp, loc in m["sp_locs"].items()]
        for m in markers
    }
    marker_sp_chrs = {
        m["marker_id"]: {sp: loc["chr"] for sp, loc in m["sp_locs"].items()}
        for m in markers
    }

    # Identify chromosomes fused in extant Falco_peregrinus and Melopsittacus_undulatus
    # purely from RefSeq 1:1 orthologs (zero leakage)
    extant_fused_pairs: dict[str, set[frozenset[str]]] = {}
    for sp in ("Falco_peregrinus", "Melopsittacus_undulatus"):
        if sp not in panel_leaves:
            continue
        chr_to_avi: dict[str, Counter[str]] = defaultdict(Counter)
        for smap in orthologs.values():
            rec = smap.get(sp)
            if not rec:
                continue
            ac = avi_chr_for_tgu(smap["Taeniopygia_guttata"]["chr"], "EUF")
            if ac and (ac in DAMAS_28 or ac == "1A"):
                chr_to_avi[rec["chr"]][ac] += 1
        pairs: set[frozenset[str]] = set()
        for cv in chr_to_avi.values():
            sig = [ac for ac, cnt in cv.items() if cnt >= 20]
            for a, b in itertools.combinations(sorted(sig), 2):
                pairs.add(frozenset((a, b)))
        extant_fused_pairs[sp] = pairs

    ref = {
        "panel": panel,
        "tree_text": tree_text,
        "tree_root": tree_root,
        "panel_leaves": panel_leaves,
        "avail_chrom_birds": avail_chrom_birds,
        "orthologs": orthologs,
        "gene_meta": gene_meta,
        "markers": markers,
        "marker_by_id": {m["marker_id"]: m for m in markers},
        "marker_sp_ori": marker_sp_ori,
        "marker_sp_chrs": marker_sp_chrs,
        "sp_adjs": sp_adjs,
        "extant_unsigned_pairs": extant_unsigned_pairs,
        "certified_adjs": certified,
        "extant_fused_pairs": extant_fused_pairs,
    }
    _REF_CACHE[cache_key] = ref
    return ref


def export_standard_bundle(result: Any, run_dir: Path, out_dir: Path, root_node: str = "AVI") -> None:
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


def load_standard_bundle(export_dir: Path) -> tuple[Any, dict[tuple[str, str], list[dict]], dict[str, dict[str, int]]]:
    anc_payload = json.loads((export_dir / "ancestral_karyotype.json").read_text(encoding="utf-8"))
    nodes_dict: dict[str, Any] = {}
    state_dict: dict[str, Any] = {}

    leaf_by_sp: dict[str, dict[str, list[Any]]] = defaultdict(lambda: defaultdict(list))
    with (export_dir / "leaf_blocks.tsv").open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sp = str(row["genome"]).strip()
            ch = str(row["chr_id"]).strip()
            blk = SimpleNamespace(
                msu_id=str(row["block_id"]).strip(),
                start=int(row["start_order"]),
                end=int(row["end_order"]),
                orientation=str(row.get("orientation") or "unknown").strip(),
                n_columns=int(row.get("n_columns") or 1),
                status="present",
            )
            leaf_by_sp[sp][ch].append(blk)

    for sp, ch_map in leaf_by_sp.items():
        chrs = []
        for ch_id in sorted(ch_map, key=_chr_sort_key):
            blks = sorted(ch_map[ch_id], key=lambda b: (b.start, b.end, b.msu_id))
            chrs.append(
                SimpleNamespace(
                    chr_id=ch_id,
                    blocks=tuple(blks),
                    msu_order=tuple(b.msu_id for b in blks),
                )
            )
        nodes_dict[sp] = SimpleNamespace(node_id=sp, kind="leaf", chromosomes=tuple(chrs))

    for nid, npayload in anc_payload["nodes"].items():
        mode = str(npayload.get("mode") or "directed")
        chrs = []
        oriented_chrs = []
        directed_adjs = set()
        for idx, car in enumerate(npayload["cars"], start=1):
            cid = str(car.get("car_id") or f"{nid}_C{idx:02d}")
            blks = [(str(b), str(o)) for b, o in car["blocks"]]
            chrs.append(
                SimpleNamespace(
                    chr_id=cid,
                    msu_order=tuple(b for b, _ in blks),
                    blocks=tuple(
                        SimpleNamespace(msu_id=b, orientation=o, n_columns=1, status="present")
                        for b, o in blks
                    ),
                )
            )
            if mode == "directed":
                oriented_chrs.append(tuple(blks))
                for (b1, o1), (b2, o2) in zip(blks, blks[1:]):
                    if o1 in {"+", "-"} and o2 in {"+", "-"}:
                        e1 = (b1, "t" if o1 == "+" else "h")
                        e2 = (b2, "h" if o2 == "+" else "t")
                        directed_adjs.add(canonical_directed_adjacency(e1, e2))
        nodes_dict[nid] = SimpleNamespace(node_id=nid, kind="internal", chromosomes=tuple(chrs))
        state_dict[nid] = SimpleNamespace(
            node_id=nid,
            oriented_chromosomes=tuple(oriented_chrs) if mode == "directed" else (),
            directed_adjacencies=frozenset(directed_adjs),
            adjacency_conflicts=(),
        )

    branches = []
    wgd_path = export_dir / "branch_wgd.tsv"
    if wgd_path.is_file():
        with wgd_path.open(encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                par, chd = str(row["branch"]).split("->", 1)
                branches.append(
                    SimpleNamespace(
                        parent=par.strip(),
                        child=chd.strip(),
                        has_wgd=bool(int(row.get("has_wgd") or 0)),
                        wgd_detail=str(row.get("detail") or ""),
                    )
                )

    msu_atoms: dict[str, list[str]] = defaultdict(list)
    msu_atom_ori: dict[str, dict[str, str]] = defaultdict(dict)
    seen_atom_in_blk: dict[str, set[str]] = defaultdict(set)

    with (export_dir / "atoms.tsv").open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            aid = str(row["atom_id"]).strip()
            bid = str(row["block_id"]).strip()
            if aid not in seen_atom_in_blk[bid]:
                seen_atom_in_blk[bid].add(aid)
                msu_atoms[bid].append(aid)
            msu_atom_ori[bid][aid] = str(row.get("atom_orientation") or "+").strip()

    msus = [
        {"msu_id": bid, "atom_ids": aids, "atom_orientations": msu_atom_ori[bid]}
        for bid, aids in msu_atoms.items()
    ]
    result = SimpleNamespace(
        nodes=nodes_dict,
        nodes_result=SimpleNamespace(nodes=state_dict),
        branches=tuple(branches),
        msus=msus,
    )
    gene_occ, atom_rank = load_model_gene_occurrences(result, export_dir)
    return result, gene_occ, atom_rank


def _result_digest(result: Any, core_nodes: tuple[str, ...]) -> str:
    payload = {}
    for nid in core_nodes:
        if nid not in result.nodes:
            continue
        state = result.nodes_result.nodes.get(nid) if getattr(result, "nodes_result", None) else None
        oriented = list(getattr(state, "oriented_chromosomes", ()) or ()) if state else []
        if oriented:
            norm = sorted(
                min(
                    [(str(b), str(o)) for b, o in seq],
                    [(str(b), "-" if o == "+" else ("+" if o == "-" else str(o))) for b, o in reversed(seq)],
                )
                for seq in oriented
            )
            payload[nid] = norm
        else:
            norm = sorted(
                min(list(ch.msu_order), list(reversed(ch.msu_order)))
                for ch in result.nodes[nid].chromosomes
            )
            payload[nid] = norm
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode("utf-8")).hexdigest()


def _reconstruct_pancake(
    run_dir: Path,
    *,
    panel: str,
    skeleton: str = "contiguous",
    coll_dir: Path | None = None,
    use_clsb: bool = True,
    use_spanning: bool = True,
    outgroup_recovery: bool = True,
    min_block_columns: int = 120,
    min_locus_columns: int | None = None,
    scaffold_mode: str = "auto",
    block_atom_order: str = "medoid",
) -> Any:
    tree_text = (INPUTS / PANEL_TREES[panel]).read_text(encoding="utf-8").strip()
    panel_leaves = sorted(lf.name for lf in TreeNode.from_newick(tree_text).iter_leaves())
    ploidy_path = INPUTS / "ploidy.tsv"

    if skeleton == "msu":
        return reconstruct_multigenome_karyotypes(
            run_dir,
            tree_newick=tree_text,
            ploidy_path=ploidy_path,
            panel_leaves=panel_leaves,
        )

    ml = min_locus_columns
    if ml is None:
        ml = 45 if min_block_columns >= 120 else max(10, min_block_columns // 3)
    min_est = min(15, max(6, ml // 2))
    if scaffold_mode == "explicit":
        scaff_genomes = tuple(g for g in ALL_SCAFFOLD_GENOMES if g in panel_leaves)
        scaff_auto = False
    elif scaffold_mode == "disabled":
        scaff_genomes = ()
        scaff_auto = False
    else:
        scaff_genomes = ()
        scaff_auto = True

    cfg = KaryotypeConfig(
        min_block_columns=min_block_columns,
        min_locus_columns=ml,
        min_established_locus_columns=min_est,
        clsb_merge=use_clsb,
        outgroup_recovery=outgroup_recovery,
        scaffold_genomes=scaff_genomes,
        scaffold_auto_detect=scaff_auto,
        block_atom_order=block_atom_order,
    )
    return reconstruct_contiguous_karyotypes(
        run_dir,
        tree_newick=tree_text,
        ploidy_path=ploidy_path,
        config=cfg,
        spanning_coll_dir=(coll_dir if use_spanning else None),
        panel_leaves=panel_leaves,
    )


def _node_gene_and_marker_maps(
    result: Any,
    node_id: str,
    ref: dict[str, Any],
    gene_occ: dict[tuple[str, str], list[dict[str, Any]]],
) -> dict[str, Any]:
    node = result.nodes[node_id]
    block_to_car = {str(b): str(ch.chr_id) for ch in node.chromosomes for b in ch.msu_order}
    node_blocks = set(block_to_car)
    avail_chrom = ref["avail_chrom_birds"]
    orthologs = ref["orthologs"]

    def gene_to_placed_block(sp: str, gid: str) -> str:
        placed = [str(o["block_id"]) for o in gene_occ.get((sp, gid), ()) if str(o["block_id"]) in node_blocks]
        if not placed:
            return "unknown"
        return Counter(placed).most_common(1)[0][0]

    # Map Taeniopygia_guttata orthologs to placed blocks & CARs
    sym_to_car: dict[str, str] = {}
    sym_to_block: dict[str, str] = {}
    for sym, smap in orthologs.items():
        trec = smap["Taeniopygia_guttata"]
        bid = gene_to_placed_block("Taeniopygia_guttata", trec["gene_id"])
        if bid != "unknown":
            sym_to_block[sym] = bid
            sym_to_car[sym] = block_to_car[bid]

    # Map markers to dominant block & CAR using available chrom birds
    marker_dom_block: dict[str, str] = {}
    marker_dom_car: dict[str, str] = {}
    for m in ref["markers"]:
        mid = m["marker_id"]
        b_votes: Counter[str] = Counter()
        c_votes: Counter[str] = Counter()
        for sym in m["symbols"]:
            smap = orthologs[sym]
            for sp in avail_chrom:
                rec = smap.get(sp)
                if not rec:
                    continue
                bid = gene_to_placed_block(sp, rec["gene_id"])
                if bid != "unknown":
                    b_votes[bid] += 1
                    c_votes[block_to_car[bid]] += 1
        if not c_votes:
            continue
        dom_c, dom_cn = c_votes.most_common(1)[0]
        if dom_cn / sum(c_votes.values()) >= 0.5:
            marker_dom_car[mid] = dom_c
        dom_b, dom_bn = b_votes.most_common(1)[0]
        if dom_bn / sum(b_votes.values()) >= 0.5:
            marker_dom_block[mid] = dom_b

    return {
        "block_to_car": block_to_car,
        "node_blocks": node_blocks,
        "gene_to_placed_block": gene_to_placed_block,
        "sym_to_block": sym_to_block,
        "sym_to_car": sym_to_car,
        "marker_dom_block": marker_dom_block,
        "marker_dom_car": marker_dom_car,
    }


def _evaluate_marker_order_d3_node(
    result: Any,
    *,
    node_id: str,
    ref: dict[str, Any],
    gene_occ: dict[tuple[str, str], list[dict[str, Any]]],
    nmap: dict[str, Any],
    marker_rel_ori: dict[str, str],
    atom_rank: dict[str, dict[str, int]],
) -> dict[str, Any]:
    node = result.nodes[node_id]
    state = result.nodes_result.nodes[node_id]
    oriented = list(getattr(state, "oriented_chromosomes", ()) or ())
    is_directed = bool(oriented)
    block_to_car = nmap["block_to_car"]
    gene_to_placed_block = nmap["gene_to_placed_block"]
    marker_dom_car = nmap["marker_dom_car"]
    marker_dom_block = nmap["marker_dom_block"]

    car_sequences: dict[str, list[tuple[str, str]]] = {}
    if is_directed:
        for idx, seq in enumerate(oriented, start=1):
            norm = [(str(b), str(o)) for b, o in seq]
            cid = block_to_car.get(norm[0][0], f"{node_id}_C{idx:05d}") if norm else f"{node_id}_C{idx:05d}"
            car_sequences[cid] = norm
    else:
        for idx, ch in enumerate(node.chromosomes, start=1):
            car_sequences[str(ch.chr_id)] = [(str(b), "unknown") for b in ch.msu_order]

    block_frames: dict[tuple[str, str], tuple[int, str, int]] = {}
    for cid, seq in car_sequences.items():
        for idx, (bid, ori) in enumerate(seq):
            block_frames[(cid, bid)] = (idx, ori, max(1, len(atom_rank.get(bid, {}))))

    atom_orientations = {
        str(rec["msu_id"]): {str(a): str(o) for a, o in (rec.get("atom_orientations") or {}).items()}
        for rec in result.msus
    }

    avail_chrom = ref["avail_chrom_birds"]
    pref_species = tuple(
        sp
        for sp in (
            "Taeniopygia_guttata",
            "Gallus_gallus",
            "Struthio_camelus",
            "Anas_platyrhynchos",
            "Columba_livia",
            "Ficedula_albicollis",
            "Meleagris_gallopavo",
            "Falco_peregrinus",
            "Melopsittacus_undulatus",
        )
        if sp in avail_chrom
    )
    orthologs = ref["orthologs"]
    positions_by_marker: dict[str, dict[str, Any]] = {}

    for m in ref["markers"]:
        mid = m["marker_id"]
        cid = marker_dom_car.get(mid)
        if cid is None:
            continue
        observations: list[tuple[int, float]] = []
        sp_obs: dict[str, list[tuple[int, float]]] = defaultdict(list)
        for rank_idx, sym in enumerate(m["symbols"]):
            smap = orthologs[sym]
            for sp in pref_species:
                rec_g = smap.get(sp)
                if rec_g is None:
                    continue
                gb = gene_to_placed_block(sp, rec_g["gene_id"])
                if gb == "unknown" or block_to_car.get(gb) != cid:
                    continue
                frame = block_frames.get((cid, gb))
                if frame is None:
                    continue
                block_idx, block_ori, n_atoms = frame
                for occ in gene_occ.get((sp, rec_g["gene_id"]), ()):
                    if str(occ["block_id"]) != gb:
                        continue
                    atom_pos = atom_rank.get(gb, {}).get(str(occ["atom_id"]))
                    if atom_pos is None:
                        continue
                    col_rank = occ.get("column_rank")
                    atom_n_cols = int(occ.get("atom_n_columns") or 0)
                    within_atom = (
                        (float(col_rank) + 0.5) / atom_n_cols
                        if isinstance(col_rank, int) and atom_n_cols > 0
                        else 0.5
                    )
                    atom_ori = atom_orientations.get(gb, {}).get(str(occ["atom_id"]), "+")
                    if atom_ori == "-":
                        within_atom = 1.0 - within_atom
                    within = (float(atom_pos) + within_atom) / n_atoms
                    if block_ori == "-":
                        within = 1.0 - within
                    pos = block_idx + within
                    observations.append((rank_idx, pos))
                    sp_obs[sp].append((rank_idx, pos))
        if not observations:
            continue

        chosen_obs: list[tuple[int, float]] = []
        chosen_sp = "Taeniopygia_guttata"
        for sp in pref_species:
            uniq = sorted(set(sp_obs.get(sp, ())))
            if len(uniq) >= 2:
                chosen_obs = uniq
                chosen_sp = sp
                break
        direction_votes: Counter[str] = Counter()
        for (r1, p1), (r2, p2) in zip(chosen_obs, chosen_obs[1:]):
            if r1 == r2 or p1 == p2:
                continue
            direction_votes["+" if (r2 - r1) * (p2 - p1) > 0 else "-"] += 1

        ori = "unknown"
        if is_directed:
            if direction_votes:
                top_o, top_n = direction_votes.most_common(1)[0]
                if top_n > sum(direction_votes.values()) / 2:
                    # Flip if chosen_sp has '-' orientation relative to Taeniopygia_guttata '+'
                    sp_loc_ori = m["sp_locs"].get(chosen_sp, {}).get("ori", "+")
                    ori = top_o if sp_loc_ori == "+" else ("-" if top_o == "+" else "+")
            if ori == "unknown":
                bid = marker_dom_block.get(mid)
                if bid is not None:
                    frame = block_frames.get((cid, bid))
                    rel = marker_rel_ori.get(mid)
                    if frame is not None and frame[1] in {"+", "-"} and rel in {"+", "-"}:
                        ori = "+" if frame[1] == rel else "-"

        positions_by_marker[mid] = {
            "car_id": cid,
            "pos": statistics.median(p for _, p in observations),
            "ori": ori,
        }

    # Build consecutive marker-order adjacencies along each CAR
    by_car: dict[str, list[tuple[float, str, str]]] = defaultdict(list)
    for mid, info in positions_by_marker.items():
        by_car[info["car_id"]].append((info["pos"], mid, info["ori"]))

    model_signed: set = set()
    model_unsigned: set[frozenset[str]] = set()
    tied_boundaries = 0
    for cseq in by_car.values():
        cseq.sort(key=lambda x: (x[0], x[1]))
        for (p1, m1, o1), (p2, m2, o2) in zip(cseq, cseq[1:]):
            if m1 == m2:
                continue
            if p1 == p2:
                tied_boundaries += 1
            model_unsigned.add(frozenset((m1, m2)))
            if is_directed and o1 in {"+", "-"} and o2 in {"+", "-"}:
                e1 = (m1, "t" if o1 == "+" else "h")
                e2 = (m2, "h" if o2 == "+" else "t")
                model_signed.add(canonical_directed_adjacency(e1, e2))

    cert_adjs = ref["certified_adjs"].get(node_id, set())
    mapped_cert = {
        (e1, e2)
        for e1, e2 in cert_adjs
        if e1[0] in positions_by_marker and e2[0] in positions_by_marker
    }
    mapped_cert_unsigned = {frozenset((e1[0], e2[0])) for e1, e2 in mapped_cert}

    cert_cov = len(mapped_cert) / len(cert_adjs) if cert_adjs else 0.0
    signed_tp = len(mapped_cert & model_signed) if is_directed else 0
    unsigned_tp = len(mapped_cert_unsigned & model_unsigned)

    signed_prec = signed_tp / len(model_signed) if model_signed else 0.0
    signed_rec = signed_tp / len(mapped_cert) if mapped_cert else 0.0
    signed_f1 = (
        2.0 * signed_prec * signed_rec / (signed_prec + signed_rec)
        if (signed_prec + signed_rec) > 0
        else 0.0
    )

    unsigned_prec = unsigned_tp / len(model_unsigned) if model_unsigned else 0.0
    unsigned_rec = unsigned_tp / len(mapped_cert_unsigned) if mapped_cert_unsigned else 0.0
    unsigned_f1 = (
        2.0 * unsigned_prec * unsigned_rec / (unsigned_prec + unsigned_rec)
        if (unsigned_prec + unsigned_rec) > 0
        else 0.0
    )

    # End-to-end signed & unsigned recall (allowing intervening non-cert markers on same CAR)
    e2e_unsigned = 0
    e2e_signed = 0
    rel_ok = 0
    rel_eval = 0
    for (m1, end1), (m2, end2) in mapped_cert:
        i1 = positions_by_marker[m1]
        i2 = positions_by_marker[m2]
        if i1["car_id"] != i2["car_id"]:
            continue
        e2e_unsigned += 1
        if is_directed and i1["ori"] in {"+", "-"} and i2["ori"] in {"+", "-"}:
            rel_eval += 1
            p1, p2 = i1["pos"], i2["pos"]
            # Check orientation consistency with marker ordering on CAR
            o1, o2 = i1["ori"], i2["ori"]
            # Forward direction: m1(end1) ~ m2(end2) means if o1 puts end1 at right ('+':'t', '-':'h')
            # and o2 puts end2 at left ('+':'h', '-':'t'), then p1 <= p2; or reverse: p1 >= p2.
            r1 = (o1 == "+" and end1 == "t") or (o1 == "-" and end1 == "h")
            l2 = (o2 == "+" and end2 == "h") or (o2 == "-" and end2 == "t")
            l1 = (o1 == "+" and end1 == "h") or (o1 == "-" and end1 == "t")
            r2 = (o2 == "+" and end2 == "t") or (o2 == "-" and end2 == "h")
            if (r1 and l2 and p1 <= p2) or (l1 and r2 and p1 >= p2):
                e2e_signed += 1
                rel_ok += 1

    e2e_signed_rec = e2e_signed / len(mapped_cert) if mapped_cert else 0.0
    e2e_unsigned_rec = e2e_unsigned / len(mapped_cert) if mapped_cert else 0.0
    rel_ori_fid = rel_ok / rel_eval if rel_eval > 0 else 0.0

    # Edge safety: model marker-order edges corroborated in >=1 extant species or same ancestral chr
    extant_pairs = ref["extant_unsigned_pairs"]
    marker_by_id = ref["marker_by_id"]
    n_uncorroborated = 0
    n_safety_eval = 0
    for pair in model_unsigned:
        m1, m2 = tuple(pair)
        n_safety_eval += 1
        if pair in extant_pairs:
            continue
        c1 = avi_chr_for_tgu(marker_by_id[m1]["tgu_chr"], node_id)
        c2 = avi_chr_for_tgu(marker_by_id[m2]["tgu_chr"], node_id)
        if c1 != c2:
            n_uncorroborated += 1
    edge_safety = 1.0 - (n_uncorroborated / n_safety_eval) if n_safety_eval > 0 else 0.0

    cov_scale = min(1.0, cert_cov / 0.70) if cert_adjs else 0.0
    if is_directed:
        d3_1_unit = (0.70 * signed_f1 + 0.30 * e2e_signed_rec) * cov_scale
        d3_2_unit = rel_ori_fid * cov_scale
    else:
        d3_1_unit = 0.45 * (0.70 * unsigned_f1 + 0.30 * e2e_unsigned_rec) * cov_scale
        d3_2_unit = 0.0
    d3_3_unit = edge_safety

    return {
        "node_id": node_id,
        "is_directed": is_directed,
        "d3_1_unit": round(d3_1_unit, 6),
        "d3_2_unit": round(d3_2_unit, 6),
        "d3_3_unit": round(d3_3_unit, 6),
        "n_cert_total": len(cert_adjs),
        "n_cert_mapped": len(mapped_cert),
        "cert_cov": round(cert_cov, 6),
        "n_model_edges": len(model_signed) if is_directed else len(model_unsigned),
        "signed_f1": round(signed_f1, 6) if is_directed else "unknown",
        "unsigned_f1": round(unsigned_f1, 6),
        "end_to_end_signed_recall": round(e2e_signed_rec, 6) if is_directed else "unknown",
        "end_to_end_unsigned_recall": round(e2e_unsigned_rec, 6),
        "relative_order_fidelity": round(rel_ori_fid, 6) if is_directed else "unknown",
        "n_uncorroborated_edges": n_uncorroborated,
        "n_safety_evaluable": n_safety_eval,
        "edge_safety": round(edge_safety, 6),
        "ambiguous_tied_boundaries": tied_boundaries,
    }


def evaluate_avian_run(
    run_dir: Path | None,
    *,
    tag: str,
    panel: str = "full",
    skeleton: str = "contiguous",
    coll_dir: Path | None = None,
    use_clsb: bool = True,
    use_spanning: bool = True,
    outgroup_recovery: bool = True,
    min_block_columns: int = 120,
    min_locus_columns: int | None = None,
    scaffold_mode: str = "auto",
    block_atom_order: str = "medoid",
    export_dir: Path | None = None,
    compare_chrom_run_dir: Path | None = None,
    compare_chrom_export_dir: Path | None = None,
    replicate_export_dir: Path | None = None,
    check_determinism: bool = False,
    write_export: bool = False,
    out_dir: Path | None = None,
) -> dict[str, Any]:
    ref = build_independent_ortholog_reference(panel)
    core_nodes = CORE_NODES_BY_PANEL[panel]
    avail_chrom = ref["avail_chrom_birds"]
    orthologs = ref["orthologs"]

    if export_dir is not None:
        result, gene_occ, atom_rank = load_standard_bundle(export_dir)
        skel_label = "external_bundle"
        atom_ord_label = "not_applicable"
    else:
        assert run_dir is not None
        result = _reconstruct_pancake(
            run_dir,
            panel=panel,
            skeleton=skeleton,
            coll_dir=coll_dir,
            use_clsb=use_clsb,
            use_spanning=use_spanning,
            outgroup_recovery=outgroup_recovery,
            min_block_columns=min_block_columns,
            min_locus_columns=min_locus_columns,
            scaffold_mode=scaffold_mode,
            block_atom_order=block_atom_order,
        )
        gene_occ, atom_rank = load_model_gene_occurrences(result, run_dir)
        skel_label = skeleton
        atom_ord_label = block_atom_order
        if write_export and out_dir is not None:
            export_standard_bundle(result, run_dir, out_dir / "standard_export", root_node="AVI")

    # Precompute per-node maps for all evaluated internal nodes
    eval_nodes = tuple(
        nid
        for nid in (
            "AVI", "NEO", "Galloanserae", "Galliformes", "NEA", "TAG", "TAE", "TEL",
            "EUF", "PSI", "PAE", "PAR", "PPA", "ETF",
        )
        if nid in result.nodes
    )
    node_maps = {nid: _node_gene_and_marker_maps(result, nid, ref, gene_occ) for nid in eval_nodes}

    # --- Gate 0 ---
    g1_nodes: dict[str, dict[str, Any]] = {}
    g1_pass = True
    for nid in core_nodes:
        if nid not in result.nodes:
            g1_nodes[nid] = {"present": False, "pass": False}
            g1_pass = False
            continue
        state = result.nodes_result.nodes.get(nid) if getattr(result, "nodes_result", None) else None
        inv = check_node_graph_invariants(state, result.nodes[nid]).to_dict() if state else {
            "mode": "undirected",
            "n_car_block_duplicates": 0,
            "n_state_view_block_mismatch": 0,
            "n_adjacency_conflicts": 0,
        }
        mode = str(inv.get("mode") or ("directed" if getattr(state, "oriented_chromosomes", ()) else "undirected"))
        n_dup = int(inv.get("n_car_block_duplicates", 0))
        n_mis = int(inv.get("n_state_view_block_mismatch", 0))
        ok = (mode == "directed") and (n_dup == 0) and (n_mis == 0)
        g1_nodes[nid] = {
            "present": True,
            "mode": mode,
            "n_car_block_duplicates": n_dup,
            "n_state_view_block_mismatch": n_mis,
            "n_adjacency_conflicts": int(inv.get("n_adjacency_conflicts", 0)),
            "pass": ok,
        }
        if not ok:
            g1_pass = False

    g2_obs: dict[str, int] = {}
    g2_exp: dict[str, int] = {}
    g2_pass = True
    for sp in avail_chrom:
        exp_min = EXPECTED_MIN_CHROM_BIRDS[sp]
        g2_exp[sp] = exp_min
        obs_ch = len(result.nodes[sp].chromosomes) if sp in result.nodes else 0
        g2_obs[sp] = obs_ch
        if obs_ch < exp_min:
            g2_pass = False

    avi_map = node_maps["AVI"]
    avi_orth_cov = len(avi_map["sym_to_car"]) / len(orthologs) if orthologs else 0.0
    g3_pass = avi_orth_cov >= 0.50
    gate0_pass = g1_pass and g2_pass and g3_pass

    # --- D1: Block Purity (12, excluded in RI_100) + 3-Clade Ortholog Co-assignment (8) ---
    block_sp_chr: dict[str, dict[str, Counter[str]]] = defaultdict(lambda: defaultdict(Counter))
    cross_same = cross_tot = 0
    cross_total_pairs = 0
    for sym, smap in orthologs.items():
        clade_all: dict[str, list[str]] = defaultdict(list)
        clade_cars: dict[str, list[str]] = defaultdict(list)
        for sp in avail_chrom:
            rec = smap.get(sp)
            if not rec:
                continue
            clade_all[CLADE_OF_BIRD[sp]].append(sp)
            bid = avi_map["gene_to_placed_block"](sp, rec["gene_id"])
            if bid != "unknown":
                block_sp_chr[bid][sp][rec["chr"]] += 1
                clade_cars[CLADE_OF_BIRD[sp]].append(avi_map["block_to_car"][bid])
        for c1, c2 in itertools.combinations(sorted(clade_all), 2):
            cross_total_pairs += len(clade_all[c1]) * len(clade_all[c2])
        for c1, c2 in itertools.combinations(sorted(clade_cars), 2):
            for car1 in clade_cars[c1]:
                for car2 in clade_cars[c2]:
                    cross_tot += 1
                    if car1 == car2:
                        cross_same += 1

    pur_n = pur_d = 0
    for sp_map in block_sp_chr.values():
        for cv in sp_map.values():
            t = sum(cv.values())
            if t > 0:
                pur_n += cv.most_common(1)[0][1]
                pur_d += t
    chrom_bird_block_purity = pur_n / pur_d if pur_d > 0 else 0.0
    d1_1 = 12.0 * _scale_range(chrom_bird_block_purity, 0.80, 0.99)

    three_clade_mapped = cross_same / cross_tot if cross_tot > 0 else 0.0
    three_clade_total = cross_same / cross_total_pairs if cross_total_pairs > 0 else 0.0
    d1_2 = 8.0 * (0.60 * three_clade_mapped + 0.40 * min(1.0, three_clade_total / 0.80))
    d1_score = d1_1 + d1_2

    # --- D2: Multi-Node Ancestral Partition Fidelity (25 pts) ---
    partition_by_node: dict[str, dict[str, Any]] = {}
    for nid in core_nodes:
        if nid not in node_maps:
            continue
        nmap = node_maps[nid]
        y_true: list[str] = []
        y_pred: list[str] = []
        y_true_mac: list[str] = []
        y_pred_mac: list[str] = []
        y_true_mic: list[str] = []
        y_pred_mic: list[str] = []
        chr_car_counts: dict[str, Counter[str]] = defaultdict(Counter)
        for sym, cid in nmap["sym_to_car"].items():
            ac = avi_chr_for_tgu(orthologs[sym]["Taeniopygia_guttata"]["chr"], nid)
            if ac is None:
                continue
            y_true.append(ac)
            y_pred.append(cid)
            chr_car_counts[ac][cid] += 1
            if is_macro(ac):
                y_true_mac.append(ac)
                y_pred_mac.append(cid)
            else:
                y_true_mic.append(ac)
                y_pred_mic.append(cid)
        cl_all = compute_partition_clustering(y_true, y_pred)
        cl_mac = compute_partition_clustering(y_true_mac, y_pred_mac)
        cl_mic = compute_partition_clustering(y_true_mic, y_pred_mic)
        cohs = [
            cv.most_common(1)[0][1] / sum(cv.values())
            for cv in chr_car_counts.values()
            if sum(cv.values()) >= 3
        ]
        ref_coh = statistics.mean(cohs) if cohs else 0.0
        cov_n = len(y_true) / len(orthologs) if orthologs else 0.0
        unit = (0.50 * cl_all["ari"] + 0.30 * cl_all["v_measure"] + 0.20 * ref_coh) * min(1.0, cov_n / 0.80)
        partition_by_node[nid] = {
            "ari": round(cl_all["ari"], 6),
            "v_measure": round(cl_all["v_measure"], 6),
            "ari_macro": round(cl_mac["ari"], 6),
            "ari_micro": round(cl_mic["ari"], 6),
            "reference_cohesion": round(ref_coh, 6),
            "coverage": round(cov_n, 6),
            "unit": round(unit, 6),
        }

    d2_1 = 8.0 * partition_by_node["AVI"]["unit"]
    early_nodes = [n for n in ("NEO", "NEA", "TAG", "TAE") if n in partition_by_node]
    d2_2 = 6.0 * (statistics.mean(partition_by_node[n]["unit"] for n in early_nodes) if early_nodes else 0.0)
    crown_nodes = [n for n in ("EUF", "PSI", "PAR") if n in partition_by_node]
    if not crown_nodes:
        crown_nodes = [n for n in ("TEL",) if n in partition_by_node]
    d2_3 = 6.0 * (statistics.mean(partition_by_node[n]["unit"] for n in crown_nodes) if crown_nodes else 0.0)

    # D2.4: Inter-chromosome false-merge safety (5 pts) across AVI and EUF (or TEL)
    merge_safety_nodes = [n for n in ("AVI", "EUF") if n in node_maps]
    if len(merge_safety_nodes) < 2 and "TEL" in node_maps:
        merge_safety_nodes.append("TEL")
    car_purity_vals = []
    chimeric_cars_summary: dict[str, dict[str, int]] = {}
    for nid in merge_safety_nodes:
        car_chrs: dict[str, Counter[str]] = defaultdict(Counter)
        for sym, cid in node_maps[nid]["sym_to_car"].items():
            ac = avi_chr_for_tgu(orthologs[sym]["Taeniopygia_guttata"]["chr"], nid)
            if ac is not None:
                car_chrs[cid][ac] += 1
        good_genes = 0
        tot_genes = 0
        n_chimeric = 0
        for cv in car_chrs.values():
            t = sum(cv.values())
            dom = cv.most_common(1)[0][1]
            good_genes += dom
            tot_genes += t
            sig = [ac for ac, cnt in cv.items() if cnt >= max(5, 0.10 * t)]
            if len(sig) >= 2:
                n_chimeric += 1
        car_purity_vals.append(good_genes / tot_genes if tot_genes > 0 else 0.0)
        chimeric_cars_summary[nid] = {"n_chimeric_cars": n_chimeric, "n_eval_cars": len(car_chrs)}
    inter_chr_safety = statistics.mean(car_purity_vals) if car_purity_vals else 0.0
    d2_4 = 5.0 * _scale_range(inter_chr_safety, 0.85, 1.0)
    d2_score = d2_1 + d2_2 + d2_3 + d2_4

    # --- D3: Resolution-Independent Directed Adjacency & Orientation (25 pts) ---
    leaf_block_ori = extract_leaf_block_orientations(result, avail_chrom)
    d3_nodes: dict[str, dict[str, Any]] = {}
    for nid in core_nodes:
        if nid not in node_maps:
            continue
        nmap = node_maps[nid]
        mrel = infer_marker_block_relative_orientations(
            nmap["marker_dom_block"],
            ref["marker_sp_ori"],
            leaf_block_ori,
        )
        d3_nodes[nid] = _evaluate_marker_order_d3_node(
            result,
            node_id=nid,
            ref=ref,
            gene_occ=gene_occ,
            nmap=nmap,
            marker_rel_ori=mrel,
            atom_rank=atom_rank,
        )
    d3_1 = 12.0 * (statistics.mean(v["d3_1_unit"] for v in d3_nodes.values()) if d3_nodes else 0.0)
    d3_2 = 5.0 * (statistics.mean(v["d3_2_unit"] for v in d3_nodes.values()) if d3_nodes else 0.0)
    d3_3 = 8.0 * (statistics.mean(v["d3_3_unit"] for v in d3_nodes.values()) if d3_nodes else 0.0)
    d3_score = d3_1 + d3_2 + d3_3

    # --- D4: Microchromosome Retention & Damas 2018 Evolutionary Landmarks (20 pts) ---
    avi_chr_tot: Counter[str] = Counter()
    avi_chr_placed: Counter[str] = Counter()
    avi_chr_cars: dict[str, Counter[str]] = defaultdict(Counter)
    for sym, smap in orthologs.items():
        ac = avi_chr_for_tgu(smap["Taeniopygia_guttata"]["chr"], "AVI")
        if ac is None:
            continue
        avi_chr_tot[ac] += 1
        cid = avi_map["sym_to_car"].get(sym)
        if cid is not None:
            avi_chr_placed[ac] += 1
            avi_chr_cars[ac][cid] += 1

    def _tier_metrics(chr_set: frozenset[str]) -> dict[str, Any]:
        present_chrs = sorted(c for c in chr_set if avi_chr_tot[c] > 0)
        rec = 0
        intact = 0
        dom_shares = []
        ref_g = placed_g = 0
        for c in present_chrs:
            tot = avi_chr_tot[c]
            nn = avi_chr_placed[c]
            ref_g += tot
            placed_g += nn
            if nn > 0:
                rec += 1
                cv = avi_chr_cars[c]
                ds = cv.most_common(1)[0][1] / nn
                dom_shares.append(ds)
                sig = sum(1 for v in cv.values() if v >= max(3, 0.10 * nn))
                if sig <= 1 and ds >= 0.85:
                    intact += 1
            else:
                dom_shares.append(0.0)
        return {
            "n_total": len(present_chrs),
            "n_recovered": rec,
            "n_intact_single_car": intact,
            "recovery_rate": round(rec / len(present_chrs), 6) if present_chrs else 0.0,
            "gene_survival": round(placed_g / ref_g, 6) if ref_g else 0.0,
            "mean_dom_car_share": round(statistics.mean(dom_shares), 6) if dom_shares else 0.0,
        }

    tier_macro = _tier_metrics(DAMAS_MACRO)
    tier_micro = _tier_metrics(DAMAS_MICRO)
    tier_ultra = _tier_metrics(DAMAS_ULTRA_MICRO)
    tier_vgp6 = _tier_metrics(VGP_CORE6_MICRO)
    tier_vgp11 = _tier_metrics(VGP_NEW_MICRO)

    # D4.1 (8 pts): Damas 28 macro (3) + micro (3) + micro survival/cohesion (2)
    d4_1 = (
        3.0 * tier_macro["recovery_rate"]
        + 3.0 * tier_micro["recovery_rate"]
        + 2.0 * (0.50 * min(1.0, tier_micro["gene_survival"] / 0.80) + 0.50 * tier_micro["mean_dom_car_share"])
    )
    # D4.2 (3 pts): 6 gene-rich VGP modern microchromosomes (25, 29, 30, 34, 35, 36)
    d4_2 = 3.0 * (0.60 * tier_vgp6["recovery_rate"] + 0.40 * tier_vgp6["mean_dom_car_share"])

    # D4.3 (9 pts): 5 Key Damas 2018 Ancestral Evolutionary Landmarks (100% pipeline-agnostic)
    def _chr_car_dist(nid: str, tgu_chr: str) -> Counter[str]:
        if nid not in node_maps:
            return Counter()
        nmap = node_maps[nid]
        cv: Counter[str] = Counter()
        for sym, smap in orthologs.items():
            if smap["Taeniopygia_guttata"]["chr"] == tgu_chr:
                cid = nmap["sym_to_car"].get(sym)
                if cid is not None:
                    cv[cid] += 1
        return cv

    # Landmark 1 (3.0 pts): AVI1 -> 1 + 1A fission at TEL -> EUF
    pre_euf_eval = [n for n in ("AVI", "NEO", "NEA", "TEL") if n in node_maps]
    post_euf_eval = [n for n in ("EUF", "PSI", "PAR") if n in node_maps]
    pre_scores = []
    pre_detail = {}
    for nid in pre_euf_eval:
        c1 = _chr_car_dist(nid, "1")
        c1a = _chr_car_dist(nid, "1A")
        dom1 = c1.most_common(1)[0][0] if c1 else None
        dom1a = c1a.most_common(1)[0][0] if c1a else None
        shared_dom = bool(dom1 and dom1 == dom1a)
        # Also allow partial credit (0.5) if a non-dominant CAR bridges >=5 genes from both 1 and 1A
        shared_bridge = any(c1[cid] >= 5 and c1a[cid] >= 5 for cid in (set(c1) & set(c1a)))
        sc = 1.0 if shared_dom else (0.5 if shared_bridge else 0.0)
        pre_scores.append(sc)
        pre_detail[nid] = {"dom_same": shared_dom, "bridge": shared_bridge, "score": sc}
    post_scores = []
    post_detail = {}
    for nid in post_euf_eval:
        c1 = _chr_car_dist(nid, "1")
        c1a = _chr_car_dist(nid, "1A")
        sig1 = {cid for cid, cnt in c1.items() if cnt >= 5}
        sig1a = {cid for cid, cnt in c1a.items() if cnt >= 5}
        disj = bool(sig1 and sig1a and not (sig1 & sig1a))
        sc = 1.0 if disj else 0.0
        post_scores.append(sc)
        post_detail[nid] = {"disjoint": disj, "shared_sig": len(sig1 & sig1a), "score": sc}

    lm1_max = 3.0 if post_euf_eval else 1.5
    lm1 = (1.5 * statistics.mean(pre_scores) if pre_scores else 0.0) + (
        1.5 * statistics.mean(post_scores) if post_scores else 0.0
    )

    # Landmark 2 (2.0 pts): AVI4 and AVI4A cleanly disjoint at pre-Gallus ancestors
    c4_nodes = [n for n in ("AVI", "NEO", "Galloanserae", "Galliformes") if n in node_maps]
    c4_scores = []
    for nid in c4_nodes:
        c4 = _chr_car_dist(nid, "4")
        c4a = _chr_car_dist(nid, "4A")
        sig4 = {cid for cid, cnt in c4.items() if cnt >= 5}
        sig4a = {cid for cid, cnt in c4a.items() if cnt >= 5}
        c4_scores.append(1.0 if (sig4 and sig4a and not (sig4 & sig4a)) else 0.0)
    lm2 = 2.0 * (statistics.mean(c4_scores) if c4_scores else 0.0)

    # Landmark 3 (1.5 pts): AVI2 unified (high dominant CAR share) at AVI, NEO, Galliformes
    c2_nodes = [n for n in ("AVI", "NEO", "Galliformes") if n in node_maps]
    c2_shares = []
    for nid in c2_nodes:
        c2 = _chr_car_dist(nid, "2")
        c2_shares.append(c2.most_common(1)[0][1] / sum(c2.values()) if c2 else 0.0)
    lm3 = 1.5 * (statistics.mean(c2_shares) if c2_shares else 0.0)

    # Landmark 4 (1.5 pts): AVI17, AVI19, AVI22 intact across core backbone nodes
    intact_shares = []
    intact_detail: dict[str, float] = {}
    for mc in ("17", "19", "22"):
        vals = []
        for nid in core_nodes:
            if nid not in node_maps:
                continue
            cm = _chr_car_dist(nid, mc)
            vals.append(cm.most_common(1)[0][1] / sum(cm.values()) if cm else 0.0)
        mv = statistics.mean(vals) if vals else 0.0
        intact_detail[f"AVI{mc}"] = round(mv, 6)
        intact_shares.append(mv)
    lm4 = 1.5 * (statistics.mean(intact_shares) if intact_shares else 0.0)

    # Landmark 5 (1.0 pt): Ancestral chromosomes fused in Falco / Melopsittacus remain separated at EUF/PSI
    lm5_eval_nodes = [(sp, nid) for sp, nid in (("Falco_peregrinus", "EUF"), ("Melopsittacus_undulatus", "PSI")) if sp in ref["extant_fused_pairs"] and nid in node_maps]
    lm5_max = 1.0 if lm5_eval_nodes else 0.0
    lm5_rates = []
    for sp, nid in lm5_eval_nodes:
        pairs = ref["extant_fused_pairs"][sp]
        if not pairs:
            continue
        sep = 0
        for p in pairs:
            a, b = tuple(p)
            ca = _chr_car_dist(nid, a)
            cb = _chr_car_dist(nid, b)
            siga = {cid for cid, cnt in ca.items() if cnt >= 5}
            sigb = {cid for cid, cnt in cb.items() if cnt >= 5}
            if siga and sigb and not (siga & sigb):
                sep += 1
        lm5_rates.append(sep / len(pairs))
    lm5 = lm5_max * (statistics.mean(lm5_rates) if lm5_rates else 0.0)

    d4_3_max = lm1_max + 2.0 + 1.5 + 1.5 + lm5_max
    d4_3 = lm1 + lm2 + lm3 + lm4 + lm5
    d4_max = 8.0 + 3.0 + d4_3_max
    d4_score = d4_1 + d4_2 + d4_3

    # --- D5: Substantial CAR Cohesion, CAR Band & Scaffold-Drop Robustness (10 pts) ---
    avi_car_orths: Counter[str] = Counter()
    avi_car_dom_chr: dict[str, Counter[str]] = defaultdict(Counter)
    for sym, cid in avi_map["sym_to_car"].items():
        ac = avi_chr_for_tgu(orthologs[sym]["Taeniopygia_guttata"]["chr"], "AVI")
        if ac is None:
            continue
        avi_car_orths[cid] += 1
        avi_car_dom_chr[cid][ac] += 1

    substantial_genes = 0
    total_placed_genes = sum(avi_car_orths.values())
    for cid, cnt in avi_car_orths.items():
        dom_ac, dom_cnt = avi_car_dom_chr[cid].most_common(1)[0]
        chr_tot = max(1, avi_chr_tot[dom_ac])
        is_substantial = (cnt >= 20) or (cnt >= 3 and (dom_cnt / chr_tot) >= 0.50)
        if is_substantial:
            substantial_genes += cnt
    substantial_share = substantial_genes / total_placed_genes if total_placed_genes > 0 else 0.0

    avi_n_car = len(result.nodes["AVI"].chromosomes)
    euf_n_car = len(result.nodes["EUF"].chromosomes) if "EUF" in result.nodes else "unknown"
    if 26 <= avi_n_car <= 48:
        car_band_unit = 1.0
    elif avi_n_car < 26:
        car_band_unit = max(0.0, avi_n_car / 26.0)
    else:
        car_band_unit = math.exp(-math.log(avi_n_car / 48.0) / 3.0)
    d5_1 = 2.0 * substantial_share + 2.0 * car_band_unit

    # D5.2: Scaffold-drop stability (full 20g vs chrom_only 12g AVI partition ARI, 4 pts)
    scaff_drop_ari: float | str = "unknown"
    d5_2: float | str = "unknown"
    if panel == "full" and (compare_chrom_run_dir is not None or compare_chrom_export_dir is not None):
        if compare_chrom_export_dir is not None:
            res_chr, occ_chr, _ = load_standard_bundle(compare_chrom_export_dir)
        else:
            assert compare_chrom_run_dir is not None
            res_chr = _reconstruct_pancake(
                compare_chrom_run_dir,
                panel="chrom_only",
                skeleton=skeleton,
                coll_dir=coll_dir,
                use_clsb=use_clsb,
                use_spanning=use_spanning,
                outgroup_recovery=outgroup_recovery,
                min_block_columns=min_block_columns,
                min_locus_columns=min_locus_columns,
                scaffold_mode=scaffold_mode,
                block_atom_order=block_atom_order,
            )
            occ_chr, _ = load_model_gene_occurrences(res_chr, compare_chrom_run_dir)
        ref_chr = build_independent_ortholog_reference("chrom_only")
        chr_avi_map = _node_gene_and_marker_maps(res_chr, "AVI", ref_chr, occ_chr)
        shared_syms = sorted(set(avi_map["sym_to_car"]) & set(chr_avi_map["sym_to_car"]))
        if len(shared_syms) >= 50:
            l1 = [avi_map["sym_to_car"][s] for s in shared_syms]
            l2 = [chr_avi_map["sym_to_car"][s] for s in shared_syms]
            scaff_drop_ari = round(compute_partition_clustering(l1, l2)["ari"], 6)
            d5_2 = 4.0 * max(0.0, float(scaff_drop_ari))

    # D5.3: Determinism (2 pts)
    det_pass: bool | str = "unknown"
    d5_3: float | str = "unknown"
    if export_dir is not None and replicate_export_dir is not None:
        rep_res, _, _ = load_standard_bundle(replicate_export_dir)
        det_pass = _result_digest(result, core_nodes) == _result_digest(rep_res, core_nodes)
        d5_3 = 2.0 if det_pass else 0.0
    elif export_dir is None and check_determinism and run_dir is not None:
        rep_res = _reconstruct_pancake(
            run_dir,
            panel=panel,
            skeleton=skeleton,
            coll_dir=coll_dir,
            use_clsb=use_clsb,
            use_spanning=use_spanning,
            outgroup_recovery=outgroup_recovery,
            min_block_columns=min_block_columns,
            min_locus_columns=min_locus_columns,
            scaffold_mode=scaffold_mode,
            block_atom_order=block_atom_order,
        )
        det_pass = _result_digest(result, core_nodes) == _result_digest(rep_res, core_nodes)
        d5_3 = 2.0 if det_pass else 0.0

    missing_components: list[str] = []
    if panel == "full" and not isinstance(d5_2, (int, float)):
        missing_components.append("D5_2_scaffold_drop_stability")
    if not isinstance(d5_3, (int, float)):
        missing_components.append("D5_3_determinism")
    rubric_complete = len(missing_components) == 0

    _blk_sz = {
        str(m["msu_id"]): max(1, int(round(float(m.get("ref_columns") or len(m.get("atom_ids") or ()) or 1))))
        for m in result.msus
    }
    avi_n_car_nonsing = sum(
        1 for ch in result.nodes["AVI"].chromosomes if sum(_blk_sz.get(str(b), 1) for b in ch.msu_order) >= 2
    )
    if 26 <= avi_n_car_nonsing <= 48:
        car_band_nonsing = 1.0
    elif avi_n_car_nonsing < 26:
        car_band_nonsing = max(0.0, avi_n_car_nonsing / 26.0)
    else:
        car_band_nonsing = math.exp(-math.log(avi_n_car_nonsing / 48.0) / 3.0)
    d5_1_nonsing = 2.0 * substantial_share + 2.0 * car_band_nonsing

    # Strict fixed full denominator (Hard Rule #4: never shrink RI_max on unknown)
    d5_max = 10.0 if panel == "full" else 6.0
    d5_score = d5_1 + (float(d5_2) if isinstance(d5_2, (int, float)) else 0.0) + (
        float(d5_3) if isinstance(d5_3, (int, float)) else 0.0
    )

    # Totals & Resolution-Independent RI_100 (excluding D1.1 = 12 pts)
    total_raw = d1_score + d2_score + d3_score + d4_score + d5_score
    max_eval = 20.0 + 25.0 + 25.0 + d4_max + d5_max
    normalized_100 = 100.0 * total_raw / max_eval if max_eval > 0 else 0.0

    ri_raw = d1_2 + d2_score + d3_score + d4_score + d5_score
    ri_max = 8.0 + 25.0 + 25.0 + d4_max + d5_max
    ri_100 = 100.0 * ri_raw / ri_max if ri_max > 0 else 0.0
    ri_100_nonsing = 100.0 * (ri_raw - d5_1 + d5_1_nonsing) / ri_max if ri_max > 0 else 0.0

    if not gate0_pass:
        status = "INVALID"
        ranked_score: float | str = 0.0
    elif not rubric_complete:
        status = "INCOMPLETE"
        ranked_score = "INCOMPLETE"
    else:
        status = "VALID"
        ranked_score = round(ri_100, 2)
    report = {
        "rubric_version": "avian_damas2018_v1.0",
        "tag": tag,
        "panel": panel,
        "skeleton": skel_label,
        "block_atom_order": atom_ord_label,
        "status": status,
        "rubric_complete": rubric_complete,
        "missing_components": missing_components,
        "gate0": {
            "pass": gate0_pass,
            "G1_graph_invariants": {"pass": g1_pass, "nodes": g1_nodes},
            "G2_extant_chromosomes": {"pass": g2_pass, "observed": g2_obs, "expected_min": g2_exp},
            "G3_min_anchor_coverage": {
                "pass": g3_pass,
                "avi_ortholog_coverage": round(avi_orth_cov, 6),
                "min_required": 0.50,
            },
        },
        "scores": {
            "RI_100": round(ri_100, 2),
            "RI_100_singleton_debiased": round(ri_100_nonsing, 2),
            "normalized_100": round(normalized_100, 2),
            "total_raw": round(total_raw, 2),
            "max_evaluable": round(max_eval, 2),
            "ri_raw": round(ri_raw, 2),
            "ri_max_evaluable": round(ri_max, 2),
            "ranked_score": ranked_score,
            "D1_block_purity": {
                "score": round(d1_score, 2),
                "max": 20.0,
                "D1_1_chrom_bird_block_purity_excluded_in_RI": round(d1_1, 2),
                "D1_2_three_clade_coassignment": round(d1_2, 2),
            },
            "D2_ancestral_partition": {
                "score": round(d2_score, 2),
                "max": 25.0,
                "D2_1_avi_basal_partition": round(d2_1, 2),
                "D2_2_early_backbone_NEO_NEA": round(d2_2, 2),
                "D2_3_crown_post_fission_EUF_PSI_PAR": round(d2_3, 2),
                "D2_4_inter_chromosome_false_merge_safety": round(d2_4, 2),
            },
            "D3_adjacency_and_orientation": {
                "score": round(d3_score, 2),
                "max": 25.0,
                "D3_1_certified_adjacency_f1": round(d3_1, 2),
                "D3_2_orientation_fidelity": round(d3_2, 2),
                "D3_3_edge_safety": round(d3_3, 2),
            },
            "D4_microchromosomes_and_avian_landmarks": {
                "score": round(d4_score, 2),
                "max_evaluable": round(d4_max, 2),
                "D4_1_damas28_macro_and_micro_retention": round(d4_1, 2),
                "D4_2_vgp6_modern_microchromosomes": round(d4_2, 2),
                "D4_3_key_damas2018_landmarks": round(d4_3, 2),
            },
            "D5_cohesion_and_robustness": {
                "score": round(d5_score, 2),
                "max_evaluable": round(d5_max, 2),
                "D5_1_substantial_car_cohesion_and_band": round(d5_1, 2),
                "D5_2_scaffold_drop_stability": round(d5_2, 2) if isinstance(d5_2, (int, float)) else "unknown",
                "D5_3_determinism": round(d5_3, 2) if isinstance(d5_3, (int, float)) else "unknown",
            },
        },
        "metrics": {
            "avi_n_car": avi_n_car,
            "avi_n_car_non_singleton": avi_n_car_nonsing,
            "euf_n_car": euf_n_car,
            "avi_ortholog_coverage": round(avi_orth_cov, 6),
            "chrom_bird_block_purity": round(chrom_bird_block_purity, 6),
            "three_clade_coassignment_mapped": round(three_clade_mapped, 6),
            "three_clade_coassignment_total": round(three_clade_total, 6),
            "inter_chr_safety": round(inter_chr_safety, 6),
            "chimeric_cars": chimeric_cars_summary,
            "partition_by_node": partition_by_node,
            "adjacencies_marker_order": d3_nodes,
            "tiers": {
                "macro": tier_macro,
                "micro_damas": tier_micro,
                "ultra_micro_damas": tier_ultra,
                "vgp_core6": tier_vgp6,
                "vgp_all11": tier_vgp11,
            },
            "landmarks": {
                "lm1_euf_avi1_fission": {
                    "score": round(lm1, 3),
                    "max": lm1_max,
                    "pre_euf": pre_detail,
                    "post_euf": post_detail,
                },
                "lm2_avi4_4a_separation": {"score": round(lm2, 3), "max": 2.0, "nodes_pass_rate": round(statistics.mean(c4_scores), 4) if c4_scores else 0.0},
                "lm3_avi2_unity": {"score": round(lm3, 3), "max": 1.5, "mean_dom_share": round(statistics.mean(c2_shares), 4) if c2_shares else 0.0},
                "lm4_avi17_19_22_intact": {"score": round(lm4, 3), "max": 1.5, "per_chr": intact_detail},
                "lm5_falco_melopsittacus_sep": {"score": round(lm5, 3), "max": lm5_max, "sep_rate": round(statistics.mean(lm5_rates), 4) if lm5_rates else "not_applicable"},
            },
            "robustness": {
                "avi_substantial_anchor_share": round(substantial_share, 6),
                "avi_car_band_unit": round(car_band_unit, 6),
                "scaffold_drop_ari": scaff_drop_ari,
                "determinism_pass": det_pass,
            },
        },
        "diagnostics_zero_weight": {
            "node_n_car": {nid: len(result.nodes[nid].chromosomes) for nid in eval_nodes},
            "vgp_all11_recovered": tier_vgp11["n_recovered"],
        },
    }

    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "rubric_report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=None)
    parser.add_argument("--export-dir", type=Path, default=None)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--panel", choices=("full", "chrom_only", "high_scaffold", "damas70"), default="full")
    parser.add_argument("--skeleton", choices=("contiguous", "msu"), default="contiguous")
    parser.add_argument("--min-block-columns", type=int, default=120)
    parser.add_argument("--scaffold-mode", choices=("auto", "explicit", "disabled"), default="auto")
    parser.add_argument("--block-atom-order", choices=("medoid", "reference"), default="medoid")
    parser.add_argument("--out-dir", type=Path, default=None)
    args = parser.parse_args(argv)

    with warnings.catch_warnings():
        if args.block_atom_order == "reference":
            warnings.simplefilter("ignore", DeprecationWarning)
        rep = evaluate_avian_run(
            args.run_dir,
            export_dir=args.export_dir,
            tag=args.tag,
            panel=args.panel,
            skeleton=args.skeleton,
            coll_dir=CACHE / "coll_view",
            min_block_columns=args.min_block_columns,
            scaffold_mode=args.scaffold_mode,
            block_atom_order=args.block_atom_order,
            out_dir=args.out_dir,
        )
    print(json.dumps(rep["scores"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
