#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Pipeline-agnostic five-dimension scorer (`eutherian_kim2017_v1.0` + `RI_100`)
for Kim et al. (2017) 21-genome Eutherian Ancestral Karyotypes.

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
SHARED = STORAGE / "shared_vertebrates"
CACHE = Path(os.environ.get("EUTHERIAN_CACHE", str(STORAGE / "eutherian_kim2017")))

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
    load_model_gene_occurrences,
)
from pancake.sim.tree import TreeNode  # noqa: E402

KIM_ANCESTORS = ("EUT", "BOR", "EUA", "SIM", "CAT", "GAP", "HUC")
PANEL_TREES = {
    "21g": "tree.nwk",
    "20g_no_gallus": "tree_20g_no_gallus.nwk",
}

CHROM16_EUTHERIANS = (
    "Homo_sapiens",
    "Pan_troglodytes",
    "Pongo_abelii",
    "Macaca_mulatta",
    "Callithrix_jacchus",
    "Mus_musculus",
    "Rattus_norvegicus",
    "Ochotona_princeps",
    "Bos_taurus",
    "Capra_hircus",
    "Sus_scrofa",
    "Equus_caballus",
    "Ceratotherium_simum",
    "Canis_lupus_familiaris",
    "Sorex_araneus",
    "Loxodonta_africana",
)

EXPECTED_MIN_CHROM_EUTHERIANS = {
    "Homo_sapiens": 21,
    "Pan_troglodytes": 22,
    "Pongo_abelii": 22,
    "Macaca_mulatta": 19,
    "Callithrix_jacchus": 21,
    "Mus_musculus": 18,
    "Rattus_norvegicus": 19,
    "Ochotona_princeps": 30,
    "Bos_taurus": 28,
    "Capra_hircus": 27,
    "Sus_scrofa": 18,
    "Equus_caballus": 29,
    "Ceratotherium_simum": 37,
    "Canis_lupus_familiaris": 35,
    "Sorex_araneus": 11,
    "Loxodonta_africana": 25,
}

SUPERORDER_OF = {
    "Homo_sapiens": "Euarchontoglires",
    "Pan_troglodytes": "Euarchontoglires",
    "Pongo_abelii": "Euarchontoglires",
    "Macaca_mulatta": "Euarchontoglires",
    "Callithrix_jacchus": "Euarchontoglires",
    "Mus_musculus": "Euarchontoglires",
    "Rattus_norvegicus": "Euarchontoglires",
    "Ochotona_princeps": "Euarchontoglires",
    "Cavia_porcellus": "Euarchontoglires",
    "Bos_taurus": "Laurasiatheria",
    "Capra_hircus": "Laurasiatheria",
    "Sus_scrofa": "Laurasiatheria",
    "Equus_caballus": "Laurasiatheria",
    "Ceratotherium_simum": "Laurasiatheria",
    "Canis_lupus_familiaris": "Laurasiatheria",
    "Sorex_araneus": "Laurasiatheria",
    "Loxodonta_africana": "Afrotheria",
    "Trichechus_manatus": "Afrotheria",
    "Echinops_telfairi": "Afrotheria",
}

# 14 consensus Table 2 FISH + sequence-supported ancestral associations
# (excluding the 2 weakly supported 10p-12pq-22q entries rejected by all 4 pipelines & Damas 2022)
CONSENSUS_FISH_14 = (
    ("EUT", "3-21", ("3", "21")),
    ("EUT", "14-15", ("14", "15")),
    ("EUT", "16q-19q", ("16", "19")),
    ("EUT", "16p-7a", ("16", "7")),
    ("EUT", "12q-22q", ("12", "22")),
    ("EUT", "4-8p", ("4", "8")),
    ("BOR", "4-8p", ("4", "8")),
    ("BOR", "3-21", ("3", "21")),
    ("BOR", "14-15", ("14", "15")),
    ("BOR", "16q-19q", ("16", "19")),
    ("BOR", "16p-7a", ("16", "7")),
    ("BOR", "12q-22q", ("12", "22")),
    ("SIM", "3-21", ("3", "21")),
    ("SIM", "14-15", ("14", "15")),
)

UNREARRANGED_EUT_TO_HUC = ("EUT4", "EUT5", "EUT12", "EUT14", "EUT20", "EUTX")

# True HSA2 2q13 fusion coordinate (IJdo et al. 1991 PNAS 88:9051-9055): ~114.36 Mb hg19
HSA2_FUSION_LO_BP = 114_000_000
HSA2_FUSION_HI_BP = 114_700_000

_REF_CACHE: dict[str, dict[str, Any]] = {}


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


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def _clean_symbol(sym: str) -> str | None:
    s = sym.strip().upper()
    if not s or s.startswith(("LOC", "GENE-", "XP_", "NP_", "XM_", "XR_", "ENS", "ORF")):
        return None
    if len(s) < 2:
        return None
    return s


def load_reference() -> dict[str, Any]:
    if "kim2017" in _REF_CACHE:
        return _REF_CACHE["kim2017"]

    # 1. GRCh38 -> hg19 human crosswalk
    g37_by_chr_sym: dict[tuple[str, str], dict[str, Any]] = {}
    g37_by_sym: dict[str, dict[str, Any]] = {}
    for r in read_tsv(INPUTS / "grch37_genes.tsv"):
        rec = {
            "hg19_chr": str(r["hg19_chr"]).strip(),
            "hg19_start": int(r["hg19_start"]),
            "hg19_end": int(r["hg19_end"]),
            "hg19_mid": 0.5 * (int(r["hg19_start"]) + int(r["hg19_end"])),
            "hg19_strand": str(r["hg19_strand"]).strip(),
        }
        g37_by_chr_sym[(rec["hg19_chr"], str(r["gene_symbol"]).strip())] = rec
        g37_by_sym.setdefault(str(r["gene_symbol"]).strip(), rec)

    hsa_hg19: dict[str, dict[str, Any]] = {}
    for r in read_tsv(SHARED / "gene_maps/Homo_sapiens.tsv"):
        gid = str(r["gene_id"]).strip()
        sym = str(r["gene_symbol"]).strip()
        chrom = str(r["chr"]).strip()
        rec = g37_by_chr_sym.get((chrom, sym))
        if rec is None and sym in g37_by_sym and g37_by_sym[sym]["hg19_chr"] == chrom:
            rec = g37_by_sym[sym]
        if rec is not None:
            hsa_hg19[gid] = {
                **rec,
                "grch38_chr": chrom,
                "grch38_start": int(r["start"]),
                "grch38_end": int(r["end"]),
                "gene_symbol": sym,
            }

    # 2. Per-ancestor DESCHRAMBLER SF tables & adjacencies
    gene_to_sf_by_anc: dict[str, dict[str, dict[str, Any]]] = {}
    sf_genes_by_anc: dict[str, dict[str, list[tuple[float, str]]]] = {}
    sf_meta_by_anc: dict[str, dict[str, dict[str, Any]]] = {}
    adjs_by_anc: dict[str, dict[str, Any]] = {}

    for anc in KIM_ANCESTORS:
        sfs_by_chr: dict[str, list[dict[str, Any]]] = defaultdict(list)
        sf_meta: dict[str, dict[str, Any]] = {}
        for r in read_tsv(INPUTS / f"deschrambler/sfs_{anc}.tsv"):
            hc = str(r["hg19_chr"]).strip()
            hs, he = int(r["hg19_start"]), int(r["hg19_end"])
            if hc == "NA" or hs < 0:
                continue
            srec = {
                "sf_id": str(r["sf_id"]).strip(),
                "racf_id": str(r["racf_id"]).strip(),
                "curated_chr": str(r["curated_chr"]).strip(),
                "racf_pos_idx": int(r["racf_pos_idx"]),
                "racf_ori": str(r["racf_ori"]).strip(),
                "hg19_chr": hc,
                "hg19_start": hs,
                "hg19_end": he,
                "hg19_ori": str(r["hg19_ori"]).strip(),
            }
            sfs_by_chr[hc].append(srec)
            sf_meta[srec["sf_id"]] = srec
        for hc in sfs_by_chr:
            sfs_by_chr[hc].sort(key=lambda x: (x["hg19_start"], x["hg19_end"]))

        gene_to_sf: dict[str, dict[str, Any]] = {}
        sf_genes: dict[str, list[tuple[float, str]]] = defaultdict(list)
        genes_by_chr: dict[str, list[tuple[float, str]]] = defaultdict(list)
        for gid, g in hsa_hg19.items():
            genes_by_chr[g["hg19_chr"]].append((g["hg19_mid"], gid))
        for hc, glist in genes_by_chr.items():
            slist = sfs_by_chr.get(hc, [])
            if not slist:
                continue
            glist.sort()
            si = 0
            ns = len(slist)
            for mid, gid in glist:
                while si < ns and slist[si]["hg19_end"] < mid:
                    si += 1
                for j in range(max(0, si - 2), min(ns, si + 3)):
                    sf = slist[j]
                    if sf["hg19_start"] <= mid <= sf["hg19_end"]:
                        gene_to_sf[gid] = sf
                        sf_genes[sf["sf_id"]].append((mid, gid))
                        break
        for sid in sf_genes:
            sf_genes[sid].sort()
        gene_to_sf_by_anc[anc] = gene_to_sf
        sf_genes_by_anc[anc] = dict(sf_genes)
        sf_meta_by_anc[anc] = sf_meta

        # Build certified directed adjacencies over gene-bearing SFs along each DESCHRAMBLER RACF
        # (bridging over 0-gene DNA deserts so gene-based pipelines are not penalized for intergenic gaps)
        raw_pair_prob: dict[tuple[str, str], float] = {}
        all_unsigned: set[frozenset[str]] = set()
        for r in read_tsv(INPUTS / f"deschrambler/adjacencies_{anc}.tsv"):
            s1, s2 = str(r["sf1"]).strip(), str(r["sf2"]).strip()
            if s1 == s2 or s1 not in sf_meta or s2 not in sf_meta:
                continue
            prob_raw = str(r["prob"]).strip()
            prob = float(prob_raw) if prob_raw not in {"NA", ""} else 1.0
            raw_pair_prob[(s1, s2)] = prob
            raw_pair_prob[(s2, s1)] = prob
            all_unsigned.add(frozenset((s1, s2)))

        by_racf: dict[str, list[dict[str, Any]]] = defaultdict(list)
        for srec in sf_meta.values():
            by_racf[srec["racf_id"]].append(srec)
        cert_signed: set = set()
        for rseq in by_racf.values():
            rseq.sort(key=lambda x: x["racf_pos_idx"])
            prev_gb: dict[str, Any] | None = None
            min_gap_prob = 1.0
            for idx, cur in enumerate(rseq):
                if idx > 0:
                    p = raw_pair_prob.get((rseq[idx - 1]["sf_id"], cur["sf_id"]), 1.0)
                    min_gap_prob = min(min_gap_prob, p)
                if cur["sf_id"] in sf_genes:
                    if prev_gb is not None:
                        s1, o1 = prev_gb["sf_id"], prev_gb["racf_ori"]
                        s2, o2 = cur["sf_id"], cur["racf_ori"]
                        all_unsigned.add(frozenset((s1, s2)))
                        if min_gap_prob >= 0.90 and o1 in {"+", "-"} and o2 in {"+", "-"}:
                            e1 = (s1, "t" if o1 == "+" else "h")
                            e2 = (s2, "h" if o2 == "+" else "t")
                            cert_signed.add(canonical_directed_adjacency(e1, e2))
                    prev_gb = cur
                    min_gap_prob = 1.0
        adjs_by_anc[anc] = {"cert_signed": cert_signed, "all_unsigned": all_unsigned}

    # 3. Independent 1:1 RefSeq gene-symbol orthologs across the 16 chrom-level eutherians
    # for D1.1 (extant chromosome purity) and D1.2 (3-superorder co-assignment)
    sym_hits: dict[str, dict[str, list[dict[str, str]]]] = {}
    for sp in CHROM16_EUTHERIANS:
        sh: dict[str, list[dict[str, str]]] = defaultdict(list)
        for r in read_tsv(SHARED / f"gene_maps/{sp}.tsv"):
            csym = _clean_symbol(r["gene_symbol"])
            if csym is not None:
                sh[csym].append({"chr": str(r["chr"]).strip(), "gene_id": str(r["gene_id"]).strip()})
        sym_hits[sp] = sh

    euth_orthologs: dict[str, dict[str, dict[str, str]]] = {}
    for sym, hrecs in sym_hits["Homo_sapiens"].items():
        if len(hrecs) != 1 or hrecs[0]["chr"] == "Y":
            continue
        smap = {"Homo_sapiens": hrecs[0]}
        clades = {"Euarchontoglires"}
        for sp in CHROM16_EUTHERIANS:
            if sp == "Homo_sapiens":
                continue
            recs = sym_hits[sp].get(sym)
            if recs and len(recs) == 1:
                smap[sp] = recs[0]
                clades.add(SUPERORDER_OF[sp])
        if len(smap) >= 8 and len(clades) >= 2:
            euth_orthologs[sym] = smap

    # Human chromosome arm/region sets for HSA2 (2A vs 2B) and HUC 24-chr partition
    hsa_2a_genes = {
        gid
        for gid, g in hsa_hg19.items()
        if g["hg19_chr"] == "2" and g["hg19_mid"] < HSA2_FUSION_LO_BP
    }
    hsa_2b_genes = {
        gid
        for gid, g in hsa_hg19.items()
        if g["hg19_chr"] == "2" and g["hg19_mid"] > HSA2_FUSION_HI_BP
    }

    ref = {
        "hsa_hg19": hsa_hg19,
        "gene_to_sf_by_anc": gene_to_sf_by_anc,
        "sf_genes_by_anc": sf_genes_by_anc,
        "sf_meta_by_anc": sf_meta_by_anc,
        "adjs_by_anc": adjs_by_anc,
        "euth_orthologs": euth_orthologs,
        "hsa_2a_genes": hsa_2a_genes,
        "hsa_2b_genes": hsa_2b_genes,
    }
    _REF_CACHE["kim2017"] = ref
    return ref


def export_standard_bundle(result: Any, run_dir: Path, out_dir: Path, root_node: str = "EUT") -> None:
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


def _result_digest(result: Any) -> str:
    payload = {}
    for nid in KIM_ANCESTORS:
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
    cfg = KaryotypeConfig(
        min_block_columns=min_block_columns,
        clsb_merge=use_clsb,
        outgroup_recovery=outgroup_recovery,
        scaffold_auto_detect=True,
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


def _node_maps(
    result: Any,
    node_id: str,
    ref: dict[str, Any],
    gene_occ: dict[tuple[str, str], list[dict[str, Any]]],
) -> dict[str, Any]:
    node = result.nodes[node_id]
    block_to_car = {str(b): str(ch.chr_id) for ch in node.chromosomes for b in ch.msu_order}
    node_blocks = set(block_to_car)

    def gene_to_placed_block(sp: str, gid: str) -> str:
        placed = [str(o["block_id"]) for o in gene_occ.get((sp, gid), ()) if str(o["block_id"]) in node_blocks]
        if not placed:
            return "unknown"
        return Counter(placed).most_common(1)[0][0]

    hsa_gene_to_block: dict[str, str] = {}
    hsa_gene_to_car: dict[str, str] = {}
    for gid in ref["hsa_hg19"]:
        bid = gene_to_placed_block("Homo_sapiens", gid)
        if bid != "unknown":
            hsa_gene_to_block[gid] = bid
            hsa_gene_to_car[gid] = block_to_car[bid]

    sf_dom_car: dict[str, str] = {}
    sf_dom_block: dict[str, str] = {}
    for sid, glist in ref["sf_genes_by_anc"][node_id].items():
        c_votes: Counter[str] = Counter()
        b_votes: Counter[str] = Counter()
        for _, gid in glist:
            bid = hsa_gene_to_block.get(gid)
            if bid is not None:
                b_votes[bid] += 1
                c_votes[block_to_car[bid]] += 1
        if c_votes:
            dc, dn = c_votes.most_common(1)[0]
            if dn / sum(c_votes.values()) >= 0.5:
                sf_dom_car[sid] = dc
        if b_votes:
            db, dbn = b_votes.most_common(1)[0]
            if dbn / sum(b_votes.values()) >= 0.5:
                sf_dom_block[sid] = db

    return {
        "block_to_car": block_to_car,
        "node_blocks": node_blocks,
        "gene_to_placed_block": gene_to_placed_block,
        "hsa_gene_to_block": hsa_gene_to_block,
        "hsa_gene_to_car": hsa_gene_to_car,
        "sf_dom_car": sf_dom_car,
        "sf_dom_block": sf_dom_block,
    }


def _evaluate_sf_order_d3_node(
    result: Any,
    *,
    node_id: str,
    ref: dict[str, Any],
    gene_occ: dict[tuple[str, str], list[dict[str, Any]]],
    nmap: dict[str, Any],
    hsa_block_ori: dict[str, str],
    atom_rank: dict[str, dict[str, int]],
) -> dict[str, Any]:
    node = result.nodes[node_id]
    state = result.nodes_result.nodes[node_id]
    oriented = list(getattr(state, "oriented_chromosomes", ()) or ())
    is_directed = bool(oriented)
    block_to_car = nmap["block_to_car"]
    hsa_gene_to_block = nmap["hsa_gene_to_block"]
    sf_dom_car = nmap["sf_dom_car"]
    sf_dom_block = nmap["sf_dom_block"]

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

    sf_genes = ref["sf_genes_by_anc"][node_id]
    sf_meta = ref["sf_meta_by_anc"][node_id]
    positions_by_sf: dict[str, dict[str, Any]] = {}

    for sid, cid in sf_dom_car.items():
        glist = sf_genes.get(sid, ())
        obs_pts: list[tuple[float, float]] = []
        for hg19_mid, gid in glist:
            gb = hsa_gene_to_block.get(gid)
            if gb is None or block_to_car.get(gb) != cid:
                continue
            frame = block_frames.get((cid, gb))
            if frame is None:
                continue
            block_idx, block_ori, n_atoms = frame
            for occ in gene_occ.get(("Homo_sapiens", gid), ()):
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
                obs_pts.append((hg19_mid, block_idx + within))
        if not obs_pts:
            continue

        uniq = sorted(set(obs_pts))
        dir_votes: Counter[str] = Counter()
        for (x1, p1), (x2, p2) in zip(uniq, uniq[1:]):
            if x1 == x2 or p1 == p2:
                continue
            dir_votes["+" if (x2 - x1) * (p2 - p1) > 0 else "-"] += 1

        ori = "unknown"
        if is_directed:
            if dir_votes:
                top_o, top_n = dir_votes.most_common(1)[0]
                if top_n > sum(dir_votes.values()) / 2:
                    # SF '+' is hg19 '+' (hg19_ori == '+' in DESCHRAMBLER)
                    hg19_ori = sf_meta[sid].get("hg19_ori", "+")
                    ori = top_o if hg19_ori == "+" else ("-" if top_o == "+" else "+")
            if ori == "unknown":
                bid = sf_dom_block.get(sid)
                if bid is not None:
                    frame = block_frames.get((cid, bid))
                    ho = hsa_block_ori.get(bid)
                    if frame is not None and frame[1] in {"+", "-"} and ho in {"+", "-"}:
                        hg19_ori = sf_meta[sid].get("hg19_ori", "+")
                        rel = "+" if frame[1] == ho else "-"
                        ori = rel if hg19_ori == "+" else ("-" if rel == "+" else "+")

        positions_by_sf[sid] = {
            "car_id": cid,
            "pos": statistics.median(p for _, p in obs_pts),
            "ori": ori,
        }

    by_car: dict[str, list[tuple[float, str, str]]] = defaultdict(list)
    for sid, info in positions_by_sf.items():
        by_car[info["car_id"]].append((info["pos"], sid, info["ori"]))

    model_signed: set = set()
    model_unsigned: set[frozenset[str]] = set()
    tied = 0
    for cseq in by_car.values():
        cseq.sort(key=lambda x: (x[0], x[1]))
        for (p1, s1, o1), (p2, s2, o2) in zip(cseq, cseq[1:]):
            if s1 == s2:
                continue
            if p1 == p2:
                tied += 1
            model_unsigned.add(frozenset((s1, s2)))
            if is_directed and o1 in {"+", "-"} and o2 in {"+", "-"}:
                e1 = (s1, "t" if o1 == "+" else "h")
                e2 = (s2, "h" if o2 == "+" else "t")
                model_signed.add(canonical_directed_adjacency(e1, e2))

    cert_signed = ref["adjs_by_anc"][node_id]["cert_signed"]
    all_desc_unsigned = ref["adjs_by_anc"][node_id]["all_unsigned"]
    mapped_cert = {
        (e1, e2)
        for e1, e2 in cert_signed
        if e1[0] in positions_by_sf and e2[0] in positions_by_sf
    }
    mapped_cert_unsigned = {frozenset((e1[0], e2[0])) for e1, e2 in mapped_cert}
    cert_cov = len(mapped_cert) / len(cert_signed) if cert_signed else 0.0

    signed_tp = len(mapped_cert & model_signed) if is_directed else 0
    unsigned_tp = len(mapped_cert_unsigned & model_unsigned)
    s_prec = signed_tp / len(model_signed) if model_signed else 0.0
    s_rec = signed_tp / len(mapped_cert) if mapped_cert else 0.0
    signed_f1 = 2.0 * s_prec * s_rec / (s_prec + s_rec) if (s_prec + s_rec) > 0 else 0.0
    u_prec = unsigned_tp / len(model_unsigned) if model_unsigned else 0.0
    u_rec = unsigned_tp / len(mapped_cert_unsigned) if mapped_cert_unsigned else 0.0
    unsigned_f1 = 2.0 * u_prec * u_rec / (u_prec + u_rec) if (u_prec + u_rec) > 0 else 0.0

    e2e_unsigned = e2e_signed = rel_ok = rel_eval = 0
    for (s1, end1), (s2, end2) in mapped_cert:
        i1 = positions_by_sf[s1]
        i2 = positions_by_sf[s2]
        if i1["car_id"] != i2["car_id"]:
            continue
        e2e_unsigned += 1
        if is_directed and i1["ori"] in {"+", "-"} and i2["ori"] in {"+", "-"}:
            rel_eval += 1
            p1, p2 = i1["pos"], i2["pos"]
            o1, o2 = i1["ori"], i2["ori"]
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

    # Edge safety: model SF edges corroborated in DESCHRAMBLER, same curated chr, or same hg19 chr
    n_uncorr = n_eval = 0
    for pair in model_unsigned:
        s1, s2 = tuple(pair)
        n_eval += 1
        if pair in all_desc_unsigned:
            continue
        m1, m2 = sf_meta[s1], sf_meta[s2]
        if m1["curated_chr"] == m2["curated_chr"] or m1["racf_id"] == m2["racf_id"] or m1["hg19_chr"] == m2["hg19_chr"]:
            continue
        n_uncorr += 1
    edge_safety = 1.0 - (n_uncorr / n_eval) if n_eval > 0 else 0.0

    cov_scale = min(1.0, cert_cov / 0.65) if cert_signed else 0.0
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
        "n_cert_total": len(cert_signed),
        "n_cert_mapped": len(mapped_cert),
        "cert_cov": round(cert_cov, 6),
        "n_model_edges": len(model_signed) if is_directed else len(model_unsigned),
        "signed_f1": round(signed_f1, 6) if is_directed else "unknown",
        "unsigned_f1": round(unsigned_f1, 6),
        "end_to_end_signed_recall": round(e2e_signed_rec, 6) if is_directed else "unknown",
        "end_to_end_unsigned_recall": round(e2e_unsigned_rec, 6),
        "relative_order_fidelity": round(rel_ori_fid, 6) if is_directed else "unknown",
        "n_uncorroborated_edges": n_uncorr,
        "n_safety_evaluable": n_eval,
        "edge_safety": round(edge_safety, 6),
        "ambiguous_tied_boundaries": tied,
    }


def evaluate_eutherian_run(
    run_dir: Path | None,
    *,
    tag: str,
    panel: str = "21g",
    skeleton: str = "contiguous",
    coll_dir: Path | None = None,
    use_clsb: bool = True,
    use_spanning: bool = True,
    outgroup_recovery: bool = True,
    min_block_columns: int = 120,
    block_atom_order: str = "medoid",
    export_dir: Path | None = None,
    compare_20g_run_dir: Path | None = None,
    compare_20g_export_dir: Path | None = None,
    replicate_export_dir: Path | None = None,
    check_determinism: bool = False,
    write_export: bool = False,
    out_dir: Path | None = None,
) -> dict[str, Any]:
    ref = load_reference()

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
            block_atom_order=block_atom_order,
        )
        gene_occ, atom_rank = load_model_gene_occurrences(result, run_dir)
        skel_label = skeleton
        atom_ord_label = block_atom_order
        if write_export and out_dir is not None:
            export_standard_bundle(result, run_dir, out_dir / "standard_export", root_node="EUT")

    node_maps = {anc: _node_maps(result, anc, ref, gene_occ) for anc in KIM_ANCESTORS if anc in result.nodes}

    # --- Gate 0 ---
    g1_nodes: dict[str, dict[str, Any]] = {}
    g1_pass = True
    for nid in KIM_ANCESTORS:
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
    g2_pass = True
    for sp, exp_min in EXPECTED_MIN_CHROM_EUTHERIANS.items():
        obs = len(result.nodes[sp].chromosomes) if sp in result.nodes else 0
        g2_obs[sp] = obs
        if obs < exp_min:
            g2_pass = False

    eut_map = node_maps["EUT"]
    eut_sf_genes = ref["gene_to_sf_by_anc"]["EUT"]
    eut_placed_sf_genes = sum(1 for gid in eut_sf_genes if gid in eut_map["hsa_gene_to_car"])
    eut_sf_cov = eut_placed_sf_genes / len(eut_sf_genes) if eut_sf_genes else 0.0
    g3_pass = eut_sf_cov >= 0.50
    gate0_pass = g1_pass and g2_pass and g3_pass

    # --- D1: Chrom16 Eutherian Block Purity (12, excluded in RI_100) + 3-Superorder Co-assignment (8) ---
    block_sp_chr: dict[str, dict[str, Counter[str]]] = defaultdict(lambda: defaultdict(Counter))
    cross_same = cross_tot = cross_total_pairs = 0
    for smap in ref["euth_orthologs"].values():
        clade_all: dict[str, list[str]] = defaultdict(list)
        clade_cars: dict[str, list[str]] = defaultdict(list)
        for sp, rec in smap.items():
            clade_all[SUPERORDER_OF[sp]].append(sp)
            bid = eut_map["gene_to_placed_block"](sp, rec["gene_id"])
            if bid != "unknown":
                block_sp_chr[bid][sp][rec["chr"]] += 1
                clade_cars[SUPERORDER_OF[sp]].append(eut_map["block_to_car"][bid])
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
    chrom16_purity = pur_n / pur_d if pur_d > 0 else 0.0
    d1_1 = 12.0 * _scale_range(chrom16_purity, 0.80, 0.99)
    three_so_mapped = cross_same / cross_tot if cross_tot > 0 else 0.0
    three_so_total = cross_same / cross_total_pairs if cross_total_pairs > 0 else 0.0
    d1_2 = 8.0 * (0.60 * three_so_mapped + 0.40 * min(1.0, three_so_total / 0.70))
    d1_score = d1_1 + d1_2

    # --- D2: Multi-Node Ancestral Partition Fidelity (25 pts) ---
    partition_by_node: dict[str, dict[str, Any]] = {}
    for anc in KIM_ANCESTORS:
        nmap = node_maps[anc]
        g2sf = ref["gene_to_sf_by_anc"][anc]
        y_racf, y_cur, y_pred = [], [], []
        racf_cars: dict[str, Counter[str]] = defaultdict(Counter)
        cur_cars: dict[str, Counter[str]] = defaultdict(Counter)
        for gid, sf in g2sf.items():
            cid = nmap["hsa_gene_to_car"].get(gid)
            if cid is None:
                continue
            y_racf.append(sf["racf_id"])
            y_pred.append(cid)
            racf_cars[sf["racf_id"]][cid] += 1
            if sf["curated_chr"] not in {"", "NA", "unassigned"}:
                y_cur.append(sf["curated_chr"])
                cur_cars[sf["curated_chr"]][cid] += 1
        cl_racf = compute_partition_clustering(y_racf, y_pred)
        r_cohs = [cv.most_common(1)[0][1] / sum(cv.values()) for cv in racf_cars.values() if sum(cv.values()) >= 3]
        r_coh = statistics.mean(r_cohs) if r_cohs else 0.0
        cov_a = len(y_racf) / len(g2sf) if g2sf else 0.0
        racf_unit = (0.50 * cl_racf["ari"] + 0.30 * cl_racf["v_measure"] + 0.20 * r_coh) * min(1.0, cov_a / 0.70)

        entry: dict[str, Any] = {
            "raw_racf_ari": round(cl_racf["ari"], 6),
            "raw_racf_v": round(cl_racf["v_measure"], 6),
            "raw_racf_cohesion": round(r_coh, 6),
            "coverage": round(cov_a, 6),
            "raw_racf_unit": round(racf_unit, 6),
        }
        if anc == "EUT" and y_cur:
            y_pred_cur = [
                nmap["hsa_gene_to_car"][gid]
                for gid, sf in g2sf.items()
                if gid in nmap["hsa_gene_to_car"] and sf["curated_chr"] not in {"", "NA", "unassigned"}
            ]
            cl_cur = compute_partition_clustering(y_cur, y_pred_cur)
            c_cohs = [cv.most_common(1)[0][1] / sum(cv.values()) for cv in cur_cars.values() if sum(cv.values()) >= 3]
            c_coh = statistics.mean(c_cohs) if c_cohs else 0.0
            cur_unit = (0.50 * cl_cur["ari"] + 0.30 * cl_cur["v_measure"] + 0.20 * c_coh) * min(1.0, cov_a / 0.70)
            entry.update(
                {
                    "curated_ari": round(cl_cur["ari"], 6),
                    "curated_v": round(cl_cur["v_measure"], 6),
                    "curated_cohesion": round(c_coh, 6),
                    "curated_unit": round(cur_unit, 6),
                }
            )
        partition_by_node[anc] = entry

    d2_1 = 8.0 * (0.50 * partition_by_node["EUT"]["raw_racf_unit"] + 0.50 * partition_by_node["EUT"].get("curated_unit", 0.0))
    d2_2 = 7.0 * statistics.mean(partition_by_node[a]["raw_racf_unit"] for a in ("BOR", "EUA", "SIM"))
    d2_3 = 6.0 * statistics.mean(partition_by_node[a]["raw_racf_unit"] for a in ("CAT", "GAP", "HUC"))

    # D2.4 (4 pts): Inter-chromosome false-merge safety at EUT (curated) & HUC (24 ancestral ape chrs)
    eut_car_cur: dict[str, Counter[str]] = defaultdict(Counter)
    for gid, sf in ref["gene_to_sf_by_anc"]["EUT"].items():
        cid = eut_map["hsa_gene_to_car"].get(gid)
        if cid is not None and sf["curated_chr"] not in {"", "NA", "unassigned"}:
            eut_car_cur[cid][sf["curated_chr"]] += 1
    eut_good = sum(cv.most_common(1)[0][1] for cv in eut_car_cur.values())
    eut_tot = sum(sum(cv.values()) for cv in eut_car_cur.values())
    eut_safety = eut_good / eut_tot if eut_tot > 0 else 0.0

    huc_map = node_maps["HUC"]
    huc_car_chr: dict[str, Counter[str]] = defaultdict(Counter)
    for gid, g in ref["hsa_hg19"].items():
        cid = huc_map["hsa_gene_to_car"].get(gid)
        if cid is None or g["hg19_chr"] == "Y":
            continue
        lbl = g["hg19_chr"]
        if lbl == "2":
            if g["hg19_mid"] < HSA2_FUSION_LO_BP:
                lbl = "2A"
            elif g["hg19_mid"] > HSA2_FUSION_HI_BP:
                lbl = "2B"
            else:
                continue
        huc_car_chr[cid][lbl] += 1
    huc_good = sum(cv.most_common(1)[0][1] for cv in huc_car_chr.values())
    huc_tot = sum(sum(cv.values()) for cv in huc_car_chr.values())
    huc_safety = huc_good / huc_tot if huc_tot > 0 else 0.0
    inter_chr_safety = 0.50 * eut_safety + 0.50 * huc_safety
    d2_4 = 4.0 * _scale_range(inter_chr_safety, 0.85, 1.0)
    d2_score = d2_1 + d2_2 + d2_3 + d2_4

    # --- D3: Resolution-Independent Directed SF-Order Adjacency & Orientation (25 pts) ---
    hsa_block_ori: dict[str, str] = {}
    if "Homo_sapiens" in result.nodes:
        ori_w: dict[str, Counter[str]] = defaultdict(Counter)
        for ch in result.nodes["Homo_sapiens"].chromosomes:
            for blk in ch.blocks:
                if getattr(blk, "status", "present") == "present" and blk.orientation in {"+", "-"}:
                    ori_w[str(blk.msu_id)][str(blk.orientation)] += max(1, int(getattr(blk, "n_columns", 1)))
        for bid, cw in ori_w.items():
            top, cnt = cw.most_common(1)[0]
            if cnt > sum(cw.values()) / 2:
                hsa_block_ori[bid] = top

    d3_nodes: dict[str, dict[str, Any]] = {}
    for anc in KIM_ANCESTORS:
        d3_nodes[anc] = _evaluate_sf_order_d3_node(
            result,
            node_id=anc,
            ref=ref,
            gene_occ=gene_occ,
            nmap=node_maps[anc],
            hsa_block_ori=hsa_block_ori,
            atom_rank=atom_rank,
        )
    d3_1 = 12.0 * statistics.mean(v["d3_1_unit"] for v in d3_nodes.values())
    d3_2 = 5.0 * statistics.mean(v["d3_2_unit"] for v in d3_nodes.values())
    d3_3 = 8.0 * statistics.mean(v["d3_3_unit"] for v in d3_nodes.values())
    d3_score = d3_1 + d3_2 + d3_3

    # --- D4: Independent Zoo-FISH 14 Associations (10) + HSA2 2A/2B Separation (4) + SIM->CAT Fissions & Conserved EUT Chrs (6) ---
    def _hsa_chr_cars_at(anc: str, hchr: str) -> Counter[str]:
        nmap = node_maps[anc]
        cv: Counter[str] = Counter()
        for gid, g in ref["hsa_hg19"].items():
            if g["hg19_chr"] == hchr:
                cid = nmap["hsa_gene_to_car"].get(gid)
                if cid is not None:
                    cv[cid] += 1
        return cv

    fish_hits = 0
    fish_detail = []
    for anc, ev_name, (h1, h2) in CONSENSUS_FISH_14:
        c1 = _hsa_chr_cars_at(anc, h1)
        c2 = _hsa_chr_cars_at(anc, h2)
        shared = sorted(cid for cid in (set(c1) & set(c2)) if c1[cid] >= 5 and c2[cid] >= 5)
        hit = bool(shared)
        if hit:
            fish_hits += 1
        fish_detail.append({"ancestor": anc, "event": ev_name, "hit": hit, "shared_cars": shared[:3]})
    d4_1 = 10.0 * (fish_hits / len(CONSENSUS_FISH_14))

    # D4.2 (4 pts): True 2q13 HSA2 (2A vs 2B) ancestral separation across all 7 ancestors
    hsa2_sep_count = 0
    hsa2_detail = {}
    for anc in KIM_ANCESTORS:
        nmap = node_maps[anc]
        c2a = Counter(nmap["hsa_gene_to_car"][g] for g in ref["hsa_2a_genes"] if g in nmap["hsa_gene_to_car"])
        c2b = Counter(nmap["hsa_gene_to_car"][g] for g in ref["hsa_2b_genes"] if g in nmap["hsa_gene_to_car"])
        s2a = {cid for cid, cnt in c2a.items() if cnt >= 5}
        s2b = {cid for cid, cnt in c2b.items() if cnt >= 5}
        sep = bool(s2a and s2b and not (s2a & s2b))
        if sep:
            hsa2_sep_count += 1
        hsa2_detail[anc] = {"separated": sep, "shared_sig": len(s2a & s2b)}
    d4_2 = 4.0 * (hsa2_sep_count / len(KIM_ANCESTORS))

    # D4.3 (6 pts): SIM->CAT fissions of 3-21 & 14-15 (3 pts) + 6 unrearranged EUT->HUC chromosomes (3 pts)
    fission_checks = []
    for anc in ("CAT", "GAP", "HUC"):
        for h1, h2 in (("3", "21"), ("14", "15")):
            c1 = _hsa_chr_cars_at(anc, h1)
            c2 = _hsa_chr_cars_at(anc, h2)
            s1 = {cid for cid, cnt in c1.items() if cnt >= 5}
            s2 = {cid for cid, cnt in c2.items() if cnt >= 5}
            fission_checks.append(1.0 if (s1 and s2 and not (s1 & s2)) else 0.0)
    fission_rate = statistics.mean(fission_checks) if fission_checks else 0.0

    conserved_cohs = []
    eut_g2sf = ref["gene_to_sf_by_anc"]["EUT"]
    for cur_chr in UNREARRANGED_EUT_TO_HUC:
        gids = [gid for gid, sf in eut_g2sf.items() if sf["curated_chr"] == cur_chr]
        if not gids:
            continue
        vals = []
        for anc in KIM_ANCESTORS:
            nmap = node_maps[anc]
            cv = Counter(nmap["hsa_gene_to_car"][g] for g in gids if g in nmap["hsa_gene_to_car"])
            vals.append(cv.most_common(1)[0][1] / sum(cv.values()) if cv else 0.0)
        conserved_cohs.append(statistics.mean(vals))
    conserved_mean = statistics.mean(conserved_cohs) if conserved_cohs else 0.0
    d4_3 = 3.0 * fission_rate + 3.0 * conserved_mean
    d4_score = d4_1 + d4_2 + d4_3

    # --- D5: Substantial CAR Cohesion, CAR Band & Outgroup-Drop Robustness (10 pts) ---
    cur_tot: Counter[str] = Counter()
    car_tot: Counter[str] = Counter()
    car_cur: dict[str, Counter[str]] = defaultdict(Counter)
    for gid, sf in eut_g2sf.items():
        cc = sf["curated_chr"]
        if cc in {"", "NA", "unassigned"}:
            continue
        cur_tot[cc] += 1
        cid = eut_map["hsa_gene_to_car"].get(gid)
        if cid is not None:
            car_tot[cid] += 1
            car_cur[cid][cc] += 1
    subst_g = 0
    tot_g = sum(car_tot.values())
    for cid, cnt in car_tot.items():
        dom_cc, dom_cnt = car_cur[cid].most_common(1)[0]
        if cnt >= 20 or (cnt >= 3 and dom_cnt / max(1, cur_tot[dom_cc]) >= 0.50):
            subst_g += cnt
    subst_share = subst_g / tot_g if tot_g > 0 else 0.0

    eut_n_car = len(result.nodes["EUT"].chromosomes)
    huc_n_car = len(result.nodes["HUC"].chromosomes)
    if 19 <= eut_n_car <= 52:
        car_band_unit = 1.0
    elif eut_n_car < 19:
        car_band_unit = max(0.0, eut_n_car / 19.0)
    else:
        car_band_unit = math.exp(-math.log(eut_n_car / 52.0) / 3.0)
    d5_1 = 2.0 * subst_share + 2.0 * car_band_unit

    og_drop_ari: float | str = "unknown"
    d5_2: float | str = "unknown"
    if panel == "21g" and (compare_20g_run_dir is not None or compare_20g_export_dir is not None):
        if compare_20g_export_dir is not None:
            res_20, occ_20, _ = load_standard_bundle(compare_20g_export_dir)
        else:
            assert compare_20g_run_dir is not None
            res_20 = _reconstruct_pancake(
                compare_20g_run_dir,
                panel="20g_no_gallus",
                skeleton=skeleton,
                coll_dir=coll_dir,
                use_clsb=use_clsb,
                use_spanning=use_spanning,
                outgroup_recovery=outgroup_recovery,
                min_block_columns=min_block_columns,
                block_atom_order=block_atom_order,
            )
            occ_20, _ = load_model_gene_occurrences(res_20, compare_20g_run_dir)
        map_20 = _node_maps(res_20, "EUT", ref, occ_20)
        shared_g = sorted(set(eut_map["hsa_gene_to_car"]) & set(map_20["hsa_gene_to_car"]))
        if len(shared_g) >= 50:
            l1 = [eut_map["hsa_gene_to_car"][g] for g in shared_g]
            l2 = [map_20["hsa_gene_to_car"][g] for g in shared_g]
            og_drop_ari = round(compute_partition_clustering(l1, l2)["ari"], 6)
            d5_2 = 4.0 * max(0.0, float(og_drop_ari))

    det_pass: bool | str = "unknown"
    d5_3: float | str = "unknown"
    if export_dir is not None and replicate_export_dir is not None:
        rep_res, _, _ = load_standard_bundle(replicate_export_dir)
        det_pass = _result_digest(result) == _result_digest(rep_res)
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
            block_atom_order=block_atom_order,
        )
        det_pass = _result_digest(result) == _result_digest(rep_res)
        d5_3 = 2.0 if det_pass else 0.0

    missing_components: list[str] = []
    if panel == "21g" and not isinstance(d5_2, (int, float)):
        missing_components.append("D5_2_outgroup_drop_stability")
    if not isinstance(d5_3, (int, float)):
        missing_components.append("D5_3_determinism")
    rubric_complete = len(missing_components) == 0

    _blk_sz = {
        str(m["msu_id"]): max(1, int(round(float(m.get("ref_columns") or len(m.get("atom_ids") or ()) or 1))))
        for m in result.msus
    }
    eut_n_car_nonsing = sum(
        1 for ch in result.nodes["EUT"].chromosomes if sum(_blk_sz.get(str(b), 1) for b in ch.msu_order) >= 2
    )
    if 19 <= eut_n_car_nonsing <= 52:
        car_band_nonsing = 1.0
    elif eut_n_car_nonsing < 19:
        car_band_nonsing = max(0.0, eut_n_car_nonsing / 19.0)
    else:
        car_band_nonsing = math.exp(-math.log(eut_n_car_nonsing / 52.0) / 3.0)
    d5_1_nonsing = 2.0 * subst_share + 2.0 * car_band_nonsing

    # Strict fixed full denominator (Hard Rule #4: never shrink RI_max on unknown)
    d5_max = 10.0 if panel == "21g" else 6.0
    d5_score = d5_1 + (float(d5_2) if isinstance(d5_2, (int, float)) else 0.0) + (
        float(d5_3) if isinstance(d5_3, (int, float)) else 0.0
    )

    total_raw = d1_score + d2_score + d3_score + d4_score + d5_score
    max_eval = 20.0 + 25.0 + 25.0 + 20.0 + d5_max
    normalized_100 = 100.0 * total_raw / max_eval if max_eval > 0 else 0.0

    ri_raw = d1_2 + d2_score + d3_score + d4_score + d5_score
    ri_max = 8.0 + 25.0 + 25.0 + 20.0 + d5_max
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
        "rubric_version": "eutherian_kim2017_v1.0",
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
            "G2_extant_chromosomes": {
                "pass": g2_pass,
                "observed": g2_obs,
                "expected_min": EXPECTED_MIN_CHROM_EUTHERIANS,
            },
            "G3_min_anchor_coverage": {
                "pass": g3_pass,
                "eut_sf_human_gene_coverage": round(eut_sf_cov, 6),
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
                "D1_1_chrom16_eutherian_block_purity_excluded_in_RI": round(d1_1, 2),
                "D1_2_three_superorder_coassignment": round(d1_2, 2),
            },
            "D2_ancestral_partition": {
                "score": round(d2_score, 2),
                "max": 25.0,
                "D2_1_eut_dual_lens_racf_and_curated": round(d2_1, 2),
                "D2_2_early_and_simian_BOR_EUA_SIM": round(d2_2, 2),
                "D2_3_crown_primate_CAT_GAP_HUC": round(d2_3, 2),
                "D2_4_inter_chromosome_false_merge_safety": round(d2_4, 2),
            },
            "D3_adjacency_and_orientation": {
                "score": round(d3_score, 2),
                "max": 25.0,
                "D3_1_certified_sf_adjacency_f1": round(d3_1, 2),
                "D3_2_orientation_fidelity": round(d3_2, 2),
                "D3_3_edge_safety": round(d3_3, 2),
            },
            "D4_fish_cytogenetics_and_eutherian_landmarks": {
                "score": round(d4_score, 2),
                "max_evaluable": 20.0,
                "D4_1_consensus_table2_fish_14_associations": round(d4_1, 2),
                "D4_2_hsa2_2A_2B_ancestral_separation": round(d4_2, 2),
                "D4_3_sim_to_cat_fissions_and_conserved_eut_chrs": round(d4_3, 2),
            },
            "D5_cohesion_and_robustness": {
                "score": round(d5_score, 2),
                "max_evaluable": round(d5_max, 2),
                "D5_1_substantial_car_cohesion_and_band": round(d5_1, 2),
                "D5_2_outgroup_drop_stability": round(d5_2, 2) if isinstance(d5_2, (int, float)) else "unknown",
                "D5_3_determinism": round(d5_3, 2) if isinstance(d5_3, (int, float)) else "unknown",
            },
        },
        "metrics": {
            "eut_n_car": eut_n_car,
            "eut_n_car_non_singleton": eut_n_car_nonsing,
            "huc_n_car": huc_n_car,
            "eut_sf_human_gene_coverage": round(eut_sf_cov, 6),
            "chrom16_eutherian_block_purity": round(chrom16_purity, 6),
            "three_superorder_coassignment_mapped": round(three_so_mapped, 6),
            "three_superorder_coassignment_total": round(three_so_total, 6),
            "inter_chr_safety": round(inter_chr_safety, 6),
            "partition_by_node": partition_by_node,
            "adjacencies_sf_order": d3_nodes,
            "fish14": {"n_hits": fish_hits, "n_total": len(CONSENSUS_FISH_14), "events": fish_detail},
            "hsa2_2A_2B_separation": {"n_separated": hsa2_sep_count, "n_total": len(KIM_ANCESTORS), "by_node": hsa2_detail},
            "sim_to_cat_fission_rate": round(fission_rate, 6),
            "conserved_eut_to_huc_cohesion": round(conserved_mean, 6),
            "robustness": {
                "eut_substantial_anchor_share": round(subst_share, 6),
                "eut_car_band_unit": round(car_band_unit, 6),
                "outgroup_drop_no_gallus_ari": og_drop_ari,
                "determinism_pass": det_pass,
            },
        },
        "diagnostics_zero_weight": {
            "node_n_car": {anc: len(result.nodes[anc].chromosomes) for anc in KIM_ANCESTORS},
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
    parser.add_argument("--panel", choices=("21g", "20g_no_gallus"), default="21g")
    parser.add_argument("--skeleton", choices=("contiguous", "msu"), default="contiguous")
    parser.add_argument("--min-block-columns", type=int, default=120)
    parser.add_argument("--block-atom-order", choices=("medoid", "reference"), default="medoid")
    parser.add_argument("--out-dir", type=Path, default=None)
    args = parser.parse_args(argv)

    with warnings.catch_warnings():
        if args.block_atom_order == "reference":
            warnings.simplefilter("ignore", DeprecationWarning)
        rep = evaluate_eutherian_run(
            args.run_dir,
            export_dir=args.export_dir,
            tag=args.tag,
            panel=args.panel,
            skeleton=args.skeleton,
            coll_dir=SHARED / "coll",
            min_block_columns=args.min_block_columns,
            block_atom_order=args.block_atom_order,
            out_dir=args.out_dir,
        )
    print(json.dumps(rep["scores"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
