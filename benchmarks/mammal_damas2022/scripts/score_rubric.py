#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Pipeline-agnostic scoring rubric (mammal_damas2022_v1.0 + RI_100) for the
Damas et al. (2022) PNAS 34-genome mammalian ancestral karyotype benchmark.

Supports both native PANCAKE multigenome directories and resolution-independent
external comparison bundles (``--export-dir`` containing ``leaf_blocks.tsv``,
``ancestral_karyotype.json``, ``branch_wgd.tsv``, ``atoms.tsv``).
"""

from __future__ import annotations

import argparse
import bisect
import csv
import hashlib
import itertools
import json
import math
import statistics
import sys
from collections import Counter, defaultdict


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

csv.field_size_limit(sys.maxsize)
import os
from pathlib import Path
from types import SimpleNamespace
from typing import Any

REPO = Path(__file__).resolve().parents[4]
BENCH = Path(__file__).resolve().parents[1]
INPUTS = BENCH / "inputs"
SHARED = Path(os.environ.get("SHARED_VERTEBRATES", str(_resolve_data_root() / "shared_vertebrates"))).expanduser()
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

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

RUBRIC_VERSION = "mammal_damas2022_v1.0"
HUMAN_LINEAGE_ALL = ("aMAM", "aTHE", "aEUT", "aBOR", "aEUA", "aEUC", "aPMT", "aPRT")
HUMAN_LINEAGE_CORE = ("aMAM", "aTHE", "aEUT", "aBOR", "aEUA", "aEUC", "aPRT")
DEEP_NODES = ("aMAM", "aTHE")
CROWN_CORE_NODES = ("aEUT", "aBOR")
CROWN_PRIMATE_ALL = ("aEUA", "aEUC", "aPMT", "aPRT")
CROWN_ALL = ("aEUT", "aBOR", "aEUA", "aEUC", "aPMT", "aPRT")

# GRCh38 HSA 2q13 fusion breakpoint (Damas 2022 Dataset S12: aPRT_13 <= 113.40 Mb, aPRT_11 >= 113.62 Mb)
HSA2_FUSION_LO_BP = 113_400_000
HSA2_FUSION_HI_BP = 113_620_000

PANEL_TREES = {
    "full": "tree.nwk",
    "n24_chr": "tree_n24_chr.nwk",
}

EXPECTED_MIN_CHROM_GENOMES: dict[str, int] = {
    "Homo_sapiens": 21,
    "Pan_troglodytes": 22,
    "Tupaia_tana": 25,
    "Oryctolagus_cuniculus": 20,
    "Mus_musculus": 18,
    "Rattus_norvegicus": 19,
    "Bos_taurus": 28,
    "Capra_hircus": 26,
    "Monodon_monoceros": 20,
    "Sus_scrofa": 18,
    "Canis_lupus_familiaris": 34,
    "Felis_catus": 17,
    "Manis_pentadactyla": 18,
    "Equus_caballus": 28,
    "Ceratotherium_simum": 36,
    "Rhinolophus_ferrumequinum": 24,
    "Sorex_araneus": 10,
    "Choloepus_didactylus": 25,
    "Dasypus_novemcinctus": 28,
    "Loxodonta_africana": 25,
    "Heterohyrax_brucei": 24,
    "Monodelphis_domestica": 8,
    "Sarcophilus_harrisii": 7,
    "Ornithorhynchus_anatinus": 25,
    "Gallus_gallus": 26,
}

MAMMAL_CLADE_OF: dict[str, str] = {
    "Ornithorhynchus_anatinus": "Monotremata",
    "Monodelphis_domestica": "Metatheria",
    "Sarcophilus_harrisii": "Metatheria",
    "Choloepus_didactylus": "Atlantogenata",
    "Dasypus_novemcinctus": "Atlantogenata",
    "Loxodonta_africana": "Atlantogenata",
    "Heterohyrax_brucei": "Atlantogenata",
    "Homo_sapiens": "Boreoeutheria",
    "Pan_troglodytes": "Boreoeutheria",
    "Tupaia_tana": "Boreoeutheria",
    "Oryctolagus_cuniculus": "Boreoeutheria",
    "Mus_musculus": "Boreoeutheria",
    "Rattus_norvegicus": "Boreoeutheria",
    "Bos_taurus": "Boreoeutheria",
    "Capra_hircus": "Boreoeutheria",
    "Monodon_monoceros": "Boreoeutheria",
    "Sus_scrofa": "Boreoeutheria",
    "Canis_lupus_familiaris": "Boreoeutheria",
    "Felis_catus": "Boreoeutheria",
    "Manis_pentadactyla": "Boreoeutheria",
    "Equus_caballus": "Boreoeutheria",
    "Ceratotherium_simum": "Boreoeutheria",
    "Rhinolophus_ferrumequinum": "Boreoeutheria",
    "Sorex_araneus": "Boreoeutheria",
}

# Stage-specific Table S7 ancestral associations verified directly against Damas 2022 Dataset S12 + S3
TABLE_S7_AMAM_PAIRS: tuple[tuple[str, str], ...] = (
    ("3", "21"), ("4", "8"), ("12", "22"), ("14", "15"), ("16", "19"),
    ("7", "16"), ("10", "12"), ("1", "6"), ("5", "18"), ("7", "17"),
)
TABLE_S7_EUTH_RETAINED_PAIRS: tuple[tuple[str, str], ...] = (
    ("3", "21"), ("4", "8"), ("12", "22"), ("14", "15"), ("16", "19"),
    ("7", "16"), ("10", "12"),
)
TABLE_S7_EUTH_FISSIONED_PAIRS: tuple[tuple[str, str], ...] = (
    ("1", "6"), ("5", "18"), ("7", "17"),
)

# Table 1 single-GGA 320-Mya Amniote -> Mammalia conserved chromosomes (all 11 evaluated via aMAM GRCh38 genes)
TABLE1_SINGLE_GGA: tuple[tuple[str, str], ...] = (
    ("7", "6"),
    ("8", "5"),
    ("9", "11"),
    ("11", "12"),
    ("12", "13"),
    ("14", "15"),
    ("15", "14"),
    ("16", "17"),
    ("17", "19"),
    ("19", "32"),
    ("X", "4"),
)


def _scale_range(value: float, lo: float, hi: float) -> float:
    if hi <= lo:
        return 1.0 if value >= hi else 0.0
    return max(0.0, min(1.0, (value - lo) / (hi - lo)))


def _chr_sort_key(cid: str) -> tuple[int, int, str]:
    c = str(cid)
    if c.isdigit():
        return (0, int(c), c)
    return (1, 0, c)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _band_score(count: int, lo: int, hi: int, decay: float = 0.03) -> float:
    if lo <= count <= hi:
        return 1.0
    if count <= 0:
        return 0.0
    if count < lo:
        return max(0.0, count / lo)
    return math.exp(-decay * (count - hi))


def load_reference(bed_dir: Path = SHARED / "beds", gene_maps_dir: Path = SHARED / "gene_maps") -> dict[str, Any]:
    """Load Damas et al. (2022) reference tables (strictly truth-channel isolated)."""
    # 1. Load Human GRCh38 and Gallus GRCg7b beds
    hsa_bed: dict[str, dict[str, Any]] = {}
    hsa_by_chr: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    for r in read_tsv(bed_dir / "Homo_sapiens.bed"):
        s, e = int(r["start"]), int(r["end"])
        rec = {
            "chr": str(r["chr"]),
            "start": s,
            "end": e,
            "mid": 0.5 * (s + e),
            "strand": str(r["strand"]),
            "order": int(r["order"]),
        }
        hsa_bed[str(r["gene_id"])] = rec
        hsa_by_chr[str(r["chr"])].append((s, e, str(r["gene_id"])))
    for lst in hsa_by_chr.values():
        lst.sort()

    gga_bed: dict[str, dict[str, Any]] = {}
    for r in read_tsv(bed_dir / "Gallus_gallus.bed"):
        gga_bed[str(r["gene_id"])] = {
            "chr": str(r["chr"]),
            "start": int(r["start"]),
            "end": int(r["end"]),
            "order": int(r["order"]),
        }

    # 2. Load 25 chromosome-level beds (gene_id -> chr) for D1.1
    chr25_gene_chr: dict[str, dict[str, str]] = {}
    for sp in EXPECTED_MIN_CHROM_GENOMES:
        p = bed_dir / f"{sp}.bed"
        if p.is_file():
            chr25_gene_chr[sp] = {str(r["gene_id"]): str(r["chr"]) for r in read_tsv(p)}

    # 3. Independent 4-clade symbol orthologs across 24 chromosome-level mammals
    sym_sp: dict[str, dict[str, dict[str, str]]] = defaultdict(dict)
    for sp in sorted(MAMMAL_CLADE_OF):
        gm = gene_maps_dir / f"{sp}.tsv"
        if not gm.is_file():
            continue
        cnt: Counter[str] = Counter()
        rows: list[tuple[str, str]] = []
        for r in read_tsv(gm):
            sym = (r.get("gene_symbol") or "").strip().upper()
            if not sym or sym.startswith("LOC") or sym.startswith("ENS"):
                continue
            gid = str(r["gene_id"])
            if gid not in chr25_gene_chr.get(sp, {}):
                continue
            cnt[sym] += 1
            rows.append((sym, gid))
        for sym, gid in rows:
            if cnt[sym] == 1:
                sym_sp[sym][sp] = {"gene_id": gid, "chr": chr25_gene_chr[sp][gid]}
    mammal_orthologs = {
        sym: smap
        for sym, smap in sym_sp.items()
        if len({MAMMAL_CLADE_OF[s] for s in smap}) >= 3
    }

    # 4. Load Damas 2022 chained Human->Ancestor coordinates (Dataset S12 + S3)
    segs_by_node_chr: dict[str, dict[str, list[tuple[int, int, str, int, int, str, str]]]] = defaultdict(
        lambda: defaultdict(list)
    )
    for r in read_tsv(INPUTS / "paper_human_to_ancestors.tsv"):
        segs_by_node_chr[str(r["node"])][str(r["hsa_chr"])].append(
            (
                int(r["hsa_start"]),
                int(r["hsa_end"]),
                str(r["anc_chr"]),
                int(r["anc_start"]),
                int(r["anc_end"]),
                str(r["ori"]),
                str(r["racf_id"]),
            )
        )
    for nd in segs_by_node_chr.values():
        for lst in nd.values():
            lst.sort()

    hsa_anc_map: dict[str, dict[str, dict[str, Any]]] = {}
    for nid, chr_segs in segs_by_node_chr.items():
        nmap: dict[str, dict[str, Any]] = {}
        for hchr, glist in hsa_by_chr.items():
            segs = chr_segs.get(hchr)
            if not segs:
                continue
            starts = [s[0] for s in segs]
            for gs, ge, gid in glist:
                mid = (gs + ge) // 2
                idx = bisect.bisect_right(starts, mid) - 1
                best = None
                for k in (idx - 1, idx, idx + 1):
                    if 0 <= k < len(segs):
                        hs, he, achr, a_s, a_e, ori, rid = segs[k]
                        if hs <= mid <= he or (min(ge, he) - max(gs, hs) > 0):
                            frac = max(0.0, min(1.0, (mid - hs) / max(1, he - hs)))
                            apos = a_s + frac * (a_e - a_s) if ori == "+" else a_e - frac * (a_e - a_s)
                            best = {
                                "anc_chr": achr,
                                "anc_pos": apos,
                                "ori": ori,
                                "racf_id": rid,
                            }
                            break
                if best is not None:
                    nmap[gid] = best
        hsa_anc_map[nid] = nmap

    # 5. Load Damas 2022 Dataset S10 msHSBs (1,215 conserved mammalian blocks > 300 Kbp)
    #    and project >=2-gene msHSBs onto all 8 ancestors for resolution-independent D3!
    mshsb_rows = read_tsv(INPUTS / "paper_sd10_mshsbs.tsv")
    mshsb_genes: dict[str, list[tuple[float, str]]] = {}
    mshsb_meta: dict[str, dict[str, Any]] = {}
    for r in mshsb_rows:
        mid_id = str(r["mshsb_id"])
        c = str(r["hsa_chr"])
        st, en = int(r["hsa_start"]), int(r["hsa_end"])
        glist = [
            (0.5 * (gs + ge), gid)
            for gs, ge, gid in hsa_by_chr.get(c, ())
            if ge >= st and gs <= en
        ]
        mshsb_genes[mid_id] = glist
        mshsb_meta[mid_id] = {"hsa_chr": c, "hsa_start": st, "hsa_end": en, "mid": (st + en) // 2}

    mshsb_by_anc: dict[str, dict[str, dict[str, Any]]] = {}
    adjs_by_anc: dict[str, dict[str, Any]] = {}
    for nid in HUMAN_LINEAGE_ALL:
        chr_segs = segs_by_node_chr.get(nid, {})
        placed_by_achr: dict[str, list[tuple[float, str, str, str]]] = defaultdict(list)
        node_mshsbs: dict[str, dict[str, Any]] = {}
        for mid_id, glist in mshsb_genes.items():
            if len(glist) < 2:
                continue
            meta = mshsb_meta[mid_id]
            c, mid = meta["hsa_chr"], meta["mid"]
            segs = chr_segs.get(c)
            if not segs:
                continue
            starts = [s[0] for s in segs]
            idx = bisect.bisect_right(starts, mid) - 1
            hit = None
            for k in (idx - 1, idx, idx + 1):
                if 0 <= k < len(segs):
                    hs, he, achr, a_s, a_e, ori, rid = segs[k]
                    if hs <= mid <= he:
                        frac = max(0.0, min(1.0, (mid - hs) / max(1, he - hs)))
                        apos = a_s + frac * (a_e - a_s) if ori == "+" else a_e - frac * (a_e - a_s)
                        hit = (achr, apos, ori, rid)
                        break
            if hit is not None:
                achr, apos, ori, rid = hit
                node_mshsbs[mid_id] = {
                    "anc_chr": achr,
                    "anc_pos": apos,
                    "anc_ori": ori,
                    "racf_id": rid,
                }
                placed_by_achr[achr].append((apos, mid_id, ori, rid))

        cert_signed: set = set()
        cert_unsigned: set[frozenset[str]] = set()
        all_unsigned: set[frozenset[str]] = set()
        for achr, items in placed_by_achr.items():
            items.sort(key=lambda x: (x[0], x[1]))
            for (_, m1, o1, r1), (_, m2, o2, r2) in zip(items, items[1:]):
                if m1 == m2:
                    continue
                u = frozenset((m1, m2))
                all_unsigned.add(u)
                if r1 != "unassigned" and r1 == r2:
                    e1 = (m1, "t" if o1 == "+" else "h")
                    e2 = (m2, "h" if o2 == "+" else "t")
                    cert_signed.add(canonical_directed_adjacency(e1, e2))
                    cert_unsigned.add(u)
        mshsb_by_anc[nid] = node_mshsbs
        adjs_by_anc[nid] = {
            "cert_signed": cert_signed,
            "cert_unsigned": cert_unsigned,
            "all_unsigned": all_unsigned,
        }

    return {
        "hsa_bed": hsa_bed,
        "gga_bed": gga_bed,
        "chr25_gene_chr": chr25_gene_chr,
        "mammal_orthologs": mammal_orthologs,
        "hsa_anc_map": hsa_anc_map,
        "mshsb_genes": mshsb_genes,
        "mshsb_by_anc": mshsb_by_anc,
        "adjs_by_anc": adjs_by_anc,
    }


def export_standard_bundle(result: Any, run_dir: Path, out_dir: Path, root_node: str = "aMAM") -> None:
    """Export pipeline-agnostic 4-file common comparison bundle."""
    out_dir.mkdir(parents=True, exist_ok=True)
    leaf_rows: list[dict[str, Any]] = []
    for sp, node in sorted(result.nodes.items()):
        if getattr(node, "kind", None) != "leaf":
            continue
        for ch in node.chromosomes:
            blks = getattr(ch, "blocks", None)
            if blks:
                for b in blks:
                    leaf_rows.append(
                        {
                            "genome": sp,
                            "chr_id": str(ch.chr_id),
                            "block_id": str(b.msu_id),
                            "start_order": int(getattr(b, "start", getattr(b, "start_order", 0))),
                            "end_order": int(getattr(b, "end", getattr(b, "end_order", 0))),
                            "orientation": str(getattr(b, "orientation", "unknown") or "unknown"),
                            "n_columns": int(getattr(b, "n_columns", 1) or 1),
                        }
                    )
            else:
                orients = list(getattr(ch, "msu_orientations", ()) or ())
                for idx, bid in enumerate(ch.msu_order, start=1):
                    ori = str(orients[idx - 1]) if idx - 1 < len(orients) else "unknown"
                    leaf_rows.append(
                        {
                            "genome": sp,
                            "chr_id": str(ch.chr_id),
                            "block_id": str(bid),
                            "start_order": idx,
                            "end_order": idx,
                            "orientation": ori,
                            "n_columns": 1,
                        }
                    )
    write_tsv(
        out_dir / "leaf_blocks.tsv",
        ["genome", "chr_id", "block_id", "start_order", "end_order", "orientation", "n_columns"],
        leaf_rows,
    )

    anc_nodes: dict[str, Any] = {}
    for nid, node in sorted(result.nodes.items()):
        if getattr(node, "kind", None) == "leaf":
            continue
        state = result.nodes_result.nodes.get(nid) if getattr(result, "nodes_result", None) else None
        oriented = list(getattr(state, "oriented_chromosomes", ()) or ()) if state else []
        cars: list[dict[str, Any]] = []
        if oriented:
            mode = "directed"
            block_to_cid = {str(b): str(ch.chr_id) for ch in node.chromosomes for b in ch.msu_order}
            for idx, seq in enumerate(oriented, start=1):
                cid = block_to_cid.get(str(seq[0][0]), f"{nid}_C{idx:03d}") if seq else f"{nid}_C{idx:03d}"
                cars.append({"car_id": cid, "blocks": [[str(b), str(o)] for b, o in seq]})
        else:
            mode = "undirected"
            for ch in node.chromosomes:
                cars.append({"car_id": str(ch.chr_id), "blocks": [[str(b), "unknown"] for b in ch.msu_order]})
        anc_nodes[nid] = {"mode": mode, "cars": cars}

    (out_dir / "ancestral_karyotype.json").write_text(
        json.dumps({"schema_version": "common_karyotype_v1", "root_node": root_node, "nodes": anc_nodes}, indent=2)
        + "\n",
        encoding="utf-8",
    )

    wgd_rows = []
    for br in getattr(result, "branches", ()) or ():
        wgd_rows.append(
            {
                "branch": f"{br.parent}->{br.child}",
                "has_wgd": int(bool(getattr(br, "has_wgd", False))),
                "detail": str(getattr(br, "wgd_detail", "") or ""),
            }
        )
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
    """Load pipeline-agnostic 4-file common comparison bundle with exact D1-D4 round-trip."""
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
            cid = str(car.get("car_id") or f"{nid}_C{idx:03d}")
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
    for nid in HUMAN_LINEAGE_ALL:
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
    tree_path = run_dir / "tree.nwk"
    if not tree_path.is_file():
        tree_path = INPUTS / PANEL_TREES[panel]
    tree_text = tree_path.read_text(encoding="utf-8").strip()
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


def _human_block_orientation(result: Any) -> dict[str, str]:
    ori_map: dict[str, str] = {}
    hsa_node = result.nodes.get("Homo_sapiens")
    if hsa_node is None:
        return ori_map
    votes: dict[str, Counter[str]] = defaultdict(Counter)
    for ch in hsa_node.chromosomes:
        blks = getattr(ch, "blocks", None)
        if blks:
            for blk in blks:
                o = str(getattr(blk, "orientation", "unknown") or "unknown")
                if o in {"+", "-"}:
                    w = max(1, int(getattr(blk, "n_columns", 1) or 1))
                    votes[str(blk.msu_id)][o] += w
        else:
            orients = getattr(ch, "msu_orientations", None) or ()
            for bid, o in zip(ch.msu_order, orients):
                if str(o) in {"+", "-"}:
                    votes[str(bid)][str(o)] += 1
    for bid, cnt in votes.items():
        ori_map[bid] = cnt.most_common(1)[0][0]
    return ori_map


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
    for gid in ref["hsa_bed"]:
        bid = gene_to_placed_block("Homo_sapiens", gid)
        if bid != "unknown":
            hsa_gene_to_block[gid] = bid
            hsa_gene_to_car[gid] = block_to_car[bid]

    mshsb_dom_car: dict[str, str] = {}
    mshsb_dom_block: dict[str, str] = {}
    for mid_id in ref["mshsb_by_anc"].get(node_id, ()):
        c_votes: Counter[str] = Counter()
        b_votes: Counter[str] = Counter()
        for _, gid in ref["mshsb_genes"].get(mid_id, ()):
            bid = hsa_gene_to_block.get(gid)
            if bid is not None:
                b_votes[bid] += 1
                c_votes[block_to_car[bid]] += 1
        if c_votes:
            dc, dn = c_votes.most_common(1)[0]
            if dn / sum(c_votes.values()) >= 0.5:
                mshsb_dom_car[mid_id] = dc
        if b_votes:
            db, dbn = b_votes.most_common(1)[0]
            if dbn / sum(b_votes.values()) >= 0.5:
                mshsb_dom_block[mid_id] = db

    return {
        "block_to_car": block_to_car,
        "node_blocks": node_blocks,
        "gene_to_placed_block": gene_to_placed_block,
        "hsa_gene_to_block": hsa_gene_to_block,
        "hsa_gene_to_car": hsa_gene_to_car,
        "mshsb_dom_car": mshsb_dom_car,
        "mshsb_dom_block": mshsb_dom_block,
    }


def _evaluate_mshsb_d3_node(
    result: Any,
    *,
    node_id: str,
    ref: dict[str, Any],
    gene_occ: dict[tuple[str, str], list[dict[str, Any]]],
    nmap: dict[str, Any],
    hsa_block_ori: dict[str, str],
    atom_rank: dict[str, dict[str, int]],
) -> dict[str, Any]:
    """Resolution-independent msHSB-order directed adjacency & orientation evaluation."""
    node = result.nodes[node_id]
    state = result.nodes_result.nodes[node_id]
    oriented = list(getattr(state, "oriented_chromosomes", ()) or ())
    is_directed = bool(oriented)
    block_to_car = nmap["block_to_car"]
    hsa_gene_to_block = nmap["hsa_gene_to_block"]
    mshsb_dom_car = nmap["mshsb_dom_car"]
    mshsb_dom_block = nmap["mshsb_dom_block"]

    car_sequences: dict[str, list[tuple[str, str]]] = {}
    if is_directed:
        for idx, seq in enumerate(oriented, start=1):
            norm = [(str(b), str(o)) for b, o in seq]
            cid = block_to_car.get(norm[0][0], f"{node_id}_C{idx:05d}") if norm else f"{node_id}_C{idx:05d}"
            car_sequences[cid] = norm
    else:
        for ch in node.chromosomes:
            car_sequences[str(ch.chr_id)] = [(str(b), "unknown") for b in ch.msu_order]

    block_frames: dict[tuple[str, str], tuple[int, str, int]] = {}
    for cid, seq in car_sequences.items():
        for idx, (bid, ori) in enumerate(seq):
            block_frames[(cid, bid)] = (idx, ori, max(1, len(atom_rank.get(bid, {}))))

    atom_orientations = {
        str(rec["msu_id"]): {str(a): str(o) for a, o in (rec.get("atom_orientations") or {}).items()}
        for rec in result.msus
    }

    mshsb_anc = ref["mshsb_by_anc"][node_id]
    positions_by_mshsb: dict[str, dict[str, Any]] = {}

    for mid_id, cid in mshsb_dom_car.items():
        glist = ref["mshsb_genes"].get(mid_id, ())
        obs_pts: list[tuple[float, float]] = []
        for hsa_mid, gid in glist:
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
                obs_pts.append((hsa_mid, block_idx + within))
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
                    ori = top_o
            if ori == "unknown":
                bid = mshsb_dom_block.get(mid_id)
                if bid is not None:
                    frame = block_frames.get((cid, bid))
                    ho = hsa_block_ori.get(bid)
                    if frame is not None and frame[1] in {"+", "-"} and ho in {"+", "-"}:
                        ori = "+" if frame[1] == ho else "-"

        positions_by_mshsb[mid_id] = {
            "car_id": cid,
            "pos": statistics.median(p for _, p in obs_pts),
            "ori": ori,
        }

    by_car: dict[str, list[tuple[float, str, str]]] = defaultdict(list)
    for mid_id, info in positions_by_mshsb.items():
        by_car[info["car_id"]].append((info["pos"], mid_id, info["ori"]))

    model_signed: set = set()
    model_unsigned: set[frozenset[str]] = set()
    for cseq in by_car.values():
        cseq.sort(key=lambda x: (x[0], x[1]))
        for (_, m1, o1), (_, m2, o2) in zip(cseq, cseq[1:]):
            if m1 == m2:
                continue
            model_unsigned.add(frozenset((m1, m2)))
            if is_directed and o1 in {"+", "-"} and o2 in {"+", "-"}:
                e1 = (m1, "t" if o1 == "+" else "h")
                e2 = (m2, "h" if o2 == "+" else "t")
                model_signed.add(canonical_directed_adjacency(e1, e2))

    # Build mapped certified chain: consecutive mapped msHSBs that belong to the same RACF
    # Wait: compare strictly against fixed reference cert_signed restricted to mapped endpoints,
    # AND record cert_cov so low-coverage models cannot game precision!
    cert_signed = ref["adjs_by_anc"][node_id]["cert_signed"]
    mapped_cert = {
        (e1, e2)
        for e1, e2 in cert_signed
        if e1[0] in positions_by_mshsb and e2[0] in positions_by_mshsb
    }
    mapped_cert_unsigned = {frozenset((e1[0], e2[0])) for e1, e2 in mapped_cert}
    cert_cov = len(mapped_cert) / len(cert_signed) if cert_signed else 0.0

    # For precision, only count model edges whose two endpoints are in mapped_cert's endpoint set
    # OR whose endpoints share the same RACF? No — keep standard global precision across all model edges
    # (just like eutherian_kim2017!), PLUS same_anc_chr_precision for D3.3 edge safety!
    signed_tp = len(mapped_cert & model_signed) if is_directed else 0
    unsigned_tp = len(mapped_cert_unsigned & model_unsigned)
    signed_rec = signed_tp / len(mapped_cert) if mapped_cert else 0.0
    signed_prec = signed_tp / len(model_signed) if model_signed else 0.0
    signed_f1 = (
        2.0 * signed_prec * signed_rec / (signed_prec + signed_rec)
        if (signed_prec + signed_rec) > 0
        else 0.0
    )
    ori_conc = signed_tp / unsigned_tp if (is_directed and unsigned_tp > 0) else 0.0
    same_chr_edges = sum(
        1
        for u in model_unsigned
        if len({mshsb_anc[m]["anc_chr"] for m in u if m in mshsb_anc}) == 1
    )
    same_chr_prec = same_chr_edges / len(model_unsigned) if model_unsigned else 0.0

    return {
        "n_ref_cert_adjs": len(cert_signed),
        "n_mapped_cert_adjs": len(mapped_cert),
        "cert_cov": round(cert_cov, 6),
        "n_model_unsigned": len(model_unsigned),
        "n_model_signed": len(model_signed),
        "signed_tp": signed_tp,
        "unsigned_tp": unsigned_tp,
        "signed_recall": round(signed_rec, 6),
        "signed_precision": round(signed_prec, 6),
        "signed_f1": round(signed_f1, 6),
        "ori_concordance": round(ori_conc, 6),
        "same_anc_chr_precision": round(same_chr_prec, 6),
    }


def _evaluate_d5_stability(
    node_maps_primary: dict[str, dict[str, Any]],
    node_maps_sub: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    per_node: dict[str, float] = {}
    for nid in HUMAN_LINEAGE_CORE:
        m1 = node_maps_primary.get(nid)
        m2 = node_maps_sub.get(nid)
        if not m1 or not m2:
            continue
        shared = sorted(set(m1["hsa_gene_to_car"]) & set(m2["hsa_gene_to_car"]))
        if len(shared) < 100:
            continue
        y1 = [m1["hsa_gene_to_car"][g] for g in shared]
        y2 = [m2["hsa_gene_to_car"][g] for g in shared]
        per_node[nid] = round(compute_partition_clustering(y1, y2)["ari"], 6)
    mean_ari = statistics.mean(per_node.values()) if per_node else 0.0
    return {"mean_ari": round(mean_ari, 6), "per_node_ari": per_node}


def score_run(
    *,
    run_dir: Path | None = None,
    export_dir: Path | None = None,
    panel: str = "full",
    skeleton: str = "contiguous",
    coll_dir: Path | None = SHARED / "coll",
    use_clsb: bool = True,
    use_spanning: bool = True,
    outgroup_recovery: bool = True,
    min_block_columns: int = 120,
    block_atom_order: str = "medoid",
    stability_run_dir: Path | None = None,
    stability_export_dir: Path | None = None,
    check_determinism: bool = False,
    external_determinism: str = "unknown",
    write_export: bool = False,
    out_dir: Path | None = None,
    label: str = "run",
    ref: dict[str, Any] | None = None,
) -> dict[str, Any]:
    if ref is None:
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
            export_standard_bundle(result, run_dir, out_dir / "standard_export", root_node="aMAM")

    present_hl_nodes = [nid for nid in HUMAN_LINEAGE_ALL if nid in result.nodes]
    node_maps = {nid: _node_maps(result, nid, ref, gene_occ) for nid in present_hl_nodes}
    hsa_block_ori = _human_block_orientation(result)

    # --- Gate 0 ---
    g1_nodes: dict[str, dict[str, Any]] = {}
    g1_pass = True
    for nid in HUMAN_LINEAGE_CORE:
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

    if "aPMT" in result.nodes:
        state = result.nodes_result.nodes.get("aPMT") if getattr(result, "nodes_result", None) else None
        inv = check_node_graph_invariants(state, result.nodes["aPMT"]).to_dict() if state else {}
        mode = str(inv.get("mode") or ("directed" if getattr(state, "oriented_chromosomes", ()) else "undirected"))
        n_dup = int(inv.get("n_car_block_duplicates", 0))
        n_mis = int(inv.get("n_state_view_block_mismatch", 0))
        ok = (mode == "directed") and (n_dup == 0) and (n_mis == 0)
        g1_nodes["aPMT"] = {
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
    for sp, exp_min in EXPECTED_MIN_CHROM_GENOMES.items():
        if sp not in result.nodes:
            g2_obs[sp] = 0
            g2_pass = False
            continue
        obs = len(result.nodes[sp].chromosomes)
        g2_obs[sp] = obs
        if obs < exp_min:
            g2_pass = False

    aeut_map = node_maps["aEUT"]
    amam_map = node_maps["aMAM"]
    aeut_ref_genes = ref["hsa_anc_map"]["aEUT"]
    amam_ref_genes = ref["hsa_anc_map"]["aMAM"]
    aeut_cov = sum(1 for g in aeut_ref_genes if g in aeut_map["hsa_gene_to_car"]) / len(aeut_ref_genes)
    amam_cov = sum(1 for g in amam_ref_genes if g in amam_map["hsa_gene_to_car"]) / len(amam_ref_genes)
    g3_pass = (aeut_cov >= 0.50) and (amam_cov >= 0.45)
    gate0_pass = g1_pass and g2_pass and g3_pass

    # --- D1: Chrom25 Extant Block Purity (12, excluded in RI_100) + 4-Clade Co-assignment (8) ---
    block_sp_chr: dict[str, dict[str, Counter[str]]] = defaultdict(lambda: defaultdict(Counter))
    for sp, gmap in ref["chr25_gene_chr"].items():
        if sp not in result.nodes:
            continue
        for gid, ch in gmap.items():
            bid = amam_map["gene_to_placed_block"](sp, gid)
            if bid != "unknown":
                block_sp_chr[bid][sp][ch] += 1
    pur_n = pur_d = 0
    for sp_map in block_sp_chr.values():
        for cv in sp_map.values():
            t = sum(cv.values())
            if t > 0:
                pur_n += cv.most_common(1)[0][1]
                pur_d += t
    chrom25_purity = pur_n / pur_d if pur_d > 0 else 0.0
    d1_1 = 12.0 * _scale_range(chrom25_purity, 0.85, 0.99)

    cross_same = cross_tot = cross_total_pairs = 0
    for smap in ref["mammal_orthologs"].values():
        clade_all: dict[str, list[str]] = defaultdict(list)
        clade_cars: dict[str, list[str]] = defaultdict(list)
        for sp, rec in smap.items():
            if sp not in result.nodes:
                continue
            clade_all[MAMMAL_CLADE_OF[sp]].append(sp)
            bid = amam_map["gene_to_placed_block"](sp, rec["gene_id"])
            if bid != "unknown":
                clade_cars[MAMMAL_CLADE_OF[sp]].append(amam_map["block_to_car"][bid])
        for c1, c2 in itertools.combinations(sorted(clade_all), 2):
            cross_total_pairs += len(clade_all[c1]) * len(clade_all[c2])
        for c1, c2 in itertools.combinations(sorted(clade_cars), 2):
            for car1 in clade_cars[c1]:
                for car2 in clade_cars[c2]:
                    cross_tot += 1
                    if car1 == car2:
                        cross_same += 1
    four_clade_mapped = cross_same / cross_tot if cross_tot > 0 else 0.0
    four_clade_total = cross_same / cross_total_pairs if cross_total_pairs > 0 else 0.0
    d1_2 = 8.0 * (0.60 * four_clade_mapped + 0.40 * min(1.0, four_clade_total / 0.50))
    d1_score = d1_1 + d1_2

    # --- D2: Deep Multi-Node Ancestral Partition (25 pts) ---
    partition_by_node: dict[str, dict[str, Any]] = {}
    for nid in present_hl_nodes:
        nmap = node_maps[nid]
        anc_ref = ref["hsa_anc_map"][nid]
        y_chr, y_pred, y_racf, y_pred_r = [], [], [], []
        chr_cars: dict[str, Counter[str]] = defaultdict(Counter)
        racf_cars: dict[str, Counter[str]] = defaultdict(Counter)
        car_chr_cnt: dict[str, Counter[str]] = defaultdict(Counter)
        for gid, meta in anc_ref.items():
            cid = nmap["hsa_gene_to_car"].get(gid)
            if cid is None:
                continue
            achr = meta["anc_chr"]
            rid = meta["racf_id"]
            y_chr.append(achr)
            y_pred.append(cid)
            chr_cars[achr][cid] += 1
            car_chr_cnt[cid][achr] += 1
            if rid != "unassigned":
                y_racf.append(rid)
                y_pred_r.append(cid)
                racf_cars[rid][cid] += 1

        cl_chr = compute_partition_clustering(y_chr, y_pred)
        cl_racf = compute_partition_clustering(y_racf, y_pred_r)
        c_cohs = [cv.most_common(1)[0][1] / sum(cv.values()) for cv in chr_cars.values() if sum(cv.values()) >= 5]
        r_cohs = [cv.most_common(1)[0][1] / sum(cv.values()) for cv in racf_cars.values() if sum(cv.values()) >= 5]
        c_coh = statistics.mean(c_cohs) if c_cohs else 0.0
        r_coh = statistics.mean(r_cohs) if r_cohs else 0.0
        car_pur = (
            sum(cv.most_common(1)[0][1] for cv in car_chr_cnt.values())
            / max(1, sum(sum(cv.values()) for cv in car_chr_cnt.values()))
        )
        cov_n = len(y_chr) / len(anc_ref) if anc_ref else 0.0
        cov_factor = min(1.0, cov_n / 0.60)
        cur_unit = (0.50 * cl_chr["ari"] + 0.30 * cl_chr["v_measure"] + 0.20 * c_coh) * cov_factor
        racf_unit = (0.50 * cl_racf["ari"] + 0.30 * cl_racf["v_measure"] + 0.20 * r_coh) * cov_factor
        partition_by_node[nid] = {
            "n_mapped_genes": len(y_chr),
            "coverage": round(cov_n, 6),
            "curated_ari": round(cl_chr["ari"], 6),
            "curated_v": round(cl_chr["v_measure"], 6),
            "curated_cohesion": round(c_coh, 6),
            "curated_unit": round(cur_unit, 6),
            "raw_racf_ari": round(cl_racf["ari"], 6),
            "raw_racf_v": round(cl_racf["v_measure"], 6),
            "raw_racf_cohesion": round(r_coh, 6),
            "raw_racf_unit": round(racf_unit, 6),
            "car_curated_purity": round(car_pur, 6),
            "n_cars": len(result.nodes[nid].chromosomes),
        }

    # D2.1 (7 pts): Deep aMAM & aTHE dual lens (60% raw RACF + 40% curated chromosome)
    deep_vals = [
        0.60 * partition_by_node[n]["raw_racf_unit"] + 0.40 * partition_by_node[n]["curated_unit"]
        for n in DEEP_NODES
        if n in partition_by_node
    ]
    d2_1 = 7.0 * (statistics.mean(deep_vals) if deep_vals else 0.0)

    # D2.2 (8 pts): Crown Eutherian core aEUT & aBOR (50% curated + 50% RACF)
    core_vals = [
        0.50 * partition_by_node[n]["curated_unit"] + 0.50 * partition_by_node[n]["raw_racf_unit"]
        for n in CROWN_CORE_NODES
        if n in partition_by_node
    ]
    d2_2 = 8.0 * (statistics.mean(core_vals) if core_vals else 0.0)

    # D2.3 (6 pts): Euarchontoglires -> Primates (aEUA, aEUC, [aPMT], aPRT)
    primate_nodes = [n for n in CROWN_PRIMATE_ALL if n in partition_by_node]
    d2_3 = 6.0 * (statistics.mean(partition_by_node[n]["curated_unit"] for n in primate_nodes) if primate_nodes else 0.0)

    # D2.4 (4 pts): Inter-chromosome false-merge safety across crown nodes (aEUT..aPRT) & deep (aMAM, aTHE)
    crown_pur = statistics.mean(partition_by_node[n]["car_curated_purity"] for n in CROWN_ALL if n in partition_by_node)
    deep_pur = statistics.mean(partition_by_node[n]["car_curated_purity"] for n in DEEP_NODES if n in partition_by_node)
    inter_chr_safety = 0.70 * crown_pur + 0.30 * deep_pur
    d2_4 = 4.0 * _scale_range(inter_chr_safety, 0.85, 1.0)
    d2_score = d2_1 + d2_2 + d2_3 + d2_4

    # --- D3: Resolution-Independent Directed msHSB-Order Adjacency & Orientation (25 pts) ---
    d3_by_node: dict[str, dict[str, Any]] = {}
    for nid in present_hl_nodes:
        d3_by_node[nid] = _evaluate_mshsb_d3_node(
            result,
            node_id=nid,
            ref=ref,
            gene_occ=gene_occ,
            nmap=node_maps[nid],
            hsa_block_ori=hsa_block_ori,
            atom_rank=atom_rank,
        )
    crown_present = [n for n in CROWN_ALL if n in d3_by_node]
    deep_present = [n for n in DEEP_NODES if n in d3_by_node]

    crown_f1 = statistics.mean(d3_by_node[n]["signed_f1"] for n in crown_present)
    deep_f1 = statistics.mean(d3_by_node[n]["signed_f1"] for n in deep_present)
    weighted_f1 = 0.75 * crown_f1 + 0.25 * deep_f1
    crown_cov = statistics.mean(d3_by_node[n]["cert_cov"] for n in crown_present)
    deep_cov = statistics.mean(d3_by_node[n]["cert_cov"] for n in deep_present)
    weighted_cov = 0.75 * crown_cov + 0.25 * deep_cov

    crown_ori = statistics.mean(d3_by_node[n]["ori_concordance"] for n in crown_present)
    deep_ori = statistics.mean(d3_by_node[n]["ori_concordance"] for n in deep_present)
    weighted_ori = 0.75 * crown_ori + 0.25 * deep_ori

    crown_safe = statistics.mean(d3_by_node[n]["same_anc_chr_precision"] for n in crown_present)
    deep_safe = statistics.mean(d3_by_node[n]["same_anc_chr_precision"] for n in deep_present)
    weighted_safe = 0.75 * crown_safe + 0.25 * deep_safe

    # Scale F1 with coverage saturation at 0.55 (since ~60% gene placement yields ~36-60% consecutive pair coverage)
    d3_1 = 12.0 * weighted_f1 * min(1.0, weighted_cov / 0.50)
    d3_2 = 5.0 * weighted_ori
    d3_3 = 8.0 * _scale_range(weighted_safe, 0.80, 1.0)
    d3_score = d3_1 + d3_2 + d3_3

    # --- D4: 320-Mya Evolutionary Landmarks & Conservation (20 pts) ---
    # D4.1 (6 pts): Stage-specific Table S7 syntenies (aMAM 10 pairs, aEUT/aBOR 7 retained + 3 fissioned)
    def _car_hsa_counts(nid: str) -> dict[str, Counter[str]]:
        nmap = node_maps[nid]
        out: dict[str, Counter[str]] = defaultdict(Counter)
        for gid, cid in nmap["hsa_gene_to_car"].items():
            out[cid][ref["hsa_bed"][gid]["chr"]] += 1
        return out

    def _pair_associated(car_hsa: dict[str, Counter[str]], c1: str, c2: str) -> bool:
        return any(cnt[c1] >= 5 and cnt[c2] >= 5 for cnt in car_hsa.values())

    s7_details: dict[str, Any] = {}
    amam_ch = _car_hsa_counts("aMAM")
    aeut_ch = _car_hsa_counts("aEUT")
    abor_ch = _car_hsa_counts("aBOR")

    amam_s7_hits = {f"{a}-{b}": _pair_associated(amam_ch, a, b) for a, b in TABLE_S7_AMAM_PAIRS}
    aeut_ret_hits = {f"{a}-{b}": _pair_associated(aeut_ch, a, b) for a, b in TABLE_S7_EUTH_RETAINED_PAIRS}
    aeut_fis_hits = {f"{a}-{b}": (not _pair_associated(aeut_ch, a, b)) for a, b in TABLE_S7_EUTH_FISSIONED_PAIRS}
    abor_ret_hits = {f"{a}-{b}": _pair_associated(abor_ch, a, b) for a, b in TABLE_S7_EUTH_RETAINED_PAIRS}
    abor_fis_hits = {f"{a}-{b}": (not _pair_associated(abor_ch, a, b)) for a, b in TABLE_S7_EUTH_FISSIONED_PAIRS}

    amam_s7_rate = sum(amam_s7_hits.values()) / len(TABLE_S7_AMAM_PAIRS)
    aeut_ret_rate = sum(aeut_ret_hits.values()) / len(TABLE_S7_EUTH_RETAINED_PAIRS)
    abor_ret_rate = sum(abor_ret_hits.values()) / len(TABLE_S7_EUTH_RETAINED_PAIRS)
    fis_rate = 0.5 * (sum(aeut_fis_hits.values()) / 3.0 + sum(abor_fis_hits.values()) / 3.0)
    d4_1 = 6.0 * (0.25 * amam_s7_rate + 0.30 * aeut_ret_rate + 0.30 * abor_ret_rate + 0.15 * fis_rate)
    s7_details = {
        "aMAM_retained": sum(amam_s7_hits.values()),
        "aMAM_total": len(TABLE_S7_AMAM_PAIRS),
        "aEUT_retained": sum(aeut_ret_hits.values()),
        "aEUT_fissioned_clean": sum(aeut_fis_hits.values()),
        "aBOR_retained": sum(abor_ret_hits.values()),
        "aBOR_fissioned_clean": sum(abor_fis_hits.values()),
        "aMAM_map": amam_s7_hits,
        "aEUT_retained_map": aeut_ret_hits,
        "aEUT_fissioned_map": aeut_fis_hits,
        "aBOR_retained_map": abor_ret_hits,
        "aBOR_fissioned_map": abor_fis_hits,
    }

    # D4.2 (5 pts): 320-Mya Table 1 single-GGA ancestral chromosomes in aMAM (all 11 via aMAM GRCh38 genes)
    mam_chr_to_car: dict[str, Counter[str]] = defaultdict(Counter)
    for gid, meta in ref["hsa_anc_map"]["aMAM"].items():
        cid = amam_map["hsa_gene_to_car"].get(gid)
        if cid is not None:
            mam_chr_to_car[meta["anc_chr"]][cid] += 1
    t1_details: dict[str, Any] = {}
    t1_present = 0
    t1_cohs: list[float] = []
    for mam_c, gga_c in TABLE1_SINGLE_GGA:
        cnt = mam_chr_to_car.get(mam_c, Counter())
        tot = sum(cnt.values())
        if tot >= 20:
            t1_present += 1
            coh = cnt.most_common(1)[0][1] / tot
            t1_cohs.append(coh)
            t1_details[f"MAM{mam_c}_GGA{gga_c}"] = {"present": True, "n_genes": tot, "cohesion": round(coh, 4)}
        else:
            t1_cohs.append(0.0)
            t1_details[f"MAM{mam_c}_GGA{gga_c}"] = {"present": False, "n_genes": tot, "cohesion": 0.0}
    t1_pres_rate = t1_present / len(TABLE1_SINGLE_GGA)
    t1_mean_coh = statistics.mean(t1_cohs) if t1_cohs else 0.0
    d4_2 = 5.0 * (0.40 * t1_pres_rate + 0.60 * t1_mean_coh)

    # D4.3 (5 pts): Dataset S10 msHSB (1,215 blocks > 300 Kbp) single-CAR integrity at aMAM
    # Also compute singleton-stripped single-CAR rate and continuous dominant-CAR cohesion
    # to eliminate 1-gene singleton format cliff bias (T6).
    _blk_sz = {
        str(m["msu_id"]): max(1, int(round(float(m.get("ref_columns") or len(m.get("atom_ids") or ()) or 1))))
        for m in result.msus
    }
    amam_car_gene_counts = Counter(amam_map["hsa_gene_to_car"].values())
    amam_singleton_cars = {
        str(ch.chr_id)
        for ch in result.nodes["aMAM"].chromosomes
        if sum(_blk_sz.get(str(b), 1) for b in ch.msu_order) <= 1
    }
    amam_singleton_cars |= {
        f"aMAM_C{idx:03d}"
        for idx, ch in enumerate(result.nodes["aMAM"].chromosomes, start=1)
        if sum(_blk_sz.get(str(b), 1) for b in ch.msu_order) <= 1
    }
    amam_singleton_cars |= {
        f"aMAM_C{idx:02d}"
        for idx, ch in enumerate(result.nodes["aMAM"].chromosomes, start=1)
        if sum(_blk_sz.get(str(b), 1) for b in ch.msu_order) <= 1
    }
    n_mshsb_eval = n_mshsb_single_car = 0
    n_mshsb_ns_eval = n_mshsb_ns_single_car = 0
    mshsb_dom_shares: list[float] = []
    mshsb_ns_dom_shares: list[float] = []
    for mid_id, glist in ref["mshsb_genes"].items():
        placed_cars = [amam_map["hsa_gene_to_car"][gid] for _, gid in glist if gid in amam_map["hsa_gene_to_car"]]
        if len(placed_cars) >= 2:
            n_mshsb_eval += 1
            cc = Counter(placed_cars)
            if len(cc) == 1:
                n_mshsb_single_car += 1
            mshsb_dom_shares.append(cc.most_common(1)[0][1] / len(placed_cars))
            ns_cars = [c for c in placed_cars if c not in amam_singleton_cars]
            if len(ns_cars) >= 2:
                n_mshsb_ns_eval += 1
                cc_ns = Counter(ns_cars)
                if len(cc_ns) == 1:
                    n_mshsb_ns_single_car += 1
                mshsb_ns_dom_shares.append(cc_ns.most_common(1)[0][1] / len(ns_cars))
    mshsb_single_car_rate = n_mshsb_single_car / n_mshsb_eval if n_mshsb_eval > 0 else 0.0
    mshsb_ns_single_car_rate = n_mshsb_ns_single_car / n_mshsb_ns_eval if n_mshsb_ns_eval > 0 else 0.0
    mshsb_mean_dom_share = statistics.mean(mshsb_dom_shares) if mshsb_dom_shares else 0.0
    mshsb_ns_mean_dom_share = statistics.mean(mshsb_ns_dom_shares) if mshsb_ns_dom_shares else 0.0
    d4_3 = 5.0 * _scale_range(mshsb_single_car_rate, 0.70, 1.0)
    d4_3_debiased_ns = 5.0 * mshsb_ns_mean_dom_share

    # D4.4 (4 pts): GRCh38 HSA 2A/2B ancestral separation across all present human-lineage ancestors
    hsa2_by_node: dict[str, dict[str, Any]] = {}
    hsa2_pass = 0
    for nid in present_hl_nodes:
        nmap = node_maps[nid]
        c2a: Counter[str] = Counter()
        c2b: Counter[str] = Counter()
        for gid, cid in nmap["hsa_gene_to_car"].items():
            gm = ref["hsa_bed"][gid]
            if gm["chr"] != "2":
                continue
            if gm["mid"] < HSA2_FUSION_LO_BP:
                c2a[cid] += 1
            elif gm["mid"] > HSA2_FUSION_HI_BP:
                c2b[cid] += 1
        dom_a = c2a.most_common(1)[0][0] if c2a else None
        dom_b = c2b.most_common(1)[0][0] if c2b else None
        sep = bool(dom_a and dom_b and dom_a != dom_b)
        if sep:
            hsa2_pass += 1
        hsa2_by_node[nid] = {
            "separated": sep,
            "dom_2A_car": dom_a,
            "dom_2B_car": dom_b,
            "n_2A": sum(c2a.values()),
            "n_2B": sum(c2b.values()),
        }
    d4_4 = 4.0 * (hsa2_pass / len(present_hl_nodes)) if present_hl_nodes else 0.0
    d4_score = d4_1 + d4_2 + d4_3 + d4_4

    # --- D5: Substantial CAR Cohesion & Band (4) + Scaffold-Drop Stability (4) + Determinism (2) ---
    def _car_substantial_share(nid: str, min_genes: int = 20) -> float:
        nmap = node_maps[nid]
        car_cnt = Counter(nmap["hsa_gene_to_car"].values())
        tot = sum(car_cnt.values())
        sub = sum(v for v in car_cnt.values() if v >= min_genes)
        return sub / tot if tot > 0 else 0.0

    aeut_ncar = partition_by_node["aEUT"]["n_cars"]
    abor_ncar = partition_by_node["aBOR"]["n_cars"]
    amam_ncar = partition_by_node["aMAM"]["n_cars"]

    def _non_singleton_cars(nid: str) -> int:
        return sum(
            1 for ch in result.nodes[nid].chromosomes if sum(_blk_sz.get(str(b), 1) for b in ch.msu_order) >= 2
        )

    aeut_ncar_ns = _non_singleton_cars("aEUT")
    abor_ncar_ns = _non_singleton_cars("aBOR")
    amam_ncar_ns = _non_singleton_cars("aMAM")
    aeut_sub_share = _car_substantial_share("aEUT")
    amam_sub_share = _car_substantial_share("aMAM")
    band_unit = (
        0.40 * _band_score(aeut_ncar, 18, 45)
        + 0.35 * _band_score(abor_ncar, 20, 48)
        + 0.25 * _band_score(amam_ncar, 18, 80)
    )
    band_unit_ns = (
        0.40 * _band_score(aeut_ncar_ns, 18, 45)
        + 0.35 * _band_score(abor_ncar_ns, 20, 48)
        + 0.25 * _band_score(amam_ncar_ns, 18, 80)
    )
    sub_unit = 0.60 * aeut_sub_share + 0.40 * amam_sub_share
    d5_1 = 4.0 * (0.50 * band_unit + 0.50 * sub_unit)
    d5_1_ns = 4.0 * (0.50 * band_unit_ns + 0.50 * sub_unit)

    d5_2_evaluated = False
    d5_2 = 0.0
    stability_detail: dict[str, Any] = {"status": "not_evaluated"}
    if stability_export_dir is not None or stability_run_dir is not None:
        if stability_export_dir is not None:
            sub_res, sub_occ, _ = load_standard_bundle(stability_export_dir)
        else:
            assert stability_run_dir is not None
            sub_res = _reconstruct_pancake(
                stability_run_dir,
                panel="n24_chr",
                skeleton=skeleton,
                coll_dir=coll_dir,
                use_clsb=use_clsb,
                use_spanning=use_spanning,
                outgroup_recovery=outgroup_recovery,
                min_block_columns=min_block_columns,
                block_atom_order=block_atom_order,
            )
            sub_occ, _ = load_model_gene_occurrences(sub_res, stability_run_dir)
        sub_maps = {nid: _node_maps(sub_res, nid, ref, sub_occ) for nid in HUMAN_LINEAGE_CORE if nid in sub_res.nodes}
        stab = _evaluate_d5_stability(node_maps, sub_maps)
        d5_2_evaluated = True
        d5_2 = 4.0 * _scale_range(stab["mean_ari"], 0.40, 0.95)
        stability_detail = {"status": "evaluated", **stab}

    d5_3_evaluated = False
    d5_3 = 0.0
    det_detail: dict[str, Any] = {"status": "unknown"}
    if export_dir is not None:
        if external_determinism == "exact":
            d5_3_evaluated = True
            d5_3 = 2.0
            det_detail = {"status": "exact_external_verified"}
        elif external_determinism == "failed":
            d5_3_evaluated = True
            d5_3 = 0.0
            det_detail = {"status": "failed_external"}
    elif check_determinism and run_dir is not None:
        d1_hash = _result_digest(result)
        res2 = _reconstruct_pancake(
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
        d2_hash = _result_digest(res2)
        d5_3_evaluated = True
        same = d1_hash == d2_hash
        d5_3 = 2.0 if same else 0.0
        det_detail = {"status": "exact" if same else "mismatch", "digest_1": d1_hash, "digest_2": d2_hash}

    d5_score = d5_1 + d5_2 + d5_3
    missing_components: list[str] = []
    if panel == "full" and not d5_2_evaluated:
        missing_components.append("D5_2_scaffold_drop_stability")
    if not d5_3_evaluated:
        missing_components.append("D5_3_determinism")
    rubric_complete = len(missing_components) == 0

    # Strict fixed full denominator (Hard Rule #4: never shrink RI_max on unknown)
    native_max = 100.0 if panel == "full" else 96.0
    native_raw = d1_score + d2_score + d3_score + d4_score + d5_score
    native_100 = 100.0 * native_raw / native_max if native_max > 0 else 0.0

    ri_max = 88.0 if panel == "full" else 84.0
    ri_raw = d1_2 + d2_score + d3_score + d4_score + d5_score
    ri_100 = 100.0 * ri_raw / ri_max if ri_max > 0 else 0.0
    ri_raw_ns = ri_raw - d4_3 + d4_3_debiased_ns - d5_1 + d5_1_ns
    ri_100_ns = 100.0 * ri_raw_ns / ri_max if ri_max > 0 else 0.0

    if not gate0_pass:
        run_status = "INVALID"
        ranked_score: float | str = 0.0
    elif not rubric_complete:
        run_status = "INCOMPLETE"
        ranked_score = "INCOMPLETE"
    else:
        run_status = "VALID"
        ranked_score = round(ri_100, 4)

    report = {
        "rubric_version": RUBRIC_VERSION,
        "label": label,
        "panel": panel,
        "skeleton": skel_label,
        "block_atom_order": atom_ord_label,
        "status": run_status,
        "rubric_complete": rubric_complete,
        "missing_components": missing_components,
        "gate0": {
            "pass": gate0_pass,
            "G1_graph_invariants": {"pass": g1_pass, "nodes": g1_nodes},
            "G2_extant_chromosomes": {"pass": g2_pass, "observed": g2_obs},
            "G3_min_anchor_coverage": {
                "pass": g3_pass,
                "aEUT_human_gene_coverage": round(aeut_cov, 6),
                "aMAM_human_gene_coverage": round(amam_cov, 6),
            },
        },
        "scores": {
            "D1": round(d1_score, 4),
            "D1_1_chrom25_purity": round(d1_1, 4),
            "D1_2_four_clade_coassignment": round(d1_2, 4),
            "D2": round(d2_score, 4),
            "D2_1_deep_aMAM_aTHE": round(d2_1, 4),
            "D2_2_core_aEUT_aBOR": round(d2_2, 4),
            "D2_3_primate_aEUA_to_aPRT": round(d2_3, 4),
            "D2_4_false_merge_safety": round(d2_4, 4),
            "D3": round(d3_score, 4),
            "D3_1_mshsb_signed_f1": round(d3_1, 4),
            "D3_2_orientation_fidelity": round(d3_2, 4),
            "D3_3_edge_safety": round(d3_3, 4),
            "D4": round(d4_score, 4),
            "D4_1_table_s7_syntenies": round(d4_1, 4),
            "D4_2_table1_single_gga": round(d4_2, 4),
            "D4_3_mshsb_car_integrity": round(d4_3, 4),
            "D4_3_debiased_non_singleton": round(d4_3_debiased_ns, 4),
            "D4_4_hsa2_2A_2B_sep": round(d4_4, 4),
            "D5": round(d5_score, 4),
            "D5_1_car_cohesion_band": round(d5_1, 4),
            "D5_1_non_singleton": round(d5_1_ns, 4),
            "D5_2_scaffold_drop_stability": round(d5_2, 4) if d5_2_evaluated else None,
            "D5_3_determinism": round(d5_3, 4) if d5_3_evaluated else None,
            "native_raw": round(native_raw, 4),
            "native_max": round(native_max, 4),
            "native_100": round(native_100, 4),
            "RI_raw": round(ri_raw, 4),
            "RI_max": round(ri_max, 4),
            "RI_100": round(ri_100, 4),
            "RI_100_singleton_debiased": round(ri_100_ns, 4),
            "ranked_score": ranked_score,
        },
        "metrics": {
            "D1": {
                "chrom25_purity": round(chrom25_purity, 6),
                "four_clade_mapped": round(four_clade_mapped, 6),
                "four_clade_total": round(four_clade_total, 6),
            },
            "D2": {
                "by_node": partition_by_node,
                "inter_chr_safety": round(inter_chr_safety, 6),
            },
            "D3": {
                "weighted_signed_f1": round(weighted_f1, 6),
                "weighted_cert_cov": round(weighted_cov, 6),
                "weighted_ori_concordance": round(weighted_ori, 6),
                "weighted_same_anc_chr_precision": round(weighted_safe, 6),
                "by_node": d3_by_node,
            },
            "D4": {
                "table_s7": s7_details,
                "table1_single_gga": {
                    "n_present": t1_present,
                    "n_total": len(TABLE1_SINGLE_GGA),
                    "mean_cohesion": round(t1_mean_coh, 6),
                    "details": t1_details,
                },
                "mshsb_integrity": {
                    "n_evaluated": n_mshsb_eval,
                    "n_single_car": n_mshsb_single_car,
                    "single_car_rate": round(mshsb_single_car_rate, 6),
                    "mean_dominant_car_share": round(mshsb_mean_dom_share, 6),
                    "non_singleton_n_evaluated": n_mshsb_ns_eval,
                    "non_singleton_n_single_car": n_mshsb_ns_single_car,
                    "non_singleton_single_car_rate": round(mshsb_ns_single_car_rate, 6),
                    "non_singleton_mean_dominant_car_share": round(mshsb_ns_mean_dom_share, 6),
                },
                "hsa2_separation": {
                    "n_separated": hsa2_pass,
                    "n_nodes": len(present_hl_nodes),
                    "by_node": hsa2_by_node,
                },
            },
            "D5": {
                "aMAM_cars": amam_ncar,
                "aMAM_cars_non_singleton": amam_ncar_ns,
                "aEUT_cars": aeut_ncar,
                "aEUT_cars_non_singleton": aeut_ncar_ns,
                "aBOR_cars": abor_ncar,
                "aBOR_cars_non_singleton": abor_ncar_ns,
                "aEUT_substantial_share": round(aeut_sub_share, 6),
                "aMAM_substantial_share": round(amam_sub_share, 6),
                "stability_n24_chr": stability_detail,
                "determinism": det_detail,
            },
        },
    }

    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "score.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument("--run-dir", type=Path)
    src.add_argument("--export-dir", type=Path)
    parser.add_argument("--panel", choices=("full", "n24_chr"), default="full")
    parser.add_argument("--skeleton", choices=("contiguous", "msu"), default="contiguous")
    parser.add_argument("--coll-dir", type=Path, default=SHARED / "coll")
    parser.add_argument("--clsb", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--spanning", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--outgroup-recovery", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--min-block-columns", type=int, default=120)
    parser.add_argument("--block-atom-order", choices=("medoid", "reference"), default="medoid")
    parser.add_argument("--stability-run-dir", type=Path, default=None)
    parser.add_argument("--stability-export-dir", type=Path, default=None)
    parser.add_argument("--check-determinism", action="store_true")
    parser.add_argument("--external-determinism", choices=("unknown", "exact", "failed"), default="unknown")
    parser.add_argument("--write-export", action="store_true")
    parser.add_argument("--out-dir", type=Path, default=None)
    parser.add_argument("--label", default="run")
    args = parser.parse_args(argv)

    rep = score_run(
        run_dir=args.run_dir,
        export_dir=args.export_dir,
        panel=args.panel,
        skeleton=args.skeleton,
        coll_dir=args.coll_dir,
        use_clsb=args.clsb,
        use_spanning=args.spanning,
        outgroup_recovery=args.outgroup_recovery,
        min_block_columns=args.min_block_columns,
        block_atom_order=args.block_atom_order,
        stability_run_dir=args.stability_run_dir,
        stability_export_dir=args.stability_export_dir,
        check_determinism=args.check_determinism,
        external_determinism=args.external_determinism,
        write_export=args.write_export,
        out_dir=args.out_dir,
        label=args.label,
    )
    sc = rep["scores"]
    print(
        f"[{rep['label']}] {rep['status']} | RI_100={sc['RI_100']:.2f} "
        f"(raw={sc['RI_raw']:.2f}/{sc['RI_max']:.0f}) | native={sc['native_100']:.2f} | "
        f"D1={sc['D1']:.2f} D2={sc['D2']:.2f} D3={sc['D3']:.2f} D4={sc['D4']:.2f} D5={sc['D5']:.2f}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
