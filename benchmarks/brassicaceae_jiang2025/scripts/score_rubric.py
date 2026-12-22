#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Pipeline-agnostic scoring rubric (brassicaceae_jiang2025_v1.0 + RI_100) for
the Jiang et al. (2025) Nature Communications Brassicaceae ancestral karyotype
benchmark (expanded34_nuclear primary + expanded26_nuclear diploid core).

Supports both native PANCAKE multigenome directories (with or without --ploidy)
and resolution-independent external comparison bundles (``--export-dir``).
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

csv.field_size_limit(sys.maxsize)
from pathlib import Path
from types import SimpleNamespace
from typing import Any

REPO = Path(__file__).resolve().parents[4]
BENCH = Path(__file__).resolve().parents[1]
INPUTS = BENCH / "inputs"
CACHE = REPO / "data/_cache/brassicaceae_jiang2025"
REF_DIR = CACHE / "jiang2025_reference"
ALIAS_BED_DIR = REPO / "examples/03_ack_panel/inputs/beds"

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
if str(BENCH / "scripts") not in sys.path:
    sys.path.insert(0, str(BENCH / "scripts"))

from evaluate_structure import (  # noqa: E402
    build_alias_crosswalk,
    load_reference_genes,
    resolve_reference_nodes,
)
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

RUBRIC_VERSION = "brassicaceae_jiang2025_v1.0"
REF_ANCESTORS = ("ACBK", "AKI", "tAKI", "AKII", "preAKII")
PREAKII_DESCENDANT_CHRS = frozenset({"1", "2", "3", "4", "5", "7"})
WINDOW_SIZE_GENES = 100

PANEL_META = {
    "expanded34": {
        "tree": "tree_expanded34_nuclear.nwk",
        "ploidy": "ploidy_expanded34_nuclear.tsv",
        "beds_dedup": CACHE / "expanded34/beds_dedup",
        "beds_raw": CACHE / "expanded34/beds_raw",
        "coll_dir": CACHE / "expanded34/coll_dedup",
    },
    "expanded29": {
        "tree": "tree_expanded29_nuclear.nwk",
        "ploidy": "ploidy_expanded29_nuclear.tsv",
        "beds_dedup": CACHE / "expanded29/beds_dedup",
        "beds_raw": CACHE / "expanded29/beds_raw",
        "coll_dir": CACHE / "expanded29/coll_dedup",
    },
    "expanded26": {
        "tree": "tree_expanded26_nuclear.nwk",
        "ploidy": "ploidy_expanded26_nuclear.tsv",
        "beds_dedup": CACHE / "expanded26/beds_dedup",
        "beds_raw": CACHE / "expanded26/beds_raw",
        "coll_dir": CACHE / "expanded26/coll_dedup",
    },
}

CORE24_DIPLOIDS: tuple[str, ...] = (
    "Aethionema_arabicum",
    "Arabidopsis_arenosa",
    "Arabidopsis_halleri",
    "Arabidopsis_lyrata",
    "Arabidopsis_thaliana",
    "Arabis_alpina",
    "Boechera_divaricarpa",
    "Boechera_stricta",
    "Camelina_hispida",
    "Camelina_laxa",
    "Camelina_neglecta",
    "Capsella_rubella",
    "Cardamine_hirsuta",
    "Crucihimalaya_lasiocarpa",
    "Crucihimalaya_wallichii",
    "Draba_nivalis",
    "Erysimum_cheiranthoides",
    "Eutrema_salsugineum",
    "Isatis_indigotica",
    "Megadenia_pygmaea",
    "Meniocus_linifolius",
    "Schrenkiella_parvula",
    "Tetracme_quadricornis",
    "Thlaspi_arvense",
)

EXPECTED_MIN_CHROM_DIPLOIDS: dict[str, int] = {
    "Arabidopsis_thaliana": 5,
    "Arabidopsis_lyrata": 7,
    "Arabidopsis_halleri": 7,
    "Arabidopsis_arenosa": 7,
    "Capsella_rubella": 7,
    "Cardamine_hirsuta": 7,
    "Boechera_stricta": 6,
    "Erysimum_cheiranthoides": 7,
    "Thlaspi_arvense": 6,
    "Eutrema_salsugineum": 6,
    "Isatis_indigotica": 6,
    "Schrenkiella_parvula": 6,
    "Megadenia_pygmaea": 5,
    "Arabis_alpina": 7,
    "Draba_nivalis": 7,
    "Aethionema_arabicum": 9,
}

# Brassicaceae post-ACBK polyploids (all descendants of ACBK!)
ACBK_POLYPLOIDS: tuple[str, ...] = (
    "Heliophila_variabilis",
    "Arabidopsis_suecica",
    "Armoracia_rusticana",
    "Camelina_sativa",
    "Cardamine_enshiensis",
    "Cardamine_occulta",
    "Lepidium_didymum",
)

# Jiang 2025 phylogenetic/ACBK1..8.csv -> alias code -> lineage
CSV_PREFIX_TO_CODE: dict[str, str] = {
    "Cne": "cne1s",
    "Cla": "cla1s",
    "Bst": "bst1s",
    "Tar": "tar1s",
    "Iind": "iin1s",
    "Esal": "esa1s",
    "Mpyg": "mpy1s",
}
CODE_LINEAGE: dict[str, str] = {
    "cne1s": "Camelinodae",
    "cla1s": "Camelinodae",
    "bst1s": "Camelinodae",
    "tar1s": "Brassicodae",
    "iin1s": "Brassicodae",
    "esa1s": "Brassicodae",
    "mpy1s": "Heliophilodae",
}

# tAKI chromosome pairs that MUST be separated in tAKI (prior to A. thaliana n=8 -> n=5 reductions)
TAKI_SEPARATION_PAIRS: tuple[tuple[str, str], ...] = (
    ("1", "6"),  # Ath Chr1 EEJ (tAKI 1 + 6)
    ("3", "5"),  # Ath Chr2/3 RCT (tAKI 3 / 5)
    ("3", "4"),  # Ath Chr2 EEJ (tAKI 3/5 + 4)
    ("4", "5"),  # Ath Chr2/3 separation
    ("2", "7"),  # Ath Chr4/5 RCT (tAKI 2 / 7)
    ("7", "8"),  # Ath Chr5 EEJ (tAKI 2/7 + 8)
)


def _scale_range(value: float, lo: float, hi: float) -> float:
    if hi <= lo:
        return 1.0 if value >= hi else 0.0
    return max(0.0, min(1.0, (value - lo) / (hi - lo)))


def _band_score(count: int, lo: int, hi: int, decay: float = 0.05) -> float:
    if lo <= count <= hi:
        return 1.0
    if count <= 0:
        return 0.0
    if count < lo:
        return max(0.0, count / lo)
    return math.exp(-decay * (count - hi))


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
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _augment_crosswalk_with_strand_overlap(
    crosswalk: dict[tuple[str, str], tuple[str, str]],
    bed_dir: Path,
) -> dict[tuple[str, str], tuple[str, str]]:
    """Augment exact-coord alias crosswalk with strict same-chromosome,
    same-strand unique physical interval overlap for Jiang 2025 mRNA-vs-CDS
    reference species (chi2s = Cardamine_hirsuta, cru1s = Capsella_rubella)."""
    augmented = dict(crosswalk)
    specs = (
        ("chi2s", "Cardamine_hirsuta", REF_DIR / "ancestors/AKI/chi2s.gff"),
        ("cru1s", "Capsella_rubella", REF_DIR / "ancestors/tAKI/cru1s.gff"),
    )
    for code, genome, gff_path in specs:
        bed_path = bed_dir / f"{genome}.bed"
        if not bed_path.is_file() or not gff_path.is_file():
            continue
        bed_by_chr: dict[str, list[tuple[int, int, str, str]]] = defaultdict(list)
        for r in read_tsv(bed_path):
            bed_by_chr[str(r["chr"])].append((int(r["start"]), int(r["end"]), str(r["strand"]), str(r["gene_id"])))
        for lst in bed_by_chr.values():
            lst.sort()

        gff_by_chr: dict[str, list[tuple[int, int, str, str]]] = defaultdict(list)
        with gff_path.open(encoding="utf-8") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 7:
                    gff_by_chr[f[0]].append((int(f[2]), int(f[3]), f[4], f[1]))

        # Strict 1-to-1 chromosome bijection requiring >=50 strand-matched overlaps in first 300 genes
        chr_map: dict[str, str] = {}
        used_bchrs: set[str] = set()
        candidates: list[tuple[int, str, str]] = []
        for gchr, grows in gff_by_chr.items():
            if len(grows) < 50:
                continue
            sample = grows[:300]
            for bchr, brows in bed_by_chr.items():
                bstarts = [x[0] for x in brows]
                hits = 0
                for gs, ge, gst, _ in sample:
                    idx = bisect.bisect_right(bstarts, ge) - 1
                    for k in range(max(0, idx - 3), min(len(brows), idx + 2)):
                        bs, be, bst, _ = brows[k]
                        if bst == gst and min(ge, be) - max(gs, bs) > 0:
                            hits += 1
                            break
                if hits >= 50:
                    candidates.append((hits, gchr, bchr))
        for _, gchr, bchr in sorted(candidates, reverse=True):
            if gchr not in chr_map and bchr not in used_bchrs:
                chr_map[gchr] = bchr
                used_bchrs.add(bchr)

        for gchr, bchr in chr_map.items():
            brows = bed_by_chr[bchr]
            bstarts = [x[0] for x in brows]
            for gs, ge, gst, alias in gff_by_chr[gchr]:
                key = (code, alias)
                if key in augmented:
                    continue
                idx = bisect.bisect_right(bstarts, ge) - 1
                ov_cands: list[tuple[int, str]] = []
                for k in range(max(0, idx - 5), min(len(brows), idx + 2)):
                    bs, be, bst, gid = brows[k]
                    if bst != gst:
                        continue
                    ov = min(ge, be) - max(gs, bs)
                    if ov > 0:
                        ov_cands.append((ov, gid))
                if ov_cands:
                    ov_cands.sort(reverse=True)
                    if len(ov_cands) == 1 or ov_cands[0][0] > ov_cands[1][0]:
                        augmented[key] = (genome, ov_cands[0][1])
    return augmented


def load_reference(panel: str = "expanded34") -> dict[str, Any]:
    """Load Jiang et al. (2025) 5 ancestral structures, 100-gene marker windows,
    core-24 diploid BEDs, polyploid BEDs, and 3-lineage ortholog matrix."""
    pmeta = PANEL_META[panel]
    bed_dir = pmeta["beds_dedup"]
    raw_bed_dir = pmeta["beds_raw"]

    crosswalk, mapping_status = build_alias_crosswalk(REF_DIR, ALIAS_BED_DIR, bed_dir, raw_bed_dir)
    crosswalk = _augment_crosswalk_with_strand_overlap(crosswalk, bed_dir)

    # 1. Core-24 diploid beds & polyploid beds
    diploid_gene_chr: dict[str, dict[str, str]] = {}
    for sp in CORE24_DIPLOIDS:
        p = bed_dir / f"{sp}.bed"
        if p.is_file():
            diploid_gene_chr[sp] = {str(r["gene_id"]): str(r["chr"]) for r in read_tsv(p)}

    polyploid_genes: dict[str, set[str]] = {}
    for sp in ACBK_POLYPLOIDS:
        p = bed_dir / f"{sp}.bed"
        if p.is_file():
            polyploid_genes[sp] = {str(r["gene_id"]) for r in read_tsv(p)}

    # 2. 3-lineage ortholog rows from Jiang 2025 phylogenetic/ACBK1..8.csv
    three_lineage_rows: list[dict[str, list[tuple[str, str]]]] = []
    phylo_dir = REF_DIR / "phylogenetic"
    for idx in range(1, 9):
        csv_path = phylo_dir / f"ACBK{idx}.csv"
        if not csv_path.is_file():
            continue
        with csv_path.open(encoding="utf-8", newline="") as fh:
            for row in csv.reader(fh):
                by_lineage: dict[str, list[tuple[str, str]]] = defaultdict(list)
                for cell in row:
                    cell = cell.strip()
                    if not cell or cell == ".":
                        continue
                    parts = cell.split("-")
                    if len(parts) != 3:
                        continue
                    pref, ch, num = parts
                    code = CSV_PREFIX_TO_CODE.get(pref)
                    if not code or not num.isdigit():
                        continue
                    alias = f"{code}{ch}g{int(num):05d}"
                    mapped = crosswalk.get((code, alias))
                    if mapped is not None:
                        by_lineage[CODE_LINEAGE[code]].append(mapped)
                if len(by_lineage) == 3:
                    three_lineage_rows.append(dict(by_lineage))

    # 3. Five Jiang 2025 reference ancestors + 100-gene contiguous marker windows
    ref_genes_by_anc: dict[str, list[dict[str, Any]]] = {}
    windows_by_anc: dict[str, dict[str, dict[str, Any]]] = {}
    adjs_by_anc: dict[str, dict[str, Any]] = {}

    for anc in REF_ANCESTORS:
        raw_genes = load_reference_genes(anc, REF_DIR, crosswalk, mapping_status)
        if anc == "preAKII":
            raw_genes = [g for g in raw_genes if str(g["reference_chr"]) in PREAKII_DESCENDANT_CHRS]
        mappable = [g for g in raw_genes if g["current_gene"] is not None]
        ref_genes_by_anc[anc] = mappable

        by_chr: dict[str, list[dict[str, Any]]] = defaultdict(list)
        for g in mappable:
            by_chr[str(g["reference_chr"])].append(g)

        win_map: dict[str, dict[str, Any]] = {}
        cert_signed: set = set()
        cert_unsigned: set[frozenset[str]] = set()
        for rchr in sorted(by_chr, key=_chr_sort_key):
            glist = sorted(by_chr[rchr], key=lambda x: x["reference_order"])
            chr_wins: list[str] = []
            for start_i in range(0, len(glist), WINDOW_SIZE_GENES):
                chunk = glist[start_i : start_i + WINDOW_SIZE_GENES]
                if len(chunk) < 20:
                    continue
                wid = f"{anc}_C{rchr}_W{start_i // WINDOW_SIZE_GENES:03d}"
                win_map[wid] = {
                    "ref_chr": rchr,
                    "genes": [(int(g["reference_order"]), g["current_gene"]) for g in chunk],
                }
                chr_wins.append(wid)
            for w1, w2 in zip(chr_wins, chr_wins[1:]):
                e1 = (w1, "t")
                e2 = (w2, "h")
                cert_signed.add(canonical_directed_adjacency(e1, e2))
                cert_unsigned.add(frozenset((w1, w2)))
        windows_by_anc[anc] = win_map
        adjs_by_anc[anc] = {
            "cert_signed": cert_signed,
            "cert_unsigned": cert_unsigned,
        }

    return {
        "panel": panel,
        "diploid_gene_chr": diploid_gene_chr,
        "polyploid_genes": polyploid_genes,
        "three_lineage_rows": three_lineage_rows,
        "ref_genes_by_anc": ref_genes_by_anc,
        "windows_by_anc": windows_by_anc,
        "adjs_by_anc": adjs_by_anc,
    }


def export_standard_bundle(result: Any, run_dir: Path, out_dir: Path, root_node: str = "N07") -> None:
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
        json.dumps(
            {
                "schema_version": "common_karyotype_v1",
                "root_node": root_node,
                "tree_newick": getattr(result, "tree_newick", ""),
                "nodes": anc_nodes,
            },
            indent=2,
        )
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


def _to_newick(node: TreeNode) -> str:
    if node.is_leaf():
        return node.name
    return "(" + ",".join(_to_newick(ch) for ch in node.children) + ")" + (node.name or "")


def load_standard_bundle(export_dir: Path, panel: str) -> tuple[Any, dict[tuple[str, str], list[dict]], dict[str, dict[str, int]]]:
    """Load pipeline-agnostic 4-file common comparison bundle with exact D1-D4 round-trip."""
    anc_payload = json.loads((export_dir / "ancestral_karyotype.json").read_text(encoding="utf-8"))
    tree_newick = str(anc_payload.get("tree_newick") or "").strip()
    if not tree_newick:
        raw_tree = (INPUTS / PANEL_META[panel]["tree"]).read_text(encoding="utf-8").strip()
        tree_newick = _to_newick(TreeNode.from_newick(raw_tree).ensure_node_names()) + ";"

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
        tree_newick=tree_newick,
        nodes=nodes_dict,
        nodes_result=SimpleNamespace(nodes=state_dict),
        branches=tuple(branches),
        msus=msus,
    )
    gene_occ, atom_rank = load_model_gene_occurrences(result, export_dir)
    return result, gene_occ, atom_rank


def _result_digest(result: Any, ref_nodes: dict[str, tuple[str, str]]) -> str:
    payload = {}
    for anc in REF_ANCESTORS:
        nid = ref_nodes[anc][0]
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
            payload[anc] = norm
        else:
            norm = sorted(
                min(list(ch.msu_order), list(reversed(ch.msu_order)))
                for ch in result.nodes[nid].chromosomes
            )
            payload[anc] = norm
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode("utf-8")).hexdigest()


def _reconstruct_pancake(
    run_dir: Path,
    *,
    panel: str,
    skeleton: str = "contiguous",
    use_ploidy: bool = True,
    use_clsb: bool = True,
    use_spanning: bool = True,
    outgroup_recovery: bool = False,
    min_block_columns: int = 120,
    block_atom_order: str = "medoid",
) -> Any:
    pmeta = PANEL_META[panel]
    tree_text = (INPUTS / pmeta["tree"]).read_text(encoding="utf-8").strip()
    ploidy_path = (INPUTS / pmeta["ploidy"]) if use_ploidy else None
    if skeleton == "msu":
        return reconstruct_multigenome_karyotypes(
            run_dir,
            tree_newick=tree_text,
            ploidy_path=ploidy_path,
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
        spanning_coll_dir=(pmeta["coll_dir"] if use_spanning else None),
    )


def _node_maps(
    result: Any,
    anc_name: str,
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

    ref_gene_to_block: dict[tuple[str, str], str] = {}
    ref_gene_to_car: dict[tuple[str, str], str] = {}
    for g in ref["ref_genes_by_anc"][anc_name]:
        key = g["current_gene"]
        if key is None or key in ref_gene_to_block:
            continue
        bid = gene_to_placed_block(key[0], key[1])
        if bid != "unknown":
            ref_gene_to_block[key] = bid
            ref_gene_to_car[key] = block_to_car[bid]

    return {
        "node_id": node_id,
        "block_to_car": block_to_car,
        "node_blocks": node_blocks,
        "gene_to_placed_block": gene_to_placed_block,
        "ref_gene_to_block": ref_gene_to_block,
        "ref_gene_to_car": ref_gene_to_car,
    }


def _evaluate_window_d3_node(
    result: Any,
    *,
    anc_name: str,
    ref: dict[str, Any],
    gene_occ: dict[tuple[str, str], list[dict[str, Any]]],
    nmap: dict[str, Any],
    atom_rank: dict[str, dict[str, int]],
) -> dict[str, Any]:
    """Resolution-independent 100-gene reference-window directed adjacency & orientation."""
    node_id = nmap["node_id"]
    node = result.nodes[node_id]
    state = result.nodes_result.nodes[node_id]
    oriented = list(getattr(state, "oriented_chromosomes", ()) or ())
    is_directed = bool(oriented)
    block_to_car = nmap["block_to_car"]
    ref_gene_to_block = nmap["ref_gene_to_block"]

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

    def _gene_car_positions(key: tuple[str, str], cid: str) -> list[float]:
        gb = ref_gene_to_block.get(key)
        if gb is None or block_to_car.get(gb) != cid:
            return []
        frame = block_frames.get((cid, gb))
        if frame is None:
            return []
        block_idx, block_ori, n_atoms = frame
        pts: list[float] = []
        for occ in gene_occ.get(key, ()):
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
            pts.append(block_idx + within)
        return pts

    win_map = ref["windows_by_anc"][anc_name]
    positions_by_win: dict[str, dict[str, Any]] = {}
    for wid, winfo in win_map.items():
        c_votes: Counter[str] = Counter()
        for _, key in winfo["genes"]:
            gb = ref_gene_to_block.get(key)
            if gb is not None:
                c_votes[block_to_car[gb]] += 1
        if not c_votes:
            continue
        dom_car, dom_n = c_votes.most_common(1)[0]
        if dom_n / sum(c_votes.values()) < 0.5:
            continue
        obs_pts: list[tuple[float, float]] = []
        for ref_ord, key in winfo["genes"]:
            for p in _gene_car_positions(key, dom_car):
                obs_pts.append((float(ref_ord), p))
        if not obs_pts:
            continue
        uniq = sorted(set(obs_pts))
        dir_votes: Counter[str] = Counter()
        for (x1, p1), (x2, p2) in zip(uniq, uniq[1:]):
            if x1 == x2 or p1 == p2:
                continue
            dir_votes["+" if (x2 - x1) * (p2 - p1) > 0 else "-"] += 1
        ori = "unknown"
        if is_directed and dir_votes:
            top_o, top_n = dir_votes.most_common(1)[0]
            if top_n > sum(dir_votes.values()) / 2:
                ori = top_o
        positions_by_win[wid] = {
            "car_id": dom_car,
            "pos": statistics.median(p for _, p in obs_pts),
            "ori": ori,
        }

    by_car: dict[str, list[tuple[float, str, str]]] = defaultdict(list)
    for wid, info in positions_by_win.items():
        by_car[info["car_id"]].append((info["pos"], wid, info["ori"]))

    model_signed: set = set()
    model_unsigned: set[frozenset[str]] = set()
    for cseq in by_car.values():
        cseq.sort(key=lambda x: (x[0], x[1]))
        for (_, w1, o1), (_, w2, o2) in zip(cseq, cseq[1:]):
            if w1 == w2:
                continue
            model_unsigned.add(frozenset((w1, w2)))
            if is_directed and o1 in {"+", "-"} and o2 in {"+", "-"}:
                e1 = (w1, "t" if o1 == "+" else "h")
                e2 = (w2, "h" if o2 == "+" else "t")
                model_signed.add(canonical_directed_adjacency(e1, e2))

    cert_signed = ref["adjs_by_anc"][anc_name]["cert_signed"]
    mapped_cert = {
        (e1, e2)
        for e1, e2 in cert_signed
        if e1[0] in positions_by_win and e2[0] in positions_by_win
    }
    mapped_cert_unsigned = {frozenset((e1[0], e2[0])) for e1, e2 in mapped_cert}
    cert_cov = len(mapped_cert) / len(cert_signed) if cert_signed else 0.0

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
        if len({win_map[w]["ref_chr"] for w in u if w in win_map}) == 1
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
        "same_ref_chr_precision": round(same_chr_prec, 6),
    }


def _evaluate_d5_stability(
    node_maps_primary: dict[str, dict[str, Any]],
    node_maps_sub: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    per_anc: dict[str, float] = {}
    for anc in REF_ANCESTORS:
        m1 = node_maps_primary.get(anc)
        m2 = node_maps_sub.get(anc)
        if not m1 or not m2:
            continue
        shared = sorted(set(m1["ref_gene_to_car"]) & set(m2["ref_gene_to_car"]))
        if len(shared) < 100:
            continue
        y1 = [m1["ref_gene_to_car"][g] for g in shared]
        y2 = [m2["ref_gene_to_car"][g] for g in shared]
        per_anc[anc] = round(compute_partition_clustering(y1, y2)["ari"], 6)
    mean_ari = statistics.mean(per_anc.values()) if per_anc else 0.0
    return {"mean_ari": round(mean_ari, 6), "per_anc_ari": per_anc}


def score_run(
    *,
    run_dir: Path | None = None,
    export_dir: Path | None = None,
    panel: str = "expanded34",
    skeleton: str = "contiguous",
    use_ploidy: bool = True,
    use_clsb: bool = True,
    use_spanning: bool = True,
    outgroup_recovery: bool = False,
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
        ref = load_reference(panel)

    if export_dir is not None:
        result, gene_occ, atom_rank = load_standard_bundle(export_dir, panel=panel)
        skel_label = "external_bundle"
        atom_ord_label = "not_applicable"
    else:
        assert run_dir is not None
        result = _reconstruct_pancake(
            run_dir,
            panel=panel,
            skeleton=skeleton,
            use_ploidy=use_ploidy,
            use_clsb=use_clsb,
            use_spanning=use_spanning,
            outgroup_recovery=outgroup_recovery,
            min_block_columns=min_block_columns,
            block_atom_order=block_atom_order,
        )
        gene_occ, atom_rank = load_model_gene_occurrences(result, run_dir)
        skel_label = skeleton
        atom_ord_label = block_atom_order

    ref_nodes, _ = resolve_reference_nodes(result.tree_newick)
    if write_export and out_dir is not None and run_dir is not None:
        export_standard_bundle(result, run_dir, out_dir / "standard_export", root_node=ref_nodes["ACBK"][0])

    node_maps = {
        anc: _node_maps(result, anc, ref_nodes[anc][0], ref, gene_occ)
        for anc in REF_ANCESTORS
        if ref_nodes[anc][0] in result.nodes
    }

    # --- Gate 0 ---
    g1_nodes: dict[str, dict[str, Any]] = {}
    g1_pass = True
    for anc in REF_ANCESTORS:
        nid, scope = ref_nodes[anc]
        if nid not in result.nodes:
            g1_nodes[anc] = {"node_id": nid, "scope": scope, "present": False, "pass": False}
            g1_pass = False
            continue
        state = result.nodes_result.nodes.get(nid) if getattr(result, "nodes_result", None) else None
        inv = check_node_graph_invariants(state, result.nodes[nid]).to_dict() if state else {}
        mode = str(inv.get("mode") or ("directed" if getattr(state, "oriented_chromosomes", ()) else "undirected"))
        n_dup = int(inv.get("n_car_block_duplicates", 0))
        n_mis = int(inv.get("n_state_view_block_mismatch", 0))
        ok = (mode == "directed") and (n_dup == 0) and (n_mis == 0)
        g1_nodes[anc] = {
            "node_id": nid,
            "scope": scope,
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
    for sp, exp_min in EXPECTED_MIN_CHROM_DIPLOIDS.items():
        obs = len(result.nodes[sp].chromosomes) if sp in result.nodes else 0
        g2_obs[sp] = obs
        if obs < exp_min:
            g2_pass = False

    acbk_map = node_maps["ACBK"]
    acbk_ref_genes = ref["ref_genes_by_anc"]["ACBK"]
    acbk_cov = sum(1 for g in acbk_ref_genes if g["current_gene"] in acbk_map["ref_gene_to_car"]) / len(acbk_ref_genes)
    g3_pass = acbk_cov >= 0.50
    gate0_pass = g1_pass and g2_pass and g3_pass

    # --- D1: Core-24 Diploid Block Purity (12, excluded in RI_100) + 3-Lineage Co-assignment (8) ---
    block_sp_chr: dict[str, dict[str, Counter[str]]] = defaultdict(lambda: defaultdict(Counter))
    for sp, gmap in ref["diploid_gene_chr"].items():
        if sp not in result.nodes:
            continue
        for gid, ch in gmap.items():
            bid = acbk_map["gene_to_placed_block"](sp, gid)
            if bid != "unknown":
                block_sp_chr[bid][sp][ch] += 1
    pur_n = pur_d = 0
    for sp_map in block_sp_chr.values():
        for cv in sp_map.values():
            t = sum(cv.values())
            if t > 0:
                pur_n += cv.most_common(1)[0][1]
                pur_d += t
    core24_purity = pur_n / pur_d if pur_d > 0 else 0.0
    d1_1 = 12.0 * _scale_range(core24_purity, 0.85, 0.99)

    cross_same = cross_tot = cross_total_pairs = 0
    for by_lineage in ref["three_lineage_rows"]:
        lin_all: dict[str, int] = {}
        lin_cars: dict[str, list[str]] = defaultdict(list)
        for lin, pairs in by_lineage.items():
            lin_all[lin] = len(pairs)
            for sp, gid in pairs:
                bid = acbk_map["gene_to_placed_block"](sp, gid)
                if bid != "unknown":
                    lin_cars[lin].append(acbk_map["block_to_car"][bid])
        for l1, l2 in itertools.combinations(sorted(lin_all), 2):
            cross_total_pairs += lin_all[l1] * lin_all[l2]
        for l1, l2 in itertools.combinations(sorted(lin_cars), 2):
            for c1 in lin_cars[l1]:
                for c2 in lin_cars[l2]:
                    cross_tot += 1
                    if c1 == c2:
                        cross_same += 1
    three_lin_mapped = cross_same / cross_tot if cross_tot > 0 else 0.0
    three_lin_total = cross_same / cross_total_pairs if cross_total_pairs > 0 else 0.0
    d1_2 = 8.0 * (0.60 * three_lin_mapped + 0.40 * min(1.0, three_lin_total / 0.40))
    d1_score = d1_1 + d1_2

    # --- D2: Five-Ancestor Partition Fidelity (25 pts) ---
    partition_by_anc: dict[str, dict[str, Any]] = {}
    for anc in REF_ANCESTORS:
        nmap = node_maps[anc]
        rgenes = ref["ref_genes_by_anc"][anc]
        y_true, y_pred = [], []
        chr_cars: dict[str, Counter[str]] = defaultdict(Counter)
        car_chrs: dict[str, Counter[str]] = defaultdict(Counter)
        for g in rgenes:
            cid = nmap["ref_gene_to_car"].get(g["current_gene"])
            if cid is None:
                continue
            rchr = str(g["reference_chr"])
            y_true.append(rchr)
            y_pred.append(cid)
            chr_cars[rchr][cid] += 1
            car_chrs[cid][rchr] += 1
        cl = compute_partition_clustering(y_true, y_pred)
        cohs = [cv.most_common(1)[0][1] / sum(cv.values()) for cv in chr_cars.values() if sum(cv.values()) >= 20]
        mean_coh = statistics.mean(cohs) if cohs else 0.0
        car_pur = (
            sum(cv.most_common(1)[0][1] for cv in car_chrs.values())
            / max(1, sum(sum(cv.values()) for cv in car_chrs.values()))
        )
        cov_a = len(y_true) / len(rgenes) if rgenes else 0.0
        cov_factor = min(1.0, cov_a / 0.55)
        unit = (0.50 * cl["ari"] + 0.30 * cl["v_measure"] + 0.20 * mean_coh) * cov_factor
        partition_by_anc[anc] = {
            "node_id": nmap["node_id"],
            "n_cars": len(result.nodes[nmap["node_id"]].chromosomes),
            "n_mapped_genes": len(y_true),
            "n_mappable_ref_genes": len(rgenes),
            "coverage": round(cov_a, 6),
            "ari": round(cl["ari"], 6),
            "v_measure": round(cl["v_measure"], 6),
            "cohesion": round(mean_coh, 6),
            "car_purity": round(car_pur, 6),
            "unit": round(unit, 6),
            "chr_dom_car": {
                rchr: cv.most_common(1)[0][0]
                for rchr, cv in sorted(chr_cars.items(), key=lambda kv: _chr_sort_key(kv[0]))
                if sum(cv.values()) >= 50
            },
            "chr_cohesion": {
                rchr: round(cv.most_common(1)[0][1] / sum(cv.values()), 4)
                for rchr, cv in sorted(chr_cars.items(), key=lambda kv: _chr_sort_key(kv[0]))
                if sum(cv.values()) >= 50
            },
        }

    d2_1 = 7.0 * partition_by_anc["ACBK"]["unit"]
    d2_2 = 7.0 * statistics.mean(partition_by_anc[a]["unit"] for a in ("AKI", "tAKI"))
    d2_3 = 7.0 * statistics.mean(partition_by_anc[a]["unit"] for a in ("AKII", "preAKII"))
    mean_car_pur = statistics.mean(partition_by_anc[a]["car_purity"] for a in REF_ANCESTORS)
    d2_4 = 4.0 * _scale_range(mean_car_pur, 0.85, 1.0)
    d2_score = d2_1 + d2_2 + d2_3 + d2_4

    # --- D3: Resolution-Independent 100-Gene Window Adjacency & Orientation (25 pts) ---
    d3_by_anc: dict[str, dict[str, Any]] = {}
    for anc in REF_ANCESTORS:
        d3_by_anc[anc] = _evaluate_window_d3_node(
            result,
            anc_name=anc,
            ref=ref,
            gene_occ=gene_occ,
            nmap=node_maps[anc],
            atom_rank=atom_rank,
        )
    mean_f1 = statistics.mean(d3_by_anc[a]["signed_f1"] for a in REF_ANCESTORS)
    mean_cov_d3 = statistics.mean(d3_by_anc[a]["cert_cov"] for a in REF_ANCESTORS)
    mean_ori = statistics.mean(d3_by_anc[a]["ori_concordance"] for a in REF_ANCESTORS)
    mean_safe = statistics.mean(d3_by_anc[a]["same_ref_chr_precision"] for a in REF_ANCESTORS)

    d3_1 = 12.0 * mean_f1 * min(1.0, mean_cov_d3 / 0.55)
    d3_2 = 5.0 * mean_ori
    d3_3 = 8.0 * _scale_range(mean_safe, 0.80, 1.0)
    d3_score = d3_1 + d3_2 + d3_3

    # --- D4: Brassicaceae Landmarks, Outgroup Isolation & Polyploid Resilience (20 pts) ---
    # D4.1 (8 pts): ACBK 8 distinct chromosomes (zero Gynandropsis chimeric merge like 3+6) + cohesion
    acbk_dom = partition_by_anc["ACBK"]["chr_dom_car"]
    acbk_distinct = len(set(acbk_dom.values())) / 8.0
    acbk_chr_coh = partition_by_anc["ACBK"]["cohesion"]
    acbk_no_chimera = 1.0 if len(set(acbk_dom.values())) == len(acbk_dom) == 8 else acbk_distinct
    d4_1 = 8.0 * (0.50 * acbk_no_chimera + 0.50 * acbk_chr_coh)

    # D4.2 (6 pts): AKII 7 distinct chromosomes + tAKI 6 pre-A.thaliana separation landmarks
    akii_dom = partition_by_anc["AKII"]["chr_dom_car"]
    akii_distinct = len(set(akii_dom.values())) / 7.0
    akii_coh = partition_by_anc["AKII"]["cohesion"]
    taki_dom = partition_by_anc["tAKI"]["chr_dom_car"]
    taki_sep_hits = {
        f"{a}-{b}": (a in taki_dom and b in taki_dom and taki_dom[a] != taki_dom[b])
        for a, b in TAKI_SEPARATION_PAIRS
    }
    taki_sep_rate = sum(taki_sep_hits.values()) / len(TAKI_SEPARATION_PAIRS)
    d4_2 = 6.0 * (0.25 * akii_distinct + 0.25 * akii_coh + 0.50 * taki_sep_rate)

    # D4.3 (6 pts): Polyploid & scaffold resilience (core ACBK/AKI/AKII purity + polyploid gene placement in ACBK)
    core3_pur = statistics.mean(partition_by_anc[a]["car_purity"] for a in ("ACBK", "AKI", "AKII"))
    poly_covs: dict[str, float] = {}
    for sp, gset in ref["polyploid_genes"].items():
        if sp not in result.nodes or not gset:
            continue
        placed = sum(1 for gid in gset if acbk_map["gene_to_placed_block"](sp, gid) != "unknown")
        poly_covs[sp] = round(placed / len(gset), 6)
    mean_poly_cov = statistics.mean(poly_covs.values()) if poly_covs else 0.0
    d4_3 = 6.0 * (0.60 * _scale_range(core3_pur, 0.85, 0.995) + 0.40 * min(1.0, mean_poly_cov / 0.50))
    d4_score = d4_1 + d4_2 + d4_3

    # --- D5: Substantial CAR Cohesion & Band (4) + 34g vs 26g Stability (4) + Determinism (2) ---
    sub_shares: dict[str, float] = {}
    band_scores: dict[str, float] = {}
    band_scores_ns: dict[str, float] = {}
    n_cars_ns: dict[str, int] = {}
    _blk_sz = {
        str(m["msu_id"]): max(1, int(round(float(m.get("ref_columns") or len(m.get("atom_ids") or ()) or 1))))
        for m in result.msus
    }
    for anc in REF_ANCESTORS:
        nmap = node_maps[anc]
        ccnt = Counter(nmap["ref_gene_to_car"].values())
        tot = sum(ccnt.values())
        sub = sum(v for v in ccnt.values() if v >= 50)
        sub_shares[anc] = sub / tot if tot > 0 else 0.0
        band_scores[anc] = _band_score(partition_by_anc[anc]["n_cars"], 7, 16)
        nid_anc = nmap["node_id"]
        ns_c = sum(
            1 for ch in result.nodes[nid_anc].chromosomes if sum(_blk_sz.get(str(b), 1) for b in ch.msu_order) >= 2
        )
        n_cars_ns[anc] = ns_c
        band_scores_ns[anc] = _band_score(ns_c, 7, 16)
    mean_sub_share = statistics.mean(sub_shares.values())
    mean_band = statistics.mean(band_scores.values())
    mean_band_ns = statistics.mean(band_scores_ns.values())
    d5_1 = 4.0 * (0.50 * mean_band + 0.50 * mean_sub_share)
    d5_1_ns = 4.0 * (0.50 * mean_band_ns + 0.50 * mean_sub_share)

    d5_2_evaluated = False
    d5_2 = 0.0
    stability_detail: dict[str, Any] = {"status": "not_evaluated"}
    if stability_export_dir is not None or stability_run_dir is not None:
        if stability_export_dir is not None:
            sub_res, sub_occ, _ = load_standard_bundle(stability_export_dir, panel="expanded26")
        else:
            assert stability_run_dir is not None
            sub_res = _reconstruct_pancake(
                stability_run_dir,
                panel="expanded26",
                skeleton=skeleton,
                use_ploidy=use_ploidy,
                use_clsb=use_clsb,
                use_spanning=use_spanning,
                outgroup_recovery=outgroup_recovery,
                min_block_columns=min_block_columns,
                block_atom_order=block_atom_order,
            )
            sub_occ, _ = load_model_gene_occurrences(sub_res, stability_run_dir)
        sub_ref_nodes, _ = resolve_reference_nodes(sub_res.tree_newick)
        sub_maps = {
            anc: _node_maps(sub_res, anc, sub_ref_nodes[anc][0], ref, sub_occ)
            for anc in REF_ANCESTORS
            if sub_ref_nodes[anc][0] in sub_res.nodes
        }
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
        h1 = _result_digest(result, ref_nodes)
        res2 = _reconstruct_pancake(
            run_dir,
            panel=panel,
            skeleton=skeleton,
            use_ploidy=use_ploidy,
            use_clsb=use_clsb,
            use_spanning=use_spanning,
            outgroup_recovery=outgroup_recovery,
            min_block_columns=min_block_columns,
            block_atom_order=block_atom_order,
        )
        h2 = _result_digest(res2, ref_nodes)
        d5_3_evaluated = True
        same = h1 == h2
        d5_3 = 2.0 if same else 0.0
        det_detail = {"status": "exact" if same else "mismatch", "digest_1": h1, "digest_2": h2}

    d5_score = d5_1 + d5_2 + d5_3
    missing_components: list[str] = []
    if panel == "expanded34" and not d5_2_evaluated:
        missing_components.append("D5_2_panel_drop_stability")
    if not d5_3_evaluated:
        missing_components.append("D5_3_determinism")
    rubric_complete = len(missing_components) == 0

    # Strict fixed full denominator (Hard Rule #4: never shrink RI_max on unknown)
    native_max = 100.0 if panel == "expanded34" else 96.0
    native_raw = d1_score + d2_score + d3_score + d4_score + d5_score
    native_100 = 100.0 * native_raw / native_max if native_max > 0 else 0.0

    ri_max = 88.0 if panel == "expanded34" else 84.0
    ri_raw = d1_2 + d2_score + d3_score + d4_score + d5_score
    ri_100 = 100.0 * ri_raw / ri_max if ri_max > 0 else 0.0
    ri_100_ns = 100.0 * (ri_raw - d5_1 + d5_1_ns) / ri_max if ri_max > 0 else 0.0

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
        "use_ploidy": use_ploidy,
        "block_atom_order": atom_ord_label,
        "status": run_status,
        "rubric_complete": rubric_complete,
        "missing_components": missing_components,
        "gate0": {
            "pass": gate0_pass,
            "G1_graph_invariants": {"pass": g1_pass, "nodes": g1_nodes},
            "G2_extant_chromosomes": {"pass": g2_pass, "observed": g2_obs},
            "G3_min_anchor_coverage": {"pass": g3_pass, "ACBK_mappable_coverage": round(acbk_cov, 6)},
        },
        "scores": {
            "D1": round(d1_score, 4),
            "D1_1_core24_diploid_purity": round(d1_1, 4),
            "D1_2_three_lineage_coassignment": round(d1_2, 4),
            "D2": round(d2_score, 4),
            "D2_1_acbk_partition": round(d2_1, 4),
            "D2_2_aki_taki_partition": round(d2_2, 4),
            "D2_3_akii_preakii_partition": round(d2_3, 4),
            "D2_4_false_merge_safety": round(d2_4, 4),
            "D3": round(d3_score, 4),
            "D3_1_window_signed_f1": round(d3_1, 4),
            "D3_2_orientation_fidelity": round(d3_2, 4),
            "D3_3_edge_safety": round(d3_3, 4),
            "D4": round(d4_score, 4),
            "D4_1_acbk_8chr_and_outgroup": round(d4_1, 4),
            "D4_2_akii_7chr_and_taki_sep": round(d4_2, 4),
            "D4_3_polyploid_resilience": round(d4_3, 4),
            "D5": round(d5_score, 4),
            "D5_1_car_cohesion_band": round(d5_1, 4),
            "D5_1_non_singleton": round(d5_1_ns, 4),
            "D5_2_panel_drop_stability": round(d5_2, 4) if d5_2_evaluated else None,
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
                "core24_diploid_purity": round(core24_purity, 6),
                "three_lineage_mapped": round(three_lin_mapped, 6),
                "three_lineage_total": round(three_lin_total, 6),
            },
            "D2": {
                "by_ancestor": partition_by_anc,
                "mean_car_purity": round(mean_car_pur, 6),
            },
            "D3": {
                "mean_signed_f1": round(mean_f1, 6),
                "mean_cert_cov": round(mean_cov_d3, 6),
                "mean_ori_concordance": round(mean_ori, 6),
                "mean_same_ref_chr_precision": round(mean_safe, 6),
                "by_ancestor": d3_by_anc,
            },
            "D4": {
                "acbk_distinct_dom_cars": len(set(acbk_dom.values())),
                "akii_distinct_dom_cars": len(set(akii_dom.values())),
                "taki_separation_hits": taki_sep_hits,
                "core3_car_purity": round(core3_pur, 6),
                "polyploid_acbk_coverage": poly_covs,
                "mean_polyploid_acbk_coverage": round(mean_poly_cov, 6),
            },
            "D5": {
                "sub_shares": {k: round(v, 6) for k, v in sub_shares.items()},
                "n_cars_non_singleton": n_cars_ns,
                "mean_sub_share": round(mean_sub_share, 6),
                "mean_band_score": round(mean_band, 6),
                "mean_band_score_non_singleton": round(mean_band_ns, 6),
                "stability_34_vs_26": stability_detail,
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
    parser.add_argument("--panel", choices=("expanded34", "expanded29", "expanded26"), default="expanded34")
    parser.add_argument("--skeleton", choices=("contiguous", "msu"), default="contiguous")
    parser.add_argument("--ploidy", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--clsb", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--spanning", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--outgroup-recovery", action=argparse.BooleanOptionalAction, default=False)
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
        use_ploidy=args.ploidy,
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
