#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Evaluate PANCAKE ancestral karyotype reconstructions on Damas et al. (2018)
Avian Ancestral Karyotypes (Genome Biology 19:155, doi:10.1186/s13059-018-1544-8).

Evaluation axes (strictly beyond CAR counts; truth-channel isolated):
1. Macrochromosome vs microchromosome retention & dropout across every ancestral
   chromosome (AVI1..28, 4A, Z + modern VGP microchromosomes 16, 25, 29..37),
   stratified into macro (>=20 Mbp), Damas micro (<20 Mbp), ultra-micro (<5 Mbp),
   and VGP-new microchromosomes.
2. Block & CAR purity, cross-clade ortholog co-assignment (Palaeognathae x
   Galloanserae x Neoaves), ARI / Homogeneity / Completeness / Cohesion, reported
   overall AND separately for macro vs microchromosomes.
3. Directed & undirected ancestral block adjacency recall and block-internal
   order/orientation fidelity against an independent RefSeq 1:1 gene-symbol
   multi-branch parsimony-certified reference (zero PANCAKE/DIAMOND leakage),
   plus strict graph invariant verification (`car_edge_mismatch == 0`).
4. Scaffold-genome auto-detection audit (`empirical_scaffold_genomes` vs true
   fragmented assemblies) and fragmented-vs-chromosome-level impact metrics.
5. Key avian evolutionary events from Damas et al. (2018):
   - AVI1 fission -> 1 + 1A at Eufalconimorphae (EUF)
   - AVI4 + AVI4A fusion on Gallus_gallus chr4
   - AVI2 fission on Meleagris_gallopavo (chr3 + chr6)
   - Falco_peregrinus (2n=50) & Melopsittacus_undulatus (2n=58) fusions
   - Intact microchromosomes AVI17, AVI19, AVI22 across AVI..ETF
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import math
import re
import statistics
import sys
from collections import Counter, defaultdict
import os
from pathlib import Path


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

REPO = Path(__file__).resolve().parents[4]
BENCH = Path(__file__).resolve().parents[1]
STORAGE_ROOT = _resolve_data_root()
AVIAN_CACHE = STORAGE_ROOT / "avian_damas2018"
SHARED_CACHE = STORAGE_ROOT / "shared_vertebrates"

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.ancestral import (  # noqa: E402
    KaryotypeConfig,
    canonical_directed_adjacency,
    reconstruct_contiguous_karyotypes,
)
from pancake.ancestral.legacy import reconstruct_legacy_msu_karyotypes  # noqa: E402
from pancake.sim.tree import TreeNode  # noqa: E402

# Damas et al. (2018) Fig S4 & Table 2 chromosome size classification (literal text labels!)
DAMAS_MACRO = {"1", "2", "3", "4", "5", "6", "7", "8", "9", "Z"}
DAMAS_MICRO = {
    "4A", "10", "11", "12", "13", "14", "15", "17", "18", "19", "20",
    "21", "22", "23", "24", "26", "27", "28",
}
DAMAS_ULTRA_MICRO = {"21", "22", "23", "24", "26", "27", "28"}
VGP_NEW_MICRO = {"16", "25", "29", "30", "31", "32", "33", "34", "35", "36", "37"}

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

POST_EUF_NODES = {"EUF", "PSI", "PAE", "PAR", "PPA", "ETF"}
PRE_EUF_NODES = {"AVI", "NEO", "NEA", "TAG", "TAE", "TEL", "Galloanserae", "Galliformes", "Aequornithes"}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, fields: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _adj_str(adj) -> str:
    return "~".join(f"{b}:{e}" for b, e in adj)


def _chr_sort_key(ch: str) -> tuple[int, int, str]:
    m = re.match(r"^(\d+)([A-Za-z]*)$", ch)
    if m:
        return (0, int(m.group(1)), m.group(2))
    return (1, 0, ch)


def avi_chr_for_tgu(tgu_chr: str, node_id: str = "AVI") -> str | None:
    """Map Taeniopygia_guttata literal chromosome label to ancestral chromosome ID.
    Before EUF, zebra finch chr 1 and 1A unify into ancestral AVI1; from EUF onward
    they are distinct ancestral chromosomes (1 and 1A). W is excluded from autosomal+Z catalog.
    """
    if tgu_chr == "W":
        return None
    if tgu_chr == "1A":
        return "1" if node_id in PRE_EUF_NODES else "1A"
    return tgu_chr


def size_class_of(avi_chr: str) -> str:
    c = "1" if avi_chr == "1A" else avi_chr
    if c in DAMAS_MACRO:
        return "macro"
    if c in DAMAS_ULTRA_MICRO:
        return "ultra_micro_damas"
    if c in DAMAS_MICRO:
        return "micro_damas"
    if c in VGP_NEW_MICRO:
        return "micro_vgp"
    return "other"


def is_macro(avi_chr: str) -> bool:
    c = "1" if avi_chr == "1A" else avi_chr
    return c in DAMAS_MACRO


def find_gene_map(sp: str) -> Path:
    for root in (AVIAN_CACHE, SHARED_CACHE):
        p = root / "gene_maps" / f"{sp}.tsv"
        if p.is_file():
            return p
    raise FileNotFoundError(f"Missing gene_maps/{sp}.tsv")


def _clean_symbol(sym: str) -> str | None:
    s = sym.strip().upper()
    if not s or s.startswith(("LOC", "GENE-", "XP_", "NP_", "XM_", "XR_", "ENS", "ORF")):
        return None
    if re.match(r"^C\d+H\d+ORF\d+$", s):
        return s  # conserved chromosome-annotated ORF symbol
    if len(s) < 2:
        return None
    return s


def build_independent_ortholog_reference(
    panel_leaves: list[str],
    tree_root: TreeNode,
) -> dict:
    """Construct a 100% PANCAKE-independent orthology & syntenic-marker reference
    from RefSeq 1:1 standardized gene symbols (`gene_maps/*.tsv`).

    - Orthologs: gene symbols present as unique 1:1 genes in Taeniopygia_guttata
      and >=4 other chromosome-level birds (covering at least 2 of Palaeognathae,
      Galloanserae, Neoaves).
    - Syntenic markers: maximal contiguous runs (size >= 3 orthologs) along
      Taeniopygia_guttata chromosomes whose relative order & orientation is
      preserved across chromosome-level birds, yielding independent per-species
      signed marker orders and multi-branch parsimony-certified ancestral adjacencies!
    """
    avail_chrom_birds = [s for s in CHROM_BIRDS if s in panel_leaves]
    # Load gene_maps per species: sp -> {sym -> [(chr, start, end, strand, gene_id, order)]}
    sym_hits: dict[str, dict[str, list[dict]]] = {}
    gene_meta: dict[tuple[str, str], dict] = {}

    for sp in panel_leaves:
        rows = read_tsv(find_gene_map(sp))
        by_chr_rows: dict[str, list[dict]] = defaultdict(list)
        for r in rows:
            by_chr_rows[r["chr"]].append(r)
        sh: dict[str, list[dict]] = defaultdict(list)
        for ch, crows in by_chr_rows.items():
            crows.sort(key=lambda x: (int(x["start"]), int(x["end"]), x["gene_id"]))
            for order, r in enumerate(crows, start=1):
                rec = {
                    "chr": ch,
                    "start": int(r["start"]),
                    "end": int(r["end"]),
                    "strand": r["strand"],
                    "gene_id": r["gene_id"],
                    "order": order,
                    "symbol": r["gene_symbol"],
                }
                gene_meta[(sp, r["gene_id"])] = rec
                csym = _clean_symbol(r["gene_symbol"])
                if csym is not None:
                    sh[csym].append(rec)
        sym_hits[sp] = sh

    # Filter strict 1:1 ortholog symbols anchored on Taeniopygia_guttata
    tgu_syms = sym_hits["Taeniopygia_guttata"]
    orthologs: dict[str, dict[str, dict]] = {}  # sym -> {sp -> rec}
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

    # Build contiguous conserved syntenic markers along Taeniopygia_guttata chromosomes
    # Split a run whenever ANY of the major reference chrom birds (Gallus, Struthio, Anas,
    # Columba, Ficedula) switches chromosome or shows a large order jump (>40 genes) or sign break.
    anchor_birds = [
        s for s in ("Struthio_camelus", "Gallus_gallus", "Anas_platyrhynchos", "Columba_livia", "Ficedula_albicollis")
        if s in panel_leaves
    ]
    by_tgu_chr: dict[str, list[tuple[int, str]]] = defaultdict(list)
    for sym, smap in orthologs.items():
        trec = smap["Taeniopygia_guttata"]
        by_tgu_chr[trec["chr"]].append((trec["order"], sym))

    markers: list[dict] = []
    sym_to_marker: dict[str, str] = {}
    marker_idx = 0
    for tchr in sorted(by_tgu_chr, key=_chr_sort_key):
        seq = sorted(by_tgu_chr[tchr])
        if len(seq) < 3:
            continue
        # Partition into non-rearranged runs of size ~15-30 genes (or split at conserved breakpoints)
        # First detect conserved breakpoints where >=2 anchor birds change chromosome or jump >30 orders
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
            sp_locs: dict[str, dict] = {}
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
                # Determine orientation relative to Taeniopygia '+' order via concordant pairs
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
            markers.append({
                "marker_id": mid,
                "tgu_chr": tchr,
                "tgu_med_order": statistics.median(t_orders),
                "symbols": run,
                "n_genes": len(run),
                "sp_locs": sp_locs,
            })
            for s in run:
                sym_to_marker[s] = mid

    # Extract per-species signed marker orders and multi-branch parsimony-certified adjacencies
    sp_adjs: dict[str, set] = {}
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
        sp_adjs[sp] = adjs

    all_leaves = {lf.name for lf in tree_root.iter_leaves()}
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

    return {
        "orthologs": orthologs,
        "gene_meta": gene_meta,
        "markers": markers,
        "marker_by_id": {m["marker_id"]: m for m in markers},
        "sym_to_marker": sym_to_marker,
        "sp_adjs": sp_adjs,
        "certified_adjs": certified,
        "avail_chrom_birds": avail_chrom_birds,
    }


def adjusted_rand_index(labels_true: list[str], labels_pred: list[str]) -> float:
    n = len(labels_true)
    if n < 2:
        return 0.0
    c2 = lambda k: k * (k - 1) / 2.0
    nij = Counter(zip(labels_true, labels_pred))
    ai = Counter(labels_true)
    bj = Counter(labels_pred)
    s_nij = sum(c2(v) for v in nij.values())
    s_ai = sum(c2(v) for v in ai.values())
    s_bj = sum(c2(v) for v in bj.values())
    tot = c2(n)
    if tot == 0:
        return 0.0
    exp = (s_ai * s_bj) / tot
    denom = 0.5 * (s_ai + s_bj) - exp
    return round((s_nij - exp) / denom, 6) if denom != 0 else 0.0


def homogeneity_completeness(labels_true: list[str], labels_pred: list[str]) -> tuple[float, float]:
    n = len(labels_true)
    if n == 0:
        return 0.0, 0.0
    ct = Counter(labels_true)
    cp = Counter(labels_pred)
    cj = Counter(zip(labels_true, labels_pred))
    ht = -sum((v / n) * math.log(v / n) for v in ct.values())
    hp = -sum((v / n) * math.log(v / n) for v in cp.values())
    mi = sum((v / n) * math.log((v * n) / (ct[t] * cp[p])) for (t, p), v in cj.items())
    return round(mi / ht if ht > 0 else 1.0, 6), round(mi / hp if hp > 0 else 1.0, 6)


def load_model_occurrences(result, run_dir: Path) -> tuple[dict[tuple[str, str], list[dict]], dict[str, dict[str, int]]]:
    atom_to_block = {
        atom_id: rec["msu_id"]
        for rec in result.msus
        for atom_id in rec["atom_ids"]
    }
    atom_rank = {
        rec["msu_id"]: {atom_id: rank for rank, atom_id in enumerate(rec["atom_ids"])}
        for rec in result.msus
    }
    occ: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in read_tsv(run_dir / "atoms.tsv"):
        bid = atom_to_block.get(row["atom_id"], "unknown")
        for g_pair in json.loads(row["genes"]):
            occ[(g_pair[0], g_pair[1])].append({
                "atom_id": row["atom_id"],
                "block_id": bid,
                "orientation": row["orientation"],
            })
    return occ, atom_rank


def _implied_car_edges(state) -> set:
    edges: set = set()
    for och in getattr(state, "oriented_chromosomes", ()) or ():
        for (b1, o1), (b2, o2) in zip(och, och[1:]):
            e1 = (b1, "t" if o1 == "+" else "h")
            e2 = (b2, "h" if o2 == "+" else "t")
            edges.add(canonical_directed_adjacency(e1, e2))
    return edges


def evaluate_node(
    node_id: str,
    result,
    ref: dict,
    occ: dict[tuple[str, str], list[dict]],
    atom_rank: dict[str, dict[str, int]],
    is_directed: bool,
) -> tuple[dict, list[dict], list[dict], list[dict]]:
    node = result.nodes[node_id]
    state = result.nodes_result.nodes[node_id]
    node_blocks = {b for ch in node.chromosomes for b in ch.msu_order}
    block_to_car = {b: ch.chr_id for ch in node.chromosomes for b in ch.msu_order}

    # Graph invariants
    if is_directed:
        state_adjs = set(getattr(state, "directed_adjacencies", ()))
        car_edges = _implied_car_edges(state)
        car_edge_mismatch = len(state_adjs ^ car_edges)
        model_unsigned = {frozenset((e1[0], e2[0])) for e1, e2 in state_adjs if e1[0] != e2[0]}
    else:
        state_adjs = set()
        car_edge_mismatch = None
        model_unsigned = set()
        for ch in node.chromosomes:
            for b1, b2 in zip(ch.msu_order, ch.msu_order[1:]):
                if b1 != b2:
                    model_unsigned.add(frozenset((b1, b2)))

    n_major = sum(1 for ch in node.chromosomes if len(ch.msu_order) >= 2)
    n_single = sum(1 for ch in node.chromosomes if len(ch.msu_order) == 1)

    # Map independent orthologs onto blocks/CARs
    orthologs = ref["orthologs"]
    avail_chrom = ref["avail_chrom_birds"]
    block_sp_chr: dict[str, dict[str, Counter]] = defaultdict(lambda: defaultdict(Counter))
    block_avi_chr: dict[str, Counter] = defaultdict(Counter)
    car_avi_chr: dict[str, Counter] = defaultdict(Counter)

    # Per-chromosome survival & fragmentation (anchored on Taeniopygia_guttata genes)
    chr_ref_total: Counter = Counter()
    chr_in_atoms: Counter = Counter()
    chr_in_blocks: Counter = Counter()
    chr_in_node: Counter = Counter()
    chr_blocks_map: dict[str, Counter] = defaultdict(Counter)
    chr_cars_map: dict[str, Counter] = defaultdict(Counter)

    # Cross-clade co-assignment stats (Palaeognathae x Galloanserae x Neoaves)
    cross_macro_same_car = cross_macro_tot = 0
    cross_micro_same_car = cross_micro_tot = 0

    for sym, smap in orthologs.items():
        trec = smap["Taeniopygia_guttata"]
        ac = avi_chr_for_tgu(trec["chr"], node_id)
        if ac is None:
            continue
        chr_ref_total[ac] += 1
        t_occs = occ.get(("Taeniopygia_guttata", trec["gene_id"]), [])
        if t_occs:
            chr_in_atoms[ac] += 1
            t_bids = [o["block_id"] for o in t_occs if o["block_id"] != "unknown"]
            if t_bids:
                chr_in_blocks[ac] += 1
            placed_bids = [b for b in t_bids if b in node_blocks]
            if placed_bids:
                chr_in_node[ac] += 1
                dom_b = Counter(placed_bids).most_common(1)[0][0]
                chr_blocks_map[ac][dom_b] += 1
                chr_cars_map[ac][block_to_car[dom_b]] += 1

        # Species block/CAR votes
        clade_cars: dict[str, list[str]] = defaultdict(list)
        for sp in avail_chrom:
            rec = smap.get(sp)
            if not rec:
                continue
            sp_occs = occ.get((sp, rec["gene_id"]), [])
            placed = [o["block_id"] for o in sp_occs if o["block_id"] in node_blocks]
            if not placed:
                continue
            bid = Counter(placed).most_common(1)[0][0]
            block_sp_chr[bid][sp][rec["chr"]] += 1
            block_avi_chr[bid][ac] += 1
            cid = block_to_car[bid]
            car_avi_chr[cid][ac] += 1
            clade_cars[CLADE_OF_BIRD[sp]].append(cid)

        clade_keys = sorted(clade_cars)
        for c1, c2 in itertools.combinations(clade_keys, 2):
            for car1 in clade_cars[c1]:
                for car2 in clade_cars[c2]:
                    if is_macro(ac):
                        cross_macro_tot += 1
                        if car1 == car2:
                            cross_macro_same_car += 1
                    else:
                        cross_micro_tot += 1
                        if car1 == car2:
                            cross_micro_same_car += 1

    # Also track ALL Taeniopygia_guttata BED genes per chromosome (critical for VGP microchromosomes 31-37
    # where many genes are LOC* without HGNC symbols yet)
    tgu_all_total: Counter = Counter()
    tgu_all_atoms: Counter = Counter()
    tgu_all_node: Counter = Counter()
    for (sp, gid), rec in ref["gene_meta"].items():
        if sp != "Taeniopygia_guttata":
            continue
        ac = avi_chr_for_tgu(rec["chr"], node_id)
        if ac is None:
            continue
        tgu_all_total[ac] += 1
        g_occs = occ.get((sp, gid), [])
        if g_occs:
            tgu_all_atoms[ac] += 1
            if any(o["block_id"] in node_blocks for o in g_occs):
                tgu_all_node[ac] += 1

    # Per-chromosome retention & fragmentation table
    chr_rows: list[dict] = []
    tier_stats: dict[str, dict] = {}
    for tier in ("macro", "micro_damas", "ultra_micro_damas", "micro_vgp"):
        tier_stats[tier] = {
            "n_chrs_total": 0, "n_chrs_recovered": 0, "n_chrs_intact_single_car": 0,
            "n_chrs_dropped_multigenome": 0, "n_chrs_dropped_min_block_cols": 0,
            "ref_genes": 0, "atom_genes": 0, "block_genes": 0, "node_genes": 0,
            "cars_per_recovered_chr": [], "dominant_car_shares": [],
        }

    # For ARI / Cohesion (macro vs micro separately!)
    true_all, pred_all = [], []
    true_mac, pred_mac = [], []
    true_mic, pred_mic = [], []

    for ac in sorted(chr_ref_total, key=_chr_sort_key):
        tot = chr_ref_total[ac]
        na = chr_in_atoms[ac]
        nb = chr_in_blocks[ac]
        nn = chr_in_node[ac]
        cc = chr_cars_map[ac]
        n_cars = len(cc)
        dom_car, dom_n = cc.most_common(1)[0] if cc else ("none", 0)
        dom_share = round(dom_n / nn, 4) if nn > 0 else 0.0
        # Count significant CARs (>=10% of placed genes on this chromosome)
        sig_cars = sum(1 for _, v in cc.items() if v >= max(3, 0.10 * nn)) if nn > 0 else 0

        if nn == 0:
            status = "dropped_at_multigenome" if na < 5 else "dropped_at_min_block_columns"
        elif sig_cars <= 1 and dom_share >= 0.85:
            status = "intact_single_car"
        else:
            status = "fragmented"

        sc = size_class_of(ac)
        tg_tot = tgu_all_total[ac]
        tg_at = tgu_all_atoms[ac]
        tg_nd = tgu_all_node[ac]
        chr_rows.append({
            "node_id": node_id,
            "avi_chr": ac,
            "size_class": sc,
            "n_tgu_all_genes": tg_tot,
            "n_tgu_all_in_atoms": tg_at,
            "n_tgu_all_in_node": tg_nd,
            "tgu_all_node_survival": round(tg_nd / tg_tot, 4) if tg_tot else 0.0,
            "n_ref_orthologs": tot,
            "n_in_atoms": na,
            "n_in_macroblocks": nb,
            "n_placed_in_node": nn,
            "atom_survival": round(na / tot, 4) if tot else 0.0,
            "macroblock_survival": round(nb / tot, 4) if tot else 0.0,
            "node_survival": round(nn / tot, 4) if tot else 0.0,
            "n_blocks": len(chr_blocks_map[ac]),
            "n_cars": n_cars,
            "n_significant_cars": sig_cars,
            "dominant_car": dom_car,
            "dominant_car_share": dom_share,
            "status": status,
        })

        # Accumulate into tiers (note: ultra_micro_damas is ALSO part of micro_damas!)
        tiers_for_chr = [sc]
        if sc == "ultra_micro_damas":
            tiers_for_chr.append("micro_damas")
        for t in tiers_for_chr:
            if t not in tier_stats:
                continue
            ts = tier_stats[t]
            ts["n_chrs_total"] += 1
            ts["ref_genes"] += tot
            ts["atom_genes"] += na
            ts["block_genes"] += nb
            ts["node_genes"] += nn
            if nn > 0:
                ts["n_chrs_recovered"] += 1
                ts["cars_per_recovered_chr"].append(sig_cars)
                ts["dominant_car_shares"].append(dom_share)
                if status == "intact_single_car":
                    ts["n_chrs_intact_single_car"] += 1
            elif status == "dropped_at_multigenome":
                ts["n_chrs_dropped_multigenome"] += 1
            else:
                ts["n_chrs_dropped_min_block_cols"] += 1

        # Add gene-level labels for ARI / Homogeneity / Completeness
        for cid, cnt in cc.items():
            true_all.extend([ac] * cnt)
            pred_all.extend([cid] * cnt)
            if is_macro(ac):
                true_mac.extend([ac] * cnt)
                pred_mac.extend([cid] * cnt)
            else:
                true_mic.extend([ac] * cnt)
                pred_mic.extend([cid] * cnt)

    tier_summary = {}
    for t, ts in tier_stats.items():
        rg = ts["ref_genes"]
        tier_summary[t] = {
            "n_chrs_total": ts["n_chrs_total"],
            "n_chrs_recovered": ts["n_chrs_recovered"],
            "chr_recovery_rate": round(ts["n_chrs_recovered"] / ts["n_chrs_total"], 4) if ts["n_chrs_total"] else 0.0,
            "n_chrs_intact_single_car": ts["n_chrs_intact_single_car"],
            "n_chrs_dropped_multigenome": ts["n_chrs_dropped_multigenome"],
            "n_chrs_dropped_min_block_cols": ts["n_chrs_dropped_min_block_cols"],
            "ref_genes": rg,
            "atom_survival": round(ts["atom_genes"] / rg, 4) if rg else 0.0,
            "macroblock_survival": round(ts["block_genes"] / rg, 4) if rg else 0.0,
            "node_survival": round(ts["node_genes"] / rg, 4) if rg else 0.0,
            "mean_cars_per_recovered_chr": round(statistics.mean(ts["cars_per_recovered_chr"]), 3) if ts["cars_per_recovered_chr"] else 0.0,
            "mean_dominant_car_share": round(statistics.mean(ts["dominant_car_shares"]), 4) if ts["dominant_car_shares"] else 0.0,
        }

    # Block purity (overall, macro, micro, and per-species breakdown)
    w_all_n = w_all_d = 0
    w_mac_n = w_mac_d = 0
    w_mic_n = w_mic_d = 0
    sp_pur_num: Counter = Counter()
    sp_pur_den: Counter = Counter()
    block_rows: list[dict] = []
    for bid in sorted(node_blocks):
        dom_ac = block_avi_chr[bid].most_common(1)[0][0] if block_avi_chr[bid] else "unknown"
        b_macro = is_macro(dom_ac) if dom_ac != "unknown" else True
        sp_purs = {}
        sp_dom = {}
        tot_g = 0
        for sp in avail_chrom:
            cv = block_sp_chr[bid].get(sp)
            if not cv:
                continue
            t = sum(cv.values())
            dc, dn = cv.most_common(1)[0]
            sp_purs[sp] = dn / t
            sp_dom[sp] = f"{dc}({dn}/{t})"
            w_all_n += dn
            w_all_d += t
            sp_pur_num[sp] += dn
            sp_pur_den[sp] += t
            if b_macro:
                w_mac_n += dn
                w_mac_d += t
            else:
                w_mic_n += dn
                w_mic_d += t
            tot_g += t
        block_rows.append({
            "node_id": node_id,
            "block_id": bid,
            "car_id": block_to_car[bid],
            "dominant_avi_chr": dom_ac,
            "size_class": size_class_of(dom_ac) if dom_ac != "unknown" else "unknown",
            "n_ortholog_hits": tot_g,
            "mean_species_chr_purity": round(statistics.mean(sp_purs.values()), 5) if sp_purs else "unknown",
            "min_species_chr_purity": round(min(sp_purs.values()), 5) if sp_purs else "unknown",
            "species_chr_breakdown": json.dumps(sp_dom, sort_keys=True),
        })

    per_species_purity = {
        sp: round(sp_pur_num[sp] / sp_pur_den[sp], 5)
        for sp in avail_chrom
        if sp_pur_den[sp] > 0
    }

    # Marker -> block mapping & signed/unsigned adjacency recall (overall, macro, micro)
    leaf_chr_block_ori: dict[tuple[str, str, str], str] = {}
    for sp in avail_chrom:
        lnode = result.nodes.get(sp)
        if lnode is None:
            continue
        for ch in lnode.chromosomes:
            ori_w: dict[str, Counter] = defaultdict(Counter)
            for blk in ch.blocks:
                if blk.status == "present" and blk.orientation in {"+", "-"}:
                    ori_w[blk.msu_id][blk.orientation] += max(1, blk.n_columns)
            for bid, cw in ori_w.items():
                top, cnt = cw.most_common(1)[0]
                if cnt > sum(cw.values()) / 2:
                    leaf_chr_block_ori[(sp, ch.chr_id, bid)] = top

    marker_dom_block: dict[str, str] = {}
    marker_atom_ranks: dict[tuple[str, str], list[int]] = defaultdict(list)
    marker_rel_ori: dict[str, str] = {}

    for m in ref["markers"]:
        mid = m["marker_id"]
        b_votes: Counter = Counter()
        for sym in m["symbols"]:
            smap = orthologs[sym]
            for sp in avail_chrom:
                rec = smap.get(sp)
                if not rec:
                    continue
                for o in occ.get((sp, rec["gene_id"]), ()):
                    bid = o["block_id"]
                    if bid in node_blocks:
                        b_votes[bid] += 1
                        rk = atom_rank.get(bid, {}).get(o["atom_id"])
                        if rk is not None:
                            marker_atom_ranks[(mid, bid)].append(rk)
        if not b_votes:
            continue
        dom_b, dom_c = b_votes.most_common(1)[0]
        if dom_c / sum(b_votes.values()) >= 0.5:
            marker_dom_block[mid] = dom_b
            votes = Counter()
            for sp in avail_chrom:
                loc = m["sp_locs"].get(sp)
                if not loc:
                    continue
                bo = leaf_chr_block_ori.get((sp, loc["chr"], dom_b))
                if bo in {"+", "-"}:
                    votes["+" if loc["ori"] == bo else "-"] += 1
            if votes:
                top, cnt = votes.most_common(1)[0]
                if cnt > sum(votes.values()) / 2:
                    marker_rel_ori[mid] = top

    cert_adjs = ref["certified_adjs"].get(node_id, set())
    ref_signed_all: dict[tuple, list[str]] = defaultdict(list)
    ref_unsigned_all: dict[frozenset, list[str]] = defaultdict(list)
    ref_signed_mac: set = set()
    ref_signed_mic: set = set()
    ref_unsigned_mac: set = set()
    ref_unsigned_mic: set = set()

    n_cert_both = n_cert_same_car = n_cert_same_blk = 0
    n_inblk_ok = n_inblk_bad = 0
    for (m1, e1), (m2, e2) in sorted(cert_adjs):
        b1 = marker_dom_block.get(m1)
        b2 = marker_dom_block.get(m2)
        if not b1 or not b2:
            continue
        n_cert_both += 1
        if block_to_car[b1] == block_to_car[b2]:
            n_cert_same_car += 1
        ac1 = avi_chr_for_tgu(ref["marker_by_id"][m1]["tgu_chr"], node_id) or "1"
        edge_is_mac = is_macro(ac1)
        if b1 == b2:
            n_cert_same_blk += 1
            r1 = marker_rel_ori.get(m1)
            r2 = marker_rel_ori.get(m2)
            rk1 = marker_atom_ranks.get((m1, b1), [])
            rk2 = marker_atom_ranks.get((m2, b1), [])
            if r1 and r2 and rk1 and rk2:
                ee1 = e1 if r1 == "+" else ("h" if e1 == "t" else "t")
                ee2 = e2 if r2 == "+" else ("h" if e2 == "t" else "t")
                med1, med2 = statistics.median(rk1), statistics.median(rk2)
                if (ee1 == "t" and ee2 == "h" and med1 <= med2) or (ee1 == "h" and ee2 == "t" and med1 >= med2) or (med1 == med2 and ee1 != ee2):
                    n_inblk_ok += 1
                else:
                    n_inblk_bad += 1
            continue

        u_key = frozenset((b1, b2))
        lbl = f"{m1}:{e1}~{m2}:{e2}"
        ref_unsigned_all[u_key].append(lbl)
        if edge_is_mac:
            ref_unsigned_mac.add(u_key)
        else:
            ref_unsigned_mic.add(u_key)
        r1, r2 = marker_rel_ori.get(m1), marker_rel_ori.get(m2)
        if r1 and r2:
            be1 = (b1, e1 if r1 == "+" else ("h" if e1 == "t" else "t"))
            be2 = (b2, e2 if r2 == "+" else ("h" if e2 == "t" else "t"))
            s_adj = canonical_directed_adjacency(be1, be2)
            ref_signed_all[s_adj].append(lbl)
            if edge_is_mac:
                ref_signed_mac.add(s_adj)
            else:
                ref_signed_mic.add(s_adj)

    def _rec(hits: int, tot: int):
        return round(hits / tot, 4) if tot > 0 else "unknown"

    signed_hits = len(set(ref_signed_all) & state_adjs) if is_directed else 0
    unsigned_hits = len(set(ref_unsigned_all) & model_unsigned)
    mac_signed_hits = len(ref_signed_mac & state_adjs) if is_directed else 0
    mic_signed_hits = len(ref_signed_mic & state_adjs) if is_directed else 0
    mac_unsigned_hits = len(ref_unsigned_mac & model_unsigned)
    mic_unsigned_hits = len(ref_unsigned_mic & model_unsigned)

    adj_rows = []
    for s_adj, lbls in sorted(ref_signed_all.items()):
        adj_rows.append({
            "node_id": node_id,
            "adjacency": _adj_str(s_adj),
            "in_certified_ref": True,
            "in_model_signed": s_adj in state_adjs,
            "in_model_unsigned": frozenset((s_adj[0][0], s_adj[1][0])) in model_unsigned,
            "ref_markers": ",".join(lbls[:5]),
        })

    # CAR composition table
    car_rows = []
    for idx, ch in enumerate(node.chromosomes, start=1):
        cid = ch.chr_id
        cv = car_avi_chr.get(cid, Counter())
        tot_c = sum(cv.values())
        dom_ac, dom_cnt = cv.most_common(1)[0] if cv else ("unknown", 0)
        car_rows.append({
            "node_id": node_id,
            "car_index": idx,
            "car_id": cid,
            "n_blocks": len(ch.msu_order),
            "total_span": ch.total_span,
            "dominant_avi_chr": dom_ac,
            "size_class": size_class_of(dom_ac) if dom_ac != "unknown" else "unknown",
            "avi_chr_purity": round(dom_cnt / tot_c, 4) if tot_c else "unknown",
            "avi_chr_breakdown": json.dumps(dict(cv.most_common(5))),
            "block_ids": ",".join(ch.msu_order),
        })

    ari_all = adjusted_rand_index(true_all, pred_all)
    hom_all, comp_all = homogeneity_completeness(true_all, pred_all)
    ari_mac = adjusted_rand_index(true_mac, pred_mac)
    ari_mic = adjusted_rand_index(true_mic, pred_mic)

    summary = {
        "n_car": len(node.chromosomes),
        "n_major_car": n_major,
        "n_singleton_car": n_single,
        "n_blocks": len(node_blocks),
        "car_edge_mismatch": car_edge_mismatch,
        "n_directed_adjacencies": len(state_adjs) if is_directed else None,
        "n_ambiguous": len(getattr(state, "ambiguous", ()) or ()),
        "n_adjacency_conflicts": len(getattr(state, "adjacency_conflicts", ()) or ()),
        "tiers": tier_summary,
        "purity": {
            "weighted_block_chr_purity_all": round(w_all_n / w_all_d, 5) if w_all_d else "unknown",
            "weighted_block_chr_purity_macro": round(w_mac_n / w_mac_d, 5) if w_mac_d else "unknown",
            "weighted_block_chr_purity_micro": round(w_mic_n / w_mic_d, 5) if w_mic_d else "unknown",
            "per_species_purity": per_species_purity,
            "cross_clade_same_car_macro": round(cross_macro_same_car / cross_macro_tot, 5) if cross_macro_tot else "unknown",
            "cross_clade_same_car_micro": round(cross_micro_same_car / cross_micro_tot, 5) if cross_micro_tot else "unknown",
            "ari_all": ari_all,
            "homogeneity_all": hom_all,
            "completeness_all": comp_all,
            "ari_macro": ari_mac,
            "ari_micro": ari_mic,
        },
        "adjacency": {
            "n_cert_marker_edges_total": len(cert_adjs),
            "n_cert_both_mapped": n_cert_both,
            "same_car_rate": _rec(n_cert_same_car, n_cert_both),
            "same_block_count": n_cert_same_blk,
            "within_block_ori_consistency": _rec(n_inblk_ok, n_inblk_ok + n_inblk_bad),
            "ref_signed_inter": len(ref_signed_all),
            "signed_hits": signed_hits if is_directed else None,
            "signed_recall": _rec(signed_hits, len(ref_signed_all)) if is_directed else "n/a",
            "ref_unsigned_inter": len(ref_unsigned_all),
            "unsigned_hits": unsigned_hits,
            "unsigned_recall": _rec(unsigned_hits, len(ref_unsigned_all)),
            "macro_signed_recall": _rec(mac_signed_hits, len(ref_signed_mac)) if is_directed else "n/a",
            "macro_signed_counts": [mac_signed_hits, len(ref_signed_mac)] if is_directed else None,
            "micro_signed_recall": _rec(mic_signed_hits, len(ref_signed_mic)) if is_directed else "n/a",
            "micro_signed_counts": [mic_signed_hits, len(ref_signed_mic)] if is_directed else None,
            "macro_unsigned_recall": _rec(mac_unsigned_hits, len(ref_unsigned_mac)),
            "macro_unsigned_counts": [mac_unsigned_hits, len(ref_unsigned_mac)],
            "micro_unsigned_recall": _rec(mic_unsigned_hits, len(ref_unsigned_mic)),
            "micro_unsigned_counts": [mic_unsigned_hits, len(ref_unsigned_mic)],
        },
    }
    return summary, chr_rows, block_rows, car_rows, adj_rows


def audit_key_avian_events(result, ref: dict, occ: dict) -> dict:
    """Test PANCAKE's independent recovery of key Damas et al. (2018) evolutionary events."""
    orthologs = ref["orthologs"]

    def _car_distribution_at(node_id: str, tgu_chrs: set[str]) -> dict[str, dict[str, int]]:
        if node_id not in result.nodes:
            return {}
        node = result.nodes[node_id]
        b2c = {b: ch.chr_id for ch in node.chromosomes for b in ch.msu_order}
        out: dict[str, Counter] = defaultdict(Counter)
        for sym, smap in orthologs.items():
            trec = smap["Taeniopygia_guttata"]
            if trec["chr"] not in tgu_chrs:
                continue
            placed = [o["block_id"] for o in occ.get(("Taeniopygia_guttata", trec["gene_id"]), ()) if o["block_id"] in b2c]
            if placed:
                bid = Counter(placed).most_common(1)[0][0]
                out[trec["chr"]][b2c[bid]] += 1
        return {c: dict(cnt.most_common(5)) for c, cnt in out.items()}

    # Event 1: AVI1 fission into 1 and 1A at EUF
    euf_fission: dict[str, dict] = {}
    for nid in ("AVI", "NEO", "NEA", "TEL", "EUF", "PSI", "PAE", "PAR", "ETF"):
        if nid not in result.nodes:
            continue
        dist = _car_distribution_at(nid, {"1", "1A"})
        c1 = set(dist.get("1", {}).keys())
        c1a = set(dist.get("1A", {}).keys())
        dom1 = max(dist["1"], key=dist["1"].get) if dist.get("1") else None
        dom1a = max(dist["1A"], key=dist["1A"].get) if dist.get("1A") else None
        euf_fission[nid] = {
            "chr1_cars": dist.get("1", {}),
            "chr1A_cars": dist.get("1A", {}),
            "shared_cars": sorted(c1 & c1a),
            "dominant_same_car": bool(dom1 and dom1 == dom1a),
            "disjoint_cars": bool(c1 and c1a and not (c1 & c1a)),
        }

    # Event 2: AVI4 + AVI4A separate at AVI/NEO, fused on Gallus_gallus chr4
    chr4_event: dict[str, dict] = {}
    for nid in ("AVI", "NEO", "Galloanserae", "Galliformes", "Gallus_gallus"):
        if nid not in result.nodes:
            continue
        dist = _car_distribution_at(nid, {"4", "4A"})
        c4 = set(dist.get("4", {}).keys())
        c4a = set(dist.get("4A", {}).keys())
        chr4_event[nid] = {
            "chr4_cars": dist.get("4", {}),
            "chr4A_cars": dist.get("4A", {}),
            "shared_cars": sorted(c4 & c4a),
            "disjoint_cars": bool(c4 and c4a and not (c4 & c4a)),
        }

    # Event 3: AVI2 intact at AVI/NEO/Galliformes, split on Meleagris_gallopavo
    chr2_event = {}
    for nid in ("AVI", "NEO", "Galliformes", "Meleagris_gallopavo"):
        if nid in result.nodes:
            chr2_event[nid] = _car_distribution_at(nid, {"2"}).get("2", {})

    # Event 4: Falcon & Budgerigar fusions of conserved AVI chromosomes
    def _fusions_in_leaf(leaf: str) -> dict:
        if leaf not in result.nodes or "AVI" not in result.nodes:
            return {}
        avi_b2c = {b: ch.chr_id for ch in result.nodes["AVI"].chromosomes for b in ch.msu_order}
        # Map each AVI CAR to its dominant tgu_chr
        avi_car_chrs: dict[str, Counter] = defaultdict(Counter)
        for sym, smap in orthologs.items():
            trec = smap["Taeniopygia_guttata"]
            ac = avi_chr_for_tgu(trec["chr"], "AVI")
            if not ac:
                continue
            for o in occ.get(("Taeniopygia_guttata", trec["gene_id"]), ()):
                cid = avi_b2c.get(o["block_id"])
                if cid:
                    avi_car_chrs[cid][ac] += 1
        car_dom_ac = {cid: cv.most_common(1)[0][0] for cid, cv in avi_car_chrs.items() if cv}

        fused_chrs = {}
        for ch in result.nodes[leaf].chromosomes:
            acs: Counter = Counter()
            for blk in ch.blocks:
                if blk.status == "present" and blk.msu_id in avi_b2c:
                    ac = car_dom_ac.get(avi_b2c[blk.msu_id])
                    if ac:
                        acs[ac] += max(1, blk.n_columns)
            sig = [ac for ac, w in acs.most_common() if w >= 30]
            if len(sig) >= 2:
                fused_chrs[ch.chr_id] = {ac: acs[ac] for ac in sig}
        return {"n_leaf_chrs": len(result.nodes[leaf].chromosomes), "n_multi_avi_fused_chrs": len(fused_chrs), "fused_chromosomes": fused_chrs}

    # Event 5: Intact microchromosomes AVI17, AVI19, AVI22 across AVI..ETF
    intact_micro = {}
    for mc in ("17", "19", "22"):
        per_node = {}
        for nid in ("AVI", "NEO", "NEA", "TEL", "EUF", "PSI", "PAE", "PAR", "ETF"):
            if nid not in result.nodes:
                continue
            d = _car_distribution_at(nid, {mc}).get(mc, {})
            tot = sum(d.values())
            dom_share = round(max(d.values()) / tot, 4) if tot else 0.0
            per_node[nid] = {"n_genes": tot, "n_cars": len(d), "dominant_car_share": dom_share}
        intact_micro[f"AVI{mc}"] = per_node

    # Branch trajectories summary
    branch_events = {}
    for (par, chd), traj in sorted(getattr(result, "trajectories", {}).items()):
        ev_cnt = Counter(e.event_type for e in getattr(traj, "events", ()))
        branch_events[f"{par}->{chd}"] = dict(sorted(ev_cnt.items()))

    return {
        "euf_avi1_fission": euf_fission,
        "gallus_chr4_fusion": chr4_event,
        "meleagris_chr2_fission": chr2_event,
        "falco_fusions": _fusions_in_leaf("Falco_peregrinus"),
        "melopsittacus_fusions": _fusions_in_leaf("Melopsittacus_undulatus"),
        "intact_micro_avi17_19_22": intact_micro,
        "branch_events": branch_events,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--tree", type=Path, required=True)
    parser.add_argument("--ploidy", type=Path, default=BENCH / "inputs/ploidy.tsv")
    parser.add_argument("--coll-dir", type=Path, default=AVIAN_CACHE / "coll_view")
    parser.add_argument("--route", choices=("contiguous", "legacy_msu"), default="contiguous")
    parser.add_argument("--clsb", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--spanning", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--outgroup-recovery", action=argparse.BooleanOptionalAction, default=False)
    parser.add_argument("--min-block-columns", type=int, default=120)
    parser.add_argument("--min-locus-columns", type=int, default=None)
    parser.add_argument("--scaffold-mode", choices=("auto", "explicit", "disabled"), default="auto")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)

    tree_newick = args.tree.read_text(encoding="utf-8").strip()
    tree_root = TreeNode.from_newick(tree_newick)
    panel_leaves = sorted(lf.name for lf in tree_root.iter_leaves())
    internal_nodes = [
        n.name for n in tree_root.traverse("preorder")
        if not n.is_leaf() and n.name != "Root"
    ]

    min_locus = args.min_locus_columns
    if min_locus is None:
        min_locus = 45 if args.min_block_columns >= 120 else max(10, args.min_block_columns // 3)
    min_est_locus = min(15, max(6, min_locus // 2))

    if args.scaffold_mode == "explicit":
        scaff_genomes = tuple(g for g in ALL_SCAFFOLD_GENOMES if g in panel_leaves)
        scaff_auto = False
    elif args.scaffold_mode == "disabled":
        scaff_genomes = ()
        scaff_auto = False
    else:
        scaff_genomes = ()
        scaff_auto = True

    if args.route == "contiguous":
        cfg = KaryotypeConfig(
            min_block_columns=args.min_block_columns,
            min_locus_columns=min_locus,
            min_established_locus_columns=min_est_locus,
            clsb_merge=args.clsb,
            outgroup_recovery=args.outgroup_recovery,
            scaffold_genomes=scaff_genomes,
            scaffold_auto_detect=scaff_auto,
        )
        result = reconstruct_contiguous_karyotypes(
            args.run_dir,
            tree_newick=tree_newick,
            ploidy_path=args.ploidy,
            config=cfg,
            spanning_coll_dir=args.coll_dir if args.spanning else None,
            panel_leaves=panel_leaves,
        )
        is_directed = True
    else:
        result = reconstruct_legacy_msu_karyotypes(
            args.run_dir,
            tree_newick=tree_newick,
            ploidy_path=args.ploidy,
            panel_leaves=panel_leaves,
        )
        is_directed = False

    ref = build_independent_ortholog_reference(panel_leaves, tree_root)
    occ, atom_rank = load_model_occurrences(result, args.run_dir)

    nodes_out = {}
    all_chr_rows, all_block_rows, all_car_rows, all_adj_rows = [], [], [], []
    for nid in internal_nodes:
        if nid not in result.nodes:
            continue
        nsum, crows, brows, car_r, arows = evaluate_node(nid, result, ref, occ, atom_rank, is_directed)
        nodes_out[nid] = nsum
        if nid in {"AVI", "NEO", "NEA", "EUF", "PSI", "PAR"}:
            all_chr_rows.extend(crows)
        if nid == "AVI":
            all_block_rows.extend(brows)
            all_car_rows.extend(car_r)
            all_adj_rows.extend(arows)

    meta = getattr(result, "meta", {}) or {}
    rgs = meta.get("ref_genome_selection", {}) if isinstance(meta, dict) else {}
    true_scaffs_in_panel = sorted(g for g in ALL_SCAFFOLD_GENOMES if g in panel_leaves)
    detected_scaffs = sorted(rgs.get("scaffold_genomes", []))
    emp_scaffs = sorted(rgs.get("empirical_scaffold_genomes", []))
    ref_genomes_used = sorted(meta.get("ref_genomes", []))

    events = audit_key_avian_events(result, ref, occ)

    payload = {
        "config": {
            "run_dir": str(args.run_dir),
            "tree": str(args.tree),
            "n_panel_leaves": len(panel_leaves),
            "panel_leaves": panel_leaves,
            "route": args.route,
            "clsb": args.clsb,
            "spanning": args.spanning,
            "outgroup_recovery": args.outgroup_recovery,
            "min_block_columns": args.min_block_columns,
            "min_locus_columns": min_locus,
            "min_established_locus_columns": min_est_locus,
            "scaffold_mode": args.scaffold_mode,
        },
        "scaffold_audit": {
            "true_scaffold_genomes_in_panel": true_scaffs_in_panel,
            "effective_scaffold_genomes": detected_scaffs,
            "empirical_scaffold_genomes": emp_scaffs,
            "ref_genomes_used": ref_genomes_used,
            "true_positives": sorted(set(true_scaffs_in_panel) & set(detected_scaffs)),
            "false_negatives": sorted(set(true_scaffs_in_panel) - set(detected_scaffs)),
            "false_positives": sorted(set(detected_scaffs) - set(true_scaffs_in_panel)),
        },
        "reference_stats": {
            "n_orthologs_1to1": len(ref["orthologs"]),
            "n_syntenic_markers": len(ref["markers"]),
            "n_avi_certified_marker_adjs": len(ref["certified_adjs"].get("AVI", ())),
        },
        "n_macroblocks_total": len(result.msus),
        "nodes": nodes_out,
        "key_avian_events": events,
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    stem = args.out.with_suffix("")
    if all_chr_rows:
        write_tsv(Path(f"{stem}_chr_retention.tsv"), list(all_chr_rows[0].keys()), all_chr_rows)
    if all_block_rows:
        write_tsv(Path(f"{stem}_block_purity.tsv"), list(all_block_rows[0].keys()), all_block_rows)
    if all_car_rows:
        write_tsv(Path(f"{stem}_car_composition.tsv"), list(all_car_rows[0].keys()), all_car_rows)
    if all_adj_rows:
        write_tsv(Path(f"{stem}_adjacencies.tsv"), list(all_adj_rows[0].keys()), all_adj_rows)

    avi = nodes_out.get("AVI", {})
    t_mac = avi.get("tiers", {}).get("macro", {})
    t_mic = avi.get("tiers", {}).get("micro_damas", {})
    t_umic = avi.get("tiers", {}).get("ultra_micro_damas", {})
    t_vgp = avi.get("tiers", {}).get("micro_vgp", {})
    print(
        f"[eval] {args.out.name}: AVI CAR={avi.get('n_car')} (maj={avi.get('n_major_car')}, sgl={avi.get('n_singleton_car')}) "
        f"blk={len(result.msus)} mism={avi.get('car_edge_mismatch')} "
        f"macro={t_mac.get('n_chrs_recovered')}/{t_mac.get('n_chrs_total')} "
        f"micro={t_mic.get('n_chrs_recovered')}/{t_mic.get('n_chrs_total')} "
        f"ultramicro={t_umic.get('n_chrs_recovered')}/{t_umic.get('n_chrs_total')} "
        f"vgp_micro={t_vgp.get('n_chrs_recovered')}/{t_vgp.get('n_chrs_total')} "
        f"pur_mac={avi.get('purity', {}).get('weighted_block_chr_purity_macro')} "
        f"pur_mic={avi.get('purity', {}).get('weighted_block_chr_purity_micro')} "
        f"s_adj={avi.get('adjacency', {}).get('signed_recall')}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
