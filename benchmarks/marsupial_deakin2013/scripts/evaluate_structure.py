#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Evaluate PANCAKE ancestral karyotype reconstructions on Deakin et al. (2013)
Ancestral Marsupial Karyotype (BMC Evol Biol 13:258, 2n=14, C1-C19 conserved segments).

Multi-dimensional evaluation (deliberately NOT chasing CAR count alone):
1. Per-node CAR counts & graph invariants across all marsupial + therian internal nodes
   (Marsupialia, Ameridelphia, Australidelphia, Eometatheria, Dasyuridae, Diprotodontia,
   Theria, Mammalia).
2. Wet-lab FISH gene map concordance (Deakin 2013 Additional file 1, 407 unique symbols
   across 17 conserved segments C1-C10, C13-C19 + Meu2p):
   - Macroblock purity vs FISH conserved segments and ancestral chromosomes M1-M6, MX
   - Conserved-segment cohesion in Marsupialia CARs, ARI, Homogeneity, Completeness
   - Cross-clade FISH ortholog co-assignment rate (Ameridelphia x Dasyuridae x Diprotodontia x Microbiotheria)
   - FISH gene survival funnel across pipeline stages
3. Whole-genome painting-segment evaluation (ALL 19 segments C1-C19 including C11/C12 on
   wallaby Chr 5 = opossum Chr 4+7, and ALL 7 ancestral marsupial chromosomes M1-M6 + MX):
   - Per-species extant chromosome purity across all 7 marsupials
   - Whole-genome M1-M6+MX purity, cohesion, ARI, Homogeneity, Completeness
   - All 12 Deakin 2013 FISH/painting ancestral inter-segment adjacencies (same-CAR & direct-adjacency)
   - Independent multi-branch parsimony-certified signed & unsigned block adjacency recall/precision
     at every internal node
4. Evolutionary trajectory & lineage-specific rearrangement audit (opossum 2n=18 fissions,
   wallaby 2n=16 fusions/fissions, brushtail possum 2n=20 C13/C14 fission, 2n=14 stasis).
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import math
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
SHARED_ROOT = Path(os.environ.get("SHARED_VERTEBRATES", str(_resolve_data_root() / "shared_vertebrates"))).expanduser()
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.ancestral import (  # noqa: E402
    KaryotypeConfig,
    canonical_directed_adjacency,
    reconstruct_contiguous_karyotypes,
)
from pancake.ancestral.legacy import reconstruct_legacy_msu_karyotypes  # noqa: E402
from pancake.sim.tree import TreeNode  # noqa: E402

MARSUPIAL_SPECIES = (
    "Monodelphis_domestica",
    "Gracilinanus_agilis",
    "Dromiciops_gliroides",
    "Sarcophilus_harrisii",
    "Sminthopsis_crassicaudata",
    "Notamacropus_eugenii",
    "Trichosurus_vulpecula",
)

MARSUPIAL_CLADE = {
    "Monodelphis_domestica": "Ameridelphia",
    "Gracilinanus_agilis": "Ameridelphia",
    "Dromiciops_gliroides": "Microbiotheria",
    "Sarcophilus_harrisii": "Dasyuridae",
    "Sminthopsis_crassicaudata": "Dasyuridae",
    "Notamacropus_eugenii": "Diprotodontia",
    "Trichosurus_vulpecula": "Diprotodontia",
}

# Exact disjoint mapping of Monodelphis_domestica chromosomes -> Deakin 2013
# 2n=14 Ancestral Marsupial Chromosomes (M1-M6, MX) from Fig. 6 & Additional file 2.
MDO_CHR_TO_ANC = {
    "6": "M1",
    "3": "M1",
    "1": "M2",
    "7": "M3",
    "4": "M3",
    "2": "M4",
    "8": "M5",
    "5": "M6",
    "X": "MX",
}

# Exact (Mdo_chr, Meu_chr) -> Deakin 2013 conserved segment group (covers ALL C1-C19 incl. C11/C12!)
MDO_MEU_TO_SEG = {
    ("6", "1"): "C1",
    ("6", "3"): "C2_C3",
    ("3", "4"): "C4_C5_C6",
    ("1", "7"): "C7",
    ("1", "1"): "C8_C9",
    ("7", "6"): "C10",
    ("7", "5"): "C12",
    ("4", "5"): "C11_C12",
    ("2", "2"): "C13_C14",
    ("8", "3"): "C15_C16",
    ("5", "7"): "C17",
    ("5", "6"): "C18",
    ("X", "X"): "C19",
}

# 6 key diagnostic inter-segment joins that distinguish 2n=14 from derived karyotypes (opossum/wallaby/possum)
DIAGNOSTIC_JOINS = [
    {"id": "M1_C1_to_C2C3", "anc": "M1", "a": "C1", "b": "C2", "why": "Split in wallaby (Chr1p vs Chr3p); joined on Mdo6 & 2n=14 M1"},
    {"id": "M1_C3_to_C4", "anc": "M1", "a": "C3", "b": "C4", "why": "Split in opossum (Chr6 vs Chr3) & wallaby (Chr3p vs Chr4); joined in 2n=14 M1"},
    {"id": "M2_C8_to_C7", "anc": "M2", "a": "C8", "b": "C7", "why": "Split in wallaby (Chr1q vs Chr7q); joined on Mdo1 & 2n=14 M2"},
    {"id": "M2_C7_to_C9", "anc": "M2", "a": "C7", "b": "C9", "why": "Split in wallaby (Chr7q vs Chr1q) & possum; joined on Mdo1 & 2n=14 M2"},
    {"id": "M3_C10_to_C12", "anc": "M3", "a": "C10", "b": "C12", "why": "Split in wallaby (Chr6q vs Chr5) & possum; joined on Mdo7 & 2n=14 M3"},
    {"id": "M3_C12_to_C11", "anc": "M3", "a": "C12", "b": "C11", "why": "Split in opossum (Chr7 vs Chr4); joined on Meu5 & 2n=14 M3"},
    {"id": "M4_C13_to_C14", "anc": "M4", "a": "C13", "b": "C14", "why": "Split in brushtail possum (Tvu); joined on Mdo2, Meu2q & 2n=14 M4"},
    {"id": "M5_C15_to_C16", "anc": "M5", "a": "C15", "b": "C16", "why": "Conserved in all marsupials except A. rufescens (Mdo8, Meu3q, M5)"},
    {"id": "M6_C17_to_C18", "anc": "M6", "a": "C17", "b": "C18", "why": "Split in wallaby (Chr7p vs Chr6p); joined on Mdo5 & 2n=14 M6"},
]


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


def adjusted_rand_index(true_labels: list[str], pred_labels: list[str]) -> float | str:
    n = len(true_labels)
    if n < 2:
        return "unknown"
    cont: dict[tuple[str, str], int] = Counter(zip(true_labels, pred_labels))
    row_sums: dict[str, int] = Counter(true_labels)
    col_sums: dict[str, int] = Counter(pred_labels)

    def comb2(k: int) -> int:
        return k * (k - 1) // 2

    sum_ij = sum(comb2(v) for v in cont.values())
    sum_i = sum(comb2(v) for v in row_sums.values())
    sum_j = sum(comb2(v) for v in col_sums.values())
    tot = comb2(n)
    if tot == 0:
        return "unknown"
    expected = (sum_i * sum_j) / tot
    max_idx = 0.5 * (sum_i + sum_j)
    denom = max_idx - expected
    if abs(denom) < 1e-12:
        return 1.0 if sum_ij == max_idx else 0.0
    return round((sum_ij - expected) / denom, 6)


def homogeneity_completeness(true_labels: list[str], pred_labels: list[str]) -> tuple[float | str, float | str]:
    n = len(true_labels)
    if n < 2:
        return "unknown", "unknown"
    cont = Counter(zip(true_labels, pred_labels))
    c_cnt = Counter(true_labels)
    k_cnt = Counter(pred_labels)

    def entropy(counts: Counter) -> float:
        return -sum((v / n) * math.log(v / n) for v in counts.values() if v > 0)

    h_c = entropy(c_cnt)
    h_k = entropy(k_cnt)
    h_ck = -sum((v / n) * math.log(v / k_cnt[k]) for (_c, k), v in cont.items() if v > 0)
    h_kc = -sum((v / n) * math.log(v / c_cnt[c]) for (c, _k), v in cont.items() if v > 0)
    hom = 1.0 if h_c == 0 else max(0.0, 1.0 - h_ck / h_c)
    comp = 1.0 if h_k == 0 else max(0.0, 1.0 - h_kc / h_k)
    return round(hom, 6), round(comp, 6)


def load_gene_maps(species_list: list[str]) -> tuple[dict[str, dict[str, list[dict]]], dict[str, dict[str, dict]]]:
    """Return (by_symbol[sp][SYM_UPPER] -> [rows], by_gene_id[sp][gid] -> row)."""
    by_sym: dict[str, dict[str, list[dict]]] = {}
    by_gid: dict[str, dict[str, dict]] = {}
    for sp in species_list:
        p = SHARED_ROOT / "gene_maps" / f"{sp}.tsv"
        smap: dict[str, list[dict]] = defaultdict(list)
        gmap: dict[str, dict] = {}
        if p.is_file():
            for row in read_tsv(p):
                smap[row["gene_symbol"].upper()].append(row)
                gmap[row["gene_id"]] = row
        else:
            # Fallback to BED if gene_map missing
            bp = SHARED_ROOT / "beds" / f"{sp}.bed"
            if bp.is_file():
                for row in read_tsv(bp):
                    gmap[row["gene_id"]] = row
        by_sym[sp] = smap
        by_gid[sp] = gmap
    return by_sym, by_gid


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


def build_extant_block_adjacencies(result, leaf_names: list[str]) -> dict[str, set]:
    """Extract canonical signed block adjacencies directly from each leaf's physical chromosomes."""
    by_leaf: dict[str, set] = {}
    for sp in leaf_names:
        lnode = result.nodes.get(sp)
        if lnode is None:
            by_leaf[sp] = set()
            continue
        adjs: set = set()
        for ch in lnode.chromosomes:
            seq = [
                (blk.msu_id, blk.orientation)
                for blk in ch.blocks
                if blk.status == "present" and blk.orientation in {"+", "-"}
            ]
            # Collapse consecutive runs of the same block on the same chromosome
            runs: list[tuple[str, str]] = []
            for bid, ori in seq:
                if runs and runs[-1][0] == bid:
                    continue
                runs.append((bid, ori))
            for (b1, o1), (b2, o2) in zip(runs, runs[1:]):
                if b1 == b2:
                    continue
                e1 = (b1, "t" if o1 == "+" else "h")
                e2 = (b2, "h" if o2 == "+" else "t")
                adjs.add(canonical_directed_adjacency(e1, e2))
        by_leaf[sp] = adjs
    return by_leaf


def certified_node_block_adjacencies(tree_root: TreeNode, leaf_adjs: dict[str, set]) -> dict[str, set]:
    """For each internal node N, return conflict-free signed block adjacencies observed
    on >=2 independent branches around N (left clade, right clade, outgroup complement).
    """
    all_leaves = {lf.name for lf in tree_root.iter_leaves()}
    certified: dict[str, set] = {}
    for node in tree_root.traverse("preorder"):
        if node.is_leaf():
            continue
        branch_sets = [{lf.name for lf in ch.iter_leaves()} for ch in node.children]
        node_leaves = set().union(*branch_sets)
        outside = all_leaves - node_leaves
        if outside:
            branch_sets.append(outside)
        if len(branch_sets) < 2:
            continue
        cnt: Counter = Counter()
        for b_leaves in branch_sets:
            b_adjs: set = set()
            for lf in b_leaves:
                b_adjs |= leaf_adjs.get(lf, set())
            for adj in b_adjs:
                cnt[adj] += 1
        raw = {adj for adj, c in cnt.items() if c >= 2}
        deg: Counter = Counter()
        for e1, e2 in raw:
            deg[e1] += 1
            deg[e2] += 1
        certified[node.name] = {
            (e1, e2) for e1, e2 in raw if deg[e1] == 1 and deg[e2] == 1
        }
    return certified


def compute_car_edge_mismatch(node) -> tuple[int, set, set]:
    """Check invariant: CAR chain edges == accepted directed_adjacencies."""
    car_edges: set = set()
    for ch in node.chromosomes:
        if hasattr(ch, "blocks") and ch.blocks:
            seq = [(b.msu_id, b.orientation) for b in ch.blocks if b.status == "present"]
            if len(seq) >= 2 and all(o in {"+", "-"} for _, o in seq):
                for (b1, o1), (b2, o2) in zip(seq, seq[1:]):
                    e1 = (b1, "t" if o1 == "+" else "h")
                    e2 = (b2, "h" if o2 == "+" else "t")
                    car_edges.add(canonical_directed_adjacency(e1, e2))
    accepted = set()
    if getattr(node, "directed_adjacencies", None):
        for rec in node.directed_adjacencies:
            if isinstance(rec, dict):
                if rec.get("status") == "accepted":
                    e1 = (rec["block1"], rec["end1"])
                    e2 = (rec["block2"], rec["end2"])
                    accepted.add(canonical_directed_adjacency(e1, e2))
            elif getattr(rec, "status", None) == "accepted":
                e1 = (rec.block1, rec.end1)
                e2 = (rec.block2, rec.end2)
                accepted.add(canonical_directed_adjacency(e1, e2))
    if not accepted and not car_edges:
        return 0, car_edges, accepted
    if not accepted:
        # Legacy MSU mode has undirected adjacencies only
        return 0, car_edges, car_edges
    return len(car_edges ^ accepted), car_edges, accepted


def evaluate_node(
    node_id: str,
    result,
    active_marsupials: list[str],
    fish_rows: list[dict],
    by_sym: dict[str, dict[str, list[dict]]],
    by_gid: dict[str, dict[str, dict]],
    occ: dict[tuple[str, str], list[dict]],
    cert_adjs_node: set,
    paper_targets: dict,
) -> tuple[dict, list[dict], list[dict], list[dict]]:
    node = result.nodes[node_id]
    block_to_car: dict[str, str] = {}
    block_pos_in_car: dict[str, tuple[str, int]] = {}
    for ch in node.chromosomes:
        for idx, bid in enumerate(ch.msu_order):
            block_to_car[bid] = ch.chr_id
            block_pos_in_car[bid] = (ch.chr_id, idx)
    node_blocks = set(block_to_car)

    # 1. Per-block extant marsupial chromosome distributions (ALL genes in atoms of each block)
    block_sp_chr_votes: dict[str, dict[str, Counter]] = defaultdict(lambda: defaultdict(Counter))
    block_anc_votes: dict[str, Counter] = defaultdict(Counter)
    block_paint_seg_votes: dict[str, Counter] = defaultdict(Counter)
    for (sp, gid), olist in occ.items():
        if sp not in active_marsupials:
            continue
        ginfo = by_gid.get(sp, {}).get(gid)
        if not ginfo:
            continue
        chrom = ginfo["chr"]
        for o in olist:
            bid = o["block_id"]
            if bid not in node_blocks:
                continue
            block_sp_chr_votes[bid][sp][chrom] += 1
            if sp == "Monodelphis_domestica" and chrom in MDO_CHR_TO_ANC:
                block_anc_votes[bid][MDO_CHR_TO_ANC[chrom]] += 1

    # Assign each block its dominant painting segment using (Mdo_chr, Meu_chr)
    block_dom_mdo: dict[str, str] = {}
    block_dom_meu: dict[str, str] = {}
    block_dom_anc: dict[str, str] = {}
    block_dom_paint_seg: dict[str, str] = {}
    for bid in sorted(node_blocks):
        mdo_cv = block_sp_chr_votes[bid].get("Monodelphis_domestica")
        meu_cv = block_sp_chr_votes[bid].get("Notamacropus_eugenii")
        if mdo_cv:
            mdo_c = mdo_cv.most_common(1)[0][0]
            block_dom_mdo[bid] = mdo_c
            if mdo_c in MDO_CHR_TO_ANC:
                block_dom_anc[bid] = MDO_CHR_TO_ANC[mdo_c]
        if meu_cv:
            block_dom_meu[bid] = meu_cv.most_common(1)[0][0]
        if bid in block_dom_mdo and bid in block_dom_meu:
            seg_grp = MDO_MEU_TO_SEG.get((block_dom_mdo[bid], block_dom_meu[bid]))
            if seg_grp:
                block_dom_paint_seg[bid] = seg_grp
                block_paint_seg_votes[bid][seg_grp] += 1

    # Weighted extant marsupial chromosome purity per macroblock
    w_pur_num = 0
    w_pur_den = 0
    per_sp_pur_num: Counter = Counter()
    per_sp_pur_den: Counter = Counter()
    per_sp_blocks_100: Counter = Counter()
    per_sp_blocks_tot: Counter = Counter()
    block_mean_purities: list[float] = []
    n_blocks_100 = 0
    n_blocks_95 = 0
    n_blocks_lt80 = 0
    block_rows: list[dict] = []

    for bid in sorted(node_blocks):
        sp_purs = {}
        sp_dom = {}
        tot_g = 0
        for sp in active_marsupials:
            cv = block_sp_chr_votes[bid].get(sp)
            if not cv:
                continue
            t = sum(cv.values())
            dom_c, dom_n = cv.most_common(1)[0]
            p = dom_n / t
            sp_purs[sp] = p
            sp_dom[sp] = f"{dom_c}({dom_n}/{t})"
            w_pur_num += dom_n
            w_pur_den += t
            per_sp_pur_num[sp] += dom_n
            per_sp_pur_den[sp] += t
            per_sp_blocks_tot[sp] += 1
            if dom_n == t:
                per_sp_blocks_100[sp] += 1
            tot_g += t
        if sp_purs:
            mp = sum(sp_purs.values()) / len(sp_purs)
            minp = min(sp_purs.values())
            block_mean_purities.append(mp)
            if minp == 1.0:
                n_blocks_100 += 1
            if minp >= 0.95:
                n_blocks_95 += 1
            if minp < 0.80:
                n_blocks_lt80 += 1
        else:
            mp, minp = None, None
        block_rows.append({
            "node_id": node_id,
            "block_id": bid,
            "car_id": block_to_car[bid],
            "n_marsupial_gene_obs": tot_g,
            "n_marsupials_hit": len(sp_purs),
            "dominant_anc_M": block_dom_anc.get(bid, "unknown"),
            "dominant_paint_seg": block_dom_paint_seg.get(bid, "unknown"),
            "mean_species_chr_purity": round(mp, 6) if mp is not None else "unknown",
            "min_species_chr_purity": round(minp, 6) if minp is not None else "unknown",
            "species_chr_breakdown": json.dumps(sp_dom, sort_keys=True),
        })

    per_species_purity = {
        sp: {
            "weighted_chr_purity": round(per_sp_pur_num[sp] / per_sp_pur_den[sp], 6)
            if per_sp_pur_den[sp]
            else "unknown",
            "n_genes_in_blocks": per_sp_pur_den[sp],
            "n_blocks_100pct_pure": per_sp_blocks_100[sp],
            "n_blocks_total": per_sp_blocks_tot[sp],
        }
        for sp in active_marsupials
    }

    # 2. Whole-genome M1-M6+MX metrics (weighted by M. domestica gene occurrences in blocks)
    wg_true_m: list[str] = []
    wg_pred_car: list[str] = []
    car_m_votes: dict[str, Counter] = defaultdict(Counter)
    m_car_votes: dict[str, Counter] = defaultdict(Counter)
    for (sp, gid), olist in occ.items():
        if sp != "Monodelphis_domestica":
            continue
        ginfo = by_gid.get(sp, {}).get(gid)
        if not ginfo or ginfo["chr"] not in MDO_CHR_TO_ANC:
            continue
        m_lbl = MDO_CHR_TO_ANC[ginfo["chr"]]
        placed_cars = {block_to_car[o["block_id"]] for o in olist if o["block_id"] in block_to_car}
        if len(placed_cars) == 1:
            cid = next(iter(placed_cars))
            wg_true_m.append(m_lbl)
            wg_pred_car.append(cid)
            car_m_votes[cid][m_lbl] += 1
            m_car_votes[m_lbl][cid] += 1

    wg_ari = adjusted_rand_index(wg_true_m, wg_pred_car)
    wg_hom, wg_comp = homogeneity_completeness(wg_true_m, wg_pred_car)
    wg_car_purity = (
        round(sum(cv.most_common(1)[0][1] for cv in car_m_votes.values()) / max(1, len(wg_true_m)), 6)
        if wg_true_m
        else "unknown"
    )
    wg_m_cohesion = (
        round(sum(cv.most_common(1)[0][1] for cv in m_car_votes.values()) / max(1, len(wg_true_m)), 6)
        if wg_true_m
        else "unknown"
    )
    wg_m_breakdown = {
        m: {
            "n_genes": sum(cv.values()),
            "n_cars": len(cv),
            "dominant_car": cv.most_common(1)[0][0],
            "cohesion": round(cv.most_common(1)[0][1] / sum(cv.values()), 4),
            "top_cars": dict(cv.most_common(5)),
        }
        for m, cv in sorted(m_car_votes.items())
    }

    # 3. Wet-lab FISH gene map evaluation (C1-C10, C13-C19 + M1-M6, MX)
    fish_true_seg: list[str] = []
    fish_true_m: list[str] = []
    fish_pred_car: list[str] = []
    seg_car_votes: dict[str, Counter] = defaultdict(Counter)
    seg_blk_votes: dict[str, Counter] = defaultdict(Counter)
    fish_sym_car_by_sp: dict[str, dict[str, str]] = defaultdict(dict)
    fish_sym_blk_by_sp: dict[str, dict[str, str]] = defaultdict(dict)
    seen_fish_syms: set[str] = set()

    for frow in fish_rows:
        sym = frow["gene_symbol"].upper()
        if sym in seen_fish_syms:
            continue
        seen_fish_syms.add(sym)
        seg = frow["conserved_segment"]
        anc_m = frow["ancestral_chr"]
        sym_cars: Counter = Counter()
        sym_blks: Counter = Counter()
        for sp in active_marsupials:
            hits = by_sym.get(sp, {}).get(sym) or by_sym.get(sp, {}).get(frow["raw_gene"].upper()) or []
            sp_cars: Counter = Counter()
            sp_blks: Counter = Counter()
            for h in hits:
                for o in occ.get((sp, h["gene_id"]), ()):
                    bid = o["block_id"]
                    if bid in block_to_car:
                        sp_blks[bid] += 1
                        sp_cars[block_to_car[bid]] += 1
            if sp_cars:
                top_c = sp_cars.most_common(1)[0][0]
                top_b = sp_blks.most_common(1)[0][0]
                fish_sym_car_by_sp[sym][sp] = top_c
                fish_sym_blk_by_sp[sym][sp] = top_b
                sym_cars[top_c] += 1
                sym_blks[top_b] += 1
        if sym_cars and seg != "Meu2p" and anc_m != "unknown":
            dom_c = sym_cars.most_common(1)[0][0]
            dom_b = sym_blks.most_common(1)[0][0]
            fish_true_seg.append(seg)
            fish_true_m.append(anc_m)
            fish_pred_car.append(dom_c)
            seg_car_votes[seg][dom_c] += 1
            seg_blk_votes[seg][dom_b] += 1

    # Also populate C11 and C12 from whole-genome painting boxes (Mdo4/7 + Meu5)
    # so ALL 19 segments C1-C19 can be audited for ancestral adjacencies!
    all_seg_cars: dict[str, Counter] = defaultdict(Counter)
    all_seg_blocks: dict[str, set[str]] = defaultdict(set)
    for seg, cv in seg_car_votes.items():
        all_seg_cars[seg].update(cv)
    for seg, bv in seg_blk_votes.items():
        all_seg_blocks[seg].update(bv.keys())
    for bid, pseg in block_dom_paint_seg.items():
        cid = block_to_car[bid]
        if pseg == "C12":
            all_seg_cars["C12"][cid] += 1
            all_seg_blocks["C12"].add(bid)
        elif pseg == "C11_C12":
            all_seg_cars["C11"][cid] += 1
            all_seg_blocks["C11"].add(bid)
        elif pseg == "C10" and not all_seg_blocks["C10"]:
            all_seg_cars["C10"][cid] += 1
            all_seg_blocks["C10"].add(bid)

    # Cross-clade FISH ortholog co-assignment rate (same gene symbol across different marsupial clades)
    xclade_total = 0
    xclade_same_car = 0
    xclade_same_blk = 0
    for sym, sp_car in fish_sym_car_by_sp.items():
        sp_blk = fish_sym_blk_by_sp[sym]
        items = list(sp_car.items())
        for (s1, c1), (s2, c2) in itertools.combinations(items, 2):
            if MARSUPIAL_CLADE.get(s1) == MARSUPIAL_CLADE.get(s2):
                continue
            xclade_total += 1
            if c1 == c2:
                xclade_same_car += 1
            if sp_blk[s1] == sp_blk[s2]:
                xclade_same_blk += 1

    # Random same-CAR baseline (squared CAR gene fractions)
    car_tot = sum(sum(cv.values()) for cv in car_m_votes.values())
    rand_same_car = (
        round(sum((sum(cv.values()) / car_tot) ** 2 for cv in car_m_votes.values()), 6)
        if car_tot
        else "unknown"
    )

    fish_seg_cohesion = (
        round(
            sum(cv.most_common(1)[0][1] for cv in seg_car_votes.values())
            / max(1, sum(sum(cv.values()) for cv in seg_car_votes.values())),
            6,
        )
        if seg_car_votes
        else "unknown"
    )
    fish_m_ari = adjusted_rand_index(fish_true_m, fish_pred_car)
    fish_m_hom, fish_m_comp = homogeneity_completeness(fish_true_m, fish_pred_car)
    fish_seg_ari = adjusted_rand_index(fish_true_seg, fish_pred_car)

    # 4. Evaluate Deakin 2013 ancestral inter-segment adjacencies (all 12 C_i ~ C_j joins + 9 diagnostic joins)
    car_adj_block_pairs: set[frozenset[str]] = set()
    for ch in node.chromosomes:
        for b1, b2 in zip(ch.msu_order, ch.msu_order[1:]):
            car_adj_block_pairs.add(frozenset((b1, b2)))

    anc_seg_adj_eval = []
    n_seg_same_car = 0
    n_seg_direct_adj = 0
    n_seg_evaluable = 0
    for join in paper_targets["ancestral_inter_segment_adjacencies"]:
        s1, s2 = join["seg1"], join["seg2"]
        c1_votes = all_seg_cars.get(s1, Counter())
        c2_votes = all_seg_cars.get(s2, Counter())
        if not c1_votes or not c2_votes:
            anc_seg_adj_eval.append({
                "anc_chr": join["anc_chr"],
                "join": f"{s1}~{s2}",
                "status": "unknown_unmapped",
                "same_car": False,
                "direct_block_adj": False,
            })
            continue
        n_seg_evaluable += 1
        dom_c1 = c1_votes.most_common(1)[0][0]
        dom_c2 = c2_votes.most_common(1)[0][0]
        shared_cars = sorted(set(c1_votes) & set(c2_votes))
        same_car = bool(shared_cars) and (dom_c1 == dom_c2 or bool(shared_cars))
        dom_same_car = dom_c1 == dom_c2
        b1s = all_seg_blocks.get(s1, set())
        b2s = all_seg_blocks.get(s2, set())
        # Same macroblock (merged continuously across boundary!) or directly adjacent macroblocks on same CAR
        merged_same_block = bool(b1s & b2s)
        direct_blk = merged_same_block or any(
            frozenset((x, y)) in car_adj_block_pairs for x in b1s for y in b2s
        )
        # Also check CAR order distance if on the same CAR
        min_car_dist = None
        for x in b1s:
            for y in b2s:
                cx, ix = block_pos_in_car[x]
                cy, iy = block_pos_in_car[y]
                if cx == cy:
                    d = abs(ix - iy)
                    if min_car_dist is None or d < min_car_dist:
                        min_car_dist = d
        if dom_same_car:
            n_seg_same_car += 1
        if direct_blk or (min_car_dist is not None and min_car_dist <= 2):
            n_seg_direct_adj += 1
        status = (
            "merged_in_block"
            if merged_same_block
            else ("direct_adjacent_in_car" if direct_blk else ("same_car_near" if dom_same_car else "split_across_cars"))
        )
        anc_seg_adj_eval.append({
            "anc_chr": join["anc_chr"],
            "join": f"{s1}~{s2}",
            "dom_car_1": dom_c1,
            "dom_car_2": dom_c2,
            "dominant_same_car": dom_same_car,
            "any_shared_car": bool(shared_cars),
            "direct_or_merged": direct_blk,
            "min_car_block_dist": min_car_dist if min_car_dist is not None else "unknown",
            "status": status,
        })

    # 5. Graph invariants & multi-branch parsimony-certified signed/unsigned block adjacency evaluation
    car_edge_mismatch, car_edges, model_signed = compute_car_edge_mismatch(node)
    # Filter certified adjacencies to pairs where both blocks are placed at this node
    ref_signed = {
        adj for adj in cert_adjs_node
        if adj[0][0] in node_blocks and adj[1][0] in node_blocks
    }
    ref_unsigned = {frozenset((e1[0], e2[0])) for e1, e2 in ref_signed}
    model_unsigned = {frozenset((e1[0], e2[0])) for e1, e2 in model_signed}

    signed_shared = ref_signed & model_signed
    unsigned_shared = ref_unsigned & model_unsigned

    adj_rows = []
    for adj in sorted(ref_signed | model_signed):
        in_r = adj in ref_signed
        in_m = adj in model_signed
        adj_rows.append({
            "node_id": node_id,
            "adjacency": _adj_str(adj),
            "in_certified_ref": in_r,
            "in_model": in_m,
            "status": "shared" if (in_r and in_m) else ("reference_only" if in_r else "model_only"),
        })

    # CAR composition table
    car_rows = []
    for idx, ch in enumerate(node.chromosomes, start=1):
        cid = ch.chr_id
        mv = car_m_votes.get(cid, Counter())
        mtot = sum(mv.values())
        dom_m, dom_mc = mv.most_common(1)[0] if mv else ("unknown", 0)
        segs_in_car = sorted({
            seg for seg, cv in all_seg_cars.items() if cid in cv
        })
        car_rows.append({
            "node_id": node_id,
            "car_index": idx,
            "car_id": cid,
            "n_blocks": len(ch.msu_order),
            "total_span": ch.total_span,
            "block_ids": ",".join(ch.msu_order),
            "n_mdo_genes": mtot,
            "dominant_anc_M": dom_m,
            "anc_M_purity": round(dom_mc / mtot, 6) if mtot else "unknown",
            "anc_M_breakdown": json.dumps(dict(sorted(mv.items()))),
            "fish_painting_segments": ",".join(segs_in_car),
        })

    n_main = sum(1 for ch in node.chromosomes if len(ch.msu_order) >= 2)
    n_single = sum(1 for ch in node.chromosomes if len(ch.msu_order) == 1)
    paper_target_n = paper_targets["node_targets"].get(node_id, {}).get("n_chr", "unknown")

    summary = {
        "node_id": node_id,
        "paper_n_chr": paper_target_n,
        "n_car": len(node.chromosomes),
        "n_main_car": n_main,
        "n_singleton_car": n_single,
        "n_blocks_placed": len(node_blocks),
        "n_accepted_adjacencies": len(model_signed),
        "n_ambiguous": getattr(node, "n_ambiguous", 0),
        "n_adjacency_conflicts": len(getattr(node, "adjacency_conflicts", []) or []),
        "car_edge_mismatch": car_edge_mismatch,
        "extant_purity": {
            "weighted_block_marsupial_chr_purity": round(w_pur_num / w_pur_den, 6) if w_pur_den else "unknown",
            "mean_block_marsupial_chr_purity": round(sum(block_mean_purities) / len(block_mean_purities), 6)
            if block_mean_purities
            else "unknown",
            "n_blocks_evaluable": len(block_mean_purities),
            "n_blocks_all_marsupials_100pct_pure": n_blocks_100,
            "n_blocks_all_marsupials_ge95pct_pure": n_blocks_95,
            "n_blocks_any_marsupial_lt80pct_chimeric": n_blocks_lt80,
            "by_species": per_species_purity,
        },
        "whole_genome_ancestral_M": {
            "n_genes_evaluated": len(wg_true_m),
            "car_purity_vs_M1_MX": wg_car_purity,
            "ancestral_M_cohesion_in_car": wg_m_cohesion,
            "ari_vs_M1_MX": wg_ari,
            "homogeneity_vs_M1_MX": wg_hom,
            "completeness_vs_M1_MX": wg_comp,
            "random_same_car_baseline": rand_same_car,
            "by_ancestral_M": wg_m_breakdown,
        },
        "fish_evaluation": {
            "n_fish_genes_placed": len(fish_true_m),
            "n_fish_segments_covered": len(seg_car_votes),
            "fish_segment_cohesion_in_car": fish_seg_cohesion,
            "fish_ari_vs_M1_MX": fish_m_ari,
            "fish_homogeneity_vs_M1_MX": fish_m_hom,
            "fish_completeness_vs_M1_MX": fish_m_comp,
            "fish_ari_vs_C1_C19": fish_seg_ari,
            "cross_clade_ortholog_pairs": xclade_total,
            "cross_clade_same_block_rate": round(xclade_same_blk / max(1, xclade_total), 6) if xclade_total else "unknown",
            "cross_clade_same_car_rate": round(xclade_same_car / max(1, xclade_total), 6) if xclade_total else "unknown",
            "by_segment": {
                seg: {
                    "n_genes": sum(cv.values()),
                    "dominant_car": cv.most_common(1)[0][0],
                    "cohesion": round(cv.most_common(1)[0][1] / sum(cv.values()), 4),
                    "cars": dict(cv),
                }
                for seg, cv in sorted(seg_car_votes.items())
            },
        },
        "ancestral_segment_adjacencies": {
            "n_evaluable_of_12": n_seg_evaluable,
            "n_dominant_same_car": n_seg_same_car,
            "dominant_same_car_rate": round(n_seg_same_car / max(1, n_seg_evaluable), 6) if n_seg_evaluable else "unknown",
            "n_direct_or_near_adjacent": n_seg_direct_adj,
            "direct_or_near_rate": round(n_seg_direct_adj / max(1, n_seg_evaluable), 6) if n_seg_evaluable else "unknown",
            "details": anc_seg_adj_eval,
        },
        "certified_block_adjacency": {
            "n_signed_ref": len(ref_signed),
            "n_signed_model": len(model_signed),
            "n_signed_shared": len(signed_shared),
            "signed_recall": round(len(signed_shared) / len(ref_signed), 6) if ref_signed else "unknown",
            "signed_precision": round(len(signed_shared) / len(model_signed), 6) if model_signed else "unknown",
            "n_unsigned_ref": len(ref_unsigned),
            "n_unsigned_model": len(model_unsigned),
            "n_unsigned_shared": len(unsigned_shared),
            "unsigned_recall": round(len(unsigned_shared) / len(ref_unsigned), 6) if ref_unsigned else "unknown",
            "unsigned_precision": round(len(unsigned_shared) / len(model_unsigned), 6) if model_unsigned else "unknown",
        },
    }
    return summary, block_rows, car_rows, adj_rows


def evaluate_fish_survival(
    fish_rows: list[dict],
    by_sym: dict[str, dict[str, list[dict]]],
    active_marsupials: list[str],
    run_dir: Path,
    occ: dict[tuple[str, str], list[dict]],
    root_blocks: set[str],
) -> dict:
    unique_fish = {}
    for r in fish_rows:
        sym = r["gene_symbol"].upper()
        if sym not in unique_fish:
            unique_fish[sym] = r

    target_keys: set[tuple[str, str]] = set()
    entries: list[tuple[str, str, str | None]] = []
    for sym, r in unique_fish.items():
        for sp in active_marsupials:
            hits = by_sym.get(sp, {}).get(sym) or by_sym.get(sp, {}).get(r["raw_gene"].upper()) or []
            if hits:
                gid = hits[0]["gene_id"]
                target_keys.add((sp, gid))
                entries.append((sp, sym, gid))
            else:
                entries.append((sp, sym, None))

    col_keys: set[tuple[str, str]] = set()
    col_path = run_dir / "columns.tsv"
    if col_path.is_file():
        for row in read_tsv(col_path):
            for gp in json.loads(row["seed_genes"]):
                k = (gp[0], gp[1])
                if k in target_keys:
                    col_keys.add(k)

    overlay_keys: set[tuple[str, str]] = set()
    ov_path = run_dir / "overlays.tsv"
    if ov_path.is_file():
        for row in read_tsv(ov_path):
            for gp in json.loads(row["genes"]):
                k = (gp[0], gp[1])
                if k in target_keys:
                    overlay_keys.add(k)

    stage_counts: Counter = Counter()
    by_species: dict[str, Counter] = defaultdict(Counter)
    for sp, _sym, gid in entries:
        if gid is None:
            st = "unmapped_symbol"
        else:
            k = (sp, gid)
            obs = occ.get(k, ())
            blks = {o["block_id"] for o in obs if o["block_id"] != "unknown"}
            if blks & root_blocks:
                st = "placed_in_Marsupialia"
            elif blks:
                st = "macroblock_not_in_Marsupialia"
            elif obs:
                st = "atom_excluded"
            elif k in overlay_keys:
                st = "overlay_only"
            elif k in col_keys:
                st = "column_only"
            else:
                st = "pre_column_or_filtered"
        stage_counts[st] += 1
        by_species[sp][st] += 1

    mapped_total = sum(v for k, v in stage_counts.items() if k != "unmapped_symbol")
    return {
        "total_species_symbol_pairs": len(entries),
        "mapped_species_symbol_pairs": mapped_total,
        "stage_counts": dict(sorted(stage_counts.items())),
        "macroblock_retention_of_mapped": round(
            (stage_counts["placed_in_Marsupialia"] + stage_counts["macroblock_not_in_Marsupialia"])
            / max(1, mapped_total),
            6,
        ),
        "marsupialia_placed_of_mapped": round(
            stage_counts["placed_in_Marsupialia"] / max(1, mapped_total), 6
        ),
        "by_species": {sp: dict(sorted(c.items())) for sp, c in sorted(by_species.items())},
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--coll-dir", type=Path, default=None)
    parser.add_argument("--tree", type=Path, default=BENCH / "inputs/tree.nwk")
    parser.add_argument("--ploidy", type=Path, default=BENCH / "inputs/ploidy.tsv")
    parser.add_argument("--route", choices=("contiguous", "legacy_msu"), default="contiguous")
    parser.add_argument("--clsb", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--spanning", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--min-block-columns", type=int, default=120)
    parser.add_argument("--outgroup-recovery", action="store_true", default=False)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    tree_newick = args.tree.read_text(encoding="utf-8").strip()
    tree_root = TreeNode.from_newick(tree_newick).ensure_node_names()
    leaf_names = [lf.name for lf in tree_root.iter_leaves()]
    active_marsupials = [sp for sp in MARSUPIAL_SPECIES if sp in leaf_names]

    cfg = KaryotypeConfig(
        min_block_columns=args.min_block_columns,
        clsb_merge=args.clsb,
        outgroup_recovery=args.outgroup_recovery,
    )
    if args.route == "contiguous":
        result = reconstruct_contiguous_karyotypes(
            args.run_dir,
            tree_newick=tree_newick,
            ploidy_path=args.ploidy if args.ploidy.is_file() else None,
            config=cfg,
            spanning_coll_dir=args.coll_dir if (args.spanning and args.coll_dir) else None,
        )
    else:
        result = reconstruct_legacy_msu_karyotypes(
            args.run_dir,
            tree_newick=tree_newick,
            ploidy_path=args.ploidy if args.ploidy.is_file() else None,
            min_msu_columns=args.min_block_columns,
        )

    paper_targets = json.loads((BENCH / "inputs/paper_targets.json").read_text(encoding="utf-8"))
    fish_rows = read_tsv(BENCH / "inputs/paper_fish_genes.tsv")
    by_sym, by_gid = load_gene_maps(leaf_names)
    occ, _atom_rank = load_model_occurrences(result, args.run_dir)
    leaf_adjs = build_extant_block_adjacencies(result, leaf_names)
    cert_adjs = certified_node_block_adjacencies(tree_root, leaf_adjs)

    internal_nodes = [
        n.name for n in tree_root.traverse("preorder")
        if not n.is_leaf() and n.name in result.nodes
    ]
    node_summaries = {}
    all_block_rows = []
    all_car_rows = []
    all_adj_rows = []
    for nid in internal_nodes:
        nsum, brows, crows, arows = evaluate_node(
            nid, result, active_marsupials, fish_rows, by_sym, by_gid, occ,
            cert_adjs.get(nid, set()), paper_targets,
        )
        node_summaries[nid] = nsum
        all_block_rows.extend(brows)
        all_car_rows.extend(crows)
        all_adj_rows.extend(arows)

    mars_node = result.nodes.get("Marsupialia")
    mars_blocks = {b for ch in mars_node.chromosomes for b in ch.msu_order} if mars_node else set()
    survival = evaluate_fish_survival(fish_rows, by_sym, active_marsupials, args.run_dir, occ, mars_blocks)

    branch_events = []
    for br in result.branches:
        ev_counts = Counter(
            e.get("kind", e.get("event_type", e.get("type", "unknown")))
            if isinstance(e, dict)
            else getattr(e, "kind", "unknown")
            for e in br.events
        )
        branch_events.append({
            "parent": br.parent,
            "child": br.child,
            "n_events": len(br.events),
            "n_fusions": br.n_fusions,
            "n_fissions": br.n_fissions,
            "n_family_losses": br.n_family_losses,
            "has_wgd": br.has_wgd,
            "event_counts": dict(sorted(ev_counts.items())),
        })

    leaf_cars = {
        lf.name: len(result.nodes[lf.name].chromosomes)
        for lf in tree_root.iter_leaves()
        if lf.name in result.nodes
    }

    contig_meta = result.meta.get("contiguous", {})
    span_meta = result.meta.get("spanning_arbitration", {})
    payload = {
        "config": {
            "run_dir": str(args.run_dir),
            "route": args.route,
            "clsb": args.clsb,
            "spanning": args.spanning,
            "min_block_columns": args.min_block_columns,
            "outgroup_recovery": args.outgroup_recovery,
        },
        "model_overview": {
            "n_macroblocks": len(result.msus),
            "ref_genomes": result.meta.get("ref_genomes", []),
            "basal_outgroups": contig_meta.get("basal_outgroups", []),
            "spanning_status": span_meta.get("status", "unknown"),
            "n_spanning_corroborated_pairs": len(span_meta.get("corroborated_pairs", [])),
            "leaf_n_car": leaf_cars,
        },
        "nodes": node_summaries,
        "fish_survival": survival,
        "branches": branch_events,
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    stem = args.out.with_suffix("")
    if all_block_rows:
        write_tsv(Path(f"{stem}_block_purity.tsv"), list(all_block_rows[0].keys()), all_block_rows)
    if all_car_rows:
        write_tsv(Path(f"{stem}_car_composition.tsv"), list(all_car_rows[0].keys()), all_car_rows)
    if all_adj_rows:
        write_tsv(Path(f"{stem}_adjacencies.tsv"), list(all_adj_rows[0].keys()), all_adj_rows)

    ms = node_summaries.get("Marsupialia", {})
    print(f"=== {args.out.name} ({args.route}, clsb={args.clsb}, span={args.spanning}, m={args.min_block_columns}) ===")
    print(f"Macroblocks: {len(result.msus)} | Spanning corroborated: {payload['model_overview']['n_spanning_corroborated_pairs']}")
    for nid in internal_nodes:
        ns = node_summaries[nid]
        ep = ns["extant_purity"]["weighted_block_marsupial_chr_purity"]
        wm = ns["whole_genome_ancestral_M"]
        fi = ns["fish_evaluation"]
        sa = ns["ancestral_segment_adjacencies"]
        cb = ns["certified_block_adjacency"]
        print(
            f"  {nid:16s}: CAR={ns['n_car']:2d} ({ns['n_main_car']}+{ns['n_singleton_car']}, paper={ns['paper_n_chr']}) | "
            f"ext_pur={ep} | M_pur={wm['car_purity_vs_M1_MX']} M_coh={wm['ancestral_M_cohesion_in_car']} M_ARI={wm['ari_vs_M1_MX']} | "
            f"FISH_seg_coh={fi['fish_segment_cohesion_in_car']} seg_adj={sa['n_dominant_same_car']}/{sa['n_evaluable_of_12']} | "
            f"cert_signed={cb['n_signed_shared']}/{cb['n_signed_ref']} ({cb['signed_recall']}) | mis={ns['car_edge_mismatch']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
