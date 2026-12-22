#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Comprehensive structural evaluation of PANCAKE reconstructions on Kim et al. (2017)
21-genome eutherian benchmark (PNAS 114:E5379-E5388).

Evaluates strictly SEPARATELY:
  (a) Raw reconstructed ancestral chromosome fragments (RACFs / CARs) vs DESCHRAMBLER raw RACFs
  (b) Paper-curated complete ancestral chromosomes (EUT1..20+X / 2n=44 vs FISH 2n=46, BOR..HUC)
Plus:
  - Block purity (per-species extant chromosomes + raw RACF + curated chromosomes)
  - Directed & undirected block adjacency recall & precision (all & prob>=0.90)
  - Block order & orientation concordance (inversions & Kim 2017 Fig. 2/3 landmarks)
  - Inter-chromosomal rearrangements (Table 2 16-event FISH benchmark + HSA2 fusion)
  - Branch evolutionary breakpoint concordance vs Kim 2017 Fig. 1 (11 primate-lineage branches)
  - Gene survival across multigenome pipeline stages & graph invariant car_edge_mismatch == 0
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

REPO = Path(__file__).resolve().parents[4]
BENCH = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.ancestral import (  # noqa: E402
    KaryotypeConfig,
    canonical_directed_adjacency,
    reconstruct_contiguous_karyotypes,
)
from pancake.ancestral.legacy import reconstruct_legacy_msu_karyotypes  # noqa: E402
from pancake.sim.tree import TreeNode  # noqa: E402

KIM_ANCESTORS = ("EUT", "BOR", "EUA", "SIM", "CAT", "GAP", "HUC")
EXTRA_NODES = ("Laurasiatheria", "Afrotheria", "Glires")
SCAFFOLD_SPECIES = {"Cavia_porcellus", "Trichechus_manatus", "Echinops_telfairi"}
OUTGROUP_SPECIES = {"Monodelphis_domestica", "Gallus_gallus"}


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


def adjusted_rand_index(labels_true: list[str], labels_pred: list[str]) -> float:
    n = len(labels_true)
    if n < 2:
        return 0.0
    comb2 = lambda k: k * (k - 1) / 2.0
    nij = Counter(zip(labels_true, labels_pred))
    ai = Counter(labels_true)
    bj = Counter(labels_pred)
    sum_nij = sum(comb2(v) for v in nij.values())
    sum_ai = sum(comb2(v) for v in ai.values())
    sum_bj = sum(comb2(v) for v in bj.values())
    total = comb2(n)
    if total == 0:
        return 0.0
    expected = (sum_ai * sum_bj) / total
    max_idx = 0.5 * (sum_ai + sum_bj)
    denom = max_idx - expected
    return round((sum_nij - expected) / denom, 6) if denom != 0 else 0.0


def homogeneity_completeness(labels_true: list[str], labels_pred: list[str]) -> tuple[float, float]:
    n = len(labels_true)
    if n == 0:
        return 0.0, 0.0
    c_true = Counter(labels_true)
    c_pred = Counter(labels_pred)
    c_joint = Counter(zip(labels_true, labels_pred))
    h_true = -sum((v / n) * math.log(v / n) for v in c_true.values())
    h_pred = -sum((v / n) * math.log(v / n) for v in c_pred.values())
    mi = sum(
        (v / n) * math.log((v * n) / (c_true[t] * c_pred[p]))
        for (t, p), v in c_joint.items()
    )
    hom = mi / h_true if h_true > 0 else 1.0
    comp = mi / h_pred if h_pred > 0 else 1.0
    return round(hom, 6), round(comp, 6)


def spearman_corr(xs: list[float], ys: list[float]) -> float | str:
    n = len(xs)
    if n < 3:
        return "unknown"
    def ranks(vals):
        order = sorted(range(n), key=lambda i: vals[i])
        r = [0.0] * n
        i = 0
        while i < n:
            j = i
            while j + 1 < n and vals[order[j + 1]] == vals[order[i]]:
                j += 1
            avg = 0.5 * (i + j) + 1.0
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    rx, ry = ranks(xs), ranks(ys)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = math.sqrt(sum((a - mx) ** 2 for a in rx))
    dy = math.sqrt(sum((b - my) ** 2 for b in ry))
    return round(num / (dx * dy), 4) if (dx > 0 and dy > 0) else "unknown"


def pearson_corr(xs: list[float], ys: list[float]) -> float | str:
    n = len(xs)
    if n < 3:
        return "unknown"
    mx, my = sum(xs) / n, sum(ys) / n
    num = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    dx = math.sqrt(sum((a - mx) ** 2 for a in xs))
    dy = math.sqrt(sum((b - my) ** 2 for b in ys))
    return round(num / (dx * dy), 4) if (dx > 0 and dy > 0) else "unknown"


def build_human_grch38_to_hg19_crosswalk(
    hsa_gmap_path: Path, grch37_genes_path: Path
) -> tuple[dict[str, dict], dict]:
    """Map GRCh38 Homo_sapiens BED gene_ids -> hg19 coordinates via gene_symbol + same chr."""
    g37_by_chr_sym: dict[tuple[str, str], dict] = {}
    g37_by_sym: dict[str, dict] = {}
    for r in read_tsv(grch37_genes_path):
        rec = {
            "hg19_chr": r["hg19_chr"],
            "hg19_start": int(r["hg19_start"]),
            "hg19_end": int(r["hg19_end"]),
            "hg19_mid": 0.5 * (int(r["hg19_start"]) + int(r["hg19_end"])),
            "hg19_strand": r["hg19_strand"],
        }
        g37_by_chr_sym[(r["hg19_chr"], r["gene_symbol"])] = rec
        g37_by_sym.setdefault(r["gene_symbol"], rec)

    mapped: dict[str, dict] = {}
    n_total = 0
    n_exact_chr_sym = 0
    n_sym_only = 0
    for r in read_tsv(hsa_gmap_path):
        n_total += 1
        gid = r["gene_id"]
        sym = r["gene_symbol"]
        chrom = r["chr"]
        rec = g37_by_chr_sym.get((chrom, sym))
        if rec is not None:
            n_exact_chr_sym += 1
            mapped[gid] = {
                **rec,
                "grch38_chr": chrom,
                "grch38_start": int(r["start"]),
                "grch38_end": int(r["end"]),
                "gene_symbol": sym,
            }
        elif sym and sym in g37_by_sym and g37_by_sym[sym]["hg19_chr"] == chrom:
            n_sym_only += 1
            mapped[gid] = {
                **g37_by_sym[sym],
                "grch38_chr": chrom,
                "grch38_start": int(r["start"]),
                "grch38_end": int(r["end"]),
                "gene_symbol": sym,
            }

    audit = {
        "n_grch38_bed_genes": n_total,
        "n_mapped_to_hg19": len(mapped),
        "mapped_rate": round(len(mapped) / max(1, n_total), 6),
    }
    return mapped, audit


def map_human_genes_to_deschrambler_sfs(
    hsa_hg19: dict[str, dict], sfs_tsv: Path
) -> tuple[dict[str, dict], dict[str, dict]]:
    """Assign each mapped human gene to its containing DESCHRAMBLER SF for one ancestor."""
    sfs_by_chr: dict[str, list[dict]] = defaultdict(list)
    sf_meta: dict[str, dict] = {}
    for r in read_tsv(sfs_tsv):
        hc = r["hg19_chr"]
        hs, he = int(r["hg19_start"]), int(r["hg19_end"])
        if hc == "NA" or hs < 0:
            continue
        rec = {
            "sf_id": r["sf_id"],
            "racf_id": r["racf_id"],
            "curated_chr": r["curated_chr"],
            "racf_pos_idx": int(r["racf_pos_idx"]),
            "racf_ori": r["racf_ori"],
            "hg19_chr": hc,
            "hg19_start": hs,
            "hg19_end": he,
            "hg19_ori": r["hg19_ori"],
        }
        sfs_by_chr[hc].append(rec)
        sf_meta[r["sf_id"]] = rec
    for hc in sfs_by_chr:
        sfs_by_chr[hc].sort(key=lambda x: (x["hg19_start"], x["hg19_end"]))

    # Binary search / sweep per chromosome
    gene_to_sf: dict[str, dict] = {}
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
            # Check nearby intervals
            for j in range(max(0, si - 2), min(ns, si + 3)):
                sf = slist[j]
                if sf["hg19_start"] <= mid <= sf["hg19_end"]:
                    gene_to_sf[gid] = sf
                    break
    return gene_to_sf, sf_meta


def _resolve_panel_path(raw: str) -> Path:
    p = Path(os.path.expandvars(raw.strip())).expanduser()
    if p.is_absolute():
        return p
    parts = p.parts
    env_map = {
        "shared_vertebrates": "SHARED_VERTEBRATES",
        "eutherian_kim2017": "EUTHERIAN_CACHE",
    }
    if parts and parts[0] in env_map:
        override = os.environ.get(env_map[parts[0]], "").strip()
        if override:
            return Path(override).expanduser().joinpath(*parts[1:])
    cand = _resolve_data_root() / p
    if cand.exists():
        return cand
    repo_cand = Path(__file__).resolve().parents[4] / p
    return repo_cand if repo_cand.exists() else cand


def load_beds(panel_tsv: Path) -> dict[str, dict[str, dict]]:
    out: dict[str, dict[str, dict]] = {}
    for row in read_tsv(panel_tsv):
        sp = row["label"]
        bed_p = _resolve_panel_path(row["bed"])
        if not bed_p.is_file():
            raise SystemExit(
                f"Missing external BED for {sp}: {bed_p}. "
                "Set PANCAKE_DATA_ROOT (or PANCAKE_EXTERNAL_ROOT / SHARED_VERTEBRATES) to your local pancake_benchmarks directory."
            )
        gmap: dict[str, dict] = {}
        for r in read_tsv(bed_p):
            gmap[r["gene_id"]] = {
                "chr": r["chr"],
                "start": int(r["start"]),
                "end": int(r["end"]),
                "order": int(r["order"]),
                "strand": r["strand"],
            }
        out[sp] = gmap
    return out


def load_model_occurrences(
    result, run_dir: Path
) -> tuple[dict[tuple[str, str], list[dict]], dict[str, dict[str, int]]]:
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


def get_block_human_orientation(result) -> dict[str, tuple[str, str, int, int]]:
    """Return block_id -> (hsa_chr, ori_in_hsa_chr, pos_idx, span) from Homo_sapiens ChromosomeView.blocks."""
    out: dict[str, tuple[str, str, int, int]] = {}
    hsa_node = result.nodes.get("Homo_sapiens")
    if hsa_node is None:
        return out
    for ch in hsa_node.chromosomes:
        blocks = getattr(ch, "blocks", None)
        if blocks:
            for idx, blk in enumerate(blocks):
                ori = blk.orientation if blk.orientation in ("+", "-") else "+"
                out[blk.msu_id] = (ch.chr_id, ori, idx, len(blocks))
        else:
            for idx, b in enumerate(ch.msu_order):
                out[b] = (ch.chr_id, "+", idx, len(ch.msu_order))
    return out


def _clustering_metrics(true_labels: list[str], pred_labels: list[str]) -> dict:
    if not true_labels:
        return {
            "n_items": 0,
            "ari": "unknown",
            "homogeneity": "unknown",
            "completeness": "unknown",
            "cohesion_true_in_pred": "unknown",
            "purity_pred_in_true": "unknown",
        }
    ari = adjusted_rand_index(true_labels, pred_labels)
    hom, comp = homogeneity_completeness(true_labels, pred_labels)
    by_true: dict[str, Counter] = defaultdict(Counter)
    by_pred: dict[str, Counter] = defaultdict(Counter)
    for t, p in zip(true_labels, pred_labels):
        by_true[t][p] += 1
        by_pred[p][t] += 1
    cohesion = sum(c.most_common(1)[0][1] for c in by_true.values()) / len(true_labels)
    purity = sum(c.most_common(1)[0][1] for c in by_pred.values()) / len(true_labels)
    return {
        "n_items": len(true_labels),
        "ari": ari,
        "homogeneity": hom,
        "completeness": comp,
        "cohesion_true_in_pred": round(cohesion, 6),
        "purity_pred_in_true": round(purity, 6),
    }


def _block_purity_against(block_votes: dict[str, Counter]) -> dict:
    num = 0
    den = 0
    n_100 = 0
    n_95 = 0
    n_lt80 = 0
    for b, cnt in block_votes.items():
        tot = sum(cnt.values())
        if tot == 0:
            continue
        top = cnt.most_common(1)[0][1]
        p = top / tot
        num += top
        den += tot
        if p >= 0.999999:
            n_100 += 1
        if p >= 0.95:
            n_95 += 1
        if p < 0.80:
            n_lt80 += 1
    n_eval = len([c for c in block_votes.values() if sum(c.values()) > 0])
    return {
        "n_blocks_evaluable": n_eval,
        "weighted_purity": round(num / den, 6) if den else "unknown",
        "n_blocks_100pct": n_100,
        "n_blocks_ge95pct": n_95,
        "n_blocks_lt80pct": n_lt80,
    }


def evaluate_kim_ancestor(
    anc: str,
    result,
    targets: dict,
    hsa_hg19: dict[str, dict],
    gene_to_sf: dict[str, dict],
    sf_meta: dict[str, dict],
    desc_adjs: list[dict],
    occ: dict[tuple[str, str], list[dict]],
    atom_rank: dict[str, dict[str, int]],
    hsa_block_ori: dict[str, tuple[str, str, int, int]],
    all_beds: dict[str, dict[str, dict]],
) -> tuple[dict, list[dict], list[dict]]:
    node = result.nodes[anc]
    state = result.nodes_result.nodes[anc]
    node_blocks = {b for ch in node.chromosomes for b in ch.msu_order}
    block_to_car = {b: ch.chr_id for ch in node.chromosomes for b in ch.msu_order}
    block_to_ori_in_car: dict[str, str] = {}
    car_block_orders: dict[str, list[tuple[str, str]]] = {}
    for ch in node.chromosomes:
        blocks = getattr(ch, "blocks", None)
        if blocks:
            seq = [(blk.msu_id, blk.orientation if blk.orientation in ("+", "-") else "+") for blk in blocks]
        else:
            seq = [(b, "+") for b in ch.msu_order]
        car_block_orders[ch.chr_id] = seq
        for b, o in seq:
            block_to_ori_in_car[b] = o

    # Graph invariant check
    is_directed = bool(getattr(state, "directed_adjacencies", None)) or bool(
        getattr(state, "oriented_chromosomes", None)
    )
    car_edges = set()
    if is_directed:
        for och in state.oriented_chromosomes:
            for (b1, o1), (b2, o2) in zip(och, och[1:]):
                e1 = (b1, "t" if o1 == "+" else "h")
                e2 = (b2, "h" if o2 == "+" else "t")
                car_edges.add(canonical_directed_adjacency(e1, e2))
        accepted_edges = set(state.directed_adjacencies)
        conflicts = list(getattr(state, "adjacency_conflicts", ()))
        car_edge_mismatch = len(car_edges ^ accepted_edges)
    else:
        accepted_edges = set()
        conflicts = []
        car_edge_mismatch = -1

    # Map every Homo_sapiens gene placed in `anc` to its PANCAKE block, CAR, and DESCHRAMBLER SF/RACF/Curated
    block_raw_racf_votes: dict[str, Counter] = defaultdict(Counter)
    block_curated_votes: dict[str, Counter] = defaultdict(Counter)
    block_hsa_chr_votes: dict[str, Counter] = defaultdict(Counter)
    block_sf_pos: dict[str, list[tuple[int, str, str]]] = defaultdict(list)  # block -> [(racf_pos_idx, racf_id, racf_ori)]
    sf_block_votes: dict[str, Counter] = defaultdict(Counter)
    sf_car_votes: dict[str, Counter] = defaultdict(Counter)
    sf_atom_ranks: dict[tuple[str, str], list[int]] = defaultdict(list)

    gene_true_racf: list[str] = []
    gene_true_curated: list[str] = []
    gene_pred_car: list[str] = []
    gene_pred_block: list[str] = []

    for gid, sf in gene_to_sf.items():
        obs = [o for o in occ.get(("Homo_sapiens", gid), ()) if o["block_id"] in node_blocks]
        if not obs:
            continue
        # Primary block for this human gene
        b_cnt = Counter(o["block_id"] for o in obs)
        bid = b_cnt.most_common(1)[0][0]
        cid = block_to_car[bid]
        racf = sf["racf_id"]
        curated = sf["curated_chr"]
        block_raw_racf_votes[bid][racf] += 1
        block_curated_votes[bid][curated] += 1
        block_hsa_chr_votes[bid][sf["hg19_chr"]] += 1
        block_sf_pos[bid].append((sf["racf_pos_idx"], racf, sf["racf_ori"]))
        sf_block_votes[sf["sf_id"]][bid] += 1
        sf_car_votes[sf["sf_id"]][cid] += 1
        for o in obs:
            if o["block_id"] == bid and o["atom_id"] in atom_rank.get(bid, {}):
                sf_atom_ranks[(sf["sf_id"], bid)].append(atom_rank[bid][o["atom_id"]])

        gene_true_racf.append(racf)
        gene_true_curated.append(curated)
        gene_pred_car.append(cid)
        gene_pred_block.append(bid)

    # Compute block orientation relative to human genomic coordinates (hg19/GRCh38)
    # Using atom_rank correlation with human gene order along block's dominant human chromosome
    block_hsa_dir: dict[str, str] = {}
    for bid in node_blocks:
        if bid in hsa_block_ori:
            block_hsa_dir[bid] = hsa_block_ori[bid][1]
        else:
            block_hsa_dir[bid] = "+"

    # Assign each DESCHRAMBLER SF to its dominant PANCAKE block (if mapped)
    sf_to_block: dict[str, str] = {}
    sf_to_car: dict[str, str] = {}
    for sf_id, cnt in sf_block_votes.items():
        sf_to_block[sf_id] = cnt.most_common(1)[0][0]
    for sf_id, cnt in sf_car_votes.items():
        sf_to_car[sf_id] = cnt.most_common(1)[0][0]

    # Signed & unsigned adjacency evaluation against DESCHRAMBLER Ancestor.APCF
    # In DESCHRAMBLER: SF `i` with orientation `ori` (`+` = same as hg19, `-` = opposite of hg19)
    # In PANCAKE: block `b` has orientation `block_hsa_dir[b]` in Homo_sapiens (`+` = block h->t runs hg19 low->high;
    # `-` = block h->t runs hg19 high->low).
    # Therefore, traversing SF `i` in DESCHRAMBLER `ori` traverses PANCAKE block `b` in direction:
    #   effective_dir = '+' if (ori == block_hsa_dir[b]) else '-'
    # Leaving SF1 -> entering SF2 connects:
    #   end1 = 't' if eff1 == '+' else 'h'
    #   end2 = 'h' if eff2 == '+' else 't'
    ref_signed_all = set()
    ref_unsigned_all = set()
    ref_signed_hi = set()
    ref_unsigned_hi = set()

    n_sf_adj_both_mapped = 0
    n_sf_adj_same_car = 0
    n_sf_adj_same_block = 0
    n_within_block_order_ok = 0
    n_within_block_order_conflict = 0

    for a in desc_adjs:
        sf1, sf2 = a["sf1"], a["sf2"]
        if sf1 not in sf_to_block or sf2 not in sf_to_block:
            continue
        n_sf_adj_both_mapped += 1
        b1, b2 = sf_to_block[sf1], sf_to_block[sf2]
        c1, c2 = sf_to_car[sf1], sf_to_car[sf2]
        if c1 == c2:
            n_sf_adj_same_car += 1
        prob = float(a["prob"]) if a["prob"] != "NA" else 1.0
        o1, o2 = a["ori1"], a["ori2"]

        if b1 == b2:
            n_sf_adj_same_block += 1
            # Check within-block SF order consistency with PANCAKE atom rank
            r1s = sf_atom_ranks.get((sf1, b1), [])
            r2s = sf_atom_ranks.get((sf2, b1), [])
            if r1s and r2s:
                m1, m2 = statistics.median(r1s), statistics.median(r2s)
                if m1 != m2:
                    # Expected rank delta sign: if block_hsa_dir == '+', increasing hg19 => increasing rank
                    eff = "+" if (o1 == block_hsa_dir.get(b1, "+")) else "-"
                    obs_inc = (m2 > m1)
                    exp_inc = (eff == "+")
                    if obs_inc == exp_inc:
                        n_within_block_order_ok += 1
                    else:
                        n_within_block_order_conflict += 1
            continue

        eff1 = "+" if (o1 == block_hsa_dir.get(b1, "+")) else "-"
        eff2 = "+" if (o2 == block_hsa_dir.get(b2, "+")) else "-"
        e1 = (b1, "t" if eff1 == "+" else "h")
        e2 = (b2, "h" if eff2 == "+" else "t")
        s_adj = canonical_directed_adjacency(e1, e2)
        u_adj = tuple(sorted((b1, b2)))
        ref_signed_all.add(s_adj)
        ref_unsigned_all.add(u_adj)
        if prob >= 0.90:
            ref_signed_hi.add(s_adj)
            ref_unsigned_hi.add(u_adj)

    mapped_blocks = set(sf_to_block.values())
    model_signed = {
        e for e in accepted_edges if e[0][0] in mapped_blocks and e[1][0] in mapped_blocks
    }
    model_unsigned = set()
    for ch in node.chromosomes:
        for b1, b2 in zip(ch.msu_order, ch.msu_order[1:]):
            if b1 in mapped_blocks and b2 in mapped_blocks:
                model_unsigned.add(tuple(sorted((b1, b2))))

    signed_shared_all = model_signed & ref_signed_all
    unsigned_shared_all = model_unsigned & ref_unsigned_all
    signed_shared_hi = model_signed & ref_signed_hi
    unsigned_shared_hi = model_unsigned & ref_unsigned_hi

    # Classify model-only edges (are they bridging a RACF break inside the same curated chr or same HSA chr?)
    block_dom_racf = {b: c.most_common(1)[0][0] for b, c in block_raw_racf_votes.items() if c}
    block_dom_curated = {b: c.most_common(1)[0][0] for b, c in block_curated_votes.items() if c}
    block_dom_hsa = {b: c.most_common(1)[0][0] for b, c in block_hsa_chr_votes.items() if c}
    model_only_cls = Counter()
    for e in sorted(model_signed - ref_signed_all):
        b1, b2 = e[0][0], e[1][0]
        u = tuple(sorted((b1, b2)))
        if u in ref_unsigned_all:
            model_only_cls["unsigned_match_ori_diff"] += 1
        elif block_dom_racf.get(b1) == block_dom_racf.get(b2):
            model_only_cls["same_raw_racf_non_adjacent_block"] += 1
        elif anc == "EUT" and block_dom_curated.get(b1) == block_dom_curated.get(b2):
            model_only_cls["bridges_racf_gap_within_curated_chr"] += 1
        elif block_dom_hsa.get(b1) == block_dom_hsa.get(b2):
            model_only_cls["same_hsa_chr_across_racf_gap"] += 1
        else:
            model_only_cls["different_racf_and_hsa_chr"] += 1

    # Block Order & Orientation Concordance (INVERSIONS!) per CAR
    car_ori_agree = 0
    car_ori_total = 0
    car_order_concordant_pairs = 0
    car_order_total_pairs = 0
    car_rows = []

    for ch in node.chromosomes:
        cid = ch.chr_id
        mapped_seq = []
        for b, car_ori in car_block_orders[cid]:
            if b not in block_dom_racf:
                continue
            racf = block_dom_racf[b]
            positions = [p for p, r, _ in block_sf_pos[b] if r == racf]
            oris_in_racf = [o for _, r, o in block_sf_pos[b] if r == racf]
            if not positions:
                continue
            med_pos = statistics.median(positions)
            dom_racf_ori = Counter(oris_in_racf).most_common(1)[0][0]
            # Expected orientation of block `b` inside CAR relative to DESCHRAMBLER RACF:
            # Traversing CAR '+' traverses block `b` in `car_ori`, which traverses hg19 in:
            #   hsa_dir_in_car = '+' if (car_ori == block_hsa_dir[b]) else '-'
            # DESCHRAMBLER traverses hg19 in `dom_racf_ori`.
            # Relative sign = '+' if hsa_dir_in_car == dom_racf_ori else '-'
            hsa_dir_in_car = "+" if (car_ori == block_hsa_dir.get(b, "+")) else "-"
            rel_sign = "+" if (hsa_dir_in_car == dom_racf_ori) else "-"
            mapped_seq.append((b, racf, block_dom_curated.get(b, racf), med_pos, rel_sign))

        dom_racf = Counter(x[1] for x in mapped_seq).most_common(1)[0][0] if mapped_seq else "unmapped"
        dom_curated = Counter(x[2] for x in mapped_seq).most_common(1)[0][0] if mapped_seq else "unmapped"
        on_dom = [x for x in mapped_seq if x[1] == dom_racf]
        ori_match = 0
        order_conc = 0
        order_tot = 0
        if len(on_dom) >= 2:
            # Account for global CAR flip symmetry
            n_plus = sum(1 for x in on_dom if x[4] == "+")
            n_minus = len(on_dom) - n_plus
            ori_match = max(n_plus, n_minus)
            car_ori_agree += ori_match
            car_ori_total += len(on_dom)

            pos_list = [x[3] for x in on_dom]
            n_inc = 0
            n_dec = 0
            for i in range(len(pos_list)):
                for j in range(i + 1, len(pos_list)):
                    if pos_list[i] < pos_list[j]:
                        n_inc += 1
                    elif pos_list[i] > pos_list[j]:
                        n_dec += 1
            order_tot = n_inc + n_dec
            order_conc = max(n_inc, n_dec)
            car_order_concordant_pairs += order_conc
            car_order_total_pairs += order_tot

        car_rows.append({
            "ancestor": anc,
            "car_id": cid,
            "n_blocks": len(ch.msu_order),
            "n_mapped_blocks": len(mapped_seq),
            "dominant_raw_racf": dom_racf,
            "dominant_curated_chr": dom_curated,
            "n_blocks_on_dom_racf": len(on_dom),
            "ori_concordance": round(ori_match / len(on_dom), 4) if len(on_dom) >= 2 else "NA",
            "order_concordance": round(order_conc / order_tot, 4) if order_tot > 0 else "NA",
            "hsa_chrs": ",".join(
                f"{hc}:{cnt}"
                for hc, cnt in Counter(
                    block_dom_hsa.get(b, "?") for b in ch.msu_order if b in block_dom_hsa
                ).most_common(4)
            ),
        })

    # Per-curated-chromosome breakdown for EUT (EUT1..EUT20 + EUTX)
    curated_breakdown = {}
    if anc == "EUT":
        by_cur_car: dict[str, Counter] = defaultdict(Counter)
        for cur, car in zip(gene_true_curated, gene_pred_car):
            by_cur_car[cur][car] += 1
        for cur_id in sorted(by_cur_car):
            cnt = by_cur_car[cur_id]
            tot = sum(cnt.values())
            top_car, top_n = cnt.most_common(1)[0]
            sig_cars = [c for c, n in cnt.most_common() if n >= max(10, 0.05 * tot)]
            curated_breakdown[cur_id] = {
                "n_genes": tot,
                "n_cars_ge5pct": len(sig_cars),
                "dominant_car": top_car,
                "dominant_car_frac": round(top_n / tot, 4),
                "top_cars": {c: n for c, n in cnt.most_common(4)},
            }

    # Per-species extant chromosome purity (for EUT macroblocks across all 19 eutherians!)
    extant_purity_summary = {}
    block_rows = []
    if anc == "EUT":
        sp_num = Counter()
        sp_den = Counter()
        sp_100 = Counter()
        sp_eval = Counter()
        eutherians = sorted(sp for sp in all_beds if sp not in OUTGROUP_SPECIES)
        # Collect block -> species -> chr counts
        blk_sp_chr: dict[str, dict[str, Counter]] = defaultdict(lambda: defaultdict(Counter))
        for (sp, gid), obs in occ.items():
            if sp not in all_beds:
                continue
            ginfo = all_beds[sp].get(gid)
            if ginfo is None:
                continue
            for o in obs:
                bid = o["block_id"]
                if bid in node_blocks:
                    blk_sp_chr[bid][sp][ginfo["chr"]] += 1

        for bid in sorted(node_blocks):
            for sp in eutherians:
                cnt = blk_sp_chr[bid].get(sp)
                if not cnt:
                    continue
                tot = sum(cnt.values())
                top = cnt.most_common(1)[0][1]
                sp_num[sp] += top
                sp_den[sp] += tot
                sp_eval[sp] += 1
                if top == tot:
                    sp_100[sp] += 1
            block_rows.append({
                "ancestor": anc,
                "block_id": bid,
                "car_id": block_to_car[bid],
                "dom_raw_racf": block_dom_racf.get(bid, "unmapped"),
                "dom_curated_chr": block_dom_curated.get(bid, "unmapped"),
                "dom_hsa_chr": block_dom_hsa.get(bid, "unmapped"),
                "n_hsa_genes": sum(block_raw_racf_votes[bid].values()),
                "raw_racf_purity": round(
                    block_raw_racf_votes[bid].most_common(1)[0][1] / sum(block_raw_racf_votes[bid].values()), 4
                ) if block_raw_racf_votes[bid] else "NA",
                "curated_chr_purity": round(
                    block_curated_votes[bid].most_common(1)[0][1] / sum(block_curated_votes[bid].values()), 4
                ) if block_curated_votes[bid] else "NA",
            })

        per_sp = {}
        chr_num = chr_den = scf_num = scf_den = 0
        for sp in eutherians:
            den = sp_den[sp]
            num = sp_num[sp]
            per_sp[sp] = {
                "assembly_level": "Scaffold" if sp in SCAFFOLD_SPECIES else "Chromosome",
                "weighted_chr_purity": round(num / den, 6) if den else "unknown",
                "n_genes_in_eut_blocks": den,
                "n_blocks_evaluable": sp_eval[sp],
                "n_blocks_100pct_pure": sp_100[sp],
            }
            if sp in SCAFFOLD_SPECIES:
                scf_num += num
                scf_den += den
            else:
                chr_num += num
                chr_den += den
        extant_purity_summary = {
            "all_19_eutherians_weighted_purity": round((chr_num + scf_num) / max(1, chr_den + scf_den), 6),
            "chr_level_16_eutherians_weighted_purity": round(chr_num / max(1, chr_den), 6),
            "scaffold_level_3_eutherians_weighted_purity": round(scf_num / max(1, scf_den), 6),
            "per_species": per_sp,
        }

    n_main = sum(1 for ch in node.chromosomes if len(ch.msu_order) >= 2)
    n_sing = len(node.chromosomes) - n_main
    raw_target = targets["raw_racf_targets_table1"][anc]
    cur_target = targets["curated_complete_chromosome_targets"][anc]

    summary = {
        "n_pancake_car": len(node.chromosomes),
        "n_main_car": n_main,
        "n_singleton_car": n_sing,
        "n_blocks_placed": len(node_blocks),
        "car_edge_mismatch": car_edge_mismatch,
        "n_ambiguous": len(getattr(state, "ambiguous_adjacencies", ())),
        "n_adjacency_conflicts": len(conflicts),
        # (a) STRICTLY SEPARATE RAW RACF / FRAGMENT EVALUATION
        "raw_racf_evaluation": {
            "paper_raw_racf_count": raw_target["n_racf"],
            "paper_n_sfs": raw_target["n_sfs"],
            "block_purity": _block_purity_against(block_raw_racf_votes),
            "car_clustering": _clustering_metrics(gene_true_racf, gene_pred_car),
        },
        # (b) STRICTLY SEPARATE CURATED COMPLETE CHROMOSOME EVALUATION
        "curated_chromosome_evaluation": {
            "paper_curated_non_y_count": cur_target["n_curated_non_y"],
            "paper_reported_2n": cur_target["paper_reported_2n"],
            "classic_fish_2n": cur_target.get("classic_fish_2n"),
            "block_purity": _block_purity_against(block_curated_votes) if anc == "EUT" else "see_raw_racf_non_eut",
            "car_clustering": _clustering_metrics(gene_true_curated, gene_pred_car) if anc == "EUT" else "see_raw_racf_non_eut",
            "per_curated_chr": curated_breakdown if anc == "EUT" else {},
        },
        # (c) DIRECTED & UNDIRECTED ADJACENCY RECALL / PRECISION
        "adjacency": {
            "n_deschrambler_sf_adjs_both_mapped": n_sf_adj_both_mapped,
            "n_sf_adjs_same_car": n_sf_adj_same_car,
            "sf_adj_same_car_rate": round(n_sf_adj_same_car / max(1, n_sf_adj_both_mapped), 6),
            "n_sf_adjs_within_same_block": n_sf_adj_same_block,
            "within_block_ori_ok": n_within_block_order_ok,
            "within_block_ori_conflict": n_within_block_order_conflict,
            "within_block_ori_concordance": round(
                n_within_block_order_ok / max(1, n_within_block_order_ok + n_within_block_order_conflict), 6
            ),
            "all_sf_adjs": {
                "n_ref_signed": len(ref_signed_all),
                "n_model_signed": len(model_signed),
                "n_signed_shared": len(signed_shared_all),
                "signed_recall": round(len(signed_shared_all) / len(ref_signed_all), 6) if ref_signed_all else "unknown",
                "signed_precision": round(len(signed_shared_all) / len(model_signed), 6) if model_signed else "unknown",
                "n_ref_unsigned": len(ref_unsigned_all),
                "n_model_unsigned": len(model_unsigned),
                "n_unsigned_shared": len(unsigned_shared_all),
                "unsigned_recall": round(len(unsigned_shared_all) / len(ref_unsigned_all), 6) if ref_unsigned_all else "unknown",
                "unsigned_precision": round(len(unsigned_shared_all) / len(model_unsigned), 6) if model_unsigned else "unknown",
            },
            "high_conf_prob_ge0p90": {
                "n_ref_signed": len(ref_signed_hi),
                "n_signed_shared": len(signed_shared_hi),
                "signed_recall": round(len(signed_shared_hi) / len(ref_signed_hi), 6) if ref_signed_hi else "unknown",
                "n_ref_unsigned": len(ref_unsigned_hi),
                "n_unsigned_shared": len(unsigned_shared_hi),
                "unsigned_recall": round(len(unsigned_shared_hi) / len(ref_unsigned_hi), 6) if ref_unsigned_hi else "unknown",
            },
            "model_only_signed_breakdown": dict(sorted(model_only_cls.items())),
        },
        # (d) BLOCK ORDER & ORIENTATION CONCORDANCE (INVERSIONS)
        "order_and_orientation": {
            "n_multi_block_cars_evaluable": sum(1 for r in car_rows if r["ori_concordance"] != "NA"),
            "orientation_agree_blocks": car_ori_agree,
            "orientation_total_blocks": car_ori_total,
            "orientation_concordance": round(car_ori_agree / car_ori_total, 6) if car_ori_total else "unknown",
            "order_concordant_pairs": car_order_concordant_pairs,
            "order_total_pairs": car_order_total_pairs,
            "order_concordance": round(car_order_concordant_pairs / car_order_total_pairs, 6)
            if car_order_total_pairs
            else "unknown",
        },
    }
    if anc == "EUT":
        summary["extant_eutherian_block_purity"] = extant_purity_summary
    return summary, block_rows, car_rows


def evaluate_fish_events_and_landmarks(
    result,
    targets: dict,
    hsa_hg19: dict[str, dict],
    occ: dict[tuple[str, str], list[dict]],
) -> dict:
    """Evaluate Kim 2017 Table 2 (16 FISH interchromosomal fusions) + HSA2 fusion + Fig 2/3 landmarks."""
    # Map every macroblock -> dominant Homo_sapiens chromosome and median coordinate (Mb)
    block_hsa_chrs: dict[str, Counter] = defaultdict(Counter)
    block_hsa_coords: dict[str, list[float]] = defaultdict(list)
    for gid, g in hsa_hg19.items():
        for o in occ.get(("Homo_sapiens", gid), ()):
            bid = o["block_id"]
            if bid != "unknown":
                block_hsa_chrs[bid][g["hg19_chr"]] += 1
                block_hsa_coords[bid].append(g["hg19_mid"] / 1e6)

    block_dom_chr = {b: c.most_common(1)[0][0] for b, c in block_hsa_chrs.items() if c}
    block_med_mb = {b: round(statistics.median(v), 2) for b, v in block_hsa_coords.items() if v}

    def check_pair_in_node(nid: str, c1: str, c2: str) -> dict:
        if nid not in result.nodes:
            return {"detected_same_car": False, "detected_direct_adj": False}
        node = result.nodes[nid]
        same_cars = []
        direct_adj = False
        for ch in node.chromosomes:
            chrs_present = [block_dom_chr.get(b) for b in ch.msu_order if b in block_dom_chr]
            if c1 in chrs_present and c2 in chrs_present:
                same_cars.append(ch.chr_id)
                for a, b in zip(chrs_present, chrs_present[1:]):
                    if {a, b} == {c1, c2}:
                        direct_adj = True
        return {
            "detected_same_car": bool(same_cars),
            "detected_direct_adj": direct_adj,
            "cars": same_cars,
        }

    fish_results = []
    n_agree_same_car = 0
    n_agree_direct_adj = 0
    for ev in targets["fish_interchromosomal_benchmark_table2"]:
        c1, c2 = ev["hsa_pair"]
        chk = check_pair_in_node(ev["ancestor"], c1, c2)
        if chk["detected_same_car"]:
            n_agree_same_car += 1
        if chk["detected_direct_adj"]:
            n_agree_direct_adj += 1
        fish_results.append({
            **ev,
            "pancake_same_car": chk["detected_same_car"],
            "pancake_direct_adj": chk["detected_direct_adj"],
            "pancake_cars": chk["cars"],
        })

    # Iconic HSA2 (2p + 2q) split in HUC / GAP / CAT / SIM vs fused in Homo_sapiens
    # Human chr2 centromere is at ~92.3 Mb (hg19): 2p < 92 Mb, 2q > 95 Mb
    hsa2_status = {}
    for nid in ("EUT", "BOR", "EUA", "SIM", "CAT", "GAP", "HUC", "Homo_sapiens"):
        if nid not in result.nodes:
            continue
        cars_2p, cars_2q = set(), set()
        for ch in result.nodes[nid].chromosomes:
            for b in ch.msu_order:
                if block_dom_chr.get(b) == "2":
                    mb = block_med_mb.get(b, 0.0)
                    if mb < 90.0:
                        cars_2p.add(ch.chr_id)
                    elif mb > 96.0:
                        cars_2q.add(ch.chr_id)
        hsa2_status[nid] = {
            "cars_2p": sorted(cars_2p),
            "cars_2q": sorted(cars_2q),
            "fused_2p_2q": bool(cars_2p & cars_2q),
        }

    # Check Kim 2017 EUT1 (4-8p-2p-13) and EUT6 (7q-10p) in EUT vs BOR
    extra_fusions = {
        "EUT_4_8p": check_pair_in_node("EUT", "4", "8"),
        "EUT_8p_2p": check_pair_in_node("EUT", "8", "2"),
        "EUT_2p_13": check_pair_in_node("EUT", "2", "13"),
        "EUT_7q_10p": check_pair_in_node("EUT", "7", "10"),
        "BOR_7q_10p": check_pair_in_node("BOR", "7", "10"),
        "BOR_4_8p": check_pair_in_node("BOR", "4", "8"),
        "CAT_3_21": check_pair_in_node("CAT", "3", "21"),
        "CAT_14_15": check_pair_in_node("CAT", "14", "15"),
    }

    return {
        "table2_fish_n_total": len(fish_results),
        "table2_pancake_same_car_consistent": n_agree_same_car,
        "table2_pancake_direct_adj_consistent": n_agree_direct_adj,
        "table2_deschrambler_consistent": 12,
        "table2_anges_consistent": 11,
        "table2_infercars_consistent": 10,
        "table2_mgra_consistent": 4,
        "table2_events": fish_results,
        "hsa2_evolution": hsa2_status,
        "extra_eut_bor_cat_fusions": extra_fusions,
    }


def evaluate_branch_breakpoints(result, targets: dict) -> dict:
    """Compare PANCAKE branch rearrangement / adjacency-breakpoint counts vs Kim 2017 Fig. 1."""
    # Compute adjacency symmetric difference for every branch
    branch_map = {(br.parent, br.child): br for br in result.branches}
    rows = []
    kim_ebrs = []
    pk_adj_breaks = []
    pk_events = []

    for br_key, info in targets["branch_breakpoints_fig1_300kbp"].items():
        parent, child = br_key.split("->")
        br = branch_map.get((parent, child))
        # Adjacency symmetric difference between parent and child on shared blocks
        p_node = result.nodes.get(parent)
        c_node = result.nodes.get(child)
        adj_diff_signed = 0
        adj_diff_unsigned = 0
        n_shared_blocks = 0
        if p_node and c_node:
            p_blks = {b for ch in p_node.chromosomes for b in ch.msu_order}
            c_blks = {b for ch in c_node.chromosomes for b in ch.msu_order}
            shared = p_blks & c_blks
            n_shared_blocks = len(shared)

            def node_edges(nid):
                st = result.nodes_result.nodes[nid]
                s_edges = {
                    e for e in getattr(st, "directed_adjacencies", ())
                    if e[0][0] in shared and e[1][0] in shared
                }
                u_edges = set()
                for ch in result.nodes[nid].chromosomes:
                    seq = [b for b in ch.msu_order if b in shared]
                    for a, b in zip(seq, seq[1:]):
                        u_edges.add(tuple(sorted((a, b))))
                return s_edges, u_edges

            ps, pu = node_edges(parent)
            cs, cu = node_edges(child)
            adj_diff_signed = len(ps ^ cs)
            adj_diff_unsigned = len(pu ^ cu)

        ev_counts = Counter()
        n_ev = 0
        n_fus = n_fis = 0
        if br is not None:
            n_ev = len(br.events)
            n_fus = br.n_fusions
            n_fis = br.n_fissions
            for e in br.events:
                k = e.get("kind", e.get("event_type", "unknown")) if isinstance(e, dict) else getattr(e, "kind", "unknown")
                ev_counts[k] += 1

        kim_ebrs.append(float(info["ebrs"]))
        pk_adj_breaks.append(float(adj_diff_signed))
        pk_events.append(float(n_ev))
        rows.append({
            "branch": br_key,
            "kim_fig1_ebrs": info["ebrs"],
            "kim_fig1_rate_per_my": info["rate_per_my"],
            "pancake_shared_blocks": n_shared_blocks,
            "pancake_signed_adj_symdiff": adj_diff_signed,
            "pancake_unsigned_adj_symdiff": adj_diff_unsigned,
            "pancake_n_events": n_ev,
            "pancake_n_fusions": n_fus,
            "pancake_n_fissions": n_fis,
            "pancake_event_breakdown": dict(sorted(ev_counts.items())),
        })

    return {
        "n_branches": len(rows),
        "spearman_kim_ebrs_vs_pancake_signed_adj_diff": spearman_corr(kim_ebrs, pk_adj_breaks),
        "pearson_kim_ebrs_vs_pancake_signed_adj_diff": pearson_corr(kim_ebrs, pk_adj_breaks),
        "spearman_kim_ebrs_vs_pancake_events": spearman_corr(kim_ebrs, pk_events),
        "branches": rows,
    }


def evaluate_human_gene_survival(
    hsa_bed: dict[str, dict], run_dir: Path, occ: dict[tuple[str, str], list[dict]], eut_blocks: set[str]
) -> dict:
    col_keys: set[str] = set()
    col_path = run_dir / "columns.tsv"
    if col_path.is_file():
        for row in read_tsv(col_path):
            for gp in json.loads(row["seed_genes"]):
                if gp[0] == "Homo_sapiens":
                    col_keys.add(gp[1])

    ov_keys: set[str] = set()
    ov_path = run_dir / "overlays.tsv"
    if ov_path.is_file():
        for row in read_tsv(ov_path):
            for gp in json.loads(row["genes"]):
                if gp[0] == "Homo_sapiens":
                    ov_keys.add(gp[1])

    counts = Counter()
    for gid in hsa_bed:
        obs = occ.get(("Homo_sapiens", gid), ())
        blks = {o["block_id"] for o in obs if o["block_id"] != "unknown"}
        if blks & eut_blocks:
            counts["placed_in_EUT"] += 1
        elif blks:
            counts["macroblock_not_in_EUT"] += 1
        elif obs:
            counts["atom_excluded"] += 1
        elif gid in ov_keys:
            counts["overlay_only"] += 1
        elif gid in col_keys:
            counts["column_only"] += 1
        else:
            counts["pre_column_or_filtered"] += 1
    tot = len(hsa_bed)
    return {
        "total_human_bed_genes": tot,
        "stage_counts": dict(sorted(counts.items())),
        "macroblock_retention_rate": round(
            (counts["placed_in_EUT"] + counts["macroblock_not_in_EUT"]) / max(1, tot), 6
        ),
        "eut_placed_rate": round(counts["placed_in_EUT"] / max(1, tot), 6),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--panel-tsv", type=Path, default=BENCH / "inputs/panel_genomes.tsv")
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

    shared_root = Path(os.environ.get("SHARED_VERTEBRATES", str(_resolve_data_root() / "shared_vertebrates"))).expanduser()

    tree_newick = args.tree.read_text(encoding="utf-8").strip()
    tree_root = TreeNode.from_newick(tree_newick).ensure_node_names()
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

    targets = json.loads((BENCH / "inputs/paper_targets.json").read_text(encoding="utf-8"))
    all_beds = load_beds(args.panel_tsv)
    hsa_hg19, crosswalk_audit = build_human_grch38_to_hg19_crosswalk(
        shared_root / "gene_maps/Homo_sapiens.tsv",
        BENCH / "inputs/grch37_genes.tsv",
    )
    occ, atom_rank = load_model_occurrences(result, args.run_dir)
    hsa_block_ori = get_block_human_orientation(result)

    node_summaries = {}
    all_block_rows = []
    all_car_rows = []
    desc_dir = BENCH / "inputs/deschrambler"
    for anc in KIM_ANCESTORS:
        if anc not in result.nodes:
            continue
        gene_to_sf, sf_meta = map_human_genes_to_deschrambler_sfs(hsa_hg19, desc_dir / f"sfs_{anc}.tsv")
        desc_adjs = read_tsv(desc_dir / f"adjacencies_{anc}.tsv")
        nsum, brows, crows = evaluate_kim_ancestor(
            anc, result, targets, hsa_hg19, gene_to_sf, sf_meta,
            desc_adjs, occ, atom_rank, hsa_block_ori, all_beds,
        )
        node_summaries[anc] = nsum
        all_block_rows.extend(brows)
        all_car_rows.extend(crows)

    # Extra non-human-lineage internal nodes (Laurasiatheria, Afrotheria, Glires)
    extra_node_stats = {}
    for nid in EXTRA_NODES:
        if nid not in result.nodes:
            continue
        nd = result.nodes[nid]
        st = result.nodes_result.nodes[nid]
        n_main = sum(1 for ch in nd.chromosomes if len(ch.msu_order) >= 2)
        extra_node_stats[nid] = {
            "n_pancake_car": len(nd.chromosomes),
            "n_main_car": n_main,
            "n_singleton_car": len(nd.chromosomes) - n_main,
            "n_ambiguous": len(getattr(st, "ambiguous_adjacencies", ())),
        }

    eut_blocks = {b for ch in result.nodes["EUT"].chromosomes for b in ch.msu_order}
    survival = evaluate_human_gene_survival(all_beds["Homo_sapiens"], args.run_dir, occ, eut_blocks)
    fish_and_landmarks = evaluate_fish_events_and_landmarks(result, targets, hsa_hg19, occ)
    branch_bp = evaluate_branch_breakpoints(result, targets)

    leaf_cars = {
        lf.name: len(result.nodes[lf.name].chromosomes)
        for lf in tree_root.iter_leaves()
        if lf.name in result.nodes
    }

    contig_meta = result.meta.get("contiguous", {})
    span_meta = result.meta.get("spanning_arbitration", {})
    atlas_meta = {}
    if (args.run_dir / "atlas_meta.json").is_file():
        atlas_meta = json.loads((args.run_dir / "atlas_meta.json").read_text(encoding="utf-8"))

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
            "scaling": atlas_meta.get("scaling", {}),
        },
        "grch38_to_hg19_crosswalk": crosswalk_audit,
        "nodes": node_summaries,
        "extra_nodes": extra_node_stats,
        "fish_and_landmarks": fish_and_landmarks,
        "branch_breakpoints": branch_bp,
        "human_gene_survival": survival,
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    stem = args.out.with_suffix("")
    if all_block_rows:
        write_tsv(Path(f"{stem}_block_purity.tsv"), list(all_block_rows[0].keys()), all_block_rows)
    if all_car_rows:
        write_tsv(Path(f"{stem}_car_composition.tsv"), list(all_car_rows[0].keys()), all_car_rows)

    # Concise stdout summary
    print(f"=== {args.out.name} ({args.route}, clsb={args.clsb}, span={args.spanning}, rec={args.outgroup_recovery}, m={args.min_block_columns}) ===")
    print(f"Macroblocks={len(result.msus)} | GRCh38->hg19={crosswalk_audit['mapped_rate']*100:.1f}% | EUT gene placed={survival['eut_placed_rate']*100:.1f}%")
    for anc in KIM_ANCESTORS:
        ns = node_summaries[anc]
        r = ns["raw_racf_evaluation"]
        c = ns["curated_chromosome_evaluation"]
        a = ns["adjacency"]["all_sf_adjs"]
        oo = ns["order_and_orientation"]
        print(
            f"  {anc}: CAR={ns['n_pancake_car']:2d}({ns['n_main_car']:2d}+{ns['n_singleton_car']:2d}) "
            f"[rawRACF={r['paper_raw_racf_count']:2d}, curatedChr={c['paper_curated_non_y_count']:2d}] | "
            f"rawPur={r['block_purity']['weighted_purity']} rawARI={r['car_clustering']['ari']} | "
            f"sAdj={a['n_signed_shared']}/{a['n_ref_signed']}({a['signed_recall']}) "
            f"uAdj={a['n_unsigned_shared']}/{a['n_ref_unsigned']}({a['unsigned_recall']}) | "
            f"ori={oo['orientation_concordance']} ord={oo['order_concordance']} | "
            f"mis={ns['car_edge_mismatch']} amb={ns['n_ambiguous']}"
        )
    print(
        f"  FISH Table 2: same_car={fish_and_landmarks['table2_pancake_same_car_consistent']}/16 "
        f"(direct_adj={fish_and_landmarks['table2_pancake_direct_adj_consistent']}/16 vs DESCHRAMBLER 12/16) | "
        f"Branch EBR Spearman={branch_bp['spearman_kim_ebrs_vs_pancake_signed_adj_diff']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
