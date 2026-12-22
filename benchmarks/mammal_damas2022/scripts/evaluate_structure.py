#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Comprehensive multi-node structural evaluation of PANCAKE on Damas et al. (2022)
PNAS 34-genome mammalian + outgroup panel.

Evaluation axes (strictly beyond CAR counts; truth-isolated):
1. All 16 Damas 2022 ancestral nodes (+ Amniota): PANCAKE CAR counts (main +
   singleton), graph invariants (car_edge_mismatch == 0, n_ambiguous, conflicts),
   reported alongside BOTH raw DESCHRAMBLER RACF counts and curated chromosome
   counts from Table S1 (never equating fragment count to chromosome count).
2. Human-lineage 8-node deep structural accuracy (aMAM -> aTHE -> aEUT -> aBOR
   -> aEUA -> aEUC -> aPMT -> aPRT) using chained SD12 + SD03 coordinates:
   - Weighted macroblock & CAR purity against BOTH curated ancestral chromosomes
     AND raw DESCHRAMBLER RACFs.
   - ARI, Homogeneity, Completeness, and Cohesion (curated chromosomes & RACFs).
   - Directed (signed) & undirected ancestral block adjacency recall, precision,
     and orientation concordance — split into within-RACF vs inter-RACF joins!
3. Extant multi-species block purity across all 24 chromosome-level genomes
   (Eutheria, Metatheria, Monotremata, Chicken).
4. 320-Mya Amniote conservation audit (Damas 2022 Table 1 intact single-GGA
   chromosomes MAM 7,8,9,11,12,14,15,16,17,X) & Table S7 classic ancestral
   mammalian/eutherian syntenic associations (HSA 3-21, 4-8, 12-22, 14-15, 16-19,
   7-16, 10-12-22, 1-6, 5-18).
5. Conserved mammalian msHSB integrity (SD10, 1,215 blocks >300 kbp) and
   evolutionary branch rearrangement rate concordance vs Table S6 (Human,
   Cattle, and Sloth lineages).
"""

from __future__ import annotations

import argparse
import bisect
import csv
import json
import math
import statistics
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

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

HUMAN_LINEAGE_NODES = ("aMAM", "aTHE", "aEUT", "aBOR", "aEUA", "aEUC", "aPMT", "aPRT")
ALL_DAMAS_NODES = (
    "Amniota",
    "aMAM", "aTHE", "aEUT",
    "aATL", "aXEN",
    "aBOR",
    "aEUA", "aEUC", "aPMT", "aPRT",
    "aLAU", "aSCR", "aFER", "aCET", "aCRU", "aRUM",
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, fields: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def adjusted_rand_index(labels_true: list[str], labels_pred: list[str]) -> float:
    n = len(labels_true)
    if n < 2:
        return 0.0
    comb2 = lambda k: k * (k - 1) / 2.0
    nij: Counter = Counter(zip(labels_true, labels_pred))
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


def spearman_r(xs: list[float], ys: list[float]) -> float | None:
    if len(xs) < 3 or len(set(xs)) < 2 or len(set(ys)) < 2:
        return None

    def _ranks(vals: list[float]) -> list[float]:
        indexed = sorted(enumerate(vals), key=lambda p: p[1])
        ranks = [0.0] * len(vals)
        i = 0
        while i < len(indexed):
            j = i
            while j + 1 < len(indexed) and indexed[j + 1][1] == indexed[i][1]:
                j += 1
            avg = 0.5 * (i + j) + 1.0
            for k in range(i, j + 1):
                ranks[indexed[k][0]] = avg
            i = j + 1
        return ranks

    rx, ry = _ranks(xs), _ranks(ys)
    mx, my = statistics.mean(rx), statistics.mean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return round(num / den, 4) if den > 0 else None


def load_beds(bed_dir: Path, genomes: list[str]) -> dict[str, dict[str, dict]]:
    """Load BED metadata keyed by genome -> gene_id -> {chr, start, end, strand, order}."""
    out: dict[str, dict[str, dict]] = {}
    for sp in genomes:
        p = bed_dir / f"{sp}.bed"
        if not p.is_file():
            continue
        gmap: dict[str, dict] = {}
        for r in read_tsv(p):
            gmap[r["gene_id"]] = {
                "chr": r["chr"],
                "start": int(r["start"]),
                "end": int(r["end"]),
                "strand": r["strand"],
                "order": int(r["order"]),
            }
        out[sp] = gmap
    return out


def map_human_genes_to_ancestors(
    hsa_bed: dict[str, dict],
    anc_map_path: Path,
) -> dict[str, dict[str, dict]]:
    """Map every Human GRCh38 gene to its Damas 2022 (anc_chr, anc_pos, ori, racf_id)
    for each of the 8 human-lineage ancestors.
    """
    # node -> hsa_chr -> sorted list of (hsa_start, hsa_end, anc_chr, anc_start, anc_end, ori, racf_id)
    segs_by_node_chr: dict[str, dict[str, list[tuple[int, int, str, int, int, str, str]]]] = defaultdict(
        lambda: defaultdict(list)
    )
    for r in read_tsv(anc_map_path):
        segs_by_node_chr[r["node"]][r["hsa_chr"]].append((
            int(r["hsa_start"]),
            int(r["hsa_end"]),
            r["anc_chr"],
            int(r["anc_start"]),
            int(r["anc_end"]),
            r["ori"],
            r["racf_id"],
        ))
    for node_dict in segs_by_node_chr.values():
        for lst in node_dict.values():
            lst.sort()

    # Pre-sort human genes by chr
    genes_by_chr: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    for gid, meta in hsa_bed.items():
        genes_by_chr[meta["chr"]].append((meta["start"], meta["end"], gid))

    mapped: dict[str, dict[str, dict]] = {}
    for node, chr_segs in segs_by_node_chr.items():
        node_map: dict[str, dict] = {}
        for hchr, glist in genes_by_chr.items():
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
                            apos = int(round(a_s + frac * (a_e - a_s))) if ori == "+" else int(round(a_e - frac * (a_e - a_s)))
                            best = {"anc_chr": achr, "anc_pos": apos, "ori": ori, "racf_id": rid}
                            break
                if best is not None:
                    node_map[gid] = best
        mapped[node] = node_map
    return mapped


def load_block_genes(result, run_dir: Path) -> tuple[dict[str, dict[str, list[str]]], dict[str, str]]:
    """Return (block_id -> genome -> [gene_ids]) and (atom_id -> block_id)."""
    atom_to_block = {
        atom_id: rec["msu_id"]
        for rec in result.msus
        for atom_id in rec["atom_ids"]
    }
    blk_genes: dict[str, dict[str, list[str]]] = defaultdict(lambda: defaultdict(list))
    for row in read_tsv(run_dir / "atoms.tsv"):
        bid = atom_to_block.get(row["atom_id"])
        if bid is None:
            continue
        for g_pair in json.loads(row["genes"]):
            blk_genes[bid][g_pair[0]].append(g_pair[1])
    return blk_genes, atom_to_block


def get_human_block_orientation(result, blk_genes: dict[str, dict[str, list[str]]], hsa_bed: dict[str, dict]) -> dict[str, str]:
    """Determine each macroblock's canonical orientation on Human GRCh38 (+ / -)."""
    ori_map: dict[str, str] = {}
    hsa_node = result.nodes.get("Homo_sapiens")
    if hsa_node is not None:
        # Count orientation votes across ChromosomeView blocks (or msu_orientations)
        votes: dict[str, Counter] = defaultdict(Counter)
        for ch in hsa_node.chromosomes:
            blks = getattr(ch, "blocks", None)
            if blks:
                for blk in blks:
                    o = getattr(blk, "orientation", None)
                    if o in {"+", "-"}:
                        votes[blk.msu_id][o] += max(1, getattr(blk, "end_order", 1) - getattr(blk, "start_order", 0) + 1)
            else:
                orients = getattr(ch, "msu_orientations", None) or []
                for bid, o in zip(ch.msu_order, orients):
                    if o in {"+", "-"}:
                        votes[bid][o] += 1
        for bid, cnt in votes.items():
            ori_map[bid] = cnt.most_common(1)[0][0]
    return ori_map


def check_car_edge_mismatch(node, state, route: str) -> int | None:
    if route == "legacy_msu":
        return None
    car_edges = set()
    for och in getattr(state, "oriented_chromosomes", ()) or ():
        for (b1, o1), (b2, o2) in zip(och, och[1:]):
            if o1 not in {"+", "-"} or o2 not in {"+", "-"}:
                continue
            e1 = (b1, "t" if o1 == "+" else "h")
            e2 = (b2, "h" if o2 == "+" else "t")
            car_edges.add(canonical_directed_adjacency(e1, e2))
    state_edges = set(getattr(state, "directed_adjacencies", set()) or set())
    return len(car_edges ^ state_edges)


def evaluate_human_lineage_node(
    nid: str,
    result,
    route: str,
    blk_genes: dict[str, dict[str, list[str]]],
    hsa_anc_map: dict[str, dict],
    hsa_blk_ori: dict[str, str],
) -> tuple[dict, list[dict], list[dict]]:
    """Evaluate purity, clustering, and signed/unsigned block adjacencies against
    Damas 2022 curated chromosomes AND raw RACFs at one human-lineage node.
    """
    node = result.nodes[nid]
    state = result.nodes_result.nodes[nid]
    node_blocks = {b for ch in node.chromosomes for b in ch.msu_order}
    block_to_car = {b: ch.chr_id for ch in node.chromosomes for b in ch.msu_order}

    # 1. Gene-level purity & clustering (curated anc_chr AND raw RACF)
    blk_chr_tot = blk_chr_maj = 0
    blk_racf_tot = blk_racf_maj = 0
    car_chr_counts: dict[str, Counter] = defaultdict(Counter)
    car_racf_counts: dict[str, Counter] = defaultdict(Counter)

    gene_true_chr: list[str] = []
    gene_true_racf: list[str] = []
    gene_pred_car: list[str] = []

    # Block placement onto Damas 2022 ancestral chromosome & RACF
    blk_proj: dict[str, dict] = {}
    block_rows: list[dict] = []

    for bid in sorted(node_blocks):
        car_id = block_to_car[bid]
        gids = blk_genes.get(bid, {}).get("Homo_sapiens", [])
        mapped_entries = [hsa_anc_map[g] for g in gids if g in hsa_anc_map]
        if not mapped_entries:
            continue
        c_chr = Counter(e["anc_chr"] for e in mapped_entries)
        c_racf = Counter(e["racf_id"] for e in mapped_entries if e["racf_id"] != "unassigned")
        maj_chr, maj_chr_n = c_chr.most_common(1)[0]
        blk_chr_tot += len(mapped_entries)
        blk_chr_maj += maj_chr_n
        chr_purity = maj_chr_n / len(mapped_entries)

        racf_purity = None
        maj_racf = "unassigned"
        if c_racf:
            maj_racf, maj_racf_n = c_racf.most_common(1)[0]
            r_tot = sum(c_racf.values())
            blk_racf_tot += r_tot
            blk_racf_maj += maj_racf_n
            racf_purity = maj_racf_n / r_tot

        for e in mapped_entries:
            car_chr_counts[car_id][e["anc_chr"]] += 1
            gene_true_chr.append(e["anc_chr"])
            gene_pred_car.append(car_id)
            if e["racf_id"] != "unassigned":
                car_racf_counts[car_id][e["racf_id"]] += 1
                gene_true_racf.append(e["racf_id"])

        # Project macroblock onto majority ancestral chromosome (if purity >= 0.6 and >= 3 human genes)
        if len(mapped_entries) >= 3 and chr_purity >= 0.6:
            maj_entries = [e for e in mapped_entries if e["anc_chr"] == maj_chr]
            med_pos = statistics.median(e["anc_pos"] for e in maj_entries)
            damas_ori = Counter(e["ori"] for e in maj_entries).most_common(1)[0][0]
            h_ori = hsa_blk_ori.get(bid, "+")
            exp_ori = "+" if h_ori == damas_ori else "-"
            blk_proj[bid] = {
                "anc_chr": maj_chr,
                "anc_pos": med_pos,
                "exp_ori": exp_ori,
                "racf_id": maj_racf,
                "n_hsa_genes": len(mapped_entries),
                "chr_purity": round(chr_purity, 4),
            }

        block_rows.append({
            "node": nid,
            "block_id": bid,
            "car_id": car_id,
            "n_hsa_mapped": len(mapped_entries),
            "maj_anc_chr": maj_chr,
            "anc_chr_purity": round(chr_purity, 4),
            "maj_racf": maj_racf,
            "racf_purity": round(racf_purity, 4) if racf_purity is not None else "",
        })

    # CAR purity & ancestral-chromosome cohesion
    car_chr_maj = sum(cnt.most_common(1)[0][1] for cnt in car_chr_counts.values() if cnt)
    car_chr_tot = sum(sum(cnt.values()) for cnt in car_chr_counts.values())
    car_racf_maj = sum(cnt.most_common(1)[0][1] for cnt in car_racf_counts.values() if cnt)
    car_racf_tot = sum(sum(cnt.values()) for cnt in car_racf_counts.values())

    # Cohesion: for each true ancestral chr / RACF, fraction of its genes landing in its dominant PANCAKE CAR
    chr_to_car: dict[str, Counter] = defaultdict(Counter)
    racf_to_car: dict[str, Counter] = defaultdict(Counter)
    for t, p in zip(gene_true_chr, gene_pred_car):
        chr_to_car[t][p] += 1
    # Align gene_true_racf with matching pred_car
    g_racf_true, g_racf_pred = [], []
    for bid in sorted(node_blocks):
        car_id = block_to_car[bid]
        for g in blk_genes.get(bid, {}).get("Homo_sapiens", []):
            e = hsa_anc_map.get(g)
            if e and e["racf_id"] != "unassigned":
                racf_to_car[e["racf_id"]][car_id] += 1
                g_racf_true.append(e["racf_id"])
                g_racf_pred.append(car_id)

    chr_cohesion = (
        sum(c.most_common(1)[0][1] for c in chr_to_car.values()) / max(1, sum(sum(c.values()) for c in chr_to_car.values()))
    )
    racf_cohesion = (
        sum(c.most_common(1)[0][1] for c in racf_to_car.values()) / max(1, sum(sum(c.values()) for c in racf_to_car.values()))
    )

    chr_ari = adjusted_rand_index(gene_true_chr, gene_pred_car)
    chr_hom, chr_comp = homogeneity_completeness(gene_true_chr, gene_pred_car)
    racf_ari = adjusted_rand_index(g_racf_true, g_racf_pred)
    racf_hom, racf_comp = homogeneity_completeness(g_racf_true, g_racf_pred)

    # 2. Signed & unsigned block adjacency evaluation (ALL curated chr adjacencies + split within-RACF vs inter-RACF)
    by_anc_chr: dict[str, list[tuple[float, str, str, str]]] = defaultdict(list)
    for bid, info in blk_proj.items():
        by_anc_chr[info["anc_chr"]].append((info["anc_pos"], bid, info["exp_ori"], info["racf_id"]))

    ref_signed_all: set = set()
    ref_unsigned_all: set[frozenset[str]] = set()
    ref_signed_within_racf: set = set()
    ref_unsigned_within_racf: set[frozenset[str]] = set()
    ref_signed_inter_racf: set = set()
    ref_unsigned_inter_racf: set[frozenset[str]] = set()

    for achr, items in by_anc_chr.items():
        items.sort(key=lambda x: (x[0], x[1]))
        for (_, b1, o1, r1), (_, b2, o2, r2) in zip(items, items[1:]):
            if b1 == b2:
                continue
            u = frozenset((b1, b2))
            s = canonical_directed_adjacency((b1, "t" if o1 == "+" else "h"), (b2, "h" if o2 == "+" else "t"))
            ref_signed_all.add(s)
            ref_unsigned_all.add(u)
            if r1 != "unassigned" and r1 == r2:
                ref_signed_within_racf.add(s)
                ref_unsigned_within_racf.add(u)
            else:
                ref_signed_inter_racf.add(s)
                ref_unsigned_inter_racf.add(u)

    # Extract PANCAKE model adjacencies restricted to projected blocks
    model_signed: set = set()
    model_unsigned: set[frozenset[str]] = set()
    if route == "contiguous":
        for e1, e2 in getattr(state, "directed_adjacencies", set()) or set():
            b1, b2 = e1[0], e2[0]
            if b1 in blk_proj and b2 in blk_proj and b1 != b2:
                model_signed.add(canonical_directed_adjacency(e1, e2))
                model_unsigned.add(frozenset((b1, b2)))
    else:
        for ch in node.chromosomes:
            for b1, b2 in zip(ch.msu_order, ch.msu_order[1:]):
                if b1 in blk_proj and b2 in blk_proj and b1 != b2:
                    model_unsigned.add(frozenset((b1, b2)))

    # Also check same-anc-chr precision for model edges (even if blocks are 1-skip apart due to small unmapped gap)
    model_same_anc_chr = sum(
        1 for u in model_unsigned
        if len({blk_proj[b]["anc_chr"] for b in u}) == 1
    )
    model_same_racf = sum(
        1 for u in model_unsigned
        if len({blk_proj[b]["racf_id"] for b in u}) == 1
    )

    signed_hit_all = len(model_signed & ref_signed_all)
    unsigned_hit_all = len(model_unsigned & ref_unsigned_all)
    signed_hit_wracf = len(model_signed & ref_signed_within_racf)
    unsigned_hit_wracf = len(model_unsigned & ref_unsigned_within_racf)
    signed_hit_iracf = len(model_signed & ref_signed_inter_racf)
    unsigned_hit_iracf = len(model_unsigned & ref_unsigned_inter_racf)

    # Orientation concordance among unsigned-matched adjacent pairs
    ori_concordance = (
        round(signed_hit_all / unsigned_hit_all, 4) if (route == "contiguous" and unsigned_hit_all > 0) else None
    )

    adj_rows = []
    for u in sorted(ref_unsigned_all | model_unsigned, key=lambda x: sorted(x)):
        b1, b2 = sorted(u)
        in_ref = u in ref_unsigned_all
        in_mod = u in model_unsigned
        scope = "within_racf" if u in ref_unsigned_within_racf else ("inter_racf" if in_ref else "model_only")
        same_chr = blk_proj[b1]["anc_chr"] == blk_proj[b2]["anc_chr"]
        adj_rows.append({
            "node": nid,
            "b1": b1,
            "b2": b2,
            "b1_anc_chr": blk_proj[b1]["anc_chr"],
            "b2_anc_chr": blk_proj[b2]["anc_chr"],
            "in_ref": int(in_ref),
            "in_model": int(in_mod),
            "scope": scope,
            "same_anc_chr": int(same_chr),
        })

    metrics = {
        "n_hsa_mapped_genes_in_node": len(gene_true_chr),
        "n_hsa_mapped_blocks": len(blk_proj),
        "purity": {
            "weighted_block_anc_chr_purity": round(blk_chr_maj / max(1, blk_chr_tot), 4),
            "weighted_block_racf_purity": round(blk_racf_maj / max(1, blk_racf_tot), 4),
            "weighted_car_anc_chr_purity": round(car_chr_maj / max(1, car_chr_tot), 4),
            "weighted_car_racf_purity": round(car_racf_maj / max(1, car_racf_tot), 4),
            "anc_chr_cohesion": round(chr_cohesion, 4),
            "anc_chr_ari": chr_ari,
            "anc_chr_homogeneity": chr_hom,
            "anc_chr_completeness": chr_comp,
            "racf_cohesion": round(racf_cohesion, 4),
            "racf_ari": racf_ari,
            "racf_homogeneity": racf_hom,
            "racf_completeness": racf_comp,
        },
        "adjacency": {
            "n_ref_all": len(ref_unsigned_all),
            "n_ref_within_racf": len(ref_unsigned_within_racf),
            "n_ref_inter_racf": len(ref_unsigned_inter_racf),
            "n_model_edges": len(model_unsigned),
            "signed_hit_all": signed_hit_all if route == "contiguous" else None,
            "signed_recall_all": round(signed_hit_all / max(1, len(ref_signed_all)), 4) if route == "contiguous" else None,
            "unsigned_hit_all": unsigned_hit_all,
            "unsigned_recall_all": round(unsigned_hit_all / max(1, len(ref_unsigned_all)), 4),
            "signed_hit_within_racf": signed_hit_wracf if route == "contiguous" else None,
            "signed_recall_within_racf": round(signed_hit_wracf / max(1, len(ref_signed_within_racf)), 4) if route == "contiguous" else None,
            "unsigned_hit_within_racf": unsigned_hit_wracf,
            "unsigned_recall_within_racf": round(unsigned_hit_wracf / max(1, len(ref_unsigned_within_racf)), 4),
            "signed_hit_inter_racf": signed_hit_iracf if route == "contiguous" else None,
            "unsigned_hit_inter_racf": unsigned_hit_iracf,
            "unsigned_recall_inter_racf": round(unsigned_hit_iracf / max(1, len(ref_unsigned_inter_racf)), 4) if ref_unsigned_inter_racf else None,
            "model_same_anc_chr_precision": round(model_same_anc_chr / max(1, len(model_unsigned)), 4),
            "model_same_racf_precision": round(model_same_racf / max(1, len(model_unsigned)), 4),
            "orientation_concordance": ori_concordance,
        },
    }
    return metrics, block_rows, adj_rows


def evaluate_extant_species_purity(
    node_blocks: set[str],
    blk_genes: dict[str, dict[str, list[str]]],
    beds: dict[str, dict[str, dict]],
    chr_level_genomes: list[str],
) -> dict:
    """Compute weighted macroblock chromosomal purity across all chromosome-level extant genomes."""
    by_sp: dict[str, dict] = {}
    tot_all = maj_all = 0
    for sp in sorted(chr_level_genomes):
        bed = beds.get(sp, {})
        sp_tot = sp_maj = n_blk = n_pure100 = 0
        for bid in node_blocks:
            gids = blk_genes.get(bid, {}).get(sp, [])
            chrs = [bed[g]["chr"] for g in gids if g in bed]
            if not chrs:
                continue
            n_blk += 1
            maj_n = Counter(chrs).most_common(1)[0][1]
            sp_tot += len(chrs)
            sp_maj += maj_n
            if maj_n == len(chrs):
                n_pure100 += 1
        if sp_tot > 0:
            by_sp[sp] = {
                "purity": round(sp_maj / sp_tot, 4),
                "n_genes": sp_tot,
                "n_blocks": n_blk,
                "n_blocks_100pct": n_pure100,
            }
            tot_all += sp_tot
            maj_all += sp_maj
    return {
        "weighted_overall_chr_purity": round(maj_all / max(1, tot_all), 4),
        "n_chr_genomes_evaluated": len(by_sp),
        "by_species": by_sp,
    }


def evaluate_amniote_table1_conservation(
    result,
    blk_genes: dict[str, dict[str, list[str]]],
    beds: dict[str, dict[str, dict]],
    targets: dict,
) -> dict:
    """Audit 320-Mya Amniote -> Mammalia conservation of Table 1 single-GGA chromosomes
    (MAM 7, 8, 9, 11, 12, 14, 15, 16, 17, 19, X) in PANCAKE's aMAM CARs.
    """
    if "aMAM" not in result.nodes or "Gallus_gallus" not in beds:
        return {}
    node = result.nodes["aMAM"]
    block_to_car = {b: ch.chr_id for ch in node.chromosomes for b in ch.msu_order}
    gga_bed = beds["Gallus_gallus"]
    hsa_bed = beds.get("Homo_sapiens", {})

    # Map each GGA chromosome's genes in aMAM blocks to PANCAKE aMAM CARs & HSA chrs
    gga_to_car: dict[str, Counter] = defaultdict(Counter)
    gga_to_hsa: dict[str, Counter] = defaultdict(Counter)
    for bid, car_id in block_to_car.items():
        g_genes = blk_genes.get(bid, {}).get("Gallus_gallus", [])
        h_genes = blk_genes.get(bid, {}).get("Homo_sapiens", [])
        g_chrs = Counter(gga_bed[g]["chr"] for g in g_genes if g in gga_bed)
        h_chrs = Counter(hsa_bed[g]["chr"] for g in h_genes if g in hsa_bed)
        if not g_chrs:
            continue
        for gc, cnt in g_chrs.items():
            gga_to_car[gc][car_id] += cnt
        maj_g = g_chrs.most_common(1)[0][0]
        for hc, cnt in h_chrs.items():
            gga_to_hsa[maj_g][hc] += cnt

    single_gga_audit = {}
    n_present = 0
    cohesions = []
    for mam_chr, info in targets["table1_mam_orthology"].items():
        if not info.get("single_gga"):
            continue
        gga_chr = info["gga"][0]
        car_cnt = gga_to_car.get(gga_chr, Counter())
        tot = sum(car_cnt.values())
        if tot == 0:
            single_gga_audit[f"MAM{mam_chr}_GGA{gga_chr}"] = {"status": "absent_in_aMAM", "n_gga_genes": 0}
            continue
        n_present += 1
        top_car, top_n = car_cnt.most_common(1)[0]
        coh = round(top_n / tot, 4)
        cohesions.append(coh)
        single_gga_audit[f"MAM{mam_chr}_GGA{gga_chr}"] = {
            "status": "present",
            "expected_hsa": info["hsa"],
            "observed_top_hsa": [c for c, _ in gga_to_hsa.get(gga_chr, Counter()).most_common(3)],
            "n_gga_genes": tot,
            "n_cars": len(car_cnt),
            "dominant_car": top_car,
            "car_cohesion": coh,
        }
    return {
        "n_single_gga_targets": len(single_gga_audit),
        "n_present_in_aMAM": n_present,
        "mean_car_cohesion": round(statistics.mean(cohesions), 4) if cohesions else 0.0,
        "median_car_cohesion": round(statistics.median(cohesions), 4) if cohesions else 0.0,
        "details": single_gga_audit,
    }


def evaluate_table_s7_syntenies(
    result,
    blk_genes: dict[str, dict[str, list[str]]],
    hsa_bed: dict[str, dict],
) -> dict:
    """Check whether classic mammalian/eutherian ancestral HSA associations
    (HSA 3-21, 4-8, 12-22, 14-15, 16-19, 7-16, 10-12, 1-6, 5-18) co-occur
    in the same CAR at aMAM, aTHE, aEUT, aBOR.
    """
    pairs = [
        ("3", "21"), ("4", "8"), ("12", "22"), ("14", "15"),
        ("16", "19"), ("7", "16"), ("10", "12"), ("1", "6"), ("5", "18"),
    ]
    out: dict[str, dict] = {}
    for nid in ("aMAM", "aTHE", "aEUT", "aBOR"):
        if nid not in result.nodes:
            continue
        car_hsa: dict[str, Counter] = defaultdict(Counter)
        for ch in result.nodes[nid].chromosomes:
            for bid in ch.msu_order:
                for g in blk_genes.get(bid, {}).get("Homo_sapiens", []):
                    if g in hsa_bed:
                        car_hsa[ch.chr_id][hsa_bed[g]["chr"]] += 1
        found = {}
        for c1, c2 in pairs:
            # Require >= 5 genes of each HSA chr on the same CAR
            hit_cars = [cid for cid, cnt in car_hsa.items() if cnt[c1] >= 5 and cnt[c2] >= 5]
            found[f"HSA{c1}-{c2}"] = {"recovered": bool(hit_cars), "cars": hit_cars}
        out[nid] = {
            "n_recovered": sum(1 for v in found.values() if v["recovered"]),
            "n_total": len(pairs),
            "associations": found,
        }
    return out


def evaluate_mshsb_integrity(
    result,
    blk_genes: dict[str, dict[str, list[str]]],
    hsa_bed: dict[str, dict],
    mshsb_path: Path,
) -> dict:
    """Check what fraction of Damas 2022's 1,215 conserved mammalian msHSBs (>300 kbp)
    remain intact inside a single PANCAKE macroblock or single aMAM CAR.
    """
    if "aMAM" not in result.nodes or not mshsb_path.is_file():
        return {}
    node = result.nodes["aMAM"]
    block_to_car = {b: ch.chr_id for ch in node.chromosomes for b in ch.msu_order}

    # Index Human genes placed in aMAM by chromosome sorted by start
    hsa_placed: dict[str, list[tuple[int, int, str, str]]] = defaultdict(list)
    for bid, car_id in block_to_car.items():
        for g in blk_genes.get(bid, {}).get("Homo_sapiens", []):
            m = hsa_bed.get(g)
            if m:
                hsa_placed[m["chr"]].append((m["start"], m["end"], bid, car_id))
    for lst in hsa_placed.values():
        lst.sort()
    hsa_starts = {c: [x[0] for x in lst] for c, lst in hsa_placed.items()}

    n_total = n_with_2plus_genes = n_single_block = n_single_car = 0
    for r in read_tsv(mshsb_path):
        n_total += 1
        c = r["hsa_chr"]
        st, en = int(r["hsa_start"]), int(r["hsa_end"])
        lst = hsa_placed.get(c)
        if not lst:
            continue
        lo = bisect.bisect_left(hsa_starts[c], st)
        # Step back slightly for genes overlapping st
        lo = max(0, lo - 2)
        blks = set()
        cars = set()
        n_g = 0
        for i in range(lo, len(lst)):
            gs, ge, bid, cid = lst[i]
            if gs > en:
                break
            if ge >= st:
                n_g += 1
                blks.add(bid)
                cars.add(cid)
        if n_g >= 2:
            n_with_2plus_genes += 1
            if len(blks) == 1:
                n_single_block += 1
            if len(cars) == 1:
                n_single_car += 1

    return {
        "n_mshsb_total": n_total,
        "n_mshsb_with_2plus_aMAM_genes": n_with_2plus_genes,
        "single_macroblock_rate": round(n_single_block / max(1, n_with_2plus_genes), 4),
        "single_aMAM_car_rate": round(n_single_car / max(1, n_with_2plus_genes), 4),
    }


def evaluate_branch_rates(result, targets: dict) -> dict:
    """Compare PANCAKE branch rearrangement counts/rates against Damas 2022 Table S6
    along the human, cattle, and sloth lineages.
    """
    br_by_key = {(b.parent, b.child): b for b in result.branches}
    out = {}
    for lineage in ("human_lineage", "cattle_lineage", "sloth_lineage"):
        rows = []
        paper_ebrs, pan_evs = [], []
        paper_rates, pan_rates = [], []
        for rec in targets["branches_table_s6"][lineage]:
            p, c = rec["branch"].split("->")
            br = br_by_key.get((p, c))
            my = rec["my"]
            if br is None:
                rows.append({**rec, "pancake_events": None})
                continue
            ev_cnt = Counter(
                e.get("kind", e.get("event_type", "unknown")) if isinstance(e, dict) else getattr(e, "kind", "unknown")
                for e in br.events
            )
            # Exclude family_loss when comparing structural rearrangement events
            n_struct = sum(v for k, v in ev_cnt.items() if k != "family_loss")
            p_rate = round(n_struct / max(1, my), 3)
            rows.append({
                "branch": rec["branch"],
                "my": my,
                "paper_ebrs": rec["ebrs"],
                "paper_rate": rec["rate"],
                "pancake_total_events": len(br.events),
                "pancake_struct_events": n_struct,
                "pancake_struct_rate": p_rate,
                "pancake_fusions": br.n_fusions,
                "pancake_fissions": br.n_fissions,
                "pancake_family_losses": br.n_family_losses,
                "event_counts": dict(sorted(ev_cnt.items())),
            })
            paper_ebrs.append(float(rec["ebrs"]))
            pan_evs.append(float(n_struct))
            paper_rates.append(float(rec["rate"]))
            pan_rates.append(float(p_rate))
        out[lineage] = {
            "spearman_ebr_vs_struct_events": spearman_r(paper_ebrs, pan_evs),
            "spearman_rate_vs_struct_rate": spearman_r(paper_rates, pan_rates),
            "branches": rows,
        }
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--bed-dir", type=Path, required=True)
    parser.add_argument("--coll-dir", type=Path, default=None)
    parser.add_argument("--tree", type=Path, default=None)
    parser.add_argument("--ploidy", type=Path, default=BENCH / "inputs/ploidy.tsv")
    parser.add_argument("--route", choices=("contiguous", "legacy_msu"), default="contiguous")
    parser.add_argument("--clsb", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--spanning", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--min-block-columns", type=int, default=120)
    parser.add_argument("--outgroup-recovery", action="store_true", default=False)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)

    t0 = time.time()
    tree_path = args.tree or (args.run_dir / "tree.nwk")
    if not tree_path.is_file():
        tree_path = BENCH / "inputs/tree.nwk"
    tree_newick = tree_path.read_text(encoding="utf-8").strip()
    tree_root = TreeNode.from_newick(tree_newick).ensure_node_names()
    leaves = sorted(lf.name for lf in tree_root.iter_leaves())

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
    recon_sec = round(time.time() - t0, 2)

    targets = json.loads((BENCH / "inputs/paper_targets.json").read_text(encoding="utf-8"))
    panel_meta = {r["label"]: r for r in read_tsv(BENCH / "inputs/panel_genomes.tsv")}
    chr_level_leaves = [sp for sp in leaves if panel_meta.get(sp, {}).get("is_chr_level") == "True"]

    beds = load_beds(args.bed_dir, leaves)
    blk_genes, _ = load_block_genes(result, args.run_dir)
    hsa_bed = beds.get("Homo_sapiens", {})
    hsa_anc_maps = map_human_genes_to_ancestors(hsa_bed, BENCH / "inputs/paper_human_to_ancestors.tsv")
    hsa_blk_ori = get_human_block_orientation(result, blk_genes, hsa_bed)

    node_summaries: dict[str, dict] = {}
    all_block_rows: list[dict] = []
    all_adj_rows: list[dict] = []
    for nid in ALL_DAMAS_NODES:
        if nid not in result.nodes:
            continue
        node = result.nodes[nid]
        state = result.nodes_result.nodes[nid]
        n_car = len(node.chromosomes)
        n_main = sum(1 for ch in node.chromosomes if len(ch.msu_order) >= 2)
        n_sing = n_car - n_main
        t_info = targets["nodes_table_s1"].get(nid, {})
        nsum: dict = {
            "n_car": n_car,
            "n_main_car": n_main,
            "n_singleton_car": n_sing,
            "n_blocks_placed": sum(len(ch.msu_order) for ch in node.chromosomes),
            "paper_human_racfs": t_info.get("human_racfs"),
            "paper_human_chrs": t_info.get("human_chrs"),
            "paper_cattle_racfs": t_info.get("cattle_racfs"),
            "paper_cattle_chrs": t_info.get("cattle_chrs"),
            "paper_sloth_racfs": t_info.get("sloth_racfs"),
            "paper_sloth_chrs": t_info.get("sloth_chrs"),
            "car_edge_mismatch": check_car_edge_mismatch(node, state, args.route),
            "n_ambiguous": len(getattr(state, "ambiguous_adjacencies", set()) or ()),
            "n_adjacency_conflicts": len(getattr(state, "adjacency_conflicts", ()) or ()),
        }
        if nid in HUMAN_LINEAGE_NODES and nid in hsa_anc_maps:
            h_metrics, brows, arows = evaluate_human_lineage_node(
                nid, result, args.route, blk_genes, hsa_anc_maps[nid], hsa_blk_ori
            )
            nsum.update(h_metrics)
            all_block_rows.extend(brows)
            all_adj_rows.extend(arows)
        node_summaries[nid] = nsum

    # Extant species block purity at aMAM (or Amniota fallback)
    ref_nid = "aMAM" if "aMAM" in result.nodes else list(node_summaries)[0]
    ref_blocks = {b for ch in result.nodes[ref_nid].chromosomes for b in ch.msu_order}
    extant_purity = evaluate_extant_species_purity(ref_blocks, blk_genes, beds, chr_level_leaves)
    table1_audit = evaluate_amniote_table1_conservation(result, blk_genes, beds, targets)
    table_s7_audit = evaluate_table_s7_syntenies(result, blk_genes, hsa_bed)
    mshsb_audit = evaluate_mshsb_integrity(result, blk_genes, hsa_bed, BENCH / "inputs/paper_sd10_mshsbs.tsv")
    branch_rates = evaluate_branch_rates(result, targets)

    # Human gene retention through pipeline stages
    hsa_total = len(hsa_bed)
    hsa_in_macroblocks = len({g for b in blk_genes for g in blk_genes[b].get("Homo_sapiens", [])})
    hsa_in_amam = len({g for b in ref_blocks for g in blk_genes.get(b, {}).get("Homo_sapiens", [])})

    # Perf metrics from multigenome if present
    mg_perf = {}
    if (args.run_dir / "perf_metrics.json").is_file():
        mg_perf = json.loads((args.run_dir / "perf_metrics.json").read_text(encoding="utf-8"))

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
            "n_leaves": len(leaves),
            "recon_seconds": recon_sec,
        },
        "model_overview": {
            "n_macroblocks": len(result.msus),
            "ref_genomes": result.meta.get("ref_genomes", []),
            "basal_outgroups": contig_meta.get("basal_outgroups", []),
            "spanning_status": span_meta.get("status", "unknown"),
            "n_spanning_corroborated_pairs": len(span_meta.get("corroborated_pairs", [])),
            "hsa_gene_retention": {
                "total_bed_genes": hsa_total,
                "in_macroblocks": hsa_in_macroblocks,
                "in_macroblocks_rate": round(hsa_in_macroblocks / max(1, hsa_total), 4),
                "in_aMAM": hsa_in_amam,
                "in_aMAM_rate": round(hsa_in_amam / max(1, hsa_total), 4),
            },
        },
        "multigenome_perf": mg_perf,
        "nodes": node_summaries,
        "extant_species_purity": extant_purity,
        "amniote_table1_conservation": table1_audit,
        "table_s7_ancestral_syntenies": table_s7_audit,
        "mshsb_integrity": mshsb_audit,
        "branch_rate_concordance": branch_rates,
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    stem = args.out.with_suffix("")
    if all_block_rows:
        write_tsv(Path(f"{stem}_block_purity.tsv"), list(all_block_rows[0].keys()), all_block_rows)
    if all_adj_rows:
        write_tsv(Path(f"{stem}_adjacencies.tsv"), list(all_adj_rows[0].keys()), all_adj_rows)

    print(
        f"=== {args.out.name} (n={len(leaves)}, {args.route}, clsb={args.clsb}, span={args.spanning}, "
        f"rec={args.outgroup_recovery}, m={args.min_block_columns}) [{recon_sec}s] ==="
    )
    print(
        f"Macroblocks={len(result.msus)} | HSA_in_aMAM={hsa_in_amam}/{hsa_total} "
        f"({hsa_in_amam/max(1,hsa_total)*100:.1f}%) | Extant_chr_purity={extant_purity['weighted_overall_chr_purity']:.4f}"
    )
    for nid in HUMAN_LINEAGE_NODES:
        if nid not in node_summaries:
            continue
        ns = node_summaries[nid]
        p = ns.get("purity", {})
        a = ns.get("adjacency", {})
        print(
            f"  {nid:4s}: CAR={ns['n_car']:3d} ({ns['n_main_car']:2d}+{ns['n_singleton_car']:2d} | "
            f"RACF={str(ns['paper_human_racfs']):>2s}, chr={str(ns['paper_human_chrs']):>2s}) | "
            f"blkPur={p.get('weighted_block_anc_chr_purity', 0):.3f} "
            f"carPur={p.get('weighted_car_anc_chr_purity', 0):.3f} "
            f"ARI={p.get('anc_chr_ari', 0):.3f} "
            f"racfARI={p.get('racf_ari', 0):.3f} | "
            f"sRec={str(a.get('signed_recall_all')):>6s} "
            f"uRec={str(a.get('unsigned_recall_all')):>6s} "
            f"wRacf_sRec={str(a.get('signed_recall_within_racf')):>6s} "
            f"oriConc={str(a.get('orientation_concordance')):>6s} | "
            f"mm={ns['car_edge_mismatch']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
