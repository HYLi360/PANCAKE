#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Multi-dimensional structural evaluation of PANCAKE ancestral karyotype
reconstructions on the Ostevik et al. (2020) sunflower benchmark.

Supports both tracks:
- ``--track assemblies``: 6 real Asteraceae/Helianthus genome assemblies
  (H_annuus, H_argophyllus, H_anomalus, H_debilis, Mikania_micrantha, Lactuca_sativa).
- ``--track ostevik5``: exact 5 Ostevik 2020 annual sunflower taxa
  (H_annuus, H_argophyllus, H_niveus, H_petiolaris_pet, H_petiolaris_fal)
  reconstructed purely from raw unclustered genetic-map marker tables.

Evaluates well beyond CAR count:
1. Graph invariants (car_edge_mismatch == 0, n_ambiguous, n_adjacency_conflicts).
2. Per-species block chromosome purity, split by Ostevik 2020's 9 collinear vs
   8 translocating hotspot chromosomes (Chr04, 06, 07, 12, 13, 15, 16, 17).
3. Translocation hotspot & pair concordance vs Ostevik 2020 BG/MC/AK karyotypes.
4. Signed & unsigned inter-block adjacency recall at every internal node.
5. Gene/locus survival across pipeline stages, CAR ARI/homogeneity/completeness,
   and branch evolutionary events (rct, inversion, fusion, fission, wgd).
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
INPUTS = BENCH / "inputs"

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.ancestral import (  # noqa: E402
    KaryotypeConfig,
    canonical_directed_adjacency,
    reconstruct_contiguous_karyotypes,
)
from pancake.ancestral.legacy import reconstruct_legacy_msu_karyotypes  # noqa: E402
from pancake.sim.tree import TreeNode  # noqa: E402

COLLINEAR_NUMS = {1, 2, 3, 5, 8, 9, 10, 11, 14}
HOTSPOT_NUMS = {4, 6, 7, 12, 13, 15, 16, 17}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, fields: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def chr_num_from_ann(chrom: str) -> int | None:
    digits = "".join(ch for ch in chrom if ch.isdigit())
    if not digits:
        return None
    val = int(digits[-2:]) if len(digits) >= 2 else int(digits)
    return val if 1 <= val <= 17 else None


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
    denom = 0.5 * (sum_ai + sum_bj) - expected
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


def load_beds(bed_dir: Path) -> dict[str, dict[str, dict]]:
    out: dict[str, dict[str, dict]] = {}
    for p in sorted(bed_dir.glob("*.bed")):
        sp = p.stem
        out[sp] = {
            r["gene_id"]: {
                "chr": r["chr"],
                "start": int(r["start"]),
                "end": int(r["end"]),
                "strand": r["strand"],
                "order": int(r["order"]),
            }
            for r in read_tsv(p)
        }
    return out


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


def extract_leaf_block_sequences(result, leaf_names: set[str]) -> dict[str, dict[str, list[tuple[str, str, int]]]]:
    """Return genome -> chr_id -> [(block_id, ori, n_cols)] in physical leaf order."""
    out: dict[str, dict[str, list[tuple[str, str, int]]]] = {}
    for gname, node in result.nodes.items():
        if gname not in leaf_names:
            continue
        chrs: dict[str, list[tuple[str, str, int]]] = {}
        for ch in node.chromosomes:
            seq = []
            for blk in ch.blocks:
                if blk.status == "present":
                    ori = blk.orientation if blk.orientation in {"+", "-"} else "+"
                    seq.append((blk.msu_id, ori, max(1, blk.n_columns)))
            chrs[ch.chr_id] = seq
        out[gname] = chrs
    return out


def directed_adjs_from_leaf_blocks(
    leaf_seqs: dict[str, dict[str, list[tuple[str, str, int]]]],
    valid_blocks: set[str],
) -> dict[str, set]:
    """Extract canonical signed adjacent block pairs along each extant chromosome."""
    by_sp: dict[str, set] = {}
    for sp, chrs in leaf_seqs.items():
        adjs: set = set()
        for seq in chrs.values():
            filt = [(b, o) for b, o, _c in seq if b in valid_blocks]
            # Collapse consecutive repeats of the same block
            dedup: list[tuple[str, str]] = []
            for b, o in filt:
                if not dedup or dedup[-1][0] != b:
                    dedup.append((b, o))
            for (b1, o1), (b2, o2) in zip(dedup, dedup[1:]):
                if b1 == b2:
                    continue
                e1 = (b1, "t" if o1 == "+" else "h")
                e2 = (b2, "h" if o2 == "+" else "t")
                adjs.add(canonical_directed_adjacency(e1, e2))
        by_sp[sp] = adjs
    return by_sp


def parsimony_certified_block_adjacencies(
    tree_root: TreeNode,
    sp_adjs: dict[str, set],
) -> dict[str, set]:
    """Multi-branch parsimony-certified signed block adjacencies per internal node."""
    all_leaves = {lf.name for lf in tree_root.iter_leaves()}
    out: dict[str, set] = {}
    for node in tree_root.traverse("preorder"):
        if node.is_leaf():
            continue
        branch_sets = [{lf.name for lf in ch.iter_leaves()} for ch in node.children]
        node_leaves = set().union(*branch_sets)
        outside = all_leaves - node_leaves
        if outside:
            branch_sets.append(outside)
        counts: Counter = Counter()
        for bset in branch_sets:
            badjs = set()
            for lf in bset:
                badjs |= sp_adjs.get(lf, set())
            for adj in badjs:
                counts[adj] += 1
        raw = {adj for adj, c in counts.items() if c >= 2}
        deg: Counter = Counter()
        for e1, e2 in raw:
            deg[e1] += 1
            deg[e2] += 1
        out[node.name] = {adj for adj in raw if deg[adj[0]] == 1 and deg[adj[1]] == 1}
    return out


def compute_node_metrics(
    node_id: str,
    result,
    beds: dict[str, dict[str, dict]],
    occ: dict[tuple[str, str], list[dict]],
    helianthus_taxa: list[str],
    cert_block_adjs: set,
    leaf_block_adjs: dict[str, set],
) -> tuple[dict, list[dict], list[dict]]:
    node = result.nodes[node_id]
    state = result.nodes_result.nodes[node_id]
    node_blocks = {b for ch in node.chromosomes for b in ch.msu_order}
    block_to_car = {b: ch.chr_id for ch in node.chromosomes for b in ch.msu_order}

    is_directed = bool(getattr(state, "directed_adjacencies", None)) or bool(
        getattr(state, "oriented_chromosomes", None)
    )
    car_edges: set = set()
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

    # Per-block & per-CAR gene chromosome votes across all Helianthus taxa
    block_sp_chr: dict[str, dict[str, Counter]] = defaultdict(lambda: defaultdict(Counter))
    car_sp_chr: dict[str, dict[str, Counter]] = defaultdict(lambda: defaultdict(Counter))
    ann_gene_chr_labels: list[str] = []
    ann_gene_car_labels: list[str] = []
    ann_gene_to_car: dict[str, str] = {}

    for sp in helianthus_taxa:
        sp_bed = beds.get(sp, {})
        for gid, meta in sp_bed.items():
            obs = [o for o in occ.get((sp, gid), ()) if o["block_id"] in node_blocks]
            bset = {o["block_id"] for o in obs}
            if len(bset) != 1:
                continue
            bid = next(iter(bset))
            cid = block_to_car[bid]
            block_sp_chr[bid][sp][meta["chr"]] += 1
            car_sp_chr[cid][sp][meta["chr"]] += 1
            if sp == "H_annuus":
                ann_gene_chr_labels.append(meta["chr"])
                ann_gene_car_labels.append(cid)
                ann_gene_to_car[gid] = cid

    # Block purity (overall, per species, and 9-collinear vs 8-hotspot split by dominant H_annuus chr)
    sp_num: Counter = Counter()
    sp_den: Counter = Counter()
    sp_pure_blocks: Counter = Counter()
    sp_eval_blocks: Counter = Counter()
    col_num = col_den = hot_num = hot_den = 0
    block_rows: list[dict] = []
    block_ann_chr: dict[str, str] = {}

    for bid in sorted(node_blocks):
        ann_votes = block_sp_chr[bid].get("H_annuus", Counter())
        dom_ann = ann_votes.most_common(1)[0][0] if ann_votes else "unknown"
        block_ann_chr[bid] = dom_ann
        cnum = chr_num_from_ann(dom_ann) if dom_ann != "unknown" else None
        chr_class = (
            "collinear_9" if cnum in COLLINEAR_NUMS else
            "hotspot_8" if cnum in HOTSPOT_NUMS else
            "unknown"
        )
        b_num = b_den = 0
        breakdown = {}
        for sp in helianthus_taxa:
            vc = block_sp_chr[bid].get(sp)
            if not vc:
                continue
            tot = sum(vc.values())
            top_c, top_n = vc.most_common(1)[0]
            sp_num[sp] += top_n
            sp_den[sp] += tot
            sp_eval_blocks[sp] += 1
            if len(vc) == 1:
                sp_pure_blocks[sp] += 1
            b_num += top_n
            b_den += tot
            breakdown[sp] = f"{top_c}({top_n}/{tot})"
            if chr_class == "collinear_9":
                col_num += top_n
                col_den += tot
            elif chr_class == "hotspot_8":
                hot_num += top_n
                hot_den += tot
        block_rows.append({
            "node_id": node_id,
            "block_id": bid,
            "car_id": block_to_car[bid],
            "dom_ann_chr": dom_ann,
            "ostevik_class": chr_class,
            "n_genes_hel": b_den,
            "weighted_purity": round(b_num / b_den, 6) if b_den else "unknown",
            "species_chr_breakdown": json.dumps(breakdown, sort_keys=True),
        })

    tot_num = sum(sp_num.values())
    tot_den = sum(sp_den.values())

    # CAR composition & 9-collinear vs 8-hotspot CAR cohesion
    car_rows: list[dict] = []
    ann_chr_to_cars: dict[str, Counter] = defaultdict(Counter)
    for ch in node.chromosomes:
        cid = ch.chr_id
        ext_dist = {sp: dict(sorted(car_sp_chr[cid][sp].items())) for sp in helianthus_taxa if car_sp_chr[cid].get(sp)}
        ann_d = car_sp_chr[cid].get("H_annuus", Counter())
        for ac, cnt in ann_d.items():
            ann_chr_to_cars[ac][cid] += cnt
        dom_ann = ann_d.most_common(1)[0][0] if ann_d else "unknown"
        ann_tot = sum(ann_d.values())
        ann_pur = round(ann_d[dom_ann] / ann_tot, 6) if ann_tot else "unknown"
        car_rows.append({
            "node_id": node_id,
            "car_id": cid,
            "n_blocks": len(ch.msu_order),
            "total_span": int(getattr(ch, "total_span", 0) or sum(b.n_columns for b in ch.blocks)),
            "dom_ann_chr": dom_ann,
            "ann_chr_purity": ann_pur,
            "extant_chr_distribution": json.dumps(ext_dist, sort_keys=True),
        })

    # Per-chromosome CAR fragmentation on the 9 collinear vs 8 hotspot chromosomes
    col_chrs_1car = 0
    col_cohesions = []
    hot_cohesions = []
    chr_car_summary = {}
    for ac, ccounts in sorted(ann_chr_to_cars.items()):
        tot = sum(ccounts.values())
        top_car, top_n = ccounts.most_common(1)[0]
        coh = top_n / tot if tot else 0.0
        n_major = sum(1 for v in ccounts.values() if v >= max(10, 0.05 * tot))
        cnum = chr_num_from_ann(ac)
        chr_car_summary[ac] = {
            "ostevik_class": "collinear_9" if cnum in COLLINEAR_NUMS else "hotspot_8" if cnum in HOTSPOT_NUMS else "unknown",
            "n_genes": tot,
            "dominant_car": top_car,
            "dominant_car_fraction": round(coh, 6),
            "n_major_cars": n_major,
        }
        if cnum in COLLINEAR_NUMS:
            col_cohesions.append(coh)
            if n_major == 1 and coh >= 0.85:
                col_chrs_1car += 1
        elif cnum in HOTSPOT_NUMS:
            hot_cohesions.append(coh)

    # Signed & unsigned adjacency recall against multi-branch parsimony-certified block edges
    ref_signed = {e for e in cert_block_adjs if e[0][0] in node_blocks and e[1][0] in node_blocks}
    ref_unsigned = {frozenset((e[0][0], e[1][0])) for e in ref_signed}
    if is_directed:
        mod_signed = accepted_edges
        mod_unsigned = {frozenset((e[0][0], e[1][0])) for e in mod_signed}
    else:
        mod_signed = set()
        mod_unsigned = set()
        for ch in node.chromosomes:
            for b1, b2 in zip(ch.msu_order, ch.msu_order[1:]):
                mod_unsigned.add(frozenset((b1, b2)))
    signed_shared = ref_signed & mod_signed
    unsigned_shared = ref_unsigned & mod_unsigned

    # Model-only edges corroborated by >=1 extant leaf
    any_leaf_signed = set().union(*leaf_block_adjs.values()) if leaf_block_adjs else set()
    any_leaf_unsigned = {frozenset((e[0][0], e[1][0])) for e in any_leaf_signed}
    mod_only_signed = mod_signed - ref_signed
    mod_only_leaf_supported = sum(1 for e in mod_only_signed if e in any_leaf_signed)
    mod_only_unsigned_supported = sum(
        1 for e in mod_only_signed if e not in any_leaf_signed and frozenset((e[0][0], e[1][0])) in any_leaf_unsigned
    )

    n_main = sum(1 for ch in node.chromosomes if len(ch.msu_order) >= 2)
    n_sing = len(node.chromosomes) - n_main
    n_amb = sum(1 for _ in getattr(state, "ambiguous_adjacencies", ()))
    ari = adjusted_rand_index(ann_gene_chr_labels, ann_gene_car_labels)
    hom, comp = homogeneity_completeness(ann_gene_chr_labels, ann_gene_car_labels)

    # Filter to collinear-9 genes only for clean ARI check
    c9_t, c9_p = [], []
    for t, p in zip(ann_gene_chr_labels, ann_gene_car_labels):
        if chr_num_from_ann(t) in COLLINEAR_NUMS:
            c9_t.append(t)
            c9_p.append(p)
    ari_col9 = adjusted_rand_index(c9_t, c9_p)

    summary = {
        "n_car": len(node.chromosomes),
        "n_main_car": n_main,
        "n_singleton_car": n_sing,
        "n_blocks_placed": len(node_blocks),
        "car_edge_mismatch": car_edge_mismatch,
        "n_directed_adjacencies": len(accepted_edges),
        "n_ambiguous": n_amb,
        "n_adjacency_conflicts": len(conflicts),
        "purity": {
            "weighted_block_helianthus_chr_purity": round(tot_num / tot_den, 6) if tot_den else "unknown",
            "collinear_9_block_purity": round(col_num / col_den, 6) if col_den else "unknown",
            "hotspot_8_block_purity": round(hot_num / hot_den, 6) if hot_den else "unknown",
            "per_species": {
                sp: {
                    "purity": round(sp_num[sp] / sp_den[sp], 6) if sp_den[sp] else "unknown",
                    "genes_covered": sp_den[sp],
                    "n_100pct_pure_blocks": sp_pure_blocks[sp],
                    "n_eval_blocks": sp_eval_blocks[sp],
                }
                for sp in helianthus_taxa
            },
            "ann_chr_vs_car_ari": ari,
            "ann_collinear9_vs_car_ari": ari_col9,
            "ann_chr_vs_car_homogeneity": hom,
            "ann_chr_vs_car_completeness": comp,
            "collinear9_mean_car_cohesion": round(statistics.mean(col_cohesions), 6) if col_cohesions else "unknown",
            "hotspot8_mean_car_cohesion": round(statistics.mean(hot_cohesions), 6) if hot_cohesions else "unknown",
            "collinear9_intact_single_car_count": col_chrs_1car,
            "per_ann_chr_car_summary": chr_car_summary,
        },
        "adjacency": {
            "n_signed_reference": len(ref_signed),
            "n_signed_model": len(mod_signed),
            "n_signed_shared": len(signed_shared),
            "signed_recall": round(len(signed_shared) / len(ref_signed), 6) if ref_signed else "unknown",
            "signed_precision": round(len(signed_shared) / len(mod_signed), 6) if mod_signed else "unknown",
            "n_unsigned_reference": len(ref_unsigned),
            "n_unsigned_model": len(mod_unsigned),
            "n_unsigned_shared": len(unsigned_shared),
            "unsigned_recall": round(len(unsigned_shared) / len(ref_unsigned), 6) if ref_unsigned else "unknown",
            "model_only_signed": len(mod_only_signed),
            "model_only_leaf_signed_supported": mod_only_leaf_supported,
            "model_only_leaf_unsigned_supported": mod_only_unsigned_supported,
        },
        "ann_gene_to_car_count": len(ann_gene_to_car),
    }
    return summary, block_rows, car_rows


def detect_extant_translocations_and_inversions(
    result,
    beds: dict[str, dict[str, dict]],
    occ: dict[tuple[str, str], list[dict]],
    helianthus_taxa: list[str],
    ostevik_bg: dict | None,
) -> dict:
    """Using PANCAKE's reconstructed macroblocks, map each non-ANN Helianthus
    chromosome back to H_annuus chromosomes to test Ostevik 2020's central
    finding: inter-chromosomal translocations are concentrated exclusively in
    8 of 17 chromosomes (Chr04, 06, 07, 12, 13, 15, 16, 17).
    """
    # Map each macroblock -> dominant H_annuus chromosome & orientation on H_annuus
    all_blocks = {rec["msu_id"] for rec in result.msus}
    block_ann_votes: dict[str, Counter] = defaultdict(Counter)
    for gid, meta in beds["H_annuus"].items():
        for o in occ.get(("H_annuus", gid), ()):
            if o["block_id"] in all_blocks:
                block_ann_votes[o["block_id"]][meta["chr"]] += 1
    block_to_ann = {
        bid: vc.most_common(1)[0][0]
        for bid, vc in block_ann_votes.items()
        if vc and vc.most_common(1)[0][1] / sum(vc.values()) >= 0.80
    }

    # Physical orientation of each block on H_annuus
    ann_block_ori: dict[str, str] = {}
    if "H_annuus" in result.nodes:
        for ch in result.nodes["H_annuus"].chromosomes:
            w = defaultdict(Counter)
            for blk in ch.blocks:
                if blk.status == "present" and blk.orientation in {"+", "-"}:
                    w[blk.msu_id][blk.orientation] += max(1, blk.n_columns)
            for bid, cw in w.items():
                ann_block_ori[bid] = cw.most_common(1)[0][0]

    # Per wild species, analyze chromosome composition in H_annuus coordinates
    per_taxon: dict[str, dict] = {}
    all_translocating_nums: set[int] = set()
    all_trans_pairs_in_hotspot8 = 0
    all_trans_pairs_total = 0

    for sp in helianthus_taxa:
        if sp == "H_annuus" or sp not in result.nodes:
            continue
        sp_node = result.nodes[sp]
        mixed_chrs = []
        trans_pairs: set[tuple[int, int]] = set()
        trans_nums: set[int] = set()
        inv_blocks = 0
        eval_ori_blocks = 0
        for ch in sp_node.chromosomes:
            # Sum block column weight per H_annuus chromosome on this wild chromosome
            ann_w: Counter = Counter()
            ann_blk_cnt: Counter = Counter()
            for blk in ch.blocks:
                if blk.status != "present":
                    continue
                ac = block_to_ann.get(blk.msu_id)
                if ac is None:
                    continue
                cnum = chr_num_from_ann(ac)
                if cnum is None:
                    continue
                w_col = max(1, blk.n_columns)
                ann_w[cnum] += w_col
                ann_blk_cnt[cnum] += 1
                aori = ann_block_ori.get(blk.msu_id)
                if aori in {"+", "-"} and blk.orientation in {"+", "-"}:
                    eval_ori_blocks += 1
                    if aori != blk.orientation:
                        inv_blocks += 1

            tot_w = sum(ann_w.values())
            if tot_w == 0:
                continue
            # Require >= 8% of chromosome block columns (or >=2 blocks) to call a genuine translocation partner
            partners = sorted(
                cnum for cnum, wv in ann_w.items()
                if wv / tot_w >= 0.08 or (ann_blk_cnt[cnum] >= 2 and wv / tot_w >= 0.04)
            )
            if len(partners) >= 2:
                mixed_chrs.append({
                    "chr_id": ch.chr_id,
                    "ann_chr_nums": partners,
                    "ann_chr_weights": {f"A{k:02d}": ann_w[k] for k in partners},
                })
                trans_nums.update(partners)
                for i in range(len(partners)):
                    for j in range(i + 1, len(partners)):
                        pair = (partners[i], partners[j])
                        trans_pairs.add(pair)

        all_translocating_nums.update(trans_nums)
        n_in_hot8 = sum(1 for a, b in trans_pairs if a in HOTSPOT_NUMS and b in HOTSPOT_NUMS)
        all_trans_pairs_in_hotspot8 += n_in_hot8
        all_trans_pairs_total += len(trans_pairs)

        rec: dict = {
            "n_mixed_chromosomes": len(mixed_chrs),
            "translocating_ann_chrs": [f"A{n:02d}" for n in sorted(trans_nums)],
            "translocation_pairs": [[f"A{a:02d}", f"A{b:02d}"] for a, b in sorted(trans_pairs)],
            "pairs_exclusively_in_ostevik_hotspot8": f"{n_in_hot8}/{len(trans_pairs)}",
            "hotspot8_pair_purity": round(n_in_hot8 / len(trans_pairs), 6) if trans_pairs else "unknown",
            "inverted_block_instances": inv_blocks,
            "evaluable_oriented_instances": eval_ori_blocks,
            "mixed_chromosomes": mixed_chrs,
        }

        # Direct comparison vs Ostevik 2020 BG if this taxon is one of the 5 Ostevik taxa
        if ostevik_bg and sp in ostevik_bg.get("taxa_summary", {}):
            ref_pairs = {
                tuple(sorted((chr_num_from_ann(a), chr_num_from_ann(b))))
                for a, b in ostevik_bg["taxa_summary"][sp]["translocation_chr_pairs"]
            }
            hit = ref_pairs & trans_pairs
            rec["ostevik_bg_ref_pairs"] = [[f"A{a:02d}", f"A{b:02d}"] for a, b in sorted(ref_pairs)]
            rec["ostevik_bg_pair_recall"] = round(len(hit) / len(ref_pairs), 6) if ref_pairs else 1.0
            rec["ostevik_bg_pair_precision"] = round(len(hit) / len(trans_pairs), 6) if trans_pairs else (1.0 if not ref_pairs else 0.0)
        per_taxon[sp] = rec

    obs_in_hot8 = all_translocating_nums & HOTSPOT_NUMS
    obs_in_col9 = all_translocating_nums & COLLINEAR_NUMS
    return {
        "translocating_ann_chrs_union": [f"A{n:02d}" for n in sorted(all_translocating_nums)],
        "hotspot8_hit_count": len(obs_in_hot8),
        "hotspot8_recall": round(len(obs_in_hot8) / len(HOTSPOT_NUMS), 6),
        "collinear9_false_translocation_count": len(obs_in_col9),
        "collinear9_specificity": round(1.0 - len(obs_in_col9) / len(COLLINEAR_NUMS), 6),
        "all_pairs_hotspot8_fraction": (
            round(all_trans_pairs_in_hotspot8 / all_trans_pairs_total, 6)
            if all_trans_pairs_total
            else "unknown"
        ),
        "per_taxon": per_taxon,
    }


def evaluate_ostevik_mgr_adjacencies(
    result,
    beds: dict[str, dict[str, dict]],
    occ: dict[tuple[str, str], list[dict]],
    meta_dir: Path,
    ostevik_mgr: dict,
    node_id: str,
) -> dict:
    """For Track 2 (ostevik5), project Ostevik 2020's BG/MC/AK certified
    ancestral block adjacencies onto PANCAKE macroblocks via shared ANN cM
    ordering and compute exact signed/unsigned recall."""
    # Load H_annuus loci with exact ann_chr & ann_cm
    ann_loci = read_tsv(meta_dir / "H_annuus_loci.tsv")
    node = result.nodes[node_id]
    state = result.nodes_result.nodes[node_id]
    node_blocks = {b for ch in node.chromosomes for b in ch.msu_order}
    block_to_car = {b: ch.chr_id for ch in node.chromosomes for b in ch.msu_order}

    # For each H_annuus chromosome, get ordered (ann_cm, block_id, ori)
    ann_ori: dict[str, str] = {}
    for ch in result.nodes["H_annuus"].chromosomes:
        w = defaultdict(Counter)
        for blk in ch.blocks:
            if blk.status == "present" and blk.orientation in {"+", "-"}:
                w[blk.msu_id][blk.orientation] += max(1, blk.n_columns)
        for bid, cw in w.items():
            ann_ori[bid] = cw.most_common(1)[0][0]

    by_chr_cm: dict[str, list[tuple[float, str]]] = defaultdict(list)
    for row in ann_loci:
        obs = [o for o in occ.get(("H_annuus", row["gene_id"]), ()) if o["block_id"] in node_blocks]
        bset = {o["block_id"] for o in obs}
        if len(bset) == 1:
            by_chr_cm[row["chr"]].append((float(row["ann_cm"]), next(iter(bset))))
    for c in by_chr_cm:
        by_chr_cm[c].sort()

    # Check if accepted directed adjacencies at node_id match Ostevik BG/MC/AK
    is_directed = bool(getattr(state, "directed_adjacencies", None)) or bool(
        getattr(state, "oriented_chromosomes", None)
    )
    mod_signed = set(state.directed_adjacencies) if is_directed else set()
    mod_unsigned = (
        {frozenset((e[0][0], e[1][0])) for e in mod_signed}
        if is_directed
        else {
            frozenset((b1, b2))
            for ch in node.chromosomes
            for b1, b2 in zip(ch.msu_order, ch.msu_order[1:])
        }
    )

    out = {}
    for ds_name in ("BG", "MC", "AK"):
        ds = ostevik_mgr[ds_name]
        ann_chrs = ds["genomes"]["H_annuus"]
        cert_list = ds["certified_ancestral_adjacencies"][node_id]["adjacencies"]

        # Map each Ostevik block B_i (ordered along its ANN chromosome) to PANCAKE block
        # by equal quantile partition of that ANN chromosome's covered cM span
        ost_blk_to_pan: dict[str, str] = {}
        for ch_idx, blk_list in enumerate(ann_chrs):
            ac = f"A{[1,2,3,5,8,9,10,11,14,4,7,13,6,12,15,16,17][ch_idx]:02d}"
            pts = by_chr_cm.get(ac, [])
            if not pts or not blk_list:
                continue
            n_b = len(blk_list)
            for bi, bnum in enumerate(blk_list):
                lo = int(bi * len(pts) / n_b)
                hi = max(lo + 1, int((bi + 1) * len(pts) / n_b))
                votes = Counter(b for _, b in pts[lo:hi])
                if votes:
                    dom, cnt = votes.most_common(1)[0]
                    if cnt / sum(votes.values()) >= 0.5:
                        ost_blk_to_pan[f"B{abs(bnum)}"] = dom

        ref_signed: set = set()
        ref_unsigned: set = set()
        same_blk = same_car = mapped_both = 0
        for adj_s in cert_list:
            left, right = adj_s.split("~")
            m1, e1 = left.split(":")
            m2, e2 = right.split(":")
            p1, p2 = ost_blk_to_pan.get(m1), ost_blk_to_pan.get(m2)
            if not p1 or not p2:
                continue
            mapped_both += 1
            if block_to_car[p1] == block_to_car[p2]:
                same_car += 1
            if p1 == p2:
                same_blk += 1
                continue
            ref_unsigned.add(frozenset((p1, p2)))
            o1, o2 = ann_ori.get(p1, "+"), ann_ori.get(p2, "+")
            pe1 = (p1, e1 if o1 == "+" else ("h" if e1 == "t" else "t"))
            pe2 = (p2, e2 if o2 == "+" else ("h" if e2 == "t" else "t"))
            ref_signed.add(canonical_directed_adjacency(pe1, pe2))

        out[ds_name] = {
            "n_ostevik_blocks_mapped": len(ost_blk_to_pan),
            "n_cert_both_mapped": mapped_both,
            "n_cert_same_car": same_car,
            "same_car_rate": round(same_car / mapped_both, 6) if mapped_both else "unknown",
            "n_cert_same_block": same_blk,
            "n_inter_signed_ref": len(ref_signed),
            "n_inter_signed_hit": len(ref_signed & mod_signed),
            "signed_recall": round(len(ref_signed & mod_signed) / len(ref_signed), 6) if ref_signed else "unknown",
            "n_inter_unsigned_ref": len(ref_unsigned),
            "n_inter_unsigned_hit": len(ref_unsigned & mod_unsigned),
            "unsigned_recall": round(len(ref_unsigned & mod_unsigned) / len(ref_unsigned), 6) if ref_unsigned else "unknown",
        }
    return out


def compute_gene_survival(
    beds: dict[str, dict[str, dict]],
    occ: dict[tuple[str, str], list[dict]],
    root_blocks: set[str],
) -> dict:
    per_sp = {}
    tot_all = tot_mb = tot_root = 0
    for sp, sp_bed in sorted(beds.items()):
        n_all = len(sp_bed)
        n_mb = 0
        n_rt = 0
        for gid in sp_bed:
            bset = {o["block_id"] for o in occ.get((sp, gid), ()) if o["block_id"] != "unknown"}
            if bset:
                n_mb += 1
            if bset & root_blocks:
                n_rt += 1
        per_sp[sp] = {
            "total_genes": n_all,
            "in_macroblocks": n_mb,
            "in_root_node": n_rt,
            "macroblock_rate": round(n_mb / max(1, n_all), 6),
            "root_placed_rate": round(n_rt / max(1, n_all), 6),
        }
        tot_all += n_all
        tot_mb += n_mb
        tot_root += n_rt
    return {
        "total_genes": tot_all,
        "macroblock_rate": round(tot_mb / max(1, tot_all), 6),
        "root_placed_rate": round(tot_root / max(1, tot_all), 6),
        "per_species": per_sp,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--track", choices=("assemblies", "ostevik5"), required=True)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--bed-dir", type=Path, required=True)
    parser.add_argument("--coll-dir", type=Path, default=None)
    parser.add_argument("--tree", type=Path, required=True)
    parser.add_argument("--ploidy", type=Path, default=None)
    parser.add_argument("--route", choices=("contiguous", "legacy_msu"), default="contiguous")
    parser.add_argument("--clsb", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--spanning", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--min-block-columns", type=int, default=120)
    parser.add_argument("--outgroup-recovery", action="store_true", default=False)
    parser.add_argument("--scaffold-genomes", nargs="*", default=None)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    tree_newick = args.tree.read_text(encoding="utf-8").strip()
    tree_root = TreeNode.from_newick(tree_newick).ensure_node_names()
    ploidy_path = args.ploidy if (args.ploidy and args.ploidy.is_file()) else None

    min_locus = min(45, max(4, args.min_block_columns // 2)) if args.track == "ostevik5" else min(45, args.min_block_columns)
    cfg = KaryotypeConfig(
        min_block_columns=args.min_block_columns,
        min_locus_columns=min_locus,
        clsb_merge=args.clsb,
        outgroup_recovery=args.outgroup_recovery,
        scaffold_genomes=tuple(args.scaffold_genomes) if args.scaffold_genomes else (),
    )
    if args.route == "contiguous":
        result = reconstruct_contiguous_karyotypes(
            args.run_dir,
            tree_newick=tree_newick,
            ploidy_path=ploidy_path,
            config=cfg,
            spanning_coll_dir=args.coll_dir if (args.spanning and args.coll_dir) else None,
        )
    else:
        result = reconstruct_legacy_msu_karyotypes(
            args.run_dir,
            tree_newick=tree_newick,
            ploidy_path=ploidy_path,
            min_msu_columns=args.min_block_columns,
        )

    beds = load_beds(args.bed_dir)
    occ, _atom_rank = load_model_occurrences(result, args.run_dir)
    leaf_names = {lf.name for lf in tree_root.iter_leaves()}
    leaf_seqs = extract_leaf_block_sequences(result, leaf_names)

    if args.track == "assemblies":
        helianthus_taxa = [sp for sp in ("H_annuus", "H_argophyllus", "H_anomalus", "H_debilis") if sp in beds]
        eval_nodes = [n for n in ("A_Heliantheae", "A_Hel", "A_ann_arg", "A_pet_clade") if n in result.nodes]
        focal_root = "A_Hel"
    else:
        helianthus_taxa = [
            sp for sp in ("H_annuus", "H_argophyllus", "H_niveus", "H_petiolaris_pet", "H_petiolaris_fal")
            if sp in beds
        ]
        eval_nodes = [n for n in ("A_hel", "A_ann_arg", "A_pet_niv", "A_pet") if n in result.nodes]
        focal_root = "A_hel"

    all_blocks = {rec["msu_id"] for rec in result.msus}
    leaf_block_adjs = directed_adjs_from_leaf_blocks(leaf_seqs, all_blocks)
    cert_block_adjs = parsimony_certified_block_adjacencies(tree_root, leaf_block_adjs)

    ostevik_mgr_path = INPUTS / "ostevik_mgr_karyotypes.json"
    ostevik_mgr = json.loads(ostevik_mgr_path.read_text(encoding="utf-8")) if ostevik_mgr_path.is_file() else {}

    node_summaries: dict[str, dict] = {}
    all_block_rows: list[dict] = []
    all_car_rows: list[dict] = []
    for nid in eval_nodes:
        nsum, brows, crows = compute_node_metrics(
            nid, result, beds, occ, helianthus_taxa,
            cert_block_adjs.get(nid, set()), leaf_block_adjs,
        )
        if args.track == "ostevik5" and ostevik_mgr:
            meta_dir = args.bed_dir.parent / "meta"
            nsum["ostevik_mgr_projection"] = evaluate_ostevik_mgr_adjacencies(
                result, beds, occ, meta_dir, ostevik_mgr, nid
            )
        node_summaries[nid] = nsum
        all_block_rows.extend(brows)
        all_car_rows.extend(crows)

    translocations = detect_extant_translocations_and_inversions(
        result, beds, occ, helianthus_taxa, ostevik_mgr.get("BG")
    )

    focal_blocks = {b for ch in result.nodes[focal_root].chromosomes for b in ch.msu_order}
    survival = compute_gene_survival(beds, occ, focal_blocks)

    # Save focal-node H_annuus gene -> CAR mapping for cross-threshold stability ARI
    ann_block_to_car = {
        b: ch.chr_id
        for ch in result.nodes[focal_root].chromosomes
        for b in ch.msu_order
    }
    focal_ann_partition: dict[str, str] = {}
    for gid in beds["H_annuus"]:
        bset = {o["block_id"] for o in occ.get(("H_annuus", gid), ()) if o["block_id"] in ann_block_to_car}
        if len(bset) == 1:
            focal_ann_partition[gid] = ann_block_to_car[next(iter(bset))]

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
            "wgd_detail": br.wgd_detail,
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
        "track": args.track,
        "focal_root": focal_root,
        "config": {
            "run_dir": str(args.run_dir),
            "route": args.route,
            "clsb": args.clsb,
            "spanning": args.spanning,
            "min_block_columns": args.min_block_columns,
            "outgroup_recovery": args.outgroup_recovery,
            "scaffold_genomes": args.scaffold_genomes or [],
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
        "translocation_hotspots": translocations,
        "gene_survival": survival,
        "branches": branch_events,
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    stem = args.out.with_suffix("")
    if all_block_rows:
        write_tsv(Path(f"{stem}_block_purity.tsv"), list(all_block_rows[0].keys()), all_block_rows)
    if all_car_rows:
        write_tsv(Path(f"{stem}_car_composition.tsv"), list(all_car_rows[0].keys()), all_car_rows)
    # Compact partition file stored in external cache for cross-threshold stability ARI
    part_dir = Path(os.environ.get("SUNFLOWER_CACHE", str(_resolve_data_root() / "sunflower_ostevik2020"))).expanduser() / "partitions"
    part_dir.mkdir(parents=True, exist_ok=True)
    (part_dir / f"{stem.name}_ann_partition.json").write_text(
        json.dumps(focal_ann_partition), encoding="utf-8"
    )

    f = node_summaries[focal_root]
    print(
        f"[{args.track}] {args.out.name}: MB={len(result.msus):3d} | "
        f"{focal_root} CAR={f['n_car']:2d} ({f['n_main_car']}+{f['n_singleton_car']}) | "
        f"purity={f['purity']['weighted_block_helianthus_chr_purity']} "
        f"(col9={f['purity']['collinear_9_block_purity']}, hot8={f['purity']['hotspot_8_block_purity']}) | "
        f"adj_signed={f['adjacency']['n_signed_shared']}/{f['adjacency']['n_signed_reference']} "
        f"({f['adjacency']['signed_recall']}) | "
        f"ARI={f['purity']['ann_chr_vs_car_ari']} | "
        f"hot8_hit={translocations['hotspot8_hit_count']}/8 col9_fp={translocations['collinear9_false_translocation_count']} | "
        f"mismatch={f['car_edge_mismatch']} amb={f['n_ambiguous']}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
