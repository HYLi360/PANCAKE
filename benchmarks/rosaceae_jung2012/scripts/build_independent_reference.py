#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Build zero-leakage independent structural reference inputs for rosaceae_jung2012.

Reads ONLY raw pairwise DIAMOND BLAST hits, prepared RefSeq BED files, the
curated ARK9 reference interval table (adopted from Jung et al. 2012 and
revised per Ireland et al. 2021 PMC8644841), and Jung et al. (2012) Table S1.
NEVER reads ``pancake coll`` or ``pancake multigenome`` outputs.

Outputs written under ``benchmarks/rosaceae_jung2012/inputs/``:
- ``independent_rbh_markers.tsv``: collinear 1:1 Ppe-Fve RBH markers (with
  optional Vvi outgroup and up to 2 Mdo WGD homeolog slots), chained purely by
  extant physical synteny without filtering by ancestral labels.
- ``independent_rbh_genes.tsv``: literal-text gene membership per marker for
  pipeline-agnostic evaluation.
- ``wgd_dcs_pairs_curated.tsv``: 565 cleaned canonical Pyreae WGD homeolog OR
  pairs from Table S1 (exact MalDomGD1.0 coordinates, excluding 170 gamma
  paralog / misassembly noise pairs).
- ``paper_targets.json``: preserves Jung et al. (2012) reported values while
  recording explicit reference audit status and literature citations.
"""

from __future__ import annotations

import csv
import json
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
BENCH = Path(__file__).resolve().parents[1]
CACHE = REPO / "data/_cache/rosaceae_jung2012"
INPUTS = BENCH / "inputs"

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

CANONICAL_MALUS_WGD_PAIRS: frozenset[tuple[str, str]] = frozenset(
    {
        ("1", "7"),
        ("2", "7"),
        ("2", "15"),
        ("3", "11"),
        ("4", "12"),
        ("5", "10"),
        ("6", "14"),
        ("8", "15"),
        ("9", "17"),
        ("12", "14"),
        ("13", "16"),
    }
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, fields: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def load_beds() -> tuple[dict[str, dict[str, dict]], dict[tuple[str, str], str]]:
    amap = {
        (str(r["label"]), str(r["refseq_accession"])): str(r["chr_name"])
        for r in read_tsv(INPUTS / "assembly_chromosome_map.tsv")
    }
    beds: dict[str, dict[str, dict]] = {}
    for sp in ("Fve", "Ppe", "Mdo", "Vvi"):
        by_gene: dict[str, dict] = {}
        for row in read_tsv(CACHE / "beds" / f"{sp}.bed"):
            acc = str(row["chr"])
            by_gene[str(row["gene_id"])] = {
                "chr_acc": acc,
                "chr_name": amap.get((sp, acc), acc),
                "start": int(row["start"]),
                "end": int(row["end"]),
                "strand": str(row["strand"]),
                "order": int(row["order"]),
            }
        beds[sp] = by_gene
    return beds, amap


def load_ark9_intervals() -> dict[str, list[dict]]:
    by_chr: dict[str, list[dict]] = defaultdict(list)
    for row in read_tsv(INPUTS / "ark9_reference_intervals.tsv"):
        by_chr[str(row["ppe_chr"])].append(
            {
                "order_start": int(row["order_start"]),
                "order_end": int(row["order_end"]),
                "ark9_curated": str(row["ark9_curated"]),
                "jung2012_fig4_raw": str(row["jung2012_fig4_raw"]),
            }
        )
    return by_chr


def lookup_ark9(intervals: dict[str, list[dict]], ppe_chr_name: str, order: int) -> tuple[str, str]:
    for iv in intervals.get(ppe_chr_name, ()):
        if iv["order_start"] <= order <= iv["order_end"]:
            return iv["ark9_curated"], iv["jung2012_fig4_raw"]
    return "unknown", "unknown"


def find_blast(sp1: str, sp2: str) -> tuple[Path, bool]:
    p1 = CACHE / "blast" / f"{sp1}__{sp2}.tsv"
    if p1.is_file():
        return p1, False
    p2 = CACHE / "blast" / f"{sp2}__{sp1}.tsv"
    if p2.is_file():
        return p2, True
    raise FileNotFoundError(f"missing BLAST file for {sp1} x {sp2}")


def compute_rbh(
    sp1: str,
    sp2: str,
    valid1: set[str],
    valid2: set[str],
    max_evalue: float = 1e-10,
) -> dict[str, str]:
    path, swapped = find_blast(sp1, sp2)
    best1: dict[str, tuple[float, str]] = {}
    best2: dict[str, tuple[float, str]] = {}
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            g1, g2 = (p[1], p[0]) if swapped else (p[0], p[1])
            if g1 not in valid1 or g2 not in valid2:
                continue
            if float(p[10]) > max_evalue:
                continue
            bs = float(p[11])
            prev1 = best1.get(g1)
            if prev1 is None or bs > prev1[0] or (bs == prev1[0] and g2 < prev1[1]):
                best1[g1] = (bs, g2)
            prev2 = best2.get(g2)
            if prev2 is None or bs > prev2[0] or (bs == prev2[0] and g1 < prev2[1]):
                best2[g2] = (bs, g1)
    return {
        g1: g2
        for g1, (_, g2) in best1.items()
        if g2 in best2 and best2[g2][1] == g1
    }


def compute_mdo_to_diploid_best(
    mdo_genes: set[str],
    dip_sp: str,
    dip_genes: set[str],
    max_evalue: float = 1e-10,
) -> dict[str, tuple[float, str]]:
    """Map each Mdo gene to its single best hit (bitscore, dip_gene) in dip_sp."""
    path, swapped = find_blast("Mdo", dip_sp)
    best: dict[str, tuple[float, str]] = {}
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            gm, gd = (p[1], p[0]) if swapped else (p[0], p[1])
            if gm not in mdo_genes or gd not in dip_genes:
                continue
            if float(p[10]) > max_evalue:
                continue
            bs = float(p[11])
            prev = best.get(gm)
            if prev is None or bs > prev[0] or (bs == prev[0] and gd < prev[1]):
                best[gm] = (bs, gd)
    return best


def infer_chain_ori(orders: list[int]) -> str:
    if len(orders) < 2:
        return "unknown"
    inc = sum(1 for a, b in zip(orders, orders[1:]) if b > a)
    dec = sum(1 for a, b in zip(orders, orders[1:]) if b < a)
    if inc == dec:
        return "unknown"
    return "+" if inc > dec else "-"


def summarize_slot(
    gene_ids: list[str],
    bed: dict[str, dict],
    min_genes: int = 3,
    min_chr_purity: float = 0.70,
    max_span_genes: int = 400,
) -> tuple[str, str, int, int, str, int]:
    """Return (chr_acc, chr_name, median_order, span_end, ori, n_genes) or unknown."""
    valid = [g for g in gene_ids if g in bed]
    if len(valid) < min_genes:
        return "unknown", "unknown", 0, 0, "unknown", 0
    chr_counts = Counter(bed[g]["chr_acc"] for g in valid)
    dom_acc, dom_n = sorted(chr_counts.items(), key=lambda kv: (-kv[1], kv[0]))[0]
    if dom_n < min_genes or dom_n / len(valid) < min_chr_purity:
        return "unknown", "unknown", 0, 0, "unknown", 0
    in_chr = [bed[g] for g in valid if bed[g]["chr_acc"] == dom_acc]
    orders = [m["order"] for m in in_chr]
    if max(orders) - min(orders) > max_span_genes:
        # Trim outliers by keeping tight median window
        med = statistics.median(orders)
        tight = [m for m in in_chr if abs(m["order"] - med) <= max_span_genes // 2]
        if len(tight) < min_genes:
            return "unknown", "unknown", 0, 0, "unknown", 0
        in_chr = tight
        orders = [m["order"] for m in in_chr]
    ori = infer_chain_ori(orders)
    return (
        dom_acc,
        in_chr[0]["chr_name"],
        int(round(statistics.median(orders))),
        max(orders),
        ori,
        len(in_chr),
    )


def build_rbh_markers(
    beds: dict[str, dict[str, dict]],
    ark9_intervals: dict[str, list[dict]],
) -> tuple[list[dict], list[dict], dict]:
    rbh_fp = compute_rbh("Fve", "Ppe", set(beds["Fve"]), set(beds["Ppe"]))
    rbh_fv = compute_rbh("Fve", "Vvi", set(beds["Fve"]), set(beds["Vvi"]))
    rbh_pv = compute_rbh("Ppe", "Vvi", set(beds["Ppe"]), set(beds["Vvi"]))
    mdo_to_ppe = compute_mdo_to_diploid_best(set(beds["Mdo"]), "Ppe", set(beds["Ppe"]))
    mdo_to_fve = compute_mdo_to_diploid_best(set(beds["Mdo"]), "Fve", set(beds["Fve"]))

    # Attach consistent Mdo orthologs per (Fve, Ppe) 1:1 RBH pair:
    # Mdo gene whose best Ppe hit is p AND best Fve hit is f, deduplicated per Mdo chr.
    fp_to_mdos: dict[str, list[tuple[float, str, str]]] = defaultdict(list)
    for gm, (bs_p, gp) in mdo_to_ppe.items():
        mf = mdo_to_fve.get(gm)
        if mf is None:
            continue
        bs_f, gf = mf
        if rbh_fp.get(gf) == gp:
            fp_to_mdos[gf].append((bs_p + bs_f, gm, beds["Mdo"][gm]["chr_acc"]))

    by_ppe_chr: dict[str, list[dict]] = defaultdict(list)
    n_3way_vvi = 0
    n_with_mdo = 0
    n_with_2mdo = 0
    for gf, gp in sorted(rbh_fp.items()):
        pm = beds["Ppe"][gp]
        fm = beds["Fve"][gf]
        gv = rbh_fv.get(gf, "unknown")
        if gv != "unknown" and rbh_pv.get(gp) != gv:
            gv = "unknown"
        if gv != "unknown":
            n_3way_vvi += 1
        # Keep top hit per distinct Mdo chromosome, up to 2 WGD copies
        per_chr: dict[str, tuple[float, str]] = {}
        for score, gm, mchr in fp_to_mdos.get(gf, ()):
            prev = per_chr.get(mchr)
            if prev is None or score > prev[0] or (score == prev[0] and gm < prev[1]):
                per_chr[mchr] = (score, gm)
        top_mdos = sorted(per_chr.values(), key=lambda x: (-x[0], x[1]))
        m1 = top_mdos[0][1] if len(top_mdos) >= 1 else "unknown"
        m2 = (
            top_mdos[1][1]
            if len(top_mdos) >= 2 and top_mdos[1][0] >= 0.50 * top_mdos[0][0]
            else "unknown"
        )
        if m1 != "unknown":
            n_with_mdo += 1
        if m2 != "unknown":
            n_with_2mdo += 1
        ark9, jung_raw = lookup_ark9(ark9_intervals, pm["chr_name"], pm["order"])
        by_ppe_chr[pm["chr_acc"]].append(
            {
                "ppe_g": gp,
                "ppe_chr": pm["chr_acc"],
                "ppe_chr_name": pm["chr_name"],
                "ppe_order": pm["order"],
                "fve_g": gf,
                "fve_chr": fm["chr_acc"],
                "fve_chr_name": fm["chr_name"],
                "fve_order": fm["order"],
                "vvi_g": gv,
                "mdo1_g": m1,
                "mdo2_g": m2,
                "ark9_curated": ark9,
                "jung2012_fig4_raw": jung_raw,
            }
        )

    # Purely physical collinear chaining on Ppe + Fve (ZERO ancestral-label filtering!)
    markers: list[dict] = []
    gene_rows: list[dict] = []
    marker_idx = 0
    for ppe_chr in sorted(by_ppe_chr):
        items = sorted(by_ppe_chr[ppe_chr], key=lambda r: r["ppe_order"])
        chains: list[list[dict]] = []
        cur: list[dict] = []
        fve_dir: int | None = None
        for it in items:
            if not cur:
                cur = [it]
                fve_dir = None
                continue
            prev = cur[-1]
            dp = it["ppe_order"] - prev["ppe_order"]
            same_fchr = it["fve_chr"] == prev["fve_chr"]
            df = it["fve_order"] - prev["fve_order"] if same_fchr else 0
            cur_dir = 1 if df > 0 else (-1 if df < 0 else 0)
            ok = (
                same_fchr
                and 0 < dp <= 30
                and 0 < abs(df) <= 60
                and (fve_dir is None or cur_dir == fve_dir)
            )
            if ok:
                cur.append(it)
                if fve_dir is None and cur_dir != 0:
                    fve_dir = cur_dir
            else:
                chains.append(cur)
                cur = [it]
                fve_dir = None
        if cur:
            chains.append(cur)

        for chain in chains:
            if len(chain) < 5:
                continue
            marker_idx += 1
            mid = f"RM{marker_idx:04d}"
            p_orders = [x["ppe_order"] for x in chain]
            f_orders = [x["fve_order"] for x in chain]
            f_ori = infer_chain_ori(f_orders)
            if f_ori not in {"+", "-"}:
                continue

            # Assign Vvi outgroup slot if collinearly supported
            v_genes = [x["vvi_g"] for x in chain if x["vvi_g"] != "unknown"]
            v_acc, v_name, v_ord, _, v_ori, v_n = summarize_slot(v_genes, beds["Vvi"])

            # Assign up to 2 distinct Mdo WGD copy slots by clustering all Mdo hits in chain by Mdo chr
            mdo_by_chr: dict[str, list[str]] = defaultdict(list)
            for x in chain:
                for col in ("mdo1_g", "mdo2_g"):
                    g = x[col]
                    if g != "unknown":
                        mdo_by_chr[beds["Mdo"][g]["chr_acc"]].append(g)
            mdo_slots = []
            for macc, glist in sorted(mdo_by_chr.items(), key=lambda kv: (-len(kv[1]), kv[0])):
                res = summarize_slot(glist, beds["Mdo"], min_genes=3, min_chr_purity=0.99)
                if res[0] != "unknown" and res[4] in {"+", "-"}:
                    mdo_slots.append((res, glist))
            m1_res = mdo_slots[0][0] if len(mdo_slots) >= 1 else ("unknown", "unknown", 0, 0, "unknown", 0)
            m2_res = mdo_slots[1][0] if len(mdo_slots) >= 2 else ("unknown", "unknown", 0, 0, "unknown", 0)

            # Modal ARK9 & Jung2012 labels (explicit 'unknown' if boundary/unassigned majority)
            ark9_cnt = Counter(x["ark9_curated"] for x in chain)
            ark9_top, ark9_n = sorted(ark9_cnt.items(), key=lambda kv: (-kv[1], kv[0]))[0]
            ark9_lbl = ark9_top if (ark9_top != "unknown" and ark9_n / len(chain) >= 0.80) else "unknown"

            jung_cnt = Counter(x["jung2012_fig4_raw"] for x in chain)
            jung_top, jung_n = sorted(jung_cnt.items(), key=lambda kv: (-kv[1], kv[0]))[0]
            jung_lbl = jung_top if (jung_top != "unknown" and jung_n / len(chain) >= 0.80) else "unknown"

            markers.append(
                {
                    "marker_id": mid,
                    "n_genes": len(chain),
                    "ark9_curated": ark9_lbl,
                    "jung2012_fig4_raw": jung_lbl,
                    "Ppe_chr": chain[0]["ppe_chr"],
                    "Ppe_chr_name": chain[0]["ppe_chr_name"],
                    "Ppe_order": int(round(statistics.median(p_orders))),
                    "Ppe_order_min": min(p_orders),
                    "Ppe_order_max": max(p_orders),
                    "Ppe_ori": "+",
                    "Fve_chr": chain[0]["fve_chr"],
                    "Fve_chr_name": chain[0]["fve_chr_name"],
                    "Fve_order": int(round(statistics.median(f_orders))),
                    "Fve_ori": f_ori,
                    "Vvi_chr": v_acc,
                    "Vvi_chr_name": v_name,
                    "Vvi_order": v_ord,
                    "Vvi_ori": v_ori,
                    "Vvi_n": v_n,
                    "Mdo1_chr": m1_res[0],
                    "Mdo1_chr_name": m1_res[1],
                    "Mdo1_order": m1_res[2],
                    "Mdo1_ori": m1_res[4],
                    "Mdo1_n": m1_res[5],
                    "Mdo2_chr": m2_res[0],
                    "Mdo2_chr_name": m2_res[1],
                    "Mdo2_order": m2_res[2],
                    "Mdo2_ori": m2_res[4],
                    "Mdo2_n": m2_res[5],
                }
            )
            for idx_in_m, x in enumerate(chain, start=1):
                gene_rows.append(
                    {
                        "marker_id": mid,
                        "gene_rank": idx_in_m,
                        "ark9_curated": ark9_lbl,
                        "jung2012_fig4_raw": jung_lbl,
                        "Ppe_gene": x["ppe_g"],
                        "Ppe_chr": x["ppe_chr"],
                        "Ppe_order": x["ppe_order"],
                        "Fve_gene": x["fve_g"],
                        "Fve_chr": x["fve_chr"],
                        "Fve_order": x["fve_order"],
                        "Vvi_gene": x["vvi_g"],
                        "Mdo1_gene": x["mdo1_g"],
                        "Mdo2_gene": x["mdo2_g"],
                    }
                )

    stats = {
        "n_rbh_fve_ppe": len(rbh_fp),
        "n_rbh_3way_fpv": n_3way_vvi,
        "n_rbh_fp_with_mdo": n_with_mdo,
        "n_rbh_fp_with_2mdo_diffchr": n_with_2mdo,
        "n_markers": len(markers),
        "n_marker_genes": len(gene_rows),
        "n_markers_with_vvi": sum(1 for m in markers if m["Vvi_chr"] != "unknown"),
        "n_markers_with_mdo1": sum(1 for m in markers if m["Mdo1_chr"] != "unknown"),
        "n_markers_with_mdo2": sum(1 for m in markers if m["Mdo2_chr"] != "unknown"),
        "n_markers_ark9_labeled": sum(1 for m in markers if m["ark9_curated"] != "unknown"),
    }
    return markers, gene_rows, stats


def build_curated_wgd_dcs_pairs(beds: dict[str, dict[str, dict]], amap: dict[tuple[str, str], str]) -> tuple[list[dict], dict]:
    """Extract canonical Pyreae WGD homeolog OR pairs from Table S1 on exact MalDomGD1.0 coordinates."""
    rev_mdo = {name: acc for (sp, acc), name in amap.items() if sp == "Mdo"}
    s1 = read_tsv(INPUTS / "paper_table_s1.tsv")

    # Index Mdo BED genes per chromosome for coordinate -> literal gene_id mapping
    mdo_by_chr: dict[str, list[tuple[int, int, str, int]]] = defaultdict(list)
    for gid, m in beds["Mdo"].items():
        mdo_by_chr[m["chr_acc"]].append((m["start"], m["end"], gid, m["order"]))
    for acc in mdo_by_chr:
        mdo_by_chr[acc].sort()

    def overlapping_mdo_genes(mdo_chr_num: str, start: int, stop: int) -> list[str]:
        acc = rev_mdo.get(mdo_chr_num)
        if not acc:
            return []
        hits = []
        for gs, ge, gid, _ in mdo_by_chr[acc]:
            if gs > stop:
                break
            if ge >= start:
                hits.append(gid)
        return hits

    by_pc: dict[str, list[tuple[int, int, dict]]] = defaultdict(list)
    for r in s1:
        by_pc[str(r["pc"])].append((int(r["pc_start"]), int(r["pc_stop"]), r))

    canon_rows: list[dict] = []
    n_non_canon = 0
    pair_idx = 0
    for pc in sorted(by_pc):
        lst = sorted(by_pc[pc], key=lambda x: (x[0], x[1], int(x[2]["or_id"])))
        active: list[tuple[int, int, dict]] = []
        for s, e, r in lst:
            active = [(as_, ae, ar) for as_, ae, ar in active if ae > s]
            for as_, ae, ar in active:
                ov = min(e, ae) - max(s, as_)
                minlen = min(e - s, ae - as_)
                if ov / max(1, minlen) >= 0.5 and ar["fc"] == r["fc"] and ar["malus"] != r["malus"]:
                    pair = tuple(sorted((str(ar["malus"]), str(r["malus"])), key=int))
                    if pair in CANONICAL_MALUS_WGD_PAIRS:
                        pair_idx += 1
                        g1 = overlapping_mdo_genes(ar["malus"], int(ar["malus_start"]), int(ar["malus_stop"]))
                        g2 = overlapping_mdo_genes(r["malus"], int(r["malus_start"]), int(r["malus_stop"]))
                        canon_rows.append(
                            {
                                "pair_id": f"WGD{pair_idx:04d}",
                                "or_id_1": ar["or_id"],
                                "or_id_2": r["or_id"],
                                "pc": ar["pc"],
                                "fc": ar["fc"],
                                "mdo_chr_1": ar["malus"],
                                "mdo_acc_1": rev_mdo.get(ar["malus"], "unknown"),
                                "mdo_start_1": ar["malus_start"],
                                "mdo_stop_1": ar["malus_stop"],
                                "mdo_genes_1": ",".join(g1) if g1 else "unknown",
                                "mdo_chr_2": r["malus"],
                                "mdo_acc_2": rev_mdo.get(r["malus"], "unknown"),
                                "mdo_start_2": r["malus_start"],
                                "mdo_stop_2": r["malus_stop"],
                                "mdo_genes_2": ",".join(g2) if g2 else "unknown",
                                "homoeolog_pair": f"{pair[0]}-{pair[1]}",
                            }
                        )
                    else:
                        n_non_canon += 1
            active.append((s, e, r))

    stats = {
        "n_canonical_wgd_pairs": len(canon_rows),
        "n_excluded_non_canonical_pairs": n_non_canon,
        "n_pairs_both_with_mdo_genes": sum(
            1 for r in canon_rows if r["mdo_genes_1"] != "unknown" and r["mdo_genes_2"] != "unknown"
        ),
    }
    return canon_rows, stats


def update_paper_targets(rbh_stats: dict, wgd_stats: dict) -> None:
    path = INPUTS / "paper_targets.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    data["reference_audit"] = {
        "status": "audited_and_revised",
        "adopted_from": "Jung et al. 2012 BMC Genomics 13:129 (PMC3368713)",
        "n_ancestral_chromosomes_status": "verified_with_structural_revision",
        "ark9_revision_note": (
            "Adopted from Jung et al. 2012 (n=9) with two structural corrections supported by "
            "Gillenia trifoliata x=9 assembly (Ireland et al. 2021, Horticulture Research 8:233, PMC8644841) "
            "and internal contradiction in Jung Fig. 4: (1) merge Jung A6 (6c) and A8 (7a+7b) into ARK6 "
            "(= Gillenia Chr05 = Malus 4/12/14); (2) separate Jung A1[1c] (ARK2 = Pp01 lower = Malus 8/15) "
            "from A1[8,a,8b] (ARK9 = Pp08 = Malus 5/10+3/11)."
        ),
        "n_cars_49_status": "ambiguous_diagnostic_only",
        "table4_breaks_status": "refuted_assembly_artifact_diagnostic_only",
        "table4_refutation_citations": [
            "Edger et al. 2018 GigaScience 7:gix124 (F. vesca v4.0)",
            "Darwish et al. 2015 BMC Genomics 16:29 (F. vesca v2.0)",
            "Daccord et al. 2017 Nature Genetics 49:1099-1106 (Malus GDDH13)",
        ],
        "table_s1_fve_coord_status": "mismatch_beta_FvH4_vs_RefSeq_FraVesHawaii_1_0",
        "table_s1_mdo_coord_status": "verified_exact_MalDomGD1_0",
        "reported_events_malus_status": "internal_arithmetic_contradiction_fig4_10chr_pre_wgd",
        "independent_reference_summary": {
            "rbh_markers": rbh_stats,
            "curated_wgd_dcs": wgd_stats,
        },
    }
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def main() -> int:
    beds, amap = load_beds()
    ark9_intervals = load_ark9_intervals()
    markers, gene_rows, rbh_stats = build_rbh_markers(beds, ark9_intervals)
    write_tsv(
        INPUTS / "independent_rbh_markers.tsv",
        list(markers[0].keys()),
        markers,
    )
    write_tsv(
        INPUTS / "independent_rbh_genes.tsv",
        list(gene_rows[0].keys()),
        gene_rows,
    )
    wgd_rows, wgd_stats = build_curated_wgd_dcs_pairs(beds, amap)
    write_tsv(
        INPUTS / "wgd_dcs_pairs_curated.tsv",
        list(wgd_rows[0].keys()),
        wgd_rows,
    )
    update_paper_targets(rbh_stats, wgd_stats)
    print(json.dumps({"rbh": rbh_stats, "wgd_dcs": wgd_stats}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
