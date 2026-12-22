#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Build independent, zero-leakage conserved grass synteny markers directly
from raw pairwise BLAST hits and prepared BED files.

Marker chaining NEVER filters by Murat et al. (2010) chromosome correspondences
or maize chromosome allowlists, and NEVER reads pancake coll or multigenome
outputs. Post-hoc protochromosome labels (AGK12 A1..A12, Panicoideae n=10, and
explicit ``unknown_bgc_a11_a12`` for the 3 Mb subtelomeric BGC swap zone) are
attached strictly after independent collinear chaining.
"""

from __future__ import annotations

import csv
import json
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
CACHE = Path(os.environ.get("GRASS_CACHE", str(_resolve_data_root() / "grass_murat2010"))).expanduser()
INPUTS = BENCH / "inputs"

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
for _sp in sorted((REPO / ".venv" / "lib").glob("python*/site-packages")):
    if str(_sp) not in sys.path:
        sys.path.insert(0, str(_sp))

from pancake.coll.io import read_bed  # noqa: E402

BGC_A11_A12_TUPLES = {
    ("Os11", "Bd04", "Sb08"),
    ("Os12", "Bd04", "Sb05"),
}


def load_bed_meta(sp: str) -> dict[str, dict]:
    df = read_bed(CACHE / "beds" / f"{sp}.bed")
    meta: dict[str, dict] = {}
    for r in df.itertuples(index=False):
        meta[str(r.gene_id)] = {
            "chr": str(r.chr),
            "start": int(r.start),
            "end": int(r.end),
            "strand": str(r.strand),
            "order": int(r.order),
        }
    return meta


def find_blast_file(sp1: str, sp2: str) -> tuple[Path, bool]:
    p1 = CACHE / "blast" / f"{sp1}__{sp2}.tsv"
    if p1.is_file():
        return p1, False
    p2 = CACHE / "blast" / f"{sp2}__{sp1}.tsv"
    if p2.is_file():
        return p2, True
    raise FileNotFoundError(f"Missing raw BLAST file for {sp1} x {sp2}")


def compute_rbh(sp1: str, sp2: str, max_evalue: float = 1e-10) -> dict[str, str]:
    """Strict 1:1 reciprocal best BLAST hit map sp1_gene -> sp2_gene."""
    path, swapped = find_blast_file(sp1, sp2)
    best1: dict[str, tuple[float, str]] = {}
    best2: dict[str, tuple[float, str]] = {}
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            ev = float(p[10])
            if ev > max_evalue:
                continue
            score = float(p[11])
            g1, g2 = (p[1], p[0]) if swapped else (p[0], p[1])
            prev1 = best1.get(g1)
            if prev1 is None or score > prev1[0]:
                best1[g1] = (score, g2)
            prev2 = best2.get(g2)
            if prev2 is None or score > prev2[0]:
                best2[g2] = (score, g1)
    rbh: dict[str, str] = {}
    for g1, (_, g2) in best1.items():
        if g2 in best2 and best2[g2][1] == g1:
            rbh[g1] = g2
    return rbh


def compute_top_hits_per_chr(
    sp_query: str,
    sp_target: str,
    target_meta: dict[str, dict],
    max_evalue: float = 1e-10,
) -> dict[str, list[tuple[float, str, str]]]:
    """For each sp_query gene, return top sp_target hit per distinct target chromosome."""
    path, swapped = find_blast_file(sp_query, sp_target)
    best_by_q_chr: dict[tuple[str, str], tuple[float, str]] = {}
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            ev = float(p[10])
            if ev > max_evalue:
                continue
            score = float(p[11])
            gq, gt = (p[1], p[0]) if swapped else (p[0], p[1])
            tm = target_meta.get(gt)
            if tm is None:
                continue
            tchr = tm["chr"]
            prev = best_by_q_chr.get((gq, tchr))
            if prev is None or score > prev[0]:
                best_by_q_chr[(gq, tchr)] = (score, gt)
    out: dict[str, list[tuple[float, str, str]]] = defaultdict(list)
    for (gq, tchr), (score, gt) in best_by_q_chr.items():
        out[gq].append((score, gt, tchr))
    for gq in out:
        out[gq].sort(key=lambda x: (-x[0], x[2], x[1]))
    return out


def _infer_chain_ori(orders: list[int]) -> str:
    if len(orders) < 2:
        return "+"
    inc = sum(1 for a, b in zip(orders, orders[1:]) if b > a)
    dec = sum(1 for a, b in zip(orders, orders[1:]) if b < a)
    return "+" if inc >= dec else "-"


def main() -> int:
    ref = json.loads((INPUTS / "paper_murat2010_reference.json").read_text(encoding="utf-8"))
    agk_orth = ref["agk12_orthology"]

    # Post-hoc annotation lookup only (never used for filtering!)
    tuple_to_agk: dict[tuple[str, str, str], str] = {}
    agk_to_zm_chrs: dict[str, set[str]] = {}
    for agk, rec in agk_orth.items():
        tuple_to_agk[(rec["Os"][0], rec["Bd"][0], rec["Sb"][0])] = agk
        agk_to_zm_chrs[agk] = set(rec["Zm"])

    pan_map = {
        a: ("A3_A10" if a in ("A3", "A10") else ("A7_A9" if a in ("A7", "A9") else a))
        for a in agk_orth
    }

    beds = {
        sp: load_bed_meta(sp)
        for sp in (
            "Oryza_sativa",
            "Brachypodium_distachyon",
            "Sorghum_bicolor",
            "Zea_mays",
            "Ananas_comosus",
        )
    }

    rbh_os_bd = compute_rbh("Oryza_sativa", "Brachypodium_distachyon")
    rbh_os_sb = compute_rbh("Oryza_sativa", "Sorghum_bicolor")
    rbh_bd_sb = compute_rbh("Brachypodium_distachyon", "Sorghum_bicolor")
    rbh_os_ac = compute_rbh("Oryza_sativa", "Ananas_comosus")
    sb_zm_hits = compute_top_hits_per_chr("Sorghum_bicolor", "Zea_mays", beds["Zea_mays"])

    # Unfiltered 3-way diploid orthology triplets grouped by literal (Os_chr, Bd_chr, Sb_chr)
    triplets_by_tuple: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
    n_3way_all = 0
    n_3way_agk_consistent = 0
    for os_g, bd_g in rbh_os_bd.items():
        sb_g = rbh_os_sb.get(os_g)
        if not sb_g or rbh_bd_sb.get(bd_g) != sb_g:
            continue
        if (
            os_g not in beds["Oryza_sativa"]
            or bd_g not in beds["Brachypodium_distachyon"]
            or sb_g not in beds["Sorghum_bicolor"]
        ):
            continue
        n_3way_all += 1
        os_m = beds["Oryza_sativa"][os_g]
        bd_m = beds["Brachypodium_distachyon"][bd_g]
        sb_m = beds["Sorghum_bicolor"][sb_g]
        tup = (os_m["chr"], bd_m["chr"], sb_m["chr"])
        if tup in tuple_to_agk:
            n_3way_agk_consistent += 1

        # Unfiltered top-2 maize homoeolog hits on distinct maize chromosomes
        # (never restricted to Murat/Schnable chromosome allowlists)
        zm_cands = sb_zm_hits.get(sb_g, [])
        zm1_g = zm_cands[0][1] if len(zm_cands) >= 1 else "NA"
        zm2_g = "NA"
        if len(zm_cands) >= 2 and zm_cands[1][0] >= 0.55 * zm_cands[0][0]:
            zm2_g = zm_cands[1][1]

        ac_g = rbh_os_ac.get(os_g, "NA")
        if ac_g != "NA" and ac_g not in beds["Ananas_comosus"]:
            ac_g = "NA"

        triplets_by_tuple[tup].append(
            {
                "os_g": os_g,
                "os_chr": os_m["chr"],
                "os_order": os_m["order"],
                "os_start": os_m["start"],
                "os_end": os_m["end"],
                "bd_g": bd_g,
                "bd_chr": bd_m["chr"],
                "bd_order": bd_m["order"],
                "bd_start": bd_m["start"],
                "bd_end": bd_m["end"],
                "sb_g": sb_g,
                "sb_chr": sb_m["chr"],
                "sb_order": sb_m["order"],
                "sb_start": sb_m["start"],
                "sb_end": sb_m["end"],
                "zm1_g": zm1_g,
                "zm2_g": zm2_g,
                "ac_g": ac_g,
            }
        )

    # Chain consecutive triplets per chromosome tuple into collinear 3-subfamily markers.
    # Break whenever gap > 25 genes in Os or > 60 genes in Bd/Sb or direction flips.
    raw_chains: list[tuple[tuple[str, str, str], list[dict]]] = []
    for tup in sorted(triplets_by_tuple):
        items = sorted(triplets_by_tuple[tup], key=lambda r: r["os_order"])
        cur: list[dict] = []
        bd_dir: int | None = None
        sb_dir: int | None = None
        for it in items:
            if not cur:
                cur = [it]
                bd_dir = None
                sb_dir = None
                continue
            prev = cur[-1]
            dos = it["os_order"] - prev["os_order"]
            dbd = it["bd_order"] - prev["bd_order"]
            dsb = it["sb_order"] - prev["sb_order"]
            cur_bd_dir = 1 if dbd > 0 else (-1 if dbd < 0 else 0)
            cur_sb_dir = 1 if dsb > 0 else (-1 if dsb < 0 else 0)
            ok = (
                dos <= 25
                and 0 < abs(dbd) <= 60
                and 0 < abs(dsb) <= 60
                and (bd_dir is None or cur_bd_dir == bd_dir)
                and (sb_dir is None or cur_sb_dir == sb_dir)
            )
            if ok:
                cur.append(it)
                if bd_dir is None and cur_bd_dir != 0:
                    bd_dir = cur_bd_dir
                if sb_dir is None and cur_sb_dir != 0:
                    sb_dir = cur_sb_dir
            else:
                if len(cur) >= 5:
                    raw_chains.append((tup, cur))
                cur = [it]
                bd_dir = None
                sb_dir = None
        if len(cur) >= 5:
            raw_chains.append((tup, cur))

    # Deterministic order: Os_chr, Os_order, Bd_chr, Sb_chr
    raw_chains.sort(key=lambda x: (x[0][0], x[1][0]["os_order"], x[0][1], x[0][2]))

    markers = []
    gene_rows = []
    zm_revised_matches = 0
    zm_slots_total = 0

    for marker_idx, (tup, ch) in enumerate(raw_chains, start=1):
        mid = f"GM{marker_idx:04d}"
        if tup in tuple_to_agk:
            agk = tuple_to_agk[tup]
            pan = pan_map[agk]
        elif tup in BGC_A11_A12_TUPLES:
            agk = "unknown_bgc_a11_a12"
            pan = "unknown_bgc_a11_a12"
        else:
            agk = "unknown"
            pan = "unknown"

        bd_ori = _infer_chain_ori([r["bd_order"] for r in ch])
        sb_ori = _infer_chain_ori([r["sb_order"] for r in ch])

        # Summarize unfiltered maize homoeolog slots (up to 2 distinct chromosomes with
        # compact collinear support: >=max(3, 35% of marker genes) and span <= max(250, 12*n))
        zm_by_chr: dict[str, list[tuple[int, int, int, str]]] = defaultdict(list)
        for idx_in_m, r in enumerate(ch):
            for zslot in ("zm1_g", "zm2_g"):
                zg = r[zslot]
                if zg != "NA" and zg in beds["Zea_mays"]:
                    zm = beds["Zea_mays"][zg]
                    zm_by_chr[zm["chr"]].append((idx_in_m, zm["order"], zm["start"], zg))
        zm_chr_ranked = sorted(zm_by_chr.items(), key=lambda kv: (-len(kv[1]), kv[0]))
        zm_slots = []
        zm_slot_gene_map: dict[tuple[int, str], str] = {}
        for zchr, zitems in zm_chr_ranked:
            if len(zm_slots) >= 2:
                break
            if len(zitems) >= max(3, int(0.35 * len(ch))):
                zorders = [x[1] for x in zitems]
                zstarts = [x[2] for x in zitems]
                if max(zorders) - min(zorders) <= max(250, 12 * len(ch)):
                    zitems_sorted = sorted(zitems, key=lambda x: x[0])
                    zori = _infer_chain_ori([x[1] for x in zitems_sorted])
                    zmed_ord = int(round(statistics.median(zorders)))
                    slot_idx = len(zm_slots)
                    zm_slots.append((zchr, min(zstarts), max(zstarts), zmed_ord, zori, len(zitems)))
                    for idx_in_m, _zo, _zs, zg in zitems:
                        zm_slot_gene_map[(idx_in_m, f"Zm{slot_idx + 1}")] = zg
                    if agk in agk_to_zm_chrs:
                        zm_slots_total += 1
                        if zchr in agk_to_zm_chrs[agk]:
                            zm_revised_matches += 1
        while len(zm_slots) < 2:
            zm_slots.append(("NA", 0, 0, 0, "NA", 0))

        # Summarize Ananas comosus outgroup placement if >=3 genes on a single Ac chr in compact window
        ac_by_chr: dict[str, list[tuple[int, int, int, str]]] = defaultdict(list)
        for idx_in_m, r in enumerate(ch):
            ag = r["ac_g"]
            if ag != "NA" and ag in beds["Ananas_comosus"]:
                am = beds["Ananas_comosus"][ag]
                ac_by_chr[am["chr"]].append((idx_in_m, am["order"], am["start"], ag))
        ac_slot = ("NA", 0, 0, 0, "NA", 0)
        if ac_by_chr:
            achr, aitems = max(ac_by_chr.items(), key=lambda kv: (len(kv[1]), kv[0]))
            if len(aitems) >= 3:
                aorders = [x[1] for x in aitems]
                astarts = [x[2] for x in aitems]
                if max(aorders) - min(aorders) <= max(250, 15 * len(ch)):
                    aitems_sorted = sorted(aitems, key=lambda x: x[0])
                    aori = _infer_chain_ori([x[1] for x in aitems_sorted])
                    amed_ord = int(round(statistics.median(aorders)))
                    ac_slot = (achr, min(astarts), max(astarts), amed_ord, aori, len(aitems))

        markers.append(
            {
                "marker_id": mid,
                "marker_index": marker_idx,
                "agk12_chr": agk,
                "panicoideae_chr": pan,
                "n_genes": len(ch),
                "Os_chr": ch[0]["os_chr"],
                "Os_start": min(r["os_start"] for r in ch),
                "Os_end": max(r["os_end"] for r in ch),
                "Os_order": int(round(statistics.median(r["os_order"] for r in ch))),
                "Os_ori": "+",
                "Bd_chr": ch[0]["bd_chr"],
                "Bd_start": min(r["bd_start"] for r in ch),
                "Bd_end": max(r["bd_end"] for r in ch),
                "Bd_order": int(round(statistics.median(r["bd_order"] for r in ch))),
                "Bd_ori": bd_ori,
                "Sb_chr": ch[0]["sb_chr"],
                "Sb_start": min(r["sb_start"] for r in ch),
                "Sb_end": max(r["sb_end"] for r in ch),
                "Sb_order": int(round(statistics.median(r["sb_order"] for r in ch))),
                "Sb_ori": sb_ori,
                "Zm1_chr": zm_slots[0][0],
                "Zm1_start": zm_slots[0][1],
                "Zm1_end": zm_slots[0][2],
                "Zm1_order": zm_slots[0][3],
                "Zm1_ori": zm_slots[0][4],
                "Zm1_n_genes": zm_slots[0][5],
                "Zm2_chr": zm_slots[1][0],
                "Zm2_start": zm_slots[1][1],
                "Zm2_end": zm_slots[1][2],
                "Zm2_order": zm_slots[1][3],
                "Zm2_ori": zm_slots[1][4],
                "Zm2_n_genes": zm_slots[1][5],
                "Ac_chr": ac_slot[0],
                "Ac_start": ac_slot[1],
                "Ac_end": ac_slot[2],
                "Ac_order": ac_slot[3],
                "Ac_ori": ac_slot[4],
                "Ac_n_genes": ac_slot[5],
            }
        )
        for gene_rank, r in enumerate(ch, start=1):
            z1_g = zm_slot_gene_map.get((gene_rank - 1, "Zm1"), "NA")
            z2_g = zm_slot_gene_map.get((gene_rank - 1, "Zm2"), "NA")
            gene_rows.append(
                {
                    "marker_id": mid,
                    "marker_index": marker_idx,
                    "gene_rank": gene_rank,
                    "agk12_chr": agk,
                    "panicoideae_chr": pan,
                    "Os_gene_id": r["os_g"],
                    "Os_chr": r["os_chr"],
                    "Os_order": r["os_order"],
                    "Bd_gene_id": r["bd_g"],
                    "Bd_chr": r["bd_chr"],
                    "Bd_order": r["bd_order"],
                    "Sb_gene_id": r["sb_g"],
                    "Sb_chr": r["sb_chr"],
                    "Sb_order": r["sb_order"],
                    "Zm1_gene_id": z1_g,
                    "Zm1_chr": beds["Zea_mays"][z1_g]["chr"] if z1_g in beds["Zea_mays"] else "NA",
                    "Zm2_gene_id": z2_g,
                    "Zm2_chr": beds["Zea_mays"][z2_g]["chr"] if z2_g in beds["Zea_mays"] else "NA",
                    "Ac_gene_id": r["ac_g"],
                    "Ac_chr": beds["Ananas_comosus"][r["ac_g"]]["chr"] if r["ac_g"] in beds["Ananas_comosus"] else "NA",
                }
            )

    INPUTS.mkdir(parents=True, exist_ok=True)
    with (INPUTS / "agk12_rbh_markers.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(markers[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(markers)
    with (INPUTS / "agk12_rbh_genes.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(gene_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(gene_rows)

    by_agk = Counter(m["agk12_chr"] for m in markers)
    n_zm1 = sum(1 for m in markers if m["Zm1_chr"] != "NA")
    n_zm2 = sum(1 for m in markers if m["Zm2_chr"] != "NA")
    n_ac = sum(1 for m in markers if m["Ac_chr"] != "NA")
    agk_sorted = sorted(
        (k for k in by_agk if k.startswith("A") and k[1:].isdigit()),
        key=lambda k: int(k[1:]),
    )
    other_keys = sorted(k for k in by_agk if k not in agk_sorted)
    stats = {
        "zero_leakage_unfiltered": True,
        "n_3way_rbh_all": n_3way_all,
        "n_3way_rbh_agk12_consistent": n_3way_agk_consistent,
        "agk12_triplet_consistency_rate": round(n_3way_agk_consistent / max(1, n_3way_all), 4),
        "n_markers_total": len(markers),
        "n_markers_canonical_agk12": sum(by_agk[k] for k in agk_sorted),
        "n_markers_bgc_a11_a12": by_agk.get("unknown_bgc_a11_a12", 0),
        "n_markers_other_unknown": by_agk.get("unknown", 0),
        "n_marker_genes": len(gene_rows),
        "n_markers_with_zm1": n_zm1,
        "n_markers_with_zm2_dcs": n_zm2,
        "zm_slot_revised_agk12_orthology_rate": round(zm_revised_matches / max(1, zm_slots_total), 4),
        "n_markers_with_ac": n_ac,
        "markers_per_agk12": {k: by_agk[k] for k in agk_sorted + other_keys},
    }
    (INPUTS / "agk12_rbh_markers_audit.json").write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(stats, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
