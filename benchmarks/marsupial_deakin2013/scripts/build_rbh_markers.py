#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Build independent, zero-leakage conserved marsupial synteny markers directly
from raw pairwise BLAST hits and prepared BED files.

Chaining uses strictly unfiltered 3-way RBH triplets across the three paper-core
marsupials (Monodelphis_domestica x Sarcophilus_harrisii x Notamacropus_eugenii),
and attaches compact collinear 1:1 RBH slots for the remaining 4 marsupials
(Gag, Dgl, Scr, Tvu) and 3 vertebrate outgroups (Hsa, Oan, Gga).

NEVER reads pancake coll, multigenome, or Deakin 2013 paper tables during marker
construction; post-hoc ancestral chromosome (M1-M6, MX) and painting-segment
group labels are annotated strictly after chaining.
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
INPUTS = BENCH / "inputs"
SHARED = Path(os.environ.get("SHARED_VERTEBRATES", str(_resolve_data_root() / "shared_vertebrates"))).expanduser()

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
for _sp in sorted((REPO / ".venv" / "lib").glob("python*/site-packages")):
    if str(_sp) not in sys.path:
        sys.path.insert(0, str(_sp))

from pancake.coll.io import read_bed  # noqa: E402

CORE3 = (
    ("Mdo", "Monodelphis_domestica"),
    ("Sha", "Sarcophilus_harrisii"),
    ("Meu", "Notamacropus_eugenii"),
)
EXTRA_SPECIES = (
    ("Gag", "Gracilinanus_agilis"),
    ("Dgl", "Dromiciops_gliroides"),
    ("Scr", "Sminthopsis_crassicaudata"),
    ("Tvu", "Trichosurus_vulpecula"),
    ("Hsa", "Homo_sapiens"),
    ("Oan", "Ornithorhynchus_anatinus"),
    ("Gga", "Gallus_gallus"),
)

# Post-hoc Deakin 2013 annotations only (never used for filtering!)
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
    ("5", "2"): "C17_Meu2p",
    ("5", "6"): "C18",
    ("X", "X"): "C19",
}


def load_bed_meta(sp: str) -> dict[str, dict]:
    df = read_bed(SHARED / "beds" / f"{sp}.bed")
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
    p1 = SHARED / "blast" / f"{sp1}__{sp2}.tsv"
    if p1.is_file():
        return p1, False
    p2 = SHARED / "blast" / f"{sp2}__{sp1}.tsv"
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
            if float(p[10]) > max_evalue:
                continue
            score = float(p[11])
            g1, g2 = (p[1], p[0]) if swapped else (p[0], p[1])
            prev1 = best1.get(g1)
            if prev1 is None or score > prev1[0]:
                best1[g1] = (score, g2)
            prev2 = best2.get(g2)
            if prev2 is None or score > prev2[0]:
                best2[g2] = (score, g1)
    return {
        g1: g2
        for g1, (_, g2) in best1.items()
        if g2 in best2 and best2[g2][1] == g1
    }


def _infer_chain_ori(orders: list[int]) -> str:
    if len(orders) < 2:
        return "+"
    inc = sum(1 for a, b in zip(orders, orders[1:]) if b > a)
    dec = sum(1 for a, b in zip(orders, orders[1:]) if b < a)
    return "+" if inc >= dec else "-"


def main() -> int:
    all_species = [sp for _, sp in CORE3 + EXTRA_SPECIES]
    beds = {sp: load_bed_meta(sp) for sp in all_species}

    rbh_mdo_sha = compute_rbh("Monodelphis_domestica", "Sarcophilus_harrisii")
    rbh_mdo_meu = compute_rbh("Monodelphis_domestica", "Notamacropus_eugenii")
    rbh_sha_meu = compute_rbh("Sarcophilus_harrisii", "Notamacropus_eugenii")

    extra_rbh = {
        short: compute_rbh("Monodelphis_domestica", sp)
        for short, sp in EXTRA_SPECIES
    }

    triplets_by_tuple: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
    n_3way_all = 0
    for mdo_g, sha_g in rbh_mdo_sha.items():
        meu_g = rbh_mdo_meu.get(mdo_g)
        if not meu_g or rbh_sha_meu.get(sha_g) != meu_g:
            continue
        if (
            mdo_g not in beds["Monodelphis_domestica"]
            or sha_g not in beds["Sarcophilus_harrisii"]
            or meu_g not in beds["Notamacropus_eugenii"]
        ):
            continue
        n_3way_all += 1
        mm = beds["Monodelphis_domestica"][mdo_g]
        sm = beds["Sarcophilus_harrisii"][sha_g]
        em = beds["Notamacropus_eugenii"][meu_g]
        tup = (mm["chr"], sm["chr"], em["chr"])
        rec = {
            "mdo_g": mdo_g,
            "mdo_chr": mm["chr"],
            "mdo_order": mm["order"],
            "mdo_start": mm["start"],
            "mdo_end": mm["end"],
            "sha_g": sha_g,
            "sha_chr": sm["chr"],
            "sha_order": sm["order"],
            "sha_start": sm["start"],
            "sha_end": sm["end"],
            "meu_g": meu_g,
            "meu_chr": em["chr"],
            "meu_order": em["order"],
            "meu_start": em["start"],
            "meu_end": em["end"],
        }
        for short, sp in EXTRA_SPECIES:
            eg = extra_rbh[short].get(mdo_g, "NA")
            rec[f"{short}_g"] = eg if eg in beds[sp] else "NA"
        triplets_by_tuple[tup].append(rec)

    raw_chains: list[tuple[tuple[str, str, str], list[dict]]] = []
    for tup in sorted(triplets_by_tuple):
        items = sorted(triplets_by_tuple[tup], key=lambda r: r["mdo_order"])
        cur: list[dict] = []
        sha_dir: int | None = None
        meu_dir: int | None = None
        for it in items:
            if not cur:
                cur = [it]
                sha_dir = None
                meu_dir = None
                continue
            prev = cur[-1]
            d_mdo = it["mdo_order"] - prev["mdo_order"]
            d_sha = it["sha_order"] - prev["sha_order"]
            d_meu = it["meu_order"] - prev["meu_order"]
            c_sha = 1 if d_sha > 0 else (-1 if d_sha < 0 else 0)
            c_meu = 1 if d_meu > 0 else (-1 if d_meu < 0 else 0)
            ok = (
                d_mdo <= 25
                and 0 < abs(d_sha) <= 60
                and 0 < abs(d_meu) <= 60
                and (sha_dir is None or c_sha == sha_dir)
                and (meu_dir is None or c_meu == meu_dir)
            )
            if ok:
                cur.append(it)
                if sha_dir is None and c_sha != 0:
                    sha_dir = c_sha
                if meu_dir is None and c_meu != 0:
                    meu_dir = c_meu
            else:
                if len(cur) >= 5:
                    raw_chains.append((tup, cur))
                cur = [it]
                sha_dir = None
                meu_dir = None
        if len(cur) >= 5:
            raw_chains.append((tup, cur))

    raw_chains.sort(key=lambda x: (x[0][0], x[1][0]["mdo_order"], x[0][1], x[0][2]))

    markers = []
    gene_rows = []
    extra_present_counts: Counter[str] = Counter()

    for idx, (tup, ch) in enumerate(raw_chains, start=1):
        mid = f"MM{idx:04d}"
        mdo_c, sha_c, meu_c = tup
        anc_m = MDO_CHR_TO_ANC.get(mdo_c, "unknown")
        seg = MDO_MEU_TO_SEG.get((mdo_c, meu_c), "unknown")

        sha_ori = _infer_chain_ori([r["sha_order"] for r in ch])
        meu_ori = _infer_chain_ori([r["meu_order"] for r in ch])

        row = {
            "marker_id": mid,
            "marker_index": idx,
            "anc_M": anc_m,
            "conserved_seg": seg,
            "n_genes": len(ch),
            "Mdo_chr": mdo_c,
            "Mdo_order": int(round(statistics.median(r["mdo_order"] for r in ch))),
            "Mdo_ori": "+",
            "Sha_chr": sha_c,
            "Sha_order": int(round(statistics.median(r["sha_order"] for r in ch))),
            "Sha_ori": sha_ori,
            "Meu_chr": meu_c,
            "Meu_order": int(round(statistics.median(r["meu_order"] for r in ch))),
            "Meu_ori": meu_ori,
        }

        extra_slot_genes: dict[tuple[int, str], str] = {}
        for short, sp in EXTRA_SPECIES:
            by_chr: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
            for i_g, r in enumerate(ch):
                eg = r[f"{short}_g"]
                if eg != "NA":
                    em = beds[sp][eg]
                    by_chr[em["chr"]].append((i_g, em["order"], eg))
            slot_chr, slot_ord, slot_ori, slot_n = "NA", 0, "NA", 0
            if by_chr:
                top_c, items_c = max(by_chr.items(), key=lambda kv: (len(kv[1]), kv[0]))
                min_req = max(3, int(0.40 * len(ch))) if short in ("Gag", "Dgl", "Scr", "Tvu") else 3
                max_span = max(200, 12 * len(ch))
                orders_c = [x[1] for x in items_c]
                if len(items_c) >= min_req and (max(orders_c) - min(orders_c)) <= max_span:
                    items_sorted = sorted(items_c, key=lambda x: x[0])
                    slot_chr = top_c
                    slot_ord = int(round(statistics.median(orders_c)))
                    slot_ori = _infer_chain_ori([x[1] for x in items_sorted])
                    slot_n = len(items_c)
                    extra_present_counts[short] += 1
                    for i_g, _o, eg in items_c:
                        extra_slot_genes[(i_g, short)] = eg
            row[f"{short}_chr"] = slot_chr
            row[f"{short}_order"] = slot_ord
            row[f"{short}_ori"] = slot_ori
            row[f"{short}_n_genes"] = slot_n
        markers.append(row)

        for gene_rank, r in enumerate(ch, start=1):
            grow = {
                "marker_id": mid,
                "marker_index": idx,
                "gene_rank": gene_rank,
                "anc_M": anc_m,
                "conserved_seg": seg,
                "Mdo_gene_id": r["mdo_g"],
                "Mdo_chr": r["mdo_chr"],
                "Mdo_order": r["mdo_order"],
                "Sha_gene_id": r["sha_g"],
                "Sha_chr": r["sha_chr"],
                "Sha_order": r["sha_order"],
                "Meu_gene_id": r["meu_g"],
                "Meu_chr": r["meu_chr"],
                "Meu_order": r["meu_order"],
            }
            for short, sp in EXTRA_SPECIES:
                eg = extra_slot_genes.get((gene_rank - 1, short), "NA")
                grow[f"{short}_gene_id"] = eg
                grow[f"{short}_chr"] = beds[sp][eg]["chr"] if eg in beds[sp] else "NA"
            gene_rows.append(grow)

    INPUTS.mkdir(parents=True, exist_ok=True)
    with (INPUTS / "independent_rbh_markers.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(markers[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(markers)
    with (INPUTS / "independent_rbh_genes.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(gene_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(gene_rows)

    by_m = Counter(m["anc_M"] for m in markers)
    by_seg = Counter(m["conserved_seg"] for m in markers)
    # Audit Sha chromosome <-> anc_M 1:1 correspondence empirically
    sha_to_m: dict[str, Counter[str]] = defaultdict(Counter)
    dgl_to_m: dict[str, Counter[str]] = defaultdict(Counter)
    for m in markers:
        sha_to_m[m["Sha_chr"]][m["anc_M"]] += m["n_genes"]
        if m["Dgl_chr"] != "NA":
            dgl_to_m[m["Dgl_chr"]][m["anc_M"]] += m["n_genes"]

    audit = {
        "zero_leakage_unfiltered": True,
        "n_3way_rbh_all": n_3way_all,
        "n_markers_total": len(markers),
        "n_marker_genes": len(gene_rows),
        "n_markers_canonical_anc_M": sum(v for k, v in by_m.items() if k != "unknown"),
        "n_markers_canonical_seg": sum(v for k, v in by_seg.items() if k != "unknown"),
        "n_markers_unknown_seg": by_seg.get("unknown", 0),
        "markers_per_anc_M": dict(sorted(by_m.items())),
        "markers_per_conserved_seg": dict(sorted(by_seg.items())),
        "extra_species_marker_counts": dict(extra_present_counts),
        "sha_chr_to_anc_M_genes": {k: dict(v.most_common(3)) for k, v in sorted(sha_to_m.items())},
        "dgl_chr_to_anc_M_genes": {k: dict(v.most_common(3)) for k, v in sorted(dgl_to_m.items())},
    }
    (INPUTS / "independent_rbh_markers_audit.json").write_text(
        json.dumps(audit, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(audit, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
