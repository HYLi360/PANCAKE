#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Prepare the exact 5-taxon Ostevik et al. (2020) raw genetic-map marker panel
for PANCAKE (Track 2: H_annuus, H_argophyllus, H_niveus, H_petiolaris_pet,
H_petiolaris_fal).

STRICT TRUTH ISOLATION:
- Reads ONLY raw unclustered genetic-map marker tables from Ostevik 2020
  ``05_syntR_analysis/`` (``Arg_reordered.txt``, ``Niv_reordered.txt``,
  ``Pet_full_reordered.txt``, ``Fal_full_reordered.txt``, ``Ann_chr_max.txt``).
- NEVER reads ``06_MGR_data/`` (BG/MC/AK karyotypes) or ``syntR`` curated blocks.
- Discretizes the H_annuus genetic coordinate axis into uniform 0.5 cM bins
  (pure grid, zero block calling) so all 5 taxa — including the non-overlapping
  SFW SNP array (ARG/NIV) and GBS SNP (PET/FAL) marker sets — share raw
  locus-level homology hits (including all ~15-25% rogue markers and mapping
  noise) that are passed straight into ``pancake coll --impl power3``.
"""

from __future__ import annotations

import csv
import itertools
import json
from collections import defaultdict
import os
from pathlib import Path


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

BENCH = Path(__file__).resolve().parents[1]
INPUTS = BENCH / "inputs"
CACHE = Path(os.environ.get("SUNFLOWER_CACHE", str(_resolve_data_root() / "sunflower_ostevik2020"))).expanduser()
DRYAD_MAPS = CACHE / "dryad/unpacked/05_syntR_analysis/05_syntR_analysis"
OUT_ROOT = CACHE / "marker_track"

BIN_CM = 1.0  # Uniform 1.0 cM reference bin size on H_annuus (matching ~1.2 cM mean spacing of ARG/NIV maps)
NEIGHBOR_BINS = 1  # Allow ±1 adjacent bin (1.0 cM) as lower-scoring raw homology hits

MAP_FILES = {
    "H_argophyllus": "Arg_reordered.txt",
    "H_niveus": "Niv_reordered.txt",
    "H_petiolaris_pet": "Pet_full_reordered.txt",
    "H_petiolaris_fal": "Fal_full_reordered.txt",
}


def load_ann_chr_max() -> dict[str, float]:
    out: dict[str, float] = {}
    for ln in (DRYAD_MAPS / "Ann_chr_max.txt").read_text(encoding="utf-8").splitlines()[1:]:
        parts = ln.split()
        if len(parts) >= 2:
            out[parts[0].strip()] = float(parts[1])
    return out


def bin_id(ann_chr: str, ann_cm: float) -> tuple[str, int]:
    idx = max(0, int(round(ann_cm / BIN_CM)))
    return ann_chr, idx


def build_marker_beds() -> tuple[dict[str, list[dict]], dict[str, dict[str, tuple[str, int]]], dict]:
    ann_max = load_ann_chr_max()

    # 1. Build H_annuus reference BED from uniform 0.5 cM grid bins across A01..A17
    beds: dict[str, list[dict]] = {}
    gene_to_bin: dict[str, dict[str, tuple[str, int]]] = defaultdict(dict)
    stats: dict[str, dict] = {}

    ann_rows: list[dict] = []
    for chrom in sorted(ann_max):
        n_bins = int(round(ann_max[chrom] / BIN_CM)) + 1
        for idx in range(n_bins):
            gid = f"ANN_{chrom}_b{idx:04d}"
            start = idx * 1000
            end = start + 500
            ann_rows.append({
                "chr": chrom,
                "gene_id": gid,
                "start": start,
                "end": end,
                "strand": "+",
                "order": idx + 1,
                "ann_chr": chrom,
                "ann_cm": round(idx * BIN_CM, 3),
                "map2_cm": round(idx * BIN_CM, 3),
            })
            gene_to_bin["H_annuus"][gid] = (chrom, idx)
    beds["H_annuus"] = ann_rows
    stats["H_annuus"] = {
        "n_raw_markers": len(ann_rows),
        "n_final_loci": len(ann_rows),
        "n_chr": len(ann_max),
        "bin_cm": BIN_CM,
    }

    # 2. Build raw-marker BEDs for ARG, NIV, PET, FAL directly from map2 genetic order.
    # For dense maps (PET: 13k, FAL: 8k), collapse duplicate identical (map2_chr, map2_pos, ann_bin)
    # cosegregating SNPs at the exact same genetic coordinate into a single locus per (pos, bin)
    # while preserving ALL distinct marker loci (including rogue markers!) so order isn't inflated
    # by 50 identical-cM RAD tags.
    for taxon, fname in MAP_FILES.items():
        by_chr: dict[str, list[tuple[float, str, int, str, float]]] = defaultdict(list)
        raw_count = 0
        seen_pos_bin: set[tuple[str, float, str, int]] = set()
        with (DRYAD_MAPS / fname).open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                raw_count += 1
                a_chr = row["map1_chr"].strip()
                a_cm = float(row["map1_pos"])
                m2_chr = row["map2_chr"].strip()
                m2_cm = float(row["map2_pos"])
                b_chr, b_idx = bin_id(a_chr, a_cm)
                dedup_key = (m2_chr, round(m2_cm, 4), b_chr, b_idx)
                if dedup_key in seen_pos_bin:
                    continue
                seen_pos_bin.add(dedup_key)
                by_chr[m2_chr].append((m2_cm, b_chr, b_idx, row["map2_name"].strip(), a_cm))

        t_rows: list[dict] = []
        prefix = taxon.replace("H_", "").upper()[:4]
        for m2_chr in sorted(by_chr):
            # Sort strictly by genetic map position (tie-break deterministically by marker name)
            items = sorted(by_chr[m2_chr], key=lambda x: (x[0], x[3]))
            for order, (m2_cm, b_chr, b_idx, _mname, a_cm) in enumerate(items, start=1):
                gid = f"{prefix}_{m2_chr}_m{order:04d}"
                start = int(round(m2_cm * 1000)) + order
                t_rows.append({
                    "chr": m2_chr,
                    "gene_id": gid,
                    "start": start,
                    "end": start + 100,
                    "strand": "+",
                    "order": order,
                    "ann_chr": b_chr,
                    "ann_cm": round(a_cm, 3),
                    "map2_cm": round(m2_cm, 4),
                })
                gene_to_bin[taxon][gid] = (b_chr, b_idx)
        beds[taxon] = t_rows
        stats[taxon] = {
            "n_raw_markers": raw_count,
            "n_final_loci": len(t_rows),
            "n_chr": len(by_chr),
            "chromosomes": sorted(by_chr),
        }

    return beds, gene_to_bin, stats


def write_beds_and_blast(
    beds: dict[str, list[dict]],
    gene_to_bin: dict[str, dict[str, tuple[str, int]]],
) -> dict:
    bed_dir = OUT_ROOT / "beds"
    blast_dir = OUT_ROOT / "blast"
    meta_dir = OUT_ROOT / "meta"
    bed_dir.mkdir(parents=True, exist_ok=True)
    blast_dir.mkdir(parents=True, exist_ok=True)
    meta_dir.mkdir(parents=True, exist_ok=True)

    for taxon, rows in beds.items():
        with (bed_dir / f"{taxon}.bed").open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["chr", "gene_id", "start", "end", "strand", "order"])
            for r in rows:
                w.writerow([r["chr"], r["gene_id"], r["start"], r["end"], r["strand"], r["order"]])
        with (meta_dir / f"{taxon}_loci.tsv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(
                fh,
                fieldnames=["chr", "gene_id", "start", "end", "strand", "order", "ann_chr", "ann_cm", "map2_cm"],
                delimiter="\t",
            )
            w.writeheader()
            w.writerows(rows)

    # Index target loci by (ann_chr, bin_idx)
    bin_index: dict[str, dict[tuple[str, int], list[str]]] = {}
    for taxon, g2b in gene_to_bin.items():
        idx: dict[tuple[str, int], list[str]] = defaultdict(list)
        for gid, bkey in g2b.items():
            idx[bkey].append(gid)
        bin_index[taxon] = idx

    labels = sorted(beds)
    pair_hits: dict[str, int] = {}
    for g1, g2 in itertools.combinations_with_replacement(labels, 2):
        out_tsv = blast_dir / f"{g1}__{g2}.tsv"
        n_hits = 0
        t_idx = bin_index[g2]
        with out_tsv.open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            for q_gid, (a_chr, b_idx) in gene_to_bin[g1].items():
                # Emit exact-bin hits (bitscore 200) and ±1 adjacent-bin hits (bitscore 120)
                # Cap per query to top 10 hits (matching DIAMOND -k 10)
                cands: list[tuple[float, str, float, str]] = []
                for delta in range(-NEIGHBOR_BINS, NEIGHBOR_BINS + 1):
                    for t_gid in t_idx.get((a_chr, b_idx + delta), ()):
                        if g1 == g2 and q_gid == t_gid:
                            # Self hit
                            cands.append((300.0, t_gid, 100.0, "0.0"))
                        elif delta == 0:
                            cands.append((200.0, t_gid, 98.0, "1e-50"))
                        else:
                            cands.append((120.0, t_gid, 90.0, "1e-25"))
                cands.sort(key=lambda x: (-x[0], x[1]))
                for score, t_gid, pid, ev in cands[:10]:
                    w.writerow([q_gid, t_gid, pid, 100, 0, 0, 1, 100, 1, 100, ev, score])
                    n_hits += 1
        pair_hits[f"{g1}__{g2}"] = n_hits
    return pair_hits


def main() -> int:
    beds, gene_to_bin, stats = build_marker_beds()
    pair_hits = write_beds_and_blast(beds, gene_to_bin)

    INPUTS.mkdir(parents=True, exist_ok=True)
    (INPUTS / "tree_ostevik5.nwk").write_text(
        "((H_annuus,H_argophyllus)A_ann_arg,(H_niveus,(H_petiolaris_pet,H_petiolaris_fal)A_pet)A_pet_niv)A_hel;\n",
        encoding="utf-8",
    )
    (INPUTS / "ploidy_ostevik5.tsv").write_text(
        "parent_node\tchild_node\tevent\tcopies\tepoch\n",
        encoding="utf-8",
    )
    summary = {"taxa": stats, "pair_hits": pair_hits, "bin_cm": BIN_CM, "neighbor_bins": NEIGHBOR_BINS}
    (INPUTS / "ostevik5_panel_manifest.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    print("Prepared Track 2 (5-taxon Ostevik 2020 raw-marker panel):")
    for t, s in stats.items():
        print(f"  {t:18s}: raw={s['n_raw_markers']:5d} -> loci={s['n_final_loci']:4d} ({s['n_chr']} chrs)")
    print(f"  Total pairs: {len(pair_hits)}, total raw homology rows: {sum(pair_hits.values()):,}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
