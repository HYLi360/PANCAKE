#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Prepare the Plan C (34-genome, high-ploidy + scaffold admixture) Brassicaceae benchmark panel.

Keeps frozen 19-genome, Plan A 26-genome, and Plan B 29-genome caches untouched
and writes all Plan C inputs under `data/_cache/brassicaceae_jiang2025/expanded34/`:
- Reuses all 29 Plan B species (BEDs, dedup PEPs, DIAMOND DBs, and all 435 `.coll` pairs).
- Also reuses any pre-computed `Myagrum_perfoliatum` / `Conringia_planisiliqua` `.coll` pairs
  from `c1_small_clade_exp/small9/` when present.
- Adds 5 Plan C species (3 high-ploidy chromosome-level + 2 scaffold-level assemblies):
  * Arabidopsis_suecica    -> NCBI GenBank GFF3+PEP (13 chrs, allotetraploid 2x)
  * Camelina_sativa        -> NCBI RefSeq GFF3+PEP (20 chrs, allohexaploid 3x)
  * Cardamine_occulta      -> ACK_RAW BED+PEP (32 chrs, allooctoploid 4x)
  * Myagrum_perfoliatum    -> ACK_RAW BED+PEP (scaffold assembly, N50 ~5.0 Mb, >=50 genes/seq)
  * Conringia_planisiliqua -> ACK_RAW BED+PEP (scaffold assembly, N50 ~9.1 Mb, >=50 genes/seq)
- Runs only the incremental DIAMOND blastp + `pancake coll` pairs (595 total).
"""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

BENCH_SCRIPTS = Path(__file__).resolve().parent
if str(BENCH_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(BENCH_SCRIPTS))

from prepare_panel_expanded26 import (  # noqa: E402
    ACK_RAW,
    BASE_CACHE,
    _build_bed_from_bed_like,
    _build_bed_from_gff3,
    _deduplicate_bed_isoforms,
    _read_pep_lengths,
    _write_filtered_pep,
)
from prepare_panel_expanded29 import ALL_29  # noqa: E402

IN_29 = BASE_CACHE / "expanded29"
SMALL9_CACHE = BASE_CACHE / "c1_small_clade_exp/small9"
OUT_CACHE = BASE_CACHE / "expanded34"

ADDED_PLAN_C_5 = [
    "Arabidopsis_suecica",
    "Camelina_sativa",
    "Cardamine_occulta",
    "Conringia_planisiliqua",
    "Myagrum_perfoliatum",
]

ALL_34 = sorted(ALL_29 + ADDED_PLAN_C_5)

# (kind, ann_path, pep_path, min_genes)
PLAN_C_SOURCES: dict[str, tuple[str, Path, Path, int]] = {
    "Arabidopsis_suecica": (
        "gff3_ncbi",
        ACK_RAW / "Arabidopsis_suecica/Arabidopsis_suecica.gff3.gz",
        ACK_RAW / "Arabidopsis_suecica/Arabidopsis_suecica.pep.gz",
        500,
    ),
    "Camelina_sativa": (
        "gff3_ncbi",
        ACK_RAW / "Camelina_sativa/Camelina_sativa.gff3.gz",
        ACK_RAW / "Camelina_sativa/Camelina_sativa.pep.gz",
        500,
    ),
    "Cardamine_occulta": (
        "bed_like",
        ACK_RAW / "Cardamine_occulta/Cardamine_occulta.bed",
        ACK_RAW / "Cardamine_occulta/Cardamine_occulta.pep.gz",
        500,
    ),
    "Conringia_planisiliqua": (
        "bed_like",
        ACK_RAW / "Conringia_planisiliqua/Conringia_planisiliqua.bed",
        ACK_RAW / "Conringia_planisiliqua/Conringia_planisiliqua.pep.gz",
        50,
    ),
    "Myagrum_perfoliatum": (
        "bed_like",
        ACK_RAW / "Myagrum_perfoliatum/Myagrum_perfoliatum.bed",
        ACK_RAW / "Myagrum_perfoliatum/Myagrum_perfoliatum.pep.gz",
        50,
    ),
}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage", choices=("inputs", "blast", "coll", "all"), default="all")
    ap.add_argument("--blast-workers", type=int, default=4)
    ap.add_argument("--blast-threads", type=int, default=4)
    ap.add_argument("--coll-workers", type=int, default=8)
    args = ap.parse_args()

    beds_raw = OUT_CACHE / "beds_raw"
    beds_dedup = OUT_CACHE / "beds_dedup"
    pep_dir = OUT_CACHE / "pep"
    db_dir = OUT_CACHE / "db"
    blast_dir = OUT_CACHE / "blast"
    coll_dir = OUT_CACHE / "coll_dedup"
    for d in (beds_raw, beds_dedup, pep_dir, db_dir, blast_dir, coll_dir):
        d.mkdir(parents=True, exist_ok=True)

    # 1. Symlink all 29 Plan B species + all 435 .coll pairs
    print(f"Reusing {len(ALL_29)} Plan B species from {IN_29}...", flush=True)
    for sp in ALL_29:
        for src, dst in [
            (IN_29 / "beds_raw" / f"{sp}.bed", beds_raw / f"{sp}.bed"),
            (IN_29 / "beds_dedup" / f"{sp}.bed", beds_dedup / f"{sp}.bed"),
            (IN_29 / "pep" / f"{sp}.pep.fa", pep_dir / f"{sp}.pep.fa"),
            (IN_29 / "db" / f"{sp}.dmnd", db_dir / f"{sp}.dmnd"),
        ]:
            if not src.exists():
                raise FileNotFoundError(f"missing Plan B asset: {src}")
            if not dst.exists() and not dst.is_symlink():
                dst.symlink_to(src.resolve())

    reused_coll = 0
    for i, g1 in enumerate(ALL_29):
        for g2 in ALL_29[i:]:
            c1 = IN_29 / "coll_dedup" / f"{g1}__{g2}.coll"
            c2 = IN_29 / "coll_dedup" / f"{g2}__{g1}.coll"
            src = c1 if c1.exists() else c2
            if not src.exists():
                raise FileNotFoundError(f"missing Plan B coll_dedup pair: {g1} x {g2}")
            dst = coll_dir / src.name
            if not dst.exists() and not dst.is_symlink():
                dst.symlink_to(src.resolve())
            reused_coll += 1
    print(f"  Reused {reused_coll} Plan B dedup .coll pairs.", flush=True)

    # 2. Build raw BED, dedup BED, filtered PEP, and DIAMOND DB for the 5 Plan C species
    print(f"Preparing {len(ADDED_PLAN_C_5)} Plan C species (3 high-ploidy + 2 scaffolds)...", flush=True)
    for sp in ADDED_PLAN_C_5:
        kind, ann_path, pep_path, min_genes = PLAN_C_SOURCES[sp]
        if not ann_path.is_file():
            raise FileNotFoundError(f"{sp}: missing annotation {ann_path}")
        if not pep_path.is_file():
            raise FileNotFoundError(f"{sp}: missing pep {pep_path}")
        raw_bed = beds_raw / f"{sp}.bed"
        dedup_bed = beds_dedup / f"{sp}.bed"
        out_pep = pep_dir / f"{sp}.pep.fa"
        out_db = db_dir / f"{sp}.dmnd"

        if not raw_bed.exists() or not dedup_bed.exists():
            pep_lens = _read_pep_lengths(pep_path)
            if kind == "bed_like":
                n_chr, n_raw = _build_bed_from_bed_like(ann_path, set(pep_lens), raw_bed, min_genes=min_genes)
            elif kind == "gff3_ncbi":
                n_chr, n_raw = _build_bed_from_gff3(ann_path, pep_lens, raw_bed, mode="ncbi", min_genes=min_genes)
            else:
                raise ValueError(f"unknown kind: {kind}")
            n_chr_d, n_in_d, n_out_d = _deduplicate_bed_isoforms(raw_bed, pep_lens, dedup_bed)
            print(
                f"  {sp:26s} seqs={n_chr_d:2d} raw={n_raw:6d} -> dedup={n_out_d:6d} (-{n_in_d - n_out_d:5d})",
                flush=True,
            )
        if not out_pep.exists():
            keep_ids = set()
            with dedup_bed.open(encoding="utf-8") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    keep_ids.add(row["gene_id"])
            n_w = _write_filtered_pep(pep_path, keep_ids, out_pep)
            if n_w != len(keep_ids):
                raise RuntimeError(f"{sp}: filtered pep count {n_w} != dedup BED count {len(keep_ids)}")
            print(f"    filtered pep: {n_w}", flush=True)
        if args.stage != "inputs" and not out_db.exists():
            subprocess.run(
                ["diamond", "makedb", "--in", str(out_pep), "-d", str(out_db), "--quiet"],
                check=True,
            )

    # Also reuse precomputed Myagrum/Conringia .coll pairs from small9 if exact BEDs match
    reused_small9 = 0
    if (SMALL9_CACHE / "coll_dedup").is_dir():
        for i, g1 in enumerate(ALL_34):
            for g2 in ALL_34[i:]:
                if (coll_dir / f"{g1}__{g2}.coll").exists() or (coll_dir / f"{g2}__{g1}.coll").exists():
                    continue
                for a, b in ((g1, g2), (g2, g1)):
                    cand = SMALL9_CACHE / "coll_dedup" / f"{a}__{b}.coll"
                    if cand.exists() and cand.stat().st_size > 0:
                        dst = coll_dir / cand.name
                        if not dst.exists() and not dst.is_symlink():
                            dst.symlink_to(cand.resolve())
                        reused_small9 += 1
                        break
        if reused_small9:
            print(f"  Also reused {reused_small9} scaffold .coll pairs from {SMALL9_CACHE}.", flush=True)

    if args.stage == "inputs":
        print("Input BED/PEP preparation complete!")
        return

    # 3. Identify remaining incremental pairs (595 total)
    missing_pairs: list[tuple[str, str]] = []
    for i, g1 in enumerate(ALL_34):
        for g2 in ALL_34[i:]:
            c1 = coll_dir / f"{g1}__{g2}.coll"
            c2 = coll_dir / f"{g2}__{g1}.coll"
            if not c1.exists() and not c2.exists():
                missing_pairs.append((g1, g2))

    total_pairs = len(ALL_34) * (len(ALL_34) + 1) // 2
    print(
        f"Total pairs: {total_pairs}; reused: {total_pairs - len(missing_pairs)}; "
        f"incremental pairs to run: {len(missing_pairs)}",
        flush=True,
    )

    # 4. Run DIAMOND blastp for missing pairs
    if args.stage in ("blast", "all") and missing_pairs:
        for sp in ADDED_PLAN_C_5:
            out_db = db_dir / f"{sp}.dmnd"
            if not out_db.exists():
                subprocess.run(
                    ["diamond", "makedb", "--in", str(pep_dir / f"{sp}.pep.fa"), "-d", str(out_db), "--quiet"],
                    check=True,
                )

        def run_blast(pair: tuple[str, str]) -> tuple[str, str]:
            g1, g2 = pair
            out_tsv = blast_dir / f"{g1}__{g2}.blast"
            if not out_tsv.exists() or out_tsv.stat().st_size == 0:
                q_pep = pep_dir / f"{g1}.pep.fa"
                t_db = db_dir / f"{g2}.dmnd"
                subprocess.run(
                    [
                        "diamond", "blastp",
                        "-q", str(q_pep),
                        "-d", str(t_db),
                        "-o", str(out_tsv),
                        "-f", "6",
                        "-e", "1e-5",
                        "-k", "10",
                        "--threads", str(args.blast_threads),
                        "--quiet",
                    ],
                    check=True,
                )
            return pair

        done = 0
        with ThreadPoolExecutor(max_workers=args.blast_workers) as ex:
            futs = [ex.submit(run_blast, p) for p in missing_pairs]
            for fut in as_completed(futs):
                fut.result()
                done += 1
                if done % 20 == 0 or done == len(missing_pairs):
                    print(f"  DIAMOND blastp: {done}/{len(missing_pairs)}", flush=True)

    # 5. Run pancake coll --impl power3 --repeat-number 10
    if args.stage in ("coll", "all") and missing_pairs:
        py = sys.executable

        def run_coll(pair: tuple[str, str]) -> tuple[str, str]:
            g1, g2 = pair
            out_coll = coll_dir / f"{g1}__{g2}.coll"
            out_prefix = coll_dir / f"{g1}__{g2}"
            if not out_coll.exists() or out_coll.stat().st_size == 0:
                blast_tsv = blast_dir / f"{g1}__{g2}.blast"
                if not blast_tsv.exists():
                    raise FileNotFoundError(f"missing blast output: {blast_tsv}")
                cmd = [
                    py, "-m", "pancake.cli", "coll",
                    "--bed", str(beds_dedup / f"{g1}.bed"),
                ]
                if g1 != g2:
                    cmd.extend(["--bed2", str(beds_dedup / f"{g2}.bed")])
                cmd.extend([
                    "--blast-file", str(blast_tsv),
                    "--out-prefix", str(out_prefix),
                    "--impl", "power3",
                    "--repeat-number", "10",
                    "-t", "2",
                ])
                subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
            return pair

        done = 0
        with ThreadPoolExecutor(max_workers=args.coll_workers) as ex:
            futs = [ex.submit(run_coll, p) for p in missing_pairs]
            for fut in as_completed(futs):
                fut.result()
                done += 1
                if done % 20 == 0 or done == len(missing_pairs):
                    print(f"  pancake coll: {done}/{len(missing_pairs)}", flush=True)

    print(f"Expanded 34-genome panel ready: {OUT_CACHE}", flush=True)


if __name__ == "__main__":
    main()
