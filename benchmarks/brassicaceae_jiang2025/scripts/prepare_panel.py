#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Prepare the expanded 19-genome Brassicaceae (Jiang et al. 2025) benchmark panel.

Reuses all 66 precomputed pairwise `.coll` files and BEDs from
`data/_cache/ack_core11_ggyn/` for the 11 original species, builds BEDs + DIAMOND
DBs for the 8 newly added chromosome-level species from `data/ACK_RAW/`, and runs
only the 124 incremental DIAMOND blastp + `pancake coll` pairs.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import os
import subprocess
import sys
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
ACK_RAW = REPO / "data" / "ACK_RAW"
OLD_CACHE = REPO / "data" / "_cache" / "ack_core11_ggyn"
OUT_CACHE = REPO / "data" / "_cache" / "brassicaceae_jiang2025"

ORIG_11 = [
    "Arabidopsis_lyrata",
    "Arabidopsis_thaliana",
    "Arabis_alpina",
    "Boechera_stricta",
    "Camelina_neglecta",
    "Capsella_rubella",
    "Gynandropsis_gynandra",
    "Isatis_indigotica",
    "Megadenia_pygmaea",
    "Tetracme_quadricornis",
    "Thlaspi_arvense",
]

NEW_8 = [
    "Aethionema_arabicum",
    "Arabidopsis_halleri",
    "Camelina_hispida",
    "Cardamine_hirsuta",
    "Crucihimalaya_lasiocarpa",
    "Erysimum_cheiranthoides",
    "Eutrema_salsugineum",
    "Meniocus_linifolius",
]

ALL_19 = sorted(ORIG_11 + NEW_8)


def _read_pep_ids_and_lengths(pep_gz: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    cur_id = None
    cur_len = 0
    with gzip.open(pep_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur_id is not None:
                    lengths[cur_id] = cur_len
                cur_id = line[1:].strip().split()[0]
                cur_len = 0
            else:
                cur_len += len(line.strip())
        if cur_id is not None:
            lengths[cur_id] = cur_len
    return lengths


def _build_bed_from_existing_bed(sp: str, raw_bed: Path, pep_ids: set[str], out_bed: Path, min_genes: int = 200) -> tuple[int, int]:
    by_chr: dict[str, list[tuple[int, int, str, str]]] = defaultdict(list)
    seen: set[str] = set()
    with raw_bed.open(encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5 or parts[0] == "chr":
                continue
            chrom, gid, s_str, e_str, strand = parts[0], parts[1], parts[2], parts[3], parts[4]
            if gid not in pep_ids or gid in seen:
                continue
            seen.add(gid)
            by_chr[chrom].append((int(s_str), int(e_str), gid, strand))
    kept = {c: rows for c, rows in by_chr.items() if len(rows) >= min_genes}
    total = 0
    with out_bed.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["chr", "gene_id", "start", "end", "strand", "order"])
        for c in sorted(kept):
            rows = sorted(kept[c], key=lambda x: (x[0], x[1], x[2]))
            for idx, (s, e, gid, strand) in enumerate(rows, start=1):
                w.writerow([c, gid, s, e, strand, idx])
                total += 1
    return len(kept), total


def _parse_attrs(attr_str: str) -> dict[str, str]:
    out = {}
    for item in attr_str.strip().split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
    return out


def _build_bed_from_gff3(sp: str, gff_gz: Path, pep_lens: dict[str, int], out_bed: Path, min_genes: int = 200) -> tuple[int, int]:
    """Extract one longest representative protein per gene locus matching pep_lens."""
    # Track gene/parent -> best (pep_len, pid, chr, start, end, strand)
    pid_spans: dict[str, list] = {}  # pid -> [chr, min_s, max_e, strand, parent_gene]
    rna_to_gene: dict[str, str] = {}
    with gzip.open(gff_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom, _, ftype, s_str, e_str, _, strand, _, attr_s = parts
            s, e = int(s_str), int(e_str)
            if ftype == "mRNA":
                attrs = _parse_attrs(attr_s)
                rid = attrs.get("ID", "")
                par = attrs.get("Parent", rid)
                if rid:
                    rna_to_gene[rid] = par
                if rid in pep_lens:
                    pid_spans[rid] = [chrom, s, e, strand, par]
            elif ftype == "CDS":
                attrs = _parse_attrs(attr_s)
                pid = attrs.get("protein_id") or attrs.get("Name") or ""
                if pid not in pep_lens:
                    continue
                par = attrs.get("Parent", pid)
                gene = rna_to_gene.get(par, par)
                if pid not in pid_spans:
                    pid_spans[pid] = [chrom, s, e, strand, gene]
                else:
                    rec = pid_spans[pid]
                    if s < rec[1]:
                        rec[1] = s
                    if e > rec[2]:
                        rec[2] = e

    # Deduplicate isoforms per parent gene (pick longest protein)
    best_per_gene: dict[str, tuple[int, str, str, int, int, str]] = {}
    for pid, (chrom, s, e, strand, gene) in pid_spans.items():
        plen = pep_lens[pid]
        key = f"{chrom}:{gene}"
        prev = best_per_gene.get(key)
        if prev is None or (plen, pid) > (prev[0], prev[1]):
            best_per_gene[key] = (plen, pid, chrom, s, e, strand)

    by_chr: dict[str, list[tuple[int, int, str, str]]] = defaultdict(list)
    for _, pid, chrom, s, e, strand in best_per_gene.values():
        by_chr[chrom].append((s, e, pid, strand))

    kept = {c: rows for c, rows in by_chr.items() if len(rows) >= min_genes}
    total = 0
    with out_bed.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["chr", "gene_id", "start", "end", "strand", "order"])
        for c in sorted(kept):
            rows = sorted(kept[c], key=lambda x: (x[0], x[1], x[2]))
            for idx, (s, e, gid, strand) in enumerate(rows, start=1):
                w.writerow([c, gid, s, e, strand, idx])
                total += 1
    return len(kept), total


def _write_filtered_pep(pep_gz: Path, keep_ids: set[str], out_fa: Path) -> int:
    n = 0
    keep = False
    with gzip.open(pep_gz, "rt", encoding="utf-8", errors="replace") as fin, out_fa.open("w", encoding="utf-8") as fout:
        for line in fin:
            if line.startswith(">"):
                gid = line[1:].strip().split()[0]
                keep = gid in keep_ids
                if keep:
                    fout.write(f">{gid}\n")
                    n += 1
            elif keep:
                fout.write(line)
    return n


def _read_plain_pep_lengths(pep_fa: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    cur_id = None
    cur_len = 0
    with pep_fa.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur_id is not None:
                    lengths[cur_id] = cur_len
                cur_id = line[1:].strip().split()[0]
                cur_len = 0
            else:
                cur_len += len(line.strip())
        if cur_id is not None:
            lengths[cur_id] = cur_len
    return lengths


def _deduplicate_bed_isoforms(
    in_bed: Path,
    pep_lens: dict[str, int],
    out_bed: Path,
) -> tuple[int, int, int]:
    """Collapse overlapping same-strand isoforms per chromosome to 1 longest representative.

    Eliminates multi-isoform ``order`` inflation (e.g. *A. thaliana* 43.1%
    overlapping isoforms) that artificially depresses ``n_anchors / order_span``
    block densities.  Preserves existing protein IDs so cached BLAST files
    remain directly reusable.
    """
    by_chr_strand: dict[tuple[str, str], list[tuple[int, int, int, str]]] = defaultdict(list)
    n_in = 0
    with in_bed.open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            n_in += 1
            s, e = int(row["start"]), int(row["end"])
            gid = row["gene_id"]
            plen = pep_lens.get(gid, e - s)
            by_chr_strand[(row["chr"], row["strand"])].append((s, e, plen, gid))

    by_chr: dict[str, list[tuple[int, int, str, str]]] = defaultdict(list)
    for (chrom, strand), items in by_chr_strand.items():
        items.sort(key=lambda x: (x[0], x[1], x[3]))
        cur_end = -1
        cluster: list[tuple[int, int, str, int, int]] = []
        for s, e, plen, gid in items:
            if not cluster or s < cur_end:
                cluster.append((plen, e - s, gid, s, e))
                cur_end = max(cur_end, e)
            else:
                _, _, best_gid, best_s, best_e = max(cluster, key=lambda x: (x[0], x[1], x[2]))
                by_chr[chrom].append((best_s, best_e, best_gid, strand))
                cluster = [(plen, e - s, gid, s, e)]
                cur_end = e
        if cluster:
            _, _, best_gid, best_s, best_e = max(cluster, key=lambda x: (x[0], x[1], x[2]))
            by_chr[chrom].append((best_s, best_e, best_gid, strand))

    n_out = 0
    with out_bed.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["chr", "gene_id", "start", "end", "strand", "order"])
        for chrom in sorted(by_chr):
            rows = sorted(by_chr[chrom], key=lambda x: (x[0], x[1], x[2]))
            for idx, (s, e, gid, strand) in enumerate(rows, start=1):
                w.writerow([chrom, gid, s, e, strand, idx])
                n_out += 1
    return len(by_chr), n_in, n_out


def _find_cached_blast(g1: str, g2: str, blast_dirs: list[Path]) -> tuple[Path, str, str] | None:
    """Locate a cached pairwise BLAST file and return ``(path, query_genome, target_genome)``."""
    for bdir in blast_dirs:
        for ext in (".blast", ".tsv"):
            p1 = bdir / f"{g1}__{g2}{ext}"
            if p1.is_file() and p1.stat().st_size > 0:
                return p1, g1, g2
            p2 = bdir / f"{g2}__{g1}{ext}"
            if p2.is_file() and p2.stat().st_size > 0:
                return p2, g2, g1
    return None


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--dedup-isoforms",
        action="store_true",
        help="Build isoform-deduplicated beds_dedup/ and coll_dedup/ reusing cached BLAST files.",
    )
    args = parser.parse_args()

    beds_dir = OUT_CACHE / "beds"
    pep_dir = OUT_CACHE / "pep"
    db_dir = OUT_CACHE / "db"
    blast_dir = OUT_CACHE / "blast"
    coll_dir = OUT_CACHE / "coll"
    for d in (beds_dir, pep_dir, db_dir, blast_dir, coll_dir):
        d.mkdir(parents=True, exist_ok=True)

    if args.dedup_isoforms:
        dedup_beds = OUT_CACHE / "beds_dedup"
        dedup_coll = OUT_CACHE / "coll_dedup"
        dedup_beds.mkdir(parents=True, exist_ok=True)
        dedup_coll.mkdir(parents=True, exist_ok=True)
        print("Deduplicating overlapping same-strand isoforms across all 19 BEDs...")
        for sp in ALL_19:
            in_bed = beds_dir / f"{sp}.bed"
            out_bed = dedup_beds / f"{sp}.bed"
            pep_fa = pep_dir / f"{sp}.pep.fa"
            pep_lens = _read_plain_pep_lengths(pep_fa) if pep_fa.exists() else {}
            n_chr, n_in, n_out = _deduplicate_bed_isoforms(in_bed, pep_lens, out_bed)
            print(f"  {sp:28s} chr={n_chr:2d} {n_in:6d} -> {n_out:6d} (-{n_in - n_out:5d})")

        blast_dirs = [blast_dir, OLD_CACHE / "blast"]
        all_pairs = [(ALL_19[i], ALL_19[j]) for i in range(len(ALL_19)) for j in range(i, len(ALL_19))]
        py = sys.executable

        def run_dedup_coll(pair: tuple[str, str]) -> tuple[str, str]:
            g1, g2 = pair
            found = _find_cached_blast(g1, g2, blast_dirs)
            if found is None:
                raise FileNotFoundError(f"missing cached BLAST for {g1} x {g2}")
            blast_tsv, qg, tg = found
            out_coll = dedup_coll / f"{qg}__{tg}.coll"
            out_prefix = dedup_coll / f"{qg}__{tg}"
            if not out_coll.exists() or out_coll.stat().st_size == 0:
                cmd = [
                    py, "-m", "pancake.cli", "coll",
                    "--bed", str(dedup_beds / f"{qg}.bed"),
                ]
                if qg != tg:
                    cmd.extend(["--bed2", str(dedup_beds / f"{tg}.bed")])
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
        with ThreadPoolExecutor(max_workers=12) as ex:
            futs = [ex.submit(run_dedup_coll, p) for p in all_pairs]
            for fut in as_completed(futs):
                fut.result()
                done += 1
                if done % 20 == 0 or done == len(all_pairs):
                    print(f"  pancake coll (dedup): {done}/{len(all_pairs)}", flush=True)
        print(f"Deduplicated panel preparation complete: {dedup_beds}, {dedup_coll}")
        return

    # 1. Symlink original 11 BEDs, DBs, peps, and existing 66 coll files
    for sp in ORIG_11:
        src_bed = (OLD_CACHE / "beds_main" / f"{sp}.bed").resolve()
        dst_bed = beds_dir / f"{sp}.bed"
        if not dst_bed.exists():
            dst_bed.symlink_to(src_bed)
        src_db = (OLD_CACHE / "db" / f"{sp}.dmnd").resolve()
        dst_db = db_dir / f"{sp}.dmnd"
        if src_db.exists() and not dst_db.exists():
            dst_db.symlink_to(src_db)
        src_pep = (OLD_CACHE / "unpacked" / f"{sp}.faa").resolve()
        dst_pep = pep_dir / f"{sp}.pep.fa"
        if src_pep.exists() and not dst_pep.exists():
            dst_pep.symlink_to(src_pep)

    for p in (OLD_CACHE / "coll").glob("*.coll"):
        dst = coll_dir / p.name
        if not dst.exists():
            dst.symlink_to(p.resolve())

    # 2. Build BEDs, filtered peps, and DIAMOND DBs for NEW_8
    print("Preparing 8 newly added chromosome-level genomes...")
    for sp in NEW_8:
        sp_dir = ACK_RAW / sp
        out_bed = beds_dir / f"{sp}.bed"
        out_pep = pep_dir / f"{sp}.pep.fa"
        out_db = db_dir / f"{sp}.dmnd"
        pep_gz = sp_dir / f"{sp}.pep.gz"
        raw_bed = sp_dir / f"{sp}.bed"
        gff_gz = sp_dir / f"{sp}.gff3.gz"
        if not out_bed.exists():
            pep_lens = _read_pep_ids_and_lengths(pep_gz)
            if raw_bed.is_file():
                n_chr, n_g = _build_bed_from_existing_bed(sp, raw_bed, set(pep_lens), out_bed)
            else:
                n_chr, n_g = _build_bed_from_gff3(sp, gff_gz, pep_lens, out_bed)
            print(f"  {sp:28s} chr={n_chr:2d} genes={n_g:6d}")
        if not out_pep.exists():
            keep_ids = set()
            with out_bed.open(encoding="utf-8") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    keep_ids.add(r["gene_id"])
            n_written = _write_filtered_pep(pep_gz, keep_ids, out_pep)
            print(f"    filtered pep: {n_written}")
        if not out_db.exists():
            subprocess.run(
                ["diamond", "makedb", "--in", str(out_pep), "-d", str(out_db), "--quiet"],
                check=True,
            )

    # 3. Identify missing pairwise coll files among ALL_19 (19*20/2 = 190 pairs)
    missing_pairs: list[tuple[str, str]] = []
    for i, g1 in enumerate(ALL_19):
        for g2 in ALL_19[i:]:
            c1 = coll_dir / f"{g1}__{g2}.coll"
            c2 = coll_dir / f"{g2}__{g1}.coll"
            if not c1.exists() and not c2.exists():
                missing_pairs.append((g1, g2))

    print(f"Total pairs: {len(ALL_19) * (len(ALL_19) + 1) // 2}; incremental pairs to run: {len(missing_pairs)}")

    # 4. Run DIAMOND blastp (24 threads per job or 4 jobs x 6 threads)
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
                    "--threads", "6",
                    "--quiet",
                ],
                check=True,
            )
        return pair

    if missing_pairs:
        done = 0
        with ThreadPoolExecutor(max_workers=4) as ex:
            futs = [ex.submit(run_blast, p) for p in missing_pairs]
            for fut in as_completed(futs):
                fut.result()
                done += 1
                if done % 20 == 0 or done == len(missing_pairs):
                    print(f"  DIAMOND blastp: {done}/{len(missing_pairs)}")

    # 5. Run pancake coll --impl power3 --repeat-number 10
    py = sys.executable

    def run_coll(pair: tuple[str, str]) -> tuple[str, str]:
        g1, g2 = pair
        out_coll = coll_dir / f"{g1}__{g2}.coll"
        out_prefix = coll_dir / f"{g1}__{g2}"
        if not out_coll.exists() or out_coll.stat().st_size == 0:
            blast_tsv = blast_dir / f"{g1}__{g2}.blast"
            cmd = [
                py, "-m", "pancake.cli", "coll",
                "--bed", str(beds_dir / f"{g1}.bed"),
            ]
            if g1 != g2:
                cmd.extend(["--bed2", str(beds_dir / f"{g2}.bed")])
            cmd.extend([
                "--blast-file", str(blast_tsv),
                "--out-prefix", str(out_prefix),
                "--impl", "power3",
                "--repeat-number", "10",
                "-t", "2",
            ])
            subprocess.run(
                cmd,
                check=True,
                stdout=subprocess.DEVNULL,
            )
        return pair

    if missing_pairs:
        done = 0
        with ThreadPoolExecutor(max_workers=12) as ex:
            futs = [ex.submit(run_coll, p) for p in missing_pairs]
            for fut in as_completed(futs):
                fut.result()
                done += 1
                if done % 20 == 0 or done == len(missing_pairs):
                    print(f"  pancake coll: {done}/{len(missing_pairs)}")

    print("Panel preparation complete!")


if __name__ == "__main__":
    main()
