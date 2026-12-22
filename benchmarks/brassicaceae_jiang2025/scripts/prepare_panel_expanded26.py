#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Prepare the second expanded (Plan A, 26-genome) Brassicaceae benchmark panel.

Keeps the frozen 19-genome cache (`beds_dedup/`, `coll_dedup/`) untouched and writes
all Plan A inputs under `data/_cache/brassicaceae_jiang2025/expanded26/`:
- Reuses 16 unchanged species (BEDs, filtered PEPs, DIAMOND DBs, and 136 dedup `.coll` pairs).
- Upgrades 3 species to chromosome-level full genomes:
  * Eutrema_salsugineum   -> GWHCBIY00000000 (7 chrs, exact Jiang esa1s)
  * Cardamine_hirsuta     -> Ensembl GCA_963555745.1 (8 chrs, exact Jiang chi2s)
  * Erysimum_cheiranthoides -> full_ECHE2.0 (8 chrs, 29.9k genes)
- Adds 7 chromosome-level species:
  * Schrenkiella_parvula  -> PGDD Schpa v2.2 (7 chrs)
  * Draba_nivalis         -> PGDD Drani (8 LGs)
  * Heliophila_variabilis -> Jiang reference hva1s (11 chrs, mesopolyploid)
  * Crucihimalaya_wallichii -> ACK_RAW bed+pep (8 chrs, cwa1s)
  * Arabidopsis_arenosa   -> ACK_RAW GCA_905216605.1 gff3+pep (8 chrs)
  * Boechera_divaricarpa  -> ACK_RAW bdi1s gff+pep (7 chrs)
  * Camelina_laxa         -> ACK_RAW cla2s bed+pep (6 chrs; avoids stale gff3.gz)
- Runs only the 215 incremental DIAMOND blastp + `pancake coll` pairs.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import os
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
ACK_RAW = REPO / "data" / "ACK_RAW"
BASE_CACHE = REPO / "data" / "_cache" / "brassicaceae_jiang2025"
OUT_CACHE = BASE_CACHE / "expanded26"
JIANG_REF = BASE_CACHE / "jiang2025_reference"

UNCHANGED_16 = [
    "Aethionema_arabicum",
    "Arabidopsis_halleri",
    "Arabidopsis_lyrata",
    "Arabidopsis_thaliana",
    "Arabis_alpina",
    "Boechera_stricta",
    "Camelina_hispida",
    "Camelina_neglecta",
    "Capsella_rubella",
    "Crucihimalaya_lasiocarpa",
    "Gynandropsis_gynandra",
    "Isatis_indigotica",
    "Megadenia_pygmaea",
    "Meniocus_linifolius",
    "Tetracme_quadricornis",
    "Thlaspi_arvense",
]

UPGRADED_3 = [
    "Cardamine_hirsuta",
    "Erysimum_cheiranthoides",
    "Eutrema_salsugineum",
]

ADDED_7 = [
    "Arabidopsis_arenosa",
    "Boechera_divaricarpa",
    "Camelina_laxa",
    "Crucihimalaya_wallichii",
    "Draba_nivalis",
    "Heliophila_variabilis",
    "Schrenkiella_parvula",
]

FRESH_10 = sorted(UPGRADED_3 + ADDED_7)
ALL_26 = sorted(UNCHANGED_16 + FRESH_10)


def _open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("rt", encoding="utf-8", errors="replace")


def _read_pep_lengths(pep_path: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    cur_id: str | None = None
    cur_len = 0
    with _open_text(pep_path) as fh:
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


def _parse_attrs(attr_str: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in attr_str.strip().split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
    return out


def _write_bed(
    by_chr: dict[str, list[tuple[int, int, str, str]]],
    out_bed: Path,
    min_genes: int = 500,
) -> tuple[int, int]:
    kept = {}
    for c, rows in by_chr.items():
        if len(rows) >= min_genes:
            cname = f"chr{c}" if c.isdigit() else c
            kept[cname] = rows
    total = 0
    with out_bed.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["chr", "gene_id", "start", "end", "strand", "order"])
        for chrom in sorted(kept):
            rows = sorted(kept[chrom], key=lambda x: (x[0], x[1], x[2]))
            for idx, (s, e, gid, strand) in enumerate(rows, start=1):
                w.writerow([chrom, gid, s, e, strand, idx])
                total += 1
    return len(kept), total


def _build_bed_from_bed_like(
    raw_path: Path,
    pep_ids: set[str],
    out_bed: Path,
    min_genes: int = 500,
) -> tuple[int, int]:
    """Parse 5/6/7-column BED or WGDI-GFF (chr, gene_id, start, end, strand, ...)."""
    by_chr: dict[str, list[tuple[int, int, str, str]]] = defaultdict(list)
    seen: set[str] = set()
    with _open_text(raw_path) as fh:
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
    return _write_bed(by_chr, out_bed, min_genes=min_genes)


def _build_bed_from_gff3(
    gff_path: Path,
    pep_lens: dict[str, int],
    out_bed: Path,
    mode: str,
    min_genes: int = 500,
) -> tuple[int, int]:
    """Extract longest representative protein per gene locus from GFF3."""
    pep_nov = {pid.split(".")[0]: pid for pid in pep_lens}
    pid_spans: dict[str, list] = {}
    rna_to_gene: dict[str, str] = {}

    with _open_text(gff_path) as fh:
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
                if mode == "mrna_id" and rid in pep_lens:
                    pid_spans[rid] = [chrom, s, e, strand, par]
            elif ftype == "CDS" and mode != "mrna_id":
                attrs = _parse_attrs(attr_s)
                if mode == "gwh":
                    pid = attrs.get("Protein_Accession", "")
                elif mode == "ensembl":
                    raw_pid = attrs.get("protein_id", "")
                    ver = attrs.get("version", "")
                    cand = f"{raw_pid}.{ver}" if ver else raw_pid
                    pid = cand if cand in pep_lens else pep_nov.get(raw_pid, "")
                else:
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
    return _write_bed(by_chr, out_bed, min_genes=min_genes)


def _deduplicate_bed_isoforms(
    in_bed: Path,
    pep_lens: dict[str, int],
    out_bed: Path,
) -> tuple[int, int, int]:
    """Collapse overlapping same-strand isoforms per chromosome to 1 longest representative."""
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


def _write_filtered_pep(pep_path: Path, keep_ids: set[str], out_fa: Path) -> int:
    n = 0
    keep = False
    written: set[str] = set()
    with _open_text(pep_path) as fin, out_fa.open("w", encoding="utf-8") as fout:
        for line in fin:
            if line.startswith(">"):
                gid = line[1:].strip().split()[0]
                keep = (gid in keep_ids) and (gid not in written)
                if keep:
                    written.add(gid)
                    fout.write(f">{gid}\n")
                    n += 1
            elif keep:
                # Replace '.' stop markers (e.g. Erysimum full_ECHE2.0) with standard '*'
                seq = line.strip().replace(".", "*")
                if seq:
                    fout.write(seq + "\n")
    return n


FRESH_SOURCES: dict[str, tuple[str, Path, Path]] = {
    # 3 upgraded full-genome replacements
    "Eutrema_salsugineum": (
        "gff3_gwh",
        ACK_RAW / "Eutrema_salsugineum" / "GWHCBIY00000000" / "GWHCBIY00000000.gff.gz",
        ACK_RAW / "Eutrema_salsugineum" / "GWHCBIY00000000" / "GWHCBIY00000000.Protein.faa.gz",
    ),
    "Cardamine_hirsuta": (
        "gff3_ensembl",
        ACK_RAW / "Cardamine_hirsuta" / "Ensembl_GCA_963555745.1" / "Cardamine_hirsuta.GCA_963555745.1.gff3.gz",
        ACK_RAW / "Cardamine_hirsuta" / "Ensembl_GCA_963555745.1" / "Cardamine_hirsuta.GCA_963555745.1.pep.gz",
    ),
    "Erysimum_cheiranthoides": (
        "gff3_mrna_id",
        ACK_RAW / "Erysimum_cheiranthoides" / "full_ECHE2.0" / "Erysimum_cheiranthoides.gff3.gz",
        ACK_RAW / "Erysimum_cheiranthoides" / "full_ECHE2.0" / "Erysimum_cheiranthoides.full.pep.gz",
    ),
    # 7 chromosome-level additions
    "Schrenkiella_parvula": (
        "bed_like",
        ACK_RAW / "Schrenkiella_parvula" / "PGDD_Schpa_v22" / "Schpa.bed",
        ACK_RAW / "Schrenkiella_parvula" / "PGDD_Schpa_v22" / "Schpa.pep.gz",
    ),
    "Draba_nivalis": (
        "bed_like",
        ACK_RAW / "Draba_nivalis" / "PGDD_Drani" / "Drani.bed",
        ACK_RAW / "Draba_nivalis" / "PGDD_Drani" / "Drani.pep.gz",
    ),
    "Heliophila_variabilis": (
        "bed_like",
        JIANG_REF / "genomes" / "hva1s.gff",
        JIANG_REF / "genomes" / "hva1s.pep.fa",
    ),
    "Crucihimalaya_wallichii": (
        "bed_like",
        ACK_RAW / "Crucihimalaya_wallichii" / "Crucihimalaya_wallichii.bed",
        ACK_RAW / "Crucihimalaya_wallichii" / "Crucihimalaya_wallichii.pep.gz",
    ),
    "Arabidopsis_arenosa": (
        "gff3_cds",
        ACK_RAW / "Arabidopsis_arenosa" / "Arabidopsis_arenosa.gff3.gz",
        ACK_RAW / "Arabidopsis_arenosa" / "Arabidopsis_arenosa.pep.gz",
    ),
    "Boechera_divaricarpa": (
        "bed_like",
        ACK_RAW / "Boechera_divaricarpa" / "Boechera_divaricarpa.gff3.gz",
        ACK_RAW / "Boechera_divaricarpa" / "Boechera_divaricarpa.pep.gz",
    ),
    "Camelina_laxa": (
        "bed_like",
        ACK_RAW / "Camelina_laxa" / "Camelina_laxa.bed",
        ACK_RAW / "Camelina_laxa" / "Camelina_laxa.pep.gz",
    ),
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--stage",
        choices=("inputs", "blast", "coll", "all"),
        default="all",
        help="Run only input prep, DIAMOND blastp, pancake coll, or all stages.",
    )
    parser.add_argument("--blast-workers", type=int, default=4)
    parser.add_argument("--blast-threads", type=int, default=6)
    parser.add_argument("--coll-workers", type=int, default=12)
    args = parser.parse_args()

    beds_raw = OUT_CACHE / "beds_raw"
    beds_dedup = OUT_CACHE / "beds_dedup"
    pep_dir = OUT_CACHE / "pep"
    db_dir = OUT_CACHE / "db"
    blast_dir = OUT_CACHE / "blast"
    coll_dir = OUT_CACHE / "coll_dedup"
    for d in (beds_raw, beds_dedup, pep_dir, db_dir, blast_dir, coll_dir):
        d.mkdir(parents=True, exist_ok=True)

    # 1. Symlink 16 unchanged species (beds_raw, beds_dedup, pep, db) and their 136 coll_dedup pairs
    print(f"Linking {len(UNCHANGED_16)} unchanged species from frozen 19-genome cache...", flush=True)
    for sp in UNCHANGED_16:
        for src, dst in [
            (BASE_CACHE / "beds" / f"{sp}.bed", beds_raw / f"{sp}.bed"),
            (BASE_CACHE / "beds_dedup" / f"{sp}.bed", beds_dedup / f"{sp}.bed"),
            (BASE_CACHE / "pep" / f"{sp}.pep.fa", pep_dir / f"{sp}.pep.fa"),
            (BASE_CACHE / "db" / f"{sp}.dmnd", db_dir / f"{sp}.dmnd"),
        ]:
            if not src.exists():
                raise FileNotFoundError(f"missing frozen asset: {src}")
            if not dst.exists() and not dst.is_symlink():
                dst.symlink_to(src.resolve())

    reused_coll = 0
    for i, g1 in enumerate(UNCHANGED_16):
        for g2 in UNCHANGED_16[i:]:
            c1 = BASE_CACHE / "coll_dedup" / f"{g1}__{g2}.coll"
            c2 = BASE_CACHE / "coll_dedup" / f"{g2}__{g1}.coll"
            src = c1 if c1.exists() else c2
            if not src.exists():
                raise FileNotFoundError(f"missing frozen coll_dedup pair: {g1} x {g2}")
            dst = coll_dir / src.name
            if not dst.exists() and not dst.is_symlink():
                dst.symlink_to(src.resolve())
            reused_coll += 1
    print(f"  Reused {reused_coll} frozen dedup .coll pairs.", flush=True)

    # 2. Build raw BED, dedup BED, filtered PEP, and DIAMOND DB for the 10 upgraded/added species
    print(f"Preparing {len(FRESH_10)} upgraded/added chromosome-level species...", flush=True)
    for sp in FRESH_10:
        kind, ann_path, pep_path = FRESH_SOURCES[sp]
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
                n_chr, n_raw = _build_bed_from_bed_like(ann_path, set(pep_lens), raw_bed, min_genes=500)
            elif kind == "gff3_gwh":
                n_chr, n_raw = _build_bed_from_gff3(ann_path, pep_lens, raw_bed, mode="gwh", min_genes=500)
            elif kind == "gff3_ensembl":
                n_chr, n_raw = _build_bed_from_gff3(ann_path, pep_lens, raw_bed, mode="ensembl", min_genes=500)
            elif kind == "gff3_mrna_id":
                n_chr, n_raw = _build_bed_from_gff3(ann_path, pep_lens, raw_bed, mode="mrna_id", min_genes=500)
            elif kind == "gff3_cds":
                n_chr, n_raw = _build_bed_from_gff3(ann_path, pep_lens, raw_bed, mode="cds", min_genes=500)
            else:
                raise ValueError(f"unknown kind: {kind}")
            n_chr_d, n_in_d, n_out_d = _deduplicate_bed_isoforms(raw_bed, pep_lens, dedup_bed)
            print(
                f"  {sp:26s} chrs={n_chr_d:2d} raw={n_raw:6d} -> dedup={n_out_d:6d} (-{n_in_d - n_out_d:5d})",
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

    if args.stage == "inputs":
        print("Input BED/PEP preparation complete!")
        return

    # 3. Identify incremental pairs (all 351 pairs minus the 136 already symlinked)
    missing_pairs: list[tuple[str, str]] = []
    for i, g1 in enumerate(ALL_26):
        for g2 in ALL_26[i:]:
            c1 = coll_dir / f"{g1}__{g2}.coll"
            c2 = coll_dir / f"{g2}__{g1}.coll"
            if not c1.exists() and not c2.exists():
                missing_pairs.append((g1, g2))

    total_pairs = len(ALL_26) * (len(ALL_26) + 1) // 2
    print(
        f"Total pairs: {total_pairs}; reused: {total_pairs - len(missing_pairs)}; "
        f"incremental pairs to run: {len(missing_pairs)}",
        flush=True,
    )

    # 4. Run DIAMOND blastp for missing pairs
    if args.stage in ("blast", "all") and missing_pairs:
        # Ensure all DBs exist first
        for sp in FRESH_10:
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

    print(f"Expanded 26-genome panel ready: {OUT_CACHE}", flush=True)


if __name__ == "__main__":
    main()
