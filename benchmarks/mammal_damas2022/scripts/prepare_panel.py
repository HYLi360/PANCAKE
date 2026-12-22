#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Prepare deduplicated nuclear-chromosome / scaffold BEDs, cleaned proteomes,
gene-symbol crosswalks, and per-species metadata in ``shared_vertebrates/``
for the 34-genome Damas et al. (2022) mammalian + outgroup panel.

Follows shared vertebrate cache spec (#11/#15/#17):
- BED header & order: ``chr  gene_id  start  end  strand  order`` (1-based order,
  literal text chromosome & gene labels per AGENTS.md Rule #8).
- Chromosome-level assemblies: map ``assembled-molecule`` nuclear seqids via
  ``assembly_report.txt`` (dropping MT and unplaced/unlocalized scaffolds).
- Scaffold-level assemblies: keep scaffolds with >= 5 protein-coding genes.
- Atomic ``.tmp`` -> ``os.replace`` writes for every shared file.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path


def _portable_path(path: Path | str) -> str:
    if not str(path):
        return ""
    p = Path(path)
    root = _resolve_data_root().resolve()
    try:
        return p.resolve().relative_to(root).as_posix()
    except ValueError:
        return str(p)


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

BENCH = Path(__file__).resolve().parents[1]
INPUTS = BENCH / "inputs"
SHARED = Path(os.environ.get("SHARED_VERTEBRATES", str(_resolve_data_root() / "shared_vertebrates"))).expanduser()
MAMMAL_CACHE = Path(os.environ.get("MAMMAL_CACHE_ROOT", str(_resolve_data_root() / "mammal_damas2022"))).expanduser()
MIN_SCAFFOLD_GENES = 5


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + f".tmp.{os.getpid()}")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def _parse_attrs(attr_str: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in attr_str.strip().split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
    return out


def _parse_assembly_report(report_path: Path, assembly_level: str) -> tuple[dict[str, str], bool]:
    """Parse NCBI assembly_report.txt.

    Returns (seqid_to_canonical_chr, is_chr_level).
    For chromosome-level assemblies, maps RefSeq & GenBank accessions of nuclear
    ``assembled-molecule`` entries to canonical chromosome label (literal text).
    For scaffold-level assemblies, excludes MT/organellar seqids and returns empty
    chr map (caller uses raw seqid filtered by >= MIN_SCAFFOLD_GENES).
    """
    chr_map: dict[str, str] = {}
    mt_seqids: set[str] = set()
    with report_path.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 7:
                continue
            seq_name = parts[0].strip()
            seq_role = parts[1].strip().lower()
            assigned_mol = parts[2].strip()
            loc_type = parts[3].strip().lower()
            gb_acc = parts[4].strip()
            rs_acc = parts[6].strip()

            is_mt = (
                assigned_mol.upper() in {"MT", "M", "CHRM", "MITOCHONDRION"}
                or "mitochondr" in loc_type
                or "non-nuclear" in loc_type
            )
            if is_mt:
                for acc in (rs_acc, gb_acc, seq_name):
                    if acc and acc != "na":
                        mt_seqids.add(acc)
                continue

            if seq_role == "assembled-molecule":
                label = assigned_mol if assigned_mol and assigned_mol.lower() != "na" else seq_name
                if label.lower().startswith("chr"):
                    label = label[3:]
                for acc in (rs_acc, gb_acc):
                    if acc and acc != "na":
                        chr_map[acc] = str(label)

    use_chr_map = (assembly_level.lower() in {"chromosome", "complete genome"}) and len(chr_map) >= 4
    return (chr_map if use_chr_map else {"__MT__": ",".join(sorted(mt_seqids))}), use_chr_map


def _read_proteins(faa_gz: Path) -> tuple[dict[str, str], dict[str, int]]:
    seqs: dict[str, list[str]] = {}
    cur_id: str | None = None
    with gzip.open(faa_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                raw_id = line[1:].strip().split()[0]
                cur_id = raw_id
                seqs[cur_id] = []
            elif cur_id is not None:
                seqs[cur_id].append(line.strip())
    cleaned: dict[str, str] = {}
    lens: dict[str, int] = {}
    for k, parts in seqs.items():
        s = "".join(parts).rstrip(".*").replace(".", "*")
        if not s:
            s = "X"
        cleaned[k] = s
        lens[k] = len(s.replace("*", ""))
    return cleaned, lens


def process_species(rec: dict, force: bool = False) -> dict:
    sp = rec["label"]
    bed_path = SHARED / "beds" / f"{sp}.bed"
    faa_path = SHARED / "proteomes" / f"{sp}.faa"
    gmap_path = SHARED / "gene_maps" / f"{sp}.tsv"
    meta_path = SHARED / "meta" / f"{sp}.json"
    if (
        not force
        and bed_path.is_file() and bed_path.stat().st_size > 0
        and faa_path.is_file() and faa_path.stat().st_size > 0
        and gmap_path.is_file() and gmap_path.stat().st_size > 0
        and meta_path.is_file() and meta_path.stat().st_size > 0
    ):
        cached = json.loads(meta_path.read_text(encoding="utf-8"))
        # Normalize keys across shared vertebrate owners without overwriting their meta file
        chrs = set()
        n_genes = 0
        with bed_path.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                chrs.add(r["chr"])
                n_genes += 1
        is_chr = cached.get("is_chr_level")
        if is_chr is None:
            is_chr = rec.get("assembly_level", "").lower() in {"chromosome", "complete genome"}
        return {
            "label": sp,
            "common": rec["common"],
            "order": rec["order"],
            "accession": rec["accession"],
            "assembly_name": rec["assembly_name"],
            "assembly_level": rec["assembly_level"],
            "is_chr_level": bool(is_chr),
            "paper_species": rec["paper_species"],
            "paper_assembly": rec["paper_assembly"],
            "paper_2n": rec["paper_2n"],
            "n_chr": len(chrs),
            "n_loci_raw": cached.get("n_loci_raw", cached.get("n_gene_loci", n_genes)),
            "n_overlap_collapsed": cached.get("n_overlap_collapsed", 0),
            "n_genes": n_genes,
            "bed": str(bed_path),
            "protein": str(faa_path),
            "gene_map": str(gmap_path),
            "owner": cached.get("owner", "shared"),
        }

    gff_gz = Path(rec["gff_path"])
    faa_gz = Path(rec["faa_path"])
    rep_path = Path(rec["report_path"])
    asm_level = rec.get("assembly_level", "")

    chr_map, is_chr_level = _parse_assembly_report(rep_path, asm_level)
    mt_set = set()
    if not is_chr_level:
        mt_str = chr_map.get("__MT__", "")
        mt_set = set(mt_str.split(",")) if mt_str else set()

    seqs, pep_lens = _read_proteins(faa_gz)

    # Stream GFF3: collect gene spans, transcript->gene parent links, and CDS protein_id->parent links
    gene_info: dict[str, tuple[str, int, int, str, str, str]] = {}  # gid -> (chrom, s, e, strand, symbol, raw_seqid)
    tx_to_gene: dict[str, str] = {}
    # (chrom, gene_key) -> set of protein_ids, plus fallback span from CDS if gene feature absent
    gene_prots: dict[str, set[str]] = defaultdict(set)
    cds_spans: dict[str, list] = {}  # prot_id -> [chrom, min_s, max_e, strand, symbol, raw_seqid]

    with gzip.open(gff_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            raw_seqid = parts[0]
            if is_chr_level:
                chrom = chr_map.get(raw_seqid)
                if chrom is None:
                    continue
            else:
                if raw_seqid in mt_set:
                    continue
                chrom = raw_seqid

            ftype = parts[2]
            if ftype == "gene":
                attrs = _parse_attrs(parts[8])
                gid = attrs.get("ID", "")
                if gid:
                    sym = attrs.get("Name") or attrs.get("gene") or gid
                    s, e = int(parts[3]), int(parts[4])
                    strand = parts[6] if parts[6] in {"+", "-"} else "+"
                    gene_info[gid] = (chrom, s, e, strand, sym, raw_seqid)
            elif ftype in {"mRNA", "transcript", "V_gene_segment", "C_gene_segment", "J_gene_segment", "D_gene_segment"}:
                attrs = _parse_attrs(parts[8])
                tid = attrs.get("ID", "")
                parent = attrs.get("Parent", "")
                if tid and parent:
                    tx_to_gene[tid] = parent.split(",")[0]
            elif ftype == "CDS":
                attrs = _parse_attrs(parts[8])
                pid = attrs.get("protein_id") or attrs.get("Name") or ""
                if not pid or pid not in pep_lens:
                    continue
                parent = attrs.get("Parent", "").split(",")[0]
                gkey = tx_to_gene.get(parent, parent)
                if gkey not in gene_info:
                    gname = attrs.get("gene", "")
                    if gname:
                        gkey = f"{chrom}::{gname}"
                    else:
                        gkey = f"{chrom}::{gkey or pid}"
                gene_prots[gkey].add(pid)
                s, e = int(parts[3]), int(parts[4])
                strand = parts[6] if parts[6] in {"+", "-"} else "+"
                sym = attrs.get("gene") or pid
                if pid not in cds_spans:
                    cds_spans[pid] = [chrom, s, e, strand, sym, raw_seqid]
                else:
                    if s < cds_spans[pid][1]:
                        cds_spans[pid][1] = s
                    if e > cds_spans[pid][2]:
                        cds_spans[pid][2] = e

    # Choose 1 longest representative protein per gene locus
    # best_by_locus: list of (chrom, s, e, strand, pid, sym, raw_seqid, plen)
    by_chr_strand: dict[tuple[str, str], list[tuple[int, int, int, str, str, str]]] = defaultdict(list)
    n_loci = 0
    for gkey, pids in gene_prots.items():
        best_pid = max(pids, key=lambda p: (pep_lens[p], p))
        plen = pep_lens[best_pid]
        if gkey in gene_info:
            chrom, s, e, strand, sym, raw_seqid = gene_info[gkey]
        else:
            chrom, s, e, strand, sym, raw_seqid = cds_spans[best_pid]
        n_loci += 1
        by_chr_strand[(chrom, strand)].append((s, e, plen, best_pid, sym, raw_seqid))

    # Collapse overlapping same-strand gene loci on the same chromosome/scaffold to longest protein
    by_chr: dict[str, list[tuple[int, int, str, str, str, str]]] = defaultdict(list)
    n_collapsed = 0
    for (chrom, strand), items in by_chr_strand.items():
        items.sort(key=lambda x: (x[0], x[1], x[3]))
        cur_end = -1
        cluster: list[tuple[int, int, str, int, int, str, str]] = []
        for s, e, plen, pid, sym, raw_seqid in items:
            if not cluster or s < cur_end:
                cluster.append((plen, e - s, pid, s, e, sym, raw_seqid))
                cur_end = max(cur_end, e)
            else:
                n_collapsed += len(cluster) - 1
                _, _, b_pid, b_s, b_e, b_sym, b_seq = max(cluster, key=lambda x: (x[0], x[1], x[2]))
                by_chr[chrom].append((b_s, b_e, b_pid, strand, b_sym, b_seq))
                cluster = [(plen, e - s, pid, s, e, sym, raw_seqid)]
                cur_end = e
        if cluster:
            n_collapsed += len(cluster) - 1
            _, _, b_pid, b_s, b_e, b_sym, b_seq = max(cluster, key=lambda x: (x[0], x[1], x[2]))
            by_chr[chrom].append((b_s, b_e, b_pid, strand, b_sym, b_seq))

    # For scaffold-level assemblies, keep scaffolds with >= MIN_SCAFFOLD_GENES protein-coding genes
    n_scaff_dropped = 0
    n_genes_scaff_dropped = 0
    if not is_chr_level:
        filtered: dict[str, list] = {}
        for chrom, rows in by_chr.items():
            if len(rows) >= MIN_SCAFFOLD_GENES:
                filtered[chrom] = rows
            else:
                n_scaff_dropped += 1
                n_genes_scaff_dropped += len(rows)
        by_chr = filtered

    # Deduplicate any protein_id that somehow appeared twice across chromosomes
    seen_pids: set[str] = set()
    final_by_chr: dict[str, list[tuple[int, int, str, str, str, str]]] = {}
    for chrom in sorted(by_chr):
        rows = sorted(by_chr[chrom], key=lambda x: (x[0], x[1], x[2]))
        kept = []
        for row in rows:
            if row[2] in seen_pids:
                continue
            seen_pids.add(row[2])
            kept.append(row)
        if kept:
            final_by_chr[chrom] = kept

    # Build BED, FAA, and gene_map contents
    bed_lines = ["chr\tgene_id\tstart\tend\tstrand\torder\n"]
    gmap_lines = ["gene_id\tgene_symbol\tchr\tstart\tend\tstrand\tseqid\n"]
    faa_lines: list[str] = []
    n_genes_final = 0

    for chrom in sorted(final_by_chr):
        for order, (s, e, pid, strand, sym, raw_seqid) in enumerate(final_by_chr[chrom], start=1):
            bed_lines.append(f"{chrom}\t{pid}\t{s}\t{e}\t{strand}\t{order}\n")
            gmap_lines.append(f"{pid}\t{sym}\t{chrom}\t{s}\t{e}\t{strand}\t{raw_seqid}\n")
            seq = seqs[pid]
            faa_lines.append(f">{pid}\n")
            for i in range(0, len(seq), 80):
                faa_lines.append(seq[i : i + 80] + "\n")
            n_genes_final += 1

    bed_path = SHARED / "beds" / f"{sp}.bed"
    faa_path = SHARED / "proteomes" / f"{sp}.faa"
    gmap_path = SHARED / "gene_maps" / f"{sp}.tsv"
    meta_path = SHARED / "meta" / f"{sp}.json"

    _atomic_write_text(bed_path, "".join(bed_lines))
    _atomic_write_text(faa_path, "".join(faa_lines))
    _atomic_write_text(gmap_path, "".join(gmap_lines))

    meta = {
        "label": sp,
        "common": rec["common"],
        "order": rec["order"],
        "accession": rec["accession"],
        "assembly_name": rec["assembly_name"],
        "assembly_level": rec["assembly_level"],
        "is_chr_level": is_chr_level,
        "paper_species": rec["paper_species"],
        "paper_assembly": rec["paper_assembly"],
        "paper_2n": rec["paper_2n"],
        "n_chr": len(final_by_chr),
        "n_loci_raw": n_loci,
        "n_overlap_collapsed": n_collapsed,
        "n_scaff_dropped": n_scaff_dropped,
        "n_genes_scaff_dropped": n_genes_scaff_dropped,
        "n_genes": n_genes_final,
        "bed": str(bed_path),
        "protein": str(faa_path),
        "gene_map": str(gmap_path),
        "owner": "mammal",
    }
    _atomic_write_text(meta_path, json.dumps(meta, indent=2) + "\n")
    return meta


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)

    manifest = json.loads((MAMMAL_CACHE / "download_manifest.json").read_text(encoding="utf-8"))
    results: list[dict] = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = {pool.submit(process_species, rec, args.force): sp for sp, rec in manifest.items()}
        for idx, fut in enumerate(as_completed(futs), start=1):
            sp = futs[fut]
            meta = fut.result()
            results.append(meta)
            print(
                f"[{idx:2d}/{len(manifest)}] {sp:26s} | {'CHR' if meta['is_chr_level'] else 'SCF'} "
                f"n_seq={meta['n_chr']:4d} | loci={meta['n_loci_raw']:5d} | "
                f"collapsed={meta['n_overlap_collapsed']:4d} | final={meta['n_genes']:5d}",
                flush=True,
            )

    results.sort(key=lambda r: r["label"])
    for r in results:
        for col in ("bed", "protein", "gene_map"):
            if r.get(col):
                r[col] = _portable_path(r[col])
    INPUTS.mkdir(parents=True, exist_ok=True)
    fields = [
        "label", "common", "order", "accession", "assembly_name", "assembly_level",
        "is_chr_level", "paper_species", "paper_assembly", "paper_2n",
        "n_chr", "n_genes", "bed", "protein", "gene_map",
    ]
    with (INPUTS / "panel_genomes.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(results)
    print(f"Prepared {len(results)} genomes -> {INPUTS / 'panel_genomes.tsv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
