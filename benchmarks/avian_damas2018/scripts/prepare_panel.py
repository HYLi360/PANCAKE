#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Prepare canonical PANCAKE BEDs, cleaned proteomes, gene_maps, and metadata
for the 20-species Damas et al. (2018) avian ancestral karyotype benchmark.

Adheres strictly to:
- AGENTS.md Rule #8 (chromosome and gene labels are literal text)
- Shared vertebrate cache spec (#11/#13/#14/#15/#17):
  * BED header: chr, gene_id, start, end, strand, order (0-based half-open, 1-based order)
  * Chromosome-level assemblies: map assembled-molecule Chromosome seqids via
    assembly_report.txt (drop MT and unplaced/unlocalized scaffolds)
  * Scaffold-level assemblies: keep non-MT scaffolds with >=5 protein-coding genes
  * Longest representative protein_id per gene locus; overlapping same-strand
    loci collapsed to 1 longest representative
  * Atomic .tmp -> os.replace writes
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import sys
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote

sys.path.insert(0, str(Path(__file__).resolve().parent))
import download_genomes as dg  # noqa: E402

BENCH = Path(__file__).resolve().parents[1]
INPUTS = BENCH / "inputs"
AVIAN_CACHE = dg.AVIAN_CACHE
SHARED_CACHE = dg.SHARED_CACHE

MIN_SCAFFOLD_GENES = 5


def _portable_path(path: Path | str) -> str:
    if not str(path):
        return ""
    p = Path(path)
    try:
        return p.resolve().relative_to(dg.STORAGE_ROOT.resolve()).as_posix()
    except ValueError:
        return str(p)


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
            out[k] = unquote(v)
    return out


def _parse_assembly_report(
    report_path: Path, assembly_type: str, include_large_unplaced_mbp: float = 0.0
) -> tuple[dict[str, str], dict[str, int]]:
    """Return (seqid -> canonical_label, canonical_label -> seq_len_bp)."""
    seq_map: dict[str, str] = {}
    len_map: dict[str, int] = {}
    for line in report_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line or line.startswith("#"):
            continue
        p = line.split("\t")
        if len(p) < 9:
            continue
        role = p[1].strip()
        assigned_mol = p[2].strip()
        loc_type = p[3].strip()
        gb_acc = p[4].strip()
        rs_acc = p[6].strip()
        seq_len_raw = p[8].strip()
        seq_len = int(seq_len_raw) if seq_len_raw.isdigit() else 0

        if loc_type.lower() == "mitochondrion" or assigned_mol.upper() in {"MT", "MITO", "PLTD"}:
            continue

        if assembly_type == "chromosome":
            if role == "assembled-molecule" and loc_type in {"Chromosome", "Linkage Group"}:
                label = assigned_mol
                for acc in (rs_acc, gb_acc):
                    if acc and acc.lower() != "na":
                        seq_map[acc] = label
                len_map[label] = seq_len
            elif include_large_unplaced_mbp > 0 and seq_len >= int(include_large_unplaced_mbp * 1_000_000):
                acc = rs_acc if (rs_acc and rs_acc.lower() != "na") else gb_acc
                if acc and acc.lower() != "na":
                    seq_map[acc] = acc
                    if gb_acc and gb_acc.lower() != "na":
                        seq_map.setdefault(gb_acc, acc)
                    len_map[acc] = seq_len
        else:
            # Scaffold-level: accept any non-MT scaffold/molecule by its literal RefSeq/GenBank accession
            acc = rs_acc if (rs_acc and rs_acc.lower() != "na") else gb_acc
            if acc and acc.lower() != "na":
                seq_map[acc] = acc
                if gb_acc and gb_acc.lower() != "na":
                    seq_map.setdefault(gb_acc, acc)
                len_map[acc] = seq_len
    return seq_map, len_map


def _read_proteins(pep_gz: Path) -> tuple[dict[str, str], dict[str, int]]:
    seqs: dict[str, list[str]] = {}
    cur_id: str | None = None
    with gzip.open(pep_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                raw_id = line[1:].strip().split()[0]
                cur_id = raw_id
                seqs[cur_id] = []
            elif cur_id is not None:
                seqs[cur_id].append(line.strip())
    joined: dict[str, str] = {}
    lens: dict[str, int] = {}
    for k, v in seqs.items():
        s = "".join(v).rstrip(".*").replace(".", "*")
        if not s:
            s = "X"
        joined[k] = s
        lens[k] = len(s.replace("*", ""))
    return joined, lens


def prepare_species(row: tuple, force: bool = False) -> dict:
    label, common, clade, atype, paper_acc, refseq_acc, ftp_dirname, is_shared = row
    cache_root = SHARED_CACHE if is_shared else AVIAN_CACHE
    out_bed = cache_root / "beds" / f"{label}.bed"
    out_faa = cache_root / "proteomes" / f"{label}.faa"
    out_map = cache_root / "gene_maps" / f"{label}.tsv"
    out_meta = cache_root / "meta" / f"{label}.json"

    if not force and out_bed.is_file() and out_faa.is_file() and out_meta.is_file():
        meta = json.loads(out_meta.read_text(encoding="utf-8"))
        meta["status"] = "cached"
        return meta

    raw_dir = cache_root / "raw" / label
    gff_gz = next(raw_dir.glob("*_genomic.gff.gz"))
    pep_gz = next(raw_dir.glob("*_protein.faa.gz"))
    rep_txt = next(raw_dir.glob("*_assembly_report.txt"))

    # Anolis rAnoCar3.1.pri leaves its 12 microchromosomes (3.5-41 Mbp) as unplaced scaffolds
    unpl_mbp = 2.0 if label == "Anolis_carolinensis" else 0.0
    seq_map, len_map = _parse_assembly_report(rep_txt, atype, include_large_unplaced_mbp=unpl_mbp)
    seqs, pep_lens = _read_proteins(pep_gz)

    # First pass: collect gene & mRNA/transcript hierarchy + CDS protein links
    gene_info: dict[str, tuple[str, int, int, str, str]] = {}  # gff_gene_id -> (seqid, s, e, strand, sym)
    tx_to_gene: dict[str, tuple[str, int, int, str, str]] = {}  # tx_id -> (parent_gene_id, s, e, strand, sym)
    # cds_agg[(seqid, parent_key, prot_id)] = [min_s, max_e, strand, sym]
    cds_agg: dict[tuple[str, str, str], list] = {}

    with gzip.open(gff_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            seqid = parts[0]
            if seqid not in seq_map:
                continue
            ftype = parts[2]
            if ftype not in {"gene", "mRNA", "transcript", "CDS", "V_gene_segment", "C_gene_segment"}:
                continue
            s = int(parts[3]) - 1  # 0-based half-open
            e = int(parts[4])
            strand = parts[6] if parts[6] in {"+", "-"} else "+"
            attrs = _parse_attrs(parts[8])

            if ftype == "gene":
                gid = attrs.get("ID", "")
                sym = attrs.get("gene") or attrs.get("Name") or gid
                if gid:
                    gene_info[gid] = (seqid, s, e, strand, sym)
            elif ftype in {"mRNA", "transcript", "V_gene_segment", "C_gene_segment"}:
                tid = attrs.get("ID", "")
                parent = attrs.get("Parent", tid)
                sym = attrs.get("gene") or attrs.get("Name") or parent
                if tid:
                    tx_to_gene[tid] = (parent, s, e, strand, sym)
            elif ftype == "CDS":
                prot = attrs.get("protein_id") or attrs.get("Name") or ""
                if prot not in pep_lens:
                    continue
                parent_tx = attrs.get("Parent", "")
                sym = attrs.get("gene") or ""
                if parent_tx in tx_to_gene:
                    pgene, tx_s, tx_e, tx_st, tx_sym = tx_to_gene[parent_tx]
                    parent_key = pgene
                    sym = sym or tx_sym
                    if pgene in gene_info:
                        _, gs, ge, gst, gsym = gene_info[pgene]
                        s_use, e_use, st_use, sym = gs, ge, gst, (sym or gsym)
                    else:
                        s_use, e_use, st_use = tx_s, tx_e, tx_st
                elif parent_tx in gene_info:
                    parent_key = parent_tx
                    _, gs, ge, gst, gsym = gene_info[parent_tx]
                    s_use, e_use, st_use, sym = gs, ge, gst, (sym or gsym)
                else:
                    parent_key = sym or parent_tx or prot
                    s_use, e_use, st_use = s, e, strand

                k = (seqid, parent_key, prot)
                rec = cds_agg.get(k)
                if rec is None:
                    cds_agg[k] = [s_use, e_use, st_use, sym or prot]
                else:
                    if s_use < rec[0]:
                        rec[0] = s_use
                    if e_use > rec[1]:
                        rec[1] = e_use

    # Select longest representative protein per (chrom, parent_key)
    best_per_locus: dict[tuple[str, str], tuple[int, int, str, int, int, str, str, str]] = {}
    for (seqid, parent_key, prot), (s, e, strand, sym) in cds_agg.items():
        chrom = seq_map[seqid]
        plen = pep_lens[prot]
        cand = (plen, e - s, prot, s, e, strand, sym, seqid)
        key = (chrom, parent_key)
        prev = best_per_locus.get(key)
        if prev is None or (cand[0], cand[1], cand[2]) > (prev[0], prev[1], prev[2]):
            best_per_locus[key] = cand

    # Collapse overlapping same-strand loci on the same chromosome/scaffold
    by_chr_strand: dict[tuple[str, str], list[tuple[int, int, int, str, str, str]]] = defaultdict(list)
    for (chrom, _pkey), (plen, _span, prot, s, e, strand, sym, seqid) in best_per_locus.items():
        by_chr_strand[(chrom, strand)].append((s, e, plen, prot, sym, seqid))

    by_chr: dict[str, list[tuple[int, int, str, str, str, str]]] = defaultdict(list)
    n_collapsed = 0
    for (chrom, strand), items in by_chr_strand.items():
        items.sort(key=lambda x: (x[0], x[1], x[3]))
        cur_end = -1
        cluster: list[tuple[int, int, str, int, int, str, str]] = []
        for s, e, plen, prot, sym, seqid in items:
            if not cluster or s < cur_end:
                cluster.append((plen, e - s, prot, s, e, sym, seqid))
                cur_end = max(cur_end, e)
            else:
                n_collapsed += len(cluster) - 1
                _, _, best_p, best_s, best_e, best_sym, best_sq = max(cluster, key=lambda x: (x[0], x[1], x[2]))
                by_chr[chrom].append((best_s, best_e, best_p, strand, best_sym, best_sq))
                cluster = [(plen, e - s, prot, s, e, sym, seqid)]
                cur_end = e
        if cluster:
            n_collapsed += len(cluster) - 1
            _, _, best_p, best_s, best_e, best_sym, best_sq = max(cluster, key=lambda x: (x[0], x[1], x[2]))
            by_chr[chrom].append((best_s, best_e, best_p, strand, best_sym, best_sq))

    # Scaffold-level filter: keep scaffolds with >= MIN_SCAFFOLD_GENES
    dropped_scaffolds = 0
    dropped_scaffold_genes = 0
    if atype != "chromosome":
        filtered: dict[str, list] = {}
        for chrom, rows in by_chr.items():
            if len(rows) >= MIN_SCAFFOLD_GENES:
                filtered[chrom] = rows
            else:
                dropped_scaffolds += 1
                dropped_scaffold_genes += len(rows)
        by_chr = filtered

    # Deduplicate any protein_id that somehow appeared on two loci (rare identical paralog/PAR)
    seen_prots: set[str] = set()
    bed_lines = ["chr\tgene_id\tstart\tend\tstrand\torder\n"]
    map_lines = ["gene_id\tgene_symbol\tchr\tstart\tend\tstrand\tseqid\n"]
    kept_ids: list[str] = []
    chr_gene_counts: dict[str, int] = {}

    for chrom in sorted(by_chr):
        rows = sorted(by_chr[chrom], key=lambda x: (x[0], x[1], x[2]))
        order = 0
        for s, e, prot, strand, sym, seqid in rows:
            if prot in seen_prots:
                continue
            seen_prots.add(prot)
            order += 1
            bed_lines.append(f"{chrom}\t{prot}\t{s}\t{e}\t{strand}\t{order}\n")
            map_lines.append(f"{prot}\t{sym}\t{chrom}\t{s}\t{e}\t{strand}\t{seqid}\n")
            kept_ids.append(prot)
        if order > 0:
            chr_gene_counts[chrom] = order

    faa_lines: list[str] = []
    for prot in kept_ids:
        seq = seqs[prot]
        faa_lines.append(f">{prot}\n")
        for i in range(0, len(seq), 80):
            faa_lines.append(seq[i : i + 80] + "\n")

    _atomic_write_text(out_bed, "".join(bed_lines))
    _atomic_write_text(out_faa, "".join(faa_lines))
    _atomic_write_text(out_map, "".join(map_lines))

    meta = {
        "label": label,
        "common_name": common,
        "clade": clade,
        "assembly_type": atype,
        "paper_accession": paper_acc,
        "refseq_accession": refseq_acc,
        "ftp_dirname": ftp_dirname,
        "shared": is_shared,
        "bed": str(out_bed),
        "protein": str(out_faa),
        "gene_map": str(out_map),
        "n_sequences": len(chr_gene_counts),
        "n_genes": len(kept_ids),
        "n_collapsed_overlaps": n_collapsed,
        "dropped_scaffolds": dropped_scaffolds,
        "dropped_scaffold_genes": dropped_scaffold_genes,
        "chr_gene_counts": chr_gene_counts if atype == "chromosome" else {},
        "chr_lengths_bp": {c: len_map.get(c, 0) for c in chr_gene_counts} if atype == "chromosome" else {},
        "status": "ok",
    }
    _atomic_write_text(out_meta, json.dumps(meta, indent=2) + "\n")
    return meta


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--skip-mammal-owned", action="store_true")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)

    panel_rows: list[dict] = []
    for row in dg.SPECIES_TABLE:
        label = row[0]
        is_shared = row[7]
        if args.skip_mammal_owned and label in dg.MAMMAL_OWNED:
            # Check if @mammal has already prepared it in shared_vertebrates
            bed = SHARED_CACHE / "beds" / f"{label}.bed"
            faa = SHARED_CACHE / "proteomes" / f"{label}.faa"
            meta_p = SHARED_CACHE / "meta" / f"{label}.json"
            if bed.is_file() and faa.is_file():
                n_genes = sum(1 for _ in bed.open(encoding="utf-8")) - 1
                chrs = set()
                with bed.open(encoding="utf-8") as fh:
                    next(fh)
                    for ln in fh:
                        chrs.add(ln.split("\t", 1)[0])
                print(f"[prepare] {label:26s} reused_shared seqs={len(chrs):4d} genes={n_genes:5d}", flush=True)
                panel_rows.append({
                    "label": label, "common_name": row[1], "clade": row[2],
                    "assembly_type": row[3], "paper_accession": row[4], "refseq_accession": row[5],
                    "shared": str(is_shared), "n_sequences": len(chrs), "n_genes": n_genes,
                    "bed": _portable_path(bed), "protein": _portable_path(faa),
                })
            else:
                print(f"[prepare] {label:26s} PENDING @mammal in shared_vertebrates/", flush=True)
            continue

        meta = prepare_species(row, force=args.force)
        print(
            f"[prepare] {label:26s} {meta['status']:6s} type={meta['assembly_type']:10s} "
            f"seqs={meta['n_sequences']:4d} genes={meta['n_genes']:5d} "
            f"(collapsed={meta['n_collapsed_overlaps']}, drop_scaff={meta['dropped_scaffolds']})",
            flush=True,
        )
        panel_rows.append({
            "label": label,
            "common_name": row[1],
            "clade": row[2],
            "assembly_type": row[3],
            "paper_accession": row[4],
            "refseq_accession": row[5],
            "shared": str(is_shared),
            "n_sequences": meta["n_sequences"],
            "n_genes": meta["n_genes"],
            "bed": _portable_path(meta["bed"]),
            "protein": _portable_path(meta["protein"]),
        })

    out_tsv = INPUTS / "panel_genomes.tsv"
    fields = [
        "label", "common_name", "clade", "assembly_type",
        "paper_accession", "refseq_accession", "shared",
        "n_sequences", "n_genes", "bed", "protein",
    ]
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(panel_rows)
    print(f"Wrote {len(panel_rows)} panel entries -> {out_tsv}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
