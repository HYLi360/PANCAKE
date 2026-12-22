#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Prepare deduplicated BEDs, proteomes, gene maps, and metadata for the 21-genome
Kim et al. (2017) eutherian benchmark using the shared_vertebrates/ cache.

Follows shared_vertebrates/ schema (#11/#15/#17):
- BED header: chr\\tgene_id\\tstart\\tend\\tstrand\\torder (1-based order, literal text)
- Chromosome-level assemblies: nuclear assembled-molecule chromosomes via assembly_report.txt
  (drops MT and unplaced/unlocalized scaffolds)
- Scaffold-level assemblies: scaffolds with >= 5 protein-coding genes
- gene_id = RefSeq protein_id matching .faa header (longest protein per gene locus,
  overlapping same-strand loci collapsed to 1 longest representative, '.'/'*' cleaned)
- Atomic writes via .tmp -> os.replace
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import urllib.parse
from collections import defaultdict
from pathlib import Path


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

BENCH = Path(__file__).resolve().parents[1]
INPUTS = BENCH / "inputs"
BENCH_DATA_ROOT = _resolve_data_root()
SHARED = BENCH_DATA_ROOT / "shared_vertebrates"

# Exact 21 species of Kim et al. (2017) PNAS 114:E5379-E5388
PANEL_SPECIES = [
    # (label, short, kim_ucsc, clade, order, accession, assembly_name, assembly_level, owner)
    ("Homo_sapiens",           "HSA", "hg19",    "Primates",        "Primates",       "GCF_000001405.40", "GRCh38.p14",                 "Chromosome", "mammal"),
    ("Pan_troglodytes",        "PTR", "panTro4", "Primates",        "Primates",       "GCF_028858775.2",  "NHGRI_mPanTro3-v2.1_pri",    "Chromosome", "mammal"),
    ("Pongo_abelii",           "PAB", "ponAbe2", "Primates",        "Primates",       "GCF_028885655.2",  "NHGRI_mPonAbe1-v2.1_pri",    "Chromosome", "eutherian"),
    ("Macaca_mulatta",         "MMU", "rheMac3", "Primates",        "Primates",       "GCF_049350105.2",  "T2T-MMU8v2.0",               "Chromosome", "eutherian"),
    ("Callithrix_jacchus",     "CJA", "calJac3", "Primates",        "Primates",       "GCF_049354715.1",  "calJac240_pri",              "Chromosome", "eutherian"),
    ("Mus_musculus",           "MMU_M","mm10",   "Glires",          "Rodentia",       "GCF_000001635.27", "GRCm39",                     "Chromosome", "mammal"),
    ("Rattus_norvegicus",      "RNO", "rn5",     "Glires",          "Rodentia",       "GCF_036323735.1",  "GRCr8",                      "Chromosome", "mammal"),
    ("Cavia_porcellus",        "CPO", "cavPor3", "Glires",          "Rodentia",       "GCF_034190915.1",  "mCavPor4.1",                 "Scaffold",   "eutherian"),
    ("Ochotona_princeps",      "OPR", "ochPri3", "Glires",          "Lagomorpha",     "GCF_030435755.1",  "mOchPri1.hap1",              "Chromosome", "eutherian"),
    ("Bos_taurus",             "BTA", "bosTau7", "Laurasiatheria",  "Cetartiodactyla","GCF_002263795.3",  "ARS-UCD2.0",                 "Chromosome", "mammal"),
    ("Capra_hircus",           "CHI", "capHir1", "Laurasiatheria",  "Cetartiodactyla","GCF_001704415.2",  "ARS1.2",                     "Chromosome", "mammal"),
    ("Sus_scrofa",             "SSC", "susScr3", "Laurasiatheria",  "Cetartiodactyla","GCF_054392235.1",  "Sscrofa_HxYL_v2.0",          "Chromosome", "mammal"),
    ("Equus_caballus",         "ECA", "equCab2", "Laurasiatheria",  "Perissodactyla", "GCF_041296265.1",  "TB-T2T",                     "Chromosome", "mammal"),
    ("Ceratotherium_simum",    "CSI", "cerSim1", "Laurasiatheria",  "Perissodactyla", "GCF_057802395.1",  "ASM5780239v1",               "Chromosome", "mammal"),
    ("Canis_lupus_familiaris", "CFA", "canFam3", "Laurasiatheria",  "Carnivora",      "GCF_011100685.1",  "UU_Cfam_GSD_1.0",            "Chromosome", "mammal"),
    ("Sorex_araneus",          "SAR", "sorAra2", "Laurasiatheria",  "Eulipotyphla",   "GCF_027595985.1",  "mSorAra2.pri",               "Chromosome", "mammal"),
    ("Loxodonta_africana",     "LAF", "loxAfr3", "Afrotheria",      "Proboscidea",    "GCF_030014295.1",  "mLoxAfr1.hap2",              "Chromosome", "mammal"),
    ("Trichechus_manatus",     "TMA", "triMan1", "Afrotheria",      "Sirenia",        "GCF_000243295.1",  "TriManLat1.0",               "Scaffold",   "mammal"),
    ("Echinops_telfairi",      "ETE", "echTel2", "Afrotheria",      "Afrosoricida",   "GCF_000313985.2",  "ASM31398v2",                 "Scaffold",   "mammal"),
    ("Monodelphis_domestica",  "MDO", "monDom5", "Outgroup",        "Didelphimorphia","GCF_027887165.2",  "mMonDom1.pri",               "Chromosome", "mammal"),
    ("Gallus_gallus",          "GGA", "galGal4", "Outgroup",        "Galliformes",    "GCF_016699485.2",  "GRCg7b",                     "Chromosome", "mammal"),
]


def _parse_attrs(attr_str: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in attr_str.strip().split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = urllib.parse.unquote(v)
    return out


def _parse_assembly_report(report_path: Path, is_scaffold: bool) -> dict[str, str]:
    """Return mapping RefSeq_seqid -> canonical literal chr/scaffold label."""
    seqid_to_label: dict[str, str] = {}
    with report_path.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 7:
                continue
            seq_name, seq_role, assigned_mol, loc_type, genbank_acc, _rel, refseq_acc = parts[:7]
            if refseq_acc in ("", "na"):
                refseq_acc = genbank_acc
            if refseq_acc in ("", "na"):
                continue
            if loc_type.lower() == "mitochondrion" or assigned_mol.upper() in ("MT", "MITO", "CHRM"):
                continue
            if not is_scaffold:
                if seq_role == "assembled-molecule" and loc_type == "Chromosome":
                    label = assigned_mol.strip()
                    if label and label.lower() != "na":
                        seqid_to_label[refseq_acc] = label
            else:
                if seq_role in ("unplaced-scaffold", "unlocalized-scaffold", "assembled-molecule"):
                    label = assigned_mol.strip() if (seq_role == "assembled-molecule" and assigned_mol.lower() != "na") else refseq_acc
                    seqid_to_label[refseq_acc] = label
    return seqid_to_label


def _read_proteins(pep_gz: Path) -> tuple[dict[str, str], dict[str, int]]:
    seqs: dict[str, list[str]] = {}
    cur_id: str | None = None
    with gzip.open(pep_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                cur_id = line[1:].strip().split()[0]
                seqs[cur_id] = []
            elif cur_id is not None:
                seqs[cur_id].append(line.strip())
    joined: dict[str, str] = {}
    for k, v in seqs.items():
        s = "".join(v).rstrip(".*").replace(".", "*")
        if not s:
            s = "X"
        joined[k] = s
    lens = {k: len(v.replace("*", "")) for k, v in joined.items()}
    return joined, lens


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def _chr_sort_key(label: str) -> tuple[int, int, str]:
    if label.isdigit():
        return (0, int(label), label)
    if label in ("X", "Z"):
        return (1, 0, label)
    if label in ("Y", "W"):
        return (1, 1, label)
    return (2, 0, label)


def prepare_species(sp: str, acc: str, aname: str, level: str) -> dict:
    raw_dir = SHARED / "raw" / sp
    gffs = sorted(raw_dir.glob("*_genomic.gff.gz"))
    faas = sorted(raw_dir.glob("*_protein.faa.gz"))
    reps = sorted(raw_dir.glob("*_assembly_report.txt"))
    if not (gffs and faas and reps):
        raise SystemExit(f"Missing raw files for {sp} in {raw_dir}")
    gff_gz, pep_gz, rep_txt = gffs[0], faas[0], reps[0]
    is_scaffold = level.lower() == "scaffold"

    seqid_to_chr = _parse_assembly_report(rep_txt, is_scaffold=is_scaffold)
    seqs, pep_lens = _read_proteins(pep_gz)

    # Parse CDS lines to collect (gene_locus, protein_id) -> min_start, max_end, strand, symbol, seqid
    # RefSeq GFF3 puts protein_id and gene= directly on CDS features!
    cds_span: dict[tuple[str, str, str], list] = {}
    with gzip.open(gff_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "CDS":
                continue
            seqid = parts[0]
            chrom = seqid_to_chr.get(seqid)
            if chrom is None:
                continue
            attrs = _parse_attrs(parts[8])
            pid = attrs.get("protein_id", "")
            if not pid or pid not in pep_lens:
                continue
            s, e = int(parts[3]), int(parts[4])
            strand = parts[6] if parts[6] in ("+", "-") else "+"
            gene_sym = attrs.get("gene", "")
            dbxref = attrs.get("Dbxref", "")
            gene_locus = ""
            for tok in dbxref.split(","):
                if tok.startswith("GeneID:"):
                    gene_locus = tok
                    break
            if not gene_locus:
                gene_locus = gene_sym or attrs.get("Parent", pid)
            key = (chrom, gene_locus, pid)
            cur = cds_span.get(key)
            if cur is None:
                cds_span[key] = [s, e, strand, gene_sym, seqid]
            else:
                if s < cur[0]:
                    cur[0] = s
                if e > cur[1]:
                    cur[1] = e

    # Choose longest representative protein per (chrom, gene_locus)
    best_per_gene: dict[tuple[str, str], tuple[int, int, str, int, int, str, str, str]] = {}
    for (chrom, locus, pid), (s, e, strand, sym, seqid) in cds_span.items():
        plen = pep_lens[pid]
        cand = (plen, e - s, pid, s, e, strand, sym, seqid)
        k = (chrom, locus)
        prev = best_per_gene.get(k)
        if prev is None or (cand[0], cand[1], cand[2]) > (prev[0], prev[1], prev[2]):
            best_per_gene[k] = cand

    # Collapse overlapping same-strand loci on the same chromosome to 1 longest representative
    by_chr_strand: dict[tuple[str, str], list] = defaultdict(list)
    for (chrom, _locus), (plen, _span, pid, s, e, strand, sym, seqid) in best_per_gene.items():
        by_chr_strand[(chrom, strand)].append((s, e, plen, pid, sym, seqid))

    by_chr: dict[str, list[tuple[int, int, str, str, str, str]]] = defaultdict(list)
    n_collapsed = 0
    for (chrom, strand), items in by_chr_strand.items():
        items.sort(key=lambda x: (x[0], x[1], x[3]))
        cur_end = -1
        cluster = []
        for s, e, plen, pid, sym, seqid in items:
            if not cluster or s < cur_end:
                cluster.append((plen, e - s, pid, s, e, sym, seqid))
                cur_end = max(cur_end, e)
            else:
                n_collapsed += len(cluster) - 1
                _, _, bpid, bs, be, bsym, bseqid = max(cluster, key=lambda x: (x[0], x[1], x[2]))
                by_chr[chrom].append((bs, be, bpid, strand, bsym, bseqid))
                cluster = [(plen, e - s, pid, s, e, sym, seqid)]
                cur_end = e
        if cluster:
            n_collapsed += len(cluster) - 1
            _, _, bpid, bs, be, bsym, bseqid = max(cluster, key=lambda x: (x[0], x[1], x[2]))
            by_chr[chrom].append((bs, be, bpid, strand, bsym, bseqid))

    # For scaffold-level assemblies, keep scaffolds with >= 5 protein-coding genes
    if is_scaffold:
        by_chr = {c: rows for c, rows in by_chr.items() if len(rows) >= 5}

    # Globally deduplicate protein_id across chromosomes/scaffolds (e.g. X/Y PAR)
    seen_pids: set[str] = set()
    bed_lines = ["chr\tgene_id\tstart\tend\tstrand\torder\n"]
    gmap_lines = ["gene_id\tgene_symbol\tchr\tstart\tend\tstrand\tseqid\n"]
    kept_ids: list[str] = []
    for chrom in sorted(by_chr, key=_chr_sort_key):
        rows = sorted(by_chr[chrom], key=lambda x: (x[0], x[1], x[2]))
        order = 0
        for s, e, pid, strand, sym, seqid in rows:
            if pid in seen_pids:
                continue
            seen_pids.add(pid)
            order += 1
            # Convert 1-based inclusive GFF3 start to 0-based half-open BED start
            s0 = max(0, s - 1)
            bed_lines.append(f"{chrom}\t{pid}\t{s0}\t{e}\t{strand}\t{order}\n")
            gmap_lines.append(f"{pid}\t{sym}\t{chrom}\t{s0}\t{e}\t{strand}\t{seqid}\n")
            kept_ids.append(pid)

    faa_chunks: list[str] = []
    for pid in kept_ids:
        seq = seqs[pid]
        faa_chunks.append(f">{pid}\n")
        for i in range(0, len(seq), 80):
            faa_chunks.append(seq[i : i + 80] + "\n")

    out_bed = SHARED / "beds" / f"{sp}.bed"
    out_faa = SHARED / "proteomes" / f"{sp}.faa"
    out_gmap = SHARED / "gene_maps" / f"{sp}.tsv"
    out_meta = SHARED / "meta" / f"{sp}.json"

    _atomic_write_text(out_bed, "".join(bed_lines))
    _atomic_write_text(out_faa, "".join(faa_chunks))
    _atomic_write_text(out_gmap, "".join(gmap_lines))

    meta = {
        "species": sp,
        "accession": acc,
        "assembly_name": aname,
        "assembly_level": level,
        "n_seq": len(by_chr),
        "n_gene_loci": len(best_per_gene),
        "n_overlap_collapsed": n_collapsed,
        "n_genes": len(kept_ids),
        "bed": str(out_bed),
        "proteome": str(out_faa),
        "gene_map": str(out_gmap),
    }
    _atomic_write_text(out_meta, json.dumps(meta, indent=2) + "\n")
    print(
        f"[prepared] {sp:24s} ({level:10s}) seqs={len(by_chr):3d} "
        f"loci={len(best_per_gene):5d} collapsed={n_collapsed:4d} final={len(kept_ids):5d}",
        flush=True,
    )
    return meta


def build_panel_tsv() -> int:
    rows = []
    missing = []
    for sp, short, kim_ucsc, clade, order, acc, aname, level, owner in PANEL_SPECIES:
        bed = SHARED / "beds" / f"{sp}.bed"
        faa = SHARED / "proteomes" / f"{sp}.faa"
        if not (bed.is_file() and faa.is_file()):
            missing.append((sp, owner))
            continue
        with bed.open(encoding="utf-8") as fh:
            r = list(csv.DictReader(fh, delimiter="\t"))
        n_chr = len({x["chr"] for x in r})
        n_genes = len(r)
        rows.append({
            "label": sp,
            "short": short,
            "kim_ucsc": kim_ucsc,
            "clade": clade,
            "order": order,
            "accession": acc,
            "assembly_name": aname,
            "assembly_level": level,
            "n_chr": n_chr,
            "n_genes": n_genes,
            "bed": bed.resolve().relative_to(BENCH_DATA_ROOT.resolve()).as_posix() if bed.resolve().is_relative_to(BENCH_DATA_ROOT.resolve()) else str(bed),
            "protein": faa.resolve().relative_to(BENCH_DATA_ROOT.resolve()).as_posix() if faa.resolve().is_relative_to(BENCH_DATA_ROOT.resolve()) else str(faa),
        })
    if missing:
        print(f"Waiting on {len(missing)} shared species from peers: {missing}", flush=True)
        return 1
    INPUTS.mkdir(parents=True, exist_ok=True)
    out = INPUTS / "panel_genomes.tsv"
    with out.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {out} ({len(rows)} genomes)", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--only-unique", action="store_true", help="Prepare only the 5 eutherian-owned species")
    ap.add_argument("--build-panel", action="store_true", help="Verify all 21 species in shared_vertebrates and write inputs/panel_genomes.tsv")
    args = ap.parse_args()

    if args.only_unique or not args.build_panel:
        for sp, _sh, _u, _c, _o, acc, aname, level, owner in PANEL_SPECIES:
            if owner == "eutherian":
                prepare_species(sp, acc, aname, level)
    if args.build_panel or not args.only_unique:
        return build_panel_tsv()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
