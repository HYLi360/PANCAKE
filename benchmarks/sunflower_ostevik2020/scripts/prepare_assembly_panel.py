#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Prepare deduplicated main-chromosome BEDs and protein FASTAs for the
6-genome real-assembly Asteraceae / Helianthus benchmark panel (Track 1):

  1. H_annuus          (GCF_002127325.2, HanXRQr2.0-SUNRISE, 17 chromosomes)
  2. H_argophyllus     (HargH1 V1.0, ARG_hap1 Hi-C assembly, 17 chromosomes;
                        gene models splice-lifted via minimap2 from Han CDS and
                        translated directly from H_argophyllus genomic DNA)
  3. H_anomalus        (GCA_047456115.1, Hanom1.0-20201016, 17 chromosomes)
  4. H_debilis         (GCA_052426805.1, Hdeb2414r1.0-20210622, top 28 scaffolds >=35 Mb)
  5. Mikania_micrantha (GCA_009363875.1, ASM936387v1, 19 chromosomes, Heliantheae-alliance outgroup)
  6. Lactuca_sativa    (GCF_002870075.5, Lsat_Salinas_v15, 9 chromosomes, basal Asteraceae outgroup)

Follows PANCAKE hard rules:
- Rule #8: Chromosome and gene IDs are literal text everywhere.
- Strict truth isolation: never reads Ostevik 2020 MGR/syntR blocks.
- Uniform species-agnostic protein filter: >= 100 aa, 1 longest isoform per
  gene locus, same-strand overlapping loci collapsed to longest representative.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import zipfile
from collections import defaultdict
import os
from pathlib import Path


def _portable_path(path: Path) -> str:
    root = _resolve_data_root().resolve()
    try:
        return path.resolve().relative_to(root).as_posix()
    except ValueError:
        return str(path)


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

BENCH = Path(__file__).resolve().parents[1]
INPUTS = BENCH / "inputs"
CACHE = Path(os.environ.get("SUNFLOWER_CACHE", str(_resolve_data_root() / "sunflower_ostevik2020"))).expanduser()
RAW = CACHE / "raw"
BEDS = CACHE / "beds"
PROTEINS = CACHE / "proteins"

MIN_PROTEIN_AA = 100

# Canonical accession -> chromosome label maps verified against NCBI Datasets sequence_reports
HAN_CHRS = {f"NC_{35433 + i:06d}.2": f"Han{i + 1:02d}" for i in range(17)}
HANO_CHRS = {f"CM{104588 + i:06d}.1": f"Hano{i + 1:02d}" for i in range(17)}
# Top 28 chromosome-scale scaffolds of H. debilis (214.0 Mb down to 38.4 Mb;
# next scaffold drops sharply to 18.8 Mb)
HDEB_CHRS = {f"JBPZNU0100000{i:02d}.1": f"Hdeb{i:02d}" for i in range(1, 29)}
# Mikania micrantha LG1..LG19 exact GenBank accessions from NCBI sequence_reports
MMI_CHRS = {
    "CM018680.1": "Mmi01",
    "CM018691.1": "Mmi02",
    "CM018692.1": "Mmi03",
    "CM018693.1": "Mmi04",
    "CM018694.1": "Mmi05",
    "CM018695.1": "Mmi06",
    "CM018696.1": "Mmi07",
    "CM018697.1": "Mmi08",
    "CM018698.1": "Mmi09",
    "CM018681.1": "Mmi10",
    "CM018682.1": "Mmi11",
    "CM018683.1": "Mmi12",
    "CM018684.1": "Mmi13",
    "CM018685.1": "Mmi14",
    "CM018686.1": "Mmi15",
    "CM018687.1": "Mmi16",
    "CM018688.1": "Mmi17",
    "CM018689.1": "Mmi18",
    "CM018690.1": "Mmi19",
}
LSA_CHRS = {f"NC_{56623 + i:06d}.3": f"Lsa{i + 1:02d}" for i in range(9)}

NCBI_SPECIES = [
    ("H_annuus", "Han_GCF_002127325.2.zip", "GCF_002127325.2", "HanXRQr2.0-SUNRISE", HAN_CHRS),
    ("H_anomalus", "Hano_GCA_047456115.1.zip", "GCA_047456115.1", "Hanom1.0-20201016", HANO_CHRS),
    ("H_debilis", "Hdeb_GCA_052426805.1.zip", "GCA_052426805.1", "Hdeb2414r1.0-20210622", HDEB_CHRS),
    ("Mikania_micrantha", "Mmi_GCA_009363875.1.zip", "GCA_009363875.1", "ASM936387v1", MMI_CHRS),
    ("Lactuca_sativa", "Lsa_GCF_002870075.5.zip", "GCF_002870075.5", "Lsat_Salinas_v15", LSA_CHRS),
]


def _parse_attrs(attr_str: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in attr_str.strip().split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
    return out


def _read_zip_proteins(zf: zipfile.ZipFile, faa_member: str) -> tuple[dict[str, str], dict[str, int]]:
    seqs: dict[str, list[str]] = {}
    cur: str | None = None
    with zf.open(faa_member) as fh:
        for raw in fh:
            ln = raw.decode("utf-8", "replace").strip()
            if ln.startswith(">"):
                cur = ln[1:].split()[0]
                seqs[cur] = []
            elif cur is not None:
                seqs[cur].append(ln)
    joined: dict[str, str] = {}
    lens: dict[str, int] = {}
    for k, chunks in seqs.items():
        s = "".join(chunks).rstrip(".*").replace(".", "*")
        clean_len = len(s.replace("*", ""))
        if clean_len >= MIN_PROTEIN_AA:
            joined[k] = s
            lens[k] = clean_len
    return joined, lens


def _collapse_and_write(
    sp: str,
    best_per_gene: dict[tuple[str, str], tuple[int, int, str, int, int, str]],
    seqs: dict[str, str],
    out_bed: Path,
    out_faa: Path,
) -> dict:
    # Collapse overlapping same-strand gene loci to 1 longest representative
    by_chr_strand: dict[tuple[str, str], list[tuple[int, int, int, str]]] = defaultdict(list)
    for (chrom, _parent), (plen, _span, pid, s, e, strand) in best_per_gene.items():
        by_chr_strand[(chrom, strand)].append((s, e, plen, pid))

    by_chr: dict[str, list[tuple[int, int, str, str]]] = defaultdict(list)
    n_collapsed = 0
    for (chrom, strand), items in by_chr_strand.items():
        items.sort(key=lambda x: (x[0], x[1], x[3]))
        cur_end = -1
        cluster: list[tuple[int, int, str, int, int]] = []
        for s, e, plen, pid in items:
            if not cluster or s < cur_end:
                cluster.append((plen, e - s, pid, s, e))
                cur_end = max(cur_end, e)
            else:
                n_collapsed += len(cluster) - 1
                _, _, bpid, bs, be = max(cluster, key=lambda x: (x[0], x[1], x[2]))
                by_chr[chrom].append((bs, be, bpid, strand))
                cluster = [(plen, e - s, pid, s, e)]
                cur_end = e
        if cluster:
            n_collapsed += len(cluster) - 1
            _, _, bpid, bs, be = max(cluster, key=lambda x: (x[0], x[1], x[2]))
            by_chr[chrom].append((bs, be, bpid, strand))

    out_bed.parent.mkdir(parents=True, exist_ok=True)
    out_faa.parent.mkdir(parents=True, exist_ok=True)
    kept: list[str] = []
    with out_bed.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["chr", "gene_id", "start", "end", "strand", "order"])
        for chrom in sorted(by_chr):
            rows = sorted(by_chr[chrom], key=lambda x: (x[0], x[1], x[2]))
            for order, (s, e, pid, strand) in enumerate(rows, start=1):
                w.writerow([chrom, pid, s, e, strand, order])
                kept.append(pid)

    with out_faa.open("w", encoding="utf-8") as fh:
        for pid in kept:
            seq = seqs[pid]
            fh.write(f">{pid}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")

    return {
        "species": sp,
        "n_chr": len(by_chr),
        "n_gene_loci_raw": len(best_per_gene),
        "n_overlap_collapsed": n_collapsed,
        "n_genes_final": len(kept),
        "chromosomes": sorted(by_chr),
    }


def build_ncbi_species(sp: str, zip_path: Path, chr_map: dict[str, str]) -> dict:
    with zipfile.ZipFile(zip_path) as zf:
        faa_member = [n for n in zf.namelist() if n.endswith("protein.faa")][0]
        gff_member = [n for n in zf.namelist() if n.endswith("genomic.gff")][0]
        seqs, pep_lens = _read_zip_proteins(zf, faa_member)

        # Pass 1: parse mRNA -> parent gene and CDS -> protein_id bounds on main chromosomes
        mrna_to_gene: dict[str, str] = {}
        cds_bounds: dict[tuple[str, str], list] = {}  # (chrom, pid) -> [min_s, max_e, strand, parent_mrna]
        with zf.open(gff_member) as fh:
            for raw in fh:
                if not raw or raw.startswith(b"#"):
                    continue
                parts = raw.decode("utf-8", "replace").rstrip("\n").split("\t")
                if len(parts) < 9:
                    continue
                chrom = chr_map.get(parts[0])
                if chrom is None:
                    continue
                ftype = parts[2]
                if ftype == "mRNA":
                    attrs = _parse_attrs(parts[8])
                    mid = attrs.get("ID", "")
                    parent = attrs.get("Parent", mid)
                    if mid:
                        mrna_to_gene[mid] = parent
                elif ftype == "CDS":
                    attrs = _parse_attrs(parts[8])
                    pid = attrs.get("Name") or attrs.get("protein_id") or ""
                    if not pid:
                        cid = attrs.get("ID", "")
                        if cid.startswith("cds-"):
                            pid = cid[4:]
                    if pid not in pep_lens:
                        continue
                    s, e = int(parts[3]), int(parts[4])
                    strand = parts[6] if parts[6] in {"+", "-"} else "+"
                    parent_mrna = attrs.get("Parent", pid)
                    key = (chrom, pid)
                    rec = cds_bounds.get(key)
                    if rec is None:
                        cds_bounds[key] = [s, e, strand, parent_mrna]
                    else:
                        if s < rec[0]:
                            rec[0] = s
                        if e > rec[1]:
                            rec[1] = e

    # Choose 1 longest protein per (chrom, parent_gene)
    best_per_gene: dict[tuple[str, str], tuple[int, int, str, int, int, str]] = {}
    for (chrom, pid), (s, e, strand, parent_mrna) in cds_bounds.items():
        gene_id = mrna_to_gene.get(parent_mrna, parent_mrna)
        plen = pep_lens[pid]
        cand = (plen, e - s, pid, s, e, strand)
        gkey = (chrom, gene_id)
        prev = best_per_gene.get(gkey)
        if prev is None or (cand[0], cand[1], cand[2]) > (prev[0], prev[1], prev[2]):
            best_per_gene[gkey] = cand

    return _collapse_and_write(
        sp,
        best_per_gene,
        seqs,
        BEDS / f"{sp}.bed",
        PROTEINS / f"{sp}.faa",
    )


def export_han_longest_cds() -> int:
    """Export 1 canonical CDS transcript per final H_annuus BED protein for
    splice-alignment onto H_argophyllus HargH1 V1.0 chromosomes."""
    kept_pids = set()
    with (BEDS / "H_annuus.bed").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            kept_pids.add(row["gene_id"])

    out_cds = CACHE / "raw" / "Han_canonical_cds.fna"
    n_written = 0
    seen: set[str] = set()
    with zipfile.ZipFile(RAW / "Han_GCF_002127325.2.zip") as zf:
        cds_member = [n for n in zf.namelist() if n.endswith("cds_from_genomic.fna")][0]
        with zf.open(cds_member) as fh, out_cds.open("w", encoding="utf-8") as out_fh:
            keep = False
            for raw in fh:
                ln = raw.decode("utf-8", "replace")
                if ln.startswith(">"):
                    m = re.search(r"\[protein_id=([^\]]+)\]", ln)
                    pid = m.group(1) if m else ""
                    if pid in kept_pids and pid not in seen:
                        seen.add(pid)
                        keep = True
                        n_written += 1
                        out_fh.write(f">{pid}\n")
                    else:
                        keep = False
                elif keep:
                    out_fh.write(ln)
    return n_written


def build_harg_from_paf(paf_path: Path, genome_fa: Path) -> dict:
    """Extract H_argophyllus gene models and de novo translated proteins
    directly from minimap2 splice PAF alignments against HargH1 V1.0."""
    # Read HargH1 genome sequences (17 main chromosomes)
    genome: dict[str, str] = {}
    cur_name: str | None = None
    chunks: list[str] = []
    with genome_fa.open(encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if cur_name is not None:
                    genome[cur_name] = "".join(chunks).upper()
                cur_name = ln[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(ln.strip())
        if cur_name is not None:
            genome[cur_name] = "".join(chunks).upper()

    # Map Chr1..Chr17 -> Harg01..Harg17
    chr_map: dict[str, str] = {}
    for raw_c in sorted(genome):
        m = re.match(r"^(?:Chr|chr)(\d+)$", raw_c)
        if m:
            num = int(m.group(1))
            if 1 <= num <= 17:
                chr_map[raw_c] = f"Harg{num:02d}"
    assert len(chr_map) == 17, f"Expected 17 chromosomes in HargH1, got {sorted(genome)[:25]}"

    rc_tab = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    codon_table = {
        "TTT":"F","TTC":"F","TTA":"L","TTG":"L","CTT":"L","CTC":"L","CTA":"L","CTG":"L",
        "ATT":"I","ATC":"I","ATA":"I","ATG":"M","GTT":"V","GTC":"V","GTA":"V","GTG":"V",
        "TCT":"S","TCC":"S","TCA":"S","TCG":"S","AGT":"S","AGC":"S","CCT":"P","CCC":"P",
        "CCA":"P","CCG":"P","ACT":"T","ACC":"T","ACA":"T","ACG":"T","GCT":"A","GCC":"A",
        "GCA":"A","GCG":"A","TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","TGA":"*",
        "CAT":"H","CAC":"H","CAA":"Q","CAG":"Q","AAT":"N","AAC":"N","AAA":"K","AAG":"K",
        "GAT":"D","GAC":"D","GAA":"E","GAG":"E","TGT":"C","TGC":"C","TGG":"W",
        "CGT":"R","CGC":"R","CGA":"R","CGG":"R","AGA":"R","AGG":"R",
        "GGT":"G","GGC":"G","GGA":"G","GGG":"G",
    }

    def translate_best_orf(dna: str) -> str:
        best = ""
        for frame in (0, 1, 2):
            aa = []
            for i in range(frame, len(dna) - 2, 3):
                c = dna[i : i + 3]
                aa.append(codon_table.get(c, "X"))
            prot = "".join(aa)
            for seg in prot.split("*"):
                if len(seg) > len(best):
                    best = seg
        return best

    # Parse primary PAF alignments with CIGAR (cs/cg tag), keep MAPQ>=10 and aligned_q >= 50% qlen
    best_per_q: dict[str, tuple[int, int, str, int, int, str, str]] = {}
    cigar_re = re.compile(r"(\d+)([MIDNSHP=X])")
    with paf_path.open(encoding="utf-8") as fh:
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            qname, qlen, qstart, qend, strand = p[0], int(p[1]), int(p[2]), int(p[3]), p[4]
            tname, tstart, tend, nmatch, alen, mapq = p[5], int(p[7]), int(p[8]), int(p[9]), int(p[10]), int(p[11])
            if tname not in chr_map:
                continue
            tags = {t.split(":", 2)[0]: t.split(":", 2)[2] for t in p[12:] if t.count(":") >= 2}
            if tags.get("tp") not in (None, "P"):
                continue
            qcov = (qend - qstart) / max(1, qlen)
            if qcov < 0.50 or mapq < 10:
                continue
            cg = tags.get("cg", "")
            if not cg:
                continue
            prev = best_per_q.get(qname)
            score = (nmatch, mapq, -abs(tend - tstart))
            if prev is None or score > (prev[0], prev[1], prev[2]):
                best_per_q[qname] = (nmatch, mapq, -abs(tend - tstart), tname, tstart, tend, strand, cg)

    seqs: dict[str, str] = {}
    best_per_gene: dict[tuple[str, str], tuple[int, int, str, int, int, str]] = {}
    for idx, (qname, rec) in enumerate(sorted(best_per_q.items()), start=1):
        _nm, _mq, _neg, tname, tstart, tend, strand, cg = rec
        # Extract spliced exon sequence directly from H_argophyllus genomic DNA
        gseq = genome[tname]
        pos = tstart
        exons: list[str] = []
        for m in cigar_re.finditer(cg):
            length = int(m.group(1))
            op = m.group(2)
            if op in ("M", "=", "X", "D"):
                exons.append(gseq[pos : pos + length])
                pos += length
            elif op == "N":
                pos += length
        dna = "".join(exons)
        if strand == "-":
            dna = dna.translate(rc_tab)[::-1]
        prot = translate_best_orf(dna)
        if len(prot) < MIN_PROTEIN_AA:
            continue
        chrom = chr_map[tname]
        pid = f"Harg_{chrom}_{idx:05d}"
        seqs[pid] = prot
        best_per_gene[(chrom, pid)] = (len(prot), tend - tstart, pid, tstart + 1, tend, strand)

    return _collapse_and_write(
        "H_argophyllus",
        best_per_gene,
        seqs,
        BEDS / "H_argophyllus.bed",
        PROTEINS / "H_argophyllus.faa",
    )


def write_panel_manifests(stats_by_sp: dict[str, dict]) -> None:
    INPUTS.mkdir(parents=True, exist_ok=True)
    meta_rows = [
        ("H_annuus", "Helianthus annuus", "GCF_002127325.2", "HanXRQr2.0-SUNRISE", "NCBI RefSeq"),
        ("H_argophyllus", "Helianthus argophyllus", "HargH1_V1.0", "ARG_hap1.reviewed.chr_assembled", "SunflowerGenomeDB + minimap2-splice"),
        ("H_anomalus", "Helianthus anomalus", "GCA_047456115.1", "Hanom1.0-20201016", "NCBI GenBank (INRAE/CNRS)"),
        ("H_debilis", "Helianthus debilis subsp. tardiflorus", "GCA_052426805.1", "Hdeb2414r1.0-20210622", "NCBI GenBank (ICSG)"),
        ("Mikania_micrantha", "Mikania micrantha", "GCA_009363875.1", "ASM936387v1", "NCBI GenBank"),
        ("Lactuca_sativa", "Lactuca sativa", "GCF_002870075.5", "Lsat_Salinas_v15", "NCBI RefSeq"),
    ]
    with (INPUTS / "panel_genomes.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["label", "species", "accession", "assembly", "source", "n_chr", "n_genes", "bed", "protein"])
        for label, species, acc, asm, src in meta_rows:
            if label not in stats_by_sp:
                continue
            st = stats_by_sp[label]
            w.writerow([
                label, species, acc, asm, src,
                st["n_chr"], st["n_genes_final"],
                _portable_path(BEDS / f"{label}.bed"),
                _portable_path(PROTEINS / f"{label}.faa"),
            ])

    (INPUTS / "tree_assemblies.nwk").write_text(
        "(Lactuca_sativa,(Mikania_micrantha,((H_annuus,H_argophyllus)A_ann_arg,(H_debilis,H_anomalus)A_pet_clade)A_Hel)A_Heliantheae)Root;\n",
        encoding="utf-8",
    )
    (INPUTS / "ploidy_assemblies.tsv").write_text(
        "parent_node\tchild_node\tevent\tcopies\tepoch\n"
        "Root\tA_Heliantheae\tWGD\t2\tHeliantheae-WGD-29Mya\n",
        encoding="utf-8",
    )
    (INPUTS / "assembly_panel_stats.json").write_text(
        json.dumps(stats_by_sp, indent=2) + "\n", encoding="utf-8"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("ncbi", "harg", "all"), default="ncbi")
    parser.add_argument("--harg-paf", type=Path, default=CACHE / "raw" / "Harg_cds_splice.paf")
    parser.add_argument(
        "--harg-fasta",
        type=Path,
        default=RAW / "ARG_hap1.reviewed.chr_assembled_NN_cont.fasta",
    )
    args = parser.parse_args()

    stats_path = INPUTS / "assembly_panel_stats.json"
    stats_by_sp: dict[str, dict] = {}
    if stats_path.is_file():
        stats_by_sp = json.loads(stats_path.read_text(encoding="utf-8"))

    if args.stage in ("ncbi", "all"):
        for sp, zname, _acc, _asm, cmap in NCBI_SPECIES:
            st = build_ncbi_species(sp, RAW / zname, cmap)
            stats_by_sp[sp] = st
            print(
                f"[ncbi] {sp:18s}: {st['n_chr']:2d} chrs | raw_loci={st['n_gene_loci_raw']:6d} "
                f"| collapsed={st['n_overlap_collapsed']:4d} | final={st['n_genes_final']:6d}",
                flush=True,
            )
        n_cds = export_han_longest_cds()
        print(f"[ncbi] Exported {n_cds} canonical H_annuus CDS sequences for H_argophyllus splice lifting", flush=True)

    if args.stage in ("harg", "all"):
        if not args.harg_paf.is_file():
            raise SystemExit(f"Missing Harg PAF file: {args.harg_paf}")
        st = build_harg_from_paf(args.harg_paf, args.harg_fasta)
        stats_by_sp["H_argophyllus"] = st
        print(
            f"[harg] H_argophyllus     : {st['n_chr']:2d} chrs | raw_loci={st['n_gene_loci_raw']:6d} "
            f"| collapsed={st['n_overlap_collapsed']:4d} | final={st['n_genes_final']:6d}",
            flush=True,
        )

    write_panel_manifests(stats_by_sp)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
