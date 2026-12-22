#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Prepare canonical BEDs, cleaned proteomes, and gene-symbol maps in
shared_vertebrates/ (adhering strictly to the locked #11/#15/#17 shared spec),
then assemble inputs/panel_genomes.tsv and audit the Deakin 2013 FISH gene
crosswalk across all 10 genomes.

Shared spec compliance:
- BED header & column order: chr, gene_id, start, end, strand, order
- Literal text chromosome labels mapped from RefSeq assembly_report.txt
  (nuclear assembled-molecules only for chr-level; scaffolds >=5 PCGs for scaffold-level)
- Longest representative protein per gene locus, overlapping same-strand loci collapsed
- gene_id = exact RefSeq protein accession (XP_/NP_) matching .faa headers
- Atomic .tmp -> os.replace writes for beds/, proteomes/, gene_maps/, meta/
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import re
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote


def _resolve_panel_path(raw: str) -> Path:
    p = Path(os.path.expandvars(raw.strip())).expanduser()
    if p.is_absolute():
        return p
    parts = p.parts
    env_map = {
        "shared_vertebrates": "SHARED_VERTEBRATES",
        "marsupial_deakin2013": "MARSUPIAL_CACHE",
    }
    if parts and parts[0] in env_map:
        override = os.environ.get(env_map[parts[0]], "").strip()
        if override:
            return Path(override).expanduser().joinpath(*parts[1:])
    cand = _resolve_data_root() / p
    if cand.exists():
        return cand
    repo_cand = Path(__file__).resolve().parents[4] / p
    return repo_cand if repo_cand.exists() else cand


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

SHARED_ROOT = Path(os.environ.get("SHARED_VERTEBRATES", str(_resolve_data_root() / "shared_vertebrates"))).expanduser()
BENCH = Path(__file__).resolve().parents[1]
INPUTS = BENCH / "inputs"


def _atomic_write_text(dest: Path, text: str) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(f"{dest.name}.{os.getpid()}.tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, dest)


def _parse_attrs(attr_str: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in attr_str.strip().split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = unquote(v)
    return out


def _parse_assembly_report(report_path: Path) -> tuple[dict[str, str], bool]:
    """Map RefSeq/GenBank seqids -> canonical nuclear chromosome labels.

    Returns (seqid_to_chr, is_chr_level). Drops MT / mitochondrial and unplaced/unlocalized
    scaffolds for chromosome-level assemblies.
    """
    seqid_to_chr: dict[str, str] = {}
    has_assembled_chr = False
    with report_path.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 7:
                continue
            seq_name, seq_role, assigned_mol, loc_type = parts[0], parts[1], parts[2], parts[3]
            genbank_acc, refseq_acc = parts[4], parts[6]
            if seq_role == "assembled-molecule" and loc_type == "Chromosome":
                mol = assigned_mol.strip()
                if mol.upper() in {"MT", "MITO", "MITOCHONDRION", "CHLOROPLAST", "PLTD"}:
                    continue
                if seq_name.upper() in {"MT", "CHRM", "MITO"}:
                    continue
                has_assembled_chr = True
                label = mol if mol and mol.lower() != "na" else seq_name
                for acc in (refseq_acc, genbank_acc, seq_name):
                    if acc and acc.lower() != "na":
                        seqid_to_chr[acc] = label
    return seqid_to_chr, has_assembled_chr


def _read_proteins(pep_gz: Path) -> tuple[dict[str, str], dict[str, int]]:
    seqs: dict[str, list[str]] = {}
    cur_id: str | None = None
    with gzip.open(pep_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                raw_id = line[1:].strip().split()[0]
                cur_id = raw_id
                seqs[raw_id] = []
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


def _chr_sort_key(chrom: str) -> tuple[int, int, str]:
    c = chrom.strip()
    if c.isdigit():
        return (0, int(c), c)
    m = re.match(r"^(\d+)([A-Za-z]+)$", c)
    if m:
        return (0, int(m.group(1)), m.group(2))
    order = {"X": 1, "Y": 2, "Z": 3, "W": 4}
    if c.upper() in order:
        return (1, order[c.upper()], c)
    return (2, 0, c)


def build_shared_species(sp: str, info: dict, force: bool = False) -> dict:
    bed_path = SHARED_ROOT / "beds" / f"{sp}.bed"
    faa_path = SHARED_ROOT / "proteomes" / f"{sp}.faa"
    gmap_path = SHARED_ROOT / "gene_maps" / f"{sp}.tsv"
    meta_path = SHARED_ROOT / "meta" / f"{sp}.json"

    if (
        not force
        and bed_path.is_file()
        and bed_path.stat().st_size > 0
        and faa_path.is_file()
        and faa_path.stat().st_size > 0
    ):
        # Reuse existing shared_vertebrates/ artifact (e.g. produced by @mammal)
        n_genes = 0
        chrs: set[str] = set()
        with bed_path.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                n_genes += 1
                chrs.add(r["chr"])
        meta = {}
        if meta_path.is_file():
            try:
                meta = json.loads(meta_path.read_text(encoding="utf-8"))
            except Exception:
                meta = {}
        print(f"[reuse] {sp:26s} chr={len(chrs):2d} genes={n_genes:5d}", flush=True)
        return {
            "species": sp,
            "n_chr": len(chrs),
            "n_genes_final": n_genes,
            "chromosomes": sorted(chrs, key=_chr_sort_key),
            "bed": str(bed_path),
            "protein": str(faa_path),
            "gene_map": str(gmap_path) if gmap_path.is_file() else "",
            "meta": meta,
        }

    gff_gz = _resolve_panel_path(info["gff3"]) if info.get("gff3") else Path("")
    pep_gz = _resolve_panel_path(info["protein"]) if info.get("protein") else Path("")
    rep_txt = _resolve_panel_path(info["assembly_report"]) if info.get("assembly_report") else Path("")
    if not (gff_gz.is_file() and pep_gz.is_file() and rep_txt.is_file()):
        raise FileNotFoundError(
            f"{sp}: missing raw files in shared_vertebrates/raw/{sp}/ "
            f"(gff={gff_gz}, pep={pep_gz}, rep={rep_txt})"
        )

    seqid_to_chr, is_chr_level = _parse_assembly_report(rep_txt)
    seqs, pep_lens = _read_proteins(pep_gz)

    # First pass: map RNA/transcript ID -> parent gene ID and gene symbol, and aggregate CDS spans per protein_id
    tx_to_gene: dict[str, str] = {}
    gene_symbol_of: dict[str, str] = {}
    # prot_spans[(chrom, seqid, protein_id)] = [min_start, max_end, strand, parent_gene, symbol]
    prot_spans: dict[tuple[str, str, str], list] = {}

    with gzip.open(gff_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            seqid, ftype = parts[0], parts[2]
            if is_chr_level:
                chrom = seqid_to_chr.get(seqid)
                if chrom is None:
                    continue
            else:
                chrom = seqid_to_chr.get(seqid, seqid)

            attrs = _parse_attrs(parts[8])
            if ftype == "gene":
                gid = attrs.get("ID", "")
                sym = attrs.get("Name") or attrs.get("gene") or gid
                if gid:
                    gene_symbol_of[gid] = sym
            elif ftype in {"mRNA", "transcript", "V_gene_segment", "C_gene_segment"}:
                tid = attrs.get("ID", "")
                par = attrs.get("Parent", "")
                if tid and par:
                    tx_to_gene[tid] = par
                sym = attrs.get("gene") or attrs.get("Name")
                if par and sym and par not in gene_symbol_of:
                    gene_symbol_of[par] = sym
            elif ftype == "CDS":
                pid = attrs.get("protein_id") or attrs.get("Name") or ""
                if not pid or pid not in pep_lens:
                    continue
                s, e = int(parts[3]), int(parts[4])
                strand = parts[6] if parts[6] in {"+", "-"} else "+"
                par_tx = attrs.get("Parent", "")
                parent_gene = tx_to_gene.get(par_tx, attrs.get("gene", par_tx or pid))
                sym = attrs.get("gene") or gene_symbol_of.get(parent_gene) or pid
                key = (chrom, seqid, pid)
                rec = prot_spans.get(key)
                if rec is None:
                    prot_spans[key] = [s, e, strand, parent_gene, sym]
                else:
                    if s < rec[0]:
                        rec[0] = s
                    if e > rec[1]:
                        rec[1] = e

    # Choose longest representative protein per (chrom, parent_gene)
    # best_per_gene[(chrom, parent_gene)] = (plen, span, pid, s, e, strand, sym, seqid)
    best_per_gene: dict[tuple[str, str], tuple[int, int, str, int, int, str, str, str]] = {}
    for (chrom, seqid, pid), (s, e, strand, parent_gene, sym) in prot_spans.items():
        plen = pep_lens[pid]
        cand = (plen, e - s, pid, s, e, strand, sym, seqid)
        gkey = (chrom, parent_gene)
        prev = best_per_gene.get(gkey)
        if prev is None or (cand[0], cand[1], cand[2]) > (prev[0], prev[1], prev[2]):
            best_per_gene[gkey] = cand

    # Collapse overlapping same-strand loci on the same chromosome to 1 longest representative
    by_chr_strand: dict[tuple[str, str], list[tuple[int, int, int, str, str, str]]] = defaultdict(list)
    for (chrom, _pg), (plen, _span, pid, s, e, strand, sym, seqid) in best_per_gene.items():
        by_chr_strand[(chrom, strand)].append((s, e, plen, pid, sym, seqid))

    by_chr: dict[str, list[tuple[int, int, str, str, str, str]]] = defaultdict(list)
    n_collapsed = 0
    for (chrom, strand), items in by_chr_strand.items():
        items.sort(key=lambda x: (x[0], x[1], x[3]))
        cur_end = -1
        cluster: list[tuple[int, int, str, int, int, str, str]] = []
        for s, e, plen, pid, sym, seqid in items:
            if not cluster or s < cur_end:
                cluster.append((plen, e - s, pid, s, e, sym, seqid))
                cur_end = max(cur_end, e)
            else:
                n_collapsed += len(cluster) - 1
                _, _, b_pid, b_s, b_e, b_sym, b_seqid = max(cluster, key=lambda x: (x[0], x[1], x[2]))
                by_chr[chrom].append((b_s, b_e, b_pid, strand, b_sym, b_seqid))
                cluster = [(plen, e - s, pid, s, e, sym, seqid)]
                cur_end = e
        if cluster:
            n_collapsed += len(cluster) - 1
            _, _, b_pid, b_s, b_e, b_sym, b_seqid = max(cluster, key=lambda x: (x[0], x[1], x[2]))
            by_chr[chrom].append((b_s, b_e, b_pid, strand, b_sym, b_seqid))

    if not is_chr_level:
        by_chr = {c: rows for c, rows in by_chr.items() if len(rows) >= 5}

    # Ensure global gene_id uniqueness across chromosomes (in rare PAR/duplicate protein cases)
    seen_pids: set[str] = set()
    bed_lines = ["chr\tgene_id\tstart\tend\tstrand\torder\n"]
    gmap_lines = ["gene_id\tgene_symbol\tchr\tstart\tend\tstrand\tseqid\n"]
    kept_pids: list[str] = []
    chr_gene_counts: dict[str, int] = {}

    for chrom in sorted(by_chr, key=_chr_sort_key):
        rows = sorted(by_chr[chrom], key=lambda x: (x[0], x[1], x[2]))
        order = 0
        for s, e, pid, strand, sym, seqid in rows:
            if pid in seen_pids:
                continue
            seen_pids.add(pid)
            order += 1
            bed_lines.append(f"{chrom}\t{pid}\t{s}\t{e}\t{strand}\t{order}\n")
            gmap_lines.append(f"{pid}\t{sym}\t{chrom}\t{s}\t{e}\t{strand}\t{seqid}\n")
            kept_pids.append(pid)
        if order > 0:
            chr_gene_counts[chrom] = order

    faa_chunks: list[str] = []
    for pid in kept_pids:
        seq = seqs[pid]
        faa_chunks.append(f">{pid}\n")
        for i in range(0, len(seq), 80):
            faa_chunks.append(seq[i : i + 80] + "\n")

    _atomic_write_text(bed_path, "".join(bed_lines))
    _atomic_write_text(faa_path, "".join(faa_chunks))
    _atomic_write_text(gmap_path, "".join(gmap_lines))

    meta = {
        "species": sp,
        "accession": info.get("accession", ""),
        "assembly": info.get("assembly", ""),
        "assembly_level": "Chromosome" if is_chr_level else "Scaffold",
        "n_chr": len(chr_gene_counts),
        "n_gene_loci": len(best_per_gene),
        "n_overlap_collapsed": n_collapsed,
        "n_genes_final": len(kept_pids),
        "chromosomes": chr_gene_counts,
        "bed": str(bed_path),
        "protein": str(faa_path),
        "gene_map": str(gmap_path),
    }
    _atomic_write_text(meta_path, json.dumps(meta, indent=2) + "\n")
    print(
        f"[built] {sp:26s} chr={len(chr_gene_counts):2d} loci={len(best_per_gene):5d} "
        f"collapsed={n_collapsed:4d} final={len(kept_pids):5d}",
        flush=True,
    )
    return {
        "species": sp,
        "n_chr": len(chr_gene_counts),
        "n_genes_final": len(kept_pids),
        "chromosomes": list(chr_gene_counts.keys()),
        "bed": str(bed_path),
        "protein": str(faa_path),
        "gene_map": str(gmap_path),
        "meta": meta,
    }


def _audit_fish_crosswalk(species_list: list[str]) -> dict:
    """Audit how Deakin 2013 FISH-mapped wallaby genes map by symbol across panel species."""
    fish_path = INPUTS / "paper_fish_genes.tsv"
    if not fish_path.is_file():
        return {}
    with fish_path.open(encoding="utf-8") as fh:
        fish_rows = list(csv.DictReader(fh, delimiter="\t"))

    unique_fish = {}
    for r in fish_rows:
        sym = r["gene_symbol"].upper()
        if sym not in unique_fish:
            unique_fish[sym] = r

    audit = {}
    for sp in species_list:
        gmap_path = SHARED_ROOT / "gene_maps" / f"{sp}.tsv"
        if not gmap_path.is_file():
            continue
        sym_to_rec: dict[str, list[dict]] = defaultdict(list)
        with gmap_path.open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                sym_to_rec[row["gene_symbol"].upper()].append(row)

        n_hit = 0
        n_chr_agree = 0
        n_chr_checked = 0
        discrepancies = []
        for sym, frow in unique_fish.items():
            hits = sym_to_rec.get(sym, [])
            if not hits:
                # Also try raw_gene symbol before alias normalization
                hits = sym_to_rec.get(frow["raw_gene"].upper(), [])
            if not hits:
                continue
            n_hit += 1
            if sp == "Notamacropus_eugenii":
                n_chr_checked += 1
                hit_chrs = {h["chr"] for h in hits}
                if frow["wallaby_chr"] in hit_chrs:
                    n_chr_agree += 1
                else:
                    discrepancies.append({
                        "gene": frow["gene_symbol"],
                        "fish_chr": frow["wallaby_chr"],
                        "vgp_chr": sorted(hit_chrs),
                        "segment": frow["conserved_segment"],
                    })
            elif sp == "Monodelphis_domestica" and frow["opossum_monDom5_chr"] not in {"unknown", "Un"}:
                n_chr_checked += 1
                hit_chrs = {h["chr"] for h in hits}
                if frow["opossum_monDom5_chr"] in hit_chrs:
                    n_chr_agree += 1
        rec = {
            "n_unique_fish_symbols": len(unique_fish),
            "n_matched": n_hit,
            "match_rate": round(n_hit / max(1, len(unique_fish)), 4),
        }
        if n_chr_checked:
            rec["n_chr_checked"] = n_chr_checked
            rec["n_chr_agree"] = n_chr_agree
            rec["chr_concordance_rate"] = round(n_chr_agree / n_chr_checked, 4)
        if discrepancies:
            rec["wallaby_fish_vs_vgp_discrepancies"] = discrepancies[:30]
        audit[sp] = rec
    return audit


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only-owned", action="store_true", help="Only build the 5 marsupial-unique species.")
    parser.add_argument("--force", action="store_true", help="Rebuild even if shared_vertebrates/ files exist.")
    args = parser.parse_args()

    manifest = json.loads((INPUTS / "panel_manifest.json").read_text(encoding="utf-8"))
    panel_rows = []
    ready_species = []
    missing_shared = []

    for sp, info in sorted(manifest.items()):
        if args.only_owned and info.get("owner") != "marsupial":
            continue
        bed_path = SHARED_ROOT / "beds" / f"{sp}.bed"
        raw_dir = SHARED_ROOT / "raw" / sp
        if info.get("owner") != "marsupial" and not bed_path.is_file():
            gffs = sorted(raw_dir.glob("*_genomic.gff.gz")) if raw_dir.is_dir() else []
            faas = sorted(raw_dir.glob("*_protein.faa.gz")) if raw_dir.is_dir() else []
            reps = sorted(raw_dir.glob("*_assembly_report.txt")) if raw_dir.is_dir() else []
            if gffs and faas and reps:
                info["gff3"] = str(gffs[0])
                info["protein"] = str(faas[0])
                info["assembly_report"] = str(reps[0])
            else:
                missing_shared.append(sp)
                continue

        stats = build_shared_species(sp, info, force=args.force and info.get("owner") == "marsupial")
        ready_species.append(sp)
        panel_rows.append({
            "label": sp,
            "short": info["short"],
            "accession": info["accession"],
            "assembly": info["assembly"],
            "clade": info["clade"],
            "diploid_2n": info["diploid_2n"],
            "n_chr": stats["n_chr"],
            "n_genes": stats["n_genes_final"],
            "bed": _portable_path(stats["bed"]),
            "protein": _portable_path(stats["protein"]),
            "gene_map": _portable_path(stats["gene_map"]),
        })

    if panel_rows and not args.only_owned:
        with (INPUTS / "panel_genomes.tsv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(panel_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(panel_rows)
        print(f"Wrote {INPUTS / 'panel_genomes.tsv'} ({len(panel_rows)} species)")

    if missing_shared:
        print(f"[waiting] Shared species not yet prepared by @mammal: {missing_shared}")

    audit = _audit_fish_crosswalk(ready_species)
    if audit:
        print("\n=== Deakin 2013 FISH Gene Crosswalk Audit ===")
        for sp, rec in sorted(audit.items()):
            extra = ""
            if "chr_concordance_rate" in rec:
                extra = f", chr_agree={rec['n_chr_agree']}/{rec['n_chr_checked']} ({rec['chr_concordance_rate']*100:.2f}%)"
            print(f"  {sp:26s}: {rec['n_matched']}/{rec['n_unique_fish_symbols']} ({rec['match_rate']*100:.1f}%){extra}")
        (INPUTS / "fish_crosswalk_audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
