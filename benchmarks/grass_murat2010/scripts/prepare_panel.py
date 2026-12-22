#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Prepare deduplicated main-chromosome BEDs, protein FASTAs, and matching CDS
FASTAs for the Murat et al. (2010) 4-grass panel + Ananas comosus outgroup.

Chromosome labels are standardized as literal text (Os01-Os12, Bd01-Bd05,
Sb01-Sb10, Zm01-Zm10, Ac01-Ac25) to match Murat 2010 conventions and avoid
numeric coercion pitfalls (AGENTS.md Rule #8).
"""

from __future__ import annotations

import csv
import gzip
import json
import os
import re
from collections import defaultdict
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
CACHE = Path(os.environ.get("GRASS_CACHE", str(_resolve_data_root() / "grass_murat2010"))).expanduser()
RAW_MANIFEST = CACHE / "raw" / "download_manifest.json"
INPUTS = BENCH / "inputs"


def _parse_attrs(attr_str: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in attr_str.strip().split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
    return out


def _clean_chrom(sp: str, raw_chrom: str) -> str | None:
    """Map raw Ensembl Plants seqid to canonical text chromosome label."""
    if sp == "Oryza_sativa":
        if re.fullmatch(r"[1-9]|1[0-2]", raw_chrom):
            return f"Os{int(raw_chrom):02d}"
        return None
    if sp == "Brachypodium_distachyon":
        if re.fullmatch(r"[1-5]", raw_chrom):
            return f"Bd{int(raw_chrom):02d}"
        return None
    if sp == "Sorghum_bicolor":
        if re.fullmatch(r"[1-9]|10", raw_chrom):
            return f"Sb{int(raw_chrom):02d}"
        return None
    if sp == "Zea_mays":
        if re.fullmatch(r"[1-9]|10", raw_chrom):
            return f"Zm{int(raw_chrom):02d}"
        return None
    if sp == "Ananas_comosus":
        m = re.fullmatch(r"contig(\d+)", raw_chrom)
        if m and 1 <= int(m.group(1)) <= 25:
            return f"Ac{int(m.group(1)):02d}"
        return None
    return None


def _strip_prefix(raw_id: str) -> str:
    for prefix in ("transcript:", "gene:"):
        if raw_id.startswith(prefix):
            return raw_id[len(prefix) :]
    return raw_id


def _read_pep_by_transcript(pep_gz: Path) -> tuple[dict[str, str], dict[str, int]]:
    """Parse Ensembl Plants pep.all.fa.gz keyed by transcript ID."""
    seqs: dict[str, list[str]] = {}
    cur_tx: str | None = None
    with gzip.open(pep_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                hdr = line[1:].strip()
                m = re.search(r"\btranscript:(\S+)", hdr)
                tx = m.group(1) if m else hdr.split()[0]
                cur_tx = tx
                seqs[tx] = []
            elif cur_tx is not None:
                seqs[cur_tx].append(line.strip())
    joined: dict[str, str] = {}
    for tx, parts in seqs.items():
        s = "".join(parts).rstrip(".*").replace(".", "*")
        if not s:
            s = "X"
        joined[tx] = s
    lens = {tx: len(s.replace("*", "")) for tx, s in joined.items()}
    return joined, lens


def _read_cds_by_transcript(cds_gz: Path) -> dict[str, str]:
    """Parse Ensembl Plants cds.all.fa.gz keyed by transcript ID (first header token)."""
    seqs: dict[str, list[str]] = {}
    cur_tx: str | None = None
    with gzip.open(cds_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                cur_tx = line[1:].strip().split()[0]
                seqs[cur_tx] = []
            elif cur_tx is not None:
                seqs[cur_tx].append(line.strip())
    return {tx: "".join(parts).upper() for tx, parts in seqs.items()}


def _build_species(
    sp: str,
    gff_gz: Path,
    pep_gz: Path,
    cds_gz: Path,
    out_bed: Path,
    out_faa: Path,
    out_cds: Path,
) -> dict:
    pep_seqs, pep_lens = _read_pep_by_transcript(pep_gz)
    cds_seqs = _read_cds_by_transcript(cds_gz)

    # best_per_gene[(chrom, parent_gene)] = (pep_len, is_canonical, span, tx_id, start, end, strand)
    best_per_gene: dict[tuple[str, str], tuple[int, int, int, str, int, int, str]] = {}
    n_mrna_main = 0
    n_mrna_matched = 0
    with gzip.open(gff_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "mRNA":
                continue
            chrom = _clean_chrom(sp, parts[0])
            if chrom is None:
                continue
            n_mrna_main += 1
            s, e = int(parts[3]), int(parts[4])
            strand = parts[6] if parts[6] in {"+", "-"} else "+"
            attrs = _parse_attrs(parts[8])
            tx_id = attrs.get("transcript_id") or _strip_prefix(attrs.get("ID", ""))
            if tx_id not in pep_lens:
                continue
            n_mrna_matched += 1
            parent_clean = _strip_prefix(attrs.get("Parent", tx_id))
            is_canon = 1 if "Ensembl_canonical" in attrs.get("tag", "") else 0
            plen = pep_lens[tx_id]
            cand = (plen, is_canon, e - s, tx_id, s, e, strand)
            key = (chrom, parent_clean)
            prev = best_per_gene.get(key)
            if prev is None or (cand[0], cand[1], cand[2], cand[3]) > (prev[0], prev[1], prev[2], prev[3]):
                best_per_gene[key] = cand

    # Collapse overlapping same-strand gene loci on the same chromosome to 1 longest representative
    by_chr_strand: dict[tuple[str, str], list[tuple[int, int, int, int, str]]] = defaultdict(list)
    for (chrom, _parent), (plen, is_canon, _span, tx_id, s, e, strand) in best_per_gene.items():
        by_chr_strand[(chrom, strand)].append((s, e, plen, is_canon, tx_id))

    by_chr: dict[str, list[tuple[int, int, str, str]]] = defaultdict(list)
    n_collapsed = 0
    for (chrom, strand), items in by_chr_strand.items():
        items.sort(key=lambda x: (x[0], x[1], x[4]))
        cur_end = -1
        cluster: list[tuple[int, int, int, str, int, int]] = []
        for s, e, plen, is_canon, tx_id in items:
            if not cluster or s < cur_end:
                cluster.append((plen, is_canon, e - s, tx_id, s, e))
                cur_end = max(cur_end, e)
            else:
                n_collapsed += len(cluster) - 1
                _, _, _, best_tx, best_s, best_e = max(cluster, key=lambda x: (x[0], x[1], x[2], x[3]))
                by_chr[chrom].append((best_s, best_e, best_tx, strand))
                cluster = [(plen, is_canon, e - s, tx_id, s, e)]
                cur_end = e
        if cluster:
            n_collapsed += len(cluster) - 1
            _, _, _, best_tx, best_s, best_e = max(cluster, key=lambda x: (x[0], x[1], x[2], x[3]))
            by_chr[chrom].append((best_s, best_e, best_tx, strand))

    out_bed.parent.mkdir(parents=True, exist_ok=True)
    out_faa.parent.mkdir(parents=True, exist_ok=True)
    out_cds.parent.mkdir(parents=True, exist_ok=True)

    kept_ids: list[str] = []
    with out_bed.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["chr", "gene_id", "start", "end", "strand", "order"])
        for chrom in sorted(by_chr):
            rows = sorted(by_chr[chrom], key=lambda x: (x[0], x[1], x[2]))
            for order, (s, e, tx_id, strand) in enumerate(rows, start=1):
                w.writerow([chrom, tx_id, s, e, strand, order])
                kept_ids.append(tx_id)

    with out_faa.open("w", encoding="utf-8") as fh:
        for tx_id in kept_ids:
            seq = pep_seqs[tx_id]
            fh.write(f">{tx_id}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")

    n_cds_matched = 0
    with out_cds.open("w", encoding="utf-8") as fh:
        for tx_id in kept_ids:
            seq = cds_seqs.get(tx_id)
            if not seq:
                continue
            n_cds_matched += 1
            fh.write(f">{tx_id}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")

    return {
        "n_chr": len(by_chr),
        "n_mrna_main": n_mrna_main,
        "n_mrna_matched": n_mrna_matched,
        "n_gene_loci": len(best_per_gene),
        "n_overlap_collapsed": n_collapsed,
        "n_genes_final": len(kept_ids),
        "n_cds_matched": n_cds_matched,
        "chromosomes": sorted(by_chr),
    }


def main() -> int:
    manifest = json.loads(RAW_MANIFEST.read_text(encoding="utf-8"))
    beds_dir = CACHE / "beds"
    prot_dir = CACHE / "proteins"
    cds_dir = CACHE / "cds"
    panel_rows = []

    for sp, info in sorted(manifest.items()):
        out_bed = beds_dir / f"{sp}.bed"
        out_faa = prot_dir / f"{sp}.faa"
        out_cds = cds_dir / f"{sp}.cds.fa"
        stats = _build_species(
            sp=sp,
            gff_gz=Path(info["gff3"]),
            pep_gz=Path(info["protein"]),
            cds_gz=Path(info["cds"]),
            out_bed=out_bed,
            out_faa=out_faa,
            out_cds=out_cds,
        )
        assert stats["n_chr"] == info["expected_chr"], (
            f"{sp}: expected {info['expected_chr']} chrs, got {stats['n_chr']} ({stats['chromosomes']})"
        )
        assert stats["n_cds_matched"] >= int(0.99 * stats["n_genes_final"]), (
            f"{sp}: CDS match too low ({stats['n_cds_matched']}/{stats['n_genes_final']})"
        )
        print(
            f"{sp:24s} chr={stats['n_chr']:2d} mRNA={stats['n_mrna_main']:6d} "
            f"loci={stats['n_gene_loci']:5d} collapsed={stats['n_overlap_collapsed']:4d} "
            f"final={stats['n_genes_final']:5d} cds={stats['n_cds_matched']:5d}",
            flush=True,
        )
        panel_rows.append({
            "label": sp,
            "short": info["short"],
            "role": info["role"],
            "subfamily": info["subfamily"],
            "source": info["source"],
            "version": info["version"],
            "n_chr": stats["n_chr"],
            "n_genes": stats["n_genes_final"],
            "n_cds": stats["n_cds_matched"],
            "bed": _portable_path(out_bed),
            "protein": _portable_path(out_faa),
            "cds": _portable_path(out_cds),
        })

    INPUTS.mkdir(parents=True, exist_ok=True)
    with (INPUTS / "panel_genomes.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(panel_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(panel_rows)
    print(f"\nWrote {INPUTS / 'panel_genomes.tsv'}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
