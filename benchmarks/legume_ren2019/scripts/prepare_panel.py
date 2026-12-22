#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Prepare deduplicated main-chromosome BEDs and filtered protein FASTAs
for the 10-genome Ren et al. (2019) legume benchmark panel.
"""

from __future__ import annotations

import csv
import gzip
import json
import re
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
BENCH = Path(__file__).resolve().parents[1]
RAW_MANIFEST = REPO / "data" / "external" / "legume_ren2019" / "download_manifest.json"
CACHE = REPO / "data" / "_cache" / "legume_ren2019"
INPUTS = BENCH / "inputs"


def _parse_attrs(attr_str: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in attr_str.strip().split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
    return out


def _clean_chrom(sp: str, raw_chrom: str) -> str | None:
    """Map raw GFF3 seqid to canonical chromosome label; return None for scaffolds/chr0."""
    if sp == "Arachis_duranensis":
        m = re.search(r"(Aradu\.A\d{2})$", raw_chrom)
        return m.group(1) if m else None
    if sp == "Arachis_ipaensis":
        m = re.search(r"(Araip\.B\d{2})$", raw_chrom)
        return m.group(1) if m else None
    if sp == "Cajanus_cajan":
        m = re.search(r"(Cc\d{2})$", raw_chrom)
        return m.group(1) if m else None
    if sp == "Cicer_arietinum":
        m = re.search(r"(Ca[1-8])$", raw_chrom)
        return m.group(1) if m else None
    if sp == "Glycine_max":
        m = re.search(r"(Gm\d{2})$", raw_chrom)
        return m.group(1) if m else None
    if sp == "Lotus_japonicus":
        m = re.search(r"(Lj[1-6])$", raw_chrom)
        return m.group(1) if m else None
    if sp == "Medicago_truncatula":
        m = re.search(r"chr([1-8])$", raw_chrom)
        return f"Mt{m.group(1)}" if m else None
    if sp == "Phaseolus_vulgaris":
        m = re.search(r"Chr(\d{2})$", raw_chrom)
        return f"Pv{m.group(1)}" if m else None
    if sp == "Vigna_radiata":
        m = re.search(r"(Vr\d{2})$", raw_chrom)
        return m.group(1) if m else None
    if sp == "Prunus_persica":
        m = re.match(r"^(Pp0[1-8])$", raw_chrom)
        return m.group(1) if m else None
    return None


def _strip_prefix(sp: str, raw_id: str) -> str:
    """Strip LegumeInfo collection prefix or Phytozome trailing .p/.v2.1."""
    if sp == "Prunus_persica":
        s = re.sub(r"\.p$", "", raw_id)
        s = re.sub(r"\.v2\.1$", "", s)
        return s
    # LegumeInfo format: <gen>.<acc>.gnmX.annY.<gene_or_tx>
    parts = raw_id.split(".", 4)
    if len(parts) == 5 and parts[2].startswith("gnm") and parts[3].startswith("ann"):
        return parts[4]
    return raw_id


def _read_proteins(pep_gz: Path, sp: str) -> tuple[dict[str, str], dict[str, int]]:
    """Return (clean_id -> seq, clean_id -> length)."""
    seqs: dict[str, list[str]] = {}
    cur_id: str | None = None
    with gzip.open(pep_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                raw_id = line[1:].strip().split()[0]
                cid = _strip_prefix(sp, raw_id)
                cur_id = cid
                seqs[cid] = []
            elif cur_id is not None:
                seqs[cur_id].append(line.strip())
    joined = {}
    for k, v in seqs.items():
        s = "".join(v).rstrip(".*").replace(".", "*")
        if not s:
            s = "X"
        joined[k] = s
    lens = {k: len(v.replace("*", "")) for k, v in joined.items()}
    return joined, lens


def _build_species(
    sp: str,
    gff_gz: Path,
    pep_gz: Path,
    out_bed: Path,
    out_faa: Path,
) -> dict:
    seqs, pep_lens = _read_proteins(pep_gz, sp)

    # Parse mRNA features on main chromosomes; group by parent gene locus
    # best_per_gene[(chrom, parent_gene)] = (pep_len, span, clean_tx_id, start, end, strand)
    best_per_gene: dict[tuple[str, str], tuple[int, int, str, int, int, str]] = {}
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
            raw_id = attrs.get("ID", "")
            raw_name = attrs.get("Name", "")
            raw_parent = attrs.get("Parent", raw_id)

            cid = _strip_prefix(sp, raw_id)
            if cid not in pep_lens and raw_name:
                alt = _strip_prefix(sp, raw_name)
                if alt in pep_lens:
                    cid = alt
            if cid not in pep_lens:
                continue
            n_mrna_matched += 1
            parent_clean = _strip_prefix(sp, raw_parent)
            plen = pep_lens[cid]
            cand = (plen, e - s, cid, s, e, strand)
            key = (chrom, parent_clean)
            prev = best_per_gene.get(key)
            if prev is None or (cand[0], cand[1], cand[2]) > (prev[0], prev[1], prev[2]):
                best_per_gene[key] = cand

    # Collapse any overlapping same-strand loci on the same chromosome to 1 longest representative
    by_chr_strand: dict[tuple[str, str], list[tuple[int, int, int, str]]] = defaultdict(list)
    for (chrom, _parent), (plen, _span, cid, s, e, strand) in best_per_gene.items():
        by_chr_strand[(chrom, strand)].append((s, e, plen, cid))

    by_chr: dict[str, list[tuple[int, int, str, str]]] = defaultdict(list)
    n_collapsed = 0
    for (chrom, strand), items in by_chr_strand.items():
        items.sort(key=lambda x: (x[0], x[1], x[3]))
        cur_end = -1
        cluster: list[tuple[int, int, str, int, int]] = []
        for s, e, plen, cid in items:
            if not cluster or s < cur_end:
                cluster.append((plen, e - s, cid, s, e))
                cur_end = max(cur_end, e)
            else:
                n_collapsed += len(cluster) - 1
                _, _, best_cid, best_s, best_e = max(cluster, key=lambda x: (x[0], x[1], x[2]))
                by_chr[chrom].append((best_s, best_e, best_cid, strand))
                cluster = [(plen, e - s, cid, s, e)]
                cur_end = e
        if cluster:
            n_collapsed += len(cluster) - 1
            _, _, best_cid, best_s, best_e = max(cluster, key=lambda x: (x[0], x[1], x[2]))
            by_chr[chrom].append((best_s, best_e, best_cid, strand))

    out_bed.parent.mkdir(parents=True, exist_ok=True)
    out_faa.parent.mkdir(parents=True, exist_ok=True)
    kept_ids: list[str] = []
    with out_bed.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["chr", "gene_id", "start", "end", "strand", "order"])
        for chrom in sorted(by_chr):
            rows = sorted(by_chr[chrom], key=lambda x: (x[0], x[1], x[2]))
            for order, (s, e, cid, strand) in enumerate(rows, start=1):
                w.writerow([chrom, cid, s, e, strand, order])
                kept_ids.append(cid)

    with out_faa.open("w", encoding="utf-8") as fh:
        for cid in kept_ids:
            seq = seqs[cid]
            fh.write(f">{cid}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")

    return {
        "n_chr": len(by_chr),
        "n_mrna_main": n_mrna_main,
        "n_mrna_matched": n_mrna_matched,
        "n_gene_loci": len(best_per_gene),
        "n_overlap_collapsed": n_collapsed,
        "n_genes_final": len(kept_ids),
        "chromosomes": sorted(by_chr),
    }


def _audit_table_s1(beds_dir: Path) -> dict[str, dict]:
    """Check how well Table S1 gene rows map to our prepared BEDs."""
    slot_to_sp = {
        "Pv": "Phaseolus_vulgaris",
        "Ad": "Arachis_duranensis",
        "Ai": "Arachis_ipaensis",
        "Cc": "Cajanus_cajan",
        "Ca": "Cicer_arietinum",
        "Lj": "Lotus_japonicus",
        "Mt": "Medicago_truncatula",
        "Vr": "Vigna_radiata",
        "Gm1": "Glycine_max",
        "Gm2": "Glycine_max",
        "Pp": "Prunus_persica",
    }
    bed_by_sp: dict[str, list[dict]] = {}
    id_index: dict[str, dict[str, str]] = {}
    chr_intervals: dict[str, dict[str, list[tuple[int, int, str]]]] = {}
    for sp in set(slot_to_sp.values()):
        rows = list(csv.DictReader((beds_dir / f"{sp}.bed").open(encoding="utf-8"), delimiter="\t"))
        bed_by_sp[sp] = rows
        idx: dict[str, str] = {}
        cint: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
        for r in rows:
            gid = r["gene_id"]
            idx[gid] = gid
            # Also index stem without trailing .1 / .2 transcript suffix
            stem = re.sub(r"\.\d+$", "", gid)
            idx.setdefault(stem, gid)
            # Cajanus underscore vs dot normalization
            idx.setdefault(gid.replace("_", "."), gid)
            idx.setdefault(stem.replace("_", "."), gid)
            cint[r["chr"]].append((int(r["start"]), int(r["end"]), gid))
        id_index[sp] = idx
        chr_intervals[sp] = cint

    s1_rows = list(csv.DictReader((INPUTS / "paper_table_s1_genes.tsv").open(encoding="utf-8"), delimiter="\t"))
    report: dict[str, dict] = {}
    for slot, sp in slot_to_sp.items():
        n_total = 0
        n_id_hit = 0
        n_coord_hit = 0
        idx = id_index[sp]
        cint = chr_intervals[sp]
        for r in s1_rows:
            gid = r[f"{slot}_gene_id"]
            if gid == "NA":
                continue
            n_total += 1
            stem = re.sub(r"\.\d+$", "", gid)
            if gid in idx or stem in idx or gid.replace("_", ".") in idx or stem.replace("_", ".") in idx:
                n_id_hit += 1
            else:
                chrom = r[f"{slot}_chr"]
                st, en = int(r[f"{slot}_start"]), int(r[f"{slot}_end"])
                if any(s <= en and st <= e for s, e, _ in cint.get(chrom, ())):
                    n_coord_hit += 1
        report[slot] = {
            "species": sp,
            "n_s1_genes": n_total,
            "n_id_hit": n_id_hit,
            "n_coord_fallback": n_coord_hit,
            "total_hit_rate": round((n_id_hit + n_coord_hit) / max(1, n_total), 4),
        }
    return report


def main() -> int:
    manifest = json.loads(RAW_MANIFEST.read_text(encoding="utf-8"))
    beds_dir = CACHE / "beds"
    prot_dir = CACHE / "proteins"
    panel_rows = []
    for sp, info in sorted(manifest.items()):
        out_bed = beds_dir / f"{sp}.bed"
        out_faa = prot_dir / f"{sp}.faa"
        stats = _build_species(
            sp=sp,
            gff_gz=REPO / info["gff3"],
            pep_gz=REPO / info["protein"],
            out_bed=out_bed,
            out_faa=out_faa,
        )
        assert stats["n_chr"] == info["expected_chr"], (
            f"{sp}: expected {info['expected_chr']} chrs, got {stats['n_chr']} ({stats['chromosomes']})"
        )
        print(
            f"{sp:22s} chr={stats['n_chr']:2d} mRNA={stats['n_mrna_main']:6d} "
            f"loci={stats['n_gene_loci']:5d} collapsed={stats['n_overlap_collapsed']:4d} "
            f"final={stats['n_genes_final']:5d}",
            flush=True,
        )
        panel_rows.append({
            "label": sp,
            "short": info["short"],
            "source": info["source"],
            "version": info["version"],
            "n_chr": stats["n_chr"],
            "n_genes": stats["n_genes_final"],
            "bed": str(out_bed.relative_to(REPO)),
            "protein": str(out_faa.relative_to(REPO)),
        })

    INPUTS.mkdir(parents=True, exist_ok=True)
    with (INPUTS / "panel_genomes.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(panel_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(panel_rows)

    audit = _audit_table_s1(beds_dir)
    print("\n=== Table S1 Gene Crosswalk Audit ===")
    for slot, rec in audit.items():
        print(
            f"  {slot:3s} ({rec['species']:20s}): {rec['n_id_hit']}/{rec['n_s1_genes']} ID-match, "
            f"+{rec['n_coord_fallback']} coord-match => {rec['total_hit_rate']*100:.2f}%"
        )
    (INPUTS / "table_s1_crosswalk_audit.json").write_text(
        json.dumps(audit, indent=2) + "\n", encoding="utf-8"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
