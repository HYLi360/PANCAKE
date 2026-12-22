#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Parse Kim et al. (2017) DESCHRAMBLER 300-Kbp ancestral reconstructions (EUT..HUC)
and GRCh37.p13 human gene coordinates into auditable TSV truth tables under inputs/.

Strictly isolated from reconstruction: consumed ONLY by scripts/evaluate_structure.py.
"""

from __future__ import annotations

import csv
import gzip
import json
import os
import urllib.parse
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
EUT_DATA = BENCH_DATA_ROOT / "eutherian_kim2017"
ANCESTORS = ("EUT", "BOR", "EUA", "SIM", "CAT", "GAP", "HUC")


def _strip_chr(c: str) -> str:
    return c[3:] if c.startswith("chr") else c


def _parse_conserved_segments_hg19(path: Path) -> dict[str, tuple[str, int, int, str]]:
    """Return sf_id -> (hg19_chr, start, end, strand) from SFs/Conserved.Segments."""
    out: dict[str, tuple[str, int, int, str]] = {}
    cur_id: str | None = None
    with path.open(encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                cur_id = line[1:].strip().split()[0]
                continue
            if cur_id is not None and line.startswith("hg19.") and cur_id not in out:
                parts = line.split()
                loc = parts[0]
                ori = parts[1] if len(parts) > 1 else "+"
                chrom_part, span = loc.split(":", 1)
                chrom = _strip_chr(chrom_part.split(".", 1)[1])
                s, e = map(int, span.split("-", 1))
                out[cur_id] = (chrom, s, e, ori)
    return out


def _parse_adjs(path: Path) -> dict[tuple[str, str], float]:
    """Return (signed_sf1, signed_sf2) -> DESCHRAMBLER probability from Ancestor.ADJS."""
    probs: dict[tuple[str, str], float] = {}
    with path.open(encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            parts = raw.strip().split()
            if len(parts) < 3:
                continue
            a, b, p = parts[0], parts[1], float(parts[2])
            probs[(a, b)] = p
            # Also store reverse-complement key
            na = a[1:] if a.startswith("-") else f"-{a}"
            nb = b[1:] if b.startswith("-") else f"-{b}"
            probs[(nb, na)] = p
    return probs


def _parse_apcf_order(path: Path) -> list[tuple[str, list[str]]]:
    """Return list of (racf_id, [signed_sf_tokens]) from Ancestor.APCF."""
    racfs: list[tuple[str, list[str]]] = []
    cur_id: str | None = None
    with path.open(encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            if not line or line.startswith(">"):
                continue
            if line.startswith("# APCF"):
                cur_id = line.split()[-1]
            elif cur_id is not None:
                toks = [t for t in line.split() if t != "$"]
                racfs.append((cur_id, toks))
                cur_id = None
    return racfs


def _parse_merged_map(path: Path) -> list[dict]:
    """Parse APCF_hg19.merged.map into ordered synteny blocks."""
    rows: list[dict] = []
    txt = path.read_text(encoding="utf-8", errors="replace")
    for chunk in txt.split(">"):
        chunk = chunk.strip()
        if not chunk:
            continue
        lines = [l.strip() for l in chunk.splitlines() if l.strip()]
        if len(lines) < 3:
            continue
        bid = lines[0]
        ap = lines[1].split()
        hg = lines[2].split()
        racf_id = ap[0].split(".", 1)[1].split(":", 1)[0]
        a0, a1 = map(int, ap[0].split(":", 1)[1].split("-", 1))
        hchr = _strip_chr(hg[0].split(".", 1)[1].split(":", 1)[0])
        h0, h1 = map(int, hg[0].split(":", 1)[1].split("-", 1))
        hori = hg[1] if len(hg) > 1 else "+"
        rows.append({
            "block_id": bid,
            "racf_id": racf_id,
            "apcf_start": a0,
            "apcf_end": a1,
            "hg19_chr": hchr,
            "hg19_start": h0,
            "hg19_end": h1,
            "ori": hori,
        })
    return rows


def _build_curated_lookup(targets: dict) -> dict[str, str]:
    lut: dict[str, str] = {}
    eut_map = targets["curated_complete_chromosome_targets"]["EUT"]["curated_to_raw_apcf"]
    for curated_id, info in eut_map.items():
        for apcf in info["apcfs"]:
            lut[str(apcf)] = curated_id
    for un in targets["curated_complete_chromosome_targets"]["EUT"]["unassigned_racfs"]:
        lut[str(un)] = f"Un{un}"
    return lut


def _parse_grch37_genes(gff_gz: Path, report_txt: Path, out_tsv: Path) -> int:
    seqid_to_chr: dict[str, str] = {}
    with report_txt.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 7:
                continue
            _name, role, mol, loc_type, _gb, _rel, rs = parts[:7]
            if role == "assembled-molecule" and loc_type == "Chromosome" and mol.upper() != "MT":
                seqid_to_chr[rs] = mol.strip()

    rows = []
    seen = set()
    with gzip.open(gff_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            chrom = seqid_to_chr.get(parts[0])
            if chrom is None:
                continue
            attrs = {}
            for tok in parts[8].split(";"):
                if "=" in tok:
                    k, v = tok.split("=", 1)
                    attrs[k] = urllib.parse.unquote(v)
            if attrs.get("gene_biotype", "") != "protein_coding":
                continue
            sym = attrs.get("Name", "") or attrs.get("gene", "")
            gene_id = ""
            for dbx in attrs.get("Dbxref", "").split(","):
                if dbx.startswith("GeneID:"):
                    gene_id = dbx.split(":", 1)[1]
                    break
            if not sym:
                continue
            s0 = max(0, int(parts[3]) - 1)
            e = int(parts[4])
            strand = parts[6] if parts[6] in ("+", "-") else "+"
            key = (chrom, sym)
            if key in seen:
                continue
            seen.add(key)
            rows.append({
                "gene_symbol": sym,
                "ncbi_gene_id": gene_id,
                "hg19_chr": chrom,
                "hg19_start": s0,
                "hg19_end": e,
                "hg19_strand": strand,
            })

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=["gene_symbol", "ncbi_gene_id", "hg19_chr", "hg19_start", "hg19_end", "hg19_strand"],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(rows)
    return len(rows)


def main() -> int:
    targets = json.loads((INPUTS / "paper_targets.json").read_text(encoding="utf-8"))
    eut_curated_lut = _build_curated_lookup(targets)

    out_desc = INPUTS / "deschrambler"
    out_desc.mkdir(parents=True, exist_ok=True)

    summary = {}
    for anc in ANCESTORS:
        d = EUT_DATA / "deschrambler_supp" / anc / anc / "300Kbp"
        sfs_hg19 = _parse_conserved_segments_hg19(d / "SFs" / "Conserved.Segments")
        adj_probs = _parse_adjs(d / "Ancestor.ADJS")
        apcf_order = _parse_apcf_order(d / "Ancestor.APCF")
        merged_blocks = _parse_merged_map(d / "APCF_hg19.merged.map")

        sf_rows = []
        adj_rows = []
        for racf_id, toks in apcf_order:
            curated = eut_curated_lut.get(racf_id, racf_id) if anc == "EUT" else racf_id
            prev_tok = None
            for pos_idx, tok in enumerate(toks, start=1):
                ori = "-" if tok.startswith("-") else "+"
                sf_id = tok[1:] if tok.startswith("-") else tok
                hc, hs, he, hori = sfs_hg19.get(sf_id, ("NA", -1, -1, "+"))
                p_prev = adj_probs.get((prev_tok, tok), -1.0) if prev_tok is not None else -1.0
                sf_rows.append({
                    "ancestor": anc,
                    "racf_id": racf_id,
                    "curated_chr": curated,
                    "racf_pos_idx": pos_idx,
                    "sf_id": sf_id,
                    "racf_ori": ori,
                    "hg19_chr": hc,
                    "hg19_start": hs,
                    "hg19_end": he,
                    "hg19_ori": hori,
                    "adj_prob_prev": f"{p_prev:.6f}" if p_prev >= 0 else "NA",
                })
                if prev_tok is not None:
                    p_ori = "-" if prev_tok.startswith("-") else "+"
                    p_sf = prev_tok[1:] if prev_tok.startswith("-") else prev_tok
                    phc = sfs_hg19.get(p_sf, ("NA", -1, -1, "+"))[0]
                    adj_rows.append({
                        "ancestor": anc,
                        "racf_id": racf_id,
                        "curated_chr": curated,
                        "sf1": p_sf,
                        "ori1": p_ori,
                        "sf2": sf_id,
                        "ori2": ori,
                        "hg19_chr1": phc,
                        "hg19_chr2": hc,
                        "inter_hg19_chr": "1" if (phc != hc and phc != "NA" and hc != "NA") else "0",
                        "prob": f"{p_prev:.6f}" if p_prev >= 0 else "NA",
                    })
                prev_tok = tok

        with (out_desc / f"sfs_{anc}.tsv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(sf_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(sf_rows)

        with (out_desc / f"adjacencies_{anc}.tsv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(adj_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(adj_rows)

        for b in merged_blocks:
            b["ancestor"] = anc
            b["curated_chr"] = eut_curated_lut.get(b["racf_id"], b["racf_id"]) if anc == "EUT" else b["racf_id"]
        with (out_desc / f"blocks_{anc}.tsv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(merged_blocks[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(merged_blocks)

        n_inter = sum(1 for a in adj_rows if a["inter_hg19_chr"] == "1")
        summary[anc] = {
            "n_racf": len(apcf_order),
            "n_sfs": len(sf_rows),
            "n_sf_adjs": len(adj_rows),
            "n_inter_hg19_chr_adjs": n_inter,
            "n_merged_blocks": len(merged_blocks),
        }
        print(
            f"[{anc}] racfs={len(apcf_order):2d} sfs={len(sf_rows):4d} "
            f"adjs={len(adj_rows):4d} inter_hsa_chr={n_inter:2d} merged_blocks={len(merged_blocks):3d}",
            flush=True,
        )

    g37_dir = EUT_DATA / "paper_supp" / "grch37"
    n_g37 = _parse_grch37_genes(
        g37_dir / "GCF_000001405.25_GRCh37.p13_genomic.gff.gz",
        g37_dir / "GCF_000001405.25_GRCh37.p13_assembly_report.txt",
        INPUTS / "grch37_genes.tsv",
    )
    print(f"[GRCh37] parsed {n_g37} protein-coding nuclear genes -> inputs/grch37_genes.tsv", flush=True)
    summary["grch37_protein_coding_genes"] = n_g37
    (INPUTS / "deschrambler_parse_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
