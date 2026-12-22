#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Parse Deakin et al. (2013) BMC Evol Biol 13:258 Additional file 1 (FISH gene map)
and encode the FISH + chromosome-painting ancestral marsupial karyotype targets
(2n=14: M1-M6 + MX; conserved segments C1-C19; 12 ancestral inter-segment adjacencies).
"""

from __future__ import annotations

import csv
import json
import re
import zipfile
import xml.etree.ElementTree as ET
import os
from pathlib import Path


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

BENCH = Path(__file__).resolve().parents[1]
INPUTS = BENCH / "inputs"
PAPER_XLSX = Path(os.environ.get("MARSUPIAL_CACHE", str(_resolve_data_root() / "marsupial_deakin2013"))).expanduser() / "paper/supp/1471-2148-13-258-S1.xlsx"

# Ancestral marsupial karyotype (Deakin et al. 2013 Fig. 9A & Additional file 2):
# 2n = 14 (6 autosomes + X = 7 haploid chromosomes), composed of C1-C19 segments
ANCESTRAL_MARSUPIAL_KARYOTYPE = {
    "M1": ["C1", "C2", "C3", "C4", "C5", "C6"],
    "M2": ["C8", "C7", "C9"],
    "M3": ["C10", "C12", "C11"],
    "M4": ["C13", "C14"],
    "M5": ["C15", "C16"],
    "M6": ["C17", "C18"],
    "MX": ["C19"],
}

SEG_TO_ANC_CHR = {
    seg: anc for anc, segs in ANCESTRAL_MARSUPIAL_KARYOTYPE.items() for seg in segs
}

# 12 FISH/painting-supported ancestral inter-segment adjacencies along M1-M6
ANCESTRAL_SEGMENT_ADJACENCIES = [
    {"anc_chr": anc, "seg1": segs[i], "seg2": segs[i + 1]}
    for anc, segs in ANCESTRAL_MARSUPIAL_KARYOTYPE.items()
    for i in range(len(segs) - 1)
]

# Extant chromosome compositions from Deakin 2013 Fig. 6 & Additional file 2
# (chromosome labels match NCBI RefSeq canonical labels)
EXTANT_SEGMENT_MAPS = {
    "Monodelphis_domestica": {
        "diploid_2n": 18,
        "chromosomes": {
            "1": ["C8", "C7", "C9"],
            "2": ["C13", "C14"],
            "3": ["C4", "C5", "C6"],
            "4": ["C12", "C11"],
            "5": ["C17", "C18"],
            "6": ["C2", "C1", "C3"],
            "7": ["C10", "C12"],
            "8": ["C15", "C16"],
            "X": ["C19"],
        },
        "rearrangements_from_M": [
            "M1 fission between C3 and C4 -> Chr6 (C1-C3) + Chr3 (C4-C6)",
            "M3 fission within C12 -> Chr7 (C10+C12a) + Chr4 (C12b+C11)",
        ],
    },
    "Notamacropus_eugenii": {
        "diploid_2n": 16,
        "chromosomes": {
            "1": ["C1", "C8", "C9"],
            "2": ["C13", "C14"],
            "3": ["C2", "C3", "C15", "C16"],
            "4": ["C4", "C5", "C6"],
            "5": ["C12", "C11"],
            "6": ["C18", "C10"],
            "7": ["C17", "C7"],
            "X": ["C19"],
        },
        "rearrangements_from_M": [
            "M1 split into C1 (Chr1p), C2-C3 (Chr3p), C4-C6 (Chr4)",
            "M2 split: C7 translocated to Chr7q; C8+C9 fused with C1 on Chr1",
            "M3 fission between C10 and C12 -> Chr6q (C10) + Chr5 (C12+C11)",
            "M6 fission between C17 and C18 -> Chr7p (C17) + Chr6p (C18)",
            "4 inter-chromosomal fusions: C1+C8/C9 (Chr1), C2/C3+C15/C16 (Chr3), C18+C10 (Chr6), C17+C7 (Chr7)",
        ],
    },
    "Sminthopsis_crassicaudata": {
        "diploid_2n": 14,
        "chromosomes": {
            "1": ["C1", "C2", "C3", "C4", "C5", "C6"],
            "2": ["C8", "C7", "C9"],
            "3": ["C10", "C12", "C11"],
            "4": ["C13", "C14"],
            "5": ["C15", "C16"],
            "6": ["C17", "C18"],
            "X": ["C19"],
        },
        "rearrangements_from_M": [
            "Retains all 7 ancestral 2n=14 chromosomes; intrachromosomal rearrangements in M1 (C2-C1a-C4a-C3-C1b-C4b-C5-C6)",
        ],
    },
    "Trichosurus_vulpecula": {
        "diploid_2n": 20,
        "note": "Additional file 2 draws 9 autosomes + X (2n=20) with a label typo '2n=18'.",
        "rearrangements_from_M": [
            "M4 fission separating C13 and C14 (explicitly discussed in Deakin 2013)",
            "Fusion of C10 (from M3) with C14 (from M4)",
            "M1 fission into C1-C2 and C3-C6",
            "M2 fission into C8-C7 and C9",
            "M3 fission into C10 and C12-C11",
        ],
    },
    "Sarcophilus_harrisii": {
        "diploid_2n": 14,
        "note": "2n=14 ancestral karyotype (Dasyuridae); Chr1/Chr2 numbering swapped vs M1/M2 in some references, verified empirically from RefSeq.",
        "rearrangements_from_M": [
            "Retains all 7 ancestral 2n=14 chromosomes",
        ],
    },
    "Dromiciops_gliroides": {
        "diploid_2n": 14,
        "rearrangements_from_M": ["Basal Australidelphia (Microbiotheria), 2n=14"],
    },
    "Gracilinanus_agilis": {
        "diploid_2n": 14,
        "rearrangements_from_M": ["Ameridelphia (Didelphimorphia), 2n=14"],
    },
}

# Paper node target haploid chromosome counts
PAPER_NODE_TARGETS = {
    "Marsupialia": {"n_chr": 7, "diploid_2n": 14, "source": "Deakin et al. 2013 Fig. 9A (6 autosomes + X)"},
    "Australidelphia": {"n_chr": 7, "diploid_2n": 14, "source": "Deakin et al. 2013 (basal 2n=14)"},
    "Eometatheria": {"n_chr": 7, "diploid_2n": 14, "source": "Deakin et al. 2013 (2n=14)"},
    "Dasyuridae": {"n_chr": 7, "diploid_2n": 14, "source": "Deakin et al. 2013 (2n=14)"},
    "Ameridelphia": {"n_chr": 7, "diploid_2n": 14, "source": "Deakin et al. 2013 (2n=14 vs Mdo 2n=18)"},
    "Diprotodontia": {"n_chr": 7, "diploid_2n": 14, "source": "Ancestral Diprotodontia prior to Meu/Tvu fissions"},
    "Theria": {"n_chr": 19, "diploid_2n": 38, "source": "Deakin et al. 2013 Fig. 9B (putative 2n=38 / 19 haploid)"},
}

# Exact symbol normalizations for typos/legacy names in S1.xls
SYMBOL_FIXES = {
    "BRCA117_41": "BRCA1",
    "PPR!R3F": "PPP1R3F",
    "SNPRB'": "SNRPB",
    "CLCAC3": "CLCA3",
    "KIAA0020": "PUM3",
    "LPPR1": "PLPPR1",
    "MGEA5": "OGA",
    "C17orf76": "FAM211A",
    "C17orf101": "OGFOD3",
    "C6orf190": "THEMIS",
    "C22orf28": "RTCB",
    "C7orf23": "DMTF1",
    "C2orf29": "CNOT11",
    "C6orf47": "C6orf47",
    "BAT1": "DDX39B",
    "BAT2": "PRRC2A",
    "BAT3": "BAG6",
    "MKL1": "MRTFA",
    "GLT8D3": "GXYLT1",
    "CORTBP2": "CTTNBP2",
    "FVT1": "KDSR",
    "POLS": "TENT4A",
    "KIAA1012": "TRAPPC8",
    "ELTD1": "ADGRL4",
    "FAM69A": "DIPK1A",
    "NT5C3": "NT5C3A",
    "TXNDC3": "NME8",
    "KIAA0368": "ECPAS",
    "ERAF": "AHSP",
    "SMCR7": "MIEF2",
    "SPERT": "CBY2",
    "WDR69": "DAW1",
    "MINA": "RIOX2",
    "RAPGDS1": "RAP1GDS1",
    "LMO6": "SYAP1",
    "JARID1C": "KDM5C",
    "RNF12": "RLIM",
    "T": "TBXT",
    "HNRPM": "HNRNPM",
    "p100": "SND1",
    "MTERF": "MTERF1",
    "DROSHA1": "DROSHA",
}

# Boundary landmark gene symbols from Deakin et al. 2013 Figs. 2, 3, 4
# Within each wallaby chromosome sheet, rows are in p-telomere -> q-telomere FISH order.
SEGMENT_TRANSITIONS = {
    "1": [("C1", None), ("C8", "CENTROMERE"), ("C9", "BAZ1A")],
    "2": [("Meu2p", None), ("C13", "CENTROMERE"), ("C14", "MXRA7")],
    "3": [("C2", None), ("C3", "FBLN2"), ("C15", "CENTROMERE"), ("C16", "ECHDC3")],
    "4": [("C4", None), ("C5", "CENTROMERE"), ("C6", "CHFR")],
    "6": [("C18", None), ("C10", "CENTROMERE")],
    "7": [("C17", None), ("C7", "CENTROMERE")],
    "X": [("C19", None)],
}


def _read_xlsx_sheets(xlsx_path: Path) -> dict[str, list[dict[str, str]]]:
    ns = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    out: dict[str, list[dict[str, str]]] = {}
    with zipfile.ZipFile(xlsx_path) as z:
        ss = [
            "".join(si.itertext())
            for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("s:si", ns)
        ]
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        for idx, el in enumerate(wb.findall(".//s:sheet", ns), start=1):
            name = el.attrib.get("name", f"Sheet{idx}")
            sp = f"xl/worksheets/sheet{idx}.xml"
            if sp not in z.namelist():
                continue
            sroot = ET.fromstring(z.read(sp))
            rows = []
            for r in sroot.findall(".//s:row", ns):
                vals: dict[str, str] = {}
                for c in r.findall("s:c", ns):
                    col = "".join(ch for ch in c.attrib.get("r", "") if ch.isalpha())
                    t = c.attrib.get("t", "")
                    v = c.find("s:v", ns)
                    if v is None:
                        is_el = c.find("s:is", ns)
                        val = "".join(is_el.itertext()) if is_el is not None else ""
                    elif t == "s":
                        val = ss[int(v.text)]
                    else:
                        val = v.text or ""
                    if val.strip():
                        vals[col] = val.strip()
                if vals:
                    rows.append(vals)
            out[name] = rows
    return out


def _is_citation_row(gene_text: str) -> bool:
    if len(gene_text) > 75 and ("(" in gene_text or "." in gene_text):
        return True
    if re.search(r"\b(19|20)\d{2}\b", gene_text) and len(gene_text) > 30:
        return True
    if gene_text.startswith("All previously mapped"):
        return True
    return False


def _parse_loc(raw: str) -> tuple[str, str]:
    raw = raw.strip()
    if not raw or "no " in raw.lower() or "not in" in raw.lower() or "orthologue" in raw.lower():
        return "unknown", "unknown"
    m = re.match(r"^([0-9XY]+|Un)[_-](\d+(?:\.\d+)?)", raw)
    if m:
        return m.group(1), m.group(2)
    m2 = re.match(r"^([0-9XY]+)[pq]", raw)
    if m2:
        return m2.group(1), "unknown"
    return "unknown", "unknown"


def _split_gene_cell(raw_gene: str) -> list[str]:
    # Strip parenthetical notes like "(MHC Class I)", "(ENSM14394)", "(K5)", "(defensins) 1276"
    s = re.sub(r"\([^)]*\)", "", raw_gene).strip()
    # Split comma-separated genes on the same BAC
    parts = [p.strip() for p in re.split(r"[,;]", s) if p.strip()]
    out = []
    for p in parts:
        # Remove trailing numeric clone tags like "DEFB 1276"
        p = re.sub(r"\s+\d+$", "", p).strip()
        if p:
            out.append(p)
    return out


def parse_s1(xlsx_path: Path) -> list[dict]:
    sheets = _read_xlsx_sheets(xlsx_path)
    records = []
    for sheet_name, rows in sheets.items():
        if not sheet_name.startswith("Chr "):
            continue
        w_chr = sheet_name.replace("Chr ", "").strip()
        transitions = SEGMENT_TRANSITIONS.get(w_chr, [])
        cur_seg = transitions[0][0] if transitions else "unknown"
        arm = "p" if w_chr != "X" else "q"
        row_order = 0

        for r in rows:
            # Skip headers
            if r.get("A") == "Gene" or (set(r.keys()) <= {"F", "G"} and r.get("F") == "Chr_Mb"):
                continue
            # Check centromere row
            if any("CENTROMERE" in v.upper() for v in r.values()):
                arm = "q"
                for seg, trigger in transitions:
                    if trigger == "CENTROMERE":
                        cur_seg = seg
                continue
            raw_gene = r.get("A", "").strip()
            if not raw_gene or _is_citation_row(raw_gene):
                continue

            # Check gene-landmark segment transition
            genes = _split_gene_cell(raw_gene)
            for seg, trigger in transitions:
                if trigger and trigger != "CENTROMERE":
                    if any(g.upper() == trigger.upper() or SYMBOL_FIXES.get(g, g).upper() == trigger.upper() for g in genes):
                        cur_seg = seg

            band = r.get("E", "").strip() or "unknown"
            mdo_chr, mdo_mb = _parse_loc(r.get("F", ""))
            hsa_chr, hsa_mb = _parse_loc(r.get("G", ""))
            source = "Deakin2013_new" if r.get("C") else (r.get("B", "previously_mapped") or "previously_mapped")
            if source.startswith("AC") or len(source) == 24 and set(source) <= set("ACGT"):
                source = "Deakin2013_new"

            row_order += 1
            for g in genes:
                norm = SYMBOL_FIXES.get(g, g)
                anc_chr = SEG_TO_ANC_CHR.get(cur_seg, "unknown")
                records.append({
                    "wallaby_chr": w_chr,
                    "wallaby_arm": arm,
                    "fish_order": row_order,
                    "raw_gene": g,
                    "gene_symbol": norm,
                    "band": band,
                    "conserved_segment": cur_seg,
                    "ancestral_chr": anc_chr,
                    "opossum_monDom5_chr": mdo_chr,
                    "opossum_monDom5_mb": mdo_mb,
                    "human_chr": hsa_chr,
                    "human_mb": hsa_mb,
                    "mapping_source": source,
                })
    return records


def main() -> int:
    if not PAPER_XLSX.is_file():
        raise SystemExit(f"Missing converted S1.xlsx: {PAPER_XLSX}")

    records = parse_s1(PAPER_XLSX)
    INPUTS.mkdir(parents=True, exist_ok=True)

    tsv_path = INPUTS / "paper_fish_genes.tsv"
    fields = list(records[0].keys())
    with tsv_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(records)

    # Summarize counts by chromosome and conserved segment
    by_chr: dict[str, int] = {}
    by_seg: dict[str, int] = {}
    for rec in records:
        by_chr[rec["wallaby_chr"]] = by_chr.get(rec["wallaby_chr"], 0) + 1
        by_seg[rec["conserved_segment"]] = by_seg.get(rec["conserved_segment"], 0) + 1

    targets = {
        "paper": {
            "citation": "Deakin JE et al. (2013) BMC Evolutionary Biology 13:258",
            "doi": "10.1186/1471-2148-13-258",
            "pmcid": "PMC4222502",
        },
        "ancestral_marsupial_karyotype": ANCESTRAL_MARSUPIAL_KARYOTYPE,
        "segment_to_ancestral_chr": SEG_TO_ANC_CHR,
        "ancestral_inter_segment_adjacencies": ANCESTRAL_SEGMENT_ADJACENCIES,
        "extant_segment_maps": EXTANT_SEGMENT_MAPS,
        "node_targets": PAPER_NODE_TARGETS,
        "fish_map_summary": {
            "total_gene_entries": len(records),
            "unique_symbols": len({r["gene_symbol"] for r in records}),
            "by_wallaby_chr": by_chr,
            "by_conserved_segment": dict(sorted(by_seg.items())),
            "note": "Wallaby Chr 5 (C11+C12) was mapped in Deakin et al. 2008 and omitted from S1.xls; C11/C12 are evaluated via complete painting-segment boxes (opossum Chr4+Chr7 / wallaby Chr5).",
        },
    }
    targets_path = INPUTS / "paper_targets.json"
    targets_path.write_text(json.dumps(targets, indent=2) + "\n", encoding="utf-8")

    print(f"Parsed {len(records)} FISH gene entries ({targets['fish_map_summary']['unique_symbols']} unique symbols) -> {tsv_path}")
    print("By wallaby chr:", by_chr)
    print("By conserved segment:", dict(sorted(by_seg.items())))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
