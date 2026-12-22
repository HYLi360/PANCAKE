#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Parse Ren et al. (2019) Table S1 and Table S2 XLSX files into clean TSVs
and construct conserved multi-clade marker adjacency reference tables.
"""

from __future__ import annotations

import csv
import json
import re
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
BENCH = Path(__file__).resolve().parents[1]
DOWNLOADS = REPO / "data" / "external" / "legume_ren2019" / "downloads"
INPUTS = BENCH / "inputs"

SLOTS = [
    ("Pv", "Phaseolus_vulgaris"),
    ("Ad", "Arachis_duranensis"),
    ("Ai", "Arachis_ipaensis"),
    ("Cc", "Cajanus_cajan"),
    ("Ca", "Cicer_arietinum"),
    ("Lj", "Lotus_japonicus"),
    ("Mt", "Medicago_truncatula"),
    ("Vr", "Vigna_radiata"),
    ("Gm1", "Glycine_max"),
    ("Gm2", "Glycine_max"),
    ("Pp", "Prunus_persica"),
]

MATCH_RE = re.compile(r"^matches=([^:]+):(\d+)\.\.(\d+)$")


def _col_index(cell_ref: str) -> int:
    col = 0
    for ch in cell_ref:
        if "A" <= ch <= "Z":
            col = col * 26 + (ord(ch) - ord("A") + 1)
        else:
            break
    return col - 1


def read_xlsx_sheet2(path: Path) -> list[list[str]]:
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(path) as zf:
        sst = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root.findall("m:si", ns):
                sst.append("".join(t.text or "" for t in si.findall(".//m:t", ns)))
        sroot = ET.fromstring(zf.read("xl/worksheets/sheet2.xml"))
        rows: list[list[str]] = []
        for row in sroot.findall(".//m:sheetData/m:row", ns):
            cells = row.findall("m:c", ns)
            if not cells:
                continue
            max_idx = max(_col_index(c.attrib.get("r", "A1")) for c in cells)
            vals = [""] * (max_idx + 1)
            for c in cells:
                idx = _col_index(c.attrib.get("r", "A1"))
                ctype = c.attrib.get("t")
                v = c.find("m:v", ns)
                if v is None:
                    is_el = c.find("m:is", ns)
                    val = "".join(x.text or "" for x in is_el.findall(".//m:t", ns)) if is_el is not None else ""
                elif ctype == "s":
                    val = sst[int(v.text)]
                else:
                    val = v.text or ""
                vals[idx] = val.strip()
            rows.append(vals)
        return rows


def parse_marker_table(path: Path, prefix: str) -> tuple[list[dict], list[dict]]:
    raw_rows = read_xlsx_sheet2(path)
    markers: list[dict] = []
    genes: list[dict] = []
    marker_idx = 0
    current_marker_id = None
    gene_in_marker = 0
    for row in raw_rows:
        if len(row) > 1 and row[1] == "DAGchainer":
            marker_idx += 1
            current_marker_id = f"{prefix}_{marker_idx:04d}"
            gene_in_marker = 0
            rec: dict[str, object] = {
                "marker_id": current_marker_id,
                "marker_index": marker_idx,
                "Pv_chr": row[0],
                "Pv_start": int(row[2]),
                "Pv_end": int(row[3]),
                "Pv_n_genes": int(row[4]),
                "Pv_ori": "+",
            }
            n_present_legume_slots = 1  # Pv always present
            n_present_species = 1
            gm_present = False
            for slot_idx, (slot, _genome) in enumerate(SLOTS[1:], start=0):
                base = 5 + slot_idx * 3
                ori = row[base] if base < len(row) else "NA"
                mstr = row[base + 1] if base + 1 < len(row) else "NA"
                ng = row[base + 2] if base + 2 < len(row) else "0"
                m = MATCH_RE.match(mstr)
                if m and ori in {"+", "-"}:
                    chr_name, st, en = m.group(1), int(m.group(2)), int(m.group(3))
                    n_g = int(ng)
                    rec[f"{slot}_chr"] = chr_name
                    rec[f"{slot}_start"] = st
                    rec[f"{slot}_end"] = en
                    rec[f"{slot}_ori"] = ori
                    rec[f"{slot}_n_genes"] = n_g
                    if slot != "Pp":
                        n_present_legume_slots += 1
                        if slot in {"Gm1", "Gm2"}:
                            gm_present = True
                        else:
                            n_present_species += 1
                else:
                    rec[f"{slot}_chr"] = "NA"
                    rec[f"{slot}_start"] = "NA"
                    rec[f"{slot}_end"] = "NA"
                    rec[f"{slot}_ori"] = "NA"
                    rec[f"{slot}_n_genes"] = 0
            if gm_present:
                n_present_species += 1
            rec["n_legume_species"] = n_present_species
            rec["n_legume_slots"] = n_present_legume_slots
            rec["has_outgroup_Pp"] = int(rec["Pp_chr"] != "NA")
            markers.append(rec)
        else:
            if current_marker_id is None:
                continue
            gene_in_marker += 1
            grec: dict[str, object] = {
                "marker_id": current_marker_id,
                "marker_index": marker_idx,
                "row_in_marker": gene_in_marker,
            }
            for slot_idx, (slot, _genome) in enumerate(SLOTS):
                base = slot_idx * 5
                vals = [row[base + k] if base + k < len(row) else "NA" for k in range(5)]
                grec[f"{slot}_chr"] = vals[0] or "NA"
                grec[f"{slot}_gene_id"] = vals[1] or "NA"
                grec[f"{slot}_start"] = vals[2] or "NA"
                grec[f"{slot}_end"] = vals[3] or "NA"
                grec[f"{slot}_ori"] = vals[4] or "NA"
            genes.append(grec)
    return markers, genes


def write_tsv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    fields = list(rows[0].keys())
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def main() -> int:
    INPUTS.mkdir(parents=True, exist_ok=True)
    s1_markers, s1_genes = parse_marker_table(DOWNLOADS / "nph15770-sup-0003-tables1.xlsx", "M")
    s2_markers, s2_genes = parse_marker_table(DOWNLOADS / "nph15770-sup-0004-tables2.xlsx", "C")

    write_tsv(INPUTS / "paper_table_s1_markers.tsv", s1_markers)
    write_tsv(INPUTS / "paper_table_s1_genes.tsv", s1_genes)
    write_tsv(INPUTS / "paper_table_s2_markers.tsv", s2_markers)
    write_tsv(INPUTS / "paper_table_s2_genes.tsv", s2_genes)

    # Summarize species coverage in Table S1 & S2
    summary = {
        "paper": {
            "citation": "Ren, Huang, Cannon (2019) New Phytologist 223(4):2090-2103",
            "doi": "10.1111/nph.15770",
            "ancestral_chromosome_counts": {
                "A8": 9,
                "A7": 9,
                "A6": 9,
                "A5": 9,
                "A4": 10,
                "A3": 9,
                "A2": 9,
                "A1": 10,
            },
            "extant_chromosome_counts": {
                "Prunus_persica": 8,
                "Arachis_duranensis": 10,
                "Arachis_ipaensis": 10,
                "Cajanus_cajan": 11,
                "Glycine_max": 20,
                "Vigna_radiata": 11,
                "Phaseolus_vulgaris": 11,
                "Lotus_japonicus": 6,
                "Medicago_truncatula": 8,
                "Cicer_arietinum": 8,
            },
            "wgd_events": [
                {"branch": "A5->Glycine_max", "epoch": "Glycine-alpha", "copies": 2},
                {"branch": "Root->A8", "epoch": "Papilionoid-58Mya (pre-A8)", "copies": 2},
            ],
        },
        "table_s1": {
            "n_markers": len(s1_markers),
            "n_gene_rows": len(s1_genes),
            "slot_presence": {
                slot: sum(1 for m in s1_markers if m[f"{slot}_chr"] != "NA")
                for slot, _ in SLOTS
            },
            "mlgo_50pct_presence": {
                slot: sum(
                    1
                    for m in s1_markers
                    if m[f"{slot}_chr"] != "NA"
                    and int(m[f"{slot}_n_genes"]) / max(1, int(m["Pv_n_genes"])) >= 0.5
                )
                for slot, _ in SLOTS
            },
        },
        "table_s2": {
            "n_markers": len(s2_markers),
            "n_gene_rows": len(s2_genes),
            "slot_presence": {
                slot: sum(1 for m in s2_markers if m[f"{slot}_chr"] != "NA")
                for slot, _ in SLOTS
            },
        },
    }
    (INPUTS / "paper_targets.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
