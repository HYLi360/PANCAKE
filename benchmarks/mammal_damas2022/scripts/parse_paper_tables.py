#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Parse Damas et al. (2022) PNAS supplementary Excel datasets (SD01, SD03-SD05,
SD07-SD10, SD12) and Table 1 / Table S1 / Table S6 into clean evaluation-only
reference tables under ``inputs/``.

Truth-isolation note: PANCAKE reconstruction scripts NEVER read any ``paper_*``
file produced here; they are consumed solely by ``scripts/evaluate_structure.py``.
"""

from __future__ import annotations

import csv
import json
import xml.etree.ElementTree as ET
import zipfile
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
SUPP_DIR = Path(os.environ.get("MAMMAL_CACHE_ROOT", str(_resolve_data_root() / "mammal_damas2022"))).expanduser() / "paper/supp"
NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def read_xlsx(path: Path) -> dict[str, list[list[str]]]:
    """Dependency-free XLSX reader preserving every cell as literal text."""
    out: dict[str, list[list[str]]] = {}
    with zipfile.ZipFile(path) as zf:
        sst: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root.findall("m:si", NS):
                sst.append("".join(si.itertext()))
        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rid_to_target = {r.attrib["Id"]: r.attrib["Target"] for r in rels}
        for sh in wb.findall(".//m:sheet", NS):
            name = sh.attrib["name"]
            rid = sh.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]
            target = rid_to_target[rid]
            if not target.startswith("xl/"):
                target = "xl/" + target.lstrip("/")
            sroot = ET.fromstring(zf.read(target))
            rows: list[list[str]] = []
            for row in sroot.findall(".//m:sheetData/m:row", NS):
                vals: list[str] = []
                for c in row.findall("m:c", NS):
                    t = c.attrib.get("t")
                    v = c.find("m:v", NS)
                    isel = c.find("m:is", NS)
                    if t == "s" and v is not None:
                        vals.append(sst[int(v.text)].strip())
                    elif t == "inlineStr" and isel is not None:
                        vals.append("".join(isel.itertext()).strip())
                    elif v is not None and v.text is not None:
                        vals.append(v.text.strip())
                    else:
                        vals.append("")
                if any(vals):
                    rows.append(vals)
            out[name] = rows
    return out


def write_tsv(path: Path, header: list[str], rows: list[list]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(header)
        w.writerows(rows)


def _norm_ori(s: str) -> str:
    s = s.strip()
    if s in {"+", "1", "+1"}:
        return "+"
    if s in {"-", "-1"}:
        return "-"
    return "+"


def _flip_ori(a: str, b: str) -> str:
    return "+" if a == b else "-"


def _chain_human_to_ancestors(sd12: dict[str, list[list[str]]]) -> dict[str, list[dict]]:
    """Compose SD12 pairwise maps bottom-up from Human GRCh38 to each of the
    8 human-lineage ancestors: aPRT, aPMT, aEUC, aEUA, aBOR, aEUT, aTHE, aMAM.

    Each returned segment carries exact Human GRCh38 coordinates mapped to
    ancestral chromosome coordinates and cumulative orientation.
    """
    steps = [
        ("aPRT", "aPRT to Human"),
        ("aPMT", "aPMT to aPRT"),
        ("aEUC", "aEUC to aPMT"),
        ("aEUA", "aEUA to aEUC"),
        ("aBOR", "aBOR to aEUA"),
        ("aEUT", "aEUT to aBOR"),
        ("aTHE", "aTHE to aEUT"),
        ("aMAM", "aMAM to aTHE"),
    ]

    # Current mapping: list of dicts with human_{chr,start,end}, cur_{chr,start,end}, ori
    cur_segs: list[dict] = []
    # Seed directly from 'aPRT to Human'
    rows0 = sd12["aPRT to Human"][1:]
    for r in rows0:
        if len(r) < 7 or not r[0] or not r[3]:
            continue
        cur_segs.append({
            "hsa_chr": str(r[3]),
            "hsa_start": int(float(r[4])),
            "hsa_end": int(float(r[5])),
            "anc_chr": str(r[0]),
            "anc_start": int(float(r[1])),
            "anc_end": int(float(r[2])),
            "ori": _norm_ori(r[6]),
        })

    by_node: dict[str, list[dict]] = {"aPRT": list(cur_segs)}

    for node, sheet_name in steps[1:]:
        # Map rows: parent_chr, p_start, p_end, child_chr, c_start, c_end, ori
        map_by_child: dict[str, list[tuple[int, int, str, int, int, str]]] = {}
        for r in sd12[sheet_name][1:]:
            if len(r) < 7 or not r[0] or not r[3]:
                continue
            p_chr, p_s, p_e = str(r[0]), int(float(r[1])), int(float(r[2]))
            c_chr, c_s, c_e = str(r[3]), int(float(r[4])), int(float(r[5]))
            ori = _norm_ori(r[6])
            map_by_child.setdefault(c_chr, []).append((c_s, c_e, p_chr, p_s, p_e, ori))

        next_segs: list[dict] = []
        for seg in cur_segs:
            c_chr = seg["anc_chr"]
            s_cs, s_ce = seg["anc_start"], seg["anc_end"]
            s_len = max(1, s_ce - s_cs)
            h_len = max(1, seg["hsa_end"] - seg["hsa_start"])
            for mc_s, mc_e, p_chr, p_s, p_e, m_ori in map_by_child.get(c_chr, ()):
                ov_s = max(s_cs, mc_s)
                ov_e = min(s_ce, mc_e)
                if ov_e <= ov_s:
                    continue
                # Project overlap back to Human GRCh38 linearly
                frac_lo = (ov_s - s_cs) / s_len
                frac_hi = (ov_e - s_cs) / s_len
                if seg["ori"] == "+":
                    nh_s = int(round(seg["hsa_start"] + frac_lo * h_len))
                    nh_e = int(round(seg["hsa_start"] + frac_hi * h_len))
                else:
                    nh_s = int(round(seg["hsa_end"] - frac_hi * h_len))
                    nh_e = int(round(seg["hsa_end"] - frac_lo * h_len))
                if nh_e <= nh_s:
                    continue

                # Project overlap forward to parent ancestor linearly
                m_clen = max(1, mc_e - mc_s)
                m_plen = max(1, p_e - p_s)
                m_lo = (ov_s - mc_s) / m_clen
                m_hi = (ov_e - mc_s) / m_clen
                if m_ori == "+":
                    np_s = int(round(p_s + m_lo * m_plen))
                    np_e = int(round(p_s + m_hi * m_plen))
                else:
                    np_s = int(round(p_e - m_hi * m_plen))
                    np_e = int(round(p_e - m_lo * m_plen))
                if np_e <= np_s:
                    continue

                next_segs.append({
                    "hsa_chr": seg["hsa_chr"],
                    "hsa_start": nh_s,
                    "hsa_end": nh_e,
                    "anc_chr": p_chr,
                    "anc_start": np_s,
                    "anc_end": np_e,
                    "ori": _flip_ori(seg["ori"], m_ori),
                })

        next_segs.sort(key=lambda x: (x["anc_chr"], x["anc_start"], x["anc_end"]))
        by_node[node] = next_segs
        cur_segs = next_segs

    return by_node


def main() -> int:
    INPUTS.mkdir(parents=True, exist_ok=True)

    # 1. Exact paper targets (Table S1, Table S6, Table 1)
    targets = {
        "paper": {
            "citation": "Damas et al. (2022) PNAS 119(40):e2209139119",
            "doi": "10.1073/pnas.2209139119",
            "pmc": "PMC9550189",
            "n_extant_mammals": 32,
            "n_outgroups": 2,
            "n_reconstructed_ancestors": 16,
            "sf_resolution_bp": 300000,
        },
        # Table S1: human-, cattle-, and sloth-based RACF counts & curated chromosomes (n = autosomes + X)
        "nodes_table_s1": {
            "aMAM": {"name": "Mammalia", "mya": 177, "human_racfs": 74, "human_chrs": 20, "human_chr_label": "19+X", "cattle_racfs": 41, "cattle_chrs": 18, "sloth_racfs": 64, "sloth_chrs": 20},
            "aTHE": {"name": "Theria", "mya": 159, "human_racfs": 63, "human_chrs": 18, "human_chr_label": "17+X", "cattle_racfs": 39, "cattle_chrs": 18, "sloth_racfs": 60, "sloth_chrs": 18},
            "aEUT": {"name": "Eutheria", "mya": 106, "human_racfs": 26, "human_chrs": 20, "human_chr_label": "19+X", "cattle_racfs": 32, "cattle_chrs": 20, "sloth_racfs": 25, "sloth_chrs": 20},
            "aBOR": {"name": "Boreoeutheria", "mya": 97, "human_racfs": 29, "human_chrs": 23, "human_chr_label": "22+X", "cattle_racfs": 28, "cattle_chrs": 23},
            "aEUA": {"name": "Euarchontoglires", "mya": 90, "human_racfs": 31, "human_chrs": 24, "human_chr_label": "23+X"},
            "aEUC": {"name": "Euarchonta", "mya": 82, "human_racfs": 35, "human_chrs": 23, "human_chr_label": "22+X"},
            "aPMT": {"name": "Primatomorpha", "mya": 76, "human_racfs": 48, "human_chrs": 24, "human_chr_label": "23+X"},
            "aPRT": {"name": "Primata (Hominidae)", "mya": 7, "human_racfs": 56, "human_chrs": 24, "human_chr_label": "23+X"},
            "aLAU": {"name": "Laurasiatheria", "mya": 90, "cattle_racfs": 30, "cattle_chrs": 24, "cattle_chr_label": "23+X"},
            "aSCR": {"name": "Scrotifera", "mya": 79, "cattle_racfs": 29, "cattle_chrs": 25, "cattle_chr_label": "24+X"},
            "aFER": {"name": "Fereungulata", "mya": 78, "cattle_racfs": 29, "cattle_chrs": 24, "cattle_chr_label": "23+X"},
            "aCET": {"name": "Cetartiodactyla", "mya": 62, "cattle_racfs": 37, "cattle_chrs": 25, "cattle_chr_label": "24+X"},
            "aCRU": {"name": "Cetruminantia", "mya": 56, "cattle_racfs": 46, "cattle_chrs": 25, "cattle_chr_label": "24+X"},
            "aRUM": {"name": "Ruminantia (bovids)", "mya": 25, "cattle_racfs": 35, "cattle_chrs": 30, "cattle_chr_label": "29+X"},
            "aATL": {"name": "Atlantogenata", "mya": 101, "sloth_racfs": 27, "sloth_chrs": 20, "sloth_chr_label": "19+X"},
            "aXEN": {"name": "Xenarthra", "mya": 66, "sloth_racfs": 54, "sloth_chrs": 25, "sloth_chr_label": "24+X"},
        },
        # Table S6: EBRs & rates along human, sloth, cattle lineages
        "branches_table_s6": {
            "human_lineage": [
                {"branch": "aMAM->aTHE", "my": 18, "ebrs": 72, "rate": 3.93, "sig": "high"},
                {"branch": "aTHE->aEUT", "my": 53, "ebrs": 102, "rate": 1.92, "sig": "ns", "note": "highest interchromosomal rearrangements (n=30)"},
                {"branch": "aEUT->aBOR", "my": 9, "ebrs": 1, "rate": 0.11, "sig": "low"},
                {"branch": "aBOR->aEUA", "my": 7, "ebrs": 7, "rate": 1.05, "sig": "ns"},
                {"branch": "aEUA->aEUC", "my": 8, "ebrs": 6, "rate": 0.78, "sig": "ns"},
                {"branch": "aEUC->aPMT", "my": 6, "ebrs": 16, "rate": 2.50, "sig": "ns"},
                {"branch": "aPMT->aPRT", "my": 69, "ebrs": 97, "rate": 1.40, "sig": "ns"},
                {"branch": "aPRT->Homo_sapiens", "my": 7, "ebrs": 22, "rate": 3.31, "sig": "high"},
            ],
            "cattle_lineage": [
                {"branch": "aMAM->aTHE", "my": 18, "ebrs": 7, "rate": 0.38},
                {"branch": "aTHE->aEUT", "my": 53, "ebrs": 57, "rate": 1.07},
                {"branch": "aEUT->aBOR", "my": 9, "ebrs": 1, "rate": 0.11, "sig": "low"},
                {"branch": "aBOR->aLAU", "my": 7, "ebrs": 5, "rate": 0.70},
                {"branch": "aLAU->aSCR", "my": 11, "ebrs": 7, "rate": 0.65},
                {"branch": "aSCR->aFER", "my": 1, "ebrs": 1, "rate": 1.29},
                {"branch": "aFER->aCET", "my": 16, "ebrs": 35, "rate": 2.22},
                {"branch": "aCET->aCRU", "my": 6, "ebrs": 23, "rate": 3.83, "sig": "high"},
                {"branch": "aCRU->aRUM", "my": 31, "ebrs": 112, "rate": 3.57, "sig": "high"},
                {"branch": "aRUM->Bos_taurus", "my": 25, "ebrs": 9, "rate": 0.37},
            ],
            "sloth_lineage": [
                {"branch": "aMAM->aTHE", "my": 18, "ebrs": 69, "rate": 3.76},
                {"branch": "aTHE->aEUT", "my": 53, "ebrs": 98, "rate": 1.84},
                {"branch": "aEUT->aATL", "my": 5, "ebrs": 1, "rate": 0.20},
                {"branch": "aATL->aXEN", "my": 35, "ebrs": 32, "rate": 0.92},
                {"branch": "aXEN->Choloepus_didactylus", "my": 66, "ebrs": 62, "rate": 0.94},
            ],
        },
        # Table 1: 9 conserved ancestral amniote-to-mammal intact GGA chromosomes (MAM 7,8,9,11,12,14,15,16,17,X)
        "table1_mam_orthology": {
            "1": {"hsa": "2q-3pq-11qt-13-15a-21-Xp", "gga": ["1", "7", "9", "24"]},
            "2": {"hsa": "5pq-6pt-8q-9pq-18", "gga": ["2", "Z"]},
            "3": {"hsa": "2p-4-6p-8p-20", "gga": ["3", "4", "20", "22", "Z"]},
            "4": {"hsa": "1pq-6pq", "gga": ["1", "3", "8", "21", "23", "25", "26"]},
            "5": {"hsa": "1q-3p-7pq-10p-12pq-22b", "gga": ["1", "2"]},
            "6": {"hsa": "14-15b", "gga": ["5", "10"]},
            "7": {"hsa": "10q", "gga": ["6"], "single_gga": True},
            "8": {"hsa": "11pq", "gga": ["5"], "single_gga": True},
            "9": {"hsa": "16q-19q", "gga": ["11"], "single_gga": True},
            "10": {"hsa": "7q-17pq", "gga": ["18", "27"]},
            "11": {"hsa": "3p-9q", "gga": ["12"], "single_gga": True},
            "12": {"hsa": "5qt", "gga": ["13"], "single_gga": True},
            "13": {"hsa": "1pt", "gga": ["21", "23"]},
            "14": {"hsa": "12qt-22a", "gga": ["15"], "single_gga": True},
            "15": {"hsa": "7pt-16p-17p", "gga": ["14"], "single_gga": True},
            "16": {"hsa": "9qt", "gga": ["17"], "single_gga": True},
            "17": {"hsa": "7q-17pq", "gga": ["19"], "single_gga": True},
            "18": {"hsa": "19p", "gga": ["28", "30"]},
            "19": {"hsa": "19qt", "gga": ["32"], "single_gga": True},
            "X": {"hsa": "Xpq", "gga": ["4"], "single_gga": True},
        },
        # Key consensus eutherian/mammalian ancestral syntenies (Table S7, HSA chromosome associations)
        "table_s7_key_syntenies": {
            "aMAM": ["12-22", "3-21", "4-8", "16-19", "14-15", "7-16", "1-6", "5-18", "10-12-22", "7-17"],
            "aTHE": ["12-22", "3-21", "4-8", "16-19", "14-15", "7-16", "1-6", "5-18", "10-12-22"],
            "aEUT": ["12-22", "3-21", "4-8", "16-19", "14-15", "7-16", "10-12-22"],
            "aBOR": ["12-22", "3-21", "4-8", "16-19", "14-15", "7-16", "10-12-22"],
        },
    }
    (INPUTS / "paper_targets.json").write_text(json.dumps(targets, indent=2) + "\n", encoding="utf-8")

    # 2. Parse SD03 (human-based RACF -> curated chromosome assignments across 8 nodes)
    sd03 = read_xlsx(SUPP_DIR / "pnas.2209139119.sd03.xlsx")
    racf_rows: list[list] = []
    racf_index: dict[tuple[str, str], list[tuple[int, int, str, str]]] = {}
    for node in ("aMAM", "aTHE", "aEUT", "aBOR", "aEUA", "aEUC", "aPMT", "aPRT"):
        for r in sd03[node][1:]:
            if len(r) < 7 or not r[0] or not r[3]:
                continue
            anc_chr = str(r[0])
            c_start, c_end = int(float(r[1])), int(float(r[2]))
            racf_id = f"{node}_RACF_{r[3]}"
            r_start, r_end = int(float(r[4])), int(float(r[5]))
            ori = _norm_ori(r[6])
            seg = r[7] if len(r) > 7 else ""
            racf_rows.append([node, anc_chr, c_start, c_end, racf_id, r_start, r_end, ori, seg])
            racf_index.setdefault((node, anc_chr), []).append((c_start, c_end, racf_id, ori))
    write_tsv(
        INPUTS / "paper_sd03_human_racfs.tsv",
        ["node", "anc_chr", "chr_start", "chr_end", "racf_id", "racf_start", "racf_end", "ori", "segment"],
        racf_rows,
    )

    # 3. Parse SD12 & chain Human GRCh38 -> all 8 human-lineage ancestors + tag SD03 RACF ID!
    sd12 = read_xlsx(SUPP_DIR / "pnas.2209139119.sd12.xlsx")
    chained = _chain_human_to_ancestors(sd12)
    chained_rows: list[list] = []
    for node in ("aPRT", "aPMT", "aEUC", "aEUA", "aBOR", "aEUT", "aTHE", "aMAM"):
        for seg in chained[node]:
            # Attach matching SD03 RACF by maximum overlap on (node, anc_chr)
            best_racf = "unassigned"
            best_ov = 0
            a_s, a_e = seg["anc_start"], seg["anc_end"]
            for cs, ce, rid, _rori in racf_index.get((node, seg["anc_chr"]), ()):
                ov = min(a_e, ce) - max(a_s, cs)
                if ov > best_ov:
                    best_ov = ov
                    best_racf = rid
            chained_rows.append([
                node,
                seg["hsa_chr"],
                seg["hsa_start"],
                seg["hsa_end"],
                seg["anc_chr"],
                seg["anc_start"],
                seg["anc_end"],
                seg["ori"],
                best_racf,
            ])
    write_tsv(
        INPUTS / "paper_human_to_ancestors.tsv",
        ["node", "hsa_chr", "hsa_start", "hsa_end", "anc_chr", "anc_start", "anc_end", "ori", "racf_id"],
        chained_rows,
    )

    # 4. Parse SD10 (1,215 mammalian msHSBs in Human GRCh38 coordinates)
    sd10 = read_xlsx(SUPP_DIR / "pnas.2209139119.sd10.xlsx")
    mshsb_rows: list[list] = []
    for idx, r in enumerate(sd10["Mammalian msHSBs"][2:], start=1):
        if len(r) < 4 or not r[0] or not r[1]:
            continue
        mshsb_rows.append([f"msHSB_{idx:04d}", str(r[0]), int(float(r[1])), int(float(r[2])), int(float(r[3]))])
    write_tsv(
        INPUTS / "paper_sd10_mshsbs.tsv",
        ["mshsb_id", "hsa_chr", "hsa_start", "hsa_end", "length_bp"],
        mshsb_rows,
    )

    # 5. Parse SD07 (Human EBRs), SD08 (Sloth EBRs), SD09 (Cattle EBRs)
    for fname, sheet, out_name, species in (
        ("pnas.2209139119.sd07.xlsx", "Human lineage EBRs", "paper_sd07_human_ebrs.tsv", "Homo_sapiens"),
        ("pnas.2209139119.sd08.xlsx", "Sloth lineage EBRs", "paper_sd08_sloth_ebrs.tsv", "Choloepus_didactylus"),
        ("pnas.2209139119.sd09.xlsx", "Cattle lineage EBRs", "paper_sd09_cattle_ebrs.tsv", "Bos_taurus"),
    ):
        sd = read_xlsx(SUPP_DIR / fname)
        ebr_rows = []
        for idx, r in enumerate(sd[sheet][2:], start=1):
            if len(r) < 5 or not r[0] or not r[1]:
                continue
            ebr_rows.append([
                f"EBR_{idx:03d}",
                species,
                str(r[0]),
                int(float(r[1])),
                int(float(r[2])),
                int(float(r[3])) if r[3] else max(0, int(float(r[2])) - int(float(r[1]))),
                r[4],
                r[6] if len(r) > 6 else "",
            ])
        write_tsv(
            INPUTS / out_name,
            ["ebr_id", "species", "chr", "start", "end", "length_bp", "dating", "reuse"],
            ebr_rows,
        )

    print(
        f"Parsed Damas 2022 reference tables: "
        f"SD03_racfs={len(racf_rows)}, SD12_chained={len(chained_rows)}, "
        f"SD10_msHSBs={len(mshsb_rows)}"
    )
    for node in ("aMAM", "aTHE", "aEUT", "aBOR", "aEUA", "aEUC", "aPMT", "aPRT"):
        segs = chained[node]
        tot_mb = sum(s["hsa_end"] - s["hsa_start"] for s in segs) / 1e6
        n_chr = len({s["anc_chr"] for s in segs})
        print(f"  {node:5s}: {len(segs):4d} projected segments, {n_chr:2d} anc chrs, {tot_mb:7.1f} Mbp HSA coverage")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
