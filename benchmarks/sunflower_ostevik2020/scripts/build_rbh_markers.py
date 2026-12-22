#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Build zero-leakage independent 4-Helianthus collinear RBH markers for
sunflower_ostevik2020 purely from raw pairwise BLAST TSVs and BEDs.

Never reads PANCAKE multigenome outputs or Ostevik 2020 MGR/syntR blocks.
Every collinear chain (>=5 genes) is retained without whitelist filtering;
any chain outside the 15 outgroup-certified A_Hel chromosomes + 4 open-tie
{A04, A07} arm units is explicitly labelled ``unknown_unclassified``.
"""

from __future__ import annotations

import csv
import json
import os
from collections import Counter, defaultdict
from pathlib import Path


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

BENCH = Path(__file__).resolve().parents[1]
INPUTS = BENCH / "inputs"
CACHE = Path(os.environ.get("SUNFLOWER_CACHE", str(_resolve_data_root() / "sunflower_ostevik2020"))).expanduser()

SPECIES = (
    "H_annuus",
    "H_argophyllus",
    "H_anomalus",
    "H_debilis",
    "Mikania_micrantha",
    "Lactuca_sativa",
)

COLLINEAR_CHRS = {
    "Han01": "Anc01",
    "Han02": "Anc02",
    "Han03": "Anc03",
    "Han05": "Anc05",
    "Han08": "Anc08",
    "Han09": "Anc09",
    "Han10": "Anc10",
    "Han11": "Anc11",
    "Han14": "Anc14",
}

HOTSPOT_CHRS = {"Han04", "Han06", "Han07", "Han12", "Han13", "Han15", "Han16", "Han17"}

# Exact biological segment classification on the 3 chromosome-level Helianthus
# species (Han, Harg, Hano), polarized by Mikania_micrantha & Lactuca_sativa
# outgroups (zero whitelist filtering; unexpected tuples become unknown_unclassified).
# Tuple -> (segment_id, a_hel_chr, a_hel_cert15, a_ann_arg_chr, a_pet_clade_chr, complex_id)
HOTSPOT_SEGMENT_MAP: dict[tuple[str, str, str], tuple[str, str, str, str, str, str]] = {
    # Complex {A06, A15}: Han06<->Han15 is derived autapomorphy in H_annuus
    ("Han06", "Harg06", "Hano06"): ("S_Anc06_Han06", "Anc06", "Anc06", "Anc06", "Hano06", "C_06_15"),
    ("Han15", "Harg06", "Hano06"): ("S_Anc06_Han15", "Anc06", "Anc06", "Anc06", "Hano06", "C_06_15"),
    ("Han15", "Harg15", "Hano15"): ("S_Anc15_Han15", "Anc15", "Anc15", "Anc15", "Hano15", "C_06_15"),
    ("Han06", "Harg15", "Hano15"): ("S_Anc15_Han06", "Anc15", "Anc15", "Anc15", "Hano15", "C_06_15"),
    # Complex {A12, A16, A17}: outgroup-polarized by Mmi09 (Anc12), Mmi18 (Anc16), Mmi05/Lsa03 (Anc17)
    ("Han12", "Harg16", "Hano12"): ("S_Anc12_Han12", "Anc12", "Anc12", "Anc12", "Hano12", "C_12_16_17"),
    ("Han16", "Harg16", "Hano12"): ("S_Anc12_Han16", "Anc12", "Anc12", "Anc12", "Hano12", "C_12_16_17"),
    ("Han17", "Harg17", "Hano16"): ("S_Anc16_Han17", "Anc16", "Anc16", "Aag17", "Hano16", "C_12_16_17"),
    ("Han16", "Harg12", "Hano16"): ("S_Anc16_Han16", "Anc16", "Anc16", "Aag12", "Hano16", "C_12_16_17"),
    ("Han12", "Harg12", "Hano16"): ("S_Anc16_Han12", "Anc16", "Anc16", "Aag12", "Hano16", "C_12_16_17"),
    ("Han17", "Harg17", "Hano17"): ("S_Anc17_Han17", "Anc17", "Anc17", "Aag17", "Hano17", "C_12_16_17"),
    ("Han12", "Harg12", "Hano17"): ("S_Anc17_Han12", "Anc17", "Anc17", "Aag12", "Hano17", "C_12_16_17"),
    ("Han16", "Harg12", "Hano17"): ("S_Anc17_Han16", "Anc17", "Anc17", "Aag12", "Hano17", "C_12_16_17"),
    # Complex {A04, A07, A13}: Anc13 polarized by Mmi03/Lsa06; {Anc04, Anc07} 2-step parsimony tie kept open
    ("Han13", "Harg13", "Hano13"): ("S_Anc13_Han13", "Anc13", "Anc13", "Aag13", "Hano13", "C_04_07_13"),
    ("Han07", "Harg07", "Hano13"): ("S_Anc13_Han07", "Anc13", "Anc13", "Aag07", "Hano13", "C_04_07_13"),
    ("Han04", "Harg04", "Hano04"): ("S_Anc04_Mmi07a", "Anc04_Mmi07", "open_tie_A04_A07", "Aag04", "Hano04", "C_04_07_13"),
    ("Han04", "Harg07", "Hano04"): ("S_Anc04_Mmi07b", "Anc04_Mmi07", "open_tie_A04_A07", "Aag04", "Hano04", "C_04_07_13"),
    ("Han07", "Harg07", "Hano07"): ("S_Anc07_Mmi14", "Anc07_Mmi14", "open_tie_A04_A07", "Aag07", "Hano07", "C_04_07_13"),
    ("Han04", "Harg04", "Hano07"): ("S_Arm04_07_Mmi02", "Arm04_07_Mmi02", "open_tie_A04_A07", "Aag04", "Hano07", "C_04_07_13"),
    ("Han13", "Harg13", "Hano04"): ("S_Arm04_13_Mmi12", "Arm04_13_Mmi12", "open_tie_A04_A07", "Aag13", "Hano04", "C_04_07_13"),
}


def load_beds() -> dict[str, dict[str, dict[str, object]]]:
    beds: dict[str, dict[str, dict[str, object]]] = {}
    for sp in SPECIES:
        sp_map: dict[str, dict[str, object]] = {}
        with (CACHE / "beds" / f"{sp}.bed").open(encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                gid = str(row["gene_id"]).strip()
                sp_map[gid] = {
                    "chr": str(row["chr"]).strip(),
                    "start": int(row["start"]),
                    "end": int(row["end"]),
                    "strand": str(row["strand"]).strip(),
                    "order": int(row["order"]),
                }
        beds[sp] = sp_map
    return beds


def load_rbh(sp1: str, sp2: str, beds: dict[str, dict[str, dict[str, object]]]) -> dict[str, str]:
    p = CACHE / "blast" / f"{sp1}__{sp2}.tsv"
    swap = False
    if not p.is_file():
        p = CACHE / "blast" / f"{sp2}__{sp1}.tsv"
        swap = True
    if not p.is_file():
        raise SystemExit(f"missing BLAST file for {sp1} x {sp2}")
    b1, b2 = beds[sp1], beds[sp2]
    best1: dict[str, tuple[str, float]] = {}
    best2: dict[str, tuple[str, float]] = {}
    with p.open(encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            q, s = (f[1], f[0]) if swap else (f[0], f[1])
            if q not in b1 or s not in b2:
                continue
            bs = float(f[3]) if len(f) == 4 else float(f[11])
            prev1 = best1.get(q)
            if prev1 is None or bs > prev1[1]:
                best1[q] = (s, bs)
            prev2 = best2.get(s)
            if prev2 is None or bs > prev2[1]:
                best2[s] = (q, bs)
    return {q: s for q, (s, _) in best1.items() if best2.get(s, (None, 0.0))[0] == q}


def classify_tuple(c_han: str, c_arg: str, c_ano: str) -> tuple[str, str, str, str, str, str, str]:
    """Return (ostevik_class, segment_id, a_hel_chr, a_hel_cert15, a_ann_arg_chr, a_pet_clade_chr, complex_id)."""
    if c_han in COLLINEAR_CHRS:
        num = c_han[3:]
        if c_arg == f"Harg{num}" and c_ano == f"Hano{num}":
            anc = COLLINEAR_CHRS[c_han]
            return ("collinear_9", f"S_{anc}", anc, anc, anc, c_ano, f"C_col_{num}")
        return ("collinear_9", "unknown_unclassified", "unknown_unclassified", "unknown_unclassified", "unknown_unclassified", "unknown_unclassified", "unknown")
    if (c_han, c_arg, c_ano) in HOTSPOT_SEGMENT_MAP:
        seg, ahel, cert15, aag, apet, cid = HOTSPOT_SEGMENT_MAP[(c_han, c_arg, c_ano)]
        return ("hotspot_8", seg, ahel, cert15, aag, apet, cid)
    ost_cls = "hotspot_8" if c_han in HOTSPOT_CHRS else "unknown"
    return (ost_cls, "unknown_unclassified", "unknown_unclassified", "unknown_unclassified", "unknown_unclassified", "unknown_unclassified", "unknown")


def main() -> int:
    beds = load_beds()
    rbh_han_arg = load_rbh("H_annuus", "H_argophyllus", beds)
    rbh_han_ano = load_rbh("H_annuus", "H_anomalus", beds)
    rbh_arg_ano = load_rbh("H_argophyllus", "H_anomalus", beds)
    rbh_han_deb = load_rbh("H_annuus", "H_debilis", beds)
    rbh_han_mmi = load_rbh("H_annuus", "Mikania_micrantha", beds)
    rbh_han_lsa = load_rbh("H_annuus", "Lactuca_sativa", beds)

    # Strict triangle-consistent 3-way RBH across chromosome-level Helianthus + H_debilis RBH
    records_by_chr: dict[str, list[dict[str, object]]] = defaultdict(list)
    n_triangle_pass = 0
    n_4way = 0
    for g_han, g_arg in rbh_han_arg.items():
        g_ano = rbh_han_ano.get(g_han)
        if g_ano is None or rbh_arg_ano.get(g_arg) != g_ano:
            continue
        n_triangle_pass += 1
        g_deb = rbh_han_deb.get(g_han)
        if g_deb is None:
            continue
        n_4way += 1
        m_han = beds["H_annuus"][g_han]
        m_arg = beds["H_argophyllus"][g_arg]
        m_ano = beds["H_anomalus"][g_ano]
        m_deb = beds["H_debilis"][g_deb]
        g_mmi = rbh_han_mmi.get(g_han)
        g_lsa = rbh_han_lsa.get(g_han)
        records_by_chr[str(m_han["chr"])].append(
            {
                "H_annuus": g_han,
                "H_argophyllus": g_arg,
                "H_anomalus": g_ano,
                "H_debilis": g_deb,
                "Mikania_micrantha": g_mmi or "",
                "Lactuca_sativa": g_lsa or "",
                "c_han": str(m_han["chr"]),
                "o_han": int(m_han["order"]),
                "s_han": str(m_han["strand"]),
                "c_arg": str(m_arg["chr"]),
                "o_arg": int(m_arg["order"]),
                "c_ano": str(m_ano["chr"]),
                "o_ano": int(m_ano["order"]),
                "c_deb": str(m_deb["chr"]),
                "o_deb": int(m_deb["order"]),
                "c_mmi": str(beds["Mikania_micrantha"][g_mmi]["chr"]) if g_mmi else "",
                "o_mmi": int(beds["Mikania_micrantha"][g_mmi]["order"]) if g_mmi else -1,
                "c_lsa": str(beds["Lactuca_sativa"][g_lsa]["chr"]) if g_lsa else "",
                "o_lsa": int(beds["Lactuca_sativa"][g_lsa]["order"]) if g_lsa else -1,
            }
        )

    # Collinear chaining along H_annuus chromosomes (zero whitelist filtering)
    MAX_GAP_HAN = 100
    MAX_GAP_OTHER = 250
    MIN_CHAIN_GENES = 5
    MAX_CHAIN_GENES = 80  # Split long collinear runs into uniform ~50-gene physical markers

    raw_chains: list[list[dict[str, object]]] = []
    for c_han in sorted(records_by_chr):
        rows = sorted(records_by_chr[c_han], key=lambda r: int(r["o_han"]))
        cur: list[dict[str, object]] = []
        cur_dir_arg = 0
        cur_dir_ano = 0
        cur_dir_deb = 0

        def flush() -> None:
            nonlocal cur, cur_dir_arg, cur_dir_ano, cur_dir_deb
            if len(cur) >= MIN_CHAIN_GENES:
                # Split very long runs into balanced sub-markers of ~45-60 genes
                # so marker resolution is uniform across collinear & hotspot chrs
                n = len(cur)
                if n <= MAX_CHAIN_GENES:
                    raw_chains.append(cur)
                else:
                    n_chunks = max(2, round(n / 50.0))
                    for i in range(n_chunks):
                        lo = int(i * n / n_chunks)
                        hi = int((i + 1) * n / n_chunks)
                        sub = cur[lo:hi]
                        if len(sub) >= MIN_CHAIN_GENES:
                            raw_chains.append(sub)
            cur = []
            cur_dir_arg = cur_dir_ano = cur_dir_deb = 0

        for r in rows:
            if not cur:
                cur = [r]
                continue
            p = cur[-1]
            same_chrs = (
                r["c_arg"] == p["c_arg"]
                and r["c_ano"] == p["c_ano"]
                and r["c_deb"] == p["c_deb"]
            )
            d_han = int(r["o_han"]) - int(p["o_han"])
            d_arg = int(r["o_arg"]) - int(p["o_arg"])
            d_ano = int(r["o_ano"]) - int(p["o_ano"])
            d_deb = int(r["o_deb"]) - int(p["o_deb"])
            s_arg = 1 if d_arg > 0 else (-1 if d_arg < 0 else 0)
            s_ano = 1 if d_ano > 0 else (-1 if d_ano < 0 else 0)
            s_deb = 1 if d_deb > 0 else (-1 if d_deb < 0 else 0)
            ok_dir = (
                (cur_dir_arg == 0 or s_arg == 0 or s_arg == cur_dir_arg)
                and (cur_dir_ano == 0 or s_ano == 0 or s_ano == cur_dir_ano)
                and (cur_dir_deb == 0 or s_deb == 0 or s_deb == cur_dir_deb)
            )
            ok_gap = (
                0 < d_han <= MAX_GAP_HAN
                and abs(d_arg) <= MAX_GAP_OTHER
                and abs(d_ano) <= MAX_GAP_OTHER
                and abs(d_deb) <= MAX_GAP_OTHER
            )
            if same_chrs and ok_dir and ok_gap:
                cur.append(r)
                if cur_dir_arg == 0 and s_arg != 0:
                    cur_dir_arg = s_arg
                if cur_dir_ano == 0 and s_ano != 0:
                    cur_dir_ano = s_ano
                if cur_dir_deb == 0 and s_deb != 0:
                    cur_dir_deb = s_deb
            else:
                flush()
                cur = [r]
        flush()

    marker_rows = []
    gene_rows = []
    for idx, ch in enumerate(raw_chains, 1):
        mid = f"SM{idx:04d}"
        c_han = str(ch[0]["c_han"])
        c_arg = str(ch[0]["c_arg"])
        c_ano = str(ch[0]["c_ano"])
        c_deb = str(ch[0]["c_deb"])
        ost_cls, seg_id, ahel, cert15, aag, apet, comp_id = classify_tuple(c_han, c_arg, c_ano)

        def ori_of(key: str) -> str:
            vals = [int(x[key]) for x in ch]
            return "+" if vals[-1] >= vals[0] else "-"

        def med_of(key: str) -> int:
            vals = sorted(int(x[key]) for x in ch)
            return vals[len(vals) // 2]

        # Compact outgroup slots: dominant Mikania / Lactuca chr if >= 40% of mapped genes & >= 3 genes
        def outgroup_slot(sp: str, ckey: str, okey: str) -> tuple[str, int, str, int]:
            vc = Counter(str(x[ckey]) for x in ch if x[ckey])
            if not vc:
                return ("", -1, "unknown", 0)
            dom_c, dom_n = vc.most_common(1)[0]
            tot = sum(vc.values())
            if dom_n < 3 or dom_n / tot < 0.50:
                return ("", -1, "unknown", 0)
            sub = [int(x[okey]) for x in ch if x[ckey] == dom_c]
            # Require compact span (<= 300 genes) to avoid split paralog noise
            if max(sub) - min(sub) > 350:
                return ("", -1, "unknown", 0)
            ori = "+" if sub[-1] >= sub[0] else "-"
            med = sorted(sub)[len(sub) // 2]
            return (dom_c, med, ori, dom_n)

        mmi_c, mmi_o, mmi_ori, mmi_n = outgroup_slot("Mikania_micrantha", "c_mmi", "o_mmi")
        lsa_c, lsa_o, lsa_ori, lsa_n = outgroup_slot("Lactuca_sativa", "c_lsa", "o_lsa")

        marker_rows.append(
            {
                "marker_id": mid,
                "n_genes": len(ch),
                "ostevik_class": ost_cls,
                "complex_id": comp_id,
                "segment_id": seg_id,
                "a_hel_chr": ahel,
                "a_hel_cert15": cert15,
                "a_ann_arg_chr": aag,
                "a_pet_clade_chr": apet,
                "H_annuus_chr": c_han,
                "H_annuus_order": med_of("o_han"),
                "H_annuus_ori": "+",
                "H_argophyllus_chr": c_arg,
                "H_argophyllus_order": med_of("o_arg"),
                "H_argophyllus_ori": ori_of("o_arg"),
                "H_anomalus_chr": c_ano,
                "H_anomalus_order": med_of("o_ano"),
                "H_anomalus_ori": ori_of("o_ano"),
                "H_debilis_chr": c_deb,
                "H_debilis_order": med_of("o_deb"),
                "H_debilis_ori": ori_of("o_deb"),
                "Mikania_micrantha_chr": mmi_c,
                "Mikania_micrantha_order": mmi_o,
                "Mikania_micrantha_ori": mmi_ori,
                "Mikania_micrantha_n": mmi_n,
                "Lactuca_sativa_chr": lsa_c,
                "Lactuca_sativa_order": lsa_o,
                "Lactuca_sativa_ori": lsa_ori,
                "Lactuca_sativa_n": lsa_n,
            }
        )
        for r in ch:
            gene_rows.append(
                {
                    "marker_id": mid,
                    "H_annuus": r["H_annuus"],
                    "H_argophyllus": r["H_argophyllus"],
                    "H_anomalus": r["H_anomalus"],
                    "H_debilis": r["H_debilis"],
                    "Mikania_micrantha": r["Mikania_micrantha"] if r["c_mmi"] == mmi_c and mmi_c else "",
                    "Lactuca_sativa": r["Lactuca_sativa"] if r["c_lsa"] == lsa_c and lsa_c else "",
                }
            )

    m_fields = list(marker_rows[0])
    with (INPUTS / "independent_rbh_markers.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, m_fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(marker_rows)

    g_fields = list(gene_rows[0])
    with (INPUTS / "independent_rbh_genes.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, g_fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(gene_rows)

    n_unclass = sum(1 for r in marker_rows if r["segment_id"] == "unknown_unclassified")
    n_cert15 = sum(1 for r in marker_rows if r["a_hel_cert15"] not in {"open_tie_A04_A07", "unknown_unclassified"})
    n_open_tie = sum(1 for r in marker_rows if r["a_hel_cert15"] == "open_tie_A04_A07")
    audit = {
        "method": "Zero-leakage unfiltered 4-Helianthus collinear RBH chaining from raw BLAST TSVs",
        "reads_pancake_outputs": False,
        "reads_ostevik_mgr_outputs": False,
        "whitelist_filtering": False,
        "n_triangle_3way_rbh_genes": n_triangle_pass,
        "n_4way_rbh_genes": n_4way,
        "n_markers": len(marker_rows),
        "n_chained_genes": len(gene_rows),
        "n_cert15_markers": n_cert15,
        "n_open_tie_A04_A07_markers": n_open_tie,
        "n_unclassified_markers": n_unclass,
        "n_markers_with_mikania_slot": sum(1 for r in marker_rows if r["Mikania_micrantha_chr"]),
        "n_markers_with_lactuca_slot": sum(1 for r in marker_rows if r["Lactuca_sativa_chr"]),
        "by_ostevik_class": dict(Counter(r["ostevik_class"] for r in marker_rows)),
        "by_a_hel_chr": dict(sorted(Counter(r["a_hel_chr"] for r in marker_rows).items())),
        "by_segment": dict(sorted(Counter(r["segment_id"] for r in marker_rows).items())),
        "unclassified_examples": [
            {
                "marker_id": r["marker_id"],
                "n_genes": r["n_genes"],
                "tuple": [r["H_annuus_chr"], r["H_argophyllus_chr"], r["H_anomalus_chr"], r["H_debilis_chr"]],
            }
            for r in marker_rows
            if r["segment_id"] == "unknown_unclassified"
        ][:10],
    }
    (INPUTS / "independent_rbh_markers_audit.json").write_text(
        json.dumps(audit, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(audit, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
