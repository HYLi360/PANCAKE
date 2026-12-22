#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Parse Ostevik et al. (2020) Dryad/Zenodo 5016501 reference datasets into
structured benchmark truth files under ``inputs/`` (strictly isolated from
PANCAKE reconstruction inputs).

Extracts:
1. ``inputs/ostevik_mgr_karyotypes.json`` — parsed BG (97 blocks), MC (67 blocks),
   and AK (76 blocks) signed karyotypes with exact A01..A17 chromosome labels,
   8 translocating vs 9 collinear chromosome classification, per-taxon
   translocation pairs & inversions, and multi-branch parsimony-certified
   ancestral directed adjacencies at A_hel, A_ann_arg, A_pet_niv, and A_pet.
2. ``inputs/ostevik_paper_targets.json`` — headline paper targets & metadata
   (n=17 across all 5 taxa, 8/17 translocating hotspot chromosomes,
   7.9 rearrangements/Mya, 74 inversions + 14 reciprocal translocations in BG).
3. ``inputs/xrq_bp_cm.tsv`` — HanXRQ 100 kb physical-to-genetic coordinate table.
"""

from __future__ import annotations

import csv
import json
import sys
from collections import Counter, defaultdict
import os
from pathlib import Path


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

REPO = Path(__file__).resolve().parents[4]
BENCH = Path(__file__).resolve().parents[1]
INPUTS = BENCH / "inputs"
CACHE = Path(os.environ.get("SUNFLOWER_CACHE", str(_resolve_data_root() / "sunflower_ostevik2020"))).expanduser()
DRYAD = CACHE / "dryad" / "unpacked"

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.ancestral import canonical_directed_adjacency  # noqa: E402
from pancake.sim.tree import TreeNode  # noqa: E402

# Verified line order (1..17) of Genome1ANN in BG/MC/AK_all_chrs.txt:
# Lines 1-9 are the 9 inversion-only collinear chromosomes;
# Lines 10-17 are the 8 translocating hotspot chromosomes.
MGR_LINE_TO_ANN_CHR = [
    "A01", "A02", "A03", "A05", "A08", "A09", "A10", "A11", "A14",
    "A04", "A07", "A13", "A06", "A12", "A15", "A16", "A17",
]
COLLINEAR_CHRS = ("A01", "A02", "A03", "A05", "A08", "A09", "A10", "A11", "A14")
TRANSLOCATING_CHRS = ("A04", "A06", "A07", "A12", "A13", "A15", "A16", "A17")

MGR_NAME_TO_TAXON = {
    "Genome1ANN": "H_annuus",
    "Genome2ARG": "H_argophyllus",
    "Genome3NIV": "H_niveus",
    "Genome4PET": "H_petiolaris_pet",
    "Genome5FAL": "H_petiolaris_fal",
}

OSTEVIK_TREE_NWK = "((H_annuus,H_argophyllus)A_ann_arg,(H_niveus,(H_petiolaris_pet,H_petiolaris_fal)A_pet)A_pet_niv)A_hel;"


def parse_mgr_file(path: Path) -> dict[str, list[list[int]]]:
    genomes: dict[str, list[list[int]]] = {}
    cur: str | None = None
    for raw in path.read_text(encoding="utf-8").splitlines():
        ln = raw.strip()
        if not ln:
            continue
        if ln.startswith(">"):
            cur = MGR_NAME_TO_TAXON[ln[1:].strip()]
            genomes[cur] = []
        else:
            toks = [int(t) for t in ln.replace("$", "").split() if t]
            if toks and cur is not None:
                genomes[cur].append(toks)
    return genomes


def directed_adjs(chrs: list[list[int]]) -> set[tuple[tuple[str, str], tuple[str, str]]]:
    adjs: set[tuple[tuple[str, str], tuple[str, str]]] = set()
    for ch in chrs:
        for b1, b2 in zip(ch, ch[1:]):
            e1 = (f"B{abs(b1)}", "t" if b1 > 0 else "h")
            e2 = (f"B{abs(b2)}", "h" if b2 > 0 else "t")
            adjs.add(canonical_directed_adjacency(e1, e2))
    return adjs


def certified_node_adjacencies(
    tree: TreeNode,
    sp_adjs: dict[str, set[tuple[tuple[str, str], tuple[str, str]]]],
) -> dict[str, dict]:
    """Multi-branch parsimony-certified adjacencies at every internal node.

    At unrooted-equivalent internal nodes (degree 3: two child clades + complement
    outside clade), an adjacency present on >=2 independent branches around N is
    ancestral under Fitch/Dollo/2-break parsimony. At the root (A_hel, degree 2),
    requiring both child clades (ANN/ARG and NIV/PET/FAL) certifies shared ancestral
    adjacencies across the deepest split.
    """
    all_leaves = {lf.name for lf in tree.iter_leaves()}
    out: dict[str, dict] = {}
    for node in tree.traverse("preorder"):
        if node.is_leaf():
            continue
        branch_sets = [{lf.name for lf in ch.iter_leaves()} for ch in node.children]
        node_leaves = set().union(*branch_sets)
        outside = all_leaves - node_leaves
        if outside:
            branch_sets.append(outside)

        counts: Counter = Counter()
        for bset in branch_sets:
            badjs = set()
            for lf in bset:
                badjs |= sp_adjs.get(lf, set())
            for adj in badjs:
                counts[adj] += 1

        raw = {adj for adj, c in counts.items() if c >= 2}
        # Remove any endpoint conflicts (degree > 1)
        deg: Counter = Counter()
        for a, b in raw:
            deg[a] += 1
            deg[b] += 1
        clean = sorted(
            adj for adj in raw if deg[adj[0]] == 1 and deg[adj[1]] == 1
        )
        # Count connected components (certified segments)
        blocks = sorted({e[0] for adj in sp_adjs["H_annuus"] for e in adj})
        # Include single-block chromosomes too
        adj_map: dict[str, list[str]] = defaultdict(list)
        for (b1, _), (b2, _) in clean:
            adj_map[b1].append(b2)
            adj_map[b2].append(b1)
        all_blocks = set(blocks)
        seen: set[str] = set()
        n_segs = 0
        for b in sorted(all_blocks):
            if b in seen:
                continue
            n_segs += 1
            stack = [b]
            while stack:
                u = stack.pop()
                if u in seen:
                    continue
                seen.add(u)
                for v in adj_map.get(u, ()):
                    if v not in seen:
                        stack.append(v)
        out[node.name] = {
            "n_branches": len(branch_sets),
            "n_certified_adjacencies": len(clean),
            "n_certified_segments_on_non_singleton_blocks": n_segs,
            "adjacencies": [
                f"{a[0]}:{a[1]}~{b[0]}:{b[1]}" for a, b in clean
            ],
        }
    return out


def summarize_dataset(name: str, genomes: dict[str, list[list[int]]]) -> dict:
    ann = genomes["H_annuus"]
    assert len(ann) == 17
    blk_to_chr: dict[int, str] = {}
    for ch_idx, ch in enumerate(ann):
        cname = MGR_LINE_TO_ANN_CHR[ch_idx]
        for b in ch:
            blk_to_chr[abs(b)] = cname

    sp_adjs = {sp: directed_adjs(chrs) for sp, chrs in genomes.items()}
    tree = TreeNode.from_newick(OSTEVIK_TREE_NWK)
    cert = certified_node_adjacencies(tree, sp_adjs)

    taxa_summary = {}
    translocating_seen: set[str] = set()
    for sp, chrs in genomes.items():
        mixed_chrs = []
        trans_pairs = set()
        for ci, ch in enumerate(chrs, start=1):
            srcs = sorted({blk_to_chr[abs(b)] for b in ch})
            if len(srcs) > 1:
                mixed_chrs.append({"chr_index": ci, "ann_chrs": srcs, "blocks": ch})
                translocating_seen.update(srcs)
                for i in range(len(srcs)):
                    for j in range(i + 1, len(srcs)):
                        trans_pairs.add((srcs[i], srcs[j]))
        taxa_summary[sp] = {
            "n_chromosomes": len(chrs),
            "n_blocks": sum(len(c) for c in chrs),
            "n_inverted_blocks_vs_ann": sum(1 for c in chrs for b in c if b < 0),
            "n_adjacencies": len(sp_adjs[sp]),
            "shared_adjacencies_with_ann": len(sp_adjs[sp] & sp_adjs["H_annuus"]),
            "translocated_chromosomes": mixed_chrs,
            "translocation_chr_pairs": [list(p) for p in sorted(trans_pairs)],
        }

    return {
        "name": name,
        "n_blocks": len(blk_to_chr),
        "block_to_ann_chr": {f"B{k}": v for k, v in sorted(blk_to_chr.items())},
        "translocating_ann_chrs_observed": sorted(translocating_seen),
        "genomes": genomes,
        "taxa_summary": taxa_summary,
        "certified_ancestral_adjacencies": cert,
    }


def export_xrq_bp_cm() -> int:
    src = DRYAD / "05_syntR_analysis/05_syntR_analysis/XRQ_bp_cM.txt"
    txt = src.read_text(encoding="utf-8").replace("\r\n", "\n").replace("\r", "\n")
    rows = []
    for ln in txt.splitlines():
        if not ln.strip() or ln.startswith("#"):
            continue
        p = ln.split("\t")
        if len(p) >= 5 and p[3] and p[4]:
            chr_num = int(p[0].replace("HanXRQChr", ""))
            rows.append({
                "chr": f"A{chr_num:02d}",
                "xrq_chr": p[0],
                "bp1": int(p[1]),
                "cm1": float(p[2]),
                "bp2": int(p[3]),
                "cm2": float(p[4]),
            })
    out = INPUTS / "xrq_bp_cm.tsv"
    with out.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["chr", "xrq_chr", "bp1", "cm1", "bp2", "cm2"], delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    return len(rows)


def main() -> int:
    INPUTS.mkdir(parents=True, exist_ok=True)
    mgr_dir = DRYAD / "06_MGR_data/06_MGR_data"
    datasets = {}
    for key, fname in (("BG", "BG_all_chrs.txt"), ("MC", "MC_all_chrs.txt"), ("AK", "AK_all_chrs.txt")):
        datasets[key] = summarize_dataset(key, parse_mgr_file(mgr_dir / fname))

    (INPUTS / "ostevik_mgr_karyotypes.json").write_text(
        json.dumps(datasets, indent=2) + "\n", encoding="utf-8"
    )

    targets = {
        "citation": "Ostevik, K. L., Samuk, K., & Rieseberg, L. H. (2020). Ancestral Reconstruction of Karyotypes Reveals an Exceptional Rate of Nonrandom Chromosomal Evolution in Sunflower. Genetics 214(4):1031-1045.",
        "doi": "10.1534/genetics.120.303026",
        "dryad_doi": "10.5061/dryad.7sqv9s4pc",
        "zenodo_mirror": "https://zenodo.org/records/5016501",
        "base_chromosome_number": 17,
        "tree_newick_5taxa": OSTEVIK_TREE_NWK,
        "collinear_chromosomes_9": list(COLLINEAR_CHRS),
        "translocating_chromosomes_8": list(TRANSLOCATING_CHRS),
        "paper_headline_metrics": {
            "total_rearrangements_BG": 88,
            "inversions_BG": 74,
            "translocations_BG": 14,
            "total_rearrangements_MC": 60,
            "inversions_MC": 45,
            "translocations_MC": 15,
            "total_rearrangements_AK": 60,
            "inversions_AK": 50,
            "translocations_AK": 10,
            "rearrangement_rate_per_mya_conservative": 7.9,
            "translocation_nonrandomness_p_BG": 8.03594e-8,
            "translocation_nonrandomness_p_AK": 1.18446e-4,
        },
        "certified_summary": {
            ds: {
                nid: {
                    "n_certified_adjacencies": d["n_certified_adjacencies"],
                    "n_certified_segments": d["n_certified_segments_on_non_singleton_blocks"],
                }
                for nid, d in datasets[ds]["certified_ancestral_adjacencies"].items()
            }
            for ds in ("BG", "MC", "AK")
        },
    }
    (INPUTS / "ostevik_paper_targets.json").write_text(
        json.dumps(targets, indent=2) + "\n", encoding="utf-8"
    )

    n_bins = export_xrq_bp_cm()
    print(f"Wrote inputs/ostevik_mgr_karyotypes.json, inputs/ostevik_paper_targets.json, inputs/xrq_bp_cm.tsv ({n_bins} bins)")
    for ds in ("BG", "MC", "AK"):
        d = datasets[ds]
        print(f"  {ds}: {d['n_blocks']} blocks, translocating={d['translocating_ann_chrs_observed']}")
        for nid, c in d["certified_ancestral_adjacencies"].items():
            print(f"    {nid}: {c['n_certified_adjacencies']} certified signed adjacencies")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
