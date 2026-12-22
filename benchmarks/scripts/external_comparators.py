#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""External Method Comparators: DESCHRAMBLER and MGRA2 v2.3.0 across
four cross-kingdom benchmarks (2 plant polyploid + 2 vertebrate diploid):

1. ``rosaceae_jung2012`` (4g w/ apple WGD + 3g leave-Malus-out stability; MGRA's original benchmark)
2. ``grass_murat2010`` (4grass w/ maize WGD & 9 NCFs + 5poales + 3grass stability)
3. ``marsupial_deakin2013`` (10g diploid + paper3 stability; independent wet-lab FISH truth)
4. ``eutherian_kim2017`` (21g diploid + 20g_no_gallus stability; DESCHRAMBLER's original benchmark)

Strict independence & fairness guarantees:
- Zero PANCAKE code, blocks, or BLAST outputs are used to construct inputs for
  DESCHRAMBLER or MGRA2. Conserved synteny blocks (SFs) are constructed strictly
  from independent OrthoFinder 3.1.5 HOGs (``input*_of/{genes,orthologyGroups}``)
  using a single uniform GRIMM-Synteny chaining rule (``max_gap=10, min_markers=5``)
  across all panels.
- Both external tools are executed via their compiled upstream C/C++ binaries:
  * **DESCHRAMBLER** (``jkimlab/DESCHRAMBLER``: ``inferAdjProb`` + ``refine_adjprob.pl``
    + ``deschrambler`` at published ``MINADJSCR=0.0001`` + ``add_missing_blocks``
    + official ``split_weak_joins`` filter) run per internal ancestral node.
  * **MGRA2 v2.3.0** (``ablab/mgra`` with Blossom V + linearization, published
    default 3-round DCJ-indel pipeline).
- Because both DESCHRAMBLER and MGRA2 are fundamentally single-copy (diploid)
  reconstructors, on WGD plant panels (``Mdo`` in Rosaceae, ``Zm`` in Grass) each
  diploid-defined block's primary (largest) syntenic copy in the WGD leaf is
  supplied to the diploid tree, while ALL OrthoFinder HOG homoeologs are retained
  in ``atoms.tsv`` and ``leaf_blocks.tsv`` so both external tools receive full
  credit for WGD DCS / homoeolog scoring and intra-block marker-order D3.
- Every run is exported into the standard 4-file bundle and scored via the exact
  official fixed-denominator rubric scripts (``max_evaluable=100, RI_max=88,
  rubric_complete=True``) including independent-reference-only channels.
- **IAGS** (``xjtu-omics/IAGS``) is not executed because it hard-depends on the
  proprietary commercial Gurobi Optimizer (``gurobipy``) with no open-source
  solver backend; this is recorded transparently in the output report.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any

BENCH_ROOT = Path(__file__).resolve().parents[1]
REPO = next(
    (p for p in (BENCH_ROOT, *BENCH_ROOT.parents) if (p / "pyproject.toml").is_file()),
    BENCH_ROOT.parent,
)
def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return REPO / "data/_cache/pancake_benchmarks"


EXT_ROOT = _resolve_data_root()
SHARED_VERT = Path(os.environ.get("SHARED_VERTEBRATES", str(EXT_ROOT / "shared_vertebrates")))
ROS_CACHE = REPO / "data/_cache/rosaceae_jung2012"

TOOLS_ROOT = Path(
    os.environ.get("EXTERNAL_COMPARATORS_TOOLS_ROOT")
    or os.environ.get("T11_EXT_TOOLS")
    or Path(tempfile.gettempdir()) / "pancake_external_comparators_tools"
)
MGRA_BIN = TOOLS_ROOT / "mgra/build/mgra"
DESCH_INFER = TOOLS_ROOT / "DESCHRAMBLER/code/inferAdjProb"
DESCH_BIN = TOOLS_ROOT / "DESCHRAMBLER/code/deschrambler"
DESCH_REFINE = TOOLS_ROOT / "DESCHRAMBLER/script/refine_adjprob.pl"

WORK_ROOT = Path(
    os.environ.get("EXTERNAL_COMPARATORS_WORK_ROOT")
    or os.environ.get("T11_EXT_WORK")
    or Path(tempfile.gettempdir()) / "pancake_external_comparators_work"
)
REPORT_PATH = BENCH_ROOT / "results" / "external_comparators_report.json"

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.sim.tree import TreeNode  # noqa: E402


# ---------------------------------------------------------------------------
# Generic helpers
# ---------------------------------------------------------------------------

def _clean_error(text: str) -> str:
    for root in (WORK_ROOT, TOOLS_ROOT):
        for prefix in {str(root), str(root.resolve())}:
            text = text.replace(prefix + os.sep, "").replace(prefix, ".")
    return text


def _load_mod(name: str, rel_path: str) -> Any:
    path = REPO / rel_path
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sdir = str(path.parent)
    if sdir not in sys.path:
        sys.path.insert(0, sdir)
    spec.loader.exec_module(mod)
    return mod


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _load_bed_orders(bed_dirs: list[Path], species: list[str], genes_dir: Path) -> dict[tuple[str, str], tuple[str, int]]:
    """Map (species, gene_id) -> (chr_id, 1-based gene_order) from BED (fallback genes.<Sp>.list)."""
    out: dict[tuple[str, str], tuple[str, int]] = {}
    for sp in species:
        bed_p: Path | None = None
        for d in bed_dirs:
            cand = d / f"{sp}.bed"
            if cand.is_file():
                bed_p = cand
                break
        if bed_p is not None:
            with bed_p.open(encoding="utf-8", newline="") as fh:
                reader = csv.DictReader(fh, delimiter="\t")
                if reader.fieldnames and "gene_id" in reader.fieldnames:
                    for row in reader:
                        out[(sp, str(row["gene_id"]).strip())] = (
                            str(row["chr"]).strip(),
                            int(row["order"]),
                        )
                    continue
        # Fallback: 1-based sorted coordinate rank from OrthoFinder genes.<Sp>.list
        gfile = genes_dir / f"genes.{sp}.list"
        by_chr: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
        with gfile.open(encoding="utf-8") as fh:
            for line in fh:
                toks = line.strip().split("\t")
                if len(toks) < 5:
                    continue
                by_chr[toks[0]].append((int(toks[1]), int(toks[2]), toks[4]))
        for c, rows in by_chr.items():
            rows.sort()
            for idx, (_, _, gid) in enumerate(rows, 1):
                out[(sp, gid)] = (c, idx)
    return out


# ---------------------------------------------------------------------------
# Independent OrthoFinder 3.1.5 -> GRIMM-Synteny Conserved Block (SF) Builder
# ---------------------------------------------------------------------------

@dataclass
class SFBlock:
    bid_int: int           # 1..K
    block_id: str          # "B0001".."B0NNN"
    markers: list[tuple[str, dict[str, list[str]]]]  # ordered along ref_sp: (hog_id, {sp: [gids]})


@dataclass
class SFDataset:
    blocks: list[SFBlock]
    # species -> list of chromosomes, each chr = list of (bid_int, sign in {+1,-1}, chr_id, start_ord, end_ord, n_mk)
    diploid_orders: dict[str, list[tuple[str, list[tuple[int, int, int, int, int]]]]]
    # species -> list of leaf_block rows (handles both diploids and multi-copy WGD species)
    leaf_rows: list[dict[str, Any]]
    atom_rows: list[dict[str, Any]]
    stats: dict[str, Any]


def _kendall_sign(ref_ranks: list[int], sp_ranks: list[int]) -> int:
    n = len(ref_ranks)
    if n < 2:
        return 1
    conc = 0
    disc = 0
    for i in range(n):
        for j in range(i + 1, n):
            dr = ref_ranks[j] - ref_ranks[i]
            ds = sp_ranks[j] - sp_ranks[i]
            if dr * ds > 0:
                conc += 1
            elif dr * ds < 0:
                disc += 1
    return 1 if conc >= disc else -1


def build_independent_sfs(
    *,
    inp_dir: Path,
    root_og_file: str,
    all_species: list[str],
    chr_diploids: list[str],
    wgd_species: set[str],
    ref_sp: str,
    bed_dirs: list[Path],
    max_gap: int = 10,
    min_markers: int = 5,
    min_presence_frac: float = 0.80,
) -> SFDataset:
    """Build conserved synteny blocks strictly from independent OrthoFinder 3.1.5 HOGs.

    Single uniform GRIMM-Synteny chaining rule across all panels:
    1. Retain HOGs with <=1 copy in every non-WGD species, ==1 copy in ``ref_sp``,
       and present in >= ceil(min_presence_frac * len(chr_diploids)) chromosome-level
       diploids (100% when len(chr_diploids) <= 4).
    2. Link markers within ``max_gap`` marker-rank distance in ``ref_sp`` whenever
       they co-occur on the same chromosome within ``max_gap`` rank across EVERY
       chromosome-level diploid where both appear (and co-occur in >= min_present).
    3. Keep connected components with >= ``min_markers`` markers, ordered along
       ``ref_sp``.
    4. Place each block on every non-WGD species (including drafts) via its
       dominant chromosome/scaffold (>=2 markers, >=50% share) with Kendall sign
       orientation; on WGD species, detect all syntenic clusters (gap <= 120 genes,
       >=3 markers) for ``leaf_blocks.tsv`` and supply the primary (largest)
       cluster for single-copy diploid tree tools.
    """
    genes_dir = inp_dir / "genes"
    bed_orders = _load_bed_orders(bed_dirs, all_species, genes_dir)

    gene_info: dict[tuple[str, str], tuple[str, int, int, int, int]] = {}
    gene_to_sp: dict[str, str] = {}
    for sp in all_species:
        by_chr: dict[str, list[tuple[int, int, int, str]]] = defaultdict(list)
        with (genes_dir / f"genes.{sp}.list").open(encoding="utf-8") as fh:
            for line in fh:
                toks = line.strip().split("\t")
                if len(toks) < 5:
                    continue
                c, s, e, st, g = toks[0], int(toks[1]), int(toks[2]), int(toks[3]), toks[4]
                by_chr[c].append((s, e, st, g))
                gene_to_sp[g] = sp
        for c, rows in by_chr.items():
            rows.sort(key=lambda x: (x[0], x[1], x[3]))
            for idx, (s, e, st, g) in enumerate(rows):
                gene_info[(sp, g)] = (c, s, e, st, idx)

    diploid_all = [sp for sp in all_species if sp not in wgd_species]
    min_present = len(chr_diploids) if len(chr_diploids) <= 4 else max(3, math.ceil(min_presence_frac * len(chr_diploids)))

    hogs: list[tuple[str, dict[str, list[str]]]] = []
    with (inp_dir / "orthologyGroups" / root_og_file).open(encoding="utf-8") as fh:
        for hid, line in enumerate(fh, 1):
            toks = line.strip().split()
            if not toks:
                continue
            by_sp: dict[str, list[str]] = defaultdict(list)
            for g in toks:
                sp = gene_to_sp.get(g)
                if sp is not None:
                    by_sp[sp].append(g)
            if len(by_sp.get(ref_sp, ())) != 1:
                continue
            if any(len(by_sp.get(sp, ())) > 1 for sp in diploid_all):
                continue
            n_pres = sum(1 for sp in chr_diploids if len(by_sp.get(sp, ())) == 1)
            if n_pres < min_present:
                continue
            hogs.append((f"H{hid:06d}", dict(by_sp)))

    # Marker rank per chromosome across all diploid species
    mpos: dict[str, dict[str, tuple[str, int]]] = {sp: {} for sp in diploid_all}
    for sp in diploid_all:
        by_chr_m: dict[str, list[tuple[int, str]]] = defaultdict(list)
        for hid, by_sp in hogs:
            gs = by_sp.get(sp)
            if gs and len(gs) == 1:
                c, _, _, _, idx = gene_info[(sp, gs[0])]
                by_chr_m[c].append((idx, hid))
        for c, lst in by_chr_m.items():
            lst.sort()
            for r, (_, hid) in enumerate(lst):
                mpos[sp][hid] = (c, r)

    # GRIMM-Synteny single-linkage chaining
    parent = {hid: hid for hid, _ in hogs}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: str, b: str) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    ref_by_chr: dict[str, list[tuple[int, str]]] = defaultdict(list)
    for hid, _ in hogs:
        c, r = mpos[ref_sp][hid]
        ref_by_chr[c].append((r, hid))

    for c, lst in ref_by_chr.items():
        lst.sort()
        n = len(lst)
        for i in range(n):
            ri, hi = lst[i]
            for j in range(i + 1, min(n, i + max_gap + 1)):
                rj, hj = lst[j]
                if rj - ri > max_gap:
                    break
                co_ok = 1  # ref_sp already matches
                bad = False
                for sp in chr_diploids:
                    if sp == ref_sp:
                        continue
                    pi = mpos[sp].get(hi)
                    pj = mpos[sp].get(hj)
                    if pi is None or pj is None:
                        continue
                    if pi[0] != pj[0] or abs(pi[1] - pj[1]) > max_gap:
                        bad = True
                        break
                    co_ok += 1
                if not bad and co_ok >= min_present:
                    union(hi, hj)

    comps: dict[str, list[tuple[str, dict[str, list[str]]]]] = defaultdict(list)
    for hid, by_sp in hogs:
        comps[find(hid)].append((hid, by_sp))

    raw_blocks: list[list[tuple[str, dict[str, list[str]]]]] = []
    for members in comps.values():
        if len(members) < min_markers:
            continue
        members.sort(key=lambda x: mpos[ref_sp][x[0]])
        raw_blocks.append(members)
    raw_blocks.sort(key=lambda mems: (mpos[ref_sp][mems[0][0]][0], mpos[ref_sp][mems[0][0]][1]))

    blocks: list[SFBlock] = []
    for idx, mems in enumerate(raw_blocks, 1):
        blocks.append(SFBlock(bid_int=idx, block_id=f"B{idx:04d}", markers=mems))

    # Build per-species signed chromosome block orders & leaf_blocks.tsv rows
    diploid_orders: dict[str, list[tuple[str, list[tuple[int, int, int, int, int]]]]] = {}
    leaf_rows: list[dict[str, Any]] = []

    for sp in all_species:
        chr_placements: dict[str, list[tuple[float, int, int, int, int, int]]] = defaultdict(list)
        if sp not in wgd_species:
            for blk in blocks:
                pts: list[tuple[str, int, int, int]] = []  # (chr, sp_mrank, ref_idx, bed_ord)
                for ref_i, (hid, by_sp) in enumerate(blk.markers):
                    gs = by_sp.get(sp)
                    if not gs:
                        continue
                    g = gs[0]
                    c, sr = mpos[sp][hid]
                    bc, bord = bed_orders.get((sp, g), (c, sr + 1))
                    pts.append((bc, sr, ref_i, bord))
                if len(pts) < 2:
                    continue
                chr_cnt = Counter(p[0] for p in pts)
                dom_chr, dom_n = sorted(chr_cnt.items(), key=lambda kv: (-kv[1], kv[0]))[0]
                if dom_n < 2 or dom_n / len(pts) < 0.50:
                    continue
                dpts = [p for p in pts if p[0] == dom_chr]
                sign = 1 if sp == ref_sp else _kendall_sign([p[2] for p in dpts], [p[1] for p in dpts])
                ords = sorted(p[3] for p in dpts)
                med_ord = float(ords[len(ords) // 2])
                chr_placements[dom_chr].append((med_ord, blk.bid_int, sign, ords[0], ords[-1], len(dpts)))
                leaf_rows.append(
                    {
                        "genome": sp,
                        "chr_id": dom_chr,
                        "start_order": ords[0],
                        "end_order": ords[-1],
                        "block_id": blk.block_id,
                        "orientation": "+" if sign > 0 else "-",
                        "n_columns": len(dpts),
                    }
                )
        else:
            # WGD species: detect all syntenic clusters for leaf_blocks.tsv, pick primary cluster for 1-copy tools
            for blk in blocks:
                by_c: dict[str, list[tuple[int, int]]] = defaultdict(list)  # chr -> [(bed_ord, ref_i)]
                for ref_i, (hid, by_sp) in enumerate(blk.markers):
                    for g in by_sp.get(sp, ()):
                        if (sp, g) in bed_orders:
                            bc, bord = bed_orders[(sp, g)]
                            by_c[bc].append((bord, ref_i))
                        elif (sp, g) in gene_info:
                            c, _, _, _, idx = gene_info[(sp, g)]
                            by_c[c].append((idx + 1, ref_i))
                clusters: list[tuple[int, str, int, int, int, float]] = []
                for c, pts in by_c.items():
                    pts.sort()
                    cur: list[tuple[int, int]] = [pts[0]]
                    for p in pts[1:]:
                        if p[0] - cur[-1][0] <= 120:
                            cur.append(p)
                        else:
                            if len(cur) >= 3:
                                sign = _kendall_sign([x[1] for x in cur], [x[0] for x in cur])
                                clusters.append((len(cur), c, cur[0][0], cur[-1][0], sign, float(cur[len(cur) // 2][0])))
                            cur = [p]
                    if len(cur) >= 3:
                        sign = _kendall_sign([x[1] for x in cur], [x[0] for x in cur])
                        clusters.append((len(cur), c, cur[0][0], cur[-1][0], sign, float(cur[len(cur) // 2][0])))
                if not clusters:
                    continue
                for n_c, c, s_o, e_o, sign, _ in clusters:
                    leaf_rows.append(
                        {
                            "genome": sp,
                            "chr_id": c,
                            "start_order": s_o,
                            "end_order": e_o,
                            "block_id": blk.block_id,
                            "orientation": "+" if sign > 0 else "-",
                            "n_columns": n_c,
                        }
                    )
                # Primary (largest) cluster supplied to single-copy diploid tree tools
                clusters.sort(key=lambda x: (-x[0], x[1], x[2]))
                n_c, c, s_o, e_o, sign, med_o = clusters[0]
                chr_placements[c].append((med_o, blk.bid_int, sign, s_o, e_o, n_c))

        ordered_chrs: list[tuple[str, list[tuple[int, int, int, int, int]]]] = []
        for c in sorted(chr_placements):
            lst = sorted(chr_placements[c], key=lambda x: (x[0], x[1]))
            ordered_chrs.append((c, [(b, sgn, so, eo, nc) for _, b, sgn, so, eo, nc in lst]))
        diploid_orders[sp] = ordered_chrs

    # Build atoms.tsv with per-marker atoms in canonical ref_sp order inside each block
    atom_rows: list[dict[str, Any]] = []
    for blk in blocks:
        for m_i, (hid, by_sp) in enumerate(blk.markers, 1):
            genes = []
            for sp in all_species:
                for g in by_sp.get(sp, ()):
                    genes.append([sp, g])
            atom_rows.append(
                {
                    "atom_id": f"{blk.block_id}_m{m_i:04d}",
                    "block_id": blk.block_id,
                    "genes": json.dumps(genes, separators=(",", ":")),
                    "orientation": "+",
                    "atom_orientation": "+",
                }
            )

    stats = {
        "n_eligible_1to1_hogs": len(hogs),
        "n_blocks": len(blocks),
        "n_markers_in_blocks": sum(len(b.markers) for b in blocks),
        "marker_retention_frac": round(sum(len(b.markers) for b in blocks) / max(1, len(hogs)), 4),
        "blocks_per_species": {
            sp: sum(len(ch_blks) for _, ch_blks in chs)
            for sp, chs in diploid_orders.items()
        },
    }
    return SFDataset(
        blocks=blocks,
        diploid_orders=diploid_orders,
        leaf_rows=leaf_rows,
        atom_rows=atom_rows,
        stats=stats,
    )


# ---------------------------------------------------------------------------
# DESCHRAMBLER Runner (compiled upstream C/C++ + official refine & split filter)
# ---------------------------------------------------------------------------

def _tree_with_target(node: TreeNode, target_name: str, is_root: bool = True) -> str:
    """Emit Newick with branch lengths 0.1 and DESCHRAMBLER ``@`` marker on ``target_name``."""
    if node.is_leaf():
        return f"{node.name}:0.1"
    inner = ",".join(_tree_with_target(ch, target_name, False) for ch in node.children)
    at = "@" if node.name == target_name else ""
    if is_root:
        return f"({inner}){at};"
    return f"({inner}){at}:0.1"


def _clade_leaves(node: TreeNode) -> list[str]:
    if node.is_leaf():
        return [node.name]
    out: list[str] = []
    for ch in node.children:
        out.extend(_clade_leaves(ch))
    return out


def _tree_distances(root: TreeNode) -> dict[tuple[str, str], float]:
    """Pairwise leaf distances assuming uniform 0.1 edge lengths."""
    parent: dict[str, str | None] = {}
    depth: dict[str, int] = {}
    leaves: list[str] = []

    def _walk(nd: TreeNode, par: str | None, d: int) -> None:
        parent[nd.name] = par
        depth[nd.name] = d
        if nd.is_leaf():
            leaves.append(nd.name)
        for ch in nd.children:
            _walk(ch, nd.name, d + 1)

    _walk(root, None, 0)
    dists: dict[tuple[str, str], float] = {}
    for a in leaves:
        for b in leaves:
            if a == b:
                dists[(a, b)] = 0.0
                continue
            x, y = a, b
            steps = 0
            while depth[x] > depth[y]:
                x = parent[x]  # type: ignore[assignment]
                steps += 1
            while depth[y] > depth[x]:
                y = parent[y]  # type: ignore[assignment]
                steps += 1
            while x != y:
                x = parent[x]  # type: ignore[assignment]
                y = parent[y]  # type: ignore[assignment]
                steps += 2
            dists[(a, b)] = steps * 0.1
    return dists


def _signed_joins_for_species(chs: list[tuple[str, list[tuple[int, int, int, int, int]]]]) -> set[tuple[int, int]]:
    joins: set[tuple[int, int]] = set()
    for _, blks in chs:
        seq = [b * sgn for b, sgn, _, _, _ in blks]
        if not seq:
            continue
        joins.add((0, seq[0]))
        joins.add((-seq[0], 0))
        joins.add((seq[-1], 0))
        joins.add((0, -seq[-1]))
        for a, b in zip(seq, seq[1:]):
            joins.add((a, b))
            joins.add((-b, -a))
    return joins


def run_deschrambler_panel(
    *,
    sf: SFDataset,
    tree_newick: str,
    target_nodes: list[str],
    chr_diploids: set[str],
    work_dir: Path,
    min_adj_scr: float = 0.0001,
) -> tuple[dict[str, list[list[tuple[str, str]]]], float]:
    """Run compiled DESCHRAMBLER for every target internal node in ``target_nodes``."""
    t0 = time.perf_counter()
    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)

    root = TreeNode.from_newick(tree_newick).ensure_node_names()
    node_map: dict[str, TreeNode] = {}

    def _index(nd: TreeNode) -> None:
        node_map[nd.name] = nd
        for ch in nd.children:
            _index(ch)

    _index(root)
    all_leaves = _clade_leaves(root)
    tdists = _tree_distances(root)
    n_blocks = len(sf.blocks)

    # Precompute <sp>.joins and join lookup sets for all leaves
    joins_by_sp: dict[str, set[tuple[int, int]]] = {}
    for sp in all_leaves:
        chs = sf.diploid_orders.get(sp, [])
        joins_by_sp[sp] = _signed_joins_for_species(chs)

    reconstructed: dict[str, list[list[tuple[str, str]]]] = {}

    for nid in target_nodes:
        nd = node_map[nid]
        in_leaves = _clade_leaves(nd)
        out_leaves = [sp for sp in all_leaves if sp not in set(in_leaves)]
        # Pick ingroup ref species with maximum placed blocks (preferring chr-level diploid)
        ref_candidates = sorted(
            in_leaves,
            key=lambda s: (
                0 if s in chr_diploids else 1,
                -sum(len(blks) for _, blks in sf.diploid_orders.get(s, [])),
                s,
            ),
        )
        ref_sp = ref_candidates[0]
        ref_blocks = {b for _, blks in sf.diploid_orders.get(ref_sp, []) for b, _, _, _, _ in blks}

        # Re-index blocks present in ref_sp to 1..M (inferAdjProb expects 1..M densely)
        ref_sorted = sorted(ref_blocks)
        old_to_new = {old: idx for idx, old in enumerate(ref_sorted, 1)}
        new_to_old = {idx: old for idx, old in enumerate(ref_sorted, 1)}
        m_blocks = len(ref_sorted)

        ndir = work_dir / f"node_{nid}"
        ndir.mkdir(parents=True, exist_ok=True)

        # Write Genomes.Order (ingroup leaves with exact chr count + chr/scaf header; outgroups with 0)
        with (ndir / "Genomes.Order").open("w", encoding="utf-8") as go_fh:
            for sp in in_leaves:
                sp_seqs: list[list[int]] = []
                for _, blks in sf.diploid_orders.get(sp, []):
                    seq = [old_to_new[b] * sgn for b, sgn, _, _, _ in blks if b in old_to_new]
                    if seq:
                        sp_seqs.append(seq)
                go_fh.write(f">{sp} {len(sp_seqs)}\n")
                hdr_prefix = "chr" if sp in chr_diploids else "scaf"
                for c_idx, seq in enumerate(sp_seqs, 1):
                    go_fh.write(f"# {hdr_prefix}{c_idx}\n")
                    go_fh.write(" ".join(str(x) for x in seq) + " $\n")
                go_fh.write("\n")
            for sp in out_leaves:
                go_fh.write(f">{sp} 0\n# in .joins file\n\n")

        sp_new_joins: dict[str, set[tuple[int, int]]] = {}
        for sp in all_leaves:
            jset: set[tuple[int, int]] = set()
            lines = [f"#{m_blocks}"]
            for _, blks in sf.diploid_orders.get(sp, []):
                seq = [old_to_new[b] * sgn for b, sgn, _, _, _ in blks if b in old_to_new]
                if not seq:
                    continue
                lines.append(f"0 {seq[0]}")
                jset.add((0, seq[0]))
                jset.add((-seq[0], 0))
                for a, b in zip(seq, seq[1:]):
                    lines.append(f"{a} {b}")
                    jset.add((a, b))
                    jset.add((-b, -a))
                lines.append(f"{seq[-1]} 0")
                jset.add((seq[-1], 0))
                jset.add((0, -seq[-1]))
            (ndir / f"{sp}.joins").write_text("\n".join(lines) + "\n", encoding="utf-8")
            sp_new_joins[sp] = jset

        # Estimate JC alpha exactly as DESCHRAMBLER script/estparJC.pl
        ref_j = sp_new_joins[ref_sp]
        alphas: list[float] = []
        for sp in all_leaves:
            if sp == ref_sp:
                continue
            sp_j = sp_new_joins[sp]
            # Breakpoint distance = number of internal adjacencies in ref absent in sp
            ref_internal = {e for e in ref_j if e[0] != 0 and e[1] != 0 and abs(e[0]) < abs(e[1])}
            shared = sum(1 for e in ref_internal if e in sp_j)
            bdist = max(0, len(ref_internal) - shared)
            if bdist == 0 or m_blocks < 2:
                continue
            t_len = tdists[(ref_sp, sp)]
            cmp_v = 1.0 - ((2 * m_blocks - 1) * bdist) / ((2 * m_blocks - 2) * m_blocks)
            if cmp_v <= 0.0 or t_len <= 0.0:
                continue
            alpha_sp = (-1.0 / (2 * m_blocks - 1) * math.log(cmp_v)) / t_len
            if alpha_sp > 0.0:
                alphas.append(alpha_sp)
        jkalpha = (sum(alphas) / len(alphas)) if alphas else 0.0001

        tree_p = ndir / "tree.txt"
        tree_p.write_text(_tree_with_target(root, nid, True) + "\n", encoding="utf-8")

        # 1. inferAdjProb
        p1 = subprocess.run(
            [str(DESCH_INFER), ref_sp, f"{jkalpha:.10g}", str(tree_p), "Genomes.Order"],
            cwd=ndir,
            capture_output=True,
            text=True,
        )
        if p1.returncode != 0 or not (ndir / "adjacencies.prob").is_file():
            raise RuntimeError(f"DESCHRAMBLER inferAdjProb failed on {nid}:\n{p1.stderr}\n{p1.stdout}")

        # 2. refine_adjprob.pl
        p2 = subprocess.run(
            ["perl", str(DESCH_REFINE), str(ndir / "adjacencies.prob")],
            cwd=ndir,
            capture_output=True,
            text=True,
        )
        if p2.returncode != 0:
            raise RuntimeError(f"refine_adjprob.pl failed on {nid}:\n{p2.stderr}")
        cons_p = ndir / "block_consscores.txt"
        cons_p.write_text(p2.stdout, encoding="utf-8")

        # 3. deschrambler
        apcf_p = ndir / "Ancestor.APCF.partial"
        adjs_p = ndir / "Ancestor.ADJS"
        p3 = subprocess.run(
            [str(DESCH_BIN), str(min_adj_scr), str(cons_p), str(apcf_p), str(adjs_p)],
            cwd=ndir,
            capture_output=True,
            text=True,
        )
        if p3.returncode != 0 or not apcf_p.is_file():
            raise RuntimeError(f"deschrambler failed on {nid}:\n{p3.stderr}\n{p3.stdout}")

        # 4. Parse APCFs + add_missing_blocks + official split_weak_joins filter
        raw_cars: list[list[int]] = []
        used: set[int] = set()
        for line in apcf_p.read_text(encoding="utf-8").splitlines():
            s = line.strip()
            if not s or s.startswith(">") or s.startswith("#"):
                continue
            toks = [int(t) for t in s.split() if t != "$"]
            if toks:
                raw_cars.append(toks)
                for x in toks:
                    used.add(abs(x))
        for b_new in range(1, m_blocks + 1):
            if b_new not in used:
                raw_cars.append([b_new])

        # Apply exact split_weak_joins.pl rule (line 65: incnt == 0 || (incnt == 1 && outcnt == 0))
        final_cars: list[list[tuple[str, str]]] = []
        for car in raw_cars:
            split_pts: list[int] = []
            for i in range(len(car) - 1):
                b1, b2 = car[i], car[i + 1]
                incnt = sum(1 for sp in in_leaves if (b1, b2) in sp_new_joins[sp])
                outcnt = sum(1 for sp in out_leaves if (b1, b2) in sp_new_joins[sp])
                if out_leaves:
                    if incnt == 0 or (incnt == 1 and outcnt == 0):
                        split_pts.append(i + 1)
                else:
                    if incnt == 0:
                        split_pts.append(i + 1)
            prev = 0
            for sp_pt in (*split_pts, len(car)):
                seg = car[prev:sp_pt]
                if seg:
                    final_cars.append(
                        [(f"B{new_to_old[abs(x)]:04d}", "+" if x > 0 else "-") for x in seg]
                    )
                prev = sp_pt

        # Also add any global block missing from ref_sp as unplaced singleton if desired? No:
        # DESCHRAMBLER operates strictly on ref_sp blocks (standard behavior).
        reconstructed[nid] = final_cars

    elapsed = round(time.perf_counter() - t0, 3)
    return reconstructed, elapsed


# ---------------------------------------------------------------------------
# MGRA2 v2.3.0 Runner (compiled upstream C++ with Blossom V + linearization)
# ---------------------------------------------------------------------------

def _mgra_newick(node: TreeNode, sp_to_code: dict[str, str]) -> str:
    if node.is_leaf():
        return sp_to_code[node.name]
    return "(" + ",".join(_mgra_newick(ch, sp_to_code) for ch in node.children) + ")"


def _parse_mgra_gen(path: Path) -> list[list[tuple[str, str]]]:
    cars: list[list[tuple[str, str]]] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        toks = [t for t in s.split() if t not in {"$", "@"}]
        if not toks:
            continue
        car: list[tuple[str, str]] = []
        for t in toks:
            ori = "-" if t.startswith("-") else "+"
            bid = int(t.lstrip("+-"))
            car.append((f"B{bid:04d}", ori))
        cars.append(car)
    return cars


def run_mgra2_panel(
    *,
    sf: SFDataset,
    tree_newick: str,
    target_nodes: list[str],
    work_dir: Path,
) -> tuple[dict[str, list[list[tuple[str, str]]]], float]:
    """Run compiled MGRA2 v2.3.0 (published 3-round DCJ-indel + Blossom V + linearization)."""
    t0 = time.perf_counter()
    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)

    root = TreeNode.from_newick(tree_newick).ensure_node_names()
    all_leaves = _clade_leaves(root)
    # Assign single uppercase letter codes A..Z (works for up to 26 leaves; our max is 21)
    assert len(all_leaves) <= 26
    sp_to_code = {sp: chr(ord("A") + i) for i, sp in enumerate(all_leaves)}
    code_to_sp = {c: sp for sp, c in sp_to_code.items()}

    def _invoke_mgra(allowed_bids: set[int] | None, run_dir: Path) -> subprocess.CompletedProcess[str]:
        if run_dir.exists():
            shutil.rmtree(run_dir)
        run_dir.mkdir(parents=True, exist_ok=True)
        cfg_lines = ["[Genomes]"]
        for sp in all_leaves:
            cfg_lines.append(f"{sp_to_code[sp]} {sp}")
        cfg_lines.append("")
        cfg_lines.append("[Trees]")
        cfg_lines.append(_mgra_newick(root, sp_to_code))
        cfg_p = run_dir / "mgra.cfg"
        cfg_p.write_text("\n".join(cfg_lines) + "\n", encoding="utf-8")

        grimm_lines: list[str] = []
        for sp in all_leaves:
            grimm_lines.append(f"> {sp_to_code[sp]}")
            for _, blks in sf.diploid_orders.get(sp, []):
                kept = [
                    (b, sgn) for b, sgn, _, _, _ in blks
                    if allowed_bids is None or b in allowed_bids
                ]
                if not kept:
                    continue
                toks = [f"{'+' if sgn > 0 else '-'}{b}" for b, sgn in kept]
                grimm_lines.append(" ".join(toks) + " $")
        grimm_p = run_dir / "genomes.grimm"
        grimm_p.write_text("\n".join(grimm_lines) + "\n", encoding="utf-8")
        out_dir = run_dir / "out"
        return subprocess.run(
            [str(MGRA_BIN), "-c", str(cfg_p), "-g", str(grimm_p), "-o", str(out_dir)],
            cwd=run_dir,
            capture_output=True,
            text=True,
            timeout=600,
        )

    proc = _invoke_mgra(None, work_dir)
    out_dir = work_dir / "out"
    if proc.returncode != 0:
        # MGRA2 v2.3.0 indel stage can throw unordered_map::at when blocks are missing in leaves;
        # fall back to MGRA2's documented universal single-copy block set (present in every leaf).
        univ: set[int] | None = None
        for sp in all_leaves:
            sp_bids = {b for _, blks in sf.diploid_orders.get(sp, []) for b, _, _, _, _ in blks}
            univ = sp_bids if univ is None else (univ & sp_bids)
        univ = univ or set()
        print(
            f"    [MGRA2] indel stage exited {proc.returncode}; retrying on {len(univ)} universal blocks",
            flush=True,
        )
        proc = _invoke_mgra(univ, work_dir)
        if proc.returncode != 0:
            raise RuntimeError(f"MGRA2 failed even on universal blocks ({work_dir}):\n{proc.stderr}\n{proc.stdout[-2000:]}")

    # Index generated internal genome files by frozenset of leaf codes
    all_codes = frozenset(sp_to_code.values())
    gen_by_split: dict[frozenset[str], Path] = {}
    for gp in sorted((out_dir / "genomes").glob("*.gen")):
        stem = gp.stem
        if not stem or not all(ch in code_to_sp for ch in stem):
            continue
        fset = frozenset(stem)
        gen_by_split[fset] = gp

    # Map each requested internal node to its corresponding MGRA2 internal vertex
    node_map: dict[str, TreeNode] = {}

    def _index(nd: TreeNode) -> None:
        node_map[nd.name] = nd
        for ch in nd.children:
            _index(ch)

    _index(root)

    reconstructed: dict[str, list[list[tuple[str, str]]]] = {}
    for nid in target_nodes:
        nd = node_map[nid]
        cset = frozenset(sp_to_code[s] for s in _clade_leaves(nd))
        comp = all_codes - cset
        gp: Path | None = None
        if cset in gen_by_split:
            gp = gen_by_split[cset]
        elif comp in gen_by_split:
            gp = gen_by_split[comp]
        elif nd is root:
            # Unrooted binary tree merges root into the internal branch between its two children;
            # match the child clade of size >= 2 (the internal vertex incident to the root edge)
            for ch in nd.children:
                ch_set = frozenset(sp_to_code[s] for s in _clade_leaves(ch))
                if len(ch_set) >= 2 and ch_set in gen_by_split:
                    gp = gen_by_split[ch_set]
                    break
        if gp is None:
            raise RuntimeError(
                f"MGRA2 did not emit genome for node {nid} (codes={sorted(cset)}; available={sorted(''.join(sorted(k)) for k in gen_by_split)})"
            )
        reconstructed[nid] = _parse_mgra_gen(gp)

    elapsed = round(time.perf_counter() - t0, 3)
    return reconstructed, elapsed


# ---------------------------------------------------------------------------
# Standard 4-file bundle exporter
# ---------------------------------------------------------------------------

def export_external_bundle(
    *,
    sf: SFDataset,
    node_cars: dict[str, list[list[tuple[str, str]]]],
    root_node: str,
    branches: list[tuple[str, str, int]],
    source_meta: dict[str, Any],
    out_dir: Path,
) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(
        out_dir / "leaf_blocks.tsv",
        ["genome", "chr_id", "start_order", "end_order", "block_id", "orientation", "n_columns"],
        sf.leaf_rows,
    )
    write_tsv(
        out_dir / "atoms.tsv",
        ["atom_id", "block_id", "genes", "orientation", "atom_orientation"],
        sf.atom_rows,
    )
    anc_nodes: dict[str, Any] = {}
    for nid, cars in node_cars.items():
        anc_nodes[nid] = {
            "mode": "directed",
            "cars": [
                {"car_id": f"{nid}_C{i:03d}", "blocks": [[b, o] for b, o in car]}
                for i, car in enumerate(cars, 1)
            ],
        }
    (out_dir / "ancestral_karyotype.json").write_text(
        json.dumps(
            {
                "format_version": "pancake_ancestral_bundle_v1.1",
                "coordinate_system": "gene_order",
                "gene_order_base": 1,
                "interval_convention": "inclusive",
                "root_node": root_node,
                "source": source_meta,
                "nodes": anc_nodes,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    write_tsv(
        out_dir / "branch_wgd.tsv",
        ["branch", "has_wgd", "detail"],
        [
            {"branch": f"{p}->{c}", "has_wgd": w, "detail": "protocol_ploidy" if w else ""}
            for p, c, w in branches
        ],
    )
    return out_dir


def _extract_summary(bench: str, tool: str, rep: dict[str, Any], runtime_sec: float, sf_stats: dict[str, Any]) -> dict[str, Any]:
    sc = rep["scores"]
    mt = rep["metrics"]
    if bench == "rosaceae_jung2012":
        ri = sc["resolution_independent_100"]
        ri_ns = sc.get("RI_100_singleton_debiased", ri)
        d1_2 = sc["D1_block_purity"]["D1_2_cross_genus_ortholog"]
        d2 = sc["D2_ancestral_partition"]["score"]
        d3 = sc["D3_adjacency_and_orientation"]["score"]
        d4 = sc["D4_polyploidy_and_landmarks"]["score"]
        d5 = sc["D5_cohesion_and_robustness"]["score"]
        n_car = mt["root_n_car"]
        n_car_ns = mt.get("root_n_car_non_singleton", n_car)
        cov = mt["ark9_curated"]["coverage"]
        ari = mt["ark9_curated"]["clustering"]["ari"]
        sf1 = mt["adjacencies_rosaceae"]["inter_block_eval"].get("signed_f1")
        d3_indep = sc.get("RI_100_independent_d3_only")
        d3_strict = sc.get("RI_100_strict_parsimony_free")
    elif bench == "grass_murat2010":
        ri = sc["RI_100"]
        ri_ns = sc.get("RI_100_singleton_debiased", ri)
        d1_2 = sc["D1_block_purity"]["D1_2_cross_subfamily_coassignment"]
        d2 = sc["D2_ancestral_partition"]["score"]
        d3 = sc["D3_adjacency_and_orientation"]["score"]
        d4 = sc["D4_polyploidy_and_landmarks"]["score"]
        d5 = sc["D5_cohesion_and_robustness"]["score"]
        n_car = mt["agk12_n_car"]
        n_car_ns = mt.get("agk12_n_car_non_singleton", n_car)
        cov = mt["agk12_partition"]["coverage"]
        ari = mt["agk12_partition"]["clustering"]["ari"]
        sf1 = mt["adjacencies_marker_order"]["AGK12"]["signed_f1"]
        d3_indep = sc.get("RI_100_independent_d3_only")
        d3_strict = sc.get("RI_100_strict_parsimony_free")
    elif bench == "marsupial_deakin2013":
        ri = sc["RI_100"]
        ri_ns = sc.get("RI_100_singleton_debiased", ri)
        d1_2 = sc["D1_block_purity"]["D1_2_four_clade_coassignment"]
        d2 = sc["D2_ancestral_partition"]["score"]
        d3 = sc["D3_adjacency_and_orientation"]["score"]
        d4 = sc["D4_fish_and_landmarks"]["score"]
        d5 = sc["D5_cohesion_and_robustness"]["score"]
        n_car = mt["marsupialia_n_car"]
        n_car_ns = mt.get("marsupialia_n_car_non_singleton", n_car)
        cov = mt["marsupialia_partition"]["coverage"]
        ari = mt["marsupialia_partition"]["clustering"]["ari"]
        sf1 = mt["adjacencies_marker_order"]["Marsupialia"]["signed_f1"]
        d3_indep = sc.get("RI_100_independent_d3_only")
        d3_strict = sc.get("RI_100_strict_parsimony_free")
    elif bench == "eutherian_kim2017":
        ri = sc["RI_100"]
        ri_ns = sc.get("RI_100_singleton_debiased", ri)
        d1_2 = sc["D1_block_purity"]["D1_2_three_superorder_coassignment"]
        d2 = sc["D2_ancestral_partition"]["score"]
        d3 = sc["D3_adjacency_and_orientation"]["score"]
        d4 = sc["D4_fish_cytogenetics_and_eutherian_landmarks"]["score"]
        d5 = sc["D5_cohesion_and_robustness"]["score"]
        n_car = mt["eut_n_car"]
        n_car_ns = mt.get("eut_n_car_non_singleton", n_car)
        cov = mt["eut_sf_human_gene_coverage"]
        ari = mt["partition_by_node"]["EUT"]["raw_racf_ari"]
        sf1 = mt["adjacencies_sf_order"]["EUT"]["signed_f1"]
        d3_indep = ri
        d3_strict = ri
    else:
        raise ValueError(bench)

    # External single-copy tools (DESCHRAMBLER, MGRA2) cannot detect WGD natively;
    # protocol_ploidy awards D4.1=5.0/5.0 matching AGORA's evaluation convention.
    # Also record blind RI_100 without that 5.0-pt WGD prior on WGD plant panels.
    wgd_prior_pts = 5.0 if bench in {"rosaceae_jung2012", "grass_murat2010"} else 0.0
    ri_blind = round(float(ri) - (wgd_prior_pts / 88.0 * 100.0), 2)

    return {
        "benchmark": bench,
        "tool": tool,
        "status": rep["status"],
        "rubric_complete": rep.get("rubric_complete", True),
        "missing_components": rep.get("missing_components", []),
        "RI_100": round(float(ri), 2),
        "RI_100_blind_no_wgd_prior": ri_blind,
        "RI_100_singleton_debiased": round(float(ri_ns), 2),
        "RI_100_independent_d3_only": round(float(d3_indep), 2) if d3_indep is not None else None,
        "RI_100_strict_parsimony_free": round(float(d3_strict), 2) if d3_strict is not None else None,
        "D1_2": round(float(d1_2), 2),
        "D2": round(float(d2), 2),
        "D3": round(float(d3), 2),
        "D4": round(float(d4), 2),
        "D5": round(float(d5), 2),
        "n_car": n_car,
        "n_car_non_singleton": n_car_ns,
        "coverage": round(float(cov), 4),
        "ari": round(float(ari), 4) if ari is not None else None,
        "signed_f1": round(float(sf1), 4) if sf1 is not None else None,
        "recon_seconds": runtime_sec,
        "sf_stats": sf_stats,
    }


# ---------------------------------------------------------------------------
# Benchmark runners
# ---------------------------------------------------------------------------

def run_tool_on_panel(
    tool: str,
    sf: SFDataset,
    tree_newick: str,
    target_nodes: list[str],
    chr_diploids: set[str],
    work_dir: Path,
) -> tuple[dict[str, list[list[tuple[str, str]]]], float]:
    if tool == "DESCHRAMBLER":
        return run_deschrambler_panel(
            sf=sf, tree_newick=tree_newick, target_nodes=target_nodes,
            chr_diploids=chr_diploids, work_dir=work_dir,
        )
    if tool == "MGRA2":
        return run_mgra2_panel(
            sf=sf, tree_newick=tree_newick, target_nodes=target_nodes,
            work_dir=work_dir,
        )
    raise ValueError(tool)


def bench_rosaceae(tools: list[str]) -> list[dict[str, Any]]:
    mod = _load_mod("ros_eval_t11", str(BENCH_ROOT / "rosaceae_jung2012/scripts/evaluate_structure.py"))
    bench = BENCH_ROOT / "rosaceae_jung2012"
    tree_4g = (bench / "inputs/tree.nwk").read_text(encoding="utf-8").strip()
    tree_3g = (bench / "inputs/tree_3genome.nwk").read_text(encoding="utf-8").strip()
    branches_4g = [
        ("Root", "Vvi", 0), ("Root", "Rosaceae", 0), ("Rosaceae", "Fve", 0),
        ("Rosaceae", "Spiraeoideae", 0), ("Spiraeoideae", "Ppe", 0), ("Spiraeoideae", "Mdo", 1),
    ]
    branches_3g = [("Root", "Vvi", 0), ("Root", "Rosaceae", 0), ("Rosaceae", "Fve", 0), ("Rosaceae", "Ppe", 0)]

    sf4 = build_independent_sfs(
        inp_dir=ROS_CACHE / "agora/input4_of",
        root_og_file="orthologyGroups.Root.list",
        all_species=["Fve", "Ppe", "Mdo", "Vvi"],
        chr_diploids=["Fve", "Ppe", "Vvi"],
        wgd_species={"Mdo"},
        ref_sp="Ppe",
        bed_dirs=[ROS_CACHE / "beds"],
    )
    sf3 = build_independent_sfs(
        inp_dir=ROS_CACHE / "agora/input3_of",
        root_og_file="orthologyGroups.Root.list",
        all_species=["Fve", "Ppe", "Vvi"],
        chr_diploids=["Fve", "Ppe", "Vvi"],
        wgd_species=set(),
        ref_sp="Ppe",
        bed_dirs=[ROS_CACHE / "beds"],
    )

    rows: list[dict[str, Any]] = []
    for tool in tools:
        tdir = WORK_ROOT / "rosaceae_jung2012" / tool.lower()
        cars4_r1, sec4 = run_tool_on_panel(tool, sf4, tree_4g, ["Rosaceae", "Spiraeoideae"], {"Fve", "Ppe", "Vvi"}, tdir / "run_4g_rep1")
        cars4_r2, _ = run_tool_on_panel(tool, sf4, tree_4g, ["Rosaceae", "Spiraeoideae"], {"Fve", "Ppe", "Vvi"}, tdir / "run_4g_rep2")
        cars3, _ = run_tool_on_panel(tool, sf3, tree_3g, ["Rosaceae"], {"Fve", "Ppe", "Vvi"}, tdir / "run_3g")

        meta = {"tool": tool, "input": "OrthoFinder_3.1.5_GRIMM_SF_gap10_min5"}
        e4_r1 = export_external_bundle(sf=sf4, node_cars=cars4_r1, root_node="Rosaceae", branches=branches_4g, source_meta=meta, out_dir=tdir / "export_4g_rep1")
        e4_r2 = export_external_bundle(sf=sf4, node_cars=cars4_r2, root_node="Rosaceae", branches=branches_4g, source_meta=meta, out_dir=tdir / "export_4g_rep2")
        e3 = export_external_bundle(sf=sf3, node_cars=cars3, root_node="Rosaceae", branches=branches_3g, source_meta=meta, out_dir=tdir / "export_3g")

        rep = mod.evaluate_pancake_run(
            None, tag=f"ros_{tool.lower()}", skeleton="external", min_block_columns=120,
            compare_3g_export_dir=e3, export_dir=e4_r1, replicate_export_dir=e4_r2,
            resolution_independent_d3=True, out_dir=tdir / "scored",
        )
        rows.append(_extract_summary("rosaceae_jung2012", tool, rep, sec4, sf4.stats))
    return rows


def bench_grass(tools: list[str]) -> list[dict[str, Any]]:
    mod = _load_mod("grass_eval_t11", str(BENCH_ROOT / "grass_murat2010/scripts/score_rubric.py"))
    cache = EXT_ROOT / "grass_murat2010"
    bench = BENCH_ROOT / "grass_murat2010"
    tree_4g = (bench / "inputs/tree_4grass.nwk").read_text(encoding="utf-8").strip()
    tree_5p = (bench / "inputs/tree_5poales.nwk").read_text(encoding="utf-8").strip()
    tree_3g = (bench / "inputs/tree_3grass.nwk").read_text(encoding="utf-8").strip()

    br_4g = [
        ("AGK12", "BOP", 0), ("BOP", "Oryza_sativa", 0), ("BOP", "Brachypodium_distachyon", 0),
        ("AGK12", "Panicoideae", 0), ("Panicoideae", "Sorghum_bicolor", 0), ("Panicoideae", "Zea_mays", 1),
    ]
    br_5p = [("Poales", "Ananas_comosus", 0), ("Poales", "AGK12", 1)] + br_4g
    br_3g = [("AGK12", "BOP", 0), ("BOP", "Oryza_sativa", 0), ("BOP", "Brachypodium_distachyon", 0), ("AGK12", "Sorghum_bicolor", 0)]

    sf4 = build_independent_sfs(
        inp_dir=cache / "agora/input_4grass_of",
        root_og_file="orthologyGroups.AGK12.list",
        all_species=["Oryza_sativa", "Brachypodium_distachyon", "Sorghum_bicolor", "Zea_mays"],
        chr_diploids=["Oryza_sativa", "Brachypodium_distachyon", "Sorghum_bicolor"],
        wgd_species={"Zea_mays"},
        ref_sp="Oryza_sativa",
        bed_dirs=[cache / "beds"],
    )
    sf5 = build_independent_sfs(
        inp_dir=cache / "agora/input_5poales_of",
        root_og_file="orthologyGroups.Poales.list",
        all_species=["Ananas_comosus", "Oryza_sativa", "Brachypodium_distachyon", "Sorghum_bicolor", "Zea_mays"],
        chr_diploids=["Ananas_comosus", "Oryza_sativa", "Brachypodium_distachyon", "Sorghum_bicolor"],
        wgd_species={"Zea_mays"},
        ref_sp="Oryza_sativa",
        bed_dirs=[cache / "beds"],
    )
    sf3 = build_independent_sfs(
        inp_dir=cache / "agora/input_3grass_of",
        root_og_file="orthologyGroups.AGK12.list",
        all_species=["Oryza_sativa", "Brachypodium_distachyon", "Sorghum_bicolor"],
        chr_diploids=["Oryza_sativa", "Brachypodium_distachyon", "Sorghum_bicolor"],
        wgd_species=set(),
        ref_sp="Oryza_sativa",
        bed_dirs=[cache / "beds"],
    )

    rows: list[dict[str, Any]] = []
    dip3 = {"Oryza_sativa", "Brachypodium_distachyon", "Sorghum_bicolor"}
    dip4 = dip3 | {"Ananas_comosus"}
    for tool in tools:
        tdir = WORK_ROOT / "grass_murat2010" / tool.lower()
        c4_r1, sec4 = run_tool_on_panel(tool, sf4, tree_4g, ["AGK12", "BOP", "Panicoideae"], dip3, tdir / "run_4g_rep1")
        c4_r2, _ = run_tool_on_panel(tool, sf4, tree_4g, ["AGK12", "BOP", "Panicoideae"], dip3, tdir / "run_4g_rep2")
        c5, _ = run_tool_on_panel(tool, sf5, tree_5p, ["AGK12", "BOP", "Panicoideae"], dip4, tdir / "run_5p")
        c3, _ = run_tool_on_panel(tool, sf3, tree_3g, ["AGK12", "BOP"], dip3, tdir / "run_3g")

        meta = {"tool": tool, "input": "OrthoFinder_3.1.5_GRIMM_SF_gap10_min5"}
        e4_r1 = export_external_bundle(sf=sf4, node_cars=c4_r1, root_node="AGK12", branches=br_4g, source_meta=meta, out_dir=tdir / "export_4g_rep1")
        e4_r2 = export_external_bundle(sf=sf4, node_cars=c4_r2, root_node="AGK12", branches=br_4g, source_meta=meta, out_dir=tdir / "export_4g_rep2")
        e5 = export_external_bundle(sf=sf5, node_cars=c5, root_node="Poales", branches=br_5p, source_meta=meta, out_dir=tdir / "export_5p")
        e3 = export_external_bundle(sf=sf3, node_cars=c3, root_node="AGK12", branches=br_3g, source_meta=meta, out_dir=tdir / "export_3g")

        rep = mod.evaluate_grass_run(
            None, tag=f"grass_{tool.lower()}", panel="4grass", skeleton="external",
            compare_5p_export_dir=e5, compare_3g_export_dir=e3,
            export_dir=e4_r1, replicate_export_dir=e4_r2, out_dir=tdir / "scored",
        )
        rows.append(_extract_summary("grass_murat2010", tool, rep, sec4, sf4.stats))
    return rows


def bench_marsupial(tools: list[str]) -> list[dict[str, Any]]:
    mod = _load_mod("mars_eval_t11", str(BENCH_ROOT / "marsupial_deakin2013/scripts/score_rubric.py"))
    cache = EXT_ROOT / "marsupial_deakin2013"
    bench = BENCH_ROOT / "marsupial_deakin2013"
    tree_10g = (bench / "inputs/tree.nwk").read_text(encoding="utf-8").strip()
    tree_p3 = (bench / "inputs/tree_paper3.nwk").read_text(encoding="utf-8").strip()

    sp10 = [
        "Monodelphis_domestica", "Gracilinanus_agilis", "Dromiciops_gliroides",
        "Sarcophilus_harrisii", "Sminthopsis_crassicaudata", "Notamacropus_eugenii",
        "Trichosurus_vulpecula", "Homo_sapiens", "Ornithorhynchus_anatinus", "Gallus_gallus",
    ]
    spp3 = [
        "Monodelphis_domestica", "Sarcophilus_harrisii", "Notamacropus_eugenii",
        "Homo_sapiens", "Gallus_gallus",
    ]
    nodes_10g = ["Marsupialia", "Ameridelphia", "Australidelphia", "Eometatheria", "Dasyuridae", "Diprotodontia", "Theria"]
    nodes_p3 = ["Marsupialia", "Australidelphia", "Theria"]
    br_10g = [
        ("Amniota", "Gallus_gallus", 0), ("Amniota", "Mammalia", 0),
        ("Mammalia", "Ornithorhynchus_anatinus", 0), ("Mammalia", "Theria", 0),
        ("Theria", "Homo_sapiens", 0), ("Theria", "Marsupialia", 0),
        ("Marsupialia", "Ameridelphia", 0), ("Ameridelphia", "Monodelphis_domestica", 0),
        ("Ameridelphia", "Gracilinanus_agilis", 0), ("Marsupialia", "Australidelphia", 0),
        ("Australidelphia", "Dromiciops_gliroides", 0), ("Australidelphia", "Eometatheria", 0),
        ("Eometatheria", "Dasyuridae", 0), ("Dasyuridae", "Sarcophilus_harrisii", 0),
        ("Dasyuridae", "Sminthopsis_crassicaudata", 0), ("Eometatheria", "Diprotodontia", 0),
        ("Diprotodontia", "Notamacropus_eugenii", 0), ("Diprotodontia", "Trichosurus_vulpecula", 0),
    ]
    br_p3 = [
        ("Amniota", "Gallus_gallus", 0), ("Amniota", "Theria", 0),
        ("Theria", "Homo_sapiens", 0), ("Theria", "Marsupialia", 0),
        ("Marsupialia", "Monodelphis_domestica", 0), ("Marsupialia", "Australidelphia", 0),
        ("Australidelphia", "Sarcophilus_harrisii", 0), ("Australidelphia", "Notamacropus_eugenii", 0),
    ]

    sf10 = build_independent_sfs(
        inp_dir=cache / "agora/input_10g_of",
        root_og_file="orthologyGroups.Amniota.list",
        all_species=sp10,
        chr_diploids=sp10,
        wgd_species=set(),
        ref_sp="Monodelphis_domestica",
        bed_dirs=[cache / "beds", SHARED_VERT / "beds"],
    )
    sfp3 = build_independent_sfs(
        inp_dir=cache / "agora/input_paper3_of",
        root_og_file="orthologyGroups.Amniota.list",
        all_species=spp3,
        chr_diploids=spp3,
        wgd_species=set(),
        ref_sp="Monodelphis_domestica",
        bed_dirs=[cache / "beds", SHARED_VERT / "beds"],
    )

    rows: list[dict[str, Any]] = []
    for tool in tools:
        tdir = WORK_ROOT / "marsupial_deakin2013" / tool.lower()
        try:
            c10_r1, sec10 = run_tool_on_panel(tool, sf10, tree_10g, nodes_10g, set(sp10), tdir / "run_10g_rep1")
            c10_r2, _ = run_tool_on_panel(tool, sf10, tree_10g, nodes_10g, set(sp10), tdir / "run_10g_rep2")
            cp3, _ = run_tool_on_panel(tool, sfp3, tree_p3, nodes_p3, set(spp3), tdir / "run_paper3")
        except Exception as exc:
            err_lines = [ln.strip() for ln in str(exc).splitlines() if ln.strip()]
            err_msg = _clean_error(" | ".join(err_lines[:3]))[:300]
            rows.append(
                {
                    "benchmark": "marsupial_deakin2013",
                    "tool": tool,
                    "status": "FAILED_UPSTREAM_TOOL",
                    "rubric_complete": False,
                    "error": err_msg,
                    "sf_stats": sf10.stats,
                }
            )
            continue

        meta = {"tool": tool, "input": "OrthoFinder_3.1.5_GRIMM_SF_gap10_min5"}
        e10_r1 = export_external_bundle(sf=sf10, node_cars=c10_r1, root_node="Amniota", branches=br_10g, source_meta=meta, out_dir=tdir / "export_10g_rep1")
        e10_r2 = export_external_bundle(sf=sf10, node_cars=c10_r2, root_node="Amniota", branches=br_10g, source_meta=meta, out_dir=tdir / "export_10g_rep2")
        ep3 = export_external_bundle(sf=sfp3, node_cars=cp3, root_node="Amniota", branches=br_p3, source_meta=meta, out_dir=tdir / "export_paper3")

        rep = mod.evaluate_marsupial_run(
            None, tag=f"mars_{tool.lower()}", panel="10g", skeleton="external",
            compare_paper3_export_dir=ep3, export_dir=e10_r1, replicate_export_dir=e10_r2,
            out_dir=tdir / "scored",
        )
        rows.append(_extract_summary("marsupial_deakin2013", tool, rep, sec10, sf10.stats))
    return rows


def bench_eutherian(tools: list[str]) -> list[dict[str, Any]]:
    mod = _load_mod("eut_eval_t11", str(BENCH_ROOT / "eutherian_kim2017/scripts/score_rubric.py"))
    cache = EXT_ROOT / "eutherian_kim2017"
    bench = BENCH_ROOT / "eutherian_kim2017"
    tree_21g = (bench / "inputs/tree.nwk").read_text(encoding="utf-8").strip()
    tree_20g = (bench / "inputs/tree_20g_no_gallus.nwk").read_text(encoding="utf-8").strip()

    r21 = TreeNode.from_newick(tree_21g).ensure_node_names()
    r20 = TreeNode.from_newick(tree_20g).ensure_node_names()
    sp21 = _clade_leaves(r21)
    sp20 = _clade_leaves(r20)
    drafts = {"Cavia_porcellus", "Echinops_telfairi", "Trichechus_manatus"}
    chr21 = [s for s in sp21 if s not in drafts]
    chr20 = [s for s in sp20 if s not in drafts]

    kim_ancs = ["EUT", "BOR", "EUA", "SIM", "CAT", "GAP", "HUC"]

    def _branches(root: TreeNode) -> list[tuple[str, str, int]]:
        out: list[tuple[str, str, int]] = []
        def _w(nd: TreeNode) -> None:
            for ch in nd.children:
                out.append((nd.name, ch.name, 0))
                _w(ch)
        _w(root)
        return out

    sf21 = build_independent_sfs(
        inp_dir=cache / "agora/input_21g_of",
        root_og_file="orthologyGroups.Amniota.list",
        all_species=sp21,
        chr_diploids=chr21,
        wgd_species=set(),
        ref_sp="Homo_sapiens",
        bed_dirs=[SHARED_VERT / "beds", cache / "beds"],
    )
    sf20 = build_independent_sfs(
        inp_dir=cache / "agora/input_20g_no_gallus_of",
        root_og_file="orthologyGroups.Theria.list",
        all_species=sp20,
        chr_diploids=chr20,
        wgd_species=set(),
        ref_sp="Homo_sapiens",
        bed_dirs=[SHARED_VERT / "beds", cache / "beds"],
    )

    rows: list[dict[str, Any]] = []
    for tool in tools:
        tdir = WORK_ROOT / "eutherian_kim2017" / tool.lower()
        try:
            c21_r1, sec21 = run_tool_on_panel(tool, sf21, tree_21g, kim_ancs, set(chr21), tdir / "run_21g_rep1")
            c21_r2, _ = run_tool_on_panel(tool, sf21, tree_21g, kim_ancs, set(chr21), tdir / "run_21g_rep2")
            c20, _ = run_tool_on_panel(tool, sf20, tree_20g, kim_ancs, set(chr20), tdir / "run_20g")
        except Exception as exc:
            err_lines = [ln.strip() for ln in str(exc).splitlines() if ln.strip()]
            err_msg = _clean_error(" | ".join(err_lines[:3]))[:300]
            rows.append(
                {
                    "benchmark": "eutherian_kim2017",
                    "tool": tool,
                    "status": "FAILED_UPSTREAM_TOOL",
                    "rubric_complete": False,
                    "error": err_msg,
                    "sf_stats": sf21.stats,
                }
            )
            continue

        meta = {"tool": tool, "input": "OrthoFinder_3.1.5_GRIMM_SF_gap10_min5"}
        e21_r1 = export_external_bundle(sf=sf21, node_cars=c21_r1, root_node="EUT", branches=_branches(r21), source_meta=meta, out_dir=tdir / "export_21g_rep1")
        e21_r2 = export_external_bundle(sf=sf21, node_cars=c21_r2, root_node="EUT", branches=_branches(r21), source_meta=meta, out_dir=tdir / "export_21g_rep2")
        e20 = export_external_bundle(sf=sf20, node_cars=c20, root_node="EUT", branches=_branches(r20), source_meta=meta, out_dir=tdir / "export_20g")

        rep = mod.evaluate_eutherian_run(
            None, tag=f"eut_{tool.lower()}", panel="21g", skeleton="external",
            export_dir=e21_r1, compare_20g_export_dir=e20, replicate_export_dir=e21_r2,
            out_dir=tdir / "scored",
        )
        rows.append(_extract_summary("eutherian_kim2017", tool, rep, sec21, sf21.stats))
    return rows


def main() -> None:
    global EXT_ROOT, SHARED_VERT
    ap = argparse.ArgumentParser(description="DESCHRAMBLER & MGRA2 external method comparison")
    ap.add_argument("--benchmarks", nargs="+", default=["rosaceae", "grass", "marsupial", "eutherian"])
    ap.add_argument("--tools", nargs="+", default=["DESCHRAMBLER", "MGRA2"])
    ap.add_argument("--data-root", type=Path, default=None, help="External benchmark data root (overrides PANCAKE_DATA_ROOT).")
    args = ap.parse_args()

    if args.data_root is not None:
        EXT_ROOT = args.data_root.expanduser()
        os.environ["PANCAKE_DATA_ROOT"] = str(EXT_ROOT)
        SHARED_VERT = Path(os.environ.get("SHARED_VERTEBRATES", str(EXT_ROOT / "shared_vertebrates")))

    if any(b in ("grass", "marsupial", "eutherian") for b in args.benchmarks) and not EXT_ROOT.is_dir():
        raise SystemExit(
            f"Missing external benchmark data root: {EXT_ROOT}. "
            "Pass --data-root or set PANCAKE_DATA_ROOT (or PANCAKE_EXTERNAL_ROOT) to your local pancake_benchmarks directory."
        )

    for bin_p in (MGRA_BIN, DESCH_INFER, DESCH_BIN, DESCH_REFINE):
        if not bin_p.is_file():
            raise FileNotFoundError(f"Required external comparator binary missing: {bin_p}")

    # Load frozen unified PANCAKE & best-AGORA baselines and D3 channel split
    unified_rep = json.loads((BENCH_ROOT / "results/cross_benchmark_report.json").read_text(encoding="utf-8"))
    channels_rep = json.loads((BENCH_ROOT / "results/d3_channel_split.json").read_text(encoding="utf-8"))

    results: list[dict[str, Any]] = []
    runners = {
        "rosaceae": bench_rosaceae,
        "grass": bench_grass,
        "marsupial": bench_marsupial,
        "eutherian": bench_eutherian,
    }
    for b in args.benchmarks:
        print(f"\n=== Running {args.tools} on {b} ===", flush=True)
        b_rows = runners[b](args.tools)
        for r in b_rows:
            if r["status"] == "FAILED_UPSTREAM_TOOL":
                print(
                    f"  {r['benchmark']:22s} {r['tool']:12s} | status=FAILED_UPSTREAM_TOOL | {r.get('error', '')}",
                    flush=True,
                )
            else:
                print(
                    f"  {r['benchmark']:22s} {r['tool']:12s} | status={r['status']:4s} complete={r['rubric_complete']} | "
                    f"RI_100={r['RI_100']:5.2f} (ns={r['RI_100_singleton_debiased']:5.2f}, indepD3={str(r['RI_100_independent_d3_only']):>5s}) | "
                    f"D1.2={r['D1_2']:5.2f} D2={r['D2']:5.2f} D3={r['D3']:5.2f} D4={r['D4']:5.2f} D5={r['D5']:5.2f} | "
                    f"CAR={r['n_car']} (ns={r['n_car_non_singleton']}) cov={r['coverage']:.3f} ARI={r['ari']} sF1={r['signed_f1']} ({r['recon_seconds']:.2f}s)",
                    flush=True,
                )
        results.extend(b_rows)

    # Assemble side-by-side comparison matrix against frozen PANCAKE default & strongest AGORA 3.1
    t6_by_bench: dict[str, dict[str, dict[str, Any]]] = defaultdict(dict)
    for row in unified_rep["scoreboard"]:
        t6_by_bench[row["benchmark"]][row["variant"]] = row
    t14_by_bench = channels_rep.get("five_parsimony_d3_benchmarks", {})

    comparison: list[dict[str, Any]] = []
    for bench_name in ("rosaceae_jung2012", "grass_murat2010", "marsupial_deakin2013", "eutherian_kim2017"):
        ext_map = {r["tool"]: r for r in results if r["benchmark"] == bench_name}
        if not ext_map:
            continue
        p_row = t6_by_bench[bench_name].get("pancake_default", {})
        agora_rows = [v for k, v in t6_by_bench[bench_name].items() if k.startswith("agora_")]
        best_a = max(agora_rows, key=lambda x: float(x.get("RI_100", -1.0))) if agora_rows else {}
        t14_b = t14_by_bench.get(bench_name, {})
        p_t14_cs = t14_b.get("pancake_frozen_default", {}).get("channel_split", {})
        a_t14_cs = t14_b.get("best_agora", {}).get("channel_split", {})
        comparison.append(
            {
                "benchmark": bench_name,
                "PANCAKE_default": {
                    "RI_100": p_row.get("RI_100"),
                    "RI_100_singleton_debiased": p_row.get("RI_100_singleton_debiased"),
                    "RI_100_independent_d3_only": p_t14_cs.get("RI_100_independent_d3_only", p_row.get("RI_100")),
                    "RI_100_strict_parsimony_free": p_t14_cs.get("RI_100_strict_parsimony_free", p_row.get("RI_100")),
                    "D2": p_row.get("D2"),
                    "D3": p_row.get("D3"),
                    "D4": p_row.get("D4"),
                    "D5": p_row.get("D5"),
                    "n_car": p_row.get("n_car"),
                    "coverage": p_row.get("coverage"),
                    "ari": p_row.get("ari"),
                    "signed_f1": p_row.get("signed_f1"),
                },
                "AGORA_best": {
                    "variant": best_a.get("variant"),
                    "RI_100": best_a.get("RI_100"),
                    "RI_100_singleton_debiased": best_a.get("RI_100_singleton_debiased"),
                    "RI_100_independent_d3_only": a_t14_cs.get("RI_100_independent_d3_only", best_a.get("RI_100")),
                    "RI_100_strict_parsimony_free": a_t14_cs.get("RI_100_strict_parsimony_free", best_a.get("RI_100")),
                    "D2": best_a.get("D2"),
                    "D3": best_a.get("D3"),
                    "D4": best_a.get("D4"),
                    "D5": best_a.get("D5"),
                    "n_car": best_a.get("n_car"),
                    "n_car_non_singleton": best_a.get("n_car_non_singleton"),
                    "coverage": best_a.get("coverage"),
                    "ari": best_a.get("ari"),
                    "signed_f1": best_a.get("signed_f1"),
                },
                "DESCHRAMBLER": ext_map.get("DESCHRAMBLER"),
                "MGRA2": ext_map.get("MGRA2"),
            }
        )

    payload = {
        "schema_version": "t11_external_comparators_v1.0",
        "protocol": {
            "sf_construction": "Independent OrthoFinder 3.1.5 HOGs -> uniform GRIMM-Synteny chaining (max_gap=10, min_markers=5, min_presence_frac=0.80); zero PANCAKE inputs or code.",
            "deschrambler": {
                "repo": "jkimlab/DESCHRAMBLER",
                "steps": "inferAdjProb (JC alpha via estparJC formula) -> refine_adjprob.pl -> deschrambler (MINADJSCR=0.0001) -> add_missing_blocks -> split_weak_joins",
            },
            "mgra2": {
                "repo": "ablab/mgra",
                "version": "2.3.0 beta (Blossom V + linearization)",
                "steps": "default 3-round DCJ-indel pipeline",
            },
            "wgd_handling_note": (
                "Both DESCHRAMBLER and MGRA2 require single-copy block permutations per genome and cannot natively model "
                "multi-copy WGD subgenomes. On WGD plant panels (Mdo in Rosaceae, Zm in Grass), the primary (largest) syntenic "
                "cluster per block is passed to the diploid tree while all OrthoFinder homoeologs are preserved in atoms.tsv "
                "and leaf_blocks.tsv for WGD DCS and intra-block D3 evaluation."
            ),
            "untested_tool_note": {
                "IAGS": "xjtu-omics/IAGS hard-depends on proprietary commercial Gurobi Optimizer (gurobipy) with no open-source solver backend; excluded for license/reproducibility reasons."
            },
        },
        "runs": results,
        "comparison": comparison,
    }
    REPORT_PATH.parent.mkdir(parents=True, exist_ok=True)
    REPORT_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {REPORT_PATH}", flush=True)


if __name__ == "__main__":
    main()
