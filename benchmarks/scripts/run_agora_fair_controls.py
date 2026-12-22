#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Fair AGORA 3.1 reruns:
1. AGORA ``plants`` with ``-minSize=0.7 -maxSize=1.8`` on the 4 remaining WGD plant panels
   (rosaceae_jung2012, grass_murat2010, sunflower_ostevik2020, legume_ren2019).
2. AGORA with OrthoFinder 3.1.5 reconciled NHX gene trees (including 2- and 3-gene
   orthogroups reconciled on Species.nwk) on plant (rosaceae_jung2012, grass_murat2010)
   and animal (marsupial_deakin2013) panels.

Exports standard 4-file common evaluation bundles for every run (main rep1, main rep2,
and stability subpanel) so all scores achieve full fixed-denominator completeness.
"""

from __future__ import annotations

import argparse
import bz2
import csv
import gzip
import json
import os
import subprocess
import sys
import time
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, TextIO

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

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.sim.tree import TreeNode  # noqa: E402


def open_text(path: Path) -> TextIO:
    if path.suffix == ".bz2":
        return bz2.open(path, "rt", encoding="utf-8")
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open(encoding="utf-8")


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


# ---------------------------------------------------------------------------
# Species tree helpers & OrthoFinder -> AGORA reconciled NHX gene-tree builder
# ---------------------------------------------------------------------------

class _SpTreeIndex:
    """Fast LCA and path lookup on AGORA's Species.nwk."""

    def __init__(self, newick: str) -> None:
        self.root = TreeNode.from_newick(newick).ensure_node_names()
        self.parent: dict[str, str | None] = {}
        self.depth: dict[str, int] = {}
        self.leaves: set[str] = set()
        self.children: dict[str, list[str]] = defaultdict(list)

        def _walk(node: TreeNode, par: str | None, d: int) -> None:
            self.parent[node.name] = par
            self.depth[node.name] = d
            if par is not None:
                self.children[par].append(node.name)
            if node.is_leaf():
                self.leaves.add(node.name)
            for ch in node.children:
                _walk(ch, node.name, d + 1)

        _walk(self.root, None, 0)

    def lca(self, a: str, b: str) -> str:
        x, y = a, b
        while self.depth[x] > self.depth[y]:
            x = self.parent[x]  # type: ignore[assignment]
        while self.depth[y] > self.depth[x]:
            y = self.parent[y]  # type: ignore[assignment]
        while x != y:
            x = self.parent[x]  # type: ignore[assignment]
            y = self.parent[y]  # type: ignore[assignment]
        return x

    def lca_many(self, nodes: list[str]) -> str:
        cur = nodes[0]
        for nxt in nodes[1:]:
            cur = self.lca(cur, nxt)
        return cur


@dataclass
class _GNode:
    name: str
    children: list[_GNode] = field(default_factory=list)
    species: str = ""
    is_dup: bool = False


def _parse_newick_tree(text: str) -> _GNode:
    """Iterative-safe recursive Newick parser for OrthoFinder Resolved_Gene_Trees."""
    s = text.strip()
    if s.endswith(";"):
        s = s[:-1].strip()
    n = len(s)
    pos = 0

    def _parse() -> _GNode:
        nonlocal pos
        children: list[_GNode] = []
        if pos < n and s[pos] == "(":
            pos += 1
            while True:
                children.append(_parse())
                if pos < n and s[pos] == ",":
                    pos += 1
                    continue
                if pos < n and s[pos] == ")":
                    pos += 1
                    break
                raise ValueError(f"Malformed Newick near pos {pos}: {s[max(0, pos-20):pos+20]!r}")
        start = pos
        while pos < n and s[pos] not in ",():;":
            pos += 1
        label = s[start:pos].strip()
        if pos < n and s[pos] == ":":
            pos += 1
            while pos < n and s[pos] not in ",();":
                pos += 1
        return _GNode(name=label, children=children)

    return _parse()


def _resolve_gene_id(raw_leaf: str, gene_to_sp: dict[str, str], species_set: set[str]) -> tuple[str, str] | None:
    if raw_leaf in gene_to_sp:
        return raw_leaf, gene_to_sp[raw_leaf]
    # OrthoFinder sometimes prefixes leaves with "<Species>_"
    for sp in species_set:
        pref = f"{sp}_"
        if raw_leaf.startswith(pref):
            cand = raw_leaf[len(pref):]
            if cand in gene_to_sp and gene_to_sp[cand] == sp:
                return cand, sp
    return None


def _prune_and_reconcile(
    root: _GNode,
    sp_idx: _SpTreeIndex,
    gene_to_sp: dict[str, str],
    og_id: str,
    of_dup_nodes: set[str],
) -> _GNode | None:
    counter = [0]

    def _rec(node: _GNode) -> _GNode | None:
        if not node.children:
            res = _resolve_gene_id(node.name, gene_to_sp, sp_idx.leaves)
            if res is None:
                return None
            gid, sp = res
            return _GNode(name=gid, children=[], species=sp, is_dup=False)
        kept = []
        for ch in node.children:
            pruned = _rec(ch)
            if pruned is not None:
                kept.append(pruned)
        if not kept:
            return None
        if len(kept) == 1:
            return kept[0]
        counter[0] += 1
        sp = sp_idx.lca_many([c.species for c in kept])
        is_dup = (node.name in of_dup_nodes) or any(c.species == sp for c in kept)
        safe_name = f"{og_id}_{node.name or f'i{counter[0]}'}"
        return _GNode(name=safe_name, children=kept, species=sp, is_dup=is_dup)

    return _rec(root)


def _build_small_og_tree(
    og_id: str,
    genes_by_sp: dict[str, list[str]],
    sp_idx: _SpTreeIndex,
) -> _GNode | None:
    """Build a reconciled gene tree for small (2- or 3-gene) OGs absent from Resolved_Gene_Trees."""
    sp_nodes: dict[str, _GNode] = {}
    ctr = [0]
    for sp, gids in sorted(genes_by_sp.items()):
        if not gids:
            continue
        if len(gids) == 1:
            sp_nodes[sp] = _GNode(name=gids[0], children=[], species=sp, is_dup=False)
        else:
            # Terminal duplication within species
            cur = _GNode(name=gids[0], children=[], species=sp, is_dup=False)
            for gid in gids[1:]:
                ctr[0] += 1
                cur = _GNode(
                    name=f"{og_id}_td{ctr[0]}",
                    children=[cur, _GNode(name=gid, children=[], species=sp, is_dup=False)],
                    species=sp,
                    is_dup=True,
                )
            sp_nodes[sp] = cur
    if len(sp_nodes) == 0:
        return None
    if len(sp_nodes) == 1:
        only = next(iter(sp_nodes.values()))
        return only if only.children else None

    # Recurse along the species tree to form the exact speciation tree
    def _walk_sp(sp_name: str) -> _GNode | None:
        if sp_name in sp_nodes:
            return sp_nodes[sp_name]
        sub = []
        for ch in sp_idx.children.get(sp_name, ()):
            res = _walk_sp(ch)
            if res is not None:
                sub.append(res)
        if not sub:
            return None
        if len(sub) == 1:
            return sub[0]
        ctr[0] += 1
        return _GNode(name=f"{og_id}_s{ctr[0]}", children=sub, species=sp_name, is_dup=False)

    return _walk_sp(sp_idx.root.name)


def _format_nhx(node: _GNode) -> str:
    d_tag = "Y" if node.is_dup else "N"
    nhx = f"[&&NHX:S={node.species}:D={d_tag}]"
    if not node.children:
        return f"{node.name}{nhx}"
    inner = ",".join(_format_nhx(ch) for ch in node.children)
    return f"({inner}){node.name}{nhx}"


def build_agora_nhx_forest(
    of_results_dir: Path,
    agora_input_dir: Path,
    out_nhx_bz2: Path,
) -> dict[str, Any]:
    """Convert OrthoFinder Resolved_Gene_Trees + Orthogroups into AGORA GeneTreeForest.nhx.bz2."""
    species_nwk = (agora_input_dir / "Species.nwk").read_text(encoding="utf-8").strip()
    sp_idx = _SpTreeIndex(species_nwk)

    gene_to_sp: dict[str, str] = {}
    for sp in sorted(sp_idx.leaves):
        gpath = agora_input_dir / "genes" / f"genes.{sp}.list"
        if not gpath.is_file():
            raise FileNotFoundError(f"missing AGORA genes file: {gpath}")
        with gpath.open(encoding="utf-8") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 5:
                    gene_to_sp[parts[4].strip()] = sp

    dup_by_og: dict[str, set[str]] = defaultdict(set)
    dup_path = of_results_dir / "Gene_Duplication_Events" / "Duplications.tsv"
    if dup_path.is_file():
        with dup_path.open(encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                og = str(row.get("Orthogroup") or "").strip()
                gn = str(row.get("Gene Tree Node") or "").strip()
                if og and gn:
                    dup_by_og[og].add(gn)

    nhx_lines: list[str] = []
    covered_ogs: set[str] = set()
    n_from_resolved = 0
    n_from_small_og = 0
    n_leaves_total = 0

    def _count_leaves(nd: _GNode) -> int:
        if not nd.children:
            return 1
        return sum(_count_leaves(c) for c in nd.children)

    rt_path = of_results_dir / "Resolved_Gene_Trees" / "Resolved_Gene_Trees.txt"
    if rt_path.is_file():
        with rt_path.open(encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if not line or ":" not in line:
                    continue
                og_id, nwk = line.split(":", 1)
                og_id = og_id.strip()
                covered_ogs.add(og_id)
                raw_root = _parse_newick_tree(nwk)
                rec = _prune_and_reconcile(
                    raw_root, sp_idx, gene_to_sp, og_id, dup_by_og.get(og_id, set())
                )
                if rec is not None and rec.children:
                    nhx_lines.append(_format_nhx(rec) + ";\n")
                    n_from_resolved += 1
                    n_leaves_total += _count_leaves(rec)

    # Supplement 2- and 3-gene orthogroups that OrthoFinder does not emit to Resolved_Gene_Trees
    og_path = of_results_dir / "Orthogroups" / "Orthogroups.tsv"
    if og_path.is_file():
        with og_path.open(encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                og_id = str(row.get("Orthogroup") or "").strip()
                if not og_id or og_id in covered_ogs:
                    continue
                genes_by_sp: dict[str, list[str]] = defaultdict(list)
                for sp in sp_idx.leaves:
                    cell = str(row.get(sp) or "").strip()
                    if not cell:
                        continue
                    for tok in cell.split(","):
                        tok = tok.strip()
                        if not tok:
                            continue
                        res = _resolve_gene_id(tok, gene_to_sp, sp_idx.leaves)
                        if res is not None:
                            genes_by_sp[res[1]].append(res[0])
                rec = _build_small_og_tree(og_id, genes_by_sp, sp_idx)
                if rec is not None and rec.children:
                    nhx_lines.append(_format_nhx(rec) + ";\n")
                    n_from_small_og += 1
                    n_leaves_total += _count_leaves(rec)

    out_nhx_bz2.parent.mkdir(parents=True, exist_ok=True)
    with bz2.open(out_nhx_bz2, "wt", encoding="utf-8") as fh:
        fh.writelines(nhx_lines)

    meta = {
        "of_results_dir": str(of_results_dir),
        "out_nhx": str(out_nhx_bz2),
        "n_trees_resolved": n_from_resolved,
        "n_trees_small_og": n_from_small_og,
        "n_trees_total": len(nhx_lines),
        "n_leaves_total": n_leaves_total,
    }
    out_nhx_bz2.with_suffix(".meta.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    return meta


# ---------------------------------------------------------------------------
# Generic AGORA runner + 4-file common bundle exporter
# ---------------------------------------------------------------------------

def run_agora_cmd(
    *,
    workflow: str,
    species_nwk: Path,
    orthology_or_nhx: str,
    genes_pattern: str,
    work_dir: Path,
    expected_file: Path,
    log_path: Path,
    min_size: float | None = None,
    max_size: float | None = None,
    threads: int = 8,
    force: bool = False,
) -> dict[str, Any]:
    if expected_file.is_file() and not force:
        return {"status": "cached", "expected": str(expected_file), "work_dir": str(work_dir)}
    work_dir.mkdir(parents=True, exist_ok=True)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        "micromamba",
        "run",
        "-n",
        "agora",
        f"agora-{workflow}.py",
        str(species_nwk),
        orthology_or_nhx,
        genes_pattern,
        f"-workingDir={work_dir}",
        f"-nbThreads={threads}",
    ]
    if min_size is not None:
        cmd.append(f"-minSize={min_size}")
    if max_size is not None:
        cmd.append(f"-maxSize={max_size}")
    if force:
        cmd.append("+forceRerun")
    t0 = time.time()
    with log_path.open("w", encoding="utf-8") as fh:
        proc = subprocess.run(cmd, cwd=REPO, stdout=fh, stderr=subprocess.STDOUT)
    secs = round(time.time() - t0, 1)
    status = {
        "status": "ok" if (proc.returncode == 0 and expected_file.is_file()) else "failed",
        "returncode": proc.returncode,
        "seconds": secs,
        "command": cmd,
        "work_dir": str(work_dir),
        "log": str(log_path),
    }
    (work_dir / "run_status.json").write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
    if status["status"] != "ok":
        tail = "\n".join(log_path.read_text(encoding="utf-8", errors="replace").splitlines()[-30:])
        raise RuntimeError(f"AGORA failed ({work_dir}):\n{tail}")
    return status


def export_agora_bundle(
    *,
    work_dir: Path,
    workflow: str,
    species: tuple[str, ...],
    bed_paths: dict[str, Path],
    root_node: str,
    leaf_anchor_node: str,
    branches: list[tuple[str, str, int]],
    out_dir: Path,
    source_meta: dict[str, Any],
    prefix_block_with_node: bool = True,
) -> Path:
    """Export any AGORA ancGenome directory (HOG or NHX gene-tree) into the 4-file common bundle."""
    genome_dir = work_dir / f"ancGenomes/{workflow}-workflow"
    paths = sorted(genome_dir.glob("ancGenome.*.list*"))
    if not paths:
        raise FileNotFoundError(f"no ancGenome files in {genome_dir}")

    bed: dict[tuple[str, str], dict[str, Any]] = {}
    gene_to_sp: dict[str, str] = {}
    for sp in species:
        with bed_paths[sp].open(encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                gid = str(row["gene_id"]).strip()
                bed[(sp, gid)] = {"chr": str(row["chr"]).strip(), "order": int(row["order"])}
                gene_to_sp[gid] = sp

    # Also read ancGenes/all/ancGenes.<nid>.list* if ancGenome rows omit extant members (NHX mode)
    anc_gene_members: dict[str, dict[str, list[str]]] = {}
    anc_genes_dir = work_dir / "ancGenes/all"
    if anc_genes_dir.is_dir():
        for ap in sorted(anc_genes_dir.glob("ancGenes.*.list*")):
            nid = ap.name.split(".")[1]
            amap: dict[str, list[str]] = {}
            with open_text(ap) as fh:
                for line in fh:
                    toks = line.strip().split()
                    if len(toks) >= 2:
                        amap[toks[0]] = toks[1:]
            anc_gene_members[nid] = amap

    species_set = set(species)
    nodes: dict[str, Any] = {}
    leaf_rows: list[dict[str, Any]] = []
    atom_rows: list[dict[str, Any]] = []

    for path in paths:
        nid = path.name.split(".")[1]
        if nid in species_set:
            continue
        cars: dict[str, list[list[str]]] = {}
        seen_in_node: set[str] = set()
        amap = anc_gene_members.get(nid, {})
        with open_text(path) as fh:
            for line in fh:
                fields = line.rstrip("\n").split("\t")
                if len(fields) != 5:
                    continue
                car_id, _, _, strand, names_text = fields
                names = names_text.split()
                raw_bid = str(names[0])
                bid = f"{nid}__{raw_bid}" if prefix_block_with_node else raw_bid
                ori = "+" if strand == "1" else ("-" if strand == "-1" else "unknown")
                if bid in seen_in_node:
                    continue
                seen_in_node.add(bid)
                cars.setdefault(str(car_id), []).append([bid, ori])

                raw_members = names[1:] if len(names) > 1 else amap.get(raw_bid, [])
                genes = []
                for token in raw_members:
                    sp_found: str | None = None
                    gid_found: str | None = None
                    if "." in token:
                        cand_sp, cand_gid = token.split(".", 1)
                        if cand_sp in species_set and (cand_sp, cand_gid) in bed:
                            sp_found, gid_found = cand_sp, cand_gid
                    if sp_found is None and token in gene_to_sp:
                        cand_sp = gene_to_sp[token]
                        if (cand_sp, token) in bed:
                            sp_found, gid_found = cand_sp, token
                    if sp_found is None or gid_found is None:
                        continue
                    genes.append([sp_found, gid_found])
                    if nid == leaf_anchor_node:
                        loc = bed[(sp_found, gid_found)]
                        leaf_rows.append(
                            {
                                "genome": sp_found,
                                "chr_id": loc["chr"],
                                "start_order": loc["order"],
                                "end_order": loc["order"],
                                "block_id": bid,
                                "orientation": "+",
                                "n_columns": 1,
                            }
                        )
                if prefix_block_with_node or nid == leaf_anchor_node:
                    atom_rows.append(
                        {
                            "atom_id": bid,
                            "block_id": bid,
                            "genes": json.dumps(genes, separators=(",", ":")),
                            "orientation": "+",
                            "atom_orientation": "+",
                        }
                    )
        nodes[nid] = {
            "mode": "directed",
            "cars": [
                {"car_id": f"{nid}_{cid}", "blocks": blks}
                for cid, blks in cars.items()
            ],
        }

    out_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(
        out_dir / "leaf_blocks.tsv",
        ["genome", "chr_id", "start_order", "end_order", "block_id", "orientation", "n_columns"],
        leaf_rows,
    )
    write_tsv(
        out_dir / "atoms.tsv",
        ["atom_id", "block_id", "genes", "orientation", "atom_orientation"],
        atom_rows,
    )
    (out_dir / "ancestral_karyotype.json").write_text(
        json.dumps(
            {
                "format_version": "pancake_ancestral_bundle_v1.1",
                "coordinate_system": "gene_order",
                "gene_order_base": 1,
                "interval_convention": "inclusive",
                "root_node": root_node,
                "source": source_meta,
                "nodes": nodes,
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


# ---------------------------------------------------------------------------
# Benchmark panel descriptors
# ---------------------------------------------------------------------------

SPECS: dict[str, dict[str, Any]] = {
    "rosaceae_jung2012": {
        "cache": REPO / "data/_cache/rosaceae_jung2012",
        "bench": BENCH_ROOT / "rosaceae_jung2012",
        "workflow": "plants",
        "prefix_block_with_node": False,
        "panels": {
            "4g": {
                "input_dir": "input4_of",
                "of_results": "orthofinder/results/Results_rosaceae",
                "species": ("Fve", "Ppe", "Mdo", "Vvi"),
                "root_node": "Rosaceae",
                "leaf_anchor_node": "Rosaceae",
                "expected_node": "Rosaceae",
                "branches": [
                    ("Root", "Vvi", 0), ("Root", "Rosaceae", 0), ("Rosaceae", "Fve", 0),
                    ("Rosaceae", "Spiraeoideae", 0), ("Spiraeoideae", "Ppe", 0), ("Spiraeoideae", "Mdo", 1),
                ],
                "reps": (1, 2),
            },
            "3g": {
                "input_dir": "input3_of",
                "of_results": "orthofinder3/results/Results_rosaceae",
                "species": ("Fve", "Ppe", "Vvi"),
                "root_node": "Rosaceae",
                "leaf_anchor_node": "Rosaceae",
                "expected_node": "Rosaceae",
                "branches": [("Root", "Vvi", 0), ("Root", "Rosaceae", 0), ("Rosaceae", "Fve", 0), ("Rosaceae", "Ppe", 0)],
                "reps": (1,),
            },
        },
        "bed_dir": lambda c: c / "beds",
    },
    "grass_murat2010": {
        "cache": EXT_ROOT / "grass_murat2010",
        "bench": BENCH_ROOT / "grass_murat2010",
        "workflow": "plants",
        "prefix_block_with_node": True,
        "panels": {
            "4grass": {
                "input_dir": "input_4grass_of",
                "of_results": "orthofinder_4grass/results/Results_4grass",
                "species": ("Oryza_sativa", "Brachypodium_distachyon", "Sorghum_bicolor", "Zea_mays"),
                "root_node": "AGK12",
                "leaf_anchor_node": "AGK12",
                "expected_node": "AGK12",
                "branches": [
                    ("AGK12", "BOP", 0), ("BOP", "Oryza_sativa", 0), ("BOP", "Brachypodium_distachyon", 0),
                    ("AGK12", "Panicoideae", 0), ("Panicoideae", "Sorghum_bicolor", 0), ("Panicoideae", "Zea_mays", 1),
                ],
                "reps": (1, 2),
            },
            "5poales": {
                "input_dir": "input_5poales_of",
                "of_results": "orthofinder_5poales/results/Results_5poales",
                "species": ("Ananas_comosus", "Oryza_sativa", "Brachypodium_distachyon", "Sorghum_bicolor", "Zea_mays"),
                "root_node": "Poales",
                "leaf_anchor_node": "AGK12",
                "expected_node": "AGK12",
                "branches": [
                    ("Poales", "Ananas_comosus", 0), ("Poales", "AGK12", 1), ("AGK12", "BOP", 0),
                    ("BOP", "Oryza_sativa", 0), ("BOP", "Brachypodium_distachyon", 0),
                    ("AGK12", "Panicoideae", 0), ("Panicoideae", "Sorghum_bicolor", 0), ("Panicoideae", "Zea_mays", 1),
                ],
                "reps": (1,),
            },
            "3grass": {
                "input_dir": "input_3grass_of",
                "of_results": "orthofinder_3grass/results/Results_3grass",
                "species": ("Oryza_sativa", "Brachypodium_distachyon", "Sorghum_bicolor"),
                "root_node": "AGK12",
                "leaf_anchor_node": "AGK12",
                "expected_node": "AGK12",
                "branches": [
                    ("AGK12", "BOP", 0), ("BOP", "Oryza_sativa", 0), ("BOP", "Brachypodium_distachyon", 0),
                    ("AGK12", "Sorghum_bicolor", 0),
                ],
                "reps": (1,),
            },
        },
        "bed_dir": lambda c: c / "beds",
    },
    "sunflower_ostevik2020": {
        "cache": EXT_ROOT / "sunflower_ostevik2020",
        "bench": BENCH_ROOT / "sunflower_ostevik2020",
        "workflow": "plants",
        "prefix_block_with_node": True,
        "panels": {
            "6g": {
                "input_dir": "input_6g_of",
                "of_results": "orthofinder_6g/results/Results_6g",
                "species": ("H_annuus", "H_argophyllus", "H_anomalus", "H_debilis", "Mikania_micrantha", "Lactuca_sativa"),
                "root_node": "Root",
                "leaf_anchor_node": "A_Hel",
                "expected_node": "A_Hel",
                "branches": [
                    ("Root", "Lactuca_sativa", 0), ("Root", "A_Heliantheae", 1),
                    ("A_Heliantheae", "Mikania_micrantha", 0), ("A_Heliantheae", "A_Hel", 0),
                    ("A_Hel", "A_ann_arg", 0), ("A_ann_arg", "H_annuus", 0), ("A_ann_arg", "H_argophyllus", 0),
                    ("A_Hel", "A_pet_clade", 0), ("A_pet_clade", "H_debilis", 0), ("A_pet_clade", "H_anomalus", 0),
                ],
                "reps": (1, 2),
            },
            "5g_no_lactuca": {
                "input_dir": "input_5g_no_lactuca_of",
                "of_results": "orthofinder_5g_no_lactuca/results/Results_5g_no_lactuca",
                "species": ("H_annuus", "H_argophyllus", "H_anomalus", "H_debilis", "Mikania_micrantha"),
                "root_node": "A_Heliantheae",
                "leaf_anchor_node": "A_Hel",
                "expected_node": "A_Hel",
                "branches": [
                    ("A_Heliantheae", "Mikania_micrantha", 0), ("A_Heliantheae", "A_Hel", 0),
                    ("A_Hel", "A_ann_arg", 0), ("A_ann_arg", "H_annuus", 0), ("A_ann_arg", "H_argophyllus", 0),
                    ("A_Hel", "A_pet_clade", 0), ("A_pet_clade", "H_debilis", 0), ("A_pet_clade", "H_anomalus", 0),
                ],
                "reps": (1,),
            },
        },
        "bed_dir": lambda c: c / "beds",
    },
    "legume_ren2019": {
        "cache": REPO / "data/_cache/legume_ren2019",
        "bench": BENCH_ROOT / "legume_ren2019",
        "workflow": "plants",
        "prefix_block_with_node": True,
        "panels": {
            "10g": {
                "input_dir": "input_10g_of",
                "of_results": "orthofinder_10g/blast_subset/OrthoFinder/Results_10g",
                "species": (
                    "Arachis_duranensis", "Arachis_ipaensis", "Cajanus_cajan", "Cicer_arietinum",
                    "Glycine_max", "Lotus_japonicus", "Medicago_truncatula", "Phaseolus_vulgaris",
                    "Prunus_persica", "Vigna_radiata",
                ),
                "root_node": "Root",
                "leaf_anchor_node": "A8",
                "expected_node": "A8",
                "branches": [
                    ("Root", "Prunus_persica", 0), ("Root", "A8", 0), ("A8", "A1", 0),
                    ("A1", "Arachis_duranensis", 0), ("A1", "Arachis_ipaensis", 0),
                    ("A8", "A7", 0), ("A7", "A6", 0), ("A6", "Cajanus_cajan", 0),
                    ("A6", "A5", 0), ("A5", "Glycine_max", 1), ("A5", "A4", 0),
                    ("A4", "Phaseolus_vulgaris", 0), ("A4", "Vigna_radiata", 0),
                    ("A7", "A3", 0), ("A3", "Lotus_japonicus", 0), ("A3", "A2", 0),
                    ("A2", "Medicago_truncatula", 0), ("A2", "Cicer_arietinum", 0),
                ],
                "reps": (1, 2),
            },
            "9g_no_glycine": {
                "input_dir": "input_9g_no_glycine_of",
                "of_results": "orthofinder_9g_no_glycine/blast_subset/OrthoFinder/Results_9g_no_glycine",
                "species": (
                    "Arachis_duranensis", "Arachis_ipaensis", "Cajanus_cajan", "Cicer_arietinum",
                    "Lotus_japonicus", "Medicago_truncatula", "Phaseolus_vulgaris",
                    "Prunus_persica", "Vigna_radiata",
                ),
                "root_node": "Root",
                "leaf_anchor_node": "A8",
                "expected_node": "A8",
                "branches": [
                    ("Root", "Prunus_persica", 0), ("Root", "A8", 0), ("A8", "A1", 0),
                    ("A1", "Arachis_duranensis", 0), ("A1", "Arachis_ipaensis", 0),
                    ("A8", "A7", 0), ("A7", "A6", 0), ("A6", "Cajanus_cajan", 0),
                    ("A6", "A4", 0), ("A4", "Phaseolus_vulgaris", 0), ("A4", "Vigna_radiata", 0),
                    ("A7", "A3", 0), ("A3", "Lotus_japonicus", 0), ("A3", "A2", 0),
                    ("A2", "Medicago_truncatula", 0), ("A2", "Cicer_arietinum", 0),
                ],
                "reps": (1,),
            },
        },
        "bed_dir": lambda c: c / "beds",
    },
    "marsupial_deakin2013": {
        "cache": EXT_ROOT / "marsupial_deakin2013",
        "bench": BENCH_ROOT / "marsupial_deakin2013",
        "workflow": "vertebrates",
        "prefix_block_with_node": True,
        "panels": {
            "10g": {
                "input_dir": "input_10g_of",
                "of_results": "orthofinder_10g/results/Results_10g",
                "species": (
                    "Monodelphis_domestica", "Gracilinanus_agilis", "Dromiciops_gliroides",
                    "Sarcophilus_harrisii", "Sminthopsis_crassicaudata", "Notamacropus_eugenii",
                    "Trichosurus_vulpecula", "Homo_sapiens", "Ornithorhynchus_anatinus", "Gallus_gallus",
                ),
                "root_node": "Amniota",
                "leaf_anchor_node": "Marsupialia",
                "expected_node": "Marsupialia",
                "branches": [
                    ("Amniota", "Gallus_gallus", 0), ("Amniota", "Mammalia", 0),
                    ("Mammalia", "Ornithorhynchus_anatinus", 0), ("Mammalia", "Theria", 0),
                    ("Theria", "Homo_sapiens", 0), ("Theria", "Marsupialia", 0),
                    ("Marsupialia", "Ameridelphia", 0), ("Ameridelphia", "Monodelphis_domestica", 0),
                    ("Ameridelphia", "Gracilinanus_agilis", 0), ("Marsupialia", "Australidelphia", 0),
                    ("Australidelphia", "Dromiciops_gliroides", 0), ("Australidelphia", "Eometatheria", 0),
                    ("Eometatheria", "Dasyuridae", 0), ("Dasyuridae", "Sarcophilus_harrisii", 0),
                    ("Dasyuridae", "Sminthopsis_crassicaudata", 0), ("Eometatheria", "Diprotodontia", 0),
                    ("Diprotodontia", "Notamacropus_eugenii", 0), ("Diprotodontia", "Trichosurus_vulpecula", 0),
                ],
                "reps": (1, 2),
            },
            "paper3": {
                "input_dir": "input_paper3_of",
                "of_results": "orthofinder_paper3/results/Results_paper3",
                "species": (
                    "Monodelphis_domestica", "Sarcophilus_harrisii", "Notamacropus_eugenii",
                    "Homo_sapiens", "Gallus_gallus",
                ),
                "root_node": "Amniota",
                "leaf_anchor_node": "Marsupialia",
                "expected_node": "Marsupialia",
                "branches": [
                    ("Amniota", "Gallus_gallus", 0), ("Amniota", "Theria", 0),
                    ("Theria", "Homo_sapiens", 0), ("Theria", "Marsupialia", 0),
                    ("Marsupialia", "Monodelphis_domestica", 0), ("Marsupialia", "Australidelphia", 0),
                    ("Australidelphia", "Sarcophilus_harrisii", 0), ("Australidelphia", "Notamacropus_eugenii", 0),
                ],
                "reps": (1,),
            },
        },
        "bed_dir": lambda _c: EXT_ROOT / "shared_vertebrates/beds",
    },
}


def run_benchmark_mode(
    bench_name: str,
    mode: str,
    *,
    threads: int = 8,
    force: bool = False,
) -> list[dict[str, Any]]:
    spec = SPECS[bench_name]
    cache: Path = spec["cache"]
    bench: Path = spec["bench"]
    wf: str = spec["workflow"]
    bed_dir: Path = spec["bed_dir"](cache)
    results: list[dict[str, Any]] = []

    for panel_name, pspec in spec["panels"].items():
        input_dir = cache / "agora" / pspec["input_dir"]
        species_nwk = input_dir / "Species.nwk"
        genes_pat = str(input_dir / "genes/genes.%s.list")
        bed_paths = {sp: bed_dir / f"{sp}.bed" for sp in pspec["species"]}

        if mode == "relaxed_plants":
            orth_arg = str(input_dir / "orthologyGroups/orthologyGroups.%s.list")
            min_s, max_s = 0.7, 1.8
            tag_stem = f"of_plants_relaxed_{panel_name}"
        elif mode == "nhx_trees":
            of_res = cache / "agora" / pspec["of_results"]
            nhx_path = cache / "agora" / f"nhx_{panel_name}" / "GeneTreeForest.nhx.bz2"
            if not nhx_path.is_file() or force:
                nhx_meta = build_agora_nhx_forest(of_res, input_dir, nhx_path)
                print(
                    f"[NHX] {bench_name}/{panel_name}: {nhx_meta['n_trees_total']} trees "
                    f"({nhx_meta['n_trees_resolved']} resolved + {nhx_meta['n_trees_small_og']} small OG, "
                    f"{nhx_meta['n_leaves_total']} leaves)",
                    flush=True,
                )
            orth_arg = str(nhx_path)
            min_s, max_s = (0.7, 1.8) if wf == "plants" else (None, None)
            tag_stem = f"of_nhx_{wf}_{panel_name}"
        else:
            raise ValueError(f"unknown mode: {mode}")

        for rep in pspec["reps"]:
            work_dir = cache / "agora" / f"{tag_stem}_rep{rep}"
            expected = work_dir / f"ancGenomes/{wf}-workflow/ancGenome.{pspec['expected_node']}.list.bz2"
            log_path = bench / "logs" / f"agora_{tag_stem}_rep{rep}.log"
            st = run_agora_cmd(
                workflow=wf,
                species_nwk=species_nwk,
                orthology_or_nhx=orth_arg,
                genes_pattern=genes_pat,
                work_dir=work_dir,
                expected_file=expected,
                log_path=log_path,
                min_size=min_s,
                max_size=max_s,
                threads=threads,
                force=force,
            )
            rep_suffix = "" if rep == 1 else f"_rep{rep}"
            export_dir = bench / f"results/scored/agora_{tag_stem}{rep_suffix}/standard_export"
            export_agora_bundle(
                work_dir=work_dir,
                workflow=wf,
                species=pspec["species"],
                bed_paths=bed_paths,
                root_node=pspec["root_node"],
                leaf_anchor_node=pspec["leaf_anchor_node"],
                branches=pspec["branches"],
                out_dir=export_dir,
                source_meta={
                    "tool": "AGORA",
                    "version": "3.1",
                    "workflow": wf,
                    "mode": mode,
                    "min_size": min_s,
                    "max_size": max_s,
                    "panel": panel_name,
                    "replicate": rep,
                    "work_dir": str(work_dir),
                },
                prefix_block_with_node=bool(spec["prefix_block_with_node"]),
            )
            rec = {
                "benchmark": bench_name,
                "mode": mode,
                "panel": panel_name,
                "replicate": rep,
                "status": st["status"],
                "seconds": st.get("seconds", 0.0),
                "export_dir": Path(os.path.relpath(export_dir, BENCH_ROOT)).as_posix(),
            }
            print(f"[DONE] {bench_name} {mode} {panel_name} rep{rep} -> {export_dir} ({st.get('seconds', 0.0)}s)", flush=True)
            results.append(rec)
    return results


def main(argv: list[str] | None = None) -> int:
    global EXT_ROOT
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--only", nargs="*", default=None, help="subset of tasks: relaxed_plants nhx_trees")
    parser.add_argument("--data-root", type=Path, default=None, help="External benchmark data root (overrides PANCAKE_DATA_ROOT).")
    args = parser.parse_args(argv)
    if args.data_root is not None:
        EXT_ROOT = args.data_root.expanduser()
        os.environ["PANCAKE_DATA_ROOT"] = str(EXT_ROOT)
    if not EXT_ROOT.is_dir():
        raise SystemExit(
            f"Missing external benchmark data root: {EXT_ROOT}. "
            "Pass --data-root or set PANCAKE_DATA_ROOT (or PANCAKE_EXTERNAL_ROOT) to your local pancake_benchmarks directory."
        )

    modes = set(args.only or ("relaxed_plants", "nhx_trees"))
    all_res: list[dict[str, Any]] = []
    if "relaxed_plants" in modes:
        for b in ("rosaceae_jung2012", "grass_murat2010", "sunflower_ostevik2020", "legume_ren2019"):
            all_res.extend(run_benchmark_mode(b, "relaxed_plants", threads=args.threads, force=args.force))
    if "nhx_trees" in modes:
        for b in ("rosaceae_jung2012", "grass_murat2010", "marsupial_deakin2013"):
            all_res.extend(run_benchmark_mode(b, "nhx_trees", threads=args.threads, force=args.force))

    out_summary = BENCH_ROOT / "results" / "agora_fair_runs.json"
    out_summary.parent.mkdir(parents=True, exist_ok=True)
    out_summary.write_text(json.dumps(all_res, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_summary} ({len(all_res)} runs)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
