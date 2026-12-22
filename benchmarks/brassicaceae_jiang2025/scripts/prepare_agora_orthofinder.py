#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Convert independent OrthoFinder 3.1.5 HOGs into AGORA hierarchical orthology
groups for brassicaceae_jiang2025 (expanded34 or expanded26)."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import defaultdict

csv.field_size_limit(sys.maxsize)
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1]
REPO = BENCH.parents[2]
CACHE = REPO / "data/_cache/brassicaceae_jiang2025"

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.sim.tree import TreeNode  # noqa: E402

PANEL_CONFIG = {
    "expanded34": {
        "tree": "tree_expanded34_nuclear.nwk",
        "beds_dedup": CACHE / "expanded34/beds_dedup",
    },
    "expanded26": {
        "tree": "tree_expanded26_nuclear.nwk",
        "beds_dedup": CACHE / "expanded26/beds_dedup",
    },
}


def _to_newick(node: TreeNode) -> str:
    if node.is_leaf():
        return node.name
    return "(" + ",".join(_to_newick(ch) for ch in node.children) + ")" + (node.name or "")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", choices=("expanded34", "expanded26"), default="expanded34")
    args = parser.parse_args(argv)

    cfg = PANEL_CONFIG[args.panel]
    raw_tree = (BENCH / "inputs" / cfg["tree"]).read_text(encoding="utf-8").strip()
    tree_root = TreeNode.from_newick(raw_tree).ensure_node_names()
    named_tree_text = _to_newick(tree_root) + ";"
    species = tuple(sorted(lf.name for lf in tree_root.iter_leaves()))
    expected: dict[str, set[str]] = {
        node.name: {lf.name for lf in node.iter_leaves()}
        for node in tree_root.traverse("preorder")
        if not node.is_leaf()
    }

    of_dir = CACHE / "agora" / f"orthofinder_{args.panel}"
    legacy_paths = sorted(of_dir.glob("**/Phylogenetic_Hierarchical_Orthogroups.tsv"))
    directory_paths = [
        path
        for path in sorted(of_dir.glob("**/Phylogenetic_Hierarchical_Orthogroups"))
        if path.is_dir() and list(path.glob("N*.tsv"))
    ]
    if not legacy_paths and not directory_paths:
        raise SystemExit(f"no OrthoFinder HOG output below {of_dir}")

    rows = []
    if legacy_paths:
        hog_path = legacy_paths[-1]
        with hog_path.open(encoding="utf-8", newline="") as fh:
            rows.extend(csv.DictReader(fh, delimiter="\t"))
    else:
        hog_path = directory_paths[-1]
        root_path = hog_path.parent / "Orthogroups/Orthogroups.tsv"
        if not root_path.is_file():
            raise SystemExit(f"missing root orthogroups: {root_path}")
        if not (hog_path / "N0.tsv").is_file():
            with root_path.open(encoding="utf-8", newline="") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    row["HOG"] = f"N0.{row['Orthogroup']}"
                    rows.append(row)
        for node_path in sorted(hog_path.glob("N*.tsv")):
            with node_path.open(encoding="utf-8", newline="") as fh:
                rows.extend(csv.DictReader(fh, delimiter="\t"))

    leaves_by_node: dict[str, set[str]] = defaultdict(set)
    for row in rows:
        node = str(row["HOG"]).split(".", 1)[0]
        for sp in species:
            if str(row.get(sp) or "").strip():
                leaves_by_node[node].add(sp)

    node_map: dict[str, str] = {}
    for anc, expected_leaves in expected.items():
        matches = sorted(
            node for node, leaves in leaves_by_node.items() if leaves == expected_leaves
        )
        if len(matches) != 1:
            raise ValueError(
                f"cannot uniquely map {anc}: candidates={matches}, leaves={dict(leaves_by_node)}"
            )
        node_map[anc] = matches[0]

    out = CACHE / "agora" / f"input_{args.panel}_of"
    (out / "genes").mkdir(parents=True, exist_ok=True)
    (out / "orthologyGroups").mkdir(parents=True, exist_ok=True)
    (out / "Species.nwk").write_text(named_tree_text + "\n", encoding="utf-8")

    for sp in species:
        bed_path = cfg["beds_dedup"] / f"{sp}.bed"
        with bed_path.open(encoding="utf-8", newline="") as src, (
            out / "genes" / f"genes.{sp}.list"
        ).open("w", encoding="utf-8", newline="") as dst:
            reader = csv.DictReader(src, delimiter="\t")
            writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
            for row in reader:
                writer.writerow(
                    [
                        str(row["chr"]).strip(),
                        int(row["start"]),
                        int(row["end"]),
                        1 if str(row["strand"]).strip() == "+" else -1,
                        str(row["gene_id"]).strip(),
                    ]
                )

    group_counts: dict[str, int] = {}
    gene_counts: dict[str, int] = {}
    for anc, node in node_map.items():
        groups = []
        seen: set[str] = set()
        for row in rows:
            if str(row["HOG"]).split(".", 1)[0] != node:
                continue
            genes = []
            for sp in species:
                val = str(row.get(sp) or "").strip()
                if val:
                    genes.extend(g.strip() for g in val.split(",") if g.strip())
            if not genes:
                continue
            duplicated = seen.intersection(genes)
            if duplicated:
                raise ValueError(f"genes occur in multiple {anc} HOGs: {sorted(duplicated)[:5]}")
            seen.update(genes)
            groups.append(genes)
        with (out / "orthologyGroups" / f"orthologyGroups.{anc}.list").open(
            "w", encoding="utf-8"
        ) as fh:
            for group in groups:
                fh.write(" ".join(group) + "\n")
        group_counts[anc] = len(groups)
        gene_counts[anc] = len(seen)

    metadata = {
        "panel": args.panel,
        "method": "OrthoFinder 3.1.5 FAMSA/FastTree hierarchical orthogroups",
        "orthology_independent_of_jiang2025": True,
        "hog_path": str(hog_path),
        "node_map": node_map,
        "group_counts": group_counts,
        "gene_counts": gene_counts,
        "reads_pancake_outputs": False,
    }
    (out / "input_manifest.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(metadata, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
