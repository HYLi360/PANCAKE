#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Convert independent OrthoFinder HOGs into AGORA hierarchical orthology groups."""

from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1]
REPO = BENCH.parents[2]
CACHE = REPO / "data/_cache/rosaceae_jung2012"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", type=int, choices=(3, 4), default=4)
    args = parser.parse_args(argv)
    species = ("Fve", "Ppe", "Mdo", "Vvi") if args.panel == 4 else ("Fve", "Ppe", "Vvi")
    of_dir = CACHE / "agora" / ("orthofinder" if args.panel == 4 else "orthofinder3")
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
        with root_path.open(encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                row["HOG"] = f"N0.{row['Orthogroup']}"
                rows.append(row)
        for node_path in sorted(hog_path.glob("N*.tsv")):
            with node_path.open(encoding="utf-8", newline="") as fh:
                rows.extend(csv.DictReader(fh, delimiter="\t"))
    if not rows or "HOG" not in rows[0]:
        raise ValueError(f"unexpected HOG table: {hog_path}")

    leaves_by_node: dict[str, set[str]] = defaultdict(set)
    for row in rows:
        node = str(row["HOG"]).split(".", 1)[0]
        for sp in species:
            if str(row.get(sp) or "").strip():
                leaves_by_node[node].add(sp)
    expected = {
        "Root": set(species),
        "Rosaceae": {"Fve", "Ppe", "Mdo"} if args.panel == 4 else {"Fve", "Ppe"},
    }
    if args.panel == 4:
        expected["Spiraeoideae"] = {"Ppe", "Mdo"}
    node_map = {}
    for anc, expected_leaves in expected.items():
        matches = sorted(node for node, leaves in leaves_by_node.items() if leaves == expected_leaves)
        if len(matches) != 1:
            raise ValueError(f"cannot uniquely map {anc}: candidates={matches}, leaves={leaves_by_node}")
        node_map[anc] = matches[0]

    out = CACHE / "agora" / f"input{args.panel}_of"
    (out / "genes").mkdir(parents=True, exist_ok=True)
    (out / "orthologyGroups").mkdir(parents=True, exist_ok=True)
    tree_name = "tree.nwk" if args.panel == 4 else "tree_3genome.nwk"
    (out / "Species.nwk").write_text(
        (BENCH / "inputs" / tree_name).read_text(encoding="utf-8"), encoding="utf-8"
    )
    for sp in species:
        with (CACHE / "beds" / f"{sp}.bed").open(encoding="utf-8", newline="") as src, (
            out / "genes" / f"genes.{sp}.list"
        ).open("w", encoding="utf-8", newline="") as dst:
            reader = csv.DictReader(src, delimiter="\t")
            writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
            for row in reader:
                writer.writerow(
                    [
                        str(row["chr"]),
                        int(row["start"]),
                        int(row["end"]),
                        1 if row["strand"] == "+" else -1,
                        str(row["gene_id"]),
                    ]
                )

    group_counts = {}
    gene_counts = {}
    for anc, node in node_map.items():
        groups = []
        seen = set()
        for row in rows:
            if str(row["HOG"]).split(".", 1)[0] != node:
                continue
            genes = []
            for sp in species:
                value = str(row.get(sp) or "").strip()
                if value:
                    genes.extend(g.strip() for g in value.split(",") if g.strip())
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
        "method": "OrthoFinder 3.1.5 MSA/FastTree hierarchical orthogroups",
        "orthology_independent_of_rbh_reference": True,
        "hog_path": str(hog_path),
        "node_map": node_map,
        "node_leaf_sets": {node: sorted(leaves) for node, leaves in sorted(leaves_by_node.items())},
        "group_counts": group_counts,
        "gene_counts": gene_counts,
        "reads_pancake_outputs": False,
    }
    (out / "input_manifest.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(metadata, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
