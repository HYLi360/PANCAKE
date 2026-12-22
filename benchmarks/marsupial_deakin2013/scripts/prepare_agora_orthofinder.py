#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Convert independent OrthoFinder 3.1.5 HOGs into AGORA hierarchical orthology
groups for marsupial_deakin2013 (10g or paper3)."""

from __future__ import annotations

import argparse
import csv
import json
import os
from collections import defaultdict
from pathlib import Path


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

BENCH = Path(__file__).resolve().parents[1]
SHARED = Path(os.environ.get("SHARED_VERTEBRATES", str(_resolve_data_root() / "shared_vertebrates"))).expanduser()
CACHE = Path(os.environ.get("MARSUPIAL_CACHE", str(_resolve_data_root() / "marsupial_deakin2013"))).expanduser()

PANEL_SPECIES = {
    "10g": (
        "Monodelphis_domestica",
        "Gracilinanus_agilis",
        "Dromiciops_gliroides",
        "Sarcophilus_harrisii",
        "Sminthopsis_crassicaudata",
        "Notamacropus_eugenii",
        "Trichosurus_vulpecula",
        "Homo_sapiens",
        "Ornithorhynchus_anatinus",
        "Gallus_gallus",
    ),
    "paper3": (
        "Monodelphis_domestica",
        "Sarcophilus_harrisii",
        "Notamacropus_eugenii",
        "Homo_sapiens",
        "Gallus_gallus",
    ),
}

PANEL_TREES = {
    "10g": "tree.nwk",
    "paper3": "tree_paper3.nwk",
}

PANEL_EXPECTED_NODES = {
    "10g": {
        "Amniota": set(PANEL_SPECIES["10g"]),
        "Mammalia": set(PANEL_SPECIES["10g"]) - {"Gallus_gallus"},
        "Theria": set(PANEL_SPECIES["10g"]) - {"Gallus_gallus", "Ornithorhynchus_anatinus"},
        "Marsupialia": {
            "Monodelphis_domestica",
            "Gracilinanus_agilis",
            "Dromiciops_gliroides",
            "Sarcophilus_harrisii",
            "Sminthopsis_crassicaudata",
            "Notamacropus_eugenii",
            "Trichosurus_vulpecula",
        },
        "Ameridelphia": {"Monodelphis_domestica", "Gracilinanus_agilis"},
        "Australidelphia": {
            "Dromiciops_gliroides",
            "Sarcophilus_harrisii",
            "Sminthopsis_crassicaudata",
            "Notamacropus_eugenii",
            "Trichosurus_vulpecula",
        },
        "Eometatheria": {
            "Sarcophilus_harrisii",
            "Sminthopsis_crassicaudata",
            "Notamacropus_eugenii",
            "Trichosurus_vulpecula",
        },
        "Dasyuridae": {"Sarcophilus_harrisii", "Sminthopsis_crassicaudata"},
        "Diprotodontia": {"Notamacropus_eugenii", "Trichosurus_vulpecula"},
    },
    "paper3": {
        "Amniota": set(PANEL_SPECIES["paper3"]),
        "Theria": set(PANEL_SPECIES["paper3"]) - {"Gallus_gallus"},
        "Marsupialia": {"Monodelphis_domestica", "Sarcophilus_harrisii", "Notamacropus_eugenii"},
        "Australidelphia": {"Sarcophilus_harrisii", "Notamacropus_eugenii"},
    },
}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", choices=("10g", "paper3"), default="10g")
    args = parser.parse_args(argv)

    species = PANEL_SPECIES[args.panel]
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

    expected = PANEL_EXPECTED_NODES[args.panel]
    node_map = {}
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
    (out / "Species.nwk").write_text(
        (BENCH / "inputs" / PANEL_TREES[args.panel]).read_text(encoding="utf-8"),
        encoding="utf-8",
    )

    for sp in species:
        with (SHARED / "beds" / f"{sp}.bed").open(encoding="utf-8", newline="") as src, (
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

    group_counts = {}
    gene_counts = {}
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
    print(json.dumps(metadata, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
