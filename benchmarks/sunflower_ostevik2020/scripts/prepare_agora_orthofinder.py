#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Convert independent OrthoFinder 3.1.5 HOGs into AGORA hierarchical orthology
groups for sunflower_ostevik2020 (6g or 5g_no_lactuca)."""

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
CACHE = Path(os.environ.get("SUNFLOWER_CACHE", str(_resolve_data_root() / "sunflower_ostevik2020"))).expanduser()

PANEL_SPECIES = {
    "6g": (
        "H_annuus",
        "H_argophyllus",
        "H_anomalus",
        "H_debilis",
        "Mikania_micrantha",
        "Lactuca_sativa",
    ),
    "5g_no_lactuca": (
        "H_annuus",
        "H_argophyllus",
        "H_anomalus",
        "H_debilis",
        "Mikania_micrantha",
    ),
}

PANEL_TREES = {
    "6g": "tree_assemblies.nwk",
    "5g_no_lactuca": "tree_5g_no_lactuca.nwk",
}

PANEL_EXPECTED_NODES = {
    "6g": {
        "Root": set(PANEL_SPECIES["6g"]),
        "A_Heliantheae": set(PANEL_SPECIES["6g"]) - {"Lactuca_sativa"},
        "A_Hel": {"H_annuus", "H_argophyllus", "H_anomalus", "H_debilis"},
        "A_ann_arg": {"H_annuus", "H_argophyllus"},
        "A_pet_clade": {"H_anomalus", "H_debilis"},
    },
    "5g_no_lactuca": {
        "A_Heliantheae": set(PANEL_SPECIES["5g_no_lactuca"]),
        "A_Hel": {"H_annuus", "H_argophyllus", "H_anomalus", "H_debilis"},
        "A_ann_arg": {"H_annuus", "H_argophyllus"},
        "A_pet_clade": {"H_anomalus", "H_debilis"},
    },
}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", choices=("6g", "5g_no_lactuca"), default="6g")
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
        with (CACHE / "beds" / f"{sp}.bed").open(encoding="utf-8", newline="") as src, (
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
