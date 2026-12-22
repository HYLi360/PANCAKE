#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Convert native AGORA ancGenome files across all marsupial/amniote internal
nodes into the standard 4-file common evaluation bundle."""

from __future__ import annotations

import argparse
import bz2
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
from typing import TextIO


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

PANEL_BRANCHES = {
    "10g": [
        ("Amniota", "Gallus_gallus", 0),
        ("Amniota", "Mammalia", 0),
        ("Mammalia", "Ornithorhynchus_anatinus", 0),
        ("Mammalia", "Theria", 0),
        ("Theria", "Homo_sapiens", 0),
        ("Theria", "Marsupialia", 0),
        ("Marsupialia", "Ameridelphia", 0),
        ("Ameridelphia", "Monodelphis_domestica", 0),
        ("Ameridelphia", "Gracilinanus_agilis", 0),
        ("Marsupialia", "Australidelphia", 0),
        ("Australidelphia", "Dromiciops_gliroides", 0),
        ("Australidelphia", "Eometatheria", 0),
        ("Eometatheria", "Dasyuridae", 0),
        ("Dasyuridae", "Sarcophilus_harrisii", 0),
        ("Dasyuridae", "Sminthopsis_crassicaudata", 0),
        ("Eometatheria", "Diprotodontia", 0),
        ("Diprotodontia", "Notamacropus_eugenii", 0),
        ("Diprotodontia", "Trichosurus_vulpecula", 0),
    ],
    "paper3": [
        ("Amniota", "Gallus_gallus", 0),
        ("Amniota", "Theria", 0),
        ("Theria", "Homo_sapiens", 0),
        ("Theria", "Marsupialia", 0),
        ("Marsupialia", "Monodelphis_domestica", 0),
        ("Marsupialia", "Australidelphia", 0),
        ("Australidelphia", "Sarcophilus_harrisii", 0),
        ("Australidelphia", "Notamacropus_eugenii", 0),
    ],
}


def open_text(path: Path) -> TextIO:
    if path.suffix == ".bz2":
        return bz2.open(path, "rt", encoding="utf-8")
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open(encoding="utf-8")


def write_tsv(path: Path, fields: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workflow", choices=("basic", "vertebrates", "plants"), default="vertebrates")
    parser.add_argument("--panel", choices=("10g", "paper3"), default="10g")
    parser.add_argument("--replicate", type=int, default=1)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args(argv)

    work_dir = CACHE / "agora" / f"of_{args.workflow}_{args.panel}_rep{args.replicate}"
    genome_dir = work_dir / f"ancGenomes/{args.workflow}-workflow"
    paths = sorted(genome_dir.glob("ancGenome.*.list*"))
    if not paths:
        raise SystemExit(f"no AGORA ancGenome files in {genome_dir}")

    species = PANEL_SPECIES[args.panel]
    bed: dict[tuple[str, str], dict[str, object]] = {}
    for sp in species:
        with (SHARED / "beds" / f"{sp}.bed").open(encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                bed[(sp, str(row["gene_id"]).strip())] = {
                    "chr": str(row["chr"]).strip(),
                    "order": int(row["order"]),
                }

    nodes = {}
    leaf_rows = []
    atom_rows = []
    for path in paths:
        parts = path.name.split(".")
        nid = parts[1]
        if nid in species:
            continue
        cars: dict[str, list[list[str]]] = {}
        seen_in_node: set[str] = set()
        with open_text(path) as fh:
            for line in fh:
                fields = line.rstrip("\n").split("\t")
                if len(fields) != 5:
                    raise ValueError(f"unexpected AGORA row in {path}: {line!r}")
                car_id, _, _, strand, names_text = fields
                names = names_text.split()
                bid = f"{nid}__{names[0]}"
                ori = "+" if strand == "1" else ("-" if strand == "-1" else "unknown")
                if bid in seen_in_node:
                    raise ValueError(f"duplicate ancestral gene placement in {nid}: {bid}")
                seen_in_node.add(bid)
                cars.setdefault(str(car_id), []).append([bid, ori])

                genes = []
                for name in names[1:]:
                    if "." not in name:
                        continue
                    sp, gid = name.split(".", 1)
                    if sp not in species:
                        continue
                    genes.append([sp, gid])
                    if nid == "Marsupialia":
                        loc = bed.get((sp, gid))
                        if loc is None:
                            raise ValueError(f"AGORA gene absent from common BED: {sp}.{gid}")
                        leaf_rows.append(
                            {
                                "genome": sp,
                                "chr_id": loc["chr"],
                                "start_order": loc["order"],
                                "end_order": loc["order"],
                                "block_id": bid,
                                "orientation": "+",
                                "n_columns": 1,
                            }
                        )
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
                {"car_id": f"{nid}_{car_id}", "blocks": blocks}
                for car_id, blocks in cars.items()
            ],
        }

    if "Marsupialia" not in nodes:
        raise SystemExit("AGORA output lacks Marsupialia target")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(
        args.out_dir / "leaf_blocks.tsv",
        ["genome", "chr_id", "start_order", "end_order", "block_id", "orientation", "n_columns"],
        leaf_rows,
    )
    write_tsv(
        args.out_dir / "atoms.tsv",
        ["atom_id", "block_id", "genes", "orientation", "atom_orientation"],
        atom_rows,
    )
    (args.out_dir / "ancestral_karyotype.json").write_text(
        json.dumps(
            {
                "format_version": "pancake_ancestral_bundle_v1.1",
                "coordinate_system": "gene_order",
                "gene_order_base": 1,
                "interval_convention": "inclusive",
                "root_node": "Marsupialia",
                "source": {
                    "tool": "AGORA",
                    "version": "3.1",
                    "workflow": args.workflow,
                    "orthology": "orthofinder",
                    "panel": args.panel,
                    "work_dir": str(work_dir),
                },
                "nodes": nodes,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    write_tsv(
        args.out_dir / "branch_wgd.tsv",
        ["branch", "has_wgd", "detail"],
        [
            {"branch": f"{parent}->{child}", "has_wgd": has_wgd, "detail": "protocol input (no WGD)"}
            for parent, child, has_wgd in PANEL_BRANCHES[args.panel]
        ],
    )
    summary = {
        "tool": "AGORA",
        "version": "3.1",
        "workflow": args.workflow,
        "orthology": "orthofinder",
        "panel": args.panel,
        "replicate": args.replicate,
        "node_n_car": {nid: len(payload["cars"]) for nid, payload in sorted(nodes.items())},
        "total_ancestral_genes_all_nodes": len(atom_rows),
        "n_marsupialia_leaf_placements": len(leaf_rows),
    }
    (args.out_dir / "export_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    input_dir = CACHE / "agora" / f"input_{args.panel}_of"
    input_files = [input_dir / "Species.nwk"]
    input_files.extend(sorted((input_dir / "genes").glob("*.list")))
    input_files.extend(sorted((input_dir / "orthologyGroups").glob("*.list")))
    input_hashes = {
        str(p.relative_to(input_dir)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in input_files
    }
    native_status_path = work_dir / "run_status.json"
    native_status = (
        json.loads(native_status_path.read_text(encoding="utf-8"))
        if native_status_path.is_file()
        else {"status": "unknown"}
    )
    manifest = {
        "tool": "AGORA",
        "version": "3.1",
        "workflow": args.workflow,
        "orthology": "orthofinder",
        "orthology_version": "OrthoFinder 3.1.5",
        "panel": args.panel,
        "replicate": args.replicate,
        "seed": None,
        "input_dir": str(input_dir),
        "input_sha256": input_hashes,
        "native_run": native_status,
    }
    (args.out_dir / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
