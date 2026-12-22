#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Convert native AGORA ancGenome files to the common evaluation bundle."""

from __future__ import annotations

import argparse
import bz2
import csv
import gzip
import hashlib
import json
from pathlib import Path
from typing import TextIO

BENCH = Path(__file__).resolve().parents[1]
REPO = BENCH.parents[2]
CACHE = REPO / "data/_cache/rosaceae_jung2012"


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
    parser.add_argument("--workflow", choices=("basic", "plants"), default="basic")
    parser.add_argument("--orthology", choices=("rbh", "orthofinder"), default="rbh")
    parser.add_argument("--panel", type=int, choices=(3, 4), default=4)
    parser.add_argument("--replicate", type=int, default=1)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args(argv)

    prefix = "of_" if args.orthology == "orthofinder" else ""
    work_dir = CACHE / "agora" / f"{prefix}{args.workflow}_{args.panel}g_rep{args.replicate}"
    genome_dir = work_dir / f"ancGenomes/{args.workflow}-workflow"
    paths = sorted(genome_dir.glob("ancGenome.*.list*"))
    if not paths:
        raise SystemExit(f"no AGORA ancGenome files in {genome_dir}")

    bed = {}
    species = ("Fve", "Ppe", "Mdo", "Vvi") if args.panel == 4 else ("Fve", "Ppe", "Vvi")
    for sp in species:
        with (CACHE / "beds" / f"{sp}.bed").open(encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                bed[(sp, str(row["gene_id"]))] = {
                    "chr": str(row["chr"]),
                    "order": int(row["order"]),
                }

    nodes = {}
    leaf_rows = []
    atom_rows = []
    seen_placements = set()
    for path in paths:
        parts = path.name.split(".")
        nid = parts[1]
        if nid in species:
            continue
        cars: dict[str, list[list[str]]] = {}
        with open_text(path) as fh:
            for line in fh:
                fields = line.rstrip("\n").split("\t")
                if len(fields) != 5:
                    raise ValueError(f"unexpected AGORA row in {path}: {line!r}")
                car_id, _, _, strand, names_text = fields
                names = names_text.split()
                bid = str(names[0])
                ori = "+" if strand == "1" else ("-" if strand == "-1" else "unknown")
                cars.setdefault(str(car_id), []).append([bid, ori])
                if nid != "Rosaceae":
                    continue
                if bid in seen_placements:
                    raise ValueError(f"duplicate ancestral gene placement: {bid}")
                seen_placements.add(bid)
                genes = []
                for name in names[1:]:
                    sp, gid = name.split(".", 1)
                    if sp not in species:
                        continue
                    genes.append([sp, gid])
                    location = bed.get((sp, gid))
                    if location is None:
                        raise ValueError(f"AGORA gene absent from common BED: {sp}.{gid}")
                    leaf_rows.append(
                        {
                            "genome": sp,
                            "chr_id": location["chr"],
                            "start_order": location["order"],
                            "end_order": location["order"],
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
                    }
                )
        nodes[nid] = {
            "mode": "directed",
            "cars": [
                {"car_id": f"{nid}_{car_id}", "blocks": blocks}
                for car_id, blocks in cars.items()
            ],
        }
    if "Rosaceae" not in nodes:
        raise SystemExit("AGORA output lacks the Rosaceae target")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(
        args.out_dir / "leaf_blocks.tsv",
        ["genome", "chr_id", "start_order", "end_order", "block_id", "orientation", "n_columns"],
        leaf_rows,
    )
    write_tsv(
        args.out_dir / "atoms.tsv",
        ["atom_id", "block_id", "genes", "orientation"],
        atom_rows,
    )
    (args.out_dir / "ancestral_karyotype.json").write_text(
        json.dumps(
            {
                "format_version": "pancake_ancestral_bundle_v1.1",
                "coordinate_system": "gene_order",
                "gene_order_base": 1,
                "interval_convention": "inclusive",
                "root_node": "Rosaceae",
                "source": {
                    "tool": "AGORA",
                    "version": "3.1",
                    "workflow": args.workflow,
                    "orthology": args.orthology,
                    "work_dir": str(work_dir),
                },
                "nodes": nodes,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    branches = (
        [
            ("Root", "Rosaceae", 0),
            ("Root", "Vvi", 0),
            ("Rosaceae", "Fve", 0),
            ("Rosaceae", "Spiraeoideae", 0),
            ("Spiraeoideae", "Ppe", 0),
            ("Spiraeoideae", "Mdo", 1),
        ]
        if args.panel == 4
        else [
            ("Root", "Rosaceae", 0),
            ("Root", "Vvi", 0),
            ("Rosaceae", "Fve", 0),
            ("Rosaceae", "Ppe", 0),
        ]
    )
    write_tsv(
        args.out_dir / "branch_wgd.tsv",
        ["branch", "has_wgd", "detail"],
        [
            {
                "branch": f"{parent}->{child}",
                "has_wgd": has_wgd,
                "detail": "protocol input ploidy.tsv; AGORA does not call WGD events" if has_wgd else "protocol input",
            }
            for parent, child, has_wgd in branches
        ],
    )
    summary = {
        "tool": "AGORA",
        "version": "3.1",
        "workflow": args.workflow,
        "orthology": args.orthology,
        "panel": args.panel,
        "replicate": args.replicate,
        "root_n_car": len(nodes["Rosaceae"]["cars"]),
        "root_n_ancestral_genes": len(atom_rows),
        "n_leaf_gene_placements": len(leaf_rows),
        "wgd_branch_source": "protocol_input",
    }
    (args.out_dir / "export_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    input_name = f"input{args.panel}_of" if args.orthology == "orthofinder" else f"input{args.panel}"
    input_dir = CACHE / "agora" / input_name
    input_files = [input_dir / "Species.nwk"]
    input_files.extend(sorted((input_dir / "genes").glob("*.list")))
    input_files.extend(sorted((input_dir / "orthologyGroups").glob("*.list")))
    input_hashes = {
        str(path.relative_to(input_dir)): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in input_files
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
        "orthology": args.orthology,
        "orthology_version": "OrthoFinder 3.1.5" if args.orthology == "orthofinder" else "raw DIAMOND RBH adapter",
        "panel": args.panel,
        "replicate": args.replicate,
        "seed": None,
        "input_dir": str(input_dir),
        "input_sha256": input_hashes,
        "native_run": native_status,
        "wgd_branch_source": "protocol_input_ploidy.tsv",
    }
    (args.out_dir / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
