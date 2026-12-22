#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Run OrthoFinder on the exact Rosaceae BED gene set for independent AGORA HOG input."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import subprocess
import time
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1]
REPO = BENCH.parents[2]
CACHE = REPO / "data/_cache/rosaceae_jung2012"
OUT = CACHE / "agora/orthofinder"


def find_hog_sources(out_dir: Path) -> list[Path]:
    legacy = sorted(out_dir.glob("**/Phylogenetic_Hierarchical_Orthogroups.tsv"))
    if legacy:
        return legacy
    sources = []
    for directory in sorted(out_dir.glob("**/Phylogenetic_Hierarchical_Orthogroups")):
        if not directory.is_dir() or not list(directory.glob("N*.tsv")):
            continue
        if (directory.parent / "Orthogroups/Orthogroups.tsv").is_file():
            sources.append(directory)
    return sources


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", type=int, choices=(3, 4), default=4)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--analysis-threads", type=int, default=2)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)

    out_dir = OUT if args.panel == 4 else CACHE / "agora/orthofinder3"
    species = ("Fve", "Ppe", "Mdo", "Vvi") if args.panel == 4 else ("Fve", "Ppe", "Vvi")
    existing = find_hog_sources(out_dir)
    if existing and not args.force:
        status_path = out_dir / "run_status.json"
        if status_path.is_file():
            status = json.loads(status_path.read_text(encoding="utf-8"))
            status["returncode"] = 0
            status["hog_path"] = str(existing[-1])
            status_path.write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
        print(f"cached {existing[-1]}")
        return 0
    panel = {}
    with (BENCH / "inputs/panel_genomes.tsv").open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            panel[str(row["label"])] = row
    proteomes = out_dir / "proteomes"
    proteomes.mkdir(parents=True, exist_ok=True)
    sequence_counts = {}
    seen_globally = set()
    for sp in species:
        with (CACHE / "beds" / f"{sp}.bed").open(encoding="utf-8", newline="") as fh:
            wanted = {str(row["gene_id"]) for row in csv.DictReader(fh, delimiter="\t")}
        overlap = wanted & seen_globally
        if overlap:
            raise ValueError(f"cross-species protein identifiers are not unique: {sorted(overlap)[:5]}")
        seen_globally |= wanted
        found = set()
        count = 0
        source = REPO / panel[sp]["protein"]
        with gzip.open(source, "rt", encoding="utf-8") as src, (proteomes / f"{sp}.fasta").open(
            "w", encoding="utf-8"
        ) as dst:
            keep = False
            for line in src:
                if line.startswith(">"):
                    gid = line[1:].split()[0]
                    keep = gid in wanted
                    if keep:
                        found.add(gid)
                        count += 1
                if keep:
                    dst.write(line)
        missing = wanted - found
        if missing:
            raise ValueError(f"{sp}: {len(missing)} BED genes lack protein records: {sorted(missing)[:5]}")
        sequence_counts[sp] = count
    species_tree = out_dir / "Species.nwk"
    tree_name = "tree.nwk" if args.panel == 4 else "tree_3genome.nwk"
    species_tree.write_text((BENCH / "inputs" / tree_name).read_text(encoding="utf-8"), encoding="utf-8")
    logs = BENCH / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    log = logs / f"orthofinder_rosaceae_{args.panel}g.log"
    command = [
        "micromamba",
        "run",
        "-n",
        "orthofinder",
        "orthofinder",
        "-f",
        str(proteomes),
        "-s",
        str(species_tree),
        "-o",
        str(out_dir / "results"),
        "-n",
        "rosaceae",
        "-t",
        str(args.threads),
        "-a",
        str(args.analysis_threads),
        "-M",
        "msa",
        "-A",
        "mafft",
        "-T",
        "fasttree",
        "-X",
    ]
    started = time.time()
    with log.open("w", encoding="utf-8") as fh:
        process = subprocess.run(command, cwd=out_dir, stdout=fh, stderr=subprocess.STDOUT)
    seconds = round(time.time() - started, 1)
    hog_paths = find_hog_sources(out_dir)
    status = {
        "panel": args.panel,
        "returncode": process.returncode,
        "seconds": seconds,
        "sequence_counts": sequence_counts,
        "hog_path": str(hog_paths[-1]) if hog_paths else None,
        "log": str(log),
        "command": command,
    }
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "run_status.json").write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(status, indent=2))
    if process.returncode != 0 or not hog_paths:
        raise SystemExit(f"OrthoFinder failed; inspect {log}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
