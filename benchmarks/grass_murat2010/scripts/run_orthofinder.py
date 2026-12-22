#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Run OrthoFinder 3.1.5 on the exact grass_murat2010 BED gene sets for
independent AGORA HOG input (4grass, 3grass leave-maize-out, or 5poales)."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import subprocess
import time
from pathlib import Path


def _resolve_panel_path(raw: str) -> Path:
    p = Path(os.path.expandvars(raw.strip())).expanduser()
    if p.is_absolute():
        return p
    parts = p.parts
    if parts and parts[0] == "grass_murat2010":
        override = os.environ.get("GRASS_CACHE", "").strip()
        if override:
            return Path(override).expanduser().joinpath(*parts[1:])
    cand = _resolve_data_root() / p
    if cand.exists():
        return cand
    repo_cand = Path(__file__).resolve().parents[4] / p
    return repo_cand if repo_cand.exists() else cand


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

BENCH = Path(__file__).resolve().parents[1]
REPO = BENCH.parents[2]
CACHE = Path(os.environ.get("GRASS_CACHE", str(_resolve_data_root() / "grass_murat2010"))).expanduser()

PANEL_SPECIES = {
    "3grass": ("Oryza_sativa", "Brachypodium_distachyon", "Sorghum_bicolor"),
    "4grass": ("Oryza_sativa", "Brachypodium_distachyon", "Sorghum_bicolor", "Zea_mays"),
    "5poales": (
        "Ananas_comosus",
        "Oryza_sativa",
        "Brachypodium_distachyon",
        "Sorghum_bicolor",
        "Zea_mays",
    ),
}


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


def open_fasta(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open(encoding="utf-8")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", choices=("3grass", "4grass", "5poales"), default="4grass")
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--analysis-threads", type=int, default=6)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)

    out_dir = CACHE / "agora" / f"orthofinder_{args.panel}"
    species = PANEL_SPECIES[args.panel]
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

    panel_meta = {}
    with (BENCH / "inputs/panel_genomes.tsv").open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            panel_meta[str(row["label"]).strip()] = row

    proteomes = out_dir / "proteomes"
    proteomes.mkdir(parents=True, exist_ok=True)
    sequence_counts = {}
    seen_globally: set[str] = set()
    for sp in species:
        with (CACHE / "beds" / f"{sp}.bed").open(encoding="utf-8", newline="") as fh:
            wanted = {str(row["gene_id"]).strip() for row in csv.DictReader(fh, delimiter="\t")}
        overlap = wanted & seen_globally
        if overlap:
            raise ValueError(f"cross-species protein identifiers are not unique: {sorted(overlap)[:5]}")
        seen_globally |= wanted
        found: set[str] = set()
        count = 0
        source = _resolve_panel_path(panel_meta[sp]["protein"])
        if not source.is_file():
            source = CACHE / "proteins" / f"{sp}.faa"
        with open_fasta(source) as src, (proteomes / f"{sp}.fasta").open(
            "w", encoding="utf-8"
        ) as dst:
            keep = False
            for line in src:
                if line.startswith(">"):
                    gid = line[1:].split()[0].strip()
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
    species_tree.write_text(
        (BENCH / "inputs" / f"tree_{args.panel}.nwk").read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    logs = BENCH / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    log = logs / f"orthofinder_grass_{args.panel}.log"
    results_root = out_dir / "results"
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
        str(results_root),
        "-n",
        args.panel,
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
    print(json.dumps(status, indent=2), flush=True)
    if process.returncode != 0 or not hog_paths:
        raise SystemExit(f"OrthoFinder failed; inspect {log}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
