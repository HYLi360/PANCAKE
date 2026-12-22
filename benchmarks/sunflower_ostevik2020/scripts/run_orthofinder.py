#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Run independent OrthoFinder 3.1.5 MSA/FastTree HOG inference on
sunflower_ostevik2020 (6g assembly panel or 5g_no_lactuca outgroup-drop panel)."""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import time
from pathlib import Path


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

BENCH = Path(__file__).resolve().parents[1]
REPO = BENCH.parents[2]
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


def find_hog_output(root: Path) -> Path | None:
    legacy = sorted(root.glob("**/Phylogenetic_Hierarchical_Orthogroups.tsv"))
    if legacy:
        return legacy[-1]
    dirs = [
        p
        for p in sorted(root.glob("**/Phylogenetic_Hierarchical_Orthogroups"))
        if p.is_dir() and list(p.glob("N*.tsv"))
    ]
    return dirs[-1] if dirs else None


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", choices=("6g", "5g_no_lactuca"), default="6g")
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--analysis-threads", type=int, default=4)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)

    work = CACHE / "agora" / f"orthofinder_{args.panel}"
    existing = find_hog_output(work)
    if existing is not None and not args.force:
        print(f"cached {existing}")
        return 0
    if args.force and work.exists():
        shutil.rmtree(work)

    proteomes_dir = work / "proteomes"
    proteomes_dir.mkdir(parents=True, exist_ok=True)
    seq_counts = {}
    for sp in PANEL_SPECIES[args.panel]:
        src = CACHE / "proteins" / f"{sp}.faa"
        if not src.is_file():
            raise SystemExit(f"missing proteome: {src}")
        dst = proteomes_dir / f"{sp}.fa"
        if dst.exists() or dst.is_symlink():
            dst.unlink()
        os.symlink(src, dst)
        with src.open(encoding="utf-8") as fh:
            seq_counts[sp] = sum(1 for line in fh if line.startswith(">"))

    tree_dst = work / "Species.nwk"
    tree_dst.write_text(
        (BENCH / "inputs" / PANEL_TREES[args.panel]).read_text(encoding="utf-8"),
        encoding="utf-8",
    )

    results_dir = work / "results"
    if results_dir.exists():
        shutil.rmtree(results_dir)
    logs = BENCH / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    log = logs / f"orthofinder_sunflower_{args.panel}.log"

    command = [
        "micromamba",
        "run",
        "-n",
        "orthofinder",
        "orthofinder",
        "-f",
        str(proteomes_dir),
        "-s",
        str(tree_dst),
        "-o",
        str(results_dir),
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
        proc = subprocess.run(command, cwd=REPO, stdout=fh, stderr=subprocess.STDOUT)
    seconds = round(time.time() - started, 1)
    hog_out = find_hog_output(work)
    status = {
        "panel": args.panel,
        "returncode": proc.returncode,
        "seconds": seconds,
        "sequence_counts": seq_counts,
        "hog_path": str(hog_out) if hog_out else None,
        "log": str(log),
        "command": command,
    }
    (work / "run_status.json").write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(status, indent=2), flush=True)
    if proc.returncode != 0 or hog_out is None:
        raise SystemExit(f"OrthoFinder failed; inspect {log}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
