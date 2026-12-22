#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Run a cached AGORA 3.1 workflow on marsupial_deakin2013 (conservative 4 threads)."""

from __future__ import annotations

import argparse
import json
import os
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
CACHE = Path(os.environ.get("MARSUPIAL_CACHE", str(_resolve_data_root() / "marsupial_deakin2013"))).expanduser()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workflow", choices=("basic", "vertebrates", "plants"), default="vertebrates")
    parser.add_argument("--panel", choices=("10g", "paper3"), default="10g")
    parser.add_argument("--replicate", type=int, default=1)
    parser.add_argument("--threads", type=int, default=int(os.environ.get("PANCAKE_THREADS", "4")))
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)

    input_dir = CACHE / "agora" / f"input_{args.panel}_of"
    work_dir = CACHE / "agora" / f"of_{args.workflow}_{args.panel}_rep{args.replicate}"
    expected = work_dir / f"ancGenomes/{args.workflow}-workflow/ancGenome.Marsupialia.list.bz2"
    if expected.is_file() and not args.force:
        print(f"cached {expected}")
        return 0
    if not input_dir.is_dir():
        raise SystemExit(f"run prepare_agora_orthofinder.py --panel {args.panel} first")
    work_dir.mkdir(parents=True, exist_ok=True)
    logs = BENCH / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    log = logs / f"agora_of_{args.workflow}_{args.panel}_rep{args.replicate}.log"
    command = [
        "micromamba",
        "run",
        "-n",
        "agora",
        f"agora-{args.workflow}.py",
        str(input_dir / "Species.nwk"),
        str(input_dir / "orthologyGroups/orthologyGroups.%s.list"),
        str(input_dir / "genes/genes.%s.list"),
        f"-workingDir={work_dir}",
        f"-nbThreads={args.threads}",
    ]
    if args.force:
        command.append("+forceRerun")
    started = time.time()
    with log.open("w", encoding="utf-8") as fh:
        process = subprocess.run(command, cwd=REPO, stdout=fh, stderr=subprocess.STDOUT)
    seconds = round(time.time() - started, 1)
    status = {
        "workflow": args.workflow,
        "orthology": "orthofinder",
        "panel": args.panel,
        "replicate": args.replicate,
        "returncode": process.returncode,
        "seconds": seconds,
        "work_dir": str(work_dir),
        "log": str(log),
        "command": command,
    }
    (work_dir / "run_status.json").write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(status, indent=2), flush=True)
    if process.returncode != 0 or not expected.is_file():
        raise SystemExit(f"AGORA failed; inspect {log}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
