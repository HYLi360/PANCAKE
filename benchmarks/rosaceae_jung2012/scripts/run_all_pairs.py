#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""All-pairs DIAMOND + ``pancake coll`` for the Rosaceae panel (L2).

Ten comparisons include the four self-collinearity runs required by the
multigenome copy model.  Everything is cached under
``data/_cache/rosaceae_jung2012``; re-running skips completed pairs.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import os
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
BENCH = Path(__file__).resolve().parents[1]
CACHE = REPO / "data/_cache/rosaceae_jung2012"
PANCAKE = str(REPO / ".venv/bin/pancake")
THREADS = int(os.environ.get("PANCAKE_THREADS", "8"))
WORKERS = int(os.environ.get("PANCAKE_WORKERS", "3"))


def read_panel() -> dict[str, dict]:
    with (BENCH / "inputs/panel_genomes.tsv").open(encoding="utf-8") as handle:
        return {row["label"]: row for row in csv.DictReader(handle, delimiter="\t")}


def run(command: list[str], log: Path) -> tuple[int, float]:
    started = time.time()
    with log.open("w", encoding="utf-8") as handle:
        process = subprocess.run(command, cwd=REPO, stdout=handle, stderr=handle)
    return process.returncode, round(time.time() - started, 1)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads", type=int, default=THREADS)
    parser.add_argument("--workers", type=int, default=WORKERS)
    args = parser.parse_args(argv)

    panel = read_panel()
    labels = sorted(panel)
    pairs = list(itertools.combinations_with_replacement(labels, 2))
    for directory in ("db", "blast", "coll", "logs"):
        (CACHE / directory).mkdir(parents=True, exist_ok=True)
    logs = BENCH / "logs"
    logs.mkdir(parents=True, exist_ok=True)

    def make_db(label: str) -> dict:
        target = CACHE / "db" / f"{label}.dmnd"
        if target.is_file() and target.stat().st_size > 0:
            return {"label": label, "status": "cached"}
        code, seconds = run(
            [
                "diamond", "makedb", "--in", str(REPO / panel[label]["protein"]),
                "-d", str(target), "--threads", str(args.threads),
            ],
            logs / f"makedb_{label}.log",
        )
        return {
            "label": label,
            "status": "ok" if code == 0 else "failed",
            "seconds": seconds,
        }

    def run_blast(pair: tuple[str, str]) -> dict:
        query, target = pair
        out = CACHE / "blast" / f"{query}__{target}.tsv"
        if out.is_file() and out.stat().st_size > 0:
            return {"pair": pair, "status": "cached"}
        tmp = out.with_suffix(".tmp")
        code, seconds = run(
            [
                "diamond", "blastp", "-d", str(CACHE / "db" / f"{target}.dmnd"),
                "-q", str(REPO / panel[query]["protein"]), "-o", str(tmp),
                "-f", "6", "qseqid", "sseqid", "pident", "length", "mismatch",
                "gapopen", "qstart", "qend", "sstart", "send", "evalue",
                "bitscore", "-e", "1e-5", "-k", "10", "--sensitive",
                "--threads", str(args.threads),
            ],
            logs / f"blast_{query}__{target}.log",
        )
        if code == 0:
            tmp.replace(out)
        return {
            "pair": pair,
            "status": "ok" if code == 0 else "failed",
            "seconds": seconds,
            "bytes": out.stat().st_size if out.is_file() else 0,
        }

    def run_coll(pair: tuple[str, str]) -> dict:
        query, target = pair
        prefix = CACHE / "coll" / f"{query}__{target}"
        coll = Path(str(prefix) + ".coll")
        info = Path(str(prefix) + ".blockinfo")
        if all(path.is_file() and path.stat().st_size > 0 for path in (coll, info)):
            return {"pair": pair, "status": "cached"}
        command = [PANCAKE, "coll", "--bed", str(REPO / panel[query]["bed"])]
        if query != target:
            command += ["--bed2", str(REPO / panel[target]["bed"])]
        command += [
            "--blast-file", str(CACHE / "blast" / f"{query}__{target}.tsv"),
            "--impl", "power3", "--repeat-number", "10",
            "--coverage-report", "--depth-report",
            "--out-prefix", str(prefix), "-t", str(args.threads),
        ]
        code, seconds = run(command, logs / f"coll_{query}__{target}.log")
        return {
            "pair": pair,
            "status": "ok" if code == 0 else "failed",
            "seconds": seconds,
            "bytes": coll.stat().st_size if coll.is_file() else 0,
        }

    def phase(name: str, function, items: list) -> list[dict]:
        results = []
        started = time.time()
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            futures = {pool.submit(function, item): item for item in items}
            for index, future in enumerate(as_completed(futures), start=1):
                result = future.result()
                results.append(result)
                key = result.get("pair", result.get("label"))
                print(
                    f"{name} {index}/{len(items)} {key} {result['status']} "
                    f"{result.get('seconds', '')}s",
                    flush=True,
                )
        print(f"{name} {round(time.time() - started, 1)}s", flush=True)
        return results

    print(f"genomes={len(labels)} pairs={len(pairs)} threads={args.threads}", flush=True)
    databases = phase("makedb", make_db, labels)
    if any(row["status"] == "failed" for row in databases):
        raise SystemExit("DIAMOND makedb failed")
    blast = phase("blast", run_blast, pairs)
    coll = phase("coll", run_coll, pairs)
    status = {
        "labels": labels,
        "pairs": len(pairs),
        "threads": args.threads,
        "databases": databases,
        "blast": blast,
        "coll": coll,
        "blast_failed": [row for row in blast if row["status"] == "failed"],
        "coll_failed": [row for row in coll if row["status"] == "failed"],
    }
    out = BENCH / "results/run_status.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(
        {
            "blast_failed": len(status["blast_failed"]),
            "coll_failed": len(status["coll_failed"]),
        },
        indent=2,
    ), flush=True)
    return int(bool(status["blast_failed"] or status["coll_failed"]))


if __name__ == "__main__":
    raise SystemExit(main())
