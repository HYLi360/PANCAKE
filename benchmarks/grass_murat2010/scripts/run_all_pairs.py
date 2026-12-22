#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""All-pairs DIAMOND blastp + ``pancake coll`` for the Murat et al. (2010)
4-grass panel + Ananas comosus outgroup control (5 genomes = 15 pairs;
the 4-grass primary panel is the 10-pair subset excluding Ananas_comosus).
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

REPO = Path(__file__).resolve().parents[4]
BENCH = Path(__file__).resolve().parents[1]
CACHE = Path(os.environ.get("GRASS_CACHE", str(_resolve_data_root() / "grass_murat2010"))).expanduser()


def pancake_env() -> dict[str, str]:
    env = dict(os.environ)
    site_pkgs = sorted((REPO / ".venv" / "lib").glob("python*/site-packages"))
    extra = [str(REPO)] + [str(p) for p in site_pkgs]
    if env.get("PYTHONPATH"):
        extra.append(env["PYTHONPATH"])
    env["PYTHONPATH"] = ":".join(extra)
    env.setdefault("MPLCONFIGDIR", "/tmp/matplotlib_pancake")
    return env


def _resolve_panel_path(raw: str) -> str:
    p = Path(os.path.expandvars(raw.strip())).expanduser()
    if p.is_absolute():
        return str(p)
    parts = p.parts
    if parts and parts[0] == "grass_murat2010":
        override = os.environ.get("GRASS_CACHE", "").strip()
        if override:
            return str(Path(override).expanduser().joinpath(*parts[1:]))
    cand = _resolve_data_root() / p
    if cand.exists():
        return str(cand)
    repo_cand = REPO / p
    return str(repo_cand if repo_cand.exists() else cand)


def read_panel() -> dict[str, dict]:
    out: dict[str, dict] = {}
    with (BENCH / "inputs" / "panel_genomes.tsv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            row = dict(row)
            for col in ("bed", "protein", "cds"):
                if row.get(col):
                    row[col] = _resolve_panel_path(row[col])
            out[row["label"]] = row
    return out


def run_cmd(cmd: list[str], log: Path, env: dict[str, str] | None = None) -> tuple[int, float]:
    t0 = time.time()
    with log.open("w", encoding="utf-8") as fh:
        proc = subprocess.run(cmd, cwd=REPO, stdout=fh, stderr=fh, env=env)
    return proc.returncode, round(time.time() - t0, 1)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("blast", "coll", "all"), default="all")
    parser.add_argument("--panel", choices=("5poales", "4grass"), default="5poales")
    parser.add_argument("--threads", type=int, default=int(os.environ.get("PANCAKE_THREADS", "4")))
    parser.add_argument("--workers", type=int, default=int(os.environ.get("PANCAKE_WORKERS", "2")))
    args = parser.parse_args(argv)

    panel = read_panel()
    if args.panel == "4grass":
        panel = {k: v for k, v in panel.items() if v.get("role") == "core_grass"}
    labels = sorted(panel)
    pairs = list(itertools.combinations_with_replacement(labels, 2))
    for sub in ("db", "blast", "coll"):
        (CACHE / sub).mkdir(parents=True, exist_ok=True)
    logs = BENCH / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    env = pancake_env()

    def make_db(label: str) -> dict:
        target = CACHE / "db" / f"{label}.dmnd"
        if target.is_file() and target.stat().st_size > 0:
            return {"label": label, "status": "cached"}
        code, sec = run_cmd(
            [
                "diamond", "makedb",
                "--in", panel[label]["protein"],
                "-d", str(target),
                "--threads", str(args.threads),
            ],
            logs / f"makedb_{label}.log",
        )
        return {"label": label, "status": "ok" if code == 0 else "failed", "seconds": sec}

    def run_blast(pair: tuple[str, str]) -> dict:
        q, t = pair
        out = CACHE / "blast" / f"{q}__{t}.tsv"
        if out.is_file() and out.stat().st_size > 0:
            return {"pair": f"{q}__{t}", "status": "cached"}
        tmp = out.with_suffix(".tmp")
        code, sec = run_cmd(
            [
                "diamond", "blastp",
                "-d", str(CACHE / "db" / f"{t}.dmnd"),
                "-q", panel[q]["protein"],
                "-o", str(tmp),
                "-f", "6", "qseqid", "sseqid", "pident", "length", "mismatch",
                "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore",
                "-e", "1e-5", "-k", "10", "--sensitive",
                "--threads", str(args.threads),
            ],
            logs / f"blast_{q}__{t}.log",
        )
        if code == 0:
            tmp.replace(out)
        return {
            "pair": f"{q}__{t}",
            "status": "ok" if code == 0 else "failed",
            "seconds": sec,
            "bytes": out.stat().st_size if out.is_file() else 0,
        }

    def run_coll(pair: tuple[str, str]) -> dict:
        q, t = pair
        prefix = CACHE / "coll" / f"{q}__{t}"
        coll = Path(f"{prefix}.coll")
        info = Path(f"{prefix}.blockinfo")
        if coll.is_file() and coll.stat().st_size > 0 and info.is_file() and info.stat().st_size > 0:
            return {"pair": f"{q}__{t}", "status": "cached"}
        cmd = [sys.executable, "-m", "pancake.cli", "coll", "--bed", panel[q]["bed"]]
        if q != t:
            cmd += ["--bed2", panel[t]["bed"]]
        cmd += [
            "--blast-file", str(CACHE / "blast" / f"{q}__{t}.tsv"),
            "--impl", "power3", "--repeat-number", "10",
            "--coverage-report", "--depth-report",
            "--out-prefix", str(prefix),
            "-t", str(args.threads),
        ]
        code, sec = run_cmd(cmd, logs / f"coll_{q}__{t}.log", env=env)
        return {
            "pair": f"{q}__{t}",
            "status": "ok" if code == 0 else "failed",
            "seconds": sec,
            "bytes": coll.stat().st_size if coll.is_file() else 0,
        }

    def run_phase(name: str, fn, items: list) -> list[dict]:
        t0 = time.time()
        res = []
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            futs = {pool.submit(fn, item): item for item in items}
            for idx, fut in enumerate(as_completed(futs), start=1):
                r = fut.result()
                res.append(r)
                print(
                    f"[{name}] {idx}/{len(items)} {r.get('pair', r.get('label'))} "
                    f"{r['status']} {r.get('seconds', '')}s",
                    flush=True,
                )
        print(f"[{name}] done in {time.time() - t0:.1f}s", flush=True)
        return res

    print(
        f"panel={args.panel} ({len(labels)} genomes, {len(pairs)} pairs), "
        f"stage={args.stage}, threads={args.threads}, workers={args.workers}",
        flush=True,
    )
    status: dict = {"panel": args.panel, "labels": labels, "n_pairs": len(pairs), "stage": args.stage}
    if args.stage in ("blast", "all"):
        dbs = run_phase("makedb", make_db, labels)
        if any(r["status"] == "failed" for r in dbs):
            raise SystemExit("DIAMOND makedb failed")
        blast = run_phase("blast", run_blast, pairs)
        status["blast_failed"] = [r for r in blast if r["status"] == "failed"]
        if status["blast_failed"]:
            raise SystemExit(f"DIAMOND blastp failed: {len(status['blast_failed'])}")
    if args.stage in ("coll", "all"):
        coll = run_phase("coll", run_coll, pairs)
        status["coll_failed"] = [r for r in coll if r["status"] == "failed"]
        if status["coll_failed"]:
            raise SystemExit(f"pancake coll failed: {len(status['coll_failed'])}")

    out = BENCH / "results" / f"pairs_status_{args.stage}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
