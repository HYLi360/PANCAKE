#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Resumable all-pairs DIAMOND blastp + ``pancake coll`` runner for the 21-genome
Kim et al. (2017) panel (231 pairs), reusing the shared_vertebrates/ cache atomically.

Never run without a coordinator compute grant in Phase 2.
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
BENCH_DATA_ROOT = _resolve_data_root()
SHARED = BENCH_DATA_ROOT / "shared_vertebrates"


def _pancake_cmd() -> list[str]:
    venv_cli = REPO / ".venv" / "bin" / "pancake"
    venv_py = REPO / ".venv" / "bin" / "python"
    if venv_cli.is_file() and os.access(venv_cli, os.X_OK) and venv_py.is_file() and os.access(venv_py, os.X_OK):
        return [str(venv_cli)]
    return [sys.executable, "-m", "pancake.cli"]


def _child_env() -> dict[str, str]:
    env = os.environ.copy()
    sp = str(REPO / ".venv" / "lib" / "python3.14" / "site-packages")
    parts = [p for p in (sp, str(REPO), env.get("PYTHONPATH", "")) if p]
    env["PYTHONPATH"] = os.pathsep.join(parts)
    env.setdefault("MPLCONFIGDIR", "/tmp/mpl_pancake")
    return env

UNIQUE_SPECIES = {
    "Pongo_abelii",
    "Macaca_mulatta",
    "Callithrix_jacchus",
    "Cavia_porcellus",
    "Ochotona_princeps",
}


def _resolve_panel_path(raw: str) -> str:
    p = Path(os.path.expandvars(raw.strip())).expanduser()
    if p.is_absolute():
        return str(p)
    parts = p.parts
    env_map = {
        "shared_vertebrates": "SHARED_VERTEBRATES",
        "eutherian_kim2017": "EUTHERIAN_CACHE",
    }
    if parts and parts[0] in env_map:
        override = os.environ.get(env_map[parts[0]], "").strip()
        if override:
            return str(Path(override).expanduser().joinpath(*parts[1:]))
    cand = BENCH_DATA_ROOT / p
    if cand.exists():
        return str(cand)
    repo_cand = REPO / p
    return str(repo_cand if repo_cand.exists() else cand)


def read_panel() -> dict[str, dict]:
    out: dict[str, dict] = {}
    with (BENCH / "inputs" / "panel_genomes.tsv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            row = dict(row)
            row["bed"] = _resolve_panel_path(row["bed"])
            row["protein"] = _resolve_panel_path(row["protein"])
            out[row["label"]] = row
    return out


def run_cmd(cmd: list[str], log: Path) -> tuple[int, float]:
    t0 = time.time()
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w", encoding="utf-8") as fh:
        proc = subprocess.run(cmd, cwd=REPO, env=_child_env(), stdout=fh, stderr=fh)
    return proc.returncode, round(time.time() - t0, 1)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("makedb", "blast", "coll", "all"), default="all")
    parser.add_argument("--threads", type=int, default=int(os.environ.get("PANCAKE_THREADS", "4")))
    parser.add_argument("--workers", type=int, default=int(os.environ.get("PANCAKE_WORKERS", "2")))
    parser.add_argument(
        "--only-unique-pairs",
        action="store_true",
        help="Run only the 95 pairs involving at least one of the 5 unique eutherian_kim2017 species",
    )
    args = parser.parse_args(argv)

    panel = read_panel()
    labels = sorted(panel)
    pairs = list(itertools.combinations_with_replacement(labels, 2))
    if args.only_unique_pairs:
        pairs = [(q, t) for q, t in pairs if (q in UNIQUE_SPECIES or t in UNIQUE_SPECIES)]

    for sub in ("diamond_db", "blast", "coll"):
        (SHARED / sub).mkdir(parents=True, exist_ok=True)
    logs = BENCH / "logs"
    logs.mkdir(parents=True, exist_ok=True)

    def make_db(label: str) -> dict:
        target = SHARED / "diamond_db" / f"{label}.dmnd"
        if target.is_file() and target.stat().st_size > 0:
            return {"label": label, "status": "cached"}
        tmp = SHARED / "diamond_db" / f"{label}.tmp.dmnd"
        code, sec = run_cmd(
            [
                "diamond", "makedb",
                "--in", panel[label]["protein"],
                "-d", str(tmp),
                "--threads", str(args.threads),
            ],
            logs / f"makedb_{label}.log",
        )
        if code == 0 and tmp.is_file():
            os.replace(tmp, target)
        return {"label": label, "status": "ok" if code == 0 else "failed", "seconds": sec}

    def run_blast(pair: tuple[str, str]) -> dict:
        q, t = pair
        out = SHARED / "blast" / f"{q}__{t}.tsv"
        if out.is_file() and out.stat().st_size > 0:
            return {"pair": f"{q}__{t}", "status": "cached"}
        tmp = out.with_suffix(".tsv.tmp")
        code, sec = run_cmd(
            [
                "diamond", "blastp",
                "-d", str(SHARED / "diamond_db" / f"{t}.dmnd"),
                "-q", panel[q]["protein"],
                "-o", str(tmp),
                "-f", "6", "qseqid", "sseqid", "pident", "length", "mismatch",
                "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore",
                "-e", "1e-5", "-k", "10", "--sensitive",
                "--threads", str(args.threads),
            ],
            logs / f"blast_{q}__{t}.log",
        )
        if code == 0 and tmp.is_file():
            os.replace(tmp, out)
        return {
            "pair": f"{q}__{t}",
            "status": "ok" if code == 0 else "failed",
            "seconds": sec,
            "bytes": out.stat().st_size if out.is_file() else 0,
        }

    def run_coll(pair: tuple[str, str]) -> dict:
        q, t = pair
        prefix = SHARED / "coll" / f"{q}__{t}"
        coll = Path(f"{prefix}.coll")
        info = Path(f"{prefix}.blockinfo")
        if coll.is_file() and coll.stat().st_size > 0 and info.is_file() and info.stat().st_size > 0:
            return {"pair": f"{q}__{t}", "status": "cached"}
        tmp_prefix = SHARED / "coll" / f".tmp_{os.getpid()}_{q}__{t}"
        cmd = [*_pancake_cmd(), "coll", "--bed", panel[q]["bed"]]
        if q != t:
            cmd += ["--bed2", panel[t]["bed"]]
        cmd += [
            "--blast-file", str(SHARED / "blast" / f"{q}__{t}.tsv"),
            "--impl", "power3", "--repeat-number", "10",
            "--coverage-report", "--depth-report",
            "--out-prefix", str(tmp_prefix),
            "-t", str(args.threads),
        ]
        code, sec = run_cmd(cmd, logs / f"coll_{q}__{t}.log")
        if code == 0:
            for suf in (".coll", ".blockinfo", ".coverage.tsv", ".depth.tsv"):
                src = Path(f"{tmp_prefix}{suf}")
                if src.is_file():
                    os.replace(src, Path(f"{prefix}{suf}"))
        else:
            for p in (SHARED / "coll").glob(f".tmp_{os.getpid()}_{q}__{t}*"):
                p.unlink(missing_ok=True)
        return {
            "pair": f"{q}__{t}",
            "status": "ok" if code == 0 else "failed",
            "seconds": sec,
            "bytes": coll.stat().st_size if coll.is_file() else 0,
        }

    def run_phase(name: str, fn, items: list) -> list[dict]:
        t0 = time.time()
        res = []
        n_cached = 0
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            futs = {pool.submit(fn, item): item for item in items}
            for idx, fut in enumerate(as_completed(futs), start=1):
                r = fut.result()
                res.append(r)
                if r["status"] == "cached":
                    n_cached += 1
                if idx % 15 == 0 or idx == len(items) or r["status"] == "failed":
                    print(
                        f"[{name}] {idx}/{len(items)} (cached={n_cached}) "
                        f"{r.get('pair', r.get('label'))} {r['status']} {r.get('seconds', '')}s",
                        flush=True,
                    )
        print(f"[{name}] done in {time.time() - t0:.1f}s (cached={n_cached}/{len(items)})", flush=True)
        return res

    print(
        f"panel={len(labels)} genomes, selected_pairs={len(pairs)}, stage={args.stage}, "
        f"threads={args.threads}, workers={args.workers}",
        flush=True,
    )
    status: dict = {
        "labels": labels,
        "n_pairs_selected": len(pairs),
        "only_unique_pairs": args.only_unique_pairs,
        "stage": args.stage,
    }
    if args.stage in ("makedb", "blast", "all"):
        dbs = run_phase("makedb", make_db, labels)
        if any(r["status"] == "failed" for r in dbs):
            raise SystemExit("DIAMOND makedb failed")
    if args.stage in ("blast", "all"):
        blast = run_phase("blast", run_blast, pairs)
        status["blast_failed"] = [r for r in blast if r["status"] == "failed"]
        status["blast_cached"] = sum(1 for r in blast if r["status"] == "cached")
        status["blast_seconds_total"] = round(sum(r.get("seconds", 0.0) for r in blast), 1)
        if status["blast_failed"]:
            raise SystemExit(f"DIAMOND blastp failed: {len(status['blast_failed'])}")
    if args.stage in ("coll", "all"):
        coll = run_phase("coll", run_coll, pairs)
        status["coll_failed"] = [r for r in coll if r["status"] == "failed"]
        status["coll_cached"] = sum(1 for r in coll if r["status"] == "cached")
        status["coll_seconds_total"] = round(sum(r.get("seconds", 0.0) for r in coll), 1)
        if status["coll_failed"]:
            raise SystemExit(f"pancake coll failed: {len(status['coll_failed'])}")

    out = BENCH / "results" / f"pairs_status_{args.stage}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
