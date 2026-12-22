#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""All-pairs DIAMOND blastp + ``pancake coll`` for the 10-genome Deakin 2013
marsupial benchmark (55 pairs), reading/writing the shared vertebrate cache
atomically so overlapping vertebrate pairs are computed at most once.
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


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

REPO = Path(__file__).resolve().parents[4]
BENCH = Path(__file__).resolve().parents[1]
SHARED_ROOT = Path(os.environ.get("SHARED_VERTEBRATES", str(_resolve_data_root() / "shared_vertebrates"))).expanduser()
LOCAL_CACHE = Path(os.environ.get("MARSUPIAL_CACHE", str(_resolve_data_root() / "marsupial_deakin2013"))).expanduser()


def _python_env() -> tuple[str, dict[str, str]]:
    env = dict(os.environ)
    site_pkgs = REPO / ".venv" / "lib" / "python3.14" / "site-packages"
    venv_py = REPO / ".venv" / "bin" / "python"
    if venv_py.exists() and os.access(venv_py, os.X_OK):
        return str(venv_py), env
    pypath = f"{site_pkgs}:{REPO}"
    if env.get("PYTHONPATH"):
        pypath = f"{pypath}:{env['PYTHONPATH']}"
    env["PYTHONPATH"] = pypath
    env.setdefault("MPLCONFIGDIR", "/tmp/matplotlib_pancake")
    return "python3", env


def _resolve_panel_path(raw: str) -> str:
    p = Path(os.path.expandvars(raw.strip())).expanduser()
    if p.is_absolute():
        return str(p)
    parts = p.parts
    env_map = {
        "shared_vertebrates": "SHARED_VERTEBRATES",
        "marsupial_deakin2013": "MARSUPIAL_CACHE",
    }
    if parts and parts[0] in env_map:
        override = os.environ.get(env_map[parts[0]], "").strip()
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
            for col in ("bed", "protein", "gene_map"):
                if row.get(col):
                    row[col] = _resolve_panel_path(row[col])
            out[row["label"]] = row
    return out


def run_cmd(cmd: list[str], log: Path, env: dict[str, str]) -> tuple[int, float]:
    t0 = time.time()
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w", encoding="utf-8") as fh:
        proc = subprocess.run(cmd, cwd=REPO, stdout=fh, stderr=fh, env=env)
    return proc.returncode, round(time.time() - t0, 1)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("blast", "coll", "all", "audit"), default="all")
    parser.add_argument("--threads", type=int, default=int(os.environ.get("PANCAKE_THREADS", "4")))
    parser.add_argument("--workers", type=int, default=int(os.environ.get("PANCAKE_WORKERS", "3")))
    args = parser.parse_args(argv)

    panel = read_panel()
    labels = sorted(panel)
    pairs = list(itertools.combinations_with_replacement(labels, 2))
    for sub in ("diamond_db", "blast", "coll"):
        (SHARED_ROOT / sub).mkdir(parents=True, exist_ok=True)
    logs = BENCH / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    py_exe, env = _python_env()

    if args.stage == "audit":
        n_db = sum(1 for l in labels if (SHARED_ROOT / "diamond_db" / f"{l}.dmnd").is_file())
        n_bl = sum(1 for q, t in pairs if (SHARED_ROOT / "blast" / f"{q}__{t}.tsv").is_file())
        n_co = sum(1 for q, t in pairs if (SHARED_ROOT / "coll" / f"{q}__{t}.coll").is_file())
        print(f"panel={len(labels)} pairs={len(pairs)} | cached: dmnd={n_db}/{len(labels)}, blast={n_bl}/{len(pairs)}, coll={n_co}/{len(pairs)}")
        return 0

    def make_db(label: str) -> dict:
        target = SHARED_ROOT / "diamond_db" / f"{label}.dmnd"
        if target.is_file() and target.stat().st_size > 0:
            return {"label": label, "status": "cached"}
        tmp_base = target.with_name(f"{label}.{os.getpid()}.tmp")
        code, sec = run_cmd(
            [
                "diamond", "makedb",
                "--in", panel[label]["protein"],
                "-d", str(tmp_base),
                "--threads", str(args.threads),
            ],
            logs / f"makedb_{label}.log",
            env,
        )
        tmp_dmnd = Path(f"{tmp_base}.dmnd")
        if code == 0 and tmp_dmnd.is_file():
            os.replace(tmp_dmnd, target)
        return {"label": label, "status": "ok" if code == 0 else "failed", "seconds": sec}

    def run_blast(pair: tuple[str, str]) -> dict:
        q, t = pair
        out = SHARED_ROOT / "blast" / f"{q}__{t}.tsv"
        if out.is_file() and out.stat().st_size > 0:
            return {"pair": f"{q}__{t}", "status": "cached"}
        tmp = out.with_name(f"{q}__{t}.{os.getpid()}.tmp")
        code, sec = run_cmd(
            [
                "diamond", "blastp",
                "-d", str(SHARED_ROOT / "diamond_db" / f"{t}.dmnd"),
                "-q", panel[q]["protein"],
                "-o", str(tmp),
                "-f", "6", "qseqid", "sseqid", "pident", "length", "mismatch",
                "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore",
                "-e", "1e-5", "-k", "10", "--sensitive",
                "--threads", str(args.threads),
            ],
            logs / f"blast_{q}__{t}.log",
            env,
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
        prefix = SHARED_ROOT / "coll" / f"{q}__{t}"
        coll = Path(f"{prefix}.coll")
        info = Path(f"{prefix}.blockinfo")
        if coll.is_file() and coll.stat().st_size > 0 and info.is_file() and info.stat().st_size > 0:
            return {"pair": f"{q}__{t}", "status": "cached"}
        tmp_prefix = SHARED_ROOT / "coll" / f"{q}__{t}.{os.getpid()}.tmp"
        cmd = [py_exe, "-m", "pancake.cli", "coll", "--bed", panel[q]["bed"]]
        if q != t:
            cmd += ["--bed2", panel[t]["bed"]]
        cmd += [
            "--blast-file", str(SHARED_ROOT / "blast" / f"{q}__{t}.tsv"),
            "--impl", "power3", "--repeat-number", "10",
            "--coverage-report", "--depth-report",
            "--out-prefix", str(tmp_prefix),
            "-t", str(args.threads),
        ]
        code, sec = run_cmd(cmd, logs / f"coll_{q}__{t}.log", env)
        if code == 0:
            for ext in (".coll", ".blockinfo", ".coverage.tsv", ".depth.tsv"):
                src = Path(f"{tmp_prefix}{ext}")
                if src.is_file():
                    os.replace(src, Path(f"{prefix}{ext}"))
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
                if idx % 10 == 0 or idx == len(items) or r["status"] == "failed":
                    print(
                        f"[{name}] {idx}/{len(items)} {r.get('pair', r.get('label'))} "
                        f"{r['status']} {r.get('seconds', '')}s",
                        flush=True,
                    )
        print(f"[{name}] done in {time.time() - t0:.1f}s", flush=True)
        return res

    print(
        f"panel={len(labels)} genomes, {len(pairs)} pairs, stage={args.stage}, "
        f"threads={args.threads}, workers={args.workers}",
        flush=True,
    )
    status: dict = {"labels": labels, "n_pairs": len(pairs), "stage": args.stage}
    if args.stage in ("blast", "all"):
        dbs = run_phase("makedb", make_db, labels)
        if any(r["status"] == "failed" for r in dbs):
            raise SystemExit("DIAMOND makedb failed")
        blast = run_phase("blast", run_blast, pairs)
        status["blast_failed"] = [r for r in blast if r["status"] == "failed"]
        status["blast_cached"] = sum(1 for r in blast if r["status"] == "cached")
        if status["blast_failed"]:
            raise SystemExit(f"DIAMOND blastp failed: {len(status['blast_failed'])}")
    if args.stage in ("coll", "all"):
        coll = run_phase("coll", run_coll, pairs)
        status["coll_failed"] = [r for r in coll if r["status"] == "failed"]
        status["coll_cached"] = sum(1 for r in coll if r["status"] == "cached")
        if status["coll_failed"]:
            raise SystemExit(f"pancake coll failed: {len(status['coll_failed'])}")

    # Link panel-specific coll subset into LOCAL_CACHE/coll for clean spanning_coll_dir usage
    local_coll = LOCAL_CACHE / "coll"
    local_coll.mkdir(parents=True, exist_ok=True)
    for q, t in pairs:
        for ext in (".coll", ".blockinfo"):
            src = SHARED_ROOT / "coll" / f"{q}__{t}{ext}"
            dst = local_coll / f"{q}__{t}{ext}"
            if src.is_file() and not dst.exists():
                dst.symlink_to(src)

    out = BENCH / "results" / f"pairs_status_{args.stage}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
