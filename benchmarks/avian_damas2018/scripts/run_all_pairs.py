#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""All-pairs DIAMOND blastp + ``pancake coll`` for the 20-genome Damas et al. (2018)
avian ancestral karyotype panel (210 pairs).

Cache-aware across shared_vertebrates/ and avian_damas2018/:
- Shared species DBs live in shared_vertebrates/diamond_db/{sp}.dmnd
- Pairs where both species are in shared_vertebrates/ are read/written atomically
  in shared_vertebrates/{blast,coll}/{A}__{B}.* (A <= B lexicographically)
- All other pairs are read/written atomically in avian_damas2018/{blast,coll}/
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
STORAGE_ROOT = _resolve_data_root()
AVIAN_CACHE = STORAGE_ROOT / "avian_damas2018"
SHARED_CACHE = STORAGE_ROOT / "shared_vertebrates"


def _pancake_cmd() -> list[str]:
    venv_py = REPO / ".venv" / "bin" / "python"
    if venv_py.is_file() and os.access(venv_py, os.X_OK):
        try:
            r = subprocess.run([str(venv_py), "-c", "import pancake"], capture_output=True)
            if r.returncode == 0:
                return [str(venv_py), "-m", "pancake.cli"]
        except OSError:
            pass
    return [sys.executable, "-m", "pancake.cli"]


def _cmd_env() -> dict[str, str]:
    env = os.environ.copy()
    site_pkgs = str(REPO / ".venv" / "lib" / f"python{sys.version_info.major}.{sys.version_info.minor}" / "site-packages")
    pp = env.get("PYTHONPATH", "")
    parts = [p for p in [site_pkgs, str(REPO), pp] if p]
    env["PYTHONPATH"] = os.pathsep.join(parts)
    env.setdefault("MPLCONFIGDIR", "/tmp/matplotlib_pancake")
    return env


def _resolve_panel_path(raw: str) -> str:
    p = Path(os.path.expandvars(raw.strip())).expanduser()
    if p.is_absolute():
        return str(p)
    parts = p.parts
    env_map = {
        "shared_vertebrates": "SHARED_VERTEBRATES",
        "avian_damas2018": "AVIAN_CACHE",
    }
    if parts and parts[0] in env_map:
        override = os.environ.get(env_map[parts[0]], "").strip()
        if override:
            return str(Path(override).expanduser().joinpath(*parts[1:]))
    cand = STORAGE_ROOT / p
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


def is_shared_species(row: dict) -> bool:
    return str(row.get("shared", "")).lower() == "true"


def db_path_for(label: str, panel: dict[str, dict]) -> Path:
    if is_shared_species(panel[label]):
        return SHARED_CACHE / "diamond_db" / f"{label}.dmnd"
    return AVIAN_CACHE / "db" / f"{label}.dmnd"


def pair_dirs_for(q: str, t: str, panel: dict[str, dict]) -> tuple[Path, Path]:
    if is_shared_species(panel[q]) and is_shared_species(panel[t]):
        return SHARED_CACHE / "blast", SHARED_CACHE / "coll"
    return AVIAN_CACHE / "blast", AVIAN_CACHE / "coll"


def run_cmd(cmd: list[str], log: Path, env: dict[str, str] | None = None) -> tuple[int, float]:
    t0 = time.time()
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w", encoding="utf-8") as fh:
        proc = subprocess.run(cmd, cwd=REPO, stdout=fh, stderr=fh, env=env)
    return proc.returncode, round(time.time() - t0, 1)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("blast", "coll", "all"), default="all")
    parser.add_argument("--threads", type=int, default=int(os.environ.get("PANCAKE_THREADS", "4")))
    parser.add_argument("--workers", type=int, default=int(os.environ.get("PANCAKE_WORKERS", "3")))
    parser.add_argument(
        "--skip-shared-mammal-pairs",
        action="store_true",
        help="Skip pairs where both species are in @mammal's shared set if not yet computed.",
    )
    args = parser.parse_args(argv)

    panel = read_panel()
    labels = sorted(panel)
    pairs = list(itertools.combinations_with_replacement(labels, 2))
    for root in (AVIAN_CACHE, SHARED_CACHE):
        for sub in ("db", "diamond_db", "blast", "coll"):
            if root == AVIAN_CACHE and sub == "diamond_db":
                continue
            if root == SHARED_CACHE and sub == "db":
                continue
            (root / sub).mkdir(parents=True, exist_ok=True)
    logs = BENCH / "logs"
    logs.mkdir(parents=True, exist_ok=True)

    def make_db(label: str) -> dict:
        target = db_path_for(label, panel)
        if target.is_file() and target.stat().st_size > 0:
            return {"label": label, "status": "cached"}
        tmp_prefix = target.with_suffix(f".tmp.{os.getpid()}")
        code, sec = run_cmd(
            [
                "diamond", "makedb",
                "--in", panel[label]["protein"],
                "-d", str(tmp_prefix),
                "--threads", str(args.threads),
            ],
            logs / f"makedb_{label}.log",
        )
        tmp_dmnd = Path(f"{tmp_prefix}.dmnd")
        if code == 0 and tmp_dmnd.is_file():
            os.replace(tmp_dmnd, target)
        elif tmp_dmnd.exists():
            tmp_dmnd.unlink()
        return {"label": label, "status": "ok" if code == 0 else "failed", "seconds": sec}

    def run_blast(pair: tuple[str, str]) -> dict:
        q, t = sorted(pair)
        blast_dir, _ = pair_dirs_for(q, t, panel)
        out = blast_dir / f"{q}__{t}.tsv"
        if out.is_file() and out.stat().st_size > 0:
            return {"pair": f"{q}__{t}", "status": "cached"}
        tmp = out.with_suffix(f".tmp.{os.getpid()}")
        code, sec = run_cmd(
            [
                "diamond", "blastp",
                "-d", str(db_path_for(t, panel)),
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
        elif tmp.exists():
            tmp.unlink()
        return {
            "pair": f"{q}__{t}",
            "status": "ok" if code == 0 else "failed",
            "seconds": sec,
            "bytes": out.stat().st_size if out.is_file() else 0,
        }

    pancake_cmd = _pancake_cmd()
    cmd_env = _cmd_env()

    def run_coll(pair: tuple[str, str]) -> dict:
        q, t = sorted(pair)
        blast_dir, coll_dir = pair_dirs_for(q, t, panel)
        prefix = coll_dir / f"{q}__{t}"
        coll = Path(f"{prefix}.coll")
        info = Path(f"{prefix}.blockinfo")
        if coll.is_file() and coll.stat().st_size > 0 and info.is_file() and info.stat().st_size > 0:
            return {"pair": f"{q}__{t}", "status": "cached"}
        tmp_prefix = coll_dir / f".tmp_{q}__{t}.{os.getpid()}"
        cmd = [*pancake_cmd, "coll", "--bed", panel[q]["bed"]]
        if q != t:
            cmd += ["--bed2", panel[t]["bed"]]
        cmd += [
            "--blast-file", str(blast_dir / f"{q}__{t}.tsv"),
            "--impl", "power3", "--repeat-number", "10",
            "--coverage-report", "--depth-report",
            "--out-prefix", str(tmp_prefix),
            "-t", str(args.threads),
        ]
        code, sec = run_cmd(cmd, logs / f"coll_{q}__{t}.log", env=cmd_env)
        if code == 0:
            for ext in (".coll", ".blockinfo", ".coverage.tsv", ".depth.tsv"):
                src = Path(f"{tmp_prefix}{ext}")
                if src.is_file():
                    os.replace(src, Path(f"{prefix}{ext}"))
        else:
            for src in coll_dir.glob(f".tmp_{q}__{t}.{os.getpid()}*"):
                src.unlink(missing_ok=True)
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
                if idx % 20 == 0 or idx == len(items) or r["status"] == "failed":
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
        status["db_failed"] = [r for r in dbs if r["status"] == "failed"]
        if status["db_failed"]:
            raise SystemExit(f"DIAMOND makedb failed: {len(status['db_failed'])}")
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

    # Materialize unified symlink view (coll_view/) so spanning sees all 210 pairs in one dir
    coll_view = AVIAN_CACHE / "coll_view"
    coll_view.mkdir(parents=True, exist_ok=True)
    for q, t in pairs:
        a, b = sorted((q, t))
        _, cdir = pair_dirs_for(a, b, panel)
        for ext in (".coll", ".blockinfo"):
            src = cdir / f"{a}__{b}{ext}"
            dst = coll_view / f"{a}__{b}{ext}"
            if src.is_file():
                if dst.is_symlink() or dst.exists():
                    if dst.resolve() != src.resolve():
                        dst.unlink()
                        dst.symlink_to(src)
                else:
                    dst.symlink_to(src)

    out = BENCH / "results" / f"pairs_status_{args.stage}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
