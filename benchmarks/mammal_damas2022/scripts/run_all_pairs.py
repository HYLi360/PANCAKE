#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Resumable, batched all-pairs DIAMOND blastp + ``pancake coll`` runner for the
34-genome Damas et al. (2022) panel (595 pairs) using ``shared_vertebrates/``.

Any pair already computed by ``eutherian_kim2017``, ``marsupial_deakin2013``,
or ``avian_damas2018`` in ``shared_vertebrates/{diamond_db,blast,coll}`` is
detected and reused automatically without recomputation.
All outputs are written atomically via ``.tmp`` -> ``os.replace``.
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
SHARED = Path(os.environ.get("SHARED_VERTEBRATES", str(_resolve_data_root() / "shared_vertebrates"))).expanduser()
PANCAKE = str(REPO / ".venv" / "bin" / "pancake")


def _resolve_panel_path(raw: str) -> str:
    p = Path(os.path.expandvars(raw.strip())).expanduser()
    if p.is_absolute():
        return str(p)
    parts = p.parts
    env_map = {
        "shared_vertebrates": "SHARED_VERTEBRATES",
        "mammal_damas2022": "MAMMAL_CACHE_ROOT",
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


def read_panel() -> dict[str, dict[str, str]]:
    out: dict[str, dict[str, str]] = {}
    with (BENCH / "inputs" / "panel_genomes.tsv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            row = dict(row)
            for col in ("bed", "protein", "gene_map"):
                if row.get(col):
                    row[col] = _resolve_panel_path(row[col])
            out[row["label"]] = row
    return out


def run_cmd(cmd: list[str], log: Path) -> tuple[int, float]:
    t0 = time.time()
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w", encoding="utf-8") as fh:
        proc = subprocess.run(cmd, cwd=REPO, stdout=fh, stderr=fh)
    return proc.returncode, round(time.time() - t0, 2)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("makedb", "blast", "coll", "all", "status"), default="all")
    parser.add_argument("--threads", type=int, default=4, help="Threads per worker process")
    parser.add_argument("--workers", type=int, default=3, help="Concurrent worker processes (threads*workers <= granted cap)")
    parser.add_argument("--batch-start", type=int, default=0, help="Start pair index for batched runs")
    parser.add_argument("--batch-size", type=int, default=0, help="Number of pairs to process (0 = all remaining)")
    args = parser.parse_args(argv)

    panel = read_panel()
    labels = sorted(panel)
    all_pairs = list(itertools.combinations_with_replacement(labels, 2))
    pairs = all_pairs[args.batch_start : args.batch_start + args.batch_size] if args.batch_size > 0 else all_pairs[args.batch_start :]

    for sub in ("diamond_db", "blast", "coll", "logs"):
        (SHARED / sub).mkdir(parents=True, exist_ok=True)
    logs = BENCH / "logs"
    logs.mkdir(parents=True, exist_ok=True)

    if args.stage == "status":
        n_db = sum(1 for sp in labels if (SHARED / "diamond_db" / f"{sp}.dmnd").is_file())
        n_bl = sum(1 for a, b in all_pairs if (SHARED / "blast" / f"{a}__{b}.tsv").is_file() and (SHARED / "blast" / f"{a}__{b}.tsv").stat().st_size > 0)
        n_co = sum(1 for a, b in all_pairs if (SHARED / "coll" / f"{a}__{b}.coll").is_file() and (SHARED / "coll" / f"{a}__{b}.blockinfo").is_file())
        print(f"panel={len(labels)} genomes ({len(all_pairs)} pairs): dmnd={n_db}/{len(labels)}, blast={n_bl}/{len(all_pairs)}, coll={n_co}/{len(all_pairs)}")
        return 0

    def make_db(label: str) -> dict:
        target = SHARED / "diamond_db" / f"{label}.dmnd"
        if target.is_file() and target.stat().st_size > 0:
            return {"label": label, "status": "cached"}
        tmp_prefix = SHARED / "diamond_db" / f"{label}.tmp.{os.getpid()}"
        code, sec = run_cmd(
            [
                "diamond", "makedb",
                "--in", panel[label]["protein"],
                "-d", str(tmp_prefix),
                "--threads", str(args.threads),
            ],
            logs / f"makedb_{label}.log",
        )
        tmp_file = Path(f"{tmp_prefix}.dmnd")
        if code == 0 and tmp_file.is_file():
            os.replace(tmp_file, target)
            return {"label": label, "status": "ok", "seconds": sec}
        tmp_file.unlink(missing_ok=True)
        return {"label": label, "status": "failed", "seconds": sec}

    def run_blast(pair: tuple[str, str]) -> dict:
        q, t = pair
        out = SHARED / "blast" / f"{q}__{t}.tsv"
        if out.is_file() and out.stat().st_size > 0:
            return {"pair": f"{q}__{t}", "status": "cached"}
        tmp = out.with_suffix(f".tmp.{os.getpid()}")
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
        if code == 0 and tmp.is_file() and tmp.stat().st_size > 0:
            os.replace(tmp, out)
            return {"pair": f"{q}__{t}", "status": "ok", "seconds": sec, "bytes": out.stat().st_size}
        tmp.unlink(missing_ok=True)
        return {"pair": f"{q}__{t}", "status": "failed", "seconds": sec}

    def run_coll(pair: tuple[str, str]) -> dict:
        q, t = pair
        prefix = SHARED / "coll" / f"{q}__{t}"
        coll = Path(f"{prefix}.coll")
        info = Path(f"{prefix}.blockinfo")
        if coll.is_file() and info.is_file() and info.stat().st_size > 0:
            return {"pair": f"{q}__{t}", "status": "cached"}
        tmp_prefix = SHARED / "coll" / f"{q}__{t}.tmp.{os.getpid()}"
        cmd = [PANCAKE, "coll", "--bed", panel[q]["bed"]]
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
        if code == 0 and Path(f"{tmp_prefix}.coll").is_file() and Path(f"{tmp_prefix}.blockinfo").is_file():
            for ext in (".coll", ".blockinfo", ".coverage.tsv", ".depth.tsv", ".summary.json"):
                src = Path(f"{tmp_prefix}{ext}")
                if src.is_file():
                    os.replace(src, Path(f"{prefix}{ext}"))
            return {"pair": f"{q}__{t}", "status": "ok", "seconds": sec, "bytes": coll.stat().st_size}
        for src in (SHARED / "coll").glob(f"{q}__{t}.tmp.{os.getpid()}*"):
            src.unlink(missing_ok=True)
        return {"pair": f"{q}__{t}", "status": "failed", "seconds": sec}

    def run_phase(name: str, fn, items: list) -> list[dict]:
        t0 = time.time()
        res: list[dict] = []
        n_cached = 0
        n_ok = 0
        n_fail = 0
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            futs = {pool.submit(fn, item): item for item in items}
            for idx, fut in enumerate(as_completed(futs), start=1):
                r = fut.result()
                res.append(r)
                if r["status"] == "cached":
                    n_cached += 1
                elif r["status"] == "ok":
                    n_ok += 1
                else:
                    n_fail += 1
                if idx % 25 == 0 or idx == len(items) or r["status"] == "failed":
                    print(
                        f"[{name}] {idx}/{len(items)} (ok={n_ok} cached={n_cached} fail={n_fail}) "
                        f"last={r.get('pair', r.get('label'))} {r['status']} {r.get('seconds', '')}s "
                        f"elapsed={time.time() - t0:.1f}s",
                        flush=True,
                    )
        print(f"[{name}] done in {time.time() - t0:.1f}s (ok={n_ok}, cached={n_cached}, fail={n_fail})", flush=True)
        return res

    print(
        f"panel={len(labels)} genomes, batch={len(pairs)}/{len(all_pairs)} pairs, "
        f"stage={args.stage}, threads={args.threads}, workers={args.workers}",
        flush=True,
    )
    status: dict = {"labels": labels, "n_pairs_total": len(all_pairs), "n_pairs_batch": len(pairs), "stage": args.stage}
    if args.stage in ("makedb", "blast", "all"):
        dbs = run_phase("makedb", make_db, labels)
        if any(r["status"] == "failed" for r in dbs):
            raise SystemExit("DIAMOND makedb failed")
    if args.stage in ("blast", "all"):
        blast = run_phase("blast", run_blast, pairs)
        status["blast_failed"] = [r for r in blast if r["status"] == "failed"]
        status["blast_cached"] = sum(1 for r in blast if r["status"] == "cached")
        status["blast_computed"] = sum(1 for r in blast if r["status"] == "ok")
        if status["blast_failed"]:
            raise SystemExit(f"DIAMOND blastp failed: {len(status['blast_failed'])}")
    if args.stage in ("coll", "all"):
        coll = run_phase("coll", run_coll, pairs)
        status["coll_failed"] = [r for r in coll if r["status"] == "failed"]
        status["coll_cached"] = sum(1 for r in coll if r["status"] == "cached")
        status["coll_computed"] = sum(1 for r in coll if r["status"] == "ok")
        if status["coll_failed"]:
            raise SystemExit(f"pancake coll failed: {len(status['coll_failed'])}")

    out = BENCH / "results" / f"pairs_status_{args.stage}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
