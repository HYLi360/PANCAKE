#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Run pairwise homology + ``pancake coll`` for the Ostevik et al. (2020)
sunflower benchmark (Track 1: 6 real assemblies = 21 pairs; Track 2: 5 exact
Ostevik taxa raw genetic-map panel = 15 pairs).

Also provides ``--stage splice_harg`` to splice-align canonical H_annuus CDS
onto the H_argophyllus HargH1 V1.0 Hi-C assembly via minimap2 and build
H_argophyllus.{bed,faa}.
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
CACHE = Path(os.environ.get("SUNFLOWER_CACHE", str(_resolve_data_root() / "sunflower_ostevik2020"))).expanduser()


def pancake_env() -> dict[str, str]:
    env = dict(os.environ)
    site_pkgs = str(REPO / ".venv/lib/python3.14/site-packages")
    prev = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = f"{site_pkgs}:{REPO}" + (f":{prev}" if prev else "")
    env.setdefault("MPLCONFIGDIR", "/tmp/mpl_pancake")
    return env


def run_cmd(cmd: list[str], log: Path, env: dict[str, str] | None = None) -> tuple[int, float]:
    t0 = time.time()
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w", encoding="utf-8") as fh:
        proc = subprocess.run(cmd, cwd=REPO, stdout=fh, stderr=fh, env=env)
    return proc.returncode, round(time.time() - t0, 1)


def _resolve_panel_path(raw: str) -> str:
    p = Path(os.path.expandvars(raw.strip())).expanduser()
    if p.is_absolute():
        return str(p)
    parts = p.parts
    if parts and parts[0] == "sunflower_ostevik2020":
        override = os.environ.get("SUNFLOWER_CACHE", "").strip()
        if override:
            return str(Path(override).expanduser().joinpath(*parts[1:]))
    cand = _resolve_data_root() / p
    if cand.exists():
        return str(cand)
    repo_cand = REPO / p
    return str(repo_cand if repo_cand.exists() else cand)


def read_assembly_panel() -> dict[str, dict]:
    out: dict[str, dict] = {}
    with (BENCH / "inputs/panel_genomes.tsv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            row = dict(row)
            row["bed"] = _resolve_panel_path(row["bed"])
            row["protein"] = _resolve_panel_path(row["protein"])
            out[row["label"]] = row
    return out


def run_splice_harg(threads: int) -> int:
    raw = CACHE / "raw"
    genome_fa = raw / "ARG_hap1.reviewed.chr_assembled_NN_cont.fasta"
    cds_fna = raw / "Han_canonical_cds.fna"
    paf = raw / "Harg_cds_splice.paf"
    logs = BENCH / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    if not genome_fa.is_file():
        raise SystemExit(f"Missing HargH1 FASTA: {genome_fa}")
    if not cds_fna.is_file():
        raise SystemExit(f"Missing Han CDS FASTA: {cds_fna}")

    if not (paf.is_file() and paf.stat().st_size > 1_000_000):
        print(f"[splice_harg] Running minimap2 -x splice (-t {threads})...", flush=True)
        tmp = paf.with_suffix(".tmp")
        t0 = time.time()
        with tmp.open("w", encoding="utf-8") as out_fh, (logs / "minimap2_harg.log").open("w", encoding="utf-8") as err_fh:
            proc = subprocess.run(
                [
                    "minimap2", "-x", "splice", "-uf", "--secondary=no", "-c",
                    "-t", str(threads), str(genome_fa), str(cds_fna),
                ],
                stdout=out_fh,
                stderr=err_fh,
            )
        if proc.returncode != 0:
            raise SystemExit(f"minimap2 failed with exit code {proc.returncode}")
        tmp.replace(paf)
        print(f"[splice_harg] minimap2 done in {time.time() - t0:.1f}s ({paf.stat().st_size/1e6:.1f} MB)", flush=True)
    else:
        print(f"[splice_harg] Using cached {paf}", flush=True)

    code, sec = run_cmd(
        [sys.executable, str(BENCH / "scripts/prepare_assembly_panel.py"), "--stage", "harg"],
        logs / "prepare_harg.log",
        env=pancake_env(),
    )
    if code != 0:
        raise SystemExit(f"prepare_assembly_panel --stage harg failed (see logs/prepare_harg.log)")
    print(f"[splice_harg] Built H_argophyllus BED & translated FAA in {sec:.1f}s", flush=True)
    return 0


def run_assemblies(stage: str, threads: int, workers: int) -> int:
    panel = read_assembly_panel()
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
                "--threads", str(threads),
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
                "--threads", str(threads),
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
            "-t", str(threads),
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
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futs = {pool.submit(fn, item): item for item in items}
            for idx, fut in enumerate(as_completed(futs), start=1):
                r = fut.result()
                res.append(r)
                if idx % 5 == 0 or idx == len(items) or r["status"] == "failed":
                    print(
                        f"[{name}] {idx}/{len(items)} {r.get('pair', r.get('label'))} "
                        f"{r['status']} {r.get('seconds', '')}s",
                        flush=True,
                    )
        print(f"[{name}] done in {time.time() - t0:.1f}s", flush=True)
        return res

    print(f"[assemblies] panel={len(labels)} genomes, {len(pairs)} pairs, stage={stage}, threads={threads}, workers={workers}", flush=True)
    status: dict = {"track": "assemblies", "labels": labels, "n_pairs": len(pairs), "stage": stage}
    if stage in ("blast", "all"):
        dbs = run_phase("makedb", make_db, labels)
        if any(r["status"] == "failed" for r in dbs):
            raise SystemExit("DIAMOND makedb failed")
        blast = run_phase("blast", run_blast, pairs)
        status["blast_failed"] = [r for r in blast if r["status"] == "failed"]
        if status["blast_failed"]:
            raise SystemExit(f"DIAMOND blastp failed: {len(status['blast_failed'])}")
    if stage in ("coll", "all"):
        coll = run_phase("coll", run_coll, pairs)
        status["coll_failed"] = [r for r in coll if r["status"] == "failed"]
        if status["coll_failed"]:
            raise SystemExit(f"pancake coll failed: {len(status['coll_failed'])}")

    out = BENCH / "results" / f"pairs_status_assemblies_{stage}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
    return 0


def run_ostevik5(threads: int, workers: int) -> int:
    root = CACHE / "marker_track"
    beds_dir = root / "beds"
    blast_dir = root / "blast"
    coll_dir = root / "coll"
    coll_dir.mkdir(parents=True, exist_ok=True)
    logs = BENCH / "logs" / "ostevik5"
    logs.mkdir(parents=True, exist_ok=True)
    env = pancake_env()

    labels = sorted(p.stem for p in beds_dir.glob("*.bed"))
    pairs = list(itertools.combinations_with_replacement(labels, 2))

    def run_coll(pair: tuple[str, str]) -> dict:
        q, t = pair
        prefix = coll_dir / f"{q}__{t}"
        coll = Path(f"{prefix}.coll")
        info = Path(f"{prefix}.blockinfo")
        if coll.is_file() and coll.stat().st_size > 0 and info.is_file() and info.stat().st_size > 0:
            return {"pair": f"{q}__{t}", "status": "cached"}
        cmd = [sys.executable, "-m", "pancake.cli", "coll", "--bed", str(beds_dir / f"{q}.bed")]
        if q != t:
            cmd += ["--bed2", str(beds_dir / f"{t}.bed")]
        cmd += [
            "--blast-file", str(blast_dir / f"{q}__{t}.tsv"),
            "--impl", "power3", "--repeat-number", "10",
            "--pvalue-min", "1.0", "--grading", "50,40,25", "--mg", "25,25",
            "--coverage-report", "--depth-report",
            "--out-prefix", str(prefix),
            "-t", str(threads),
        ]
        code, sec = run_cmd(cmd, logs / f"coll_{q}__{t}.log", env=env)
        return {
            "pair": f"{q}__{t}",
            "status": "ok" if code == 0 else "failed",
            "seconds": sec,
            "bytes": coll.stat().st_size if coll.is_file() else 0,
        }

    t0 = time.time()
    res = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futs = {pool.submit(run_coll, p): p for p in pairs}
        for fut in as_completed(futs):
            res.append(fut.result())
    failed = [r for r in res if r["status"] == "failed"]
    print(f"[ostevik5] {len(pairs)} pairs done in {time.time()-t0:.1f}s, failed={len(failed)}", flush=True)
    if failed:
        raise SystemExit(f"ostevik5 coll failed: {failed}")
    out = BENCH / "results/pairs_status_ostevik5.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({"track": "ostevik5", "labels": labels, "pairs": res}, indent=2) + "\n", encoding="utf-8")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--track", choices=("assemblies", "ostevik5"), default="assemblies")
    parser.add_argument("--stage", choices=("splice_harg", "blast", "coll", "all"), default="all")
    parser.add_argument("--threads", type=int, default=int(os.environ.get("PANCAKE_THREADS", "8")))
    parser.add_argument("--workers", type=int, default=int(os.environ.get("PANCAKE_WORKERS", "2")))
    args = parser.parse_args(argv)

    if args.stage == "splice_harg":
        return run_splice_harg(args.threads)
    if args.track == "ostevik5":
        return run_ostevik5(args.threads, args.workers)
    return run_assemblies(args.stage, args.threads, args.workers)


if __name__ == "__main__":
    raise SystemExit(main())
