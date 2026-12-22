#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""End-to-end determinism verification across the full pure-CLI PANCAKE chain:

    pancake diamond (workers=2, threads_per_worker=4, multi-threaded -t > 1)
    -> pancake coll (all pairs)
    -> pancake multigenome (frozen backbone defaults)
    -> pancake kar-bridge (frozen contiguous defaults + spanning)

Runs two completely independent fresh replicates into separate directories on
2 representative panels (rosaceae_jung2012 4g and grass_murat2010 4g) and
compares byte-level SHA-256 checksums at every stage.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import os
import shutil
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Any

BENCH_ROOT = Path(__file__).resolve().parents[1]
REPO = next(
    (p for p in (BENCH_ROOT, *BENCH_ROOT.parents) if (p / "pyproject.toml").is_file()),
    BENCH_ROOT.parent,
)
PANCAKE = str(REPO / ".venv/bin/pancake")
def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return REPO / "data/_cache/pancake_benchmarks"


def _resolve_panel_path(raw: str, data_root: Path) -> Path:
    p = Path(os.path.expandvars(raw.strip())).expanduser()
    if p.is_absolute():
        return p
    cand = data_root / p
    if cand.exists():
        return cand.resolve()
    repo_cand = REPO / p
    if repo_cand.exists():
        return repo_cand.resolve()
    return cand


EXT_ROOT = _resolve_data_root()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_sorted_lines(path: Path) -> str:
    """Line-order-invariant hash (distinguishes multithreaded DIAMOND emit order from content diff)."""
    lines = sorted(path.read_bytes().splitlines())
    return hashlib.sha256(b"\n".join(lines)).hexdigest()


def _run(cmd: list[str]) -> float:
    t0 = time.time()
    proc = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{proc.stdout[-2000:]}\nSTDERR:\n{proc.stderr[-2000:]}"
        )
    return round(time.time() - t0, 2)


def _panel_inputs(panel_name: str) -> dict[str, Any]:
    if panel_name == "rosaceae_jung2012":
        bench = BENCH_ROOT / "rosaceae_jung2012"
        proteins: dict[str, Path] = {}
        beds: dict[str, Path] = {}
        with (bench / "inputs/panel_genomes.tsv").open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                lbl = row["label"].strip()
                proteins[lbl] = (REPO / row["protein"]).resolve()
                beds[lbl] = (REPO / row["bed"]).resolve()
        return {
            "proteins": proteins,
            "beds": beds,
            "tree": (bench / "inputs/tree.nwk").resolve(),
            "ploidy": (bench / "inputs/ploidy.tsv").resolve(),
        }
    if panel_name == "grass_murat2010":
        bench = BENCH_ROOT / "grass_murat2010"
        proteins = {}
        beds = {}
        with (bench / "inputs/panel_genomes.tsv").open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row.get("role") != "core_grass":
                    continue
                lbl = row["label"].strip()
                proteins[lbl] = _resolve_panel_path(row["protein"], EXT_ROOT)
                beds[lbl] = _resolve_panel_path(row["bed"], EXT_ROOT)
        missing = [str(p) for p in (*proteins.values(), *beds.values()) if not p.is_file()]
        if missing:
            raise SystemExit(
                f"Missing external grass_murat2010 input(s): {missing[:3]}. "
                "Pass --data-root or set PANCAKE_DATA_ROOT (or PANCAKE_EXTERNAL_ROOT) to your local pancake_benchmarks directory."
            )
        return {
            "proteins": proteins,
            "beds": beds,
            "tree": (bench / "inputs/tree_4grass.nwk").resolve(),
            "ploidy": (bench / "inputs/ploidy_4grass.tsv").resolve(),
        }
    raise ValueError(f"unsupported panel: {panel_name}")


def run_one_replicate(
    panel_name: str,
    spec: dict[str, Any],
    work_root: Path,
    *,
    workers: int = 2,
    threads_per_worker: int = 4,
) -> dict[str, Any]:
    if work_root.exists():
        shutil.rmtree(work_root)
    blast_dir = work_root / "blast"
    coll_dir = work_root / "coll"
    mg_dir = work_root / "multigenome"
    kar_dir = work_root / "kar"
    for d in (blast_dir, coll_dir, mg_dir, kar_dir):
        d.mkdir(parents=True, exist_ok=True)

    labels = sorted(spec["proteins"])
    pairs = list(itertools.combinations_with_replacement(labels, 2))
    timings: dict[str, float] = {}

    # 1. Multi-threaded DIAMOND via `pancake diamond`
    dmnd_cmd = [PANCAKE, "diamond"]
    for lbl in labels:
        dmnd_cmd.extend(["--protein", f"{lbl}={spec['proteins'][lbl]}"])
    dmnd_cmd.extend(
        [
            "--tree", str(spec["tree"]),
            "--ploidy", str(spec["ploidy"]),
            "--workers", str(workers),
            "--threads-per-worker", str(threads_per_worker),
            "--overwrite",
            "--out-dir", str(blast_dir),
        ]
    )
    timings["diamond_sec"] = _run(dmnd_cmd)

    # 2. Pairwise `pancake coll`
    t0 = time.time()
    for a, b in pairs:
        b_ab = blast_dir / f"{a}__{b}.tsv"
        b_ba = blast_dir / f"{b}__{a}.tsv"
        if b_ab.is_file():
            blast_f, g1, g2 = b_ab, a, b
        elif b_ba.is_file():
            blast_f, g1, g2 = b_ba, b, a
        else:
            raise FileNotFoundError(f"missing blast output for ({a}, {b}) in {blast_dir}")
        coll_cmd = [
            PANCAKE,
            "coll",
            "--bed", str(spec["beds"][g1]),
            "--blast-file", str(blast_f),
            "--out-prefix", str(coll_dir / f"{g1}__{g2}"),
        ]
        if g1 != g2:
            coll_cmd.extend(["--bed2", str(spec["beds"][g2])])
        _run(coll_cmd)
    timings["coll_sec"] = round(time.time() - t0, 2)

    # 3. `pancake multigenome` (pure defaults)
    mg_cmd = [PANCAKE, "multigenome"]
    for lbl in labels:
        mg_cmd.extend(["--bed", f"{lbl}={spec['beds'][lbl]}"])
    mg_cmd.extend(
        [
            "--coll-dir", str(coll_dir),
            "--tree", str(spec["tree"]),
            "--ploidy", str(spec["ploidy"]),
            "--out", str(mg_dir),
        ]
    )
    timings["multigenome_sec"] = _run(mg_cmd)

    # 4. `pancake kar-bridge` (pure defaults: contiguous + spanning)
    kar_cmd = [
        PANCAKE,
        "kar-bridge",
        "--run-dir", str(mg_dir),
        "--tree", str(spec["tree"]),
        "--ploidy", str(spec["ploidy"]),
        "--spanning-coll-dir", str(coll_dir),
        "--out", str(kar_dir),
    ]
    timings["kar_bridge_sec"] = _run(kar_cmd)
    return {"root": work_root.relative_to(work_root.parents[1]).as_posix(), "timings": timings}


def compare_replicates(r1: Path, r2: Path) -> dict[str, Any]:
    def _cmp_dir(sub: str, pattern: str, *, check_sorted: bool = False) -> dict[str, Any]:
        f1 = sorted((r1 / sub).glob(pattern))
        f2 = sorted((r2 / sub).glob(pattern))
        names1 = [p.name for p in f1]
        names2 = [p.name for p in f2]
        exact_mismatches = []
        content_mismatches = []
        hashes = {}
        for p1, p2 in zip(f1, f2):
            if p1.name != p2.name:
                exact_mismatches.append(f"{p1.name}!={p2.name}")
                continue
            h1, h2 = sha256_file(p1), sha256_file(p2)
            hashes[p1.name] = h1[:16]
            if h1 != h2:
                exact_mismatches.append(p1.name)
                if check_sorted and sha256_sorted_lines(p1) != sha256_sorted_lines(p2):
                    content_mismatches.append(p1.name)
        res = {
            "n_files": len(f1),
            "names_equal": names1 == names2,
            "byte_identical": (names1 == names2) and len(exact_mismatches) == 0,
            "exact_mismatches": exact_mismatches,
        }
        if check_sorted:
            res["line_set_identical"] = (names1 == names2) and len(content_mismatches) == 0
            res["content_mismatches"] = content_mismatches
        return res

    # Compare kar-bridge outputs cleanly (strip path-dependent run_dir/dataset strings only if needed)
    kar_files = [
        "multigenome.ancestors_by_node.tsv",
        "multigenome.events_by_branch.tsv",
        "msu_map.tsv",
        "adjacency_conflicts.tsv",
    ]
    kar_cmp = {}
    for fn in kar_files:
        p1, p2 = r1 / "kar" / fn, r2 / "kar" / fn
        h1, h2 = sha256_file(p1), sha256_file(p2)
        kar_cmp[fn] = {"byte_identical": h1 == h2, "sha256_rep1": h1[:16], "sha256_rep2": h2[:16]}

    # Also compare karyotype_evolution.json byte-for-byte (ignoring only absolute path strings if present)
    j1_raw = (r1 / "kar/karyotype_evolution.json").read_bytes()
    j2_raw = (r2 / "kar/karyotype_evolution.json").read_bytes()
    j1_norm = json.loads(j1_raw.decode("utf-8"))
    j2_norm = json.loads(j2_raw.decode("utf-8"))
    kar_cmp["karyotype_evolution.json"] = {
        "byte_identical": j1_raw == j2_raw,
        "structural_json_equal": (
            j1_norm["nodes"] == j2_norm["nodes"]
            and j1_norm["branches"] == j2_norm["branches"]
            and j1_norm["msus"] == j2_norm["msus"]
        ),
        "sha256_rep1": hashlib.sha256(j1_raw).hexdigest()[:16],
        "sha256_rep2": hashlib.sha256(j2_raw).hexdigest()[:16],
    }

    mg_files = ["atoms.tsv", "adjacency_plain/extremity_transitions.tsv"]
    mg_cmp = {}
    for fn in mg_files:
        p1, p2 = r1 / "multigenome" / fn, r2 / "multigenome" / fn
        h1, h2 = sha256_file(p1), sha256_file(p2)
        mg_cmp[fn] = {"byte_identical": h1 == h2, "sha256_rep1": h1[:16], "sha256_rep2": h2[:16]}

    return {
        "blast_tsv": _cmp_dir("blast", "*.tsv", check_sorted=True),
        "coll": _cmp_dir("coll", "*.coll"),
        "blockinfo": _cmp_dir("coll", "*.blockinfo"),
        "multigenome": mg_cmp,
        "kar_bridge": kar_cmp,
    }


def main(argv: list[str] | None = None) -> int:
    global EXT_ROOT
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--panels",
        nargs="+",
        default=["rosaceae_jung2012", "grass_murat2010"],
    )
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--threads-per-worker", type=int, default=4)
    parser.add_argument(
        "--work-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "pancake_e2e_determinism",
    )
    parser.add_argument("--data-root", type=Path, default=None, help="External benchmark data root (overrides PANCAKE_DATA_ROOT).")
    args = parser.parse_args(argv)
    if args.data_root is not None:
        EXT_ROOT = args.data_root.expanduser()
        os.environ["PANCAKE_DATA_ROOT"] = str(EXT_ROOT)

    summary: dict[str, Any] = {
        "workers": args.workers,
        "threads_per_worker": args.threads_per_worker,
        "panels": {},
    }
    for pname in args.panels:
        print(f"=== End-to-end determinism: {pname} (w={args.workers} x t={args.threads_per_worker}) ===", flush=True)
        spec = _panel_inputs(pname)
        r1_dir = args.work_dir / pname / "rep1"
        r2_dir = args.work_dir / pname / "rep2"
        rep1 = run_one_replicate(
            pname, spec, r1_dir, workers=args.workers, threads_per_worker=args.threads_per_worker
        )
        rep2 = run_one_replicate(
            pname, spec, r2_dir, workers=args.workers, threads_per_worker=args.threads_per_worker
        )
        cmp_res = compare_replicates(r1_dir, r2_dir)
        summary["panels"][pname] = {"rep1": rep1, "rep2": rep2, "comparison": cmp_res}
        print(json.dumps(cmp_res, indent=2), flush=True)

    out_path = BENCH_ROOT / "results" / "e2e_determinism_report.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
