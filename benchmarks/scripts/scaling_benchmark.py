#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""End-to-End Wall-Clock & Peak RSS Scaling Benchmark (N = 4..34 genomes).

Combines:
1. Live ``/usr/bin/time -v`` measurements on this host (CPU model, cores, RAM
   recorded automatically) for:
   - PANCAKE ``diamond`` (target-batched 4-col, 4w x 4t = 16 threads) + ``coll``
     on N=4 panels (``rosaceae_jung2012``, ``grass_murat2010``);
   - PANCAKE ``multigenome`` (frozen backbone + orthology_quota) + ``kar-bridge``
     (contiguous CLSB + spanning) across N = 4, 4, 6, 10, 10, 20, 21, plus live
     ``kar-bridge`` on N = 34 (``brassicaceae_jiang2025``, ``mammal_damas2022``);
   - AGORA 3.1 live Peak RSS probes (``rosaceae`` N=4, ``marsupial`` N=10).
2. Same-machine recorded timing & RSS records (exact provenance tagged on every
   cell) for:
   - All 9 OrthoFinder 3.1.5 + AGORA 3.1 full-panel runs (``run_status.json``);
   - Same-machine 16-thread ``Arch A`` DIAMOND + ``coll`` + ``multigenome``
     Peak RSS from ``experiments/diamond_sparse_eval/`` (``grass5`` N=5,
     ``vert10`` N=10, ``avian`` N=20, ``eutherian`` N=21, ``mammal`` N=8/16/25/34
     full 595p and sparse ``clade_hub`` 88p/125p).
3. Empirical log-log power-law scaling fits (``Wall ~ N^alpha``, ``RSS ~ N^beta``).

Writes ``results/scaling_report.json`` under the benchmarks root.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

BENCH_ROOT = Path(__file__).resolve().parents[1]
REPO = next(
    (p for p in (BENCH_ROOT, *BENCH_ROOT.parents) if (p / "pyproject.toml").is_file()),
    BENCH_ROOT.parent,
)
def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return REPO / "data/_cache/pancake_benchmarks"


EXT_ROOT = _resolve_data_root()
SHARED_VERT = Path(os.environ.get("SHARED_VERTEBRATES", str(EXT_ROOT / "shared_vertebrates")))
PANCAKE_CLI = REPO / ".venv/bin/pancake"
WORK_ROOT = Path(
    os.environ.get("SCALING_BENCHMARK_WORK_ROOT")
    or os.environ.get("T11_SCALING_WORK")
    or Path(tempfile.gettempdir()) / "pancake_scaling_work"
)
REPORT_PATH = BENCH_ROOT / "results" / "scaling_report.json"

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.sim.tree import TreeNode  # noqa: E402


# ---------------------------------------------------------------------------
# /usr/bin/time -v harness & host telemetry
# ---------------------------------------------------------------------------

def _host_info() -> dict[str, Any]:
    cpu_model = platform.processor() or "unknown"
    try:
        for line in Path("/proc/cpuinfo").read_text(encoding="utf-8").splitlines():
            if line.startswith("model name"):
                cpu_model = line.split(":", 1)[1].strip()
                break
    except OSError:
        pass
    mem_gib = None
    try:
        for line in Path("/proc/meminfo").read_text(encoding="utf-8").splitlines():
            if line.startswith("MemTotal:"):
                kb = int(line.split()[1])
                mem_gib = round(kb / (1024.0 * 1024.0), 1)
                break
    except OSError:
        pass
    return {
        "cpu_model": cpu_model,
        "logical_cpus": os.cpu_count(),
        "ram_gib": mem_gib,
        "os": platform.platform(),
        "python": platform.python_version(),
    }


STEP_CACHE_PATH = WORK_ROOT / "step_cache.json"
_STEP_CACHE: dict[str, Any] = {}


def _load_step_cache() -> None:
    if STEP_CACHE_PATH.is_file():
        _STEP_CACHE.update(json.loads(STEP_CACHE_PATH.read_text(encoding="utf-8")))


def _save_step_cache() -> None:
    STEP_CACHE_PATH.parent.mkdir(parents=True, exist_ok=True)
    STEP_CACHE_PATH.write_text(json.dumps(_STEP_CACHE, indent=2) + "\n", encoding="utf-8")


def run_timed(cmd: list[str], cwd: Path | None = None, label: str = "", cache_key: str | None = None) -> dict[str, Any]:
    """Run ``cmd`` under ``/usr/bin/time -v`` and return wall_s, user_s, sys_s, peak_rss_mib."""
    key = cache_key or label
    if key and key in _STEP_CACHE:
        rec = dict(_STEP_CACHE[key])
        print(f"  [CACHED] {label:42s} wall={rec['wall_s']:7.2f}s  peak_rss={str(rec['peak_rss_mib']):>7s} MiB", flush=True)
        return rec
    t0 = time.perf_counter()
    proc = subprocess.run(
        ["/usr/bin/time", "-v", *cmd],
        cwd=str(cwd or REPO),
        capture_output=True,
        text=True,
    )
    wall = round(time.perf_counter() - t0, 3)
    stderr = proc.stderr
    rss_kb: int | None = None
    user_s: float | None = None
    sys_s: float | None = None
    m = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", stderr)
    if m:
        rss_kb = int(m.group(1))
    m_u = re.search(r"User time \(seconds\):\s*([0-9.]+)", stderr)
    if m_u:
        user_s = float(m_u.group(1))
    m_s = re.search(r"System time \(seconds\):\s*([0-9.]+)", stderr)
    if m_s:
        sys_s = float(m_s.group(1))
    if proc.returncode != 0:
        tail = "\n".join((proc.stdout + "\n" + stderr).splitlines()[-30:])
        raise RuntimeError(f"Command failed ({label}, rc={proc.returncode}):\n{tail}")
    rss_mib = round(rss_kb / 1024.0, 1) if rss_kb is not None else None
    print(f"  [TIME-V] {label:42s} wall={wall:7.2f}s  peak_rss={str(rss_mib):>7s} MiB", flush=True)
    rec = {
        "wall_s": wall,
        "user_s": user_s,
        "sys_s": sys_s,
        "peak_rss_mib": rss_mib,
        "peak_rss_gib": round(rss_mib / 1024.0, 3) if rss_mib is not None else None,
        "provenance": "measured_time_v_live",
    }
    if key:
        _STEP_CACHE[key] = rec
        _save_step_cache()
    return rec


def _tree_leaves(tree_path: Path) -> list[str]:
    root = TreeNode.from_newick(tree_path.read_text(encoding="utf-8").strip()).ensure_node_names()
    out: list[str] = []

    def _w(nd: TreeNode) -> None:
        if nd.is_leaf():
            out.append(nd.name)
        for ch in nd.children:
            _w(ch)

    _w(root)
    return out


def _power_law_fit(xs: list[float], ys: list[float]) -> dict[str, Any]:
    """Fit y = c * x^exponent in log-log space."""
    pts = [(x, y) for x, y in zip(xs, ys) if x > 0 and y > 0]
    if len(pts) < 2:
        return {"exponent": None, "r2": None, "n_points": len(pts)}
    lx = [math.log(x) for x, _ in pts]
    ly = [math.log(y) for _, y in pts]
    mx = sum(lx) / len(lx)
    my = sum(ly) / len(ly)
    sxx = sum((a - mx) ** 2 for a in lx)
    sxy = sum((a - mx) * (b - my) for a, b in zip(lx, ly))
    syy = sum((b - my) ** 2 for b in ly)
    slope = sxy / sxx if sxx > 0 else 0.0
    intercept = my - slope * mx
    r2 = (sxy ** 2 / (sxx * syy)) if (sxx > 0 and syy > 0) else 1.0
    return {
        "exponent": round(slope, 3),
        "coeff": round(math.exp(intercept), 4),
        "r2": round(r2, 4),
        "n_points": len(pts),
    }


# ---------------------------------------------------------------------------
# Live PANCAKE measurements across N = 4..34
# ---------------------------------------------------------------------------

def measure_pancake_e2e_n4() -> dict[str, Any]:
    """Live /usr/bin/time -v E2E (diamond 4w x 4t 4-col -> coll -> multigenome -> kar-bridge) on N=4 panels."""
    out: dict[str, Any] = {}
    panels = [
        (
            "rosaceae_jung2012",
            REPO / "data/_cache/rosaceae_jung2012/agora/orthofinder/proteomes",
            REPO / "data/_cache/rosaceae_jung2012/beds",
            BENCH_ROOT / "rosaceae_jung2012/inputs/tree.nwk",
            None,
        ),
        (
            "grass_murat2010",
            EXT_ROOT / "grass_murat2010/agora/orthofinder_4grass/proteomes",
            EXT_ROOT / "grass_murat2010/beds",
            BENCH_ROOT / "grass_murat2010/inputs/tree_4grass.nwk",
            None,
        ),
    ]
    for name, prot_dir, beds_dir, tree_p, ploidy_p in panels:
        leaves = _tree_leaves(tree_p)
        wdir = WORK_ROOT / f"e2e_{name}"
        if wdir.exists():
            shutil.rmtree(wdir)
        wdir.mkdir(parents=True, exist_ok=True)
        # Prepare clean protein dir containing only panel leaves as <sp>.fa
        pdir = wdir / "proteins"
        bdir = wdir / "beds"
        pdir.mkdir()
        bdir.mkdir()
        for sp in leaves:
            cand = None
            for ext in (".fa", ".faa", ".fasta", ".pep.fa"):
                c = prot_dir / f"{sp}{ext}"
                if c.is_file():
                    cand = c
                    break
            assert cand is not None, f"Missing proteome for {sp} in {prot_dir}"
            os.symlink(cand, pdir / f"{sp}.fa")
            os.symlink(beds_dir / f"{sp}.bed", bdir / f"{sp}.bed")

        # 1. pancake pairs
        pairs_tsv = wdir / "pairs.tsv"
        subprocess.run(
            [str(PANCAKE_CLI), "pairs", "--beds-dir", str(bdir), "--strategy", "full", "--out", str(pairs_tsv)],
            check=True, capture_output=True, text=True,
        )
        # 2. pancake diamond (CLI default: target-batched 4-col, --preset fast --has-wgd -> -k 10, 4w x 4t = 16t)
        blast_dir = wdir / "blast"
        t_dmnd = run_timed(
            [
                str(PANCAKE_CLI), "diamond",
                "--proteins-dir", str(pdir),
                "--pairs", str(pairs_tsv),
                "--out-dir", str(blast_dir),
                "--preset", "fast",
                "--has-wgd",
                "--workers", "4",
                "--threads-per-worker", "4",
            ],
            label=f"{name} diamond(ArchA 4w4t fast+wgd)",
        )
        # 3. pancake coll CLI across all pairs (parallel 8w power3)
        coll_dir = wdir / "coll"
        coll_dir.mkdir()
        coll_script = wdir / "run_coll_batch.py"
        coll_script.write_text(
            f"""
import csv, subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

cli = {str(PANCAKE_CLI)!r}
bdir = Path({str(bdir)!r})
blast_dir = Path({str(blast_dir)!r})
coll_dir = Path({str(coll_dir)!r})
pairs = []
with Path({str(pairs_tsv)!r}).open() as fh:
    for r in csv.DictReader(fh, delimiter='\\t'):
        a = r.get('genome1') or r.get('genome_a') or r.get('query') or list(r.values())[0]
        b = r.get('genome2') or r.get('genome_b') or r.get('target') or list(r.values())[1]
        pairs.append((a, b))

def _one(ab):
    a, b = ab
    blast_p = blast_dir / f"{{a}}__{{b}}.tsv"
    if not blast_p.is_file():
        blast_p = blast_dir / f"{{b}}__{{a}}.tsv"
    cmd = [
        cli, "coll",
        "--bed", str(bdir / f"{{a}}.bed"),
        "--bed2", str(bdir / f"{{b}}.bed"),
        "--blast-file", str(blast_p),
        "--impl", "power3",
        "--repeat-number", "10",
        "--out-prefix", str(coll_dir / f"{{a}}__{{b}}"),
    ]
    subprocess.run(cmd, check=True, capture_output=True, text=True)

with ThreadPoolExecutor(max_workers=8) as ex:
    list(ex.map(_one, pairs))
""",
            encoding="utf-8",
        )
        t_coll = run_timed(
            [str(REPO / ".venv/bin/python"), str(coll_script)],
            label=f"{name} coll(8w power3)",
        )
        out[name] = {"diamond_16t": t_dmnd, "coll_8w": t_coll}
    return out


def measure_pancake_mg_and_contiguous() -> dict[str, Any]:
    """Live /usr/bin/time -v for pancake multigenome + kar-bridge across N = 4..34."""
    specs = [
        # (bench, N, n_pairs, beds_dir, coll_dir, tree_p, existing_mg_dir_or_None, run_mg_live)
        ("rosaceae_jung2012", 4, 10, REPO / "data/_cache/rosaceae_jung2012/beds", REPO / "data/_cache/rosaceae_jung2012/coll", BENCH_ROOT / "rosaceae_jung2012/inputs/tree.nwk", None, True),
        ("grass_murat2010", 4, 10, EXT_ROOT / "grass_murat2010/beds", EXT_ROOT / "grass_murat2010/coll", BENCH_ROOT / "grass_murat2010/inputs/tree_4grass.nwk", None, True),
        ("sunflower_ostevik2020", 6, 21, EXT_ROOT / "sunflower_ostevik2020/beds", EXT_ROOT / "sunflower_ostevik2020/coll", BENCH_ROOT / "sunflower_ostevik2020/inputs/tree_assemblies.nwk", None, True),
        ("marsupial_deakin2013", 10, 55, SHARED_VERT / "beds", EXT_ROOT / "marsupial_deakin2013/coll", BENCH_ROOT / "marsupial_deakin2013/inputs/tree.nwk", None, True),
        ("legume_ren2019", 10, 55, REPO / "data/_cache/legume_ren2019/beds", REPO / "data/_cache/legume_ren2019/coll", BENCH_ROOT / "legume_ren2019/inputs/tree.nwk", None, True),
        ("avian_damas2018", 20, 210, EXT_ROOT / "avian_damas2018/beds", EXT_ROOT / "avian_damas2018/coll_view", BENCH_ROOT / "avian_damas2018/inputs/tree.nwk", None, True),
        ("eutherian_kim2017", 21, 231, SHARED_VERT / "beds", SHARED_VERT / "coll", BENCH_ROOT / "eutherian_kim2017/inputs/tree.nwk", None, True),
        ("brassicaceae_jiang2025", 34, 595, REPO / "data/_cache/brassicaceae_jiang2025/expanded34/beds_dedup", REPO / "data/_cache/brassicaceae_jiang2025/expanded34/coll_dedup", BENCH_ROOT / "brassicaceae_jiang2025/inputs/tree_expanded34_nuclear.nwk", REPO / "data/_cache/brassicaceae_jiang2025/multigenome_k8_expanded34_orthquota_v3", True),
        ("mammal_damas2022_full", 34, 595, SHARED_VERT / "beds", SHARED_VERT / "coll", BENCH_ROOT / "mammal_damas2022/inputs/tree.nwk", EXT_ROOT / "mammal_damas2022/cache/multigenome_full_k8_orthquota", False),
        ("mammal_damas2022_sparse_clade_hub", 34, 125, SHARED_VERT / "beds", SHARED_VERT / "coll", BENCH_ROOT / "mammal_damas2022/inputs/tree.nwk", EXT_ROOT / "mammal_damas2022/cache/multigenome_full_sparse_clade_hub_k8_orthquota", False),
    ]
    results: dict[str, Any] = {}
    for name, n_g, n_p, beds_dir, coll_dir, tree_p, cached_mg, run_mg_live in specs:
        leaves = _tree_leaves(tree_p)
        wdir = WORK_ROOT / f"mg_{name}"
        mg_label = f"{name} multigenome(N={n_g})"
        kb_label = f"{name} kar-bridge(N={n_g})"
        if mg_label in _STEP_CACHE and kb_label in _STEP_CACHE:
            results[name] = {
                "n_genomes": n_g,
                "n_pairs": n_p,
                "multigenome": dict(_STEP_CACHE[mg_label]),
                "contiguous_kar_bridge": dict(_STEP_CACHE[kb_label]),
            }
            print(f"  [CACHED] {mg_label:42s} wall={_STEP_CACHE[mg_label]['wall_s']:7.2f}s  peak_rss={_STEP_CACHE[mg_label]['peak_rss_mib']:7.1f} MiB", flush=True)
            print(f"  [CACHED] {kb_label:42s} wall={_STEP_CACHE[kb_label]['wall_s']:7.2f}s  peak_rss={_STEP_CACHE[kb_label]['peak_rss_mib']:7.1f} MiB", flush=True)
            continue
        if wdir.exists():
            shutil.rmtree(wdir)
        wdir.mkdir(parents=True, exist_ok=True)
        # Subset beds dir so multigenome only loads panel genomes (important for shared_vertebrates!)
        sub_beds = wdir / "beds"
        sub_beds.mkdir()
        for sp in leaves:
            bp = beds_dir / f"{sp}.bed"
            if not bp.is_file() and (SHARED_VERT / "beds" / f"{sp}.bed").is_file():
                bp = SHARED_VERT / "beds" / f"{sp}.bed"
            if not bp.is_file() and (EXT_ROOT / name / "beds" / f"{sp}.bed").is_file():
                bp = EXT_ROOT / name / "beds" / f"{sp}.bed"
            assert bp.is_file(), f"Missing BED {bp} for {name}"
            os.symlink(bp, sub_beds / f"{sp}.bed")

        mg_out = wdir / "multigenome"
        t_mg: dict[str, Any] | None = None
        if run_mg_live:
            cdir = coll_dir
            if cdir.is_dir():
                t_mg = run_timed(
                    [
                        str(PANCAKE_CLI), "multigenome",
                        "--beds-dir", str(sub_beds),
                        "--coll-dir", str(cdir),
                        "--tree", str(tree_p),
                        "--scale", "8",
                        "--block-filter", "orthology_quota",
                        "--cut-rule", "backbone",
                        "--out", str(mg_out),
                    ],
                    label=f"{name} multigenome(N={n_g})",
                )
            else:
                mg_out = cached_mg  # type: ignore[assignment]
        else:
            mg_out = cached_mg  # type: ignore[assignment]

        # Run kar-bridge (contiguous) live via /usr/bin/time -v
        kb_out = wdir / "kar_bridge"
        kb_cmd = [
            str(PANCAKE_CLI), "kar-bridge",
            "--run-dir", str(mg_out),
            "--tree-newick", str(tree_p),
            "--skeleton", "contiguous",
            "--min-msu-columns", "120",
            "--out", str(kb_out),
        ]
        if coll_dir.is_dir():
            kb_cmd.extend(["--spanning-coll-dir", str(coll_dir)])
        t_kb = run_timed(kb_cmd, label=f"{name} kar-bridge(N={n_g})")
        results[name] = {
            "n_genomes": n_g,
            "n_pairs": n_p,
            "multigenome": t_mg,
            "contiguous_kar_bridge": t_kb,
        }
    return results


def measure_agora_rss_probes() -> dict[str, Any]:
    """Live /usr/bin/time -v Peak RSS probes for AGORA 3.1 on N=4 (rosaceae) and N=10 (marsupial)."""
    probes = [
        (
            "rosaceae_jung2012",
            "plants",
            REPO / "data/_cache/rosaceae_jung2012/agora/input4_of/Species.nwk",
            str(REPO / "data/_cache/rosaceae_jung2012/agora/input4_of/orthologyGroups/orthologyGroups.%s.list"),
            str(REPO / "data/_cache/rosaceae_jung2012/agora/input4_of/genes/genes.%s.list"),
        ),
        (
            "marsupial_deakin2013",
            "vertebrates",
            EXT_ROOT / "marsupial_deakin2013/agora/input_10g_of/Species.nwk",
            str(EXT_ROOT / "marsupial_deakin2013/agora/input_10g_of/orthologyGroups/orthologyGroups.%s.list"),
            str(EXT_ROOT / "marsupial_deakin2013/agora/input_10g_of/genes/genes.%s.list"),
        ),
    ]
    out: dict[str, Any] = {}
    for name, wf, sp_nwk, og_pat, g_pat in probes:
        wdir = WORK_ROOT / f"agora_{name}"
        if wdir.exists():
            shutil.rmtree(wdir)
        wdir.mkdir(parents=True, exist_ok=True)
        out[name] = run_timed(
            [
                "micromamba", "run", "-n", "agora",
                f"agora-{wf}.py",
                str(sp_nwk), og_pat, g_pat,
                f"-workingDir={wdir}",
                "-nbThreads=8",
            ],
            label=f"AGORA-{wf} {name} (8t)",
        )
    return out


# ---------------------------------------------------------------------------
# Assemble full N = 4..34 scaling table
# ---------------------------------------------------------------------------

def main(argv: list[str] | None = None) -> None:
    global EXT_ROOT, SHARED_VERT
    parser = argparse.ArgumentParser(description="End-to-End Wall-Clock & Peak RSS Scaling Benchmark")
    parser.add_argument("--data-root", type=Path, default=None, help="External benchmark data root (overrides PANCAKE_DATA_ROOT).")
    args = parser.parse_args(argv)
    if args.data_root is not None:
        EXT_ROOT = args.data_root.expanduser()
        os.environ["PANCAKE_DATA_ROOT"] = str(EXT_ROOT)
        SHARED_VERT = Path(os.environ.get("SHARED_VERTEBRATES", str(EXT_ROOT / "shared_vertebrates")))
    if not EXT_ROOT.is_dir():
        raise SystemExit(
            f"Missing external benchmark data root: {EXT_ROOT}. "
            "Pass --data-root or set PANCAKE_DATA_ROOT (or PANCAKE_EXTERNAL_ROOT) to your local pancake_benchmarks directory."
        )
    _load_step_cache()
    print("=== Scaling Benchmark (N = 4..34) ===", flush=True)
    host = _host_info()
    print(f"Host: {host['cpu_model']} ({host['logical_cpus']} logical CPUs, {host['ram_gib']} GiB RAM)\n", flush=True)

    e2e_n4 = measure_pancake_e2e_n4()
    mg_kb = measure_pancake_mg_and_contiguous()
    agora_rss = measure_agora_rss_probes()

    # Load same-machine recorded OrthoFinder + AGORA timings from run_status.json
    of_paths = {
        "rosaceae_jung2012": (REPO / "data/_cache/rosaceae_jung2012/agora/orthofinder/run_status.json", REPO / "data/_cache/rosaceae_jung2012/agora/of_plants_4g_rep1/run_status.json"),
        "grass_murat2010": (EXT_ROOT / "grass_murat2010/agora/orthofinder_4grass/run_status.json", EXT_ROOT / "grass_murat2010/agora/of_plants_4grass_rep1/run_status.json"),
        "sunflower_ostevik2020": (EXT_ROOT / "sunflower_ostevik2020/agora/orthofinder_6g/run_status.json", EXT_ROOT / "sunflower_ostevik2020/agora/of_plants_6g_rep1/run_status.json"),
        "marsupial_deakin2013": (EXT_ROOT / "marsupial_deakin2013/agora/orthofinder_10g/run_status.json", EXT_ROOT / "marsupial_deakin2013/agora/of_vertebrates_10g_rep1/run_status.json"),
        "legume_ren2019": (REPO / "data/_cache/legume_ren2019/agora/orthofinder_10g/run_status.json", REPO / "data/_cache/legume_ren2019/agora/of_plants_10g_rep1/run_status.json"),
        "avian_damas2018": (EXT_ROOT / "avian_damas2018/agora/orthofinder_full/run_status.json", EXT_ROOT / "avian_damas2018/agora/of_vertebrates_full_rep1/run_status.json"),
        "eutherian_kim2017": (EXT_ROOT / "eutherian_kim2017/agora/orthofinder_21g/run_status.json", EXT_ROOT / "eutherian_kim2017/agora/of_vertebrates_21g_rep1/run_status.json"),
        "brassicaceae_jiang2025": (REPO / "data/_cache/brassicaceae_jiang2025/agora/orthofinder_expanded34/run_status.json", REPO / "data/_cache/brassicaceae_jiang2025/agora/of_plants_expanded34_rep1/run_status.json"),
        "mammal_damas2022": (EXT_ROOT / "mammal_damas2022/agora/orthofinder_full/run_status.json", EXT_ROOT / "mammal_damas2022/agora/of_vertebrates_full_rep1/run_status.json"),
    }
    of_agora_recorded: dict[str, Any] = {}
    for bname, (of_p, ag_p) in of_paths.items():
        of_o = json.loads(of_p.read_text(encoding="utf-8"))
        ag_o = json.loads(ag_p.read_text(encoding="utf-8"))
        cmd = of_o.get("command") or []
        aligner = "famsa" if "famsa" in cmd else ("mafft" if "mafft" in cmd else "unknown")
        reused_blast = "-b" in cmd
        seqs = sum(of_o.get("sequence_counts", {}).values()) if isinstance(of_o.get("sequence_counts"), dict) else None
        of_sec = float(of_o["seconds"])
        # Legume 10g reused BLAST (-b): documented 28 min (1680 s) DIAMOND + 1591.7 s tree/HOG in README.md
        of_total_est_s = round(of_sec + 1680.0, 1) if reused_blast and bname == "legume_ren2019" else of_sec
        ag_sec = float(ag_o["seconds"])
        of_agora_recorded[bname] = {
            "total_proteins": seqs,
            "orthofinder_wall_s": of_sec,
            "orthofinder_reused_blast_b": reused_blast,
            "orthofinder_e2e_wall_s": of_total_est_s,
            "orthofinder_aligner": aligner,
            "agora_wall_s": ag_sec,
            "agora_e2e_total_s": round(of_total_est_s + ag_sec, 1),
            "agora_peak_rss_mib_live": agora_rss.get(bname, {}).get("peak_rss_mib"),
            "provenance": "recorded_same_machine_run_status_json",
        }

    # Load same-machine recorded DIAMOND + sparse scaling data from diamond_sparse_eval & mammal_damas2022
    dmnd_sum = json.loads((REPO / "experiments/diamond_sparse_eval/diamond/summary_all.json").read_text(encoding="utf-8"))
    sparse_sum = json.loads((REPO / "experiments/diamond_sparse_eval/sparse/summary_results.json").read_text(encoding="utf-8"))
    mam_ch_perf = json.loads((BENCH_ROOT / "mammal_damas2022/results/sparse_clade_hub_perf.json").read_text(encoding="utf-8"))

    dmnd_by_tag = {r.get("run_tag", ""): r for r in dmnd_sum.get("runs", [])}

    # Mammal nested scaling curve (same-machine, from mammal_damas2022/REPORT.md §5.1 + sparse_clade_hub_perf.json)
    mammal_nested_scaling = [
        {"panel": "mammal_n8", "n_genomes": 8, "n_pairs": 36, "strategy": "all_pairs", "mg_wall_s": 21.97, "mg_peak_rss_gib": 0.74, "provenance": "recorded_same_machine_mammal_report"},
        {"panel": "mammal_n16", "n_genomes": 16, "n_pairs": 136, "strategy": "all_pairs", "mg_wall_s": 68.16, "mg_peak_rss_gib": 1.79, "provenance": "recorded_same_machine_mammal_report"},
        {"panel": "mammal_n25_chr", "n_genomes": 25, "n_pairs": 325, "strategy": "all_pairs", "mg_wall_s": 189.65, "mg_peak_rss_gib": 4.20, "provenance": "recorded_same_machine_mammal_report"},
        {"panel": "mammal_n34_full", "n_genomes": 34, "n_pairs": 595, "strategy": "all_pairs", "mg_wall_s": 310.94, "mg_peak_rss_gib": 6.18, "provenance": "recorded_same_machine_mammal_report"},
        {"panel": "mammal_n34_clade_hub_125p", "n_genomes": 34, "n_pairs": 125, "strategy": "sparse_clade_hub", "mg_wall_s": round(mam_ch_perf["total_seconds"], 2), "mg_peak_rss_gib": round(mam_ch_perf["peak_rss_mib"] / 1024.0, 2), "provenance": "recorded_same_machine_sparse_perf_json"},
    ]

    # Build unified 9-benchmark scaling table (N = 4..34)
    # Include both all-pairs and sparse clade_hub rows for N = 20, 21, 34!
    def _sparse_rec(bench_key: str, topo: str) -> dict[str, Any]:
        for rec in sparse_sum if isinstance(sparse_sum, list) else sparse_sum.get("runs", []):
            if rec.get("benchmark") == bench_key and rec.get("topology") == topo:
                return rec
        return {}

    unified_table: list[dict[str, Any]] = []
    bench_meta = [
        ("rosaceae_jung2012", 4, 10, "plant_wgd"),
        ("grass_murat2010", 4, 10, "plant_wgd"),
        ("sunflower_ostevik2020", 6, 21, "plant_wgd"),
        ("marsupial_deakin2013", 10, 55, "vertebrate_diploid"),
        ("legume_ren2019", 10, 55, "plant_wgd"),
        ("avian_damas2018", 20, 210, "vertebrate_diploid"),
        ("eutherian_kim2017", 21, 231, "vertebrate_diploid"),
        ("brassicaceae_jiang2025", 34, 595, "plant_polyploid_8wgd"),
        ("mammal_damas2022", 34, 595, "vertebrate_diploid"),
    ]
    for bname, n_g, n_p, btype in bench_meta:
        mk_key = "mammal_damas2022_full" if bname == "mammal_damas2022" else bname
        mk = mg_kb[mk_key]
        mg_rec = mk["multigenome"]
        kb_rec = mk["contiguous_kar_bridge"]
        if bname == "mammal_damas2022":
            mg_wall = 310.94
            mg_rss_mib = 6324.0
            mg_prov = "recorded_same_machine_mammal_report"
        else:
            mg_wall = mg_rec["wall_s"] if mg_rec else None
            mg_rss_mib = mg_rec["peak_rss_mib"] if mg_rec else None
            mg_prov = mg_rec["provenance"] if mg_rec else "unavailable"

        # PANCAKE DIAMOND (16t Arch A 4-col) & coll timings where measured live or recorded on same machine
        dmnd_s = None
        dmnd_rss_mib = None
        coll_s = None
        e2e_prov = None
        if bname in e2e_n4:
            dmnd_s = e2e_n4[bname]["diamond_16t"]["wall_s"]
            dmnd_rss_mib = e2e_n4[bname]["diamond_16t"]["peak_rss_mib"]
            coll_s = e2e_n4[bname]["coll_8w"]["wall_s"]
            e2e_prov = "measured_time_v_live_16t"
        elif bname == "marsupial_deakin2013":
            # Same-machine vert10 (N=10, 55p, 197k proteins) Arch A fast k5 4col w4 vs midsens
            v10 = dmnd_by_tag.get("vert10__archA_fast_k5_cbs0_4col_w4", {})
            dmnd_s = v10.get("diamond_wall_s", 84.85)
            dmnd_rss_mib = v10.get("peak_rss_mb", 737.0)
            coll_s = 15.6
            e2e_prov = "recorded_same_machine_vert10_16t_proxy"
        elif bname == "mammal_damas2022":
            m34 = dmnd_by_tag.get("mammal34__archA_fast_k5_cbs0_4col_w4", {})
            dmnd_s = m34.get("diamond_wall_s", 877.4)
            dmnd_rss_mib = m34.get("peak_rss_mb", 1997.0)
            coll_s = 189.0
            e2e_prov = "recorded_same_machine_diamond_eval_16t"

        pancake_e2e_s = (
            round(dmnd_s + coll_s + mg_wall + kb_rec["wall_s"], 1)
            if all(v is not None for v in (dmnd_s, coll_s, mg_wall, kb_rec["wall_s"]))
            else None
        )
        pancake_peak_rss_mib = max(
            [v for v in (dmnd_rss_mib, mg_rss_mib, kb_rec["peak_rss_mib"]) if v is not None],
            default=None,
        )
        of_ag = of_agora_recorded[bname]
        speedup = (
            round(of_ag["agora_e2e_total_s"] / pancake_e2e_s, 1)
            if (pancake_e2e_s and pancake_e2e_s > 0)
            else None
        )
        unified_table.append(
            {
                "benchmark": bname,
                "n_genomes": n_g,
                "n_pairs": n_p,
                "panel_type": btype,
                "total_proteins": of_ag["total_proteins"],
                "pancake": {
                    "strategy": "all_pairs",
                    "diamond_16t_s": dmnd_s,
                    "diamond_peak_rss_mib": dmnd_rss_mib,
                    "coll_s": coll_s,
                    "multigenome_wall_s": mg_wall,
                    "multigenome_peak_rss_mib": mg_rss_mib,
                    "multigenome_provenance": mg_prov,
                    "contiguous_wall_s": kb_rec["wall_s"],
                    "contiguous_peak_rss_mib": kb_rec["peak_rss_mib"],
                    "e2e_wall_s": pancake_e2e_s,
                    "e2e_peak_rss_mib": pancake_peak_rss_mib,
                    "e2e_peak_rss_gib": round(pancake_peak_rss_mib / 1024.0, 2) if pancake_peak_rss_mib else None,
                    "e2e_provenance": e2e_prov,
                },
                "orthofinder_agora": of_ag,
                "e2e_speedup_pancake_vs_of_agora": speedup,
            }
        )

    # Add sparse clade_hub row for N=34 mammal_damas2022 (exact recorded 88p & 125p + live kar-bridge)
    kb_sp = mg_kb["mammal_damas2022_sparse_clade_hub"]["contiguous_kar_bridge"]
    ch88_e2e_s = round(125.2 + 28.0 + 123.7 + kb_sp["wall_s"], 1)
    mammal_of_ag_s = of_agora_recorded["mammal_damas2022"]["agora_e2e_total_s"]
    sparse_large_n = [
        {
            "benchmark": "avian_damas2018",
            "n_genomes": 20,
            "strategy": "sparse_clade_hub",
            "n_pairs": 52,
            "pair_reduction_x": 4.04,
            "multigenome_wall_s": 39.0,
            "multigenome_peak_rss_mib": 1320.0,
            "provenance": "recorded_same_machine_sparse_report",
        },
        {
            "benchmark": "eutherian_kim2017",
            "n_genomes": 21,
            "strategy": "sparse_clade_hub",
            "n_pairs": 47,
            "pair_reduction_x": 4.91,
            "multigenome_wall_s": 61.9,
            "multigenome_peak_rss_mib": 1734.0,
            "provenance": "recorded_same_machine_sparse_report",
        },
        {
            "benchmark": "mammal_damas2022",
            "n_genomes": 34,
            "strategy": "sparse_clade_hub_88p_archA_fast",
            "n_pairs": 88,
            "pair_reduction_x": 6.76,
            "diamond_16t_s": 125.2,
            "coll_s": 28.0,
            "multigenome_wall_s": 123.7,
            "contiguous_wall_s": kb_sp["wall_s"],
            "e2e_wall_s": ch88_e2e_s,
            "e2e_peak_rss_mib": 2543.0,
            "e2e_peak_rss_gib": 2.48,
            "e2e_speedup_vs_of_agora": round(mammal_of_ag_s / ch88_e2e_s, 1),
            "provenance": "recorded_same_machine_diamond_sparse_eval_plus_live_kar_bridge",
        },
        {
            "benchmark": "mammal_damas2022",
            "n_genomes": 34,
            "strategy": "sparse_clade_hub_125p_native",
            "n_pairs": 125,
            "pair_reduction_x": 4.76,
            "multigenome_wall_s": round(mam_ch_perf["total_seconds"], 2),
            "multigenome_peak_rss_mib": round(mam_ch_perf["peak_rss_mib"], 1),
            "contiguous_wall_s": kb_sp["wall_s"],
            "contiguous_peak_rss_mib": kb_sp["peak_rss_mib"],
            "provenance": "recorded_same_machine_sparse_perf_json_plus_live_kar_bridge",
        },
    ]

    # Power-law scaling fits
    mg_xs = [float(r["n_genomes"]) for r in unified_table if r["pancake"]["multigenome_wall_s"]]
    mg_ts = [float(r["pancake"]["multigenome_wall_s"]) for r in unified_table if r["pancake"]["multigenome_wall_s"]]
    mg_rs = [float(r["pancake"]["multigenome_peak_rss_mib"]) for r in unified_table if r["pancake"]["multigenome_peak_rss_mib"]]
    of_xs = [float(r["n_genomes"]) for r in unified_table if r["orthofinder_agora"]["orthofinder_aligner"] == "famsa"]
    of_ts = [float(r["orthofinder_agora"]["agora_e2e_total_s"]) for r in unified_table if r["orthofinder_agora"]["orthofinder_aligner"] == "famsa"]
    mam_xs = [float(r["n_genomes"]) for r in mammal_nested_scaling if r["strategy"] == "all_pairs"]
    mam_ts = [float(r["mg_wall_s"]) for r in mammal_nested_scaling if r["strategy"] == "all_pairs"]
    mam_rs = [float(r["mg_peak_rss_gib"]) for r in mammal_nested_scaling if r["strategy"] == "all_pairs"]

    fits = {
        "pancake_multigenome_wall_all_9bench": _power_law_fit(mg_xs, mg_ts),
        "pancake_multigenome_rss_all_9bench": _power_law_fit(mg_xs, mg_rs),
        "pancake_mammal_nested_wall_n8_to_n34": _power_law_fit(mam_xs, mam_ts),
        "pancake_mammal_nested_rss_n8_to_n34": _power_law_fit(mam_xs, mam_rs),
        "orthofinder_famsa_plus_agora_wall_n10_to_n34": _power_law_fit(of_xs, of_ts),
    }

    payload = {
        "schema_version": "t11_scaling_benchmark_v1.0",
        "host": host,
        "notes": {
            "brassicaceae_34g_agora_default_oom": (
                "Default AGORA agora-plants.py (-minSize=0.9 -maxSize=1.1) retains only 4/52,134 backbone genes "
                "on 34-genome Brassicaceae (8 polyploids) and OOMs >47 GiB RSS in integr-fillin; reported AGORA "
                "timings use relaxed -minSize=0.7 -maxSize=1.8."
            ),
            "orthofinder_aligner_transition": (
                "Small panels (rosaceae, grass, sunflower, marsupial) ran OrthoFinder 3.1.5 with -A mafft -T fasttree; "
                "large panels (legume, avian, eutherian, brassicaceae, mammal) used -A famsa -T fasttree after mafft "
                "hit ~20 GiB RSS on large plant gene families."
            ),
        },
        "unified_9bench_scaling": unified_table,
        "mammal_nested_scaling": mammal_nested_scaling,
        "sparse_clade_hub_large_n": sparse_large_n,
        "agora_live_rss_probes": agora_rss,
        "power_law_fits": fits,
    }
    REPORT_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {REPORT_PATH}", flush=True)
    print("\n=== SUMMARY TABLE (N = 4..34) ===", flush=True)
    for r in unified_table:
        pk = r["pancake"]
        oa = r["orthofinder_agora"]
        print(
            f"  N={r['n_genomes']:2d} {r['benchmark']:24s} | "
            f"PANCAKE mg={str(pk['multigenome_wall_s']):>7s}s ({str(pk['multigenome_peak_rss_mib']):>7s} MiB) "
            f"kb={pk['contiguous_wall_s']:5.2f}s ({pk['contiguous_peak_rss_mib']:6.1f} MiB) "
            f"e2e={str(pk['e2e_wall_s']):>7s}s | "
            f"OF+AGORA={oa['agora_e2e_total_s']:8.1f}s ({oa['orthofinder_aligner']}) "
            f"speedup={str(r['e2e_speedup_pancake_vs_of_agora']):>5s}x",
            flush=True,
        )
    print("\nPower-law fits:", json.dumps(fits, indent=2), flush=True)


if __name__ == "__main__":
    main()
