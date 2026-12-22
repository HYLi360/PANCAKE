#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Run PANCAKE's NG86 Ks estimator on self and key inter-species collinear blocks
to detect ancient grass rho (and monocot sigma/tau) WGD signals, recent maize WGD,
and the Murat et al. (2010) Fig. 3B A11-A12 subtelomeric low-Ks BGC signature.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import statistics
import subprocess
import sys
import time
from collections import defaultdict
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

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
for _sp in sorted((REPO / ".venv" / "lib").glob("python*/site-packages")):
    if str(_sp) not in sys.path:
        sys.path.insert(0, str(_sp))

from pancake.coll.io import read_bed, read_table  # noqa: E402

KS_PAIRS = [
    # Self-pairs for WGD detection (rho, maize recent WGD, Ananas sigma/tau control)
    ("Oryza_sativa", "Oryza_sativa"),
    ("Brachypodium_distachyon", "Brachypodium_distachyon"),
    ("Sorghum_bicolor", "Sorghum_bicolor"),
    ("Zea_mays", "Zea_mays"),
    ("Ananas_comosus", "Ananas_comosus"),
    # Key speciation ortholog baselines
    ("Brachypodium_distachyon", "Oryza_sativa"),
    ("Oryza_sativa", "Sorghum_bicolor"),
    ("Sorghum_bicolor", "Zea_mays"),
    ("Ananas_comosus", "Oryza_sativa"),
    ("Ananas_comosus", "Sorghum_bicolor"),
]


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


def find_coll(q: str, t: str) -> tuple[Path, str, str]:
    p1 = CACHE / "coll" / f"{q}__{t}.coll"
    if p1.is_file():
        return p1, q, t
    p2 = CACHE / "coll" / f"{t}__{q}.coll"
    if p2.is_file():
        return p2, t, q
    raise FileNotFoundError(f"Missing .coll for {q} x {t}")


def summarize_ks_peaks(ks_values: list[float], bin_width: float = 0.05, max_ks: float = 3.0) -> dict:
    clean = [v for v in ks_values if math.isfinite(v) and 0.0 <= v <= max_ks]
    if not clean:
        return {"n_valid": 0}
    n_bins = int(round(max_ks / bin_width))
    counts = [0] * n_bins
    for v in clean:
        idx = min(n_bins - 1, int(v / bin_width))
        counts[idx] += 1
    # Smooth with 3-bin moving average to locate robust local modes
    smooth = [
        sum(counts[max(0, i - 1) : min(n_bins, i + 2)]) / (min(n_bins, i + 2) - max(0, i - 1))
        for i in range(n_bins)
    ]
    modes = []
    for i in range(1, n_bins - 1):
        if smooth[i] >= smooth[i - 1] and smooth[i] >= smooth[i + 1] and smooth[i] >= max(5, 0.015 * len(clean)):
            center = round((i + 0.5) * bin_width, 3)
            modes.append({"ks_center": center, "smoothed_count": round(smooth[i], 1), "bin_count": counts[i]})
    # Sort modes by height
    modes.sort(key=lambda m: -m["smoothed_count"])
    # Quantiles & window counts
    clean_sorted = sorted(clean)
    def q(p: float) -> float:
        return round(clean_sorted[min(len(clean_sorted) - 1, int(p * len(clean_sorted)))], 4)
    return {
        "n_valid": len(clean),
        "median": round(statistics.median(clean), 4),
        "q25": q(0.25),
        "q75": q(0.75),
        "n_lt_0p05": sum(1 for v in clean if v < 0.05),
        "n_0p05_0p40": sum(1 for v in clean if 0.05 <= v < 0.40),
        "n_0p40_1p20": sum(1 for v in clean if 0.40 <= v < 1.20),
        "n_1p20_2p50": sum(1 for v in clean if 1.20 <= v < 2.50),
        "top_modes": modes[:5],
        "histogram_bin0p05": counts,
    }


def parse_coll_blocks_with_ks(
    coll_path: Path,
    ks_map: dict[tuple[str, str], float],
    bed1_meta: dict[str, dict],
    bed2_meta: dict[str, dict],
) -> list[dict]:
    blocks = []
    cur_anchors: list[tuple[str, str]] = []
    cur_hdr = ""
    with coll_path.open(encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith("# Alignment"):
                if cur_anchors:
                    blocks.append((cur_hdr, cur_anchors))
                cur_hdr = line
                cur_anchors = []
            elif line.startswith("#"):
                continue
            else:
                parts = line.split()
                if len(parts) >= 4:
                    cur_anchors.append((parts[0], parts[2]))
    if cur_anchors:
        blocks.append((cur_hdr, cur_anchors))

    out = []
    for idx, (hdr, anchors) in enumerate(blocks, start=1):
        c1s = [bed1_meta[a]["chr"] for a, _ in anchors if a in bed1_meta]
        c2s = [bed2_meta[b]["chr"] for _, b in anchors if b in bed2_meta]
        if not c1s or not c2s:
            continue
        chr1 = max(set(c1s), key=c1s.count)
        chr2 = max(set(c2s), key=c2s.count)
        ks_vals = []
        for a, b in anchors:
            v = ks_map.get((a, b))
            if v is None:
                v = ks_map.get((b, a))
            if v is not None and math.isfinite(v) and 0.0 <= v <= 3.0:
                ks_vals.append(v)
        if not ks_vals:
            continue
        pos1 = [bed1_meta[a]["start"] for a, _ in anchors if a in bed1_meta]
        pos2 = [bed2_meta[b]["start"] for _, b in anchors if b in bed2_meta]
        out.append({
            "block_index": idx,
            "chr1": chr1,
            "chr2": chr2,
            "n_anchors": len(anchors),
            "n_ks": len(ks_vals),
            "median_ks": round(statistics.median(ks_vals), 4),
            "min_pos1": min(pos1) if pos1 else 0,
            "max_pos1": max(pos1) if pos1 else 0,
            "min_pos2": min(pos2) if pos2 else 0,
            "max_pos2": max(pos2) if pos2 else 0,
        })
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads", type=int, default=int(os.environ.get("PANCAKE_THREADS", "8")))
    parser.add_argument("--skip-compute", action="store_true", help="Only summarize existing Ks TSVs")
    args = parser.parse_args(argv)

    panel = read_panel()
    ks_dir = CACHE / "ks"
    ks_dir.mkdir(parents=True, exist_ok=True)
    logs = BENCH / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    env = pancake_env()

    bed_meta: dict[str, dict[str, dict]] = {}
    for sp, info in panel.items():
        df = read_bed(info["bed"])
        meta = {}
        for r in df.itertuples(index=False):
            meta[str(r.gene_id)] = {
                "chr": str(r.chr),
                "start": int(r.start),
                "end": int(r.end),
                "order": int(r.order),
            }
        bed_meta[sp] = meta

    summary: dict[str, dict] = {"pairs": {}, "rho_7_duplications_audit": {}, "bgc_a11_a12_audit": {}}

    for sp1, sp2 in KS_PAIRS:
        coll_path, q, t = find_coll(sp1, sp2)
        out_tsv = ks_dir / f"{q}__{t}.ks.tsv"
        if not args.skip_compute and (not out_tsv.is_file() or out_tsv.stat().st_size == 0):
            t0 = time.time()
            cmd = [
                sys.executable, "-m", "pancake.cli", "ks",
                "--cds", panel[q]["cds"],
                "--coll", str(coll_path),
                "--out", str(out_tsv),
                "-t", str(args.threads),
            ]
            if q != t:
                cmd += ["--cds2", panel[t]["cds"]]
            with (logs / f"ks_{q}__{t}.log").open("w", encoding="utf-8") as log_fh:
                proc = subprocess.run(cmd, cwd=REPO, stdout=log_fh, stderr=log_fh, env=env)
            if proc.returncode != 0:
                raise SystemExit(f"pancake ks failed for {q}__{t}")
            print(f"[ks] {q}__{t} done in {time.time() - t0:.1f}s", flush=True)
        else:
            print(f"[ks] {q}__{t} cached", flush=True)

        ks_df = read_table(out_tsv)
        ks_map: dict[tuple[str, str], float] = {}
        ks_vals: list[float] = []
        for r in ks_df.itertuples(index=False):
            raw_v = str(r.ks_NG86).strip()
            try:
                v = float(raw_v)
            except ValueError:
                continue
            if math.isfinite(v) and v >= 0:
                ks_map[(str(r.id1), str(r.id2))] = v
                ks_vals.append(v)

        pair_blocks = parse_coll_blocks_with_ks(coll_path, ks_map, bed_meta[q], bed_meta[t])
        block_medians = [b["median_ks"] for b in pair_blocks if b["n_anchors"] >= 5]
        # Exclude trivial self-diagonal blocks (chr1==chr2 and overlapping coordinates) for self-pairs
        nondiag_blocks = [
            b for b in pair_blocks
            if not (q == t and b["chr1"] == b["chr2"] and abs(b["min_pos1"] - b["min_pos2"]) < 2_000_000)
        ]
        nondiag_anchor_ks = []
        if q == t:
            # Filter anchor pairs to non-diagonal blocks for clean WGD Ks histogram
            for b in nondiag_blocks:
                nondiag_anchor_ks.extend([b["median_ks"]] * b["n_ks"])
        summary["pairs"][f"{q}__{t}"] = {
            "n_raw_rows": len(ks_df),
            "anchor_ks": summarize_ks_peaks(ks_vals),
            "block_median_ks": summarize_ks_peaks(block_medians),
            "n_blocks_ge5": len([b for b in pair_blocks if b["n_anchors"] >= 5]),
            "n_nondiag_blocks": len(nondiag_blocks),
        }

        # Specific audit for Murat 2010's 7 shared rho duplications and Fig 3B A11-A12 BGC region
        if q == t and q in ("Oryza_sativa", "Sorghum_bicolor", "Brachypodium_distachyon"):
            ref = json.loads((BENCH / "inputs" / "paper_murat2010_reference.json").read_text(encoding="utf-8"))
            short = panel[q]["short"]
            dup_hits = {}
            for d in ref["rho_shared_duplications"]:
                c_pair = tuple(sorted(d[short]))
                matched = [
                    b for b in nondiag_blocks
                    if tuple(sorted((b["chr1"], b["chr2"]))) == c_pair and b["n_anchors"] >= 5
                ]
                dup_hits[d["id"]] = {
                    "agk12_pair": d["agk12_pair"],
                    "expected_chrs": list(c_pair),
                    "n_blocks": len(matched),
                    "total_anchors": sum(b["n_anchors"] for b in matched),
                    "median_block_ks": round(statistics.median([b["median_ks"] for b in matched]), 4) if matched else None,
                    "min_block_ks": round(min(b["median_ks"] for b in matched), 4) if matched else None,
                }
            summary["rho_7_duplications_audit"][q] = dup_hits

            # Fig 3B BGC audit: A11-A12 subtelomeric low-Ks block vs rest of A11-A12
            bgc_pair = {"Oryza_sativa": ("Os11", "Os12"), "Sorghum_bicolor": ("Sb05", "Sb08"), "Brachypodium_distachyon": ("Bd04", "Bd04")}[q]
            bgc_blocks = [
                b for b in nondiag_blocks
                if tuple(sorted((b["chr1"], b["chr2"]))) == tuple(sorted(bgc_pair)) and b["n_anchors"] >= 5
            ]
            bgc_blocks.sort(key=lambda b: b["median_ks"])
            summary["bgc_a11_a12_audit"][q] = {
                "chr_pair": list(bgc_pair),
                "n_blocks": len(bgc_blocks),
                "lowest_ks_blocks": bgc_blocks[:5],
                "has_low_ks_bgc_signature": any(b["median_ks"] < 0.45 and b["n_anchors"] >= 10 for b in bgc_blocks),
            }

    out_json = BENCH / "results" / "ks_wgd_summary.json"
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_json}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
