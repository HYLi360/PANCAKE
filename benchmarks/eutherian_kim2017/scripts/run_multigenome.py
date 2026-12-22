#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Run PANCAKE's frozen backbone multigenome model on the 21-genome Kim et al. (2017) panel.

Records wall-clock runtime and peak RSS memory to benchmark PANCAKE scaling on 21 vertebrates.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import os
import resource
import sys
import time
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
CACHE = BENCH_DATA_ROOT / "eutherian_kim2017" / "runs"
PROTOCOL = REPO / "benchmarks/scripts/frozen_backbone_protocol.json"

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.multigenome.adjacency_export import write_adjacency_export  # noqa: E402
from pancake.multigenome.model import Panel, read_coll  # noqa: E402
from pancake.multigenome.pipeline import run_multigenome  # noqa: E402

FROZEN_KEYS = (
    "atom_gap",
    "backbone_max_rounds",
    "family_min_overlap",
    "max_block_gap",
    "max_rounds",
    "min_block_anchors",
    "min_marker_genes",
    "min_match",
    "min_refuters",
    "min_support",
    "profile_gap",
    "split_unknown",
)


def _resolve_panel_path(raw: str) -> Path:
    p = Path(os.path.expandvars(raw.strip())).expanduser()
    if p.is_absolute():
        return p
    parts = p.parts
    env_map = {
        "shared_vertebrates": "SHARED_VERTEBRATES",
        "eutherian_kim2017": "EUTHERIAN_CACHE",
    }
    if parts and parts[0] in env_map:
        override = os.environ.get(env_map[parts[0]], "").strip()
        if override:
            return Path(override).expanduser().joinpath(*parts[1:])
    cand = BENCH_DATA_ROOT / p
    if cand.exists():
        return cand
    repo_cand = REPO / p
    return repo_cand if repo_cand.exists() else cand


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scale", type=int, default=8)
    parser.add_argument("--min-block-density", type=float, default=0.5)
    parser.add_argument("--block-filter", choices=("orthology_quota", "density"), default="orthology_quota")
    parser.add_argument(
        "--isolate-basal-outgroups",
        action=argparse.BooleanOptionalAction,
        default=True,
    )
    parser.add_argument("--tag", default=None)
    parser.add_argument("--panel-tsv", type=Path, default=BENCH / "inputs/panel_genomes.tsv")
    parser.add_argument("--coll-dir", type=Path, default=SHARED / "coll")
    parser.add_argument("--tree", type=Path, default=BENCH / "inputs/tree.nwk")
    parser.add_argument("--ploidy", type=Path, default=BENCH / "inputs/ploidy.tsv")
    parser.add_argument("--species", nargs="+", default=None)
    parser.add_argument("--gzip", action="store_true")
    args = parser.parse_args()

    t0 = time.time()
    with args.panel_tsv.open(encoding="utf-8") as fh:
        panel_rows = list(csv.DictReader(fh, delimiter="\t"))
    if args.species:
        keep = set(args.species)
        panel_rows = [r for r in panel_rows if r["label"] in keep]
    labels = sorted(r["label"] for r in panel_rows)
    bed_paths = {r["label"]: _resolve_panel_path(r["bed"]) for r in panel_rows}

    beds = {}
    for label in labels:
        if not bed_paths[label].is_file():
            raise SystemExit(
                f"Missing external BED for {label}: {bed_paths[label]}. "
                "Set PANCAKE_DATA_ROOT (or PANCAKE_EXTERNAL_ROOT / SHARED_VERTEBRATES) to your local pancake_benchmarks directory."
            )
        with bed_paths[label].open(encoding="utf-8") as fh:
            beds[label] = list(csv.DictReader(fh, delimiter="\t"))
    panel = Panel.from_records(beds)

    pairs = list(itertools.combinations_with_replacement(labels, 2))
    blocks = []
    for g1, g2 in pairs:
        p = args.coll_dir / f"{g1}__{g2}.coll"
        if not p.is_file():
            p = args.coll_dir / f"{g2}__{g1}.coll"
            g1, g2 = g2, g1
        if not p.is_file():
            raise SystemExit(f"missing coll input for {g1} x {g2}: {p}")
        blocks.extend(read_coll(p, g1, g2, panel, allow_order_mismatch=True))

    t_load = time.time() - t0
    proto = json.loads(PROTOCOL.read_text(encoding="utf-8"))
    frozen = proto["parameters"]["frozen"]
    params = {k: frozen[k] for k in FROZEN_KEYS if k in frozen}
    tag = args.tag or f"multigenome_k{args.scale}_{args.block_filter}"
    out_dir = CACHE / tag
    out_dir.mkdir(parents=True, exist_ok=True)
    tree_newick = args.tree.read_text(encoding="utf-8").strip()

    epochs: dict[str, str] = {}
    if args.ploidy.is_file():
        with args.ploidy.open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                child = row.get("child_node", "").strip()
                event = row.get("event", "").strip()
                if child in labels and ("WGD" in event or "WGT" in event):
                    epochs[child] = "post_WGD"

    print(
        f"Running multigenome on {len(labels)} genomes ({len(blocks)} coll blocks, "
        f"load={t_load:.1f}s, filter={args.block_filter}, scale={args.scale}, "
        f"d={args.min_block_density}, isolate_basal={args.isolate_basal_outgroups}) -> {out_dir}",
        flush=True,
    )
    t_run0 = time.time()
    result = run_multigenome(
        panel=panel,
        blocks=blocks,
        provided_pairs=pairs,
        min_block_density=args.min_block_density,
        block_filter=args.block_filter,
        require_self=True,
        allow_copies=True,
        copy_genomes=labels,
        copy_epochs=epochs,
        tree_newick=tree_newick,
        tree_weighting="off",
        isolate_basal_outgroups=args.isolate_basal_outgroups,
        use_ks=False,
        cut_rule="backbone",
        min_segment_columns=args.scale,
        release_block_anchors=True,
        outdir=out_dir,
        gzip_outputs=args.gzip,
        **params,
    )
    t_run = time.time() - t_run0

    adjacency = result.export_adjacency(channel="plain")
    write_adjacency_export(adjacency, out_dir / "adjacency_plain", gzip_outputs=args.gzip)
    peak_rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    atlas_meta = {
        "dataset": f"eutherian_kim2017_{len(labels)}genomes",
        "tree_path": str(args.tree.resolve()),
        "ploidy_path": str(args.ploidy.resolve()),
        "tree_status": "loaded",
        "ploidy_status": "loaded",
        "scaling": {
            "n_genomes": len(labels),
            "n_pairs": len(pairs),
            "n_coll_blocks": len(blocks),
            "load_seconds": round(t_load, 2),
            "multigenome_seconds": round(t_run, 2),
            "total_seconds": round(time.time() - t0, 2),
            "peak_rss_mb": round(peak_rss_mb, 1),
        },
    }
    (out_dir / "atlas_meta.json").write_text(json.dumps(atlas_meta, indent=2) + "\n", encoding="utf-8")
    print(
        f"Done in {time.time() - t0:.1f}s (run={t_run:.1f}s, peak_rss={peak_rss_mb:.1f} MB): {out_dir}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
