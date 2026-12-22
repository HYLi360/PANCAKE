#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Run PANCAKE's frozen backbone multigenome model on the Murat et al. (2010)
4-grass panel (primary) or 5-genome Poales (+Ananas comosus outgroup control).
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import os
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
CACHE = Path(os.environ.get("GRASS_CACHE", str(_resolve_data_root() / "grass_murat2010"))).expanduser()
PROTOCOL = REPO / "benchmarks/scripts/frozen_backbone_protocol.json"

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
for _sp in sorted((REPO / ".venv" / "lib").glob("python*/site-packages")):
    if str(_sp) not in sys.path:
        sys.path.insert(0, str(_sp))

from pancake.coll.io import read_bed  # noqa: E402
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


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", choices=("3grass", "4grass", "5poales"), default="4grass")
    parser.add_argument("--scale", type=int, default=8)
    parser.add_argument("--min-block-density", type=float, default=0.5)
    parser.add_argument("--block-filter", choices=("orthology_quota", "density"), default="orthology_quota")
    parser.add_argument(
        "--isolate-basal-outgroups",
        action=argparse.BooleanOptionalAction,
        default=True,
    )
    parser.add_argument("--tag", default=None)
    parser.add_argument("--beds-dir", type=Path, default=CACHE / "beds")
    parser.add_argument("--coll-dir", type=Path, default=CACHE / "coll")
    parser.add_argument("--tree", type=Path, default=None)
    parser.add_argument("--ploidy", type=Path, default=None)
    parser.add_argument("--gzip", action="store_true")
    args = parser.parse_args()

    t0 = time.time()
    tree_path = args.tree or (BENCH / "inputs" / f"tree_{args.panel}.nwk")
    ploidy_path = args.ploidy or (BENCH / "inputs" / f"ploidy_{args.panel}.tsv")

    with (BENCH / "inputs" / "panel_genomes.tsv").open(encoding="utf-8") as fh:
        panel_meta = list(csv.DictReader(fh, delimiter="\t"))
    if args.panel == "3grass":
        labels = sorted(
            r["label"]
            for r in panel_meta
            if r["role"] == "core_grass" and r["label"] != "Zea_mays"
        )
    elif args.panel == "4grass":
        labels = sorted(r["label"] for r in panel_meta if r["role"] == "core_grass")
    else:
        labels = sorted(r["label"] for r in panel_meta)

    beds = {}
    for label in labels:
        df = read_bed(args.beds_dir / f"{label}.bed")
        beds[label] = df.to_dict(orient="records")
    panel = Panel.from_records(beds)

    pairs = list(itertools.combinations_with_replacement(labels, 2))
    blocks = []
    for g1, g2 in pairs:
        p = args.coll_dir / f"{g1}__{g2}.coll"
        if not p.is_file():
            p = args.coll_dir / f"{g2}__{g1}.coll"
            g1, g2 = g2, g1
        if not p.is_file():
            raise SystemExit(f"missing coll input for {g1} x {g2}")
        blocks.extend(read_coll(p, g1, g2, panel, allow_order_mismatch=True))

    proto = json.loads(PROTOCOL.read_text(encoding="utf-8"))
    frozen = proto["parameters"]["frozen"]
    params = {k: frozen[k] for k in FROZEN_KEYS if k in frozen}
    tag = args.tag or f"multigenome_{args.panel}_k{args.scale}_{args.block_filter}"
    out_dir = CACHE / tag
    out_dir.mkdir(parents=True, exist_ok=True)
    tree_newick = tree_path.read_text(encoding="utf-8").strip()

    epochs: dict[str, str] = {}
    if ploidy_path.is_file():
        with ploidy_path.open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                child = row.get("child_node", "").strip()
                event = row.get("event", "").strip()
                if child in labels and ("WGD" in event or "WGT" in event):
                    epochs[child] = "post_WGD"

    print(
        f"Running multigenome [{args.panel}] on {len(labels)} genomes ({len(blocks)} coll blocks, "
        f"filter={args.block_filter}, scale={args.scale}, d={args.min_block_density}, "
        f"isolate_basal={args.isolate_basal_outgroups}) -> {out_dir}",
        flush=True,
    )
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

    adjacency = result.export_adjacency(channel="plain")
    write_adjacency_export(adjacency, out_dir / "adjacency_plain", gzip_outputs=args.gzip)
    atlas_meta = {
        "dataset": f"grass_murat2010_{args.panel}_{len(labels)}genomes",
        "panel": args.panel,
        "tree_path": str(tree_path.resolve()),
        "ploidy_path": str(ploidy_path.resolve()),
        "tree_status": "loaded",
        "ploidy_status": "loaded",
    }
    (out_dir / "atlas_meta.json").write_text(json.dumps(atlas_meta, indent=2) + "\n", encoding="utf-8")
    print(f"Done in {time.time() - t0:.1f}s: {out_dir}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
