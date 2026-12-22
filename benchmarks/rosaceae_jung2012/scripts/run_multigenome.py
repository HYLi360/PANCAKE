#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Run the frozen backbone multigenome model on the Rosaceae panel.

The parameter set is the pre-registered v3 backbone protocol from
``benchmarks/scripts/frozen_backbone_protocol.json``;
only the segmentation scale (``min_segment_columns``) is exposed because the
paper's 49 CARs are a resolution-dependent object and the benchmark reports
the full scale sensitivity instead of tuning a single value.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
BENCH = Path(__file__).resolve().parents[1]
CACHE = REPO / "data/_cache/rosaceae_jung2012"
PROTOCOL = (
    REPO
    / "benchmarks/scripts/frozen_backbone_protocol.json"
)

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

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


def load_panel(labels: list[str] | None = None) -> tuple[Panel, dict[str, dict], list]:
    with (BENCH / "inputs/panel_genomes.tsv").open(encoding="utf-8") as handle:
        meta = {row["label"]: row for row in csv.DictReader(handle, delimiter="\t")}
    if labels is not None:
        missing = sorted(set(labels) - set(meta))
        if missing:
            raise SystemExit(f"unknown panel labels: {missing}")
        meta = {label: meta[label] for label in labels}
    beds = {}
    for label, row in meta.items():
        with (REPO / row["bed"]).open(encoding="utf-8") as handle:
            beds[label] = list(csv.DictReader(handle, delimiter="\t"))
    panel = Panel.from_records(beds)
    labels = sorted(meta)
    pairs = list(itertools.combinations_with_replacement(labels, 2))
    blocks = []
    for first, second in pairs:
        path = CACHE / "coll" / f"{first}__{second}.coll"
        if not path.is_file():
            raise SystemExit(f"missing coll input: {path}")
        blocks.extend(
            read_coll(path, first, second, panel, allow_order_mismatch=True)
        )
    return panel, meta, blocks


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scale", type=int, default=120)
    parser.add_argument(
        "--min-block-density",
        type=float,
        default=0.5,
        help="minimum anchor density per block side; 0.0 is the pre-registered "
        "deep-divergence candidate (the Rosaceae panel rejects ~93%% at 0.5)",
    )
    parser.add_argument(
        "--block-filter",
        choices=("density", "orthology_quota"),
        default="orthology_quota",
        help="raw-block filter strategy recorded in the run manifest",
    )
    parser.add_argument(
        "--isolate-basal-outgroups",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="prevent basal-outgroup-only refutation from splitting ingroup segments",
    )
    parser.add_argument("--tag", default=None)
    parser.add_argument(
        "--genomes",
        default=None,
        help="comma-separated panel subset (default: all four)",
    )
    parser.add_argument("--tree", type=Path, default=BENCH / "inputs/tree.nwk")
    parser.add_argument(
        "--ploidy", type=Path, default=BENCH / "inputs/ploidy.tsv"
    )
    parser.add_argument(
        "--gzip",
        action="store_true",
        help="gzip-compress multigenome TSV/JSON data outputs (keeps run_manifest.json plain)",
    )
    args = parser.parse_args(argv)
    tag = args.tag or f"k{args.scale}"
    if args.genomes:
        labels = [label.strip() for label in args.genomes.split(",") if label.strip()]
    else:
        labels = None
    outdir = CACHE / f"multigenome_{tag}"
    outdir.mkdir(parents=True, exist_ok=True)

    protocol = json.loads(PROTOCOL.read_text(encoding="utf-8"))
    frozen = protocol["parameters"]["frozen"]
    params = {key: frozen[key] for key in FROZEN_KEYS}
    tree_newick = args.tree.read_text(encoding="utf-8").strip()
    panel, meta, blocks = load_panel(labels)
    labels = sorted(meta)
    epochs = {"Mdo": "post_WGD"} if "Mdo" in labels else {}
    print(
        f"panel={labels} blocks={len(blocks)} scale={args.scale} out={outdir}",
        flush=True,
    )
    result = run_multigenome(
        panel,
        blocks,
        list(itertools.combinations_with_replacement(labels, 2)),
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
        outdir=outdir,
        gzip_outputs=args.gzip,
        **params,
    )
    from pancake.multigenome.adjacency_export import write_adjacency_export

    adjacency = result.export_adjacency(channel="plain")
    write_adjacency_export(adjacency, outdir / "adjacency_plain", gzip_outputs=args.gzip)
    (outdir / "atlas_meta.json").write_text(
        json.dumps(
            {
                "dataset": "rosaceae_jung2012",
                "panel": str((BENCH / "inputs").resolve()),
                "scale": args.scale,
                "min_block_density": args.min_block_density,
                "block_filter": args.block_filter,
                "isolate_basal_outgroups": args.isolate_basal_outgroups,
                "protocol": str(PROTOCOL.resolve()),
                "protocol_sha256": hashlib.sha256(PROTOCOL.read_bytes()).hexdigest(),
                "tree_path": str(args.tree.resolve()),
                "ploidy_path": str(args.ploidy.resolve()),
                "tree_status": "loaded",
                "ploidy_status": "loaded",
                "cds_status": "disabled",
            },
            indent=2,
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )
    summary = {
        "scale": args.scale,
        "blocks": len(blocks),
        "active_blocks": len(result.active_blocks),
        "rejected_blocks": len(result.rejected_blocks),
        "atoms": len(result.atoms.families),
        "overlays": len(result.atoms.overlays),
        "copy_slots": max(
            0,
            len((outdir / "copy_slots.tsv").read_text(encoding="utf-8").splitlines()) - 1,
        ),
        "outdir": str(outdir),
        "parameters": result.parameters,
    }
    (outdir / "benchmark_run.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, sort_keys=True), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
