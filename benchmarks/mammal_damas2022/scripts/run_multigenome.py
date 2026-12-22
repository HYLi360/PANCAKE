#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Run PANCAKE's frozen backbone multigenome model on the 34-genome Damas et al.
(2022) panel (or nested scaling subsets) and record wall time, peak RSS, and
gene/column retention metrics.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import resource
import sys
import time
import os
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
MAMMAL_CACHE = Path(os.environ.get("MAMMAL_CACHE_ROOT", str(_resolve_data_root() / "mammal_damas2022"))).expanduser() / "cache"
PROTOCOL = REPO / "benchmarks/scripts/frozen_backbone_protocol.json"

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.multigenome.adjacency_export import write_adjacency_export  # noqa: E402
from pancake.multigenome.model import Panel, read_coll  # noqa: E402
from pancake.multigenome.pipeline import run_multigenome  # noqa: E402
from pancake.sim.tree import TreeNode  # noqa: E402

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

# Nested scaling subsets preserving deep Amniota -> Mammalia -> Theria -> Eutheria -> Boreoeutheria topology
SCALING_SUBSETS: dict[str, list[str]] = {
    "n8": [
        "Gallus_gallus",
        "Ornithorhynchus_anatinus",
        "Monodelphis_domestica",
        "Choloepus_didactylus",
        "Loxodonta_africana",
        "Homo_sapiens",
        "Mus_musculus",
        "Bos_taurus",
    ],
    "n16": [
        "Gallus_gallus", "Alligator_sinensis",
        "Ornithorhynchus_anatinus",
        "Monodelphis_domestica", "Sarcophilus_harrisii",
        "Choloepus_didactylus", "Dasypus_novemcinctus",
        "Loxodonta_africana", "Heterohyrax_brucei",
        "Homo_sapiens", "Pan_troglodytes", "Mus_musculus", "Oryctolagus_cuniculus",
        "Bos_taurus", "Canis_lupus_familiaris", "Equus_caballus",
    ],
    "n24_chr": [
        # All 24 chromosome-level assemblies in the 34-genome panel (clean ablation of scaffold assemblies!)
        "Gallus_gallus",
        "Ornithorhynchus_anatinus",
        "Monodelphis_domestica", "Sarcophilus_harrisii",
        "Choloepus_didactylus", "Dasypus_novemcinctus",
        "Loxodonta_africana", "Heterohyrax_brucei",
        "Homo_sapiens", "Pan_troglodytes", "Tupaia_tana",
        "Oryctolagus_cuniculus", "Mus_musculus", "Rattus_norvegicus",
        "Bos_taurus", "Capra_hircus", "Monodon_monoceros", "Sus_scrofa",
        "Canis_lupus_familiaris", "Felis_catus", "Manis_pentadactyla",
        "Equus_caballus", "Ceratotherium_simum", "Rhinolophus_ferrumequinum",
        "Sorex_araneus",
    ],
}


def prune_newick(tree_nwk: str, keep: set[str]) -> str:
    """Prune a rooted binary Newick tree to ``keep`` leaves, preserving named ancestral clades."""
    root = TreeNode.from_newick(tree_nwk)

    def _prune(node: TreeNode) -> str | None:
        if node.is_leaf():
            return node.name if node.name in keep else None
        kept_children = [c for c in (_prune(ch) for ch in node.children) if c is not None]
        if not kept_children:
            return None
        if len(kept_children) == 1:
            return kept_children[0]
        return "(" + ",".join(kept_children) + ")" + (node.name or "")

    pruned = _prune(root)
    if pruned is None:
        raise ValueError("pruned tree is empty")
    return pruned + ";"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scale", type=int, default=8)
    parser.add_argument("--min-block-density", type=float, default=0.5)
    parser.add_argument("--block-filter", choices=("orthology_quota", "density"), default="orthology_quota")
    parser.add_argument("--isolate-basal-outgroups", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--subset", choices=("full", "n8", "n16", "n24_chr"), default="full")
    parser.add_argument("--tag", default=None)
    parser.add_argument("--beds-dir", type=Path, default=SHARED / "beds")
    parser.add_argument("--coll-dir", type=Path, default=SHARED / "coll")
    parser.add_argument("--tree", type=Path, default=BENCH / "inputs/tree.nwk")
    parser.add_argument("--ploidy", type=Path, default=BENCH / "inputs/ploidy.tsv")
    parser.add_argument("--gzip", action="store_true")
    args = parser.parse_args(argv)

    t0 = time.time()
    with (BENCH / "inputs" / "panel_genomes.tsv").open(encoding="utf-8") as fh:
        all_labels = sorted(r["label"] for r in csv.DictReader(fh, delimiter="\t"))

    if args.subset == "full":
        labels = all_labels
        tree_newick = args.tree.read_text(encoding="utf-8").strip()
    else:
        labels = sorted(SCALING_SUBSETS[args.subset])
        tree_newick = prune_newick(args.tree.read_text(encoding="utf-8").strip(), set(labels))

    beds: dict[str, list[dict[str, str]]] = {}
    total_input_genes = 0
    for label in labels:
        with (args.beds_dir / f"{label}.bed").open(encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
            beds[label] = rows
            total_input_genes += len(rows)
    panel = Panel.from_records(beds)

    pairs = list(itertools.combinations_with_replacement(labels, 2))
    blocks = []
    t_load0 = time.time()
    for g1, g2 in pairs:
        p = args.coll_dir / f"{g1}__{g2}.coll"
        if not p.is_file():
            p = args.coll_dir / f"{g2}__{g1}.coll"
            g1, g2 = g2, g1
        if not p.is_file():
            raise SystemExit(f"missing coll input for {g1} x {g2}")
        blocks.extend(read_coll(p, g1, g2, panel, allow_order_mismatch=True))
    load_sec = round(time.time() - t_load0, 2)

    proto = json.loads(PROTOCOL.read_text(encoding="utf-8"))
    frozen = proto["parameters"]["frozen"]
    params = {k: frozen[k] for k in FROZEN_KEYS if k in frozen}
    tag = args.tag or f"multigenome_{args.subset}_k{args.scale}_{args.block_filter}"
    out_dir = MAMMAL_CACHE / tag
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "tree.nwk").write_text(tree_newick + "\n", encoding="utf-8")

    epochs: dict[str, str] = {}
    if args.ploidy.is_file():
        with args.ploidy.open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                child = row.get("child_node", "").strip()
                event = row.get("event", "").strip()
                if child in labels and ("WGD" in event or "WGT" in event):
                    epochs[child] = "post_WGD"

    print(
        f"Running multigenome [{tag}] on {len(labels)} genomes ({len(pairs)} pairs, "
        f"{len(blocks)} coll blocks loaded in {load_sec}s, filter={args.block_filter}, "
        f"scale={args.scale}, d={args.min_block_density}, isolate_basal={args.isolate_basal_outgroups}) -> {out_dir}",
        flush=True,
    )
    t_mg0 = time.time()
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
    mg_sec = round(time.time() - t_mg0, 2)

    t_adj0 = time.time()
    adjacency = result.export_adjacency(channel="plain")
    write_adjacency_export(adjacency, out_dir / "adjacency_plain", gzip_outputs=args.gzip)
    adj_sec = round(time.time() - t_adj0, 2)

    peak_rss_mb = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0, 1)
    total_sec = round(time.time() - t0, 2)

    atlas_meta = {
        "dataset": f"mammal_damas2022_{args.subset}_{len(labels)}genomes",
        "tree_path": str((out_dir / "tree.nwk").resolve()),
        "ploidy_path": str(args.ploidy.resolve()),
        "tree_status": "loaded",
        "ploidy_status": "loaded",
    }
    (out_dir / "atlas_meta.json").write_text(json.dumps(atlas_meta, indent=2) + "\n", encoding="utf-8")

    # Read summary stats from run_summary.json if produced
    summary_stats = {}
    rs_path = out_dir / "run_summary.json"
    if rs_path.is_file():
        summary_stats = json.loads(rs_path.read_text(encoding="utf-8"))

    perf = {
        "tag": tag,
        "subset": args.subset,
        "n_genomes": len(labels),
        "n_pairs": len(pairs),
        "total_input_genes": total_input_genes,
        "n_coll_blocks": len(blocks),
        "block_filter": args.block_filter,
        "scale": args.scale,
        "min_block_density": args.min_block_density,
        "isolate_basal_outgroups": args.isolate_basal_outgroups,
        "load_seconds": load_sec,
        "multigenome_seconds": mg_sec,
        "adjacency_export_seconds": adj_sec,
        "total_seconds": total_sec,
        "peak_rss_mb": peak_rss_mb,
        "run_summary": summary_stats,
    }
    (out_dir / "perf_metrics.json").write_text(json.dumps(perf, indent=2) + "\n", encoding="utf-8")
    print(
        f"Done [{tag}] in {total_sec}s (load={load_sec}s, mg={mg_sec}s, adj={adj_sec}s), "
        f"peak_rss={peak_rss_mb} MiB -> {out_dir}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
