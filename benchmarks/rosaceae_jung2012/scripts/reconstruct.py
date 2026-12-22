#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Tree-guided reconstruction and paper-target metrics for the Rosaceae panel.

The Rosaceae crown node (the MRCA of Fragaria, Prunus and Malus) is read
from the species tree, not guessed from the run root; the Vitis leaf is an
outgroup only.  The paper's 49 CARs and n=9 are aggregate targets, and the
per-chromosome break counts of its Table 4 are compared directly.  Table S1
(1,399 three-way conserved ORs) supplies an independent coordinate-level
check on the two assemblies it shares with this benchmark (Fragaria LG1-LG7
and Malus 1-17).
"""

from __future__ import annotations

import argparse
import bisect
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
BENCH = Path(__file__).resolve().parents[1]
CACHE = REPO / "data/_cache/rosaceae_jung2012"

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.ancestral import (  # noqa: E402
    reconstruct_multigenome_karyotypes,
    write_multigenome_ancestral,
)

PAPER_CHROMOSOME = {
    "Fve": {f"LG{i}": f"LG{i}" for i in range(1, 8)},
    "Ppe": {f"Pp{i:02d}": f"scaffold_{i}" for i in range(1, 9)},
    "Mdo": {str(i): str(i) for i in range(1, 18)},
}


def read_tsv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def collapse_runs(order: list[str]) -> list[str]:
    out: list[str] = []
    for value in order:
        if not out or out[-1] != value:
            out.append(value)
    return out


def root_frame(node) -> dict[str, str]:
    """MSU -> ancestral chromosome label A1..An (span-descending order)."""
    mapping: dict[str, str] = {}
    for index, chromosome in enumerate(node.chromosomes, start=1):
        label = f"A{index}"
        for msu in chromosome.msu_order:
            mapping.setdefault(msu, label)
    return mapping


def node_summary(node) -> dict:
    occurrences = [msu for chromosome in node.chromosomes for msu in chromosome.msu_order]
    distinct = set(occurrences)
    return {
        "node": node.node_id,
        "n_chromosomes": len(node.chromosomes),
        "car_occurrences": len(occurrences),
        "car_distinct": len(distinct),
        "cars_per_chromosome": [len(set(c.msu_order)) for c in node.chromosomes],
        "msus_per_chromosome": [len(c.msu_order) for c in node.chromosomes],
        "n_adjacencies": node.n_adjacencies,
        "n_ambiguous": node.n_ambiguous,
        "multiplicity": node.multiplicity,
    }


def leaf_break_rows(result, frame: dict[str, str]) -> list[dict]:
    """Per-chromosome Table 4 comparison at the painted-CAR level.

    The paper counts breaks between adjacent painted CAR segments.  The
    collapsed ``msu_order`` is a distinct-label list and therefore undercounts
    those breaks by the number of repeated MSU runs.  ``car_breaks`` here is
    the block-level count (consecutive present blocks with a different
    ``msu_id``), while ``msu_order_breaks`` retains the old collapsed-label
    number for transparency.
    """
    assembly = {
        (row["label"], row["refseq_accession"]): (row["chr_name"], int(row["length_bp"]))
        for row in read_tsv(BENCH / "inputs/assembly_chromosome_map.tsv")
    }
    paper_breaks = {
        (row["genome"], row["chromosome"]): int(row["paper_breaks"])
        for row in read_tsv(BENCH / "inputs/paper_table4_breaks.tsv")
    }
    rows: list[dict] = []
    for genome, paper_map in PAPER_CHROMOSOME.items():
        node = result.nodes.get(genome)
        if node is None:
            continue
        for chromosome in node.chromosomes:
            chr_name, length_bp = assembly.get(
                (genome, chromosome.chr_id), (chromosome.chr_id, 0)
            )
            paper_name = paper_map.get(chr_name, chr_name)
            blocks = sorted(
                chromosome.blocks, key=lambda block: (block.start, block.end)
            )
            present = [block for block in blocks if block.status == "present"]
            present_runs = 0
            previous = None
            for block in present:
                if block.msu_id != previous:
                    present_runs += 1
                    previous = block.msu_id
            car_breaks = max(0, present_runs - 1) if present_runs else 0
            order = collapse_runs(chromosome.msu_order)
            msu_order_breaks = max(0, len(order) - 1)
            ac_order = collapse_runs(
                [frame.get(msu, "unknown") for msu in chromosome.msu_order]
            )
            ac_breaks = max(0, len(ac_order) - 1)
            paper_value = paper_breaks.get((genome, paper_name))
            rows.append(
                {
                    "genome": genome,
                    "chromosome": paper_name,
                    "pancake_chromosome": chromosome.chr_id,
                    "length_mb": round(length_bp / 1_000_000, 3) if length_bp else None,
                    "msus": len(order),
                    "present_runs": present_runs,
                    "car_breaks": car_breaks,
                    "msu_order_breaks": msu_order_breaks,
                    "ancestral_chromosome_breaks": ac_breaks,
                    "paper_breaks": paper_value,
                    "car_breaks_per_10mb": (
                        round(car_breaks / (length_bp / 10_000_000), 2)
                        if length_bp
                        else None
                    ),
                    "msu_order_breaks_per_10mb": (
                        round(msu_order_breaks / (length_bp / 10_000_000), 2)
                        if length_bp
                        else None
                    ),
                    "paper_breaks_per_10mb": (
                        round(paper_value / (length_bp / 10_000_000), 2)
                        if paper_value is not None and length_bp
                        else None
                    ),
                }
            )
    return rows


def interval_index(rows: list[dict]) -> dict[str, tuple[list[int], list[dict]]]:
    """Per chromosome sorted starts plus the same rows ordered by start."""
    grouped: dict[str, list[dict]] = defaultdict(list)
    for row in rows:
        grouped[str(row["chr"])].append(row)
    index = {}
    for chromosome, members in grouped.items():
        members.sort(key=lambda r: (int(r["start"]), int(r["end"])))
        index[chromosome] = ([int(r["start"]) for r in members], members)
    return index


def overlapping_orders(index, chromosome: str, start: int, stop: int) -> list[int]:
    entry = index.get(chromosome)
    if entry is None:
        return []
    starts, rows = entry
    left = bisect.bisect_left(starts, start)
    left = max(0, left - 1)
    orders = []
    for row in rows[left:]:
        row_start = int(row["start"])
        if row_start > stop:
            break
        if int(row["end"]) >= start:
            orders.append(int(row["order"]))
    return orders


def block_lookup(node):
    """Per leaf chromosome: sorted block starts + blocks (gene-order anchored)."""
    by_chrom: dict[str, list] = {}
    for chromosome in node.chromosomes:
        blocks = sorted(chromosome.blocks, key=lambda b: (b.start, b.end))
        by_chrom[chromosome.chr_id] = (
            [b.start for b in blocks],
            blocks,
        )
    return by_chrom


def msu_at(lookup, chromosome: str, order: int) -> str:
    entry = lookup.get(chromosome)
    if entry is None:
        return "unknown"
    starts, blocks = entry
    index = bisect.bisect_right(starts, order) - 1
    if index < 0:
        return "unknown"
    block = blocks[index]
    if block.start <= order <= block.end:
        return block.msu_id
    return "unknown"


def modal(values: list[str]) -> str:
    if not values:
        return "unknown"
    counts = Counter(v for v in values if v != "unknown")
    if not counts:
        return "unknown"
    return sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]


def s1_validation(result, frame: dict[str, str]) -> tuple[list[dict], dict]:
    if "Fve" not in result.nodes or "Mdo" not in result.nodes:
        return [], {
            "n_ors": 0,
            "n_with_fve_genes": 0,
            "n_with_mdo_genes": 0,
            "n_covered_both": 0,
            "coverage_fraction": 0.0,
            "same_msu_fraction_of_covered": 0.0,
            "same_ancestral_fraction_of_covered": 0.0,
            "same_msu_count": 0,
            "same_ancestral_count": 0,
            "note": "Fve or Mdo absent; S1 coordinate check skipped",
        }
    bed_rows = {}
    for genome in ("Fve", "Mdo"):
        bed_rows[genome] = read_tsv(REPO / f"data/_cache/rosaceae_jung2012/beds/{genome}.bed")
    bed_index = {genome: interval_index(rows) for genome, rows in bed_rows.items()}
    lookups = {genome: block_lookup(result.nodes[genome]) for genome in ("Fve", "Mdo")}
    chromosome_map = {
        (row["label"], row["chr_name"]): row["refseq_accession"]
        for row in read_tsv(BENCH / "inputs/assembly_chromosome_map.tsv")
    }
    rows = []
    for row in read_tsv(BENCH / "inputs/paper_table_s1.tsv"):
        fve_chr = chromosome_map.get(("Fve", row["fc"]))
        mdo_chr = chromosome_map.get(("Mdo", row["malus"]))
        fve_orders = (
            overlapping_orders(
                bed_index["Fve"], fve_chr, int(row["fc_start"]), int(row["fc_stop"])
            )
            if fve_chr
            else []
        )
        mdo_orders = (
            overlapping_orders(
                bed_index["Mdo"], mdo_chr, int(row["malus_start"]), int(row["malus_stop"])
            )
            if mdo_chr
            else []
        )
        fve_msus = [msu_at(lookups["Fve"], fve_chr, o) for o in fve_orders]
        mdo_msus = [msu_at(lookups["Mdo"], mdo_chr, o) for o in mdo_orders]
        fve_msu = modal(fve_msus)
        mdo_msu = modal(mdo_msus)
        fve_anc = frame.get(fve_msu, "unknown") if fve_msu != "unknown" else "unknown"
        mdo_anc = frame.get(mdo_msu, "unknown") if mdo_msu != "unknown" else "unknown"
        rows.append(
            {
                "or_id": row["or_id"],
                "pc": row["pc"],
                "fc": row["fc"],
                "malus": row["malus"],
                "fve_genes": len(fve_orders),
                "mdo_genes": len(mdo_orders),
                "fve_msu": fve_msu,
                "mdo_msu": mdo_msu,
                "fve_ancestral": fve_anc,
                "mdo_ancestral": mdo_anc,
                "same_msu": int(fve_msu != "unknown" and fve_msu == mdo_msu),
                "same_ancestral": int(
                    fve_anc != "unknown" and fve_anc == mdo_anc
                ),
            }
        )
    covered = [r for r in rows if r["fve_msu"] != "unknown" and r["mdo_msu"] != "unknown"]
    summary = {
        "n_ors": len(rows),
        "n_with_fve_genes": sum(1 for r in rows if r["fve_genes"] > 0),
        "n_with_mdo_genes": sum(1 for r in rows if r["mdo_genes"] > 0),
        "n_covered_both": len(covered),
        "coverage_fraction": round(len(covered) / max(1, len(rows)), 4),
        "same_msu_fraction_of_covered": round(
            sum(r["same_msu"] for r in covered) / max(1, len(covered)), 4
        ),
        "same_ancestral_fraction_of_covered": round(
            sum(r["same_ancestral"] for r in covered) / max(1, len(covered)), 4
        ),
        "same_msu_count": sum(r["same_msu"] for r in covered),
        "same_ancestral_count": sum(r["same_ancestral"] for r in covered),
    }
    return rows, summary


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--tree", type=Path, default=BENCH / "inputs/tree.nwk")
    parser.add_argument("--ploidy", type=Path, default=BENCH / "inputs/ploidy.tsv")
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--root-node", default="Rosaceae")
    parser.add_argument("--skeleton", choices=("contiguous", "msu", "hierarchical"), default="msu")
    parser.add_argument("--spanning-coll-dir", type=Path, default=None)
    parser.add_argument("--min-msu-columns", type=int, default=120)
    parser.add_argument("--min-locus-msu-columns", type=int, default=45)
    parser.add_argument("--min-locus-msu-fraction", type=float, default=0.25)
    args = parser.parse_args(argv)
    out = args.out or (BENCH / "results" / args.tag)
    out.mkdir(parents=True, exist_ok=True)

    tree_newick = args.tree.read_text(encoding="utf-8").strip()
    result = reconstruct_multigenome_karyotypes(
        args.run_dir,
        tree_newick=tree_newick,
        ploidy_path=args.ploidy,
        color_frame="auto",
        include_intermediates=True,
        min_msu_columns=args.min_msu_columns,
        min_locus_msu_columns=args.min_locus_msu_columns,
        min_locus_msu_fraction=args.min_locus_msu_fraction,
        skeleton=args.skeleton,
        spanning_coll_dir=args.spanning_coll_dir,
    )
    files = write_multigenome_ancestral(result, out / "ancestral")

    if args.root_node not in result.nodes:
        raise SystemExit(
            f"tree node {args.root_node!r} absent; nodes={sorted(result.nodes)}"
        )
    root_node = result.nodes[args.root_node]
    frame = root_frame(root_node)
    root_summary = node_summary(root_node)
    leaf_summaries = {
        genome: node_summary(result.nodes[genome])
        for genome in ("Fve", "Ppe", "Mdo")
        if genome in result.nodes
    }
    branches = {}
    for branch in result.branches:
        if branch.child not in ("Fve", "Ppe", "Mdo", "Spiraeoideae"):
            continue
        branches[f"{branch.parent}->{branch.child}"] = {
            "n_fusions": branch.n_fusions,
            "n_fissions": branch.n_fissions,
            "n_family_losses": branch.n_family_losses,
            "has_wgd": branch.has_wgd,
            "wgd_detail": branch.wgd_detail,
            "summary": branch.summary_label,
            "events": [
                {"kind": ev["kind"], "families": ev["families"], "detail": ev.get("detail", "")}
                for ev in branch.events
            ],
        }

    break_rows = leaf_break_rows(result, frame)
    write_tsv(
        out / "table4_comparison.tsv",
        break_rows,
        [
            "genome", "chromosome", "pancake_chromosome", "length_mb", "msus",
            "present_runs", "car_breaks", "msu_order_breaks",
            "ancestral_chromosome_breaks", "paper_breaks",
            "car_breaks_per_10mb", "msu_order_breaks_per_10mb",
            "paper_breaks_per_10mb",
        ],
    )
    break_totals = {
        genome: {
            "pancake_car_breaks": sum(
                row["car_breaks"] for row in break_rows if row["genome"] == genome
            ),
            "pancake_msu_order_breaks": sum(
                row["msu_order_breaks"] for row in break_rows if row["genome"] == genome
            ),
            "pancake_present_runs": sum(
                row["present_runs"] for row in break_rows if row["genome"] == genome
            ),
            "pancake_ancestral_chromosome_breaks": sum(
                row["ancestral_chromosome_breaks"]
                for row in break_rows
                if row["genome"] == genome
            ),
            "paper_breaks": sum(
                row["paper_breaks"] or 0
                for row in break_rows
                if row["genome"] == genome
            ),
            "length_mb": round(
                sum(row["length_mb"] or 0 for row in break_rows if row["genome"] == genome),
                3,
            ),
        }
        for genome in ("Fve", "Ppe", "Mdo")
    }
    for genome, values in break_totals.items():
        values["pancake_car_breaks_per_10mb"] = (
            round(values["pancake_car_breaks"] / (values["length_mb"] / 10), 2)
            if values["length_mb"]
            else None
        )
        values["pancake_msu_order_breaks_per_10mb"] = (
            round(values["pancake_msu_order_breaks"] / (values["length_mb"] / 10), 2)
            if values["length_mb"]
            else None
        )
        values["paper_breaks_per_10mb"] = (
            round(values["paper_breaks"] / (values["length_mb"] / 10), 2)
            if values["length_mb"]
            else None
        )

    s1_rows, s1_summary = s1_validation(result, frame)
    write_tsv(
        out / "s1_validation.tsv",
        s1_rows,
        [
            "or_id", "pc", "fc", "malus", "fve_genes", "mdo_genes",
            "fve_msu", "mdo_msu", "fve_ancestral", "mdo_ancestral",
            "same_msu", "same_ancestral",
        ],
    )

    composition_rows = []
    for genome in ("Fve", "Ppe", "Mdo"):
        node = result.nodes.get(genome)
        if node is None:
            continue
        for chromosome in node.chromosomes:
            counts = Counter(frame.get(m, "unknown") for m in chromosome.msu_order)
            total = sum(counts.values()) or 1
            for ancestral, count in sorted(counts.items()):
                composition_rows.append(
                    {
                        "genome": genome,
                        "chromosome": chromosome.chr_id,
                        "ancestral": ancestral,
                        "msus": count,
                        "fraction": round(count / total, 4),
                    }
                )
    write_tsv(
        out / "leaf_ancestral_composition.tsv",
        composition_rows,
        ["genome", "chromosome", "ancestral", "msus", "fraction"],
    )

    root_rows = []
    for index, chromosome in enumerate(root_node.chromosomes, start=1):
        root_rows.append(
            {
                "ancestral": f"A{index}",
                "n_msus": len(chromosome.msu_order),
                "msus": ",".join(chromosome.msu_order),
                "total_span": chromosome.total_span,
            }
        )
    write_tsv(
        out / "root_karyotype.tsv",
        root_rows,
        ["ancestral", "n_msus", "msus", "total_span"],
    )

    branch_rows = [
        {
            "branch": branch,
            "n_fusions": values["n_fusions"],
            "n_fissions": values["n_fissions"],
            "n_family_losses": values["n_family_losses"],
            "has_wgd": int(values["has_wgd"]),
            "summary": values["summary"],
        }
        for branch, values in branches.items()
    ]
    write_tsv(
        out / "branch_events.tsv",
        branch_rows,
        ["branch", "n_fusions", "n_fissions", "n_family_losses", "has_wgd", "summary"],
    )

    paper_targets = json.loads((BENCH / "inputs/paper_targets.json").read_text(encoding="utf-8"))
    summary = {
        "tag": args.tag,
        "run_dir": str(args.run_dir),
        "parameters": {
            "scale": json.loads(
                (Path(args.run_dir) / "atlas_meta.json").read_text(encoding="utf-8")
            ).get("scale"),
            "min_block_density": json.loads(
                (Path(args.run_dir) / "atlas_meta.json").read_text(encoding="utf-8")
            ).get("min_block_density"),
            "min_msu_columns": args.min_msu_columns,
            "min_locus_msu_columns": args.min_locus_msu_columns,
            "min_locus_msu_fraction": args.min_locus_msu_fraction,
            "skeleton": args.skeleton,
            "spanning_coll_dir": str(args.spanning_coll_dir) if args.spanning_coll_dir else None,
            "genomes": sorted(
                genome
                for genome, node in result.nodes.items()
                if node.kind == "leaf" and genome in ("Fve", "Ppe", "Mdo", "Vvi")
            ),
        },
        "root_node": args.root_node,
        "root_n": root_summary["n_chromosomes"],
        "root_car_distinct": root_summary["car_distinct"],
        "root_car_occurrences": root_summary["car_occurrences"],
        "cars_per_ancestral_chromosome": root_summary["cars_per_chromosome"],
        "paper_n": paper_targets["n_ancestral_chromosomes"],
        "paper_cars": paper_targets["n_cars"],
        "root": root_summary,
        "leaves": leaf_summaries,
        "branches": branches,
        "table4": break_totals,
        "s1": s1_summary,
        "paper_targets": paper_targets,
        "ancestral_files": files,
        "meta": {
            "ref_genomes": result.meta.get("ref_genomes"),
            "ref_genome_selection": result.meta.get("ref_genome_selection"),
            "n_msus": result.meta.get("n_msus"),
            "n_mapped_families": result.meta.get("n_mapped_families"),
            "leaf_block_filter": result.meta.get("leaf_block_filter"),
            "adjacency_support": result.meta.get("adjacency_support"),
        },
    }
    (out / "summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(
        {
            "root_n": summary["root_n"],
            "root_car_distinct": summary["root_car_distinct"],
            "leaf_n": {g: v["n_chromosomes"] for g, v in leaf_summaries.items()},
            "branches": {
                k: {f: v[f] for f in ("n_fusions", "n_fissions", "has_wgd")}
                for k, v in branches.items()
            },
            "table4": break_totals,
            "s1": s1_summary,
        },
        indent=2,
    ), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
