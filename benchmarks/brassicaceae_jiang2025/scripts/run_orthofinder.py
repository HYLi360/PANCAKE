#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Run independent OrthoFinder 3.1.5 (FAMSA + FastTree) HOG inference on
brassicaceae_jiang2025 (expanded34 primary or expanded26 diploid core with -b BLAST reuse).

Proteomes are filtered strictly to deduplicated primary loci in beds_dedup so
every species has exact 1:1 locus equivalence with PANCAKE (removing ~70k raw
splice isoforms)."""

from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1]
REPO = BENCH.parents[2]
CACHE = REPO / "data/_cache/brassicaceae_jiang2025"

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.sim.tree import TreeNode  # noqa: E402

PANEL_CONFIG = {
    "expanded34": {
        "tree": "tree_expanded34_nuclear.nwk",
        "beds_dedup": CACHE / "expanded34/beds_dedup",
        "pep_dir": CACHE / "expanded34/pep",
    },
    "expanded26": {
        "tree": "tree_expanded26_nuclear.nwk",
        "beds_dedup": CACHE / "expanded26/beds_dedup",
        "pep_dir": CACHE / "expanded26/pep",
    },
}


def filter_fasta_to_bed(pep_path: Path, bed_path: Path, out_path: Path) -> int:
    with bed_path.open(encoding="utf-8", newline="") as fh:
        keep_ids = {str(r["gene_id"]).strip() for r in csv.DictReader(fh, delimiter="\t")}
    written = 0
    seen: set[str] = set()
    keep = False
    with pep_path.open(encoding="utf-8") as src, out_path.open("w", encoding="utf-8") as dst:
        for line in src:
            if line.startswith(">"):
                gid = line[1:].split()[0].strip()
                if gid in keep_ids and gid not in seen:
                    seen.add(gid)
                    keep = True
                    written += 1
                    dst.write(f">{gid}\n")
                else:
                    keep = False
            elif keep:
                dst.write(line)
    if written != len(keep_ids):
        raise ValueError(f"{pep_path.name}: wrote {written} != bed {len(keep_ids)}")
    return written


def find_hog_output(root: Path) -> Path | None:
    legacy = sorted(root.glob("**/Phylogenetic_Hierarchical_Orthogroups.tsv"))
    if legacy:
        return legacy[-1]
    dirs = [
        p
        for p in sorted(root.glob("**/Phylogenetic_Hierarchical_Orthogroups"))
        if p.is_dir() and list(p.glob("N*.tsv"))
    ]
    return dirs[-1] if dirs else None


def _to_newick(node: TreeNode) -> str:
    if node.is_leaf():
        return node.name
    return "(" + ",".join(_to_newick(ch) for ch in node.children) + ")" + (node.name or "")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", choices=("expanded34", "expanded26"), default="expanded34")
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--analysis-threads", type=int, default=6)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)

    work = CACHE / "agora" / f"orthofinder_{args.panel}"
    existing = find_hog_output(work)
    if existing is not None and not args.force:
        print(f"cached {existing}")
        return 0
    if args.force and work.exists():
        shutil.rmtree(work)

    cfg = PANEL_CONFIG[args.panel]
    raw_tree = (BENCH / "inputs" / cfg["tree"]).read_text(encoding="utf-8").strip()
    named_root = TreeNode.from_newick(raw_tree).ensure_node_names()
    named_tree_text = _to_newick(named_root) + ";"
    species = tuple(sorted(lf.name for lf in named_root.iter_leaves()))

    proteomes_dir = work / "proteomes"
    proteomes_dir.mkdir(parents=True, exist_ok=True)
    seq_counts: dict[str, int] = {}
    for sp in species:
        pep_src = cfg["pep_dir"] / f"{sp}.pep.fa"
        if not pep_src.is_file():
            cands = sorted(cfg["pep_dir"].glob(f"{sp}.*"))
            if not cands:
                raise SystemExit(f"missing proteome for {sp} in {cfg['pep_dir']}")
            pep_src = cands[0]
        bed_src = cfg["beds_dedup"] / f"{sp}.bed"
        dst = proteomes_dir / f"{sp}.fa"
        seq_counts[sp] = filter_fasta_to_bed(pep_src, bed_src, dst)

    tree_dst = work / "Species.nwk"
    tree_dst.write_text(named_tree_text + "\n", encoding="utf-8")

    results_dir = work / "results"
    if results_dir.exists():
        shutil.rmtree(results_dir)
    logs = BENCH / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    log = logs / f"orthofinder_brassicaceae_{args.panel}.log"

    reuse_blast_dir: Path | None = None
    if args.panel == "expanded26":
        blast_sources = [
            CACHE / "agora" / "orthofinder_expanded34" / "blast_cache",
            CACHE / "agora" / "orthofinder_expanded34" / "results" / "Results_expanded34" / "WorkingDirectory",
            CACHE / "agora" / "orthofinder_expanded34" / "blast_subset" / "OrthoFinder" / "Results_expanded34" / "WorkingDirectory",
        ]
        wd_full = next(
            (d for d in blast_sources if (d / "SpeciesIDs.txt").is_file() and (d / "SequenceIDs.txt").is_file()),
            None,
        )
        if wd_full is not None:
            sp_ids_file = wd_full / "SpeciesIDs.txt"
            seq_ids_file = wd_full / "SequenceIDs.txt"
            keep_set = set(species)
            keep_ids: list[int] = []
            out_lines: list[str] = []
            for line in sp_ids_file.read_text(encoding="utf-8").splitlines():
                if not line.strip() or line.startswith("#"):
                    out_lines.append(line)
                    continue
                sid_str, fname = line.split(": ", 1)
                sp_name = fname.rsplit(".", 1)[0]
                if sp_name in keep_set:
                    keep_ids.append(int(sid_str))
                    out_lines.append(line)
                else:
                    out_lines.append(f"#{line}")
            if len(keep_ids) == len(keep_set) and all(
                (wd_full / f"Blast{i}_{j}.txt.gz").is_file()
                and (wd_full / f"Species{i}.fa").is_file()
                for i in keep_ids
                for j in keep_ids
            ):
                reuse_blast_dir = work / "blast_subset"
                if reuse_blast_dir.exists():
                    shutil.rmtree(reuse_blast_dir)
                reuse_blast_dir.mkdir(parents=True, exist_ok=True)
                (reuse_blast_dir / "SpeciesIDs.txt").write_text(
                    "\n".join(out_lines) + "\n", encoding="utf-8"
                )
                os.symlink(seq_ids_file.resolve(), reuse_blast_dir / "SequenceIDs.txt")
                for sp_fa in sorted(wd_full.glob("Species*.fa")):
                    os.symlink(sp_fa.resolve(), reuse_blast_dir / sp_fa.name)
                for i in keep_ids:
                    for j in keep_ids:
                        os.symlink(
                            (wd_full / f"Blast{i}_{j}.txt.gz").resolve(),
                            reuse_blast_dir / f"Blast{i}_{j}.txt.gz",
                        )

    if reuse_blast_dir is not None:
        input_args = ["-b", str(reuse_blast_dir)]
    else:
        input_args = ["-f", str(proteomes_dir), "-o", str(results_dir)]

    command = [
        "micromamba",
        "run",
        "-n",
        "orthofinder",
        "orthofinder",
        *input_args,
        "-s",
        str(tree_dst),
        "-n",
        args.panel,
        "-t",
        str(args.threads),
        "-a",
        str(args.analysis_threads),
        "-M",
        "msa",
        "-A",
        "famsa",
        "-T",
        "fasttree",
        "-X",
    ]
    started = time.time()
    with log.open("w", encoding="utf-8") as fh:
        proc = subprocess.run(command, cwd=REPO, stdout=fh, stderr=subprocess.STDOUT)
    seconds = round(time.time() - started, 1)
    hog_out = find_hog_output(work)
    status = {
        "panel": args.panel,
        "returncode": proc.returncode,
        "seconds": seconds,
        "sequence_counts": seq_counts,
        "hog_path": str(hog_out) if hog_out else None,
        "log": str(log),
        "command": command,
    }
    (work / "run_status.json").write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(status, indent=2), flush=True)
    if proc.returncode != 0 or hog_out is None:
        raise SystemExit(f"OrthoFinder failed; inspect {log}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
