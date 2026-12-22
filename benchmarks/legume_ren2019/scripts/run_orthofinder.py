#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Run independent OrthoFinder 3.1.5 MSA/FastTree HOG inference on
legume_ren2019 (10g full panel or 9g_no_glycine LGO WGD-drop panel)."""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import time
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1]
REPO = BENCH.parents[2]
CACHE = Path(
    os.environ.get(
        "LEGUME_CACHE",
        str(REPO / "data/_cache/legume_ren2019"),
    )
)

PANEL_SPECIES = {
    "10g": (
        "Arachis_duranensis",
        "Arachis_ipaensis",
        "Cajanus_cajan",
        "Cicer_arietinum",
        "Glycine_max",
        "Lotus_japonicus",
        "Medicago_truncatula",
        "Phaseolus_vulgaris",
        "Prunus_persica",
        "Vigna_radiata",
    ),
    "9g_no_glycine": (
        "Arachis_duranensis",
        "Arachis_ipaensis",
        "Cajanus_cajan",
        "Cicer_arietinum",
        "Lotus_japonicus",
        "Medicago_truncatula",
        "Phaseolus_vulgaris",
        "Prunus_persica",
        "Vigna_radiata",
    ),
}

PANEL_TREES = {
    "10g": "tree.nwk",
    "9g_no_glycine": "tree_9g_no_glycine.nwk",
}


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


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", choices=("10g", "9g_no_glycine"), default="10g")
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

    proteomes_dir = work / "proteomes"
    proteomes_dir.mkdir(parents=True, exist_ok=True)
    seq_counts = {}
    for sp in PANEL_SPECIES[args.panel]:
        src = (CACHE / "proteins" / f"{sp}.faa").resolve()
        if not src.is_file():
            raise SystemExit(f"missing proteome: {src}")
        dst = proteomes_dir / f"{sp}.fa"
        if dst.exists() or dst.is_symlink():
            dst.unlink()
        os.symlink(src, dst)
        with src.open(encoding="utf-8") as fh:
            seq_counts[sp] = sum(1 for line in fh if line.startswith(">"))

    tree_dst = work / "Species.nwk"
    tree_dst.write_text(
        (BENCH / "inputs" / PANEL_TREES[args.panel]).read_text(encoding="utf-8"),
        encoding="utf-8",
    )

    results_dir = work / "results"
    if results_dir.exists():
        shutil.rmtree(results_dir)
    logs = BENCH / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    log = logs / f"orthofinder_legume_{args.panel}.log"

    reuse_blast_dir: Path | None = None
    blast_sources = [
        CACHE / "agora" / "orthofinder_10g" / "blast_cache",
        CACHE / "agora" / "orthofinder_10g" / "results" / "Results_10g" / "WorkingDirectory",
    ]
    wd_10g = next(
        (d for d in blast_sources if (d / "SpeciesIDs.txt").is_file() and (d / "SequenceIDs.txt").is_file()),
        None,
    )
    if wd_10g is not None:
        sp_ids_file = wd_10g / "SpeciesIDs.txt"
        seq_ids_file = wd_10g / "SequenceIDs.txt"
        keep_set = set(PANEL_SPECIES[args.panel])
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
            (wd_10g / f"Blast{i}_{j}.txt.gz").is_file()
            and (wd_10g / f"Species{i}.fa").is_file()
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
            for sp_fa in sorted(wd_10g.glob("Species*.fa")):
                os.symlink(sp_fa.resolve(), reuse_blast_dir / sp_fa.name)
            for i in keep_ids:
                for j in keep_ids:
                    os.symlink(
                        (wd_10g / f"Blast{i}_{j}.txt.gz").resolve(),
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
