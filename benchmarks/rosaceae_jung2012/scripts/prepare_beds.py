#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Build the simplified-GFF panel and the paper truth tables (L1).

Reads the NCBI downloads in ``data/external/rosaceae_jung2012`` and writes:

- ``data/_cache/rosaceae_jung2012/beds/<label>.bed`` (regenerable L1 input)
- ``inputs/panel_genomes.tsv``, ``inputs/assembly_chromosome_map.tsv``
- ``inputs/tree.nwk``, ``inputs/ploidy.tsv``
- ``inputs/paper_table_s1.tsv``, ``inputs/paper_table4_breaks.tsv``,
  ``inputs/paper_targets.json``

Chromosome selection is explicit: the seven Fragaria linkage groups, the
eight Prunus chromosomes, the seventeen Malus chromosomes and the nineteen
Vitis chromosomes; unplaced scaffolds and organelles are excluded.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.coll.io import bed_from_gff, read_bed  # noqa: E402

BENCH = Path(__file__).resolve().parents[1]
DATA = REPO / "data/external/rosaceae_jung2012"
CACHE = REPO / "data/_cache/rosaceae_jung2012"
INPUTS = BENCH / "inputs"

EXPECTED_CHROMOSOMES = {"Fve": 7, "Ppe": 8, "Mdo": 17, "Vvi": 19}

TREE = "((Fve:1,(Ppe:1,Mdo:1)Spiraeoideae:1)Rosaceae:1,Vvi:1)Root;"
TREE_3GENOME = "((Fve:1,Ppe:1)Rosaceae:1,Vvi:1)Root;"

PLOIDY = (
    "event\tparent_node\tchild_node\tepoch\tcopies\tsource\n"
    "Malus WGD\tSpiraeoideae\tMdo\tpost_WGD\t2\t"
    "Jung et al. 2012 BMC Genomics 13:129 (Malus whole-genome duplication)\n"
)

TABLE4 = {
    "Mdo": {
        "1": 5, "2": 12, "3": 8, "4": 8, "5": 15, "6": 8, "7": 10, "8": 6,
        "9": 9, "10": 13, "11": 9, "12": 6, "13": 13, "14": 9, "15": 14,
        "16": 7, "17": 6,
    },
    "Ppe": {
        "scaffold_1": 26, "scaffold_2": 11, "scaffold_3": 6,
        "scaffold_4": 15, "scaffold_5": 8, "scaffold_6": 8,
        "scaffold_7": 12, "scaffold_8": 5,
    },
    "Fve": {
        "LG1": 14, "LG2": 9, "LG3": 12, "LG4": 37,
        "LG5": 25, "LG6": 15, "LG7": 15,
    },
}


def protein_ids(path: Path) -> set[str]:
    ids = set()
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                ids.add(line[1:].split()[0])
    return ids


def parse_assembly_report(path: Path) -> list[dict]:
    rows = []
    lines: list[str] = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                if not lines and line.startswith("# Sequence-Name"):
                    lines.append(line[2:])
                continue
            lines.append(line)
    reader = csv.DictReader(lines, delimiter="\t")
    for row in reader:
        if row.get("Sequence-Role") != "assembled-molecule":
            continue
        location = row.get("Assigned-Molecule-Location/Type", "")
        if location not in ("Chromosome", "Linkage Group"):
            continue
        rows.append(
            {
                "chr_name": row["Sequence-Name"],
                "assigned_molecule": row.get("Assigned-Molecule", ""),
                "location_type": location,
                "refseq_accession": row["RefSeq-Accn"],
                "length_bp": int(row["Sequence-Length"]),
            }
        )
    return rows


def write_paper_truths() -> dict:
    source = DATA / "paper/table_s1.csv"
    rows = list(csv.reader(source.open(encoding="utf-8")))
    header = rows[2]
    data = [row for row in rows[3:] if row and row[0].strip().isdigit()]
    out = INPUTS / "paper_table_s1.tsv"
    with out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "or_id", "pc", "pc_start", "pc_stop", "pc_orientation",
                "fc", "fc_start", "fc_stop", "fc_orientation",
                "malus", "malus_start", "malus_stop", "malus_orientation",
            ]
        )
        for row in data:
            if len(row) < 13:
                continue
            writer.writerow(row[:13])
    assert header[:13] == [
        "OR", "PC", "Start", "Stop", "Orientation",
        "FC", "Start", "Stop", "Orientation",
        "Malus", "Start", "Stop", "Orientation",
    ]

    breaks = INPUTS / "paper_table4_breaks.tsv"
    with breaks.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["genome", "chromosome", "paper_breaks"])
        for genome, values in TABLE4.items():
            for chromosome, count in values.items():
                writer.writerow([genome, chromosome, count])

    targets = {
        "paper": "Jung et al. 2012 BMC Genomics 13:129",
        "n_ancestral_chromosomes": 9,
        "n_cars": 49,
        "n_cars_in_figure4": 24,
        "n_three_way_ors": len(data),
        "table4_break_totals": {
            "Mdo": sum(TABLE4["Mdo"].values()),
            "Ppe": sum(TABLE4["Ppe"].values()),
            "Fve": sum(TABLE4["Fve"].values()),
        },
        "table4_break_average_per_10mb": {"Mdo": 3.0, "Ppe": 4.2, "Fve": 6.4},
        "reported_events": {
            "Fragaria": {"fission_min": 5, "fusion_min": 7},
            "Prunus": {"fission_min": 3, "fusion_min": 4},
            "Malus": {"fission": 7, "fusion": 9, "wgd": 1},
        },
    }
    (INPUTS / "paper_targets.json").write_text(
        json.dumps(targets, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return targets


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--force", action="store_true", help="rebuild BEDs")
    args = parser.parse_args(argv)

    manifest = json.loads((DATA / "download_manifest.json").read_text(encoding="utf-8"))
    INPUTS.mkdir(parents=True, exist_ok=True)
    (CACHE / "beds").mkdir(parents=True, exist_ok=True)

    panel_rows = []
    chrom_rows = []
    for label, meta in manifest["panel"].items():
        gff = REPO / meta["files"]["gff"]["path"]
        protein = REPO / meta["files"]["protein"]["path"]
        report_path = REPO / meta["files"]["assembly_report"]["path"]
        chromosomes = parse_assembly_report(report_path)
        if len(chromosomes) != EXPECTED_CHROMOSOMES[label]:
            raise RuntimeError(
                f"{label}: {len(chromosomes)} main chromosomes, "
                f"expected {EXPECTED_CHROMOSOMES[label]}"
            )
        ids = protein_ids(protein)
        bed_path = CACHE / "beds" / f"{label}.bed"
        if args.force or not bed_path.is_file():
            bed = bed_from_gff(gff, reference_ids=ids)
            accessions = {row["refseq_accession"] for row in chromosomes}
            selected = bed[bed["chr"].isin(accessions)].copy()
            if selected["gene_id"].duplicated().any():
                raise RuntimeError(f"{label}: duplicate main-chromosome gene IDs")
            if set(selected["gene_id"]) - ids:
                raise RuntimeError(f"{label}: BED gene IDs absent from protein FASTA")
            selected.to_csv(bed_path, sep="\t", index=False)
        else:
            selected = read_bed(bed_path)
        for index, row in enumerate(chromosomes, start=1):
            chrom_rows.append(
                {
                    "label": label,
                    "chr_name": row["chr_name"],
                    "refseq_accession": row["refseq_accession"],
                    "length_bp": row["length_bp"],
                    "chromosome_index": index,
                }
            )
        panel_rows.append(
            {
                "label": label,
                "organism": meta["organism"],
                "assembly_accession": meta["accession"],
                "assembly_name": meta["assembly_name"],
                "gff": str(gff.relative_to(REPO)),
                "protein": str(protein.relative_to(REPO)),
                "assembly_report": str(report_path.relative_to(REPO)),
                "bed": str(bed_path.relative_to(REPO)),
                "main_chromosomes": len(chromosomes),
                "bed_genes_main": len(selected),
                "protein_records": len(ids),
            }
        )
        print(
            f"{label}: {len(chromosomes)} chromosomes, "
            f"{len(selected)} genes, {len(ids)} proteins",
            flush=True,
        )

    with (INPUTS / "panel_genomes.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=list(panel_rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(panel_rows)
    with (INPUTS / "assembly_chromosome_map.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=list(chrom_rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(chrom_rows)
    # The backbone atlas renderer reads ``<panel>/beds_main/*.bed``; keep a
    # symlinked view here while the BED payloads remain in data/_cache.
    beds_view = INPUTS / "beds_main"
    beds_view.mkdir(parents=True, exist_ok=True)
    for row in panel_rows:
        link = beds_view / f"{row['label']}.bed"
        target = REPO / row["bed"]
        if link.is_symlink() or link.exists():
            link.unlink()
        link.symlink_to(os.path.relpath(target, link.parent))
    (INPUTS / "tree.nwk").write_text(TREE + "\n", encoding="utf-8")
    (INPUTS / "tree_3genome.nwk").write_text(TREE_3GENOME + "\n", encoding="utf-8")
    (INPUTS / "ploidy.tsv").write_text(PLOIDY, encoding="utf-8")
    (INPUTS / "ploidy_3genome.tsv").write_text(
        "event\tparent_node\tchild_node\tepoch\tcopies\tsource\n", encoding="utf-8"
    )
    targets = write_paper_truths()
    print(
        f"paper: {targets['n_three_way_ors']} three-way ORs, "
        f"target n={targets['n_ancestral_chromosomes']}, "
        f"target CARs={targets['n_cars']}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
