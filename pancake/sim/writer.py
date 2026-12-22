#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Output writers for simulated scenarios.

Every scenario directory contains the full input set a reconstruction
pipeline (or its ground-truth evaluation) needs:

* ``tree.nwk`` — the species tree (with ``*_preWGD`` unary nodes for
  WGD branches);
* ``true_root.tsv`` — the oriented root karyotype (canonical format);
* ``true_root_sun.txt`` / ``karyotypes_species_sun.txt`` — space-
  separated *interop adapters* for the external Sun reconstructor
  (never an internal format);
* ``events.tsv`` — branch-level event log;
* ``karyotypes_nodes.tsv`` — per-node true karyotypes (markers kept);
* ``karyotypes_species.tsv`` — per extant genome chromosome gene
  sequences (oriented);
* ``<genome>.fasta`` / ``<genome>.gff3`` / ``<genome>.telomeres.bed`` /
  ``<genome>.centromeres.bed`` — sequence realizations.
"""

from __future__ import annotations

from pathlib import Path

from .engine import Event
from .model import Karyotype
from .sequence import Genome
from .tree import TreeNode


def write_fasta(path: Path, sequences: dict[str, str], width: int = 60) -> None:
    with open(path, "w", encoding="utf-8") as handle:
        for header, seq in sequences.items():
            handle.write(f">{header}\n")
            for i in range(0, len(seq), width):
                handle.write(seq[i : i + width] + "\n")


def write_gff3(path: Path, genome: Genome) -> None:
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("##gff-version 3\n")
        for chr_id, seq in sorted(genome.sequences.items()):
            handle.write(f"##sequence-region {chr_id} 1 {len(seq)}\n")
        for gene in sorted(genome.genes, key=lambda g: (g.chr, g.start)):
            attrs = f"ID={gene.gene_id};ortholog={gene.ortholog}"
            handle.write(
                f"{gene.chr}\tmock\tmRNA\t{gene.start}\t{gene.end}\t.\t"
                f"{gene.strand}\t.\t{attrs}\n"
            )


def write_bed(
    path: Path, rows: list[tuple[str, int, int]], name: str
) -> None:
    with open(path, "w", encoding="utf-8") as handle:
        for chr_id, start, end in rows:
            handle.write(f"{chr_id}\t{start}\t{end}\t{name}\n")


def _format_oriented(genes: list[tuple[str, str]]) -> str:
    # markers carry a label ("CEN"/"ITS"), not a strand — always bare
    return ",".join(
        f"{name}{'' if strand == '+' or name.startswith(('^', '~')) else '-'}"
        for name, strand in genes
    )


def write_karyotype_tsv(
    path: Path,
    label: str,
    karyo: Karyotype,
    oriented: bool = True,
    keep_markers: bool = False,
) -> None:
    """One TSV: node, chr, gene list (optionally with orientation).

    Gene order follows the chromosome list; markers are transparent
    unless ``keep_markers`` is set — the per-node truth dump keeps
    ``^`` CEN / ``~`` ITS so truth renderers can place centromeres.
    Oriented entries are ``A12`` / ``A12-`` (minus strand).
    """
    with open(path, "a", encoding="utf-8") as handle:
        for cid in sorted(karyo.keys()):
            genes = [
                (name, strand)
                for name, strand in karyo[cid]
                if keep_markers
                or (name, strand) not in (("^", "CEN"), ("~", "ITS"))
            ]
            display = _format_oriented(genes) if oriented else " ".join(
                name for name, _ in genes
            )
            handle.write(f"{label}\t{cid}\t{display}\n")


def write_events_tsv(path: Path, events: list[Event]) -> None:
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("node\tevent\tchromosomes\tposition\tdetails\n")
        for ev in events:
            handle.write(
                f"{ev.node}\t{ev.etype}\t{','.join(ev.chromosomes)}\t"
                f"{ev.position}\t{ev.details}\n"
            )


def write_tree(path: Path, tree: TreeNode) -> None:
    path.write_text(tree.write_newick() + "\n", encoding="utf-8")
