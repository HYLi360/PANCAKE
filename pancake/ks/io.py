#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Input layer for the Ks module: CDS extraction and collinear pairs.

Two CDS sources are supported:

* a pre-extracted CDS FASTA keyed by gene id (the usual WGDI input);
* a genome FASTA plus GFF3/annotation, where CDS child features are
  concatenated in transcript order (multi-exon genes included) and
  ``mRNA``/``gene`` spans are used only when the file carries no CDS
  features at all (the simulator's single-exon style).

Collinearity pairs come from ``.coll`` files, which are the same anchor
source every other PANCAKE engine consumes. Gene-id matching tolerates
the common ``label|transcript`` prefix: exact ids win, then the suffix
after the last ``|``.
"""

from __future__ import annotations

import gzip
import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

from pancake.coll.blockinfo import read_coll_block_anchors
from pancake.ks.align import reverse_complement

logger = logging.getLogger(__name__)


def normalize_gene_id(gene_id: str) -> str:
    """Best-effort unqualified id: ``label|transcript`` -> ``transcript``."""
    return gene_id.rsplit("|", 1)[-1]


def _open_text(path: str | Path):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def read_fasta(path: str | Path) -> dict[str, str]:
    """Read a (optionally gzipped) FASTA keyed by the first header token."""
    sequences: dict[str, str] = {}
    name = ""
    chunks: list[str] = []
    with _open_text(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    sequences[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.upper())
    if name:
        sequences[name] = "".join(chunks)
    return sequences


def _parse_attributes(text: str) -> dict[str, str]:
    attributes: dict[str, str] = {}
    for field in text.strip().split(";"):
        field = field.strip()
        if not field:
            continue
        key, separator, value = field.partition("=")
        if separator:
            attributes[key] = value
    return attributes


def _candidate_ids(attributes: dict[str, str]) -> list[str]:
    return [
        attributes[key]
        for key in ("Parent", "protein_id", "Name", "ID")
        if attributes.get(key)
    ]


def _wanted_match(candidates: Iterable[str], wanted: set[str] | None) -> bool:
    if wanted is None:
        return True
    return any(
        normalize_gene_id(candidate) in wanted for candidate in candidates
    )


@dataclass
class GeneSegments:
    """Genomic pieces of one transcript, in plus-strand coordinates."""

    chrom: str
    strand: str
    segments: list[tuple[int, int]]
    feature: str
    consistent: bool = True

    def extract(self, chromosomes: dict[str, str]) -> str | None:
        if not self.consistent or self.chrom not in chromosomes:
            return None
        chromosome = chromosomes[self.chrom]
        ordered = sorted(
            self.segments, key=lambda segment: segment[0], reverse=self.strand == "-"
        )
        pieces: list[str] = []
        for start, end in ordered:
            if start < 1 or end < start or end > len(chromosome):
                return None
            piece = chromosome[start - 1 : end]
            if self.strand == "-":
                piece = reverse_complement(piece)
            pieces.append(piece)
        sequence = "".join(pieces)
        return sequence or None


def read_gene_segments(
    gff_path: str | Path, wanted_ids: Iterable[str] | None = None
) -> dict[str, GeneSegments]:
    """Collect transcript structures from a GFF3/annotation file.

    CDS rows are preferred. When the annotation has none, mRNA spans (or,
    failing that, gene spans) are used; those include UTRs in real
    annotations, so the result is only exact for simulator-style models.
    In CDS mode a transcript without CDS children is skipped rather than
    measured over its UTR-inclusive mRNA span.
    """
    wanted = (
        {normalize_gene_id(gene_id) for gene_id in wanted_ids}
        if wanted_ids is not None
        else None
    )
    cds_rows: list[tuple[str, int, int, str, dict[str, str]]] = []
    mrna_rows: list[tuple[str, int, int, str, dict[str, str]]] = []
    gene_rows: list[tuple[str, int, int, str, dict[str, str]]] = []
    file_has_cds = False
    with _open_text(gff_path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n\r").split("\t")
            if len(fields) < 9:
                continue
            feature = fields[2]
            if feature not in ("CDS", "mRNA", "transcript", "gene"):
                continue
            if feature == "CDS":
                file_has_cds = True
            attributes = _parse_attributes(fields[8])
            candidates = _candidate_ids(attributes)
            if not _wanted_match(candidates, wanted):
                continue
            row = (
                fields[0],
                int(fields[3]),
                int(fields[4]),
                fields[6] or "+",
                attributes,
            )
            if feature == "CDS":
                cds_rows.append(row)
            elif feature in ("mRNA", "transcript"):
                mrna_rows.append(row)
            else:
                gene_rows.append(row)

    if file_has_cds:
        rows, mode, primary_attribute = cds_rows, "CDS", "Parent"
    elif mrna_rows:
        rows, mode, primary_attribute = mrna_rows, "mRNA", "ID"
    elif gene_rows:
        rows, mode, primary_attribute = gene_rows, "gene", "ID"
    else:
        return {}

    groups: dict[str, GeneSegments] = {}
    attributes_by_primary: dict[str, dict[str, str]] = {}
    for chrom, start, end, strand, attributes in rows:
        primary = attributes.get(primary_attribute)
        if not primary:
            for key in ("ID", "protein_id", "Name"):
                primary = attributes.get(key)
                if primary:
                    break
        if not primary:
            continue
        group = groups.get(primary)
        if group is None:
            group = GeneSegments(chrom=chrom, strand=strand, segments=[], feature=mode)
            groups[primary] = group
            attributes_by_primary[primary] = attributes
        elif group.chrom != chrom or group.strand != strand:
            group.consistent = False
        group.segments.append((start, end))

    for group in groups.values():
        seen: set[tuple[int, int]] = set()
        unique: list[tuple[int, int]] = []
        for segment in group.segments:
            if segment not in seen:
                seen.add(segment)
                unique.append(segment)
        group.segments = unique

    output: dict[str, GeneSegments] = {}
    for primary, group in groups.items():
        output.setdefault(primary, group)
        output.setdefault(normalize_gene_id(primary), group)
    for primary, attributes in attributes_by_primary.items():
        for alias in _candidate_ids(attributes):
            if alias == primary:
                continue
            if alias in groups:
                continue
            output.setdefault(alias, groups[primary])
            output.setdefault(normalize_gene_id(alias), groups[primary])
    return output


@dataclass
class CdsSource:
    """Gene-id -> CDS lookup with exact-then-unqualified matching."""

    sequences: dict[str, str]
    source: str = ""

    def get(self, gene_id: str) -> str | None:
        sequence = self.sequences.get(gene_id)
        if sequence is None:
            sequence = self.sequences.get(normalize_gene_id(gene_id))
        return sequence

    def has(self, gene_id: str) -> bool:
        return self.get(gene_id) is not None


def read_cds_fasta(
    path: str | Path, wanted_ids: Iterable[str] | None = None
) -> CdsSource:
    """Read CDS FASTA, indexing NCBI protein_id aliases as well as names."""
    wanted = (
        {normalize_gene_id(gene_id) for gene_id in wanted_ids}
        if wanted_ids is not None
        else None
    )
    sequences: dict[str, str] = {}
    aliases: list[str] = []
    chunks: list[str] = []

    def flush() -> None:
        if not aliases or not _wanted_match(aliases, wanted):
            return
        sequence = "".join(chunks)
        for alias in aliases:
            sequences.setdefault(alias, sequence)
            sequences.setdefault(normalize_gene_id(alias), sequence)

    with _open_text(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                header = line[1:]
                aliases = header.split()[:1]
                for field in header.split()[1:]:
                    if field.startswith("[protein_id="):
                        aliases.append(
                            field[len("[protein_id=") :].removesuffix("]")
                        )
                chunks = []
            else:
                chunks.append(line.upper())
    flush()
    return CdsSource(sequences, source=str(path))


def build_cds_source(
    *,
    fasta: str | Path | None = None,
    gff: str | Path | None = None,
    cds: str | Path | None = None,
    wanted_ids: Iterable[str] | None = None,
) -> CdsSource:
    """Build a CDS source from either a CDS FASTA or genome + annotation."""
    if cds is not None:
        return read_cds_fasta(cds, wanted_ids)
    if fasta is None or gff is None:
        raise ValueError("provide --cds or both --fasta and --gff")
    segments = read_gene_segments(gff, wanted_ids)
    chromosomes = read_fasta(fasta)
    extracted: dict[int, str | None] = {}
    sequences: dict[str, str] = {}
    for gene_id, group in segments.items():
        key = id(group)
        if key not in extracted:
            extracted[key] = group.extract(chromosomes)
        sequence = extracted[key]
        if sequence is not None and len(sequence) >= 3:
            sequences[gene_id] = sequence
    if not sequences:
        logger.warning(
            "no CDS extracted from %s with %s; check the id scheme and "
            "the annotation's CDS/mRNA features",
            fasta,
            gff,
        )
    return CdsSource(sequences, source=f"{fasta}+{gff}")


@dataclass(frozen=True)
class CollPair:
    """One collinear anchor pair tied to its source block."""

    id1: str
    id2: str
    block: str


def read_coll_pairs(paths: Iterable[str | Path]) -> list[CollPair]:
    """Read anchor pairs from one or more .coll files, deduplicated.

    Pairs are unordered for deduplication (a self-collinearity run may
    emit both orientations), keeping the first orientation and block.
    ``id1 == id2`` rows are retained here: they are self-diagonal pairs
    in a self-comparison, but legitimate orthologs in simulator-style
    panels where both genomes share gene ids. The caller drops them only
    when both sides resolve to the same CDS source.
    """
    pairs: list[CollPair] = []
    seen: set[tuple[str, str]] = set()
    for path in paths:
        blocks = read_coll_block_anchors(path)
        for number, anchors in blocks.items():
            label = f"{Path(path).name}:{number}"
            for id1, id2 in anchors:
                key = (
                    (id1, id2) if id1 <= id2 else (id2, id1)
                )
                if key in seen:
                    continue
                seen.add(key)
                pairs.append(CollPair(id1=id1, id2=id2, block=label))
    return pairs


__all__ = [
    "CdsSource",
    "CollPair",
    "GeneSegments",
    "build_cds_source",
    "normalize_gene_id",
    "read_cds_fasta",
    "read_coll_pairs",
    "read_fasta",
    "read_gene_segments",
]
