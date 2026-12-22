#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Sequence realization of simulated karyotypes.

Turns each node's karyotype into a nucleotide genome a real pipeline
could ingest: gene sequences (identical across descendants — the v1
homology model), random intergenic spacers, reverse-complement
realization of minus-strand genes, telomeric repeat arrays capping both
ends of every extant chromosome, interstitial-telomere scars at fusion
junctions (the ``~`` markers left by the engine) and centromeric
monomer arrays at the ``^`` markers.

Outputs per genome: FASTA (one record per chromosome), GFF3 (mRNA rows
keyed by unique per-genome gene ids), and BED tracks for telomeres and
centromeres. Everything is a deterministic function of (karyotype,
gene sequences, rng seed).
"""

from __future__ import annotations

import random
from dataclasses import dataclass, field

from .model import CEN, ITS, Karyotype, is_gene

_BASES = "ACGT"
_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


@dataclass
class SequenceConfig:
    gene_len_mean: int = 1000
    gene_len_sd: int = 250
    gene_len_min: int = 300
    spacer_mean: int = 300
    spacer_sd: int = 100
    telomere_motif: str = "TTTAGGG"
    telomere_repeats: int = 300
    its_repeats: int = 30  # short head-to-head array at fusion junctions
    cen_monomer_len: int = 180
    cen_repeats: int = 60
    copy_divergence: float = 0.0  # reserved; must stay 0.0 in v1


@dataclass
class GeneRecord:
    """One mRNA row of a realized genome."""

    gene_id: str  # unique within the genome
    ortholog: str  # root gene name (the homology group)
    chr: str
    start: int  # 1-based inclusive
    end: int
    strand: str


@dataclass
class Genome:
    """A realized genome: sequences plus feature tables.

    ``telomeres`` / ``centromeres`` / ``its`` are 0-based half-open truth
    records of the structural arrays (telomere ends, centromere markers,
    interstitial-telomere scars) — truth channel, never an observation.
    """

    name: str
    sequences: dict[str, str] = field(default_factory=dict)
    genes: list[GeneRecord] = field(default_factory=list)
    telomeres: list[tuple[str, int, int]] = field(default_factory=list)
    centromeres: list[tuple[str, int, int]] = field(default_factory=list)
    its: list[tuple[str, int, int]] = field(default_factory=list)


def generate_gene_sequences(
    root_karyo: Karyotype, cfg: SequenceConfig, rng: random.Random
) -> dict[str, str]:
    """One synthetic CDS per root gene (root names = homology groups)."""
    seqs: dict[str, str] = {}
    for genes in root_karyo.values():
        for item in genes:
            if not is_gene(item) or item[0] in seqs:
                continue
            length = max(
                cfg.gene_len_min,
                int(rng.gauss(cfg.gene_len_mean, cfg.gene_len_sd)),
            )
            seqs[item[0]] = "".join(rng.choice(_BASES) for _ in range(length))
    return seqs


def _rand_len(mean: int, sd: int, rng: random.Random, floor: int = 20) -> int:
    return max(floor, int(rng.gauss(mean, sd)))


def realize_genome(
    name: str,
    karyo: Karyotype,
    gene_seqs: dict[str, str],
    cfg: SequenceConfig,
    rng: random.Random,
) -> Genome:
    """Realize one karyotype as FASTA/GFF-coordinate records.

    Gene ids: first occurrence of a root gene keeps its name; further
    occurrences (WGD copies) get ``<name>_c2``, ``<name>_c3``..., all
    carrying identical sequence in v1.
    """
    genome = Genome(name=name)
    telomere_len = len(cfg.telomere_motif) * cfg.telomere_repeats
    its_len = 2 * len(cfg.telomere_motif) * cfg.its_repeats
    cen_array: str | None = None  # one monomer array per genome (one family)
    seen: dict[str, int] = {}

    for chr_id in sorted(karyo.keys()):
        items = karyo[chr_id]
        parts: list[str] = [cfg.telomere_motif * cfg.telomere_repeats]
        pos = telomere_len + 1  # 1-based coordinate of the next base

        for i, item in enumerate(items):
            if item == ITS:
                array = cfg.telomere_motif * cfg.its_repeats
                start = pos
                parts.append(array + revcomp(array))
                pos += its_len
                genome.its.append((chr_id, start - 1, pos - 1))
            elif item == CEN:
                if cen_array is None:
                    cen_array = "".join(
                        rng.choice(_BASES) for _ in range(cfg.cen_monomer_len)
                    )
                start = pos
                parts.append(cen_array * cfg.cen_repeats)
                pos += len(cen_array) * cfg.cen_repeats
                # 0-based half-open (§3 coordinate contract)
                genome.centromeres.append((chr_id, start - 1, pos - 1))
            elif is_gene(item):
                gene_name, strand = item
                nth = seen.get(gene_name, 0) + 1
                seen[gene_name] = nth
                gene_id = gene_name if nth == 1 else f"{gene_name}_c{nth}"
                seq = gene_seqs[gene_name]
                start = pos
                pos += len(seq)
                end = pos - 1
                parts.append(seq if strand == "+" else revcomp(seq))
                genome.genes.append(
                    GeneRecord(gene_id, gene_name, chr_id, start, end, strand)
                )
            else:  # pragma: no cover - unknown marker kinds are a bug
                raise ValueError(f"unknown karyotype item: {item!r}")

            if i < len(items) - 1:
                spacer = "".join(
                    rng.choice(_BASES)
                    for _ in range(_rand_len(cfg.spacer_mean, cfg.spacer_sd, rng))
                )
                parts.append(spacer)
                pos += len(spacer)

        parts.append(cfg.telomere_motif * cfg.telomere_repeats)
        sequence = "".join(parts)
        genome.sequences[chr_id] = sequence
        # 0-based half-open (§3 coordinate contract)
        genome.telomeres.append((chr_id, 0, telomere_len))
        genome.telomeres.append((chr_id, len(sequence) - telomere_len, len(sequence)))
    return genome
