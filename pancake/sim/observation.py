#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Observation-error layer of the simulator (ARCHITECTURE §2.2, layer 2).

Turns a *true* realized genome into what an assembly pipeline would
actually hand the reconstructor. The true-history layer stays
unimpeached: every error here is an artefact of sequencing, assembly
and annotation, applied to the observable channels only.

Errors implemented (each an explicit, recorded rate):

* ``divergence_rate`` — per-base substitutions in gene bodies,
  independently per genome (homologs drift apart; spacers are unique
  background anyway);
* ``its_loss_prob`` / ``its_degrade_prob`` — a true fusion scar is
  wiped out or shortened (ancient scars degrade; absence of an array
  must never be read back as absence of the fusion);
* ``telomere_trim_prob`` — a terminal array is truncated below the
  calling threshold (array collapse);
* ``its_noise_count`` — non-fusion internal telomere arrays inserted
  into spacers (false-ITS negative control for evidence scanning);
* ``gene_missing_rate`` — annotation dropout: the sequence stays, the
  mRNA row disappears (collinearity gaps, ``unknown`` regions);
* ``fragment_breaks_per_mbp`` — the chromosome is broken into
  scaffolds at gene-boundary positions (scaffold ends lose telomeres —
  observability boundary, §6);
* ``chimera_rate`` — one chimeric join fuses two scaffolds head-to-tail
  (misassembly; a false adjacency plus a composite family container).

Every applied edit is logged; the truth channel
(``truth/*.telomeres.bed``, karyotypes, events) is written by
:mod:`pancake.sim.run` from the *unmodified* genome. All operations are
deterministic given the rng; gene-coordinate-preserving edits run
in-place first, coordinate-shifting edits (fragmentation, chimera) last.
"""

from __future__ import annotations

import random
from dataclasses import dataclass, field

from pancake.sim.sequence import Genome, GeneRecord, revcomp

_BASES = "ACGT"


@dataclass
class ObservationConfig:
    divergence_rate: float = 0.0
    its_loss_prob: float = 0.0
    its_degrade_prob: float = 0.0
    telomere_trim_prob: float = 0.0
    its_noise_count: int = 0
    gene_missing_rate: float = 0.0
    fragment_breaks_per_mbp: float = 0.0
    chimera_rate: float = 0.0
    telomere_motif: str = "TTTAGGG"

    def as_dict(self) -> dict:
        return dict(
            divergence_rate=self.divergence_rate,
            its_loss_prob=self.its_loss_prob,
            its_degrade_prob=self.its_degrade_prob,
            telomere_trim_prob=self.telomere_trim_prob,
            its_noise_count=self.its_noise_count,
            gene_missing_rate=self.gene_missing_rate,
            fragment_breaks_per_mbp=self.fragment_breaks_per_mbp,
            chimera_rate=self.chimera_rate,
            telomere_motif=self.telomere_motif,
        )


@dataclass
class ScaffoldMapping:
    """Truth mapping of one observed scaffold (§2.0 coordinate honesty).

    Empty ``true_chr`` marks a mixed chimeric scaffold that cannot be
    represented by one source coordinate system.
    """

    scaffold: str
    true_chr: str
    true_start: int  # 0-based, offset of the scaffold in the true chromosome
    length: int


@dataclass
class ObservationResult:
    genome: Genome  # observed: scaffolds, surviving annotation, edited sequence
    scaffolds: list[ScaffoldMapping] = field(default_factory=list)
    log: list[str] = field(default_factory=list)


# ------------------------------------------------------------------ edits
def _mutate_span(seq: list[str], start: int, end: int, rate: float, rng: random.Random) -> int:
    """Substitute bases in seq[start:end] with probability ``rate``; returns
    the number of substitutions. Coordinates never shift."""
    subs = 0
    for i in range(start, end):
        if rng.random() < rate:
            old = seq[i]
            seq[i] = rng.choice([b for b in _BASES if b != old])
            subs += 1
    return subs


def _overwrite_span(seq: list[str], start: int, text: str) -> None:
    seq[start : start + len(text)] = list(text)


def _spacer_intervals(genes: list[GeneRecord]) -> list[tuple[int, int]]:
    """Intergenic gaps (0-based half-open) of one scaffold, gene-free."""
    ordered = sorted(genes, key=lambda g: g.start)
    intervals = []
    for left, right in zip(ordered, ordered[1:]):
        start = left.end
        if right.start > start + 150:  # need room for a short array + flanks
            intervals.append((start, right.start - 1))
    return intervals


def observe_genome(
    true_genome: Genome,
    cfg: ObservationConfig,
    rng: random.Random,
) -> ObservationResult:
    """Apply the observation-error model to one realized genome."""
    result = ObservationResult(
        genome=Genome(
            name=true_genome.name,
            sequences={chr_id: list(seq) for chr_id, seq in true_genome.sequences.items()},
            genes=[
                GeneRecord(g.gene_id, g.ortholog, g.chr, g.start, g.end, g.strand)
                for g in true_genome.genes
            ],
        )
    )
    log = result.log
    observed = result.genome

    # 1. divergence: independent gene-body substitutions per occurrence
    if cfg.divergence_rate > 0:
        subs = 0
        by_chr_genes: dict[str, list[GeneRecord]] = {}
        for gene in observed.genes:
            by_chr_genes.setdefault(gene.chr, []).append(gene)
        for chr_id, seq_list in observed.sequences.items():
            for gene in by_chr_genes.get(chr_id, ()):
                subs += _mutate_span(seq_list, gene.start - 1, gene.end,
                                     cfg.divergence_rate, rng)
        log.append(f"divergence: {subs} substitutions at rate {cfg.divergence_rate}")

    # 2. ITS scars degrade or vanish (sequence-level; truth keeps the marker)
    its_by_chr: dict[str, list[tuple[int, int]]] = {}
    for chr_id, start, end in true_genome.its:
        its_by_chr.setdefault(chr_id, []).append((start, end))
    motif = cfg.telomere_motif
    for chr_id, spans in sorted(its_by_chr.items()):
        seq_list = observed.sequences[chr_id]
        for start, end in spans:
            draw = rng.random()
            if draw < cfg.its_loss_prob:
                _overwrite_span(seq_list, start,
                                "".join(rng.choice(_BASES) for _ in range(end - start)))
                log.append(f"its_loss: {chr_id}:{start}-{end}")
            elif draw < cfg.its_loss_prob + cfg.its_degrade_prob:
                unit = len(motif)
                kept = unit * 3  # a 3-unit remnant stays below strong evidence
                degraded = (motif * 3) + revcomp(motif * 3)
                _overwrite_span(seq_list, start, degraded + "".join(
                    rng.choice(_BASES) for _ in range((end - start) - len(degraded))))
                log.append(f"its_degrade: {chr_id}:{start}-{end} -> {kept * 2}bp")

    # 3. terminal telomere array collapse, using the realized truth spans
    unit = len(motif)
    for chr_id, start, end in true_genome.telomeres:
        seq_list = observed.sequences[chr_id]
        array_len = end - start
        if array_len < 2 * unit or rng.random() >= cfg.telomere_trim_prob:
            continue
        if start == 0:
            trimmed = motif * 2
            replacement = trimmed + "".join(
                rng.choice(_BASES) for _ in range(array_len - len(trimmed))
            )
            side = "L"
        else:
            trimmed = revcomp(motif * 2)
            replacement = "".join(
                rng.choice(_BASES) for _ in range(array_len - len(trimmed))
            ) + trimmed
            side = "R"
        _overwrite_span(seq_list, start, replacement)
        log.append(f"telomere_trim: {chr_id} {side}")

    # 4. non-fusion internal arrays: overwrite spacer bases in place
    for _ in range(cfg.its_noise_count):
        chr_id = rng.choice(sorted(observed.sequences.keys()))
        genes = [g for g in observed.genes if g.chr == chr_id]
        if not genes:
            continue
        seq_list = observed.sequences[chr_id]
        gaps = _spacer_intervals(genes)
        if not gaps:
            continue
        start, _end = rng.choice(gaps)
        array = motif * rng.randint(3, 6)
        _overwrite_span(seq_list, start, array + revcomp(array))
        log.append(f"its_noise: {chr_id}:{start} ({len(array) * 2}bp, no fusion)")

    # 5. annotation dropout: sequence unchanged, mRNA row gone
    if cfg.gene_missing_rate > 0:
        kept = []
        for gene in observed.genes:
            if rng.random() < cfg.gene_missing_rate:
                log.append(f"gene_missing: {gene.chr}:{gene.gene_id}")
            else:
                kept.append(gene)
        observed.genes = kept

    # 6. fragmentation: break chromosomes at gene-boundary gaps
    if cfg.fragment_breaks_per_mbp > 0:
        result.genome, mappings, frag_log = _fragment(observed, cfg, rng)
        result.scaffolds.extend(mappings)
        log.extend(frag_log)
        observed = result.genome

    # 7. chimeric join: append the head of one scaffold onto another
    if cfg.chimera_rate > 0 and rng.random() < cfg.chimera_rate:
        names = sorted(observed.sequences.keys())
        if len(names) >= 2:
            donor_name = rng.choice(names[1:])
            acceptor_name = names[0]
            joined = _chimera_join(observed, acceptor_name, donor_name, rng, log)
            if joined is not None:
                if not result.scaffolds:
                    result.scaffolds = [
                        ScaffoldMapping(name, name, 0, len(seq))
                        for name, seq in observed.sequences.items()
                    ]
                updated = []
                for mapping in result.scaffolds:
                    if mapping.scaffold == acceptor_name:
                        updated.append(
                            ScaffoldMapping(
                                acceptor_name,
                                "",
                                0,
                                len(observed.sequences[acceptor_name]),
                            )
                        )
                    elif mapping.scaffold == donor_name:
                        if donor_name not in observed.sequences:
                            continue
                        updated.append(
                            ScaffoldMapping(
                                donor_name,
                                mapping.true_chr,
                                mapping.true_start + joined,
                                len(observed.sequences[donor_name]),
                            )
                        )
                    else:
                        updated.append(mapping)
                result.scaffolds = updated

    # finalize: sequence lists back to strings
    for chr_id, seq_list in result.genome.sequences.items():
        result.genome.sequences[chr_id] = "".join(seq_list)
    return result


# -------------------------------------------------- coordinate-shifting ops
def _fragment(
    observed: Genome, cfg: ObservationConfig, rng: random.Random
) -> tuple[Genome, list[ScaffoldMapping], list[str]]:
    """Break each chromosome into scaffolds at gene-boundary gaps."""
    out = Genome(name=observed.name, genes=list(observed.genes))
    mappings: list[ScaffoldMapping] = []
    log: list[str] = []
    for chr_id in sorted(observed.sequences.keys()):
        seq_list = observed.sequences[chr_id]
        chr_len = len(seq_list)
        n_breaks = max(
            0,
            int(rng.gauss(cfg.fragment_breaks_per_mbp * chr_len / 1e6, 0.7)),
        )
        genes = [g for g in observed.genes if g.chr == chr_id]
        ordered = sorted(genes, key=lambda g: g.start)
        if n_breaks == 0 or len(ordered) < 2:
            mappings.append(ScaffoldMapping(chr_id, chr_id, 0, chr_len))
            out.sequences[chr_id] = seq_list
            continue
        # break at gene boundaries: between gene i-end and gene i+1-start
        joints = []
        for a, b in zip(ordered, ordered[1:]):
            if b.start > a.end + 1:
                joints.append(a.end)  # 0-based half-open cut position
        rng.shuffle(joints)
        cuts = sorted(joints[: min(n_breaks, len(joints))])
        prev = 0
        for k, cut in enumerate(cuts + [chr_len], start=1):
            frag_id = f"{chr_id}_frag{k}"
            out.sequences[frag_id] = seq_list[prev:cut]
            offset = prev
            for gene in ordered:
                if prev <= gene.start - 1 < cut:
                    gene.chr = frag_id
                    gene.start -= offset
                    gene.end -= offset
            mappings.append(ScaffoldMapping(frag_id, chr_id, offset, cut - prev))
            log.append(f"fragment: {chr_id}:{prev}-{cut} -> {frag_id}")
            prev = cut
        # GeneRecord objects are shared with ``observed.genes``; their chr,
        # start and end were updated in place above.
    return out, mappings, log


def _chimera_join(
    observed: Genome, acceptor: str, donor: str, rng: random.Random, log: list[str]
) -> int | None:
    """Append the donor's head (up to a random gene boundary) onto the
    acceptor scaffold — the classic head-to-tail misassembly. The donor
    tail, if any, remains as a truncated scaffold. Returns the donor cut
    offset for scaffold-map updates, or ``None`` when no join is possible."""
    acc_seq = observed.sequences[acceptor]
    don_seq = observed.sequences[donor]
    donor_genes = sorted(
        [g for g in observed.genes if g.chr == donor], key=lambda g: g.start
    )
    if not donor_genes:
        return None
    cut_gene = rng.choice(donor_genes)
    cut = cut_gene.end  # 0-based; keep the cut gene inside the donor part
    observed.sequences[acceptor] = acc_seq + don_seq[:cut]
    offset = len(acc_seq)
    tail_genes = []
    for gene in donor_genes:
        if gene.start - 1 < cut:
            gene.chr = acceptor
            gene.start += offset
            gene.end += offset
        else:
            tail_genes.append(gene)
    if tail_genes:
        tail = don_seq[cut:]
        observed.sequences[donor] = tail
        for gene in tail_genes:
            gene.start -= cut
            gene.end -= cut
    else:
        del observed.sequences[donor]
    log.append(
        f"chimera: {donor}:1-{cut} appended onto {acceptor} "
        f"(false adjacency; misassembly)"
    )
    return cut
