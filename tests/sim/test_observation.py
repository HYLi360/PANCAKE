#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Observation-error layer: each error type in isolation + invariants."""

import random

from pancake.evidence import EvidenceConfig, scan_genome
from pancake.sim.mockblast import homology_pairs, homology_pairs_fuzzy
from pancake.sim.observation import (
    ObservationConfig,
    _spacer_intervals,
    observe_genome,
)
from pancake.sim.sequence import (
    SequenceConfig,
    generate_gene_sequences,
    realize_genome,
)
from pancake.sim.model import CEN, ITS


def _toy_genome(seed=1, its_prob=1.0, n_chr=2):
    karyo = {
        "A": [("a1", "+"), ("a2", "+"), ITS, ("a3", "+"), ("a4", "-")],
        "B": [("b1", "-"), CEN, ("b2", "+"), ("b3", "+"), ("b4", "+")],
    }
    seq_cfg = SequenceConfig(
        telomere_repeats=20, its_repeats=8, cen_repeats=10,
        gene_len_mean=150, gene_len_sd=0, gene_len_min=150,
        spacer_mean=200, spacer_sd=0,
    )
    gene_seqs = generate_gene_sequences(karyo, seq_cfg, random.Random(seed + 1))
    genome = realize_genome("T", karyo, gene_seqs, seq_cfg, random.Random(seed + 2))
    return genome, gene_seqs, seq_cfg


def test_no_error_config_is_identity(tmp_path):
    genome, gene_seqs, _cfg = _toy_genome()
    observed = observe_genome(genome, ObservationConfig(), random.Random(9)).genome
    assert observed.sequences == genome.sequences
    assert len(observed.genes) == len(genome.genes)
    assert [g.gene_id for g in observed.genes] == [g.gene_id for g in genome.genes]


def test_divergence_is_in_place_and_per_genome_random(tmp_path):
    genome, _seqs, _cfg = _toy_genome()
    result = observe_genome(
        genome, ObservationConfig(divergence_rate=0.1), random.Random(5)
    )
    for chr_id in genome.sequences:
        assert len(result.genome.sequences[chr_id]) == len(genome.sequences[chr_id])
    diffs = sum(
        1
        for a, b in zip(genome.sequences["A"], result.genome.sequences["A"])
        if a != b
    )
    assert diffs > 10
    # coordinates unchanged: every gene of chr A still sits on chr A
    for gene in result.genome.genes:
        if gene.gene_id.startswith("a"):
            assert gene.chr == "A" and gene.start > 0


def test_exact_mockblast_fails_but_fuzzy_recovers_under_divergence(tmp_path):
    genome, gene_seqs, _cfg = _toy_genome(seed=2)
    obs_a = observe_genome(genome, ObservationConfig(divergence_rate=0.03),
                           random.Random(11)).genome
    obs_b = observe_genome(genome, ObservationConfig(divergence_rate=0.03),
                           random.Random(12)).genome
    # exact matching between two independently mutated genomes finds little
    pairs_exact = homology_pairs(_gene_seqs_of(obs_a), _gene_seqs_of(obs_b))
    pairs_fuzzy = homology_pairs_fuzzy(
        _gene_seqs_of(obs_a), _gene_seqs_of(obs_b)
    )
    assert len(pairs_exact) < 5
    assert len(pairs_fuzzy) >= 8  # 8 ortholog pairs exist


def _gene_seqs_of(genome):
    import pancake.sim.mockblast as mb

    # build fasta+gff in memory via tmp — simplest: write to temp dir
    from pathlib import Path

    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        fasta = Path(tmp) / "g.fasta"
        from pancake.sim.writer import write_fasta, write_gff3

        write_fasta(fasta, genome.sequences)
        gff = Path(tmp) / "g.gff3"
        write_gff3(gff, genome)
        return mb.gene_sequences(fasta, gff)


def test_its_loss_and_degrade_are_observable(tmp_path):
    genome, _seqs, _cfg = _toy_genome()
    cfg = ObservationConfig(its_loss_prob=1.0)
    observed = observe_genome(genome, cfg, random.Random(3))
    fasta = tmp_path / "g.fasta"
    from pancake.sim.writer import write_fasta

    write_fasta(fasta, observed.genome.sequences)
    report = scan_genome(fasta, EvidenceConfig(its_min_units=3))
    a_spans = {(r.start, r.end) for r in report.its()}
    true_spans = {(s, e) for _c, s, e in genome.its}
    # the scar was overwritten with random bases: no exact internal array
    assert not (a_spans & true_spans)


def test_noise_its_creates_false_internal_arrays(tmp_path):
    genome, _seqs, _cfg = _toy_genome(seed=4)
    observed = observe_genome(
        genome, ObservationConfig(its_noise_count=2), random.Random(7)
    )
    fasta = tmp_path / "g.fasta"
    from pancake.sim.writer import write_fasta

    write_fasta(fasta, observed.genome.sequences)
    report = scan_genome(fasta, EvidenceConfig(its_min_units=3))
    noise = [r for r in report.its()]
    true_n = len(genome.its)
    assert len(noise) >= true_n + 1, "noise arrays must show up as candidates"


def test_fragmentation_maps_and_renames(tmp_path):
    genome, _seqs, _cfg = _toy_genome(seed=5)
    result = observe_genome(
        genome, ObservationConfig(fragment_breaks_per_mbp=30), random.Random(8)
    )
    observed = result.genome
    assert len(observed.sequences) >= len(genome.sequences)
    # every true base is preserved across the scaffolds, in order
    by_true = {}
    for m in result.scaffolds:
        seq = observed.sequences[m.scaffold]
        assert len(seq) == m.length
        by_true.setdefault(m.true_chr, {})[m.true_start] = seq
    for chr_id, chunks in by_true.items():
        rebuilt = "".join(chunks[pos] for pos in sorted(chunks))
        assert rebuilt == genome.sequences[chr_id]
    # gene records were re-parented to scaffolds
    assert {g.chr for g in observed.genes} <= set(observed.sequences)


def test_gene_dropout_keeps_sequence(tmp_path):
    genome, _seqs, _cfg = _toy_genome()
    observed = observe_genome(
        genome, ObservationConfig(gene_missing_rate=0.5), random.Random(6)
    ).genome
    assert len(observed.genes) < len(genome.genes)
    assert sum(len(s) for s in observed.sequences.values()) == sum(
        len(s) for s in genome.sequences.values()
    )


def test_chimera_joins_two_scaffolds(tmp_path):
    genome, _seqs, _cfg = _toy_genome(seed=7)
    observed = observe_genome(
        genome, ObservationConfig(chimera_rate=1.0), random.Random(10)
    ).genome
    # no gene lost, sequences possibly re-partitioned (donor tail kept)
    assert len(observed.genes) == len(genome.genes)
    # the acceptor scaffold now hosts genes of two different families —
    # the false adjacency
    family_letters = {
        g.gene_id[0] for g in observed.genes if g.chr == "A"
    }
    assert len(family_letters) >= 2, "chimera must merge content of both arms"


def test_telomere_trim_uses_true_array_lengths(tmp_path):
    genome, _seqs, _cfg = _toy_genome(seed=12)
    result = observe_genome(
        genome, ObservationConfig(telomere_trim_prob=1.0), random.Random(13)
    )
    trims = [line for line in result.log if line.startswith("telomere_trim:")]
    assert len(trims) == len(genome.telomeres)
    from pancake.sim.writer import write_fasta

    fasta = tmp_path / "trimmed.fasta"
    write_fasta(fasta, result.genome.sequences)
    report = scan_genome(
        fasta, EvidenceConfig(assembly_level="chromosome", telomere_min_units=5)
    )
    assert all(
        row.telomere_left != "present" and row.telomere_right != "present"
        for row in report.qc
    )


def test_noise_spacers_exclude_terminal_telomeres():
    from pancake.sim.sequence import GeneRecord

    genes = [
        GeneRecord("g1", "g1", "A", 201, 300, "+"),
        GeneRecord("g2", "g2", "A", 601, 700, "+"),
    ]
    assert _spacer_intervals(genes) == [(300, 600)]


def test_chimera_after_fragmentation_has_honest_mixed_mapping():
    genome, _seqs, _cfg = _toy_genome(seed=15)
    result = observe_genome(
        genome,
        ObservationConfig(fragment_breaks_per_mbp=30, chimera_rate=1.0),
        random.Random(16),
    )
    mixed = [m for m in result.scaffolds if not m.true_chr]
    assert len(mixed) == 1
    assert mixed[0].length == len(result.genome.sequences[mixed[0].scaffold])
    assert any(line.startswith("chimera:") for line in result.log)
