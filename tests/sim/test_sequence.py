#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Sequence realization: coordinates, strands, telomeres, scars, centromeres."""

import random

from pancake.sim.engine import (
    EvolutionConfig,
    EvolutionEngine,
    build_tree,
    collapse_unary,
)
from pancake.sim.model import CEN, ITS
from pancake.sim.sequence import (
    SequenceConfig,
    generate_gene_sequences,
    realize_genome,
    revcomp,
)


def _realized_leaf(seed=5):
    cfg = EvolutionConfig(
        num_species=2,
        num_ancestor_chromosomes=2,
        min_genes_per_chr=30,
        max_genes_per_chr=50,
        eej_prob=0.9,
        ncf_prob=0.5,
        its_prob=1.0,
        wgd_probability=0.0,
        inversion_prob=0.7,
        outgroup=False,
    )
    rng = random.Random(seed)
    engine = EvolutionEngine(cfg, rng)
    root = engine.init_root()
    tree = collapse_unary(build_tree(cfg, random.Random(seed)))
    engine.apply_evolution(tree, root, set(), {})
    seq_cfg = SequenceConfig(telomere_repeats=50, its_repeats=10, cen_repeats=20)
    gene_seqs = generate_gene_sequences(root, seq_cfg, random.Random(seed + 1))
    leaf = tree.get_leaves()[0].name
    genome = realize_genome(
        leaf, engine.node_karyotypes[leaf], gene_seqs, seq_cfg, random.Random(seed + 2)
    )
    return engine, engine.node_karyotypes[leaf], gene_seqs, genome, seq_cfg


def test_telomeres_cap_both_ends():
    _engine, karyo, _seqs, genome, seq_cfg = _realized_leaf()
    motif = seq_cfg.telomere_motif * seq_cfg.telomere_repeats
    assert set(genome.sequences) == set(karyo.keys())
    for chr_id, seq in genome.sequences.items():
        assert seq.startswith(motif)
        assert seq.endswith(motif)


def test_gene_coordinates_recover_sequences_strand_aware():
    _engine, karyo, gene_seqs, genome, _cfg = _realized_leaf()
    by_id = {g.gene_id: g for g in genome.genes}
    assert len(by_id) == len(genome.genes)  # ids unique
    n_expected = sum(len([i for i in items if i not in (CEN, ITS)]) for items in karyo.values())
    assert len(genome.genes) == n_expected
    for gene in genome.genes:
        sub = genome.sequences[gene.chr][gene.start - 1 : gene.end]
        expected = gene_seqs[gene.ortholog]
        assert sub == (expected if gene.strand == "+" else revcomp(expected))


def test_centromere_markers_realize_as_repeat_arrays():
    _engine, karyo, _seqs, genome, _cfg = _realized_leaf()
    n_cen = sum(items.count(CEN) for items in karyo.values())
    assert len(genome.centromeres) == n_cen
    for chr_id, start, end in genome.centromeres:
        assert start >= 0 and end > start
        length = end - start  # 0-based half-open
        assert length == 180 * 20  # monomer_len * cen_repeats


def test_its_markers_realize_as_head_to_head_arrays():
    karyo = {"A": [("g1", "+"), ITS, ("g2", "+")]}
    seq_cfg = SequenceConfig(
        telomere_repeats=5, its_repeats=3, gene_len_mean=20, gene_len_sd=0,
        gene_len_min=20, spacer_mean=10, spacer_sd=0,
    )
    gene_seqs = {"g1": "ACGTACGTAC", "g2": "TTTGGGCCAA"}
    genome = realize_genome("S", karyo, gene_seqs, seq_cfg, random.Random(0))
    array = seq_cfg.telomere_motif * seq_cfg.its_repeats
    needle = array + revcomp(array)
    assert genome.sequences["A"].count(needle) == 1


def test_two_adjacent_scars_both_realize():
    karyo = {"A": [("g1", "+"), ITS, ITS, ("g2", "+")]}
    seq_cfg = SequenceConfig(
        telomere_repeats=5, its_repeats=3, gene_len_mean=20, gene_len_sd=0,
        gene_len_min=20, spacer_mean=10, spacer_sd=0,
    )
    gene_seqs = {"g1": "ACGTACGTAC", "g2": "TTTGGGCCAA"}
    genome = realize_genome("S", karyo, gene_seqs, seq_cfg, random.Random(0))
    array = seq_cfg.telomere_motif * seq_cfg.its_repeats
    needle = array + revcomp(array)
    assert genome.sequences["A"].count(needle) == 2


def test_minus_strand_gene_is_reverse_complemented():
    karyo = {"A": [("g1", "+"), ("g2", "-")]}
    seq_cfg = SequenceConfig(
        telomere_repeats=5, gene_len_mean=60, gene_len_sd=0, gene_len_min=60,
        spacer_mean=20, spacer_sd=0,
    )
    gene_seqs = {"g1": "ACGTACGTAC", "g2": "GGGGCCCCAA"}
    genome = realize_genome("S", karyo, gene_seqs, seq_cfg, random.Random(0))
    seq = genome.sequences["A"]
    telo = seq_cfg.telomere_motif * seq_cfg.telomere_repeats
    body = seq[len(telo) : len(seq) - len(telo)]
    g1, g2 = gene_seqs["g1"], revcomp(gene_seqs["g2"])
    assert body.startswith(g1)
    assert body.endswith(g2)
    assert len(body) == len(g1) + len(g2) + 20  # one 20bp spacer


def test_wgd_copies_get_suffixed_ids_and_identical_sequence():
    karyo = {"A_1": [("g1", "+")], "A_2": [("g1", "+")]}
    seq_cfg = SequenceConfig(
        telomere_repeats=5, gene_len_mean=40, gene_len_sd=0, gene_len_min=40,
        spacer_mean=20, spacer_sd=0,
    )
    gene_seqs = {"g1": "ACGTACGTACGTACGTACGT"}
    genome = realize_genome("S", karyo, gene_seqs, seq_cfg, random.Random(0))
    ids = sorted(g.gene_id for g in genome.genes)
    assert ids == ["g1", "g1_c2"]
    for gene in genome.genes:
        sub = genome.sequences[gene.chr][gene.start - 1 : gene.end]
        assert sub == gene_seqs["g1"]


def test_revcomp_roundtrip():
    assert revcomp("ACGTN") == "NACGT"
