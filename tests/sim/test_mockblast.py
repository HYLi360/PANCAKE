#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Mock aligner: grouping, self/cross modes, outfmt-6 round trip."""

from pathlib import Path

from pancake.sim.mockblast import (
    gene_sequences,
    homology_pairs,
    read_fasta,
    write_blast_tsv,
)
from pancake.sim.sequence import revcomp


def _write_genome(
    tmp_path: Path,
    name: str,
    genes: dict[str, str],
    layout: list[tuple[str, str, str]],
) -> tuple[Path, Path]:
    """Write one fasta+gff3 pair; layout is (chr, gene_id, strand).

    Mimics the simulator's realization: the stored genomic sequence of a
    minus-strand gene is the reverse complement of the canonical
    sequence, so strand-aware extraction recovers the latter.
    """
    parts: dict[str, list[str]] = {}
    pos: dict[str, int] = {}
    rows = ["##gff-version 3\n"]
    for chr_id, gene_id, strand in layout:
        parts.setdefault(chr_id, ["ACGACGACGA"])
        pos.setdefault(chr_id, 11)
        seq = genes[gene_id]
        start = pos[chr_id]
        parts[chr_id].append(seq if strand == "+" else revcomp(seq))
        pos[chr_id] += len(seq)
        end = pos[chr_id] - 1
        rows.append(
            f"{chr_id}\tmock\tmRNA\t{start}\t{end}\t.\t{strand}\t.\tID={gene_id}\n"
        )
        parts[chr_id].append("TTGTTGTTGA")
        pos[chr_id] += 10
    fasta = tmp_path / f"{name}.fasta"
    with open(fasta, "w") as handle:
        for chr_id, chunks in parts.items():
            handle.write(f">{chr_id}\n{''.join(chunks)}\n")
    gff = tmp_path / f"{name}.gff3"
    gff.write_text("".join(rows))
    return fasta, gff


def test_self_mode_groups_identical_sequences(tmp_path):
    genes = {"g1": "ACCTGACCTGACCTG", "g2": "GGTTAGGTTAGGTTA", "g3": "ACCTGACCTGACCTG"}
    fasta, gff = _write_genome(
        tmp_path, "S", genes,
        [("c1", "g1", "+"), ("c1", "g2", "+"), ("c2", "g3", "+")],
    )
    seqs = gene_sequences(fasta, gff)
    assert seqs["g3"] == genes["g3"]
    pairs = {(a, b) for a, b, _s, _e in homology_pairs(seqs, None)}
    # only identical sequences pair up: g1~g3, never g1~g2
    assert ("g1", "g3") in pairs and ("g3", "g1") in pairs
    assert ("g1", "g2") not in pairs and ("g2", "g3") not in pairs
    assert ("g1", "g1") in pairs  # identity row present (engine filters it)


def test_minus_strand_extraction(tmp_path):
    genes = {"g1": "ACCTGACCTGACCTG"}
    fasta, gff = _write_genome(tmp_path, "S", genes, [("c1", "g1", "-")])
    seqs = gene_sequences(fasta, gff)
    assert seqs["g1"] == genes["g1"]


def test_cross_mode_and_engine_roundtrip(tmp_path):
    genes = {"a1": "ACCTGACCTGACCTGAA", "a2": "TTAGGTTAGGTTAGGCC"}
    fa1, g1 = _write_genome(tmp_path, "A", genes, [("c1", "a1", "+"), ("c2", "a2", "+")])
    fa2, g2 = _write_genome(tmp_path, "B", genes, [("k1", "a1", "-"), ("k2", "a2", "+")])
    pairs = homology_pairs(gene_sequences(fa1, g1), gene_sequences(fa2, g2))
    out = tmp_path / "pairs.tsv"
    write_blast_tsv(out, pairs)
    # the mock table must load through the real engine input path
    from pancake.coll.io import blast_from_tsv

    frame = blast_from_tsv(out)
    # cross mode pairs only identical sequences: a1~a1 and a2~a2
    assert set(frame["gene1"]) == {"a1", "a2"}
    assert set(frame["gene2"]) == {"a1", "a2"}
    assert len(frame) == 2
    assert (frame["bitscore"] > 0).all()


def test_read_fasta_headers(tmp_path):
    p = tmp_path / "mini.fasta"
    p.write_text(">chr1 desc here\nACGT\nGGTT\n>chr2\nAA\n")
    assert read_fasta(p) == {"chr1": "ACGTGGTT", "chr2": "AA"}
