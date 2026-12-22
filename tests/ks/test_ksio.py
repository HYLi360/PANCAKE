#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""CDS extraction (CDS/mRNA modes, strands, aliases) and coll pairs."""

from pathlib import Path

from pancake.ks.align import reverse_complement
from pancake.ks.io import (
    build_cds_source,
    read_cds_fasta,
    read_coll_pairs,
    read_gene_segments,
)


def _write_genome_with_cds(tmp_path: Path) -> tuple[Path, Path, dict[str, str]]:
    gene_a = "ATG" + "GCT" * 9
    coding_b = "ATG" + "AAA" * 10
    genomic_b = reverse_complement(coding_b)
    exon1 = "ATG" + "GCT" * 3
    exon2 = "GGG" * 4 + "TAA"
    spacer = "C" * 10
    intron = "T" * 7
    sequence = gene_a + spacer + genomic_b + spacer + exon1 + intron + exon2
    fasta = tmp_path / "genome.fa"
    fasta.write_text(">chr1\n" + sequence + "\n")

    a_start = 1
    b_start = len(gene_a) + len(spacer) + 1
    exon1_start = b_start + len(genomic_b) + len(spacer)
    exon2_start = exon1_start + len(exon1) + len(intron)
    gff = tmp_path / "genome.gff3"
    gff.write_text(
        "\n".join(
            [
                f"chr1\t.\tmRNA\t{a_start}\t{a_start + len(gene_a) - 1}\t.\t+\t.\tID=geneA",
                (
                    f"chr1\t.\tCDS\t{a_start}\t{a_start + len(gene_a) - 1}"
                    "\t.\t+\t0\tID=cdsA;Parent=geneA;protein_id=PROTA"
                ),
                (
                    f"chr1\t.\tmRNA\t{b_start}\t{b_start + len(genomic_b) - 1}"
                    "\t.\t-\t.\tID=geneB"
                ),
                (
                    f"chr1\t.\tCDS\t{b_start}\t{b_start + len(genomic_b) - 1}"
                    "\t.\t-\t0\tID=cdsB;Parent=geneB;protein_id=PROTB"
                ),
                (
                    f"chr1\t.\tmRNA\t{exon1_start}\t{exon2_start + len(exon2) - 1}"
                    "\t.\t+\t.\tID=geneC"
                ),
                (
                    f"chr1\t.\tCDS\t{exon1_start}\t{exon1_start + len(exon1) - 1}"
                    "\t.\t+\t0\tID=cdsC.1;Parent=geneC"
                ),
                (
                    f"chr1\t.\tCDS\t{exon2_start}\t{exon2_start + len(exon2) - 1}"
                    "\t.\t+\t0\tID=cdsC.2;Parent=geneC"
                ),
            ]
        )
        + "\n"
    )
    return fasta, gff, {
        "geneA": gene_a,
        "geneB": coding_b,
        "geneC": exon1 + exon2,
    }


def test_cds_mode_splices_exons_and_respects_strand(tmp_path):
    fasta, gff, expected = _write_genome_with_cds(tmp_path)
    source = build_cds_source(fasta=fasta, gff=gff)
    for gene, sequence in expected.items():
        assert source.get(gene) == sequence
    assert source.get("PROTA") == expected["geneA"]
    assert source.get("label|geneA") == expected["geneA"]
    assert source.get("missing") is None


def test_wanted_ids_limit_extraction(tmp_path):
    fasta, gff, expected = _write_genome_with_cds(tmp_path)
    source = build_cds_source(fasta=fasta, gff=gff, wanted_ids={"geneA"})
    assert source.get("geneA") == expected["geneA"]
    assert source.get("geneB") is None
    assert source.get("geneC") is None


def test_mrna_fallback_when_no_cds_features(tmp_path):
    sequence = "ATG" + "GCT" * 9
    fasta = tmp_path / "genome.fa"
    fasta.write_text(">chr1\n" + sequence + "\n")
    gff = tmp_path / "genome.gff3"
    gff.write_text(
        f"chr1\t.\tmRNA\t1\t{len(sequence)}\t.\t+\t.\tID=geneA\n"
    )
    source = build_cds_source(fasta=fasta, gff=gff)
    assert source.get("geneA") == sequence


def test_cds_fasta_reader_matches_prefixed_ids(tmp_path):
    cds = tmp_path / "cds.fa"
    cds.write_text(">mcy1|geneA description\nATGGCT\n>geneB\nATGGCC\n")
    source = read_cds_fasta(cds)
    assert source.get("geneA") == "ATGGCT"
    assert source.get("mcy1|geneA") == "ATGGCT"
    assert source.get("geneB") == "ATGGCC"
    filtered = read_cds_fasta(cds, wanted_ids={"geneA"})
    assert filtered.get("geneA") == "ATGGCT"
    assert filtered.get("geneB") is None


def test_cds_fasta_reader_indexes_ncbi_protein_ids(tmp_path):
    cds = tmp_path / "ncbi.cds.fa"
    cds.write_text(
        ">lcl|NC_1_cds_XP_1.1_1 [gene=g1] [protein_id=XP_1.1]\nATGGCT\n"
        ">lcl|NC_1_cds_XP_2.1_2 [gene=g2] [protein_id=XP_2.1]\nATGGCC\n"
    )
    source = read_cds_fasta(cds)
    assert source.get("XP_1.1") == "ATGGCT"
    assert source.get("XP_2.1") == "ATGGCC"
    filtered = read_cds_fasta(cds, wanted_ids={"XP_1.1"})
    assert filtered.get("XP_1.1") == "ATGGCT"
    assert filtered.get("lcl|NC_1_cds_XP_1.1_1") == "ATGGCT"
    assert filtered.get("XP_2.1") is None


def test_gene_segments_report_the_chosen_mode(tmp_path):
    _, gff, _ = _write_genome_with_cds(tmp_path)
    segments = read_gene_segments(gff)
    assert segments["geneA"].feature == "CDS"
    assert segments["geneB"].strand == "-"
    assert len(segments["geneC"].segments) == 2


def test_cds_mode_does_not_measure_mrna_only_transcripts(tmp_path):
    sequence = "ATG" + "GCT" * 9
    fasta = tmp_path / "genome.fa"
    fasta.write_text(">chr1\n" + sequence + "C" * 10 + sequence + "\n")
    gff = tmp_path / "genome.gff3"
    gff.write_text(
        f"chr1\t.\tmRNA\t1\t{len(sequence)}\t.\t+\t.\tID=with_cds\n"
        f"chr1\t.\tCDS\t1\t{len(sequence)}\t.\t+\t0\tID=cds1;Parent=with_cds\n"
        f"chr1\t.\tmRNA\t{len(sequence) + 11}\t{2 * len(sequence) + 10}"
        "\t.\t+\t.\tID=mrna_only\n"
    )
    source = build_cds_source(fasta=fasta, gff=gff)
    assert source.get("with_cds") == sequence
    # the file carries CDS features, so an mRNA-only transcript is not
    # silently measured over its UTR-inclusive span
    assert source.get("mrna_only") is None


def test_coll_pairs_are_deduplicated_and_keep_shared_ids(tmp_path):
    coll = tmp_path / "x.coll"
    coll.write_text(
        "# Alignment 1: score=1 pvalue=0.0 N=4 chrA&chrB plus\n"
        "g1\t1\tg1\t1\t1\n"
        "g1\t1\tg2\t2\t1\n"
        "g2\t2\tg1\t1\t1\n"
        "g3\t3\tg4\t4\t1\n"
    )
    pairs = read_coll_pairs([coll])
    assert [(pair.id1, pair.id2) for pair in pairs] == [
        ("g1", "g1"),
        ("g1", "g2"),
        ("g3", "g4"),
    ]
    assert pairs[0].block == "x.coll:1"
