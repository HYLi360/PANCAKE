#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Tests for the collinearity input layer."""

from __future__ import annotations

import sqlite3

import pandas as pd
import pytest

from pancake.coll import io

GFF3 = """##gff-version 3
chr1\t.\tmRNA\t500\t900\t.\t+\t.\tID=gene_b;Parent=gene_b
chr1\t.\tgene\t100\t400\t.\t+\t.\tID=not_a_mrna
chr1\t.\tmRNA\t100\t400\t.\t-\t.\tID=gene_a
chr1\t.\tmRNA\t900\t1200\t.\t+\t.\tParent=no_id_here
chr2\t.\tmRNA\t50\t350\t.\t+\t.\tID=gene_c
"""

BLAST_12 = """# comment line to skip
prot_q\tprot_s\t99.5\t300\t0\t0\t1\t300\t1\t300\t1e-30\t512
prot_q2\tprot_s2\t88.0\t120\t3\t1\t10\t130\t5\t125\t2e-12\t88.5
short row
"""


@pytest.fixture
def gff_file(tmp_path):
    path = tmp_path / "anno.gff3"
    path.write_text(GFF3)
    return path


def test_bed_from_gff_orders_by_start_and_skips(gff_file):
    bed = io.bed_from_gff(gff_file)
    assert list(bed.columns) == ["chr", "gene_id", "start", "end", "strand", "order"]
    chr1 = bed[bed["chr"] == "chr1"]
    # the gene row and the ID-less mRNA row are skipped; order follows start
    assert list(chr1["gene_id"]) == ["gene_a", "gene_b"]
    assert list(chr1["order"]) == [1, 2]
    assert list(bed[bed["chr"] == "chr2"]["gene_id"]) == ["gene_c"]


def test_bed_from_gff_reads_gzip(gff_file):
    import gzip

    gz = gff_file.with_suffix(".gff3.gz")
    gz.write_bytes(gzip.compress(GFF3.encode()))
    assert list(io.bed_from_gff(gz)["gene_id"]) == ["gene_a", "gene_b", "gene_c"]


def test_blast_from_tsv(tmp_path):
    path = tmp_path / "hits.blastp.tsv"
    path.write_text(BLAST_12)
    blast = io.blast_from_tsv(path)
    assert list(blast.columns) == ["gene1", "gene2", "bitscore", "evalue"]
    assert list(blast["gene1"]) == ["prot_q", "prot_q2"]
    assert list(blast["bitscore"]) == [512.0, 88.5]
    assert list(blast["evalue"]) == [1e-30, 2e-12]


def test_blast_from_tsv_empty_raises(tmp_path):
    path = tmp_path / "empty.tsv"
    path.write_text("# only a comment\n")
    with pytest.raises(RuntimeError):
        io.blast_from_tsv(path)


def _minimal_project(tmp_path):
    """A project sqlite with just the tables the io layer reads.

    Jobs: 7 = self job on ANN_000001, 9 = cross job ANN_000002 x
    ANN_000001 (subject recorded in the parameter set), 11 = the same
    cross pair as 9 (ambiguity case), 8 = failed.
    """
    db_path = tmp_path / "operon.sqlite"
    conn = sqlite3.connect(db_path)
    conn.executescript(
        """
        CREATE TABLE files (
            file_id TEXT PRIMARY KEY,
            relative_path TEXT,
            entity_id TEXT
        );
        CREATE TABLE analysis_jobs (
            job_id INTEGER PRIMARY KEY,
            analysis_name TEXT,
            status TEXT,
            entity_id TEXT,
            parameter_set TEXT
        );
        CREATE TABLE analysis_alignments (
            alignment_id INTEGER PRIMARY KEY,
            job_id INTEGER,
            query_id TEXT,
            subject_id TEXT,
            evalue REAL,
            bitscore REAL
        );
        INSERT INTO files VALUES
            ('FIL_000001', 'anno/ANN_000001.gff3', 'ANN_000001'),
            ('FIL_000002', 'anno/ANN_000002.gff3', 'ANN_000002');
        INSERT INTO analysis_jobs VALUES
            (7, 'blastp_self', 'completed', 'ANN_000001', NULL),
            (9, 'blastp_self', 'completed', 'ANN_000002',
             '{"runtime_parameters": {"subject_label": "ANN_000001"}}'),
            (11, 'blastp_self', 'completed', 'ANN_000001',
             '{"runtime_parameters": {"subject_label": "ANN_000002"}}'),
            (8, 'blastp_self', 'failed', 'ANN_000001', NULL);
        INSERT INTO analysis_alignments VALUES
            (1, 7, 'a1', 'a2', 1e-40, 300.0),
            (2, 7, 'a1', 'a3', NULL, NULL),
            (3, 9, 'b1', 'b2', 3e-12, 250.0),
            (4, 11, 'c1', 'c2', 5e-12, 240.0);
        """
    )
    conn.commit()
    conn.close()
    return tmp_path


def test_bed_converters_roundtrip(tmp_path):
    from pancake.coll.io import bed_to_polars

    bed = pd.DataFrame(
        {
            "chr": ["c"],
            "gene_id": ["g"],
            "start": [10],
            "end": [20],
            "strand": ["+"],
            "order": [1],
        }
    )
    power = io.to_power_bed(bed)
    assert list(power.columns) == ["chrom", "name", "chromStart", "chromEnd", "strand"]
    power_pl = io.to_power_bed(bed_to_polars(bed))
    assert power_pl.columns == power.columns.tolist()


# Regressed on production data trial ANN_000378: transcript-keyed bed vs
# protein-keyed diamond output yield a zero-overlap join.
def test_bed_from_ncbi_style_gff_falls_back_to_cds(tmp_path):
    # A NCBI annotwriter file: mRNA ids are transcript ids and do not
    # intersect the alignment's protein ids; the protein accessions live
    # on the CDS features (one row per exon piece).
    gff = tmp_path / "ncbi.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "NW_1\tRefSeq\tregion\t1\t5000\t.\t+\t.\tID=NW_1:1..5000;gbkey=Src\n"
        "NW_1\tRefSeq\tgene\t300\t2000\t.\t-\t.\tID=gene-A;Dbxref=GeneID:1\n"
        "NW_1\tRefSeq\tmRNA\t300\t2000\t.\t-\t.\tID=rna-XM_1.1;Parent=gene-A;Name=XM_1.1\n"
        "NW_1\tRefSeq\tCDS\t1600\t2000\t.\t-\t0\tID=cds-XP_1.1;Parent=rna-XM_1.1;protein_id=XP_1.1\n"
        "NW_1\tRefSeq\tCDS\t300\t400\t.\t-\t2\tID=cds-XP_1.1;Parent=rna-XM_1.1;protein_id=XP_1.1\n"
        "NW_1\tRefSeq\tgene\t2600\t4900\t.\t+\t.\tID=gene-B;Dbxref=GeneID:2\n"
        "NW_1\tRefSeq\tmRNA\t2600\t4900\t.\t+\t.\tID=rna-XM_2.1;Parent=gene-B;Name=XM_2.1\n"
        "NW_2\tRefSeq\tCDS\t700\t1500\t.\t+\t.\tID=cds-SP_2.1;Name=SP_2.1\n"  # no protein_id attr
    )
    # mRNA ids are transcript ids: with the alignment ids given, the
    # mapping must fall through to the protein-keyed CDS rows (the two
    # exon pieces fold into one span).
    bed = io.bed_from_gff(gff, reference_ids={"XP_1.1", "SP_2.1"})
    rows = [
        tuple(row)
        for row in bed[
            ["gene_id", "start", "end", "strand", "chr", "order"]
        ].itertuples(index=False, name=None)
    ]
    assert rows == [
        ("XP_1.1", 300, 2000, "-", "NW_1", 1),
        ("SP_2.1", 700, 1500, "+", "NW_2", 1),
    ]
    # Without the overlap reference the mRNA candidate stays selected.
    bed_mrna = io.bed_from_gff(gff)
    assert bed_mrna["gene_id"].tolist() == ["rna-XM_1.1", "rna-XM_2.1"]
    # Explicit CDS parsing honours Name when protein_id is missing.
    bed_cds = io.bed_from_gff(gff, feature_type="CDS")
    assert set(bed_cds["gene_id"]) == {"XP_1.1", "SP_2.1"}
    # A reference disjoint from every mapping is a hard failure.
    with pytest.raises(RuntimeError):
        io.bed_from_gff(gff, reference_ids={"UNKNOWN_ID"})
    with pytest.raises(RuntimeError):
        io.bed_from_gff(tmp_path / "missing.gff3")


# Regressed on production data trial ANN_000027 x ANN_000056 (diamond_cross
# job 1113): the job's query side was ANN_000056 while --gff named
# ANN_000027, so the graded join against the beds came back empty.
def _two_genome_beds():
    bed1 = pd.DataFrame({"gene_id": ["a1", "a2"], "chr": ["chrA1", "chrA1"]})
    bed2 = pd.DataFrame({"gene_id": ["b1", "b2"], "chr": ["chrB1", "chrB1"]})
    return bed1, bed2


def test_align_blast_sides_swaps_a_transposed_alignment():
    bed1, bed2 = _two_genome_beds()
    blast = pd.DataFrame(
        {"gene1": ["b1", "b2"], "gene2": ["a1", "a2"], "bitscore": [300.0, 290.0]}
    )
    aligned, transposed = io.align_blast_sides(blast, bed1, bed2)
    assert transposed is True
    assert list(aligned["gene1"]) == ["a1", "a2"]
    assert list(aligned["gene2"]) == ["b1", "b2"]
    assert list(aligned["bitscore"]) == [300.0, 290.0]
    # the input frame is left alone (the engines mutate what they get)
    assert list(blast["gene1"]) == ["b1", "b2"]


def test_align_blast_sides_keeps_the_requested_order():
    bed1, bed2 = _two_genome_beds()
    blast = pd.DataFrame(
        {"gene1": ["a1", "a2"], "gene2": ["b1", "b2"], "bitscore": [300.0, 290.0]}
    )
    aligned, transposed = io.align_blast_sides(blast, bed1, bed2)
    assert transposed is False
    assert aligned is blast


def test_align_blast_sides_tolerates_a_partial_side():
    """One matching row is enough to decide: the side that overlaps the
    beds wins even when the other side holds ids the beds do not carry
    (the alignment may pair more genes than the annotations describe).
    """
    bed1, bed2 = _two_genome_beds()
    blast = pd.DataFrame(
        {"gene1": ["b1", "b2"], "gene2": ["x1", "x2"], "bitscore": [300.0, 290.0]}
    )
    aligned, transposed = io.align_blast_sides(blast, bed1, bed2)
    assert transposed is True
    assert list(aligned["gene1"]) == ["x1", "x2"]
    assert list(aligned["gene2"]) == ["b1", "b2"]


def test_align_blast_sides_unknown_ids_raise():
    bed1, bed2 = _two_genome_beds()
    blast = pd.DataFrame({"gene1": ["q1"], "gene2": ["s1"], "bitscore": [300.0]})
    with pytest.raises(RuntimeError, match="no alignment gene id matches"):
        io.align_blast_sides(blast, bed1, bed2)


def test_align_blast_sides_self_pair_is_untouched():
    """Self-collinearity beds carry the same ids: nothing to align."""
    bed1, _ = _two_genome_beds()
    blast = pd.DataFrame({"gene1": ["q1"], "gene2": ["s1"], "bitscore": [300.0]})
    aligned, transposed = io.align_blast_sides(blast, bed1, bed1.copy())
    assert transposed is False
    assert aligned is blast


# Regressed on every genome with numeric labels: a bare pd.read_csv on the
# --bed route inferred chr / gene_id as numbers, while the engines compare
# labels as strings (the GFF route hands them over as the file text).
# Rows sit in bed_from_gff order (chromosome text, then start) with the
# per-chromosome 1-based order, so the two routes describe the same bed.
NUMERIC_GFF_ROWS = (
    # chr, gene, start, end, strand, order
    ("1", "1", 1, 900, "+", 1),
    ("1", "2", 1001, 1900, "-", 2),
    ("10", "20", 1, 900, "+", 1),
    ("2", "11", 1001, 1900, "+", 1),
)
NUMERIC_BED = "chr\tgene_id\tstart\tend\tstrand\torder\n" + "".join(
    f"{chr_}\t{gene}\t{start}\t{end}\t{strand}\t{order}\n"
    for chr_, gene, start, end, strand, order in NUMERIC_GFF_ROWS
)
NUMERIC_GFF = "".join(
    f"{chr_}\tsrc\tmRNA\t{start}\t{end}\t.\t{strand}\t.\tID={gene}\n"
    for chr_, gene, start, end, strand, _order in NUMERIC_GFF_ROWS
)


def test_read_bed_keeps_numeric_labels_as_text(tmp_path):
    bed_path, gff_path = tmp_path / "g.bed", tmp_path / "g.gff3"
    bed_path.write_text(NUMERIC_BED)
    gff_path.write_text(NUMERIC_GFF)
    bed = io.read_bed(bed_path)
    assert bed["chr"].tolist() == ["1", "1", "10", "2"]
    assert bed["gene_id"].tolist() == ["1", "2", "20", "11"]
    assert [type(v) for v in bed["chr"]] == [str] * 4
    # positions keep pandas' numeric inference
    assert bed["start"].tolist() == [1, 1001, 1, 1001]
    assert bed["order"].tolist() == [1, 2, 1, 1]
    # both input routes hand the engines the same frame
    pd.testing.assert_frame_equal(bed, io.bed_from_gff(gff_path))


def test_read_bed_keeps_na_like_labels(tmp_path):
    """A label that spells an NA token is text, not a missing value."""
    bed_path = tmp_path / "g.bed"
    bed_path.write_text(
        "chr\tgene_id\tstart\tend\tstrand\torder\n"
        "NA\tNULL\t1\t900\t+\t1\n"
        "nan\t01\t1\t900\t-\t2\n"
        "1e3\t2\t1\t900\t+\t3\n"
    )
    bed = io.read_bed(bed_path)
    assert bed["chr"].tolist() == ["NA", "nan", "1e3"]
    assert bed["gene_id"].tolist() == ["NULL", "01", "2"]
    assert not bed.isna().any().any()


def test_read_table_leaves_other_columns_to_pandas(tmp_path):
    """Only the named label columns change: every other column is
    exactly what pd.read_csv infers, missing values included."""
    table_path = tmp_path / "table.tsv"
    table_path.write_text(
        "chr\tgene_id\tstart\tend\torder\n"
        "chrA\tg1\t10\t20\t1\n"
        "chrA\tg2\t30\t40\t\n"
    )
    plain = pd.read_csv(table_path, sep="\t")
    table = io.read_table(table_path, ("chr", "gene_id"))
    pd.testing.assert_frame_equal(
        table.drop(columns=["chr", "gene_id"]),
        plain.drop(columns=["chr", "gene_id"]),
    )
    assert table["order"].isna().tolist() == [False, True]
    # labels the table does not carry are ignored
    pd.testing.assert_frame_equal(
        io.read_table(table_path, ("chr", "nope")), io.read_table(table_path, ("chr",))
    )


def test_read_table_passes_reader_options_through(tmp_path):
    """Caller options (an all-text dtype, comment lines) apply to the
    whole table; the literal pass fixes only its own column selection."""
    table_path = tmp_path / "table.tsv"
    table_path.write_text(
        "# a note line\n"
        "chr\tgene_id\torder\n"
        "NA\t1\t3\n"
        "2\tNA\t\n"
    )
    table = io.read_table(table_path, ("chr", "gene_id"), comment="#", dtype=str)
    assert table["chr"].tolist() == ["NA", "2"]
    assert table["gene_id"].tolist() == ["1", "NA"]
    # a cell outside the label columns is still what pandas makes of it
    assert table["order"].tolist()[0] == "3"
    assert table["order"].isna().tolist() == [False, True]


def test_read_bed_reads_gzip(tmp_path):
    import gzip

    plain = tmp_path / "g.bed"
    plain.write_text(NUMERIC_BED)
    gz = tmp_path / "g.bed.gz"
    gz.write_bytes(gzip.compress(NUMERIC_BED.encode()))
    pd.testing.assert_frame_equal(io.read_bed(gz), io.read_bed(plain))
