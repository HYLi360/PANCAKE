#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Numeric labels end to end: chromosomes named ``1``..``12``.

``pd.read_csv`` inferred such labels as numbers on the ``--bed`` route,
while the GFF route, every ``.coll`` file and the whole engine family
compare labels as strings. These tests run the CLI over a numeric-label
genome through both input routes and require the same bytes."""

from __future__ import annotations

import pytest

from pancake.cli import main
from pancake.coll import io
from pancake.coll.collfilter import run_collfilter
from pancake.coll.ghm import plot_ghm
from pancake.coll.io import bed_from_gff
from pancake.coll.karyoplot import plot_karyotype
from pancake.coll.karyotype import run_karyotype

N_CHR, CHAIN = 12, 30
STRANDS = "+-"
SCRAMBLE = 3  # gene-order shift of genome 2's odd chromosomes


def _write_genome(gff_path, name, scramble):
    """Chromosomes named 1..12 with CHAIN genes each; *name* maps a gene
    number to its id. ``scramble`` shifts the gene order of the odd
    chromosomes. Returns the (chr, gene) rows in gene order."""
    lines, rows = [], []
    gene = 0
    for chrom in range(1, N_CHR + 1):
        for i in range(CHAIN):
            gene += 1
            order = (i + scramble) % CHAIN + 1 if chrom % 2 else i + 1
            start, end = 1000 * (order - 1) + 1, 1000 * (order - 1) + 900
            lines.append(
                f"{chrom}\tsrc\tmRNA\t{start}\t{end}\t.\t{STRANDS[i % 2]}"
                f"\t.\tID={name(gene)}\n"
            )
            rows.append((str(chrom), name(gene)))
    gff_path.write_text("".join(lines))
    return rows


def _write_blast(path, hits):
    path.write_text(
        "".join(
            f"{query}\t{subject}\t95.0\t100\t0\t0\t1\t100\t1\t100\t1e-50\t{bits}\n"
            for query, subject, bits in hits
        )
    )


def _id_style(numeric_ids):
    """The gene-number -> id mapping of each genome."""
    if numeric_ids:
        return str, (lambda gene: str(100000 + gene))
    return (lambda gene: f"g1_{gene:06d}"), (lambda gene: f"g2_{gene:06d}")


def _write_project(root, numeric_ids):
    """Two genomes and two alignments: the within-genome one (self hits,
    chr i <-> chr i+6 WGD paralogs, two isolated dispersed pairs) and the
    cross-genome one (chr i <-> chr i orthologs). The beds carry exactly
    the rows ``bed_from_gff`` builds, so both routes see one genome."""
    name1, name2 = _id_style(numeric_ids)
    rows1 = _write_genome(root / "g1.gff3", name1, 0)
    rows2 = _write_genome(root / "g2.gff3", name2, SCRAMBLE)
    for genome in ("g1", "g2"):
        bed_from_gff(root / f"{genome}.gff3").to_csv(
            root / f"{genome}.bed", sep="\t", index=False
        )
    half = len(rows1) // 2
    paralogs = [
        hit
        for (_c1, g1), (_c2, g2) in zip(rows1[:half], rows1[half:], strict=True)
        for hit in ((g1, g2, 500), (g2, g1, 500))
    ]
    _write_blast(
        root / "blast_self.tsv",
        [(gene, gene, 990) for _chr, gene in rows1]
        + paralogs
        + [
            (rows1[0][1], rows1[2 * CHAIN + 5][1], 400),
            (rows1[CHAIN + 1][1], rows1[4 * CHAIN + 9][1], 400),
        ],
    )
    _write_blast(
        root / "blast_cross.tsv",
        [
            (g1, g2, 900 + int(c1))
            for (c1, g1), (c2, g2) in zip(rows1, rows2, strict=True)
            if c1 == c2
        ],
    )
    return {
        "gff": ["--gff", root / "g1.gff3", "--gff2", root / "g2.gff3"],
        "bed": ["--bed", root / "g1.bed", "--bed2", root / "g2.bed"],
        "b1": root / "g1.bed",
        "blast_self": root / "blast_self.tsv",
        "blast_cross": root / "blast_cross.tsv",
    }


def _coll(prefix, impl, project, cross, *extra):
    """One collinearity run through both input routes; returns the two
    output prefixes keyed by route."""
    blast = project["blast_cross" if cross else "blast_self"]
    prefixes = {}
    for route in ("gff", "bed"):
        # self mode reads one annotation: the second source is dropped
        source = project[route] if cross else project[route][:2]
        out = prefix.with_name(f"{prefix.name}_{route}")
        argv = [
            "coll",
            *map(str, source),
            "--blast-file",
            str(blast),
            "--impl",
            impl,
            "--out-prefix",
            str(out),
        ]
        if impl == "sun":
            argv += ["--processes-num", "1"]
        assert main([*argv, *extra]) == 0
        prefixes[route] = out
    return prefixes


def _written(prefix):
    """Every file a run wrote under *prefix*, keyed by its suffix."""
    return {
        path.name[len(prefix.name) :]: path.read_bytes()
        for path in prefix.parent.glob(prefix.name + ".*")
    }


def _data_rows(path):
    """The data lines of a .blockinfo file (no preamble, no header)."""
    return [
        line
        for line in path.read_text().splitlines()
        if line and not line.startswith("#") and not line.startswith("alignment")
    ]


@pytest.fixture(scope="module")
def project(tmp_path_factory):
    """Numeric chromosomes and numeric gene ids, plus every engine's
    runs over both routes and alignments."""
    root = tmp_path_factory.mktemp("numeric_labels")
    paths = _write_project(root, numeric_ids=True)
    paths["runs"] = {
        (impl, mode): _coll(
            root / f"{impl}_{mode}", impl, paths, mode == "cross"
        )
        for impl in ("power", "power3", "sun")
        for mode in ("self", "cross")
    }
    return paths


@pytest.mark.parametrize("impl", ["power", "power3", "sun"])
@pytest.mark.parametrize("mode", ["self", "cross"])
def test_bed_route_matches_gff_route(project, impl, mode):
    gff = project["runs"][(impl, mode)]["gff"]
    bed = project["runs"][(impl, mode)]["bed"]
    assert "# Alignment" in bed.with_suffix(".coll").read_text()  # it chains
    assert bed.with_suffix(".coll").read_bytes() == gff.with_suffix(".coll").read_bytes()
    if impl != "sun":
        info = bed.with_suffix(".blockinfo").read_bytes()
        assert info == gff.with_suffix(".blockinfo").read_bytes()


def test_reports_match_between_routes(project, tmp_path):
    """The side reports read the bed labels back as well: coverage, depth,
    the GFA paths and the transposed pairs."""
    for mode in ("self", "cross"):
        cross = mode == "cross"
        runs = _coll(
            tmp_path / mode,
            "power3",
            project,
            cross,
            "--coverage-report",
            "--depth-report",
            "--gfa-export",
            *([] if cross else ["--transposed-report"]),
        )
        gff, bed = _written(runs["gff"]), _written(runs["bed"])
        assert len(gff) == (5 if cross else 6)
        assert gff == bed


def test_ghm_selects_and_orders_numeric_chromosomes(project, tmp_path):
    bed1 = io.read_bed(project["bed"][1])
    bed2 = io.read_bed(project["bed"][3])
    blast = io.blast_from_tsv(project["blast_cross"], exclude_self=False)
    blast, _ = io.align_blast_sides(blast, bed1, bed2)
    # names given as text select the chromosomes named 1, 2 and 10 ...
    sub1 = bed1[bed1["chr"].isin(["1", "2", "10"])].reset_index(drop=True)
    sub2 = bed2[bed2["chr"].isin(["1", "2", "10"])].reset_index(drop=True)
    out = plot_ghm(sub1, sub2, blast, tmp_path / "ghm.png", dpi=40)
    assert out.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
    # ... and the digit-aware axis order reads the same names
    out_nat = plot_ghm(
        bed1, bed2, blast, tmp_path / "ghm_nat.png", axis_order="natural", dpi=40
    )
    assert out_nat.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


def test_karyotype_and_karyoplot_read_numeric_labels(project, tmp_path):
    cross = project["runs"][("power3", "cross")]["bed"].with_suffix(".coll")
    self_coll = project["runs"][("power3", "self")]["bed"].with_suffix(".coll")
    prefix = tmp_path / "kar"
    run_karyotype(
        io.read_bed(project["b1"]),
        [("g2", cross)],
        self_coll,
        prefix,
    )
    lines = prefix.with_suffix(".paint.tsv").read_text().splitlines()
    assert lines[0].split("\t") == ["chr", "order", "gene_id", "self_block", "g2"]
    # labels are the literal text, chromosomes in the bed's (text) order
    chromosomes = list(dict.fromkeys(line.split("\t")[0] for line in lines[1:]))
    assert chromosomes == sorted(str(c) for c in range(1, N_CHR + 1))
    # every gene is painted except the SCRAMBLE wrap-around genes at the
    # end of the odd chromosomes, where genome 2's shift breaks the chain
    painted = sum(line.split("\t")[-1] != "" for line in lines[1:])
    assert painted == N_CHR * CHAIN - (N_CHR // 2) * SCRAMBLE
    out = plot_karyotype(
        prefix.with_suffix(".paint.tsv"),
        prefix.with_suffix(".consensus.tsv"),
        tmp_path / "kar.png",
        dpi=40,
    )
    assert out.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


def test_collfilter_reads_numeric_blockinfo(project, tmp_path):
    """A .blockinfo whose chromosome names are numbers is filtered and
    re-emitted verbatim."""
    source = project["runs"][("power3", "self")]["bed"]
    out_prefix = tmp_path / "filtered"
    run_collfilter(
        source.with_suffix(".coll"),
        out_prefix,
        info_path=source.with_suffix(".blockinfo"),
        homo=(0.0, 1.0),
    )
    kept, original = _data_rows(out_prefix.with_suffix(".blockinfo")), _data_rows(
        source.with_suffix(".blockinfo")
    )
    # the paralog blocks score homo 1 throughout, so nothing is dropped
    assert kept and [row.split("\t")[1:] for row in kept] == [
        row.split("\t")[1:] for row in original
    ]
    assert {tuple(row.split("\t")[1:3]) for row in kept} == {
        pair for i in range(1, 7) for pair in ((str(i), str(i + 6)), (str(i + 6), str(i)))
    }


def test_numeric_chromosomes_with_ordinary_gene_ids(tmp_path):
    """The chromosome hazard on its own: with ordinary gene ids the joins
    hold, but the export's chromosome lookup came back empty."""
    paths = _write_project(tmp_path, numeric_ids=False)
    for mode in ("self", "cross"):
        runs = _coll(tmp_path / mode, "power3", paths, mode == "cross")
        coll = runs["bed"].with_suffix(".coll")
        assert "# Alignment" in coll.read_text()
        assert coll.read_bytes() == runs["gff"].with_suffix(".coll").read_bytes()
