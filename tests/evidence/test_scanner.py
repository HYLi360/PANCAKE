#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Evidence scanner: telomeres, degenerate ITS, centromere periodicity, QC."""

import random
from pathlib import Path

import pytest

from pancake.evidence import EvidenceConfig, scan_genome, write_telomeres_bed
from pancake.sim.sequence import revcomp

MOTIF = "TTTAGGG"


def _write_fasta(tmp_path: Path, records: dict[str, str]) -> Path:
    fasta = tmp_path / "genome.fasta"
    with open(fasta, "w") as handle:
        for chr_id, seq in records.items():
            handle.write(f">{chr_id}\n")
            for i in range(0, len(seq), 60):
                handle.write(seq[i : i + 60] + "\n")
    return fasta


def _random(rng: random.Random, n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_terminal_telomeres_both_ends_and_strands(tmp_path):
    rng = random.Random(0)
    telo = MOTIF * 30
    seq = telo + _random(rng, 500) + revcomp(telo)
    fasta = _write_fasta(tmp_path, {"chr1": seq})
    report = scan_genome(fasta, EvidenceConfig(genome_label="G"))
    tels = [r for r in report.telomeres() if r.chr == "chr1"]
    assert len(tels) == 2
    starts = sorted((r.start, r.end, r.strand) for r in tels)
    assert starts[0][0] == 0 and starts[0][2] == "+"
    assert starts[1][2] == "-" and starts[1][2] == "-"
    assert starts[1][1] == len(seq)
    qc = report.qc[0]
    assert qc.telomere_left == "present" and qc.telomere_right == "present"


def test_missing_terminal_array_is_unknown_or_absent(tmp_path):
    rng = random.Random(1)
    telo = MOTIF * 30
    seq = telo + _random(rng, 500) + revcomp(telo) + _random(rng, 200)
    fasta = _write_fasta(tmp_path, {"chr1": seq})
    unknown = scan_genome(fasta, EvidenceConfig(genome_label="G"))
    assert unknown.qc[0].telomere_right == "unknown"
    asserted = scan_genome(
        fasta, EvidenceConfig(genome_label="G", assembly_level="chromosome")
    )
    assert asserted.qc[0].telomere_right == "absent"


def test_internal_its_candidate_with_degenerate_units(tmp_path):
    rng = random.Random(2)
    telo = MOTIF * 30
    # seed of 4 exact units + 2 degraded (1-2 mismatch) units inside an arm
    exact = MOTIF * 4
    degraded = "TTTAGGC" + "CTTAGGG"
    inner = _random(rng, 300) + exact + degraded + _random(rng, 300)
    seq = telo + inner + revcomp(telo)
    fasta = _write_fasta(tmp_path, {"chr1": seq})
    report = scan_genome(
        fasta, EvidenceConfig(genome_label="G", its_min_units=3, its_max_unit_mismatch=2)
    )
    its = [
        r
        for r in report.its()
        if r.chr == "chr1" and not (r.start < len(telo) + 10 or r.end > len(seq) - len(telo) - 10)
    ]
    assert its, "expected an internal ITS candidate"
    assert any(r.n_exact_units >= 4 for r in its)
    assert any(r.purity < 1.0 for r in its)  # degraded units were absorbed


def test_centromere_generic_periodicity_detector(tmp_path):
    rng = random.Random(3)
    monomer = _random(rng, 24)
    array = monomer * 40
    seq = _random(rng, 600) + array + _random(rng, 600)
    fasta = _write_fasta(tmp_path, {"chr1": seq})
    report = scan_genome(fasta, EvidenceConfig(genome_label="G"))
    cands = report.centromeres()
    assert cands, "generic detector must surface the satellite array"
    array_start, array_end = 600, 600 + len(array)
    assert any(
        c.start <= array_start + 5 and c.end >= array_end - 5 for c in cands
    )


def test_centromere_monomer_driven_scan(tmp_path):
    rng = random.Random(4)
    monomer = _random(rng, 20)
    seq = _random(rng, 300) + monomer * 30 + _random(rng, 300)
    fasta = _write_fasta(tmp_path, {"chr1": seq})
    report = scan_genome(
        fasta, EvidenceConfig(genome_label="G", cen_monomer=monomer, cen_min_units=10)
    )
    cands = report.centromeres()
    assert cands and cands[0].motif == monomer
    assert cands[0].n_units >= 30


def test_mutated_satellite_needs_monomer_voting_and_bootstrap(tmp_path):
    """The Col-CEN lesson, shrunk to a unit test: a satellite whose
    monomers drift to ~85% identity defeats exact seeding — monomer-start
    voting recovers it. A deeper-drifted branch of the SAME family
    (~70% identity, the Chr2-CEN180 situation) is invisible to round 0
    but reachable through bootstrap rounds seeded by the recovered
    array. An unrelated satellite family is NOT reachable by bootstrap
    (information boundary): it needs its own monomer input or a
    universal detector."""
    rng = random.Random(9)

    def drifted(base: str, rate: float, rng: random.Random) -> str:
        out = []
        for b in base:
            out.append(b if rng.random() >= rate else rng.choice(
                [x for x in "ACGT" if x != b]
            ))
        return "".join(out)

    family1 = _random(rng, 60)
    array1 = "".join(drifted(family1, 0.13, rng) for _ in range(80))
    # the deeper branch drifts from array1's own lead monomer: invisible
    # to family1's probes (~79% identity) but visible to the recovered
    # array's monomer (~91%) — the bootstrap-reachable case
    lead_monomer = array1[:60]
    array2 = "".join(drifted(lead_monomer, 0.09, rng) for _ in range(80))
    seq = (_random(rng, 500) + array1 + _random(rng, 12000)
           + array2 + _random(rng, 500))
    fasta = _write_fasta(tmp_path, {"chr1": seq})

    # without bootstrap only family 1 (the seeded monomer) is recovered;
    # the deep-drifted branch is invisible to round 0
    report_exact = scan_genome(
        fasta, EvidenceConfig(genome_label="G", cen_monomer=family1,
                              cen_min_units=10, cen_bootstrap_rounds=0)
    )
    spans_exact = [(r.start, r.end) for r in report_exact.centromeres()
                   if r.source == "monomer_scan"]
    a2_pos = seq.index(array2[:60])
    assert not any(s <= a2_pos + 60 and e >= a2_pos for s, e in spans_exact)

    # bootstrap rounds reach the deep-drifted branch
    report = scan_genome(
        fasta, EvidenceConfig(genome_label="G", cen_monomer=family1,
                              cen_min_units=10, cen_bootstrap_rounds=2)
    )
    spans = [(r.start, r.end) for r in report.centromeres()
             if r.source == "monomer_scan"]
    a1_pos = seq.index(array1[:60])
    assert any(s <= a1_pos + 60 and e >= a1_pos for s, e in spans)
    # the first instance may itself miss the probes; require overlap with
    # the array body (past its first monomer)
    a2_body_lo, a2_body_hi = a2_pos + 60, a2_pos + len(array2)
    assert any(s < a2_body_hi and e > a2_body_lo for s, e in spans), (
        f"bootstrap must reach the deep-drifted branch; spans={spans}"
    )


def test_n_gaps_and_gene_counts(tmp_path):
    rng = random.Random(5)
    telo = MOTIF * 30
    seq = telo + _random(rng, 200) + "N" * 50 + _random(rng, 100) + revcomp(telo)
    fasta = _write_fasta(tmp_path, {"chr1": seq, "chr2": MOTIF * 30 + _random(rng, 100)})
    bed = tmp_path / "genome.bed"
    bed.write_text(
        "chr\tgene_id\tstart\tend\tstrand\torder\n"
        "chr1\tg1\t100\t200\t+\t1\nchr1\tg2\t300\t400\t-\t2\n"
        "chr2\tg3\t1\t50\t+\t1\n"
    )
    report = scan_genome(fasta, EvidenceConfig(genome_label="G"), bed_path=bed)
    qc = report.qc[0]
    assert qc.n_n_gaps == 1 and qc.n_n_bases == 50
    assert qc.n_genes == 2
    assert report.qc[1].n_genes == 1


def test_overlapping_degenerate_seeds_merge_into_one_array(tmp_path):
    array = (
        "TTTAGGC" + MOTIF * 4 + "CTTAGGG" + MOTIF * 3 + "TTTAGTG"
    )
    fasta = _write_fasta(tmp_path, {"chr1": "A" * 100 + array + "C" * 100})
    report = scan_genome(
        fasta, EvidenceConfig(genome_label="G", its_min_units=3, its_max_unit_mismatch=2)
    )
    its = report.its()
    assert len(its) == 1
    assert its[0].start == 100 and its[0].end == 100 + len(array)
    assert its[0].n_units == 10
    assert its[0].n_exact_units == 7


def test_short_or_gap_terminal_is_unknown_even_when_asserted(tmp_path):
    rng = random.Random(19)
    short = MOTIF * 2 + _random(rng, 500)
    gap = "N" * 20 + _random(rng, 500)
    fasta = _write_fasta(tmp_path, {"short": short, "gap": gap})
    report = scan_genome(
        fasta, EvidenceConfig(genome_label="G", assembly_level="chromosome")
    )
    qc = {row.chr: row for row in report.qc}
    assert qc["short"].telomere_left == "unknown"
    assert qc["gap"].telomere_left == "unknown"


def test_n_base_count_includes_short_runs(tmp_path):
    telo = MOTIF * 30
    fasta = _write_fasta(
        tmp_path, {"chr1": telo + "N" * 5 + "A" * 100 + revcomp(telo)}
    )
    report = scan_genome(fasta, EvidenceConfig(genome_label="G"))
    assert report.qc[0].n_n_gaps == 0
    assert report.qc[0].n_n_bases == 5


def test_telomeres_bed_preserves_motif_status_and_source(tmp_path):
    fasta = _write_fasta(tmp_path, {"chr1": MOTIF * 2 + "A" * 100})
    report = scan_genome(
        fasta, EvidenceConfig(genome_label="G", assembly_level="chromosome")
    )
    out = tmp_path / "telomeres.bed"
    write_telomeres_bed(report, out)
    fields = out.read_text().strip().split("\t")
    assert fields[4] == MOTIF
    assert fields[8] == "unknown"
    assert fields[9] == "fasta_scan"


def test_config_normalizes_motif_and_rejects_empty(tmp_path):
    with pytest.raises(ValueError):
        EvidenceConfig(telomere_motif="")
    fasta = _write_fasta(tmp_path, {"chr1": MOTIF * 30 + "A" * 100})
    report = scan_genome(
        fasta, EvidenceConfig(genome_label="G", telomere_motif="tttaggg")
    )
    assert report.telomeres()


def test_degenerate_indel_rich_terminal_uses_approximate_evidence(tmp_path):
    units = []
    for i in range(300):
        units.append(MOTIF if i % 3 else "TTTAGGC")
        if i % 10 == 9:
            units.append("A")
    fasta = _write_fasta(tmp_path, {"chr1": "".join(units) + "C" * 500})
    report = scan_genome(
        fasta, EvidenceConfig(genome_label="G", assembly_level="chromosome")
    )
    assert report.qc[0].telomere_left == "present"
    terminal = [r for r in report.telomeres() if r.start == 0]
    assert terminal and any(r.source == "fasta_scan_approximate" for r in terminal)


def test_near_terminal_approximate_array_is_not_direct_terminal(tmp_path):
    rng = random.Random(23)
    units = []
    for i in range(300):
        units.append(MOTIF if i % 3 else "TTTAGGC")
        if i % 10 == 9:
            units.append("A")
    seq = _random(rng, 1000) + "".join(units) + _random(rng, 500)
    fasta = _write_fasta(tmp_path, {"chr1": seq})
    report = scan_genome(
        fasta, EvidenceConfig(genome_label="G", assembly_level="chromosome")
    )
    assert report.qc[0].telomere_left == "unknown"
    assert any(
        r.source == "fasta_scan_approximate" and r.start < 1500
        for r in report.its()
    )


def test_terminal_gap_overrides_approximate_presence(tmp_path):
    fasta = _write_fasta(tmp_path, {"chr1": "N" * 20 + MOTIF * 300 + "A" * 100})
    report = scan_genome(
        fasta, EvidenceConfig(genome_label="G", assembly_level="chromosome")
    )
    assert report.qc[0].telomere_left == "unknown"
    assert all(r.status == "unknown" for r in report.telomeres() if r.start == 0)


def test_n_gaps_never_emit_centromere_candidates(tmp_path):
    rng = random.Random(31)
    seq = _random(rng, 500) + "N" * 5000 + _random(rng, 500)
    fasta = _write_fasta(tmp_path, {"chr1": seq})
    report = scan_genome(fasta, EvidenceConfig(genome_label="G"))
    assert report.centromeres() == []


def test_rotated_physical_end_telomeres_are_terminal(tmp_path):
    rng = random.Random(37)
    # Left end starts with 4-bp suffix of TTTAGGG ("AGGG"), right end ends
    # with 4-bp prefix of CCCTAAA ("CCCT") — real telomeres in non-zero phase.
    left_telo = "AGGG" + MOTIF * 25
    right_telo = revcomp(MOTIF) * 25 + "CCCT"
    seq = left_telo + _random(rng, 1000) + right_telo
    fasta = _write_fasta(tmp_path, {"chr1": seq})
    report = scan_genome(
        fasta, EvidenceConfig(genome_label="G", assembly_level="chromosome")
    )
    qc = report.qc[0]
    assert qc.telomere_left == "present"
    assert qc.telomere_right == "present"
    tels = sorted(report.telomeres(), key=lambda r: r.start)
    assert len(tels) == 2
    assert tels[0].start == 0
    assert tels[1].end == len(seq)


def test_de_novo_satellite_discovery_recovers_unknown_drifted_centromere(tmp_path):
    rng = random.Random(41)

    def drifted(base: str, rate: float) -> str:
        return "".join(
            b if rng.random() >= rate else rng.choice([x for x in "ACGT" if x != b])
            for b in base
        )

    monomer = _random(rng, 168)
    array = "".join(drifted(monomer, 0.10) for _ in range(80))
    prefix = _random(rng, 6000)
    suffix = _random(rng, 6000)
    fasta = _write_fasta(tmp_path, {"chr1": prefix + array + suffix})

    report1 = scan_genome(fasta, EvidenceConfig(genome_label="G", cen_monomer=None))
    report2 = scan_genome(fasta, EvidenceConfig(genome_label="G", cen_monomer=None))
    dn = [r for r in report1.centromeres() if r.source == "de_novo_satellite"]
    assert dn, "de novo discovery must find a drifted 168-bp satellite without any prior"
    assert any(
        r.start <= len(prefix) + 500 and r.end >= len(prefix) + len(array) - 500
        for r in dn
    )
    assert abs(len(dn[0].motif) - 168) <= 2
    # Determinism check
    dn2 = [r for r in report2.centromeres() if r.source == "de_novo_satellite"]
    assert [(r.start, r.end, r.motif, r.n_units) for r in dn] == [
        (r.start, r.end, r.motif, r.n_units) for r in dn2
    ]


def test_de_novo_subtelomeric_satellite_separated_from_centromeres(tmp_path):
    rng = random.Random(43)
    monomer = _random(rng, 154)
    # 1.2 Mb chromosome with a 154-bp satellite sitting at the very left tip (<1%)
    subtelo = monomer * 50  # 7.7 kb
    body = _random(rng, 1_200_000)
    fasta = _write_fasta(tmp_path, {"chr1": subtelo + body})
    report = scan_genome(fasta, EvidenceConfig(genome_label="G", cen_monomer=None))
    assert not [r for r in report.centromeres() if r.source == "de_novo_satellite"]
    sub = report.subtelomeres()
    assert sub and sub[0].start < 10_000


def test_gzipped_fasta_and_ncbi_assembly_report_chr_map(tmp_path):
    import gzip
    from pancake.evidence import load_evidence_chr_map

    rng = random.Random(51)
    telo = "TTAGGG" * 25
    seqs = {
        "NC_000001.11": telo + _random(rng, 4_000) + revcomp(telo),
        "NC_000023.11": telo + _random(rng, 3_000) + revcomp(telo),
        "NW_009646201.1": telo + _random(rng, 2_000),
        "NC_012920.1": _random(rng, 1_500),
    }
    fa_gz = tmp_path / "genome.fna.gz"
    with gzip.open(fa_gz, "wt", encoding="utf-8") as fh:
        for cid, seq in seqs.items():
            fh.write(f">{cid} synthetic record\n{seq}\n")

    report_txt = tmp_path / "assembly_report.txt"
    report_txt.write_text(
        "# Assembly name: GRCh38.p14\n"
        "# Sequence-Name\tSequence-Role\tAssigned-Molecule\tAssigned-Molecule-Location/Type\tGenBank-Accn\tRelationship\tRefSeq-Accn\n"
        "1\tassembled-molecule\t1\tChromosome\tCM000663.2\t=\tNC_000001.11\n"
        "X\tassembled-molecule\tX\tChromosome\tCM000685.2\t=\tNC_000023.11\n"
        "HSCHR1_CTG1\t unplaced-scaffold\tna\tna\tKI270706.1\t=\tNW_009646201.1\n"
        "MT\tassembled-molecule\tMT\tMitochondrion\tJ01415.2\t=\tNC_012920.1\n",
        encoding="utf-8",
    )
    cmap = load_evidence_chr_map(report_txt)
    assert cmap["NC_000001.11"] == "1"
    assert cmap["CM000663.2"] == "1"
    assert cmap["NC_000023.11"] == "X"
    assert "NC_012920.1" not in cmap
    assert "NW_009646201.1" not in cmap

    bed = tmp_path / "genome.bed"
    bed.write_text(
        "chr\tgene_id\tstart\tend\tstrand\torder\n"
        "1\tg1\t200\t800\t+\t1\n"
        "X\tg2\t200\t600\t-\t1\n",
        encoding="utf-8",
    )
    ev = scan_genome(
        fa_gz,
        EvidenceConfig(
            genome_label="HSA",
            telomere_motif="TTAGGG",
            assembly_level="chromosome",
        ),
        bed_path=bed,
        chr_map=report_txt,
        bed_chromosomes_only=True,
    )
    qc_by_chr = {q.chr: q for q in ev.qc}
    assert set(qc_by_chr) == {"1", "X"}
    assert qc_by_chr["1"].telomere_left == "present"
    assert qc_by_chr["1"].telomere_right == "present"
    assert qc_by_chr["1"].n_genes == 1


def test_two_column_chr_map_tsv_and_head_to_head_its_parity(tmp_path):
    from pancake.evidence import load_evidence_chr_map

    rng = random.Random(59)
    telo = "TTAGGG" * 20
    h2h_its = "TTAGGG" * 8 + _random(rng, 40) + revcomp("TTAGGG") * 7
    seq = telo + _random(rng, 2_000) + h2h_its + _random(rng, 2_000) + revcomp(telo)
    fasta = _write_fasta(tmp_path, {"1": seq, "Mt": _random(rng, 800)})
    tsv = tmp_path / "chr_map.tsv"
    tsv.write_text("fasta_chr\tbed_chr\n1\t01\n", encoding="utf-8")
    assert load_evidence_chr_map(tsv) == {"1": "01"}

    ev = scan_genome(
        fasta,
        EvidenceConfig(genome_label="Sp", telomere_motif="TTAGGG", its_min_units=3),
        chr_map=tsv,
        bed_chromosomes_only=True,
    )
    assert [q.chr for q in ev.qc] == ["01"]
    its_strands = {r.strand for r in ev.its() if r.chr == "01"}
    assert its_strands == {"+", "-"}


def test_telomere_motif_auto_preset_and_nonplant_mismatch_warning(tmp_path):
    """'auto' and 'vertebrate' resolve TTAGGG; default plant motif warns loudly on vertebrate FASTA."""
    rng = random.Random(61)
    telo = "TTAGGG" * 25
    seq = telo + _random(rng, 2_000) + revcomp(telo)
    fasta = _write_fasta(tmp_path, {"chr1": seq, "chr2": telo + _random(rng, 2_000) + revcomp(telo)})

    rep_auto = scan_genome(
        fasta, EvidenceConfig(genome_label="Vert", telomere_motif="auto", cen_de_novo=False)
    )
    assert rep_auto.telomere_motif_used == "TTAGGG"
    assert rep_auto.inferred_telomere_motif == "TTAGGG"
    assert len(rep_auto.telomeres()) == 4

    rep_preset = scan_genome(
        fasta, EvidenceConfig(genome_label="Vert", telomere_motif="vertebrate", cen_de_novo=False)
    )
    assert rep_preset.telomere_motif_used == "TTAGGG"
    assert len(rep_preset.telomeres()) == 4

    with pytest.warns(UserWarning, match="TTAGGG"):
        rep_wrong = scan_genome(
            fasta, EvidenceConfig(genome_label="Vert", cen_de_novo=False)
        )
    assert rep_wrong.telomeres() == []
    assert rep_wrong.inferred_telomere_motif == "TTAGGG"


def test_its_strict_defaults_suppress_single_seed_degenerate_noise(tmp_path):
    """single exact 6-mer seed surrounded by 2-mismatch noise is rejected by default."""
    # 1 exact TTAGGG flanked by 2-mismatch hexamers (TTAAAA, TTAACC, TTCCGG, etc.)
    noisy_array = "TTAAAA" + "TTAACC" + "TTAGGG" + "TTCCGG" + "TTGGAA" + "TTCCAA"
    fasta = _write_fasta(tmp_path, {"chr1": "A" * 500 + noisy_array + "C" * 500})
    rep = scan_genome(
        fasta,
        EvidenceConfig(genome_label="Vert", telomere_motif="TTAGGG", cen_de_novo=False),
    )
    assert rep.its() == []

