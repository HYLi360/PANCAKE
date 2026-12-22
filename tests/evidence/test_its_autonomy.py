#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Autonomous ancient telomere / ITS discovery and indel-tolerant degraded H2H scar tests (ARCHITECTURE §2.3, §2.6)."""

from __future__ import annotations

import random
import time
from pathlib import Path

import pytest

from pancake.ancestral.events import (
    _build_its_features,
    _cross_validate_contiguous_coupled_event,
    _load_contiguous_sequence_evidence,
)
from pancake.contracts import STATUS_UNKNOWN
from pancake.evidence import (
    CENTROMERE_COLUMNS,
    ITS_COLUMNS,
    DeNovoH2HScar,
    EvidenceConfig,
    infer_telomere_motif,
    scan_de_novo_h2h_scars,
    scan_genome,
    write_arrays_tsv,
    write_assembly_qc,
    write_telomeres_bed,
)
from pancake.evidence.scanner import (
    _is_low_complexity_telomere_motif,
    _scan_motif_arrays,
)
from pancake.sim.sequence import revcomp


def _write_fasta(tmp_path: Path, records: dict[str, str], name: str = "genome.fa") -> Path:
    fasta = tmp_path / name
    with fasta.open("w", encoding="utf-8") as fh:
        for cid, seq in records.items():
            fh.write(f">{cid}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")
    return fasta


def _random_dna(rng: random.Random, n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def _degrade_tandem_array(
    motif: str,
    n_units: int,
    rng: random.Random,
    *,
    transition_rate: float = 0.25,
    indel_every: int = 5,
    mode: str = "at_transitions",
) -> str:
    """Build a realistic ancient degraded telomere array with indels and transitions.

    ``mode="at_transitions"`` mutates A->G / T->C (or C->T / G->A on the C-rich
    strand) at rate ``transition_rate``; ``mode="all_transitions"`` mutates every
    base via purine/pyrimidine transitions at rate ``transition_rate``.
    """
    trans_map = {"A": "G", "G": "A", "T": "C", "C": "T"}
    g_rich = motif.count("G") >= motif.count("C")
    chunks: list[str] = []
    for u_idx in range(n_units):
        unit = list(motif)
        for pos, base in enumerate(unit):
            if mode == "all_transitions":
                if rng.random() < transition_rate:
                    unit[pos] = trans_map[base]
            else:
                # Realistic telomere decay: A->G / T->C on G-rich strand, C->T / G->A on C-rich
                mutable = base in ("A", "T") if g_rich else base in ("C", "G")
                if mutable and rng.random() < transition_rate:
                    unit[pos] = trans_map[base]
        # Inject phase-breaking +1G / -1T style indels every `indel_every` units
        if indel_every > 0 and u_idx > 0 and u_idx % indel_every == 0:
            if (u_idx // indel_every) % 2 == 1:
                unit.append("G" if g_rich else "C")  # +1 bp insertion
            else:
                unit.pop()  # -1 bp deletion
        chunks.append("".join(unit))
    return "".join(chunks)


def _write_bed(bed_path: Path, chrs: dict[str, int], *, step_bp: int = 5_000) -> None:
    lines = ["chr\tgene_id\tstart\tend\tstrand\torder"]
    for cid, n_genes in chrs.items():
        for order in range(1, n_genes + 1):
            s = 10_000 + (order - 1) * step_bp
            e = s + 800
            lines.append(f"{cid}\t{cid}_g{order}\t{s}\t{e}\t+\t{order}")
    bed_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


# ---------------------------------------------------------------------------
# 1. N-cap blindness fix & de novo terminal repeat motif fallback
# ---------------------------------------------------------------------------


def test_n_capped_grch38_like_motif_inference_preserves_rule4_qc(tmp_path: Path) -> None:
    """10 kb N-caps must not blind infer_telomere_motif(), while ChrQC stays unknown (Hard Rule #4)."""
    rng = random.Random(101)
    # Include a rotated frame (AACCCT * 8) and standard TTAGGG * 12 behind 10 kb N-caps
    chr1 = ("N" * 10_000) + ("AACCCT" * 8) + _random_dna(rng, 4_000) + ("TTAGGG" * 12) + ("N" * 10_000)
    chr2 = ("N" * 12_000) + ("CCCTAA" * 10) + _random_dna(rng, 4_000) + ("AGGGTT" * 10) + ("N" * 12_000)

    inferred, counts = infer_telomere_motif({"1": chr1, "2": chr2}, min_units=5)
    assert inferred == "TTAGGG"
    assert counts["TTAGGG"] == 4

    # max_n_trim strictly bounds how far N-trimming looks
    capped, _ = infer_telomere_motif({"1": chr1, "2": chr2}, min_units=5, max_n_trim=1_000)
    assert capped is None

    fasta = _write_fasta(tmp_path, {"1": chr1, "2": chr2})
    report = scan_genome(
        fasta,
        EvidenceConfig(
            genome_label="GRCh38_sim",
            telomere_motif="auto",
            assembly_level="chromosome",
            cen_de_novo=False,
        ),
    )
    assert report.telomere_motif_used == "TTAGGG"
    assert report.inferred_telomere_motif == "TTAGGG"
    # Hard Rule #4: N-capped termini must NEVER be fabricated as present or absent!
    for qc in report.qc:
        assert qc.telomere_left == STATUS_UNKNOWN
        assert qc.telomere_right == STATUS_UNKNOWN


@pytest.mark.parametrize(
    "novel_motif",
    [
        "TTTCAGGG",      # 8-mer non-canonical
        "TTTTTTAGGG",    # 10-mer Cestrum-type
        "CTCGGTTATGGG",  # 12-mer Allium-type
    ],
)
def test_de_novo_terminal_motif_fallback_recovers_noncanonical_clades(
    tmp_path: Path, novel_motif: str
) -> None:
    """When none of the 6 presets match, infer_telomere_motif discovers 5–12 bp repeats at >=2 ends."""
    rng = random.Random(202 + len(novel_motif))
    rc_m = revcomp(novel_motif)
    # Mix N-capped and uncapped ends to verify N-trim + de novo fallback work together
    seqs = {
        "c1": ("N" * 5_000) + (novel_motif * 12) + _random_dna(rng, 3_000) + (rc_m * 12),
        "c2": (novel_motif * 10) + _random_dna(rng, 3_000) + (rc_m * 10) + ("N" * 5_000),
    }
    inferred, counts = infer_telomere_motif(seqs, min_units=5)
    assert inferred is not None
    assert len(inferred) == len(novel_motif)
    assert counts[inferred] == 4
    # Discovered motif must be a circular rotation of novel_motif or its reverse complement
    doubled_f = novel_motif + novel_motif
    doubled_r = rc_m + rc_m
    assert (inferred in doubled_f) or (inferred in doubled_r)

    fasta = _write_fasta(tmp_path, seqs, name=f"clade_{len(novel_motif)}.fa")
    rep = scan_genome(
        fasta,
        EvidenceConfig(
            genome_label="NovelClade",
            telomere_motif="auto",
            assembly_level="chromosome",
            cen_de_novo=False,
        ),
    )
    assert rep.inferred_telomere_motif == inferred
    assert rep.telomere_motif_used == inferred
    # Uncapped ends must register as terminal telomeres; N-capped ends stay unknown
    qc_map = {q.chr: q for q in rep.qc}
    assert qc_map["c1"].telomere_left == STATUS_UNKNOWN
    assert qc_map["c1"].telomere_right == "present"
    assert qc_map["c2"].telomere_left == "present"
    assert qc_map["c2"].telomere_right == STATUS_UNKNOWN


def test_de_novo_terminal_fallback_rejects_single_end_and_low_complexity(tmp_path: Path) -> None:
    """De novo terminal fallback requires >=2 ends and rejects low-complexity microsatellites."""
    rng = random.Random(303)
    # Single end only -> must NOT infer
    one_end = {"c1": ("TTTCAGGG" * 12) + _random_dna(rng, 3_000)}
    inf_one, _ = infer_telomere_motif(one_end, min_units=5, de_novo_min_ends=2)
    assert inf_one is None

    # Low-complexity ACATAT / ACTATAT / ATATAT at all 4 ends -> must NOT infer
    for bad_m in ("ATATAT", "ACATAT", "ACTATAT", "AATAAG"):
        seqs = {
            "c1": (bad_m * 15) + _random_dna(rng, 2_000) + (revcomp(bad_m) * 15),
            "c2": (bad_m * 15) + _random_dna(rng, 2_000) + (revcomp(bad_m) * 15),
        }
        inf_bad, _ = infer_telomere_motif(seqs, min_units=5)
        assert inf_bad is None, f"low-complexity motif {bad_m} should be rejected"


# ---------------------------------------------------------------------------
# 2. Indel-tolerant degraded ITS recovery & stitching (Human 2q13 regime)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("mut_mode", ["at_transitions", "all_transitions"])
def test_degraded_800bp_h2h_scar_recovered_and_stitched(tmp_path: Path, mut_mode: str) -> None:
    """800-bp ancient H2H scar with indels + 25% transitions is shattered by phase-locked scan
    under purity=0.50, but recovered whole by indel-tolerant degraded ITS stitching."""
    rng = random.Random(404 if mut_mode == "at_transitions" else 405)
    left_arm = _degrade_tandem_array(
        "TTAGGG", 68, rng, transition_rate=0.25, indel_every=4, mode=mut_mode
    )
    right_arm = _degrade_tandem_array(
        "CCCTAA", 68, rng, transition_rate=0.25, indel_every=4, mode=mut_mode
    )
    scar = left_arm + right_arm
    scar_start = 15_000
    scar_junction = scar_start + len(left_arm)
    scar_end = scar_start + len(scar)
    seq = _random_dna(rng, scar_start) + scar + _random_dna(rng, 15_000)

    # Confirm the legacy phase-locked scanner alone shatters the scar under purity=0.50
    legacy_raw = _scan_motif_arrays(seq, "TTAGGG", 1, 1, internal_min_units=4)
    legacy_surviving = [
        r
        for r in legacy_raw
        if r.kind == "its_candidate"
        and r.n_units >= 4
        and r.n_exact_units >= 2
        and r.purity >= 0.50
    ]
    legacy_max_plus = max((r.length for r in legacy_surviving if r.strand == "+"), default=0)
    assert legacy_max_plus < 120, f"expected legacy phase-locked + arm to shatter, got {legacy_max_plus}bp"

    # Upgraded scanner recovers BOTH continuous arms cleanly
    fasta = _write_fasta(tmp_path, {"chr2": seq}, name=f"scar_{mut_mode}.fa")
    rep = scan_genome(
        fasta,
        EvidenceConfig(
            genome_label="HsaSim",
            telomere_motif="TTAGGG",
            its_degraded=True,
            de_novo_h2h=False,  # isolate motif-driven degraded ITS path first
            cen_de_novo=False,
        ),
    )
    plus_hits = [r for r in rep.its() if r.strand == "+" and r.end > scar_start and r.start < scar_end]
    minus_hits = [r for r in rep.its() if r.strand == "-" and r.end > scar_start and r.start < scar_end]
    assert len(plus_hits) == 1, f"expected 1 stitched + arm, got {plus_hits}"
    assert len(minus_hits) == 1, f"expected 1 stitched - arm, got {minus_hits}"
    p_rec, m_rec = plus_hits[0], minus_hits[0]
    assert p_rec.source == "fasta_scan_degraded"
    assert m_rec.source == "fasta_scan_degraded"
    assert p_rec.length >= 0.75 * len(left_arm)
    assert m_rec.length >= 0.75 * len(right_arm)
    assert abs(p_rec.end - scar_junction) <= 30
    assert abs(m_rec.start - scar_junction) <= 30

    # Downstream _build_its_features pairs them into a single H2H feature
    raw_rows = [(r.start, r.end, r.n_units, r.strand, r.source, r.motif) for r in rep.its()]
    feats = _build_its_features(raw_rows)
    h2h_feats = [f for f in feats if f["head_to_head"]]
    assert len(h2h_feats) == 1
    assert h2h_feats[0]["end"] - h2h_feats[0]["start"] >= 600
    assert h2h_feats[0]["source"] == "fasta_scan_degraded"


# ---------------------------------------------------------------------------
# 3. TRUE Motif-Free De Novo Autonomous H2H Fusion-Scar Discovery
# ---------------------------------------------------------------------------


def test_motif_free_de_novo_h2h_discovers_degraded_vertebrate_and_noncanonical_scars(
    tmp_path: Path,
) -> None:
    """100% motif-free discovery recovers degraded 6-mer, 8-mer, and 10-mer H2H scars
    with exact polarity-flip junction localization and zero harmonic duplication."""
    rng = random.Random(505)
    # 1) Degraded 800-bp vertebrate 6-mer scar (25% transitions + indels)
    v_left = _degrade_tandem_array("TTAGGG", 68, rng, transition_rate=0.25, indel_every=4)
    v_right = _degrade_tandem_array("CCCTAA", 68, rng, transition_rate=0.25, indel_every=4)
    v_start = 12_000
    v_junc = v_start + len(v_left)
    chr_vert = _random_dna(rng, v_start) + v_left + v_right + _random_dna(rng, 12_000)

    # 2) Degraded non-canonical 8-mer scar (TTTCAGGG -> CCCTGAAA) with 20-bp junction filler
    n8_left = _degrade_tandem_array("TTTCAGGG", 45, rng, transition_rate=0.15, indel_every=6)
    n8_right = _degrade_tandem_array(revcomp("TTTCAGGG"), 45, rng, transition_rate=0.15, indel_every=6)
    n8_filler = _random_dna(rng, 20)
    n8_start = 10_000
    n8_junc = n8_start + len(n8_left) + len(n8_filler) // 2
    chr_n8 = _random_dna(rng, n8_start) + n8_left + n8_filler + n8_right + _random_dna(rng, 10_000)

    # 3) Degraded 10-mer Cestrum-type scar (TTTTTTAGGG -> CCCTAAAAAA)
    n10_left = _degrade_tandem_array("TTTTTTAGGG", 35, rng, transition_rate=0.10, indel_every=7)
    n10_right = _degrade_tandem_array(revcomp("TTTTTTAGGG"), 35, rng, transition_rate=0.10, indel_every=7)
    chr_n10 = _random_dna(rng, 8_000) + n10_left + n10_right + _random_dna(rng, 8_000)

    # 4) Tail-to-tail (CCCTAA -> TTAGGG) control: must be tagged tail_to_tail_c_rich
    t2t_left = _degrade_tandem_array("CCCTAA", 50, rng, transition_rate=0.15, indel_every=6)
    t2t_right = _degrade_tandem_array("TTAGGG", 50, rng, transition_rate=0.15, indel_every=6)
    chr_t2t = _random_dna(rng, 10_000) + t2t_left + t2t_right + _random_dna(rng, 10_000)

    scars = scan_de_novo_h2h_scars({"c_vert": chr_vert, "c_n8": chr_n8, "c_n10": chr_n10, "c_t2t": chr_t2t})
    by_chr: dict[str, list[DeNovoH2HScar]] = {}
    for sc in scars:
        by_chr.setdefault(sc.chr, []).append(sc)

    # Exactly 1 scar on c_vert (no p=12 harmonic duplicate!), canonicalized to TTAGGG -> CCCTAA
    assert len(by_chr.get("c_vert", [])) == 1
    sv = by_chr["c_vert"][0]
    assert sv.period == 6
    assert sv.left_motif == "TTAGGG"
    assert sv.right_motif == "CCCTAA"
    assert sv.polarity == "head_to_head_g_rich"
    assert abs(sv.junction_bp - v_junc) <= 20
    assert sv.total_units >= 90

    # Exactly 1 scar on c_n8 (period=8)
    assert len(by_chr.get("c_n8", [])) == 1
    sn8 = by_chr["c_n8"][0]
    assert sn8.period == 8
    assert sn8.left_motif in ("TTTCAGGG" * 2)
    assert sn8.right_motif == revcomp(sn8.left_motif)
    assert abs(sn8.junction_bp - n8_junc) <= 25

    # Exactly 1 scar on c_n10 (period=10 Cestrum-type passes Stage-1 homopolymer filter!)
    assert len(by_chr.get("c_n10", [])) == 1
    sn10 = by_chr["c_n10"][0]
    assert sn10.period == 10
    assert sn10.left_motif in ("TTTTTTAGGG" * 2)
    assert sn10.right_motif == revcomp(sn10.left_motif)

    # Tail-to-tail control accurately labeled tail_to_tail_c_rich
    assert len(by_chr.get("c_t2t", [])) == 1
    assert by_chr["c_t2t"][0].polarity == "tail_to_tail_c_rich"

    # Even when scan_genome is given the WRONG plant motif (TTTAGGG), de_novo_h2h
    # still surfaces the vertebrate TTAGGG->CCCTAA scar into report.its()!
    fasta = _write_fasta(tmp_path, {"chr2": chr_vert})
    rep_wrong_motif = scan_genome(
        fasta,
        EvidenceConfig(
            genome_label="BlindHuman",
            telomere_motif="TTTAGGG",  # intentionally wrong!
            de_novo_h2h=True,
            cen_de_novo=False,
        ),
    )
    dn_its = [r for r in rep_wrong_motif.its() if r.source == "de_novo_h2h"]
    assert len(dn_its) == 2
    assert {r.strand for r in dn_its} == {"+", "-"}
    assert all(r.motif == "TTAGGG" for r in dn_its)


# ---------------------------------------------------------------------------
# 4. Negative controls: low-complexity microsatellites & pure random DNA
# ---------------------------------------------------------------------------


def test_low_complexity_filter_and_zero_false_positives_on_microsatellites_and_random() -> None:
    """Reject AT/GC microsatellites (ACATAT, ACTATAT, dinucs, trinucs) and yield 0 FP on 500 kb random DNA."""
    # Direct motif filter checks
    for good in ("TTAGG", "TTAGGG", "TTTAGGG", "TTAGGC", "TTTTAGGG", "TTTTTTAGGG", "CTCGGTTATGGG", "TTCAGG"):
        assert not _is_low_complexity_telomere_motif(good), f"canonical/real motif {good} falsely rejected"
    for bad in (
        "AAAAAA", "ATATAT", "CACACA", "ACATAT", "ACTATAT", "ATATGT", "ATATAGT",
        "AATAAT", "AATAAG", "CAGCGG", "CAGCAGC", "AGCAGCCAGCC", "TTAGTTAGT",
        "AGGGC", "CCCTG", "AGCGG", "TTAGGGTTAGGG", "TTAGGGTTGGGG",
    ):
        assert _is_low_complexity_telomere_motif(bad), f"low-complexity motif {bad} falsely accepted"

    rng = random.Random(606)
    # Plant 800-bp inverted microsatellite traps + >=80%-GC VNTR traps + a giant 32 kb HSAT3 satellite block
    traps = [
        ("ACATAT", revcomp("ACATAT")),
        ("ACTATAT", revcomp("ACTATAT")),
        ("ATATAT", "ATATAT"),
        ("CACACA", "TGTGTG"),
        ("AATAAT", "ATTATT"),
        ("AATAAG", revcomp("AATAAG")),
        ("CAGCGG", revcomp("CAGCGG")),
        ("CAGCAGC", revcomp("CAGCAGC")),
        ("AGGGC", revcomp("AGGGC")),
        ("AGCGG", revcomp("AGCGG")),
    ]
    chunks: list[str] = [_random_dna(rng, 2_000)]
    for m1, m2 in traps:
        chunks.append(m1 * 65 + m2 * 65)
        chunks.append(_random_dna(rng, 2_000))
    # Giant 32 kb HSAT3-like pericentromeric satellite inversion block (>25 kb max_block_bp)
    chunks.append("AATGG" * 3_200 + "CCATT" * 3_200)
    chunks.append(_random_dna(rng, 2_000))
    trap_chr = "".join(chunks)

    # Also build 500 kb of pure random DNA across 5 chromosomes
    seqs = {"trap_chr": trap_chr}
    for i in range(5):
        seqs[f"rand_{i}"] = _random_dna(rng, 100_000)

    scars = scan_de_novo_h2h_scars(seqs)
    assert scars == [], f"expected 0 FP on microsatellites and 500 kb random DNA, got {scars}"


# ---------------------------------------------------------------------------
# 5. Downstream events.py corridor, permutation, and BH-FDR integration
# ---------------------------------------------------------------------------


def test_events_integrates_degraded_and_de_novo_h2h_with_strict_bh_fdr(tmp_path: Path) -> None:
    """events.py certifies degraded & motif-free de_novo_h2h scars under strict BH-FDR,
    blocks noisy de_novo_h2h backgrounds, and isolates unrelated motif backgrounds."""
    rng = random.Random(707)
    beds_dir = tmp_path / "beds"
    beds_dir.mkdir()
    _write_bed(beds_dir / "F1.bed", {"c1": 120}, step_bp=5_000)
    _write_bed(beds_dir / "U1.bed", {"c1": 60, "c2": 60}, step_bp=5_000)

    # Build fused F1 chr c1 (~700 kb) with a degraded 800-bp TTAGGG->CCCTAA scar at the 310 kb junction
    # AND 10 kb N-caps on F1 while unfused U1 has intact TTAGGG terminal telomeres.
    left_scar = _degrade_tandem_array("TTAGGG", 66, rng, transition_rate=0.25, indel_every=4)
    right_scar = _degrade_tandem_array("CCCTAA", 66, rng, transition_rate=0.25, indel_every=4)
    junc_pos = 310_000
    f1_seq = (
        ("N" * 10_000)
        + ("CCCTAA" * 20)
        + _random_dna(rng, junc_pos - 10_120)
        + left_scar
        + right_scar
        + _random_dna(rng, 350_000)
        + ("TTAGGG" * 20)
        + ("N" * 10_000)
    )
    telo = "TTAGGG" * 25
    u1_c1 = telo + _random_dna(rng, 340_000) + revcomp(telo)
    u1_c2 = telo + _random_dna(rng, 340_000) + revcomp(telo)

    leaf_runs = {
        ("F1", "c1"): [
            {"block_id": "B01", "start": 1, "end": 60, "n_columns": 60, "orientation": "+"},
            {"block_id": "B02", "start": 61, "end": 120, "n_columns": 60, "orientation": "-"},
        ],
        ("U1", "c1"): [{"block_id": "B01", "start": 1, "end": 60, "n_columns": 60, "orientation": "+"}],
        ("U1", "c2"): [{"block_id": "B02", "start": 1, "end": 60, "n_columns": 60, "orientation": "+"}],
    }
    leaf_orders = {
        ("F1", "c1"): [("B01", "+"), ("B02", "-")],
        ("U1", "c1"): [("B01", "+")],
        ("U1", "c2"): [("B02", "+")],
    }

    # --- Arm A: telomere_motif="auto" (N-cap trim + fasta_scan_degraded) ---
    ev_a = tmp_path / "ev_auto"
    ev_a.mkdir()
    for sp, recs in (("F1", {"c1": f1_seq}), ("U1", {"c1": u1_c1, "c2": u1_c2})):
        fa = _write_fasta(ev_a, recs, name=f"{sp}.fa")
        rep = scan_genome(
            fa,
            EvidenceConfig(genome_label=sp, telomere_motif="auto", cen_de_novo=False),
            bed_path=beds_dir / f"{sp}.bed",
        )
        write_telomeres_bed(rep, ev_a / f"{sp}.telomeres.bed")
        write_arrays_tsv(rep.its(), ev_a / f"{sp}.its_candidates.tsv", ITS_COLUMNS, sp)
        write_arrays_tsv(rep.centromeres(), ev_a / f"{sp}.centromere_candidates.tsv", CENTROMERE_COLUMNS, sp)
        write_assembly_qc(rep, ev_a / f"{sp}.assembly_qc.tsv")

    seq_ev_a = _load_contiguous_sequence_evidence(
        ev_a, [beds_dir], ["F1", "U1"], leaf_runs, leaf_orders, permutation_seed=7
    )
    assert seq_ev_a["directed_its_hits"], "auto degraded ITS must hit the B01:t~B02:t corridor"
    ce_a = _cross_validate_contiguous_coupled_event(
        {"kind": "eej", "gained_directed": ["B01:t~B02:t"], "gained": [["B01", "B02"]]},
        seq_ev_a,
        {"F1"},
        {},
    )
    assert ce_a["its_scar"] == "present"
    assert ce_a["its_head_to_head"] is True
    assert ce_a["mechanism_hint"] == "eej_head_to_head_its_supported"

    # --- Arm B: WRONG motif (TTTAGGG) on F1 -> de_novo_h2h autonomously rescues certification ---
    ev_b = tmp_path / "ev_blind"
    ev_b.mkdir()
    # F1 scanned with WRONG motif TTTAGGG (only de_novo_h2h can find the 2q13-like TTAGGG scar!)
    fa_f1 = _write_fasta(ev_b, {"c1": f1_seq}, name="F1.fa")
    rep_f1 = scan_genome(
        fa_f1,
        EvidenceConfig(genome_label="F1", telomere_motif="TTTAGGG", de_novo_h2h=True, cen_de_novo=False),
        bed_path=beds_dir / "F1.bed",
    )
    write_telomeres_bed(rep_f1, ev_b / "F1.telomeres.bed")
    write_arrays_tsv(rep_f1.its(), ev_b / "F1.its_candidates.tsv", ITS_COLUMNS, "F1")
    write_arrays_tsv([], ev_b / "F1.centromere_candidates.tsv", CENTROMERE_COLUMNS, "F1")
    write_assembly_qc(rep_f1, ev_b / "F1.assembly_qc.tsv")
    # U1 scanned with auto so unfused telomeres are known
    fa_u1 = _write_fasta(ev_b, {"c1": u1_c1, "c2": u1_c2}, name="U1.fa")
    rep_u1 = scan_genome(
        fa_u1,
        EvidenceConfig(genome_label="U1", telomere_motif="auto", cen_de_novo=False),
        bed_path=beds_dir / "U1.bed",
    )
    write_telomeres_bed(rep_u1, ev_b / "U1.telomeres.bed")
    write_arrays_tsv(rep_u1.its(), ev_b / "U1.its_candidates.tsv", ITS_COLUMNS, "U1")
    write_arrays_tsv([], ev_b / "U1.centromere_candidates.tsv", CENTROMERE_COLUMNS, "U1")
    write_assembly_qc(rep_u1, ev_b / "U1.assembly_qc.tsv")

    seq_ev_b = _load_contiguous_sequence_evidence(
        ev_b, [beds_dir], ["F1", "U1"], leaf_runs, leaf_orders, permutation_seed=7
    )
    ce_b = _cross_validate_contiguous_coupled_event(
        {"kind": "eej", "gained_directed": ["B01:t~B02:t"], "gained": [["B01", "B02"]]},
        seq_ev_b,
        {"F1"},
        {},
    )
    assert ce_b["its_scar"] == "present"
    assert ce_b["its_head_to_head"] is True
    assert ce_b["its_de_novo_h2h"] is True
    assert "de_novo_h2h" in ce_b["its_sources"]

    # --- Arm C & D: Strict BH-FDR blocks high-background same-motif de_novo_h2h,
    #                while isolating unrelated background motifs (e.g. AATGG satellite) ---
    ev_cd = tmp_path / "ev_fdr"
    ev_cd.mkdir()
    beds_10m = tmp_path / "beds_10m"
    beds_10m.mkdir()
    _write_bed(beds_10m / "F1.bed", {"c1": 200}, step_bp=48_000)
    _write_bed(beds_10m / "U1.bed", {"c1": 100, "c2": 100}, step_bp=48_000)
    (ev_cd / "F1.assembly_qc.tsv").write_text(
        "genome\tchr\tlength\tn_genes\tn_n_gaps\tn_n_bases\ttelomere_left\ttelomere_right\tcoordinate_system\n"
        "F1\tc1\t10000000\t200\t0\t0\tunknown\tunknown\tbp\n",
        encoding="utf-8",
    )
    (ev_cd / "U1.assembly_qc.tsv").write_text(
        "genome\tchr\tlength\tn_genes\tn_n_gaps\tn_n_bases\ttelomere_left\ttelomere_right\tcoordinate_system\n"
        "U1\tc1\t5000000\t100\t0\t0\tpresent\tpresent\tbp\n"
        "U1\tc2\t5000000\t100\t0\t0\tpresent\tpresent\tbp\n",
        encoding="utf-8",
    )
    # 1 unique TTAGGG de_novo_h2h scar at the 4.8 Mb junction + 40 scattered AATGG satellite H2H loci
    its_rows = ["\t".join(ITS_COLUMNS)]
    its_rows.append("j_p\tF1\tc1\t4810000\t4810300\tbp\tTTAGGG\t+\t300\t50\t15\t0.850\tunknown\tpresent\tde_novo_h2h")
    its_rows.append("j_m\tF1\tc1\t4810300\t4810700\tbp\tTTAGGG\t-\t400\t66\t25\t0.880\tunknown\tpresent\tde_novo_h2h")
    for k in range(40):
        pos = 150_000 + k * 240_000
        its_rows.append(f"sat_{k}p\tF1\tc1\t{pos}\t{pos + 150}\tbp\tAATGG\t+\t150\t30\t20\t0.900\tunknown\tpresent\tde_novo_h2h")
        its_rows.append(f"sat_{k}m\tF1\tc1\t{pos + 160}\t{pos + 310}\tbp\tAATGG\t-\t150\t30\t20\t0.900\tunknown\tpresent\tde_novo_h2h")
    (ev_cd / "F1.its_candidates.tsv").write_text("\n".join(its_rows) + "\n", encoding="utf-8")
    (ev_cd / "U1.its_candidates.tsv").write_text("\t".join(ITS_COLUMNS) + "\n", encoding="utf-8")

    lr_10m = {
        ("F1", "c1"): [
            {"block_id": "B01", "start": 1, "end": 100, "n_columns": 100, "orientation": "+"},
            {"block_id": "B02", "start": 101, "end": 200, "n_columns": 100, "orientation": "-"},
        ],
        ("U1", "c1"): [{"block_id": "B01", "start": 1, "end": 100, "n_columns": 100, "orientation": "+"}],
        ("U1", "c2"): [{"block_id": "B02", "start": 1, "end": 100, "n_columns": 100, "orientation": "+"}],
    }
    lo_10m = {
        ("F1", "c1"): [("B01", "+"), ("B02", "-")],
        ("U1", "c1"): [("B01", "+")],
        ("U1", "c2"): [("B02", "+")],
    }
    # Unique TTAGGG scar certifies despite 40 background AATGG satellite loci!
    ev_iso = _load_contiguous_sequence_evidence(
        ev_cd, [beds_10m], ["F1", "U1"], lr_10m, lo_10m, permutation_seed=11
    )
    assert len(ev_iso["certified_derived_eej_joins"]) == 1

    # Now remove the unique TTAGGG scar so ONLY the 40-hit noisy AATGG hits the junction -> MUST NOT certify!
    noisy_only = [line for line in its_rows if not line.startswith("j_")]
    (ev_cd / "F1.its_candidates.tsv").write_text("\n".join(noisy_only) + "\n", encoding="utf-8")
    ev_noisy = _load_contiguous_sequence_evidence(
        ev_cd, [beds_10m], ["F1", "U1"], lr_10m, lo_10m, permutation_seed=11
    )
    assert ev_noisy["certified_derived_eej_joins"] == []


# ---------------------------------------------------------------------------
# 6. Determinism (Hard Rule #3) & speed sanity check
# ---------------------------------------------------------------------------


def test_determinism_and_vectorized_speed(tmp_path: Path) -> None:
    """Two independent runs produce byte-identical TSVs and scan 2 Mb swiftly."""
    rng = random.Random(808)
    left_scar = _degrade_tandem_array("TTAGGG", 60, rng, transition_rate=0.22, indel_every=5)
    right_scar = _degrade_tandem_array("CCCTAA", 60, rng, transition_rate=0.22, indel_every=5)
    seq_2m = (
        ("N" * 10_000)
        + ("CCCTAA" * 15)
        + _random_dna(rng, 1_000_000)
        + left_scar
        + right_scar
        + _random_dna(rng, 1_000_000)
        + ("TTAGGG" * 15)
        + ("N" * 10_000)
    )
    fasta = _write_fasta(tmp_path, {"chr2": seq_2m}, name="det_2m.fa")
    cfg = EvidenceConfig(
        genome_label="Det",
        telomere_motif="auto",
        its_degraded=True,
        de_novo_h2h=True,
        cen_de_novo=False,
    )
    t0 = time.perf_counter()
    rep1 = scan_genome(fasta, cfg)
    elapsed = time.perf_counter() - t0
    rep2 = scan_genome(fasta, cfg)

    assert elapsed < 5.0, f"2 Mb degraded + de_novo_h2h scan took {elapsed:.2f}s (expected < 5s)"
    assert rep1.de_novo_h2h_scars == rep2.de_novo_h2h_scars
    assert len(rep1.de_novo_h2h_scars) == 1

    tsv1 = tmp_path / "run1.its.tsv"
    tsv2 = tmp_path / "run2.its.tsv"
    write_arrays_tsv(rep1.its(), tsv1, ITS_COLUMNS, "Det")
    write_arrays_tsv(rep2.its(), tsv2, ITS_COLUMNS, "Det")
    assert tsv1.read_bytes() == tsv2.read_bytes()


def test_eval_script_portable_paths_and_missing_root_error(tmp_path: Path) -> None:
    """its_autonomy_eval.py has zero hardcoded author paths and gives actionable PANCAKE_DATA_ROOT error."""
    import subprocess
    import sys

    root = Path(__file__).resolve().parents[2]
    script = root / "benchmarks/scripts/its_autonomy_eval.py"
    text = script.read_text(encoding="utf-8")
    for forbidden in ("/home/", "/Users/", "/run/media/", "/mnt/", "/media/"):
        assert forbidden not in text

    missing = tmp_path / "no_such_data_root"
    proc = subprocess.run(
        [sys.executable, str(script), "--data-root", str(missing), "--species", "human_chr2"],
        cwd=root,
        capture_output=True,
        text=True,
    )
    assert proc.returncode != 0
    assert "PANCAKE_DATA_ROOT" in (proc.stdout + proc.stderr)


def test_evidence_cli_no_its_degraded_and_no_de_novo_h2h_flags(tmp_path: Path) -> None:
    """pancake evidence exposes --no-its-degraded and --no-de-novo-h2h and wires them to EvidenceConfig."""
    from pancake.cli import _cmd_evidence, build_parser

    parser = build_parser()
    rng = random.Random(909)
    left_scar = _degrade_tandem_array("TTAGGG", 66, rng, transition_rate=0.25, indel_every=4)
    right_scar = _degrade_tandem_array("CCCTAA", 66, rng, transition_rate=0.25, indel_every=4)
    seq = _random_dna(rng, 10_000) + left_scar + right_scar + _random_dna(rng, 10_000)
    fasta = _write_fasta(tmp_path, {"chr2": seq}, name="cli_scar.fa")

    # Default (both flags off => its_degraded=True, de_novo_h2h=True): wrong motif still finds de_novo_h2h
    out_default = tmp_path / "out_default"
    args_default = parser.parse_args(
        [
            "evidence",
            "--fasta",
            str(fasta),
            "--telomere-motif",
            "TTTAGGG",
            "--no-cen-de-novo",
            "--label",
            "CLI",
            "--out-prefix",
            str(out_default),
        ]
    )
    assert args_default.no_its_degraded is False
    assert args_default.no_de_novo_h2h is False
    assert _cmd_evidence(args_default) == 0
    its_default = (tmp_path / "out_default.its_candidates.tsv").read_text(encoding="utf-8")
    assert "de_novo_h2h" in its_default

    # With --no-its-degraded and --no-de-novo-h2h: neither degraded nor de_novo_h2h rows are emitted
    out_off = tmp_path / "out_off"
    args_off = parser.parse_args(
        [
            "evidence",
            "--fasta",
            str(fasta),
            "--telomere-motif",
            "TTTAGGG",
            "--no-its-degraded",
            "--no-de-novo-h2h",
            "--no-cen-de-novo",
            "--label",
            "CLI",
            "--out-prefix",
            str(out_off),
        ]
    )
    assert args_off.no_its_degraded is True
    assert args_off.no_de_novo_h2h is True
    assert _cmd_evidence(args_off) == 0
    its_off = (tmp_path / "out_off.its_candidates.tsv").read_text(encoding="utf-8")
    assert "de_novo_h2h" not in its_off
    assert "fasta_scan_degraded" not in its_off


