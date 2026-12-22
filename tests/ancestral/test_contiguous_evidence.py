#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""End-to-end sequence-evidence integration tests for contiguous reconstruction (ARCHITECTURE §2.3, §2.6)."""

from __future__ import annotations

import csv
import json
import random
from pathlib import Path

from pancake.ancestral import (
    KaryotypeConfig,
    reconstruct_contiguous_karyotypes,
    reconstruct_multigenome_karyotypes,
)
from pancake.ancestral.events import _resolve_evidence_chr_map
from pancake.evidence import (
    CENTROMERE_COLUMNS,
    ITS_COLUMNS,
    EvidenceConfig,
    scan_genome,
    write_arrays_tsv,
    write_assembly_qc,
    write_telomeres_bed,
)
from pancake.report import render_evolution_report, render_filmstrip
from pancake.sim.sequence import revcomp


def _write_atoms(run_dir: Path, rows: list[dict[str, str]]) -> None:
    fields = [
        "atom_id",
        "genome",
        "chromosome",
        "start_order",
        "end_order",
        "n_columns",
        "orientation",
        "copy_slot_id",
        "unit_status",
    ]
    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def _write_bed(bed_path: Path, chrs: dict[str, int], *, step_bp: int = 2_000) -> None:
    lines = ["chr\tgene_id\tstart\tend\tstrand\torder"]
    for cid, n_genes in chrs.items():
        for order in range(1, n_genes + 1):
            s = 10_000 + (order - 1) * step_bp
            e = s + 800
            lines.append(f"{cid}\t{cid}_g{order}\t{s}\t{e}\t+\t{order}")
    bed_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _scan_and_write_evidence(
    ev_dir: Path,
    sp: str,
    records: dict[str, str],
    bed_path: Path,
    *,
    motif: str = "TTTAGGG",
    cen_monomer: str | None = None,
) -> None:
    fa_path = ev_dir / f"{sp}.fa"
    with fa_path.open("w", encoding="utf-8") as fh:
        for cid, seq in records.items():
            fh.write(f">{cid}\n{seq}\n")
    cfg = EvidenceConfig(
        genome_label=sp,
        telomere_motif=motif,
        cen_monomer=cen_monomer,
        cen_bootstrap_rounds=0,
        cen_de_novo=False,
        assembly_level="chromosome",
    )
    rep = scan_genome(fa_path, cfg, bed_path=bed_path)
    write_telomeres_bed(rep, ev_dir / f"{sp}.telomeres.bed")
    write_arrays_tsv(
        rep.its(), ev_dir / f"{sp}.its_candidates.tsv", ITS_COLUMNS, sp
    )
    write_arrays_tsv(
        rep.centromeres(),
        ev_dir / f"{sp}.centromere_candidates.tsv",
        CENTROMERE_COLUMNS,
        sp,
    )
    write_assembly_qc(rep, ev_dir / f"{sp}.assembly_qc.tsv")


def test_chr_map_prefix_crosswalk_os01_to_1(tmp_path: Path) -> None:
    bed = tmp_path / "Oryza_sativa.bed"
    _write_bed(bed, {"Os01": 60, "Os02": 50, "Os03": 40}, step_bp=10_000)
    qc_rows = [
        {"chr": "1", "length": "700000"},
        {"chr": "2", "length": "600000"},
        {"chr": "3", "length": "500000"},
        {"chr": "Mt", "length": "490000"},
        {"chr": "super_1", "length": "45000"},
    ]
    cmap = _resolve_evidence_chr_map(bed, qc_rows)
    assert cmap == {"1": "Os01", "2": "Os02", "3": "Os03"}


def test_contiguous_signed_extremity_telomeres_keep_internal_breaks_unknown(
    tmp_path: Path,
) -> None:
    """Signed extremity voting caps true outward chromosome tips while leaving unclosed CAR break faces unknown."""
    panel_dir = tmp_path / "panel"
    run_dir = panel_dir / "mg_run"
    beds_dir = panel_dir / "beds"
    ev_dir = panel_dir / "evidence"
    for d in (run_dir, beds_dir, ev_dir):
        d.mkdir(parents=True)

    # 4 species: CladeA (A1, A2) has B1(+)~B2(+); CladeB (B1s, B2s) has B1(+)~B2(-)
    # -> terminal inversion conflict at Root if no outgroup polarizes B1~B2, leaving B1 and B2 open at Root.
    tree = "((A1:1,A2:1)CladeA:1,(S1:1,S2:1)CladeS:1)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({
            "run_id": "signed_ext_telo",
            "genomes": ["A1", "A2", "S1", "S2"],
            "inputs": [str(panel_dir / "coll" / "A1__A2.coll")],
            "parameters": {"tree_newick": tree},
        }),
        encoding="utf-8",
    )

    atom_rows: list[dict[str, str]] = []
    for sp, flip_f2 in (("A1", False), ("A2", False), ("S1", True), ("S2", True)):
        # Block 1: F1, F2 on chr1 orders 1..80
        atom_rows.append({
            "atom_id": "F1", "genome": sp, "chromosome": "chr1",
            "start_order": "1", "end_order": "40", "n_columns": "40",
            "orientation": "+", "copy_slot_id": "single", "unit_status": "segment",
        })
        atom_rows.append({
            "atom_id": "F2", "genome": sp, "chromosome": "chr1",
            "start_order": "41", "end_order": "80", "n_columns": "40",
            "orientation": "+", "copy_slot_id": "single", "unit_status": "segment",
        })
        # Block 2 (split on chr2 in a 5th or opposing orientation on chr1):
        # Make S1, S2 carry F3, F4 on chr2 so B1 and B2 are distinct macro-blocks,
        # while A1, A2 fuse B1(+)~B2(+) on chr1!
        c2 = "chr2" if flip_f2 else "chr1"
        o_base = 1 if flip_f2 else 81
        atom_rows.append({
            "atom_id": "F3", "genome": sp, "chromosome": c2,
            "start_order": str(o_base), "end_order": str(o_base + 39), "n_columns": "40",
            "orientation": "+", "copy_slot_id": "single", "unit_status": "segment",
        })
        atom_rows.append({
            "atom_id": "F4", "genome": sp, "chromosome": c2,
            "start_order": str(o_base + 40), "end_order": str(o_base + 79), "n_columns": "40",
            "orientation": "+", "copy_slot_id": "single", "unit_status": "segment",
        })
    _write_atoms(run_dir, atom_rows)

    # Only A1 and A2 (fused chr1: B1(+) -> B2(+)) have terminal telomeres at B1:h (left)
    # and B2:t (right); S1 and S2 lack telomere arrays at the internal B1:t and B2:h faces!
    rng = random.Random(7)
    telo = "TTTAGGG" * 25
    cen_mono = "".join(rng.choice("ACGT") for _ in range(160))
    for sp, fused in (("A1", True), ("A2", True), ("S1", False), ("S2", False)):
        if fused:
            _write_bed(beds_dir / f"{sp}.bed", {"chr1": 160})
            seq = (
                telo
                + "".join(rng.choice("ACGT") for _ in range(40_000))
                + (cen_mono * 40)
                + "".join(rng.choice("ACGT") for _ in range(300_000))
                + revcomp(telo)
            )
            _scan_and_write_evidence(
                ev_dir, sp, {"chr1": seq}, beds_dir / f"{sp}.bed", cen_monomer=cen_mono
            )
        else:
            _write_bed(beds_dir / f"{sp}.bed", {"chr1": 80, "chr2": 80})
            # S1/S2 have left telomere on chr1 (B1:h) and right telomere on chr2 (B2:t),
            # while chr1 right end (B1:t) and chr2 left end (B2:h) are N-gap unknown!
            s_c1 = (
                telo
                + "".join(rng.choice("ACGT") for _ in range(30_000))
                + (cen_mono * 40)
                + "".join(rng.choice("ACGT") for _ in range(150_000))
                + ("N" * 30)
            )
            s_c2 = (
                ("N" * 30)
                + "".join(rng.choice("ACGT") for _ in range(30_000))
                + (cen_mono * 40)
                + "".join(rng.choice("ACGT") for _ in range(150_000))
                + revcomp(telo)
            )
            _scan_and_write_evidence(
                ev_dir,
                sp,
                {"chr1": s_c1, "chr2": s_c2},
                beds_dir / f"{sp}.bed",
                cen_monomer=cen_mono,
            )

    res_no_ev = reconstruct_multigenome_karyotypes(
        run_dir, skeleton="contiguous", min_msu_columns=50, min_locus_msu_columns=20
    )
    res_ev = reconstruct_multigenome_karyotypes(
        run_dir,
        skeleton="contiguous",
        evidence_dir=ev_dir,
        min_msu_columns=50,
        min_locus_msu_columns=20,
    )
    # Default evidence attachment never mutates CAR topology
    assert [c.msu_order for c in res_no_ev.nodes["CladeS"].chromosomes] == [
        c.msu_order for c in res_ev.nodes["CladeS"].chromosomes
    ]
    # On CladeS (2 separate chromosomes [B1(+)] and [B2(+)]), ONLY B1's left tip (B1:h)
    # and B2's right tip (B2:t) have conserved telomere support; B1:t and B2:h stay 'unknown'!
    clade_s_chrs = res_ev.nodes["CladeS"].chromosomes
    assert len(clade_s_chrs) == 2
    telo_pairs = {(cv.telomere_left, cv.telomere_right) for cv in clade_s_chrs}
    assert telo_pairs == {("present", "unknown"), ("unknown", "present")}
    assert res_ev.nodes["CladeS"].n_monocentric == 2


def test_contiguous_cross_validates_ncf_eej_centric_fission_and_missing_fasta(
    tmp_path: Path,
) -> None:
    """Closed-loop cross-validation of EEJ (H2H-ITS + TEL), NCF (donor-CEN + ITS), centric fission (CEN + TEL-heal), and missing FASTA -> unknown."""
    panel_dir = tmp_path / "panel_xval"
    run_dir = panel_dir / "mg_run"
    beds_dir = panel_dir / "beds"
    ev_dir = panel_dir / "evidence"
    for d in (run_dir, beds_dir, ev_dir):
        d.mkdir(parents=True)

    # Ancestral karyotype across tree (((Ref1,FusedEEJ)C1,(Ref2,NCFLeaf)C2)Crown,(FisLeaf,UnscannedOut)OutClade)Root;
    # 5 ancestral chromosomes:
    # - ChrA: [A1(+), A2(+)] (split by NCF in NCFLeaf where Donor D1(+) inserts: A1(+) - D1(+) - A2(+))
    # - ChrD: [D1(+)]
    # - ChrE1: [E1(+)], ChrE2: [E2(+)] (fused head-to-head E1(+)~E2(-) -> E1:t~E2:t in FusedEEJ)
    # - ChrF: [K1(+), K2(+)] (fissioned into [K1(+)] and [K2(+)] in FisLeaf across centromere with healed telomeres)
    tree = "(((Ref1:1,FusedEEJ:1)C1:1,(Ref2:1,NCFLeaf:1)C2:1)Crown:1,(FisLeaf:1,UnscannedOut:1)OutClade:1)Root;"
    genomes = ["Ref1", "FusedEEJ", "Ref2", "NCFLeaf", "FisLeaf", "UnscannedOut"]
    (run_dir / "run_manifest.json").write_text(
        json.dumps({
            "run_id": "xval_full",
            "genomes": genomes,
            "parameters": {"tree_newick": tree},
        }),
        encoding="utf-8",
    )

    block_atoms = {
        "A1": ("a1_1", "a1_2"),
        "A2": ("a2_1", "a2_2"),
        "D1": ("d1_1", "d1_2"),
        "E1": ("e1_1", "e1_2"),
        "E2": ("e2_1", "e2_2"),
        "K1": ("k1_1", "k1_2"),
        "K2": ("k2_1", "k2_2"),
    }

    def _emit_chr(rows: list[dict[str, str]], sp: str, cid: str, chain: list[tuple[str, str]]) -> int:
        cursor = 1
        for blk_key, ori in chain:
            a_first, a_second = block_atoms[blk_key]
            pair = (a_first, a_second) if ori == "+" else (a_second, a_first)
            for aid in pair:
                rows.append({
                    "atom_id": aid,
                    "genome": sp,
                    "chromosome": cid,
                    "start_order": str(cursor),
                    "end_order": str(cursor + 29),
                    "n_columns": "30",
                    "orientation": ori,
                    "copy_slot_id": "single",
                    "unit_status": "segment",
                })
                cursor += 30
        return cursor - 1

    layouts: dict[str, dict[str, list[tuple[str, str]]]] = {
        "Ref1": {
            "cA": [("A1", "+"), ("A2", "+")],
            "cD": [("D1", "+")],
            "cE1": [("E1", "+")],
            "cE2": [("E2", "+")],
            "cK": [("K1", "+"), ("K2", "+")],
        },
        "Ref2": {
            "cA": [("A1", "+"), ("A2", "+")],
            "cD": [("D1", "+")],
            "cE1": [("E1", "+")],
            "cE2": [("E2", "+")],
            "cK": [("K1", "+"), ("K2", "+")],
        },
        "UnscannedOut": {
            "cA1": [("A1", "+")],
            "cA2": [("A2", "+")],
            "cD": [("D1", "+")],
            "cE1": [("E1", "+")],
            "cE2": [("E2", "+")],
            "cK": [("K1", "+"), ("K2", "+")],
        },
        "FusedEEJ": {
            "cA": [("A1", "+"), ("A2", "+")],
            "cD": [("D1", "+")],
            "cEEJ": [("E1", "+"), ("E2", "-")],
            "cK": [("K1", "+"), ("K2", "+")],
        },
        "NCFLeaf": {
            "cNCF": [("A1", "+"), ("D1", "+"), ("A2", "+")],
            "cE1": [("E1", "+")],
            "cE2": [("E2", "+")],
            "cK": [("K1", "+"), ("K2", "+")],
        },
        "FisLeaf": {
            "cA": [("A1", "+"), ("A2", "+")],
            "cD": [("D1", "+")],
            "cE1": [("E1", "+")],
            "cE2": [("E2", "+")],
            "cK1": [("K1", "+")],
            "cK2": [("K2", "+")],
        },
    }

    atom_rows: list[dict[str, str]] = []
    chr_gene_counts: dict[str, dict[str, int]] = {}
    for sp, ch_map in layouts.items():
        chr_gene_counts[sp] = {}
        for cid, chain in ch_map.items():
            chr_gene_counts[sp][cid] = _emit_chr(atom_rows, sp, cid, chain)
    _write_atoms(run_dir, atom_rows)

    rng = random.Random(101)
    telo = "TTTAGGG" * 22
    cen_mono = "".join(rng.choice("ACGT") for _ in range(170))
    cen_arr = cen_mono * 45  # ~7.65 kb
    h2h_scar = ("TTTAGGG" * 10) + "".join(rng.choice("ACGT") for _ in range(120)) + (revcomp("TTTAGGG") * 10)

    def _pad(target_len: int, inserts: list[tuple[int, str]]) -> str:
        # Build deterministic background DNA of exact length `target_len` with `telo` caps and placed inserts
        chunks: list[str] = [telo]
        cur = len(telo)
        for pos, payload in sorted(inserts, key=lambda x: x[0]):
            gap = max(100, pos - cur)
            chunks.append("".join(rng.choice("ACGT") for _ in range(gap)))
            cur += gap
            chunks.append(payload)
            cur += len(payload)
        rem = max(100, target_len - cur - len(telo))
        chunks.append("".join(rng.choice("ACGT") for _ in range(rem)))
        chunks.append(revcomp(telo))
        return "".join(chunks)

    # Note: with step_bp=10_000 and 60 genes/block:
    # 1-block chr (60 genes): spans ~10_000..600_800 bp (total len 800_000 bp)
    # 2-block chr (120 genes): junction between gene 60 (~600_800 bp) and gene 61 (~610_000 bp) (total len 1_400_000 bp)
    # 3-block chr (180 genes): junctions at ~605_000 bp (A1~D1) and ~1_205_000 bp (D1~A2) (total len 2_000_000 bp)
    for sp in genomes:
        _write_bed(beds_dir / f"{sp}.bed", chr_gene_counts[sp], step_bp=10_000)
        if sp == "UnscannedOut":
            continue  # Deliberately omit FASTA/evidence for Hard Rule #4 check!
        seqs: dict[str, str] = {}
        for cid, chain in layouts[sp].items():
            n_blks = len(chain)
            tot_bp = 200_000 + n_blks * 600_000
            if cid == "cEEJ":
                # Centromere well inside E1 (~150 kb, >450 kb from junction); H2H-ITS scar right at E1:t ~ E2:t (~605 kb)
                seqs[cid] = _pad(tot_bp, [(150_000, cen_arr), (605_000, h2h_scar)])
            elif cid == "cNCF":
                # ITS scar at A1~D1 (~605 kb) + active donor centromere inside middle block D1 (~900 kb)
                seqs[cid] = _pad(tot_bp, [(605_000, h2h_scar), (900_000, cen_arr)])
            elif cid == "cK":
                # Intact ancestral K1~K2 chromosome has its centromere right across the K1~K2 junction (~605 kb)
                seqs[cid] = _pad(tot_bp, [(605_000, cen_arr)])
            else:
                seqs[cid] = _pad(tot_bp, [(200_000, cen_arr)])
        _scan_and_write_evidence(
            ev_dir, sp, seqs, beds_dir / f"{sp}.bed", cen_monomer=cen_mono
        )

    out_html = tmp_path / "reports" / "evolution.html"
    anc_dir = tmp_path / "reports" / "ancestral"
    summary = render_evolution_report(
        run_dir,
        out_html,
        evidence_dir=ev_dir,
        skeleton="contiguous",
        min_block_columns=40,
        min_locus_columns=20,
        ancestral_out=anc_dir,
    )
    assert summary["sequence_evidence_input"] == "loaded"
    ses = summary["sequence_evidence_summary"]
    assert ses is not None
    assert ses["skipped_genomes"] == {"UnscannedOut": "missing_evidence"}
    assert ses["eej_head_to_head_its_supported"] >= 1
    assert ses["eej_telomere_ends_supported"] >= 1
    assert ses["ncf_donor_centromere_supported"] >= 1
    assert ses["ncf_its_supported"] >= 1
    assert ses["fissions_centric_supported"] >= 1
    assert ses["fissions_telomere_healed"] >= 1

    payload = json.loads((anc_dir / "karyotype_evolution.json").read_text(encoding="utf-8"))
    # Hard Rule #4: unscanned leaf keeps None / 'unknown' everywhere
    unscanned_node = payload["nodes"]["UnscannedOut"]
    assert unscanned_node["n_monocentric"] is None
    assert all(
        ch["telomere_left"] == "unknown"
        and ch["telomere_right"] == "unknown"
        and ch["centromere_status"] == "unknown"
        for ch in unscanned_node["chromosomes"]
    )

    by_child = {b["child"]: b for b in payload["branches"]}
    eej_ce = next(ce for ce in by_child["FusedEEJ"]["coupled_events"] if ce["kind"] == "eej")
    assert eej_ce["evidence"]["its_scar"] == "present"
    assert eej_ce["evidence"]["its_head_to_head"] is True
    assert eej_ce["evidence"]["telomere_ends_consumed"] == "present"
    assert eej_ce["evidence"]["mechanism_hint"] == "eej_head_to_head_its_supported"

    ncf_ce = next(ce for ce in by_child["NCFLeaf"]["coupled_events"] if ce["kind"] == "ncf")
    assert ncf_ce["detection_mode"] == "physical_flanking"
    assert ncf_ce["evidence"]["donor_centromere"] == "present"
    assert ncf_ce["evidence"]["its_scar"] == "present"
    assert ncf_ce["evidence"]["mechanism_hint"] == "ncf_cen_and_its_supported"

    # Also verify graph-level 1L+2G NCF cross-validation directly on a 2-block outer chromosome
    from pancake.ancestral.events import (
        _classify_directed_coupled_events,
        _cross_validate_contiguous_coupled_event,
        _load_contiguous_sequence_evidence,
    )
    from pancake.ancestral.nodes import BranchEvent

    # Extract actual block IDs for A1/A2/D1 on NCFLeaf or synthesize a 1L+2G graph NCF
    ncf_outer_id = ncf_ce["outer_blocks"][0]
    ncf_inner_id = ncf_ce["inner_blocks"][0]
    p_ori_graph = [[(ncf_outer_id, "+"), ("B_OUT2", "+")], [(ncf_inner_id, "+")]]
    g_evs = [
        BranchEvent("C2", "NCFLeaf", "fission", [ncf_outer_id, "B_OUT2"], f"broken directed join {ncf_outer_id}:t~B_OUT2:h"),
        BranchEvent("C2", "NCFLeaf", "fusion", [ncf_outer_id, ncf_inner_id], f"new directed join {ncf_outer_id}:t~{ncf_inner_id}:h"),
        BranchEvent("C2", "NCFLeaf", "fusion", ["B_OUT2", ncf_inner_id], f"new directed join {ncf_inner_id}:t~B_OUT2:h"),
    ]
    g_coupled, _ = _classify_directed_coupled_events(p_ori_graph, g_evs)
    assert len(g_coupled) == 1 and g_coupled[0]["detection_mode"] == "directed_graph"
    res_full = reconstruct_contiguous_karyotypes(
        run_dir,
        evidence_dir=ev_dir,
        config=KaryotypeConfig(min_block_columns=40, min_locus_columns=20),
    )
    seq_ev_loaded = _load_contiguous_sequence_evidence(
        ev_dir,
        [beds_dir],
        genomes,
        {
            (g, cv.chr_id): [
                {
                    "block_id": b.msu_id,
                    "start": b.start,
                    "end": b.end,
                    "n_columns": b.n_columns,
                    "orientation": b.orientation,
                }
                for b in cv.blocks
            ]
            for g in genomes
            for cv in res_full.nodes[g].chromosomes
        },
        {
            (g, cv.chr_id): [(b.msu_id, b.orientation) for b in cv.blocks]
            for g in genomes
            for cv in res_full.nodes[g].chromosomes
        },
    )
    g_ev_info = _cross_validate_contiguous_coupled_event(
        g_coupled[0], seq_ev_loaded, {"NCFLeaf"}, res_full.nodes
    )
    assert g_ev_info["donor_centromere"] == "present"
    assert g_ev_info["its_scar"] == "present"
    assert g_ev_info["mechanism_hint"] == "ncf_cen_and_its_supported"

    fis_ce = next(
        ce
        for ce in by_child["FisLeaf"]["coupled_events"]
        if ce["kind"] in ("fission", "fission_intra_block")
    )
    assert fis_ce["evidence"]["centromere_proximity"] == "present"
    assert fis_ce["evidence"]["telomere_healing"] == "present"
    assert fis_ce["evidence"]["mechanism_hint"] == "centric_fission_supported"

    assert (anc_dir / "sequence_evidence_audit.tsv").is_file()
    html_txt = out_html.read_text(encoding="utf-8")
    assert "H2H-ITS" in html_txt
    assert "DONOR-CEN" in html_txt
    assert "TEL-HEAL" in html_txt

    film_html = tmp_path / "reports" / "filmstrip.html"
    render_filmstrip(anc_dir / "karyotype_evolution.json", film_html)
    assert "Head-to-head ITS scar supported" in film_html.read_text(encoding="utf-8")


def test_opt_in_sequence_evidence_tiebreak_polarizes_d1_fission_eej_tie(
    tmp_path: Path,
) -> None:
    """Opt-in sequence_evidence_tiebreak resolves an open 1-vs-1 D1 fission|eej Sankoff tie using composite H2H-ITS + unfused telomere evidence."""
    panel_dir = tmp_path / "panel_d1"
    run_dir = panel_dir / "mg_run"
    beds_dir = panel_dir / "beds"
    ev_dir = panel_dir / "evidence"
    for d in (run_dir, beds_dir, ev_dir):
        d.mkdir(parents=True)

    # Inner = (F1 fused, U1 unfused), Out = basal positive-only outgroup (unfused):
    # At Inner, F1 (True) vs U1 (False) with Out (None) creates an exact 1-vs-1 D1 Sankoff tie!
    tree = "((F1:1,U1:1)Inner:1,Out:1)Root;"
    genomes = ["F1", "U1", "Out"]
    (run_dir / "run_manifest.json").write_text(
        json.dumps({
            "run_id": "d1_tiebreak",
            "genomes": genomes,
            "parameters": {"tree_newick": tree},
        }),
        encoding="utf-8",
    )

    rows: list[dict[str, str]] = []
    for sp in genomes:
        fused = sp == "F1"
        for idx, (aid1, aid2, cid, base_ord) in enumerate([
            ("x1", "x2", "c1", 1),
            ("y1", "y2", "c1" if fused else "c2", 61 if fused else 1),
        ]):
            ori = "+" if idx == 0 else ("-" if fused else "+")
            rows.append({
                "atom_id": aid1, "genome": sp, "chromosome": cid,
                "start_order": str(base_ord), "end_order": str(base_ord + 29),
                "n_columns": "30", "orientation": ori,
                "copy_slot_id": "single", "unit_status": "segment",
            })
            rows.append({
                "atom_id": aid2, "genome": sp, "chromosome": cid,
                "start_order": str(base_ord + 30), "end_order": str(base_ord + 59),
                "n_columns": "30", "orientation": ori,
                "copy_slot_id": "single", "unit_status": "segment",
            })
    _write_atoms(run_dir, rows)

    rng = random.Random(77)
    telo = "TTTAGGG" * 20
    h2h_scar = ("TTTAGGG" * 9) + "ACGT" * 20 + (revcomp("TTTAGGG") * 9)
    for sp in genomes:
        if sp == "F1":
            _write_bed(beds_dir / f"{sp}.bed", {"c1": 120}, step_bp=5_000)
            seq = (
                telo
                + "".join(rng.choice("ACGT") for _ in range(305_000))
                + h2h_scar
                + "".join(rng.choice("ACGT") for _ in range(320_000))
                + revcomp(telo)
            )
            _scan_and_write_evidence(ev_dir, sp, {"c1": seq}, beds_dir / f"{sp}.bed")
        else:
            _write_bed(beds_dir / f"{sp}.bed", {"c1": 60, "c2": 60}, step_bp=5_000)
            s1 = telo + "".join(rng.choice("ACGT") for _ in range(330_000)) + revcomp(telo)
            s2 = telo + "".join(rng.choice("ACGT") for _ in range(330_000)) + revcomp(telo)
            _scan_and_write_evidence(ev_dir, sp, {"c1": s1, "c2": s2}, beds_dir / f"{sp}.bed")

    # Default (sequence_evidence_tiebreak=False): no sequence-driven polarity resolution is applied
    res_default = reconstruct_contiguous_karyotypes(
        run_dir,
        evidence_dir=ev_dir,
        config=KaryotypeConfig(
            min_block_columns=40,
            min_locus_columns=20,
            sequence_evidence_tiebreak=False,
        ),
    )
    assert not any(
        r["kind"] == "derived_eej_scar_polarity"
        for r in res_default.meta["coupled_rct_resolutions"]
    )
    assert res_default.meta["sequence_evidence_summary"]["certified_derived_eej_joins"]

    # Opt-in (sequence_evidence_tiebreak=True): composite H2H-ITS + dual unfused telomeres certifies derived EEJ polarity at tied ancestors (Root, Inner)
    res_tb = reconstruct_contiguous_karyotypes(
        run_dir,
        evidence_dir=ev_dir,
        config=KaryotypeConfig(
            min_block_columns=40,
            min_locus_columns=20,
            sequence_evidence_tiebreak=True,
        ),
    )
    assert len(res_tb.nodes["Inner"].chromosomes) == 2
    br_f1 = next(b for b in res_tb.branches if b.parent == "Inner" and b.child == "F1")
    assert [ce["kind"] for ce in br_f1.coupled_events] == ["eej"]
    pol_nodes = {
        r["node"]
        for r in res_tb.meta["coupled_rct_resolutions"]
        if r["kind"] == "derived_eej_scar_polarity"
    }
    assert {"Root", "Inner"} <= pol_nodes
    bg_null = res_tb.meta["sequence_evidence_summary"]["background_null"]
    assert bg_null["status"] == "evaluated"
    assert bg_null["permutation_seed"] == 0
    assert any(row["certified"] for row in bg_null["per_join_calibration"])


def test_its_head_to_head_polarity_and_gap_enforcement() -> None:
    """only true (+ -> -) within 5 kb is head_to_head; tail-to-tail (- -> +) and >5 kb gaps stay False."""
    from pancake.ancestral.events import _build_its_features

    # True head-to-head (+ then -) for G-rich TTTAGGG within 500 bp
    h2h = _build_its_features([
        (1000, 1070, 10, "+", "fasta_scan", "TTTAGGG"),
        (1400, 1470, 10, "-", "fasta_scan", "TTTAGGG"),
    ])
    assert len(h2h) == 1 and h2h[0]["head_to_head"] is True

    # Tail-to-tail (- then +) for G-rich TTTAGGG must NOT be called head_to_head
    t2t = _build_its_features([
        (1000, 1070, 10, "-", "fasta_scan", "TTTAGGG"),
        (1400, 1470, 10, "+", "fasta_scan", "TTTAGGG"),
    ])
    assert all(not f["head_to_head"] for f in t2t)

    # Gap > 5 kb (e.g. 12 kb) must NOT collapse into head_to_head
    far = _build_its_features([
        (1000, 1070, 10, "+", "fasta_scan", "TTTAGGG"),
        (13500, 13570, 10, "-", "fasta_scan", "TTTAGGG"),
    ])
    assert all(not f["head_to_head"] for f in far)


def test_high_background_its_noise_blocks_eej_certification(tmp_path: Path) -> None:
    """high background H2H-ITS density (>2/Mb) fails FDR calibration and is NOT certified."""
    from pancake.ancestral.events import _load_contiguous_sequence_evidence

    ev_dir = tmp_path / "ev"
    beds_dir = tmp_path / "beds"
    ev_dir.mkdir()
    beds_dir.mkdir()

    # Fused genome F1: 10 Mb chr1 with junction at 5.0 Mb AND 40 scattered H2H-ITS pairs (4/Mb background!)
    _write_bed(beds_dir / "F1.bed", {"c1": 200}, step_bp=48_000)
    _write_bed(beds_dir / "U1.bed", {"c1": 100, "c2": 100}, step_bp=48_000)
    (ev_dir / "F1.assembly_qc.tsv").write_text(
        "genome\tchr\tlength\tn_genes\tn_n_gaps\tn_n_bases\ttelomere_left\ttelomere_right\tcoordinate_system\n"
        "F1\tc1\t10000000\t200\t0\t0\tpresent\tpresent\tbp\n",
        encoding="utf-8",
    )
    (ev_dir / "U1.assembly_qc.tsv").write_text(
        "genome\tchr\tlength\tn_genes\tn_n_gaps\tn_n_bases\ttelomere_left\ttelomere_right\tcoordinate_system\n"
        "U1\tc1\t5000000\t100\t0\t0\tpresent\tpresent\tbp\n"
        "U1\tc2\t5000000\t100\t0\t0\tpresent\tpresent\tbp\n",
        encoding="utf-8",
    )
    its_lines = ["\t".join(ITS_COLUMNS)]
    for k in range(40):
        pos = 200_000 + k * 240_000  # evenly scattered across 10 Mb (including near 4.8 Mb junction!)
        its_lines.append(
            f"its_{k}p\tF1\tc1\t{pos}\t{pos + 70}\tbp\tTTTAGGG\t+\t70\t10\t10\t1.000\tunknown\tpresent\tfasta_scan"
        )
        its_lines.append(
            f"its_{k}m\tF1\tc1\t{pos + 100}\t{pos + 170}\tbp\tTTTAGGG\t-\t70\t10\t10\t1.000\tunknown\tpresent\tfasta_scan"
        )
    (ev_dir / "F1.its_candidates.tsv").write_text("\n".join(its_lines) + "\n", encoding="utf-8")
    (ev_dir / "U1.its_candidates.tsv").write_text("\t".join(ITS_COLUMNS) + "\n", encoding="utf-8")

    leaf_runs = {
        ("F1", "c1"): [
            {"block_id": "B01", "start": 1, "end": 100, "n_columns": 100, "orientation": "+"},
            {"block_id": "B02", "start": 101, "end": 200, "n_columns": 100, "orientation": "-"},
        ],
        ("U1", "c1"): [{"block_id": "B01", "start": 1, "end": 100, "n_columns": 100, "orientation": "+"}],
        ("U1", "c2"): [{"block_id": "B02", "start": 1, "end": 100, "n_columns": 100, "orientation": "+"}],
    }
    leaf_orders = {
        ("F1", "c1"): [("B01", "+"), ("B02", "-")],
        ("U1", "c1"): [("B01", "+")],
        ("U1", "c2"): [("B02", "+")],
    }
    ev1 = _load_contiguous_sequence_evidence(
        ev_dir, [beds_dir], ["F1", "U1"], leaf_runs, leaf_orders, permutation_seed=42
    )
    ev2 = _load_contiguous_sequence_evidence(
        ev_dir, [beds_dir], ["F1", "U1"], leaf_runs, leaf_orders, permutation_seed=42
    )
    # Deterministic seeded background null & high noise blocks certification!
    assert ev1["background_null"] == ev2["background_null"]
    assert ev1["certified_derived_eej_joins"] == []
    assert ev1["background_null"]["per_join_calibration"]
    assert ev1["background_null"]["per_join_calibration"][0]["certified"] is False
    assert ev1["background_null"]["per_join_calibration"][0]["fdr"] > 0.05


def test_ancestral_centromere_status_missing_satellite_stays_unknown() -> None:
    """missing satellite array never emits 'acentric_fragment' (Hard Rule #4, holocentric safety)."""
    from pancake.ancestral.events import ancestral_centromere_status

    seq_ev = {
        "loaded": True,
        "conserved_cen_msus": {"B01"},
        "cen_informative_genomes": ["G1", "G2"],
        "block_cen_assessed_genomes": {"B02": {"G1", "G2"}},
    }
    status, cmsus, nloci = ancestral_centromere_status(
        ["B02"], seq_ev, telomere_left="unknown", telomere_right="unknown"
    )
    assert (status, cmsus, nloci) == ("unknown", [], 0)

