#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Tests for per-genome structural assembly QC and noisy pseudo-chromosome downweighting."""

from __future__ import annotations

import csv
import json
import random
from pathlib import Path

from pancake.ancestral import KaryotypeConfig, reconstruct_contiguous_karyotypes
from pancake.multigenome import (
    assess_genome_assembly_qc,
    sequences_from_atoms,
)


def _clean_panel_sequences(n_chroms: int = 4, blocks_per_chr: int = 8) -> dict[str, dict[str, list[str]]]:
    """Build 5 clean chromosome-level genomes with identical block order."""
    base: dict[str, list[str]] = {}
    for c in range(1, n_chroms + 1):
        base[f"chr{c:02d}"] = [f"F{c:02d}_{i:02d}" for i in range(1, blocks_per_chr + 1)]
    return {
        f"Clean{g}": {chrom: list(seq) for chrom, seq in base.items()}
        for g in range(1, 6)
    }


def test_assembly_qc_flags_misassembled_pseudo_chromosomes_without_false_positives() -> None:
    """A normal-chromosome-count mis-scaffolded draft is flagged; scaffolds/outgroups/polyploids/clades are not."""
    seqs = _clean_panel_sequences(n_chroms=4, blocks_per_chr=10)

    # Misassembled draft pseudo-chromosome genome: STILL 4 chromosomes (bypasses L95),
    # but round-robin interleaves blocks across all 4 chromosomes!
    all_blocks = [
        f"F{c:02d}_{i:02d}" for c in range(1, 5) for i in range(1, 11)
    ]
    seqs["NoisyDraft"] = {
        f"chr{c:02d}": [all_blocks[k] for k in range(len(all_blocks)) if (k + c) % 4 == 0]
        for c in range(1, 5)
    }

    # Fragmented clean scaffold assembly: 20 scaffolds of 2 blocks each (high scatter, 0% private breakpoints)
    scaf_chrs: dict[str, list[str]] = {}
    idx = 0
    for c in range(1, 5):
        for start in range(1, 11, 2):
            idx += 1
            scaf_chrs[f"scaf_{idx:02d}"] = [f"F{c:02d}_{start:02d}", f"F{c:02d}_{start + 1:02d}"]
    seqs["CleanScaffold"] = scaf_chrs

    # Divergent basal outgroup & polyploid with independent rearrangements (must NOT be flagged)
    for gname, seed in (("BasalOut", 11), ("Polyploid", 29)):
        perm = list(all_blocks)
        random.Random(seed).shuffle(perm)
        seqs[gname] = {
            f"chr{c:02d}": perm[(c - 1) * 10 : c * 10]
            for c in range(1, 5)
        }

    # Two sister genomes sharing an identical clade translocation (high scatter vs others, low private BP)
    clade_chrs = {
        "chr01": [f"F01_{i:02d}" for i in range(1, 6)] + [f"F02_{i:02d}" for i in range(6, 11)],
        "chr02": [f"F02_{i:02d}" for i in range(1, 6)] + [f"F01_{i:02d}" for i in range(6, 11)],
        "chr03": [f"F03_{i:02d}" for i in range(1, 6)] + [f"F04_{i:02d}" for i in range(6, 11)],
        "chr04": [f"F04_{i:02d}" for i in range(1, 6)] + [f"F03_{i:02d}" for i in range(6, 11)],
    }
    seqs["Sister1"] = {k: list(v) for k, v in clade_chrs.items()}
    seqs["Sister2"] = {k: list(v) for k, v in clade_chrs.items()}

    qc = assess_genome_assembly_qc(
        seqs,
        exclude_genomes=["BasalOut"],
        polyploid_genomes=["Polyploid"],
    )

    assert qc["status"] == "warn"
    assert qc["flagged_noisy_genomes"] == ["NoisyDraft"]
    assert len(qc["warnings"]) == 1
    assert qc["warnings"][0]["genome"] == "NoisyDraft"
    assert "NoisyDraft" in qc["warnings"][0]["message"]

    pg = qc["per_genome"]
    assert pg["NoisyDraft"]["assembly_qc_status"] == "noisy_pseudo_chromosome"
    assert pg["NoisyDraft"]["private_breakpoint_rate"] >= 0.80
    assert pg["NoisyDraft"]["conserved_scatter_rate"] >= 0.50

    assert pg["CleanScaffold"]["assembly_qc_status"] == "ok"
    assert pg["CleanScaffold"]["private_breakpoint_rate"] == 0.0
    assert pg["BasalOut"]["assembly_qc_status"] == "basal_outgroup"
    assert pg["Polyploid"]["assembly_qc_status"] == "polyploid"
    assert pg["Sister1"]["assembly_qc_status"] == "ok"
    assert pg["Sister2"]["assembly_qc_status"] == "ok"
    for g in ("Clean1", "Clean2", "Clean3", "Clean4", "Clean5"):
        assert pg[g]["assembly_qc_status"] == "ok"


def test_assembly_qc_unknown_status_and_literal_labels() -> None:
    """Insufficient peers yield explicit 'unknown' status; literal text labels like '01'/'1'/'NA' stay distinct."""
    atoms = [
        {"genome": "G1", "chromosome": "01", "start_order": 1, "end_order": 10, "atom_id": "A1"},
        {"genome": "G1", "chromosome": "1", "start_order": 1, "end_order": 10, "atom_id": "A2"},
        {"genome": "G1", "chromosome": "NA", "start_order": 1, "end_order": 10, "atom_id": "A3"},
        {"genome": "G2", "chromosome": "01", "start_order": 1, "end_order": 10, "atom_id": "A1"},
        {"genome": "G2", "chromosome": "1", "start_order": 1, "end_order": 10, "atom_id": "A2"},
    ]
    seqs = sequences_from_atoms(atoms)
    assert set(seqs["G1"]) == {"01", "1", "NA"}

    qc = assess_genome_assembly_qc(seqs)
    assert qc["status"] == "unknown"
    assert qc["flagged_noisy_genomes"] == []
    assert qc["per_genome"]["G1"]["assembly_qc_status"] == "unknown"


def test_contiguous_opt_in_downweight_noisy_genomes_prevents_shattering(tmp_path: Path) -> None:
    """Opt-in downweight_noisy_genomes excludes flagged pseudo-chromosome draft from ref_genomes."""
    run_dir = tmp_path / "mg_noisy"
    (run_dir / "adjacency_plain").mkdir(parents=True)
    tree = "(((G1:1,G2:1)C1:1,(G3:1,(G4:1,Noisy:1)C4N:1)C2:1)Crown:1,Out:1)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "test_noisy", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )

    fields = ["atom_id", "genome", "chromosome", "start_order", "end_order", "n_columns", "orientation", "unit_status"]
    rows = []

    def add(aid: str, g: str, c: str, pos_idx: int, nc: int = 30) -> None:
        s = pos_idx * 40 + 1
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": s, "end_order": s + nc - 1, "n_columns": nc,
            "orientation": "+", "unit_status": "segment",
        })

    # 4 clean chromosomes x 8 atoms = 32 atoms (28 adjacencies per genome)
    for g in ("G1", "G2", "G3", "G4", "Out"):
        for c in range(1, 5):
            for i in range(1, 9):
                add(f"A{c}_{i}", g, f"chr{c}", i - 1)

    # Noisy has STILL 4 pseudo-chromosomes (bypasses L95!) but scrambles every atom across chromosomes
    all_aids = [f"A{c}_{i}" for c in range(1, 5) for i in range(1, 9)]
    chr_pos = {c: 0 for c in range(1, 5)}
    for k, aid in enumerate(all_aids):
        target_c = ((k * 3 + (k // 4)) % 4) + 1
        add(aid, "Noisy", f"chr{target_c}", chr_pos[target_c])
        chr_pos[target_c] += 1

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    # Default (downweight_noisy_genomes=False): warns in meta, keeps Noisy in ref_genomes
    res_default = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(
            min_block_columns=60,
            min_locus_columns=20,
            clsb_merge=False,
            downweight_noisy_genomes=False,
        ),
    )
    assert res_default.meta["assembly_qc_warnings"]
    assert res_default.meta["assembly_qc_warnings"][0]["genome"] == "Noisy"
    assert "Noisy" in res_default.meta["ref_genomes"]
    assert res_default.meta["ref_genome_selection"]["noisy_downweighted_genomes"] == []

    # Opt-in (downweight_noisy_genomes=True): excludes Noisy from ref_genomes -> 4 intact blocks!
    res_dw = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(
            min_block_columns=60,
            min_locus_columns=20,
            clsb_merge=False,
            downweight_noisy_genomes=True,
        ),
    )
    assert "Noisy" not in res_dw.meta["ref_genomes"]
    assert res_dw.meta["ref_genome_selection"]["noisy_downweighted_genomes"] == ["Noisy"]
    assert len(res_dw.msus) == 4
    assert len(res_dw.nodes["Crown"].chromosomes) == 4
    assert len(res_dw.msus) < len(res_default.msus)
