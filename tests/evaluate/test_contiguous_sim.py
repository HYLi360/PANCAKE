#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Closed-loop simulation truth evaluation tests for the ``contiguous`` mainline."""

from __future__ import annotations

from pathlib import Path
import shutil

import pytest

from pancake.evaluate import (
    CANONICAL_EVENT_TYPES,
    evaluate_contiguous_scenario,
    evaluate_symmetric_tie_honesty,
    run_contiguous_observable_pipeline,
)
from pancake.sim.engine import EvolutionConfig
from pancake.sim.observation import ObservationConfig
from pancake.sim.run import run_scenario
from pancake.sim.sequence import SequenceConfig


_FAST_SEQ = SequenceConfig(
    gene_len_mean=180,
    gene_len_sd=20,
    gene_len_min=120,
    spacer_mean=50,
    spacer_sd=10,
    telomere_repeats=10,
    its_repeats=6,
    cen_repeats=10,
)


def test_truth_channel_isolation_observable_pipeline_succeeds_without_truth_dir(tmp_path: Path):
    """Hard Rule #1: removing truth/ entirely must not affect observable reconstruction."""
    scen = tmp_path / "scen"
    cfg = EvolutionConfig(
        num_species=4,
        num_ancestor_chromosomes=3,
        min_genes_per_chr=60,
        max_genes_per_chr=70,
        inversion_prob=0.3,
        rct_prob=0.25,
        ncf_prob=0.2,
        eej_prob=0.25,
        fission_prob=0.0,
        wgd_probability=0.0,
        outgroup=True,
        outgroup_event_rounds=1,
    )
    run_scenario(cfg, _FAST_SEQ, seed=17, out_dir=scen, sun_compat=False)
    # Delete truth/ completely before invoking the observable pipeline!
    shutil.rmtree(scen / "truth")
    assert not (scen / "truth").exists()

    art = run_contiguous_observable_pipeline(
        scen,
        tmp_path / "work",
        min_block_anchors=5,
        min_block_columns=15,
        min_segment_columns=5,
    )
    assert len(art.result.msus) >= 2
    # Verify gene IDs handed to multigenome were opaque (no raw family names leaked).
    bed_text = (art.beds_dir / "Sp1.bed").read_text(encoding="utf-8")
    assert "Sp1_g000001" in bed_text
    assert "\tA1\t" not in bed_text


def test_symmetric_tie_honesty_hard_rule_7(tmp_path: Path):
    """Hard Rule #7: unidentifiable mirror-polarity ties MUST remain ambiguous
    with zero forced guesses; adding a basal outgroup cleanly polarizes both."""
    rep = evaluate_symmetric_tie_honesty(tmp_path, seed=101, genes_per_chr=40)
    assert rep.n_unidentifiable_ties_tested == 2
    assert rep.n_forced_guesses == 0, f"forced guesses on unidentifiable ties: {rep.unrooted_branch_events}"
    assert rep.n_honestly_ambiguous == 2, f"expected 2 ambiguous ties, got {rep.unrooted_ambiguous_records}"
    assert rep.tie_honesty_rate == 1.0
    assert rep.polarized_with_outgroup_resolved is True, (
        f"outgroup failed to polarize mirror ties: {rep.polarized_with_outgroup_events}"
    )


@pytest.mark.parametrize("seed", [11, 103])
def test_closed_loop_baseline_rearrangements_dev_and_held_out(tmp_path: Path, seed: int):
    """Closed-loop per-node CAR ARI and branch event P/R on dev & held-out seeds."""
    scen = tmp_path / f"base_s{seed}"
    cfg = EvolutionConfig(
        num_species=4,
        num_ancestor_chromosomes=4,
        min_genes_per_chr=75,
        max_genes_per_chr=95,
        inversion_prob=0.5,
        rct_prob=0.35,
        ncf_prob=0.25,
        eej_prob=0.35,
        fission_prob=0.20,
        wgd_probability=0.0,
        outgroup=True,
        outgroup_event_rounds=2,
    )
    run_scenario(cfg, _FAST_SEQ, seed=seed, out_dir=scen, sun_compat=False)
    rep = evaluate_contiguous_scenario(
        scen,
        tmp_path / f"work_s{seed}",
        scenario_name="baseline",
        seed=seed,
        min_block_anchors=5,
        min_block_columns=15,
        min_segment_columns=5,
    )
    assert rep.node_scores, "expected internal ancestral nodes to be scored"
    assert set(rep.event_scores) == set(CANONICAL_EVENT_TYPES)
    root_score = next(ns for ns in rep.node_scores if ns.node_id == "Root")
    assert root_score.car_ari is not None and root_score.car_ari >= 0.85
    assert rep.mean_node_ari is not None and rep.mean_node_ari >= 0.65
    assert rep.mean_node_v_measure is not None and rep.mean_node_v_measure >= 0.80
    assert rep.mean_node_coverage is not None and rep.mean_node_coverage >= 0.85
    assert all((ns.car_purity or 0.0) >= 0.85 for ns in rep.node_scores)
    assert rep.n_adjacency_conflicts == 0
    if rep.median_breakpoint_error_genes is not None:
        assert rep.median_breakpoint_error_genes <= 25.0


def test_closed_loop_wgd_and_draft_dropout(tmp_path: Path):
    """Closed-loop evaluation under lineage WGD and under draft fragmentation + 10% gene loss."""
    # 1. WGD scenario (Sp1 undergoes lineage WGD)
    scen_wgd = tmp_path / "wgd_scen"
    wgd_cfg = EvolutionConfig(
        num_species=4,
        num_ancestor_chromosomes=4,
        min_genes_per_chr=70,
        max_genes_per_chr=85,
        inversion_prob=0.30,
        rct_prob=0.25,
        ncf_prob=0.15,
        eej_prob=0.25,
        fission_prob=0.10,
        wgd_probability=0.0,
        force_wgd_nodes=["Sp1"],
        enable_pre_wgd_nodes=False,
        outgroup=True,
        outgroup_event_rounds=1,
    )
    run_scenario(wgd_cfg, _FAST_SEQ, seed=29, out_dir=scen_wgd, sun_compat=False)
    rep_wgd = evaluate_contiguous_scenario(
        scen_wgd,
        tmp_path / "wgd_work",
        scenario_name="wgd",
        seed=29,
        min_block_anchors=5,
        min_block_columns=15,
        min_segment_columns=5,
    )
    assert rep_wgd.mean_node_ari is not None and rep_wgd.mean_node_ari >= 0.85
    assert rep_wgd.event_scores["WGD"].n_truth == 1
    assert rep_wgd.event_scores["WGD"].n_matched == 1
    assert rep_wgd.event_scores["WGD"].precision == 1.0
    assert rep_wgd.event_scores["WGD"].recall == 1.0

    # 2. Draft fragmentation + 10% gene loss + 2% divergence (fuzzy homology)
    scen_draft = tmp_path / "draft_scen"
    draft_cfg = EvolutionConfig(
        num_species=4,
        num_ancestor_chromosomes=4,
        min_genes_per_chr=80,
        max_genes_per_chr=95,
        inversion_prob=0.35,
        rct_prob=0.25,
        ncf_prob=0.15,
        eej_prob=0.25,
        fission_prob=0.10,
        wgd_probability=0.0,
        outgroup=True,
        outgroup_event_rounds=1,
    )
    obs_cfg = ObservationConfig(
        divergence_rate=0.02,
        gene_missing_rate=0.10,
        fragment_breaks_per_mbp=8.0,
    )
    run_scenario(draft_cfg, _FAST_SEQ, seed=47, out_dir=scen_draft, obs_cfg=obs_cfg, sun_compat=False)
    rep_draft = evaluate_contiguous_scenario(
        scen_draft,
        tmp_path / "draft_work",
        scenario_name="draft_dropout",
        seed=47,
        min_block_anchors=5,
        min_block_columns=15,
        min_segment_columns=5,
        fuzzy_blast=True,
    )
    assert rep_draft.mean_node_ari is not None and rep_draft.mean_node_ari >= 0.75
    assert rep_draft.mean_node_coverage is not None and rep_draft.mean_node_coverage >= 0.70
