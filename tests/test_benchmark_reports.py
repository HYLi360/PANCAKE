#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

from __future__ import annotations

import json
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
BENCHMARKS = ROOT / "benchmarks"


def _load(name: str) -> dict:
    return json.loads((BENCHMARKS / name).read_text(encoding="utf-8"))


def test_external_comparison_baselines_match_machine_reports():
    unified = _load("results/cross_benchmark_report.json")
    channels = _load("results/d3_channel_split.json")
    external = _load("results/external_comparators_report.json")
    frozen = {
        (row["benchmark"], row["variant"]): row for row in unified["scoreboard"]
    }
    parsimony = channels["five_parsimony_d3_benchmarks"]

    for comparison in external["comparison"]:
        benchmark = comparison["benchmark"]
        pan = frozen[(benchmark, "pancake_default")]
        for key in ("RI_100", "RI_100_singleton_debiased", "D2", "D3", "D4", "D5"):
            assert comparison["PANCAKE_default"][key] == pan[key], (benchmark, key)

        agora_rows = [
            row for (bench, variant), row in frozen.items()
            if bench == benchmark and variant.startswith("agora_")
        ]
        best_agora = max(agora_rows, key=lambda row: row["RI_100"])
        assert comparison["AGORA_best"]["RI_100"] == best_agora["RI_100"]
        assert comparison["AGORA_best"]["variant"] == best_agora["variant"]

        if benchmark in parsimony:
            expected = parsimony[benchmark]
            for channel in ("RI_100_independent_d3_only", "RI_100_strict_parsimony_free"):
                assert comparison["PANCAKE_default"][channel] == (
                    expected["pancake_frozen_default"]["channel_split"][channel]
                )
                assert comparison["AGORA_best"][channel] == (
                    expected["best_agora"]["channel_split"][channel]
                )


def test_overview_readme_delegates_results_to_machine_reports():
    text = (BENCHMARKS / "README.md").read_text(encoding="utf-8")
    for artifact in (
        "results/cross_benchmark_report.json",
        "results/d3_channel_split.json",
        "results/e2e_determinism_report.json",
        "results/external_comparators_report.json",
        "results/tree_perturbation_report.json",
        "results/scaling_report.json",
        "results/contiguous_sim_report.json",
    ):
        assert artifact in text

    assert "e2e_wall_s" in text
    assert "agora_live_rss_probes" in text
    assert "e2e_peak_rss_mib" in text
    assert not re.search(r"^\|[^\n]*\d+\.\d{2}[^\n]*\|$", text, re.MULTILINE)
