#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""CLI regression for the ``kar-bridge`` subcommand.

The subcommand must reproduce the Python-API path end to end, including the
skeleton route and its option surface.
"""

from __future__ import annotations

import json
from pathlib import Path

from pancake.cli import build_parser, main
from tests.ancestral.test_skeleton_bridge import _make_gate_run, _make_tie_run


def test_kar_bridge_parser_defaults_match_the_api() -> None:
    parser = build_parser()
    args = parser.parse_args(["kar-bridge", "--run-dir", "r", "--out", "o"])
    assert args.func.__name__ == "_cmd_kar_bridge"
    assert args.skeleton == "contiguous"
    assert args.skeleton_view == "root"
    assert args.min_block_columns == 120
    assert args.min_locus_columns is None
    assert args.include_intermediates is True
    assert args.satellite_interleaving_filter is True
    assert args.outgroup is None
    assert args.no_outgroup is False
    assert args.refine_nodes is None
    assert args.evidence_permutation_seed == 0

    flipped = parser.parse_args(
        [
            "kar-bridge",
            "--run-dir",
            "r",
            "--out",
            "o",
            "--tree",
            "t.nwk",
            "--min-block-columns",
            "60",
            "--min-locus-columns",
            "20",
            "--no-include-intermediates",
            "--no-satellite-interleaving-filter",
            "--draft-genomes",
            "DraftA",
            "--outgroup",
            "OutA",
            "--refine-nodes",
            "N1",
            "--evidence-permutation-seed",
            "42",
        ]
    )
    assert flipped.tree == "t.nwk"
    assert flipped.min_block_columns == 60
    assert flipped.min_locus_columns == 20
    assert flipped.include_intermediates is False
    assert flipped.satellite_interleaving_filter is False
    assert flipped.scaffold_genomes == ["DraftA"]
    assert flipped.outgroup == ["OutA"]
    assert flipped.refine_nodes == ["N1"]
    assert flipped.evidence_permutation_seed == 42

    # Backward-compatible aliases (--tree-newick, --min-msu-columns, --min-locus-msu-columns, --no-intermediates)
    compat = parser.parse_args(
        [
            "kar-bridge",
            "--run-dir",
            "r",
            "--out",
            "o",
            "--tree-newick",
            "legacy.nwk",
            "--min-msu-columns",
            "80",
            "--min-locus-msu-columns",
            "25",
            "--no-intermediates",
        ]
    )
    assert compat.tree == "legacy.nwk"
    assert compat.min_block_columns == 80
    assert compat.min_locus_columns == 25
    assert compat.include_intermediates is False


def test_kar_bridge_cli_writes_msu_and_skeleton_outputs(tmp_path: Path) -> None:
    run_dir = _make_gate_run(tmp_path)
    out = tmp_path / "anc"
    rc = main(
        [
            "kar-bridge",
            "--run-dir",
            str(run_dir),
            "--out",
            str(out),
            "--skeleton",
            "hierarchical",
        ]
    )
    assert rc == 0
    assert (out / "karyotype_evolution.json").is_file()
    assert (out / "msu_map.tsv").is_file()
    assert (out / "skeleton_km.tsv").is_file()
    blob = json.loads((out / "karyotype_evolution.json").read_text(encoding="utf-8"))
    skeleton = blob["meta"]["skeleton"]
    assert skeleton["view_node_id"] == "Root"
    assert skeleton["unassessed_leaves"] == []

    # Default (MSU-only) invocation writes no skeleton payload.
    out_msu = tmp_path / "anc_msu"
    assert main(["kar-bridge", "--run-dir", str(run_dir), "--out", str(out_msu)]) == 0
    blob_msu = json.loads(
        (out_msu / "karyotype_evolution.json").read_text(encoding="utf-8")
    )
    assert blob_msu["meta"]["skeleton"] is None


def test_kar_bridge_cli_unknown_skeleton_view_fails(tmp_path: Path) -> None:
    run_dir = _make_tie_run(tmp_path)
    try:
        main(
            [
                "kar-bridge",
                "--run-dir",
                str(run_dir),
                "--out",
                str(tmp_path / "out"),
                "--skeleton",
                "hierarchical",
                "--skeleton-view",
                "NoSuchClade",
            ]
        )
    except ValueError as exc:
        assert "available views" in str(exc)
    else:  # pragma: no cover
        raise AssertionError("unknown skeleton_view must fail")
