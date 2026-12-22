#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""CLI diagnostics levels and multigenome log-point coverage."""

from __future__ import annotations

import itertools
import logging

import pytest

from pancake.cli import build_parser, main
from pancake.diagnostics import setup_verbose_logging
from pancake.multigenome.memprobe import probe
from pancake.multigenome.model import Gene, Panel, make_block
from pancake.multigenome.pipeline import run_multigenome


@pytest.fixture
def restore_diagnostics():
    logger = logging.getLogger("pancake")
    handlers = logger.handlers[:]
    level = logger.level
    propagate = logger.propagate
    log_sink = probe._log_sink
    logger.handlers.clear()
    yield
    logger.handlers.clear()
    for handler in handlers:
        logger.addHandler(handler)
    logger.setLevel(level)
    logger.propagate = propagate
    probe._log_sink = log_sink


def test_verbose_flags_count_before_and_after_subcommands():
    parser = build_parser()

    assert parser.parse_args(["provenance", "run.json"]).verbose == 0
    assert parser.parse_args(["-v", "provenance", "run.json"]).verbose == 1
    assert parser.parse_args(["-vv", "provenance", "run.json"]).verbose == 2
    assert parser.parse_args(["provenance", "-vvv", "run.json"]).verbose == 3
    assert parser.parse_args(
        ["viz", "ks", "--ks", "ks.tsv", "--out", "ks.png", "-vv"]
    ).verbose == 2
    assert parser.parse_args(
        ["-vv", "provenance", "-v", "run.json"]
    ).verbose == 1


def test_main_forwards_verbosity(monkeypatch, tmp_path, capsys):
    calls = []
    monkeypatch.setattr("pancake.cli.setup_verbose_logging", calls.append)

    assert main(["-vvv", "provenance", str(tmp_path / "missing.json")]) == 2

    assert calls == [3]
    assert "cannot read" in capsys.readouterr().err


@pytest.mark.parametrize("verbosity", [1, 2, 3])
def test_multigenome_diagnostics_follow_verbosity(
    verbosity, restore_diagnostics, tmp_path, capsys
):
    setup_verbose_logging(verbosity)
    genomes = ("A", "B", "C")
    panel = Panel(
        Gene(genome, f"{genome}_{index}", "chr", index)
        for genome in genomes
        for index in range(1, 13)
    )
    pairs = list(itertools.combinations(genomes, 2))
    blocks = [
        make_block(
            panel,
            first,
            second,
            "chr",
            "chr",
            [
                (f"{first}_{index}", f"{second}_{index}")
                for index in range(1, 13)
            ],
        )
        for first, second in pairs
    ]

    run_multigenome(
        panel,
        blocks,
        pairs,
        min_block_anchors=4,
        min_block_density=0.0,
        max_rounds=1,
        cut_rule="backbone",
        min_segment_columns=4,
        outdir=tmp_path / "run",
    )

    stderr = capsys.readouterr().err
    assert "INFO" in stderr
    assert "multigenome input: strategy=all_pairs" in stderr
    assert "stage2 filter done:" in stderr
    assert "stage3 profiles done:" in stderr
    assert "stage4 atomize done:" in stderr
    assert "export done: files=" in stderr
    assert "order cuts finished:" not in stderr
    assert "\x1b[" not in stderr

    assert ("[rss]" in stderr) == (verbosity >= 2)
    assert ("column model:" in stderr) == (verbosity >= 2)
    assert ("stage2 filter detail:" in stderr) == (verbosity >= 2)
    assert ("backbone done:" in stderr) == (verbosity >= 2)
    assert ("filter pair A+B:" in stderr) == (verbosity >= 3)
    assert ("multigenome input detail:" in stderr) == (verbosity >= 3)
    assert ("export files:" in stderr) == (verbosity >= 3)
