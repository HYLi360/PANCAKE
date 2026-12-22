#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Tests for global thread/CPU configuration and CLI ``-t/--threads``."""

from __future__ import annotations

import pytest

from pancake.cli import build_parser, main
from pancake.runtime import (
    DEFAULT_MAX_THREADS,
    ENV_THREADS,
    available_cpus,
    default_threads,
    get_threads,
    resolve_threads,
    set_threads,
    use_threads,
)


def test_default_threads_is_bounded_by_available_cpus(monkeypatch):
    monkeypatch.delenv(ENV_THREADS, raising=False)
    set_threads(None)
    cpus = available_cpus()
    assert cpus >= 1
    assert default_threads() == min(DEFAULT_MAX_THREADS, cpus)
    assert get_threads() == default_threads()


def test_thread_resolution_precedence(monkeypatch):
    monkeypatch.setenv(ENV_THREADS, "3")
    set_threads(None)
    assert get_threads() == 3
    assert resolve_threads(5) == 5
    assert resolve_threads(0) == available_cpus()

    with use_threads(2) as active:
        assert active == 2
        assert get_threads() == 2
        assert resolve_threads(7) == 7

    # Restored after context manager exit.
    assert get_threads() == 3


def test_use_threads_restores_on_exception(monkeypatch):
    monkeypatch.delenv(ENV_THREADS, raising=False)
    set_threads(None)
    baseline = get_threads()
    with pytest.raises(RuntimeError):
        with use_threads(1):
            assert get_threads() == 1
            raise RuntimeError("boom")
    assert get_threads() == baseline


def test_invalid_thread_values_raise_value_error(monkeypatch):
    with pytest.raises(ValueError):
        resolve_threads(-1)
    with pytest.raises(ValueError):
        resolve_threads(True)  # type: ignore[arg-type]

    set_threads(None)
    monkeypatch.setenv(ENV_THREADS, "not_a_number")
    with pytest.raises(ValueError):
        get_threads()

    monkeypatch.setenv(ENV_THREADS, "-2")
    with pytest.raises(ValueError):
        get_threads()


def test_cli_threads_accepted_before_and_after_subcommand():
    parser = build_parser()

    args_default = parser.parse_args(
        ["ks", "--cds", "a.fa", "--coll", "x.coll", "--out", "ks.tsv"]
    )
    assert args_default.threads is None

    args_before = parser.parse_args(
        ["-t", "6", "ks", "--cds", "a.fa", "--coll", "x.coll", "--out", "ks.tsv"]
    )
    assert args_before.threads == 6

    args_after = parser.parse_args(
        ["ks", "--threads", "4", "--cds", "a.fa", "--coll", "x.coll", "--out", "ks.tsv"]
    )
    assert args_after.threads == 4

    args_override = parser.parse_args(
        [
            "-t",
            "6",
            "ks",
            "-t",
            "2",
            "--cds",
            "a.fa",
            "--coll",
            "x.coll",
            "--out",
            "ks.tsv",
        ]
    )
    assert args_override.threads == 2

    # Nested subcommands (e.g. viz ks) also accept -t/--threads.
    args_nested = parser.parse_args(
        ["viz", "ks", "--ks", "ks.tsv", "--out", "ks.png", "-t", "3"]
    )
    assert args_nested.threads == 3


def test_cli_main_applies_and_restores_threads(tmp_path):
    cds = tmp_path / "cds.fa"
    cds.write_text(f">g1\n{'GCT' * 40}\n>g2\n{'GCT' * 39}GCC\n")
    coll = tmp_path / "x.coll"
    coll.write_text("# Alignment 1: score=9 pvalue=0.0 N=1 chr1&chr2 plus\ng1\t1\tg2\t1\t1\n")
    out = tmp_path / "ks.tsv"

    before = get_threads()
    rc = main(
        [
            "-t",
            "2",
            "ks",
            "--cds",
            str(cds),
            "--coll",
            str(coll),
            "--out",
            str(out),
        ]
    )
    assert rc == 0
    assert out.is_file()
    assert get_threads() == before

    with pytest.raises(SystemExit, match="--threads"):
        main(
            [
                "-t",
                "-1",
                "ks",
                "--cds",
                str(cds),
                "--coll",
                str(coll),
                "--out",
                str(out),
            ]
        )
