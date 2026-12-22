#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Ks histogram rendering: peak detection, summary and the viz CLI."""

import math

import numpy as np
import pandas as pd
import pytest

from pancake.cli import main
from pancake.viz.kshist import detect_peaks, plot_ks_histogram, read_ks_values


def _write_ks(path, values, column: str = "ks_NG86") -> None:
    frame = pd.DataFrame(
        {
            "id1": [f"g{i}" for i in range(len(values))],
            "id2": [f"h{i}" for i in range(len(values))],
            column: values,
        }
    )
    frame.to_csv(path, sep="\t", index=False)


def test_read_ks_values_filters_non_finite(tmp_path):
    path = tmp_path / "ks.tsv"
    _write_ks(path, [0.1, 0.2, math.nan, 0.3])
    values = read_ks_values(path)
    assert values.size == 3
    with pytest.raises(ValueError, match="missing Ks column"):
        read_ks_values(path, "ks_YN00")


def test_detect_peaks_finds_two_modes():
    rng = np.random.default_rng(3)
    values = np.concatenate(
        [
            np.log10(rng.normal(0.3, 0.03, 2000)),
            np.log10(rng.normal(1.0, 0.03, 1000)),
        ]
    )
    edges = np.linspace(values.min(), values.max(), 101)
    peaks = detect_peaks(values, edges, max_peaks=2)
    centres = sorted(centre for centre, _ in peaks)
    assert len(peaks) == 2
    assert centres[0] == pytest.approx(math.log10(0.3), abs=0.05)
    assert centres[1] == pytest.approx(math.log10(1.0), abs=0.05)


def test_plot_writes_png_and_summary(tmp_path):
    rng = np.random.default_rng(4)
    first = tmp_path / "first.tsv"
    second = tmp_path / "second.tsv"
    _write_ks(first, rng.normal(0.5, 0.1, 1000))
    _write_ks(second, rng.normal(1.2, 0.1, 800))
    out = plot_ks_histogram(
        [("Vitis", first), ("Buxus", second)],
        tmp_path / "ks.png",
        bins=60,
        summary=tmp_path / "ks.summary.tsv",
        peaks=1,
    )
    assert out.is_file() and out.stat().st_size > 1000
    summary = pd.read_csv(tmp_path / "ks.summary.tsv", sep="\t")
    assert list(summary["label"]) == ["Vitis", "Buxus"]
    assert summary["n_used"].tolist() == [1000, 800]
    assert summary.loc[0, "peak_ks"] == pytest.approx(0.5, abs=0.15)
    assert summary.loc[1, "peak_ks"] == pytest.approx(1.2, abs=0.2)


def test_plot_rejects_an_empty_window(tmp_path):
    path = tmp_path / "ks.tsv"
    _write_ks(path, [0.2, 0.3])
    with pytest.raises(RuntimeError, match="no finite Ks"):
        plot_ks_histogram([("A", path)], tmp_path / "ks.png", min_ks=5.0)


def test_linear_scale_and_zero_peaks(tmp_path):
    path = tmp_path / "ks.tsv"
    _write_ks(path, [0.2, 0.3, 0.35, 0.4])
    out = plot_ks_histogram(
        [("A", path)],
        tmp_path / "ks.png",
        log_scale=False,
        peaks=0,
        summary=tmp_path / "summary.tsv",
    )
    assert out.is_file()
    summary = pd.read_csv(tmp_path / "summary.tsv", sep="\t")
    assert summary.loc[0, "peak_rank"] == 0


def test_viz_ks_cli(tmp_path):
    path = tmp_path / "ks.tsv"
    _write_ks(path, [0.2, 0.3, 0.35, 0.4, 0.8, 0.85, 0.9])
    assert main(
        [
            "viz", "ks",
            "--ks", f"A={path}",
            "--out", str(tmp_path / "ks.png"),
            "--summary", str(tmp_path / "summary.tsv"),
            "--bins", "20",
            "--min-ks", "0.01",
        ]
    ) == 0
    assert (tmp_path / "ks.png").stat().st_size > 1000
    assert (tmp_path / "summary.tsv").is_file()

    with pytest.raises(SystemExit, match="LABEL=PATH"):
        main(
            [
                "viz", "ks",
                "--ks", str(path),
                "--out", str(tmp_path / "bad.png"),
            ]
        )
