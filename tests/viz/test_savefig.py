#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Tests for memory-bounded raster figure export."""

from __future__ import annotations

import math
import struct
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from pancake.viz._savefig import (  # noqa: E402
    DEFAULT_MAX_RASTER_DIM,
    DEFAULT_MAX_RASTER_PIXELS,
    effective_savefig_dpi,
    safe_savefig,
)
from pancake.viz.karyotype_tree import plot_karyotype_tree  # noqa: E402


def _png_dimensions(path: Path) -> tuple[int, int]:
    header = path.read_bytes()[:24]
    assert header[:8] == b"\x89PNG\r\n\x1a\n"
    return struct.unpack(">II", header[16:24])


def test_effective_savefig_dpi_leaves_vector_and_normal_rasters_untouched():
    assert effective_savefig_dpi(500.0, 500.0, "huge.svg", 220) == 220.0
    assert effective_savefig_dpi(500.0, 500.0, "huge.pdf", 220) == 220.0
    assert effective_savefig_dpi(20.0, 20.0, "normal.png", 220) == 220.0


def test_effective_savefig_dpi_clamps_huge_and_wide_rasters():
    eff = effective_savefig_dpi(489.0, 532.0, "mammal.png", 220)
    assert eff < 220.0
    assert math.ceil(489.0 * eff) <= DEFAULT_MAX_RASTER_DIM
    assert math.ceil(532.0 * eff) <= DEFAULT_MAX_RASTER_DIM
    assert (
        math.ceil(489.0 * eff) * math.ceil(532.0 * eff)
        <= DEFAULT_MAX_RASTER_PIXELS
    )

    wide = effective_savefig_dpi(1000.0, 2.0, "strip.png", 220)
    assert math.ceil(1000.0 * wide) <= DEFAULT_MAX_RASTER_DIM
    assert math.ceil(2.0 * wide) <= DEFAULT_MAX_RASTER_DIM


def test_safe_savefig_bounds_actual_png_pixels_on_huge_canvas(tmp_path: Path):
    fig = plt.figure(figsize=(500.0, 500.0))
    try:
        svg_path = safe_savefig(fig, tmp_path / "huge.svg", dpi=220)
        png_path = safe_savefig(
            fig,
            tmp_path / "huge.png",
            dpi=220,
            max_raster_pixels=1_000_000,
            max_raster_dim=1200,
        )
    finally:
        plt.close(fig)

    assert svg_path.is_file()
    assert 'width="36000pt"' in svg_path.read_text(encoding="utf-8")[:1000]
    w, h = _png_dimensions(png_path)
    assert 0 < w <= 1200 and 0 < h <= 1200
    assert w * h <= 1_000_000


def test_plot_karyotype_tree_single_build_multi_output_respects_pixel_budget(
    tmp_path: Path,
):
    payload = {
        "dataset": "smoke",
        "tree_newick": "(A:1,B:1)Root:0;",
        "color_frame_label": "Root",
        "key_colors": {"Root:1": "#e6194b"},
        "nodes": {
            "Root": {
                "kind": "root",
                "label": "Root",
                "n_chromosomes": 1,
                "chromosomes": [
                    {
                        "total_span": 100,
                        "blocks": [
                            {"start": 1, "end": 100, "color_key": "Root:1"}
                        ],
                    }
                ],
            },
            "A": {
                "kind": "leaf",
                "label": "A",
                "n_chromosomes": 1,
                "chromosomes": [
                    {
                        "total_span": 100,
                        "blocks": [
                            {"start": 1, "end": 100, "color_key": "Root:1"}
                        ],
                    }
                ],
            },
            "B": {
                "kind": "leaf",
                "label": "B",
                "n_chromosomes": 1,
                "chromosomes": [
                    {
                        "total_span": 100,
                        "blocks": [
                            {"start": 1, "end": 100, "color_key": "Root:1"}
                        ],
                    }
                ],
            },
        },
        "branches": [],
    }
    svg_out = tmp_path / "tree.svg"
    png_out = tmp_path / "tree.png"
    res = plot_karyotype_tree(
        payload,
        svg_out,
        extra_outs=[png_out],
        dpi=220,
        max_raster_pixels=250_000,
        max_raster_dim=600,
    )
    assert res == svg_out
    assert svg_out.is_file() and svg_out.stat().st_size > 500
    w, h = _png_dimensions(png_out)
    assert 0 < w <= 600 and 0 < h <= 600
    assert w * h <= 250_000
