#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Memory-bounded figure export helpers for dynamic-size canvases (§2.6)."""

from __future__ import annotations

import logging
import math
from pathlib import Path

LOGGER = logging.getLogger(__name__)

VECTOR_SUFFIXES = frozenset({".svg", ".svgz", ".pdf", ".ps", ".eps", ".pgf"})
# 64 MP caps Matplotlib Agg's RGBA framebuffer at <= 256 MB (also under PIL's
# 89.5 MP decompression-bomb limit) while leaving normal figures (< 8000x8000)
# at full requested DPI.
DEFAULT_MAX_RASTER_PIXELS = 64_000_000
DEFAULT_MAX_RASTER_DIM = 16_000


def effective_savefig_dpi(
    fig_w: float,
    fig_h: float,
    out_path: str | Path,
    dpi: float,
    *,
    max_raster_pixels: int | None = DEFAULT_MAX_RASTER_PIXELS,
    max_raster_dim: int | None = DEFAULT_MAX_RASTER_DIM,
) -> float:
    """Return a safe DPI for ``out_path``, clamping only raster formats.

    Vector outputs (SVG, PDF, EPS, PS, PGF) keep ``dpi`` unchanged. Raster
    outputs (PNG, JPEG, TIFF, WebP, ...) are clamped so that neither pixel
    dimension exceeds ``max_raster_dim`` nor total pixels exceed
    ``max_raster_pixels``, preventing multi-gigabyte Agg framebuffer OOMs on
    large dynamic radial trees.
    """
    path = Path(out_path)
    req = float(dpi)
    if path.suffix.lower() in VECTOR_SUFFIXES:
        return req
    if fig_w <= 0 or fig_h <= 0 or req <= 0:
        return req
    eff = req
    if max_raster_dim is not None and max_raster_dim > 0:
        eff = min(eff, max_raster_dim / max(fig_w, fig_h))
    if max_raster_pixels is not None and max_raster_pixels > 0:
        eff = min(eff, math.sqrt(max_raster_pixels / (fig_w * fig_h)))
    if eff < req:
        while (
            (
                max_raster_dim is not None
                and max_raster_dim > 0
                and (
                    math.ceil(fig_w * eff) > max_raster_dim
                    or math.ceil(fig_h * eff) > max_raster_dim
                )
            )
            or (
                max_raster_pixels is not None
                and max_raster_pixels > 0
                and math.ceil(fig_w * eff) * math.ceil(fig_h * eff)
                > max_raster_pixels
            )
        ):
            eff *= 0.999
        LOGGER.warning(
            "Clamping raster DPI for %s (%.1f x %.1f in) from %.1f to %.2f "
            "(~%d x %d px) to stay within pixel budget",
            path.name,
            fig_w,
            fig_h,
            req,
            eff,
            round(fig_w * eff),
            round(fig_h * eff),
        )
    return eff


def safe_savefig(
    fig,
    out_path: str | Path,
    *,
    dpi: float = 220,
    max_raster_pixels: int | None = DEFAULT_MAX_RASTER_PIXELS,
    max_raster_dim: int | None = DEFAULT_MAX_RASTER_DIM,
    **kwargs,
) -> Path:
    """Save a Matplotlib figure with automatic raster pixel-budget protection."""
    path = Path(out_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig_w, fig_h = fig.get_size_inches()
    eff_dpi = effective_savefig_dpi(
        float(fig_w),
        float(fig_h),
        path,
        dpi,
        max_raster_pixels=max_raster_pixels,
        max_raster_dim=max_raster_dim,
    )
    fig.savefig(path, dpi=eff_dpi, **kwargs)
    return path
