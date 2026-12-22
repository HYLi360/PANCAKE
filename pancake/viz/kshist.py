#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Log10-Ks histogram panel for WGD/divergence peak ordering.

One filled step-histogram per labelled Ks table (normally one species'
self-collinearity), with the dominant peak(s) marked by an arrow. Peak
positions are read off a lightly smoothed histogram, so they are bin
modes, not fitted mixture components; the accompanying summary table
keeps the exact bin, raw Ks and count for every call.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.ndimage import gaussian_filter1d  # noqa: E402
from scipy.signal import find_peaks  # noqa: E402

from pancake.viz import palette  # noqa: E402

SUMMARY_COLUMNS = [
    "label",
    "n_total",
    "n_used",
    "median_ks",
    "mean_ks",
    "peak_rank",
    "peak_ks",
    "peak_log10_ks",
    "peak_height",
]


def read_ks_values(path: str | Path, ks_col: str = "ks_NG86") -> np.ndarray:
    """Finite Ks estimates from a WGDI-compatible table."""
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if ks_col not in frame.columns:
        raise ValueError(
            f"{path}: missing Ks column {ks_col!r}; columns: "
            + ", ".join(map(str, frame.columns))
        )
    values = pd.to_numeric(frame[ks_col], errors="coerce").to_numpy(dtype=float)
    return values[np.isfinite(values)]


def detect_peaks(
    values: np.ndarray,
    edges: np.ndarray,
    *,
    max_peaks: int = 1,
    sigma: float = 1.2,
    min_prominence: float = 0.05,
) -> list[tuple[float, float]]:
    """(bin centre, height) of the strongest smoothed-histogram modes."""
    if values.size == 0 or max_peaks <= 0 or edges.size < 3:
        return []
    counts, _ = np.histogram(values, bins=edges)
    if counts.max() == 0:
        return []
    smoothed = gaussian_filter1d(counts.astype(float), sigma=sigma, mode="nearest")
    prominence = max(float(smoothed.max()) * min_prominence, 1e-9)
    indices, _ = find_peaks(
        smoothed,
        prominence=prominence,
        distance=max(1, counts.size // 25),
    )
    if indices.size == 0:
        indices = np.array([int(np.argmax(smoothed))])
    order = np.argsort(smoothed[indices])[::-1][:max_peaks]
    centres = (edges[:-1] + edges[1:]) / 2.0
    return [
        (float(centres[index]), float(max(counts[index], smoothed[index])))
        for index in indices[order]
    ]


def _normalize_specs(
    specs: Sequence[tuple[str, str | Path] | str],
) -> list[tuple[str, Path]]:
    normalized: list[tuple[str, Path]] = []
    for spec in specs:
        if isinstance(spec, str):
            label, separator, path = spec.partition("=")
            if not separator:
                label, path = Path(spec).stem, spec
            normalized.append((label, Path(path)))
        else:
            label, path = spec
            normalized.append((str(label), Path(path)))
    if not normalized:
        raise ValueError("at least one Ks table is required")
    labels = [label for label, _ in normalized]
    if len(set(labels)) != len(labels):
        raise ValueError("Ks table labels must be unique")
    return normalized


@dataclass
class _Distribution:
    label: str
    values: np.ndarray
    n_total: int
    color: str


def _colors(count: int) -> list[str]:
    if count <= len(palette.KEY_COLORS):
        return list(palette.KEY_COLORS[:count])
    cmap = matplotlib.colormaps["tab20"]
    return [
        matplotlib.colors.to_hex(cmap(index % 20)) for index in range(count)
    ]


def _format_ks(value: float) -> str:
    if value >= 10:
        return f"{value:.1f}"
    if value >= 1:
        return f"{value:.2f}"
    return f"{value:.3f}"


def plot_ks_histogram(
    specs: Sequence[tuple[str, str | Path] | str],
    out: str | Path,
    *,
    ks_col: str = "ks_NG86",
    bins: int = 100,
    min_ks: float = 1e-3,
    max_ks: float = 10.0,
    log_scale: bool = True,
    peaks: int = 1,
    peak_prominence: float = 0.05,
    summary: str | Path | None = None,
    title: str | None = None,
    dpi: int = 300,
    figwidth: float = 7.0,
    figheight: float = 4.5,
    fontsize: float = 8.0,
) -> Path:
    """Render the Ks histogram and optionally its peak summary."""
    if bins < 1:
        raise ValueError("bins must be >= 1")
    if min_ks < 0 or max_ks <= min_ks:
        raise ValueError("expected 0 <= min_ks < max_ks")
    if log_scale and min_ks <= 0:
        min_ks = 1e-12

    colors = _colors(len(specs))
    distributions: list[_Distribution] = []
    for color, (label, path) in zip(colors, _normalize_specs(specs), strict=True):
        raw = read_ks_values(path, ks_col)
        n_total = int(raw.size)
        if log_scale:
            raw = raw[raw > 0]
        selected = raw[(raw >= min_ks) & (raw <= max_ks)]
        if selected.size == 0:
            continue
        values = np.log10(selected) if log_scale else selected
        distributions.append(
            _Distribution(
                label=label,
                values=values,
                n_total=n_total,
                color=color,
            )
        )
    if not distributions:
        raise RuntimeError(
            f"no finite Ks values in [{min_ks}, {max_ks}] in the supplied tables"
        )

    low = min(float(values.min()) for values in (d.values for d in distributions))
    high = max(float(values.max()) for values in (d.values for d in distributions))
    if high <= low:
        high = low + 1e-9
    edges = np.linspace(low, high, bins + 1)

    fig, ax = plt.subplots(figsize=(figwidth, figheight))
    histograms = []
    for distribution in distributions:
        counts, _ = np.histogram(distribution.values, bins=edges)
        histograms.append(counts)
        ax.hist(
            distribution.values,
            bins=edges,
            histtype="stepfilled",
            alpha=0.48,
            color=distribution.color,
            edgecolor=distribution.color,
            linewidth=0.8,
            label=distribution.label,
            zorder=2,
        )
    ymax = max(float(counts.max()) for counts in histograms)
    ymax = max(ymax, 1.0)
    ax.set_ylim(0.0, ymax * 1.32)

    summary_rows: list[dict] = []
    for distribution in distributions:
        detected = detect_peaks(
            distribution.values,
            edges,
            max_peaks=peaks,
            min_prominence=peak_prominence,
        )
        for rank, (centre, height) in enumerate(detected, start=1):
            offset = ymax * (0.055 + 0.035 * (rank - 1))
            ax.annotate(
                "",
                xy=(centre, height),
                xytext=(centre, height + offset),
                arrowprops={
                    "arrowstyle": "-|>",
                    "edgecolor": distribution.color,
                    "facecolor": "white",
                    "linewidth": 1.0,
                    "shrinkA": 0,
                    "shrinkB": 0,
                    "mutation_scale": 8,
                },
                zorder=5,
            )
            raw_ks = 10.0**centre if log_scale else centre
            ax.text(
                centre,
                height + offset * 1.15,
                _format_ks(raw_ks),
                ha="center",
                va="bottom",
                fontsize=fontsize - 1.0,
                color=distribution.color,
                zorder=6,
            )
            summary_rows.append(
                {
                    "label": distribution.label,
                    "n_total": distribution.n_total,
                    "n_used": int(distribution.values.size),
                    "median_ks": float(
                        np.median(10.0**distribution.values)
                        if log_scale
                        else np.median(distribution.values)
                    ),
                    "mean_ks": float(
                        np.mean(10.0**distribution.values)
                        if log_scale
                        else np.mean(distribution.values)
                    ),
                    "peak_rank": rank,
                    "peak_ks": raw_ks,
                    "peak_log10_ks": (
                        float(centre)
                        if log_scale
                        else (
                            math.log10(raw_ks) if raw_ks > 0 else math.nan
                        )
                    ),
                    "peak_height": height,
                }
            )
        if not detected:
            summary_rows.append(
                {
                    "label": distribution.label,
                    "n_total": distribution.n_total,
                    "n_used": int(distribution.values.size),
                    "median_ks": float(
                        np.median(10.0**distribution.values)
                        if log_scale
                        else np.median(distribution.values)
                    ),
                    "mean_ks": float(
                        np.mean(10.0**distribution.values)
                        if log_scale
                        else np.mean(distribution.values)
                    ),
                    "peak_rank": 0,
                    "peak_ks": math.nan,
                    "peak_log10_ks": math.nan,
                    "peak_height": math.nan,
                }
            )

    ax.set_xlim(edges[0], edges[-1])
    ax.set_xlabel("log$_{10}$ Ks" if log_scale else "Ks", fontsize=fontsize)
    ax.set_ylabel("Gene pairs", fontsize=fontsize)
    ax.tick_params(labelsize=fontsize - 1)
    ax.grid(axis="y", alpha=0.15, linewidth=0.6)
    if title:
        ax.set_title(title, fontsize=fontsize + 1)
    else:
        ax.set_title(
            "Ks distribution (Nei-Gojobori 1986)", fontsize=fontsize + 1
        )
    ax.legend(
        loc="best",
        fontsize=fontsize - 0.5,
        framealpha=0.85,
        borderpad=0.4,
    )
    fig.tight_layout()

    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=dpi)
    plt.close(fig)

    if summary is not None:
        target = Path(summary)
        target.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(summary_rows, columns=SUMMARY_COLUMNS).to_csv(
            target, sep="\t", index=False, float_format="%.6g"
        )
    return out


__all__ = ["SUMMARY_COLUMNS", "detect_peaks", "plot_ks_histogram", "read_ks_values"]
