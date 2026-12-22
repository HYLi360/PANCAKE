#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Deterministic colours for protochromosome keys.

Block colour = protochromosome identity, unchanged across every figure of
a run (the Jiang et al. 2025 visual vocabulary). Key order is the natural
chromosome order of the frame (``frame:chrN`` sorts by N), so a re-run
reuses the same palette.
"""

from __future__ import annotations

import hashlib

import matplotlib as mpl

# eight protochromosomes — tab10 hues in paper-like order
KEY_COLORS = (
    "#e6194b",  # 1 red
    "#3cb44b",  # 2 green
    "#4363d8",  # 3 blue
    "#f58231",  # 4 orange
    "#911eb4",  # 5 purple
    "#008080",  # 6 teal
    "#9a6324",  # 7 brown
    "#e651a0",  # 8 pink
)
GAP_COLOR = "#d9d9d9"  # neutral / unlabelled stretch
TICK_BOUNDARY = "#222222"
TICK_BREAKPOINT = "#c0392b"
TREE_LINE = "#555555"
WGD_COLOR = "#ff9f1c"


def _natural_number(key: str) -> int:
    """Suffix number of a key/locus, else a stable hash fallback."""
    import re

    match = re.search(r"(\d+)$", key)
    if match:
        return int(match.group(1))
    digest = hashlib.md5(key.encode()).hexdigest()
    return int(digest[:6], 16) % 1000


def assign_key_colors(keys: list[str]) -> dict[str, str]:
    """Map keys deterministically; retain ACK colours and widen larger frames."""
    ordered = sorted(
        set(keys), key=lambda k: (k.split(":")[0], _natural_number(k), k)
    )
    if len(ordered) <= len(KEY_COLORS):
        colors = list(KEY_COLORS[: len(ordered)])
    elif len(ordered) <= 20:
        colors = [
            mpl.colors.to_hex(mpl.colormaps["tab20"](index))
            for index in range(len(ordered))
        ]
    else:
        colors = [
            mpl.colors.to_hex(
                mpl.colors.hsv_to_rgb((index / len(ordered), 0.65, 0.80))
            )
            for index in range(len(ordered))
        ]
    return dict(zip(ordered, colors, strict=True))
