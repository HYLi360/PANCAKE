#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Native self-contained HTML reports for multigenome runs."""

from pancake.report.atlas import AtlasData, build_atlas, render_atlas
from pancake.report.evolution import (
    render_evolution_report,
    write_evolution_html,
)
from pancake.report.filmstrip import (
    build_filmstrip_storyboard,
    payload_from_report,
    render_filmstrip,
    write_filmstrip_html,
)

__all__ = [
    "AtlasData",
    "build_atlas",
    "build_filmstrip_storyboard",
    "payload_from_report",
    "render_atlas",
    "render_evolution_report",
    "render_filmstrip",
    "write_evolution_html",
    "write_filmstrip_html",
]
