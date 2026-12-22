#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Self-contained interactive karyotype-evolution filmstrip report (§2.6)."""

from __future__ import annotations

import json
import re
from pathlib import Path

from pancake.report.choreography import build_filmstrip_storyboard
from pancake.report.templates import embed_payload, read_template

PAYLOAD = re.compile(r"window\.KARYO\s*=\s*(\{.*\});\s*</script>", re.S)


def payload_from_report(report: str | Path) -> dict:
    """Extract the ``window.KARYO`` payload from an evolution HTML report or JSON file."""
    path = Path(report)
    text = path.read_text(encoding="utf-8")
    stripped = text.lstrip()
    if path.suffix.lower() == ".json" or stripped.startswith("{"):
        return json.loads(text)
    match = PAYLOAD.search(text)
    if not match:
        raise ValueError(f"window.KARYO payload not found in {report}")
    return json.loads(match.group(1))


def write_filmstrip_html(
    payload: dict,
    out: str | Path,
    *,
    template: str | Path | None = None,
) -> Path:
    """Embed a karyotype-evolution payload and compiled choreography into the filmstrip HTML."""
    out = Path(out)
    text = (
        Path(template).read_text(encoding="utf-8")
        if template is not None
        else read_template("filmstrip.html")
    )
    rendered = embed_payload(text, "__KARYO_DATA__", payload)
    if "__FILMSTRIP_DATA__" in rendered:
        storyboard = build_filmstrip_storyboard(payload)
        rendered = embed_payload(rendered, "__FILMSTRIP_DATA__", storyboard)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(rendered, encoding="utf-8")
    return out


def render_filmstrip(
    report: str | Path,
    out: str | Path,
    *,
    template: str | Path | None = None,
) -> Path:
    """Render the interactive filmstrip from an evolution HTML report or JSON payload."""
    return write_filmstrip_html(
        payload_from_report(report), out, template=template
    )


__all__ = [
    "build_filmstrip_storyboard",
    "payload_from_report",
    "render_filmstrip",
    "write_filmstrip_html",
]
