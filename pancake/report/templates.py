#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Packaged HTML templates and payload embedding for native reports."""

from __future__ import annotations

import json
from importlib.resources import files


def read_template(name: str) -> str:
    """Read one template from ``pancake/report/templates``."""
    return (
        files("pancake.report")
        .joinpath("templates")
        .joinpath(name)
        .read_text(encoding="utf-8")
    )


def embed_payload(template: str, placeholder: str, payload: object) -> str:
    """Embed a JSON payload into a template without closing the script tag."""
    if placeholder not in template:
        raise ValueError(f"template has no {placeholder} placeholder")
    blob = json.dumps(
        payload, ensure_ascii=False, separators=(",", ":")
    ).replace("</", "<\\/")
    return template.replace(placeholder, blob)
