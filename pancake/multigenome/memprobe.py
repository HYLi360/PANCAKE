#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Opt-in read-only memory probe for backbone hotspot attribution (ARCHITECTURE §2.5, diagnostics).

Activated only when the ``PANCAKE_MEM_PROBE`` environment variable holds an
output JSON path, or when ``-vv/-vvv`` diagnostics enable the log sink
(``pancake.diagnostics.setup_verbose_logging``).  Every call is a no-op
otherwise, so instrumented runs stay byte-identical to uninstrumented ones
(hard rule #3).  Sampling reads ``/proc/self/status`` current/peak RSS;
counters are passed by the caller.  The JSON export is written only when the
environment variable is set; the log sink alone samples and echoes to the
``pancake.memprobe`` logger without touching any file.
"""

from __future__ import annotations

import json
import logging
import os
import time


class MemProbe:
    """Process-local RSS/counter sampler, inert unless env- or log-enabled."""

    def __init__(self) -> None:
        self.path: str | None = None
        self.records: list[dict] = []
        self._t0 = 0.0
        self._checked = False
        self._log_sink = False

    def _ensure(self) -> bool:
        if not self._checked:
            self._checked = True
            self.path = os.environ.get("PANCAKE_MEM_PROBE") or None
            self._t0 = time.perf_counter()
        return self.path is not None or self._log_sink

    @property
    def enabled(self) -> bool:
        return self._ensure()

    def enable_logging(self) -> None:
        """Echo every subsequent sample to the ``pancake.memprobe`` logger."""
        self._log_sink = True

    def sample(self, label: str, **counters) -> None:
        if not self._ensure():
            return
        rss = peak = None
        try:
            with open("/proc/self/status", encoding="ascii") as handle:
                for line in handle:
                    if line.startswith("VmRSS:"):
                        rss = int(line.split()[1])
                    elif line.startswith("VmHWM:"):
                        peak = int(line.split()[1])
        except OSError:
            pass
        elapsed = round(time.perf_counter() - self._t0, 3)
        self.records.append(
            {"label": label, "elapsed_s": elapsed, "rss_kib": rss, "peak_kib": peak, **counters}
        )
        if self._log_sink:
            extras = " ".join(f"{key}={value}" for key, value in counters.items())
            logging.getLogger("pancake.memprobe").debug(
                "[rss] %s rss=%sKiB peak=%sKiB t=%ss%s",
                label,
                rss,
                peak,
                elapsed,
                f" {extras}" if extras else "",
            )

    def flush(self) -> None:
        if self.path is None or not self.records:
            return
        payload = {
            "schema_version": 1,
            "probe": "pancake.multigenome.memprobe",
            "env": "PANCAKE_MEM_PROBE",
            "note": "RSS sampled at function boundaries; not object sizes; labels are sequential not nested.",
            "records": self.records,
        }
        with open(self.path, "w", encoding="utf-8") as handle:
            json.dump(payload, handle, indent=1, sort_keys=True)


probe = MemProbe()


__all__ = ["probe"]
