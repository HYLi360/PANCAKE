#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Leveled diagnostics for ``pancake -v/-vv/-vvv``.

``-v`` emits stage summaries (INFO), ``-vv`` adds counters and RSS samples
(DEBUG), and ``-vvv`` adds high-volume per-pair and per-file details (TRACE).
Records go to stderr, one per line.  Level tokens use ANSI colors only when
stderr is a terminal and ``NO_COLOR`` is unset.  Diagnostics are read-only and
never enter compute decisions or scientific output records (hard rule #3).
"""

from __future__ import annotations

import logging
import os
import sys

TRACE = 5
logging.addLevelName(TRACE, "TRACE")

_LEVEL_STYLES = {
    TRACE: "\x1b[2m",  # dim
    logging.DEBUG: "\x1b[2m",  # dim
    logging.INFO: "\x1b[36m",  # cyan
    logging.WARNING: "\x1b[33m",  # yellow
    logging.ERROR: "\x1b[31m",  # red
    logging.CRITICAL: "\x1b[1;31m",  # bold red
}
_RESET = "\x1b[0m"


class _LevelColorFormatter(logging.Formatter):
    """Single-line formatter; colors only the level token on a TTY."""

    def __init__(self, use_color: bool) -> None:
        super().__init__()
        self._use_color = use_color

    def format(self, record: logging.LogRecord) -> str:
        level = f"{record.levelname:<8}"
        if self._use_color:
            style = _LEVEL_STYLES.get(record.levelno)
            if style is not None:
                level = f"{style}{level}{_RESET}"
        message = record.getMessage()
        if record.exc_info:
            message = f"{message}\n{self.formatException(record.exc_info)}"
        return (
            f"{self.formatTime(record, '%H:%M:%S')} {level} {record.name} {message}"
        )


def setup_verbose_logging(verbosity: int = 1) -> None:
    """Route ``pancake`` diagnostics to stderr at the requested detail level."""
    from pancake.multigenome.memprobe import probe

    logger = logging.getLogger("pancake")
    logger.setLevel(
        logging.INFO if verbosity == 1 else logging.DEBUG if verbosity == 2 else TRACE
    )
    logger.propagate = False
    if not logger.handlers:
        use_color = sys.stderr.isatty() and not os.environ.get("NO_COLOR")
        handler = logging.StreamHandler(sys.stderr)
        handler.setFormatter(_LevelColorFormatter(use_color))
        logger.addHandler(handler)
    if verbosity >= 2:
        probe.enable_logging()
