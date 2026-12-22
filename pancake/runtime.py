#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Process-wide runtime configuration (CPU / thread count).

Resolution order for the effective thread count:

1. Explicit per-call / per-config ``threads`` argument (when not ``None``).
2. Process-wide setting configured via :func:`set_threads`,
   :func:`use_threads`, or the CLI ``-t`` / ``--threads`` flag.
3. Environment variable ``PANCAKE_THREADS`` (e.g. ``PANCAKE_THREADS=8`` or
   ``PANCAKE_THREADS=0`` for all available CPUs).
4. Default: ``min(4, available_cpus())`` — multi-core out of the box without
   oversubscribing shared HPC/cluster nodes.

Passing ``0`` anywhere means "use all CPUs available to this process"
(respecting Linux ``sched_getaffinity`` / cgroup limits).
"""

from __future__ import annotations

import os
from contextlib import contextmanager
from typing import Iterator

ENV_THREADS = "PANCAKE_THREADS"
DEFAULT_MAX_THREADS = 4

_CONFIGURED_THREADS: int | None = None


def available_cpus() -> int:
    """Return the number of CPUs usable by the current process."""
    try:
        affinity = len(os.sched_getaffinity(0))
        if affinity > 0:
            return affinity
    except (AttributeError, OSError):
        pass
    return os.cpu_count() or 1


def default_threads() -> int:
    """Default thread count when neither CLI, API nor env specifies one."""
    return min(DEFAULT_MAX_THREADS, available_cpus())


def _normalize_threads(value: int, *, source: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(f"{source} must be an integer >= 0, got {value!r}")
    if value < 0:
        raise ValueError(f"{source} must be >= 0 (0 = all CPUs), got {value}")
    return available_cpus() if value == 0 else value


def _env_threads() -> int | None:
    raw = os.environ.get(ENV_THREADS)
    if raw is None or raw.strip() == "":
        return None
    try:
        parsed = int(raw.strip())
    except ValueError as exc:
        raise ValueError(
            f"{ENV_THREADS} must be an integer >= 0, got {raw!r}"
        ) from exc
    return _normalize_threads(parsed, source=ENV_THREADS)


def resolve_threads(threads: int | None = None) -> int:
    """Resolve the effective thread count (>= 1)."""
    if threads is not None:
        return _normalize_threads(threads, source="threads")
    if _CONFIGURED_THREADS is not None:
        return _CONFIGURED_THREADS
    env_value = _env_threads()
    if env_value is not None:
        return env_value
    return default_threads()


def get_threads() -> int:
    """Return the active process-wide thread count (>= 1)."""
    return resolve_threads(None)


def set_threads(threads: int | None) -> int:
    """Set (or reset with ``None``) the process-wide thread count."""
    global _CONFIGURED_THREADS
    if threads is None:
        _CONFIGURED_THREADS = None
        return resolve_threads(None)
    resolved = _normalize_threads(threads, source="threads")
    _CONFIGURED_THREADS = resolved
    return resolved


@contextmanager
def use_threads(threads: int | None) -> Iterator[int]:
    """Temporarily override the process-wide thread count."""
    global _CONFIGURED_THREADS
    previous = _CONFIGURED_THREADS
    try:
        yield set_threads(threads)
    finally:
        _CONFIGURED_THREADS = previous


__all__ = [
    "DEFAULT_MAX_THREADS",
    "ENV_THREADS",
    "available_cpus",
    "default_threads",
    "get_threads",
    "resolve_threads",
    "set_threads",
    "use_threads",
]
