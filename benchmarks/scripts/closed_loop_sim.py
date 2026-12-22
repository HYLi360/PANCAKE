#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Closed-loop contiguous simulation truth benchmark CLI (ARCHITECTURE §4).

Runs ``pancake.evaluate.contiguous_sim.run_benchmark_suite`` with explicit
development and held-out seeds and writes the machine-readable JSON report.
"""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
from pathlib import Path

BENCH_ROOT = Path(__file__).resolve().parents[1]
REPO = next(
    (p for p in (BENCH_ROOT, *BENCH_ROOT.parents) if (p / "pyproject.toml").is_file()),
    BENCH_ROOT.parent,
)

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.evaluate.contiguous_sim import run_benchmark_suite  # noqa: E402


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--work-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "pancake_closed_loop_sim",
        help="Scratch directory for simulated scenarios and observable pipeline runs.",
    )
    parser.add_argument(
        "--report",
        type=Path,
        default=BENCH_ROOT / "results" / "contiguous_sim_report.json",
        help="Output JSON report path.",
    )
    parser.add_argument("--seeds", type=int, nargs="+", default=[11, 29, 47])
    parser.add_argument("--held-out-seeds", type=int, nargs="+", default=[103, 211])
    args = parser.parse_args(argv)

    summary = run_benchmark_suite(
        args.work_dir.expanduser(),
        seeds=tuple(args.seeds),
        held_out_seeds=tuple(args.held_out_seeds),
    )
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {args.report}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
