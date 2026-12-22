#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Shared helpers for the collinearity tests."""

from __future__ import annotations

import multiprocessing
import sys
from pathlib import Path

# The reference engine spawns a Pool; under Python 3.14 the default start
# method is forkserver, whose children cannot unpickle test-local modules.
multiprocessing.set_start_method("fork", force=True)

TESTS_DIR = Path(__file__).resolve().parent
if str(TESTS_DIR) not in sys.path:
    sys.path.insert(0, str(TESTS_DIR))

import fixtures as fixtures_module  # noqa: E402  (needs TESTS_DIR on sys.path)

from pancake.coll import power3, powercoll, suncoll  # noqa: E402
from pancake.coll.io import to_power_bed  # noqa: E402


def golden(name: str) -> Path:
    return TESTS_DIR / "golden" / name


def all_fixtures() -> list[dict]:
    return fixtures_module.all_fixtures()


def golden_fixtures() -> list[dict]:
    """The fixtures frozen as byte goldens from the standby engines (f1/f2).

    Later property-based fixtures (e.g. the tie-heavy f3) deliberately
    have no golden files: they assert behaviour, not frozen bytes.
    """
    return fixtures_module.all_fixtures()[:2]


def build_power(fixture: dict) -> powercoll.Collinearity:
    """The fast reference-aligned engine (no contraction)."""
    return powercoll.Collinearity(
        bed1=to_power_bed(fixture["bed1_pl"]),
        bed2=to_power_bed(fixture["bed2_pl"]),
        blast=fixture["blast_pl"],
    )


def build_power3(fixture: dict) -> power3.Collinearity:
    """The improvement-preset engine (tandem contraction)."""
    return power3.Collinearity(
        bed1=to_power_bed(fixture["bed1_pl"]),
        bed2=to_power_bed(fixture["bed2_pl"]),
        blast=fixture["blast_pl"],
    )


def build_sun(fixture: dict, savefile_name: str) -> suncoll.Collinearity:
    return suncoll.Collinearity(
        bed1=fixture["bed1"].copy(),
        bed2=fixture["bed2"].copy(),
        blast=fixture["blast"].copy(),
        savefile_name=savefile_name,
        processes_num=1,
    )
