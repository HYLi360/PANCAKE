#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Idempotency: running the same input twice must produce identical bytes.

The engines are pure functions of their frames; nothing may leak between
runs and no ordering decision may depend on join/sort scheduling. The
tie-heavy fixture (f3) exercises equal bitscores, duplicate pairs and
tandem clusters — exactly the situations where an unstable ordering
shows up as run-to-run differences.
"""

from __future__ import annotations

import conftest


def _power_bytes(fixture, tag: str, tmp_path) -> tuple[bytes, bytes]:
    engine = conftest.build_power(fixture)
    engine.run()
    engine.export(f"{tag}_power", str(tmp_path))
    return (
        (tmp_path / f"{tag}_power.coll").read_bytes(),
        (tmp_path / f"{tag}_power.blockinfo").read_bytes(),
    )


def _power3_bytes(fixture, tag: str, tmp_path) -> tuple[bytes, bytes]:
    engine = conftest.build_power3(fixture)
    engine.run()
    engine.export(f"{tag}_power3", str(tmp_path))
    return (
        (tmp_path / f"{tag}_power3.coll").read_bytes(),
        (tmp_path / f"{tag}_power3.blockinfo").read_bytes(),
    )


def _sun_bytes(fixture, tag: str, tmp_path) -> bytes:
    engine = conftest.build_sun(fixture, str(tmp_path / tag))
    engine.run()
    return (tmp_path / f"{tag}.coll").read_bytes()


def test_powercoll_double_run_byte_identical(tmp_path):
    for fixture in conftest.all_fixtures():
        first = _power_bytes(fixture, "first", tmp_path)
        second = _power_bytes(fixture, "second", tmp_path)
        assert first == second, fixture["name"]


def test_power3_double_run_byte_identical(tmp_path):
    for fixture in conftest.all_fixtures():
        first = _power3_bytes(fixture, "first", tmp_path)
        second = _power3_bytes(fixture, "second", tmp_path)
        assert first == second, fixture["name"]


def test_suncoll_double_run_byte_identical(tmp_path):
    for fixture in conftest.all_fixtures():
        first = _sun_bytes(fixture, "first", tmp_path)
        second = _sun_bytes(fixture, "second", tmp_path)
        assert first == second, fixture["name"]
