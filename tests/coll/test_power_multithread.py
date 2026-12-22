#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Multithreaded execution parity and determinism for power and power3."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor

import conftest
import pytest

from pancake.coll import power3, powercoll
from pancake.runtime import use_threads


def _export_bytes(engine, tmp_path, stem: str) -> tuple[bytes, bytes]:
    engine.export(stem, str(tmp_path))
    return (
        (tmp_path / f"{stem}.coll").read_bytes(),
        (tmp_path / f"{stem}.blockinfo").read_bytes(),
    )


def _build(cls, fixture: dict, *, threads: int | None = None):
    return cls(
        bed1=conftest.to_power_bed(fixture["bed1_pl"]),
        bed2=conftest.to_power_bed(fixture["bed2_pl"]),
        blast=fixture["blast_pl"],
        threads=threads,
    )


@pytest.mark.parametrize("cls", [powercoll.Collinearity, power3.Collinearity])
def test_power_and_power3_byte_identical_across_thread_counts(cls, tmp_path):
    for fixture in conftest.all_fixtures():
        base = _build(cls, fixture, threads=1)
        base.run()
        base_out = _export_bytes(base, tmp_path, f"{fixture['name']}_t1")

        for threads in (2, 4, 0):
            eng = _build(cls, fixture, threads=threads)
            eng.run()
            assert _export_bytes(
                eng, tmp_path, f"{fixture['name']}_t{threads}"
            ) == base_out, (cls.__name__, fixture["name"], threads)

        with use_threads(3):
            eng_global = _build(cls, fixture, threads=None)
            eng_global.run()
        assert _export_bytes(
            eng_global, tmp_path, f"{fixture['name']}_global"
        ) == base_out


def test_power_uses_thread_pool_respecting_global_threads(monkeypatch):
    fixture = conftest.all_fixtures()[0]  # f1: 2 chromosome pairs
    seen_workers: list[int] = []

    class RecordingExecutor(ThreadPoolExecutor):
        def __init__(self, max_workers=None, *args, **kwargs):
            seen_workers.append(max_workers)
            super().__init__(max_workers=max_workers, *args, **kwargs)

    monkeypatch.setattr(powercoll, "ThreadPoolExecutor", RecordingExecutor)

    with use_threads(4):
        eng = _build(powercoll.Collinearity, fixture, threads=None)
        eng.run()
    # f1 has 2 chromosome pairs, so workers = min(4, 2) = 2
    assert seen_workers == [2]

    seen_workers.clear()
    with use_threads(1):
        eng_solo = _build(power3.Collinearity, fixture, threads=None)
        eng_solo.run()
    assert seen_workers == []


def test_power_rejects_invalid_threads():
    fixture = conftest.all_fixtures()[0]
    with pytest.raises(ValueError):
        _build(powercoll.Collinearity, fixture, threads=-1)
    with pytest.raises(ValueError):
        _build(power3.Collinearity, fixture, threads=-2)
