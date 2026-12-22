#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Golden regression tests: byte-for-byte parity per engine identity.

* ``*_sun.coll`` — frozen from the fixed ported reference engine;
* ``*_power.*`` — Thor-frozen since the twin retirement (the standby
  powercoll byte-parity contract ended with the WGDI-twin semantics);
* ``*_power3.*`` — the improvement-preset engine (tandem contraction),
  frozen from the Thor engine itself;
* ``*.blockinfo`` — the per-block statistics file, a Thor extension
  with no standby counterpart, frozen from the Thor engines.

Any change in engine behaviour shows up as a byte difference here.
"""

from __future__ import annotations

import conftest


def _check(output: bytes, golden_name: str) -> None:
    assert output == conftest.golden(golden_name).read_bytes(), golden_name


def test_powercoll_matches_pandas_goldens(tmp_path):
    for fixture in conftest.golden_fixtures():
        engine = conftest.build_power(fixture)
        engine.run()
        engine.export(f"{fixture['name']}_power", str(tmp_path))
        _check(
            (tmp_path / f"{fixture['name']}_power.coll").read_bytes(),
            f"{fixture['name']}_power.coll",
        )
        _check(
            (tmp_path / f"{fixture['name']}_power.blockinfo").read_bytes(),
            f"{fixture['name']}_power.blockinfo",
        )


def test_power3_matches_current_goldens(tmp_path):
    for fixture in conftest.golden_fixtures():
        engine = conftest.build_power3(fixture)
        engine.run()
        engine.export(f"{fixture['name']}_power3", str(tmp_path))
        _check(
            (tmp_path / f"{fixture['name']}_power3.coll").read_bytes(),
            f"{fixture['name']}_power3.coll",
        )
        _check(
            (tmp_path / f"{fixture['name']}_power3.blockinfo").read_bytes(),
            f"{fixture['name']}_power3.blockinfo",
        )


def test_suncoll_matches_reference_goldens(tmp_path):
    for fixture in conftest.golden_fixtures():
        engine = conftest.build_sun(fixture, str(tmp_path / fixture["name"]))
        engine.run()
        _check(
            (tmp_path / f"{fixture['name']}.coll").read_bytes(),
            f"{fixture['name']}_sun.coll",
        )
