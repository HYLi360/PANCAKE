#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Regenerate the golden files for the collinearity module.

Two modes:

* default (standby): run the reference suncoll from the directory passed as
  the first positional argument or ``COLL_STANDBY_DIR``, with a stub
  ``genevue`` package injected. This freezes ``*_sun.coll`` goldens.
  The power goldens are generated separately via --thor.
* ``--thor``: run the current Thor engines on the same fixtures and
  freeze their behaviour: ``*_power.*``, ``*_power3.*``, the CLI
  self-mode goldens ``f2_*_cli.*`` (the CLI's self-collinearity mode
  drops identity anchors) and every ``*.blockinfo`` (a Thor extension
  with no standby counterpart). Run from the Thor repository root:

      .venv/bin/python tests/coll/generate_goldens.py --thor
"""

from __future__ import annotations

import importlib.util
import multiprocessing
import os
import sys
import types
from pathlib import Path

multiprocessing.set_start_method("fork", force=True)

RICH_CONSOLE = None


def _install_genevue_stub() -> None:
    """Stub the genevue imports the standby files use."""
    global RICH_CONSOLE
    from rich.console import Console

    console = Console()
    RICH_CONSOLE = console

    genevue = types.ModuleType("genevue")
    genevue.console = console

    def setup_rich_logger(name):
        import logging

        logger = logging.getLogger(name)
        logger.setLevel(logging.WARNING)
        return logger

    genevue.setup_rich_logger = staticmethod(setup_rich_logger)

    evo = types.ModuleType("genevue.Evo")
    coll_pkg = types.ModuleType("genevue.Evo.coll")
    genevue.Evo = evo
    evo.coll = coll_pkg
    evo.__path__ = []  # adopt the package protocol
    coll_pkg.__path__ = []

    sys.modules["genevue"] = genevue
    sys.modules["genevue.Evo"] = evo
    sys.modules["genevue.Evo.coll"] = coll_pkg


def _load_standby_module(module_name: str, standby_dir: Path):
    """Load one standby file under the name the importers expect."""
    target = f"genevue.Evo.coll.{module_name}"
    if target in sys.modules:
        return sys.modules[target]
    spec = importlib.util.spec_from_file_location(
        target, standby_dir / f"{module_name}.py"
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules[target] = module
    spec.loader.exec_module(module)
    return module


def _thor_mode(golden_dir: Path) -> None:
    """Freeze the Thor engines' CLI self-mode, power, power3, and blockinfo output."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import fixtures

    from pancake.coll import io as io_thor
    from pancake.coll import power3 as power3_thor
    from pancake.coll import powercoll as power_thor

    # CLI-golden: the CLI's self-collinearity mode drops identity anchors
    # (query == subject) before the engines; freeze both fast engines.
    import polars as pl

    fixture = fixtures.fixture_f2()
    rows = [
        (g1, g2, bits)
        for (g1, g2, bits) in fixture["blast"].values.tolist()
        if g1 != g2
    ]
    bed_pl = io_thor.to_power_bed(io_thor.bed_to_polars(fixture["bed1"]))
    blast_pl = pl.DataFrame(
        rows,
        schema={"gene1": pl.String, "gene2": pl.String, "bitscore": pl.Float64},
        orient="row",
    )
    power = power_thor.Collinearity(bed1=bed_pl, bed2=bed_pl, blast=blast_pl)
    power.run()
    power.export("f2_power_cli", str(golden_dir))
    power3 = power3_thor.Collinearity(bed1=bed_pl, bed2=bed_pl, blast=blast_pl)
    power3.run()
    power3.export("f2_power3_cli", str(golden_dir))
    print("wrote f2_power_cli + f2_power3_cli goldens (self-hits dropped)")

    # Engine-level goldens on the golden fixtures.
    for fixture in fixtures.all_fixtures()[:2]:
        name = fixture["name"]
        power = power_thor.Collinearity(
            bed1=io_thor.to_power_bed(io_thor.bed_to_polars(fixture["bed1"])),
            bed2=io_thor.to_power_bed(io_thor.bed_to_polars(fixture["bed2"])),
            blast=fixture["blast_pl"],
        )
        power.run()
        power.export(f"{name}_power", str(golden_dir))
        print(f"wrote {golden_dir / (name + '_power.coll')} (+ .blockinfo)")
        engine = power3_thor.Collinearity(
            bed1=io_thor.to_power_bed(io_thor.bed_to_polars(fixture["bed1"])),
            bed2=io_thor.to_power_bed(io_thor.bed_to_polars(fixture["bed2"])),
            blast=fixture["blast_pl"],
        )
        engine.run()
        engine.export(f"{name}_power3", str(golden_dir))
        print(f"wrote {golden_dir / (name + '_power3.coll')}")


def _standby_mode(golden_dir: Path) -> None:
    thor_root = Path(__file__).resolve().parents[2]
    standby_value = (
        sys.argv[1]
        if len(sys.argv) > 1 and not sys.argv[1].startswith("-")
        else os.environ.get("COLL_STANDBY_DIR")
    )
    if standby_value is None:
        sys.exit("pass the standby directory or set COLL_STANDBY_DIR")
    standby_dir = Path(standby_value).expanduser()
    if not (standby_dir / "suncoll.py").is_file():
        sys.exit(f"standby dir not found: {standby_dir}")

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import fixtures

    _install_genevue_stub()
    sun_dir = Path(os.environ.get("COLL_SUN_DIR", thor_root / "pancake" / "coll"))
    _load_standby_module(
        "_corecoll", Path(os.environ.get("COLL_CORE_DIR", standby_dir))
    )
    suncoll_mod = _load_standby_module("suncoll", sun_dir)

    for fixture in fixtures.all_fixtures()[:2]:
        name = fixture["name"]
        bed1, bed2, blast = fixture["bed1"], fixture["bed2"], fixture["blast"]

        # suncoll (writes savefile_name + ".coll")
        sun = suncoll_mod.Collinearity(
            bed1=bed1.copy(),
            bed2=bed2.copy(),
            blast=blast.copy(),
            savefile_name=str(golden_dir / f"{name}_sun"),
            processes_num=1,
        )
        sun.run()
        print(f"wrote {golden_dir / (name + '_sun.coll')}")

    # CLI-golden for the reference sun engine (self-hits dropped).
    import pandas as pd

    fixture = fixtures.fixture_f2()
    rows = [
        (g1, g2, bits)
        for (g1, g2, bits) in fixture["blast"].values.tolist()
        if g1 != g2
    ]
    blast_pd = pd.DataFrame(rows, columns=["gene1", "gene2", "bitscore"])
    sun = suncoll_mod.Collinearity(
        bed1=fixture["bed1"].copy(),
        bed2=fixture["bed1"].copy(),
        blast=blast_pd.copy(),
        savefile_name=str(golden_dir / "f2_sun_cli"),
        processes_num=1,
    )
    sun.repeat_number = 10
    sun.run()
    print("wrote f2_sun_cli goldens (self-hits dropped)")


def main() -> None:
    golden_dir = Path(__file__).resolve().parent / "golden"
    golden_dir.mkdir(exist_ok=True)

    if "--thor" in sys.argv:
        _thor_mode(golden_dir)
        return
    _standby_mode(golden_dir)


if __name__ == "__main__":
    main()
