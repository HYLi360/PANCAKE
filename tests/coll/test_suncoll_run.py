#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Runtime behaviour of the WGDI-compatible reference engine (suncoll).

The engine's output is covered by the goldens and the parity/differential
suites; these tests pin what it does *around* the scan: the stdout line
WGDI prints, the worker pool the scan runs on, and the error reported
when the alignment ids match neither bed.
"""

from __future__ import annotations

import multiprocessing

import conftest  # noqa: F401  (puts tests/coll on sys.path)
import pytest
from pancake.coll import suncoll
from pancake.runtime import use_threads


def test_suncoll_prints_the_graded_pairs_like_wgdi(tmp_path, capsys):
    """WGDI's wrapper prints the graded pair count and shows no progress
    bar; the staging copy's rich progress bar is not reference behaviour.
    """
    fixture = conftest.all_fixtures()[1]  # f2, self-collinearity
    conftest.build_sun(fixture, str(tmp_path / "f2")).run()

    out = capsys.readouterr().out
    assert "The filtered homologous gene pairs are" in out
    assert "CollinearScan" not in out
    # a plain print, not rich's timestamped + source-located log line
    assert "suncoll.py:" not in out
    assert (tmp_path / "f2.coll").is_file()


def test_suncoll_still_scans_through_a_worker_pool(tmp_path, monkeypatch):
    """The chromosome pairs keep going through multiprocessing.Pool, with
    a chunk size derived from --processes-num (never below one)."""
    fixture = conftest.all_fixtures()[0]  # f1: two chromosome pairs
    seen: dict[str, int] = {}

    class RecordingPool:
        """A Pool wrapper: multiprocessing.Pool cannot be subclassed on 3.14."""

        def __init__(self, processes=None, *args, **kwargs):
            seen["processes"] = processes
            self._pool = multiprocessing.Pool(processes, *args, **kwargs)

        def imap(self, func, iterable, chunksize=1):
            seen["chunksize"] = chunksize
            for item in self._pool.imap(func, iterable, chunksize):
                seen["results"] = seen.get("results", 0) + 1
                yield item

        def __enter__(self):
            return self

        def __exit__(self, *exc_info):
            self._pool.terminate()
            return False

    def scan(processes: int, name: str) -> dict[str, int]:
        seen.clear()
        suncoll.Collinearity(
            bed1=fixture["bed1"].copy(),
            bed2=fixture["bed2"].copy(),
            blast=fixture["blast"].copy(),
            savefile_name=str(tmp_path / name),
            processes_num=processes,
        ).run()
        assert (tmp_path / f"{name}.coll").is_file()
        return dict(seen)

    monkeypatch.setattr(suncoll, "Pool", RecordingPool)
    assert scan(2, "f1") == {"processes": 2, "chunksize": 1, "results": 2}
    # two pairs over one worker still run in one chunk
    assert scan(1, "f1solo") == {"processes": 1, "chunksize": 2, "results": 2}

    # processes_num=None (default) inherits the global -t/--threads setting
    seen.clear()
    with use_threads(2):
        suncoll.Collinearity(
            bed1=fixture["bed1"].copy(),
            bed2=fixture["bed2"].copy(),
            blast=fixture["blast"].copy(),
            savefile_name=str(tmp_path / "f1_global"),
        ).run()
    assert seen == {"processes": 2, "chunksize": 1, "results": 2}


def test_suncoll_reports_ids_missing_from_both_beds(tmp_path):
    """Rows whose ids are in neither bed keep the NaN coordinates of the
    left joins and group nowhere. That used to reach Pool as a chunk size
    of zero (``ValueError: Chunksize must be 1+, not 0``); the engine now
    reports the id mismatch it actually is.
    """
    fixture = conftest.all_fixtures()[0]
    blast = fixture["blast"].copy()
    blast["gene1"] = blast["gene1"] + "_x"
    blast["gene2"] = blast["gene2"] + "_x"
    engine = suncoll.Collinearity(
        bed1=fixture["bed1"].copy(),
        bed2=fixture["bed2"].copy(),
        blast=blast,
        savefile_name=str(tmp_path / "mismatch"),
        processes_num=1,
    )
    with pytest.raises(RuntimeError, match="do not seem to match"):
        engine.run()
    assert not (tmp_path / "mismatch.coll").exists()


def test_suncoll_forwards_instance_options_to_do_collinearity(tmp_path, monkeypatch):
    """Constructor overrides must reach DoCollinearity rather than class defaults."""
    fixture = conftest.all_fixtures()[0]
    engine = suncoll.Collinearity(
        bed1=fixture["bed1"].copy(),
        bed2=fixture["bed2"].copy(),
        blast=fixture["blast"].copy(),
        savefile_name=str(tmp_path / "custom"),
        gap_penalty=-2,
        over_gap=10,
        over_length=3,
        coverage_ratio=0.75,
        grading=(60, 45, 20),
        mg=(30, 35),
        pvalue_min=0.05,
        processes_num=1,
    )
    expected = {
        "gap_penalty": -2,
        "over_length": 3,
        "pvalue_min": 0.05,
        "over_gap": 10,
        "coverage_ratio": 0.75,
        "grading": (60, 45, 20),
        "mg": (30, 35),
    }
    assert engine.options == expected

    captured: list[dict] = []
    real_do = suncoll.DoCollinearity

    def spy_do(**kwargs):
        captured.append({k: v for k, v in kwargs.items() if k in expected})
        return real_do(**kwargs)

    monkeypatch.setattr(suncoll, "DoCollinearity", spy_do)
    # Call _single directly (same process) to inspect the forwarded kwargs.
    blast = fixture["blast"].merge(
        fixture["bed1"][["gene_id", "order", "chr"]].rename(
            columns={"gene_id": "gene1", "order": "loc1", "chr": "chr1"}
        ),
        on="gene1",
        how="left",
    ).merge(
        fixture["bed2"][["gene_id", "order", "chr"]].rename(
            columns={"gene_id": "gene2", "order": "loc2", "chr": "chr2"}
        ),
        on="gene2",
        how="left",
    )
    blast["grading"] = 60
    pair, group = next(iter(blast.groupby(["chr1", "chr2"])))
    engine._single((pair, group))
    assert captured == [expected]


def test_suncoll_chromosomes_comparison_runs_and_matches_powercoll_grading(tmp_path):
    """--impl sun --comparison chromosomes must grade by gene2 per chr pair."""
    from pancake.cli import main
    from pancake.coll import io, powercoll

    fixture = conftest.all_fixtures()[0]
    bed1_path = tmp_path / "b1.bed"
    bed2_path = tmp_path / "b2.bed"
    blast_path = tmp_path / "blast.tsv"
    fixture["bed1"].to_csv(bed1_path, sep="\t", index=False)
    fixture["bed2"].to_csv(bed2_path, sep="\t", index=False)
    # Minimal BLAST outfmt 6 (12 columns) from the fixture blast table.
    outfmt = fixture["blast"][["gene1", "gene2", "bitscore"]].copy()
    outfmt.insert(2, "pident", 100.0)
    outfmt.insert(3, "length", 100)
    outfmt.insert(4, "mismatch", 0)
    outfmt.insert(5, "gapopen", 0)
    outfmt.insert(6, "qstart", 1)
    outfmt.insert(7, "qend", 100)
    outfmt.insert(8, "sstart", 1)
    outfmt.insert(9, "send", 100)
    outfmt.insert(10, "evalue", 0.0)
    outfmt.to_csv(blast_path, sep="\t", header=False, index=False)

    out_prefix = tmp_path / "cli_sun_chr"
    rc = main(
        [
            "coll",
            "--impl",
            "sun",
            "--comparison",
            "chromosomes",
            "--bed",
            str(bed1_path),
            "--bed2",
            str(bed2_path),
            "--blast-file",
            str(blast_path),
            "--out-prefix",
            str(out_prefix),
            "--processes-num",
            "1",
        ]
    )
    assert rc == 0
    sun_coll = (tmp_path / "cli_sun_chr.coll").read_text(encoding="utf-8")
    assert "# Alignment 1:" in sun_coll

    # Verify grading parity with powercoll._grade_chromosome_pairs.
    sun = suncoll.Collinearity(
        bed1=fixture["bed1"].copy(),
        bed2=fixture["bed2"].copy(),
        blast=fixture["blast"].copy(),
        savefile_name=str(tmp_path / "sun_grade"),
        comparison="chromosomes",
        processes_num=1,
    )
    merged = (
        fixture["blast"]
        .merge(
            fixture["bed1"][["gene_id", "order", "chr"]].rename(
                columns={"gene_id": "gene1", "order": "loc1", "chr": "chr1"}
            ),
            on="gene1",
            how="left",
        )
        .merge(
            fixture["bed2"][["gene_id", "order", "chr"]].rename(
                columns={"gene_id": "gene2", "order": "loc2", "chr": "chr2"}
            ),
            on="gene2",
            how="left",
        )
    )
    sun_graded = sun._deal_blast_for_chromosomes(merged, 1, 10)
    power = powercoll.Collinearity(
        bed1=io.to_power_bed(fixture["bed1_pl"]),
        bed2=io.to_power_bed(fixture["bed2_pl"]),
        blast=fixture["blast_pl"],
        comparison="chromosomes",
    )
    power.run()
    sun_rows = sorted(
        zip(sun_graded["gene1"], sun_graded["gene2"], sun_graded["grading"])
    )
    power_rows = sorted(
        zip(
            power.blast["gene1"].to_list(),
            power.blast["gene2"].to_list(),
            power.blast["grading"].to_list(),
        )
    )
    assert sun_rows == power_rows
