#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Native HTML report coverage and CLI wiring."""

from __future__ import annotations

import itertools
import json
from pathlib import Path

from pancake.cli import build_parser, main
from pancake.multigenome.model import Gene, Panel, make_block
from pancake.multigenome.pipeline import run_multigenome
from pancake.report import (
    payload_from_report,
    render_atlas,
    render_evolution_report,
    render_filmstrip,
)
from tests.ancestral.test_multigenome_bridge import _make_synthetic_run

GENOMES = ("A", "B", "C", "D")


def _make_backbone_run(tmp_path: Path) -> Path:
    panel = Panel(
        Gene(genome, f"{genome}_{index}", "chr", index)
        for genome in GENOMES
        for index in range(1, 31)
    )
    pairs = list(itertools.combinations(GENOMES, 2))
    blocks = [
        make_block(
            panel,
            first,
            second,
            "chr",
            "chr",
            [(f"{first}_{index}", f"{second}_{index}") for index in range(1, 31)],
        )
        for first, second in pairs
    ]
    result = run_multigenome(
        panel,
        blocks,
        pairs,
        min_block_anchors=4,
        min_block_density=0.0,
        max_rounds=0,
        cut_rule="backbone",
        min_segment_columns=4,
    )
    run_dir = tmp_path / "run"
    result.write(run_dir)
    return run_dir


def test_atlas_report_is_self_contained_and_writes_companions(tmp_path: Path) -> None:
    run_dir = _make_backbone_run(tmp_path)
    out = tmp_path / "atlas.html"

    summary = render_atlas(run_dir, out)

    text = out.read_text(encoding="utf-8")
    assert "__ATLAS_DATA__" not in text
    assert "window.ATLAS =" in text
    assert summary["families"] >= 1
    assert summary["instances"] >= 1
    companion = json.loads(
        out.with_suffix(".summary.json").read_text(encoding="utf-8")
    )
    assert companion["families"] == summary["families"]
    assert companion["run_id"] == summary["run_id"]
    assert "assembly_qc" in summary
    assert summary["assembly_qc"]["status"] in ("ok", "warn", "unknown")
    assert all(
        "assembly_qc_status" in row
        and "private_breakpoint_rate" in row
        and "conserved_scatter_rate" in row
        for row in summary["per_genome"]
    )


def test_evolution_report_and_filmstrip_embed_the_payload(tmp_path: Path) -> None:
    run_dir, _ploidy = _make_synthetic_run(tmp_path)
    evolution = tmp_path / "evolution.html"

    summary = render_evolution_report(
        run_dir,
        evolution,
        ancestral_out=tmp_path / "ancestral",
        outgroup_recovery=True,
    )

    text = evolution.read_text(encoding="utf-8")
    assert "__KARYO_DATA__" not in text
    assert "window.KARYO =" in text
    assert summary["html"] == str(evolution)
    assert (tmp_path / "ancestral" / "karyotype_evolution.json").is_file()
    payload = payload_from_report(evolution)
    assert payload["root"] in payload["nodes"]
    assert len(payload["nodes"]) == summary["nodes"]

    filmstrip = tmp_path / "filmstrip.html"
    written = render_filmstrip(evolution, filmstrip)
    film_text = filmstrip.read_text(encoding="utf-8")
    assert written == filmstrip
    assert "__KARYO_DATA__" not in film_text
    assert "window.KARYO =" in film_text
    assert "Branch Intermediates" in film_text


def test_report_parser_dispatches_each_kind() -> None:
    parser = build_parser()

    atlas = parser.parse_args(
        ["report", "atlas", "--run-dir", "r", "--out", "a.html"]
    )
    assert atlas.func.__name__ == "_cmd_report_atlas"

    evolution = parser.parse_args(
        ["report", "evolution", "--run-dir", "r", "--out", "e.html"]
    )
    assert evolution.func.__name__ == "_cmd_report_evolution"
    assert evolution.skeleton == "contiguous"
    assert evolution.no_intermediates is False

    filmstrip = parser.parse_args(
        ["report", "filmstrip", "--report", "e.html", "--out", "f.html"]
    )
    assert filmstrip.func.__name__ == "_cmd_report_filmstrip"


def test_report_evolution_cli_forwards_spanning_coll_dir(monkeypatch, tmp_path: Path) -> None:
    captured = {}

    def fake_render(*args, **kwargs):
        captured.update(kwargs)
        return {}

    monkeypatch.setattr("pancake.report.render_evolution_report", fake_render)
    coll_dir = tmp_path / "coll"
    assert main([
        "report", "evolution", "--run-dir", "run", "--out", str(tmp_path / "out.html"),
        "--spanning-coll-dir", str(coll_dir), "--outgroup-recovery",
    ]) == 0
    assert captured["spanning_coll_dir"] == str(coll_dir)
    assert captured["outgroup_recovery"] is True


def test_report_atlas_cli_writes_html(tmp_path: Path) -> None:
    run_dir = _make_backbone_run(tmp_path)
    out = tmp_path / "cli_atlas.html"

    assert main(["report", "atlas", "--run-dir", str(run_dir), "--out", str(out)]) == 0

    assert out.is_file()
    assert out.with_suffix(".summary.json").is_file()


def test_evolution_report_anonymous_newick_and_display_root(tmp_path: Path) -> None:
    run_dir, _ploidy = _make_synthetic_run(tmp_path)
    evolution = tmp_path / "anon_evolution.html"
    svg_out = tmp_path / "anon_tree.svg"

    summary = render_evolution_report(
        run_dir,
        evolution,
        tree_newick="(Out,(DipA,DipB,PolyC));",
        root_node="N02",
        ancestral_out=tmp_path / "ancestral_anon",
        svg=svg_out,
    )

    payload = payload_from_report(evolution)
    assert payload["root"] == "N01"
    assert payload["display_root"] == "N02"
    assert {"N01", "N02"}.issubset(payload["nodes"])
    assert "N01" in payload["tree_newick"] and "N02" in payload["tree_newick"]
    assert summary["svg"] == str(svg_out)
    assert svg_out.is_file() and svg_out.stat().st_size > 0
    html_text = evolution.read_text(encoding="utf-8")
    assert "cladeLeavesByNode" in html_text
    assert "D.display_root" in html_text
    # Specifying root_node with default color_frame="auto" syncs color frame to root_node
    assert payload["color_frame_node"] == "N02"


def test_report_evolution_cli_forwards_contiguous_options(monkeypatch, tmp_path: Path) -> None:
    captured = {}

    def fake_render(*args, **kwargs):
        captured.update(kwargs)
        return {}

    monkeypatch.setattr("pancake.report.render_evolution_report", fake_render)
    assert main([
        "report", "evolution",
        "--run-dir", "run",
        "--out", str(tmp_path / "out.html"),
        "--min-block-columns", "30",
        "--scaffold-genomes", "H_debilis", "Galeopterus",
        "--no-scaffold-auto-detect",
        "--downweight-noisy-genomes",
        "--noisy-genome-scatter-threshold", "0.20",
    ]) == 0
    assert captured["min_block_columns"] == 30
    assert captured["min_locus_columns"] is None
    assert captured["scaffold_genomes"] == ("H_debilis", "Galeopterus")
    assert captured["scaffold_auto_detect"] is False
    assert captured["downweight_noisy_genomes"] is True
    assert captured["noisy_genome_scatter_threshold"] == 0.20

