#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Pure-CLI mainline smoke test, mainline defaults, and Hard Rule #8 guard."""

from __future__ import annotations

import argparse
import ast
import inspect
import itertools
import json
from pathlib import Path

import pytest

from pancake.adjacency.evidence import load_assembly_qc, load_chromosome_map
from pancake.ancestral import reconstruct_multigenome_karyotypes
from pancake.cli import build_parser, main
from pancake.multigenome.pipeline import run_multigenome
from pancake.report import render_evolution_report
from pancake.viz.kshist import read_ks_values
from pancake.viz.tree_film import read_event_labels, read_node_karyotypes


def _write_bed_and_blast_panel(tmp_path: Path) -> tuple[Path, Path, Path]:
    """Build a synthetic 4-genome panel with BEDs, pairwise .coll files, and rooted tree.

    Ancestral karyotype has 2 chromosomes of 40 genes each (chr1 = [A, B], chr2 = [C, D]);
    ``DipB`` carries a reciprocal translocation swapping B and D.
    """
    beds_dir = tmp_path / "beds"
    coll_dir = tmp_path / "coll"
    beds_dir.mkdir()
    coll_dir.mkdir()

    # 4 arms of 20 genes each -> 80 genes per genome
    arms = {
        "A": [f"a{i:02d}" for i in range(1, 21)],
        "B": [f"b{i:02d}" for i in range(1, 21)],
        "C": [f"c{i:02d}" for i in range(1, 21)],
        "D": [f"d{i:02d}" for i in range(1, 21)],
    }
    layouts = {
        "Out": {"chr1": arms["A"] + arms["B"], "chr2": arms["C"] + arms["D"]},
        "DipA": {"chr1": arms["A"] + arms["B"], "chr2": arms["C"] + arms["D"]},
        "DipB": {"chr1": arms["A"] + arms["D"], "chr2": arms["C"] + arms["B"]},
        "DipC": {"chr1": arms["A"] + arms["B"], "chr2": arms["C"] + arms["D"]},
    }
    gene_map: dict[str, dict[str, tuple[str, int]]] = {}
    for genome, chrs in layouts.items():
        gene_map[genome] = {}
        lines = ["chr\tgene_id\tstart\tend\tstrand\torder"]
        for chrom, gids in chrs.items():
            for order, base_gid in enumerate(gids, start=1):
                gid = f"{genome}_{base_gid}"
                start = order * 1000
                lines.append(f"{chrom}\t{gid}\t{start}\t{start + 500}\t+\t{order}")
                gene_map[genome][base_gid] = (chrom, order)
        (beds_dir / f"{genome}.bed").write_text("\n".join(lines) + "\n", encoding="utf-8")

    blast_dir = tmp_path / "blast"
    blast_dir.mkdir()
    genomes = sorted(layouts)
    for g1, g2 in itertools.combinations(genomes, 2):
        hits = []
        for base_gid in sum(arms.values(), []):
            hits.append(
                f"{g1}_{base_gid}\t{g2}_{base_gid}\t98.0\t200\t2\t0\t1\t200\t1\t200\t1e-80\t400\n"
            )
        blast_path = blast_dir / f"{g1}__{g2}.blast"
        blast_path.write_text("".join(hits), encoding="utf-8")
        rc = main(
            [
                "coll",
                "--bed",
                str(beds_dir / f"{g1}.bed"),
                "--bed2",
                str(beds_dir / f"{g2}.bed"),
                "--blast-file",
                str(blast_path),
                "--out-prefix",
                str(coll_dir / f"{g1}__{g2}"),
            ]
        )
        assert rc == 0
        assert (coll_dir / f"{g1}__{g2}.coll").is_file()

    tree_path = tmp_path / "tree.nwk"
    tree_path.write_text("(Out,(DipA,(DipB,DipC)SubBC)Ingroup)Root;\n", encoding="utf-8")
    return beds_dir, coll_dir, tree_path


def test_mainline_defaults_use_contiguous_and_backbone() -> None:
    sig_mg = inspect.signature(run_multigenome)
    assert sig_mg.parameters["cut_rule"].default == "backbone"

    sig_kar = inspect.signature(reconstruct_multigenome_karyotypes)
    assert sig_kar.parameters["skeleton"].default == "contiguous"

    sig_rep = inspect.signature(render_evolution_report)
    assert sig_rep.parameters["skeleton"].default == "contiguous"

    parser = build_parser()
    mg = parser.parse_args(["multigenome", "--beds-dir", "b", "--coll-dir", "c", "--out", "o"])
    assert mg.func.__name__ == "_cmd_multigenome"
    assert mg.cut_rule == "backbone"
    assert mg.block_filter == "orthology_quota"
    assert mg.min_segment_columns == 8

    kb = parser.parse_args(["kar-bridge", "--run-dir", "r", "--out", "o"])
    assert kb.skeleton == "contiguous"

    ev = parser.parse_args(["report", "evolution", "--run-dir", "r", "--out", "o.html"])
    assert ev.skeleton == "contiguous"


def test_cli_surface_excludes_retired_commands() -> None:
    """Obsolete CLI subcommands and legacy MSU flags are removed."""
    parser = build_parser()
    subparsers_action = next(
        a for a in parser._actions if isinstance(a, argparse._SubParsersAction)
    )
    assert set(subparsers_action.choices) == {
        "coll",
        "ks",
        "pairs",
        "diamond",
        "multigenome",
        "kar-bridge",
        "report",
        "evidence",
        "provenance",
        "sim",
        "mockblast",
        "viz",
    }

    for removed in (
        "genomes",
        "multiplicon",
        "karyotype",
        "karyoplot",
        "consistency",
        "collfilter",
        "ghm",
    ):
        with pytest.raises(SystemExit):
            parser.parse_args([removed, "--help"])

    # viz keeps only `ks` (viz film was superseded by report evolution / filmstrip)
    with pytest.raises(SystemExit):
        parser.parse_args(["viz", "film", "--out", "f.png"])
    ks_args = parser.parse_args(["viz", "ks", "--ks", "A=a.tsv", "--out", "ks.png"])
    assert ks_args.kind == "ks"

    # Legacy MSU-only flags and --catalog-dir are removed from kar-bridge and report evolution
    for bad_flag in (
        "--no-dollo-tiebreak",
        "--no-allow-partial-seeds",
        "--consolidate-ghost-msus",
        "--catalog-dir",
    ):
        extra = [bad_flag, "d"] if bad_flag == "--catalog-dir" else [bad_flag]
        with pytest.raises(SystemExit):
            parser.parse_args(["kar-bridge", "--run-dir", "r", "--out", "o", *extra])
    with pytest.raises(SystemExit):
        parser.parse_args(
            ["report", "evolution", "--run-dir", "r", "--out", "o.html", "--catalog-dir", "d"]
        )

    # Unified shared options + backward-compatible aliases work on both commands
    kb = parser.parse_args(
        [
            "kar-bridge",
            "--run-dir",
            "r",
            "--out",
            "o",
            "--tree",
            "(A,B);",
            "--min-block-columns",
            "40",
            "--min-locus-columns",
            "15",
        ]
    )
    assert kb.tree == "(A,B);"
    assert kb.min_block_columns == 40
    assert kb.min_locus_columns == 15

    ev = parser.parse_args(
        [
            "report",
            "evolution",
            "--run-dir",
            "r",
            "--out",
            "o.html",
            "--tree-newick",
            "(A,B);",
            "--min-msu-columns",
            "40",
            "--min-locus-msu-columns",
            "15",
        ]
    )
    assert ev.tree == "(A,B);"
    assert ev.min_block_columns == 40
    assert ev.min_locus_columns == 15


def test_end_to_end_pure_cli_mainline_smoke(tmp_path: Path) -> None:
    """Pure CLI path: pairs -> coll -> multigenome -> kar-bridge -> evidence -> report."""
    beds_dir, coll_dir, tree_path = _write_bed_and_blast_panel(tmp_path)

    # 1. pancake pairs
    pairs_out = tmp_path / "pairs.tsv"
    assert (
        main(
            [
                "pairs",
                "--beds-dir",
                str(beds_dir),
                "--tree",
                str(tree_path),
                "--outgroup",
                "Out",
                "--out",
                str(pairs_out),
            ]
        )
        == 0
    )
    assert pairs_out.is_file()

    # 2. pancake multigenome (auto strategy + backbone default)
    mg_dir = tmp_path / "mg_run"
    assert (
        main(
            [
                "multigenome",
                "--beds-dir",
                str(beds_dir),
                "--coll-dir",
                str(coll_dir),
                "--tree",
                str(tree_path),
                "--outgroup",
                "Out",
                "--scale",
                "6",
                "--out",
                str(mg_dir),
            ]
        )
        == 0
    )
    assert (mg_dir / "atoms.tsv").is_file()
    assert (mg_dir / "run_manifest.json").is_file()
    assert (mg_dir / "atlas_meta.json").is_file()
    assert (mg_dir / "adjacency_plain" / "extremity_transitions.tsv").is_file()
    atlas_meta = json.loads((mg_dir / "atlas_meta.json").read_text(encoding="utf-8"))
    assert atlas_meta["cut_rule"] == "backbone"
    assert atlas_meta["outgroups"] == ["Out"]

    # 3. pancake evidence (auto telomere motif inference on vertebrate-style ends)
    ev_dir = tmp_path / "evidence"
    ev_dir.mkdir()
    fa_path = tmp_path / "DipA.fa"
    body = "ACGT" * 20_000  # 80 kb
    seq = ("TTAGGG" * 12) + body + ("CCCTAA" * 12)
    fa_path.write_text(f">chr1\n{seq}\n>chr2\n{seq}\n", encoding="utf-8")
    assert (
        main(
            [
                "evidence",
                "--fasta",
                str(fa_path),
                "--bed",
                str(beds_dir / "DipA.bed"),
                "--label",
                "DipA",
                "--telomere-motif",
                "auto",
                "--no-cen-de-novo",
                "--out-prefix",
                str(ev_dir / "DipA"),
            ]
        )
        == 0
    )
    assert (ev_dir / "DipA.telomeres.bed").is_file()
    assert (ev_dir / "DipA.assembly_qc.tsv").is_file()
    qc_text = (ev_dir / "DipA.assembly_qc.tsv").read_text(encoding="utf-8")
    assert qc_text.count("\tpresent\tpresent\t") == 2

    # 4. pancake kar-bridge (default contiguous route + explicit --outgroup + --refine-nodes)
    kar_dir = tmp_path / "kar_out"
    assert (
        main(
            [
                "kar-bridge",
                "--run-dir",
                str(mg_dir),
                "--tree",
                str(tree_path),
                "--outgroup",
                "Out",
                "--min-msu-columns",
                "10",
                "--min-locus-msu-columns",
                "5",
                "--evidence-dir",
                str(ev_dir),
                "--refine-nodes",
                "Ingroup",
                "--out",
                str(kar_dir),
            ]
        )
        == 0
    )
    evo_json = json.loads((kar_dir / "karyotype_evolution.json").read_text(encoding="utf-8"))
    assert evo_json["meta"]["adjacency_mode"] == "directed"
    assert evo_json["meta"]["ref_genome_selection"]["outgroup_mode"] == "explicit"
    assert evo_json["meta"]["basal_outgroups"] == ["Out"]
    assert evo_json["meta"]["node_scoped_refinements"]["Ingroup"]["status"] == "refined"
    assert len(evo_json["nodes"]["Ingroup"]["chromosomes"]) == 2

    # 5. pancake report evolution (default contiguous route)
    rep_html = tmp_path / "evolution.html"
    assert (
        main(
            [
                "report",
                "evolution",
                "--run-dir",
                str(mg_dir),
                "--tree",
                str(tree_path),
                "--outgroup",
                "Out",
                "--min-block-columns",
                "10",
                "--min-locus-columns",
                "5",
                "--evidence-dir",
                str(ev_dir),
                "--out",
                str(rep_html),
            ]
        )
        == 0
    )
    html_text = rep_html.read_text(encoding="utf-8")
    assert "window.KARYO =" in html_text
    assert "__KARYO_DATA__" not in html_text


def test_rule8_literal_labels_preserved_across_all_table_readers(tmp_path: Path) -> None:
    """Labels '01', '1', and 'NA' must remain verbatim strings across all readers."""
    # 1. load_chromosome_map (both crosswalk formats)
    xwalk = tmp_path / "xwalk.tsv"
    xwalk.write_text(
        "genome_code\treference_chromosome\tncbi_accession\n"
        "NA\t01\t001\n"
        "NA\t1\tNA\n",
        encoding="utf-8",
    )
    cmap = load_chromosome_map(xwalk, "NA")
    assert cmap == {"001": "NA_01", "NA": "NA_1"}

    omap = tmp_path / "omap.tsv"
    omap.write_text(
        "source_chr\tcoll_chr\n"
        "01\t01\n"
        "1\t1\n"
        "NA\tNA\n",
        encoding="utf-8",
    )
    cmap2 = load_chromosome_map(omap, "Sp")
    assert cmap2 == {"01": "01", "1": "1", "NA": "NA"}

    # 2. load_assembly_qc
    qc_path = tmp_path / "qc.tsv"
    qc_path.write_text(
        "genome\tchr\tlength\tn_n_gaps\tn_n_bases\ttelomere_left\ttelomere_right\n"
        "NA\t01\t1000\t0\t0\tpresent\tunknown\n"
        "NA\t1\t2000\t1\t50\tunknown\tpresent\n"
        "NA\tNA\t3000\t0\t0\tpresent\tpresent\n",
        encoding="utf-8",
    )
    qc = load_assembly_qc(qc_path, "NA")
    assert set(qc) == {("NA", "01"), ("NA", "1"), ("NA", "NA")}
    assert qc[("NA", "01")].chromosome == "01"
    assert qc[("NA", "1")].chromosome == "1"
    assert qc[("NA", "NA")].chromosome == "NA"

    # 3. read_ks_values (literal gene IDs '01', '1', 'NA' + valid numeric Ks)
    ks_path = tmp_path / "ks.tsv"
    ks_path.write_text(
        "id1\tid2\tka_NG86\tks_NG86\n"
        "01\tNA\t0.10\t0.42\n"
        "1\t002\t0.20\tNaN\n"
        "NA\t01\t0.05\t1.25\n",
        encoding="utf-8",
    )
    vals = read_ks_values(ks_path)
    assert vals.tolist() == [0.42, 1.25]

    # 4. read_node_karyotypes & read_event_labels
    nk_path = tmp_path / "nk.tsv"
    nk_path.write_text(
        "NA\t01\t01,1,NA-\n"
        "NA\t1\t001\n"
        "01\tNA\tNA\n",
        encoding="utf-8",
    )
    nk = read_node_karyotypes(nk_path)
    assert nk["NA"]["01"] == [("01", "+"), ("1", "+"), ("NA", "-")]
    assert nk["NA"]["1"] == [("001", "+")]
    assert nk["01"]["NA"] == [("NA", "+")]

    ev_path = tmp_path / "events.tsv"
    ev_path.write_text(
        "node\tevent\tchromosomes\tposition\n"
        "NA\tInversion\t01,1,NA\t10\n"
        "01\tWGD\tNA\t0\n",
        encoding="utf-8",
    )
    ev = read_event_labels(ev_path)
    assert ev == {"NA": "01,1,NA-INV", "01": "WGD"}


def test_no_bare_pandas_read_csv_in_package() -> None:
    """Hard Rule #8 static guard: forbid bare ``pd.read_csv`` anywhere in ``pancake/``."""
    repo_root = Path(__file__).resolve().parents[1]
    pkg_root = repo_root / "pancake"
    violations: list[str] = []

    for py_path in sorted(pkg_root.rglob("*.py")):
        rel = py_path.relative_to(repo_root).as_posix()
        # pancake/coll/io.py defines read_table(), the canonical literal-text wrapper.
        if rel == "pancake/coll/io.py":
            continue
        tree = ast.parse(py_path.read_text(encoding="utf-8"), filename=rel)
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            func = node.func
            is_read_csv = (
                isinstance(func, ast.Attribute) and func.attr == "read_csv"
            ) or (isinstance(func, ast.Name) and func.id == "read_csv")
            if not is_read_csv:
                continue
            kw = {k.arg: k.value for k in node.keywords if k.arg is not None}
            has_str_dtype = (
                "dtype" in kw
                and isinstance(kw["dtype"], ast.Name)
                and kw["dtype"].id == "str"
            )
            has_no_na = (
                "keep_default_na" in kw
                and isinstance(kw["keep_default_na"], ast.Constant)
                and kw["keep_default_na"].value is False
            )
            if not (has_str_dtype and has_no_na):
                violations.append(
                    f"{rel}:{node.lineno}: read_csv() without dtype=str, keep_default_na=False"
                )

    assert violations == [], "Hard Rule #8 bare read_csv violations:\n" + "\n".join(violations)
