#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Common data contracts: normalization, ARI, block records, manifest."""

from pathlib import Path

import pytest

from pancake.contracts import (
    MarkerEnd,
    adjusted_rand_index,
    canonical_pair,
    chains_equal_modulo_inversion,
    format_run_manifest,
    locus_key,
    parse_locus_key,
    read_coll_block_records,
    reverse_chain,
    verify_run_manifest,
    write_run_manifest,
)


def test_marker_end_parse_and_flip():
    end = MarkerEnd.parse("A1:h")
    assert end == MarkerEnd("A1", "h")
    assert end.flip() == MarkerEnd("A1", "t")
    assert str(end.flip()) == "A1:t"
    with pytest.raises(ValueError):
        MarkerEnd.parse("A1:x")


def test_chain_reversal_equivalence():
    chain = [("A1", "+"), ("A2", "+"), ("A3", "-")]
    reversed_chain = reverse_chain(chain)
    assert reversed_chain == [("A3", "+"), ("A2", "-"), ("A1", "-")]
    assert chains_equal_modulo_inversion(chain, reversed_chain)
    assert not chains_equal_modulo_inversion(chain, chain[:2])


def test_canonical_pair_and_locus_keys():
    assert canonical_pair("chrB", "chrA") == ("chrA", "chrB")
    assert parse_locus_key(locus_key("Sp1", "chr1")) == ("Sp1", "chr1")


def test_ari_perfect_and_chance():
    truth = ["A", "A", "B", "B", "C", "C"]
    pred_perfect = ["F1", "F1", "F2", "F2", "F3", "F3"]
    assert adjusted_rand_index(truth, pred_perfect) == pytest.approx(1.0)
    pred_split = ["F1", "F2", "F1", "F2", "F3", "F4"]
    assert adjusted_rand_index(truth, pred_split) < 0.5
    # relabeling must not change ARI
    pred_relabel = ["X", "X", "Y", "Y", "Z", "Z"]
    assert adjusted_rand_index(truth, pred_relabel) == pytest.approx(1.0)
    with pytest.raises(ValueError):
        adjusted_rand_index(truth, truth[:3])


def test_read_coll_block_records(tmp_path):
    coll = tmp_path / "pair.coll"
    coll.write_text(
        "# Alignment 1: score=100 pvalue=0.1 N=3 chr1&chr2 plus\n"
        "a1\t1\tb1\t1\t1\n"
        "a2\t2\tb2\t2\t1\n"
        "a3\t3\tb3\t3\t1\n"
        "# Alignment 2: score=90 pvalue=0.2 N=2 chr3&chr4 minus\n"
        "c1\t1\td1\t5\t-1\n"
        "c2\t2\td2\t4\t-1\n",
        encoding="utf-8",
    )
    blocks = read_coll_block_records(coll, "SpA", "SpB")
    assert len(blocks) == 2
    assert blocks[0].block_id.startswith("SpA:SpB:")
    assert blocks[0].source_index == 1
    assert blocks[0].chr1 == "chr1" and blocks[0].chr2 == "chr2"
    assert blocks[0].direction == "plus"
    assert blocks[0].anchors == [("a1", "b1"), ("a2", "b2"), ("a3", "b3")]
    assert blocks[0].evidence is not None
    assert blocks[0].evidence.block_id == "A1"
    assert blocks[1].direction == "minus"
    assert blocks[1].n_anchors == 2


def test_run_manifest_records_digests(tmp_path):
    inp = tmp_path / "in.coll"
    inp.write_text("# Alignment 1: score=1 pvalue=1 N=1 a&b plus\nx\t1\ty\t1\t1\n")
    out = tmp_path / "manifest.json"
    write_run_manifest(
        out,
        command="test",
        params={"k": 1},
        inputs=[inp],
        outputs=[tmp_path / "o.tsv"],
    )
    text = out.read_text()
    assert "sha256" in text
    assert "pancake_version" in text
    import json

    manifest = json.loads(text)
    assert manifest["inputs"][0]["path"] == str(inp)
    assert len(manifest["inputs"][0]["sha256"]) == 64


def test_run_manifest_detail_and_text_rendering(tmp_path):
    inp = tmp_path / "in.tsv"
    inp.write_text("a\tb\n1\t2\n", encoding="utf-8")
    out = tmp_path / "out.tsv"
    out.write_text("family\tgenes\nF1\t10\nF2\t20\n", encoding="utf-8")
    manifest_path = tmp_path / "run.manifest.json"
    write_run_manifest(
        manifest_path,
        command="pancake family",
        params={"seed": 42},
        inputs=[inp],
        outputs=[out],
    )
    import json

    manifest = json.loads(manifest_path.read_text())
    assert manifest["schema_version"] == 2
    assert len(manifest["run_id"]) == 64
    assert manifest["inputs"][0]["bytes"] == inp.stat().st_size
    assert manifest["outputs"] == [str(out)]
    assert manifest["output_files"][0]["rows"] == 2
    assert manifest["output_files"][0]["columns"] == ["family", "genes"]
    assert len(manifest["output_files"][0]["sha256"]) == 64
    assert manifest["git"]["commit"] is None or len(manifest["git"]["commit"]) >= 7
    assert "python" in manifest["runtime"]
    assert manifest["seeds"] == {"seed": 42}
    text = format_run_manifest(manifest)
    assert "PANCAKE run manifest" in text
    assert "run_id:" in text
    assert "columns: family, genes" in text
    assert "{" not in text and "}" not in text
    assert verify_run_manifest(manifest) == []
    out.write_text("family\tgenes\nF1\t99\n", encoding="utf-8")
    assert verify_run_manifest(manifest)


def test_provenance_cli_prints_plain_text(tmp_path, capsys):
    from pancake.cli import main

    inp = tmp_path / "in.tsv"
    inp.write_text("a\tb\n1\t2\n", encoding="utf-8")
    manifest_path = tmp_path / "run.manifest.json"
    write_run_manifest(
        manifest_path,
        command="pancake test",
        params={"seed": 7},
        inputs=[inp],
        outputs=[],
    )
    assert main(["provenance", str(manifest_path)]) == 0
    out = capsys.readouterr().out
    assert "PANCAKE run manifest" in out
    assert "command: pancake test" in out
    assert "{" not in out and "}" not in out


def test_no_path_dependency_in_stable_ids(tmp_path):
    """Block ids derive from normalized content, not source order."""
    coll = tmp_path / "x.coll"
    coll.write_text(
        "# Alignment 1: score=1 pvalue=1 N=1 a&b plus\nx\t1\ty\t1\t1\n"
        "# Alignment 2: score=1 pvalue=1 N=1 a&b plus\nx2\t2\ty2\t2\t1\n"
    )
    blocks = read_coll_block_records(coll, "G1", "G2")
    assert len({b.block_id for b in blocks}) == 2
    assert [b.source_index for b in blocks] == [1, 2]
    assert all(b.block_id.startswith("G1:G2:") for b in blocks)
    assert Path(str(coll)).name in blocks[0].evidence.source


def test_ari_degenerate_single_cluster():
    assert adjusted_rand_index(["A", "A", "A"], ["F", "F", "F"]) == 1.0


def test_marker_end_rejects_invalid_constructor():
    with pytest.raises(ValueError):
        MarkerEnd("A1", "x")


def test_block_id_uses_normalized_content_not_file_order(tmp_path):
    forward = tmp_path / "forward.coll"
    forward.write_text(
        "# Alignment 7: score=1 pvalue=1 N=2 chr1&chr2 plus\n"
        "a2\t2\tb2\t2\t1\n"
        "a1\t1\tb1\t1\t1\n"
    )
    transposed = tmp_path / "transposed.coll"
    transposed.write_text(
        "# Alignment 1: score=1 pvalue=1 N=2 chr2&chr1 plus\n"
        "b1\t1\ta1\t1\t1\n"
        "b2\t2\ta2\t2\t1\n"
    )
    left = read_coll_block_records(forward, "G1", "G2")[0]
    right = read_coll_block_records(transposed, "G2", "G1")[0]
    assert left.block_id == right.block_id
    assert left.source_index == 7 and right.source_index == 1


def test_multigenome_manifest_tamper_detection_and_complete_provenance(
    tmp_path: Path, capsys
) -> None:
    """provenance --verify catches tampered multigenome outputs,
    records BED/.blockinfo/git/runtime, and works on legacy dict-valued outputs."""
    import json
    from pancake.cli import main
    from pancake.multigenome.model import Gene, Panel, read_coll
    from pancake.multigenome.pipeline import run_multigenome

    beds_dir = tmp_path / "beds"
    coll_dir = tmp_path / "coll"
    beds_dir.mkdir()
    coll_dir.mkdir()

    bed_paths: dict[str, Path] = {}
    genes: list[Gene] = []
    for g in ("A", "B", "C"):
        bp = beds_dir / f"{g}.bed"
        rows = [f"chr1\t{g}_g{i}\t{i * 100}\t{i * 100 + 50}\t+\t{i}\n" for i in range(1, 21)]
        bp.write_text("".join(rows), encoding="utf-8")
        bed_paths[g] = bp
        for i in range(1, 21):
            genes.append(Gene(g, f"{g}_g{i}", "chr1", i))
    panel = Panel(genes, bed_sources=bed_paths)

    blocks = []
    pairs = [("A", "B"), ("A", "C"), ("B", "C")]
    for g1, g2 in pairs:
        cp = coll_dir / f"{g1}__{g2}.coll"
        bi = coll_dir / f"{g1}__{g2}.blockinfo"
        lines = [f"# Alignment 1: score=900 pvalue=1e-10 N=20 chr1&chr1 plus\n"]
        lines.extend(f"{g1}_g{i}\t{i}\t{g2}_g{i}\t{i}\t1\n" for i in range(1, 21))
        cp.write_text("".join(lines), encoding="utf-8")
        bi.write_text(
            "alignment\thomo1\thomo2\thomo3\thomo4\thomo5\ttandem_ratio\n"
            "1\t0.95\t1.0\t1.0\t1.0\t1.0\t0.0\n",
            encoding="utf-8",
        )
        blocks.extend(read_coll(cp, g1, g2, panel))

    mg_dir = tmp_path / "mg_out"
    run_multigenome(
        panel,
        blocks,
        pairs,
        max_rounds=0,
        use_ks=False,
        outdir=mg_dir,
    )
    mpath = mg_dir / "run_manifest.json"
    manifest = json.loads(mpath.read_text(encoding="utf-8"))

    # Complete provenance: BEDs, .coll, .blockinfo, git, runtime, output_files
    recorded_inputs = {Path(r["path"]).name for r in manifest["inputs"]}
    assert {"A.bed", "B.bed", "C.bed", "A__B.coll", "A__B.blockinfo"} <= recorded_inputs
    assert "git" in manifest and "runtime" in manifest and "python" in manifest["runtime"]
    assert manifest["output_files"] == manifest["outputs"]
    assert verify_run_manifest(manifest, base_dir=mg_dir) == []

    # CLI verify passes and reports >0 matched outputs
    assert main(["provenance", str(mpath), "--verify"]) == 0
    cli_ok = capsys.readouterr().out
    assert "verification: OK" in cli_ok
    assert "0 outputs matched" not in cli_ok

    # Tampering with atoms.tsv MUST fail verification (both API and CLI)
    atoms_p = mg_dir / "atoms.tsv"
    atoms_p.write_text(atoms_p.read_text(encoding="utf-8") + "# tampered\n", encoding="utf-8")
    issues = verify_run_manifest(manifest, base_dir=mg_dir)
    assert any("atoms.tsv" in msg and "sha256 mismatch" in msg for msg in issues)
    assert main(["provenance", str(mpath), "--verify"]) == 1
    assert "verification: FAILED" in capsys.readouterr().out

    # Legacy multigenome manifest (only dict-valued `outputs`, no `output_files`) MUST also catch tampering!
    legacy_manifest = dict(manifest)
    legacy_manifest.pop("output_files", None)
    legacy_issues = verify_run_manifest(legacy_manifest, base_dir=mg_dir)
    assert any("atoms.tsv" in msg and "sha256 mismatch" in msg for msg in legacy_issues)


def test_contiguous_run_id_changes_with_tree_and_min_block_columns(tmp_path: Path) -> None:
    """contiguous reconstruction derives its own run_id instead of
    copying upstream multigenome run_id verbatim."""
    import json
    from pancake.ancestral.contiguous import KaryotypeConfig, reconstruct_contiguous_karyotypes
    from pancake.multigenome.model import Gene, Panel, make_block
    from pancake.multigenome.pipeline import run_multigenome

    genomes = ("A", "B", "C", "D")
    panel = Panel(
        Gene(g, f"{g}_g{i}", "c1", i) for g in genomes for i in range(1, 31)
    )
    pairs = [(a, b) for idx, a in enumerate(genomes) for b in genomes[idx + 1 :]]
    blocks = [
        make_block(
            panel,
            a,
            b,
            "c1",
            "c1",
            [(f"{a}_g{i}", f"{b}_g{i}") for i in range(1, 31)],
            score=900.0,
            pvalue=1e-10,
            homo_scores=(0.95, 1.0, 1.0, 1.0, 1.0),
        )
        for a, b in pairs
    ]
    mg_dir = tmp_path / "mg"
    run_multigenome(panel, blocks, pairs, max_rounds=0, use_ks=False, outdir=mg_dir)
    upstream_id = json.loads((mg_dir / "run_manifest.json").read_text(encoding="utf-8"))["run_id"]

    t1 = "((A,B),(C,D));"
    t2 = "((A,C),(B,D));"
    r1a = reconstruct_contiguous_karyotypes(
        mg_dir, tree_newick=t1, config=KaryotypeConfig(min_block_columns=10)
    )
    r1b = reconstruct_contiguous_karyotypes(
        mg_dir, tree_newick=t1, config=KaryotypeConfig(min_block_columns=10)
    )
    r_diff_tree = reconstruct_contiguous_karyotypes(
        mg_dir, tree_newick=t2, config=KaryotypeConfig(min_block_columns=10)
    )
    r_diff_mbc = reconstruct_contiguous_karyotypes(
        mg_dir, tree_newick=t1, config=KaryotypeConfig(min_block_columns=15)
    )

    assert r1a.run_id == r1b.run_id
    assert r1a.run_id != upstream_id
    assert r1a.meta["upstream_run_id"] == upstream_id
    assert r1a.run_id != r_diff_tree.run_id
    assert r1a.run_id != r_diff_mbc.run_id
    assert r_diff_tree.run_id != r_diff_mbc.run_id

    evidence1 = tmp_path / "evidence1"
    evidence2 = tmp_path / "evidence2"
    evidence_copy = tmp_path / "evidence_copy"
    spanning1 = tmp_path / "spanning1"
    spanning2 = tmp_path / "spanning2"
    for directory in (evidence1, evidence2, evidence_copy, spanning1, spanning2):
        directory.mkdir()
    (evidence1 / "note.txt").write_text("same evidence\n", encoding="utf-8")
    (evidence_copy / "note.txt").write_text("same evidence\n", encoding="utf-8")
    (evidence2 / "note.txt").write_text("different evidence\n", encoding="utf-8")
    (spanning1 / "note.txt").write_text("same spanning\n", encoding="utf-8")
    (spanning2 / "note.txt").write_text("different spanning\n", encoding="utf-8")
    kwargs = dict(tree_newick=t1, config=KaryotypeConfig(min_block_columns=10))
    r_ev1 = reconstruct_contiguous_karyotypes(
        mg_dir, evidence_dir=evidence1, spanning_coll_dir=spanning1, **kwargs
    )
    r_ev_copy = reconstruct_contiguous_karyotypes(
        mg_dir, evidence_dir=evidence_copy, spanning_coll_dir=spanning1, **kwargs
    )
    r_ev2 = reconstruct_contiguous_karyotypes(
        mg_dir, evidence_dir=evidence2, spanning_coll_dir=spanning1, **kwargs
    )
    r_span2 = reconstruct_contiguous_karyotypes(
        mg_dir, evidence_dir=evidence1, spanning_coll_dir=spanning2, **kwargs
    )
    assert r_ev1.run_id == r_ev_copy.run_id
    assert r_ev1.run_id != r_ev2.run_id
    assert r_ev1.run_id != r_span2.run_id
    assert r_ev1.meta["input_provenance"]["evidence"]["n_files"] == 1
    assert r_ev1.meta["input_provenance"]["spanning"]["n_files"] == 1
