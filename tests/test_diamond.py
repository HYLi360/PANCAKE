#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Unit tests for the Arch-A balanced target-batched 4-col DIAMOND runner."""

from __future__ import annotations

import gzip
import json
import shutil
import stat
import sys
from pathlib import Path

import pandas as pd
import pytest

from pancake.coll.io import blast_from_tsv
from pancake.diamond import (
    DiamondConfig,
    build_diamond_blastp_cmd,
    demux_four_col_stream,
    plan_target_batches,
    run_diamond_pairs,
    validate_diamond_flags,
)


def _write_fasta(path: Path, seqs: list[tuple[str, str]], *, gz: bool = False) -> Path:
    lines = []
    for name, seq in seqs:
        lines.append(f">{name} description\n{seq}\n")
    content = "".join(lines)
    if gz:
        with gzip.open(path, "wt", encoding="utf-8") as fh:
            fh.write(content)
    else:
        path.write_text(content, encoding="utf-8")
    return path


def _make_fake_diamond(
    tmp_path: Path,
    record_file: Path,
    *,
    fail_target: str | None = None,
    version_str: str = "diamond version 2.1.9",
    name: str = "fake_diamond.py",
) -> Path:
    """Create a tiny Python-backed fake ``diamond`` executable for deterministic testing."""
    script = tmp_path / name
    script.write_text(
        f"""#!{sys.executable}
import json, os, sys
from pathlib import Path

args = sys.argv[1:]
sub = args[0] if args else ""
if sub == "version":
    sys.stdout.write({version_str!r} + "\\n")
    sys.exit(0)

rec_path = Path({str(record_file)!r})
rec_path.parent.mkdir(parents=True, exist_ok=True)
with rec_path.open("a", encoding="utf-8") as fh:
    fh.write(json.dumps(args) + "\\n")

if sub == "makedb":
    in_fa = Path(args[args.index("--in") + 1])
    db_pref = Path(args[args.index("-d") + 1])
    # Store target sequence headers inside the .dmnd file so blastp can read them
    ids = [line[1:].strip().split()[0] for line in in_fa.read_text(encoding="utf-8").splitlines() if line.startswith(">")]
    Path(str(db_pref) + ".dmnd").write_text("\\n".join(ids) + "\\n", encoding="utf-8")
    sys.exit(0)

if sub == "blastp":
    db_file = Path(args[args.index("-d") + 1])
    q_file = Path(args[args.index("-q") + 1])
    t_ids = [line.strip() for line in db_file.read_text(encoding="utf-8").splitlines() if line.strip()]
    q_ids = [line[1:].strip().split()[0] for line in q_file.read_text(encoding="utf-8").splitlines() if line.startswith(">")]
    no_self = "--no-self-hits" in args
    fail_t = {fail_target!r}
    f_idx = args.index("-f")
    # Collect columns after "-f 6" up to next flag
    cols = []
    for tok in args[f_idx + 2:]:
        if tok.startswith("-"):
            break
        cols.append(tok)
    minimal = len(cols) == 4
    if fail_t is not None and t_ids and t_ids[0].startswith(fail_t + "|"):
        # Emit partial line before failing to test atomic rollback!
        sys.stdout.write(f"{{q_ids[0]}}\\t{{t_ids[0]}}\\t1e-20\\t123.4\\n")
        sys.stdout.flush()
        sys.stderr.write("simulated blastp failure\\n")
        sys.exit(2)
    for q in q_ids:
        for t in t_ids:
            if no_self and q == t:
                continue
            if minimal:
                sys.stdout.write(f"{{q}}\\t{{t}}\\t1e-30\\t250.5\\n")
            else:
                sys.stdout.write(f"{{q}}\\t{{t}}\\t99.0\\t100\\t1\\t0\\t1\\t100\\t1\\t100\\t1e-30\\t250.5\\n")
    sys.exit(0)

sys.stderr.write(f"unknown subcommand: {{sub}}\\n")
sys.exit(1)
""",
        encoding="utf-8",
    )
    script.chmod(script.stat().st_mode | stat.S_IEXEC)
    return script


def test_target_batch_grouping_and_lpt_load_balancing() -> None:
    pairs = [
        ("A", "B"),
        ("A", "C"),
        ("B", "C"),
        ("A", "D"),
        ("B", "D"),
        ("C", "D"),
        ("D", "D"),
    ]
    protein_counts = {"A": 5_000, "B": 10_000, "C": 20_000, "D": 30_000}

    # orientation="target": grouped strictly by B for (A, B) with A <= B
    cfg_target = DiamondConfig(orientation="target", workers=2, threads_per_worker=4)
    batches, workers, per_t = plan_target_batches(pairs, protein_counts, config=cfg_target)
    assert workers == 2
    assert per_t == 4
    # Target D has queries (A, B, C, D) -> 65,000 query proteins (heaviest, starts first!)
    # Target C has queries (A, B) -> 15,000 query proteins
    # Target B has query (A,) -> 5,000 query proteins
    assert [b.target for b in batches] == ["D", "C", "B"]
    assert batches[0].queries == ("A", "B", "C", "D")
    assert batches[0].query_protein_count == 65_000
    assert batches[1].queries == ("A", "B")
    assert batches[1].query_protein_count == 15_000
    assert batches[2].queries == ("A",)
    assert batches[2].query_protein_count == 5_000
    # LPT bin-packing: D -> slot 0 (65k), C -> slot 1 (15k), B -> slot 1 (20k)
    assert [b.worker_slot for b in batches] == [0, 1, 1]

    # orientation="balanced": spreads load across more targets
    cfg_bal = DiamondConfig(orientation="balanced", workers=2, threads_per_worker=4)
    bal_batches, _, _ = plan_target_batches(pairs, protein_counts, config=cfg_bal)
    # Still sorted strictly descending by query_protein_count (LPT)
    q_loads = [b.query_protein_count for b in bal_batches]
    assert q_loads == sorted(q_loads, reverse=True)
    # Every original pair is covered exactly once
    covered = sorted(p for b in bal_batches for p in b.pairs)
    assert covered == sorted(pairs)
    # Balanced max single-target load must be strictly lower than unbalanced upper-tri (65k)
    assert max(q_loads) < 65_000


def test_demux_four_col_stream_matches_blast_from_tsv_identically(tmp_path: Path) -> None:
    stream_lines = [
        "01|sp|P10001|HUMAN\tNA|gene_1\t1e-45\t312.5\n",
        "01|gene_2\tNA|gene_2\t2.5e-12\t88.0\n",
        "B|gene_b1\tNA|gene_1\t0.0\t500.0\n",
    ]
    counts = demux_four_col_stream(
        stream_lines,
        tmp_path / "demux",
        target="NA",
        queries=["01", "B"],
        minimal_outfmt=True,
    )
    assert counts == {("01", "NA"): 2, ("B", "NA"): 1}

    # Compare against equivalent native 12-column BLAST TSV using frozen blast_from_tsv!
    native_12col = tmp_path / "native_01__NA.tsv"
    native_12col.write_text(
        "sp|P10001|HUMAN\tgene_1\t98.5\t150\t2\t0\t1\t150\t1\t150\t1e-45\t312.5\n"
        "gene_2\tgene_2\t85.0\t90\t10\t1\t5\t95\t3\t93\t2.5e-12\t88.0\n",
        encoding="utf-8",
    )
    df_demux = blast_from_tsv(tmp_path / "demux" / "01__NA.tsv")
    df_native = blast_from_tsv(native_12col)
    pd.testing.assert_frame_equal(df_demux, df_native)

    df_b = blast_from_tsv(tmp_path / "demux" / "B__NA.tsv")
    assert df_b.to_dict(orient="records") == [
        {"gene1": "gene_b1", "gene2": "gene_1", "bitscore": 500.0, "evalue": 0.0}
    ]


def test_demux_atomic_rollback_on_failure(tmp_path: Path) -> None:
    def _boom() -> None:
        raise RuntimeError("simulated non-zero exit")

    with pytest.raises(RuntimeError, match="simulated non-zero exit"):
        demux_four_col_stream(
            ["A|g1\tB|g2\t1e-10\t100.0\n"],
            tmp_path / "out",
            target="B",
            queries=["A"],
            verify_before_commit=_boom,
        )
    # Neither final file nor .tmp leftover should exist
    assert list((tmp_path / "out").iterdir()) == []


def test_wgd_auto_k10_and_presets() -> None:
    # Default diploid fast -> k=5
    cfg_dip = DiamondConfig(preset="fast")
    assert cfg_dip.resolve_max_target_seqs(target="Hsa", queries=("Mmu",)) == 5

    # Global has_wgd=True -> auto k=10
    cfg_wgd = DiamondConfig(preset="fast", has_wgd=True)
    assert cfg_wgd.resolve_max_target_seqs(target="Oryza", queries=("Zea",)) == 10

    # Per-genome wgd_genomes -> auto k=10 only on batches touching WGD genome
    cfg_partial = DiamondConfig(preset="fast", wgd_genomes=("Zea",))
    assert cfg_partial.resolve_max_target_seqs(target="Oryza", queries=("Sorghum",)) == 5
    assert cfg_partial.resolve_max_target_seqs(target="Oryza", queries=("Zea",)) == 10
    assert cfg_partial.resolve_max_target_seqs(target="Zea", queries=("Sorghum",)) == 10

    # mid-sensitive and sensitive default to k=10
    assert DiamondConfig(preset="mid-sensitive").resolve_max_target_seqs() == 10
    assert DiamondConfig(preset="sensitive").resolve_max_target_seqs() == 10

    # Explicit override always wins
    assert DiamondConfig(preset="fast", has_wgd=True, max_target_seqs=7).resolve_max_target_seqs() == 7


@pytest.mark.parametrize(
    "bad_args,match",
    [
        (("--iterate",), "--iterate"),
        (("--masking", "none"), "--masking none"),
        (("--masking", "0"), "--masking none"),
        (("--masking=none",), "--masking none"),
        (("--top", "50"), "--top"),
        (("--top=25",), "--top"),
        (("--faster",), "--faster"),
        (("-f", "6"), "-f/--outfmt"),
        (("--outfmt=6",), "-f/--outfmt"),
    ],
)
def test_anti_patterns_are_explicitly_rejected(bad_args: tuple[str, ...], match: str) -> None:
    with pytest.raises(ValueError, match=match):
        validate_diamond_flags(bad_args)
    with pytest.raises(ValueError, match=match):
        DiamondConfig(extra_args=bad_args)


def test_unknown_preset_rejected() -> None:
    with pytest.raises(ValueError, match="unknown DIAMOND preset"):
        DiamondConfig(preset="faster")


def test_run_diamond_pairs_mocked_resumable_and_atomic(tmp_path: Path) -> None:
    prot_dir = tmp_path / "prots"
    prot_dir.mkdir()
    proteins = {
        "01": _write_fasta(prot_dir / "01.faa", [("p1", "MKTAYIAKQRQ"), ("p2", "GVLSLVAVAL")]),
        "NA": _write_fasta(
            prot_dir / "NA.faa.gz",
            [("sp|Q1|NA", "MKTAYIAKQRQ"), ("n2", "GVLSLVAVAL"), ("n3", "ACDEFGHIKL")],
            gz=True,
        ),
        "Zea": _write_fasta(prot_dir / "Zea.faa", [("z1", "MKTAYIAKQRQ")]),
    }
    pairs = [("01", "NA"), ("01", "Zea"), ("NA", "Zea"), ("Zea", "Zea")]
    out_dir = tmp_path / "blast_out"
    out_dir.mkdir()

    # Pre-populate an UNVERIFIED pre-existing pair (no cache manifest -> MUST be invalidated & re-run!)
    # and an empty pair (also re-run).
    pre_existing = "p1\tsp|Q1|NA\t0\t0\t0\t0\t0\t0\t0\t0\t1e-99\t999.0\n"
    (out_dir / "01__NA.tsv").write_text(pre_existing, encoding="utf-8")
    (out_dir / "01__Zea.tsv").write_text("", encoding="utf-8")

    rec_file = tmp_path / "invocations.jsonl"
    fake_bin = _make_fake_diamond(tmp_path, rec_file)
    cfg = DiamondConfig(
        preset="fast",
        wgd_genomes=("Zea",),
        workers=2,
        threads_per_worker=2,
        tmpdir=tmp_path / "local_tmp",
        diamond_bin=str(fake_bin),
    )

    res = run_diamond_pairs(proteins, pairs, out_dir, config=cfg, log_dir=tmp_path / "logs")
    assert res.skipped_pairs == ()
    assert res.executed_pairs == (("01", "NA"), ("01", "Zea"), ("NA", "Zea"), ("Zea", "Zea"))
    assert res.cache_invalidated_pairs["01__NA"] == "missing_cache_manifest"
    assert res.cache_invalidated_pairs["01__Zea"] == "missing_cache_manifest"
    # Summary records evalue, version, and input FASTA hashes.
    summary = res.to_dict()
    assert summary["evalue"] == 1e-5
    assert summary["diamond_version"] == "diamond version 2.1.9"
    assert set(summary["input_fasta_sha256"]) == {"01", "NA", "Zea"}
    # All executed pairs written atomically and readable by frozen blast_from_tsv
    df_01_zea = blast_from_tsv(out_dir / "01__Zea.tsv")
    assert len(df_01_zea) == 2
    df_na_zea = blast_from_tsv(out_dir / "NA__Zea.tsv")
    assert "sp|Q1|NA" in set(df_na_zea["gene1"])
    # Self-pair Zea__Zea had 1 protein with --no-self-hits -> 0 hits, verified empty file created
    assert (out_dir / "Zea__Zea.tsv").is_file()
    assert res.pair_hit_counts[("Zea", "Zea")] == 0

    # Verify exact DIAMOND CLI flags recorded
    invocations = [json.loads(line) for line in rec_file.read_text(encoding="utf-8").splitlines()]
    blast_cmds = [cmd for cmd in invocations if cmd[0] == "blastp"]
    assert len(blast_cmds) >= 1
    zea_cmds = [c for c in blast_cmds if any(tok.endswith(".dmnd") for tok in c)]
    assert any(
        c[c.index("-f") : c.index("-f") + 6] == ["-f", "6", "qseqid", "sseqid", "evalue", "bitscore"]
        and "--fast" in c
        and c[c.index("--index-chunks") + 1] == "1"
        and c[c.index("--comp-based-stats") + 1] == "0"
        and "--no-self-hits" in c
        for c in zea_cmds
    )
    assert any(c[c.index("-k") + 1] == "10" for c in zea_cmds)

    # Second run with identical inputs + config skips EVERY pair (including verified 0-hit Zea__Zea!)
    rec_count_before = len(invocations)
    res2 = run_diamond_pairs(proteins, pairs, out_dir, config=cfg)
    assert res2.skipped_pairs == tuple(sorted(pairs))
    assert res2.executed_pairs == ()
    assert res2.cache_invalidated_pairs == {}
    assert len(rec_file.read_text(encoding="utf-8").splitlines()) == rec_count_before


def test_run_diamond_pairs_failure_leaves_no_partial_output(tmp_path: Path) -> None:
    prot_dir = tmp_path / "prots"
    prot_dir.mkdir()
    proteins = {
        "A": _write_fasta(prot_dir / "A.faa", [("a1", "MKTAYIAKQRQ")]),
        "B": _write_fasta(prot_dir / "B.faa", [("b1", "MKTAYIAKQRQ")]),
    }
    rec_file = tmp_path / "fail_invocations.jsonl"
    fake_bin = _make_fake_diamond(tmp_path, rec_file, fail_target="B")
    out_dir = tmp_path / "out"
    cfg = DiamondConfig(diamond_bin=str(fake_bin), workers=1, threads_per_worker=1)

    with pytest.raises(RuntimeError, match="diamond blastp failed"):
        run_diamond_pairs(proteins, [("A", "B")], out_dir, config=cfg)
    assert list(out_dir.iterdir()) == []


def test_build_diamond_blastp_cmd_flags(tmp_path: Path) -> None:
    cfg = DiamondConfig(preset="mid-sensitive", has_wgd=True, evalue=1e-6)
    batches, _, per_t = plan_target_batches([("A", "B")], {"A": 10, "B": 10}, config=cfg)
    cmd = build_diamond_blastp_cmd(
        db_path=tmp_path / "B.dmnd",
        query_fasta=tmp_path / "q.faa",
        batch=batches[0],
        threads_per_worker=per_t,
        tmpdir=tmp_path,
        config=cfg,
    )
    assert "--mid-sensitive" in cmd
    assert cmd[cmd.index("-k") + 1] == "10"
    assert cmd[cmd.index("-e") + 1] == "1e-06"
    assert "--index-chunks" in cmd
    assert "--comp-based-stats" in cmd
    assert "--no-self-hits" in cmd


@pytest.mark.skipif(shutil.which("diamond") is None, reason="diamond binary not installed")
def test_live_diamond_arch_a_smoke(tmp_path: Path) -> None:
    """Real DIAMOND v2 smoke test verifying 4-col demux -> frozen blast_from_tsv."""
    seq1 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQQIAAALEHHHHHH"
    seq2 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQQIAAALEAAAAAA"
    prot_dir = tmp_path / "prots"
    prot_dir.mkdir()
    proteins = {
        "G1": _write_fasta(prot_dir / "G1.faa", [("g1_a", seq1), ("g1_b", seq2)]),
        "G2": _write_fasta(prot_dir / "G2.faa", [("g2_a", seq1), ("g2_b", seq2)]),
    }
    out_dir = tmp_path / "blast"
    cfg = DiamondConfig(preset="fast", threads=2, workers=1, threads_per_worker=2)
    res = run_diamond_pairs(
        proteins,
        [("G1", "G2"), ("G2", "G2")],
        out_dir,
        config=cfg,
    )
    assert res.executed_pairs == (("G1", "G2"), ("G2", "G2"))
    df_cross = blast_from_tsv(out_dir / "G1__G2.tsv")
    assert len(df_cross) >= 2
    assert set(df_cross["gene1"]) == {"g1_a", "g1_b"}
    # Self-pair with --no-self-hits must NOT contain trivial self-diagonal hits
    df_self = blast_from_tsv(out_dir / "G2__G2.tsv")
    assert all(r.gene1 != r.gene2 for r in df_self.itertuples())


def test_cli_diamond_dry_run_and_help(tmp_path: Path) -> None:
    from pancake.cli import build_parser, main as cli_main

    parser = build_parser()
    # Verify both new subcommands are registered cleanly
    sub_actions = [a for a in parser._actions if hasattr(a, "choices") and isinstance(a.choices, dict)]
    choices = sub_actions[0].choices
    assert "pairs" in choices
    assert "diamond" in choices

    prot_dir = tmp_path / "prots"
    prot_dir.mkdir()
    _write_fasta(prot_dir / "A.faa", [("a1", "MKTAYIAKQRQ"), ("a2", "GVLSLVAVAL")])
    _write_fasta(prot_dir / "B.faa", [("b1", "MKTAYIAKQRQ")])
    _write_fasta(prot_dir / "Zea.faa", [("z1", "MKTAYIAKQRQ"), ("z2", "ACDEFGHIKL"), ("z3", "MNPQRSTVWY")])

    pairs_tsv = tmp_path / "pairs.tsv"
    pairs_tsv.write_text("genome1\tgenome2\nA\tB\nA\tZea\nB\tZea\nZea\tZea\n", encoding="utf-8")
    manifest_json = tmp_path / "dry_manifest.json"

    rc = cli_main(
        [
            "-t",
            "8",
            "diamond",
            "--proteins-dir",
            str(prot_dir),
            "--pairs",
            str(pairs_tsv),
            "--out-dir",
            str(tmp_path / "blast"),
            "--wgd-genome",
            "Zea",
            "--dry-run",
            "--manifest",
            str(manifest_json),
        ]
    )
    assert rc == 0
    payload = json.loads(manifest_json.read_text(encoding="utf-8"))
    assert payload["dry_run"] is True
    assert payload["n_pairs"] == 4
    by_t = {b["target"]: b for b in payload["batches"]}
    assert by_t["Zea"]["max_target_seqs"] == 10
    assert by_t["B"]["max_target_seqs"] == 5


def test_balanced_orientation_preserves_canonical_column_order(tmp_path: Path) -> None:
    """Under orientation='balanced', {A}__{B}.tsv must always have gene1 in A and gene2 in B."""
    # 1. Direct demux_four_col_stream test with query > target (both 4-col and 12-col)
    demux_4 = tmp_path / "demux_4col"
    counts_4 = demux_four_col_stream(
        ["Zebra|z_gene1\tAlpha|a_gene1\t1e-25\t210.0\n"],
        demux_4,
        target="Alpha",
        queries=["Zebra"],
        minimal_outfmt=True,
    )
    assert counts_4 == {("Alpha", "Zebra"): 1}
    df_4 = blast_from_tsv(demux_4 / "Alpha__Zebra.tsv")
    assert df_4.to_dict(orient="records") == [
        {"gene1": "a_gene1", "gene2": "z_gene1", "bitscore": 210.0, "evalue": 1e-25}
    ]

    demux_12 = tmp_path / "demux_12col"
    demux_four_col_stream(
        ["Zebra|z_gene1\tAlpha|a_gene1\t95.0\t120\t4\t1\t10\t130\t200\t320\t1e-25\t210.0\n"],
        demux_12,
        target="Alpha",
        queries=["Zebra"],
        minimal_outfmt=False,
    )
    raw_12 = (demux_12 / "Alpha__Zebra.tsv").read_text(encoding="utf-8").strip().split("\t")
    assert raw_12 == [
        "a_gene1", "z_gene1", "95.0", "120", "4", "1", "200", "320", "10", "130", "1e-25", "210.0"
    ]

    # 2. End-to-end balanced run_diamond_pairs across 4 genomes (guarantees flipped pairs!)
    prot_dir = tmp_path / "prots"
    prot_dir.mkdir()
    genome_genes = {
        "A": ["A_g1", "A_g2"],
        "B": ["B_g1", "B_g2"],
        "C": ["C_g1", "C_g2"],
        "D": ["D_g1", "D_g2"],
    }
    proteins = {
        g: _write_fasta(prot_dir / f"{g}.faa", [(gid, "MKTAYIAKQRQ") for gid in gids])
        for g, gids in genome_genes.items()
    }
    pairs = [("A", "B"), ("A", "C"), ("A", "D"), ("B", "C"), ("B", "D"), ("C", "D")]
    fake_bin = _make_fake_diamond(tmp_path, tmp_path / "bal_invocations.jsonl")
    out_dir = tmp_path / "blast_balanced"
    cfg = DiamondConfig(
        orientation="balanced",
        workers=2,
        threads_per_worker=1,
        diamond_bin=str(fake_bin),
    )
    res = run_diamond_pairs(proteins, pairs, out_dir, config=cfg)
    # Confirm balanced mode actually oriented at least one pair with query > target
    assert any(q > b.target for b in res.batches for q in b.queries)
    for a, b in pairs:
        df = blast_from_tsv(out_dir / f"{a}__{b}.tsv")
        assert not df.empty
        assert set(df["gene1"]).issubset(set(genome_genes[a]))
        assert set(df["gene2"]).issubset(set(genome_genes[b]))


def test_diamond_cache_invalidation_on_fasta_params_version_and_tamper(tmp_path: Path) -> None:
    """DIAMOND cache invalidates on FASTA change, parameter change,
    DIAMOND version change, or tampered output TSV, while preserving unaffected pairs."""
    prot_dir = tmp_path / "prots"
    prot_dir.mkdir()
    proteins = {
        "A": _write_fasta(prot_dir / "A.faa", [("a1", "MKTAYIAKQRQ")]),
        "B": _write_fasta(prot_dir / "B.faa", [("b1", "GVLSLVAVAL")]),
        "C": _write_fasta(prot_dir / "C.faa", [("c1", "ACDEFGHIKL")]),
    }
    pairs = [("A", "B"), ("A", "C"), ("B", "C")]
    out_dir = tmp_path / "blast_cache"
    rec_file = tmp_path / "inv.jsonl"
    bin_v1 = _make_fake_diamond(tmp_path, rec_file, version_str="diamond version 2.1.9", name="d_v1.py")
    bin_v2 = _make_fake_diamond(tmp_path, rec_file, version_str="diamond version 2.1.10", name="d_v2.py")

    cfg = DiamondConfig(preset="fast", evalue=1e-5, diamond_bin=str(bin_v1), workers=1, threads_per_worker=1)
    r0 = run_diamond_pairs(proteins, pairs, out_dir, config=cfg)
    assert r0.executed_pairs == tuple(sorted(pairs))

    # 1. Modify FASTA for C only -> (A, B) stays skipped, (A, C) & (B, C) invalidated
    _write_fasta(prot_dir / "C.faa", [("c1", "ACDEFGHIKL"), ("c2", "MNPQRSTVWY")])
    r_fa = run_diamond_pairs(proteins, pairs, out_dir, config=cfg)
    assert r_fa.skipped_pairs == (("A", "B"),)
    assert r_fa.executed_pairs == (("A", "C"), ("B", "C"))
    assert r_fa.cache_invalidated_pairs == {
        "A__C": "input_fasta_changed",
        "B__C": "input_fasta_changed",
    }

    # 2. Change evalue -> all pairs invalidated
    cfg_ev = DiamondConfig(preset="fast", evalue=1e-10, diamond_bin=str(bin_v1), workers=1, threads_per_worker=1)
    r_ev = run_diamond_pairs(proteins, pairs, out_dir, config=cfg_ev)
    assert r_ev.executed_pairs == tuple(sorted(pairs))
    assert all(reason == "params_changed" for reason in r_ev.cache_invalidated_pairs.values())

    # 3. Change preset / -k / minimal_outfmt -> invalidated
    cfg_k = DiamondConfig(
        preset="fast", evalue=1e-10, max_target_seqs=12, diamond_bin=str(bin_v1), workers=1, threads_per_worker=1
    )
    r_k = run_diamond_pairs(proteins, pairs, out_dir, config=cfg_k)
    assert r_k.executed_pairs == tuple(sorted(pairs))
    assert all(reason == "params_changed" for reason in r_k.cache_invalidated_pairs.values())

    # 4. Tamper with one cached TSV -> only that pair invalidated
    ab_tsv = out_dir / "A__B.tsv"
    ab_tsv.write_text(ab_tsv.read_text(encoding="utf-8") + "tampered\n", encoding="utf-8")
    r_tamper = run_diamond_pairs(proteins, pairs, out_dir, config=cfg_k)
    assert r_tamper.skipped_pairs == (("A", "C"), ("B", "C"))
    assert r_tamper.executed_pairs == (("A", "B"),)
    assert r_tamper.cache_invalidated_pairs == {"A__B": "output_sha256_mismatch"}

    # 5. Upgrade DIAMOND binary version -> all pairs invalidated
    cfg_v2 = DiamondConfig(
        preset="fast", evalue=1e-10, max_target_seqs=12, diamond_bin=str(bin_v2), workers=1, threads_per_worker=1
    )
    r_v2 = run_diamond_pairs(proteins, pairs, out_dir, config=cfg_v2)
    assert r_v2.executed_pairs == tuple(sorted(pairs))
    assert all(reason == "diamond_version_changed" for reason in r_v2.cache_invalidated_pairs.values())

    # 6. Change query/target orientation -> invalidated, even with identical hits/options
    cfg_orientation = DiamondConfig(
        preset="fast", evalue=1e-10, max_target_seqs=12, orientation="balanced",
        diamond_bin=str(bin_v2), workers=1, threads_per_worker=1,
    )
    r_orientation = run_diamond_pairs(proteins, pairs, out_dir, config=cfg_orientation)
    assert r_orientation.executed_pairs == tuple(sorted(pairs))
    assert all(reason == "params_changed" for reason in r_orientation.cache_invalidated_pairs.values())


