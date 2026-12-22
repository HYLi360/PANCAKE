#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Closed-loop test: sim -> mockblast -> coll, judged on ground truth.

The loop exercises the real CLI entry points end to end. The metric is
anchor family concordance: for every cross-species anchor pair, the two
genes must belong to the same protochromosome family (gene names carry
the family prefix by simulator construction). Fusion-fragmented
chromosomes do not matter — anchors are pairwise.
"""

import re
from pathlib import Path

from pancake.cli import main


def _family(gene: str) -> str:
    match = re.match(r"([A-Za-z]+)", gene)
    return match.group(1) if match else gene


def test_closed_loop_sim_mockblast_coll(tmp_path):
    out = tmp_path / "scenario"
    code = main(
        [
            "sim", "--out", str(out), "--seed", "42",
            "--species", "4", "--chromosomes", "4",
            "--min-genes", "40", "--max-genes", "80",
            "--force-wgd", "Anc1", "--wgd-prob", "0",
            "--gene-len", "300", "--spacer-len", "80",
            "--telomere-repeats", "30",
        ]
    )
    assert code == 0
    assert (out / "tree.nwk").is_file()
    assert (out / "truth" / "events.tsv").is_file()
    assert (out / "Outgroup.fasta").is_file()
    # truth-channel isolation: karyotypes/events live only under truth/
    assert not (out / "karyotypes_species.tsv").exists()
    assert (out / "truth" / "karyotypes_species.tsv").is_file()

    # --- mock blast: self (the WGD descendant carries paralogs) and cross
    self_prefix = out / "self"
    code = main([
        "mockblast", "--fasta", str(out / "Sp2.fasta"),
        "--gff", str(out / "Sp2.gff3"), "--out", str(self_prefix) + ".tsv",
    ])
    assert code == 0
    cross_prefix = out / "cross"
    code = main([
        "mockblast",
        "--fasta", str(out / "Sp1.fasta"), "--gff", str(out / "Sp1.gff3"),
        "--fasta2", str(out / "Sp2.fasta"), "--gff2", str(out / "Sp2.gff3"),
        "--out", str(cross_prefix) + ".tsv",
    ])
    assert code == 0

    # --- collinearity engine on the mock tables
    code = main([
        "coll", "--gff", str(out / "Sp2.gff3"),
        "--blast-file", str(self_prefix) + ".tsv",
        "--impl", "power3", "--out-prefix", str(self_prefix),
    ])
    assert code == 0
    code = main([
        "coll", "--gff", str(out / "Sp1.gff3"), "--gff2", str(out / "Sp2.gff3"),
        "--blast-file", str(cross_prefix) + ".tsv",
        "--impl", "power3", "--out-prefix", str(cross_prefix),
    ])
    assert code == 0

    # --- ground-truth judgment: family concordance of anchors
    def concordance(coll_path: Path) -> tuple[int, int]:
        total = concordant = 0
        for line in open(coll_path, encoding="utf-8"):
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 4:
                continue
            total += 1
            concordant += _family(fields[0]) == _family(fields[2])
        return concordant, total

    c_self, n_self = concordance(Path(str(self_prefix) + ".coll"))
    c_cross, n_cross = concordance(Path(str(cross_prefix) + ".coll"))
    assert n_self > 100, f"self-collinearity found too few anchors ({n_self})"
    assert n_cross > 100, f"cross-collinearity found too few anchors ({n_cross})"
    assert c_self == n_self, "self anchors must stay within one family"
    assert c_cross == n_cross, "cross anchors must stay within one family"


def test_scenario_outputs_are_deterministic(tmp_path):
    out1 = tmp_path / "a"
    out2 = tmp_path / "b"
    argv = [
        "sim", "--out", "{dir}", "--seed", "9",
        "--species", "3", "--chromosomes", "3",
        "--min-genes", "20", "--max-genes", "40",
        "--gene-len", "120", "--spacer-len", "30", "--telomere-repeats", "10",
    ]
    assert main([a.format(dir=str(out1)) for a in argv]) == 0
    assert main([a.format(dir=str(out2)) for a in argv]) == 0
    for name in ("tree.nwk", "truth/events.tsv", "truth/karyotypes_species.tsv",
                 "Sp1.fasta"):
        assert (out1 / name).read_text() == (out2 / name).read_text(), name
