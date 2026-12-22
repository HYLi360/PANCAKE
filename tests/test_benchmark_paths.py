#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

from __future__ import annotations

import csv
import importlib.util
import json
import re
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
BENCHMARKS = ROOT / "benchmarks"
AUTHOR_PATH_PATTERN = re.compile(
    r"(?:/home/|/Users/|/root/|/run/media/|/mnt/|/media/|(?<![A-Za-z0-9])[A-Za-z]:[\\/])"
)


def _tracked_benchmark_files() -> list[Path]:
    out = subprocess.check_output(
        ["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard", "benchmarks"],
        cwd=ROOT,
    )
    return [
        ROOT / rel.decode("utf-8")
        for rel in out.split(b"\0")
        if rel
    ]


def test_no_hardcoded_author_machine_paths_in_tracked_benchmarks():
    violations: list[str] = []
    for path in _tracked_benchmark_files():
        if not path.is_file():
            continue
        raw = path.read_bytes()
        if b"\x00" in raw[:4096]:
            continue
        text = raw.decode("utf-8", errors="replace")
        for lineno, line in enumerate(text.splitlines(), start=1):
            if match := AUTHOR_PATH_PATTERN.search(line):
                violations.append(
                    f"{path.relative_to(ROOT)}:{lineno}: matched {match.group()!r}"
                )
    assert not violations, (
        "Found hardcoded author machine paths in tracked benchmark files:\n"
        + "\n".join(violations[:30])
    )


def test_panel_tables_and_manifests_use_portable_paths():
    path_columns = ("bed", "protein", "cds", "gene_map")
    for tsv in sorted(BENCHMARKS.glob("*/inputs/panel_genomes.tsv")):
        with tsv.open(encoding="utf-8", newline="") as fh:
            for idx, row in enumerate(csv.DictReader(fh, delimiter="\t"), start=2):
                for col in path_columns:
                    val = (row.get(col) or "").strip()
                    if val:
                        assert not val.startswith("/"), (
                            f"{tsv.relative_to(ROOT)}:{idx} column {col!r} "
                            f"must be a portable relative path, got {val!r}"
                        )

    manifest_path = BENCHMARKS / "marsupial_deakin2013/inputs/panel_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    for sp, rec in manifest.items():
        for col in ("gff3", "protein", "assembly_report"):
            val = str(rec.get(col, "")).strip()
            if val:
                assert not val.startswith("/"), (
                    f"{manifest_path.relative_to(ROOT)}[{sp!r}][{col!r}] "
                    f"must be a portable relative path, got {val!r}"
                )


def test_benchmark_readme_documents_data_root_env_vars():
    text = (BENCHMARKS / "README.md").read_text(encoding="utf-8")
    assert "PANCAKE_DATA_ROOT" in text
    assert "PANCAKE_EXTERNAL_ROOT" in text


def test_env_var_resolution_and_actionable_missing_data_error(monkeypatch, tmp_path):
    custom_root = tmp_path / "custom_benchmarks"
    bed_rel = "avian_damas2018/beds/Struthio_camelus.bed"
    (custom_root / "avian_damas2018/beds").mkdir(parents=True)
    expected_bed = custom_root / bed_rel
    expected_bed.write_text("chr\tgene_id\tstart\tend\tstrand\torder\n", encoding="utf-8")

    monkeypatch.setenv("PANCAKE_DATA_ROOT", str(custom_root))
    monkeypatch.delenv("PANCAKE_EXTERNAL_ROOT", raising=False)
    monkeypatch.delenv("AVIAN_CACHE", raising=False)

    script = BENCHMARKS / "avian_damas2018/scripts/export_agora.py"
    spec = importlib.util.spec_from_file_location("test_avian_export_agora", script)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    assert mod._resolve_data_root() == custom_root
    assert mod._resolve_panel_path(bed_rel) == expected_bed

    monkeypatch.delenv("PANCAKE_DATA_ROOT", raising=False)
    monkeypatch.setenv("PANCAKE_EXTERNAL_ROOT", str(custom_root))
    assert mod._resolve_data_root() == custom_root

    missing_root = tmp_path / "does_not_exist"
    proc = subprocess.run(
        [
            sys.executable,
            str(BENCHMARKS / "scripts/verify_determinism.py"),
            "--panels",
            "grass_murat2010",
            "--data-root",
            str(missing_root),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    assert proc.returncode != 0
    combined = proc.stdout + proc.stderr
    assert "PANCAKE_DATA_ROOT" in combined


def test_benchmark_root_layout_and_report_paths_are_clean():
    panel_dirs = {
        "avian_damas2018",
        "brassicaceae_jiang2025",
        "eutherian_kim2017",
        "grass_murat2010",
        "legume_ren2019",
        "mammal_damas2022",
        "marsupial_deakin2013",
        "rosaceae_jung2012",
        "sunflower_ostevik2020",
    }
    allowed = panel_dirs | {"README.md", ".gitignore", "scripts", "results", "__pycache__"}
    actual = {p.name for p in BENCHMARKS.iterdir()}
    assert actual <= allowed, f"Unexpected top-level benchmark entries: {actual - allowed}"
    assert panel_dirs | {"README.md", "scripts", "results"} <= actual

    expected_scripts = {
        "audit_d3_channels.py",
        "closed_loop_sim.py",
        "external_comparators.py",
        "its_autonomy_eval.py",
        "linkage_biology_eval.py",
        "local_order_ablation.py",
        "run_agora_fair_controls.py",
        "run_unified_benchmarks.py",
        "scaling_benchmark.py",
        "tree_perturbation.py",
        "verify_determinism.py",
        "wgd_folding_ablation.py",
    }
    assert expected_scripts <= {p.name for p in (BENCHMARKS / "scripts").glob("*.py")}

    report_names = (
        "cross_benchmark_report.json",
        "agora_fair_runs.json",
        "e2e_determinism_report.json",
        "d3_channel_split.json",
        "external_comparators_report.json",
        "tree_perturbation_report.json",
        "scaling_report.json",
        "contiguous_sim_report.json",
    )
    for name in report_names:
        path = BENCHMARKS / "results" / name
        assert path.is_file(), name
        raw = path.read_text(encoding="utf-8")
        assert "/tmp/" not in raw, name
        assert '": "/' not in raw, name
        assert not AUTHOR_PATH_PATTERN.search(raw), name

    readme = (BENCHMARKS / "README.md").read_text(encoding="utf-8")
    assert "/tmp/" not in readme
    assert not AUTHOR_PATH_PATTERN.search(readme)
    for target in re.findall(r"\[[^\]]*\]\(([^)]+)\)", readme):
        target = target.split("#", 1)[0].strip()
        if not target or target.startswith(("http://", "https://")):
            continue
        assert (BENCHMARKS / target).exists(), f"Broken README link: {target}"
