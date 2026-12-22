# Benchmarks and Examples

PANCAKE keeps its 9 cross-kingdom literature benchmarks and system-level evaluation suites under `benchmarks/` in the code repository. Benchmark assets are not bundled into the installed wheel/sdist.

## 1. `benchmarks/` Layout

The benchmark directory organizes all cross-benchmark scripts, tracked summary reports, and 9 per-panel benchmark directories cleanly without internal development prefixes:

```text
benchmarks/
├── README.md                  # Protocol and interpretation overview (no duplicated score tables)
├── .gitignore
├── scripts/                   # 12 cross-benchmark and system-level scripts (semantic names)
├── results/                   # 8 tracked summary JSON reports
│   ├── cross_benchmark_report.json
│   ├── agora_fair_runs.json
│   ├── e2e_determinism_report.json
│   ├── d3_channel_split.json
│   ├── external_comparators_report.json
│   ├── tree_perturbation_report.json
│   ├── scaling_report.json
│   ├── contiguous_sim_report.json
│   ├── runs/                  # GITIGNORED: per-variant unified benchmark run directories
│   └── ablations/             # GITIGNORED: default ablation work dirs / unarchived ablation JSON
├── avian_damas2018/           # 9 literature panels, each with:
├── brassicaceae_jiang2025/    #   inputs/, scripts/, results/ (local outputs), run.sh, README.md, REPORT.md
├── eutherian_kim2017/
├── grass_murat2010/
├── legume_ren2019/
├── mammal_damas2022/
├── marsupial_deakin2013/
├── rosaceae_jung2012/
└── sunflower_ostevik2020/
```

Two cleanliness guarantees are enforced by automated tests (`tests/test_benchmark_paths.py`, `tests/test_benchmark_reports.py`):

- Top level contains no `t*` scripts, no loose `.json` outputs, and no separate `t6_unified_results/` directory.
- Tracked summary JSON reports contain no `/tmp/` paths, no hardcoded author machine paths, and no absolute-path strings; the overview `README.md` does not hardcode numeric score tables and all its relative links resolve.

## 2. Cross-Benchmark Scripts and Their Reports

All cross-benchmark scripts live in `benchmarks/scripts/`. They locate the benchmarks root via `Path(__file__).resolve().parents[1]` and find the code repository root by walking upward for `pyproject.toml`, so they do not depend on hardcoded absolute paths.

| Purpose | Script | Main tracked report / output |
| --- | --- | --- |
| Unified 9-benchmark frozen-default runs, common-gene intersection, singleton debiasing, coverage–accuracy | `run_unified_benchmarks.py` | `results/cross_benchmark_report.json` (variant runs in `results/runs/`) |
| Fair AGORA 3.1 controls (relaxed plant `-minSize=0.7 -maxSize=1.8` and reconciled NHX trees) | `run_agora_fair_controls.py` | `results/agora_fair_runs.json` (plus per-panel scoreboard exports) |
| D3 split: model-internal parsimony consistency vs. independent external reference | `audit_d3_channels.py` | `results/d3_channel_split.json` |
| End-to-end pure-CLI multithreaded byte determinism (rosaceae + grass) | `verify_determinism.py` | `results/e2e_determinism_report.json` |
| External single-copy comparators (DESCHRAMBLER, MGRA2; IAGS exclusion documented) | `external_comparators.py` | `results/external_comparators_report.json` |
| Species-tree perturbation / NNI and short-branch ILS sensitivity | `tree_perturbation.py` | `results/tree_perturbation_report.json` |
| Wall-clock and peak RSS scaling (`N=4..34`) | `scaling_benchmark.py` | `results/scaling_report.json` |
| Closed-loop `contiguous` simulation suite and tie honesty | `closed_loop_sim.py` | `results/contiguous_sim_report.json` (override with `--report` for test runs) |
| Ks stratification, multi-outgroup polarization & WGD folding ablation | `wgd_folding_ablation.py` | Default `results/ablations/wgd_folding_ablation_report.json` (gitignored) |
| Intra-macro-block local atom-ordering ablation | `local_order_ablation.py` | `<--out-dir>/local_order_ablation.json` when `--out-dir` given |
| Autonomous ITS and de novo H2H scar discovery across species | `its_autonomy_eval.py` | Optional `--out-json PATH` (also prints summary) |
| Evolutionary linkage and synteny-constraint analytics | `linkage_biology_eval.py` | Optional `<--out-dir>/linkage_biology_report.json` |

### Script-Specific Notes

- **`run_unified_benchmarks.py`**: `--resume` reuses cached per-variant JSONs in `results/runs/`; `--reuse-cov` preserves the existing `coverage_accuracy_curve` from `results/cross_benchmark_report.json`; `--benchmarks` restricts to named panels; `--data-root` overrides `PANCAKE_DATA_ROOT`.
- **`audit_d3_channels.py`**: reads per-variant run directories from `results/runs/<benchmark>/` and `results/cross_benchmark_report.json`. If `results/runs/` is missing (e.g. a fresh clean clone), it exits with an actionable message telling you to run `run_unified_benchmarks.py` first.
- **`verify_determinism.py`**: `--work-dir` defaults under the system temporary directory (`pancake_e2e_determinism`); in its report JSON, `panels.<bench>.rep{1,2}.root` is stored as a portable relative label `<bench>/repN`, not an absolute scratch path.
- **`external_comparators.py`**: `--tools` defaults to `DESCHRAMBLER MGRA2`, `--benchmarks` to `rosaceae grass marsupial eutherian`. Binaries/scripts must exist under `EXTERNAL_COMPARATORS_TOOLS_ROOT` (`mgra/build/mgra`, `DESCHRAMBLER/code/inferAdjProb`, `DESCHRAMBLER/code/deschrambler`, `DESCHRAMBLER/script/refine_adjprob.pl`). Upstream failures are preserved as `FAILED_UPSTREAM_TOOL` with cleaned relative error strings rather than converted into low scores. `schema_version` strings inside JSON reports are retained for schema compatibility.

## 3. External Data and Environment Variables

Large genome downloads, BED/protein conversions, DIAMOND/`.coll` intermediates, OrthoFinder runs, and AGORA outputs are **not** committed to git. Set an external data root:

```bash
export PANCAKE_DATA_ROOT=/path/to/pancake_benchmarks
```

Resolution order used by benchmark scripts:

1. `PANCAKE_DATA_ROOT` (preferred) or `PANCAKE_EXTERNAL_ROOT` (alias).
2. Legacy fallbacks `PANCAKE_BENCH_DATA` / `PANCAKE_BENCH_STORAGE`.
3. Repository-relative fallback `data/_cache/pancake_benchmarks` (some panels such as `brassicaceae_jiang2025`, `legume_ren2019`, and `rosaceae_jung2012` also use `data/_cache/<benchmark>/`).
4. Per-panel cache overrides where supported: `AVIAN_CACHE`, `EUTHERIAN_CACHE`, `GRASS_CACHE`, `LEGUME_CACHE`, `MAMMAL_CACHE_ROOT`, `MARSUPIAL_CACHE`, `ROS_CACHE`, `SUNFLOWER_CACHE`, and `SHARED_VERTEBRATES` for shared vertebrate data.

Optional cross-benchmark scratch variables (semantic names first, legacy names still read as fallbacks):

| New variable | Legacy fallback | Purpose |
| --- | --- | --- |
| `EXTERNAL_COMPARATORS_TOOLS_ROOT` | `T11_EXT_TOOLS` | Compiled DESCHRAMBLER / MGRA2 root directory |
| `EXTERNAL_COMPARATORS_WORK_ROOT` | `T11_EXT_WORK` | External comparator run scratch directory |
| `SCALING_BENCHMARK_WORK_ROOT` | `T11_SCALING_WORK` | Scaling benchmark scratch directory |

Expected data root layout is `$PANCAKE_DATA_ROOT/{shared_vertebrates,avian_damas2018,eutherian_kim2017,grass_murat2010,mammal_damas2022,marsupial_deakin2013,sunflower_ostevik2020}/` (plus panel-specific caches for Brassicaceae, legume, and rosaceae). Each panel's `inputs/panel_genomes.tsv` stores portable relative paths, not author-machine absolute paths.

### External Benchmark Tools (Only Needed for Comparators)

Running PANCAKE on a new panel requires only PANCAKE and DIAMOND. Reproducing external comparators additionally requires:

- **AGORA 3.1** and **OrthoFinder 3.1.5** (benchmarks use `-M msa -A famsa -T fasttree -X` with HOGs inferred independently of PANCAKE BLAST tables). Plant gene-tree workflows with MSA can require substantial RAM (~20 GiB reported on a 10-genome legume panel).
- **DESCHRAMBLER** and **MGRA2 v2.3.0** compiled from upstream sources for `external_comparators.py`.
- **IAGS** is intentionally excluded from external comparator rankings because it depends on the proprietary commercial Gurobi solver; the exclusion reason is recorded in `external_comparators_report.json`.

### Standard Reproduction Sequence

Run from the code repository root with the project virtual environment:

```bash
export PANCAKE_DATA_ROOT=/path/to/pancake_benchmarks

# 1. AGORA fair controls (writes panel scoreboard bundles used by unified report)
.venv/bin/python benchmarks/scripts/run_agora_fair_controls.py

# 2. Unified 9-benchmark frozen evaluation (--resume reuses results/runs/ caches)
.venv/bin/python benchmarks/scripts/run_unified_benchmarks.py --resume

# 3. D3 channel split audit (requires results/runs/ from step 2)
.venv/bin/python benchmarks/scripts/audit_d3_channels.py

# 4. Determinism and closed-loop evaluation (independent of OrthoFinder/AGORA caches)
.venv/bin/python benchmarks/scripts/verify_determinism.py
.venv/bin/python benchmarks/scripts/closed_loop_sim.py --report results-check-contiguous-sim.json

# 5. External comparators, tree perturbation, and scaling (when tools and caches are ready)
.venv/bin/python benchmarks/scripts/external_comparators.py
.venv/bin/python benchmarks/scripts/tree_perturbation.py
.venv/bin/python benchmarks/scripts/scaling_benchmark.py
```

For individual literature panels, each panel's `README.md` and `run.sh` define panel-local commands (`run.sh check`, `score`, `common`, `evaluate`, `html`, etc.). Keep in mind the distinction documented in each panel README: panel-local historical scoreboards may use panel-specific parameters (for example rosaceae sweeps with `min_block_density = 0.0` or `outgroup_recovery` in some local runs), whereas `cross_benchmark_report.json` records the single frozen zero-tuning configuration across all nine panels.

## 4. How to Read Benchmark Conclusions Fairly

Benchmark READMEs intentionally report both strengths and boundaries of PANCAKE:

- PANCAKE is competitive on macro-scale ancestral partitioning and CAR reconstruction on frozen defaults, especially on WGD/multi-copy plant panels where single-copy tools cannot natively model multi-copy subgenomes.
- AGORA can remain stronger on local directed-adjacency or after singleton stripping on specific panels; DESCHRAMBLER/MGRA2 can lead on local/global single-copy metrics within their diploidized target regime (for example single-copy-projected grass panels). These trade-offs are preserved in the JSON reports.
- High `RI_100` is not a pure ground-truth probability: on 5 panels (`rosaceae`, `grass`, `marsupial`, `sunflower`, `legume`), some D3 reference edges come from model-internal parsimony certification. Use `d3_channel_split.json` (`RI_100_independent_d3_only` and `RI_100_strict_parsimony_free`) to verify conclusions against fully independent external references.
- Resource claims in `scaling_report.json` must respect measurement fields: full end-to-end speedups apply only to panels with `e2e_wall_s` and `e2e_speedup_pancake_vs_of_agora`, and live AGORA RSS comparisons apply only to `agora_live_rss_probes` panels. `e2e_peak_rss_mib` is the upper envelope across sequential stage peaks, not a concurrent cgroup sum.

## 5. Lightweight Closed-Loop Verification

For fast end-to-end verification with zero external genome downloads, follow [Quickstart: Closed Loop](Quickstart-Closed-Loop.md) or run the closed-loop simulation harness directly:

```bash
.venv/bin/python benchmarks/scripts/closed_loop_sim.py --report /tmp/pancake_closed_loop_check.json
```

This exercises `mockblast -> coll -> multigenome -> contiguous` under strict truth-channel isolation across simulated rearrangements, polyploidy, assembly fragmentation, and symmetric tie-honesty scenarios (see [Simulation and Evaluation](Simulation-and-Evaluation.md)).
