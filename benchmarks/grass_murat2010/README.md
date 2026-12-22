# Grass Generalization Benchmark (Murat et al. 2010)

**Question**: Can PANCAKE's reference-free, all-pairs `coll -> ks -> multigenome (backbone) -> contiguous (CLSB + spanning)` pipeline independently reproduce the findings of [Murat et al. (2010), *Genome Research* 20(11):1545–1557](https://doi.org/10.1101/gr.109744.110) on 4 core grass genomes (rice *Oryza sativa*, purple false brome *Brachypodium distachyon*, sorghum *Sorghum bicolor*, and maize *Zea mays*, spanning the Ehrhartoideae, Pooideae, and Panicoideae subfamilies) plus 1 non-$\rho$-WGD Poales outgroup control (pineapple *Ananas comosus*):
1. The ancient grass whole-genome duplication (**$\rho$-WGD**, along with deeper monocot **$\sigma$/$\tau$** signals and the low-$K_s$ subtelomeric biased gene conversion [BGC] signature on `A11–A12`) and the recent maize-lineage WGD;
2. The ancestral grass karyotype **AGK** ($n = 5/7$ pre-$\rho$ proto-karyotype -> $n = 12$ post-$\rho$ common ancestor `AGK12` -> $n = 12$ `BOP` and $n = 10$ `Panicoideae`);
3. **Nested chromosome fusions (NCFs)** and chromosome shuffling mechanisms?

**Key findings (fully refreshed through engine commits `c08fea3` / `8f491a2`, reporting the protocol default `d=0.50`, `use_ks + ploidy_model`, and `d=0.25` controls side by side without forced closure)**:

1. **Protocol default `d=0.50` achieves full closure on `4grass` (`AGK12=12, BOP=12, Panicoideae=10`)**:
   - **Before vs. After (`4grass k8_orthquota d=0.50`)**: Enabled by P0 #3 divergence-adaptive density relaxation and `post_WGD` asymmetric fractionation rescue, `AGK12`/`BOP`/`Panicoideae` CAR counts rose from `9/9/8` to exact **`12/12/10`** (full `A11`/`A12` recall), with diploid block purity **`99.61%`**, cross-subfamily same-CAR concordance **`99.92%`**, `AGK12` RBH gene retention increasing from `80.4%` to `95.3%`, diploid NCF recovery from `4/9` to `9/9 (16/17)` transitions, maize 2x doubly conserved synteny (DCS) coverage from **`20.0%` to `100.0%`** (homoeolog purity `99.7%`), and `car_edge_mismatch == 0` across all nodes.
   - **Outgroup control (`5poales k8_orthquota d=0.50`)**: The `Poales` root CAR count was rescued from `0` to `10` (`Poales`/`AGK12`/`BOP`/`Panicoideae` = `10/10/10/8`, `xsub=99.42%`, `ARI=0.7983`, `9/9` NCF, **`100.0%`** maize DCS). Enabling `use_ks=True` + `ploidy_model` (Issue F internal `Poales -> AGK12` $\rho$-WGD automatic quotas `Ananas:Grass=1:2`, `Ananas:Zm=1:4`) yields `Poales`/`AGK12`/`BOP`/`Panicoideae` = `12/12/13/11` with `100.0%` maize DCS.
2. **Native NCF typing (Issue D), intrachromosomal $\rho$ self-synteny recovery, and pre-WGD folding (Issue F)**:
   - **Native `ncf` annotation in `coupled_events`**: Under default `d=0.50`, PANCAKE natively emits `4grass`: `BOP->Bd` 2 NCFs (`Bd01`/`Bd03`), `AGK12->Panicoideae` 1 NCF (`Sb02`), `Panicoideae->Zm` 5 NCFs; `5poales`: `BOP->Bd` 3 NCFs (`Bd01`/`Bd02`/`Bd03`), `AGK12->Panicoideae` 1 NCF (`Sb02`).
   - **Upper-layer `scan_intrachromosomal_self_synteny`**: Without touching frozen `pancake.coll`, recovers 110 intrachromosomal blocks in *Brachypodium* (`Bd01:38, Bd02:42, Bd04:15`) and 45 in *Sorghum* (`Sb01:21`), bringing `Os`/`Sb`/`Bd` all to **7/7** $\rho$-paralog pair recovery.
   - **Opt-in `fold_pre_wgd_protochromosomes` (`AGK12 -> AGK5/7`)**: Strictly honoring Hard Rule #7 (no forced closure), folds the 12 `AGK12` CARs into **7** pre-$\rho$ protochromosome candidate groups (including the `P4` and `P7` ternary fission groups, the `C02`/`C10` 1:1 pair, and 3 explicit `ambiguous_tie` groups).
3. **Dual-layer `pancake ks` WGD peaks and Fig. 3B BGC audit**: Maize self-comparison exhibits non-overlapping bimodal peaks at `Ks = 0.225` (maize WGD) and `0.925` (grass $\rho$-WGD); rice, *Brachypodium*, and sorghum center at `0.825–0.875`; outgroup pineapple shifts rightward to $\sigma$/$\tau$ (`1.125` and `1.475–1.675`); rice `Os11–Os12` (`Ks=0.1038`) and sorghum `Sb05–Sb08` (`Ks=0.1735`) accurately reproduce the Fig. 3B 3-Mb low-$K_s$ BGC region.

For the complete 25-configuration evaluation table (23 standard runs in `run.sh evaluate` plus 2 `use_ks + ploidy_model` runs), $K_s$/WGD/BGC audit, event-by-event resolution of all 9/9 NCFs, maize DCS mapping, and verification of the 5 pipeline improvements, see [`REPORT.md`](REPORT.md).

## Independent Five-Dimensional Scoring System (`grass_murat2010_v1.0` + `RI_100`)

This benchmark implements a pipeline-agnostic five-dimensional scoring rubric (`inputs/scoring_rubric.json`, `scripts/score_rubric.py`, `scripts/score_all.py`) isomorphic to the Rosaceae rubric. It supports both native PANCAKE runs and the four-file common bundle (`--export-dir`: `leaf_blocks.tsv`, `ancestral_karyotype.json`, `branch_wgd.tsv`, `atoms.tsv`), and evaluates D3 on `AGK12`, `Panicoideae`, and `BOP` using resolution-independent signed marker ordering via `(atom_rank, canonical_column_rank)` (the headline metric `RI_100` excludes the 12-point native block-purity subscore D1.1, on which single-gene tools trivially score full marks).

### Literature Audit of Reference Targets and Zero-Leakage Revisions

- **Pre-$\rho$ `AGK5/7` ($n=5$) demoted to a zero-weight diagnostic**: Murat et al. (2010) proposed a pre-$\rho$ $n=5$ proto-karyotype, which was subsequently revised to $n=7$ by Murat et al. (2014, *GBE* 6:12–23) and the pineapple genome study (Ming et al. 2015, *Nature Genetics* 47:1435), and to pre-$\rho$ $x=8$ by *Pharus*/*Joinvillea* genomics (Ma et al. 2021, *The Plant Cell* 33:846). By contrast, all studies unanimously agree on post-$\rho$ **`AGK12`** ($n=12$), **`BOP`** ($n=12$), and **`Panicoideae`** ($n=10$: `A3+A10`, `A7+A9`), to which the scored rubric is strictly anchored.
- **`Bd04` `NCF#6` topology revision (adopted from Murat et al. 2010; revised per IBI 2010 *Nature* 463:763 & `Bd v3.0` synteny)**: The original reference JSON mistakenly recorded `NCF#6` as an end-to-end fusion `A11-A12-A9-A12`. Empirical `Bd v3.0` x `IRGSP-1.0`/`Sb NCBIv3` synteny confirms that `Bd04` is doubly nested as `A12 - A9(short arm, ~28 genes) - A11 - A9(long arm) - A12` (`A11` inserted into the `A9` centromere at `Os09:244|246`, and `A9+A11` nested between the two arms of `A12`).
- **Maize homoeolog addition `Zm10` for `A5` (`Os05`/`Sb09`) (revised per Schnable et al. 2011 *PNAS* 108:4069 & `Zm-B73-NAM-5.0`)**: Empirical synteny between `Sb09:301–452` and `Zm10:1106–1209` reveals a 68-gene high-purity homoeologous block (`homo1=0.79`, median `Ks=0.2567`, matching the maize WGD homoeolog `Sb09<->Zm08` `Ks=0.2210`), revising `A5.Zm = ["Zm06", "Zm08", "Zm10"]`.
- **Zero-leakage independent RBH markers (`inputs/agk12_rbh_markers.tsv`)**: After removing the `tuple_to_agk` and `agk_to_zm_chrs` paper-whitelist prefilters, **507/509 (99.6%)** of three-species collinear RBH chains naturally map to the 12 `AGK12` triplets; the only 2 exceptions lie in the 3-Mb `A11–A12` subtelomeric BGC exchange zone (Wang et al. 2007) and are explicitly labeled `unknown_bgc_a11_a12`. Unfiltered maize DCS slots (215 two-copy markers) match the revised `AGK12->Zm` map at 99.23%.
- **Zero-weight diagnostics and Gate 0**: `paper_blocks`, branch inversion counts (`CI`), maize `17 NCF` counts, and bare `n_car` are zero-weight diagnostics. Gate 0 requires `>= 50%` three-subfamily marker coverage (strictly computed from `atoms.tsv` membership without sparse-interval interpolation).

### Full PANCAKE Scoring Matrix (`results/scored/scoreboard.tsv`)

> **Frozen unified 9-benchmark baseline note**: The tables below report the panel-specific local scoring runs in `results/scored/scoreboard.tsv` and `results/scored/common/scoreboard.tsv` (run with `4grass` panel defaults including `--outgroup-recovery`). Under the repository's authoritative frozen unified 9-benchmark protocol ([`../results/cross_benchmark_report.json`](../results/cross_benchmark_report.json)), `grass_murat2010` `pancake_default` (and `pancake_default_rec`) scores **`RI_100 = 87.42`** (`RI_100_singleton_debiased = 87.42`, `D1_2 = 7.96`, `D2 = 18.58`, `D3 = 22.77`, `D4 = 18.51`, `D5 = 9.11`, `n_car = 12`, `ARI = 0.7841`, `signed_f1 = 0.8348`) versus AGORA `agora_plants_orig` **`77.89`** (`agora_nhx_plants` `74.92`, `agora_plants_relaxed` `72.32`, `agora_basic` `67.79`). In the D3 channel split ([`../results/d3_channel_split.json`](../results/d3_channel_split.json)), PANCAKE scores **`RI_100_independent_d3_only = 87.39`** (`RI_100_strict_parsimony_free = 87.40`) versus AGORA `agora_plants_orig` **`75.06`** (`75.04`). External single-copy comparators ([`../results/external_comparators_report.json`](../results/external_comparators_report.json)) running on diploidized single-copy OrthoFinder+GRIMM-Synteny blocks (primary subgenome only in maize) score `RI_100 = 96.31` (DESCHRAMBLER) and `97.04` (MGRA2), or `90.63` / `91.36` without the WGD prior.

| Run | Gate 0 | `RI_100` | Raw norm. | D1 (20) | D2 (25) | D3 (25) | D4 (20) | D5 | CAR (AGK/Pan) | 3-subf. cov. | AGK/Pan ARI | False fusions | sF1 (AGK/Pan) | NCF | RBH DCS |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|---:|---|---|---|---:|---|
| `4g_k8_oq_d0p50` (protocol default safe medoid) | VALID | **89.89** | 90.59 | 19.45 | 19.76 | **22.77** | **19.51** | 9.11/10 | 12/10 | 89.0% | 0.784/0.874 | 2/1 | 0.835/0.833 | 9/9 | 97.1% (80.9%) |
| `4g_k8_oq_d0p50_blind` (no `ploidy.tsv`) | VALID | **89.70** | 90.46 | 19.45 | 19.76 | 22.77 | **19.51** | 5.35/6 | 12/10 | 89.0% | 0.784/0.874 | 2/1 | 0.835/0.833 | 9/9 | 97.1% (80.9%) |
| `4g_k8_oq_ks_ploidy` | VALID | **89.46** | 90.48 | 19.71 | 19.25 | **23.01** | 19.26 | 6.54/7 | 13/10 | 88.8% | 0.784/0.872 | 2/2 | 0.851/0.843 | 9/9 | 97.6% (79.1%) |
| `4g_k8_oq_d0p50_ref` (legacy reference order) | VALID | 88.90 | 89.73 | 19.45 | 19.76 | 22.01 | 19.51 | 8.11/9 | 12/10 | 89.0% | 0.784/0.874 | 2/1 | 0.791/0.788 | 9/9 | 97.1% (80.9%) |
| `5p_k8_oq_d0p50` (+pineapple outgroup) | VALID | 87.60 | 88.10 | 18.96 | 18.30 | 22.06 | 19.50 | 4.00/4 | 10/8 | 88.8% | 0.788/0.743 | 2/2 | 0.791/0.788 | 9/9 | 97.2% (82.3%) |
| `4g_k8_oq_d0p25` | VALID | 87.56 | 89.02 | 19.95 | 19.32 | 22.30 | 18.67 | 8.78/10 | 12/11 | 89.8% | 0.777/0.805 | 2/1 | 0.801/0.792 | 9/9 | 97.8% (83.3%) |
| `4g_k4_oq_d0p50` | VALID | 86.75 | 87.85 | 19.48 | 18.18 | 22.85 | 18.35 | 6.35/7 | 12/9 | 90.6% | 0.794/0.723 | 2/3 | 0.847/0.836 | 9/9 | 96.8% (87.4%) |
| `5p_k8_oq_d0p25` | VALID | 86.62 | 87.35 | 19.05 | 17.97 | 21.69 | 19.41 | 4.00/4 | 11/8 | 89.4% | 0.786/0.736 | 2/3 | 0.780/0.775 | 9/9 | 98.3% (82.3%) |
| `5p_k8_oq_ks_ploidy` | VALID | 82.71 | 83.67 | 18.82 | 16.48 | 20.90 | 18.44 | 4.00/4 | 11/10 | 87.0% | 0.732/0.664 | 5/5 | 0.711/0.709 | 9/9 | 96.5% (79.5%) |
| `4g_k8_oq_d0p25_msu` (legacy unsigned) | VALID | 76.27 | 79.20 | 19.96 | 18.20 | 13.46 | 19.27 | 5.14/6 | 10/8 | 90.0% | 0.720/0.799 | 3/2 | unknown | 9/9 | 97.8% (83.3%) |
| `4g_k8_oq_d0p50_msu` (legacy unsigned) | VALID | 74.47 | 77.10 | 19.49 | 16.85 | 13.52 | 19.27 | 5.67/7 | 9/6 | 89.0% | 0.687/0.698 | 4/4 | unknown | 9/9 | 97.7% (80.9%) |
| `4g_k8_dn_d0p50` (density control) | **INVALID** | 67.47 | 68.42 | 12.81 | 16.41 | 21.42 | 9.13 | 6.60/7 | 8/8 | **37.9%** | 0.869/0.948 | 3/0 | 0.898/0.902 | 1/9 | 0.0% (0.0%) |
| `5p_k8_dn_d0p50` (density control) | **INVALID** | 66.09 | 67.14 | 12.64 | 17.09 | 21.45 | 8.38 | 2.88/3 | 9/9 | **37.3%** | 0.927/0.929 | 1/0 | 0.907/0.909 | 0/9 | 0.0% (0.0%) |

### Formal External Tool Comparison (AGORA 3.1 + Independent OrthoFinder 3.1.5 HOGs, `results/scored/common/scoreboard.tsv`)

AGORA uses fully independent OrthoFinder 3.1.5 MSA/FastTree hierarchical orthogroups (built separately on the `4grass`, `3grass`, and `5poales` panels with zero RBH marker leakage), with independent `plants` and `basic` replicates on `4grass` and `5poales` (4/4 replicate native outputs byte-identical). WGD branch annotations for AGORA are injected from the protocol `ploidy.tsv` rather than claimed as algorithmic self-detection.

| Panel | Run | Gate 0 | `RI_100` | Raw score | D2 (25) | D3 (25) | D4 (20) | D5 | CAR (AGK/Pan) | AGK/Pan ARI | sF1 (AGK/Pan) | Major CAR share | +Pineapple OG ARI | Leave-maize-out ARI | Deterministic |
|---|---|---|---:|---:|---:|---:|---:|---:|---|---|---|---:|---:|---:|---|
| `4grass` | **PANCAKE `4g_k8_oq_d0p50` (default medoid)** | VALID | **89.89** | 90.59/100 | **19.76** | 22.77 | **19.51** | **9.11/10** | **12 / 10** | **0.784 / 0.874** | 0.835 / 0.833 | **100.0%** | **0.9187** | **0.7835** | True |
| `4grass` | PANCAKE `4g_k8_oq_ks_ploidy` | VALID | 89.46 | 87.77/97 | 19.25 | 23.01 | 19.26 | 6.54/7 | 13 / 10 | 0.784 / 0.872 | 0.851 / 0.843 | 98.2% | 0.8518 | unknown | True |
| `4grass` | PANCAKE `4g_k8_oq_d0p50_ref` (legacy reference) | VALID | 89.03 | 89.83/100 | 19.76 | 22.01 | 19.51 | 9.11/10 | 12 / 10 | 0.784 / 0.874 | 0.791 / 0.788 | 100.0% | 0.9187 | 0.7835 | True |
| `4grass` | AGORA `plants` + OrthoFinder HOG | VALID | **77.89** | 80.53/100 | 15.63 | **23.18** | 17.56 | 4.16/10 | 11,509 / 4,756 | 0.282 / 0.267 | **0.900 / 0.855** | 37.9% | 0.6726 | 0.1250 | True |
| `4grass` | AGORA `basic` + OrthoFinder HOG | VALID | **67.79** | 71.65/100 | 12.69 | 18.27 | 17.45 | 3.26/10 | 12,143 / 5,528 | 0.090 / 0.058 | 0.678 / 0.632 | 5.7% | 0.5775 | 0.1582 | True |
| `5poales` | **PANCAKE `5p_k8_oq_d0p50`** | VALID | **87.60** | 82.81/94 | **18.30** | 22.06 | **19.50** | **4.00/4** | **10 / 8** | **0.788 / 0.743** | 0.791 / 0.788 | **100.0%** | — | — | True |
| `5poales` | AGORA `plants` + OrthoFinder HOG | VALID | **80.86** | 78.30/94 | 15.73 | **23.19** | 17.56 | 1.83/4 | 9,623 / 5,705 | 0.298 / 0.265 | **0.881 / 0.868** | 45.8% | — | — | True |
| `5poales` | AGORA `basic` + OrthoFinder HOG | VALID | **68.90** | 68.49/94 | 12.49 | 17.70 | 17.30 | 1.00/4 | 10,077 / 6,502 | 0.063 / 0.054 | 0.613 / 0.632 | 0.0% | — | — | True |

Key observations:
- **Gate 0 50% threshold cleanly blocks degraded runs**: Although the `density` controls achieve inflated ARI (`0.869`/`0.948`) on their small retained subset, their complete three-subfamily marker coverage collapses to `37.9%` / `37.3%` (well below `50%`, losing 8–9 NCFs and all maize DCS) and is accurately rejected as `INVALID`. All valid `orthology_quota` runs maintain `87.0%–90.6%` coverage.
- **PANCAKE vs. AGORA mirrors the cross-clade pattern seen in Rosaceae**:
  - AGORA `plants` recovers local signed adjacencies strongly (`D3=23.18/23.19`, `sF1=0.900/0.855`), and adding the pineapple outgroup raises its `AGK12` major-CAR share from `37.9%` to `45.8%` and `RI_100` from `77.89` to `80.86`. Globally, however, it remains heavily fragmented (`9,623–11,509` CARs; `AGK12`/`Panicoideae` ARI only `0.28–0.30` / `0.27`), fails to close the shared `Panicoideae` NCFs (`A3+A10`, `A7+A9`) into single CARs, and drops to `0.125` ARI under leave-maize-out (LMO) perturbation.
  - PANCAKE leads across global partitioning (`D2=19.76` vs. `15.63`/`12.69`), WGD and signature events (`D4=19.51` vs. `17.56`/`17.45`, including blind detection of the maize WGD without `ploidy.tsv`), CAR cohesion (major CAR share `100.0%`), and perturbation stability (`+Ananas` OG ARI `0.9187`, LMO ARI `0.7835`). Safe medoid ordering adds `+0.76` to D3 in grasses (`22.01 -> 22.77`; `23.01` with `ks+ploidy`), narrowing the gap to AGORA `plants` (`23.18`) to `0.17–0.41` points while substantially outperforming AGORA `basic` (`18.27`).
- **Remaining error sources are explicitly pinpointed**: `4g_k8_oq_d0p50` scores `19.76/25` on D2 primarily because two *Brachypodium*-lineage NCF pairs (`A1+A5`, `A8+A10`) leak into `AGK12` (and `A1+A5` leaks into `Panicoideae`). This demonstrates that bare `AGK12=12` conceals compensating splits and false fusions, reinforcing why CAR count alone cannot substitute for partition quality.
- **Common-bundle round-trip verification passes**: Re-evaluating `4g_k8_oq_d0p50/standard_export` via `--export-dir` reproduces the native scores identically across every dimension (`D1=19.45, D2=19.76, D3=22.77, D4=19.51`).

## Directory Layout

```text
inputs/     tree_{3grass,4grass,5poales}.nwk, ploidy_{4grass,5poales}.tsv, panel_genomes.tsv,
            paper_murat2010_reference.json, scoring_rubric.json, agk12_rbh_{markers,genes}.tsv,
            agk12_rbh_markers_audit.json
scripts/    download_genomes.py / prepare_panel.py / run_all_pairs.py /
            build_rbh_markers.py / run_ks.py / run_multigenome.py /
            evaluate_structure.py / score_rubric.py / score_all.py / score_common.py /
            run_orthofinder.py / prepare_agora_orthofinder.py / run_agora.py /
            export_agora.py / render_summary_figure.py
results/    ks_wgd_summary.json, 25 evaluation JSONs (23 standard + 2 ks_ploidy) with
            _block_purity.tsv / _car_composition.tsv / _adjacencies.tsv,
            eval_c08fea3_features.json, scored/{,common/}scoreboard.{tsv,json}
html/       15 native reports (atlas/evolution/filmstrip triplets x 5 representative configs)
figures/    grass_murat2010_summary.{png,svg} and 5 static karyotype-evolution tree figures
logs/       DIAMOND, pancake coll, pancake ks, OrthoFinder, and AGORA logs
run.sh      prepare|pairs|ks|multigenome|evaluate|score|common|external|html|figures|check|full
```

Large raw genomes and intermediate caches are stored under `$PANCAKE_DATA_ROOT/grass_murat2010/` (overridable via `PANCAKE_DATA_ROOT`, `PANCAKE_EXTERNAL_ROOT`, or `GRASS_CACHE`; default fallback `data/_cache/pancake_benchmarks/grass_murat2010/`) to keep them outside the repository tree.

## Quick Reproduction

```bash
bash run.sh check      # Verify all deliverables, purity gates, 9/9 NCFs, Ks/WGD, and 0 graph invariant mismatches
bash run.sh score      # Run grass_murat2010_v1.0 five-dimensional scoring and common-bundle round-trip check
bash run.sh external   # Independent OrthoFinder 3.1.5 HOGs + AGORA 3.1 (4g/3g/5p + rep2) + common scoreboard
bash run.sh common     # Rebuild PANCAKE vs. AGORA common scoreboard from cached runs and external bundles
bash run.sh evaluate   # Re-run the 23 standard structural evaluations on the 8 cached multigenome runs
bash run.sh html       # Regenerate the 15 native HTML reports and 5 static tree figures
bash run.sh full       # End-to-end reproduction (download, 15 pairs BLAST+coll, 10 pairs Ks, 8 multigenome runs)
```
