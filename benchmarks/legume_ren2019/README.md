# Legume Generalization Benchmark (Ren et al. 2019)

**Question**: Without reading any marker tables from the publication, can PANCAKE's all-pairs `coll -> multigenome (backbone) -> contiguous (CLSB + spanning)` pipeline independently reproduce the ancestral karyotype structure (`A8–A1`, literature `n=9/9/9/9/10/9/9/10`), ancestral block adjacencies, and high-purity collinear backbone of [Ren, Huang & Cannon (2019), *New Phytologist* 223(4):2090–2103](https://doi.org/10.1111/nph.15770) on 9 papilionoid legume genomes plus 1 peach (*Prunus persica*) outgroup?

**Key findings (refreshed under the frozen panel protocol; evaluated multidimensionally without judging by CAR count alone)**:

1. **High block-level and CAR-level purity**:
   - Under the panel protocol default `k8_orthquota` (`contiguous + CLSB + spanning + recovery`), weighted chromosomal purity of `A8` macroblocks across the 8 diploid legumes is **96.43%** (rising to **97.41%** across the 7 high-quality diploids after excluding the draft *Cajanus cajan* v1.0 assembly). Cross-clade Table S1 ortholog concordance into the same `A8` CAR is **99.41%**, certified-segment CAR cohesion is **94.52%** (ARI **0.6477**), and Table S1 gene placement at `A8` reaches **75.5%** (macroblock retention **80.5%**).
   - `k8_density` (`d=0.5`) provides a complementary high-precision sparse backbone: 7-species (excluding *C. cajan*) combined block purity **99.27%**, cross-clade same-CAR concordance **99.99%**, and certified-segment cohesion **99.07%** (ARI **0.7404**), at the cost of gene-density-induced coverage loss in *Medicago truncatula* (1,191 vs. 3,832 `A8` Table S1 genes under `orthology_quota`).
2. **Strong signed inter-block adjacency recovery on the shared denominator**:
   - `A8` signed inter-block adjacency recall reaches **81.0% (17/21, `k8_orthquota + recovery`)** and **90.9% (10/11, `k8_density + recovery`)**; unsigned recall is **73.1% (19/26)** and **92.3% (12/13)**, respectively. On the density route, signed recall across `A7–A4` is **76.2%–94.4%** (`A7=93.8%`, `A6=94.4%`, `A5=86.4%`, `A4=76.2%`) and **93.3%** at `A3`, while deeper/more rearranged nodes (`A2`/`A1`) remain more conservative.
   - Removing outgroup spanning drops `A8` signed recall to **52.4% (`11/21`, `orthology_quota`)** and **54.5% (`6/11`, `density`)**, confirming the polarizing effect of outgroup evidence. Across all 8 ancestral nodes, `car_edge_mismatch == 0`.
3. **CAR counts remain open rather than forced to `n=9`**:
   - The current panel protocol produces `A8` = **31 CARs (20 main + 11 singleton)** under `k8_orthquota + recovery`, **22 (8 main + 14 singleton)** under `k8_density + recovery`, and **12 (6 main + 6 singleton)** under `k8_density legacy_msu`. The publication's MLGO `n=9` is a globally forced-closure solution over pre-anchored markers; PANCAKE follows Hard Rule #7 by leaving weak-evidence fragments and ties open rather than optimizing for a single chromosome-count scalar.

For full per-node tables, per-species block purity breakdowns, adjacency audits, evolutionary events, and root-cause diagnostics, see [`REPORT.md`](REPORT.md).

## Regression Fixes and Frozen Panel Protocol

- **Outgroup evidence is no longer silently discarded by leaf-endpoint guards**: Validated node-relative outgroup signed adjacencies now always enter `corroborated_directed` to arbitrate ancestral ties, while leaf-graph injection remains independently governed by occupied-endpoint, competition, and cycle guards. Prior to this fix, `A8` signed recall on the same cache had regressed to **28.0%** (`orthology_quota`) and **33.3%** (`density`).
- **A-B-A satellite abstraction explicitly disabled in this panel protocol**: Because that experimental layer alters the macroblock alphabet and shared evaluable denominator, the Ren panel's `evaluate` and `html` stages explicitly pass `--no-satellite-interleaving-filter` (default behavior on other panels is unchanged).
- **Spanned-end filtering pinned as a protocol parameter**: All 6 `multigenome` runs in `run.sh` (the 4 core `10g` configs plus 2 `9g_no_glycine` LGO configs) explicitly pass `--filter-spanned-ends` and record `filter_spanned_ends=true` in `run_manifest.json`, preserving the benchmark's frozen self-spanning endpoint handling (`density` `atoms.tsv` remains byte-identical to the initial baseline).
- **Multi-metric acceptance gate**: `run.sh check` verifies all 14 evaluation JSONs, zero graph-invariant mismatches across all 8 ancestral nodes, absolute signed-adjacency hits and recall, ARI, Table S1 coverage, protocol flags, and HTML consistency with the current `karyotype_evolution.json`.

## Independent Five-Dimensional Scoring System (`legume_ren2019_v1.0` + `RI_100`)

This benchmark implements a pipeline-agnostic five-dimensional scoring rubric (`inputs/scoring_rubric.json`, `scripts/score_rubric.py`, `scripts/score_all.py`) isomorphic to the Rosaceae, Grass, Marsupial, and Sunflower rubrics. It covers the full **10-genome panel (`10g`)** and the leave-*Glycine*-out stability panel (**`9g_no_glycine`**, omitting the ~13 Mya WGD soybean genome), supports both native PANCAKE runs (following the panel's `--no-satellite-interleaving-filter` protocol) and the four-file common bundle (`--export-dir`: `leaf_blocks.tsv`, `ancestral_karyotype.json`, `branch_wgd.tsv`, `atoms.tsv`), and evaluates D3 across six nodes (`A8`, `A7`, `A6`, `A5`, `A3`, `A1`) via resolution-independent `(atom_rank, canonical_column_rank)` signed marker ordering (`RI_100` excludes the 12-point native block-purity subscore D1.1).

### Literature Audit of Reference Targets and Independent Rubric Design

- **Zero-leakage published marker truth (adopted from Ren, Huang & Cannon 2019, *New Phytologist* 223:2090–2103, Table S1 & Table S2)**: Uses the published **Table S1 (630 ancestral markers, 5,219 gene rows, 48,053 non-missing gene entries)** and **Table S2 (192 pan-legume core markers)** directly as an evaluation benchmark fully independent of both PANCAKE and AGORA. Legacy *Lotus japonicus* gene identifiers are aligned to the current assembly via exact coordinate-overlap crosswalk (3,174/3,176 = 99.94%).
- **Unpublished MLGO forced-closure `n=9` is not treated as hard partition truth (Hard Rule #7)**: Ren et al. (2019) did not publish a per-marker assignment table to the 9 MLGO CARs, and that `n=9` count relies on forced closure over pre-anchored markers. Instead, global partitioning (D2) and signed adjacency/orientation (D3) are scored against **multi-branch parsimony-certified signed adjacencies and conflict-free certified segments** derived directly from Table S1 at all 8 internal nodes (`A8`: 539 edges / 58 segments; `A7`: 590 / 27; `A6`: 591 / 25; `A5`: 598 / 22; `A4`: 564 / 39; `A3`: 581 / 38; `A2`: 597 / 24; `A1`: 558 / 36), covering the entire tree without forcing `n=9`.
- **Independent DCS benchmark on 600 soybean ~13 Mya WGD homoeolog pairs (D4.2)**: Exactly **600/630** Table S1 markers carry paired *Glycine max* `Gm1` and `Gm2` homoeologs, and **600/600 (100%)** reside on distinct soybean chromosomes (Schmutz et al. 2010, *Nature* 463:178–183), yielding a zero-leakage quantitative test of 2x WGD DCS recovery and branch specificity (`A5->Glycine_max`).
- ***Cajanus cajan* draft assembly artifacts and *Medicago truncatula* 2.6x annotation-density asymmetry**: *C. cajan* `ICPL87119.gnm1` (Varshney et al. 2012, *Nat. Biotechnol.* 30:83–89) contains short-read draft misjoins documented in Ren et al. (2019) Fig. 6f; accordingly, D1.1 scores the 7 high-quality diploids while retaining the 8-species purity (including pigeonpea) as a zero-weight diagnostic. Meanwhile, *M. truncatula* (47,899 genes vs. 18,378 in mung bean, a 2.6x gene-density ratio) explicitly tests density-filter collapse via Gate 0 `G2` (`Mt >= 7` intact chromosomes) and `D4.3`.
- **Gate 0 and round-trip verification**: `G1` requires oriented reconstructions with zero duplicate blocks across all core nodes (catching `legacy_msu`); `G2` requires extant legume chromosomal completeness (catching `density`, which collapses *M. truncatula* to `5/8` chromosomes and `26%` coverage); `G3` requires `>= 50%` Table S1 coverage. Round-trip re-evaluation of `10g_k8_oq_clsb_span_rec/standard_export` matches the native scores identically across `D1–D4`.

### Full PANCAKE Scoring Matrix (`results/scored/scoreboard.tsv`)

> **Frozen unified 9-benchmark baseline note**: The tables below reflect the panel-specific protocol (`--filter-spanned-ends`, `--no-satellite-interleaving-filter`, `--outgroup-recovery`) archived in `results/scored/scoreboard.tsv` and `results/scored/common/scoreboard.tsv`. Under the repository's authoritative frozen unified 9-benchmark defaults ([`../results/cross_benchmark_report.json`](../results/cross_benchmark_report.json), with `filter_spanned_ends=false`, `satellite_interleaving_filter=true`, `outgroup_recovery=false`), `legume_ren2019` `pancake_default` scores **`RI_100 = 90.38`** (`RI_100_singleton_debiased = 90.38`, `D1_2 = 7.95`, `D2 = 22.04`, `D3 = 21.16`, `D4 = 19.88`, `D5 = 8.49`, `n_car = 38`, `ARI = 0.6804`, `signed_f1 = 0.7241`; `pancake_default_rec`: `RI_100 = 90.59`, `n_car = 35`) versus AGORA `agora_plants_relaxed` **`81.43`** (`81.58` singleton-debiased), `agora_plants_orig` **`81.40`** (`81.53`), and `agora_basic` **`76.79`** (`76.93`). In the D3 channel split ([`../results/d3_channel_split.json`](../results/d3_channel_split.json)), PANCAKE scores **`RI_100_independent_d3_only = 93.42`** (`RI_100_strict_parsimony_free = 96.47`) versus AGORA `agora_plants_relaxed` **`80.15`** (`88.45`) and `agora_plants_orig` **`81.68`** (`88.17`). In tree-perturbation tests ([`../results/tree_perturbation_report.json`](../results/tree_perturbation_report.json)), PANCAKE retains `glycine_wgd_detected = true` across all 7 tested topologies (including an `A8` ILS polytomy and 1–3 NNI perturbations).

| Run | Panel | Gate 0 | `RI_100` | Raw norm. | D1 (20) | D2 (25) | D3 (25) | D4 | D5 | CAR (`A8/A7`) | S1 cov. | `A8/A7` ARI | `A8` sF1 | Soybean DCS prec. (cov.) | `Mt` cov. | LGO ARI |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|---:|---|---:|---|---:|---:|
| `10g_k4_oq_clsb_span_rec` | `10g` | VALID | **91.28** | 90.45 | 18.11 | **21.90** | 21.18 | **19.93/20** | **9.33/10** | 30 / 23 | **86.0%** | **0.669 / 0.796** | 0.733 | **100.0% (84.3%)** | **83.4%** | **0.834** |
| `10g_k8_oq_m200` | `10g` | VALID | 91.08 | 90.21 | 18.07 | 21.28 | 21.56 | 19.90/20 | 3.98/4 | 31 / 24 | 79.4% | 0.688 / **0.885** | 0.739 | 100.0% (73.5%) | 75.6% | — |
| `10g_k8_oq_clsb_span_rec_ref` (legacy ref) | `10g` | VALID | 89.92 | 89.07 | 17.91 | 20.61 | **21.57** | 19.82/20 | 9.16/10 | 31 / 28 | 83.3% | 0.637 / 0.807 | **0.750** | 100.0% (77.5%) | 78.7% | 0.791 |
| `10g_k8_oq_clsb_span_rec` (panel default) | `10g` | VALID | **89.62** | 88.81 | 17.91 | 20.61 | 21.31 | 19.82/20 | 9.16/10 | 31 / 28 | 83.3% | 0.637 / 0.807 | 0.729 | 100.0% (77.5%) | 78.7% | 0.791 |
| `10g_k8_oq_clsb_span` (no recovery) | `10g` | VALID | 89.57 | 88.71 | 17.90 | 20.43 | 21.29 | 19.79/20 | 3.98/4 | 35 / 29 | 83.3% | 0.626 / 0.809 | 0.728 | 99.8% (77.5%) | 78.7% | — |
| `10g_k8_oq_nospan` (no spanning) | `10g` | VALID | 88.65 | 87.91 | 17.90 | 19.88 | 21.28 | 19.77/20 | 3.81/4 | 47 / 35 | 83.3% | 0.687 / 0.825 | 0.728 | 99.8% (77.5%) | 78.7% | — |
| `10g_k8_oq_noclsb` (no CLSB) | `10g` | VALID | 87.66 | 87.60 | 18.17 | 19.87 | 20.88 | 19.61/20 | 3.82/4 | 44 / 35 | 73.0% | 0.669 / 0.838 | 0.747 | 99.8% (67.3%) | 69.4% | — |
| `10g_k4_dn_clsb_span_rec` (density) | `10g` | **INVALID** | 90.32 | 90.69 | 18.26 | 22.77 | 22.72 | 17.50/20 | 4.00/4 | 21 / 21 | 74.3% | 0.683 / 0.846 | 0.846 | 100.0% (80.0%) | 26.6% | — |
| `10g_k8_dn_clsb_span_rec` (density) | `10g` | **INVALID** | 89.90 | 90.31 | 18.17 | 22.85 | 22.26 | 17.42/20 | 5.99/6 | 22 / 20 | 71.0% | 0.733 / 0.829 | 0.813 | 100.0% (78.2%) | 26.1% | — |
| `10g_k8_oq_legacy_msu` (legacy unsigned) | `10g` | **INVALID** | 79.00 | 80.02 | 18.22 | 20.25 | 12.64 | 19.74/20 | 5.97/6 | 28 / 24 | 75.1% | 0.624 / 0.711 | unknown | 100.0% (69.5%) | 70.5% | — |
| `10g_k8_dn_legacy_msu` (legacy unsigned) | `10g` | **INVALID** | 73.69 | 76.59 | 18.01 | 22.65 | 11.88 | 15.44/20 | 4.00/4 | 12 / 12 | 52.1% | 0.651 / 0.853 | unknown | 100.0% (53.7%) | 16.5% | — |
| `9g_no_glycine_k4_oq` (no soybean) | `9g_no_glycine` | VALID | **92.72** | 92.27 | 18.69 | **22.40** | 22.16 | **11.97/12** | 5.98/6 | **29 / 27** | 91.7% | **0.707 / 0.830** | 0.789 | — | **90.0%** | — |
| `9g_no_glycine_k8_oq` (no soybean) | `9g_no_glycine` | VALID | 92.34 | 91.83 | 18.57 | 22.03 | **22.27** | 11.96/12 | 5.98/6 | 33 / 25 | **91.9%** | 0.643 / 0.825 | **0.796** | — | 88.9% | — |

### Formal External Tool Comparison (AGORA 3.1 `plants`/`basic` + Independent OrthoFinder 3.1.5 HOGs, `results/scored/common/scoreboard.tsv`)

AGORA uses fully independent OrthoFinder 3.1.5 hierarchical orthogroups (official defaults `-M msa -A famsa -T fasttree`, built separately on `10g` and `9g_no_glycine` with zero leakage from PANCAKE outputs or Table S1; `9g_no_glycine` reuses only the 81 non-soybean BLAST pairs via OrthoFinder `-b`). Both the multi-stage plant workflow (`agora-plants.py`) and the baseline (`agora-basic.py`) were executed in duplicate on each panel (all 4 `rep1`/`rep2` native `ancGenome.*.list.bz2` outputs are 100% byte-identical). The ~13 Mya `A5->Glycine_max` WGD annotation is identically supplied from the protocol `ploidy.tsv` on `10g`.

| Panel | Run | Gate 0 | `RI_100` | Raw score | D2 (25) | D3 (25) | D4 | D5 | CAR (`A8/A7`) | `A8/A7` ARI | `A8` sF1 | Major CAR share | Soybean DCS prec. (cov.) | `Mt` cov. | LGO ARI |
|---|---|---|---:|---:|---:|---:|---:|---:|---|---|---:|---:|---|---:|---:|
| `10g` | **PANCAKE `10g_k4_oq` (medoid)** | VALID | **91.28** | 90.45/100 | **21.90** | 21.18 | **19.93/20** | **9.33/10** | **30 / 23** | **0.669 / 0.796** | 0.733 | **99.8%** | **100.0%** (84.3%) | 83.4% | **0.834** |
| `10g` | PANCAKE `10g_k8_oq_ref` (legacy ref) | VALID | 89.92 | 89.07/100 | 20.61 | **21.57** | 19.82/20 | 9.16/10 | 31 / 28 | 0.637 / **0.807** | **0.750** | 99.6% | **100.0%** (77.5%) | 78.7% | 0.791 |
| `10g` | **PANCAKE `10g_k8_oq` (default medoid)** | VALID | **89.62** | 88.81/100 | 20.61 | 21.31 | 19.82/20 | 9.16/10 | 31 / 28 | 0.637 / **0.807** | 0.729 | 99.6% | **100.0%** (77.5%) | 78.7% | 0.791 |
| `10g` | AGORA `plants` + OrthoFinder HOG | VALID | **81.44** | 71.67/100 | 17.29 | 21.13 | 19.31/20 | 6.00/10 | 13,267 / 9,172 | 0.299 / 0.579 | 0.570 | 57.5% | 99.2% (**99.3%**) | 89.4% | 0.562 |
| `10g` | AGORA `basic` + OrthoFinder HOG | VALID | **76.83** | 67.61/100 | 13.55 | 20.71 | 18.97/20 | 6.43/10 | 13,264 / 9,073 | 0.182 / 0.192 | 0.642 | 54.3% | 99.3% (**99.7%**) | **92.3%** | 0.689 |
| `9g_no_glycine` | **PANCAKE `9g_no_glycine_k4_oq`** | VALID | **92.72** | 81.20/88 | **22.40** | 22.16 | **11.97/12** | **5.98/6** | **29 / 27** | **0.707 / 0.830** | 0.789 | **99.3%** | — | 90.0% | — |
| `9g_no_glycine` | PANCAKE `9g_no_glycine_k8_oq` | VALID | **92.34** | 80.81/88 | 22.03 | **22.27** | 11.96/12 | **5.98/6** | 33 / 25 | 0.643 / 0.825 | **0.796** | 99.1% | — | 88.9% | — |
| `9g_no_glycine` | AGORA `plants` + OrthoFinder HOG | VALID | **81.31** | 61.80/88 | 17.15 | 21.44 | 11.38/12 | 3.93/6 | 12,448 / 8,285 | 0.323 / 0.530 | 0.584 | 64.7% | — | 90.8% | — |
| `9g_no_glycine` | AGORA `basic` + OrthoFinder HOG | VALID | **74.36** | 56.51/88 | 13.30 | 20.54 | 11.08/12 | 3.63/6 | 12,578 / 8,286 | 0.174 / 0.229 | 0.630 | 52.5% | — | **91.3%** | — |

Key observations:
- **PANCAKE leads across every dimension (D1–D5) on the 10-genome legume WGD panel (`+8.18` to `+11.41` points)**: In the fully symmetric `10g` 100/100 comparison, PANCAKE `k4_oq` (**`91.28`**) and panel-default `k8_oq` (**`89.62`**) lead not only in global partitioning D2 (`21.90` / `20.61` vs. AGORA `17.29` / `13.55`) and cohesion/LGO stability D5 (`9.33` / `9.16` vs. `6.00` / `6.43`; LGO ARI `0.834` / `0.791` vs. `0.562` / `0.689`), but also **overtake both AGORA `plants` and `basic` on D3 signed adjacency and orientation** (`10g`: **`21.31` / `21.18`** vs. `21.13` / `20.71`, `A8` sF1 **`0.729–0.750`** vs. `0.570` / `0.642`; `9g_no_glycine`: **`22.27` / `22.16`** vs. `21.44` / `20.54`). At the deep `A8` node—which simultaneously compounds the ~58 Mya papilionoid paleopolyploidy, the ~13 Mya soybean WGD, the draft pigeonpea assembly, and high-density *Medicago* annotation—single-gene AGORA shatters into `13,267` CARs (major CAR share only `57.5%`), breaking signed adjacencies along the certified Table S1 marker order.
- **Independent OrthoFinder HOGs validate D4 scoring fairness**: On the 600 soybean `Gm1`/`Gm2` DCS pairs, AGORA `plants`/`basic` achieve **`99.2%–99.3%` precision and `99.3%–99.7%` two-copy coverage** (`D4 = 19.31 / 18.97`), while PANCAKE achieves **`100.0%` zero-error precision (`77.5%–84.3%` coverage)** directly from syntenic backbones without MSAs or single-gene trees (`D4 = 19.93 / 19.82`).
- **Computational cost of gene-tree workflows**: On this 10-genome legume panel, OrthoFinder `-M msa` with `mafft` triggers `dvtditr` iterative refinement on large plant gene families (200–499 sequences) and consumes ~20 GiB RAM. Even after switching to OrthoFinder 3.1.5's `-A famsa -T fasttree`, the pipeline requires ~28 min for DIAMOND + 26.5 min for gene-tree inference/reconciliation (`3,271.7 s` end-to-end in [`../results/scaling_report.json`](../results/scaling_report.json)) + ~3.6–6 min for AGORA, whereas PANCAKE `multigenome` + `contiguous` completes chromosome-scale ancestral reconstruction above pairwise `coll` in ~1 min (`58.2 s` + `4.5 s`, peak RSS `1.08 GiB`).

## Directory Layout

```text
inputs/     tree.nwk, ploidy.tsv, tree_9g_no_glycine.nwk, ploidy_9g_no_glycine.tsv,
            panel_genomes.tsv, paper_targets.json, scoring_rubric.json,
            paper_table_s1_{markers,genes}.tsv, paper_table_s2_{markers,genes}.tsv,
            table_s1_crosswalk_audit.json
scripts/    download_genomes.py / parse_paper_tables.py / prepare_panel.py /
            run_all_pairs.py / run_multigenome.py / evaluate_structure.py /
            score_rubric.py / score_all.py / score_common.py /
            run_orthofinder.py / prepare_agora_orthofinder.py / run_agora.py /
            export_agora.py / render_summary_figure.py
results/    14 evaluation JSONs with _block_purity.tsv / _car_composition.tsv /
            _adjacencies.tsv, scored/{,common/}scoreboard.{tsv,json}
html/       legume_ren2019_{orthquota,density}_{qc,evolution,filmstrip}.html (2 report triplets)
figures/    legume_ren2019_summary.{png,svg}, karyotype_tree_k8_{orthquota,density}.{png,svg}
logs/       DIAMOND, pancake coll, OrthoFinder, and AGORA logs
run.sh      prepare|pairs|multigenome|evaluate|score|common|external|html|figures|check|full
```

## Quick Reproduction

```bash
bash run.sh check      # Verify deliverables, core structural invariants, protocol flags, and scoreboards
bash run.sh score      # Run legume_ren2019_v1.0 five-dimensional scoring and common-bundle round-trip check
bash run.sh external   # Independent OrthoFinder 3.1.5 (famsa+fasttree) HOGs + AGORA 3.1 + common scoreboard
bash run.sh common     # Rebuild PANCAKE vs. AGORA common scoreboard from cached runs and external bundles
bash run.sh evaluate   # Re-run all 14 structural evaluations on cached multigenome runs
bash run.sh html       # Regenerate the 6 native HTML reports and static tree figures
bash run.sh full       # End-to-end reproduction (download, 55 pairs BLAST+coll, multigenome, evaluate, score, figures)
```
