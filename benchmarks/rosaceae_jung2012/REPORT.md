# Rosaceae Generalization Benchmark (Jung et al. 2012, Literature-Audited)

## Overview of Independent Five-Dimensional Scoring (`rosaceae_jung2012_v1.0`)

This benchmark applies a pipeline-agnostic, five-dimensional scoring rubric (see `inputs/scoring_rubric.json`) that strictly isolates reference truth from reconstruction inputs, with explicit revisions and provenance for reference discrepancies documented in subsequent studies of Jung et al. (2012):

- **ARK9 revision (adopted from Jung et al. 2012; revised per Ireland et al. 2021, `PMC8644841`)**: Chromosome-level sequencing of *Gillenia trifoliata* ($x = 9$) demonstrated that `Chr05` corresponds end-to-end to apple `Chr12/04/14`. Accordingly, Jung Fig. 4 `A6 (6c)` and `A8 (7a+7b)` are merged into `ARK6`, and `A1[1c]` (`ARK2`, lower `Pp01` / `Mdo 8/15`) is separated from `A1[8,a,8b]` (`ARK9`, `Pp08`), resolving the internal arithmetic contradiction in Jung Fig. 4 that left 10 pre-WGD apple chromosomes. The original Jung Fig. 4 partition is retained as a zero-weight diagnostic column for comparison.
- **Independent 1:1 / 1:1:2 RBH markers replacing legacy `Fve` coordinate matching**: Direct coordinate inspection shows that Table S1 of Jung et al. (2012) used beta *F. vesca* `FvH4` pseudochromosome coordinates that exceed RefSeq `FraVesHawaii_1.0` lengths on 5/7 chromosomes; peach (v1.0 vs NCBIv2) is likewise shifted, and only apple (`MalDomGD1.0`) matches Table S1 coordinates exactly (Darwish et al. 2015; Verde et al. 2017). The updated evaluation uses 766 independent collinear RBH markers (`11,895` genes; `628` multi-lineage parsimony-certified directed adjacencies) and 565 curated canonical apple WGD homeolog pairs (excluding 170 ancient $\gamma$-paralog or misassembly noise pairs from the 735 raw pairs; Daccord et al. 2017).
- **Table 4 absolute break counts and bare `n = 9` / `49 CAR` demoted to zero-weight diagnostics**: *F. vesca* v4.0 (Edger et al. 2018) and apple `GDDH13` (Daccord et al. 2017) showed extensive scaffolding errors in early short-read drafts. Gate 0 enforces graph invariants, complete extant chromosome sets (`7 / 8 / 17`), and three-genus marker coverage $\ge 50\%$, directly disqualifying low-coverage collapsed controls (`k120_d05_m120` has only `4.2%` coverage).

> **Note on authoritative frozen unified baseline**: The tables below report the panel-specific Rosaceae sweep runs (`results/scored/` and `results/scored/common/`, using `min_block_density = 0.0`). Under the frozen zero-tuning unified default across all nine benchmarks ([`../results/cross_benchmark_report.json`](../results/cross_benchmark_report.json), `k = 8`, `min_block_density = 0.5`, `block_filter = orthology_quota`, `min_block_columns = 120`, `block_atom_order = medoid`), PANCAKE (`pancake_default`) achieves `RI_100 = 83.11` (`RI_100_singleton_debiased = 83.11`, `D1_2 = 5.96`, `D2 = 20.77`, `D3 = 23.18`, `D4 = 14.76`, `D5 = 8.47`, `22` CARs, `coverage = 94.17%`, `ARK9 ARI = 0.7854`, `signed_f1 = 0.8628`), outperforming the best AGORA configuration (`agora_nhx_plants`, `RI_100 = 74.05`, `4,920` CARs / `573` non-singleton, `ARK9 ARI = 0.1962`, `signed_f1 = 0.8576`). Separating D3 into model-internal parsimony consistency (`D3_1 + D3_2`, max 17) versus the independent published ARK9 reference (`D3_3`, max 8) in [`../results/d3_channel_split.json`](../results/d3_channel_split.json) gives `pancake_default` `15.52 / 17` (`91.29%`) and `7.66 / 8` (`95.75%`), with `RI_100_independent_d3_only = 81.15` and `RI_100_strict_parsimony_free = 80.90` (vs `70.41` and `68.31` for `agora_nhx_plants`).

| Run | Gate 0 | Total / 100 | D1 (20) | D2 (25) | D3 (25) | D4 (20) | D5 | CARs | 3-Genus Cov | ARK9 ARI | Raw Jung ARI (0 wt) | RBH WGD |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `contig_k4_d0_m120` | VALID | **87.46** | 19.53 | 21.48 | 17.99 | 19.61 | 8.84/10 | 20 | 77.8% | 0.8387 | 0.7639 | 100.0% |
| `contig_k4_d0_m210` | VALID | **87.07** | 19.67 | 21.46 | 16.96 | 19.72 | 9.27/10 | 17 | 76.1% | 0.8430 | 0.7763 | 100.0% |
| `contig_k4_d0_m60` | VALID | **84.33** | 19.50 | 20.77 | 17.30 | 19.45 | 6.46/9 | 30 | 80.3% | 0.7715 | 0.6945 | 100.0% |
| `contig_k8_d0_m120` | VALID | **83.32** | 19.39 | 21.11 | 17.31 | 17.46 | 5.54/7 | 23 | 72.2% | 0.7987 | 0.7208 | 100.0% |
| `contig_k8_d0_m120_blind` | VALID | **83.15** | 19.39 | 21.11 | 17.31 | 17.46 | 4.54/6 | 23 | 72.2% | 0.7987 | 0.7208 | 100.0% |
| `contig_k8_d0_m60` | VALID | **82.45** | 19.35 | 20.85 | 17.60 | 17.46 | 3.89/6 | 28 | 73.6% | 0.7808 | 0.6982 | 100.0% |
| `contig_k120_d05_m120` | INVALID | INVALID (55.52) | 8.90 | 17.35 | 11.41 | 9.64 | 6.00/6 | 11 | 4.2% | 0.7289 | 0.6846 | 100.0% |
| `msu_k4_d0_m210` | VALID | **84.09** | 19.37 | 22.22 | 13.66 | 19.39 | 9.45/10 | 12 | 71.4% | 0.9185 | 0.8027 | 99.7% |
| `msu_k4_d0_m70_l20` | VALID | **82.25** | 19.64 | 21.70 | 13.55 | 19.57 | 4.51/6 | 23 | 79.2% | 0.8646 | 0.7461 | 99.8% |
| `msu_k8_d0_m120` | VALID | **79.83** | 19.14 | 21.68 | 13.71 | 16.95 | 5.96/7 | 19 | 69.8% | 0.8586 | 0.7414 | 99.7% |
| `msu_k120_d05_m120` | INVALID | INVALID (47.31) | 8.90 | 17.03 | 5.56 | 7.93 | 6.00/6 | 8 | 4.2% | 0.7005 | 0.6622 | 100.0% |

## Pipeline-Agnostic Common Scoring and External Tools

The common export bundle consists of `leaf_blocks.tsv`, `ancestral_karyotype.json`, `branch_wgd.tsv`, and `atoms.tsv`; the last file explicitly stores atom-to-block-to-extant-gene membership with no sparse-interval interpolation. Coordinates are uniformly declared as 1-based inclusive `gene_order` intervals. AGORA bundles additionally ship `run_manifest.json` recording tool/orthogroup versions, native commands, and SHA-256 checksums for all inputs.

Common D3 locates independent markers by `(atom_rank, canonical_column_rank)`, sequentially applying local atom orientation and enclosing block/CAR orientation; exact co-located markers form ambiguous tie groups and never produce adjacencies sorted by text ID. Scoring blends consecutive signed marker-graph F1 with end-to-end relative order across all certified pairs. The primary score `RI_100` excludes the 12-point native block purity item (D1.1) because single-gene blocks trivially score 100%; both the original raw score and D1.1 are retained as diagnostics. For PANCAKE, the default `medoid` rows reorder atoms only within the ancestral catalog—restricting candidates to diploid references, inserting missing atoms by projection quantile, and locking polarity via Kendall counts—whereas `reference` rows retain the original catalog order. Both rows are identical on every metric except D3. At the time of adopting safe `medoid` as default, `evaluate + check` was re-run across the other eight benchmarks (9/9 passing together with Rosaceae, with no diff in tracked `results/` on the other eight panels).

| Run | Input Class | Atom Order | Gate 0 | RI / 100 | Raw Score | D2 (25) | D3 (25) | D4 (20) | D5 | CARs | 3-Genus Cov | ARK9 ARI | LMO ARI | Deterministic |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `pancake_contig_k4_d0_m120` | `native_raw_DIAMOND` | `medoid` | VALID | 91.45 | 92.09/100 | 21.48 | 22.63 | 19.61 | 8.84/10 | 20 | 77.8% | 0.8387 | 0.9617 | True |
| `pancake_contig_k4_d0_m120_reference` | `native_raw_DIAMOND` | `reference` | VALID | 90.27 | 91.05/100 | 21.48 | 21.59 | 19.61 | 8.84/10 | 20 | 77.8% | 0.8387 | 0.9617 | True |
| `pancake_contig_k8_d0_m120` | `native_raw_DIAMOND` | `medoid` | VALID | 87.49 | 86.14/97 | 21.11 | 22.63 | 17.46 | 5.54/7 | 23 | 72.2% | 0.7987 | unknown | True |
| `pancake_contig_k8_d0_m120_reference` | `native_raw_DIAMOND` | `reference` | VALID | 86.64 | 85.42/97 | 21.11 | 21.91 | 17.46 | 5.54/7 | 23 | 72.2% | 0.7987 | unknown | True |
| `agora_of_plants_4g` | `independent_HOG_formal` | `not_applicable` | VALID | 73.71 | 76.85/100 | 15.69 | 22.51 | 14.58 | 4.22/10 | 5338 | 100.0% | 0.2210 | 0.5866 | True |
| `agora_of_basic_4g` | `independent_HOG_formal` | `not_applicable` | VALID | 67.49 | 71.38/100 | 13.13 | 21.59 | 14.20 | 2.63/10 | 5431 | 100.0% | 0.0896 | 0.4485 | True |
| `agora_plants_4g` | `RBH_reference_matched_diagnostic` | `not_applicable` | VALID | 80.76 | 83.07/100 | 17.34 | 23.47 | 16.42 | 5.88/10 | 1772 | 100.0% | 0.3552 | 0.7993 | True |
| `agora_basic_4g` | `RBH_reference_matched_diagnostic` | `not_applicable` | VALID | 77.01 | 79.77/100 | 15.61 | 23.43 | 15.95 | 4.84/10 | 1891 | 100.0% | 0.1928 | 0.9482 | True |

`RBH_reference_matched_diagnostic` runs feed AGORA orthogroups built by the same RBH builder as the evaluation markers; they verify adapter fidelity and input consistency only and are excluded from formal rankings. Formal external runs use hierarchical orthogroups independently inferred by OrthoFinder 3.1.5, evaluated across 4-genome, 3-genome, and replicate runs. AGORA's branch WGD annotations come from protocol `ploidy.tsv` rather than AGORA's own WGD inference.

WGDI 0.75 `-ak` requires the user to supply a pre-defined `ancestor` chromosome framework for reordering and relabeling, so it cannot produce a reference-leakage-free independent reconstruction and is omitted from the ranking table. While the panel-local `run.sh external` harness runs AGORA 3.1 only (and RACCROCHE has no local installation), the cross-benchmark external-comparator suite ([`../results/external_comparators_report.json`](../results/external_comparators_report.json)) subsequently evaluated **DESCHRAMBLER** (`RI_100 = 83.75`, `78.07` blind without WGD prior, `D2 = 18.77`, `D3 = 23.57`, `D4 = 16.65`, `D5 = 6.71`, `56` CARs, `ARK9 ARI = 0.4508`, `signed_f1 = 0.8835`) and **MGRA2 v2.3.0 beta** (`RI_100 = 82.74`, `77.06` blind without WGD prior, `D2 = 16.24`, `D3 = 23.19`, `D4 = 17.28`, `D5 = 8.11`, `12` CARs, `ARK9 ARI = 0.4251`, `signed_f1 = 0.8569`) on `rosaceae_jung2012` using independent OrthoFinder 3.1.5 HOGs chained via GRIMM-Synteny (`219` syntenic blocks); IAGS was excluded due to its hard dependency on the commercial Gurobi Optimizer.

## Legacy `msu` Reconstruction Summary (Retained for Reference)

The tables in this section match the machine-readable per-run `results/<tag>/summary.json`, `results/<tag>/baseline_structure.json`, and `results/scored/scoreboard.json` artifacts. A CAR is a contiguous ancestral region and does not automatically equal a biological chromosome count; weakly supported fragments are never forcibly closed to reproduce `n = 9` or `49`. Because historical review demonstrated error cancellation behind the legacy `n = 9` result, regression acceptance uses structural concordance rather than an isolated CAR count.

| Run | Root CARs | Major + Frag | MSU Catalog | Root-Placed | S1 Same-Ancestral | `a2a041b` ARI |
|---|---:|---:|---:|---:|---:|---:|
| Protocol default `k8_d0_m120` | 19 | 13+6 | 46 | 45 | 612/943 (64.9%) | 0.9220 |
| k4 sensitivity `k4_d0_m210` | 12 | 10+2 | 33 | 33 | 653/1035 (63.1%) | 0.9553 |
| 3-genome `k4_3g_m210` | 13 | 10+3 | 36 | 36 | unknown | unknown |
| m70 diagnostic `k4_d0_m70` | 20 | 12+8 | 58 | 46 | 587/1040 (56.4%) | 0.8172 |
| Low locus threshold `k4_d0_m70_l20` | 23 | 12+11 | 58 | 58 | 648/1078 (60.1%) | 0.6825 |

## Structural Regression Relative to `a2a041b`

The reference is the apple-side OR-to-ancestral-chromosome mapping produced by commit `a2a041b` on fixed inputs (`inputs/baseline_a2a041b/`). ARI, weighted purity, and completeness measure structural drift relative to that stable baseline only and are **not independent paper ground truth**. Legacy regression acceptance requires `ARI >= 0.90`, `weighted_pred_purity >= 0.90`, `completeness >= 0.89`, at least 800 comparable ORs, and all 17 apple chromosomes intact.

| Run | ARI | Weighted Purity | Completeness | Comparable ORs | Mdo Chromosomes |
|---|---:|---:|---:|---:|---:|
| `k8_d0_m120` | 0.9220 | 0.9315 | 0.9460 | 817 | 17 |
| `k4_d0_m210` | 0.9553 | 0.9924 | 0.9472 | 1050 | 17 |

## Table 4 Comparison (`k4` Sensitivity)

| Genome | Block Breaks | MSU-Order Breaks | Paper Breaks | Block Breaks / 10 Mb | Paper Breaks / 10 Mb |
|---|---:|---:|---:|---:|---:|
| Fve | 82 | 27 | 127 | 4.14 | 6.41 |
| Ppe | 39 | 25 | 91 | 1.73 | 4.03 |
| Mdo | 66 | 47 | 158 | 1.25 | 3.00 |

The abstraction layer of the paper's breakpoints does not strictly coincide with PANCAKE's layers; block-level present-run breaks and collapsed `msu_order` breaks are displayed side by side, and absolute differences are not interpreted as event accuracy.

## Scale Sweep and Diagnostics

| Run | `scale` | `m` | Root CARs | Major + Frag | Catalog | Placed | S1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `k2_d0_m30` | 2 | 30 | 21 | 12+9 | 61 | 49 | 56.5% |
| `k2_d0_m120` | 2 | 120 | 20 | 12+8 | 49 | 48 | 57.0% |
| `k3_d0_m30` | 3 | 30 | 19 | 12+7 | 58 | 49 | 61.3% |
| `k3_d0_m120` | 3 | 120 | 18 | 12+6 | 49 | 48 | 61.7% |
| `k4_d0_m30` | 4 | 30 | 20 | 12+8 | 58 | 46 | 56.4% |
| `k4_d0_m120` | 4 | 120 | 20 | 13+7 | 47 | 45 | 56.3% |
| `k4_d0_m210` | 4 | 210 | 12 | 10+2 | 33 | 33 | 63.1% |
| `k8_d0_m120` | 8 | 120 | 19 | 13+6 | 46 | 45 | 64.9% |
| `k8_d0_m180` | 8 | 180 | 17 | 12+5 | 40 | 40 | 65.1% |
| `k120_d05_m120` | 120 | 120 | 8 | 2+6 | 11 | 11 | 88.2% |

`k4_d0_m70` and `k4_d0_m70_l20` are retained purely to examine the trade-off between catalog size and leaf visibility and are not primary acceptance runs. The legacy "49 catalog / 49 visible" hard gate was retired because it can likewise arise from error cancellation and shifting filter denominators and cannot be evaluated independently of structural concordance.

## Regression Fixes

- All three HTML artifacts are now generated uniformly via `pancake report atlas|evolution|filmstrip`, removing the legacy `make_atlas_htmls.py` internal API dependency.
- Prior filtering-policy changes silently shifted deeply diverged panel inputs; the harness now explicitly records and pins `orthology_quota` rather than relying on implicit historical defaults.
- Self-spanned endpoint filtering is confined to its originally validated small-scale regime, preventing long-range homologous continuity at larger scales from being misclassified as absent endpoints.
- Allopolyploids are split only when every chromosome is resolvable and at least two parental lineages are supported; partial parental evidence retains the original polyploid leaf and records unplaced chromosomes in `unresolved_subgenome_chromosomes`.
- Legacy hardcoded `n = 9`, `49 CAR`, figure captions, and report numbers have been removed; figure titles, rings, and color bands are generated dynamically from the current CAR count.

## HTML Reports and Figures

- `html/rosaceae_jung2012_qc.html`: Native anchor-block QC atlas.
- `html/rosaceae_jung2012_evolution.html`: Evolutionary report generated with the same parameters as the `k4` sensitivity run.
- `html/rosaceae_jung2012_filmstrip.html`: Branch-intermediate filmstrip generated from the same evolution report.
- `figures/<tag>/figure4_analogue.{png,svg,pdf}` and `figure5_analogue`: Static analogue figures rendered from the current reconstruction (not reproductions of the original publication figures).

QC summary (`html/rosaceae_jung2012_qc.summary.json`): 4 genomes / 128,793 genes / 410 families / 2,023 instances; plain fraction = `67.9%`, partition span = `83.7%`, full-evidence span = `88.2%`.

## Limitations

- Jung et al. (2012) did not provide a per-gene membership table for their 49 CARs; this report does not treat MSU counts as a complete ground truth for those CARs.
- Table S1 provides coordinate-level independent checks only; missing or non-comparable entries are reported as `unknown` rather than scored as 0.
- The legacy baseline-relative ARI measures drift against a stable historical model (`a2a041b`) and does not replace an independent per-OR Figure 4 (`A1`–`A9`) truth table, which is unavailable in machine-readable form.
- External-tool evaluations represent full-stack comparisons: AGORA uses OrthoFinder HOGs (and DESCHRAMBLER/MGRA2 in the external-comparator suite use OrthoFinder HOGs chained with GRIMM-Synteny), whereas PANCAKE uses native DIAMOND / `coll` / `multigenome`; total score differences cannot be attributed exclusively to the final CAR assembler.
- This panel report covers the Rosaceae-specific runs; unified cross-benchmark common-bundle results across all nine panels are documented in [`../results/cross_benchmark_report.json`](../results/cross_benchmark_report.json). Because each benchmark defines its own reference denominators and rubric, total scores across different datasets should not be pooled into a single ranking.

## Reproduction

```bash
bash run.sh prepare
bash run.sh pairs
bash run.sh full
bash run.sh external
bash run.sh check
```

`k4` sensitivity tag: `k4_d0_m210`; protocol default tag: `k8_d0_m120`.
Intermediate caches reside under `data/_cache/rosaceae_jung2012/`.
