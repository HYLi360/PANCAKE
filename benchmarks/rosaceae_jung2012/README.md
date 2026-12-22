# Rosaceae Generalization Benchmark (Jung et al. 2012)

**Question**: Can PANCAKE's all-pairs multigenome -> ancestral pipeline independently reconstruct an ancestral karyotype compatible with Jung et al. (2012) on the strawberry, peach, apple, and grape outgroup panel while maintaining reproducible coordinate-level and structure-level regression checks?

**Current conclusion**: A pipeline-agnostic, five-dimensional independent scoring framework (`inputs/scoring_rubric.json`, `scripts/evaluate_structure.py`, `scripts/score_all.py`) has been established, together with a literature audit of the Jung et al. (2012) reference values (adopted from Jung et al. 2012; ARK9 revised per *Gillenia trifoliata* in Ireland et al. 2021, `PMC8644841`; assembly-mismatched `Fve` Table S1 coordinates replaced with 766 zero-leakage independent RBH markers and 565 curated canonical apple WGD homeolog pairs). On the panel-specific runs tracked here, the highest-scoring mainline `contiguous` run reaches **`87.46 / 100`** (`contig_k4_d0_m120`: zero chimeric cross-chromosome edges, `ARK9 ARI = 0.8387`, `RBH WGD = 100.0%`, `LMO ARI = 0.9617`); the protocol-default panel run `contig_k8_d0_m120` scores **`83.32 / 100`** (blind test without `ploidy.tsv`: **`83.15 / 100`**, accurately detecting the `Spiraeoideae->Mdo` WGD); and the low-coverage degenerate control `k120_d05_m120` is accurately rejected by Gate 0 as `INVALID`.

> **Authoritative frozen unified baseline**: The tables below document the panel-specific Rosaceae sweep runs (`results/scored/` and `results/scored/common/`, with `min_block_density = 0.0`). For cross-benchmark comparisons under the single frozen zero-tuning default configuration (`min_segment_columns = 8`, `min_block_density = 0.5`, `block_filter = orthology_quota`, `min_block_columns = 120`, `block_atom_order = medoid`), see [`../results/cross_benchmark_report.json`](../results/cross_benchmark_report.json), where `pancake_default` scores `RI_100 = 83.11` (`RI_100_singleton_debiased = 83.11`, `D1_2 = 5.96`, `D2 = 20.77`, `D3 = 23.18`, `D4 = 14.76`, `D5 = 8.47`, `22` CARs, `coverage = 94.17%`, `ARK9 ARI = 0.7854`, `signed_f1 = 0.8628`) versus the strongest AGORA variant `agora_nhx_plants` (`RI_100 = 74.05`, `4,920` CARs / `573` non-singleton, `ARK9 ARI = 0.1962`, `signed_f1 = 0.8576`). Under the D3 channel split ([`../results/d3_channel_split.json`](../results/d3_channel_split.json)), `pancake_default` scores `15.52 / 17` (`91.29%`) on model-internal parsimony consistency (`D3_1 + D3_2`) and `7.66 / 8` (`95.75%`) on the independent published ARK9 reference (`D3_3`), yielding `RI_100_independent_d3_only = 81.15` and `RI_100_strict_parsimony_free = 80.90` (vs `70.41` and `68.31` for `agora_nhx_plants`). Cross-benchmark DESCHRAMBLER and MGRA2 evaluations are recorded in [`../results/external_comparators_report.json`](../results/external_comparators_report.json), end-to-end byte-identical determinism in [`../results/e2e_determinism_report.json`](../results/e2e_determinism_report.json), and runtime/memory scaling (`51.7 s` / `0.70 GiB` peak RSS, `45.5x` faster end-to-end than OrthoFinder + AGORA at `2,351.3 s`) in [`../results/scaling_report.json`](../results/scaling_report.json).

## Independent Five-Dimensional Scoring Results (`rosaceae_jung2012_v1.0`)

| Run | Gate 0 | Total / 100 | D1 Block Purity (20) | D2 Partition (25) | D3 Adjacency & Orientation (25) | D4 WGD & Landmarks (20) | D5 Robustness (10) | Root CARs | 3-Genus Coverage | ARK9 ARI | Raw Jung ARI (0 wt) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `contig_k4_d0_m120` | VALID | **87.46** | 19.53 | 21.48 | 17.99 | 19.61 | 8.84/10 | 20 | 77.8% | 0.8387 | 0.7639 |
| `contig_k4_d0_m210` | VALID | **87.07** | 19.67 | 21.46 | 16.96 | 19.72 | 9.27/10 | 17 | 76.1% | 0.8430 | 0.7763 |
| `contig_k4_d0_m60` | VALID | **84.33** | 19.50 | 20.77 | 17.30 | 19.45 | 6.46/9 | 30 | 80.3% | 0.7715 | 0.6945 |
| `msu_k4_d0_m210` (legacy undirected) | VALID | **84.09** | 19.37 | 22.22 | 13.66 | 19.39 | 9.45/10 | 12 | 71.4% | 0.9185 | 0.8027 |
| `contig_k8_d0_m120` (protocol default) | VALID | **83.32** | 19.39 | 21.11 | 17.31 | 17.46 | 5.54/7 | 23 | 72.2% | 0.7987 | 0.7208 |
| `contig_k8_d0_m120_blind` (no ploidy) | VALID | **83.15** | 19.39 | 21.11 | 17.31 | 17.46 | 4.54/6 | 23 | 72.2% | 0.7987 | 0.7208 |
| `contig_k8_d0_m60` | VALID | **82.45** | 19.35 | 20.85 | 17.60 | 17.46 | 3.89/6 | 28 | 73.6% | 0.7808 | 0.6982 |
| `msu_k4_d0_m70_l20` | VALID | **82.25** | 19.64 | 21.70 | 13.55 | 19.57 | 4.51/6 | 23 | 79.2% | 0.8646 | 0.7461 |
| `msu_k8_d0_m120` (legacy protocol default) | VALID | **79.83** | 19.14 | 21.68 | 13.71 | 16.95 | 5.96/7 | 19 | 69.8% | 0.8586 | 0.7414 |
| `contig_k120_d05_m120` (degenerate control) | **INVALID** | 55.52 | 8.90 | 17.35 | 11.41 | 9.64 | 6.00/6 | 11 | **4.2%** | 0.7289 | 0.6846 |
| `msu_k120_d05_m120` (degenerate control) | **INVALID** | 47.31 | 8.90 | 17.03 | 5.56 | 7.93 | 6.00/6 | 8 | **4.2%** | 0.7005 | 0.6622 |

## Pipeline-Agnostic Common Scoring and External Tools

The common evaluation entry point is `scripts/evaluate_structure.py --export-dir`. Each tool only needs to export four files: `leaf_blocks.tsv` (extant block positions), `ancestral_karyotype.json` (ancestral CARs and block orientations), `branch_wgd.tsv` (branch WGD calls and provenance), and `atoms.tsv` (explicit atom-to-block-to-extant-gene membership). Coordinate metadata are fixed to 1-based inclusive `gene_order` intervals; evaluation never uses sparse-interval interpolation, and repeated `atom_id` rows belonging to different species are all preserved. AGORA exports additionally include `run_manifest.json`, recording tool/orthogroup versions, native CLI commands, and SHA-256 digests of all inputs.

The common protocol applies two adjustments specifically for cross-tool fairness:

- **D3 unified at independent marker-order resolution**: Markers are positioned by `(atom_rank, canonical_column_rank)`, applying first the local atom orientation and then the enclosing block/CAR orientation. True co-located markers form ambiguous tie groups rather than generating artificial adjacencies sorted by text ID. Scoring blends consecutive signed marker-graph F1 with end-to-end relative order across all certified marker pairs.
- **Primary score `RI_100` excludes the 12-point native block purity item (D1.1)**: Single-gene blocks trivially receive a full score on native within-block purity, so D1.1 is retained only as a diagnostic; both the original raw score and the v1.0 table are preserved alongside `RI_100`.

`bash run.sh external` infers independent hierarchical orthogroups (HOGs) with OrthoFinder 3.1.5, then runs AGORA 3.1 `basic` and `plants` workflows on the 4-genome panel, the Malus-excluded 3-genome panel, and an independent replicate. `bash run.sh external-rbh` reproduces only the adapter diagnostic: its orthogroups come from the same RBH builder as the 766 evaluation markers and are excluded from formal rankings.

| Tool | Current Integration Status | Comparability Basis |
|---|---|---|
| AGORA 3.1 | Native execution and bundle export integrated in `run.sh external` | OrthoFinder HOGs are the formal input; branch WGD annotations come from protocol `ploidy.tsv` rather than AGORA inference |
| DESCHRAMBLER | Evaluated in cross-benchmark external-comparator suite ([`../results/external_comparators_report.json`](../results/external_comparators_report.json)) | Independent OrthoFinder 3.1.5 HOGs + GRIMM-Synteny chaining (`219` blocks); `RI_100 = 83.75` (`78.07` blind without WGD prior), `56` CARs, `ARK9 ARI = 0.4508`, `signed_f1 = 0.8835` |
| MGRA2 (2.3.0 beta) | Evaluated in cross-benchmark external-comparator suite ([`../results/external_comparators_report.json`](../results/external_comparators_report.json)); not invoked by panel-local `run.sh external` | Same independent OrthoFinder HOG + GRIMM-Synteny blocks; `RI_100 = 82.74` (`77.06` blind without WGD prior), `12` CARs, `ARK9 ARI = 0.4251`, `signed_f1 = 0.8569` |
| WGDI 0.75 | Verified `-ak` inputs and source code | Requires a user-supplied `ancestor` chromosome framework, so it cannot produce a reference-leakage-free independent score at the same level |
| IAGS | Excluded from external-comparator evaluation | Hard dependency on proprietary commercial Gurobi Optimizer (`gurobipy`) with no open-source solver backend |
| RACCROCHE | No local installation available | Not yet run |

Formal panel-local independent-HOG comparison (`results/scored/common/scoreboard.json`; all three have complete 4-genome, 3-genome, and determinism evaluations):

| Run | RI / 100 | D2 (25) | D3 (25) | D4 (20) | D5 (10) | CARs | ARK9 ARI | LMO ARI |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| PANCAKE `contig_k4_d0_m120` (default safe medoid) | **91.45** | **21.48** | **22.63** | **19.61** | **8.84** | 20 | **0.8387** | **0.9617** |
| AGORA plants + OrthoFinder HOG | 73.71 | 15.69 | 22.51 | 14.58 | 4.22 | 5,338 | 0.2210 | 0.5866 |
| AGORA basic + OrthoFinder HOG | 67.49 | 13.13 | 21.59 | 14.20 | 2.63 | 5,431 | 0.0896 | 0.4485 |

Lossless atom/column scoring raised the `k4` reference D3 score from `17.26` under the earlier coarse rubric to `21.59` (reducing unknown-orientation markers from `100` to `3` and orientation mismatches from `149` to `14` in the initial D3 transition check; in the current tracked `results/scored/common/pancake_contig_k4_d0_m120_reference/rubric_score.json`, `orientation_mismatch_vs_reference = 12`). Default safe `medoid` ordering further restricts candidates to diploid references, inserts missing atoms by projection quantile, and locks macroscopic polarity via Kendall counts, raising `k4` D3 by another `+1.04` to `22.63` while keeping D1, D2, D4, D5, CAR count, ARK9 ARI, and LMO ARI identical to `reference`. The corresponding `k8` transition is `21.91 -> 22.63`, likewise with zero global regression. At the time of switching to default safe `medoid`, all eight other benchmarks were re-run through `evaluate + check` (9/9 passing together with Rosaceae; full pytest suite was `1,011 passed` at that commit, now `1,116 passed` on the current repository baseline).

AGORA achieves local signed F1 values of `0.8247` (`plants`) and `0.7935` (`basic`), but its major-CAR anchor share is only `36.6%` (`0.3655`) and `7.1%` (`0.0705`), respectively, compared with `96.1%` (`0.9614`) for PANCAKE; AGORA's local adjacency accuracy and global karyotype fragmentation must therefore be interpreted separately.

Full panel-local common-scoring results are in [`REPORT.md`](REPORT.md) and `results/scored/common/scoreboard.json`. The common bundle contract has since been extended across all nine benchmarks in [`../results/cross_benchmark_report.json`](../results/cross_benchmark_report.json), though because each dataset defines its own reference denominators, total scores from different datasets should not be pooled into a single cross-dataset ranking.

## Legacy `msu` Regression Results (Retained for Reference)

| Run | Root CARs | Major + Fragment | MSU Catalog | Root-Placed CARs | S1 Same-Ancestral | `a2a041b` ARI |
|---|---:|---:|---:|---:|---:|---:|
| Protocol default `k8_d0_m120` | 19 | 13 + 6 | 46 | 45 | 64.9% | **0.9220** |
| k4 sensitivity `k4_d0_m210` | 12 | 10 + 2 | 33 | 33 | 63.1% | **0.9553** |
| 3-genome `k4_3g_m210` | 13 | 10 + 3 | 36 | 36 | n/a | n/a |
| m70 diagnostic `k4_d0_m70` | 20 | 12 + 8 | 58 | 46 | 56.4% | 0.8172 |
| Low locus threshold `k4_d0_m70_l20` | 23 | 12 + 11 | 58 | 58 | 60.1% | 0.6825 |
| `density=0.5` control `k120_d05_m120` | 8 | 2 + 6 | 11 | 11 | 88.2% | n/a |

Primary legacy regression acceptance requires all 17 apple chromosomes intact, S1 evaluable (`n_ors = 1399`), at least 800 comparable ORs, `ARI >= 0.90`, `weighted_pred_purity >= 0.90`, and `completeness >= 0.89`. Complete per-node, Table 4, sweep, and QC results are reported in [`REPORT.md`](REPORT.md).

### Metric Conventions

- **CAR != chromosome**: A CAR is a contiguous ancestral region; weak evidence remains open and segments are never forcibly merged merely to output `n = 9`.
- **Legacy `n = 9` is not an acceptance target**: Historical audits demonstrated error cancellation behind the legacy `n = 9` count. Legacy regression checks instead track ARI, weighted purity, and completeness against the stable `a2a041b` structure.
- **Baseline-relative metrics are not paper ground truth**: `inputs/baseline_a2a041b/` stores the apple-side OR mapping generated by commit `a2a041b` on fixed inputs solely for structural regression testing. A machine-readable per-OR truth table for Figure 4 (`A1`–`A9`) is not included in the paper's supplementary files.
- **Missing S1 is not zero**: When S1 is unevaluable, outputs record `unknown`; the 3-genome run omits apple and skips S1 by design.
- **The `m70` series is diagnostic only**: The legacy "49 catalog / 49 visible" hard gate was retired so catalog or visibility counts are never judged in isolation from structural accuracy.

## Fixes Landed in This Benchmark Harness

- **Native reports**: The three HTML deliverables are generated directly via `pancake report atlas|evolution|filmstrip`, removing dependencies on the deleted legacy internal renderer.
- **Explicit protocol**: `multigenome` records and pins `orthology_quota`, preventing implicit default changes from silently altering deeply diverged panels.
- **Spanned-end filtering scope**: Self-spanned endpoint filtering is restricted to its originally validated small-scale range so long-range homologous continuity at larger scales does not suppress genuine endpoints.
- **Conservative subgenome splitting**: Allopolyploid splitting triggers only when all chromosomes are resolvable and at least two distinct parental lineages are present; partial parental evidence retains the original polyploid leaf and records unplaced chromosomes in `unresolved_subgenome_chromosomes`.
- **Dynamic figures and reports**: Figure titles, color bands, ideogram rings, and `REPORT.md` are generated dynamically from current outputs rather than hardcoding `n = 9`, `49`, or historical S1 numbers.
- **Hierarchical intra-block ordering**: `ContiguousBlock` and `msus` explicitly export per-atom local orientations; common D3 uses two-level `(atom_rank, canonical_column_rank)` positioning and preserves true ties as `ambiguous`. Default safe `medoid` reorders only the ancestral catalog using diploid reference candidates, inserts missing atoms by projection quantile, locks macroscopic polarity, and retains the original projection order for auditability.
- **Structural acceptance**: Added `baseline_structure.json`, computed via `pancake.evaluate.structure` (ARI, weighted purity, completeness), and verified consistency between the generated HTML and the current run.

## Directory Layout

```text
inputs/                 Panel metadata, trees, ploidy tables, paper Table S1/4, a2a041b baseline
scripts/                PANCAKE reconstruction, independent scoring, common bundles,
                        AGORA/OrthoFinder adapters, common scoreboard, and dynamic report
results/<tag>/          summary.json, s1_validation.tsv, baseline_structure.json,
                        table4_comparison.tsv, ancestral/
results/scale_sweep.tsv Standard scale and threshold sweep
html/                   Native QC atlas, evolution, and filmstrip HTML reports plus QC tables
figures/<tag>/          figure4_analogue and figure5_analogue (PNG/SVG/PDF)
logs/                   DIAMOND / coll / AGORA logs
run.sh                  prepare|reference|pairs|multigenome|reconstruct|score|common|external|
                        external-rbh|sweep|sensitivity|figures|html|check|full
```

## Running

```bash
bash run.sh prepare    # Verify/download NCBI data and build panel and paper comparison tables
bash run.sh pairs      # 4 genomes, 10 pairs: DIAMOND + pancake coll
bash run.sh full       # Full reconstruction, scoring, sweep, sensitivity, figures, HTML reports, and check
bash run.sh external   # Independent OrthoFinder HOGs + AGORA basic/plants + 3g/replicate + common scoring
bash run.sh common     # Rebuild common scoreboard only (including existing external bundles)
bash run.sh check      # Run structural and artifact verification only
```

Individual stages (`reference`, `multigenome`, `reconstruct`, `score`, `sweep`, `sensitivity`, `figures`, `html`) can also be invoked independently. Intermediate caches live under `data/_cache/rosaceae_jung2012/` and raw downloads under `data/external/rosaceae_jung2012/`.

## Data Versions

| Label | Species | Assembly | Chromosomes |
|---|---|---|---:|
| Fve | *Fragaria vesca* subsp. *vesca* | GCF_000184155.1 / FraVesHawaii_1.0 | 7 |
| Ppe | *Prunus persica* | GCF_000346465.2 / Prunus_persica_NCBIv2 | 8 |
| Mdo | *Malus domestica* | GCF_000148765.1 / MalDomGD1.0 | 17 |
| Vvi | *Vitis vinifera* | GCF_000003745.3 / 12X | 19 (outgroup) |

Only apple (`MalDomGD1.0`) aligns strictly with the coordinates in Jung et al. (2012) Table S1 (maximum coordinate ratio across the 17 chromosomes: `0.868–1.000`). The paper used beta `FvH4` pseudochromosomes for strawberry (Table S1 coordinates exceed RefSeq `FraVesHawaii_1.0` chromosome lengths on `LG1`, `LG3`, `LG4`, `LG5`, and `LG6`; Darwish et al. 2015) and v1.0 `scaffold_1–8` rather than NCBIv2 for peach (Verde et al. 2017). Accordingly, the updated scoring framework replaces Table S1 strawberry coordinates with independent 1:1 / 1:1:2 RBH markers (`inputs/independent_rbh_markers.tsv`) and 565 curated canonical apple WGD homeolog pairs on exact apple coordinates (`inputs/wgd_dcs_pairs_curated.tsv`).

## Limitations

- Jung et al. (2012) did not publish a per-gene membership table for their 49 CARs; MSU catalog counts cannot be treated as a complete ground truth for those 49 CARs.
- Current root CAR counts remain above the paper's `n = 9`, especially under the protocol default that retains open fragments; this reflects an unresolved structural-resolution trade-off rather than a claim of convergence to a unique ancestral karyotype.
- Event counts are Sankoff adjacency-parsimony events and do not map one-to-one onto the manually inferred steps in Jung et al. (2012) Figure 4.
- External-tool scores represent full-stack comparisons: AGORA uses OrthoFinder HOGs (and DESCHRAMBLER/MGRA2 in the external-comparator suite use OrthoFinder HOGs chained with GRIMM-Synteny), whereas PANCAKE uses native DIAMOND / `coll` / `multigenome`; score differences cannot be attributed solely to the final CAR assembly stage.
- Panel-specific tuning runs documented here (`k4_d0_m120`, `k8_d0_m120`) are specific to Rosaceae; cross-benchmark zero-tuning regression across all nine panels is tracked in [`../results/cross_benchmark_report.json`](../results/cross_benchmark_report.json).
