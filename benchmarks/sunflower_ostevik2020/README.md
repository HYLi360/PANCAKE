# High-Rearrangement Sunflower Ancestral Karyotype Benchmark (Ostevik et al. 2020)

**Question**: Annual sunflowers (*Helianthus*, $n=17$) exhibit one of the highest chromosomal rearrangement rates documented in plants (~7.9 rearrangements/Myr), with strongly nonrandom interchromosomal translocations: [Ostevik, Samuk & Rieseberg (2020), *Genetics* 214(4):1031–1045](https://doi.org/10.1534/genetics.120.303026) reported that all translocations across five annual *Helianthus* taxa are confined to **8/17 hotspot chromosomes** (`A04, A06, A07, A12, A13, A15, A16, A17`), while the remaining **9/17 collinear chromosomes** (`A01, A02, A03, A05, A08, A09, A10, A11, A14`) undergo only intrachromosomal inversions. Under strict truth-channel isolation, this benchmark evaluates PANCAKE's **structural stability across scales and thresholds**, block purity, signed adjacency recovery, nonrandom translocation hotspot reproduction, and remaining pipeline limitations.

**Dual-track independent benchmark design (strict truth isolation; `06_MGR_data` and `syntR` blocks are never read during reconstruction)**:

- **Track 1 (Primary track: 6-genome real-assembly panel, 21 all-pairs DIAMOND + `pancake coll`)**: Because no chromosome-level *H. petiolaris* reference assembly is publicly available as of 2026, the primary track uses 4 real annual *Helianthus* assemblies (*H. annuus* `HanXRQr2.0-SUNRISE`, *H. argophyllus* `HargH1 V1.0` Hi-C assembly [40,759 proteins independently extracted via `minimap2 -x splice` and translated directly from *H. argophyllus* genomic DNA], *H. anomalus* `Hanom1.0`, and *H. debilis* `Hdeb2414r1.0` 28 arm-level scaffolds) plus 2 Asteraceae outgroups (*Mikania micrantha*, $n=19$, a 1:1 sister-tribe outgroup sharing the ~29 Mya Heliantheae-WGD, and lettuce *Lactuca sativa*, $n=9$, a pre-WGD basal outgroup).
- **Track 2 (Supplementary track: exact 5-taxon Ostevik 2020 raw genetic-map marker panel, 15 pairs `pancake coll`)**: Reads the 5 raw, unclustered genetic maps directly from Ostevik 2020 Dryad (Zenodo mirror `5016501`, `05_syntR_analysis`: `H_annuus`, `H_argophyllus`, `H_niveus`, `H_petiolaris_pet`, `H_petiolaris_fal`, retaining all 15%–25% rogue markers and mapping noise), generates raw homologies on a uniform 1.0 cM reference grid for PANCAKE, and evaluates node-by-node against strictly isolated `06_MGR_data` (`BG` 97 blocks / `MC` 67 blocks / `AK` 76 blocks).

**Key findings (refreshed through `8f491a2` and Dec 16 `results/`; evaluated multidimensionally without judging by CAR count alone)**:

1. **Zero-parameter auto-detection of minority arm-level scaffolds (*H. debilis*) + Tier-1b masking against young-WGD paralog leakage**:
   - Under `k8_orthquota` (default, no manual scaffold flags), Rule 2b (`tight_cluster_minority_outlier`) automatically detects *H. debilis* (28 arm-level scaffolds) across all scales `k=4/6/8/12/16`, making default output **100% bit-identical** to `--scaffold-genomes H_debilis`. In the current `results/` refresh, `A_Hel` 4-species weighted block purity improves from `94.48%` (pre-fix) to **`95.93%`** (`col9=96.03%`, `hot8=95.82%`), signed adjacency recall rises from **`66.7% (8/12)` to `86.7% (26/30)`** (`m=200` reaches **`89.7% (26/29)`** / `ARI=0.7705`), full-chromosome ARI improves from `0.7152` to `0.7347` (`k12` ARI from `0.6111` to `0.7437`), and `k8_density + scaff_hdeb` reaches `sAdj = 100.0% (7/7)`, `ARI = 0.8386`, `purity = 97.90%`. All 38 `contiguous` configurations across Track 1 and Track 2 satisfy `car_edge_mismatch == 0` and `n_ambiguous == 0`.
2. **100% stable reproduction of Ostevik 2020's 8-vs-9 nonrandom translocation hotspots on real assemblies**:
   - All 26 Track 1 configurations (all 15 `orthology_quota` and all 11 `density` configs across `k=4..16`, `m=50..400`, `CLSB`/`no-CLSB`/`legacy_msu`) achieve **100% recall of all `8/8` hotspot chromosomes with `col9_fp = 0/9` zero false positives**; for *H. annuus* x *H. argophyllus* (`HargH1 V1.0`), PANCAKE reproduces all 3 translocation pairs (`A04–A07`, `A06–A15`, `A12–A16`) with 100% recall and 100% precision.
3. **Track 2 (5-taxon genetic map) auto-coupling and CLI color-frame synchronization**:
   - Automatic coupling of `KaryotypeConfig.min_locus_columns` eliminates the hidden secondary threshold; Track 2 `k2..k8` maintains `ARI = 0.904–0.949`, `col9 = 100%`, and `BG`/`MC`/`AK` `100%` same-CAR concordance. `pancake report evolution --root-node A_Hel` accurately records `"color_frame_label": "A_Hel ancestor (n=32)"` (and `"A_Hel ancestor (n=41)"` for density) in the HTML reports.

For the full 40-configuration breakdown, per-node and per-species purity decomposition, translocation-pair audit, cross-threshold stability matrix, and verification of the 6 pipeline improvements, see [`REPORT.md`](REPORT.md).

## Independent Five-Dimensional Scoring System (`sunflower_ostevik2020_v1.0` + `RI_100`)

This benchmark implements a pipeline-agnostic five-dimensional scoring rubric (`inputs/scoring_rubric.json`, `scripts/score_rubric.py`, `scripts/score_all.py`) isomorphic to the Rosaceae, Grass, and Marsupial rubrics. It evaluates the **Track 1 real 6-genome assembly panel** (and the `5g_no_lactuca` stability ablation omitting the pre-WGD basal outgroup), supports native PANCAKE runs and the four-file common bundle (`--export-dir`: `leaf_blocks.tsv`, `ancestral_karyotype.json`, `branch_wgd.tsv`, `atoms.tsv`), and evaluates D3 on `A_Hel`, `A_ann_arg`, and `A_pet_clade` via resolution-independent `(atom_rank, canonical_column_rank)` signed marker ordering (`RI_100` excludes the 12-point native block-purity subscore D1.1).

### Literature Audit of Reference Targets and Outgroup Polarization Revisions

- **Correcting the extant *H. annuus* proxy bias at `A_Hel` (adopted from Ostevik et al. 2020; polarized per Liu et al. 2020 *Nat. Commun.* 11:341 & Reyes-Chin-Wo et al. 2017 *Nat. Commun.* 8:14953)**: Ostevik et al. (2020) ran MGR without outgroups, and extant *H. annuus* carries several derived reciprocal translocations on the 8 hotspot chromosomes (`Han06<->Han15`, `Han12<->Han16`, plus `A_ann_arg`-derived `Harg12<->Harg17` and `A07<->A13`). Direct continuous synteny with the 1:1 sister-tribe outgroup *Mikania micrantha* and pre-WGD outgroup *Lactuca sativa* unambiguously polarizes **15/17 `A_Hel` ancestral chromosomes** (9 collinear chromosomes + `Anc06` [`Harg06`/`Hano06`] + `Anc15` [`Harg15`/`Hano15`] + `Anc12` [`Harg16`/`Hano12`, `Mmi09`] + `Anc16` [`Hano16`, continuous across breakpoints on `Mmi18`] + `Anc17` [`Hano17`, full-length continuity on `Mmi05`/`Lsa03`] + `Anc13` [`Hano13`, flanked continuity on `Mmi03`/`Lsa06`]). `{Anc04, Anc07}` forms a genuine 2-step parsimony tie within the 4-*Helianthus* panel and is left as 4 open arm units under Hard Rule #7 (scored for within-arm cohesion without forced closure).
- **Complete 17-chromosome truth for `A_ann_arg` and `A_pet_clade`**: All 17 chromosomes of both subclade ancestors are uniquely determined by three-branch consensus (`A_ann_arg`: 9 collinear + `Harg06`/`15`/`16`/`12`/`17` + `Han04`/`07`/`13`; `A_pet_clade`: `Hano01–Hano17`).
- **Zero-leakage independent four-way RBH markers (`inputs/independent_rbh_markers.tsv`)**: Built directly from raw pairwise BLAST TSVs via unfiltered four-*Helianthus* collinear RBH chaining (never reading PANCAKE outputs or `06_MGR_data`), yielding **1,267 markers (15,795 genes)**, of which **1,249/1,267 (98.58%)** naturally fall into the 15 certified `A_Hel` chromosomes (1,098 markers) plus 4 `{A04, A07}` open arm units (151 markers), with only 18 local 5–9 gene exceptions explicitly kept as `unknown_unclassified`.
- **Gate 0 and zero-weight diagnostics**: `G1` requires oriented reconstructions with zero duplicate blocks across the three core nodes; `G2` requires extant leaf chromosomal completeness (`Han`/`Harg`/`Hano >= 17`, `Hdeb >= 25`, catching the `density` control's collapse of *H. anomalus* to `8/17`); `G3` requires `>= 50%` four-way marker coverage. `A_Heliantheae`, `Root`, extant `H_annuus` proxy ARI, bare `n_car`, and Track 2 genetic maps are archived as zero-weight diagnostics.

### Full PANCAKE Track 1 Scoring Matrix (`results/scored/scoreboard.tsv`)

> **Frozen unified 9-benchmark baseline note**: The tables below reflect the panel-specific scoring runs in `results/scored/scoreboard.tsv` and `results/scored/common/scoreboard.tsv`. Under the repository's authoritative frozen unified 9-benchmark defaults ([`../results/cross_benchmark_report.json`](../results/cross_benchmark_report.json), with `outgroup_recovery=false`), `sunflower_ostevik2020` `pancake_default` scores **`RI_100 = 92.58`** (`RI_100_singleton_debiased = 92.58`, `D1_2 = 7.72`, `D2 = 23.05`, `D3 = 22.99`, `D4 = 18.12`, `D5 = 9.59`, `n_car = 29`, `ARI = 0.8806`, `signed_f1 = 0.8581`; `pancake_default_rec`: `RI_100 = 92.50`, `D5 = 9.52`) versus AGORA `agora_plants_orig` **`80.44`** (`80.64` singleton-debiased), `agora_plants_relaxed` **`69.88`** (`70.17`), and `agora_basic` **`64.97`** (`65.21`). In the D3 channel split ([`../results/d3_channel_split.json`](../results/d3_channel_split.json)), PANCAKE scores **`RI_100_independent_d3_only = 93.58`** (`RI_100_strict_parsimony_free = 93.65`) versus AGORA `agora_plants_orig` **`76.62`** (`77.60`).

| Run | Gate 0 | `RI_100` | Raw norm. | D1 (20) | D2 (25) | D3 (25) | D4 (20) | D5 | CAR (`A_Hel/Aag/Apet`) | 4-sp. cov. | `A_Hel/Aag/Apet` ARI | `A_Hel` sF1 | 8 hotspots (FP) | Polarized joins | OG5 ARI |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|---:|---|---:|---|---:|---:|
| `6g_k8_oq_m200` (medoid) | VALID | **93.05** | 91.55 | 17.41 | **23.42** | 23.11 | **18.12** | 7.66/8 | 27 / 20 / 21 | 96.4% | **0.919 / 0.975 / 0.948** | 0.861 | 8/8 (0) | 0.546 | **0.915** |
| `6g_k8_oq_clsb_span_rec_ref` (legacy ref) | VALID | 92.66 | 91.09 | 17.28 | 23.05 | **23.12** | **18.12** | **9.52/10** | 29 / 20 / 21 | 96.5% | 0.881 / 0.975 / 0.948 | **0.866** | 8/8 (0) | 0.546 | 0.881 |
| `6g_k8_oq_noclsb` | VALID | 92.64 | 91.49 | 17.75 | 23.30 | 23.09 | 17.86 | 4.00/4 | 29 / 20 / 21 | 96.4% | 0.907 / 0.975 / 0.948 | 0.859 | 8/8 (0) | 0.482 | — |
| `6g_k8_oq_nospan` | VALID | 92.61 | 90.96 | 17.28 | 23.30 | 23.07 | 17.86 | 4.00/4 | 29 / 20 / 21 | 96.5% | 0.906 / 0.975 / 0.948 | 0.860 | 8/8 (0) | 0.482 | — |
| `6g_k8_oq_clsb_span_rec` (protocol default) | VALID | **92.59** | 91.04 | 17.28 | 23.05 | 23.07 | **18.12** | **9.52/10** | 29 / 20 / 21 | 96.5% | 0.881 / 0.975 / 0.948 | 0.860 | 8/8 (0) | 0.546 | 0.881 |
| `6g_k4_oq_clsb_span_rec` | VALID | 91.95 | 90.26 | 17.22 | 22.72 | 22.91 | 17.81 | 6.00/6 | 27 / 21 / 20 | 97.7% | 0.895 / 0.963 / 0.948 | 0.857 | 8/8 (0) | 0.475 | — |
| `6g_k12_oq_clsb_span_rec` | VALID | 91.91 | 90.39 | 17.20 | 22.83 | 23.12 | 17.84 | 3.98/4 | 30 / 24 / 21 | 96.5% | 0.902 / 0.882 / 0.960 | 0.858 | 8/8 (0) | 0.559 | — |
| `6g_k6_oq_clsb_span_rec` | VALID | 90.46 | 88.92 | 17.17 | 22.58 | 23.08 | 16.76 | 4.00/4 | 28 / 24 / 19 | 97.1% | 0.869 / 0.905 / 0.933 | 0.863 | 8/8 (0) | 0.364 | — |
| `6g_k8_oq_m50` | VALID | 90.19 | 88.96 | 17.39 | 22.52 | 23.05 | 16.67 | 4.00/4 | 30 / 25 / 22 | 97.6% | 0.853 / 0.944 / 0.949 | 0.860 | 8/8 (0) | 0.477 | — |
| `6g_k16_oq_clsb_span_rec` | VALID | 89.76 | 88.58 | 16.93 | 22.01 | 23.02 | 17.31 | 3.99/4 | 32 / 23 / 20 | 94.5% | 0.836 / 0.931 / 0.957 | 0.844 | 8/8 (0) | 0.365 | — |
| `6g_k8_oq_legacy_msu` (legacy unsigned) | **INVALID** | 83.16 | 84.59 | 19.07 | 24.01 | 13.99 | 18.14 | 6.00/6 | 21 / 19 / 18 | 90.8% | 0.968 / 0.962 / 0.963 | unknown | 8/8 (0) | 0.760 | — |
| `6g_k4_dn_clsb_span_rec` (density) | **INVALID** | 79.64 | 80.28 | 10.98 | 21.16 | 24.05 | 15.35 | 3.92/4 | 37 / 23 / 37 | 84.9% | 0.775 / 0.954 / 0.777 | 0.921 | 8/8 (0) | 0.143 | — |
| `6g_k8_dn_clsb_span_rec` (density) | **INVALID** | 78.34 | 79.38 | 11.21 | 20.97 | 24.16 | 14.45 | 3.83/4 | 41 / 26 / 41 | 85.1% | 0.722 / 0.938 / 0.736 | 0.930 | 8/8 (0) | 0.000 | — |
| `5g_no_lactuca_k8_oq` (no lettuce) | VALID | **94.14** | 89.72 | 14.80 | **24.66** | 23.15 | 17.51 | 6.00/6 | **19 / 20 / 17** | 99.1% | **0.996 / 0.966 / 0.997** | 0.866 | 5/8 (0) | **0.993** | — |

### Formal External Tool Comparison (AGORA 3.1 `plants`/`basic` + Independent OrthoFinder 3.1.5 HOGs, `results/scored/common/scoreboard.tsv`)

AGORA uses fully independent OrthoFinder 3.1.5 MSA/FastTree hierarchical orthogroups (built separately on `6g` and `5g_no_lactuca` with zero RBH marker leakage) and runs both `agora-plants.py` and `agora-basic.py` in duplicate on each panel (all 4 `rep1`/`rep2` native `ancGenome.*.list.bz2` outputs are byte-identical). The ~29 Mya `Root -> A_Heliantheae` WGD annotation on `6g` is identically supplied from the protocol `ploidy_assemblies.tsv`.

| Panel | Run | Gate 0 | `RI_100` | Raw score | D2 (25) | D3 (25) | D4 (20) | D5 | CAR (`A_Hel/Aag/Apet`) | `A_Hel/Aag/Apet` ARI | `A_Hel` sF1 | Major CAR share | 8 hotspots (FP) | Polarized joins | OG5 ARI |
|---|---|---|---:|---:|---:|---:|---:|---:|---|---|---:|---:|---|---:|---:|
| `6g` | PANCAKE `6g_k8_oq_ref` (legacy reference) | VALID | 92.66 | 91.09/100 | **23.05** | 23.12 | **18.12** | **9.52/10** | **29 / 20 / 21** | **0.881 / 0.975 / 0.948** | 0.866 | **100.0%** | 8/8 (0) | **0.546** | **0.881** |
| `6g` | **PANCAKE `6g_k8_oq` (default medoid)** | VALID | **92.59** | 91.04/100 | **23.05** | 23.07 | **18.12** | **9.52/10** | **29 / 20 / 21** | **0.881 / 0.975 / 0.948** | 0.860 | **100.0%** | 8/8 (0) | **0.546** | **0.881** |
| `6g` | PANCAKE `6g_k4_oq` (medoid) | VALID | 91.95 | 86.65/96 | 22.72 | 22.91 | 17.81 | 6.00/6 | **27 / 21 / 20** | 0.895 / 0.963 / 0.948 | 0.857 | **100.0%** | 8/8 (0) | 0.475 | — |
| `6g` | AGORA `plants` + OrthoFinder HOG | VALID | **80.44** | 70.94/100 | 15.82 | **24.34** | 14.93 | 7.71/10 | 17,396 / 10,218 / 14,746 | 0.498 / 0.694 / 0.455 | **0.933** | 93.3% | 8/8 (0) | 0.149 | 0.771 |
| `6g` | AGORA `basic` + OrthoFinder HOG | VALID | **64.97** | 57.33/100 | 6.44 | 22.34 | 14.00 | 6.42/10 | 17,814 / 11,333 / 15,841 | 0.110 / 0.184 / 0.097 | 0.824 | 62.8% | 8/8 (0) | 0.000 | 0.639 |
| `5g_no_lactuca` | **PANCAKE `5g_no_lactuca_k8_oq`** | VALID | **94.14** | 86.13/96 | **24.66** | 23.15 | **17.51** | **6.00/6** | **19 / 20 / 17** | **0.996 / 0.966 / 0.997** | 0.866 | **100.0%** | 5/8 (0) | **0.993** | — |
| `5g_no_lactuca` | AGORA `plants` + OrthoFinder HOG | VALID | **80.73** | 67.92/96 | 15.75 | **24.37** | 15.07 | 4.63/6 | 18,122 / 10,104 / 14,499 | 0.500 / 0.691 / 0.397 | **0.940** | 93.2% | 8/8 (0) | 0.163 | — |
| `5g_no_lactuca` | AGORA `basic` + OrthoFinder HOG | VALID | **65.94** | 55.50/96 | 7.25 | 22.35 | 14.00 | 3.82/6 | 18,678 / 11,267 / 15,685 | 0.115 / 0.184 / 0.097 | 0.839 | 60.9% | 8/8 (0) | 0.000 | — |

Key observations:
- **PANCAKE leads AGORA substantially on this high-rearrangement + 29 Mya WGD plant panel (`+12.15` / `+13.41` points)**: In the symmetric `6g` 100/100 comparison, default PANCAKE `6g_k8_oq` (`92.59`) outperforms AGORA `plants` (`80.44`) and `basic` (`64.97`) in D2 ancestral partitioning (`23.05` vs. `15.82` / `6.44`; `A_Hel`/`A_ann_arg`/`A_pet_clade` ARI **`0.881 / 0.975 / 0.948`** vs. `0.498 / 0.694 / 0.455`), D4.3 outgroup-polarized ancestral joins (`6.12` vs. `2.93` / `2.00`; closing `5/7` `A_Hel` and `6/6` `A_ann_arg` ancestral joins vs. `2/7` and `1/6` for AGORA `plants`), and D5 cohesion plus leave-*Lactuca*-out stability (`9.52/10` vs. `7.71/10` / `6.42/10`; `OG5 ARI 0.881` vs. `0.771` / `0.639`), with three orders of magnitude tighter CAR closure (**`29/20/21` vs. `17,396/10,218/14,746`**).
- **Clear separation between AGORA's local single-gene D3 strength and `plants` vs. `basic`**: All three methods score a full `8.0/8.0` on D4.2 Ostevik 8-vs-9 translocation hotspots (demonstrating cross-pipeline fairness). AGORA `plants` leads on D3 (`24.34`, `sF1 0.933`) over PANCAKE (`23.07`), whereas PANCAKE surpasses AGORA `basic` on D3 (`23.07` vs. `22.34`; the latter generates `38`/`22`/`35` chimeric cross-chromosome edges at `A_Hel`/`A_ann_arg`/`A_pet_clade`).
- **Removing lettuce (`5g_no_lactuca`) exposes an outgroup-resolution trade-off**: Without the pre-WGD 1:2 outgroup *Lactuca sativa*, PANCAKE achieves near-complete closure at `A_Hel` and `A_pet_clade` (`CAR = 19/20/17`, `ARI = 0.996/0.966/0.997`, 7/7 outgroup-polarized joins at `0.993`), but some *H. annuus*-derived breakpoints are absorbed into macroblocks, slightly lowering extant block purity to `91.8%` (D4.2 hotspots drop to `5/8`). Retaining *Lactuca* in `6g` balances `8/8` zero-FP hotspot detection with high ancestral partitioning accuracy.
- **Gate 0 and common-bundle round-trip checks pass**: The `density` controls are rejected as `INVALID` by G2 after collapsing *H. anomalus* to `8/17` chromosomes and 4-species co-assignment to `0.088`; `legacy_msu` is rejected by G1; and `6g_k8_oq_clsb_span_rec/standard_export` re-evaluated via `--export-dir` matches native scores identically across every dimension.

## Directory Layout

```text
inputs/     ostevik_mgr_karyotypes.json (BG/MC/AK truth), ostevik_paper_targets.json,
            xrq_bp_cm.tsv, panel_genomes.tsv, assembly_panel_stats.json,
            tree_assemblies.nwk, ploidy_assemblies.tsv, tree_5g_no_lactuca.nwk,
            ploidy_5g_no_lactuca.tsv, tree_ostevik5.nwk, ploidy_ostevik5.tsv,
            ostevik5_panel_manifest.json, scoring_rubric.json,
            independent_rbh_{markers,genes}.tsv, independent_rbh_markers_audit.json
scripts/    parse_ostevik_data.py / prepare_assembly_panel.py / prepare_ostevik5_panel.py /
            build_rbh_markers.py / run_all_pairs.py / run_multigenome.py /
            evaluate_structure.py / score_rubric.py / score_all.py / score_common.py /
            run_orthofinder.py / prepare_agora_orthofinder.py / run_agora.py /
            export_agora.py / analyze_stability.py / render_ostevik5_html.py /
            render_summary_figure.py
results/    40 evaluation JSONs (26 Track 1 + 14 Track 2), stability_analysis.json,
            scored/{,common/}scoreboard.{tsv,json}
html/       9 native HTML reports (assemblies orthquota/density x 3-pack + ostevik5 x 3-pack)
figures/    sunflower_ostevik2020_summary.{png,svg}, sunflower_ostevik5_stability.{png,svg},
            karyotype_tree_{k8_orthquota,k8_density,ostevik5}.{png,svg}
logs/       minimap2, DIAMOND, pancake coll, OrthoFinder, and AGORA logs
run.sh      prepare|splice_harg|pairs|multigenome|evaluate|score|common|external|html|figures|check|full
```

Large downloads, protein sets, and DIAMOND/coll/multigenome/OrthoFinder/AGORA caches are stored under `$PANCAKE_DATA_ROOT/sunflower_ostevik2020/` (configurable via `PANCAKE_DATA_ROOT`, `PANCAKE_EXTERNAL_ROOT`, or `SUNFLOWER_CACHE`; default fallback `data/_cache/pancake_benchmarks/sunflower_ostevik2020/`) outside the repository tree.

## Quick Reproduction

```bash
bash run.sh check      # Verify all deliverables, 0 graph mismatches, scoreboards, and core purity gates
bash run.sh score      # Run sunflower_ostevik2020_v1.0 five-dimensional scoring and common-bundle round-trip check
bash run.sh external   # Independent OrthoFinder 3.1.5 HOGs + AGORA 3.1 (6g/5g x plants/basic x rep1/2) + common scoreboard
bash run.sh common     # Rebuild PANCAKE vs. AGORA common scoreboard from cached runs and external bundles
bash run.sh evaluate   # Re-run all 40 structural evaluations and the stability matrix on cached multigenome runs
bash run.sh html       # Regenerate the 9 native HTML reports and 3 static karyotype-evolution tree figures
bash run.sh figures    # Re-render the 2 four-panel quantitative summary and stability figures
bash run.sh full       # End-to-end reproduction
```
