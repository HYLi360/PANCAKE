# Marsupial Ancestral Karyotype Generalization Benchmark (Deakin et al. 2013)

**Research question**: Can PANCAKE's independent all-pairs `coll -> multigenome (backbone) -> contiguous (CLSB + spanning)` reconstruction pipeline—on a 10-genome panel of 7 chromosome-level marsupials plus 3 vertebrate outgroups (human, platypus, chicken) **without reading any FISH markers or chromosome-painting maps from the paper**—independently reproduce the **`2n = 14` (`n = 7`: 6 autosomes + X) ancestral marsupial karyotype**, **19 conserved segments (`C1–C19`)**, **12 ancestral segment adjacencies**, and branch-specific karyotype trajectories established by wet-lab cytogenetic FISH in [Deakin et al. (2013), *BMC Evolutionary Biology* 13:258](https://doi.org/10.1186/1471-2148-13-258)?

**Key conclusions (evaluated on wet-lab FISH segments, ancestral chromosome purity, and evolutionary trajectories rather than CAR count alone)**:

1. **Cross-era verification of wet-lab FISH anchor genes and zero-misclassification pan-mammalian reconstruction (`c08fea3` and subsequent refresh)**:
   - **411 records (407 unique gene symbols)** of wet-lab FISH-localized genes parsed from Additional file 1 show **98.57% (344/349)** cross-era chromosome concordance with the modern VGP tammar wallaby assembly (*Notamacropus eugenii*) and **98.80% (329/333)** with modern opossum.
   - **Issue E (`af7d0ce` + P0 #2 `7d6636d`) resolved non-scaffold false positives**: Before the fix, the legacy scaffold detector misclassified chromosome-level human (`n=23`) and platypus (`n=31`) as scaffold drafts and excluded them from `ref_genomes` (collapsing human to 13, platypus to 9, and `Theria` to marsupial-like `n=8`). After `c08fea3`, human (`n=22`) and platypus (`n=26`) are restored cleanly with all 9 mammals in `ref_genomes` (`Gallus_gallus` as sole basal outgroup), raising 7-marsupial block purity from `97.94%` to `99.40%` (`99.37%` in current tracked eval JSON), maintaining **100.00%** `Marsupialia` CAR purity vs. `M1–MX`, achieving **`17/17 (100.0%)`** parsimony-certified directed block adjacency recall at `c08fea3` (`span`; `Australidelphia` also `17/17`), and maintaining `car_edge_mismatch == 0` across all 9 internal nodes.
2. **Node-scoped refinement (`refine_nodes`), intra-CLSB single-leaf fission auditing, and CLI color-frame sync**:
   - **Node-scoped refinement (Issue E)**: Enabling `refine_nodes=("Marsupialia", "Theria", "Dasyuridae")` narrows block segmentation per target subtree in a single run: `Marsupialia` converges to **`19` blocks / `10` CARs (`amb=0, conf=0`)**, `Theria` resolves to **`55` blocks / `32` CARs** (8 therian references), and `Dasyuridae` converges exactly to **`7` blocks / `7` CARs (`amb=0, conf=0`, exact `n=7`)**.
   - **Intra-CLSB single-leaf fission audit (Issue D)**: `events.py` automatically detects leaf-private fissions bridged by CLSB—`Notamacropus_eugenii` **2 `intra_clsb_fission`** events (in both 9-ref and 7-ref scopes) and `Trichosurus_vulpecula` **1 (`C13/C14`)** (in 7-ref scope; called as an explicit block fission in 9-ref scope).
   - **Color-frame synchronization (P0 #2)**: `report evolution --root-node Marsupialia` synchronizes `"color_frame"` to the root node (`"Marsupialia ancestor (n=19)"` at the `c08fea3` checkpoint; **`"Marsupialia ancestor (n=10)"`** in the current tracked `html/marsupial_deakin2013_orthquota_evolution.html` matching the post-`c08fea3` scoreboard below, and `n=11` for `density`).

For the 15-configuration matrix, per-node metrics, 411-gene FISH audit, 12 ancestral segment adjacencies, branch events, and pipeline diagnostics, see [`REPORT.md`](REPORT.md).

## Independent Five-Dimensional Scoring System (`marsupial_deakin2013_v1.0` + `RI_100`)

This benchmark implements the unified pipeline-independent five-dimensional rubric (`inputs/scoring_rubric.json`, `scripts/score_rubric.py`, `scripts/score_all.py`) supporting native PANCAKE runs and the four-file public bundle (`--export-dir`: `leaf_blocks.tsv`, `ancestral_karyotype.json`, `branch_wgd.tsv`, `atoms.tsv`). D3 evaluates `(atom_rank, canonical_column_rank)` resolution-independent directed marker order across `Marsupialia`, `Australidelphia`, and `Dasyuridae`, and the primary score **`RI_100`** excludes native block purity `D1.1` (12 pts).

> **Authoritative frozen unified baseline (`../results/cross_benchmark_report.json`, `../results/external_comparators_report.json`, `../results/d3_channel_split.json`, `../results/tree_perturbation_report.json`)**:
> - **Frozen default (`cross_benchmark_report.json`)**: PANCAKE achieves **`RI_100 = 93.54`** (identical with `outgroup_recovery=true`; `D1.2 = 8.00`, `D2 = 23.45`, `D3 = 22.68`, `D4 = 19.23`, `D5 = 8.95`, `Marsupialia n_car = 10`, `coverage = 92.09%`, `ARI = 0.8320`, `signed_f1 = 0.8240`) versus AGORA `vertebrates` **`89.81`** (`n_car = 1,206`, `n_car_non_singleton = 85`), AGORA `nhx_vertebrates` **`78.61`**, and AGORA `basic` **`82.63`**. On the common-marker intersection (`n = 291/316`), PANCAKE achieves `ARI = 0.8320` (`V = 0.9234`) versus AGORA `vertebrates` `0.6968` (`V = 0.8580`; `Delta ARI = +0.1352`).
> - **Additional external comparators (`external_comparators_report.json`)**: DESCHRAMBLER ties raw `RI_100` at **`93.54`** (`n_car = 11`, `ARI = 0.8497`, `signed_f1 = 0.9400`, `D4 = 17.18` vs. PANCAKE `19.23`), whereas under the strict parsimony-free score PANCAKE leads **`95.40` vs. `92.71`**; MGRA2 failed upstream (`FAILED_UPSTREAM_TOOL`).
> - **D3 channel split (`d3_channel_split.json`)**: Because `D3.1–D3.2` use parsimony-certified ancestral marker adjacencies, evaluating only independent FISH/curated channels widens PANCAKE's lead: `RI_100_independent_d3_only` = **`95.25`** vs. AGORA `vertebrates` `88.01` (`Delta = +7.24`); `RI_100_strict_parsimony_free` = **`95.40`** vs. `87.93` (`Delta = +7.47`).
> - **Tree-perturbation / ILS robustness (`tree_perturbation_report.json`)**: Under both an `Australidelphia` short-branch ILS polytomy and 1-NNI swap around *Dromiciops gliroides*, `Marsupialia` (`n_car = 10`, `ARI = 0.8320`) and `Australidelphia` (`ARI = 1.0000`) remain unchanged (`stability_ari_vs_baseline = 1.0`, `0` false-positive WGDs).

### Literature Audit and Zero-Leakage Reference Refinements

- **`Marsupialia` (`2n=14`: `M1–M6, MX`) and `C1–C19` as consensus primary anchors**: Fully consistent with Deakin et al. (2013), Deakin & O'Neill (2020, *Annu. Rev. Anim. Biosci.* 8:25–45), Feng et al. (2022, *Cell* 185:1646), Álvarez-González et al. (2022, *Nat. Commun.* 13:4743), and Damas et al. (2022, *PNAS* 119:e2209139119). Primary scoring anchors strictly on `Marsupialia` and `Australidelphia` (the latter also retaining `2n=14` without the Ameridelphia/Australidelphia root split).
- **Inclusion of wallaby `Meu2p` (`M6/C17`) painting segment (adopted from Deakin et al. 2013; revised per VGP *Notamacropus eugenii* synteny)**: The original `paper_targets.json` summary for wallaby Chr 2 listed only `C10–C12`, omitting the 9-gene FISH-verified `Meu2p` (`Mdo5 x Meu2`) segment in Fig. 1. Unfiltered 3-way RBH chaining detects 6 high-purity markers (`MM0219–MM0224`, 344 genes homologous to `Sha6/Dgl6/Tvu6/Hsa11`), formally classified as `M6 / C17_Meu2p`.
- **Curated wet-lab FISH probe set (`D4.2`)**: From the 407 unique symbols parsed from Additional file 1, 12 cross-assembly discordant probes (including 5 wallaby VGP trans-chromosomal probes: `ANXA11`, `DMRT1`, `GAS2`, `HNRNPM`, `SYAP1`, plus opossum-discordant probes) are demoted to zero-weight diagnostics; scoring uses the **395** probes concordantly verified across modern assemblies.
- **Zero-weight diagnostics**: `Theria` (undersampled with a single eutherian `Homo_sapiens`, plus minor segment differences between Deakin 2013 `n=19` and Damas 2022 `19+X`), `Mammalia`, `Amniota`, raw `n_car`, and the `Trichosurus_vulpecula` `2n=18` typo in `paper_targets.json` (actual karyotype: 9 autosomes + X, `2n=20`) are recorded as zero-weight diagnostics.
- **Zero-leakage independent RBH markers (`inputs/independent_rbh_markers.tsv`)**: Unfiltered, whitelist-free three-way collinear RBH chaining across the paper's three core marsupials (`Monodelphis_domestica x Sarcophilus_harrisii x Notamacropus_eugenii`) yields **316 markers (15,871 genes)**: **316/316 (100%)** naturally map to `M1–M6, MX` and **311/316 (98.4%)** to canonical `C1–C19` (including `C17_Meu2p`). Gate 0 requires `>= 50%` 3-core marker coverage (strictly from `atoms.tsv` membership) and zero duplicate block placements at core marsupial nodes (G1 graph invariant).

### PANCAKE Full-Matrix Scoreboard (`results/scored/scoreboard.tsv`)

| Run | Gate0 | `RI_100` | Raw norm. | D1 (20) | D2 (25) | D3 (25) | D4 (20) | D5 | CAR (Mars/Aust) | 3-Core Cov. | Mars/Aust ARI | False Fus. | sF1 (Mars/Aust) | FISH Coh. | P3 ARI |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|---:|---|---|---|---:|---:|
| `10g_k4_oq_clsb_span_rec` (medoid) | VALID | **94.46** | 94.78 | 19.64 | 23.43 | 22.71 | 19.22 | 5.99/6 | **10 / 7** | 94.9% | 0.831 / **1.000** | 0/0 | 0.839 / 0.851 | 0.991 | — |
| `10g_k8_dn_clsb_span_rec` (medoid) | VALID | 93.93 | 94.49 | 19.81 | 23.38 | 22.40 | 19.19 | 5.94/6 | 11 / 8 | 89.9% | 0.835 / 0.990 | 0/0 | 0.815 / 0.824 | 0.988 | — |
| `10g_k8_oq_clsb_span_rec_ref` (legacy ref) | VALID | 93.78 | 94.38 | 19.85 | **23.45** | **23.15** | **19.23** | 6.82/8 | **10 / 7** | 89.6% | **0.832 / 1.000** | 0/0 | **0.854 / 0.881** | **0.993** | 0.706 |
| `10g_k8_dn_clsb_span_m200` | VALID | 93.64 | 94.25 | 19.81 | 23.38 | 22.26 | 19.20 | 3.94/4 | 11 / 8 | 89.6% | 0.835 / 0.990 | 0/0 | 0.806 / 0.815 | 0.988 | — |
| `10g_k8_oq_clsb_span_rec` (default medoid) | VALID | **93.35** | 94.00 | 19.85 | **23.45** | 22.65 | **19.23** | **8.82/10** | **10 / 7** | 89.6% | **0.832 / 1.000** | 0/0 | 0.824 / 0.845 | **0.993** | 0.706 |
| `10g_k8_oq_clsb_span_m200` | VALID | 93.30 | 93.96 | 19.85 | 23.43 | 22.54 | 19.27 | 7.00/8 | 10 / 7 | 89.2% | 0.828 / 1.000 | 0/0 | 0.814 / 0.840 | 0.997 | 0.751 |
| `10g_k4_dn_clsb_span_rec` | VALID | 90.70 | 91.62 | 19.75 | 21.60 | 22.64 | 18.27 | 3.85/4 | 13 / 10 | 92.7% | 0.701 / 0.823 | 0/0 | 0.806 / 0.828 | 0.982 | — |
| `10g_k8_oq_clsb_nospan` (no spanning) | VALID | 90.61 | 91.65 | 19.85 | 21.60 | 22.69 | 18.30 | 3.72/4 | 16 / 9 | 89.6% | 0.652 / 0.929 | 0/0 | 0.830 / 0.848 | 0.954 | — |
| `10g_k8_oq_noclsb` (no CLSB) | VALID | 86.98 | 88.61 | 19.97 | 19.95 | 22.46 | 17.50 | 3.41/4 | 19 / 14 | 84.8% | 0.582 / 0.735 | 0/0 | 0.815 / 0.831 | 0.929 | — |
| `paper3_k8_oq_clsb_span_rec` (5g panel) | VALID | 85.31 | 87.13 | 19.98 | 19.54 | 21.87 | 17.02 | 5.24/6 | 20 / 15 | 92.7% | 0.544 / 0.672 | 0/0 | 0.768 / 0.778 | 0.880 | — |
| `10g_k8_oq_legacy_msu` (legacy unsigned) | **INVALID** | 76.46 | 79.37 | 19.75 | 20.89 | 13.01 | 17.52 | 5.01/6 | 20 / 21 | 78.5% | 0.752 / 0.724 | 0/0 | unknown | 0.883 | — |
| `10g_k8_dn_legacy_msu` (legacy unsigned) | **INVALID** | 72.12 | 75.49 | 19.26 | 18.85 | 12.87 | 17.18 | 2.80/4 | 22 / 23 | 74.7% | 0.612 / 0.540 | 0/0 | unknown | 0.838 | — |

### Formal External Comparison (AGORA 3.1 `vertebrates`/`basic` + Independent OrthoFinder 3.1.5 HOGs, `results/scored/common/scoreboard.tsv`)

AGORA uses independently computed OrthoFinder 3.1.5 (`-M msa -A mafft -T fasttree -X`) hierarchical HOGs built separately for `10g` and `paper3` (zero RBH marker leakage), running both the official vertebrate workflow `agora-vertebrates.py` (two-stage `size [0.9, 1.1]` + `scaffolds`) and the single-stage baseline `agora-basic.py` across two independent replicates (`rep1`/`rep2`), with byte-identical native `ancGenome.*.list.bz2` outputs across all four conditions.

| Panel | Run | Gate0 | `RI_100` | Raw score | D2 (25) | D3 (25) | D4 (20) | D5 | CAR (Mars/Aust) | Mars/Aust ARI | sF1 (Mars/Aust) | Major CAR Share | FISH Coh. | P3 Rob. ARI | Determ. |
|---|---|---|---:|---:|---:|---:|---:|---:|---|---|---|---:|---:|---:|---|
| `10g` | **PANCAKE `10g_k4_oq` (medoid)** | VALID | **94.46** | 90.99/96 | 23.43 | 22.71 | 19.22 | 5.99/6 | **10 / 7** | 0.831 / **1.000** | 0.839 / 0.851 | **99.3%** | 0.991 | — | True |
| `10g` | PANCAKE `10g_k8_oq_ref` (legacy ref) | VALID | 93.92 | 94.49/100 | **23.45** | 23.15 | **19.23** | **8.82/10** | **10 / 7** | **0.832 / 1.000** | 0.854 / 0.881 | **99.3%** | **0.993** | **0.7062** | True |
| `10g` | **PANCAKE `10g_k8_oq` (default medoid)** | VALID | **93.35** | 94.00/100 | **23.45** | 22.65 | **19.23** | **8.82/10** | **10 / 7** | **0.832 / 1.000** | 0.824 / 0.845 | **99.3%** | **0.993** | **0.7062** | True |
| `10g` | AGORA `vertebrates` + OrthoFinder HOG | VALID | **89.81** | 91.02/100 | 21.37 | **24.50** | 17.96 | 7.24/10 | 1,206 / 1,108 | 0.686 / 0.826 | **0.937 / 0.967** | 95.9% | 0.969 | 0.6992 | True |
| `10g` | AGORA `basic` + OrthoFinder HOG | VALID | **82.63** | 84.71/100 | 18.05 | 24.19 | 15.76 | 6.80/10 | 1,206 / 1,121 | 0.444 / 0.553 | 0.923 / 0.951 | 85.4% | 0.771 | 0.6471 | True |
| `paper3` | **PANCAKE `paper3_k8_oq` (default medoid)** | VALID | **85.31** | 83.64/96 | **19.54** | 21.87 | **17.02** | **5.24/6** | **20 / 15** | **0.544 / 0.672** | 0.768 / 0.778 | **92.5%** | **0.880** | — | True |
| `paper3` | AGORA `vertebrates` + OrthoFinder HOG | VALID | **84.97** | 83.37/96 | 18.31 | **24.25** | 16.53 | 4.28/6 | 1,069 / 396 | 0.443 / 0.597 | **0.928 / 0.953** | 87.3% | 0.874 | — | True |
| `paper3` | AGORA `basic` + OrthoFinder HOG | VALID | **79.18** | 78.51/96 | 15.99 | 23.69 | 14.79 | 4.04/6 | 1,106 / 431 | 0.294 / 0.397 | 0.885 / 0.927 | 78.5% | 0.727 | — | True |

Key observations:
- **`agora-vertebrates.py` provides a strong WGD-free vertebrate comparator**: Compared to single-stage `basic` (`10g RI_100=82.63`, `Mars/Aust ARI=0.444/0.553`, `FISH=0.771`), AGORA's two-stage vertebrate workflow jumps to **`89.81`** (`Mars/Aust ARI=0.686/0.826`, `FISH=0.969`, major-CAR share `95.9%`, with `M4/M5` recovered as intact single CARs).
- **PANCAKE leads across global partitioning, diagnostic joins, wet-lab FISH, and chromosome closure**: In the symmetric `10g` 100/100 evaluation, PANCAKE default `10g_k8_oq` (`93.35`, `k4` `94.46`) outperforms AGORA `vertebrates` (`89.81`) and `basic` (`82.63`) on D2 (`23.45` vs. `21.37`; `Marsupialia` recovers 5/7 intact ancestral chromosomes, and `Australidelphia` reaches exact `ARI = 1.0000` with 9/9 diagnostic joins closed, whereas AGORA `vertebrates` breaks `M1 C2C3–C4C6` and `M2 C8C9–C7` and introduces 3 cross-M chimeric edges at `Australidelphia`, `ARI=0.8257`), D4 FISH/landmarks (`19.23` vs. `17.96`; `M2 C8C9–C7` closed at both nodes, FISH cohesion `0.993` vs. `0.969`), and CAR closure (**`10/7` vs. `1,206/1,108`**). PANCAKE also ranks first on sparse `paper3` (`85.31` vs. `84.97 / 79.18`) and gains `+8.04` points when scaling to `10g` (vs. `+4.84` for AGORA `vertebrates`).
- **AGORA leads in single-gene local directed adjacency (D3), and the `medoid` vs. `reference` tradeoff is documented transparently**: AGORA `vertebrates` reaches `D3=24.50` (`sF1 0.937/0.967`) vs. PANCAKE macroblocks (`22.65` medoid / `23.15` reference). Unlike Rosaceae (`+1.04`) and Poaceae (`+0.76`), the alphabetical `canon_ref` on this panel happens to be the most conservative `2n=14` basal marsupial *Dromiciops gliroides*, so safe `medoid` (pooling human, platypus, and rearranged marsupials) trails legacy `reference` by `0.50` D3 (`22.65` vs. `23.15`), recorded explicitly in the scoreboard.
- **Sharp Gate 0 and monotonic ablation gradient**: Legacy `legacy_msu` is rejected as `INVALID` by Gate 0 G1 due to duplicate block placements across multiple CARs; `contiguous` ablations decrease monotonically (`full 93.35 > no-span 90.61 > no-CLSB 86.98 > paper3 85.31`); and public bundle round-trip scoring matches native scores identically across every dimension.

## Directory Layout

```text
inputs/     tree.nwk, tree_paper3.nwk, ploidy.tsv, panel_genomes.tsv,
            panel_manifest.json, paper_fish_genes.tsv, paper_targets.json,
            fish_crosswalk_audit.json, scoring_rubric.json,
            independent_rbh_{markers,genes}.tsv, independent_rbh_markers_audit.json
scripts/    download_genomes.py / parse_paper_tables.py / prepare_panel.py /
            build_rbh_markers.py / run_all_pairs.py / run_multigenome.py /
            evaluate_structure.py / score_rubric.py / score_all.py / score_common.py /
            run_orthofinder.py / prepare_agora_orthofinder.py / run_agora.py /
            export_agora.py / render_summary_figure.py
results/    15 standard evaluation JSONs (plus eval_c08fea3_features.json) and matching
            _block_purity.tsv / _car_composition.tsv / _adjacencies.tsv,
            scored/{,common/}scoreboard.{tsv,json}
html/       marsupial_deakin2013_{orthquota,density}_{qc,evolution,filmstrip}.html (2x native HTML triplets)
figures/    marsupial_deakin2013_summary.{png,svg}, karyotype_tree_k8_{orthquota,density}.{png,svg}
logs/       DIAMOND, pancake coll, OrthoFinder, and AGORA logs
run.sh      prepare|pairs|multigenome|evaluate|score|common|external|html|figures|check|full
```

## Quick Reproduction

```bash
bash run.sh check      # Verify all artifacts, purity gates, scoreboards, and 0 graph-invariant mismatches
bash run.sh score      # Run marsupial_deakin2013_v1.0 five-dimensional scoring and public bundle round-trip checks
bash run.sh external   # Run independent OrthoFinder 3.1.5 HOGs + AGORA 3.1 (10g/paper3 x vertebrates/basic x rep1/2) + common scoreboard
bash run.sh common     # Rebuild PANCAKE vs. AGORA common scoreboard from cached native and external bundles
bash run.sh evaluate   # Re-run all 15 structural evaluations on cached multigenome runs
bash run.sh html       # Regenerate all 6 native HTML reports and static karyotype-evolution tree figures
bash run.sh full       # End-to-end reproduction (reusing shared_vertebrates/ vertebrate caches)
```
