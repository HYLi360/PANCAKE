# Deep Multi-Node Mammalian Ancestral Karyotype Generalization Benchmark (Damas et al. 2022)

**Research question**: Can PANCAKE's reference-free `coll -> multigenome (backbone) -> contiguous (CLSB + spanning)` independent reconstruction pipeline—at scale across **34 vertebrate genomes (32 mammals spanning all 23 extant orders + 2 sauropsid outgroups [chicken and Chinese alligator], 595 all-pairs comparisons spanning ~320 Mya of amniote evolution, comprising 25 chromosome-level and 9 scaffold-level assemblies)** without reading any published ancestral blocks or EBR annotations—robustly reproduce the **16 mammalian ancestral nodes** along the human, cattle, and sloth lineages (core 8-node human lineage `aMAM -> aTHE -> aEUT -> aBOR -> aEUA -> aEUC -> aPMT -> aPRT`), the 1,215 conserved multispecies homologous synteny blocks (`msHSBs`), 320-Mya single-chicken-chromosome conservation, and noise resistance against extreme drafts (1,169-scaffold Sunda colugo) reported in [Damas et al. (2022), *PNAS* 119(40):e2209139119](https://doi.org/10.1073/pnas.2209139119)?

## Scoring Rubric (`mammal_damas2022_v1.0` + `RI_100`) and Literature Audit of Reference Targets

The rubric in [`inputs/scoring_rubric.json`](inputs/scoring_rubric.json) uses the unified five-dimensional architecture: Gate 0 hard checks + D1 extant block purity across 25 chromosome-level genomes and 4-clade co-assignment (`20` pts) + D2 8-node deep and crown ancestral partitioning (`25` pts) + D3 granularity-independent `msHSB` directed adjacency and orientation (`25` pts) + D4 320-Mya landmarks and conservation (`20` pts) + D5 CAR cohesion, scaffold-drop robustness, and determinism (`10` pts). Cross-granularity comparisons use the resolution-independent primary score **`RI_100`** excluding native block purity `D1.1` (12 pts; evaluable denominator `88` on 34g `full` and `84` on 25g `n24_chr`). Round-trip re-scoring of the four-file `standard_export` bundle matches the native path identically (`full_k8_oq`: `90.1816 == 90.1816`).

Four data- and literature-audited reference refinements (detailed in `inputs/scoring_rubric.json`):
1. **Raw DESCHRAMBLER RACFs vs. cytogenetically curated chromosomes (Hard Rule 7)**: Automated DESCHRAMBLER reconstruction in Damas 2022 Table S1 closes only to `74` / `63` RACFs at deep nodes `aMAM` (177 Mya) and `aTHE` (159 Mya), before manual cytogenetic curation merges them into `20` / `18` chromosomes. `D2.1` evaluates `aMAM/aTHE` with a `60%` raw-RACF + `40%` curated-chromosome composite, and `D5.1` awards full credit across `aMAM in [18, 80]`, `aEUT in [18, 45]`, and `aBOR in [20, 48]` without forcing closure.
2. **Evolutionary-stage split of Table S7 ancestral syntenies**: Direct audit of Datasets S12+S3 (`paper_human_to_ancestors.tsv`) confirms that `HSA 1-6`, `5-18`, and `7-17` occur only in `aMAM/aTHE` and undergo fission on `aTHE -> aEUT`, while `aEUT` and `aBOR` retain 7 associations (`3-21, 4-8, 12-22, 14-15, 16-19, 7-16, 10-12`). `D4.1` jointly tests all 10 `aMAM` associations, retention of the 7 `aEUT/aBOR` associations, and stage-specific separation of `1-6 / 5-18 / 7-17`.
3. **Evaluating Table 1's 11 single-chicken-chromosome 320-Mya conservations via `aMAM` human gene sets**: Chicken `GGA32` carries only 10 annotated protein-coding genes in GRCg7b, and clade-scoped external tools (such as AGORA) do not embed outgroup chicken genes at `aMAM`. Scoring all 11 conserved chromosomes (`MAM 7,8,9,11,12,14,15,16,17,19,X`) using the `290–709` GRCh38 human genes mapped to each `aMAM` chromosome in Dataset S12 eliminates microchromosome annotation bias and ensures strict cross-tool fairness.
4. **Exact GRCh38 `HSA 2A/2B` fusion coordinate**: Dataset S12 places `aPRT` `chr13` (`2A`) and `chr11` (`2B`) at GRCh38 `chr2: 113.40–113.62 Mb` (`2q13`, IJdo et al. 1991); `D4.4` verifies their separation across all human-lineage ancestors.

> **Authoritative frozen unified baseline (`../results/cross_benchmark_report.json` & `../results/d3_channel_split.json`)**: Under the frozen cross-benchmark default configuration (`outgroup_recovery=false`, `medoid` atom order), PANCAKE scores **`RI_100 = 89.95`** (`89.99` with `outgroup_recovery=true`; `D1.2 = 8.00`, `D2 = 21.64`, `D3 = 21.48`, `D4 = 18.14`, `D5 = 9.90`, `aEUT n_car = 26`, `aEUT ARI = 0.9060`, `msHSB signed_f1 = 0.7557`) versus AGORA `vertebrates` **`RI_100 = 80.70`** (singleton-debiased **`86.40`**, where removing singleton CARs raises AGORA's `msHSB` single-CAR integrity from `64.29%` to `83.86%` and `D4.3` from `0.00` to `4.87/5.0`, vs. PANCAKE `100.0%` / `5.00/5.0` both raw and debiased) and AGORA `basic` **`78.64`** (singleton-debiased `84.22`). On the `aEUT` common-gene intersection (`n = 11,508` of `19,064` reference genes), PANCAKE achieves `ARI = 0.9061` (`V = 0.9624`) versus AGORA `vertebrates` `ARI = 0.9634` (`V = 0.9576`). Per `../results/d3_channel_split.json`, `mammal_damas2022` uses a fully external Damas 2022 reference D3 channel (`d3_uses_parsimony_certified = false`), so `RI_100_strict_parsimony_free` equals `RI_100` (`89.95` vs. `80.70`, `Delta = +9.25`).

## Formal Cross-Tool Comparison (PANCAKE vs. AGORA 3.1 + Independent OrthoFinder 3.1.5 HOGs)

AGORA 3.1 (`vertebrates` and `basic` workflows) uses independently computed **OrthoFinder 3.1.5 (`-M msa -A famsa -T fasttree -X`)** HOGs (`full` 34g: `5h 28m`, covering all 33 internal nodes; `n24_chr` 25g: `39m 51s` via `-b` BLAST reuse, covering 24 internal nodes) with zero access to PANCAKE or Damas 2022 tables. All four AGORA native conditions (`full`/`n24_chr` x `vertebrates`/`basic`) are **100% byte-identical** across two independent replicates (`rep1` vs. `rep2`) on all `ancGenome.*.list.bz2` outputs.

| Run | Panel | Tool & Input Route | Status | `RI_100` | `D1.2` / 8 | `D2` / 25 | `D3` / 25 | `D4` / 20 | `D5` | `aMAM` / `aEUT` CAR | `aMAM` rARI | `aEUT` / `aBOR` / `aPRT` ARI | `msHSB` sF1 | `msHSB` 1-CAR | Table 1 Coh. | Drop-scaff ARI | Determ. |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `PANCAKE_full_k8_dn` | `full` | PANCAKE `k8 density` (`medoid`) | `VALID` | **90.29** | **8.00** | 21.56 | 21.94 | 18.01 | 9.96/10 | 45 / 25 | **0.680** | 0.908 / **0.977** / 0.935 | 0.778 | **100.0%** | **0.879** | 0.944 | exact |
| `PANCAKE_full_k8_oq` | `full` | PANCAKE `k8 orthquota` (`medoid`, primary) | `VALID` | **90.18** | **8.00** | 21.56 | 21.65 | **18.26** | 9.89/10 | 50 / 27 | 0.649 | 0.892 / 0.972 / 0.959 | 0.767 | **100.0%** | 0.878 | 0.935 | exact |
| `PANCAKE_full_sparse_clade_hub` | `full` | PANCAKE sparse `clade_hub` (125 pairs, 4.76x fewer) | `VALID` | **90.01** | **8.00** | **21.59** | 21.70 | 17.91 | **10.00/10** | 49 / 26 | 0.657 | **0.920** / 0.976 / **0.967** | 0.771 | **100.0%** | 0.847 | **0.960** | exact |
| `AGORA_vertebrates_full` | `full` | AGORA 3.1 `vertebrates` + OrthoFinder HOG | `VALID` | 80.70 | 7.96 | 19.20 | **23.62** | 12.69 | 7.54/10 | 3,506 / 4,138 | 0.414 | 0.910 / 0.915 / 0.728 | **0.925** | 64.3% | 0.414 | 0.911 | exact |
| `AGORA_basic_full` | `full` | AGORA 3.1 `basic` + OrthoFinder HOG | `VALID` | 78.64 | 7.96 | 17.98 | 23.51 | 12.94 | 6.81/10 | 3,574 / 4,379 | 0.355 | 0.824 / 0.850 / 0.640 | 0.921 | 63.8% | 0.400 | 0.812 | exact |
| `PANCAKE_n24_chr_k8_oq` | `n24_chr` | PANCAKE `k8 orthquota` (25 chr-level) | `VALID` | **90.33** | **7.99** | **21.34** | 22.18 | **18.37** | **6.00/6** | 39 / 24 | **0.627** | 0.913 / **0.981** / **0.982** | 0.814 | **100.0%** | **0.948** | — | exact |
| `AGORA_vertebrates_n24_chr` | `n24_chr` | AGORA 3.1 `vertebrates` + OrthoFinder HOG | `VALID` | 80.04 | 7.97 | 19.20 | **23.70** | 12.55 | 3.81/6 | 3,437 / 3,196 | 0.368 | **0.916** / 0.920 / 0.736 | **0.928** | 64.6% | 0.370 | — | exact |
| `AGORA_basic_n24_chr` | `n24_chr` | AGORA 3.1 `basic` + OrthoFinder HOG | `VALID` | 76.22 | 7.97 | 16.15 | 23.61 | 12.49 | 3.80/6 | 3,498 / 3,332 | 0.335 | 0.672 / 0.760 / 0.613 | 0.923 | 64.4% | 0.333 | — | exact |

**Key cross-tool conclusions**:
- **PANCAKE leads by `+9.3–10.3` points on the 34-genome 320-Mya deep panel**: Both all-pairs (`90.29` / `90.18`) and native sparse `clade_hub` using only 125 pairs (4.76x pair reduction, 2.06x faster, 2.33x lower RSS; `90.01`, perfect `D5=10.00/10`) substantially outperform AGORA `vertebrates` (`80.70`) and `basic` (`78.64`), and the margin widens on the 25-genome chromosome-only panel (`90.33` vs. `80.04` / `76.22`).
- **Large gap in 177-Mya contiguity and 320-Mya conservation**: AGORA fragments `aMAM` into `3,506–3,574` CARs (raw RACF ARI `0.414/0.355`), splitting **35.7%** of Damas 2022 conserved `msHSBs` across multiple CARs (single-CAR integrity `64.3%`; `83.9%` after singleton debiasing) and dropping mean Table 1 single-chicken-chromosome cohesion to `41.4%`. PANCAKE converges `aMAM` to `45–50` CARs, preserves **100.0%** of covered `msHSBs` intact in single CARs, and reaches **`87.8%–87.9%`** Table 1 cohesion (**`94.8%`** on `n24_chr`).
- **Effective isolation of extreme drafts (1,169-scaffold colugo)**: At `aPMT` (parent of `Galeopterus_variegatus`), AGORA ARI drops to `0.583/0.559` and propagates downstream into 7-Mya `aPRT` (ARI `0.728/0.640`). PANCAKE automatically isolates `Galeopterus_variegatus`, keeping `aPMT` ARI at `0.849–0.882` (CAR purity `99.7%–99.8%`) and `aPRT` ARI at `0.959–0.967`.
- **AGORA's local-resolution strengths**: AGORA excels in local directed `msHSB` adjacency and orientation (`D3=23.62/25`, `msHSB sF1=0.925`, orientation concordance `98.0%`) and recovers `10/10` `aMAM` and `7/7` `aEUT` Table S7 associations via 98.5% gene coverage (`D4.1=5.44–5.74/6` vs. PANCAKE `4.63`).

## PANCAKE Ablation Matrix (`results/scored/scoreboard.tsv`)

| Configuration | Panel | Status | `RI_100` | `native_100` | `D1` / 20 | `D2` / 25 | `D3` / 25 | `D4` / 20 | `D5` | `aMAM` / `aEUT` Cov. | `aMAM` / `aEUT` CAR | `aMAM` rARI | `aEUT` ARI | `msHSB` sF1 |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `full_k8_oq_clsb_span_rec_ref` | `full` | `VALID` | **91.17** | **92.00** | 19.76 | 21.56 | **22.52** | 18.26 | 9.89/10 | 60.6% / 60.5% | 50 / 27 | 0.649 | 0.892 | **0.829** |
| `full_k8_dn_clsb_span_rec` | `full` | `VALID` | 90.29 | 91.46 | **20.00** | 21.56 | 21.94 | 18.01 | 9.96/10 | 59.7% / 60.4% | 45 / 25 | **0.680** | 0.908 | 0.778 |
| `full_k8_oq_clsb_span_rec` | `full` | `VALID` | 90.18 | 91.13 | 19.76 | 21.56 | 21.65 | 18.26 | 9.89/10 | 60.6% / 60.5% | 50 / 27 | 0.649 | 0.892 | 0.767 |
| `full_k8_oq_noiso` | `full` | `VALID` | 90.14 | 91.40 | 20.00 | 21.62 | 21.72 | **18.58** | 4.00/4 | 60.1% / 59.9% | 45 / 24 | 0.660 | 0.918 | 0.762 |
| `full_sparse_clade_hub_k8_oq` | `full` | `VALID` | 90.01 | 91.09 | 19.88 | 21.59 | 21.70 | 17.91 | **10.00/10** | 61.5% / 62.2% | 49 / 26 | 0.657 | **0.920** | 0.771 |
| `full_k8_oq_d0p25` | `full` | `VALID` | 89.83 | 91.11 | 19.98 | **21.65** | 21.67 | 18.35 | 4.00/4 | 60.4% / 60.7% | 52 / 26 | 0.657 | 0.909 | 0.765 |
| `full_k8_oq_nospan` | `full` | `VALID` | 88.28 | 89.53 | 19.76 | 21.21 | 21.67 | 17.67 | 3.84/4 | 60.6% / 60.5% | 93 / 28 | 0.503 | 0.896 | 0.768 |
| `full_k8_oq_noclsb` | `full` | `INVALID` | 80.27 | 82.79 | 19.93 | 16.93 | 20.22 | 16.74 | 4.00/4 | **45.2% / 45.9%** | 80 / 25 | 0.503 | 0.894 | 0.804 |
| `full_k8_oq_legacy_msu` | `full` | `INVALID` | 46.89 | 53.67 | 17.62 | 7.38 | 7.91 | 13.54 | 4.00/4 | **11.9% / 11.9%** | 36 / 26 | 0.627 | 0.787 | 0.000 |
| `n24_chr_k8_oq_clsb_span_rec` | `n24_chr` | `VALID` | **90.33** | 91.38 | 19.84 | 21.34 | 22.18 | 18.37 | 6.00/6 | 66.9% / 66.6% | 39 / 24 | 0.627 | 0.913 | 0.814 |

> For the full 17-node comparison table, scaling measurements, 320-Mya conservation audit, and pipeline diagnostics, see [`REPORT.md`](REPORT.md).

## Directory Layout

```text
inputs/     tree.nwk, tree_n24_chr.nwk, ploidy.tsv, panel_genomes.tsv,
            scoring_rubric.json, paper_targets.json,
            paper_sd03_human_racfs.tsv, paper_human_to_ancestors.tsv,
            paper_sd10_mshsbs.tsv, paper_sd0{7,8,9}_{human,sloth,cattle}_ebrs.tsv
scripts/    download_genomes.py / parse_paper_tables.py / prepare_panel.py /
            run_all_pairs.py / run_multigenome.py / evaluate_structure.py /
            score_rubric.py / score_all.py / score_common.py /
            run_orthofinder.py / prepare_agora_orthofinder.py / run_agora.py /
            export_agora.py / render_summary_figure.py
results/    15 evaluation JSON/TSV sets (14 from run.sh evaluate + sparse clade_hub) plus
            sparse_clade_hub_perf.json, scored/scoreboard.{tsv,json}, scored/common/scoreboard.{tsv,json}
html/       mammal_damas2022_{orthquota,density}_{qc,evolution,filmstrip}.html (2x native HTML triplets)
figures/    mammal_damas2022_summary.{png,svg}, karyotype_tree_k8_{orthquota,density}.{png,svg}
logs/       DIAMOND, coll, OrthoFinder, and AGORA logs
run.sh      prepare|pairs|multigenome|evaluate|html|figures|score|external|common|check|full
```

Bulk raw genomes, shared vertebrate caches (`shared_vertebrates/`), `multigenome` run directories, and OrthoFinder/AGORA external artifacts are stored under `$PANCAKE_DATA_ROOT/` (configurable via `PANCAKE_DATA_ROOT` or `PANCAKE_EXTERNAL_ROOT`; defaults to `data/_cache/pancake_benchmarks/`).

## Quick Reproduction

```bash
bash run.sh check       # Verify 34-genome / 595-pair artifacts, graph invariants, and scoreboards
bash run.sh score       # Re-run PANCAKE 10-configuration ablation/sparse scoring and standard_export round-trip checks
bash run.sh external    # Re-run independent OrthoFinder 3.1.5 (FAMSA+FastTree) and AGORA 3.1 (rep1+rep2)
bash run.sh common      # Re-run formal PANCAKE vs. AGORA two-panel comparison
bash run.sh evaluate    # Re-run the 14 structural evaluations on cached multigenome runs
bash run.sh html        # Regenerate all 6 native HTML reports and 2 static karyotype-evolution tree figures
bash run.sh figures     # Re-render the 4-panel summary figure
bash run.sh full        # End-to-end reproduction
```
