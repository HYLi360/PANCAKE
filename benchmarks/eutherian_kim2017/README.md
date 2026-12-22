# Eutherian Ancestral Karyotype Generalization Benchmark (Kim et al. 2017)

**Research question**: Can PANCAKE's independent all-pairs `coll -> multigenome (backbone) -> contiguous (CLSB + spanning)` reconstruction pipeline—across **21 vertebrate genomes (19 eutherian mammals spanning 10 orders + 2 outgroups [opossum and chicken], 231 all-pairs comparisons)** without using any whole-genome chain/net alignments or FISH priors—independently reproduce the karyotype structure, syntenic-block order and orientation (inversions), interchromosomal rearrangements, and branch-level evolutionary breakpoints across the 7 primate-lineage ancestral nodes (`EUT -> BOR -> EUA -> SIM -> CAT -> GAP -> HUC`) of [Kim et al. (2017), *PNAS* 114(27):E5379–E5388](https://doi.org/10.1073/pnas.1702012114) (DESCHRAMBLER)?

## Scoring Rubric (`eutherian_kim2017_v1.0` + `RI_100`) and Literature Audit of Reference Targets

The rubric in [`inputs/scoring_rubric.json`](inputs/scoring_rubric.json) follows the unified five-dimensional benchmark architecture: Gate 0 hard checks + D1 block purity and cross-superorder co-assignment (`20` pts) + D2 7-node ancestral partitioning (`25` pts) + D3 granularity-independent directed SF adjacency and orientation (`25` pts) + D4 FISH cytogenetics and eutherian landmarks (`20` pts) + D5 CAR cohesion, outgroup-drop robustness, and determinism (`10` pts). Cross-granularity comparisons use the resolution-independent score **`RI_100`**, which excludes native block purity `D1.1` (12 pts; evaluable denominator `88` on `21g` and `84` on `20g_no_gallus`). Round-trip re-scoring of the four-file `standard_export` bundle matches the native path identically across D1–D4.

Four literature-evidenced refinements of the reference targets (detailed in `inputs/scoring_rubric.json`):
1. **Table 2 FISH 16 associations -> 14 consensus associations**: The two `10p-12pq-22q` entries (`EUT` and `BOR`) have weak FISH support and were rejected by all four sequence-based pipelines in Kim 2017 (DESCHRAMBLER, ANGES, inferCARs, MGRA); Damas et al. (2022) only recovered `10-12-22` after adding platypus, four marsupials, and chromosome-level afrotherian/xenarthran genomes. `D4.1` formally scores the 14 consensus associations (including `EUT 14-15`, corroborated by FISH, ANGES, and Damas 2022), while retaining the two rejected entries as zero-weight diagnostics.
2. **`EUT 2n=44` (`EUT1=4-8p-2p-13`) vs. classical Zoo-FISH / Damas 2022 `2n=46`**: Both raw DESCHRAMBLER RACFs (`32` fragments) and curated chromosomes are evaluated; `D2.4` penalizes only interchromosomal chimeric false merges and respects Hard Rule 7 by not penalizing open unclosed fragments; `D5.1` awards full credit across `CAR in [19, 52]`.
3. **Human `chr2` (`2A+2B`) fusion coordinate corrected to `2q13` (`~114.36 Mb` hg19, IJdo et al. 1991)** rather than the centromere (`~92.3 Mb`): `D4.2` verifies separation of `<114.0 Mb` (`2A`) and `>114.7 Mb` (`2B`) across all 7 nodes (`EUT..HUC`).
4. **Bridging zero-gene DNA deserts in DESCHRAMBLER**: Approximately 25% of 300-kbp whole-genome DNA SFs contain no protein-coding genes. D3 bridges zero-gene deserts along each RACF over high-confidence intervals (`min_gap_prob >= 0.90`), ensuring gene-order tools (both PANCAKE and AGORA) are not penalized for intergenic deserts.

> **Authoritative frozen unified baseline (`../results/cross_benchmark_report.json` & `../results/d3_channel_split.json`)**: Under the frozen cross-benchmark default configuration (`outgroup_recovery=false`, `medoid` atom order), PANCAKE scores **`RI_100 = 88.83`** (`88.84` with `outgroup_recovery=true`; `D1.2 = 8.00`, `D2 = 23.24`, `D3 = 19.95`, `D4 = 17.05`, `D5 = 9.93`, `EUT n_car = 28`, `EUT raw ARI = 0.8816`, `signed_f1 = 0.8136`) versus AGORA `vertebrates` **`RI_100 = 88.36`** (singleton-debiased `89.63`, `n_car = 3,142`, `n_car_non_singleton = 97`) and AGORA `basic` **`85.77`** (singleton-debiased `87.05`). On the common-gene intersection (`n = 11,787` of `15,429` reference genes), PANCAKE achieves `EUT ARI = 0.8814` (`V = 0.9474`) versus AGORA `vertebrates` `0.8220` (`V = 0.9192`; `Delta ARI = +0.0594`). Per `../results/d3_channel_split.json`, `eutherian_kim2017` uses a fully external DESCHRAMBLER reference D3 channel (`d3_uses_parsimony_certified = false`), so `RI_100_strict_parsimony_free` equals `RI_100`.

## Formal Cross-Tool Comparison (PANCAKE vs. AGORA 3.1 + Independent OrthoFinder 3.1.5 HOGs)

AGORA 3.1 (`vertebrates` and `basic` workflows) takes independently computed **OrthoFinder 3.1.5 (`-M msa -A famsa -T fasttree -X`)** HOGs with zero access to PANCAKE or DESCHRAMBLER outputs; `20g_no_gallus` reuses the `21g` BLAST via OrthoFinder's `-b` option (zero duplicate DIAMOND runs). All four AGORA native conditions (`21g`/`20g_no_gallus` x `vertebrates`/`basic`) are **100% byte-identical** across two independent replicates (`rep1` vs. `rep2`) on all `ancGenome.*.list.bz2` files (`21g`: 20/20 nodes; `20g_no_gallus`: 19/19 nodes).

| Run | Panel | Tool & Input Route | Status | `RI_100` | `D1.2` / 8 | `D2` / 25 | `D3` / 25 | `D4` / 20 | `D5` | `EUT` / `HUC` CAR | `EUT` / `BOR` ARI | `EUT` sF1 | FISH14 | `HSA2` sep. | No-chicken ARI | Determ. |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `pancake_21g_k8_dn` | `21g` | PANCAKE `k8 density` (`medoid`) | `VALID` | **90.22** | 8.00 | **23.62** | 19.60 | **18.57** | 6.00/6 | 26 / 24 | **0.890** / **0.969** | 0.817 | **12/14** | 7/7 | — | exact |
| `pancake_21g_k8_oq_ref` | `21g` | PANCAKE `k8 orthquota` (`reference`) | `VALID` | **90.17** | 8.00 | 23.23 | 21.25 | 17.05 | **9.82/10** | 28 / 24 | 0.882 / **0.983** | **0.866** | **12/14** | 7/7 | 0.956 | exact |
| `pancake_21g_k8_oq` | `21g` | PANCAKE `k8 orthquota` (`medoid`, default) | `VALID` | **88.60** | 8.00 | 23.23 | 19.87 | 17.05 | **9.82/10** | 28 / 24 | 0.882 / **0.983** | 0.809 | **12/14** | 7/7 | 0.956 | exact |
| `agora_of_vertebrates_21g` | `21g` | AGORA 3.1 `vertebrates` + OrthoFinder HOG | `VALID` | 88.36 | 7.95 | 22.07 | **22.19** | 17.18 | 8.36/10 | 3,142 / 724 | 0.814 / 0.943 | 0.818 | 11/14 | 7/7 | **0.980** | exact |
| `agora_of_basic_21g` | `21g` | AGORA 3.1 `basic` + OrthoFinder HOG | `VALID` | 85.77 | 7.95 | 20.69 | 21.92 | 16.78 | 8.13/10 | 3,212 / 781 | 0.702 / 0.888 | 0.813 | 11/14 | 7/7 | 0.924 | exact |
| `pancake_20g_no_gallus_k8_oq` | `20g_no_gallus` | PANCAKE `k8 orthquota` (`medoid`) | `VALID` | **91.00** | 8.00 | **23.33** | 20.54 | **18.57** | **6.00/6** | 28 / 25 | **0.861** / **0.955** | **0.845** | **12/14** | 7/7 | — | exact |
| `agora_of_vertebrates_20g_no_gallus` | `20g_no_gallus` | AGORA 3.1 `vertebrates` + OrthoFinder HOG | `VALID` | 87.94 | 7.95 | 22.02 | **22.27** | 17.18 | 4.44/6 | 3,117 / 727 | 0.815 / 0.945 | 0.817 | 11/14 | 7/7 | — | exact |
| `agora_of_basic_20g_no_gallus` | `20g_no_gallus` | AGORA 3.1 `basic` + OrthoFinder HOG | `VALID` | 85.09 | 7.95 | 20.22 | 21.96 | 16.89 | 4.45/6 | 3,168 / 773 | 0.699 / 0.795 | 0.815 | 11/14 | 7/7 | — | exact |

**Key cross-tool conclusions**:
- **Higher overall score on both panels**: PANCAKE outperforms AGORA on both `21g` (`90.22` `dn` / `90.17` `oq_ref` / `88.60` `oq` vs. AGORA `vertebrates 88.36` / `basic 85.77`) and the chicken-outgroup-drop panel `20g_no_gallus` (`91.00` vs. `87.94` / `85.09`).
- **Clear lead in chromosome-scale structure and FISH consensus**: PANCAKE consistently leads `D2` partitioning (`23.23–23.62` vs. `22.07/20.69`; curated `EUT` ARI `0.921–0.931` vs. `0.841/0.700`), CAR cohesion and count (`EUT=26–28, HUC=24`, major-CAR anchor share `100.0%` vs. AGORA `EUT=3,142–3,212, HUC=724–781`, `D5=9.82/10` vs. `8.36/10`), and consensus FISH associations (`12/14` vs. `11/14`).
- **AGORA local gene-coverage advantage and `medoid` vs. `reference` diagnostic**: AGORA achieves `D3=22.19` primarily through ~99.7% single-gene HOG coverage (`cert_cov`) rather than higher local `sF1` (PANCAKE `oq_ref` attains `EUT sF1=0.866` vs. AGORA `0.818`). On the 21-species eutherian panel, legacy `reference` atom ordering (`D3=21.25`) exceeds default `medoid` (`D3=19.87`) by `+1.38` pts, indicating room to improve local `medoid` orientation across diverse mammalian clades.

## PANCAKE Ablation Matrix (`results/scored/scoreboard.tsv`)

| Configuration | Panel | Status | `RI_100` | `native_100` | `D1` / 20 | `D2` / 25 | `D3` / 25 | `D4` / 20 | `D5` | `EUT` cov. | `EUT` / `HUC` CAR | `EUT` sF1 | FISH14 |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `21g_k8_dn_clsb_span_rec` | `21g` | `VALID` | **90.22** | **91.20** | 19.76 | **23.62** | 19.60 | **18.57** | 6.00/6 | 77.0% | 26 / 24 | 0.817 | 12/14 |
| `21g_k8_oq_clsb_span_rec_ref` | `21g` | `VALID` | 90.17 | 91.16 | 19.81 | 23.23 | **21.25** | 17.05 | 9.82/10 | 76.4% | 28 / 24 | **0.866** | 12/14 |
| `21g_k8_dn_m200` | `21g` | `VALID` | 88.68 | 90.08 | 19.96 | 23.54 | 18.60 | 18.57 | 4.00/4 | 73.7% | 27 / 24 | 0.807 | 12/14 |
| `21g_k8_oq_clsb_span_rec` | `21g` | `VALID` | 88.60 | 89.78 | 19.81 | 23.23 | 19.87 | 17.05 | 9.82/10 | 76.4% | 28 / 24 | 0.809 | 12/14 |
| `21g_k8_oq_clsb_span` | `21g` | `VALID` | 87.98 | 89.31 | 19.81 | 23.23 | 19.87 | 17.05 | 4.00/4 | 76.4% | 28 / 24 | 0.809 | 12/14 |
| `21g_k8_oq_m200` | `21g` | `VALID` | 87.74 | 89.28 | 19.98 | 23.21 | 19.69 | 17.05 | 4.00/4 | 74.2% | 29 / 25 | 0.813 | 12/14 |
| `21g_k8_oq_nospan` | `21g` | `VALID` | 87.13 | 88.57 | 19.81 | 22.52 | 19.88 | 17.05 | 4.00/4 | 76.4% | 35 / 24 | 0.811 | 12/14 |
| `21g_k8_oq_noclsb` | `21g` | `VALID` | 79.10 | 81.77 | 19.61 | 20.50 | 17.84 | 14.91 | 4.00/4 | 64.0% | 36 / 24 | 0.852 | 9/14 |
| `21g_k8_oq_legacy_msu` | `21g` | `INVALID` | 62.15 | 66.88 | 18.70 | 15.04 | 9.55 | 14.91 | 6.00/6 | **43.1%** | 36 / 24 | — | 8/14 |
| `21g_k8_dn_legacy_msu` | `21g` | `INVALID` | 61.60 | 66.50 | 18.74 | 15.27 | 9.68 | 14.83 | 4.00/4 | **44.2%** | 38 / 24 | — | 7/14 |
| `20g_no_gallus_k8_oq` | `20g_no_gallus` | `VALID` | **91.00** | **92.12** | 20.00 | 23.33 | 20.54 | 18.57 | 6.00/6 | 77.9% | 28 / 25 | 0.845 | 12/14 |

> For full per-node dual-channel tables, `EUT1–20+X` recovery details, 19-species purity breakdowns, branch breakpoint analyses, and pipeline diagnostics, see [`REPORT.md`](REPORT.md).

## Directory Layout

```text
inputs/     tree.nwk, tree_20g_no_gallus.nwk, ploidy.tsv, panel_genomes.tsv,
            scoring_rubric.json, paper_targets.json, grch37_genes.tsv,
            deschrambler_parse_summary.json,
            deschrambler/{sfs,blocks,adjacencies}_{EUT,BOR,EUA,SIM,CAT,GAP,HUC}.tsv
scripts/    download_genomes.py / parse_paper_tables.py / prepare_panel.py /
            run_all_pairs.py / run_multigenome.py / evaluate_structure.py /
            score_rubric.py / score_all.py / score_common.py /
            run_orthofinder.py / prepare_agora_orthofinder.py / run_agora.py /
            export_agora.py / render_summary_figure.py
results/    12 structural evaluation JSON/TSV sets, scored/scoreboard.{tsv,json}, scored/common/scoreboard.{tsv,json}
html/       eutherian_kim2017_{orthquota,density}_{qc,evolution,filmstrip}.html (2x native HTML triplets)
figures/    eutherian_kim2017_summary.{png,svg}, karyotype_tree_k8_{orthquota,density}.{png,svg}
logs/       DIAMOND, coll, OrthoFinder, and AGORA logs
run.sh      prepare|pairs|multigenome|evaluate|score|external|common|html|figures|check|full
```

Bulk raw downloads, shared vertebrate caches (`shared_vertebrates/`), `multigenome` run directories, and OrthoFinder/AGORA external outputs are stored under `$PANCAKE_DATA_ROOT/` (configurable via `PANCAKE_DATA_ROOT` or `PANCAKE_EXTERNAL_ROOT`; defaults to `data/_cache/pancake_benchmarks/`).

## Quick Reproduction

```bash
bash run.sh check      # Verify 21-genome panel, 231 coll pairs, scoreboards, cross-tool artifacts, and 0 graph mismatches
bash run.sh score      # Re-run PANCAKE 11-configuration ablation scoring and standard_export round-trip checks
bash run.sh external   # Re-run independent OrthoFinder 3.1.5 (FAMSA+FastTree) and AGORA 3.1 (rep1+rep2)
bash run.sh common     # Re-run formal PANCAKE vs. AGORA two-panel comparison
bash run.sh evaluate   # Re-run all 12 structural evaluations on cached multigenome runs
bash run.sh html       # Regenerate all 6 native HTML reports and 2 static tree figures
bash run.sh figures    # Re-render the 4-panel evaluation summary figure
bash run.sh full       # End-to-end reproduction
```
