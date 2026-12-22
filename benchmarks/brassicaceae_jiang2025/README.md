# Brassicaceae Benchmark (Jiang et al. 2025)

**Question**: Can PANCAKE's all-pairs `coll -> multigenome (backbone + orthology_quota) -> contiguous (CLSB + spanning)` independent reconstruction pipeline—using zero literature karyotype priors and anonymous nuclear species trees—consistently reproduce the five key ancestral Brassicaceae karyotypes of [Jiang et al. (2025), *Nature Communications* 16:4631](https://doi.org/10.1038/s41467-025-59640-2) (`ACBK = 8`, `AKI = 8`, `tAKI = 8`, `AKII = 7`, `preAKII = 7`) across the 19-, 26-, 29-, and 34-genome panels (covering 24 chromosome-level core diploids, 8 polyploids—comprising 6 recent polyploids including hexaploid *Camelina sativa* and octoploid *Cardamine occulta*, 1 mesopolyploid *Heliophila variabilis*, and 1 pre-`At-α` WGD outgroup *Gynandropsis gynandra*—and 2 fragmented scaffold-level assemblies, totaling `1,133,634` deduplicated primary gene loci), while automatically detecting all polyploids and scaffold assemblies in a 100% blind run without `--ploidy`?

## Scoring Rubric (`brassicaceae_jiang2025_v1.0` + `RI_100`) and Literature/Data Audit

The scoring specification is defined in [`inputs/scoring_rubric.json`](inputs/scoring_rubric.json) using a five-dimension unified framework (Gate 0 hard gates + D1 core-24 diploid block purity and Jiang 2025 three-lineage co-assignment [`20` pts] + D2 five-ancestor partition [`25` pts] + D3 resolution-independent 100-gene reference-window signed adjacency and orientation [`25` pts] + D4 Brassicaceae landmark events, outgroup isolation, and polyploid resilience [`20` pts] + D5 CAR cohesion, polyploid/scaffold drop stability, and determinism [`10` pts]). Cross-resolution comparison uses the resolution-independent primary score **`RI_100`** obtained by excluding `D1.1` native block purity (`12` pts; `expanded34` max `88`, `expanded26` max `84`), and verifies exact round-trip equivalence between the four-file `standard_export` bundle and the native scoring path (`exp34_k8_oq`: `91.1315 == 91.1315`).

Five reference adjustments grounded in literature and data audits (see [`inputs/scoring_rubric.json`](inputs/scoring_rubric.json)):
1. **`preAKII` 6 descendant-backed chromosomes (`1,2,3,4,5,7`)**: On the nuclear species tree, `preAKII` (`N08`) is the MRCA of `Heliophilodae + Brassicodae` (excluding *Cardamine hirsuta*), whereas chromosome 6 of Jiang 2025 `preAKII.gff` borrowed outgroup `chi2s` as a proxy template. Evaluating only the 6 chromosomes directly backed by descendants `tar1s`/`mpy1s` (`22,135` mappable genes out of `24,953` [`88.7%`]; `22,136` raw GFF entries) guarantees fairness to clade-scoped tools such as AGORA.
2. **Exact nuclear-tree MRCA mapping**: On the anonymous `expanded26_nuclear` and `expanded34_nuclear` trees, all 5 Jiang 2025 ancestors (`ACBK`, `AKI`, `tAKI`, `AKII`, `preAKII`) resolve with exact extant-leaf clade MRCA equivalence (zero reliance on literature node labels).
3. **No forced closure (Hard Rule #7)**: Unpolarized pericentromeric inversions across clades remain open; `D2.4` penalizes only inter-chromosome chimeric false merges, and `D5.1` awards full CAR-count credit across `CAR ∈ [7, 16]`.
4. **Proteome isoform deduplication**: Raw `.pep.fa` files contain ~70,000 alternative splice isoforms absent from `beds_dedup` (e.g., *Arabidopsis thaliana* has `48,265` isoforms vs `27,408` primary loci, with zero `beds_dedup` loci missing). External OrthoFinder proteomes are strictly filtered to `beds_dedup` primary loci to ensure exact 1:1 locus equivalence.
5. **UTR-vs-CDS crosswalk completion**: `chi2s.gff` and `cru1s.gff` record mRNA spans including UTRs whereas `beds_dedup` records CDS coordinates, so legacy exact-endpoint matching mapped only `3.4%` / `0.4%`. Adding strict 1:1 chromosome bijection plus unique same-strand physical interval overlap increases mappable coverage to **`23,476` (`AKI`)** and **`14,713` (`tAKI`)** (`ACBK`: **`23,752`**), revealing PANCAKE achieves `ARI 0.998–0.999` and `99.9%` purity across `ACBK`, `AKI`, and `tAKI`.

## Formal Cross-Tool Comparison (PANCAKE vs AGORA 3.1 + Independent OrthoFinder 3.1.5 HOGs)

Independent **OrthoFinder 3.1.5** (`-M msa -A famsa -T fasttree -X`, wall time `5h 59m`, `21,566 s`) was executed on `expanded34` (34 genomes, `1,133,634` deduplicated primary gene loci, including hexaploid *Camelina sativa* and octoploid *Cardamine occulta*). On `expanded26` (the 26-genome core panel: 24 diploids + *G. gynandra* + *H. variabilis*, excluding the 6 recent polyploids and 2 scaffold assemblies), OrthoFinder reused the `expanded34` BLAST database via `-b` (zero redundant DIAMOND runs, wall time `1h 04m`, `3,858 s`) to generate all internal-node HOGs. AGORA 3.1 `plants` and `basic` were then run completely on both panels (`rep1 + rep2`). All four native AGORA configurations (`expanded34`/`expanded26` × `plants`/`basic`) produced **100% byte-identical** `ancGenome.*.list.bz2` files across independent replicates (`expanded34`: 33/33; `expanded26`: 25/25).

- **Note on official `agora-plants.py` polyploid flags `-minSize=0.7 -maxSize=1.8`**: Default `-minSize=0.9 -maxSize=1.1` filters Pass-1 backbone genes by mean per-species copy count `<= 1.1`, which on `expanded34` (8 polyploids, mean copy count `1.36–1.45`) retains only **`4 / 52,134` (`0.0%`)** of `ACBK` genes and causes `integr-fillin` to treat ~51.8k genes as singletons, triggering $O(|S|^2)$ out-of-memory failure (`>47 GiB`). Using AGORA's official CLI parameters `-minSize=0.7 -maxSize=1.8` restores Pass-1 backbone genes to `15,306–19,226` (`33%–63%`) across nodes, allowing `agora-plants.py` to finish cleanly and outperform `agora-basic.py` on every dimension (`expanded34`: `74.39` vs `53.09`).
- **Alignment with the frozen unified 9-benchmark baseline (`../results/cross_benchmark_report.json`)**: The panel-local scoreboard below (`results/scored/common/scoreboard.tsv`) records `PANCAKE_exp34_k8_oq` at `RI_100 = 91.13` (`D3 = 18.97`, `win_sF1 = 0.617`), while the frozen unified evaluation (`cross_benchmark_report.json`, `pancake_default` and `pancake_default_rec`) scores `RI_100 = 91.14` (`RI_100_singleton_debiased = 91.14`, `D3 = 18.98`, `signed_f1 = 0.6176`), with all other dimensions identical (`D1.2 = 7.60`, `D2 = 24.03`, `D4 = 19.60`, `D5 = 10.00`, `ACBK ARI = 0.9988`, `n_car = 8`; AGORA `plants` `74.39` and `basic` `53.09` match exactly, with `RI_100_singleton_debiased` unchanged). On the `13,150`-gene common `ACBK` intersection (`cross_benchmark_report.json`), PANCAKE achieves `ARI = 0.9988` (`V = 0.9979`) vs AGORA `plants` `ARI = 0.7007` (`V = 0.7551`, `ΔARI = +0.2981`).

| Run | Panel | Tool & Input Route | Status | `RI_100` | `D1.2` / 8 | `D2` / 25 | `D3` / 25 | `D4` / 20 | `D5` | `ACBK` / `AKI` / `AKII` CAR | `ACBK` / `AKI` / `AKII` ARI | Window sF1 | Ori. Concordance | `ACBK` 8 chr | `tAKI` Sep. | Drop-Polyploid ARI | Determinism |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `PANCAKE_exp34_k8_oq` | `expanded34` | PANCAKE `k8 orthquota` (prior `--ploidy`) | `VALID` | **91.13** | **7.60** | **24.03** | 18.97 | **19.60** | **10.00/10** | **8 / 8 / 8** | **0.999 / 0.999 / 0.919** | 0.617 | 0.729 | 8/8 | 6/6 | **0.973** | exact |
| `PANCAKE_exp34_k8_oq_blind` | `expanded34` | PANCAKE `k8 orthquota` (**100% blind, no `--ploidy`**) | `VALID` | **91.13** | **7.60** | **24.03** | 18.97 | **19.60** | **10.00/10** | **8 / 8 / 8** | **0.999 / 0.999 / 0.919** | 0.617 | 0.729 | 8/8 | 6/6 | **0.973** | exact |
| `AGORA_plants_exp34` | `expanded34` | AGORA 3.1 `plants` (`-minSize=0.7 -maxSize=1.8`) + HOG | `VALID` | 74.39 | 5.88 | 14.28 | **23.56** | 16.88 | 4.85/10 | 27,584 / 24,773 / 8,354 | 0.597 / 0.694 / 0.612 | **0.926** | 0.963 | 8/8 | 6/6 | 0.555 | exact |
| `AGORA_basic_exp34` | `expanded34` | AGORA 3.1 `basic` + OrthoFinder HOG | `VALID` | 53.09 | 4.89 | 6.37 | 19.31 | 12.23 | 3.93/10 | 28,671 / 26,086 / 8,902 | 0.185 / 0.230 / 0.184 | 0.826 | **0.971** | 8/8 | 6/6 | 0.432 | exact |
| `PANCAKE_exp26_k8_oq` | `expanded26` | PANCAKE `k8 orthquota` (26-genome core panel) | `VALID` | **93.63** | **7.72** | **24.71** | 21.07 | **19.15** | **6.00/6** | **8 / 8 / 7** | **0.998 / 0.998 / 1.000** | 0.743 | 0.831 | **8/8** | **6/6** | — | exact |
| `AGORA_plants_exp26` | `expanded26` | AGORA 3.1 `plants` (`-minSize=0.7 -maxSize=1.8`) + HOG | `VALID` | 68.62 | 5.79 | 11.76 | **22.56** | 13.78 | 3.75/6 | 19,720 / 15,596 / 6,368 | 0.419 / 0.709 / 0.347 | **0.900** | 0.966 | 7/8 | **6/6** | — | exact |
| `AGORA_basic_exp26` | `expanded26` | AGORA 3.1 `basic` + OrthoFinder HOG | `VALID` | 53.31 | 4.71 | 6.15 | 18.32 | 11.89 | 3.72/6 | 20,394 / 16,092 / 6,651 | 0.175 / 0.215 / 0.212 | 0.799 | **0.968** | **8/8** | 5/6 | — | exact |

**Key Cross-Tool Findings**:
- **Large lead of `+16.74` to `+25.01` pts across both panels**: Even against AGORA `plants` with its official polyploid flags enabled, PANCAKE leads decisively on `expanded34` (**`91.13`** [`91.14` in `cross_benchmark_report.json`] vs `74.39` / `53.09`) and `expanded26` (**`93.63`** vs `68.62` / `53.31`), and the **100% blind run without `--ploidy`** matches the prior-informed run to four decimal places.
- **Wide gap in chromosome-scale global karyotype recovery and polyploid-drop stability**: PANCAKE converges accurately to `ACBK = 8` (ARI `0.999`), `AKI = 8` (`0.999`), and `AKII = 7–8` (`expanded26 ARI = 1.000`), with `34g vs 26g` polyploid+scaffold-drop stability ARI of **`0.973`** (`D5 = 10.00/10`). AGORA `plants` remains fragmented into `19,720–27,584` CARs (`781` non-singleton CARs on `expanded34` `ACBK`, `ACBK ARI = 0.419–0.597`, `drop_ARI = 0.555`, and merges two `ACBK` chromosomes into one dominant CAR on `expanded26` [`7/8`]).
- **AGORA `plants` advantage on local gene order**: AGORA `plants` is strong on local signed adjacency and orientation within 100-gene reference windows (`D3 = 23.56/25`, `sF1 = 0.926`, `ori = 96.3%` vs PANCAKE `D3 = 18.97–21.67`, `sF1 = 0.617–0.793`), illustrating the complementarity between single-gene local chaining and chromosome-scale ancestral karyotype reconstruction.

## PANCAKE Full Panel and Ablation Matrix (`results/scored/scoreboard.tsv`)

| Configuration | Panel | Status | `RI_100` | `native_100` | `D1` / 20 | `D2` / 25 | `D3` / 25 | `D4` / 20 | `D5` | `ACBK` Cov. | `ACBK` / `AKI` / `AKII` CAR | `ACBK` / `AKII` ARI | Window sF1 |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `exp34_k8_oq_clsb_span_ref` | `expanded34` | `VALID` | **92.84** | **92.19** | 18.09 | 24.03 | **20.48** | 19.60 | **10.00/10** | 62.7% | 8 / 8 / 8 | 0.999 / 0.919 | **0.730** |
| `exp34_k8_oq_clsb_span` | `expanded34` | `VALID` | 91.13 | 90.69 | 18.09 | 24.03 | 18.97 | 19.60 | **10.00/10** | 62.7% | 8 / 8 / 8 | 0.999 / 0.919 | 0.617 |
| `exp34_k8_oq_blind_noploidy` | `expanded34` | `VALID` | 91.13 | 90.69 | 18.09 | 24.03 | 18.97 | 19.60 | **10.00/10** | 62.7% | 8 / 8 / 8 | 0.999 / 0.919 | 0.617 |
| `exp34_k8_oq_nospan` | `expanded34` | `VALID` | 91.07 | 90.61 | 18.09 | 24.26 | 18.97 | 19.85 | 4.00/4 | 62.7% | 8 / 8 / 8 | 0.999 / 0.956 | 0.617 |
| `exp34_k8_oq_noclsb` | `expanded34` | `VALID` | 88.17 | 89.68 | 18.74 | 22.37 | 19.82 | 19.37 | 4.00/4 | 50.6% | 9 / 8 / 9 | 0.994 / 0.951 | 0.696 |
| `exp34_k8_oq_legacy_msu` | `expanded34` | `INVALID` | 70.08 | 73.90 | 18.60 | 20.70 | 7.73 | 18.44 | 4.00/4 | 50.7% | 14 / 15 / 8 | 0.883 / 0.989 | 0.000 |
| `exp29_k8_oq_clsb_span` | `expanded29` | `VALID` | 93.12 | 93.20 | 18.96 | 23.99 | 20.66 | 19.86 | 6.00/6 | 70.6% | 9 / 9 / 7 | 0.957 / 0.997 | 0.724 |
| `exp26_k8_oq_clsb_span` | `expanded26` | `VALID` | 93.63 | 93.71 | 19.03 | **24.71** | 21.07 | 19.15 | 6.00/6 | 73.6% | **8 / 8 / 7** | **0.998 / 1.000** | 0.743 |
| `exp26_k8_oq_clsb_span_ref` | `expanded26` | `VALID` | **94.35** | **94.34** | 19.03 | **24.71** | **21.67** | 19.15 | 6.00/6 | 73.6% | **8 / 8 / 7** | **0.998 / 1.000** | **0.793** |

**Key Conclusions**:
1. **Exact equivalence between 100% blind and prior-informed modes**: `exp34_k8_oq_blind_noploidy` (without `--ploidy`) agrees with the prior-informed mode to four decimal places across every dimension (`91.13 == 91.13`, `D5 = 10.00/10`), detecting `2/2` fragmented scaffold assemblies and isolating all `24` chromosome-level diploid reference genomes.
2. **Convergence to published chromosome counts and near-unity ARI across panels**: `expanded26` outputs `ACBK = 8` (ARI `0.998`), `AKI = 8` (`0.998`), `tAKI = 8` (`0.998`), and `AKII = 7` (**ARI `1.000`**); after adding 6 recent polyploids (including hexaploid and octoploid genomes) and 2 fragmented scaffold assemblies, `expanded34` retains `ACBK = 8` (ARI **`0.999`**), `AKI = 8` (**`0.999`**), `tAKI = 8` (**`0.998`**), and a polyploid-drop stability ARI of **`0.973`**.

Full developmental history, regression root-cause analyses, scientific findings, and per-node metrics are documented in [`REPORT.md`](REPORT.md).

## Directory Layout

```text
inputs/     tree_expanded{19,26,26_nuclear,29_nuclear,34_nuclear}.nwk, ploidy_*.tsv, scoring_rubric.json
scripts/    prepare_panel*.py / run_multigenome.py / evaluate_structure.py /
            score_rubric.py / score_all.py / score_common.py /
            run_orthofinder.py / prepare_agora_orthofinder.py / run_agora.py / export_agora.py
results/    Four-panel evaluation JSON/TSV files, scored/scoreboard.{tsv,json}, scored/common/scoreboard.{tsv,json}
html/       Four-panel native HTML report triplets (*_qc / *_evolution / *_filmstrip, 12 files total)
run.sh      multigenome|evaluate|html|score|external|common|check|full
```

## Quick Reproduction

```bash
bash run.sh check       # Verify 4-panel v3 outputs, graph invariants, scoreboards, HTML consistency, and 34-sp 100% blind run
bash run.sh score       # Re-score the 9 PANCAKE panel/ablation configurations and standard_export round-trip check
bash run.sh common      # Re-run the cross-tool comparison scoreboard
bash run.sh evaluate    # Re-run 4-panel structural evaluation on cached v3 multigenome runs
bash run.sh html        # Regenerate all 12 native HTML reports across the 4 panels
bash run.sh full        # Re-run the full 4-panel workflow from cached .coll files
```
