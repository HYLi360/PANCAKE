# Avian Ancestral Karyotype and Microchromosome / Fragmented-Assembly Stress Benchmark (Damas et al. 2018)

**Research question**: Can PANCAKE's independent all-pairs `coll -> multigenome (backbone) -> contiguous (CLSB + spanning)` reconstruction pipeline—on a 20-genome avian and amniote-outgroup panel characterized by a **15-fold bimodal macro-/microchromosome gene-count distribution** and **extensive scaffold-level assembly fragmentation** (without using any DESCHRAMBLER outputs or markers from the paper)—(1) independently reproduce the ancestral karyotypes (`AVI`–`ETF`) and key evolutionary events of [Damas et al. (2018), *Genome Biology* 19:155](https://doi.org/10.1186/s13059-018-1544-8); (2) quantify retention versus loss of microchromosomes and VGP ultra-microchromosomes across `min_block_columns`, `min_locus_columns`, `scale`, and `orthology_quota` vs. `density` settings; and (3) characterize when fragmented scaffold assemblies are cleanly isolated by `scaffold_auto_detect` versus when they break thresholds and degrade macroblock and CAR reconstruction?

**Key conclusions (refreshed through the `c08fea3` engine upgrade and subsequent tracked evaluation/scoring artifacts, with strict truth-channel isolation)**:

1. **All 28 Damas 2018 curated ancestral chromosomes reach `ARI = 1.0000`, and VGP ultra-microchromosome recovery under default `m=120` improves from `2/11` to `5/11`**:
   - Under `Full-20 k8_orthquota m=120` (protocol default), `AVI` is reconstructed into **34 CARs (7 major + 27 single-block)** (`results/eval_full_k8_oq_m120_rec.json`), with `car_edge_mismatch == 0` across all 15 internal nodes: **10/10 macrochromosomes + 18/18 Damas microchromosomes (including 7/7 `<5 Mbp` ultra-microchromosomes)** achieve **overall ARI = `1.0000` (`Macro = 1.0000 / Micro = 1.0000`)** (up from `0.9991` pre-fix), with macro/micro weighted block chromosome purity of **`99.40% / 100.00%`** (`99.42%` at the `c08fea3` checkpoint). Driven by **P0 #1 relative-coverage microchromosome rescue**, PANCAKE recovers **5/11** additional VGP microchromosomes as intact single CARs without lowering default `m=120` (up from `2/11` pre-fix; **`6/11`** at `m=60`, **`7/11`** on `Damas-70%`). Across the matrix, `Chrom-12 k8 m=120` ARI rises from `0.9521` to `0.9989` (and at the `c08fea3` checkpoint `Full-20 k4 m=30` rose from `0.9260` to `0.9911`; `0.929` in the subsequent rubric-scored refresh).
2. **`Damas-70%` (70% scaffold ingroup) automatic scaffold detection fully closed (`8/8 TP, 0 FN`)**:
   - Driven by the **P0 #2 composite three-signal `_detect_scaffold_genomes` detector**, on the `Damas-70%` stress panel replicating Damas 2018's ~70% scaffold ingroup fraction, `auto` detects all **8/8 scaffold assemblies (0 FN / 0 FP)** and is **100% bit-identical** to `explicit`: at the `c08fea3` checkpoint macroblocks dropped from `211` to `55`, `AVI` CARs from `60` to `40`, overall ARI rose from `0.7404` to `0.8981` (+0.158), and `Micro ARI` rose from `0.9572` to `1.0000` with **`7/11`** VGP microchromosomes (in the refreshed tracked `results/eval_damas70_k8_oq_m30_auto.json` and `scoreboard.tsv`, `auto` and `explicit` remain bit-identical with `63` blocks, `41` CARs [9 major + 32 single-block], overall ARI `0.8989`, `Micro ARI = 1.0000`, and `7/11` VGP microchromosomes).
3. **CLI color-frame synchronization, large-panel guardrails, and 100% preservation of core avian evolutionary landmarks**:
   - `report evolution --root-node AVI` correctly outputs `"color_frame": "AVI ancestor (n=34)"`; `legacy_msu` triggers `legacy_msu_large_n_warning` for `N=20 >= 15`; and `AVI1 -> 1+1A` (`TEL -> EUF`), chicken `4+4A` fusion, turkey `AVI2` fission, peregrine falcon/budgerigar large-scale fusions, and `AVI17/19/22` conservation across ~92 MY are all robustly reproduced.

For full per-node tables, chromosome-by-chromosome retention diagnostics across 39 chromosomes, the 26-configuration evaluation matrix, fragmentation ablations, and pipeline improvement verification, see [`REPORT.md`](REPORT.md).

## Independent Five-Dimensional Scoring System (`avian_damas2018_v1.0` + `RI_100`)

This benchmark implements the pipeline-independent five-dimensional scoring rubric shared across the PANCAKE benchmark suite (`inputs/scoring_rubric.json`, `scripts/score_rubric.py`, `scripts/score_all.py`) covering both the complete **20-genome mixed panel (`full`: 9 chromosome-level birds + 7 scaffold-level birds + 4 amniote outgroups)** and the **12-genome chromosome-only panel (`chrom_only`)** (with `high_scaffold` 15g and `damas70` 13g stress panels evaluated alongside). It supports native PANCAKE runs and the four-file public bundle (`--export-dir`: `leaf_blocks.tsv`, `ancestral_karyotype.json`, `branch_wgd.tsv`, `atoms.tsv`), evaluating D3 over six backbone nodes (`AVI, NEO, NEA, EUF, PSI, PAR`) via resolution-independent `(atom_rank, canonical_column_rank)` directed marker ordering. The primary score **`RI_100`** excludes native block purity `D1.1` (12 pts).

> **Authoritative frozen unified baseline (`../results/cross_benchmark_report.json` & `../results/d3_channel_split.json`)**: Under the frozen cross-benchmark default configuration (`outgroup_recovery=false`, `medoid` atom order), PANCAKE achieves **`RI_100 = 94.77`** (`94.68` with `outgroup_recovery=true`; `D1.2 = 7.90`, `D2 = 24.95`, `D3 = 21.08`, `D4 = 19.50`, `D5 = 9.97`, `n_car = 34`, `AVI ARI = 1.0000`, `signed_f1 = 0.7115`) versus AGORA `vertebrates` **`RI_100 = 90.22`** (singleton-debiased `91.00`, `n_car = 1,251`, `n_car_non_singleton = 153`) and AGORA `basic` **`88.35`** (singleton-debiased `89.10`). On the common-gene intersection (`n = 10,064` of `12,639` reference genes), PANCAKE achieves `AVI ARI = 1.0000` (`V = 1.0000`) versus AGORA `vertebrates` `0.8083` (`V = 0.9435`; `Delta ARI = +0.1917`). Per `../results/d3_channel_split.json`, `avian_damas2018` uses a fully external reference D3 channel (`d3_uses_parsimony_certified = false`), so `RI_100_strict_parsimony_free` equals `RI_100` (`94.77` vs. `90.22`, `Delta = +4.55`).

### Literature Audit of Reference Targets and VGP Microchromosome Revision

- **Extending Damas 2018's 28 curated ancestral chromosomes to the modern VGP ~39–40-chromosome avian ancestral karyotype (adopted from Damas et al. 2018 *Genome Biol.* 19:155; extended per Rhie et al. 2021 *Nature* 592:737–746, Waters et al. 2021 *PNAS* 118:e2112494118, Huang et al. 2023 *Nature* 614:721–728)**: The short-read zebra finch reference `taeGut3.2.4` used in Damas et al. (2018) lacked 11 high-GC microchromosomes (`chr16, 25, 29–37`), so the paper reported 28 curated chromosomes (10 macro + 18 micro). Modern VGP long-read/T2T avian assemblies establish that all 11 are bona fide ancestral avian/amniote microchromosomes (`2n ~ 78–80`). Consequently, the rubric never penalizes CAR counts above `n = 28`: `D4.1` (8 pts) scores the 28 Damas curated chromosomes (10 macro + 18 micro), `D4.2` (3 pts) rewards the 6 gene-rich VGP microchromosomes (`25, 29, 30, 34, 35, 36`; the remaining 5 dot microchromosomes are tracked as zero-weight diagnostics), and the `D5.1` full-credit CAR band spans `[26, 48]`.
- **Zero-leakage independent RefSeq 1:1 gene-symbol ruler**: Built directly from RefSeq `gene_maps/*.tsv` (**12,639 strict 1:1 avian orthologs** and **740 conserved synteny markers**, never reading PANCAKE, AGORA, or DESCHRAMBLER outputs), yielding **607–646 multi-branch parsimony-certified directed adjacencies** across `AVI..PAR` (607–643 on the `full` panel).
- **Five purely ancestral evolutionary landmarks (`D4.3`, 9 pts, fully pipeline-independent)**: (1) `AVI1 -> 1 + 1A` exact fission on `TEL -> EUF` (unified in `AVI/NEO/NEA/TEL`, strictly split in `EUF/PSI/PAR`, 3 pts); (2) `AVI4` and `AVI4A` kept separate across chicken ancestors (`AVI/NEO/Galloanserae/Galliformes`, 2 pts); (3) `AVI2` intact as a single CAR across turkey ancestors (`AVI/NEO/Galliformes`, 1.5 pts); (4) `AVI17/19/22` strictly conserved over ~92 MY (`AVI..PAR`, 1.5 pts); and (5) ancestral chromosomes involved in derived peregrine falcon and budgerigar fusions kept separate in `EUF`/`PSI` (1 pt).
- **Microchromosome-friendly resolution-independent "substantial CAR" cohesion and round-trip verification**: Because avian microchromosomes naturally form single-block CARs in macroblock pipelines, `D5.1` defines a substantial CAR as having `>= 20` 1:1 orthologs or covering `>= 50%` of its dominant chromosome. Re-scoring `full_k8_oq_m120_rec/standard_export` matches the native scores identically across `D1–D4`.

### PANCAKE Full-Matrix Scoreboard (`results/scored/scoreboard.tsv`)

| Run | Panel | Gate0 | `RI_100` | Raw norm. | D1 (20) | D2 (25) | D3 (25) | D4 | D5 | CAR (`AVI/EUF`) | Orth. cov. | `AVI/EUF` ARI | `AVI` sF1 | VGP6 | `AVI1` fission | Drop-scaff ARI |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|---:|---|---:|---|---:|---:|
| `full_k4_oq_m120_rec` | `full` | VALID | **94.76** | 95.39 | **20.00** | 24.76 | 21.65 | 19.00/20 | 9.98/10 | 32 / 34 | 87.4% | 0.995 / 0.973 | 0.755 | 4/6 | **3.00** | 0.996 |
| `full_k8_oq_m120_rec` (protocol default) | `full` | VALID | **94.62** | 95.27 | 19.90 | **24.81** | 21.06 | **19.50/20** | **9.99/10** | 34 / 36 | 79.8% | **1.000 / 0.977** | 0.708 | 5/6 | **3.00** | **0.999** |
| `full_k8_oq_m120_auto` (no recovery) | `full` | VALID | 94.23 | 94.96 | 19.90 | 24.80 | 21.06 | 19.50/20 | 4.00/4 | 34 / 36 | 79.8% | 1.000 / 0.977 | 0.708 | 5/6 | 3.00 | — |
| `full_k4_oq_m30_rec` | `full` | VALID | 93.64 | 94.40 | 20.00 | 24.15 | **21.74** | 18.59/20 | 9.92/10 | 37 / 36 | **90.1%** | 0.929 / **0.980** | **0.756** | 5/6 | 2.31 | 0.981 |
| `full_k8_oq_m120_rec_ref` (legacy ref) | `full` | VALID | 93.55 | 94.33 | 19.90 | 24.81 | 20.12 | 19.50/20 | 9.99/10 | 34 / 36 | 79.8% | 1.000 / 0.977 | 0.670 | 5/6 | 3.00 | 0.999 |
| `full_k8_oq_m60_rec` | `full` | VALID | 93.15 | 94.02 | 19.94 | 24.47 | 21.06 | 18.92/20 | 4.00/4 | 37 / 39 | 81.1% | 0.996 / 0.964 | 0.708 | **6/6** | 1.94 | — |
| `full_k8_dn_m120_rec` (density) | `full` | VALID | 92.17 | 93.15 | 19.80 | 23.81 | 21.40 | 18.41/20 | 6.00/6 | 32 / 35 | 76.1% | 1.000 / 0.965 | 0.732 | 3/6 | 3.00 | — |
| `full_k8_oq_m30_rec` | `full` | VALID | 91.99 | 92.95 | 19.97 | 24.03 | 20.97 | 18.32/20 | 9.66/10 | 43 / 42 | 81.7% | 0.921 / 0.962 | 0.705 | 5/6 | 2.06 | 0.917 |
| `full_k4_dn_m30_rec` (density) | `full` | VALID | 91.67 | 92.73 | 20.00 | 24.43 | 21.40 | 17.34/20 | 4.00/4 | 33 / 35 | 89.0% | 0.957 / 0.971 | 0.747 | 3/6 | 2.31 | — |
| `full_k8_oq_m30_nospan` | `full` | VALID | 91.19 | 92.32 | 19.97 | 23.72 | 20.99 | 18.11/20 | 3.99/4 | 44 / 44 | 81.7% | 0.940 / 0.941 | 0.705 | 5/6 | 2.06 | — |
| `full_k8_oq_m30_noclsb` | `full` | VALID | 90.98 | 92.13 | 19.96 | 23.61 | 21.00 | 18.04/20 | 3.98/4 | 45 / 46 | 81.6% | 0.939 / 0.927 | 0.709 | 5/6 | 2.06 | — |
| `full_k8_oq_m30_scaff_disabled` (no scaff filter) | `full` | VALID | 88.99 | 90.40 | 20.00 | 22.98 | 20.67 | 17.33/20 | 3.99/4 | 48 / 45 | 82.5% | 0.908 / 0.856 | 0.672 | 4/6 | 2.13 | — |
| `full_k8_oq_legacy_msu` (legacy unsigned) | `full` | **INVALID** | 52.78 | 58.68 | 17.38 | 8.58 | 8.75 | 15.66/20 | 5.96/6 | 31 / 48 | 15.0% | 0.986 / 0.720 | unknown | 0/6 | 2.63 | — |
| `chrom_k4_oq_m120_rec` | `chrom_only` | VALID | **94.68** | 95.35 | 20.00 | 24.88 | **21.66** | 19.00/20 | 6.00/6 | 32 / 35 | 90.6% | **1.000** / 0.965 | **0.760** | 4/6 | **3.00** | — |
| `chrom_k8_oq_m120_rec` | `chrom_only` | VALID | 94.38 | 95.08 | 20.00 | **24.91** | 20.91 | **19.47/20** | 6.00/6 | 34 / 35 | 87.3% | 0.999 / **0.999** | 0.706 | 5/6 | **3.00** | — |
| `chrom_k4_oq_m30_rec` | `chrom_only` | VALID | 93.32 | 94.15 | 20.00 | 24.29 | 21.64 | 18.47/20 | 6.00/6 | 38 / 38 | **92.6%** | 0.927 / 0.960 | 0.754 | 5/6 | 2.25 | — |
| `chrom_k8_oq_m30_rec` | `chrom_only` | VALID | 91.66 | 92.70 | 20.00 | 23.98 | 20.77 | 18.25/20 | 5.99/6 | 39 / 39 | 88.7% | 0.989 / 0.909 | 0.701 | 4/6 | 2.50 | — |
| `damas70_k8_oq_m30_auto` (70% scaffold) | `damas70` | VALID | 91.68 | 92.77 | 19.99 | 23.58 | 21.32 | 16.00/17.5 | 3.99/4 | 41 / — | 82.9% | 0.899 / — | 0.741 | **6/6** | 0.00 | — |
| `highscaff_k8_oq_m30_auto` (58% scaffold) | `high_scaffold` | VALID | 90.39 | 91.65 | 20.00 | 23.40 | 21.32 | 15.14/17.5 | 4.00/4 | 40 / — | 86.8% | 0.820 / — | 0.734 | 4/6 | 0.94 | — |

### Formal External Comparison (AGORA 3.1 `vertebrates`/`basic` + Independent OrthoFinder 3.1.5 HOGs, `results/scored/common/scoreboard.tsv`)

AGORA uses independently computed OrthoFinder 3.1.5 HOGs (`-M msa -A famsa -T fasttree -X`, with zero leakage from PANCAKE or RefSeq symbol tables; `chrom_only` reuses the 144 directed chromosome-only BLAST files via OrthoFinder's `-b` option). Both the native multi-stage vertebrate workflow (`agora-vertebrates.py`) and the single-stage baseline (`agora-basic.py`) were executed on both panels across two independent replicates (`rep1`/`rep2`), with 100% byte-identical `ancGenome.*.list.bz2` outputs across all four conditions (`full`: 19/19 nodes; `chrom_only`: 11/11 nodes).

| Panel | Run | Gate0 | `RI_100` | Raw score | D2 (25) | D3 (25) | D4 (20) | D5 | CAR (`AVI/EUF`) | `AVI/EUF` ARI | `AVI` sF1 | Subst. CAR share | Damas mac/mic | VGP6 | `AVI1` fission | Drop-scaff ARI |
|---|---|---|---:|---:|---:|---:|---:|---:|---|---|---:|---:|---|---|---:|---:|
| `full` | **PANCAKE `full_k4_oq_m120` (medoid)** | VALID | **94.76** | 95.39/100 | 24.76 | 21.65 | 19.00 | 9.98/10 | **32 / 34** | 0.995 / 0.973 | 0.755 | **99.9%** | 10/10 · 18/18 | 4/6 | **3.00** | 0.996 |
| `full` | **PANCAKE `full_k8_oq_m120` (default medoid)** | VALID | **94.62** | 95.27/100 | **24.81** | 21.06 | **19.50** | **9.99/10** | **34 / 36** | **1.000 / 0.977** | 0.708 | **99.9%** | 10/10 · 18/18 | 5/6 | **3.00** | **0.999** |
| `full` | PANCAKE `full_k8_oq_m120_ref` (legacy ref) | VALID | 93.55 | 94.33/100 | **24.81** | 20.12 | **19.50** | **9.99/10** | 34 / 36 | **1.000 / 0.977** | 0.670 | **99.9%** | 10/10 · 18/18 | 5/6 | **3.00** | **0.999** |
| `full` | AGORA `vertebrates` + OrthoFinder HOG | VALID | **90.22** | 91.40/100 | 21.70 | **24.13** | 17.04 | 8.56/10 | 1,251 / 846 | 0.799 / 0.809 | **0.915** | 98.0% | 10/10 · 18/18 | **6/6** | 2.31 | 0.982 |
| `full` | AGORA `basic` + OrthoFinder HOG | VALID | **88.35** | 89.75/100 | 20.77 | 24.10 | 16.67 | 8.23/10 | 1,295 / 921 | 0.734 / 0.807 | 0.914 | 98.0% | 10/10 · 18/18 | **6/6** | 2.13 | 0.902 |
| `chrom_only` | **PANCAKE `chrom_k4_oq_m120`** | VALID | **94.68** | 91.53/96 | 24.88 | 21.66 | 19.00 | **6.00/6** | **32 / 35** | **1.000** / 0.965 | 0.760 | **99.9%** | 10/10 · 18/18 | 4/6 | **3.00** | — |
| `chrom_only` | PANCAKE `chrom_k8_oq_m120` | VALID | **94.38** | 91.28/96 | **24.91** | 20.91 | **19.47** | **6.00/6** | 34 / 35 | 0.999 / **0.999** | 0.706 | **100.0%** | 10/10 · 18/18 | 5/6 | **3.00** | — |
| `chrom_only` | AGORA `vertebrates` + OrthoFinder HOG | VALID | **89.92** | 87.54/96 | 21.55 | **24.22** | 17.10 | 4.69/6 | 977 / 551 | 0.800 / 0.808 | **0.921** | 98.0% | 10/10 · 18/18 | **6/6** | 2.25 | — |
| `chrom_only` | AGORA `basic` + OrthoFinder HOG | VALID | **89.34** | 87.04/96 | 21.73 | 24.18 | 16.47 | 4.68/6 | 996 / 569 | 0.748 / 0.875 | 0.919 | 97.7% | 10/10 · 18/18 | **6/6** | 1.75 | — |

Key observations:
- **PANCAKE leads by `+4.40` to `+4.76` points even on a 20-genome diploid vertebrate panel where AGORA is strongest**: In the symmetric `full` 100/100 comparison, PANCAKE `k4_oq_m120` (**`94.76`**) and protocol-default `k8_oq_m120` (**`94.62`**) outperform AGORA `vertebrates` (`90.22`) and `basic` (`88.35`) across D2 ancestral partitioning (**`24.81 / 24.76`** vs. `21.70 / 20.77`; `AVI ARI 1.000 / 0.995` vs. `0.799 / 0.734`, zero chimeric CARs), D4 microchromosomes and Damas 2018 landmarks (**`19.50`** vs. `17.04 / 16.67`; PANCAKE recovers 10/10 macro + 18/18 Damas microchromosomes as intact single CARs and scores **`9.0/9.0`** on all five landmarks, whereas AGORA `vertebrates` scores `6.50/9.0`, prematurely fusing `AVI4/4A` in half of galliform ancestors and fragmenting `AVI1`/`AVI2`), and D5 cohesion and 8-scaffold-drop robustness (**`9.99/10`**, `CAR = 34/36`, drop-scaffold `ARI = 0.9988`, vs. `8.56 / 8.23` with `CAR = 1,251/846` and AGORA `basic` drop-scaffold `ARI = 0.902`).
- **AGORA `vertebrates` shows clear single-gene D3 and ultra-microchromosome sensitivity advantages**: AGORA achieves **`24.13–24.22`** in single-gene local directed adjacency D3 (`AVI sF1 0.915–0.921` vs. PANCAKE `0.708–0.760`), and its single-gene resolution captures all `6/6` core VGP microchromosomes at the gene level (covering all `11/11` VGP microchromosomes, though several remain fragmented).
- **Safe `medoid` atom ordering outperforms legacy `reference` on the 20-species panel**: `full_k8_oq_m120` (safe `medoid`) improves D3 by **`+0.94`** points over legacy `reference` (`21.06` vs. `20.12`, `RI_100 +1.07`), avoiding single-reference inversion bias; meanwhile disabling automatic scaffold detection (`full_k8_oq_m30_scaff_disabled`) drops `RI_100` to `88.99` (`EUF ARI` from `0.962` to `0.856`), directly quantifying the value of scaffold isolation.

## Directory Layout

```text
inputs/     tree.nwk (20-species mixed), tree_chrom_only.nwk (12-species chr-only),
            tree_high_scaffold.nwk (15-species 58% scaffold), tree_damas70.nwk (13-species 70% scaffold),
            ploidy.tsv, panel_genomes.tsv, paper_targets.json, scoring_rubric.json
scripts/    download_genomes.py / prepare_panel.py / run_all_pairs.py /
            run_multigenome.py / evaluate_structure.py / score_rubric.py /
            score_all.py / score_common.py / run_orthofinder.py /
            prepare_agora_orthofinder.py / run_agora.py / export_agora.py /
            render_summary_figure.py
results/    26 evaluation JSONs and matching _chr_retention.tsv / _block_purity.tsv /
            _car_composition.tsv / _adjacencies.tsv, scored/{,common/}scoreboard.{tsv,json}
html/       avian_damas2018_{full,chrom}_orthquota_{qc,evolution,filmstrip}.html (2x native HTML triplets)
figures/    avian_damas2018_summary.{png,svg}, karyotype_tree_{full,chrom}_k8_orthquota.{png,svg}
logs/       DIAMOND, pancake coll, OrthoFinder, and AGORA logs (bulk raw payloads/caches live under $PANCAKE_DATA_ROOT)
run.sh      prepare|pairs|multigenome|evaluate|score|common|external|html|figures|check|full
```

## Quick Reproduction

```bash
bash run.sh check      # Verify 210 coll pairs, core invariants (car_edge_mismatch==0), scoreboards, and figures
bash run.sh score      # Run avian_damas2018_v1.0 five-dimensional scoring and public bundle round-trip checks
bash run.sh external   # Run independent OrthoFinder 3.1.5 (famsa+fasttree) HOGs + AGORA 3.1 (vertebrates/basic) + common scoreboard
bash run.sh common     # Rebuild PANCAKE vs. AGORA common scoreboard from cached native and external bundles
bash run.sh evaluate   # Re-run all 26 structural and ablation evaluations on cached multigenome runs
bash run.sh html       # Regenerate all 6 native HTML reports and 2 static karyotype-evolution tree figures
bash run.sh figures    # Re-render the 4-panel diagnostic summary figure
bash run.sh full       # End-to-end reproduction (reusing shared_vertebrates/ vertebrate caches)
```
