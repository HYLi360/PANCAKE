# Marsupial Ancestral Karyotype Independent Reproduction Benchmark (Deakin et al. 2013)

> **Evaluation protocol and truth-channel isolation statement**: This benchmark strictly isolates reconstruction inputs from cytogenetic truth—PANCAKE consumes only GFF3/protein sequences from 10 RefSeq genomes, the published species tree (`inputs/tree.nwk`), and an empty WGD table (`inputs/ploidy.tsv`, as crown marsupials lack subsequent WGD), and **never reads** Additional file 1 FISH gene localizations or `C1–C19` chromosome-painting assignments. Bulk raw downloads, shared vertebrate BLAST/coll caches, and `multigenome` intermediates live under `$PANCAKE_DATA_ROOT/{shared_vertebrates,marsupial_deakin2013}/`. Evaluations strictly follow Hard Rule 7 (never force closure; report ties and fragments openly) and Hard Rule 8 (literal text labels for chromosomes and genes).

## 0. `c08fea3` Before-vs-After Upgrade Summary and Post-`c08fea3` Unified Baseline

Re-running 5 `multigenome` configurations (reusing 55 cached `.coll` pairs), 15 structural evaluations, 6 native HTML reports, and targeted feature checks (archived in `results/eval_c08fea3_features.json`) on **`c08fea3`** demonstrated the direct effect of **Issue E (non-scaffold false-positive fix + node-scoped block refinement)** and **Issue D (intra-CLSB single-leaf fission audit)**:

| Dimension / Metric (`k8_orthquota` `CLSB+span+rec`) | Pre-fix | `c08fea3` (global 9-mammal ref) | `c08fea3` Node-Scoped (`refine_nodes`) | Key Upgrade |
|---|---:|---:|---:|---|
| **`Homo_sapiens` / `Ornithorhynchus` scaffold misclassification** | **Misclassified as scaffolds** (human collapsed to 13, platypus to 9) | **0 misclassifications** (human restored to **22**, platypus **26**) | Same (`Gallus` sole basal outgroup) | **P0 #2 + Issue E** composite scaffold detector + `n_seqs<=45 & med>=250` guard |
| **Global macroblocks / `Theria` CARs (paper `n=19`)** | `16` blocks / `Theria = 8` (collapsed to marsupial-like) | **`95` blocks / `Theria = 43`** (pan-mammalian resolution) | **`refine_nodes=("Theria",)` -> 55 blocks / 32 CARs** (8 therian refs) | **Issue E** non-scaffold fix + node-scoped refinement |
| **`Marsupialia` CARs / `M1–MX` purity / 7-species block purity** | `8` / `100.00%` / `97.94%` | `19` (`span`: `17`) / **`100.00%`** / **`99.40%`** | **`refine_nodes=("Marsupialia",)` -> 19 blocks / 10 CARs (`amb=0, conf=0`)** | Pan-mammalian breakpoints increase purity and adjacency test power |
| **`Marsupialia` / `Australidelphia` certified signed adj. recall** | `3/3` / `5/5` | **`17/17 (100%)`** (`span`) / **`17/17 (100%)`** | `amb=0, conf=0` | 100% directed ancestral adjacency retention on 95-block backbone |
| **`Dasyuridae` node (paper `n=7`)** | `CAR = 9` (`M2` inversion conflict split) | `CAR = 11` (`amb=0`) | **`refine_nodes=("Dasyuridae",)` -> exact `7 blocks / 7 CARs (amb=0, conf=0)`** | **Issue D + E** inversion-conflict damping + node refinement recovers exact `n=7` |
| **Intra-CLSB single-leaf private fission audit (`intra_clsb_fission`)** | `Tvu`/`Meu` private fissions masked by CLSB | **`Meu`: 2 `intra_clsb_fission`** (`Hsa`: 5, `Oan`: 10, `Gga`: 3) | 7-marsupial scope: **`Meu`: 2 + `Tvu`: 1 (`C13/C14`)** | **Issue D** terminal-branch intra-CLSB fission audit |
| **`report evolution --root-node Marsupialia` color-frame sync** | Printed `Amniota ancestor` | **`Marsupialia ancestor (n=19)`** (refreshed HTML: **`n=10`**; `dn`: **`n=11`**) | Auto-synced to `--root-node` | **P0 #2** CLI color-frame sync |

> **Key mechanistic note**: The pre-fix output of "only 16 large macroblocks and `Marsupialia = 8 CARs (M_ARI = 0.9524)`" was an unintended artifact of the legacy `L95[n//3]` scaffold detector mislabeling chromosome-level human (`n=23`) and platypus (`n=31`) as scaffolds and dropping them from `ref_genomes`, which collapsed `Homo_sapiens` to 13 pseudo-chromosomes, `Ornithorhynchus` to 9, and `Theria` to marsupial `n=8`. Fixing this in `c08fea3` restored all 9 mammals as references (`M1–MX` CAR purity **100.00%**, 7-marsupial block purity **99.40%**, independent `Theria` resolution), while `refine_nodes=("Marsupialia", "Theria", "Dasyuridae")` provides exact node-scoped segmentation (`Marsupialia`: 10 CARs, `amb=0, conf=0`; `Dasyuridae`: exact **`7/7` CARs**).
>
> **Reconciliation with refreshed tracked artifacts and frozen unified baseline**: Subsequent post-`c08fea3` refreshes updated the tracked `results/eval_*.json`, `results/scored/scoreboard.tsv`, and `html/*_evolution.html`, where default global `k8_orthquota CLSB+span+rec` itself converges to **`Marsupialia = 10` CARs, `Australidelphia = 7` CARs, `Theria = 30` CARs**, whole-genome `M_ARI = 0.8573` (`316`-marker RBH `ARI = 0.8320`, `Australidelphia ARI = 1.0000`), and `html` `color_frame = "Marsupialia ancestor (n=10)"` (`k8_density`: `n=11`, `Marsupialia = 11` CARs, `Australidelphia = 8` CARs, `Theria = 29` CARs). For the authoritative frozen cross-benchmark baseline, see [`../results/cross_benchmark_report.json`](../results/cross_benchmark_report.json) (PANCAKE frozen default: `RI_100 = 93.54`, `D2 = 23.45`, `D3 = 22.68`, `D4 = 19.23`, `D5 = 8.95`, `Marsupialia n_car = 10`, `ARI = 0.8320`, `signed_f1 = 0.8240`; AGORA `vertebrates`: `RI_100 = 89.81`), [`../results/external_comparators_report.json`](../results/external_comparators_report.json) (DESCHRAMBLER `RI_100 = 93.54`, strict parsimony-free `92.71` vs. PANCAKE `95.40`; MGRA2 failed upstream), and [`../results/d3_channel_split.json`](../results/d3_channel_split.json) (`RI_100_independent_d3_only = 95.25` vs. AGORA `88.01`; `RI_100_strict_parsimony_free = 95.40` vs. `87.93`).

## 1. Research Question and Published Reference

- **Target paper**: Janine E. Deakin, Margaret L. Delbridge, Edda Koina, Nicole Harley, Amanda E. Alsop, Chenwei Wang, Vidushi S. Patel, Jennifer A. Marshall Graves (2013), *Reconstruction of the ancestral marsupial karyotype from comparative gene maps*, *BMC Evolutionary Biology* 13:258, DOI: [10.1186/1471-2148-13-258](https://doi.org/10.1186/1471-2148-13-258) (`PMCID: PMC4222502`).
- **Why this benchmark is uniquely valuable**: Unlike studies relying solely on computational gene-order solvers (MLGO/MGR/DESCHRAMBLER), Deakin et al.'s `2n = 14` ancestral marsupial karyotype rests on **wet-lab cytogenetic evidence**—two-color BAC-FISH physically anchored **554 genes** onto chromosomes of the highly fragmented tammar wallaby draft (*Macropus/Notamacropus eugenii*, 379,858 scaffolds in 2013; 242 newly mapped plus 312 prior; Additional file 1 provides all 411 ordered mappings across chromosomes 1, 2, 3, 4, 6, 7, and X), integrated with cross-species chromosome painting (**19 conserved segments `C1–C19`** from Rens et al. 2003), gray short-tailed opossum (*Monodelphis domestica*), and human/chicken outgroups to resolve the 40-year `2n = 14` vs. `2n = 22` debate:
  - **Ancestral marsupial karyotype (`2n = 14`, `n = 7`)** (Fig. 9A & Additional file 2):
    - **M1**: `C1 – C2 – C3 – C4 – C5 – C6`
    - **M2**: `C8 – C7 – C9`
    - **M3**: `C10 – C12 – C11`
    - **M4**: `C13 – C14`
    - **M5**: `C15 – C16`
    - **M6**: `C17 – C18`
    - **MX**: `C19`
  - **Ancestral therian karyotype (`Theria`, `2n = 38`, `n = 19`)** (Fig. 9B & Fig. 10): Comparing marsupial segment associations against eutherian (human) and avian (chicken) outgroups inferred fusion-dominated evolution toward large `2n = 14` chromosomes in marsupials versus fission-dominated evolution in eutherians.
- **PANCAKE independent route**: Reference-free all-pairs DIAMOND blastp (`-e 1e-5 -k 10 --sensitive`) + `pancake coll --impl power3 --repeat-number 10` (10 genomes = 55 pairs, 15 shared with other vertebrate benchmarks in `shared_vertebrates/`) -> frozen `backbone` multigenome model (`orthology_quota`, `density=0.5`, `scale=4` sensitivity, and 5-genome `paper3` taxon-sampling ablation) -> Phase S2/S3 `contiguous` directed macroblocks + tree-aware CLSB + `-fd` outgroup `spanning` + `outgroup_recovery` (benchmarked against `no-spanning`, `no-CLSB`, `m=200`, and `legacy_msu`).

## 2. Panel Construction and Cross-Era Audit of Deakin 2013 Wet-Lab FISH Maps

### 2.1 10-Genome RefSeq Chromosome-Level Panel

In 2013 only opossum (*M. domestica* `monDom5`) had a chromosome-level assembly, while devil, wallaby, and platypus were highly fragmented scaffolds. Modern NCBI RefSeq provides chromosome-level VGP/reference assemblies for all 7 marsupials spanning major clades and all 3 vertebrate outgroups:

| Code | Species | RefSeq Assembly | Clade / Role | Published `2n` (`n`) | Nuclear Chrs | Deduplicated Genes | FISH Symbol Match Rate |
|---|---|---|---|---:|---:|---:|---:|
| `Mdo` | *Monodelphis domestica* | `GCF_027887165.2` (`mMonDom1.pri`) | Ameridelphia (paper core) | 18 (9) | 10 (`1–8,X,Y`) | 20,894 | 83.5% (340/407) |
| `Gag` | *Gracilinanus agilis* | `GCF_016433145.1` (`AgileGrace`) | Ameridelphia `2n=14` control | 14 (7) | 7 (`1–6,X`) | 18,971 | 76.2% (310/407) |
| `Dgl` | *Dromiciops gliroides* | `GCF_019393635.1` (`mDroGli1.pri`) | Basal Australidelphia `2n=14` | 14 (7) | 7 (`1–6,X`) | 21,600 | 81.8% (333/407) |
| `Sha` | *Sarcophilus harrisii* | `GCF_902635505.1` (`mSarHar1.11`) | Dasyuridae (paper core `2n=14`) | 14 (7) | 8 (`1–6,X,Y`) | 19,671 | 85.3% (347/407) |
| `Scr` | *Sminthopsis crassicaudata* | `GCF_048593235.1` (`ASM4859323v1`) | Dasyuridae (S2 painting ref.) | 14 (7) | 7 (`1–6,X`) | 19,586 | 83.5% (340/407) |
| `Meu` | *Notamacropus eugenii* | `GCF_028372415.1` (`mMacEug1.pri_v2`) | Diprotodontia (paper FISH species) | 16 (8) | 9 (`1–7,X,Y`) | 21,359 | **85.8% (349/407)** |
| `Tvu` | *Trichosurus vulpecula* | `GCF_011100635.1` (`mTriVul1.pri`) | Diprotodontia (S2 `C13/C14` fission) | 20 (10) | 10 (`1–9,X`) | 22,016 | 76.4% (311/407) |
| `Hsa` | *Homo sapiens* | `GCF_000001405.40` (`GRCh38.p14`) | Eutheria outgroup (paper core) | 46 (23) | 24 (`1–22,X,Y`) | 19,497 | 88.9% (362/407) |
| `Oan` | *Ornithorhynchus anatinus* | `GCF_004115215.2` (`mOrnAna1.pri.v4`) | Monotremata outgroup (paper discussion) | 52 (26) | 31 | 17,587 | 79.4% (323/407) |
| `Gga` | *Gallus gallus* | `GCF_016699485.2` (`GRCg7b`) | Aves outgroup (paper core) | 78 (39) | 41 | 17,446 | 74.0% (301/407) |

- **Species tree (`inputs/tree.nwk`)**:
  `(Gallus_gallus,(Ornithorhynchus_anatinus,(Homo_sapiens,((Monodelphis_domestica,Gracilinanus_agilis)Ameridelphia,(Dromiciops_gliroides,((Sarcophilus_harrisii,Sminthopsis_crassicaudata)Dasyuridae,(Notamacropus_eugenii,Trichosurus_vulpecula)Diprotodontia)Eometatheria)Australidelphia)Marsupialia)Theria)Mammalia)Amniota;`
  Note: Additional file 2 labels brushtail possum (*T. vulpecula*) as `2n=18` in text, but the ideogram actually draws 9 autosomes + X (`2n=20`), matching modern cytogenetics and VGP `mTriVul1.pri` (`1–9,X`).

### 2.2 Cross-Era Concordance Audit: 2013 BAC-FISH vs. Modern VGP Wallaby Assembly

Cross-checking the **411 records (407 unique symbols)** parsed from Additional file 1 against modern RefSeq assemblies (`inputs/fish_crosswalk_audit.json`):
- **Tammar wallaby (`Notamacropus_eugenii`)**: **344 / 349 = 98.57%** of matched RefSeq symbols map to the exact chromosome reported by 2013 wet-lab FISH.
- **Gray short-tailed opossum (`Monodelphis_domestica`)**: **329 / 333 = 98.80%** of matched `monDom5` mappings agree with `mMonDom1.pri`.
- **Attribution of all 5 wallaby FISH vs. VGP discrepancies**:
  1. `HNRNPM` (S1 `3q3.3` vs. VGP `Chr 4`): S1 itself places its opossum ortholog on `Mdo 3_460` (`C6`, corresponding to wallaby `Chr 4`), indicating 2009 FISH cross-hybridization corrected by VGP;
  2. `DMRT1` (S1 `3p2.3` vs. VGP `Chr 1`): The paper notes *"the multiple rearrangements of segments C2 and C3 between wallaby and opossum make it difficult to conclusively place genes RPS6, QPRT and DMRT1 into either segment"*; VGP places it on `Chr 1` (`C1` boundary);
  3. `SYAP1` (S1 `Chr X` under legacy alias `LMO6` vs. VGP `Chr 5`): Orthologous to human Xp22 (eutherian X-added region, XAR), which is autosomal (`C12`, wallaby `Chr 5`, Fig. 7) in marsupials;
  4. `GAS2` (S1 `3q` vs. VGP `Chr 6`): Orthologous to human `11p14` (`C18`, wallaby `Chr 6p`), reflecting paralog/BAC (`AC145041`) misassignment;
  5. `ANXA11` (S1 `2q5` vs. VGP `Chr 1`): Human `10q22` ortholog on opossum `Chr 1` (`C8`), reflecting a row-entry mismatch with `ENM1145` in Fig. 2.

## 3. Independent Multi-Dimensional Evaluation Framework

Because the paper provides no single genome-wide marker-order file, `scripts/evaluate_structure.py` integrates both published empirical layers into four transparent evaluation dimensions:

1. **Wet-lab FISH gene layer (407 unique symbols covering `C1–C10, C13–C19`)**: Measures cohesion and ARI of `Marsupialia` CARs against `C1–C19` and `M1–M6, MX`, four-clade ortholog co-localization across Ameridelphia x Microbiotheria x Dasyuridae x Diprotodontia, and stage-by-stage FISH gene retention.
2. **Whole-genome chromosome-painting layer (all 19 segments `C1–C19`, including wallaby Chr 5 `C11/C12` mapped in 2008)**: From Fig. 6 & S2, `M. domestica` chromosomes partition `2n=14` ancestral chromosomes cleanly (`M1 = Mdo3 U Mdo6`, `M2 = Mdo1`, `M3 = Mdo4 U Mdo7`, `M4 = Mdo2`, `M5 = Mdo8`, `M6 = Mdo5`, `MX = MdoX`), and `(Mdo_chr, Meu_chr)` pairs partition `C1–C19`, quantifying extant 7-marsupial block purity, ancestral `M1–MX` CAR purity/cohesion/ARI/V-measure, and recovery of the **12 published ancestral segment adjacencies** (`M1`: `C1~C2~C3~C4~C5~C6`; `M2`: `C8~C7~C9`; `M3`: `C10~C12~C11`; `M4`: `C13~C14`; `M5`: `C15~C16`; `M6`: `C17~C18`).
3. **Multi-branch parsimony-certified directed/undirected block adjacencies and graph invariants**: Directly extracts degree-conflict-free directed block adjacencies supported by `>=2` independent branches around each internal node to verify recall, precision, and `car_edge_mismatch`.
4. **Evolutionary trajectory and rearrangement audit**: Audits `events_by_branch` calls against documented rearrangements in opossum (`2n=18`), wallaby (`2n=16`), brushtail possum (`2n=20`), and conserved `2n=14` lineages.

## 4. Full-Matrix Results (`c08fea3` 15-Configuration Checkpoint and Historical 7-Ref Window)

### 4.1 Cross-Configuration `Marsupialia` and `Theria` Overview (`c08fea3` 9-Mammal Reference Checkpoint)

> **Checkpoint note**: This table records the `c08fea3` 9-mammal-reference run (`95` macroblocks). In the subsequent refreshed tracked `results/eval_*.json` and `results/scored/scoreboard.tsv`, default `k8_orthquota CLSB+span+rec` improved further to `Marsupialia CAR = 10`, `Australidelphia CAR = 7`, `Theria CAR = 30`, whole-genome `M1–MX ARI = 0.8573` (`316`-marker RBH `ARI = 0.8320`, `Australidelphia = 1.0000`), and `RI_100 = 93.35` (`93.54` in `cross_benchmark_report.json`).

| Config (`multigenome` x route) | Macroblocks | `Marsupialia` CARs (`major+frag`, paper 7) | `Theria` CARs | `Australidelphia` / `Dasyuridae` | 7-Species Block Purity | CAR vs. `M1–MX` Purity | `M1–MX` ARI | FISH Segment Cohesion | Graph Mismatch |
|---|---:|---|---:|---|---:|---:|---:|---:|---:|
| **`k8_orthquota` `CLSB+span` (protocol default)** | 95 | **17 (`10+7`)** | **43** | `12 / 11` | **99.40%** | **100.00%** | **0.7349** | 91.61% | **0** |
| **`k8_orthquota` `CLSB+span+rec`** | 95 | 19 (`11+8`) | 43 | `12 / 11` | 99.40% | **100.00%** | 0.7155 | 91.61% | **0** |
| `k8_orthquota` `CLSB` (no-span) | 95 | 20 (`11+9`) | 48 | `13 / 11` | 99.40% | **100.00%** | 0.6819 | 90.65% | 0 |
| `k8_orthquota` `no-CLSB` | 188 | 24 (`16+8`) | 64 | `17 / 14` | **99.93%** | **100.00%** | 0.5178 | 91.29% | 0 |
| `k8_orthquota` `CLSB+span (m=200)` | 84 | **17 (`10+7`)** | 39 | `13 / 12` | 99.41% | **100.00%** | 0.7247 | 92.13% | 0 |
| `k8_orthquota` `legacy_msu` | 139 | 20 (`14+6`) | 45 | `21 / 25` | 99.92% | **100.00%** | 0.7383 | 86.64% | 0 |
| `k8_density (d=0.5)` `CLSB+span` | 90 | 20 (`11+9`) | 45 | `13 / 11` | 99.12% | **100.00%** | 0.7032 | 92.31% | 0 |
| `k8_density (d=0.5)` `CLSB+span+rec` | 90 | 21 (`11+10`) | 44 | `13 / 11` | 99.12% | **100.00%** | 0.7002 | 92.31% | 0 |
| `k8_density (d=0.5)` `CLSB` (no-span) | 90 | 24 (`13+11`) | 48 | `16 / 11` | 99.12% | **100.00%** | 0.6146 | 87.08% | 0 |
| `k8_density (d=0.5)` `no-CLSB` | 183 | 30 (`17+13`) | 68 | `23 / 14` | **99.98%** | **100.00%** | 0.4895 | 87.71% | 0 |
| `k8_density (d=0.5)` `CLSB+span (m=200)` | 79 | **17 (`10+7`)** | 44 | `11 / 10` | 99.11% | **100.00%** | **0.7832** | **93.73%** | 0 |
| `k8_density (d=0.5)` `legacy_msu` | 129 | 22 (`15+7`) | 49 | `23 / 23` | **100.00%** | **100.00%** | 0.6212 | 82.48% | 0 |
| `k4_orthquota` `CLSB+span+rec` | 91 | 20 (`14+6`) | 46 | `13 / 11` | 99.14% | **100.00%** | 0.6721 | 92.31% | 0 |
| `k4_density` `CLSB+span+rec` | 83 | 22 (`15+7`) | 43 | `15 / 12` | 99.23% | **100.00%** | 0.6307 | 88.52% | 0 |
| `paper3` (3 marsupials + human/chicken ablation) | 69 | 24 (`13+11`) | 43 | `17 / -` | 99.75% | 99.81% | 0.5217 | 86.47% | 0 |

> **Complementarity with `refine_nodes`**: Enabling `refine_nodes=("Marsupialia", "Theria", "Dasyuridae")` on `k8_orthquota` automatically narrows reference scopes per subtree, outputting **`Marsupialia`: 19 blocks / 10 CARs (`amb=0, conf=0`)**, **`Theria`: 55 blocks / 32 CARs (8 therian refs)**, and **`Dasyuridae`: 7 blocks / 7 CARs (`amb=0, conf=0`, exact `n=7`)**. Sections 4.2 and 5 below preserve the earlier 7-marsupial-reference diagnostic window (`16` blocks) for fine-grained chromosome-by-chromosome `M1–MX` dissection.

### 4.2 Per-Node Performance in the Historical 7-Marsupial-Reference Diagnostic Window (`k8_oq` vs. `k8_dn` vs. `k4_dn`, `CLSB+span+rec`)

| Internal Node | Paper `n` | `k8_orthquota` CARs / `M_ARI` / 12 Adj. / Signed Rec. | `k8_density` CARs / `M_ARI` / 12 Adj. / Signed Rec. | `k4_density` CARs / `M_ARI` / 12 Adj. / Signed Rec. |
|---|---:|---|---|---|
| **Marsupialia** (crown root) | 7 | **8** (`4+4`) / **0.9524** / **11/12** / 3/3 (100%) | **8** (`4+4`) / **0.9524** / **11/12** / 4/4 (100%) | **8** (`6+2`) / **0.9531** / **11/12** / **7/7 (100%)** |
| **Ameridelphia** | 7 | 9 (`3+6`) / 0.9502 / 10/12 / 6/8 (75.0%) | 9 (`3+6`) / 0.9500 / 10/12 / 6/8 (75.0%) | 9 (`5+4`) / 0.9508 / 10/12 / 7/9 (77.8%) |
| **Australidelphia** | 7 | **7** (`4+3`) / **1.0000** / **12/12** / **5/5 (100%)** | **7** (`4+3`) / **1.0000** / **12/12** / **6/6 (100%)** | **7** (`5+2`) / **1.0000** / **12/12** / **7/7 (100%)** |
| **Eometatheria** | 7 | **7** (`4+3`) / **1.0000** / **12/12** / 6/7 (85.7%) | **7** (`4+3`) / **1.0000** / **12/12** / 7/8 (87.5%) | 8 (`6+2`) / 0.9387 / 11/12 / 7/8 (87.5%) |
| **Dasyuridae** | 7 | 9 (`5+4`) / 0.8975 / 10/12 / 3/7 (42.9%) | **7** (`4+3`) / **1.0000** / **12/12** / 3/8 (37.5%) | **7** (`5+2`) / **1.0000** / **12/12** / 3/8 (37.5%) |
| **Diprotodontia** | 7 | 8 (`4+4`) / 0.9584 / 11/12 / 6/7 (85.7%) | 8 (`4+4`) / 0.9584 / 11/12 / 6/7 (85.7%) | 10 (`5+5`) / 0.8238 / 9/12 / 5/6 (83.3%) |
| **Theria** (pre-fix outgroup-collapsed) | 19 | 8 (`4+4`) / 0.9584\* / 11/12 / 0/2 (0.0%) | 8 (`4+4`) / 0.9584\* / 11/12 / 1/4 (25.0%) | 11 (`5+6`) / 0.8286\* / 8/12 / 1/4 (25.0%) |

> \*Note: `M_ARI` at `Theria` is computed relative to marsupial `M1–MX`; the high pre-fix value confirmed that pre-fix `Theria` inherited marsupial CARs rather than resolving `n=19` therian chromosomes (root cause fixed in Section 6.1).

## 5. Deep Biological and Structural Diagnostics (7-Marsupial-Reference Window)

### 5.1 Verification of All 7 Ancestral Marsupial Chromosomes (`M1–M6, MX`) and 12 Segment Adjacencies

Mapping the 16 macroblocks (`k8_orthquota CLSB+span+rec`, 7-ref window) onto `Marsupialia` and `Australidelphia`:

| Ancestral Chr | Deakin 2013 Segments | `Marsupialia` CAR (Genes / Block Order) | `Marsupialia` Cohesion | `Australidelphia` Cohesion | Ancestral Segment Adjacency Status |
|---|---|---|---:|---:|---|
| **M1** | `C1–C2–C3–C4–C5–C6` | `C02` (3,381g; `B03–B12–B07`) | **100.0%** (1 CAR) | **100.0%** (1 CAR) | 5/5 same-CAR and directly adjacent/intra-block (incl. diagnostic `C3~C4`) |
| **M2** | `C8–C7–C9` | `C01` (3,795g; `B08–B05–B15–B11–B09`) | **100.0%** (1 CAR) | **100.0%** (1 CAR) | 2/2 same-CAR (`C8~C7` directly adjacent; `C7~C9` separated by 2 blocks) |
| **M3** | `C10–C12–C11` | `C04` (`B10–B16`, 805g) + `C06` (`B02`, 2,443g) | **75.2%** (2 CARs) | **100.0%** (1 CAR: `B02–B16–B10`) | `C10~C12` intra-block; `C12~C11` open at `Marsupialia`, closed at `Australidelphia` |
| **M4** | `C13–C14` | `C05` (3,253g; `B01`) | **100.0%** (1 CAR) | **100.0%** (1 CAR) | `C13~C14` intact intra-block |
| **M5** | `C15–C16` | `C07` (1,599g; `B04`) | **100.0%** (1 CAR) | **100.0%** (1 CAR) | `C15~C16` intact intra-block |
| **M6** | `C17–C18` | `C03` (1,439g; `B06–B14`) | **100.0%** (1 CAR) | **100.0%** (1 CAR) | `C17~C18` directly adjacent (bridging wallaby `Chr6p/7p` fission) |
| **MX** | `C19` | `C08` (409g; `B13`) | **100.0%** (1 CAR) | **100.0%** (1 CAR) | X chromosome 100% pure and intact |

**Why does the sole open break at `Marsupialia` fall precisely at `C12` on `M3`?**
Auditing `ancestral_k8_orthquota/adjacency_conflicts.tsv` shows that macroblocks `B10` (`C10`), `B16` (`C12`, 135 genes), and `B02` (`C11`, 2,443 genes) generate three conflicting extremity joins (`B10:h~B16:h`, `B10:h~B16:t`, and `B02:h~B16:h`) on *Gracilinanus agilis* Chr 3 due to a micro-inversion/foldback within `C12`, triggering `extremity_degree_conflict` at `Ameridelphia`. Under Hard Rule 7, PANCAKE refuses to force-close `B16~B02` at the root—matching **Deakin et al. (2013) Fig. 7**, which specifically identifies `C12` (harboring opossum and wallaby centromeres) as the most active inversion and breakpoint-reuse hotspot across marsupials (opossum `Chr4/7` fission and wallaby `Chr5/6` fission + double inversion).

### 5.2 Per-Species Block Purity and "Apparent Chimerism" Audit (CLSB vs. no-CLSB, 7-Ref Window)

| Species | `2n` (`n`) | `k8_orthquota` (`CLSB+span+rec`) Purity / Genes / Pure Blocks | `k8_density` (`CLSB+span+rec`) Purity / Genes | `k8_orthquota` (`no-CLSB`) Purity |
|---|---:|---|---|---:|
| *Monodelphis domestica* (`Mdo`) | 18 (9) | **100.00%** (17,124g; 16/16 pure) | **100.00%** (17,228g) | 100.00% |
| *Gracilinanus agilis* (`Gag`) | 14 (7) | **99.91%** (15,914g; 15/16 pure) | **99.91%** (16,011g) | 99.91% |
| *Dromiciops gliroides* (`Dgl`) | 14 (7) | **100.00%** (17,267g; 16/16 pure) | **100.00%** (17,370g) | 100.00% |
| *Sarcophilus harrisii* (`Sha`) | 14 (7) | **100.00%** (17,088g; 16/16 pure) | **100.00%** (17,158g) | 100.00% |
| *Sminthopsis crassicaudata* (`Scr`) | 14 (7) | **99.48%** (16,795g; 14/16 pure) | **99.46%** (16,792g) | 99.99% |
| *Notamacropus eugenii* (`Meu`) | 16 (8) | **95.62%** (17,300g; 14/16 pure) | **95.71%** (17,403g) | **99.98%** |
| *Trichosurus vulpecula* (`Tvu`) | 20 (10) | **90.73%** (17,150g; 15/16 pure) | **90.79%** (17,209g) | **99.99%** |
| **7-species weighted total** | — | **97.94%** (118,638g) | **97.96%** (119,171g) | **99.95%** |

Disabling CLSB (`no-CLSB`) raises 7-species weighted purity immediately to **99.95% (`orthquota`) / 99.98% (`density`)**, confirming near-zero chimerism in the underlying `backbone`. All 3 blocks with reduced single-species purity under CLSB correspond exactly to private single-leaf fissions:
1. `B01` (`M4 = C13+C14`): **100.00%** single-chromosome in 6 marsupials, split solely in brushtail possum `Tvu` (`Chr7` 51.4% + `Chr3/4`)—the **`T. vulpecula` private `C13/C14` fission**;
2. `B06` (`M6 = C18+C17` boundary): **100.00%** pure in 6 marsupials, split solely in wallaby `Meu` (`Chr6p` 58.9% + `Chr7p`)—the **wallaby private `C17/C18` fission**;
3. `B07` (`M1 = C1+C2` boundary): **100.00%** pure in 6 marsupials, split solely in wallaby `Meu` (`Chr1p` 70.7% + `Chr3p`)—the **wallaby private `C1/C2` translocation/fission**.

### 5.3 Evolutionary Trajectories and Leaf Karyotype Recovery

- **Leaf chromosome counts**: All 7 extant marsupial leaves recover exact haploid chromosome counts across every configuration (`Mdo=9, Gag=7, Dgl=7, Sha=7, Scr=7, Meu=8, Tvu=10`).
- **Branch evolutionary events**:
  - `Ameridelphia -> M. domestica`: Calls the opossum-specific fission (`M1 -> Mdo3+Mdo6`), while `Ameridelphia -> G. agilis` and `Australidelphia -> D. gliroides` show **0 events (complete conservation)**;
  - `Diprotodontia -> N. eugenii`: Calls **6 fissions + 6 fusions (12 events)**, capturing the extensive restructuring of tammar wallaby from `2n=14` to `2n=16` (`Chr1=C1+C8/C9`, `Chr3=C2/C3+C15/C16`, `Chr6=C18+C10`, `Chr7=C17+C7`);
  - `Diprotodontia -> T. vulpecula`: Calls **2 fissions + 1 fusion** (capturing karyotype expansion to `2n=20`).
- **Taxon-sampling ablation (`paper3`: 3 core marsupials `Mdo + Sha + Meu` + human/chicken)**: Because 2 of the 3 marsupials are derived (`Mdo 2n=18`, `Meu 2n=16`) and only 1 retains `2n=14` (`Sha`), root ties increase and `Marsupialia` fragments to `14 CARs` (`M_ARI = 0.7621`, `7/12` adjacencies; `20 CARs` / `RI_100 = 85.31` on the 9-ref global panel), while CAR purity remains **100.00%** (zero false merges), demonstrating the value of sampling multiple conserved `2n=14` lineages.

## 6. Closure Verification of the 5 Pipeline Limitations (`c08fea3`)

1. **[Closed — P0 #2 `7d6636d` + Issue E `af7d0ce`] Non-scaffold false-positive fix and node-scoped refinement (`refine_nodes`)**: `Homo_sapiens` (22) and `Ornithorhynchus_anatinus` (26) are no longer mislabeled as scaffolds; global 10-genome runs include all 9 mammals (`Theria` resolved to `43` CARs at `c08fea3` and `30` CARs in current refresh, or `55 blocks / 32 CARs` under `refine_nodes=("Theria",)`), while `refine_nodes=("Marsupialia",)` narrows to the 7 marsupial references (`19 blocks / 10 CARs, amb=0, conf=0`).
2. **[Closed — Issue D `1ba9abd`] Intra-CLSB single-leaf private fission audit (`intra_clsb_fission`)**: `events.py` detects CLSB-bridged private fissions automatically—`Notamacropus_eugenii` **2 `intra_clsb_fission`** events (plus `Homo_sapiens` 5, `Ornithorhynchus` 10, `Gallus` 3 in 9-ref mode), and both `Notamacropus_eugenii` (**2**) and `Trichosurus_vulpecula` (**1, `C13/C14`**) in 7-marsupial scope.
3. **[Closed — Issue D `1ba9abd` + Issue E `af7d0ce`] `Dasyuridae` inversion-conflict damping and exact `n=7`**: Global default yields `amb=0` at `Dasyuridae`, and `refine_nodes=("Dasyuridae",)` converges exactly to **`7 blocks / 7 CARs (amb=0, conf=0)`**, eliminating spurious fission–re-fusion oscillations.
4. **[Closed — P0 #2 `7d6636d`] `report evolution --root-node Marsupialia` color-frame sync**: Outputs `"color_frame": "Marsupialia ancestor (n=19)"` at `c08fea3` and `"Marsupialia ancestor (n=10)"` (`density`: `n=11`) in the current refreshed HTML reports.
5. **[Improved — P0 #1 `cef6e99`] Relative-coverage microchromosome rescue**: `is_small_chr_block` automatically preserves small chromosomes covering `>=50%` of the chromosome across `>=2` reference species without lowering global thresholds.

## 7. Diagnostic Figures and Native HTML Reports

### 7.1 Four-Panel Structural Evaluation Summary

![Deakin 2013 marsupial independent reproduction four-panel summary](figures/marsupial_deakin2013_summary.png)

### 7.2 Native Karyotype-Evolution Tree (`k8_orthquota`, Root Node `Marsupialia`)

![PANCAKE marsupial karyotype-evolution tree](figures/karyotype_tree_k8_orthquota.png)

### 7.3 Native `pancake report` HTML Triplets

- **Protocol default (`k8_orthquota`; `494` families / `4,558` instances / plain fraction `96.49%` per tracked QC summary)**:
  - [`html/marsupial_deakin2013_orthquota_qc.html`](html/marsupial_deakin2013_orthquota_qc.html) (`pancake report atlas`)
  - [`html/marsupial_deakin2013_orthquota_evolution.html`](html/marsupial_deakin2013_orthquota_evolution.html) (`pancake report evolution`)
  - [`html/marsupial_deakin2013_orthquota_filmstrip.html`](html/marsupial_deakin2013_orthquota_filmstrip.html) (`pancake report filmstrip`)
- **Density-filter control (`k8_density d=0.5`; `440` families / `3,951` instances / plain fraction `96.05%` per tracked QC summary)**:
  - [`html/marsupial_deakin2013_density_qc.html`](html/marsupial_deakin2013_density_qc.html)
  - [`html/marsupial_deakin2013_density_evolution.html`](html/marsupial_deakin2013_density_evolution.html)
  - [`html/marsupial_deakin2013_density_filmstrip.html`](html/marsupial_deakin2013_density_filmstrip.html)

## 8. Reproduction Commands and Storage Layout

```bash
cd benchmarks/marsupial_deakin2013
bash run.sh full   # End-to-end download, prep, 55 BLAST+coll pairs, 5 multigenome runs, 15 evals, 6 HTML reports, and figures
bash run.sh check  # Verify all artifacts, purity gates, and 0 graph-invariant mismatches
```

All raw RefSeq genomes, shared BLAST/coll caches, and `multigenome` directories live under `$PANCAKE_DATA_ROOT/{shared_vertebrates,marsupial_deakin2013}/` (defaulting to `data/_cache/pancake_benchmarks/`), while `benchmarks/marsupial_deakin2013/` tracks only lightweight configuration files, scripts, evaluation results, figures, and native HTML reports.
