# Eutherian Ancestral Karyotype Independent Reproduction Benchmark (Kim et al. 2017)

> **Evaluation protocol and dual-channel isolation statement**:
> 1. **Zero information leakage**: PANCAKE consumes only RefSeq protein sequences and BED gene orders from 21 extant vertebrate genomes, the published species tree (`inputs/tree.nwk`), and an empty ploidy table (`inputs/ploidy.tsv`), and **never reads** Kim et al. (2017) whole-genome chain/net alignments, DESCHRAMBLER `Ancestor.APCF` outputs, or Zoo-FISH/BAC-FISH priors.
> 2. **Mandatory dual-channel evaluation**: This benchmark strictly separates **(a) raw reconstructed ancestral chromosome fragments (Raw RACFs / PANCAKE CARs)** from **(b) manually curated complete ancestral chromosomes integrating FISH priors (`EUT1–20+X`; `2n=44` in Kim 2017 vs. classical FISH `2n=46`)**, never equating open fragment counts with biological haploid chromosome counts (Hard Rule 7).

## 0. `c08fea3` Before-vs-After Upgrade Summary and Post-`c08fea3` Unified Baseline

Re-running both 21-genome `multigenome` runs (`127.7 s / 3.07 GiB` and `118.0 s / 2.95 GiB`, reusing 231 cached `.coll` pairs), 12 full-node evaluations, 6 native HTML reports, and figures on the **`c08fea3`** engine verified improvements from **P0 #1 (large-panel Stage-B scaling)**, **Issue A (extremity-occupancy conflict guard)**, **Issue D (1-break terminal-block inversion detection)**, **P0 #2 (CLI color-frame synchronization)**, and **Issue G (`legacy_msu` large-panel warning)**:

| Dimension / Metric (`k8_orthquota` / `k8_density` `CLSB+span+rec`) | Pre-fix | Post-fix (`c08fea3` checkpoint) | Key Upgrade |
|---|---:|---:|---|
| **`EUT` human gene placement retention** | `63.9%` / `66.1%` | **`69.7%` (+5.8 pp)** / **`70.2%` (+4.1 pp)** | **P0 #1** `large_panel_ref_scale` removes `N_refs>12` block-drop cliff |
| **`EUT / BOR / CAT / GAP` signed SF adjacency recall (`k8_oq`)** | `81.8% / 81.8% / 66.7% / 46.3%` | **`83.0% / 85.4% / 72.5% / 55.6%`** (`k8_dn` `EUT`: **`86.0%`**) | **P0 #1 + Issue A** large-panel scaling + occupancy conflict guard |
| **`EUT .. HUC` orientation concordance** | `92.9% .. 96.0%` (`k8_dn`: `93.1% .. 97.1%`) | **`96.6% .. 100.0%`** (`k8_dn`: **`97.5% .. 100.0%`**) | **Issue A + B** satellite micro-inversion separation and conflict guard |
| **`CAT / GAP / HUC` CAR counts (curated `24/24/24`)** | `27 / 27 / 32` (`k8_dn`: `28 / 26 / 30`) | **`26 / 23 / 24`** (`k8_dn`: **`27 / 25 / 24 [24+0]`**) | `HUC` converges exactly to `n=24` (`ori=100.0%`) |
| **`BOR / EUA` Raw-RACF ARI** | `0.8993 / 0.8876` (`k8_dn`: `0.8901 / 0.8710`) | **`0.9045 / 0.8872`** (`k8_dn`: **`0.9123 / 0.8935`**) | Zero graph mismatches (`car_edge_mismatch == 0, amb == 0`) |
| **1-break terminal-block inversions (`EUT19` / `HSA3` / `HSA4`)** | Misclassified as `1 fission + 1 fusion` | **`EUT->BOR`: `inversion_terminal` (`EUT19`), `CAT->GAP`: `inversion_terminal` (`HSA3`), `HUC->HSA`: `7 INV · 1 EEJ` (0 false fissions)** | **Issue D** `inversion_terminal` + `inversion_satellite` |
| **`report evolution --root-node EUT` color-frame sync** | Fell back to `M. domestica (n=9)` | **`EUT ancestor (n=41)` / `EUT ancestor (n=38)`** (refreshed HTML: **`n=28` / `n=26`**) | **P0 #2** CLI color-frame auto-sync |
| **`legacy_msu` large-panel warning (`N=21 >= 15`)** | Silently emitted `39.4%` retention | Triggers `UserWarning: legacy_msu_large_n_warning` | **Issue G** structural audit guardrail |

> **Reconciliation with refreshed tracked artifacts and frozen unified baseline**: Sections 4–5 below preserve the **pre-fix historical diagnostic tables** that originally motivated these upgrades. Subsequent post-`c08fea3` refreshes updated the tracked `results/eval_*.json`, `results/scored/scoreboard.tsv`, and `html/*_evolution.html`: under `k8_orthquota CLSB+span+rec`, `EUT CAR = 28`, `HUC CAR = 24`, `raw ARI = 0.8820`, `curated ARI = 0.9212`, `signed SF recall = 84.4%`, `orientation concordance = 95.9%`, `FISH = 12/14`, and `color_frame = "EUT ancestor (n=28)"`; under `k8_density CLSB+span+rec`, `EUT CAR = 26`, `HUC CAR = 24`, `raw ARI = 0.8900`, `curated ARI = 0.9309`, `signed SF recall = 88.6%`, `orientation concordance = 97.6%`, `FISH = 12/14`, and `color_frame = "EUT ancestor (n=26)"`. For the authoritative frozen cross-benchmark baseline, see [`../results/cross_benchmark_report.json`](../results/cross_benchmark_report.json) (PANCAKE frozen default: `RI_100 = 88.83` [`88.84` with `outgroup_recovery`], `D2 = 23.24`, `D3 = 19.95`, `D4 = 17.05`, `D5 = 9.93`, `EUT n_car = 28`, `EUT raw ARI = 0.8816`, `signed_f1 = 0.8136`; AGORA `vertebrates`: `RI_100 = 88.36`, singleton-debiased `89.63`).

## 1. Research Question and Published Reference

- **Target paper**: Jaebum Kim, Marta Farré, Loretta Auvil, Boris Capitanu, Denis M. Larkin, Jian Ma, Harris A. Lewin (2017), *Reconstruction and evolutionary history of eutherian chromosomes*, *PNAS* 114(27):E5379–E5388, DOI: [10.1073/pnas.1702012114](https://doi.org/10.1073/pnas.1702012114) (`PMCID: PMC5502614`).
- **Published method and public reference archives**: Using human `hg19` as the sole reference genome and UCSC whole-genome chain/net alignments across 19 eutherians (10 orders) plus 2 outgroups (opossum, chicken), Kim et al. constructed 300-kbp syntenic fragments (SFs) and applied **DESCHRAMBLER** to reconstruct **7 primate-lineage ancestral nodes** (`EUT` Eutheria -> `BOR` Boreoeutheria -> `EUA` Euarchontoglires -> `SIM` Simiiformes -> `CAT` Catarrhini -> `GAP` Hominidae/Great Apes -> `HUC` Human–Chimpanzee ancestor), producing raw RACFs (Table 1: `32 / 34 / 33 / 33 / 33 / 30 / 35`) and directed SF orders/orientations (`Ancestor.APCF` / `Ancestor.ADJS`), followed by manual curation with Zoo-FISH/BAC-FISH priors into complete ancestral karyotypes (`EUT`: 21 non-Y chromosomes `EUT1–20+X`, denoted `2n=44` including Y, vs. classical FISH `2n=46`). All seven 300-kbp archives (`EUT..HUC.tar.gz`) were downloaded from `http://bioinfo.konkuk.ac.kr/DESCHRAMBLER/` and parsed into `inputs/deschrambler/` as a transparent independent reference.
- **PANCAKE independent route**: Reference-free all-pairs DIAMOND blastp (`-e 1e-5 -k 10 --sensitive`) + `pancake coll --impl power3 --repeat-number 10` (21 genomes = **231 pairs**, sharing caches with `mammal_damas2022`, `marsupial_deakin2013`, and `avian_damas2018` in `shared_vertebrates/`) -> frozen `backbone` multigenome model (`k8_orthquota` and `k8_density_d0p5`) -> Phase S2/S3 `contiguous` directed macroblocks + tree-aware CLSB + `-fd` outgroup `spanning` arbitration + `outgroup_recovery` (benchmarked against `no-span`, `no-CLSB`, `m=200`, and `legacy_msu` across 12 configurations).

## 2. 21-Genome Panel, Assembly Evolution, and GRCh38->hg19 Crosswalk

All 21 species match Kim 2017 one-to-one using current **NCBI RefSeq** annotations and primary chromosome/scaffold BED files (nuclear chromosomes mapped via `assembly_report.txt` as literal text labels per Hard Rule 8; scaffold assemblies retain scaffolds with `>=5` coding genes; loci are deduplicated by longest representative protein, same-strand overlap, and global `protein_id` to remove X/Y pseudoautosomal duplicates, yielding zero duplicates and zero missing proteins across all 21 genomes):

| Label | Species (Kim 2017 UCSC Build) | Clade / Order | RefSeq Assembly & Version | Assembly Level (2017 -> Current) | Sequences | Deduplicated Genes |
|---|---|---|---|---|---:|---:|
| `HSA` | *Homo sapiens* (`hg19`) | Primates | `GCF_000001405.40` (`GRCh38.p14`) | Chr -> Chr | 24 | 19,497 |
| `PTR` | *Pan troglodytes* (`panTro4`) | Primates | `GCF_028858775.2` (`mPanTro3-v2.1`) | Chr -> Chr | 25 | 21,782 |
| `PAB` | *Pongo abelii* (`ponAbe2`) | Primates | `GCF_028885655.2` (`mPonAbe1-v2.1`) | Chr -> Chr | 25 | 21,918 |
| `MMU` | *Macaca mulatta* (`rheMac3`) | Primates | `GCF_049350105.2` (`T2T-MMU8v2.0`) | Chr -> **Complete T2T** | 22 | 21,282 |
| `CJA` | *Callithrix jacchus* (`calJac3`) | Primates | `GCF_049354715.1` (`calJac240_pri`) | Chr -> Chr | 24 | 21,534 |
| `MMU_M` | *Mus musculus* (`mm10`) | Rodentia | `GCF_000001635.27` (`GRCm39`) | Chr -> Chr | 21 | 21,664 |
| `RNO` | *Rattus norvegicus* (`rn5`) | Rodentia | `GCF_036323735.1` (`GRCr8`) | Chr -> Chr | 22 | 22,555 |
| `CPO` | *Cavia porcellus* (`cavPor3`) | Rodentia | `GCF_034190915.1` (`mCavPor4.1`) | Scaff -> Scaff (N50 75.7M) | 48 | 21,333 |
| `OPR` | *Ochotona princeps* (`ochPri3`) | Lagomorpha | `GCF_030435755.1` (`mOchPri1.hap1`) | Scaff -> **Chr** | 35 | 19,724 |
| `BTA` | *Bos taurus* (`bosTau7`) | Cetartiodactyla | `GCF_002263795.3` (`ARS-UCD2.0`) | Chr -> Chr | 31 | 20,890 |
| `CHI` | *Capra hircus* (`capHir1`) | Cetartiodactyla | `GCF_001704415.2` (`ARS1.2`) | Chr -> Chr | 29 | 18,820 |
| `SSC` | *Sus scrofa* (`susScr3`) | Cetartiodactyla | `GCF_054392235.1` (`Sscrofa_HxYL_v2.0`) | Chr -> Chr | 20 | 20,931 |
| `ECA` | *Equus caballus* (`equCab2`) | Perissodactyla | `GCF_041296265.1` (`TB-T2T`) | Chr -> **T2T Chr** | 32 | 21,043 |
| `CSI` | *Ceratotherium simum* (`cerSim1`) | Perissodactyla | `GCF_057802395.1` (`ASM5780239v1`) | Scaff -> **Chr** | 42 | 20,402 |
| `CFA` | *Canis lupus familiaris* (`canFam3`) | Carnivora | `GCF_011100685.1` (`UU_Cfam_GSD_1.0`) | Chr -> Chr | 39 | 20,205 |
| `SAR` | *Sorex araneus* (`sorAra2`) | Eulipotyphla | `GCF_027595985.1` (`mSorAra2.pri`) | Scaff -> **Chr** | 12 | 20,369 |
| `LAF` | *Loxodonta africana* (`loxAfr3`) | Proboscidea | `GCF_030014295.1` (`mLoxAfr1.hap2`) | Scaff -> **Chr** | 29 | 21,685 |
| `TMA` | *Trichechus manatus* (`triMan1`) | Sirenia | `GCF_000243295.1` (`TriManLat1.0`) | Scaff -> Scaff (N50 14.4M) | 311 | 18,562 |
| `ETE` | *Echinops telfairi* (`echTel2`) | Afrosoricida | `GCF_000313985.2` (`ASM31398v2`) | Scaff -> Scaff (N50 54.4M) | 132 | 19,475 |
| `MDO` | *Monodelphis domestica* (`monDom5`) | Outgroup (Marsupialia) | `GCF_027887165.2` (`mMonDom1.pri`) | Chr -> Chr | 10 | 20,894 |
| `GGA` | *Gallus gallus* (`galGal4`) | Outgroup (Aves) | `GCF_016699485.2` (`GRCg7b`) | Chr -> Chr | 41 | 17,446 |

- **GRCh38 -> hg19 (`GRCh37.p13`) evaluation crosswalk**: Applied strictly inside `scripts/evaluate_structure.py` by matching chromosome + gene symbol from `Homo_sapiens.bed` (`19,497` genes) to RefSeq `GCF_000001405.25_GRCh37.p13` (`19,361` nuclear coding genes), achieving a **96.81% hit rate (`18,875 / 19,497`)**. Gene counts falling inside Kim 2017's 300-kbp DESCHRAMBLER SFs closely match published human genome coverage: `EUT` `15,429` genes (`2,055/2,404` SFs, 81.7% vs. published 81%), `BOR` `16,055` (85.1% vs. 84%), `EUA` `17,403` (92.2% vs. 88%), `SIM` `18,279` (96.8% vs. 91%), `CAT` `18,406`, `GAP` `18,509`, and `HUC` `18,681`.
- **Species tree**: Strictly follows Kim 2017 Fig. 1 as bifurcating Newick `inputs/tree.nwk`:
  `(Gallus_gallus,(Monodelphis_domestica,(((Loxodonta_africana,Trichechus_manatus)Paenungulata,Echinops_telfairi)Afrotheria,((Sorex_araneus,(((Bos_taurus,Capra_hircus)Bovidae,Sus_scrofa)Cetartiodactyla,((Ceratotherium_simum,Equus_caballus)Perissodactyla,Canis_lupus_familiaris)Zooamata)Fereuungulata)Laurasiatheria,((Ochotona_princeps,(Cavia_porcellus,(Mus_musculus,Rattus_norvegicus)Muroidea)Rodentia)Glires,(Callithrix_jacchus,(Macaca_mulatta,(Pongo_abelii,(Homo_sapiens,Pan_troglodytes)HUC)GAP)CAT)SIM)EUA)BOR)EUT)Theria)Amniota;`
  No crown-amniote WGD occurred, so `ploidy.tsv` contains no events.

## 3. 21-Genome Scaling Profile (Wall-Clock Time and Peak Memory)

| Stage | Workload | Concurrency | Wall Time | Peak RSS | Shared Cache Benefit |
|---|---|---|---:|---:|---|
| DIAMOND `makedb` + `blastp` | 21 genomes = 231 pairs (~20k proteins/species) | 3 workers x 4 threads = 12t | **50m 16s** (`3,016.3 s`) | ~2.5 GiB | Reused 6 pairs from `marsupial/avian`; pre-populated **136 pairs** for `mammal_damas2022` |
| `pancake coll` (`power3`) | 231 pairs (**44,094** collinearity blocks) | 4 workers x 3 threads = 12t | **2m 45s** (`164.9 s`) | ~1.5 GiB | 136 `.coll`/`.blockinfo` pairs shared directly |
| `multigenome` (`k8_orthquota`) | 21 genomes / 44,094 blocks -> 862 families / 14,774 instances | Single process | **2m 05s** (`124.8 s`, load `9.8 s`) | **3,101.9 MB** (3.03 GiB) | `plain_fraction = 97.75%`, 263 macroblocks (pre-fix) |
| `multigenome` (`k8_density_d0p5`) | 21 genomes / 44,094 blocks -> 860 families / 14,572 instances | Single process | **1m 54s** (`114.2 s`, load `9.8 s`) | **2,941.9 MB** (2.87 GiB) | `plain_fraction = 98.17%`, 249 macroblocks (pre-fix) |
| 12-config evaluation (`evaluate_structure.py`) | 12 configs x 7 ancestors + 19-species purity + FISH + breakpoints | Single process | **49 s** (~4 s/config) | <1.2 GiB | Zero OOM |
| 6 native HTML reports + 2 tree figures | `atlas` + `evolution` + `filmstrip` x 2 | Single process | **1m 29s** | <1.5 GiB | Completed with zero errors |

**Scaling takeaway**: PANCAKE's Cython `coll` and Python `multigenome` backbone engines scale cleanly to **21 vertebrate genomes (44,094 collinearity blocks)** (~2 min wall time, ~3.0 GiB peak RSS); over 90% of end-to-end runtime resides in upstream all-pairs $O(N^2)$ DIAMOND blastp (50 min vs. 6 min downstream).

## 4. Pre-Fix Historical Full-Matrix Results (12 Configurations)

> **Historical snapshot note**: Tables in Sections 4–5 record the **pre-fix diagnostic run** that preceded `c08fea3` and subsequent scoring refreshes. For post-fix (`c08fea3`) and current refreshed metrics (`EUT CAR = 28/26`, `HUC CAR = 24`, `raw ARI = 0.882/0.890`, `curated ARI = 0.921/0.931`, `FISH = 12/14`), see Section 0 above, [`README.md`](README.md), `results/eval_*.json`, and `results/scored/scoreboard.tsv`.

### 4.1 Cross-Configuration `EUT` Dual-Channel Overview (Raw RACFs vs. Curated Chromosomes)

> All 10 `contiguous` configurations achieved `car_edge_mismatch == 0` and `n_ambiguous == 0` across all 7 ancestral nodes.

| Config (`multigenome` x route) | Macroblocks | `EUT..HUC` CARs (Raw RACF: `32/34/33/33/33/30/35`; Curated: `21/23/23/23/24/24/24`) | (a) Raw-RACF Block Purity | (a) Raw-RACF ARI / Cohesion | (b) Curated Chr ARI / Cohesion | 16 Chr / 3 Scaff Purity | `EUT` Signed SF Adj. Recall | `EUT` Unsigned SF Adj. Recall | `EUT` Ori. / Order Conc. | Table 2 FISH | Branch Breakpt. Spearman | Human Gene Ret. (`EUT`) |
|---|---:|---|---:|---|---|---|---|---|---|---:|---:|---:|
| **`k8_orthquota` `CLSB+span+rec` (default)** | 263 | **`35/35/36/32/27/27/32`** | **99.92%** | **0.8629** / 85.95% | **0.8847** / 83.81% | **98.86%** / 84.72% | **27/33 (81.8%)** | **32/33 (97.0%)** | 92.9% / **100.0%** | **9/16** | **0.8349** | 63.9% |
| `k8_orthquota` `CLSB+span` | 263 | `36/35/36/33/28/28/33` | 99.92% | 0.8610 / 85.95% | 0.8828 / 83.81% | 98.86% / 84.72% | 25/33 (75.8%) | 31/33 (93.9%) | 93.9% / 100.0% | 9/16 | 0.7872 | 63.9% |
| `k8_orthquota` `CLSB` (no-span) | 263 | `42/39/39/35/29/29/33` | 99.92% | 0.7334 / 78.48% | 0.7622 / 76.34% | 98.86% / 84.72% | 25/33 (75.8%) | 30/33 (90.9%) | 91.3% / 99.3% | 9/16 | 0.8064 | 63.9% |
| `k8_orthquota` `no-CLSB` | 397 | `37/35/37/32/28/26/29` | 99.90% | 0.8319 / 82.12% | 0.8422 / 80.28% | **99.83%** / 89.17% | 22/28 (78.6%) | 27/28 (96.4%) | 84.2% / 96.0% | 7/16 | 0.7608 | 53.5% |
| `k8_orthquota` `CLSB+span (m=200)` | 232 | `35/33/35/31/27/28/30` | 99.83% | 0.8569 / 84.64% | 0.8743 / 83.52% | 99.19% / 85.52% | 20/30 (66.7%) | 27/30 (90.0%) | 88.5% / 99.5% | 9/16 | 0.7909 | 61.7% |
| `k8_orthquota` `legacy_msu` | 316 | `37/32/29/29/26/26/24` | 99.87% | 0.7550 / 77.75% | 0.7681 / 77.75% | 99.82% / 98.56% | n/a (unsigned) | 27/27 (100.0%) | 86.6% / 99.1% | 6/16 | n/a | **39.4%** |
| **`k8_density` `CLSB+span+rec`** | 249 | **`35/37/38/35/28/26/30`** | **99.83%** | 0.8460 / 83.33% | 0.8827 / 82.58% | 98.74% / 84.43% | **29/34 (85.3%)** | **33/34 (97.1%)** | 93.1% / **100.0%** | **9/16** | **0.8624** | **66.1%** |
| **`k8_density` `CLSB+span`** | 249 | `36/37/37/34/27/25/28` | 99.83% | **0.8695** / **86.13%** | **0.9048** / **85.38%** | 98.74% / 84.43% | 28/34 (82.4%) | 31/34 (91.2%) | **95.0%** / **100.0%** | 7/16 | 0.8273 | **66.1%** |
| `k8_density` `CLSB` (no-span) | 249 | `48/45/41/37/28/27/29` | 99.83% | 0.6750 / 73.60% | 0.7241 / 72.85% | 98.74% / 84.43% | 25/34 (73.5%) | 28/34 (82.4%) | 93.2% / 100.0% | 7/16 | 0.8292 | 66.1% |
| `k8_density` `no-CLSB` | 392 | `42/39/38/32/29/29/31` | 99.80% | 0.8066 / 80.79% | 0.8229 / 79.89% | 99.75% / 89.65% | 21/30 (70.0%) | 24/30 (80.0%) | 85.7% / 96.5% | 7/16 | 0.7973 | 54.8% |
| `k8_density` `CLSB+span (m=200)` | 225 | `37/37/36/29/24/25/27` | 99.56% | 0.8815 / 85.04% | 0.8926 / 84.09% | 99.09% / 84.58% | 24/30 (80.0%) | 27/30 (90.0%) | 94.7% / 100.0% | 5/16 | 0.7863 | 63.0% |
| `k8_density` `legacy_msu` | 306 | `38/35/36/31/27/25/24` | 99.87% | 0.7534 / 78.10% | 0.7577 / 77.44% | 99.82% / 98.57% | n/a (unsigned) | 25/26 (96.2%) | 88.6% / 99.1% | 7/16 | n/a | **40.2%** |

> **Key ablation findings**:
> 1. **Decisive impact of outgroup `-fd` spanning**: The two distant outgroups (opossum + chicken) supply **61 / 64** positive spanning-breakpoint pairs in `k8_orthquota` / `k8_density`. Disabling spanning (`no-span`) increases `EUT` fragments from `35 -> 42` (`orthquota`) and `35 -> 48` (`density`), dropping Raw-RACF ARI by `-0.130` (`0.8629 -> 0.7334`) and `-0.171` (`0.8460 -> 0.6750`), with curated ARI dropping `-0.123 / -0.159`.
> 2. **Uniform vertebrate gene density eliminates `density` block-loss bias**: Unlike legumes (*Medicago* 2.6x gene-density spread) or sunflowers (*H. anomalus* 73.8k TE-inflated gene models), all 21 amniote genomes have uniform coding gene counts (`17,446–22,555`), so `k8_density (d=0.5)` suffers no species-level coverage collapse and slightly exceeds `k8_orthquota` in `EUT` human gene retention (**66.1%** vs. **63.9%**) and signed adjacency recall (**85.3%** vs. **81.8%**).

### 4.2 Per-Node Dual-Channel Breakdown Across All 7 Kim 2017 Ancestors (`EUT..HUC`, Pre-Fix Snapshot)

Comparing `k8_orthquota` and `k8_density` (both with `CLSB + spanning + outgroup_recovery`):

| Ancestral Node | (a) Paper Raw RACFs | (b) Curated Chrs (non-Y / 2n) | `k8_oq` CARs (`major+frag`) | `k8_oq` Raw Purity / ARI / Cohesion | `k8_oq` Signed / Unsigned Adj. Recall | `k8_oq` Ori. / Order Conc. | `k8_dn` CARs (`major+frag`) | `k8_dn` Raw ARI | `k8_dn` Signed / Unsigned Adj. Recall | `k8_dn` Ori. / Order Conc. |
|---|---:|---:|---:|---|---|---|---|---:|---|---|---|
| **`EUT`** (Eutheria) | 32 | 21 (`2n=44`, FISH `46`) | 35 (`27+8`) | **99.92%** / 0.8629 / 86.0% | **27/33 (81.8%)** / **32/33 (97.0%)** | 92.9% / **100.0%** | 35 (`30+5`) | 0.8460 | **29/34 (85.3%)** / **33/34 (97.1%)** | 93.1% / **100.0%** |
| **`BOR`** (Boreoeutheria) | 34 | 23 (`2n=46`) | 35 (`27+8`) | **99.92%** / **0.8993** / 87.7% | **27/33 (81.8%)** / **32/33 (97.0%)** | 91.2% / **100.0%** | 37 (`29+8`) | **0.8901** | **29/34 (85.3%)** / **33/34 (97.1%)** | 92.3% / **100.0%** |
| **`EUA`** (Euarchontoglires) | 33 | 23 (`2n=46`) | 36 (`27+9`) | **99.92%** / 0.8876 / 87.0% | **33/39 (84.6%)** / **39/39 (100.0%)** | 92.2% / **100.0%** | 38 (`30+8`) | 0.8710 | **34/39 (87.2%)** / **38/39 (97.4%)** | 92.1% / **100.0%** |
| **`SIM`** (Simiiformes) | 33 | 23 (`2n=46`) | 32 (`25+7`) | 99.04% / 0.8521 / 93.6% | 39/51 (76.5%) / **47/51 (92.2%)** | 91.9% / 99.5% | 35 (`28+7`) | 0.8289 | **42/51 (82.4%)** / **48/51 (94.1%)** | **94.0%** / **100.0%** |
| **`CAT`** (Catarrhini) | 33 | 24 (`2n=48`) | 27 (`24+3`) | 98.21% / 0.8509 / **96.3%** | 34/51 (66.7%) / 42/51 (82.4%) | 92.1% / 99.5% | 28 (`26+2`) | 0.8395 | **41/54 (75.9%)** / **47/54 (87.0%)** | **94.1%** / **100.0%** |
| **`GAP`** (Great Apes) | 30 | 24 (`2n=48`) | 27 (`24+3`) | 98.66% / 0.8639 / **96.3%** | 19/41 (46.3%) / 24/41 (58.5%) | 90.1% / 98.3% | 26 (`26+0`) | 0.8548 | 22/43 (51.2%) / 26/43 (60.5%) | 92.3% / 98.7% |
| **`HUC`** (Human–Chimp) | 35 | 24 (`2n=48`) | 32 (`26+6`) | 98.47% / **0.8951** / 95.2% | 9/18 (50.0%) / 9/18 (50.0%) | **96.0%** / **100.0%** | 30 (`29+1`) | 0.8596 | 8/18 (44.4%) / 8/18 (44.4%) | **97.1%** / **100.0%** |

> **Note 1 (Non-primate internal nodes)**: PANCAKE also reconstructs major non-primate mammalian clades not expanded in Kim 2017 (`k8_orthquota`: `Laurasiatheria = 35 [27+8]`, `Afrotheria = 34 [26+8]`, `Glires = 39 [28+11]`, all with `amb == 0`), and recovers nearly exact non-Y chromosome counts across all 16 chromosome-level leaves (`Homo_sapiens=23`, `Pan_troglodytes=24`, `Pongo_abelii=24`, `Macaca_mulatta=21`, `Mus_musculus=20`, `Rattus_norvegicus=21`, `Bos_taurus=30`, `Capra_hircus=29`, `Sus_scrofa=19`, `Equus_caballus=31`, `Sorex_araneus=12`, `Monodelphis_domestica=9`).
> **Note 2 (Why inter-block recall is lower at `GAP`/`HUC` than at `EUT`/`EUA`)**: This reflects **resolution compression and centromere bridging**, not false joins—at `HUC`, PANCAKE outputs `27–32` CARs (`24` post-fix), which are more contiguous than DESCHRAMBLER's 35 Raw RACFs and closer to the biological `24` chromosomes. Among PANCAKE-unique directed edges at `HUC`, `7/8` span small internal gaps within the same Raw RACF and `1/8` bridges a human centromere, with **0** interchromosomal chimeric false positives. Across all 7 nodes under `k8_orthquota`, only **1** model-unique edge crosses distinct RACFs and human chromosomes (`EUA`: 1; all other 6 nodes: 0).

## 5. Deep Structural and Evolutionary Diagnostics: Curated Chromosomes, FISH Fusions, Inversions, and Branch Breakpoints

### 5.1 Recovery of Each Curated Eutherian Ancestral Chromosome (`EUT1–EUT20 + EUTX`, Pre-Fix Snapshot)

Auditing PANCAKE's independent recovery against the 21 non-Y curated chromosomes of Kim 2017 Fig. 2 (ordered by decreasing physical length):

| Curated Chr | Human Homology | DESCHRAMBLER Raw APCFs | `k8_orthquota` Recovery (Major CAR / Cov. / CARs) | `k8_density` Recovery (Major CAR / Cov. / CARs) | Biological & Algorithmic Interpretation |
|---|---|---|---|---|---|
| `EUT1` | `HSA 4+8p+2p+13` | `APCF 1` (386.4M) | `EUT_C08` (**52.1%**, 3 CAR) | `EUT_C12` (39.6%, 4 CAR) | **Matches Zoo-FISH**: FISH opposes the `4-8p-2p-13` super-fusion; `k8_oq` retains `4-8p` while keeping `2p`/`13` separate |
| `EUT2` | `HSA 3+21` | `APCF 2` (206.0M) | `EUT_C10` (65.2%, 2 CAR) | `EUT_C14` (43.7%, 4 CAR) | Recovers ancestral `3–21` fusion (`EUT_C10`), split into 2 arms inside `HSA3` |
| `EUT3` | `HSA 1` | `APCF 3` (200.5M) | **`EUT_C01` (97.0%, 1 CAR)** | **`EUT_C01` (100.0%, 1 CAR)** | Intact single-CAR recovery |
| `EUT4` | `HSA 5` (zero-rearrangement benchmark) | `APCF 4` (161.7M) | `EUT_C21` (57.0%, 2 CAR) | `EUT_C23` (56.8%, 2 CAR) | Split into 2 arms at `HSA5` centromere; zero spurious internal rearrangements |
| `EUT5` | `HSA 6` (zero-rearrangement benchmark) | `APCF 6 + 21` (**2 fragments**) | **`EUT_C02` (100.0%, 1 CAR)** | **`EUT_C03` (100.0%, 1 CAR)** | **Exceeds Raw DESCHRAMBLER**: bridges `APCF 6+21` into a single intact chromosome |
| `EUT6` | `HSA 7q+10p` | `APCF 5` (147.6M) | `EUT_C19` (68.7%, 3 CAR) | `EUT_C20` (72.4%, 3 CAR) | **Matches classical FISH (`2n=46`)**: does not force-merge `7q+10p` |
| **`EUT7`** | **`HSA 14+15` (FISH fusion)** | **`APCF 13 + 14` (missed by DESCHRAMBLER)** | **`EUT_C05` (100.0%, 1 CAR)** | **`EUT_C02` (95.2%, 1 CAR)** | **Highlight**: PANCAKE independently recovers the `14–15` fusion missed by DESCHRAMBLER at `EUT` |
| `EUT8` | `HSA 2q` (ape `2B`) | `APCF 7` (118.9M) | **`EUT_C07` (100.0%, 1 CAR)** | **`EUT_C05` (100.0%, 1 CAR)** | Intact single CAR until fusing with `2A` on `HUC->HSA` |
| `EUT9` | `HSA 11` | `APCF 8` (116.5M) | `EUT_C03` (66.1%, 2 CAR) | `EUT_C04` (65.6%, 2 CAR) | Two arm-level CARs |
| `EUT10` | `HSA 12pq+22q` | `APCF 9` (110.1M) | **`EUT_C04` (100.0%, 1 CAR)** | **`EUT_C06` (100.0%, 1 CAR)** | Recovers ancestral `12pq–22q` fusion as a single intact CAR |
| `EUT11` | `HSA 9` | `APCF 10+24+26` (**3 fragments**) | **`EUT_C06` (100.0%, 1 CAR)** | **`EUT_C07` (100.0%, 1 CAR)** | **Exceeds Raw DESCHRAMBLER**: merges all 3 fragments into one intact chromosome |
| `EUT12` | `HSA 8q` (zero-rearrangement benchmark) | `APCF 11` (93.2M) | **`EUT_C11` (100.0%, 1 CAR)** | **`EUT_C10` (100.0%, 1 CAR)** | Intact single CAR (highly conserved over ~310 My of amniote evolution) |
| `EUT13` | `HSA 10q` | `APCF 12` (81.7M) | **`EUT_C09` (100.0%, 1 CAR)** | **`EUT_C17` (100.0%, 1 CAR)** | Intact single CAR |
| `EUT14` | `HSA 18` (12-Mb human inversion) | `APCF 15` (64.8M) | **`EUT_C31` (100.0%, 1 CAR)** | **`EUT_C28` (100.0%, 1 CAR)** | Single intact CAR, retaining 62 genes (gene-poor chromosome filtered by `m=120`) |
| `EUT15` | `HSA 17` (high-rearrangement benchmark) | `APCF 16 + 27` (**2 fragments**) | **`EUT_C13` (100.0%, 1 CAR)** | **`EUT_C11` (100.0%, 1 CAR)** | **Exceeds Raw DESCHRAMBLER**: single intact CAR; accurately calls chimpanzee `PTR17` 2-break inversion |
| `EUT16` | `HSA 16q+19q` | `APCF 17` (59.7M) | `EUT_C12` (54.1%, 2 CAR) | `EUT_C18` (54.2%, 2 CAR) | `16q` and `19q` remain 2 separate CARs (fusion not recovered) |
| `EUT17` | `HSA 20` | `APCF 18` (54.6M) | `EUT_C29` (83.5%, 2 CAR) | `EUT_C31` (82.1%, 2 CAR) | Dominant single CAR + small short-arm fragment |
| `EUT18` | `HSA 16p+7a` | `APCF 19` (42.6M) | `EUT_C20` (82.7%, 2 CAR) | `EUT_C16` (83.9%, 2 CAR) | `k8_density` recovers `16p–7a` fusion (`EUT_C16`) |
| `EUT19` | `HSA 12q+22q` | `APCF 20 + 25` (**2 fragments**) | **`EUT_C18` (100.0%, 1 CAR)** | **`EUT_C22` (100.0%, 1 CAR)** | Recovers ancestral `12q–22q` fusion as a single intact CAR |
| `EUT20` | `HSA 19p` (zero-rearrangement benchmark) | `APCF 22+23+28` (**3 fragments**) | `EUT_C16` (70.0%, 2 CAR) | `EUT_C30` (39.4%, 3 CAR) | Small chromosome (14 Mb) rich in tandem zinc-finger clusters prone to collinearity breaks |
| `EUTX` | `HSA X` (zero-rearrangement benchmark) | `APCF X1 + X2` (**2 fragments**) | `EUT_C28` (66.5%, 2 CAR) | **`EUT_C08` (100.0%, 1 CAR)** | `k8_density` merges `X1+X2` into one intact X chromosome |

### 5.2 Head-to-Head Comparison on Kim 2017 Table 2 (16 Zoo-FISH/BAC-FISH Interchromosomal Fusions, Pre-Fix Snapshot)

| Ancestor | FISH Interchromosomal Association | DESCHRAMBLER | ANGES | inferCARs | MGRA | PANCAKE `k8_oq` | PANCAKE `k8_dn` | Diagnostic Note |
|---|---|:---:|:---:|:---:|:---:|:---:|:---:|---|
| `EUT` | `3–21` | + | + | + | – | **+** (`EUT_C10`) | **+** (`EUT_C14`) | Direct adjacency recovered by both configs |
| `EUT` | `14–15` | **–** | + | – | – | **+** (`EUT_C05`) | **+** (`EUT_C02`) | **PANCAKE outperforms DESCHRAMBLER/inferCARs/MGRA** |
| `EUT` | `16q–19q` | + | + | + | – | – | – | Dense 19q tandem-repeat cluster prevents spanning |
| `EUT` | `16p–7a` | + | – | + | – | – | **+** (`EUT_C16`) | Recovered by `k8_density` |
| `EUT` | `12q–22q` | + | + | + | + | **+** (`EUT_C04/18`) | **+** (`EUT_C06/22`) | Both 12/22 fusion chains recovered by both configs |
| `EUT` | `4–8p` (paper: `4q-8p-4pq`) | – (`4-8p` only) | – | – | – | **+** (`EUT_C08`, `4-8p`) | – | `k8_oq` recovers `4–8p` without `4-8p-2p-13` over-merge |
| `EUT` | `10p–12pq–22q` | – | – | – | – | – | – | Weak FISH support; negative across all 4 published tools |
| `BOR` | `4–8p` | + | + | + | + | **+** (`BOR_C08`) | – | Maintained to `BOR` in `k8_oq` |
| `BOR` | `3–21` | + | + | + | – | **+** (`BOR_C10`) | **+** (`BOR_C14`) | Maintained by both configs |
| `BOR` | `14–15` | + | + | + | – | **+** (`BOR_C05`) | **+** (`BOR_C02`) | Maintained by both configs |
| `BOR` | `10p–12pq–22q` | – | – | – | – | – | – | Negative across all 4 published tools |
| `BOR` | `16q–19q` | + | + | – | – | – | – | Same as `EUT` |
| `BOR` | `16p–7a` | + | – | + | – | – | **+** (`BOR_C16`) | Maintained by `k8_density` |
| `BOR` | `12q–22q` | + | + | + | + | **+** (`BOR_C04/18`) | **+** (`BOR_C06/22`) | Maintained by both configs |
| `SIM` | `3–21` | + | + | + | – | – | – | Fission shifts to `EUA->SIM` (tie from single New World monkey outgroup) |
| `SIM` | `14–15` | + | + | – | + | **+** (`SIM_C06`) | **+** (`SIM_C03`) | Retained through `SIM` and split on `SIM->CAT` (`CAT 14-15 = False`) |
| **Total** | **16 FISH associations** | **12/16** | **11/16** | **10/16** | **4/16** | **9/16** | **9/16** | **Union = 11/16** pre-fix (**12/14** consensus post-fix, without chain/net or FISH priors) |

- **Landmark primate rearrangements accurately reproduced**:
  1. **Human chromosome 2 fusion (`2A + 2B -> HSA2`)**: Across all 7 ancestors (`EUT`, `BOR`, `EUA`, `SIM`, `CAT`, `GAP`, `HUC`), ape `2A` (`HSA2: 0–114.36 Mb`) and `2B` (`HSA2: 114.36–243 Mb`) remain separate CARs (e.g., `HUC_C08` [5 blocks = `2B`], `HUC_C15` [3 blocks] + `HUC_C31` [1 block] = `2A`); only on **`HUC -> Homo_sapiens`** does PANCAKE natively call **`fusion: new directed join B103:t~B88:t`** (`B103` in `EUT8/HSA2q`, `B88` in `EUT1/HSA2p`), while `Pan_troglodytes` retains exactly 24 non-Y chromosomes.
  2. **Chimpanzee `PTR17` (`EUT15`) 2-break inversion**: Kim 2017 Fig. 3 highlights `EUT15` (`HSA17/PTR17`) as the most rearranged chromosome in primates; on **`HUC -> Pan_troglodytes`**, PANCAKE natively calls the atomic 2-break inversion **`inversion: B01:h~B39:t + B01:t~B08:t -> B01:h~B08:t + B01:t~B39:t`** (all three blocks `B01/B08/B39` on `EUT15/HSA17`).

### 5.3 Branch Breakpoint Correlation Across 11 Primate Branches and `rheMac3` -> `T2T-MMU8v2.0` Assembly Audit

| Lineage Branch | Kim 2017 Fig. 1 Breakpoints (300 kbp) | Kim 2017 Rate (/My) | PANCAKE `k8_oq` Directed Sym. Diff. / Events | PANCAKE `k8_dn` Directed Sym. Diff. / Events | Biological & Assembly Interpretation |
|---|---:|---:|---:|---:|---|
| `EUT -> BOR` | 6 | 0.80 | 2 / 2 (`1 fis, 1 fus`) | 4 / 4 | Low-rate baseline; `B13:t~B86:t->h` is a terminal-block inversion |
| `BOR -> EUA` | 9 | 1.36 | 2 / 4 (`2 fis, 2 fus`) | 3 / 3 | Low-rate stable interval |
| `EUA -> SIM` | 47 | 0.98 | 16 / 16 (`6 fis, 10 fus`) | 9 / 9 | Basal primate rearrangement pulse |
| `SIM -> CAT` | 32 | 2.29 | 9 / 9 (`2 fis, 7 fus`) | 11 / 11 | Includes `14–15` fission |
| `CAT -> GAP` | 22 | 1.65 | 2 / 2 (`1 fis, 1 fus`) | 4 / 4 | `B29:h~B75:t->B29:t~B75:t` is an `EUT2/HSA3` terminal-block inversion |
| `GAP -> HUC` | 33 | 3.59 | 15 / 15 (`10 fis, 5 fus`) | 18 / 18 | Matches paper: accelerated breakage on Great Ape -> HUC branch |
| `HUC -> Homo_sapiens` | 13 | 1.97 | 6 / 6 (`1 fis, 5 fus`) | 1 / 3 | Includes human-specific `HSA2` fusion (`B103:t~B88:t`) and `HSA4` terminal inversion |
| `HUC -> Pan_troglodytes` | 41 | 6.21 | 21 / 20 (`8 fis, 11 fus, 1 inv`) | 14 / 12 | 3.5x higher than human branch; includes `PTR17` 2-break inversion |
| `GAP -> Pongo_abelii` | 17 | 1.08 | 3 / 4 (`2 fis, 2 fus`) | 4 / 5 | Matches paper: orangutan is the most karyotypically conservative extant ape |
| **`CAT -> Macaca_mulatta`** | **122** (`rheMac3`) | **4.19** | **12 / 15** (`T2T-MMU8v2.0`) | **20 / 20** | **Refutes legacy `rheMac3` assembly artifacts**: T2T assembly cuts breakpoints 6–10x |
| `SIM -> Callithrix_jacchus` | 110 | 2.55 | **32 / 32** (`12 fis, 19 fus, 1 inv`) | **30 / 34** | Genuine high New World monkey rearrangement rate; highest of all branches |
| **11-branch correlation** | — | — | **Spearman = 0.8349** (Pearson = 0.7033) | **Spearman = 0.8624** | Strong concordance of evolutionary rate spectrum over 105 My |

### 5.4 Per-Species Block Purity Across 19 Extant Eutherians (16 Chromosome-Level vs. 3 Scaffold-Level, Pre-Fix Snapshot)

Under `k8_orthquota (CLSB+span+rec)`, weighted block purity across the 16 chromosome-level eutherians reaches **98.86%**: `Homo_sapiens`, `Pan_troglodytes`, `Pongo_abelii`, `Macaca_mulatta`, `Callithrix_jacchus`, and `Equus_caballus` all reach **99.93%** (112/113 blocks 100% pure); `Ceratotherium_simum` 99.85%, `Bos_taurus` 99.64%, `Capra_hircus` 99.58%, `Sus_scrofa` 99.13%, `Ochotona_princeps` 98.80%, `Loxodonta_africana` 98.40%, `Rattus_norvegicus` 98.32%, `Sorex_araneus` 97.35%, `Mus_musculus` 96.12%, and `Canis_lupus_familiaris` 94.57% (the slight drop in dog and mouse reflects their high lineage-specific small-translocation rates). The 3 scaffold-level assemblies average **84.72%** (`Cavia_porcellus` 94.73% [48 scaffolds], `Echinops_telfairi` 87.53% [132 scaffolds], `Trichechus_manatus` 71.73% [311 scaffolds]), demonstrating that CLSB merges across assembly gaps without introducing chimerism into chromosome-level genomes.

## 6. Closure Verification of the 6 Pipeline Limitations (`c08fea3`)

1. **[Closed — Issue D `1ba9abd` + Issue B `930f803`] Native 1-break terminal-block and satellite micro-inversion classification**: `EUT -> BOR` (`EUT19`) and `CAT -> GAP` (`EUT2/HSA3`) are natively classified as **`inversion_terminal`**; `HUC -> Homo_sapiens` yields exact **`7 INV · 1 EEJ`** (sole interchromosomal event is human `HSA2` `2A+2B` fusion, zero false fissions); `HUC -> Pan_troglodytes` natively calls `inversion_2break` (`PTR17`) + `inversion_terminal` + 8 `inversion_satellite`.
2. **[Improved — P0 #1 `cef6e99`] Large-panel Stage-B scaling and relative-coverage microchromosome rescue**: 21-genome `EUT` human gene retention rises from `63.9%` to `69.7%` (`k8_density`: `66.1% -> 70.2%`), and orientation concordance reaches `96.6%–100.0%`; sub-chromosomal inversions on gene-poor chromosomes can additionally leverage the `scale=4` fine-grained channel.
3. **[Inherent data boundary]** Complementary resolution limits of gene-order vs. whole-genome alignments persist at tandem zinc-finger clusters (`HSA19` / `16q–19q`) and single-taxon outgroup ties (`SIM 3–21`).
4. **[Closed — P0 #2 `7d6636d`] `report evolution --root-node EUT` color-frame sync**: Outputs `"color_frame": "EUT ancestor (n=41)"` / `"EUT ancestor (n=38)"` at `c08fea3`, and `"EUT ancestor (n=28)"` / `"EUT ancestor (n=26)"` in the current refreshed HTML reports.
5. **[Closed — Issue G `c08fea3`] `legacy_msu` large-panel (`N=21 >= 15`) guardrail**: Emits `UserWarning: legacy_msu_large_n_warning` recommending the `contiguous` route.
6. **[Closed — P0 #4 `37926fa`] Native `plan_pairs(clade_hub)` sparse pairing + Arch-A target-batched 4-column DIAMOND engine**: Implemented in `pancake.multigenome.pairing` and `pancake.diamond` (validated on the 34-genome `mammal_damas2022` benchmark with 4.76x pair reduction and equivalent accuracy).

## 7. Diagnostic Figures and Native HTML Reports

### 7.1 Four-Panel Multi-Dimensional Evaluation Summary

![Kim 2017 eutherian ancestral karyotype four-panel evaluation summary](figures/eutherian_kim2017_summary.png)

### 7.2 Native Karyotype-Evolution Tree (`k8_orthquota`, Root Node `EUT`)

![PANCAKE 21-genome eutherian karyotype-evolution tree](figures/karyotype_tree_k8_orthquota.png)

### 7.3 Native `pancake report` HTML Triplets

- **Protocol default (`k8_orthquota`; `862` families / `14,692` instances / plain fraction `97.82%` per tracked QC summary)**:
  - [`html/eutherian_kim2017_orthquota_qc.html`](html/eutherian_kim2017_orthquota_qc.html) (`pancake report atlas`)
  - [`html/eutherian_kim2017_orthquota_evolution.html`](html/eutherian_kim2017_orthquota_evolution.html) (`pancake report evolution`, root node `EUT`)
  - [`html/eutherian_kim2017_orthquota_filmstrip.html`](html/eutherian_kim2017_orthquota_filmstrip.html) (`pancake report filmstrip`)
- **Density-filter control (`k8_density`; `860` families / `14,572` instances / plain fraction `98.17%` per tracked QC summary)**:
  - [`html/eutherian_kim2017_density_qc.html`](html/eutherian_kim2017_density_qc.html)
  - [`html/eutherian_kim2017_density_evolution.html`](html/eutherian_kim2017_density_evolution.html)
  - [`html/eutherian_kim2017_density_filmstrip.html`](html/eutherian_kim2017_density_filmstrip.html)

## 8. Reproduction Commands

```bash
cd benchmarks/eutherian_kim2017
bash run.sh full   # End-to-end download, prep, 231 BLAST+coll pairs, multigenome runs, 12 evals, HTML, and figures
bash run.sh check  # Verify 21-genome panel, 231 coll pairs, dual-channel eval structure, and 0 graph-invariant mismatches
```

## 9. End-to-End Sequence-Evidence Cross-Validation (Telomeres / ITS / Centromeric Satellites, 2026-12-16)

Running `pancake evidence --telomere-motif TTAGGG --chr-map <assembly_report.txt> --bed-chromosomes-only` on **7/21** representative vertebrate assemblies (including 4 T2T primate/perissodactyl genomes)—while strictly preserving `unknown` for all 14 unscanned species and for reference chromosome ends capped with 10-kb `N`-gaps (Hard Rule 4)—attached sequence evidence to both `k8_orthquota` and `k8_density` `contiguous` reconstructions and native HTML reports with `check` gates unchanged:

- **Sequence-evidence scan across 7 genomes**: `Pan_troglodytes` T2T (`50/50` chromosome ends with telomeres, 11,326 ITS, 473 centromeric satellite clusters); `Pongo_abelii` T2T (`49/50` telomeres, 10,700 ITS, 546 centromeres); `Macaca_mulatta` T2T (`44/44` telomeres, 8,458 ITS, 148 centromeres); `Equus_caballus` TB-T2T (`57/64` telomeres, 10,114 ITS, 767 centromeres); `Homo_sapiens` GRCh38.p14 (terminal 10-kb `N`-gaps marked `unknown`, 7,891 ITS, 150 centromeres); `Mus_musculus` GRCm39 (terminal `N`-gaps marked `unknown`, 9,004 ITS, 244 centromeres); `Gallus_gallus` GRCg7b (`29` telomeres, 7,483 ITS, 198 centromeres).
- **Panel-wide quantitative cross-validation (`k8_orthquota` / `k8_density`)**: `7/21` compatible (`6` centromere-informative; `14` unscanned kept `unknown`), with `21` conserved centromeric macroblocks and `42` (`k8_density`: `43`) conserved directed telomeric extremities at `EUT`; coupled NCF donor-centromere support **`8 / 23`** (`k8_density`: **`6 / 18`**) + `2` ITS-supported; coupled EEJ consumed-telomere support **`46 / 282`** (`k8_density`: **`42 / 289`**) + ITS-scar support **`16 / 282`** (`k8_density`: **`14 / 289`**); coupled fission centromere support **`17 / 274`** + de novo telomere healing **`19 / 274`** (`k8_density`: `12` centromere + **`23`** telomere healing); 2-break RCT centromere support **`1 / 3`** (`k8_density`: `1 / 2`).
- **Blind sequence corroboration of classic mammalian evolutionary events**:
  1. **Human chromosome 2 head-to-head telomere fusion (`HUC -> Homo_sapiens` `+B86:t~B99:t`)**: The sole interchromosomal event on the human branch is blindly verified as **`eej_head_to_head_its_supported`**, hitting a **31-unit inverted head-to-head `(TTAGGG)/(CCCTAA)` ITS fusion scar** at `2q13` (`chr2:113.602 Mb`, `its_head_to_head=true`) alongside intact terminal telomere caps on homologous unfused ends `B86:t` and `B99:t` in T2T chimpanzee and T2T macaque (`TEL=present`, admitted to `certified_derived_eej_joins`).
  2. **Chimpanzee `PTR17` 2-break inversion (`HUC -> Pan_troglodytes`)**: Hits a centromere corridor (`pericentromeric_inversion_candidate`, `CEN=present`).
  3. **Old World monkey `HSA14/15 -> MMU7` fusion (`CAT -> Macaca_mulatta` `+B133:t~B57:t`)**: Detects a **62-unit ITS scar** in the T2T macaque fusion corridor (`eej_supported`).
  4. **Horse TB-T2T Robertsonian/centric fusions (`Perissodactyla -> Equus_caballus`)**: Three fusions—`+B16:h~B65:t` (51-unit ITS), `+B34:t~B84:h` (47-unit ITS), and `+B52:h~B54:t` (88-unit ITS)—receive triple corroboration (**ITS scar + centromeric satellite + consumed telomeres**, `centromeric_fusion_supported`).
  5. **Mouse physical-flank NCF (`Muroidea -> Mus_musculus` `+B113:h~B73:h`)**: Hits a **31-unit head-to-head ITS scar** (`ncf_its_supported`).
