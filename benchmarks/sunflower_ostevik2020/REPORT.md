# High-Rearrangement Sunflower Ancestral Karyotype Benchmark Report (Ostevik et al. 2020)

> **Evaluation protocol and truth-isolation statement (synchronized with `8f491a2` and Dec 16 `results/`)**: This benchmark strictly adheres to PANCAKE Hard Rules #1 (truth-channel isolation), #7 (leaving weak or tied evidence open rather than forcing $n=17$), and #8 (literal-text chromosome and gene labels). Track 1 supplies PANCAKE only with proteins/BEDs for 6 real Asteraceae genomes, the literature species tree, and the ~29 Mya Heliantheae-WGD annotation; Track 2 supplies only **raw, unclustered genetic-map markers** from Ostevik et al. (2020) Dryad (Zenodo mirror `5016501`, `05_syntR_analysis`, retaining all 15%–25% rogue markers and mapping noise). The published `06_MGR_data` (`BG`/`MC`/`AK` karyotypes) and curated `syntR` blocks **never participate in reconstruction** and serve strictly as independent external truth.
>
> **Authoritative frozen unified 9-benchmark baseline**: For cross-benchmark comparison under the repository's unified frozen configuration, see [`../results/cross_benchmark_report.json`](../results/cross_benchmark_report.json) (`sunflower_ostevik2020` `pancake_default`: `RI_100 = 92.58`, `D2 = 23.05`, `D3 = 22.99`, `D4 = 18.12`, `D5 = 9.59`, `n_car = 29`, `ARI = 0.8806`, `signed_f1 = 0.8581`, vs. AGORA `agora_plants_orig` `RI_100 = 80.44`) and [`../results/d3_channel_split.json`](../results/d3_channel_split.json) (`RI_100_independent_d3_only = 93.58` vs. `76.62`).

## 0. Before vs. After Upgrade Overview (`8f491a2` / Dec 16 `results/`)

Reusing all 21 + 15 cached pairwise `.coll` files, all 17 `multigenome` runs (plus `5g_no_lactuca`), 40 structural evaluations (26 Track 1 + 14 Track 2), 9 native HTML reports, and figures were refreshed with `ffb9b1d` (Tier-1b masking against young-WGD paralog leakage), `8f491a2` (Rule 2b minority arm-level scaffold auto-detection), P0 #1 (`min_locus_columns` auto-coupling), and P0 #2 (CLI color-frame synchronization):

| Dimension / Metric (Track 1 `k8_orthquota`, default with 0 manual scaffold flags) | Pre-fix | Current Refresh (`results/eval_asm_*.json`) | Key Driving Upgrade |
|---|---:|---:|---|
| **`H_debilis` (28 arm scaffolds) auto-detection (`k4..k16`)** | Missed (`rules_triggered=[]`) | **Auto-detected across all `k=4/6/8/12/16` (`tight_cluster_minority_outlier`)**; `default` and `--scaffold-genomes H_debilis` are **100% bit-identical** | **P0 #2 + `8f491a2`** Rule 2b tight-cluster minority scaffold detection |
| **`A_Hel` 4-species block purity (`col9 / hot8`)** | `94.48%` (`94.59% / 94.35%`) | **`95.93%`** (**`96.03% / 95.82%`**) | **`ffb9b1d`** Tier-1b masking blocks 29 Mya WGD paralog leakage + auto scaffold isolation |
| **`A_Hel` signed adjacency recall / full-chr ARI** | `66.7%` (`8/12`) / `0.7152` | **`86.7%` (`26/30`) / `0.7347`** (`m=200`: **`89.7% (26/29)` / `0.7705`**) | Zero manual flags substantially outperform legacy default |
| **Cross-scale `k=4/6/8/12/16` hotspot-8 recall / `col9` FP** | `k12` dropped to `7/8` (ARI `0.6111`) | **All 26 Track 1 configs (all 15 `orthology_quota` + all 11 `density`) hit `8/8` hotspots with `0` FP** (`k12` ARI **`0.6111 -> 0.7437`**) | **`ffb9b1d` + `8f491a2`** eliminate high-scale stability drop |
| **`k8_density + scaff_hdeb` high-precision sparse control** | `A_Hel` sAdj `85.7%`, ARI `0.8223` | **`sAdj 100.0% (7/7)`, `ARI 0.8386`, `CAR=26`, `purity 97.90%`** | Issue A/B conflict cleanup |
| **Track 2 (`ostevik5`) `min_locus_columns` auto-coupling** | Required manual `min_locus_columns=5` | **Automatically coupled via `min(45, max(5, m//2))`** (`k2`: `ARI 0.9487`, `col9 100%`, `BG`/`MC`/`AK` `100%`) | **P0 #1** automatic coupling |
| **`report evolution --root-node A_Hel` color frame** | Fell back to `Root` / `H_anomalus` | `"color_frame_label": "A_Hel ancestor (n=32)"` (`dn`: `"A_Hel ancestor (n=41)"`) | **P0 #2** CLI color-frame sync and flag propagation |

## 1. Target Paper and Dual-Track Benchmark Design

- **Target paper**: Kate L. Ostevik, Kieran Samuk & Loren H. Rieseberg (2020), *Ancestral Reconstruction of Karyotypes Reveals an Exceptional Rate of Nonrandom Chromosomal Evolution in Sunflower*, *Genetics* 214(4):1031–1045, DOI: [10.1534/genetics.120.303026](https://doi.org/10.1534/genetics.120.303026); accompanying dataset DOI: [10.5061/dryad.7sqv9s4pc](https://doi.org/10.5061/dryad.7sqv9s4pc) (open mirror: [Zenodo 5016501](https://zenodo.org/records/5016501)).
- **Core biological background**:
  - Compares 5 annual diploid *Helianthus* taxa (all $n=17$): *H. annuus* (`ANN`), *H. argophyllus* (`ARG`), *H. niveus* ssp. *canescens* (`NIV`), *H. petiolaris* ssp. *petiolaris* (`PET`), and *H. petiolaris* ssp. *fallax* (`FAL`), with topology `((ANN, ARG), (NIV, (PET, FAL)))`.
  - Extracts syntenic blocks from pairwise high-density genetic maps via the R package `syntR` and infers ancestral karyotypes using MGR v2.01 (`BG` 97 blocks / `MC` 67 blocks / `AK` 76 blocks), estimating a conservative rearrangement rate of **7.9 rearrangements/Myr** (`BG`: 88 rearrangements—74 inversions + 14 reciprocal translocations).
  - **Signature nonrandom pattern**: All interchromosomal translocations involve only **8/17 hotspot chromosomes** (`A04, A06, A07, A12, A13, A15, A16, A17`; permutation $p = 8.04 \times 10^{-8}$), while the remaining **9/17 collinear chromosomes** (`A01, A02, A03, A05, A08, A09, A10, A11, A14`) exhibit zero translocations and undergo only intrachromosomal inversions.
- **Rationale for the dual-track design**:
  - Audits of NCBI Datasets, ENA, Sunflower Genome Database, and HeliaGene confirm that as of 2026 **no chromosome-level reference genome exists for *H. petiolaris* (`PET`/`FAL`)**, while *H. niveus* (`NIV2103_11_1.hic.hap1.p_ctg.gfa.fasta`) and *H. deserticola* (`HDES_HIC`) remain unanchored hifiasm contigs (`>h1tg...`).
  - Conversely, 4 real annual *Helianthus* species have chromosome- or arm-level assemblies (including the publication's own *H. annuus* and T2T Hi-C *H. argophyllus*, plus wild relatives *H. anomalus* and *H. debilis*), which together with 2 high-quality Asteraceae outgroups form **Track 1 (6-genome end-to-end whole-genome assembly panel)**. In parallel, the 5-taxon raw genetic-map markers from Dryad/Zenodo 5016501 form **Track 2 (exact 5-taxon genetic-map panel)**, jointly covering both high-rearrangement whole-genome threshold stability and sparse noisy-marker boundary behavior.

## 2. Panel Data Preparation and Species Trees

### 2.1 Track 1: 6-Genome Real-Assembly Panel (21 All-Pairs DIAMOND + `pancake coll`)

All 5 NCBI-annotated genomes are filtered identically with species-agnostic criteria (protein $\ge 100$ aa, longest isoform per gene locus, same-strand overlap deduplication, stop-codon `.` cleanup). Because *H. argophyllus* `HargH1 V1.0` is an unannotated T2T Hi-C assembly (`Chr1`–`Chr17`, intact `AACCCT` telomeres), 55,965 canonical *H. annuus* CDS sequences were spliced-aligned to `HargH1` via `minimap2 -x splice -uf --secondary=no -c` (MAPQ $\ge 10$, coverage $\ge 50\%$), with exons extracted directly from *H. argophyllus* genomic DNA and translated de novo (zero reference-order leakage):

| Label | Species | Source / Assembly Version | Chr / Scaffolds | Final Protein Genes | Notes |
|---|---|---|---:|---:|---|
| `H_annuus` | *Helianthus annuus* | NCBI RefSeq `GCF_002127325.2` (`HanXRQr2.0-SUNRISE`) | 17 (`Han01–Han17`) | 55,965 | Same coordinate frame as `ANN` in Ostevik 2020 |
| `H_argophyllus` | *Helianthus argophyllus* | SunflowerGenomeDB `HargH1 V1.0` + `minimap2 -x splice` | 17 (`Harg01–Harg17`) | 40,759 | True T2T Hi-C assembly for `ARG` |
| `H_anomalus` | *Helianthus anomalus* | NCBI GenBank `GCA_047456115.1` (`Hanom1.0-20201016`) | 17 (`Hano01–Hano17`) | 73,824 | `ANN x PET` homoploid hybrid (6.06 Gb, 1.8x gene-density inflation) |
| `H_debilis` | *Helianthus debilis* ssp. *tardiflorus* | NCBI GenBank `GCA_052426805.1` (`Hdeb2414r1.0-20210622`) | 28 (`Hdeb01–Hdeb28`, $\ge 38.4$ Mb) | 47,445 | Arm-level scaffold assembly in the *petiolaris/debilis* clade |
| `Mikania_micrantha` | *Mikania micrantha* | NCBI GenBank `GCA_009363875.1` (`ASM936387v1`) | 19 (`Mmi01–Mmi19`) | 39,170 | Heliantheae alliance sister tribe (shares ~29 Mya WGD, 1:1 outgroup) |
| `Lactuca_sativa` | *Lactuca sativa* | NCBI RefSeq `GCF_002870075.5` (`Lsat_Salinas_v15`) | 9 (`Lsa01–Lsa09`) | 34,623 | Basal Asteraceae reference (pre-WGD 1:2 outgroup) |

- **Species tree** (`inputs/tree_assemblies.nwk`):
  `(Lactuca_sativa,(Mikania_micrantha,((H_annuus,H_argophyllus)A_ann_arg,(H_debilis,H_anomalus)A_pet_clade)A_Hel)A_Heliantheae)Root;`
- **Ploidy annotation** (`inputs/ploidy_assemblies.tsv`): `Root -> A_Heliantheae (WGD, copies=2, Heliantheae-WGD-29Mya)`.
- **Pairwise collinearity**: All 21 pairs of DIAMOND `blastp` (`-e 1e-5 -k 10 --sensitive`) and `pancake coll --impl power3 --repeat-number 10` finished with zero failures, producing **9,274** raw collinear blocks.

### 2.2 Track 2: Exact 5-Taxon Ostevik 2020 Raw Genetic-Map Panel (15 Pairs `pancake coll`)

Reads the 4 raw, unclustered genetic maps directly from Dryad/Zenodo 5016501 `05_syntR_analysis` (`Arg_reordered.txt` 1,435 markers, `Niv_reordered.txt` 1,087 markers, `Pet_full_reordered.txt` 13,335 markers, `Fal_full_reordered.txt` 8,179 markers) and discretizes the *H. annuus* genetic axis on a uniform 1.0 cM grid (`H_annuus` 1,412 bins, `H_argophyllus` 968, `H_niveus` 821, `H_petiolaris_pet` 2,697, `H_petiolaris_fal` 1,896 deduplicated loci; 98,967 raw homology hits; zero `syntR`/`MGR` leakage). Fifteen pairs of `pancake coll` (`--mg 25,25 --pvalue-min 1.0`) yield **130** raw collinear blocks on the exact published tree `((H_annuus,H_argophyllus)A_ann_arg,(H_niveus,(H_petiolaris_pet,H_petiolaris_fal)A_pet)A_pet_niv)A_hel;`.

## 3. Track 1 Full-Matrix Results: Cross-Threshold Stability and Ablations (26 Tracked Configurations)

### 3.1 `A_Hel` Ancestral Karyotype Across `scale k`, `min_block_columns`, and Mechanistic Ablations (`results/stability_summary_eval_asm.tsv`)

| Configuration (Track 1 `assemblies`) | Macroblocks | `A_Hel` CAR (Main+Sing., lit. 17) | 4-Species Purity (`col9 / hot8`) | `A_Hel` Signed Adj. Recall | Full Chr ARI (`col9 ARI`, `1CAR`) | Hotspot 8 / `col9` FP | `Han` Survival | ARI vs. `k8_oq` | Mismatch / `amb` |
|---|---:|---|---|---:|---|---|---:|---:|---|
| **`k4_orthquota` (`CLSB+span+rec`)** | 95 | 27 (`17+10`) | 95.68% (`95.88% / 95.47%`) | 24/29 (82.8%) | 0.7518 (`0.9356`, 7/9) | **8/8 / 0** | **56.5%** | 0.9014 | 0 / 0 |
| **`k6_orthquota` (`CLSB+span+rec`)** | 91 | 28 (`19+9`) | 95.69% (`95.74% / 95.63%`) | 30/35 (85.7%) | 0.7504 (`0.9311`, 7/9) | **8/8 / 0** | 56.4% | 0.9244 | 0 / 0 |
| **`k8_orthquota` (`CLSB+span+rec`, default)** | 92 | **29 (`20+9`)** | **95.93%** (`96.03% / 95.82%`) | **26/30 (86.7%)** | 0.7347 (`0.8991`, 6/9) | **8/8 / 0** | 56.1% | 1.0000 | 0 / 0 |
| **`k12_orthquota` (`CLSB+span+rec`)** | 87 | 30 (`18+12`) | 96.01% (`94.82% / 97.32%`) | 19/23 (82.6%) | 0.7437 (`0.9478`, 7/9) | **8/8 / 0** | 55.3% | 0.8849 | 0 / 0 |
| **`k16_orthquota` (`CLSB+span+rec`)** | 75 | 32 (`17+15`) | 96.10% (`95.04% / 97.28%`) | 21/27 (77.8%) | 0.7262 (`0.8934`, 5/9) | **8/8 / 0** | 53.7% | 0.9197 | 0 / 0 |
| `k8_orthquota` `m=50` | 119 | 31 (`22+9`) | 96.26% (`96.65% / 95.82%`) | **38/41 (92.7%)** | 0.7294 (`0.8825`, 6/9) | **8/8 / 0** | 56.1% | **0.9823** | 0 / 0 |
| `k8_orthquota` `m=100` | 102 | 30 (`20+10`) | 96.25% (`96.64% / 95.82%`) | 31/36 (86.1%) | 0.7323 (`0.8952`, 6/9) | **8/8 / 0** | 56.1% | **0.9977** | 0 / 0 |
| `k8_orthquota` `m=200` | 89 | **27 (`20+7`)** | 96.15% (`96.01% / 96.30%`) | **26/29 (89.7%)** | **0.7705** (**`0.9603`**, 7/9) | **8/8 / 0** | 56.0% | **0.9661** | 0 / 0 |
| `k8_orthquota` `m=400` | 68 | 29 (`15+14`) | 95.83% (`95.95% / 95.70%`) | 15/18 (83.3%) | **0.7901** (`0.9593`, 7/9) | **8/8 / 0** | 54.7% | 0.9335 | 0 / 0 |
| `k8_orthquota` `CLSB+span` (no `rec`) | 92 | 29 (`20+9`) | 95.93% (`96.03% / 95.82%`) | 26/30 (86.7%) | 0.7347 (`0.8991`, 6/9) | **8/8 / 0** | 56.1% | **1.0000** | 0 / 0 |
| `k8_orthquota` `CLSB` (`no-span`) | 92 | 29 (`20+9`) | 95.93% (`96.03% / 95.82%`) | 26/30 (86.7%) | 0.7632 (`0.9453`, 6/9) | **8/8 / 0** | 56.1% | 0.9704 | 0 / 0 |
| `k8_orthquota` `no-CLSB` | 96 | 29 (`21+8`) | **96.72%** (`96.03% / 97.48%`) | 29/33 (87.9%) | 0.7647 (`0.9453`, 6/9) | **8/8 / 0** | 56.0% | 0.9703 | 0 / 0 |
| **`k8_orthquota` `+scaff_hdeb` (explicit)** | 92 | **29 (`20+9`)** | **95.93%** (`96.03% / 95.82%`) | **26/30 (86.7%)** | 0.7347 (`0.8991`, 6/9) | **8/8 / 0** | 56.1% | **1.0000** | 0 / 0 |
| `k8_orthquota` `legacy_msu` | 64 | **21 (`19+2`)** | **98.93%** (`99.00% / 98.85%`) | n/a (unsigned) | 0.7569 (**`0.9587`**, 8/9) | **8/8 / 0** | 52.0% | 0.8845 | n/a / 0 |
| `k4_density` (`d=0.5`, `CLSB+span+rec`) | 57 | 37 (`10+27`) | 96.92% (`97.40% / 96.36%`) | 1/2 (50.0%) | 0.6853 (`0.7771`, 2/9) | **8/8 / 0** | 47.6% | 0.8440 | 0 / 0 |
| `k6_density` (`d=0.5`, `CLSB+span+rec`) | 64 | 41 (`13+28`) | 96.98% (`97.50% / 96.38%`) | 2/3 (66.7%) | 0.6897 (`0.7764`, 2/9) | **8/8 / 0** | 47.5% | 0.8041 | 0 / 0 |
| `k8_density` (`d=0.5`, `CLSB+span+rec`) | 63 | 41 (`12+29`) | 97.30% (`97.50% / 97.04%`) | 1/2 (50.0%) | 0.6949 (`0.7797`, 2/9) | **8/8 / 0** | 47.5% | 0.8060 | 0 / 0 |
| `k12_density` (`d=0.5`, `CLSB+span+rec`) | 64 | 41 (`13+28`) | 97.27% (`97.44% / 97.04%`) | 2/3 (66.7%) | 0.6949 (`0.7794`, 2/9) | **8/8 / 0** | 47.4% | 0.8061 | 0 / 0 |
| `k16_density` (`d=0.5`, `CLSB+span+rec`) | 58 | 38 (`10+28`) | 97.27% (`97.36% / 97.11%`) | 3/7 (42.9%) | 0.7404 (`0.8142`, 3/9) | **8/8 / 0** | 45.7% | 0.8182 | 0 / 0 |
| `k8_density` `m=50 / m=100` | 67 / 64 | 41 / 42 | 97.26% (`97.42% / 97.04%`) | 2/3 (66.7%) / 1/2 (50.0%) | 0.6947 / 0.6936 (`0.7786`/`0.7765`) | **8/8 / 0** | 47.6% | 0.8064 / 0.8053 | 0 / 0 |
| `k8_density` `m=200 / m=400` | 54 / 43 | 35 / 28 | 97.27% / 97.20% | 1/2 (50.0%) | 0.7558 / 0.7624 (`0.8780`/`0.8952`) | **8/8 / 0** | 47.2% / 46.1% | 0.8056 / 0.8613 | 0 / 0 |
| `k8_density` `CLSB` (`no-span`) | 63 | 58 (`1+57`) | 97.30% (`97.50% / 97.04%`) | 1/2 (50.0%) | 0.6391 (`0.6982`, 2/9) | **8/8 / 0** | 47.5% | 0.7341 | 0 / 0 |
| **`k8_density` `+scaff_hdeb`** | 41 | **26 (`9+17`)** | **97.90%** (`97.56% / 98.66%`) | **7/7 (100.0%)** | **0.8386** (`0.9224`, **8/9**) | **8/8 / 0** | 29.2% | 0.8744 | 0 / 0 |
| `k8_density` `legacy_msu` | 37 | 25 (`8+17`) | 98.17% (`97.53% / 98.85%`) | n/a (unsigned) | 0.7783 (`0.9252`, 6/9) | **8/8 / 0** | 50.5% | 0.8384 | n/a / 0 |

### 3.2 Track 1 Per-Node Adjacency and CAR Breakdown Across All 4 Internal Ancestral Nodes

Because Rule 2b (`tight_cluster_minority_outlier`) automatically identifies *H. debilis* as a scaffold genome, `k8_orthquota` default and `k8_orthquota + scaff_hdeb` are 100% bit-identical; the table compares them alongside the high-precision sparse control `k8_density + scaff_hdeb`:

| Internal Ancestral Node | `k8_oq` (Default = `+scaff_hdeb`) CAR (Main+Sing.) | `k8_oq` Signed / Unsigned Recall | `k8_dn + scaff_hdeb` CAR (Main+Sing.) | `k8_dn + scaff_hdeb` Signed / Unsigned Recall |
|---|---:|---:|---:|---:|
| **`A_Heliantheae`** (*Helianthus* + *Mikania*) | 36 (`15+21`) | 9/15 (**60.0%**) / 11/12 (**91.7%**) | 26 (`7+19`) | 0/2 (0.0%) / 1/2 (50.0%) |
| **`A_Hel`** (Annual *Helianthus* crown) | **29 (`20+9`)** | **26/30 (86.7%)** / **27/28 (96.4%)** | **26 (`9+17`)** | **7/7 (100.0%)** / **7/7 (100.0%)** |
| **`A_ann_arg`** (`Han + Harg`) | **20 (`17+3`)** | **31/35 (88.6%)** / **33/35 (94.3%)** | 23 (`11+12`) | **15/15 (100.0%)** / **15/15 (100.0%)** |
| **`A_pet_clade`** (`Hdeb + Hano`) | **21 (`19+2`)** | **29/32 (90.6%)** / **30/32 (93.8%)** | 26 (`9+17`) | **7/7 (100.0%)** / **7/7 (100.0%)** |

## 4. Core Biological Validation: 8-vs-9 Nonrandom Translocation Hotspots, Per-Species Purity, and Evolutionary Trajectories

### 4.1 100% Independent Reproduction of Ostevik 2020 Translocation Hotspots on Real Assemblies

Projecting PANCAKE's reconstructed macroblocks onto extant wild *Helianthus* chromosomes and tabulating interchromosomal translocation pairs relative to *H. annuus* (`Han01–Han17`):

| Wild Sunflower | Assembly Source | PANCAKE (`k8_oq` Default) Translocation Chromosome Pairs | Fraction in Ostevik 8 Hotspots | Concordance with Ostevik 2020 `BG` Pairs | Inverted Block Instances |
|---|---|---|---:|---:|---:|
| **`H_argophyllus`** | `HargH1 V1.0` Hi-C | **`A04–A07`, `A06–A15`, `A12–A16`** (3 pairs) | **100.0% (3/3)** | **Recall 100.0% (3/3) / Precision 100.0% (3/3)** | 27/93 |
| **`H_anomalus`** | `Hanom1.0` (NCBI) | **`A04–A07`, `A04–A13`, `A06–A15`, `A07–A13`, `A12–A16`, `A12–A17`, `A16–A17`** (7 pairs) | **100.0% (7/7)** | Out-of-sample species validation (all in 8 hotspots) | 21/81 |
| **`H_debilis`** | `Hdeb2414r1.0` (NCBI) | **`A04–A07`, `A04–A13`, `A06–A15`, `A07–A13`, `A12–A16`, `A12–A17`, `A16–A17`** (7 pairs) | **100.0% (7/7)** | Out-of-sample species validation (all in 8 hotspots) | 31/94 |
| **4-species union** | Track 1 assemblies | `A04, A06, A07, A12, A13, A15, A16, A17` (**8/8 hotspots hit, 0/9 collinear FP**) | **100.0% (17/17)** | Exact reproduction of `8/17` translocation bias (`col9_fp=0`) | — |

- **Evolutionary events and leaf karyotype recovery (`eval_asm_k8_orthquota_clsb_span_rec.json`)**:
  - Under default `k8_orthquota`, all 6 extant leaf chromosome/scaffold counts are restored **100% exactly**: `H_annuus = 17`, `H_argophyllus = 17`, `H_anomalus = 17`, `H_debilis = 28`, `Mikania_micrantha = 19`, and `Lactuca_sativa = 9`.
  - `Root -> A_Heliantheae`: Consistently detects the ~29 Mya Heliantheae whole-genome duplication (**`wgd=1`**) across all configurations.
  - Native branch rearrangements under `k8_orthquota`: `A_Hel -> A_ann_arg` (`inversion=1`), `A_ann_arg -> H_annuus` (**`rct=1`**, `inversion=11`), `A_ann_arg -> H_argophyllus` (`inversion=16`), `A_pet_clade -> H_debilis` (`inversion=8`), and `A_pet_clade -> H_anomalus` (`inversion=7`).

### 4.2 Per-Species Block Purity and 10.0x Gene Rescue of *H. anomalus* by `orthology_quota`

| Species | `k8_orthquota` (Default = `+scaff_hdeb`) Purity / Genes / 100% Pure Blocks | `k8_density` (`d=0.5`) Purity / Genes / 100% Pure Blocks | `k8_density + scaff_hdeb` Purity / Genes / 100% Pure Blocks |
|---|---|---|---|
| `H_annuus` (`HanXRQr2.0`) | **98.39%** (31,408; 64/70) | 97.30% (26,567; 52/57) | 99.57% (16,347; 35/36) |
| `H_argophyllus` (`HargH1`) | **98.08%** (29,900; 66/70) | 99.74% (26,634; 58/59) | 99.58% (16,625; 37/38) |
| **`H_anomalus` (`Hanom1.0`, 73.8k genes)** | **99.32%** (**23,839**; 64/70) | 100.00% (**only 2,392**; 19/19, **96.8% lost**) | 100.00% (2,410; 18/18) |
| **`H_debilis` (`Hdeb2414r1.0`, 28 scaffolds)** | **88.01%** (28,082; 53/69) | 94.08% (22,194; 47/59) | 93.58% (13,917; 31/38) |
| **4-species weighted (3 chr-level)** | **95.93% (98.54%)** | 97.30% (98.58%) | **97.90% (99.60%)** |

Analogous to *M. truncatula* in the legume benchmark (47.9k vs. 18.4k genes), *H. anomalus* carries 73,824 protein-coding genes following massive transposon expansion (6.06 Gb), causing `min_block_density=0.5` to discard 96.8% of its genes (collapsing its leaf karyotype to 8/17 chromosomes and creating 40 spurious `family_loss` events). `orthology_quota` rescues *H. anomalus* gene coverage by **10.0x** (`2,392 -> 23,839`), restores all **17/17** chromosomes at **99.32%** purity, and eliminates the 40 spurious `family_loss` events (`40 -> 0`).

## 5. Track 2 Evaluation on the Exact 5-Taxon (`ANN/ARG/NIV/PET/FAL`) Raw Genetic Maps (14 Configurations)

On the raw, unclustered 5-taxon Ostevik 2020 genetic maps (821–2,697 loci/taxon, with 15%–25% rogue markers), whole-genome defaults (`d=0.50, min_locus_columns=45`) yield `MB=1, CAR=0` due to extreme sparsity. Adapting density and block-length thresholds to sparse genetic maps (`d=0.15, m=10`, with `min_locus_columns` automatically coupled to `5`) produces highly stable results across all 14 configurations (pairwise ARI across `k=2..8` and `m=5..40` = **0.94–1.00**):

| Track 2 Configuration (5-Taxon Raw Maps) | Macroblocks | `A_hel` CAR | 5-Species Block Purity (`col9 / hot8`) | Full ARI (`col9 ARI`) | `A_hel` Ostevik `BG / MC / AK` Certified Same CAR | Mismatch / `amb` |
|---|---:|---:|---:|---:|---:|---|
| **`k2_orthquota` (`m=10`, `CLSB+span`)** | 11 | 11 (`0+11`) | **96.82%** (**`100.00%` / `91.48%`**) | **0.9487** (**`1.0000`**) | **100.0% / 100.0% / 100.0%** (33/33, 26/26, 32/32) | 0 / 0 |
| `k3_orthquota` (`m=5/10/20`, `CLSB+span`/`nospan`/`noclsb`) | 11 | 11 (`0+11`) | 94.17% (`100.00%` / `85.17%`) | 0.9044 (`1.0000`) | 100.0% / 100.0% / 100.0% (33/33, 26/26, 32/32) | 0 / 0 |
| `k3_orthquota` `m=40` | 11 | 10 (`1+9`) | 94.17% (`100.00%` / `85.17%`) | 0.9062 (`1.0000`) | 100.0% / 100.0% / 100.0% (33/33, 26/26, 32/32) | 0 / 0 |
| `k4 / k6 / k8_orthquota` (`m=10`) | 10 | 10 (`0+10`) | 90.49% / 91.62% / 91.99% (`100.00%` `col9`) | 0.9053–0.9056 (`1.0000`) | 100.0% / 100.0% / 100.0% (33/33, 26/26, 32/32) | 0 / 0 |
| `k3_orthquota` `legacy_msu` | 13 | 13 (`0+13`) | 95.05% (`100.00%` / `89.02%`) | 0.9240 (`1.0000`) | 100.0% / 100.0% / 100.0% (45/45, 35/35, 44/44) | n/a / 0 |
| `k3 / k6_density` (`d=0.15`, `m=10`) | 13 | 13 (`0+13`) | 93.10% / 92.86% (`100.00%` `col9`) | 0.8845 / 0.8814 (`1.0000`) | 100.0% / 94.7% / 97.9% (50/50, 36/38, 46/47) | 0 / 0 |

- **Key diagnostic**: Track 2 delineates the boundary between gene-order collinearity and sparse genetic-map clustering. Covered collinear chromosomes retain **`100.00%` purity and `1.0000` ARI** across all 14 configs, and `k2` achieves **100.0%** same-CAR agreement with Ostevik `BG`/`MC`/`AK` parsimony-certified adjacencies at `A_hel`/`A_ann_arg` (`A_pet_niv` 95.2%–100%, `A_pet` 92.7%–100%). However, `pancake coll`'s frozen WGDI DP minimum block score (100) filters out short translocated arms containing only 8–15 noisy genetic markers (`hot8_hit = 0/8`), contrasting sharply with Track 1's `hot8_hit = 8/8, col9_fp = 0` on real whole-genome assemblies and quantitatively defining PANCAKE's operating domain relative to map-specific clusterers like `syntR`.

## 6. Verification Status of the 6 Pipeline Improvement Targets (`8f491a2`)

1. **[Closed — `ffb9b1d` + P0 #3]** `orthology_quota` established as default multigenome filter with Tier-1a -> Tier-1b masking: preserves the ~10x rescue of *H. anomalus* (73.8k genes) while blocking ~29 Mya Heliantheae-WGD paralog leakage (`k8_oq` purity restored from `88.34%` during naive relaxation to **`95.93%`**).
2. **[Closed — P0 #2 `7d6636d` + `8f491a2`]** Rule 2b (`tight_cluster_minority_outlier`) automatically detects *H. debilis* (28 arm scaffolds) across all scales `k=4/6/8/12/16` without passing `--scaffold-genomes H_debilis`, yielding **100% bit-identical** default and explicit-scaffold outputs (`A_Hel` purity `95.93%`, signed recall `86.7%`, `m=200` reaching `89.7%` / `ARI 0.7705`).
3. **[Substantially improved — `ffb9b1d` + `8f491a2`]** High-scale stability improved across the board: `k12_orthquota` ARI rose from `0.6111 -> 0.7437` and `k16_orthquota` from `0.6632 -> 0.7262`; all 26 Track 1 configurations (`k=4..16`, `m=50..400`) achieve **`hot8 = 8/8, col9_fp = 0`**.
4. **[Closed — P0 #1 `cef6e99`]** `KaryotypeConfig.min_locus_columns` defaults automatically to `min(45, max(5, min_block_columns // 2))`, eliminating the hidden secondary filter on sparse Track 2 genetic maps.
5. **[Closed — P0 #2 `7d6636d`]** `pancake report evolution` exposes `--min-block-columns`, `--min-locus-columns`, `--scaffold-genomes`, and `--scaffold-auto-detect`, and `--root-node A_Hel` synchronizes `"color_frame_label": "A_Hel ancestor (n=32)"` (and `"A_Hel ancestor (n=41)"` for density).
6. **[Closed — Issue A `a746e5f`]** Occupied-endpoint conflict guards in `outgroup_recovery` eliminated the earlier recall drop when enabling `--outgroup-recovery` (`k8_oq` `CLSB+span` and `CLSB+span+rec` are identical at `86.7% / ARI 0.7347`).

## 7. Diagnostic Figures and Native HTML Reports

### 7.1 Track 1 Real-Assembly Cross-Threshold Stability and Hotspot Summary

![Track 1 real-assembly four-panel evaluation and threshold stability](figures/sunflower_ostevik2020_summary.png)

### 7.2 Track 2 5-Taxon Genetic-Map Stability and 8-vs-9 Translocation Hotspot Comparison

![Track 2 genetic-map stability and 8-vs-9 translocation hotspot comparison](figures/sunflower_ostevik5_stability.png)

### 7.3 Native Karyotype-Evolution Tree (Track 1 `k8_orthquota`, Focal Node `A_Hel`)

![PANCAKE sunflower karyotype evolution tree](figures/karyotype_tree_k8_orthquota.png)

### 7.4 Native `pancake report` HTML Triplets (9 Reports Total)

- **Track 1 protocol default (`k8_orthquota`, 496 families / 2,824 instances / plain fraction 85.06%)**:
  - [`html/sunflower_ostevik2020_orthquota_qc.html`](html/sunflower_ostevik2020_orthquota_qc.html) (`pancake report atlas`)
  - [`html/sunflower_ostevik2020_orthquota_evolution.html`](html/sunflower_ostevik2020_orthquota_evolution.html) (`pancake report evolution`)
  - [`html/sunflower_ostevik2020_orthquota_filmstrip.html`](html/sunflower_ostevik2020_orthquota_filmstrip.html) (`pancake report filmstrip`)
- **Track 1 density control (`k8_density`, 203 families / 814 instances / plain fraction 86.36%)**:
  - [`html/sunflower_ostevik2020_density_qc.html`](html/sunflower_ostevik2020_density_qc.html)
  - [`html/sunflower_ostevik2020_density_evolution.html`](html/sunflower_ostevik2020_density_evolution.html)
  - [`html/sunflower_ostevik2020_density_filmstrip.html`](html/sunflower_ostevik2020_density_filmstrip.html)
- **Track 2 exact 5-taxon genetic maps (`ostevik5 k3_orthquota`, 24 families / 109 instances)**:
  - [`html/sunflower_ostevik5_qc.html`](html/sunflower_ostevik5_qc.html)
  - [`html/sunflower_ostevik5_evolution.html`](html/sunflower_ostevik5_evolution.html)
  - [`html/sunflower_ostevik5_filmstrip.html`](html/sunflower_ostevik5_filmstrip.html)

## 8. Reproduction Commands

```bash
cd benchmarks/sunflower_ostevik2020
bash run.sh full   # End-to-end data prep, HargH1 splice annotation, 21+15 pairs coll, 17 multigenome, 40 evals, 9 HTMLs, figures
bash run.sh check  # Verify all deliverables, 0 graph mismatches, and core structural gates
```
