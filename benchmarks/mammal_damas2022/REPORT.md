# Deep Multi-Node Mammalian Ancestral Karyotype Independent Reproduction Benchmark (Damas et al. 2022)

> **Evaluation protocol and truth-channel isolation statement**: This benchmark strictly isolates reconstruction inputs from evaluation truth—PANCAKE consumes only GFF3/protein sequences from 34 public NCBI RefSeq/GenBank annotated genomes, the published phylogenetic tree (`inputs/tree.nwk`), and an empty ploidy table (`inputs/ploidy.tsv`, as crown amniotes underwent no subsequent WGD), and **never reads** any supplementary tables (Datasets S3–S12) of Damas et al. (2022). All evaluations strictly separate **(a) raw DESCHRAMBLER ancestral fragments (RACFs)** from **(b) cytogenetically curated complete chromosomes**, adhering to Hard Rule 7 (leave weak or tied evidence open; never force-close chromosome counts) and Hard Rule 8 (literal text labels for chromosomes and genes).

## 0. `c08fea3` Before-vs-After Upgrade Summary (+ Native Sparse `clade_hub`) and Post-`c08fea3` Unified Baseline

Re-running all 7 `multigenome` configurations, 14 full-node evaluations, and 6 native HTML reports on **`c08fea3`** (reusing 595 cached `.coll` pairs), plus adding the **P0 #4 native `plan_pairs(strategy="clade_hub")` + `pair_strategy="sparse"`** 34-genome run (archived in `results/eval_full_sparse_clade_hub_k8_orthquota_contiguous_clsb_span_rec.json` and `results/sparse_clade_hub_perf.json`), verified the following gains:

| Dimension / Metric (34-genome `k8_orthquota CLSB+span+rec`) | Pre-fix (595 pairs) | Post-fix (`c08fea3`, 595 pairs) | **`c08fea3` Native Sparse `clade_hub` (125 pairs)** | Key Upgrade |
|---|---:|---:|---:|---|
| **Species pairs / `multigenome` wall time / peak RSS** | `595` / `310.9 s` / `6.18 GiB` | `595` / `327.8 s` / `6.21 GiB` | **`125` (4.76x fewer) / `158.8 s` (2.06x faster) / `2.67 GiB` (2.33x lower RSS)** | **P0 #4** native `plan_pairs(clade_hub)` + `pair_strategy="sparse"` |
| **`aMAM` human gene placement retention** | `48.0%` (`9,368`) | **`59.0%` (`11,498`, +11.0 pp)** | **`59.5%` (`11,605`, +11.5 pp)** | **P0 #1** `large_panel_ref_scale` removes `N_refs>12` block drop |
| **`aPMT` CAR purity / orientation concordance (`Galeopterus` guard)** | `93.45%` / `93.8%` | **`99.7%` (+6.25 pp) / `98.1%`** | **`99.8%` (+6.35 pp) / `96.6%`** | **P0 #2** `extreme_scaffold_genomes=['Galeopterus_variegatus']` |
| **Two-leaf basal outgroup detection (`basal_outgroups`)** | `[]` (missed 2-leaf Sauropsida) | **`['Alligator_sinensis', 'Gallus_gallus']`** | **`['Alligator_sinensis', 'Gallus_gallus']`** | **Issue E** unified multi-leaf basal-outgroup detection |
| **`aMAM` / `aTHE` `wRACF` signed recall / CAR purity** | `45.2%` / `52.2%` (`92.4% / 92.5%`) | **`50.0%` / `57.4%`** (`92.7% / 92.9%`) | **`51.3%` / `58.4%`** (**`95.2% / 95.9%`**, `aMAM racfARI 0.621`) | Sparse `clade_hub` improves SNR while cutting cost |
| **`aEUT` / `aBOR` / `aEUA` signed recall (CAR purity)** | `74.7% / 76.5% / 77.8%` (`99.8%`) | **`78.2% / 82.7% / 82.7%`** (`99.9%`) | **`79.2% / 82.2% / 82.9%`** (`99.9%`) | **P0 #1 + Issue A** (1,515 occupancy conflicts blocked: `112` span + `1,403` rec) |
| **`aPRT` CARs / ARI / signed recall** | `29` / `0.925` / `90.8%` | `29` / **`0.984`** / **`92.0%`** | **`27`** / **`0.984`** / **`92.4%`** (`uRec 95.2%`) | Zero mismatches (`car_edge_mismatch == 0` across all 17 nodes) |
| **`report evolution --root-node aMAM` color-frame sync** | Fell back to `M. domestica (n=9)` | **`aMAM ancestor (n=73)`** (`dn`: `n=69`; refreshed HTML: **`n=50` / `n=45`**) | Auto-synced | **P0 #2** CLI color-frame auto-sync |

> **Reconciliation with refreshed tracked artifacts and frozen unified baseline**: Sections 3–5.1 below preserve the **pre-fix historical diagnostic tables** that originally established the scaling law and motivated P0 #1–#4. Subsequent post-`c08fea3` refreshes updated the tracked `results/eval_*.json`, `results/scored/scoreboard.tsv`, and `html/*_evolution.html`: under `full k8_orthquota CLSB+span+rec`, `aMAM CAR = 50`, `aMAM rARI = 0.6487`, `aEUT CAR = 27`, `aEUT ARI = 0.8916`, `aBOR ARI = 0.9722`, `aPRT CAR = 31`, `aPRT ARI = 0.9585`, and `color_frame = "aMAM ancestor (n=50)"`; under `full k8_density CLSB+span+rec`, `aMAM CAR = 45`, `aMAM rARI = 0.6796`, `aEUT CAR = 25`, `aEUT ARI = 0.9084`, `aBOR ARI = 0.9774`, `aPRT CAR = 28`, `aPRT ARI = 0.9354`, and `color_frame = "aMAM ancestor (n=45)"`; and in `results/scored/scoreboard.tsv`, `full_sparse_clade_hub_k8_oq` scores `RI_100 = 90.01` (`aMAM CAR = 49`, `aEUT CAR = 26`, `aEUT ARI = 0.920`, `aPRT ARI = 0.967`). For the authoritative frozen cross-benchmark baseline, see [`../results/cross_benchmark_report.json`](../results/cross_benchmark_report.json) (PANCAKE frozen default: `RI_100 = 89.95` [`89.99` with `outgroup_recovery`], `D2 = 21.64`, `D3 = 21.48`, `D4 = 18.14`, `D5 = 9.90`, `aEUT n_car = 26`, `aEUT ARI = 0.9060`, `msHSB signed_f1 = 0.7557`; AGORA `vertebrates`: `RI_100 = 80.70`, singleton-debiased `86.40`).

## 1. Research Question and Published Reference

- **Target paper**: Joana Damas, Marco Corbo, Jaebum Kim, ..., Harris A. Lewin (2022), *Evolution of the ancestral mammalian karyotype and syntenic regions*, *PNAS* 119(40):e2209139119, DOI: [10.1073/pnas.2209139119](https://doi.org/10.1073/pnas.2209139119) (`PMC9550189`).
- **Published panel and reference truth**: 32 extant mammals (covering all 19 eutherian orders, 3 marsupial orders, and Monotremata; 23 orders total) plus 2 sauropsid outgroups (chicken *Gallus gallus* and Chinese alligator *Alligator sinensis*), reconstructed using three reference genomes—human (`hg38`), cattle (`bosTau9`), and two-toed sloth (`mChoDid1`)—with whole-genome alignments and DESCHRAMBLER (300-kbp resolution) across 16 internal ancestral nodes, followed by manual curation into complete chromosomes (Table S1):
  - **Human lineage (8 nodes, Datasets S3 & S12)**: `aMAM` (177 Mya, 74 RACFs / 19+X), `aTHE` (159 Mya, 63 / 17+X), `aEUT` (106 Mya, 26 / 19+X), `aBOR` (97 Mya, 29 / 22+X), `aEUA` (90 Mya, 31 / 23+X), `aEUC` (82 Mya, 35 / 22+X), `aPMT` (76 Mya, 48 / 23+X), `aPRT` (7 Mya, 56 / 23+X).
  - **Cattle-lineage unique nodes (6 nodes, Dataset S4)**: `aLAU` (30 / 23+X), `aSCR` (29 / 24+X), `aFER` (29 / 23+X), `aCET` (37 / 24+X), `aCRU` (46 / 24+X), `aRUM` (35 / 29+X).
  - **Sloth-lineage unique nodes (2 nodes, Dataset S5)**: `aATL` (27 / 19+X), `aXEN` (54 / 24+X).
  - **Additional independent references**: Dataset S10 (1,215 conserved multispecies homologous synteny blocks >300 kbp, `msHSBs`), Datasets S7–S9 (dated evolutionary breakpoint regions [EBRs]: human 323, sloth 262, cattle 257), Table S6 (per-branch rearrangement counts and rates), Table 1 (11 ancestral chromosomes conserved 1:1 with single chicken chromosomes from amniotes to mammals), and Table S7 (classic mammalian/eutherian ancestral syntenic associations).
- **PANCAKE independent route**: Reference-free 34-genome all-pairs DIAMOND `blastp` (`-e 1e-5 -k 10 --sensitive`) + `pancake coll --impl power3 --repeat-number 10` (**595 pairs**, of which **148 pairs** are reused from `marsupial_deakin2013`, `avian_damas2018`, and `eutherian_kim2017` via `shared_vertebrates/`) -> frozen `backbone` multigenome model (`orthology_quota`, `density=0.5`, `d=0.25` deep-divergence sensitivity, `no-isolate-basal-outgroups`, and `n=8/16/25/34` scaling subsets) -> `contiguous` (CLSB + `-fd` outgroup spanning + `outgroup_recovery`) compared against `legacy_msu`.

## 2. 34-Genome Panel and Shared-Cache Alignment

Built in `shared_vertebrates/` from uniform NCBI RefSeq/GenBank annotations (25 chromosome-level + 9 scaffold-level assemblies; chromosome-level genomes map nuclear `assembled-molecule` entries via `assembly_report.txt` to literal text labels excluding MT and unplaced scaffolds; scaffold-level genomes retain scaffolds with `>=5` protein-coding genes; each locus selects its longest representative protein with same-strand overlap deduplication):

| Clade | Species Label (`panel_genomes.tsv`) | Paper Species / Order | NCBI Accession | Assembly Level | Sequences | Final Genes | Notes |
|---|---|---|---|---|---:|---:|---|
| Primates / Euarchonta | `Homo_sapiens` | Human (Primates) | `GCF_000001405.40` | Chromosome | 24 | 19,497 | GRCh38.p14 (same coords as SD03/S10/S12, 92.2%–99.3% mapped) |
| Primates / Euarchonta | `Pan_troglodytes` | Chimpanzee (Primates) | `GCF_028858775.2` | Chromosome | 25 | 21,782 | Shared with `eutherian_kim2017` |
| Primates / Euarchonta | `Galeopterus_variegatus` | Colugo (Dermoptera) | `GCF_000696425.1` | Scaffold | 1,169 | 11,197 | Most fragmented draft in panel (see Section 5.2) |
| Primates / Euarchonta | `Tupaia_tana` | Large tree shrew (Scandentia) | `GCA_026018925.2` | Chromosome | 30 | 19,873 | Same VGP chromosome-level assembly as paper |
| Glires | `Oryctolagus_cuniculus` | European rabbit (Lagomorpha) | `GCF_051225735.1` | Chromosome | 23 | 21,617 | Modern chromosome-level RefSeq |
| Glires | `Mus_musculus` | House mouse (Rodentia) | `GCF_000001635.27` | Chromosome | 21 | 21,664 | GRCm39, shared with `eutherian` |
| Glires | `Rattus_norvegicus` | Norway rat (Rodentia) | `GCF_036323735.1` | Chromosome | 22 | 22,555 | GRCr8, shared with `eutherian` |
| Laurasiatheria (Artiodactyla) | `Bos_taurus` | Cattle (Artiodactyla) | `GCF_002263795.3` | Chromosome | 31 | 20,890 | ARS-UCD2.0, shared with `eutherian` |
| Laurasiatheria (Artiodactyla) | `Capra_hircus` | Goat (Artiodactyla) | `GCF_001704415.2` | Chromosome | 29 | 18,820 | ARS1.2, shared with `eutherian` |
| Laurasiatheria (Artiodactyla) | `Monodon_monoceros` | Narwhal (Artiodactyla) | `GCA_005190385.4` | Chromosome | 23 | 17,747 | VGP chromosome-level |
| Laurasiatheria (Artiodactyla) | `Sus_scrofa` | Pig (Artiodactyla) | `GCF_054392235.1` | Chromosome | 20 | 20,931 | Shared with `eutherian` |
| Laurasiatheria (Ferae) | `Canis_lupus_familiaris` | Dog (Carnivora) | `GCF_011100685.1` | Chromosome | 39 | 20,205 | Shared with `eutherian` |
| Laurasiatheria (Ferae) | `Felis_catus` | Cat (Carnivora) | `GCF_018350175.1` | Chromosome | 19 | 19,799 | Fca126 chromosome-level |
| Laurasiatheria (Ferae) | `Manis_pentadactyla` | Tree pangolin (Pholidota) | `GCF_030020395.1` | Chromosome | 21 | 20,275 | Same-order substitute (`mPhaTri1` lacks NCBI annotation) |
| Laurasiatheria (Perissodactyla/Chiroptera) | `Equus_caballus` | Horse (Perissodactyla) | `GCF_041296265.1` | Chromosome | 32 | 21,043 | TB-T2T, shared with `eutherian` |
| Laurasiatheria (Perissodactyla/Chiroptera) | `Ceratotherium_simum` | White rhino (Perissodactyla) | `GCF_057802395.1` | Chromosome | 42 | 20,402 | Shared with `eutherian` |
| Laurasiatheria (Perissodactyla/Chiroptera) | `Rhinolophus_ferrumequinum` | Horseshoe bat (Chiroptera) | `GCF_004115265.2` | Chromosome | 28 | 18,536 | Same VGP chromosome-level assembly as paper |
| Laurasiatheria (Eulipotyphla) | `Sorex_araneus` | European shrew (Eulipotyphla) | `GCF_027595985.1` | Chromosome | 12 | 20,369 | VGP chromosome-level, shared with `eutherian` |
| Laurasiatheria (Eulipotyphla) | `Condylura_cristata` | Star-nosed mole (Eulipotyphla) | `GCF_000260355.1` | Scaffold | 81 | 17,505 | Same `ConCri1.0` assembly as paper |
| Atlantogenata (Xenarthra) | `Choloepus_didactylus` | Two-toed sloth (Pilosa) | `GCF_015220235.1` | Chromosome | 29 | 21,885 | Same `mChoDid1.pri` assembly as paper |
| Atlantogenata (Xenarthra) | `Dasypus_novemcinctus` | 3-banded armadillo (Cingulata) | `GCF_030445035.2` | Chromosome | 33 | 21,067 | Same-order substitute (`mTolMat1` lacks NCBI annotation) |
| Atlantogenata (Afrotheria) | `Loxodonta_africana` | African elephant (Proboscidea) | `GCF_030014295.1` | Chromosome | 29 | 21,685 | VGP chromosome-level, shared with `eutherian` |
| Atlantogenata (Afrotheria) | `Trichechus_manatus` | Manatee (Sirenia) | `GCF_000243295.1` | Scaffold | 311 | 18,562 | Shared with `eutherian` |
| Atlantogenata (Afrotheria) | `Heterohyrax_brucei` | Rock hyrax (Hyracoidea) | `GCA_028571685.1` | Chromosome | 28 | 19,022 | Same-order substitute (`mProCap1` lacks NCBI annotation) |
| Atlantogenata (Afrotheria) | `Orycteropus_afer` | Aardvark (Tubulidentata) | `GCF_000298275.1` | Scaffold | 567 | 17,871 | RefSeq annotated build |
| Atlantogenata (Afrotheria) | `Elephantulus_edwardii` | Elephant shrew (Macroscelidea) | `GCF_000299155.1` | Scaffold | 422 | 19,665 | Same `EleEdw1.0` assembly as paper |
| Atlantogenata (Afrotheria) | `Echinops_telfairi` | Tenrec (Afrosoricida) | `GCF_000313985.2` | Scaffold | 132 | 19,475 | Same `ASM31398v2` assembly, shared with `eutherian` |
| Marsupialia | `Monodelphis_domestica` | Opossum (Didelphimorphia) | `GCF_027887165.2` | Chromosome | 10 | 20,894 | Shared across all 4 vertebrate benchmarks |
| Marsupialia | `Sarcophilus_harrisii` | Tasmanian devil (Dasyuromorphia) | `GCF_902635505.1` | Chromosome | 8 | 19,671 | Shared with `marsupial` |
| Marsupialia | `Phascolarctos_cinereus` | Koala (Diprotodontia) | `GCF_003287225.1` | Scaffold | 10 | 19,330 | Same `phaCin_HiC` (10 chromosome-scale scaffolds) |
| Marsupialia | `Vombatus_ursinus` | Wombat (Diprotodontia) | `GCF_900497805.2` | Scaffold | 292 | 20,209 | RefSeq annotated build |
| Monotremata | `Ornithorhynchus_anatinus` | Platypus (Monotremata) | `GCF_004115215.2` | Chromosome | 31 | 17,587 | Same `mOrnAna1.pri.v4`, shared with `marsupial` |
| Sauropsida Outgroup | `Gallus_gallus` | Chicken (Galliformes) | `GCF_016699485.2` | Chromosome | 41 | 17,446 | GRCg7b, shared across all 4 vertebrate benchmarks |
| Sauropsida Outgroup | `Alligator_sinensis` | Chinese alligator (Crocodilia) | `GCF_000455745.1` | Scaffold | 994 | 17,077 | Shared with `avian` |

- **Chained coordinate-mapping audit (`parse_paper_tables.py`)**: Composing Dataset S12 (8 layers of pairwise linear orthologous maps from `aPRT<->Human` back to `aMAM<->aTHE`) with Dataset S3 (365 human-referenced RACF intervals) maps `Homo_sapiens.bed` (19,497 genes) directly to exact `(anc_chr, anc_pos, cumulative_ori, racf_id)` tuples across all 8 ancestors: coverage increases from **92.2% (`17,974` genes)** at `aMAM` to `aTHE 95.9%`, `aEUT 97.8%`, `aBOR 98.5%`, `aEUA 98.8%`, `aEUC 99.0%`, `aPMT 99.1%`, and `aPRT 99.3%`, with 100% exact RACF attribution.

## 3. Pre-Fix Historical Multi-Configuration Matrix (14 Configurations and Ablations)

> **Historical snapshot note**: Tables in Sections 3–5.1 record the **pre-fix diagnostic run** that preceded `c08fea3` and subsequent scoring refreshes. For post-fix (`c08fea3`), native sparse `clade_hub`, and current refreshed metrics (`aMAM CAR = 50/45`, `aEUT CAR = 27/25`, `aEUT ARI = 0.892/0.908`, `aBOR ARI = 0.972/0.977`), see Section 0 above, [`README.md`](README.md), `results/eval_*.json`, and `results/scored/scoreboard.tsv`.

### 3.1 14-Configuration Overview (`aMAM`, `aEUT`, `aBOR`, and Compute Footprint)

| Config (`multigenome` x route) | Genomes | Macroblocks | `aMAM` Human Gene Ret. | 25-Chr Purity | `aMAM` CARs (`177 Ma`, paper `74/20`) | `aMAM` CAR Pur. / ARI / RACF-ARI / Signed Rec. | `aEUT` CARs (`106 Ma`, paper `26/20`) | `aEUT` CAR Pur. / ARI / Signed Rec. | `aBOR` CARs (`97 Ma`, paper `29/23`) / ARI | `mg` Time / Peak RSS |
|---|---:|---:|---:|---:|---:|---|---:|---|---|---|
| **`full k8_orthquota` `CLSB+span+rec` (primary)** | 34 | 337 | 48.0% | 98.85% | 51 (`28+23`) | 92.4% / 0.461 / 0.601 / **40.7%** | 34 (`26+8`) | **99.8%** / **0.870** / **74.7%** | 33 / **0.918** | 310.9 s / 6.18 GiB |
| `full k8_orthquota` `CLSB+span` | 34 | 337 | 48.0% | 98.85% | 56 (`27+29`) | 93.0% / 0.443 / 0.594 / 35.8% | 35 (`26+9`) | 99.8% / 0.862 / 73.5% | 33 / 0.918 | 310.9 s / 6.18 GiB |
| `full k8_orthquota` `no-span` (no outgroup spanning) | 34 | 337 | 48.0% | 98.85% | 71 (`22+49`) | 94.2% / 0.364 / 0.521 / **23.5%** | 37 (`26+11`) | 99.8% / 0.830 / 72.3% | 35 / 0.886 | 310.9 s / 6.18 GiB |
| `full k8_orthquota` `no-CLSB` (no block merging) | 34 | 562 | 32.6% | **99.91%** | 58 (`16+42`) | 94.4% / 0.412 / 0.540 / 18.3% | 31 (`22+9`) | 99.9% / 0.842 / 75.4% | 31 / 0.870 | 310.9 s / 6.18 GiB |
| `full k8_orthquota` `CLSB+span+rec (m=200)` | 34 | 323 | 46.5% | 99.24% | 55 (`28+27`) | 93.4% / 0.445 / 0.608 / 38.1% | 40 (`27+13`) | 99.9% / 0.809 / 72.4% | 40 / 0.849 | 310.9 s / 6.18 GiB |
| `full k8_orthquota` `legacy_msu` | 34 | 274 | **12.0%** | 99.82% | 33 | 98.7% / 0.626 / 0.677 / n/a | 24 | 100.0% / 0.827 / n/a | 23 / 0.851 | 310.9 s / 6.18 GiB |
| **`full k8_density (d=0.5)` `CLSB+span+rec`** | 34 | 339 | **50.8%** | 98.83% | 57 (`34+23`) | **95.2%** / 0.441 / **0.664** / 33.3% | 37 (`27+10`) | **99.8%** / 0.820 / 73.7% | 35 / 0.888 | 289.1 s / 6.11 GiB |
| `full k8_density (d=0.5)` `CLSB+span` | 34 | 339 | 50.8% | 98.83% | 64 (`33+31`) | 95.6% / 0.420 / 0.657 / 32.2% | 39 (`27+12`) | 99.4% / 0.811 / 70.5% | 37 / 0.879 | 289.1 s / 6.11 GiB |
| `full k8_density (d=0.5)` `legacy_msu` | 34 | 285 | **12.6%** | 99.85% | 36 | 99.2% / 0.622 / 0.682 / n/a | 27 | 100.0% / 0.813 / n/a | 25 / 0.854 | 289.1 s / 6.11 GiB |
| `full k8_orthquota (d=0.25)` `CLSB+span+rec` | 34 | 337 | 48.5% | 98.72% | 57 (`30+27`) | 91.5% / 0.411 / 0.591 / 32.1% | 35 (`26+9`) | 98.9% / 0.798 / **77.7%** | 33 / 0.818 | 324.6 s / 6.19 GiB |
| `full k8_orthquota (noiso)` `CLSB+span+rec` | 34 | 343 | 49.1% | 98.73% | 56 (`30+26`) | 93.4% / 0.423 / 0.601 / 31.8% | 39 (`29+10`) | 99.3% / **0.731** / 63.2% | 38 / **0.785** | 311.4 s / 6.14 GiB |
| `n8` subset (36 pairs) `k8_oq CLSB+span+rec` | 8 | 138 | **71.5%** | 94.70% | 49 (`22+27`) | 90.2% / 0.418 / 0.621 / 32.0% | 39 (`24+15`) | 99.0% / 0.794 / 63.2% | 46 / 0.825 | **22.0 s** / **0.74 GiB** |
| `n16` subset (136 pairs) `k8_oq CLSB+span+rec` | 16 | 242 | 65.7% | 97.66% | 57 (`30+27`) | 93.1% / **0.470** / 0.635 / **41.0%** | 42 (`28+14`) | 99.2% / 0.823 / 63.8% | 44 / 0.867 | **68.2 s** / **1.79 GiB** |
| `n24_chr` chr-only subset (25 species / 325 pairs) | 25 | 324 | 55.5% | 98.79% | 56 (`35+21`) | 93.8% / 0.425 / 0.618 / 36.0% | 34 (`25+9`) | 96.5% / 0.827 / **76.9%** | 32 / 0.874 | **189.7 s** / **4.20 GiB** |

> All 12 `contiguous` configurations achieved `car_edge_mismatch == 0` and `n_ambiguous == 0` across all ancestral nodes.

### 3.2 Per-Node Comparison Across All 17 Ancestral Nodes (`k8_orthquota` vs. `k8_density`, `CLSB+span+rec`, Pre-Fix Snapshot)

| Ancestral Node | Divergence (Mya) | Paper Raw RACFs (Human/Cattle/Sloth) | Paper Curated Chrs (Human/Cattle/Sloth) | `k8_oq` CARs (`major+frag`) | `k8_dn` CARs (`major+frag`) | `k8_oq` Block / CAR Purity | `k8_oq` Curated ARI / RACF ARI | `k8_oq` Signed / Unsigned Rec. (`wRACF` signed) | `k8_oq` Same-Anc-Chr Prec. / Ori. Conc. |
|---|---:|---|---|---:|---:|---:|---:|---:|---:|
| `Amniota` | 319 | — | — | 51 (`28+23`) | 58 (`34+24`) | — | — | — | — |
| **`aMAM`** | 177 | 74 / 41 / 64 | 20 / 18 / 20 | 51 (`28+23`) | 57 (`34+23`) | 97.48% / 92.37% | 0.4606 / **0.6010** | 33/81 (40.7%) / 42/81 (51.8%) (`45.2%`) | 90.0% / 78.6% |
| **`aTHE`** | 159 | 63 / 39 / 60 | 18 / 18 / 18 | 43 (`27+16`) | 51 (`34+17`) | 98.04% / 92.50% | 0.5464 / **0.6984** | 38/83 (45.8%) / 49/83 (59.0%) (`52.2%`) | 89.7% / 77.5% |
| **`aEUT`** | 106 | 26 / 32 / 25 | 20 / 20 / 20 | 34 (`26+8`) | 37 (`27+10`) | **99.83% / 99.83%** | **0.8697 / 0.8746** | 62/83 (**74.7%**) / 68/83 (**81.9%**) (`75.6%`) | **100.0%** / **91.2%** |
| **`aBOR`** | 97 | 29 / 28 / — | 23 / 23 / — | 33 (`25+8`) | 35 (`26+9`) | **99.83% / 99.83%** | **0.9182 / 0.9124** | 62/81 (**76.5%**) / 69/81 (**85.2%**) (`77.5%`) | **100.0%** / 89.9% |
| **`aEUA`** | 90 | 31 / — / — | 24 / — / — | 34 (`25+9`) | 32 (`25+7`) | **99.83% / 99.83%** | **0.8983 / 0.8966** | 63/81 (**77.8%**) / 69/81 (**85.2%**) (`78.5%`) | **100.0%** / **91.3%** |
| **`aEUC`** | 82 | 35 / — / — | 23 / — / — | 34 (`24+10`) | 34 (`24+10`) | **99.83% / 99.83%** | **0.9060 / 0.8977** | 62/79 (**78.5%**) / 67/79 (**84.8%**) (`79.5%`) | **100.0%** / **92.5%** |
| **`aPMT`** | 76 | 48 / — / — | 24 / — / — | 30 (`22+8`) | 30 (`22+8`) | 99.83% / 93.45% | 0.8438 / 0.8549 | 61/77 (**79.2%**) / 65/77 (**84.4%**) (`81.7%`) | 95.7% / **93.8%** |
| **`aPRT`** | 7 | 56 / — / — | 24 / — / — | 29 (`22+7`) | 28 (`22+6`) | **99.83% / 99.78%** | **0.9250 / 0.9252** | 69/76 (**90.8%**) / 69/76 (**90.8%**) (`91.7%`) | **100.0%** / **100.0%** |
| `aATL` | 101 | — / — / 27 | — / — / 20 | 33 (`24+9`) | 34 (`27+7`) | — | — | — | — |
| `aXEN` | 66 | — / — / 54 | — / — / 25 | 32 (`26+6`) | 34 (`27+7`) | — | — | — | — |
| `aLAU` | 90 | — / 30 / — | — / 24 / — | 34 (`24+10`) | 35 (`26+9`) | — | — | — | — |
| `aSCR` | 79 | — / 29 / — | — / 25 / — | 32 (`23+9`) | 35 (`26+9`) | — | — | — | — |
| `aFER` | 78 | — / 29 / — | — / 24 / — | 31 (`23+8`) | 32 (`26+6`) | — | — | — | — |
| `aCET` | 62 | — / 37 / — | — / 25 / — | 31 (`25+6`) | 33 (`28+5`) | — | — | — | — |
| `aCRU` | 56 | — / 46 / — | — / 25 / — | 33 (`25+8`) | 38 (`26+12`) | — | — | — | — |
| `aRUM` | 25 | — / 35 / — | — / 30 / — | 35 (`26+9`) | 39 (`27+12`) | — | — | — | — |

- Under the `k8_density` control, crown-eutherian signed recall and shallow-node ARI are slightly higher (`aBOR` signed `78.5%` / unsigned `86.0%`; `aEUA` signed `82.6%` / unsigned `89.1%` / ARI `0.9079`; `aPRT` signed **`92.0%`** / unsigned **`93.2%`** / ARI **`0.9685`**), and deep `aMAM`/`aTHE` same-ancestral-chromosome edge precision rises to **96.2% / 96.7%** with raw RACF ARI **0.6637 / 0.7113**. Conversely, `k8_orthquota` leads in deep `aMAM`/`aTHE` signed recall and orientation concordance (`40.7% / 78.6%` vs. `33.3% / 63.8%`) as well as `aEUT`/`aBOR` ARI (`0.870 / 0.918` vs. `0.820 / 0.888`).

## 4. 320-Mya Deep Evolutionary Fidelity, `msHSB` Integrity, and Lineage Rate Checks

### 4.1 Macroblock Purity Across 25 Chromosome-Level Extant Vertebrates (Weighted Mean 98.85%, Pre-Fix Snapshot)

Per-species chromosomal purity of `aMAM` macroblocks under primary `k8_orthquota`:
- **Ultra-high-purity eutherians (>99%)**: Cat `Felis_catus` **100.00%** (102/102 pure blocks), African elephant `Loxodonta_africana` **99.89%**, narwhal `Monodon_monoceros` **99.86%** (`k8_dn`: **100.00%**), human `Homo_sapiens` **99.83%**, chimpanzee `Pan_troglodytes` **99.82%**, white rhino `Ceratotherium_simum` **99.76%**, horse `Equus_caballus` **99.69%**, cattle `Bos_taurus` **99.53%**, horseshoe bat `Rhinolophus_ferrumequinum` **99.49%**, two-toed sloth `Choloepus_didactylus` **99.45%**, pig `Sus_scrofa` **99.42%**, nine-banded armadillo `Dasypus_novemcinctus` **99.42%**, pangolin `Manis_pentadactyla` **99.34%**, rabbit `Oryctolagus_cuniculus` **99.33%**, rock hyrax `Heterohyrax_brucei` **99.27%**, and goat `Capra_hircus` **99.23%**.
- **High-rearrangement lineages and deep outgroups**: Rat `98.67%`, mouse `98.26%`, large tree shrew `98.15%`, European shrew `96.76%`, dog `95.69%` (`2n=78` fragmented karyotype); marsupials Tasmanian devil `Sarcophilus_harrisii` **99.74%** and opossum `Monodelphis_domestica` **99.70%**; 319-Mya outgroup chicken `Gallus_gallus` **96.27%** (84/90 pure blocks); and 177-Mya monotreme platypus `Ornithorhynchus_anatinus` **92.07%** (77/101 pure blocks, affected by the 5xXY sex-chromosome chain and microchromosome micro-rearrangements).

### 4.2 320-Mya Conserved Amniote Chromosomes (Table 1), `msHSBs` (SD10), and Classic Syntenies (Table S7)

1. **Near-zero breakage across Dataset S10 mammalian conserved `msHSBs` (1,215 blocks)**: Among the **453** `msHSBs` containing `>=2` placed `aMAM` human genes, **99.78% (452/453)** remain intact within a single PANCAKE macroblock and **100.00% (453/453)** fall within a single `aMAM` CAR (`k8_density`: `99.58%` single-block / `100.00%` single-CAR; `d=0.25`: `99.78% / 100.00%`).
2. **Table 1's 11 single-chicken-chromosome conserved amniote chromosomes (320 Mya -> 177 Mya)**: Primary `aMAM` detects **10/11** (median single-CAR cohesion **92.69%**, mean **78.64%**):
   - **5 preserved at 100.0% in a single CAR**: `MAM9 = GGA11` (`aMAM_C11`, 158 chicken genes), `MAM11 = GGA12` (`aMAM_C24`, 90 genes), `MAM12 = GGA13` (`aMAM_C38`, 28 genes), `MAM16 = GGA17` (`aMAM_C31`, 167 genes), `MAM17 = GGA19` (`aMAM_C15`, 176 genes).
   - **High cohesion / arm-level splits**: `MAM7 = GGA6` (`85.38%`, 2 CARs), `MAMX = GGA4` (`55.33%`, 4 CARs, reflecting the `GGA4 = 4p[MAMX]+4q[MAM3]` avian fusion), `MAM14 = GGA15` (`50.0%`, 2 CARs), `MAM15 = GGA14` (`50.0%`, 3 CARs), `MAM8 = GGA5` (`45.69%`, 3 CARs).
   - **Sole omission**: Ultra-small microchromosome `MAM19 = GGA32` (`0.12 Mbp` in chicken, below `min_block_columns=120`).
3. **Table S7 classic mammalian/eutherian ancestral associations**: Primary `k8_orthquota` recovers `4/9` at `aBOR` (`HSA 4-8`, `12-22`, `14-15`, `7-16`), and `k8_density` complementarily recovers `HSA 3-21` (union **5/9**), while `HSA 16-19` (dense ZNF tandem-repeat cluster), `10-12`, `1-6`, and `5-18` remain open under Hard Rule 7 rather than being force-closed.

### 4.3 Three-Lineage Evolutionary Rearrangement Rates vs. Damas 2022 Table S6

| Lineage | Spearman $\rho$ (Event Count vs. Paper EBRs) | Spearman $\rho$ (Events/My vs. Paper EBR/My) | Key Biological Features Reproduced |
|---|---:|---:|---|
| **Cattle lineage** (9 direct branches, `k8_oq`) | **0.8481** | **0.7333** | Accurately reproduces the `aEUT->aBOR` rate trough (paper `1 EBR / 0.11/My` vs. PANCAKE `1 event / 0.111/My`), the `aTHE->aEUT` surge (`23` events = `16 fusions + 7 fissions`), and the ruminant `aCRU->aRUM` lineage peak (paper `112 EBRs` vs. PANCAKE **`50` events = `24 fusions + 26 fissions`**) |
| **Sloth lineage** (5 branches, `k8_oq`) | **0.9000** | -0.1000 | Accurately orders `aTHE->aEUT` (23) > `aMAM->aTHE` (9) > `aXEN->Sloth` (8) > `aEUT->aATL` (7) > `aATL->aXEN` (5); rate ranking is noisy on the short `aEUT->aATL` (5 My) branch |
| **Human lineage** (8 branches, `k8_oq`) | **0.5714** | 0.4551 | Captures the `aTHE->aEUT` peak (`23`) and `aEUT->aBOR` trough (`1`), whereas pre-fix `aEUC->aPMT` was inflated to `21` events by the 1,169-scaffold colugo draft (resolved by P0 #2), and intrachromosomal inversions on `aMAM->aTHE` and `aPMT->aPRT` were undercounted by pre-fix `events.py` |

## 5. Scaling Measurements and Closure of 7 Pipeline Limitations

### 5.1 Empirical Scaling Curve (`n = 8 -> 16 -> 25 -> 34` Genomes, Pre-Fix Baseline)

| Panel | Genomes $N$ | All-Pairs Count | Total `coll` Blocks | `multigenome` Wall Time | `multigenome` Peak RSS | Macroblocks | `aMAM` Human Gene Ret. | `aBOR` ARI / Signed Rec. |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `n8` | 8 | 36 | 6,909 | **21.97 s** | **0.74 GiB** | 138 | **71.5%** (13,951) | 0.825 / 57.5% |
| `n16` | 16 | 136 | 25,723 | **68.16 s** | **1.79 GiB** | 242 | 65.7% (12,807) | 0.867 / 66.7% |
| `n24_chr` (chr-only) | 25 | 325 | 58,034 | **189.65 s** | **4.20 GiB** | 324 | 55.5% (10,829) | 0.874 / **79.4%** |
| `full` (complete Damas panel) | 34 | 595 | 121,604 | **310.94 s** | **6.18 GiB** | 337 | **48.0%** (9,368) | **0.918** / 76.5% |

- **Computational scaling conclusion**: `pancake coll` (447 uncached pairs in **263.0 s / 4.4 min**) and `multigenome` (34 genomes / 121,604 blocks in **310.9 s / 5.2 min**, peak RSS **6.18 GiB**; empirical scaling time $\propto N^{1.84}$, memory $\propto N^{1.47}$) perform efficiently; the dominant end-to-end bottleneck is upstream $O(N^2)$ all-pairs DIAMOND `blastp --sensitive` (415 uncached mammalian proteomes took **71.9 min** on 20 threads, >88% of total runtime), directly motivating sparse `clade_hub` pairing.

### 5.2 Closure Verification of the 7 Pipeline Limitations (`c08fea3`)

1. **[Substantially closed — P0 #1 `cef6e99`] +11.0 pp gene retention gain on the 34-genome panel**: `large_panel_ref_scale` raises `aMAM` human gene retention from `48.0%` to **`59.0%`** (`clade_hub`: **`59.5%`**, `n25`: `55.5% -> 65.0%`, `n16`: `65.7% -> 69.1%`), increases `aEUT/aBOR/aEUA` signed recall by +3.5–6.2 pp, and lifts `aPRT` ARI to **`0.984`**.
2. **[Closed — P0 #4 `37926fa`] Native sparse `plan_pairs(clade_hub)` breaks the $O(N^2)$ bottleneck**: Compresses 34 genomes from 595 to **125 pairs (4.76x reduction)**, speeds up `multigenome` **2.06x** (`327.8 s -> 158.8 s`), halves peak RSS (`6.21 -> 2.67 GiB`), and matches or exceeds all-pairs accuracy (`aMAM` retention `59.5%`, CAR purity `95.2%`, `racfARI 0.621`, `aEUT` signed recall `79.2%`, `aPRT` CAR=27 / ARI `0.984`; `RI_100 = 90.01`).
3. **[Closed — Issue E `af7d0ce`] Two-leaf `Sauropsida` basal outgroup correctly recognized in `contiguous`**: `basal_outgroups` consistently resolves `['Alligator_sinensis', 'Gallus_gallus']`.
4. **[Closed — P0 #2 `7d6636d`] Extreme-scaffold protection for `Galeopterus_variegatus` eliminates `aPMT` contamination**: Automatic tagging `extreme_scaffold_genomes=['Galeopterus_variegatus']` raises `aPMT` CAR purity from `93.45%` to **`99.7%`** (sparse: **`99.8%`**) and orientation concordance to **`98.1%`**.
5. **[Partially improved — Issue A `a746e5f` + Issue D `1ba9abd`]**: Blocks 1,515 extremity-occupancy conflicts (`112` spanning + `1,403` outgroup_recovery) and adds 1-break terminal and satellite micro-inversions to `events.py`; extreme 177-Mya microchromosome `MAM19 = GGA32` (0.12 Mb) remains bounded by upstream coding-gene count.
6. **[Closed — Issue G `c08fea3`] `legacy_msu` large-panel guardrail**: Emits `legacy_msu_large_n_warning` when `N=34 >= 15`.
7. **[Closed — P0 #2 `7d6636d`] `report evolution --root-node aMAM` color-frame sync**: Outputs `"color_frame": "aMAM ancestor (n=73)"` / `"aMAM ancestor (n=69)"` at `c08fea3`, and `"aMAM ancestor (n=50)"` / `"aMAM ancestor (n=45)"` in the current refreshed HTML reports.

## 6. Diagnostic Figures and Native HTML Reports

### 6.1 Four-Panel Multi-Dimensional Evaluation Summary

![Damas 2022 34-genome independent reproduction four-panel summary](figures/mammal_damas2022_summary.png)

### 6.2 Native Karyotype-Evolution Tree (`k8_orthquota`, 34 Genomes)

![PANCAKE 34-genome mammalian karyotype-evolution tree](figures/karyotype_tree_k8_orthquota.png)

### 6.3 Native `pancake report` HTML Triplets

- **Primary protocol (`full k8_orthquota`; `1,172` families / `27,421` instances / plain fraction `98.79%` per tracked QC summary)**:
  - [`html/mammal_damas2022_orthquota_qc.html`](html/mammal_damas2022_orthquota_qc.html) (`pancake report atlas`)
  - [`html/mammal_damas2022_orthquota_evolution.html`](html/mammal_damas2022_orthquota_evolution.html) (`pancake report evolution`, root node `aMAM`)
  - [`html/mammal_damas2022_orthquota_filmstrip.html`](html/mammal_damas2022_orthquota_filmstrip.html) (`pancake report filmstrip`)
- **Density-filter control (`full k8_density`; `1,171` families / `27,016` instances / plain fraction `98.69%` per tracked QC summary)**:
  - [`html/mammal_damas2022_density_qc.html`](html/mammal_damas2022_density_qc.html)
  - [`html/mammal_damas2022_density_evolution.html`](html/mammal_damas2022_density_evolution.html)
  - [`html/mammal_damas2022_density_filmstrip.html`](html/mammal_damas2022_density_filmstrip.html)

## 7. Reproduction Commands

```bash
cd benchmarks/mammal_damas2022
bash run.sh full   # End-to-end download, prep, 595 BLAST+coll pairs, 7 multigenome runs, 14 evals, HTML, figures, scoring, and external runs
bash run.sh check  # Verify 34 genomes / 595 pairs, 0 graph mismatches across all 17 nodes, and all report artifacts
```
