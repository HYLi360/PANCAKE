# Avian Ancestral Karyotype and Microchromosome / Fragmented-Assembly Stress Benchmark (Damas et al. 2018)

> **Evaluation protocol and truth-channel isolation statement**: This benchmark strictly isolates reconstruction inputs from evaluation truth—PANCAKE consumes only raw GFF3/protein sequences from 20 RefSeq genomes, the published species tree (`inputs/tree.nwk`), and an empty ploidy table (`inputs/ploidy.tsv`, as crown birds lack subsequent WGD), and **never reads** Damas et al. (2018) DESCHRAMBLER outputs, RACF coordinates, or Evolution Highway anchors. The independent structural reference combines a standardized RefSeq 1:1 gene-symbol ortholog set (12,639 1:1 orthologs, 740 independent synteny markers, and 607–643 multi-branch parsimony-certified directed adjacencies on the full panel; up to 646 across subsets) with Tables 1, 2, S9, S12, and Fig. 3 of Damas et al. (2018). All analyses strictly adhere to Hard Rule 7 (open evidence; never force-close chromosome counts) and Hard Rule 8 (literal text labels for chromosomes and genes).

## 0. `c08fea3` Before-vs-After Upgrade Summary and Post-`c08fea3` Unified Baseline

Re-running all 7 `multigenome` configurations, 26 structural evaluations, 6 native HTML reports, and figures on the `c08fea3` engine (reusing the 210 cached `.coll` pairs) validated **P0 #1 (relative-coverage microchromosome rescue + auto-coupled `min_locus_columns`)**, **P0 #2 (composite automatic scaffold detection + CLI color-frame synchronization)**, and **Issue G (`legacy_msu` large-panel warning)**:

| Dimension / Metric | Pre-fix | Post-fix (`c08fea3` checkpoint) | Key Upgrade |
|---|---:|---:|---|
| **`Full-20 k8_oq m=120` (protocol default) Overall ARI (`Macro / Micro`)** | `0.9991` (`0.9988 / 1.0000`) | **`1.0000` (`1.0000 / 1.0000`)** | **P0 #1** relative-coverage microchromosome rescue without macrochromosome fragmentation |
| **`Full-20 k8_oq m=120` VGP novel microchromosome recovery** | `2/11` | **`5/11` (all intact single CARs)** (`m=60`: **`6/11`**) | **P0 #1** `is_small_chr_block` relative-coverage rescue (no need to lower default `m=120`) |
| **`Full-20 k4_oq m=30` Overall ARI / `AVI` CARs** | `0.9260` / `43` | **`0.9911`** (`Macro 0.9887`) / **`36`** | **P0 #1** auto-coupled `min_locus_columns` and large-panel scaling |
| **`Chrom-12 k8_oq m=120` ARI / VGP microchromosomes** | `0.9521` / `2/11` | **`0.9989`** / **`5/11`** | P0 #1 full microchromosome retention with zero macrochromosome degradation |
| **`Damas-70%` 70%-scaffold stress test `auto` detection rate** | **Failed: `6/8 TP, 2 FN`** (missed `Haliaeetus`/`Manacus`) | **`8/8 TP, 0 FN, 0 FP` (100% bit-identical to `explicit`)** | **P0 #2** composite 3-signal `_detect_scaffold_genomes` |
| **`Damas-70%` `auto` macroblocks / `AVI` CARs / Overall ARI / VGP micro** | `211` / `60` / **`0.7404`** / `4/11` | **`55`** / **`40`** / **`0.8981` (+0.158)** / **`7/11`** (`Micro ARI 1.0000`) | **P0 #2 + P0 #1** resolves high-scaffold collapse |
| **`report evolution --root-node AVI` color-frame sync** | Wrongly printed `A. carolinensis (n=16)` | **`AVI ancestor (n=34)`** (synced on both `Full-20` and `Chrom-12`) | **P0 #2** CLI color-frame sync and flag forwarding |
| **`legacy_msu` large-panel (`N=20 >= 15`) explicit warning** | Silently emitted low-retention output | Triggers `UserWarning: legacy_msu_large_n_warning` | **Issue G** large-panel structural guardrail |

> **Reconciliation with refreshed tracked artifacts and frozen unified baseline**: Sections 3–5 below preserve the **pre-fix historical diagnostic tables** that originally exposed the microchromosome-retention funnel and the 70%-scaffold detection failure. Subsequent post-`c08fea3` refreshes updated the tracked `results/eval_*.json` and `results/scored/scoreboard.tsv` (e.g., `Full-20 k8_oq m=120`: `AVI CAR = 34 [7 major + 27 single-block]`, `ARI = 1.0000`, `Macro/Micro purity = 99.40% / 100.00%`, `5/11` VGP microchromosomes; `Damas-70% auto == explicit`: `63` blocks, `AVI CAR = 41 [9+32]`, `ARI = 0.8989`, `Micro ARI = 1.0000`, `7/11` VGP microchromosomes; `Full-20 k4_oq m=30`: `AVI CAR = 37`, `ARI = 0.929`). For the authoritative frozen cross-benchmark baseline, see [`../results/cross_benchmark_report.json`](../results/cross_benchmark_report.json) (PANCAKE frozen default: `RI_100 = 94.77`, `D2 = 24.95`, `D3 = 21.08`, `D4 = 19.50`, `D5 = 9.97`, `n_car = 34`, `AVI ARI = 1.0000`, `signed_f1 = 0.7115`; AGORA `vertebrates`: `RI_100 = 90.22`, singleton-debiased `91.00`) and [`../results/d3_channel_split.json`](../results/d3_channel_split.json) (`d3_uses_parsimony_certified = false`).

## 1. Research Question and Published Reference

- **Target paper**: Joana Damas, Jaebum Kim, Marta Farré, Darren K. Griffin, Denis M. Larkin (2018), *Reconstruction of avian ancestral karyotypes reveals differences in the evolutionary history of macro- and microchromosomes*, *Genome Biology* 19:155, DOI: [10.1186/s13059-018-1544-8](https://doi.org/10.1186/s13059-018-1544-8) (`PMCID: PMC6173868`).
- **Published method and findings**: Using DESCHRAMBLER (100-kbp minimum syntenic fragments [SFs] referenced to zebra finch *Taeniopygia guttata* across 27 avian genomes—only 7 chromosome-level and 20 scaffold-level—plus 4 amniote outgroups), the authors reconstructed 14 avian internal nodes (`AVI` -> `ETF`) along the Jarvis et al. (2014) TENT tree. Raw DESCHRAMBLER produced **46–89 RACFs** (`AVI=79, NEO=54, NEA=56, EUF=46, PSI=65, PAE=64, PAR=50, ETF=51`), which were manually bridged using outgroups and neighboring ancestors into **27 autosomes + Z (`AVI/NEO/NEA..TEL`: `1–28, 4A, Z`, lacking `16, 25`)** and **28 autosomes + Z (`EUF..ETF`: `AVI1` split into `1 + 1A`)**. Key conclusions: (i) the `AVI -> zebra finch` backbone underwent only one interchromosomal fission (`AVI1 -> 1 + 1A` on `TEL -> EUF`); (ii) macrochromosomes (`AVI1–14+Z`) began intrachromosomal rearrangement by `NEO`/`NEA`, whereas microchromosomes (`AVI15–27`) remained stable until `PSI` (55 Mya) before bursting in passerines (`PAE/PAR`); and (iii) `AVI17, 19, 22` remained intact across ~92 MY at all ancestral nodes.
- **Dual stress-test objectives of this benchmark**:
  1. **15-fold macro-/microchromosome gene-count stress test**: Modern VGP avian assemblies contain 39–41 nuclear chromosomes spanning macrochromosomes (444–1,340 genes), Damas microchromosomes (174–397 genes), and VGP ultra-micro/dot chromosomes unassembled in 2018 (`chr16, 25, 29–37`, 70–322 genes). Sweeping `min_block_columns` (`120/60/30/15`), `min_locus_columns` (`45` vs. `10`), `scale` (`k8` vs. `k4`), and `orthology_quota` vs. `density=0.5` quantifies per-chromosome retention, purity, adjacency recall, and CAR fragmentation.
  2. **Fragmented scaffold-assembly stress test and `scaffold_auto_detect` boundary diagnosis**: Four nested panels (zero extra BLAST, fully reusing 210 cached `.coll` pairs)—`Chrom-12` (0% scaffold), `Full-20` (44% scaffold ingroup), `HighScaff-15` (58% scaffold ingroup), and `Damas-70%` (70% scaffold ingroup, replicating the paper's 20/27 scaffold ratio)—compare `scaffold_auto_detect=True`, `explicit`, and `disabled` side by side.

## 2. 20-Genome Panel Construction and Shared Vertebrate Cache

All 20 species match Damas 2018 Table S1 and use current NCBI RefSeq annotated assemblies (the 7 scaffold-level birds and Chinese alligator retain the exact scaffold-level assemblies from the paper, while the remaining genomes use chromosome-level assemblies with microchromosome coverage). Six cross-benchmark vertebrates (`Gallus_gallus`, `Monodelphis_domestica`, `Alligator_sinensis`, `Taeniopygia_guttata`, `Chrysemys_picta`, `Anolis_carolinensis`) are stored in `$PANCAKE_DATA_ROOT/shared_vertebrates/` for zero duplicate computation across 21 shared pairs; the 14 avian-specific genomes reside in `$PANCAKE_DATA_ROOT/avian_damas2018/` (~3.7 GB external storage; ~40 MB tracked reports and figures in the repository).

| Label | Common Name | Clade | Assembly Level | Paper Accession | RefSeq Accession | Sequences | Deduplicated Genes | Cache Domain |
|---|---|---|---|---|---|---:|---:|---|
| `Struthio_camelus` | Ostrich | Palaeognathae | Chromosome | `GCA_000698965.1` | `GCF_040807025.1` | 41 | 17,015 | avian |
| `Gallus_gallus` | Chicken | Galloanserae | Chromosome | `GCA_000002315.2` | `GCF_016699485.2` | 41 | 17,446 | shared |
| `Meleagris_gallopavo` | Turkey | Galloanserae | Chromosome | `GCA_000146605.1` | `GCF_905368555.1` | 36 | 16,158 | avian |
| `Anas_platyrhynchos` | Pekin duck | Galloanserae | Chromosome | `GCA_000355885.1` | `GCF_047663525.1` | 41 | 17,242 | avian |
| `Columba_livia` | Rock pigeon | Columbiformes | Chromosome | `GCA_001887795.1` | `GCF_036013475.1` | 41 | 16,063 | avian |
| `Charadrius_vociferus` | Killdeer | Charadriiformes | **Scaffold (N50 3.7M)** | `GCA_000708025.2` | `GCF_000708025.1` | 511 | 13,356 | avian |
| `Aptenodytes_forsteri` | Emperor penguin | Aequornithes | **Scaffold (N50 5.1M)** | `GCA_000699145.1` | `GCF_000699145.1` | 409 | 13,886 | avian |
| `Egretta_garzetta` | Little egret | Aequornithes | **Scaffold (N50 3.1M)** | `GCA_000687185.1` | `GCF_000687185.1` | 568 | 13,073 | avian |
| `Haliaeetus_leucocephalus` | Bald eagle | Accipitriformes | **Scaffold (N50 9.1M)** | `GCA_000737465.1` | `GCF_000737465.1` | 246 | 14,609 | avian |
| `Falco_peregrinus` | Peregrine falcon (`2n=50`) | Falconiformes | Chromosome | `GCA_001887755.1` | `GCF_023634155.1` | 23 | 15,481 | avian |
| `Melopsittacus_undulatus` | Budgerigar (`2n=58`) | Psittaciformes | Chromosome | `GCA_000238935.1` | `GCF_012275295.1` | 32 | 15,583 | avian |
| `Manacus_vitellinus` | Golden-collared manakin | Suboscine | **Scaffold (N50 17.9M)** | `GCA_000692015.2` | `GCF_001715985.3` | 156 | 13,656 | avian |
| `Ficedula_albicollis` | Collared flycatcher | Passeriformes | Chromosome (`FicAlb1.5`) | `GCA_000247815.2` | `GCF_000247815.1` | 33 | 13,913 | avian |
| `Corvus_brachyrhynchos` | American crow | Passeriformes | **Scaffold (N50 7.0M)** | `GCA_000691975.1` | `GCF_000691975.1` | 303 | 13,968 | avian |
| `Geospiza_fortis` | Medium ground finch | Passeriformes | **Scaffold (N50 5.3M)** | `GCA_000277835.1` | `GCF_000277835.1` | 359 | 13,492 | avian |
| `Taeniopygia_guttata` | Zebra finch (reference) | Passeriformes | Chromosome (`bTaeGut7`) | `GCA_000151805.2` | `GCF_048771995.1` | 41 | 16,425 | shared |
| `Alligator_sinensis` | Chinese alligator | Outgroup (Crocodilia) | **Scaffold (N50 2.2M)** | `GCA_000455745.1` | `GCF_000455745.1` | 994 | 17,077 | shared |
| `Chrysemys_picta` | Painted turtle | Outgroup (Testudines) | Chromosome | `GCA_000241765.2` | `GCF_011386835.1` | 25 | 22,938 | shared |
| `Anolis_carolinensis` | Green anole | Outgroup (Squamata) | Chromosome (`+12 micro`) | `GCA_000090745.2` | `GCF_035594765.1` | 20 | 19,424 | shared |
| `Monodelphis_domestica` | Gray short-tailed opossum | Outgroup (Marsupialia) | Chromosome | `GCF_000002295.2` | `GCF_027887165.2` | 10 | 20,894 | shared |

- **Key data-engineering details**:
  1. In `Anolis_carolinensis` (`rAnoCar3.1.pri`), 12 squamate microchromosomes (3.5–41.2 Mbp, containing 4,510 protein-coding genes) are labeled `unplaced-scaffold` in RefSeq `assembly_report.txt`; retaining scaffolds `>=2 Mbp` in `prepare_panel.py` restores anole from `8 seqs / 14,914 genes` to `20 seqs / 19,424 genes`, preserving diapsid outgroup homology for avian microchromosomes.
  2. In `Ficedula_albicollis` (`FicAlb1.5`), `LGE22`, `LG34`, and `LG35` are annotated as `Linkage Group` in RefSeq and are explicitly included to recover all 33 nuclear chromosomes.
  3. All 210 DIAMOND blastp runs (`-e 1e-5 -k 10 --sensitive`, 2,204.9 s) and `pancake coll --impl power3 --repeat-number 10` runs (115.0 s, yielding 44,277 raw collinearity blocks) completed with zero failures; the 7 `multigenome` backbone runs took 29.4–62.3 s each.

## 3. Pre-Fix Historical 26-Configuration Matrix (`AVI` Ancestral Node)

> **Historical snapshot note**: Tables in Sections 3–5 record the **pre-fix diagnostic run** that directly revealed the microchromosome retention bottleneck and the `Damas-70%` scaffold-detector threshold bug. For post-fix (`c08fea3`) and current refreshed scores across the full matrix, see Section 0 above, [`README.md`](README.md), `results/eval_*.json`, and `results/scored/scoreboard.tsv`.

| Configuration (Panel x `multigenome` x `contiguous`) | Macroblocks | `AVI` CARs (`major+frag`) | Macro Recov. (`intact/10`, ret.) | Damas Micro (`intact/18`, ret.) | VGP New Micro (`/11`, ret.) | Macro Purity | Micro Purity | Overall ARI (`Macro / Micro`) | `AVI` Signed Adj. | `AVI` Unsigned Adj. | Graph Mismatch |
|---|---:|---|---|---|---|---:|---:|---|---|---|---|
| **`Full-20` `k8_oq` `m=120` `CLSB+span+rec` (default)** | 68 | **31 (`8+23`)** | **10/10** (`10`, 77.9%) | **18/18** (`18`, 81.3%) | 2/11 (59.1%) | **99.94%** | **100.00%** | **0.9991** (`0.9988/1.0000`) | 6/10 (60.0%) | 8/9 (**88.9%**) | 0 |
| `Full-20` `k8_oq` `m=120` `CLSB+span` (no-rec) | 68 | 32 (`8+24`) | 10/10 (`9`, 77.9%) | 18/18 (`18`, 81.3%) | 2/11 (59.1%) | 99.94% | 100.00% | 0.9921 (`0.9899/1.0000`) | 6/10 (60.0%) | 8/9 (88.9%) | 0 |
| `Full-20` `k8_oq` `m=60` (`loc=20`) `rec` | 73 | 41 (`12+29`) | 10/10 (`7`, 81.8%) | 18/18 (`18`, 82.2%) | **4/11** (64.0%) | 99.95% | 100.00% | 0.9312 (`0.9120/1.0000`) | 10/20 (50.0%) | 11/18 (61.1%) | 0 |
| **`Full-20` `k8_oq` `m=30` (`loc=10`) `rec`** | 73 | 42 (`13+29`) | 10/10 (`6`, 82.8%) | 18/18 (`18`, 82.4%) | **4/11** (64.0%) | 99.95% | 100.00% | 0.9208 (`0.8989/1.0000`) | 15/24 (62.5%) | 15/23 (65.2%) | 0 |
| `Full-20` `k8_oq` `m=15` (`loc=10`) `rec` | 73 | 42 (`13+29`) | 10/10 (`6`, 82.8%) | 18/18 (`18`, 82.4%) | 4/11 (64.0%) | 99.95% | 100.00% | 0.9208 (`0.8989/1.0000`) | 15/24 (62.5%) | 15/23 (65.2%) | 0 |
| `Full-20` `k8_oq` **`m=30, loc=45`** (hidden 2nd gate ablation) | 73 | **31 (`8+23`)** | 10/10 (`10`, 78.3%) | 18/18 (`18`, 81.3%) | **2/11** (59.1%) | 99.94% | 100.00% | **0.9991** (`0.9988/1.0000`) | 6/10 (60.0%) | 8/9 (88.9%) | 0 |
| `Full-20` `k8_oq` `m=30` `no-span` | 73 | 44 (`12+32`) | 10/10 (`7`, 82.8%) | 18/18 (`18`, 82.4%) | 4/11 (64.0%) | 99.95% | 100.00% | 0.9241 (`0.9031/1.0000`) | 13/24 (54.2%) | 14/23 (60.9%) | 0 |
| `Full-20` `k8_oq` `m=30` `no-CLSB` | 112 | 42 (`14+28`) | 10/10 (`6`, 82.3%) | 18/18 (`18`, 82.4%) | 4/11 (64.0%) | 99.98% | 100.00% | 0.9202 (`0.8979/1.0000`) | 23/42 (54.8%) | 24/41 (58.5%) | 0 |
| `Full-20` `k8_oq` `m=30` `scaff=explicit` | 73 | 42 (`13+29`) | 10/10 (`6`, 82.8%) | 18/18 (`18`, 82.4%) | 4/11 (64.0%) | 99.95% | 100.00% | 0.9208 (`0.8989/1.0000`) | 15/24 (62.5%) | 15/23 (65.2%) | 0 |
| **`Full-20` `k8_oq` `m=30` `scaff=disabled`** | **419** | **53 (`45+8`)** | 10/10 (`5`, 82.8%) | 18/18 (**`15`**, 82.0%) | 2/11 (59.1%) | 99.98% | 100.00% | **0.7333** (`0.6641/0.9735`) | 220/254 (86.6%) | 222/257 (86.4%) | 0 |
| `Full-20` `k8_oq` `legacy_msu` | 257 | 34 (`8+26`) | 10/10 (`7`, **14.3%**) | 18/18 (`16`, **18.0%**) | 1/11 (**3.8%**) | 100.00% | 100.00% | 0.9738 (`0.9758/0.9596`) | n/a | 3/4 (75.0%) | n/a |
| `Full-20` `k8_density` `m=120` `rec` | 66 | 32 (`8+24`) | 10/10 (`8`, 78.0%) | 18/18 (`18`, 77.9%) | 2/11 (25.8%) | 99.43% | 100.00% | 0.9465 (`0.9320/1.0000`) | 5/10 (50.0%) | 9/10 (90.0%) | 0 |
| `Full-20` `k8_density` `m=30` `rec` | 79 | 36 (`15+21`) | 10/10 (`7`, 81.6%) | 18/18 (`18`, 80.3%) | 3/11 (51.3%) | 99.84% | 100.00% | 0.8412 (`0.7984/0.9958`) | 21/30 (70.0%) | 25/30 (83.3%) | 0 |
| **`Full-20` `k4_oq` `m=120` `rec`** | 68 | 32 (`7+25`) | 10/10 (`9`, **87.2%**) | 18/18 (`18`, **90.6%**) | 2/11 (60.7%) | 99.36% | 100.00% | 0.9613 (`0.9502/1.0000`) | **7/8 (87.5%)** | 8/9 (88.9%) | 0 |
| **`Full-20` `k4_oq` `m=30` `rec`** | 85 | 43 (`13+30`) | 10/10 (`8`, **91.1%**) | 18/18 (`18`, **91.6%**) | **5/11 (65.6%)** | 99.94% | 100.00% | 0.9260 (`0.9056/0.9998`) | 18/24 (75.0%) | 19/26 (73.1%) | 0 |
| `Full-20` `k4_oq` `m=15` `rec` | 92 | 42 (`14+28`) | 10/10 (`8`, 91.1%) | 18/18 (`18`, 91.6%) | **5/11** (65.6%) | 99.49% | 100.00% | 0.9277 (`0.9078/0.9998`) | 19/26 (73.1%) | 20/27 (74.1%) | 0 |
| `Full-20` `k4_density` `m=30` `rec` | 77 | 38 (`13+25`) | 10/10 (`6`, 89.9%) | 18/18 (`18`, 90.8%) | 3/11 (56.7%) | 99.84% | 99.98% | 0.8150 (`0.7624/1.0000`) | **21/24 (87.5%)** | **22/24 (91.7%)** | 0 |
| `Chrom-12` `k8_oq` `m=120` `rec` (chr-only) | 58 | 33 (`8+25`) | 10/10 (`9`, 87.3%) | 18/18 (`18`, 88.4%) | 2/11 (57.3%) | 99.62% | 100.00% | 0.9521 (`0.9387/1.0000`) | 5/7 (71.4%) | 5/8 (62.5%) | 0 |
| `Chrom-12` `k8_oq` `m=30` `rec` (chr-only) | 66 | 40 (`10+30`) | 10/10 (`9`, 90.2%) | 18/18 (`18`, 88.6%) | 3/11 (60.4%) | 99.66% | 100.00% | 0.9471 (`0.9329/1.0000`) | 11/23 (47.8%) | 12/19 (63.2%) | 0 |
| `Chrom-12` `k4_oq` `m=30` `rec` (chr-only) | 76 | 41 (`12+29`) | 10/10 (`8`, **94.0%**) | 18/18 (`18`, **94.1%**) | **5/11 (67.3%)** | 99.29% | 100.00% | 0.9329 (`0.9145/1.0000`) | 11/23 (47.8%) | 12/19 (63.2%) | 0 |
| `Chrom-12` `k4_oq` `m=15` `rec` (chr-only) | 79 | 41 (`12+29`) | 10/10 (`8`, 94.1%) | 18/18 (`18`, 94.1%) | **5/11** (67.3%) | 99.31% | 100.00% | 0.9327 (`0.9142/1.0000`) | 12/24 (50.0%) | 13/20 (65.0%) | 0 |
| `HighScaff-15` `k8_oq` `m=30` `auto` (58% scaff) | 72 | 42 (`12+30`) | 10/10 (`7`, 87.3%) | 18/18 (`18`, 86.7%) | 3/8 (82.4%) | 99.90% | 99.90% | 0.8192 (`0.7695/0.9994`) | 17/25 (68.0%) | 19/25 (76.0%) | 0 |
| `HighScaff-15` `k8_oq` `m=30` `explicit` | 72 | 42 (`12+30`) | 10/10 (`7`, 87.3%) | 18/18 (`18`, 86.7%) | 3/8 (82.4%) | 99.90% | 99.90% | 0.8192 (`0.7695/0.9994`) | 17/25 (68.0%) | 19/25 (76.0%) | 0 |
| `HighScaff-15` `k8_oq` `m=30` `disabled` | **384** | 47 (`42+5`) | 10/10 (`6`, 87.4%) | 18/18 (`16`, 88.0%) | 2/8 (82.9%) | 100.00% | 99.90% | 0.8898 (`0.8637/0.9809`) | 188/241 (78.0%) | 194/238 (81.5%) | 0 |
| **`Damas-70%` `k8_oq` `m=30` `auto` (pre-fix failure)** | **211** | **60 (`45+15`)** | 10/10 (`5`, 82.8%) | 18/18 (`15`, 82.4%) | 4/11 (64.0%) | 99.95% | 100.00% | **0.7404** (`0.6789/0.9572`) | 79/113 (69.9%) | 86/111 (77.5%) | 0 |
| **`Damas-70%` `k8_oq` `m=30` `explicit` (pre-fix control)** | **73** | **45 (`9+36`)** | 10/10 (`6`, 82.8%) | 18/18 (**`18`**, 82.4%) | 4/11 (64.0%) | 99.94% | 100.00% | **0.8328** (`0.7853/1.0000`) | 13/25 (52.0%) | 14/22 (63.6%) | 0 |

### 3.1 Per-Node Breakdown Across 12 Damas 2018 Backbone Nodes and 3 Clade Nodes (Pre-Fix Snapshot)

| Ancestral Node | Paper RACFs / Curated Chrs | `Full-20 m=120` CARs (`major+frag`) | `m=120` Overall ARI (`Macro / Micro`) | `m=120` Signed / Unsigned Adj. | `m=120` Intra-Block Ori. Conc. | `Full-20 m=30` CARs | `m=30` Overall ARI | `m=30` Signed Adj. |
|---|---|---|---|---:|---:|---|---:|---:|
| **`AVI`** (Avian) | 79 / 28 | **31 (`8+23`)** | **0.9991** (`0.9988/1.0000`) | 6/10 (60.0%) / 8/9 (**88.9%**) | 73.3% | 42 (`13+29`) | 0.9208 | 15/24 (62.5%) |
| **`NEO`** (Neognathae) | 54 / 28 | **31 (`8+23`)** | **0.9991** (`0.9988/1.0000`) | 7/10 (70.0%) / 8/10 (80.0%) | 73.4% | 39 (`11+28`) | 0.9334 | 19/25 (76.0%) |
| **`NEA`** (Neoaves) | 56 / 28 | **30 (`8+22`)** | **0.9991** (`0.9988/1.0000`) | 8/11 (72.7%) / 9/11 (81.8%) | 73.6% | 37 (`10+27`) | 0.8291 | 20/28 (71.4%) |
| **`TAG`** | 75 / 28 | **30 (`8+22`)** | **0.9991** (`0.9988/1.0000`) | 8/11 (72.7%) / 9/11 (81.8%) | 73.3% | 36 (`11+25`) | 0.8310 | **21/25 (84.0%)** |
| **`TAE`** | 68 / 28 | **30 (`8+22`)** | **0.9991** (`0.9988/1.0000`) | 8/11 (72.7%) / 9/11 (81.8%) | 73.1% | 37 (`11+26`) | 0.8192 | 20/25 (80.0%) |
| **`TEL`** (Telluraves) | 53 / 28 | **30 (`8+22`)** | **0.9991** (`0.9988/1.0000`) | 8/11 (72.7%) / 9/11 (81.8%) | 72.8% | 36 (`11+25`) | 0.8310 | **21/25 (84.0%)** |
| **`EUF`** (Eufalconimorphae) | 46 / **29** | **31 (`8+23`)** | **0.9989** (`0.9985/1.0000`) | 8/11 (72.7%) / 9/11 (81.8%) | 72.9% | 38 (`11+27`) | 0.9097 | 19/25 (76.0%) |
| **`PSI`** (Psittacopasserae) | 65 / 29 | 33 (`8+25`) | 0.9838 (`0.9787/1.0000`) | 7/10 (70.0%) / 7/10 (70.0%) | 73.2% | 39 (`11+28`) | 0.9082 | 15/22 (68.2%) |
| **`PAE`** (Passeriformes) | 64 / 29 | 32 (`9+23`) | 0.9845 (`0.9796/1.0000`) | **9/12 (75.0%)** / 10/12 (83.3%) | 71.5% | 37 (`12+25`) | 0.9112 | 13/25 (52.0%) |
| **`PAR`** (Passeri) | 50 / 29 | 33 (`8+25`) | 0.9789 (`0.9722/1.0000`) | 7/13 (53.8%) / 8/11 (72.7%) | 70.3% | 37 (`11+26`) | 0.9217 | 14/29 (48.3%) |
| **`PPA`** | 54 / 29 | 35 (`7+28`) | 0.9417 (`0.9227/1.0000`) | 6/13 (46.2%) / 7/10 (70.0%) | 69.8% | 42 (`12+30`) | 0.8763 | 13/29 (44.8%) |
| **`ETF`** | 51 / 29 | 35 (`7+28`) | 0.9417 (`0.9227/1.0000`) | 7/14 (50.0%) / 8/11 (72.7%) | 69.5% | 42 (`10+32`) | 0.8790 | 13/29 (44.8%) |
| `Galloanserae` | — | 32 (`8+24`) | 0.9815 (`0.9762/1.0000`) | 8/11 (72.7%) / 9/11 (81.8%) | 73.3% | 44 (`10+34`) | 0.9535 | 17/24 (70.8%) |
| `Galliformes` | — | 32 (`8+24`) | 0.9910 (`0.9884/1.0000`) | 7/12 (58.3%) / 8/10 (80.0%) | 72.5% | 36 (`10+26`) | 0.9822 | 20/38 (52.6%) |
| `Aequornithes` | — | 30 (`8+22`) | 0.9991 (`0.9988/1.0000`) | 5/8 (62.5%) / 6/7 (85.7%) | 69.6% | 39 (`11+28`) | 0.8232 | 12/15 (80.0%) |

- **Per-species block purity across the 9 chromosome-level birds (`Full-20 m=120`, pre-fix snapshot)**: `Gallus_gallus` **100.00%**, `Anas_platyrhynchos` **100.00%**, `Columba_livia` **100.00%**, `Falco_peregrinus` **100.00%**, `Melopsittacus_undulatus` **100.00%**, `Ficedula_albicollis` **100.00%**, `Struthio_camelus` **99.94%**, `Taeniopygia_guttata` **99.93%**, and `Meleagris_gallopavo` **99.84%**.
- **Mild decline in signed adjacency recall along `PAE -> PAR -> PPA -> ETF` (75% -> 46–50%)**: Closely mirrors Damas 2018 Table S9, where `PAE -> PAR` (3.58 EBRs/MY) and `ETF -> zebra finch` (4.65 EBRs/MY) represent passerine micro-rearrangement bursts; moreover, the `PAR/PPA/ETF` subtree includes three scaffold-level passerines (`Manacus`, `Corvus`, `Geospiza`), causing local inversion extremity-degree conflicts that PANCAKE leaves open under Hard Rule 7.

## 4. Macrochromosome vs. Microchromosome Diagnostics (Three-Stage Attrition Funnel)

### 4.1 Performance on All 28 Damas Ancestral Chromosomes (`AVI1–28, 4A, Z`)

Under default `Full-20 k8_oq m=120` (pre-fix snapshot; post-fix raises both macro and micro ARI to `1.0000`):
- **10/10 macrochromosomes (`AVI1–9, Z`)**: All recovered as intact single CARs, Macro ARI = **0.9988** (post-fix `1.0000`), purity **99.94%** (post-fix `99.40%`), 1:1 ortholog retention **77.9%** (rising to **87.2%–91.1%** under `k4_oq`, and **94.1%** on chromosome-only `Chrom-12 k4_oq`).
- **18/18 Damas microchromosomes (`AVI4A, 10–28`, including all 7/7 `<5 Mbp` ultra-microchromosomes `21, 22, 23, 24, 26, 27, 28`)**: All recovered as intact single CARs (100% `intact_single_car`), Micro ARI = **1.0000**, purity **100.00%**, gene retention **81.3%** (`k4_oq`: **91.6%**, `Chrom-12 k4_oq`: **94.1%**). Even the smallest chromosomes `AVI22` (2.03 Mbp, 187 genes) and `AVI24` (4.57 Mbp, 174 genes) retain 103–124 orthologs in exact single CARs.

### 4.2 Three-Stage Attrition Funnel for the 11 Modern VGP Ultra-Micro / Dot Chromosomes (`chr16, 25, 29–37`)

Tracking all 11 novel VGP zebra finch (`bTaeGut7.mat`) microchromosomes from `BED -> coll -> multigenome (atoms) -> contiguous (m=120 / m=30 / k4 m=30)` (pre-fix baseline; P0 #1 subsequently rescued `chr30`, `chr35`, and `chr36` directly at `m=120`, reaching `5/11` at `m=120`, `6/11` at `m=60`, and `7/11` on `Damas-70%`) pinpoints three distinct attrition gates:

| VGP Chromosome | `Tgu` BED Genes | 1:1 Symbol Orthologs | `coll` Hits (Gga/Sca/Apl/Cli) | `atoms_k8` Genes | Pre-fix `m=120` | Pre-fix `m=30 (loc=10)` | Pre-fix `k4 m=30` | True Attrition Gate |
|---|---:|---:|---|---:|---|---|---|---|
| **`chr25`** | 322 | 174 | 162 / 185 / 177 / 191 | 188 | **Intact single CAR** | **Intact single CAR** | **Intact single CAR** | None (independently recovered beyond Damas 2018) |
| **`chr29`** | 228 | 161 | 145 / 163 / 157 / 132 | 142 | **Intact single CAR** | **Intact single CAR** | **Intact single CAR** | None (independently recovered beyond Damas 2018) |
| **`chr30`** | 179 | 37 | 43 / 54 / 16 / 38 | 9 | Dropped (`min_block_cols`) | **Intact single CAR** | **Intact single CAR** | **Gate 3**: `m=120` + `loc=45` dual threshold (rescued by P0 #1) |
| **`chr36`** | 77 | 16 | 0 / 26 / 27 / 0 | 27 | Dropped (`min_block_cols`) | **Intact single CAR** | **Intact single CAR** | **Gate 3**: `m=120` + `loc=45` dual threshold (rescued by P0 #1) |
| **`chr35`** | 126 | 12 | 0 / 33 / 47 / 0 | 26 | Dropped | Dropped | **Intact single CAR** | **Gate 2**: `scale=8` cutoff (rescued by `k4` and P0 #1) |
| **`chr31`** | 231 | 8 | 0 / **73** / 0 / 0 | 48 | Dropped | Dropped | Dropped | **Gate 2/3**: assembled in few species + `partial_signature_min_fraction=0.5` |
| **`chr34`** | 103 | 26 | 23 / **51** / 15 / 0 | **0** | Dropped | Dropped | Dropped | **Gate 2**: dropped in `multigenome` despite 15–51 `coll` hits in 3 species |
| `chr16` (MHC) | 70 | 7 | 0 / 0 / 16 / 0 | 0 | Dropped | Dropped | Dropped | **Gate 1**: high MHC polymorphism / tandem repeats break `coll` |
| `chr32/33/37` | 85–168 | 1–5 | 0 / 0 / 0 / 0 | 0 | Dropped | Dropped | Dropped | **Gate 1**: extreme-GC dot chromosomes lack cross-species annotations |

## 5. Fragmented-Assembly Ablation and Core Avian Evolutionary Landmark Verification

### 5.1 Four-Panel Fragmentation Comparison and Pre-Fix 70% `scaffold_auto_detect` Failure

1. **Protected regime (`Full-20` 44% scaffold vs. `Chrom-12` 0% scaffold)**: On `Full-20`, `scaffold_auto_detect=True` accurately isolates all 8 scaffold assemblies (7 scaffold birds + Chinese alligator) while retaining all 11 chromosome-level non-basal genomes as references (**100% bit-identical** to `explicit`: pre-fix `blk=73, CAR=42, ARI=0.9208`; post-fix `results/eval_full_k8_oq_m30_rec.json` == `eval_full_k8_oq_m30_scaff_explicit.json`, `CAR=43`). Crucially, **once scaffold genomes are isolated, adding 7 fragmented birds and Chinese alligator does not contaminate conserved CARs (99.94%/100.00% purity) and improves ancestral accuracy** (`m=120` `AVI` ARI rises from `Chrom-12`'s `0.9521` to `0.9991` pre-fix, and `0.9989` to `1.0000` post-fix; `m=30` signed adjacency recall rises from `47.8%` to `62.5%`).
2. **Protection disabled (`Full-20 disabled`)**: Allowing the 7 scaffold birds into the reference set inflates macroblocks **5.7x (`73 -> 419`)**, drops intact macrochromosomes to `5/10` and intact microchromosomes from `18/18` to `15/18`, and collapses overall ARI to **0.7333** (Macro ARI `0.6641`).
3. **Pre-fix failure at Damas 2018's 70% scaffold fraction (`Damas-70%`)**: When the ingroup contains only 3 chromosome-level birds (ostrich, chicken, zebra finch) plus 7 scaffold birds (**70% scaffold**, mirroring the paper's 20/27 = 74% ratio), the pre-fix heuristic `base_l95 = sorted_l95[len(sorted_l95) // 3]` in `pancake/ancestral/contiguous.py` pushed the baseline quantile into the scaffold tier, inflating `frag_thresh` so that **`Haliaeetus_leucocephalus` (246 scaffolds) and `Manacus_vitellinus` (156 scaffolds) were missed and leaked into `ref_genomes`** (`TP=6/8, FN=2`). That inflated macroblocks **2.9x (`73 -> 211`)**, raised `AVI` CARs to **60** (vs. **45** under `explicit`), and dropped overall ARI from **0.8328 to 0.7404** and Micro ARI from **1.0000 to 0.9572**. This failure was completely resolved by **P0 #2** (Section 0 and Section 6).

### 5.2 Independent Audit of Core Damas et al. (2018) Evolutionary Events (`Full-20 k8_oq m=120`)

| Published Evolutionary Event | Expected Branch and Biological State | PANCAKE Independent Reconstruction | Verdict |
|---|---|---|---|
| **1. `AVI1 -> 1 + 1A` fission** | Unique backbone interchromosomal event on `TEL -> EUF` | `chr1 (731)` and `chr1A (631)` are 100% merged in `C01` across `AVI/NEO/NEA/TEL`; `TEL -> EUF` natively calls the **sole event `fission(B02\|B46)`**; `EUF..ETF` remain split | **100% exact** (note: `m=30` shifts timing earlier to `NEO -> NEA`) |
| **2. Chicken `AVI4 + AVI4A` fusion** | `Galliformes -> Gallus_gallus` lineage-specific fusion | `4 (421)` and `4A (207)` remain strictly separated in `AVI/NEO/Galloanserae/Galliformes`; `Galliformes -> Gallus_gallus` natively calls **`fusion(B09\|B16)`** into `chr4` | **100% exact** |
| **3. Turkey `AVI2` fission** | `Galliformes -> Meleagris_gallopavo` lineage-specific fission | Intact single CAR across `AVI/NEO/Galliformes` (907 genes); split in turkey into `chr3 (499)` + `chr6 (408)` (native `fission(B05\|B34)`) | **100% exact** |
| **4. Peregrine falcon (`2n=50`) fusions** | Extensive `EUF -> Falco_peregrinus` macro-/microchromosome fusions | Natively calls **16 fusions / 5 fissions**; recovers 7 multi-AVI fused chromosomes (`chr1=AVI5+6+10+17`, `chr2=AVI4+15+18+19`, `chr3=AVI2+21+23`, `chr5=AVI2+14+12+28`, `chr8=AVI7+13`, `chr9=AVI20+5`, `chr19=VGP25+29`) | **High concordance** |
| **5. Budgerigar (`2n=58`) rearrangements** | `PSI -> Melopsittacus_undulatus` fusions (including Z–autosome fusion) | Natively calls **15 fusions / 4 fissions**; recovers 8 fused chromosomes, accurately capturing the classic **`chrZ = AVIZ (445) + AVI11 (253)` neo-sex chromosome fusion** | **High concordance** |
| **6. Conserved microchromosomes `AVI17/19/22`** | Intact over ~92 MY (`AVI..ETF`) | `AVI17`, `AVI19`, and `AVI22` retain **`1.00` intact single-CAR cohesion** across all 9 backbone ancestors (`AVI, NEO, NEA, TEL, EUF, PSI, PAE, PAR, ETF`) | **100% exact** |

## 6. Closure Verification of the 6 Pipeline Limitations (`c08fea3`)

1. **[Closed — P0 #1 `cef6e99`] Relative-coverage microchromosome rescue + auto-coupled `min_locus_columns`**: Default `Full-20 k8_oq m=120` improves VGP microchromosome recovery from **`2/11` to `5/11`** (`m=60`: `6/11`, `Damas-70%`: `7/11`) while achieving **`Macro ARI = 1.0000 / Micro ARI = 1.0000`** without lowering the global block-size threshold.
2. **[Closed — P0 #2 `7d6636d`] Composite automatic scaffold detection eliminates `Damas-70%` collapse**: Achieves **`8/8 TP, 0 FN, 0 FP`** at 70% scaffold fraction (100% bit-identical to `explicit`), raising `AVI` ARI from **`0.7404` to `0.8981`** (`0.8989` in current tracked eval JSON; `Micro ARI = 1.0000`) and cutting macroblocks from `211` to `55` (`63` in current refresh).
3. **[Closed — P0 #2 `7d6636d`] `pancake report evolution` forwards key `KaryotypeConfig` CLI flags**: `--min-block-columns`, `--min-locus-columns`, `--scaffold-genomes`, and `--scaffold-auto-detect/--no-scaffold-auto-detect` are exposed directly in `pancake/cli.py`.
4. **[Closed — P0 #2 `7d6636d`] `report evolution --root-node AVI` synchronizes color frame**: Both `Full-20` and `Chrom-12` HTML reports output `"color_frame": "AVI ancestor (n=34)"`.
5. **[Substantially improved — P0 #1 + P0 #3] Ultra-microchromosome retention**: `Full-20 m=120` recovers 5/11 VGP novel microchromosomes (`m=60`: 6/11, `Damas-70%`: 7/11); the remaining 4–5 extreme-GC/MHC dot chromosomes are bounded by upstream `coll` ortholog annotation sparsity.
6. **[Closed — Issue G `c08fea3`] `legacy_msu` large-panel guardrail**: Explicitly emits `UserWarning: legacy_msu_large_n_warning` when `N=20 >= 15`, guiding users to the `contiguous` route.

## 7. Diagnostic Figures and Native HTML Reports

### 7.1 Four-Panel Diagnostic Summary Figure

![Damas 2018 independent reproduction and microchromosome/fragmentation stress-test summary](figures/avian_damas2018_summary.png)

### 7.2 Native Karyotype-Evolution Tree Figures (`Chrom-12` and `Full-20`)

![PANCAKE avian karyotype-evolution tree (Chrom-12)](figures/karyotype_tree_chrom_k8_orthquota.png)

![PANCAKE avian karyotype-evolution tree (Full-20)](figures/karyotype_tree_full_k8_orthquota.png)

### 7.3 Native `pancake report` HTML Triplets

- **20-genome full mixed panel (`Full-20 k8_orthquota`; `896` families / `13,751` instances / plain fraction `99.21%` per tracked QC summary)**:
  - [`html/avian_damas2018_full_orthquota_qc.html`](html/avian_damas2018_full_orthquota_qc.html) (`pancake report atlas`)
  - [`html/avian_damas2018_full_orthquota_evolution.html`](html/avian_damas2018_full_orthquota_evolution.html) (`pancake report evolution`, root node `AVI`)
  - [`html/avian_damas2018_full_orthquota_filmstrip.html`](html/avian_damas2018_full_orthquota_filmstrip.html) (`pancake report filmstrip`)
- **12-genome chromosome-only ablation panel (`Chrom-12 k8_orthquota`; `645` families / `6,651` instances / plain fraction `98.23%` per tracked QC summary)**:
  - [`html/avian_damas2018_chrom_orthquota_qc.html`](html/avian_damas2018_chrom_orthquota_qc.html)
  - [`html/avian_damas2018_chrom_orthquota_evolution.html`](html/avian_damas2018_chrom_orthquota_evolution.html)
  - [`html/avian_damas2018_chrom_orthquota_filmstrip.html`](html/avian_damas2018_chrom_orthquota_filmstrip.html)

## 8. Reproduction Commands

```bash
cd benchmarks/avian_damas2018
bash run.sh check   # Verify all artifacts, 210 coll pairs, 0 graph-invariant mismatches, and core metrics
bash run.sh full    # End-to-end download, prep, 210 BLAST+coll pairs, 7 multigenome runs, 26 evals, 6 HTML reports, and figures
```

## 9. End-to-End Sequence-Evidence Cross-Validation (Telomeres / ITS / Centromeric Satellites, 2026-12-16)

Running `pancake evidence --telomere-motif TTAGGG --chr-map <assembly_report.txt> --bed-chromosomes-only` on **4/20** representative avian assemblies (including T2T Pekin duck and VGP zebra finch assemblies covering both macro- and microchromosomes)—with `resolve_panel_bed_dirs` linking both `avian_damas2018/beds` and `shared_vertebrates/beds` and all 16 unscanned species strictly remaining `unknown` (Hard Rule 4)—regenerated the `Chrom-12` and `Full-20` native HTML reports with `check` gates unchanged:

- **Sequence-evidence scan across 4 genomes**: `Anas_platyrhynchos` T2T (**`81/82` terminal telomeres** across 41 macro+microchromosomes, 50,965 ITS candidates, 528 centromeric satellite clusters); `Taeniopygia_guttata` VGP (**`80/82` terminal telomeres** across 41 chromosomes, 8,647 ITS, 744 centromeres); `Gallus_gallus` GRCg7b (`29` telomeres, 7,483 ITS, 198 centromeres); `Falco_peregrinus` (`19` telomeres across 23 fused chromosomes, 18,558 ITS, 103 centromeres).
- **`AVI` root (`n=34`, `Full-20` and `Chrom-12 k8_orthquota m=120`) cross-validation**: Even from 4 scanned genomes, cross-clade directed-extremity voting confirms **`60` conserved directed telomeric extremities** and **`34` conserved centromeric macroblocks** at `AVI`:
  1. **Coupled NCFs**: **`2 / 2` (`100%`)** supported by inserted donor centromeres (`ncf_donor_centromere_supported = 2`).
  2. **Coupled EEJs and peregrine falcon macro-/microchromosome fusions (`EUF -> Falco_peregrinus`, `2n=50`)**: Tree-wide, **`37 / 51` (`72.5%`)** coupled EEJs are supported by consumed telomeres in unfused clades, with **`6`** simultaneously hitting fusion-seam ITS scars—including falcon `+B18:h~B20:h` (**35-unit inverted head-to-head `(TTAGGG)/(CCCTAA)` ITS scar** + homologous telomeres in 3 species, `eej_head_to_head_its_supported`), plus `+B13:h~B20:t` (25-unit ITS + TEL), `+B16:h~B22:h` (25-unit ITS + TEL), and `+B12:t~B19:t` (11-unit ITS + TEL). Conserved cross-clade telomere voting also independently corroborates **9 microchromosome end-to-end fusions on `PSI -> Melopsittacus_undulatus`** (`TEL=present`) without requiring a budgerigar FASTA scan.
  3. **Centric fission and telomere healing**: Falcon `GGA1` macrochromosome fission (`B01`) hits both a centromere corridor and de novo daughter telomere healing (`centric_fission_supported`, `CEN=present` + `HEAL=present`), with `6` de novo telomere-healed fissions detected tree-wide.
