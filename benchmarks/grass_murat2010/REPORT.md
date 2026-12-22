# Independent Grass Ancestral Karyotype and Nested Chromosome Fusion Benchmark (Murat et al. 2010)

> **Evaluation protocol and truth-isolation statement (refreshed through `8f491a2`)**: This benchmark strictly isolates reconstruction inputs from independent evaluation truth. PANCAKE consumes only raw Ensembl Plants GFF3/protein/CDS sequences for 4 grass genomes (plus 1 non-$\rho$-WGD pineapple outgroup in the outgroup control), standard literature species trees (`tree_{4grass,5poales}.nwk`), and known whole-genome duplication annotations (`ploidy_{4grass,5poales}.tsv`); it **never reads** any Murat et al. (2010) protochromosome or NCF truth table. Evaluation spans **WGD/$K_s$ signal detection, block and CAR purity, cross-subfamily ortholog colocalization, intra-/inter-block signed adjacencies, all 9 diploid NCF topologies and breakpoints, maize 2x doubly conserved synteny (DCS), and graph invariants (`car_edge_mismatch == 0`)**, strictly following Hard Rule #7 (no forced closure to hit a target chromosome count) and Hard Rule #8 (literal-text chromosome and gene labels).
>
> **Authoritative frozen unified 9-benchmark baseline**: For cross-benchmark comparison under the repository's unified frozen configuration, see [`../results/cross_benchmark_report.json`](../results/cross_benchmark_report.json) (`grass_murat2010` `pancake_default`: `RI_100 = 87.42`, `D2 = 18.58`, `D3 = 22.77`, `D4 = 18.51`, `D5 = 9.11`, `n_car = 12`, `ARI = 0.7841`, `signed_f1 = 0.8348`, vs. AGORA `agora_plants_orig` `RI_100 = 77.89`), [`../results/d3_channel_split.json`](../results/d3_channel_split.json) (`RI_100_independent_d3_only = 87.39` vs. `75.06`), and [`../results/external_comparators_report.json`](../results/external_comparators_report.json).

## 0. Before vs. After Upgrade Overview (`8f491a2`)

Reusing all cached 15 pairwise DIAMOND + `.coll` files and 10 NG86 $K_s$ tables, all 8 `multigenome` runs, 25 structural evaluations (23 standard runs in `run.sh evaluate` plus 2 `use_ks + ploidy_model` runs), 15 native HTML reports, and dedicated P0 #3 / Issue D / Issue F feature checks (archived in `results/eval_c08fea3_features.json`) were refreshed on engine commit **`8f491a2`** (including `c08fea3` and `ffb9b1d` Tier-1b masking):

| Dimension / Metric | Pre-fix | Post-fix (`8f491a2`) | Key Driving Upgrade |
|---|---:|---:|---|
| **`4grass` default `d=0.50` CAR (`AGK12/BOP/Pan`)** | `9 / 9 / 8` (`A11`/`A12` lost) | **`12 / 12 / 10`** (exact match to literature `12/12/10`) | **P0 #3 + `ffb9b1d`** divergence-adaptive Tier-1b + biased-fractionation support |
| **`4grass d=0.50` diploid NCF recovery / transitions** | `4/9 (10/17)` | **`9/9 (16/17)`** | P0 #3 full recall of `A11`/`A12` and short NCF flanking arms |
| **`4grass d=0.50` maize 2x DCS coverage (purity)** | `20.0%` (`100.0%`) | **`100.0%`** (`99.7%`) | P0 #3 `post_WGD` subgenome asymmetric fractionation rescue |
| **`4grass d=0.50` `AGK12` RBH gene retention / block purity** | `80.4%` / `100.00%` | **`95.3%`** / **`99.61%`** | Default `d=0.50` outperforms legacy manual `d=0.25` |
| **`5poales d=0.50` `Poales` root CAR / `AGK12` ARI / NCF / DCS** | `0 CAR` / `1.000` (10 chr) / `4/9` / `20.0%` | **`10 CAR` / `0.7983` (12 chr) / `9/9` / `100.0%`** (`xsub 99.42%`) | **P0 #3 + `ffb9b1d`** automatic block rescue across 105 Mya pineapple outgroup + Tier-1b anti-leakage |
| **`5poales d=0.50` + `use_ks=True` + `ploidy_model`** | Internal WGD quotas unsupported | **`Poales/AGK12/BOP/Pan = 12/12/13/11`**, `9/9` NCF, **`100.0%` DCS** | **P0 #3 + Issue F** bimodal $K_s$ gating + automatic `Ananas:Grass=1:2, Ananas:Zm=1:4` quotas |
| **Native NCF event typing (`coupled_events`)** | Generic `fusion` only | **`4grass`: `BOP->Bd` 2 NCFs (`Bd01`/`Bd03`), `AGK12->Pan` 1 NCF (`Sb02`), `Pan->Zm` 5 NCFs** (`5poales`: `Bd` **3 NCFs** `Bd01`/`Bd02`/`Bd03`) | **Issue D** `outer–inner–outer` physical-flank NCF typing |
| **Intrachromosomal $\rho$-paralog self-synteny (`self_synteny`)** | `Os 7/7`, `Sb 6/7`, `Bd 4/7` | **`Bd` 110 blocks (`Bd01:38, Bd02:42, Bd04:15`) + `Sb` 45 blocks (`Sb01:21`) -> `Os`/`Sb`/`Bd` all 7/7** | **Issue F** upper-layer `scan_intrachromosomal_self_synteny` (zero changes to frozen `coll`) |
| **Pre-$\rho$ proto-karyotype folding (`wgd_folding`, `AGK12 -> AGK5/7`)** | Stopped at `AGK12` ($n=12$) | **12 CARs folded into 7 groups** (`P4: C04/05/07` 3,599 anchors, `P7: C01/06/08` 868 anchors with `intra=True`, `C02/C10` 1,241 anchors + 3 explicit `ambiguous_tie` + 1 `singleton`) | **Issue F** opt-in `fold_pre_wgd_protochromosomes` (honoring Hard Rule #7) |

## 1. Research Question and Literature Reference

- **Target paper**: Florent Murat, Jian-Hong Xu, Eric Tannier, Michael Abrouk, Nicolas Guilhot, Caroline Pont, Joachim Messing & Jérôme Salse (2010), *Ancestral grass karyotype reconstruction unravels new mechanisms of genome shuffling as a source of plant evolution*, *Genome Research* 20(11):1545–1557, DOI: [10.1101/gr.109744.110](https://doi.org/10.1101/gr.109744.110) (PMCID: PMC2963818).
- **Core biological framework**:
  1. **Two-stage ancestral grass karyotype (AGK $n=5/7 \rightarrow n=12$)**: Four grass genomes representing three major subfamilies—rice (*Oryza sativa*, Ehrhartoideae, $n=12$), *Brachypodium distachyon* (Pooideae, $n=5$), sorghum (*Sorghum bicolor*, Panicoideae, $n=10$), and maize (*Zea mays*, Panicoideae, $n=10$)—share the grass-specific **$\rho$-WGD** (~50–70 Mya). Starting from a pre-$\rho$ proto-karyotype **`AGK5/7`** (5 protochromosomes `P5, P4, P7, P8, P11` partitioned into 7 conserved blocks), duplication followed by two fission/fusion events (`A3 = A7 + A10`, `A2 = A4 + A6`) produced the 12-chromosome post-$\rho$ common ancestor **`AGK12` (`A1–A12`)**.
  2. **Branch evolution and nested chromosome fusions (NCFs)**:
     - **`AGK12 -> BOP` ($n=12$) -> *Oryza sativa* ($n=12$)**: Largely retains the 12 ancestral chromosomes (0 NCFs).
     - **`BOP -> Brachypodium` ($n=5$)**: Reduced to 5 chromosomes via **7 NCFs (`NCF#1–#7`)** and 6 inversions (`Bd01: A3-A7-A6-A7-A3`, `Bd02: A1-A5-A1`, `Bd03: A2-A8-A10-A8-A2`, `Bd04: A11-A12-A9-A12` [empirically revised to doubly nested `A12-A9(short)-A11-A9(long)-A12` per IBI 2010 *Nature* 463:763], `Bd05: A4`).
     - **`AGK12 -> Panicoideae` ($n=10$)**: Reduced to 10 chromosomes via **2 shared NCFs (`NCF#8: A3+A10 -> Sb01`; `NCF#9: A7+A9 -> Sb02`)**; sorghum retains $n=10$ (0 new NCFs + 5 inversions).
     - **`Panicoideae -> Zea mays` ($n=10 \rightarrow 20 \rightarrow 10$)**: Underwent a recent (~5–12 Mya) allotetraploidization WGD followed by biased fractionation (~41%–50% duplicate gene loss) and extensive reshuffling (17 NCFs and 34 inversions) back to $n=10$.
  3. **Subtelomeric biased gene conversion (BGC, Fig. 3B)**: The distal ~3 Mb ends of the paleolog pair `A11–A12` (`Os11–Os12` / `Sb05–Sb08` / `Bd04–Bd04`) maintain unusually low $K_s$ and high collinearity due to recurrent interlocus gene conversion.
- **PANCAKE experimental design**:
  - **Primary panel (`4grass`, 10 all-pairs)**: Strictly matches the 4 grass species of Murat et al. (2010).
  - **Outgroup control panel (`5poales`, 15 all-pairs)**: Adds pineapple (*Ananas comosus*, Bromeliaceae, $n=25$, a non-$\rho$-WGD Poales sister outgroup carrying only the older monocot $\sigma$/$\tau$ WGDs) to (i) test outgroup spanning polarization at `AGK12`, (ii) separate $\rho$ from $\sigma$/$\tau$ $K_s$ peaks, and (iii) evaluate PANCAKE across ~105 Mya divergence.

## 2. Panel Genomes and Zero-Leakage RBH Truth Benchmark

All 5 genomes were downloaded from **Ensembl Plants release-60** (full GFF3, protein, and CDS sets cached under `$PANCAKE_DATA_ROOT/grass_murat2010/`). `scripts/prepare_panel.py` retains only primary nuclear chromosomes (excluding organelles and unplaced scaffolds), collapses isoforms to the longest coding transcript per locus, deduplicates same-strand overlapping loci, and normalizes chromosome labels as literal text (`Os01–Os12`, `Bd01–Bd05`, `Sb01–Sb10`, `Zm01–Zm10`, `Ac01–Ac25`, per Hard Rule #8):

| Short | Species | Subfamily / Role | Ensembl Plants r60 Assembly | Primary Chr | Deduplicated Genes | CDS Match Rate |
|---|---|---|---|---:|---:|---:|
| `Os` | *Oryza sativa* | Ehrhartoideae (core) | `IRGSP-1.0` | 12 (`Os01–Os12`) | 35,540 | **100.00%** |
| `Bd` | *Brachypodium distachyon* | Pooideae (core) | `Brachypodium_distachyon_v3.0` | 5 (`Bd01–Bd05`) | 33,736 | **100.00%** |
| `Sb` | *Sorghum bicolor* | Panicoideae (core) | `Sorghum_bicolor_NCBIv3` | 10 (`Sb01–Sb10`) | 33,522 | **100.00%** |
| `Zm` | *Zea mays* | Panicoideae (core, recent WGD) | `Zm-B73-REFERENCE-NAM-5.0` | 10 (`Zm01–Zm10`) | 38,898 | **100.00%** |
| `Ac` | *Ananas comosus* | Bromeliaceae (non-$\rho$ outgroup) | `F153` | 25 (`Ac01–Ac25`) | 23,154 | **100.00%** |

- **Species trees and ploidy annotations**:
  - `tree_4grass.nwk`: `((Oryza_sativa,Brachypodium_distachyon)BOP,(Sorghum_bicolor,Zea_mays)Panicoideae)AGK12;`
  - `tree_5poales.nwk`: `(Ananas_comosus,((Oryza_sativa,Brachypodium_distachyon)BOP,(Sorghum_bicolor,Zea_mays)Panicoideae)AGK12)Poales;`
  - `ploidy_4grass.tsv` declares `Panicoideae -> Zea_mays (WGD, copies=2, Zea_mays_alpha)`; `ploidy_5poales.tsv` additionally declares `Poales -> AGK12 (WGD, copies=2, Poaceae_rho)`.
- **Zero-leakage independent structural truth benchmark (`scripts/build_rbh_markers.py`, audited in `inputs/agk12_rbh_markers_audit.json`)**: Because the original Plant-Ancestor web server from Murat et al. (2010) is no longer online, we built an evaluation benchmark completely independent of `pancake coll` and `pancake multigenome` directly from raw pairwise DIAMOND blastp hits (`evalue <= 1e-10`). Strict 1:1 reciprocal best-hit (RBH) ortholog triplets across the three diploid subfamilies (`Os x Bd x Sb`) total 14,557 groups, of which **12,563 (86.30%)** fall directly onto the `A1–A12` orthologous chromosome triplets of Murat et al. (2010). Chaining monotonically collinear triplets ($\ge 5$ genes) without whitelist prefiltering produces **509 independent oriented conserved markers (11,219 gene triplets: 507 canonical `AGK12` markers covering all `A1–A12` with 22–69 markers each, plus 2 `unknown_bgc_a11_a12` markers in the 3-Mb BGC exchange zone)**, annotated with unfiltered maize dual-copy slots (`Zm1`: 435 markers; `Zm2` DCS: 215 markers; 99.23% concordant with the revised `AGK12->Zm` map) and pineapple ortholog slots (`Ac`: 371 markers). Multi-branch parsimony-certified signed adjacency sets are constructed from these markers at every ancestral node (`AGK12`: 424 edges, `BOP`: 467 edges, `Panicoideae`: 444 edges).

## 3. WGD Signals, Ancient $\rho$ Paleolog Pairs, and Fig. 3B BGC Low-$K_s$ Audit (`pancake ks`)

`scripts/run_ks.py` executes PANCAKE's native Cython NG86 estimator (`pancake ks`) on `.coll` anchors across 10 key self and inter-species comparisons (total runtime 26 s):

### 3.1 Self-Comparison and Speciation $K_s$ Peak Landscape

| Genome Pair | Blocks ($\ge 5$ anchors) | Median of Block-Median $K_s$ | Primary Block-Median $K_s$ Peaks (0.05 bins) | Anchor $K_s$ Window Counts (`0.05–0.40` / `0.40–1.20` / `1.20–2.50`) | Biological Interpretation |
|---|---:|---:|---|---|---|
| **`Zea_mays x Zea_mays`** | 240 | 0.2767 | **`0.225` (83 blocks) + `0.925` (25 blocks)** | **3,728** / **1,944** / 484 | **Clean bimodal separation of maize recent WGD (~0.22) and grass ancient $\rho$-WGD (~0.92)** |
| **`Oryza_sativa x Oryza_sativa`** | 81 | 0.8240 | **`0.825` (19 blocks)** | 350 / **1,829** / 470 | Grass $\rho$-WGD + `Os11–Os12` BGC low-$K_s$ peak (2 blocks) |
| **`Brachypodium x Brachypodium`** | 57 | 0.8754 | **`0.825` (10 blocks)** | 28 / **919** / 201 | Grass $\rho$-WGD (missing 3 intrachromosomal NCF-fused $\rho$ pairs; see §3.2) |
| **`Sorghum x Sorghum`** | 71 | 0.8885 | **`0.875` (11 blocks)** | 159 / **1,695** / 457 | Grass $\rho$-WGD + `Sb05–Sb08` BGC low-$K_s$ peak (2 blocks) |
| **`Ananas_comosus x Ananas`** | 112 | **1.1913** | **`1.125` (18 blocks) + `1.475–1.675` (20 blocks)** | 26 / 809 / **775** | **Non-$\rho$ control**: no `0.8` peak; cleanly resolves deeper monocot **$\sigma$ (~1.13) and $\tau$ (~1.5–1.7)** |
| `Sorghum x Zea_mays` | 287 | 0.2215 | `0.225` (52) + `0.925` (26) | — | Sorghum–maize divergence (~12 Mya) immediately precedes maize WGD + ancient $\rho$ peak |
| `Brachypodium x Oryza` | 170 | 0.6516 | `0.575` (41) + `0.875` (18) | — | BOP subfamily split (~45 Mya) clearly younger than $\rho$-WGD (`0.875`) |
| `Oryza x Sorghum` | 136 | 0.8036 | `0.625` (25) + `0.875` (22) | — | BOP–PACMAD split (~50–60 Mya) clearly younger than $\rho$-WGD (`0.875`) |
| `Ananas x Oryza` / `Sorghum` | 299 / 293 | 1.401 / 1.458 | `1.425` / `1.475` | — | Poales outgroup divergence (~105 Mya) clearly older than $\rho$-WGD |

### 3.2 Audit of Murat's 7 Shared $\rho$-WGD Paleolog Pairs (`AGK5/7 -> AGK12`) and Fig. 3B BGC

| $\rho$ Pair ID | Protochromosome Pair (Pre-$\rho$ Block) | Rice `Os` (Blocks / Anchors / Median $K_s$) | Sorghum `Sb` (Blocks / Anchors / Median $K_s$) | *Brachypodium* `Bd` (Blocks / Anchors / Median $K_s$) | Diagnostic Notes |
|---|---|---|---|---|---|
| `D1` | `A11–A12` (`P11`) | `Os11–Os12`: 4 / 632 / 0.546 (min **0.104**) | `Sb05–Sb08`: 8 / 384 / 0.594 (min **0.174**) | `Bd04–Bd04`: **0 blocks (missed)** | Accurately reproduces Fig. 3B 3-Mb BGC low-$K_s$ blocks near 0 Mb (`Os` 294 anchors $K_s=0.104$ vs. distal 26 Mb $0.984$; `Sb` 51 anchors $K_s=0.174$) |
| `D2` | `A5–A1` (`P5`) | `Os01–Os05`: 15 / 1,306 / 0.798 | `Sb03–Sb09`: 12 / 1,180 / 0.948 | `Bd02–Bd02`: **0 blocks (missed)** | Fused onto `Bd02` as an intrachromosomal pair via `NCF#3` |
| `D3` | `A10–A3` (`P7a`) | `Os03–Os10`: 10 / 384 / 0.848 | `Sb01–Sb01`: **0 blocks (missed)** | `Bd01–Bd03`: 20 / 812 / 0.843 | Fused onto `Sb01` as an intrachromosomal pair via `NCF#8` |
| `D4` | `A7–A3` (`P7b`) | `Os03–Os07`: 11 / 568 / 0.831 | `Sb01–Sb02`: 8 / 546 / 0.909 | `Bd01–Bd01`: **0 blocks (missed)** | Fused onto `Bd01` as an intrachromosomal pair via `NCF#2` |
| `D5` | `A4–A2` (`P4a`) | `Os02–Os04`: 4 / 725 / 0.854 | `Sb04–Sb06`: 6 / 694 / 0.800 | `Bd03–Bd05`: 13 / 729 / 0.878 | Clean $\rho$ peak across all three species |
| `D6` | `A6–A2` (`P4b`) | `Os02–Os06`: 5 / 783 / 0.824 | `Sb04–Sb10`: 8 / 781 / 0.890 | `Bd01–Bd03`: 20 / 812 / 0.843 | Clean $\rho$ peak across all three species |
| `D7` | `A9–A8` (`P8`) | `Os08–Os09`: 10 / 572 / 0.812 | `Sb02–Sb07`: 6 / 520 / 0.837 | `Bd03–Bd04`: 9 / 435 / 0.875 | Clean $\rho$ peak across all three species |
| **Total** | **7 pairs (`AGK5/7`)** | **7/7 (100%)** | **6/7 (missing `Sb01–Sb01`)** | **4/7 (missing intrachromosomal `Bd01`/`02`/`04`)** | **100% of misses stem from `pancake coll` skipping `chrom1 == chrom2` in self-comparisons** |

> **Key mechanistic finding #1**: Inheriting frozen WGDI self-comparison semantics (Hard Rule #2), `pancake coll` skips off-diagonal intrachromosomal syntenic blocks (`same_chr == 0` in all three diploid grass self `.blockinfo` files). In rice (0 NCFs), all 7/7 $\rho$ paleolog pairs remain interchromosomal and are 100% recovered; in *Brachypodium* (`NCF#2/3/6`) and sorghum (`NCF#8`), the 4 $\rho$ paleolog pairs merged onto the same chromosome (including the `A11–A12` BGC region on `Bd04`) are silently skipped by `coll` and subsequently recovered in the upper layer by `pancake.multigenome.self_synteny` (Issue F, §7).

## 4. Full-Matrix Structural Reconstruction and Ablations (`8f491a2`, 25 Configurations)

The table below reports all 25 tracked evaluation configurations in `results/eval_*.json`: 17 core ablations at protocol default `d=0.50`, 2 `use_ks=True + ploidy_model` controls, and 6 `d=0.25` sensitivity controls:

| Configuration (Panel x `multigenome` x Route) | Macroblocks | CAR (`Po/AGK12/BOP/Pan`, lit. `7/12/12/10`) | `AGK12` Diploid Block Purity | Cross-Subf. Same CAR | `AGK12` Protochr ARI | Diploid NCFs (Transitions) | Maize 2x DCS (Homoeolog Purity) | `AGK12` Gene Retention | Graph Mismatch |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| **`4g k8_orthquota (d=0.50)` `CLSB+span+rec` (protocol default)** | 15 | **`-/12/12/10`** | **99.61%** | **99.92%** | 0.7835 (Pan **0.8745**) | **9/9 (16/17)** | **100.0% (99.7%)** | **95.3%** | **0** |
| `4g k8_orthquota (d=0.50)` `no-span` / `no-CLSB` / `m=200` | 15 | `-/12/12/10` | 99.61% | 99.92% | 0.7835 | 9/9 (16/17) | 100.0% (99.7%) | 95.3% | 0 |
| `4g k8_orthquota (d=0.50)` `legacy_msu` | 15 | `-/9/9/6` | 99.61% | 100.00% | 0.6865 | 9/9 (16/17) | 92.3% (100.0%) | 95.3% | n/a |
| `4g k4_orthquota (d=0.50)` `CLSB+span+rec` | 15 | `-/12/12/9` | 99.59% | 99.92% | 0.7961 | 9/9 (16/17) | 100.0% (99.7%) | **95.8%** | 0 |
| **`4g k8_orthquota (d=0.50, use_ks + ploidy_model)`** | 16 | `-/13/13/11` | **99.59%** | **99.92%** | 0.7835 (Pan **0.8745**) | **9/9 (16/17)** | 92.3% (99.7%) | **95.3%** | **0** |
| `4g k8_density (d=0.50)` `CLSB+span+rec` (and `no-span`/`no-CLSB`/`k4`) | 11 | `-/8/8/8` | 99.12% | 100.00% | 0.8816 | 1/9 (4/17) | 0.0% (100.0%) | 62.8% | 0 |
| `4g k8_density (d=0.50)` `legacy_msu` | 8 | `-/8/8/7` | 99.11% | 100.00% | 0.9381 | 2/9 (6/17) | 12.5% (100.0%) | 62.0% | n/a |
| **`5p k8_orthquota (d=0.50)` `CLSB+span+rec` (protocol default)** | 14 | **`10/10/10/8`** | 97.04% | **99.42%** | **0.7983** | **9/9 (16/17)** | **100.0% (99.0%)** | 94.2% | **0** |
| **`5p k8_orthquota (d=0.50, use_ks + ploidy_model)`** | 15 | **`12/12/13/11`** | 94.58% | 98.39% | 0.7478 | **9/9 (16/17)** | **100.0% (97.3%)** | 92.8% | **0** |
| `5p k8_density (d=0.50)` `CLSB+span+rec` / `no-span` | 11 | `0/9/9/9` | 99.11% | 100.00% | 0.9388 | 0/9 (2/17) | 0.0% (100.0%) | 62.5% | 0 |
| `4g k8_orthquota (d=0.25)` `CLSB+span+rec` (and `no-span`) | 14 | `-/12/12/11` | 99.61% | 99.98% | 0.7792 (Pan 0.8038) | 9/9 (16/17) | 100.0% (99.4%) | 94.9% | 0 |
| `4g k8_orthquota (d=0.25)` `legacy_msu` | 14 | `-/10/9/8` | 99.61% | 100.00% | 0.7194 | 9/9 (16/17) | 92.9% (100.0%) | 95.1% | n/a |
| `5p k8_orthquota (d=0.25)` `CLSB+span+rec` (`no-span`: `12/12/12/9`) | 15 | `11/11/12/8` | 97.67% | 97.29% | 0.7889 | 9/9 (16/17) | 100.0% (99.7%) | 94.1% | 0 |
| `5p k8_orthquota (d=0.25)` `legacy_msu` | 16 | `12/10/10/8` | 97.99% | 98.84% | 0.7285 | 9/9 (16/17) | 92.3% (100.0%) | 93.4% | n/a |

> **Key conclusion**: On `8f491a2`, **protocol default `d=0.50` + `orthology_quota`** achieves exact **`AGK12=12, BOP=12, Panicoideae=10`**, **`99.61%` purity**, **`9/9` NCF**, **`100.0%` maize 2x DCS**, and **`95.3%` gene retention** on `4grass` without any manual threshold lowering, while rescuing the previously degenerate `Poales` root (`0 CAR`) to `10 CAR` on `5poales` (and converging to `Poales/AGK12/BOP/Pan = 12/12/13/11` with `100.0%` maize DCS under `use_ks=True + ploidy_model`). The `k8_density` control retains the legacy failure mode (`1/9` NCF, `0%` DCS), isolating all gains to P0 #3's divergence-adaptive and biased-fractionation logic inside `orthology_quota`.

## 5. Deep Structural and Evolutionary Diagnostics

### 5.1 Pre-Fix Root Cause: Why Naive `d=0.50` Originally Dropped `A11`/`A12`, Maize Subgenome 2, and Pineapple

Before the P0 #3 divergence-adaptive upgrade (`c2533ac`), layer-by-layer auditing of Stage 2 `block_filter` rejections in `run_manifest.json` against raw `.blockinfo` density distributions pinpointed the exact numerical root cause:

- **Raw `.blockinfo` densities are much lower in deep grasses than in legume or Brassicaceae panels**: Grass subfamilies diverged ~50–60 Mya after the ancient $\rho$-WGD and sustained continuous fractionation. Across all 136 `Oryza x Sorghum` blocks, median `max(d1, d2)` is only **0.30** (only 29 blocks $\ge 0.50$ vs. 89 blocks $\ge 0.25$); in `Sorghum x Zea mays`, median `max(d1, d2)` is **0.48** (fractionated `maize2` subgenome blocks cluster at `0.25–0.45`); and in `Ananas x Oryza` (~105 Mya across $\rho$-WGD), only **13/299 blocks (4.3%)** reach $\ge 0.50$ (vs. 181 blocks $\ge 0.25$).
- **100% loss mechanism for `A11` (`Os11`/`Sb05`/`Bd04`) and `A12` (`Os12`/`Sb08`/`Bd04`)**: These two smallest, resistance-gene-rich ancestral chromosomes (141 and 176 conserved `AGK12` genes in Murat et al. 2010) share 17 major orthologous blocks in `Os x Sb` (e.g., `Os11–Sb05` 305 anchors `d1=0.28, d2=0.25`; 249 anchors `d1=0.41, d2=0.31`; `Bd04–Os11` 206 anchors `d1=0.36, d2=0.33`), yet **0/17 `Os x Sb` blocks reached `max(d1, d2) >= 0.50` (maximum 0.46)**. Because pre-fix `orthology_quota` required `>= min_block_density (0.50)` on at least one side for Tier-1 seeding, `Os11`/`Os12` received zero Tier-1 seeds, leaving Tier-2a flank rescue with no anchor.
- **Simultaneous collapse of `maize2` and pineapple**: Under pre-fix `d=0.50`, only 295/1,842 blocks survived in `4grass` (1,047 rejected as `low_density`), nearly emptying `Zm04` (3 atoms), `Zm08` (1 atom), and `Zm10` (3 atoms) (maize 2x DCS dropped to 20%, and **0.0%** under `density`). In `5poales`, pineapple retained only 11 atoms (642 genes), collapsing both the `Ananas` leaf and the `Poales` root to 0 CARs.
- **Empirical validation via `d=0.25` (and subsequent automation in P0 #3)**: Lowering `min_block_density` to `0.25` while preserving `orthology_quota` dominance raised active blocks from `295 -> 792` (`4grass`) and `322 -> 1,059` (`5poales`), increased `AGK12` gene retention from **80.4% to 94.5%**, kept three-species diploid purity at **99.50% / 99.95% / 99.46%** (weighted **99.63%**), and restored exact extant chromosome counts (`Os=12, Bd=5, Sb=10, Zm=10`). P0 #3 (`c2533ac`) automated this divergence-adaptive relaxation so that default `d=0.50` now achieves the same full recall (`95.3%` retention, `99.61%` purity, `9/9` NCF, `100.0%` DCS).

### 5.2 Event-by-Event Audit of All 9 Diploid Nested Chromosome Fusions (`NCF#1–NCF#9`)

Painting extant diploid chromosomes with `AGK12` macroblocks recovers **all 9/9 diploid Murat NCFs (16/17 breakpoint transitions)** under both current default `d=0.50` (`8f491a2`) and the `d=0.25` control (the table below contrasts the pre-fix `d=0.50` baseline with the full-recall `d=0.25` / post-fix `d=0.50` pattern):

| NCF ID | Branch | Extant Chr | Nesting (Outer / Inner) | Paleolog Pair? | Murat 2010 Pattern | Pre-Fix `d=0.50` Run | Full-Recall (`d=0.25` / Post-Fix `d=0.50`) Run | Topology Recovery |
|---|---|---|---|---|---|---|---|---|
| `NCF#1` | `BOP -> Bd` | `Bd01` | `A7` encloses `A6` | No | `A3-A7-A6-A7-A3` | `A3-A7-A6-A3` (missing right `A7` arm) | **`A3-A7-A6-A7-A3`** | **Exact match (2/2 transitions)** |
| `NCF#2` | `BOP -> Bd` | `Bd01` | `A3` encloses `A7` | Yes (`D4`) | `A3-A7-A6-A7-A3` | `A3-A7-A6-A3` | **`A3-A7-A6-A7-A3`** | **Exact match (2/2 transitions)** |
| `NCF#3` | `BOP -> Bd` | `Bd02` | `A1` encloses `A5` | Yes (`D2`) | `A1-A5-A1` | **`A1-A5-A1`** | **`A1-A5-A1`** | **Exact match (2/2 transitions)** |
| `NCF#4` | `BOP -> Bd` | `Bd03` | `A8` encloses `A10` | No | `A2-A8-A10-A8-A2` | `A8-A10-A8-A2` (missing left `A2` arm) | **`A2-A8-A10-A8-A10-A8-A2`** | **Full nesting (with local `A10` inversion)** |
| `NCF#5` | `BOP -> Bd` | `Bd03` | `A2` encloses `A8` | No | `A2-A8-A10-A8-A2` | `A8-A10-A8-A2` | **`A2-A8-A10-A8-A10-A8-A2`** | **Exact match (2/2 transitions)** |
| `NCF#6` | `BOP -> Bd` | `Bd04` | `A11` / `A12` fusion* | Yes (`D1`) | `A11-A12-A9-A12`* | `A9` (`A11`/`A12` missing) | **`A12-A11-A12-A11-A9-A12-A11`** (`d=0.50` post-fix: `A12-A11-A9-A12-A11`) | **Recovered (with `A11`/`A12` BGC interleaving)** |
| `NCF#7` | `BOP -> Bd` | `Bd04` | `A12` encloses `A9` | No | `A11-A12-A9-A12`* | `A9` (`A11`/`A12` missing) | **`A12-A11-A12-A11-A9-A12-A11`** | **Flanked `A9` between `A12` arms (1/2 direct transitions)** |
| `NCF#8` | `AGK12 -> Pan.` | `Sb01` | `A3` encloses `A10` | Yes (`D3`) | `A3-A10-A3` | **`A3-A10-A3`** | **`A3-A10-A3`** | **Exact match (2/2 transitions)** |
| `NCF#9` | `AGK12 -> Pan.` | `Sb02` | `A7` encloses `A9` | No | `A7-A9-A7` | `A9-A7` (missing left `A7` arm) | **`A7-A9-A7`** | **Exact match (2/2 transitions)** |

*Note on `Bd04` (`NCF#6`): As audited in [`README.md`](README.md), empirical `Bd v3.0` synteny (IBI 2010, *Nature* 463:763) confirms `Bd04` is doubly nested as `A12 - A9(short) - A11 - A9(long) - A12`, matching the `A12`-flanked structure observed by PANCAKE.

Branch-level macro-evolutionary event counts in the pre-fix `d=0.25` diagnostic run were likewise closely aligned with Murat et al. (2010):
- `AGK12 -> BOP`: **strictly conserved (0 fusions, 0 fissions)**;
- `BOP -> Brachypodium_distachyon`: **exactly 7 fusions (`fusion = 7`)**, matching the 7 literature NCFs;
- `AGK12 -> Panicoideae`: **exactly 2 fusions (`fusion = 2`)** on `5poales d=0.25` (1 fusion on `4grass`, where `A3` remained split into two arms);
- `Panicoideae -> Zea_mays`: **`WGD 2x` (`wgd = 1`)** detected across all configurations, followed on `4grass d=0.25` by **15 fusions + 1 fission** ($n=11 \rightarrow 22 \rightarrow 10$, closely tracking the literature $n=10 \rightarrow 20 \rightarrow 10$ with 17 NCFs).

### 5.3 Recent Maize WGD and Doubly Conserved Synteny (DCS) Across All 12 Protochromosomes

In the `4grass_k8_orthquota_d0p25` diagnostic audit, **92.9% (13/14)** of `AGK12` macroblocks present in maize (and **100.0%** [13/13 at `d=0.50` and 14/14 at `d=0.25`] after the `8f491a2` refresh) are recovered across $\ge 2$ maize homoeologous chromosomes (DCS), with **99.56%** (`99.67%` under `8f491a2` `d=0.50`) of maize columns mapping to the published Murat et al. (2010) homoeolog sets:
- `A1 -> Zm03 (2,063) + Zm08 (1,300)` (lit. `m3-m8`); `A2 -> Zm05 (1,544) + Zm04 (1,068)` (lit. `m4-m5`);
- `A3 -> Zm01 (2,243) + Zm09 (736) + Zm05 (596)` (lit. `m1-m5-m9`); `A4 -> Zm02 (1,185) + Zm10 (776)` (lit. `m2-m10`);
- `A5 -> Zm06 (976) + Zm08 (519)` (lit. `m6-m8`, revised in the rubric to include `Zm10` per Schnable et al. 2011); `A6 -> Zm09 (793) + Zm06 (408) + Zm05 (207)` (lit. `m5-m6-m9`);
- `A7 -> Zm07 (1,097) + Zm02 (412)` (lit. `m2-m7`); `A8 -> Zm01 (484) + Zm04 (456) + Zm10 (192) + Zm06 (119)` (all 4 of lit. `m1-m4-m6-m10`);
- `A9 -> Zm07 (687) + Zm02 (437)` (lit. `m2-m7`); `A10 -> Zm01 (525) + Zm05 (185) + Zm09 (70)` (all 3 of lit. `m1-m5-m9`);
- `A11 -> Zm04 (288) + Zm02 (25)` (plus 88 on `Zm10` from `A11–A12` BGC); `A12 -> Zm01 (215) + Zm10 (185) + Zm03 (179)` (all 3 of lit. `m1-m3-m10`).

### 5.4 Purity/Fusion Trade-offs and the Double-Edged Effect of the Pre-$\rho$ *Ananas* Outgroup

Inspecting per-CAR composition and `protochromosome_ari` rather than relying on bare CAR count exposes two structural trade-offs (first diagnosed in the pre-fix `d=0.25` audit and still informative for the `8f491a2` runs):
1. **Bare `AGK12 = 12` conceals compensating splits and false fusions**: In the pre-fix `4grass d=0.25` audit, `AGK12` had `12` CARs yet `ARI = 0.8109` (below pre-fix `d=0.50`'s `0.9531 / 1.0000` on `A1–A10`) because `A3` split into two arms while two pairs that are **both ancient $\rho$ sisters and *Brachypodium* NCF partners** (`A1+A5` on `Bd02`, `A11+A12` on `Bd04`) merged into single `AGK12` CARs when `use_ks=False`. Similarly, on `8f491a2` `4grass d=0.50`, `AGK12=12` has `ARI = 0.7835` due to two *Brachypodium*-lineage NCF pairs (`A1+A5`, `A8+A10`) leaking into `AGK12`.
2. **Double-edged impact of pre-$\rho$ *Ananas comosus* in `5poales`**:
   - On pre-fix `d=0.50`, even 11 high-confidence *Ananas* atoms split the falsely merged `A8+A10`, lifting `AGK12` ARI on the 10 retained chromosomes to `1.0000`.
   - When density is relaxed without $K_s$ stratification, *Ananas*—being **pre-$\rho$ (1:2 orthologous to grasses)**—bridges $\rho$ paleolog sisters (`A2–A6` [`D6`] and `A3–A7` [`D4`]), lowering `5poales` diploid block purity by ~2–3 percentage points relative to `4grass` (`97.04%–97.67%` vs. `99.61%`), and the `Poales` node inherits post-$\rho$ coordinates unless `wgd_folding` is explicitly invoked.

## 6. Diagnostic Figures and Native HTML Reports

### 6.1 Four-Panel Quantitative Summary ($K_s$/WGD, Threshold Trade-off, `AGK12` Matrix, 9/9 NCF Ideogram)

![Murat 2010 independent reproduction four-panel summary](figures/grass_murat2010_summary.png)

### 6.2 Native Karyotype-Evolution Tree (`4grass k8_orthquota d=0.25`, Focal Node `AGK12`)

![PANCAKE grass karyotype evolution tree d=0.25](figures/karyotype_tree_4grass_k8_orthquota_d0p25.png)

### 6.3 Native `pancake report` HTML Triplets (5 Representative Configs x 3 = 15 Reports)

- **Protocol default `4grass k8_orthquota (d=0.50)` (199 families / 1,086 instances / plain 81.95%)**:
  - [`html/grass_murat2010_4grass_orthquota_qc.html`](html/grass_murat2010_4grass_orthquota_qc.html) | [`evolution`](html/grass_murat2010_4grass_orthquota_evolution.html) | [`filmstrip`](html/grass_murat2010_4grass_orthquota_filmstrip.html)
- **Protocol default `4grass k8_density (d=0.50)` (62 families / 217 instances / plain 77.42%)**:
  - [`html/grass_murat2010_4grass_density_qc.html`](html/grass_murat2010_4grass_density_qc.html) | [`evolution`](html/grass_murat2010_4grass_density_evolution.html) | [`filmstrip`](html/grass_murat2010_4grass_density_filmstrip.html)
- **Outgroup control `5poales k8_orthquota (d=0.50)` (207 families / 1,296 instances / plain 82.18%)**:
  - [`html/grass_murat2010_5poales_orthquota_qc.html`](html/grass_murat2010_5poales_orthquota_qc.html) | [`evolution`](html/grass_murat2010_5poales_orthquota_evolution.html) | [`filmstrip`](html/grass_murat2010_5poales_orthquota_filmstrip.html)
- **Divergence-adapted `4grass k8_orthquota (d=0.25)` (214 families / 1,177 instances / plain 81.82%)**:
  - [`html/grass_murat2010_4grass_orthquota_d0p25_qc.html`](html/grass_murat2010_4grass_orthquota_d0p25_qc.html) | [`evolution`](html/grass_murat2010_4grass_orthquota_d0p25_evolution.html) | [`filmstrip`](html/grass_murat2010_4grass_orthquota_d0p25_filmstrip.html)
- **Divergence-adapted outgroup control `5poales k8_orthquota (d=0.25)` (217 families / 1,392 instances / plain 81.47%)**:
  - [`html/grass_murat2010_5poales_orthquota_d0p25_qc.html`](html/grass_murat2010_5poales_orthquota_d0p25_qc.html) | [`evolution`](html/grass_murat2010_5poales_orthquota_d0p25_evolution.html) | [`filmstrip`](html/grass_murat2010_5poales_orthquota_d0p25_filmstrip.html)

## 7. Verification Status of the 5 Pipeline Improvement Targets (`c08fea3` / `8f491a2`)

All 5 pipeline gaps originally surfaced by this benchmark have been implemented and empirically verified:

1. **[Closed — P0 #3 `c2533ac` + `ffb9b1d`] Stage 2 `orthology_quota` divergence-adaptive density relaxation and biased-fractionation support**: Protocol default `d=0.50` achieves `AGK12/BOP/Pan = 12/12/10`, `99.61%` purity, `9/9` NCF, `100.0%` maize DCS, and `95.3%` gene retention on `4grass`, and rescues the `Poales` root on `5poales` from `0` to `10 CAR`.
2. **[Closed — P0 #3 `c2533ac`] `use_ks=True` bimodal $K_s$-stratified ortholog/paralog gating**: Integrates cached NG86 $K_s$ tables with Stage 2 and Stage 3; on `5poales` with `ploidy_model`, converges to `Poales/AGK12/BOP/Pan = 12/12/13/11` (`9/9` NCF, `100.0%` DCS). (Note: when building an unconstrained graph alongside the pre-$\rho$ outgroup *Ananas*, cross-$\rho$ 1:2 bridging still lowers diploid purity by ~2.5 percentage points relative to `4grass`—an inherent geometry of pre-WGD outgroups.)
3. **[Closed — Issue F `27d6c29`] Upper-layer off-diagonal intrachromosomal self-synteny (`pancake.multigenome.self_synteny`)**: Without modifying frozen `pancake.coll`, recovers **110 blocks** in *Brachypodium* (`Bd01:38, Bd02:42, Bd04:15`, completing all 3 NCF-fused $\rho$ pairs -> **7/7**), **45 blocks** in *Sorghum* (`Sb01:21`, completing `A3–A10` -> **7/7**), and **38 blocks** in *Oryza*.
4. **[Closed — Issue F `27d6c29`] Internal-branch WGD `ploidy_model.pairwise_quotas` propagation and opt-in pre-WGD folding (`wgd_folding`)**: `Poales -> AGK12` in `ploidy_5poales.tsv` automatically derives `Ananas:Os/Bd/Sb = 1:2` and `Ananas:Zm = 1:4`. Running opt-in `fold_pre_wgd_protochromosomes` on `AGK12` (12 CARs, combining inter- and intrachromosomal self-synteny blocks with $K_s \in [0.40, 1.30]$) folds the 12 CARs into **7 pre-$\rho$ candidate groups** under Hard Rule #7 (accurately recovering the `P4` ternary fission group `C04/C05/C07` [3,599 anchors], the `P7` ternary fission group `C01/C06/C08` [868 anchors, `intra=True`], and the 1:1 pair `C02/C10` [1,241 anchors], while explicitly flagging 3 `ambiguous_tie` groups and 1 `singleton_unpaired` group).
5. **[Closed — Issue D `1ba9abd`] Automatic `outer–inner–outer` physical-flank NCF typing**: Under default `d=0.50`, `coupled_events` in `karyotype_evolution.json` natively annotates `4grass`: `BOP -> Bd` **2 NCFs** (`Bd01`/`Bd03`), `AGK12 -> Panicoideae` **1 NCF** (`Sb02`), `Panicoideae -> Zea mays` **5 NCFs** (`Zm01`/`Zm03`/`Zm06`); `5poales`: `BOP -> Bd` **3 NCFs** (`Bd01`/`Bd02`/`Bd03`), `AGK12 -> Panicoideae` **1 NCF** (`Sb02`), `Panicoideae -> Zm` **2 NCFs** (`Zm01`/`Zm03`).

## 8. Reproduction Commands

```bash
cd benchmarks/grass_murat2010
bash run.sh full   # End-to-end download, prep, 15 pairs BLAST+coll, 10 pairs Ks, 8 multigenome runs, 23 evals, 15 HTMLs, figures
bash run.sh check  # Verify all deliverables, purity gates, 9/9 NCFs, maize DCS, Ks/WGD, and 0 graph invariant mismatches
```

## 9. End-to-End Sequence-Evidence Cross-Validation (Telomeres / ITS / Centromeric Satellites, 2026-12-16)

Using `pancake evidence --telomere-motif TTTAGGG --bed-chromosomes-only` (paired with NCBI `assembly_report.txt` / `--chr-map` literal-text chromosome mapping under Hard Rule #8), all **5/5** Poales genomes were scanned de novo for terminal telomeres, interstitial telomeric sequences (ITS), and centromeric tandem satellites, then integrated via `--evidence-dir` into the `contiguous` pipeline, `sequence_evidence_audit.tsv`, and native HTML reports (`evolution` / `filmstrip`) without altering the default directed Sankoff topology (`check` gates 100% preserved):

- **Per-genome sequence-evidence scan summary**: `Oryza_sativa` (12 chromosomes: 5 telomeres, 272 ITS, 335 centromeric satellite clusters), `Brachypodium_distachyon` (5 chr: 5 telomeres, 167 ITS, 46 centromeres), `Sorghum_bicolor` (10 chr: 9 telomeres, 889 ITS, 612 centromeres), `Zea_mays` (10 chr: 16 telomeres, 4,058 ITS, 4,745 centromeres), `Ananas_comosus` (25 chr: 26 telomeres, 3,623 ITS, 108 centromeres).
- **Protocol default `4grass k8_orthquota (d=0.50)` cross-validation**: `4/4` genomes are compatible and centromere-informative (`AGK12` detects `10` cross-species conserved centromeric macroblocks and `7` conserved oriented telomeric extremities):
  1. **`8 / 8` (`100%`) coupled NCF events are supported by donor centromere evidence (`ncf_donor_centromere_supported = 8`)**: Every donor protochromosome inserted into a recipient chromosome retains an active centromeric satellite array, independently confirming at the sequence level the core mechanism of Murat et al. (2010, *Genome Research*) that nested chromosome fusions inherit their functional centromere from the inserted donor chromosome;
  2. **`9 / 10` (`90%`) coupled fissions are supported as centric fissions (`fissions_centric_supported = 9`)**, with `1` additional de novo telomere-healing fission (`BOP -> Oryza_sativa` `-B01:h~B05:t`, `TEL-HEAL`);
  3. **Maize head-to-head ITS fusion scar**: The `Panicoideae -> Zea_mays` `+B02:t~B09:t` end-to-end join (EEJ) is jointly supported by a **23-unit inverted head-to-head `(TTTAGGG)/(CCCTAAA)` ITS scar** and an intact unfused orthologous telomere in sorghum (`TEL=present`; `certified_derived_eej_joins = ["B02:t~B09:t"]`).
- **Five-species outgroup panel `5poales k8_orthquota (d=0.25)` cross-validation**: `5/5` compatible (`11` conserved centromeric macroblocks); the shared Panicoideae NCF (`AGK12 -> Panicoideae` `+B02:h~B10:t`, corresponding to `Sb02`) receives triple support from **an active donor centromere + a 10-unit boundary ITS scar + a consumed telomere** (`ncf_cen_and_its_supported`), while `12 / 15` (`80%`) fissions are centric-supported and `3` are telomere-healing-supported.
