# Independent Legume Ancestral Karyotype Benchmark (Ren et al. 2019)

> **Evaluation protocol statement**: This benchmark strictly isolates reconstruction inputs from the truth channel—PANCAKE consumes only raw GFF3/protein sequences for 10 genomes, the published species tree (`tree.nwk`), and the soybean-specific WGD annotation (`ploidy.tsv`), and **never reads** the publication's Table S1 or Table S2 markers. Evaluation is multidimensional, anchored on **block and CAR purity, signed and unsigned ancestral adjacency recovery, cross-clade Table S1/S2 ortholog colocalization, graph-invariant consistency, and gene retention**. CAR count is reported solely as a secondary comparison against the forced-closure MLGO model and is never forced to `n=9`.
>
> **Authoritative frozen unified 9-benchmark baseline**: The panel-specific protocol below uses `--filter-spanned-ends`, `--no-satellite-interleaving-filter`, and `--outgroup-recovery`. Under the repository's authoritative frozen unified 9-benchmark defaults ([`../results/cross_benchmark_report.json`](../results/cross_benchmark_report.json), with `filter_spanned_ends=false`, `satellite_interleaving_filter=true`, `outgroup_recovery=false`), `legume_ren2019` `pancake_default` scores **`RI_100 = 90.38`** (`D2 = 22.04`, `D3 = 21.16`, `D4 = 19.88`, `D5 = 8.49`, `n_car = 38`, `ARI = 0.6804`, `signed_f1 = 0.7241`; `pancake_default_rec`: `RI_100 = 90.59`, `n_car = 35`) versus AGORA `agora_plants_relaxed` **`81.43`** and `agora_plants_orig` **`81.40`**. See also [`../results/d3_channel_split.json`](../results/d3_channel_split.json) (`RI_100_independent_d3_only = 93.42` vs. `80.15` / `81.68`) and [`../results/tree_perturbation_report.json`](../results/tree_perturbation_report.json).

## 0.1 Regression Refresh and Frozen Panel Protocol

Following commit `76a2d9d`, the 4 core `10g` `multigenome` runs (plus 2 `9g_no_glycine` LGO runs in `run.sh`), 14 structural evaluations, native HTML reports, and figures were refreshed. An earlier regression had dropped `A8` signed adjacency recall to **7/25 = 28.0%** (`orthology_quota`) and **5/15 = 33.3%** (`density`), which had slipped past an earlier `check` gate that only tested purity and graph invariants. Commit-by-commit bisection isolated two causes: (i) leaf-endpoint guards restricted ancestral tie-breaking evidence to basal outgroups only, and (ii) experimental A-B-A satellite abstraction altered the shared evaluable denominator. The fix routes all validated node-relative outgroup candidates into `corroborated_directed` for ancestral tie arbitration while still blocking conflicting injections at occupied leaf endpoints; legume evaluation and HTML rendering explicitly pass `--no-satellite-interleaving-filter`.

All `multigenome` runs in this panel also pin `--filter-spanned-ends` (`filter_spanned_ends=true`) so changes to default endpoint rules cannot silently alter the frozen panel protocol. Accordingly, the `density` cache's `atoms.tsv` remains byte-identical to the initial baseline, while `orthology_quota` reflects the updated Tier-1a/1b and flank-rescue blocks (7,183 active blocks rather than the earlier 5,714-block run). Current `results/eval_*.json` headline metrics (§4) reach **`orthology_quota`: 17/21 = 81.0%** signed recall (`19/26 = 73.1%` unsigned, `A8 = 31` CARs) and **`density`: 10/11 = 90.9%** (`12/13 = 92.3%` unsigned, `A8 = 22` CARs). The hardened `run.sh check` gate enforces absolute hits (`>= 16` / `>= 10`), signed recall (`>= 0.78` / `>= 0.85`), ARI, cohesion, Table S1 placement, protocol flags, and HTML consistency.

## 1. Research Question and Literature Reference

- **Target paper**: Longhui Ren, Wei Huang & Steven B. Cannon (2019), *Reconstruction of ancestral genome reveals chromosome evolution history for selected legume species*, *New Phytologist* 223(4):2090–2103, DOI: [10.1111/nph.15770](https://doi.org/10.1111/nph.15770).
- **Published panel and method**: Nine papilionoid legume species spanning four clades—Dalbergieae, Phaseoleae/Millettioid, Robinioid, and IRLC (including the recently paleotetraploid soybean *Glycine max*, $n=20$)—plus one Rosaceae outgroup, peach (*Prunus persica*, $n=8$). Using *Phaseolus vulgaris* as a single reference anchor with DAGchainer, the authors extracted 630 syntenic block markers (Table S1, 5,219 ortholog rows; Table S2, 192 core markers) and submitted them to the MLGO web server for maximum-likelihood gene-order reconstruction, inferring 8 internal ancestral karyotypes: **A8=9, A7=9, A6=9, A5=9, A4=10, A3=9, A2=9, A1=10**.
- **Independent PANCAKE pipeline**: Reference-free all-pairs DIAMOND + `pancake coll` (55 pairs, including 10 self-comparisons) -> frozen `backbone` multigenome model (comparing `orthology_quota` and `density=0.5` side by side) -> Phase S2/S3 `contiguous` oriented macroblocks + tree-aware CLSB + `-fd` outgroup `spanning` corroboration (alongside `no-spanning`, `no-CLSB`, `outgroup-recovery`, `m=200`, `scale=4`, and `legacy_msu` ablations).

## 2. Panel Data and Exact Table S1 Alignment

All 10 species match the exact assembly and annotation versions listed in Ren et al. (2019) Table S3 (9 downloaded publicly from the LegumeInfo Data Store; *P. persica* v2.1 unpacked from Phytozome). Only primary chromosomes are retained (excluding unplaced scaffolds and the unanchored *L. japonicus* pseudochromosome `Lj0`), with isoforms collapsed to the longest representative protein per locus and same-strand overlaps deduplicated:

| Short | Species | Source / Version (Table S3 Exact) | Primary Chr | Deduplicated Genes | Table S1 Gene Crosswalk Hit Rate |
|---|---|---|---:|---:|---:|
| `Ad` | *Arachis duranensis* | LegumeInfo `V14167.gnm1.ann1.cxSM` | 10 (`Aradu.A01–A10`) | 35,936 | **100.00%** (4,650/4,650) |
| `Ai` | *Arachis ipaensis* | LegumeInfo `K30076.gnm1.ann1.J37m` | 10 (`Araip.B01–B10`) | 41,679 | **100.00%** (4,617/4,617) |
| `Cc` | *Cajanus cajan* | LegumeInfo `ICPL87119.gnm1.ann1.Y27M` | 11 (`Cc01–Cc11`) | 19,745 | **99.84%** (3,814/3,820) |
| `Ca` | *Cicer arietinum* | LegumeInfo `CDCFrontier.gnm1.ann1.nRhs` | 8 (`Ca1–Ca8`) | 23,550 | **100.00%** (4,814/4,814) |
| `Gm` | *Glycine max* | LegumeInfo `Wm82.gnm2.ann1.RVB6` | 20 (`Gm01–Gm20`, WGD) | 54,913 | **100.00%** (`Gm1` 4,947 + `Gm2` 4,785) |
| `Lj` | *Lotus japonicus* | LegumeInfo `MG20.gnm3.ann1.WF9B` | 6 (`Lj1–Lj6`, excl. `Lj0`) | 23,954 | **99.94%** (3,174/3,176 coord. match) |
| `Mt` | *Medicago truncatula* | LegumeInfo `A17_HM341.gnm4.ann2.G3ZY` | 8 (`Mt1–Mt8`) | 47,899 | **100.00%** (4,980/4,980) |
| `Pv` | *Phaseolus vulgaris* | LegumeInfo `G19833.gnm2.ann1.PB8d` | 11 (`Pv01–Pv11`) | 26,813 | **100.00%** (5,219/5,219) |
| `Vr` | *Vigna radiata* | LegumeInfo `VC1973A.gnm6.ann1.M1Qs` | 11 (`Vr01–Vr11`) | 18,378 | **100.00%** (4,548/4,548) |
| `Pp` | *Prunus persica* | Phytozome `Ppersica_298_v2.1` (outgroup) | 8 (`Pp01–Pp08`) | 26,600 | **100.00%** (2,497/2,497) |

- **Data engineering note**: LegumeInfo `Arachis` and `Medicago` protein FASTAs encode stop codons with `.` (35,966 / 41,612 / 733 occurrences), which causes DIAMOND v2.2.5 to hang. After `prepare_panel.py` strips trailing `.` characters, all 55 pairs of DIAMOND `blastp` (`-e 1e-5 -k 10 --sensitive`) and `pancake coll --impl power3 --repeat-number 10` complete with zero errors (16,542 raw collinear blocks).
- **Species tree and ploidy**: `tree.nwk` follows Ren et al. (2019) Fig. S1 / Fig. 2:
  `(Prunus_persica,((Arachis_duranensis,Arachis_ipaensis)A1,((Cajanus_cajan,(Glycine_max,(Phaseolus_vulgaris,Vigna_radiata)A4)A5)A6,(Lotus_japonicus,(Medicago_truncatula,Cicer_arietinum)A2)A3)A7)A8)Root;`
  `ploidy.tsv` declares only the crown-legume-internal soybean duplication `A5 -> Glycine_max (WGD, copies=2, Glycine-alpha)`. The 8 diploid legumes are 1x relative to `A8` (the shared ~58 Mya papilionoid WGD precedes `A8` on `Root -> A8`).

## 3. Independent Structural Evaluation Framework (Zero External-Solver Assumptions)

Because Ren et al. (2019) did not release MLGO's per-marker ancestral orderings, we construct a transparent, auditable structural truth benchmark directly from published **Table S1 (630 markers / 5,219 ortholog rows / 48,053 non-missing species–gene entries)** (`scripts/evaluate_structure.py`):

1. **Multi-branch parsimony-certified ancestral adjacencies**: Following the authors' script (`generate_input_Pv_Ad_Ai_Cc_Ca_Lj_Mt_Vr_Gm_Pp.sh`) retention cutoff ($\ge 50\%$ genes), we recover signed marker orders in all 10 species. At any internal node $N \in \{\text{A8}..\text{A1}\}$, a signed marker pair adjacent with identical relative orientation on **$\ge 2$ independent branches** incident to $N$ (left child clade, right child clade, outgroup complement) and without degree conflicts ($\text{deg}=1$ at both extremities) constitutes a parsimony-certified ancestral signed adjacency. These sets contain **539–598 conflict-free signed edges across `A8–A1`, covering 94.8%–98.6% of all 630 markers**:
   - `A8`: 539 edges -> 58 conflict-free certified segments (597 markers);
   - `A7`: 590 edges -> 27 segments (617 markers); `A6`: 591 -> 25 (616); `A5`: 598 -> 22 (620);
   - `A4`: 564 -> 39 (603); `A3`: 581 -> 38 (619); `A2`: 597 -> 24 (621); `A1`: 558 -> 36 (594).
2. **Four evaluation dimensions**:
   - **Purity**: (i) Weighted major-chromosome purity and per-species purity of each `A8` macroblock across the 8 diploid legumes; (ii) single-marker integrity and cross-clade concordance (Dalbergieae x Phaseoleae x Hologalegina, ~910k ortholog pairs) into the same macroblock or `A8` CAR; (iii) certified-segment CAR cohesion, ARI, homogeneity, and completeness.
   - **Adjacencies**: Certified marker pairs projected onto PANCAKE macroblocks (signs aligned via physical `ChromosomeView.blocks` orientation) to measure intra-block order/orientation fidelity, inter-block **signed and unsigned adjacency recall**, and edge-by-edge classification of model-only edges.
   - **Coverage and graph invariants**: Table S1 gene retention across stages (`macroblock_retention_rate` / `a8_placed_rate`), `car_edge_mismatch` (symmetric difference between CAR-implied edges and `state.directed_adjacencies`), `n_ambiguous`, and `n_adjacency_conflicts`.
   - **CAR counts and evolutionary events**: Per-node `n_car` (major CARs with $\ge 2$ blocks vs. singleton fragments) and branch 2-break / WGD events across all 8 ancestral nodes.

## 4. Full-Matrix Experimental Results (14 Tracked Configurations)

### 4.1 Cross-Configuration `A8` Overview (`results/eval_*.json`)

| Configuration | Macroblocks | `A8` CAR (Main+Sing.) | `A8..A1` CARs | Block Purity | Cross-Clade Same CAR | Signed Adj. Recall | Unsigned Adj. Recall | Cohesion | ARI | S1 Placed | `amb` |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`k8_orthquota` `CLSB+span`** | 120 | 35 (20+15) | `35/29/29/27/31/32/22/23` | 96.43% | 99.22% | 15/21 (71.4%) | 15/26 (57.7%) | 92.06% | 0.6377 | 75.5% | 2 |
| **`k8_orthquota` `CLSB+span+rec`** | 120 | **31 (20+11)** | `31/28/26/25/30/33/22/21` | 96.43% | **99.41%** | **17/21 (81.0%)** | **19/26 (73.1%)** | **94.52%** | 0.6477 | 75.5% | 4 |
| `k8_orthquota` `CLSB` (`no-span`) | 120 | 47 (13+34) | `47/35/34/33/33/35/24/23` | 96.43% | 99.11% | 11/21 (52.4%) | 11/26 (42.3%) | 90.61% | 0.7046 | 75.5% | 0 |
| `k8_orthquota` `no-CLSB` | 213 | 44 (18+26) | `44/35/36/35/35/36/34/27` | 98.06% | 99.25% | 19/29 (65.5%) | 19/32 (59.4%) | 90.05% | 0.6821 | 67.8% | 0 |
| `k8_orthquota` `CLSB+span (m=200)` | 80 | 32 (15+17) | `32/25/25/25/25/26/20/22` | 96.45% | 99.23% | 11/16 (68.8%) | 13/19 (68.4%) | 97.65% | 0.7058 | 73.2% | 0 |
| `k8_orthquota` `legacy_msu` | 76 | 28 (12+16) | `28/24/26/29/28/25/22/20` | 97.80% | 99.38% | n/a | 9/20 (45.0%) | 94.16% | 0.6350 | 70.3% | 0 |
| **`k8_density` `CLSB+span`** | 74 | 23 (9+14) | `23/21/22/25/24/24/23/20` | 97.12% | 99.99% | 9/11 (81.8%) | 11/13 (84.6%) | 97.91% | 0.7380 | 63.6% | 1 |
| **`k8_density` `CLSB+span+rec`** | 74 | **22 (8+14)** | `22/20/21/22/23/23/23/18` | 97.12% | **99.99%** | **10/11 (90.9%)** | **12/13 (92.3%)** | **99.07%** | **0.7404** | 63.6% | 1 |
| `k8_density` `CLSB` (`no-span`) | 74 | 27 (7+20) | `27/26/27/26/25/26/23/23` | 97.12% | 99.99% | 6/11 (54.5%) | 7/13 (53.8%) | 92.58% | 0.7302 | 63.6% | 0 |
| `k8_density` `no-CLSB` | 162 | 36 (15+21) | `36/36/37/27/30/35/34/22` | 99.39% | 99.70% | 9/15 (60.0%) | 10/15 (66.7%) | 83.49% | 0.7728 | 49.9% | 3 |
| `k8_density` `CLSB+span (m=200)` | 55 | 24 (11+13) | `24/21/21/17/17/24/24/19` | 97.55% | 99.99% | 9/11 (81.8%) | 10/13 (76.9%) | 97.15% | 0.7173 | 59.1% | 1 |
| `k8_density` `legacy_msu` | 31 | 12 (6+6) | `12/12/12/12/11/11/12/12` | 99.23% | 100.00% | n/a | 8/9 (88.9%) | 99.05% | 0.6632 | 47.4% | 0 |
| `k4_orthquota` `CLSB+span+rec` | 121 | 30 (25+5) | `30/23/23/22/26/27/22/21` | 97.02% | 99.77% | **19/19 (100.0%)** | 19/27 (70.4%) | 92.83% | 0.6740 | **80.1%** | 2 |
| `k4_density` `CLSB+span+rec` | 73 | 21 (12+9) | `21/21/22/22/23/23/24/20` | 97.38% | 99.99% | 12/16 (75.0%) | 16/17 (94.1%) | 98.67% | 0.6840 | 65.6% | 1 |

### 4.2 Per-Node Adjacency and CAR Breakdown Across All 8 Internal Ancestral Nodes (`A8–A1`)

| Node | Lit. $n$ | S1 Segments | OQ CAR | OQ Signed | OQ Unsigned | Density CAR | Density Signed | Density Unsigned |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `A8` | 9 | 58 | 31 (20+11) | 17/21 (81.0%) | 19/26 (73.1%) | 22 (8+14) | 10/11 (90.9%) | 12/13 (92.3%) |
| `A7` | 9 | 27 | 28 (18+10) | 18/28 (64.3%) | 19/34 (55.9%) | 20 (10+10) | 15/16 (93.8%) | 16/17 (94.1%) |
| `A6` | 9 | 25 | 26 (18+8) | 18/28 (64.3%) | 21/34 (61.8%) | 21 (10+11) | 17/18 (94.4%) | 18/19 (94.7%) |
| `A5` | 9 | 22 | 25 (17+8) | 20/29 (69.0%) | 24/35 (68.6%) | 22 (14+8) | 19/22 (86.4%) | 20/22 (90.9%) |
| `A4` | 10 | 39 | 30 (19+11) | 13/22 (59.1%) | 17/27 (63.0%) | 23 (14+9) | 16/21 (76.2%) | 17/21 (81.0%) |
| `A3` | 9 | 38 | 33 (18+15) | 15/28 (53.6%) | 16/32 (50.0%) | 23 (11+12) | 14/15 (93.3%) | 16/17 (94.1%) |
| `A2` | 9 | 24 | 22 (14+8) | 15/32 (46.9%) | 19/39 (48.7%) | 23 (11+12) | 11/17 (64.7%) | 13/18 (72.2%) |
| `A1` | 10 | 36 | 21 (16+5) | 21/32 (65.6%) | 24/38 (63.2%) | 18 (11+7) | 10/17 (58.8%) | 12/18 (66.7%) |

## 5. Deep Structural Diagnostics: Purity, Adjacencies, and CAR Fragmentation

### 5.1 Per-Species Block Purity and `orthology_quota` Rescue of *Medicago truncatula*

Auditing chromosomal purity across all evaluable `A8` macroblocks for each of the 8 diploid legumes reveals two clear biological and engineering patterns:

| Species | OQ Purity / Genes / 100% Pure Blocks | Density Purity / Genes / 100% Pure Blocks | Density `no-CLSB` Purity / Genes |
|---|---|---|---|
| `Pv` | **97.40%** (4,038; 52/65) | **99.62%** (3,982; 35/37) | 99.73% (3,016) |
| `Vr` | **95.51%** (3,454; 49/62) | **98.99%** (3,479; 33/36) | 99.69% (2,614) |
| `Ad` | **97.88%** (3,532; 52/65) | **99.59%** (2,944; 34/35) | 100.00% (2,527) |
| `Ai` | **97.22%** (3,555; 54/67) | **97.35%** (2,607; 29/33) | 100.00% (2,250) |
| `Mt` | **97.52%** (3,832; 53/66) | **100.00%** (1,191; 24/24) | 100.00% (869) |
| `Ca` | **97.85%** (3,725; 57/67) | **99.60%** (3,705; 34/36) | 99.72% (2,822) |
| `Lj` | **98.94%** (2,358; 48/52) | **100.00%** (2,050; 26/26) | 100.00% (1,651) |
| `Cc` | **87.35%** (2,648; 36/53) | **81.14%** (2,677; 14/31) | 95.99% (2,119) |

1. **Purity loss concentrates in the *Cajanus cajan* v1.0 draft pseudomolecules**: Current `k8_orthquota` and `k8_density` achieve only **87.35%** and **81.14%** purity on `Cc`, whereas excluding `Cc` raises 7-species combined purity to **97.41%** and **99.27%**. This aligns with the fragmented pigeonpea synteny tracks in Ren et al. (2019) Fig. 6f, indicating that private draft assembly misjoins—not cross-clade CLSB chimerism—are the dominant source of impurity. An earlier diagnostic ablation flagging `Cc` under `scaffold_genomes` reduced `density` `A8` to 19 CARs; that ablation serves as mechanistic evidence rather than a tuning setting for the primary protocol.
2. **`orthology_quota` remedies gene-density-driven dropout in *Medicago truncatula***: Because *M. truncatula* (47,899 genes) carries **2.6x** the annotated gene density of *V. radiata* (18,378 genes), `density` retains only 1,191 `A8` Table S1 genes in `Mt` and emits **14 spurious `family_loss` events** on `A2 -> Mt`. `orthology_quota` restores `Mt` `A8` coverage by **3.22x to 3,832 genes** at **97.52%** purity while reducing `A2 -> Mt` `family_loss` to **0**. This represents an explicit coverage-vs.-precision trade-off rather than uniform superiority on purity alone.

### 5.2 Intra-Block and Inter-Block Signed Adjacency Audit

- **High intra-block order and orientation fidelity**: Among evaluable intra-block certified marker pairs at `A8`, `k8_orthquota` preserves orientation in **346/366 = 94.5%** of pairs and `k8_density` in **326/340 = 95.9%**. Across all doubly mapped certified edges at `A8`, **401/407 = 98.5%** (`orthology_quota`) and **361/363 = 99.4%** (`density`) colocalize within the same `A8` CAR.
- **Model-only edges must be audited individually rather than counted blindly as false positives**: Among the 16 comparable signed edges emitted by `density` at `A8`, 10 directly match certified edges, 2 are orientation mismatches against certified edges, 3 have single-branch signed extant support, and 1 has single-branch unsigned support (zero unobserved edges). Among the 40 comparable signed edges emitted by `orthology_quota`, 17 match certified edges; the remaining 23 break down into 2 orientation mismatches vs. certified edges, 8 single-branch signed extant edges, 7 single-branch orientation mismatches, and **6 edges unobserved as adjacent in Table S1**, which remain unadjudicated rather than claimed as true positives.
- **Outgroup spanning and recovery decisively polarize the root**: Without spanning (`nospan`), `A8` signed recall drops to **52.4% / 54.5%** with **47 / 27** CARs; enabling node-relative outgroup corroboration and recovery lifts recall to **81.0% / 90.9%** and tightens CAR counts to **31 / 22**. The current spanning audits record **41** (`orthology_quota`) and **18** (`density`) corroborated pairs—reflecting node-relative outgroups across the tree rather than *P. persica* alone.

### 5.3 Why CAR Counts Are 22–31 Rather Than the Published `n=9`

1. **Algorithmic philosophy (open local evidence vs. global MLGO forced closure)**: Even on the publication's own 630 Table S1 markers, conflict-free multi-branch parsimony-certified adjacencies assemble only **58 ancestral segments at `A8`** (`A7=27`, `A5=22`, `A2=24`). MLGO extrapolates across gene-poor centromeric intervals and weak-support conflicts via maximum likelihood to force $n=9$ complete chromosomes. Under Hard Rule #7, PANCAKE outputs **22 CARs (8 main + 14 singleton)** on `k8_density` (**12 CARs = 6 main + 6 singleton** on `legacy_msu`)—substantially more contiguous than the 58-segment parsimony skeleton without forcing closure—while its major CARs closely correspond to the ancestral linkage groups in Ren et al. (2019) Fig. S3 (e.g., `Pv07+Ad.A09+Mt1+Lj5`, `Pv02+Ad.A05+Mt5+Lj2`, `Pv11+Ad.A03+Mt4+Lj3`, `Pv03+Ad.A01+Mt4+Lj4`, `Pv09+Ad.A08+Mt3+Lj1`).
2. **Higher coverage entails more local interleaving and open fragments**: Current `orthology_quota` yields **31 CARs (20+11)** at `A8` versus **22 (8+14)** for `density` (`A1`: **21 vs. 18**; `A8` ambiguity count: **4 vs. 1**), consistent with pericentromeric nested inversions and micro-rearrangements. A-B-A satellite abstraction is explicitly disabled in this panel protocol so this Pareto trade-off is preserved transparently.
3. **Key evolutionary events**:
   - `A5 -> Glycine_max`: All primary configurations detect the recent soybean **WGD (`wgd=1`)** projected onto `Gm01–Gm20`; `density` additionally records 1 candidate RCT on this branch.
   - `k8_orthquota` records 1 candidate RCT each on `A3 -> Lotus_japonicus` and `A2 -> Medicago_truncatula` (and does not reproduce an earlier `A8 -> A1 rct=1` call, which is therefore withdrawn).
   - `k8_density` records 1 inversion on `A4 -> Phaseolus_vulgaris` and 1 inversion on `A3 -> Lotus_japonicus`. Extant leaf CAR counts do not match true chromosome counts in every species (e.g., `density`: `Mt=5`, `Pp=5`; `orthology_quota`: `Vr=10`), so leaf counts are reported literally rather than claimed as 100% exact.

## 6. Diagnostic Figures and Native HTML Reports

### 6.1 Multi-Dimensional Evaluation Summary Figure

![Ren 2019 independent reproduction four-panel summary](figures/legume_ren2019_summary.png)

### 6.2 Native Karyotype-Evolution Tree (`k8_orthquota`, Focal Node `A8`)

![PANCAKE legume karyotype evolution tree](figures/karyotype_tree_k8_orthquota.png)

### 6.3 Native `pancake report` HTML Triplets

- **Protocol default (`k8_orthquota`, 690 families / 5,530 instances / plain fraction 90.22%)**:
  - [`html/legume_ren2019_orthquota_qc.html`](html/legume_ren2019_orthquota_qc.html) (`pancake report atlas`)
  - [`html/legume_ren2019_orthquota_evolution.html`](html/legume_ren2019_orthquota_evolution.html) (`pancake report evolution`, focal node `A8`)
  - [`html/legume_ren2019_orthquota_filmstrip.html`](html/legume_ren2019_orthquota_filmstrip.html) (`pancake report filmstrip`)
- **High-precision backbone control (`k8_density`, 453 families / 2,992 instances / plain fraction 94.15%)**:
  - [`html/legume_ren2019_density_qc.html`](html/legume_ren2019_density_qc.html)
  - [`html/legume_ren2019_density_evolution.html`](html/legume_ren2019_density_evolution.html)
  - [`html/legume_ren2019_density_filmstrip.html`](html/legume_ren2019_density_filmstrip.html)

## 7. Reproduction Commands

```bash
cd benchmarks/legume_ren2019
bash run.sh full   # End-to-end download, prep, 55 pairs BLAST+coll, multigenome, 14 evals, score, HTMLs, figures
bash run.sh check  # Verify deliverables, adjacency/ARI/coverage gates, protocol flags, 0 graph mismatches, HTML sync
```
