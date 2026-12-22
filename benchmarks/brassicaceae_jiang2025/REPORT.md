# Brassicaceae (Jiang et al. 2025) Expanded-Panel and CLSB Benchmark Report

> **2026-12-09 pre-fix audit revision**: This benchmark reports CAR (Contiguous
> Ancestral Region) counts and model adjacency states rather than verified biological
> chromosome counts or event accuracies. Published karyotypes serve as structural
> references rather than complete gene-level ground truth. Overly strong phrasing in
> earlier drafts ("only 1 away from the paper", "outperforms across the board",
> "exact match", and "joint *Aethionema* + *Gynandropsis* spanning corroboration")
> was corrected based on cached artifacts, official ancestor tables, and stage-by-stage
> evidence audits. All pre-fix numbers are preserved for regression tracking; matching
> published chromosome counts by forced closure is never an acceptance criterion.

> **2026-12-09 post-P0 and partial-signature re-evaluation**: Sections 4 and 5.1–5.3
> preserve the pre-fix baseline; the subsequent implementation, structural comparison,
> and mixed results appear in §5.5. Improvements in evidence retention and graph
> consistency do not automatically imply improvements in CAR counts or key events.
>
> **2026-12-09 evaluation-metric revision and Phase C**: `candidate_observed` in §5.7
> reflects only the legacy evaluator's type+path candidates and must not be read as
> recovered biological events; revised event calls, common-denominator comparisons,
> and node-relative outgroup recovery appear in §5.8, and updated HTML reports in §6.
>
> **2026-12-18 unified-benchmark alignment**: Sections 1–10 chronicle the developmental
> progression from 2026-12-08 through 2026-12-16 (`19 -> 26 -> 29 -> 34` genomes).
> Final resolution-independent rubric scoring (`brassicaceae_jiang2025_v1.0`, `RI_100`)
> and formal cross-tool comparisons against AGORA 3.1 are summarized in [`README.md`](README.md)
> (`results/scored/scoreboard.tsv`, `results/scored/common/scoreboard.tsv`) and frozen
> in the unified 9-benchmark report (`../results/cross_benchmark_report.json`:
> PANCAKE `pancake_default` `RI_100 = 91.14`, `RI_100_singleton_debiased = 91.14`,
> `ACBK ARI = 0.9988`, `8` CARs; AGORA `plants` `RI_100 = 74.39`; common-gene
> intersection `ARI = 0.9988` vs `0.7007` across `13,150` shared `ACBK` genes).

## 1. Experimental Objectives

Using the expanded `data/ACK_RAW/` dataset completed on 2026-12-08 (36 entries / 35 species staged locally), we established an independent Brassicaceae testbed ([Jiang et al. 2025, *Nature Communications* 16:4631](https://doi.org/10.1038/s41467-025-59640-2)) to systematically compare:

1. **Panel expansion**: The original 10/11-species panels (`ACK_core10`, `ACK_core11_Ggyn`) vs the expanded 19-species panel (`ACK_expanded19`, adding basal outgroup *Aethionema arabicum* and 7 cross-clade diploid anchors) and its 17-species ingroup-only view (`ACK_expanded17_ingroup`);
2. **Legacy route vs contiguous + CLSB route**:
   - **Legacy route (`legacy_msu`)**: Global-signature MSU + 8-pass patch chain + undirected Sankoff frozen under `pancake/ancestral/legacy/`;
   - **New route (`contiguous`)**: Phase S2/S3 directed contiguous macro-blocks + weighted Kendall macro-orientation + native directed 2-break engine, further extended with **tree-aware CLSB (Clade-Level Shared Boundary)** merging and `-fd` `spanning` positive outgroup arbitration.

## 2. Expanded 19-Genome Panel Design

Building on the original 11 species (`data/_cache/ack_core11_ggyn/`, 66 cached `.coll` pairs), 8 key diploid/outgroup genomes were added incrementally (124 incremental DIAMOND `blastp` + `pancake coll --impl power3 --repeat-number 10` pairs; 190 `.coll` pairs and 36,007 raw blocks in total):

| Clade | Added Species | Primary Seqs / Genes | Role |
|---|---|---:|---|
| Outgroup (Aethionemeae) | *Aethionema arabicum* | 11 LGs / 21,619 | Sister outgroup to core Brassicaceae paired with *Gynandropsis* in the paper; polarizes `ACBK 5–8` |
| Brassicodae (Lineage II) | *Eutrema salsugineum* | 20 seqs / 26,601 | Represents 3 tribes alongside *Thlaspi* and *Isatis* |
| Lineage III (Alysseae) | *Meniocus linifolius* | 7 chr / 31,031 | Pairs with *Tetracme*, removing the Lineage III single-leaf bottleneck |
| Camelinodae (Erysimeae) | *Erysimum cheiranthoides* | 8 chr / 24,916 | Added 2026-12-08; fills the basal Camelinodae `n = 8` anchor |
| Camelinodae (Cardamineae) | *Cardamine hirsuta* | 21 seqs / 27,977 | Fills the Cardamineae `n = 8` anchor |
| Camelinodae (Crucihimalayeae) | *Crucihimalaya lasiocarpa* | 9 seqs / 24,141 | Added 2026-12-08 (`cla1s`); fills the Crucihimalayeae `n = 8` anchor |
| Camelinodae (Camelineae) | *Camelina hispida* | 7 chr / 41,355 | Added 2026-12-08 (`chi1s`); pairs with *C. neglecta* |
| Camelinodae (Arabidopsis) | *Arabidopsis halleri* | 8 chr / 35,853 | Pairs with *A. lyrata*, preventing private *A. thaliana* inversions from causing symmetric ties |

> **Pre-optimization engineering baseline (re-measured 2026-12-09)**: The 19-genome, `K = 8`, `--min-block-density 0.5` end-to-end multigenome run was independently re-measured with `/usr/bin/time -v` at **7:20.15** wall time and peak RSS **10,095,900 KiB = 9.63 GiB (10.34 GB)**, consistent with the earlier 7m 17s / ~9.4 GB record. Post-optimization Phase 0–3 results appear in §7.4. The 26.2 GB figure for `min_block_density = 0.0` remains an unverified historical record from before memory optimization; see §5.7 for the post-memopt `d = 0.0` run.

## 3. Tree-Aware CLSB Algorithm (`pancake/ancestral/contiguous.py`)

`condense_contiguous_blocks` introduces a two-step, patch-free condensation controlled by a single boolean flag `KaryotypeConfig.clsb_merge=True`:

1. **Missing-atom absorption**: An atom absent from at most 1 reference genome that uniquely matches a single full-reference-signature block across the remaining reference genomes is absorbed directly into that block, preventing single-genome `None` gaps from fragmenting macro-blocks.
2. **Tree-aware CLSB merging (`_merge_clsb_chains`)**: When `len(ref_genomes) >= 3`, a directed extremity join `((b1, e1), (b2, e2))` is merged only if it satisfies all three criteria:
   - **High coverage**: Co-oriented and adjacent in `>= max(2, ceil(0.6 * len(ref_genomes)))` ingroup diploid reference genomes;
   - **Cross-clade (tree-aware)**: Supporting species span **>= 2 independent major clades** below the ingroup MRCA (descending past pectinate single-leaf stems to the first balanced split), strictly protecting lineage-specific fusions such as private `Camelineae` or `Brassicodae` events;
   - **Uncontested extremities**: Neither extremity has any competing join supported by >= 2 reference genomes, strictly protecting all clade-shared RCTs and EEJs.

Deterministic tie-ordering for tied directed votes in `spanning` outgroup arbitration was also fixed (ties remain open per Hard Rules #3 and #7).

## 4. Pre-Fix Baseline: Legacy vs Contiguous (±CLSB / ±spanning) Measurements

> This table is frozen as the pre-fix baseline and does not reflect the later partial-signature or v3 code; see §5.5 and §9.2 for updated results.

Numbers in parentheses are published reference chromosome counts from Jiang et al. 2025 Fig. 1d / Fig. 2: `ACBK = 8`, `Brassicodae (AKII) = 7`, `Camelinodae (AKI/tAKI) = 8`, `Camelineae = 8`, and `Arabidopsis = 8`. Every PANCAKE cell reports **`len(kn.chromosomes)` (CAR count)** rather than verified complete chromosome counts; `fission/fusion` counts reflect model adjacency loss/gain labels and must not be read directly as biological event counts.

| Panel | Route | Blocks (CLSB) | `Brassicoideae` | `Core_L1_L4` | `Core_L1_L3` | `LineageIII` | **`ACBK` (8)** | **`Brassicodae` (7)** | **`Camelinodae` (8)** | **`Camelineae` (8)** | **`Arabidopsis` (8)** | Adj. Loss / Gain / Fam. Loss | Native 2-Break |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| `ACK_core10` | `legacy_msu` | 47 | 23 | 16 | 16 | — | 11 | 8 | 9 | 8 | 8 | 32 / 72 / 10 | — |
| `ACK_core10` | `contiguous (no CLSB)` | 77 | 15 | 17 | 18 | — | 19 | 11 | 16 | 15 | 14 | 62 / 156 / 19 | `inv=2, rct=2` |
| `ACK_core10` | `contiguous + CLSB` | 66 (`77->66`) | 14 | 16 | 16 | — | 17 | 11 | 14 | 11 | 12 | 38 / 139 / 13 | `inv=1` |
| `ACK_core11_Ggyn` | `legacy_msu` | 45 | 9 | 10 | 10 | — | 10 | 8 | 9 | 8 | 8 | 47 / 68 / 10 | `wgd=1` |
| `ACK_core11_Ggyn` | `contiguous (no CLSB)` | 70 | 14 | 14 | 14 | — | 16 | 11 | 13 | 12 | 12 | 56 / 150 / 15 | `rct=4, inv=1, wgd=1` |
| `ACK_core11_Ggyn` | `contiguous + CLSB` | 61 (`70->61`) | 11 | 13 | 13 | — | 14 | 11 | 11 | 9 | 9 | 33 / 129 / 10 | `rct=2, wgd=1` |
| `ACK_expanded19` | `legacy_msu` | 45 | 10 | 10 | 10 | 15 | 10 | 11 | 9 | 8 | 8 | 77 / 107 / 37 | `wgd=1` |
| `ACK_expanded19` | `contiguous (no CLSB)` | 56 | 9 | 9 | 10 | 14 | 9 | 9 | 9 | 8 | 8 | 60 / 134 / 26 | `rct=1, inv=1, wgd=1` |
| `ACK_expanded19` | `contiguous + CLSB` | 35 (`56->35`) | 10 | 10 | 11 | 11 | 10 | 9 | 9 | 8 | 8 | 24 / 81 / 16 | `inv=1, wgd=1` |
| **`ACK_expanded19`** | **`contiguous + CLSB + span`** | **35 (`56->35`)** | **9** | **9** | **10** | **11** | **9** | **9** | **9** | **8** | **8** | **26 / 77 / 16** | **`rct=1, inv=1, wgd=1`** |
| `ACK_expanded17` (no outgroup) | `legacy_msu` | 35 | 18 | 14 | 14 | 15 | 11 | 12 | 9 | 8 | 8 | 57 / 70 / 34 | — |
| **`ACK_expanded17` (no outgroup)** | **`contiguous + CLSB`** | **32 (`41->32`)** | **10** | **10** | **10** | **11** | **9** | **9** | **9** | **8** | **8** | **23 / 52 / 17** | **`rct=1, inv=1`** |

## 5. Pre-Fix Audit: Descriptive Outcomes, Structural Divergences, and Evidence Bottlenecks

### 5.1 Conclusions Supported by the Pre-Fix Baseline

1. The new route replaces the legacy MSU patch chain with **35 CLSB macro-blocks** (`56 -> 35`), reducing CAR counts and model adjacency turnover at several deep nodes relative to `legacy_msu`. This reflects improved representation and partition compactness, not yet proven structural accuracy gains.
2. On `ACK_expanded19`, the primary route yields `ACBK = 9`, `Brassicodae = 9`, `Camelinodae = 9`, `Camelineae = 8`, and `Arabidopsis = 8` CARs. Matching the count `8` at the latter two nodes does not by itself verify recovery of the `tAKI` structure.
3. Differences between the 19- and 17-genome views describe sampling sensitivity rather than a strict single-variable outgroup ablation, because the 19-genome arm enabled `spanning` while the 17-genome arm did not, and the reference set also changed. A four-arm design (`19-no-span / 19-span / 17-no-span / 17-span`) is required to isolate outgroup effects.
4. On branch `ACBK -> Camelinodae`, the pipeline detects `B06:t~B08:t + B07:t~B13:h -> B06:t~B07:t + B08:t~B13:h`. Projection onto native official `ACBK` coordinates maps `B06/B08/B09/B10/B14` to `ACBK7` and `B07/B13` to `ACBK8`, matching `ACBK/7_8/RCT` at the **chromosome-pair level**. Because flanking *Cardamine* markers (`AK1_1/AK1_2`) were not yet mapped across annotations, this could not yet be claimed as breakpoint-level reproduction.

### 5.2 Structural Divergences from Published Reference Ancestors

Reference ancestors are taken from [Jiang et al. 2025](https://doi.org/10.1038/s41467-025-59640-2) and the [official ancestor data repository](https://github.com/SunPengChuan/Ancestral_Brassicaceae_Karyotype/tree/main/ancestors). Numbers below come from the cached `multigenome_k8` run under the same configuration; published catalogs are not exhaustive genome-wide ground truth, so unlisted candidates are not automatically counted as false positives.

| Node / Branch | Published Ref. | Pre-Fix Result | Pre-Fix Assessment |
|---|---:|---:|---|
| `ACBK` | 8 | **9 CAR** | `ACBK4` remains split; `ACBK7/8` recover only part of reference intervals |
| `Camelinodae` / AKI | 8 | **9 CAR** | `ACBK/7_8/RCT` is a chromosome-pair candidate hit; `ACBK4` fragmentation persists |
| `Brassicodae` / AKII | 7 | **9 CAR** | Neither `ACBK/5_8/EEJ` nor `preAKII/6_7/RCT` reconstructed |
| `Coluteocarpeae_Isatideae` | 7 | **8 CAR** | Count closer, but complete AKII not recovered |
| `Camelina` ancestor | 7 | **10 CAR** | `tAKI/4_6/EEJ` not reconstructed; omitted from early `TARGETS` |
| `Camelineae`, `Arabidopsis` | 8 | **8 CAR** | Second RCT (`AKI -> tAKI`) not detected; matching count != matching structure |
| `Arabidopsis -> A. thaliana` | 3 EEJ + 2 RCT; `n = 5` | Leaf `n = 5` | Event combination not recovered; reported as adjacency turnover + `family_loss` |

Two specific diagnostics from projection onto official reference coordinates:

- On `ACBK4`, `B04 -> B15 -> B16 -> B18 -> B12 -> B21` map sequentially across a contiguous reference span. The chain assembles in descendant nodes but splits at the `ACBK` root—a **node-level recovery candidate** requiring raw-block and outgroup adjudication rather than forced merging.
- Using 1-to-1 mappable native *Thlaspi* / *Megadenia* anchors, `ACBK` root blocks carried approximately **49% / 36%** of official `ACBK7` / `ACBK8` reference anchors—a coverage diagnostic demonstrating that "9 vs 8" understated the remaining structural gap.

### 5.3 Stage-by-Stage Evidence Audit

1. **Raw block pre-filtering**: Only `4,442` of `36,007` raw blocks entered `ColumnModel` (**12.3%**); `31,565` were rejected by density and related filters. Thus `full_channel.complete=true` indicates completeness relative to the filtered model, not the raw `.coll` files.
2. **Near-full reference signature bottleneck**: Among `640` atoms, `251` met the `>= 17/18` reference-genome threshold and entered macro-blocks, whereas **389 (60.8%) were excluded**, including `223` present in `>= 10` reference genomes with `>= 120` total reference columns. This rule systematically favored universally conserved cores while dropping breakpoint flanks and clade-specific segments.
3. **Published marker survival**: Of `37` markers linked to panel species, `13` lacked cross-annotation mapping (`unknown`); among the remaining `24`, only **1** had both flanking anchors enter the final 35 blocks. Thirteen of 24 lost at least one side before or inside `ColumnModel`, while most others stopped in overlays or excluded atoms.
4. **High-density evidence can also be lost**: `AK17` had a 1,449-anchor raw block in *Eutrema*–*Megadenia* with ~0.79 density on both sides spanning the published breakpoint, yet ended up in overlays / excluded atoms. Conversely, `AK14`-associated blocks were rejected mainly by the density filter. These two failure modes require distinct fixes rather than globally lowering density thresholds.
5. **Actual `spanning` outgroup scope**: All 6 corroborated pairs came solely from *Gynandropsis_gynandra*. *Aethionema_arabicum* was not in root `basal_outgroups` and was never evaluated by `spanning`; the earlier claim of "joint corroboration by both outgroups" was retracted. Moreover, `spanning` ran only after macro-blocks were fixed and could not recover previously dropped evidence.
6. **Adjacency-graph vs CAR inconsistency**: Only 6 of 9 directed adjacencies at `ACBK` entered the final CARs; 3 were discarded by greedy assembly during degree conflicts around `B08/B09/B10/B14` yet still fed branch-event computation. The contiguous exporter also hardcoded `n_ambiguous = 0`, making "zero ambiguity" an invalid quality metric.
7. **Event terminology**: `fission` and `fusion` labels were emitted directly from adjacency loss/gain; 26 `fission` calls cannot be interpreted as 26 confirmed biological fissions or compared directly against the paper's "no fission" claim.

### 5.4 Remediation Order Constraints

Subsequent fixes followed a strict dependency order: first establish evaluator and graph-consistency invariants, next address partial-signature and sparse-evidence retention, and finally tackle node-relative outgroups, joint adjacency inference, and event typing. Acceptance prioritizes structural coverage, adjacencies, key events, and observable denominators, with CAR count treated as secondary; under weak or tied evidence the pipeline must continue outputting `fragment`/`unknown`/`ambiguous` rather than forcing closure to 8 or 7.

### 5.5 Post-P0 and Partial-Signature Re-Evaluation

The P0/P1 commits modified only `pancake.ancestral` and the benchmark harness, directly reusing the same `multigenome_k8/atoms.tsv` without altering `pancake.coll`, `ColumnModel`, `backbone`, or density filtering (memory optimization was merged separately in five earlier `memopt` commits; see §7.4). Thus this checkpoint isolated partial-signature retention without recovering evidence lost upstream of `ColumnModel`.

**Implemented changes**:

1. Renamed `n_chr` to `n_car` in the benchmark, added `Camelina = 7` and `Coluteocarpeae_Isatideae = 7` references, and added official `ACBK/AKI/tAKI/AKII/preAKII` coverage, gap, block/CAR purity, signed/unsigned adjacency, key-event path, and stage-by-stage marker audits.
2. Stratified atoms into `core`, `clade_partial`, and `sparse`. With 18 references, `core` still required `>= 17` references; `clade_partial` required `>= 9` references, `>= 2` independent clades, and `>= 120` signature-group columns. Partial and core blocks were grouped separately, retaining the `clade_partial` tag after mixed CLSB merges.
3. Re-extracted accepted adjacencies after CAR assembly; discarded edges were written to `adjacency_conflicts.tsv`, multi-copy states outside WGD scopes recorded `copy_conflict`, branch events consumed accepted edges only, and `n_ambiguous` summed incoming-branch Sankoff ties plus node graph conflicts.
4. Added `scripts/evaluate_structure.py`. Missing literature crosswalks stay `unknown`, `preAKII <-> Core_L1_L4` is explicitly flagged `approximate`, and model-only adjacencies are recorded as unadjudicated rather than false positives.

**Evidence retention met targets, but CAR fragmentation increased**:

| Metric | Pre-Fix Main Route | Post-P0/P1 Route | Assessment |
|---|---:|---:|---|
| Macro-blocks before / after CLSB | 56 / 35 | 239 / 200 | Higher evidence retention, more fragmented representation |
| Atoms entering macro-blocks | 251 / 640 | **484 / 640 (75.6%)** | `core` 251 + `clade_partial` 233 |
| Previously excluded atoms (`>= 10` refs, `>= 120` cols) | 0 / 223 | **223 / 223** | All well-supported partial signatures recovered |
| 15/18 and 16/18 reference atoms | All excluded | **50/50, 86/86 retained** | No longer silently dropped by near-full reference gate |
| Evaluable markers with both flanks in blocks | 1 / 24 | **5 / 24** | 13 cross-annotation `unknown` markers unchanged |
| ACBK graph: proposed / accepted / conflict edges | 9 / 6 / 3 (unexported) | **21 / 17 / 4** | All discarded edges explicitly audited |
| ACBK `n_ambiguous` | Hardcoded 0 | **5** | 4 graph conflicts + 1 incoming-branch tie |

The remaining 156 excluded atoms (34 below 120 columns, 7 below 2 clades, 115 below reference-coverage threshold) each retained an explicit `unknown` reason rather than being interpreted as biological absence.

| Node | Published Ref. | Pre-Fix CAR | Post-P0/P1 CAR | Assessment |
|---|---:|---:|---:|---|
| `ACBK` | 8 | 9 | **16** | Coverage improved, but root remained heavily fragmented |
| `Brassicodae` / AKII | 7 | 9 | **15** | Complete AKII not recovered |
| `Coluteocarpeae_Isatideae` | 7 | 8 | **11** | Count divergence widened |
| `Camelinodae` / AKI | 8 | 9 | **12** | Unresolved fragments and conflicts persisted |
| `Camelineae` | 8 | 8 | **8** | Count match only; does not prove `tAKI` structure |
| `Camelina` | 7 | 10 | **11** | EEJ still unrecovered |
| `Arabidopsis` | 8 | 8 | **10** | Count diverged; no forced closure applied |

**Concrete structural gains and boundaries**:

- Native official `ACBK` anchor coverage rose to **2,295 / 3,934 = 58.3%** on `ACBK7` and **943 / 2,107 = 44.8%** on `ACBK8` (vs ~49% / 36% pre-fix). Other reference chromosomes still had substantial cross-annotation `unknown` fractions.
- `ACBK -> Camelinodae` retained one RCT type+path candidate, while *Cardamine* `AK1_1/AK1_2` remained `unknown`.
- Neither the second RCT (`AKI -> tAKI`) nor `tAKI -> Camelina` `4_6/EEJ` was recovered. Both flanks of `AK8_1` entered `B26` (insufficient to prove the EEJ), while one flank of `AK8_2` remained in overlays.
- The strict gap-free reference adjacency denominator remained small; full signed/unsigned comparisons were stored in the evaluation artifacts.

**Consistency and reproducibility checks**:

- Real 19-genome invariants: **0** CAR/accepted-edge mismatches, **0** unaudited discarded edges, **0** events using unaccepted edges.
- `.venv/bin/python -m pytest tests -q`: **560 passed**.
- All four panels were reconstructed with `run_multigenome.py` and scored with `evaluate_structure.py`; duplicate runs of `evaluate_structure.py` matched SHA-256 byte-for-byte across the JSON and five TSVs.
- Structural evaluation ran in ~5.46 s with peak RSS 385,796 KiB (376.8 MiB) on cached ancestral inputs (distinct from full multigenome memory in §7).

Conclusion at this checkpoint: **P0 graph consistency and partial-signature retention landed, but structural reconstruction was not yet acceptable**, requiring non-contiguous signature splitting, raw-block recovery, node-relative outgroups, and improved adjacency inference without dropping `clade_partial` or blindly bridging low-confidence gaps.

**Root-cause audit addendum (post-revert inspection, 2026-12-09)**:

1. **Non-contiguous same-signature intervals and spurious 2-block cycles**: `condense_contiguous_blocks` bucketed atoms purely by global chromosome signature without splitting physically non-contiguous intervals and emitted leaf adjacencies from both `(order, run_seq)`. Interleaved `A -> B -> A` blocks (e.g., `B02/B10` cycles at `ACBK` and three-part `B29` causing all three degree conflicts around `B11/B12/B14/B29`) emitted both `h~h` and `t~t` edges on a single diploid chromosome, creating spurious 2-block cycles that crowded out true adjacencies (accounting for both `reference_only` missing edges at `ACBK`).
2. **Outgroup scope and open `spanning` loop**: `_basal_outgroup_leaves` inspected only one level below the root, leaving *Aethionema arabicum* inside ingroup `ref_genomes` (fragmenting ingroup signatures and omitting it from `spanning`); `spanning` also returned undirected pairs without feeding directed corroboration into `reconstruct_directed_nodes(corroborated_directed=...)`.
3. **Upstream BED isoform inflation × `min_block_density = 0.5`**: Reused 11-species BEDs had not deduplicated overlapping isoforms (*A. thaliana* 43.5% of 48,147 rows, *A. lyrata* 24.4%, *C. rubella* 22.8%, *G. gynandra* 14.1%), causing whole-arm orthologous blocks (`A. halleri × A. thaliana` 105/113, *A. lyrata* × *G. gynandra* 0/165, *A. lyrata* × *A. alpina* 0/89) to fall to `d ≈ 0.45–0.49 < 0.5` and be rejected.
4. **Reverted off-track branch (`fix/clsb-partial-condensation`, archived only)**: Relaxing the CLSB denominator to same-chromosome `pair_obs`, exempting single-clade competition, and breaking ties lexicographically welded across `ACBK/7_8/RCT` (`B18/B16/B30`, dropping the RCT candidate from `1 -> 0` and creating false 2-copy diploid ancestors) while silently hiding exact `13 vs 13` ties from `n_ambiguous`. `main` was reverted and rebuilt cleanly in Phase A.

### 5.6 Phase A Clean Reconstruction Re-Test (2026-12-09, `feat/phase-a-contiguous-clean`)

Without adding any new `KaryotypeConfig` knobs (preserving the 9-field config recorded in `meta["config"]`) and reusing the same `multigenome_k8/atoms.tsv`, four first-principles fixes were implemented:

1. **Non-contiguous same-signature splitting and single-channel edge emission (`pancake/ancestral/contiguous.py`)**: `_split_noncontiguous_sig_groups` splits global signature groups into physically contiguous connected components when interleaved in `>= 2` diploid references and `>= 50%` of shared references (`239 -> 301` post-split blocks); the primary reference is chosen by maximum atom coverage, and leaf adjacencies are emitted solely from physical `order`, eliminating spurious 2-block cycles on single diploid chromosomes.
2. **Genome-wide co-occurrence denominator and shared-breakpoint guard in CLSB (`pancake/ancestral/contiguous.py`)**: Internal locus filtering scales to block size (`min(min_locus_columns, ceil(0.5 * ref_columns))` plus within-genome relative share), `obs` counts references carrying both blocks on **any** chromosome, any `>= 2`-reference competing edge vetoes merging, and a guard forbids merging whenever `>= 2` diploid references separate the two blocks onto different chromosomes (`301 -> 121`, 180 clean merges, zero cross-RCT welds).
3. **Pectinate-stem outgroups and directed `spanning` closure (`pancake/ancestral/outgroup.py`, `contiguous.py`)**: `_stem_outgroup_sisters` pairs each stem outgroup strictly with its sister clade (`Gynandropsis`, `Aethionema`, `Megadenia`, `Arabis` all engaged; 66 `.coll` files tested); `_spanning_outgroup_corroboration` preserves directed extremity joins, accepts only a strict majority orientation per `(outgroup, pair)` (keeping ties open), writes back only to the spanning outgroup leaf, and passes root-outgroup directed evidence via `corroborated_directed` into `reconstruct_directed_nodes`.
4. **Clade-weighted joins and tie preservation (`pancake/ancestral/nodes.py`)**: `_node_clade_join_weights` sums observed proportions equally across direct child clades (neutralizing oversampled-clade leaf-count bias, with `+0.5` outgroup tie-weight); `_select_directed_joins` leaves exact ties at capacity-1 extremities open in `adjacency_conflicts` and `n_ambiguous` instead of breaking them lexicographically.

**Matched comparison (`ACK_expanded19`, `contiguous + CLSB + span`)**:

| Metric | §5.5 Baseline (`03121b4`) | Phase A (`feat/phase-a-contiguous-clean`) | Assessment |
|---|---:|---:|---|
| Macro-blocks (before -> after CLSB) | 239 -> 200 | 301 (post-split) -> **121** | 180 clean merges; 484 retained atoms unchanged |
| `ACBK` graph: proposed / accepted / conflict / `n_amb` | 21 / 17 / 4 / 5 | **44 / 44 / 0 / 0** | Root-level spurious cycles and degree conflicts eliminated |
| Internal-node `copy_conflict` | 0 | **0** | Zero false 2-copy diploid ancestors (8 residual at leaves) |
| `ACBK/7_8/RCT` path candidate | 1 (`candidate_observed`) | **1 (`candidate_observed`)** | Complete 4-extremity atomic 2-break preserved |
| Official native coverage `ACBK7` / `ACBK8` | 58.3% / 44.8% | **61.2% / 52.2%** | Coverage gain with zero purity loss |
| `AKII` 7-chromosome coverage range | 41.8% – 59.3% | **46.5% – 67.0%** | All 7 chromosomes improved by +0.6% to +9.0% |
| `AKII` CAR purity | All 1.0 | **13/13 CARs all 1.000** (`AKII7` complete in 1 CAR, 2,107 anchors) | Zero inter-chromosome chimeras |
| Strict signed adjacency hits (`ACBK` / `AKII` / `preAKII`) | 1/3 / 4/7 / 3/6 | **1/1 / 5/7 / 3/5** | Zero `reference_only` misses at `ACBK` |
| CAR counts (secondary: `ACBK` / `Brassicodae` / `Colu` / `Camelinodae` / `Camelineae` / `Camelina` / `Arabidopsis`) | 16 / 15 / 11 / 12 / 8 / 11 / 10 | **12 / 13 / 9 / 11 / 8 / 11 / 10** | Equal or improved across all nodes without forced closure |

**Verification and open gaps**:

- Graph invariants: **0** CAR/accepted-edge mismatches, **0** unaudited discarded edges, **0** events using unaccepted edges; the genuine tie at `Core_L1_L3` (`B13/B31/B58`) remained open (`n_amb = 4`).
- `.venv/bin/python -m pytest tests -q`: **564 passed, 0 failed** (including 4 new invariant unit tests); duplicate runs of `evaluate_structure.py` produced byte-identical SHA-256 hashes across all 6 outputs.
- **Unclosed gaps (Phase B/C scope)**: `AKI/7_8/RCT`, `tAKI/4_6/EEJ`, and `preAKII/6_7/RCT` remained `not_observed`; whole-arm block loss in *A. thaliana* / *Gynandropsis* / *Arabis* and 19/24 marker attrition from un-deduplicated BEDs × `min_block_density = 0.5` had not yet been re-run; `evidence_dir` (telomeres/ITS/centromeres) was not yet wired into `contiguous`.

### 5.7 Phase B: BED Isoform Deduplication and `density = 0.5` vs `density = 0.0` Comparison (2026-12-09, `feat/phase-b-bed-density`; legacy event rubric superseded by §5.8)

**Changes**:
1. [prepare_panel.py](scripts/prepare_panel.py) gained `--dedup-isoforms`, collapsing overlapping same-chromosome, same-strand gene loci across all 19 species to the longest representative protein (retaining existing protein IDs so all 190 cached BLAST files were reused with zero DIAMOND re-runs: *A. thaliana* `48,147 -> 27,408`, *A. lyrata* `38,082 -> 28,789`, *C. rubella* `33,700 -> 26,005`, *G. gynandra* `37,310 -> 32,011`), rebuilding `beds_dedup/` and `coll_dedup/` in parallel (1m 37s).
2. [run_multigenome.py](scripts/run_multigenome.py) gained `--beds-dir` and `--coll-dir`, keeping original `beds/`, `coll/`, and `multigenome_k8` frozen; on the deduplicated panel, `min_block_density = 0.5` (`multigenome_k8_dedup_d0p5`) and `min_block_density = 0.0` (`multigenome_k8_dedup_d0p0`, both `K = 8, use_ks = False`) were profiled with `/usr/bin/time -v`.

**Three-way matched comparison (Phase A `cf940f2` `contiguous + CLSB + span` on the same official reference set)**:

| Metric | Phase A Raw `d = 0.5` | **Phase B Dedup `d = 0.5`** | Phase B Dedup `d = 0.0` | Assessment |
|---|---:|---:|---:|---|
| Wall time (`/usr/bin/time -v`) | 6:16.54 | **7:09.09** | 50:56.58 | `d = 0.0` increases wall time 7.1× |
| Peak RSS / Swap | 3.89 GiB / 0 | **4.33 GiB / 0** | 19.10 GiB / 0 | Memory opt lets `d = 0.0` finish without swap on 31 GiB host (old 26.2 GB) |
| Admitted / total raw blocks | 4,442 / 36,007 (12.3%) | **5,705 / 35,254 (16.2%)** | 35,254 / 35,254 (100%) | Dedup rescues +28.4% genuine orthologous blocks |
| Backbone rounds / converged | 18 / True | **19 / True** | **100 / False (hit cap)** | `d = 0.0` admits ancient WGD paralogs and fails to converge |
| `overlays.tsv` demoted segments | 13,983 | **14,677** | **81,303 (5.5× explosion)** | `d = 0.0` triggers massive `nonlinear_occurrence` demotions |
| Retained atoms (`core` + `partial`) | 484 (`251+233`) | **552 (`323+229`)** | 506 (`256+250`) | Dedup `d = 0.5` increases core atoms by +28.7% |
| Macro-blocks (before -> after CLSB) | 301 -> 121 | 336 -> **140** | 409 -> 255 | `d = 0.0` fragments blocks 1.8× |
| *A. thaliana* `atoms.tsv` cols / branch `family_loss` | 16,885 / 12 | **22,402 / 0** | 15,163 / 0 | Dedup eliminates spurious whole-arm losses in *A. thaliana* |
| *G. gynandra* `atoms.tsv` cols | 418 | 1,101 | **2,738** | Only the distant outgroup gains columns under `d = 0.0` |
| Official native coverage `ACBK7` / `ACBK8` | 61.2% / 52.2% | **62.8% / 63.1%** | **35.8% / 30.1%** | `d = 0.0` halves coverage; dedup `d = 0.5` lifts `ACBK8` +10.9 pp |
| `AKII` 1–7 coverage range | 46.5% – 67.0% | **50.2% – 68.2%** | **18.0% – 35.8%** | Dedup `d = 0.5` packs `AKII5` (`ACBK7`) into 1 pure CAR (2,472 anchors) |
| Strict signed adjacency hits (`AKII` / `preAKII`) | 5/7 / 3/5 | **3/3 (100%) / 3/3 (100%)** | 2/3 / 2/3 | Dedup `d = 0.5` has zero `reference_only` misses |
| Key events `candidate_observed` (/9 non-unknown) | 1 (`ACBK/7_8/RCT`) | **6** (`ACBK/7_8/RCT` + all 5 *A. thaliana*) | 6 (same) | Dedup recovers `Arabidopsis -> A. thaliana` `rct=1, eej=2` (see §5.8 revision) |
| CAR counts (`ACBK` / `AKI` / `tAKI` / `AKII` / `preAKII`) | 12 / 11 / 8 / 13 / 13 | **11 / 12 / 8 / 12 / 14** | 12 / 12 / 9 / 12 / 14 | `ACBK = 11, tAKI = 8, AKII = 12`; `ACBK` and `Brassicodae` `n_amb = 0` |

**Phase B conclusions and falsification boundary**:
1. **BED isoform deduplication + `min_block_density = 0.5` is a clear net win**: Removing artificial gene-order inflation cleanly separates diploid orthologous blocks (`d ≈ 0.6–0.9`) from ancient `At-α/β/γ` WGD paralogous blocks (`d ≈ 0.1–0.35`). All 12 spurious *A. thaliana* `family_loss` calls dropped to 0, `ACBK8` coverage reached 63.1%, `AKII` coverage spanned 50.2%–68.2%, `structure_evaluation_dedup_d0p5` was byte-identical across duplicate runs (6 outputs), and internal-node `copy_conflict = 0`.
2. **Global `min_block_density = 0.0` (with `use_ks = False`) is a clear negative result**: Although post-memopt memory allowed it to complete at 19.10 GiB / 0 swap on a 31 GiB host, admitting ~29,500 ancient WGD paralog blocks prevented backbone convergence at 100 rounds, exploded overlays to 81,303, halved orthologous chromosome coverage (63% -> 30%), and reduced dual-flank marker inclusion to 2/22 (`overlay` flanks jumped from 10 to 23). **Global `d = 0.0` must not be used**; recovering distant outgroups (*Gynandropsis*) and low-density blocks (*Arabis*, `AK14`) requires Phase C node-relative directed `spanning` recovery or Ks-stratified `ColumnModel`.

### 5.8 Evaluation-Rubric Revision and Phase C Node-Relative Outgroup Recovery (2026-12-09)

#### 5.8.1 Revised Evaluation and Reporting Definitions

`evaluate_structure.py` uses SHA-256 content hashes of normalized reference records as cross-run stable adjacency IDs (storing human-readable coordinate labels alongside) and `reference_id` as stable marker IDs; `--compare-to` reports common denominators, absolute hits, recoveries, and losses. On deduplicated panels, `--source-bed-dir` maps literature aliases first to raw genes and then uniquely to deduplicated primary loci, restoring 24/37 evaluable markers on both Phase A and dedup `d = 0.5` (eliminating false cross-annotation misses for two deduplicated *Boechera* isoforms).

Key events are no longer scored as recovered solely from path + type:

- `type_path_candidate`: Path and event type match only;
- `structure_supported`: Model broken/gained edges also match the published source-chromosome signatures;
- Nested events lacking a derived-chromosome crosswalk stay `unknown`; when one model candidate is reused across multiple distinct published events, it is marked `ambiguous` rather than double-counted.

Under this revised rubric, both Phase A raw `d = 0.5` and Phase B dedup `d = 0.5` have **1 `structure_supported` event**: `ACBK/7_8/RCT` (still not marker-level exact breakpoint recovery). All five *A. thaliana* events in Phase B are `type_path_candidate`, and the two EEJ and two RCT candidates are no longer counted as five independent recoveries. `AKI/7_8/RCT`, `tAKI/4_6/EEJ`, and `preAKII/6_7/RCT` remained `not_observed`.

Common-denominator comparison of Phase A -> Phase B:

| Metric | Revised Result | Interpretation |
|---|---:|---|
| Evaluable markers | 24 -> 24 | Two-stage alias mapping removed dedup-induced `unknown`s |
| Dual-flank markers in blocks | **5 -> 3** | Across 24 common markers: 1 gained, 3 lost; not a uniform gain |
| `AKII` signed adjacencies | 5/7 -> 3/3 | Only 2 commonly observable: 1 -> 2 (1 gained, 0 lost); 1 newly observable, 5 no longer observable |
| `preAKII` signed adjacencies | 3/5 -> 3/3 | Only 1 commonly observable: 1 -> 1; absolute hits and denominators must be read together |
| CARs (`ACBK/AKI/tAKI/AKII/preAKII`) | 12/11/8/13/13 -> 11/12/8/12/14 | Counts did not uniformly converge and do not equal event accuracy |

Re-scoring `structure_evaluation_dedup_d0p0` under the revised rubric gave **2/24** dual-flank markers (instead of 2/22); the ban on global `min_block_density = 0.0` remains unchanged.

#### 5.8.2 Node-Relative Outgroup Recovery Implementation and Gates

`KaryotypeConfig.outgroup_recovery` defaults to `False` and can be opted into via the Python API, `kar-bridge`, `report evolution`, and `evaluate_structure.py`. Candidates come strictly from raw physical adjacencies of retained macro-blocks without re-running or relaxing upstream density filtering. Pre-registered acceptance rules:

1. Each outgroup tests only candidates proposed by its sister clade;
2. Both flanks require `>= 10` anchors on the same chromosome: either a single spanning block, or split blocks with consistent phase/orientation and query gap `<= 50`;
3. Each `(outgroup, pair)` accepts only a strict majority directed orientation; orientation ties yield zero recovery;
4. Seed-leaf writeback additionally requires the same directed join across `>= 2` seed clades; single-clade hits keep outgroup corroboration only;
5. Unhit pairs stay `unknown`; corroborated vs newly recovered counts are tracked separately, and pre-existing edges are never re-counted as recoveries.

Synthetic gates verified two-clade recovery, single-clade seed blocking, phase-mismatch zero recovery, and orientation-tie zero recovery. The default `span` path remained byte-identical across all five TSVs, and `recovery` was SHA-256 byte-identical across duplicate runs (JSON + five TSVs).

#### 5.8.3 Real 19-Genome Three-Arm Results

All three arms reused `multigenome_k8_dedup_d0p5/atoms.tsv` (`use_ks = False`), varying only the ancestral evidence layer (`CAR / n_amb`):

| Node | `no-span` | `span` | `span + recovery` |
|---|---:|---:|---:|
| `ACBK` | 13 / 1 | 11 / 0 | 11 / 1 |
| `AKI` | 11 / 1 | 12 / 2 | 12 / 4 |
| `tAKI` | 8 / 1 | 8 / 1 | 8 / 1 |
| `AKII` | 13 / 0 | 12 / 0 | 12 / 0 |
| `preAKII` | 17 / 0 | 14 / 2 | **13 / 4** |

Recovery tested 391 candidate block pairs and 1,536 node-relative markers, yielding 788 seed-leaf and 302 outgroup-leaf corroborated joins after strict-majority filtering—adding **356 net new seed-leaf** and **137 outgroup-leaf** joins over `span`, while 400 seed records were blocked by the `>= 2`-clade gate. These additions represent inputs to downstream inference rather than independent confirmed events.

Across all three arms, reference adjacencies, `ACBK7/8` coverage, evaluable markers (24 total, 3 dual-flank), and the sole `structure_supported` event remained unchanged. Recovery reduced `preAKII` by 1 CAR while increasing open ambiguities at `ACBK`, `AKI`, and `preAKII`, with zero graph-invariant violations. Conclusion: **node-relative outgroup recovery is implemented and reproducible, but had not demonstrated net structural improvement and therefore remains disabled by default**. All three arms used `use_ks = False`; the separate `use_ks = True` control appears in §5.9.

Full test suite at this checkpoint: **573 passed, 0 failed**; Ruff clean on modified files.

### 5.9 Completed `use_ks = True` Control: Active, but Structurally Neutral

Ks run `4dfaec93fae5d6ce` and baseline `215d0a74fc1384c2` used identical deduplicated inputs and `d = 0.5`, toggling only `use_ks = False -> True` (`d = 0.0` was not re-run). Fourteen genomes supplied CDS sequences; 5 genomes without CDS stayed `unknown`. Of `135,432` attempted pairs, `72,815` (`53.8%`) yielded finite Ks, identifying 11 ancient blocks, 150 `cross_ks_paralog_conflict` rejections, and 2 within-genome layers.

**Accepted merges did not change.** `columns.tsv`, `hierarchical_blocks.tsv`, and `overlays.tsv` were byte-identical. The 150 Ks rejections mapped to 138 unique block/genome combinations—the exact set that dropped out of weak-average-linkage rejections in the baseline—showing that Ks merely attributed earlier rejections that weighted-linkage already filtered out without adding or removing any accepted edge. Under common denominators, coverage, purity, stable adjacency IDs, 24 evaluable markers (3 dual-flank), event statuses (`1 structure_supported`, `5 type_path_candidate`, `3 not_observed`, `9 unknown`), macro-blocks (`140`), retained atoms (`552`), graph invariants (`0` violations), and CAR counts (`11/12/8/12/14`) were all identical.

The only metadata change was phasing 3 leaf atoms from `ambiguous -> phased` (*Megadenia*, *A. thaliana*, *Eutrema*), adding 3 `parental_ks_affinity` slots (`backbone.json`: ambiguous `149 -> 146`, phased `9 -> 12`, slots `5 -> 8`). ***Erysimum* was not among the newly phased atoms.**

*Erysimum* CDS sequences (`13,704` entries, 55.0% BED coverage) were derived via reciprocal-best mapping from `ECHE2.0` and accounted for 119/150 Ks rejection records, affecting Ks attribution logs. However, record-level evidence shows it did not alter accepted columns or structure.

Resource cost rose to **10:08.15 / 4.99 GiB / swap 0** vs baseline `7:09.09 / 4.33 GiB`. Conclusion: Ks was genuinely active but yielded no coverage, purity, adjacency, or key-event gains on this panel, so **`use_ks = False` remained the structural baseline** while the 3 copy phases were retained as auxiliary annotations. (The detailed Ks audit log `brass_ks/REPORT_ks.md` was archived in a local untracked run scratchpad.)

### 5.10 End-to-End Upstream Collinearity Condensation Fixes (2026-12-10, Stage 2 -> Layer 3 -> Layer 2)

After ruling out downstream joint Dollo adjacency solving (`8dc0751`), six linear commits repaired the upstream collinearity-anchor condensation pipeline (full suite `pytest tests -q`: **594 passed, 0 failed**; `pancake.coll` remained frozen; zero truth leakage and no forced closure):

1. **Stage 2 block filter (`fee60c7`)**: Added `orthology_quota` (ploidy-quota primary filter + WGDI `±50` flank gene rescue) replacing single-threshold `density = 0.5`; placed genes on the deduplicated 19-genome panel rose from `358,314` to **`392,296` (`+33,982`)**.
2. **Layer 3 macro-block condensation (`c621dca`)**: Fixed pectinate-tree clade expansion (`_ref_clade_map`), zero-conflict unique full-signature absorption, and absence-aware multi-round CLSB merging, adding `leaf_projection_audit` to `result.meta`.
3. **Layer 2 determinism bug fixes (L2-1 + L2-2, `58373c1`)**: Per-sequence deduplication in `refine_order` preventing tandem-repeat back-loops and active-frontier-first cycle breaking fixed low-coverage cross-cycle teleportation; `build_backbone` persisted coordinate-level `forced_ends` across rounds and mapped them back to `CONSENSUS_REFUTED` provenance (rounds `43 -> 18`, `nonlinear_occurrence` `13,323 -> 5,725`).
4. **Layer 2 basal outgroup isolation (L2-3a, `a84aa78`)**: Added explicit `isolate_basal_outgroups` (default `False` in the core API to preserve tree-invariant partitioning contracts; enabled in benchmark scripts), using `SpeciesTree.basal_outgroup_leaves()` to prevent basal-outgroup-only refutations from fragmenting ingroups in `order_cuts` and `_refine` `_bounds` (`298` `outgroup_only_refutation` records audited while preserving outgroup segment mappings).
5. **Layer 2 `_bounds` projection cleanup (L2-3b, `29971e3`)**: `_refine()` added `_local_span_index` (step `<= 2*scale`) to mask locally self-spanned duplicate copy ends and single-species one-sided dead ends spanned by `>= 2` other non-outgroup species (preserving two-sided rearrangements and `>= 2`-species shared boundaries); `subscale_instance` dropped `17,072 -> 8,845` and `projected_uncontested` dropped `7,819 -> 4,540`.
6. **Layer 2 causal three-stage stripping (L2-4, `51c34ad`)**: `_minority_short_runs` switched to causal stripping order `strict` (both sides refuted) -> `solitary` (`w == 0` private adjacencies) -> `all` (legacy fallback + `_subscale_runs`), protecting conserved 1–7 gene end caps adjacent to real breakpoints so they heal once isolated noise is stripped (`minority_short_run` `24,446 -> 20,558`).

Progressive benchmark on the deduplicated 19-genome panel (`beds_dedup` / `coll_dedup`, `K = 8`, `use_ks = False`, matched `evaluate_structure.py`):

| Metric | `d0p5` + L3 | `l2fix` + L3 | `l23a` + L3 | `l23b` + L3 | **`l24` + L3 (checkpoint baseline)** |
|---|---:|---:|---:|---:|---:|
| Wall time / Peak RSS / Swap | 7:09 / 4.33G / 0 | 12:27 / 5.26G / 0 | 12:42 / 5.25G / 0 | 12:26 / 5.25G / 0 | **17:20 / 5.16G / 0** |
| Backbone `families` / `instances` | 697 / 9,884 | 945 / 13,595 | 857 / 12,307 | 583 / 9,061 | **608 / 9,544** |
| `atoms.tsv` retained genes | 322,837 (90.10%) | 331,221 (84.43%) | 334,091 (85.16%) | 342,336 (87.26%) | **345,897 (88.17%, +23,060 vs `d0p5`)** |
| `minority_short_run` / `subscale_instance` | 13,063 / 10,138 | 24,781 / 19,831 | 24,446 / 17,072 | 24,446 / 8,845 | **20,558 / 8,099** |
| `projected_uncontested` boundaries | 6,274 | 8,937 | 7,819 | 4,540 | **4,575** |
| Layer 3 macro-blocks / atom retention | 41 / 79.8% (556/697) | 37 / 77.2% (730/945) | 40 / 76.8% (658/857) | 42 / 82.0% (478/583) | **56 / 83.1% (505/608)** |
| `ACBK` coverage (`ACBK7` / `ACBK8`) | 65.10% (65.1/65.1) | 61.59% (63.1/58.7) | 62.37% (64.4/58.6) | 64.31% (66.6/60.1) | **65.19% (3,951 genes, 64.7/66.0)** |
| `AKI` coverage (CAR / amb) | 70.37% (9 / 1) | 66.67% (11 / 3) | 62.96% (10 / 2) | 66.67% (11 / 3) | **70.37% (9 / 1)** |
| `tAKI` coverage (CAR / amb) | 82.05% (8 / 1) | 73.50% (8 / 0) | 73.50% (8 / 0) | 78.63% (8 / 0) | **75.21% (8 / 0)** |
| `AKII` coverage (7-chr range / min purity) | 62.02% (51.4–70.3 / 0.992) | 62.18% (55.5–67.9 / 1.000) | 63.00% (55.1–69.5 / 1.000) | 65.61% (57.4–72.4 / 1.000) | **65.82% (15,732 genes, 58.3–72.7 / 0.997)** |
| `preAKII` coverage (CAR / amb / min purity) | 63.25% (13 / 2 / 0.900) | 62.95% (11 / 2 / 0.999) | 63.56% (11 / 1 / 0.999) | 66.10% (13 / 3 / 0.999) | **67.00% (14,834 genes, 11 / 1 / 0.997)** |
| Dual-flank markers in macro-blocks (/24; `macro`/`ov` sides) | 4 (12 / 10) | 5 (13 / 22) | 3 (11 / 19) | 6 (17 / 16) | **10 / 24 (23 / 13, `atom_excl` only 1)** |
| `key_events` (`supported`/`type_path`/`not_obs`) | 1 / 5 / 3 | 1 / 2 / 6 | 1 / 2 / 6 | 1 / 0 / 8 | **1 (`ACBK/7_8/RCT`) / 5 / 3** |
| Graph invariants | `ok` | `ok` | `ok` | `ok` | **`ok`** |

- **Cross-family generalization check (Rosaceae 4-genome `Vvi` + `Fve/Ppe/Mdo`, `K = 8, d = 0`)**:
  - Default `isolate_basal_outgroups = False`: `families` `615 -> 358`, backbone gene retention `59.94% -> 68.57% (+8.63 pp)`, 0 partition violations, `Rosaceae = 16 / Spiraeoideae = 15`, 0 ambiguity across all nodes;
  - With `isolate_basal_outgroups = True`: `families` `615 -> 317`, backbone gene retention `59.94% -> 70.00% (+10.06 pp)`, 0 partition violations (exposing 3 new L3 blocks and `Rosaceae amb = 1`).
- **Handoff diagnostic (CAR count gap vs reference)**: While `l24 + L3` substantially exceeded `d0p5` in coverage, purity (`AKII/preAKII` min purity `0.997`), and marker survival (`10/24`), CAR counts still exceeded reference chromosome counts (`ACBK` 10 vs 8 [`0 amb`], `AKI` 9 vs 8 [`1 amb`], `tAKI` 8 vs 8 [`0 amb`], `AKII` 12 vs 7 [`0 amb`], `preAKII` 11 vs 7 [`1 amb`]). Next steps prioritized auditing open extremities in `nodes.py` and separating genuine unclosed breaks from identifiability limits without forced closure.

### 5.11 Second Expansion Baseline (2026-12-10, Plan A: 26 Genomes) and Final Two Expansion Plans (Plans B / C)

Keeping the frozen 19-genome cache (`beds_dedup/`, `coll_dedup/`) intact and using public-source additions logged in `data/ACK_RAW/README_20261210_ADDENDUM.md`, we constructed **Plan A (26 genomes, 351 `.coll` pairs)**:

- **3 chromosome-level assembly upgrades**:
  1. *Eutrema salsugineum*: 21-scaffold `GCF_000478725.1` -> **7-chr `GWHCBIY00000000`** (24,914 deduplicated genes, same assembly as paper `esa1s`, 4/4 GWH MD5 matched);
  2. *Cardamine hirsuta*: 22-contig `GCA_964263975.1` -> **8-chr Ensembl `GCA_963555745.1`** (24,108 deduplicated genes, same assembly as paper `chi2s`, 3/3 Ensembl MD5 matched);
  3. *Erysimum cheiranthoides*: v1.2 24.9k BED -> **8-chr `full_ECHE2.0`** (27,961 deduplicated genes, fixing chimeric v1.2 contigs).
- **7 added chromosome-level diploids / paleopolyploid** (reusing 136 frozen `.coll` pairs among the 16 unchanged species; 215 incremental DIAMOND `blastp` + `pancake coll` pairs):
  *Schrenkiella parvula* (PGDD `Schpa v2.2`, 7 chr), *Draba nivalis* (PGDD `Drani`, 8 LGs), *Heliophila variabilis* (paper `hva1s`, 11 chr, mesopolyploid declared `copies = 2`), *Crucihimalaya wallichii* (`cwa1s`, 8 chr), *Arabidopsis arenosa* (`GCA_905216605.1`, 8 chr), *Boechera divaricarpa* (`bdi1s`, 7 chr), and *Camelina laxa* (`cla2s` `.bed`, 6 chr, avoiding mislabeled `.gff3.gz`).
- **Matched measurement (`K = 8`, `--block-filter orthology_quota`, `--isolate-basal-outgroups`, `use_ks = False`, `run_id = d309727a8ccd9918`)**:
  - Compute cost: 70,425 raw `.coll` blocks, wall time **51:55.97**, peak RSS **8.86 GiB (9,292,312 KiB)**, swap 0; graph invariants 100% `ok` (0 violations).

| Metric | 19-Genome Baseline (`v2_l24`) | **26-Genome Plan A (`expanded26`)** | Change & Mechanistic Attribution |
|---|---:|---:|---|
| Species / `.coll` pairs / raw blocks | 19 / 190 / 36,007 | **26 / 351 / 70,425** | +7 species, 3 chromosome-level upgrades |
| Wall time / Peak RSS / Swap | 17:20 / 5.16G / 0 | **51:56 / 8.86G / 0** | Still under 9 GiB, 0 swap |
| Backbone `atoms` / retained gene share | 608 / 88.17% (46,399 overlay) | **846 / 82.40% (95,487 overlay)** | *H. variabilis* (mesopolyploid, 5,506 overlays) + close sister pairs add local breakpoint demotions |
| Layer 3 macro-blocks / atom retention | 56 / 505 (83.1%) | **66 / 687 (81.2%)** | Core reference threshold `17 -> 23`, partial `9 -> 12` |
| `spanning` tested outgroups / corroborated pairs | 4 (incl. *Arabis*/*Megadenia*) / 42 | **2 (*Aethionema*/*Gynandropsis* only) / 30** | Pairing *Megadenia*/*Arabis* into 2-leaf clades removed them from 1-leaf `_stem_outgroup_sisters` |
| **`AKII` (`Brassicodae`, ref 7)** | 12 CAR / 0 amb / cov 65.82% / wpur 0.9995 / signed 2/3 | **7 CAR / 0 amb / cov 62.63% / wpur 1.0000 / signed 4/7 (unsigned 5/7)** | **Exact 1-to-1 bijection onto `AKII 1–7`, 1.0000 purity on all CARs**; replacing 21-scaffold *Eutrema* eliminated all false breaks |
| **`AKI` (`Camelinodae`, ref 8)** | 9 CAR / 1 amb / map 27 / cov 70.37% / wpur 0.5263 | **8 CAR / 1 amb / map 947 / cov 74.34% / wpur 0.9290** | **Exact 1-to-1 bijection onto `AKI 1–8`**; 8-chr *Cardamine* lifted mappable genes `27 -> 947` |
| **`ACBK` (`ACBK`, ref 8)** | 10 CAR / 0 amb / cov 65.19% / wpur 0.9980 / unsig 1/2 | **11 CAR / 1 amb / cov 63.55% / wpur 0.9988 / unsig 2/2** | `ACBK1/2/3/5/6` complete single CARs; 1 open break each in `ACBK4/7/8`; `ACBK/7_8/RCT` remains `structure_supported` |
| **`tAKI` (`Camelineae_Arabidopsideae`, ref 8)** | 8 CAR / 0 amb / cov 75.21% / wpur 0.8864 | **9 CAR / 0 amb / cov 76.92% / wpur 0.8889** | Only `B16` separated from `B40-B05-B29-B19` (connected in `AKI`) |
| **`preAKII` (`Core_L1_L4`, approx. scope)** | 11 CAR / 1 amb / cov 67.00% / wpur 0.9993 / signed 2/4 | **15 CAR / 0 amb / cov 63.82% / wpur 0.9615 / signed 3/7 (unsigned 5/7)** | Loss of `Heliophilodae`/`Arabideae` from 1-leaf stem `spanning` removed outgroup corroboration |
| Dual-flank markers in macro-blocks (evaluable) | 10 / 24 (`overlay` 13 sides) | **5 / 25 (`overlay` 20 sides)** | *Eutrema* restored 1 marker; 5 *Camelina*/*Boechera* markers moved to overlays due to sister-species breakpoints |

- **Planned final two stress-test expansions (staged separately after Plan A convergence)**:
  1. **Plan B (29 genomes, polyploid stress test)**: Add 3 chromosome-level recent tetraploids (*Lepidium didymum* Ensembl `GCA_963920545.1`, 16 chr, 2×; *Armoracia rusticana* T2T, 16 chr, 2×; *Cardamine enshiensis* GWH `GWHBHEU00000000`, 16 chr, 2×; 435 pairs total, +84 over Plan A) to test subgenome quota stability and unlock 4 `ldi1s` markers in `reference_manifest.tsv`.
  2. **Plan C (34 genomes, high-ploidy + scaffold admixture stress test)**: Add the remaining 5 Brassicaceae assemblies—3 high-ploidy genomes (*Arabidopsis suecica* 13-chr allotetraploid, *Camelina sativa* 20-chr allohexaploid, *Cardamine occulta* 32-chr / 101k-gene allooctoploid) plus 2 scaffold-level assemblies (*Myagrum perfoliatum*, initially planned at 21 scaffolds / 26 after BED filtering; *Conringia planisiliqua*, initially planned at 16 scaffolds / 19 after BED filtering; 595 pairs total, +160 over Plan B)—to validate `absent != unknown` and false-break resilience under extreme ploidy and fragmentation.

### 5.12 Four First-Principles Ancestral-Reconstruction Fixes (2026-12-10, `outgroup.py` / `contiguous.py` / `nodes.py`)

Addressing the genuine open breaks and purity diagnostics revealed by Plan A without touching frozen `pancake.coll`, upstream multigenome artifacts, or Hard Rule #7, four independent fixes were landed (`pytest tests -q`: **598 passed, 0 failed**, +4 targeted unit tests):

1. **Multi-leaf basal outgroup stems (`pancake/ancestral/outgroup.py`)**: Extended `_stem_outgroup_sisters` from 1-leaf stems to asymmetric 2-leaf basal outgroup clades (`len(l_small) <= 2`, `len(l_big) >= 4`, `len(l_big) >= 2 * len(l_small)`), re-enabling `Heliophilodae`, `Arabideae`, and `LineageIII` in `spanning` on the 26-genome panel (tested outgroups `2 -> 8`, corroborated pairs `30 -> 50`).
2. **Strict `absent != unknown` for projection-filtered blocks (`contiguous.py`, `nodes.py`)**: Macro-blocks observed in `atoms.tsv` but filtered by leaf-projection thresholds (`min_locus_columns`, etc., such as `B42` and `B40` in 6 species each) are passed via `unknown_leaf_families` as `None` (`unknown`) rather than `False` (`absent`) to family-presence Sankoff in `reconstruct_directed_nodes`, keeping noisy 10–36 column micro-inversions out while preventing false splits of `ACBK4` (`B11–B42–B35`).
3. **Pass-2a per-node mutual-exclusion guard + Pass-2b strict Dollo path bridging (`pancake/ancestral/nodes.py`)**:
   - Replaced global veto + lexicographic iteration in Pass-2 `dollo_cands` with **per-node free-extremity (degree 0) compatibility + mutual-exclusion tie guard** (two Dollo candidates competing for the same free extremity both remain open, removing alphabetical bias);
   - Added Pass-2b strict Dollo path bridging: only when a directed adjacency is already `True` at both an ancestor `u` and a strict descendant `v` is `w = True` bridged across free extremities on intermediate nodes of `u -> ... -> v` (never inventing new upward origins and avoiding global `gain = 2` false fusions).
4. **Post-order local-tie `coupled_rct_tiebreak` (`pancake/ancestral/nodes.py`)**: `_sankoff` marks child local ties (`cost[T] == cost[F]`) independently of parent ties, and 4-extremity 2-break pairing iterates in post-order (children before parents) instead of alphabetical order.

**Matched comparison (26-sp `expanded26` & 19-sp `v2_l24`; all graph invariants `ok`)**:

| Panel / Node | Pre-Fix CAR (amb) | Post-Fix CAR (amb) | Coverage | Weighted Purity (Min CAR Purity) | Key Event / Structural Change |
|---|---:|---:|---:|---:|---|
| **26-sp `ACBK` (8)** | 11 (1) | **10 (1)** | 63.55% -> **64.14%** | 0.9988 (0.9783) | `ACBK4` (`B11–B42–B35`) closed completely; `ACBK/7_8/RCT` stays `structure_supported` |
| **26-sp `AKI` (8)** | 8 (1) | **9 (2)** | 74.34% | **0.9290 -> 0.9901** (**0.7248 -> 0.9694**) | Removed leaked `tAKI` derived join; **`AKI/7_8/RCT` promoted to `structure_supported` for the first time** (`Cardamineae_Core -> Crucihimalayeae_Core` exact 2-break RCT) |
| **26-sp `tAKI` (8)** | 9 (0) | **8 (0)** | 76.92% | 0.8778 (0.6000) | `B16:t~B40:h` closed via strict Dollo path bridging to **8 CAR / 0 amb** |
| **26-sp `AKII` (7)** | 7 (0) | **8 (2)** | 62.63% -> **62.87%** | **1.0000 (1.0000)** | `B44` returned to `Brassicodae`, honestly preserving `amb = 2` between *Isatis* and *Eutrema*/*Thlaspi* |
| **26-sp `preAKII`** | 15 (0) | **13 (2)** | 63.82% -> **64.46%** | 0.9615 -> 0.9351 | +5 valid outgroup/bridged adjacencies |
| **19-sp `ACBK` / `tAKI`** | 10 (0) / 8 (0) | **10 (0) / 8 (0)** | 65.19% / 75.21% | 0.9980 / 0.8864 | Zero regression (`ACBK` accepted adjacencies `28 -> 29`) |
| **19-sp `AKII` / `preAKII`** | 12 (0) / 11 (1) | **11 (0) / 10 (3)** | 65.82 -> **65.88%** / 67.00 -> **67.07%** | **0.9995 / 0.9993** | Zero cross-chromosome merges; `AKI` purity `0.5263 -> 0.5789` |
| **Rosaceae `k8_d0`** | `Rosaceae = 16 / Spiraeoideae = 15` | **`15 (0) / 13 (0)`** | — | — | Zero ambiguity and zero regression across scales `k8..k120` |

- Evaluation artifacts: [structure_evaluation_expanded26_orthquota_v2_l24_p13.json](results/structure_evaluation_expanded26_orthquota_v2_l24_p13.json), [structure_evaluation_dedup_orthquota_v2_l24_p13.json](results/structure_evaluation_dedup_orthquota_v2_l24_p13.json).
- **Documented residual issues (next-step targets)**:
  1. `amb = 2` at `AKI` (`Camelinodae`) caused by the relative placement of *Erysimum* and *Cardamine* in `tree_expanded26.nwk` (*Cardamine* retains the `AKI` state while *Erysimum* carries the `tAKI` state);
  2. Two remaining open breaks in `ACBK` (`ACBK7` `B05:t~B23:t` and `ACBK8` `B16~B40`);
  3. Doubled upstream overlays on the 26-genome panel (`46,399 -> 95,487`), pushing 5 *Camelina*/*Boechera* markers into overlays.

### 5.13 Removing Preset Node Labels and Blind Runs on an Independent Nuclear Species Tree (2026-12-10, `tree_expanded26_nuclear.nwk`)

To eliminate any appearance of circularity ("shooting the arrow before drawing the target") or topological bias from legacy input trees carrying preset labels (`ACBK`, `Core_L1_L3`, `Core_L1_L4`), three changes were completed (`pytest tests -q`: **601 passed, 0 failed**):

1. **Blindness audit and native unlabeled-Newick support**: Verified zero hardcoded literature node names across `pancake/multigenome/` and `pancake/ancestral/`. Added deterministic neutral naming (`N01..N25`, collision-free) in `TreeNode.ensure_node_names()` across `nodes.py`, `contiguous.py`, `skeleton.py`, `legacy/msu_bridge.py`, `viz/karyotype_tree.py`, `viz/tree_film.py`, and HTML reports (`report/evolution.py` passes through `display_root`; `karyotype_evolution.html` mirrors neutral IDs with hover tooltips listing clade leaves), allowing any unlabeled IQ-TREE / ASTRAL Newick tree to run blind. `evaluate_structure.py` resolves comparison nodes purely by extant-leaf clade MRCA at evaluation time.
2. **Independent nuclear-gene phylogeny (`inputs/tree_expanded26_nuclear.nwk`, zero internal labels)**: Built from the Hendriks et al. (2023, *Current Biology*, BrassiToL 1,000-gene nuclear tree) backbone and verified via quartet support across 22,483 nuclear gene trees (`ACBK1..8.nwk`):
   - **Supertribe backbone**: Hesperodae (Clade E: *Tetracme*/*Meniocus*) diverges first -> Arabodae (Clade D: *Arabis*/*Draba*) next -> Camelinodae (Clade A) sister to `(Heliophilodae Clade C, Brassicodae Clade B)`, eliminating the nonexistent pseudo-nodes `Core_L1_L3`/`Core_L1_L4` (the old placement of *Megadenia* outside both had the lowest quartet support at 25.3%);
   - **Within Camelinodae**: *Cardamine hirsuta* basal (77.4%–77.9%, `n = 8,003`) -> *Erysimum cheiranthoides* (74.9%, `n = 9,000`) -> `(Crucihimalaya, Boechera)` sister to `(Camelineae, Arabidopsideae)` (55.9%–58.8%, `n = 13,203`);
   - **Within Brassicodae**: `(Eutrema, Thlaspi)` sister to `(Isatis, Schrenkiella)` (75.7%, `n = 8,450`).
3. **Blind emergent results (`results/structure_evaluation_expanded26_nuclear_anonymous.json`, graph invariants 100% `ok`)**:

| Anonymous Node (Leaves) | Evaluation-Time MRCA Ref. | CAR / Ref. | `amb` / `conf` | Coverage | Weighted Purity (Min CAR Purity) | Independently Emergent Transitions |
|---|---|---:|---:|---:|---:|---|
| **`N07`** (20 leaves) | `ACBK` (exact) | **9 / 8** | **0 / 0** | 64.14% | **0.9988** (0.9783) | 7/8 chromosomes complete single CARs; only `B16` separate |
| **`N13`** (14 leaves) | `AKI` (exact) | **8 / 8** | **0 / 0** | 74.34% | **0.9901** (0.9694) | **`N07 -> N13` exact 2-break RCT (`ACBK/7_8/RCT`, `structure_supported`)** |
| **`N14`** (13 leaves) | `tAKI` (exact) | **8 / 8** | **0 / 0** | 76.92% | 0.8778 (0.6000) | **`N13 -> N14` single event on branch: exact 2-break RCT (`AKI/7_8/RCT`, `structure_supported`)**; downstream `N15/N19/N20/N23/N24/N25` all 8/8 CARs, 0 amb |
| **`N08`** (6 leaves) | `preAKII` (exact) | **9 / 7** | **0 / 0** | 64.46% | **1.0000** (**1.0000**) | `N07 -> N08` only 2 events (`B12:t~B40:h` fusion + `B07:h~B12:t` break); purity jumped from 0.9351 (old `Core_L1_L4`) to **1.0000** |
| **`N10`** (4 leaves) | `AKII` (exact) | **8 / 7** | **0 / 0** | 62.87% | **1.0000** (**1.0000**) | `N08 -> N10` only 3 events (`B07:h~B18:t`, `B12:h~B16:h`, `B18:t~B44:t`) |

### 5.14 CAR-Count Convergence and No-False-Shortcut Fix (2026-12-10)

Targeting the 4 remaining open breaks from §5.13 (`ACBK` +1, `preAKII` +2, `AKII` +1), three first-principles fixes and two targeted unit tests were landed (`pytest tests -q`: **603 passed, 0 failed**):

1. **Adaptive leaf-projection floor for established macro-blocks + ban on false shortcuts across filtered active blocks (`pancake/ancestral/contiguous.py`)**: For established macro-blocks (`ref_columns >= min_locus_columns`), per-species leaf projection scales as `min(eff_cols, max(20, ceil(eff_frac * ref_columns)))` instead of imposing a rigid 56% (45-column) floor on 80-column block `B44` (recovering genuine *Eutrema* 33-col and *Schrenkiella* 40-col `B44` while still rejecting micro-noise `B51..B66`). Strictly enforcing `absent != unknown`, whenever a filtered but active (`>= 2`-leaf) established block lies physically between two retained blocks, no false shortcut edge is emitted across it (eliminating 26-sp `N11` conflicts across `B42` and 19-sp conflicts across `B40`).
2. **Terminal WGD polyploids in `positive_only_leaves` (`pancake/ancestral/contiguous.py`)**: Declared terminal polyploids (e.g., *Heliophila variabilis*) contribute positive adjacency evidence while post-WGD rearrangement losses are treated as `unknown`, preventing them from vetoing diploid sister lineages (*Megadenia*).
3. **Post-order `coupled_rct_tiebreak` with strict-`True` child-subtree propagation (`pancake/ancestral/nodes.py`)**: When a child clade strictly prefers `True` in bottom-up cost (`cost[T] < cost[F]`, temporarily taking `False` only due to a parent tie) and completes a 4-extremity 2-break pairing, the parent tie is resolved and `True` propagates at zero cost down into that child, closing `N08` (`preAKII`) and `N07` (`ACBK`) cleanly in post-order.

**Measured results (`results/structure_evaluation_expanded26_nuclear_v2.json`, graph invariants 100% `ok`, tree-wide conflicts `137 -> 73`, zero conflicts across core internal nodes `N05..N25`)**:

| Anonymous Node | Published Ref. | CAR / Ref. | `amb` / `conf` | Weighted Purity (Min CAR Purity) | Independently Emergent Backbone Transitions |
|---|---|---:|---:|---:|---|
| **`N07`** | `ACBK` (exact) | **`8 / 8`** | **0 / 0** | **0.9988** (0.9783) | All 8/8 chromosomes complete single CARs (`ACBK8` closed at 100% purity) |
| **`N13`** | `AKI` (exact) | **`8 / 8`** | **0 / 0** | **0.9901** (0.9694) | **`N07 -> N13` single event: exact 2-break RCT (`ACBK/7_8/RCT`, `structure_supported`)** |
| **`N14`** | `tAKI` (exact) | **`8 / 8`** | **0 / 0** | 0.8778 (0.6000) | **`N13 -> N14` single event: exact 2-break RCT (`AKI/7_8/RCT`, `structure_supported`)** |
| **`N08`** | `preAKII` (exact) | **`8 / 7`** | **0 / 0** | **1.0000 (1.0000)** | **`N07 -> N08` single event: exact 2-break RCT**; only the unidentifiable terminal-arm inversion tie `B12:h~B16:h` vs `B19:h~B16:h` remains (identifiability limit) |
| **`N10`** | `AKII` (exact) | **`7 / 7`** | **0 / 0** | **1.0000 (1.0000)** | **`N08 -> N10` only 2 events: exact 2-break RCT (`preAKII/6_7/RCT`, 3rd `structure_supported`!) + `B12:h~B16:h` EEJ**; downstream `N11`/`N12` stay `7/7` (0 amb, 0 conf) |

- **Zero cross-panel regression**: On the frozen 19-sp panel, total conflicts fell **`148 -> 87`** (`ACBK 10 (0/0)`, `AKI amb 2 -> 0`, `tAKI 8 (0/0)`, `AKII 11 (0/0)`, `Camelina` conflicts `2 -> 0`, `Core_L1_L4` conflicts `2 -> 1`); Rosaceae `k8_d0` held steady at `Root = 15 (0) / Rosaceae = 15 (0) / Spiraeoideae = 13 (0)`, 0 conflicts.

### 5.15 Plan B (29-Genome Polyploid Expansion) and Blind Automatic WGD Detection Fixes (2026-12-10/11)

Building on frozen Plan A (26 genomes), **Plan B (29 genomes)** tested collinearity stability under recent polyploid admixture and **blind automatic WGD detection without `ploidy.tsv`**:

1. **Incremental dataset and anonymous nuclear tree**:
   - Added 3 chromosome-level 16-chromosome tetraploids: *Armoracia rusticana* (41,780 genes), *Cardamine enshiensis* (50,269 genes), and *Lepidium didymum* (Ensembl `GCA_963920545.1`, 37,993 deduplicated genes), yielding 5 polyploids + 24 diploids alongside *Gynandropsis gynandra* and *Heliophila variabilis*.
   - `scripts/prepare_panel_expanded29.py` reused all 351 Plan A `.coll` pairs and computed 84 incremental DIAMOND `blastp` + `pancake coll` pairs in 7m 6s (**435 `.coll` pairs / 102,006 raw blocks total**).
   - `inputs/tree_expanded29_nuclear.nwk` (29 leaves / 28 anonymous internal nodes `N01..N28`): `Cardamineae` topology `((Cardamine_hirsuta,Cardamine_enshiensis),Armoracia_rusticana)` had 90.2% quartet support across Jiang's 22,483 nuclear gene trees (8,451 vs 468 vs 446); *Lepidium didymum* was placed between Cardamineae and Erysimeae inside Camelinodae.
   - `run_multigenome` (`multigenome_k8_expanded29_orthquota_v2_l24`, wall time 1h 51m 36s before Tier 1 speedup) converged with **998 families / 22,028 instances / 511,701 placed cols / `plain_fraction = 94.65%` / `span_n50_genes = 39` / `overlay = 142,431` cols (21.77%)**.

2. **Three first-principles fixes for blind WGD detection and `B46`/`B52` sub-threshold leakage (`pytest tests -q`: 605 passed, 0 failed)**:
   - **Empirical multi-copy polyploid auto-detection (`pancake/ancestral/contiguous.py`)**: In `atoms.tsv`, the 5 polyploids and 24 diploids exhibit a **22×–160× natural separation** in multi-chromosome atom fraction (*Lepidium* 80.6%, *C. enshiensis* 73.9%, *Armoracia* 72.7%, *Heliophila* 25.0%, *Gynandropsis* 11.2% vs `0.0%–0.5%` across all 24 diploids). Before selecting `ref_genomes`, species with `>= 5` supported atoms and `>= 3` (`>= 15%`) split across `>= 2` chromosomes are flagged as `empirical_polyploid_genomes`, exempted from single-chromosome `off_signature_chromosome` pruning, and added to `positive_only_leaves`—fixing the blind-run bug where undeclared second subgenomes were silently dropped and WGD recall fell to 0.
   - **Asymmetric WGD-aware copy-count Sankoff DP (`pancake/ancestral/nodes.py`: `_reconstruct_copy_counts`)**: Replaced symmetric Wagner L1 medians with asymmetric Sankoff DP (`halving_weight = 2 > doubling_weight = 1`, updating the auto-WGD threshold to `>= 2*` for hexaploid 3× compatibility). This prevents 3 independent terminal tetraploids (*Armoracia*, *C. enshiensis*, *Lepidium*) from collapsing into a spurious ancestral `N07 -> N13` (`AKI`) WGD followed by two genome-wide halvings, while preserving shared-clade WGD detection.
   - **Blocking polyploid half-threshold leakage on sub-threshold micro-blocks (`pancake/ancestral/contiguous.py`)**: Traced 217 spurious conflicts and `AKII = 8` CARs in 29-sp to `B46` (mean 32.3 cols `< 45`) and `B52`: the `else eff_cols` branch granted polyploids a `45 // 2 = 22` half-threshold even on sub-threshold blocks, allowing 3 `positive_only` tetraploids to propagate both `+B46` and `-B46` across all 28 internal nodes when all 24 diploids were `None`. Tightening that branch to `else cfg.min_locus_columns` dropped tree-wide conflicts **`345 -> 128`** and immediately restored `AKII` to **`7/7` (0 amb / 0 conf)**.

3. **100% blind (zero `ploidy.tsv` + zero internal labels) automatic WGD detection**:

| Blind Panel (No `ploidy.tsv`) | Auto-Detected WGD Branches (`>= 50%` macro-block doubling) | Diploid FPs | Internal-Node FPs | Notes |
|---|---|---:|---:|---|
| **Brassicaceae Plan B (29 genomes)** | **3 / 3 recent tetraploids**: `N14 -> Armoracia_rusticana` (**97.8%**, 44/45), `N15 -> Cardamine_enshiensis` (**93.3%**, 42/45), `N16 -> Lepidium_didymum` (**97.8%**, 44/45) | **0 / 24** (max *Aethionema* 6.7%) | **0 / 28** | Mesopolyploid *Heliophila* 42.2%, ancient *Gynandropsis* 4.4% (honestly below 50% recent-WGD gate; declarable on demand) |
| **Brassicaceae Plan A (26 genomes)** | **0** (no false calls on diploids or older polyploids) | **0 / 24** | **0 / 25** | Blind run preserves `ACBK 8/8, AKI 8/8, tAKI 8/8, preAKII 8/7, AKII 7/7` (`0 amb`) |
| **Rosaceae `k8_d0`** | **1 / 1**: `Spiraeoideae -> Mdo` (13/19 families) | **0** | **0** | Zero regression |

4. **Plan B 29-genome structural evaluation (`results/structure_evaluation_expanded29_nuclear.json`, graph invariants 100% `ok`, `n_blocks = 65`, total conflicts `345 -> 128`, 2 `structure_supported` key events [`ACBK/7_8/RCT` + `AKI/7_8/RCT`], `preAKII/6_7/RCT` as `type_path_candidate`)**:

| Anonymous Node | Published Ref. | CAR / Ref. | `amb` / `conf` | Weighted Purity (Min CAR Purity) | Notes |
|---|---|---:|---:|---:|---|
| **`N07`** | `ACBK` (exact) | **`8 / 8`** | **0 / 0** | **0.9985** (0.9783) | Zero drift across core 8 CARs after adding 3 recent tetraploids |
| **`N13`** | `AKI` (exact) | **`8 / 8`** | 2 / 2 | **0.9879** (0.9667) | 2 conflicts localized to 4-extremity `B07:t/B24:h/B27:h/B23:h` at polyploid *Lepidium* insertion (`N13 -> N16 -> N17`) |
| **`N17`** | `tAKI` (exact) | **`8 / 8`** | **0 / 0** | 0.8904 (0.7143) | Minimum CAR purity rose over 26-sp (`0.6000 -> 0.7143`) |
| **`N08`** | `preAKII` (exact) | **`8 / 7`** | **0 / 0** | **0.9992** (0.9959) | Maintains identifiability bound 8/7 |
| **`N10`** | `AKII` (exact) | **`7 / 7`** | **0 / 0** | **0.9992** (0.9959) | Converged back from 8 to **`7/7`** (`0 amb / 0 conf`) after `B46`/`B52` fix |

### 5.16 Plan C (34-Genome High-Ploidy + Scaffold Admixture), C1 Defenses, and `perf/multigenome-tier1` Speedup (2026-12-11)

1. **`perf/multigenome-tier1` (`d7242a7`) speedup and byte-level equivalence (unified `--min-block-density 0.5`, `pytest tests -q`: 762 passed, 0 failed)**:
   - **26 species (70,425 blocks)**: `51m 56s -> 7m 16.0s` (**7.15× speedup**), peak RSS `9.32 GiB`, **14 / 14 core output files SHA-256 byte-identical** to frozen baseline;
   - **29 species (102,006 blocks)**: `1h 51m 36s -> 11m 15.5s` (**9.91× speedup**), peak RSS `13.42 GiB`, **14 / 14 core output files SHA-256 byte-identical** to frozen baseline;
   - **34 species (181,413 blocks, incl. 101k-gene octoploid)**: Tier 1 took **18m 49.6s** (peak RSS `21.30 GiB`); merging `perf/multigenome-rss-and-t2` (`b282592`, `865 passed`) further reduced this to **11m 55.3s** (**1.58×** over Tier 1) and peak RSS **9.19 GiB** (**-56.9% / 2.32× memory reduction**), with **14 / 14 core output files SHA-256 byte-identical**. (In the later live `scaling_report.json` probe under v3 `orthology_quota`, 34-sp multigenome measured `800.1 s` [`13m 20s`] / `10.76 GiB` RSS and contiguous reconstruction `5.17 s` / `428 MiB` RSS.)

2. **Three scaffold-aware first-principles defenses (C1)**:
   - **Per-atom multi-locus overlap copy depth (`0d11e37`, `pancake/ancestral/contiguous.py`)**: Fixed false inflation of `leaf_counts` to `2` when a single diploid macro-block is split by a scaffold break or clade-specific translocation, eliminating spurious `copy_conflict` and false WGDs on fragmented diploids while preserving true 2×/3×/4× polyploid copy numbers.
   - **Empirical `L95` fragmented-assembly auto-detection and exclusion from `ref_genomes` (`pancake/ancestral/contiguous.py`)**: Using the baseline sequence count covering 95% of atom columns across non-polyploid ingroups (`frag_thresh = max(12, ceil(1.8 * base_l95))`), automatically flags fragmented assemblies (alongside explicit `KaryotypeConfig.scaffold_genomes`), preventing artificial scaffold breaks from shattering macro-block signatures.
   - **DESCHRAMBLER / Ragout-style extremity-level free-end censoring (`censored_leaf_extremities`, `pancake/ancestral/nodes.py` & `contiguous.py`)**: Marks unobserved adjacencies as `unknown` (`None`) solely when **both extremities are unbound (scaffold free ends)** on a fragmented leaf, preserving observed internal scaffold adjacencies (`True`) and internal non-adjacencies (`False`).
   - **Small-clade control and Liu (2018) simulated fragmentation test**: In a 9-species clade (7 chromosome-level diploids + *Myagrum* 5.03 Mb N50 + *Conringia* 9.09 Mb N50), C1 reduced block fragmentation `20 -> 10`, restored all 5 `AKII` nodes from `8/7/8/9/9` to **`7/7/7/7/7` (0 amb / 0 conf)**, and cut *Myagrum* false fissions `5 -> 0`. Artificially splitting *Isatis* into 21 or 70 pieces (~1.5 Mb limit) saw C1 reduce false WGDs `1 -> 0` and false leaf fissions `2 -> 0`, with zero additional degradation from 21 to 70 pieces.

3. **Full Plan C 34-genome benchmark (24 diploids + 8 polyploids + 2 real scaffold assemblies, `prepare_panel_expanded34.py` / `tree_expanded34_nuclear.nwk`)**:
   - Added 5 species (160 new pairs over Plan B; **+143 newly computed `.coll` pairs** after reusing 17 pre-computed pairs from `c1_small_clade_exp/small9/` alongside the 435 Plan B pairs; **595 pairs total**): *Arabidopsis suecica* (13 chr / 54,753 genes, 4×), *Camelina sativa* (20 chr / 80,532 genes, 6×), *Cardamine occulta* (32 chr / 101,048 genes, 8×), *Conringia planisiliqua* (19 scaffolds >= 50 genes / 19,698 genes, N50 9.09 Mb), and *Myagrum perfoliatum* (26 scaffolds >= 50 genes / 25,008 genes, N50 5.03 Mb).
   - **100% blind test (no `ploidy.tsv`, no `scaffold_genomes`, no internal tree labels)**:
     - Auto-detected **7 / 7 ingroup polyploids** and **2 / 2 real scaffold assemblies** (`0 / 24` diploid false positives);
     - Auto-detected **6 / 6 recent polyploid WGDs** (**0/24 diploid FPs, 0/2 scaffold FPs, 0/33 internal-node FPs, tree-wide `copy_conflict = 0`**): *Armoracia* 77.4%, *C. enshiensis* 80.6%, *Lepidium* 83.9%, *A. suecica* **96.8%** (mode 2×), ***Camelina sativa* 100.0% (mode 3×)**, ***Cardamine occulta* 100.0% (coverage 4×)**; *Myagrum* and *Conringia* both `0.0%` at `>= 2×`.
   - **34-species C1 ablation**: With C1 disabled, the 5 internal `AKII` nodes fragmented to `10, 9, 10, 10, 10` (*Myagrum* 9 false fissions, *Conringia* 11 false fissions); enabling C1 converged them to **`8, 8, 8, 8, 8` (0 amb / 0 conf, 1.0000 purity)**, cutting *Myagrum* false fissions **`9 -> 0`** and *Conringia* **`11 -> 4`**.
   - **34-species 5-ancestor structural evaluation (`results/structure_evaluation_expanded34_nuclear.json` after the §5.17 fixes: graph invariants 100% `ok`, `n_blocks = 41`, total conflicts `152 -> 137`, 2 `structure_supported` RCTs [`ACBK/7_8/RCT` + `AKI/7_8/RCT`]; all three 26/29/34 panels converged uniformly to `8/8/8/8/7`)**:

| Anonymous Node | Published Ref. | CAR / Ref. | `amb` / `conf` | Weighted Purity (Min CAR Purity) |
|---|---|---:|---:|---:|
| **`N07`** | `ACBK` (exact) | **`8 / 8`** | **0 / 0** | **0.9986** (0.9753) |
| **`N15`** | `AKI` (exact) | **`8 / 8`** | 2 / 2 | **0.9884** (0.9647) |
| **`N20`** | `tAKI` (exact) | **`8 / 8`** | **0 / 0** | 0.8851 (0.6000) |
| **`N08`** | `preAKII` (exact) | **`8 / 7`** | **0 / 0** | **1.0000 (1.0000)** |
| **`N10`** | `AKII` (exact) | **`7 / 7`** | **0 / 0** | **1.0000 (1.0000)** |

### 5.17 34-Species +1 CAR Convergence Fixes and Four Scientific Challenges to Jiang et al. (2025) (2026-12-11)

Edge-by-edge comparison across the 26-, 29-, and 34-species reconstructions and the published ancestor tables of Jiang et al. (2025) first resolved two engineering artifacts so all three panels converged uniformly, and then documented four independent scientific findings challenging conclusions in the published paper:

#### A. Root Cause and Resolution of Simultaneous `+1` CAR Drift in 34-Species `ACBK / preAKII / AKII` (`865 passed`)

1. **Two first-principles fixes (`pancake/ancestral/contiguous.py`)**:
   - **Diploid established-block floor (`KaryotypeConfig.min_established_locus_columns = 15`)**: In 34-sp, *Eutrema* `B29` (`ref_c = 74.3`) was compressed to 19 columns by upstream polyploid overlays—satisfying the relative threshold `ceil(0.25 * 74.3) = 19` but clipped by the hardcoded floor `20`. Lowering the diploid established-block floor (`ref_c >= 45`) from `20` to `15` (keeping `20` for polyploids to block paralog fragments) immediately restored *Eutrema* `B29` and brought the entire `AKII` clade (`N10..N14`, including *Myagrum* and *Conringia*) back to **`7/7` (0 amb / 0 conf)**.
   - **Excluding polyploids as `spanning` outgroup arbitration seeds (`diploid_stem_sisters`)**: Deep inspection of why `N08 -> N10` and `N07 -> N08` remained blocked revealed that rearranged mesopolyploid *Heliophila variabilis* had been permitted as a seed in `_spanning_outgroup_corroboration`, injecting an ancient `At-α` paralogous join `B12:h~B27:t` into outgroups and occupying extremity `B27:t` at `N09`. Excluding `effective_poly_leaves` from spanning seeds and candidate pairs eliminated the spurious *Heliophila* injection and restored exact 2-break RCTs on `N08 -> N10` and `N07 -> N08`, reducing **34-sp total conflicts `152 -> 137` and converging all five ancestors to `ACBK 8/8`, `AKI 8/8`, `tAKI 8/8`, `preAKII 8/7`, and `AKII 7/7` (matching 26/29-sp; 19-sp conflicts `87 -> 75`; 34-sp blind 6/6 WGDs + 2/2 scaffolds zero regression)**.
   - **Upstream root-cause note**: `pancake/multigenome/backbone.py` (`_minority_short_runs` / `_subscale_runs`) demoting 88 + 52 columns in 34-sp *Eutrema* `GWHCBIY00000127:2241-2730` was the upstream cause of `B29` shrinkage, logged for future multigenome refinement.
2. **Reason for the apparently lower `tAKI` purity (`0.88`) in the legacy evaluator**: The `tAKI` reference table contains 27,771 genes, but the old exact-boundary crosswalk mapped only **117 genes (90 anchors in macro-blocks**, vs 15,026 in `AKII` and 14,324 in `preAKII`), creating small-denominator noise (later resolved by the UTR-vs-CDS overlap crosswalk in `scoring_rubric.json`, lifting `tAKI` mappable genes to `14,713` and `tAKI` purity to `0.999` / `ARI 0.998`); `tAKI` CAR count stayed **`8/8`** across 26/29/34 species.

#### B. Four Scientific Challenges to Jiang et al. (2025) (2026-12-11 Audited Revision)

> **Audit and errata note**: All four findings below were cross-verified against the 34-species independent reconstruction (`n_blocks = 41`, `structure_evaluation_expanded34_nuclear.json`), all 595 raw `.coll` files, rate-corrected BLASTp identity comparisons, the main figures (Figs. 1, 2, 4, 5) and supplementary datasets (`SuppData2`, `SuppData3`, `Source Data Fig. 4b / SuppFig 20`) of Jiang et al. (2025), and the 22,483 published (18,727 unique) nuclear gene trees. Earlier draft misstatements regarding *Lepidium didymum* carrying an "intact ancestral `ACBK` state", the DCJ step counts in Challenge #2 (`3 = 3 = 3` rather than `2 = 2`), and misattribution of `Core_L1_L4` in Challenge #4 were fully corrected against primary data.

1. **Challenge #1 (Geometric disproof, doubly confirmed): `ACBK -> preAKII` can be neither an end-to-end fusion `ACBK/5_8/EEJ` nor a classic 1-step NCI; it requires `>= 2` DCJ operations**
   - **Internal contradiction in the published paper**: Jiang et al. (2025) text (p. 3), Fig. 2, Fig. 4b, and `SuppData2` (`AK17`, `mpy1s5: 571`) annotate `ACBK -> preAKII` as an end-to-end fusion `ACBK/5_8/EEJ` (`preAKI/5_8/EEJ`) and state in the Discussion (p. 7) that *"no NCF events were detected in this study"*. Yet the paper's own official files show:
     - `ACBK.chr.txt` defines `ACBK5 = chi2s5: 1..3070` (`#E2974F`) and `ACBK8 = mpy1s5: 572..2679` (`#FCBCD7`); `preAKII.chr.txt` defines `preAKII7 = mpy1s5: 1..4602`;
     - `Megadenia_pygmaea_ACBK.ancestor.txt` explicitly shows `mpy1s5` as a three-part nested insertion: `5: 1..557 (#E2974F, ACBK5)` — `5: 558..2583 (#FCBCD7, ACBK8)` — `5: 2584..4451 (#E2974F, ACBK5)`;
     - `SuppData3` (rows 49–50, 53–61) records `AK17` (`mpy1s5: 571`) at **`ACBK5` gene 878** (out of 3,042; **28.9% internal**, directly adjacent to the Fig. 4a CGB **`KL/MN` centromere boundary at gene 814**) joined to `ACBK8` gene 1; meanwhile `AKII` marker `AK19_2` (*Thlaspi* `chr5:1677` / *Eutrema* `chr1:1641` / *Isatis* `chr7:1880`) cuts at the exact same internal locus **`ACBK5` genes 875–895**, while `AK19_1` joins the opposite end of `ACBK8` (gene 2,108). A pure EEJ (1 breakpoint joining two telomeres with zero internal cuts) cannot geometrically cleave the interior of `ACBK5`.
   - **Second geometric proof from the 34-species pipeline and raw `.coll` files (`ACBK8` itself is also internally cleaved)**:
     - Mapping 34-sp macro-blocks onto *Arabidopsis thaliana* (TAIR10 Mb) and Lysak (2016) CGBs (`A–X`) defines six chromosomal arm units:
       - `ACBK5` (`N07_C06`): $P = (\text{-B23} \to \text{+B18})$ (CGB K-L, *Cardamine* `chr5:11..708`), $Q = (\text{+B03})$ (CGB M-N, `chr5:742..2479`), internal break $P\mid Q =$ `B18:t~B03:h`;
       - `ACBK6` (`N07_C08`): $R = (\text{+B05})$ (CGB E), $S = (\text{+B29} \to \text{-B17})$ (CGB D), internal break $R\mid S =$ `D/E`;
       - `ACBK8` (`N07_C02`): $X = (\text{-B13} \to \text{+B21} \to \text{+B26} \to \text{+B28})$ (CGB X-Q-W), $Y = (\text{-B27} \to \text{+B20})$ (CGB V), where **`B28:t~B27:t` ($X\mid Y$) is internally contiguous in ancestral `ACBK8`** (spanned continuously by raw `.coll` blocks with 107–200 anchors/side across >10 Camelinodae species at *Cardamine* `chr3:2625`, and intact in *Heliophila* `chr7`).
     - By excerpting `mpy1s5: 572..2679` as `ACBK8`, the paper **unintentionally adopted *Megadenia*'s already circularly permuted `(-X) -> (-Y)`** (where the original telomeres `B13:t` and `B20:t` fused internally at `mpy1s5: 1888|1889` and the original interior `B28~B27` split to ends `572` and `2679`) as ancestral `ACBK8`.
     - Comparing all three states: `ACBK` $= (P\to Q,\; X\to Y,\; R\to S)$; *Megadenia* `mpy1s5` $= P\to(-X)\to(-Y)\to Q$ (shared `AK17`: `B18:t~B28:t`, private `B13:t~B20:t`, and `B27:t~B03:h`); `AKII` (`N10`, all 6 Brassicodae species) $= X\to(-P)\to(-Y)\to S$ + $(-Q)\to(-R)$ (likewise cleaving both $P\mid Q$ and $X\mid Y$, sharing `AK17`: `B18:t~B28:t`, with the second junction `B23:t~B20:t`).
     - **DCJ lower-bound proof**: Because both $P\mid Q$ and $X\mid Y$ are cleaved and 3 new adjacencies arise, not only is a pure EEJ (1 DCJ, 0 internal cuts) impossible, **a classic 1-step telomere-to-centromere NCI (keeping `B28~B27` intact to yield $P\to X\to Y\to Q$) is also ruled out**. True evolution requires at least **2 DCJ steps**: either **(a) a whole-arm/pericentromeric `ACBK/5_8/RCT` ($P\mid Q + X\mid Y \to X\to(-P) + (-Y)\to Q$) + 1 EEJ**, or **(b) a 2-DCJ circularization-insertion NCI** (donor telomere circularization followed by internal cleavage and insertion).

2. **Challenge #2 (Disproof of published `preAKII` orientation + new discovery in *Heliophila* `chr6`): Forcing `preAKII (n = 7)` with *Megadenia* orientation is unsupported; diploids give an exact `3 = 3 = 3` DCJ tie, and incorporating *Heliophila* makes the paper's model strictly worst**
   - **Whole-arm inversion evidence in raw `.coll`**: `mpy1s5: 13..1888` ($P\to(-X)$, 1,874 genes) forms a **single unbroken inverted collinear block** against all of Brassicodae: vs *Eutrema* `GWHCBIY00000127: 1..1726` (**`n = 1,427, -`**), vs *Isatis* `chr1: 10..1901` (**`n = 1,412, -`**), vs *Thlaspi* `OU466858.1: 2..1605` (**`n = 1,226, -`**). Both added scaffold species also carry the `AKII` orientation junction `B23:t~B20:t` (*Myagrum* `mpe1s_1`: **322 + 103** anchors; *Conringia* `cpl1s_FNXX01000013.1`: **274 + 83** anchors). Scanning all 34 species' raw `.coll` files (±350 genes, `>= 8` anchors/side), ***Megadenia*'s `B13:t~B20:t` junction is shared by `0 / 33` other species**.
   - **Nuclear gene-tree quartet placement of both scaffold species** (18,727 unique nuclear gene trees; parentheses give the 22,483-tree count including duplicate `5.nwk`): `(Myagrum, Isatis) | (Eutrema, Megadenia)` = **96.0%** (10,503/10,943; full 96.1%), `(Conringia, Isatis) | (Eutrema, Megadenia)` = **93.7%** (8,309/8,865; full 93.8%), `(Conringia, Myagrum) | (Schrenkiella, Eutrema)` = **90.4%** (7,378/8,163; full 90.5%)—both nest deeply inside `AKII` and cannot polarize `preAKII`.
   - **Exact diploid DCJ tie (`3 = 3 = 3`, excluding the shared subsequent `preAKII/6_7/RCT`)**:
     - Model A — `preAKII (n = 8)` (`N08`: $X\to(-P)$ + $(-Y)\to Q$): `1 RCT + 2 independent EEJs` = **3 DCJ**;
     - Model B — `preAKII (n = 7, AKII orientation)` ($X\to(-P)\to(-Y)\to Q$): `2 DCJ (RCT+EEJ) + 1 whole-arm inversion (-> Megadenia)` = **3 DCJ**;
     - Model C — `preAKII (n = 7, Megadenia orientation = published preAKII.chr.txt)` ($P\to(-X)\to(-Y)\to Q$): `2 DCJ (RCT+EEJ) + 1 whole-arm inversion (-> AKII)` = **3 DCJ**.
   - **New finding — *Heliophila variabilis* `chr6` (also in Heliophilodae) carries the intact `AKII`-oriented block**:
     - Raw `.coll` blocks show `Hva chr6: 714..1432` aligns to *Eutrema* `GWHCBIY00000127: 1837..334` as a **single 363-gene continuous inverted block** (vs *Isatis* `chr1: 2068..299` `n = 362`; vs *Thlaspi* `n = 212`; vs *Schrenkiella* `n = 218`), **simultaneously spanning `AK17` (`B18:t~B28:t`, 87 + 55 anchors, 0-gene gap) and the `AKII`-orientation junction (`B23:t~B20:t`, 97 + 28 anchors, 2-gene gap)**, whereas the other subgenome `Hva chr7: 690..1483` retains **intact ancestral `ACBK8`** (`-Y -> -X`).
     - Median BLASTp protein identity (paired common genes, rate-controlled against *Cardamine hirsuta* outgroup):

     | Region (Common Genes $n$) | vs *Megadenia* | vs *Eutrema* | vs *Isatis* | vs *Cardamine* | `Mpy` vs `Eut` Wins (Genes) |
     |---|---:|---:|---:|---:|---|
     | Outgroup control: `Car ACBK8` (1,789) | 83.50% | 83.30% | 82.10% | — | Baseline diff `+0.20 pp` |
     | Outgroup control: `Car ACBK7` (3,532) | 85.40% | 83.70% | 83.40% | — | Baseline diff `+1.70 pp` |
     | `Hva chr6` flanking `ACBK7` (1,046) | **84.80%** | 82.40% | 82.75% | 81.70% | **`Mpy > Eut` 630 : 279** |
     | `Hva chr7` ancestral `ACBK8` (620) | **80.65%** | 78.70% | 78.10% | 77.45% | **`Mpy > Eut` 401 : 195** |
     | `Hva chr6` `AKII`-like `Y-P-X` (530; split `Y/P/X`) | 81.50% (`77.2/82.0/83.25%`) | **82.10%** (`78.7/82.5/83.30%`) | 80.70% | 79.85% | **`Eut > Mpy` 284 : 238** (~3 pp shift vs flank) |

     - **Verdict**: If `Hva chr6` is a non-introgressed Heliophilodae subgenome, `Hva chr6 + AKII` breaks the tie in favor of **Model B (`preAKII n = 7`, `AKII` orientation, 3 DCJ)**, defeating both Model A (4 DCJ, convergent EEJ) and the paper's Model C (4 DCJ, convergent whole-arm inversion). If `Hva chr6` derives from ancient stem-Brassicodae introgression during allopolyploidization, the diploid state returns to the `3 = 3 = 3` tie. Under either scenario, **copying *Megadenia* `mpy1s5` verbatim into `preAKII.chr.txt` is unsupported**.

3. **Challenge #3 (Core synapomorphy conflict confirmed; earlier "intact `ACBK`" wording corrected): *Lepidium didymum* (Lepidieae) underwent its own independent `ACBK/7_8/RCT` shifted ~290–300 genes from `AKI`, while both subgenomes span both `AKI` breakpoints with zero gaps and definitively lack `AKI`'s `ACBK/7_8/RCT`**
   - **Exact leaf-karyotype recovery from raw `.coll` and 34-sp**: *L. didymum* (`n = 16`) does **not** retain an unrearranged `ACBK7/8`; rather, it experienced an independent pre-tetraploidization `ACBK/7_8/RCT` (2 copies: `chr6/chr9` + `chr13/chr14`, plus 1 copy of `ACBK/5_6/RCT` on `chr10/chr15`, matching Jiang Fig. 5a–b). Its breakpoints fall at `mpy1s4: 1584|1585` (**inside 34-sp macro-block `B11`**, corresponding to Jiang `ACBK7: 2524`) and `mpy1s5: 1464|1466` (**inside 34-sp macro-block `B13`**, corresponding to Jiang `ACBK8: 888`), shifted ~290–300 genes from the `AKI` breakpoints (`mpy1s4: ~1885` = `ACBK7: 2244` [`B11|B08`]; `mpy1s5: ~1175` = `ACBK8: 604` [`B13|B21`]). Because *L. didymum* cuts inside `B11` and `B13`, its `B11_right~B08` and `B13_prox~B21` boundaries remain in the ancestral state at macro-block resolution.
   - **Gap-free spanning of both `AKI` breakpoints across both subgenomes (proving absence of `AKI`'s `ACBK/7_8/RCT`)**:
     - Spanning `ACBK7: 2244` (`mpy1s4: 1885`): `chr13: 365..2040` <-> `mpy1s4: 1585..3920` (**single block, 1,208 genes**) and `chr14: 93..1780` <-> `mpy1s4: 3940..1585` (**single block, 1,195 genes**);
     - Spanning `ACBK8: 604` (`mpy1s5: 1175`): `chr6: 1403..2089` <-> `mpy1s5: 1398..574` (**single block, 524 genes**) and `chr9: 423..1094` <-> `mpy1s5: 574..1464` (**single block, 552 genes**).
   - **34-sp three-topology sensitivity ablation and internal contradiction in Jiang Fig. 5c**:

     | *L. didymum* Topological Placement | 34-sp Total Conflicts | Camelinodae Internal `amb/conf` | Evolutionary Path Behavior |
     |---|---:|---|---|
     | (1) Current nuclear tree `(Card, (Lepid, tAKI))` | 137 | `N15(2/2), N16(3/2), N19(4/2)` | Forced spurious exact reversal on `N15 -> N19` and re-gain on `N19 -> N20` |
     | (2) Jiang Fig. 5c caption text ("sister relationship") `((Lepid, Card), tAKI)` | 137 | `N15(2/2), N16(5/2), N19(2/2)` | **Also forced into a spurious exact reversal on `N15 -> N16`** |
     | (3) Basal to `AKI`: `(Lepid, (Card, tAKI))` | **125 (-12)** | **`N16(0/0), N19(0/0), N20(0/0)` all zero** | `ACBK -> N15` 0 events; `N15 -> AKI` exact 1 RCT; `AKI -> tAKI` exact 1 RCT |

   - **Conclusion**: Jiang et al. (2025) text (p. 6) and Fig. 5c caption claim *"a sister relationship between Cardamineae and Lepidieae"* (topology 2), which **directly contradicts** both the `ACBK/7_8/RCT` synapomorphy and the paper's own Fig. 5c diagram / Fig. 4b (which depict topology 3). Furthermore, *Eutrema*-rate-corrected proteome identities across 34 species show only `+0.3%–0.7%` separation among basal `Cardamineae / Lepidieae / tAKI` internodes (`n = 20,608–32,482` genes), pointing either to **Lepidieae diverging prior to `AKI`'s `ACBK/7_8/RCT`** or to **ILS / introgression** during the rapid basal radiation of Camelinodae (consistent with cytonuclear discordance in Hendriks et al. 2023).

4. **Challenge #4 (Corrected attribution + three verified nuclear-gene-tree contradictions and data defects inside Jiang 2025)**
   - **Attribution correction (retracting earlier `Core_L1_L4` misattribution)**: Re-inspecting Jiang et al. (2025) Fig. 2 (explicitly following Hendriks et al. 2023) and Fig. 4b confirms the **paper did NOT place `Heliophilodae` outside `Arabideae`/`Lineage III`**—both figures place `(Heliophilodae, Brassicodae)` under `preAKII`, with `Arabodae` (including *Meniocus* per German & Hendriks 2023 *PhytoKeys*), `Hesperodae`, and `Aethionema` outside. Pseudo-nodes `Core_L1_L4`/`Core_L1_L3` originated in PANCAKE's early input trees (`tree_expanded19.nwk`/`tree_expanded26.nwk`), so the §5.13 purity jump (`0.9351 -> 1.0000`) reflected fixing PANCAKE's own legacy input tree.
   - **Three verified findings strictly within Jiang et al. (2025)'s own nuclear gene-tree data**:
     1. **Published dataset duplication and omission (`ACBK5` is a byte-for-byte duplicate of `ACBK1`)**: Official GitHub `phylogenetic/1.nwk` and `5.nwk` have **identical MD5 checksums** (`02668df3212c097c84af2977bce19478`, 3,756 trees each), and the published *Nature Communications* `Source Data (Supplementary Figure 20)` has **character-for-character identical ASTER trees for `ACBK5` and `ACBK1`**. The reported 22,483 nuclear gene trees thus contain only **18,727 unique trees (7 chromosomes)**, omitting `ACBK5`—the very chromosome involved in `ACBK/5_8/EEJ`.
     2. **The 18,727 unique nuclear gene trees and `Supplementary Figure 20` do not support `(Heliophilodae, Brassicodae)` monophyly; instead they reveal a highly significant non-tree-like ancient reticulation signal ($q_1 \approx q_2 \gg q_3$)**:

        | Quartet Test (7 Deduplicated Chrs, 18,727 Unique Trees) | Informative Trees $n$ | `(Mpyg, Bras)` | `(Mpyg, Came)` | `(Bras, Came)` |
        |---|---:|---:|---:|---:|
        | Pooled 4 outgroups (`Esal` / `Crub` / `Out`) | **10,138** | **3,762 (37.1%)** | **3,758 (37.1%)** | **2,618 (25.8%)** |
        | Alternate species (`Tar` / `Cfle` / `Out`) | 6,867 | 2,524 (36.8%) | **2,633 (38.3%)** | 1,710 (24.9%) |
        | Single outgroup: *Aethionema* only | 8,862 | 3,281 (37.0%) | 3,311 (37.4%) | 2,270 (25.6%) |
        | Single outgroup: *Gynandropsis* A / B | 2,238 / 2,252 | 34.2% / 36.5% | 37.4% / 36.0% | 28.4% / 27.5% |
        | Single outgroup: *Theobroma* only | 2,614 | 38.6% | 35.7% | 25.7% |

        - Among the 7 unique chromosome ASTER trees in `Supplementary Figure 20`, **4/7 (`ACBK1, 2, 3, 6`; 5/8 counting duplicate `ACBK5`) place *Megadenia* sister to `Camelinodae`**, while only 3/7 (`ACBK4, 7, 8`) support `(Megadenia, Brassicodae)`.
        - Under the multispecies coalescent (MSC), any strictly bifurcating tree + ILS requires $q_1 > q_2 = q_3$ and **cannot generate the symmetric $q_1 \approx q_2 \gg q_3$ pattern observed consistently across all four outgroups (`37.1%` vs `37.1%` vs `25.8%`, $z = 16.0, p < 10^{-55}$)**, strongly implicating ancient hybridization/reticulation of Heliophilodae between Camelinodae and Brassicodae (consistent with *Heliophila* carrying both `AKII`-like `chr6` and ancestral `ACBK8`-like `chr7` in Challenge #2).
     3. **Polytomies in Fig. 2 are strongly resolved in the paper's own 18,727 unique nuclear gene trees**: Camelinodae resolves as `Cardamineae` basal (**78.2%**, `n = 7,134`) -> `Erysimeae` (**74.5%**, `n = 7,543`) -> `(Crucihimalayeae, Boechereae)` sister to `(Camelineae, Arabidopsideae)` (**58.8%**, `n = 11,066`); Brassicodae resolves as `((Eutrema, Thlaspi), (Schrenkiella, (Conringia, (Isatis, Myagrum))))` (**75.5% / 90.4% / 93.7% / 96.0%**).

## 6. Interactive HTML Report Status

> Note: All 12 HTML report files (`19 / 26 / 29 / 34-sp` × `qc / evolution / filmstrip`) were subsequently regenerated on 2026-12-16 from the `v3` multigenome runs with `--evidence-dir` attached via `bash run.sh html` (see §9–§10); the bullets below record the earlier developmental snapshots for provenance.

- **2026-12-11 Plan B 29-species anonymous nuclear triplet (`html/brassicaceae_jiang2025_expanded29_*`)**:
  - **QC Atlas** (`html/brassicaceae_jiang2025_expanded29_qc.html`): Built from `multigenome_k8_expanded29_orthquota_v2_l24` (29 genomes / **998 families / 22,028 instances / `median_columns = 16.0` / `plain_fraction = 94.65%` / `span_n50_genes = 39`**);
  - **Evolution & Filmstrip** (`html/brassicaceae_jiang2025_expanded29_nuclear_evolution.html`, `html/brassicaceae_jiang2025_expanded29_nuclear_filmstrip.html`): Built from `tree_expanded29_nuclear.nwk` + `ploidy_expanded29_nuclear.tsv` (`--skeleton contiguous --spanning-coll-dir ... --root-node N07`), embedding **90 nodes / 56 branches / 65 macro-blocks**, `display_root = N07`, `spanning_arbitration.status = evaluated` (`N07 = 8, N13 = 8, N17 = 8, N08 = 8, N10 = 7`), with ancestral exports under `data/_cache/brassicaceae_jiang2025/ancestral_expanded29_nuclear/`.
- **2026-12-10 Plan A 26-species anonymous nuclear triplet (`html/brassicaceae_jiang2025_expanded26_*`)**:
  - **QC Atlas** (`html/brassicaceae_jiang2025_expanded26_qc.html`): Built from `multigenome_k8_expanded26_orthquota_v2_l24` (26 genomes / **846 families / 17,061 instances / `median_columns = 18.0` / `plain_fraction = 94.29%` / `span_n50_genes = 47`**);
  - **Evolution & Filmstrip** (`html/brassicaceae_jiang2025_expanded26_nuclear_evolution.html`, `html/brassicaceae_jiang2025_expanded26_nuclear_filmstrip.html`): Built from anonymous `tree_expanded26_nuclear.nwk` + `ploidy_expanded26_nuclear.tsv` (`--skeleton contiguous --spanning-coll-dir ... --root-node N07`), embedding **83 nodes / 50 branches / 66 macro-blocks**, `display_root = N07`, `spanning_arbitration.status = evaluated` (`N07 = 8, N13 = 8, N14 = 8, N08 = 8, N10 = 7, N11 = 7, N12 = 7`, all `0 amb / 0 conf`), with neutral IDs `N01..N25` and hover tooltips listing extant clade members; ancestral exports under `data/_cache/brassicaceae_jiang2025/ancestral_expanded26_nuclear/`.
- **Historical 19-species dedup `d = 0.5` baseline triplet**: `html/brassicaceae_jiang2025_{qc,evolution,filmstrip}.html` originally corresponded to 19-genome run `215d0a74fc1384c2` (140 macro-blocks / 697 families / 9,884 instances / `plain_fraction = 94.59%` / `span_n50_genes = 63`; ancestral exports under `ancestral_dedup_d0p5/`), later refreshed to `v3` in §9–§10.
- Sequence evidence (`--evidence-dir`) was initially `unknown` in these 2026-12-10/11 snapshots and was integrated end-to-end on 2026-12-16 (see §10).

## 7. Memory Profiling and Optimization (2026-12-09)

### 7.1 Production Baseline vs Profiler Overhead

Inputs: 19 genomes, 580,258 BED genes, 190 `.coll` files, 36,007 raw blocks, and 3,599,003 anchor records (`K = 8`, `min_block_density = 0.5`, `use_ks = False`; 4,442 blocks admitted into `ColumnModel`).

| Execution Mode | Wall Time | Peak RSS | `tracemalloc` Peak | Exit Code |
|---|---:|---:|---:|---:|
| Direct run + `/usr/bin/time -v` | **7:20.15** | **10,095,900 KiB = 9.63 GiB (10.34 GB)** | Off | 0 |
| `tracemalloc` + outer `/usr/bin/time -v` | **31:41.10** | **19,514,704 KiB = 18.61 GiB** | **9,880,123,896 B = 9.20 GiB** | 0 |

Profiler instrumentation increased wall time by ~**4.32×** and peak RSS by ~**8.98 GiB**; the 18.61 GiB figure must not be reported as production memory demand. `tracemalloc` tracks Python allocations rather than RSS and excludes native allocations.

All 21 direct outputs of `run_multigenome` were byte-identical between the two runs (the original `multigenome_k8` directory additionally contained 4 downstream ancestral files).

### 7.2 Measurement Boundaries and Artifacts

Taking the final `tracemalloc` snapshot after `main()` returns yields only **41.7 MiB** live memory because large local objects have already been freed; end-of-run snapshots must not be used to diagnose peak phases or prioritize memory optimizations.

- Production re-test output: `data/_cache/brassicaceae_jiang2025/multigenome_k8_memcheck_20261209/`
- Allocation trace output: `data/_cache/brassicaceae_jiang2025/multigenome_k8_memprofile_20261209/`
- Allocation report: `data/_cache/brassicaceae_jiang2025/memory_profile_k8_d0p5_20261209.json`
- The historical 26.2 GB figure for `density = 0` was not re-run prior to memopt (see §5.7 for post-memopt `d = 0.0` at 19.10 GiB).

### 7.3 Stage-Boundary RSS (Pre-Optimization Baseline)

To avoid profiler overhead, a third run recorded current `/proc/self/status` RSS and `getrusage` peak at function boundaries without changing algorithm logic: wall time **6:45.13**, peak RSS **10,149,272 KiB = 9.68 GiB** (+0.05 GiB vs production run), with all 21 direct outputs byte-identical.

Stage-boundary RSS deltas below are approximate (Python's allocator retains freed arenas, and nested stages are not additive):

| Stage | Current RSS: Before -> After | Stage Delta | Assessment |
|---|---:|---:|---|
| BED row loading | 0.07 -> 0.38 GiB | +0.31 GiB | Visible dict overhead, not primary peak |
| `Panel.from_records` | 0.38 -> 0.52 GiB | +0.14 GiB | Co-resident with BED rows |
| 190 `.coll` file reads | 0.52 -> 1.75 GiB | **+1.23 GiB** | Baseline for 3.6M expanded anchor objects |
| `ColumnModel` (with anchor evidence) | 1.76 -> 2.68 GiB | +0.92 GiB | `AnchorEvidence` adds ~0.27 GiB net |
| `build_profiles` | 2.68 -> 2.80 GiB | +0.12 GiB | Non-peak |
| `backbone_total` | 2.83 -> 8.90 GiB | **+6.07 GiB** | **Process-wide 9.68 GiB peak occurs here** |
| Initial `IncrementalOrderCuts` index | 2.89 -> 3.07 GiB | +0.18 GiB | Small slice of backbone; cannot explain subsequent ~5.83 GiB growth |
| Copy phasing / hierarchical blocks | 8.90 -> 8.90 GiB | ~0 | No new visible RSS peak |
| JSON / dual-channel / adjacency export | 8.84 -> 8.84 GiB | ~0 | Serialization is not the memory bottleneck |

Stage-measurement artifacts:
- `data/_cache/brassicaceae_jiang2025/multigenome_k8_memstages_20261209/`
- `data/_cache/brassicaceae_jiang2025/memory_stages_k8_d0p5_20261209.json`

### 7.4 Hotspot Attribution and Read-Only Slimming (2026-12-09, `memopt` Merged to `main`)

Following §7.3, we first added read-only RSS/counter probes gated by `PANCAKE_MEM_PROBE` inside `build_backbone`, `IncrementalOrderCuts.evaluate`, and `Layout.__init__` (zero overhead/change when unset), then removed unconsumed or purely derived large objects, and finally broke inter-round double residency. None of the edits altered algorithm semantics: at every stage, 20/21 direct outputs matched `multigenome_k8_memcheck_20261209` byte-for-byte (`atlas_meta.json` stores checkout paths and is excluded by design), and `tests/multigenome` + `tests/ancestral` passed 171/171 tests. Rewritten `preserved_at`/`between_at`/`is_odd_at` were exhaustively cross-checked against the legacy implementation across 40 random panels and 61,218 ordered adjacency queries with 100% agreement.

Phase 0 attribution (19 genomes, 350,100 placed genes, 18 rounds):

| Hotspot | Measured (Round 1) | Action |
|---|---:|---|
| `Layout._preserved_cache` | 3,673,796 entries, 4-tuple keys, bool values, nearly unique keys | Deleted (write-only memo) |
| `_visible_cache` neighbor tuple sets | 2,859 entries × (filtered occs + ~2× tuple sets) | Store position tuples only + closed-form ordered `preserved_at` |
| `_contexts` / `_context_by_locus` | 340,816 frozensets/round | Deleted; stream `_majority`, compute `context()` on demand |
| `support_genomes` (non-audit rounds) | `+0.43 GiB` at `evaluate:done`, zero package consumers | Materialize only when `include_audit=True` |
| Survey cache | 340,981 entries/round; 88% hit rate in round 2 | **Kept** (double residency resolved in Phase 2) |
| `comp_cache` | Peak 16 entries | Unchanged (dropped from plan after measurement) |
| Per-round `Layout` handoff | Round-2 coexistence of old & new states created process peak | Drop old `_State` after `record()` before calling `ask()` |

Measured progression (same host, `K = 8`, `density = 0.5`; RSS is the primary axis since wall time varied with concurrent load):

| Phase | Commit | Wall Time | `/usr/bin/time -v` Peak RSS | Output Verification |
|---|---|---:|---:|---|
| Phase 0 (baseline + probes) | `277bdc1` + probes | 8:13.40 | 9.57 GiB (10,045,716 KiB) | 20/20 byte-identical |
| Phase 1 (drop unused/derived objects) | `6a4349e` | 6:06.51 | 5.47 GiB (5,742,000 KiB) | 20/20 byte-identical |
| Phase 2 (break old references / double residency) | `c10fc2f` | 5:55.52 | 4.95 GiB (5,194,216 KiB) | 20/20 byte-identical |
| Phase 3 (input-baseline slimming) | `230f1b1` | 6:16.54 | **3.89 GiB (4,081,360 KiB)** | 20/20 byte-identical |

Relative to the 9.63 GiB production baseline (§7.1), peak RSS dropped by **59.6%**, per-round RSS flattened from round 2 onward (ratchet eliminated), and backbone entry RSS fell from `2.79 -> 2.15 GiB`. Probes remain available via `PANCAKE_MEM_PROBE`, and probe dumps (`memprobe_p0/p1/p2/p3b.json`) are kept in local cache.

Phase 3 note: `run_multigenome` added opt-in `release_block_anchors` (default `False`). When enabled, rejected-block anchors are freed right after density filtering, all remaining anchors are freed right after atomization (their last consumer), and construction-only structures (`_block_sides`, `_block_contexts`, `AnchorEvidence.adjacency`) are freed once `ColumnModel` finishes building. The flag is excluded from `run_manifest` parameters (cannot alter output bytes), preserves 10 unit tests that reuse shared `RawBlock` objects, and is enabled in the benchmark scripts. These five commits merged linearly into `main` from `benchmark/backbone-memory`.

## 8. Reproduction Commands

By default, `evaluate_structure.py` writes `results/structure_evaluation.json` plus five companion TSVs (`_reference_chromosomes`, `_car_purity`, `_adjacencies`, `_key_events`, `_marker_survival`). For the current unified four-panel `v3` workflow, prefer `bash benchmarks/brassicaceae_jiang2025/run.sh [multigenome|evaluate|html|score|external|common|check|full]`. Historical per-stage reproduction commands are preserved below (with corrected CLI flags matching the current scripts):

```bash
BENCH=benchmarks/brassicaceae_jiang2025
CACHE=data/_cache/brassicaceae_jiang2025
REF=$CACHE/jiang2025_reference

.venv/bin/python $BENCH/scripts/prepare_panel.py
.venv/bin/python $BENCH/scripts/prepare_panel.py --dedup-isoforms
.venv/bin/python $BENCH/scripts/run_multigenome.py --scale 8 --min-block-density 0.5 \
  --beds-dir $CACHE/beds_dedup --coll-dir $CACHE/coll_dedup --tag multigenome_k8_dedup_d0p5
.venv/bin/python $BENCH/scripts/run_multigenome.py --scale 8 --min-block-density 0.5 --tag multigenome_k8
git clone --depth 1 https://github.com/SunPengChuan/Ancestral_Brassicaceae_Karyotype.git $REF

# Phase A raw d=0.5: establish stable-ID baseline
.venv/bin/python $BENCH/scripts/evaluate_structure.py \
  --run-dir $CACHE/multigenome_k8 --coll-dir $CACHE/coll --bed-dir $CACHE/beds \
  --reference-dir $REF --out $BENCH/results/structure_evaluation.json

# Phase B dedup d=0.5: two-stage alias mapping + common-denominator comparison vs Phase A
.venv/bin/python $BENCH/scripts/evaluate_structure.py \
  --run-dir $CACHE/multigenome_k8_dedup_d0p5 --coll-dir $CACHE/coll_dedup \
  --bed-dir $CACHE/beds_dedup --source-bed-dir $CACHE/beds --reference-dir $REF \
  --out $BENCH/results/structure_evaluation_dedup_d0p5.json \
  --compare-to $BENCH/results/structure_evaluation.json

# no-span and span+recovery arms; baseline remains the span reference
.venv/bin/python $BENCH/scripts/evaluate_structure.py \
  --run-dir $CACHE/multigenome_k8_dedup_d0p5 --bed-dir $CACHE/beds_dedup \
  --source-bed-dir $CACHE/beds --reference-dir $REF --no-spanning \
  --out $BENCH/results/structure_evaluation_dedup_d0p5_nospan.json \
  --compare-to $BENCH/results/structure_evaluation_dedup_d0p5.json
.venv/bin/python $BENCH/scripts/evaluate_structure.py \
  --run-dir $CACHE/multigenome_k8_dedup_d0p5 --coll-dir $CACHE/coll_dedup \
  --bed-dir $CACHE/beds_dedup --source-bed-dir $CACHE/beds --reference-dir $REF \
  --outgroup-recovery --out $BENCH/results/structure_evaluation_dedup_d0p5_recovery.json \
  --compare-to $BENCH/results/structure_evaluation_dedup_d0p5.json

# 2026-12-10 full upstream condensation baseline (Stage 2 orthology_quota + L2-1/2/3a/3b/4 + Layer 3)
.venv/bin/python $BENCH/scripts/run_multigenome.py --scale 8 \
  --block-filter orthology_quota --isolate-basal-outgroups \
  --beds-dir $CACHE/beds_dedup --coll-dir $CACHE/coll_dedup \
  --tag multigenome_k8_dedup_orthquota_v2_l24
.venv/bin/python $BENCH/scripts/evaluate_structure.py \
  --run-dir $CACHE/multigenome_k8_dedup_orthquota_v2_l24 --coll-dir $CACHE/coll_dedup \
  --bed-dir $CACHE/beds_dedup --source-bed-dir $CACHE/beds --reference-dir $REF \
  --out $BENCH/results/structure_evaluation_dedup_orthquota_v2_l24.json \
  --compare-to $BENCH/results/structure_evaluation_dedup_orthquota_v2_l23b.json

# 2026-12-10 second expansion baseline (Plan A: 26 genomes, 351 .coll pairs)
.venv/bin/python $BENCH/scripts/prepare_panel_expanded26.py --stage all
.venv/bin/python $BENCH/scripts/run_multigenome.py --scale 8 \
  --block-filter orthology_quota --isolate-basal-outgroups \
  --beds-dir $CACHE/expanded26/beds_dedup --coll-dir $CACHE/expanded26/coll_dedup \
  --tree $BENCH/inputs/tree_expanded26.nwk --ploidy $BENCH/inputs/ploidy_expanded26.tsv \
  --tag multigenome_k8_expanded26_orthquota_v2_l24
.venv/bin/python $BENCH/scripts/evaluate_structure.py \
  --run-dir $CACHE/multigenome_k8_expanded26_orthquota_v2_l24 \
  --coll-dir $CACHE/expanded26/coll_dedup \
  --bed-dir $CACHE/expanded26/beds_dedup --source-bed-dir $CACHE/expanded26/beds_raw \
  --reference-dir $REF \
  --tree $BENCH/inputs/tree_expanded26.nwk --ploidy $BENCH/inputs/ploidy_expanded26.tsv \
  --out $BENCH/results/structure_evaluation_expanded26_orthquota_v2_l24.json \
  --compare-to $BENCH/results/structure_evaluation_dedup_orthquota_v2_l24.json

# 2026-12-10 unlabeled independent nuclear species-tree blind evaluation
.venv/bin/python $BENCH/scripts/evaluate_structure.py \
  --run-dir $CACHE/multigenome_k8_expanded26_orthquota_v2_l24 \
  --coll-dir $CACHE/expanded26/coll_dedup \
  --bed-dir $CACHE/expanded26/beds_dedup --source-bed-dir $CACHE/expanded26/beds_raw \
  --reference-dir $REF \
  --tree $BENCH/inputs/tree_expanded26_nuclear.nwk --ploidy $BENCH/inputs/ploidy_expanded26_nuclear.tsv \
  --out $BENCH/results/structure_evaluation_expanded26_nuclear_anonymous.json \
  --compare-to $BENCH/results/structure_evaluation_expanded26_orthquota_v2_l24_p13.json

.venv/bin/python -m pytest tests -q

# 2026-12-11 Plan C (34 genomes: high-ploidy + scaffold admixture, unified d=0.5)
.venv/bin/python $BENCH/scripts/prepare_panel_expanded34.py --stage all
.venv/bin/python $BENCH/scripts/run_multigenome.py \
  --beds-dir $CACHE/expanded34/beds_dedup \
  --coll-dir $CACHE/expanded34/coll_dedup \
  --tree $BENCH/inputs/tree_expanded34_nuclear.nwk \
  --ploidy $BENCH/inputs/ploidy_expanded34_nuclear.tsv \
  --tag multigenome_k8_expanded34_orthquota_v2_l24 \
  --scale 8 --min-block-density 0.5 --block-filter orthology_quota
.venv/bin/python $BENCH/scripts/evaluate_structure.py \
  --run-dir $CACHE/multigenome_k8_expanded34_orthquota_v2_l24 \
  --coll-dir $CACHE/expanded34/coll_dedup \
  --bed-dir $CACHE/expanded34/beds_dedup --source-bed-dir $CACHE/expanded34/beds_raw \
  --reference-dir $REF \
  --tree $BENCH/inputs/tree_expanded34_nuclear.nwk --ploidy $BENCH/inputs/ploidy_expanded34_nuclear.tsv \
  --out $BENCH/results/structure_evaluation_expanded34_nuclear.json \
  --compare-to $BENCH/results/structure_evaluation_expanded29_nuclear.json

# 2026-12-10/11 Plan B (29 genomes: polyploid expansion) + evaluation + HTML triplet
.venv/bin/python $BENCH/scripts/prepare_panel_expanded29.py --stage all
.venv/bin/python $BENCH/scripts/run_multigenome.py \
  --beds-dir $CACHE/expanded29/beds_dedup \
  --coll-dir $CACHE/expanded29/coll_dedup \
  --tree $BENCH/inputs/tree_expanded29_nuclear.nwk \
  --ploidy $BENCH/inputs/ploidy_expanded29_nuclear.tsv \
  --tag multigenome_k8_expanded29_orthquota_v2_l24 \
  --scale 8 --min-block-density 0.5 --block-filter orthology_quota
.venv/bin/python $BENCH/scripts/evaluate_structure.py \
  --run-dir $CACHE/multigenome_k8_expanded29_orthquota_v2_l24 \
  --coll-dir $CACHE/expanded29/coll_dedup \
  --bed-dir $CACHE/expanded29/beds_dedup --source-bed-dir $CACHE/expanded29/beds_raw \
  --reference-dir $REF \
  --tree $BENCH/inputs/tree_expanded29_nuclear.nwk --ploidy $BENCH/inputs/ploidy_expanded29_nuclear.tsv \
  --out $BENCH/results/structure_evaluation_expanded29_nuclear.json \
  --compare-to $BENCH/results/structure_evaluation_expanded26_nuclear_v2.json
.venv/bin/python -m pancake.cli report atlas \
  --run-dir $CACHE/multigenome_k8_expanded29_orthquota_v2_l24 \
  --out $BENCH/html/brassicaceae_jiang2025_expanded29_qc.html
.venv/bin/python -m pancake.cli report evolution \
  --run-dir $CACHE/multigenome_k8_expanded29_orthquota_v2_l24 \
  --tree $BENCH/inputs/tree_expanded29_nuclear.nwk \
  --ploidy $BENCH/inputs/ploidy_expanded29_nuclear.tsv \
  --skeleton contiguous --spanning-coll-dir $CACHE/expanded29/coll_dedup \
  --root-node N07 --ancestral-out $CACHE/ancestral_expanded29_nuclear \
  --out $BENCH/html/brassicaceae_jiang2025_expanded29_nuclear_evolution.html
.venv/bin/python -m pancake.cli report filmstrip \
  --report $BENCH/html/brassicaceae_jiang2025_expanded29_nuclear_evolution.html \
  --out $BENCH/html/brassicaceae_jiang2025_expanded29_nuclear_filmstrip.html

# 26-species unlabeled nuclear-tree HTML triplet (2026-12-10)
.venv/bin/python -m pancake.cli report atlas \
  --run-dir $CACHE/multigenome_k8_expanded26_orthquota_v2_l24 \
  --out $BENCH/html/brassicaceae_jiang2025_expanded26_qc.html
.venv/bin/python -m pancake.cli report evolution \
  --run-dir $CACHE/multigenome_k8_expanded26_orthquota_v2_l24 \
  --tree $BENCH/inputs/tree_expanded26_nuclear.nwk \
  --ploidy $BENCH/inputs/ploidy_expanded26_nuclear.tsv \
  --skeleton contiguous --spanning-coll-dir $CACHE/expanded26/coll_dedup \
  --root-node N07 --ancestral-out $CACHE/ancestral_expanded26_nuclear \
  --out $BENCH/html/brassicaceae_jiang2025_expanded26_nuclear_evolution.html
.venv/bin/python -m pancake.cli report filmstrip \
  --report $BENCH/html/brassicaceae_jiang2025_expanded26_nuclear_evolution.html \
  --out $BENCH/html/brassicaceae_jiang2025_expanded26_nuclear_filmstrip.html

# Historical 19-species dedup d=0.5 baseline HTML triplet
.venv/bin/python -m pancake.cli report atlas --run-dir $CACHE/multigenome_k8_dedup_d0p5 \
  --out $BENCH/html/brassicaceae_jiang2025_qc.html
.venv/bin/python -m pancake.cli report evolution --run-dir $CACHE/multigenome_k8_dedup_d0p5 \
  --tree $BENCH/inputs/tree_expanded19.nwk --ploidy $BENCH/inputs/ploidy_expanded19.tsv \
  --skeleton contiguous --spanning-coll-dir $CACHE/coll_dedup --root-node ACBK \
  --ancestral-out $CACHE/ancestral_dedup_d0p5 \
  --out $BENCH/html/brassicaceae_jiang2025_evolution.html
.venv/bin/python -m pancake.cli report filmstrip \
  --report $BENCH/html/brassicaceae_jiang2025_evolution.html \
  --out $BENCH/html/brassicaceae_jiang2025_filmstrip.html
```

## 9. Unified Engine Refresh, Regression Fixes, and Four-Panel `v3` Re-Evaluation (2026-12-14, Refreshed 2026-12-16)

> This section documents **5 regressions** identified and fixed during the end-to-end `multigenome + evaluate + html + check` refresh across all four Brassicaceae panels (`19 / 26 / 29 / 34-sp`), together with the resulting `v3` baseline verified against all tracked `results/structure_evaluation_*_v3.json` artifacts.

### 9.1 Five Regressions Identified and Fixed

1. **Upstream `isolated_outgroups` not propagated through Stage 3 `ColumnModel` and Stage 4 `backbone._refine` (`pancake/multigenome/profile.py`, `pipeline.py`, `backbone.py`)**:
   - `isolate_basal_outgroups = True` previously guarded only breakpoint refutation and end filtering, leaving pre-`At-α` outgroup *Gynandropsis gynandra* free to bridge disjoint post-`At-α` ingroup columns in `ColumnModel` (`27,912` cross-paralog bridges on 26-sp) and to merge disjoint post-WGD ingroup components in `_refine`'s `by_comp` / `consensus_orders`.
   - When a single pre-WGD *Gynandropsis* chromosome carried both post-WGD paralogous copies, `_refine` assembled them into a chimeric pseudo-2-copy atom (e.g., 26-sp `S928b8c711d59ef74` / `B52`) retained during leaf projection only in fused *Megadenia pygmaea*, creating a chimeric `Chr3 + Chr6` CAR on 26-sp (purity dropped to `0.5131`).
   - **Fix**: `ColumnModel` merges ingroup blocks before outgroup blocks and forbids outgroup anchors from merging two independent columns that already contain ingroup members (audited as `outgroup_ingroup_bridge`); `backbone._refine` builds graphs and consensus orders from ingroup strands first, then projects isolated outgroups onto matching ingroup components via **non-overlapping component slices** (retaining the dominant slice and demoting weak links across interleaved spans), preventing cross-paralog merges while preserving the `plain`-channel disjoint-partition invariant.
2. **Missing directional asymmetry in polyploid loss filtering (`block_filter.py`)**:
   - `polyploid_sparse_density_scale = 0.50` and doubly sparse `relax_ok` previously relaxed both sides symmetrically, leaking reverse ancient paralogous blocks (low density on the polyploid side, high density on the diploid side) in *Gynandropsis* and *Heliophila*.
   - **Fix**: For `q1 != q2`, enforced directional fractionation bias (`d_poly >= 0.40` on the polyploid side, allowing `d_dip >= 0.25` only on the diploid side) and removed the doubly sparse polyploid exemption.
3. **`contiguous.py` `satellite_interleaving_filter` suppressing conserved nested blocks and creating 1-block orphan CARs**:
   - `_split_noncontiguous_sig_groups` unconditionally skipped signature groups interrupted by minority blocks, blocking genuine conserved `A_L - S - A_R` splits and inflating CLSB block counts (`66 -> 98`, `65 -> 105`, `41 -> 122`); Pass-2 `nested_satellite` then stripped conserved nested blocks from all leaves' `trunk_order` while leaving them in `leaf_fams`, producing degree-0 spurious 1-block orphan CARs.
   - **Fix**: Treat an interruption as satellite noise only when the flanking atoms are truly adjacent in `>= 25%` of shared references (`n_contig >= 1 and n_contig * 4 >= n_sh`); protect conserved blocks nested in `>= 2` leaves and `>= 50%` of present species during Pass-2.
4. **`contiguous.py` `_detect_scaffold_genomes` missing 2 tree-nested fragmented assemblies on 34-sp**:
   - *Aethionema* (`L95 = 11`) filled the 1.8× gap of Rule 2a, and *A. thaliana* (`L95 = 5` vs `n = 8`) suppressed Rule 2b, causing *Conringia planisiliqua* (`L95 = 14`, `n = 17` sequences in `atoms.tsv`) and *Myagrum perfoliatum* (`L95 = 19`, `n = 25` sequences in `atoms.tsv`) to be missed.
   - **Fix**: Added tree-aware Rule 2d (`tree_nested_minority_scaffold`), combining lower-segment IQR (`lo_q3 / lo_q1 <= 1.35`), nesting inside the lower-segment MRCA, and composite `L95 / n_seqs / mean_cols` thresholds—detecting `2/2` fragmented assemblies on blind 34-sp with 0 false positives on *Aethionema* and across all other 8 benchmarks.
5. **Co-chromosomal contiguous-run spanning annotation for diploid leaves (`contiguous.py` + `nodes.py`)**:
   - On *Draba nivalis* `lg8`, a private insertion split `B02` into two segments so trunk folding hid `B11~B02`; passing `corroborated_leaf_joins` exclusively for co-chromosomal contiguous physical runs to `reconstruct_directed_nodes` marks them `unknown` in Sankoff (without mutating leaf graphs or breaking leaf-extremity guards), eliminating false-negative splits.

### 9.2 Four-Panel `v3` End-to-End Results

All four panels were re-run end-to-end from `.coll` -> `multigenome` -> `evaluate_structure.py` -> native HTML triplets using default `KaryotypeConfig()` and unified `orthology_quota` (`K = 8`, `d = 0.5`, `isolate_basal_outgroups = True`), with all graph invariants `status = ok`. Values below reflect the current tracked `results/structure_evaluation_*_v3.json` artifacts (refreshed 2026-12-16; initial 2026-12-14 snapshot had `ACBK = 9` on 26-sp/34-sp and `AKII = 8/9` before the 2026-12-16 refresh converged them to `8` and `7/8`):

| Panel | Blocks | `ACBK` (8) | `AKI` (8) | `tAKI` (8) | `AKII` (7) | `preAKII` (7) | Key Highlights |
|---|---:|---|---|---|---|---|---|
| `19-sp` (`v3`) | **38** (old `v2`: 195) | `10` / wpur `0.9950` / cov `65.72%` / unsig `3/4` (sig `1/4`) | `9` / cov `70.37%` | **`8`** / wpur `0.8936` / cov `80.34%` | `10` / wpur `0.9741` / cov `66.48%` | `10` / wpur `0.9990` / cov `67.82%` | Outperforms legacy `v2` across CARs, coverage, and adjacencies |
| `26-sp` (`v3`) | **74** | **`8`** / wpur **`0.9988`** / cov `63.77%` / conf `0` | **`8`** / wpur **`0.9885`** / conf `0` | **`8`** / wpur **`0.8889`** / conf `0` | **`7`** / wpur **`1.0000`** / sig `6/10` / conf `0` | **`8`** / wpur **`1.0000`** / sig `5/8` / conf `0` | Zero conflicts across all 5 ancestors; exact `8 / 8 / 8 / 7 / 8` CARs |
| `29-sp` (`v3`) | **74** | `9` / wpur **`0.9985`** / cov **`61.17%`** / sig `1/1` | `9` / wpur `0.9877` | `10` / wpur **`0.8916`** / cov **`70.94%`** | **`7`** / wpur **`0.9984`** / sig `5/6` / conf `0` | `10` / wpur **`0.9984`** / sig `4/4` | `ACBK` cov +2.53 pp, `tAKI` cov +8.55 pp vs v2; exact `AKII = 7/7` |
| `34-sp` (`v3`) | **68** (pre-fix: 122) | **`8`** / wpur **`0.9974`** / conf `0` | **`8`** / wpur **`0.9894`** / conf `1` | **`8`** / wpur **`0.9091`** / conf `0` | `8` / wpur `0.9608` / sig `3/4` / conf `0` | **`8`** / wpur **`1.0000`** / sig `3/4` / conf `0` | Blocks converged `122 -> 68`; **100% blind** detects `2/2` scaffolds + all `24` diploid refs (`0 FP`) |

### 9.3 One-Command Reproduction and Verification

Standardized orchestration lives in [`run.sh`](run.sh) and [`README.md`](README.md), supporting `multigenome | evaluate | html | score | external | common | check | full`:

```bash
bash benchmarks/brassicaceae_jiang2025/run.sh check
# brassicaceae_jiang2025: OK (19-sp: ACBK=10(0.995) AKI=9 AKII=10 | 26-sp: ACBK=8(0.999) AKI=8 AKII=7 | 29-sp: ACBK=9(0.999) AKI=9 AKII=7 | 34-sp: ACBK=8(0.997) AKI=8 AKII=8 | blind34: 2/2 scaf, 24 diploid refs)
```

## 10. Sequence-Feature Evidence (Telomere / ITS / Centromeric Satellite) End-to-End Cross-Validation (2026-12-16)

In the cached evidence directory `data/_cache/brassicaceae_jiang2025/evidence/`, `pancake evidence` scans (plant telomere motif `TTTAGGG`) were aggregated for **17** Brassicaceae genomes—11 previously scanned de novo assemblies plus 6 newly scanned chromosome-level / T2T `.genome.fa.gz` assemblies (*Aethionema arabicum* 11 chr: 16 telomeres / 3,274 ITS / 34 centromeres; *Armoracia rusticana* T2T 16 chr: 25 telomeres / 1,977 ITS / 576 centromeres; *Cardamine hirsuta* 8 chr: 9 telomeres / 1,580 ITS / 57 centromeres; *Erysimum cheiranthoides* 8 chr: 2 telomeres / 1,090 ITS / 104 centromeres; *Eutrema salsugineum* 7 chr: 2 telomeres / 1,444 ITS / 112 centromeres; *Lepidium didymum* 16 chr: 31 telomeres / 940 ITS / 273 centromeres). Attaching `--evidence-dir` inside `run.sh html` regenerated `karyotype_evolution.json`, `sequence_evidence_audit.tsv`, and native `evolution` / `filmstrip` HTML reports for all four panels (`19 / 26 / 29 / 34-sp`). Unscanned or chromosome-name-incompatible genomes strictly remain `unknown` (Hard Rule #4), and all four-panel topologies and `run.sh check` gates remain 100% unchanged:

- **Full 34-species panel (`N07` root, `ACBK = 8 / AKI = 8 / AKII = 8`)**: `16 / 34` species have compatible sequence evidence (`15` with centromere signal, `18` remaining `unknown`), yielding `17` cross-clade conserved centromeric macro-blocks and `16` conserved directed telomeric extremities:
  - **Coupled NCF**: **`7 / 11` (`63.6%`) supported by inserted donor centromeres** (`ncf_donor_centromere_supported = 7`), with `2` additionally hitting boundary ITS scars (including basal `Brassicaceae -> Aethionema_arabicum` `ncf_cen_and_its_supported`);
  - **Coupled EEJ**: **`15 / 121` hit boundary-corridor ITS scars (including `9` inverted head-to-head `H2H-ITS` fusion scars)**, and **`13` are supported by consumed telomeres in unfused relatives** (e.g., `+B27:t~B31:h` on *Arabidopsis*-clade branch `N30 -> N33`, corroborated simultaneously by telomeres in 5 unfused relatives);
  - **Fissions and reciprocal translocations (RCTs)**: **`34 / 164` coupled fissions supported by centromeric fission**, `1` supported by de novo telomere healing, and **`2 / 4` (`50%`) 2-break RCTs supported by centromeric corridors** (`N28 -> Camelina_hispida`).
- **Classic 19-species panel (`ACBK` root)**: `11 / 19` species compatible (`8` `unknown`), `2 / 4` NCFs supported by donor centromeres and boundary ITS scars, `7` coupled EEJs hitting `H2H-ITS` fusion scars, `9` supported by consumed telomeres, and `21 / 63` fissions plus `1 / 3` RCTs supported by centromeres.
