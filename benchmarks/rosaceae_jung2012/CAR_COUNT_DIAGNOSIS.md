# Diagnosis: Why the Paper's 49-CAR Count Was Not Reproduced Directly

Status: **Read-only investigation + worktree parameter experiments** (baseline tables measured on commit `7f786b4`; quick re-check after merging Phase 1–3 contiguity fixes in `ad70596`: `k8_d0_m120` gave 36 MSUs / root 13 [9 major + 4 fragments], `k4_d0_m210` gave 30 MSUs / root 10 [9 major + 1 fragment], and `k4_d0_m70` gave 55 MSUs / root 14 [9 major + 5 fragments]—all three parameter sets recovered 9 major chromosomes while the core "label count vs contiguous CAR abstraction layer" diagnosis remained unchanged). The experiments were originally conducted in `.worktrees/car-diagnosis` (branch `car-diagnosis`), reading cached data from `data/_cache/rosaceae_jung2012`.

> **Current status note (2026-12-14, updated for current layout)**: This document is preserved as a historical diagnostic record; the `49`, `n = 9`, and legacy S1 figures below are **not** the current acceptance baseline. The current benchmark harness uses native `pancake report`, primary scoring uses the pipeline-agnostic 5D rubric (`inputs/scoring_rubric.json`) and common `RI_100` framework (see [`README.md`](README.md), [`REPORT.md`](REPORT.md), and the frozen unified baseline in [`../results/cross_benchmark_report.json`](../results/cross_benchmark_report.json)), and legacy regression checks use structural ARI, purity, and completeness relative to `a2a041b` rather than an isolated `49` or `n = 9` count. Note also that the legacy MSU implementation cited below was later refactored out of `pancake/ancestral/multigenome_bridge.py` into `pancake/ancestral/legacy/msu_blocks.py` and `pancake/ancestral/legacy/msu_bridge.py`; both the historical `7f786b4` line numbers and the current file locations are noted below.

## Executive Summary

1. **49 is not unreachable**. On the `scale = 4` run `multigenome_k4_d0` (at commit `7f786b4`):
   - At `min_msu_columns = 70`, `msu_map.tsv` contains exactly **49 MSUs**;
   - Lowering the per-locus filter from `45 / 0.25` to `20 / 0.10` makes all 49 visible on extant chromosomes and placed at the root node.
2. **49 and `n = 9` cannot be obtained simultaneously**:
   - 49 visible (`m70` + per-locus `20 / 0.10`): root **`n = 19`**, S1 same-ancestral **`59.9%`**;
   - `n = 9` (`m210`): **27** visible/placed CARs, S1 same-ancestral **`80.3%`**.
   - These are opposite Pareto endpoints on the same abstraction layer, not a threshold-tuning failure.
3. **"49 in catalog" does not mean "49 visible"**: Under `m70` with default per-locus filtering, 9 of the 49 catalog MSUs are catalog-only (absent from all leaf chromosomes) and 11 are unplaced at the root, leaving only 38 placed at the root. Treating the row count of `msu_map.tsv` as a CAR count overestimates realized CARs.
4. **The root cause is the abstraction layer, not a single threshold**: A PANCAKE MSU is a chromosome-signature family `(Fve_chr, Ppe_chr, Vvi_chr)` rather than a contiguous ancestral region, and `msu_order` collapses multiple discontinuous runs of the same MSU into a single occurrence. In Jung et al. (2012), the 49 CARs are MGRA contiguous-region labels; the two quantities are not the same object.
5. **The legacy Table 4 mapping was also off by one abstraction layer**: Deduplicated `msu_order` break counts were `20 / 19 / 31` versus the paper's `127 / 91 / 158`, whereas contiguous present-run breaks on extant leaf `blocks` were **`81 / 50 / 67`** (at `n = 9`), matching the paper's abstraction level. Comparing `20 / 19 / 31` directly underestimated breaks by 4–5x.

## Threshold Curve (`scale = 4`, `density = 0`, commit `7f786b4`)

Reproducing `sig_fams` grouping from `atoms.tsv` (`ref_genomes = Fve, Ppe, Vvi`; *Malus* excluded due to WGD; threshold counts verified in `results/diagnosis/k4_d0_m210.json`, with `m70` and root/S1 columns measured in the `7f786b4` worktree runs):

| `min_msu_columns` | Full Signatures (= Catalog) | Root Placed | Root `n` | S1 Same-Ancestral |
|---:|---:|---:|---:|---:|
| 30 | 74 | 38 | 13 | 77.1% |
| 60 | 53 | — | — | — |
| 70 | 49 | 38 | 13 | 77.0% |
| 70 + per-locus 20/0.10 | 49 | 49 | 19 | 59.9% |
| 90 | 45 | — | — | — |
| 120 | 38 | 37 | 13 | 77.7% |
| 210 | 27 | 27 | 9 | 80.3% |

Row counts in `msu_map.tsv` matched full signature counts exactly (e.g., `m70` = 49 rows, `m120` = 38 rows, `m210` = 27 rows), confirming the reproduction. `Root Placed` is the number of distinct MSUs actually present on Rosaceae root chromosomes; the difference from `Catalog` consists of catalog-only and unplaced MSUs.

## Three-Tier Count Breakdown (commit `7f786b4` worktree runs)

| Run | Catalog | Root `n` | Root Placed | Leaf Visible | Catalog-Only | Unplaced | S1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `m30` | 74 | 13 | 38 | 39 | 35 | 36 | 77.1% |
| `m70` | 49 | 13 | 38 | 40 | 9 | 11 | 77.0% |
| `m70 + 20/0.10` | 49 | 19 | 49 | 49 | 0 | 0 | 59.9% |
| `m120` | 38 | 13 | 37 | 37 | 1 | 1 | 77.7% |
| `m210` | 27 | 9 | 27 | 27 | 0 | 0 | 80.3% |

- **Catalog-only**: Passes the global `min_msu_columns` threshold but never appears on any leaf chromosome. At `m70`, 9 MSUs (with `ref_columns` 72–122) are filtered out at the per-locus step.
- **Unplaced**: Catalog MSUs absent from every root chromosome (comprising both catalog-only MSUs and leaf-visible MSUs not placed at the root); `m70` has 11 total unplaced (9 catalog-only + 2 leaf-only).
- At `m30`, 35 of the 74 catalog entries are catalog-only and 36 are unplaced, showing that lowering the global threshold mainly creates "catalog ghosts" rather than visible CARs.
- At `m120` and `m210`, catalog and placed counts nearly coincide (`37/38` and `27/27`) because the global threshold already eliminates MSUs that cannot survive per-locus filtering.

## Why an MSU Is Not a Contiguous CAR

Core MSU condensation logic (historically in `pancake/ancestral/multigenome_bridge.py:1776-1794` at commit `7f786b4`; now refactored into `pancake/ancestral/legacy/msu_blocks.py:806-814`):

```python
# Historical location at 7f786b4: pancake/ancestral/multigenome_bridge.py:1776-1794
# Current refactored location:    pancake/ancestral/legacy/msu_blocks.py:806-814
for aid, gmap in by_fam.items():
    present_ref = [g for g in ref_genomes if g in gmap]
    if len(present_ref) < min(2, len(ref_genomes)):
        continue
    sig = tuple(
        gmap[g].most_common(1)[0][0] if g in gmap else None for g in ref_genomes
    )
    sig_fams[sig].append(aid)

full_sigs = {}
for sig, aids in sig_fams.items():
    if None in sig:
        continue
    weight = ...
    if weight >= min_msu_columns:
        full_sigs[sig] = list(aids)
```

All atoms sharing the same `(Fve_chr, Ppe_chr, Vvi_chr)` signature are merged into a single MSU. One MSU can appear as multiple discontinuous runs along the same leaf chromosome; in the `7f786b4` worktree `m210` run, `spatial_contiguity` reported **135 MSU-locus instances, of which 133 were multi-run (max 40 runs)**. Consequently:

- The row count of `msu_map.tsv` is a **label count**, not a **contiguous-region count**;
- `chromosome.msu_order` is a deduplicated label sequence that discards repeated runs;
- Contiguous runs in leaf `blocks` correspond to the painted-segment level: at `m210`, present-only runs numbered `Fve / Ppe / Mdo = 88 / 58 / 84`, and total runs including `unknown` numbered `183 / 182 / 205` (the latter verified in `results/diagnosis/k4_d0_m210.json`).

In Jung et al. (2012), the 49 CARs are MGRA contiguous-region labels, and the painted bars in Figure 3 are runs of those labels along chromosomes. Because PANCAKE's MSU labels and leaf runs occupy two distinct layers, `msu_order` counts cannot be equated directly to 49.

## Five Code-Level Levers

(Line numbers show both the historical `7f786b4` locations in `multigenome_bridge.py` and the refactored locations in the current codebase.)

1. **Per-locus filtering (`_locus_valid_sets`: historically `multigenome_bridge.py:1016-1069`; now `pancake/ancestral/legacy/msu_blocks.py:173-204`)**
   - `min_locus_msu_fraction = 0.25` (historically lines 1054–1060; now `msu_blocks.py:196`) first removes paralog shadows;
   - `min_locus_msu_columns = 45` (historically line 1065; now `msu_blocks.py:202`) then removes small MSUs;
   - This is the gate between catalog sizes of 38–74 and visible counts of 38–49. Relaxing it to `20 / 0.10` exposes all 49 MSUs, but fragments the root from `n = 13` to `n = 19` and drops legacy S1 concordance from `77.0%` to `59.9%`.
2. **Partial seeds disabled with 3 reference genomes (historically `multigenome_bridge.py:1818`; now `pancake/ancestral/legacy/msu_blocks.py:830`)**
   - Condition: `allow_partial_seeds and len(ref_genomes) >= 4`;
   - After excluding polyploid *Malus*, `ref_genomes = [Fve, Ppe, Vvi]` has length 3, so no new partial seed is ever minted;
   - At `m = 0`, 38 of the 56 partial signatures lack a unique full-signature match and are dropped (`175` atoms; verified in `results/diagnosis/k4_d0_m210.json`).
3. ***Vitis* retained as a signature reference (historically `multigenome_bridge.py:1504, 1712-1742`; now `pancake/ancestral/legacy/msu_bridge.py:87` and `msu_blocks.py:773`)**
   - `Vvi` column support is `9,778` versus an ingroup median of `11,613` (`84.2%`), exceeding the default `outgroup_ref_min_fraction = 0.5`, so `Vvi` is retained (`results/diagnosis/k4_d0_m210.json`);
   - Every full signature therefore requires `Vvi` presence; 19 of the 56 partial signatures at `m = 0` are missing `Vvi`. By contrast, the paper's CARs were built from *Prunus* + *Fragaria* without requiring *Vitis* presence—a definition mismatch under a deeply diverged outgroup.
4. **Ghost consolidation disabled with 3 reference genomes (historically `multigenome_bridge.py:1101`; now `_consolidate_ghost_signatures` in `pancake/ancestral/legacy/msu_blocks.py:284-291`)**
   - Guard: `if max_flip <= 0 or len(ref_genomes) < 4 or len(full_sigs) < 2: return`;
   - With 3 reference genomes, paralog-flip ghost signatures are not consolidated; some `m70` catalog-only entries likely represent unmerged ghosts. While not the primary driver, this inflates catalog size.
5. **Sankoff jointly performs CAR inference and chromosome assembly (historically `multigenome_bridge.py:2135`, `nodes.py:569`; now `pancake/ancestral/nodes.py:525`)**
   - Finer CARs yield sparser adjacency characters and greater root fragmentation; coarser CARs converge more easily toward `n = 9`;
   - Jung et al. (2012) split reconstruction into two steps—MGRA inference of 49 CARs followed by manual assembly of the top 24 CARs into 9 chromosomes—whereas PANCAKE's `reconstruct_nodes` assembles root chromosomes directly from MSU adjacencies in a single pass, placing `49` and `9` in direct tension.

## Mapping to the Paper's 49 CARs and Top-24 Subset

Jung et al. (2012) did not publish a per-gene membership table for the 49 CARs—only color-coded ideograms in Figures 3, S2, and S3—so per-CAR alignment is impossible. The feasible comparison is a three-tier aggregate mapping (values from the `7f786b4` worktree runs):

| Paper Reference | Corresponding PANCAKE Layer | Diagnostic Value (`7f786b4`) |
|---|---|---|
| 49 total CARs | MSU catalog (`msu_map.tsv`) | `m70 = 49` (including 9 catalog-only) |
| Top 24 CARs (assembled into 9 chromosomes) | Root-placed CARs at `n = 9` | `m210 = 27` |
| Figure 3 painted segments | Contiguous present runs in leaf `blocks` | `m210 = 88 / 58 / 84` |
| Table 4 breaks | Block-level breaks of leaf present runs | `m210 = 81 / 50 / 67` |

This explains how "49 not reproduced" and "`n = 9` reproduced" were simultaneously true: 49 belongs to the total-label layer, whereas `n = 9` belongs to the core-placement layer; the paper itself assembled 9 chromosomes from the top 24 CARs rather than all 49.

## What Would Be Required to Recover Both 49 and 9 Simultaneously

No single threshold adjustment can satisfy both; it requires separating abstraction layers or decoupling reconstruction into two stages (which subsequently motivated PANCAKE's contiguous macro-block skeleton route in `pancake/ancestral/contiguous.py`):

1. **Decouple CAR inference from chromosome assembly**: Infer fine-grained CAR labels on `Fve + Ppe` (with `Vvi` as outgroup, without requiring `Vvi` presence), then assemble major ancestral chromosomes from the well-supported core rather than forcing Sankoff to pack all 49 labels into 9 root chromosomes in one step.
2. **Preserve contiguous run identity**: Group by `(chromosome tuple + contiguous run / adjacency context)` rather than collapsing dozens of discontinuous runs into a single chromosome-tuple MSU label.
3. **Handle deeply diverged outgroups explicitly in reference selection**: Exclude `Vvi` from required signature references (or apply an explicit outgroup policy) and allow partial seeds when only 3 reference genomes remain so CARs lacking `Vvi` are not dropped.
4. **Calibrate per-locus filtering against independent ground truth**: Relaxing per-locus filtering to `20 / 0.10` exposes 49 MSUs but drops S1 concordance to `59.9%`, indicating over-splitting/noise; independent truth is required to decide which fragments to retain.
5. **Report block-level breaks for Table 4** rather than deduplicated `msu_order` breaks (implemented in current `scripts/reconstruct.py` and `REPORT.md`).

## Historical Reproduction Notes

The original worktree setup was:

```bash
git worktree add -b car-diagnosis .worktrees/car-diagnosis main
```

The exploratory diagnostic script `scripts/diagnose_car_count.py` was created only inside the temporary `.worktrees/car-diagnosis` branch and is **not** tracked on `main` (its serialized output for the `7f786b4` `k4_d0_m210` run is preserved in `results/diagnosis/k4_d0_m210.json`). Its historical invocation was:

```bash
.venv/bin/python \
  benchmarks/rosaceae_jung2012/scripts/diagnose_car_count.py \
  --run-dir data/_cache/rosaceae_jung2012/multigenome_k4_d0 \
  --msu-map benchmarks/rosaceae_jung2012/results/k4_d0_m210/ancestral/msu_map.tsv \
  --karyotype benchmarks/rosaceae_jung2012/results/k4_d0_m210/ancestral/karyotype_evolution.json \
  --summary benchmarks/rosaceae_jung2012/results/k4_d0_m210/summary.json \
  --label k4_d0_m210
```

The corresponding `m70` diagnostic reconstructions are now integrated directly into `bash run.sh reconstruct` (invoking `scripts/reconstruct.py` from `benchmarks/rosaceae_jung2012/`):

```bash
python scripts/reconstruct.py --run-dir ../../../data/_cache/rosaceae_jung2012/multigenome_k4_d0 \
  --tag k4_d0_m70 --min-msu-columns 70
python scripts/reconstruct.py --run-dir ../../../data/_cache/rosaceae_jung2012/multigenome_k4_d0 \
  --tag k4_d0_m70_l20 --min-msu-columns 70 \
  --min-locus-msu-columns 20 --min-locus-msu-fraction 0.10
```

## Historical Isolation Note (`car-diagnosis` Worktree)

- During the original diagnostic experiment, tracked code on `main` was left unmodified without committing experimental changes;
- The exploratory branch `car-diagnosis` lived in `.worktrees/car-diagnosis`;
- The diagnostic run read cached multigenome intermediates from `data/_cache/rosaceae_jung2012` and wrote only to `benchmarks/rosaceae_jung2012/results/diagnosis/`.
