# AGENTS.md

## What this is

**PANCAKE** (PAN-Chromosome Ancestor Karyotype Engine, v1.0.0) — ancestral chromosome karyotype reconstruction pipeline from genome assemblies via the single `pairs → diamond → coll → multigenome (backbone) → evidence → kar-bridge (contiguous) → report / viz / provenance` mainline (`msu` and `hierarchical` skeletons remain legacy routes), validated by a closed-loop simulator with strict truth-channel isolation.
BSD-2-Clause; Python ≥ 3.10.

## Repository Layout

- `pancake/` — installable Python + Cython package:
  - `coll`: pairwise collinearity engine (Cython DP kernel `_powercoll.pyx` + pure-Python fallback `_corecoll.py`; WGDI-compatible `.coll` and plain-TSV `.blockinfo` with signed `Int64` `tandem_ratio`).
  - `ks`: Nei-Gojobori 1986 pairwise Ka/Ks estimator (Cython `_ng86.pyx` + protein-guided BLOSUM62 affine-gap alignment; multithreaded batch mode).
  - `diamond.py`: target-batched 4-column DIAMOND runner with per-batch SHA-256 cache validation.
  - `contracts.py`: shared record schemas, status enums (`absent != unknown`), coordinate constants, and content-derived manifest helpers.
  - `family`: ploidy/WGD epoch annotation loader (`epoch.py`: `PloidyModel`, `WGDEvent`, `load_ploidy_annotations`).
  - `evidence`: FASTA sequence-evidence scanner (N-cap-aware auto telomeres, indel-tolerant degraded ITS stitching, motif-free de novo H2H fusion scars, de novo centromeric satellite discovery, assembly QC).
  - `adjacency`: directed adjacency graph (`graph.py`), normalized junctions (`junctions.py`), sequence-evidence association (`evidence.py`), and `-fd` spanning breakpoint verification (`spanning.py`).
  - `multigenome`: pair planning (`pairing.py`), `orthology_quota` / `density` block filtering (`block_filter.py`), weighted `ColumnModel` (`profile.py`, `column_evidence.py`), scale-separated `backbone` segmentation (`backbone.py`, `junctions.py`), dual-channel dynamic atoms & empty-span subspans (`atoms.py`, `channels.py`), tree-indexed hierarchical blocks (`hierarchical.py`), copy-slot phasing (`phasing.py`), draft assembly QC (`assembly_qc.py`), intrachromosomal self-synteny (`self_synteny.py`), evolutionary linkage analytics (`linkage_biology.py`), and signed-extremity export (`adjacency_export.py`).
  - `ancestral`: contiguous macro-block reconstruction (`contiguous.py`), multiset Sankoff/Dollo per-node CAR reconstruction (`nodes.py`), post-projection medoid local ordering (`local_order.py`), reference-guided subgenome phasing (`phasing.py`), opt-in pre-WGD folding (`wgd_folding.py`), multi-outgroup polarization (`outgroup.py`), sequence-evidence & branch-event builder (`events.py`), views/export (`views.py`), orchestrator facade (`multigenome_bridge.py`), and legacy `msu`/`hierarchical` routes (`legacy/`, `skeleton.py`).
  - `report`: self-contained offline HTML reports and packaged templates (`atlas.py`, `evolution.py`, `choreography.py`, `filmstrip.py`).
  - `viz`: matplotlib/SVG renderers (`karyotype_tree.py`, `tree_film.py`, `kshist.py`, `palette.py`).
  - `sim`: closed-loop evolutionary simulator (`tree.py`, `engine.py`, `sequence.py`, `observation.py`, `writer.py`, `mockblast.py`).
  - `evaluate`: closed-loop truth-channel evaluators (`metrics.py`, `contiguous_sim.py`) and cross-kingdom structural rubric primitives (`structure.py`, including `split_d3_channels`).
  - `runtime.py`: global threading configuration (`-t/--threads`, `PANCAKE_THREADS`).
  - `cli.py`: single CLI entrypoint (`pancake`) registering the 12 active subcommands (`coll`, `ks`, `pairs`, `diamond`, `multigenome`, `kar-bridge`, `report`, `viz`, `evidence`, `sim`, `mockblast`, `provenance`).
- `tests/` — unit, parity, closed-loop, and benchmark-integrity test suite (including WGDI parity goldens in `tests/coll/golden/` and vendored reference `tests/coll/_wgdi_reference.py`).
- `docs/` — `docs/ARCHITECTURE.md` (full English architecture and algorithm specification) and `docs/wiki/` (standalone English operations manual ready for GitHub Wiki).
- `benchmarks/` — 9 cross-kingdom literature benchmark panels (`avian_damas2018`, `brassicaceae_jiang2025`, `eutherian_kim2017`, `grass_murat2010`, `legume_ren2019`, `mammal_damas2022`, `marsupial_deakin2013`, `rosaceae_jung2012`, `sunflower_ostevik2020`), `benchmarks/scripts/` (12 cross-benchmark evaluation scripts), and `benchmarks/results/` (8 tracked machine-readable summary JSON reports). Raw genome caches live outside git via `PANCAKE_DATA_ROOT`.

## Commands

```bash
uv venv && uv pip install -e . --group dev   # editable install; builds Cython kernels (_powercoll.pyx, _ng86.pyx)
.venv/bin/python -m pytest tests -q          # full automated test suite
.venv/bin/python -m pytest tests/multigenome -q  # focused subpackage run
ruff check pancake tests                     # lint check (configured in pyproject.toml)
```

Global worker concurrency is controlled by `-t/--threads` or `PANCAKE_THREADS`. Do not commit generated `.c`, `.so`, `__pycache__/`, or bulky benchmark run caches (`benchmarks/results/runs/`, `benchmarks/*/results/`, `benchmarks/*/html/`, `benchmarks/*/logs/`).

## Baselines

- Version: `1.0.0` (`pyproject.toml` and `pancake/__init__.py`)
- Full suite: `python -m pytest tests -q` → **1030 passed, 0 failed** (verified in this 1.0.0 release tree with Cython kernels active)
- Cross-kingdom scientific baselines are governed exclusively by the tracked JSON reports in `benchmarks/results/` (never hardcode score tables into `benchmarks/README.md`).

## Hard Rules

1. **Simulator truth isolation**: reconstruction code must never read `pancake.sim`'s `truth/` directory. `pancake.evaluate` is the sole sanctioned consumer; reconstruction sees only the observable channel.
2. **`pancake.coll` WGDI parity**: preserve WGDI-compatible collinearity semantics (Thor provenance). New upper-layer functionality belongs outside `coll`. (v1.0.0 casts `_order1`/`_order2` to signed `Int64` in `blockinfo.py` / `powercoll.py` to prevent Polars `UInt32` underflow on asymmetric self-pair `tandem_ratio`.)
3. **Determinism**: identical inputs, parameters, and seeds must yield byte-identical outputs across thread counts. Every stochastic path (`sim`, permutation tests, `--calibrate`) takes an explicit seed recorded in its manifest.
4. **`absent` ≠ `unknown`**: missing sequence evidence, unscanned tracks, or missing CDS/tree/ploidy metadata is never proof of absence. Status enums carry explicit `unknown`; never encode "not evaluated" as an empty string.
5. **Coordinates**: BED and physical intervals are 0-based half-open (`bp`); simplified BED `order` columns are 1-based inclusive (`gene_order`). Coordinate-bearing records state `coordinate_system` and reference genome/node.
6. **External oracle policy**: research-use-only external simulators are never imported, bundled, or redistributed—only space-separated text import/export adapters are allowed.
7. **No forced closure**: weak or symmetrically tied evidence remains `fragment` / `unknown` / `ambiguous` with alternatives (open Sankoff ties and structural CAR counts); never force segments together to hit a target chromosome count.
8. **Literal-text labels and headerless `.blockinfo`**: chromosome and gene IDs (`1`, `01`, `NA`) are compared as literal file text everywhere. Read BED, `.blockinfo`, and Ks tables via `pancake.coll.io.read_bed` / `read_table` (or `pancake.coll.blockinfo` readers), never bare `pd.read_csv`. Newly written `.blockinfo` files start on the column header line (readers still skip `#` lines for older files).
9. **Portable paths in `benchmarks/`**: never hardcode machine-local paths (`/home/`, `/Users/`, `/run/media/`, `/tmp/`) in tracked benchmark scripts, manifests, or summary JSONs (`tests/test_benchmark_paths.py` enforces this).

## Conventions

- Every Python source file begins with the BSD-2-Clause SPDX header:
  `#  Copyright (c) 2026 hyli360` / `#  SPDX-License-Identifier: BSD-2-Clause`.
- Stable IDs (`block_id`, `atom_id`, `junction_id`, `run_id`) are content-derived SHA-256 hashes of normalized records, never output order.
- Merge topic branches into `main` as linear history (rebase and `git merge --ff-only`; no merge commits).
