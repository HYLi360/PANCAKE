# PANCAKE Architecture and Algorithm Specification

**PANCAKE** (**PAN**-**C**hromosome **A**ncestor **K**aryotype **E**ngine) reconstructs ancestral chromosome karyotypes at every internal node of a rooted species tree from extant genome assemblies and infers branch-level karyotype-evolution events (fusions, fissions, inversions, reciprocal translocations, and whole-genome duplications) on a single deterministic, evidence-layered pipeline.

---

## 0. Design Principles

1. **Evidence layering without premature verdicts.** Collinear blocks inform a weighted multigenome column model and scale-separated synteny backbone; macro-block condensation and signed extremity adjacencies reconstruct ancestral contiguous ancestral regions (CARs) on the species tree; optional sequence evidence (telomeres, interstitial telomeric sequences [ITS], centromeric satellites) provides orthogonal audit and cross-support rather than overriding weak macro-scale topology.
2. **Strict distinction between `absent` and `unknown`.** Missing assemblies, terminal N-gaps, unannotated tracks, or unscanned chromosomes are represented explicitly as `unknown`, never coerced to `absent` or empty strings. Lack of an ITS scar or satellite array never serves as proof of absence.
3. **No forced closure.** Weak or symmetrically tied evidence remains an explicit `fragment`, `conflict`, or open `ambiguous` tie with alternatives. CAR counts are structural outputs of the evidence, never forced to match an assumed ancestral chromosome number.
4. **Determinism and explicit seeds.** Identical inputs, parameters, and software version yield byte-identical outputs regardless of thread count or species-name permutation. Stochastic utilities (`sim`, permutation tests, `coll --calibrate`) require explicit seeds recorded in run manifests.
5. **Literal-text identifiers and explicit coordinates.** Chromosome and gene labels (such as `1`, `01`, `NA`) are preserved as literal strings everywhere. Physical intervals are 0-based half-open (`bp`); simplified BED gene orders are 1-based inclusive (`gene_order`). Every coordinate-bearing record declares its coordinate system and reference genome or node.
6. **Closed-loop truth-channel isolation.** The built-in simulator separates true evolutionary history (`truth/`) from degraded observable assemblies (`tree.nwk`, `<genome>.fasta`, `<genome>.gff3`). Reconstruction modules never read `truth/`; `pancake.evaluate` is the sole sanctioned consumer.
7. **End-to-end provenance.** Every CLI execution writes a content-addressed manifest (`run_manifest.json` or `<prefix>.manifest.json`) recording `run_id`, argv, parameters, seeds, git state, environment versions, and per-input / per-output SHA-256 digests verifiable via `pancake provenance --verify`.

---

## 1. End-to-End Pipeline Data Flow

```text
  Extant Assemblies (protein FASTA + simplified BED + rooted Newick tree + optional ploidy.tsv)
      │
      ├──► pancake pairs         (all-pairs for N <= 12; tree-guided clade_hub sparse graph for N > 12)
      ├──► pancake diamond       (target-batched 4-col DIAMOND with per-batch SHA-256 cache validation)
      ├──► pancake coll          (pairwise collinearity: Cython DP kernel -> .coll + plain-TSV .blockinfo)
      ├──► [optional] pancake ks (Nei-Gojobori 1986 pairwise Ka/Ks with protein-guided affine alignment)
      │
      ▼
  pancake multigenome
      │  1. Pairwise block filtering (orthology_quota / density, tandem & flank rescue, Ks optional)
      │  2. Weighted ColumnModel (copy-aware clustering, outgroup-ingroup bridge guard)
      │  3. Scale-separated backbone segmentation (backbone cut rule, basal-outgroup isolation)
      │  4. Dual-channel atomization (plain / full channels, adaptive empty-span subspans,
      │     hierarchical blocks, copy-slot phasing, signed-extremity adjacency export)
      │
      ├──► [optional] pancake evidence (FASTA scan: auto telomeres, degraded ITS, de novo H2H scars,
      │                                 centromeric satellites, N-cap assembly QC)
      ▼
  pancake kar-bridge (--skeleton contiguous)
      │  1. Contiguous macro-block condensation (ploidy/WGD resolution, noisy/scaffold QC,
      │     signature grouping, CLSB merging, medoid canonical ordering)
      │  2. Leaf projection & -fd spanning outgroup corroboration
      │  3. Tree-guided multiset Sankoff/Dollo directed CAR reconstruction (open tie honesty)
      │  4. Post-projection local atom-order refinement & reference-guided subgenome phasing
      │  5. Branch event inference (EEJ, NCF, RCT, inversion, fission, WGD) + sequence-evidence audit
      │
      ▼
  Outputs & Downstream Consumers
      ├──► Per-node ancestral karyotypes, branch events, conflicts, phasing TSV + karyotype_evolution.json
      ├──► pancake report atlas | evolution | filmstrip  (self-contained offline HTML + optional SVG/PNG)
      ├──► pancake viz ks                                (multi-species Ks distributions)
      └──► pancake provenance --verify                   (SHA-256 manifest verification)
```

For closed-loop validation, `pancake sim` generates a synthetic radiation (realized as nucleotide FASTA + GFF3 with optional observation errors), `pancake mockblast` supplies exact or fuzzy alignments, and `pancake.evaluate` scores the blind reconstruction against `truth/`.

---

## 2. Core Data Contracts and Coordinate Rules (`pancake.contracts`)

- **Shared status enums:** `STATUS_PRESENT`, `STATUS_ABSENT`, `STATUS_UNKNOWN`, `STATUS_AMBIGUOUS`, and `STATUS_FRAGMENT` enforce explicit three-valued evidence semantics across sequence scans, adjacency graphs, and ancestral reconstruction.
- **Coordinate constants:** `COORD_BP` (0-based half-open `[start, end)`) and `COORD_GENE_ORDER` (1-based inclusive `[start_order, end_order]`) are explicitly attached to exported records and manifests.
- **Content-derived identifiers:** `block_id`, `atom_id`, `junction_id`, and `run_id` are derived from SHA-256 hashes of normalized records and inputs rather than arbitrary iteration or file order.
- **Literal-text I/O boundary:** BED, `.blockinfo`, and Ks tables must be read through `pancake.coll.io.read_bed` / `read_table` (or `pancake.coll.blockinfo` readers) rather than bare `pd.read_csv`, preventing numeric coercion of labels such as `01`, `1`, or `NA`.
- **Plain-TSV `.blockinfo`:** Newly written `.blockinfo` files begin directly on the column header line without a `#` preamble (readers continue to skip `#` comment lines for backward compatibility).

---

## 3. Package Module Reference

### 3.1 `pancake.coll` — Pairwise Collinearity Engine
- Implements WGDI-compatible pairwise collinearity detection (`power`, `power3`, and `suncoll` reference routes) accelerated by the Cython DP kernel `_powercoll.pyx` with a pure-Python fallback (`_corecoll.py`).
- Emits `.coll` alignment chains and plain-TSV `.blockinfo` summaries (including signed 64-bit `tandem_ratio` calculation in `blockinfo.py` to avoid unsigned integer underflow on asymmetric same-chromosome self-hits).
- Frozen WGDI semantics are verified against vendored reference goldens in `tests/coll/`; new algorithmic capabilities belong in upper-layer modules.

### 3.2 `pancake.ks` — Pairwise Ka/Ks Estimator
- Computes Nei-Gojobori (1986) synonymous (`Ks`) and nonsynonymous (`Ka`) substitution rates over `.coll` anchor pairs using the multithreaded Cython kernel `_ng86.pyx` and protein-guided affine-gap BLOSUM62 alignment (`align.py`).
- Filters pairs below `--min-codons` (default 30) and writes saturated estimates (`p >= 0.75`) as `NaN` with an explicit note rather than infinity.

### 3.3 `pancake.diamond` and `pancake.multigenome.pairing` — Scalable Pair Planning and Homology Search
- `pairing.py` plans pairwise comparisons automatically (`all` / `no_scaff_noself` for small panels, tree-guided `clade_hub` sparse graphs for large `N > 12` panels) and audits graph connectivity.
- `diamond.py` executes target-batched 4-column DIAMOND searches with per-batch SHA-256 manifests validating query/target FASTAs, DIAMOND version, preset, e-value, orientation, and output digests.

### 3.4 `pancake.multigenome` — Multigenome Backbone and Dynamic-Atom Modeling
- **`block_filter.py`**: Frozen default `orthology_quota` filtering (diploid asymmetric density floors, directional polyploid densities, Tier-1b diverged orthologs, tandem filtering with `max_tandem_ratio = 0.50`, same-pair and cross-genome flank rescue, and optional Ks-valley stratification).
- **`profile.py` & `column_evidence.py`**: Builds copy-aware weighted `ColumnModel` homology columns with outgroup-ingroup bridge guards and species-name permutation invariance.
- **`backbone.py` & `junctions.py`**: Performs scale-separated (`scale = 8`) iterative backbone segmentation with basal-outgroup isolation, phylogenetic support scoring, and explicit `ambiguous` tie preservation.
- **`atoms.py`, `channels.py`, `hierarchical.py`, `phasing.py`, `adjacency_export.py`**: Partitions backbone segments into `plain` and `full` channels with adaptive empty-span subspans, tree-indexed hierarchical blocks, copy-slot phasing, and signed-extremity transition tables (`extremity_transitions.tsv`).
- **`assembly_qc.py`, `self_synteny.py`, `linkage_biology.py`**: Distribution-robust draft/scaffold detection, off-diagonal intrachromosomal self-synteny, and evolutionary linkage analytics.

### 3.5 `pancake.evidence` — Assembly and Sequence-Evidence Scanner
- Scans genomic FASTAs per chromosome for N-cap-aware terminal telomere arrays (with automatic motif inference `--telomere-motif auto`), indel-tolerant degraded ITS stitching, motif-free de novo head-to-head (H2H) fusion scars, de novo centromeric satellite discovery with N-gap-aware periodicity, and assembly completeness QC (`ChrQC`).

### 3.6 `pancake.family` and `pancake.adjacency` — Ploidy Epochs and Spanning Verification
- `family/epoch.py`: Loads species-tree WGD/WGT epoch annotations (`PloidyModel`, `WGDEvent`, `ploidy.tsv`) and propagates multiplicative copy expectations down tree branches.
- `adjacency/`: Provides directed extremity adjacency graphs (`graph.py`), normalized junction records (`junctions.py`), sequence-evidence association (`evidence.py`), and `-fd` spanning breakpoint corroboration (`spanning.py`).

### 3.7 `pancake.ancestral` — Tree-Guided Contiguous Karyotype Reconstruction
- **`contiguous.py`** (mainline default `--skeleton contiguous`):
  - Resolves leaf ploidy (`ig_base` normalization for shared clade WGDs + empirical blind polyploid detection) and screens scaffold/noisy assemblies.
  - Condenses multigenome atoms into signature groups (`min_block_columns = 120`), merges collinear synteny blocks (CLSB) across uncontested clades, and establishes species-order-invariant medoid canonical block order.
  - Projects macro-blocks onto extant leaves (with satellite/micro-inversion filtering and below-threshold `unknown_leaf_families` tracking) and incorporates `-fd` spanning outgroup corroboration.
- **`nodes.py`**: Multiset-aware directed Sankoff/Dollo adjacency parsimony with WGD/WGT multiplicity handling, exact multi-copy linearizability checks, alternating Hierholzer assembly, and open symmetric tie preservation.
- **`local_order.py` & `phasing.py`**: Post-projection within-macro-block medoid atom ordering (preserving zero boundary/CAR drift) and reference-guided subgenome copy phasing (`subgenome_phasing.tsv`).
- **`wgd_folding.py`**: Opt-in pre-WGD protochromosome folding with KDE Ks-epoch discovery and disjoint star-span guards.
- **`events.py`, `views.py`, `multigenome_bridge.py`**: Infers branch-level events (EEJ, NCF, RCT, inversion, fission, WGD), performs seeded permutation-calibrated sequence-evidence cross-validation (BH-FDR gated), and exports TSV/JSON views. Legacy `--skeleton msu` (`legacy/`) and `--skeleton hierarchical` (`skeleton.py`) remain available for historical comparison.

### 3.8 `pancake.report` and `pancake.viz` — Offline Reports and Figures
- `report/`: Generates self-contained offline HTML reports from packaged Jinja-free templates: `atlas.py` (backbone QC), `evolution.py` + `choreography.py` (interactive karyotype evolution with optional static SVG/PNG trees), and `filmstrip.py` (branch-intermediate filmstrip).
- `viz/`: Static matplotlib/SVG renderers (`karyotype_tree.py`, `tree_film.py`, `kshist.py`, `palette.py`).

### 3.9 `pancake.sim` and `pancake.evaluate` — Closed-Loop Simulation and Benchmarking
- `sim/`: Pure-Python evolutionary simulator (`tree.py`, `engine.py`, `sequence.py`, `observation.py`, `writer.py`, `mockblast.py`) implementing EEJ, NCF, RCT, inversion, fission, and WGD with physical telomere/centromere/ITS sequence realization and configurable observation errors (divergence, gene dropout, fragmentation, chimeric joins, non-fusion ITS noise).
- `evaluate/`: Truth-channel evaluators (`metrics.py`, `contiguous_sim.py` for per-node CAR ARI, branch event F1, breakpoint error, and Hard Rule 7 tie-honesty checks) and shared cross-kingdom structural rubric primitives (`structure.py`, including `split_d3_channels`).

### 3.10 `pancake.cli` and `pancake.runtime`
- Single entrypoint `pancake` registering 12 active subcommands: `pairs`, `diamond`, `coll`, `ks`, `multigenome`, `evidence`, `kar-bridge`, `report` (`atlas`, `evolution`, `filmstrip`), `viz` (`ks`), `sim`, `mockblast`, and `provenance`.
- Global thread budget controlled by `-t/--threads` or `PANCAKE_THREADS` (`runtime.py`), respecting Linux CPU affinity (`sched_getaffinity`).

---

## 4. Key Run Artifacts

| Stage | Primary Outputs |
| --- | --- |
| `pancake coll` | `<prefix>.coll`, `<prefix>.blockinfo`, `<prefix>.manifest.json` |
| `pancake multigenome` | `columns.tsv`, `atoms.tsv`, `overlays.tsv`, `empty_spans.tsv`, `copy_slots.tsv`, `hierarchical_blocks.{tsv,json}`, `adjacency_plain/{junctions,extremity_transitions}.tsv`, `atlas_meta.json`, `run_manifest.json` |
| `pancake evidence` | `<prefix>.telomeres.bed`, `<prefix>.its.tsv`, `<prefix>.centromeres.tsv`, `<prefix>.assembly_qc.tsv`, `<prefix>.manifest.json` |
| `pancake kar-bridge` | `karyotype_evolution.json`, `multigenome.ancestors_by_node.tsv`, `events_by_branch.tsv`, `msu_map.tsv`, `adjacency_conflicts.tsv`, `subgenome_phasing.tsv`, `sequence_evidence_audit.tsv`, `run_manifest.json` |
| `pancake report` | Self-contained offline HTML (`qc.html`, `evolution.html`, `filmstrip.html`) + optional `--svg`/`--png` |

---

## 5. Validation Architecture and Identifiability Boundaries

PANCAKE is validated across two complementary channels documented in [benchmarks/README.md](../benchmarks/README.md):

1. **Closed-loop simulation (`benchmarks/scripts/closed_loop_sim.py`):** Evaluates blind reconstruction against simulator ground truth (`truth/`) across rearrangement, WGD polyploidy, draft fragmentation/dropout, and symmetric tie-honesty scenarios.
2. **Nine cross-kingdom literature benchmarks (`benchmarks/`):** Five plant panels (`rosaceae_jung2012`, `grass_murat2010`, `sunflower_ostevik2020`, `legume_ren2019`, `brassicaceae_jiang2025`) and four vertebrate panels (`marsupial_deakin2013`, `avian_damas2018`, `eutherian_kim2017`, `mammal_damas2022`), evaluated under one globally frozen default configuration with full non-reducible denominators alongside AGORA 3.1, DESCHRAMBLER, MGRA2, species-tree perturbation, scaling (`N = 4..34`), and end-to-end determinism controls.

### Fundamental Identifiability and Model Boundaries
- **Information-theoretic limits:** Without an outgroup preserving the alternative state, mirror fusion vs. ancestral-state hypotheses are unidentifiable; repeated breakpoint reuse erasing intermediate states admits multiple equivalent histories; equal-breakpoint balanced RCTs between identical WGD copies and centered palindromic inversions are block-level silent.
- **Subgenome copy phasing:** Assigning `copy_id` across extant polyploids requires diploid parental or ancestral subgenome references; without them, `copy_id` remains `unknown` or falls back to reference fractionation.
- **Ks as auxiliary evidence:** Pairwise Ks stratifies well-separated WGD epochs, but cannot resolve overlapping WGD peaks or name homoeologous subgenomes without phylogenetic gene trees.
- **Model assumptions:** Reconstruction assumes linear autosomes evolving along a rooted species tree under branch-length-free Dollo/Sankoff parsimony. Reticulate evolution (homoploid hybridization), sex-chromosome degeneration, holocentric chromosomes, and circular organellar/prokaryotic genomes are outside the current model scope.
- **Relative confidence scores:** Reported `type_confidence`, `junction_confidence`, and `branch_confidence` values are `uncalibrated_relative` indicators, not calibrated posterior probabilities.
