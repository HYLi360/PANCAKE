# Command Reference

Lookup tables for PANCAKE's current CLI subcommands, extracted from `pancake/cli.py` (`build_parser()`). For step-by-step workflows, see [Real-Panel Pipeline](Real-Panel-Pipeline.md); for simulator options, see [Simulation and Evaluation](Simulation-and-Evaluation.md).

## Global Flags

Every subcommand (including nested `report` subcommands) accepts `-t`/`--threads` and `-v`/`--verbose`:

| Flag | Default | Behavior |
| --- | --- | --- |
| `-t`, `--threads N` | `PANCAKE_THREADS` or `min(4, available CPUs)` | Global worker thread budget; `0` = all CPUs available to the process (affinity-aware). Can appear before or after the subcommand name |
| `-v`, `-vv`, `-vvv` | off | Increase stderr diagnostic detail: `-v` summaries, `-vv` counters and RSS, `-vvv` trace |
| `-h`, `--help` | — | Print help for a specific command level, e.g. `pancake report evolution -h` |

## `pancake pairs`

Inputs: combine `--beds-dir` (files `<genome>.bed`), `--panel-tsv` (`label` and `bed` columns), and/or repeatable `--bed LABEL=PATH` (later sources override same label). `--out` writes `.tsv` (default) or `.json` based on extension; `--out-json` additionally writes a JSON plan (`pairs` list plus embedded `audit` dict).

| Flag | Default | Notes |
| --- | --- | --- |
| `--strategy` | `auto` | Choices: `auto`, `full`, `no_scaff_noself`, `clade_hub`, `tree_free_hub_knn` |
| `--tree` | none | Newick file path or literal Newick string; required for `clade_hub` |
| `--ploidy` | none | Ploidy TSV (propagated via `--tree` when given) |
| `--wgd-genome` | none | Repeatable genome label to treat as WGD (`copies=2` if not higher); preserves self pairs |
| `--scaffold-threshold` | `60` | BED L95 sequence-count threshold above which an assembly is classified as scaffold |
| `--scaffold-genomes` (alias `--draft-genomes`) | none | Explicit draft/scaffold genome labels |
| `--panel-scaffold-detect` | off | Apply unified panel-level contiguity scaffold detection over diploid BED counts |
| `--outgroup` / `--no-outgroup` | inferred | Explicit basal outgroup labels for spanning-edge protection / disable inference |
| `--local-k` | `2` | `clade_hub` local chr-level phylogenetic neighbors per non-hub |
| `--target-hubs` | adaptive | `clade_hub` target hub clique size |
| `--no-universal-anchor` | off | Omit universal `H0` star in `clade_hub` (allows diameter 3 instead of 2) |
| `--span-reps` | `2` | Chr-level representatives per sister clade for stem outgroup spanning |
| `--stage2-coll-dir` | none | Run `tree_free_hub_knn` Stage 2 from Stage-1 `.coll` directory instead of generating Stage 1 |
| `--stage2-k` | `3` | Stage 2 nearest chr-level neighbors |
| `--n-landmarks` | adaptive | Stage 2 farthest-point landmark count |
| `--hub-genome` | auto | Explicit `H0` hub label (default: highest contiguity) |
| `--audit-pairs` | none | Audit existing TSV/JSON plan instead of generating one; exit `0` if valid, `1` if invalid; prints summary to stdout |
| `--out` / `--out-json` | none | Output pair plan TSV path / companion JSON plan path |

## `pancake diamond`

Inputs: `--proteins-dir` (files `<genome>.faa/.fa/.pep[.gz]`), `--panel-tsv` (`label` and `protein` columns), and/or repeatable `--protein LABEL=PATH`.

| Flag | Default | Notes |
| --- | --- | --- |
| `--out-dir` | required | Output directory for atomic `{A}__{B}.tsv` files and hidden `.diamond_cache_manifest.json` |
| `--pairs` | none | Pair plan TSV/JSON (e.g. from `pancake pairs`); when omitted, runs all pairs `A <= B` |
| `--no-diploid-self` | off | When `--pairs` is omitted, drop self pairs for non-WGD genomes |
| `--preset` | `fast` | Choices: `fast` (`-k 5` diploid, `-k 10` WGD), `mid-sensitive` (`-k 10`), `sensitive` (`-k 10`) |
| `-k`, `--max-target-seqs` | auto (5 or 10) | Explicit DIAMOND `-k` override |
| `--has-wgd` | off | Treat whole panel as WGD for `fast` `-k` upgrade (`-k` -> 10) |
| `--wgd-genome` | none | Repeatable polyploid genome label; upgrades batches touching it to `-k 10` |
| `--ploidy` + `--tree` | none | Ploidy TSV plus optional tree to propagate WGD events to leaves for `-k 10` upgrade |
| `-e`, `--evalue` | `1e-5` | Maximum e-value |
| `--orientation` | `target` | `target` (group by B for `A<=B`) or `balanced` (load-balanced undirected orientation); output files stay `{A}__{B}.tsv` |
| `--workers` / `--threads-per-worker` | auto from `-t` | Concurrent target-batch processes / DIAMOND threads per process |
| `--tmpdir` | system temporary directory | Fast local temporary directory for DIAMOND batches |
| `--twelve-col` | off | Run full 12-column DIAMOND output instead of 4-col score-only fast path |
| `--overwrite` | off | Re-run pairs even if valid non-empty `.tsv` and cache entry already exist |
| `--log-dir` | none | Save per-target DIAMOND stderr logs |
| `--manifest` | none | Write DIAMOND runner summary JSON (not a schema-2 provenance manifest) |
| `--dry-run` | off | Plan batches and print LPT schedule without invoking DIAMOND |
| `--diamond-bin` | `diamond` | Path to DIAMOND executable |

## `pancake coll`

Source selection (mutually exclusive groups): `--gff` **or** `--bed` for genome 1; optional `--gff2` **or** `--bed2` for genome 2. Omitting both `*2` flags selects **self mode** (sets `exclude_self=True` for alignments and `skip_identity_blocks=True`). `--blast-file` is always required.

| Flag | Default | Notes |
| --- | --- | --- |
| `--blast-file` | required | BLAST/DIAMOND outfmt-6 12-column TSV (standard `pancake diamond` output works directly) |
| `--out-prefix` | required | Output path prefix; `power`/`power3` write `<prefix>.coll` and `<prefix>.blockinfo`, `sun` writes `<prefix>.coll` only |
| `--impl` | `power` | `power` (Polars fast frozen WGDI-twin), `power3` (tandem contraction + reference p-value semantics; mainline recommendation), `sun` (reference semantics) |
| `--multiple` | `1` | Engine multiplier parameter |
| `--repeat-number` | `10` | Block clustering repeat-number parameter |
| `--over-gap` | `15` | Max gap parameter |
| `--comparison` | `genomes` | `genomes` or `chromosomes` |
| `--position` | `order` | `order` or `end` |
| `--grading` / `--mg` | `50,40,25` / `40,40` | Comma-separated grading and mg buckets |
| `--gap-penalty` | `-1` | Gap penalty |
| `--pvalue-min` | `1.0` | Maximum p-value threshold; with `--fdr` enabled on `power3`, acts as maximum q-value |
| `--coverage-ratio` | `0.9` | Coverage ratio parameter |
| `--tandem-window` | `5` on `power3` | Tandem-array contraction window in gene-rank distance (`0` disables; `power3` only) |
| `--tandem-length` | `200` self / `0` cross | Gene-order radius for `.blockinfo` tandem-ratio statistic (`power`/`power3`; `0` disables) |
| `--fdr` | `none` | `none`, `bh`, or `bonferroni` multiple-testing correction (`power3` only) |
| `--calibrate N` | none | Run `N` randomized replicates and report false-positive rate instead of a single run (`power3` only; no `.blockinfo` written) |
| `--seed` | `0` | RNG seed for `--calibrate` |
| `--continuous-scoring` | off | Bitscore-normalized continuous hit grading (`power3` only) |
| `--coverage-report` | off | Also write `<prefix>.coverage.tsv` per-molecule and whole-genome collinear fractions (`power`/`power3`; incompatible with `--calibrate`) |
| `--depth-report` | off | Also write `<prefix>.depth.tsv` block-depth distribution (`power`/`power3`) |
| `--transposed-report` | off | Also write `<prefix>.transposed.tsv` duplicate classification (`power`/`power3`, **self mode only**, not with `--calibrate`) |
| `--gfa-export` | off | Also write `<prefix>.gfa` pangenome-graph skeleton (`power`/`power3`) |
| `--processes-num` | `-t` value | Legacy worker-process override for `--impl sun` |

### Engine Compatibility Summary (Errors Raised Early)

Passing an incompatible flag raises a clear `SystemExit` before heavy work starts:

- `--impl power` rejects `--tandem-window`.
- `--fdr`, `--calibrate`, and `--continuous-scoring` are rejected by `--impl power` and `sun`.
- `--coverage-report`, `--depth-report`, `--gfa-export`, `--transposed-report`, and `--tandem-length` are rejected by `--impl sun`.
- `--calibrate` is incompatible with `--coverage-report`, `--depth-report`, `--transposed-report`, `--gfa-export`, and `--tandem-length` (since `--calibrate` writes no single-run `.blockinfo`/side reports).
- `--transposed-report` rejects `--gff2`/`--bed2` (self-collinearity mode only).

## `pancake multigenome`

Inputs: `--beds-dir` / `--panel-tsv` / `--bed LABEL=PATH` for BEDs, required `--coll-dir` (`{A}__{B}.coll` plus optional sibling `.blockinfo`), optional `--pairs` plan TSV/JSON.

| Flag | Default | Notes |
| --- | --- | --- |
| `--coll-dir` / `--out` | required | Input `.coll` directory / output run directory |
| `--pairs` | auto-discover | If given, **strict**: missing `.coll` for a listed pair aborts. If omitted, discovers all available `.coll` pairs from combinations `A <= B` |
| `--pair-strategy` | `auto` | Validation mode: `auto`, `all_pairs`, `sparse`. With `auto`: exact all-cross -> `all_pairs` (`require_self=False`); exact all-cross+self -> `all_pairs` (`require_self=True`); otherwise `sparse` (`require_self=False`) |
| `--tree` | manifest / none | Rooted Newick path or string |
| `--ploidy` | none | Ploidy annotation TSV (`ploidy_model` + `genome_copies` when propagated) |
| `--wgd-genome` | none | Repeatable explicit WGD genome label; triggers `_resolve_wgd_copies` for `genome_copies` |
| `--block-filter` | `orthology_quota` | `orthology_quota` or `density` |
| `--min-block-density` | `0.5` | Minimum raw-block anchor density |
| `--min-block-anchors` | `8` | Minimum anchors per collinear block |
| `--scale` (alias `--min-segment-columns`) | `8` | Backbone scale / minimum segment columns `K` |
| `--cut-rule` | `backbone` | `backbone` or `order` |
| `--isolate-basal-outgroups` / `--no-isolate-basal-outgroups` | on | Isolate basal outgroups from refuting ingroup synteny (active when tree or outgroups provided) |
| `--outgroup` / `--no-outgroup` | inferred | Explicit basal outgroup labels / disable basal outgroup isolation |
| `--filter-spanned-ends` / `--no-filter-spanned-ends` | off | Self-spanned breakpoint end filtering |
| `--allow-copies` / `--no-allow-copies` | on | Retain multi-copy/WGD homoeologs in column profiles (`copy_genomes=all labels` when on) |
| `--max-rounds` | `0` | Column-model profile expansion rounds (`0` = frozen backbone protocol) |
| `--export-adjacency` / `--no-export-adjacency` | on | Export `<out>/adjacency_plain/` signed-extremity transitions |
| `--cds-dir` / `--cds LABEL=PATH` | none | CDS FASTAs for NG86 Ks stratification (auto-enables `--use-ks` unless overridden) |
| `--use-ks` / `--no-use-ks` | auto | Default on iff CDS inputs supplied. Passing `--no-use-ks` together with CDS inputs raises `ValueError` |
| `--gzip` | off | Gzip large TSV/JSON outputs (keeps `run_manifest.json` plain text) |

## `pancake evidence`

Required: `--fasta` (plain or `.gz`) and `--out-prefix`.

| Flag | Default | Notes |
| --- | --- | --- |
| `--label` | `"genome"` | **Always set to your genome label `<sp>`** for downstream `<sp>.*` discovery |
| `--bed` | none | Simplified BED TSV (adds gene counts to QC and restricts mapping targets) |
| `--chr-map` | none | 2-column TSV or NCBI `assembly_report.txt`; pre-maps FASTA sequence IDs to canonical BED labels at load time |
| `--bed-chromosomes-only` | off | Scan only chromosomes present in `--bed` (or mapped targets in `--chr-map`), skipping unplaced scaffolds and organelles |
| `--telomere-motif` | `TTTAGGG` | Explicit motif, preset (`plant`, `vertebrate`, `animal`, `insect`, `nematode`, `ciliate`), or `auto` |
| `--telomere-min-units` | `5` | Min total units for terminal array `present` |
| `--its-min-units` | `4` | Min total units for internal ITS candidate |
| `--its-min-exact-units` | `2` | Min exact motif units inside an internal ITS candidate |
| `--its-max-unit-mismatch` | `1` | Mismatches tolerated per unit when extending degenerate ITS |
| `--its-min-purity` | `0.5` | Min exact-unit fraction for internal ITS candidates |
| `--no-its-degraded` | off | Disable indel-tolerant degraded ITS recovery and fragment stitching |
| `--no-de-novo-h2h` | off | Disable motif-free de novo head-to-head inverted repeat scar discovery |
| `--cen-monomer` | none | Known centromeric satellite monomer (e.g. `CEN180`) |
| `--no-cen-de-novo` | off | Disable genome-wide de novo tandem-satellite discovery |
| `--cen-period-min` / `--cen-period-max` | `50` / `400` | Monomer length bounds (bp) for de novo satellite discovery |
| `--assembly-level` | none | `chromosome`, `complete_genome`, `scaffold`, or `contig`; missing terminal array is `absent` only at `chromosome`/`complete_genome` level, otherwise `unknown` |

Outputs written: `<out-prefix>.telomeres.bed`, `<out-prefix>.its_candidates.tsv`, `<out-prefix>.centromere_candidates.tsv`, `<out-prefix>.assembly_qc.tsv`, and `<out-prefix>.manifest.json`.

## `pancake kar-bridge` and `pancake report evolution`

Both run `reconstruct_multigenome_karyotypes` and accept the reconstruction flags below. `--run-dir` and `--out` are required on both, with different `--out` meanings.

| Flag | Default | Notes |
| --- | --- | --- |
| `--run-dir` | required | Upstream `pancake multigenome` run directory (must contain `run_manifest.json`) |
| `--tree` (alias `--tree-newick`) | run manifest | Newick file path or literal Newick string |
| `--out` | required | **`kar-bridge`:** output directory. **`report evolution`:** output HTML file path |
| `--skeleton` | `contiguous` | `contiguous` (mainline), `msu` (frozen legacy), `hierarchical` (legacy + top-down) |
| `--skeleton-view` | `root` | Hierarchical-block view id (`root` or internal node name) |
| `--ploidy` | none | Ploidy TSV |
| `--evidence-dir` | none | Directory containing `<sp>.*` evidence files from `pancake evidence` |
| `--bed-dir` | auto-discovered | Simplified BED directory for evidence coordinate mapping |
| `--spanning-coll-dir` | none | `.coll` directory for positive-only directed outgroup spanning arbitration |
| `--outgroup-recovery` / `--no-outgroup-recovery` | off | Strict node-relative outgroup spanning recovery |
| `--min-block-columns` (alias `--min-msu-columns`) | `120` | Minimum total reference columns per macro-block |
| `--min-locus-columns` (alias `--min-locus-msu-columns`) | auto | `min(45, max(5, min_block_columns // 2))` when omitted |
| `--scaffold-genomes` (alias `--draft-genomes`) | none | Explicit scaffold/draft genome labels |
| `--scaffold-auto-detect` / `--no-scaffold-auto-detect` | on | Automatic fragmented scaffold detection |
| `--outgroup` / `--no-outgroup` | inferred | Explicit basal outgroup(s) / disable basal outgroup inference |
| `--downweight-noisy-genomes` | off | Downweight structurally flagged noisy pseudo-chromosome genomes |
| `--noisy-genome-scatter-threshold` | `0.15` | Inter-chromosomal scatter threshold for noisy-genome QC |
| `--satellite-interleaving-filter` / `--no-satellite-interleaving-filter` | on | Abstract small `A-B-A` micro-inversion satellites from conserved trunks |
| `--refine-nodes` | none | Internal node labels for node-scoped alphabet refinement |
| `--sequence-evidence-tiebreak` / `--no-sequence-evidence-tiebreak` | off | Permutation-certified evidence tiebreak on exact D1 `fission|eej` ties only |
| `--evidence-permutation-seed` | `0` | RNG seed for sequence-evidence background permutation calibration |
| `--color-frame` | `auto` | Color frame selector |
| `--panel-leaves` | all | Restrict reconstruction to listed leaf genomes |
| `--min-locus-msu-fraction` | `0.25` | Minimum locus fraction parameter |

Differences specific to each command:

- **`kar-bridge` only:** `--include-intermediates` / `--no-include-intermediates` (default `True`; `--no-intermediates` is also accepted as a hidden alias). Writes TSV/JSON bundle directly to `--out`.
- **`report evolution` only:**
  - `--ancestral-out`: directory for the TSV/JSON bundle (default `<run-dir>/ancestral`).
  - `--no-intermediates`: omit branch-intermediate states from report and bundle (default: include them).
  - `--root-node`: node name placed at centre of static figures.
  - `--svg PATH` and/or `--png PATH`: also write static tree figure(s) in addition to HTML.
  - `--template PATH`: custom HTML template containing `__KARYO_DATA__` (defaults to packaged offline template). `report atlas` and `report filmstrip` similarly accept `--template` containing `__ATLAS_DATA__` / `__KARYO_DATA__`.

## `pancake report atlas` and `pancake report filmstrip`

| Subcommand | Required flags | Optional flags | Outputs |
| --- | --- | --- | --- |
| `report atlas` | `--run-dir`, `--out` (HTML path) | `--template` | Writes HTML plus `<out-stem>.summary.json` and `<out-stem>.coverage_gaps.tsv` sidecars |
| `report filmstrip` | `--report` (evolution HTML path or `karyotype_evolution.json` path), `--out` (HTML path) | `--template` | Writes self-contained filmstrip HTML |

## `pancake ks` and `pancake viz ks`

### `pancake ks` — Nei-Gojobori 1986 pairwise Ks/Ka

Measures anchor pairs from one or more `.coll` files and writes WGDI `-ks`-compatible TSV. `--coll` is repeatable (`--coll a.coll --coll b.coll`). `--min-codons` defaults to `30` (pairs with fewer usable codons after gap/stop removal keep counts but report `NaN`).

Provide CDS sequences on each side using **either** `--cds` (gene-keyed CDS FASTA) **or** both `--fasta` + `--gff` (extracts spliced CDS; `--cds` and `--fasta`/`--gff` on the same side are mutually exclusive). Side-2 defaults: `--cds2` defaults to `--cds` unless `--fasta2`/`--gff2` given; omit all `*2` options for self mode.

```bash
# Self Ks from pre-extracted gene-keyed CDS FASTA
pancake ks --cds Sp1.cds.fa --coll Sp1__Sp1.coll --out Sp1.self.ks.tsv -t 4

# Cross Ks from genome + GFF extraction on both sides
pancake ks --fasta Sp1.fasta --gff Sp1.gff3 \
  --fasta2 Sp2.fasta --gff2 Sp2.gff3 \
  --coll Sp1__Sp2.coll --out Sp1_Sp2.ks.tsv -t 4
```

Output columns (verified): `id1`, `id2`, `ka_NG86`, `ks_NG86`, `codons`, `syn_sites`, `non_sites`, `syn_diffs`, `non_diffs`, `block`, `note`.

Interpretation limits:

- Formula is Nei-Gojobori (1986): `d = -3/4 ln(1 - 4/3 p)`. When substitution proportion `p >= 0.75`, the estimate saturates and is written as `NaN` with a `note` rather than infinity.
- Codon gaps and stop codons are removed pairwise; minimum `--min-codons` applies after removal.
- NG86 is a pairwise counting distance without a fitted confidence interval. Use peak distributions across many pairs, not single pairwise Ks values, to order WGD epochs.

### `pancake viz ks` — Ks histogram and peak modes

`kind` positional argument is `ks`. `--ks LABEL=PATH` is repeatable (labels keep literal text). Default column is `ks_NG86`, `--bins 100`, range `--min-ks 0.001` to `--max-ks 10.0` (log10 scale unless `--linear` passed), `--peaks 1` per label with `--peak-prominence 0.05`, `--dpi 200`, default size `7.0 x 4.5` in.

```bash
pancake viz ks \
  --ks Vitis=Vitis.ks.tsv --ks Grape_baseline=Other.ks.tsv \
  --out work/ks_peaks.png \
  --summary work/ks_peaks.summary.tsv \
  --peaks 1 --dpi 200
```

The annotated peaks are **histogram modes on `log10(Ks)`** (not fitted mixture components). The optional `--summary` TSV records the bin, raw Ks, and height behind each call.

## `pancake provenance`

Positional argument: `manifest` path. Flag: `--verify` (re-check input/output SHA-256 digests).

| Exit code | Meaning |
| --- | --- |
| `0` | Manifest printed cleanly; with `--verify`, all recorded digests matched (`verification: OK`) |
| `1` | With `--verify`, at least one recorded input/output was missing or mismatched (`verification: FAILED`, offending paths listed) |
| `2` | Manifest file could not be read/parsed as JSON or is not a JSON object |

Path resolution inside `verify_run_manifest`: entries that are relative paths in `inputs`, `output_files`, or dict-valued `outputs` are resolved **against `manifest` parent directory** (not your shell CWD). See [Troubleshooting](Troubleshooting.md) for why absolute paths on input commands prevent false missing-file failures.
