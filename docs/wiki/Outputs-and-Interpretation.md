# Outputs and Interpretation

This page documents the actual files written by the current mainline and how to read their statuses, confidence scales, and biological meaning.

## Manifests and Provenance

A frequent source of confusion is assuming every subcommand writes `run_manifest.json`. **Only two subcommands write standard schema-2 run manifests (`MANIFEST_SCHEMA_VERSION = 2`):**

| Producer | Manifest path | Verified contents |
| --- | --- | --- |
| `pancake multigenome` | `<out>/run_manifest.json` | `run_id`, `command`, parameters, `inputs` (path/SHA-256/bytes for BEDs, `.coll`, `.blockinfo`, optional CDS), `outputs`/`output_files` (paths relative to `<out>`, SHA-256, bytes), `pair_graph_audit`, `block_filter` audit, `column_model` audit, git commit/dirty/diff digest, Python/dependency runtime |
| `pancake evidence` | `<out-prefix>.manifest.json` | `run_id`, `command="pancake evidence"`, parameters, `argv`, `cwd`, input SHA-256s, `output_files` metadata, `seeds` provenance |

Commands that **do not** write a schema-2 run manifest:

- `kar-bridge` and `report evolution` — their provenance lives inside `karyotype_evolution.json` (`run_id`, `meta.upstream_run_id`, and `meta.input_provenance`).
- `pancake diamond --manifest` — writes a DIAMOND **runner summary** (`input_fasta_sha256`, pair counts, batch timings) and maintains `.diamond_cache_manifest.json` for alignment caching. Running `pancake provenance --verify` on `diamond_summary.json` is meaningless as a full output check because its `inputs`/`output_files` sections are absent.
- `coll`, `ks`, `sim`, `mockblast` — do not write schema-2 manifests. Their inputs/outputs are recorded indirectly once consumed by `multigenome` (for BEDs and `.coll`/`.blockinfo`) and inside `karyotype_evolution.json` `meta.input_provenance` (for `tree`, `ploidy`, `evidence`, and `spanning` directories).

### Linkage Between Reconstruction and Upstream Model

Inside `karyotype_evolution.json`:

- Top-level `run_id` is the reconstruction result's own run identifier.
- `meta.upstream_run_id` equals `run_manifest.json`'s `run_id` from the `multigenome` directory it consumed. You can assert equality programmatically to confirm a downstream result belongs to a specific verified upstream run.

### Why `provenance --verify` Sometimes Says `inputs: missing ...` When Files Exist

`verify_run_manifest` resolves relative paths against `manifest.parent` (`path.resolve().parent` in the CLI), **not against your current working directory**. Outputs of `multigenome` are recorded relative to `<out>` (so they resolve correctly). Input paths are recorded exactly as passed to `multigenome`:

- If you ran `pancake multigenome --beds-dir work/beds --coll-dir work/coll ...` with relative strings, `run_manifest.json` records `work/beds/Sp1.bed` and `provenance --verify work/multigenome/run_manifest.json` looks for `work/multigenome/work/beds/Sp1.bed` -> false failure.
- If you pass absolute paths (`--beds-dir "$PWD/work/beds"`, as our manuals do via `BASE="$PWD/work"`), inputs are recorded as absolute paths and `--verify` passes from any directory. The same applies to `evidence` input FASTA/BED and `--out-prefix` paths.

When `--verify` succeeds, it prints `verification: OK (N inputs, M outputs matched)` and exits `0`; on mismatch or missing file it exits `1`.

## Multigenome Output Files (`pancake multigenome --out DIR`)

Verified contents of a standard `multigenome` run directory (non-gzipped run):

| File / directory | Role |
| --- | --- |
| `run_manifest.json` | Schema-2 provenance manifest and audit record |
| `atlas_meta.json` | Summary metadata used by atlas/reporting: resolved strategy, pair count, active/total block counts, atom family count, parameters (`block_filter`, `min_block_density`, `scale`, `cut_rule`, `isolate_basal_outgroups`, `pair_strategy`, `use_ks`), wall time, peak RSS, resolved BED/tree/ploidy paths |
| `atoms.tsv` | Backbone atom instances (block membership and placement in column order) |
| `columns.tsv` | Weighted column model profiles (multi-genome syntenic columns and copy counts) |
| `backbone.json` | Backbone segmentation audit (cuts, junctions, convergence) |
| `sequences.json`, `plain_sequences.json`, `full_sequences.json` | Atom sequences per genome across channels (`sequences.json` mirrors the primary sequence export; `plain` and `full` channels separate backbone backbone-cleaned vs. full membership views) |
| `copy_slots.tsv` | Copy-slot phasing table (WGD homoeolog slots; `status` and `unknown_reason` explicit when unresolved) |
| `refined_boundaries.tsv` | Refined atom boundary positions where refined |
| `overlays.tsv` | Demoted/overlaid runs not cleanly absorbed into backbone trunks (with reasons such as `minority_short_run`) |
| `empty_spans.tsv` | Adaptive empty-span subspan audit entries |
| `hierarchical_blocks.json`, `hierarchical_blocks.tsv` | Tree-indexed hierarchical block summaries per node (instance/block counts and closure fractions) |
| `conflicts.json` | Column-model / profile conflicts summary |
| `channels_manifest.json` | Metadata describing `plain` vs. `full` export channels |
| `adjacency_plain/` | Signed-extremity adjacency export directory (enabled by default via `--export-adjacency`) |

Inside `adjacency_plain/`, files are `adjacency_export.json`, `extremity_transitions.tsv`, `junctions.tsv`, `micro_inversions.tsv`, and `segments.tsv`.

`kar-bridge` / `report evolution` reads `run_manifest.json` and these model exports from `--run-dir`; always point them at a finished `multigenome` run directory rather than copying isolated files.

## Ancestral Output Files

Verified file set from a `contiguous` run with sequence evidence loaded:

| File | Present when | Columns / structure |
| --- | --- | --- |
| `karyotype_evolution.json` | Always | Full node CARs, branch events, color frames, `run_id`, and `meta` audits (detailed below) |
| `multigenome.ancestors_by_node.tsv` | Always | Header: `ancestor_node`, `chr_or_fragment_id`, `family_id`, `copy_index`, `coordinate_system`, `status`, `ploidy_multiple`. Emits constituent MSU/atom families per node chromosome (`coordinate_system=family_order`, `status=present`, `copy_index` = occurrence index of that family within that chromosome, `ploidy_multiple` = node `multiplicity`) |
| `multigenome.events_by_branch.tsv` | Always | Header: `parent_node`, `child_node`, `type`, `families`, `detail`. Compact branch summary events (`families` pipe-separated IDs, e.g. `B02|B03`; `type` summary labels such as `fusion`, `fission`, `family_loss` — see WGD fields in JSON as well) |
| `msu_map.tsv` | Always | `msu_id`, `color_key`, `n_families`, `ref_columns`, `median_gene_span`, `signature` (JSON genome->chromosome map), `atom_ids` (JSON list), plus `evidence_class`, `n_ref_genomes`, `n_ref_clades` when extended evidence fields are present |
| `adjacency_conflicts.tsv` | Contiguous route or non-empty conflicts | `node`, `status`, `reason`, `adjacency`, `accepted_alternatives`, `candidate_alternatives`, `family`, `observed_copies`, `wgd_scope`. JSON-encoded alternative lists preserve candidate histories rather than forcing one closure |
| `sequence_evidence_audit.tsv` | When `meta.sequence_evidence_input == "loaded"` | `parent`, `child`, `kind`, `detection_mode`, `blocks`, `directed_edges`, `mechanism_hint`, `its_scar`, `its_head_to_head`, `its_max_units`, `centromere_proximity`, `donor_centromere`, `telomere_ends_consumed`, `telomere_healing`, `supporting_genomes` |
| `subgenome_phasing.tsv` | When subgenome phasing produced records | Includes `genome`, `chromosome`, `copy_id`, `parent_genome`, `phasing_mode`, `status`, `unknown_reason`, `confidence`, `confidence_scale` (`uncalibrated_relative`), `copy_slot_id`, `copy_slot_ids`, `reference_genomes`, `support_metrics` |
| `skeleton_km.tsv` | When hierarchical skeleton metadata with `leaf_segments` exists | `genome`, `chromosome`, `block_id`, `start_order`, `end_order`, `orientation`, `coordinate_system` (`gene_order`) |

### Note on `msu_map.tsv` and `ancestors_by_node.tsv` Names

The filenames retain `msu_map` and the `multigenome.` prefix for historical schema compatibility even when `--skeleton contiguous` is used. Check `meta.skeleton_mode` or `meta.route` in `karyotype_evolution.json` (both report the actual route, e.g. `contiguous`) to know which algorithm produced the CARs.

## `karyotype_evolution.json` Structure

Top-level keys:

```text
run_id, dataset, root, tree_newick, nodes, branches, msus,
color_frame_label, color_frame_node, color_keys, key_colors, color_frames, color_frame_palettes,
meta, unused_annotations
```

### `nodes` (dictionary keyed by `node_id`)

`root` gives the root node ID to look up in `nodes`. Each node record contains:

- `node_id`, `label`, `parent`, `kind` (leaf/internal/root kind info), `phase`, `step_label`
- `n_chromosomes` (number of CAR/chromosome objects in `chromosomes`), `n_msus`, `n_adjacencies`, `n_ambiguous`, `n_adjacency_conflicts`
- `n_monocentric`, `n_acentric_fragments`, `n_telomere_capped_ends`
- `multiplicity` (ploidy/copy multiplicity at the node)
- `chromosomes`: list of CAR objects. Each CAR has:
  - `chr_id`, `role`, `msu_order` (ordered MSU/atom block IDs), `total_span`, `n_columns` inside each block
  - `blocks`: list of placed block intervals with `msu_id`, `start`, `end`, `n_columns`, `orientation` (`+`/`-`), `color_key`, `status`, `unknown_reason`, and copy-phasing fields (`copy_id`, `copy_slot_id`, `parent_genome`, `copy_phasing_mode`, `copy_confidence`)
  - `centromere_status` (for example `dicentric_candidate`, `monocentric`, or unknown/unassessed labels), `n_centromere_loci`, `centromere_msus`, `telomere_left`, `telomere_right`
  - `copy_id` (`unknown` when unphased), `copy_confidence` (nullable), `copy_phasing_mode`, `copy_slot_id`, `parent_genome`, `highlight`
- `ordering_status` (e.g. how well local block order is resolved), `applied_fusions`, `changed_msus`

Coordinate intervals on `blocks` (`start`, `end`) refer to atom/block order positions within the CAR rather than physical bp positions; `coordinate_system` on exported tables states the coordinate convention explicitly.

### `branches` (list)

Each branch record contains:

- `parent`, `child` (node IDs), `summary_label`, `coupled_summary_label`
- `has_wgd` and `wgd_detail`: WGD indication and WGD detail for the branch (do not rely on `events_by_branch.tsv` alone to find WGD — inspect `has_wgd` / `wgd_detail` and `meta`)
- `intermediate_ids` (branch-intermediate state IDs when intermediates are included), `n_family_losses`, `n_fissions`, `n_fusions`, `ambiguous_characters`
- `events`: compact summary list of `{kind, families, detail, evidence, coupled_kind}` entries
- `coupled_events`: fine-grained mechanism candidate objects with `kind`, `broken` / `broken_directed`, `gained` / `gained_directed`, and `evidence`. Observed mechanism `kind` values in code include:
  - Fusion classes: `eej` (end-to-end joining), `fusion`, `ncf` (nested chromosome fusion — check `detection_mode` / `mechanism_hint` where present to distinguish physical-flanking vs graph-topology support), `rct` (reciprocal translocation / reciprocal tail-swap type)
  - Break classes: `fission`, `fission_intra_block`, `excision`
  - Rearrangement classes: `translocation`, `inversion`, `inversion_terminal`, `inversion_2break`, `inversion_satellite`, `inversion_ambiguous`
- `evidence` inside events/coupled events carries structured cross-support such as `its_scar` (`present`/`absent`/`unknown` where applicable), `its_head_to_head` (boolean), `its_max_units`, `centromere_proximity`, `telomere_ends_consumed`, `telomere_healing`, `donor_centromere`, `mechanism_hint`, and `genomes` (supporting genomes).

### Reading `meta` Audit Blocks

Useful `meta` fields to check before quoting results:

| Key | What to look for |
| --- | --- |
| `route`, `skeleton_mode`, `skeleton` | Confirm `contiguous` route was used (unless deliberately comparing legacy) |
| `config` | Exact `KaryotypeConfig` parameters used (`min_block_columns`, `min_locus_columns`, `block_atom_order`, CLSB/satellite flags, etc.) |
| `tree_status`, `ploidy_status`, `ploidy_scope` | How tree and ploidy priors were resolved |
| `basal_outgroups`, `ref_genomes`, `ref_genome_selection` | Which genomes were isolated as basal outgroups or selected as reference genomes for order projection |
| `sequence_evidence_input` | `loaded` vs. not-loaded status; check `sequence_evidence_summary.compatible_genomes` and `sequence_evidence_summary.skipped_genomes` (`missing_evidence`, `missing_bed`, `assembly_mismatch`) |
| `sequence_evidence_summary` | Evidence cross-support totals (`fusions_its_corroborated`, `eej_its_supported`, `fissions_centric_supported`, etc.), `certified_derived_eej_joins`, and `background_null` permutation audit |
| `input_provenance` | SHA-256 input summaries for `tree`, `ploidy`, `evidence`, and `spanning` directories |
| `clsb_audit`, `split_audit`, `atom_retention`, `local_order_audit` | Condensation/splitting, atom retention, and local atom-ordering audit statistics |
| `adjacency_graph`, `adjacency_mode` | Adjacency graph and mode metadata (per-node conflict counts appear in `nodes[*].n_adjacency_conflicts` and `adjacency_conflicts.tsv`) |

## Interpreting Evidence Calibration and Confidence

### Background Permutation Calibration

When sequence evidence is loaded, PANCAKE computes a `background_null` summary (observed default `n_permutations: 200`, `permutation_seed` from `--evidence-permutation-seed` default `0`):

- It compares observed non-breakpoint sequence-evidence junction counts against random background placements to compute `fold_enrichment`, `empirical_p_value`, and Benjamini-Hochberg `fdr` per candidate join (`per_join_calibration`).
- The certification threshold is FDR `<= 0.05` (`certification_fdr_threshold`). `--sequence-evidence-tiebreak` only uses certified derived EEJ joins (`certified_derived_eej_joins`) to polarize exact D1 `fission|eej` Sankoff ties. Unpolarized ties stay ambiguous.

### Confidence Fields Are Relative Scores

Fields named `type_confidence`, `junction_confidence`, `branch_confidence`, or copy `confidence` carry scale label **`uncalibrated_relative`**. They are relative heuristic scores, **not calibrated posterior probabilities** — do not multiply them across branches or convert them directly into probability claims.

## Hard Interpretation Rules

1. **`absent` ≠ `unknown`:**
   - A telomere array at a chromosome end is `absent` only when physical chromosome termini are asserted (`--assembly-level chromosome` or `complete_genome`) and the terminus was actually scanned (no terminal N-gap). Otherwise it is `unknown`.
   - Missing ITS, missing centromeric satellite, or missing assembly files is never evidence of biological absence. In event evidence summaries, `unknown` means no evaluated evidence and is not a counter-vote.
2. **CAR count ≠ biological chromosome count by fiat:**
   - `n_chromosomes` / `n_car` counts reconstructed contiguous ancestral regions in the reported frame (including monocentric fragments depending on route configuration). Weakly supported fragments are allowed to stay separate rather than being merged to hit a literature target number.
3. **No forced closure (Hard Rule #7):**
   - Exact Sankoff ties, unpolarized root splits (for example a symmetric unrooted tree without an outgroup), or competing adjacency states are reported via `ambiguous_characters`, `n_ambiguous`, `adjacency_conflicts.tsv`, or alternative candidate sets. Reporting ties honestly is a feature, not a failure of the pipeline.
4. **Truth-channel isolation (Hard Rule #1):**
   - Reconstruction never reads `sim` `truth/` directories. When you compute accuracy on simulated data, do so through `pancake.evaluate` or the benchmark script so the separation is enforced.

## Biological and Information-Theoretic Boundaries

Document these limits alongside results, especially in comparative papers:

- **Tree-like evolution with branch-length-independent parsimony:** branch reconstruction uses unweighted Dollo/Sankoff parsimony on rooted (possibly polytomous) species trees without branch-length-weighted likelihood. It does not model reticulate evolution or homoploid hybrid speciation (for example a hybrid lineage such as *Helianthus anomalus* violates strict tree assumptions).
- **Linear autosomal chromosomes:** the model assumes linear chromosomes and does not specially model degenerating heteromorphic sex chromosomes (X/Y, Z/W) or holocentric chromosome kinetics.
- **Root polarization needs outgroup contrast (H1):** without a retained outgroup contrast, mirror-image polarization of a root split can be unidentifiable. Repeated breakpoint reuse where diagnostic traces are overwritten can make distinct event histories indistinguishable, yielding equivalent alternative histories or intervals rather than a unique history.
- **Subgenome `copy_id` needs parental or ancestral anchors (H2):** without diploid parental genomes or an ancestral model, `copy_id` cannot always be uniquely named from extant polyploid collinearity alone (for example a specific *Brassica napus* ancestral copy label may remain `0` or `unknown` depending on reference availability). Do not interpret numeric `copy_id` labels as biological homeolog clade names without checking `parent_genome` and `phasing_mode`.
- **Ks is an auxiliary epoch signal, not a universal clock (H3):** Ks distributions separate distinct WGD waves only when peaks are well separated; overlapping Ks ranges (e.g. two consecutive WGDs with overlapping Ks intervals) require gene-tree evidence, and NG86 pairwise estimates saturate at high divergence (`p >= 0.75` -> `NaN`). Ks histogram modes are not fitted mixture posteriors.
- **Unidentifiable micro-rearrangements (H4 / H1 geometry):** certain symmetric or reciprocal swaps (such as equal-copy equal-split RCTs or perfectly palindromic mid-centromere inversions) are invisible at block resolution. Local 1–4 gene shifts overlap local mapping noise and cannot be confidently called from undirected boundary statistics alone.
