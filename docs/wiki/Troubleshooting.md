# Troubleshooting

Symptom-first guide to common PANCAKE CLI failures and unexpected outputs. Every error message and cause below is taken from current code paths or reproduced in CLI runs.

## Quick Diagnostic Checklist

Before reading individual sections, check these five invariants — they resolve the majority of issues:

1. Are BED `gene_id` values the **same namespace** as alignment query/subject IDs (protein FASTA headers)?
2. Are all `tree.nwk` leaf labels **identical** to BED genome labels, with no `__` or `/` inside any genome label?
3. Are `.coll` files named `{A}__{B}.coll` (or reversed for cross pairs) and present for **every** pair passed to `multigenome --pairs`?
4. Were inputs to `multigenome` / `evidence` passed as **absolute paths** (`$BASE/...`) so `provenance --verify` does not misresolve relative paths?
5. Did `evidence` run with `--label "$sp"` and `--out-prefix "<evidence_dir>/${sp}"` for every genome?

## Error: `RuntimeError: no usable BLAST rows in ...`

**Where it happens:** `pancake coll` in **self mode** (no `--bed2`/`--gff2`) on a genome with zero non-identity paralog alignments — typical for clean synthetic diploid genomes (`pancake sim` diploid leaves), or a mis-filtered DIAMOND file.

**Cause:** Self mode sets `exclude_self=True` in `blast_from_tsv`, removing every hit where `gene1 == gene2`. If the remaining alignment table has zero rows, `blast_from_tsv` raises `no usable BLAST rows` (or `coll` finds no usable blocks after filtering).

**Fix:**

- If running a planned batch of self pairs, catch the non-zero exit, delete partial `<prefix>.coll` / `<prefix>.blockinfo` files, and exclude that pair from `pairs.coll.tsv` (see the `if pancake coll ...; then ... else ... fi` pattern in the [Quickstart](Quickstart-Closed-Loop.md#complete-verified-script) and [Real-Panel Pipeline](Real-Panel-Pipeline.md#step-3-pairwise-collinearity-pancake-coll)).
- If **all** cross pairs fail with this error on real data, it is not a diploid-simulation quirk: check that `--blast-file` is non-empty 12-column TSV and that its IDs overlap the BED `gene_id` column.
- Do **not** work around empty self-paralog hits by passing `--bed2` with the same genome path just to bypass `exclude_self=True` — that allows identity diagonal blocks and spurious self-synteny signals.

## Error: `missing .coll file for pair ('A', 'B') in ...` or `no matching .coll files found`

**Where it happens:** `pancake multigenome`.

**Cause:**

- You passed `--pairs` (e.g. `work/pairs.tsv` from `pancake pairs`) and `multigenome` set `strict_pairs=True`. Any pair in that file without a matching `.coll` aborts the run.
- Or `.coll` files are named with a separator other than double underscore (`_` or `.` instead of `{A}__{B}.coll`), or `--beds-dir` stems differ from the `{A}`/`{B}` parts of the `.coll` filename stems.

**Fix:**

- Filter the pair list to produced `.coll` files (`pairs.coll.tsv`) as shown in [Real-Panel Pipeline Step 3](Real-Panel-Pipeline.md#reconcile-produced-pairs-before-multigenome).
- Or omit `--pairs` to let `multigenome` auto-discover available `{a}__{b}.coll` files from combinations `A <= B` (it also checks `{b}__{a}.coll` for cross pairs).
- Ensure BED filenames `<genome>.bed` match genome labels in `pairs.tsv` exactly (including case and leading zeros).

## Error: `pancake provenance --verify ...` Fails `inputs: missing ...` Even Though Inputs Exist

**Where it happens:** Checking `multigenome/run_manifest.json` or `evidence/<sp>.manifest.json`.

**Cause:** Paths inside the manifest were recorded as relative strings (for example `beds/Sp1.bed` or `evidence/Sp1.telomeres.bed`), and `verify_run_manifest` resolves relative paths against **the manifest file's parent directory**, not your shell's current directory.

**Fix:**

- Run input/output-producing commands with **absolute paths** (`export BASE="$PWD/work"`, then `--beds-dir "$BASE/beds"`, `--out-prefix "$BASE/evidence/${sp}"`, etc.) and re-run those stages so their manifests record absolute paths. Verification then works from any working directory.
- Use `pancake provenance <manifest>` **without** `--verify` if you only want to print a manifest's recorded parameters and summaries without touching the filesystem.
- Exit codes: `0` = OK, `1` = SHA-256 mismatch or recorded file missing, `2` = manifest file unreadable or not a JSON object.

## Error: `provenance` Cannot Read `ancestral/run_manifest.json`

**Where it happens:** Running `pancake provenance --verify work/ancestral/run_manifest.json` after `kar-bridge` or `report evolution --ancestral-out`.

**Cause:** `kar-bridge` and `report evolution` do not write `run_manifest.json` (this was a mistake in an older SOP).

**Fix:**

- Verify the upstream multigenome manifest: `pancake provenance --verify work/multigenome/run_manifest.json`.
- Verify evidence manifests: `pancake provenance --verify work/evidence/<sp>.manifest.json`.
- Confirm reconstruction linkage via `karyotype_evolution.json`: check `meta.upstream_run_id` equals the multigenome manifest `run_id`, and inspect `meta.input_provenance` for SHA-256 summaries of tree/ploidy/evidence/spanning inputs.

## Sequence Evidence Is Not Used (`sequence_evidence_input` Not `loaded`, or Genome Skipped)

**Where it happens:** `kar-bridge` or `report evolution` runs fine, but `sequence_evidence_audit.tsv` is missing, or `sequence_evidence_summary` shows genomes under `skipped_genomes` with reasons `missing_evidence`, `missing_bed`, or `assembly_mismatch`.

**Cause and fixes by reason:**

| `skipped_genomes` reason | Cause | Fix |
| --- | --- | --- |
| `missing_evidence` | `<evidence-dir>/<sp>.assembly_qc.tsv` not found — usually because `--label` was omitted (default `"genome"`) or `--out-prefix` used a different stem than `<evidence-dir>/<sp>` | Re-run `pancake evidence` with `--label "$sp" --out-prefix "$BASE/evidence/${sp}"`, or pass the correct `--evidence-dir` containing `<sp>.*` files |
| `missing_bed` | `<bed-dir>/<sp>.bed` not found for that species (`--bed-dir` missing and auto-discovery didn't find it, or BED filename differs from genome label) | Pass `--bed-dir "$BASE/beds"` explicitly and ensure `<sp>.bed` matches the exact tree/BED genome label |
| `assembly_mismatch` | Chromosome IDs in `<sp>.assembly_qc.tsv` cannot be mapped cleanly to `<sp>.bed` `chr` labels (e.g. FASTA uses `NC_...` accessions while BED uses `1`, `2`, and normalized number crosswalk failed due to collisions or length mismatches) | Re-run `evidence` with `--chr-map <map.tsv>` (or NCBI `assembly_report.txt`), which pre-maps QC chromosome IDs to BED labels at load time; or place `<evidence-dir>/<sp>.chr_map.tsv` / `<sp>.assembly_report.txt` next to evidence tables so downstream sidecar mapping finds them |

Also check `sequence_evidence_summary.compatible_genomes` to confirm all intended genomes were loaded before quoting evidence corroboration counts (`fusions_its_corroborated`, etc.).

## BED and Protein IDs Do Not Overlap (`bed_from_gff` Fallback Surprises or Empty Blocks)

**Symptoms:**

- Cross `coll` produces very few blocks or `align_blast_sides` reports incompatible side orientation.
- `pancake ks` says `coll files contain no anchor pairs` or finds no CDS sequences for IDs (`KS` source IDs not found).
- `coll --gff` chose CDS `protein_id` IDs when you expected gene IDs (or vice versa).

**Cause:** GFF files carry multiple identifier namespaces in parallel:

- `mRNA` `ID=` is often a transcript ID (`XM_...` or `transcript_...`).
- `CDS` `protein_id=` is a protein accession (`XP_...`), which is what `blastp` echoes when protein FASTA headers are `XP_...`.
- Gene IDs (`gene` `ID` or `Parent=...`) may be numeric (`LOC...` or bare integers).

`bed_from_gff` tries `mRNA` `ID` first and only falls back to `CDS` `protein_id`/`Name` if `reference_ids` (from `--blast-file` in `coll --gff` mode) is provided and disjoint. When you pre-build BEDs offline with plain `bed_from_gff(gff)` (no `reference_ids`), it **stops at the first non-empty mapping** (`mRNA` `ID`), which can mismatch protein-accession DIAMOND tables.

**Fix:**

1. Standardize one gene ID namespace across BED `gene_id` and protein FASTA headers.
2. Run the overlap check in [Inputs and Conventions](Inputs-and-Conventions.md#critical-pre-flight-check-bed-and-protein-id-overlap) (target >=50% of BED genes overlapping protein IDs; ideally near 100% for well-annotated assemblies).
3. If you use `coll --gff` directly, passing `--blast-file` lets overlap-driven fallback pick `CDS protein_id` automatically when mRNA `ID` is disjoint from DIAMOND IDs.
4. If BED was generated via a bare `pd.read_csv` earlier and labels like `"01"` became `1` or `"NA"` became `NaN`, regenerate BEDs with `bed_from_gff` + `to_csv` or read via `pancake.coll.io.read_bed` (never bare `pd.read_csv` on labeled tables).

## Blind WGD Detection Under-Reports Because Self Pairs Were Dropped

**Symptoms:** Blind run (no `ploidy.tsv`) finds fewer WGD branches or lower polyploid copy structure than expected; `run_manifest.json` `pair_graph_audit.n_self_pairs` is `0` or small.

**Cause:**

- `pairs --strategy auto` chooses `no_scaff_noself` for `N<=12` and drops self pairs for any genome whose `genome_copies` is `1` — and when no `--ploidy`/`--wgd-genome` is given, `_resolve_wgd_copies` sets **all** genomes to `1`. Even `clade_hub` for `N>12` protects only known polyploid self pairs via `keep_polyploid_self`.
- Additionally, `multigenome` uses `genome_copies` from `_resolve_wgd_copies` (which defaults to 1 per genome when `--wgd-genome` passed without higher copy info, or `None` when omitted). Copy quotas and self-collinearity evidence depend on having self blocks and multi-copy columns available.

**Fix:**

- Supply known ploidy priors via `--ploidy` or `--wgd-genome` when you have literature support (documented as prior-informed runs).
- For blind runs, include self pairs in your pair plan (`pairs --strategy full` on small panels, or augment sparse pair lists with self pairs for candidate genomes), run self `coll` in self mode, and keep the resulting self `.coll` files in `coll_dir` / `pairs.coll.tsv`. Note `multigenome --pair-strategy auto` classifies exact all-cross+self as `all_pairs` (`require_self=True`) and all-cross-only as `all_pairs` (`require_self=False`).

## Sparse Pairing Graph Audit Fails or `clade_hub` Errors Without Tree

- **`clade_hub` requires `--tree`:** passing `--strategy clade_hub` without `--tree` raises `ValueError: clade_hub strategy requires tree_newick`. Supply `--tree` or use `no_scaff_noself` / `full` / `tree_free_hub_knn`.
- **Tree-free `tree_free_hub_knn` star looks too sparse:** Stage 1 intentionally outputs a hub-star plan (`stage=stage1_hub_screen`, `stage1_pairs` count ~`N-1` + known polyploid self). Running `multigenome` directly on Stage 1 yields a hub-star sparse model. Complete Stage 2 with `pancake pairs --stage2-coll-dir <stage1_coll_dir> ...` first (see [Real-Panel Pipeline](Real-Panel-Pipeline.md#two-stage-tree-free-pairing-tree_free_hub_knn)).
- **`pancake pairs --audit-pairs` exits `1`:** the pair graph audit failed (`is_valid` false), e.g. disconnected components across genomes. Inspect stderr warnings such as `disconnected_pair_graph` or `spanning_coverage_warning`. Add bridging pairs (or adjust `--local-k`, `--span-reps`, or use `full` for small panels) until the graph is connected and stem outgroup spanning coverage is adequate.
- **Outgroup spanning coverage warning:** `spanning_coverage_warning: stem outgroup ... recovery_viable: false` means the outgroup lacks edges into enough sister reference clades for strict spanning recovery (`--outgroup-recovery`) to be viable. Keep `--outgroup-recovery` off (default) or add outgroup×sister pairs rather than forcing recovery.

## `multigenome` Rejects Ks / CDS Combinations

- `ValueError: Ks inputs require use_ks=True`: you passed `--cds-dir` or `--cds` together with explicit `--no-use-ks`. Either drop `--cds-dir` or remove `--no-use-ks` (default `--use-ks` auto-enables Ks when CDS inputs are present).
- `--cds` files are keyed by gene IDs matching BED `gene_id` and `.coll` anchor gene IDs. Make sure CDS FASTA headers use the same ID namespace as `.coll` (and check minimum length; `pancake ks` itself uses `--min-codons 30` and marks saturated `p >= 0.75` values `NaN`).

## `coll` Rejects Flag Combinations (`--fdr`, `--calibrate`, `--coverage-report`)

`SystemExit` messages from `coll` are deliberate guards:

- `--fdr`, `--calibrate`, `--continuous-scoring`, `--tandem-window` only work on `--impl power3`.
- `--coverage-report`, `--depth-report`, `--gfa-export`, `--transposed-report` do not work on `--impl sun` (`--tandem-length` also rejected on `sun` because `sun` writes no `.blockinfo`).
- `--coverage-report` cannot be combined with `--calibrate` (calibration has no single run to summarize coverage on).
- `--transposed-report` only works in self mode (no `--gff2`/`--bed2`) and not with `--calibrate`.

## Ks / Ks-Histogram Oddities

- **Saturated `NaN` Ks values in `ks_NG86`:** expected for diverged homologs where synonymous difference `p >= 0.75` — NG86 is undefined in log space there. `note` records the saturation reason. Do not replace these with `0` or drop them silently when computing distributions without stating your rule.
- **Missing pairs in `ks` output:** `--min-codons` (default `30`) filters out short alignments after pairwise gap/stop removal (keeps counts, writes `NaN`). Check that CDS extraction used the same GFF coordinates as the genome FASTA.
- **Peak arrows on `pancake viz ks` disagree with a previous run:** arrows mark histogram modes on `log10(Ks)`, which depend on `--bins`, `--min-ks`, `--max-ks`, and `--peak-prominence`. Keep binning parameters fixed when comparing runs, and read the `--summary` TSV for exact bin positions.

## `python -m pancake.evaluate.contiguous_sim` Produces No Output

That module has no `__main__` entry point, so running it with `python -m` imports the module and exits `0` silently. Use instead:

```bash
.venv/bin/python benchmarks/scripts/closed_loop_sim.py \
  --work-dir work/closed_loop_work \
  --report work/closed_loop_report.json
```

Or call `evaluate_contiguous_scenario` / `run_benchmark_suite` from Python as shown in [Simulation and Evaluation](Simulation-and-Evaluation.md).

## Old Docs Commands Fail with `invalid choice: 'family'` or `'adjacency'`

The CLI subcommands `pancake family` and `pancake adjacency` were retired during pipeline simplification. Replace old family/adjacency pipelines with the current mainline in [Real-Panel Pipeline](Real-Panel-Pipeline.md): `pairs -> diamond -> coll -> multigenome -> (evidence) -> kar-bridge` or `report evolution`.

## `sim` `--force-wgd` Branch Did Not Produce Expected Copy Count or Tree Label Mismatch

- Verify node names in the tree that `sim` wrote (simulator inserts intermediate `PreWGD` nodes such as `Sp2_preWGD` and root labels depending on which nodes had WGDs — inspect the written `tree.nwk` rather than assuming leaf count equals initial species count).
- If you included the simulator's separate `Outgroup` genome files in `beds/` but passed the unmodified `sim/tree.nwk` (which lacks `Outgroup` as a leaf), tree/panel leaf matching breaks. Either build a combined panel Newick including `Outgroup` (see [Simulation and Evaluation](Simulation-and-Evaluation.md#combining-treenwk-and-outgroup-when-doing-manual-runs)) or simulate with `--no-outgroup`.
