<!-- GitHub Wiki source. Maintained in docs/wiki/ in the main repository.
     All *.md files in this directory are standalone Wiki pages: copy the contents
     of this folder into the repository's wiki repository (or paste pages one by one). -->

# PANCAKE Operations Manual

**PANCAKE** (PAN-Chromosome Ancestor Karyotype Engine) reconstructs ancestral chromosome karyotypes at the nodes of a rooted species tree from collinear blocks across extant genomes, then infers branch-level karyotype evolution events on a single evidence-layered pipeline.

This manual is written for current mainline usage and checked against the live CLI parser and end-to-end runs. It replaces older workflow notes where those refer to retired routes or outdated file names.

## Current Mainline vs. Retired Routes

The supported reconstruction mainline is:

```text
protein FASTA + simplified BED + rooted Newick tree (+ optional ploidy.tsv)
    -> pancake pairs            (pair topology planning / sparse graph audit)
    -> pancake diamond          (target-batched protein homology -> {A}__{B}.tsv)
    -> pancake coll             (pairwise collinearity: .coll + .blockinfo)
    -> pancake multigenome      (weighted ColumnModel -> backbone -> atoms + adjacency_plain/)
    -> [optional] pancake evidence on assemblies (telomere / ITS / satellite + QC tables)
    -> pancake kar-bridge       (contiguous CARs, branch events, JSON + TSV)
       or pancake report evolution (+ interactive offline HTML)
    -> pancake report atlas / filmstrip and pancake provenance
```

Two important points prevent confusion with historical documentation:

- **Default and only recommended reconstruction route:** `--skeleton contiguous` (the default on both `kar-bridge` and `report evolution`) combined with multigenome `backbone` atomization. Legacy `--skeleton msu` and `--skeleton hierarchical` remain selectable for historical comparisons, not for new production runs.
- **Retired top-level commands:** older documents mention `pancake family` and `pancake adjacency` as pipeline stages. Those CLI subcommands no longer exist. The active subcommands are exactly:
  `coll`, `ks`, `kar-bridge`, `report` (`atlas`, `evolution`, `filmstrip`), `viz` (`ks`), `sim`, `mockblast`, `evidence`, `provenance`, `pairs`, `diamond`, and `multigenome`.

## Manual Map

All page links below are ordinary relative Markdown links, so they work both inside a GitHub Wiki repository and when browsing `docs/wiki/` in the main repository. Source-code locations in backticks (for example `pancake/cli.py`) refer to paths inside the main code repository.

| Page | What it covers |
| --- | --- |
| [Installation and Runtime](Installation-and-Runtime.md) | Python/build requirements, external binaries, editable vs. wheel installs, thread and verbosity settings, installation checks |
| [Inputs and Conventions](Inputs-and-Conventions.md) | Label literalness, BED schema, protein/BED ID matching, species trees, `ploidy.tsv` schemas, `panel.tsv` and chromosome maps, path-resolution rules |
| [Quickstart: Closed Loop](Quickstart-Closed-Loop.md) | A verified ~25-second end-to-end simulation run through `sim`, `mockblast`, `coll`, `multigenome`, `evidence`, `kar-bridge`, `report`, and `provenance` |
| [Real-Panel Pipeline](Real-Panel-Pipeline.md) | Production pure-CLI workflow with DIAMOND protein searches, pair-graph choices, WGD-aware options, sequence evidence, and reports |
| [Command Reference](Command-Reference.md) | Per-subcommand flags, defaults, aliases, `coll` engine compatibility matrix, Ks and Ks-histogram utilities |
| [Outputs and Interpretation](Outputs-and-Interpretation.md) | Exact output files, JSON/TSV schemas, manifest linkage, `absent` vs. `unknown`, ambiguity and confidence semantics, biological boundaries |
| [Simulation and Evaluation](Simulation-and-Evaluation.md) | Simulator parameters and observation errors, truth-channel isolation, `mockblast` modes, closed-loop benchmark evaluation, external oracle policy |
| [Benchmarks and Examples](Benchmarks-and-Examples.md) | Post-refactor benchmark directory layout, report/script map, reproduction commands and data-root variables, active vs. archived examples |
| [Troubleshooting](Troubleshooting.md) | Symptom-to-cause diagnosis for empty self-collinearity, strict `--pairs` failures, provenance path failures, evidence mismatches, and ID mismatches |

## Non-Negotiable Operating Rules

1. **Labels are literal text.** Chromosome and gene labels such as `01`, `1`, and `NA` are preserved verbatim. Never pass BED, `.blockinfo`, or Ks tables through a bare `pd.read_csv` without literal-label handling; use `pancake.coll.io.read_bed` / `read_table`.
2. **`unknown` is not `absent`.** Missing assemblies, unscanned telomeres, absent satellite hits, or unassessed centromeres stay `unknown` (or explicit status fields). PANCAKE never infers biological absence from missing input evidence.
3. **No forced closure.** Weak or tied evidence stays a fragment, conflict, or open `ambiguous` tie. CAR counts (`n_car`) and fragment counts are structural outputs, not targets to force toward an expected chromosome number.
4. **Simulator truth isolation.** When running on `pancake sim` output, reconstruction stages read only the observable scenario files (`tree.nwk`, `<genome>.fasta`, `<genome>.gff3`, and derived alignments/BEDs). The `truth/` subdirectory is reserved exclusively for evaluators under `pancake.evaluate`.
5. **Determinism and seeds.** Reconstruction is deterministic for fixed inputs, parameters, and software versions. Stochastic utilities (`pancake sim`, permutation calibration, `coll --calibrate`) take explicit seeds, recorded in their outputs or manifests.
