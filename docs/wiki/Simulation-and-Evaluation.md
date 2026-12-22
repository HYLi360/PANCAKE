# Simulation and Evaluation

PANCAKE's simulator (`pancake sim`) and closed-loop evaluators let you test reconstruction against known ground-truth karyotypes under both clean evolution and realistic observation errors. This page explains how to run simulations, which files are safe for reconstruction to read, and how to score them properly.

## 1. Running `pancake sim`

### Example scenarios

```bash
# Clean WGD on a specific branch, basal outgroup included (default), 5 ingroup species + outgroup
pancake sim --out work/sim_wgd --seed 42 --species 5 --chromosomes 5 \
  --force-wgd Anc2 --wgd-prob 0

# Diploid baseline with no WGD at all
pancake sim --out work/sim_dip --seed 7 --species 6 --chromosomes 7 --wgd-prob 0

# Degraded assemblies and annotations (observation-error layer)
pancake sim --out work/sim_noisy --seed 11 --species 4 --chromosomes 4 \
  --wgd-prob 0 --inversion-prob 0.5 --rct-prob 0.15 \
  --gene-len 200 --spacer-len 120 --telomere-repeats 20 \
  --divergence 0.02 --gene-missing 0.1 --fragment-breaks 25 \
  --its-noise 3 --telomere-trim 0.2 --its-loss 0.1 --its-degrade 0.1
```

### Parameter Table (CLI Defaults Verified from Parser)

| Flag | Default | Meaning |
| --- | --- | --- |
| `--out` | required | Scenario output directory |
| `--seed` | `7` | RNG seed for true-history generation and observation errors |
| `--species` | `6` | Number of extant ingroup species |
| `--chromosomes` | `7` | Number of protochromosomes at the root |
| `--min-genes` / `--max-genes` | `40` / `120` | Gene count range per root protochromosome |
| `--inversion-prob` | `0.8` | Per-branch inversion event probability |
| `--rct-prob` | `0.4` | Reciprocal translocation / tail-swap event probability |
| `--ncf-prob` | `0.2` | Nested chromosome fusion probability |
| `--eej-prob` | `0.3` | End-to-end joining probability |
| `--fission-prob` | `0.1` | Fission probability |
| `--wgd-prob` | `0.15` | Background random WGD probability (set `0` to control WGD placement only via `--force-wgd`) |
| `--force-wgd NODE` | none | Repeatable node label on which to force a WGD (verify node label exists in simulated tree; leaf labels or internal labels both work when present) |
| `--no-outgroup` | off | Omit the separate basal outgroup (`Outgroup.fasta` / `Outgroup.gff3` not produced) |
| `--no-centromere` | off | Omit centromere markers from sequence realization |
| `--gene-len` | `1000` | Mean gene body length (bp) |
| `--spacer-len` | `300` | Mean intergenic spacer length (bp) |
| `--telomere-motif` | `TTTAGGG` | Terminal repeat motif realized at chromosome ends |
| `--telomere-repeats` | `300` | Repeat count per terminal telomere array |
| `--its-prob` | `0.5` | Probability a fusion junction retains an interstitial telomere scar (ITS) |

### Observation-Error Layer Flags

These errors modify only the observable channel (the `truth/` record remains the true history):

| Flag | Default | Observation error implemented |
| --- | --- | --- |
| `--divergence` | `0.0` | Per-base substitution rate in gene bodies, per genome |
| `--gene-missing` | `0.0` | Annotation dropout rate: sequence stays in FASTA, `mRNA` row removed from GFF |
| `--fragment-breaks` | `0.0` | Expected scaffold breaks per Mb, fragmenting chromosomes into scaffolds |
| `--its-loss` | `0.0` | Probability a true fusion scar is completely wiped from sequence |
| `--its-degrade` | `0.0` | Probability a true fusion scar is shortened to a 3-unit remnant |
| `--telomere-trim` | `0.0` | Probability a terminal telomere array collapses below calling threshold |
| `--its-noise` | `0` | Non-fusion internal telomere arrays inserted per genome (negative control for naive ITS-overcall) |
| `--chimera` | `0.0` | Probability of a chimeric head-to-tail misassembly join per genome |

Observation edits are logged in `truth/observation_log.tsv` and preserved under the true history in `truth/`. The default CLI observation run with all error rates `0` is clean sequence realization.

## 2. Simulator Output Layout and Truth Isolation

A default `pancake sim` run (with outgroup enabled) writes:

```text
<scenario>/
├── tree.nwk                   # Rooted ingroup tree (note: Outgroup is written as separate files)
├── Sp1.fasta, Sp1.gff3        # Observable genome sequence and annotation per ingroup species
├── ...
├── Outgroup.fasta, Outgroup.gff3   # Observable basal outgroup files (unless --no-outgroup)
└── truth/                     # EVALUATOR-ONLY GROUND TRUTH — never read by reconstruction
    ├── events.tsv             # True branch event log
    ├── karyotypes_nodes.tsv   # Per-node true karyotypes
    ├── karyotypes_species.tsv # Per-species true karyotypes
    ├── true_root.tsv          # True root karyotype
    ├── karyotypes_species_sun.txt, true_root_sun.txt   # Space-separated external-oracle text adapters
    ├── observation_log.tsv    # Log of observation-error edits applied
    └── Sp1.fasta, Sp1.telomeres.bed, Sp1.centromeres.bed, Sp1.its.bed, Sp1.scaffolds.tsv  # (per species)
```

Additional entries appear for extra simulated species in the same naming pattern. All of `truth/` is strictly reserved for evaluators. Two rules are binding:

1. **Reconstruction code must never read `truth/`.** Feed reconstruction only `tree.nwk` (or a combined tree you build from observable labels) and the observable `.fasta` / `.gff3` files, plus derived BED/alignment files. `pancake.evaluate.contiguous_sim` enforces this with `_assert_not_truth_path` and gene-ID anonymization (`<genome>_g000001` opaque IDs) so even gene family labels cannot leak ancestral identity.
2. **`pancake.evaluate` is the sanctioned truth consumer.** Use `pancake.evaluate.contiguous_sim` (or the benchmark script below) to compare blind reconstructions against `truth/`.

### Combining `tree.nwk` and `Outgroup.*` When Doing Manual Runs

`pancake sim` puts `Outgroup` in separate `.fasta`/`.gff3` files without adding `Outgroup` as a leaf of `tree.nwk`. If you want `Outgroup` included in your panel tree for outgroup polarization and spanning, build a combined Newick tree rooted at a new clade:

```bash
# Example with Python: wrap existing tree.nwk as (Outgroup, ingroup_tree)Root;
python - "$SCEN" <<'PY'
import sys
from pathlib import Path

scen = Path(sys.argv[1])
inner = (scen / "tree.nwk").read_text().strip().rstrip(";")
combined = f"(Outgroup:0.5,({inner}):0.2)PanelRoot;\n"
(scen / "panel_tree.nwk").write_text(combined, encoding="utf-8")
PY
```

Then include `Outgroup` in BEDs, protein/alignment generation, and pass `--tree "$SCEN/panel_tree.nwk"` so every genome label in your panel is also a leaf in the tree. Alternatively, simulate with `--no-outgroup` (as in the [Quickstart](Quickstart-Closed-Loop.md)) so `tree.nwk` already contains every genome leaf.

## 3. Homology on Simulated Genomes: `pancake mockblast`, Not `pancake diamond`

A common mistake from skimming older examples is to run `pancake diamond` directly on `pancake sim` `.fasta` files. **That does not work conceptually:** `pancake sim` writes **nucleotide genome sequences** (genes in nucleotide GFF coordinates), not protein proteomes, whereas `pancake diamond` runs `diamond blastp` protein searches.

For simulated nucleotide scenarios, use `pancake mockblast`, which extracts gene sequences from FASTA + GFF and matches them by sequence content (writing standard 12-column outfmt-6 TSV):

| Flag | Default | Meaning |
| --- | --- | --- |
| `--fasta`, `--gff` | required | First genome FASTA and GFF3 |
| `--fasta2`, `--gff2` | self mode | Second genome FASTA/GFF3; omit for self mode |
| `--out` | required | Output outfmt-6 TSV path |
| `--fuzzy` | off | Sampled k-mer voting matcher — **enable this when `--divergence` > 0** because exact sequence homology misses diverged homologs |
| `--min-shared` | `2` | Minimum shared sampled k-mers per pair in `--fuzzy` mode |

Example for diverged sequences:

```bash
pancake mockblast --fasta work/sim_noisy/Sp1.fasta --gff work/sim_noisy/Sp1.gff3 \
  --fasta2 work/sim_noisy/Sp2.fasta --gff2 work/sim_noisy/Sp2.gff3 \
  --out work/blast/Sp1__Sp2.tsv --fuzzy
```

Caveat on simulated self-homology without divergence: `homology_pairs` matches genes by shared exact sequence. Non-duplicated diploid genes only match themselves (`gene_id` to itself), and `pancake coll` self mode excludes identity pairs — producing zero self blocks for clean simulated diploids (see the self-skip handling in the [Quickstart](Quickstart-Closed-Loop.md)). Polyploid genomes with two sequence-identical copies of each locus (like forced WGD `Sp2`) do produce non-identity self blocks.

## 4. Scoring Closed Loops Against Truth

### Option A: Benchmark Suite CLI (Recommended Standard Evaluation)

Use the maintained benchmark entry point at `benchmarks/scripts/closed_loop_sim.py`:

```bash
# Full standard suite: 3 scenarios x (3 dev + 2 held-out seeds) + symmetric-tie honesty test
.venv/bin/python benchmarks/scripts/closed_loop_sim.py \
  --work-dir "$PWD/sim_bench_work" \
  --report "$PWD/sim_bench_report.json"
```

Parameters and defaults (verified from the script and `run_benchmark_suite`):

- `--work-dir`: scratch directory for simulated scenarios and observable pipeline runs. Defaults under the system temporary directory as `pancake_closed_loop_sim` if omitted.
- `--report`: output JSON summary path. Defaults to `benchmarks/results/contiguous_sim_report.json` — **pass a custom `--report` path when experimenting so you do not overwrite the tracked baseline report.**
- `--seeds`: development seeds, default `11 29 47`.
- `--held-out-seeds`: held-out seeds never used for development, default `103 211`.

The suite evaluates three event/observation scenarios plus a dedicated tie-honesty check:

1. `baseline_rearrangements` — diploid 4-species (+ outgroup) with mixed RCT, INV, NCF, EEJ, and fission probabilities.
2. `wgd_polyploidy` — lineage-specific forced WGD on `Sp1` plus post-WGD rearrangements.
3. `draft_and_dropout` — 10% gene annotation dropout, scaffold fragmentation (`8` breaks/Mb), and `0.02` sequence divergence (evaluated with fuzzy homology).
4. `symmetric_tie_honesty` — Hard Rule #7 test checking that unidentifiable mirror-polarity/root ties remain `ambiguous` rather than being guessed.

The internal pipeline settings of `run_benchmark_suite` are deliberately scaled to simulated gene counts: `min_block_anchors=5`, `min_block_columns=15`, `min_segment_columns=5`, `min_block_density=0.0` (via `evaluate_contiguous_scenario` defaults and `run_contiguous_observable_pipeline`). These differ from the real-genome 120-column macro-block minimum on purpose.

Output JSON structure: top-level `scenarios` (summary metrics by scenario for `all`, `dev`, and `held_out` splits), `symmetric_tie_honesty` (unpolarized/unrooted vs. outgroup-polarized results), and per-run records in `runs` (`mean_node_ari`, `mean_node_v_measure`, `mean_node_cohesion`, `mean_node_coverage`, `event_scores` per canonical event with `precision`, `recall`, `f1`, `median_bp_err_genes`, and `n_matched`/`n_truth`/`n_predicted`).

Note on `python -m pancake.evaluate.contiguous_sim`: **do not use it as a CLI command.** `pancake/evaluate/contiguous_sim.py` defines library functions and `__all__` but has no `if __name__ == "__main__":` block, so `python -m ...` silently exits without running anything. Use `benchmarks/scripts/closed_loop_sim.py` or call the Python functions directly.

### Option B: Python API on a Single `pancake sim` Scenario

For custom `pancake sim` runs, call `evaluate_contiguous_scenario` (which runs the observable pipeline and then scores against `truth/` through the evaluator):

```bash
python - <<'PY'
from pathlib import Path
from pancake.evaluate.contiguous_sim import evaluate_contiguous_scenario

# scenario_dir contains tree.nwk, <sp>.fasta, <sp>.gff3, truth/
rep = evaluate_contiguous_scenario(
    Path("work/sim_custom"),          # scenario directory produced by pancake sim
    Path("work/custom_obs_work"),     # reconstruction scratch (observable files only)
    scenario_name="custom",
    seed=7,
    min_block_anchors=5,
    min_block_columns=15,
    min_segment_columns=5,
    fuzzy_blast=False,               # set True when divergence > 0
    include_outgroup=True,           # includes Outgroup.fasta/.gff3 via combined tree when present
)
print("mean node ARI:", rep.mean_node_ari)
print("mean node V-measure:", rep.mean_node_v_measure)
print("mean coverage:", rep.mean_node_coverage)
for etype, score in rep.event_scores.items():
    print(etype, "P=", score.precision, "R=", score.recall, "F1=", score.f1)
PY
```

Exact defaults of `evaluate_contiguous_scenario` are `scenario_name="sim"`, `seed=0`, `min_block_anchors=5`, `min_block_columns=20`, `min_segment_columns=5`, `fuzzy_blast=False`, `include_outgroup=True`, and `max_breakpoint_tolerance_genes=None` (passing `None` uses the evaluator's internal default breakpoint tolerance). Its observable pipeline runs with `min_block_density=0.0` and `include_self_pairs=True`. Pass the explicit keyword arguments as shown above so your parameters do not depend on library defaults.

If `pancake sim` placed `Outgroup` outside `tree.nwk`, `run_contiguous_observable_pipeline` already handles that internally: it detects `Outgroup.fasta`/`Outgroup.gff3` when `include_outgroup=True` and `"Outgroup"` is not a leaf of `tree.nwk`, wraps them into a `PanelRoot` Newick tree, and writes BEDs and alignments without reading `truth/`.

### How to Read Closed-Loop Metrics Honestly

- **Macro CAR partition metrics** (`mean_node_ari`, `mean_node_v_measure`, `mean_node_coverage`) measure how well reconstructed clusters recover true ancestor-gene grouping. High macro ARI can coexist with poor event-type precision — inspect `event_scores` confusion counts (`n_predicted`, `n_truth`, `n_matched`) alongside F1.
- **Held-out seeds (`split == "held_out"`)** are substantially harder than development scenarios in some regimes. Report both dev and held-out numbers instead of quoting dev-only scores.
- **Tie honesty**: on `symmetric_tie_honesty`, the goal is high tie-honesty (leaving unidentifiable branches `ambiguous`) and clean polarization only with outgroup support — forcing a choice there is a failure of Hard Rule #7.

## 5. External Oracle Policy (Sun Simulator)

PANCAKE exports space-separated karyotype text adapters (`truth/*_sun.txt`) for interoperability with the external Sun karyotype simulator (`karyotype-phylogenomics-simulator`) when an independent external reconstruction is desired.

Strict rules:

- The external simulator is **research-use-only** and is **never imported, bundled, or redistributed** by PANCAKE.
- If you clone it for personal research under `references/`, run it **by hand** on exported space-separated text karyotype files. Communication is limited to space-separated text adapters; PANCAKE code must never import its modules.
