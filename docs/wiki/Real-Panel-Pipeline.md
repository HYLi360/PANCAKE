# Real-Panel Pipeline

This is the production pure-CLI standard operating procedure for new biological genome panels. It uses protein DIAMOND searches and the frozen `multigenome backbone -> contiguous` defaults, with no hand-written Python glue scripts required for the pipeline itself.

For a no-download practice run first, see [Quickstart: Closed Loop](Quickstart-Closed-Loop.md). For lookup of individual flags and defaults, see [Command Reference](Command-Reference.md).

## Frozen Default Configuration

Current PANCAKE CLI defaults already match the frozen cross-benchmark defaults when `--skeleton` and filter flags are left at their defaults:

| Stage | Parameter | Default | Meaning |
| --- | --- | --- | --- |
| `pairs` | `--strategy` | `auto` | `no_scaff_noself` for `N <= 12`; `clade_hub` for `N > 12` with `--tree`, else `tree_free_hub_knn` |
| `diamond` | `--preset` | `fast` | `-k 5` for diploid targets, `-k 10` for WGD targets or with `--has-wgd` |
| `diamond` | `--evalue` | `1e-5` | Maximum e-value |
| `coll` | `--impl` | `power` in parser — **pass `power3` explicitly** | `power3` uses MCScanX-style tandem contraction (window 5) and WGDI reference p-value semantics |
| `multigenome` | `--block-filter` | `orthology_quota` | Copy-aware raw-block filtering (`min_block_density=0.5`, `min_block_anchors=8`) |
| `multigenome` | `--cut-rule` / `--scale` | `backbone` / `8` | Scale-separated backbone segmentation at scale `K=8` minimum segment columns |
| `multigenome` | `--isolate-basal-outgroups` | on (when tree/outgroups given) | Basal outgroups do not refute ingroup synteny |
| `multigenome` | `--allow-copies` | on | Multi-copy / WGD homoeologs retained in column profiles (`max_rounds=0`, `filter_spanned_ends=false`) |
| `multigenome` | `--export-adjacency` | on | Writes `<out>/adjacency_plain/` for downstream spanning/audits |
| `kar-bridge` / `report evolution` | `--skeleton` | `contiguous` | Directed macro-block CAR reconstruction with CLSB and spanning enabled by internal config |
| `kar-bridge` | `--min-block-columns` | `120` | Minimum total reference columns per macro-block (alias `--min-msu-columns`) |
| `kar-bridge` | `--min-locus-columns` | auto | `min(45, max(5, min_block_columns // 2))` when omitted |
| `kar-bridge` | `--scaffold-auto-detect` | on | Automatically flags fragmented scaffold assemblies |
| `kar-bridge` | `--satellite-interleaving-filter` | on | Abstracts small `A-B-A` micro-inversion satellites from conserved trunks |
| `kar-bridge` | `--outgroup-recovery` | off | Opt-in strict node-relative outgroup spanning recovery |
| `kar-bridge` | `--sequence-evidence-tiebreak` | off | Opt-in evidence-only breaking of exact D1 `fission|eej` Sankoff ties |
| `kar-bridge` | `--block-atom-order` (internal config) | `medoid` | Post-projection signed medoid atom ordering inside macro-blocks (not a CLI flag) |

Do not tune per-dataset flags to force desired chromosome counts. If you compare against the frozen cross-benchmark baseline, keep the defaults above and record any deliberate deviation in your run notes.

## Step 0. Layout Inputs and Use an Absolute Base Path

Prepare a working directory with these inputs:

```text
work/
├── proteins/<sp>.faa          # Representative protein FASTA per locus (ID namespace = BED gene_id)
├── beds/<sp>.bed              # 6-column simplified BED with header (chr, gene_id, start, end, strand, order)
├── assemblies/<sp>.fa[.gz]    # Optional genome assemblies for sequence evidence
├── tree.nwk                   # Rooted species tree; leaves = genome labels
└── ploidy.tsv                 # Optional WGD annotations (omit for prior-free runs)
```

Export an **absolute** `BASE` path and use `"$BASE/..."` on every command that produces or consumes a manifest. This makes `pancake provenance --verify` work reliably regardless of where you later run the check from:

```bash
# Run from a clean parent directory of your choice
export BASE="$PWD/work"
mkdir -p "$BASE"/{blast,coll,evidence,reports}
```

If your files already live under a different directory, set `BASE` to that absolute directory instead of creating a second copy.

Before continuing, run the BED ↔ protein ID overlap check in [Inputs and Conventions](Inputs-and-Conventions.md#critical-pre-flight-check-bed-and-protein-id-overlap) for each genome, and verify `tree.nwk` leaf names match your BED stems.

## Step 1. Pair Planning (`pancake pairs`)

```bash
pancake pairs \
  --beds-dir "$BASE/beds" \
  --tree "$BASE/tree.nwk" \
  --strategy auto \
  --out "$BASE/pairs.tsv" \
  --out-json "$BASE/pairs.plan.json" \
  -v
```

### Pairing Strategy Guide

| Strategy | When to use | Self pairs | Notes |
| --- | --- | --- | --- |
| `auto` (default) | General panels with a reliable tree | Keeps self pairs for polyploid/WGD genomes (`--ploidy`/`--wgd-genome`), drops them for others under `N<=12` | `N<=12` -> `no_scaff_noself`; `N>12` with tree -> `clade_hub`; `N>12` without tree -> `tree_free_hub_knn` Stage 1 |
| `full` | Small panels; **blind WGD screening without `ploidy.tsv`**; complete cross+self baseline | All `N(N+1)/2` self + cross pairs kept | Most computationally expensive, but preserves all within-genome self-collinearity evidence |
| `no_scaff_noself` | `N<=12` diploid-dominated panels with flagged scaffolds | Drops self except genomes with `copies>1` (`keep_polyploid_self=True`) | Also drops scaffold×scaffold pairs (with an all-scaffold fallback so graph cannot empty itself) |
| `clade_hub` | `N>=15` with a rooted tree (sparse production choice) | Includes universal hub star and clade neighbors; polyploid self via `keep_polyploid_self` | Tree-guided hubs reduce pair count sharply while preserving cross-clade and outgroup spanning edges; requires `--tree` |
| `tree_free_hub_knn` | Large panels **without** a species tree | Polyploid self only if known | Two-stage workflow: Stage 1 hub-star `.coll` files feed `--stage2-coll-dir` to compute synteny-Jaccard kNN + landmark clique (see below) |

### Blind WGD vs. Known WGD at the Pairing Step

- **Known WGD species**: pass `--ploidy "$BASE/ploidy.tsv"` or repeat `--wgd-genome <sp>` on `pancake pairs` so self pairs are retained for those genomes.
- **Unknown WGD status (blind)**: `auto` does not know any genome is polyploid when `ploidy.tsv` is omitted, so on `N<=12` it drops self pairs. If blind WGD detection matters, use `--strategy full` on small panels (or explicitly audit that self pairs are present for candidate polyploids). On `clade_hub` panels, check `n_self_pairs` in the `-v` summary / `pairs.plan.json`.

### Auditing an Existing Pair Plan

```bash
pancake pairs \
  --beds-dir "$BASE/beds" \
  --tree "$BASE/tree.nwk" \
  --audit-pairs "$BASE/pairs.tsv"
```

This prints connectivity, diameter, clustering, pair reduction, and outgroup spanning-coverage checks. It exits with `0` when `audit.is_valid` is true and `1` when the graph audit fails (for example a disconnected pair graph). Warnings are printed to stderr.

### Two-Stage Tree-Free Pairing (`tree_free_hub_knn`)

Without `--tree`, `--strategy auto` on `N>12` (or explicit `--strategy tree_free_hub_knn`) emits only a **Stage-1 hub-screen star** (stage label `stage1_hub_screen`, hub pairs + known polyploid self pairs). Do **not** treat Stage 1 as your final complete panel graph. Complete it in two stages:

```bash
# Stage 1: hub-star pair plan
pancake pairs --beds-dir "$BASE/beds" \
  --strategy tree_free_hub_knn --hub-genome HubSp \
  --out "$BASE/pairs.stage1.tsv" -v
# Omit --hub-genome to auto-pick the genome with highest contiguity.

# Run diamond + coll ONLY for pairs in pairs.stage1.tsv into $BASE/coll_stage1/
# (use the loop pattern from Step 3 with pairs.stage1.tsv and coll_stage1/)

# Stage 2: read Stage-1 .coll files, build synteny-Jaccard kNN + landmark clique
pancake pairs --beds-dir "$BASE/beds" \
  --stage2-coll-dir "$BASE/coll_stage1" \
  --stage2-k 3 --out "$BASE/pairs.tsv" -v
```

Stage 2 writes a complete pair plan (`stage=complete`) and finds Stage-1 `.coll` files for hub `{h0}` inside `--stage2-coll-dir`. The CLI does not pass a saved Stage-1 plan file into Stage 2: if you set `--hub-genome` explicitly at Stage 1, pass the **same** `--hub-genome` at Stage 2 as well. Omitting `--hub-genome` at Stage 2 defaults to the highest-contiguity genome label.

## Step 2. Protein Homology with `pancake diamond`

`pancake diamond` requires the external `diamond` executable and protein FASTAs.

### Diploid / vertebrate-style panels

```bash
pancake diamond \
  --proteins-dir "$BASE/proteins" \
  --pairs "$BASE/pairs.tsv" \
  --out-dir "$BASE/blast" \
  --preset fast \
  --orientation balanced \
  --workers 4 --threads-per-worker 4 \
  --manifest "$BASE/blast/diamond_summary.json" \
  -vv
```

### Polyploid / WGD-containing plant panels

```bash
pancake diamond \
  --proteins-dir "$BASE/proteins" \
  --pairs "$BASE/pairs.tsv" \
  --out-dir "$BASE/blast" \
  --preset fast --has-wgd \
  --orientation balanced \
  --workers 4 --threads-per-worker 4 \
  --manifest "$BASE/blast/diamond_summary.json" \
  -vv
```

Or upgrade `-k` selectively on batches touching known WGD genomes by passing `--wgd-genome Sp1 --wgd-genome Sp2` (repeatable), or by passing `--ploidy "$BASE/ploidy.tsv" --tree "$BASE/tree.nwk"` so WGD events propagate to descendant leaves for `-k 10` selection.

### What `pancake diamond` Does Internally

- **Arch-A target batching**: instead of invoking DIAMOND once per unordered pair (up to `N(N+1)/2` processes), it groups queries by target genome (or a balanced orientation) and runs roughly `N` target batches, demultiplexing streams into per-pair outputs.
- **Lossless 4-column fast path**: by default it runs score-only output (`qseqid sseqid evalue bitscore`-equivalent columns managed internally) and writes atomic 12-column `{A}__{B}.tsv` files by padding the 8 unused columns with zeros. `pancake coll` consumes those files directly. Pass `--twelve-col` only if you also need real coordinates in the TSV for external tools.
- **Sequence ID namespacing**: internally sequences are tagged `{tag}|{gene_id}` to separate genomes inside shared target batches; the tag prefix is stripped when writing `{A}__{B}.tsv`.
- **SHA-256 cache validation**: output directory contains a hidden `.diamond_cache_manifest.json` (note the exact name — older notes call it `.pancake_diamond_cache.json`, which is wrong). Cached pair files are reused only when non-empty and matching recorded hashes/parameters; `--overwrite` forces re-running.
- **Dry-run scheduling**: add `--dry-run` to preview the LPT load-balanced batch schedule and worker assignment without running DIAMOND. Add `--log-dir "$BASE/logs"` to retain per-target DIAMOND stderr logs.
- **Sensitivity limits**: stick to `--preset fast` (or `mid-sensitive` / `sensitive` for `-k 10`) on WGD panels. Do not use DIAMOND ultra-fast `--faster` or `--iterate` strategies on deep-outgroup or ancient-WGD panels (the runner also explicitly rejects unmanaged `--iterate` overrides).

The optional `--manifest` file (`diamond_summary.json`) is a **DIAMOND runner summary** (`input_fasta_sha256`, `executed_pairs`, `timings`, etc.), **not** a schema-2 `pancake provenance` manifest. Do not treat `pancake provenance --verify` on it as SHA-256 input/output verification (see [Outputs and Interpretation](Outputs-and-Interpretation.md#manifests-and-provenance)).

## Step 3. Pairwise Collinearity (`pancake coll`)

Use `--impl power3` explicitly (parser default is `power`, which lacks `power3`'s tandem contraction). The loop below handles self pairs in true self mode (omitting `--bed2`), tolerates reverse-named alignment files, removes partial outputs on failure, and then writes a reconciled pair list for `multigenome`:

```bash
tail -n +2 "$BASE/pairs.tsv" | while IFS=$'\t' read -r g1 g2 _rest; do
  blast="$BASE/blast/${g1}__${g2}.tsv"
  [[ -s "$blast" ]] || blast="$BASE/blast/${g2}__${g1}.tsv"
  if [[ "$g1" == "$g2" ]]; then
    if pancake coll \
      --bed "$BASE/beds/${g1}.bed" \
      --blast-file "$blast" \
      --impl power3 --repeat-number 10 \
      --out-prefix "$BASE/coll/${g1}__${g2}"; then
      echo "kept self pair ${g1}__${g2}"
    else
      rm -f "$BASE/coll/${g1}__${g2}.coll" "$BASE/coll/${g1}__${g2}.blockinfo"
      echo "skipped empty self pair ${g1}__${g2}" >&2
    fi
  else
    pancake coll \
      --bed "$BASE/beds/${g1}.bed" --bed2 "$BASE/beds/${g2}.bed" \
      --blast-file "$blast" \
      --impl power3 --repeat-number 10 \
      --out-prefix "$BASE/coll/${g1}__${g2}"
  fi
done
```

### Parallel Execution with `xargs`

For hundreds of pairs, run cross pairs concurrently (example with 8 concurrent `coll` processes) and handle self pairs separately in self mode:

```bash
# Cross pairs only, 8 concurrent processes
awk -F'\t' 'NR>1 && $1 != $2 {print $1"\t"$2}' "$BASE/pairs.tsv" | \
  xargs -P 8 -n 2 bash -c '
    set -u
    g1="$1"; g2="$2"
    BASE="'"$BASE"'"
    blast="$BASE/blast/${g1}__${g2}.tsv"
    [[ -s "$blast" ]] || blast="$BASE/blast/${g2}__${g1}.tsv"
    pancake coll --bed "$BASE/beds/${g1}.bed" --bed2 "$BASE/beds/${g2}.bed" \
      --blast-file "$blast" --impl power3 --repeat-number 10 \
      --out-prefix "$BASE/coll/${g1}__${g2}"
  ' _

# Self pairs only, true self mode (no --bed2)
awk -F'\t' 'NR>1 && $1 == $2 {print $1}' "$BASE/pairs.tsv" | \
  xargs -P 8 -n 1 bash -c '
    set -u
    g="$1"
    BASE="'"$BASE"'"
    pancake coll --bed "$BASE/beds/${g}.bed" \
      --blast-file "$BASE/blast/${g}__${g}.tsv" \
      --impl power3 --repeat-number 10 \
      --out-prefix "$BASE/coll/${g}__${g}" || \
      rm -f "$BASE/coll/${g}__${g}.coll" "$BASE/coll/${g}__${g}.blockinfo"
  ' _
```

`pancake coll` writes `<out-prefix>.coll` and `<out-prefix>.blockinfo` for `power3`/`power`. Filenames should be `${g1}__${g2}` matching the pair plan (though `multigenome` also checks reversed `${g2}__${g1}.coll` for cross pairs).

### Reconcile Produced Pairs Before `multigenome`

`multigenome --pairs` is strict: it raises `missing .coll file for pair (...)` if any listed pair lacks a `.coll` file. Build a filtered pair file that lists only pairs whose `.coll` exists and is non-empty:

```bash
python - <<'PY'
import os
from pathlib import Path

base = Path(os.environ["BASE"])
out = []
for line in (base / "pairs.tsv").read_text(encoding="utf-8").splitlines()[1:]:
    if not line.strip():
        continue
    a, b = line.split("\t")[:2]
    if (base / "coll" / f"{a}__{b}.coll").is_file() or (base / "coll" / f"{b}__{a}.coll").is_file():
        out.append(f"{a}\t{b}")
(base / "pairs.coll.tsv").write_text("genome1\tgenome2\n" + "\n".join(out) + "\n", encoding="utf-8")
print(f"Pairs with .coll: {len(out)}")
PY
```

Inspect the printed count. On a diploid panel with `auto` pairing you expect roughly all planned cross pairs. If a large fraction of cross pairs are missing, fix alignment or ID overlap problems (see [Troubleshooting](Troubleshooting.md)) instead of proceeding with a broken graph.

## Step 4. Multigenome Backbone Modeling (`pancake multigenome`)

Minimal command using all frozen defaults (`--block-filter orthology_quota`, `--scale 8`, `--cut-rule backbone`, `--min-block-density 0.5`, `--min-block-anchors 8`):

```bash
pancake multigenome \
  --beds-dir "$BASE/beds" \
  --coll-dir "$BASE/coll" \
  --pairs "$BASE/pairs.coll.tsv" \
  --tree "$BASE/tree.nwk" \
  --out "$BASE/multigenome" \
  -vv
```

Common optional additions (pass only when needed):

- Prior ploidy model: `--ploidy "$BASE/ploidy.tsv"` or `--wgd-genome <sp>` (repeatable).
- Explicit basal outgroups: `--outgroup Out1 [Out2 ...]`, or disable outgroup isolation with `--no-outgroup`.
- NG86 Ks stratification: `--cds-dir "$BASE/cds"` (files `<sp>.cds.fa` / `.fna` / `.fa`, gzipped or plain) or explicit `--cds <sp>=PATH`. Providing CDS inputs automatically turns `--use-ks` on (unless you explicitly pass `--use-ks` earlier; default `--use-ks` is auto). **Never combine `--no-use-ks` with `--cds-dir`/`--cds`** — `run_multigenome` raises `ValueError: Ks inputs require use_ks=True`.
- Disk compression: `--gzip` compresses large TSV/JSON outputs while keeping `run_manifest.json` plain text.

Afterward, verify SHA-256 integrity:

```bash
pancake provenance --verify "$BASE/multigenome/run_manifest.json"
```

Expected final line: `verification: OK (<N> inputs, <M> outputs matched)`. It exits `1` and prints `verification: FAILED` with offending paths if an input or output was modified or deleted.

## Step 5. Optional Sequence Evidence (`pancake evidence`)

Sequence evidence is optional and recommended when you have chromosome-level assemblies. It supports telomere/ITS/satellite auditing and cross-support by default without overriding macro-scale topology.

### Recommended per-genome command

Loop over assembly files with `nullglob` so unmatched patterns do not execute on literal `*.fa` strings:

```bash
shopt -s nullglob
for fa in "$BASE"/assemblies/*.fa "$BASE"/assemblies/*.fa.gz "$BASE"/assemblies/*.fasta "$BASE"/assemblies/*.fasta.gz; do
  name="$(basename "$fa")"
  sp="${name%.gz}"
  sp="${sp%.fa}"
  sp="${sp%.fasta}"

  map_args=()
  if [[ -f "$BASE/chrom_maps/${sp}.chr_map.tsv" ]]; then
    map_args=(--chr-map "$BASE/chrom_maps/${sp}.chr_map.tsv")
  fi

  pancake evidence \
    --fasta "$fa" \
    --label "$sp" \
    --bed "$BASE/beds/${sp}.bed" \
    "${map_args[@]}" \
    --bed-chromosomes-only \
    --telomere-motif auto \
    --assembly-level chromosome \
    --out-prefix "$BASE/evidence/${sp}" \
    -v

  pancake provenance --verify "$BASE/evidence/${sp}.manifest.json"
done
shopt -u nullglob
```

### Critical Evidence Rules

1. **Label and prefix must equal the genome label `<sp>`.** `pancake evidence` defaults `--label` to `"genome"`. Downstream `kar-bridge` searches `<evidence-dir>/<sp>.assembly_qc.tsv`, `<sp>.its_candidates.tsv`, and `<sp>.centromere_candidates.tsv`. If you forget `--label "$sp"`, files are named `genome.*` or overwrite each other and downstream evidence is skipped as `missing_evidence`.
2. **`--telomere-motif` parser default is `TTTAGGG`, not `auto`.** Pass `--telomere-motif auto` explicitly (or a preset `plant`/`vertebrate`/`animal`/`insect`/`nematode`/`ciliate`, or an explicit motif like `TTTAGGG`/`TTAGGG`). `auto` infers the terminal motif from physical chromosome ends (N-cap tolerant) with a de novo 5–12 bp terminal repeat fallback, and warns on motif mismatches.
3. **`absent` vs. `unknown` depends on `--assembly-level`.** A missing terminal telomere array is reported `absent` only when `--assembly-level chromosome` or `complete_genome` asserts real chromosome termini (and the terminal region is not an N-gap). At `scaffold`/`contig` level or when `--assembly-level` is omitted, missing terminal arrays remain `unknown`. Short arrays and near-terminal arrays also stay `unknown`.
4. **Use `--chr-map` when FASTA sequence IDs differ from BED `chr`.** With `--chr-map`, evidence tables are emitted with canonical BED chromosome labels already applied. Also pass `--bed-chromosomes-only` to skip unplaced scaffolds and organellar contigs when `--bed` is given.
5. **Degraded ITS and de novo H2H scars are on by default** (indel-tolerant ITS extension/stitching and motif-free head-to-head inverted repeat discovery). Disable only for ablation diagnostics with `--no-its-degraded` or `--no-de-novo-h2h`. De novo centromere satellite discovery (default period 50–400 bp) can be disabled with `--no-cen-de-novo`, or guided with `--cen-monomer`.

## Step 6. Ancestral Reconstruction and Reports

### Option 6A: Tables + JSON only (`pancake kar-bridge`)

```bash
pancake kar-bridge \
  --run-dir "$BASE/multigenome" \
  --tree "$BASE/tree.nwk" \
  --spanning-coll-dir "$BASE/coll" \
  --bed-dir "$BASE/beds" \
  --evidence-dir "$BASE/evidence" \
  --skeleton contiguous \
  --out "$BASE/ancestral" \
  -vv
```

- Omit `--evidence-dir` (and optionally `--bed-dir`) if you skipped Step 5; `--bed-dir` is auto-discovered from the upstream run manifest when omitted, but passing it explicitly is good practice.
- `--spanning-coll-dir "$BASE/coll"` enables positive-only directed outgroup spanning arbitration (`-fd`-style spanning checks via collinear blocks) for basal outgroup support.
- `--tree` defaults to the species tree recorded in the upstream run manifest if omitted; passing it explicitly is still clearer.

**Important:** `kar-bridge` does **not** write `run_manifest.json` in its output directory (older SOPs say it does — they are wrong). Its outputs are the TSV/JSON files listed in [Outputs and Interpretation](Outputs-and-Interpretation.md#ancestral-output-files), and `karyotype_evolution.json` carries top-level `run_id` plus `meta.upstream_run_id` linking back to the multigenome `run_manifest.json` `run_id`.

### Option 6B: HTML + Ancestral Bundle in One Pass (`pancake report evolution`)

`report evolution` runs the same reconstruction engine and writes both the interactive HTML report and the ancestral tables/JSON directory:

```bash
pancake report evolution \
  --run-dir "$BASE/multigenome" \
  --tree "$BASE/tree.nwk" \
  --spanning-coll-dir "$BASE/coll" \
  --bed-dir "$BASE/beds" \
  --evidence-dir "$BASE/evidence" \
  --skeleton contiguous \
  --min-block-columns 120 \
  --ancestral-out "$BASE/ancestral" \
  --out "$BASE/reports/evolution.html" \
  -v
```

If you omit `--ancestral-out`, it defaults to `<run-dir>/ancestral` (writing inside the multigenome directory). Passing an explicit `--ancestral-out "$BASE/ancestral"` keeps `kar-bridge` and report workflows interchangeable in directory layout.

### Remaining Two Reports

```bash
pancake report atlas \
  --run-dir "$BASE/multigenome" \
  --out "$BASE/reports/qc_atlas.html" \
  -v

pancake report filmstrip \
  --report "$BASE/reports/evolution.html" \
  --out "$BASE/reports/filmstrip.html"
```

- `report atlas` summarizes multigenome backbone QC and also writes `qc_atlas.summary.json` and `qc_atlas.coverage_gaps.tsv` beside `qc_atlas.html`.
- `report filmstrip` accepts either the evolution HTML file or `ancestral/karyotype_evolution.json` via `--report` (try `karyotype_evolution.json` when sharing small inputs without the HTML file).

## Optional Reconstruction Adjustments (Use With Intent)

| Flag | Default | What it does | When to consider |
| --- | --- | --- | --- |
| `--outgroup-recovery` / `--no-outgroup-recovery` | off | Recovers raw directed adjacencies strictly through node-relative outgroup spanning | Deep clades with broken spanning corroboration where you want more adjacency recall at strict spanning standards |
| `--outgroup SpX [SpY ...]` / `--no-outgroup` | tree-inferred | Overrides basal outgroup list / disables basal outgroup inference | Tree asymmetry picks an unexpected outgroup, or panel has no true outgroup |
| `--scaffold-genomes SpA [SpB ...]` (alias `--draft-genomes`) | none | Explicitly marks draft/scaffold assemblies on contiguous route (alongside `--scaffold-auto-detect`) | Known fragmented draft that escaped automatic detection |
| `--no-scaffold-auto-detect` | off | Disables automatic scaffold assembly detection | Only for controlled ablation testing |
| `--refine-nodes NodeA [NodeB ...]` | none | Runs node-scoped alphabet refinement at named internal nodes | Specific deep or single-branch nodes that need finer block alphabet inspection |
| `--downweight-noisy-genomes` | off | Downweights pseudo-chromosome drafts flagged by structural assembly QC (`--noisy-genome-scatter-threshold` default `0.15`) | Misassembled pseudo-chromosome scaffolds distort conserved block placement |
| `--sequence-evidence-tiebreak` | off | Uses permutation-certified composite `H2H-ITS + consumed telomere` scars to polarize **exact D1 `fission|eej` Sankoff ties only** | Targeted sensitivity check; not a default topology override. Set `--evidence-permutation-seed` explicitly (default `0`) for reporting |
| `--color-frame` | `auto` | Ancestor color palette frame selector | Matching color conventions across runs (see `color_frame_label` in JSON) |
| `--panel-leaves Sp1 Sp2 ...` | all panel leaves | Restricts reconstruction to a subset view of leaves | Subpanel sensitivity views without rebuilding collinearity |

## Reading the Run Summary Programmatically

After `kar-bridge` or `report evolution`, inspect compact metadata without opening the full HTML:

```bash
python - "$BASE/ancestral/karyotype_evolution.json" <<'PY'
import json, sys

d = json.load(open(sys.argv[1], encoding="utf-8"))
root = d["nodes"][d["root"]]
meta = d["meta"]
print("run_id:", d["run_id"], "upstream_run_id:", meta["upstream_run_id"])
print("route:", meta.get("route"), "skeleton_mode:", meta.get("skeleton_mode"))
print("root n_car:", root["n_chromosomes"], "root ambiguous:", root["n_ambiguous"])
print("root ordering_status:", root["ordering_status"])
print("ploidy_status:", meta.get("ploidy_status"), "basal_outgroups:", meta.get("basal_outgroups"))
print("sequence_evidence_input:", meta.get("sequence_evidence_input"))
ss = meta.get("sequence_evidence_summary") or {}
if ss:
    print("evidence compatible genomes:", len(ss.get("compatible_genomes", [])),
          "skipped:", ss.get("skipped_genomes"))
PY
```

## Resource Planning and Determinism

- **Pair count dominates compute.** All-pairs cross comparisons are `N(N+1)/2` (595 pairs at `N=34` before self pairs). Tree-guided `clade_hub` substantially cuts pairwise work on large panels; benchmark runs report pair-graph reductions and scaling in `benchmarks/results/scaling_report.json`.
- **DIAMOND is often memory- and wall-dominant on smaller panels**, while `multigenome` can become memory-dominant on large polyploid panels (e.g. 34-species Brassicaceae with >1M proteins). Reduce `--workers` or use `clade_hub` pairing before changing model thresholds.
- **Determinism**: for fixed inputs, parameters, and code version, `multigenome` and `kar-bridge` are deterministic. Keep `--workers` and `--threads-per-worker` fixed across formal determinism comparisons, and record `--evidence-permutation-seed` when enabling permutation-calibrated evidence certification. Verify byte/SHA consistency by comparing `run_manifest.json` `run_id` and `provenance --verify`.
