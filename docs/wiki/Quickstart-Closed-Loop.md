# Quickstart: Closed Loop

This walkthrough runs the complete PANCAKE mainline end-to-end on simulated data in about 20–30 seconds on a laptop, with **no external downloads and no DIAMOND binary required**.

It uses the actual CLI entry points (`sim -> mockblast -> coll -> multigenome -> evidence -> kar-bridge -> report -> provenance`) and verifies SHA-256 provenance on every manifest that PANCAKE writes. The exact script below was executed verbatim in a clean temporary directory before publication.

## Before You Start

From the repository root, activate the project virtual environment so both `pancake` and `python` resolve to the environment that has `pancake` installed:

```bash
source .venv/bin/activate
pancake --help >/dev/null
```

Choose an empty scratch directory as your working directory (not the repository root, so generated files do not clutter the repo):

```bash
mkdir -p my_quickstart && cd my_quickstart
```

## What You Will Build

- A 5-species rooted tree with 4 root protochromosomes and a forced WGD on leaf branch `Sp2` (`--force-wgd Sp2`), simulated with seed `42` and **no separate outgroup** (`--no-outgroup`) so all genome labels match `tree.nwk` leaves one-to-one.
- Six-column simplified BEDs, pairwise and self alignments via `mockblast`, and `power3` collinearity files.
- Multigenome backbone atoms (`pancake multigenome` frozen defaults), sequence evidence tables, contiguous ancestral reconstruction, and three self-contained HTML reports.

## Complete Verified Script

Paste the block below into your shell while inside `my_quickstart`:

```bash
#!/usr/bin/env bash
set -euo pipefail

export WORK="$PWD/quickstart_work"
mkdir -p "$WORK/beds" "$WORK/blast" "$WORK/coll" "$WORK/evidence" "$WORK/reports"

# 1. Simulate a rooted species tree with one lineage-specific WGD.
pancake sim --out "$WORK/sim" --seed 42 --species 5 --chromosomes 4 \
  --min-genes 50 --max-genes 70 --force-wgd Sp2 --wgd-prob 0 --no-outgroup

# 2. Convert GFF3 annotations to 6-column simplified BEDs.
python - <<'PY'
import os
from pathlib import Path
from pancake.coll.io import bed_from_gff

work = Path(os.environ["WORK"])
for fa in sorted((work / "sim").glob("*.fasta")):
    sp = fa.stem
    bed = bed_from_gff(work / "sim" / f"{sp}.gff3")
    bed.to_csv(work / "beds" / f"{sp}.bed", sep="\t", index=False)
PY

# 3. Plan all pairwise + self comparisons (self-collinearity feeds blind WGD screening).
pancake pairs --beds-dir "$WORK/beds" --tree "$WORK/sim/tree.nwk" \
  --strategy full --out "$WORK/pairs.tsv" -v

# 4. Homology tables with mockblast, then pairwise collinearity.
tail -n +2 "$WORK/pairs.tsv" | while IFS=$'\t' read -r g1 g2 _rest; do
  if [[ "$g1" == "$g2" ]]; then
    pancake mockblast --fasta "$WORK/sim/${g1}.fasta" --gff "$WORK/sim/${g1}.gff3" \
      --out "$WORK/blast/${g1}__${g2}.tsv"
    if pancake coll --bed "$WORK/beds/${g1}.bed" \
      --blast-file "$WORK/blast/${g1}__${g2}.tsv" \
      --impl power3 --out-prefix "$WORK/coll/${g1}__${g2}"; then
      echo "self collinearity retained: $g1"
    else
      rm -f "$WORK/coll/${g1}__${g2}.coll" "$WORK/coll/${g1}__${g2}.blockinfo"
      echo "self collinearity skipped (no non-identity paralog blocks): $g1"
    fi
  else
    pancake mockblast --fasta "$WORK/sim/${g1}.fasta" --gff "$WORK/sim/${g1}.gff3" \
      --fasta2 "$WORK/sim/${g2}.fasta" --gff2 "$WORK/sim/${g2}.gff3" \
      --out "$WORK/blast/${g1}__${g2}.tsv"
    pancake coll --bed "$WORK/beds/${g1}.bed" --bed2 "$WORK/beds/${g2}.bed" \
      --blast-file "$WORK/blast/${g1}__${g2}.tsv" \
      --impl power3 --out-prefix "$WORK/coll/${g1}__${g2}"
  fi
done

# 5. Keep only pairs that actually produced a .coll file for multigenome.
python - <<'PY'
import os
from pathlib import Path

work = Path(os.environ["WORK"])
rows = []
for line in (work / "pairs.tsv").read_text().splitlines()[1:]:
    if not line.strip():
        continue
    a, b = line.split("\t")[:2]
    if (work / "coll" / f"{a}__{b}.coll").is_file():
        rows.append(f"{a}\t{b}")
(work / "pairs.coll.tsv").write_text("genome1\tgenome2\n" + "\n".join(rows) + "\n")
PY

# 6. Multigenome backbone modeling (frozen defaults).
pancake multigenome \
  --beds-dir "$WORK/beds" \
  --coll-dir "$WORK/coll" \
  --pairs "$WORK/pairs.coll.tsv" \
  --tree "$WORK/sim/tree.nwk" \
  --out "$WORK/multigenome" -v

pancake provenance --verify "$WORK/multigenome/run_manifest.json"

# 7. Optional sequence evidence (label and output prefix must use the genome label).
for fa in "$WORK"/sim/*.fasta; do
  sp="$(basename "$fa" .fasta)"
  pancake evidence \
    --fasta "$fa" \
    --label "$sp" \
    --bed "$WORK/beds/${sp}.bed" \
    --bed-chromosomes-only \
    --telomere-motif TTTAGGG \
    --assembly-level chromosome \
    --out-prefix "$WORK/evidence/${sp}"
  pancake provenance --verify "$WORK/evidence/${sp}.manifest.json"
done

# 8. Contiguous ancestral reconstruction (toy block threshold 25; real default is 120).
pancake kar-bridge \
  --run-dir "$WORK/multigenome" \
  --tree "$WORK/sim/tree.nwk" \
  --spanning-coll-dir "$WORK/coll" \
  --bed-dir "$WORK/beds" \
  --evidence-dir "$WORK/evidence" \
  --min-block-columns 25 \
  --out "$WORK/ancestral"

# 9. Self-contained offline HTML reports.
pancake report atlas \
  --run-dir "$WORK/multigenome" \
  --out "$WORK/reports/qc_atlas.html"
pancake report evolution \
  --run-dir "$WORK/multigenome" \
  --tree "$WORK/sim/tree.nwk" \
  --spanning-coll-dir "$WORK/coll" \
  --bed-dir "$WORK/beds" \
  --evidence-dir "$WORK/evidence" \
  --min-block-columns 25 \
  --ancestral-out "$WORK/reports/ancestral" \
  --out "$WORK/reports/evolution.html"
pancake report filmstrip \
  --report "$WORK/reports/evolution.html" \
  --out "$WORK/reports/filmstrip.html"

# 10. Check run linkage between ancestral JSON and upstream multigenome manifest.
python - <<'PY'
import json, os
from pathlib import Path

work = Path(os.environ["WORK"])
kar = json.loads((work / "ancestral/karyotype_evolution.json").read_text())
mg = json.loads((work / "multigenome/run_manifest.json").read_text())
assert kar["meta"]["upstream_run_id"] == mg["run_id"]
print("root CARs:", kar["nodes"][kar["root"]]["n_chromosomes"],
      "evidence:", kar["meta"]["sequence_evidence_input"],
      "upstream run_id:", mg["run_id"])
PY
```

Save it as `run_quickstart.sh` and run `bash run_quickstart.sh`, or paste directly into bash.

## What Happens at Each Step (and Why the Script Looks Like This)

1. **`pancake sim` (`--no-outgroup`)**: produces `sim/tree.nwk`, `sim/Sp1.fasta` … `sim/Sp5.fasta` and matching `.gff3` files. It also writes `sim/truth/`, which reconstruction never reads. `Sp2` is diploidized-WGD here (8 chromosomes like `A_1`, `A_2`, `B_1`, `B_2`…), so its self-comparison has genuine non-identity paralog blocks.
2. **BED conversion**: `bed_from_gff` reads GFF features and emits a headered six-column TSV (`chr, gene_id, start, end, strand, order`) with `order` 1-based per chromosome.
3. **`pancake pairs --strategy full`**: writes a headered five-column TSV (`genome1, genome2, pair_type, strategy, stage`) including self pairs. Self-collinearity supplies the within-genome duplicate blocks needed for copy-aware modeling.
4. **Self `coll` failures on diploid toy genomes are expected and handled**: `pancake coll` in self mode (no `--bed2`) removes identity self-hits (`gene1 == gene2`). Because simulated diploid `Sp1` has no duplicate root genes with identical CDS sequence, all remaining hits are filtered out and `coll` exits non-zero with `no usable BLAST rows`. The script deletes any partial output for that pair and moves on. On real genomes (or simulated WGD genomes like `Sp2`), natural paralogs yield self blocks.
5. **Reconciling `pairs.coll.tsv`**: passing `--pairs` to `pancake multigenome` turns on strict pair checking — every pair listed in `--pairs` must have a matching `.coll` file, or `multigenome` aborts. Because four self pairs were skipped above, Step 5 writes a filtered two-column `genome1`/`genome2` TSV containing only the pairs that actually produced `.coll` (11 pairs here: 10 cross + 1 self).
6. **Absolute paths for provenance**: every path passed to `multigenome` uses `$WORK` (which is `$PWD/quickstart_work`, an absolute path). `pancake provenance --verify` resolves recorded relative input paths against the **manifest's directory**; absolute paths avoid false `inputs: missing ...` errors. `multigenome` records SHA-256 digests for all input BEDs, `.coll`, and `.blockinfo` files and for its output files.
7. **Evidence naming**: `pancake evidence` defaults `--label` to the literal string `"genome"`. The script passes `--label "$sp"` and `--out-prefix .../evidence/${sp}`, producing `evidence/<sp>.assembly_qc.tsv`, `evidence/<sp>.its_candidates.tsv`, `evidence/<sp>.centromere_candidates.tsv`, `evidence/<sp>.telomeres.bed`, and `evidence/<sp>.manifest.json`. This matches how `kar-bridge` locates evidence files. Because simulated chromosomes use simple `A`, `B`… labels and `--bed` is supplied, evidence chromosome IDs map cleanly onto BED labels (`evidence: loaded`).
8. **Why `--min-block-columns 25` here**: the production default is `120` reference columns per macro-block, sized for real genome-scale syntenic blocks. This toy scenario has only ~260 root genes across 4 protochromosomes, so a 120-column minimum would discard nearly all macro-blocks. Lowering only this threshold to `25` makes the structural demonstration visible; it is not a tuned accuracy claim.
9. **Three HTML reports**: all are self-contained files with embedded templates and data that open offline in a browser (no web server required).

## Outputs to Inspect

| Path under `quickstart_work/` | Contents |
| --- | --- |
| `multigenome/run_manifest.json` | Schema-2 provenance manifest (`run_id`, parameters, input/output SHA-256, git/runtime info) |
| `multigenome/atlas_meta.json` | Compact summary of resolved pair strategy, active blocks, atom count, wall time, and peak RSS |
| `multigenome/atoms.tsv`, `columns.tsv`, `backbone.json` | Backbone atomization and column-model outputs |
| `multigenome/adjacency_plain/` | Signed-extremity adjacency export (`extremity_transitions.tsv`, `segments.tsv`, `junctions.tsv`, `micro_inversions.tsv`, `adjacency_export.json`) |
| `ancestral/karyotype_evolution.json` | Reconstructed node CARs, branch events, color frames, and full audit `meta` |
| `ancestral/multigenome.ancestors_by_node.tsv`, `multigenome.events_by_branch.tsv` | Tabular per-node family composition and per-branch summary events |
| `ancestral/adjacency_conflicts.tsv` | Accepted/candidate adjacency conflicts (present on the contiguous route) |
| `ancestral/sequence_evidence_audit.tsv` | Per-branch event sequence-evidence audit (present when evidence was loaded) |
| `reports/qc_atlas.html` (+ `qc_atlas.summary.json`, `qc_atlas.coverage_gaps.tsv`) | Backbone QC report and companion summary tables |
| `reports/evolution.html` | Interactive karyotype evolution report |
| `reports/filmstrip.html` | Branch-intermediate filmstrip view derived from the evolution report |

To open the reports from a headless remote machine, copy the three `.html` files locally with `scp` (they do not need sibling directories to render the embedded data).

## Important Interpretation Caveat

For seed `42`, `--force-wgd Sp2`, and `--min-block-columns 25`, this toy script's root `n_car` is **not** a benchmark of reconstruction accuracy — you will see fewer macro CARs than the 4 simulated protochromosomes because toy blocks are short and heavily rearranged relative to gene count. That is expected behavior under hard thresholding, not a software error. Never treat a quickstart CAR count as a validation metric.

For quantitative closed-loop scoring against simulator truth (ARI, V-measure, event precision/recall/F1, breakpoint error, and Hard Rule #7 tie honesty), use the dedicated evaluator and benchmark script described in [Simulation and Evaluation](Simulation-and-Evaluation.md).

## Cleanup

Remove the generated scratch directory when finished:

```bash
rm -rf "$WORK"
```
