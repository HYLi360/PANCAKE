# Inputs and Conventions

Most failed runs trace back to four things: label type coercion, BED/protein ID mismatch, species-tree leaf labels not matching genome labels, or relative path assumptions. This page defines each contract precisely.

## 1. Labels Are Literal Text

Chromosome identifiers and gene identifiers are treated as strings everywhere in PANCAKE's labeled readers (`pancake.coll.io.read_bed`, `read_table`, pair-plan readers, and `ploidy.tsv` loader):

- Chromosome `"01"` is not `"1"`.
- Chromosome `"1"` stays `"1"`, even when every chromosome label looks numeric.
- Gene ID `"NA"`, `"null"`, or `"nan"` is a literal identifier, not a missing value.

Practical consequences:

- Keep genome/species labels consistent across BED filenames, protein filenames, tree leaves, `--label` on `evidence`, and `ploidy.tsv`. Do not put whitespace in genome labels; labels must never contain `/` and should avoid `|` and `__` (see [Naming Restrictions](#naming-restrictions)).
- If you prepare BED or TSV files in Python, read with `pancake.coll.io.read_bed` / `read_table`, or pass explicit `dtype=str, keep_default_na=False` for label columns in your own code.
- `.blockinfo` files are plain tab-separated tables that start with their column header when written by current PANCAKE readers/writers; legacy WGDI `.blockinfo` files with a leading `#` comment block are also readable because readers skip `#` lines. Do not byte-compare or SHA-256-match `.blockinfo` files across the preamble format change (see project Hard Rule #8).

### Naming Restrictions

- **Never contain `/` or whitespace**: labels are embedded in filenames like `{A}__{B}.coll` and `{A}__{B}.tsv`.
- **Avoid `__` inside a genome label**: pair files separate the two labels with a double underscore `{A}__{B}`; `multigenome` and Stage-2 pair helpers split stems on the first `__`. Use a single underscore (`_`) or a hyphen (`-`) inside genome labels instead.
- **Avoid `|` inside genome labels**: `pancake diamond` internally prefixes DIAMOND sequence IDs as `{tag}|{gene_id}` during target batching and splits on `|` when demultiplexing.

## 2. Genome Labels and Species Tree (`tree.nwk`)

`--tree` on `pairs`, `multigenome`, `kar-bridge`, and `report evolution` accepts either a path to a Newick file or a literal Newick string (aliases: `--tree-newick` on reconstruction commands).

Requirements for clean runs:

- Use a **rooted** Newick tree ending in `;`. Dichotomies and polytomies are both supported.
- **Every leaf label in `tree.nwk` that participates in the analysis must exactly equal a genome label** in your BED directory / `panel.tsv`. For example, labels like `Arabidopsis_thaliana` must not be abbreviated to `Ath` in one file and spelled out in another.
- Internal node names are not strictly required (`TreeNode.ensure_node_names()` assigns missing names), but naming internal clades (for example `Anc1`, `Brassicodae`) makes `--refine-nodes`, branch tables, and event interpretation much easier to read. Names in `ploidy.tsv` branch-event rows must match internal node labels or leaf labels in the tree.
- Basal outgroups: when `--tree` is supplied, PANCAKE infers basal outgroups from tree asymmetry unless you override them with `--outgroup Sp1 [Sp2 ...]` or disable inference with `--no-outgroup`. `--outgroup` in `multigenome`/`kar-bridge` isolates basal outgroups so outgroup-ingroup disagreement is not used to refute ingroup synteny.
- With `pancake sim`, note that by default the simulated `tree.nwk` contains the ingroup leaves while the basal outgroup is written separately as `Outgroup.fasta` / `Outgroup.gff3`. For a simple one-file tutorial tree, pass `--no-outgroup` to `sim` (as in the Quickstart). If you include `Outgroup` as an extra genome, construct a combined Newick tree with an explicit root clade containing `Outgroup` (as the closed-loop evaluator does) and make sure every included genome has a leaf in the tree you pass downstream.

## 3. Protein FASTA for `pancake diamond`

`pancake diamond` runs `diamond blastp` on per-genome protein FASTA files. It discovers files in `--proteins-dir` named `<label>.faa`, `.fa`, `.pep`, optionally gzipped (`.gz`), or explicit `--protein LABEL=PATH` mappings, or `--panel-tsv` with `label` and `protein` columns.

Preparation rules that matter:

- Use **one representative protein per gene locus** (longest isoform or canonical transcript). Keeping every splice isoform inflates paralog hits, multiplies WGD copy ambiguity, and wastes DIAMOND time.
- Sequence headers are matched to BED `gene_id`. Do not mix protein-accession headers (`XP_...`) with gene-ID BED labels (`LOC...` or numeric gene IDs) without converting one side. `pancake diamond` strips its internal `{tag}|` prefix before writing `{A}__{B}.tsv`, so the IDs in `{A}__{B}.tsv` are exactly your FASTA sequence IDs after `>` (first whitespace-delimited token).
- Header lines may contain descriptions after whitespace, which DIAMOND treats as out-of-band description text; PANCAKE matches the primary identifier token.

### Critical Pre-Flight Check: BED and Protein ID Overlap

Before running DIAMOND on real genomes, verify that BED `gene_id` values overlap the protein FASTA IDs:

```bash
python - "$BED" "$PROT_FAA" <<'PY'
import sys
from pancake.coll.io import read_bed

bed_path, faa_path = sys.argv[1], sys.argv[2]
bed_ids = set(read_bed(bed_path)["gene_id"].astype(str))
prot_ids = set()
import gzip
opener = gzip.open if faa_path.endswith(".gz") else open
with opener(faa_path, "rt", encoding="utf-8", errors="replace") as fh:
    for line in fh:
        if line.startswith(">"):
            prot_ids.add(line[1:].split()[0])

inter = bed_ids & prot_ids
print(f"BED genes: {len(bed_ids)}, protein IDs: {len(prot_ids)}, overlap: {len(inter)}")
if not bed_ids or len(inter) / len(bed_ids) < 0.5:
    raise SystemExit("ID mismatch: BED gene_id and protein FASTA ID namespaces differ")
PY
```

## 4. Simplified BED Format

`simplified BED` is a **tab-separated text file with a header row** and at least these six columns:

```text
chr	gene_id	start	end	strand	order
1	G0001	1201	5320	+	1
1	G0002	6105	9030	-	2
01	G0003	11000	13500	+	1
```

| Column | Meaning | Rules |
| --- | --- | --- |
| `chr` | Chromosome / sequence label | Literal text (`01` preserved); ideally no spaces |
| `gene_id` | Gene identifier | Literal text; must match alignment query/subject IDs (usually protein FASTA IDs for `diamond`/`coll`) |
| `start`, `end` | Physical gene span carried from the GFF (`start`/`end` integers) | In `bed_from_gff`, GFF 1-based start and end values are carried over directly; keep them positive and monotonically sortable per chromosome |
| `strand` | `+` or `-` | Literal text column (`strand` is read as string) |
| `order` | Gene position along its chromosome | Integer, **1-based** (`1, 2, 3, ...` per `chr`, contiguous in genomic order) |

Additional trailing columns (for example `orig_id`) are tolerated by `read_bed` because it reads the table by header name and converts the label columns `chr`, `gene_id`, and `strand` to literal strings. Writing the clean six-column header above is recommended for portability.

### Option A: Let `pancake coll` read GFF3 directly

For `pancake coll` only, you can skip pre-building BED and pass `--gff Sp1.gff3` (and `--gff2 Sp2.gff3` for cross-genome runs). Internally `bed_from_gff` chooses gene IDs overlap-driven against the alignment IDs:

1. Tries `mRNA` features keyed by `ID=...`.
2. If those IDs do not overlap the alignment query/subject IDs, falls back to `CDS` features folded into one min-start/max-end span per `protein_id` (or `Name`) — handling NCBI `annotwriter` GFFs where mRNA `ID` is a transcript ID and DIAMOND echoes protein accessions.

`pancake coll` still writes `.coll` and `.blockinfo` outputs and does not write a pre-built `.bed` file for you. Downstream `multigenome`, `evidence`, `kar-bridge`, and `provenance` work most smoothly when you standardize on `<genome>.bed` files.

### Option B: Build BEDs Once and Reuse Them

Build standardized six-column BEDs for all genomes (choose the mapping explicitly for non-NCBI GFFs):

```bash
mkdir -p work/beds
python - <<'PY'
from pathlib import Path
from pancake.coll.io import bed_from_gff

for gff in sorted(Path("work/gff3").glob("*.gff3")):
    sp = gff.stem
    # Default tries mRNA ID then CDS protein_id/Name. For GFFs keyed by gene ID
    # on CDS/ gene rows where protein IDs differ, specify feature_type/id_attr
    # explicitly and ensure protein FASTA headers use the same gene_id.
    bed = bed_from_gff(gff)
    bed.to_csv(Path("work/beds") / f"{sp}.bed", sep="\t", index=False)
PY
```

If your protein FASTA headers are **gene IDs** (common after custom proteome filtering) and your GFF `mRNA ID` is a transcript ID, build from `CDS` `Parent` or `gene_id` mapping in your annotation toolchain so `gene_id` in BED equals the protein FASTA ID — do not rely on filename order. After building BEDs, run the overlap check from Section 3 on every genome.

### Coordinates Summary

- `order` is 1-based gene rank (`gene_order` coordinate system); contiguous runs in `.coll` refer to ordered gene positions.
- `start`/`end` are physical span coordinates used for span/intersection and bp-coordinate mapping (`bp` coordinate system); where a table states `coordinate_system`, read it as either `gene_order` or `bp` (or `family_order` in `ancestors_by_node.tsv`) and interpret relative to the stated reference node or genome.

## 5. Ploidy / WGD Annotations (`ploidy.tsv`)

Pass `--ploidy work/ploidy.tsv` to `pairs`, `diamond`, `multigenome`, `kar-bridge`, and `report evolution`. It is **optional**.

`load_ploidy_annotations` (`pancake/family/epoch.py`) reads a headered TSV with `pd.read_csv(..., sep="\t", dtype=str, keep_default_na=False)` and accepts **two schemas**.

### Schema A: Branch-event format (recommended when WGD placement on the tree is known)

Required/used columns: `parent_node`, `child_node`, `event`, `copies`; optional `epoch`, `source` (any column order works, since lookup is by column name):

```text
event	parent_node	child_node	epoch	copies	source
WGD	Brassicodae	ACBK	post_WGD	2	curation
rho	Panicoideae	Zea_mays	rho	2	literature
```

### Schema B: Label/scope format

Used when events are labeled by target label and scope. Columns used: `label` (child/target label), `scope` (parent/scope), `event`, `copies`, plus optional `event_epoch` and `source`:

```text
label	scope	event	copies	event_epoch	source
Zea_mays	Panicoideae	WGD	2	rho	curation
```

### Row filtering and copy semantics

- A row counts as a ploidy event only if `copies` is an integer `> 1` **or** `event` contains one of: `wgd`, `wgt`, `tetraploid`, `hexaploid`, `octoploid`, `polyploid`, `triplication` (case-insensitive). Non-event rows are ignored. The header-only `ploidy.tsv` files in several diploid benchmarks are valid empty models.
- `copies` is the chromosome copy multiplier (2 for a diploidizing WGD, 4 for a tetraploidization, etc.); if blank for an event row, it is inferred from the event token.
- When `--tree` is given, branch events propagate to descendant leaves via `PloidyModel.genome_copies(tree_newick)`, and propagated copy numbers take the maximum with existing per-genome copy values. If `--tree` is omitted on `multigenome`, explicit label events multiply `copies` on matching genome labels directly.

### Prior-informed vs. blind runs

| Mode | How to invoke | Effect |
| --- | --- | --- |
| Prior-informed WGD | Pass `--ploidy` and/or `--wgd-genome SpX` to `pairs` and `diamond` (and `multigenome`/`kar-bridge` as appropriate) | Polyploid genomes keep self-pairs in `auto`/`no_scaff_noself` pairing, DIAMOND `fast` preset auto-raises `-k` to 10 for those genomes/batches, and `multigenome` sets `genome_copies` from the model |
| 100% blind (no ploidy prior) | Omit `--ploidy` and `--wgd-genome` on `multigenome`/`kar-bridge`; plan self-pair-inclusive comparisons (`pairs --strategy full` on small/medium panels, or audit pair graphs) | `multigenome` keeps `allow_copies=True` and `copy_genomes=<all labels>` by default and derives copy slots from multi-copy block profiles and self-collinearity. Without `--ploidy`/`--wgd-genome`, `_resolve_wgd_copies` defaults all genomes to copy count 1 for pair planning — so `auto` pairing drops self pairs! |

The blind-run row above is an important operational trap: `pairs --strategy auto` chooses `no_scaff_noself` for `N <= 12` and `keep_polyploid_self=True` only protects genomes marked polyploid via `copies > 1`. If you omit `ploidy.tsv` and still want self-collinearity evidence for blind WGD detection, use `--strategy full` (or otherwise ensure needed self pairs are included in your pair list).

## 6. Optional `panel.tsv` Tables

`pairs`, `diamond`, and `multigenome` accept `--panel-tsv panel.tsv` as an alternative to directory scanning:

- Required columns: `label` and the resource column for that command — `bed` for `pairs`/`multigenome`, `protein` for `diamond`. `multigenome` CDS inputs are supplied separately via `--cds-dir` or explicit `--cds LABEL=PATH` flags (not read from the `panel.tsv` `cds` column).
- **Relative path resolution:** `_load_labeled_paths` converts each `bed`/`protein` cell with `Path(target)` directly — **relative to the current working directory**, not relative to `panel.tsv`'s folder. Run commands from a consistent working directory (preferably the repository or panel root) and store paths relative to that root, or use absolute paths.
- Explicit `--bed LABEL=PATH` or `--protein LABEL=PATH` flags override same-label entries loaded from `--panel-tsv` or a directory.

## 7. Chromosome Maps for Sequence Evidence (`--chr-map`)

When an assembly FASTA uses sequence accessions (for example `CM000001.1` or `NC_...`) or scaffold IDs while your BED uses canonical chromosome labels (`1`, `01`, `Chr1`), pass `--chr-map` to `pancake evidence`:

- Formats supported by `load_evidence_chr_map` (`pancake/evidence/scanner.py`):
  - NCBI `assembly_report.txt` (maps nuclear assembled-molecule accessions, RefSeq and GenBank, to `Assigned-Molecule`, dropping organellar molecules; falls back to scaffold rows only when the assembly has no chromosome-level rows).
  - Headerless two-column TSV `raw_fasta_id<TAB>canonical_chr` (extra columns ignored), or a headered two-column TSV using recognized source/destination header names such as `source_chr`/`coll_chr` or `fasta_chr`/`bed_chr`.
- **`--chr-map` on `pancake evidence` pre-maps sequence IDs at FASTA load time.** All four evidence output tables (`telomeres.bed`, `its_candidates.tsv`, `centromere_candidates.tsv`, `assembly_qc.tsv`) then carry canonical BED chromosome labels, and downstream `kar-bridge` matches them by exact label (step 1 of `_resolve_evidence_chr_map`).
- Sidecar files are only needed when evidence tables were generated **without** pre-mapped chromosome labels: downstream `kar-bridge` also checks for `<evidence-dir>/<sp>.chr_map.tsv` or `<evidence-dir>/<sp>.assembly_report.txt` before falling back to normalized chromosome-number crosswalks or physical-length isomorphism. `pancake evidence` does not write a `.chr_map.tsv` file itself. See [Troubleshooting](Troubleshooting.md) for `assembly_mismatch` diagnostics.

## 8. Alignment File Requirements for `coll`

`pancake coll --blast-file` expects a tabular BLAST outfmt-6-compatible TSV (at least the standard 12 columns; `blast_from_tsv` reads columns 1, 2, 11, 12 for `gene1`, `gene2`, `evalue`, `bitscore`).

- `pancake diamond` by default runs DIAMOND's faster 4-column score-only mode and **pads the eight unused columns with zeros to emit standard 12-column `{A}__{B}.tsv` files**. Therefore `coll` can consume `pancake diamond` output directly. Do not strip or reshape those files with a column-cut tool before `coll`.
- For cross-genome comparisons, `coll` automatically checks query/subject orientation against `--bed`/`--bed2` and transposes the alignment sides if needed (printing a note when it does).
