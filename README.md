# PANCAKE — PAN-Chromosome Ancestor Karyotype Engine

Automated ancestral chromosome karyotype reconstruction from genome assemblies: collinearity-driven, multigenome backbone-based, and sequence-evidence audited.

PANCAKE infers ancestral chromosome karyotypes at every internal node of a rooted species tree and identifies branch-level karyotype-evolution events (fusions, fissions, inversions, reciprocal translocations, and whole-genome duplications) on a single deterministic pipeline—replacing manual lens reordering, hand color picking, and manual EEJ/NCF/RTA classification.

- **Architecture & Algorithm Spec:** [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md)
- **Full Operations Manual (Wiki):** [docs/wiki/Home.md](docs/wiki/Home.md)
- **Cross-Kingdom Benchmarks & Evaluation Protocols:** [benchmarks/README.md](benchmarks/README.md)

---

## Installation

PANCAKE requires **Python ≥ 3.10** and a C compiler for the Cython kernels (`_powercoll.pyx`, `_ng86.pyx`). For real-genome production pipelines, install [DIAMOND](https://github.com/bbuchfink/diamond) on `PATH`.

```bash
uv venv
uv pip install -e . --group dev    # builds the Cython kernels
```

Or with standard `pip`:

```bash
python -m venv .venv
.venv/bin/python -m pip install -e .
```

A pure-Python DP fallback keeps the collinearity engine importable when compiled extensions are absent. See [docs/wiki/Installation-and-Runtime.md](docs/wiki/Installation-and-Runtime.md) for wheel builds, threading (`-t/--threads`, `PANCAKE_THREADS`), and DIAMOND setup.

---

## Production Pure-CLI Pipeline

The mainline reconstruction workflow takes protein FASTAs, simplified 6-column BEDs (`chr`, `gene_id`, `start`, `end`, `strand`, `order`), a rooted Newick species tree, and an optional `ploidy.tsv`:

```bash
# 1. Pair planning (auto: all-pairs for N <= 12; clade_hub sparse graph for N > 12)
pancake pairs --beds-dir work/beds --tree work/tree.nwk --strategy auto --out work/pairs.tsv -v

# 2. Target-batched lossless 4-column DIAMOND (SHA-256 cache validated; add --has-wgd for polyploids)
pancake diamond --proteins-dir work/proteins --pairs work/pairs.tsv \
    --out-dir work/blast --preset fast --workers 4 --threads-per-worker 4 -vv

# 3. Pairwise collinearity (WGDI-compatible .coll and plain-TSV .blockinfo)
pancake coll --bed work/beds/Sp1.bed --bed2 work/beds/Sp2.bed \
    --blast-file work/blast/Sp1__Sp2.tsv --impl power3 --out-prefix work/coll/Sp1__Sp2

# 4. Multigenome backbone modeling (frozen default: backbone + orthology_quota, scale 8)
pancake multigenome --beds-dir work/beds --coll-dir work/coll --pairs work/pairs.tsv \
    --tree work/tree.nwk --out work/run_k8 -vv

# 5. Optional single-genome sequence-evidence scan (auto telomeres, H2H-ITS, centromeres, assembly QC)
pancake evidence --fasta work/assemblies/Sp1.fasta --label Sp1 --bed work/beds/Sp1.bed \
    --telomere-motif auto --assembly-level chromosome --out-prefix work/evidence/Sp1

# 6. Contiguous ancestral karyotype reconstruction (default --skeleton contiguous)
pancake kar-bridge --run-dir work/run_k8 --tree work/tree.nwk \
    --spanning-coll-dir work/coll --bed-dir work/beds --evidence-dir work/evidence \
    --out work/ancestral -vv
```

### Offline HTML Reports and Provenance Verification

Self-contained HTML reports consume finished run directories directly and ship their templates inside the package:

```bash
pancake report atlas --run-dir work/run_k8 --out work/reports/qc.html
pancake report evolution --run-dir work/run_k8 --tree work/tree.nwk \
    --spanning-coll-dir work/coll --evidence-dir work/evidence \
    --out work/reports/evolution.html --svg work/reports/evolution.svg
pancake report filmstrip --report work/reports/evolution.html \
    --out work/reports/filmstrip.html

pancake provenance work/run_k8/run_manifest.json --verify
pancake provenance work/ancestral/run_manifest.json --verify
```

For full production options (sparse pairing, WGD annotations, draft assembly handling, and resource tuning), see [docs/wiki/Real-Panel-Pipeline.md](docs/wiki/Real-Panel-Pipeline.md) and [docs/wiki/Command-Reference.md](docs/wiki/Command-Reference.md).

---

## Quickstart: Closed-Loop Simulation

Verify an installation end-to-end with zero external downloads by simulating a radiation, realizing nucleotide genomes, and running the reconstruction engine blindly on the observable channel:

```bash
# 1. Simulate 5 protochromosomes across 5 species with a WGD on Anc2
pancake sim --out work/smoke --seed 42 --species 5 --chromosomes 5 \
    --force-wgd Anc2 --wgd-prob 0

# 2. Mock protein/CDS alignment on observable FASTA + GFF3 (closed-loop only)
pancake mockblast --fasta work/smoke/Sp3.fasta --gff work/smoke/Sp3.gff3 \
    --out work/smoke/Sp3_self.tsv
pancake mockblast --fasta work/smoke/Sp1.fasta --gff work/smoke/Sp1.gff3 \
    --fasta2 work/smoke/Sp2.fasta --gff2 work/smoke/Sp2.gff3 \
    --out work/smoke/Sp1_Sp2.tsv

# 3. Pairwise collinearity
pancake coll --gff work/smoke/Sp3.gff3 --blast-file work/smoke/Sp3_self.tsv \
    --impl power3 --out-prefix work/smoke/Sp3_self
pancake coll --gff work/smoke/Sp1.gff3 --gff2 work/smoke/Sp2.gff3 \
    --blast-file work/smoke/Sp1_Sp2.tsv --impl power3 \
    --out-prefix work/smoke/Sp1_Sp2
```

`pancake sim` isolates ground truth inside `truth/` (consumed exclusively by `pancake.evaluate`), while exposing only observable assemblies at the scenario root—optionally degraded with sequence divergence, annotation dropout, scaffold fragmentation, telomere collapse, ITS degradation, and chimeric misassemblies. See [docs/wiki/Quickstart-Closed-Loop.md](docs/wiki/Quickstart-Closed-Loop.md) for a complete ~25-second walkthrough through reports and provenance verification.

---

## Pairwise Ks Estimation

`pancake ks` computes Nei-Gojobori (1986) Ka/Ks over `.coll` anchor pairs with protein-guided affine-gap BLOSUM62 alignment and emits WGDI-compatible tables (`id1 id2 ka_NG86 ks_NG86 ...`):

```bash
pancake ks --cds species.cds.fa --coll species_self.coll --out species.ks.tsv
pancake ks --fasta Sp1.fasta --gff Sp1.gff3 --fasta2 Sp2.fasta --gff2 Sp2.gff3 \
    --coll Sp1_Sp2.coll --out Sp1_Sp2.ks.tsv

pancake viz ks --ks Sp1=Sp1.ks.tsv --ks Sp2=Sp2.ks.tsv \
    --out ks_peaks.png --summary ks_peaks.summary.tsv --peaks 1
```

Pairs below `--min-codons` (default 30) are filtered; saturated estimates (`p >= 0.75`) are written as `NaN` with an explicit note rather than infinity.

---

## Core Operating Guarantees

- **Literal-text labels:** Chromosome and gene IDs (`1`, `01`, `NA`) are always compared as literal file text (`pancake.coll.io.read_bed` / `read_table`).
- **`unknown` is never `absent`:** Missing sequence evidence, unscanned tracks, or missing ploidy annotations remain `unknown`.
- **No forced closure:** Weak or symmetrically tied adjacencies remain fragments or open `ambiguous` ties rather than being forcibly merged.
- **Deterministic & auditable:** Every CLI run writes a content-derived SHA-256 manifest verifiable with `pancake provenance --verify`.

---

## Cross-Kingdom Benchmarks and Tests

Run the automated test suite:

```bash
.venv/bin/python -m pytest tests -q
```

Nine cross-kingdom literature benchmarks (5 plant panels spanning polyploids and high rearrangement rates; 4 vertebrate panels up to `N = 34` genomes), fair AGORA 3.1 / DESCHRAMBLER / MGRA2 comparator suites, species-tree NNI perturbation tests, scaling benchmarks, and closed-loop truth evaluations live under [`benchmarks/`](benchmarks/README.md), with machine-readable summary reports in `benchmarks/results/`.

---

## Provenance and License

- `pancake.coll` originates from Thor (Internal Project. `operon_analyze.analyze.coll`, same author, BSD-2-Clause) with WGDI semantics verified against [SunPengChuan/wgdi](https://github.com/SunPengChuan/wgdi) (BSD-2-Clause, credited in module headers).
- `pancake.sim` is an independent implementation following the published karyotype-evolution event vocabulary (EEJ, NCF, RTA/RCT, inversion, fission, WGD). External research-use-only simulators are never imported, bundled, or redistributed—only space-separated text import/export adapters are provided.

Licensed under the **BSD 2-Clause License** — see [LICENSE](LICENSE).
