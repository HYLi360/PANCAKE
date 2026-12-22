#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Mock all-vs-all protein aligner for closed-loop simulator testing.

Two modes:

* **exact** (default): v1 simulator homologs carry *identical*
  sequences, so exact hashing replaces a real aligner — genes are
  grouped by sequence and every shared-sequence pair is emitted;
* **fuzzy** (``--fuzzy``): under observation-layer divergence, sampled
  canonical k-mers vote; genes sharing ≥ ``min_shared`` k-mers pair up.

The output is byte-compatible with what ``pancake coll --blast-file``
reads, so the closed loop exercises the real engine entry point —
swapping in real DIAMOND output later needs no pipeline change.

Not for real data: real diverged homologs need an actual aligner.
"""

from __future__ import annotations

import gzip
from pathlib import Path

from .sequence import revcomp


def _open_fasta_text(path: Path):
    with open(path, "rb") as probe:
        magic = probe.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def read_fasta(
    path: str | Path,
    *,
    chr_map: dict[str, str] | None = None,
    keep_chroms: set[str] | None = None,
) -> dict[str, str]:
    """Read a plain or gzipped FASTA into ``{chr_id: sequence}``.

    Optional ``chr_map`` translates raw FASTA sequence IDs (first whitespace
    token after ``>``) to canonical literal chromosome labels; ``keep_chroms``
    streams past unselected chromosomes without allocating their sequences.
    """
    seqs: dict[str, str] = {}
    header = ""
    keep_cur = True
    chunks: list[str] = []
    with _open_fasta_text(Path(path)) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if header and keep_cur:
                    seqs[header] = "".join(chunks)
                raw_id = line[1:].strip().split()[0]
                header = chr_map.get(raw_id, raw_id) if chr_map is not None else raw_id
                keep_cur = keep_chroms is None or header in keep_chroms
                chunks = []
            elif line and keep_cur:
                chunks.append(line)
    if header and keep_cur:
        seqs[header] = "".join(chunks)
    return seqs


def gene_sequences(fasta_path: str | Path, gff_path: str | Path) -> dict[str, str]:
    """Strand-aware gene sequences keyed by the GFF3 mRNA ``ID``."""
    chromosomes = read_fasta(fasta_path)
    genes: dict[str, tuple[str, int, int, str]] = {}
    with open(gff_path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "mRNA":
                continue
            gene_id = None
            for attr in fields[8].split(";"):
                attr = attr.strip()
                if attr.startswith("ID="):
                    gene_id = attr[3:]
                    break
            if gene_id is None:
                continue
            genes[gene_id] = (fields[0], int(fields[3]), int(fields[4]), fields[6])
    out: dict[str, str] = {}
    for gene_id, (chr_id, start, end, strand) in genes.items():
        seq = chromosomes[chr_id][start - 1 : end]
        out[gene_id] = seq if strand == "+" else revcomp(seq)
    return out


def homology_pairs(
    seqs_a: dict[str, str], seqs_b: dict[str, str] | None = None
) -> list[tuple[str, str, float, float]]:
    """All ordered gene pairs sharing an identical sequence.

    Self mode (``seqs_b is None``): every unordered pair emitted in both
    directions, identity pairs included (the caller filters q==s).
    """
    self_mode = seqs_b is None
    groups: dict[str, list[str]] = {}
    for gene_id, seq in seqs_a.items():
        groups.setdefault(seq, []).append(gene_id)
    if self_mode:
        pairs: list[tuple[str, str, float, float]] = []
        for members in groups.values():
            for i, a in enumerate(members):
                for b in members[i:]:
                    pairs.append((a, b, _bitscore(seqs_a[a]), _evalue(seqs_a[a])))
                    if a != b:
                        pairs.append((b, a, _bitscore(seqs_a[a]), _evalue(seqs_a[a])))
        return pairs
    groups_b: dict[str, list[str]] = {}
    for gene_id, seq in seqs_b.items():
        groups_b.setdefault(seq, []).append(gene_id)
    pairs = []
    for seq, members_a in groups.items():
        members_b = groups_b.get(seq)
        if not members_b:
            continue
        for a in members_a:
            for b in members_b:
                pairs.append((a, b, _bitscore(seq), _evalue(seq)))
    return pairs


def _bitscore(seq: str) -> float:
    return round(len(seq) / 2.0, 1)


def _evalue(seq: str) -> float:
    return max(1e-180, 10 ** (-len(seq) / 100))


# ------------------------------------------------------- fuzzy (diverged)
def _canonical(kmer: str) -> str:
    rc = kmer.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    return kmer if kmer <= rc else rc


def homology_pairs_fuzzy(
    seqs_a: dict[str, str],
    seqs_b: dict[str, str] | None = None,
    k: int = 15,
    samples: int = 24,
    min_shared: int = 2,
) -> list[tuple[str, str, float, float]]:
    """Homology pairs under sequence divergence, via sampled canonical
    k-mer voting (a stand-in for a real aligner's sensitivity).

    Genes sharing ≥ ``min_shared`` of their sampled k-mers are paired.
    Sampled positions are at least ``k`` apart (non-overlapping), so one
    substitution can only kill one vote; with ``k=15`` a 5% substitution
    rate leaves ~46% of k-mers intact — well above the default
    ``min_shared=2``.
    """
    self_mode = seqs_b is None

    def sample(seq: str) -> list[str]:
        n = len(seq)
        if n < k:
            return []
        span = n - k
        stride = max(k, span // max(1, samples))
        positions = list(range(0, span + 1, stride))[:samples]
        return [_canonical(seq[i : i + k]) for i in positions]

    sampled = {gene: sample(seq) for gene, seq in seqs_a.items()}
    if self_mode:
        index: dict[str, list[str]] = {}
        for gene, kmers in sampled.items():
            for kmer in kmers:
                index.setdefault(kmer, []).append(gene)
        votes: dict[tuple[str, str], int] = {}
        for genes in index.values():
            if len(genes) < 2 or len(genes) > 50:
                continue  # low-complexity k-mer: skip
            for i, a in enumerate(genes):
                for b in genes[i:]:
                    if a == b:
                        continue
                    key = (a, b) if a <= b else (b, a)
                    votes[key] = votes.get(key, 0) + 1
        pairs = []
        for (a, b), v in votes.items():
            if v < min_shared:
                continue
            frac = v / samples
            bits = round(min(len(seqs_a[a]), len(seqs_a[b])) * frac / 2.0, 1)
            ev = max(1e-180, 10 ** (-min(len(seqs_a[a]), len(seqs_a[b])) * frac / 100))
            pairs.append((a, b, bits, ev))
            pairs.append((b, a, bits, ev))
        return pairs

    sampled_b = {
        gene: sample(seq) for gene, seq in seqs_b.items()
    }
    index_b: dict[str, list[str]] = {}
    for gene, kmers in sampled_b.items():
        for kmer in kmers:
            index_b.setdefault(kmer, []).append(gene)
    votes = {}
    for a, kmers in sampled.items():
        counts: dict[str, int] = {}
        for kmer in kmers:
            for b in index_b.get(kmer, ()):
                counts[b] = counts.get(b, 0) + 1
        for b, v in counts.items():
            if v >= min_shared:
                frac = v / samples
                bits = round(min(len(seqs_a[a]), len(seqs_b[b])) * frac / 2.0, 1)
                ev = max(
                    1e-180,
                    10 ** (-min(len(seqs_a[a]), len(seqs_b[b])) * frac / 100),
                )
                votes[(a, b)] = (bits, ev)
    return [(a, b, bits, ev) for (a, b), (bits, ev) in votes.items()]


def write_blast_tsv(
    path: str | Path, pairs: list[tuple[str, str, float, float]]
) -> None:
    with open(path, "w", encoding="utf-8") as handle:
        for a, b, bits, ev in pairs:
            length = int(bits * 2)
            handle.write(
                f"{a}\t{b}\t100.0\t{length}\t0\t0\t1\t{length}\t1\t{length}\t"
                f"{ev:.3e}\t{bits}\n"
            )
