#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Spanning-block test for shared fusion breakpoints.

A *fusion-position library* (the WGDI ``-fpd`` artifact) stores one
synthetic chromosome per breakpoint: the ``NumGeneSetsPerSide`` genes left
of the cut followed by the same number right of it, both taken from the
genome that proposed the breakpoint.  A query genome *shares* that
breakpoint when one collinear block against the proposing genome carries at
least ``min_genes_per_side`` anchors from each flank, and both flanks'
dominant query chromosomes agree (otherwise a paralogous block can span
while the true orthologues sit elsewhere).

That is the ``-fd`` criterion of Jiang et al. 2025: with
``-icl comparison=chromosomes`` the alignment is extracted inter-
chromosomally, so a block can only reach both flanks by spanning the cut.
The test is deliberately not a breakpoint *estimator* — it never moves or
re-derives a cut.  It reads existing collinearity for a fixed list of
candidate breakpoints and answers a yes/no question per marker.

Sides are resolved from the anchor genes themselves.  A ``.coll`` header
puts the alphabetically first genome on ``chr1``, so the file name does not
carry the orientation; membership in a flank set decides it.
"""

from __future__ import annotations

import csv
from collections import defaultdict
from collections.abc import Iterable, Mapping, Set as AbstractSet
from dataclasses import dataclass, field
from pathlib import Path

SPANNING_COLUMNS = [
    "marker", "seed_genome", "query_genome", "query_chromosomes",
    "left_chromosome", "right_chromosome", "flanks_consistent", "split_gap",
    "left_anchors", "right_anchors", "block_anchors", "status",
]


@dataclass(frozen=True)
class FusionMarker:
    """One library breakpoint: a marker plus its two gene flanks."""

    marker: str
    seed_genome: str
    left_genes: frozenset[str]
    right_genes: frozenset[str]
    cut_chromosome: str = ""
    cut_order: int | None = None


@dataclass(frozen=True)
class SpanningHit:
    """One marker's best spanning block in one query genome."""

    marker: str
    seed_genome: str
    query_genome: str
    query_chromosomes: tuple[str, ...]
    left_anchors: int
    right_anchors: int
    block_anchors: int
    left_chromosome: str = ""
    right_chromosome: str = ""
    flanks_consistent: bool = False
    split_gap: int | None = None
    status: str = "shared"

    @property
    def score(self) -> tuple[int, int, int]:
        return (min(self.left_anchors, self.right_anchors),
                self.left_anchors + self.right_anchors, self.block_anchors)


@dataclass
class SpanningResult:
    """Per-query outcome of the library test."""

    hits: list[SpanningHit] = field(default_factory=list)
    observed: dict[str, set[str]] = field(default_factory=dict)
    tested_pairs: dict[str, set[str]] = field(default_factory=dict)

    def shared_markers(self, query_genome: str) -> set[str]:
        return {
            hit.marker for hit in self.hits if hit.query_genome == query_genome
        }

    def observed_markers(self, query_genome: str) -> set[str]:
        return self.observed.get(query_genome, set())


def read_fusion_markers(
    gff_path: str | Path, seed_genomes: dict[str, str]
) -> dict[str, FusionMarker]:
    """Read a ``-fpd`` library GFF into markers with resolved flanks.

    ``seed_genomes`` maps marker -> proposing genome (from the ``*.txt``
    fusion-position files).  The library writes each marker as
    ``[left NumGeneSetsPerSide][right NumGeneSetsPerSide]``, so the flank
    split is the row midpoint of that marker's own gene block.

    Library rows name both a synthetic gene (column 2, ``AK1_1s03g001``) and
    the seeding genome's original gene (column 7, ``chi2s3g02108``).  Flanks
    are keyed by the **original** gene: a ``-fd`` alignment may report either
    id, and the original is the one shared with the panel's own tables.
    """
    rows: dict[str, list[tuple[int, str, str]]] = defaultdict(list)
    with open(gff_path, encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 7:
                continue
            rows[fields[0]].append((int(fields[5]), fields[1], fields[6]))
    markers: dict[str, FusionMarker] = {}
    for marker, entries in rows.items():
        entries.sort()
        half = len(entries) // 2
        seed_genome = seed_genomes.get(marker, "")
        if not seed_genome:
            raise ValueError(f"marker {marker!r} has no seed genome")
        markers[marker] = FusionMarker(
            marker=marker,
            seed_genome=seed_genome,
            left_genes=frozenset(gene for _o, _s, gene in entries[:half]),
            right_genes=frozenset(gene for _o, _s, gene in entries[half:]),
        )
    return markers


def read_library_gene_aliases(gff_path: str | Path) -> dict[str, str]:
    """synthetic library gene id -> seeding genome's original gene id."""
    aliases: dict[str, str] = {}
    with open(gff_path, encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 7:
                continue
            aliases[fields[1]] = fields[6]
    return aliases


def read_marker_table(path: str | Path) -> dict[str, FusionMarker]:
    """Read a marker table written by ``build_markers_from_fusion_points``.

    Columns: ``marker seed_genome cut_chromosome cut_order left_genes
    right_genes`` with comma-separated gene ids.  This is the interchange
    format for *automatically proposed* markers; the ``-fpd`` library GFF is
    read by :func:`read_fusion_markers`.
    """
    markers: dict[str, FusionMarker] = {}
    with open(path, encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            left = [gene for gene in row["left_genes"].split(",") if gene]
            right = [gene for gene in row["right_genes"].split(",") if gene]
            markers[row["marker"]] = FusionMarker(
                marker=row["marker"],
                seed_genome=row["seed_genome"],
                left_genes=frozenset(left),
                right_genes=frozenset(right),
                cut_chromosome=row.get("cut_chromosome", ""),
                cut_order=(
                    int(row["cut_order"]) if row.get("cut_order") else None
                ),
            )
    return markers


def read_marker_seed_genomes(db_dir: str | Path) -> dict[str, str]:
    """marker -> proposing genome from the ``*.txt`` fusion-position files."""
    seed_genomes: dict[str, str] = {}
    for path in sorted(Path(db_dir).glob("*.txt")):
        genome = path.stem
        if genome in ("command", "fusion_breakpoints.ancestor"):
            continue
        for line in path.read_text(encoding="utf-8").splitlines():
            fields = line.split()
            if len(fields) >= 3:
                seed_genomes[fields[2]] = genome
    return seed_genomes


def read_coll_blocks(
    coll_path: str | Path,
) -> list[tuple[str, str, list[tuple[str, int, str, int]]]]:
    """Return ``[(chr1, chr2, [(gene1, loc1, gene2, loc2)])]``.

    ``chr1`` belongs to the alphabetically first genome, not to the file
    name's first field; the spanning test never relies on either.
    """
    blocks: list[tuple[str, str, list[tuple[str, int, str, int]]]] = []
    current: tuple[str, str, list[tuple[str, int, str, int]]] | None = None
    with open(coll_path, encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n\r")
            if not line:
                continue
            if line.startswith("#"):
                if line.startswith("# Alignment"):
                    chr1, chr2 = line.split()[-2].split("&", 1)
                    current = (chr1, chr2, [])
                    blocks.append(current)
                continue
            if current is None:
                continue
            fields = line.split("\t")
            if len(fields) < 4:
                continue
            current[2].append(
                (fields[0], int(fields[1]), fields[2], int(fields[3]))
            )
    return [block for block in blocks if block[2]]


def load_bed_genes(
    bed_paths: Mapping[str, str | Path],
) -> dict[str, frozenset[str]]:
    """Load exact gene-id sets per genome from simplified-GFF BED files (Rule #8)."""
    from pancake.coll.io import read_bed

    out: dict[str, frozenset[str]] = {}
    for genome in sorted(bed_paths):
        frame = read_bed(bed_paths[genome])
        if "gene_id" in frame.columns:
            col = "gene_id"
        elif "id" in frame.columns:
            col = "id"
        else:
            raise ValueError(f"BED file {bed_paths[genome]} is missing gene_id column")
        out[str(genome)] = frozenset(str(g) for g in frame[col].tolist() if str(g))
    return out


def _gene_genome(gene: str) -> str:
    """Deprecated heuristic genome prefix parser (``chi2s3g02208`` -> ``chi2s``).

    Retained only for legacy compatibility checks.  :func:`spanning_hits` no
    longer filters anchors by gene-ID prefix because standard Phytozome /
    Ensembl Plants identifiers (``Os01g0100100``, ``bst1s1g00001``) do not
    match scientific genome labels; pass ``query_genes`` / ``genome_genes``
    loaded from BED files instead.
    """
    head, separator, tail = gene.rpartition("g")
    if not separator or not tail.isdigit() or not head:
        return ""
    genome = head.rstrip("0123456789")
    return genome if genome and genome != head else ""


def _interval_gap(left: tuple[int, int], right: tuple[int, int]) -> int:
    """Gene-order distance between two half-open-free intervals (0 if touching)."""
    if left[1] < right[0]:
        return right[0] - left[1] - 1
    if right[1] < left[0]:
        return left[0] - right[1] - 1
    return 0


def _best_phase_adjacency(
    left_intervals: list[tuple[int, int, int, int]],
    right_intervals: list[tuple[int, int, int, int]],
) -> tuple[int, int] | None:
    """Smallest phase jump between two flank blocks of one collinear run.

    Intervals are ``(query_lo, query_hi, seed_lo, seed_hi)``.  A phase block
    split leaves the two blocks consecutive in *both* orders, so the query
    gap and the seed gap must agree in sign.  Returns ``(jump, seed_gap)``
    for the best agreeing pair, or ``None`` when no pair agrees.
    """
    best: tuple[int, int] | None = None
    for left in left_intervals:
        for right in right_intervals:
            query_forward = left[1] < right[0]
            query_backward = right[1] < left[0]
            if not query_forward and not query_backward:
                continue
            seed_forward = left[3] < right[2]
            if query_forward != seed_forward:
                continue
            if query_forward:
                jump = right[0] - left[1] - 1
                seed_gap = right[2] - left[3] - 1
            else:
                jump = left[0] - right[1] - 1
                seed_gap = left[2] - right[3] - 1
            candidate = (jump, seed_gap)
            if best is None or candidate < best:
                best = candidate
    return best


def spanning_hits(
    coll_path: str | Path,
    seed_genome: str,
    query_genome: str,
    markers: dict[str, FusionMarker],
    gene_index: dict[str, list[tuple[str, str, str]]],
    min_genes_per_side: int,
    *,
    require_consistent_flanks: bool = True,
    max_split_gap: int | None = None,
    require_phase_adjacency: bool = False,
    max_phase_jump: int = 50,
    query_genes: AbstractSet[str] | None = None,
    seed_genes: AbstractSet[str] | None = None,
) -> tuple[list[SpanningHit], set[str]]:
    """Best spanning call per marker in one ``seed-query`` alignment.

    Only markers proposed by ``seed_genome`` are tested.  When ``query_genes``
    is supplied (loaded from the query genome's BED file via
    :func:`load_bed_genes`), only anchors whose partner gene belongs to
    ``query_genes`` count — guaranteeing exact genome provenance without
    relying on gene-ID naming conventions.  When ``query_genes`` is omitted,
    the caller-supplied pairwise ``coll_path`` is trusted as a
    ``(seed_genome, query_genome)`` alignment (excluding only partner genes
    known to belong exclusively to ``seed_genome`` when ``seed_genome !=
    query_genome``).  ``observed`` holds every tested marker with at least one
    anchor, whether or not it spans.

    ``require_consistent_flanks`` (default) additionally requires the two
    flanks' dominant query chromosomes to agree.  Without it, a paralogous
    block that happens to cover both windows can call a marker shared while
    the true orthologues sit on two different query chromosomes; measured on
    the 14-genome panel that costs 6 false positives on re-used panel
    alignments and 12 on the faithful ``-fd`` path, with no recall gain.

    ``max_split_gap`` is off by default: a split collinearity extract leaves
    the two flanks in separate blocks and the paper's criterion then fails.
    When set, two blocks on the flanks' shared query chromosome are accepted
    if their gene-order gap does not exceed it, and the hit is marked
    ``status="split_block"``.  Measured on the panel the true split cases sit
    at 100-123 genes and every false one at 1236+, so the separation is wide.

    ``require_phase_adjacency`` is the alternative gate and takes precedence
    over ``max_split_gap``: the case is accepted when the right block begins
    where the left block ends in both query and seed order — two consecutive
    phases of one collinear run — with a query-order jump of at most
    ``max_phase_jump``; the hit is then marked ``status="phase_block"``.
    """
    if min_genes_per_side < 1:
        raise ValueError("min_genes_per_side must be positive")
    if max_split_gap is not None and max_split_gap < 0:
        raise ValueError("max_split_gap must be non-negative")
    if max_phase_jump < 0:
        raise ValueError("max_phase_jump must be non-negative")
    best: dict[str, SpanningHit] = {}
    observed: set[str] = set()
    side_counts: dict[str, dict[str, dict[str, int]]] = defaultdict(
        lambda: {"left": defaultdict(int), "right": defaultdict(int)}
    )
    # marker -> side -> chromosome -> [(min query order, max query order)]
    side_intervals: dict[str, dict[str, dict[str, list[tuple[int, int, int, int]]]]] = (
        defaultdict(lambda: {"left": defaultdict(list), "right": defaultdict(list)})
    )
    spanning_chromosomes: dict[str, set[str]] = defaultdict(set)
    spanning_block_sizes: dict[tuple[str, str], int] = defaultdict(int)
    for chr1, chr2, anchors in read_coll_blocks(coll_path):
        counts: dict[str, list[int]] = defaultdict(lambda: [0, 0])
        chromosomes: dict[str, set[str]] = defaultdict(set)
        orders: dict[tuple[str, str], list[int]] = defaultdict(list)
        side_seed_orders: dict[tuple[str, str], list[int]] = defaultdict(list)
        for g1, loc1, g2, loc2 in anchors:
            # Either side of an anchor may hold the seed gene.  Which side is
            # the query is decided by looking the gene up in the marker index
            # first: a library gene id ("AK1_1s03g001") does not encode its
            # own genome name, but a query gene id ("cru1s6g01998") does.
            for (
                seed_gene, other_gene, other_chromosome, query_order, seed_order
            ) in (
                (g1, g2, chr2, loc2, loc1),
                (g2, g1, chr1, loc1, loc2),
            ):
                entries = [
                    entry for entry in gene_index.get(seed_gene, ())
                    if entry[2] == seed_genome
                ]
                if not entries:
                    continue
                if query_genes is not None:
                    if other_gene not in query_genes:
                        continue
                elif seed_genome != query_genome:
                    if seed_genes is not None and other_gene in seed_genes:
                        continue
                    other_entries = gene_index.get(other_gene, ())
                    if other_entries and all(e[2] == seed_genome for e in other_entries):
                        continue
                for marker, side, _marker_seed in entries:
                    observed.add(marker)
                    counts[marker][0 if side == "left" else 1] += 1
                    chromosomes[marker].add(other_chromosome)
                    side_counts[marker][side][other_chromosome] += 1
                    orders[(marker, side)].append(query_order)
                    side_seed_orders[(marker, side)].append(seed_order)
        for marker in {key[0] for key in orders}:
            block_positions = {
                side: orders.get((marker, side), []) for side in ("left", "right")
            }
            left = counts.get(marker, [0, 0])[0]
            right = counts.get(marker, [0, 0])[1]
            spanning = (
                left >= min_genes_per_side and right >= min_genes_per_side
            )
            if spanning:
                for chromosome in chromosomes[marker]:
                    spanning_chromosomes[marker].add(chromosome)
                    spanning_block_sizes[(marker, chromosome)] = max(
                        spanning_block_sizes[(marker, chromosome)], len(anchors)
                    )
            if (
                max_split_gap is not None or require_phase_adjacency
            ):
                for side in ("left", "right"):
                    positions = block_positions[side]
                    if len(positions) < min_genes_per_side:
                        continue
                    if len(chromosomes[marker]) != 1:
                        continue
                    chromosome = next(iter(chromosomes[marker]))
                    seed_positions = side_seed_orders.get(
                        (marker, side), []
                    )
                    # One entry per block.  Phase adjacency relates *two*
                    # blocks, so recording a union across blocks would
                    # collapse the gap the test is looking for.
                    side_intervals[marker][side][chromosome].append(
                        (
                            min(positions), max(positions),
                            min(seed_positions) if seed_positions else 0,
                            max(seed_positions) if seed_positions else 0,
                        )
                    )
            if not spanning or require_consistent_flanks:
                continue
            hit = SpanningHit(
                marker=marker,
                seed_genome=seed_genome,
                query_genome=query_genome,
                query_chromosomes=tuple(sorted(chromosomes[marker])),
                left_anchors=left,
                right_anchors=right,
                block_anchors=len(anchors),
            )
            previous = best.get(marker)
            if previous is None or hit.score > previous.score:
                best[marker] = hit
    if require_consistent_flanks:
        for marker in side_counts:
            left = side_counts[marker]["left"]
            right = side_counts[marker]["right"]
            if not left or not right:
                continue
            left_chromosome, left_anchors = min(
                left.items(), key=lambda item: (-item[1], item[0])
            )
            right_chromosome, right_anchors = min(
                right.items(), key=lambda item: (-item[1], item[0])
            )
            if left_chromosome != right_chromosome:
                continue
            if left_chromosome not in spanning_chromosomes.get(marker, set()):
                # A split extract leaves the flanks in two blocks.  Two
                # optional gates accept such a case; both are off by default
                # because neither reaches usable precision on the panel.
                left_intervals = side_intervals[marker]["left"].get(
                    left_chromosome, []
                )
                right_intervals = side_intervals[marker]["right"].get(
                    right_chromosome, []
                )
                split_gap = None
                if require_phase_adjacency:
                    # Phase-block gate: the right block should begin where the
                    # left block ends, in both query and seed order, so the
                    # two blocks are consecutive phases of one collinear run.
                    phase = _best_phase_adjacency(
                        left_intervals, right_intervals
                    )
                    if phase is None or phase[0] > max_phase_jump:
                        continue
                    split_gap = phase[0]
                elif max_split_gap is not None:
                    gaps = [
                        _interval_gap(left_interval, right_interval)
                        for left_interval in left_intervals
                        for right_interval in right_intervals
                    ]
                    if not gaps or min(gaps) > max_split_gap:
                        continue
                    split_gap = min(gaps)
                else:
                    continue
                best[marker] = SpanningHit(
                    marker=marker,
                    seed_genome=seed_genome,
                    query_genome=query_genome,
                    query_chromosomes=(left_chromosome,),
                    left_anchors=left_anchors,
                    right_anchors=right_anchors,
                    block_anchors=(
                        left_anchors + right_anchors
                    ),
                    left_chromosome=left_chromosome,
                    right_chromosome=right_chromosome,
                    flanks_consistent=True,
                    split_gap=split_gap,
                    status=(
                        "phase_block" if require_phase_adjacency
                        else "split_block"
                    ),
                )
                continue
            best[marker] = SpanningHit(
                marker=marker,
                seed_genome=seed_genome,
                query_genome=query_genome,
                query_chromosomes=(left_chromosome,),
                left_anchors=left_anchors,
                right_anchors=right_anchors,
                block_anchors=spanning_block_sizes[
                    (marker, left_chromosome)
                ],
                left_chromosome=left_chromosome,
                right_chromosome=right_chromosome,
                flanks_consistent=True,
            )
    return sorted(best.values(), key=lambda hit: hit.marker), observed


def spanning_index(
    markers: dict[str, FusionMarker],
    aliases: dict[str, str] | None = None,
) -> dict[str, list[tuple[str, str, str]]]:
    """gene id -> ``[(marker, 'left'|'right', seed genome)]``.

    ``aliases`` maps a synthetic ``-fpd`` gene id to the seeding genome's
    original gene id; both ids then resolve to the same flank, so a ``-fd``
    alignment and a plain panel alignment are read the same way.
    """
    index: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    for marker, entry in markers.items():
        for gene in entry.left_genes:
            index[gene].append((marker, "left", entry.seed_genome))
        for gene in entry.right_genes:
            index[gene].append((marker, "right", entry.seed_genome))
    for synthetic, original in (aliases or {}).items():
        for marker, side, seed_genome in list(index.get(original, ())):
            index[synthetic].append((marker, side, seed_genome))
    return index


def test_fusion_library(
    markers: dict[str, FusionMarker],
    coll_paths: dict[tuple[str, str], str | Path],
    min_genes_per_side: int = 10,
    aliases: dict[str, str] | None = None,
    *,
    require_consistent_flanks: bool = True,
    max_split_gap: int | None = None,
    require_phase_adjacency: bool = False,
    max_phase_jump: int = 50,
    genome_genes: Mapping[str, AbstractSet[str]] | None = None,
) -> SpanningResult:
    """Run the spanning test for every ``(seed, query)`` pair.

    ``coll_paths`` is keyed ``(seed genome, query genome)``; one ``.coll``
    file may legitimately appear under both orientations.  ``aliases`` maps
    ``-fpd`` synthetic gene ids to original gene ids.  Pass ``genome_genes``
    (e.g. from :func:`load_bed_genes`) for exact BED-level query-gene scoping.
    """
    gene_index = spanning_index(markers, aliases)
    if min_genes_per_side < 1:
        raise ValueError("min_genes_per_side must be positive")
    if max_split_gap is not None and max_split_gap < 0:
        raise ValueError("max_split_gap must be non-negative")
    if max_phase_jump < 0:
        raise ValueError("max_phase_jump must be non-negative")
    result = SpanningResult()
    best: dict[tuple[str, str], SpanningHit] = {}
    for (seed, query), coll_path in sorted(coll_paths.items()):
        hits, observed = spanning_hits(
            coll_path, seed, query, markers, gene_index, min_genes_per_side,
            require_consistent_flanks=require_consistent_flanks,
            max_split_gap=max_split_gap,
            require_phase_adjacency=require_phase_adjacency,
            max_phase_jump=max_phase_jump,
            query_genes=(genome_genes.get(query) if genome_genes is not None else None),
            seed_genes=(genome_genes.get(seed) if genome_genes is not None else None),
        )
        result.observed.setdefault(query, set()).update(observed)
        result.tested_pairs.setdefault(query, set()).add(seed)
        for hit in hits:
            key = (query, hit.marker)
            previous = best.get(key)
            if previous is None or hit.score > previous.score:
                best[key] = hit
    result.hits = sorted(
        best.values(), key=lambda hit: (hit.query_genome, hit.marker)
    )
    return result


def write_spanning_hits(result: SpanningResult, path: str | Path) -> None:
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(SPANNING_COLUMNS) + "\n"]
    for hit in result.hits:
        lines.append(
            "\t".join(
                [
                    hit.marker,
                    hit.seed_genome,
                    hit.query_genome,
                    ",".join(hit.query_chromosomes),
                    hit.left_chromosome,
                    hit.right_chromosome,
                    str(int(hit.flanks_consistent)),
                    "" if hit.split_gap is None else str(hit.split_gap),
                    str(hit.left_anchors),
                    str(hit.right_anchors),
                    str(hit.block_anchors),
                    hit.status,
                ]
            )
            + "\n"
        )
    target.write_text("".join(lines), encoding="utf-8")


__all__ = [
    "SPANNING_COLUMNS",
    "FusionMarker",
    "SpanningHit",
    "SpanningResult",
    "load_bed_genes",
    "read_coll_blocks",
    "read_fusion_markers",
    "read_marker_seed_genomes",
    "read_marker_table",
    "spanning_hits",
    "spanning_index",
    "test_fusion_library",
    "write_spanning_hits",
]
