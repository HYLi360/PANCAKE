#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Multiplicon assembly and profile rescan over collinearity blocks.

The i-ADHoRe 2.0/3.0 lineage (DOI 10.1093/bioinformatics/btm449,
10.1093/nar/gkr955) showed that iterating from proven blocks through a
profile back to a whole-genome rescan recovers degenerated homologous
copies that pairwise chaining misses (their level >= 4 sensitivity gain
over MCScan-style chains). This module implements a deterministic,
scoped version of that idea as an analysis layer on top of a finished
``.coll`` run — the engines themselves are untouched:

1. **Multiplicon assembly**: every block contributes its two anchor
   regions (chr, loc interval). Regions on the same chromosome whose
   overlap covers at least ``region_overlap`` of the shorter one merge
   into one locus; block edges connect loci into a graph whose
   connected components are the multiplicons (level = locus count).
2. **Profile construction**: the level with the most anchors is the
   reference; every anchored position of the reference is a profile
   column whose family is the set of genes aligned there across the
   multiplicon's blocks, **expanded one hop through the blast table**
   (the i-ADHoRe alphabet is homology families: a degenerated copy's
   surviving blast hits are exactly what lets the rescan place genes
   that never made it into a block). Blocks between two non-reference
   levels do not extend the profile (documented scope limit).
3. **Profile rescan**: every chromosome's gene order is walked in both
   orientations; a gene matching the earliest still-open column advances
   the walk, genes that match nothing cost one of ``profile_gap``
   consecutive misses. A run of at least ``min_profile_match`` matched
   columns whose span does not overlap a known level is admitted as a
   new level, its matched genes join the column families, and the
   rescan repeats until no level is added or ``max_rounds`` is reached.

No randomness anywhere: ties break on names and positions, so a given
(beds, .coll, parameters) tuple always yields the same report. The
``.coll`` locs are interpreted as gene orders (the engines' default
``position="order"``); the beds must be built from the same annotation
sources as the collinearity run.
"""

from __future__ import annotations

import logging
from bisect import bisect_right
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

logger = logging.getLogger(__name__)


@dataclass
class Block:
    chr1: str
    chr2: str
    anchors: list[tuple[str, int, str, int]] = field(default_factory=list)
    # (gene1, loc1, gene2, loc2) rows in file order


@dataclass
class Level:
    chr: str
    start: int
    end: int
    n_anchors: int
    source: str  # "block" or "round<N>"


def read_coll_blocks(coll_path: str | Path) -> list[Block]:
    """Parse a .coll file into blocks with their anchor rows."""
    blocks: list[Block] = []
    current: Block | None = None
    with open(coll_path, encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n\r")
            if not line:
                continue
            if line.startswith("#"):
                if line.startswith("# Alignment"):
                    # "# Alignment N: score=.. pvalue=.. N=.. chr1&chr2 dir"
                    pair = line.split()[-2]
                    chr1, chr2 = pair.split("&", 1)
                    current = Block(chr1, chr2)
                    blocks.append(current)
                continue
            fields = line.split("\t")
            if len(fields) < 4 or current is None:
                continue
            current.anchors.append(
                (fields[0], int(fields[1]), fields[2], int(fields[3]))
            )
    return [b for b in blocks if b.anchors]


class _UnionFind:
    def __init__(self, n: int):
        self.parent = list(range(n))

    def find(self, x: int) -> int:
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a: int, b: int) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[max(ra, rb)] = min(ra, rb)


def _overlap_ratio(a: tuple[int, int], b: tuple[int, int]) -> float:
    """Shared span over the shorter interval."""
    shared = min(a[1], b[1]) - max(a[0], b[0]) + 1
    if shared <= 0:
        return 0.0
    shorter = min(a[1] - a[0], b[1] - b[0]) + 1
    return shared / shorter


def build_loci(
    blocks: list[Block], region_overlap: float = 0.5
) -> tuple[list[dict], list[list[int]]]:
    """Merge block regions into per-chromosome loci; link loci by blocks.

    Returns ``(loci, block_locus_edges)``: loci are dicts with chr /
    start / end / anchor gene count, edges are the (locus_a, locus_b)
    pairs of every block (self-loops dropped).
    """
    regions: list[tuple[str, int, int]] = []
    edges_raw: list[tuple[int, int]] = []
    for block in blocks:
        l1 = [a[1] for a in block.anchors]
        l2 = [a[3] for a in block.anchors]
        i1 = len(regions)
        regions.append((block.chr1, min(l1), max(l1)))
        regions.append((block.chr2, min(l2), max(l2)))
        edges_raw.append((i1, i1 + 1))

    # merge regions per chromosome (few regions per chr: O(n^2) is fine)
    region_to_locus = list(range(len(regions)))
    loci: list[dict] = []
    by_chr: dict[str, list[int]] = {}
    for idx, (chr_v, _s, _e) in enumerate(regions):
        by_chr.setdefault(chr_v, []).append(idx)
    for chr_v, idxs in by_chr.items():
        uf = _UnionFind(len(idxs))
        for a in range(len(idxs)):
            for b in range(a + 1, len(idxs)):
                ia, ib = regions[idxs[a]], regions[idxs[b]]
                if _overlap_ratio((ia[1], ia[2]), (ib[1], ib[2])) >= region_overlap:
                    uf.union(a, b)
        merged: dict[int, list[int]] = {}
        for a in range(len(idxs)):
            merged.setdefault(uf.find(a), []).append(idxs[a])
        for members in merged.values():
            locus_id = len(loci)
            loci.append(
                {
                    "chr": chr_v,
                    "start": min(regions[m][1] for m in members),
                    "end": max(regions[m][2] for m in members),
                }
            )
            for m in members:
                region_to_locus[m] = locus_id

    edges: list[list[int]] = []
    for a, b in edges_raw:
        la, lb = region_to_locus[a], region_to_locus[b]
        if la != lb:
            edges.append([la, lb])
    return loci, edges


def assemble_multiplicons(
    blocks: list[Block], region_overlap: float = 0.5
) -> list[dict]:
    """Group block-connected loci into multiplicons (components of >= 2).

    Each multiplicon dict carries ``levels`` (Level objects, ``block``
    sourced) and ``blocks`` (the member Block objects). Ordering is
    deterministic: components by descending level count, then smallest
    (chr, start).
    """
    loci, edges = build_loci(blocks, region_overlap)
    uf = _UnionFind(len(loci))
    for a, b in edges:
        uf.union(a, b)
    components: dict[int, list[int]] = {}
    for idx in range(len(loci)):
        components.setdefault(uf.find(idx), []).append(idx)

    # anchor genes per locus (for level n_anchors and profile building)
    locus_anchors: dict[int, set[str]] = {i: set() for i in range(len(loci))}
    block_locus: list[tuple[int, int]] = []
    for block in blocks:
        # re-derive each block's two loci through the merged intervals
        l1 = [a[1] for a in block.anchors]
        l2 = [a[3] for a in block.anchors]
        la = _find_locus(loci, block.chr1, min(l1), max(l1), region_overlap)
        lb = _find_locus(loci, block.chr2, min(l2), max(l2), region_overlap)
        block_locus.append((la, lb))
        locus_anchors[la].update(a[0] for a in block.anchors)
        locus_anchors[lb].update(a[2] for a in block.anchors)

    multiplicons = []
    for members in components.values():
        if len(members) < 2:
            continue
        member_set = set(members)
        multiplicons.append(
            {
                "locus_ids": sorted(members),
                "loci": [loci[m] for m in sorted(members)],
                "anchors": [locus_anchors[m] for m in sorted(members)],
                "blocks": [
                    b
                    for b, (la, lb) in zip(blocks, block_locus)
                    if la in member_set and lb in member_set
                ],
            }
        )
    multiplicons.sort(
        key=lambda mp: (
            -len(mp["locus_ids"]),
            min((lc["chr"], lc["start"]) for lc in mp["loci"]),
        )
    )
    return multiplicons


def _find_locus(
    loci: list[dict], chr_v: str, start: int, end: int, region_overlap: float
) -> int:
    """The locus holding a region (exactly one after merging)."""
    for idx, locus in enumerate(loci):
        if locus["chr"] != chr_v:
            continue
        if (
            _overlap_ratio((locus["start"], locus["end"]), (start, end))
            >= region_overlap
        ):
            return idx
    raise RuntimeError(f"no locus covers {chr_v}:{start}-{end}")  # unreachable


def _blast_neighbors(blast: Any) -> dict[str, set[str]]:
    """1-hop homology neighborhoods: gene -> set of its blast partners."""
    neighbors: dict[str, set[str]] = {}
    for g1, g2 in zip(blast["gene1"], blast["gene2"]):
        neighbors.setdefault(g1, set()).add(g2)
        neighbors.setdefault(g2, set()).add(g1)
    return neighbors


def _build_profile(
    multiplicon: dict, neighbors: dict[str, set[str]]
) -> tuple[list[int], dict[int, set[str]]]:
    """Reference-anchored profile: sorted column locs, gene families.

    The reference is the level with the most anchors (ties: longer span,
    then name); every anchor row touching a reference position seeds that
    column's family with both sides' genes, and each member brings its
    1-hop blast neighborhood along — the degenerated-copy genes whose
    hits never formed a block this way become matchable.
    """
    ref_pos = max(
        range(len(multiplicon["locus_ids"])),
        key=lambda i: (
            len(multiplicon["anchors"][i]),
            multiplicon["loci"][i]["end"] - multiplicon["loci"][i]["start"],
            multiplicon["loci"][i]["chr"],
        ),
    )
    ref = multiplicon["loci"][ref_pos]
    families: dict[int, set[str]] = {}
    for block in multiplicon["blocks"]:
        for g1, l1, g2, l2 in block.anchors:
            if block.chr1 == ref["chr"] and ref["start"] <= l1 <= ref["end"]:
                families.setdefault(l1, set()).update((g1, g2))
            if block.chr2 == ref["chr"] and ref["start"] <= l2 <= ref["end"]:
                families.setdefault(l2, set()).update((g2, g1))
    for col, members in families.items():
        for gene in list(members):
            members.update(neighbors.get(gene, ()))
    columns = sorted(families)
    return columns, families


def _gene_columns(
    columns: list[int], families: dict[int, set[str]]
) -> dict[str, list[int]]:
    """gene -> sorted column indices it belongs to."""
    gene_cols: dict[str, list[int]] = {}
    for idx, col in enumerate(columns):
        for gene in families[col]:
            gene_cols.setdefault(gene, []).append(idx)
    return gene_cols


def _scan_orientation(
    genes: list[str],
    locs: list[int],
    columns: list[int],
    gene_cols: dict[str, list[int]],
    profile_gap: int,
    min_match: int,
) -> list[tuple[int, int, list[tuple[int, str]]]]:
    """Greedy earliest-open-column walk over one chromosome, one way.

    Returns accepted ``(start_loc, end_loc, hits)`` regions; accepted
    spans are skipped over so regions never overlap within one scan.
    """
    accepted = []
    n = len(genes)
    s = 0
    while s < n:
        if genes[s] not in gene_cols:
            s += 1
            continue
        j = -1
        i = s
        miss = 0
        hits: list[tuple[int, str]] = []
        first_i: int | None = None
        last_i: int | None = None
        while i < n:
            cols = gene_cols.get(genes[i])
            advanced = False
            if cols is not None:
                nxt = bisect_right(cols, j)
                if nxt < len(cols):
                    j = cols[nxt]
                    hits.append((columns[j], genes[i]))
                    advanced = True
                    if first_i is None:
                        first_i = i
                    last_i = i
            i += 1
            if advanced:
                miss = 0
            else:
                miss += 1
                if miss > profile_gap:
                    break
        if len(hits) >= min_match and first_i is not None and last_i is not None:
            accepted.append((locs[first_i], locs[last_i], hits))
            s = last_i + 1  # accepted regions never overlap in one scan
        else:
            s += 1
    return accepted


def rescan_profiles(
    multiplicons: list[dict],
    chromosomes: dict[str, tuple[list[str], list[int]]],
    neighbors: dict[str, set[str]],
    *,
    region_overlap: float = 0.5,
    profile_gap: int = 6,
    min_match: int = 8,
    max_rounds: int = 3,
) -> None:
    """Iterate profile -> rescan -> new levels in place.

    ``chromosomes`` maps a chromosome name to its ordered ``(genes,
    locs)``. New levels are appended to ``multiplicon["levels_new"]``
    and their matched genes extend the column families of the next
    round. A candidate region overlapping any known level of the same
    multiplicon by at least ``region_overlap`` is already covered and
    skipped.
    """
    for mp in multiplicons:
        known = [(lc["chr"], lc["start"], lc["end"]) for lc in mp["loci"]]
        mp["levels_new"] = []
        columns, families = _build_profile(mp, neighbors)
        if not columns:
            continue
        for round_no in range(1, max_rounds + 1):
            added: list[tuple[str, int, int, list[tuple[int, str]]]] = []
            for orientation in (1, -1):
                cols = columns if orientation == 1 else columns[::-1]
                gene_cols = _gene_columns(cols, families)
                for chr_v in sorted(chromosomes):
                    genes, locs = chromosomes[chr_v]
                    for start, end, hits in _scan_orientation(
                        genes, locs, cols, gene_cols, profile_gap, min_match
                    ):
                        if any(
                            c == chr_v
                            and _overlap_ratio((s0, e0), (start, end)) >= region_overlap
                            for c, s0, e0 in known
                        ):
                            continue
                        added.append((chr_v, start, end, hits))
                        known.append((chr_v, start, end))
            if not added:
                break
            for chr_v, start, end, hits in added:
                mp["levels_new"].append(
                    Level(chr_v, start, end, len(hits), f"round{round_no}")
                )
                # the new level's matched genes (and their blast
                # neighborhoods) join the column families
                for col, gene in hits:
                    families[col].add(gene)
                    families[col].update(neighbors.get(gene, ()))
            logger.info(
                "Multiplicon: profile rescan round %d added %d levels.",
                round_no,
                len(added),
            )


def chromosomes_from_beds(*beds: Any) -> dict[str, tuple[list[str], list[int]]]:
    """chr -> (genes, locs) in gene order, from simplified-GFF beds."""
    chromosomes: dict[str, tuple[list[str], list[int]]] = {}
    for bed in beds:
        for chr_v, sub in bed.groupby("chr", sort=False):
            ordered = sub.sort_values("order", kind="mergesort")
            if chr_v in chromosomes:
                raise ValueError(
                    f"chromosome {chr_v!r} appears in both beds; rename to "
                    "disambiguate the sides"
                )
            chromosomes[str(chr_v)] = (
                ordered["gene_id"].tolist(),
                [int(v) for v in ordered["order"]],
            )
    return chromosomes


def run_multiplicon(
    bed1: Any,
    bed2: Any,
    blast: Any,
    coll_path: str | Path,
    out_path: str | Path,
    *,
    region_overlap: float = 0.5,
    profile_gap: int = 6,
    min_match: int = 8,
    max_rounds: int = 3,
) -> list[dict]:
    """Assemble multiplicons from a .coll file and rescan profiles.

    ``blast`` (gene1/gene2 frame) supplies the homology alphabet of the
    profiles; ``bed2=None`` marks the self-comparison (one genome).
    Writes ``<out>`` as TSV (one row per level) and returns the
    multiplicon list. Level rows sort by (chr, start); multiplicons by
    descending block-level count.
    """
    blocks = read_coll_blocks(coll_path)
    if not blocks:
        raise RuntimeError(f"no collinearity blocks in {coll_path}")
    chromosomes = (
        chromosomes_from_beds(bed1)
        if bed2 is None
        else chromosomes_from_beds(bed1, bed2)
    )
    multiplicons = assemble_multiplicons(blocks, region_overlap)
    rescan_profiles(
        multiplicons,
        chromosomes,
        _blast_neighbors(blast),
        region_overlap=region_overlap,
        profile_gap=profile_gap,
        min_match=min_match,
        max_rounds=max_rounds,
    )

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as handle:
        handle.write(
            "multiplicon\tlevel\tchr\tstart_order\tend_order\tn_anchors\tsource\n"
        )
        for mid, mp in enumerate(multiplicons, start=1):
            levels = [
                Level(
                    locus["chr"],
                    locus["start"],
                    locus["end"],
                    len(anchors),
                    "block",
                )
                for locus, anchors in zip(mp["loci"], mp["anchors"])
            ] + mp.get("levels_new", [])
            levels.sort(key=lambda lv: (lv.chr, lv.start, lv.source))
            for level_no, lv in enumerate(levels, start=1):
                handle.write(
                    f"M{mid}\t{level_no}\t{lv.chr}\t{lv.start}\t{lv.end}"
                    f"\t{lv.n_anchors}\t{lv.source}\n"
                )
    logger.info("Wrote %s (%d multiplicons).", out_path, len(multiplicons))
    return multiplicons
