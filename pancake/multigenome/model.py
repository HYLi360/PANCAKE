#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Genome-aware observations for the independent multigenome experiment.

This is an alternative to the chromosome-only multiplicon model, not an
extension of it.  Pairwise blocks remain observations; they never become
permanent ancestral marker identities (ARCHITECTURE §0.4 and §2.0).
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Mapping

GeneKey = tuple[str, str]
_COLL_HEADER_SCORE_RE = re.compile(r"\bscore=(\S+)")
_COLL_HEADER_PVALUE_RE = re.compile(r"\bpvalue=(\S+)")


@dataclass(frozen=True, order=True, slots=True)
class Gene:
    genome: str
    gene_id: str
    chromosome: str
    order: int

    @property
    def key(self) -> GeneKey:
        return self.genome, self.gene_id


class Panel:
    """Gene-order panel with genome-qualified identities and 1-based orders."""

    def __init__(
        self,
        genes: Iterable[Gene],
        *,
        bed_sources: Mapping[str, str | Path] | None = None,
    ):
        self.genes: dict[GeneKey, Gene] = {}
        self._genome_gene_map: dict[str, dict[str, tuple[GeneKey, int]]] = {}
        self.bed_sources: dict[str, str] = {
            str(g): str(p) for g, p in (bed_sources or {}).items()
        }
        by_chromosome: dict[tuple[str, str], list[Gene]] = {}
        for gene in genes:
            if gene.order < 1:
                raise ValueError(f"gene order must be 1-based: {gene}")
            key = gene.key
            if key in self.genes:
                raise ValueError(f"duplicate gene key: {key}")
            self.genes[key] = gene
            self._genome_gene_map.setdefault(gene.genome, {})[gene.gene_id] = (key, gene.order)
            by_chromosome.setdefault((gene.genome, gene.chromosome), []).append(gene)
        self.chromosomes: dict[tuple[str, str], tuple[Gene, ...]] = {}
        for locus, members in by_chromosome.items():
            ordered = tuple(sorted(members, key=lambda gene: (gene.order, gene.gene_id)))
            orders = [gene.order for gene in ordered]
            if len(set(orders)) != len(orders):
                raise ValueError(f"duplicate gene order on {locus}")
            self.chromosomes[locus] = ordered
        self.genomes = tuple(sorted({gene.genome for gene in self.genes.values()}))
        if not self.genomes:
            raise ValueError("empty genome panel")

    @classmethod
    def from_records(
        cls,
        beds: Mapping[str, Iterable[Mapping[str, object]]],
        *,
        bed_sources: Mapping[str, str | Path] | None = None,
    ) -> "Panel":
        genes = []
        for genome, records in beds.items():
            for row in records:
                genes.append(
                    Gene(
                        genome=str(genome),
                        gene_id=str(row["gene_id"]),
                        chromosome=str(row["chr"]),
                        order=int(row["order"]),
                    )
                )
        return cls(genes, bed_sources=bed_sources)

    def gene(self, key: GeneKey) -> Gene:
        return self.genes[key]


def block_loci(block: "RawBlock") -> tuple[tuple[str, str], tuple[str, str]]:
    """The two loci a pairwise block connects, in side order."""
    return (
        (block.genome1, block.chromosome1),
        (block.genome2, block.chromosome2),
    )


@dataclass(frozen=True, slots=True)
class Anchor:
    gene1: GeneKey
    gene2: GeneKey


@dataclass(slots=True)
class RawBlock:
    block_id: str
    genome1: str
    genome2: str
    chromosome1: str
    chromosome2: str
    direction: str
    anchors: list[Anchor]
    source: str = ""
    source_index: int = 0
    header_direction: str = "unknown"
    order_mismatches: int = 0
    conflicts: list[str] = field(default_factory=list)
    score: float | None = None
    pvalue: float | None = None
    homo_scores: tuple[float, ...] | None = None
    tandem_ratio: float | None = None
    blockinfo_source: str = ""

    @property
    def pair(self) -> tuple[str, str]:
        return tuple(sorted((self.genome1, self.genome2)))

    @property
    def n_anchors(self) -> int:
        return len(self.anchors)


def observed_direction(block: RawBlock, panel: Panel) -> str:
    anchors = sorted(
        block.anchors,
        key=lambda anchor: (
            panel.gene(anchor.gene1).order,
            panel.gene(anchor.gene2).order,
        ),
    )
    signs = []
    for left, right in zip(anchors, anchors[1:]):
        first = panel.gene(left.gene1).order
        second = panel.gene(right.gene1).order
        other_first = panel.gene(left.gene2).order
        other_second = panel.gene(right.gene2).order
        product = (second - first) * (other_second - other_first)
        if product:
            signs.append(1 if product > 0 else -1)
    if not signs:
        return "unknown"
    positive = signs.count(1)
    negative = signs.count(-1)
    if positive == negative:
        return "ambiguous"
    return "plus" if positive > negative else "minus"


def direction_sign(direction: str) -> int:
    if direction == "plus":
        return 1
    if direction == "minus":
        return -1
    raise ValueError(f"direction has no unambiguous sign: {direction}")


def block_max_gaps(block: RawBlock, panel: Panel) -> tuple[int, int]:
    """Largest run of unanchored genes inside the block, per side.

    Density answers "how many of the spanned genes are anchored", which
    punishes a long, contiguous but gene-sparse block exactly as hard as a
    block that glues two distant islands together.  The gap answers the
    question that matters for a rearrangement unit: is this one continuous
    homologous segment or several?  A block whose sides are each one run of
    anchors has a small gap no matter how long it is.
    """
    gaps = []
    for side in (1, 2):
        orders = sorted(
            {
                panel.gene(anchor.gene1 if side == 1 else anchor.gene2).order
                for anchor in block.anchors
            }
        )
        worst = 0
        for left, right in zip(orders, orders[1:]):
            worst = max(worst, right - left - 1)
        gaps.append(worst)
    return gaps[0], gaps[1]


def stable_block_id(
    genome1: str,
    genome2: str,
    chromosome1: str,
    chromosome2: str,
    direction: str,
    anchors: Iterable[Anchor],
) -> str:
    left = (genome1, chromosome1)
    right = (genome2, chromosome2)
    rows = [(anchor.gene1, anchor.gene2) for anchor in anchors]
    if right < left:
        left, right = right, left
        rows = [(second, first) for first, second in rows]
    payload = json.dumps(
        {
            "left": left,
            "right": right,
            "direction": direction,
            "anchors": sorted(rows),
        },
        ensure_ascii=False,
        separators=(",", ":"),
    )
    digest = hashlib.sha256(payload.encode("utf-8")).hexdigest()[:16]
    return f"B{digest}"


def make_block(
    panel: Panel,
    genome1: str,
    genome2: str,
    chromosome1: str,
    chromosome2: str,
    anchors: Iterable[tuple[str, str] | Anchor],
    *,
    source: str = "memory",
    source_index: int = 0,
    score: float | None = None,
    pvalue: float | None = None,
    homo_scores: tuple[float, ...] | None = None,
    tandem_ratio: float | None = None,
) -> RawBlock:
    normalized = [
        anchor
        if isinstance(anchor, Anchor)
        else Anchor((genome1, anchor[0]), (genome2, anchor[1]))
        for anchor in anchors
    ]
    if not normalized:
        raise ValueError("a raw block needs anchors")
    block = RawBlock(
        block_id="",
        genome1=genome1,
        genome2=genome2,
        chromosome1=chromosome1,
        chromosome2=chromosome2,
        direction="unknown",
        anchors=normalized,
        source=source,
        source_index=source_index,
        score=score,
        pvalue=pvalue,
        homo_scores=tuple(homo_scores) if homo_scores is not None else None,
        tandem_ratio=tandem_ratio,
    )
    for anchor in normalized:
        if anchor.gene1 not in panel.genes or anchor.gene2 not in panel.genes:
            raise ValueError(f"anchor gene absent from panel: {anchor}")
    block.direction = observed_direction(block, panel)
    block.block_id = stable_block_id(
        genome1,
        genome2,
        chromosome1,
        chromosome2,
        block.direction,
        normalized,
    )
    return block


def _parse_optional_float(value: str | None) -> float | None:
    if value is None:
        return None
    text = value.strip()
    if not text or text.lower() in ("nan", "none", "unknown"):
        return None
    parsed = float(text)
    return parsed if math.isfinite(parsed) else None


def _read_sibling_blockinfo(path: Path) -> dict[int, tuple[tuple[float, ...] | None, float | None]]:
    """Read native Thor .blockinfo homo1..homo5 and tandem_ratio keyed by alignment."""
    if not path.is_file():
        return {}
    rows_by_aln: dict[int, tuple[tuple[float, ...] | None, float | None]] = {}
    with path.open(encoding="utf-8") as handle:
        data_lines = [line for line in handle if line.strip() and not line.startswith("#")]
    if not data_lines:
        return {}
    header = data_lines[0].rstrip("\n\r").split("\t")
    if "alignment" not in header:
        return {}
    reader = csv.DictReader(data_lines, delimiter="\t")
    for row in reader:
        aln_raw = row.get("alignment")
        if not aln_raw:
            continue
        aln = int(aln_raw)
        homos = [_parse_optional_float(row.get(f"homo{k}")) for k in range(1, 6)]
        homo_tuple = tuple(homos) if all(v is not None for v in homos) else None
        tandem = _parse_optional_float(row.get("tandem_ratio"))
        rows_by_aln[aln] = (homo_tuple, tandem)
    return rows_by_aln


def read_coll(
    path: str | Path,
    genome1: str,
    genome2: str,
    panel: Panel,
    *,
    allow_order_mismatch: bool = False,
    blockinfo_path: str | Path | None = None,
    load_blockinfo: bool = True,
) -> list[RawBlock]:
    """Read one explicitly labelled .coll without inheriting old downstreams."""

    coll_path = Path(path)
    source = str(coll_path)
    info_path = (
        Path(blockinfo_path)
        if blockinfo_path is not None
        else (coll_path.with_suffix(".blockinfo") if load_blockinfo else None)
    )
    info_by_aln = _read_sibling_blockinfo(info_path) if info_path is not None else {}
    info_source = str(info_path) if (info_path is not None and info_path.is_file()) else ""
    blocks: list[RawBlock] = []
    current: RawBlock | None = None
    g1_map = panel._genome_gene_map.get(genome1, {})
    g2_map = panel._genome_gene_map.get(genome2, {})
    with open(coll_path, encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n\r")
            if not line:
                continue
            if line.startswith("#"):
                if line.startswith("# Alignment"):
                    fields = line.split()
                    source_index = int(fields[2].rstrip(":"))
                    chromosome1, chromosome2 = fields[-2].split("&", 1)
                    header_direction = fields[-1]
                    score_match = _COLL_HEADER_SCORE_RE.search(line)
                    pval_match = _COLL_HEADER_PVALUE_RE.search(line)
                    score = _parse_optional_float(score_match.group(1)) if score_match else None
                    pvalue = _parse_optional_float(pval_match.group(1)) if pval_match else None
                    homo_scores, tandem_ratio = info_by_aln.get(source_index, (None, None))
                    current = RawBlock(
                        block_id="",
                        genome1=genome1,
                        genome2=genome2,
                        chromosome1=chromosome1,
                        chromosome2=chromosome2,
                        direction=header_direction,
                        header_direction=header_direction,
                        anchors=[],
                        source=source,
                        source_index=source_index,
                        score=score,
                        pvalue=pvalue,
                        homo_scores=homo_scores,
                        tandem_ratio=tandem_ratio,
                        blockinfo_source=info_source,
                    )
                    blocks.append(current)
                continue
            fields = line.split("\t")
            if len(fields) < 4 or current is None:
                continue
            id1, id2 = fields[0], fields[2]
            if genome1 == genome2 and id1 == id2:
                continue
            entry1 = g1_map.get(id1)
            entry2 = g2_map.get(id2)
            if entry1 is None or entry2 is None:
                raise ValueError(f"{source}: anchor absent from labelled beds: {fields[:4]}")
            gene1, ord1 = entry1
            gene2, ord2 = entry2
            if ord1 != int(fields[1]) or ord2 != int(fields[3]):
                if not allow_order_mismatch:
                    raise ValueError(
                        f"{source}: coll/bed order mismatch: {(int(fields[1]), int(fields[3]))} != "
                        f"{(ord1, ord2)}"
                    )
                current.order_mismatches += 1
            current.anchors.append(Anchor(gene1, gene2))
    result = []
    for block in blocks:
        if not block.anchors:
            continue
        if block.order_mismatches:
            block.conflicts.append(
                f"coll_bed_order_mismatches={block.order_mismatches};coordinate=bed"
            )
        observed = observed_direction(block, panel)
        block.direction = observed
        if observed != block.header_direction:
            block.conflicts.append(
                f"header_direction={block.header_direction};observed={observed}"
            )
        block.block_id = stable_block_id(
            block.genome1,
            block.genome2,
            block.chromosome1,
            block.chromosome2,
            block.direction,
            block.anchors,
        )
        result.append(block)
    return result


def homology_neighbors(
    pairs: Iterable[tuple[GeneKey, GeneKey]],
    panel: Panel,
    *,
    include_within_genome: bool = False,
) -> dict[GeneKey, set[GeneKey]]:
    neighbors: dict[GeneKey, set[GeneKey]] = {}
    for first, second in pairs:
        if first not in panel.genes or second not in panel.genes:
            raise ValueError(f"homology gene absent from panel: {first}, {second}")
        if first[0] == second[0] and not include_within_genome:
            continue
        neighbors.setdefault(first, set()).add(second)
        neighbors.setdefault(second, set()).add(first)
    return neighbors
