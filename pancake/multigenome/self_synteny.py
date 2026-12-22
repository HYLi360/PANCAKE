#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Upper-layer off-diagonal intrachromosomal self-collinearity scan (ARCHITECTURE §2.4).

``pancake.coll`` stays frozen for WGDI byte-compatibility and skips
same-chromosome blocks in self-comparisons. When Nested Chromosome Fusions
(NCFs) fuse ancient WGD sister chromosomes onto the same extant chromosome
(e.g. grass ``Bd01``, ``Bd02``, ``Bd04``, ``Sb01`` in Murat et al. 2010),
those intrachromosomal paleologs are invisible to standard self-collinearity.

This upper-layer scanner operates strictly outside ``pancake.coll``:
1. Reads gene orders via ``pancake.coll.io.read_bed`` (or a ``Panel``) and
   self-BLAST hits via ``pancake.coll.io.blast_from_tsv`` (or an iterable of
   rows), preserving literal text chromosome/gene IDs (Hard Rule #8).
2. Restricts to strictly upper-triangle off-diagonal same-chromosome hits
   ``chrom1 == chrom2`` with ``order2 - order1 >= min_gap`` (eliminating the
   self-diagonal and local tandem arrays).
3. Performs deterministic tandem contraction, top-K grading, and 2D collinearity
   DP chaining in both ``plus`` and ``minus`` orientations, emitting standard
   ``RawBlock`` records (with optional per-block median Ks annotations) for
   downstream WGD analysis and pre-WGD protochromosome folding.
"""

from __future__ import annotations

import csv
import math
import statistics
from collections import defaultdict
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Iterable, Mapping

from pancake.multigenome.column_evidence import _pair_key
from pancake.multigenome.model import Anchor, Gene, GeneKey, Panel, RawBlock, make_block


@dataclass(frozen=True)
class SelfSyntenyConfig:
    """Deterministic parameters for off-diagonal intrachromosomal self-synteny."""

    min_gap: int = 50
    max_gap: int = 25
    min_anchors: int = 5
    match_score: float = 50.0
    gap_penalty: float = -1.0
    min_score: float = 150.0
    max_hits_per_gene: int = 10
    tandem_window: int = 5
    max_evalue: float = 1e-5
    max_overlap_fraction: float = 0.50
    max_pvalue: float = 0.05
    ks_min_anchors: int = 3

    def __post_init__(self) -> None:
        if self.min_gap < 1:
            raise ValueError("min_gap must be >= 1")
        if self.max_gap < 1:
            raise ValueError("max_gap must be >= 1")
        if self.min_anchors < 2:
            raise ValueError("min_anchors must be >= 2")
        if self.match_score <= 0:
            raise ValueError("match_score must be > 0")
        if self.gap_penalty > 0:
            raise ValueError("gap_penalty must be <= 0")
        if self.max_hits_per_gene < 1:
            raise ValueError("max_hits_per_gene must be >= 1")
        if self.tandem_window < 0:
            raise ValueError("tandem_window must be >= 0")
        if not 0 < self.max_overlap_fraction <= 1.0:
            raise ValueError("max_overlap_fraction must be in (0, 1]")
        if not 0.0 <= self.max_pvalue <= 1.0:
            raise ValueError("max_pvalue must be in [0, 1]")
        if self.ks_min_anchors < 1:
            raise ValueError("ks_min_anchors must be >= 1")


@dataclass
class SelfSyntenyResult:
    """Recovered off-diagonal intrachromosomal self-collinearity blocks and audit."""

    genome: str
    blocks: list[RawBlock]
    block_stats: list[dict] = field(default_factory=list)
    summary: dict = field(default_factory=dict)


@dataclass(slots=True)
class _OffDiagHit:
    o1: int
    o2: int
    g1: str
    g2: str
    bitscore: float
    evalue: float
    grade: float = 0.0


def _poisson_upper_tail(k: int, mu: float) -> float:
    """Compute P(Poisson(mu) >= k) stably without catastrophic cancellation."""
    if k <= 0:
        return 1.0
    if mu <= 0.0:
        return 0.0
    if mu < k:
        total = 0.0
        log_mu = math.log(mu)
        j = k
        while j < k + 500:
            term = math.exp(-mu + j * log_mu - math.lgamma(j + 1))
            total += term
            if term <= 1e-15 * max(total, 1e-300):
                break
            j += 1
        return min(1.0, total)
    cdf = 0.0
    log_mu = math.log(mu)
    for j in range(k):
        cdf += math.exp(-mu + j * log_mu - math.lgamma(j + 1))
    return max(0.0, min(1.0, 1.0 - cdf))


def _collapse_tandem_hits(hits: list[_OffDiagHit], window: int) -> list[_OffDiagHit]:
    """Collapse nearby tandem-array hits into the highest-bitscore representative."""
    if window <= 0 or len(hits) <= 1:
        return hits

    # Pass 1: group by o1, collapse consecutive o2 within window.
    by_o1: dict[int, list[_OffDiagHit]] = defaultdict(list)
    for h in hits:
        by_o1[h.o1].append(h)
    pass1: list[_OffDiagHit] = []
    for o1 in sorted(by_o1):
        group = sorted(by_o1[o1], key=lambda h: (h.o2, -h.bitscore, h.evalue, h.g2))
        best = group[0]
        last_o2 = best.o2
        for h in group[1:]:
            if h.o2 - last_o2 <= window:
                last_o2 = h.o2
                if (h.bitscore, -h.evalue, -h.o2) > (best.bitscore, -best.evalue, -best.o2):
                    best = h
            else:
                pass1.append(best)
                best = h
                last_o2 = h.o2
        pass1.append(best)

    # Pass 2: group by o2, collapse consecutive o1 within window.
    by_o2: dict[int, list[_OffDiagHit]] = defaultdict(list)
    for h in pass1:
        by_o2[h.o2].append(h)
    pass2: list[_OffDiagHit] = []
    for o2 in sorted(by_o2):
        group = sorted(by_o2[o2], key=lambda h: (h.o1, -h.bitscore, h.evalue, h.g1))
        best = group[0]
        last_o1 = best.o1
        for h in group[1:]:
            if h.o1 - last_o1 <= window:
                last_o1 = h.o1
                if (h.bitscore, -h.evalue, -h.o1) > (best.bitscore, -best.evalue, -best.o1):
                    best = h
            else:
                pass2.append(best)
                best = h
                last_o1 = h.o1
        pass2.append(best)

    return sorted(pass2, key=lambda h: (h.o1, h.o2, h.g1, h.g2))


def _grade_and_cap_hits(
    hits: list[_OffDiagHit],
    *,
    max_hits_per_gene: int,
    match_score: float,
) -> list[_OffDiagHit]:
    """Keep top-K off-diagonal hits per gene and assign deterministic tier grades."""
    by_gene: dict[str, list[_OffDiagHit]] = defaultdict(list)
    for h in hits:
        by_gene[h.g1].append(h)
        by_gene[h.g2].append(h)

    best_rank: dict[tuple[int, int], int] = {}
    for g in sorted(by_gene):
        ranked = sorted(
            by_gene[g],
            key=lambda h: (-h.bitscore, h.evalue, h.o1, h.o2, h.g1, h.g2),
        )[:max_hits_per_gene]
        for rank, h in enumerate(ranked):
            key = (h.o1, h.o2)
            prev = best_rank.get(key)
            if prev is None or rank < prev:
                best_rank[key] = rank

    kept: list[_OffDiagHit] = []
    for h in hits:
        rank = best_rank.get((h.o1, h.o2))
        if rank is None:
            continue
        if rank == 0:
            h.grade = match_score
        elif rank <= 4:
            h.grade = 0.8 * match_score
        else:
            h.grade = 0.5 * match_score
        kept.append(h)
    kept.sort(key=lambda h: (h.o1, h.o2, h.g1, h.g2))
    return kept


def _extract_oriented_chains(
    hits: list[_OffDiagHit],
    *,
    orientation: str,
    cfg: SelfSyntenyConfig,
    used_pairs: set[tuple[int, int]],
) -> list[tuple[float, str, list[_OffDiagHit]]]:
    """Iteratively extract highest-scoring collinear chains in one orientation."""
    if len(hits) < cfg.min_anchors:
        return []
    ordered = (
        sorted(hits, key=lambda h: (h.o1, h.o2))
        if orientation == "plus"
        else sorted(hits, key=lambda h: (h.o1, -h.o2))
    )
    n = len(ordered)
    chains: list[tuple[float, str, list[_OffDiagHit]]] = []

    while True:
        dp = [0.0] * n
        parent = [-1] * n
        best_score = -1.0
        best_idx = -1

        for j in range(n):
            hj = ordered[j]
            if (hj.o1, hj.o2) in used_pairs:
                continue
            dp[j] = hj.grade
            # Scan backwards within o1 - o1_prev <= max_gap
            for i in range(j - 1, -1, -1):
                hi = ordered[i]
                d1 = hj.o1 - hi.o1
                if d1 > cfg.max_gap:
                    break
                if d1 <= 0 or (hi.o1, hi.o2) in used_pairs:
                    continue
                d2 = (hj.o2 - hi.o2) if orientation == "plus" else (hi.o2 - hj.o2)
                if d2 <= 0 or d2 > cfg.max_gap:
                    continue
                gap_cost = cfg.gap_penalty * ((d1 - 1) + (d2 - 1))
                cand = dp[i] + hj.grade + gap_cost
                if cand > dp[j]:
                    dp[j] = cand
                    parent[j] = i
            if dp[j] > best_score:
                best_score = dp[j]
                best_idx = j

        if best_idx < 0 or best_score < cfg.min_score:
            break

        chain: list[_OffDiagHit] = []
        cur = best_idx
        while cur != -1:
            chain.append(ordered[cur])
            cur = parent[cur]
        chain.reverse()

        if len(chain) < cfg.min_anchors:
            # Mark endpoints of this sub-threshold peak so we don't spin forever.
            for h in chain:
                used_pairs.add((h.o1, h.o2))
            continue

        # Enforce strictly disjoint intervals on side1 vs side2 so a chain never
        # folds back across the diagonal.
        e1 = max(h.o1 for h in chain)
        s2 = min(h.o2 for h in chain)
        if e1 >= s2:
            # Trim any anchors causing interval self-overlap across the diagonal.
            trimmed = [h for h in chain if h.o1 < s2 and h.o2 > e1]
            if len(trimmed) < cfg.min_anchors:
                for h in chain:
                    used_pairs.add((h.o1, h.o2))
                continue
            chain = trimmed

        for h in chain:
            used_pairs.add((h.o1, h.o2))
        chains.append((best_score, orientation, chain))

    return chains


def _panel_from_bed(bed_or_path: Panel | str | Path, genome: str) -> Panel:
    if isinstance(bed_or_path, Panel):
        return bed_or_path
    from pancake.coll.io import read_bed

    df = read_bed(bed_or_path)
    genes = [
        Gene(
            genome=str(genome),
            gene_id=str(row.gene_id),
            chromosome=str(row.chr),
            order=int(row.order),
        )
        for row in df.itertuples(index=False)
    ]
    return Panel(genes)


def _iter_blast_rows(
    blast_or_path: str | Path | Iterable[tuple[str, str, float, float]],
) -> Iterable[tuple[str, str, float, float]]:
    if isinstance(blast_or_path, (str, Path)):
        from pancake.coll.io import blast_from_tsv

        frame = blast_from_tsv(blast_or_path, exclude_self=True)
        for row in frame.itertuples(index=False):
            yield str(row.gene1), str(row.gene2), float(row.bitscore), float(row.evalue)
        return
    for item in blast_or_path:
        g1, g2, bitscore, evalue = item
        yield str(g1), str(g2), float(bitscore), float(evalue)


def scan_intrachromosomal_self_synteny(
    bed_or_panel: Panel | str | Path,
    blast_or_path: str | Path | Iterable[tuple[str, str, float, float]],
    genome: str,
    *,
    config: SelfSyntenyConfig | None = None,
    ks_index: Mapping[tuple[GeneKey, GeneKey], float] | None = None,
) -> SelfSyntenyResult:
    """Scan same-chromosome off-diagonal BLAST hits to recover intrachromosomal paralogs.

    Args:
        bed_or_panel: Either a ``Panel`` containing ``genome`` or a path to the
            genome's simplified-GFF BED file (read via ``pancake.coll.io.read_bed``
            with literal text chromosome and gene IDs per Hard Rule #8).
        blast_or_path: Path to a 12-column self-BLAST tabular file (outfmt 6) or
            an iterable of ``(gene1, gene2, bitscore, evalue)`` tuples.
        genome: Literal genome label matching ``Panel`` / downstream consumers.
        config: Optional :class:`SelfSyntenyConfig`.
        ks_index: Optional ``{(GeneKey, GeneKey): ks}`` mapping (e.g. from
            ``load_ks_index``) to annotate each recovered block with median Ks.
            Blocks with fewer than ``config.ks_min_anchors`` finite Ks values
            carry ``ks_status="unknown"`` (Hard Rule #4).
    """
    cfg = config or SelfSyntenyConfig()
    genome_str = str(genome)
    panel = _panel_from_bed(bed_or_panel, genome_str)
    g_map = panel._genome_gene_map.get(genome_str, {})
    if not g_map:
        raise ValueError(f"genome {genome_str!r} absent from panel")

    norm_ks: dict[tuple[GeneKey, GeneKey], float] = {}
    if ks_index:
        for (k1, k2), val in ks_index.items():
            if math.isfinite(val) and val >= 0.0:
                norm_ks[_pair_key(k1, k2)] = float(val)

    chr_max_order: dict[str, int] = {
        chrom: max(gene.order for gene in genes)
        for (g, chrom), genes in panel.chromosomes.items()
        if g == genome_str and genes
    }

    # Filter strictly to same-chromosome upper-triangle off-diagonal hits.
    raw_by_chr: dict[str, dict[tuple[int, int], _OffDiagHit]] = defaultdict(dict)
    n_blast_total = 0
    n_same_chr_raw = 0
    n_diagonal_or_tandem_skipped = 0

    for raw_g1, raw_g2, bitscore, evalue in _iter_blast_rows(blast_or_path):
        n_blast_total += 1
        if evalue > cfg.max_evalue:
            continue
        e1 = g_map.get(raw_g1)
        e2 = g_map.get(raw_g2)
        if e1 is None or e2 is None:
            continue
        key1, o1 = e1
        key2, o2 = e2
        c1 = panel.genes[key1].chromosome
        c2 = panel.genes[key2].chromosome
        if c1 != c2:
            continue
        n_same_chr_raw += 1
        if o1 == o2:
            n_diagonal_or_tandem_skipped += 1
            continue
        if o1 > o2:
            o1, o2 = o2, o1
            raw_g1, raw_g2 = raw_g2, raw_g1
        if o2 - o1 < cfg.min_gap:
            n_diagonal_or_tandem_skipped += 1
            continue
        pair_o = (o1, o2)
        prev = raw_by_chr[c1].get(pair_o)
        if prev is None or (bitscore, -evalue) > (prev.bitscore, -prev.evalue):
            raw_by_chr[c1][pair_o] = _OffDiagHit(
                o1=o1,
                o2=o2,
                g1=raw_g1,
                g2=raw_g2,
                bitscore=bitscore,
                evalue=evalue,
            )

    blocks: list[RawBlock] = []
    block_stats: list[dict] = []
    source_idx = 0
    n_hits_after_tandem = 0
    n_hits_graded = 0
    n_pvalue_filtered = 0

    for chrom in sorted(raw_by_chr):
        chr_hits = list(raw_by_chr[chrom].values())
        collapsed = _collapse_tandem_hits(chr_hits, cfg.tandem_window)
        n_hits_after_tandem += len(collapsed)
        graded = _grade_and_cap_hits(
            collapsed,
            max_hits_per_gene=cfg.max_hits_per_gene,
            match_score=cfg.match_score,
        )
        n_hits_graded += len(graded)
        if len(graded) < cfg.min_anchors:
            continue

        # Run DP in both orientations on independent copies, then merge greedily
        # by (-score, -n_anchors) while enforcing max_overlap_fraction on anchors.
        cand_plus = _extract_oriented_chains(graded, orientation="plus", cfg=cfg, used_pairs=set())
        cand_minus = _extract_oriented_chains(graded, orientation="minus", cfg=cfg, used_pairs=set())
        candidates = sorted(
            [*cand_plus, *cand_minus],
            key=lambda item: (
                -item[0],
                -len(item[2]),
                item[2][0].o1,
                item[2][0].o2,
                item[1],
            ),
        )

        n_chr_span = chr_max_order.get(chrom, 1)
        eff_n = max(1, n_chr_span - cfg.min_gap)
        n_upper_cells = max(1.0, eff_n * (eff_n + 1) / 2.0)
        m_hits = len(graded)

        accepted_anchor_pairs: set[tuple[int, int]] = set()
        for score, orientation, chain in candidates:
            pair_set = {(h.o1, h.o2) for h in chain}
            ov = len(pair_set & accepted_anchor_pairs) / len(pair_set)
            if ov > cfg.max_overlap_fraction:
                continue
            s1, e1 = min(h.o1 for h in chain), max(h.o1 for h in chain)
            s2, e2 = min(h.o2 for h in chain), max(h.o2 for h in chain)
            l1 = e1 - s1 + 1
            l2 = e2 - s2 + 1
            band_area = min(float(l1 * l2), float(cfg.max_gap * (l1 + l2)))
            mu = m_hits * band_area / n_upper_cells
            pval = _poisson_upper_tail(len(chain), mu)
            if pval > cfg.max_pvalue:
                n_pvalue_filtered += 1
                continue

            accepted_anchor_pairs |= pair_set
            source_idx += 1
            anchors = [
                Anchor((genome_str, h.g1), (genome_str, h.g2))
                for h in chain
            ]
            block = make_block(
                panel,
                genome_str,
                genome_str,
                chrom,
                chrom,
                anchors,
                source="intrachromosomal_self_synteny",
                source_index=source_idx,
                score=round(score, 4),
                pvalue=pval,
                tandem_ratio=0.0,
            )
            block.header_direction = orientation
            blocks.append(block)

            ks_vals = [
                v
                for a in block.anchors
                if (v := norm_ks.get(_pair_key(a.gene1, a.gene2))) is not None
            ]
            if len(ks_vals) >= cfg.ks_min_anchors:
                med_ks: float | None = round(float(statistics.median(ks_vals)), 6)
                ks_status = "evaluated"
            else:
                med_ks = None
                ks_status = "unknown"

            block_stats.append(
                {
                    "block_id": block.block_id,
                    "genome": genome_str,
                    "chromosome": chrom,
                    "direction": block.direction,
                    "n_anchors": block.n_anchors,
                    "start_order1": s1,
                    "end_order1": e1,
                    "start_order2": s2,
                    "end_order2": e2,
                    "order_gap": s2 - e1,
                    "density1": round(len({h.o1 for h in chain}) / l1, 4),
                    "density2": round(len({h.o2 for h in chain}) / l2, 4),
                    "score": round(score, 4),
                    "pvalue": pval,
                    "n_ks_anchors": len(ks_vals),
                    "median_ks": med_ks,
                    "ks_status": ks_status,
                    "coordinate_system": "gene_order",
                }
            )

    summary = {
        "genome": genome_str,
        "config": asdict(cfg),
        "n_blast_rows": n_blast_total,
        "n_same_chr_raw_hits": n_same_chr_raw,
        "n_diagonal_or_tandem_skipped": n_diagonal_or_tandem_skipped,
        "n_hits_after_tandem_collapse": n_hits_after_tandem,
        "n_hits_graded": n_hits_graded,
        "n_pvalue_filtered": n_pvalue_filtered,
        "n_blocks": len(blocks),
        "chromosomes_with_blocks": sorted({b.chromosome1 for b in blocks}),
    }
    return SelfSyntenyResult(
        genome=genome_str,
        blocks=blocks,
        block_stats=block_stats,
        summary=summary,
    )


def write_self_synteny_tsv(result: SelfSyntenyResult, path: str | Path) -> Path:
    """Write recovered intrachromosomal self-synteny block summary TSV."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "block_id",
        "genome",
        "chromosome",
        "direction",
        "n_anchors",
        "start_order1",
        "end_order1",
        "start_order2",
        "end_order2",
        "order_gap",
        "density1",
        "density2",
        "score",
        "pvalue",
        "n_ks_anchors",
        "median_ks",
        "ks_status",
        "coordinate_system",
    ]
    with out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in result.block_stats:
            out_row = dict(row)
            if out_row["median_ks"] is None:
                out_row["median_ks"] = "unknown"
            writer.writerow(out_row)
    return out


__all__ = [
    "SelfSyntenyConfig",
    "SelfSyntenyResult",
    "scan_intrachromosomal_self_synteny",
    "write_self_synteny_tsv",
]
