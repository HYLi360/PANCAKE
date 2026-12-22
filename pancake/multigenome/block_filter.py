#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Principled Stage 2 collinear block filtering with quota dominance and flanking-gene context (ARCHITECTURE §2.4).

Goes beyond the two-sided density minimum ``min(d1, d2) >= threshold`` — which
systematically discards genuine 1:1 ortholog arms whenever two genomes differ in
annotated gene count or one lineage underwent post-speciation WGD fractionation —
with a deterministic three-tier selection funnel:

1. **Tier 1 (Primary Orthology + Anchor-Interleaving Quota Dominance)**:
   Separates primary orthologs / declared post-WGD co-orthologs from ancient WGD
   paralogs via homology-rank scores (``.blockinfo`` ``homo1..homo5``) and/or
   normalized ``.coll`` DP grade (``score / n_anchors``) + ``pvalue``, while
   enforcing ploidy-aware pairwise syntenic copy quotas ``(q1, q2)`` using both
   exact anchor-gene multiplicity and *interleaved-anchor* occupancy on different
   target loci (blocking fractionated ancient paralog shadows while preserving
   embedded local micro-inversions in empty span pockets).
2. **Tier 2a (Same-Pair ±W Flanking-Gene Continuity Rescue)**:
   Adapts WGDI's ±50 flanking-gene synteny principle to Stage 2: borderline
   non-shadowed blocks (e.g. pericentromeric sparse blocks or ``pvalue`` near
   boundary) directly flanked on ``(chr1, chr2)`` by concordant Tier-1 primary
   anchors are rescued with full provenance.
3. **Tier 2b (Cross-Genome ±W Flanking-Gene Triangulation)**:
   Borderline non-shadowed blocks across inter-chromosomal breakpoints or in
   distant outgroups are rescued when multiple third genomes map both sides'
   anchors to the same collinear locus within ``±flank_window`` genes, rejecting
   ancient paralogs whose two sides project to distinct WGD copies in third
   genomes.
"""

from __future__ import annotations

import bisect
import logging
import math
import statistics
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from typing import Iterable, Mapping

from pancake.diagnostics import TRACE
from pancake.multigenome.column_evidence import _pair_key, detect_bimodal_ks_cutoff
from pancake.multigenome.model import (
    GeneKey,
    Panel,
    RawBlock,
)

logger = logging.getLogger(__name__)


@dataclass(frozen=True)
class BlockFilterConfig:
    """Parameters for the ``orthology_quota`` Stage 2 block filter."""

    max_pvalue: float = 0.05
    min_homo_primary: float = 0.50
    min_homo_polyploid: float = 0.45
    min_homo_polyploid_k: float = 0.85
    min_score_per_anchor: float = 38.0
    min_score_per_anchor_polyploid: float = 36.0
    polyploid_density_scale: float = 0.80
    polyploid_sparse_density_scale: float = 0.50
    asymmetric_min_density_floor: float = 0.25
    diverged_relax_min_anchors: int = 25
    diverged_relax_max_density: float = 0.25
    diverged_relax_min_density: float = 0.20
    diverged_relax_min_homo: float = 0.50
    diverged_relax_min_score_per_anchor: float = 38.0
    flank_min_max_density: float = 0.25
    flank_min_min_density: float = 0.18
    max_tandem_ratio: float = 0.50
    max_quota_overlap: float = 0.50
    interleave_min_anchors: int = 3
    same_target_margin: int = 50
    flank_window: int = 50
    flank_min_anchors: int = 5
    min_flank_block_anchors: int = 5
    flank_min_homo: float = 0.50
    flank_min_score_per_anchor: float = 36.0
    flank_min_third_genomes: int = 2
    enable_same_pair_flank_rescue: bool = True
    enable_cross_genome_flank_rescue: bool = True
    enable_ks_gating: bool = True
    ks_min_anchors: int = 3
    allow_diploid_self: bool = False

    def __post_init__(self) -> None:
        if not 0 <= self.max_pvalue <= 1:
            raise ValueError("max_pvalue must be in [0, 1]")
        if not -1 <= self.min_homo_primary <= 1:
            raise ValueError("min_homo_primary must be in [-1, 1]")
        if not 0 < self.max_quota_overlap <= 1:
            raise ValueError("max_quota_overlap must be in (0, 1]")
        if not 0 <= self.polyploid_density_scale <= 1:
            raise ValueError("polyploid_density_scale must be in [0, 1]")
        if not 0 <= self.polyploid_sparse_density_scale <= 1:
            raise ValueError("polyploid_sparse_density_scale must be in [0, 1]")
        if self.diverged_relax_min_anchors < 1:
            raise ValueError("diverged_relax_min_anchors must be >= 1")
        if self.interleave_min_anchors < 1 or self.flank_window < 1:
            raise ValueError("interleave_min_anchors and flank_window must be >= 1")
        if self.flank_min_anchors < 1 or self.min_flank_block_anchors < 1:
            raise ValueError("flank anchor minimums must be >= 1")
        if self.flank_min_third_genomes < 1:
            raise ValueError("flank_min_third_genomes must be >= 1")
        if self.ks_min_anchors < 1:
            raise ValueError("ks_min_anchors must be >= 1")


@dataclass
class BlockFilterResult:
    active_blocks: list[RawBlock]
    rejected_blocks: list[dict]
    rejected_objects: list[RawBlock]
    accepted_audit: list[dict]
    summary: dict


@dataclass(slots=True)
class _IndexedBlock:
    block: RawBlock
    index: int
    d1: float
    d2: float
    g1: int
    g2: int
    s1: int
    e1: int
    s2: int
    e2: int
    o1s: list[int]
    o2s: list[int]
    score_per_anchor: float | None
    has_orthology_evidence: bool


def _index_block(block: RawBlock, index: int, panel: Panel) -> _IndexedBlock:
    genes = panel.genes
    o1s: list[int] = []
    o2s: list[int] = []
    for anchor in block.anchors:
        o1s.append(genes[anchor.gene1].order)
        o2s.append(genes[anchor.gene2].order)
    o1s.sort()
    o2s.sort()
    s1, e1 = o1s[0], o1s[-1]
    s2, e2 = o2s[0], o2s[-1]
    # Unique gene counts & max internal gaps directly from sorted orders
    # (unique gene order per chromosome is enforced by Panel.__init__).
    uniq1 = 1
    g1 = 0
    prev = s1
    for o in o1s[1:]:
        if o != prev:
            uniq1 += 1
            gap = o - prev - 1
            if gap > g1:
                g1 = gap
            prev = o
    uniq2 = 1
    g2 = 0
    prev = s2
    for o in o2s[1:]:
        if o != prev:
            uniq2 += 1
            gap = o - prev - 1
            if gap > g2:
                g2 = gap
            prev = o
    d1 = uniq1 / (e1 - s1 + 1)
    d2 = uniq2 / (e2 - s2 + 1)
    s_per_n = (
        block.score / block.n_anchors
        if block.score is not None and block.n_anchors > 0
        else None
    )
    has_orth = block.homo_scores is not None or block.score is not None
    return _IndexedBlock(
        block=block,
        index=index,
        d1=d1,
        d2=d2,
        g1=g1,
        g2=g2,
        s1=s1,
        e1=e1,
        s2=s2,
        e2=e2,
        o1s=o1s,
        o2s=o2s,
        score_per_anchor=s_per_n,
        has_orthology_evidence=has_orth,
    )


def _reject_record(ib: _IndexedBlock, reasons: list[str]) -> dict:
    b = ib.block
    rec = {
        "block_id": b.block_id,
        "pair": b.pair,
        "n_anchors": b.n_anchors,
        "density1": ib.d1,
        "density2": ib.d2,
        "gap1": ib.g1,
        "gap2": ib.g2,
        "reasons": reasons,
    }
    if b.score is not None:
        rec["score"] = b.score
    if b.pvalue is not None:
        rec["pvalue"] = b.pvalue
    if b.homo_scores is not None:
        rec["homo1"] = b.homo_scores[0]
    return rec


def _accept_record(ib: _IndexedBlock, tier: str, detail: dict | None = None) -> dict:
    b = ib.block
    rec = {
        "block_id": b.block_id,
        "pair": list(b.pair),
        "n_anchors": b.n_anchors,
        "density1": round(ib.d1, 4),
        "density2": round(ib.d2, 4),
        "tier": tier,
    }
    if b.score is not None:
        rec["score"] = b.score
    if b.pvalue is not None:
        rec["pvalue"] = b.pvalue
    if b.homo_scores is not None:
        rec["homo1"] = b.homo_scores[0]
    if detail:
        rec["detail"] = detail
    return rec


def _rank_key(ib: _IndexedBlock) -> tuple:
    b = ib.block
    primary_score = b.score if b.score is not None else float(b.n_anchors)
    homo1 = b.homo_scores[0] if b.homo_scores is not None else min(ib.d1, ib.d2)
    return (-primary_score, -homo1, -b.n_anchors, b.block_id)


def _passes_tier1_quality(
    ib: _IndexedBlock,
    *,
    is_polyploid_pair: bool,
    polyploid_k: int,
    q1: int = 1,
    q2: int = 1,
    size_ratio: float,
    min_block_density: float,
    cfg: BlockFilterConfig,
) -> tuple[bool, str | None, str]:
    b = ib.block
    if b.tandem_ratio is not None and b.tandem_ratio > cfg.max_tandem_ratio:
        return False, "tandem_block", ""
    if not ib.has_orthology_evidence:
        if min(ib.d1, ib.d2) < min_block_density:
            return False, "low_density", ""
        return True, None, "tier1_density"
    if b.pvalue is not None and b.pvalue > cfg.max_pvalue:
        return False, "high_pvalue", ""

    # Orthology quality gate first so relaxed-density checks only apply to
    # statistically supported, high-orthology blocks.
    if b.homo_scores is not None:
        h1 = b.homo_scores[0]
        if is_polyploid_pair:
            hk_idx = min(len(b.homo_scores), max(2, polyploid_k)) - 1
            hk = b.homo_scores[hk_idx]
            s_ok = (
                ib.score_per_anchor is None
                or ib.score_per_anchor >= cfg.min_score_per_anchor_polyploid
            )
            if not (h1 >= cfg.min_homo_polyploid or (hk >= cfg.min_homo_polyploid_k and s_ok)):
                return False, "orthology_gate", ""
        elif h1 < cfg.min_homo_primary:
            return False, "orthology_gate", ""
    else:
        assert ib.score_per_anchor is not None
        min_s = (
            cfg.min_score_per_anchor_polyploid
            if is_polyploid_pair
            else cfg.min_score_per_anchor
        )
        if ib.score_per_anchor < min_s:
            return False, "orthology_gate", ""

    # Continuity gate:
    # - 1:1 diploid pairs: denser side satisfies min_block_density while the sparser
    #   side scales with the two genomes' gene-count ratio.  For deeply diverged /
    #   high-turnover orthologs (e.g. Os11/12, 105-Mya Ananas) where gene loss lowers
    #   raw density below 0.50, large (>=25 anchors), high-score/N, high-homo1 blocks
    #   qualify under `tier1_diverged_ortholog` while keeping short double-sparse
    #   noise blocks rejected.
    # - 1:k polyploid/post-WGD pairs (or self): biased fractionation lowers density
    #   asynchronously on the diploid side (e.g. maize2 vs Sorghum d1=0.31..0.39,
    #   d2=0.56..0.71); require dense side >= poly_dense and sparse side >= poly_sparse,
    #   with large-block diverged relaxation for deep polyploid pairs.
    tier_name = "tier1_primary"
    if min_block_density > 0:
        max_d = max(ib.d1, ib.d2)
        min_d = min(ib.d1, ib.d2)
        if is_polyploid_pair:
            poly_dense = cfg.polyploid_density_scale * min_block_density
            poly_sparse = cfg.polyploid_sparse_density_scale * min_block_density
            # Biased fractionation lowers density on the diploid (higher-quota)
            # side while keeping the polyploid (lower-quota) side dense (e.g.
            # maize2 vs Sorghum: d_diploid=0.31..0.39, d_polyploid=0.56..0.71).
            # Enforce this directionality when q1 != q2 so sparse ancient-WGD
            # paralogs with d_poly < poly_dense cannot flood ColumnModel.
            if q1 > q2:
                passes_poly = ib.d2 >= poly_dense and ib.d1 >= poly_sparse
            elif q2 > q1:
                passes_poly = ib.d1 >= poly_dense and ib.d2 >= poly_sparse
            else:
                passes_poly = min_d >= poly_dense
            if not passes_poly:
                return False, "low_density", ""
        else:
            min_side_floor = min(
                min_block_density,
                max(cfg.asymmetric_min_density_floor, min_block_density * size_ratio * 0.75),
            )
            if max_d < min_block_density or min_d < min_side_floor:
                relax_ok = (
                    b.n_anchors >= cfg.diverged_relax_min_anchors
                    and max_d >= min(min_block_density, cfg.diverged_relax_max_density)
                    and min_d >= min(min_block_density, cfg.diverged_relax_min_density)
                    and (
                        ib.score_per_anchor is None
                        or ib.score_per_anchor >= cfg.diverged_relax_min_score_per_anchor
                    )
                    and (
                        b.homo_scores is None
                        or b.homo_scores[0] >= cfg.diverged_relax_min_homo
                    )
                )
                if not relax_ok:
                    return False, "low_density", ""
                tier_name = "tier1_diverged_ortholog"
    return True, None, tier_name


def _passes_flank_floor(
    ib: _IndexedBlock,
    *,
    is_polyploid_pair: bool,
    min_block_density: float,
    cfg: BlockFilterConfig,
) -> bool:
    b = ib.block
    if b.tandem_ratio is not None and b.tandem_ratio > cfg.max_tandem_ratio:
        return False
    if not ib.has_orthology_evidence:
        return max(ib.d1, ib.d2) >= 0.5 * min_block_density
    if min_block_density > 0:
        max_floor = min(cfg.flank_min_max_density, min_block_density)
        min_floor = min(cfg.flank_min_min_density, min_block_density)
        if max(ib.d1, ib.d2) < max_floor or min(ib.d1, ib.d2) < min_floor:
            return False
    if ib.score_per_anchor is not None and ib.score_per_anchor < cfg.flank_min_score_per_anchor:
        return False
    if b.homo_scores is not None:
        min_h = cfg.min_homo_polyploid if is_polyploid_pair else cfg.flank_min_homo
        if b.homo_scores[0] < min_h:
            return False
    return True


def _quota_shadowed(
    ib: _IndexedBlock,
    acc_c1: Mapping[str, list[tuple[int, int, list[int], str, int, int]]],
    acc_c2: Mapping[str, list[tuple[int, int, list[int], str, int, int]]],
    cov1: Counter[GeneKey],
    cov2: Counter[GeneKey],
    q1: int,
    q2: int,
    cfg: BlockFilterConfig,
) -> tuple[bool, str | None]:
    n = ib.block.n_anchors
    anchors = ib.block.anchors
    ov1_g = sum(1 for a in anchors if cov1[a.gene1] >= q1)
    ov2_g = sum(1 for a in anchors if cov2[a.gene2] >= q2)
    if ov1_g / n > cfg.max_quota_overlap or ov2_g / n > cfg.max_quota_overlap:
        return True, "gene_quota_shadowed"

    def _side_interleaved(
        b_s: int,
        b_e: int,
        b_o_list: list[int],
        b_other_c: str,
        b_other_s: int,
        b_other_e: int,
        acc_list: list[tuple[int, int, list[int], str, int, int]],
        quota: int,
    ) -> bool:
        interleavers: list[tuple[int, int]] = []
        margin = cfg.same_target_margin
        min_in = cfg.interleave_min_anchors
        for s, e, o_list, oc, os_, oe in acc_list:
            if e < b_s or s > b_e:
                continue
            lo = bisect.bisect_left(o_list, b_s)
            hi = bisect.bisect_right(o_list, b_e)
            if hi - lo < min_in:
                continue  # empty pocket (e.g. embedded micro-inversion) does not shadow
            if oc == b_other_c and not (oe + margin < b_other_s or os_ - margin > b_other_e):
                continue  # same target locus neighborhood
            interleavers.append((o_list[lo], o_list[hi - 1]))
        if len(interleavers) < quota:
            return False
        occ = sum(
            1
            for o in b_o_list
            if sum(1 for ls, le in interleavers if ls <= o <= le) >= quota
        )
        return (occ / n) > cfg.max_quota_overlap

    b = ib.block
    if _side_interleaved(
        ib.s1, ib.e1, ib.o1s, b.chromosome2, ib.s2, ib.e2, acc_c1.get(b.chromosome1, []), q1
    ):
        return True, "interleaving_quota_shadowed"
    if _side_interleaved(
        ib.s2, ib.e2, ib.o2s, b.chromosome1, ib.s1, ib.e1, acc_c2.get(b.chromosome2, []), q2
    ):
        return True, "interleaving_quota_shadowed"
    return False, None


def _invades_accepted_block(
    ib: _IndexedBlock,
    acc_c1: Mapping[str, list[tuple[int, int, list[int], str, int, int]]],
    acc_c2: Mapping[str, list[tuple[int, int, list[int], str, int, int]]],
    q1: int,
    q2: int,
    cfg: BlockFilterConfig,
) -> bool:
    """Return True if a Tier-1b candidate subsumes >=50% of a higher-tier block on a different locus."""
    margin = cfg.same_target_margin
    min_in = cfg.interleave_min_anchors

    def _side_invades(
        b_s: int,
        b_e: int,
        b_o: list[int],
        b_oc: str,
        b_os: int,
        b_oe: int,
        acc_list: list[tuple[int, int, list[int], str, int, int]],
        quota: int,
    ) -> bool:
        if quota > 1:
            return False
        for s, e, o_list, oc, os_, oe in acc_list:
            if e < b_s or s > b_e or not o_list:
                continue
            if oc == b_oc and not (oe + margin < b_os or os_ - margin > b_oe):
                continue
            lo = bisect.bisect_left(o_list, b_s)
            hi = bisect.bisect_right(o_list, b_e)
            if hi - lo < min_in or (hi - lo) / len(o_list) < cfg.max_quota_overlap:
                continue
            clo = bisect.bisect_left(b_o, s)
            chi = bisect.bisect_right(b_o, e)
            if chi - clo >= min_in:
                return True
        return False

    b = ib.block
    return _side_invades(
        ib.s1, ib.e1, ib.o1s, b.chromosome2, ib.s2, ib.e2, acc_c1.get(b.chromosome1, []), q1
    ) or _side_invades(
        ib.s2, ib.e2, ib.o2s, b.chromosome1, ib.s1, ib.e1, acc_c2.get(b.chromosome2, []), q2
    )


def _record_accepted_state(
    ib: _IndexedBlock,
    cov1: Counter[GeneKey],
    cov2: Counter[GeneKey],
    acc_c1: dict[str, list[tuple[int, int, list[int], str, int, int]]],
    acc_c2: dict[str, list[tuple[int, int, list[int], str, int, int]]],
) -> None:
    b = ib.block
    for a in b.anchors:
        cov1[a.gene1] += 1
        cov2[a.gene2] += 1
    acc_c1[b.chromosome1].append((ib.s1, ib.e1, ib.o1s, b.chromosome2, ib.s2, ib.e2))
    acc_c2[b.chromosome2].append((ib.s2, ib.e2, ib.o2s, b.chromosome1, ib.s1, ib.e1))


def _same_pair_flank_support(
    ib: _IndexedBlock,
    pts1: Mapping[str, list[tuple[int, str, int]]],
    pts1_keys: Mapping[str, list[int]],
    pts2: Mapping[str, list[tuple[int, str, int]]],
    pts2_keys: Mapping[str, list[int]],
    cfg: BlockFilterConfig,
) -> tuple[bool, dict]:
    """Check ±flank_window primary anchors outside [s, e] on both chromosomes."""
    b = ib.block
    w = cfg.flank_window
    tol = 2 * w

    def _side_counts(
        chrom: str,
        s: int,
        e: int,
        other_chrom: str,
        other_s: int,
        other_e: int,
        pts_map: Mapping[str, list[tuple[int, str, int]]],
        keys_map: Mapping[str, list[int]],
    ) -> tuple[int, int, int, int]:
        pts = pts_map.get(chrom, [])
        keys = keys_map.get(chrom, [])
        if not pts:
            return 0, 0, 0, 0
        lo = bisect.bisect_left(keys, s - w)
        hi = bisect.bisect_right(keys, e + w)
        ls = lo_disc = rs = ro_disc = 0
        for o, oc, oo in pts[lo:hi]:
            if s <= o <= e:
                continue
            same = oc == other_chrom and (other_s - tol <= oo <= other_e + tol)
            if o < s:
                if same:
                    ls += 1
                else:
                    lo_disc += 1
            else:
                if same:
                    rs += 1
                else:
                    ro_disc += 1
        return ls, lo_disc, rs, ro_disc

    ls1, lo1, rs1, ro1 = _side_counts(
        b.chromosome1, ib.s1, ib.e1, b.chromosome2, ib.s2, ib.e2, pts1, pts1_keys
    )
    ls2, lo2, rs2, ro2 = _side_counts(
        b.chromosome2, ib.s2, ib.e2, b.chromosome1, ib.s1, ib.e1, pts2, pts2_keys
    )
    m = cfg.flank_min_anchors
    side1_ok = (ls1 >= m and ls1 >= lo1) or (rs1 >= m and rs1 >= ro1)
    side2_ok = (ls2 >= m and ls2 >= lo2) or (rs2 >= m and rs2 >= ro2)
    return (side1_ok and side2_ok), {
        "side1_flanks": [ls1, lo1, rs1, ro1],
        "side2_flanks": [ls2, lo2, rs2, ro2],
    }


def filter_raw_blocks(
    blocks: Iterable[RawBlock],
    panel: Panel,
    *,
    mode: str = "orthology_quota",
    min_block_anchors: int = 8,
    min_block_density: float = 0.5,
    max_block_gap: int = 0,
    genome_copies: Mapping[str, int] | None = None,
    pair_quotas: Mapping[tuple[str, str], tuple[int, int]] | None = None,
    config: BlockFilterConfig | None = None,
    ks_index: Mapping[tuple[GeneKey, GeneKey], float] | None = None,
    use_ks: bool = True,
    include_accepted_audit: bool = True,
) -> BlockFilterResult:
    """Filter pairwise RawBlocks for Stage 2 ingestion into ColumnModel."""
    if mode not in ("density", "orthology_quota"):
        raise ValueError(f"unknown block filter mode: {mode}")
    cfg = config or BlockFilterConfig()
    indexed = [_index_block(b, i, panel) for i, b in enumerate(blocks)]

    if mode == "density":
        active: list[RawBlock] = []
        rejected: list[dict] = []
        rej_obj: list[RawBlock] = []
        acc_audit: list[dict] = []
        reason_counts: Counter[str] = Counter()
        for ib in indexed:
            reasons: list[str] = []
            if ib.block.n_anchors < min_block_anchors:
                reasons.append("too_few_anchors")
            if max_block_gap > 0 and max(ib.g1, ib.g2) > max_block_gap:
                reasons.append("internal_gap")
            if min(ib.d1, ib.d2) < min_block_density:
                reasons.append("low_density")
            if reasons:
                rejected.append(_reject_record(ib, reasons))
                rej_obj.append(ib.block)
                for r in reasons:
                    reason_counts[r] += 1
            else:
                active.append(ib.block)
                acc_audit.append(_accept_record(ib, "density"))
        if logger.isEnabledFor(TRACE):
            input_by_pair = Counter((b.genome1, b.genome2) for b in indexed)
            active_by_pair = Counter((b.genome1, b.genome2) for b in active)
            for pair in sorted(input_by_pair):
                logger.log(
                    TRACE,
                    "filter pair %s+%s: input=%d accepted=%d",
                    pair[0], pair[1], input_by_pair[pair], active_by_pair.get(pair, 0),
                )
        return BlockFilterResult(
            active_blocks=active,
            rejected_blocks=rejected,
            rejected_objects=rej_obj,
            accepted_audit=acc_audit,
            summary={
                "mode": "density",
                "n_input": len(indexed),
                "n_active": len(active),
                "n_rejected": len(rejected),
                "accepted_by_tier": {"density": len(active)},
                "rejected_by_reason": dict(sorted(reason_counts.items())),
            },
        )

    # Enforce quota when blocks carry orthology evidence OR genome_copies/pair_quotas was explicitly given.
    enforce_quota = (
        genome_copies is not None
        or pair_quotas is not None
        or any(ib.has_orthology_evidence for ib in indexed)
    )
    copies = {g: max(1, int((genome_copies or {}).get(g, 1))) for g in panel.genomes}
    norm_pair_quotas: dict[tuple[str, str], tuple[int, int]] = {}
    if pair_quotas is not None:
        for (pa, pb), (qa, qb) in pair_quotas.items():
            qa_i, qb_i = int(qa), int(qb)
            if pa == pb:
                if qa_i < 0 or qb_i < 0:
                    raise ValueError(f"self pair_quotas must be >= 0 for {(pa, pb)}: {(qa_i, qb_i)}")
            elif qa_i < 1 or qb_i < 1:
                raise ValueError(f"cross-genome pair_quotas must be >= 1 for {(pa, pb)}: {(qa_i, qb_i)}")
            norm_pair_quotas[(str(pa), str(pb))] = (qa_i, qb_i)
    genome_sizes = Counter(gene.genome for gene in panel.genes.values())
    by_pair: dict[tuple[str, str], list[_IndexedBlock]] = defaultdict(list)
    for ib in indexed:
        by_pair[(ib.block.genome1, ib.block.genome2)].append(ib)

    accepted_by_idx: dict[int, tuple[_IndexedBlock, str, dict | None]] = {}
    hard_rejected: dict[int, list[str]] = {}
    soft_rejected: dict[int, list[str]] = {}

    pair_state: dict[
        tuple[str, str],
        tuple[
            int,
            int,
            bool,
            Counter[GeneKey],
            Counter[GeneKey],
            dict[str, list[tuple[int, int, list[int], str, int, int]]],
            dict[str, list[tuple[int, int, list[int], str, int, int]]],
        ],
    ] = {}
    resolved_pair_quotas_audit: dict[str, list[int]] = {}

    norm_ks: dict[tuple[GeneKey, GeneKey], float] = (
        {
            _pair_key(k1, k2): float(v)
            for (k1, k2), v in ks_index.items()
            if math.isfinite(v) and v >= 0.0
        }
        if (use_ks and cfg.enable_ks_gating and ks_index)
        else {}
    )
    ks_stratification: list[dict] = []

    # Tier 1a: Primary Orthology Quality + Bimodal Ks Stratification + Interleaving-Aware Quota Dominance
    # Diverged-ortholog candidates (Tier 1b) are deferred until primary blocks and primary-flanked
    # continuations claim each pair's (q1, q2) copy quota, preventing young-WGD lower-density paralogs
    # from shadowing or invading primary 1:1 orthologs while keeping uncovered diverged loci rescued.
    tier1b_by_pair: dict[tuple[str, str], list[_IndexedBlock]] = defaultdict(list)
    for (g1, g2), p_blocks in sorted(by_pair.items()):
        is_self = g1 == g2
        if is_self:
            has_any_orth = any(ib.has_orthology_evidence for ib in p_blocks)
            if (g1, g1) in norm_pair_quotas:
                pq_self = norm_pair_quotas[(g1, g1)][0]
                if pq_self <= 0 and has_any_orth and not cfg.allow_diploid_self:
                    resolved_pair_quotas_audit[f"{g1}:{g1}"] = [0, 0]
                    for ib in p_blocks:
                        hard_rejected[ib.index] = ["self_diploid_ancient_wgd"]
                        ib.o1s = []
                        ib.o2s = []
                    continue
                q1 = q2 = max(1, pq_self)
                is_poly_pair = pq_self >= 1
                poly_k = pq_self + 1 if pq_self >= 1 else 1
            else:
                if copies[g1] <= 1 and has_any_orth and not cfg.allow_diploid_self:
                    for ib in p_blocks:
                        hard_rejected[ib.index] = ["self_diploid_ancient_wgd"]
                        ib.o1s = []
                        ib.o2s = []
                    continue
                q1 = q2 = max(1, copies[g1] - 1) if copies[g1] > 1 else 1
                is_poly_pair = copies[g1] > 1
                poly_k = copies[g1]
            if norm_pair_quotas:
                resolved_pair_quotas_audit[f"{g1}:{g1}"] = [q1, q2]
        else:
            if (g1, g2) in norm_pair_quotas:
                q1, q2 = norm_pair_quotas[(g1, g2)]
            elif (g2, g1) in norm_pair_quotas:
                q2, q1 = norm_pair_quotas[(g2, g1)]
            else:
                q1 = copies[g2]
                q2 = copies[g1]
            is_poly_pair = max(q1, q2) > 1
            poly_k = max(q1, q2)
            if norm_pair_quotas:
                resolved_pair_quotas_audit[f"{g1}:{g2}"] = [q1, q2]

        # Pair-level bimodal Ks valley stratification (blocks with < ks_min_anchors
        # finite Ks values stay `unknown` per Hard Rule #4 and are never Ks-rejected).
        block_med_ks: dict[int, float] = {}
        pair_ks_cutoff: float | None = None
        if norm_ks:
            ks_items: list[tuple[float, int]] = []
            for ib in p_blocks:
                b = ib.block
                if b.tandem_ratio is not None and b.tandem_ratio > cfg.max_tandem_ratio:
                    continue
                vals = [
                    v
                    for a in b.anchors
                    if a.gene1 != a.gene2
                    and (v := norm_ks.get(_pair_key(a.gene1, a.gene2))) is not None
                ]
                if len(vals) >= cfg.ks_min_anchors:
                    med = float(statistics.median(vals))
                    block_med_ks[ib.index] = med
                    if (
                        b.n_anchors >= min_block_anchors
                        and (b.pvalue is None or b.pvalue <= cfg.max_pvalue)
                    ):
                        ks_items.append((med, b.n_anchors))
            if ks_items:
                strat = detect_bimodal_ks_cutoff(ks_items)
                pair_ks_cutoff = strat["cutoff"]
                n_ks_old = (
                    sum(1 for med in block_med_ks.values() if med > pair_ks_cutoff)
                    if pair_ks_cutoff is not None
                    else 0
                )
                ks_stratification.append(
                    {
                        "pair": [g1, g2],
                        "n_blocks_with_ks": len(block_med_ks),
                        "n_ancient_rejected": n_ks_old,
                        **strat,
                    }
                )

        n1 = max(1, genome_sizes.get(g1, 1))
        n2 = max(1, genome_sizes.get(g2, 1))
        size_ratio = min(n1, n2) / max(n1, n2)

        cov1: Counter[GeneKey] = Counter()
        cov2: Counter[GeneKey] = Counter()
        acc_c1: dict[str, list[tuple[int, int, list[int], str, int, int]]] = defaultdict(list)
        acc_c2: dict[str, list[tuple[int, int, list[int], str, int, int]]] = defaultdict(list)

        for ib in sorted(p_blocks, key=_rank_key):
            b = ib.block
            if max_block_gap > 0 and max(ib.g1, ib.g2) > max_block_gap:
                hard_rejected[ib.index] = ["internal_gap"]
                ib.o1s = []
                ib.o2s = []
                continue
            if b.n_anchors < min_block_anchors:
                if b.n_anchors < min(cfg.min_flank_block_anchors, min_block_anchors):
                    hard_rejected[ib.index] = ["too_few_anchors"]
                    ib.o1s = []
                    ib.o2s = []
                else:
                    soft_rejected[ib.index] = ["too_few_anchors"]
                continue
            if pair_ks_cutoff is not None and (bks := block_med_ks.get(ib.index)) is not None:
                if bks > pair_ks_cutoff:
                    hard_rejected[ib.index] = ["ks_ancient_paralog"]
                    ib.o1s = []
                    ib.o2s = []
                    continue
            ok_q, q_rsn, tier = _passes_tier1_quality(
                ib,
                is_polyploid_pair=is_poly_pair,
                polyploid_k=poly_k,
                q1=q1,
                q2=q2,
                size_ratio=size_ratio,
                min_block_density=min_block_density,
                cfg=cfg,
            )
            if not ok_q:
                assert q_rsn is not None
                if q_rsn == "tandem_block":
                    hard_rejected[ib.index] = [q_rsn]
                    ib.o1s = []
                    ib.o2s = []
                else:
                    soft_rejected[ib.index] = [q_rsn]
                continue
            if tier == "tier1_diverged_ortholog":
                tier1b_by_pair[(g1, g2)].append(ib)
                soft_rejected[ib.index] = ["low_density"]
                continue
            if enforce_quota:
                shadowed, s_rsn = _quota_shadowed(ib, acc_c1, acc_c2, cov1, cov2, q1, q2, cfg)
                if shadowed:
                    assert s_rsn is not None
                    hard_rejected[ib.index] = [s_rsn]
                    ib.o1s = []
                    ib.o2s = []
                    continue
            accepted_by_idx[ib.index] = (ib, tier, None)
            _record_accepted_state(ib, cov1, cov2, acc_c1, acc_c2)

        pair_state[(g1, g2)] = (q1, q2, is_poly_pair, cov1, cov2, acc_c1, acc_c2)

    panel_genes = panel.genes
    w = cfg.flank_window

    def _run_same_pair_flank(*, seed_tiers: set[str], mark_shadow: bool) -> None:
        if not cfg.enable_same_pair_flank_rescue:
            return
        for (g1, g2), p_blocks in sorted(by_pair.items()):
            if (g1, g2) not in pair_state:
                continue
            q1, q2, is_poly_pair, cov1, cov2, acc_c1, acc_c2 = pair_state[(g1, g2)]
            pts1: dict[str, list[tuple[int, str, int]]] = defaultdict(list)
            pts2: dict[str, list[tuple[int, str, int]]] = defaultdict(list)
            for ib in p_blocks:
                entry = accepted_by_idx.get(ib.index)
                if entry is None or entry[1] not in seed_tiers:
                    continue
                b = ib.block
                for a in b.anchors:
                    o1 = panel_genes[a.gene1].order
                    o2 = panel_genes[a.gene2].order
                    pts1[b.chromosome1].append((o1, b.chromosome2, o2))
                    pts2[b.chromosome2].append((o2, b.chromosome1, o1))
            pts1_keys = {}
            for chrom, pts in pts1.items():
                pts.sort()
                pts1_keys[chrom] = [p[0] for p in pts]
            pts2_keys = {}
            for chrom, pts in pts2.items():
                pts.sort()
                pts2_keys[chrom] = [p[0] for p in pts]

            for ib in sorted(p_blocks, key=_rank_key):
                if ib.index not in soft_rejected:
                    continue
                if not _passes_flank_floor(
                    ib, is_polyploid_pair=is_poly_pair, min_block_density=min_block_density, cfg=cfg
                ):
                    continue
                shadowed, s_rsn = _quota_shadowed(ib, acc_c1, acc_c2, cov1, cov2, q1, q2, cfg)
                if shadowed:
                    assert s_rsn is not None
                    if mark_shadow:
                        soft_rejected[ib.index] = list(
                            dict.fromkeys(soft_rejected[ib.index] + [s_rsn])
                        )
                    continue
                ok_flank, f_detail = _same_pair_flank_support(
                    ib, pts1, pts1_keys, pts2, pts2_keys, cfg
                )
                if ok_flank:
                    soft_rejected.pop(ib.index, None)
                    accepted_by_idx[ib.index] = (ib, "tier2_flank_same_pair", f_detail)
                    _record_accepted_state(ib, cov1, cov2, acc_c1, acc_c2)

    def _run_cross_genome_flank(*, seed_tiers: set[str], mark_shadow: bool) -> None:
        if not (cfg.enable_cross_genome_flank_rescue and len(panel.genomes) >= 3):
            return
        min_third = min(cfg.flank_min_third_genomes, len(panel.genomes) - 2)
        t1_map: dict[GeneKey, dict[str, tuple[str, int]]] = defaultdict(dict)
        for ib, tier, _ in accepted_by_idx.values():
            b = ib.block
            if b.genome1 == b.genome2 or tier not in seed_tiers:
                continue
            for a in b.anchors:
                gk1, gk2 = a.gene1, a.gene2
                o1 = panel_genes[gk1].order
                o2 = panel_genes[gk2].order
                # Deterministic first-writer wins (blocks already iterated in deterministic order)
                t1_map[gk1].setdefault(b.genome2, (b.chromosome2, o2))
                t1_map[gk2].setdefault(b.genome1, (b.chromosome1, o1))

        for (g1, g2), p_blocks in sorted(by_pair.items()):
            if g1 == g2 or (g1, g2) not in pair_state:
                continue
            q1, q2, is_poly_pair, cov1, cov2, acc_c1, acc_c2 = pair_state[(g1, g2)]
            for ib in sorted(p_blocks, key=_rank_key):
                if ib.index not in soft_rejected:
                    continue
                if not _passes_flank_floor(
                    ib, is_polyploid_pair=is_poly_pair, min_block_density=min_block_density, cfg=cfg
                ):
                    continue
                shadowed, s_rsn = _quota_shadowed(ib, acc_c1, acc_c2, cov1, cov2, q1, q2, cfg)
                if shadowed:
                    assert s_rsn is not None
                    if mark_shadow:
                        soft_rejected[ib.index] = list(
                            dict.fromkeys(soft_rejected[ib.index] + [s_rsn])
                        )
                    continue
                g3_conc: Counter[str] = Counter()
                g3_disc: Counter[str] = Counter()
                for a in ib.block.anchors:
                    m1 = t1_map.get(a.gene1)
                    m2 = t1_map.get(a.gene2)
                    if not m1 or not m2:
                        continue
                    for g3 in m1.keys() & m2.keys():
                        if g3 == g1 or g3 == g2:
                            continue
                        c3a, o3a = m1[g3]
                        c3b, o3b = m2[g3]
                        if c3a == c3b and abs(o3a - o3b) <= w:
                            g3_conc[g3] += 1
                        else:
                            g3_disc[g3] += 1
                min_anc_req = min(cfg.flank_min_anchors, max(3, (ib.block.n_anchors + 1) // 2))
                supporting = sorted(
                    g3
                    for g3, cnt in g3_conc.items()
                    if cnt >= min_anc_req and cnt >= 2 * g3_disc[g3]
                )
                if len(supporting) >= min_third:
                    soft_rejected.pop(ib.index, None)
                    accepted_by_idx[ib.index] = (
                        ib,
                        "tier2_flank_cross_genome",
                        {
                            "supporting_genomes": supporting,
                            "max_concordant_anchors": max(g3_conc[g] for g in supporting),
                        },
                    )
                    _record_accepted_state(ib, cov1, cov2, acc_c1, acc_c2)

    # Primary-seeded flanking rescue (Tier 2a/2b pass 1) claims direct continuations of
    # Tier-1a primary tracts before unanchored Tier-1b diverged blocks compete for quota.
    tier1a_tiers = {"tier1_primary", "tier1_density"}
    _run_same_pair_flank(seed_tiers=tier1a_tiers, mark_shadow=False)
    _run_cross_genome_flank(
        seed_tiers=tier1a_tiers | {"tier2_flank_same_pair"},
        mark_shadow=False,
    )

    # Tier 1b: Diverged-ortholog rescue — strictly fills regions/chromosomes not already
    # covered up to (q1, q2) by Tier 1a and primary-flanked continuations, without invading
    # pre-1b accepted blocks or contradicting single-copy diploid third genomes.
    if tier1b_by_pair:
        pre1b_acc = {
            pk: (
                {c: list(v) for c, v in acc1.items()},
                {c: list(v) for c, v in acc2.items()},
            )
            for pk, (_, _, _, _, _, acc1, acc2) in pair_state.items()
        }

        def _is_single_copy_third(src: str, g3: str) -> bool:
            if copies.get(g3, 1) > 1:
                return False
            if (src, g3) in norm_pair_quotas:
                return norm_pair_quotas[(src, g3)][0] <= 1
            if (g3, src) in norm_pair_quotas:
                return norm_pair_quotas[(g3, src)][1] <= 1
            return True

        dip_map: dict[GeneKey, dict[str, tuple[str, int]]] = defaultdict(dict)
        if len(panel.genomes) >= 3:
            for ib, _tier, _ in accepted_by_idx.values():
                b = ib.block
                if b.genome1 == b.genome2:
                    continue
                g2_dip = _is_single_copy_third(b.genome1, b.genome2)
                g1_dip = _is_single_copy_third(b.genome2, b.genome1)
                for a in b.anchors:
                    if g2_dip:
                        dip_map[a.gene1].setdefault(
                            b.genome2, (b.chromosome2, panel_genes[a.gene2].order)
                        )
                    if g1_dip:
                        dip_map[a.gene2].setdefault(
                            b.genome1, (b.chromosome1, panel_genes[a.gene1].order)
                        )

        for (g1, g2), cands in sorted(tier1b_by_pair.items()):
            q1, q2, is_poly_pair, cov1, cov2, acc_c1, acc_c2 = pair_state[(g1, g2)]
            pre_c1, pre_c2 = pre1b_acc[(g1, g2)]
            for ib in cands:
                if ib.index in accepted_by_idx:
                    continue
                shadowed = False
                s_rsn: str | None = None
                if enforce_quota:
                    shadowed, s_rsn = _quota_shadowed(
                        ib, acc_c1, acc_c2, cov1, cov2, q1, q2, cfg
                    )
                    if not shadowed and _invades_accepted_block(
                        ib, pre_c1, pre_c2, q1, q2, cfg
                    ):
                        shadowed = True
                        s_rsn = "interleaving_quota_shadowed"
                if (
                    not shadowed
                    and not is_poly_pair
                    and g1 != g2
                    and len(panel.genomes) >= 3
                ):
                    g3_conc: Counter[str] = Counter()
                    g3_disc: Counter[str] = Counter()
                    for a in ib.block.anchors:
                        m1 = dip_map.get(a.gene1)
                        m2 = dip_map.get(a.gene2)
                        if not m1 or not m2:
                            continue
                        for g3 in m1.keys() & m2.keys():
                            if g3 == g1 or g3 == g2:
                                continue
                            c3a, o3a = m1[g3]
                            c3b, o3b = m2[g3]
                            if c3a == c3b and abs(o3a - o3b) <= w:
                                g3_conc[g3] += 1
                            else:
                                g3_disc[g3] += 1
                    contra = [
                        g3
                        for g3, cnt in g3_disc.items()
                        if cnt >= cfg.flank_min_anchors and cnt >= 2 * g3_conc[g3]
                    ]
                    supporting = [
                        g3
                        for g3, cnt in g3_conc.items()
                        if cnt >= cfg.flank_min_anchors and cnt >= 2 * g3_disc[g3]
                    ]
                    if contra and not supporting:
                        shadowed = True
                        s_rsn = "cross_genome_paralog_conflict"
                if shadowed:
                    assert s_rsn is not None
                    soft_rejected.pop(ib.index, None)
                    hard_rejected[ib.index] = [s_rsn]
                    ib.o1s = []
                    ib.o2s = []
                    continue
                soft_rejected.pop(ib.index, None)
                accepted_by_idx[ib.index] = (ib, "tier1_diverged_ortholog", None)
                _record_accepted_state(ib, cov1, cov2, acc_c1, acc_c2)

    # Tier 2a/2b pass 2: rescue remaining borderline blocks flanked by Tier 1 (1a + 1b)
    all_tier1 = tier1a_tiers | {"tier1_diverged_ortholog"}
    _run_same_pair_flank(seed_tiers=all_tier1, mark_shadow=True)
    _run_cross_genome_flank(seed_tiers=all_tier1, mark_shadow=True)

    # Preserve original input ordering for determinism across downstream consumers
    active_blocks: list[RawBlock] = []
    rejected_blocks: list[dict] = []
    rejected_objects: list[RawBlock] = []
    accepted_audit: list[dict] = []
    tier_counts: Counter[str] = Counter()
    reason_counts: Counter[str] = Counter()

    for ib in indexed:
        if ib.index in accepted_by_idx:
            _, tier, detail = accepted_by_idx[ib.index]
            active_blocks.append(ib.block)
            if include_accepted_audit:
                accepted_audit.append(_accept_record(ib, tier, detail))
            tier_counts[tier] += 1
        else:
            reasons = hard_rejected.get(ib.index) or soft_rejected.get(ib.index) or ["unknown"]
            rejected_blocks.append(_reject_record(ib, reasons))
            rejected_objects.append(ib.block)
            for r in reasons:
                reason_counts[r] += 1

    if logger.isEnabledFor(logging.DEBUG):
        hard_reasons: Counter[str] = Counter()
        for reasons in hard_rejected.values():
            hard_reasons[reasons[0]] += 1
        soft_reasons: Counter[str] = Counter()
        for reasons in soft_rejected.values():
            soft_reasons[reasons[0]] += 1
        covered_genes: set[GeneKey] = set()
        for ib, _tier, _detail in accepted_by_idx.values():
            for anchor in ib.block.anchors:
                covered_genes.add(anchor.gene1)
                covered_genes.add(anchor.gene2)
        coverage = Counter(gene[0] for gene in covered_genes)
        for (g1, g2), p_blocks in sorted(by_pair.items()):
            state = pair_state.get((g1, g2))
            acc = sum(1 for ib in p_blocks if ib.index in accepted_by_idx)
            if state is None:
                logger.log(
                    TRACE,
                    "filter pair %s+%s: input=%d accepted=%d quotas=skipped",
                    g1, g2, len(p_blocks), acc,
                )
            else:
                q1, q2, is_poly_pair, *_ = state
                logger.log(
                    TRACE,
                    "filter pair %s+%s: input=%d accepted=%d q=(%d,%d)%s",
                    g1, g2, len(p_blocks), acc, q1, q2,
                    " polyploid" if is_poly_pair else "",
                )
        for strat in ks_stratification:
            logger.log(
                TRACE,
                "filter ks cut %s+%s: cutoff=%s blocks_with_ks=%d ancient_rejected=%d",
                strat["pair"][0], strat["pair"][1], strat["cutoff"],
                strat["n_blocks_with_ks"], strat["n_ancient_rejected"],
            )
        logger.debug(
            "stage2 filter detail: hard_rejected=%s soft_rejected=%s "
            "tier1b_deferred=%d gene_coverage=%s",
            ",".join(f"{k}:{v}" for k, v in sorted(hard_reasons.items())) or "-",
            ",".join(f"{k}:{v}" for k, v in sorted(soft_reasons.items())) or "-",
            sum(len(v) for v in tier1b_by_pair.values()),
            " ".join(
                f"{g}:{coverage.get(g, 0)}/{genome_sizes.get(g, 0)}"
                for g in sorted(panel.genomes)
            ),
        )

    summary = {
        "mode": "orthology_quota",
        "config": asdict(cfg),
        "genome_copies": dict(sorted(copies.items())),
        "n_input": len(indexed),
        "n_active": len(active_blocks),
        "n_rejected": len(rejected_blocks),
        "accepted_by_tier": dict(sorted(tier_counts.items())),
        "rejected_by_reason": dict(sorted(reason_counts.items())),
        "ks_stratification": ks_stratification,
    }
    if norm_pair_quotas:
        summary["pair_quotas"] = dict(sorted(resolved_pair_quotas_audit.items()))

    return BlockFilterResult(
        active_blocks=active_blocks,
        rejected_blocks=rejected_blocks,
        rejected_objects=rejected_objects,
        accepted_audit=accepted_audit,
        summary=summary,
    )
