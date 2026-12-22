#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Strictly opt-in pre-WGD protochromosome folding helper (ARCHITECTURE §2.6).

Given a post-WGD ancestral karyotype (e.g. ``AGK12`` with 12 CARs after the
Poaceae rho-WGD, or Papilionoideae ``A8`` after the ~58 Mya legume WGD) and
paralogous collinear blocks (inter-chromosomal self-blocks plus optional
intrachromosomal off-diagonal blocks from
``pancake.multigenome.self_synteny``), this module identifies candidate
paleolog sister CARs and folds them into pre-WGD protochromosome groupings
(e.g. ``AGK12 -> AGK5/7``).

Hard rules strictly enforced:
- **Never force closure (Hard Rule #7)**: competing partners within
  ``ambiguity_ratio``, overlapping paralog spans on the same CAR region,
  non-bipartite conflicts, and cross-epoch Ks mismatches are preserved
  explicitly as ``ambiguous_tie`` / ``unresolved_ties`` rather than arbitrarily
  merged or tie-broken to hit a target chromosome count.
- **``absent`` != ``unknown`` (Hard Rule #4)**: blocks lacking sufficient finite
  Ks estimates carry ``ks_status="unknown"`` and are never silently conflated
  with zero or out-of-window Ks.
- **Determinism & permutation invariance (Hard Rule #3)**: stable
  content-derived ``group_id`` hashes, order-independent Pass 3 classification,
  and canonical sorting produce byte-identical outputs across runs and
  invariant groupings under CAR/genome label permutations.
- **Literal text labels (Hard Rule #8)**: all CAR, block, chromosome, and gene
  identifiers are handled strictly as literal strings.
"""

from __future__ import annotations

import hashlib
import json
import math
import statistics
from collections import Counter, defaultdict, deque
from collections.abc import Iterable, Mapping
from dataclasses import asdict, dataclass, field
from typing import Any

from pancake.multigenome.column_evidence import _pair_key, _split_ks_groups
from pancake.multigenome.model import GeneKey, Panel, RawBlock


@dataclass(frozen=True)
class KsEpochLayer:
    """One KDE-discovered Ks epoch layer across paralogous collinear blocks."""

    layer_index: int
    n_blocks: int
    n_anchors: int
    ks_min: float
    ks_max: float
    ks_median: float
    ks_mean: float
    window_low: float
    window_high: float
    supporting_genomes: tuple[str, ...]
    block_ids: tuple[str, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "layer_index": self.layer_index,
            "n_blocks": self.n_blocks,
            "n_anchors": self.n_anchors,
            "ks_min": self.ks_min,
            "ks_max": self.ks_max,
            "ks_median": self.ks_median,
            "ks_mean": self.ks_mean,
            "window_low": self.window_low,
            "window_high": self.window_high,
            "supporting_genomes": list(self.supporting_genomes),
            "n_supporting_genomes": len(self.supporting_genomes),
            "block_ids": list(self.block_ids),
        }


def _block_genome_tag(blk: RawBlock) -> str:
    g1, g2 = str(blk.genome1), str(blk.genome2)
    if g1 == g2:
        return g1
    return f"{g1}|{g2}" if g1 <= g2 else f"{g2}|{g1}"


def _block_touches_genomes(blk: RawBlock, genome_set: set[str]) -> bool:
    return str(blk.genome1) in genome_set or str(blk.genome2) in genome_set


def discover_paralog_ks_epochs(
    paralog_blocks: Iterable[RawBlock],
    ks_index: Mapping[tuple[GeneKey, GeneKey], float] | None,
    *,
    ks_min_anchors: int = 3,
    max_ks: float = 3.0,
    min_ancient_ks: float = 0.25,
    max_ancient_ks: float = 1.60,
    min_supporting_genomes: int = 1,
    exclude_genomes: Iterable[str] = (),
    max_layers: int = 4,
) -> dict[str, Any]:
    """Discover Ks epoch layers among paralogous collinear blocks using KDE valleys.

    Excludes saturated blocks (``median_ks >= max_ks``) from density peak
    fitting (consistent with ``column_evidence.detect_bimodal_ks_cutoff``) and
    preserves blocks lacking ``ks_min_anchors`` finite Ks values as
    ``unknown`` (Hard Rule #4).
    """
    if ks_min_anchors < 1:
        raise ValueError("ks_min_anchors must be >= 1")
    if max_ks <= 0.0:
        raise ValueError("max_ks must be > 0")
    if not ks_index:
        return {
            "status": "unknown",
            "layers": [],
            "per_genome_layers": {},
            "recommended_layer_index": None,
            "recommended_window": None,
            "n_blocks_scanned": 0,
            "n_blocks_labelled": 0,
            "n_blocks_ks_unknown": 0,
            "n_blocks_ks_saturated": 0,
        }

    norm_ks: dict[tuple[GeneKey, GeneKey], float] = {}
    for (k1, k2), val in ks_index.items():
        if math.isfinite(val) and val >= 0.0:
            norm_ks[_pair_key((str(k1[0]), str(k1[1])), (str(k2[0]), str(k2[1])))] = float(val)

    excluded = {str(g) for g in exclude_genomes}
    ordered_blocks = sorted(paralog_blocks, key=lambda b: str(b.block_id))

    labelled: list[tuple[RawBlock, float, float]] = []
    by_genome: dict[str, list[tuple[RawBlock, float, float]]] = defaultdict(list)
    n_scanned = 0
    n_unknown = 0
    n_saturated = 0

    for blk in ordered_blocks:
        if excluded and _block_touches_genomes(blk, excluded):
            continue
        n_scanned += 1
        vals = [
            v
            for a in blk.anchors
            if a.gene1 != a.gene2
            and (v := norm_ks.get(_pair_key(a.gene1, a.gene2))) is not None
        ]
        if len(vals) < ks_min_anchors:
            n_unknown += 1
            continue
        med = float(statistics.median(vals))
        if med >= max_ks:
            n_saturated += 1
            continue
        w = float(max(1, blk.n_anchors))
        labelled.append((blk, med, w))
        by_genome[_block_genome_tag(blk)].append((blk, med, w))

    if not labelled:
        return {
            "status": "unknown",
            "layers": [],
            "per_genome_layers": {},
            "recommended_layer_index": None,
            "recommended_window": None,
            "n_blocks_scanned": n_scanned,
            "n_blocks_labelled": 0,
            "n_blocks_ks_unknown": n_unknown,
            "n_blocks_ks_saturated": n_saturated,
        }

    raw_groups = _split_ks_groups(labelled, max_layers=max_layers)

    # Derive conservative window bounds per layer using adjacent-layer midpoints
    # (and padded IQR margins on outer boundaries).
    group_stats: list[tuple[list[tuple[RawBlock, float]], float, float, float, float]] = []
    for grp in raw_groups:
        ks_vals = sorted(ks for _, ks in grp)
        lo = ks_vals[0]
        hi = ks_vals[-1]
        med = float(statistics.median(ks_vals))
        mean = sum(ks_vals) / len(ks_vals)
        group_stats.append((grp, lo, hi, med, mean))

    layers: list[KsEpochLayer] = []
    for idx, (grp, lo, hi, med, mean) in enumerate(group_stats):
        ks_vals = sorted(ks for _, ks in grp)
        n_g = len(ks_vals)
        q25 = ks_vals[min(n_g - 1, int(0.25 * n_g))]
        q75 = ks_vals[min(n_g - 1, int(0.75 * n_g))]
        iqr = max(0.05, q75 - q25)
        if idx == 0:
            win_lo = max(0.0, lo - 0.5 * iqr)
        else:
            prev_hi = group_stats[idx - 1][2]
            win_lo = 0.5 * (prev_hi + lo)
        if idx == len(group_stats) - 1:
            win_hi = min(max_ks - 1e-6, hi + 0.5 * iqr)
        else:
            next_lo = group_stats[idx + 1][1]
            win_hi = 0.5 * (hi + next_lo)
        blks = [b for b, _ in grp]
        sup_genomes = tuple(sorted({_block_genome_tag(b) for b in blks}))
        layers.append(
            KsEpochLayer(
                layer_index=idx,
                n_blocks=len(blks),
                n_anchors=sum(b.n_anchors for b in blks),
                ks_min=round(lo, 6),
                ks_max=round(hi, 6),
                ks_median=round(med, 6),
                ks_mean=round(mean, 6),
                window_low=round(win_lo, 6),
                window_high=round(win_hi, 6),
                supporting_genomes=sup_genomes,
                block_ids=tuple(sorted(str(b.block_id) for b in blks)),
            )
        )

    per_genome_layers: dict[str, list[dict[str, Any]]] = {}
    for gn, items in sorted(by_genome.items()):
        g_groups = _split_ks_groups(items, max_layers=max_layers)
        per_genome_layers[gn] = [
            {
                "layer_index": gi,
                "n_blocks": len(gg),
                "n_anchors": sum(b.n_anchors for b, _ in gg),
                "ks_min": round(min(k for _, k in gg), 4),
                "ks_median": round(float(statistics.median(k for _, k in gg)), 4),
                "ks_max": round(max(k for _, k in gg), 4),
            }
            for gi, gg in enumerate(g_groups)
        ]

    # Recommend the dominant ancient-WGD layer falling inside [min_ancient_ks, max_ancient_ks].
    eligible = [
        ly
        for ly in layers
        if min_ancient_ks <= ly.ks_median <= max_ancient_ks
        and len(ly.supporting_genomes) >= min_supporting_genomes
    ]
    rec_layer: KsEpochLayer | None = None
    if eligible:
        eligible.sort(
            key=lambda ly: (
                -len(ly.supporting_genomes),
                -ly.n_anchors,
                -ly.n_blocks,
                ly.ks_median,
                ly.layer_index,
            )
        )
        rec_layer = eligible[0]

    return {
        "status": "discovered" if len(layers) >= 2 else "single_epoch",
        "layers": [ly.to_dict() for ly in layers],
        "per_genome_layers": per_genome_layers,
        "recommended_layer_index": rec_layer.layer_index if rec_layer is not None else None,
        "recommended_window": (
            [rec_layer.window_low, rec_layer.window_high] if rec_layer is not None else None
        ),
        "n_blocks_scanned": n_scanned,
        "n_blocks_labelled": len(labelled),
        "n_blocks_ks_unknown": n_unknown,
        "n_blocks_ks_saturated": n_saturated,
    }


@dataclass(frozen=True)
class PreWGDFoldConfig:
    """Parameters for opt-in Ks-gated pre-WGD protochromosome folding."""

    ks_min: float | None = None
    ks_max: float | None = None
    ks_min_anchors: int = 3
    require_ks_in_window: bool = False
    min_paralog_anchors: int = 10
    min_paralog_blocks: int = 1
    min_supporting_genomes: int = 1
    ambiguity_ratio: float = 0.70
    allow_multi_way_fission_groups: bool = True
    max_group_size: int = 4
    # Deepened ancient-polyploid opt-in controls (all default to conservative legacy behavior)
    auto_ks_window: bool = False
    auto_ks_min_median: float = 0.25
    auto_ks_max_median: float = 1.60
    auto_ks_max_value: float = 3.0
    scoring_mode: str = "raw_anchors"  # "raw_anchors" | "genome_balanced"
    exclude_genomes: tuple[str, ...] = ()
    downweight_genomes: tuple[str, ...] = ()
    downweight_factor: float = 0.25
    enforce_disjoint_star_spans: bool = False
    max_span_overlap: float = 0.30
    allow_bipartite_staggered_groups: bool = False
    max_group_ks_ratio: float | None = None

    def __post_init__(self) -> None:
        if self.ks_min is not None and self.ks_min < 0.0:
            raise ValueError("ks_min must be >= 0")
        if self.ks_max is not None and self.ks_max < 0.0:
            raise ValueError("ks_max must be >= 0")
        if (
            self.ks_min is not None
            and self.ks_max is not None
            and self.ks_min > self.ks_max
        ):
            raise ValueError("ks_min must be <= ks_max")
        if self.ks_min_anchors < 1:
            raise ValueError("ks_min_anchors must be >= 1")
        if self.min_paralog_anchors < 1 or self.min_paralog_blocks < 1:
            raise ValueError("min_paralog_anchors and min_paralog_blocks must be >= 1")
        if self.min_supporting_genomes < 1:
            raise ValueError("min_supporting_genomes must be >= 1")
        if not 0.0 < self.ambiguity_ratio <= 1.0:
            raise ValueError("ambiguity_ratio must be in (0, 1]")
        if self.max_group_size < 2:
            raise ValueError("max_group_size must be >= 2")
        if self.auto_ks_min_median < 0.0 or self.auto_ks_max_median < self.auto_ks_min_median:
            raise ValueError("invalid auto_ks_min_median / auto_ks_max_median")
        if self.auto_ks_max_value <= 0.0:
            raise ValueError("auto_ks_max_value must be > 0")
        if self.scoring_mode not in {"raw_anchors", "genome_balanced"}:
            raise ValueError("scoring_mode must be 'raw_anchors' or 'genome_balanced'")
        if not 0.0 < self.downweight_factor <= 1.0:
            raise ValueError("downweight_factor must be in (0, 1]")
        if not 0.0 <= self.max_span_overlap <= 1.0:
            raise ValueError("max_span_overlap must be in [0, 1]")
        if self.max_group_ks_ratio is not None and self.max_group_ks_ratio < 1.0:
            raise ValueError("max_group_ks_ratio must be >= 1.0")

    @classmethod
    def ancient_polyploid(
        cls,
        *,
        ks_min: float | None = None,
        ks_max: float | None = None,
        exclude_genomes: Iterable[str] = (),
        downweight_genomes: Iterable[str] = (),
        min_paralog_anchors: int = 15,
        min_supporting_genomes: int = 2,
        max_group_size: int = 6,
        ambiguity_ratio: float = 0.70,
        max_span_overlap: float = 0.30,
        max_group_ks_ratio: float | None = 2.0,
    ) -> "PreWGDFoldConfig":
        """Recommended opt-in preset for ancient/stacked polyploid panels (e.g. Legume, Grass, Sunflower)."""
        return cls(
            ks_min=ks_min,
            ks_max=ks_max,
            auto_ks_window=(ks_min is None and ks_max is None),
            min_paralog_anchors=min_paralog_anchors,
            min_supporting_genomes=min_supporting_genomes,
            ambiguity_ratio=ambiguity_ratio,
            allow_multi_way_fission_groups=True,
            max_group_size=max_group_size,
            scoring_mode="genome_balanced",
            exclude_genomes=tuple(sorted({str(g) for g in exclude_genomes})),
            downweight_genomes=tuple(sorted({str(g) for g in downweight_genomes})),
            enforce_disjoint_star_spans=True,
            max_span_overlap=max_span_overlap,
            allow_bipartite_staggered_groups=True,
            max_group_ks_ratio=max_group_ks_ratio,
        )


@dataclass(frozen=True)
class PaleologLink:
    """Aggregated post-WGD paleolog support between two distinct CARs."""

    car_a: str
    car_b: str
    n_anchors: int
    n_blocks: int
    n_supporting_genomes: int
    supporting_genomes: tuple[str, ...]
    median_ks: float | None
    ks_status: str  # "in_window" | "outside_window" | "evaluated" | "unknown"
    includes_intrachromosomal: bool
    anchors_by_genome: dict[str, int] = field(default_factory=dict)
    block_ids: tuple[str, ...] = ()
    link_score: float = 0.0

    def to_dict(self) -> dict[str, Any]:
        return {
            "car_a": self.car_a,
            "car_b": self.car_b,
            "n_anchors": self.n_anchors,
            "link_score": round(self.link_score, 6),
            "n_blocks": self.n_blocks,
            "n_supporting_genomes": self.n_supporting_genomes,
            "supporting_genomes": list(self.supporting_genomes),
            "median_ks": self.median_ks if self.median_ks is not None else "unknown",
            "ks_status": self.ks_status,
            "includes_intrachromosomal": self.includes_intrachromosomal,
            "anchors_by_genome": dict(sorted(self.anchors_by_genome.items())),
            "block_ids": list(self.block_ids),
        }


@dataclass(frozen=True)
class ProtochromosomeGroup:
    """One candidate pre-WGD protochromosome grouping (never forced to close)."""

    group_id: str
    member_cars: tuple[str, ...]
    status: str  # "paired_1to1" | "multi_way_paleolog" | "bipartite_paleolog" | "ambiguous_tie" | "singleton_unpaired"
    hub_car: str | None = None
    ambiguity_reasons: tuple[str, ...] = ()
    supporting_links: tuple[tuple[str, str], ...] = ()
    total_anchors: int = 0
    median_ks: float | None = None
    ks_status: str = "unknown"
    sister_partitions: tuple[tuple[str, ...], tuple[str, ...]] | None = None
    max_span_overlap: float | None = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "group_id": self.group_id,
            "member_cars": list(self.member_cars),
            "status": self.status,
            "hub_car": self.hub_car,
            "ambiguity_reasons": list(self.ambiguity_reasons),
            "supporting_links": [list(p) for p in self.supporting_links],
            "total_anchors": self.total_anchors,
            "median_ks": self.median_ks if self.median_ks is not None else "unknown",
            "ks_status": self.ks_status,
            "sister_partitions": (
                [list(self.sister_partitions[0]), list(self.sister_partitions[1])]
                if self.sister_partitions is not None
                else None
            ),
            "max_span_overlap": (
                round(self.max_span_overlap, 6)
                if self.max_span_overlap is not None
                else "unknown"
            ),
        }


@dataclass
class PreWGDFoldResult:
    """Complete auditable output of opt-in pre-WGD protochromosome folding."""

    node_id: str
    input_cars: tuple[str, ...]
    links: list[PaleologLink]
    rejected_links: list[dict]
    groups: list[ProtochromosomeGroup]
    unresolved_ties: list[dict]
    summary: dict

    def to_dict(self) -> dict[str, Any]:
        return {
            "node_id": self.node_id,
            "input_cars": list(self.input_cars),
            "links": [lnk.to_dict() for lnk in self.links],
            "rejected_links": list(self.rejected_links),
            "groups": [grp.to_dict() for grp in self.groups],
            "unresolved_ties": list(self.unresolved_ties),
            "summary": dict(self.summary),
        }


def _stable_group_id(member_cars: Iterable[str]) -> str:
    payload = json.dumps(sorted(str(c) for c in member_cars), separators=(",", ":"))
    digest = hashlib.sha256(payload.encode("utf-8")).hexdigest()[:10]
    return f"PG_{digest}"


def _canonical_sister_pair(
    side_a: Iterable[str],
    side_b: Iterable[str],
) -> tuple[tuple[str, ...], tuple[str, ...]]:
    sa = tuple(sorted(str(c) for c in side_a))
    sb = tuple(sorted(str(c) for c in side_b))
    return (sa, sb) if sa <= sb else (sb, sa)


def _extract_car_blocks(cars: Any) -> tuple[str, dict[str, list[str]]]:
    """Normalize KaryotypeNode, NodeState, or {car_id: [block_ids]} to a dict."""
    if isinstance(cars, Mapping):
        return "unknown", {str(k): [str(b) for b in v] for k, v in sorted(cars.items())}
    # KaryotypeNode (has .node_id and .chromosomes with .chr_id / .msu_order)
    if hasattr(cars, "chromosomes") and hasattr(cars, "node_id"):
        mapping: dict[str, list[str]] = {}
        for ch in cars.chromosomes:
            mapping[str(ch.chr_id)] = [str(b) for b in ch.msu_order]
        return str(cars.node_id), mapping
    # NodeState (has .node and .chromosomes as list[list[str]])
    if hasattr(cars, "chromosomes") and hasattr(cars, "node"):
        node_id = str(cars.node)
        mapping = {}
        for idx, ch in enumerate(cars.chromosomes, start=1):
            mapping[f"{node_id}_C{idx:02d}"] = [str(b) for b in ch]
        return node_id, mapping
    raise TypeError(
        "cars must be a KaryotypeNode, NodeState, or Mapping[str, Iterable[str]]"
    )


def gene_to_block_from_atoms(
    atoms_rows: Iterable[Mapping[str, str]],
    msus: Iterable[Mapping[str, Any]],
) -> dict[GeneKey, set[str]]:
    """Build a ``(genome, gene_id) -> {block_id}`` map from ``atoms.tsv`` + ``result.msus``."""
    atom_to_block: dict[str, str] = {}
    for rec in msus:
        bid = str(rec["msu_id"])
        for aid in rec["atom_ids"]:
            atom_to_block[str(aid)] = bid
    mapping: dict[GeneKey, set[str]] = defaultdict(set)
    for row in atoms_rows:
        bid = atom_to_block.get(str(row["atom_id"]))
        if bid is None:
            continue
        raw_genes = row["genes"]
        genes = json.loads(raw_genes) if isinstance(raw_genes, str) else raw_genes
        for g_pair in genes:
            mapping[(str(g_pair[0]), str(g_pair[1]))].add(bid)
    return dict(mapping)


def _evaluate_ks_status(
    ks_vals: list[float],
    ks_min: float | None,
    ks_max: float | None,
    ks_min_anchors: int,
) -> tuple[float | None, str]:
    if len(ks_vals) < ks_min_anchors:
        return None, "unknown"
    med = round(float(statistics.median(ks_vals)), 6)
    if ks_min is None and ks_max is None:
        return med, "evaluated"
    lo_ok = ks_min is None or med >= ks_min
    hi_ok = ks_max is None or med <= ks_max
    return med, ("in_window" if (lo_ok and hi_ok) else "outside_window")


def fold_pre_wgd_protochromosomes(
    cars: Any,
    gene_to_block: Mapping[GeneKey, str | Iterable[str]],
    paralog_blocks: Iterable[RawBlock],
    *,
    ks_index: Mapping[tuple[GeneKey, GeneKey], float] | None = None,
    config: PreWGDFoldConfig | None = None,
    node_id: str | None = None,
    panel: Panel | None = None,
) -> PreWGDFoldResult:
    """Identify paleolog sister CARs and fold candidate pre-WGD protochromosomes.

    Strictly opt-in and non-closing (Hard Rule #7): only unambiguous reciprocal
    1:1 paleolog pairs, unambiguous multi-way fission stars (e.g. grass
    ``A2 <-> {A4, A6}`` and ``A3 <-> {A7, A10}``), and (when enabled via
    ``config.allow_bipartite_staggered_groups``) strictly 2-colorable disjoint-
    span staggered-break homeolog components are grouped; any competing partner
    within ``config.ambiguity_ratio``, overlapping paralog span, or cross-epoch
    Ks conflict stays open and is reported in ``unresolved_ties``.
    """
    cfg = config or PreWGDFoldConfig()
    inferred_node, car_blocks = _extract_car_blocks(cars)
    resolved_node = str(node_id) if node_id is not None else inferred_node
    all_cars = tuple(sorted(car_blocks))
    excluded_genomes = {str(g) for g in cfg.exclude_genomes}
    downweight_genomes = {str(g) for g in cfg.downweight_genomes}
    block_list = list(paralog_blocks)

    block_to_cars: dict[str, set[str]] = defaultdict(set)
    for cid, blocks in car_blocks.items():
        for bid in blocks:
            block_to_cars[bid].add(cid)

    # Normalize gene -> unambiguous (car, {block_ids}) mapping (genes spanning >1 CAR are skipped).
    gene_to_car: dict[GeneKey, str] = {}
    gene_to_blocks_norm: dict[GeneKey, tuple[str, ...]] = {}
    for gkey, raw_blocks in gene_to_block.items():
        norm_key = (str(gkey[0]), str(gkey[1]))
        if isinstance(raw_blocks, str):
            bids = (raw_blocks,)
        else:
            bids = tuple(sorted({str(b) for b in raw_blocks}))
        mapped_cars = {c for b in bids for c in block_to_cars.get(b, ())}
        if len(mapped_cars) == 1:
            cid = next(iter(mapped_cars))
            gene_to_car[norm_key] = cid
            gene_to_blocks_norm[norm_key] = tuple(b for b in bids if cid in block_to_cars.get(b, ()))

    norm_ks: dict[tuple[GeneKey, GeneKey], float] = {}
    if ks_index:
        for (k1, k2), val in ks_index.items():
            if math.isfinite(val) and val >= 0.0:
                norm_ks[_pair_key((str(k1[0]), str(k1[1])), (str(k2[0]), str(k2[1])))] = float(val)

    # Optional automatic Ks epoch layer discovery when no explicit window is provided.
    effective_ks_min = cfg.ks_min
    effective_ks_max = cfg.ks_max
    ks_epoch_audit: dict[str, Any] | None = None
    if cfg.auto_ks_window and effective_ks_min is None and effective_ks_max is None:
        # Prefer fitting epoch peaks on non-downweighted diploid genomes when available
        # so recent polyploids (e.g. Glycine max, Zea mays) do not skew ancient WGD windows.
        fit_exclude = excluded_genomes | downweight_genomes
        has_non_downweighted = any(
            not _block_touches_genomes(b, fit_exclude) for b in block_list
        )
        ks_epoch_audit = discover_paralog_ks_epochs(
            block_list,
            norm_ks,
            ks_min_anchors=cfg.ks_min_anchors,
            max_ks=cfg.auto_ks_max_value,
            min_ancient_ks=cfg.auto_ks_min_median,
            max_ancient_ks=cfg.auto_ks_max_median,
            min_supporting_genomes=min(cfg.min_supporting_genomes, 1),
            exclude_genomes=(fit_exclude if has_non_downweighted else excluded_genomes),
        )
        rec_win = ks_epoch_audit.get("recommended_window")
        if rec_win is not None:
            effective_ks_min, effective_ks_max = float(rec_win[0]), float(rec_win[1])

    # Aggregate cross-CAR paleolog support per unordered CAR pair and track
    # per-(car, partner) block/gene/coordinate footprints for span-overlap checks.
    pair_anchors: Counter[tuple[str, str]] = Counter()
    pair_blocks: dict[tuple[str, str], set[str]] = defaultdict(set)
    pair_genomes: dict[tuple[str, str], Counter[str]] = defaultdict(Counter)
    pair_ks: dict[tuple[str, str], list[float]] = defaultdict(list)
    pair_intrachrom: set[tuple[str, str]] = set()
    footprint_genes: dict[tuple[str, str], set[GeneKey]] = defaultdict(set)
    footprint_blocks: dict[tuple[str, str], set[str]] = defaultdict(set)
    footprint_locus_orders: dict[tuple[str, str], dict[tuple[str, str], list[int]]] = defaultdict(
        lambda: defaultdict(list)
    )

    n_blocks_scanned = 0
    n_blocks_excluded_genome = 0
    n_blocks_ks_outside = 0
    n_blocks_ks_unknown = 0

    for blk in block_list:
        if excluded_genomes and _block_touches_genomes(blk, excluded_genomes):
            n_blocks_excluded_genome += 1
            continue
        n_blocks_scanned += 1
        # Block-level Ks gating when a Ks window is configured or auto-discovered.
        blk_ks_vals = [
            v
            for a in blk.anchors
            if a.gene1 != a.gene2
            and (v := norm_ks.get(_pair_key(a.gene1, a.gene2))) is not None
        ]
        _blk_med, blk_ks_status = _evaluate_ks_status(
            blk_ks_vals, effective_ks_min, effective_ks_max, cfg.ks_min_anchors
        )
        if blk_ks_status == "outside_window":
            n_blocks_ks_outside += 1
            continue
        if blk_ks_status == "unknown":
            n_blocks_ks_unknown += 1
            if cfg.require_ks_in_window and (
                effective_ks_min is not None or effective_ks_max is not None
            ):
                continue

        is_intrachrom = (
            str(blk.genome1) == str(blk.genome2)
            and str(blk.chromosome1) == str(blk.chromosome2)
        )
        genome_tag = _block_genome_tag(blk)
        seen_pairs_in_blk: set[tuple[str, str]] = set()
        for a in blk.anchors:
            g1 = (str(a.gene1[0]), str(a.gene1[1]))
            g2 = (str(a.gene2[0]), str(a.gene2[1]))
            c1 = gene_to_car.get(g1)
            c2 = gene_to_car.get(g2)
            if c1 is None or c2 is None or c1 == c2:
                continue
            pair = (c1, c2) if c1 < c2 else (c2, c1)
            pair_anchors[pair] += 1
            pair_genomes[pair][genome_tag] += 1
            seen_pairs_in_blk.add(pair)
            if is_intrachrom:
                pair_intrachrom.add(pair)
            if (v := norm_ks.get(_pair_key(g1, g2))) is not None:
                pair_ks[pair].append(v)

            # Record directed footprints on both CARs for span-overlap evaluation.
            footprint_genes[(c1, c2)].add(g1)
            footprint_genes[(c2, c1)].add(g2)
            footprint_blocks[(c1, c2)].update(gene_to_blocks_norm.get(g1, ()))
            footprint_blocks[(c2, c1)].update(gene_to_blocks_norm.get(g2, ()))
            if panel is not None:
                p1 = panel.genes.get(g1)
                if p1 is not None:
                    footprint_locus_orders[(c1, c2)][(p1.genome, p1.chromosome)].append(p1.order)
                p2 = panel.genes.get(g2)
                if p2 is not None:
                    footprint_locus_orders[(c2, c1)][(p2.genome, p2.chromosome)].append(p2.order)

        for pair in seen_pairs_in_blk:
            pair_blocks[pair].add(str(blk.block_id))

    # Pre-filter pairs before computing genome-balanced normalization scales so
    # tiny noise links do not distort per-genome median anchor scales.
    prelim_accepted: list[tuple[tuple[str, str], int, tuple[str, ...], dict[str, int], float | None, str]] = []
    rejected_links: list[dict[str, Any]] = []
    for pair in sorted(pair_anchors):
        c_a, c_b = pair
        n_anc = pair_anchors[pair]
        b_ids = tuple(sorted(pair_blocks[pair]))
        n_blk = len(b_ids)
        g_counts = dict(sorted(pair_genomes[pair].items()))
        sup_genomes = tuple(sorted(g_counts))
        n_gen = len(sup_genomes)
        med_ks, ks_status = _evaluate_ks_status(
            pair_ks[pair], effective_ks_min, effective_ks_max, cfg.ks_min_anchors
        )

        reasons: list[str] = []
        if n_anc < cfg.min_paralog_anchors:
            reasons.append("below_min_paralog_anchors")
        if n_blk < cfg.min_paralog_blocks:
            reasons.append("below_min_paralog_blocks")
        if n_gen < cfg.min_supporting_genomes:
            reasons.append("below_min_supporting_genomes")
        if ks_status == "outside_window":
            reasons.append("ks_outside_window")
        elif ks_status == "unknown" and cfg.require_ks_in_window and (
            effective_ks_min is not None or effective_ks_max is not None
        ):
            reasons.append("ks_unknown_required")

        if reasons:
            rejected_links.append(
                {
                    "car_a": c_a,
                    "car_b": c_b,
                    "n_anchors": n_anc,
                    "n_blocks": n_blk,
                    "n_supporting_genomes": n_gen,
                    "median_ks": med_ks if med_ks is not None else "unknown",
                    "ks_status": ks_status,
                    "reasons": reasons,
                }
            )
            continue
        prelim_accepted.append((pair, n_anc, b_ids, g_counts, med_ks, ks_status))

    # Per-genome scale for genome_balanced scoring (strictly permutation-invariant).
    genome_anchor_lists: dict[str, list[int]] = defaultdict(list)
    for _pair, _n_anc, _b_ids, g_counts, _med_ks, _ks_st in prelim_accepted:
        for gn, cnt in g_counts.items():
            genome_anchor_lists[gn].append(cnt)
    genome_scales: dict[str, float] = {
        gn: max(1.0, float(statistics.median(vals)))
        for gn, vals in genome_anchor_lists.items()
    }

    def _genome_weight(genome_tag: str) -> float:
        parts = genome_tag.split("|")
        if any(p in downweight_genomes for p in parts):
            return cfg.downweight_factor
        return 1.0

    links: list[PaleologLink] = []
    for pair, n_anc, b_ids, g_counts, med_ks, ks_status in prelim_accepted:
        c_a, c_b = pair
        sup_genomes = tuple(sorted(g_counts))
        if cfg.scoring_mode == "genome_balanced":
            score = sum(
                100.0 * (cnt / genome_scales[gn]) * _genome_weight(gn)
                for gn, cnt in g_counts.items()
            )
        else:
            score = sum(cnt * _genome_weight(gn) for gn, cnt in g_counts.items())
        links.append(
            PaleologLink(
                car_a=c_a,
                car_b=c_b,
                n_anchors=n_anc,
                n_blocks=len(b_ids),
                n_supporting_genomes=len(sup_genomes),
                supporting_genomes=sup_genomes,
                median_ks=med_ks,
                ks_status=ks_status,
                includes_intrachromosomal=pair in pair_intrachrom,
                anchors_by_genome=g_counts,
                block_ids=b_ids,
                link_score=round(float(score), 6),
            )
        )

    links.sort(
        key=lambda lnk: (
            -round(lnk.link_score, 6),
            -lnk.n_anchors,
            -lnk.n_supporting_genomes,
            -lnk.n_blocks,
            lnk.car_a,
            lnk.car_b,
        )
    )

    # Build incident link rankings per CAR.
    incident: dict[str, list[tuple[str, PaleologLink]]] = defaultdict(list)
    link_by_pair: dict[tuple[str, str], PaleologLink] = {}
    for lnk in links:
        incident[lnk.car_a].append((lnk.car_b, lnk))
        incident[lnk.car_b].append((lnk.car_a, lnk))
        link_by_pair[(lnk.car_a, lnk.car_b)] = lnk

    def _partner_sort_key(item: tuple[str, PaleologLink]) -> tuple:
        partner, lnk = item
        return (
            -round(lnk.link_score, 6),
            -lnk.n_anchors,
            -lnk.n_supporting_genomes,
            -lnk.n_blocks,
            partner,
        )

    for cid in incident:
        incident[cid].sort(key=_partner_sort_key)

    def _has_clear_top_partner(cid: str) -> tuple[bool, str | None, str | None]:
        inc = incident.get(cid, [])
        if not inc:
            return False, None, None
        top_p, top_lnk = inc[0]
        if len(inc) == 1:
            return True, top_p, None
        sec_p, sec_lnk = inc[1]
        if sec_lnk.link_score >= cfg.ambiguity_ratio * top_lnk.link_score - 1e-12:
            return False, top_p, sec_p
        return True, top_p, None

    def _pair_span_overlap(cid: str, p1: str, p2: str) -> float | None:
        """Compute maximum overlap fraction in [0, 1] between partner footprints on ``cid``."""
        g1 = footprint_genes.get((cid, p1), set())
        g2 = footprint_genes.get((cid, p2), set())
        if not g1 or not g2:
            return None
        overlaps: list[float] = [len(g1 & g2) / min(len(g1), len(g2))]
        # Multi-block CAR block-level overlap catches complementary fractionation within one block.
        if len(car_blocks.get(cid, ())) >= 2:
            b1 = footprint_blocks.get((cid, p1), set())
            b2 = footprint_blocks.get((cid, p2), set())
            if b1 and b2:
                overlaps.append(len(b1 & b2) / min(len(b1), len(b2)))
        # Per-locus gene-order interval overlap catches fractionation even inside a single-block CAR.
        loc1 = footprint_locus_orders.get((cid, p1), {})
        loc2 = footprint_locus_orders.get((cid, p2), {})
        shared_loci = sorted(set(loc1) & set(loc2))
        if shared_loci:
            num = 0.0
            den = 0.0
            for loc in shared_loci:
                o1, o2 = loc1[loc], loc2[loc]
                lo1, hi1 = min(o1), max(o1)
                lo2, hi2 = min(o2), max(o2)
                inter = max(0, min(hi1, hi2) - max(lo1, lo2) + 1)
                min_span = max(1, min(hi1 - lo1 + 1, hi2 - lo2 + 1))
                w = float(min(len(o1), len(o2)))
                num += w * (inter / min_span)
                den += w
            if den > 0.0:
                overlaps.append(num / den)
        return min(1.0, max(overlaps))

    def _links_ks_coherent(member_links: list[PaleologLink]) -> bool:
        if cfg.max_group_ks_ratio is None:
            return True
        vals = [lnk.median_ks for lnk in member_links if lnk.median_ks is not None]
        if len(vals) < 2:
            return True
        return (max(vals) / max(min(vals), 0.05)) <= cfg.max_group_ks_ratio + 1e-12

    assigned: set[str] = set()
    groups: list[ProtochromosomeGroup] = []
    unresolved_ties: list[dict[str, Any]] = []
    extra_ambiguity_notes: dict[str, set[str]] = defaultdict(set)

    def _group_ks(member_links: list[PaleologLink]) -> tuple[float | None, str]:
        vals = [lnk.median_ks for lnk in member_links if lnk.median_ks is not None]
        if not vals:
            return None, "unknown"
        med = round(float(statistics.median(vals)), 6)
        statuses = {lnk.ks_status for lnk in member_links}
        if "in_window" in statuses:
            return med, "in_window"
        return med, "evaluated"

    # Pass 1: Clean reciprocal 1:1 paleolog pairs (no competing partner >= ambiguity_ratio).
    for lnk in links:
        a, b = lnk.car_a, lnk.car_b
        if a in assigned or b in assigned:
            continue
        ok_a, top_a, _ = _has_clear_top_partner(a)
        ok_b, top_b, _ = _has_clear_top_partner(b)
        if ok_a and ok_b and top_a == b and top_b == a:
            members = tuple(sorted((a, b)))
            med_ks, ks_st = _group_ks([lnk])
            groups.append(
                ProtochromosomeGroup(
                    group_id=_stable_group_id(members),
                    member_cars=members,
                    status="paired_1to1",
                    hub_car=None,
                    ambiguity_reasons=(),
                    supporting_links=((a, b),),
                    total_anchors=lnk.n_anchors,
                    median_ks=med_ks,
                    ks_status=ks_st,
                    sister_partitions=_canonical_sister_pair((a,), (b,)),
                    max_span_overlap=0.0,
                )
            )
            assigned.update(members)

    # Pass 2: Multi-way fission stars (e.g. A2 <-> {A4, A6}, A3 <-> {A7, A10}).
    if cfg.allow_multi_way_fission_groups:
        hub_candidates: list[tuple[float, int, str, list[tuple[str, PaleologLink]]]] = []
        for cid in all_cars:
            if cid in assigned or cid not in incident:
                continue
            dedicated_leaves: list[tuple[str, PaleologLink]] = []
            for partner, lnk in incident[cid]:
                if partner in assigned:
                    continue
                ok_p, top_p, _ = _has_clear_top_partner(partner)
                if ok_p and top_p == cid:
                    dedicated_leaves.append((partner, lnk))
            if len(dedicated_leaves) >= 2:
                total_score = sum(lnk.link_score for _, lnk in dedicated_leaves)
                total_w = sum(lnk.n_anchors for _, lnk in dedicated_leaves)
                hub_candidates.append((-round(total_score, 6), -total_w, cid, dedicated_leaves))
        hub_candidates.sort(key=lambda item: (item[0], item[1], item[2]))

        for _neg_s, _neg_w, hub, leaves in hub_candidates:
            if hub in assigned:
                continue
            active_leaves = [(p, lnk) for p, lnk in leaves if p not in assigned]
            if len(active_leaves) < 2:
                continue
            if 1 + len(active_leaves) > cfg.max_group_size:
                continue
            leaf_set = {p for p, _ in active_leaves}
            min_leaf_score = min(lnk.link_score for _, lnk in active_leaves)
            # Check for competing external links incident to hub.
            external = [
                (p, lnk)
                for p, lnk in incident[hub]
                if p not in leaf_set and p not in assigned
            ]
            if any(
                lnk.link_score >= cfg.ambiguity_ratio * min_leaf_score - 1e-12
                for _, lnk in external
            ):
                continue

            star_links = [lnk for _, lnk in active_leaves]
            if not _links_ks_coherent(star_links):
                for m in (hub, *leaf_set):
                    extra_ambiguity_notes[m].add("ks_epoch_mismatch")
                continue

            leaf_list = sorted(leaf_set)
            overlaps = [
                ov
                for i in range(len(leaf_list))
                for j in range(i + 1, len(leaf_list))
                if (ov := _pair_span_overlap(hub, leaf_list[i], leaf_list[j])) is not None
            ]
            max_ov = max(overlaps) if overlaps else None
            if cfg.enforce_disjoint_star_spans and max_ov is not None and max_ov > cfg.max_span_overlap:
                for m in (hub, *leaf_set):
                    extra_ambiguity_notes[m].add("overlapping_paleolog_spans")
                continue

            members = tuple(sorted((hub, *leaf_set)))
            med_ks, ks_st = _group_ks(star_links)
            groups.append(
                ProtochromosomeGroup(
                    group_id=_stable_group_id(members),
                    member_cars=members,
                    status="multi_way_paleolog",
                    hub_car=hub,
                    ambiguity_reasons=(),
                    supporting_links=tuple(
                        sorted((lnk.car_a, lnk.car_b) for lnk in star_links)
                    ),
                    total_anchors=sum(lnk.n_anchors for lnk in star_links),
                    median_ks=med_ks,
                    ks_status=ks_st,
                    sister_partitions=_canonical_sister_pair((hub,), leaf_set),
                    max_span_overlap=max_ov,
                )
            )
            assigned.update(members)

    # Pass 2b (opt-in): Disjoint-span bipartite staggered-break homeolog components
    # (e.g. {C1a, C1b} <-> {C2a, C2b} where both post-WGD sisters fragmented at
    # shifted breakpoints, yielding a strictly 2-colorable, non-overlapping component).
    if cfg.allow_bipartite_staggered_groups:
        unassigned = [c for c in all_cars if c not in assigned and c in incident]
        visited_comp: set[str] = set()
        for start in unassigned:
            if start in visited_comp:
                continue
            comp: list[str] = []
            q: deque[str] = deque([start])
            visited_comp.add(start)
            while q:
                u = q.popleft()
                comp.append(u)
                for p, _lnk in incident[u]:
                    if p not in assigned and p not in visited_comp:
                        visited_comp.add(p)
                        q.append(p)
            if len(comp) < 2 or len(comp) > cfg.max_group_size:
                continue
            comp_set = set(comp)
            comp_links = [
                lnk
                for lnk in links
                if lnk.car_a in comp_set and lnk.car_b in comp_set
            ]
            if not comp_links:
                continue

            # Strict 2-colorability check (reject triangles / odd cycles per Hard Rule #7).
            color: dict[str, int] = {comp[0]: 0}
            is_bipartite = True
            bq: deque[str] = deque([comp[0]])
            while bq and is_bipartite:
                u = bq.popleft()
                for p, _lnk in incident[u]:
                    if p not in comp_set:
                        continue
                    if p not in color:
                        color[p] = 1 - color[u]
                        bq.append(p)
                    elif color[p] == color[u]:
                        is_bipartite = False
                        break
            if not is_bipartite:
                continue
            side_0 = {c for c, col in color.items() if col == 0}
            side_1 = {c for c, col in color.items() if col == 1}
            if not side_0 or not side_1:
                continue

            # Zero strong external links to any CAR outside the component (including already grouped).
            min_int_score = min(lnk.link_score for lnk in comp_links)
            has_strong_external = False
            for u in comp:
                for p, ext_lnk in incident[u]:
                    if p in comp_set:
                        continue
                    if ext_lnk.link_score >= cfg.ambiguity_ratio * min_int_score - 1e-12:
                        has_strong_external = True
                        break
                if has_strong_external:
                    break
            if has_strong_external:
                continue

            # Ks epoch coherence across internal links.
            if not _links_ks_coherent(comp_links):
                for u in comp:
                    extra_ambiguity_notes[u].add("ks_epoch_mismatch")
                continue

            # Every multi-degree node in the component must have disjoint partner spans.
            span_overlaps: list[float] = []
            span_conflict = False
            for u in comp:
                int_partners = sorted(p for p, _ in incident[u] if p in comp_set)
                if len(int_partners) < 2:
                    continue
                for i in range(len(int_partners)):
                    for j in range(i + 1, len(int_partners)):
                        ov = _pair_span_overlap(u, int_partners[i], int_partners[j])
                        if ov is None or ov > cfg.max_span_overlap:
                            span_conflict = True
                            break
                        span_overlaps.append(ov)
                    if span_conflict:
                        break
                if span_conflict:
                    break
            if span_conflict:
                for u in comp:
                    extra_ambiguity_notes[u].add("overlapping_paleolog_spans")
                continue

            members = tuple(sorted(comp_set))
            med_ks, ks_st = _group_ks(comp_links)
            groups.append(
                ProtochromosomeGroup(
                    group_id=_stable_group_id(members),
                    member_cars=members,
                    status="bipartite_paleolog",
                    hub_car=None,
                    ambiguity_reasons=(),
                    supporting_links=tuple(
                        sorted((lnk.car_a, lnk.car_b) for lnk in comp_links)
                    ),
                    total_anchors=sum(lnk.n_anchors for lnk in comp_links),
                    median_ks=med_ks,
                    ks_status=ks_st,
                    sister_partitions=_canonical_sister_pair(side_0, side_1),
                    max_span_overlap=max(span_overlaps) if span_overlaps else 0.0,
                )
            )
            assigned.update(members)

    # Pass 3: Order-independent residual classification — NEVER force closure (Hard Rule #7).
    # Snapshot `grouped_cars` before iterating so Pass 3 is 100% invariant to CAR label order.
    grouped_cars = set(assigned)
    for cid in all_cars:
        if cid in grouped_cars:
            continue
        inc = incident.get(cid, [])
        if not inc:
            groups.append(
                ProtochromosomeGroup(
                    group_id=_stable_group_id((cid,)),
                    member_cars=(cid,),
                    status="singleton_unpaired",
                    hub_car=None,
                    ambiguity_reasons=(),
                    supporting_links=(),
                    total_anchors=0,
                    median_ks=None,
                    ks_status="unknown",
                )
            )
            continue

        reasons: list[str] = []
        top_p, top_lnk = inc[0]
        competing = [
            {"partner": p, "n_anchors": lnk.n_anchors, "link_score": lnk.link_score, "median_ks": lnk.median_ks}
            for p, lnk in inc
            if lnk.link_score >= cfg.ambiguity_ratio * top_lnk.link_score - 1e-12
        ]
        if len(competing) >= 2:
            reasons.append("competing_paleolog_partners")
        if top_p in grouped_cars:
            reasons.append("top_partner_claimed_by_stronger_group")
        else:
            ok_tp, _tp_best, _ = _has_clear_top_partner(top_p)
            if not ok_tp:
                reasons.append("top_partner_unresolved_tie")
        for note in sorted(extra_ambiguity_notes.get(cid, ())):
            if note not in reasons:
                reasons.append(note)
        if not reasons:
            reasons.append("non_reciprocal_paleolog_topology")

        unresolved_ties.append(
            {
                "car_id": cid,
                "reasons": reasons,
                "candidates": [
                    {
                        "partner": p,
                        "n_anchors": lnk.n_anchors,
                        "link_score": lnk.link_score,
                        "n_blocks": lnk.n_blocks,
                        "n_supporting_genomes": lnk.n_supporting_genomes,
                        "median_ks": lnk.median_ks if lnk.median_ks is not None else "unknown",
                    }
                    for p, lnk in inc
                ],
            }
        )
        groups.append(
            ProtochromosomeGroup(
                group_id=_stable_group_id((cid,)),
                member_cars=(cid,),
                status="ambiguous_tie",
                hub_car=None,
                ambiguity_reasons=tuple(reasons),
                supporting_links=tuple(
                    sorted((lnk.car_a, lnk.car_b) for _, lnk in inc)
                ),
                total_anchors=top_lnk.n_anchors,
                median_ks=top_lnk.median_ks,
                ks_status=top_lnk.ks_status,
            )
        )

    groups.sort(key=lambda g: (-len(g.member_cars), -g.total_anchors, g.member_cars, g.group_id))
    status_counts = Counter(g.status for g in groups)

    summary: dict[str, Any] = {
        "node_id": resolved_node,
        "config": asdict(cfg),
        "effective_ks_window": (
            [effective_ks_min, effective_ks_max]
            if (effective_ks_min is not None or effective_ks_max is not None)
            else None
        ),
        "n_input_cars": len(all_cars),
        "n_candidate_groups": len(groups),
        "n_paralog_blocks_scanned": n_blocks_scanned,
        "n_blocks_excluded_genome": n_blocks_excluded_genome,
        "n_blocks_ks_outside_window": n_blocks_ks_outside,
        "n_blocks_ks_unknown": n_blocks_ks_unknown,
        "n_accepted_links": len(links),
        "n_rejected_links": len(rejected_links),
        "n_intrachromosomal_links": sum(1 for lnk in links if lnk.includes_intrachromosomal),
        "n_unresolved_ties": len(unresolved_ties),
        "groups_by_status": dict(sorted(status_counts.items())),
    }
    if ks_epoch_audit is not None:
        summary["ks_epoch_discovery"] = ks_epoch_audit

    return PreWGDFoldResult(
        node_id=resolved_node,
        input_cars=all_cars,
        links=links,
        rejected_links=rejected_links,
        groups=groups,
        unresolved_ties=unresolved_ties,
        summary=summary,
    )


__all__ = [
    "KsEpochLayer",
    "PaleologLink",
    "PreWGDFoldConfig",
    "PreWGDFoldResult",
    "ProtochromosomeGroup",
    "discover_paralog_ks_epochs",
    "fold_pre_wgd_protochromosomes",
    "gene_to_block_from_atoms",
]
