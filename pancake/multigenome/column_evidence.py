#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Weighted anchor evidence and NG86-backed paralog epochs (ARCHITECTURE §2.4)."""

from __future__ import annotations

import csv
import logging
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterable, Mapping

from pancake.multigenome.memprobe import probe
from pancake.multigenome.model import GeneKey, Panel, RawBlock

logger = logging.getLogger(__name__)


def _pair_key(first: GeneKey, second: GeneKey) -> tuple[GeneKey, GeneKey]:
    return (first, second) if first <= second else (second, first)


def detect_bimodal_ks_cutoff(
    items: list[tuple[float, int]],
    *,
    bin_width: float = 0.05,
    max_ks: float = 3.0,
    min_peak_sep: float = 0.20,
    min_peak_ratio: float = 1.30,
    min_ancient_ks: float = 0.35,
    min_primary_mass_frac: float = 0.15,
    min_secondary_mass_frac: float = 0.05,
    max_valley_ratio: float = 0.60,
) -> dict:
    """Detect a bimodal primary-ortholog vs ancient-WGD valley in anchor-weighted block Ks (ARCHITECTURE §2.4).

    Builds a deterministic smoothed histogram over ``[0, max_ks]`` and locates
    the lowest-Ks substantial primary peak ``peak1``.  A secondary older peak
    ``peak2`` is declared only when ``peak2 >= max(min_ancient_ks, peak1 + min_peak_sep,
    min_peak_ratio * peak1)`` (protecting young allopolyploid co-orthologs such as
    ``0.01`` vs ``0.09``) and the smoothed density drops to at most
    ``max_valley_ratio * min(density(peak1), density(peak2))`` between them.
    Unimodal pairs (e.g. deep pre-WGD outgroups or non-WGD lineages) return
    ``cutoff=None``.
    """
    valid_all = [(float(ks), max(1, int(w))) for ks, w in items if math.isfinite(ks) and ks >= 0.0]
    if not valid_all:
        return {
            "status": "unknown",
            "peak1": None,
            "peak2": None,
            "cutoff": None,
            "valley_ratio": None,
            "n_saturated_excluded": 0,
            "saturated_mass_excluded": 0,
        }

    # Exclude saturated tail Ks >= max_ks so right-boundary pile-up cannot
    # fabricate a spurious second peak in the terminal bin.
    valid = [(ks, w) for ks, w in valid_all if ks < max_ks]
    n_sat_excl = len(valid_all) - len(valid)
    sat_mass_excl = sum(w for ks, w in valid_all if ks >= max_ks)
    if not valid:
        return {
            "status": "unimodal",
            "peak1": None,
            "peak2": None,
            "cutoff": None,
            "valley_ratio": None,
            "n_saturated_excluded": n_sat_excl,
            "saturated_mass_excluded": sat_mass_excl,
        }

    n_bins = max(4, int(round(max_ks / bin_width)))
    hist = [0.0] * n_bins
    total_mass = 0.0
    for ks, w in valid:
        idx = min(n_bins - 1, max(0, int(ks / bin_width)))
        hist[idx] += w
        total_mass += w

    # Deterministic light 3-bin [0.15, 0.70, 0.15] smoothing preserves narrow
    # valleys between a tall ortholog peak and a smaller ancient-WGD peak.
    smooth = [0.0] * n_bins
    for i in range(n_bins):
        if i == 0:
            smooth[i] = (0.70 * hist[0] + 0.15 * hist[1]) / 0.85
        elif i == n_bins - 1:
            smooth[i] = (0.15 * hist[i - 1] + 0.70 * hist[i]) / 0.85
        else:
            smooth[i] = 0.15 * hist[i - 1] + 0.70 * hist[i] + 0.15 * hist[i + 1]

    # Collect local maxima (collapse flat plateaus to their midpoint bin)
    peaks: list[int] = []
    i = 0
    while i < n_bins:
        if smooth[i] <= 0.0:
            i += 1
            continue
        j = i
        while j + 1 < n_bins and abs(smooth[j + 1] - smooth[i]) <= 1e-12:
            j += 1
        left_ok = i == 0 or smooth[i] > smooth[i - 1]
        right_ok = j == n_bins - 1 or smooth[j] > smooth[j + 1]
        if left_ok and right_ok:
            peaks.append((i + j) // 2)
        i = j + 1

    if not peaks:
        return {"status": "unknown", "peak1": None, "peak2": None, "cutoff": None, "valley_ratio": None}

    def _basin_mass(p_idx: int) -> float:
        lo = max(0, p_idx - 2)
        hi = min(n_bins, p_idx + 3)
        return sum(hist[lo:hi])

    max_smooth = max(smooth[p] for p in peaks)
    p1 = next(
        (
            p
            for p in peaks
            if _basin_mass(p) >= min_primary_mass_frac * total_mass
            and smooth[p] >= 0.35 * max_smooth
        ),
        max(peaks, key=lambda p: (smooth[p], -p)),
    )
    ks_p1 = (p1 + 0.5) * bin_width

    for p2 in peaks:
        if p2 <= p1 + 1:
            continue
        ks_p2 = (p2 + 0.5) * bin_width
        if ks_p2 + 1e-9 < max(min_ancient_ks, ks_p1 + min_peak_sep, min_peak_ratio * ks_p1):
            continue
        if _basin_mass(p2) < min_secondary_mass_frac * total_mass:
            continue
        between = range(p1 + 1, p2)
        min_v_smooth = min(smooth[k] for k in between)
        min_peak_smooth = min(smooth[p1], smooth[p2])
        if min_peak_smooth <= 0.0:
            continue
        v_ratio = min_v_smooth / min_peak_smooth
        if v_ratio <= max_valley_ratio:
            min_v_raw = min(hist[k] for k in between)
            min_bins = [k for k in between if hist[k] <= min_v_raw + 1e-12]
            if not min_bins:
                min_bins = [k for k in between if smooth[k] <= min_v_smooth + 1e-12]
            v_mid = 0.5 * (min_bins[0] + min_bins[-1])
            cutoff = (v_mid + 0.5) * bin_width
            return {
                "status": "bimodal",
                "peak1": round(ks_p1, 4),
                "peak2": round(ks_p2, 4),
                "cutoff": round(cutoff, 4),
                "valley_ratio": round(v_ratio, 4),
                "n_saturated_excluded": n_sat_excl,
                "saturated_mass_excluded": sat_mass_excl,
            }

    return {
        "status": "unimodal",
        "peak1": round(ks_p1, 4),
        "peak2": None,
        "cutoff": None,
        "valley_ratio": None,
        "n_saturated_excluded": n_sat_excl,
        "saturated_mass_excluded": sat_mass_excl,
    }


def load_ks_index(
    ks_paths_by_pair: Mapping[tuple[str, str], str | Path],
    *,
    panel: Panel | None = None,
    ks_col: str = "ks_NG86",
) -> dict[tuple[GeneKey, GeneKey], float]:
    """Load pre-computed ``pancake ks`` TSV tables into a ``ks_index`` dict (Hard Rule #8: literal text IDs)."""
    index: dict[tuple[GeneKey, GeneKey], float] = {}
    for (g1, g2), raw_path in sorted(ks_paths_by_pair.items()):
        path = Path(raw_path)
        if not path.is_file():
            continue
        g1_genes = panel._genome_gene_map.get(g1) if panel is not None else None
        g2_genes = panel._genome_gene_map.get(g2) if panel is not None else None
        with path.open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                id1 = row.get("id1")
                id2 = row.get("id2")
                val_raw = row.get(ks_col)
                if not id1 or not id2 or not val_raw:
                    continue
                try:
                    val = float(val_raw)
                except ValueError:
                    continue
                if not (math.isfinite(val) and val >= 0.0):
                    continue
                if g1_genes is not None and g2_genes is not None:
                    if id1 in g1_genes and id2 in g2_genes:
                        k1, k2 = (g1, id1), (g2, id2)
                    elif id1 in g2_genes and id2 in g1_genes:
                        k1, k2 = (g2, id1), (g1, id2)
                    else:
                        continue
                else:
                    k1, k2 = (g1, id1), (g2, id2)
                index[_pair_key(k1, k2)] = val
    return index


def _find_kde_valley_split(
    weighted_items: list[tuple[object, float, float]],
    *,
    max_ks: float = 3.0,
    min_delta_z: float = 0.35,
    max_valley_ratio: float = 0.65,
    min_side_mass_frac: float = 0.05,
) -> int | None:
    """Locate a robust 1D Gaussian-KDE valley split index in sorted ``weighted_items``.

    Operates on transformed ``z = log(min(ks, max_ks) + 0.05)`` so near-zero Ks
    fluctuations cannot consume splits while genuine multi-epoch WGD modes remain
    separable even when isolated bridge blocks fall inside the valley.
    """
    n = len(weighted_items)
    if n < 2:
        return None
    zs = [math.log(min(max(0.0, ks), max_ks) + 0.05) for _, ks, _ in weighted_items]
    ws = [max(1.0, float(w)) for _, _, w in weighted_items]
    tot_w = sum(ws)
    z_min, z_max = zs[0], zs[-1]
    if z_max - z_min < min_delta_z:
        return None

    # Weighted KDE valley search when sample size supports density estimation
    if n >= 6:
        mean_z = sum(z * w for z, w in zip(zs, ws)) / tot_w
        var_z = sum(w * (z - mean_z) ** 2 for z, w in zip(zs, ws)) / tot_w
        std_z = math.sqrt(max(var_z, 1e-6))
        bw = max(0.10, min(0.35, 0.9 * std_z * (n ** (-0.2))))
        n_grid = 128
        step = (z_max - z_min) / (n_grid - 1)
        grid = [z_min + i * step for i in range(n_grid)]
        inv_2h2 = 0.5 / (bw * bw)
        dens = [
            sum(w * math.exp(-((g - z) ** 2) * inv_2h2) for z, w in zip(zs, ws))
            for g in grid
        ]
        # Collect interior/boundary local maxima
        peaks: list[int] = []
        i = 0
        while i < n_grid:
            j = i
            while j + 1 < n_grid and abs(dens[j + 1] - dens[i]) <= 1e-12:
                j += 1
            left_ok = i == 0 or dens[i] > dens[i - 1]
            right_ok = j == n_grid - 1 or dens[j] > dens[j + 1]
            if left_ok and right_ok:
                peaks.append((i + j) // 2)
            i = j + 1
        best_valley: tuple[float, float, int] | None = None
        for pi in range(len(peaks)):
            p1 = peaks[pi]
            for pj in range(pi + 1, len(peaks)):
                p2 = peaks[pj]
                if grid[p2] - grid[p1] < min_delta_z:
                    continue
                v_idx = min(range(p1 + 1, p2), key=lambda k: dens[k], default=-1)
                if v_idx < 0:
                    continue
                min_pk = min(dens[p1], dens[p2])
                if min_pk <= 0.0:
                    continue
                v_ratio = dens[v_idx] / min_pk
                if v_ratio > max_valley_ratio:
                    continue
                cut_z = grid[v_idx]
                split_idx = max(
                    (idx for idx, z in enumerate(zs[:-1]) if z <= cut_z),
                    default=-1,
                )
                if split_idx < 0 or split_idx >= n - 1:
                    continue
                left_w = sum(ws[: split_idx + 1])
                right_w = tot_w - left_w
                if min(left_w, right_w) < min_side_mass_frac * tot_w:
                    continue
                cand = (v_ratio, -(grid[p2] - grid[p1]), split_idx)
                if best_valley is None or cand < best_valley:
                    best_valley = cand
        if best_valley is not None:
            return best_valley[2]

    # Sparse / clean-gap fallback (handles small panels N=2..5 and wide discrete gaps
    # while requiring both multiplicative separation and >=0.15 absolute Ks spacing).
    best_gap: tuple[float, int] | None = None
    for idx in range(n - 1):
        lo = weighted_items[idx][1]
        hi = weighted_items[idx + 1][1]
        if hi - lo < 0.15:
            continue
        ratio = hi / max(lo, 0.05)
        if ratio >= 2.0 and (best_gap is None or ratio > best_gap[0]):
            best_gap = (ratio, idx)
    return best_gap[1] if best_gap is not None else None


def _split_ks_groups(
    items: list[tuple[object, float]] | list[tuple[object, float, float]],
    *,
    max_layers: int = 4,
) -> list[list[tuple[object, float]]]:
    """Partition ``(item, ks[, weight])`` records into ascending Ks epoch layers.

    Uses weighted log-Ks Gaussian KDE valley detection (immune to isolated valley
    bridge blocks and near-zero Ks noise) with a clean-gap fallback for small panels.
    """
    if not items:
        return []
    norm: list[tuple[object, float, float]] = [
        (row[0], float(row[1]), float(row[2]) if len(row) >= 3 else 1.0)
        for row in items
    ]
    groups: list[list[tuple[object, float, float]]] = [sorted(norm, key=lambda x: x[1])]
    while len(groups) < max_layers:
        best_split: tuple[float, int, int] | None = None
        for gi, grp in enumerate(groups):
            sidx = _find_kde_valley_split(grp)
            if sidx is None:
                continue
            lo_mean = sum(x[1] * x[2] for x in grp[: sidx + 1]) / sum(x[2] for x in grp[: sidx + 1])
            hi_mean = sum(x[1] * x[2] for x in grp[sidx + 1 :]) / sum(x[2] for x in grp[sidx + 1 :])
            sep = hi_mean / max(lo_mean, 0.05)
            if best_split is None or sep > best_split[0]:
                best_split = (sep, gi, sidx)
        if best_split is None:
            break
        _, gi, sidx = best_split
        grp = groups.pop(gi)
        groups[gi:gi] = [grp[: sidx + 1], grp[sidx + 1 :]]
    groups.sort(
        key=lambda g: sum(x[1] * x[2] for x in g) / max(1e-9, sum(x[2] for x in g))
    )
    return [[(it, ks) for it, ks, _w in g] for g in groups]


class AnchorEvidence:
    """Cross-block anchor mass and within-genome / cross-genome Ks layers."""

    def __init__(
        self,
        blocks: Iterable[RawBlock],
        *,
        ks_index: Mapping[tuple[GeneKey, GeneKey], float] | None = None,
        use_ks: bool = True,
    ):
        blocks = list(blocks)
        self.adjacency: dict[GeneKey, dict[GeneKey, float]] = defaultdict(dict)
        for block in blocks:
            for a in block.anchors:
                if a.gene1 == a.gene2:
                    continue
                self.adjacency[a.gene1][a.gene2] = self.adjacency[a.gene1].get(a.gene2, 0.0) + block.n_anchors
                self.adjacency[a.gene2][a.gene1] = self.adjacency[a.gene2].get(a.gene1, 0.0) + block.n_anchors
        self.ks_index = {
            _pair_key(g1, g2): float(v)
            for (g1, g2), v in (ks_index or {}).items()
            if math.isfinite(v) and v >= 0
        }
        self.use_ks = use_ks
        self.block_layers: dict[str, int] = {}
        self.layer_ks_mean: dict[tuple[str, int], float] = {}
        self.layer_report: list[dict] = []
        self.cross_block_ks: dict[str, float] = {}
        self.pair_ortholog_ks: dict[tuple[str, str], float] = {}
        self.pair_ks_cutoffs: dict[tuple[str, str], float] = {}
        self.cross_pair_report: list[dict] = []
        self.cross_ortholog_edges: dict[tuple[str, str], dict[GeneKey, set[GeneKey]]] = defaultdict(
            lambda: defaultdict(set)
        )
        if use_ks:
            self._assign_layers(blocks)
            self._assign_cross_ortholog_peaks(blocks)

    def ks(self, first: GeneKey, second: GeneKey) -> float | None:
        return self.ks_index.get(_pair_key(first, second))

    def _assign_layers(self, blocks: list[RawBlock]) -> None:
        """Assign block-level Ks epoch layers for all within-genome blocks (including intrachromosomal)."""
        by_genome: dict[str, list[tuple[RawBlock, float | None]]] = defaultdict(list)
        for block in sorted(blocks, key=lambda b: b.block_id):
            if block.genome1 != block.genome2:
                continue
            vals = [
                v
                for a in block.anchors
                if a.gene1 != a.gene2 and (v := self.ks(a.gene1, a.gene2)) is not None
            ]
            by_genome[block.genome1].append(
                (block, float(statistics.median(vals)) if vals else None)
            )
        for gn, b_entries in sorted(by_genome.items()):
            labelled = [
                (blk, med, float(max(1, blk.n_anchors)))
                for blk, med in b_entries
                if med is not None
            ]
            unlabelled = [blk for blk, med in b_entries if med is None]
            for layer, grp in enumerate(_split_ks_groups(labelled)):
                vals: list[float] = []
                for blk, med in grp:
                    assert isinstance(blk, RawBlock)
                    self.block_layers[blk.block_id] = layer
                    vals.append(med)
                mean_ks = sum(vals) / len(vals)
                self.layer_ks_mean[(gn, layer)] = mean_ks
                self.layer_report.append(
                    {
                        "genome": gn,
                        "layer": layer,
                        "n_edges": len(grp),
                        "n_blocks": len(grp),
                        "ks_min": round(min(vals), 4),
                        "ks_max": round(max(vals), 4),
                        "ks_mean": round(mean_ks, 4),
                    }
                )
            for blk in unlabelled:
                self.block_layers[blk.block_id] = -1
            if unlabelled:
                self.layer_report.append(
                    {
                        "genome": gn,
                        "layer": -1,
                        "n_edges": len(unlabelled),
                        "n_blocks": len(unlabelled),
                        "ks_min": None,
                        "ks_max": None,
                        "ks_mean": None,
                    }
                )

    def _assign_cross_ortholog_peaks(self, blocks: list[RawBlock]) -> None:
        by_pair: dict[tuple[str, str], list[tuple[RawBlock, float]]] = defaultdict(list)
        for block in blocks:
            if block.genome1 == block.genome2:
                continue
            vals = [v for a in block.anchors if (v := self.ks(a.gene1, a.gene2)) is not None]
            if not vals:
                continue
            med = float(statistics.median(vals))
            self.cross_block_ks[block.block_id] = med
            by_pair[tuple(sorted((block.genome1, block.genome2)))].append((block, med))
        for pair, items in sorted(by_pair.items()):
            ordered = sorted(items, key=lambda x: x[1])
            groups = _split_ks_groups(
                [(b, med, float(max(1, b.n_anchors))) for b, med in ordered]
            )
            total_mass = sum(b.n_anchors for b, _ in ordered)
            orth_grp = next(
                (g for g in groups if sum(b.n_anchors for b, _ in g) >= 0.10 * total_mass),
                max(groups, key=lambda g: sum(b.n_anchors for b, _ in g)),
            )
            orth_mass = sum(b.n_anchors for b, _ in orth_grp)
            orth_ks = sum(b.n_anchors * ks for b, ks in orth_grp) / orth_mass if orth_mass else sum(ks for _, ks in orth_grp) / len(orth_grp)
            self.pair_ortholog_ks[pair] = orth_ks
            bimodal = detect_bimodal_ks_cutoff([(med, b.n_anchors) for b, med in ordered])
            cutoff = bimodal["cutoff"]
            if cutoff is not None:
                self.pair_ks_cutoffs[pair] = cutoff
            ancient = 0
            for block, med in ordered:
                is_old = (
                    (cutoff is not None and med > cutoff)
                    or (cutoff is None and orth_ks > 0 and med >= 2.0 * orth_ks)
                )
                if is_old:
                    ancient += 1
                else:
                    for a in block.anchors:
                        self.cross_ortholog_edges[pair][a.gene1].add(a.gene2)
                        self.cross_ortholog_edges[pair][a.gene2].add(a.gene1)
            self.cross_pair_report.append(
                {
                    "pair": list(pair),
                    "n_blocks": len(ordered),
                    "ancient_blocks": ancient,
                    "ortholog_ks": round(orth_ks, 4),
                    "ks_cutoff": cutoff,
                    "ks_mode": bimodal["status"],
                }
            )

    def layer(self, block: RawBlock) -> int | None:
        return None if block.genome1 != block.genome2 else self.block_layers.get(block.block_id, -1)

    def is_ancient_cross_block(self, block: RawBlock) -> bool:
        if block.genome1 == block.genome2:
            return False
        bks = self.cross_block_ks.get(block.block_id)
        if bks is None or bks <= 0:
            return False
        pair = tuple(sorted((block.genome1, block.genome2)))
        cutoff = self.pair_ks_cutoffs.get(pair)
        if cutoff is not None:
            return bks > cutoff
        oks = self.pair_ortholog_ks.get(pair)
        return bool(oks and oks > 0 and bks >= 2.0 * oks)


def _load_cds_sources(panel: Panel, cds_paths: Mapping[str, str | Path]):
    from pancake.ks.io import read_cds_fasta

    if unknown := set(cds_paths) - set(panel.genomes):
        raise ValueError(f"CDS inputs outside the panel: {sorted(unknown)}")
    for path in cds_paths.values():
        if not Path(path).is_file():
            raise ValueError(f"unreadable CDS FASTA: {path}")
    wanted: dict[str, list[str]] = {g: [] for g in cds_paths}
    for gene in panel.genes.values():
        if gene.genome in wanted:
            wanted[gene.genome].append(gene.gene_id)
    return {g: read_cds_fasta(p, wanted[g]) for g, p in sorted(cds_paths.items())}


def _sample_anchors(anchors: list, limit: int) -> list:
    if limit <= 0 or len(anchors) <= limit:
        return anchors
    if limit == 1:
        return [anchors[len(anchors) // 2]]
    step = (len(anchors) - 1) / (limit - 1)
    return [anchors[i] for i in sorted({round(idx * step) for idx in range(limit)})]


def _run_ks_batches(
    blocks: Iterable[RawBlock],
    panel: Panel,
    cds_paths: Mapping[str, str | Path],
    *,
    include_cross: bool,
    max_cross_pairs_per_block: int = 25,
) -> tuple[dict[tuple[GeneKey, GeneKey], float], dict]:
    from pancake.ks.io import CollPair
    from pancake.ks.run import KsConfig, compute_pairs

    sources = _load_cds_sources(panel, cds_paths)
    config = KsConfig()
    cache: dict[tuple[str, str, str, str], float | None] = {}
    notes: Counter = Counter()
    self_pairs = cross_pairs = 0
    pending: dict[tuple[str, str], list[tuple[tuple[str, str, str, str], CollPair]]] = defaultdict(list)
    anchor_keys: list[tuple[tuple[GeneKey, GeneKey], tuple[str, str, str, str], bool]] = []
    for block in sorted(blocks, key=lambda b: b.block_id):
        is_self = block.genome1 == block.genome2
        if not is_self and not include_cross:
            continue
        ordered_anchors = sorted(block.anchors, key=lambda a: (a.gene1, a.gene2))
        chosen = ordered_anchors if is_self else _sample_anchors(ordered_anchors, max_cross_pairs_per_block)
        for a in chosen:
            if a.gene1 == a.gene2:
                continue
            ordered = _pair_key(a.gene1, a.gene2)
            (g1, id1), (g2, id2) = ordered
            key = (g1, id1, g2, id2)
            anchor_keys.append((ordered, key, is_self))
            if key not in cache:
                if is_self:
                    self_pairs += 1
                else:
                    cross_pairs += 1
                cache[key] = None
                if g1 not in sources or g2 not in sources:
                    notes["missing_cds_source"] += 1
                else:
                    pending[(g1, g2)].append((key, CollPair(id1, id2, block.block_id)))
    for (g1, g2), items in sorted(pending.items()):
        for (key, _), res in zip(items, compute_pairs([cp for _, cp in items], sources[g1], sources[g2], config), strict=True):
            notes[res.note] += 1
            val = res.ks_NG86
            cache[key] = val if math.isfinite(val) and val >= 0 else None
    index: dict[tuple[GeneKey, GeneKey], float] = {}
    seen_self, seen_cross = set(), set()
    for ordered, key, is_self in anchor_keys:
        if (val := cache[key]) is not None:
            index[ordered] = val
            (seen_self if is_self else seen_cross).add(ordered)
    audit = {
        "status": "computed" if index else "unknown",
        "method": "NG86",
        "scope": "within_genome_and_cross_block_ks" if include_cross else "within_genome_anchor_pairs",
        "pairs": self_pairs + cross_pairs,
        "computed": len(index),
        "notes": dict(sorted(notes.items())),
        "sources": {g: str(p) for g, p in sorted(cds_paths.items())},
    }
    if include_cross:
        audit.update({"self_pairs": self_pairs, "self_computed": len(seen_self), "cross_pairs": cross_pairs, "cross_computed": len(seen_cross), "max_cross_pairs_per_block": max_cross_pairs_per_block})
    if logger.isEnabledFor(logging.DEBUG):
        vals = sorted(index.values())
        n_vals = len(vals)

        def _pct(fraction: float) -> float | None:
            return vals[min(n_vals - 1, int(fraction * n_vals))] if n_vals else None

        logger.debug(
            "ks panel: pairs=%d self=%d cross=%d computed=%d notes=%s "
            "ks_quantiles(p25,p50,p75,p95)=%s,%s,%s,%s",
            audit["pairs"], self_pairs, cross_pairs, len(index),
            ",".join(f"{k}:{v}" for k, v in sorted(notes.items())) or "-",
            _pct(0.25), _pct(0.50), _pct(0.75), _pct(0.95),
        )
    if probe.enabled:
        probe.sample("ks:panel_done", pairs=len(index))
    return index, audit


def compute_self_ks(blocks: Iterable[RawBlock], panel: Panel, cds_paths: Mapping[str, str | Path]):
    return _run_ks_batches(blocks, panel, cds_paths, include_cross=False)


def compute_panel_ks(blocks: Iterable[RawBlock], panel: Panel, cds_paths: Mapping[str, str | Path], *, max_cross_pairs_per_block: int = 25):
    return _run_ks_batches(blocks, panel, cds_paths, include_cross=True, max_cross_pairs_per_block=max_cross_pairs_per_block)


__all__ = [
    "AnchorEvidence",
    "compute_panel_ks",
    "compute_self_ks",
    "detect_bimodal_ks_cutoff",
    "load_ks_index",
]
