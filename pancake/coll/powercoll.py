#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Fast collinearity engine. Ported from the Operon standby staging copy;
the frame layer is pure Polars while the numeric core (scoring, path
extraction, p-value) stays on NumPy arrays extracted from the frame.
The algorithm is deliberately unchanged from the staging copy; only
the chromosomes comparison grading was broken there (a stale integer
column label from WGDI) and is implemented here following WGDI's
intent: hits are graded per chromosome pair, cumulated per subject
gene. See wgdi/run_colliearity.py (BSD-2-Clause,
https://github.com/SunPengChuan/wgdi) for the shared lineage.
"""

from __future__ import annotations

import logging
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any, Hashable, List, Literal, Sequence, Tuple, cast

import numpy as np
import polars as pl
from numpy.typing import NDArray
from polars import DataFrame as PolarsDF

from pancake.coll.blockinfo import (
    BLOCKINFO_COLUMNS,
    homo_score_index,
    tandem_gene_set,
)
from pancake.runtime import resolve_threads

logger = logging.getLogger(__name__)


def _score_matrix_py(
    loc1: NDArray[np.int32],
    loc2: NDArray[np.int32],
    grading: NDArray[np.float32],
    direction: Literal["forward", "backward"],
    mg0: int,
    mg1: int,
    gap_penalty: float | int,
) -> tuple[NDArray[np.float32], NDArray[np.int32], NDArray[np.int32]]:
    """Pure-Python numeric core; behavior reference for ``_powercoll``.

    The compiled ``_powercoll.score_matrix`` is a bit-identical port of
    this function and is validated against it; this implementation stays
    as the readable reference and the fallback when the extension has
    not been built.
    """
    scorels: NDArray[np.float32] = grading.copy()
    n: int = len(loc1)
    used: NDArray[np.int32] = cast(NDArray[np.int32], np.zeros(n, dtype=np.int32))
    parent: NDArray[np.int32] = np.full(n, -1, dtype=np.int32)

    # i = start point.
    if direction == "forward":
        for i in range(n):
            row, col = loc1[i], loc2[i]
            left = np.searchsorted(loc1, row + 1)
            right = np.searchsorted(loc1, row + mg0)
            row_i_old, gap = row, mg1

            for j in range(left, right):
                # add constraint of loc2 window range
                if loc2[j] <= col or loc2[j] >= col + mg1:
                    continue

                if (loc2[j] - col) > gap and loc1[j] > row_i_old:
                    break

                score = grading[j] + (loc1[j] - row + loc2[j] - col) * gap_penalty
                if score <= 0:
                    continue

                cand = scorels[i] + score
                if scorels[j] < cand:
                    scorels[j] = cand
                    parent[j] = i
                    used[i] += 1
                    used[j] += 1
                    dcol = loc2[j] - col
                    gap = min(gap, dcol)
                    row_i_old = loc1[j]
    else:
        for i in range(n - 1, -1, -1):
            row, col = loc1[i], loc2[i]
            left = np.searchsorted(loc1, (row - mg0 + 1))
            right = np.searchsorted(loc1, row)
            row_i_old, gap = row, mg1

            for j in range(left, right):
                if loc2[j] <= col or loc2[j] >= col + mg1:
                    continue

                if (loc2[j] - col) > gap and loc1[j] < row_i_old:
                    break

                score = grading[j] + (row - loc1[j] + loc2[j] - col) * gap_penalty
                if score <= 0:
                    continue

                cand = scorels[i] + score
                if scorels[j] < cand:
                    scorels[j] = cand
                    parent[j] = i
                    used[i] += 1
                    used[j] += 1
                    dcol = loc2[j] - col
                    gap = min(gap, dcol)
                    row_i_old = loc1[j]
    return scorels, used, parent


def _backtrack_py(parent: NDArray[np.int32], end: int) -> NDArray[np.int32]:
    """Pure-Python path walk; behavior reference for ``_powercoll``."""
    path = []
    cur = end
    while cur != -1:
        path.append(cur)
        cur = int(parent[cur])
    path.reverse()
    return np.asarray(path, dtype=np.int32)


def _p_value_calc_py(m, n, n1, l1, l2, score, grading0) -> float:
    """Pure-Python p-value formula; behavior reference for ``_powercoll``."""
    return (
        (1 - score / m / grading0)
        * (n1 - m + 1)
        / n
        * (l1 - m + 1)
        * (l2 - m + 1)
        / l1
        / l2
    )


def _max_path_py(
    loc1: NDArray[np.int32],
    loc2: NDArray[np.int32],
    score1: NDArray[np.float32],
    score2: NDArray[np.float32],
    usedtimes1: NDArray[np.int32],
    usedtimes2: NDArray[np.int32],
    parent1: NDArray[np.int32],
    parent2: NDArray[np.int32],
    over_gap: int,
    grading0: int,
    pvalue_min: float | int,
    reference: bool = False,
    coverage_ratio: float = 0.9,
    src_order: NDArray[np.int32] | None = None,
) -> list:
    """Pure-Python block extraction; behavior reference for ``_powercoll``.

    The compiled ``_powercoll.max_path`` is a bit-identical port of this
    function and is validated against it; this implementation stays as
    the readable reference and the fallback when the extension has not
    been built. Returns the accepted blocks as
    ``(l1, l2, pvalue, score, direction, dense1, dense2)`` tuples, in the
    order ``CollRes.add_coll`` would have received them.

    ``reference`` selects the engine semantics. ``False`` (the WGDI-twin
    default) keeps the twin behaviour: one greedy loop over both
    directions, index-span clearing after every examined chain, and the
    p-value heuristic evaluated over the merged point-row index span
    with the float32-promoted chain, unrounded, accepted when
    ``p < pvalue_min``. ``True`` (the power3 engine) aligns the
    extraction with the reference engine (sun / wgdi -icl): two
    sequential passes (all forward chains, then all backward) over
    per-direction candidate sets, per-anchor consumption (a block's own
    rows are consumed whether its p-value passes or not; a chain that
    fails the length or coverage gate consumes only its endpoint), the
    coverage gate ``len(path) / full_chain > coverage_ratio``, block
    rows exported in ascending loc order, and the p-value heuristic
    evaluated over the loc-space bounding box of the whole graded point
    set, in float64, rounded to four decimals, clamped at zero and
    accepted when ``p <= pvalue_min``.
    """
    # Here I still adapted a greedy algorithm, whose implementation principle is as follows:
    # - Among all unused points, locate the one with the highest score
    # - Trace back from this point to obtain a pair of collinear chains
    # - Check the chain's length against p_value; if either condition is violated, discard it and continue loop
    # - Reset the corresponding `times` flag to zero and proceed to the next search
    # - Repeat the above process until no further chains can be extracted
    n = len(loc1)
    coverage = 0
    blocks = []

    # use this to exclude points picked
    usedtimes1[usedtimes1 > 0], usedtimes2[usedtimes2 > 0] = 1, 1

    # use this to calculate p_value
    times = np.ones(n, dtype=np.int32)

    if reference:
        # Reference-engine extraction (sun / wgdi -icl semantics): all
        # forward chains first, then all backward ones; per-direction
        # candidate sets; a block consumes exactly its own anchors (the
        # reference drops them before the p-value check), a chain that
        # fails the length or coverage gate consumes only its endpoint.
        # `times` is shared across both passes and accumulates in
        # extraction order, like the reference's points_init.
        over_length = 0
        for forward in (True, False):
            usedtimes = usedtimes1 if forward else usedtimes2
            scores = score1 if forward else score2
            parent = parent1 if forward else parent2
            direction = "plus" if forward else "minus"
            # The reference sorts its candidate frame by score (desc)
            # once and iterates that order, dropping rows as they are
            # consumed. The candidate base keeps the original blast row
            # order (``src_order``; the reference's frame never re-sorts
            # by loc), and the sort's tie order is replicated exactly
            # (pandas nargsort: quicksort over the reversed values,
            # mapped back) so tied chains extract in the reference's
            # order.
            if src_order is not None:
                cand0 = np.asarray(src_order, dtype=np.intp)
            else:
                cand0 = np.arange(n)
            base = cand0[usedtimes[cand0] > 0]
            if len(base):
                rev = scores[base][::-1]
                order = base[(len(base) - 1) - np.argsort(rev, kind="quicksort")[::-1]]
            else:
                order = base
            remaining = len(order)
            ptr = 0
            while True:
                if not (over_length >= over_gap or remaining >= over_gap):
                    break
                while ptr < len(order) and usedtimes[order[ptr]] == 0:
                    ptr += 1
                if ptr >= len(order):
                    break
                end = int(order[ptr])

                full_path = _backtrack_py(parent, end)
                path = full_path[usedtimes[full_path] == 1]
                over_length = len(full_path)

                # length + coverage gate (on the full backtracked chain)
                if not (
                    over_length >= over_gap and len(path) / over_length > coverage_ratio
                ):
                    usedtimes[end] = 0
                    remaining -= 1
                    ptr += 1
                    continue

                # bounding-box
                l1, l2 = loc1[path], loc2[path]
                l1max, l1min, l2max, l2min = (
                    int(l1.max()),
                    int(l1.min()),
                    int(l2.max()),
                    int(l2.min()),
                )

                # p-value statistics over the loc-space box of the whole
                # graded point set (the wgdi reference formula), float64,
                # rounded, clamped at zero, inclusive boundary
                box = (
                    (loc1 >= l1min)
                    & (loc1 <= l1max)
                    & (loc2 >= l2min)
                    & (loc2 <= l2max)
                )
                n1 = int(times[box].sum())
                nbox = int(box.sum())
                times[box] += 1
                pvalue = max(
                    0.0,
                    round(
                        _p_value_calc_py(
                            m=len(path),
                            n=nbox,
                            n1=n1,
                            l1=l1max - l1min + 1,
                            l2=l2max - l2min + 1,
                            score=float(scores[end]),
                            grading0=grading0,
                        ),
                        4,
                    ),
                )

                # consume the block's rows (accepted or not)
                usedtimes[path] = 0
                remaining -= len(path)
                ptr += 1

                if pvalue <= pvalue_min:
                    # export rows in ascending loc order, like the
                    # reference's path.sort_values(loc1)
                    order_rows = np.lexsort((l2, l1))
                    blocks.append(
                        (
                            l1[order_rows],
                            l2[order_rows],
                            pvalue,
                            scores[end],
                            direction,
                            len(l1) / (l1max - l1min + 1),
                            len(l2) / (l2max - l2min + 1),
                        )
                    )
        return blocks

    while True:
        cand1, cand2 = (
            np.flatnonzero(usedtimes1 > 0),
            np.flatnonzero(usedtimes2 > 0),
        )
        if (len(cand1) < over_gap) and (len(cand2) < over_gap):
            break

        # Pick the direction with the better chain. A direction with
        # no candidates at all (nothing was ever used there) never
        # blocks the other one; the staging copy broke out of the
        # loop entirely in that case and silently lost single-
        # direction results.
        if len(cand1) == 0:
            forward = False
        elif len(cand2) == 0:
            forward = True
        else:
            forward = score1[cand1].max() > score2[cand2].max()

        # Pick the point with the highest score
        if forward:
            # Forward has the highest score
            # forward -> left first (original argmax)
            score = score1[cand1].max()
            end = int(cand1[np.argmax(score1[cand1])])

            # Backtrack all points.
            path = _backtrack_py(parent1, end)

            # Filt unused points
            path = path[usedtimes1[path] == 1]

            # If path's too short?
            if len(path) < over_gap:
                usedtimes1[end] = 0
                continue

            # bounding-box
            l1, l2 = loc1[path], loc2[path]
            l1max, l1min, l2max, l2min = (
                int(l1.max()),
                int(l1.min()),
                int(l2.max()),
                int(l2.min()),
            )

            # WGDI-twin p-value semantics: index-span statistics, the
            # float32-promoted chain, unrounded, exclusive boundary
            l1, l2, n1 = (
                loc1[path],
                loc2[path],
                times[path.min() : path.max() + 1].sum(),
            )
            times[path.min() : path.max() + 1] += 1
            pvalue = _p_value_calc_py(
                m=len(path),
                n=path.max() - path.min() + 1,
                n1=n1,
                l1=l1max - l1min + 1,
                l2=l2max - l2min + 1,
                score=score,
                grading0=grading0,
            )
            accept = pvalue < pvalue_min

            # add coverage
            coverage += (path.max() - path.min() + 1) / n

            # append or drop
            if accept:
                blocks.append(
                    (
                        l1,
                        l2,
                        pvalue,
                        score,
                        "plus",
                        len(l1) / (l1max - l1min + 1),
                        len(l2) / (l2max - l2min + 1),
                    )
                )

            # remove used points (and points among that)
            (
                usedtimes1[path.min() : path.max() + 1],
                usedtimes2[path.min() : path.max() + 1],
            ) = (0, 0)

        else:
            score = score2[cand2].max()
            # The issue with argmax affinity.
            # By default, argmax selects the leftmost element.
            # However, in backward branch, we want it to select the rightmost element.
            end = int(cand2[::-1][np.argmax(score2[cand2][::-1])])

            # Backtrack all points.
            path = _backtrack_py(parent2, end)

            # Filt unused points
            path = path[usedtimes2[path] == 1]

            # If path's too short?
            if len(path) < over_gap:
                usedtimes2[end] = 0
                continue

            # bounding-box
            l1, l2 = loc1[path], loc2[path]
            l1max, l1min, l2max, l2min = (
                int(l1.max()),
                int(l1.min()),
                int(l2.max()),
                int(l2.min()),
            )

            # WGDI-twin p-value semantics (see the forward branch above)
            l1, l2, n1 = (
                loc1[path],
                loc2[path],
                times[path.min() : path.max() + 1].sum(),
            )
            times[path.min() : path.max() + 1] += 1
            pvalue = _p_value_calc_py(
                m=len(path),
                n=path.max() - path.min() + 1,
                n1=n1,
                l1=l1max - l1min + 1,
                l2=l2max - l2min + 1,
                score=score,
                grading0=grading0,
            )
            accept = pvalue < pvalue_min

            # add coverage
            coverage += (path.max() - path.min() + 1) / n

            # append or drop
            if accept:
                blocks.append(
                    (
                        l1,
                        l2,
                        pvalue,
                        score,
                        "minus",
                        (len(l1)) / (l1max - l1min + 1),
                        (len(l2)) / (l2max - l2min + 1),
                    )
                )

            # remove used points (and points among that)
            (
                usedtimes1[path.min() : path.max() + 1],
                usedtimes2[path.min() : path.max() + 1],
            ) = (0, 0)
    return blocks


def _bed_lookup_index(
    bed: PolarsDF, chr_col: str, gene_col: str, strand_col: str, loc_col: str
) -> dict:
    """Index a powercoll bed frame as chr -> loc -> rows, in bed order.

    Each entry is ``(gene, strand, start, end)``. A loc that several bed
    rows share maps to all of them, in bed row order, so consumers
    reproduce the row multiplicity and ordering of an inner join on loc
    (duplicates are only possible with ``position="end"``).
    """
    chrs = bed[chr_col].to_numpy()
    genes = bed[gene_col].to_numpy()
    strands = bed[strand_col].to_numpy()
    starts = bed["start"].to_numpy()
    ends = bed["end"].to_numpy()
    locs = bed[loc_col].to_numpy()
    index: dict = {}
    for chr_v, gene, strand, start, end, loc in zip(
        chrs, genes, strands, starts, ends, locs
    ):
        per_chr = index.get(chr_v)
        if per_chr is None:
            per_chr = index[chr_v] = {}
        key = int(loc)
        row = per_chr.get(key)
        if row is None:
            per_chr[key] = [(gene, int(strand), int(start), int(end))]
        else:
            row.append((gene, int(strand), int(start), int(end)))
    return index


def _single_bed_row(rows: list | None, loc: int) -> tuple:
    """Mirror the old ``bed_chr.filter(loc == ...)`` plus ``Series.item()``:
    exactly one matching bed row, else the same failure mode."""
    if rows is None or len(rows) != 1:
        found = 0 if rows is None else len(rows)
        raise ValueError(f"expected exactly one bed row for loc {loc}, got {found}")
    return rows[0]


try:
    from ._powercoll import backtrack as _backtrack_impl
    from ._powercoll import max_path as _max_path_impl
    from ._powercoll import score_matrix as _score_matrix_impl
except ImportError:  # compiled core not built (e.g. source checkout)
    _score_matrix_impl = _score_matrix_py
    _backtrack_impl = _backtrack_py
    _max_path_impl = _max_path_py


def _bh_qvalues(pvalues: list[float]) -> NDArray[np.float64]:
    """Benjamini-Hochberg step-up q-values for one p-value family.

    Standard BH: rank the p-values ascending, scale by ``K / rank``,
    then enforce monotonicity from the largest rank down and clip at 1.
    Ties resolve deterministically (stable sort keeps input order).
    """
    K = len(pvalues)
    if K == 0:
        return np.empty(0, dtype=np.float64)
    p = np.asarray(pvalues, dtype=np.float64)
    order = np.argsort(p, kind="stable")
    ranked = p[order] * K / np.arange(1, K + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(K, dtype=np.float64)
    q[order] = np.minimum(ranked, 1.0)
    return q


def _bonferroni_qvalues(pvalues: list[float]) -> NDArray[np.float64]:
    """Bonferroni-adjusted p-values (``min(1, K * p)``)."""
    if not pvalues:
        return np.empty(0, dtype=np.float64)
    p = np.asarray(pvalues, dtype=np.float64)
    return np.minimum(p * len(p), 1.0)


class CollRes:
    def __init__(self, chr1: Any, chr2: Any):
        self.chr1, self.chr2 = str(chr1), str(chr2)
        self.loc1ls: list[NDArray[np.int32]] = []
        self.loc2ls: list[NDArray[np.int32]] = []
        self.pvaluels: list[(float | int)] = []
        self.scorels: list[(float | int)] = []
        self.directls: list[str] = []
        self.densels1: list[(float | int)] = []
        self.densels2: list[(float | int)] = []

    def add_coll(
        self,
        loc1: NDArray[np.int32],
        loc2: NDArray[np.int32],
        pvalue: float | int,
        score: float | int,
        direct: Literal["plus", "minus"],
        dense1: float | int,
        dense2: float | int,
    ):
        self.loc1ls.append(loc1)
        self.loc2ls.append(loc2)
        self.pvaluels.append(pvalue)
        self.scorels.append(score)
        self.directls.append(direct)
        self.densels1.append(dense1)
        self.densels2.append(dense2)

    def get_coll(
        self, idx: int
    ) -> tuple[NDArray[np.int32], NDArray[np.int32], float, float, str, float, float]:
        return (
            self.loc1ls[idx],
            self.loc2ls[idx],
            self.pvaluels[idx],
            self.scorels[idx],
            self.directls[idx],
            self.densels1[idx],
            self.densels2[idx],
        )

    def __len__(self):
        return len(self.pvaluels)

    def retain(self, keep: Sequence[int]) -> None:
        """Keep only the listed block indices (parallel-list rebuild)."""
        self.loc1ls = [self.loc1ls[i] for i in keep]
        self.loc2ls = [self.loc2ls[i] for i in keep]
        self.pvaluels = [self.pvaluels[i] for i in keep]
        self.scorels = [self.scorels[i] for i in keep]
        self.directls = [self.directls[i] for i in keep]
        self.densels1 = [self.densels1[i] for i in keep]
        self.densels2 = [self.densels2[i] for i in keep]


def _tandem_pass(
    blast: PolarsDF,
    group_cols: list[str],
    loc_col: str,
    other_loc_col: str,
    other_gene_col: str,
    window: int,
) -> PolarsDF:
    """One MCScanX ``filter_matches_*`` pass over the joined blast frame.

    Rows sorted by (group, loc): consecutive rows of one group whose
    loc advances by at most ``window`` share a bin (exactly the
    ``prev_rec->x != it->x || it->y - prev_rec->y > OVERLAP_WINDOW``
    break of read_data.cc, with the molecule pair taking the place of
    the global gene rank); each bin keeps one representative — lowest
    e-value when the column exists, then highest bitscore, then the
    leftmost subject position.
    """
    sort_keys = ["bitscore", loc_col, other_gene_col, "_src_row"]
    descending = [True, False, False, False]
    if "evalue" in blast.columns:
        sort_keys.insert(0, "evalue")
        descending.insert(0, False)
    sorted_f = blast.sort(group_cols + [loc_col, "_src_row"])
    prev = pl.col(loc_col).shift(1).over(group_cols)
    binned = sorted_f.with_columns(
        (prev.is_null() | ((pl.col(loc_col) - prev) > window))
        .cast(pl.Int32)
        .cum_sum()
        .over(group_cols)
        .alias("_tandem_bin")
    )
    return (
        binned.sort(sort_keys, descending=descending, nulls_last=True)
        .group_by(group_cols + ["_tandem_bin"], maintain_order=True)
        .first()
        .sort(group_cols + [loc_col, other_loc_col, "_src_row"])
        .drop("_tandem_bin")
    )


def _collapse_tandems(blast: PolarsDF, window: int) -> PolarsDF:
    """Collapse tandem-array hits into their best representative pair.

    MCScanX pre-processing (read_data.cc ``filter_matches_x`` then
    ``filter_matches_y``): a query gene hitting a run of neighbouring
    subject genes contributes one anchor instead of dense false
    diagonals that only consume grading slots and DP budget. The
    window is a gene-rank distance (the MCScanX default is 50; the
    default here is the tighter tandem-focused 5).
    """
    blast = _tandem_pass(blast, ["gene1", "chr2"], "loc2", "loc1", "gene2", window)
    return _tandem_pass(blast, ["gene2", "chr1"], "loc1", "loc2", "gene1", window)


class Collinearity:
    def __init__(
        self,
        bed1: PolarsDF,
        bed2: PolarsDF,
        blast: PolarsDF,
        multiple: int = 1,
        repeat_number: int = 10,
        over_gap: int = 15,
        comparison: Literal["genomes", "chromosomes"] = "genomes",
        position: Literal["order", "end"] = "order",
        grading: Tuple[int, int, int] = (50, 40, 25),
        mg: Tuple[int, int] = (40, 40),
        gap_penalty: float | int = -1,
        pvalue_min: float | int = 1,
        tandem_window: int = 0,
        tandem_length: int = 200,
        fdr_method: Literal["none", "bh", "bonferroni"] = "none",
        coverage_ratio: float = 0.9,
        continuous_scoring: bool = False,
        skip_identity_blocks: bool | None = None,
        threads: int | None = None,
    ):
        # Parameters needed
        # bed (one row per gene, input order defines the gene order):
        # chrom, name, strand, chromStart, chromEnd
        self.bed1: PolarsDF = bed1
        self.bed2: PolarsDF = bed2
        self.blast: PolarsDF = blast

        self.multiple = multiple
        self.repeat_number = repeat_number
        self.over_gap = over_gap
        self.comparison = comparison
        self.position = position
        self.grading = grading
        self.mg = mg
        self.gap_penalty = gap_penalty
        self.pvalue_min = pvalue_min
        # Engine identity: the fast engine over the reference (WGDI)
        # semantics — per-anchor consumption extraction, loc-box p-values
        # and the reference tie-break/row order — with tandem contraction
        # off. The former WGDI-twin identity (greedy bidirectional loop,
        # index-span clearing, index-box p-values) is retired: the span
        # clearing deviated from WGDI and swallowed blocks. The tandem-
        # contraction preset lives in
        # :mod:`pancake.coll.power3`.
        self.tandem_window = tandem_window
        # Blockinfo tandem-ratio statistic: the gene-order radius within
        # which a same-chromosome paralogous hit flags a gene as tandem.
        # Only within-genome hits carry that evidence, so the CLI passes
        # 0 for cross-genome comparisons (the column then reads nan).
        self.tandem_length = tandem_length
        self._tandem_genes: set[str] | None = None
        # Multiple-testing correction across all (chr1, chr2) blocks of
        # the comparison; "none" keeps every extracted block. When
        # enabled, pvalue_min doubles as the q_min.
        if fdr_method not in ("none", "bh", "bonferroni"):
            raise ValueError(f"unknown fdr_method: {fdr_method!r}")
        self.fdr_method = fdr_method
        # Coverage gate of the reference extraction: a chain is only
        # exported when the surviving filtered rows cover more than this
        # fraction of the full backtracked chain.
        self.coverage_ratio = coverage_ratio
        # A2 continuous similarity scoring (Syntenator-style): replace the
        # rank buckets with grading[0] * bitscore / max bitscore of the
        # hit's ranking group, so strong and weak pairs no longer sit one
        # bucket apart. The kept-hit budget (repeat_number) is unchanged
        # and the scale still tops out at grading[0], so the DP gap
        # penalties and the p-value normalization keep their meaning.
        # (The CLI exposes it on power3 only.)
        self.continuous_scoring = continuous_scoring
        # Within-gene grading tie-break: replicate the reference engine's
        # per-gene quicksort order.
        self._grade_tie_break = "quicksort"
        # Export-time identity-block skip. None keeps the legacy heuristic:
        # skip when the two chromosomes share their name and every anchor
        # row pairs equal gene orders. The CLI passes the truth explicitly:
        # True for self-collinearity runs (skip by chromosome-name
        # equality), False for cross-genome ones.
        self.skip_identity_blocks = skip_identity_blocks
        if threads is not None:
            resolve_threads(threads)
        self.threads = threads

        self.loc1: NDArray = np.array([])
        self.loc2: NDArray = np.array([])
        self.gradings: NDArray = np.array([])
        self.resls: List[CollRes] = []

    def _grade_chromosome_pairs(
        self,
        blast: PolarsDF,
        rednum: int,
        repeat_number: int,
    ) -> PolarsDF:
        """Grade hits within every chromosome pair, cumulated per subject."""
        bluenum = rednum
        ranked = blast.sort(
            ["gene1", "bitscore", "_src_row"], descending=[False, True, False]
        )
        ranked = ranked.with_columns(
            (pl.col("gene1").cum_count().over(["chr1", "chr2", "gene2"]) - 1).alias(
                "cumcount"
            )
        )
        ranked = ranked.filter(pl.col("cumcount") <= repeat_number)
        if self.continuous_scoring:
            # Continuous scores within every (chr1, chr2, gene2) ranking
            # group: grading[0] * bitscore / (the group's best bitscore).
            maxb = pl.col("bitscore").max().over(["chr1", "chr2", "gene2"])
            return ranked.with_columns(
                pl.when(maxb > 0)
                .then(pl.lit(float(self.grading[0])) * pl.col("bitscore") / maxb)
                .otherwise(pl.lit(0.0))
                .alias("grading")
            ).filter(pl.col("grading") > 0)
        ranked = ranked.with_columns(
            pl.when(pl.col("cumcount") == 0)
            .then(pl.lit(self.grading[0]))
            .when(pl.col("cumcount") <= bluenum)
            .then(pl.lit(self.grading[1]))
            .when(pl.col("cumcount") <= repeat_number)
            .then(pl.lit(self.grading[2]))
            .otherwise(pl.lit(0))
            .cast(pl.Int64)
            .alias("grading")
        )
        return ranked.filter(pl.col("grading") > 0)

    def _tandem_pass(
        self,
        blast: PolarsDF,
        group_cols: list[str],
        loc_col: str,
        other_loc_col: str,
        other_gene_col: str,
        window: int,
    ) -> PolarsDF:
        """One MCScanX ``filter_matches_*`` pass over the joined blast frame.

        Rows sorted by (group, loc): consecutive rows of one group whose
        loc advances by at most ``window`` share a bin (exactly the
        ``prev_rec->x != it->x || it->y - prev_rec->y > OVERLAP_WINDOW``
        break of read_data.cc, with the molecule pair taking the place of
        the global gene rank); each bin keeps one representative — lowest
        e-value when the column exists, then highest bitscore, then the
        leftmost subject position.
        """
        return _tandem_pass(
            blast, group_cols, loc_col, other_loc_col, other_gene_col, window
        )

    def _collapse_tandems(self, blast: PolarsDF, window: int) -> PolarsDF:
        """Collapse tandem-array hits into their best representative pair.

        MCScanX pre-processing (read_data.cc ``filter_matches_x`` then
        ``filter_matches_y``): a query gene hitting a run of neighbouring
        subject genes contributes one anchor instead of dense false
        diagonals that only consume grading slots and DP budget. The
        window is a gene-rank distance (the MCScanX default is 50; the
        default here is the tighter tandem-focused 5).
        """
        return _collapse_tandems(blast, window)

    def _grade_genomes(
        self, blast: PolarsDF, rednum: int, repeat_number: int
    ) -> PolarsDF:
        """Grade hits genome-wide: every gene1 keeps its best repeat_number.

        Within a gene, equal bitscores are ranked in the order the
        reference engine's per-gene ``sort_values(descending,
        kind="quicksort")`` produces — mirrored through the same
        reversed-argsort identity pandas' ``nargsort`` uses.
        """
        bluenum = 4 + rednum
        if self._grade_tie_break == "quicksort":
            gene = blast["gene1"].to_numpy()
            bits = blast["bitscore"].to_numpy()
            ranks = np.full(len(blast), -1, dtype=np.int64)
            uniq, inv = np.unique(gene, return_inverse=True)
            for g in range(len(uniq)):
                idx = np.flatnonzero(inv == g)
                m = len(idx)
                rev = bits[idx][::-1]
                rank_seq = (m - 1) - np.argsort(rev, kind="quicksort")[::-1]
                ranks[idx[rank_seq]] = np.arange(m)
            if self.continuous_scoring:
                # Syntenator-style continuous scores: each hit keeps its
                # rank (the repeat_number budget still applies) but scores
                # grading[0] * bitscore / (the gene's best bitscore)
                # instead of the bucket constant — the best hit scores
                # exactly grading[0], weak runners-up fade with their
                # similarity instead of sitting one bucket below.
                maxbits = np.zeros(len(uniq), dtype=np.float64)
                np.maximum.at(maxbits, inv, bits.astype(np.float64))
                denom = maxbits[inv]
                safe = np.where(denom > 0, denom, 1.0)
                grades = np.where(
                    (ranks < repeat_number) & (denom > 0),
                    self.grading[0] * bits / safe,
                    0.0,
                )
            else:
                grades = np.select(
                    [ranks < rednum, ranks < bluenum, ranks < repeat_number],
                    [self.grading[0], self.grading[1], self.grading[2]],
                    default=0,
                )
            keep = np.flatnonzero(grades > 0)
            out = blast.with_row_index("_blast_row").filter(
                pl.col("_blast_row").is_in(keep)
            )
            # flatnonzero is ascending, so ``keep`` aligns with the
            # filtered frame's row order
            return out.with_columns(
                pl.Series(
                    "grading",
                    grades[keep].astype(
                        np.float64 if self.continuous_scoring else np.int64
                    ),
                )
            ).drop("_blast_row")

        graded = (
            blast.with_row_index("_grade_row")
            .sort(["gene1", "bitscore", "_src_row"], descending=[False, True, False])
            .with_columns(
                (pl.col("gene1").cum_count().over("gene1") - 1).alias("_rank")
            )
            .select(
                "_grade_row",
                pl.when(pl.col("_rank") < rednum)
                .then(pl.lit(self.grading[0]))
                .when(pl.col("_rank") < bluenum)
                .then(pl.lit(self.grading[1]))
                .when(pl.col("_rank") < repeat_number)
                .then(pl.lit(self.grading[2]))
                .otherwise(pl.lit(0))
                .cast(pl.Int64)
                .alias("grading"),
            )
        )
        return (
            blast.with_row_index("_blast_row")
            .join(graded, left_on="_blast_row", right_on="_grade_row", how="inner")
            .drop("_blast_row")
            .filter(pl.col("grading") > 0)
        )

    def run(self):
        # Read simplified gff data
        strand_map = {"+": 1, "-": -1}
        self.bed1 = self.bed1.with_columns(
            pl.col("strand").replace_strict(strand_map).alias("strand")
        )
        self.bed2 = self.bed2.with_columns(
            pl.col("strand").replace_strict(strand_map).alias("strand")
        )

        # Map positions and chromosome information
        self.bed1 = self.bed1.rename(
            {
                "chrom": "chr1",
                "name": "gene1",
                "strand": "strand1",
                "chromStart": "start",
                "chromEnd": "end",
            }
        )
        self.bed2 = self.bed2.rename(
            {
                "chrom": "chr2",
                "name": "gene2",
                "strand": "strand2",
                "chromStart": "start",
                "chromEnd": "end",
            }
        )

        # calculate orders (input row order within every chromosome;
        # polars cum_count is 1-based, pandas cumcount 0-based)
        self.bed1 = self.bed1.with_columns(
            pl.col("chr1").cum_count().over("chr1").cast(pl.Int64).alias("order")
        )
        self.bed2 = self.bed2.with_columns(
            pl.col("chr2").cum_count().over("chr2").cast(pl.Int64).alias("order")
        )

        self.bed1 = self.bed1.rename({self.position: "loc1"})
        self.bed2 = self.bed2.rename({self.position: "loc2"})

        # Deterministic run-to-run behaviour: polars joins and multi-
        # threaded sorts do not preserve row order for equal keys, so the
        # input row index rides along as the final tie-break of every
        # sort below (mirrors the reference engine, whose pandas merges
        # keep the input order within tied bitscores).
        self.blast = self.blast.with_row_index("_src_row")

        self.blast = self.blast.join(
            self.bed1.select("gene1", "chr1", "loc1"), on="gene1", how="inner"
        )
        self.blast = self.blast.join(
            self.bed2.select("gene2", "chr2", "loc2"), on="gene2", how="inner"
        )

        # Tandem-ratio evidence for the blockinfo export: same-chromosome
        # paralogous hits within tandem_length gene orders. Computed
        # before the contraction below, which removes exactly these hits.
        if self.tandem_length > 0:
            self._tandem_genes = tandem_gene_set(
                self.blast, self.bed1, self.bed2, self.tandem_length
            )

        # Tandem-array contraction before grading: collapsed anchors no
        # longer consume repeat_number slots or DP budget (MCScanX
        # pre-processing); window 0 disables the pass.
        if self.tandem_window > 0:
            before = self.blast.height
            self.blast = self._collapse_tandems(self.blast, self.tandem_window)
            logger.info(
                "Tandem contraction (window %d) removed %d redundant hits.",
                self.tandem_window,
                before - self.blast.height,
            )

        # Apply blast filtering and grading
        if self.comparison.lower() == "genomes":
            self.blast = self._grade_genomes(
                self.blast, self.multiple, self.repeat_number
            )
        if self.comparison.lower() == "chromosomes":
            self.blast = self._grade_chromosome_pairs(
                self.blast, self.multiple, self.repeat_number
            )

        if self.blast.height == 0:
            raise RuntimeError("Simple GFF3 and BLAST result do not seem to match.")

        logger.info("The filtered homologous gene pairs are %d.", self.blast.height)

        self.blast = self.blast.sort(
            ["chr1", "chr2", "loc1", "loc2", "_src_row"]
        ).with_row_index("_ridx")

        self.loc1 = self.blast["loc1"].to_numpy().astype(np.int32, copy=True)
        self.loc2 = self.blast["loc2"].to_numpy().astype(np.int32, copy=True)
        self.gradings = (
            self.blast["grading"]
            .cast(pl.Float32)
            .to_numpy()
            .astype(np.float32, copy=True)
        )

        self.resls = []
        # The frame was just sorted by (chr1, chr2, loc1, loc2), so every
        # chromosome pair occupies one contiguous _ridx range; slice those
        # ranges directly instead of filtering the whole frame per pair.
        # group_by(maintain_order=True) yields first-appearance order,
        # which for this sorted frame is the (chr1, chr2) sort order the
        # previous unique().sort() loop produced.
        offset = 0
        # While FDR is enabled the extraction keeps every block (the
        # family must be the complete set of tests); _apply_fdr then
        # applies the single q-gate.
        pvalue_gate = 1.0 if self.fdr_method != "none" else self.pvalue_min
        # The reference-mode extraction iterates candidates in the
        # original blast row order (the reference's frame order); carry
        # each slice's rank out of the loc-sorted frame.
        src_vals = self.blast["_src_row"].to_numpy()
        groups = self.blast.group_by(["chr1", "chr2"], maintain_order=True).len()
        tasks: list[tuple[Hashable, Hashable, int, int]] = []
        for (chr1, chr2), size in zip(
            groups.select("chr1", "chr2").iter_rows(),
            groups["len"].to_numpy(),
            strict=True,
        ):
            size_int = int(size)
            tasks.append((chr1, chr2, offset, offset + size_int))
            offset += size_int

        def _run_task(task: tuple[Hashable, Hashable, int, int]) -> CollRes:
            chr1, chr2, start, end = task
            src_order = np.argsort(src_vals[start:end], kind="stable").astype(np.int32)
            return self._process_slice(
                chr_tuple=(chr1, chr2),
                start=start,
                end=end,
                pvalue_gate=pvalue_gate,
                src_order=src_order,
            )

        n_threads = resolve_threads(self.threads)
        if (
            n_threads > 1
            and len(tasks) > 1
            and _score_matrix_impl is not _score_matrix_py
        ):
            # LPT scheduling (largest chromosome pairs first) avoids straggler
            # tails while scattering back into the exact (chr1, chr2) order.
            order = sorted(
                range(len(tasks)),
                key=lambda i: tasks[i][3] - tasks[i][2],
                reverse=True,
            )
            ordered_results: list[CollRes | None] = [None] * len(tasks)
            workers = min(n_threads, len(tasks))
            with ThreadPoolExecutor(max_workers=workers) as pool:
                futures = [
                    (orig_idx, pool.submit(_run_task, tasks[orig_idx]))
                    for orig_idx in order
                ]
                for orig_idx, fut in futures:
                    ordered_results[orig_idx] = fut.result()
            self.resls = [res for res in ordered_results if res is not None]
        else:
            self.resls = [_run_task(task) for task in tasks]

        if self.fdr_method != "none":
            self._apply_fdr()

    def _apply_fdr(self) -> int:
        """Multiple-testing correction across every (chr1, chr2) block.

        All extracted block p-values of the comparison form one family
        (BH step-up or Bonferroni); blocks whose adjusted p (q) exceeds
        ``pvalue_min`` — the q_min once FDR is enabled — are removed
        from the results, and chromosome-pair results left without any
        block are dropped. While FDR is enabled the extraction runs with
        the p-gate wide open (all blocks kept) so the family is the
        complete set of tests: pre-filtering by p first would shrink K
        and make BH more permissive than the full-family correction.
        Returns the number of dropped blocks.
        """
        entries = [
            (res_idx, i, max(0.0, float(res.pvaluels[i])))
            for res_idx, res in enumerate(self.resls)
            for i in range(len(res))
        ]
        if not entries:
            return 0
        if self.fdr_method == "bh":
            qvals = _bh_qvalues([e[2] for e in entries])
        else:
            qvals = _bonferroni_qvalues([e[2] for e in entries])

        keep: dict[int, list[int]] = {}
        dropped = 0
        for (res_idx, i, _p), q in zip(entries, qvals, strict=True):
            if q <= self.pvalue_min:
                keep.setdefault(res_idx, []).append(i)
            else:
                dropped += 1
        survivors = []
        for res_idx, res in enumerate(self.resls):
            res.retain(keep.get(res_idx, []))
            if len(res):
                survivors.append(res)
        dropped_res = len(self.resls) - len(survivors)
        self.resls = survivors
        logger.info(
            "FDR (%s, q <= %s): kept %d of %d blocks (%d chr-pairs lost all blocks).",
            self.fdr_method,
            self.pvalue_min,
            len(entries) - dropped,
            len(entries),
            dropped_res,
        )
        return dropped

    def _process_slice(
        self,
        chr_tuple: tuple[Hashable, Hashable],
        start: int,
        end: int,
        pvalue_gate: float | None = None,
        src_order: NDArray[np.int32] | None = None,
    ) -> CollRes:
        loc1 = self.loc1[start:end]
        loc2 = self.loc2[start:end]
        gradings = self.gradings[start:end]
        score1, usedtimes1, parent1 = self._score_matrix(
            loc1, loc2, gradings, "forward"
        )
        score2, usedtimes2, parent2 = self._score_matrix(
            loc1, loc2, gradings, "backward"
        )
        return self._max_path(
            loc1,
            loc2,
            score1,
            score2,
            usedtimes1,
            usedtimes2,
            parent1,
            parent2,
            chr_tuple[0],
            chr_tuple[1],
            pvalue_gate=pvalue_gate,
            src_order=src_order,
        )

    def _process(
        self,
        chr_tuple: tuple[Hashable, Hashable],
        index: NDArray[np.uint32],
        pvalue_gate: float | None = None,
        src_order: NDArray[np.int32] | None = None,
    ) -> CollRes:
        # Forward and Backward scan.
        score1, usedtimes1, parent1 = self._score_matrix(
            self.loc1[index], self.loc2[index], self.gradings[index], "forward"
        )
        score2, usedtimes2, parent2 = self._score_matrix(
            self.loc1[index], self.loc2[index], self.gradings[index], "backward"
        )

        # Collect result.
        res = self._max_path(
            self.loc1[index],
            self.loc2[index],
            score1,
            score2,
            usedtimes1,
            usedtimes2,
            parent1,
            parent2,
            chr_tuple[0],
            chr_tuple[1],
            pvalue_gate=pvalue_gate,
            src_order=src_order,
        )
        return res

    def _score_matrix(
        self,
        loc1: NDArray[np.int32],
        loc2: NDArray[np.int32],
        grading: NDArray[np.float32],
        direction: Literal["forward", "backward"],
    ) -> tuple[NDArray[np.float32], NDArray[np.int32], NDArray[np.int32]]:
        """
        Build the parent (backpointer) sequence.

        The ``loc1``/``loc2`` arrays must carry the row order of
        `points.sort_values(by=['loc1', 'loc2'], kind='mergesort')` on the
        hit frame, whatever you select `forward` or `backward`.
        """
        return _score_matrix_impl(
            loc1, loc2, grading, direction, self.mg[0], self.mg[1], self.gap_penalty
        )

    @staticmethod
    def _backtrack(parent: NDArray[np.int32], end: int) -> NDArray[np.int32]:
        """Return path positions from start->end ( [start, end] )."""
        return _backtrack_impl(parent, end)

    def _max_path(
        self,
        loc1: NDArray[np.int32],
        loc2: NDArray[np.int32],
        score1: NDArray[np.float32],
        score2: NDArray[np.float32],
        usedtimes1: NDArray[np.int32],
        usedtimes2: NDArray[np.int32],
        parent1: NDArray[np.int32],
        parent2: NDArray[np.int32],
        chr1: Hashable,
        chr2: Hashable,
        pvalue_gate: float | None = None,
        src_order: NDArray[np.int32] | None = None,
    ):
        # Block extraction lives in the numeric core (``_max_path_impl``):
        # the compiled ``_powercoll.max_path`` when available, otherwise the
        # pure-Python reference ``_max_path_py``.  Both mutate the used
        # arrays in place and return the accepted blocks in extraction
        # order.
        res = CollRes(chr1, chr2)
        for l1, l2, pvalue, score, direct, dense1, dense2 in _max_path_impl(
            loc1,
            loc2,
            score1,
            score2,
            usedtimes1,
            usedtimes2,
            parent1,
            parent2,
            self.over_gap,
            self.grading[0],
            self.pvalue_min if pvalue_gate is None else pvalue_gate,
            True,  # reference semantics; the twin path is retired
            self.coverage_ratio,
            src_order,
        ):
            res.add_coll(l1, l2, pvalue, score, direct, dense1, dense2)
        return res

    def _p_value_calc(self, m, n, n1, l1, l2, score) -> float:
        return (
            (1 - score / m / self.grading[0])
            * (n1 - m + 1)
            / n
            * (l1 - m + 1)
            * (l2 - m + 1)
            / l1
            / l2
        )

    def coverage_report(self) -> PolarsDF:
        """Collinear gene coverage per molecule and genome (C1).

        For both sides of the comparison, count per chromosome (or
        scaffold — the engines place no wholeness requirement on the
        molecules, so fragmented assemblies are valid input whose block
        fragmentation this report quantifies) how many bed genes carry at
        least one block anchor, plus an ``ALL`` summary row per genome.
        The collinear fraction is an assembly-quality side metric: broken
        scaffolds split long blocks below the ``over_gap`` anchor minimum
        and the fraction drops accordingly. Requires :meth:`run` first.
        """
        rows: list[tuple[str, str, int, int, float]] = []
        for label, bed, chr_col, loc_col, side in (
            ("genome1", self.bed1, "chr1", "loc1", 0),
            ("genome2", self.bed2, "chr2", "loc2", 1),
        ):
            anchored: dict[str, set[int]] = {}
            for res in self.resls:
                chr_name = res.chr1 if side == 0 else res.chr2
                bucket = anchored.setdefault(chr_name, set())
                for locs in res.loc1ls if side == 0 else res.loc2ls:
                    bucket.update(int(v) for v in locs)
            locs_by_chr: dict[str, list[int]] = {}
            for chr_v, loc_v in zip(bed[chr_col].to_list(), bed[loc_col].to_list()):
                locs_by_chr.setdefault(str(chr_v), []).append(int(loc_v))
            total_all = 0
            anchored_all = 0
            for chr_v, locs in locs_by_chr.items():
                hits = anchored.get(chr_v, set())
                n_anchored = sum(1 for v in locs if v in hits)
                total_all += len(locs)
                anchored_all += n_anchored
                rows.append(
                    (label, chr_v, len(locs), n_anchored, n_anchored / len(locs))
                )
            rows.append(
                (
                    label,
                    "ALL",
                    total_all,
                    anchored_all,
                    anchored_all / total_all if total_all else 0.0,
                )
            )
        return pl.DataFrame(
            rows,
            schema=[
                ("genome", pl.String),
                ("chr", pl.String),
                ("genes_total", pl.Int64),
                ("genes_anchored", pl.Int64),
                ("collinear_fraction", pl.Float64),
            ],
            orient="row",
        )

    def depth_report(self) -> PolarsDF:
        """Block-depth distribution of anchored genes (E1; MCScanX).

        For both sides, count for every gene how many blocks carry at
        least one of its anchors, then aggregate per molecule into
        depth levels: ``depth`` 0 rows count the unanchored genes
        (which the coverage report reports as its complement), levels
        >= 1 the anchored ones. A genome whose blocks stack on the
        same loci shows high depths — the MCScanX duplication-depth
        statistic. Requires :meth:`run` first.
        """
        rows: list[tuple[str, str, int, int]] = []
        for label, bed, chr_col, loc_col, side in (
            ("genome1", self.bed1, "chr1", "loc1", 0),
            ("genome2", self.bed2, "chr2", "loc2", 1),
        ):
            depth_by_loc: dict[tuple[str, int], int] = {}
            for res in self.resls:
                chr_name = res.chr1 if side == 0 else res.chr2
                for locs in res.loc1ls if side == 0 else res.loc2ls:
                    for v in locs:
                        key = (chr_name, int(v))
                        depth_by_loc[key] = depth_by_loc.get(key, 0) + 1
            locs_by_chr: dict[str, list[int]] = {}
            for chr_v, loc_v in zip(bed[chr_col].to_list(), bed[loc_col].to_list()):
                locs_by_chr.setdefault(str(chr_v), []).append(int(loc_v))
            per_genome: dict[int, int] = {}
            for chr_v, locs in sorted(locs_by_chr.items()):
                counts: dict[int, int] = {}
                for v in locs:
                    d = depth_by_loc.get((chr_v, v), 0)
                    counts[d] = counts.get(d, 0) + 1
                    per_genome[d] = per_genome.get(d, 0) + 1
                for d in sorted(counts):
                    rows.append((label, chr_v, d, counts[d]))
            for d in sorted(per_genome):
                rows.append((label, "ALL", d, per_genome[d]))
        return pl.DataFrame(
            rows,
            schema=[
                ("genome", pl.String),
                ("chr", pl.String),
                ("depth", pl.Int64),
                ("genes", pl.Int64),
            ],
            orient="row",
        )

    def gfa_export(self) -> str:
        """Pangenome-graph skeleton from the blocks (E3).

        GFA 1.0 text. Every bed gene becomes a segment (``S`` line,
        no sequence) and every molecule an ordered path (``P`` line).
        Cross-genome mode merges block-paired homologs into one shared
        segment per connected component (union-find over the anchor
        pairs, the lexicographically smallest member as the segment
        name), so the two paths reference the same segment at conserved
        loci — the shape minigraph-style pangenome workflows refine.
        Self mode keeps every gene a private segment: within-genome
        anchors are paralogy, not the same locus. Requires :meth:`run`
        first.
        """
        from pancake.coll.transposed import covered_pairs

        self_mode = self.bed1.equals(self.bed2)
        members: dict[str, str] = {}
        if not self_mode:
            parent = covered_pairs(self)
            group: dict[str, str] = {}

            def find(g: str) -> str:
                while group.get(g, g) != g:
                    group[g] = group.get(group[g], group[g])
                    g = group[g]
                return g

            for a, b in parent:
                group.setdefault(a, a)
                group.setdefault(b, b)
                ra, rb = find(a), find(b)
                if ra != rb:
                    group[max(ra, rb)] = min(ra, rb)
            for gene in {g for pair in parent for g in pair}:
                members[gene] = find(gene)

        def segment(gene: str) -> str:
            return members.get(gene, gene)

        lines = ["H\tVN:Z:1.0"]
        seen: set[str] = set()
        paths: list[str] = []
        for chr_col, gene_col, loc_col in (
            ("chr1", "gene1", "loc1"),
            ("chr2", "gene2", "loc2"),
        ):
            bed = self.bed1 if chr_col == "chr1" else self.bed2
            by_chr: dict[str, list[tuple[int, str]]] = {}
            for chr_v, gene_v, loc_v in zip(
                bed[chr_col].to_list(), bed[gene_col].to_list(), bed[loc_col].to_list()
            ):
                by_chr.setdefault(str(chr_v), []).append((int(loc_v), str(gene_v)))
            for chr_v in sorted(by_chr):
                ordered = [g for _, g in sorted(by_chr[chr_v])]
                segs = []
                for gene in ordered:
                    seg = segment(gene)
                    if seg not in seen:
                        seen.add(seg)
                    segs.append(f"{seg}+")
                paths.append(f"P\t{chr_v}\t{','.join(segs)}*")
        for seg in sorted(seen):
            lines.append(f"S\t{seg}\t*")
        lines.extend(paths)
        return "\n".join(lines) + "\n"

    def export(self, base_name: str, out_folder: str | Path = ".") -> None:
        # Target format:
        # Alignment 1: score=100 pvalue=0.03 N=3 1&1 minus
        # s1g1 1 s2g1 1 1
        # s1g2 2 s2g2 2 -1
        # s1g3 3 s2g3 3 1
        collfile_path = Path(out_folder) / f"{base_name}.coll"
        blockinfo_path = Path(out_folder) / f"{base_name}.blockinfo"
        logger.info(
            "Writing result files to %s and %s", collfile_path, blockinfo_path
        )

        # block_counter
        counter = 1

        # One lookup pass over each bed frame replaces the per-block
        # chromosome filters and inner joins. Index values are row lists
        # in bed order, so a loc shared by several bed rows (possible with
        # position="end") expands to the same cross product the joins
        # emitted instead of collapsing to a single row.
        index1 = _bed_lookup_index(self.bed1, "chr1", "gene1", "strand1", "loc1")
        index2 = _bed_lookup_index(self.bed2, "chr2", "gene2", "strand2", "loc2")

        # Blockinfo statistics computed once over the graded blast frame:
        # per-pair dot-colour homology scores (homo1..homo5) keyed by
        # (loc1, loc2). The tandem gene set was collected in run() before
        # the contraction pass removed the evidence.
        homo_index = homo_score_index(self.blast)
        tandem_genes = self._tandem_genes

        # Start!
        fout = open(collfile_path, "w")
        binfo = open(blockinfo_path, "w")

        binfo.write("\t".join(BLOCKINFO_COLUMNS) + "\n")
        for collres in self.resls:
            chr1, chr2 = collres.chr1, collres.chr2
            bed1_chr = index1.get(chr1, {})
            bed2_chr = index2.get(chr2, {})
            for i in range(len(collres)):
                # Get block.
                loc1, loc2, pvalue, score, direct, dense1, dense2 = collres.get_coll(i)
                # The reference row order (ascending loc, sun's
                # convention) is always used; the twin's MCScanX-style
                # reversed-row export retired with the twin semantics.

                # A self-comparison's trivial identity block (every gene
                # pairing with itself on the same chromosome) carries no
                # information and is skipped. An explicit True skips by
                # chromosome-name equality, as the CLI passes for true
                # self runs. The legacy None heuristic additionally
                # requires every anchor row to pair equal gene orders —
                # neither test alone is safe for cross-genome comparisons
                # over identically named chromosomes or coinciding gene
                # orders.
                if self.skip_identity_blocks is not False:
                    if collres.chr1 == collres.chr2 and (
                        self.skip_identity_blocks is True
                        or not (loc1 != loc2).all()
                    ):
                        continue

                n = len(loc1)

                # Write bkinfo. Integral scores are written bare —
                # sun/wgdi style, so cross-engine text diffs compare
                # clean (fractional scores from --continuous-scoring
                # keep their float repr).
                score_text = (
                    str(int(score))
                    if score == score and float(score).is_integer()
                    else f"{score}"
                )
                fout.write(
                    f"# Alignment {counter}: score={score_text} pvalue={pvalue:.4f} N={n} {chr1}&{chr2} {direct}\n"
                )

                # get position in bp:
                loc1startbase = _single_bed_row(
                    bed1_chr.get(int(loc1[0])), int(loc1[0])
                )[2]
                loc1endbase = _single_bed_row(
                    bed1_chr.get(int(loc1[-1])), int(loc1[-1])
                )[3]
                loc2startbase = _single_bed_row(
                    bed2_chr.get(int(loc2[0])), int(loc2[0])
                )[2]
                loc2endbase = _single_bed_row(
                    bed2_chr.get(int(loc2[-1])), int(loc2[-1])
                )[3]

                # Per-block homology scores: the mean dot-colour value of
                # the block's anchor pairs for multiple = 1..5 (red = 1,
                # blue = 0, gray = -1).
                homo_values = [
                    homo_index[key]
                    for key in zip(loc1.tolist(), loc2.tolist())
                    if key in homo_index
                ]
                homo_means = (
                    [sum(v[m] for v in homo_values) / len(homo_values) for m in range(5)]
                    if homo_values
                    else [float("nan")] * 5
                )

                # Write bk rows: every (bed1 row, bed2 row) pair matching
                # the anchor's locs — the inner joins' output, in their
                # order (anchor order outermost, then bed row order). The
                # block's anchor genes are collected on the way for the
                # tandem ratio.
                block_genes: list[str] = []
                for l1, l2 in zip(loc1, loc2):
                    rows1 = bed1_chr.get(int(l1))
                    if not rows1:
                        continue
                    rows2 = bed2_chr.get(int(l2))
                    if not rows2:
                        continue
                    for gene1, strand1, _, _ in rows1:
                        block_genes.append(gene1)
                        for gene2, strand2, _, _ in rows2:
                            direction = abs(strand1 + strand2) - 1
                            fout.write(f"{gene1}\t{l1}\t{gene2}\t{l2}\t{direction}\n")
                    block_genes.extend(gene2 for gene2, _, _, _ in rows2)

                if tandem_genes is None:
                    tandem_ratio = "nan"
                else:
                    tandem_ratio = "{:.4f}".format(
                        sum(g in tandem_genes for g in block_genes) / len(block_genes)
                    )

                # Write blockinfo.
                binfo.write(
                    f"{counter}\t{chr1}\t{chr2}\t{direct}\t{score}\t{pvalue:.4f}"
                    f"\t{dense1:.2f}\t{dense2:.2f}"
                    f"\t{n}\t{loc1[0]}\t{loc1[-1]}\t{loc2[0]}\t{loc2[-1]}"
                    f"\t{loc1startbase}\t{loc1endbase}\t{loc2startbase}\t{loc2endbase}"
                    + "".join(f"\t{h:.4f}" for h in homo_means)
                    + f"\t{tandem_ratio}\n"
                )

                counter += 1
        fout.close()
        binfo.close()
