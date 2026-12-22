# cython: language_level=3
"""Cython-accelerated numeric core for the powercoll collinearity engine.

The public API and semantics are required to match the pure-Python
reference implementations in ``powercoll.py`` (``_score_matrix_py`` and
``_backtrack_py``). Following NumPy scalar promotion in the reference,
all score accumulation and comparisons happen in C double, and values
are rounded to float32 only when stored into the score array.
"""

from libc.stdint cimport int32_t

import numpy as np


cdef int _searchsorted_left(
    const int32_t *data, Py_ssize_t n, long long key
) noexcept nogil:
    """First index with data[idx] >= key (NumPy searchsorted, side='left')."""
    cdef Py_ssize_t lo = 0, hi = n, mid
    while lo < hi:
        mid = lo + ((hi - lo) >> 1)
        if <long long>data[mid] < key:
            lo = mid + 1
        else:
            hi = mid
    return lo


cdef void _score_matrix_core(
    const int32_t *loc1,
    const int32_t *loc2,
    const float *grading,
    float *scorels,
    int32_t *used,
    int32_t *parent,
    Py_ssize_t n,
    bint forward,
    long long mg0,
    long long mg1,
    double gap_penalty,
) noexcept nogil:
    cdef Py_ssize_t i, j, left, right
    cdef long long row, col, row_i_old, gap, dcol, l1, l2
    cdef double score, cand
    if forward:
        # i = start point.
        for i in range(n):
            row = loc1[i]
            col = loc2[i]
            left = _searchsorted_left(loc1, n, row + 1)
            right = _searchsorted_left(loc1, n, row + mg0)
            row_i_old, gap = row, mg1

            for j in range(left, right):
                # add constraint of loc2 window range
                l2 = loc2[j]
                if l2 <= col or l2 >= col + mg1:
                    continue

                l1 = loc1[j]
                if (l2 - col) > gap and l1 > row_i_old:
                    break

                score = grading[j] + (l1 - row + l2 - col) * gap_penalty
                if score <= 0.0:
                    continue

                cand = scorels[i] + score
                if scorels[j] < cand:
                    scorels[j] = <float>cand
                    parent[j] = <int32_t>i
                    used[i] += 1
                    used[j] += 1
                    dcol = l2 - col
                    if dcol < gap:
                        gap = dcol
                    row_i_old = l1
    else:
        for i in range(n - 1, -1, -1):
            row = loc1[i]
            col = loc2[i]
            left = _searchsorted_left(loc1, n, row - mg0 + 1)
            right = _searchsorted_left(loc1, n, row)
            row_i_old, gap = row, mg1

            for j in range(left, right):
                l2 = loc2[j]
                if l2 <= col or l2 >= col + mg1:
                    continue

                l1 = loc1[j]
                if (l2 - col) > gap and l1 < row_i_old:
                    break

                score = grading[j] + (row - l1 + l2 - col) * gap_penalty
                if score <= 0.0:
                    continue

                cand = scorels[i] + score
                if scorels[j] < cand:
                    scorels[j] = <float>cand
                    parent[j] = <int32_t>i
                    used[i] += 1
                    used[j] += 1
                    dcol = l2 - col
                    if dcol < gap:
                        gap = dcol
                    row_i_old = l1


cdef int _chain_length(
    const int32_t *parent,
    Py_ssize_t n,
    long long start,
    Py_ssize_t *count,
) noexcept nogil:
    """Count the parent chain; -1 when a link falls outside the array."""
    cdef long long cur = start
    cdef Py_ssize_t idx, c = 0
    while cur != -1:
        idx = <Py_ssize_t>cur
        if idx < 0:
            idx += n
        if idx < 0 or idx >= n:
            return -1
        c += 1
        cur = parent[idx]
    count[0] = c
    return 0


cdef int _collect_filtered_path(
    const int32_t *parent,
    const int32_t *used,
    Py_ssize_t n,
    long long start,
    int32_t *out,
    Py_ssize_t *count,
    Py_ssize_t *full_count,
) noexcept nogil:
    """Backtrack from ``start``, keeping links with ``used == 1``.

    ``out`` receives the raw chain values that pass the filter in
    start->end order (mirrors ``_backtrack`` followed by
    ``path[used[path] == 1]``). ``count`` receives the filtered length,
    ``full_count`` the unfiltered chain length (the reference engine's
    ``over_length``). -1 when a link falls outside the array.
    """
    cdef long long cur = start
    cdef Py_ssize_t idx, c = 0, k, f = 0
    while cur != -1:
        idx = <Py_ssize_t>cur
        if idx < 0:
            idx += n
        if idx < 0 or idx >= n:
            return -1
        f += 1
        if used[idx] == 1:
            c += 1
        cur = parent[idx]
    count[0] = c
    full_count[0] = f
    k = c - 1
    cur = start
    while cur != -1:
        idx = <Py_ssize_t>cur
        if idx < 0:
            idx += n
        if used[idx] == 1:
            out[k] = <int32_t>cur
            k -= 1
        cur = parent[idx]
    return 0


cdef void _max_path_iteration(
    const int32_t *loc1,
    const int32_t *loc2,
    const float *score1,
    const float *score2,
    const int32_t *used1,
    const int32_t *used2,
    Py_ssize_t n,
    long long *c1,
    float *max1,
    long long *arg1,
    long long *c2,
    float *max2,
    long long *arg2,
) noexcept nogil:
    """One fused candidate scan per direction.

    Replaces ``flatnonzero(used > 0)`` + ``max()`` + ``argmax()`` with a
    single pass: counts, the max score, and the leftmost argmax for
    direction 1 / the rightmost argmax for direction 2 (the exact
    tie-breaking of ``np.argmax`` and of the reversed backward scan).
    """
    cdef Py_ssize_t i
    cdef bint have1 = False, have2 = False
    cdef float v
    c1[0] = 0
    c2[0] = 0
    for i in range(n):
        if used1[i] > 0:
            c1[0] += 1
            v = score1[i]
            if not have1 or v > max1[0]:
                max1[0] = v
                arg1[0] = i
                have1 = True
        if used2[i] > 0:
            c2[0] += 1
            v = score2[i]
            if not have2 or v >= max2[0]:
                max2[0] = v
                arg2[0] = i
                have2 = True


cdef void _chain_fill(
    const int32_t *parent,
    Py_ssize_t n,
    long long start,
    int32_t *out,
    Py_ssize_t count,
) noexcept nogil:
    """Write the chain into ``out`` in start->end order (raw values)."""
    cdef long long cur = start
    cdef Py_ssize_t idx, k = count - 1
    while cur != -1:
        idx = <Py_ssize_t>cur
        if idx < 0:
            idx += n
        out[k] = <int32_t>cur
        k -= 1
        cur = parent[idx]


def _as_1d(arr, dtype, name):
    arr = np.asarray(arr)
    if arr.dtype != dtype:
        raise TypeError(
            f"{name} must have dtype {np.dtype(dtype).name}, got {arr.dtype}"
        )
    if arr.ndim != 1:
        raise ValueError(f"{name} must be a one-dimensional array")
    if not arr.flags.c_contiguous:
        arr = np.ascontiguousarray(arr)
    return arr


def score_matrix(loc1, loc2, grading, direction, mg0, mg1, gap_penalty):
    """Build the score/parent/used arrays for one chromosome pair.

    Bit-identical port of ``powercoll._score_matrix_py``; see there for
    the full contract (inputs sorted ascending by loc1 then loc2).
    Returns ``(scorels, used, parent)`` as new arrays.
    """
    a1 = _as_1d(loc1, np.int32, "loc1")
    a2 = _as_1d(loc2, np.int32, "loc2")
    gr = _as_1d(grading, np.float32, "grading")
    cdef Py_ssize_t n = a1.shape[0]
    if a2.shape[0] != n or gr.shape[0] != n:
        raise ValueError("loc1, loc2 and grading must have the same length")

    scorels = gr.copy()
    used = np.zeros(n, dtype=np.int32)
    parent = np.full(n, -1, dtype=np.int32)
    if n == 0:
        return scorels, used, parent

    cdef int32_t[::1] b1 = a1
    cdef int32_t[::1] b2 = a2
    cdef float[::1] bgr = gr
    cdef float[::1] bsc = scorels
    cdef int32_t[::1] bus = used
    cdef int32_t[::1] bpa = parent
    cdef bint fwd = direction == "forward"
    cdef long long m0 = mg0
    cdef long long m1 = mg1
    cdef double gp = gap_penalty

    with nogil:
        _score_matrix_core(
            &b1[0], &b2[0], &bgr[0], &bsc[0], &bus[0], &bpa[0],
            n, fwd, m0, m1, gp,
        )
    return scorels, used, parent


def backtrack(parent, end):
    """Return path positions from start->end ( [start, end] )."""
    pa = _as_1d(parent, np.int32, "parent")
    cdef Py_ssize_t n = pa.shape[0]
    cdef long long start = end
    if start == -1:
        # matches the reference: an empty walk never touches parent
        return np.empty(0, dtype=np.int32)
    if n == 0:
        raise IndexError(f"index {start} is out of bounds for axis 0 with size 0")
    cdef int32_t[::1] bpa = pa
    cdef Py_ssize_t count = 0
    with nogil:
        rc = _chain_length(&bpa[0], n, start, &count)
    if rc != 0:
        raise IndexError(f"index {start} is out of bounds for axis 0 with size {n}")
    out = np.empty(count, dtype=np.int32)
    cdef int32_t[::1] bout = out
    with nogil:
        _chain_fill(&bpa[0], n, start, &bout[0], count)
    return out


def max_path(
    loc1,
    loc2,
    score1,
    score2,
    used1,
    used2,
    parent1,
    parent2,
    over_gap,
    grading0,
    pvalue_min,
    reference=False,
    coverage_ratio=0.9,
    src_order=None,
):
    """Extract accepted collinear blocks from the scored chains.

    Bit-identical port of ``powercoll._max_path_py``; see there for the
    full contract. Mutates ``used1``/``used2`` in place like the
    reference. Returns a list of
    ``(l1, l2, pvalue, score, direction, dense1, dense2)`` where ``l1``/
    ``l2`` are int32 arrays, ``pvalue``/``dense1``/``dense2`` Python
    floats, ``score`` a numpy float32 scalar, and ``direction`` is
    ``"plus"`` or ``"minus"``.

    ``reference`` selects the engine semantics: ``False`` (WGDI-twin
    default) keeps the twin loop — one greedy pass over both directions,
    index-span clearing, and the p-value heuristic over the merged
    point-row index span with the float32-promoted chain, unrounded,
    accepted when ``p < pvalue_min``; ``True`` (power3) aligns the
    extraction with the reference engine — sequential forward/backward
    passes over per-direction candidate sets, per-anchor consumption,
    the coverage gate, ascending-loc row order, and the p-value
    heuristic over the loc-space bounding box of the whole graded point
    set, in float64, rounded to four decimals, clamped at zero and
    accepted when ``p <= pvalue_min``.
    """
    a1 = _as_1d(loc1, np.int32, "loc1")
    a2 = _as_1d(loc2, np.int32, "loc2")
    s1 = _as_1d(score1, np.float32, "score1")
    s2 = _as_1d(score2, np.float32, "score2")
    u1 = _as_1d(used1, np.int32, "used1")
    u2 = _as_1d(used2, np.int32, "used2")
    p1 = _as_1d(parent1, np.int32, "parent1")
    p2 = _as_1d(parent2, np.int32, "parent2")
    cdef Py_ssize_t n = a1.shape[0]
    names = ("loc2", "score1", "score2", "used1", "used2", "parent1", "parent2")
    for other, name in zip((a2, s1, s2, u1, u2, p1, p2), names):
        if other.shape[0] != n:
            raise ValueError(f"loc1 and {name} must have the same length")

    # use this to calculate p_value
    times = np.ones(n, dtype=np.int32)
    # per-iteration filtered-path scratch (chains are shorter than n)
    scratch = np.empty(n if n > 0 else 1, dtype=np.int32)

    cdef int32_t[::1] b1 = a1
    cdef int32_t[::1] b2 = a2
    cdef float[::1] bs1 = s1
    cdef float[::1] bs2 = s2
    cdef int32_t[::1] bu1 = u1
    cdef int32_t[::1] bu2 = u2
    cdef int32_t[::1] bp1 = p1
    cdef int32_t[::1] bp2 = p2
    cdef int32_t[::1] bt = times
    cdef int32_t[::1] bsc = scratch

    cdef long long og = over_gap
    cdef long long g0 = grading0
    cdef bint ref = reference
    cdef double cov_ratio = coverage_ratio
    cdef long long c1 = 0, c2 = 0, arg1 = 0, arg2 = 0, end = 0
    cdef float max1 = 0.0, max2 = 0.0, cmax = 0.0
    cdef float tf
    cdef bint fwd, accept
    cdef Py_ssize_t m, k, pmin, pmax, full_len, key_row
    cdef long long key_l1, key_l2
    cdef long long over_length = 0
    cdef Py_ssize_t pass_i, ptr = 0
    cdef int32_t[::1] bav
    cdef int32_t[::1] bpar
    cdef object order_arr, used_arr, score_arr, base_arr, rev_arr
    cdef long long l1min, l1max, l2min, l2max, n1, nbox, L1, L2
    cdef double pv, d1, d2, coverage = 0.0
    cdef int rc
    cdef const int32_t *cparent
    cdef int32_t *cused
    cdef int32_t[::1] bbl1
    cdef int32_t[::1] bbl2
    cdef float[::1] bscore
    cdef Py_ssize_t[::1] border
    cdef Py_ssize_t n_order, remaining
    cdef list blocks = []

    # use this to exclude points picked
    with nogil:
        for k in range(n):
            if bu1[k] > 0:
                bu1[k] = 1
            if bu2[k] > 0:
                bu2[k] = 1

    if ref:
        # Reference-engine extraction (power3 / sun semantics): all
        # forward chains, then all backward ones; per-direction
        # candidate sets; per-anchor consumption; coverage gate. The
        # candidate iteration order replicates the reference's
        # score-descending frame (pandas nargsort tie order).
        for pass_i in range(2):
            fwd = pass_i == 0
            bav = bu1 if fwd else bu2
            bpar = bp1 if fwd else bp2
            bscore = bs1 if fwd else bs2
            used_arr = u1 if fwd else u2
            score_arr = s1 if fwd else s2
            if src_order is not None:
                cand0 = np.asarray(src_order, dtype=np.intp)
            else:
                cand0 = np.arange(n)
            base_arr = cand0[used_arr[cand0] > 0]
            if len(base_arr):
                rev_arr = score_arr[base_arr][::-1]
                order_arr = base_arr[
                    (len(base_arr) - 1) - np.argsort(rev_arr, kind="quicksort")[::-1]
                ]
            else:
                order_arr = base_arr
            border = np.ascontiguousarray(order_arr, dtype=np.intp)
            n_order = border.shape[0]
            ptr = 0
            remaining = n_order
            with nogil:
                while True:
                    if not (over_length >= og or remaining >= og):
                        break
                    while ptr < n_order and bav[border[ptr]] == 0:
                        ptr += 1
                    if ptr >= n_order:
                        break
                    end = border[ptr]
                    cmax = bscore[end]

                    rc = _collect_filtered_path(
                        &bpar[0], &bav[0], n, end, &bsc[0], &m, &full_len
                    )
                    if rc != 0:
                        with gil:
                            raise IndexError(
                                f"index {end} is out of bounds for axis 0 with size {n}"
                            )
                    over_length = full_len

                    # length + coverage gate (on the full backtracked chain)
                    if not (
                        full_len >= og and <double>m / <double>full_len > cov_ratio
                    ):
                        bav[end] = 0
                        remaining -= 1
                        ptr += 1
                        continue

                    # bounding-box of the filtered path
                    l1min = l1max = b1[bsc[0]]
                    l2min = l2max = b2[bsc[0]]
                    for k in range(1, m):
                        if b1[bsc[k]] < l1min:
                            l1min = b1[bsc[k]]
                        elif b1[bsc[k]] > l1max:
                            l1max = b1[bsc[k]]
                        if b2[bsc[k]] < l2min:
                            l2min = b2[bsc[k]]
                        elif b2[bsc[k]] > l2max:
                            l2max = b2[bsc[k]]
                    L1 = l1max - l1min + 1
                    L2 = l2max - l2min + 1

                    # p-value statistics over the loc-space box of the
                    # whole graded point set (the wgdi reference
                    # formula); n1 reads `times` before this block's
                    # update
                    n1 = 0
                    nbox = 0
                    for k in range(n):
                        if (
                            b1[k] >= l1min
                            and b1[k] <= l1max
                            and b2[k] >= l2min
                            and b2[k] <= l2max
                        ):
                            n1 += bt[k]
                            nbox += 1
                    for k in range(n):
                        if (
                            b1[k] >= l1min
                            and b1[k] <= l1max
                            and b2[k] >= l2min
                            and b2[k] <= l2max
                        ):
                            bt[k] += 1

                    # p-value in float64 like the reference engine
                    pv = 1.0 - <double>cmax / <double>m / <double>g0
                    pv = pv * <double>(n1 - <long long>m + 1)
                    pv = pv / <double>nbox
                    pv = pv * <double>(L1 - <long long>m + 1)
                    pv = pv * <double>(L2 - <long long>m + 1)
                    pv = pv / <double>L1
                    pv = pv / <double>L2

                    # consume the block's rows (accepted or not)
                    for k in range(m):
                        bav[bsc[k]] = 0

                    # sort the block rows by (loc1, loc2) ascending,
                    # like the reference's path.sort_values(loc1)
                    for k in range(1, m):
                        key_row = bsc[k]
                        key_l1 = b1[key_row]
                        key_l2 = b2[key_row]
                        pmin = k - 1
                        while pmin >= 0 and (
                            b1[bsc[pmin]] > key_l1
                            or (b1[bsc[pmin]] == key_l1 and b2[bsc[pmin]] > key_l2)
                        ):
                            bsc[pmin + 1] = bsc[pmin]
                            pmin -= 1
                        bsc[pmin + 1] = key_row

                    d1 = <double>m / <double>L1
                    d2 = <double>m / <double>L2
                    remaining -= m
                    ptr += 1

                    # rounded to four decimals and clamped at zero, accepted
                    # when p <= pvalue_min (the block's rows are consumed
                    # either way, like the reference)
                    with gil:
                        pv_out = max(0.0, round(float(pv), 4))
                        if pv_out <= pvalue_min:
                            bl1 = np.empty(m, dtype=np.int32)
                            bl2 = np.empty(m, dtype=np.int32)
                            bbl1 = bl1
                            bbl2 = bl2
                            for k in range(m):
                                bbl1[k] = b1[bsc[k]]
                                bbl2[k] = b2[bsc[k]]
                            blocks.append(
                                (
                                    bl1,
                                    bl2,
                                    pv_out,
                                    np.float32(cmax),
                                    "plus" if fwd else "minus",
                                    d1,
                                    d2,
                                )
                            )
        return blocks

    while True:
        if n > 0:
            with nogil:
                _max_path_iteration(
                    &b1[0], &b2[0], &bs1[0], &bs2[0], &bu1[0], &bu2[0], n,
                    &c1, &max1, &arg1, &c2, &max2, &arg2,
                )
        if c1 < og and c2 < og:
            break
        if c1 == 0:
            fwd = False
        elif c2 == 0:
            fwd = True
        else:
            fwd = max1 > max2
        if (fwd and c1 == 0) or (not fwd and c2 == 0):
            # matches the reference's zero-size array .max() failure
            raise ValueError(
                "zero-size array to reduction operation maximum which has no identity"
            )
        if fwd:
            end = arg1
            cparent = &bp1[0]
            cused = &bu1[0]
            cmax = max1
        else:
            end = arg2
            cparent = &bp2[0]
            cused = &bu2[0]
            cmax = max2

        with nogil:
            rc = _collect_filtered_path(cparent, cused, n, end, &bsc[0], &m, &full_len)
        if rc != 0:
            raise IndexError(f"index {end} is out of bounds for axis 0 with size {n}")

        # If path's too short?
        if m < og:
            with nogil:
                cused[end] = 0
            continue

        with nogil:
            # bounding-box of the filtered path
            pmin = bsc[0]
            pmax = bsc[0]
            l1min = l1max = b1[bsc[0]]
            l2min = l2max = b2[bsc[0]]
            for k in range(1, m):
                if bsc[k] < pmin:
                    pmin = bsc[k]
                elif bsc[k] > pmax:
                    pmax = bsc[k]
                if b1[bsc[k]] < l1min:
                    l1min = b1[bsc[k]]
                elif b1[bsc[k]] > l1max:
                    l1max = b1[bsc[k]]
                if b2[bsc[k]] < l2min:
                    l2min = b2[bsc[k]]
                elif b2[bsc[k]] > l2max:
                    l2max = b2[bsc[k]]
            L1 = l1max - l1min + 1
            L2 = l2max - l2min + 1

            # WGDI-twin: index-span statistics, the float32-promoted
            # chain lifting to double on the int64 term
            n1 = 0
            for k in range(pmin, pmax + 1):
                n1 += bt[k]
            for k in range(pmin, pmax + 1):
                bt[k] += 1
            tf = <float>1.0 - (cmax / <float>m) / <float>g0
            pv = <double>tf
            pv = pv * <double>(n1 - <long long>m + 1)
            pv = pv / <double>(pmax - pmin + 1)
            pv = pv * <double>(L1 - <long long>m + 1)
            pv = pv * <double>(L2 - <long long>m + 1)
            pv = pv / <double>L1
            pv = pv / <double>L2

            # add coverage
            coverage += <double>(pmax - pmin + 1) / <double>n

            # remove used points (and points among that)
            for k in range(pmin, pmax + 1):
                bu1[k] = 0
                bu2[k] = 0

        # WGDI-twin acceptance: unrounded float32-promoted value,
        # exclusive boundary
        pv_out = float(pv)
        accept = pv_out < pvalue_min
        if accept:
            bl1 = np.empty(m, dtype=np.int32)
            bl2 = np.empty(m, dtype=np.int32)
            bbl1 = bl1
            bbl2 = bl2
            with nogil:
                for k in range(m):
                    bbl1[k] = b1[bsc[k]]
                    bbl2[k] = b2[bsc[k]]
            d1 = <double>m / <double>L1
            d2 = <double>m / <double>L2
            blocks.append(
                (
                    bl1,
                    bl2,
                    pv_out,
                    np.float32(cmax),
                    "plus" if fwd else "minus",
                    d1,
                    d2,
                )
            )
    return blocks
