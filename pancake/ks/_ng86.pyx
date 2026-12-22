# cython: language_level=3, boundscheck=False, wraparound=False, cdivision=True
#  Copyright (c) 2026 hyli360
#  PANCAKE is libre-software, licensed under BSD-2
#  SPDX-License-Identifier: BSD-2-Clause
"""Cython-accelerated core for Nei-Gojobori (1986) Ka/Ks estimation.

Provides compiled kernels that are numerically identical to the pure-Python
reference implementations in ``pancake.ks.ng86`` and ``pancake.ks.align``:

- :func:`count_codon_pairs`: fast codon-pair site/difference accumulation over
  any iterable of ``(str | None, str | None)`` pairs.
- :func:`count_equal_cds`: zero-allocation ``nogil`` scan for equal-codon-count
  CDS strings.
- :func:`count_cds_pair`: fused ``nogil`` CDS-to-NG86 kernel handling both
  equal-length and unequal-length (protein NW aligned) CDS pairs.
- :func:`count_cds_batch`: batch ``nogil`` CDS-to-NG86 kernel designed for
  parallel execution across worker threads via ``ThreadPoolExecutor``.
- :func:`needleman_wunsch`: global linear-gap protein alignment matching
  ``pancake.ks.align._needleman_wunsch_py`` tie-breaking.

The genetic-code site and difference tables are loaded once at import from
``pancake.ks.codons`` so there is a single source of truth.
"""

from cpython.tuple cimport PyTuple_CheckExact, PyTuple_GET_ITEM, PyTuple_GET_SIZE
from cpython.unicode cimport (
    PyUnicode_1BYTE_DATA,
    PyUnicode_1BYTE_KIND,
    PyUnicode_Check,
    PyUnicode_FromStringAndSize,
    PyUnicode_GET_LENGTH,
    PyUnicode_KIND,
)
from libc.math cimport isnan
from libc.stdint cimport int8_t, uint8_t
from libc.stdlib cimport free, malloc

from pancake.ks.codons import (
    BLOSUM62_ALPHABET,
    BLOSUM62_GAP_EXTEND,
    BLOSUM62_GAP_OPEN,
    BLOSUM62_MATRIX,
    CODE_STRING,
    NONSYNONYMOUS_DIFFERENCES,
    NONSYNONYMOUS_SITES,
    SYNONYMOUS_DIFFERENCES,
    SYNONYMOUS_SITES,
)

# Base-to-2-bit lookup tables (BASES = "TCAG": T=0, C=1, A=2, G=3, invalid=-1).
cdef int8_t _BASE_UPPER[256]
cdef int8_t _BASE_ANYCASE[256]
cdef uint8_t _AA_TO_B62[256]
cdef double _B62_SCORE[24][24]
cdef double _B62_GAP_OPEN = -11.0
cdef double _B62_GAP_EXTEND = -1.0

# Precomputed 64-entry codon -> amino acid table and 64x64 NG86 pair tables.
cdef uint8_t _CODON_TO_AA[64]
cdef uint8_t _CODON_TO_B62[64]
cdef double _MEAN_SYN_SITES[64][64]
cdef double _MEAN_NON_SITES[64][64]
cdef double _SYN_DIFFS[64][64]
cdef double _NON_DIFFS[64][64]
cdef uint8_t _PAIR_VALID[64][64]


cdef struct _Ng86Counts:
    Py_ssize_t used
    double syn_sites
    double non_sites
    double syn_diffs
    double non_diffs


cdef void _init_tables() except *:
    global _B62_GAP_OPEN, _B62_GAP_EXTEND
    cdef int i, j, x_idx
    cdef double s_i, n_i, s_j, n_j, sd, nd

    _B62_GAP_OPEN = <double>BLOSUM62_GAP_OPEN
    _B62_GAP_EXTEND = <double>BLOSUM62_GAP_EXTEND
    x_idx = BLOSUM62_ALPHABET.index("X")
    for i in range(256):
        _BASE_UPPER[i] = -1
        _BASE_ANYCASE[i] = -1
        _AA_TO_B62[i] = <uint8_t>x_idx

    for i, ch in enumerate(BLOSUM62_ALPHABET):
        _AA_TO_B62[ord(ch)] = <uint8_t>i
        _AA_TO_B62[ord(ch.lower())] = <uint8_t>i
    for i in range(24):
        for j in range(24):
            _B62_SCORE[i][j] = <double>BLOSUM62_MATRIX[i, j]

    _BASE_UPPER[ord("T")] = 0
    _BASE_UPPER[ord("C")] = 1
    _BASE_UPPER[ord("A")] = 2
    _BASE_UPPER[ord("G")] = 3

    _BASE_ANYCASE[ord("T")] = 0
    _BASE_ANYCASE[ord("C")] = 1
    _BASE_ANYCASE[ord("A")] = 2
    _BASE_ANYCASE[ord("G")] = 3
    _BASE_ANYCASE[ord("t")] = 0
    _BASE_ANYCASE[ord("c")] = 1
    _BASE_ANYCASE[ord("a")] = 2
    _BASE_ANYCASE[ord("g")] = 3

    for i in range(64):
        _CODON_TO_AA[i] = <uint8_t>ord(CODE_STRING[i])
        _CODON_TO_B62[i] = _AA_TO_B62[_CODON_TO_AA[i]]
        s_i = <double>SYNONYMOUS_SITES[i]
        n_i = <double>NONSYNONYMOUS_SITES[i]
        for j in range(64):
            s_j = <double>SYNONYMOUS_SITES[j]
            n_j = <double>NONSYNONYMOUS_SITES[j]
            sd = <double>SYNONYMOUS_DIFFERENCES[i, j]
            nd = <double>NONSYNONYMOUS_DIFFERENCES[i, j]
            if (
                isnan(s_i)
                or isnan(n_i)
                or isnan(s_j)
                or isnan(n_j)
                or isnan(sd)
                or isnan(nd)
            ):
                _PAIR_VALID[i][j] = 0
                _MEAN_SYN_SITES[i][j] = 0.0
                _MEAN_NON_SITES[i][j] = 0.0
                _SYN_DIFFS[i][j] = 0.0
                _NON_DIFFS[i][j] = 0.0
            else:
                _PAIR_VALID[i][j] = 1
                _MEAN_SYN_SITES[i][j] = (s_i + s_j) / 2.0
                _MEAN_NON_SITES[i][j] = (n_i + n_j) / 2.0
                _SYN_DIFFS[i][j] = sd
                _NON_DIFFS[i][j] = nd


_init_tables()


cdef inline int _codon_obj_to_index(object obj) noexcept:
    """Encode an uppercase 3-base TCAG codon string to 0..63, or -1."""
    cdef const unsigned char *data
    cdef int8_t b0, b1, b2
    if obj is None or not PyUnicode_Check(obj):
        return -1
    if PyUnicode_GET_LENGTH(obj) != 3:
        return -1
    if PyUnicode_KIND(obj) != PyUnicode_1BYTE_KIND:
        return -1
    data = <const unsigned char *>PyUnicode_1BYTE_DATA(obj)
    b0 = _BASE_UPPER[data[0]]
    b1 = _BASE_UPPER[data[1]]
    b2 = _BASE_UPPER[data[2]]
    if (b0 | b1 | b2) < 0:
        return -1
    return (b0 << 4) | (b1 << 2) | b2


cdef void _count_equal_cds_bytes(
    const unsigned char *p1,
    const unsigned char *p2,
    Py_ssize_t n_codons,
    _Ng86Counts *out,
) noexcept nogil:
    """Direct ``nogil`` NG86 accumulation over two equal-codon-count buffers."""
    cdef double syn_sites = 0.0
    cdef double non_sites = 0.0
    cdef double syn_diffs = 0.0
    cdef double non_diffs = 0.0
    cdef Py_ssize_t used = 0
    cdef Py_ssize_t i, off
    cdef int8_t a0, a1, a2, b0, b1, b2
    cdef int idx1, idx2

    for i in range(n_codons):
        off = i * 3
        a0 = _BASE_ANYCASE[p1[off]]
        a1 = _BASE_ANYCASE[p1[off + 1]]
        a2 = _BASE_ANYCASE[p1[off + 2]]
        if (a0 | a1 | a2) < 0:
            continue
        b0 = _BASE_ANYCASE[p2[off]]
        b1 = _BASE_ANYCASE[p2[off + 1]]
        b2 = _BASE_ANYCASE[p2[off + 2]]
        if (b0 | b1 | b2) < 0:
            continue
        idx1 = (a0 << 4) | (a1 << 2) | a2
        idx2 = (b0 << 4) | (b1 << 2) | b2
        if not _PAIR_VALID[idx1][idx2]:
            continue
        syn_sites += _MEAN_SYN_SITES[idx1][idx2]
        non_sites += _MEAN_NON_SITES[idx1][idx2]
        syn_diffs += _SYN_DIFFS[idx1][idx2]
        non_diffs += _NON_DIFFS[idx1][idx2]
        used += 1

    out.used = used
    out.syn_sites = syn_sites
    out.non_sites = non_sites
    out.syn_diffs = syn_diffs
    out.non_diffs = non_diffs


cdef int _count_unequal_cds_bytes(
    const unsigned char *p1,
    Py_ssize_t n1,
    const unsigned char *p2,
    Py_ssize_t n2,
    _Ng86Counts *out,
) noexcept nogil:
    """Fused ``nogil`` translate + Gotoh affine-gap BLOSUM62 + NG86 accumulation.

    Handles both equal-length and unequal-length CDS pairs safely. Only
    shortcuts positional pairing when translated proteins are identical; any
    non-identical protein pair (including equal-length CDSs with compensating
    indels) runs Gotoh affine-gap BLOSUM62 alignment with tie-break M >= D >= I,
    bit-identical to ``ng86(align_codons(s1, s2))``.
    """
    cdef Py_ssize_t stride = n2 + 1
    cdef Py_ssize_t min_n = n1 if n1 < n2 else n2
    cdef int8_t *codons1 = <int8_t *>malloc(<size_t>n1 * sizeof(int8_t))
    cdef int8_t *codons2 = <int8_t *>malloc(<size_t>n2 * sizeof(int8_t))
    cdef uint8_t *prot1 = <uint8_t *>malloc(<size_t>n1 * sizeof(uint8_t))
    cdef uint8_t *prot2 = <uint8_t *>malloc(<size_t>n2 * sizeof(uint8_t))
    cdef Py_ssize_t i, j, off, row, col, n_matched, k
    cdef int8_t b0, b1, b2
    cdef int idx, idx1, idx2
    cdef bint identical_prot
    cdef double syn_sites = 0.0
    cdef double non_sites = 0.0
    cdef double syn_diffs = 0.0
    cdef double non_diffs = 0.0
    cdef Py_ssize_t used = 0

    if codons1 == NULL or codons2 == NULL or prot1 == NULL or prot2 == NULL:
        free(codons1)
        free(codons2)
        free(prot1)
        free(prot2)
        return -1

    # Translate sequence 1 into codon indices and BLOSUM62 residue indices.
    for i in range(n1):
        off = i * 3
        b0 = _BASE_ANYCASE[p1[off]]
        b1 = _BASE_ANYCASE[p1[off + 1]]
        b2 = _BASE_ANYCASE[p1[off + 2]]
        if (b0 | b1 | b2) < 0:
            codons1[i] = -1
            prot1[i] = _AA_TO_B62[88]  # 'X'
        else:
            idx = (b0 << 4) | (b1 << 2) | b2
            codons1[i] = <int8_t>idx
            prot1[i] = _CODON_TO_B62[idx]

    # Translate sequence 2 into codon indices and BLOSUM62 residue indices.
    for j in range(n2):
        off = j * 3
        b0 = _BASE_ANYCASE[p2[off]]
        b1 = _BASE_ANYCASE[p2[off + 1]]
        b2 = _BASE_ANYCASE[p2[off + 2]]
        if (b0 | b1 | b2) < 0:
            codons2[j] = -1
            prot2[j] = _AA_TO_B62[88]  # 'X'
        else:
            idx = (b0 << 4) | (b1 << 2) | b2
            codons2[j] = <int8_t>idx
            prot2[j] = _CODON_TO_B62[idx]

    # Provably exact fast path ONLY when translated proteins are identical.
    if n1 == n2:
        identical_prot = True
        for i in range(n1):
            if prot1[i] != prot2[i]:
                identical_prot = False
                break
        if identical_prot:
            for i in range(n1):
                idx1 = codons1[i]
                if idx1 < 0:
                    continue
                idx2 = codons2[i]
                if idx2 < 0:
                    continue
                if not _PAIR_VALID[idx1][idx2]:
                    continue
                syn_sites += _MEAN_SYN_SITES[idx1][idx2]
                non_sites += _MEAN_NON_SITES[idx1][idx2]
                syn_diffs += _SYN_DIFFS[idx1][idx2]
                non_diffs += _NON_DIFFS[idx1][idx2]
                used += 1
            out.used = used
            out.syn_sites = syn_sites
            out.non_sites = non_sites
            out.syn_diffs = syn_diffs
            out.non_diffs = non_diffs
            free(codons1)
            free(codons2)
            free(prot1)
            free(prot2)
            return 0

    cdef uint8_t *tb = <uint8_t *>malloc(
        <size_t>(n1 + 1) * <size_t>stride * sizeof(uint8_t)
    )
    cdef double *prev_m = <double *>malloc(<size_t>stride * sizeof(double))
    cdef double *prev_d = <double *>malloc(<size_t>stride * sizeof(double))
    cdef double *prev_i = <double *>malloc(<size_t>stride * sizeof(double))
    cdef double *curr_m = <double *>malloc(<size_t>stride * sizeof(double))
    cdef double *curr_d = <double *>malloc(<size_t>stride * sizeof(double))
    cdef double *curr_i = <double *>malloc(<size_t>stride * sizeof(double))
    cdef int8_t *matched1 = <int8_t *>malloc(<size_t>min_n * sizeof(int8_t))
    cdef int8_t *matched2 = <int8_t *>malloc(<size_t>min_n * sizeof(int8_t))

    if (
        tb == NULL
        or prev_m == NULL
        or prev_d == NULL
        or prev_i == NULL
        or curr_m == NULL
        or curr_d == NULL
        or curr_i == NULL
        or matched1 == NULL
        or matched2 == NULL
    ):
        free(codons1)
        free(codons2)
        free(prot1)
        free(prot2)
        free(tb)
        free(prev_m)
        free(prev_d)
        free(prev_i)
        free(curr_m)
        free(curr_d)
        free(curr_i)
        free(matched1)
        free(matched2)
        return -1

    cdef double neg_inf = -1.0e18
    cdef double gap_open = _B62_GAP_OPEN
    cdef double gap_ext = _B62_GAP_EXTEND
    cdef double pm, pd, pi, best_prev, dm, dd, di, best_d, im, id_, ii, best_i
    cdef double *tmp
    cdef uint8_t aa1, m_src, d_src, i_src, packed, state
    cdef uint8_t *row_tb

    tb[0] = 0
    prev_m[0] = 0.0
    prev_d[0] = neg_inf
    prev_i[0] = neg_inf
    for j in range(1, n2 + 1):
        prev_m[j] = neg_inf
        prev_d[j] = neg_inf
        prev_i[j] = gap_open + (j - 1) * gap_ext
        tb[j] = <uint8_t>((0 if j == 1 else 2) << 4)

    for i in range(1, n1 + 1):
        aa1 = prot1[i - 1]
        curr_m[0] = neg_inf
        curr_d[0] = gap_open + (i - 1) * gap_ext
        curr_i[0] = neg_inf
        row_tb = tb + i * stride
        row_tb[0] = <uint8_t>((0 if i == 1 else 1) << 2)
        for j in range(1, n2 + 1):
            pm = prev_m[j - 1]
            pd = prev_d[j - 1]
            pi = prev_i[j - 1]
            if pm >= pd and pm >= pi:
                best_prev = pm
                m_src = 0
            elif pd >= pi:
                best_prev = pd
                m_src = 1
            else:
                best_prev = pi
                m_src = 2
            curr_m[j] = best_prev + _B62_SCORE[aa1][prot2[j - 1]]

            dm = prev_m[j] + gap_open
            dd = prev_d[j] + gap_ext
            di = prev_i[j] + gap_open
            if dm >= dd and dm >= di:
                best_d = dm
                d_src = 0
            elif dd >= di:
                best_d = dd
                d_src = 1
            else:
                best_d = di
                d_src = 2
            curr_d[j] = best_d

            im = curr_m[j - 1] + gap_open
            id_ = curr_d[j - 1] + gap_open
            ii = curr_i[j - 1] + gap_ext
            if im >= id_ and im >= ii:
                best_i = im
                i_src = 0
            elif id_ >= ii:
                best_i = id_
                i_src = 1
            else:
                best_i = ii
                i_src = 2
            curr_i[j] = best_i

            row_tb[j] = m_src | (d_src << 2) | (i_src << 4)
        tmp = prev_m; prev_m = curr_m; curr_m = tmp
        tmp = prev_d; prev_d = curr_d; curr_d = tmp
        tmp = prev_i; prev_i = curr_i; curr_i = tmp

    if prev_m[n2] >= prev_d[n2] and prev_m[n2] >= prev_i[n2]:
        state = 0
    elif prev_d[n2] >= prev_i[n2]:
        state = 1
    else:
        state = 2

    row = n1
    col = n2
    n_matched = 0
    while row > 0 or col > 0:
        packed = tb[row * stride + col]
        if state == 0:
            matched1[n_matched] = codons1[row - 1]
            matched2[n_matched] = codons2[col - 1]
            n_matched += 1
            state = packed & 0x3
            row -= 1
            col -= 1
        elif state == 1:
            state = (packed >> 2) & 0x3
            row -= 1
        else:
            state = (packed >> 4) & 0x3
            col -= 1

    # Accumulate left-to-right for bit-identical float summation.
    for k in range(n_matched - 1, -1, -1):
        idx1 = matched1[k]
        if idx1 < 0:
            continue
        idx2 = matched2[k]
        if idx2 < 0:
            continue
        if not _PAIR_VALID[idx1][idx2]:
            continue
        syn_sites += _MEAN_SYN_SITES[idx1][idx2]
        non_sites += _MEAN_NON_SITES[idx1][idx2]
        syn_diffs += _SYN_DIFFS[idx1][idx2]
        non_diffs += _NON_DIFFS[idx1][idx2]
        used += 1

    out.used = used
    out.syn_sites = syn_sites
    out.non_sites = non_sites
    out.syn_diffs = syn_diffs
    out.non_diffs = non_diffs

    free(codons1)
    free(codons2)
    free(prot1)
    free(prot2)
    free(tb)
    free(prev_m)
    free(prev_d)
    free(prev_i)
    free(curr_m)
    free(curr_d)
    free(curr_i)
    free(matched1)
    free(matched2)
    return 0


def count_codon_pairs(codon_pairs):
    """Accumulate NG86 counts over an iterable of ``(codon1, codon2)`` pairs.

    Returns ``(used, syn_sites, non_sites, syn_diffs, non_diffs)``.
    """
    cdef double syn_sites = 0.0
    cdef double non_sites = 0.0
    cdef double syn_diffs = 0.0
    cdef double non_diffs = 0.0
    cdef Py_ssize_t used = 0
    cdef int idx1, idx2
    cdef object pair, first, second

    for pair in codon_pairs:
        if PyTuple_CheckExact(pair) and PyTuple_GET_SIZE(pair) == 2:
            first = <object>PyTuple_GET_ITEM(pair, 0)
            second = <object>PyTuple_GET_ITEM(pair, 1)
        else:
            first, second = pair
        idx1 = _codon_obj_to_index(first)
        if idx1 < 0:
            continue
        idx2 = _codon_obj_to_index(second)
        if idx2 < 0:
            continue
        if not _PAIR_VALID[idx1][idx2]:
            continue
        syn_sites += _MEAN_SYN_SITES[idx1][idx2]
        non_sites += _MEAN_NON_SITES[idx1][idx2]
        syn_diffs += _SYN_DIFFS[idx1][idx2]
        non_diffs += _NON_DIFFS[idx1][idx2]
        used += 1

    return (used, syn_sites, non_sites, syn_diffs, non_diffs)


def count_equal_cds(str first_cds, str second_cds):
    """Accumulate NG86 counts directly over two equal-codon-count CDS strings.

    Case-insensitive (matching ``align_codons``'s ``.upper()``). Returns
    ``(used, syn_sites, non_sites, syn_diffs, non_diffs)``.
    """
    cdef Py_ssize_t n1 = PyUnicode_GET_LENGTH(first_cds) // 3
    cdef Py_ssize_t n2 = PyUnicode_GET_LENGTH(second_cds) // 3
    if n1 != n2:
        raise ValueError(
            f"count_equal_cds requires equal codon counts, got {n1} and {n2}"
        )
    if n1 == 0:
        return (0, 0.0, 0.0, 0.0, 0.0)

    cdef _Ng86Counts out
    cdef const unsigned char *p1
    cdef const unsigned char *p2

    if (
        PyUnicode_KIND(first_cds) == PyUnicode_1BYTE_KIND
        and PyUnicode_KIND(second_cds) == PyUnicode_1BYTE_KIND
    ):
        p1 = <const unsigned char *>PyUnicode_1BYTE_DATA(first_cds)
        p2 = <const unsigned char *>PyUnicode_1BYTE_DATA(second_cds)
        with nogil:
            _count_equal_cds_bytes(p1, p2, n1, &out)
        return (
            out.used,
            out.syn_sites,
            out.non_sites,
            out.syn_diffs,
            out.non_diffs,
        )

    # Rare non-1-byte Unicode fallback.
    first_upper = first_cds.upper()
    second_upper = second_cds.upper()
    return count_codon_pairs(
        (first_upper[k * 3 : k * 3 + 3], second_upper[k * 3 : k * 3 + 3])
        for k in range(n1)
    )


def count_cds_pair(str first_cds, str second_cds):
    """Fused ``nogil`` NG86 counter for any two CDS strings (equal or unequal)."""
    cdef Py_ssize_t n1 = PyUnicode_GET_LENGTH(first_cds) // 3
    cdef Py_ssize_t n2 = PyUnicode_GET_LENGTH(second_cds) // 3
    if n1 == 0 or n2 == 0:
        return (0, 0.0, 0.0, 0.0, 0.0)

    cdef _Ng86Counts out
    cdef const unsigned char *p1
    cdef const unsigned char *p2
    cdef int rc = 0

    if (
        PyUnicode_KIND(first_cds) == PyUnicode_1BYTE_KIND
        and PyUnicode_KIND(second_cds) == PyUnicode_1BYTE_KIND
    ):
        p1 = <const unsigned char *>PyUnicode_1BYTE_DATA(first_cds)
        p2 = <const unsigned char *>PyUnicode_1BYTE_DATA(second_cds)
        with nogil:
            rc = _count_unequal_cds_bytes(p1, n1, p2, n2, &out)
        if rc != 0:
            raise MemoryError("Failed to allocate NG86 alignment buffers")
        return (
            out.used,
            out.syn_sites,
            out.non_sites,
            out.syn_diffs,
            out.non_diffs,
        )

    from pancake.ks.align import align_codons

    return count_codon_pairs(align_codons(first_cds, second_cds))


def count_cds_batch(list pairs):
    """Compute NG86 counts for a batch of ``(first_cds, second_cds)`` pairs.

    Releases the GIL for the entire batch so multiple batches run in parallel
    across threads with zero GIL contention.
    """
    cdef Py_ssize_t m = len(pairs)
    if m == 0:
        return []

    cdef const unsigned char **p1_arr = <const unsigned char **>malloc(
        <size_t>m * sizeof(const unsigned char *)
    )
    cdef const unsigned char **p2_arr = <const unsigned char **>malloc(
        <size_t>m * sizeof(const unsigned char *)
    )
    cdef Py_ssize_t *n1_arr = <Py_ssize_t *>malloc(<size_t>m * sizeof(Py_ssize_t))
    cdef Py_ssize_t *n2_arr = <Py_ssize_t *>malloc(<size_t>m * sizeof(Py_ssize_t))
    cdef uint8_t *fallback_arr = <uint8_t *>malloc(<size_t>m * sizeof(uint8_t))
    cdef _Ng86Counts *out_arr = <_Ng86Counts *>malloc(
        <size_t>m * sizeof(_Ng86Counts)
    )

    if (
        p1_arr == NULL
        or p2_arr == NULL
        or n1_arr == NULL
        or n2_arr == NULL
        or fallback_arr == NULL
        or out_arr == NULL
    ):
        free(p1_arr)
        free(p2_arr)
        free(n1_arr)
        free(n2_arr)
        free(fallback_arr)
        free(out_arr)
        raise MemoryError("Failed to allocate NG86 batch buffers")

    cdef Py_ssize_t k
    cdef object item, s1, s2
    cdef int rc = 0
    cdef bint has_fallback = False

    try:
        for k in range(m):
            item = pairs[k]
            if PyTuple_CheckExact(item) and PyTuple_GET_SIZE(item) == 2:
                s1 = <object>PyTuple_GET_ITEM(item, 0)
                s2 = <object>PyTuple_GET_ITEM(item, 1)
            else:
                s1, s2 = item
            if (
                PyUnicode_Check(s1)
                and PyUnicode_Check(s2)
                and PyUnicode_KIND(s1) == PyUnicode_1BYTE_KIND
                and PyUnicode_KIND(s2) == PyUnicode_1BYTE_KIND
            ):
                p1_arr[k] = <const unsigned char *>PyUnicode_1BYTE_DATA(s1)
                p2_arr[k] = <const unsigned char *>PyUnicode_1BYTE_DATA(s2)
                n1_arr[k] = PyUnicode_GET_LENGTH(s1) // 3
                n2_arr[k] = PyUnicode_GET_LENGTH(s2) // 3
                fallback_arr[k] = 0
            else:
                p1_arr[k] = NULL
                p2_arr[k] = NULL
                n1_arr[k] = 0
                n2_arr[k] = 0
                fallback_arr[k] = 1
                has_fallback = True

        with nogil:
            for k in range(m):
                if fallback_arr[k]:
                    continue
                if n1_arr[k] == 0 or n2_arr[k] == 0:
                    out_arr[k].used = 0
                    out_arr[k].syn_sites = 0.0
                    out_arr[k].non_sites = 0.0
                    out_arr[k].syn_diffs = 0.0
                    out_arr[k].non_diffs = 0.0
                else:
                    rc = _count_unequal_cds_bytes(
                        p1_arr[k],
                        n1_arr[k],
                        p2_arr[k],
                        n2_arr[k],
                        &out_arr[k],
                    )
                    if rc != 0:
                        break

        if rc != 0:
            raise MemoryError("Failed to allocate NG86 alignment buffers")

        results = [None] * m
        for k in range(m):
            if fallback_arr[k]:
                s1, s2 = pairs[k]
                results[k] = count_cds_pair(s1, s2)
            else:
                results[k] = (
                    out_arr[k].used,
                    out_arr[k].syn_sites,
                    out_arr[k].non_sites,
                    out_arr[k].syn_diffs,
                    out_arr[k].non_diffs,
                )
        return results
    finally:
        free(p1_arr)
        free(p2_arr)
        free(n1_arr)
        free(n2_arr)
        free(fallback_arr)
        free(out_arr)


def needleman_wunsch(
    str first,
    str second,
    double match=2.0,
    double mismatch=-1.0,
    double gap=-2.0,
):
    """Global protein alignment with a linear gap penalty.

    Matches ``pancake.ks.align._needleman_wunsch_py`` exactly, including
    tie-breaking priority: diagonal (0) > up (1) > left (2).
    """
    cdef Py_ssize_t n = PyUnicode_GET_LENGTH(first)
    cdef Py_ssize_t m = PyUnicode_GET_LENGTH(second)
    if n == 0:
        return "-" * m, second
    if m == 0:
        return first, "-" * n

    cdef bytes first_bytes, second_bytes
    cdef const unsigned char *s1
    cdef const unsigned char *s2
    if (
        PyUnicode_KIND(first) == PyUnicode_1BYTE_KIND
        and PyUnicode_KIND(second) == PyUnicode_1BYTE_KIND
    ):
        s1 = <const unsigned char *>PyUnicode_1BYTE_DATA(first)
        s2 = <const unsigned char *>PyUnicode_1BYTE_DATA(second)
    else:
        first_bytes = first.encode("ascii")
        second_bytes = second.encode("ascii")
        s1 = <const unsigned char *>first_bytes
        s2 = <const unsigned char *>second_bytes

    cdef Py_ssize_t stride = m + 1
    cdef Py_ssize_t max_len = n + m
    cdef uint8_t *pointers = <uint8_t *>malloc(
        <size_t>(n + 1) * <size_t>stride * sizeof(uint8_t)
    )
    cdef double *prev = <double *>malloc(<size_t>stride * sizeof(double))
    cdef double *curr = <double *>malloc(<size_t>stride * sizeof(double))
    cdef char *out1 = <char *>malloc(<size_t>max_len * sizeof(char))
    cdef char *out2 = <char *>malloc(<size_t>max_len * sizeof(char))

    if (
        pointers == NULL
        or prev == NULL
        or curr == NULL
        or out1 == NULL
        or out2 == NULL
    ):
        free(pointers)
        free(prev)
        free(curr)
        free(out1)
        free(out2)
        raise MemoryError("Failed to allocate Needleman-Wunsch buffers")

    cdef Py_ssize_t i, j, row, col, pos
    cdef unsigned char c1
    cdef double diag, up, left, best
    cdef double *tmp
    cdef uint8_t *row_ptr
    cdef uint8_t ptr

    try:
        with nogil:
            pointers[0] = 0
            prev[0] = 0.0
            for j in range(1, m + 1):
                pointers[j] = 2
                prev[j] = j * gap
            for i in range(1, n + 1):
                pointers[i * stride] = 1

            for i in range(1, n + 1):
                c1 = s1[i - 1]
                curr[0] = i * gap
                row_ptr = pointers + i * stride
                for j in range(1, m + 1):
                    if c1 == s2[j - 1]:
                        diag = prev[j - 1] + match
                    else:
                        diag = prev[j - 1] + mismatch
                    up = prev[j] + gap
                    left = curr[j - 1] + gap
                    if diag >= up and diag >= left:
                        best = diag
                        ptr = 0
                    elif up >= left:
                        best = up
                        ptr = 1
                    else:
                        best = left
                        ptr = 2
                    curr[j] = best
                    row_ptr[j] = ptr
                tmp = prev
                prev = curr
                curr = tmp

            row = n
            col = m
            pos = max_len
            while row > 0 or col > 0:
                ptr = pointers[row * stride + col]
                pos -= 1
                if row > 0 and col > 0 and ptr == 0:
                    out1[pos] = <char>s1[row - 1]
                    out2[pos] = <char>s2[col - 1]
                    row -= 1
                    col -= 1
                elif row > 0 and (col == 0 or ptr == 1):
                    out1[pos] = <char>s1[row - 1]
                    out2[pos] = 45  # ord('-')
                    row -= 1
                else:
                    out1[pos] = 45  # ord('-')
                    out2[pos] = <char>s2[col - 1]
                    col -= 1

        aligned_first = PyUnicode_FromStringAndSize(out1 + pos, max_len - pos)
        aligned_second = PyUnicode_FromStringAndSize(out2 + pos, max_len - pos)
        return aligned_first, aligned_second
    finally:
        free(pointers)
        free(prev)
        free(curr)
        free(out1)
        free(out2)


def affine_blosum62_align(
    str first,
    str second,
    double gap_open=-11.0,
    double gap_extend=-1.0,
):
    """Gotoh affine-gap global protein alignment using NCBI BLOSUM62.

    Matches ``pancake.ks.align._affine_blosum62_align_py`` bit-for-bit, with
    tie-breaking priority M (0) >= D (1) >= I (2).
    """
    cdef Py_ssize_t n = PyUnicode_GET_LENGTH(first)
    cdef Py_ssize_t m = PyUnicode_GET_LENGTH(second)
    if n == 0:
        return "-" * m, second
    if m == 0:
        return first, "-" * n

    cdef bytes first_bytes, second_bytes
    cdef const unsigned char *s1
    cdef const unsigned char *s2
    if (
        PyUnicode_KIND(first) == PyUnicode_1BYTE_KIND
        and PyUnicode_KIND(second) == PyUnicode_1BYTE_KIND
    ):
        s1 = <const unsigned char *>PyUnicode_1BYTE_DATA(first)
        s2 = <const unsigned char *>PyUnicode_1BYTE_DATA(second)
    else:
        first_bytes = first.encode("ascii", errors="replace")
        second_bytes = second.encode("ascii", errors="replace")
        s1 = <const unsigned char *>first_bytes
        s2 = <const unsigned char *>second_bytes

    cdef Py_ssize_t stride = m + 1
    cdef Py_ssize_t max_len = n + m
    cdef uint8_t *idx1 = <uint8_t *>malloc(<size_t>n * sizeof(uint8_t))
    cdef uint8_t *idx2 = <uint8_t *>malloc(<size_t>m * sizeof(uint8_t))
    cdef uint8_t *tb = <uint8_t *>malloc(
        <size_t>(n + 1) * <size_t>stride * sizeof(uint8_t)
    )
    cdef double *prev_m = <double *>malloc(<size_t>stride * sizeof(double))
    cdef double *prev_d = <double *>malloc(<size_t>stride * sizeof(double))
    cdef double *prev_i = <double *>malloc(<size_t>stride * sizeof(double))
    cdef double *curr_m = <double *>malloc(<size_t>stride * sizeof(double))
    cdef double *curr_d = <double *>malloc(<size_t>stride * sizeof(double))
    cdef double *curr_i = <double *>malloc(<size_t>stride * sizeof(double))
    cdef char *out1 = <char *>malloc(<size_t>max_len * sizeof(char))
    cdef char *out2 = <char *>malloc(<size_t>max_len * sizeof(char))

    if (
        idx1 == NULL
        or idx2 == NULL
        or tb == NULL
        or prev_m == NULL
        or prev_d == NULL
        or prev_i == NULL
        or curr_m == NULL
        or curr_d == NULL
        or curr_i == NULL
        or out1 == NULL
        or out2 == NULL
    ):
        free(idx1)
        free(idx2)
        free(tb)
        free(prev_m)
        free(prev_d)
        free(prev_i)
        free(curr_m)
        free(curr_d)
        free(curr_i)
        free(out1)
        free(out2)
        raise MemoryError("Failed to allocate affine BLOSUM62 buffers")

    cdef Py_ssize_t i, j, row, col, pos
    cdef double neg_inf = -1.0e18
    cdef double pm, pd, pi, best_prev, dm, dd, di, best_d, im, id_, ii, best_i
    cdef double *tmp
    cdef uint8_t aa1, m_src, d_src, i_src, packed, state
    cdef uint8_t *row_tb

    try:
        with nogil:
            for i in range(n):
                idx1[i] = _AA_TO_B62[s1[i]]
            for j in range(m):
                idx2[j] = _AA_TO_B62[s2[j]]

            tb[0] = 0
            prev_m[0] = 0.0
            prev_d[0] = neg_inf
            prev_i[0] = neg_inf
            for j in range(1, m + 1):
                prev_m[j] = neg_inf
                prev_d[j] = neg_inf
                prev_i[j] = gap_open + (j - 1) * gap_extend
                tb[j] = <uint8_t>((0 if j == 1 else 2) << 4)

            for i in range(1, n + 1):
                aa1 = idx1[i - 1]
                curr_m[0] = neg_inf
                curr_d[0] = gap_open + (i - 1) * gap_extend
                curr_i[0] = neg_inf
                row_tb = tb + i * stride
                row_tb[0] = <uint8_t>((0 if i == 1 else 1) << 2)
                for j in range(1, m + 1):
                    pm = prev_m[j - 1]
                    pd = prev_d[j - 1]
                    pi = prev_i[j - 1]
                    if pm >= pd and pm >= pi:
                        best_prev = pm
                        m_src = 0
                    elif pd >= pi:
                        best_prev = pd
                        m_src = 1
                    else:
                        best_prev = pi
                        m_src = 2
                    curr_m[j] = best_prev + _B62_SCORE[aa1][idx2[j - 1]]

                    dm = prev_m[j] + gap_open
                    dd = prev_d[j] + gap_extend
                    di = prev_i[j] + gap_open
                    if dm >= dd and dm >= di:
                        best_d = dm
                        d_src = 0
                    elif dd >= di:
                        best_d = dd
                        d_src = 1
                    else:
                        best_d = di
                        d_src = 2
                    curr_d[j] = best_d

                    im = curr_m[j - 1] + gap_open
                    id_ = curr_d[j - 1] + gap_open
                    ii = curr_i[j - 1] + gap_extend
                    if im >= id_ and im >= ii:
                        best_i = im
                        i_src = 0
                    elif id_ >= ii:
                        best_i = id_
                        i_src = 1
                    else:
                        best_i = ii
                        i_src = 2
                    curr_i[j] = best_i

                    row_tb[j] = m_src | (d_src << 2) | (i_src << 4)
                tmp = prev_m; prev_m = curr_m; curr_m = tmp
                tmp = prev_d; prev_d = curr_d; curr_d = tmp
                tmp = prev_i; prev_i = curr_i; curr_i = tmp

            if prev_m[m] >= prev_d[m] and prev_m[m] >= prev_i[m]:
                state = 0
            elif prev_d[m] >= prev_i[m]:
                state = 1
            else:
                state = 2

            row = n
            col = m
            pos = max_len
            while row > 0 or col > 0:
                packed = tb[row * stride + col]
                pos -= 1
                if state == 0:
                    out1[pos] = <char>s1[row - 1]
                    out2[pos] = <char>s2[col - 1]
                    state = packed & 0x3
                    row -= 1
                    col -= 1
                elif state == 1:
                    out1[pos] = <char>s1[row - 1]
                    out2[pos] = 45  # ord('-')
                    state = (packed >> 2) & 0x3
                    row -= 1
                else:
                    out1[pos] = 45  # ord('-')
                    out2[pos] = <char>s2[col - 1]
                    state = (packed >> 4) & 0x3
                    col -= 1

        aligned_first = PyUnicode_FromStringAndSize(out1 + pos, max_len - pos)
        aligned_second = PyUnicode_FromStringAndSize(out2 + pos, max_len - pos)
        return aligned_first, aligned_second
    finally:
        free(idx1)
        free(idx2)
        free(tb)
        free(prev_m)
        free(prev_d)
        free(prev_i)
        free(curr_m)
        free(curr_d)
        free(curr_i)
        free(out1)
        free(out2)
