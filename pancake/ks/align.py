#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Codon-aware pairwise alignment of coding sequences (ARCHITECTURE §2.4).

Identical-protein CDS pairs (same translated amino-acid sequence) are paired
codon-by-codon, which is provably identical to the global optimum since every
residue attains its diagonal BLOSUM62 maximum with zero gaps. All non-identical
protein pairs — **including equal-length CDS pairs** that may harbor net-zero
compensating indels — are aligned on their translations using Gotoh affine-gap
global alignment with the NCBI BLOSUM62 matrix (gap open -11, gap extend -1),
then mapped back to codons.
"""

from __future__ import annotations

import numpy as np

from pancake.ks.codons import (
    BLOSUM62_ALPHABET,
    BLOSUM62_GAP_EXTEND,
    BLOSUM62_GAP_OPEN,
    BLOSUM62_MATRIX,
    CODE,
)

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_AA_TO_IDX = np.full(256, BLOSUM62_ALPHABET.index("X"), dtype=np.int32)
for _aa_idx, _aa_ch in enumerate(BLOSUM62_ALPHABET):
    _AA_TO_IDX[ord(_aa_ch)] = _aa_idx
    _AA_TO_IDX[ord(_aa_ch.lower())] = _aa_idx


def reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1].upper()


def translate(coding: str) -> str:
    """Translate a CDS, trimming a trailing partial codon."""
    coding = coding.upper()
    return "".join(
        CODE.get(coding[offset : offset + 3], "X")
        for offset in range(0, len(coding) - 2, 3)
    )


def _needleman_wunsch_py(
    first: str,
    second: str,
    *,
    match: float = 2.0,
    mismatch: float = -1.0,
    gap: float = -2.0,
) -> tuple[str, str]:
    """Pure-Python/NumPy global linear-gap protein alignment; reference for ``_ng86``."""
    n, m = len(first), len(second)
    if n == 0:
        return "-" * m, second
    if m == 0:
        return first, "-" * n

    second_codes = np.frombuffer(second.encode("ascii"), dtype=np.uint8)
    first_codes = np.frombuffer(first.encode("ascii"), dtype=np.uint8)
    pointers = np.empty((n + 1, m + 1), dtype=np.uint8)
    pointers[0, 0] = 0
    pointers[0, 1:] = 2
    pointers[1:, 0] = 1

    previous = np.empty(m + 1, dtype=np.float64)
    previous[0] = 0.0
    previous[1:] = gap * np.arange(1, m + 1)
    all_gap_offsets = gap * np.arange(0, m + 1)

    for row in range(1, n + 1):
        substitution = np.where(
            second_codes == first_codes[row - 1], match, mismatch
        )
        diagonal = previous[:-1] + substitution
        up = previous[1:] + gap
        base = np.empty(m + 1, dtype=np.float64)
        base[0] = row * gap
        base[1:] = np.maximum(diagonal, up)
        current = all_gap_offsets + np.maximum.accumulate(
            base - all_gap_offsets
        )
        left = current[:-1] + gap
        choice = np.argmax(
            np.stack((diagonal, up, left)), axis=0
        ).astype(np.uint8)
        pointers[row, 1:] = choice
        previous = current

    aligned_first: list[str] = []
    aligned_second: list[str] = []
    row, column = n, m
    while row > 0 or column > 0:
        pointer = pointers[row, column]
        if row > 0 and column > 0 and pointer == 0:
            aligned_first.append(first[row - 1])
            aligned_second.append(second[column - 1])
            row -= 1
            column -= 1
        elif row > 0 and (column == 0 or pointer == 1):
            aligned_first.append(first[row - 1])
            aligned_second.append("-")
            row -= 1
        else:
            aligned_first.append("-")
            aligned_second.append(second[column - 1])
            column -= 1
    return "".join(reversed(aligned_first)), "".join(reversed(aligned_second))


def _affine_blosum62_align_py(
    first: str,
    second: str,
    *,
    gap_open: float = BLOSUM62_GAP_OPEN,
    gap_extend: float = BLOSUM62_GAP_EXTEND,
) -> tuple[str, str]:
    """Gotoh affine-gap global protein alignment using NCBI BLOSUM62.

    Matches ``pancake.ks._ng86.affine_blosum62_align`` bit-for-bit, with
    deterministic tie-breaking priority: match/M (0) >= delete/D (1) >= insert/I (2).
    """
    n, m = len(first), len(second)
    if n == 0:
        return "-" * m, second
    if m == 0:
        return first, "-" * n

    neg_inf = -1.0e18
    idx1 = _AA_TO_IDX[np.frombuffer(first.encode("ascii", errors="replace"), dtype=np.uint8)]
    idx2 = _AA_TO_IDX[np.frombuffer(second.encode("ascii", errors="replace"), dtype=np.uint8)]
    # Packed traceback byte per cell: bits 0..1 = M source, bits 2..3 = D source, bits 4..5 = I source
    tb = np.zeros((n + 1, m + 1), dtype=np.uint8)

    prev_m = np.full(m + 1, neg_inf, dtype=np.float64)
    prev_d = np.full(m + 1, neg_inf, dtype=np.float64)
    prev_i = np.full(m + 1, neg_inf, dtype=np.float64)
    prev_m[0] = 0.0
    for j in range(1, m + 1):
        prev_i[j] = gap_open + (j - 1) * gap_extend
        tb[0, j] = (0 if j == 1 else 2) << 4

    curr_m = np.empty(m + 1, dtype=np.float64)
    curr_d = np.empty(m + 1, dtype=np.float64)
    curr_i = np.empty(m + 1, dtype=np.float64)

    for i in range(1, n + 1):
        sub_row = BLOSUM62_MATRIX[idx1[i - 1], idx2]
        curr_m[0] = neg_inf
        curr_d[0] = gap_open + (i - 1) * gap_extend
        curr_i[0] = neg_inf
        tb[i, 0] = (0 if i == 1 else 1) << 2

        # Vectorized M and D transitions across j=1..m
        pm = prev_m[:-1]
        pd = prev_d[:-1]
        pi = prev_i[:-1]
        m_src = np.zeros(m, dtype=np.uint8)
        best_prev = pm.copy()
        d_wins = pd > best_prev
        best_prev = np.where(d_wins, pd, best_prev)
        m_src = np.where(d_wins, np.uint8(1), m_src)
        i_wins = pi > best_prev
        best_prev = np.where(i_wins, pi, best_prev)
        m_src = np.where(i_wins, np.uint8(2), m_src)
        curr_m[1:] = best_prev + sub_row

        dm = prev_m[1:] + gap_open
        dd = prev_d[1:] + gap_extend
        di = prev_i[1:] + gap_open
        d_src = np.zeros(m, dtype=np.uint8)
        best_d = dm.copy()
        dd_wins = dd > best_d
        best_d = np.where(dd_wins, dd, best_d)
        d_src = np.where(dd_wins, np.uint8(1), d_src)
        di_wins = di > best_d
        best_d = np.where(di_wins, di, best_d)
        d_src = np.where(di_wins, np.uint8(2), d_src)
        curr_d[1:] = best_d

        # Sequential I recurrence along row i (exact tie-break M >= D >= I)
        i_src = np.zeros(m, dtype=np.uint8)
        for j in range(1, m + 1):
            im = curr_m[j - 1] + gap_open
            id_ = curr_d[j - 1] + gap_open
            ii = curr_i[j - 1] + gap_extend
            if im >= id_ and im >= ii:
                curr_i[j] = im
                i_src[j - 1] = 0
            elif id_ >= ii:
                curr_i[j] = id_
                i_src[j - 1] = 1
            else:
                curr_i[j] = ii
                i_src[j - 1] = 2

        tb[i, 1:] = m_src | (d_src << 2) | (i_src << 4)
        prev_m, curr_m = curr_m, prev_m
        prev_d, curr_d = curr_d, prev_d
        prev_i, curr_i = curr_i, prev_i

    # Select optimal terminal state with tie-break M >= D >= I
    end_m, end_d, end_i = prev_m[m], prev_d[m], prev_i[m]
    if end_m >= end_d and end_m >= end_i:
        state = 0
    elif end_d >= end_i:
        state = 1
    else:
        state = 2

    aligned_first: list[str] = []
    aligned_second: list[str] = []
    row, col = n, m
    while row > 0 or col > 0:
        packed = int(tb[row, col])
        if state == 0:
            aligned_first.append(first[row - 1])
            aligned_second.append(second[col - 1])
            state = packed & 0x3
            row -= 1
            col -= 1
        elif state == 1:
            aligned_first.append(first[row - 1])
            aligned_second.append("-")
            state = (packed >> 2) & 0x3
            row -= 1
        else:
            aligned_first.append("-")
            aligned_second.append(second[col - 1])
            state = (packed >> 4) & 0x3
            col -= 1
    return "".join(reversed(aligned_first)), "".join(reversed(aligned_second))


try:
    from pancake.ks._ng86 import (
        affine_blosum62_align as _affine_blosum62_align_impl,
        needleman_wunsch as _needleman_wunsch_impl,
    )
except ImportError:
    _needleman_wunsch_impl = _needleman_wunsch_py
    _affine_blosum62_align_impl = _affine_blosum62_align_py


def _needleman_wunsch(
    first: str,
    second: str,
    *,
    match: float = 2.0,
    mismatch: float = -1.0,
    gap: float = -2.0,
) -> tuple[str, str]:
    """Global protein alignment with a linear gap penalty (legacy reference helper)."""
    return _needleman_wunsch_impl(
        first, second, match=match, mismatch=mismatch, gap=gap
    )


def _affine_blosum62_align(
    first: str,
    second: str,
    *,
    gap_open: float = BLOSUM62_GAP_OPEN,
    gap_extend: float = BLOSUM62_GAP_EXTEND,
) -> tuple[str, str]:
    """Global protein alignment with affine gap penalties and NCBI BLOSUM62."""
    return _affine_blosum62_align_impl(
        first, second, gap_open=gap_open, gap_extend=gap_extend
    )


def align_codons(
    first_cds: str, second_cds: str
) -> list[tuple[str | None, str | None]]:
    """Align two CDS and return codon pairs (``None`` marks a codon gap).

    Only shortcuts positional pairing when translated proteins are identical;
    equal-length CDSs with protein differences (including compensating indels)
    are aligned via Gotoh affine-gap BLOSUM62 protein guidance.
    """
    first = first_cds.upper()
    second = second_cds.upper()
    first_count = len(first) // 3
    second_count = len(second) // 3
    if first_count == 0 or second_count == 0:
        return []
    first_codons = [first[index * 3 : index * 3 + 3] for index in range(first_count)]
    second_codons = [
        second[index * 3 : index * 3 + 3] for index in range(second_count)
    ]
    prot1 = translate(first)
    prot2 = translate(second)
    if first_count == second_count and prot1 == prot2:
        return list(zip(first_codons, second_codons, strict=True))

    first_protein, second_protein = _affine_blosum62_align(prot1, prot2)
    pairs: list[tuple[str | None, str | None]] = []
    first_index = 0
    second_index = 0
    for first_amino, second_amino in zip(
        first_protein, second_protein, strict=True
    ):
        first_codon = None
        second_codon = None
        if first_amino != "-":
            first_codon = first_codons[first_index]
            first_index += 1
        if second_amino != "-":
            second_codon = second_codons[second_index]
            second_index += 1
        pairs.append((first_codon, second_codon))
    return pairs


__all__ = [
    "BLOSUM62_ALPHABET",
    "BLOSUM62_GAP_EXTEND",
    "BLOSUM62_GAP_OPEN",
    "BLOSUM62_MATRIX",
    "align_codons",
    "reverse_complement",
    "translate",
]
