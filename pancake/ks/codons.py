#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Standard genetic code and the Nei-Gojobori (1986) site/difference tables.

NG86 counts synonymous and nonsynonymous *sites* per codon from the
fraction of the three possible substitutions at each codon position that
leave the amino acid unchanged. For two codons differing at more than
one position, the numbers of synonymous and nonsynonymous *differences*
are averaged over all shortest mutational paths (paths through a stop
codon are discarded). Both tables are constants of the genetic code, so
they are built once at import and queried by integer codon index.
"""

from __future__ import annotations

import itertools
import math

import numpy as np

BASES = "TCAG"
CODE_STRING = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"

CODONS: tuple[str, ...] = tuple(
    first + second + third for first in BASES for second in BASES for third in BASES
)
CODON_TO_INDEX: dict[str, int] = {codon: index for index, codon in enumerate(CODONS)}
CODE: dict[str, str] = {
    codon: CODE_STRING[index] for index, codon in enumerate(CODONS)
}
STOP_CODONS = frozenset(codon for codon, amino in CODE.items() if amino == "*")


def is_sense_codon(codon: str | None) -> bool:
    """True for an unambiguous, non-stop codon."""
    return codon is not None and CODE.get(codon, "*") != "*"


def codon_site_counts(codon: str) -> tuple[float, float]:
    """(synonymous, nonsynonymous) sites of one sense codon.

    Position *i* contributes the fraction of its three possible
    substitutions that are synonymous; the three fractions sum to the
    synonymous sites ``S``, and ``N = 3 - S``. A substitution to a stop
    codon is nonsynonymous.
    """
    amino = CODE[codon]
    synonymous = 0.0
    for position in range(3):
        substitutions = 0
        for base in BASES:
            if base == codon[position]:
                continue
            changed = codon[:position] + base + codon[position + 1 :]
            if CODE[changed] == amino:
                substitutions += 1
        synonymous += substitutions / 3.0
    return synonymous, 3.0 - synonymous


def codon_difference(
    first: str, second: str
) -> tuple[float, float]:
    """(synonymous, nonsynonymous) differences between two sense codons.

    Multi-site differences are averaged over every shortest path; a path
    that passes through a stop codon is dropped. The result is NaN when
    every path is invalid. ``synonymous + nonsynonymous`` equals the
    number of differing positions for every defined pair.
    """
    if first == second:
        return 0.0, 0.0
    if not is_sense_codon(first) or not is_sense_codon(second):
        return math.nan, math.nan
    positions = [index for index in range(3) if first[index] != second[index]]
    synonymous_total = 0.0
    nonsynonymous_total = 0.0
    valid_paths = 0
    for order in itertools.permutations(positions):
        current = first
        synonymous = 0
        nonsynonymous = 0
        valid = True
        for position in order:
            changed = current[:position] + second[position] + current[position + 1 :]
            if not is_sense_codon(changed):
                valid = False
                break
            if CODE[changed] == CODE[current]:
                synonymous += 1
            else:
                nonsynonymous += 1
            current = changed
        if valid:
            valid_paths += 1
            synonymous_total += synonymous
            nonsynonymous_total += nonsynonymous
    if valid_paths == 0:
        return math.nan, math.nan
    return synonymous_total / valid_paths, nonsynonymous_total / valid_paths


def _build_tables() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    count = len(CODONS)
    synthetic = np.full(count, np.nan)
    nonsynonymous = np.full(count, np.nan)
    for index, codon in enumerate(CODONS):
        if codon in STOP_CODONS:
            continue
        synthetic[index], nonsynonymous[index] = codon_site_counts(codon)
    synonymous_differences = np.full((count, count), np.nan)
    nonsynonymous_differences = np.full((count, count), np.nan)
    for first in range(count):
        if math.isnan(synthetic[first]):
            continue
        for second in range(count):
            if math.isnan(synthetic[second]):
                continue
            (
                synonymous_differences[first, second],
                nonsynonymous_differences[first, second],
            ) = codon_difference(CODONS[first], CODONS[second])
    return (
        synthetic,
        nonsynonymous,
        synonymous_differences,
        nonsynonymous_differences,
    )


(
    SYNONYMOUS_SITES,
    NONSYNONYMOUS_SITES,
    SYNONYMOUS_DIFFERENCES,
    NONSYNONYMOUS_DIFFERENCES,
) = _build_tables()

# Standard NCBI BLOSUM62 amino-acid substitution matrix (single source of truth
# shared by pure-Python align.py and Cython _ng86.pyx).
BLOSUM62_ALPHABET = "ARNDCQEGHILKMFPSTWYVBZX*"
BLOSUM62_GAP_OPEN = -11.0
BLOSUM62_GAP_EXTEND = -1.0
BLOSUM62_MATRIX = np.asarray(
    (
        ( 4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0, -2, -1,  0, -4),  # A
        (-1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3, -1,  0, -1, -4),  # R
        (-2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3,  3,  0, -1, -4),  # N
        (-2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3,  4,  1, -1, -4),  # D
        ( 0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -3, -3, -2, -4),  # C
        (-1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2,  0,  3, -1, -4),  # Q
        (-1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2,  1,  4, -1, -4),  # E
        ( 0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3, -1, -2, -1, -4),  # G
        (-2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3,  0,  0, -1, -4),  # H
        (-1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3, -3, -3, -1, -4),  # I
        (-1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1, -4, -3, -1, -4),  # L
        (-1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2,  0,  1, -1, -4),  # K
        (-1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1, -3, -1, -1, -4),  # M
        (-2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1, -3, -3, -1, -4),  # F
        (-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2, -2, -1, -2, -4),  # P
        ( 1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2,  0,  0,  0, -4),  # S
        ( 0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0, -1, -1,  0, -4),  # T
        (-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3, -4, -3, -2, -4),  # W
        (-2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1, -3, -2, -1, -4),  # Y
        ( 0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4, -3, -2, -1, -4),  # V
        (-2, -1,  3,  4, -3,  0,  1, -1,  0, -3, -4,  0, -3, -3, -2,  0, -1, -4, -3, -3,  4,  1, -1, -4),  # B
        (-1,  0,  0,  1, -3,  3,  4, -2,  0, -3, -3,  1, -1, -3, -1,  0, -1, -3, -2, -2,  1,  4, -1, -4),  # Z
        ( 0, -1, -1, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2,  0,  0, -2, -1, -1, -1, -1, -1, -4),  # X
        (-4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4,  1),  # *
    ),
    dtype=np.float64,
)

__all__ = [
    "BASES",
    "BLOSUM62_ALPHABET",
    "BLOSUM62_GAP_EXTEND",
    "BLOSUM62_GAP_OPEN",
    "BLOSUM62_MATRIX",
    "CODE",
    "CODONS",
    "CODON_TO_INDEX",
    "NONSYNONYMOUS_DIFFERENCES",
    "NONSYNONYMOUS_SITES",
    "STOP_CODONS",
    "SYNONYMOUS_DIFFERENCES",
    "SYNONYMOUS_SITES",
    "codon_difference",
    "codon_site_counts",
    "is_sense_codon",
]
