#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Assembly and sequence evidence (ARCHITECTURE §2.3).

Scans one genome's FASTA and reports *observed sequence structure* only
— never historical verdicts:

* terminal telomere arrays (motif-driven, both strands);
* interstitial telomere-array candidates (internal exact runs, extended
  through degenerate units so ancient, partially degraded arrays can be
  found — fixed copy-number thresholds of intact terminal arrays do not
  apply);
* centromere candidates: monomer-driven tandem-array scan when a
  satellite monomer is supplied, plus a generic tandem-periodicity
  detector (numpy byte comparison over periods 12/24/48) that surfaces
  satellite-like arrays without any prior; every record is a
  ``candidate``, never a functional claim (CENH3/CENP-A evidence stays
  external input);
* assembly QC: lengths, N-gaps, gene counts, terminal-array presence.

The §0.1 rule is implemented literally: ``status`` distinguishes
``present`` / ``absent`` / ``unknown``; a missing array at a sequence
terminus is ``absent`` only when the caller asserts the terminus is a
genuine chromosome end (``--assembly-level chromosome|complete_genome``),
otherwise ``unknown``. Read support is ``unknown`` unless reads were
supplied (not yet wired).
"""

from __future__ import annotations

import csv
import hashlib
import itertools
import logging
import math
import re
import warnings
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import numpy as np

from pancake.contracts import (
    COORDINATE_BP,
    STATUS_ABSENT,
    STATUS_PRESENT,
    STATUS_UNKNOWN,
)

logger = logging.getLogger(__name__)

_TERMINAL_LEVELS = {"chromosome", "complete_genome", "t2t"}
_PERIODS = (12, 24, 48)
_GENERIC_MIN_ARRAY_BP = 300
_GENERIC_MIN_UNITS = 10
_BASE_LUT = np.full(256, 4, dtype=np.uint8)
_BASE_LUT[ord("A")] = _BASE_LUT[ord("a")] = 0
_BASE_LUT[ord("C")] = _BASE_LUT[ord("c")] = 1
_BASE_LUT[ord("G")] = _BASE_LUT[ord("g")] = 2
_BASE_LUT[ord("T")] = _BASE_LUT[ord("t")] = 3
_BASES = "ACGT"
CANONICAL_TELOMERE_MOTIFS: tuple[str, ...] = (
    "TTTAGGG",  # Plant (Arabidopsis-type)
    "TTAGGG",   # Vertebrate / fungi (human-type)
    "TTAGG",    # Insect / arthropod
    "TTAGGC",   # Nematode (C. elegans-type)
    "TTGGGG",   # Ciliate (Tetrahymena-type)
    "TTTTAGGG", # Green algae (Chlamydomonas-type)
)
TELOMERE_MOTIF_PRESETS: dict[str, str] = {
    "PLANT": "TTTAGGG",
    "ARABIDOPSIS": "TTTAGGG",
    "VERTEBRATE": "TTAGGG",
    "ANIMAL": "TTAGGG",
    "MAMMAL": "TTAGGG",
    "FUNGI": "TTAGGG",
    "INSECT": "TTAGG",
    "ARTHROPOD": "TTAGG",
    "NEMATODE": "TTAGGC",
    "CILIATE": "TTGGGG",
    "CHLAMYDOMONAS": "TTTTAGGG",
}


_RC_TABLE = str.maketrans("ACGTN", "TGCAN")


@lru_cache(maxsize=65536)
def _canonical_rotation(motif: str) -> str:
    """Return the lexicographically smallest circular rotation of ``motif``."""
    m = len(motif)
    if m <= 1:
        return motif
    doubled = motif + motif
    return min(doubled[i : i + m] for i in range(m))


@lru_cache(maxsize=65536)
def _is_low_complexity_telomere_motif(motif: str) -> bool:
    """Reject homopolymers, di-/tri-/harmonic microsatellites, and AT/GC-extreme tracts.

    Accepts all known eukaryotic canonical and non-canonical telomere repeats
    (5–12 bp, e.g. ``TTAGG``, ``TTAGGG``, ``TTTAGGG``, ``TTAGGC``, ``TTTTAGGG``,
    ``TTTTTTAGGG``, ``CTCGGTTATGGG``, ``TTCAGG``) while rejecting degenerate
    dinucleotide/trinucleotide microsatellites such as ``ACATAT`` and ``ACTATAT``,
    as well as >=80% AT or >=80% GC minisatellites (e.g. ``AGGGC``, ``AGCGG``).
    """
    m = len(motif)
    if m < 5 or (set(motif) - set("ACGT")):
        return True
    # Require >=3 distinct bases (rejects homopolymers and all 2-base tracts)
    if len(set(motif)) < 3:
        return True
    # Reject >=80% AT or >=80% GC tracts (e.g. ACTATAT, AATAATG, AGGGC, CCCTG, AGCGG)
    gc_frac = (motif.count("G") + motif.count("C")) / m
    if gc_frac <= 0.20 or gc_frac >= 0.80:
        return True
    # Shannon entropy floor (allows Cestrum TTTTTTAGGG = 1.295)
    if _shannon_entropy(motif) < 1.25:
        return True
    # Primitive period check: reject exact sub-periods d | m
    for d in range(1, m // 2 + 1):
        if m % d == 0 and motif == motif[:d] * (m // d):
            return True
    # Reject mutated dinucleotide repeats (e.g. ACATAT, ACTATAT, ATATAG)
    # 1) Alternating lag-2 match fraction (excluding homopolymer runs)
    alt_lag2 = sum(
        1
        for i in range(m)
        if motif[i] == motif[(i + 2) % m] and motif[i] != motif[(i + 1) % m]
    )
    if alt_lag2 / m >= 0.50:
        return True
    # 2) Dominant alternating dinucleotide pair {XY, YX} with X != Y
    alt_pair_counts: Counter[tuple[str, str]] = Counter()
    for i in range(m):
        a, b = motif[i], motif[(i + 1) % m]
        if a != b:
            key = (a, b) if a < b else (b, a)
            alt_pair_counts[key] += 1
    if alt_pair_counts and (alt_pair_counts.most_common(1)[0][1] / m) >= 0.50:
        return True
    # Reject mutated/slipped trinucleotide repeats (e.g. AATAAG, CAGCGG, CAGCAGC, AGCAGCCAGCC)
    if m >= 6:
        lag3 = sum(
            1
            for i in range(m)
            if motif[i] == motif[(i + 3) % m]
            and not (motif[i] == motif[(i + 1) % m] == motif[(i + 2) % m])
        )
        if lag3 / m >= 0.55:
            return True
        doubled = motif + motif
        tri_fam: Counter[str] = Counter()
        for i in range(m):
            tri = doubled[i : i + 3]
            if not (tri[0] == tri[1] == tri[2]):
                tri_fam[_canonical_rotation(tri)] += 1
        if tri_fam and (tri_fam.most_common(1)[0][1] / m) >= 0.50:
            return True
    # Reject mutated/slipped tetranucleotide repeats (e.g. ACAGACAT, TTAGTTAGT)
    if m >= 8:
        doubled = motif + motif
        tetra_fam: Counter[str] = Counter()
        for i in range(m):
            tet = doubled[i : i + 4]
            if len(set(tet)) >= 2:
                tetra_fam[_canonical_rotation(tet)] += 1
        if tetra_fam and (tetra_fam.most_common(1)[0][1] / m) >= 0.65:
            return True
        if m in (8, 12):
            lag4 = sum(
                1
                for i in range(m)
                if motif[i] == motif[(i + 4) % m]
                and not (
                    motif[i] == motif[(i + 1) % m] == motif[(i + 2) % m] == motif[(i + 3) % m]
                )
            )
            if lag4 / m >= 0.75:
                return True
    # Reject approximate 2x harmonics for 10–12 bp motifs (e.g. TTAGGGTTGGGG)
    if m >= 10 and m % 2 == 0:
        half = m // 2
        half_matches = sum(1 for i in range(m) if motif[i] == motif[(i + half) % m])
        if half_matches / m >= 0.75:
            return True
    return False


_CANONICAL_ROT_TO_MOTIF: dict[str, str] = {
    _canonical_rotation(m): m for m in CANONICAL_TELOMERE_MOTIFS
}
_CANONICAL_RC_ROT_TO_RC: dict[str, str] = {
    _canonical_rotation(m.translate(_RC_TABLE)[::-1]): m.translate(_RC_TABLE)[::-1]
    for m in CANONICAL_TELOMERE_MOTIFS
}


def _canonical_telomere_representative(motif: str) -> str:
    """Rotate ``motif`` to its canonical eukaryotic telomere rotation when known."""
    rot = _canonical_rotation(motif)
    if rot in _CANONICAL_ROT_TO_MOTIF:
        return _CANONICAL_ROT_TO_MOTIF[rot]
    if rot in _CANONICAL_RC_ROT_TO_RC:
        return _CANONICAL_RC_ROT_TO_RC[rot]
    return rot


def _terminal_non_n_windows(
    seq: str,
    terminal_bp: int,
    max_n_trim: int | None = None,
) -> list[str]:
    """Return up to two uppercase non-N terminal windows without copying ``seq``."""
    n = len(seq)
    if n == 0 or terminal_bp <= 0:
        return []
    chunk = 65_536
    left_limit = n if max_n_trim is None else min(n, max(0, max_n_trim))
    l_pos = 0
    found_left = False
    while l_pos < left_limit:
        hi = min(left_limit, l_pos + chunk)
        seg = seq[l_pos:hi]
        stripped = seg.lstrip("Nn")
        if stripped:
            l_pos += len(seg) - len(stripped)
            found_left = True
            break
        l_pos = hi
    if not found_left:
        if left_limit == n:
            return []
        l_pos = left_limit

    right_floor = 0 if max_n_trim is None else max(0, n - max(0, max_n_trim))
    r_pos = n
    found_right = False
    while r_pos > right_floor:
        lo = max(right_floor, r_pos - chunk)
        seg = seq[lo:r_pos]
        stripped = seg.rstrip("Nn")
        if stripped:
            r_pos -= len(seg) - len(stripped)
            found_right = True
            break
        r_pos = lo
    if not found_right:
        if right_floor == 0:
            return []
        r_pos = right_floor

    if l_pos >= r_pos:
        return []
    left_win = seq[l_pos : min(r_pos, l_pos + terminal_bp)].upper()
    windows = [left_win]
    if r_pos - l_pos > terminal_bp:
        right_win = seq[max(l_pos, r_pos - terminal_bp) : r_pos].upper()
        windows.append(right_win)
    return windows


def _discover_de_novo_terminal_motif(
    windows: list[str],
    *,
    min_units: int = 5,
    period_min: int = 5,
    period_max: int = 12,
    min_ends: int = 2,
) -> tuple[str | None, dict[str, int]]:
    """Discover a non-canonical 5–12 bp tandem repeat enriched across >=``min_ends`` sequence ends."""
    if not windows or min_units < 2:
        return None, {}
    family_ends: Counter[tuple[str, str]] = Counter()
    for win in windows:
        if len(win) < period_min * min_units:
            continue
        arr = _BASE_LUT[np.frombuffer(win.encode("ascii"), dtype=np.uint8)]
        valid = arr < 4
        n = len(arr)
        found_in_win: set[tuple[str, str]] = set()
        for p in range(period_min, period_max + 1):
            need_eq = (min_units - 1) * p
            if n < min_units * p:
                continue
            eq = (arr[:-p] == arr[p:]) & valid[:-p] & valid[p:]
            idx = np.flatnonzero(eq)
            if len(idx) < need_eq:
                continue
            breaks = np.flatnonzero(np.diff(idx) != 1)
            starts = np.concatenate(([0], breaks + 1))
            ends = np.concatenate((breaks, [len(idx) - 1]))
            for s_i, e_i in zip(starts, ends):
                run_s = int(idx[s_i])
                run_e = int(idx[e_i])
                if (run_e - run_s + 1) < need_eq:
                    continue
                unit = win[run_s : run_s + p]
                if _is_low_complexity_telomere_motif(unit):
                    continue
                r1 = _canonical_rotation(unit)
                r2 = _canonical_rotation(unit.translate(_RC_TABLE)[::-1])
                pair = (r1, r2) if r1 <= r2 else (r2, r1)
                found_in_win.add(pair)
        for pair in found_in_win:
            family_ends[pair] += 1

    if not family_ends:
        return None, {}

    def _choose_strand(pair: tuple[str, str]) -> str:
        r1, r2 = pair
        if r1 == r2:
            return _canonical_telomere_representative(r1)
        g1, c1 = r1.count("G"), r1.count("C")
        g2, c2 = r2.count("G"), r2.count("C")
        if (g1 - c1) > (g2 - c2):
            return _canonical_telomere_representative(r1)
        if (g2 - c2) > (g1 - c1):
            return _canonical_telomere_representative(r2)
        return _canonical_telomere_representative(min(r1, r2))

    counts_by_motif: dict[str, int] = {}
    for pair, cnt in family_ends.items():
        rep = _choose_strand(pair)
        counts_by_motif[rep] = max(counts_by_motif.get(rep, 0), cnt)

    ranked = sorted(
        ((cnt, len(m), m) for m, cnt in counts_by_motif.items() if cnt >= min_ends),
        key=lambda item: (-item[0], item[1], item[2]),
    )
    if not ranked:
        return None, counts_by_motif
    return ranked[0][2], counts_by_motif


def infer_telomere_motif(
    sequences: dict[str, str],
    *,
    min_units: int = 5,
    terminal_bp: int = 2_000,
    candidates: tuple[str, ...] = CANONICAL_TELOMERE_MOTIFS,
    max_n_trim: int | None = None,
    allow_de_novo: bool = True,
    de_novo_period_min: int = 5,
    de_novo_period_max: int = 12,
    de_novo_min_ends: int = 2,
) -> tuple[str | None, dict[str, int]]:
    """Infer the dominant telomere repeat enriched at physical sequence ends.

    Peeks past leading/trailing ``N``-caps (such as the 10 kb terminal padding
    in GRCh38/GRCm39) without mutating physical terminus QC status (Hard Rule #4),
    counts ends carrying at least ``min_units`` consecutive exact units of any
    circular rotation of each canonical motif or its reverse complement, and
    optionally falls back to de novo terminal tandem-repeat discovery
    (5–12 bp, ``>= de_novo_min_ends`` ends) for non-canonical clades.
    Returns ``(best_motif_or_None, end_counts)``.
    """
    end_counts: dict[str, int] = {m: 0 for m in candidates}
    if not sequences:
        return None, end_counts
    needles: dict[str, tuple[str, ...]] = {}
    for m in candidates:
        rc_m = m.translate(_RC_TABLE)[::-1]
        rots: list[str] = []
        seen_r: set[str] = set()
        for base_m in (m, rc_m):
            ml = len(base_m)
            doubled = base_m + base_m
            for i in range(ml):
                r = doubled[i : i + ml]
                if r not in seen_r:
                    seen_r.add(r)
                    rots.append(r * min_units)
        needles[m] = tuple(rots)

    all_windows: list[str] = []
    for chr_id in sorted(sequences):
        seq = sequences[chr_id]
        if not seq:
            continue
        wins = _terminal_non_n_windows(seq, terminal_bp, max_n_trim=max_n_trim)
        all_windows.extend(wins)
        for win in wins:
            for m, rots in needles.items():
                if any(needle in win for needle in rots):
                    end_counts[m] += 1

    ranked = sorted(
        ((cnt, len(m), m) for m, cnt in end_counts.items() if cnt > 0),
        key=lambda item: (-item[0], -item[1], item[2]),
    )
    if ranked:
        return ranked[0][2], end_counts

    if allow_de_novo and all_windows:
        dn_motif, dn_counts = _discover_de_novo_terminal_motif(
            all_windows,
            min_units=min_units,
            period_min=de_novo_period_min,
            period_max=de_novo_period_max,
            min_ends=de_novo_min_ends,
        )
        if dn_motif is not None:
            merged_counts = dict(end_counts)
            merged_counts[dn_motif] = dn_counts[dn_motif]
            return dn_motif, merged_counts
    return None, end_counts


@dataclass
class EvidenceConfig:
    telomere_motif: str = "TTTAGGG"  # A/C/G/T motif, preset name, or "auto"
    telomere_min_units: int = 5  # terminal array admission threshold
    its_min_units: int = 4  # internal array minimum total units
    its_min_exact_units: int = 2  # minimum exact motif units inside an internal ITS
    its_max_unit_mismatch: int = 1  # degenerate units tolerated per extension
    its_min_purity: float = 0.50  # minimum exact-unit fraction for internal ITS
    its_degraded: bool = True  # indel-tolerant degraded ITS recovery & stitching
    its_degraded_min_units: int = 10  # minimum unit-equivalents for degraded ITS
    its_degraded_min_llr: float = 26.0  # Chernoff/KL LLR threshold for degraded ITS
    de_novo_h2h: bool = True  # motif-free autonomous H2H inverted repeat scar discovery
    de_novo_h2h_period_min: int = 5  # min period (bp) for motif-free H2H discovery
    de_novo_h2h_period_max: int = 12  # max period (bp) for motif-free H2H discovery
    de_novo_h2h_min_arm_units: int = 6  # min unit-equivalents per arm for de novo H2H
    de_novo_h2h_max_gap_bp: int = 500  # max gap between inverted arms in de novo H2H
    de_novo_h2h_min_llr: float = 42.0  # combined Chernoff/KL LLR threshold for de novo H2H
    de_novo_h2h_max_block_bp: int = 25_000  # skip giant >25 kb pericentromeric satellite arrays
    cen_monomer: str | None = None  # known satellite monomer, e.g. CEN180
    cen_min_units: int = 10  # min monomer units for a monomer-driven array
    cen_bootstrap_rounds: int = 1  # re-seed scans with monomers from found arrays
    cen_de_novo: bool = True  # genome-wide k-mer spacing satellite discovery
    cen_period_min: int = 50  # minimum de novo satellite monomer length (bp)
    cen_period_max: int = 400  # maximum de novo satellite monomer length (bp)
    cen_de_novo_max_families: int = 5  # max distinct non-harmonic periods per genome
    cen_subtelomere_edge_frac: float = 0.05  # median end-distance cutoff (>=1 Mb chr)
    assembly_level: str | None = None  # terminus authenticity, see above
    genome_label: str = "genome"

    def __post_init__(self) -> None:
        raw_telo = self.telomere_motif.strip().upper()
        if raw_telo in TELOMERE_MOTIF_PRESETS:
            raw_telo = TELOMERE_MOTIF_PRESETS[raw_telo]
        self.telomere_motif = raw_telo
        self.cen_monomer = self.cen_monomer.upper() if self.cen_monomer else None
        if not self.telomere_motif:
            raise ValueError("telomere_motif must be a non-empty A/C/G/T motif, preset, or 'auto'")
        if self.telomere_motif != "AUTO" and (set(self.telomere_motif) - set("ACGT")):
            raise ValueError("telomere_motif must be a non-empty A/C/G/T motif, preset, or 'auto'")
        if self.cen_monomer is not None and (not self.cen_monomer or set(self.cen_monomer) - set("ACGT")):
            raise ValueError("cen_monomer must be a non-empty A/C/G/T motif")
        for name, value in (
            ("telomere_min_units", self.telomere_min_units),
            ("its_min_units", self.its_min_units),
            ("its_min_exact_units", self.its_min_exact_units),
            ("its_degraded_min_units", self.its_degraded_min_units),
            ("de_novo_h2h_min_arm_units", self.de_novo_h2h_min_arm_units),
            ("cen_min_units", self.cen_min_units),
            ("cen_de_novo_max_families", self.cen_de_novo_max_families),
        ):
            if value < 1:
                raise ValueError(f"{name} must be at least 1")
        if self.its_degraded_min_llr < 0.0 or self.de_novo_h2h_min_llr < 0.0:
            raise ValueError("LLR thresholds must be non-negative")
        if self.de_novo_h2h_period_min < 5 or self.de_novo_h2h_period_max < self.de_novo_h2h_period_min:
            raise ValueError(
                "de_novo_h2h_period_min must be >= 5 and de_novo_h2h_period_max >= de_novo_h2h_period_min"
            )
        if self.de_novo_h2h_max_gap_bp < 0:
            raise ValueError("de_novo_h2h_max_gap_bp must be non-negative")
        if self.de_novo_h2h_max_block_bp < 100:
            raise ValueError("de_novo_h2h_max_block_bp must be at least 100")
        if not 0.0 <= self.its_min_purity <= 1.0:
            raise ValueError("its_min_purity must lie in [0, 1]")
        if self.cen_period_min < 15 or self.cen_period_max < self.cen_period_min:
            raise ValueError(
                "cen_period_min must be >= 15 and cen_period_max >= cen_period_min"
            )
        if not 0.0 <= self.cen_subtelomere_edge_frac <= 0.5:
            raise ValueError("cen_subtelomere_edge_frac must lie in [0, 0.5]")
        if self.its_max_unit_mismatch < 0:
            raise ValueError("its_max_unit_mismatch must be non-negative")
        if self.telomere_motif != "AUTO" and self.its_max_unit_mismatch >= len(self.telomere_motif):
            raise ValueError("its_max_unit_mismatch must be smaller than the motif")
        if self.cen_monomer and self.its_max_unit_mismatch >= len(self.cen_monomer):
            raise ValueError("its_max_unit_mismatch must be smaller than cen_monomer")


@dataclass
class ArrayRecord:
    """One observed tandem-array record (telomere, ITS or centromere)."""

    chr: str
    start: int  # 0-based half-open
    end: int
    motif: str
    strand: str  # "+" = motif as given; "-" = motif found on the revcomp
    n_units: int
    n_exact_units: int
    kind: str  # "telomere_terminal" | "its_candidate" | "centromere_candidate"
    status: str = STATUS_PRESENT
    source: str = "fasta_scan"
    similarity: float | None = None

    @property
    def purity(self) -> float:
        if self.similarity is not None:
            return self.similarity
        return self.n_exact_units / self.n_units if self.n_units else 0.0

    @property
    def length(self) -> int:
        return self.end - self.start

    def evidence_id(self) -> str:
        payload = (
            f"{self.chr}:{self.start}:{self.end}:{self.motif}:"
            f"{self.strand}:{self.kind}:{self.source}"
        )
        return hashlib.sha256(payload.encode()).hexdigest()[:12]


@dataclass
class ChrQC:
    chr: str
    length: int
    n_genes: int | None
    n_n_gaps: int
    n_n_bases: int
    telomere_left: str  # present / absent / unknown
    telomere_right: str


@dataclass
class DeNovoH2HScar:
    """One motif-free autonomous head-to-head inverted tandem-repeat scar."""

    chr: str
    start: int  # 0-based half-open start of left arm
    end: int  # 0-based half-open end of right arm
    junction_bp: int  # estimated base-level polarity-flip coordinate
    period: int
    left_motif: str
    right_motif: str  # reverse complement of left_motif
    left_start: int
    left_end: int
    right_start: int
    right_end: int
    left_units: int
    right_units: int
    left_exact_units: int
    right_exact_units: int
    left_similarity: float
    right_similarity: float
    llr_score: float
    gap_bp: int
    min_arm_llr: float = 0.0
    polarity: str = "head_to_head_g_rich"  # head_to_head_g_rich | tail_to_tail_c_rich | inverted_neutral
    source: str = "de_novo_h2h"

    @property
    def balanced_score(self) -> float:
        max_arm = max(0.0, self.llr_score - self.min_arm_llr)
        return round(2.0 * self.min_arm_llr + 0.25 * max_arm, 3)

    @property
    def total_units(self) -> int:
        return self.left_units + self.right_units

    @property
    def length(self) -> int:
        return self.end - self.start

    def scar_id(self) -> str:
        payload = (
            f"{self.chr}:{self.start}:{self.end}:{self.junction_bp}:"
            f"{self.left_motif}:{self.right_motif}:{self.source}"
        )
        return hashlib.sha256(payload.encode()).hexdigest()[:12]


@dataclass
class EvidenceReport:
    genome: str
    arrays: list[ArrayRecord] = field(default_factory=list)
    qc: list[ChrQC] = field(default_factory=list)
    telomere_motif_used: str = ""
    inferred_telomere_motif: str | None = None
    inferred_telomere_end_counts: dict[str, int] = field(default_factory=dict)
    de_novo_h2h_scars: list[DeNovoH2HScar] = field(default_factory=list)

    def telomeres(self) -> list[ArrayRecord]:
        return [a for a in self.arrays if a.kind == "telomere_terminal"]

    def its(self) -> list[ArrayRecord]:
        return [a for a in self.arrays if a.kind == "its_candidate"]

    def centromeres(self) -> list[ArrayRecord]:
        return [a for a in self.arrays if a.kind == "centromere_candidate"]

    def subtelomeres(self) -> list[ArrayRecord]:
        return [a for a in self.arrays if a.kind == "subtelomere_candidate"]


# ------------------------------------------------------------------ core
@lru_cache(maxsize=32)
def _aligned_unit_neighbors(
    motif: str, max_mismatch: int
) -> frozenset[str] | None:
    """Exact-phase motif neighbors within ``max_mismatch`` over IUPAC uppercase bases."""
    m = len(motif)
    if m > 10 or max_mismatch > 2:
        return None
    alphabet = "ACGTNRYSWKMBDHV"
    units = {motif}
    for distance in range(1, max_mismatch + 1):
        for positions in itertools.combinations(range(m), distance):
            for replacements in itertools.product(alphabet, repeat=distance):
                buf = list(motif)
                for pos, base in zip(positions, replacements):
                    buf[pos] = base
                units.add("".join(buf))
    return frozenset(units)


def _unit_matches(seq: str, pos: int, motif: str, max_mismatch: int) -> bool:
    window = seq[pos : pos + len(motif)]
    if len(window) < len(motif):
        return False
    if window == motif:
        return True
    diff = sum(1 for a, b in zip(window, motif) if a != b)
    return diff <= max_mismatch


def _exact_run(seq: str, motif: str, start: int, max_units: int) -> int:
    """Number of consecutive exact motif units beginning at ``start``."""
    n_units = 0
    pos = start
    m = len(motif)
    limit = min(max_units, (len(seq) - start) // m)
    while n_units < limit and seq[pos : pos + m] == motif:
        n_units += 1
        pos += m
    return n_units


def _extend_run(
    seq: str,
    motif: str,
    start: int,
    n_exact: int,
    max_mismatch: int,
    allowed_units: frozenset[str] | None = None,
) -> tuple[int, int]:
    """Extend an exact seed through adjacent degenerate units."""
    m = len(motif)
    lo = start
    lo_units = 0
    hi = start + n_exact * m
    hi_units = 0
    if allowed_units is not None:
        n_seq = len(seq)
        while lo >= m and seq[lo - m : lo] in allowed_units:
            lo -= m
            lo_units += 1
        while hi + m <= n_seq and seq[hi : hi + m] in allowed_units:
            hi_units += 1
            hi += m
    else:
        while lo - m >= 0 and _unit_matches(seq, lo - m, motif, max_mismatch):
            lo -= m
            lo_units += 1
        while _unit_matches(seq, hi, motif, max_mismatch):
            hi_units += 1
            hi += m
    return lo, (lo_units + n_exact + hi_units)


def _scan_motif_arrays(
    seq: str,
    motif: str,
    min_units: int,
    max_unit_mismatch: int,
    *,
    internal_min_units: int | None = None,
) -> list[ArrayRecord]:
    """Find non-overlapping tandem arrays on both strands.

    A reported run consumes all of its exact seeds, so overlapping seeds
    cannot duplicate the array or make purity depend on seed order.
    Positional terminal/internal assignment is not a historical verdict.
    """
    records: list[ArrayRecord] = []
    m = len(motif)
    allowed_units = _aligned_unit_neighbors(motif, max_unit_mismatch)
    rc = str.maketrans("ACGTN", "TGCAN")
    for strand, text in (("+", seq), ("-", seq.translate(rc)[::-1])):
        search_pos = 0
        n_text = len(text)
        while True:
            pos = text.find(motif, search_pos)
            if pos == -1:
                break
            n_exact = _exact_run(text, motif, pos, 10_000_000)
            run_start, total = _extend_run(
                text, motif, pos, n_exact, max_unit_mismatch, allowed_units
            )
            run_end = run_start + total * m
            if total < min_units:
                search_pos = pos + m
                continue
            if (
                internal_min_units is not None
                and total < internal_min_units
                and run_start >= m
                and (n_text - run_end) >= m
            ):
                search_pos = run_end
                continue
            exact_units = sum(
                text[unit_start : unit_start + m] == motif
                for unit_start in range(run_start, run_end, m)
            )
            # A physical-end telomere repeat starts in any of the `m` circular
            # rotations of `motif` (e.g. AGGGTTTAGGG... has run_start = 4 < 7).
            # Absorb a matching leading/trailing partial unit at the physical
            # sequence boundary so all rotations register at 0 / len(text).
            partial_mm = min(1, max_unit_mismatch)
            if 0 < run_start < m:
                prefix = text[:run_start]
                expected_prefix = motif[m - run_start :]
                if (
                    sum(1 for a, b in zip(prefix, expected_prefix) if a != b)
                    <= partial_mm
                ):
                    run_start = 0
            rem = len(text) - run_end
            if 0 < rem < m:
                suffix = text[run_end:]
                expected_suffix = motif[:rem]
                if (
                    sum(1 for a, b in zip(suffix, expected_suffix) if a != b)
                    <= partial_mm
                ):
                    run_end = len(text)
            terminal = run_start == 0 or run_end >= len(text)
            start, end = run_start, run_end
            if strand == "-":
                start, end = len(seq) - end, len(seq) - start
            records.append(
                ArrayRecord(
                    chr="",  # filled by the caller
                    start=start,
                    end=end,
                    motif=motif,
                    strand=strand,
                    n_units=total,
                    n_exact_units=exact_units,
                    kind="telomere_terminal" if terminal else "its_candidate",
                )
            )
            search_pos = run_end
    return records


def _reverse_complement(motif: str) -> str:
    return motif.translate(str.maketrans("ACGT", "TGCA"))[::-1]


@lru_cache(maxsize=2048)
def _approximate_kmers(motif: str, max_mismatch: int) -> frozenset[str]:
    """Motif rotations and all neighbors within the mismatch budget."""
    rotations = {motif[i:] + motif[:i] for i in range(len(motif))}
    kmers = set(rotations)
    for distance in range(1, max_mismatch + 1):
        for positions in itertools.combinations(range(len(motif)), distance):
            for replacements in itertools.product("ACGT", repeat=distance):
                for rotation in rotations:
                    unit = list(rotation)
                    for pos, base in zip(positions, replacements):
                        unit[pos] = base
                    kmers.add("".join(unit))
    return frozenset(kmers)


def _window_similarity(
    window: str,
    forward: frozenset[str],
    reverse: frozenset[str],
    motif_length: int,
) -> tuple[float, str]:
    if len(window) < motif_length:
        return 0.0, "+"
    plus = sum(
        window[i : i + motif_length] in forward
        for i in range(len(window) - motif_length + 1)
    )
    minus = sum(
        window[i : i + motif_length] in reverse
        for i in range(len(window) - motif_length + 1)
    )
    if plus >= minus:
        return plus / (len(window) - motif_length + 1), "+"
    return minus / (len(window) - motif_length + 1), "-"


def _approximate_terminal_array(
    seq: str, motif: str, max_mismatch: int, side: str
) -> ArrayRecord | None:
    """Detect phase-tolerant, degenerate arrays in terminal 1-kb windows.

    The score is the fraction of overlapping motif-length k-mers within
    the mismatch budget of any motif rotation. It tolerates substitutions and phase
    shifts caused by short indels without calling them exact units.
    """
    window, step, span = 1000, 500, 100_000
    if len(seq) < window:
        return None
    region = seq[:span] if side == "left" else seq[-span:]
    offsets = list(range(0, len(region) - window + 1, step))
    forward = _approximate_kmers(motif, max_mismatch)
    reverse = _approximate_kmers(_reverse_complement(motif), max_mismatch)
    scores = [
        _window_similarity(region[i : i + window], forward, reverse, len(motif))
        for i in offsets
    ]
    physical_index = 0 if side == "left" else len(scores) - 1
    direct = scores[physical_index][0] >= 0.8
    if direct:
        best_index = physical_index
    else:
        best_index = max(range(len(scores)), key=lambda i: scores[i][0])
    if scores[best_index][0] < 0.8:
        return None
    lo = best_index
    hi = best_index
    while lo > 0 and scores[lo - 1][0] >= 0.8:
        lo -= 1
    while hi + 1 < len(scores) and scores[hi + 1][0] >= 0.8:
        hi += 1
    relative_start = offsets[lo]
    relative_end = offsets[hi] + window
    if side == "left":
        start, end = relative_start, relative_end
    else:
        origin = len(seq) - len(region)
        start, end = origin + relative_start, origin + relative_end
    strand = scores[best_index][1]
    unit_motif = motif if strand == "+" else _reverse_complement(motif)
    exact_units = sum(
        seq[i : i + len(unit_motif)] == unit_motif
        for i in range(start, end - len(unit_motif) + 1, len(unit_motif))
    )
    similarity = sum(scores[i][0] for i in range(lo, hi + 1)) / (hi - lo + 1)
    return ArrayRecord(
        chr="",
        start=start,
        end=end,
        motif=motif,
        strand=strand,
        n_units=(end - start) // len(motif),
        n_exact_units=exact_units,
        kind="telomere_terminal" if direct else "its_candidate",
        source="fasta_scan_approximate",
        similarity=similarity,
    )


_BASE_TO_INT: dict[str, int] = {"A": 0, "C": 1, "G": 2, "T": 3}


@lru_cache(maxsize=2048)
def _approximate_kmer_lut(motif: str, max_mismatch: int) -> np.ndarray | None:
    """Boolean 2-bit lookup table of size ``4**len(motif)`` for ``len(motif) <= 9``."""
    m = len(motif)
    if m > 9 or m < 1:
        return None
    kmers = _approximate_kmers(motif, max_mismatch)
    lut = np.zeros(1 << (2 * m), dtype=bool)
    for km in kmers:
        code = 0
        for ch in km:
            code = (code << 2) | _BASE_TO_INT[ch]
        lut[code] = True
    lut.setflags(write=False)
    return lut


def _encode_kmers_2bit(arr: np.ndarray, m: int) -> tuple[np.ndarray, np.ndarray]:
    """Encode all overlapping ``m``-mers of base-index array ``arr`` into 2-bit integers."""
    n = len(arr)
    if n < m or m < 1:
        return np.empty(0, dtype=np.uint32), np.empty(0, dtype=bool)
    k_len = n - m + 1
    mask = np.uint32((1 << (2 * m)) - 1)
    codes = np.zeros(k_len, dtype=np.uint32)
    valid = np.ones(k_len, dtype=bool)
    for j in range(m):
        sl = arr[j : j + k_len]
        ok = sl < 4
        valid &= ok
        codes = ((codes << np.uint32(2)) | np.where(ok, sl, 0).astype(np.uint32)) & mask
    return codes, valid


def _kl_divergence_bernoulli(q: float, p: float) -> float:
    """KL divergence ``D_KL(Ber(q) || Ber(p))`` in nats (0 when ``q <= p``)."""
    if q <= p or p <= 0.0 or p >= 1.0:
        return 0.0
    q_c = min(1.0 - 1e-12, max(1e-12, q))
    p_c = min(1.0 - 1e-12, max(1e-12, p))
    return q_c * math.log(q_c / p_c) + (1.0 - q_c) * math.log((1.0 - q_c) / (1.0 - p_c))


def _extract_high_scoring_segments(
    scores: np.ndarray,
    *,
    min_score: float = 4.0,
    max_drop: float = 14.0,
) -> list[tuple[int, int, float]]:
    """Linear-time X-drop maximal-scoring segment finder (0-based half-open indices)."""
    if len(scores) == 0:
        return []
    out: list[tuple[int, int, float]] = []
    cur = 0.0
    start = 0
    best = 0.0
    best_end = 0
    for i, val in enumerate(scores.tolist()):
        cur += val
        if cur <= 0.0:
            if best >= min_score and best_end > start:
                out.append((start, best_end, best))
            cur = 0.0
            best = 0.0
            start = i + 1
            best_end = i + 1
        elif cur > best:
            best = cur
            best_end = i + 1
        elif best - cur >= max_drop:
            if best >= min_score and best_end > start:
                out.append((start, best_end, best))
            cur = 0.0
            best = 0.0
            start = i + 1
            best_end = i + 1
    if best >= min_score and best_end > start:
        out.append((start, best_end, best))
    return out


@lru_cache(maxsize=64)
def _motif_rotations(motif: str) -> frozenset[str]:
    m = len(motif)
    doubled = motif + motif
    return frozenset(doubled[i : i + m] for i in range(m))


def _count_nonoverlapping_exact(seq: str, motif: str) -> int:
    """Count greedy non-overlapping exact occurrences of any rotation of ``motif``."""
    m = len(motif)
    n = len(seq)
    if m == 0 or n < m:
        return 0
    rots = _motif_rotations(motif)
    count = 0
    i = 0
    limit = n - m
    while i <= limit:
        if seq[i : i + m] in rots:
            count += 1
            i += m
        else:
            i += 1
    return count


def _find_exact_positions(seq: str, needle: str) -> list[int]:
    pos = seq.find(needle)
    if pos == -1:
        return []
    out: list[int] = []
    while pos != -1:
        out.append(pos)
        pos = seq.find(needle, pos + 1)
    return out


def _scan_degraded_its(
    seq: str,
    motif: str,
    cfg: EvidenceConfig,
    eff_mm: int,
    existing_records: list[ArrayRecord],
    *,
    chr_id: str,
) -> tuple[list[ArrayRecord], list[ArrayRecord]]:
    """Fast seed-and-extend indel-tolerant degraded ITS detector across a full chromosome.

    Recovers ancient, indel-shattered and mutation-degraded interstitial telomere
    arrays (such as the ~800 bp Human ``2q13`` fusion scar) via exact seed clustering,
    vectorized 1-mismatch rotated k-mer density scoring with opposite-strand boundary
    isolation, X-drop maximal-segment localization, and Chernoff/KL LLR gating.

    Returns ``(kept_existing_records, new_degraded_records)`` where shattered
    same-strand ``fasta_scan`` stubs subsumed by a stitched degraded array are
    replaced cleanly while intact arrays stay untouched.
    """
    m = len(motif)
    n_seq = len(seq)
    min_units = max(cfg.its_min_units, cfg.its_degraded_min_units)
    min_exact = max(2, cfg.its_min_exact_units)
    if n_seq < min_units * m or m < 3:
        return list(existing_records), []

    rc_motif = _reverse_complement(motif)
    fwd_set = _approximate_kmers(motif, eff_mm)
    rev_set = _approximate_kmers(rc_motif, eff_mm)
    fwd_only = fwd_set - rev_set
    rev_only = rev_set - fwd_set
    if not fwd_only or not rev_only:
        return list(existing_records), []

    fwd_lut = _approximate_kmer_lut(motif, eff_mm)
    rev_lut = _approximate_kmer_lut(rc_motif, eff_mm)
    cluster_gap = max(200, 30 * m)
    init_pad = 400
    max_expand_pad = 25_000
    theta = 0.40

    term_spans = [
        (r.start, r.end) for r in existing_records if r.kind == "telomere_terminal"
    ]
    existing_its_by_strand: dict[str, list[tuple[int, ArrayRecord]]] = {"+": [], "-": []}
    for idx, rec in enumerate(existing_records):
        if rec.kind == "its_candidate" and rec.strand in existing_its_by_strand:
            existing_its_by_strand[rec.strand].append((idx, rec))

    degraded_records: list[ArrayRecord] = []
    subsumed_indices: set[int] = set()

    strand_specs = (
        ("+", motif, fwd_only, rev_only, fwd_lut, rev_lut, len(fwd_only) / (4 ** m)),
        ("-", rc_motif, rev_only, fwd_only, rev_lut, fwd_lut, len(rev_only) / (4 ** m)),
    )
    for strand, unit_motif, own_only, opp_only, own_lut, opp_lut, null_p in strand_specs:
        seeds = _find_exact_positions(seq, unit_motif)
        if len(seeds) < min_exact:
            continue

        # Cluster exact seeds separated by <= cluster_gap
        clusters: list[tuple[int, int, int]] = []
        c_lo = seeds[0]
        c_hi = seeds[0] + m
        c_cnt = 1
        for pos in seeds[1:]:
            if pos - c_hi <= cluster_gap:
                c_hi = pos + m
                c_cnt += 1
            else:
                if c_cnt >= min_exact:
                    clusters.append((c_lo, c_hi, c_cnt))
                c_lo = pos
                c_hi = pos + m
                c_cnt = 1
        if c_cnt >= min_exact:
            clusters.append((c_lo, c_hi, c_cnt))
        if not clusters:
            continue

        # Merge padded candidate windows
        padded: list[list[int]] = []
        for c_lo, c_hi, _cnt in clusters:
            w_lo = max(0, c_lo - init_pad)
            w_hi = min(n_seq, c_hi + init_pad)
            if padded and w_lo <= padded[-1][1]:
                padded[-1][1] = max(padded[-1][1], w_hi)
            else:
                padded.append([w_lo, w_hi])

        def _hit_masks(sub_str: str) -> tuple[np.ndarray, np.ndarray]:
            k_len = len(sub_str) - m + 1
            if k_len <= 0:
                return np.empty(0, dtype=bool), np.empty(0, dtype=bool)
            if own_lut is not None and opp_lut is not None:
                arr = _BASE_LUT[np.frombuffer(sub_str.encode("ascii"), dtype=np.uint8)]
                codes, valid_k = _encode_kmers_2bit(arr, m)
                o_hit = own_lut[codes] & valid_k
                p_hit = opp_lut[codes] & valid_k
                return o_hit & ~p_hit, p_hit & ~o_hit
            o_hit = np.fromiter(
                (sub_str[i : i + m] in own_only for i in range(k_len)),
                dtype=bool,
                count=k_len,
            )
            p_hit = np.fromiter(
                (sub_str[i : i + m] in opp_only for i in range(k_len)),
                dtype=bool,
                count=k_len,
            )
            return o_hit, p_hit

        # Expand window boundaries dynamically if degraded array runs to edge
        expanded: list[list[int]] = []
        edge_check = max(60, 10 * m)
        for w_lo, w_hi in padded:
            orig_lo, orig_hi = w_lo, w_hi
            while w_lo > 0 and (orig_lo - w_lo) < max_expand_pad:
                probe = seq[w_lo : min(w_hi, w_lo + edge_check)]
                if len(probe) < m:
                    break
                oh, _ph = _hit_masks(probe)
                if len(oh) > 0 and float(oh.mean()) >= 0.40:
                    w_lo = max(0, w_lo - 600)
                else:
                    break
            while w_hi < n_seq and (w_hi - orig_hi) < max_expand_pad:
                probe = seq[max(w_lo, w_hi - edge_check) : w_hi]
                if len(probe) < m:
                    break
                oh, _ph = _hit_masks(probe)
                if len(oh) > 0 and float(oh.mean()) >= 0.40:
                    w_hi = min(n_seq, w_hi + 600)
                else:
                    break
            if expanded and w_lo <= expanded[-1][1]:
                expanded[-1][1] = max(expanded[-1][1], w_hi)
            else:
                expanded.append([w_lo, w_hi])

        for w_lo, w_hi in expanded:
            sub = seq[w_lo:w_hi]
            own_h, opp_h = _hit_masks(sub)
            if len(own_h) < min_units * m - m + 1:
                continue
            scores = np.where(own_h, 1.0 - theta, np.where(opp_h, -0.80, -theta))
            segs = _extract_high_scoring_segments(scores, min_score=4.0, max_drop=14.0)
            for s_lo, s_hi, _seg_score in segs:
                abs_start = w_lo + s_lo
                abs_end = w_lo + s_hi + m - 1
                span = abs_end - abs_start
                n_units = span // m
                if n_units < min_units or span < min_units * m:
                    continue
                # Skip arrays sitting at the physical terminus (handled by terminal scans)
                if abs_start == 0 or abs_end >= n_seq:
                    continue
                if any(
                    max(0, min(abs_end, te) - max(abs_start, ts)) >= 0.50 * span
                    for ts, te in term_spans
                ):
                    continue
                density = float(own_h[s_lo:s_hi].sum()) / max(1, s_hi - s_lo)
                if density < 0.45:
                    continue
                llr = (span / m) * _kl_divergence_bernoulli(density, null_p)
                if llr < cfg.its_degraded_min_llr:
                    continue
                seg_str = seq[abs_start:abs_end]
                if _shannon_entropy(seg_str) < 1.15:
                    continue
                n_exact = _count_nonoverlapping_exact(seg_str, unit_motif)
                if n_exact < min_exact:
                    continue

                # Check whether a single existing same-strand ITS already covers this locus intact
                already_covered = False
                for idx, ex in existing_its_by_strand[strand]:
                    ov = max(0, min(abs_end, ex.end) - max(abs_start, ex.start))
                    if ov >= 0.85 * span and ex.length >= 0.85 * span:
                        already_covered = True
                        break
                if already_covered:
                    continue

                # Mark shattered shorter same-strand fasta_scan stubs subsumed by this stitched array
                for idx, ex in existing_its_by_strand[strand]:
                    if ex.source != "fasta_scan":
                        continue
                    ov = max(0, min(abs_end, ex.end) - max(abs_start, ex.start))
                    if ov >= 0.70 * ex.length and span > ex.length:
                        subsumed_indices.add(idx)

                degraded_records.append(
                    ArrayRecord(
                        chr=chr_id,
                        start=abs_start,
                        end=abs_end,
                        motif=motif,
                        strand=strand,
                        n_units=n_units,
                        n_exact_units=n_exact,
                        kind="its_candidate",
                        source="fasta_scan_degraded",
                        similarity=density,
                    )
                )

    kept = [rec for idx, rec in enumerate(existing_records) if idx not in subsumed_indices]
    return kept, degraded_records


def _refine_junction_bp(
    a_hit: np.ndarray,
    b_hit: np.ndarray,
    l_lo: int,
    l_hi: int,
    r_lo: int,
    r_hi: int,
    p: int,
) -> int:
    """Locate the exact base-level polarity-flip coordinate between left and right arms."""
    l_end_bp = l_hi + p - 1
    r_start_bp = r_lo
    if r_start_bp > l_end_bp:
        return (l_end_bp + r_start_bp) // 2
    # Arms meet or slightly overlap within k-mer overhang: maximize net polarity transition
    win_lo = max(l_lo, min(l_hi, r_lo) - p)
    win_hi = min(len(a_hit), max(l_hi, r_lo) + p)
    if win_hi <= win_lo:
        return (l_end_bp + r_start_bp) // 2
    net = a_hit[win_lo:win_hi].astype(np.int32) - b_hit[win_lo:win_hi].astype(np.int32)
    cs = np.concatenate(([0], np.cumsum(net)))
    total = int(cs[-1])
    # Objective at split j (relative to win_lo): left_net - right_net = 2*cs[j] - total
    best_rel = int(np.argmax(2 * cs - total))
    # k-mer index j begins at base j; the transition occurs near base j + p // 2
    return win_lo + best_rel + (p // 2)


def _scan_de_novo_h2h_on_chr(
    chr_id: str,
    seq: str,
    *,
    period_min: int = 5,
    period_max: int = 12,
    min_arm_units: int = 6,
    max_gap_bp: int = 500,
    min_llr: float = 42.0,
    max_block_bp: int = 25_000,
) -> list[DeNovoH2HScar]:
    """Motif-free vectorized de novo head-to-head inverted tandem-repeat scar scanner on one chromosome."""
    n_seq = len(seq)
    min_total_bp = 2 * max(36, min_arm_units * period_min)
    if n_seq < min_total_bp:
        return []

    chunk_bp = 10_000_000
    overlap_bp = 4_000
    bin_step = 50
    merge_bins = max(4, (max_gap_bp // bin_step) + 4)
    pad_bp = 250
    theta = 0.40
    min_arm_llr = 22.0
    min_arm_exact = 3

    # Stage 1: Vectorized coarse periodicity discovery per period across 10 Mb chunks
    raw_intervals_by_p: dict[int, list[tuple[int, int]]] = defaultdict(list)
    chunk_start = 0
    while chunk_start < n_seq:
        chunk_end = min(n_seq, chunk_start + chunk_bp)
        chunk_str = seq[chunk_start:chunk_end]
        c_len = len(chunk_str)
        arr = _BASE_LUT[np.frombuffer(chunk_str.encode("ascii"), dtype=np.uint8)]
        valid = arr < 4

        # Vectorized Stage-1 microsatellite mask: eliminate >99% of homopolymer,
        # dinucleotide, trinucleotide, and tetranucleotide runs (e.g. poly-A Alu
        # tails, (AT)_n, (CA)_n, (GAAA)_n) in O(n) numpy before Stage-2 inspection.
        non_microsat: np.ndarray | None = None
        if c_len >= 150:
            n_sub_base = (c_len - 4) // bin_step
            if n_sub_base >= 2:
                def _win100(mask_1d: np.ndarray) -> np.ndarray:
                    b50 = mask_1d[: n_sub_base * bin_step].reshape(n_sub_base, bin_step).sum(axis=1)
                    return b50[:-1] + b50[1:]

                eq1 = (arr[:-1] == arr[1:]) & valid[:-1] & valid[1:]
                eq2_alt = (
                    (arr[:-2] == arr[2:])
                    & (arr[:-2] != arr[1:-1])
                    & valid[:-2]
                    & valid[2:]
                )
                eq3_nh = (
                    (arr[:-3] == arr[3:])
                    & ~((arr[:-3] == arr[1:-2]) & (arr[:-3] == arr[2:-1]))
                    & valid[:-3]
                    & valid[3:]
                )
                eq4_nh = (
                    (arr[:-4] == arr[4:])
                    & ~((arr[:-4] == arr[1:-3]) & (arr[:-4] == arr[2:-2]))
                    & valid[:-4]
                    & valid[4:]
                )
                non_microsat = (
                    (_win100(eq1) < 82)
                    & (_win100(eq2_alt) < 45)
                    & (_win100(eq3_nh) < 48)
                    & (_win100(eq4_nh) < 55)
                )

        for p in range(period_min, period_max + 1):
            if c_len < 2 * max(36, min_arm_units * p):
                continue
            if c_len < 150:
                raw_intervals_by_p[p].append((chunk_start, chunk_end))
                continue
            eq = (arr[:-p] == arr[p:]) & valid[:-p] & valid[p:]
            n_sub = len(eq) // bin_step
            if n_sub < 2:
                continue
            bin50 = eq[: n_sub * bin_step].reshape(n_sub, bin_step).sum(axis=1)
            win100 = bin50[:-1] + bin50[1:]
            if non_microsat is not None:
                m_len = min(len(win100), len(non_microsat))
                w_use = win100[:m_len]
                cand_bins = np.flatnonzero((w_use >= 52) & non_microsat[:m_len])
            else:
                w_use = win100
                cand_bins = np.flatnonzero(w_use >= 52)
            if len(cand_bins) == 0:
                continue
            # Group candidate bins and require either peak >= 58 or >= 2 bins >= 52
            s_b = int(cand_bins[0])
            e_b = s_b
            n_in = 1
            peak_v = int(w_use[s_b])
            for b_val in cand_bins[1:]:
                b_i = int(b_val)
                bv = int(w_use[b_i])
                if b_i <= e_b + merge_bins:
                    e_b = b_i
                    n_in += 1
                    if bv > peak_v:
                        peak_v = bv
                else:
                    if n_in >= 2 or peak_v >= 58:
                        iv_s = max(0, chunk_start + s_b * bin_step - pad_bp)
                        iv_e = min(n_seq, chunk_start + (e_b + 2) * bin_step + p + pad_bp)
                        raw_intervals_by_p[p].append((iv_s, iv_e))
                    s_b = e_b = b_i
                    n_in = 1
                    peak_v = bv
            if n_in >= 2 or peak_v >= 58:
                iv_s = max(0, chunk_start + s_b * bin_step - pad_bp)
                iv_e = min(n_seq, chunk_start + (e_b + 2) * bin_step + p + pad_bp)
                raw_intervals_by_p[p].append((iv_s, iv_e))
        if chunk_end >= n_seq:
            break
        chunk_start = chunk_end - overlap_bp

    # Stage 2: Exact motif-free 1-mm consolidated polarity-flip localization per interval
    period_scars: list[DeNovoH2HScar] = []
    for p in range(period_min, period_max + 1):
        ivs = raw_intervals_by_p.get(p)
        if not ivs:
            continue
        ivs.sort()
        merged: list[list[int]] = [list(ivs[0])]
        for s_bp, e_bp in ivs[1:]:
            if s_bp <= merged[-1][1] + max_gap_bp:
                merged[-1][1] = max(merged[-1][1], e_bp)
            else:
                merged.append([s_bp, e_bp])

        min_arm_bp = max(36, min_arm_units * p)
        min_kmer_cnt = 3 if p <= 7 else 2
        pow4_p = 4 ** p
        for iv_s, iv_e in merged:
            span_iv = iv_e - iv_s
            if span_iv < 2 * min_arm_bp:
                continue
            # Skip giant >25 kb continuous tandem satellite arrays (e.g. pericentromeric
            # HSAT2/3 blocks) rather than chopping them into 10 kb windows.
            if span_iv > max_block_bp:
                continue
            seg = seq[iv_s:iv_e]
            k_len = len(seg) - p + 1
            if k_len <= 0:
                continue

            # Count canonical non-low-complexity p-mer rotations in `seg` via 2-bit uint32 (p <= 15)
            rot_counts: Counter[str] = Counter()
            codes: np.ndarray | None = None
            valid_k: np.ndarray | None = None
            if p <= 15:
                arr_seg = _BASE_LUT[np.frombuffer(seg.encode("ascii"), dtype=np.uint8)]
                codes, valid_k = _encode_kmers_2bit(arr_seg, p)
                v_codes = codes[valid_k]
                if len(v_codes) < 2 * min_arm_bp:
                    continue
                uniq_c, cnts_c = np.unique(v_codes, return_counts=True)
                keep = cnts_c >= min_kmer_cnt
                if not np.any(keep):
                    continue
                for code_val, cnt_val in zip(uniq_c[keep].tolist(), cnts_c[keep].tolist()):
                    chars = [_BASES[(code_val >> (2 * (p - 1 - b_i))) & 3] for b_i in range(p)]
                    km = "".join(chars)
                    rot_counts[_canonical_rotation(km)] += int(cnt_val)
            else:
                km_raw = Counter(
                    seg[i : i + p]
                    for i in range(k_len)
                    if "N" not in seg[i : i + p]
                )
                for km, cnt_val in km_raw.items():
                    if cnt_val >= min_kmer_cnt and not (set(km) - set("ACGT")):
                        rot_counts[_canonical_rotation(km)] += cnt_val

            if not rot_counts:
                continue

            # Filter low-complexity & palindromic rotations, then pair (r, rc_r)
            pair_scores: dict[tuple[str, str], tuple[int, int]] = {}
            for rot, cnt in rot_counts.items():
                if _is_low_complexity_telomere_motif(rot):
                    continue
                rc_rot = _canonical_rotation(rot.translate(_RC_TABLE)[::-1])
                if rc_rot == rot:
                    continue  # palindromic motif cannot exhibit a strand-polarity flip
                pair = (rot, rc_rot) if rot < rc_rot else (rc_rot, rot)
                if pair in pair_scores:
                    continue
                c1 = rot_counts.get(pair[0], 0)
                c2 = rot_counts.get(pair[1], 0)
                if min(c1, c2) < min_arm_exact:
                    continue
                pair_scores[pair] = (min(c1, c2) * 4 + c1 + c2, c1 + c2)

            if not pair_scores:
                continue

            top_pairs = sorted(
                pair_scores.items(),
                key=lambda item: (-item[1][0], -item[1][1], item[0]),
            )[:4]

            best_cand: tuple[float, float, int, DeNovoH2HScar] | None = None
            w_pre = min(48, k_len)
            pre_thresh = max(12, int(0.42 * w_pre))
            for (r1, r2), _ps in top_pairs:
                if p <= 9 and codes is not None and valid_k is not None:
                    lut1 = _approximate_kmer_lut(r1, 1)
                    lut2 = _approximate_kmer_lut(r2, 1)
                    if lut1 is None or lut2 is None:
                        continue
                    only1_mask = lut1 & ~lut2
                    only2_mask = lut2 & ~lut1
                    n_only1 = int(only1_mask.sum())
                    n_only2 = int(only2_mask.sum())
                    if n_only1 == 0 or n_only2 == 0:
                        continue
                    h1 = only1_mask[codes] & valid_k
                    h2 = only2_mask[codes] & valid_k
                else:
                    s1 = _approximate_kmers(r1, 1)
                    s2 = _approximate_kmers(r2, 1)
                    only1 = s1 - s2
                    only2 = s2 - s1
                    n_only1 = len(only1)
                    n_only2 = len(only2)
                    if n_only1 == 0 or n_only2 == 0:
                        continue
                    h1 = np.fromiter(
                        (seg[i : i + p] in only1 for i in range(k_len)),
                        dtype=bool,
                        count=k_len,
                    )
                    h2 = np.fromiter(
                        (seg[i : i + p] in only2 for i in range(k_len)),
                        dtype=bool,
                        count=k_len,
                    )
                if int(h1.sum()) < int(0.45 * min_arm_bp) or int(h2.sum()) < int(0.45 * min_arm_bp):
                    continue
                # Fast vectorized cumsum local-density check before X-drop extraction
                cs1 = np.concatenate(([0], np.cumsum(h1, dtype=np.int32)))
                if int((cs1[w_pre:] - cs1[:-w_pre]).max()) < pre_thresh:
                    continue
                cs2 = np.concatenate(([0], np.cumsum(h2, dtype=np.int32)))
                if int((cs2[w_pre:] - cs2[:-w_pre]).max()) < pre_thresh:
                    continue

                null_p1 = n_only1 / pow4_p
                null_p2 = n_only2 / pow4_p

                for a_h, b_h, m_a, m_b, np_a, np_b in (
                    (h1, h2, r1, r2, null_p1, null_p2),
                    (h2, h1, r2, r1, null_p2, null_p1),
                ):
                    sc_l = np.where(a_h, 1.0 - theta, np.where(b_h, -0.80, -theta))
                    sc_r = np.where(b_h, 1.0 - theta, np.where(a_h, -0.80, -theta))
                    segs_l = _extract_high_scoring_segments(sc_l, min_score=3.5, max_drop=14.0)
                    segs_r = _extract_high_scoring_segments(sc_r, min_score=3.5, max_drop=14.0)
                    if not segs_l or not segs_r:
                        continue

                    valid_l: list[tuple[int, int, int, int, float, float, int]] = []
                    for lo, hi, _sc in segs_l:
                        span_bp = (hi - lo) + p - 1
                        units = span_bp // p
                        if units < min_arm_units or span_bp < min_arm_bp:
                            continue
                        dens = float(a_h[lo:hi].sum()) / max(1, hi - lo)
                        opp = float(b_h[lo:hi].sum()) / max(1, hi - lo)
                        if dens < 0.45 or opp > 0.15:
                            continue
                        llr = (span_bp / p) * _kl_divergence_bernoulli(dens, np_a)
                        if llr < min_arm_llr:
                            continue
                        arm_str = seg[lo : lo + span_bp]
                        if _shannon_entropy(arm_str) < 1.15:
                            continue
                        ex_cnt = _count_nonoverlapping_exact(arm_str, m_a)
                        if ex_cnt < min_arm_exact:
                            continue
                        valid_l.append((lo, hi, span_bp, units, dens, llr, ex_cnt))

                    if not valid_l:
                        continue

                    valid_r: list[tuple[int, int, int, int, float, float, int]] = []
                    for lo, hi, _sc in segs_r:
                        span_bp = (hi - lo) + p - 1
                        units = span_bp // p
                        if units < min_arm_units or span_bp < min_arm_bp:
                            continue
                        dens = float(b_h[lo:hi].sum()) / max(1, hi - lo)
                        opp = float(a_h[lo:hi].sum()) / max(1, hi - lo)
                        if dens < 0.45 or opp > 0.15:
                            continue
                        llr = (span_bp / p) * _kl_divergence_bernoulli(dens, np_b)
                        if llr < min_arm_llr:
                            continue
                        arm_str = seg[lo : lo + span_bp]
                        if _shannon_entropy(arm_str) < 1.15:
                            continue
                        ex_cnt = _count_nonoverlapping_exact(arm_str, m_b)
                        if ex_cnt < min_arm_exact:
                            continue
                        valid_r.append((lo, hi, span_bp, units, dens, llr, ex_cnt))

                    if not valid_r:
                        continue

                    for l_lo, l_hi, l_span, l_u, l_dens, l_llr, l_ex in valid_l:
                        l_end_rel = l_lo + l_span
                        for r_lo, r_hi, r_span, r_u, r_dens, r_llr, r_ex in valid_r:
                            gap = r_lo - l_end_rel
                            if gap < -p or gap > max_gap_bp:
                                continue
                            tot_llr = l_llr + r_llr
                            if tot_llr < min_llr:
                                continue
                            min_a_llr = min(l_llr, r_llr)
                            junc_rel = _refine_junction_bp(a_h, b_h, l_lo, l_hi, r_lo, r_hi, p)
                            rep_left = _canonical_telomere_representative(m_a)
                            rep_right = _reverse_complement(rep_left)
                            g_cnt, c_cnt = rep_left.count("G"), rep_left.count("C")
                            if g_cnt > c_cnt:
                                polarity = "head_to_head_g_rich"
                            elif c_cnt > g_cnt:
                                polarity = "tail_to_tail_c_rich"
                            else:
                                polarity = "inverted_neutral"
                            scar = DeNovoH2HScar(
                                chr=chr_id,
                                start=iv_s + l_lo,
                                end=iv_s + r_lo + r_span,
                                junction_bp=iv_s + junc_rel,
                                period=p,
                                left_motif=rep_left,
                                right_motif=rep_right,
                                left_start=iv_s + l_lo,
                                left_end=iv_s + l_end_rel,
                                right_start=iv_s + r_lo,
                                right_end=iv_s + r_lo + r_span,
                                left_units=l_u,
                                right_units=r_u,
                                left_exact_units=l_ex,
                                right_exact_units=r_ex,
                                left_similarity=round(l_dens, 4),
                                right_similarity=round(r_dens, 4),
                                llr_score=round(tot_llr, 3),
                                gap_bp=max(0, gap),
                                min_arm_llr=round(min_a_llr, 3),
                                polarity=polarity,
                            )
                            min_ex = min(l_ex, r_ex)
                            bal = scar.balanced_score
                            if (
                                best_cand is None
                                or bal > best_cand[0] + 1e-6
                                or (
                                    abs(bal - best_cand[0]) <= 1e-6
                                    and (
                                        tot_llr > best_cand[1] + 1e-6
                                        or (
                                            abs(tot_llr - best_cand[1]) <= 1e-6
                                            and (
                                                min_ex > best_cand[2]
                                                or (min_ex == best_cand[2] and rep_left < best_cand[3].left_motif)
                                            )
                                        )
                                    )
                                )
                            ):
                                best_cand = (bal, tot_llr, min_ex, scar)
            if best_cand is not None:
                period_scars.append(best_cand[3])

    if not period_scars:
        return []

    # Stage 3: Deduplicate overlapping scars across periods (preferring fundamental harmonic divisor,
    # otherwise picking the strictly highest balanced_score / llr_score so true period p beats p-1)
    period_scars.sort(key=lambda s: (s.period, -s.balanced_score, -s.llr_score, s.start, s.end, s.left_motif))
    deduped: list[DeNovoH2HScar] = []
    for cand in period_scars:
        replaced = False
        skip = False
        for i, prev in enumerate(deduped):
            ov = max(0, min(cand.end, prev.end) - max(cand.start, prev.start))
            min_len = max(1, min(cand.length, prev.length))
            if ov >= 0.50 * min_len or abs(cand.junction_bp - prev.junction_bp) <= 500:
                # Same physical scar detected under two periods or overlapping sub-windows
                if prev.period == cand.period:
                    if (cand.balanced_score, cand.llr_score) > (prev.balanced_score, prev.llr_score):
                        deduped[i] = cand
                        replaced = True
                    else:
                        skip = True
                elif cand.period % prev.period == 0:
                    # `cand` is an exact harmonic multiple of `prev` (e.g. p=12 of p=6) -> keep fundamental
                    skip = True
                elif (cand.balanced_score, cand.llr_score) > (prev.balanced_score, prev.llr_score):
                    deduped[i] = cand
                    replaced = True
                else:
                    skip = True
                break
        if not skip and not replaced:
            deduped.append(cand)

    deduped.sort(key=lambda s: (s.chr, s.start, s.end, s.period, s.left_motif))
    return deduped


def scan_de_novo_h2h_scars(
    sequences: dict[str, str],
    *,
    period_min: int = 5,
    period_max: int = 12,
    min_arm_units: int = 6,
    max_gap_bp: int = 500,
    min_llr: float = 42.0,
    max_block_bp: int = 25_000,
) -> list[DeNovoH2HScar]:
    """Discover head-to-head inverted tandem-repeat fusion scars across a genome without any motif prior.

    Scans all sequences across repeat periods ``[period_min, period_max]`` (default 5–12 bp),
    skips giant pericentromeric satellite arrays (``> max_block_bp``), rejects low-complexity
    microsatellites and >=80% AT/GC minisatellites (homopolymers, dinucleotides, trinucleotides,
    ``ACATAT``/``ACTATAT``/``AGGGC``/``AGCGG``), consolidates 1-mismatch transition variants into
    one canonical discovered motif, localizes exact base-level polarity-flip junction coordinates,
    and gates hits by balanced-arm Chernoff/KL log-likelihood ratio.
    """
    out: list[DeNovoH2HScar] = []
    for chr_id in sorted(sequences):
        seq = sequences[chr_id]
        if not seq:
            continue
        out.extend(
            _scan_de_novo_h2h_on_chr(
                chr_id,
                seq.upper(),
                period_min=period_min,
                period_max=period_max,
                min_arm_units=min_arm_units,
                max_gap_bp=max_gap_bp,
                min_llr=min_llr,
                max_block_bp=max_block_bp,
            )
        )
    return out


def _shannon_entropy(seq: str) -> float:
    counts = Counter(b for b in seq if b in "ACGT")
    total = sum(counts.values())
    if total == 0:
        return 0.0
    return -sum((v / total) * math.log2(v / total) for v in counts.values())


def _is_low_complexity_monomer(monomer: str) -> bool:
    if _shannon_entropy(monomer) < 1.5:
        return True
    for period in range(1, 13):
        if len(monomer) >= 3 * period:
            matches = sum(
                1 for a, b in zip(monomer[:-period], monomer[period:]) if a == b
            )
            if matches / (len(monomer) - period) >= 0.72:
                return True
    return False


def _monomer_probe_sets(
    monomers: list[str],
    probe_count: int,
    probe_k: int,
) -> dict[str, dict[int, frozenset[str]]]:
    """Evenly-sampled probe k-mers per monomer, with <=1-substitution
    neighbors (filtering out homopolymer/low-complexity probes when
    high-complexity alternatives exist)."""
    sets: dict[str, dict[int, frozenset[str]]] = {}
    for monomer in monomers:
        m = len(monomer)
        if m < probe_k:
            continue
        all_offsets = list(range(0, m - probe_k + 1))
        good_offsets = [
            off
            for off in all_offsets
            if not any(b * 5 in monomer[off : off + probe_k] for b in "ACGT")
            and _shannon_entropy(monomer[off : off + probe_k]) >= 1.3
        ]
        pool_offsets = good_offsets if len(good_offsets) >= probe_count else all_offsets
        step = max(1, len(pool_offsets) // max(1, probe_count))
        offsets = pool_offsets[::step][:probe_count]
        per_offset: dict[int, frozenset[str]] = {}
        for off in offsets:
            core = monomer[off : off + probe_k]
            neighbors = {core}
            for i in range(probe_k):
                for b in "ACGT":
                    if b != core[i]:
                        neighbors.add(core[:i] + b + core[i + 1 :])
            per_offset[off] = frozenset(neighbors)
        sets[monomer] = per_offset
    return sets


def _monomer_multi_array_scan(
    seq: str,
    monomers: list[str],
    min_units: int = 10,
    probe_count: int = 5,
    probe_k: int = 15,
    min_array_span_bp: int = 3000,
    merge_gap_bp: int = 10000,
) -> dict[str, list[ArrayRecord]]:
    """One shared probe scan for all monomers (bootstrap-friendly).

    Every probe k-mer of every monomer is found in a single pass over
    each strand; each hit votes for a monomer start under *its own*
    monomer's probe offset. Returns records per monomer. Records are
    gated by absolute instance count and span (real arrays are chimeric
    — satellite interspersed with transposons), never by density;
    density is reported as ``similarity``. Instance clusters separated
    by ≤ ``merge_gap_bp`` are merged into one array record: real
    satellite arrays are interrupted by transposon insertions at the
    kilobase scale, and a chain-gap at monomer scale would shatter them.
    """
    usable = [m for m in monomers if len(m) >= probe_k]
    if not usable or len(seq) < min_units * min(len(m) for m in usable):
        return {m: [] for m in monomers}
    probe_sets = _monomer_probe_sets(usable, probe_count, probe_k)

    # pool: kmer -> list of (monomer, offset)
    pool: dict[str, list[tuple[str, int]]] = {}
    for monomer, per_offset in probe_sets.items():
        for off, kmers in per_offset.items():
            for kmer in kmers:
                pool.setdefault(kmer, []).append((monomer, off))

    rc = str.maketrans("ACGTN", "TGCAN")
    starts: dict[str, list[int]] = {m: [] for m in usable}
    for strand, text in (("+", seq), ("-", seq.translate(rc)[::-1])):
        for kmer, users in pool.items():
            pos = text.find(kmer)
            if pos == -1:
                continue
            while pos != -1:
                for monomer, off in users:
                    if strand == "+":
                        starts[monomer].append(pos - off)
                    else:
                        starts[monomer].append(len(seq) - (pos - off) - len(monomer))
                pos = text.find(kmer, pos + 1)

    out: dict[str, list[ArrayRecord]] = {}
    for monomer in monomers:
        monomer_starts = sorted(set(starts.get(monomer, ())))
        m = len(monomer)
        records: list[ArrayRecord] = []
        cluster_gap = m + m // 2
        clusters: list[list[int]] = []
        for pos in monomer_starts:
            if clusters and pos - clusters[-1][-1] <= cluster_gap:
                clusters[-1].append(pos)
            else:
                clusters.append([pos])
        for cluster in clusters:
            dedup: list[int] = []
            for pos in cluster:
                if not dedup or pos - dedup[-1] >= m // 2:
                    dedup.append(pos)
            # no gating here: transposon interruptions shatter arrays into
            # small clusters that only pass the gates after the merge
            density = len(dedup) / max(1, (dedup[-1] + m - dedup[0]) / m)
            records.append(
                ArrayRecord(
                    chr="",
                    start=dedup[0],
                    end=dedup[-1] + m,
                    motif=monomer,
                    strand="+",
                    n_units=len(dedup),
                    n_exact_units=sum(seq[p : p + m] == monomer for p in dedup),
                    kind="centromere_candidate",
                    source="monomer_scan",
                    similarity=min(1.0, density),
                )
            )
        # second-level merge: absorb transposon-interrupted gaps, THEN gate
        merged: list[ArrayRecord] = []
        for rec in records:
            if (
                merged
                and rec.start - merged[-1].end <= merge_gap_bp
                and rec.motif == merged[-1].motif
            ):
                prev = merged[-1]
                total_units = prev.n_units + rec.n_units
                span = rec.end - prev.start
                merged[-1] = ArrayRecord(
                    chr="",
                    start=prev.start,
                    end=rec.end,
                    motif=prev.motif,
                    strand="+",
                    n_units=total_units,
                    n_exact_units=prev.n_exact_units + rec.n_exact_units,
                    kind="centromere_candidate",
                    source="monomer_scan",
                    similarity=min(1.0, total_units / max(1, span / m)),
                )
            else:
                merged.append(rec)
        out[monomer] = [
            r
            for r in merged
            if r.n_units >= min_units and (r.end - r.start) >= min_array_span_bp
        ]
    return out


def _tandem_periodicity_regions(seq: str) -> list[tuple[int, int, int]]:
    """Generic satellite-array detector: byte-compare the sequence with
    itself shifted by each period; runs of self-equality over valid ACGT
    bases are tandem arrays (N-gaps are excluded). Returns (start, end,
    period) on the forward strand."""
    found: list[tuple[int, int, int]] = []
    bases = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    valid = _BASE_LUT[bases] < 4
    n = len(bases)
    for period in _PERIODS:
        if n <= period * _GENERIC_MIN_UNITS:
            continue
        eq = (bases[:-period] == bases[period:]) & valid[:-period] & valid[period:]
        idx = np.flatnonzero(eq)
        if len(idx) == 0:
            continue
        # group consecutive positions into runs
        breaks = np.flatnonzero(np.diff(idx) != 1)
        starts = np.concatenate(([0], breaks + 1))
        ends = np.concatenate((breaks, [len(idx) - 1]))
        for s, e in zip(starts, ends):
            first, last = int(idx[s]), int(idx[e])
            span_units = (last - first) // period + 1
            if (
                span_units * period >= _GENERIC_MIN_ARRAY_BP
                and span_units >= _GENERIC_MIN_UNITS
            ):
                found.append((int(first), int(last + period + 1), period))
    return found


def _discover_period_windows(
    seq: str,
    period_min: int,
    period_max: int,
    k: int = 11,
    window_bp: int = 50_000,
) -> list[tuple[int, int, int, int]]:
    """Vectorized k-mer spacing periodicity spectrum over non-N sequence windows.

    Returns ``(start, end, dominant_period, peak_count)`` for windows whose
    inter-kmer spacing histogram exhibits a sharp tandem-satellite peak in
    ``[period_min, period_max]``.
    """
    arr = _BASE_LUT[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]
    n = len(arr)
    min_valid = min(5_000, max(1_500, period_min * 10))
    if n < min_valid:
        return []
    mask = (1 << (2 * k)) - 1
    hits: list[tuple[int, int, int, int]] = []
    for start in range(0, n, window_bp):
        end = min(n, start + window_bp)
        sub = arr[start:end]
        m = len(sub)
        if m < min_valid or int(np.sum(sub < 4)) < min_valid:
            continue
        h = np.zeros(m - k + 1, dtype=np.uint32)
        ok = np.ones(m - k + 1, dtype=bool)
        for j in range(k):
            sl = sub[j : j + m - k + 1]
            ok &= sl < 4
            h = ((h << 2) | sl.astype(np.uint32)) & mask
        pos = np.flatnonzero(ok)
        if len(pos) < min_valid // 2:
            continue
        hk = h[pos]
        order = np.argsort(hk, kind="mergesort")
        hk_s = hk[order]
        pos_s = pos[order]
        same = hk_s[1:] == hk_s[:-1]
        diffs = pos_s[1:][same] - pos_s[:-1][same]
        in_range = diffs[(diffs >= period_min) & (diffs <= period_max)]
        if len(in_range) < 120:
            continue
        counts = np.bincount(in_range, minlength=period_max + 1)[period_min:]
        smooth = counts.copy()
        if len(smooth) > 1:
            smooth[1:] += counts[:-1]
            smooth[:-1] += counts[1:]
        best_idx = int(np.argmax(smooth))
        best_p = period_min + best_idx
        best_cnt = int(smooth[best_idx])
        # Collapse exact 2x/3x dimer/trimer harmonics when the fundamental
        # monomer peak is strongly present.
        for div in (2, 3):
            sub_p = round(best_p / div)
            if (
                period_min <= sub_p <= period_max
                and smooth[sub_p - period_min] >= 0.40 * best_cnt
            ):
                best_p = sub_p
                best_cnt = int(smooth[sub_p - period_min])
                break
        bg = max(1.0, (int(counts.sum()) - best_cnt) / max(1, len(counts) - 3))
        tiny = int(np.sum((diffs >= 1) & (diffs <= 20)))
        if best_cnt >= 200 and best_cnt >= max(8.0 * bg, 0.5 * tiny):
            hits.append((start, end, best_p, best_cnt))
    return hits


def _extract_consensus_monomer(
    sequences: dict[str, str],
    top_windows: list[tuple[str, int, int, int, int]],
    period: int,
    k: int = 12,
) -> str | None:
    """Derive a majority-rule consensus monomer of length ``period`` from top windows."""
    anchor_counts: Counter[str] = Counter()
    slices_source: list[str] = []
    for chr_id, start, end, _p, _cnt in top_windows[:12]:
        sub = sequences[chr_id][start:end]
        slices_source.append(sub)
        arr = _BASE_LUT[np.frombuffer(sub.encode("ascii"), dtype=np.uint8)]
        valid = arr < 4
        for off in range(max(1, period - 1), period + 2):
            if len(arr) <= off + k:
                continue
            eq = (arr[:-off] == arr[off:]) & valid[:-off] & valid[off:]
            # Positions where k consecutive bases match at distance `off`
            cs = np.concatenate(([0], np.cumsum(eq, dtype=np.int32)))
            runs = np.flatnonzero((cs[k:] - cs[:-k]) == k)
            for idx in runs[::2]:
                anchor_counts[sub[int(idx) : int(idx) + k]] += 1
    if not anchor_counts:
        return None
    ranked = sorted(anchor_counts.items(), key=lambda kv: (-kv[1], kv[0]))[:10]
    for anchor, cnt in ranked:
        if cnt < 5:
            break
        units: list[str] = []
        for sub in slices_source:
            pos = sub.find(anchor)
            while pos != -1 and pos + period <= len(sub):
                unit = sub[pos : pos + period]
                if not (set(unit) - set("ACGT")):
                    units.append(unit)
                pos = sub.find(anchor, pos + max(1, period - 10))
            if len(units) >= 300:
                break
        if len(units) < 10:
            continue
        mat = np.frombuffer("".join(units[:300]).encode("ascii"), dtype=np.uint8).reshape(
            -1, period
        )
        cons: list[str] = []
        agree_sum = 0.0
        for col in range(period):
            vals = _BASE_LUT[mat[:, col]]
            bc = np.bincount(vals[vals < 4], minlength=4)
            best_b = int(np.argmax(bc))
            cons.append(_BASES[best_b])
            agree_sum += bc[best_b] / max(1, int(bc.sum()))
        monomer = "".join(cons)
        if (agree_sum / period) >= 0.65 and not _is_low_complexity_monomer(monomer):
            return monomer
    return None


def _scan_monomer_in_region(
    seq: str,
    monomer: str,
    offset_base: int,
    min_units: int = 10,
    min_span_bp: int = 3_000,
    merge_gap_bp: int = 10_000,
) -> list[ArrayRecord]:
    """Fast high-complexity probe scan of one monomer across a candidate slice."""
    m = len(monomer)
    probe_k = min(12, m)
    step = max(1, (m - probe_k) // 10)
    probes: list[tuple[int, str]] = []
    for off in range(0, m - probe_k + 1, step):
        km = monomer[off : off + probe_k]
        if any(b * 5 in km for b in "ACGT") or _shannon_entropy(km) < 1.3:
            continue
        probes.append((off, km))
        if len(probes) >= 8:
            break
    if not probes:
        return []

    rc = str.maketrans("ACGTN", "TGCAN")
    starts: list[int] = []
    for strand, text in (("+", seq), ("-", seq.translate(rc)[::-1])):
        for off, km in probes:
            pos = text.find(km)
            while pos != -1:
                if strand == "+":
                    starts.append(pos - off)
                else:
                    starts.append(len(seq) - (pos - off) - m)
                pos = text.find(km, pos + 1)
    if not starts:
        return []

    starts = sorted(set(starts))
    cluster_gap = m + m // 2
    clusters: list[list[int]] = []
    for pos in starts:
        if clusters and pos - clusters[-1][-1] <= cluster_gap:
            clusters[-1].append(pos)
        else:
            clusters.append([pos])

    raw: list[ArrayRecord] = []
    for cl in clusters:
        dedup: list[int] = []
        for pos in cl:
            if not dedup or pos - dedup[-1] >= m // 2:
                dedup.append(pos)
        s_rel = max(0, dedup[0])
        e_rel = min(len(seq), dedup[-1] + m)
        exact = sum(
            1 for p in dedup if 0 <= p and p + m <= len(seq) and seq[p : p + m] == monomer
        )
        density = len(dedup) / max(1.0, (e_rel - s_rel) / m)
        raw.append(
            ArrayRecord(
                chr="",
                start=offset_base + s_rel,
                end=offset_base + e_rel,
                motif=monomer,
                strand="+",
                n_units=len(dedup),
                n_exact_units=exact,
                kind="centromere_candidate",
                source="de_novo_satellite",
                similarity=min(1.0, density),
            )
        )

    merged: list[ArrayRecord] = []
    for rec in raw:
        if merged and rec.start - merged[-1].end <= merge_gap_bp:
            prev = merged[-1]
            total_units = prev.n_units + rec.n_units
            new_end = max(prev.end, rec.end)
            merged[-1] = ArrayRecord(
                chr="",
                start=prev.start,
                end=new_end,
                motif=monomer,
                strand="+",
                n_units=total_units,
                n_exact_units=prev.n_exact_units + rec.n_exact_units,
                kind="centromere_candidate",
                source="de_novo_satellite",
                similarity=min(1.0, total_units / max(1.0, (new_end - prev.start) / m)),
            )
        else:
            merged.append(rec)

    eff_min_span = min(min_span_bp, min_units * m)
    return [
        r
        for r in merged
        if r.n_units >= min_units and (r.end - r.start) >= eff_min_span
    ]


def _scan_de_novo_satellites(
    sequences: dict[str, str],
    cfg: EvidenceConfig,
) -> list[ArrayRecord]:
    """Genome-wide de novo tandem satellite discovery and candidate array scan.

    Identifies species-specific tandem satellite monomer periods in
    ``[cfg.cen_period_min, cfg.cen_period_max]`` without requiring a prior
    monomer (e.g. CEN180), derives consensus monomers, and scans candidate
    satellite intervals. Families localized strictly to chromosome tips
    (``median edge_frac < cfg.cen_subtelomere_edge_frac`` on >=1 Mb
    chromosomes) are labeled ``subtelomere_candidate`` rather than
    ``centromere_candidate``.
    """
    all_wins: list[tuple[str, int, int, int, int]] = []
    chr_intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for chr_id in sorted(sequences):
        seq = sequences[chr_id]
        n = len(seq)
        for s, e, period, cnt in _discover_period_windows(
            seq, cfg.cen_period_min, cfg.cen_period_max
        ):
            all_wins.append((chr_id, s, e, period, cnt))
            chr_intervals[chr_id].append((max(0, s - 25_000), min(n, e + 25_000)))
    if not all_wins:
        return []

    merged_intervals: dict[str, list[tuple[int, int]]] = {}
    for chr_id, ivs in chr_intervals.items():
        ivs.sort()
        cur: list[list[int]] = [list(ivs[0])]
        for s, e in ivs[1:]:
            if s <= cur[-1][1]:
                cur[-1][1] = max(cur[-1][1], e)
            else:
                cur.append([s, e])
        merged_intervals[chr_id] = [(s, e) for s, e in cur]

    period_scores: Counter[int] = Counter()
    for _cid, _s, _e, period, cnt in all_wins:
        period_scores[period] += cnt

    clusters: list[int] = []
    for period, _score in sorted(
        period_scores.items(), key=lambda kv: (-kv[1], kv[0])
    ):
        if any(
            abs(period - cp) <= 4
            or abs(period - 2 * cp) <= 6
            or abs(2 * period - cp) <= 6
            for cp in clusters
        ):
            continue
        clusters.append(period)
        if len(clusters) >= cfg.cen_de_novo_max_families:
            break

    discovered: list[str] = []
    for cp in clusters:
        cwins = sorted(
            [w for w in all_wins if abs(w[3] - cp) <= 3],
            key=lambda w: (-w[4], w[0], w[1]),
        )
        monomer = _extract_consensus_monomer(sequences, cwins, cp)
        if monomer and monomer not in discovered:
            discovered.append(monomer)

    out: list[ArrayRecord] = []
    for monomer in discovered:
        fam_records: list[ArrayRecord] = []
        edge_fracs: list[float] = []
        for chr_id in sorted(merged_intervals):
            seq = sequences[chr_id]
            chr_len = len(seq)
            chr_recs: list[ArrayRecord] = []
            for s, e in merged_intervals[chr_id]:
                for rec in _scan_monomer_in_region(
                    seq[s:e], monomer, s, min_units=cfg.cen_min_units
                ):
                    rec.chr = chr_id
                    chr_recs.append(rec)
            if chr_recs:
                fam_records.extend(chr_recs)
                if chr_len >= 1_000_000:
                    best = max(chr_recs, key=lambda r: r.n_units)
                    mid = 0.5 * (best.start + best.end) / chr_len
                    edge_fracs.append(min(mid, 1.0 - mid))
        if not fam_records:
            continue
        is_subtelomeric = (
            bool(edge_fracs)
            and float(np.median(edge_fracs)) < cfg.cen_subtelomere_edge_frac
        )
        if is_subtelomeric:
            for rec in fam_records:
                rec.kind = "subtelomere_candidate"
        out.extend(fam_records)
    return out


def _merge_regions(
    regions: list[tuple[int, int, int]]
) -> list[tuple[int, int, int]]:
    if not regions:
        return []
    regions = sorted(regions)
    merged = [regions[0]]
    for start, end, period in regions[1:]:
        m_start, m_end, _m_period = merged[-1]
        if start <= m_end:
            merged[-1] = (m_start, max(m_end, end), _m_period)
        else:
            merged.append((start, end, period))
    return merged


def _dominant_unit(seq: str, start: int, end: int, period: int) -> str:
    from collections import Counter

    units = [
        seq[i : i + period]
        for i in range(start, min(end, start + 20_000) - period + 1, period)
    ]
    if not units:
        return ""
    return Counter(units).most_common(1)[0][0]


_N_GAP_RE = re.compile(r"[Nn]{10,}")
_NCBI_SEQ_ROLES = frozenset(
    {
        "assembled-molecule",
        "unlocalized-scaffold",
        "unplaced-scaffold",
        "alt-scaffold",
        "fix-patch",
        "novel-patch",
    }
)
_ORGANELLAR_LOCS = frozenset(
    {"mitochondrion", "chloroplast", "plastid", "apicoplast"}
)
_ORGANELLAR_MOLS = frozenset({"MT", "MITO", "CHRM", "PT", "CP", "PLTD"})
_CHR_MAP_SRC_HEADERS = frozenset(
    {"source_chr", "fasta_chr", "raw_chr", "seqid", "accession", "from"}
)
_CHR_MAP_DST_HEADERS = frozenset(
    {"coll_chr", "bed_chr", "target_chr", "chr", "chrom", "label", "to"}
)


def load_evidence_chr_map(path: str | Path) -> dict[str, str]:
    """Load a FASTA-seqid -> canonical-chromosome-label crosswalk as literal text.

    Supports both:
    * **NCBI ``assembly_report.txt``**: maps nuclear ``assembled-molecule``
      ``Chromosome`` rows (both ``RefSeq-Accn`` and ``GenBank-Accn`` ->
      ``Assigned-Molecule``), dropping organellar molecules; falls back to
      scaffold rows when the assembly contains zero chromosome-level rows.
    * **Two-column TSV**: headered (``source_chr\\tcoll_chr``,
      ``fasta_chr\\tbed_chr``, …) or headerless ``raw_id\\tcanonical_chr``.
    """
    rows: list[list[str]] = []
    is_ncbi_report = False
    with open(path, encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("#"):
                if "Sequence-Role" in line and "Assigned-Molecule" in line:
                    is_ncbi_report = True
                continue
            parts = line.split("\t")
            rows.append(parts)
            if len(parts) >= 7 and parts[1].strip() in _NCBI_SEQ_ROLES:
                is_ncbi_report = True

    if not rows:
        return {}

    if is_ncbi_report:
        chrom_map: dict[str, str] = {}
        scaf_map: dict[str, str] = {}
        for parts in rows:
            if len(parts) < 7:
                continue
            _seq_name, seq_role, assigned_mol, loc_type, gb_acc, _rel, rs_acc = (
                p.strip() for p in parts[:7]
            )
            if (
                loc_type.lower() in _ORGANELLAR_LOCS
                or assigned_mol.upper() in _ORGANELLAR_MOLS
            ):
                continue
            accs = [a for a in (rs_acc, gb_acc) if a and a.lower() != "na"]
            if not accs:
                continue
            if seq_role == "assembled-molecule" and loc_type == "Chromosome":
                if assigned_mol and assigned_mol.lower() != "na":
                    for acc in accs:
                        chrom_map[acc] = assigned_mol
            elif seq_role in (
                "unplaced-scaffold",
                "unlocalized-scaffold",
                "assembled-molecule",
            ):
                fallback_acc = rs_acc if (rs_acc and rs_acc.lower() != "na") else gb_acc
                label = (
                    assigned_mol
                    if (
                        seq_role == "assembled-molecule"
                        and assigned_mol
                        and assigned_mol.lower() != "na"
                    )
                    else fallback_acc
                )
                for acc in accs:
                    scaf_map[acc] = label
        return chrom_map if chrom_map else scaf_map

    mapping: dict[str, str] = {}
    start_idx = 0
    if (
        len(rows[0]) >= 2
        and rows[0][0].strip().lower() in _CHR_MAP_SRC_HEADERS
        and rows[0][1].strip().lower() in _CHR_MAP_DST_HEADERS
    ):
        start_idx = 1
    for parts in rows[start_idx:]:
        if len(parts) < 2:
            continue
        src = parts[0].strip()
        dst = parts[1].strip()
        if src and dst:
            mapping[src] = dst
    return mapping


def _n_gap_stats(seq: str) -> tuple[int, int]:
    n_runs = sum(1 for _ in _N_GAP_RE.finditer(seq))
    n_bases = seq.count("N") + seq.count("n")
    return n_runs, n_bases


def scan_genome(
    fasta_path: str | Path,
    cfg: EvidenceConfig,
    bed_path: str | Path | None = None,
    *,
    chr_map: dict[str, str] | str | Path | None = None,
    bed_chromosomes_only: bool = False,
) -> EvidenceReport:
    """Scan one genome FASTA and build the evidence report.

    ``bed_path`` (simplified-GFF bed TSV) feeds the per-chromosome gene
    counts in the QC table — never the array detection. Optional ``chr_map``
    (mapping dict or path to a 2-column TSV / NCBI ``assembly_report.txt``)
    translates raw FASTA sequence IDs into canonical literal BED chromosome
    labels; ``bed_chromosomes_only=True`` restricts scanning to chromosomes
    present in ``bed_path`` (or mapped targets in ``chr_map`` when no BED is
    supplied).
    """
    report = EvidenceReport(genome=cfg.genome_label)
    gene_counts: dict[str, int] = {}
    if bed_path is not None:
        with open(bed_path, encoding="utf-8") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                chrom = (row.get("chr") or row.get("chrom") or "").strip()
                if chrom:
                    gene_counts[chrom] = gene_counts.get(chrom, 0) + 1

    resolved_chr_map: dict[str, str] | None
    if chr_map is None or isinstance(chr_map, dict):
        resolved_chr_map = chr_map
    else:
        resolved_chr_map = load_evidence_chr_map(chr_map)

    keep_chroms: set[str] | None = None
    if bed_chromosomes_only:
        if gene_counts:
            keep_chroms = set(gene_counts.keys())
        elif resolved_chr_map:
            keep_chroms = set(resolved_chr_map.values())

    from pancake.sim.mockblast import read_fasta

    sequences = {
        k: v.upper()
        for k, v in read_fasta(
            fasta_path,
            chr_map=resolved_chr_map,
            keep_chroms=keep_chroms,
        ).items()
    }
    terminus_asserted = (cfg.assembly_level or "").lower() in _TERMINAL_LEVELS

    if cfg.telomere_motif == "AUTO":
        inferred, end_counts = infer_telomere_motif(
            sequences, min_units=cfg.telomere_min_units
        )
        report.inferred_telomere_end_counts = dict(end_counts)
        if inferred is not None:
            active_telomere_motif = inferred
            report.inferred_telomere_motif = inferred
        else:
            active_telomere_motif = "TTTAGGG"
            msg = (
                f"evidence ({cfg.genome_label}): telomere_motif='auto' found no canonical "
                "or de novo terminal telomere repeats; falling back to 'TTTAGGG' "
                "(pass --telomere-motif explicitly)"
            )
            logger.warning("%s", msg)
            warnings.warn(msg, UserWarning, stacklevel=2)
    else:
        active_telomere_motif = cfg.telomere_motif
    report.telomere_motif_used = active_telomere_motif
    eff_its_mismatch = min(cfg.its_max_unit_mismatch, max(0, len(active_telomere_motif) - 1))

    de_novo_by_chr: dict[str, list[ArrayRecord]] = defaultdict(list)
    if cfg.cen_de_novo:
        for rec in _scan_de_novo_satellites(sequences, cfg):
            de_novo_by_chr[rec.chr].append(rec)

    for chr_id in sorted(sequences.keys()):
        seq = sequences[chr_id]

        # Keep short terminal arrays as unknown evidence; internal candidates
        # obey the independent ITS unit, exact-seed, and purity thresholds.
        chr_telo_its: list[ArrayRecord] = []
        records = _scan_motif_arrays(
            seq,
            active_telomere_motif,
            1,
            eff_its_mismatch,
            internal_min_units=cfg.its_min_units,
        )
        for rec in records:
            if rec.kind == "its_candidate" and (
                rec.n_units < cfg.its_min_units
                or rec.n_exact_units < cfg.its_min_exact_units
                or rec.purity < cfg.its_min_purity
            ):
                continue
            rec.chr = chr_id
            if rec.kind == "telomere_terminal" and rec.n_units < cfg.telomere_min_units:
                rec.status = STATUS_UNKNOWN
            chr_telo_its.append(rec)

        near_terminal: set[str] = set()
        for side in ("left", "right"):
            approximate = _approximate_terminal_array(
                seq, active_telomere_motif, eff_its_mismatch, side
            )
            if approximate is None:
                continue
            approximate.chr = chr_id
            if approximate.kind == "telomere_terminal":
                at_end = (
                    (lambda r: r.start == 0)
                    if side == "left"
                    else (lambda r: r.end == len(seq))
                )
                existing = [
                    r
                    for r in chr_telo_its
                    if r.kind == "telomere_terminal" and at_end(r)
                ]
                longest = max((r.length for r in existing), default=0)
                if approximate.length >= longest:
                    chr_telo_its = [
                        r
                        for r in chr_telo_its
                        if not (r.kind == "telomere_terminal" and at_end(r))
                    ]
                    chr_telo_its.append(approximate)
            else:
                near_terminal.add(side)
                if not any(
                    r.kind == "its_candidate"
                    and r.start <= approximate.start
                    and r.end >= approximate.end
                    for r in chr_telo_its
                ):
                    chr_telo_its.append(approximate)

        if cfg.its_degraded:
            chr_telo_its, degraded_its = _scan_degraded_its(
                seq,
                active_telomere_motif,
                cfg,
                eff_its_mismatch,
                chr_telo_its,
                chr_id=chr_id,
            )
            chr_telo_its.extend(degraded_its)

        if cfg.de_novo_h2h:
            chr_scars = _scan_de_novo_h2h_on_chr(
                chr_id,
                seq,
                period_min=cfg.de_novo_h2h_period_min,
                period_max=cfg.de_novo_h2h_period_max,
                min_arm_units=cfg.de_novo_h2h_min_arm_units,
                max_gap_bp=cfg.de_novo_h2h_max_gap_bp,
                min_llr=cfg.de_novo_h2h_min_llr,
                max_block_bp=cfg.de_novo_h2h_max_block_bp,
            )
            report.de_novo_h2h_scars.extend(chr_scars)
            # Emit directional ITS arm records for motif-free H2H scars not already
            # covered by motif-driven ITS records (preserving +/- strand schema).
            for scar in chr_scars:
                if scar.length > 25_000:
                    continue  # sprawling pericentromeric satellite array, keep in de_novo_h2h_scars only
                # Canonicalize motif to G-rich strand when G != C so events.py
                # distinguishes head-to-head (+ -> -) from tail-to-tail (- -> +).
                if scar.polarity == "tail_to_tail_c_rich":
                    arm_motif = scar.right_motif
                    left_strand, right_strand = "-", "+"
                else:
                    arm_motif = scar.left_motif
                    left_strand, right_strand = "+", "-"
                arm_motif_rot = _canonical_rotation(arm_motif)
                already_has_left = any(
                    r.kind == "its_candidate"
                    and r.strand == left_strand
                    and _canonical_rotation(r.motif) == arm_motif_rot
                    and max(0, min(r.end, scar.left_end) - max(r.start, scar.left_start))
                    >= 0.50 * max(1, scar.left_end - scar.left_start)
                    for r in chr_telo_its
                )
                already_has_right = any(
                    r.kind == "its_candidate"
                    and r.strand == right_strand
                    and _canonical_rotation(r.motif) == arm_motif_rot
                    and max(0, min(r.end, scar.right_end) - max(r.start, scar.right_start))
                    >= 0.50 * max(1, scar.right_end - scar.right_start)
                    for r in chr_telo_its
                )
                if not already_has_left:
                    chr_telo_its.append(
                        ArrayRecord(
                            chr=chr_id,
                            start=scar.left_start,
                            end=scar.left_end,
                            motif=arm_motif,
                            strand=left_strand,
                            n_units=scar.left_units,
                            n_exact_units=scar.left_exact_units,
                            kind="its_candidate",
                            source="de_novo_h2h",
                            similarity=scar.left_similarity,
                        )
                    )
                if not already_has_right:
                    chr_telo_its.append(
                        ArrayRecord(
                            chr=chr_id,
                            start=scar.right_start,
                            end=scar.right_end,
                            motif=arm_motif,
                            strand=right_strand,
                            n_units=scar.right_units,
                            n_exact_units=scar.right_exact_units,
                            kind="its_candidate",
                            source="de_novo_h2h",
                            similarity=scar.right_similarity,
                        )
                    )

        report.arrays.extend(chr_telo_its)

        # centromere candidates
        if cfg.cen_monomer:
            cen_records = _scan_motif_arrays(
                seq,
                cfg.cen_monomer.upper(),
                cfg.cen_min_units,
                cfg.its_max_unit_mismatch,
            )
            for rec in cen_records:
                rec.chr = chr_id
                rec.kind = "centromere_candidate"
            report.arrays.extend(cen_records)
            # satellite monomers vary (~85-95% identity, indels) and
            # per-chromosome families differ (Chr2's CEN180 variant is
            # invisible to Chr1's monomer) — monomer-start voting over
            # probe hits, with budgeted bootstrap rounds where each
            # detected array seeds a shared multi-monomer rescan.
            seen_monomers = {cfg.cen_monomer.upper()}
            monomers = [cfg.cen_monomer.upper()]
            for _round in range(max(0, cfg.cen_bootstrap_rounds) + 1):
                by_monomer = _monomer_multi_array_scan(
                    seq, monomers, min_units=cfg.cen_min_units
                )
                fresh_leads: list[str] = []
                for monomer, records in by_monomer.items():
                    for rec in records:
                        rec.chr = chr_id
                        # skip records already covered by an earlier scan
                        if any(
                            e.chr == chr_id
                            and e.source == "monomer_scan"
                            and max(rec.start, e.start) < min(rec.end, e.end)
                            for e in report.arrays
                        ):
                            continue
                        report.arrays.append(rec)
                        lead = seq[rec.start : rec.start + len(cfg.cen_monomer)]
                        if (
                            lead not in seen_monomers
                            and set(lead) <= set("ACGT")
                            and len(fresh_leads) < 8
                        ):
                            seen_monomers.add(lead)
                            fresh_leads.append(lead)
                if not fresh_leads:
                    break
                monomers = fresh_leads
        regions = _merge_regions(_tandem_periodicity_regions(seq))
        for start, end, period in regions:
            unit = _dominant_unit(seq, start, end, period)
            if cfg.cen_monomer and unit == cfg.cen_monomer.upper():
                continue  # already reported by the monomer-driven scan
            report.arrays.append(
                ArrayRecord(
                    chr=chr_id,
                    start=start,
                    end=end,
                    motif=unit,
                    strand="+",
                    n_units=(end - start) // max(1, period),
                    n_exact_units=0,
                    kind="centromere_candidate",
                    source="tandem_periodicity",
                )
            )
        for rec in de_novo_by_chr.get(chr_id, ()):
            if rec.kind == "centromere_candidate" and any(
                e.chr == chr_id
                and e.source == "monomer_scan"
                and max(rec.start, e.start) < min(rec.end, e.end)
                for e in report.arrays
            ):
                continue
            report.arrays.append(rec)

        # terminal telomere status + QC
        left = [r for r in report.telomeres() if r.chr == chr_id and r.start == 0]
        right = [
            r for r in report.telomeres() if r.chr == chr_id and r.end == len(seq)
        ]

        left_gap = seq.startswith("N" * 10)
        right_gap = seq.endswith("N" * 10)
        for rec in left:
            if left_gap:
                rec.status = STATUS_UNKNOWN
        for rec in right:
            if right_gap:
                rec.status = STATUS_UNKNOWN

        def terminal_status(
            records: list[ArrayRecord], gap: bool, near_supported: bool
        ) -> str:
            if gap:
                return STATUS_UNKNOWN
            if any(r.status == STATUS_PRESENT for r in records):
                return STATUS_PRESENT
            if near_supported or any(r.status == STATUS_UNKNOWN for r in records):
                return STATUS_UNKNOWN
            return STATUS_ABSENT if terminus_asserted else STATUS_UNKNOWN

        telo_l = terminal_status(left, left_gap, "left" in near_terminal)
        telo_r = terminal_status(right, right_gap, "right" in near_terminal)
        n_runs, n_bases = _n_gap_stats(seq)
        report.qc.append(
            ChrQC(
                chr=chr_id,
                length=len(seq),
                n_genes=gene_counts.get(chr_id),
                n_n_gaps=n_runs,
                n_n_bases=n_bases,
                telomere_left=telo_l,
                telomere_right=telo_r,
            )
        )

    if cfg.telomere_motif != "AUTO" and not report.telomeres():
        inferred_alt, end_counts = infer_telomere_motif(
            sequences, min_units=cfg.telomere_min_units
        )
        if (
            inferred_alt is not None
            and inferred_alt != active_telomere_motif
            and end_counts.get(inferred_alt, 0) >= 2
        ):
            report.inferred_telomere_motif = inferred_alt
            msg = (
                f"evidence ({cfg.genome_label}): 0 terminal telomeres matched "
                f"motif {active_telomere_motif!r}, whereas canonical motif "
                f"{inferred_alt!r} matched {end_counts[inferred_alt]} physical ends; "
                f"pass --telomere-motif {inferred_alt} or --telomere-motif auto"
            )
            logger.warning("%s", msg)
            warnings.warn(msg, UserWarning, stacklevel=2)

    n_arrays = len(report.arrays)
    logger.info(
        "evidence: %s — %d array records (%d telomere, %d ITS, %d centromere)",
        cfg.genome_label,
        n_arrays,
        len(report.telomeres()),
        len(report.its()),
        len(report.centromeres()),
    )
    return report


# ------------------------------------------------------------------ output
def write_telomeres_bed(report: EvidenceReport, path: str | Path) -> None:
    """Extended BED of terminal arrays, including status and source.

    Columns are chr/start/end/name/motif/strand/n_units/purity/status/source;
    coordinates are always 0-based half-open.
    """
    lines = []
    for rec in sorted(
        report.telomeres(),
        key=lambda r: (r.chr, r.start, r.end, r.motif, r.strand, r.source),
    ):
        label = (
            f"telomere_{rec.evidence_id()}_strand{rec.strand}_"
            f"units{rec.n_units}"
        )
        lines.append(
            f"{rec.chr}\t{rec.start}\t{rec.end}\t{label}\t{rec.motif}\t"
            f"{rec.strand}\t{rec.n_units}\t{rec.purity:.3f}\t"
            f"{rec.status}\t{rec.source}\n"
        )
    Path(path).write_text("".join(lines), encoding="utf-8")


def _header(columns: list[str]) -> str:
    return "\t".join(columns) + "\n"


def write_arrays_tsv(
    records: list[ArrayRecord],
    path: str | Path,
    columns: list[str],
    genome: str,
) -> None:
    lines = [_header(columns)]
    for rec in sorted(
        records,
        key=lambda r: (r.chr, r.start, r.end, r.motif, r.strand, r.kind, r.source),
    ):
        row = {
            "evidence_id": rec.evidence_id(),
            "genome": genome,
            "chr": rec.chr,
            "start": rec.start,
            "end": rec.end,
            "coordinate_system": COORDINATE_BP,
            "motif": rec.motif,
            "strand": rec.strand,
            "length": rec.length,
            "n_units": rec.n_units,
            "n_exact_units": rec.n_exact_units,
            "purity": f"{rec.purity:.3f}",
            "read_support": STATUS_UNKNOWN,
            "status": rec.status,
            "source": rec.source,
        }
        lines.append("\t".join(str(row[c]) for c in columns) + "\n")
    Path(path).write_text("".join(lines), encoding="utf-8")


ITS_COLUMNS = [
    "evidence_id", "genome", "chr", "start", "end", "coordinate_system",
    "motif", "strand", "length", "n_units", "n_exact_units", "purity",
    "read_support", "status", "source",
]
CENTROMERE_COLUMNS = [
    "evidence_id", "genome", "chr", "start", "end", "coordinate_system",
    "motif", "strand", "length", "n_units", "n_exact_units", "purity",
    "read_support", "status", "source",
]


def write_assembly_qc(report: EvidenceReport, path: str | Path) -> None:
    columns = [
        "genome", "chr", "length", "n_genes", "n_n_gaps", "n_n_bases",
        "telomere_left", "telomere_right", "coordinate_system",
    ]
    lines = [_header(columns)]
    for qc in sorted(report.qc, key=lambda q: q.chr):
        lines.append(
            "\t".join(
                str(x)
                for x in (
                    report.genome, qc.chr, qc.length,
                    "" if qc.n_genes is None else qc.n_genes,
                    qc.n_n_gaps, qc.n_n_bases,
                    qc.telomere_left, qc.telomere_right, COORDINATE_BP,
                )
            )
            + "\n"
        )
    Path(path).write_text("".join(lines), encoding="utf-8")
