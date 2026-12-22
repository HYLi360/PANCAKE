#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Ploidy geometry: dosage, copy depth and the WGD-invariant channels.

Whole-genome duplication is the one operation in the event model that
moves gene dosage.  Every structural event — inversion, fission, EEJ, NCF,
RCT — preserves the per-family copy vector exactly (ARCHITECTURE §2.2;
measured in ``experiments/sv_wgd_geometry``).  That asymmetry is what this
module makes usable:

* :func:`dosage_vector` — the observation that separates a ploidy shift
  from any structural event, so a dosage change can never be typed as a
  structural event and a structural event can never fake a WGD;
* :func:`copy_depth_status` — how many copies of a family a genome
  carries, stated against a declared epoch path with the same
  ``2 ** len(epoch_path)`` ceiling the family and atom layers use, and
  ``unknown`` when no annotation exists (never zero: §0.1, ``absent`` is
  not ``unknown``);
* :func:`wgd_invariant` — which channels a duplication leaves unchanged,
  so downstream code can tell "the evidence disappeared" apart from "the
  evidence was duplicated".

Nothing here infers a WGD from copy counts.  Copy number measures ploidy
*depth*; it does not date an event, and fractionation can return a
post-WGD genome to the pre-WGD count (``pancake.ancestral.nodes`` already
refuses the count heuristic when a ploidy annotation is present).
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from typing import Iterable, Mapping

__all__ = [
    "COPY_DEPTH_ABOVE_MODEL",
    "COPY_DEPTH_SINGLE",
    "COPY_DEPTH_UNKNOWN",
    "COPY_DEPTH_WITHIN_MODEL",
    "DosageProfile",
    "EVIDENCE_ABSENT",
    "EVIDENCE_PRESENT",
    "EVIDENCE_UNKNOWN",
    "STRUCTURAL_EVIDENCE_AXES",
    "copy_depth_status",
    "dosage_by_family",
    "dosage_vector",
    "evidence_reason",
    "evidence_status",
    "structural_evidence_axes",
    "wgd_invariant",
]

COPY_DEPTH_UNKNOWN = "unknown"
COPY_DEPTH_SINGLE = "single_copy"
COPY_DEPTH_WITHIN_MODEL = "within_declared_ploidy"
COPY_DEPTH_ABOVE_MODEL = "above_declared_ploidy"

EVIDENCE_PRESENT = "present"
EVIDENCE_ABSENT = "absent"
EVIDENCE_UNKNOWN = "unknown"

STRUCTURAL_EVIDENCE_AXES = ("telomere", "centromere", "its")
"""The three sequence-evidence channels the SV geometry reads.

They are evaluated independently of the gene-order axes: a telomere array
speaks to end integrity, a centromere marker to product type, an ITS scar
to a junction.  None of them sees content, so they filter and corroborate
rather than type an event.
"""

_STRUCTURAL_EVIDENCE_REASONS = {
    "telomere": (
        "terminal repeat arrays; a missing array is unknown end evidence, "
        "not proof that the chromosome end was never capped"
    ),
    "centromere": (
        "centromere markers; count separates mono-, di- and acentric "
        "products; no satellite array is not no centromere"
    ),
    "its": (
        "interstitial telomere signal at a junction; junction scars and "
        "buried donor caps are the same repeat evidence, and non-fusion "
        "sources exist"
    ),
}


def structural_evidence_axes() -> tuple[str, ...]:
    """The evidence channels the geometry prices, in stable order."""

    return STRUCTURAL_EVIDENCE_AXES


def evidence_reason(axis: str) -> str:
    """Why an evidence channel is read, and what its absence means."""

    return _STRUCTURAL_EVIDENCE_REASONS.get(
        axis, f"{axis} is not a declared structural-evidence channel"
    )


def evidence_status(observed: bool | None) -> str:
    """Map an observation to ``present`` / ``absent`` / ``unknown``.

    ``None`` is "not assessed" and must stay ``unknown`` (§0.1); only a
    completed scan that found nothing may return ``absent``.  Callers must
    not pass ``False`` for a missing track: missing is not evidence of
    absence.
    """

    if observed is None:
        return EVIDENCE_UNKNOWN
    return EVIDENCE_PRESENT if observed else EVIDENCE_ABSENT


def _gene_family(gene_id: str) -> str:
    """Leading-letters protochromosome letter of a gene id.

    Mirrors ``pancake.sim.model.gene_family`` and
    ``pancake.evaluate.replay._letter``: ``A17_c2`` -> ``A``.  Names that
    do not follow the simulator convention degrade to the whole name, so a
    foreign panel gets per-gene families instead of raising.
    """
    letters = []
    for character in gene_id.split("_")[0]:
        if character.isalpha():
            letters.append(character)
        else:
            break
    return "".join(letters) or gene_id


def dosage_by_family(
    sequences: Mapping[str, Mapping[str, Iterable[str]]]
) -> dict[str, Counter[str]]:
    """Per-genome family copy counts from ``genome -> chromosome -> genes``.

    ``sequences`` is the same shape ``multigenome.channels`` writes, so a
    caller can reuse the full or plain channel instead of re-reading beds.
    """
    result: dict[str, Counter[str]] = {}
    for genome, chromosomes in sequences.items():
        counter: Counter[str] = Counter()
        for genes in chromosomes.values():
            counter.update(_gene_family(str(gene)) for gene in genes)
        result[genome] = counter
    return result


def dosage_vector(
    dosage: Mapping[str, int] | Counter[str],
) -> tuple[tuple[str, int], ...]:
    """Stable, hashable, comparison-ready form of a dosage profile.

    Zero entries are dropped: a family absent from a genome has no copy,
    and keeping explicit zeros would let a caller mistake "not observed"
    for "measured zero" (§0.1).
    """
    return tuple(sorted((family, count) for family, count in dosage.items() if count))


@dataclass(frozen=True)
class DosageProfile:
    """A genome's family dosage plus the evidence class of that measurement."""

    genome: str
    counts: Mapping[str, int]
    status: str = "observed"

    @property
    def vector(self) -> tuple[tuple[str, int], ...]:
        return dosage_vector(self.counts)

    @property
    def total_genes(self) -> int:
        return sum(self.counts.values())

    @property
    def n_families(self) -> int:
        return len(self.counts)

    def multiples_of(
        self, other: "DosageProfile", tolerance: float = 0.05
    ) -> float | None:
        """Median copy ratio against another profile, or ``None``.

        A ploidy shift multiplies every family's count by the same factor,
        so the ratio is only meaningful when it is *common* across families
        with enough support.  Returned as a float for reporting; it is not
        an inference and the caller must not treat it as one.
        """
        shared = sorted(set(self.counts) & set(other.counts))
        if len(shared) < 3:
            return None
        ratios = [
            self.counts[family] / other.counts[family]
            for family in shared
            if other.counts[family]
        ]
        if not ratios:
            return None
        ratios.sort()
        median = ratios[len(ratios) // 2]
        spread = sum(abs(ratio - median) > tolerance * median for ratio in ratios)
        if spread > 0.2 * len(ratios):
            return None
        return median


def copy_depth_status(
    copies: int, epoch_path: Iterable[str] = ()
) -> str:
    """Classify a family's copy number against a declared ploidy path.

    ``epoch_path`` is the sequence of WGD epochs on the branch into the
    node, exactly as ``pancake.family.epoch`` and
    ``pancake.multigenome.atoms`` record it.  An empty path means no
    annotation, and the status is ``unknown`` — not ``single_copy``, and
    certainly not a zero-copy claim.
    """
    path = tuple(epoch_path)
    if copies < 0:
        raise ValueError("copy count cannot be negative")
    if not path:
        return COPY_DEPTH_UNKNOWN
    if copies == 0:
        return COPY_DEPTH_UNKNOWN
    maximum = 2 ** len(path)
    if copies == 1:
        return COPY_DEPTH_SINGLE
    if copies <= maximum:
        return COPY_DEPTH_WITHIN_MODEL
    return COPY_DEPTH_ABOVE_MODEL


# Channels that a WGD round leaves unchanged, with the reason.  Kept as a
# mapping so a caller can report *why* a channel matched instead of only
# that it did.
_WGD_INVARIANT_REASONS = {
    "fusion_points": (
        "unordered adjacent-name pairs; a duplicated chromosome contributes "
        "the pairs it already contributed, so the set is unchanged"
    ),
    "block_adjacency": (
        "family-key layouts duplicate; the multiset of layouts grows, the "
        "set of distinct layouts does not"
    ),
    "gene_sets": (
        "each chromosome's gene set duplicates; the multiset of chromosome "
        "contents grows, the set of distinct contents does not"
    ),
}


def wgd_invariant(channel: str) -> bool:
    """Whether ``channel``'s *set-valued* form is unchanged by a WGD round.

    These are the channels where a duplicated genome looks like the
    original one, which is why "no change detected" and "the change was
    duplicated" are not the same statement.
    """
    return channel in _WGD_INVARIANT_REASONS
