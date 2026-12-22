#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Karyotype model for the simulator.

A karyotype maps chromosome ids to ordered lists of *items*. An item is
either a gene ``("A1", "+")`` or a structural marker: the centromere
``("^", "CEN")`` or an interstitial-telomere scar ``("~", "ITS")`` left
behind by a fusion event. Markers travel with every event (inversions
reverse slices containing them, WGD duplicates them, fusions carry them
along), which is what makes the realized sequence layer carry real
positional evidence instead of a side-file flag.

Telomeres are implicit: the sequence layer caps both ends of every
extant chromosome. Gene names never start with ``^`` or ``~``.
"""

from __future__ import annotations

from collections import Counter
from typing import Iterable

Gene = tuple[str, str]  # (gene name, orientation "+" / "-")
Marker = tuple[str, str]  # ("^", "CEN") or ("~", "ITS")
Item = Gene | Marker
Karyotype = dict[str, list[Item]]

CEN: Marker = ("^", "CEN")
ITS: Marker = ("~", "ITS")

_MARKER_HEADS = ("^", "~")


def is_gene(item: Item) -> bool:
    return item[0] not in _MARKER_HEADS


def flip(orient: str) -> str:
    return "+" if orient == "-" else "-"


def reverse_segment(items: list[Item]) -> list[Item]:
    """Reverse a slice: order flips, gene orientations flip, markers stay."""
    return [
        (item[0], flip(item[1])) if is_gene(item) else item
        for item in reversed(items)
    ]


def gene_names(items: Iterable[Item]) -> list[str]:
    return [item[0] for item in items if is_gene(item)]


def gene_multiset(karyo: Karyotype) -> Counter[str]:
    """Multiset of gene names across a karyotype (markers excluded)."""
    return Counter(name for genes in karyo.values() for name in gene_names(genes))


def fusion_points(karyo: Karyotype) -> set[tuple[str, str]]:
    """Unordered adjacent gene-name pairs (markers transparent).

    Sun-compatible definition: a fusion point is any adjacency of two
    consecutive genes on a chromosome; cross-family points are the ones
    reconstruction has to explain.
    """
    points: set[tuple[str, str]] = set()
    for genes in karyo.values():
        names = gene_names(genes)
        for left, right in zip(names, names[1:]):
            pair = (left, right) if left <= right else (right, left)
            points.add(pair)
    return points


def gene_family(gene_name: str) -> str:
    """The protochromosome family of a simulator gene name.

    ``A123`` → ``A``; names outside the simulator convention (no leading
    letters) return the name itself, so foreign inputs degrade to
    per-gene families instead of raising.
    """
    letters = []
    for ch in gene_name:
        if ch.isalpha():
            letters.append(ch)
        else:
            break
    return "".join(letters) or gene_name
