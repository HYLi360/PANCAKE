#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""The third collinearity engine: the algorithm-improvement preset.

``powercoll`` runs the reference (WGDI) semantics — per-anchor
consumption extraction, loc-box p-values — over the compiled numeric
core. This module carries the improvement plan's changes as a separate
engine identity on top of it:

* MCScanX tandem-array contraction before grading
  (``read_data.cc`` ``filter_matches_x``/``filter_matches_y``;
  :attr:`tandem_window`, default 5, ``0`` disables);
* optional multiple-testing correction across all (chr1, chr2) blocks
  of the comparison — BH step-up or Bonferroni (``fdr_method``);
  ``pvalue_min`` doubles as the q_min once enabled;
* optional continuous similarity scoring (``continuous_scoring``,
  Syntenator-style): hits keep their rank budget but score
  ``grading[0] * bitscore / best bitscore of the ranking group``
  instead of the fixed rank buckets.

Block extraction, grading, export formats and the compiled numeric core
are shared with :mod:`pancake.coll.powercoll`.
"""

from __future__ import annotations

from pancake.coll.powercoll import Collinearity as _PowerCollinearity


class Collinearity(_PowerCollinearity):
    """powercoll with the power3 preset: tandem contraction."""

    def __init__(
        self,
        *args,
        tandem_window: int = 5,
        **kwargs,
    ) -> None:
        super().__init__(
            *args,
            tandem_window=tandem_window,
            **kwargs,
        )
