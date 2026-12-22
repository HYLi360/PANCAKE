#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Genome collinearity computation.

Three engines share one algorithm family:

* :mod:`pancake.coll.powercoll` — Polars frame layer with
  a NumPy numeric core; the fast WGDI twin whose semantics stay frozen
  as the differential anchor against the reference engine;
* :mod:`pancake.coll.power3` — the improvement preset on
  the same core: MCScanX tandem-array contraction plus p-value
  semantics aligned with the WGDI reference;
* :mod:`pancake.coll.suncoll` — the WGDI-compatible
  reference implementation (pandas, multiprocessing), whose core scan
  lives in :mod:`pancake.coll._corecoll`.

:mod:`pancake.coll.io` builds their inputs from a
project's GFF3 annotation and BLAST results, and reads pre-built beds
and tables with their labels kept as text (:func:`pancake.coll.io.read_bed`).
"""

from pancake.coll import _corecoll, power3, powercoll, suncoll
from pancake.coll.io import (
    bed_from_gff,
    bed_to_polars,
    blast_from_tsv,
    read_bed,
    read_table,
    to_power_bed,
)

__all__ = [
    "_corecoll",
    "powercoll",
    "power3",
    "suncoll",
    "bed_from_gff",
    "bed_to_polars",
    "blast_from_tsv",
    "read_bed",
    "read_table",
    "to_power_bed",
]
