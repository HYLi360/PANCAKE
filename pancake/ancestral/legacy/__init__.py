#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Frozen legacy MSU condensation and 8-round patch-chain route (ARCHITECTURE §2.6).

Maintained solely for backwards compatibility and cross-route regression
comparison against the primary contiguous directed route
(:mod:`pancake.ancestral.contiguous`).  Do not add new patch stages here.
"""

from pancake.ancestral.legacy.msu_blocks import condense_msus
from pancake.ancestral.legacy.msu_bridge import reconstruct_legacy_msu_karyotypes

__all__ = [
    "condense_msus",
    "reconstruct_legacy_msu_karyotypes",
]
