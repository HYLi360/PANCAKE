#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""PAN-Chromosome Ancestor Karyotype Engine.

Automated ancestral karyotype reconstruction from genome assemblies:
collinearity-driven, multigenome backbone-based, sequence-evidenced.

Subpackages
-----------

* :mod:`pancake.coll` — the collinearity engine (frozen WGDI semantics);
* :mod:`pancake.ks` — pairwise Ks/Ka (Nei-Gojobori 1986) for WGD ordering;
* :mod:`pancake.sim` — closed-loop karyotype-evolution simulator with
  sequence realization (FASTA/GFF3 + telomere/centromere motifs);
* :mod:`pancake.contracts` — shared data model and coordinate contracts;
* :mod:`pancake.evidence` — assembly and sequence evidence;
* :mod:`pancake.family` — ploidy/WGD epoch annotations;
* :mod:`pancake.adjacency` — directed adjacency graphs, sequence evidence,
  and spanning breakpoint verification;
* :mod:`pancake.multigenome` — all-pairs anchor-block backbone, copy-slot
  phasing, hierarchical blocks, and signed-extremity adjacency export;
* :mod:`pancake.ancestral` — tree-guided ancestral karyotype reconstruction;
* :mod:`pancake.evaluate` — truth-channel and structural benchmark evaluation;
* :mod:`pancake.report` — self-contained offline HTML reports;
* :mod:`pancake.viz` — figure renderers.

See ``docs/ARCHITECTURE.md`` for the design.
"""

from pancake.runtime import available_cpus, get_threads, set_threads, use_threads

__version__ = "1.0.0"

__all__ = [
    "__version__",
    "available_cpus",
    "get_threads",
    "set_threads",
    "use_threads",
]
