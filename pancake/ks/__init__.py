#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Pairwise Ks estimation (Nei-Gojobori 1986) for collinear genes.

``pancake ks`` turns a ``.coll`` file plus CDS sequences into the table
WGDI's ``-ks`` step would produce, and ``pancake viz ks`` renders the
log10-Ks histogram used to order WGD/divergence peaks. The estimator is
a plain pairwise counting method with a Jukes-Cantor correction; it is
not a codon-likelihood model and reports no confidence interval.
"""

from pancake.ks.align import align_codons, reverse_complement, translate
from pancake.ks.codons import codon_difference, codon_site_counts
from pancake.ks.io import (
    CdsSource,
    CollPair,
    build_cds_source,
    read_cds_fasta,
    read_coll_pairs,
    read_fasta,
    read_gene_segments,
)
from pancake.ks.ng86 import Ng86Result, ng86, ng86_cds, ng86_cds_batch
from pancake.ks.run import (
    KS_COLUMNS,
    KsConfig,
    KsPairResult,
    compute_pair,
    compute_pairs,
    run_ks,
)

__all__ = [
    "KS_COLUMNS",
    "CdsSource",
    "CollPair",
    "KsConfig",
    "KsPairResult",
    "Ng86Result",
    "align_codons",
    "build_cds_source",
    "codon_difference",
    "codon_site_counts",
    "compute_pair",
    "compute_pairs",
    "ng86",
    "ng86_cds",
    "ng86_cds_batch",
    "read_cds_fasta",
    "read_coll_pairs",
    "read_fasta",
    "read_gene_segments",
    "reverse_complement",
    "run_ks",
    "translate",
]
