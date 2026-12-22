#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Assembly and sequence evidence (ARCHITECTURE §2.3).

Reports observed sequence structure — terminal telomere arrays,
interstitial-telomere candidates, centromere candidates, assembly QC —
with explicit ``present``/``absent``/``unknown`` status and coordinates.
The module evaluates sequence structure only; it never declares
historical events. See :mod:`pancake.evidence.scanner`.
"""

from pancake.evidence.scanner import (
    CANONICAL_TELOMERE_MOTIFS,
    CENTROMERE_COLUMNS,
    ITS_COLUMNS,
    TELOMERE_MOTIF_PRESETS,
    ArrayRecord,
    ChrQC,
    DeNovoH2HScar,
    EvidenceConfig,
    EvidenceReport,
    infer_telomere_motif,
    load_evidence_chr_map,
    scan_de_novo_h2h_scars,
    scan_genome,
    write_arrays_tsv,
    write_assembly_qc,
    write_telomeres_bed,
)

__all__ = [
    "ArrayRecord",
    "CANONICAL_TELOMERE_MOTIFS",
    "ChrQC",
    "CENTROMERE_COLUMNS",
    "DeNovoH2HScar",
    "EvidenceConfig",
    "EvidenceReport",
    "ITS_COLUMNS",
    "TELOMERE_MOTIF_PRESETS",
    "infer_telomere_motif",
    "load_evidence_chr_map",
    "scan_de_novo_h2h_scars",
    "scan_genome",
    "write_arrays_tsv",
    "write_assembly_qc",
    "write_telomeres_bed",
]
