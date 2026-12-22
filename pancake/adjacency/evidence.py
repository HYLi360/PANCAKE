#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Physical association between junctions and observed sequence evidence."""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from pathlib import Path

import pandas as pd

from pancake.adjacency.junctions import JunctionRecord
from pancake.contracts import STATUS_PRESENT, STATUS_UNKNOWN, EvidenceRef


@dataclass(frozen=True)
class SequenceEvidenceRecord:
    """One normalized sequence-evidence interval in 0-based half-open bp."""

    evidence_id: str
    genome: str
    chromosome: str
    start: int
    end: int
    kind: str
    status: str
    source: str
    motif: str = ""
    strand: str = ""
    purity: float | None = None
    n_units: int | None = None
    source_chromosome: str = ""


@dataclass(frozen=True)
class AssociatedEvidence:
    """One supporting interval plus its distance and provenance."""

    record: SequenceEvidenceRecord
    distance_bp: int
    score: float
    ref: EvidenceRef


@dataclass(frozen=True)
class JunctionEvidence:
    """Sequence evidence physically associated with one junction."""

    junction_id: str
    its: tuple[AssociatedEvidence, ...] = field(default_factory=tuple)
    centromeres: tuple[AssociatedEvidence, ...] = field(default_factory=tuple)
    telomeres: tuple[AssociatedEvidence, ...] = field(default_factory=tuple)
    scar_score: float | None = None
    opposite_strand: bool = False
    status: str = STATUS_UNKNOWN


def _optional_float(value) -> float | None:
    if value is None or value == "" or pd.isna(value):
        return None
    return float(value)


def load_sequence_evidence(
    path: str | Path,
    genome: str,
    kind: str,
    chromosome_map: dict[str, str] | None = None,
) -> list[SequenceEvidenceRecord]:
    """Read evidence TSV or the extended telomere BED without interpreting events."""
    path = Path(path)
    if kind not in ("its_candidate", "centromere_candidate", "telomere_terminal"):
        raise ValueError(f"unsupported evidence kind: {kind}")
    rows = []
    with path.open(encoding="utf-8") as handle:
        first = handle.readline()
        if first.startswith("evidence_id"):
            frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
            source_rows = frame.to_dict(orient="records")
            for row in source_rows:
                rows.append(
                    SequenceEvidenceRecord(
                        evidence_id=row["evidence_id"],
                        genome=genome,
                        chromosome=(chromosome_map or {}).get(row["chr"], row["chr"]),
                        source_chromosome=row["chr"],
                        start=int(row["start"]),
                        end=int(row["end"]),
                        kind=kind,
                        status=row["status"] or STATUS_UNKNOWN,
                        source=row["source"],
                        motif=row.get("motif", ""),
                        strand=row.get("strand", ""),
                        purity=_optional_float(row.get("purity")),
                        n_units=(
                            int(row["n_units"])
                            if row.get("n_units", "")
                            else None
                        ),
                    )
                )
        else:
            handle.seek(0)
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 10:
                    continue
                rows.append(
                    SequenceEvidenceRecord(
                        evidence_id=fields[3],
                        genome=genome,
                        chromosome=(chromosome_map or {}).get(fields[0], fields[0]),
                        source_chromosome=fields[0],
                        start=int(fields[1]),
                        end=int(fields[2]),
                        kind=kind,
                        status=fields[8] or STATUS_UNKNOWN,
                        source=fields[9],
                        motif=fields[4],
                        strand=fields[5],
                        purity=_optional_float(fields[7]),
                        n_units=int(fields[6]),
                    )
                )
    return rows


def _interval_distance(start: int, end: int, other_start: int, other_end: int) -> int:
    if start < other_end and other_start < end:
        return 0
    return min(abs(start - other_end), abs(other_start - end))


def _associate_one(
    junction: JunctionRecord,
    record: SequenceEvidenceRecord,
    max_distance_bp: int,
) -> AssociatedEvidence | None:
    if record.status != STATUS_PRESENT:
        return None
    if junction.physical_status != STATUS_PRESENT:
        return None
    if record.genome != junction.genome or record.chromosome != junction.chromosome:
        return None
    distance = _interval_distance(
        junction.breakpoint_start,
        junction.breakpoint_end,
        record.start,
        record.end,
    )
    if distance > max_distance_bp:
        return None
    purity = record.purity if record.purity is not None else 1.0
    score = purity / (1.0 + distance / max_distance_bp)
    ref = EvidenceRef(
        source=f"{record.kind}:{record.source}",
        block_id=record.evidence_id,
        genome_a=record.genome,
        direction=record.strand,
        statistic=f"distance_bp={distance};purity={purity:.6g}",
    )
    return AssociatedEvidence(record=record, distance_bp=distance, score=score, ref=ref)


def associate_junction_evidence(
    junction: JunctionRecord,
    records: list[SequenceEvidenceRecord],
    max_distance_bp: int = 5000,
) -> JunctionEvidence:
    """Associate only positive, physically local evidence; absence is not a refutation."""
    if max_distance_bp <= 0:
        raise ValueError("max_distance_bp must be positive")
    associated = [
        item
        for record in records
        if (item := _associate_one(junction, record, max_distance_bp)) is not None
    ]
    grouped = {"its_candidate": [], "centromere_candidate": [], "telomere_terminal": []}
    for item in associated:
        grouped[item.record.kind].append(item)
    for items in grouped.values():
        items.sort(key=lambda item: (-item.score, item.distance_bp, item.record.evidence_id))
    its = tuple(grouped["its_candidate"])
    strands = {item.record.strand for item in its}
    return JunctionEvidence(
        junction_id=junction.junction_id,
        its=its,
        centromeres=tuple(grouped["centromere_candidate"]),
        telomeres=tuple(grouped["telomere_terminal"]),
        scar_score=max((item.score for item in its), default=None),
        opposite_strand="+" in strands and "-" in strands,
        status=STATUS_PRESENT if its else STATUS_UNKNOWN,
    )


def associate_junctions(
    junctions: list[JunctionRecord],
    records: list[SequenceEvidenceRecord],
    max_distance_bp: int = 5000,
) -> list[JunctionEvidence]:
    """Associate a whole panel in stable junction order."""
    return [
        associate_junction_evidence(junction, records, max_distance_bp)
        for junction in junctions
    ]


@dataclass(frozen=True)
class ItsNearMiss:
    """Nearest ITS candidate to one junction, even when it is out of range."""

    junction_id: str
    genome: str
    chromosome: str
    breakpoint_order: int | None
    breakpoint_start: int | None
    breakpoint_end: int | None
    physical_status: str
    nearest_its_id: str
    distance_bp: int | None
    within_max_distance: bool
    its_status: str
    its_strand: str
    its_purity: float | None


ITS_NEAR_MISS_COLUMNS = [
    "junction_id", "genome", "chromosome", "breakpoint_order",
    "breakpoint_start", "breakpoint_end", "physical_status",
    "nearest_its_id", "distance_bp",
    "within_max_distance", "its_status", "its_strand", "its_purity",
]


def audit_its_near_misses(
    junctions: list[JunctionRecord],
    records: list[SequenceEvidenceRecord],
    max_distance_bp: int = 5000,
) -> list[ItsNearMiss]:
    """Report the nearest present ITS candidate without widening acceptance.

    The association threshold is unchanged; this audit exists to expose
    junctions whose nearest ITS is just outside it, so a real support-window
    offset is visible instead of being silently counted as no evidence.
    """
    if max_distance_bp <= 0:
        raise ValueError("max_distance_bp must be positive")
    its_records = [
        record
        for record in records
        if record.kind == "its_candidate" and record.status == STATUS_PRESENT
    ]
    out = []
    for junction in junctions:
        nearest = None
        if (
            junction.physical_status == STATUS_PRESENT
            and junction.breakpoint_start is not None
            and junction.breakpoint_end is not None
        ):
            candidates = []
            for record in its_records:
                if (
                    record.genome != junction.genome
                    or record.chromosome != junction.chromosome
                ):
                    continue
                distance = _interval_distance(
                    junction.breakpoint_start,
                    junction.breakpoint_end,
                    record.start,
                    record.end,
                )
                candidates.append((distance, record.evidence_id, record))
            if candidates:
                distance, _identity, record = min(candidates)
                nearest = (distance, record)
        out.append(
            ItsNearMiss(
                junction_id=junction.junction_id,
                genome=junction.genome,
                chromosome=junction.chromosome,
                breakpoint_order=junction.breakpoint_order,
                breakpoint_start=junction.breakpoint_start,
                breakpoint_end=junction.breakpoint_end,
                physical_status=junction.physical_status,
                nearest_its_id=nearest[1].evidence_id if nearest else "",
                distance_bp=nearest[0] if nearest else None,
                within_max_distance=(
                    nearest is not None and nearest[0] <= max_distance_bp
                ),
                its_status=nearest[1].status if nearest else "",
                its_strand=nearest[1].strand if nearest else "",
                its_purity=nearest[1].purity if nearest else None,
            )
        )
    return out


def write_its_near_misses(
    records: list[ItsNearMiss], path: str | Path
) -> None:
    """Write the near-miss audit as a stable TSV."""
    lines = ["\t".join(ITS_NEAR_MISS_COLUMNS) + "\n"]
    for record in records:
        values = {
            "junction_id": record.junction_id,
            "genome": record.genome,
            "chromosome": record.chromosome,
            "breakpoint_order": record.breakpoint_order,
            "breakpoint_start": record.breakpoint_start,
            "breakpoint_end": record.breakpoint_end,
            "physical_status": record.physical_status,
            "nearest_its_id": record.nearest_its_id,
            "distance_bp": record.distance_bp,
            "within_max_distance": str(record.within_max_distance).lower(),
            "its_status": record.its_status,
            "its_strand": record.its_strand,
            "its_purity": record.its_purity,
        }
        lines.append(
            "\t".join(
                "" if values[column] is None else str(values[column])
                for column in ITS_NEAR_MISS_COLUMNS
            )
            + "\n"
        )
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("".join(lines), encoding="utf-8")


JUNCTION_EVIDENCE_COLUMNS = [
    "junction_id", "status", "scar_score", "opposite_strand", "its_count",
    "its_evidence_ids", "centromere_count", "telomere_count", "evidence_refs",
]


def write_junction_evidence(
    records: list[JunctionEvidence], path: str | Path
) -> None:
    """Write evidence associations without turning them into event verdicts."""
    lines = ["\t".join(JUNCTION_EVIDENCE_COLUMNS) + "\n"]
    for record in records:
        refs = [*record.its, *record.centromeres, *record.telomeres]
        values = {
            "junction_id": record.junction_id,
            "status": record.status,
            "scar_score": record.scar_score,
            "opposite_strand": str(record.opposite_strand).lower(),
            "its_count": len(record.its),
            "its_evidence_ids": ";".join(item.record.evidence_id for item in record.its),
            "centromere_count": len(record.centromeres),
            "telomere_count": len(record.telomeres),
            "evidence_refs": json.dumps(
                [asdict(item.ref) for item in refs],
                ensure_ascii=False,
                sort_keys=True,
                separators=(",", ":"),
            ),
        }
        lines.append(
            "\t".join(
                "" if values[column] is None else str(values[column])
                for column in JUNCTION_EVIDENCE_COLUMNS
            )
            + "\n"
        )
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("".join(lines), encoding="utf-8")


def load_chromosome_map(path: str | Path, genome: str) -> dict[str, str]:
    """Read an assembly crosswalk or order-map chromosome-name mapping."""
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    columns = set(frame.columns)
    if {"genome_code", "reference_chromosome", "ncbi_accession"} <= columns:
        frame = frame[frame["genome_code"] == genome]
        return {
            str(row.ncbi_accession): f"{genome}_{row.reference_chromosome}"
            for row in frame.itertuples(index=False)
        }
    if {"coll_chr", "source_chr"} <= columns:
        return {
            str(row.source_chr): str(row.coll_chr)
            for row in frame.itertuples(index=False)
        }
    raise ValueError(f"unsupported chromosome mapping format: {path}")


@dataclass(frozen=True)
class AssemblyQC:
    """Assembly observability for one chromosome/scaffold."""

    genome: str
    chromosome: str
    length: int
    n_gaps: int
    n_bases: int
    telomere_left: str
    telomere_right: str
    source_chromosome: str = ""


def load_assembly_qc(
    path: str | Path,
    genome: str,
    chromosome_map: dict[str, str] | None = None,
) -> dict[tuple[str, str], AssemblyQC]:
    """Read per-molecule assembly QC without treating missing telomeres as negative."""
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    result = {}
    for row in frame.itertuples(index=False):
        raw_chromosome = str(row.chr)
        record = AssemblyQC(
            genome=genome,
            chromosome=(chromosome_map or {}).get(raw_chromosome, raw_chromosome),
            source_chromosome=raw_chromosome,
            length=int(row.length),
            n_gaps=int(row.n_n_gaps),
            n_bases=int(row.n_n_bases),
            telomere_left=str(row.telomere_left),
            telomere_right=str(row.telomere_right),
        )
        result[(genome, record.chromosome)] = record
    return result


def assembly_confidence(
    junction: JunctionRecord,
    qc: dict[tuple[str, str], AssemblyQC],
) -> float | None:
    """Transparent gap-based QC score; unavailable coverage remains unknown."""
    record = qc.get((junction.genome, junction.chromosome))
    return None if record is None else 1.0 / (1.0 + record.n_gaps)


__all__ = [
    "AssociatedEvidence",
    "AssemblyQC",
    "JUNCTION_EVIDENCE_COLUMNS",
    "JunctionEvidence",
    "SequenceEvidenceRecord",
    "associate_junction_evidence",
    "associate_junctions",
    "assembly_confidence",
    "load_assembly_qc",
    "load_chromosome_map",
    "load_sequence_evidence",
    "write_junction_evidence",
]
