#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Input layer for the collinearity package.

Two sources feed the engines:

* :func:`bed_from_gff` turns a GFF3 annotation into the simplified-GFF
  bed frame (chr, gene_id, start, end, strand, order) both engines
  expect as gene order input;
* :func:`blast_from_tsv` reads a BLAST outfmt-6 tabular file directly,
  the WGDI-compatible path used by tests and offline workflows;
* :func:`read_bed` (and the general :func:`read_table` behind it) reads
  an already built simplified-GFF bed or any other delimited table so
  that its labels stay text.

Labels — chromosome and gene ids — are compared as strings everywhere
downstream: ``bed_from_gff`` and ``blast_from_tsv`` hand them over as
the literal file text and the ``.coll`` readers parse it as text. A
bare ``pd.read_csv`` breaks that contract: a chromosome named ``1`` or
a gene id ``1234`` comes back as a number (and a label spelled ``NA``
or ``null`` as missing), which fails the gene-id joins, orders ``10``
before ``2`` and misses the chromosome lookups of the export. Every
pandas reader in this package therefore goes through
:func:`read_table`; never read a PANCAKE table with ``pd.read_csv``.

The bed converters adapt the canonical pandas frame to the engines:
suncoll consumes the simplified-GFF pandas frame as-is, powercoll a
BED-named Polars frame.
"""

from __future__ import annotations

import gzip
import logging
from pathlib import Path

import pandas as pd
import polars as pl

_SUN_BED_COLUMNS = ["chr", "gene_id", "start", "end", "strand", "order"]
# The identifier columns of the simplified-GFF bed. start / end / order
# are positions and keep pandas' numeric inference.
_BED_LABELS = ("chr", "gene_id", "strand")
_POWER_BED_RENAME = {
    "chr": "chrom",
    "gene_id": "name",
    "start": "chromStart",
    "end": "chromEnd",
}


def _attribute_value(attributes: str, key: str) -> str | None:
    for field in attributes.strip().split(";"):
        field = field.strip()
        if field.startswith(f"{key}="):
            return field[len(key) + 1 :].strip()
    return None


def _open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def _bed_from_gff_features(
    gff_path: str | Path, feature_type: str, id_attrs: tuple[str, ...]
) -> pd.DataFrame:
    rows: list[tuple[str, str, int, int, str]] = []
    skipped = 0
    with _open_text(Path(gff_path)) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n\r").split("\t")
            if len(fields) < 9 or fields[2] != feature_type:
                continue
            gene_id = None
            for attr in id_attrs:
                gene_id = _attribute_value(fields[8], attr)
                if gene_id is not None:
                    break
            if gene_id is None:
                skipped += 1
                continue
            rows.append(
                (
                    fields[0],
                    gene_id,
                    int(fields[3]),
                    int(fields[4]),
                    fields[6] or "+",
                )
            )
    if skipped:
        logging.getLogger(__name__).info(
            "bed_from_gff skipped %d %s rows without %s",
            skipped,
            feature_type,
            "/".join(id_attrs),
        )
    bed = pd.DataFrame(rows, columns=["chr", "gene_id", "start", "end", "strand"])
    if bed.empty:
        return bed
    if feature_type == "CDS":
        # NCBI annotwriter emits one CDS row per exon piece; fold the
        # pieces of one protein into a single span (min start, max end).
        bed = (
            bed.groupby(["chr", "gene_id"], sort=False)
            .agg(start=("start", "min"), end=("end", "max"), strand=("strand", "first"))
            .reset_index()
        )
    # stable per-chromosome gene order by start (file order breaks ties)
    bed = bed.sort_values(["chr", "start"], kind="mergesort").reset_index(drop=True)
    bed["order"] = bed.groupby("chr", sort=False).cumcount() + 1
    return bed[_SUN_BED_COLUMNS]


def bed_from_gff(
    gff_path: str | Path,
    feature_type: str | None = None,
    id_attr: str | None = None,
    reference_ids: set[str] | frozenset[str] | None = None,
) -> pd.DataFrame:
    """Build the simplified-GFF bed from GFF3 gene features.

    Rows lacking the identifier attribute are skipped and counted. The
    per-chromosome ``order`` is 1-based over a stable sort by start.

    When the type/key pair is left unset, NCBI annotwriter-style
    annotation files are supported as well: mRNA ``ID`` is preferred and
    files whose mRNA ids are transcript ids fall back to CDS rows keyed
    by the protein accession (the identifier diamond and blastp echo in
    ``qseqid``); CDS pieces of one protein fold into one span.

    Passing *reference_ids* (typically the alignment's query and subject
    ids) makes the mapping decision overlap-driven instead of presence
    driven: an mRNA ``ID`` mapping that yields transcript ids which do
    not intersect the alignment ids is skipped in favor of the protein
    keyed CDS mapping.
    """
    if feature_type is None and id_attr is None:
        candidates = [("mRNA", ("ID",)), ("CDS", ("protein_id", "Name"))]
    elif id_attr is not None:
        candidates = [((feature_type or "mRNA"), (id_attr,))]
    elif feature_type == "CDS":
        candidates = [("CDS", ("protein_id", "Name"))]
    else:
        candidates = [(feature_type, ("ID",))]

    log = logging.getLogger(__name__)
    if not Path(gff_path).exists():
        raise RuntimeError(f"cannot read GFF3 at {gff_path}: file does not exist")
    for feature, attrs in candidates:
        bed = _bed_from_gff_features(gff_path, feature, attrs)
        if not bed.empty:
            if reference_ids is not None and reference_ids.isdisjoint(bed["gene_id"]):
                log.info(
                    "bed_from_gff: %s ids (%d genes) do not overlap the "
                    "alignment ids, trying the next mapping",
                    feature,
                    len(bed),
                )
                continue
            if (feature, attrs) != candidates[0]:
                log.info(
                    "bed_from_gff fell back to feature %s with id attributes "
                    "%s (%d genes)",
                    feature,
                    "/".join(attrs),
                    len(bed),
                )
            return bed
    raise RuntimeError(f"no usable GFF features found in {gff_path}")


def read_table(
    path: str | Path, labels: tuple[str, ...] = (), *, sep: str = "\t", **kwargs
) -> pd.DataFrame:
    """Read a delimited text table with its *labels* kept as literal text.

    ``pd.read_csv`` infers a column's type from its content, so a
    chromosome named ``1``, a gene id ``1234`` or ``01`` comes back as
    a number and a label that happens to spell ``NA`` / ``null`` /
    ``nan`` as missing. The columns named in *labels* are therefore
    re-read verbatim as ``str`` (never numeric, never missing); every
    other column is exactly what ``pd.read_csv`` infers, so positions
    and statistics are untouched. Labels absent from the table are
    ignored. *sep* and *kwargs* go to ``pd.read_csv``; the column
    selection, dtype and missing-value options of the literal pass are
    fixed.
    """
    frame = pd.read_csv(path, sep=sep, **kwargs)
    present = [column for column in labels if column in frame.columns]
    if not present:
        return frame
    fixed = ("dtype", "usecols", "keep_default_na", "na_values", "na_filter")
    literal_kwargs = {key: value for key, value in kwargs.items() if key not in fixed}
    literal = pd.read_csv(
        path,
        sep=sep,
        usecols=present,
        dtype=str,
        keep_default_na=False,
        **literal_kwargs,
    )
    for column in present:
        frame[column] = literal[column]
    return frame


def read_bed(path: str | Path) -> pd.DataFrame:
    """Read a pre-built simplified-GFF bed TSV
    (chr, gene_id, start, end, strand, order) with text labels."""
    return read_table(path, _BED_LABELS)


def bed_to_polars(bed: pd.DataFrame) -> pl.DataFrame:
    return pl.DataFrame(
        {
            "chr": bed["chr"].tolist(),
            "gene_id": bed["gene_id"].tolist(),
            "start": bed["start"].tolist(),
            "end": bed["end"].tolist(),
            "strand": bed["strand"].tolist(),
            "order": bed["order"].tolist(),
        }
    )


def to_power_bed(df: pd.DataFrame | pl.DataFrame) -> pd.DataFrame | pl.DataFrame:
    """Rename simplified-GFF columns to powercoll's BED column names."""
    if isinstance(df, pl.DataFrame):
        return df.rename(_POWER_BED_RENAME).drop("order")
    return df.rename(columns=_POWER_BED_RENAME).drop(columns=["order"])


def blast_from_tsv(path: str | Path, exclude_self: bool = False) -> pd.DataFrame:
    """Read a BLAST outfmt-6 tabular file (query, subject, ..., evalue, bitscore).

    The standard 12-column layout is assumed: columns 1, 2, 11 and 12
    map to gene1, gene2, evalue and bitscore. Comment and blank lines
    are skipped. With ``exclude_self`` the query==subject rows are
    dropped as well — these are the trivial anchors that make the
    self-collinearity diagonal block. The evalue column
    drives the tandem-contraction representative choice (MCScanX picks
    the minimum e-value hit); rows without a parseable evalue would
    break that rule, so the 12-column layout is enforced.
    """
    rows: list[tuple[str, str, float, float]] = []
    with _open_text(Path(path)) as handle:
        for line in handle:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            fields = line.rstrip("\n\r").split("\t")
            if len(fields) < 12:
                continue
            query, subject = fields[0].strip(), fields[1].strip()
            if exclude_self and query == subject:
                continue
            rows.append((query, subject, float(fields[11]), float(fields[10])))
    blast = pd.DataFrame(rows, columns=["gene1", "gene2", "bitscore", "evalue"])
    if blast.empty:
        raise RuntimeError(f"no usable BLAST rows in {path}")
    return blast


def swap_blast_sides(blast: pd.DataFrame) -> pd.DataFrame:
    """Return a copy of *blast* with the query and subject sides exchanged."""
    swapped = blast.copy()
    swapped["gene1"] = blast["gene2"].to_numpy()
    swapped["gene2"] = blast["gene1"].to_numpy()
    return swapped


def align_blast_sides(
    blast: pd.DataFrame, bed1: pd.DataFrame, bed2: pd.DataFrame
) -> tuple[pd.DataFrame, bool]:
    """Put the blast frame's sides onto the caller's (bed1, bed2) order.

    A cross-genome alignment job keeps its own query/subject
    orientation, and job selection matches the requested genomes as an
    *unordered* entity pair, so ``--gff``/``--gff2`` may name the two
    sides the other way round. The graded gene-id join against the beds
    then comes back empty, which the fast engine reports as a GFF/BLAST
    mismatch and the reference engine as a chunk size of zero. The
    orientation overlapping the beds on more rows wins; a tie keeps the
    frame as given.

    Returns the frame to scan and whether it was transposed. Raises
    ``RuntimeError`` when neither orientation matches either bed: the
    alignment pairs genomes the two annotations do not describe. Two
    beds carrying the same gene ids (self-collinearity) are returned
    untouched.
    """
    if set(bed1["gene_id"]) == set(bed2["gene_id"]):
        return blast, False
    ids1 = frozenset(bed1["gene_id"])
    ids2 = frozenset(bed2["gene_id"])
    direct = int(blast["gene1"].isin(ids1).sum()) + int(blast["gene2"].isin(ids2).sum())
    flipped = int(blast["gene1"].isin(ids2).sum()) + int(
        blast["gene2"].isin(ids1).sum()
    )
    if direct == 0 and flipped == 0:
        raise RuntimeError(
            "no alignment gene id matches --gff/--gff2: the alignment's "
            f"{blast['gene1'].nunique()} query and "
            f"{blast['gene2'].nunique()} subject ids appear in neither "
            "annotation — check that the alignment job pairs these two "
            "genomes"
        )
    if flipped > direct:
        return swap_blast_sides(blast), True
    return blast, False
