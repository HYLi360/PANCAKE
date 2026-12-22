#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Center-axis karyotype painting across multiple genomes.

The central-axis scheme for multi-genome collinearity aggregation: one
genome is the axis, every other genome's collinearity blocks against it
paint the axis genes with a (genome, orientation, block) colour, and
runs of same-coloured axis genes merge into consensus segments — the
segment catalogue of that genome relative to the axis (a fragmented
assembly's scaffold-to-chromosome placement table falls out as a
by-product). The axis' own self-collinearity blocks annotate the
paralogous (e.g. gamma-triplication derived) region class of each gene.

Outputs under one ``--out-prefix``:

* ``.paint.tsv`` — one row per axis gene: chr, order, gene_id, the
  self-collinearity block covering it (when ``--self-coll`` is given),
  then one cell per genome ``target_chr:orientation:block``;
* ``.segments.tsv`` — per genome, the runs of axis genes painted the
  same target molecule and orientation (gaps up to ``--segment-gap``
  unpainted genes are absorbed); a scaffold of a fragmented assembly
  that maps to several axis chromosomes naturally splits into one
  segment per target;
* ``.chr_summary.tsv`` — per axis chromosome and genome: painted gene
  counts and fraction, orientation concordance, segment count;
* ``.consensus.tsv`` — majority-vote consensus segments: an axis gene
  joins the consensus when at least ``--vote`` (default 2/3) of the
  genomes paint it with one orientation; consecutive same-orientation
  consensus genes merge into segments, absorbing gaps of up to
  ``--segment-gap`` non-consensus orders.

Painting conflicts (several blocks of one genome covering the same axis
gene) resolve towards the block with more anchors, ties towards the
earlier block — no randomness anywhere, so one input tuple always
yields byte-identical reports. When a ``.coll`` file carries the axis
on its second side (the alignment job's own query/subject order), the
blocks are flipped and their orientations inverted automatically.
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass, field
from pathlib import Path

logger = logging.getLogger(__name__)


@dataclass
class PaintBlock:
    chr1: str
    chr2: str
    orientation: str  # "plus" or "minus" (block header direction)
    anchors: list[tuple[str, str]] = field(default_factory=list)
    # (gene1, gene2) rows in file order; locs are not needed for painting


@dataclass
class Paint:
    target_chr: str
    orientation: str  # "+" or "-"
    block: str


def read_coll_paint_blocks(coll_path: str | Path) -> list[PaintBlock]:
    """Parse a .coll file into blocks keeping the header direction."""
    blocks: list[PaintBlock] = []
    current: PaintBlock | None = None
    with open(coll_path, encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n\r")
            if not line:
                continue
            if line.startswith("#"):
                if line.startswith("# Alignment"):
                    # "# Alignment N: score=.. pvalue=.. N=.. chr1&chr2 dir"
                    pair, direction = line.split()[-2:]
                    chr1, chr2 = pair.split("&", 1)
                    current = PaintBlock(chr1, chr2, direction)
                    blocks.append(current)
                continue
            fields = line.split("\t")
            if len(fields) < 4 or current is None:
                continue
            current.anchors.append((fields[0], fields[2]))
    return [b for b in blocks if b.anchors]


def _flip_block(block: PaintBlock) -> PaintBlock:
    """Exchange the block's sides, inverting its orientation."""
    flipped = PaintBlock(
        block.chr2,
        block.chr1,
        "minus" if block.orientation == "plus" else "plus",
    )
    flipped.anchors = [(g2, g1) for g1, g2 in block.anchors]
    return flipped


def _orient_blocks(
    blocks: list[PaintBlock], center_ids: frozenset[str], label: str
) -> list[PaintBlock]:
    """Put every block's axis side first; flip when the axis is side 2."""
    side1 = sum(1 for b in blocks for g1, _ in b.anchors if g1 in center_ids)
    side2 = sum(1 for b in blocks for _, g2 in b.anchors if g2 in center_ids)
    if side1 == 0 and side2 == 0:
        raise RuntimeError(
            f"no anchor of {label!r} touches a centre gene id — the .coll "
            "file does not pair the centre genome with this genome"
        )
    if side2 > side1:
        logger.info("karyotype: %s carries the centre on side 2; flipped", label)
        return [_flip_block(b) for b in blocks]
    return blocks


def _paint_genome(
    blocks: list[PaintBlock],
) -> dict[str, Paint]:
    """Axis gene -> paint; larger blocks win, earlier ids break ties."""
    order = sorted(range(len(blocks)), key=lambda i: (-len(blocks[i].anchors), i))
    paint: dict[str, Paint] = {}
    for i in order:
        block = blocks[i]
        mark = Paint(
            block.chr2, "+" if block.orientation == "plus" else "-", f"B{i + 1}"
        )
        for gene1, _gene2 in block.anchors:
            paint.setdefault(gene1, mark)
    return paint


def _self_blocks(
    blocks: list[PaintBlock],
) -> dict[str, str]:
    """Axis gene -> id of the largest self-collinearity block covering it."""
    order = sorted(range(len(blocks)), key=lambda i: (-len(blocks[i].anchors), i))
    self_block: dict[str, str] = {}
    for i in order:
        for gene1, gene2 in blocks[i].anchors:
            self_block.setdefault(gene1, f"B{i + 1}")
            self_block.setdefault(gene2, f"B{i + 1}")
    return self_block


def _axis_genes(center_bed) -> list[tuple[str, int, str]]:
    """(chr, order, gene_id) rows of the axis in bed order."""
    rows = []
    for row in center_bed.itertuples(index=False):
        rows.append((str(row.chr), int(row.order), str(row.gene_id)))
    return rows


def _merge_segments(
    genes: list[tuple[str, int, str, Paint]],
    segment_gap: int,
) -> list[tuple[str, int, int, int, str, str]]:
    """Merge painted axis genes into (chr, start, end, n, target, orient).

    ``genes`` are the axis-ordered painted rows of one chromosome for one
    genome. Successive painted genes merge while they share the target
    molecule and orientation and sit at most ``segment_gap`` axis orders
    apart.
    """
    segments: list[tuple[str, int, int, int, str, str]] = []
    for chr_v, order_v, _gene, mark in genes:
        if segments:
            chr_s, start_s, end_s, n_s, target_s, orient_s = segments[-1]
            if (
                target_s == mark.target_chr
                and orient_s == mark.orientation
                and order_v - end_s <= segment_gap
            ):
                segments[-1] = (chr_s, start_s, order_v, n_s + 1, target_s, orient_s)
                continue
        segments.append((chr_v, order_v, order_v, 1, mark.target_chr, mark.orientation))
    return segments


def run_karyotype(
    center_bed,
    coll_specs: list[tuple[str, str | Path]],
    self_coll_path: str | Path | None,
    out_prefix: str | Path,
    *,
    segment_gap: int = 10,
    vote: float = 2 / 3,
) -> dict:
    """Paint the centre axis from each genome's .coll and write reports.

    ``center_bed`` is the simplified-GFF bed frame of the axis genome;
    ``coll_specs`` are ``(label, path)`` pairs of centre-vs-genome .coll
    files in reporting order. Returns a summary dict. All four reports
    are deterministic functions of the inputs.
    """
    axis = _axis_genes(center_bed)
    center_ids = frozenset(g for _c, _o, g in axis)
    labels = [label for label, _p in coll_specs]
    if len(set(labels)) != len(labels):
        raise RuntimeError(f"duplicate genome labels: {sorted(labels)}")

    paints: dict[str, dict[str, Paint]] = {}
    for label, path in coll_specs:
        blocks = _orient_blocks(read_coll_paint_blocks(path), center_ids, label)
        paints[label] = _paint_genome(blocks)
        logger.info(
            "karyotype: %s painted %d axis genes from %d blocks",
            label,
            len(paints[label]),
            len(blocks),
        )

    self_block: dict[str, str] = {}
    if self_coll_path is not None:
        blocks = _orient_blocks(
            read_coll_paint_blocks(self_coll_path), center_ids, "self-coll"
        )
        self_block = _self_blocks(blocks)
    else:
        logger.warning(
            "karyotype: no --self-coll given; the paralog-class column is "
            "omitted (painting only)"
        )

    out_prefix = Path(out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)

    # 1. per-gene paint table
    paint_path = Path(str(out_prefix) + ".paint.tsv")
    with open(paint_path, "w", encoding="utf-8") as handle:
        header = ["chr", "order", "gene_id"]
        if self_coll_path is not None:
            header.append("self_block")
        header.extend(labels)
        handle.write("\t".join(header) + "\n")
        for chr_v, order_v, gene in axis:
            row = [chr_v, str(order_v), gene]
            if self_coll_path is not None:
                row.append(self_block.get(gene, ""))
            for label in labels:
                mark = paints[label].get(gene)
                row.append(
                    f"{mark.target_chr}:{mark.orientation}:{mark.block}" if mark else ""
                )
            handle.write("\t".join(row) + "\n")

    # one pass per genome: axis chromosome -> painted (order, gene, mark)
    chr_order: list[str] = list(dict.fromkeys(c for c, _o, _g in axis))
    painted_by_chr: dict[str, dict[str, list[tuple[int, str, Paint]]]] = {}
    for label in labels:
        by_chr: dict[str, list[tuple[int, str, Paint]]] = {}
        for chr_v, order_v, gene in axis:
            mark = paints[label].get(gene)
            if mark:
                by_chr.setdefault(chr_v, []).append((order_v, gene, mark))
        painted_by_chr[label] = by_chr

    # 2. per-genome segments along the axis
    seg_path = Path(str(out_prefix) + ".segments.tsv")
    n_segments: dict[tuple[str, str], int] = {}
    with open(seg_path, "w", encoding="utf-8") as handle:
        handle.write(
            "genome\tsegment\tcenter_chr\tstart_order\tend_order\tn_genes"
            "\ttarget_chr\torientation\n"
        )
        for label in labels:
            seg_no = 0
            for chr_v in chr_order:
                rows = [
                    (chr_v, order_v, gene, mark)
                    for order_v, gene, mark in painted_by_chr[label].get(chr_v, [])
                ]
                for seg in _merge_segments(rows, segment_gap):
                    seg_no += 1
                    chr_s, start_s, end_s, n_s, target_s, orient_s = seg
                    handle.write(
                        f"{label}\tS{seg_no}\t{chr_s}\t{start_s}\t{end_s}\t{n_s}"
                        f"\t{target_s}\t{orient_s}\n"
                    )
                    n_segments[(chr_s, label)] = n_segments.get((chr_s, label), 0) + 1

    # 3. per-chromosome summary
    summary_path = Path(str(out_prefix) + ".chr_summary.tsv")
    chr_totals: dict[str, int] = {}
    for chr_v, _o, _g in axis:
        chr_totals[chr_v] = chr_totals.get(chr_v, 0) + 1
    with open(summary_path, "w", encoding="utf-8") as handle:
        handle.write(
            "center_chr\tgenome\tgenes_total\tgenes_painted\tpainted_fraction"
            "\torientation_concordance\tn_segments\n"
        )
        for chr_v in chr_order:
            for label in labels:
                painted = [
                    mark for _o, _g, mark in painted_by_chr[label].get(chr_v, [])
                ]
                n_plus = sum(1 for m in painted if m.orientation == "+")
                concordance = (
                    max(n_plus, len(painted) - n_plus) / len(painted)
                    if painted
                    else 0.0
                )
                handle.write(
                    f"{chr_v}\t{label}\t{chr_totals[chr_v]}\t{len(painted)}"
                    f"\t{len(painted) / chr_totals[chr_v]:.4f}"
                    f"\t{concordance:.4f}\t{n_segments.get((chr_v, label), 0)}\n"
                )

    # 4. majority-vote consensus segments
    cons_path = Path(str(out_prefix) + ".consensus.tsv")
    threshold = math.ceil(vote * len(labels) - 1e-9)
    n_consensus = 0
    with open(cons_path, "w", encoding="utf-8") as handle:
        handle.write(
            "segment\tcenter_chr\tstart_order\tend_order\tn_genes\torientation"
            "\tn_support\tgenomes\n"
        )
        seg_no = 0
        open_seg = None  # [chr, start, end, n, orient, supporters(set)]
        for chr_v, order_v, gene in axis:
            votes: dict[str, list[str]] = {"+": [], "-": []}
            for label in labels:
                mark = paints[label].get(gene)
                if mark:
                    votes[mark.orientation].append(label)
            winner = None
            if len(votes["+"]) != len(votes["-"]):
                winner = "+" if len(votes["+"]) > len(votes["-"]) else "-"
            supporters = votes[winner] if winner else []
            joins = winner is not None and len(supporters) >= threshold
            if not joins:
                # a non-consensus gene neither extends nor breaks the open
                # segment: gaps up to segment_gap orders are absorbed
                continue
            if (
                open_seg is not None
                and open_seg[0] == chr_v
                and open_seg[4] == winner
                and order_v - open_seg[2] <= segment_gap
            ):
                open_seg[2] = order_v
                open_seg[3] += 1
                open_seg[5].update(supporters)
                continue
            if open_seg is not None:
                seg_no += 1
                handle.write(
                    f"C{seg_no}\t{open_seg[0]}\t{open_seg[1]}\t{open_seg[2]}"
                    f"\t{open_seg[3]}\t{open_seg[4]}\t{len(open_seg[5])}"
                    f"\t{','.join(sorted(open_seg[5]))}\n"
                )
                open_seg = None
            open_seg = [chr_v, order_v, order_v, 1, winner, set(supporters)]
        if open_seg is not None:
            seg_no += 1
            handle.write(
                f"C{seg_no}\t{open_seg[0]}\t{open_seg[1]}\t{open_seg[2]}"
                f"\t{open_seg[3]}\t{open_seg[4]}\t{len(open_seg[5])}"
                f"\t{','.join(sorted(open_seg[5]))}\n"
            )
        n_consensus = seg_no

    summary = {
        "axis_genes": len(axis),
        "genomes": len(labels),
        "painted": {label: len(paints[label]) for label in labels},
        "consensus_segments": n_consensus,
        "vote_threshold": threshold,
    }
    logger.info(
        "karyotype: wrote %s.{paint,segments,chr_summary,consensus}.tsv "
        "(%d axis genes, %d genomes, %d consensus segments)",
        out_prefix,
        len(axis),
        len(labels),
        n_consensus,
    )
    return summary
