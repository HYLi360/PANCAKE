#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Portable cross-kingdom evaluation of autonomous telomere / ITS & de novo H2H scar discovery.

Evaluates the upgraded ``pancake.evidence.scanner`` + ``pancake.ancestral.events``
H2H feature builder across real vertebrate and plant genome assemblies resolved
strictly via ``--data-root`` / ``PANCAKE_DATA_ROOT`` / ``PANCAKE_EXTERNAL_ROOT``
(zero hardcoded machine paths).

Evaluated species / targets (when cached under ``--data-root``):
  * ``human_chr2``  — Human GRCh38 ``chr2`` (242 Mb): N-cap auto motif inference
    + Hard Rule #4 ``ChrQC`` check, stitched ``2q13`` degraded ITS, 100% motif-free
    ``scan_de_novo_h2h_scars`` rank & exact junction bp, plus ``2q21.2`` vestigial
    centromere audit.
  * ``human_full``  — Human GRCh38 all 24 nuclear chromosomes (``1..22, X, Y``):
    genome-wide signal-to-noise rank of ``2q13`` under both ``telomere_motif="auto"``
    and 100% motif-free ``scan_de_novo_h2h_scars``.
  * ``chimp``       — Chimpanzee T2T (``Pan_troglodytes``): unfused ``2A``/``2B``
    control + genome-wide motif-free FP audit.
  * ``macaque``     — Rhesus macaque T2T (``Macaca_mulatta``): ``MMU7`` ITS +
    de novo H2H scan.
  * ``horse``       — Horse T2T (``Equus_caballus``): Robertsonian fusions +
    de novo H2H scan.
  * ``chicken``     — Chicken (``Gallus_gallus``): avian vertebrate control +
    motif-free FP audit.
  * ``maize``       — Maize B73 NAM 5.0 (``Zea_mays``): plant ``TTTAGGG`` auto
    inference + ``+B02:t~B09:t`` H2H-ITS + motif-free de novo H2H scan.
  * ``arabidopsis`` — *Arabidopsis thaliana* Col-CEN v1.2 (if cached under
    ``--evidence-root`` or ``<data_root>/../pancake_evidence``): plant T2T control.

Run strictly serially (never concurrently with other heavy benchmarks)::

    PANCAKE_DATA_ROOT=/path/to/pancake_benchmarks \\
      python3 benchmarks/scripts/its_autonomy_eval.py \\
      --species all --out-json its_autonomy_report.json
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import resource
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Any

from pancake.ancestral.events import _build_its_features
from pancake.evidence import (
    EvidenceConfig,
    load_evidence_chr_map,
    scan_genome,
)

ALL_TARGETS: tuple[str, ...] = (
    "human_chr2",
    "human_full",
    "chimp",
    "macaque",
    "horse",
    "chicken",
    "maize",
    "arabidopsis",
)

PRIMARY_HUMAN_CHRS: frozenset[str] = frozenset(
    [str(i) for i in range(1, 23)] + ["X", "Y"]
)


def _resolve_data_root(cli_root: str | None) -> Path:
    raw = (
        cli_root
        or os.environ.get("PANCAKE_DATA_ROOT")
        or os.environ.get("PANCAKE_EXTERNAL_ROOT")
    )
    if not raw:
        raise SystemExit(
            "Missing benchmark data root: pass --data-root or set "
            "PANCAKE_DATA_ROOT / PANCAKE_EXTERNAL_ROOT."
        )
    root = Path(raw).expanduser()
    if not root.is_dir():
        raise SystemExit(
            f"Benchmark data root does not exist: {root}. "
            "Check --data-root or PANCAKE_DATA_ROOT / PANCAKE_EXTERNAL_ROOT."
        )
    return root


def _find_first(base: Path, patterns: tuple[str, ...]) -> Path | None:
    if not base.is_dir():
        return None
    for pat in patterns:
        matches = sorted(base.glob(pat))
        if matches:
            return matches[0]
    return None


def _peak_rss_mib() -> float:
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0, 1)


def _summarize_h2h_features(report_its: list) -> list[dict[str, Any]]:
    by_chr: dict[str, list[tuple[int, int, int, str, str, str]]] = {}
    for rec in report_its:
        by_chr.setdefault(rec.chr, []).append(
            (rec.start, rec.end, rec.n_units, rec.strand, rec.source, rec.motif)
        )
    all_h2h: list[dict[str, Any]] = []
    for cid, rows in sorted(by_chr.items()):
        for feat in _build_its_features(rows):
            if feat.get("head_to_head"):
                all_h2h.append(
                    {
                        "chr": cid,
                        "start": int(feat["start"]),
                        "end": int(feat["end"]),
                        "span_bp": int(feat["end"]) - int(feat["start"]),
                        "n_units": int(feat["n_units"]),
                        "strand": str(feat["strand"]),
                        "source": str(feat.get("source") or "fasta_scan"),
                        "motif": str(feat.get("motif") or ""),
                    }
                )
    all_h2h.sort(key=lambda x: (-x["n_units"], -x["span_bp"], x["chr"], x["start"]))
    return all_h2h


def _summarize_de_novo_scars(scars: list) -> dict[str, Any]:
    ordered = sorted(
        scars,
        key=lambda s: (-s.balanced_score, -s.llr_score, -s.total_units, s.chr, s.start),
    )
    by_motif = Counter(f"{s.left_motif}->{s.right_motif}(p={s.period})" for s in ordered)
    by_polarity = Counter(s.polarity for s in ordered)
    top = [
        {
            "rank": idx,
            "chr": s.chr,
            "start": s.start,
            "end": s.end,
            "junction_bp": s.junction_bp,
            "span_bp": s.length,
            "period": s.period,
            "left_motif": s.left_motif,
            "right_motif": s.right_motif,
            "polarity": s.polarity,
            "left_units": s.left_units,
            "right_units": s.right_units,
            "total_units": s.total_units,
            "left_similarity": s.left_similarity,
            "right_similarity": s.right_similarity,
            "llr_score": s.llr_score,
            "min_arm_llr": s.min_arm_llr,
            "balanced_score": s.balanced_score,
            "gap_bp": s.gap_bp,
        }
        for idx, s in enumerate(ordered[:15], start=1)
    ]
    return {
        "n_total": len(ordered),
        "n_head_to_head_g_rich": by_polarity.get("head_to_head_g_rich", 0),
        "n_tail_to_tail_c_rich": by_polarity.get("tail_to_tail_c_rich", 0),
        "n_inverted_neutral": by_polarity.get("inverted_neutral", 0),
        "motif_counts": dict(by_motif.most_common(12)),
        "top_15": top,
    }


def _audit_human_2q21_vestigial_centromere(
    data_root: Path,
    report_centromeres: list | None = None,
) -> dict[str, Any]:
    """Check chr2 centromere clusters for active (~92–94 Mb) and vestigial 2q21.2 (~132–133 Mb)."""
    rows: list[tuple[int, int, int, int, str]] = []
    source_used = "fresh_scan"
    if report_centromeres:
        for r in report_centromeres:
            if r.chr == "2":
                rows.append((r.start, r.end, r.n_units, len(r.motif), r.source))
    else:
        cached = data_root / "shared_vertebrates/evidence/Homo_sapiens.centromere_candidates.tsv"
        if cached.is_file():
            source_used = "cached_evidence_tsv"
            with cached.open(encoding="utf-8") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    if r.get("chr") == "2":
                        rows.append(
                            (
                                int(r["start"]),
                                int(r["end"]),
                                int(r["n_units"]),
                                len(r.get("motif") or ""),
                                str(r.get("source") or ""),
                            )
                        )
    if not rows:
        return {"status": "not_evaluated", "source": source_used}
    rows.sort()
    clusters: list[list[Any]] = []
    for s, e, nu, ml, src in rows:
        if clusters and s - clusters[-1][1] <= 1_000_000:
            clusters[-1][1] = max(clusters[-1][1], e)
            clusters[-1][2] += nu
            clusters[-1][3].add((ml, src))
        else:
            clusters.append([s, e, nu, {(ml, src)}])
    clusters.sort(key=lambda x: -x[2])
    vestigial = [
        {"start": c[0], "end": c[1], "n_units": c[2], "meta": sorted(list(c[3]))}
        for c in clusters
        if c[0] <= 135_000_000 and c[1] >= 130_000_000
    ]
    return {
        "status": "evaluated",
        "source": source_used,
        "top_clusters": [
            {"start": c[0], "end": c[1], "n_units": c[2]} for c in clusters[:6]
        ],
        "vestigial_2q21_2_detected": bool(vestigial),
        "vestigial_2q21_2_clusters": vestigial,
    }


def _eval_assembly(
    target_name: str,
    genome_label: str,
    fasta_path: Path,
    *,
    chr_map_path: Path | None = None,
    keep_chroms: set[str] | None = None,
    cen_de_novo: bool = False,
    check_2q13: bool = False,
    data_root: Path | None = None,
) -> dict[str, Any]:
    t0 = time.perf_counter()
    resolved_map = load_evidence_chr_map(chr_map_path) if chr_map_path else None
    cfg = EvidenceConfig(
        genome_label=genome_label,
        telomere_motif="auto",
        assembly_level="chromosome",
        its_degraded=True,
        de_novo_h2h=True,
        cen_de_novo=cen_de_novo,
    )
    if resolved_map is not None:
        use_map = (
            {k: v for k, v in resolved_map.items() if v in keep_chroms}
            if keep_chroms is not None
            else resolved_map
        )
        report = scan_genome(
            fasta_path,
            cfg,
            chr_map=use_map,
            bed_chromosomes_only=True,
        )
    elif keep_chroms is not None:
        id_map = {k: k for k in sorted(keep_chroms)}
        report = scan_genome(
            fasta_path,
            cfg,
            chr_map=id_map,
            bed_chromosomes_only=True,
        )
    else:
        report = scan_genome(fasta_path, cfg)
    t_total = time.perf_counter() - t0

    inferred_m = report.inferred_telomere_motif
    infer_counts = report.inferred_telomere_end_counts
    total_bp = sum(q.length for q in report.qc)
    qc_summary = {
        "n_chromosomes": len(report.qc),
        "total_mb": round(total_bp / 1e6, 2),
        "telomere_left_counts": dict(Counter(q.telomere_left for q in report.qc)),
        "telomere_right_counts": dict(Counter(q.telomere_right for q in report.qc)),
        "n_telomere_terminal_records": len(report.telomeres()),
    }
    its_sources = dict(Counter(r.source for r in report.its()))
    h2h_list = _summarize_h2h_features(report.its())
    dn_summary = _summarize_de_novo_scars(report.de_novo_h2h_scars)

    res: dict[str, Any] = {
        "target": target_name,
        "genome": genome_label,
        "status": "ok",
        "scan_sec": round(t_total, 2),
        "peak_rss_mib": _peak_rss_mib(),
        "inferred_telomere_motif": inferred_m,
        "telomere_motif_used": report.telomere_motif_used,
        "infer_end_counts": {k: v for k, v in infer_counts.items() if v > 0},
        "qc": qc_summary,
        "its_record_counts_by_source": its_sources,
        "h2h_its_total": len(h2h_list),
        "h2h_its_top_10": h2h_list[:10],
        "de_novo_h2h": dn_summary,
    }

    if check_2q13:
        # Locate Human 2q13 fusion scar (~113.60 Mb on chr2) in BOTH channels
        h2h_2q13 = [
            (rank, rec)
            for rank, rec in enumerate(h2h_list, start=1)
            if rec["chr"] == "2" and 113_595_000 <= rec["start"] <= 113_610_000
        ]
        dn_ordered = sorted(
            report.de_novo_h2h_scars,
            key=lambda s: (-s.balanced_score, -s.llr_score, -s.total_units, s.chr, s.start),
        )
        dn_2q13 = [
            (rank, s)
            for rank, s in enumerate(dn_ordered, start=1)
            if s.chr == "2" and 113_595_000 <= s.junction_bp <= 113_610_000
        ]
        res["human_2q13_audit"] = {
            "auto_h2h_detected": bool(h2h_2q13),
            "auto_h2h_rank": h2h_2q13[0][0] if h2h_2q13 else None,
            "auto_h2h_record": h2h_2q13[0][1] if h2h_2q13 else None,
            "de_novo_h2h_detected": bool(dn_2q13),
            "de_novo_h2h_rank": dn_2q13[0][0] if dn_2q13 else None,
            "de_novo_h2h_scar": (
                {
                    "start": dn_2q13[0][1].start,
                    "end": dn_2q13[0][1].end,
                    "junction_bp": dn_2q13[0][1].junction_bp,
                    "span_bp": dn_2q13[0][1].length,
                    "left_motif": dn_2q13[0][1].left_motif,
                    "right_motif": dn_2q13[0][1].right_motif,
                    "polarity": dn_2q13[0][1].polarity,
                    "total_units": dn_2q13[0][1].total_units,
                    "llr_score": dn_2q13[0][1].llr_score,
                }
                if dn_2q13
                else None
            ),
            "vestigial_2q21_2": (
                _audit_human_2q21_vestigial_centromere(
                    data_root, report.centromeres() if cen_de_novo else None
                )
                if data_root is not None
                else {"status": "not_evaluated"}
            ),
        }
    return res


def _run_target(
    target: str,
    data_root: Path,
    evidence_root: Path | None,
    *,
    cen_de_novo: bool,
) -> dict[str, Any]:
    vert_raw = data_root / "shared_vertebrates/raw"
    specs: dict[str, tuple[str, Path, tuple[str, ...], tuple[str, ...], set[str] | None, bool]] = {
        "human_chr2": (
            "Homo_sapiens",
            vert_raw / "Homo_sapiens",
            ("*_genomic.fna.gz", "*.fna", "*.fa.gz"),
            ("*_assembly_report.txt",),
            {"2"},
            True,
        ),
        "human_full": (
            "Homo_sapiens",
            vert_raw / "Homo_sapiens",
            ("*_genomic.fna.gz", "*.fna", "*.fa.gz"),
            ("*_assembly_report.txt",),
            set(PRIMARY_HUMAN_CHRS),
            True,
        ),
        "chimp": (
            "Pan_troglodytes",
            vert_raw / "Pan_troglodytes",
            ("*_genomic.fna.gz", "*.fna", "*.fa.gz"),
            ("*_assembly_report.txt",),
            None,
            False,
        ),
        "macaque": (
            "Macaca_mulatta",
            vert_raw / "Macaca_mulatta",
            ("*_genomic.fna.gz", "*.fna", "*.fa.gz"),
            ("*_assembly_report.txt",),
            None,
            False,
        ),
        "horse": (
            "Equus_caballus",
            vert_raw / "Equus_caballus",
            ("*_genomic.fna.gz", "*.fna", "*.fa.gz"),
            ("*_assembly_report.txt",),
            None,
            False,
        ),
        "chicken": (
            "Gallus_gallus",
            vert_raw / "Gallus_gallus",
            ("*_genomic.fna.gz", "*.fna", "*.fa.gz"),
            ("*_assembly_report.txt",),
            None,
            False,
        ),
        "maize": (
            "Zea_mays",
            data_root / "grass_murat2010/raw/Zea_mays",
            ("*.dna.toplevel.fa.gz", "*.fa.gz", "*.fna.gz"),
            (),
            {str(i) for i in range(1, 11)},
            False,
        ),
    }

    if target == "arabidopsis":
        cand_dirs = []
        if evidence_root is not None:
            cand_dirs.extend(
                [
                    evidence_root / "athaliana_colcen_v1_2/core",
                    evidence_root / "athaliana_colcen_v1_2/sources",
                ]
            )
        cand_dirs.extend(
            [
                data_root.parent / "pancake_evidence/athaliana_colcen_v1_2/core",
                data_root.parent / "pancake_evidence/athaliana_colcen_v1_2/sources",
            ]
        )
        fa_path = None
        for d in cand_dirs:
            fa_path = _find_first(d, ("ColCEN_v1_2.genome.fasta", "Col-CEN_v1.2.fasta.gz", "*.fa*"))
            if fa_path is not None:
                break
        if fa_path is None:
            return {"target": target, "status": "skipped_missing", "reason": "Arabidopsis FASTA not cached"}
        return _eval_assembly(
            target,
            "Arabidopsis_thaliana",
            fa_path,
            cen_de_novo=cen_de_novo,
            data_root=data_root,
        )

    if target not in specs:
        raise SystemExit(f"Unknown target {target!r}; choose from {', '.join(ALL_TARGETS)}")

    label, raw_dir, fa_pats, rep_pats, keep_chrs, check_2q13 = specs[target]
    fa_path = _find_first(raw_dir, fa_pats)
    if fa_path is None:
        return {
            "target": target,
            "genome": label,
            "status": "skipped_missing",
            "reason": f"FASTA not found under {raw_dir}",
        }
    rep_path = _find_first(raw_dir, rep_pats) if rep_pats else None
    return _eval_assembly(
        target,
        label,
        fa_path,
        chr_map_path=rep_path,
        keep_chroms=keep_chrs,
        cen_de_novo=cen_de_novo,
        check_2q13=check_2q13,
        data_root=data_root,
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Portable cross-genome evaluation for autonomous ITS & de novo H2H scar discovery."
    )
    parser.add_argument(
        "--data-root",
        default=None,
        help="Path to pancake_benchmarks root (falls back to PANCAKE_DATA_ROOT / PANCAKE_EXTERNAL_ROOT).",
    )
    parser.add_argument(
        "--evidence-root",
        default=None,
        help="Optional path to pancake_evidence directory (for Arabidopsis Col-CEN).",
    )
    parser.add_argument(
        "--species",
        default="all",
        help=f"Comma-separated targets from {','.join(ALL_TARGETS)} or 'all' (default: all).",
    )
    parser.add_argument(
        "--with-centromeres",
        action="store_true",
        help="Also run fresh de novo satellite centromere discovery (slower on multi-Gb genomes).",
    )
    parser.add_argument(
        "--out-json",
        default=None,
        help="Optional output JSON report path (e.g. its_autonomy_report.json).",
    )
    args = parser.parse_args(argv)

    data_root = _resolve_data_root(args.data_root)
    evidence_root = Path(args.evidence_root).expanduser() if args.evidence_root else None
    if args.species.strip().lower() == "all":
        targets = list(ALL_TARGETS)
    else:
        targets = [t.strip() for t in args.species.split(",") if t.strip()]

    results: list[dict[str, Any]] = []
    for target in targets:
        print(f"=== Running target: {target} ===", flush=True)
        res = _run_target(
            target,
            data_root,
            evidence_root,
            cen_de_novo=bool(args.with_centromeres),
        )
        results.append(res)
        if res["status"] != "ok":
            print(f"  [SKIP] {target}: {res.get('reason')}", flush=True)
            continue
        dn = res["de_novo_h2h"]
        print(
            f"  {target:<12} | {res['qc']['total_mb']:7.1f} Mb ({res['qc']['n_chromosomes']:2d} chr) "
            f"| infer={str(res['inferred_telomere_motif']):<8} | scan={res['scan_sec']:5.1f}s "
            f"| H2H-ITS={res['h2h_its_total']:3d} | de_novo_h2h={dn['n_total']:3d} "
            f"(G-H2H={dn['n_head_to_head_g_rich']}, C-T2T={dn['n_tail_to_tail_c_rich']})",
            flush=True,
        )
        if "human_2q13_audit" in res:
            a = res["human_2q13_audit"]
            print(
                f"    2q13 audit: auto_h2h={a['auto_h2h_detected']} (rank={a['auto_h2h_rank']}), "
                f"de_novo_h2h={a['de_novo_h2h_detected']} (rank={a['de_novo_h2h_rank']}), "
                f"2q21.2_cen={a['vestigial_2q21_2'].get('vestigial_2q21_2_detected')}",
                flush=True,
            )

    if not any(r["status"] == "ok" for r in results):
        raise SystemExit(
            f"No target FASTA files were found under {data_root}. "
            "Verify PANCAKE_DATA_ROOT / --data-root."
        )

    payload = {
        "targets_requested": targets,
        "results": results,
    }
    if args.out_json:
        out_p = Path(args.out_json)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out_p.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        print(f"Wrote report to {out_p}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
