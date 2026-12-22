#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Portable cross-kingdom evaluation of pancake.multigenome.linkage_biology.

Evaluates evolutionary linkage & synteny-constraint biology across four cached
cross-kingdom multigenome benchmarks (skipping any panel whose local cache is
absent unless explicitly requested):

1. ``eutherian_kim2017`` (21g: 20 mammals + Gallus gallus)
   - Broken-stick CELB / GRB detection + BH-FDR (with Human BED physical Mb)
   - Phylogenetically-independent breakpoint reuse hotspots vs single-clade breaks
   - Human gene-family enrichment in overlays vs backbone (caller-supplied rules;
     zero hardcoded human gene names in core ``pancake/``!)
   - Ohno's Law inter- vs intra-chromosomal decomposition (Human Chr X)
2. ``avian_damas2018`` (20g birds, 8 draft assemblies automatically separated)
   - Quantitative macro vs microchromosome size-regime tests & Chr Z regime
   - Avian linkage stratigraphy & breakpoint reuse
3. ``grass_murat2010`` (4–5 Poaceae incl. *Zea mays* post-WGD)
   - Polyploid multi-copy Atom retention asymmetry & copy-slot dominance
4. ``brassicaceae_jiang2025`` (if locally cached)
   - Multi-polyploid Brassicaceae copy retention, breakpoint reuse, & stratigraphy

Portability (Hard Rule #8):
- Zero hardcoded machine paths; resolves benchmark data via ``--data-root``,
  ``PANCAKE_DATA_ROOT``, ``PANCAKE_EXTERNAL_ROOT``, ``PANCAKE_BENCH_DATA``, or
  repository-relative ``data/_cache/pancake_benchmarks``.
- Emits an actionable error mentioning ``PANCAKE_DATA_ROOT`` when the requested
  data root or required benchmark directories are missing.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

BENCH_ROOT = Path(__file__).resolve().parents[1]
REPO = next(
    (p for p in (BENCH_ROOT, *BENCH_ROOT.parents) if (p / "pyproject.toml").is_file()),
    BENCH_ROOT.parent,
)

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.multigenome.linkage_biology import (  # noqa: E402
    LinkageBiologyConfig,
    analyze_linkage_biology,
)

# Caller-supplied Human gene-family classification rules (kept strictly in this
# benchmark driver — core pancake.multigenome.linkage_biology is 100% taxon-agnostic).
HUMAN_GENE_FAMILY_RULES: tuple[tuple[str, str], ...] = (
    ("OR (Olfactory receptor)", r"^OR\d+[A-Z]"),
    ("ZNF (Zinc finger)", r"^ZNF\d+"),
    ("KRTAP (Keratin-assoc)", r"^KRTAP"),
    ("KRT (Keratin)", r"^KRT\d+"),
    ("HLA (MHC)", r"^HLA-"),
    ("HOX cluster", r"^HOX[A-D]\d+"),
    ("PCDH (Protocadherin)", r"^PCDH[ABG]"),
    ("Histone cluster", r"^H[1-4][A-Z0-9]|^HIST"),
    ("Taste/Vomeronasal R", r"^TAS2R|^VN1R"),
    ("CYP450", r"^CYP\d+"),
    ("UGT", r"^UGT\d+"),
    ("Primate segdup/rapid-evo", r"^PRAME|^NBPF|^GOLGA|^TBC1D3|^USP17|^DEFB|^SPATA31|^FAM90"),
    ("TRIM", r"^TRIM\d+"),
    ("SLC transporter", r"^SLC\d+"),
    ("Dev TF landmark", r"^(PAX\d|SOX\d|FOXP|TBX\d|IRX\d|DLX\d|SIX\d|MEIS\d|SHH|BMP\d|FGF\d|WNT\d|NOTCH\d)"),
    ("LOC (uncharacterized)", r"^LOC\d+"),
)


@dataclass(frozen=True)
class BenchmarkSpec:
    panel_id: str
    mg_tree_candidates: tuple[tuple[str, str], ...]
    bed_rel_candidates: tuple[str, ...]
    annotation_rel: str | None
    focal_genome: str | None
    use_human_rules: bool = False


BENCHMARK_SPECS: dict[str, BenchmarkSpec] = {
    "eutherian_kim2017": BenchmarkSpec(
        panel_id="eutherian_kim2017",
        mg_tree_candidates=(
            ("eutherian_kim2017/runs/multigenome_k8_orthquota", "eutherian_kim2017/inputs/tree.nwk"),
            ("eutherian_kim2017/multigenome_k8_orthquota", "eutherian_kim2017/inputs/tree.nwk"),
        ),
        bed_rel_candidates=(
            "shared_vertebrates/beds",
            "eutherian_kim2017/beds",
        ),
        annotation_rel="shared_vertebrates/gene_maps/Homo_sapiens.tsv",
        focal_genome="Homo_sapiens",
        use_human_rules=True,
    ),
    "avian_damas2018": BenchmarkSpec(
        panel_id="avian_damas2018",
        mg_tree_candidates=(
            ("avian_damas2018/runs/multigenome_full_k8_orthquota", "avian_damas2018/inputs/tree.nwk"),
            ("avian_damas2018/runs/multigenome_k8_orthquota", "avian_damas2018/inputs/tree.nwk"),
        ),
        bed_rel_candidates=(
            "avian_damas2018/beds",
            "shared_vertebrates/beds",
        ),
        annotation_rel=None,
        focal_genome="Gallus_gallus",
    ),
    "grass_murat2010": BenchmarkSpec(
        panel_id="grass_murat2010",
        mg_tree_candidates=(
            ("grass_murat2010/multigenome_4grass_k8_orthquota", "grass_murat2010/inputs/tree_4grass.nwk"),
            ("grass_murat2010/multigenome_5poales_k8_orthquota", "grass_murat2010/inputs/tree_5poales.nwk"),
        ),
        bed_rel_candidates=("grass_murat2010/beds",),
        annotation_rel=None,
        focal_genome="Oryza_sativa",
    ),
    "brassicaceae_jiang2025": BenchmarkSpec(
        panel_id="brassicaceae_jiang2025",
        mg_tree_candidates=(
            ("brassicaceae_jiang2025/runs/multigenome_expanded34_k8_orthquota", "brassicaceae_jiang2025/inputs/tree_expanded34_nuclear.nwk"),
            ("brassicaceae_jiang2025/multigenome_expanded34_k8_orthquota", "brassicaceae_jiang2025/inputs/tree_expanded34_nuclear.nwk"),
            ("brassicaceae_jiang2025/runs/multigenome_expanded26_k8_orthquota", "brassicaceae_jiang2025/inputs/tree_expanded26_nuclear.nwk"),
            ("brassicaceae_jiang2025/runs/multigenome_expanded19_k8_orthquota", "brassicaceae_jiang2025/inputs/tree_expanded19.nwk"),
        ),
        bed_rel_candidates=(
            "brassicaceae_jiang2025/beds_dedup",
            "brassicaceae_jiang2025/beds",
        ),
        annotation_rel=None,
        focal_genome="ath1s",
    ),
}

DEFAULT_PANELS: tuple[str, ...] = (
    "eutherian_kim2017",
    "avian_damas2018",
    "grass_murat2010",
    "brassicaceae_jiang2025",
)


def _resolve_data_root(cli_root: Path | None = None) -> Path:
    if cli_root is not None:
        return cli_root.expanduser()
    for var in (
        "PANCAKE_DATA_ROOT",
        "PANCAKE_EXTERNAL_ROOT",
        "PANCAKE_BENCH_DATA",
        "PANCAKE_BENCH_STORAGE",
    ):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return REPO / "data" / "_cache" / "pancake_benchmarks"


def _first_existing_dir(roots: list[Path], rels: tuple[str, ...]) -> Path | None:
    for root in roots:
        for rel in rels:
            cand = root / rel
            if cand.is_dir():
                return cand
    return None


def _first_existing_file(roots: list[Path], rel: str | None) -> Path | None:
    if not rel:
        return None
    for root in roots:
        cand = root / rel
        if cand.is_file():
            return cand
    return None


def evaluate_panel(
    spec: BenchmarkSpec,
    data_roots: list[Path],
    *,
    out_dir: Path | None,
    seed: int,
    n_mc: int,
    strict: bool,
) -> dict[str, Any]:
    mg_dir: Path | None = None
    matched_tree_rel: str | None = None
    for root in data_roots:
        for mg_rel, tree_rel in spec.mg_tree_candidates:
            cand = root / mg_rel
            if cand.is_dir():
                mg_dir = cand
                matched_tree_rel = tree_rel
                break
        if mg_dir is not None:
            break

    if mg_dir is None:
        msg = (
            f"[{spec.panel_id}] cached multigenome directory not found under "
            f"{[str(r) for r in data_roots]} (set PANCAKE_DATA_ROOT / "
            f"PANCAKE_EXTERNAL_ROOT or pass --data-root)"
        )
        if strict:
            raise FileNotFoundError(msg)
        return {"panel_id": spec.panel_id, "status": "skipped_missing_cache", "reason": msg}

    tree_path: Path | None = (BENCH_ROOT / matched_tree_rel) if matched_tree_rel else None
    if tree_path is not None and not tree_path.is_file():
        tree_path = None
    bed_dir = _first_existing_dir(data_roots, spec.bed_rel_candidates)
    annot_path = _first_existing_file(data_roots, spec.annotation_rel)

    panel_out = (out_dir / spec.panel_id) if out_dir is not None else None
    t0 = time.perf_counter()
    res = analyze_linkage_biology(
        mg_dir,
        tree_newick=tree_path,
        bed_dir=bed_dir,
        annotation_tsv=annot_path,
        focal_genome=spec.focal_genome,
        seed=seed,
        config=LinkageBiologyConfig(n_mc_replicates=n_mc),
        category_rules=(HUMAN_GENE_FAMILY_RULES if spec.use_human_rules and annot_path else None),
        outdir=panel_out,
    )
    elapsed = round(time.perf_counter() - t0, 3)

    # Compact highlights for cross-kingdom digest
    ohno_chrs = [
        {
            "chr": r.chromosome,
            "n_atoms": r.n_atoms,
            "total_cols": r.total_columns,
            "inter_H": r.inter_chr_partner_entropy,
            "rdom": r.reciprocal_dominance,
            "inter_sw": r.inter_chr_switch_rate,
            "intra_rearr": r.intra_chr_rearrangement_rate,
            "z_cons": r.inter_conservation_zscore,
        }
        for r in res.chromosome_regimes
        if r.regime_class == "ohno_conserved_chromosome"
    ]
    intact_chrs = [
        {
            "chr": r.chromosome,
            "n_atoms": r.n_atoms,
            "total_cols": r.total_columns,
            "inter_H": r.inter_chr_partner_entropy,
        }
        for r in res.chromosome_regimes
        if r.regime_class == "intact_stable_chromosome"
    ]
    top_enrich = [
        {
            "contrast": r.contrast,
            "category": r.category,
            "direction": r.direction,
            "fold": r.fold_enrichment,
            "odds_ratio": r.odds_ratio,
            "q_two_sided_bh": r.q_two_sided_bh,
        }
        for r in res.functional_enrichment
        if r.contrast == "overlays_vs_backbone" and r.q_two_sided_bh <= 0.05
    ][:12]
    poly_highlights = [
        {
            "genome": r.genome,
            "mean_copy": r.mean_copy_number,
            "multi_copy_frac": r.multi_copy_family_fraction,
            "med_cols_multi": r.median_cols_multi_copy,
            "med_cols_single": r.median_cols_single_copy,
            "p_len_mwu": r.p_copy_length_mwu,
            "homeolog_asym": r.mean_homeolog_asymmetry,
            "slot_status": r.copy_slot_dominance_status,
            "slot_p": r.copy_slot_dominance_p,
        }
        for r in res.polyploid_retention
        if r.multi_copy_family_fraction >= 0.10
    ]

    summary = res.to_summary_dict()
    return {
        "panel_id": spec.panel_id,
        "status": "ok",
        "elapsed_seconds": elapsed,
        "multigenome_dir": str(mg_dir),
        "focal_genome": res.focal_genome,
        "input_status": summary["input_status"],
        "counts": summary["counts"],
        "panel_summary": res.panel_summary,
        "ohno_conserved_chromosomes": ohno_chrs,
        "intact_stable_chromosomes": intact_chrs,
        "top_overlay_enrichment": top_enrich,
        "polyploid_highlights": poly_highlights,
        "top_celbs": summary["top_celb_candidates"][:10],
        "top_reuse_hotspots": summary["top_breakpoint_reuse_hotspots"][:10],
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--data-root",
        type=Path,
        default=None,
        help="Root directory of cached PANCAKE benchmarks (or set PANCAKE_DATA_ROOT / PANCAKE_EXTERNAL_ROOT)",
    )
    parser.add_argument(
        "--panels",
        nargs="+",
        default=list(DEFAULT_PANELS),
        choices=list(BENCHMARK_SPECS),
        help="Panels to evaluate serially",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Optional directory to write per-panel TSV/JSON tables and cross-kingdom report JSON",
    )
    parser.add_argument("--seed", type=int, default=42, help="Explicit deterministic RNG seed")
    parser.add_argument("--n-mc", type=int, default=2000, help="Monte Carlo null replicates")
    parser.add_argument(
        "--strict",
        action="store_true",
        help="Fail instead of skipping if any selected panel cache is absent",
    )
    args = parser.parse_args(argv)

    primary_root = _resolve_data_root(args.data_root)
    if not primary_root.is_dir():
        print(
            f"ERROR: benchmark data root does not exist: {primary_root}\n"
            f"Set PANCAKE_DATA_ROOT or PANCAKE_EXTERNAL_ROOT, or pass --data-root <path>.",
            file=sys.stderr,
        )
        return 2

    data_roots = [primary_root, REPO / "data" / "_cache"]
    results: dict[str, Any] = {}
    for panel_id in args.panels:
        spec = BENCHMARK_SPECS[panel_id]
        rep = evaluate_panel(
            spec,
            data_roots,
            out_dir=args.out_dir,
            seed=args.seed,
            n_mc=args.n_mc,
            strict=args.strict,
        )
        results[panel_id] = rep
        if rep["status"] == "ok":
            c = rep["counts"]
            print(
                f"[{panel_id}] ok ({rep['elapsed_seconds']}s) | focal={rep['focal_genome']} "
                f"| atoms={c['atom_conservation']} CELBs={c['celb_candidates']} "
                f"| reuse_hotspots={c['breakpoint_reuse_hotspots']} "
                f"| ov_hotspots={c['overlay_hotspots']} "
                f"| ohno_chrs={[x['chr'] for x in rep['ohno_conserved_chromosomes']]} "
                f"| intact_chrs={len(rep['intact_stable_chromosomes'])}"
            )
        else:
            print(f"[{panel_id}] {rep['status']}: {rep.get('reason', '')}")

    report = {
        "schema_version": "t_linkage_biology_eval_v1",
        "seed": args.seed,
        "n_mc_replicates": args.n_mc,
        "panels": results,
    }
    if args.out_dir is not None:
        args.out_dir.mkdir(parents=True, exist_ok=True)
        out_json = args.out_dir / "linkage_biology_report.json"
        out_json.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(f"Wrote report: {out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
