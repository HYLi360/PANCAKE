#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Portable intra-macro-block local ordering ablation driver.

Evaluates five post-projection intra-macro-block atom-ordering arms on any
PANCAKE multigenome run without modifying macro-block boundaries or CARs:

  1. ``reference``          — projection order (unchanged)
  2. ``legacy_medoid``      — baseline ``contiguous.py`` ``_apply_ancestor_atom_order``
  3. ``medoid``             — bug-fixed dominant-chrom signed medoid (unweighted)
  4. ``weighted_medoid``    — phylogenetically-damped quality-weighted signed medoid + polish
  5. ``parsimony_consensus``— Sankoff signed-adjacency assembly + interval splicing + polish

Optionally exports each arm through a benchmark's ``score_rubric.py``
``export_standard_bundle`` + ``--export-dir`` evaluator to compare exact D2, D3,
and ``RI_100`` scores while asserting zero D2 / CAR regression.

All paths are supplied via CLI flags or environment variables (no hardcoded
machine paths).
"""

from __future__ import annotations

import argparse
import copy
import importlib.util
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

from pancake.ancestral.contiguous import (
    KaryotypeConfig,
    _apply_ancestor_atom_order,
    reconstruct_contiguous_karyotypes,
)
from pancake.ancestral.local_order import (
    LocalOrderConfig,
    apply_local_order_refinement,
)
from pancake.ancestral.nodes import canonical_directed_adjacency
from pancake.ancestral.skeleton import _read_tsv
from pancake.sim.tree import TreeNode

DEFAULT_ARMS: tuple[str, ...] = (
    "reference",
    "legacy_medoid",
    "medoid",
    "weighted_medoid",
    "parsimony_consensus",
)


def _load_module(script_path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, script_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"failed to load Python module from {script_path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def _arm_signed_adjacencies(msus: list[dict[str, Any]]) -> dict[str, set]:
    out: dict[str, set] = {}
    for rec in msus:
        aids = list(rec["atom_ids"])
        oris = rec.get("atom_orientations") or {}
        adjs = set()
        for a1, a2 in zip(aids, aids[1:]):
            o1, o2 = oris.get(a1, "unknown"), oris.get(a2, "unknown")
            if o1 in {"+", "-"} and o2 in {"+", "-"}:
                e1 = (a1, "t" if o1 == "+" else "h")
                e2 = (a2, "h" if o2 == "+" else "t")
                adjs.add(canonical_directed_adjacency(e1, e2))
        out[str(rec["msu_id"])] = adjs
    return out


def _assert_zero_boundary_drift(
    baseline_msus: list[dict[str, Any]],
    arm_msus: list[dict[str, Any]],
    arm_name: str,
) -> None:
    if len(baseline_msus) != len(arm_msus):
        raise AssertionError(f"[{arm_name}] block count drifted: {len(baseline_msus)} vs {len(arm_msus)}")
    for b_rec, a_rec in zip(baseline_msus, arm_msus):
        if b_rec["msu_id"] != a_rec["msu_id"]:
            raise AssertionError(f"[{arm_name}] msu_id drifted: {b_rec['msu_id']} vs {a_rec['msu_id']}")
        if b_rec.get("signature") != a_rec.get("signature"):
            raise AssertionError(f"[{arm_name}] signature drifted on {b_rec['msu_id']}")
        if set(b_rec["atom_ids"]) != set(a_rec["atom_ids"]) or len(b_rec["atom_ids"]) != len(a_rec["atom_ids"]):
            raise AssertionError(f"[{arm_name}] atom set drifted on {b_rec['msu_id']}")


def _extract_rubric_summary(report: dict[str, Any]) -> dict[str, Any]:
    scores = report.get("scores") or report.get("dimensions") or {}
    d2 = scores.get("D2")
    if isinstance(d2, dict):
        d2 = d2.get("score")
    d3 = scores.get("D3") or scores.get("D3_adjacency_and_orientation")
    d3_detail: dict[str, Any] = {}
    if isinstance(d3, dict):
        d3_detail = dict(d3)
        d3 = d3.get("score")
    ri_100 = scores.get("RI_100")
    if ri_100 is None:
        ri_100 = report.get("RI_100")
    m3 = (report.get("metrics") or {}).get("D3") or {}
    return {
        "status": report.get("status", "unknown"),
        "RI_100": ri_100,
        "D2": d2,
        "D3": d3,
        "D3_detail": d3_detail,
        "mean_signed_f1": m3.get("mean_signed_f1") if isinstance(m3, dict) else None,
        "mean_ori_concordance": m3.get("mean_ori_concordance") if isinstance(m3, dict) else None,
    }


def run_ablation(
    run_dir: Path,
    *,
    tree_path: Path | None = None,
    ploidy_path: Path | None = None,
    spanning_coll_dir: Path | None = None,
    arms: tuple[str, ...] = DEFAULT_ARMS,
    min_block_columns: int = 120,
    clsb_merge: bool = True,
    out_dir: Path | None = None,
    score_script: Path | None = None,
    score_panel: str | None = None,
    score_root_node: str | None = None,
    score_extra_args: list[str] | None = None,
) -> dict[str, Any]:
    """Run local-order ablation across all requested arms on ``run_dir``."""
    tree_newick = tree_path.read_text(encoding="utf-8").strip() if tree_path else None
    cfg = KaryotypeConfig(
        min_block_columns=min_block_columns,
        clsb_merge=clsb_merge,
        block_atom_order="medoid",
    )
    base_result = reconstruct_contiguous_karyotypes(
        run_dir,
        tree_newick=tree_newick,
        ploidy_path=ploidy_path,
        spanning_coll_dir=spanning_coll_dir,
        config=cfg,
    )
    atoms = _read_tsv(run_dir / "atoms.tsv")
    tree_root = TreeNode.from_newick(base_result.tree_newick).ensure_node_names()
    ref_genomes = list(base_result.meta["ref_genomes"])
    ref_sel = base_result.meta.get("ref_genome_selection", {})
    poly_genomes = set(ref_sel.get("declared_polyploid_genomes", ())) | set(
        base_result.meta.get("empirical_polyploid_genomes", ())
    )
    scaf_genomes = set(ref_sel.get("scaffold_genomes", ()))
    basal_outgroups = set(base_result.meta.get("basal_outgroups", ()))
    noisy_genomes = set(ref_sel.get("noisy_downweighted_genomes", ())) | set(
        ref_sel.get("noisy_genome_audit", {}).get("flagged_noisy_genomes", ())
    )

    base_legacy_msus = copy.deepcopy(base_result.msus)
    for rec in base_legacy_msus:
        rec["atom_ids"] = list(rec.get("projection_atom_ids") or rec["atom_ids"])
        rec["atom_orientations"] = dict(
            rec.get("projection_atom_orientations") or rec.get("atom_orientations") or {}
        )
    _apply_ancestor_atom_order(base_legacy_msus, atoms, ref_genomes, strategy="medoid")
    legacy_msus = base_legacy_msus
    legacy_adjs = _arm_signed_adjacencies(legacy_msus)

    score_mod = _load_module(score_script, "_local_order_score_rubric") if score_script else None
    score_label_flag: str | None = None
    if score_script is not None:
        script_text = score_script.read_text(encoding="utf-8")
        if '"--label"' in script_text or "'--label'" in script_text:
            score_label_flag = "--label"
        elif '"--tag"' in script_text or "'--tag'" in script_text:
            score_label_flag = "--tag"

    arm_reports: dict[str, dict[str, Any]] = {}
    baseline_d2: float | None = None

    for arm in arms:
        arm_result = copy.deepcopy(base_result)
        if arm == "legacy_medoid":
            arm_result.msus = copy.deepcopy(legacy_msus)
            audit: dict[str, Any] = {"strategy": "legacy_medoid", "n_blocks": len(arm_result.msus)}
        elif arm == "reference":
            for rec in arm_result.msus:
                rec["atom_ids"] = list(rec.get("projection_atom_ids") or rec["atom_ids"])
                rec["atom_orientations"] = dict(
                    rec.get("projection_atom_orientations") or rec.get("atom_orientations") or {}
                )
                rec["ancestor_order_ref"] = rec.get("canonical_ref", "reference")
                rec["ancestor_order_polarity"] = "preserved"
            audit = {"strategy": "reference", "n_blocks": len(arm_result.msus)}
        else:
            audit = apply_local_order_refinement(
                arm_result.msus,
                atoms,
                ref_genomes,
                tree_root=tree_root,
                polyploid_genomes=poly_genomes,
                scaffold_genomes=scaf_genomes,
                basal_outgroups=basal_outgroups,
                noisy_genomes=noisy_genomes,
                config=LocalOrderConfig(strategy=arm),
            )

        _assert_zero_boundary_drift(legacy_msus, arm_result.msus, arm)
        arm_adjs = _arm_signed_adjacencies(arm_result.msus)
        n_blocks_diff_vs_legacy = sum(
            arm_adjs[bid] != legacy_adjs[bid] for bid in legacy_adjs
        )
        total_adjs = sum(len(v) for v in arm_adjs.values())
        shared_with_legacy = sum(
            len(arm_adjs[bid] & legacy_adjs[bid]) for bid in legacy_adjs
        )
        entry: dict[str, Any] = {
            "arm": arm,
            "n_blocks": len(arm_result.msus),
            "n_internal_signed_adjs": total_adjs,
            "n_blocks_diff_vs_legacy_medoid": n_blocks_diff_vs_legacy,
            "signed_adj_agreement_vs_legacy_medoid": (
                round(shared_with_legacy / total_adjs, 6) if total_adjs > 0 else 1.0
            ),
            "audit": audit,
        }

        if score_script is not None and score_mod is not None and out_dir is not None:
            exp_dir = out_dir / arm / "standard_export"
            exp_dir.mkdir(parents=True, exist_ok=True)
            export_kwargs: dict[str, Any] = {}
            if score_root_node:
                export_kwargs["root_node"] = score_root_node
            score_mod.export_standard_bundle(arm_result, run_dir, exp_dir, **export_kwargs)

            rubric_out = out_dir / arm / "rubric"
            rubric_out.mkdir(parents=True, exist_ok=True)
            cmd = [
                sys.executable,
                str(score_script),
                "--export-dir",
                str(exp_dir),
                "--out-dir",
                str(rubric_out),
            ]
            if score_label_flag is not None:
                cmd.extend([score_label_flag, f"local_order_{arm}"])
            if score_panel:
                cmd.extend(["--panel", score_panel])
            if score_extra_args:
                cmd.extend(score_extra_args)
            proc = subprocess.run(cmd, check=True, capture_output=True, text=True)
            entry["rubric_stdout"] = proc.stdout.strip()
            for fname in ("score.json", "rubric_report.json"):
                cand = rubric_out / fname
                if cand.is_file():
                    rep = json.loads(cand.read_text(encoding="utf-8"))
                    summary = _extract_rubric_summary(rep)
                    entry["rubric"] = summary
                    if arm == "legacy_medoid" and isinstance(summary.get("D2"), (int, float)):
                        baseline_d2 = float(summary["D2"])
                    elif (
                        baseline_d2 is not None
                        and isinstance(summary.get("D2"), (int, float))
                        and abs(float(summary["D2"]) - baseline_d2) > 1e-4
                    ):
                        raise AssertionError(
                            f"[{arm}] D2 drifted vs legacy_medoid: {summary['D2']} vs {baseline_d2}"
                        )
                    break

        arm_reports[arm] = entry

    payload = {
        "run_dir": str(run_dir),
        "n_ref_genomes": len(ref_genomes),
        "n_blocks": len(legacy_msus),
        "arms": arm_reports,
    }
    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "local_order_ablation.json").write_text(
            json.dumps(payload, indent=2) + "\n", encoding="utf-8"
        )
    return payload


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True, help="Multigenome run directory containing atoms.tsv")
    parser.add_argument("--tree", type=Path, default=None, help="Optional species tree Newick file")
    parser.add_argument("--ploidy", type=Path, default=None, help="Optional ploidy TSV file")
    parser.add_argument("--spanning-coll-dir", type=Path, default=None, help="Optional spanning .coll directory")
    parser.add_argument(
        "--arms",
        nargs="+",
        default=list(DEFAULT_ARMS),
        choices=list(DEFAULT_ARMS),
        help="Ordering arms to compare",
    )
    parser.add_argument("--min-block-columns", type=int, default=120)
    parser.add_argument("--clsb", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--out-dir", type=Path, default=None, help="Output directory for JSON summary and exports")
    parser.add_argument(
        "--score-script",
        type=Path,
        default=None,
        help="Optional benchmark score_rubric.py path to score each arm via --export-dir",
    )
    parser.add_argument("--score-panel", default=None, help="Optional --panel argument forwarded to score_rubric.py")
    parser.add_argument("--score-root-node", default=None, help="Optional root_node passed to export_standard_bundle")
    parser.add_argument(
        "--score-extra-arg",
        action="append",
        default=[],
        help="Extra argument forwarded to score_rubric.py (repeatable)",
    )
    args = parser.parse_args(argv)

    payload = run_ablation(
        args.run_dir,
        tree_path=args.tree,
        ploidy_path=args.ploidy,
        spanning_coll_dir=args.spanning_coll_dir,
        arms=tuple(args.arms),
        min_block_columns=args.min_block_columns,
        clsb_merge=args.clsb,
        out_dir=args.out_dir,
        score_script=args.score_script,
        score_panel=args.score_panel,
        score_root_node=args.score_root_node,
        score_extra_args=list(args.score_extra_arg),
    )
    for arm, info in payload["arms"].items():
        rubric = info.get("rubric") or {}
        line = (
            f"[{arm:20s}] blocks={info['n_blocks']} adjs={info['n_internal_signed_adjs']} "
            f"diff_blks_vs_legacy={info['n_blocks_diff_vs_legacy_medoid']} "
            f"agree={info['signed_adj_agreement_vs_legacy_medoid']:.4f}"
        )
        if rubric:
            line += (
                f" | RI_100={rubric.get('RI_100')} D2={rubric.get('D2')} D3={rubric.get('D3')} "
                f"sF1={rubric.get('mean_signed_f1')} ori={rubric.get('mean_ori_concordance')}"
            )
        print(line)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
