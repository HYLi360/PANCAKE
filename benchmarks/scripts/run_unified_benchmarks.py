#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Unified 9-benchmark evaluation, fair AGORA comparison, and de-biased companion audit.

Runs ONE single frozen default PANCAKE configuration across all 9 benchmarks
(zero per-dataset switches, full fixed denominator max=100 / RI_max=88, full
stability + determinism verification), scores all AGORA variants (original,
relaxed plants -minSize=0.7 -maxSize=1.8, reconciled NHX gene trees, basic),
and computes:
1. Unified 9-benchmark full-denominator scoreboard (JSON + Markdown).
2. Common-Gene / Common-Marker Intersection ARI, V-measure, and D3 Signed F1
   between PANCAKE and AGORA on the exact shared mapped subset.
3. Singleton-stripped effective CAR counts & mammal msHSB integrity.
4. Multi-threshold Coverage-Accuracy curve across representative benchmarks.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
import sys
import time
import warnings
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

BENCH_ROOT = Path(__file__).resolve().parents[1]
REPO = next(
    (p for p in (BENCH_ROOT, *BENCH_ROOT.parents) if (p / "pyproject.toml").is_file()),
    BENCH_ROOT.parent,
)
def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return REPO / "data/_cache/pancake_benchmarks"


EXT_ROOT = _resolve_data_root()
SHARED_VERT = Path(os.environ.get("SHARED_VERTEBRATES", str(EXT_ROOT / "shared_vertebrates")))
OUT_ROOT = BENCH_ROOT / "results" / "runs"
REPORT_PATH = BENCH_ROOT / "results" / "cross_benchmark_report.json"
RESUME = False
SKIP_COV = False

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.evaluate.structure import (  # noqa: E402
    compute_partition_clustering,
    load_model_gene_occurrences,
)


def _load_mod(name: str, rel_path: str) -> Any:
    path = REPO / rel_path
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    # Put script directory temporarily on sys.path if needed
    sdir = str(path.parent)
    if sdir not in sys.path:
        sys.path.insert(0, sdir)
    spec.loader.exec_module(mod)
    return mod


def _load_cached_report(out_dir: Path) -> dict[str, Any] | None:
    for fname in ("rubric_score.json", "rubric_report.json", "score.json"):
        p = out_dir / fname
        if p.is_file():
            return json.loads(p.read_text(encoding="utf-8"))
    return None


def _run_or_cached(out_dir: Path, resume: bool, fn: Any) -> dict[str, Any]:
    if resume:
        cached = _load_cached_report(out_dir)
        if cached is not None:
            return cached
    return fn()


def _norm_row(bench: str, variant: str, tool: str, rep: dict[str, Any]) -> dict[str, Any]:
    """Normalize heterogeneous per-benchmark report dicts into a uniform summary record."""
    sc = rep["scores"]
    mt = rep["metrics"]
    if bench == "rosaceae_jung2012":
        ri = sc["resolution_independent_100"]
        ri_ns = sc.get("RI_100_singleton_debiased", ri)
        max_ev = sc["max_evaluable"]
        ri_max = sc["resolution_independent_max"]
        d1_2 = sc["D1_block_purity"]["D1_2_cross_genus_ortholog"]
        d2 = sc["D2_ancestral_partition"]["score"]
        d3 = sc["D3_adjacency_and_orientation"]["score"]
        d4 = sc["D4_polyploidy_and_landmarks"]["score"]
        d5 = sc["D5_cohesion_and_robustness"]["score"]
        n_car = mt["root_n_car"]
        n_car_ns = mt.get("root_n_car_non_singleton", n_car)
        cov = mt["ark9_curated"]["coverage"]
        ari = mt["ark9_curated"]["clustering"]["ari"]
        sf1 = mt["adjacencies_rosaceae"]["inter_block_eval"].get("signed_f1")
    elif bench == "grass_murat2010":
        ri = sc["RI_100"]
        ri_ns = sc.get("RI_100_singleton_debiased", ri)
        max_ev = sc["max_evaluable"]
        ri_max = max_ev - 12.0
        d1_2 = sc["D1_block_purity"]["D1_2_cross_subfamily_coassignment"]
        d2 = sc["D2_ancestral_partition"]["score"]
        d3 = sc["D3_adjacency_and_orientation"]["score"]
        d4 = sc["D4_polyploidy_and_landmarks"]["score"]
        d5 = sc["D5_cohesion_and_robustness"]["score"]
        n_car = mt["agk12_n_car"]
        n_car_ns = mt.get("agk12_n_car_non_singleton", n_car)
        cov = mt["agk12_partition"]["coverage"]
        ari = mt["agk12_partition"]["clustering"]["ari"]
        sf1 = mt["adjacencies_marker_order"]["AGK12"]["signed_f1"]
    elif bench == "marsupial_deakin2013":
        ri = sc["RI_100"]
        ri_ns = sc.get("RI_100_singleton_debiased", ri)
        max_ev = sc["max_evaluable"]
        ri_max = max_ev - 12.0
        d1_2 = sc["D1_block_purity"]["D1_2_four_clade_coassignment"]
        d2 = sc["D2_ancestral_partition"]["score"]
        d3 = sc["D3_adjacency_and_orientation"]["score"]
        d4 = sc["D4_fish_and_landmarks"]["score"]
        d5 = sc["D5_cohesion_and_robustness"]["score"]
        n_car = mt["marsupialia_n_car"]
        n_car_ns = mt.get("marsupialia_n_car_non_singleton", n_car)
        cov = mt["marsupialia_partition"]["coverage"]
        ari = mt["marsupialia_partition"]["clustering"]["ari"]
        sf1 = mt["adjacencies_marker_order"]["Marsupialia"]["signed_f1"]
    elif bench == "sunflower_ostevik2020":
        ri = sc["RI_100"]
        ri_ns = sc.get("RI_100_singleton_debiased", ri)
        max_ev = sc["max_evaluable"]
        ri_max = max_ev - 12.0
        d1_2 = sc["D1_block_purity"]["D1_2_four_helianthus_coassignment"]
        d2 = sc["D2_ancestral_partition"]["score"]
        d3 = sc["D3_adjacency_and_orientation"]["score"]
        d4 = sc["D4_hotspots_polarity_and_wgd"]["score"]
        d5 = sc["D5_cohesion_and_robustness"]["score"]
        n_car = mt["a_hel_n_car"]
        n_car_ns = mt.get("a_hel_n_car_non_singleton", n_car)
        cov = mt["four_helianthus_marker_coverage"]
        ari = mt["a_hel_cert15_partition"]["clustering"]["ari"]
        sf1 = mt["adjacencies_marker_order"]["A_Hel"]["signed_f1"]
    elif bench == "legume_ren2019":
        ri = sc["RI_100"]
        ri_ns = sc.get("RI_100_singleton_debiased", ri)
        max_ev = sc["max_evaluable"]
        ri_max = max_ev - 12.0
        d1_2 = sc["D1_block_purity"]["D1_2_three_clade_coassignment"]
        d2 = sc["D2_ancestral_partition"]["score"]
        d3 = sc["D3_adjacency_and_orientation"]["score"]
        d4 = sc["D4_wgd_dcs_and_panlegume_landmarks"]["score"]
        d5 = sc["D5_cohesion_and_robustness"]["score"]
        n_car = mt["a8_n_car"]
        n_car_ns = mt.get("a8_n_car_non_singleton", n_car)
        cov = mt["table_s1_marker_coverage"]
        ari = mt["partition_by_node"]["A8"]["ari"]
        sf1 = mt["adjacencies_marker_order"]["A8"]["signed_f1"]
    elif bench == "avian_damas2018":
        ri = sc["RI_100"]
        ri_ns = sc.get("RI_100_singleton_debiased", ri)
        max_ev = sc["max_evaluable"]
        ri_max = sc["ri_max_evaluable"]
        d1_2 = sc["D1_block_purity"]["D1_2_three_clade_coassignment"]
        d2 = sc["D2_ancestral_partition"]["score"]
        d3 = sc["D3_adjacency_and_orientation"]["score"]
        d4 = sc["D4_microchromosomes_and_avian_landmarks"]["score"]
        d5 = sc["D5_cohesion_and_robustness"]["score"]
        n_car = mt["avi_n_car"]
        n_car_ns = mt.get("avi_n_car_non_singleton", n_car)
        cov = mt["avi_ortholog_coverage"]
        ari = mt["partition_by_node"]["AVI"]["ari"]
        sf1 = mt["adjacencies_marker_order"]["AVI"]["signed_f1"]
    elif bench == "eutherian_kim2017":
        ri = sc["RI_100"]
        ri_ns = sc.get("RI_100_singleton_debiased", ri)
        max_ev = sc["max_evaluable"]
        ri_max = sc["ri_max_evaluable"]
        d1_2 = sc["D1_block_purity"]["D1_2_three_superorder_coassignment"]
        d2 = sc["D2_ancestral_partition"]["score"]
        d3 = sc["D3_adjacency_and_orientation"]["score"]
        d4 = sc["D4_fish_cytogenetics_and_eutherian_landmarks"]["score"]
        d5 = sc["D5_cohesion_and_robustness"]["score"]
        n_car = mt["eut_n_car"]
        n_car_ns = mt.get("eut_n_car_non_singleton", n_car)
        cov = mt["eut_sf_human_gene_coverage"]
        ari = mt["partition_by_node"]["EUT"]["raw_racf_ari"]
        sf1 = mt["adjacencies_sf_order"]["EUT"]["signed_f1"]
    elif bench == "mammal_damas2022":
        ri = round(float(sc["RI_100"]), 2)
        ri_ns = round(float(sc.get("RI_100_singleton_debiased", ri)), 2)
        max_ev = round(float(sc["native_max"]), 2)
        ri_max = round(float(sc["RI_max"]), 2)
        d1_2 = round(float(sc["D1_2_four_clade_coassignment"]), 2)
        d2 = round(float(sc["D2"]), 2)
        d3 = round(float(sc["D3"]), 2)
        d4 = round(float(sc["D4"]), 2)
        d5 = round(float(sc["D5"]), 2)
        n_car = mt["D5"]["aEUT_cars"]
        n_car_ns = mt["D5"].get("aEUT_cars_non_singleton", n_car)
        cov = rep["gate0"]["G3_min_anchor_coverage"]["aEUT_human_gene_coverage"]
        ari = mt["D2"]["by_node"]["aEUT"]["curated_ari"]
        sf1 = mt["D3"]["weighted_signed_f1"]
    elif bench == "brassicaceae_jiang2025":
        ri = round(float(sc["RI_100"]), 2)
        ri_ns = round(float(sc.get("RI_100_singleton_debiased", ri)), 2)
        max_ev = round(float(sc["native_max"]), 2)
        ri_max = round(float(sc["RI_max"]), 2)
        d1_2 = round(float(sc["D1_2_three_lineage_coassignment"]), 2)
        d2 = round(float(sc["D2"]), 2)
        d3 = round(float(sc["D3"]), 2)
        d4 = round(float(sc["D4"]), 2)
        d5 = round(float(sc["D5"]), 2)
        n_car = mt["D2"]["by_ancestor"]["ACBK"]["n_cars"]
        n_car_ns = mt["D5"].get("n_cars_non_singleton", {}).get("ACBK", n_car)
        cov = mt["D2"]["by_ancestor"]["ACBK"]["coverage"]
        ari = mt["D2"]["by_ancestor"]["ACBK"]["ari"]
        sf1 = mt["D3"]["mean_signed_f1"]
    else:
        raise ValueError(bench)

    return {
        "benchmark": bench,
        "variant": variant,
        "tool": tool,
        "status": rep["status"],
        "rubric_complete": rep.get("rubric_complete", True),
        "missing_components": rep.get("missing_components", []),
        "max_evaluable": max_ev,
        "ri_max": ri_max,
        "RI_100": round(float(ri), 2) if isinstance(ri, (int, float)) else ri,
        "RI_100_singleton_debiased": round(float(ri_ns), 2) if isinstance(ri_ns, (int, float)) else ri_ns,
        "D1_2": round(float(d1_2), 2),
        "D2": round(float(d2), 2),
        "D3": round(float(d3), 2),
        "D4": round(float(d4), 2),
        "D5": round(float(d5), 2),
        "n_car": n_car,
        "n_car_non_singleton": n_car_ns,
        "coverage": round(float(cov), 4),
        "ari": round(float(ari), 4) if isinstance(ari, (int, float)) else ari,
        "signed_f1": round(float(sf1), 4) if isinstance(sf1, (int, float)) else sf1,
    }


def _extract_mammal_extra(rep: dict[str, Any]) -> dict[str, Any]:
    mi = rep["metrics"]["D4"]["mshsb_integrity"]
    sc = rep["scores"]
    d5 = rep["metrics"]["D5"]
    return {
        "mshsb_raw_single_car_rate": mi["single_car_rate"],
        "mshsb_raw_dom_share": mi["mean_dominant_car_share"],
        "mshsb_ns_single_car_rate": mi["non_singleton_single_car_rate"],
        "mshsb_ns_dom_share": mi["non_singleton_mean_dominant_car_share"],
        "D4_3_raw": sc["D4_3_mshsb_car_integrity"],
        "D4_3_debiased_ns": sc["D4_3_debiased_non_singleton"],
        "aMAM_cars": d5["aMAM_cars"],
        "aMAM_cars_ns": d5["aMAM_cars_non_singleton"],
    }


# ---------------------------------------------------------------------------
# Common-Gene Intersection helper for de-biased PANCAKE vs AGORA comparison
# ---------------------------------------------------------------------------

def _eval_d3_on_subset(
    positions_by_item: dict[str, tuple[str, int, str]],
    certified_adjs: set[Any],
    item_subset: set[str],
) -> dict[str, Any]:
    """Compute exact directed adjacency recall/precision/F1 restricted to ``item_subset``."""
    from pancake.ancestral import canonical_directed_adjacency

    sub_cert = {
        da for da in certified_adjs if da[0][0] in item_subset and da[1][0] in item_subset
    }
    if not sub_cert:
        return {"n_cert_shared": 0, "signed_f1": None, "signed_precision": None, "signed_recall": None}

    by_car: dict[str, list[tuple[int, str, str]]] = defaultdict(list)
    for item in item_subset:
        pos = positions_by_item.get(item)
        if pos is None:
            continue
        cid, rank_idx, ori = pos
        by_car[cid].append((rank_idx, item, ori))

    model_signed: set[Any] = set()
    for cid, seq in by_car.items():
        seq.sort(key=lambda x: (x[0], x[1]))
        # Group exact ties (same rank_idx) so ties never fabricate edges
        groups: list[list[tuple[str, str]]] = []
        for rank_idx, item, ori in seq:
            if not groups or seq_prev_rank != rank_idx:  # type: ignore[name-defined]
                groups.append([(item, ori)])
            else:
                groups[-1].append((item, ori))
            seq_prev_rank = rank_idx
        for g1, g2 in zip(groups, groups[1:]):
            if len(g1) != 1 or len(g2) != 1:
                continue
            (m1, o1), (m2, o2) = g1[0], g2[0]
            if o1 in {"+", "-"} and o2 in {"+", "-"}:
                e1 = (m1, "t" if o1 == "+" else "h")
                e2 = (m2, "h" if o2 == "+" else "t")
                model_signed.add(canonical_directed_adjacency(e1, e2))

    tp = len(sub_cert & model_signed)
    prec = tp / len(model_signed) if model_signed else 0.0
    rec = tp / len(sub_cert) if sub_cert else 0.0
    f1 = (2.0 * prec * rec / (prec + rec)) if (prec + rec) > 0 else 0.0
    return {
        "n_cert_shared": len(sub_cert),
        "n_model_edges": len(model_signed),
        "tp": tp,
        "signed_precision": round(prec, 4),
        "signed_recall": round(rec, 4),
        "signed_f1": round(f1, 4),
    }


def _marker_within_block_pos(
    result: Any,
    atom_rank: dict[str, dict[str, int]],
    gene_occ: dict[tuple[str, str], list[dict]],
    block_id: str,
    sp_gene_pairs: list[tuple[str, str]],
) -> float | None:
    """Mean fractional coordinate in [0, 1] for a marker inside ``block_id`` (canonical + frame)."""
    a_map = atom_rank.get(block_id) or {}
    n_atoms = max(1, len(a_map))
    atom_oris: dict[str, str] = {}
    for rec in result.msus:
        if str(rec["msu_id"]) == block_id:
            atom_oris = {str(a): str(o) for a, o in (rec.get("atom_orientations") or {}).items()}
            break
    vals: list[float] = []
    for sp, gid in sp_gene_pairs:
        if not gid:
            continue
        for rec in gene_occ.get((sp, gid), ()):
            if str(rec["block_id"]) != block_id:
                continue
            aid = str(rec["atom_id"])
            apos = a_map.get(aid)
            if apos is None:
                continue
            col_rank = rec.get("column_rank")
            n_cols = int(rec.get("atom_n_columns") or 0)
            within_atom = (
                (float(col_rank) + 0.5) / n_cols
                if isinstance(col_rank, int) and n_cols > 0
                else 0.5
            )
            if atom_oris.get(aid, "+") == "-":
                within_atom = 1.0 - within_atom
            vals.append((float(apos) + within_atom) / n_atoms)
    if not vals:
        return None
    return sum(vals) / len(vals)


def _car_ordered_positions(
    result: Any,
    node_id: str,
    item_to_block: dict[str, str],
    item_rel_ori: dict[str, str],
    item_within_pos: dict[str, float] | None = None,
) -> dict[str, tuple[str, int, str]]:
    """Map each placed item to (car_id, monotonic_rank, ancestor_orientation)."""
    state = result.nodes_result.nodes.get(node_id) if getattr(result, "nodes_result", None) else None
    oriented = list(getattr(state, "oriented_chromosomes", ()) or ()) if state else []
    node = result.nodes[node_id]

    blk_pos: dict[str, tuple[str, int, str]] = {}
    if oriented:
        for cidx, och in enumerate(oriented, start=1):
            cid = f"{node_id}_C{cidx:03d}"
            for bidx, (bid, bori) in enumerate(och):
                blk_pos[str(bid)] = (cid, bidx, str(bori))
    else:
        for cidx, ch in enumerate(node.chromosomes, start=1):
            cid = f"{node_id}_C{cidx:03d}"
            for bidx, bid in enumerate(ch.msu_order):
                blk_pos[str(bid)] = (cid, bidx, "unknown")

    by_car_raw: dict[str, list[tuple[int, float, str, str]]] = defaultdict(list)
    for item, bid in item_to_block.items():
        bp = blk_pos.get(bid)
        if bp is None:
            continue
        cid, bidx, bori = bp
        sub_r = (item_within_pos or {}).get(item, 0.5)
        if bori == "-":
            sub_r = 1.0 - sub_r
        rori = item_rel_ori.get(item, "unknown")
        if bori in {"+", "-"} and rori in {"+", "-"}:
            aori = "+" if bori == rori else "-"
        else:
            aori = "unknown"
        by_car_raw[cid].append((bidx, sub_r, item, aori))

    out: dict[str, tuple[str, int, str]] = {}
    for cid, lst in by_car_raw.items():
        lst.sort(key=lambda x: (x[0], x[1], x[2]))
        rank_counter = 0
        prev_key = None
        for bidx, sub_r, item, aori in lst:
            cur_key = (bidx, round(sub_r, 8))
            if prev_key is not None and cur_key != prev_key:
                rank_counter += 1
            prev_key = cur_key
            out[item] = (cid, rank_counter, aori)
    return out


def compute_common_intersection(
    truth_map: dict[str, str],
    p_car_map: dict[str, str],
    a_car_map: dict[str, str],
    *,
    p_d3_sf1: float | None = None,
    a_d3_sf1: float | None = None,
    n_cert_shared: int | None = None,
) -> dict[str, Any]:
    valid_truth = {k: v for k, v in truth_map.items() if v}
    p_keys = set(p_car_map) & set(valid_truth)
    a_keys = set(a_car_map) & set(valid_truth)
    shared = sorted(p_keys & a_keys)
    n_tot = max(1, len(valid_truth))

    def _cl(keys: list[str], cmap: dict[str, str]) -> dict[str, Any]:
        if len(keys) < 5:
            return {"ari": None, "v_measure": None}
        cl = compute_partition_clustering([valid_truth[k] for k in keys], [cmap[k] for k in keys])
        return {"ari": round(float(cl["ari"]), 4), "v_measure": round(float(cl["v_measure"]), 4)}

    p_all = _cl(sorted(p_keys), p_car_map)
    a_all = _cl(sorted(a_keys), a_car_map)
    p_sh = _cl(shared, p_car_map)
    a_sh = _cl(shared, a_car_map)

    out: dict[str, Any] = {
        "n_ref_total": len(valid_truth),
        "n_pancake_mapped": len(p_keys),
        "n_agora_mapped": len(a_keys),
        "n_common_intersection": len(shared),
        "pancake_cov": round(len(p_keys) / n_tot, 4),
        "agora_cov": round(len(a_keys) / n_tot, 4),
        "common_cov": round(len(shared) / n_tot, 4),
        "pancake_ari_all": p_all["ari"],
        "agora_ari_all": a_all["ari"],
        "pancake_ari_common": p_sh["ari"],
        "agora_ari_common": a_sh["ari"],
        "delta_ari_common": (
            round(p_sh["ari"] - a_sh["ari"], 4)
            if (p_sh["ari"] is not None and a_sh["ari"] is not None)
            else None
        ),
        "pancake_v_common": p_sh["v_measure"],
        "agora_v_common": a_sh["v_measure"],
    }
    if p_d3_sf1 is not None and a_d3_sf1 is not None:
        out["common_d3_n_cert"] = n_cert_shared
        out["pancake_d3_sf1_common"] = round(float(p_d3_sf1), 4)
        out["agora_d3_sf1_common"] = round(float(a_d3_sf1), 4)
        out["delta_d3_sf1_common"] = round(float(p_d3_sf1) - float(a_d3_sf1), 4)
    return out


# ---------------------------------------------------------------------------
# Per-benchmark unified runners
# ---------------------------------------------------------------------------

def run_rosaceae(out_rows: list[dict], inter_rows: list[dict], cov_rows: list[dict]) -> None:
    mod = _load_mod("ros_eval", str(BENCH_ROOT / "rosaceae_jung2012/scripts/evaluate_structure.py"))
    cache = REPO / "data/_cache/rosaceae_jung2012"
    bench = BENCH_ROOT / "rosaceae_jung2012"
    r4 = cache / "multigenome_t6_default_4g"
    r3 = cache / "multigenome_t6_default_3g"
    coll = cache / "coll"

    for variant, og_rec in (("pancake_default", False), ("pancake_default_rec", True)):
        od = OUT_ROOT / "rosaceae_jung2012" / variant
        rep = _run_or_cached(
            od,
            RESUME,
            lambda od=od, variant=variant, og_rec=og_rec: mod.evaluate_pancake_run(
                r4,
                tag=f"ros_{variant}",
                skeleton="contiguous",
                min_block_columns=120,
                use_ploidy=True,
                coll_dir=coll,
                outgroup_recovery=og_rec,
                compare_3g_run_dir=r3,
                resolution_independent_d3=True,
                block_atom_order="medoid",
                check_determinism=True,
                out_dir=od,
            ),
        )
        out_rows.append(_norm_row("rosaceae_jung2012", variant, "PANCAKE", rep))

    # AGORA variants
    agora_variants = [
        ("agora_plants_orig", "agora_of_plants_4g", "agora_of_plants_3g", "agora_of_plants_4g_rep2"),
        ("agora_plants_relaxed", "agora_of_plants_relaxed_4g", "agora_of_plants_relaxed_3g", "agora_of_plants_relaxed_4g_rep2"),
        ("agora_nhx_plants", "agora_of_nhx_plants_4g", "agora_of_nhx_plants_3g", "agora_of_nhx_plants_4g_rep2"),
        ("agora_basic", "agora_of_basic_4g", "agora_of_basic_3g", "agora_of_basic_4g_rep2"),
    ]
    best_agora_dir = None
    best_agora_name = None
    best_agora_ri = -1.0
    for vname, d_main, d_sub, d_rep2 in agora_variants:
        em = bench / "results/scored" / d_main / "standard_export"
        es = bench / "results/scored" / d_sub / "standard_export"
        er = bench / "results/scored" / d_rep2 / "standard_export"
        if not em.is_dir():
            continue
        od = OUT_ROOT / "rosaceae_jung2012" / vname
        rep = _run_or_cached(
            od,
            RESUME,
            lambda od=od, vname=vname, em=em, es=es, er=er: mod.evaluate_pancake_run(
                None,
                tag=f"ros_{vname}",
                skeleton="external",
                min_block_columns=120,
                compare_3g_export_dir=es if es.is_dir() else None,
                export_dir=em,
                replicate_export_dir=er if er.is_dir() else None,
                resolution_independent_d3=True,
                out_dir=od,
            ),
        )
        nr = _norm_row("rosaceae_jung2012", vname, "AGORA", rep)
        out_rows.append(nr)
        if isinstance(nr["RI_100"], (int, float)) and nr["RI_100"] > best_agora_ri:
            best_agora_ri = float(nr["RI_100"])
            best_agora_dir, best_agora_name = em, vname

    # Common-gene intersection on Rosaceae (ARK9 curated + certified adjacencies)
    if best_agora_dir is not None:
        refs = mod.load_reference_inputs()
        cert_ref = mod.build_independent_certified_reference(refs["markers"], refs["tree_newick"])
        truth = {
            str(m["marker_id"]): str(m["ark9_curated"])
            for m in refs["markers"]
            if str(m["ark9_curated"]) not in mod.DEFAULT_UNASSIGNED_LABELS
        }
        g_by_m = defaultdict(list)
        for gr in refs["marker_genes"]:
            g_by_m[str(gr["marker_id"])].append(gr)

        def _extract_ros(export_d: Path):
            res = mod.load_standard_bundle(export_d)
            gocc, arank = load_model_gene_occurrences(res, export_d)
            ros_n = res.nodes["Rosaceae"]
            b2c = {str(b): f"Rosaceae_C{i:03d}" for i, ch in enumerate(ros_n.chromosomes, 1) for b in ch.msu_order}
            placed = set(b2c)

            def g2pb(sp: str, gid: str) -> tuple[str, str]:
                cnt = Counter(str(rec["block_id"]) for rec in gocc.get((sp, gid), ()) if str(rec["block_id"]) in placed)
                if not cnt:
                    return "unknown", "unmapped"
                bid = sorted(cnt.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
                return bid, b2c[bid]

            m2b, m2c = {}, {}
            for m in refs["markers"]:
                mid = str(m["marker_id"])
                votes: Counter[str] = Counter()
                for gr in g_by_m[mid]:
                    for sp, col in (("Ppe", "Ppe_gene"), ("Fve", "Fve_gene"), ("Mdo", "Mdo1_gene"), ("Mdo", "Mdo2_gene")):
                        gid = str(gr.get(col) or "")
                        if not gid:
                            continue
                        bid, _ = g2pb(sp, gid)
                        if bid != "unknown":
                            votes[bid] += 1
                if votes:
                    car_v: Counter[str] = Counter()
                    for b, c in votes.items():
                        car_v[b2c[b]] += c
                    dc = sorted(car_v.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
                    db = sorted(((b, c) for b, c in votes.items() if b2c[b] == dc), key=lambda kv: (-kv[1], kv[0]))[0][0]
                    m2b[mid] = db
                    m2c[mid] = dc
            lori = mod.extract_leaf_block_orientations(res, mod.ALL_SPECIES)
            mori = mod.infer_marker_block_relative_orientations(m2b, cert_ref["marker_species_orientations"], lori)
            return res, gocc, arank, g2pb, b2c, m2b, m2c, mori

        p_exp = OUT_ROOT / "rosaceae_jung2012/pancake_default/standard_export"
        p_res, p_gocc, p_arank, p_g2pb, p_b2c, p_m2b, p_m2c, p_mori = _extract_ros(p_exp)
        a_res, a_gocc, a_arank, a_g2pb, a_b2c, a_m2b, a_m2c, a_mori = _extract_ros(best_agora_dir)
        shared_m = set(p_m2b) & set(a_m2b) & set(truth)
        sub_cert = {da for da in cert_ref["certified_by_node"]["Rosaceae"] if da[0][0] in shared_m and da[1][0] in shared_m}
        p_d3 = mod.evaluate_marker_order_adjacencies(
            p_res, root_node="Rosaceae", genes_by_marker=g_by_m, gene_occ=p_gocc,
            gene_to_placed_block=p_g2pb, block_to_car=p_b2c,
            marker_dom_block={k: v for k, v in p_m2b.items() if k in shared_m},
            marker_rel_ori=p_mori, atom_rank=p_arank, certified_adjs=sub_cert, marker_ark9=truth,
        )
        a_d3 = mod.evaluate_marker_order_adjacencies(
            a_res, root_node="Rosaceae", genes_by_marker=g_by_m, gene_occ=a_gocc,
            gene_to_placed_block=a_g2pb, block_to_car=a_b2c,
            marker_dom_block={k: v for k, v in a_m2b.items() if k in shared_m},
            marker_rel_ori=a_mori, atom_rank=a_arank, certified_adjs=sub_cert, marker_ark9=truth,
        )
        inter = compute_common_intersection(
            truth, p_m2c, a_m2c,
            p_d3_sf1=p_d3["adj_eval"]["signed_f1"],
            a_d3_sf1=a_d3["adj_eval"]["signed_f1"],
            n_cert_shared=len(sub_cert),
        )
        inter_rows.append({"benchmark": "rosaceae_jung2012", "agora_ref": best_agora_name, **inter})

    # Coverage-Accuracy curve across min_block_columns
    if not SKIP_COV:
        for mbc in (40, 80, 120, 200):
            rep = mod.evaluate_pancake_run(
                r4, tag=f"ros_mbc{mbc}", skeleton="contiguous", min_block_columns=mbc,
                use_ploidy=True, coll_dir=coll, outgroup_recovery=False,
                compare_3g_run_dir=r3, resolution_independent_d3=True,
                block_atom_order="medoid", check_determinism=True, out_dir=None,
            )
            nr = _norm_row("rosaceae_jung2012", f"mbc_{mbc}", "PANCAKE", rep)
            cov_rows.append({"benchmark": "rosaceae_jung2012", "min_block_columns": mbc, **nr})


def run_grass(out_rows: list[dict], inter_rows: list[dict], cov_rows: list[dict]) -> None:
    mod = _load_mod("grass_eval", str(BENCH_ROOT / "grass_murat2010/scripts/score_rubric.py"))
    cache = EXT_ROOT / "grass_murat2010"
    bench = BENCH_ROOT / "grass_murat2010"
    r4 = cache / "multigenome_4grass_k8_orthquota"
    r5 = cache / "multigenome_5poales_k8_orthquota"
    r3 = cache / "multigenome_3grass_k8_orthquota"
    coll = cache / "coll"

    for variant, og_rec in (("pancake_default", False), ("pancake_default_rec", True)):
        od = OUT_ROOT / "grass_murat2010" / variant
        rep = _run_or_cached(
            od,
            RESUME,
            lambda od=od, variant=variant, og_rec=og_rec: mod.evaluate_grass_run(
                r4, tag=f"grass_{variant}", panel="4grass", skeleton="contiguous",
                coll_dir=coll, min_block_columns=120, clsb=True, spanning=True,
                outgroup_recovery=og_rec, use_ploidy=True, block_atom_order="medoid",
                compare_5p_run_dir=r5, compare_3g_run_dir=r3, check_determinism=True,
                out_dir=od,
            ),
        )
        out_rows.append(_norm_row("grass_murat2010", variant, "PANCAKE", rep))

    p_exp = OUT_ROOT / "grass_murat2010/pancake_default/standard_export"

    agora_variants = [
        ("agora_plants_orig", "agora_of_plants_4grass", "agora_of_plants_5poales", "agora_of_plants_3grass", "agora_of_plants_4grass_rep2"),
        ("agora_plants_relaxed", "agora_of_plants_relaxed_4grass", "agora_of_plants_relaxed_5poales", "agora_of_plants_relaxed_3grass", "agora_of_plants_relaxed_4grass_rep2"),
        ("agora_nhx_plants", "agora_of_nhx_plants_4grass", "agora_of_nhx_plants_5poales", "agora_of_nhx_plants_3grass", "agora_of_nhx_plants_4grass_rep2"),
        ("agora_basic", "agora_of_basic_4grass", "agora_of_basic_5poales", "agora_of_basic_3grass", "agora_of_basic_4grass_rep2"),
    ]
    best_agora_dir = None
    best_agora_name = None
    best_agora_ri = -1.0
    for vname, dm, d5, d3, dr2 in agora_variants:
        em = bench / "results/scored" / dm / "standard_export"
        e5 = bench / "results/scored" / d5 / "standard_export"
        e3 = bench / "results/scored" / d3 / "standard_export"
        er = bench / "results/scored" / dr2 / "standard_export"
        if not em.is_dir():
            continue
        od = OUT_ROOT / "grass_murat2010" / vname
        rep = _run_or_cached(
            od,
            RESUME,
            lambda od=od, vname=vname, em=em, e5=e5, e3=e3, er=er: mod.evaluate_grass_run(
                None, tag=f"grass_{vname}", panel="4grass", skeleton="external",
                compare_5p_export_dir=e5 if e5.is_dir() else None,
                compare_3g_export_dir=e3 if e3.is_dir() else None,
                export_dir=em, replicate_export_dir=er if er.is_dir() else None,
                out_dir=od,
            ),
        )
        nr = _norm_row("grass_murat2010", vname, "AGORA", rep)
        out_rows.append(nr)
        if isinstance(nr["RI_100"], (int, float)) and nr["RI_100"] > best_agora_ri:
            best_agora_ri = float(nr["RI_100"])
            best_agora_dir, best_agora_name = em, vname

    if best_agora_dir is not None:
        refs = mod.load_reference_inputs()
        cert_ref = mod.build_independent_certified_reference(refs["markers"], refs["tree_4g"])
        truth = {
            str(m["marker_id"]): str(m["agk12_chr"])
            for m in refs["markers"]
            if str(m["agk12_chr"]) not in mod.UNASSIGNED_LABELS
        }
        g_by_m = defaultdict(list)
        for gr in refs["marker_genes"]:
            g_by_m[str(gr["marker_id"])].append(gr)

        def _extract_grass(exp_d: Path):
            res = mod.load_standard_bundle(exp_d)
            gocc, arank = load_model_gene_occurrences(res, exp_d)
            nm = mod._map_markers_at_node(res.nodes["AGK12"], refs["markers"], g_by_m, gocc, arank)
            lori = mod.extract_leaf_block_orientations(res, mod.ALL_SPECIES)
            mori = mod.infer_marker_block_relative_orientations(
                nm["marker_dom_block"], cert_ref["marker_species_orientations"], lori
            )
            return res, gocc, arank, nm, mori

        p_res, p_gocc, p_arank, p_nm, p_mori = _extract_grass(p_exp)
        a_res, a_gocc, a_arank, a_nm, a_mori = _extract_grass(best_agora_dir)
        shared_m = set(p_nm["marker_dom_block"]) & set(a_nm["marker_dom_block"]) & set(truth)
        sub_cert = {da for da in cert_ref["certified_by_node"]["AGK12"] if da[0][0] in shared_m and da[1][0] in shared_m}
        p_d3 = mod.evaluate_marker_order_adjacencies_node(
            p_res, node_id="AGK12", genes_by_marker=g_by_m, gene_occ=p_gocc,
            gene_to_placed_block=p_nm["gene_to_placed_block"], block_to_car=p_nm["block_to_car"],
            marker_dom_block={k: v for k, v in p_nm["marker_dom_block"].items() if k in shared_m},
            marker_rel_ori=p_mori, atom_rank=p_arank, certified_adjs=sub_cert, marker_proto_label=truth,
        )
        a_d3 = mod.evaluate_marker_order_adjacencies_node(
            a_res, node_id="AGK12", genes_by_marker=g_by_m, gene_occ=a_gocc,
            gene_to_placed_block=a_nm["gene_to_placed_block"], block_to_car=a_nm["block_to_car"],
            marker_dom_block={k: v for k, v in a_nm["marker_dom_block"].items() if k in shared_m},
            marker_rel_ori=a_mori, atom_rank=a_arank, certified_adjs=sub_cert, marker_proto_label=truth,
        )
        inter = compute_common_intersection(
            truth, p_nm["marker_dom_car"], a_nm["marker_dom_car"],
            p_d3_sf1=p_d3["signed_f1"], a_d3_sf1=a_d3["signed_f1"], n_cert_shared=len(sub_cert),
        )
        inter_rows.append({"benchmark": "grass_murat2010", "agora_ref": best_agora_name, **inter})

    if not SKIP_COV:
        for mbc in (40, 80, 120, 200):
            rep = mod.evaluate_grass_run(
                r4, tag=f"grass_mbc{mbc}", panel="4grass", skeleton="contiguous",
                coll_dir=coll, min_block_columns=mbc, clsb=True, spanning=True,
                outgroup_recovery=False, use_ploidy=True, block_atom_order="medoid",
                compare_5p_run_dir=r5, compare_3g_run_dir=r3, check_determinism=True, out_dir=None,
            )
            cov_rows.append({"benchmark": "grass_murat2010", "min_block_columns": mbc, **_norm_row("grass_murat2010", f"mbc_{mbc}", "PANCAKE", rep)})


def run_marsupial(out_rows: list[dict], inter_rows: list[dict]) -> None:
    mod = _load_mod("mars_eval", str(BENCH_ROOT / "marsupial_deakin2013/scripts/score_rubric.py"))
    cache = EXT_ROOT / "marsupial_deakin2013"
    bench = BENCH_ROOT / "marsupial_deakin2013"
    r10 = cache / "multigenome_k8_orthquota"
    rp3 = cache / "multigenome_paper3_k8_orthquota"
    coll = cache / "coll"

    for variant, og_rec in (("pancake_default", False), ("pancake_default_rec", True)):
        od = OUT_ROOT / "marsupial_deakin2013" / variant
        rep = _run_or_cached(
            od,
            RESUME,
            lambda od=od, variant=variant, og_rec=og_rec: mod.evaluate_marsupial_run(
                r10, tag=f"mars_{variant}", panel="10g", skeleton="contiguous",
                coll_dir=coll, min_block_columns=120, clsb=True, spanning=True,
                outgroup_recovery=og_rec, block_atom_order="medoid",
                refine_nodes=(), compare_paper3_run_dir=rp3, check_determinism=True,
                out_dir=od,
            ),
        )
        out_rows.append(_norm_row("marsupial_deakin2013", variant, "PANCAKE", rep))

    p_exp = OUT_ROOT / "marsupial_deakin2013/pancake_default/standard_export"

    agora_variants = [
        ("agora_vertebrates_orig", "agora_of_vertebrates_10g", "agora_of_vertebrates_paper3", "agora_of_vertebrates_10g_rep2"),
        ("agora_nhx_vertebrates", "agora_of_nhx_vertebrates_10g", "agora_of_nhx_vertebrates_paper3", "agora_of_nhx_vertebrates_10g_rep2"),
        ("agora_basic", "agora_of_basic_10g", "agora_of_basic_paper3", "agora_of_basic_10g_rep2"),
    ]
    best_agora_dir = None
    best_agora_name = None
    for vname, dm, ds, dr2 in agora_variants:
        em = bench / "results/scored" / dm / "standard_export"
        es = bench / "results/scored" / ds / "standard_export"
        er = bench / "results/scored" / dr2 / "standard_export"
        if not em.is_dir():
            continue
        od = OUT_ROOT / "marsupial_deakin2013" / vname
        rep = _run_or_cached(
            od,
            RESUME,
            lambda od=od, vname=vname, em=em, es=es, er=er: mod.evaluate_marsupial_run(
                None, tag=f"mars_{vname}", panel="10g", skeleton="external",
                compare_paper3_export_dir=es if es.is_dir() else None,
                export_dir=em, replicate_export_dir=er if er.is_dir() else None,
                out_dir=od,
            ),
        )
        out_rows.append(_norm_row("marsupial_deakin2013", vname, "AGORA", rep))
        if vname == "agora_vertebrates_orig":
            best_agora_dir, best_agora_name = em, vname

    if best_agora_dir is not None:
        refs = mod.load_reference_inputs()
        cert_ref = mod.build_independent_certified_reference(refs["markers"], refs["tree_10g"])
        truth = {
            str(m["marker_id"]): str(m["anc_M"])
            for m in refs["markers"]
            if str(m["anc_M"]) not in mod.UNASSIGNED_LABELS
        }
        g_by_m = defaultdict(list)
        for gr in refs["marker_genes"]:
            g_by_m[str(gr["marker_id"])].append(gr)
        active_slots = tuple(s for s, sp in mod.SLOT_TO_SPECIES.items() if sp in mod.MARSUPIAL_SPECIES)

        def _extract_mars(exp_d: Path):
            res = mod.load_standard_bundle(exp_d)
            gocc, arank = load_model_gene_occurrences(res, exp_d)
            nm = mod._map_markers_at_node(res.nodes["Marsupialia"], refs["markers"], g_by_m, gocc, active_slots)
            lori = mod.extract_leaf_block_orientations(res, mod.ALL_SPECIES)
            mori = mod.infer_marker_block_relative_orientations(
                nm["marker_dom_block"], cert_ref["marker_species_orientations"], lori
            )
            return res, gocc, arank, nm, mori

        p_res, p_gocc, p_arank, p_nm, p_mori = _extract_mars(p_exp)
        a_res, a_gocc, a_arank, a_nm, a_mori = _extract_mars(best_agora_dir)
        shared_m = set(p_nm["marker_dom_block"]) & set(a_nm["marker_dom_block"]) & set(truth)
        sub_cert = {da for da in cert_ref["certified_by_node"]["Marsupialia"] if da[0][0] in shared_m and da[1][0] in shared_m}
        p_d3 = mod.evaluate_marker_order_adjacencies_node(
            p_res, node_id="Marsupialia", genes_by_marker=g_by_m, gene_occ=p_gocc,
            gene_to_placed_block=p_nm["gene_to_placed_block"], block_to_car=p_nm["block_to_car"],
            marker_dom_block={k: v for k, v in p_nm["marker_dom_block"].items() if k in shared_m},
            marker_rel_ori=p_mori, atom_rank=p_arank, certified_adjs=sub_cert,
            marker_proto_label=truth, active_slots=active_slots,
        )
        a_d3 = mod.evaluate_marker_order_adjacencies_node(
            a_res, node_id="Marsupialia", genes_by_marker=g_by_m, gene_occ=a_gocc,
            gene_to_placed_block=a_nm["gene_to_placed_block"], block_to_car=a_nm["block_to_car"],
            marker_dom_block={k: v for k, v in a_nm["marker_dom_block"].items() if k in shared_m},
            marker_rel_ori=a_mori, atom_rank=a_arank, certified_adjs=sub_cert,
            marker_proto_label=truth, active_slots=active_slots,
        )
        inter = compute_common_intersection(
            truth, p_nm["marker_dom_car"], a_nm["marker_dom_car"],
            p_d3_sf1=p_d3["signed_f1"], a_d3_sf1=a_d3["signed_f1"], n_cert_shared=len(sub_cert),
        )
        inter_rows.append({"benchmark": "marsupial_deakin2013", "agora_ref": best_agora_name, **inter})


def run_sunflower(out_rows: list[dict], inter_rows: list[dict]) -> None:
    mod = _load_mod("sun_eval", str(BENCH_ROOT / "sunflower_ostevik2020/scripts/score_rubric.py"))
    cache = EXT_ROOT / "sunflower_ostevik2020"
    bench = BENCH_ROOT / "sunflower_ostevik2020"
    r6 = cache / "multigenome_k8_orthquota"
    r5 = cache / "multigenome_5g_no_lactuca_k8_orthquota"
    coll = cache / "coll"

    for variant, og_rec in (("pancake_default", False), ("pancake_default_rec", True)):
        od = OUT_ROOT / "sunflower_ostevik2020" / variant
        rep = _run_or_cached(
            od,
            RESUME,
            lambda od=od, variant=variant, og_rec=og_rec: mod.evaluate_sunflower_run(
                r6, tag=f"sun_{variant}", panel="6g", skeleton="contiguous",
                coll_dir=coll, use_clsb=True, use_spanning=True, outgroup_recovery=og_rec,
                min_block_columns=120, scaffold_genomes=(), block_atom_order="medoid",
                compare_5g_run_dir=r5, check_determinism=True,
                write_export=(variant == "pancake_default"),
                out_dir=od,
            ),
        )
        out_rows.append(_norm_row("sunflower_ostevik2020", variant, "PANCAKE", rep))

    agora_variants = [
        ("agora_plants_orig", "agora_of_plants_6g", "agora_of_plants_5g_no_lactuca", "agora_of_plants_6g_rep2"),
        ("agora_plants_relaxed", "agora_of_plants_relaxed_6g", "agora_of_plants_relaxed_5g_no_lactuca", "agora_of_plants_relaxed_6g_rep2"),
        ("agora_basic", "agora_of_basic_6g", "agora_of_basic_5g_no_lactuca", "agora_of_basic_6g_rep2"),
    ]
    best_agora_dir = None
    best_agora_name = None
    best_agora_ri = -1.0
    for vname, dm, ds, dr2 in agora_variants:
        em = bench / "results/scored" / dm / "standard_export"
        es = bench / "results/scored" / ds / "standard_export"
        er = bench / "results/scored" / dr2 / "standard_export"
        if not em.is_dir():
            continue
        od = OUT_ROOT / "sunflower_ostevik2020" / vname
        rep = _run_or_cached(
            od,
            RESUME,
            lambda od=od, vname=vname, em=em, es=es, er=er: mod.evaluate_sunflower_run(
                None, tag=f"sun_{vname}", panel="6g", skeleton="external",
                export_dir=em, compare_5g_export_dir=es if es.is_dir() else None,
                replicate_export_dir=er if er.is_dir() else None,
                out_dir=od,
            ),
        )
        nr = _norm_row("sunflower_ostevik2020", vname, "AGORA", rep)
        out_rows.append(nr)
        if isinstance(nr["RI_100"], (int, float)) and nr["RI_100"] > best_agora_ri:
            best_agora_ri = float(nr["RI_100"])
            best_agora_dir, best_agora_name = em, vname

    if best_agora_dir is not None:
        markers, genes_by_m = mod.load_rbh_markers()
        cert_ref = mod.build_independent_certified_reference(markers, "6g")
        truth = {
            str(m["marker_id"]): str(m["a_hel_cert15"])
            for m in markers
            if str(m["a_hel_cert15"]) not in mod.UNASSIGNED_LABELS
        }
        p_exp = OUT_ROOT / "sunflower_ostevik2020/pancake_default/standard_export"

        def _extract_sun(exp_d: Path):
            res = mod.load_standard_bundle(exp_d)
            gocc, arank = load_model_gene_occurrences(res, exp_d)
            nm = mod._map_markers_at_node(res.nodes["A_Hel"], markers, genes_by_m, gocc, mod.NODE_DESCENDANT_HEL["A_Hel"])
            lori = mod.extract_leaf_block_orientations(res, mod.PANEL_SPECIES["6g"])
            mori = mod.infer_marker_block_relative_orientations(
                nm["marker_dom_block"], cert_ref["marker_species_orientations"], lori
            )
            return res, gocc, arank, nm, mori

        p_res, p_gocc, p_arank, p_nm, p_mori = _extract_sun(p_exp)
        a_res, a_gocc, a_arank, a_nm, a_mori = _extract_sun(best_agora_dir)
        shared_m = set(p_nm["marker_dom_block"]) & set(a_nm["marker_dom_block"]) & set(truth)
        sub_cert = {da for da in cert_ref["certified_by_node"]["A_Hel"] if da[0][0] in shared_m and da[1][0] in shared_m}
        p_d3 = mod._evaluate_marker_order_d3_node(
            p_res, node_id="A_Hel", genes_by_m=genes_by_m, gene_occ=p_gocc,
            gene_to_placed_block=p_nm["gene_to_placed_block"], block_to_car=p_nm["block_to_car"],
            marker_dom_block={k: v for k, v in p_nm["marker_dom_block"].items() if k in shared_m},
            marker_rel_ori=p_mori, atom_rank=p_arank, certified_adjs=sub_cert,
            marker_proto_label=truth, active_taxa=mod.NODE_DESCENDANT_HEL["A_Hel"],
        )
        a_d3 = mod._evaluate_marker_order_d3_node(
            a_res, node_id="A_Hel", genes_by_m=genes_by_m, gene_occ=a_gocc,
            gene_to_placed_block=a_nm["gene_to_placed_block"], block_to_car=a_nm["block_to_car"],
            marker_dom_block={k: v for k, v in a_nm["marker_dom_block"].items() if k in shared_m},
            marker_rel_ori=a_mori, atom_rank=a_arank, certified_adjs=sub_cert,
            marker_proto_label=truth, active_taxa=mod.NODE_DESCENDANT_HEL["A_Hel"],
        )
        inter = compute_common_intersection(
            truth, p_nm["marker_dom_car"], a_nm["marker_dom_car"],
            p_d3_sf1=p_d3["signed_f1"], a_d3_sf1=a_d3["signed_f1"], n_cert_shared=len(sub_cert),
        )
        inter_rows.append({"benchmark": "sunflower_ostevik2020", "agora_ref": best_agora_name, **inter})


def run_legume(out_rows: list[dict], inter_rows: list[dict]) -> None:
    mod = _load_mod("leg_eval", str(BENCH_ROOT / "legume_ren2019/scripts/score_rubric.py"))
    cache = REPO / "data/_cache/legume_ren2019"
    bench = BENCH_ROOT / "legume_ren2019"
    r10 = cache / "multigenome_t6_default_10g"
    r9 = cache / "multigenome_t6_default_9g"
    coll = cache / "coll"

    for variant, og_rec in (("pancake_default", False), ("pancake_default_rec", True)):
        od = OUT_ROOT / "legume_ren2019" / variant
        rep = _run_or_cached(
            od,
            RESUME,
            lambda od=od, variant=variant, og_rec=og_rec: mod.evaluate_legume_run(
                r10, tag=f"leg_{variant}", panel="10g", skeleton="contiguous",
                coll_dir=coll, use_clsb=True, use_spanning=True, outgroup_recovery=og_rec,
                min_block_columns=120, block_atom_order="medoid",
                compare_9g_run_dir=r9, check_determinism=True,
                write_export=(variant == "pancake_default"),
                out_dir=od,
            ),
        )
        out_rows.append(_norm_row("legume_ren2019", variant, "PANCAKE", rep))

    agora_variants = [
        ("agora_plants_orig", "agora_of_plants_10g", "agora_of_plants_9g_no_glycine", "agora_of_plants_10g_rep2"),
        ("agora_plants_relaxed", "agora_of_plants_relaxed_10g", "agora_of_plants_relaxed_9g_no_glycine", "agora_of_plants_relaxed_10g_rep2"),
        ("agora_basic", "agora_of_basic_10g", "agora_of_basic_9g_no_glycine", "agora_of_basic_10g_rep2"),
    ]
    best_agora_dir = None
    best_agora_name = None
    best_agora_ri = -1.0
    for vname, dm, ds, dr2 in agora_variants:
        em = bench / "results/scored" / dm / "standard_export"
        es = bench / "results/scored" / ds / "standard_export"
        er = bench / "results/scored" / dr2 / "standard_export"
        if not em.is_dir():
            continue
        od = OUT_ROOT / "legume_ren2019" / vname
        rep = _run_or_cached(
            od,
            RESUME,
            lambda od=od, vname=vname, em=em, es=es, er=er: mod.evaluate_legume_run(
                None, tag=f"leg_{vname}", panel="10g", skeleton="external",
                export_dir=em, compare_9g_export_dir=es if es.is_dir() else None,
                replicate_export_dir=er if er.is_dir() else None,
                out_dir=od,
            ),
        )
        nr = _norm_row("legume_ren2019", vname, "AGORA", rep)
        out_rows.append(nr)
        if isinstance(nr["RI_100"], (int, float)) and nr["RI_100"] > best_agora_ri:
            best_agora_ri = float(nr["RI_100"])
            best_agora_dir, best_agora_name = em, vname

    if best_agora_dir is not None:
        bed_idx = mod.build_bed_crosswalk("10g")
        ref = mod.load_table_s1_s2("10g", bed_idx)
        truth = {str(k): str(v) for k, v in ref["comps_by_node"]["A8"].items()}
        p_exp = OUT_ROOT / "legume_ren2019/pancake_default/standard_export"

        def _extract_leg(exp_d: Path):
            res = mod.load_standard_bundle(exp_d)
            gocc, arank = load_model_gene_occurrences(res, exp_d)
            nm = mod._map_markers_at_node(res.nodes["A8"], ref["markers"], ref["genes_by_m"], gocc, mod.NODE_DESCENDANT_SLOTS["A8"])
            lori = mod.extract_leaf_block_orientations(res, mod.PANEL_SPECIES["10g"])
            mori = mod.infer_marker_block_relative_orientations(
                nm["marker_dom_block"], ref["marker_species_orientations"], lori
            )
            return res, gocc, arank, nm, mori

        p_res, p_gocc, p_arank, p_nm, p_mori = _extract_leg(p_exp)
        a_res, a_gocc, a_arank, a_nm, a_mori = _extract_leg(best_agora_dir)
        shared_m = set(p_nm["marker_dom_block"]) & set(a_nm["marker_dom_block"]) & set(truth)
        sub_cert = {da for da in ref["certified_by_node"]["A8"] if da[0][0] in shared_m and da[1][0] in shared_m}
        p_d3 = mod._evaluate_marker_order_d3_node(
            p_res, node_id="A8", genes_by_m=ref["genes_by_m"], gene_occ=p_gocc,
            gene_to_placed_block=p_nm["gene_to_placed_block"], block_to_car=p_nm["block_to_car"],
            marker_dom_block={k: v for k, v in p_nm["marker_dom_block"].items() if k in shared_m},
            marker_rel_ori=p_mori, atom_rank=p_arank, certified_adjs=sub_cert,
            marker_clean7_chrs=ref["marker_clean7_chrs"], active_slots=mod.NODE_DESCENDANT_SLOTS["A8"],
        )
        a_d3 = mod._evaluate_marker_order_d3_node(
            a_res, node_id="A8", genes_by_m=ref["genes_by_m"], gene_occ=a_gocc,
            gene_to_placed_block=a_nm["gene_to_placed_block"], block_to_car=a_nm["block_to_car"],
            marker_dom_block={k: v for k, v in a_nm["marker_dom_block"].items() if k in shared_m},
            marker_rel_ori=a_mori, atom_rank=a_arank, certified_adjs=sub_cert,
            marker_clean7_chrs=ref["marker_clean7_chrs"], active_slots=mod.NODE_DESCENDANT_SLOTS["A8"],
        )
        inter = compute_common_intersection(
            truth, p_nm["marker_dom_car"], a_nm["marker_dom_car"],
            p_d3_sf1=p_d3["signed_f1"], a_d3_sf1=a_d3["signed_f1"], n_cert_shared=len(sub_cert),
        )
        inter_rows.append({"benchmark": "legume_ren2019", "agora_ref": best_agora_name, **inter})


def run_avian(out_rows: list[dict], inter_rows: list[dict]) -> None:
    mod = _load_mod("avi_eval", str(BENCH_ROOT / "avian_damas2018/scripts/score_rubric.py"))
    cache = EXT_ROOT / "avian_damas2018"
    bench = BENCH_ROOT / "avian_damas2018"
    r_full = cache / "runs/multigenome_full_k8_orthquota"
    r_chr = cache / "runs/multigenome_chrom_k8_orthquota"
    coll = cache / "coll"

    for variant, og_rec in (("pancake_default", False), ("pancake_default_rec", True)):
        od = OUT_ROOT / "avian_damas2018" / variant
        rep = _run_or_cached(
            od,
            RESUME,
            lambda od=od, variant=variant, og_rec=og_rec: mod.evaluate_avian_run(
                r_full, tag=f"avi_{variant}", panel="full", skeleton="contiguous",
                coll_dir=coll, use_clsb=True, use_spanning=True, outgroup_recovery=og_rec,
                min_block_columns=120, scaffold_mode="auto", block_atom_order="medoid",
                compare_chrom_run_dir=r_chr, check_determinism=True,
                write_export=(variant == "pancake_default"),
                out_dir=od,
            ),
        )
        out_rows.append(_norm_row("avian_damas2018", variant, "PANCAKE", rep))

    agora_variants = [
        ("agora_vertebrates_orig", "agora_of_vertebrates_full", "agora_of_vertebrates_chrom_only", "agora_of_vertebrates_full_rep2"),
        ("agora_basic", "agora_of_basic_full", "agora_of_basic_chrom_only", "agora_of_basic_full_rep2"),
    ]
    best_agora_dir = None
    for vname, dm, ds, dr2 in agora_variants:
        em = bench / "results/scored" / dm / "standard_export"
        es = bench / "results/scored" / ds / "standard_export"
        er = bench / "results/scored" / dr2 / "standard_export"
        if not em.is_dir():
            continue
        od = OUT_ROOT / "avian_damas2018" / vname
        rep = _run_or_cached(
            od,
            RESUME,
            lambda od=od, vname=vname, em=em, es=es, er=er: mod.evaluate_avian_run(
                None, tag=f"avi_{vname}", panel="full", skeleton="external",
                export_dir=em, compare_chrom_export_dir=es if es.is_dir() else None,
                replicate_export_dir=er if er.is_dir() else None,
                out_dir=od,
            ),
        )
        out_rows.append(_norm_row("avian_damas2018", vname, "AGORA", rep))
        if vname == "agora_vertebrates_orig":
            best_agora_dir = em

    if best_agora_dir is not None:
        ref = mod.build_independent_ortholog_reference("full")
        truth = {
            sym: ac
            for sym, smap in ref["orthologs"].items()
            for ac in (mod.avi_chr_for_tgu(smap["Taeniopygia_guttata"]["chr"], "AVI"),)
            if ac is not None
        }
        p_exp = OUT_ROOT / "avian_damas2018/pancake_default/standard_export"

        def _extract_avi(exp_d: Path):
            res, gocc, _ = mod.load_standard_bundle(exp_d)
            nm = mod._node_gene_and_marker_maps(res, "AVI", ref, gocc)
            return nm["sym_to_car"]

        inter = compute_common_intersection(truth, _extract_avi(p_exp), _extract_avi(best_agora_dir))
        inter_rows.append({"benchmark": "avian_damas2018", "agora_ref": "agora_vertebrates_orig", **inter})


def run_eutherian(out_rows: list[dict], inter_rows: list[dict], cov_rows: list[dict]) -> None:
    mod = _load_mod("eut_eval", str(BENCH_ROOT / "eutherian_kim2017/scripts/score_rubric.py"))
    cache = EXT_ROOT / "eutherian_kim2017"
    bench = BENCH_ROOT / "eutherian_kim2017"
    r21 = cache / "runs/multigenome_k8_orthquota"
    r20 = cache / "runs/multigenome_20g_no_gallus_k8_orthquota"
    coll = SHARED_VERT / "coll"

    for variant, og_rec in (("pancake_default", False), ("pancake_default_rec", True)):
        od = OUT_ROOT / "eutherian_kim2017" / variant
        rep = _run_or_cached(
            od,
            RESUME,
            lambda od=od, variant=variant, og_rec=og_rec: mod.evaluate_eutherian_run(
                r21, tag=f"eut_{variant}", panel="21g", skeleton="contiguous",
                coll_dir=coll, use_clsb=True, use_spanning=True, outgroup_recovery=og_rec,
                min_block_columns=120, block_atom_order="medoid",
                compare_20g_run_dir=r20, check_determinism=True,
                write_export=(variant == "pancake_default"),
                out_dir=od,
            ),
        )
        out_rows.append(_norm_row("eutherian_kim2017", variant, "PANCAKE", rep))

    agora_variants = [
        ("agora_vertebrates_orig", "agora_of_vertebrates_21g", "agora_of_vertebrates_20g_no_gallus", "agora_of_vertebrates_21g_rep2"),
        ("agora_basic", "agora_of_basic_21g", "agora_of_basic_20g_no_gallus", "agora_of_basic_21g_rep2"),
    ]
    best_agora_dir = None
    for vname, dm, ds, dr2 in agora_variants:
        em = cache / "agora/exports" / dm / "standard_export"
        if not em.is_dir():
            em = bench / "results/scored" / dm / "standard_export"
        es = cache / "agora/exports" / ds / "standard_export"
        if not es.is_dir():
            es = bench / "results/scored" / ds / "standard_export"
        er = cache / "agora/exports" / dr2 / "standard_export"
        if not er.is_dir():
            er = bench / "results/scored" / dr2 / "standard_export"
        if not em.is_dir():
            continue
        od = OUT_ROOT / "eutherian_kim2017" / vname
        rep = _run_or_cached(
            od,
            RESUME,
            lambda od=od, vname=vname, em=em, es=es, er=er: mod.evaluate_eutherian_run(
                None, tag=f"eut_{vname}", panel="21g", skeleton="external",
                export_dir=em, compare_20g_export_dir=es if es.is_dir() else None,
                replicate_export_dir=er if er.is_dir() else None,
                out_dir=od,
            ),
        )
        out_rows.append(_norm_row("eutherian_kim2017", vname, "AGORA", rep))
        if vname == "agora_vertebrates_orig":
            best_agora_dir = em

    if best_agora_dir is not None:
        ref = mod.load_reference()
        truth = {gid: sf["racf_id"] for gid, sf in ref["gene_to_sf_by_anc"]["EUT"].items()}
        p_exp = OUT_ROOT / "eutherian_kim2017/pancake_default/standard_export"

        def _extract_eut(exp_d: Path):
            res, gocc, _ = mod.load_standard_bundle(exp_d)
            nm = mod._node_maps(res, "EUT", ref, gocc)
            return nm["hsa_gene_to_car"]

        inter = compute_common_intersection(truth, _extract_eut(p_exp), _extract_eut(best_agora_dir))
        inter_rows.append({"benchmark": "eutherian_kim2017", "agora_ref": "agora_vertebrates_orig", **inter})

    if not SKIP_COV:
        for mbc in (40, 80, 120, 200):
            rep = mod.evaluate_eutherian_run(
                r21, tag=f"eut_mbc{mbc}", panel="21g", skeleton="contiguous",
                coll_dir=coll, use_clsb=True, use_spanning=True, outgroup_recovery=False,
                min_block_columns=mbc, block_atom_order="medoid",
                compare_20g_run_dir=r20, check_determinism=True, out_dir=None,
            )
            cov_rows.append({"benchmark": "eutherian_kim2017", "min_block_columns": mbc, **_norm_row("eutherian_kim2017", f"mbc_{mbc}", "PANCAKE", rep)})


def run_mammal(out_rows: list[dict], inter_rows: list[dict], mammal_extras: dict[str, Any]) -> None:
    mod = _load_mod("mam_eval", str(BENCH_ROOT / "mammal_damas2022/scripts/score_rubric.py"))
    cache = EXT_ROOT / "mammal_damas2022"
    r_full = cache / "cache/multigenome_full_k8_orthquota"
    r_n24 = cache / "cache/multigenome_n24_chr_k8_orthquota"
    coll = SHARED_VERT / "coll"
    ref = mod.load_reference()

    for variant, og_rec in (("pancake_default", False), ("pancake_default_rec", True)):
        od = OUT_ROOT / "mammal_damas2022" / variant
        rep = _run_or_cached(
            od,
            RESUME,
            lambda od=od, variant=variant, og_rec=og_rec: mod.score_run(
                run_dir=r_full, panel="full", skeleton="contiguous", coll_dir=coll,
                use_clsb=True, use_spanning=True, outgroup_recovery=og_rec,
                min_block_columns=120, block_atom_order="medoid",
                stability_run_dir=r_n24, check_determinism=True,
                write_export=(variant == "pancake_default"),
                out_dir=od,
                label=f"mam_{variant}", ref=ref,
            ),
        )
        out_rows.append(_norm_row("mammal_damas2022", variant, "PANCAKE", rep))
        mammal_extras[variant] = _extract_mammal_extra(rep)

    agora_variants = [
        ("agora_vertebrates_orig", "of_vertebrates_full_rep1", "of_vertebrates_n24_chr_rep1"),
        ("agora_basic", "of_basic_full_rep1", "of_basic_n24_chr_rep1"),
    ]
    best_agora_dir = None
    for vname, dm, ds in agora_variants:
        em = cache / "agora/exports" / dm
        es = cache / "agora/exports" / ds
        if not em.is_dir():
            continue
        od = OUT_ROOT / "mammal_damas2022" / vname
        rep = _run_or_cached(
            od,
            RESUME,
            lambda od=od, vname=vname, em=em, es=es: mod.score_run(
                export_dir=em, panel="full", skeleton="contiguous",
                stability_export_dir=es if es.is_dir() else None,
                external_determinism="exact",
                out_dir=od,
                label=f"mam_{vname}", ref=ref,
            ),
        )
        out_rows.append(_norm_row("mammal_damas2022", vname, "AGORA", rep))
        mammal_extras[vname] = _extract_mammal_extra(rep)
        if vname == "agora_vertebrates_orig":
            best_agora_dir = em

    if best_agora_dir is not None:
        truth_aeut = {gid: meta["anc_chr"] for gid, meta in ref["hsa_anc_map"]["aEUT"].items()}
        p_exp = OUT_ROOT / "mammal_damas2022/pancake_default/standard_export"

        def _extract_mam(exp_d: Path):
            res, gocc, _ = mod.load_standard_bundle(exp_d)
            nm = mod._node_maps(res, "aEUT", ref, gocc)
            return nm["hsa_gene_to_car"]

        inter = compute_common_intersection(truth_aeut, _extract_mam(p_exp), _extract_mam(best_agora_dir))
        inter_rows.append({"benchmark": "mammal_damas2022", "agora_ref": "agora_vertebrates_orig", **inter})


def run_brassicaceae(out_rows: list[dict], inter_rows: list[dict], cov_rows: list[dict]) -> None:
    mod = _load_mod("bra_eval", str(BENCH_ROOT / "brassicaceae_jiang2025/scripts/score_rubric.py"))
    cache = REPO / "data/_cache/brassicaceae_jiang2025"
    r34 = cache / "multigenome_k8_expanded34_orthquota_v3"
    r26 = cache / "multigenome_k8_expanded26_orthquota_v3"
    ref = mod.load_reference()

    for variant, og_rec in (("pancake_default", False), ("pancake_default_rec", True)):
        od = OUT_ROOT / "brassicaceae_jiang2025" / variant
        rep = _run_or_cached(
            od,
            RESUME,
            lambda od=od, variant=variant, og_rec=og_rec: mod.score_run(
                run_dir=r34, panel="expanded34", skeleton="contiguous", use_ploidy=True,
                use_clsb=True, use_spanning=True, outgroup_recovery=og_rec,
                min_block_columns=120, block_atom_order="medoid",
                stability_run_dir=r26, check_determinism=True,
                write_export=(variant == "pancake_default"),
                out_dir=od,
                label=f"bra_{variant}", ref=ref,
            ),
        )
        out_rows.append(_norm_row("brassicaceae_jiang2025", variant, "PANCAKE", rep))

    agora_variants = [
        ("agora_plants_relaxed", "of_plants_expanded34_rep1", "of_plants_expanded26_rep1"),
        ("agora_basic", "of_basic_expanded34_rep1", "of_basic_expanded26_rep1"),
    ]
    best_agora_dir = None
    for vname, dm, ds in agora_variants:
        em = cache / "agora/exports" / dm
        es = cache / "agora/exports" / ds
        if not em.is_dir():
            continue
        od = OUT_ROOT / "brassicaceae_jiang2025" / vname
        rep = _run_or_cached(
            od,
            RESUME,
            lambda od=od, vname=vname, em=em, es=es: mod.score_run(
                export_dir=em, panel="expanded34", skeleton="contiguous",
                stability_export_dir=es if es.is_dir() else None,
                external_determinism="exact",
                out_dir=od,
                label=f"bra_{vname}", ref=ref,
            ),
        )
        out_rows.append(_norm_row("brassicaceae_jiang2025", vname, "AGORA", rep))
        if vname == "agora_plants_relaxed":
            best_agora_dir = em

    if best_agora_dir is not None:
        truth_acbk = {
            g["current_gene"]: str(g["reference_chr"])
            for g in ref["ref_genes_by_anc"]["ACBK"]
            if g["current_gene"] is not None
        }
        p_exp = OUT_ROOT / "brassicaceae_jiang2025/pancake_default/standard_export"

        def _extract_bra(exp_d: Path):
            res, gocc, _ = mod.load_standard_bundle(exp_d, panel="expanded34")
            rnodes, _ = mod.resolve_reference_nodes(res.tree_newick)
            nm = mod._node_maps(res, "ACBK", rnodes["ACBK"][0], ref, gocc)
            return nm["ref_gene_to_car"]

        inter = compute_common_intersection(truth_acbk, _extract_bra(p_exp), _extract_bra(best_agora_dir))
        inter_rows.append({"benchmark": "brassicaceae_jiang2025", "agora_ref": "agora_plants_relaxed", **inter})

    if not SKIP_COV:
        for mbc in (40, 80, 120, 200):
            rep = mod.score_run(
                run_dir=r34, panel="expanded34", skeleton="contiguous", use_ploidy=True,
                use_clsb=True, use_spanning=True, outgroup_recovery=False,
                min_block_columns=mbc, block_atom_order="medoid",
                stability_run_dir=r26, check_determinism=True, out_dir=None,
                label=f"bra_mbc{mbc}", ref=ref,
            )
            cov_rows.append({"benchmark": "brassicaceae_jiang2025", "min_block_columns": mbc, **_norm_row("brassicaceae_jiang2025", f"mbc_{mbc}", "PANCAKE", rep)})


def main(argv: list[str] | None = None) -> int:
    global RESUME, SKIP_COV, EXT_ROOT, SHARED_VERT
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmarks", nargs="*", default=None)
    parser.add_argument("--resume", action="store_true", help="Reuse cached per-variant JSON reports under results/runs/.")
    parser.add_argument("--reuse-cov", action="store_true", help="Preserve existing coverage_accuracy_curve from results/cross_benchmark_report.json.")
    parser.add_argument("--data-root", type=Path, default=None, help="External benchmark data root (overrides PANCAKE_DATA_ROOT).")
    args = parser.parse_args(argv)
    if args.data_root is not None:
        EXT_ROOT = args.data_root.expanduser()
        os.environ["PANCAKE_DATA_ROOT"] = str(EXT_ROOT)
        SHARED_VERT = Path(os.environ.get("SHARED_VERTEBRATES", str(EXT_ROOT / "shared_vertebrates")))
    RESUME = bool(args.resume)
    SKIP_COV = bool(args.reuse_cov)
    out_json = REPORT_PATH
    prior_cov: list[dict[str, Any]] = []
    if SKIP_COV and out_json.is_file():
        prior_cov = json.loads(out_json.read_text(encoding="utf-8")).get("coverage_accuracy_curve", [])

    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    selected = set(
        args.benchmarks
        or (
            "rosaceae_jung2012",
            "grass_murat2010",
            "marsupial_deakin2013",
            "sunflower_ostevik2020",
            "legume_ren2019",
            "avian_damas2018",
            "eutherian_kim2017",
            "mammal_damas2022",
            "brassicaceae_jiang2025",
        )
    )
    ext_benchmarks = {
        "grass_murat2010",
        "marsupial_deakin2013",
        "sunflower_ostevik2020",
        "avian_damas2018",
        "eutherian_kim2017",
        "mammal_damas2022",
    }
    if (selected & ext_benchmarks) and not EXT_ROOT.is_dir():
        raise SystemExit(
            f"Missing external benchmark data root: {EXT_ROOT}. "
            "Pass --data-root or set PANCAKE_DATA_ROOT (or PANCAKE_EXTERNAL_ROOT) to your local pancake_benchmarks directory."
        )

    out_rows: list[dict[str, Any]] = []
    inter_rows: list[dict[str, Any]] = []
    cov_rows: list[dict[str, Any]] = []
    mammal_extras: dict[str, Any] = {}

    dispatch = [
        ("rosaceae_jung2012", lambda: run_rosaceae(out_rows, inter_rows, cov_rows)),
        ("grass_murat2010", lambda: run_grass(out_rows, inter_rows, cov_rows)),
        ("marsupial_deakin2013", lambda: run_marsupial(out_rows, inter_rows)),
        ("sunflower_ostevik2020", lambda: run_sunflower(out_rows, inter_rows)),
        ("legume_ren2019", lambda: run_legume(out_rows, inter_rows)),
        ("avian_damas2018", lambda: run_avian(out_rows, inter_rows)),
        ("eutherian_kim2017", lambda: run_eutherian(out_rows, inter_rows, cov_rows)),
        ("mammal_damas2022", lambda: run_mammal(out_rows, inter_rows, mammal_extras)),
        ("brassicaceae_jiang2025", lambda: run_brassicaceae(out_rows, inter_rows, cov_rows)),
    ]

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        for name, fn in dispatch:
            if name not in selected:
                continue
            t0 = time.time()
            print(f"=== Evaluating {name} ===", flush=True)
            fn()
            for r in [x for x in out_rows if x["benchmark"] == name]:
                print(
                    f"  {r['variant']:22s} [{r['status']:10s} max={r['max_evaluable']:5.1f}] "
                    f"RI={r['RI_100']:6.2f} (ns={r['RI_100_singleton_debiased']:6.2f}) | "
                    f"D2={r['D2']:5.2f} D3={r['D3']:5.2f} D4={r['D4']:5.2f} D5={r['D5']:4.2f} | "
                    f"CAR={r['n_car']}/{r['n_car_non_singleton']} cov={r['coverage']:.1%} ARI={r['ari']}",
                    flush=True,
                )
            print(f"  done in {time.time() - t0:.1f}s", flush=True)

    payload = {
        "frozen_default_config": {
            "multigenome": {
                "cut_rule": "backbone",
                "min_segment_columns": 8,
                "block_filter": "orthology_quota",
                "min_block_density": 0.5,
                "isolate_basal_outgroups": True,
                "filter_spanned_ends": False,
                "max_rounds": 0,
                "allow_copies": True,
                "use_ks": False,
            },
            "contiguous": {
                "skeleton": "contiguous",
                "min_block_columns": 120,
                "clsb_merge": True,
                "signed_outgroup_corroboration": True,
                "spanning": True,
                "outgroup_recovery": False,
                "satellite_interleaving_filter": True,
                "scaffold_auto_detect": True,
                "block_atom_order": "medoid",
                "refine_nodes": [],
            },
        },
        "scoreboard": out_rows,
        "common_gene_intersection": inter_rows,
        "coverage_accuracy_curve": prior_cov if (SKIP_COV and prior_cov) else cov_rows,
        "mammal_mshsb_debiased": mammal_extras,
    }
    out_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {out_json}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
