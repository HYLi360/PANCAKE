#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""D3 channel audit: split D3 into model-internal parsimony consistency vs independent reference
across all 5 benchmarks using certified_ancestral_marker_adjacencies(), plus verify
mainline conclusions hold on 100% independent references alone."""

from __future__ import annotations

import json
from pathlib import Path
import sys
from typing import Any

BENCH_ROOT = Path(__file__).resolve().parents[1]
REPO = next(
    (p for p in (BENCH_ROOT, *BENCH_ROOT.parents) if (p / "pyproject.toml").is_file()),
    BENCH_ROOT.parent,
)
RUNS_ROOT = BENCH_ROOT / "results" / "runs"
UNIFIED_REPORT = BENCH_ROOT / "results" / "cross_benchmark_report.json"

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.evaluate.structure import split_d3_channels  # noqa: E402


FIVE_PARSIMONY_D3_SPECS: dict[str, dict[str, Any]] = {
    "rosaceae_jung2012": {
        "d3_key": "D3_adjacency_and_orientation",
        "d3_1_key": "D3_1_certified_adjacency",
        "d3_2_key": "D3_2_within_block_orientation",
        "d3_3_key": "D3_3_model_edge_safety",
        "d1_1_key": ("D1_block_purity", "D1_1_diploid_block_purity"),
        "d2_parsimony_keys": [("D2_ancestral_partition", "D2_2_certified_segments")],
        "d2_parsimony_max": 10.0,
        "ri_key": "resolution_independent_100",
        "total_key": "total_score",
        "d3_3_source": "published_curated_ARK9 (Jung 2012 + Ireland 2021)",
    },
    "grass_murat2010": {
        "d3_key": "D3_adjacency_and_orientation",
        "d3_1_key": "D3_1_certified_adjacency_f1",
        "d3_2_key": "D3_2_orientation_fidelity",
        "d3_3_key": "D3_3_edge_safety",
        "d1_1_key": ("D1_block_purity", "D1_1_diploid_block_purity_excluded_in_RI"),
        "d2_parsimony_keys": [("D2_ancestral_partition", "D2_4_certified_segment_cohesion")],
        "d2_parsimony_max": 3.0,
        "ri_key": "RI_100",
        "total_key": "total_raw",
        "d3_3_source": "published_AGK12_and_Panicoideae (Murat 2010)",
    },
    "marsupial_deakin2013": {
        "d3_key": "D3_adjacency_and_orientation",
        "d3_1_key": "D3_1_certified_adjacency_f1",
        "d3_2_key": "D3_2_orientation_fidelity",
        "d3_3_key": "D3_3_edge_safety",
        "d1_1_key": ("D1_block_purity", "D1_1_ingroup_block_purity_excluded_in_RI"),
        "d2_parsimony_keys": [("D2_ancestral_partition", "D2_4_certified_segment_cohesion")],
        "d2_parsimony_max": 3.0,
        "ri_key": "RI_100",
        "total_key": "total_raw",
        "d3_3_source": "published_M1_M6_MX_curated_FISH (Deakin 2013)",
    },
    "sunflower_ostevik2020": {
        "d3_key": "D3_adjacency_and_orientation",
        "d3_1_key": "D3_1_certified_adjacency_f1",
        "d3_2_key": "D3_2_orientation_fidelity",
        "d3_3_key": "D3_3_edge_safety",
        "d1_1_key": ("D1_block_purity", "D1_1_ingroup_block_purity_excluded_in_RI"),
        "d2_parsimony_keys": [("D2_ancestral_partition", "D2_4_certified_segment_cohesion")],
        "d2_parsimony_max": 3.0,
        "ri_key": "RI_100",
        "total_key": "total_raw",
        "d3_3_source": "outgroup_polarized_A_Hel_cert15_and_clades (Ostevik 2020 + Badouin 2017 + Liu 2020)",
    },
    "legume_ren2019": {
        "d3_key": "D3_adjacency_and_orientation",
        "d3_1_key": "D3_1_certified_adjacency_f1",
        "d3_2_key": "D3_2_orientation_fidelity",
        "d3_3_key": "D3_3_edge_safety",
        "d1_1_key": ("D1_block_purity", "D1_1_clean7_diploid_block_purity_excluded_in_RI"),
        "d2_parsimony_keys": [
            ("D2_ancestral_partition", "D2_1_a8_certified_segments"),
            ("D2_ancestral_partition", "D2_2_millettioid_spine_A7_A6_A5"),
            ("D2_ancestral_partition", "D2_3_clade_ancestors_A4_A3_A2_A1"),
        ],
        "d2_parsimony_max": 18.0,
        "ri_key": "RI_100",
        "total_key": "total_raw",
        "d3_3_source": "parsimony_free_extant_clean7_cochromosomal_corroboration (Table S1 Ren 2019)",
    },
}


def _audit_report(bench: str, rep: dict[str, Any]) -> dict[str, Any]:
    spec = FIVE_PARSIMONY_D3_SPECS[bench]
    sc = rep["scores"]
    d3 = sc[spec["d3_key"]]
    d3_1 = float(d3[spec["d3_1_key"]])
    d3_2 = float(d3[spec["d3_2_key"]])
    d3_3 = float(d3[spec["d3_3_key"]])
    d1_sec, d1_k = spec["d1_1_key"]
    d1_1 = float(sc[d1_sec][d1_k])
    total_raw = float(sc[spec["total_key"]])
    ri_total_raw = total_raw - d1_1
    ri_100 = float(sc[spec["ri_key"]])
    d2_pars_pts = sum(float(sc[sec][k]) for sec, k in spec["d2_parsimony_keys"])

    split = split_d3_channels(
        d3_1,
        d3_2,
        d3_3,
        ri_total_raw=ri_total_raw,
        ri_max=88.0,
        d2_parsimony_pts=d2_pars_pts,
        d2_parsimony_max=float(spec["d2_parsimony_max"]),
        d3_3_source=str(spec["d3_3_source"]),
    )
    return {
        "RI_100": round(ri_100, 2),
        "D3_total": round(d3_1 + d3_2 + d3_3, 2),
        "D3_1": round(d3_1, 2),
        "D3_2": round(d3_2, 2),
        "D3_3": round(d3_3, 2),
        "channel_split": split,
    }


def main() -> int:
    if not RUNS_ROOT.is_dir():
        raise SystemExit(
            f"Missing unified benchmark run cache: {RUNS_ROOT}. "
            "Run benchmarks/scripts/run_unified_benchmarks.py first."
        )
    unified_rep = json.loads(UNIFIED_REPORT.read_text(encoding="utf-8"))
    out: dict[str, Any] = {
        "description": (
            "D3 channel separation between model-internal parsimony consistency "
            "(certified_ancestral_marker_adjacencies: D3_1 + D3_2, max 17.0) and "
            "independent external reference (D3_3, max 8.0) across the 5 affected "
            "benchmarks, plus strict parsimony-free RI_100 excluding D2 certified_segments."
        ),
        "five_parsimony_d3_benchmarks": {},
        "four_fully_external_reference_benchmarks": [
            "avian_damas2018",
            "eutherian_kim2017",
            "mammal_damas2022",
            "brassicaceae_jiang2025",
        ],
    }

    for bench in FIVE_PARSIMONY_D3_SPECS:
        bdir = RUNS_ROOT / bench
        variants: dict[str, Any] = {}
        for vdir in sorted(bdir.iterdir()):
            if not vdir.is_dir() or vdir.name.startswith("cov_"):
                continue
            jfiles = [jf for jf in sorted(vdir.glob("*.json")) if jf.name != "run_manifest.json"]
            for jf in jfiles:
                rep = json.loads(jf.read_text(encoding="utf-8"))
                if "scores" not in rep:
                    continue
                variants[vdir.name] = _audit_report(bench, rep)
                break

        # Pick PANCAKE frozen default and best AGORA variant by full RI_100
        pk = variants.get("pancake_default") or variants.get("pancake_frozen_default")
        agora_cands = {k: v for k, v in variants.items() if k.startswith("agora_")}
        best_agora_name = max(agora_cands, key=lambda k: agora_cands[k]["RI_100"])
        best_agora = agora_cands[best_agora_name]

        out["five_parsimony_d3_benchmarks"][bench] = {
            "d3_3_independent_source": FIVE_PARSIMONY_D3_SPECS[bench]["d3_3_source"],
            "pancake_frozen_default": pk,
            "best_agora_variant": best_agora_name,
            "best_agora": best_agora,
            "delta_pancake_minus_best_agora": {
                "RI_100_full": round(pk["RI_100"] - best_agora["RI_100"], 2),
                "D3_parsimony_consistency_17": round(
                    pk["channel_split"]["model_internal_parsimony_consistency"]["score"]
                    - best_agora["channel_split"]["model_internal_parsimony_consistency"]["score"],
                    2,
                ),
                "D3_independent_reference_8": round(
                    pk["channel_split"]["independent_reference"]["score"]
                    - best_agora["channel_split"]["independent_reference"]["score"],
                    2,
                ),
                "RI_100_independent_d3_only": round(
                    pk["channel_split"]["RI_100_independent_d3_only"]
                    - best_agora["channel_split"]["RI_100_independent_d3_only"],
                    2,
                ),
                "RI_100_strict_parsimony_free": round(
                    pk["channel_split"]["RI_100_strict_parsimony_free"]
                    - best_agora["channel_split"]["RI_100_strict_parsimony_free"],
                    2,
                ),
            },
            "all_variants": variants,
        }

    # Include full 9-benchmark independent-reference scoreboard summary
    nine_summary: dict[str, Any] = {}
    for bench, entry in out["five_parsimony_d3_benchmarks"].items():
        pk = entry["pancake_frozen_default"]
        ag = entry["best_agora"]
        nine_summary[bench] = {
            "d3_uses_parsimony_certified": True,
            "pancake_RI_100_full": pk["RI_100"],
            "agora_best_RI_100_full": ag["RI_100"],
            "pancake_RI_100_independent_d3_only": pk["channel_split"]["RI_100_independent_d3_only"],
            "agora_best_RI_100_independent_d3_only": ag["channel_split"]["RI_100_independent_d3_only"],
            "delta_independent_d3_only": entry["delta_pancake_minus_best_agora"]["RI_100_independent_d3_only"],
            "pancake_RI_100_strict_parsimony_free": pk["channel_split"]["RI_100_strict_parsimony_free"],
            "agora_best_RI_100_strict_parsimony_free": ag["channel_split"]["RI_100_strict_parsimony_free"],
            "delta_strict_parsimony_free": entry["delta_pancake_minus_best_agora"]["RI_100_strict_parsimony_free"],
        }
    for bench in out["four_fully_external_reference_benchmarks"]:
        rows = [r for r in unified_rep["scoreboard"] if r["benchmark"] == bench]
        pk_r = next(r for r in rows if r["tool"] == "PANCAKE" and r["variant"] == "pancake_default")
        ag_r = max((r for r in rows if r["tool"] == "AGORA"), key=lambda r: r["RI_100"])
        nine_summary[bench] = {
            "d3_uses_parsimony_certified": False,
            "pancake_RI_100_full": pk_r["RI_100"],
            "agora_best_RI_100_full": ag_r["RI_100"],
            "pancake_RI_100_independent_d3_only": pk_r["RI_100"],
            "agora_best_RI_100_independent_d3_only": ag_r["RI_100"],
            "delta_independent_d3_only": round(pk_r["RI_100"] - ag_r["RI_100"], 2),
            "pancake_RI_100_strict_parsimony_free": pk_r["RI_100"],
            "agora_best_RI_100_strict_parsimony_free": ag_r["RI_100"],
            "delta_strict_parsimony_free": round(pk_r["RI_100"] - ag_r["RI_100"], 2),
        }
    out["nine_benchmark_independent_summary"] = nine_summary

    out_path = BENCH_ROOT / "results" / "d3_channel_split.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}")
    print("\n=== 5-Benchmark D3 Channel Split (PANCAKE vs Best AGORA) ===")
    for bench, entry in out["five_parsimony_d3_benchmarks"].items():
        pk = entry["pancake_frozen_default"]
        ag = entry["best_agora"]
        d = entry["delta_pancake_minus_best_agora"]
        print(
            f"{bench:22s} | Full RI: {pk['RI_100']:5.2f} vs {ag['RI_100']:5.2f} ({d['RI_100_full']:+6.2f}) | "
            f"D3_pars(/17): {pk['channel_split']['model_internal_parsimony_consistency']['score']:5.2f} vs "
            f"{ag['channel_split']['model_internal_parsimony_consistency']['score']:5.2f} ({d['D3_parsimony_consistency_17']:+5.2f}) | "
            f"D3_ind(/8): {pk['D3_3']:4.2f} vs {ag['D3_3']:4.2f} ({d['D3_independent_reference_8']:+5.2f}) | "
            f"RI_indD3: {pk['channel_split']['RI_100_independent_d3_only']:5.2f} vs "
            f"{ag['channel_split']['RI_100_independent_d3_only']:5.2f} ({d['RI_100_independent_d3_only']:+6.2f}) | "
            f"RI_strictFree: {pk['channel_split']['RI_100_strict_parsimony_free']:5.2f} vs "
            f"{ag['channel_split']['RI_100_strict_parsimony_free']:5.2f} ({d['RI_100_strict_parsimony_free']:+6.2f})"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
