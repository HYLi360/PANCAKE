#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Species-tree NNI topology perturbation & short-branch ILS sensitivity benchmark.

Evaluates PANCAKE's frozen default ``contiguous`` reconstruction under controlled
species-tree perturbations (0-NNI baseline, short-branch ILS polytomy, 1-NNI
short-branch swaps, 1-NNI deep swaps, 2-NNI compound perturbations, and 3-NNI
severe cross-clade scrambles) across two representative 10-genome panels:

1. Animal: ``marsupial_deakin2013`` (10 vertebrates; classic Eometatheria/Australidelphia ILS);
2. Plant: ``legume_ren2019`` (10 legumes w/ Glycine WGD; classic Papilionoideae radiation).

Reports ancestral CAR ARI, RI_100, baseline-vs-perturbed CAR ARI stability,
branch-event Jaccard stability, WGD specificity, and ambiguity/conflict counts.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import importlib.util
import json
import os
from pathlib import Path
import sys
from typing import Any

BENCH_ROOT = Path(__file__).resolve().parents[1]
REPO = next(
    (p for p in (BENCH_ROOT, *BENCH_ROOT.parents) if (p / "pyproject.toml").is_file()),
    BENCH_ROOT.parent,
)

if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.ancestral import KaryotypeConfig, reconstruct_contiguous_karyotypes  # noqa: E402
from pancake.evaluate.structure import compute_partition_clustering  # noqa: E402

def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return REPO / "data/_cache/pancake_benchmarks"


EXT_ROOT = _resolve_data_root()
MARSUPIAL_CACHE = Path(os.environ.get("MARSUPIAL_CACHE", str(EXT_ROOT / "marsupial_deakin2013")))
LEGUME_CACHE = REPO / "data/_cache/legume_ren2019"

FROZEN_CFG = KaryotypeConfig(
    min_block_columns=120,
    clsb_merge=True,
    signed_outgroup_corroboration=True,
    outgroup_recovery=False,
    satellite_interleaving_filter=True,
    scaffold_auto_detect=True,
    block_atom_order="medoid",
)


def _load_mod(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _branch_event_signature_set(res) -> set[tuple[str, str, str]]:
    """Extract canonical (child_node_or_kind, event_kind, sorted_blocks_key) event set."""
    sigs: set[tuple[str, str, str]] = set()
    for br in res.branches:
        if br.has_wgd:
            sigs.add((br.child, "wgd", br.child))
        for ce in br.coupled_events:
            if ce.get("status") == "ambiguous":
                continue
            kind = str(ce.get("kind", ""))
            blks: set[str] = set()
            for k in ("broken", "gained"):
                for p in ce.get(k, ()):
                    blks.update(str(x) for x in p)
            for k in ("outer_blocks", "inner_blocks"):
                blks.update(str(x) for x in ce.get(k, ()))
            for k in ("block", "host_block", "satellite_block"):
                if ce.get(k):
                    blks.add(str(ce[k]))
            sigs.add((br.child, kind, ",".join(sorted(blks))))
    return sigs


def _block_car_map(res, node_id: str) -> dict[str, str]:
    kn = res.nodes.get(node_id)
    if kn is None:
        return {}
    out: dict[str, str] = {}
    for cv in kn.chromosomes:
        for bid in cv.msu_order:
            out.setdefault(str(bid), str(cv.chr_id))
    return out


def _jaccard(a: set, b: set) -> float:
    if not a and not b:
        return 1.0
    u = a | b
    return len(a & b) / len(u) if u else 1.0


def run_marsupial_perturbations() -> dict[str, Any]:
    mod = _load_mod(BENCH_ROOT / "marsupial_deakin2013/scripts/score_rubric.py", "mars_rubric_t11")
    run_dir = MARSUPIAL_CACHE / "multigenome_k8_orthquota"
    coll_dir = MARSUPIAL_CACHE / "coll"
    ploidy = BENCH_ROOT / "marsupial_deakin2013/inputs/ploidy.tsv"
    refs = mod.load_reference_inputs()
    markers = refs["markers"]
    genes_by_m: dict[str, list[dict[str, str]]] = defaultdict(list)
    for gr in refs["marker_genes"]:
        genes_by_m[str(gr["marker_id"])].append(gr)
    active_slots = tuple(s for s, sp in mod.SLOT_TO_SPECIES.items() if sp in mod.MARSUPIAL_SPECIES)
    ref_m_map = {
        m["marker_id"]: m["anc_M"]
        for m in markers
        if m["anc_M"] not in mod.UNASSIGNED_LABELS
    }

    trees = [
        (
            "baseline_0nni",
            0,
            "reference_topology",
            "(Gallus_gallus,(Ornithorhynchus_anatinus,(Homo_sapiens,((Monodelphis_domestica,Gracilinanus_agilis)Ameridelphia,(Dromiciops_gliroides,((Sarcophilus_harrisii,Sminthopsis_crassicaudata)Dasyuridae,(Notamacropus_eugenii,Trichosurus_vulpecula)Diprotodontia)Eometatheria)Australidelphia)Marsupialia)Theria)Mammalia)Amniota;",
        ),
        (
            "ils_polytomy_australidelphia",
            0,
            "short_branch_ILS_polytomy",
            "(Gallus_gallus,(Ornithorhynchus_anatinus,(Homo_sapiens,((Monodelphis_domestica,Gracilinanus_agilis)Ameridelphia,(Dromiciops_gliroides,(Sarcophilus_harrisii,Sminthopsis_crassicaudata)Dasyuridae,(Notamacropus_eugenii,Trichosurus_vulpecula)Diprotodontia)Australidelphia)Marsupialia)Theria)Mammalia)Amniota;",
        ),
        (
            "nni1_dgl_dasyuridae",
            1,
            "short_branch_ILS_NNI",
            "(Gallus_gallus,(Ornithorhynchus_anatinus,(Homo_sapiens,((Monodelphis_domestica,Gracilinanus_agilis)Ameridelphia,((Dromiciops_gliroides,(Sarcophilus_harrisii,Sminthopsis_crassicaudata)Dasyuridae)Eometatheria,(Notamacropus_eugenii,Trichosurus_vulpecula)Diprotodontia)Australidelphia)Marsupialia)Theria)Mammalia)Amniota;",
        ),
        (
            "nni1_dgl_diprotodontia",
            1,
            "short_branch_ILS_NNI",
            "(Gallus_gallus,(Ornithorhynchus_anatinus,(Homo_sapiens,((Monodelphis_domestica,Gracilinanus_agilis)Ameridelphia,((Sarcophilus_harrisii,Sminthopsis_crassicaudata)Dasyuridae,(Dromiciops_gliroides,(Notamacropus_eugenii,Trichosurus_vulpecula)Diprotodontia)Eometatheria)Australidelphia)Marsupialia)Theria)Mammalia)Amniota;",
        ),
        (
            "nni1_basal_dgl_ameridelphia",
            1,
            "deep_crown_NNI",
            "(Gallus_gallus,(Ornithorhynchus_anatinus,(Homo_sapiens,(((Monodelphis_domestica,Gracilinanus_agilis)Ameridelphia,Dromiciops_gliroides)AmeriDgl,((Sarcophilus_harrisii,Sminthopsis_crassicaudata)Dasyuridae,(Notamacropus_eugenii,Trichosurus_vulpecula)Diprotodontia)Eometatheria)Marsupialia)Theria)Mammalia)Amniota;",
        ),
        (
            "nni2_deep_plus_cross_clade",
            2,
            "compound_2NNI",
            "(Gallus_gallus,(Ornithorhynchus_anatinus,(Homo_sapiens,(((Sarcophilus_harrisii,Gracilinanus_agilis)Ameridelphia,Dromiciops_gliroides)AmeriDgl,((Monodelphis_domestica,Sminthopsis_crassicaudata)Dasyuridae,(Notamacropus_eugenii,Trichosurus_vulpecula)Diprotodontia)Eometatheria)Marsupialia)Theria)Mammalia)Amniota;",
        ),
        (
            "nni3_severe_scrambled",
            3,
            "severe_scrambled_control",
            "(Gallus_gallus,(Ornithorhynchus_anatinus,(Homo_sapiens,((Notamacropus_eugenii,Sarcophilus_harrisii)Ameridelphia,(Trichosurus_vulpecula,((Gracilinanus_agilis,Sminthopsis_crassicaudata)Dasyuridae,(Monodelphis_domestica,Dromiciops_gliroides)Diprotodontia)Eometatheria)Australidelphia)Marsupialia)Theria)Mammalia)Amniota;",
        ),
    ]

    results_list: list[dict[str, Any]] = []
    base_m2c: dict[str, str] | None = None
    base_events: set[tuple[str, str, str]] | None = None
    base_blks: dict[str, str] | None = None

    for name, nni_dist, category, nwk in trees:
        res = reconstruct_contiguous_karyotypes(
            run_dir,
            tree_newick=nwk,
            ploidy_path=ploidy,
            spanning_coll_dir=coll_dir,
            config=FROZEN_CFG,
            include_intermediates=False,
        )
        gocc, _ = mod.load_model_gene_occurrences(res, run_dir)
        nmap = mod._map_markers_at_node(res.nodes["Marsupialia"], markers, genes_by_m, gocc, active_slots)
        m2c = nmap["marker_dom_car"]
        shared_ref = sorted(set(m2c) & set(ref_m_map))
        cl_ref = compute_partition_clustering(
            [ref_m_map[m] for m in shared_ref],
            [m2c[m] for m in shared_ref],
        )
        # Also evaluate secondary internal clade (Australidelphia if present, else AmeriDgl)
        sec_nid = "Australidelphia" if "Australidelphia" in res.nodes else "AmeriDgl"
        sec_map = mod._map_markers_at_node(res.nodes[sec_nid], markers, genes_by_m, gocc, active_slots)
        sec_m2c = sec_map["marker_dom_car"]
        sec_shared = sorted(set(sec_m2c) & set(ref_m_map))
        cl_sec = compute_partition_clustering(
            [ref_m_map[m] for m in sec_shared],
            [sec_m2c[m] for m in sec_shared],
        )
        evs = _branch_event_signature_set(res)
        blks = _block_car_map(res, "Marsupialia")
        if base_m2c is None:
            base_m2c, base_events, base_blks = m2c, evs, blks

        shared_base = sorted(set(m2c) & set(base_m2c))
        cl_stab = compute_partition_clustering(
            [base_m2c[m] for m in shared_base],
            [m2c[m] for m in shared_base],
        )
        # Leaf-level terminal branch events (unaffected by internal node renaming)
        leaf_evs = {e for e in evs if e[0] in set(mod.MARSUPIAL_SPECIES)}
        base_leaf_evs = {e for e in base_events if e[0] in set(mod.MARSUPIAL_SPECIES)}
        wgd_branches = [f"{b.parent}->{b.child}" for b in res.branches if b.has_wgd]

        row = {
            "perturbation": name,
            "nni_distance": nni_dist,
            "category": category,
            "marsupialia_n_car": len(res.nodes["Marsupialia"].chromosomes),
            "marsupialia_marker_coverage": round(len(shared_ref) / max(1, len(ref_m_map)), 4),
            "marsupialia_ref_ari": round(float(cl_ref["ari"]), 4),
            "marsupialia_ref_v_measure": round(float(cl_ref["v_measure"]), 4),
            "marsupialia_ref_cohesion": round(float(cl_ref["reference_cohesion"]), 4),
            "secondary_clade_node": sec_nid,
            "secondary_clade_ref_ari": round(float(cl_sec["ari"]), 4),
            "stability_ari_vs_baseline": round(float(cl_stab["ari"]), 4),
            "all_branch_event_jaccard": round(_jaccard(evs, base_events), 4),
            "leaf_branch_event_jaccard": round(_jaccard(leaf_evs, base_leaf_evs), 4),
            "n_false_positive_wgd": len(wgd_branches),
            "n_ambiguous_branches": len(res.nodes_result.ambiguous_branches),
            "n_adjacency_conflicts": len(res.nodes_result.adjacency_conflicts),
        }
        results_list.append(row)
        print(
            f"[marsupial] {name:30s} (NNI={nni_dist}) | CAR={row['marsupialia_n_car']:2d} | "
            f"RefARI={row['marsupialia_ref_ari']:.4f} | StabARI={row['stability_ari_vs_baseline']:.4f} | "
            f"EvJacc={row['all_branch_event_jaccard']:.4f} (leaf={row['leaf_branch_event_jaccard']:.4f}) | "
            f"Ambig={row['n_ambiguous_branches']:2d} Conf={row['n_adjacency_conflicts']}"
        )
    return {"benchmark": "marsupial_deakin2013", "target_node": "Marsupialia", "runs": results_list}


def run_legume_perturbations() -> dict[str, Any]:
    mod = _load_mod(BENCH_ROOT / "legume_ren2019/scripts/score_rubric.py", "legume_rubric_t11")
    run_dir = LEGUME_CACHE / "multigenome_t6_default_10g"
    coll_dir = LEGUME_CACHE / "coll"
    ploidy = BENCH_ROOT / "legume_ren2019/inputs/ploidy.tsv"
    bed_idx = mod.build_bed_crosswalk("10g")
    s1 = mod.load_table_s1_s2("10g", bed_idx)
    markers = s1["markers"]
    genes_by_m = s1["genes_by_m"]
    ref_a8_seg = s1["comps_by_node"]["A8"]
    s2_ids = s1["s2_s1_ids"]

    trees = [
        (
            "baseline_0nni",
            0,
            "reference_topology",
            "(Prunus_persica,((Arachis_duranensis,Arachis_ipaensis)A1,((Cajanus_cajan,(Glycine_max,(Phaseolus_vulgaris,Vigna_radiata)A4)A5)A6,(Lotus_japonicus,(Medicago_truncatula,Cicer_arietinum)A2)A3)A7)A8)Root;",
        ),
        (
            "ils_polytomy_papilionoideae_a8",
            0,
            "short_branch_ILS_polytomy",
            "(Prunus_persica,((Arachis_duranensis,Arachis_ipaensis)A1,(Cajanus_cajan,(Glycine_max,(Phaseolus_vulgaris,Vigna_radiata)A4)A5)A6,(Lotus_japonicus,(Medicago_truncatula,Cicer_arietinum)A2)A3)A8)Root;",
        ),
        (
            "nni1_radiation_a1_with_a3",
            1,
            "short_branch_ILS_NNI",
            "(Prunus_persica,((Cajanus_cajan,(Glycine_max,(Phaseolus_vulgaris,Vigna_radiata)A4)A5)A6,((Arachis_duranensis,Arachis_ipaensis)A1,(Lotus_japonicus,(Medicago_truncatula,Cicer_arietinum)A2)A3)A7)A8)Root;",
        ),
        (
            "nni1_millettioid_cc_gm_swap",
            1,
            "within_clade_NNI",
            "(Prunus_persica,((Arachis_duranensis,Arachis_ipaensis)A1,((Glycine_max,(Cajanus_cajan,(Phaseolus_vulgaris,Vigna_radiata)A4)A5)A6,(Lotus_japonicus,(Medicago_truncatula,Cicer_arietinum)A2)A3)A7)A8)Root;",
        ),
        (
            "nni1_hologalegina_lj_ca_swap",
            1,
            "within_clade_NNI",
            "(Prunus_persica,((Arachis_duranensis,Arachis_ipaensis)A1,((Cajanus_cajan,(Glycine_max,(Phaseolus_vulgaris,Vigna_radiata)A4)A5)A6,(Cicer_arietinum,(Medicago_truncatula,Lotus_japonicus)A2)A3)A7)A8)Root;",
        ),
        (
            "nni2_radiation_plus_millettioid",
            2,
            "compound_2NNI",
            "(Prunus_persica,((Glycine_max,(Cajanus_cajan,(Phaseolus_vulgaris,Vigna_radiata)A4)A5)A6,((Arachis_duranensis,Arachis_ipaensis)A1,(Lotus_japonicus,(Medicago_truncatula,Cicer_arietinum)A2)A3)A7)A8)Root;",
        ),
        (
            "nni3_severe_scrambled",
            3,
            "severe_scrambled_control",
            "(Prunus_persica,((Phaseolus_vulgaris,Arachis_ipaensis)A1,((Lotus_japonicus,(Cicer_arietinum,(Arachis_duranensis,Vigna_radiata)A4)A5)A6,(Cajanus_cajan,(Medicago_truncatula,Glycine_max)A2)A3)A7)A8)Root;",
        ),
    ]

    results_list: list[dict[str, Any]] = []
    base_m2c: dict[str, str] | None = None
    base_events: set[tuple[str, str, str]] | None = None
    legume_leaves = set(mod.PANEL_SPECIES["10g"]) - {"Prunus_persica"}

    for name, nni_dist, category, nwk in trees:
        res = reconstruct_contiguous_karyotypes(
            run_dir,
            tree_newick=nwk,
            ploidy_path=ploidy,
            spanning_coll_dir=coll_dir,
            config=FROZEN_CFG,
            include_intermediates=False,
        )
        gocc, _ = mod.load_model_gene_occurrences(res, run_dir)
        a8_slots = tuple(s for s in mod.NODE_DESCENDANT_SLOTS["A8"] if mod.SLOT_TO_GENOME[s] in mod.PANEL_SPECIES["10g"])
        nmap = mod._map_markers_at_node(res.nodes["A8"], markers, genes_by_m, gocc, a8_slots)
        m2c = nmap["marker_dom_car"]
        shared_ref = sorted(set(m2c) & set(ref_a8_seg))
        cl_ref = compute_partition_clustering(
            [ref_a8_seg[m] for m in shared_ref],
            [m2c[m] for m in shared_ref],
        )
        # Table S2 independent core-192 cohesion
        s2_mapped = [m for m in s2_ids if m in m2c]
        evs = _branch_event_signature_set(res)
        if base_m2c is None:
            base_m2c, base_events = m2c, evs

        shared_base = sorted(set(m2c) & set(base_m2c))
        cl_stab = compute_partition_clustering(
            [base_m2c[m] for m in shared_base],
            [m2c[m] for m in shared_base],
        )
        leaf_evs = {e for e in evs if e[0] in legume_leaves}
        base_leaf_evs = {e for e in base_events if e[0] in legume_leaves}
        wgd_children = sorted(b.child for b in res.branches if b.has_wgd)

        row = {
            "perturbation": name,
            "nni_distance": nni_dist,
            "category": category,
            "a8_n_car": len(res.nodes["A8"].chromosomes),
            "a8_marker_coverage": round(len(shared_ref) / max(1, len(ref_a8_seg)), 4),
            "a8_ref_ari": round(float(cl_ref["ari"]), 4),
            "a8_ref_v_measure": round(float(cl_ref["v_measure"]), 4),
            "a8_ref_cohesion": round(float(cl_ref["reference_cohesion"]), 4),
            "table_s2_coverage": round(len(s2_mapped) / max(1, len(s2_ids)), 4),
            "stability_ari_vs_baseline": round(float(cl_stab["ari"]), 4),
            "all_branch_event_jaccard": round(_jaccard(evs, base_events), 4),
            "leaf_branch_event_jaccard": round(_jaccard(leaf_evs, base_leaf_evs), 4),
            "glycine_wgd_detected": wgd_children == ["Glycine_max"],
            "wgd_children": wgd_children,
            "n_ambiguous_branches": len(res.nodes_result.ambiguous_branches),
            "n_adjacency_conflicts": len(res.nodes_result.adjacency_conflicts),
        }
        results_list.append(row)
        print(
            f"[legume   ] {name:30s} (NNI={nni_dist}) | CAR={row['a8_n_car']:2d} | "
            f"RefARI={row['a8_ref_ari']:.4f} | StabARI={row['stability_ari_vs_baseline']:.4f} | "
            f"EvJacc={row['all_branch_event_jaccard']:.4f} (leaf={row['leaf_branch_event_jaccard']:.4f}) | "
            f"GmWGD={row['glycine_wgd_detected']} Ambig={row['n_ambiguous_branches']:2d} Conf={row['n_adjacency_conflicts']}"
        )
    return {"benchmark": "legume_ren2019", "target_node": "A8", "runs": results_list}


def main(argv: list[str] | None = None) -> int:
    global EXT_ROOT, MARSUPIAL_CACHE
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=None, help="External benchmark data root (overrides PANCAKE_DATA_ROOT).")
    args = parser.parse_args(argv)
    if args.data_root is not None:
        EXT_ROOT = args.data_root.expanduser()
        os.environ["PANCAKE_DATA_ROOT"] = str(EXT_ROOT)
        MARSUPIAL_CACHE = Path(os.environ.get("MARSUPIAL_CACHE", str(EXT_ROOT / "marsupial_deakin2013")))
    if not MARSUPIAL_CACHE.is_dir():
        raise SystemExit(
            f"Missing marsupial external cache: {MARSUPIAL_CACHE}. "
            "Pass --data-root or set PANCAKE_DATA_ROOT (or PANCAKE_EXTERNAL_ROOT / MARSUPIAL_CACHE) to your local pancake_benchmarks directory."
        )
    report = {
        "description": "Species-tree NNI topology perturbation and short-branch ILS sensitivity study.",
        "panels": [
            run_marsupial_perturbations(),
            run_legume_perturbations(),
        ],
    }
    out_path = BENCH_ROOT / "results" / "tree_perturbation_report.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
