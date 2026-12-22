#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
ROOT="$(git rev-parse --show-toplevel 2>/dev/null || pwd)"
PY="$ROOT/.venv/bin/python"
CACHE="$ROOT/data/_cache/brassicaceae_jiang2025"
REF="$CACHE/jiang2025_reference"

multigenome() {
  "$PY" scripts/run_multigenome.py \
    --beds-dir "$CACHE/beds_dedup" --coll-dir "$CACHE/coll_dedup" \
    --tree inputs/tree_expanded19.nwk --ploidy inputs/ploidy_expanded19.tsv \
    --tag multigenome_k8_dedup_orthquota_v3
  "$PY" scripts/run_multigenome.py \
    --beds-dir "$CACHE/expanded26/beds_dedup" --coll-dir "$CACHE/expanded26/coll_dedup" \
    --tree inputs/tree_expanded26_nuclear.nwk --ploidy inputs/ploidy_expanded26_nuclear.tsv \
    --tag multigenome_k8_expanded26_orthquota_v3
  "$PY" scripts/run_multigenome.py \
    --beds-dir "$CACHE/expanded29/beds_dedup" --coll-dir "$CACHE/expanded29/coll_dedup" \
    --tree inputs/tree_expanded29_nuclear.nwk --ploidy inputs/ploidy_expanded29_nuclear.tsv \
    --tag multigenome_k8_expanded29_orthquota_v3
  "$PY" scripts/run_multigenome.py \
    --beds-dir "$CACHE/expanded34/beds_dedup" --coll-dir "$CACHE/expanded34/coll_dedup" \
    --tree inputs/tree_expanded34_nuclear.nwk --ploidy inputs/ploidy_expanded34_nuclear.tsv \
    --tag multigenome_k8_expanded34_orthquota_v3
}

evaluate() {
  "$PY" scripts/evaluate_structure.py \
    --run-dir "$CACHE/multigenome_k8_dedup_orthquota_v3" \
    --coll-dir "$CACHE/coll_dedup" \
    --bed-dir "$CACHE/beds_dedup" --source-bed-dir "$CACHE/beds" \
    --reference-dir "$REF" \
    --tree inputs/tree_expanded19.nwk --ploidy inputs/ploidy_expanded19.tsv \
    --out results/structure_evaluation_dedup_orthquota_v3.json

  "$PY" scripts/evaluate_structure.py \
    --run-dir "$CACHE/multigenome_k8_expanded26_orthquota_v3" \
    --coll-dir "$CACHE/expanded26/coll_dedup" \
    --bed-dir "$CACHE/expanded26/beds_dedup" --source-bed-dir "$CACHE/expanded26/beds_raw" \
    --reference-dir "$REF" \
    --tree inputs/tree_expanded26_nuclear.nwk --ploidy inputs/ploidy_expanded26_nuclear.tsv \
    --out results/structure_evaluation_expanded26_nuclear_v3.json \
    --compare-to results/structure_evaluation_expanded26_nuclear_v2.json

  "$PY" scripts/evaluate_structure.py \
    --run-dir "$CACHE/multigenome_k8_expanded29_orthquota_v3" \
    --coll-dir "$CACHE/expanded29/coll_dedup" \
    --bed-dir "$CACHE/expanded29/beds_dedup" --source-bed-dir "$CACHE/expanded29/beds_raw" \
    --reference-dir "$REF" \
    --tree inputs/tree_expanded29_nuclear.nwk --ploidy inputs/ploidy_expanded29_nuclear.tsv \
    --out results/structure_evaluation_expanded29_nuclear_v3.json \
    --compare-to results/structure_evaluation_expanded29_nuclear.json

  "$PY" scripts/evaluate_structure.py \
    --run-dir "$CACHE/multigenome_k8_expanded34_orthquota_v3" \
    --coll-dir "$CACHE/expanded34/coll_dedup" \
    --bed-dir "$CACHE/expanded34/beds_dedup" --source-bed-dir "$CACHE/expanded34/beds_raw" \
    --reference-dir "$REF" \
    --tree inputs/tree_expanded34_nuclear.nwk --ploidy inputs/ploidy_expanded34_nuclear.tsv \
    --out results/structure_evaluation_expanded34_nuclear_v3.json \
    --compare-to results/structure_evaluation_expanded34_nuclear.json
}

html() {
  local ev_args=()
  if [[ -d "$CACHE/evidence" ]]; then
    ev_args=(--evidence-dir "$CACHE/evidence")
  fi
  "$PY" -m pancake.cli report atlas \
    --run-dir "$CACHE/multigenome_k8_dedup_orthquota_v3" \
    --out html/brassicaceae_jiang2025_qc.html
  "$PY" -m pancake.cli report evolution \
    --run-dir "$CACHE/multigenome_k8_dedup_orthquota_v3" \
    --tree inputs/tree_expanded19.nwk --ploidy inputs/ploidy_expanded19.tsv \
    --skeleton contiguous --spanning-coll-dir "$CACHE/coll_dedup" \
    --bed-dir "$CACHE/beds_dedup" "${ev_args[@]}" \
    --root-node ACBK --ancestral-out "$CACHE/ancestral_dedup_orthquota_v3" \
    --out html/brassicaceae_jiang2025_evolution.html
  "$PY" -m pancake.cli report filmstrip \
    --report html/brassicaceae_jiang2025_evolution.html \
    --out html/brassicaceae_jiang2025_filmstrip.html

  "$PY" -m pancake.cli report atlas \
    --run-dir "$CACHE/multigenome_k8_expanded26_orthquota_v3" \
    --out html/brassicaceae_jiang2025_expanded26_qc.html
  "$PY" -m pancake.cli report evolution \
    --run-dir "$CACHE/multigenome_k8_expanded26_orthquota_v3" \
    --tree inputs/tree_expanded26_nuclear.nwk --ploidy inputs/ploidy_expanded26_nuclear.tsv \
    --skeleton contiguous --spanning-coll-dir "$CACHE/expanded26/coll_dedup" \
    --bed-dir "$CACHE/expanded26/beds_dedup" "${ev_args[@]}" \
    --root-node N07 --ancestral-out "$CACHE/ancestral_expanded26_nuclear_v3" \
    --out html/brassicaceae_jiang2025_expanded26_nuclear_evolution.html
  "$PY" -m pancake.cli report filmstrip \
    --report html/brassicaceae_jiang2025_expanded26_nuclear_evolution.html \
    --out html/brassicaceae_jiang2025_expanded26_nuclear_filmstrip.html

  "$PY" -m pancake.cli report atlas \
    --run-dir "$CACHE/multigenome_k8_expanded29_orthquota_v3" \
    --out html/brassicaceae_jiang2025_expanded29_qc.html
  "$PY" -m pancake.cli report evolution \
    --run-dir "$CACHE/multigenome_k8_expanded29_orthquota_v3" \
    --tree inputs/tree_expanded29_nuclear.nwk --ploidy inputs/ploidy_expanded29_nuclear.tsv \
    --skeleton contiguous --spanning-coll-dir "$CACHE/expanded29/coll_dedup" \
    --bed-dir "$CACHE/expanded29/beds_dedup" "${ev_args[@]}" \
    --root-node N07 --ancestral-out "$CACHE/ancestral_expanded29_nuclear_v3" \
    --out html/brassicaceae_jiang2025_expanded29_nuclear_evolution.html
  "$PY" -m pancake.cli report filmstrip \
    --report html/brassicaceae_jiang2025_expanded29_nuclear_evolution.html \
    --out html/brassicaceae_jiang2025_expanded29_nuclear_filmstrip.html

  "$PY" -m pancake.cli report atlas \
    --run-dir "$CACHE/multigenome_k8_expanded34_orthquota_v3" \
    --out html/brassicaceae_jiang2025_expanded34_qc.html
  "$PY" -m pancake.cli report evolution \
    --run-dir "$CACHE/multigenome_k8_expanded34_orthquota_v3" \
    --tree inputs/tree_expanded34_nuclear.nwk --ploidy inputs/ploidy_expanded34_nuclear.tsv \
    --skeleton contiguous --spanning-coll-dir "$CACHE/expanded34/coll_dedup" \
    --bed-dir "$CACHE/expanded34/beds_dedup" "${ev_args[@]}" \
    --root-node N07 --ancestral-out "$CACHE/ancestral_expanded34_nuclear_v3" \
    --out html/brassicaceae_jiang2025_expanded34_nuclear_evolution.html
  "$PY" -m pancake.cli report filmstrip \
    --report html/brassicaceae_jiang2025_expanded34_nuclear_evolution.html \
    --out html/brassicaceae_jiang2025_expanded34_nuclear_filmstrip.html
}

check() {
  "$PY" - <<'PY'
import json
import sys
from pathlib import Path

bench = Path.cwd()
root = bench.parents[2]
cache = root / "data/_cache/brassicaceae_jiang2025"
if str(root) not in sys.path:
    sys.path.insert(0, str(root))

from pancake.ancestral import KaryotypeConfig, reconstruct_contiguous_karyotypes


def _wpur(struct: dict) -> float:
    cars = [c for c in struct["car_purity"] if isinstance(c["n_anchors"], (int, float)) and c["n_anchors"] > 0]
    tot = sum(c["n_anchors"] for c in cars)
    return sum(c["purity"] * c["n_anchors"] for c in cars) / tot if tot else 0.0


def _cov(struct: dict) -> float:
    rc = struct["reference_chromosomes"]
    mappable = sum(r["n_mappable"] for r in rc)
    return sum(r["n_covered"] for r in rc) / mappable if mappable else 0.0


panels = [
    (
        "19-sp",
        "results/structure_evaluation_dedup_orthquota_v3.json",
        "multigenome_k8_dedup_orthquota_v3",
        "ancestral_dedup_orthquota_v3",
        "html/brassicaceae_jiang2025_evolution.html",
        "ACBK",
        {"ACBK": (11, 0.99, 0.62), "tAKI": (9, 0.85, 0.70), "AKII": (11, 0.95, 0.62), "preAKII": (13, 0.99, 0.62)},
    ),
    (
        "26-sp",
        "results/structure_evaluation_expanded26_nuclear_v3.json",
        "multigenome_k8_expanded26_orthquota_v3",
        "ancestral_expanded26_nuclear_v3",
        "html/brassicaceae_jiang2025_expanded26_nuclear_evolution.html",
        "N07",
        {"ACBK": (9, 0.995, 0.62), "AKI": (8, 0.985, 0.70), "tAKI": (8, 0.87, 0.65), "AKII": (8, 0.995, 0.60), "preAKII": (9, 0.995, 0.62)},
    ),
    (
        "29-sp",
        "results/structure_evaluation_expanded29_nuclear_v3.json",
        "multigenome_k8_expanded29_orthquota_v3",
        "ancestral_expanded29_nuclear_v3",
        "html/brassicaceae_jiang2025_expanded29_nuclear_evolution.html",
        "N07",
        {"ACBK": (9, 0.995, 0.59), "AKI": (9, 0.985, 0.66), "tAKI": (10, 0.88, 0.68), "AKII": (7, 0.995, 0.58), "preAKII": (10, 0.995, 0.58)},
    ),
    (
        "34-sp",
        "results/structure_evaluation_expanded34_nuclear_v3.json",
        "multigenome_k8_expanded34_orthquota_v3",
        "ancestral_expanded34_nuclear_v3",
        "html/brassicaceae_jiang2025_expanded34_nuclear_evolution.html",
        "N07",
        {"ACBK": (9, 0.99, 0.50), "AKI": (8, 0.985, 0.58), "tAKI": (8, 0.88, 0.62), "AKII": (9, 0.95, 0.50), "preAKII": (9, 0.995, 0.52)},
    ),
]

summary_parts = []
for label, eval_rel, run_tag, anc_tag, evo_html, root_nid, bounds in panels:
    manifest = json.loads((cache / run_tag / "run_manifest.json").read_text())
    assert manifest["parameters"]["isolated_outgroups"] == ["Gynandropsis_gynandra"], (label, manifest["parameters"])
    assert (cache / run_tag / "adjacency_plain").is_dir(), label

    data = json.loads((bench / eval_rel).read_text())
    assert data["graph_invariants"]["status"] == "ok", (label, data["graph_invariants"])
    by_ref = {s["reference"]: s for s in data["structures"]}
    for ref_name, (max_car, min_wpur, min_cov) in bounds.items():
        s = by_ref[ref_name]
        wpur = _wpur(s)
        cov = _cov(s)
        assert s["n_car"] <= max_car, (label, ref_name, s["n_car"], max_car)
        assert wpur >= min_wpur, (label, ref_name, wpur, min_wpur)
        assert cov >= min_cov, (label, ref_name, cov, min_cov)

    text = (bench / evo_html).read_text()
    marker = "window.KARYO = "
    payload = json.JSONDecoder().raw_decode(text[text.index(marker) + len(marker):])[0]
    ref_evo = json.loads((cache / anc_tag / "karyotype_evolution.json").read_text())
    assert payload["run_id"] == ref_evo["run_id"], label
    nodes = payload["nodes"]
    root_payload = nodes[root_nid] if isinstance(nodes, dict) else next(n for n in nodes if n["node_id"] == root_nid)
    assert len(root_payload["chromosomes"]) == by_ref["ACBK"]["n_car"], (label, len(root_payload["chromosomes"]), by_ref["ACBK"]["n_car"])

    summary_parts.append(
        f"{label}: ACBK={by_ref['ACBK']['n_car']}({_wpur(by_ref['ACBK']):.3f}) "
        f"AKI={by_ref['AKI']['n_car']} AKII={by_ref['AKII']['n_car']}"
    )

for fname in (
    "html/brassicaceae_jiang2025_qc.html",
    "html/brassicaceae_jiang2025_evolution.html",
    "html/brassicaceae_jiang2025_filmstrip.html",
    "html/brassicaceae_jiang2025_expanded26_qc.html",
    "html/brassicaceae_jiang2025_expanded26_nuclear_evolution.html",
    "html/brassicaceae_jiang2025_expanded26_nuclear_filmstrip.html",
    "html/brassicaceae_jiang2025_expanded29_qc.html",
    "html/brassicaceae_jiang2025_expanded29_nuclear_evolution.html",
    "html/brassicaceae_jiang2025_expanded29_nuclear_filmstrip.html",
    "html/brassicaceae_jiang2025_expanded34_qc.html",
    "html/brassicaceae_jiang2025_expanded34_nuclear_evolution.html",
    "html/brassicaceae_jiang2025_expanded34_nuclear_filmstrip.html",
    "REPORT.md",
    "README.md",
    "inputs/scoring_rubric.json",
    "results/scored/scoreboard.tsv",
    "results/scored/scoreboard.json",
    "results/scored/common/scoreboard.tsv",
    "results/scored/common/scoreboard.json",
):
    assert (bench / fname).is_file(), fname

# 100% blind scaffold + polyploid isolation check on 34-sp v3 (no ploidy TSV)
tree34 = (bench / "inputs/tree_expanded34_nuclear.nwk").read_text().strip()
blind34 = reconstruct_contiguous_karyotypes(
    cache / "multigenome_k8_expanded34_orthquota_v3",
    tree_newick=tree34,
    ploidy_path=None,
    config=KaryotypeConfig(),
    spanning_coll_dir=cache / "expanded34/coll_dedup",
)
scaf34 = blind34.meta.get("ref_genome_selection", {}).get("empirical_scaffold_genomes", [])
assert scaf34 == ["Conringia_planisiliqua", "Myagrum_perfoliatum"], scaf34
assert len(blind34.meta.get("ref_genomes", [])) == 24, len(blind34.meta.get("ref_genomes", []))
assert len(blind34.nodes["N07"].chromosomes) <= 9, len(blind34.nodes["N07"].chromosomes)

print("brassicaceae_jiang2025: OK (" + " | ".join(summary_parts) + " | blind34: 2/2 scaf, 24 diploid refs)")
PY
}

score() {
  "$PY" scripts/score_all.py
}

external() {
  "$PY" scripts/run_orthofinder.py --panel expanded34 --threads "${PANCAKE_THREADS:-16}" --analysis-threads "${ORTHOFINDER_ANALYSIS_THREADS:-6}"
  "$PY" scripts/prepare_agora_orthofinder.py --panel expanded34
  "$PY" scripts/run_orthofinder.py --panel expanded26 --threads "${PANCAKE_THREADS:-12}" --analysis-threads "${ORTHOFINDER_ANALYSIS_THREADS:-3}"
  "$PY" scripts/prepare_agora_orthofinder.py --panel expanded26
  for panel in expanded34 expanded26; do
    for wf in plants basic; do
      local extra=()
      if [[ "$wf" == "plants" ]]; then
        extra=(--min-size 0.7 --max-size 1.8)
      fi
      for rep in 1 2; do
        "$PY" scripts/run_agora.py --workflow "$wf" --panel "$panel" --replicate "$rep" --threads "${AGORA_THREADS:-4}" "${extra[@]}"
      done
      "$PY" scripts/export_agora.py --workflow "$wf" --panel "$panel" --replicate 1 \
        --out-dir "$CACHE/agora/exports/of_${wf}_${panel}_rep1"
    done
  done
}

common() {
  "$PY" scripts/score_common.py
}

case "${1:-check}" in
  multigenome|evaluate|html|score|external|common|check) "$1" ;;
  full)
    multigenome; evaluate; html; score; external; common; check ;;
  *)
    echo "usage: $0 [multigenome|evaluate|html|score|external|common|check|full]" >&2
    exit 2 ;;
esac
