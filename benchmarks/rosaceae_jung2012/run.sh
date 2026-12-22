#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
ROOT="$(git rev-parse --show-toplevel 2>/dev/null || pwd)"
PY="$ROOT/.venv/bin/python"
CACHE="$ROOT/data/_cache/rosaceae_jung2012"
PROTOCOL_TAG="k8_d0_m120"
PROTOCOL_RUN="$CACHE/multigenome_k8_d0"
N9_TAG="k4_d0_m210"
N9_RUN="$CACHE/multigenome_k4_d0"

prepare() {
  "$PY" scripts/download.py
  "$PY" scripts/prepare_beds.py
}

reference() {
  "$PY" scripts/build_independent_reference.py
}

score() {
  "$PY" scripts/score_all.py
}

pairs() {
  "$PY" scripts/run_all_pairs.py
}

multigenome() {
  "$PY" scripts/run_multigenome.py --scale 4 --min-block-density 0.0 --tag k4_d0
  "$PY" scripts/run_multigenome.py --scale 8 --min-block-density 0.0 --tag k8_d0
  "$PY" scripts/run_multigenome.py --scale 120 --min-block-density 0.5 --tag k120
}

reconstruct() {
  "$PY" scripts/reconstruct.py \
    --run-dir "$PROTOCOL_RUN" --tag "$PROTOCOL_TAG" --min-msu-columns 120
  "$PY" scripts/reconstruct.py \
    --run-dir "$N9_RUN" --tag "$N9_TAG" --min-msu-columns 210
  "$PY" scripts/reconstruct.py \
    --run-dir "$CACHE/multigenome_k120" --tag k120_d05_m120 --min-msu-columns 120
  # CAR-count diagnostics: catalog 49 and visible 49.
  "$PY" scripts/reconstruct.py \
    --run-dir "$N9_RUN" --tag k4_d0_m70 --min-msu-columns 70
  "$PY" scripts/reconstruct.py \
    --run-dir "$N9_RUN" --tag k4_d0_m70_l20 --min-msu-columns 70 \
    --min-locus-msu-columns 20 --min-locus-msu-fraction 0.10
  evaluate_baseline "$PROTOCOL_TAG" "$N9_TAG" k4_d0_m70 k4_d0_m70_l20
}

evaluate_baseline() {
  local tag
  for tag in "$@"; do
    "$PY" scripts/evaluate_baseline.py --tag "$tag"
  done
}

sweep() {
  "$PY" scripts/run_multigenome.py --scale 2 --min-block-density 0.0 --tag k2_d0
  "$PY" scripts/run_multigenome.py --scale 3 --min-block-density 0.0 --tag k3_d0
  "$PY" scripts/reconstruct.py \
    --run-dir "$CACHE/multigenome_k2_d0" --tag k2_d0_m30 --min-msu-columns 30
  "$PY" scripts/reconstruct.py \
    --run-dir "$CACHE/multigenome_k2_d0" --tag k2_d0_m120 --min-msu-columns 120
  "$PY" scripts/reconstruct.py \
    --run-dir "$CACHE/multigenome_k3_d0" --tag k3_d0_m30 --min-msu-columns 30
  "$PY" scripts/reconstruct.py \
    --run-dir "$CACHE/multigenome_k3_d0" --tag k3_d0_m120 --min-msu-columns 120
  "$PY" scripts/reconstruct.py \
    --run-dir "$N9_RUN" --tag k4_d0_m30 --min-msu-columns 30
  "$PY" scripts/reconstruct.py \
    --run-dir "$N9_RUN" --tag k4_d0_m120 --min-msu-columns 120
  "$PY" scripts/reconstruct.py \
    --run-dir "$PROTOCOL_RUN" --tag k8_d0_m180 --min-msu-columns 180
  "$PY" scripts/collect_sweep.py
  evaluate_baseline k4_d0_m30 k4_d0_m120 k8_d0_m180
}

sensitivity() {
  "$PY" scripts/run_multigenome.py \
    --scale 4 --min-block-density 0.0 --tag k4_3g_d0 \
    --genomes Fve,Ppe,Vvi \
    --tree inputs/tree_3genome.nwk --ploidy inputs/ploidy_3genome.tsv
  "$PY" scripts/reconstruct.py \
    --run-dir "$CACHE/multigenome_k4_3g_d0" --tag k4_3g_m210 \
    --min-msu-columns 210 \
    --tree inputs/tree_3genome.nwk --ploidy inputs/ploidy_3genome.tsv
}

figures() {
  "$PY" scripts/render_figures.py --tag "$N9_TAG"
  "$PY" scripts/render_figures.py --tag "$PROTOCOL_TAG"
}

html() {
  "$PY" -m pancake.cli report atlas \
    --run-dir "$N9_RUN" --out html/rosaceae_jung2012_qc.html
  "$PY" -m pancake.cli report evolution \
    --run-dir "$N9_RUN" --tree inputs/tree.nwk --ploidy inputs/ploidy.tsv \
    --skeleton msu --min-block-columns 210 --min-locus-columns 45 \
    --root-node Rosaceae --ancestral-out "$CACHE/ancestral_k4_d0_m210_report" \
    --out html/rosaceae_jung2012_evolution.html
  "$PY" -m pancake.cli report filmstrip \
    --report html/rosaceae_jung2012_evolution.html \
    --out html/rosaceae_jung2012_filmstrip.html
}

check() {
  "$PY" - <<'PY'
import json
from pathlib import Path

bench = Path.cwd()
cache = bench.parents[2] / "data/_cache/rosaceae_jung2012"
assert len(list((cache / "beds").glob("*.bed"))) == 4
assert len(list((cache / "coll").glob("*.coll"))) == 10


def load(tag):
    return json.loads((bench / "results" / tag / "summary.json").read_text())


def major_fragments(summary):
    per = summary["root"]["cars_per_chromosome"]
    return sum(1 for value in per if value >= 2), sum(1 for value in per if value == 1)


n9 = load("k4_d0_m210")
protocol = load("k8_d0_m120")
threeg = load("k4_3g_m210")
m70 = load("k4_d0_m70")
m70_l20 = load("k4_d0_m70_l20")

for tag, summary in (("k4_d0_m210", n9), ("k8_d0_m120", protocol)):
    assert {g: v["n_chromosomes"] for g, v in summary["leaves"].items()} == {
        "Fve": 7, "Ppe": 8, "Mdo": 17
    }, tag
    assert summary["s1"]["n_ors"] == 1399, tag
    baseline = json.loads((bench / "results" / tag / "baseline_structure.json").read_text())
    assert baseline["status"] == "evaluated", tag
    assert baseline["n_compared"] >= 800, (tag, baseline["n_compared"])
    clustering = baseline["clustering"]
    assert clustering["ari"] >= 0.90, (tag, clustering["ari"])
    assert clustering["weighted_pred_purity"] >= 0.90, (tag, clustering["weighted_pred_purity"])
    assert clustering["completeness"] >= 0.89, (tag, clustering["completeness"])

assert {g: v["n_chromosomes"] for g, v in threeg["leaves"].items()} == {"Fve": 7, "Ppe": 8}
for summary in (m70, m70_l20):
    assert {g: v["n_chromosomes"] for g, v in summary["leaves"].items()} == {
        "Fve": 7, "Ppe": 8, "Mdo": 17
    }

protocol_major, protocol_frag = major_fragments(protocol)

for tag in ("k4_d0_m210", "k8_d0_m120"):
    for name in ("figure4_analogue.png", "figure5_analogue.png"):
        assert (bench / "figures" / tag / name).is_file(), (tag, name)
for name in (
    "rosaceae_jung2012_qc.html",
    "rosaceae_jung2012_evolution.html",
    "rosaceae_jung2012_filmstrip.html",
):
    assert (bench / "html" / name).is_file(), name
text = (bench / "html/rosaceae_jung2012_evolution.html").read_text()
marker = "window.KARYO = "
payload = json.JSONDecoder().raw_decode(text[text.index(marker) + len(marker):])[0]
reference = json.loads((bench / "results/k4_d0_m210/ancestral/karyotype_evolution.json").read_text())
assert payload["run_id"] == reference["run_id"]
payload_nodes = payload["nodes"]
rosaceae = payload_nodes["Rosaceae"] if isinstance(payload_nodes, dict) else next(node for node in payload_nodes if node["node_id"] == "Rosaceae")
assert len(rosaceae["chromosomes"]) == n9["root_n"]
assert (bench / "REPORT.md").is_file()
assert (bench / "CAR_COUNT_DIAGNOSIS.md").is_file()
assert (bench / "inputs/scoring_rubric.json").is_file()
assert (bench / "inputs/independent_rbh_markers.tsv").is_file()
assert (bench / "inputs/wgd_dcs_pairs_curated.tsv").is_file()
scoreboard_path = bench / "results/scored/scoreboard.json"
assert scoreboard_path.is_file(), "run `bash run.sh score` to build rubric scoreboard"
scoreboard = {row["tag"]: row for row in json.loads(scoreboard_path.read_text())["rows"]}
assert scoreboard["contig_k4_d0_m120"]["status"] == "VALID"
assert scoreboard["contig_k4_d0_m120"]["normalized_100"] >= 80.0
assert scoreboard["contig_k8_d0_m120"]["status"] == "VALID"
assert scoreboard["contig_k8_d0_m120_blind"]["status"] == "VALID"
assert scoreboard["contig_k120_d05_m120"]["status"] == "INVALID"
assert scoreboard["msu_k120_d05_m120"]["status"] == "INVALID"
common_path = bench / "results/scored/common/scoreboard.json"
assert common_path.is_file(), "run `bash run.sh common` to build cross-pipeline scores"
common_rows = {row["tag"]: row for row in json.loads(common_path.read_text())["rows"]}
for tag in (
    "pancake_contig_k4_d0_m120",
    "agora_basic_4g",
    "agora_plants_4g",
    "agora_of_basic_4g",
    "agora_of_plants_4g",
):
    row = common_rows[tag]
    assert row["status"] in {"VALID", "INVALID"}, tag
    assert isinstance(row["RI_100"], (float, int)), tag
for tag in ("agora_basic_4g", "agora_plants_4g"):
    assert common_rows[tag]["input_class"] == "RBH_reference_matched_diagnostic", tag
for tag in ("agora_of_basic_4g", "agora_of_plants_4g"):
    assert common_rows[tag]["input_class"] == "independent_HOG_formal", tag
for prefix in ("pancake_contig_k4_d0_m120", "pancake_contig_k8_d0_m120"):
    medoid = common_rows[prefix]
    reference = common_rows[f"{prefix}_reference"]
    assert medoid["block_atom_order"] == "medoid", prefix
    assert reference["block_atom_order"] == "reference", prefix
    for field in (
        "D1_20", "D2_25", "D4_20", "D5", "root_n_car",
        "three_genus_cov", "ark9_ari", "lmo_ari",
    ):
        assert medoid[field] == reference[field], (prefix, field)
    assert medoid["D3_25"] >= reference["D3_25"], prefix
for tag in ("agora_basic_4g", "agora_plants_4g", "agora_of_basic_4g", "agora_of_plants_4g"):
    bundle = bench / "results/scored" / tag / "standard_export"
    assert (bundle / "atoms.tsv").is_file(), tag
    assert (bundle / "run_manifest.json").is_file(), tag
    payload = json.loads((bundle / "ancestral_karyotype.json").read_text())
    assert payload["coordinate_system"] == "gene_order", tag
    assert payload["gene_order_base"] == 1, tag
n9_ari = json.loads((bench / "results/k4_d0_m210/baseline_structure.json").read_text())["clustering"]["ari"]
protocol_ari = json.loads((bench / "results/k8_d0_m120/baseline_structure.json").read_text())["clustering"]["ari"]
print(
    "rosaceae_jung2012: OK "
    f"(rubric contig_k4_m120={scoreboard['contig_k4_d0_m120']['normalized_100']:.2f}/100 "
    f"contig_k8_m120={scoreboard['contig_k8_d0_m120']['normalized_100']:.2f}/100 "
    f"msu_k4_m210={scoreboard['msu_k4_d0_m210']['normalized_100']:.2f}/100; "
    f"legacy baseline ARI k8={protocol_ari:.4f} k4={n9_ari:.4f})"
)
PY
}

common() {
  "$PY" scripts/score_common.py
}

external() {
  "$PY" scripts/run_orthofinder.py --panel 4
  "$PY" scripts/run_orthofinder.py --panel 3
  "$PY" scripts/prepare_agora_orthofinder.py --panel 4
  "$PY" scripts/prepare_agora_orthofinder.py --panel 3
  local workflow
  for workflow in basic plants; do
    "$PY" scripts/run_agora.py --orthology orthofinder --workflow "$workflow" --panel 4 --replicate 1
    "$PY" scripts/run_agora.py --orthology orthofinder --workflow "$workflow" --panel 3 --replicate 1
    "$PY" scripts/run_agora.py --orthology orthofinder --workflow "$workflow" --panel 4 --replicate 2
    "$PY" scripts/export_agora.py --orthology orthofinder --workflow "$workflow" --panel 4 --replicate 1 \
      --out-dir "results/scored/agora_of_${workflow}_4g/standard_export"
    "$PY" scripts/export_agora.py --orthology orthofinder --workflow "$workflow" --panel 3 --replicate 1 \
      --out-dir "results/scored/agora_of_${workflow}_3g/standard_export"
    "$PY" scripts/export_agora.py --orthology orthofinder --workflow "$workflow" --panel 4 --replicate 2 \
      --out-dir "results/scored/agora_of_${workflow}_4g_rep2/standard_export"
  done
  common
}

external_rbh() {
  "$PY" scripts/prepare_agora.py
  local workflow
  for workflow in basic plants; do
    "$PY" scripts/run_agora.py --workflow "$workflow" --panel 4 --replicate 1
    "$PY" scripts/run_agora.py --workflow "$workflow" --panel 3 --replicate 1
    "$PY" scripts/run_agora.py --workflow "$workflow" --panel 4 --replicate 2
    "$PY" scripts/export_agora.py --workflow "$workflow" --panel 4 --replicate 1 \
      --out-dir "results/scored/agora_${workflow}_4g/standard_export"
    "$PY" scripts/export_agora.py --workflow "$workflow" --panel 3 --replicate 1 \
      --out-dir "results/scored/agora_${workflow}_3g/standard_export"
    "$PY" scripts/export_agora.py --workflow "$workflow" --panel 4 --replicate 2 \
      --out-dir "results/scored/agora_${workflow}_4g_rep2/standard_export"
  done
  common
}

case "${1:-check}" in
  prepare) prepare ;;
  reference) reference ;;
  pairs) pairs ;;
  multigenome) multigenome ;;
  reconstruct) reconstruct ;;
  score) score ;;
  sweep) sweep ;;
  sensitivity) sensitivity ;;
  figures) figures ;;
  html) html ;;
  common|score-common) common ;;
  external) external ;;
  external-rbh) external_rbh ;;
  check) check ;;
  full)
    prepare
    pairs
    reference
    multigenome
    reconstruct
    score
    figures
    sweep
    sensitivity
    html
    check
    ;;
  *)
    echo "usage: $0 [prepare|reference|pairs|multigenome|reconstruct|score|common|external|external-rbh|sweep|sensitivity|figures|html|check|full]" >&2
    exit 2
    ;;
esac
