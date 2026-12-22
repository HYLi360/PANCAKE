#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
ROOT="$(git rev-parse --show-toplevel 2>/dev/null || pwd)"
PY="$ROOT/.venv/bin/python"
CACHE="$ROOT/data/_cache/legume_ren2019"

prepare() {
  python3 scripts/download_genomes.py
  python3 scripts/parse_paper_tables.py
  python3 scripts/prepare_panel.py
}

pairs() {
  python3 scripts/run_all_pairs.py --stage blast --threads "${PANCAKE_THREADS:-8}" --workers "${PANCAKE_WORKERS:-3}"
  "$PY" scripts/run_all_pairs.py --stage coll --threads 4 --workers 6
}

multigenome() {
  "$PY" scripts/run_multigenome.py --scale 8 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --filter-spanned-ends --tag multigenome_k8_orthquota
  "$PY" scripts/run_multigenome.py --scale 8 --min-block-density 0.5 --block-filter density --isolate-basal-outgroups --filter-spanned-ends --tag multigenome_k8_density_d0p5
  "$PY" scripts/run_multigenome.py --scale 4 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --filter-spanned-ends --tag multigenome_k4_orthquota
  "$PY" scripts/run_multigenome.py --scale 4 --min-block-density 0.5 --block-filter density --isolate-basal-outgroups --filter-spanned-ends --tag multigenome_k4_density_d0p5
  "$PY" scripts/run_multigenome.py --species Arachis_duranensis Arachis_ipaensis Cajanus_cajan Cicer_arietinum Lotus_japonicus Medicago_truncatula Phaseolus_vulgaris Prunus_persica Vigna_radiata --tree inputs/tree_9g_no_glycine.nwk --ploidy inputs/ploidy_9g_no_glycine.tsv --scale 8 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --filter-spanned-ends --tag multigenome_9g_no_glycine_k8_orthquota
  "$PY" scripts/run_multigenome.py --species Arachis_duranensis Arachis_ipaensis Cajanus_cajan Cicer_arietinum Lotus_japonicus Medicago_truncatula Phaseolus_vulgaris Prunus_persica Vigna_radiata --tree inputs/tree_9g_no_glycine.nwk --ploidy inputs/ploidy_9g_no_glycine.tsv --scale 4 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --filter-spanned-ends --tag multigenome_9g_no_glycine_k4_orthquota
}

evaluate() {
  local run_oq="$CACHE/multigenome_k8_orthquota"
  local run_dn="$CACHE/multigenome_k8_density_d0p5"
  local beds="$CACHE/beds"
  local coll="$CACHE/coll"

  # Primary protocol (k8 orthology_quota) + ablations
  "$PY" scripts/evaluate_structure.py --run-dir "$run_oq" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --no-satellite-interleaving-filter --clsb --spanning --out results/eval_k8_orthquota_contiguous_clsb_span.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_oq" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --no-satellite-interleaving-filter --clsb --spanning --outgroup-recovery --out results/eval_k8_orthquota_contiguous_clsb_span_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_oq" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --no-satellite-interleaving-filter --clsb --no-spanning --out results/eval_k8_orthquota_contiguous_clsb_nospan.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_oq" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --no-satellite-interleaving-filter --no-clsb --no-spanning --out results/eval_k8_orthquota_contiguous_noclsb.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_oq" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --no-satellite-interleaving-filter --clsb --spanning --min-block-columns 200 --out results/eval_k8_orthquota_contiguous_clsb_span_m200.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_oq" --bed-dir "$beds" --coll-dir "$coll" --route legacy_msu --out results/eval_k8_orthquota_legacy_msu.json

  # Density=0.5 control + ablations
  "$PY" scripts/evaluate_structure.py --run-dir "$run_dn" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --no-satellite-interleaving-filter --clsb --spanning --out results/eval_k8_density_contiguous_clsb_span.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_dn" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --no-satellite-interleaving-filter --clsb --spanning --outgroup-recovery --out results/eval_k8_density_contiguous_clsb_span_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_dn" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --no-satellite-interleaving-filter --clsb --no-spanning --out results/eval_k8_density_contiguous_clsb_nospan.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_dn" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --no-satellite-interleaving-filter --no-clsb --no-spanning --out results/eval_k8_density_contiguous_noclsb.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_dn" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --no-satellite-interleaving-filter --clsb --spanning --min-block-columns 200 --out results/eval_k8_density_contiguous_clsb_span_m200.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_dn" --bed-dir "$beds" --coll-dir "$coll" --route legacy_msu --out results/eval_k8_density_legacy_msu.json

  # Scale=4 sensitivity controls
  "$PY" scripts/evaluate_structure.py --run-dir "$CACHE/multigenome_k4_orthquota" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --no-satellite-interleaving-filter --clsb --spanning --outgroup-recovery --out results/eval_k4_orthquota_contiguous_clsb_span_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$CACHE/multigenome_k4_density_d0p5" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --no-satellite-interleaving-filter --clsb --spanning --outgroup-recovery --out results/eval_k4_density_contiguous_clsb_span_rec.json
}

score() {
  "$PY" scripts/score_all.py
}

common() {
  "$PY" scripts/score_common.py
}

external() {
  for p in 10g 9g_no_glycine; do
    "$PY" scripts/run_orthofinder.py --panel "$p" --threads "${PANCAKE_OF_THREADS:-16}" --analysis-threads "${PANCAKE_OF_ANALYSIS_THREADS:-6}"
    "$PY" scripts/prepare_agora_orthofinder.py --panel "$p"
    for wf in plants basic; do
      for rep in 1 2; do
        "$PY" scripts/run_agora.py --workflow "$wf" --panel "$p" --replicate "$rep" --threads "${PANCAKE_THREADS:-8}"
        suffix=""
        if [[ "$rep" -eq 2 ]]; then suffix="_rep2"; fi
        "$PY" scripts/export_agora.py --workflow "$wf" --panel "$p" --replicate "$rep" --out-dir "results/scored/agora_of_${wf}_${p}${suffix}/standard_export"
      done
    done
  done
  common
}

html() {
  "$PY" -m pancake.cli report atlas --run-dir "$CACHE/multigenome_k8_orthquota" --out html/legume_ren2019_orthquota_qc.html
  "$PY" -m pancake.cli report evolution --run-dir "$CACHE/multigenome_k8_orthquota" --tree inputs/tree.nwk --ploidy inputs/ploidy.tsv --skeleton contiguous --no-satellite-interleaving-filter --spanning-coll-dir "$CACHE/coll" --outgroup-recovery --root-node A8 --ancestral-out "$CACHE/ancestral_k8_orthquota" --svg figures/karyotype_tree_k8_orthquota.svg --png figures/karyotype_tree_k8_orthquota.png --out html/legume_ren2019_orthquota_evolution.html
  "$PY" -m pancake.cli report filmstrip --report html/legume_ren2019_orthquota_evolution.html --out html/legume_ren2019_orthquota_filmstrip.html

  "$PY" -m pancake.cli report atlas --run-dir "$CACHE/multigenome_k8_density_d0p5" --out html/legume_ren2019_density_qc.html
  "$PY" -m pancake.cli report evolution --run-dir "$CACHE/multigenome_k8_density_d0p5" --tree inputs/tree.nwk --ploidy inputs/ploidy.tsv --skeleton contiguous --no-satellite-interleaving-filter --spanning-coll-dir "$CACHE/coll" --outgroup-recovery --root-node A8 --ancestral-out "$CACHE/ancestral_k8_density_d0p5" --svg figures/karyotype_tree_k8_density.svg --png figures/karyotype_tree_k8_density.png --out html/legume_ren2019_density_evolution.html
  "$PY" -m pancake.cli report filmstrip --report html/legume_ren2019_density_evolution.html --out html/legume_ren2019_density_filmstrip.html
}

figures() {
  "$PY" scripts/render_summary_figure.py
}

check() {
  "$PY" - <<'PY'
import json
from pathlib import Path

bench = Path.cwd()
cache = bench.parents[2] / "data/_cache/legume_ren2019"
assert len(list((cache / "beds").glob("*.bed"))) == 10
assert len(list((cache / "coll").glob("*.coll"))) == 55

oq = json.loads((bench / "results/eval_k8_orthquota_contiguous_clsb_span_rec.json").read_text())
dn = json.loads((bench / "results/eval_k8_density_contiguous_clsb_span_rec.json").read_text())

assert len(list((bench / "results").glob("eval_*.json"))) == 14
for tag, d, min_recall, min_ari, min_cohesion, min_survival, min_shared in (
    ("k8_orthquota", oq, 0.78, 0.64, 0.94, 0.74, 16),
    ("k8_density", dn, 0.85, 0.70, 0.98, 0.60, 10),
):
    assert d["config"]["satellite_interleaving_filter"] is False, tag
    for nid in ("A8", "A7", "A6", "A5", "A4", "A3", "A2", "A1"):
        assert d["nodes"][nid]["car_edge_mismatch"] == 0, (tag, nid)
    a8 = d["nodes"]["A8"]
    assert a8["purity"]["weighted_block_diploid_chr_purity"] >= 0.96, tag
    assert a8["purity"]["cross_clade_same_car_rate"] >= 0.99, tag
    assert a8["purity"]["certified_segment_ari"] >= min_ari, (tag, a8["purity"]["certified_segment_ari"])
    assert a8["purity"]["certified_segment_cohesion_in_car"] >= min_cohesion, (tag, a8["purity"]["certified_segment_cohesion_in_car"])
    assert a8["adjacency"]["n_signed_shared"] >= min_shared, (tag, a8["adjacency"])
    assert a8["adjacency"]["signed_recall"] >= min_recall, (tag, a8["adjacency"])
    assert d["table_s1_survival"]["a8_placed_rate"] >= min_survival, (tag, d["table_s1_survival"])

for run_tag in (
    "multigenome_k8_orthquota", "multigenome_k8_density_d0p5",
    "multigenome_k4_orthquota", "multigenome_k4_density_d0p5",
):
    manifest = json.loads((cache / run_tag / "run_manifest.json").read_text())
    assert manifest["parameters"]["filter_spanned_ends"] is True, run_tag

for result_path in (bench / "results").glob("eval_*.json"):
    result = json.loads(result_path.read_text())
    if result["config"]["route"] == "contiguous":
        assert result["config"]["satellite_interleaving_filter"] is False, result_path.name

for fname in (
    "html/legume_ren2019_orthquota_qc.html",
    "html/legume_ren2019_orthquota_evolution.html",
    "html/legume_ren2019_orthquota_filmstrip.html",
    "html/legume_ren2019_density_qc.html",
    "html/legume_ren2019_density_evolution.html",
    "html/legume_ren2019_density_filmstrip.html",
    "figures/legume_ren2019_summary.png",
    "figures/karyotype_tree_k8_orthquota.png",
    "figures/karyotype_tree_k8_density.png",
    "inputs/scoring_rubric.json",
    "inputs/tree_9g_no_glycine.nwk",
    "inputs/ploidy_9g_no_glycine.tsv",
    "results/scored/scoreboard.tsv",
    "results/scored/common/scoreboard.tsv",
    "REPORT.md",
    "README.md",
):
    assert (bench / fname).is_file(), fname

for short, eval_data, ancestral_tag in (
    ("orthquota", oq, "ancestral_k8_orthquota"),
    ("density", dn, "ancestral_k8_density_d0p5"),
):
    text = (bench / f"html/legume_ren2019_{short}_evolution.html").read_text()
    marker = "window.KARYO = "
    payload = json.JSONDecoder().raw_decode(text[text.index(marker) + len(marker):])[0]
    reference = json.loads((cache / ancestral_tag / "karyotype_evolution.json").read_text())
    assert payload["run_id"] == reference["run_id"], short
    nodes = payload["nodes"]
    a8_payload = nodes["A8"] if isinstance(nodes, dict) else next(n for n in nodes if n["node_id"] == "A8")
    assert len(a8_payload["chromosomes"]) == eval_data["nodes"]["A8"]["n_car"], short

print(
    "legume_ren2019: OK "
    f"(oq A8: CAR={oq['nodes']['A8']['n_car']} purity={oq['nodes']['A8']['purity']['weighted_block_diploid_chr_purity']:.3f} "
    f"signed_adj={oq['nodes']['A8']['adjacency']['signed_recall']:.3f} surv={oq['table_s1_survival']['a8_placed_rate']:.3f}; "
    f"dn A8: CAR={dn['nodes']['A8']['n_car']} purity={dn['nodes']['A8']['purity']['weighted_block_diploid_chr_purity']:.3f} "
    f"signed_adj={dn['nodes']['A8']['adjacency']['signed_recall']:.3f} surv={dn['table_s1_survival']['a8_placed_rate']:.3f})"
)
PY
}

case "${1:-check}" in
  prepare|pairs|multigenome|evaluate|score|common|external|html|figures|check) "$1" ;;
  full)
    prepare; pairs; multigenome; evaluate; score; html; figures; check ;;
  *)
    echo "usage: $0 [prepare|pairs|multigenome|evaluate|score|common|external|html|figures|check|full]" >&2
    exit 2 ;;
esac
