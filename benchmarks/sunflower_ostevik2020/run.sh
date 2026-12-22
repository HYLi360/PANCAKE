#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
ROOT="$(git rev-parse --show-toplevel 2>/dev/null || pwd)"
PY="python3"
export PYTHONPATH="$ROOT/.venv/lib/python3.14/site-packages:$ROOT${PYTHONPATH:+:$PYTHONPATH}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/mpl_pancake}"
DATA_ROOT="${PANCAKE_DATA_ROOT:-${PANCAKE_EXTERNAL_ROOT:-${PANCAKE_BENCH_DATA:-${PANCAKE_BENCH_STORAGE:-$ROOT/data/_cache/pancake_benchmarks}}}}"
export PANCAKE_DATA_ROOT="$DATA_ROOT"
CACHE="${SUNFLOWER_CACHE:-$DATA_ROOT/sunflower_ostevik2020}"

prepare() {
  "$PY" scripts/parse_ostevik_data.py
  "$PY" scripts/prepare_ostevik5_panel.py
  "$PY" scripts/prepare_assembly_panel.py --stage ncbi
}

splice_harg() {
  "$PY" scripts/run_all_pairs.py --stage splice_harg --threads "${PANCAKE_THREADS:-12}"
}

pairs() {
  "$PY" scripts/run_all_pairs.py --track ostevik5 --threads 2 --workers 6
  "$PY" scripts/run_all_pairs.py --track assemblies --stage blast --threads 4 --workers 3
  "$PY" scripts/run_all_pairs.py --track assemblies --stage coll --threads 2 --workers 6
}

multigenome() {
  # Track 2: Exact 5-taxon Ostevik 2020 raw-marker panel (scale sweep k=2,3,4,6,8 x orthology_quota/density)
  for k in 2 3 4 6 8; do
    "$PY" scripts/run_multigenome.py --track ostevik5 --scale "$k" --min-block-density 0.15 --block-filter orthology_quota --tag "multigenome_ostevik5_k${k}_orthquota"
  done
  "$PY" scripts/run_multigenome.py --track ostevik5 --scale 3 --min-block-density 0.15 --block-filter density --tag "multigenome_ostevik5_k3_density"
  "$PY" scripts/run_multigenome.py --track ostevik5 --scale 6 --min-block-density 0.15 --block-filter density --tag "multigenome_ostevik5_k6_density"

  # Track 1: 6-genome real-assembly panel (scale sweep k=4,6,8,12,16 x orthology_quota/density) + 5g no-Lactuca ablation
  for k in 4 6 8 12 16; do
    "$PY" scripts/run_multigenome.py --track assemblies --scale "$k" --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --tag "multigenome_k${k}_orthquota"
    "$PY" scripts/run_multigenome.py --track assemblies --scale "$k" --min-block-density 0.5 --block-filter density --isolate-basal-outgroups --tag "multigenome_k${k}_density"
  done
  "$PY" scripts/run_multigenome.py --track assemblies --scale 8 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --tree inputs/tree_5g_no_lactuca.nwk --ploidy inputs/ploidy_5g_no_lactuca.tsv --species H_annuus H_argophyllus H_anomalus H_debilis Mikania_micrantha --tag multigenome_5g_no_lactuca_k8_orthquota
}

evaluate() {
  local beds_asm="$CACHE/beds"
  local coll_asm="$CACHE/coll"
  local beds_o5="$CACHE/marker_track/beds"
  local coll_o5="$CACHE/marker_track/coll"

  # --- Track 1: Real 6-genome assemblies ---
  # Scale-k sweep (orthology_quota & density, full protocol CLSB + spanning + outgroup_recovery)
  for k in 4 6 8 12 16; do
    "$PY" scripts/evaluate_structure.py --track assemblies --run-dir "$CACHE/multigenome_k${k}_orthquota" --bed-dir "$beds_asm" --coll-dir "$coll_asm" --tree inputs/tree_assemblies.nwk --ploidy inputs/ploidy_assemblies.tsv --route contiguous --clsb --spanning --outgroup-recovery --out "results/eval_asm_k${k}_orthquota_clsb_span_rec.json"
    "$PY" scripts/evaluate_structure.py --track assemblies --run-dir "$CACHE/multigenome_k${k}_density" --bed-dir "$beds_asm" --coll-dir "$coll_asm" --tree inputs/tree_assemblies.nwk --ploidy inputs/ploidy_assemblies.tsv --route contiguous --clsb --spanning --outgroup-recovery --out "results/eval_asm_k${k}_density_clsb_span_rec.json"
  done

  # min_block_columns threshold sweep at k=8 (m=50, 100, 200, 400; m=120 is default above)
  for m in 50 100 200 400; do
    "$PY" scripts/evaluate_structure.py --track assemblies --run-dir "$CACHE/multigenome_k8_orthquota" --bed-dir "$beds_asm" --coll-dir "$coll_asm" --tree inputs/tree_assemblies.nwk --ploidy inputs/ploidy_assemblies.tsv --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns "$m" --out "results/eval_asm_k8_orthquota_m${m}.json"
    "$PY" scripts/evaluate_structure.py --track assemblies --run-dir "$CACHE/multigenome_k8_density" --bed-dir "$beds_asm" --coll-dir "$coll_asm" --tree inputs/tree_assemblies.nwk --ploidy inputs/ploidy_assemblies.tsv --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns "$m" --out "results/eval_asm_k8_density_m${m}.json"
  done

  # Mechanistic ablations at k=8 (orthology_quota & density): CLSB+span (no-rec), no-span, no-CLSB, scaffold_genomes, legacy_msu
  "$PY" scripts/evaluate_structure.py --track assemblies --run-dir "$CACHE/multigenome_k8_orthquota" --bed-dir "$beds_asm" --coll-dir "$coll_asm" --tree inputs/tree_assemblies.nwk --ploidy inputs/ploidy_assemblies.tsv --route contiguous --clsb --spanning --out results/eval_asm_k8_orthquota_clsb_span.json
  "$PY" scripts/evaluate_structure.py --track assemblies --run-dir "$CACHE/multigenome_k8_orthquota" --bed-dir "$beds_asm" --coll-dir "$coll_asm" --tree inputs/tree_assemblies.nwk --ploidy inputs/ploidy_assemblies.tsv --route contiguous --clsb --no-spanning --out results/eval_asm_k8_orthquota_clsb_nospan.json
  "$PY" scripts/evaluate_structure.py --track assemblies --run-dir "$CACHE/multigenome_k8_orthquota" --bed-dir "$beds_asm" --coll-dir "$coll_asm" --tree inputs/tree_assemblies.nwk --ploidy inputs/ploidy_assemblies.tsv --route contiguous --no-clsb --no-spanning --out results/eval_asm_k8_orthquota_noclsb.json
  "$PY" scripts/evaluate_structure.py --track assemblies --run-dir "$CACHE/multigenome_k8_orthquota" --bed-dir "$beds_asm" --coll-dir "$coll_asm" --tree inputs/tree_assemblies.nwk --ploidy inputs/ploidy_assemblies.tsv --route contiguous --clsb --spanning --outgroup-recovery --scaffold-genomes H_debilis --out results/eval_asm_k8_orthquota_scaff_hdeb.json
  "$PY" scripts/evaluate_structure.py --track assemblies --run-dir "$CACHE/multigenome_k8_orthquota" --bed-dir "$beds_asm" --coll-dir "$coll_asm" --tree inputs/tree_assemblies.nwk --ploidy inputs/ploidy_assemblies.tsv --route legacy_msu --out results/eval_asm_k8_orthquota_legacy_msu.json
  "$PY" scripts/evaluate_structure.py --track assemblies --run-dir "$CACHE/multigenome_k8_density" --bed-dir "$beds_asm" --coll-dir "$coll_asm" --tree inputs/tree_assemblies.nwk --ploidy inputs/ploidy_assemblies.tsv --route contiguous --clsb --no-spanning --out results/eval_asm_k8_density_clsb_nospan.json
  "$PY" scripts/evaluate_structure.py --track assemblies --run-dir "$CACHE/multigenome_k8_density" --bed-dir "$beds_asm" --coll-dir "$coll_asm" --tree inputs/tree_assemblies.nwk --ploidy inputs/ploidy_assemblies.tsv --route contiguous --clsb --spanning --outgroup-recovery --scaffold-genomes H_debilis --out results/eval_asm_k8_density_scaff_hdeb.json
  "$PY" scripts/evaluate_structure.py --track assemblies --run-dir "$CACHE/multigenome_k8_density" --bed-dir "$beds_asm" --coll-dir "$coll_asm" --tree inputs/tree_assemblies.nwk --ploidy inputs/ploidy_assemblies.tsv --route legacy_msu --out results/eval_asm_k8_density_legacy_msu.json

  # --- Track 2: Exact 5-taxon Ostevik 2020 raw-marker panel ---
  for k in 2 3 4 6 8; do
    "$PY" scripts/evaluate_structure.py --track ostevik5 --run-dir "$CACHE/marker_track/multigenome_ostevik5_k${k}_orthquota" --bed-dir "$beds_o5" --coll-dir "$coll_o5" --tree inputs/tree_ostevik5.nwk --ploidy inputs/ploidy_ostevik5.tsv --route contiguous --clsb --spanning --min-block-columns 10 --out "results/eval_ost5_k${k}_orthquota_clsb_span.json"
  done
  for m in 5 10 20 40; do
    "$PY" scripts/evaluate_structure.py --track ostevik5 --run-dir "$CACHE/marker_track/multigenome_ostevik5_k3_orthquota" --bed-dir "$beds_o5" --coll-dir "$coll_o5" --tree inputs/tree_ostevik5.nwk --ploidy inputs/ploidy_ostevik5.tsv --route contiguous --clsb --spanning --min-block-columns "$m" --out "results/eval_ost5_k3_orthquota_m${m}.json"
  done
  "$PY" scripts/evaluate_structure.py --track ostevik5 --run-dir "$CACHE/marker_track/multigenome_ostevik5_k3_orthquota" --bed-dir "$beds_o5" --coll-dir "$coll_o5" --tree inputs/tree_ostevik5.nwk --ploidy inputs/ploidy_ostevik5.tsv --route contiguous --clsb --no-spanning --min-block-columns 10 --out results/eval_ost5_k3_orthquota_nospan.json
  "$PY" scripts/evaluate_structure.py --track ostevik5 --run-dir "$CACHE/marker_track/multigenome_ostevik5_k3_orthquota" --bed-dir "$beds_o5" --coll-dir "$coll_o5" --tree inputs/tree_ostevik5.nwk --ploidy inputs/ploidy_ostevik5.tsv --route contiguous --no-clsb --no-spanning --min-block-columns 10 --out results/eval_ost5_k3_orthquota_noclsb.json
  "$PY" scripts/evaluate_structure.py --track ostevik5 --run-dir "$CACHE/marker_track/multigenome_ostevik5_k3_orthquota" --bed-dir "$beds_o5" --coll-dir "$coll_o5" --tree inputs/tree_ostevik5.nwk --ploidy inputs/ploidy_ostevik5.tsv --route legacy_msu --min-block-columns 10 --out results/eval_ost5_k3_orthquota_legacy_msu.json
  "$PY" scripts/evaluate_structure.py --track ostevik5 --run-dir "$CACHE/marker_track/multigenome_ostevik5_k3_density" --bed-dir "$beds_o5" --coll-dir "$coll_o5" --tree inputs/tree_ostevik5.nwk --ploidy inputs/ploidy_ostevik5.tsv --route contiguous --clsb --spanning --min-block-columns 10 --out results/eval_ost5_k3_density_clsb_span.json
  "$PY" scripts/evaluate_structure.py --track ostevik5 --run-dir "$CACHE/marker_track/multigenome_ostevik5_k6_density" --bed-dir "$beds_o5" --coll-dir "$coll_o5" --tree inputs/tree_ostevik5.nwk --ploidy inputs/ploidy_ostevik5.tsv --route contiguous --clsb --spanning --min-block-columns 10 --out results/eval_ost5_k6_density_clsb_span.json

  "$PY" scripts/analyze_stability.py
}

score() {
  "$PY" scripts/score_all.py
}

common() {
  "$PY" scripts/score_common.py
}

external() {
  for p in 6g 5g_no_lactuca; do
    "$PY" scripts/run_orthofinder.py --panel "$p" --threads "${PANCAKE_OF_THREADS:-16}" --analysis-threads "${PANCAKE_OF_ANALYSIS_THREADS:-4}"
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
  # Native HTML triplet x2 for real-assembly panel (orthquota + density)
  "$PY" -m pancake.cli report atlas --run-dir "$CACHE/multigenome_k8_orthquota" --out html/sunflower_ostevik2020_orthquota_qc.html
  "$PY" -m pancake.cli report evolution --run-dir "$CACHE/multigenome_k8_orthquota" --tree inputs/tree_assemblies.nwk --ploidy inputs/ploidy_assemblies.tsv --skeleton contiguous --spanning-coll-dir "$CACHE/coll" --outgroup-recovery --root-node A_Hel --ancestral-out "$CACHE/ancestral_k8_orthquota" --svg figures/karyotype_tree_k8_orthquota.svg --png figures/karyotype_tree_k8_orthquota.png --out html/sunflower_ostevik2020_orthquota_evolution.html
  "$PY" -m pancake.cli report filmstrip --report html/sunflower_ostevik2020_orthquota_evolution.html --out html/sunflower_ostevik2020_orthquota_filmstrip.html

  "$PY" -m pancake.cli report atlas --run-dir "$CACHE/multigenome_k8_density" --out html/sunflower_ostevik2020_density_qc.html
  "$PY" -m pancake.cli report evolution --run-dir "$CACHE/multigenome_k8_density" --tree inputs/tree_assemblies.nwk --ploidy inputs/ploidy_assemblies.tsv --skeleton contiguous --spanning-coll-dir "$CACHE/coll" --outgroup-recovery --root-node A_Hel --ancestral-out "$CACHE/ancestral_k8_density" --svg figures/karyotype_tree_k8_density.svg --png figures/karyotype_tree_k8_density.png --out html/sunflower_ostevik2020_density_evolution.html
  "$PY" -m pancake.cli report filmstrip --report html/sunflower_ostevik2020_density_evolution.html --out html/sunflower_ostevik2020_density_filmstrip.html

  # Native HTML triplet for Track 2 (exact 5 Ostevik taxa)
  "$PY" -m pancake.cli report atlas --run-dir "$CACHE/marker_track/multigenome_ostevik5_k3_orthquota" --out html/sunflower_ostevik5_qc.html
  "$PY" scripts/render_ostevik5_html.py
  "$PY" -m pancake.cli report filmstrip --report html/sunflower_ostevik5_evolution.html --out html/sunflower_ostevik5_filmstrip.html
}

figures() {
  "$PY" scripts/render_summary_figure.py
}

check() {
  "$PY" - <<'PY'
import json
import os
from pathlib import Path

bench = Path.cwd()
data_root = Path(os.environ["PANCAKE_DATA_ROOT"])
cache = Path(os.environ.get("SUNFLOWER_CACHE", str(data_root / "sunflower_ostevik2020")))
if not (cache / "beds").is_dir():
    raise SystemExit(
        f"Missing external benchmark cache: {cache / 'beds'}. "
        "Set PANCAKE_DATA_ROOT (or PANCAKE_EXTERNAL_ROOT / SUNFLOWER_CACHE) to your local pancake_benchmarks directory."
    )

assert len(list((cache / "beds").glob("*.bed"))) == 6, "Expected 6 assembly BEDs"
assert len(list((cache / "coll").glob("*.coll"))) == 21, "Expected 21 assembly coll files"
assert len(list((cache / "marker_track/beds").glob("*.bed"))) == 5, "Expected 5 ostevik5 BEDs"
assert len(list((cache / "marker_track/coll").glob("*.coll"))) == 15, "Expected 15 ostevik5 coll files"

oq = json.loads((bench / "results/eval_asm_k8_orthquota_clsb_span_rec.json").read_text())
dn = json.loads((bench / "results/eval_asm_k8_density_clsb_span_rec.json").read_text())
o5 = json.loads((bench / "results/eval_ost5_k3_orthquota_clsb_span.json").read_text())

for tag, d in (("asm_k8_orthquota", oq), ("asm_k8_density", dn)):
    for nid in ("A_Heliantheae", "A_Hel", "A_ann_arg", "A_pet_clade"):
        if nid in d["nodes"]:
            assert d["nodes"][nid]["car_edge_mismatch"] == 0, (tag, nid)
    assert d["nodes"]["A_Hel"]["purity"]["weighted_block_helianthus_chr_purity"] >= 0.90, tag

for nid in ("A_hel", "A_ann_arg", "A_pet_niv", "A_pet"):
    if nid in o5["nodes"]:
        assert o5["nodes"][nid]["car_edge_mismatch"] == 0, ("ostevik5", nid)

for fname in (
    "html/sunflower_ostevik2020_orthquota_qc.html",
    "html/sunflower_ostevik2020_orthquota_evolution.html",
    "html/sunflower_ostevik2020_orthquota_filmstrip.html",
    "html/sunflower_ostevik2020_density_qc.html",
    "html/sunflower_ostevik2020_density_evolution.html",
    "html/sunflower_ostevik2020_density_filmstrip.html",
    "html/sunflower_ostevik5_qc.html",
    "html/sunflower_ostevik5_evolution.html",
    "html/sunflower_ostevik5_filmstrip.html",
    "figures/sunflower_ostevik2020_summary.png",
    "figures/sunflower_ostevik5_stability.png",
    "figures/karyotype_tree_k8_orthquota.png",
    "figures/karyotype_tree_k8_density.png",
    "figures/karyotype_tree_ostevik5.png",
    "inputs/scoring_rubric.json",
    "inputs/independent_rbh_markers.tsv",
    "results/scored/scoreboard.tsv",
    "results/scored/common/scoreboard.tsv",
    "results/stability_analysis.json",
    "REPORT.md",
    "README.md",
):
    assert (bench / fname).is_file(), f"Missing deliverable: {fname}"

print(
    "sunflower_ostevik2020: OK "
    f"(asm oq A_Hel: CAR={oq['nodes']['A_Hel']['n_car']} purity={oq['nodes']['A_Hel']['purity']['weighted_block_helianthus_chr_purity']:.3f} "
    f"signed_adj={oq['nodes']['A_Hel']['adjacency']['signed_recall']}; "
    f"asm dn A_Hel: CAR={dn['nodes']['A_Hel']['n_car']} purity={dn['nodes']['A_Hel']['purity']['weighted_block_helianthus_chr_purity']:.3f}; "
    f"ost5 k3 A_hel: CAR={o5['nodes']['A_hel']['n_car']} purity={o5['nodes']['A_hel']['purity']['weighted_block_helianthus_chr_purity']:.3f} "
    f"hot8={o5['translocation_hotspots']['hotspot8_hit_count']}/8)"
)
PY
}

case "${1:-check}" in
  prepare|splice_harg|pairs|multigenome|evaluate|score|common|external|html|figures|check) "$1" ;;
  full)
    prepare; splice_harg; pairs; multigenome; evaluate; score; html; figures; check ;;
  *)
    echo "usage: $0 [prepare|splice_harg|pairs|multigenome|evaluate|score|common|external|html|figures|check|full]" >&2
    exit 2 ;;
esac
