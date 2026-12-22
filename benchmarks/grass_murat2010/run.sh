#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
ROOT="$(git rev-parse --show-toplevel 2>/dev/null || pwd)"
DATA_ROOT="${PANCAKE_DATA_ROOT:-${PANCAKE_EXTERNAL_ROOT:-${PANCAKE_BENCH_DATA:-${PANCAKE_BENCH_STORAGE:-$ROOT/data/_cache/pancake_benchmarks}}}}"
export PANCAKE_DATA_ROOT="$DATA_ROOT"
export GRASS_CACHE="${GRASS_CACHE:-$DATA_ROOT/grass_murat2010}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/matplotlib_pancake}"
CACHE="$GRASS_CACHE"

# Resolve Python interpreter that can import pancake + compiled Cython extensions
if [[ -x "$ROOT/.venv/bin/python" ]] && "$ROOT/.venv/bin/python" -c "import pancake" >/dev/null 2>&1; then
  PY="$ROOT/.venv/bin/python"
else
  PY="python3"
  SITE_PKGS="$(find "$ROOT/.venv/lib" -maxdepth 2 -name site-packages -type d 2>/dev/null | head -n 1 || true)"
  export PYTHONPATH="$ROOT${SITE_PKGS:+:$SITE_PKGS}${PYTHONPATH:+:$PYTHONPATH}"
fi

prepare() {
  python3 scripts/download_genomes.py
  python3 scripts/prepare_panel.py
}

pairs() {
  "$PY" scripts/run_all_pairs.py --panel 5poales --stage blast --threads "${PANCAKE_THREADS:-6}" --workers "${PANCAKE_WORKERS:-2}"
  "$PY" scripts/run_all_pairs.py --panel 5poales --stage coll --threads "${PANCAKE_COLL_THREADS:-4}" --workers "${PANCAKE_COLL_WORKERS:-3}"
  "$PY" scripts/build_rbh_markers.py
}

ks() {
  "$PY" scripts/run_ks.py --threads "${PANCAKE_THREADS:-8}"
}

multigenome() {
  # Primary 4-grass panel matching Murat et al. (2010) — protocol default d=0.50
  "$PY" scripts/run_multigenome.py --panel 4grass --scale 8 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --tag multigenome_4grass_k8_orthquota
  "$PY" scripts/run_multigenome.py --panel 4grass --scale 8 --min-block-density 0.5 --block-filter density --isolate-basal-outgroups --tag multigenome_4grass_k8_density_d0p5
  "$PY" scripts/run_multigenome.py --panel 4grass --scale 4 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --tag multigenome_4grass_k4_orthquota
  "$PY" scripts/run_multigenome.py --panel 4grass --scale 4 --min-block-density 0.5 --block-filter density --isolate-basal-outgroups --tag multigenome_4grass_k4_density_d0p5
  # 5-genome outgroup control (+Ananas comosus, non-rho Poales outgroup) — d=0.50
  "$PY" scripts/run_multigenome.py --panel 5poales --scale 8 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --tag multigenome_5poales_k8_orthquota
  "$PY" scripts/run_multigenome.py --panel 5poales --scale 8 --min-block-density 0.5 --block-filter density --isolate-basal-outgroups --tag multigenome_5poales_k8_density_d0p5
  # Divergence-adapted d=0.25 sensitivity controls (orthology_quota; rescues A11/A12, maize2 DCS, NCF flanking arms, Ananas)
  "$PY" scripts/run_multigenome.py --panel 4grass --scale 8 --min-block-density 0.25 --block-filter orthology_quota --isolate-basal-outgroups --tag multigenome_4grass_k8_orthquota_d0p25
  "$PY" scripts/run_multigenome.py --panel 5poales --scale 8 --min-block-density 0.25 --block-filter orthology_quota --isolate-basal-outgroups --tag multigenome_5poales_k8_orthquota_d0p25
}

evaluate() {
  local coll="$CACHE/coll"
  local g4_oq="$CACHE/multigenome_4grass_k8_orthquota"
  local g4_dn="$CACHE/multigenome_4grass_k8_density_d0p5"
  local p5_oq="$CACHE/multigenome_5poales_k8_orthquota"
  local p5_dn="$CACHE/multigenome_5poales_k8_density_d0p5"
  local g4_oq25="$CACHE/multigenome_4grass_k8_orthquota_d0p25"
  local p5_oq25="$CACHE/multigenome_5poales_k8_orthquota_d0p25"

  # 4-grass primary panel: k8 orthology_quota (d=0.50) + ablations
  "$PY" scripts/evaluate_structure.py --panel 4grass --run-dir "$g4_oq" --coll-dir "$coll" --route contiguous --clsb --spanning --out results/eval_4grass_k8_orthquota_contiguous_clsb_span.json
  "$PY" scripts/evaluate_structure.py --panel 4grass --run-dir "$g4_oq" --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --out results/eval_4grass_k8_orthquota_contiguous_clsb_span_rec.json
  "$PY" scripts/evaluate_structure.py --panel 4grass --run-dir "$g4_oq" --coll-dir "$coll" --route contiguous --clsb --no-spanning --out results/eval_4grass_k8_orthquota_contiguous_clsb_nospan.json
  "$PY" scripts/evaluate_structure.py --panel 4grass --run-dir "$g4_oq" --coll-dir "$coll" --route contiguous --no-clsb --no-spanning --out results/eval_4grass_k8_orthquota_contiguous_noclsb.json
  "$PY" scripts/evaluate_structure.py --panel 4grass --run-dir "$g4_oq" --coll-dir "$coll" --route contiguous --clsb --spanning --min-block-columns 200 --out results/eval_4grass_k8_orthquota_contiguous_clsb_span_m200.json
  "$PY" scripts/evaluate_structure.py --panel 4grass --run-dir "$g4_oq" --coll-dir "$coll" --route legacy_msu --out results/eval_4grass_k8_orthquota_legacy_msu.json

  # 4-grass primary panel: k8 density=0.50 + ablations
  "$PY" scripts/evaluate_structure.py --panel 4grass --run-dir "$g4_dn" --coll-dir "$coll" --route contiguous --clsb --spanning --out results/eval_4grass_k8_density_contiguous_clsb_span.json
  "$PY" scripts/evaluate_structure.py --panel 4grass --run-dir "$g4_dn" --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --out results/eval_4grass_k8_density_contiguous_clsb_span_rec.json
  "$PY" scripts/evaluate_structure.py --panel 4grass --run-dir "$g4_dn" --coll-dir "$coll" --route contiguous --clsb --no-spanning --out results/eval_4grass_k8_density_contiguous_clsb_nospan.json
  "$PY" scripts/evaluate_structure.py --panel 4grass --run-dir "$g4_dn" --coll-dir "$coll" --route contiguous --no-clsb --no-spanning --out results/eval_4grass_k8_density_contiguous_noclsb.json
  "$PY" scripts/evaluate_structure.py --panel 4grass --run-dir "$g4_dn" --coll-dir "$coll" --route legacy_msu --out results/eval_4grass_k8_density_legacy_msu.json

  # 4-grass scale=4 sensitivity controls
  "$PY" scripts/evaluate_structure.py --panel 4grass --run-dir "$CACHE/multigenome_4grass_k4_orthquota" --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --out results/eval_4grass_k4_orthquota_contiguous_clsb_span_rec.json
  "$PY" scripts/evaluate_structure.py --panel 4grass --run-dir "$CACHE/multigenome_4grass_k4_density_d0p5" --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --out results/eval_4grass_k4_density_contiguous_clsb_span_rec.json

  # 5-Poales (+Ananas comosus outgroup control, d=0.50) + spanning ablation
  "$PY" scripts/evaluate_structure.py --panel 5poales --run-dir "$p5_oq" --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --out results/eval_5poales_k8_orthquota_contiguous_clsb_span_rec.json
  "$PY" scripts/evaluate_structure.py --panel 5poales --run-dir "$p5_oq" --coll-dir "$coll" --route contiguous --clsb --no-spanning --out results/eval_5poales_k8_orthquota_contiguous_clsb_nospan.json
  "$PY" scripts/evaluate_structure.py --panel 5poales --run-dir "$p5_dn" --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --out results/eval_5poales_k8_density_contiguous_clsb_span_rec.json
  "$PY" scripts/evaluate_structure.py --panel 5poales --run-dir "$p5_dn" --coll-dir "$coll" --route contiguous --clsb --no-spanning --out results/eval_5poales_k8_density_contiguous_clsb_nospan.json

  # Divergence-adapted d=0.25 sensitivity controls (4grass + 5poales)
  "$PY" scripts/evaluate_structure.py --panel 4grass --run-dir "$g4_oq25" --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --out results/eval_4grass_k8_orthquota_d0p25_contiguous_clsb_span_rec.json
  "$PY" scripts/evaluate_structure.py --panel 4grass --run-dir "$g4_oq25" --coll-dir "$coll" --route contiguous --clsb --no-spanning --out results/eval_4grass_k8_orthquota_d0p25_contiguous_clsb_nospan.json
  "$PY" scripts/evaluate_structure.py --panel 4grass --run-dir "$g4_oq25" --coll-dir "$coll" --route legacy_msu --out results/eval_4grass_k8_orthquota_d0p25_legacy_msu.json
  "$PY" scripts/evaluate_structure.py --panel 5poales --run-dir "$p5_oq25" --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --out results/eval_5poales_k8_orthquota_d0p25_contiguous_clsb_span_rec.json
  "$PY" scripts/evaluate_structure.py --panel 5poales --run-dir "$p5_oq25" --coll-dir "$coll" --route contiguous --clsb --no-spanning --out results/eval_5poales_k8_orthquota_d0p25_contiguous_clsb_nospan.json
  "$PY" scripts/evaluate_structure.py --panel 5poales --run-dir "$p5_oq25" --coll-dir "$coll" --route legacy_msu --out results/eval_5poales_k8_orthquota_d0p25_legacy_msu.json
}

score() {
  "$PY" scripts/score_all.py
}

common() {
  "$PY" scripts/score_common.py
}

external() {
  for p in 4grass 3grass 5poales; do
    "$PY" scripts/run_orthofinder.py --panel "$p" --threads "${PANCAKE_OF_THREADS:-16}" --analysis-threads "${PANCAKE_OF_ANALYSIS_THREADS:-6}"
    "$PY" scripts/prepare_agora_orthofinder.py --panel "$p"
    for wf in plants basic; do
      "$PY" scripts/run_agora.py --workflow "$wf" --panel "$p" --replicate 1 --threads "${PANCAKE_THREADS:-8}"
      "$PY" scripts/export_agora.py --workflow "$wf" --panel "$p" --replicate 1 --out-dir "results/scored/agora_of_${wf}_${p}/standard_export"
    done
  done
  for p in 4grass 5poales; do
    for wf in plants basic; do
      "$PY" scripts/run_agora.py --workflow "$wf" --panel "$p" --replicate 2 --threads "${PANCAKE_THREADS:-8}"
      "$PY" scripts/export_agora.py --workflow "$wf" --panel "$p" --replicate 2 --out-dir "results/scored/agora_of_${wf}_${p}_rep2/standard_export"
    done
  done
  common
}

html() {
  mkdir -p html figures
  local ev_args=(--bed-dir "$CACHE/beds")
  if [[ -d "$CACHE/evidence" ]]; then
    ev_args+=(--evidence-dir "$CACHE/evidence")
  fi
  # Protocol-default d=0.50 native reports (3-pack x 3)
  "$PY" -m pancake.cli report atlas --run-dir "$CACHE/multigenome_4grass_k8_orthquota" --out html/grass_murat2010_4grass_orthquota_qc.html
  "$PY" -m pancake.cli report evolution --run-dir "$CACHE/multigenome_4grass_k8_orthquota" --tree inputs/tree_4grass.nwk --ploidy inputs/ploidy_4grass.tsv --skeleton contiguous --spanning-coll-dir "$CACHE/coll" --outgroup-recovery "${ev_args[@]}" --root-node AGK12 --ancestral-out "$CACHE/ancestral_4grass_k8_orthquota" --svg figures/karyotype_tree_4grass_k8_orthquota.svg --png figures/karyotype_tree_4grass_k8_orthquota.png --out html/grass_murat2010_4grass_orthquota_evolution.html
  "$PY" -m pancake.cli report filmstrip --report html/grass_murat2010_4grass_orthquota_evolution.html --out html/grass_murat2010_4grass_orthquota_filmstrip.html

  "$PY" -m pancake.cli report atlas --run-dir "$CACHE/multigenome_4grass_k8_density_d0p5" --out html/grass_murat2010_4grass_density_qc.html
  "$PY" -m pancake.cli report evolution --run-dir "$CACHE/multigenome_4grass_k8_density_d0p5" --tree inputs/tree_4grass.nwk --ploidy inputs/ploidy_4grass.tsv --skeleton contiguous --spanning-coll-dir "$CACHE/coll" --outgroup-recovery "${ev_args[@]}" --root-node AGK12 --ancestral-out "$CACHE/ancestral_4grass_k8_density_d0p5" --svg figures/karyotype_tree_4grass_k8_density.svg --png figures/karyotype_tree_4grass_k8_density.png --out html/grass_murat2010_4grass_density_evolution.html
  "$PY" -m pancake.cli report filmstrip --report html/grass_murat2010_4grass_density_evolution.html --out html/grass_murat2010_4grass_density_filmstrip.html

  "$PY" -m pancake.cli report atlas --run-dir "$CACHE/multigenome_5poales_k8_orthquota" --out html/grass_murat2010_5poales_orthquota_qc.html
  "$PY" -m pancake.cli report evolution --run-dir "$CACHE/multigenome_5poales_k8_orthquota" --tree inputs/tree_5poales.nwk --ploidy inputs/ploidy_5poales.tsv --skeleton contiguous --spanning-coll-dir "$CACHE/coll" --outgroup-recovery "${ev_args[@]}" --root-node AGK12 --ancestral-out "$CACHE/ancestral_5poales_k8_orthquota" --svg figures/karyotype_tree_5poales_k8_orthquota.svg --png figures/karyotype_tree_5poales_k8_orthquota.png --out html/grass_murat2010_5poales_orthquota_evolution.html
  "$PY" -m pancake.cli report filmstrip --report html/grass_murat2010_5poales_orthquota_evolution.html --out html/grass_murat2010_5poales_orthquota_filmstrip.html

  # Divergence-adapted d=0.25 native reports (3-pack x 2)
  "$PY" -m pancake.cli report atlas --run-dir "$CACHE/multigenome_4grass_k8_orthquota_d0p25" --out html/grass_murat2010_4grass_orthquota_d0p25_qc.html
  "$PY" -m pancake.cli report evolution --run-dir "$CACHE/multigenome_4grass_k8_orthquota_d0p25" --tree inputs/tree_4grass.nwk --ploidy inputs/ploidy_4grass.tsv --skeleton contiguous --spanning-coll-dir "$CACHE/coll" --outgroup-recovery "${ev_args[@]}" --root-node AGK12 --ancestral-out "$CACHE/ancestral_4grass_k8_orthquota_d0p25" --svg figures/karyotype_tree_4grass_k8_orthquota_d0p25.svg --png figures/karyotype_tree_4grass_k8_orthquota_d0p25.png --out html/grass_murat2010_4grass_orthquota_d0p25_evolution.html
  "$PY" -m pancake.cli report filmstrip --report html/grass_murat2010_4grass_orthquota_d0p25_evolution.html --out html/grass_murat2010_4grass_orthquota_d0p25_filmstrip.html

  "$PY" -m pancake.cli report atlas --run-dir "$CACHE/multigenome_5poales_k8_orthquota_d0p25" --out html/grass_murat2010_5poales_orthquota_d0p25_qc.html
  "$PY" -m pancake.cli report evolution --run-dir "$CACHE/multigenome_5poales_k8_orthquota_d0p25" --tree inputs/tree_5poales.nwk --ploidy inputs/ploidy_5poales.tsv --skeleton contiguous --spanning-coll-dir "$CACHE/coll" --outgroup-recovery "${ev_args[@]}" --root-node AGK12 --ancestral-out "$CACHE/ancestral_5poales_k8_orthquota_d0p25" --svg figures/karyotype_tree_5poales_k8_orthquota_d0p25.svg --png figures/karyotype_tree_5poales_k8_orthquota_d0p25.png --out html/grass_murat2010_5poales_orthquota_d0p25_evolution.html
  "$PY" -m pancake.cli report filmstrip --report html/grass_murat2010_5poales_orthquota_d0p25_evolution.html --out html/grass_murat2010_5poales_orthquota_d0p25_filmstrip.html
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
cache = Path(os.environ["GRASS_CACHE"])
if not (cache / "beds").is_dir():
    raise SystemExit(
        f"Missing external benchmark cache: {cache / 'beds'}. "
        "Set PANCAKE_DATA_ROOT (or PANCAKE_EXTERNAL_ROOT / GRASS_CACHE) to your local pancake_benchmarks directory."
    )
assert len(list((cache / "beds").glob("*.bed"))) == 5
assert len(list((cache / "coll").glob("*.coll"))) == 15
assert len(list((cache / "ks").glob("*.ks.tsv"))) == 10

g4_oq50 = json.loads((bench / "results/eval_4grass_k8_orthquota_contiguous_clsb_span_rec.json").read_text())
g4_dn50 = json.loads((bench / "results/eval_4grass_k8_density_contiguous_clsb_span_rec.json").read_text())
p5_oq50 = json.loads((bench / "results/eval_5poales_k8_orthquota_contiguous_clsb_span_rec.json").read_text())
g4_oq25 = json.loads((bench / "results/eval_4grass_k8_orthquota_d0p25_contiguous_clsb_span_rec.json").read_text())
p5_oq25 = json.loads((bench / "results/eval_5poales_k8_orthquota_d0p25_contiguous_clsb_span_rec.json").read_text())
ks = json.loads((bench / "results/ks_wgd_summary.json").read_text())

for tag, d, nodes in (
    ("4g_oq_d0p50", g4_oq50, ("AGK12", "BOP", "Panicoideae")),
    ("4g_dn_d0p50", g4_dn50, ("AGK12", "BOP", "Panicoideae")),
    ("5p_oq_d0p50", p5_oq50, ("AGK12", "BOP", "Panicoideae")),
    ("4g_oq_d0p25", g4_oq25, ("AGK12", "BOP", "Panicoideae")),
    ("5p_oq_d0p25", p5_oq25, ("Poales", "AGK12", "BOP", "Panicoideae")),
):
    for nid in nodes:
        assert d["nodes"][nid]["car_edge_mismatch"] == 0, (tag, nid)
    assert d["nodes"]["AGK12"]["purity"]["weighted_block_diploid_chr_purity"] >= 0.96, tag
    xsub_floor = 0.97 if tag == "5p_oq_d0p25" else 0.98
    assert d["nodes"]["AGK12"]["purity"]["cross_subfamily_same_car_rate"] >= xsub_floor, tag

assert g4_oq25["diploid_ncf_audit"]["n_diploid_ncfs_recovered"] == 9
assert p5_oq25["diploid_ncf_audit"]["n_diploid_ncfs_recovered"] == 9
assert g4_oq25["maize_dcs_audit"]["dcs_2copy_block_rate"] >= 0.90
assert ks["pairs"]["Zea_mays__Zea_mays"]["anchor_ks"]["n_0p05_0p40"] >= 3000
assert ks["pairs"]["Oryza_sativa__Oryza_sativa"]["anchor_ks"]["n_0p40_1p20"] >= 1500
assert sum(1 for v in ks["rho_7_duplications_audit"]["Oryza_sativa"].values() if v["n_blocks"] > 0) == 7
assert ks["bgc_a11_a12_audit"]["Oryza_sativa"]["has_low_ks_bgc_signature"] is True
assert ks["bgc_a11_a12_audit"]["Sorghum_bicolor"]["has_low_ks_bgc_signature"] is True

for fname in (
    "html/grass_murat2010_4grass_orthquota_qc.html",
    "html/grass_murat2010_4grass_orthquota_evolution.html",
    "html/grass_murat2010_4grass_orthquota_filmstrip.html",
    "html/grass_murat2010_4grass_density_qc.html",
    "html/grass_murat2010_4grass_density_evolution.html",
    "html/grass_murat2010_4grass_density_filmstrip.html",
    "html/grass_murat2010_5poales_orthquota_qc.html",
    "html/grass_murat2010_5poales_orthquota_evolution.html",
    "html/grass_murat2010_5poales_orthquota_filmstrip.html",
    "html/grass_murat2010_4grass_orthquota_d0p25_qc.html",
    "html/grass_murat2010_4grass_orthquota_d0p25_evolution.html",
    "html/grass_murat2010_4grass_orthquota_d0p25_filmstrip.html",
    "html/grass_murat2010_5poales_orthquota_d0p25_qc.html",
    "html/grass_murat2010_5poales_orthquota_d0p25_evolution.html",
    "html/grass_murat2010_5poales_orthquota_d0p25_filmstrip.html",
    "figures/grass_murat2010_summary.png",
    "figures/karyotype_tree_4grass_k8_orthquota.png",
    "figures/karyotype_tree_4grass_k8_density.png",
    "figures/karyotype_tree_5poales_k8_orthquota.png",
    "figures/karyotype_tree_4grass_k8_orthquota_d0p25.png",
    "figures/karyotype_tree_5poales_k8_orthquota_d0p25.png",
    "REPORT.md",
    "README.md",
):
    p = bench / fname
    assert p.is_file() and p.stat().st_size > 1000, fname

print(
    "grass_murat2010: OK "
    f"(d=0.50 4g/5p AGK12 CAR={g4_oq50['nodes']['AGK12']['n_car']}/{p5_oq50['nodes']['AGK12']['n_car']} "
    f"pur={g4_oq50['nodes']['AGK12']['purity']['weighted_block_diploid_chr_purity']:.3f} "
    f"ARI={g4_oq50['nodes']['AGK12']['purity']['protochromosome_ari']:.3f}/{p5_oq50['nodes']['AGK12']['purity']['protochromosome_ari']:.3f}; "
    f"d=0.25 4g/5p AGK12 CAR={g4_oq25['nodes']['AGK12']['n_car']}/{p5_oq25['nodes']['AGK12']['n_car']} "
    f"Pan CAR={g4_oq25['nodes']['Panicoideae']['n_car']}/{p5_oq25['nodes']['Panicoideae']['n_car']} "
    f"pur={g4_oq25['nodes']['AGK12']['purity']['weighted_block_diploid_chr_purity']:.3f} "
    f"NCF={g4_oq25['diploid_ncf_audit']['n_diploid_ncfs_recovered']}/9 "
    f"ZmDCS={g4_oq25['maize_dcs_audit']['dcs_2copy_block_rate']*100:.1f}%)"
)
PY
}

case "${1:-check}" in
  prepare|pairs|ks|multigenome|evaluate|score|common|external|html|figures|check) "$1" ;;
  full)
    prepare; pairs; ks; multigenome; evaluate; score; html; figures; check ;;
  *)
    echo "usage: $0 [prepare|pairs|ks|multigenome|evaluate|score|common|external|html|figures|check|full]" >&2
    exit 2 ;;
esac
