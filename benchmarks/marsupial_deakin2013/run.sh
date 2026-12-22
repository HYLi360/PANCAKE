#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
ROOT="$(git rev-parse --show-toplevel 2>/dev/null || pwd)"
DATA_ROOT="${PANCAKE_DATA_ROOT:-${PANCAKE_EXTERNAL_ROOT:-${PANCAKE_BENCH_DATA:-${PANCAKE_BENCH_STORAGE:-$ROOT/data/_cache/pancake_benchmarks}}}}"
export PANCAKE_DATA_ROOT="$DATA_ROOT"
SHARED="${SHARED_VERTEBRATES:-$DATA_ROOT/shared_vertebrates}"
CACHE="${MARSUPIAL_CACHE:-$DATA_ROOT/marsupial_deakin2013}"

if [[ -x "$ROOT/.venv/bin/python" ]]; then
  PY="$ROOT/.venv/bin/python"
else
  export PYTHONPATH="$ROOT/.venv/lib/python3.14/site-packages:$ROOT${PYTHONPATH:+:$PYTHONPATH}"
  export MPLCONFIGDIR="/tmp/matplotlib_pancake"
  PY="python3"
fi

prepare() {
  python3 scripts/download_genomes.py
  python3 scripts/parse_paper_tables.py
  python3 scripts/prepare_panel.py
}

pairs() {
  "$PY" scripts/run_all_pairs.py --stage blast --threads "${PANCAKE_THREADS:-4}" --workers "${PANCAKE_WORKERS:-3}"
  "$PY" scripts/run_all_pairs.py --stage coll --threads "${PANCAKE_THREADS:-4}" --workers "${PANCAKE_WORKERS:-3}"
}

multigenome() {
  "$PY" scripts/run_multigenome.py --scale 8 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --tag multigenome_k8_orthquota
  "$PY" scripts/run_multigenome.py --scale 8 --min-block-density 0.5 --block-filter density --isolate-basal-outgroups --tag multigenome_k8_density_d0p5
  "$PY" scripts/run_multigenome.py --scale 4 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --tag multigenome_k4_orthquota
  "$PY" scripts/run_multigenome.py --scale 4 --min-block-density 0.5 --block-filter density --isolate-basal-outgroups --tag multigenome_k4_density_d0p5
  # Paper-3 core marsupials + 2 outgroups ablation (Monodelphis, Sarcophilus, Notamacropus + Homo, Gallus)
  "$PY" scripts/run_multigenome.py --scale 8 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --tree inputs/tree_paper3.nwk --species Monodelphis_domestica Sarcophilus_harrisii Notamacropus_eugenii Homo_sapiens Gallus_gallus --tag multigenome_paper3_k8_orthquota
}

evaluate() {
  local run_oq="$CACHE/multigenome_k8_orthquota"
  local run_dn="$CACHE/multigenome_k8_density_d0p5"
  local coll="$CACHE/coll"

  # Primary protocol (k8 orthology_quota) + ablations
  "$PY" scripts/evaluate_structure.py --run-dir "$run_oq" --coll-dir "$coll" --route contiguous --clsb --spanning --out results/eval_k8_orthquota_contiguous_clsb_span.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_oq" --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --out results/eval_k8_orthquota_contiguous_clsb_span_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_oq" --coll-dir "$coll" --route contiguous --clsb --no-spanning --out results/eval_k8_orthquota_contiguous_clsb_nospan.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_oq" --coll-dir "$coll" --route contiguous --no-clsb --no-spanning --out results/eval_k8_orthquota_contiguous_noclsb.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_oq" --coll-dir "$coll" --route contiguous --clsb --spanning --min-block-columns 200 --out results/eval_k8_orthquota_contiguous_clsb_span_m200.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_oq" --coll-dir "$coll" --route legacy_msu --out results/eval_k8_orthquota_legacy_msu.json

  # Density=0.5 control + ablations
  "$PY" scripts/evaluate_structure.py --run-dir "$run_dn" --coll-dir "$coll" --route contiguous --clsb --spanning --out results/eval_k8_density_contiguous_clsb_span.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_dn" --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --out results/eval_k8_density_contiguous_clsb_span_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_dn" --coll-dir "$coll" --route contiguous --clsb --no-spanning --out results/eval_k8_density_contiguous_clsb_nospan.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_dn" --coll-dir "$coll" --route contiguous --no-clsb --no-spanning --out results/eval_k8_density_contiguous_noclsb.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_dn" --coll-dir "$coll" --route contiguous --clsb --spanning --min-block-columns 200 --out results/eval_k8_density_contiguous_clsb_span_m200.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_dn" --coll-dir "$coll" --route legacy_msu --out results/eval_k8_density_legacy_msu.json

  # Scale=4 sensitivity controls
  "$PY" scripts/evaluate_structure.py --run-dir "$CACHE/multigenome_k4_orthquota" --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --out results/eval_k4_orthquota_contiguous_clsb_span_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$CACHE/multigenome_k4_density_d0p5" --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --out results/eval_k4_density_contiguous_clsb_span_rec.json

  # Paper-3 marsupial taxon-sampling ablation
  "$PY" scripts/evaluate_structure.py --run-dir "$CACHE/multigenome_paper3_k8_orthquota" --coll-dir "$coll" --tree inputs/tree_paper3.nwk --route contiguous --clsb --spanning --outgroup-recovery --out results/eval_paper3_k8_orthquota_contiguous_clsb_span_rec.json
}

score() {
  "$PY" scripts/score_all.py
}

common() {
  "$PY" scripts/score_common.py
}

external() {
  for p in 10g paper3; do
    "$PY" scripts/run_orthofinder.py --panel "$p" --threads "${PANCAKE_OF_THREADS:-6}" --analysis-threads "${PANCAKE_OF_ANALYSIS_THREADS:-2}"
    "$PY" scripts/prepare_agora_orthofinder.py --panel "$p"
    for wf in vertebrates basic; do
      for rep in 1 2; do
        "$PY" scripts/run_agora.py --workflow "$wf" --panel "$p" --replicate "$rep" --threads "${PANCAKE_THREADS:-4}"
        suffix=""
        if [[ "$rep" -eq 2 ]]; then suffix="_rep2"; fi
        "$PY" scripts/export_agora.py --workflow "$wf" --panel "$p" --replicate "$rep" --out-dir "results/scored/agora_of_${wf}_${p}${suffix}/standard_export"
      done
    done
  done
  common
}

html() {
  "$PY" -m pancake.cli report atlas --run-dir "$CACHE/multigenome_k8_orthquota" --out html/marsupial_deakin2013_orthquota_qc.html
  "$PY" -m pancake.cli report evolution --run-dir "$CACHE/multigenome_k8_orthquota" --tree inputs/tree.nwk --ploidy inputs/ploidy.tsv --skeleton contiguous --spanning-coll-dir "$CACHE/coll" --outgroup-recovery --root-node Marsupialia --ancestral-out "$CACHE/ancestral_k8_orthquota" --svg figures/karyotype_tree_k8_orthquota.svg --png figures/karyotype_tree_k8_orthquota.png --out html/marsupial_deakin2013_orthquota_evolution.html
  "$PY" -m pancake.cli report filmstrip --report html/marsupial_deakin2013_orthquota_evolution.html --out html/marsupial_deakin2013_orthquota_filmstrip.html

  "$PY" -m pancake.cli report atlas --run-dir "$CACHE/multigenome_k8_density_d0p5" --out html/marsupial_deakin2013_density_qc.html
  "$PY" -m pancake.cli report evolution --run-dir "$CACHE/multigenome_k8_density_d0p5" --tree inputs/tree.nwk --ploidy inputs/ploidy.tsv --skeleton contiguous --spanning-coll-dir "$CACHE/coll" --outgroup-recovery --root-node Marsupialia --ancestral-out "$CACHE/ancestral_k8_density_d0p5" --svg figures/karyotype_tree_k8_density.svg --png figures/karyotype_tree_k8_density.png --out html/marsupial_deakin2013_density_evolution.html
  "$PY" -m pancake.cli report filmstrip --report html/marsupial_deakin2013_density_evolution.html --out html/marsupial_deakin2013_density_filmstrip.html
}

figures() {
  "$PY" scripts/render_summary_figure.py
}

check() {
  "$PY" - <<'PY'
import csv
import json
import os
from pathlib import Path

bench = Path.cwd()
data_root = Path(os.environ["PANCAKE_DATA_ROOT"])
shared = Path(os.environ.get("SHARED_VERTEBRATES", str(data_root / "shared_vertebrates")))
cache = Path(os.environ.get("MARSUPIAL_CACHE", str(data_root / "marsupial_deakin2013")))

def _resolve_panel(raw: str) -> Path:
    p = Path(os.path.expandvars(raw.strip())).expanduser()
    return p if p.is_absolute() else (data_root / p)

panel = list(csv.DictReader((bench / "inputs/panel_genomes.tsv").open(encoding="utf-8"), delimiter="\t"))
assert len(panel) == 10, len(panel)
for row in panel:
    bed = _resolve_panel(row["bed"])
    prot = _resolve_panel(row["protein"])
    if not bed.is_file():
        raise SystemExit(
            f"Missing external BED: {bed}. Set PANCAKE_DATA_ROOT (or PANCAKE_EXTERNAL_ROOT) to your local pancake_benchmarks directory."
        )
    if not prot.is_file():
        raise SystemExit(
            f"Missing external proteome: {prot}. Set PANCAKE_DATA_ROOT (or PANCAKE_EXTERNAL_ROOT) to your local pancake_benchmarks directory."
        )
assert len(list((cache / "coll").glob("*.coll"))) == 55

oq = json.loads((bench / "results/eval_k8_orthquota_contiguous_clsb_span_rec.json").read_text())
dn = json.loads((bench / "results/eval_k8_density_contiguous_clsb_span_rec.json").read_text())

for tag, d in (("k8_orthquota", oq), ("k8_density", dn)):
    for nid, nd in d["nodes"].items():
        assert nd["car_edge_mismatch"] == 0, (tag, nid, nd["car_edge_mismatch"])
    ms = d["nodes"]["Marsupialia"]
    assert ms["extant_purity"]["weighted_block_marsupial_chr_purity"] >= 0.90, (tag, ms["extant_purity"])
    assert ms["whole_genome_ancestral_M"]["car_purity_vs_M1_MX"] >= 0.90, (tag, ms["whole_genome_ancestral_M"])

for fname in (
    "html/marsupial_deakin2013_orthquota_qc.html",
    "html/marsupial_deakin2013_orthquota_evolution.html",
    "html/marsupial_deakin2013_orthquota_filmstrip.html",
    "html/marsupial_deakin2013_density_qc.html",
    "html/marsupial_deakin2013_density_evolution.html",
    "html/marsupial_deakin2013_density_filmstrip.html",
    "figures/marsupial_deakin2013_summary.png",
    "figures/karyotype_tree_k8_orthquota.png",
    "figures/karyotype_tree_k8_density.png",
    "inputs/scoring_rubric.json",
    "inputs/independent_rbh_markers.tsv",
    "results/scored/scoreboard.tsv",
    "results/scored/common/scoreboard.tsv",
    "REPORT.md",
    "README.md",
):
    p = bench / fname
    assert p.is_file() and p.stat().st_size > 0, fname

oq_m = oq["nodes"]["Marsupialia"]
dn_m = dn["nodes"]["Marsupialia"]
print(
    "marsupial_deakin2013: OK "
    f"(oq Marsupialia: CAR={oq_m['n_car']} ext_pur={oq_m['extant_purity']['weighted_block_marsupial_chr_purity']:.3f} "
    f"M_pur={oq_m['whole_genome_ancestral_M']['car_purity_vs_M1_MX']:.3f} M_ARI={oq_m['whole_genome_ancestral_M']['ari_vs_M1_MX']:.3f} "
    f"FISH_seg_coh={oq_m['fish_evaluation']['fish_segment_cohesion_in_car']:.3f}; "
    f"dn Marsupialia: CAR={dn_m['n_car']} ext_pur={dn_m['extant_purity']['weighted_block_marsupial_chr_purity']:.3f} "
    f"M_pur={dn_m['whole_genome_ancestral_M']['car_purity_vs_M1_MX']:.3f} M_ARI={dn_m['whole_genome_ancestral_M']['ari_vs_M1_MX']:.3f} "
    f"FISH_seg_coh={dn_m['fish_evaluation']['fish_segment_cohesion_in_car']:.3f})"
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
