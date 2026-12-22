#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
ROOT="$(git rev-parse --show-toplevel 2>/dev/null || pwd)"
if [[ -x "$ROOT/.venv/bin/python" ]] && "$ROOT/.venv/bin/python" -c "import pancake" >/dev/null 2>&1; then
  PY="$ROOT/.venv/bin/python"
else
  PY="${PYTHON:-python3}"
  export PYTHONPATH="$ROOT/.venv/lib/python3.14/site-packages:$ROOT${PYTHONPATH:+:$PYTHONPATH}"
fi
export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/mpl_pancake}"
DATA_ROOT="${PANCAKE_DATA_ROOT:-${PANCAKE_EXTERNAL_ROOT:-${PANCAKE_BENCH_DATA:-${PANCAKE_BENCH_STORAGE:-$ROOT/data/_cache/pancake_benchmarks}}}}"
export PANCAKE_DATA_ROOT="$DATA_ROOT"
SHARED="${SHARED_VERTEBRATES:-$DATA_ROOT/shared_vertebrates}"
MAMMAL_ROOT="${MAMMAL_CACHE_ROOT:-$DATA_ROOT/mammal_damas2022}"
CACHE="$MAMMAL_ROOT/cache"

prepare() {
  python3 scripts/download_genomes.py --workers 6
  python3 scripts/parse_paper_tables.py
  python3 scripts/prepare_panel.py --workers 6
}

pairs() {
  python3 scripts/run_all_pairs.py --stage blast --threads "${PANCAKE_THREADS:-4}" --workers "${PANCAKE_WORKERS:-3}"
  "$PY" scripts/run_all_pairs.py --stage coll --threads "${PANCAKE_COLL_THREADS:-2}" --workers "${PANCAKE_COLL_WORKERS:-6}"
}

multigenome() {
  # Full 34-genome panel: orthology_quota vs density + deep-divergence & outgroup-isolation ablations
  "$PY" scripts/run_multigenome.py --subset full --scale 8 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --tag multigenome_full_k8_orthquota
  "$PY" scripts/run_multigenome.py --subset full --scale 8 --min-block-density 0.5 --block-filter density --isolate-basal-outgroups --tag multigenome_full_k8_density_d0p5
  "$PY" scripts/run_multigenome.py --subset full --scale 8 --min-block-density 0.25 --block-filter orthology_quota --isolate-basal-outgroups --tag multigenome_full_k8_orthquota_d0p25
  "$PY" scripts/run_multigenome.py --subset full --scale 8 --min-block-density 0.5 --block-filter orthology_quota --no-isolate-basal-outgroups --tag multigenome_full_k8_orthquota_noiso
  # Scaling curve & chromosome-only ablation (n=8, n=16, n=25 chr-only)
  "$PY" scripts/run_multigenome.py --subset n8 --scale 8 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --tag multigenome_n8_k8_orthquota
  "$PY" scripts/run_multigenome.py --subset n16 --scale 8 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --tag multigenome_n16_k8_orthquota
  "$PY" scripts/run_multigenome.py --subset n24_chr --scale 8 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --tag multigenome_n24_chr_k8_orthquota
}

evaluate() {
  local run_oq="$CACHE/multigenome_full_k8_orthquota"
  local run_dn="$CACHE/multigenome_full_k8_density_d0p5"
  local beds="$SHARED/beds"
  local coll="$SHARED/coll"

  # Full 34-genome orthology_quota + ablations
  "$PY" scripts/evaluate_structure.py --run-dir "$run_oq" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --out results/eval_full_k8_orthquota_contiguous_clsb_span_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_oq" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --clsb --spanning --out results/eval_full_k8_orthquota_contiguous_clsb_span.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_oq" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --clsb --no-spanning --out results/eval_full_k8_orthquota_contiguous_clsb_nospan.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_oq" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --no-clsb --no-spanning --out results/eval_full_k8_orthquota_contiguous_noclsb.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_oq" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 200 --out results/eval_full_k8_orthquota_contiguous_clsb_span_rec_m200.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_oq" --bed-dir "$beds" --coll-dir "$coll" --route legacy_msu --out results/eval_full_k8_orthquota_legacy_msu.json

  # Full 34-genome density control + ablations
  "$PY" scripts/evaluate_structure.py --run-dir "$run_dn" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --out results/eval_full_k8_density_contiguous_clsb_span_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_dn" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --clsb --spanning --out results/eval_full_k8_density_contiguous_clsb_span.json
  "$PY" scripts/evaluate_structure.py --run-dir "$run_dn" --bed-dir "$beds" --coll-dir "$coll" --route legacy_msu --out results/eval_full_k8_density_legacy_msu.json

  # Deep-divergence (d=0.25) & no-isolate-basal-outgroups ablations
  "$PY" scripts/evaluate_structure.py --run-dir "$CACHE/multigenome_full_k8_orthquota_d0p25" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --out results/eval_full_k8_orthquota_d0p25_contiguous_clsb_span_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$CACHE/multigenome_full_k8_orthquota_noiso" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --out results/eval_full_k8_orthquota_noiso_contiguous_clsb_span_rec.json

  # Scaling & chr-only subset evaluations
  "$PY" scripts/evaluate_structure.py --run-dir "$CACHE/multigenome_n8_k8_orthquota" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --out results/eval_n8_k8_orthquota_contiguous_clsb_span_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$CACHE/multigenome_n16_k8_orthquota" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --out results/eval_n16_k8_orthquota_contiguous_clsb_span_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$CACHE/multigenome_n24_chr_k8_orthquota" --bed-dir "$beds" --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --out results/eval_n24_chr_k8_orthquota_contiguous_clsb_span_rec.json
}

html() {
  "$PY" -m pancake.cli report atlas --run-dir "$CACHE/multigenome_full_k8_orthquota" --out html/mammal_damas2022_orthquota_qc.html
  "$PY" -m pancake.cli report evolution --run-dir "$CACHE/multigenome_full_k8_orthquota" --tree inputs/tree.nwk --ploidy inputs/ploidy.tsv --skeleton contiguous --spanning-coll-dir "$SHARED/coll" --outgroup-recovery --root-node aMAM --ancestral-out "$CACHE/ancestral_full_k8_orthquota" --svg figures/karyotype_tree_k8_orthquota.svg --png figures/karyotype_tree_k8_orthquota.png --out html/mammal_damas2022_orthquota_evolution.html
  "$PY" -m pancake.cli report filmstrip --report html/mammal_damas2022_orthquota_evolution.html --out html/mammal_damas2022_orthquota_filmstrip.html

  "$PY" -m pancake.cli report atlas --run-dir "$CACHE/multigenome_full_k8_density_d0p5" --out html/mammal_damas2022_density_qc.html
  "$PY" -m pancake.cli report evolution --run-dir "$CACHE/multigenome_full_k8_density_d0p5" --tree inputs/tree.nwk --ploidy inputs/ploidy.tsv --skeleton contiguous --spanning-coll-dir "$SHARED/coll" --outgroup-recovery --root-node aMAM --ancestral-out "$CACHE/ancestral_full_k8_density_d0p5" --svg figures/karyotype_tree_k8_density.svg --png figures/karyotype_tree_k8_density.png --out html/mammal_damas2022_density_evolution.html
  "$PY" -m pancake.cli report filmstrip --report html/mammal_damas2022_density_evolution.html --out html/mammal_damas2022_density_filmstrip.html
}

figures() {
  "$PY" scripts/render_summary_figure.py
}

score() {
  "$PY" scripts/score_all.py
}

external() {
  "$PY" scripts/run_orthofinder.py --panel full --threads "${PANCAKE_THREADS:-16}" --analysis-threads "${ORTHOFINDER_ANALYSIS_THREADS:-6}"
  "$PY" scripts/prepare_agora_orthofinder.py --panel full
  "$PY" scripts/run_orthofinder.py --panel n24_chr --threads "${PANCAKE_THREADS:-16}" --analysis-threads "${ORTHOFINDER_ANALYSIS_THREADS:-6}"
  "$PY" scripts/prepare_agora_orthofinder.py --panel n24_chr
  for panel in full n24_chr; do
    for wf in vertebrates basic; do
      for rep in 1 2; do
        "$PY" scripts/run_agora.py --workflow "$wf" --panel "$panel" --replicate "$rep" --threads "${PANCAKE_THREADS:-8}"
      done
      "$PY" scripts/export_agora.py --workflow "$wf" --panel "$panel" --replicate 1 \
        --out-dir "$MAMMAL_ROOT/agora/exports/of_${wf}_${panel}_rep1"
    done
  done
}

common() {
  "$PY" scripts/score_common.py
}

check() {
  python3 - <<'PY'
import csv
import itertools
import json
import os
from pathlib import Path

bench = Path.cwd()
data_root = Path(os.environ["PANCAKE_DATA_ROOT"])
shared = Path(os.environ.get("SHARED_VERTEBRATES", str(data_root / "shared_vertebrates")))
if not (shared / "beds").is_dir():
    raise SystemExit(
        f"Missing external shared_vertebrates cache: {shared / 'beds'}. "
        "Set PANCAKE_DATA_ROOT (or PANCAKE_EXTERNAL_ROOT / SHARED_VERTEBRATES) to your local pancake_benchmarks directory."
    )

with (bench / "inputs/panel_genomes.tsv").open(encoding="utf-8") as fh:
    panel = list(csv.DictReader(fh, delimiter="\t"))
labels = sorted(r["label"] for r in panel)
assert len(labels) == 34, len(labels)
for sp in labels:
    assert (shared / "beds" / f"{sp}.bed").is_file(), sp
    assert (shared / "proteomes" / f"{sp}.faa").is_file(), sp

pairs = list(itertools.combinations_with_replacement(labels, 2))
assert len(pairs) == 595
missing_coll = [f"{a}__{b}" for a, b in pairs if not (shared / "coll" / f"{a}__{b}.coll").is_file()]
assert not missing_coll, f"missing coll: {len(missing_coll)} (e.g. {missing_coll[:5]})"

oq = json.loads((bench / "results/eval_full_k8_orthquota_contiguous_clsb_span_rec.json").read_text())
dn = json.loads((bench / "results/eval_full_k8_density_contiguous_clsb_span_rec.json").read_text())
for tag, d in (("k8_orthquota", oq), ("k8_density", dn)):
    for nid, ns in d["nodes"].items():
        assert ns["car_edge_mismatch"] == 0, (tag, nid, ns["car_edge_mismatch"])

for fname in (
    "html/mammal_damas2022_orthquota_qc.html",
    "html/mammal_damas2022_orthquota_evolution.html",
    "html/mammal_damas2022_orthquota_filmstrip.html",
    "html/mammal_damas2022_density_qc.html",
    "html/mammal_damas2022_density_evolution.html",
    "html/mammal_damas2022_density_filmstrip.html",
    "figures/mammal_damas2022_summary.png",
    "figures/karyotype_tree_k8_orthquota.png",
    "figures/karyotype_tree_k8_density.png",
    "REPORT.md",
    "README.md",
    "inputs/scoring_rubric.json",
    "inputs/tree_n24_chr.nwk",
    "results/scored/scoreboard.tsv",
    "results/scored/scoreboard.json",
    "results/scored/common/scoreboard.tsv",
    "results/scored/common/scoreboard.json",
):
    p = bench / fname
    assert p.is_file() and p.stat().st_size > 100, fname

am = oq["nodes"]["aMAM"]
ae = oq["nodes"]["aEUT"]
print(
    "mammal_damas2022: OK "
    f"(34 genomes, 595 pairs | oq aMAM: CAR={am['n_car']} blkPur={am['purity']['weighted_block_anc_chr_purity']:.3f} "
    f"carPur={am['purity']['weighted_car_anc_chr_purity']:.3f} ARI={am['purity']['anc_chr_ari']:.3f}; "
    f"aEUT: CAR={ae['n_car']} carPur={ae['purity']['weighted_car_anc_chr_purity']:.3f} "
    f"ARI={ae['purity']['anc_chr_ari']:.3f} wRacf_sRec={ae['adjacency']['signed_recall_within_racf']})"
)
PY
}

case "${1:-check}" in
  prepare|pairs|multigenome|evaluate|html|figures|score|external|common|check) "$1" ;;
  full)
    prepare; pairs; multigenome; evaluate; html; figures; score; external; common; check ;;
  *)
    echo "usage: $0 [prepare|pairs|multigenome|evaluate|html|figures|score|external|common|check|full]" >&2
    exit 2 ;;
esac
