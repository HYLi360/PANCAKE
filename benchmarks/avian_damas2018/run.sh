#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
ROOT="$(git rev-parse --show-toplevel 2>/dev/null || pwd)"
DATA_ROOT="${PANCAKE_DATA_ROOT:-${PANCAKE_EXTERNAL_ROOT:-${PANCAKE_BENCH_DATA:-${PANCAKE_BENCH_STORAGE:-$ROOT/data/_cache/pancake_benchmarks}}}}"
export PANCAKE_DATA_ROOT="$DATA_ROOT"
STORAGE="$DATA_ROOT"
CACHE="${AVIAN_CACHE:-$STORAGE/avian_damas2018}"

if [[ -x "$ROOT/.venv/bin/python" ]] && "$ROOT/.venv/bin/python" -c "import pancake" 2>/dev/null; then
  PY="$ROOT/.venv/bin/python"
else
  PY="python3"
  export PYTHONPATH="$ROOT/.venv/lib/python3.14/site-packages:$ROOT:${PYTHONPATH:-}"
fi
export MPLCONFIGDIR="/tmp/matplotlib_pancake"

prepare() {
  python3 scripts/download_genomes.py --skip-mammal-owned --workers 2
  python3 scripts/prepare_panel.py --skip-mammal-owned
}

pairs() {
  "$PY" scripts/run_all_pairs.py --stage blast --threads "${PANCAKE_THREADS:-4}" --workers "${PANCAKE_WORKERS:-3}"
  "$PY" scripts/run_all_pairs.py --stage coll --threads "${PANCAKE_COLL_THREADS:-2}" --workers "${PANCAKE_COLL_WORKERS:-6}"
}

multigenome() {
  # Full 20-genome mixed panel (9 chr birds + 7 scaffold birds + 4 outgroups): scale & filter sweep
  "$PY" scripts/run_multigenome.py --subset full --scale 8 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --tag multigenome_full_k8_orthquota
  "$PY" scripts/run_multigenome.py --subset full --scale 8 --min-block-density 0.5 --block-filter density --isolate-basal-outgroups --tag multigenome_full_k8_density
  "$PY" scripts/run_multigenome.py --subset full --scale 4 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --tag multigenome_full_k4_orthquota
  "$PY" scripts/run_multigenome.py --subset full --scale 4 --min-block-density 0.5 --block-filter density --isolate-basal-outgroups --tag multigenome_full_k4_density

  # Chromosome-only clean ablation (12 genomes: 9 chr birds + 3 chr outgroups)
  "$PY" scripts/run_multigenome.py --subset chrom_only --scale 8 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --tag multigenome_chrom_k8_orthquota
  "$PY" scripts/run_multigenome.py --subset chrom_only --scale 4 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --tag multigenome_chrom_k4_orthquota

  # High-scaffold stress panel (15 genomes: 5 chr birds + 7 scaffold birds = 58% scaffold ingroup + 3 outgroups)
  "$PY" scripts/run_multigenome.py --subset high_scaffold --scale 8 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --tag multigenome_highscaff_k8_orthquota
}

evaluate() {
  local coll="$CACHE/coll_view"
  local r_full_oq="$CACHE/runs/multigenome_full_k8_orthquota"
  local r_full_dn="$CACHE/runs/multigenome_full_k8_density"
  local r_full_k4_oq="$CACHE/runs/multigenome_full_k4_orthquota"
  local r_full_k4_dn="$CACHE/runs/multigenome_full_k4_density"
  local r_chr_oq="$CACHE/runs/multigenome_chrom_k8_orthquota"
  local r_chr_k4="$CACHE/runs/multigenome_chrom_k4_orthquota"
  local r_hs_oq="$CACHE/runs/multigenome_highscaff_k8_orthquota"

  # 1. Full 20-genome mixed panel: primary defaults, microchromosome min_block_columns sweep (120/60/30/15), & ablations
  "$PY" scripts/evaluate_structure.py --run-dir "$r_full_oq" --tree inputs/tree.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --min-block-columns 120 --scaffold-mode auto --out results/eval_full_k8_oq_m120_auto.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_full_oq" --tree inputs/tree.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 120 --scaffold-mode auto --out results/eval_full_k8_oq_m120_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_full_oq" --tree inputs/tree.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 60 --scaffold-mode auto --out results/eval_full_k8_oq_m60_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_full_oq" --tree inputs/tree.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 30 --scaffold-mode auto --out results/eval_full_k8_oq_m30_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_full_oq" --tree inputs/tree.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 15 --scaffold-mode auto --out results/eval_full_k8_oq_m15_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_full_oq" --tree inputs/tree.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 30 --min-locus-columns 45 --scaffold-mode auto --out results/eval_full_k8_oq_m30_loc45_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_full_oq" --tree inputs/tree.nwk --coll-dir "$coll" --route contiguous --clsb --no-spanning --min-block-columns 30 --scaffold-mode auto --out results/eval_full_k8_oq_m30_nospan.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_full_oq" --tree inputs/tree.nwk --coll-dir "$coll" --route contiguous --no-clsb --no-spanning --min-block-columns 30 --scaffold-mode auto --out results/eval_full_k8_oq_m30_noclsb.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_full_oq" --tree inputs/tree.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 30 --scaffold-mode explicit --out results/eval_full_k8_oq_m30_scaff_explicit.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_full_oq" --tree inputs/tree.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 30 --scaffold-mode disabled --out results/eval_full_k8_oq_m30_scaff_disabled.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_full_oq" --tree inputs/tree.nwk --coll-dir "$coll" --route legacy_msu --out results/eval_full_k8_oq_legacy_msu.json

  # 2. Density=0.5 & scale=4 sensitivity on full 20-genome panel
  "$PY" scripts/evaluate_structure.py --run-dir "$r_full_dn" --tree inputs/tree.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 120 --scaffold-mode auto --out results/eval_full_k8_dn_m120_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_full_dn" --tree inputs/tree.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 30 --scaffold-mode auto --out results/eval_full_k8_dn_m30_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_full_k4_oq" --tree inputs/tree.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 120 --scaffold-mode auto --out results/eval_full_k4_oq_m120_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_full_k4_oq" --tree inputs/tree.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 30 --scaffold-mode auto --out results/eval_full_k4_oq_m30_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_full_k4_oq" --tree inputs/tree.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 15 --scaffold-mode auto --out results/eval_full_k4_oq_m15_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_full_k4_dn" --tree inputs/tree.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 30 --scaffold-mode auto --out results/eval_full_k4_dn_m30_rec.json

  # 3. Chromosome-only clean panel (12 genomes) ablation
  "$PY" scripts/evaluate_structure.py --run-dir "$r_chr_oq" --tree inputs/tree_chrom_only.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 120 --scaffold-mode auto --out results/eval_chrom_k8_oq_m120_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_chr_oq" --tree inputs/tree_chrom_only.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 30 --scaffold-mode auto --out results/eval_chrom_k8_oq_m30_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_chr_k4" --tree inputs/tree_chrom_only.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 30 --scaffold-mode auto --out results/eval_chrom_k4_oq_m30_rec.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_chr_k4" --tree inputs/tree_chrom_only.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 15 --scaffold-mode auto --out results/eval_chrom_k4_oq_m15_rec.json

  # 4. High-scaffold stress panel (15 genomes) & Damas-70% scaffold-ratio stress test (13 genomes: 3 chr + 7 scaffold birds = 70% scaffold!)
  "$PY" scripts/evaluate_structure.py --run-dir "$r_hs_oq" --tree inputs/tree_high_scaffold.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 30 --scaffold-mode auto --out results/eval_highscaff_k8_oq_m30_auto.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_hs_oq" --tree inputs/tree_high_scaffold.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 30 --scaffold-mode explicit --out results/eval_highscaff_k8_oq_m30_explicit.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_hs_oq" --tree inputs/tree_high_scaffold.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 30 --scaffold-mode disabled --out results/eval_highscaff_k8_oq_m30_disabled.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_full_oq" --tree inputs/tree_damas70.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 30 --scaffold-mode auto --out results/eval_damas70_k8_oq_m30_auto.json
  "$PY" scripts/evaluate_structure.py --run-dir "$r_full_oq" --tree inputs/tree_damas70.nwk --coll-dir "$coll" --route contiguous --clsb --spanning --outgroup-recovery --min-block-columns 30 --scaffold-mode explicit --out results/eval_damas70_k8_oq_m30_explicit.json
}

score() {
  "$PY" scripts/score_all.py
}

common() {
  "$PY" scripts/score_common.py
}

external() {
  for p in full chrom_only; do
    "$PY" scripts/run_orthofinder.py --panel "$p" --threads "${PANCAKE_OF_THREADS:-16}" --analysis-threads "${PANCAKE_OF_ANALYSIS_THREADS:-6}"
    "$PY" scripts/prepare_agora_orthofinder.py --panel "$p"
    for wf in vertebrates basic; do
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
  local coll="$CACHE/coll_view"
  local ev_args=()
  if [[ -d "$CACHE/evidence" ]]; then
    ev_args=(--evidence-dir "$CACHE/evidence")
  fi
  # Native HTML triplet for Full 20-genome mixed panel (k8_orthquota)
  "$PY" -m pancake.cli report atlas --run-dir "$CACHE/runs/multigenome_full_k8_orthquota" --out html/avian_damas2018_full_orthquota_qc.html
  "$PY" -m pancake.cli report evolution --run-dir "$CACHE/runs/multigenome_full_k8_orthquota" --tree inputs/tree.nwk --ploidy inputs/ploidy.tsv --skeleton contiguous --spanning-coll-dir "$coll" --outgroup-recovery "${ev_args[@]}" --root-node AVI --ancestral-out "$CACHE/runs/ancestral_full_k8_orthquota" --svg figures/karyotype_tree_full_k8_orthquota.svg --png figures/karyotype_tree_full_k8_orthquota.png --out html/avian_damas2018_full_orthquota_evolution.html
  "$PY" -m pancake.cli report filmstrip --report html/avian_damas2018_full_orthquota_evolution.html --out html/avian_damas2018_full_orthquota_filmstrip.html

  # Native HTML triplet for Chromosome-only clean panel (k8_orthquota)
  "$PY" -m pancake.cli report atlas --run-dir "$CACHE/runs/multigenome_chrom_k8_orthquota" --out html/avian_damas2018_chrom_orthquota_qc.html
  "$PY" -m pancake.cli report evolution --run-dir "$CACHE/runs/multigenome_chrom_k8_orthquota" --tree inputs/tree_chrom_only.nwk --ploidy inputs/ploidy.tsv --skeleton contiguous --spanning-coll-dir "$coll" --outgroup-recovery "${ev_args[@]}" --root-node AVI --ancestral-out "$CACHE/runs/ancestral_chrom_k8_orthquota" --svg figures/karyotype_tree_chrom_k8_orthquota.svg --png figures/karyotype_tree_chrom_k8_orthquota.png --out html/avian_damas2018_chrom_orthquota_evolution.html
  "$PY" -m pancake.cli report filmstrip --report html/avian_damas2018_chrom_orthquota_evolution.html --out html/avian_damas2018_chrom_orthquota_filmstrip.html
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
storage = Path(os.environ["PANCAKE_DATA_ROOT"])
cache = Path(os.environ.get("AVIAN_CACHE", str(storage / "avian_damas2018")))
if not (cache / "coll_view").is_dir():
    raise SystemExit(
        f"Missing external benchmark cache: {cache / 'coll_view'}. "
        "Set PANCAKE_DATA_ROOT (or PANCAKE_EXTERNAL_ROOT / AVIAN_CACHE) to your local pancake_benchmarks directory."
    )

assert len(list((cache / "coll_view").glob("*.coll"))) == 210, "expected 210 .coll files in coll_view"

req_jsons = [
    "results/eval_full_k8_oq_m120_rec.json",
    "results/eval_full_k8_oq_m30_rec.json",
    "results/eval_full_k4_oq_m30_rec.json",
    "results/eval_chrom_k8_oq_m30_rec.json",
    "results/eval_highscaff_k8_oq_m30_auto.json",
]
for jf in req_jsons:
    d = json.loads((bench / jf).read_text(encoding="utf-8"))
    for nid, nd in d["nodes"].items():
        if d["config"]["route"] == "contiguous":
            assert nd["car_edge_mismatch"] == 0, (jf, nid, nd["car_edge_mismatch"])

for fname in (
    "html/avian_damas2018_full_orthquota_qc.html",
    "html/avian_damas2018_full_orthquota_evolution.html",
    "html/avian_damas2018_full_orthquota_filmstrip.html",
    "html/avian_damas2018_chrom_orthquota_qc.html",
    "html/avian_damas2018_chrom_orthquota_evolution.html",
    "html/avian_damas2018_chrom_orthquota_filmstrip.html",
    "figures/avian_damas2018_summary.png",
    "figures/avian_damas2018_summary.svg",
    "figures/karyotype_tree_full_k8_orthquota.png",
    "figures/karyotype_tree_chrom_k8_orthquota.png",
    "inputs/scoring_rubric.json",
    "results/scored/scoreboard.tsv",
    "results/scored/common/scoreboard.tsv",
    "REPORT.md",
    "README.md",
):
    p = bench / fname
    assert p.is_file() and p.stat().st_size > 0, fname

m120 = json.loads((bench / "results/eval_full_k8_oq_m120_rec.json").read_text())
m30 = json.loads((bench / "results/eval_full_k8_oq_m30_rec.json").read_text())
chr30 = json.loads((bench / "results/eval_chrom_k8_oq_m30_rec.json").read_text())

print(
    "avian_damas2018: OK "
    f"(full m120 AVI: CAR={m120['nodes']['AVI']['n_car']} macro={m120['nodes']['AVI']['tiers']['macro']['n_chrs_recovered']}/10 "
    f"micro={m120['nodes']['AVI']['tiers']['micro_damas']['n_chrs_recovered']}/18; "
    f"full m30 AVI: CAR={m30['nodes']['AVI']['n_car']} macro={m30['nodes']['AVI']['tiers']['macro']['n_chrs_recovered']}/10 "
    f"micro={m30['nodes']['AVI']['tiers']['micro_damas']['n_chrs_recovered']}/18 "
    f"pur_mac={m30['nodes']['AVI']['purity']['weighted_block_chr_purity_macro']:.3f} "
    f"pur_mic={m30['nodes']['AVI']['purity']['weighted_block_chr_purity_micro']:.3f}; "
    f"chrom m30 AVI: CAR={chr30['nodes']['AVI']['n_car']})"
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
