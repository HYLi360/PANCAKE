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
BENCH_DATA="${PANCAKE_DATA_ROOT:-${PANCAKE_EXTERNAL_ROOT:-${PANCAKE_BENCH_DATA:-${PANCAKE_BENCH_STORAGE:-$ROOT/data/_cache/pancake_benchmarks}}}}"
export PANCAKE_DATA_ROOT="$BENCH_DATA"
SHARED="${SHARED_VERTEBRATES:-$BENCH_DATA/shared_vertebrates}"
CACHE="${EUTHERIAN_CACHE:-$BENCH_DATA/eutherian_kim2017}/runs"

prepare() {
  python3 scripts/download_genomes.py
  python3 scripts/parse_paper_tables.py
  python3 scripts/prepare_panel.py --only-unique
  python3 scripts/prepare_panel.py --build-panel
}

pairs() {
  python3 scripts/run_all_pairs.py --stage blast --threads "${PANCAKE_THREADS:-4}" --workers "${PANCAKE_WORKERS:-3}"
  "$PY" scripts/run_all_pairs.py --stage coll --threads "${PANCAKE_COLL_THREADS:-4}" --workers "${PANCAKE_COLL_WORKERS:-3}"
}

multigenome() {
  "$PY" scripts/run_multigenome.py --scale 8 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --tag multigenome_k8_orthquota
  "$PY" scripts/run_multigenome.py --scale 8 --min-block-density 0.5 --block-filter density --isolate-basal-outgroups --tag multigenome_k8_density_d0p5
  "$PY" scripts/run_multigenome.py --species Bos_taurus Callithrix_jacchus Canis_lupus_familiaris Capra_hircus Cavia_porcellus Ceratotherium_simum Echinops_telfairi Equus_caballus Homo_sapiens Loxodonta_africana Macaca_mulatta Monodelphis_domestica Mus_musculus Ochotona_princeps Pan_troglodytes Pongo_abelii Rattus_norvegicus Sorex_araneus Sus_scrofa Trichechus_manatus --tree inputs/tree_20g_no_gallus.nwk --scale 8 --min-block-density 0.5 --block-filter orthology_quota --isolate-basal-outgroups --tag multigenome_20g_no_gallus_k8_orthquota
}

evaluate() {
  local run_oq="$CACHE/multigenome_k8_orthquota"
  local run_dn="$CACHE/multigenome_k8_density_d0p5"
  local coll="$SHARED/coll"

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
}

score() {
  "$PY" scripts/score_all.py
}

common() {
  "$PY" scripts/score_common.py
}

external() {
  for p in 21g 20g_no_gallus; do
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
  local ev_args=(--bed-dir "$SHARED/beds")
  if [[ -d "$SHARED/evidence" ]]; then
    ev_args+=(--evidence-dir "$SHARED/evidence")
  fi
  "$PY" -m pancake.cli report atlas --run-dir "$CACHE/multigenome_k8_orthquota" --out html/eutherian_kim2017_orthquota_qc.html
  "$PY" -m pancake.cli report evolution --run-dir "$CACHE/multigenome_k8_orthquota" --tree inputs/tree.nwk --ploidy inputs/ploidy.tsv --skeleton contiguous --spanning-coll-dir "$SHARED/coll" --outgroup-recovery "${ev_args[@]}" --root-node EUT --ancestral-out "$CACHE/ancestral_k8_orthquota" --svg figures/karyotype_tree_k8_orthquota.svg --png figures/karyotype_tree_k8_orthquota.png --out html/eutherian_kim2017_orthquota_evolution.html
  "$PY" -m pancake.cli report filmstrip --report html/eutherian_kim2017_orthquota_evolution.html --out html/eutherian_kim2017_orthquota_filmstrip.html

  "$PY" -m pancake.cli report atlas --run-dir "$CACHE/multigenome_k8_density_d0p5" --out html/eutherian_kim2017_density_qc.html
  "$PY" -m pancake.cli report evolution --run-dir "$CACHE/multigenome_k8_density_d0p5" --tree inputs/tree.nwk --ploidy inputs/ploidy.tsv --skeleton contiguous --spanning-coll-dir "$SHARED/coll" --outgroup-recovery "${ev_args[@]}" --root-node EUT --ancestral-out "$CACHE/ancestral_k8_density_d0p5" --svg figures/karyotype_tree_k8_density.svg --png figures/karyotype_tree_k8_density.png --out html/eutherian_kim2017_density_evolution.html
  "$PY" -m pancake.cli report filmstrip --report html/eutherian_kim2017_density_evolution.html --out html/eutherian_kim2017_density_filmstrip.html
}

figures() {
  "$PY" scripts/render_summary_figure.py
}

check() {
  "$PY" - <<'PY'
import csv, itertools, json, os
from pathlib import Path

bench = Path.cwd()
bench_data = Path(os.environ["PANCAKE_DATA_ROOT"])
shared = Path(os.environ.get("SHARED_VERTEBRATES", str(bench_data / "shared_vertebrates")))

def _resolve_panel(raw: str) -> Path:
    p = Path(os.path.expandvars(raw.strip())).expanduser()
    return p if p.is_absolute() else (bench_data / p)

with (bench / "inputs/panel_genomes.tsv").open(encoding="utf-8") as fh:
    panel = list(csv.DictReader(fh, delimiter="\t"))
assert len(panel) == 21, f"expected 21 genomes, got {len(panel)}"
labels = sorted(r["label"] for r in panel)
for r in panel:
    bed = _resolve_panel(r["bed"])
    prot = _resolve_panel(r["protein"])
    if not bed.is_file():
        raise SystemExit(
            f"Missing external BED: {bed}. Set PANCAKE_DATA_ROOT (or PANCAKE_EXTERNAL_ROOT) to your local pancake_benchmarks directory."
        )
    if not prot.is_file():
        raise SystemExit(
            f"Missing external proteome: {prot}. Set PANCAKE_DATA_ROOT (or PANCAKE_EXTERNAL_ROOT) to your local pancake_benchmarks directory."
        )
for a, b in itertools.combinations_with_replacement(labels, 2):
    p = shared / "coll" / f"{a}__{b}.coll"
    bi = shared / "coll" / f"{a}__{b}.blockinfo"
    assert p.is_file() and bi.is_file() and bi.stat().st_size > 0, f"missing coll: {p}"
    if a != b:
        assert p.stat().st_size > 0, f"empty inter-species coll: {p}"

oq = json.loads((bench / "results/eval_k8_orthquota_contiguous_clsb_span_rec.json").read_text())
dn = json.loads((bench / "results/eval_k8_density_contiguous_clsb_span_rec.json").read_text())

for tag, d in (("k8_orthquota", oq), ("k8_density", dn)):
    for nid in ("EUT", "BOR", "EUA", "SIM", "CAT", "GAP", "HUC"):
        nd = d["nodes"][nid]
        assert nd["car_edge_mismatch"] == 0, (tag, nid, nd["car_edge_mismatch"])
        assert "raw_racf_evaluation" in nd and "curated_chromosome_evaluation" in nd
    assert d["nodes"]["EUT"]["raw_racf_evaluation"]["block_purity"]["weighted_purity"] >= 0.85

for fname in (
    "html/eutherian_kim2017_orthquota_qc.html",
    "html/eutherian_kim2017_orthquota_evolution.html",
    "html/eutherian_kim2017_orthquota_filmstrip.html",
    "html/eutherian_kim2017_density_qc.html",
    "html/eutherian_kim2017_density_evolution.html",
    "html/eutherian_kim2017_density_filmstrip.html",
    "figures/eutherian_kim2017_summary.png",
    "figures/karyotype_tree_k8_orthquota.png",
    "figures/karyotype_tree_k8_density.png",
    "inputs/scoring_rubric.json",
    "inputs/tree_20g_no_gallus.nwk",
    "results/scored/scoreboard.tsv",
    "results/scored/common/scoreboard.tsv",
    "REPORT.md",
    "README.md",
):
    p = bench / fname
    assert p.is_file() and p.stat().st_size > 0, fname

eut_oq = oq["nodes"]["EUT"]
eut_dn = dn["nodes"]["EUT"]
print(
    "eutherian_kim2017: OK "
    f"(oq EUT: CAR={eut_oq['n_pancake_car']} [rawRACF=32, curatedChr=21] "
    f"rawPur={eut_oq['raw_racf_evaluation']['block_purity']['weighted_purity']:.3f} "
    f"rawARI={eut_oq['raw_racf_evaluation']['car_clustering']['ari']:.3f} "
    f"curARI={eut_oq['curated_chromosome_evaluation']['car_clustering']['ari']:.3f} "
    f"sAdj={eut_oq['adjacency']['all_sf_adjs']['signed_recall']:.3f} "
    f"ori={eut_oq['order_and_orientation']['orientation_concordance']:.3f}; "
    f"dn EUT: CAR={eut_dn['n_pancake_car']} "
    f"rawPur={eut_dn['raw_racf_evaluation']['block_purity']['weighted_purity']:.3f} "
    f"sAdj={eut_dn['adjacency']['all_sf_adjs']['signed_recall']:.3f})"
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
