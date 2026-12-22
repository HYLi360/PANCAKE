#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Render native PANCAKE evolution HTML + static tree PNG/SVG for Track 2
(exact 5-taxon Ostevik 2020 raw-marker panel) using ``min_block_columns=15``
(since ``pancake report evolution`` CLI does not currently expose
``--min-block-columns``).
"""

from __future__ import annotations

import sys
import os
from pathlib import Path


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

REPO = Path(__file__).resolve().parents[4]
BENCH = Path(__file__).resolve().parents[1]
CACHE = Path(os.environ.get("SUNFLOWER_CACHE", str(_resolve_data_root() / "sunflower_ostevik2020"))).expanduser() / "marker_track"
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.ancestral import (  # noqa: E402
    KaryotypeConfig,
    reconstruct_contiguous_karyotypes,
    write_multigenome_ancestral,
)
from pancake.report.evolution import write_evolution_html  # noqa: E402
from pancake.viz import plot_karyotype_tree  # noqa: E402


def main() -> int:
    run_dir = CACHE / "multigenome_ostevik5_k3_orthquota"
    tree_newick = (BENCH / "inputs/tree_ostevik5.nwk").read_text(encoding="utf-8").strip()
    ploidy = BENCH / "inputs/ploidy_ostevik5.tsv"
    result = reconstruct_contiguous_karyotypes(
        run_dir,
        tree_newick=tree_newick,
        ploidy_path=ploidy if ploidy.is_file() else None,
        config=KaryotypeConfig(min_block_columns=10, min_locus_columns=5, clsb_merge=True),
        spanning_coll_dir=CACHE / "coll",
    )
    write_multigenome_ancestral(result, CACHE / "ancestral_k3_orthquota")
    payload = result.to_json_dict()
    if "A_hel" in result.nodes:
        payload["display_root"] = "A_hel"
    out_html = BENCH / "html/sunflower_ostevik5_evolution.html"
    write_evolution_html(payload, out_html)
    plot_karyotype_tree(payload, BENCH / "figures/karyotype_tree_ostevik5.svg", root_node="A_hel", include_intermediates=True)
    plot_karyotype_tree(payload, BENCH / "figures/karyotype_tree_ostevik5.png", root_node="A_hel", include_intermediates=True)
    print(f"Wrote {out_html} and figures/karyotype_tree_ostevik5.{{svg,png}}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
