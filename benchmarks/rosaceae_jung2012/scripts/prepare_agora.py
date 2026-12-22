#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Prepare AGORA gene lists and hierarchical orthology groups from raw DIAMOND hits."""

from __future__ import annotations

import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1]
REPO = BENCH.parents[2]
CACHE = REPO / "data/_cache/rosaceae_jung2012"
SCRIPTS = BENCH / "scripts"

if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from build_independent_reference import (  # noqa: E402
    compute_mdo_to_diploid_best,
    compute_rbh,
    load_beds,
)


def write_tsv(path: Path, fields: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    beds, _ = load_beds()
    rbh_fp = compute_rbh("Fve", "Ppe", set(beds["Fve"]), set(beds["Ppe"]))
    rbh_fv = compute_rbh("Fve", "Vvi", set(beds["Fve"]), set(beds["Vvi"]))
    rbh_pv = compute_rbh("Ppe", "Vvi", set(beds["Ppe"]), set(beds["Vvi"]))
    mdo_to_ppe = compute_mdo_to_diploid_best(set(beds["Mdo"]), "Ppe", set(beds["Ppe"]))
    mdo_to_fve = compute_mdo_to_diploid_best(set(beds["Mdo"]), "Fve", set(beds["Fve"]))

    fp_to_mdos: dict[str, list[tuple[float, str, str]]] = defaultdict(list)
    for gm, (bs_p, gp) in mdo_to_ppe.items():
        mf = mdo_to_fve.get(gm)
        if mf is None:
            continue
        bs_f, gf = mf
        if rbh_fp.get(gf) == gp:
            fp_to_mdos[gf].append((bs_p + bs_f, gm, beds["Mdo"][gm]["chr_acc"]))

    rosaceae_groups = []
    root_groups = []
    n_two_copy = 0
    n_vvi = 0
    for gf, gp in sorted(rbh_fp.items()):
        per_chr: dict[str, tuple[float, str]] = {}
        for score, gm, mchr in fp_to_mdos.get(gf, ()):
            previous = per_chr.get(mchr)
            if previous is None or score > previous[0] or (score == previous[0] and gm < previous[1]):
                per_chr[mchr] = (score, gm)
        top_mdos = sorted(per_chr.values(), key=lambda item: (-item[0], item[1]))
        mdos = [item[1] for item in top_mdos[:2]]
        if len(mdos) == 2 and top_mdos[1][0] < 0.50 * top_mdos[0][0]:
            mdos.pop()
        n_two_copy += int(len(mdos) == 2)
        group = [gf, gp, *mdos]
        rosaceae_groups.append(group)
        root_group = list(group)
        gv = rbh_fv.get(gf, "unknown")
        if gv != "unknown" and rbh_pv.get(gp) == gv:
            root_group.append(gv)
            n_vvi += 1
        root_groups.append(root_group)

    for panel, tree_name in ((4, "tree.nwk"), (3, "tree_3genome.nwk")):
        out = CACHE / "agora" / f"input{panel}"
        (out / "genes").mkdir(parents=True, exist_ok=True)
        (out / "orthologyGroups").mkdir(parents=True, exist_ok=True)
        (out / "Species.nwk").write_text(
            (BENCH / "inputs" / tree_name).read_text(encoding="utf-8"), encoding="utf-8"
        )
        species = ("Fve", "Ppe", "Mdo", "Vvi") if panel == 4 else ("Fve", "Ppe", "Vvi")
        for sp in species:
            rows = []
            with (CACHE / "beds" / f"{sp}.bed").open(encoding="utf-8", newline="") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    rows.append(
                        {
                            "chr": str(row["chr"]),
                            "start": int(row["start"]),
                            "end": int(row["end"]),
                            "strand": 1 if row["strand"] == "+" else -1,
                            "gene_id": str(row["gene_id"]),
                        }
                    )
            with (out / "genes" / f"genes.{sp}.list").open("w", encoding="utf-8", newline="") as fh:
                writer = csv.DictWriter(
                    fh,
                    ["chr", "start", "end", "strand", "gene_id"],
                    delimiter="\t",
                    lineterminator="\n",
                )
                writer.writerows(rows)
        ancestors = ("Root", "Rosaceae", "Spiraeoideae") if panel == 4 else ("Root", "Rosaceae")
        for anc in ancestors:
            groups = root_groups if anc == "Root" else rosaceae_groups
            with (out / "orthologyGroups" / f"orthologyGroups.{anc}.list").open(
                "w", encoding="utf-8"
            ) as fh:
                for group in groups:
                    fh.write(" ".join(group) + "\n")

    metadata = {
        "method": "Fve-Ppe RBH backbone; Mdo best reciprocal diploid hits with at most two distinct-chromosome WGD copies; Vvi three-way RBH consensus at Root",
        "max_evalue": 1e-10,
        "n_fve_ppe_rbh": len(rbh_fp),
        "n_groups_with_two_mdo": n_two_copy,
        "n_root_groups_with_vvi": n_vvi,
        "reads": ["data/_cache/rosaceae_jung2012/beds", "data/_cache/rosaceae_jung2012/blast"],
        "reads_pancake_outputs": False,
    }
    (CACHE / "agora/input_manifest.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(metadata, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
