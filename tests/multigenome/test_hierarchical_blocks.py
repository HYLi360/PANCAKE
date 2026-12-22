#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

from __future__ import annotations

import itertools
import json

from pancake.multigenome.channels import dual_channels
from pancake.multigenome.model import Gene, Panel, make_block
from pancake.multigenome.pipeline import run_multigenome
from pancake.multigenome.tree import SpeciesTree


def _panel_and_blocks(orders: dict[str, dict[str, list[int]]]):
    panel = Panel(
        Gene(genome, f"{genome}_{m}", chrom, pos)
        for genome, chroms in orders.items()
        for chrom, markers in chroms.items()
        for pos, m in enumerate(markers, start=1)
    )
    blocks = []
    for g1, g2 in itertools.combinations(sorted(orders), 2):
        for c1, m1 in orders[g1].items():
            for c2, m2 in orders[g2].items():
                pos2 = {m: idx for idx, m in enumerate(m2)}
                shared = [m for m in m1 if m in pos2]
                runs: list[list[int]] = []
                for marker in shared:
                    if not runs:
                        runs.append([marker])
                        continue
                    prev = runs[-1][-1]
                    if len(runs[-1]) == 1:
                        if abs(pos2[marker] - pos2[prev]) <= 2:
                            runs[-1].append(marker)
                        else:
                            runs.append([marker])
                    else:
                        step = 1 if pos2[runs[-1][-1]] > pos2[runs[-1][-2]] else -1
                        diff = pos2[marker] - pos2[prev]
                        if (step > 0 and 0 < diff <= 2) or (step < 0 and -2 <= diff < 0):
                            runs[-1].append(marker)
                        else:
                            runs.append([marker])
                for run in runs:
                    if len(run) >= 2:
                        blocks.append(
                            make_block(
                                panel, g1, g2, c1, c2, [(f"{g1}_{m}", f"{g2}_{m}") for m in run]
                            )
                        )
    return panel, blocks


def test_species_tree_faith_pd_breaks_integer_tie_without_depth_bias():
    topo = SpeciesTree.from_newick(
        "(Slyc,(Nsyl,Ntom,Ntab)Nicotiana)Solanaceae;",
        ("Slyc", "Nsyl", "Ntom", "Ntab"),
    )
    assert topo.phylogenetic_diversity(["Slyc"]) == topo.phylogenetic_diversity(["Nsyl"])
    assert topo.phylogenetic_diversity(["Nsyl", "Ntom"]) > topo.phylogenetic_diversity(["Slyc"])
    assert topo.phylogenetic_diversity(["Slyc", "Nsyl"]) > topo.phylogenetic_diversity(["Nsyl", "Ntom"])

    bl = SpeciesTree.from_newick(
        "(Slyc:1.0,(Nsyl:0.15,Ntom:0.15,Ntab:0.15)Nicotiana:0.85)Solanaceae;",
        ("Slyc", "Nsyl", "Ntom", "Ntab"),
    )
    assert abs(bl.phylogenetic_diversity(["Slyc"]) - 1.0) < 1e-9
    assert abs(bl.phylogenetic_diversity(["Nsyl"]) - 1.0) < 1e-9
    assert abs(bl.phylogenetic_diversity(["Nsyl", "Ntom"]) - 1.15) < 1e-9
    assert bl.phylogenetic_diversity(["Nsyl", "Ntom", "Ntab"]) < bl.phylogenetic_diversity(["Slyc", "Nsyl"])
    assert [n[0] for n in topo.internal_nodes()] == ["Nicotiana", "Solanaceae"]


def test_hierarchical_blocks_close_outgroup_inversion_at_clade_node(tmp_path):
    """An inversion strictly in the outgroup ``Slyc`` splits global atoms into
    3 families, but the ``Nicotiana`` clade node lazily closes both boundaries
    into 1 continuous Ancestral Syntenic Block while the root keeps all 3 open.
    """
    base = list(range(1, 37))
    inv = [*range(1, 13), *range(24, 12, -1), *range(25, 37)]
    orders = {
        "Slyc": {"chr1": inv},
        "Nsyl": {"chr1": base},
        "Ntom": {"chr1": base},
        "Ntab": {"chr1": base},
    }
    tree = "(Slyc,(Nsyl,Ntom,Ntab)Nicotiana)Solanaceae;"
    panel, blocks = _panel_and_blocks(orders)
    pairs = list(itertools.combinations(sorted(orders), 2))
    result = run_multigenome(
        panel,
        blocks,
        pairs,
        min_block_anchors=2,
        min_block_density=0.0,
        max_rounds=0,
        cut_rule="backbone",
        min_segment_columns=8,
        tree_newick=tree,
    )
    assert dual_channels(result, require_unique_partition=True).partition_violations == {}
    # Underlying global partition stays untouched: 3 families x 4 genomes = 12 atom instances
    assert len(result.atoms.families) == 3
    hier = result.atoms.hierarchical_blocks
    assert hier is not None
    by_node = {view["node_id"]: view for view in hier["nodes"]}

    # Nicotiana closes both outgroup-induced cuts -> 1 block per chromosome!
    nic = by_node["Nicotiana"]
    assert nic["atom_instances"] == 9
    assert nic["hierarchical_instances"] == 3
    assert nic["hierarchical_blocks"] == 1
    assert nic["closed_boundaries"] == 6
    assert nic["open_boundaries"] == 0
    assert nic["max_blocks_per_chromosome_before"] == 3
    assert nic["max_blocks_per_chromosome_after"] == 1
    assert nic["blocks"][0]["n_atoms"] == 3
    assert nic["blocks"][0]["support_genomes"] == ["Nsyl", "Ntab", "Ntom"]

    # Root contains Slyc -> boundaries stay open (0 closed)
    root = by_node["Solanaceae"]
    assert root["is_root"] is True
    assert root["closed_boundaries"] == 0
    assert root["hierarchical_instances"] == root["atom_instances"] == 12

    result.write(tmp_path)
    manifest = json.loads((tmp_path / "run_manifest.json").read_text(encoding="utf-8"))
    names = {row["path"] for row in manifest["outputs"]}
    assert {"hierarchical_blocks.tsv", "hierarchical_blocks.json"} <= names
    rows = (tmp_path / "hierarchical_blocks.tsv").read_text(encoding="utf-8").splitlines()
    assert len(rows) == 1 + 3 + 12
    assert "gene_order" in rows[1]


def test_hierarchical_blocks_never_close_internal_clade_rearrangement():
    """An inversion occurring inside ``Nicotiana`` (on leaf ``Ntab``) must stay
    open at both ``Nicotiana`` and ``Solanaceae``, while a resolved sister pair
    ``(Nsyl, Ntom)`` closes it cleanly.
    """
    base = list(range(1, 37))
    inv = [*range(1, 13), *range(24, 12, -1), *range(25, 37)]
    orders = {
        "Slyc": {"chr1": base},
        "Nsyl": {"chr1": base},
        "Ntom": {"chr1": base},
        "Ntab": {"chr1": inv},
    }
    tree = "(Slyc,((Nsyl,Ntom)DipNic,Ntab)Nicotiana)Solanaceae;"
    panel, blocks = _panel_and_blocks(orders)
    pairs = list(itertools.combinations(sorted(orders), 2))
    result = run_multigenome(
        panel,
        blocks,
        pairs,
        min_block_anchors=2,
        min_block_density=0.0,
        max_rounds=0,
        cut_rule="backbone",
        min_segment_columns=8,
        tree_newick=tree,
    )
    by_node = {view["node_id"]: view for view in result.atoms.hierarchical_blocks["nodes"]}
    assert by_node["DipNic"]["hierarchical_blocks"] == 1
    assert by_node["DipNic"]["closed_boundaries"] == 4
    assert by_node["DipNic"]["open_boundaries"] == 0
    # Ntab is inside Nicotiana -> must NOT close!
    assert by_node["Nicotiana"]["closed_boundaries"] == 0
    assert by_node["Solanaceae"]["closed_boundaries"] == 0


def test_tree_weighting_pd_mode_runs_and_records_provenance():
    base = list(range(1, 37))
    inv = [*range(1, 13), *range(24, 12, -1), *range(25, 37)]
    orders = {
        "Slyc": {"chr1": inv},
        "Nsyl": {"chr1": base},
        "Ntom": {"chr1": base},
        "Ntab": {"chr1": base},
    }
    tree = "(Slyc:1.0,(Nsyl:0.15,Ntom:0.15,Ntab:0.15)Nicotiana:0.85)Solanaceae;"
    panel, blocks = _panel_and_blocks(orders)
    pairs = list(itertools.combinations(sorted(orders), 2))
    result = run_multigenome(
        panel,
        blocks,
        pairs,
        min_block_anchors=2,
        min_block_density=0.0,
        max_rounds=0,
        cut_rule="backbone",
        min_segment_columns=8,
        tree_newick=tree,
        tree_weighting="pd",
    )
    assert result.parameters["tree_weighting"] == "pd_v1"
    assert result.atoms.backbone["tree"]["weighting"] == "pd_v1"
    assert len(result.atoms.families) == 3
    assert dual_channels(result, require_unique_partition=True).partition_violations == {}
