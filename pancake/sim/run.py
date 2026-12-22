#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Scenario driver: one call simulates a full radiation and realizes it.

``run_scenario`` composes tree building, karyotype evolution, outgroup
construction, sequence realization and the observation-error layer,
writing every artefact into a fresh scenario directory. The layout
enforces the §0.3 truth-channel isolation:

* scenario root — the *observable* inputs a reconstructor may read:
  ``tree.nwk`` and per-genome ``<sp>.fasta`` / ``<sp>.gff3`` (post-error);
* ``truth/`` — evaluator-only ground truth: oriented karyotypes (the
  root, every tree node in ``karyotypes_nodes.tsv``, and the extant
  species), the event log, true telomere/centromere/ITS arrays, the
  true FASTA, scaffold→chromosome mappings, the observation log, and
  the Sun-reconstructor-format text karyotypes (interop adapter only).
"""

from __future__ import annotations

import random
import shutil
from dataclasses import asdict
from pathlib import Path

from .engine import EvolutionConfig, EvolutionEngine, build_tree, collapse_unary
from .model import Karyotype, gene_multiset, gene_names
from .observation import ObservationConfig, observe_genome
from .sequence import Genome, SequenceConfig, generate_gene_sequences, realize_genome
from .writer import (
    write_bed,
    write_events_tsv,
    write_fasta,
    write_gff3,
    write_karyotype_tsv,
    write_tree,
)


def run_scenario(
    cfg: EvolutionConfig,
    seq_cfg: SequenceConfig,
    seed: int,
    out_dir: str | Path,
    obs_cfg: ObservationConfig | None = None,
    sun_compat: bool = True,
) -> dict:
    """Simulate one radiation and realize all extant genomes.

    Deterministic in (cfg, seq_cfg, obs_cfg, seed).
    """
    obs_cfg = obs_cfg or ObservationConfig()
    out_path = Path(out_dir)
    if out_path.exists():
        shutil.rmtree(out_path)
    truth_path = out_path / "truth"
    truth_path.mkdir(parents=True)

    rng = random.Random(seed)
    tree = collapse_unary(build_tree(cfg, rng))
    engine = EvolutionEngine(cfg, rng)
    wgd_targets = engine.choose_wgd_targets(tree)
    if cfg.enable_pre_wgd_nodes:
        tree = engine.insert_pre_wgd_nodes(tree, wgd_targets)
    event_plan = engine.build_event_plan(tree, wgd_targets)
    root_karyo = engine.init_root()
    engine.apply_evolution(tree, root_karyo, wgd_targets, event_plan)

    outgroup: Karyotype | None = None
    if cfg.outgroup:
        outgroup = engine.build_outgroup(root_karyo)

    # ------------------------------------------- observable + truth output
    write_tree(out_path / "tree.nwk", tree)  # the tree is an observable input
    write_events_tsv(truth_path / "events.tsv", engine.events)
    (truth_path / "true_root.tsv").write_text("", encoding="utf-8")
    write_karyotype_tsv(truth_path / "true_root.tsv", "TrueRoot", root_karyo)
    (truth_path / "karyotypes_species.tsv").write_text("", encoding="utf-8")
    # every tree node's true karyotype, structural markers kept — the
    # truth channel the karyotype film-strip renderer (viz.tree_film)
    # reads for closed-loop review
    (truth_path / "karyotypes_nodes.tsv").write_text("", encoding="utf-8")
    for node_name, node_karyo in engine.node_karyotypes.items():
        write_karyotype_tsv(
            truth_path / "karyotypes_nodes.tsv",
            node_name,
            node_karyo,
            keep_markers=True,
        )

    gene_seqs = generate_gene_sequences(root_karyo, seq_cfg, rng)
    leaves = [n.name for n in tree.iter_leaves()]
    genomes: dict[str, Genome] = {}
    observation_logs: dict[str, list[str]] = {}
    for label in leaves + (["Outgroup"] if outgroup is not None else []):
        karyo = outgroup if label == "Outgroup" else engine.node_karyotypes[label]
        true_genome = realize_genome(label, karyo, gene_seqs, seq_cfg, rng)

        # truth channel: unmodified realization
        write_fasta(truth_path / f"{label}.fasta", true_genome.sequences)
        write_bed(truth_path / f"{label}.telomeres.bed",
                  true_genome.telomeres, "telomere")
        write_bed(truth_path / f"{label}.centromeres.bed",
                  true_genome.centromeres, "centromere")
        write_bed(truth_path / f"{label}.its.bed", true_genome.its, "its")
        write_karyotype_tsv(truth_path / "karyotypes_species.tsv", label, karyo)

        # observable channel: observation-error layer applied
        observation = observe_genome(true_genome, obs_cfg, rng)
        observation_logs[label] = observation.log
        observed = observation.genome
        genomes[label] = observed
        write_fasta(out_path / f"{label}.fasta", observed.sequences)
        write_gff3(out_path / f"{label}.gff3", observed)

        mapping_path = truth_path / f"{label}.scaffolds.tsv"
        with open(mapping_path, "w", encoding="utf-8") as handle:
            handle.write("scaffold\ttrue_chr\ttrue_start\tlength\n")
            for m in observation.scaffolds:
                handle.write(
                    f"{m.scaffold}\t{m.true_chr}\t{m.true_start}\t{m.length}\n"
                )

    if sun_compat:
        sun_root = truth_path / "true_root_sun.txt"
        with open(sun_root, "w", encoding="utf-8") as handle:
            for cid in sorted(root_karyo.keys()):
                handle.write(f"TrueRoot {cid} {' '.join(gene_names(root_karyo[cid]))}\n")
        sun_species = truth_path / "karyotypes_species_sun.txt"
        with open(sun_species, "w", encoding="utf-8") as handle:
            for label in leaves + (["Outgroup"] if outgroup is not None else []):
                karyo = outgroup if label == "Outgroup" else engine.node_karyotypes[label]
                for idx, cid in enumerate(sorted(karyo.keys()), start=1):
                    display = idx if label.startswith("Sp") or label == "Outgroup" else cid
                    handle.write(
                        f"{label} {display} {' '.join(gene_names(karyo[cid]))}\n"
                    )

    # observation log — evaluator-only documentation of applied errors
    with open(truth_path / "observation_log.tsv", "w", encoding="utf-8") as handle:
        handle.write("genome\tedit\n")
        for label, log in observation_logs.items():
            for line in log:
                handle.write(f"{label}\t{line}\n")

    return {
        "seed": seed,
        "leaves": leaves,
        "wgd_nodes": sorted(engine.wgd_nodes),
        "n_events": len(engine.events),
        "event_counts": _count_events(engine.events),
        "root_chromosomes": len(root_karyo),
        "root_genes": int(sum(gene_multiset(root_karyo).values())),
        "genomes_realized": sorted(genomes.keys()),
        "observation": obs_cfg.as_dict(),
        "observation_edits": {
            label: len(log) for label, log in observation_logs.items()
        },
        "config": asdict(cfg),
        "sequence_config": asdict(seq_cfg),
    }


def _count_events(events) -> dict[str, int]:
    counts: dict[str, int] = {}
    for ev in events:
        counts[ev.etype] = counts.get(ev.etype, 0) + 1
    return counts
