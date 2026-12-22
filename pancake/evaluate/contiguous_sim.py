#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Closed-loop truth evaluator for the ``contiguous`` ancestral karyotype mainline.

Enforces Hard Rule #1 (truth-channel isolation) structurally:

* :func:`run_contiguous_observable_pipeline` reads ONLY observable scenario
  inputs (``tree.nwk``, ``<sp>.fasta``, ``<sp>.gff3``), anonymizes all leaf
  gene IDs to opaque ``<sp>_g000001`` identifiers so zero ancestral family
  prefixes leak into reconstruction, computes pairwise homology strictly from
  observed gene sequences via :mod:`pancake.sim.mockblast`, and executes the
  production mainline:
  ``coll -> multigenome (backbone + orthology_quota) -> contiguous``.
* :func:`evaluate_contiguous_scenario` is the ONLY stage that reads
  ``scenario_dir/truth/`` (``karyotypes_nodes.tsv``, ``events.tsv``) together
  with the evaluator-only opaque gene-ID bridge to score:
  1. Per-node ancestral CAR accuracy (ARI, Homogeneity, Completeness,
     V-measure, reference cohesion, CAR purity, gene coverage, CAR count delta);
  2. Branch-level rearrangement event P/R/F1 (strict 1-to-1 bipartite matching
     per canonical event type ``RCT``, ``INV``, ``EEJ``, ``NCF``, ``Fission``,
     ``WGD``) and gene-order breakpoint position error distribution;
  3. Hard Rule #7 quantitative verification (:func:`evaluate_symmetric_tie_honesty`):
     confirms unidentifiable mirror-polarity ties stay ``ambiguous``/``unknown``
     rather than being guessed to inflate apparent recall.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
import csv
import itertools
import json
import math
from pathlib import Path
import re
import statistics
from typing import Any

from pancake.ancestral.contiguous import (
    KaryotypeConfig,
    reconstruct_contiguous_karyotypes,
)
from pancake.ancestral.views import MultigenomeKaryotypeResult
from pancake.cli import main as cli_main
from pancake.coll.io import bed_from_gff, read_bed
from pancake.evaluate.structure import (
    adjusted_rand_index,
    homogeneity_completeness,
)
from pancake.multigenome.model import Panel, read_coll
from pancake.multigenome.pipeline import run_multigenome
from pancake.sim.engine import EvolutionConfig
from pancake.sim.mockblast import (
    gene_sequences,
    homology_pairs,
    homology_pairs_fuzzy,
    write_blast_tsv,
)
from pancake.sim.observation import ObservationConfig
from pancake.sim.run import run_scenario
from pancake.sim.sequence import SequenceConfig, generate_gene_sequences, realize_genome
from pancake.sim.tree import TreeNode
from pancake.sim.writer import write_fasta, write_gff3, write_tree


CANONICAL_EVENT_TYPES: tuple[str, ...] = ("RCT", "INV", "EEJ", "NCF", "Fission", "WGD")


@dataclass(frozen=True)
class ObservableRunArtifacts:
    """Outputs of the strictly observable-only mainline reconstruction."""

    work_dir: Path
    multigenome_dir: Path
    beds_dir: Path
    coll_dir: Path
    panel_tree_newick: str
    genomes: tuple[str, ...]
    has_outgroup: bool
    gene_bridge_path: Path
    result: MultigenomeKaryotypeResult


@dataclass
class NodeKaryotypeScore:
    """Truth alignment metrics for one ancestral internal tree node."""

    node_id: str
    true_n_chromosomes: int
    pred_n_cars: int
    n_car_delta: int
    true_n_genes: int
    mapped_n_genes: int
    gene_coverage: float
    car_ari: float | None
    homogeneity: float | None
    completeness: float | None
    v_measure: float | None
    ref_cohesion: float | None
    car_purity: float | None
    n_ambiguous: int


@dataclass
class EventTypeScore:
    """Strict 1-to-1 matching metrics for one canonical event class."""

    event_type: str
    n_truth: int
    n_predicted: int
    n_matched: int
    precision: float | None
    recall: float | None
    f1: float | None
    breakpoint_errors_genes: list[float] = field(default_factory=list)
    median_breakpoint_error_genes: float | None = None
    p90_breakpoint_error_genes: float | None = None
    max_breakpoint_error_genes: float | None = None


@dataclass
class ScenarioEvaluationReport:
    """Complete closed-loop truth evaluation report for one simulated scenario."""

    scenario_name: str
    seed: int
    panel_genomes: list[str]
    has_outgroup: bool
    node_scores: list[NodeKaryotypeScore]
    mean_node_ari: float | None
    mean_node_v_measure: float | None
    mean_node_cohesion: float | None
    mean_node_coverage: float | None
    event_scores: dict[str, EventTypeScore]
    micro_event_precision: float | None
    micro_event_recall: float | None
    micro_event_f1: float | None
    all_breakpoint_errors_genes: list[float]
    median_breakpoint_error_genes: float | None
    n_ambiguous_branches: int
    n_adjacency_conflicts: int

    def to_dict(self) -> dict[str, Any]:
        return {
            "scenario_name": self.scenario_name,
            "seed": self.seed,
            "panel_genomes": list(self.panel_genomes),
            "has_outgroup": self.has_outgroup,
            "mean_node_ari": self.mean_node_ari,
            "mean_node_v_measure": self.mean_node_v_measure,
            "mean_node_cohesion": self.mean_node_cohesion,
            "mean_node_coverage": self.mean_node_coverage,
            "node_scores": [asdict(ns) for ns in self.node_scores],
            "event_scores": {k: asdict(v) for k, v in self.event_scores.items()},
            "micro_event_precision": self.micro_event_precision,
            "micro_event_recall": self.micro_event_recall,
            "micro_event_f1": self.micro_event_f1,
            "median_breakpoint_error_genes": self.median_breakpoint_error_genes,
            "n_ambiguous_branches": self.n_ambiguous_branches,
            "n_adjacency_conflicts": self.n_adjacency_conflicts,
        }


@dataclass
class SymmetricTieHonestyReport:
    """Quantitative audit of Hard Rule #7 on unidentifiable mirror-polarity ties."""

    n_unidentifiable_ties_tested: int
    n_honestly_ambiguous: int
    n_forced_guesses: int
    tie_honesty_rate: float
    polarized_with_outgroup_resolved: bool
    polarized_with_outgroup_events: list[dict[str, Any]]
    unrooted_ambiguous_records: list[dict[str, Any]]
    unrooted_branch_events: list[dict[str, Any]]

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


# ---------------------------------------------------------------------------
# 1. Observable-only reconstruction runner (strictly isolated from truth/)
# ---------------------------------------------------------------------------


def _assert_not_truth_path(path: Path) -> None:
    if "truth" in path.parts:
        raise PermissionError(
            f"Hard Rule #1 violation: observable runner attempted to read truth path {path}"
        )


def run_contiguous_observable_pipeline(
    scenario_dir: str | Path,
    work_dir: str | Path,
    *,
    min_block_anchors: int = 5,
    min_block_columns: int = 20,
    min_segment_columns: int = 5,
    min_block_density: float = 0.0,
    fuzzy_blast: bool = False,
    include_outgroup: bool = True,
    include_self_pairs: bool = True,
    karyotype_config: KaryotypeConfig | None = None,
) -> ObservableRunArtifacts:
    """Run ``coll -> multigenome (backbone) -> contiguous`` strictly on observable files.

    NEVER touches ``scenario_dir / "truth"``. Anonymizes all gene IDs to opaque
    ``<genome>_g000001`` labels before collinearity and reconstruction so no
    ancestral chromosome or gene-family names leak through identifiers.
    """
    scen = Path(scenario_dir)
    work = Path(work_dir)
    beds_dir = work / "beds"
    blast_dir = work / "blast"
    coll_dir = work / "coll"
    mg_dir = work / "multigenome"
    for d in (beds_dir, blast_dir, coll_dir, mg_dir):
        d.mkdir(parents=True, exist_ok=True)

    tree_path = scen / "tree.nwk"
    _assert_not_truth_path(tree_path)
    raw_tree_nwk = tree_path.read_text(encoding="utf-8").strip()
    ingroup_tree = TreeNode.from_newick(raw_tree_nwk).ensure_node_names()
    leaves = [n.name for n in ingroup_tree.iter_leaves()]

    outgroup_fasta = scen / "Outgroup.fasta"
    outgroup_gff = scen / "Outgroup.gff3"
    has_outgroup = bool(
        include_outgroup
        and outgroup_fasta.is_file()
        and outgroup_gff.is_file()
        and "Outgroup" not in leaves
    )
    genomes = list(leaves) + (["Outgroup"] if has_outgroup else [])

    if has_outgroup:
        panel_root = TreeNode(name="PanelRoot")
        panel_root.add_child(TreeNode(name="Outgroup", dist=0.5))
        ingroup_tree.dist = 0.2
        panel_root.add_child(ingroup_tree)
        panel_tree_nwk = panel_root.write_newick()
    else:
        panel_tree_nwk = ingroup_tree.write_newick()

    # Build anonymized observable BEDs & extract observed nucleotide sequences.
    # The raw-to-opaque ID map is stored ONLY for the downstream evaluator.
    opaque_to_raw: dict[str, dict[str, str]] = {}
    raw_to_opaque: dict[str, dict[str, str]] = {}
    seqs_by_genome: dict[str, dict[str, str]] = {}
    bed_paths: dict[str, Path] = {}

    for g in genomes:
        fa_p = scen / f"{g}.fasta"
        gff_p = scen / f"{g}.gff3"
        _assert_not_truth_path(fa_p)
        _assert_not_truth_path(gff_p)
        bed = bed_from_gff(gff_p)
        raw_seqs = gene_sequences(fa_p, gff_p)

        g_o2r: dict[str, str] = {}
        g_r2o: dict[str, str] = {}
        anon_rows: list[tuple[str, str, int, int, str, int]] = []
        for idx, row in enumerate(bed.itertuples(index=False), start=1):
            raw_gid = str(row.gene_id)
            opaque_gid = f"{g}_g{idx:06d}"
            g_o2r[opaque_gid] = raw_gid
            g_r2o[raw_gid] = opaque_gid
            anon_rows.append(
                (str(row.chr), opaque_gid, int(row.start), int(row.end), str(row.strand), int(row.order))
            )

        opaque_to_raw[g] = g_o2r
        raw_to_opaque[g] = g_r2o
        seqs_by_genome[g] = {
            g_r2o[raw_gid]: seq
            for raw_gid, seq in raw_seqs.items()
            if raw_gid in g_r2o
        }

        bed_out = beds_dir / f"{g}.bed"
        with open(bed_out, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["chr", "gene_id", "start", "end", "strand", "order"])
            for r in anon_rows:
                w.writerow(r)
        bed_paths[g] = bed_out

    bridge_path = work / "evaluator_gene_map.json"
    bridge_path.write_text(
        json.dumps(opaque_to_raw, indent=2, sort_keys=True),
        encoding="utf-8",
    )

    # All-vs-all (and optional self) observable sequence homology -> pancake coll
    sorted_genomes = sorted(genomes)
    pair_list: list[tuple[str, str]] = list(itertools.combinations(sorted_genomes, 2))
    if include_self_pairs:
        pair_list.extend((g, g) for g in sorted_genomes)

    coll_files: list[tuple[str, str, Path]] = []
    for g1, g2 in pair_list:
        if g1 == g2:
            hits = (
                homology_pairs_fuzzy(seqs_by_genome[g1], None)
                if fuzzy_blast
                else homology_pairs(seqs_by_genome[g1], None)
            )
            hits = [h for h in hits if h[0] != h[1]]
        else:
            hits = (
                homology_pairs_fuzzy(seqs_by_genome[g1], seqs_by_genome[g2])
                if fuzzy_blast
                else homology_pairs(seqs_by_genome[g1], seqs_by_genome[g2])
            )
        if not hits:
            continue
        blast_out = blast_dir / f"{g1}__{g2}.blast"
        write_blast_tsv(blast_out, hits)
        prefix = coll_dir / f"{g1}__{g2}"
        rc = cli_main(
            [
                "coll",
                "--bed",
                str(bed_paths[g1]),
                "--bed2",
                str(bed_paths[g2]),
                "--blast-file",
                str(blast_out),
                "--out-prefix",
                str(prefix),
            ]
        )
        if rc != 0:
            raise RuntimeError(f"pancake coll failed on pair {g1}__{g2} (rc={rc})")
        coll_path = Path(f"{prefix}.coll")
        if coll_path.is_file():
            coll_files.append((g1, g2, coll_path))

    # Run multigenome backbone + orthology_quota
    panel = Panel.from_records(
        {g: read_bed(p).to_dict(orient="records") for g, p in bed_paths.items()},
        bed_sources=bed_paths,
    )
    blocks = []
    self_anchored: dict[str, set[str]] = defaultdict(set)
    for g1, g2, cp in coll_files:
        pair_blocks = read_coll(cp, g1, g2, panel)
        blocks.extend(pair_blocks)
        if g1 == g2:
            for blk in pair_blocks:
                for anc in blk.anchors:
                    self_anchored[g1].add(anc.gene1[1])
                    self_anchored[g1].add(anc.gene2[1])

    # Observable-only self-synteny ploidy check (never reads truth/): a genome
    # whose self-collinearity covers >=50% of its genes gets quota 2 and
    # allow_copies=True so downstream contiguous reconstruction can detect WGD
    # blindly from copy-count doubling.
    obs_copies: dict[str, int] = {}
    for g in sorted_genomes:
        n_tot = sum(len(genes) for (gn, _), genes in panel.chromosomes.items() if gn == g)
        self_frac = len(self_anchored.get(g, ())) / max(1, n_tot)
        obs_copies[g] = 2 if self_frac >= 0.50 else 1
    has_obs_polyploid = any(v > 1 for v in obs_copies.values())

    mg_res = run_multigenome(
        panel,
        blocks,
        pair_list,
        min_block_anchors=min_block_anchors,
        min_block_density=min_block_density,
        block_filter="orthology_quota",
        genome_copies=obs_copies,
        allow_copies=has_obs_polyploid,
        copy_genomes=sorted_genomes if has_obs_polyploid else None,
        cut_rule="backbone",
        min_segment_columns=min_segment_columns,
        require_self=include_self_pairs,
        tree_newick=panel_tree_nwk,
        isolate_basal_outgroups=has_outgroup,
        outdir=mg_dir,
    )
    _ = mg_res

    cfg = karyotype_config or KaryotypeConfig(
        min_block_columns=min_block_columns,
        min_relative_block_columns=max(6, min_block_columns // 2),
        min_relative_locus_columns=max(4, min_segment_columns),
        min_established_locus_columns=max(5, min_block_columns // 3),
        clsb_merge=True,
        satellite_interleaving_filter=True,
        outgroup_recovery=False,
        block_atom_order="medoid",
    )

    kar_res = reconstruct_contiguous_karyotypes(
        mg_dir,
        tree_newick=panel_tree_nwk,
        bed_dir=beds_dir,
        spanning_coll_dir=coll_dir,
        config=cfg,
        include_intermediates=False,
    )

    return ObservableRunArtifacts(
        work_dir=work,
        multigenome_dir=mg_dir,
        beds_dir=beds_dir,
        coll_dir=coll_dir,
        panel_tree_newick=panel_tree_nwk,
        genomes=tuple(genomes),
        has_outgroup=has_outgroup,
        gene_bridge_path=bridge_path,
        result=kar_res,
    )


# ---------------------------------------------------------------------------
# 2. Evaluator-only truth readers and block-to-truth bridge
# ---------------------------------------------------------------------------


def _read_gff_ortholog_map(scenario_dir: Path, genomes: tuple[str, ...]) -> dict[tuple[str, str], str]:
    """Read evaluator-only ``(genome, raw_gff_gene_id) -> true_ortholog`` mapping."""
    out: dict[tuple[str, str], str] = {}
    for g in genomes:
        gff_p = scenario_dir / f"{g}.gff3"
        if not gff_p.is_file():
            continue
        with open(gff_p, encoding="utf-8") as fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 9 or parts[2] != "mRNA":
                    continue
                gid = None
                orth = None
                for attr in parts[8].split(";"):
                    attr = attr.strip()
                    if attr.startswith("ID="):
                        gid = attr[3:]
                    elif attr.startswith("ortholog="):
                        orth = attr[9:]
                if gid is not None:
                    out[(g, gid)] = orth or re.sub(r"_c\d+$", "", gid)
    return out


def _read_truth_node_karyotypes(truth_dir: Path) -> dict[str, dict[str, list[str]]]:
    """Read ``truth/karyotypes_nodes.tsv`` -> ``{node_id: {chr_id: [gene_name, ...]}}``.

    Strips structural markers (``^``, ``~``) and strand suffixes (``-``) to
    yield ordered 0-based true gene lists per chromosome per tree node.
    """
    nodes: dict[str, dict[str, list[str]]] = defaultdict(dict)
    path = truth_dir / "karyotypes_nodes.tsv"
    if not path.is_file():
        return {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            nid, cid, raw_genes = parts[0], parts[1], parts[2]
            genes: list[str] = []
            for tok in raw_genes.split(","):
                tok = tok.strip()
                if not tok or tok.startswith("^") or tok.startswith("~"):
                    continue
                if tok.endswith("-"):
                    tok = tok[:-1]
                genes.append(tok)
            nodes[nid][cid] = genes
    return dict(nodes)


@dataclass(frozen=True)
class _TruthEvent:
    parent: str
    child: str
    canonical_type: str
    chromosomes: tuple[str, ...]
    position_raw: str
    breakpoints: tuple[tuple[str, int], ...]  # (chr_id, gene_index) on parent/intermediate
    details: str


def _parse_truth_events(
    truth_dir: Path,
    tree_root: TreeNode,
    truth_nodes: dict[str, dict[str, list[str]]] | None = None,
) -> list[_TruthEvent]:
    """Read ``truth/events.tsv`` and normalize into canonical ingroup branch events."""
    path = truth_dir / "events.tsv"
    if not path.is_file():
        return []
    parent_of: dict[str, str] = {}
    for n in tree_root.traverse("preorder"):
        for ch in n.children:
            parent_of[ch.name] = n.name

    type_map = {
        "RCT": "RCT",
        "Inversion": "INV",
        "EEJ": "EEJ",
        "NCF": "NCF",
        "Fission": "Fission",
        "WGD": "WGD",
    }

    out: list[_TruthEvent] = []
    with open(path, encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            raw_type = str(row.get("event", "")).strip()
            canon = type_map.get(raw_type)
            if canon is None:
                continue
            pos_raw = str(row.get("position", "")).strip()
            details = str(row.get("details", "")).strip()
            if pos_raw == "Skipped" or details.startswith("Skipped"):
                continue
            child = str(row.get("node", "")).strip()
            parent = parent_of.get(child)
            if parent is None:
                continue
            if truth_nodes is not None and parent not in truth_nodes:
                continue
            chrs = tuple(c.strip() for c in str(row.get("chromosomes", "")).split(",") if c.strip())
            bps: list[tuple[str, int]] = []
            if canon == "RCT":
                for part in pos_raw.split("|"):
                    c_tok, sep, idx_tok = part.partition(":")
                    if sep and idx_tok.isdigit():
                        bps.append((c_tok.strip(), int(idx_tok)))
            elif canon == "INV" and chrs:
                m = re.match(r"^(\d+)-(\d+)$", pos_raw)
                if m:
                    bps.append((chrs[0], int(m.group(1))))
                    bps.append((chrs[0], int(m.group(2))))
            elif canon in ("NCF", "Fission"):
                c_tok, sep, idx_tok = pos_raw.partition(":")
                if sep and idx_tok.isdigit():
                    bps.append((c_tok.strip(), int(idx_tok)))
            out.append(
                _TruthEvent(
                    parent=parent,
                    child=child,
                    canonical_type=canon,
                    chromosomes=chrs,
                    position_raw=pos_raw,
                    breakpoints=tuple(bps),
                    details=details,
                )
            )
    return out


def _build_block_to_true_genes(
    artifacts: ObservableRunArtifacts,
    scenario_dir: Path,
) -> dict[str, set[str]]:
    """Map each reconstructed ``contiguous`` macro-block ID to its true root gene set."""
    opaque_to_raw: dict[str, dict[str, str]] = json.loads(
        artifacts.gene_bridge_path.read_text(encoding="utf-8")
    )
    gff_orth = _read_gff_ortholog_map(scenario_dir, artifacts.genomes)

    # Read atoms.tsv directly: each row records (atom_id, genome, genes [JSON list of opaque gene_ids]).
    atom_genes: dict[str, set[str]] = defaultdict(set)
    atoms_path = artifacts.multigenome_dir / "atoms.tsv"
    with open(atoms_path, encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            aid = str(row["atom_id"])
            g = str(row["genome"])
            g_map = opaque_to_raw.get(g, {})
            raw_genes_json = str(row.get("genes", "")).strip()
            if not raw_genes_json:
                continue
            try:
                gene_list = json.loads(raw_genes_json)
            except json.JSONDecodeError:
                gene_list = [tok.strip() for tok in raw_genes_json.split(",") if tok.strip()]
            for item in gene_list:
                if isinstance(item, (list, tuple)) and len(item) >= 2:
                    g_key, opaque_gid = str(item[0]), str(item[1])
                else:
                    g_key, opaque_gid = g, str(item)
                raw_gid = opaque_to_raw.get(g_key, g_map).get(opaque_gid)
                if raw_gid is None:
                    continue
                orth = gff_orth.get((g_key, raw_gid))
                if orth is not None:
                    atom_genes[aid].add(orth)

    # Map each ContiguousBlock (msu_id) -> union of true genes across its atom_ids
    block_genes: dict[str, set[str]] = {}
    for rec in artifacts.result.msus:
        bid = str(rec["msu_id"])
        gset: set[str] = set()
        for aid in rec.get("atom_ids", ()):
            gset.update(atom_genes.get(str(aid), ()))
        block_genes[bid] = gset
    return block_genes


# ---------------------------------------------------------------------------
# 3. Per-node CAR scoring and branch-event 1-to-1 matching
# ---------------------------------------------------------------------------


def _evaluate_node_karyotypes(
    result: MultigenomeKaryotypeResult,
    truth_nodes: dict[str, dict[str, list[str]]],
    block_true_genes: dict[str, set[str]],
) -> list[NodeKaryotypeScore]:
    scores: list[NodeKaryotypeScore] = []
    for nid, kn in sorted(result.nodes.items()):
        if kn.kind not in ("root", "internal") or nid not in truth_nodes:
            continue
        truth_karyo = truth_nodes[nid]
        # True chromosome lookup (handles single-copy and post-WGD multi-copy by
        # tracking gene -> list of chromosomes; for ARI, evaluate uniquely placed genes).
        gene_to_truth_chrs: dict[str, list[str]] = defaultdict(list)
        for cid, glist in truth_karyo.items():
            for gname in glist:
                gene_to_truth_chrs[gname].append(cid)

        unique_truth_genes = {
            gname: cids[0]
            for gname, cids in gene_to_truth_chrs.items()
            if len(cids) == 1
        }
        all_truth_gene_set = set(gene_to_truth_chrs)

        # Map each gene placed in reconstructed CARs -> CAR ID (if placed on >1 CAR
        # at a diploid node, pick dominant or count first unambiguous assignment)
        gene_to_pred_cars: dict[str, list[str]] = defaultdict(list)
        for cv in kn.chromosomes:
            for bid in cv.msu_order:
                for gname in block_true_genes.get(bid, ()):
                    if gname in all_truth_gene_set:
                        gene_to_pred_cars[gname].append(cv.chr_id)

        mapped_any = len(gene_to_pred_cars)
        cov = mapped_any / len(all_truth_gene_set) if all_truth_gene_set else 0.0

        # Evaluate partition quality on uniquely mapped genes (single-copy truth & pred)
        # For post-WGD nodes where truth chromosomes have 2 copies (cid_1, cid_2), collapse
        # sister WGD copies to their base protochromosome if unique_truth_genes is empty
        # so WGD internal nodes still receive a meaningful ancestral-group ARI!
        truth_labels: list[str] = []
        pred_labels: list[str] = []
        if unique_truth_genes:
            for gname in sorted(unique_truth_genes):
                pcars = gene_to_pred_cars.get(gname)
                if not pcars:
                    continue
                truth_labels.append(unique_truth_genes[gname])
                pred_labels.append(Counter(pcars).most_common(1)[0][0])
        else:
            # Post-WGD node: match each gene against its base chromosome family
            for gname in sorted(all_truth_gene_set):
                pcars = gene_to_pred_cars.get(gname)
                if not pcars:
                    continue
                base_cids = {re.sub(r"_[12]$", "", c) for c in gene_to_truth_chrs[gname]}
                if len(base_cids) == 1:
                    truth_labels.append(next(iter(base_cids)))
                    pred_labels.append(Counter(pcars).most_common(1)[0][0])

        if len(truth_labels) >= 2:
            ari = float(adjusted_rand_index(truth_labels, pred_labels))
            hom, comp = homogeneity_completeness(truth_labels, pred_labels)
            vmeas = (2.0 * hom * comp / (hom + comp)) if (hom + comp) > 0 else 0.0
            # Ref cohesion & CAR purity
            by_truth: dict[str, Counter[str]] = defaultdict(Counter)
            by_pred: dict[str, Counter[str]] = defaultdict(Counter)
            for tl, pl in zip(truth_labels, pred_labels):
                by_truth[tl][pl] += 1
                by_pred[pl][tl] += 1
            cohesion = sum(c.most_common(1)[0][1] for c in by_truth.values()) / len(truth_labels)
            purity = sum(c.most_common(1)[0][1] for c in by_pred.values()) / len(truth_labels)
        else:
            ari = hom = comp = vmeas = cohesion = purity = None

        scores.append(
            NodeKaryotypeScore(
                node_id=nid,
                true_n_chromosomes=len(truth_karyo),
                pred_n_cars=len(kn.chromosomes),
                n_car_delta=len(kn.chromosomes) - len(truth_karyo),
                true_n_genes=len(all_truth_gene_set),
                mapped_n_genes=mapped_any,
                gene_coverage=round(cov, 6),
                car_ari=round(ari, 6) if ari is not None else None,
                homogeneity=round(hom, 6) if hom is not None else None,
                completeness=round(comp, 6) if comp is not None else None,
                v_measure=round(vmeas, 6) if vmeas is not None else None,
                ref_cohesion=round(cohesion, 6) if cohesion is not None else None,
                car_purity=round(purity, 6) if purity is not None else None,
                n_ambiguous=kn.n_ambiguous,
            )
        )
    return scores


def _block_parent_intervals(
    block_true_genes: dict[str, set[str]],
    parent_truth_karyo: dict[str, list[str]],
) -> dict[str, list[tuple[str, int, int, int]]]:
    """Locate each macro-block on ``parent_truth_karyo``.

    Returns ``{block_id: [(chr_id, start_idx, end_idx, n_genes_hit), ...]}``
    sorted by descending ``n_genes_hit``.
    """
    gene_pos: dict[str, list[tuple[str, int]]] = defaultdict(list)
    for cid, glist in parent_truth_karyo.items():
        for idx, gname in enumerate(glist):
            gene_pos[gname].append((cid, idx))

    out: dict[str, list[tuple[str, int, int, int]]] = {}
    for bid, gset in block_true_genes.items():
        by_chr: dict[str, list[int]] = defaultdict(list)
        for gname in gset:
            for cid, idx in gene_pos.get(gname, ()):
                by_chr[cid].append(idx)
        spans = [
            (cid, min(idxs), max(idxs), len(idxs))
            for cid, idxs in by_chr.items()
            if idxs
        ]
        spans.sort(key=lambda t: (-t[3], t[0], t[1]))
        out[bid] = spans
    return out


def _base_chr_id(cid: str) -> str:
    """Strip simulator fission/WGD suffixes to trace chromosome lineage on a branch."""
    return re.sub(r"(\.[12]|_[12])+$", "", cid)


def _chr_overlap_ok(
    pred_chrs: set[str],
    truth_chrs: tuple[str, ...],
    *,
    require_all: bool = False,
) -> bool:
    if not truth_chrs:
        return True
    if not pred_chrs:
        return False
    pred_bases = {_base_chr_id(c) for c in pred_chrs}
    truth_bases = [_base_chr_id(c) for c in truth_chrs]
    if require_all:
        return all((tc in pred_chrs) or (tb in pred_bases) for tc, tb in zip(truth_chrs, truth_bases))
    return any((tc in pred_chrs) or (tb in pred_bases) for tc, tb in zip(truth_chrs, truth_bases))


@dataclass
class _PredEvent:
    parent: str
    child: str
    canonical_type: str
    blocks: set[str]
    chromosomes: set[str]
    predicted_breakpoints: list[tuple[str, float]]  # (chr_id, gene_index)


def _extract_predicted_events(
    result: MultigenomeKaryotypeResult,
    truth_nodes: dict[str, dict[str, list[str]]],
    block_true_genes: dict[str, set[str]],
) -> list[_PredEvent]:
    """Extract canonical predicted branch events and gene-space breakpoint loci."""
    out: list[_PredEvent] = []
    intervals_cache: dict[str, dict[str, list[tuple[str, int, int, int]]]] = {}

    def get_intervals(parent_nid: str) -> dict[str, list[tuple[str, int, int, int]]]:
        if parent_nid not in intervals_cache:
            pk = truth_nodes.get(parent_nid, {})
            intervals_cache[parent_nid] = _block_parent_intervals(block_true_genes, pk)
        return intervals_cache[parent_nid]

    def pair_breakpoints(
        pairs: list[list[str]],
        iv_map: dict[str, list[tuple[str, int, int, int]]],
    ) -> tuple[set[str], list[tuple[str, float]]]:
        chrs: set[str] = set()
        bps: list[tuple[str, float]] = []
        for pair in pairs:
            if len(pair) != 2:
                continue
            b1, b2 = str(pair[0]), str(pair[1])
            s1 = iv_map.get(b1, [])
            s2 = iv_map.get(b2, [])
            for c1, lo1, hi1, _ in s1[:2]:
                chrs.add(c1)
            for c2, lo2, hi2, _ in s2[:2]:
                chrs.add(c2)
            # Same-chromosome broken pair yields a precise gene-order cut coordinate!
            for c1, lo1, hi1, _ in s1[:2]:
                for c2, lo2, hi2, _ in s2[:2]:
                    if c1 == c2:
                        if hi1 <= lo2:
                            bps.append((c1, 0.5 * (hi1 + lo2 + 1)))
                        elif hi2 <= lo1:
                            bps.append((c1, 0.5 * (hi2 + lo1 + 1)))
                        else:
                            bps.append((c1, 0.5 * (lo1 + hi1 + lo2 + hi2) / 2.0))
        return chrs, bps

    kind_to_canon = {
        "rct": "RCT",
        "translocation_unbalanced": "RCT",
        "inversion_2break": "INV",
        "inversion_terminal": "INV",
        "inversion_satellite": "INV",
        "eej": "EEJ",
        "fusion": "EEJ",
        "ncf": "NCF",
        "fission": "Fission",
        "fission_intra_block": "Fission",
    }

    for br in result.branches:
        if br.parent not in truth_nodes:
            continue
        iv_map = get_intervals(br.parent)
        if br.has_wgd:
            out.append(
                _PredEvent(
                    parent=br.parent,
                    child=br.child,
                    canonical_type="WGD",
                    blocks=set(),
                    chromosomes=set(truth_nodes.get(br.parent, {}).keys()),
                    predicted_breakpoints=[],
                )
            )

        for ce in br.coupled_events:
            if ce.get("status") == "ambiguous":
                continue
            raw_kind = str(ce.get("kind", ""))
            canon = kind_to_canon.get(raw_kind)
            if canon is None:
                continue

            blks: set[str] = set()
            for key in ("broken", "gained"):
                for pair in ce.get(key, ()):
                    blks.update(str(b) for b in pair)
            for key in ("outer_blocks", "inner_blocks"):
                blks.update(str(b) for b in ce.get(key, ()))
            for key in ("block", "host_block", "satellite_block"):
                if ce.get(key):
                    blks.add(str(ce[key]))

            chrs: set[str] = set()
            bps: list[tuple[str, float]] = []
            c_b, bp_b = pair_breakpoints(ce.get("broken", []), iv_map)
            chrs.update(c_b)
            bps.extend(bp_b)
            c_g, bp_g = pair_breakpoints(ce.get("gained", []), iv_map)
            chrs.update(c_g)
            # Collect parent chromosomes for involved blocks (used when broken/gained
            # lists don't carry same-chromosome pairs, e.g. intra-block fission).
            for b in blks:
                for c, _lo, _hi, _ in iv_map.get(b, [])[:1]:
                    chrs.add(c)
            if not bps and bp_g:
                bps.extend(bp_g)

            out.append(
                _PredEvent(
                    parent=br.parent,
                    child=br.child,
                    canonical_type=canon,
                    blocks=blks,
                    chromosomes=chrs,
                    predicted_breakpoints=bps,
                )
            )
    return out


def _breakpoint_distance_genes(
    truth_ev: _TruthEvent,
    pred_ev: _PredEvent,
) -> float | None:
    """Mean minimum gene-order distance from truth breakpoint(s) to predicted breakpoints."""
    if not truth_ev.breakpoints or not pred_ev.predicted_breakpoints:
        return None
    dists: list[float] = []
    for tc, tidx in truth_ev.breakpoints:
        tb = _base_chr_id(tc)
        same_chr_preds = [
            abs(pidx - float(tidx))
            for pc, pidx in pred_ev.predicted_breakpoints
            if pc == tc or _base_chr_id(pc) == tb
        ]
        if same_chr_preds:
            dists.append(min(same_chr_preds))
    if not dists:
        return None
    return float(sum(dists) / len(dists))


def _evaluate_branch_events(
    truth_events: list[_TruthEvent],
    pred_events: list[_PredEvent],
    *,
    max_breakpoint_tolerance_genes: float | None = None,
) -> tuple[dict[str, EventTypeScore], list[float]]:
    """Strict 1-to-1 bipartite matching per canonical event type on exact branches."""
    scores: dict[str, EventTypeScore] = {}
    all_errors: list[float] = []

    for etype in CANONICAL_EVENT_TYPES:
        t_list = [e for e in truth_events if e.canonical_type == etype]
        p_list = [e for e in pred_events if e.canonical_type == etype]

        # Build candidate (truth_idx, pred_idx, distance_sort_key, bp_error) edges
        candidates: list[tuple[float, int, int, float | None]] = []
        for ti, tev in enumerate(t_list):
            for pi, pev in enumerate(p_list):
                if tev.parent != pev.parent or tev.child != pev.child:
                    continue
                if etype == "WGD":
                    candidates.append((0.0, ti, pi, None))
                    continue
                require_both = etype in ("EEJ", "NCF", "RCT")
                if not _chr_overlap_ok(pev.chromosomes, tev.chromosomes, require_all=require_both):
                    continue
                bp_err = _breakpoint_distance_genes(tev, pev)
                if (
                    max_breakpoint_tolerance_genes is not None
                    and bp_err is not None
                    and bp_err > max_breakpoint_tolerance_genes
                ):
                    continue
                sort_d = bp_err if bp_err is not None else 1e9
                candidates.append((sort_d, ti, pi, bp_err))

        # Greedy strict 1-to-1 matching by smallest breakpoint distance
        candidates.sort(key=lambda x: (x[0], x[1], x[2]))
        used_t: set[int] = set()
        used_p: set[int] = set()
        matched_errs: list[float] = []
        n_matched = 0
        for _, ti, pi, bp_err in candidates:
            if ti in used_t or pi in used_p:
                continue
            used_t.add(ti)
            used_p.add(pi)
            n_matched += 1
            if bp_err is not None:
                matched_errs.append(round(bp_err, 3))
                all_errors.append(round(bp_err, 3))

        prec = (n_matched / len(p_list)) if p_list else None
        rec = (n_matched / len(t_list)) if t_list else None
        if prec is not None and rec is not None and (prec + rec) > 0:
            f1 = 2.0 * prec * rec / (prec + rec)
        elif prec == 0.0 or rec == 0.0:
            f1 = 0.0
        else:
            f1 = None

        med_err = round(statistics.median(matched_errs), 3) if matched_errs else None
        p90_err = None
        if matched_errs:
            s_err = sorted(matched_errs)
            idx90 = min(len(s_err) - 1, math.ceil(0.9 * len(s_err)) - 1)
            p90_err = round(s_err[idx90], 3)
        max_err = round(max(matched_errs), 3) if matched_errs else None

        scores[etype] = EventTypeScore(
            event_type=etype,
            n_truth=len(t_list),
            n_predicted=len(p_list),
            n_matched=n_matched,
            precision=round(prec, 6) if prec is not None else None,
            recall=round(rec, 6) if rec is not None else None,
            f1=round(f1, 6) if f1 is not None else None,
            breakpoint_errors_genes=matched_errs,
            median_breakpoint_error_genes=med_err,
            p90_breakpoint_error_genes=p90_err,
            max_breakpoint_error_genes=max_err,
        )

    return scores, all_errors


def evaluate_contiguous_scenario(
    scenario_dir: str | Path,
    work_dir: str | Path,
    *,
    scenario_name: str = "sim",
    seed: int = 0,
    min_block_anchors: int = 5,
    min_block_columns: int = 20,
    min_segment_columns: int = 5,
    fuzzy_blast: bool = False,
    include_outgroup: bool = True,
    karyotype_config: KaryotypeConfig | None = None,
    max_breakpoint_tolerance_genes: float | None = None,
) -> ScenarioEvaluationReport:
    """Run the observable ``contiguous`` mainline and score against ``truth/``."""
    scen = Path(scenario_dir)
    artifacts = run_contiguous_observable_pipeline(
        scen,
        work_dir,
        min_block_anchors=min_block_anchors,
        min_block_columns=min_block_columns,
        min_segment_columns=min_segment_columns,
        fuzzy_blast=fuzzy_blast,
        include_outgroup=include_outgroup,
        karyotype_config=karyotype_config,
    )

    # Evaluator-only truth access starts here (Hard Rule #1).
    truth_dir = scen / "truth"
    truth_nodes = _read_truth_node_karyotypes(truth_dir)
    tree_root = TreeNode.from_newick(artifacts.panel_tree_newick).ensure_node_names()
    truth_events = _parse_truth_events(truth_dir, tree_root, truth_nodes=truth_nodes)
    block_true_genes = _build_block_to_true_genes(artifacts, scen)

    node_scores = _evaluate_node_karyotypes(
        artifacts.result, truth_nodes, block_true_genes
    )
    pred_events = _extract_predicted_events(
        artifacts.result, truth_nodes, block_true_genes
    )
    event_scores, all_errs = _evaluate_branch_events(
        truth_events,
        pred_events,
        max_breakpoint_tolerance_genes=max_breakpoint_tolerance_genes,
    )

    aris = [ns.car_ari for ns in node_scores if ns.car_ari is not None]
    vms = [ns.v_measure for ns in node_scores if ns.v_measure is not None]
    cohs = [ns.ref_cohesion for ns in node_scores if ns.ref_cohesion is not None]
    covs = [ns.gene_coverage for ns in node_scores]

    tot_t = sum(es.n_truth for es in event_scores.values())
    tot_p = sum(es.n_predicted for es in event_scores.values())
    tot_m = sum(es.n_matched for es in event_scores.values())
    micro_p = (tot_m / tot_p) if tot_p > 0 else None
    micro_r = (tot_m / tot_t) if tot_t > 0 else None
    if micro_p is not None and micro_r is not None and (micro_p + micro_r) > 0:
        micro_f1 = 2.0 * micro_p * micro_r / (micro_p + micro_r)
    elif micro_p == 0.0 or micro_r == 0.0:
        micro_f1 = 0.0
    else:
        micro_f1 = None

    return ScenarioEvaluationReport(
        scenario_name=scenario_name,
        seed=seed,
        panel_genomes=list(artifacts.genomes),
        has_outgroup=artifacts.has_outgroup,
        node_scores=node_scores,
        mean_node_ari=round(statistics.mean(aris), 6) if aris else None,
        mean_node_v_measure=round(statistics.mean(vms), 6) if vms else None,
        mean_node_cohesion=round(statistics.mean(cohs), 6) if cohs else None,
        mean_node_coverage=round(statistics.mean(covs), 6) if covs else None,
        event_scores=event_scores,
        micro_event_precision=round(micro_p, 6) if micro_p is not None else None,
        micro_event_recall=round(micro_r, 6) if micro_r is not None else None,
        micro_event_f1=round(micro_f1, 6) if micro_f1 is not None else None,
        all_breakpoint_errors_genes=all_errs,
        median_breakpoint_error_genes=round(statistics.median(all_errs), 3) if all_errs else None,
        n_ambiguous_branches=len(artifacts.result.nodes_result.ambiguous_branches),
        n_adjacency_conflicts=len(artifacts.result.nodes_result.adjacency_conflicts),
    )


# ---------------------------------------------------------------------------
# 4. Hard Rule #7 quantitative verification: unidentifiable mirror-polarity ties
# ---------------------------------------------------------------------------


def evaluate_symmetric_tie_honesty(
    work_root: str | Path,
    *,
    seed: int = 101,
    genes_per_chr: int = 40,
) -> SymmetricTieHonestyReport:
    """Quantitatively verify Hard Rule #7 on unidentifiable mirror-polarity ties.

    Constructs a symmetric 4-leaf ingroup tree ``((L1,L2)CladeA,(R1,R2)CladeB)Root;``
    with 4 ancestral protochromosomes (``A, B, C, D``):

    * ``CladeA`` carries chromosomes ``[A+B, C, D]`` (two-chromosome join ``A~B``);
    * ``CladeB`` carries chromosomes ``[A, B, C+D]`` (two-chromosome join ``C~D``).

    Without an outgroup, BOTH joins (``A~B`` and ``C~D``) are information-theoretically
    unidentifiable (fusion on one clade vs fission on the opposite clade are exact
    mirror-symmetric parsimony ties at ``Root``). Under Hard Rule #7:

    1. Without an outgroup, NEITHER join may be forcibly resolved as a guessed
       fusion/fission — both must stay ``ambiguous`` (`n_forced_guesses == 0`,
       `tie_honesty_rate == 1.0`).
    2. When an outgroup carrying ``[A, B, C, D]`` (4 separate chromosomes) is
       added, BOTH joins become unambiguously polarized as derived EEJ fusions
       (``A~B`` on ``Root -> CladeA`` and ``C~D`` on ``Root -> CladeB``).
    """
    import random

    base = Path(work_root)
    rng = random.Random(seed)
    seq_cfg = SequenceConfig(
        gene_len_mean=180,
        gene_len_sd=20,
        gene_len_min=120,
        spacer_mean=40,
        spacer_sd=5,
        telomere_repeats=10,
        its_repeats=6,
        cen_repeats=10,
    )

    proto = {
        fam: [(f"{fam}{i + 1}", "+") for i in range(genes_per_chr)]
        for fam in ("A", "B", "C", "D")
    }
    gene_seqs = generate_gene_sequences(proto, seq_cfg, rng)

    karyo_clade_a = {
        "chr1": proto["A"] + proto["B"],
        "chr2": list(proto["C"]),
        "chr3": list(proto["D"]),
    }
    karyo_clade_b = {
        "chr1": list(proto["A"]),
        "chr2": list(proto["B"]),
        "chr3": proto["C"] + proto["D"],
    }
    karyo_outgroup = {
        "chr1": list(proto["A"]),
        "chr2": list(proto["B"]),
        "chr3": list(proto["C"]),
        "chr4": list(proto["D"]),
    }

    # --- Case 1: Unrooted symmetric tie (NO outgroup) ---
    scen_unrooted = base / "tie_unrooted_scen"
    scen_unrooted.mkdir(parents=True, exist_ok=True)
    t_unrooted = TreeNode.from_newick("((L1:0.1,L2:0.1)CladeA:0.1,(R1:0.1,R2:0.1)CladeB:0.1)Root;")
    write_tree(scen_unrooted / "tree.nwk", t_unrooted)
    for sp, k in (("L1", karyo_clade_a), ("L2", karyo_clade_a), ("R1", karyo_clade_b), ("R2", karyo_clade_b)):
        g = realize_genome(sp, k, gene_seqs, seq_cfg, rng)
        write_fasta(scen_unrooted / f"{sp}.fasta", g.sequences)
        write_gff3(scen_unrooted / f"{sp}.gff3", g)

    art_unrooted = run_contiguous_observable_pipeline(
        scen_unrooted,
        base / "tie_unrooted_work",
        min_block_anchors=5,
        min_block_columns=15,
        min_segment_columns=5,
        include_outgroup=False,
    )
    amb_records = list(art_unrooted.result.nodes_result.ambiguous_branches)
    # Count distinct ambiguous directed adjacency characters at Root's children
    amb_chars = {
        str(rec.get("character", ""))
        for rec in amb_records
        if rec.get("parent") == "Root"
    }
    # Check if any unidentifiable fusion/fission/eej was forcibly committed at Root -> CladeA/CladeB
    unrooted_root_events: list[dict[str, Any]] = []
    for br in art_unrooted.result.branches:
        if br.parent != "Root":
            continue
        for ce in br.coupled_events:
            if ce.get("status") != "ambiguous" and ce.get("kind") in ("eej", "fusion", "fission", "rct", "ncf"):
                unrooted_root_events.append({"parent": br.parent, "child": br.child, **ce})

    n_tested = 2
    # Each unidentifiable join (A~B and C~D) is honest iff it is marked ambiguous
    # AND no forced non-ambiguous fusion/fission was emitted for it.
    n_ambig = min(n_tested, len(amb_chars))
    n_forced = len(unrooted_root_events)
    honesty_rate = (n_ambig / n_tested) if n_forced == 0 else max(0.0, (n_ambig - n_forced) / n_tested)

    # --- Case 2: Same ingroup WITH basal outgroup carrying [A, B, C, D] ---
    scen_pol = base / "tie_polarized_scen"
    scen_pol.mkdir(parents=True, exist_ok=True)
    write_tree(scen_pol / "tree.nwk", t_unrooted)
    for sp, k in (
        ("L1", karyo_clade_a),
        ("L2", karyo_clade_a),
        ("R1", karyo_clade_b),
        ("R2", karyo_clade_b),
        ("Outgroup", karyo_outgroup),
    ):
        g = realize_genome(sp, k, gene_seqs, seq_cfg, rng)
        write_fasta(scen_pol / f"{sp}.fasta", g.sequences)
        write_gff3(scen_pol / f"{sp}.gff3", g)

    art_pol = run_contiguous_observable_pipeline(
        scen_pol,
        base / "tie_polarized_work",
        min_block_anchors=5,
        min_block_columns=15,
        min_segment_columns=5,
        include_outgroup=True,
    )
    pol_events: list[dict[str, Any]] = []
    for br in art_pol.result.branches:
        if br.parent == "Root" and br.child in ("CladeA", "CladeB"):
            for ce in br.coupled_events:
                if ce.get("status") != "ambiguous":
                    pol_events.append({"parent": br.parent, "child": br.child, **ce})
    pol_ambig_root = [
        rec for rec in art_pol.result.nodes_result.ambiguous_branches
        if rec.get("parent") == "Root"
    ]
    pol_children_with_eej = {
        ev["child"] for ev in pol_events if ev.get("kind") in ("eej", "fusion")
    }
    polarized_ok = (len(pol_ambig_root) == 0) and (pol_children_with_eej == {"CladeA", "CladeB"})

    return SymmetricTieHonestyReport(
        n_unidentifiable_ties_tested=n_tested,
        n_honestly_ambiguous=n_ambig,
        n_forced_guesses=n_forced,
        tie_honesty_rate=round(honesty_rate, 6),
        polarized_with_outgroup_resolved=polarized_ok,
        polarized_with_outgroup_events=pol_events,
        unrooted_ambiguous_records=amb_records,
        unrooted_branch_events=unrooted_root_events,
    )


def run_benchmark_suite(
    out_dir: str | Path,
    *,
    seeds: tuple[int, ...] = (11, 29, 47),
    held_out_seeds: tuple[int, ...] = (103, 211),
) -> dict[str, Any]:
    """Run multi-scenario, multi-seed (train + held-out) closed-loop evaluation.

    Scenarios:
    1. ``baseline_rearrangements``: diploid 5-species (+ outgroup) with RCT, INV, EEJ, NCF, Fission
    2. ``wgd_polyploidy``: lineage-specific WGD + post-WGD rearrangements
    3. ``draft_and_dropout``: 10% gene annotation loss + scaffold fragmentation + 2% sequence divergence
    4. ``symmetric_tie_honesty``: Hard Rule #7 unidentifiable mirror-polarity test
    """
    root = Path(out_dir)
    root.mkdir(parents=True, exist_ok=True)
    seq_cfg = SequenceConfig(
        gene_len_mean=180,
        gene_len_sd=20,
        gene_len_min=120,
        spacer_mean=50,
        spacer_sd=10,
        telomere_repeats=12,
        its_repeats=8,
        cen_repeats=12,
    )
    all_seeds = [(s, "dev") for s in seeds] + [(s, "held_out") for s in held_out_seeds]
    scenario_specs: list[tuple[str, EvolutionConfig, ObservationConfig, bool]] = [
        (
            "baseline_rearrangements",
            EvolutionConfig(
                num_species=4,
                num_ancestor_chromosomes=4,
                min_genes_per_chr=75,
                max_genes_per_chr=95,
                inversion_prob=0.55,
                rct_prob=0.35,
                ncf_prob=0.25,
                eej_prob=0.35,
                fission_prob=0.20,
                wgd_probability=0.0,
                outgroup=True,
                outgroup_event_rounds=2,
            ),
            ObservationConfig(),
            False,
        ),
        (
            "wgd_polyploidy",
            EvolutionConfig(
                num_species=4,
                num_ancestor_chromosomes=4,
                min_genes_per_chr=75,
                max_genes_per_chr=95,
                inversion_prob=0.40,
                rct_prob=0.25,
                ncf_prob=0.15,
                eej_prob=0.25,
                fission_prob=0.10,
                wgd_probability=0.0,
                force_wgd_nodes=["Sp1"],
                enable_pre_wgd_nodes=False,
                outgroup=True,
                outgroup_event_rounds=2,
            ),
            ObservationConfig(),
            False,
        ),
        (
            "draft_and_dropout",
            EvolutionConfig(
                num_species=4,
                num_ancestor_chromosomes=4,
                min_genes_per_chr=80,
                max_genes_per_chr=100,
                inversion_prob=0.45,
                rct_prob=0.30,
                ncf_prob=0.20,
                eej_prob=0.30,
                fission_prob=0.15,
                wgd_probability=0.0,
                outgroup=True,
                outgroup_event_rounds=2,
            ),
            ObservationConfig(
                divergence_rate=0.02,
                gene_missing_rate=0.10,
                fragment_breaks_per_mbp=8.0,
            ),
            True,
        ),
    ]

    runs: list[dict[str, Any]] = []
    for name, evo_cfg, obs_cfg, fuzzy in scenario_specs:
        for seed, split in all_seeds:
            scen_dir = root / f"{name}_seed{seed}" / "scenario"
            work_dir = root / f"{name}_seed{seed}" / "work"
            run_scenario(evo_cfg, seq_cfg, seed=seed, out_dir=scen_dir, obs_cfg=obs_cfg, sun_compat=False)
            rep = evaluate_contiguous_scenario(
                scen_dir,
                work_dir,
                scenario_name=name,
                seed=seed,
                min_block_anchors=5,
                min_block_columns=15,
                min_segment_columns=5,
                fuzzy_blast=fuzzy,
                include_outgroup=True,
            )
            row = rep.to_dict()
            row["split"] = split
            runs.append(row)

    tie_report = evaluate_symmetric_tie_honesty(root / "symmetric_tie_honesty", seed=101)
    summary: dict[str, Any] = {
        "scenarios": {},
        "symmetric_tie_honesty": tie_report.to_dict(),
        "runs": runs,
    }
    for name, _, _, _ in scenario_specs:
        for split in ("all", "dev", "held_out"):
            sub = [r for r in runs if r["scenario_name"] == name and (split == "all" or r["split"] == split)]
            aris = [r["mean_node_ari"] for r in sub if r["mean_node_ari"] is not None]
            vms = [r["mean_node_v_measure"] for r in sub if r["mean_node_v_measure"] is not None]
            cohs = [r["mean_node_cohesion"] for r in sub if r["mean_node_cohesion"] is not None]
            covs = [r["mean_node_coverage"] for r in sub if r["mean_node_coverage"] is not None]
            per_type: dict[str, dict[str, Any]] = {}
            for etype in CANONICAL_EVENT_TYPES:
                nt = sum(r["event_scores"][etype]["n_truth"] for r in sub)
                np_ = sum(r["event_scores"][etype]["n_predicted"] for r in sub)
                nm = sum(r["event_scores"][etype]["n_matched"] for r in sub)
                errs = [
                    e
                    for r in sub
                    for e in r["event_scores"][etype]["breakpoint_errors_genes"]
                ]
                prec = (nm / np_) if np_ > 0 else None
                rec = (nm / nt) if nt > 0 else None
                f1 = (
                    2.0 * prec * rec / (prec + rec)
                    if (prec is not None and rec is not None and (prec + rec) > 0)
                    else (0.0 if (prec == 0.0 or rec == 0.0) else None)
                )
                per_type[etype] = {
                    "n_truth": nt,
                    "n_predicted": np_,
                    "n_matched": nm,
                    "precision": round(prec, 4) if prec is not None else None,
                    "recall": round(rec, 4) if rec is not None else None,
                    "f1": round(f1, 4) if f1 is not None else None,
                    "median_bp_err_genes": round(statistics.median(errs), 2) if errs else None,
                }
            summary["scenarios"].setdefault(name, {})[split] = {
                "n_seeds": len(sub),
                "mean_node_ari": round(statistics.mean(aris), 4) if aris else None,
                "mean_node_v_measure": round(statistics.mean(vms), 4) if vms else None,
                "mean_node_cohesion": round(statistics.mean(cohs), 4) if cohs else None,
                "mean_node_coverage": round(statistics.mean(covs), 4) if covs else None,
                "events": per_type,
            }
    return summary


__all__ = [
    "CANONICAL_EVENT_TYPES",
    "EventTypeScore",
    "NodeKaryotypeScore",
    "ObservableRunArtifacts",
    "ScenarioEvaluationReport",
    "SymmetricTieHonestyReport",
    "evaluate_contiguous_scenario",
    "evaluate_symmetric_tie_honesty",
    "run_benchmark_suite",
    "run_contiguous_observable_pipeline",
]
