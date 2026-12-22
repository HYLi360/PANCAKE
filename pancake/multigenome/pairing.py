#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Deterministic sparse and full pairwise-comparison planning (ARCHITECTURE §2.0, §2.4).

Avoids quadratic ``O(N^2)`` pairwise collinearity plans on medium/large panels
with principled, low-diameter (``Diam <= 2–3``), triangle-preserving sparse
graphs that protect ``-fd`` stem-outgroup spanning coverage across independent
reference clades.

Supported strategies:

* ``full``: all canonical pairs ``A <= B`` (with optional pruning of diploid
  self-pairs and/or scaffold×scaffold pairs).
* ``no_scaff_noself``: drops diploid self-pairs (while retaining self-pairs for
  polyploid/WGD genomes with ``copies > 1``) and scaffold×scaffold pairs.
* ``clade_hub``: tree-guided clade-hub clique ``K_h`` + universal
  highest-contiguity chromosome-level anchor ``H0`` + explicit stem-outgroup ×
  major-clade spanning edges + scaffold genomes attached strictly to nearest
  chromosome-level relatives (``Diam <= 2`` with ``H0``, ``Diam <= 3`` without).
* ``tree_free_hub_knn``: two-stage tree-free planner.
  - Stage 1 (:func:`plan_pairs`): 1-hub screen aligning the highest-contiguity
    chromosome-level genome ``H0`` against all ``N - 1`` other genomes.
  - Stage 2 (:func:`plan_tree_free_stage2`): computes synteny-Jaccard distances
    from the Stage-1 ``.coll`` files projected onto ``H0`` (zero extra BLAST),
    selects ``h`` farthest-point chromosome-level landmarks into a clique
    ``K_h``, and connects every genome to its ``k`` nearest chromosome-level
    relatives (``Diam <= 2``).
* ``auto``: selects ``no_scaff_noself`` for ``N <= 12``; for ``N > 12``,
  selects ``clade_hub`` when a species tree is provided and
  ``tree_free_hub_knn`` otherwise.
"""

from __future__ import annotations

import csv
import itertools
import json
import math
from collections import Counter, defaultdict, deque
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Mapping

from pancake.multigenome.assembly_qc import (
    detect_panel_scaffold_genomes,
    is_single_genome_scaffold,
    seq_l95,
)
from pancake.sim.tree import TreeNode

SCAFFOLD_SEQ_THRESHOLD = 60
VALID_STRATEGIES = (
    "auto",
    "full",
    "no_scaff_noself",
    "clade_hub",
    "tree_free_hub_knn",
)


def canonical_pair(a: str, b: str) -> tuple[str, str]:
    """Return canonical unordered pair ``(min, max)`` using literal text order."""
    a_str, b_str = str(a), str(b)
    return (a_str, b_str) if a_str <= b_str else (b_str, a_str)


@dataclass(frozen=True)
class GenomeSummary:
    """Observable BED-level assembly contiguity summary for one genome."""

    label: str
    n_seqs: int
    n_genes: int
    top40_gene_frac: float
    gene_n50: int
    is_scaffold: bool
    copies: int = 1
    bed_path: str | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.label, str) or not self.label:
            raise ValueError(f"genome label must be a non-empty string, got {self.label!r}")
        if self.n_seqs < 0 or self.n_genes < 0 or self.gene_n50 < 0:
            raise ValueError(f"counts must be non-negative for genome {self.label!r}")
        if not 0.0 <= self.top40_gene_frac <= 1.0:
            raise ValueError(
                f"top40_gene_frac must be in [0, 1] for genome {self.label!r}, "
                f"got {self.top40_gene_frac}"
            )
        if self.copies < 1:
            raise ValueError(f"copies must be >= 1 for genome {self.label!r}, got {self.copies}")

    @property
    def is_polyploid(self) -> bool:
        """True when declared ploidy/copy multiplicity exceeds diploid (copies > 1)."""
        return self.copies > 1

    @property
    def contiguity_rank(self) -> tuple[int, float, int, int, str]:
        """Deterministic sort key where smaller values indicate higher contiguity."""
        return (
            1 if self.is_scaffold else 0,
            -round(self.top40_gene_frac, 4),
            self.n_seqs,
            -self.n_genes,
            self.label,
        )

    def to_dict(self) -> dict[str, object]:
        return {
            "label": self.label,
            "n_seqs": self.n_seqs,
            "n_genes": self.n_genes,
            "top40_gene_frac": round(self.top40_gene_frac, 6),
            "gene_n50": self.gene_n50,
            "is_scaffold": self.is_scaffold,
            "copies": self.copies,
            "bed_path": self.bed_path,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, object]) -> "GenomeSummary":
        return cls(
            label=str(data["label"]),
            n_seqs=int(data["n_seqs"]),
            n_genes=int(data["n_genes"]),
            top40_gene_frac=float(data["top40_gene_frac"]),
            gene_n50=int(data["gene_n50"]),
            is_scaffold=bool(data["is_scaffold"]),
            copies=int(data.get("copies", 1)),
            bed_path=(str(data["bed_path"]) if data.get("bed_path") is not None else None),
        )


def summarize_bed(
    label: str,
    bed_path: str | Path,
    *,
    scaffold_seq_threshold: int = SCAFFOLD_SEQ_THRESHOLD,
    copies: int = 1,
    is_scaffold: bool | None = None,
) -> GenomeSummary:
    """Compute a :class:`GenomeSummary` from a simplified-GFF BED file.

    Uses :func:`pancake.coll.io.read_bed` so numeric or sentinel chromosome and
    gene labels (``1``, ``01``, ``NA``) remain literal strings (Rule #8).
    """
    if scaffold_seq_threshold < 1:
        raise ValueError(f"scaffold_seq_threshold must be >= 1, got {scaffold_seq_threshold}")
    from pancake.coll.io import read_bed

    path = Path(bed_path)
    frame = read_bed(path)
    if "chr" not in frame.columns:
        raise ValueError(f"BED file {path} is missing required 'chr' column")
    seq_counts = Counter(frame["chr"].tolist())
    counts = sorted(seq_counts.values(), reverse=True)
    n_genes = sum(counts)
    n_seqs = len(counts)
    top40 = (sum(counts[:40]) / n_genes) if n_genes else 0.0
    cum = 0
    gene_n50 = 0
    half = n_genes / 2.0
    for count in counts:
        cum += count
        if cum >= half:
            gene_n50 = count
            break
    scaff_flag = (
        is_single_genome_scaffold(seq_counts, l95_threshold=scaffold_seq_threshold)
        if is_scaffold is None
        else bool(is_scaffold)
    )
    return GenomeSummary(
        label=str(label),
        n_seqs=n_seqs,
        n_genes=n_genes,
        top40_gene_frac=top40,
        gene_n50=gene_n50,
        is_scaffold=scaff_flag,
        copies=int(copies),
        bed_path=str(path),
    )


def summarize_beds(
    beds: Mapping[str, str | Path],
    *,
    genome_copies: Mapping[str, int] | None = None,
    scaffold_genomes: Iterable[str] | None = None,
    scaffold_seq_threshold: int = SCAFFOLD_SEQ_THRESHOLD,
    tree_newick: str | None = None,
    panel_scaffold_detect: bool = False,
) -> dict[str, GenomeSummary]:
    """Summarize a mapping of ``{genome_label: bed_path}`` deterministically.

    When ``scaffold_genomes`` is ``None`` and ``panel_scaffold_detect=True``,
    additionally applies the unified panel-level contiguity detector
    (:func:`pancake.multigenome.assembly_qc.detect_panel_scaffold_genomes`)
    over diploid BED gene counts so pairing and ancestral reconstruction agree
    on moderate-N50 draft assemblies.
    """
    from pancake.coll.io import read_bed

    scaff_override = set(scaffold_genomes) if scaffold_genomes is not None else None
    copies_map = {str(k): int(v) for k, v in (genome_copies or {}).items()}
    out: dict[str, GenomeSummary] = {}
    seq_counts_by_g: dict[str, Counter[str]] = {}
    for label in sorted(beds):
        label_str = str(label)
        flag = (label_str in scaff_override) if scaff_override is not None else None
        out[label_str] = summarize_bed(
            label_str,
            beds[label],
            scaffold_seq_threshold=scaffold_seq_threshold,
            copies=copies_map.get(label_str, 1),
            is_scaffold=flag,
        )
        if panel_scaffold_detect and scaff_override is None:
            frame = read_bed(Path(beds[label]))
            seq_counts_by_g[label_str] = Counter(frame["chr"].tolist())
    if panel_scaffold_detect and scaff_override is None and len(out) >= 3:
        tree_root = (
            _parse_tree_for_panel(tree_newick, set(out))
            if tree_newick is not None
            else None
        )
        cand_diploids = [g for g, st in out.items() if not st.is_polyploid]
        panel_flagged, _ = detect_panel_scaffold_genomes(
            cand_diploids, seq_counts_by_g, tree_root=tree_root
        )
        for g in panel_flagged:
            st = out[g]
            if not st.is_scaffold:
                out[g] = GenomeSummary(
                    label=st.label,
                    n_seqs=st.n_seqs,
                    n_genes=st.n_genes,
                    top40_gene_frac=st.top40_gene_frac,
                    gene_n50=st.gene_n50,
                    is_scaffold=True,
                    copies=st.copies,
                    bed_path=st.bed_path,
                )
    return out


def _coerce_summaries(
    summaries: Mapping[str, GenomeSummary] | Iterable[GenomeSummary],
    genome_copies: Mapping[str, int] | None = None,
) -> dict[str, GenomeSummary]:
    if isinstance(summaries, Mapping):
        raw = {str(k): v for k, v in summaries.items()}
    else:
        raw = {}
        for item in summaries:
            if item.label in raw:
                raise ValueError(f"duplicate genome summary for {item.label!r}")
            raw[item.label] = item
    if not raw:
        raise ValueError("at least one genome summary is required")
    for k, item in raw.items():
        if k != item.label:
            raise ValueError(f"summary key {k!r} does not match summary.label {item.label!r}")
    if genome_copies:
        unknown = set(map(str, genome_copies)) - set(raw)
        if unknown:
            raise ValueError(f"genome_copies contains unknown genomes: {sorted(unknown)}")
        updated: dict[str, GenomeSummary] = {}
        for label, item in raw.items():
            if label in genome_copies:
                updated[label] = GenomeSummary(
                    label=item.label,
                    n_seqs=item.n_seqs,
                    n_genes=item.n_genes,
                    top40_gene_frac=item.top40_gene_frac,
                    gene_n50=item.gene_n50,
                    is_scaffold=item.is_scaffold,
                    copies=int(genome_copies[label]),
                    bed_path=item.bed_path,
                )
            else:
                updated[label] = item
        return updated
    return dict(sorted(raw.items()))


# ---------------------------------------------------------------------------
# Pure-tree helpers (mirroring pancake.ancestral.{outgroup,contiguous} logic
# without introducing a multigenome -> ancestral circular import)
# ---------------------------------------------------------------------------


def _parse_tree_for_panel(tree_newick: str, genomes: set[str]) -> TreeNode:
    root = TreeNode.from_newick(tree_newick).ensure_node_names()
    leaves = {node.name for node in root.traverse("preorder") if node.is_leaf() and node.name}
    missing = sorted(genomes - leaves)
    if missing:
        raise ValueError(f"species tree is missing panel genomes: {missing}")
    return root


def _basal_outgroup_leaves(tree: TreeNode, genomes: set[str]) -> list[str]:
    root_children = tree.children
    if len(root_children) < 2:
        return []
    ch_leaves = [
        (c, [n.name for n in c.traverse("preorder") if n.is_leaf() and n.name in genomes])
        for c in root_children
    ]
    ch_leaves = [(c, lvs) for c, lvs in ch_leaves if lvs]
    if len(ch_leaves) < 2:
        return []
    total_obs = sum(len(lvs) for _, lvs in ch_leaves)
    direct = [(c, lvs) for c, lvs in ch_leaves if c.is_leaf()]
    if len(direct) == 1:
        cand = direct[0][1]
        return cand if total_obs - len(cand) >= 2 else []
    if len(direct) > 1:
        return []
    clades = sorted(ch_leaves, key=lambda item: (len(item[1]), item[0].name))
    small = clades[0][1]
    second = clades[1][1]
    if total_obs - len(small) < 2:
        return []
    if len(small) <= 2 and len(small) < len(second):
        return small
    if (
        len(small) >= 3
        and len(second) >= 3 * len(small)
        and len(small) <= max(4, total_obs // 4)
    ):
        return small
    return []


def _stem_outgroup_sisters(
    tree: TreeNode,
    genomes: set[str],
    *,
    outgroups: Iterable[str] | None = None,
) -> dict[str, set[str]]:
    """Map each basal stem outgroup leaf to the sister-clade leaves it arbitrates."""
    if outgroups is not None:
        explicit = sorted({str(g) for g in outgroups if str(g)})
        unknown = sorted(set(explicit) - set(genomes))
        if unknown:
            raise ValueError(f"explicit outgroup(s) absent from panel: {unknown}")
        if not explicit:
            return {}
        sister = genomes - set(explicit)
        return {og: set(sister) for og in explicit}
    stem: dict[str, set[str]] = {}
    node = tree
    while True:
        ch_leaves = [
            (ch, [n.name for n in ch.traverse("preorder") if n.is_leaf() and n.name in genomes])
            for ch in node.children
        ]
        ch_leaves = [(ch, lvs) for ch, lvs in ch_leaves if lvs]
        if len(ch_leaves) != 2:
            break
        (c_small, l_small), (c_big, l_big) = sorted(
            ch_leaves, key=lambda item: (len(item[1]), item[0].name)
        )
        small_is_asym_stem = (
            (len(l_small) <= 2 and len(l_big) >= 4 and len(l_big) >= 2 * len(l_small))
            or (
                len(l_small) >= 3
                and len(l_big) >= 3 * len(l_small)
                and len(l_small) <= max(4, (len(l_small) + len(l_big)) // 4)
            )
        )
        if small_is_asym_stem:
            for og in l_small:
                stem[og] = set(l_big)
            node = c_big
            continue
        if not stem and len(l_small) <= 2 and len(l_small) < len(l_big) and len(l_big) >= 2:
            for og in l_small:
                stem[og] = set(l_big)
        break
    if not stem:
        basal = _basal_outgroup_leaves(tree, genomes)
        if basal:
            sister = genomes - set(basal)
            for og in basal:
                stem[og] = set(sister)
    return stem


def _ref_clade_map(tree_root: TreeNode, ref_genomes: list[str]) -> dict[str, str]:
    """Partition reference genomes into their major clades under the ingroup MRCA."""
    ref_set = set(ref_genomes)
    if not ref_set:
        return {}
    cur = tree_root
    while True:
        moved = False
        for ch in cur.children:
            ch_leaves = {n.name for n in ch.traverse("preorder") if n.is_leaf()}
            if ref_set <= ch_leaves:
                cur = ch
                moved = True
                break
        if not moved:
            break

    clade_of: dict[str, str] = {}
    queue: deque[TreeNode] = deque([cur])
    while queue:
        node = queue.popleft()
        ch_refs = [
            (ch, [n.name for n in ch.traverse("preorder") if n.is_leaf() and n.name in ref_set])
            for ch in node.children
        ]
        ch_refs = [(ch, lvs) for ch, lvs in ch_refs if lvs]
        if len(ch_refs) < 2:
            for ch, lvs in ch_refs:
                for g in lvs:
                    clade_of[g] = ch.name
            continue
        multi = [(ch, lvs) for ch, lvs in ch_refs if len(lvs) >= 2]
        if len(multi) == 1 and len(multi[0][1]) >= 4:
            big_ch, _ = multi[0]
            for ch, lvs in ch_refs:
                if ch is not big_ch:
                    for g in lvs:
                        clade_of[g] = ch.name
            queue.append(big_ch)
            continue
        for ch, lvs in ch_refs:
            if len(lvs) * 2 > len(ref_genomes):
                sub_multi = [
                    sc
                    for sc in ch.children
                    if sum(
                        1
                        for n in sc.traverse("preorder")
                        if n.is_leaf() and n.name in ref_set
                    )
                    >= 2
                ]
                if len(sub_multi) >= 2:
                    queue.append(ch)
                    continue
            for g in lvs:
                clade_of[g] = ch.name
    return clade_of


def _tree_leaf_distances(tree_root: TreeNode, genomes: set[str]) -> dict[tuple[str, str], int]:
    """Unweighted topological edge distance between every pair of panel leaves."""
    adj: dict[int, list[int]] = defaultdict(list)
    id_to_leaf: dict[int, str] = {}
    for node in tree_root.traverse("preorder"):
        nid = id(node)
        if node.is_leaf() and node.name in genomes:
            id_to_leaf[nid] = node.name
        for ch in node.children:
            cid = id(ch)
            adj[nid].append(cid)
            adj[cid].append(nid)
    dists: dict[tuple[str, str], int] = {}
    for start_id, start_name in id_to_leaf.items():
        seen = {start_id: 0}
        q = deque([start_id])
        while q:
            u = q.popleft()
            du = seen[u]
            if u in id_to_leaf:
                dists[(start_name, id_to_leaf[u])] = du
            for v in adj[u]:
                if v not in seen:
                    seen[v] = du + 1
                    q.append(v)
    return dists


def _best_reps(
    candidates: Iterable[str],
    summaries: Mapping[str, GenomeSummary],
    count: int,
    *,
    prefer_chr_only: bool = True,
) -> list[str]:
    cand_list = list(candidates)
    if prefer_chr_only:
        chr_cands = [g for g in cand_list if not summaries[g].is_scaffold]
        pool = chr_cands if chr_cands else cand_list
    else:
        pool = cand_list
    return sorted(pool, key=lambda g: summaries[g].contiguity_rank)[:count]


def _stem_spanning_edges(
    tree_root: TreeNode,
    summaries: Mapping[str, GenomeSummary],
    reps_per_clade: int = 2,
    *,
    scaff_og_reps: int = 1,
    outgroups: Iterable[str] | None = None,
) -> set[tuple[str, str]]:
    """Connect each stem outgroup to chr-level reps of EVERY major clade in its sister."""
    genomes = set(summaries)
    stem_sisters = _stem_outgroup_sisters(tree_root, genomes, outgroups=outgroups)
    edges: set[tuple[str, str]] = set()
    if not stem_sisters:
        return edges

    chr_genomes = {g for g, st in summaries.items() if not st.is_scaffold}
    for og, sister in sorted(stem_sisters.items()):
        sister_refs = sorted(g for g in sister if g in chr_genomes) or sorted(sister)
        clade_of = _ref_clade_map(tree_root, sister_refs)
        by_clade: dict[str, list[str]] = defaultdict(list)
        for g in sister_refs:
            by_clade[clade_of.get(g, g)].append(g)

        r = scaff_og_reps if summaries[og].is_scaffold else reps_per_clade
        for _cid, members in sorted(by_clade.items()):
            for rep in _best_reps(members, summaries, r, prefer_chr_only=True):
                if rep != og and not (summaries[og].is_scaffold and summaries[rep].is_scaffold):
                    edges.add(canonical_pair(og, rep))
        if len(by_clade) == 1:
            for rep in _best_reps(list(sister), summaries, max(2, r), prefer_chr_only=True):
                if rep != og and not (summaries[og].is_scaffold and summaries[rep].is_scaffold):
                    edges.add(canonical_pair(og, rep))
    return edges


# ---------------------------------------------------------------------------
# Graph validation and audit
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class PairGraphAudit:
    """Graph-theoretic connectivity and spanning-coverage audit for a pair plan."""

    n_genomes: int
    n_pairs: int
    n_offdiag_pairs: int
    n_self_pairs: int
    n_pairs_full: int
    pct_pairs_kept: float
    pct_pairs_saved: float
    pair_reduction_factor: float
    n_scaff_scaff_pairs: int
    is_connected: bool
    n_components: int
    components: tuple[tuple[str, ...], ...]
    diameter: int
    min_degree: int
    avg_degree: float
    max_degree: int
    n_triangles: int
    avg_clustering: float
    n_stem_outgroup_edges: int
    stem_outgroup_coverage: dict[str, dict[str, object]]
    spanning_coverage_status: str
    warnings: tuple[str, ...] = ()

    @property
    def is_valid(self) -> bool:
        """True when all genomes form a single connected component."""
        return self.is_connected

    def to_dict(self) -> dict[str, object]:
        return {
            "n_genomes": self.n_genomes,
            "n_pairs": self.n_pairs,
            "n_offdiag_pairs": self.n_offdiag_pairs,
            "n_self_pairs": self.n_self_pairs,
            "n_pairs_full": self.n_pairs_full,
            "pct_pairs_kept": self.pct_pairs_kept,
            "pct_pairs_saved": self.pct_pairs_saved,
            "pair_reduction_factor": self.pair_reduction_factor,
            "n_scaff_scaff_pairs": self.n_scaff_scaff_pairs,
            "is_connected": self.is_connected,
            "n_components": self.n_components,
            "components": [list(comp) for comp in self.components],
            "diameter": self.diameter,
            "min_degree": self.min_degree,
            "avg_degree": self.avg_degree,
            "max_degree": self.max_degree,
            "n_triangles": self.n_triangles,
            "avg_clustering": self.avg_clustering,
            "n_stem_outgroup_edges": self.n_stem_outgroup_edges,
            "stem_outgroup_coverage": self.stem_outgroup_coverage,
            "spanning_coverage_status": self.spanning_coverage_status,
            "warnings": list(self.warnings),
            "is_valid": self.is_valid,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, object]) -> "PairGraphAudit":
        return cls(
            n_genomes=int(data["n_genomes"]),
            n_pairs=int(data["n_pairs"]),
            n_offdiag_pairs=int(data["n_offdiag_pairs"]),
            n_self_pairs=int(data["n_self_pairs"]),
            n_pairs_full=int(data["n_pairs_full"]),
            pct_pairs_kept=float(data["pct_pairs_kept"]),
            pct_pairs_saved=float(data["pct_pairs_saved"]),
            pair_reduction_factor=float(data["pair_reduction_factor"]),
            n_scaff_scaff_pairs=int(data["n_scaff_scaff_pairs"]),
            is_connected=bool(data["is_connected"]),
            n_components=int(data["n_components"]),
            components=tuple(tuple(str(x) for x in comp) for comp in data["components"]),
            diameter=int(data["diameter"]),
            min_degree=int(data["min_degree"]),
            avg_degree=float(data["avg_degree"]),
            max_degree=int(data["max_degree"]),
            n_triangles=int(data["n_triangles"]),
            avg_clustering=float(data["avg_clustering"]),
            n_stem_outgroup_edges=int(data["n_stem_outgroup_edges"]),
            stem_outgroup_coverage=dict(data.get("stem_outgroup_coverage", {})),
            spanning_coverage_status=str(data.get("spanning_coverage_status", "unknown")),
            warnings=tuple(str(w) for w in data.get("warnings", ())),
        )


def validate_pair_graph(
    genomes: Iterable[str],
    pairs: Iterable[tuple[str, str]],
    *,
    summaries: Mapping[str, GenomeSummary] | None = None,
    tree_newick: str | None = None,
    min_recovery_clades: int = 2,
    outgroups: Iterable[str] | None = None,
) -> PairGraphAudit:
    """Audit connectivity, diameter, clustering, and stem-outgroup spanning coverage.

    Raises :class:`ValueError` if any pair references a genome outside ``genomes``.
    Emits explicit audit warnings (never silently fails) when the graph is
    disconnected or when any stem outgroup connects to fewer than
    ``min(min_recovery_clades, total_clades)`` independent reference clades.
    """
    labels = sorted({str(g) for g in genomes})
    genome_set = set(labels)
    n = len(labels)
    full_n = n * (n + 1) // 2

    canon_edges: set[tuple[str, str]] = set()
    for a, b in pairs:
        a_s, b_s = str(a), str(b)
        if a_s not in genome_set or b_s not in genome_set:
            unknown = sorted({a_s, b_s} - genome_set)
            raise ValueError(f"pair ({a_s!r}, {b_s!r}) references unknown genome(s): {unknown}")
        canon_edges.add(canonical_pair(a_s, b_s))

    off_edges = {(a, b) for a, b in canon_edges if a != b}
    self_edges = {(a, b) for a, b in canon_edges if a == b}
    adj: dict[str, set[str]] = {g: set() for g in labels}
    for a, b in off_edges:
        adj[a].add(b)
        adj[b].add(a)

    # Connected components
    visited: set[str] = set()
    components: list[tuple[str, ...]] = []
    for g in labels:
        if g in visited:
            continue
        comp: list[str] = []
        q = deque([g])
        visited.add(g)
        while q:
            u = q.popleft()
            comp.append(u)
            for v in sorted(adj[u]):
                if v not in visited:
                    visited.add(v)
                    q.append(v)
        components.append(tuple(sorted(comp)))

    n_components = len(components)
    is_connected = n_components <= 1

    # Exact graph diameter
    if n <= 1:
        diameter = 0
    elif is_connected:
        diameter = 0
        for src in labels:
            dmap = {src: 0}
            dq = deque([src])
            while dq:
                u = dq.popleft()
                du = dmap[u]
                for v in adj[u]:
                    if v not in dmap:
                        dmap[v] = du + 1
                        dq.append(v)
            diameter = max(diameter, max(dmap.values()))
    else:
        diameter = -1

    # Triangles and clustering coefficient
    n_triangles = 0
    clust_sum = 0.0
    for u in labels:
        nbs = sorted(adj[u])
        deg = len(nbs)
        if deg >= 2:
            closed = sum(1 for a, b in itertools.combinations(nbs, 2) if b in adj[a])
            n_triangles += closed
            clust_sum += 2.0 * closed / (deg * (deg - 1))
    n_triangles //= 3
    avg_clustering = round(clust_sum / n, 4) if n else 0.0

    degs = [len(adj[g]) for g in labels]
    scaff_scaff = 0
    if summaries is not None:
        scaff_scaff = sum(
            1
            for a, b in off_edges
            if a in summaries and b in summaries
            and summaries[a].is_scaffold and summaries[b].is_scaffold
        )

    warnings: list[str] = []
    if not is_connected:
        warnings.append(
            f"disconnected_pair_graph: {n_components} connected components across {n} genomes"
        )

    # Stem outgroup spanning coverage audit (absent != unknown: Rule #4)
    spanning_cov: dict[str, dict[str, object]] = {}
    total_og_edges = 0
    if tree_newick is None:
        spanning_status = "unknown"
    else:
        tree_root = _parse_tree_for_panel(tree_newick, genome_set)
        stem_sisters = _stem_outgroup_sisters(tree_root, genome_set, outgroups=outgroups)
        if not stem_sisters:
            spanning_status = "not_applicable"
        else:
            chr_genomes = (
                {g for g, st in summaries.items() if not st.is_scaffold}
                if summaries is not None
                else genome_set
            )
            any_warn = False
            for og, sister in sorted(stem_sisters.items()):
                og_sister_edges = sorted(nb for nb in adj[og] if nb in sister)
                total_og_edges += len(og_sister_edges)
                sister_refs = sorted(g for g in sister if g in chr_genomes) or sorted(sister)
                clade_of = _ref_clade_map(tree_root, sister_refs)
                total_clades = len(set(clade_of.values()))
                covered_clades = len({clade_of[g] for g in og_sister_edges if g in clade_of})
                req = min(min_recovery_clades, total_clades)
                viable = covered_clades >= req
                spanning_cov[og] = {
                    "n_sister_edges": len(og_sister_edges),
                    "total_sister_size": len(sister),
                    "clades_covered": covered_clades,
                    "total_clades": total_clades,
                    "required_clades": req,
                    "recovery_viable": viable,
                }
                if not viable:
                    any_warn = True
                    warnings.append(
                        f"spanning_coverage_warning: stem outgroup {og!r} connects to "
                        f"{covered_clades}/{total_clades} reference clades (< {req}); "
                        "-fd outgroup_recovery may be degraded"
                    )
            spanning_status = "warning" if any_warn else "ok"

    n_pairs = len(canon_edges)
    pct_kept = round(100.0 * n_pairs / full_n, 2) if full_n else 0.0
    pct_saved = round(100.0 * (1.0 - n_pairs / full_n), 2) if full_n else 0.0
    red_factor = round(full_n / n_pairs, 2) if n_pairs else 0.0

    return PairGraphAudit(
        n_genomes=n,
        n_pairs=n_pairs,
        n_offdiag_pairs=len(off_edges),
        n_self_pairs=len(self_edges),
        n_pairs_full=full_n,
        pct_pairs_kept=pct_kept,
        pct_pairs_saved=pct_saved,
        pair_reduction_factor=red_factor,
        n_scaff_scaff_pairs=scaff_scaff,
        is_connected=is_connected,
        n_components=n_components,
        components=tuple(components),
        diameter=diameter,
        min_degree=min(degs) if degs else 0,
        avg_degree=round(sum(degs) / len(degs), 2) if degs else 0.0,
        max_degree=max(degs) if degs else 0,
        n_triangles=n_triangles,
        avg_clustering=avg_clustering,
        n_stem_outgroup_edges=total_og_edges,
        stem_outgroup_coverage=spanning_cov,
        spanning_coverage_status=spanning_status,
        warnings=tuple(warnings),
    )


# ---------------------------------------------------------------------------
# PairPlan container + strategy builders
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class PairPlan:
    """Deterministic pairwise comparison plan with graph diagnostics and provenance."""

    strategy: str
    requested_strategy: str
    stage: str
    genomes: tuple[str, ...]
    pairs: tuple[tuple[str, str], ...]
    summaries: dict[str, GenomeSummary]
    audit: PairGraphAudit
    metadata: dict[str, object] = field(default_factory=dict)

    def to_dict(self) -> dict[str, object]:
        return {
            "strategy": self.strategy,
            "requested_strategy": self.requested_strategy,
            "stage": self.stage,
            "genomes": list(self.genomes),
            "pairs": [list(p) for p in self.pairs],
            "summaries": {k: v.to_dict() for k, v in sorted(self.summaries.items())},
            "audit": self.audit.to_dict(),
            "metadata": self.metadata,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, object]) -> "PairPlan":
        genomes = tuple(str(g) for g in data["genomes"])
        pairs = tuple(canonical_pair(p[0], p[1]) for p in data["pairs"])
        summaries = {
            str(k): GenomeSummary.from_dict(v)
            for k, v in dict(data.get("summaries", {})).items()
        }
        audit = PairGraphAudit.from_dict(data["audit"])
        return cls(
            strategy=str(data["strategy"]),
            requested_strategy=str(data.get("requested_strategy", data["strategy"])),
            stage=str(data.get("stage", "complete")),
            genomes=genomes,
            pairs=pairs,
            summaries=summaries,
            audit=audit,
            metadata=dict(data.get("metadata", {})),
        )


def _polyploid_self_edges(
    summaries: Mapping[str, GenomeSummary], *, keep_polyploid_self: bool
) -> set[tuple[str, str]]:
    if not keep_polyploid_self:
        return set()
    return {(g, g) for g, st in summaries.items() if st.is_polyploid}


def _build_clade_hub_edges(
    summaries: Mapping[str, GenomeSummary],
    tree_root: TreeNode,
    *,
    local_k: int = 2,
    target_hubs: int | None = None,
    include_universal_anchor: bool = True,
    span_reps: int = 2,
    keep_polyploid_self: bool = True,
    outgroups: Iterable[str] | None = None,
) -> tuple[set[tuple[str, str]], dict[str, object]]:
    labels = sorted(summaries)
    n = len(labels)
    if n <= 1:
        edges = _polyploid_self_edges(summaries, keep_polyploid_self=keep_polyploid_self)
        return edges, {"h0": labels[0] if labels else None, "hubs": list(labels)}

    dists = _tree_leaf_distances(tree_root, set(labels))
    chr_labels = [g for g in labels if not summaries[g].is_scaffold]
    hub_pool = chr_labels if chr_labels else labels
    h0 = sorted(hub_pool, key=lambda g: summaries[g].contiguity_rank)[0]
    stem_sisters = _stem_outgroup_sisters(tree_root, set(labels), outgroups=outgroups)

    if target_hubs is None:
        resolved_hubs = min(len(hub_pool), max(7, round(1.5 * math.sqrt(n))))
    else:
        if target_hubs < 1:
            raise ValueError(f"target_hubs must be >= 1, got {target_hubs}")
        resolved_hubs = min(len(hub_pool), target_hubs)

    # Always include chromosome-level stem outgroups as hubs for multi-clade spanning
    hubs: set[str] = {og for og in stem_sisters if not summaries[og].is_scaffold}
    if not chr_labels:
        hubs = set(stem_sisters)

    ingroup_pool = [g for g in hub_pool if g not in hubs]
    clade_hub_of: dict[str, str] = {}
    if ingroup_pool:
        root_in = tree_root
        ingroup_set = set(ingroup_pool)
        while True:
            moved = False
            for ch in root_in.children:
                ch_lvs = {lf.name for lf in ch.traverse("preorder") if lf.is_leaf()}
                if ingroup_set <= ch_lvs:
                    root_in = ch
                    moved = True
                    break
            if not moved:
                break

        clade_nodes: list[TreeNode] = [root_in]
        desired_in_hubs = max(min(3, len(ingroup_pool)), resolved_hubs - len(hubs))
        while len(clade_nodes) < desired_in_hubs:
            best_idx = None
            best_size = 0
            for idx, cn in enumerate(clade_nodes):
                ch_chr = [
                    [
                        lf.name
                        for lf in ch.traverse("preorder")
                        if lf.is_leaf() and lf.name in ingroup_set
                    ]
                    for ch in cn.children
                ]
                non_empty = [c for c in ch_chr if c]
                tot = sum(len(c) for c in non_empty)
                if len(non_empty) >= 2 and tot > best_size:
                    best_size = tot
                    best_idx = idx
            if best_idx is None:
                break
            cn = clade_nodes.pop(best_idx)
            for ch in cn.children:
                if any(
                    lf.name in ingroup_set
                    for lf in ch.traverse("preorder")
                    if lf.is_leaf()
                ):
                    clade_nodes.append(ch)

        for cn in clade_nodes:
            lvs = [
                lf.name
                for lf in cn.traverse("preorder")
                if lf.is_leaf() and lf.name in summaries
            ]
            rep = _best_reps(lvs, summaries, 1, prefer_chr_only=bool(chr_labels))[0]
            hubs.add(rep)
            for lf in lvs:
                clade_hub_of[lf] = rep

    if include_universal_anchor:
        hubs.add(h0)

    edges: set[tuple[str, str]] = set()
    # 1. Hub clique K_h
    for a, b in itertools.combinations(sorted(hubs), 2):
        edges.add(canonical_pair(a, b))

    # 2. Universal highest-contiguity chr anchor H0 star (guarantees Diam <= 2)
    if include_universal_anchor:
        for g in labels:
            if g != h0:
                edges.add(canonical_pair(h0, g))

    # 3. Non-hubs attach to their clade hub + local_k nearest chr-level relatives
    for g in labels:
        if g in hubs:
            continue
        if g in clade_hub_of and clade_hub_of[g] != g:
            if not (summaries[g].is_scaffold and summaries[clade_hub_of[g]].is_scaffold):
                edges.add(canonical_pair(g, clade_hub_of[g]))
        pool = [h for h in hub_pool if h != g]
        pool.sort(key=lambda h: (dists[(g, h)], summaries[h].contiguity_rank))
        for nb in pool[:local_k]:
            edges.add(canonical_pair(g, nb))

    # 4. Explicit stem-outgroup x major-clade spanning edges (protects -fd recovery)
    if span_reps > 0:
        edges |= _stem_spanning_edges(
            tree_root,
            summaries,
            reps_per_clade=span_reps,
            scaff_og_reps=1,
            outgroups=outgroups,
        )

    # 5. Polyploid/WGD self-pairs
    edges |= _polyploid_self_edges(summaries, keep_polyploid_self=keep_polyploid_self)

    meta: dict[str, object] = {
        "h0": h0,
        "include_universal_anchor": include_universal_anchor,
        "hubs": sorted(hubs),
        "local_k": local_k,
        "span_reps": span_reps,
        "clade_hub_of": dict(sorted(clade_hub_of.items())),
    }
    return edges, meta


def plan_pairs(
    summaries: Mapping[str, GenomeSummary] | Iterable[GenomeSummary],
    *,
    strategy: str = "auto",
    tree_newick: str | None = None,
    genome_copies: Mapping[str, int] | None = None,
    drop_diploid_self: bool | None = None,
    drop_scaffold_x_scaffold: bool | None = None,
    keep_polyploid_self: bool = True,
    local_k: int = 2,
    target_hubs: int | None = None,
    include_universal_anchor: bool = True,
    span_reps: int = 2,
    hub_genome: str | None = None,
    auto_sparse_min_genomes: int = 13,
    outgroups: Iterable[str] | None = None,
) -> PairPlan:
    """Build a deterministic pairwise comparison plan for a genome panel.

    Parameters
    ----------
    summaries:
        Mapping ``{label: GenomeSummary}`` or iterable of :class:`GenomeSummary`.
    strategy:
        One of ``"auto"``, ``"full"``, ``"no_scaff_noself"``, ``"clade_hub"``,
        or ``"tree_free_hub_knn"``.
    tree_newick:
        Optional rooted species tree in Newick format. Required for
        ``clade_hub``; when supplied with any other strategy, enables
        stem-outgroup spanning coverage auditing.
    genome_copies:
        Optional ``{label: copies}`` overrides (``copies > 1`` marks polyploid
        / WGD genomes whose self-pairs are retained).
    drop_diploid_self:
        For ``full``: defaults to ``False`` (true all-pairs). For
        ``no_scaff_noself``: defaults to ``True``.
    drop_scaffold_x_scaffold:
        For ``full``: defaults to ``False``. For ``no_scaff_noself``: defaults
        to ``True``.
    keep_polyploid_self:
        When ``True`` (default), always retains self-pairs ``(g, g)`` for
        genomes with ``copies > 1`` even when diploid self-pairs are dropped.
    auto_sparse_min_genomes:
        Panel size threshold at which ``strategy="auto"`` switches from
        ``no_scaff_noself`` to sparse pairing (default ``13``, i.e. ``N > 12``).
    """
    if strategy not in VALID_STRATEGIES:
        raise ValueError(
            f"unknown pairing strategy {strategy!r}; expected one of {VALID_STRATEGIES}"
        )
    if local_k < 1:
        raise ValueError(f"local_k must be >= 1, got {local_k}")
    if span_reps < 0:
        raise ValueError(f"span_reps must be >= 0, got {span_reps}")

    summary_map = _coerce_summaries(summaries, genome_copies=genome_copies)
    labels = tuple(sorted(summary_map))
    n = len(labels)

    resolved = strategy
    if strategy == "auto":
        if n < auto_sparse_min_genomes:
            resolved = "no_scaff_noself"
        elif tree_newick is not None:
            resolved = "clade_hub"
        else:
            resolved = "tree_free_hub_knn"

    stage = "complete"
    meta: dict[str, object] = {
        "scaffold_genomes": [g for g in labels if summary_map[g].is_scaffold],
        "polyploid_genomes": [g for g in labels if summary_map[g].is_polyploid],
    }

    if resolved in ("full", "no_scaff_noself"):
        drop_self = (
            (resolved == "no_scaff_noself")
            if drop_diploid_self is None
            else bool(drop_diploid_self)
        )
        drop_scaff = (
            (resolved == "no_scaff_noself")
            if drop_scaffold_x_scaffold is None
            else bool(drop_scaffold_x_scaffold)
        )
        chr_labels = [g for g in labels if not summary_map[g].is_scaffold]
        edges: set[tuple[str, str]] = set()
        # If every genome is a scaffold, dropping all scaffold x scaffold edges
        # would disconnect the graph; fall back to keeping off-diagonal pairs.
        scaff_fallback = drop_scaff and not chr_labels and n > 1
        for a, b in itertools.combinations_with_replacement(labels, 2):
            if a == b:
                if not drop_self:
                    edges.add((a, a))
                elif keep_polyploid_self and summary_map[a].is_polyploid:
                    edges.add((a, a))
            else:
                if (
                    drop_scaff
                    and not scaff_fallback
                    and summary_map[a].is_scaffold
                    and summary_map[b].is_scaffold
                ):
                    continue
                edges.add((a, b))
        meta["drop_diploid_self"] = drop_self
        meta["drop_scaffold_x_scaffold"] = drop_scaff
        if scaff_fallback:
            meta["all_scaffold_fallback"] = True

    elif resolved == "clade_hub":
        if tree_newick is None:
            raise ValueError("clade_hub strategy requires tree_newick")
        tree_root = _parse_tree_for_panel(tree_newick, set(labels))
        edges, hub_meta = _build_clade_hub_edges(
            summary_map,
            tree_root,
            local_k=local_k,
            target_hubs=target_hubs,
            include_universal_anchor=include_universal_anchor,
            span_reps=span_reps,
            keep_polyploid_self=keep_polyploid_self,
            outgroups=outgroups,
        )
        meta.update(hub_meta)

    elif resolved == "tree_free_hub_knn":
        stage = "stage1_hub_screen"
        chr_labels = [g for g in labels if not summary_map[g].is_scaffold]
        pool = chr_labels if chr_labels else list(labels)
        if hub_genome is not None:
            if str(hub_genome) not in summary_map:
                raise ValueError(f"hub_genome {hub_genome!r} is not in panel")
            h0 = str(hub_genome)
        else:
            h0 = sorted(pool, key=lambda g: summary_map[g].contiguity_rank)[0]
        edges = {canonical_pair(h0, g) for g in labels if g != h0}
        edges |= _polyploid_self_edges(summary_map, keep_polyploid_self=keep_polyploid_self)
        meta["h0"] = h0
        meta["stage1_pairs"] = [list(p) for p in sorted(edges)]

    else:  # pragma: no cover - guarded by VALID_STRATEGIES
        raise ValueError(f"unsupported strategy: {resolved!r}")

    sorted_pairs = tuple(sorted(edges))
    audit = validate_pair_graph(
        labels,
        sorted_pairs,
        summaries=summary_map,
        tree_newick=tree_newick,
        outgroups=outgroups,
    )
    return PairPlan(
        strategy=resolved,
        requested_strategy=strategy,
        stage=stage,
        genomes=labels,
        pairs=sorted_pairs,
        summaries=summary_map,
        audit=audit,
        metadata=meta,
    )


# ---------------------------------------------------------------------------
# Stage 2 of tree_free_hub_knn (synteny-Jaccard kNN + farthest-point landmarks)
# ---------------------------------------------------------------------------


def _resolve_coll_path(
    coll_source: str | Path | Mapping[tuple[str, str], str | Path],
    g1: str,
    g2: str,
) -> tuple[Path, int]:
    """Locate the ``.coll`` file for ``(g1, g2)`` and determine which side is ``g1``."""
    if isinstance(coll_source, Mapping):
        for cand, side in (((g1, g2), 0), ((g2, g1), 2)):
            if cand in coll_source:
                p = Path(coll_source[cand])
                if not p.is_file():
                    raise FileNotFoundError(f"Stage-1 .coll file not found: {p}")
                stem = p.stem
                if "__" in stem:
                    s1, s2 = stem.split("__", 1)
                    if s1 == g1 and s2 == g2:
                        return p, 0
                    if s1 == g2 and s2 == g1:
                        return p, 2
                return p, side
        raise FileNotFoundError(
            f"missing Stage-1 .coll entry for pair ({g1!r}, {g2!r}) in mapping"
        )

    coll_dir = Path(coll_source)
    for a, b, side in ((g1, g2, 0), (g2, g1, 2)):
        p = coll_dir / f"{a}__{b}.coll"
        if p.is_file():
            return p, side
    raise FileNotFoundError(
        f"missing Stage-1 .coll file for ({g1!r}, {g2!r}) in {coll_dir}"
    )


def _read_hub_synteny_sketch(
    coll_path: Path,
    hub_col: int,
    *,
    min_block_anchors: int = 8,
    co_pair_gap: int = 10,
    co_pair_stride: int = 5,
) -> tuple[set[str], set[str]]:
    """Extract hub-projected anchored genes and co-block gene-pair sketch from ``.coll``."""
    hub_loc_col = hub_col + 1
    anchored: set[str] = set()
    blocks_on_hub: list[list[tuple[int, str]]] = []
    cur_rows: list[tuple[str, int]] = []

    def _flush() -> None:
        if len(cur_rows) >= min_block_anchors:
            for gene_id, _ in cur_rows:
                anchored.add(gene_id)
            blocks_on_hub.append(sorted((loc, gene_id) for gene_id, loc in cur_rows))

    with coll_path.open(encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue
            if line.startswith("#"):
                if line.startswith("# Alignment"):
                    _flush()
                    cur_rows = []
                continue
            parts = line.rstrip("\n\r").split("\t")
            if len(parts) >= 4:
                cur_rows.append((parts[hub_col], int(parts[hub_loc_col])))
        _flush()

    co_pairs: set[str] = set()
    for rows in blocks_on_hub:
        n_rows = len(rows)
        if n_rows > co_pair_gap:
            for idx in range(0, n_rows - co_pair_gap, co_pair_stride):
                co_pairs.add(f"{rows[idx][1]}|{rows[idx + co_pair_gap][1]}")
        elif n_rows >= 2:
            # Short block (min_block_anchors <= n_rows <= co_pair_gap): keep endpoint signature
            co_pairs.add(f"{rows[0][1]}|{rows[-1][1]}")
    return anchored, co_pairs


def plan_tree_free_stage2(
    summaries: Mapping[str, GenomeSummary] | Iterable[GenomeSummary],
    coll_source: str | Path | Mapping[tuple[str, str], str | Path],
    *,
    h0: str | None = None,
    stage1_plan: PairPlan | None = None,
    k: int = 3,
    n_landmarks: int | None = None,
    min_block_anchors: int = 8,
    co_pair_gap: int = 10,
    co_pair_stride: int = 5,
    genome_copies: Mapping[str, int] | None = None,
    keep_polyploid_self: bool = True,
    tree_newick: str | None = None,
    outgroups: Iterable[str] | None = None,
) -> PairPlan:
    """Complete Stage 2 of ``tree_free_hub_knn`` from Stage-1 ``H0`` ``.coll`` outputs.

    Computes pairwise synteny-Jaccard distances from hub-projected co-block
    sketches (zero extra BLAST), performs deterministic farthest-point sampling
    among chromosome-level genomes to build a landmark clique ``K_h``, and
    attaches every genome to its ``k`` nearest chromosome-level relatives.
    Because the Stage-1 star from ``H0`` is retained, the resulting graph has
    guaranteed ``diameter <= 2``.
    """
    if k < 1:
        raise ValueError(f"k must be >= 1, got {k}")
    if min_block_anchors < 2:
        raise ValueError(f"min_block_anchors must be >= 2, got {min_block_anchors}")
    if co_pair_gap < 1 or co_pair_stride < 1:
        raise ValueError("co_pair_gap and co_pair_stride must be >= 1")

    summary_map = _coerce_summaries(summaries, genome_copies=genome_copies)
    labels = tuple(sorted(summary_map))
    n = len(labels)
    chr_labels = [g for g in labels if not summary_map[g].is_scaffold]
    chr_pool = chr_labels if chr_labels else list(labels)

    if h0 is None and stage1_plan is not None and stage1_plan.metadata.get("h0"):
        h0 = str(stage1_plan.metadata["h0"])
    if h0 is None:
        h0 = sorted(chr_pool, key=lambda g: summary_map[g].contiguity_rank)[0]
    else:
        h0 = str(h0)
        if h0 not in summary_map:
            raise ValueError(f"hub genome h0={h0!r} is not in panel")

    stage1_edges: set[tuple[str, str]] = {
        canonical_pair(h0, g) for g in labels if g != h0
    }
    stage1_edges |= _polyploid_self_edges(
        summary_map, keep_polyploid_self=keep_polyploid_self
    )

    # Read Stage-1 H0 x g .coll sketches
    profiles: dict[str, set[str]] = {}
    anchor_counts: dict[str, int] = {}
    for g in labels:
        if g == h0:
            continue
        coll_path, hub_col = _resolve_coll_path(coll_source, h0, g)
        anchored, co_pairs = _read_hub_synteny_sketch(
            coll_path,
            hub_col,
            min_block_anchors=min_block_anchors,
            co_pair_gap=co_pair_gap,
            co_pair_stride=co_pair_stride,
        )
        profiles[g] = co_pairs if co_pairs else anchored
        anchor_counts[g] = len(anchored)

    all_hub_features: set[str] = set()
    for feat in profiles.values():
        all_hub_features |= feat
    profiles[h0] = all_hub_features
    anchor_counts[h0] = summary_map[h0].n_genes

    # Synteny-Jaccard distance matrix
    dist: dict[tuple[str, str], float] = {(g, g): 0.0 for g in labels}
    for a, b in itertools.combinations(labels, 2):
        pa, pb = profiles[a], profiles[b]
        union = len(pa | pb)
        d = (1.0 - (len(pa & pb) / union)) if union else 1.0
        dist[(a, b)] = dist[(b, a)] = d

    # Farthest-point sampling among chr-level genomes starting from H0
    if n_landmarks is None:
        resolved_landmarks = min(len(chr_pool), max(7, math.ceil(2.5 * math.sqrt(n))))
    else:
        if n_landmarks < 1:
            raise ValueError(f"n_landmarks must be >= 1, got {n_landmarks}")
        resolved_landmarks = min(len(chr_pool), n_landmarks)

    landmarks: list[str] = [h0]
    remaining = [g for g in chr_pool if g != h0]
    while len(landmarks) < resolved_landmarks and remaining:
        nxt = max(
            remaining,
            key=lambda g: (
                min(dist[(g, lm)] for lm in landmarks),
                -summary_map[g].n_seqs,
                g,
            ),
        )
        landmarks.append(nxt)
        remaining.remove(nxt)

    edges: set[tuple[str, str]] = set(stage1_edges)
    # Landmark clique K_h
    for a, b in itertools.combinations(sorted(landmarks), 2):
        edges.add(canonical_pair(a, b))

    # Synteny-distance kNN to chromosome-level relatives
    for g in labels:
        pool = [h for h in chr_pool if h != g]
        pool.sort(key=lambda h: (dist[(g, h)], summary_map[h].contiguity_rank))
        for nb in pool[:k]:
            edges.add(canonical_pair(g, nb))

    sorted_pairs = tuple(sorted(edges))
    stage2_new_pairs = tuple(sorted(edges - stage1_edges))
    audit = validate_pair_graph(
        labels,
        sorted_pairs,
        summaries=summary_map,
        tree_newick=tree_newick,
        outgroups=outgroups,
    )
    meta: dict[str, object] = {
        "h0": h0,
        "k": k,
        "n_landmarks": len(landmarks),
        "landmarks": landmarks,
        "anchor_counts_on_h0": dict(sorted(anchor_counts.items())),
        "most_distant_from_h0": [
            {"genome": g, "jaccard_distance": round(dist[(h0, g)], 6)}
            for g in sorted(
                (x for x in chr_pool if x != h0),
                key=lambda x: (-dist[(h0, x)], x),
            )[:5]
        ],
        "stage1_n_pairs": len(stage1_edges),
        "stage2_new_n_pairs": len(stage2_new_pairs),
        "stage2_new_pairs": [list(p) for p in stage2_new_pairs],
        "scaffold_genomes": [g for g in labels if summary_map[g].is_scaffold],
        "polyploid_genomes": [g for g in labels if summary_map[g].is_polyploid],
    }
    requested = stage1_plan.requested_strategy if stage1_plan is not None else "tree_free_hub_knn"
    return PairPlan(
        strategy="tree_free_hub_knn",
        requested_strategy=requested,
        stage="complete",
        genomes=labels,
        pairs=sorted_pairs,
        summaries=summary_map,
        audit=audit,
        metadata=meta,
    )


# ---------------------------------------------------------------------------
# Serialization (TSV / JSON with literal text genome labels)
# ---------------------------------------------------------------------------


def write_pair_plan(
    plan: PairPlan,
    path: str | Path,
    *,
    fmt: str | None = None,
) -> Path:
    """Serialize a :class:`PairPlan` to JSON or TSV preserving literal text labels."""
    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    resolved_fmt = fmt or ("json" if out_path.suffix.lower() == ".json" else "tsv")
    if resolved_fmt not in ("json", "tsv"):
        raise ValueError(f"unsupported pair plan format {resolved_fmt!r}; expected 'json' or 'tsv'")

    if resolved_fmt == "json":
        out_path.write_text(
            json.dumps(plan.to_dict(), indent=2, sort_keys=False) + "\n",
            encoding="utf-8",
        )
        return out_path

    with out_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["genome1", "genome2", "pair_type", "strategy", "stage"])
        for a, b in plan.pairs:
            pair_type = "self" if a == b else "cross"
            writer.writerow([a, b, pair_type, plan.strategy, plan.stage])
    return out_path


def read_pairs_tsv(path: str | Path) -> tuple[tuple[str, str], ...]:
    """Read canonical ``(genome1, genome2)`` pairs from a TSV keeping literal strings."""
    in_path = Path(path)
    pairs: set[tuple[str, str]] = set()
    with in_path.open("r", encoding="utf-8") as fh:
        for line_no, raw in enumerate(fh, start=1):
            stripped = raw.strip()
            if not stripped or stripped.startswith("#"):
                continue
            fields = stripped.split("\t")
            if line_no == 1 and fields[0] in ("genome1", "g1") and len(fields) >= 2 and fields[1] in ("genome2", "g2"):
                continue
            if len(fields) == 1 and "__" in fields[0]:
                a, b = fields[0].split("__", 1)
            elif len(fields) >= 2:
                a, b = fields[0], fields[1]
            else:
                raise ValueError(f"malformed pair row at {in_path}:{line_no}: {raw!r}")
            a, b = a.strip(), b.strip()
            if not a or not b:
                raise ValueError(f"empty genome label at {in_path}:{line_no}: {raw!r}")
            pairs.add(canonical_pair(a, b))
    return tuple(sorted(pairs))


def read_pair_plan(
    path: str | Path,
    *,
    genomes: Iterable[str] | None = None,
    summaries: Mapping[str, GenomeSummary] | None = None,
    tree_newick: str | None = None,
) -> PairPlan:
    """Deserialize a :class:`PairPlan` from JSON or TSV with literal text labels."""
    in_path = Path(path)
    if in_path.suffix.lower() == ".json":
        data = json.loads(in_path.read_text(encoding="utf-8"))
        return PairPlan.from_dict(data)

    strategy = "custom"
    stage = "complete"
    pairs_set: set[tuple[str, str]] = set()
    with in_path.open("r", encoding="utf-8") as fh:
        header: list[str] | None = None
        for line_no, raw in enumerate(fh, start=1):
            stripped = raw.strip()
            if not stripped or stripped.startswith("#"):
                continue
            fields = stripped.split("\t")
            if header is None and len(fields) >= 2 and fields[0] in ("genome1", "g1") and fields[1] in ("genome2", "g2"):
                header = fields
                continue
            if len(fields) == 1 and "__" in fields[0]:
                a, b = fields[0].split("__", 1)
            elif len(fields) >= 2:
                a, b = fields[0], fields[1]
                if header is not None:
                    if "strategy" in header:
                        idx = header.index("strategy")
                        if idx < len(fields) and fields[idx]:
                            strategy = fields[idx]
                    if "stage" in header:
                        idx = header.index("stage")
                        if idx < len(fields) and fields[idx]:
                            stage = fields[idx]
            else:
                raise ValueError(f"malformed pair row at {in_path}:{line_no}: {raw!r}")
            a, b = a.strip(), b.strip()
            if not a or not b:
                raise ValueError(f"empty genome label at {in_path}:{line_no}: {raw!r}")
            pairs_set.add(canonical_pair(a, b))

    sorted_pairs = tuple(sorted(pairs_set))
    if genomes is not None:
        label_tuple = tuple(sorted({str(g) for g in genomes}))
    elif summaries is not None:
        label_tuple = tuple(sorted(str(g) for g in summaries))
    else:
        label_tuple = tuple(sorted({g for pair in sorted_pairs for g in pair}))

    summary_map = dict(summaries) if summaries is not None else {}
    audit = validate_pair_graph(
        label_tuple,
        sorted_pairs,
        summaries=summary_map if summary_map else None,
        tree_newick=tree_newick,
    )
    return PairPlan(
        strategy=strategy,
        requested_strategy=strategy,
        stage=stage,
        genomes=label_tuple,
        pairs=sorted_pairs,
        summaries=summary_map,
        audit=audit,
        metadata={"source_path": str(in_path)},
    )


__all__ = [
    "GenomeSummary",
    "PairGraphAudit",
    "PairPlan",
    "SCAFFOLD_SEQ_THRESHOLD",
    "VALID_STRATEGIES",
    "canonical_pair",
    "plan_pairs",
    "plan_tree_free_stage2",
    "read_pair_plan",
    "read_pairs_tsv",
    "summarize_bed",
    "summarize_beds",
    "validate_pair_graph",
    "write_pair_plan",
]
