#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Color frames, karyotype view models, contiguity audit, and ancestral export (§2.6)."""

from __future__ import annotations

import csv
import json
import re
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
from pathlib import Path

from pancake.ancestral.nodes import NodesResult, NodeState, write_node_reports
from pancake.sim.tree import TreeNode

LYSAK_12_COLORS = (
    "#d62728", "#2ca02c", "#1f77b4", "#ff7f0e", "#9467bd", "#17becf",
    "#8c564b", "#e377c2", "#bcbd22", "#393b79", "#1b9e77", "#e6ab02",
)
UNKNOWN_COLOR = "#d9d9d9"


def _natural_key(text: str) -> list:
    return [int(p) if p.isdigit() else p for p in re.split(r"(\d+)", str(text))]


def _short_genome(name: str) -> str:
    return re.sub(r"^([A-Z])[a-z]+_", r"\1. ", str(name)).replace("_", " ")


def _assign_palette(keys: list[str]) -> dict[str, str]:
    ordered = sorted(set(keys), key=_natural_key)
    out: dict[str, str] = {}
    for i, key in enumerate(ordered):
        if i < len(LYSAK_12_COLORS):
            out[key] = LYSAK_12_COLORS[i]
            continue
        hue = ((i - len(LYSAK_12_COLORS)) * 137.508) % 360.0
        c = 0.78 * 0.58
        x = c * (1 - abs((hue / 60.0) % 2 - 1))
        m = 0.78 - c
        r, g, b = [(c, x, 0), (x, c, 0), (0, c, x), (0, x, c), (x, 0, c), (c, 0, x)][int(hue // 60) % 6]
        out[key] = "#{:02x}{:02x}{:02x}".format(int(round((r + m) * 255)), int(round((g + m) * 255)), int(round((b + m) * 255)))
    return out


@dataclass
class ChromosomeBlock:
    """One painted segment on a chromosome bar."""

    msu_id: str
    color_key: str
    start: int
    end: int
    n_columns: int = 0
    copy_slot_id: str = "unknown"
    parent_genome: str = "unknown"
    status: str = "present"
    unknown_reason: str = "not_applicable"
    orientation: str = "unknown"
    copy_id: str = "unknown"
    copy_phasing_mode: str = "unknown"
    copy_confidence: float | None = None


@dataclass
class ChromosomeView:
    """One chromosome or ancestral CAR ready for karyogram rendering."""

    chr_id: str
    blocks: list[ChromosomeBlock]
    total_span: int
    msu_order: list[str]
    copy_slot_id: str = "unknown"
    parent_genome: str = "unknown"
    highlight: bool = False
    role: str = "extant"
    telomere_left: str = "unknown"
    telomere_right: str = "unknown"
    centromere_status: str = "unknown"
    centromere_msus: list[str] = field(default_factory=list)
    n_centromere_loci: int | None = None
    copy_id: str = "unknown"
    copy_phasing_mode: str = "unknown"
    copy_confidence: float | None = None


@dataclass
class KaryotypeNode:
    """Karyotype snapshot at a tree node or branch intermediate step."""

    node_id: str
    label: str
    kind: str
    chromosomes: list[ChromosomeView]
    multiplicity: int = 1
    parent: str | None = None
    phase: str = "observed"
    step_label: str = ""
    ordering_status: str = "observed"
    n_msus: int = 0
    n_adjacencies: int = 0
    n_ambiguous: int = 0
    applied_fusions: int = 0
    changed_msus: list[str] = field(default_factory=list)
    n_monocentric: int | None = None
    n_acentric_fragments: int | None = None
    n_telomere_capped_ends: int | None = None
    n_adjacency_conflicts: int = 0


@dataclass
class BranchTrajectory:
    """Evolutionary transition along one parent -> child species-tree edge."""

    parent: str
    child: str
    events: list[dict]
    intermediate_ids: list[str]
    ambiguous_characters: list[dict]
    n_fusions: int
    n_fissions: int
    n_family_losses: int
    has_wgd: bool
    wgd_detail: str = ""
    summary_label: str = ""
    coupled_events: list[dict] = field(default_factory=list)
    coupled_summary_label: str = ""


@dataclass
class MultigenomeKaryotypeResult:
    """Complete wired ancestral karyotype & intermediate-state bundle."""

    dataset: str
    run_id: str
    root: str
    tree_newick: str
    color_frame_node: str
    color_frame_label: str
    color_keys: list[str]
    key_colors: dict[str, str]
    color_frames: dict[str, dict[str, str]]
    color_frame_palettes: dict[str, dict[str, str]]
    msus: list[dict]
    nodes: dict[str, KaryotypeNode]
    branches: list[BranchTrajectory]
    nodes_result: NodesResult
    meta: dict = field(default_factory=dict)

    def to_json_dict(self) -> dict:
        return {
            "dataset": self.dataset, "run_id": self.run_id, "root": self.root,
            "tree_newick": self.tree_newick, "color_frame_node": self.color_frame_node,
            "color_frame_label": self.color_frame_label, "color_keys": list(self.color_keys),
            "key_colors": dict(self.key_colors), "color_frames": self.color_frames,
            "color_frame_palettes": self.color_frame_palettes, "msus": self.msus,
            "nodes": {
                nid: {
                    **{k: v for k, v in asdict(n).items() if k != "chromosomes"},
                    "n_chromosomes": len(n.chromosomes),
                    "chromosomes": [asdict(c) for c in n.chromosomes],
                }
                for nid, n in self.nodes.items()
            },
            "branches": [asdict(b) for b in self.branches],
            "unused_annotations": list(self.nodes_result.unused_annotations),
            "meta": self.meta,
        }


def _build_chrom_views_from_msu_lists(
    node_prefix: str,
    msu_lists: list[list[str]],
    msu_spans: dict[str, int],
    msu_to_color: dict[str, str],
    *,
    role: str,
    highlighted_indices: set[int] | None = None,
) -> list[ChromosomeView]:
    hi = highlighted_indices or set()
    ordered = sorted(
        ((sum(msu_spans.get(m, 100) for m in chain), i, chain) for i, chain in enumerate(msu_lists) if chain),
        key=lambda x: (-x[0], x[2]),
    )
    views: list[ChromosomeView] = []
    for rank, (total, orig_idx, chain) in enumerate(ordered, start=1):
        blocks, cursor = [], 1
        for msu in chain:
            span = max(1, msu_spans.get(msu, 100))
            blocks.append(ChromosomeBlock(msu, msu_to_color.get(msu, "unknown"), cursor, cursor + span - 1, status="present"))
            cursor += span
        views.append(
            ChromosomeView(f"{node_prefix}_C{rank:02d}", blocks, max(1, total), list(chain), highlight=orig_idx in hi, role=role)
        )
    return views


def _inherit_neighbour_colors(
    msu_to_key: dict[str, str],
    msu_signatures: dict[str, dict[str, str | None]] | None,
    leaf_compositions: dict[str, dict[str, list[str]]],
) -> None:
    candidates = sorted(msu_signatures or {})
    if not candidates:
        return
    while True:
        wave: dict[str, str] = {}
        for mid in candidates:
            if mid in msu_to_key:
                continue
            votes: Counter[str] = Counter()
            for leaf in sorted(leaf_compositions):
                for cid in sorted(leaf_compositions[leaf], key=_natural_key):
                    order = leaf_compositions[leaf][cid]
                    if mid not in order:
                        continue
                    pos = order.index(mid)
                    for nb in (pos - 1, pos + 1):
                        if 0 <= nb < len(order) and (key := msu_to_key.get(order[nb])) is not None:
                            votes[key] += 1
            if votes:
                wave[mid] = sorted(votes.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
        if not wave:
            break
        msu_to_key.update(wave)


def _select_color_frame(
    root: TreeNode,
    nodes_result: NodesResult,
    leaf_compositions: dict[str, dict[str, list[str]]],
    requested: str,
    msu_signatures: dict[str, dict[str, str | None]] | None = None,
    excluded_leaves: set[str] | None = None,
) -> tuple[str, str, dict[str, str]]:
    excluded = excluded_leaves or set()
    chosen = requested
    if chosen != "auto" and chosen not in leaf_compositions and chosen not in nodes_result.nodes:
        chosen = "auto"
    if chosen == "auto":
        if 2 <= len(nodes_result.nodes[root.name].chromosomes) <= 16:
            chosen = root.name
        else:
            basal_ok = sorted(
                c.name for c in root.children
                if c.is_leaf() and c.name in leaf_compositions and c.name not in excluded
                and 2 <= len(leaf_compositions[c.name]) <= 16
            )
            internals = [
                n.name for n in root.traverse("preorder")
                if not n.is_leaf() and n.name in nodes_result.nodes
                and 2 <= len(nodes_result.nodes[n.name].chromosomes) <= 16
            ]
            all_leaves = [g for g in sorted(leaf_compositions) if g not in excluded and 2 <= len(leaf_compositions[g]) <= 16]
            chosen = basal_ok[0] if basal_ok else (internals[0] if internals else (all_leaves[0] if all_leaves else root.name))

    msu_to_key: dict[str, str] = {}
    if chosen in leaf_compositions:
        ordered_cids = sorted(leaf_compositions[chosen], key=_natural_key)
        key_by_chr = {cid: f"P{i:02d}" for i, cid in enumerate(ordered_cids, start=1)}
        for cid in ordered_cids:
            for msu in leaf_compositions[chosen][cid]:
                msu_to_key.setdefault(msu, key_by_chr[cid])
        if msu_signatures:
            for mid in sorted(msu_signatures):
                if mid not in msu_to_key and (chrom := msu_signatures[mid].get(chosen)) in key_by_chr:
                    msu_to_key[mid] = key_by_chr[chrom]
        label = f"{_short_genome(chosen)} (n={len(ordered_cids)})"
    elif chosen in nodes_result.nodes:
        chrs = sorted(nodes_result.nodes[chosen].chromosomes, key=lambda c: (-len(c), c))
        for i, chain in enumerate(chrs, start=1):
            for msu in chain:
                msu_to_key.setdefault(msu, f"A{i:02d}")
        label = f"{chosen} ancestor (n={len(chrs)})"
    else:
        label = f"{chosen}"
    _inherit_neighbour_colors(msu_to_key, msu_signatures, leaf_compositions)
    return chosen, label, msu_to_key


def build_karyotype_nodes(
    tree_root: TreeNode,
    nodes_result: NodesResult,
    parent_of: dict[str, str | None],
    subgenome_labels: dict[str, str],
    leaf_genome: dict[str, str],
    leaf_loci: dict[str, list[str]],
    by_locus_raw: dict[tuple[str, str], list[dict]],
    view_raw: dict[tuple[str, str], list[dict]],
    view_valid: dict[tuple[str, str], set[str]],
    by_fam: dict[str, dict[str, Counter]],
    msu_signature: dict[str, dict[str, str | None]],
    ref_genomes: list[str],
    msu_spans: dict[str, int],
    primary_msu_to_color: dict[str, str],
    leaf_comp_by_genome: dict[str, dict[str, list[str]]],
    locus_max_order: dict[tuple[str, str], int],
    locus_parent: dict[tuple[str, str], str],
    amb_by_branch: dict[tuple[str, str], list[dict]],
    seq_ev: dict,
    *,
    filter_leaf_shadows: bool,
    filter_intrachrom_shadows: bool,
    classify_unknown_fn,
    intrachrom_shadow_fn,
    count_cen_fn,
    cen_status_fn,
) -> tuple[dict[str, KaryotypeNode], dict[str, list[list[str]]], dict]:
    ev_loaded = bool(seq_ev.get("loaded"))
    conserved_cen = seq_ev.get("conserved_cen_msus", set()) if ev_loaded else set()
    conserved_telo = seq_ev.get("conserved_telo_msus", set()) if ev_loaded else set()
    karyo_nodes: dict[str, KaryotypeNode] = {}
    node_msu_lists: dict[str, list[list[str]]] = {}
    leaf_valid_atoms = leaf_unknown_atoms = leaf_shadow_atoms = leaf_intra_atoms = 0
    unk_atoms_by_reason: Counter[str] = Counter()
    unk_blocks_by_reason: Counter[str] = Counter()
    reason_cache: dict[str, str] = {}

    def _reason_for(aid: str) -> str:
        if aid not in reason_cache:
            reason_cache[aid] = classify_unknown_fn(aid, by_fam, msu_signature, ref_genomes)
        return reason_cache[aid]

    for node in tree_root.traverse("preorder"):
        name = node.name
        st: NodeState = nodes_result.nodes[name]
        if node.is_leaf():
            genome = leaf_genome.get(name, name)
            loci = sorted(leaf_loci[name], key=_natural_key) if name in leaf_loci else sorted((c for g, c in by_locus_raw if g == genome), key=_natural_key)
            chr_views, obs_msu_lists = [], []
            for cid in loci:
                raw_rows = sorted(view_raw[(genome, cid)], key=lambda r: (r["start"], r["end"]))
                valid_here = view_valid.get((genome, cid), set())
                intra = (
                    intrachrom_shadow_fn(raw_rows, genome, cid, valid_here, by_fam, msu_signature, ref_genomes)
                    if (filter_leaf_shadows and filter_intrachrom_shadows) else set()
                )
                blocks: list[ChromosomeBlock] = []
                reason_cols: list[Counter[str]] = []
                slot_votes: Counter = Counter()
                last_mid: str | None = None
                for idx_r, rr in enumerate(raw_rows):
                    mid = rr["msu_id"]
                    if rr["copy_slot_id"] != "unknown":
                        slot_votes[rr["copy_slot_id"]] += rr["n_columns"]
                    if mid == "unknown":
                        leaf_unknown_atoms += 1
                        ur = _reason_for(rr["atom_id"])
                        unk_atoms_by_reason[ur] += 1
                        if blocks and blocks[-1].status == "unknown":
                            blocks[-1].end = max(blocks[-1].end, rr["end"])
                            blocks[-1].n_columns += rr["n_columns"]
                            reason_cols[-1][ur] += max(1, rr["n_columns"])
                            blocks[-1].unknown_reason = sorted(reason_cols[-1].items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
                        else:
                            blocks.append(ChromosomeBlock("unknown", "unknown", rr["start"], rr["end"], rr["n_columns"], rr["copy_slot_id"], rr["parent_genome"], "unknown", ur))
                            reason_cols.append(Counter({ur: max(1, rr["n_columns"])}))
                        last_mid = None
                        continue
                    sig_c = msu_signature.get(mid, {}).get(genome)
                    if filter_leaf_shadows and (mid not in valid_here or (sig_c is not None and sig_c != cid)):
                        leaf_shadow_atoms += 1
                        continue
                    if idx_r in intra:
                        leaf_shadow_atoms += 1
                        leaf_intra_atoms += 1
                        continue
                    leaf_valid_atoms += 1
                    if last_mid == mid and blocks and blocks[-1].msu_id == mid and blocks[-1].status == "present":
                        blocks[-1].end = max(blocks[-1].end, rr["end"])
                        blocks[-1].n_columns += rr["n_columns"]
                    else:
                        blocks.append(ChromosomeBlock(mid, primary_msu_to_color.get(mid, "unknown"), rr["start"], rr["end"], rr["n_columns"], rr["copy_slot_id"], rr["parent_genome"], "present", "not_applicable"))
                        reason_cols.append(Counter())
                    last_mid = mid
                for blk in blocks:
                    if blk.status == "unknown":
                        unk_blocks_by_reason[blk.unknown_reason] += 1
                msu_ord = leaf_comp_by_genome.get(genome, {}).get(cid, [])
                obs_msu_lists.append(msu_ord)
                tl = tr = cen_st = "unknown"
                cen_msus_here: list[str] = []
                n_cen: int | None = None
                if ev_loaded and genome in seq_ev["compatible_genomes"]:
                    if qc_row := seq_ev["leaf_qc"].get((genome, cid)):
                        tl, tr = qc_row.get("telomere_left") or "unknown", qc_row.get("telomere_right") or "unknown"
                    n_cen = seq_ev["leaf_cen_counts"].get((genome, cid))
                    if n_cen is not None:
                        _, cen_msus_here = count_cen_fn(msu_ord, conserved_cen)
                        cen_st = "monocentric" if n_cen == 1 else ("dicentric_candidate" if n_cen > 1 else "unknown")
                chr_views.append(
                    ChromosomeView(
                        cid, blocks, max(1, locus_max_order[(genome, cid)]), msu_ord,
                        slot_votes.most_common(1)[0][0] if slot_votes else "unknown",
                        locus_parent.get((genome, cid), "unknown"), False, "extant",
                        tl, tr, cen_st, cen_msus_here, n_cen,
                    )
                )
            node_msu_lists[name] = obs_msu_lists
            compat = ev_loaded and genome in seq_ev["compatible_genomes"]
            karyo_nodes[name] = KaryotypeNode(
                name, subgenome_labels.get(name, _short_genome(name)), "leaf", chr_views,
                st.multiplicity, parent_of[name], "observed", "", "observed",
                len(st.families), len(st.adjacencies), len(amb_by_branch.get((parent_of[name] or "", name), [])),
                n_monocentric=sum(cv.centromere_status == "monocentric" for cv in chr_views) if compat else None,
                n_acentric_fragments=sum(cv.centromere_status == "acentric_fragment" for cv in chr_views) if compat else None,
                n_telomere_capped_ends=sum((cv.telomere_left == "present") + (cv.telomere_right == "present") for cv in chr_views) if compat else None,
            )
        else:
            node_msu_lists[name] = [list(c) for c in st.chromosomes]
            chr_views = _build_chrom_views_from_msu_lists(name, st.chromosomes, msu_spans, primary_msu_to_color, role="ancestral")
            if ev_loaded:
                for cv in chr_views:
                    n_loci, cen_ms = count_cen_fn(cv.msu_order, conserved_cen)
                    cv.n_centromere_loci, cv.centromere_msus, cv.centromere_status = n_loci, cen_ms, cen_status_fn(n_loci)
                    if cv.msu_order:
                        cv.telomere_left = "present" if cv.msu_order[0] in conserved_telo else "unknown"
                        cv.telomere_right = "present" if cv.msu_order[-1] in conserved_telo else "unknown"
            karyo_nodes[name] = KaryotypeNode(
                name, subgenome_labels.get(name, name), "root" if node.is_root() else "internal", chr_views,
                st.multiplicity, parent_of[name], "ancestral", "", "parsimonious_ancestral",
                len(st.families), len(st.adjacencies), len(amb_by_branch.get((parent_of[name] or "", name), [])),
                n_monocentric=sum(cv.centromere_status in ("monocentric", "dicentric_candidate") for cv in chr_views) if ev_loaded else None,
                n_acentric_fragments=sum(cv.centromere_status == "acentric_fragment" for cv in chr_views) if ev_loaded else None,
                n_telomere_capped_ends=sum((cv.telomere_left == "present") + (cv.telomere_right == "present") for cv in chr_views) if ev_loaded else None,
            )

    leaf_views = [v for n in karyo_nodes.values() if n.kind == "leaf" for v in n.chromosomes]
    leaf_valid_blocks = sum(b.status == "present" for v in leaf_views for b in v.blocks)
    leaf_unknown_blocks = sum(b.status == "unknown" for v in leaf_views for b in v.blocks)
    stats = {
        "unknown_breakdown": {"blocks_by_reason": dict(sorted(unk_blocks_by_reason.items())), "atoms_by_reason": dict(sorted(unk_atoms_by_reason.items()))},
        "leaf_block_filter": {
            "valid_blocks": leaf_valid_blocks, "unknown_blocks": leaf_unknown_blocks,
            "valid_atoms": leaf_valid_atoms, "unknown_atoms": leaf_unknown_atoms,
            "shadow_atoms_skipped": leaf_shadow_atoms, "intrachrom_shadow_atoms_skipped": leaf_intra_atoms,
            "shadow_filter_enabled": filter_leaf_shadows,
            "intrachrom_shadow_filter_enabled": filter_leaf_shadows and filter_intrachrom_shadows,
            "blocks_per_chromosome": round((leaf_valid_blocks + leaf_unknown_blocks) / max(1, len(leaf_views)), 2),
        },
    }
    return karyo_nodes, node_msu_lists, stats


def compute_spatial_contiguity(
    karyo_nodes: dict[str, KaryotypeNode],
    view_raw: dict[tuple[str, str], list[dict]],
    view_valid: dict[tuple[str, str], set[str]],
) -> dict:
    ag_tot = ag_multi = ag_max = 0
    ag_hist: Counter[int] = Counter()
    for (g, c), rows in view_raw.items():
        by_m: dict[str, list[tuple[int, int]]] = defaultdict(list)
        for rr in rows:
            if (mid := rr["msu_id"]) != "unknown" and mid in view_valid.get((g, c), set()):
                by_m[mid].append((rr["start"], rr["end"]))
        for spans in by_m.values():
            spans.sort()
            runs = 1 + sum(s2 > e1 + 1 for (_, e1), (s2, _) in zip(spans, spans[1:]))
            ag_tot += 1
            ag_hist[runs] += 1
            ag_max = max(ag_max, runs)
            ag_multi += runs > 1

    blk_unk: Counter[tuple[str, str, str]] = Counter()
    topo: Counter[tuple[str, str, str]] = Counter()
    aba = 0
    for node in karyo_nodes.values():
        if node.kind != "leaf":
            continue
        for view in node.chromosomes:
            present = [b.msu_id for b in view.blocks if b.status == "present"]
            for mid in present:
                blk_unk[(node.node_id, view.chr_id, mid)] += 1
            collapsed: list[str] = []
            for mid in present:
                if not collapsed or collapsed[-1] != mid:
                    collapsed.append(mid)
            for mid in collapsed:
                topo[(node.node_id, view.chr_id, mid)] += 1
            aba += sum(collapsed[i - 1] == collapsed[i + 1] for i in range(1, len(collapsed) - 1))

    def _summarize(counts: Counter, extra: dict | None = None) -> dict:
        tot, multi = len(counts), sum(v > 1 for v in counts.values())
        out = {
            "msu_instances": tot, "multi_run_instances": multi,
            "multi_run_pct": round(100.0 * multi / max(1, tot), 1),
            "extra_breaks": sum(max(0, v - 1) for v in counts.values()),
            "max_runs": max(counts.values(), default=0),
            "runs_histogram": {str(k): c for k, c in sorted(Counter(counts.values()).items())},
        }
        if extra:
            out.update(extra)
        return out

    topo_sum = _summarize(topo, {"aba_events": aba})
    return {
        "primary_metric": "topological_interleave",
        **{k: topo_sum[k] for k in ("msu_instances", "multi_run_instances", "multi_run_pct", "extra_breaks", "max_runs", "runs_histogram")},
        "topological_interleave": topo_sum,
        "block_with_unknown": _summarize(blk_unk),
        "atom_gap": {
            "msu_instances": ag_tot, "multi_run_instances": ag_multi,
            "multi_run_pct": round(100.0 * ag_multi / max(1, ag_tot), 1),
            "max_runs": ag_max, "runs_histogram": {str(k): c for k, c in sorted(ag_hist.items())},
        },
    }


def write_multigenome_ancestral(result: MultigenomeKaryotypeResult, outdir: str | Path) -> dict[str, str]:
    """Write standard ancestral TSVs, MSU map, karyotype JSON, and optional skeleton_km."""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    written = write_node_reports(result.nodes_result, out / "multigenome")
    msu_path = out / "msu_map.tsv"
    with msu_path.open("w", encoding="utf-8", newline="") as handle:
        w = csv.writer(handle, delimiter="\t")
        fields = ["msu_id", "color_key", "n_families", "ref_columns", "median_gene_span", "signature", "atom_ids"]
        evidence_fields = ["evidence_class", "n_ref_genomes", "n_ref_clades"]
        extended = any("evidence_class" in rec for rec in result.msus)
        w.writerow(fields + (evidence_fields if extended else []))
        for rec in result.msus:
            row = [rec["msu_id"], rec["color_key"], rec["n_families"], rec["ref_columns"], rec["median_gene_span"], json.dumps(rec["signature"], sort_keys=True), json.dumps(rec["atom_ids"])]
            if extended:
                row.extend(rec.get(key, "unknown") for key in evidence_fields)
            w.writerow(row)
    json_path = out / "karyotype_evolution.json"
    json_path.write_text(json.dumps(result.to_json_dict(), indent=2, sort_keys=True) + "\n", encoding="utf-8")
    paths = {"ancestors_by_node": written[0], "events_by_branch": written[1], "msu_map": str(msu_path), "karyotype_evolution_json": str(json_path)}
    if result.meta.get("route") == "contiguous" or result.nodes_result.adjacency_conflicts:
        conflicts_path = out / "adjacency_conflicts.tsv"
        with conflicts_path.open("w", encoding="utf-8", newline="") as handle:
            w = csv.writer(handle, delimiter="\t")
            w.writerow([
                "node", "status", "reason", "adjacency", "accepted_alternatives",
                "candidate_alternatives", "family", "observed_copies", "wgd_scope",
            ])
            for row in result.nodes_result.adjacency_conflicts:
                w.writerow([
                    row["node"], row["status"], row["reason"],
                    json.dumps(row.get("adjacency", [])),
                    json.dumps(row.get("accepted_alternatives", [])),
                    json.dumps(row.get("candidate_alternatives", [])),
                    row.get("family", "not_applicable"),
                    row.get("observed_copies", "not_applicable"),
                    row.get("wgd_scope", "not_applicable"),
                ])
        paths["adjacency_conflicts"] = str(conflicts_path)
    if result.meta.get("sequence_evidence_input") == "loaded":
        audit_path = out / "sequence_evidence_audit.tsv"
        with audit_path.open("w", encoding="utf-8", newline="") as handle:
            w = csv.writer(handle, delimiter="\t")
            w.writerow([
                "parent",
                "child",
                "kind",
                "detection_mode",
                "blocks",
                "directed_edges",
                "mechanism_hint",
                "its_scar",
                "its_head_to_head",
                "its_max_units",
                "centromere_proximity",
                "donor_centromere",
                "telomere_ends_consumed",
                "telomere_healing",
                "supporting_genomes",
            ])
            for br in result.branches:
                for ce in br.coupled_events:
                    ev = ce.get("evidence") or {}
                    blks = sorted({
                        *(str(x) for x in ce.get("outer_blocks", ())),
                        *(str(x) for x in ce.get("inner_blocks", ())),
                        *(str(x) for p in ce.get("broken", ()) for x in p),
                        *(str(x) for p in ce.get("gained", ()) for x in p),
                        *(
                            [str(ce["block"])]
                            if ce.get("block")
                            else []
                        ),
                    })
                    dir_edges = [
                        *(f"-{t}" for t in ce.get("broken_directed", ())),
                        *(f"+{t}" for t in ce.get("gained_directed", ())),
                    ]
                    w.writerow([
                        br.parent,
                        br.child,
                        ce.get("kind", "unknown"),
                        ce.get("detection_mode", "not_applicable"),
                        ",".join(blks),
                        ",".join(dir_edges) if dir_edges else "not_applicable",
                        ev.get("mechanism_hint", "unknown"),
                        ev.get("its_scar", "unknown"),
                        "true" if ev.get("its_head_to_head") else "false",
                        ev.get("its_max_units", 0),
                        ev.get("centromere_proximity", "unknown"),
                        ev.get("donor_centromere", "unknown"),
                        ev.get("telomere_ends_consumed", "unknown"),
                        ev.get("telomere_healing", "unknown"),
                        ",".join(ev.get("genomes", ())),
                    ])
        paths["sequence_evidence_audit"] = str(audit_path)
    phasing = result.meta.get("subgenome_phasing")
    if isinstance(phasing, dict) and phasing.get("records"):
        phasing_path = out / "subgenome_phasing.tsv"
        with phasing_path.open("w", encoding="utf-8", newline="") as handle:
            w = csv.writer(handle, delimiter="\t")
            w.writerow([
                "genome",
                "chromosome",
                "copy_id",
                "parent_genome",
                "phasing_mode",
                "status",
                "unknown_reason",
                "confidence",
                "confidence_scale",
                "copy_slot_id",
                "copy_slot_ids",
                "reference_genomes",
                "evidence",
                "support_metrics",
            ])
            for rec in phasing["records"]:
                conf_val = rec.get("confidence")
                w.writerow([
                    rec.get("genome", "unknown"),
                    rec.get("chromosome", "unknown"),
                    rec.get("copy_id", "unknown"),
                    rec.get("parent_genome", "unknown"),
                    rec.get("phasing_mode", "unknown"),
                    rec.get("status", "unknown"),
                    rec.get("unknown_reason", "unknown"),
                    "unknown" if conf_val is None else f"{float(conf_val):.4f}",
                    rec.get("confidence_scale", "uncalibrated_relative"),
                    rec.get("copy_slot_id", "unknown"),
                    json.dumps(rec.get("copy_slot_ids", [])),
                    json.dumps(rec.get("reference_genomes", [])),
                    json.dumps(rec.get("evidence", [])),
                    json.dumps(rec.get("support_metrics", {}), sort_keys=True),
                ])
        paths["subgenome_phasing"] = str(phasing_path)
    skel = result.meta.get("skeleton")
    if skel and skel.get("leaf_segments"):
        km_path = out / "skeleton_km.tsv"
        with km_path.open("w", encoding="utf-8", newline="") as handle:
            w = csv.writer(handle, delimiter="\t")
            w.writerow(["genome", "chromosome", "block_id", "start_order", "end_order", "orientation", "coordinate_system"])
            for key, segs in skel["leaf_segments"].items():
                genome, _, chrom = key.partition(":")
                for seg in segs:
                    w.writerow([genome, chrom, seg["block_id"], seg["start_order"], seg["end_order"], seg["orientation"], seg.get("coordinate_system", "gene_order")])
        paths["skeleton_km"] = str(km_path)
    return paths
