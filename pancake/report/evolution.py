#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Self-contained karyotype-evolution HTML report and static figures."""

from __future__ import annotations

from pathlib import Path

from pancake.ancestral import (
    MultigenomeKaryotypeResult,
    reconstruct_multigenome_karyotypes,
    write_multigenome_ancestral,
)
from pancake.report.templates import embed_payload, read_template
from pancake.viz import plot_karyotype_tree


def write_evolution_html(
    payload: dict,
    out: str | Path,
    *,
    template: str | Path | None = None,
) -> Path:
    """Embed one ``to_json_dict`` payload into the evolution template."""
    out = Path(out)
    text = (
        Path(template).read_text(encoding="utf-8")
        if template is not None
        else read_template("karyotype_evolution.html")
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        embed_payload(text, "__KARYO_DATA__", payload), encoding="utf-8"
    )
    return out


def render_evolution_report(
    run_dir: str | Path,
    out: str | Path,
    *,
    tree_newick: str | None = None,
    ploidy_path: str | Path | None = None,
    evidence_dir: str | Path | None = None,
    bed_dir: str | Path | None = None,
    spanning_coll_dir: str | Path | None = None,
    outgroup_recovery: bool = False,
    min_block_columns: int = 120,
    min_locus_columns: int | None = None,
    scaffold_genomes: tuple[str, ...] | list[str] = (),
    scaffold_auto_detect: bool = True,
    outgroups: tuple[str, ...] | list[str] | None = None,
    downweight_noisy_genomes: bool = False,
    noisy_genome_scatter_threshold: float = 0.15,
    satellite_interleaving_filter: bool = True,
    sequence_evidence_tiebreak: bool = False,
    evidence_permutation_seed: int = 0,
    refine_nodes: tuple[str, ...] | list[str] = (),
    color_frame: str = "auto",
    include_intermediates: bool = True,
    catalog_dir: str | Path | None = None,
    panel_leaves: list[str] | None = None,
    skeleton: str = "contiguous",
    skeleton_view: str = "root",
    ancestral_out: str | Path | None = None,
    root_node: str | None = None,
    svg: str | Path | None = None,
    png: str | Path | None = None,
    template: str | Path | None = None,
) -> dict:
    """Reconstruct ancestral karyotypes and write the interactive report.

    The ancestral TSVs/JSON default to ``<run-dir>/ancestral``; pass
    ``ancestral_out`` for panel views so a shared catalog run is not
    overwritten.
    """
    run_dir = Path(run_dir)
    effective_color_frame = (
        root_node if (color_frame == "auto" and root_node) else color_frame
    )
    result: MultigenomeKaryotypeResult = reconstruct_multigenome_karyotypes(
        run_dir,
        tree_newick=tree_newick,
        ploidy_path=ploidy_path,
        evidence_dir=evidence_dir,
        bed_dir=bed_dir,
        spanning_coll_dir=spanning_coll_dir,
        outgroup_recovery=outgroup_recovery,
        min_msu_columns=min_block_columns,
        min_locus_msu_columns=min_locus_columns,
        scaffold_genomes=tuple(scaffold_genomes or ()),
        scaffold_auto_detect=scaffold_auto_detect,
        outgroups=(tuple(outgroups) if outgroups is not None else None),
        downweight_noisy_genomes=downweight_noisy_genomes,
        noisy_genome_scatter_threshold=noisy_genome_scatter_threshold,
        satellite_interleaving_filter=satellite_interleaving_filter,
        sequence_evidence_tiebreak=sequence_evidence_tiebreak,
        evidence_permutation_seed=evidence_permutation_seed,
        refine_nodes=tuple(refine_nodes or ()),
        color_frame=effective_color_frame,
        include_intermediates=include_intermediates,
        catalog_dir=catalog_dir,
        panel_leaves=panel_leaves,
        skeleton=skeleton,
        skeleton_view=skeleton_view,
    )
    ancestral_dir = Path(ancestral_out) if ancestral_out else run_dir / "ancestral"
    ancestral_files = write_multigenome_ancestral(result, ancestral_dir)
    payload = result.to_json_dict()
    if root_node and root_node in result.nodes:
        payload["display_root"] = root_node
    html_path = write_evolution_html(payload, out, template=template)

    figures: dict[str, str] = {}
    figure_targets = [
        (kind, Path(path))
        for kind, path in (("svg", svg), ("png", png))
        if path is not None
    ]
    if figure_targets:
        plot_karyotype_tree(
            payload,
            figure_targets[0][1],
            root_node=root_node,
            include_intermediates=include_intermediates,
            extra_outs=[path for _, path in figure_targets[1:]],
        )
        for kind, path in figure_targets:
            figures[kind] = str(path)
    return {
        "html": str(html_path),
        "ancestral": ancestral_files,
        "nodes": len(result.nodes),
        "branches": len(result.branches),
        "msus": len(result.msus),
        "color_frame": result.color_frame_label,
        "sequence_evidence_input": result.meta.get(
            "sequence_evidence_input", "unknown"
        ),
        "centromere_evidence": result.meta.get(
            "centromere_evidence", "unknown"
        ),
        "sequence_evidence_summary": result.meta.get(
            "sequence_evidence_summary"
        ),
        **figures,
    }


__all__ = ["render_evolution_report", "write_evolution_html"]
