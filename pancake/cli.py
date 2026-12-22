#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Command line entry point for pancake."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from pancake.coll import io
from pancake.diagnostics import setup_verbose_logging
from pancake.runtime import DEFAULT_MAX_THREADS, ENV_THREADS, use_threads


def _add_engine_params(parser: argparse.ArgumentParser) -> None:
    engine = parser.add_argument_group("collinearity parameters")
    engine.add_argument("--multiple", type=int, default=1)
    engine.add_argument("--repeat-number", type=int, default=10)
    engine.add_argument("--over-gap", type=int, default=15)
    engine.add_argument(
        "--comparison", choices=["genomes", "chromosomes"], default="genomes"
    )
    engine.add_argument("--position", choices=["order", "end"], default="order")
    engine.add_argument("--grading", default="50,40,25")
    engine.add_argument("--mg", default="40,40")
    engine.add_argument("--gap-penalty", type=int, default=-1)
    engine.add_argument("--pvalue-min", type=float, default=1.0)
    engine.add_argument(
        "--tandem-window",
        type=int,
        default=None,
        help=(
            "tandem-array contraction window in gene-rank distance "
            "(power3 only; default 5, 0 disables)"
        ),
    )
    engine.add_argument(
        "--fdr",
        choices=["none", "bh", "bonferroni"],
        default="none",
        help=(
            "multiple-testing correction across all chr-pair blocks "
            "(power3 only); when enabled --pvalue-min is the q_min"
        ),
    )
    engine.add_argument(
        "--calibrate",
        type=int,
        default=None,
        metavar="N",
        help=(
            "run N randomized replicates and report the false-positive "
            "rate instead of a single collinearity run (power3 only)"
        ),
    )
    engine.add_argument(
        "--seed",
        type=int,
        default=0,
        help="RNG seed for --calibrate (default 0; reproducible)",
    )
    engine.add_argument(
        "--continuous-scoring",
        action="store_true",
        help=(
            "grade hits by bitscore-normalized continuous scores instead "
            "of the rank buckets (power3 only; Syntenator-style)"
        ),
    )
    engine.add_argument(
        "--coverage-report",
        action="store_true",
        help=(
            "also write <out-prefix>.coverage.tsv: per-molecule and "
            "whole-genome collinear gene fractions (power/power3 only); "
            "an assembly-quality side metric for fragmented genomes"
        ),
    )
    engine.add_argument(
        "--depth-report",
        action="store_true",
        help=(
            "also write <out-prefix>.depth.tsv: per-molecule block-depth "
            "distribution of anchored genes (power/power3 only); the "
            "MCScanX duplication-depth statistic"
        ),
    )
    engine.add_argument(
        "--transposed-report",
        action="store_true",
        help=(
            "also write <out-prefix>.transposed.tsv: duplicate pairs the "
            "blocks do not cover, classified tandem/displaced/transposed "
            "with a secondary-run epoch call (MCScanX-transposed scheme; "
            "power/power3 only, self-collinearity mode only)"
        ),
    )
    engine.add_argument(
        "--gfa-export",
        action="store_true",
        help=(
            "also write <out-prefix>.gfa: a pangenome-graph skeleton with "
            "one segment per gene (cross-genome mode merges block-paired "
            "homologs into shared segments) and one path per molecule "
            "(power/power3 only)"
        ),
    )
    engine.add_argument(
        "--tandem-length",
        type=int,
        default=None,
        help=(
            "gene-order radius for the blockinfo tandem-ratio statistic "
            "(power/power3 only; default 200, 0 disables; forced off in "
            "cross-genome mode — within-genome hits carry the evidence)"
        ),
    )
    engine.add_argument("--coverage-ratio", type=float, default=0.9)
    engine.add_argument(
        "--processes-num",
        type=int,
        default=None,
        help=(
            "worker processes for --impl sun (legacy override; defaults to "
            "-t/--threads)"
        ),
    )


def _resolve_gff_path(gff_value: str) -> Path:
    """Resolve a --gff value to a GFF3 file path."""
    direct = Path(gff_value)
    if direct.is_file():
        return direct
    raise SystemExit(f"--gff {gff_value!r} is not a readable file")


def _load_coll_inputs(args: argparse.Namespace):
    """Load the blast frame and both beds from the CLI source arguments.

    Self-collinearity mode (no second genome) drops the identity anchors
    of an all-vs-all run: they would only build the trivial diagonal
    block, which the wgdi reference engine would export as-is.
    Alignments come from a BLAST/DIAMOND outfmt-6 tabular file
    (--blast-file). Cross-genome mode then aligns the alignment's
    query/subject sides to the --gff/--gff2 order
    (:func:`pancake.coll.io.align_blast_sides`).
    """
    exclude_self = not (args.gff2 or args.bed2)

    if not args.blast_file:
        raise SystemExit(
            "--blast-file is required: PANCAKE reads alignments from a "
            "BLAST/DIAMOND outfmt-6 tabular file"
        )
    blast_pd = io.blast_from_tsv(args.blast_file, exclude_self=exclude_self)
    reference_ids = frozenset(blast_pd["gene1"]) | frozenset(blast_pd["gene2"])

    if args.bed:
        bed1 = io.read_bed(args.bed)
    elif args.gff:
        bed1 = io.bed_from_gff(_resolve_gff_path(args.gff), reference_ids=reference_ids)
    else:  # pragma: no cover - argparse enforces one source
        raise SystemExit("one of --gff or --bed is required")

    if args.bed2:
        bed2 = io.read_bed(args.bed2)
    elif args.gff2:
        bed2 = io.bed_from_gff(
            _resolve_gff_path(args.gff2), reference_ids=reference_ids
        )
    else:
        bed2 = bed1.copy()  # self-collinearity

    if args.gff2 or args.bed2:
        # Cross-genome: the alignment job's own query/subject orientation
        # is arbitrary relative to --gff/--gff2 (job selection matches the
        # genomes as an unordered pair), so align the sides here.
        try:
            blast_pd, transposed = io.align_blast_sides(blast_pd, bed1, bed2)
        except RuntimeError as error:
            raise SystemExit(str(error)) from error
        if transposed:
            print(
                "note: the alignment job's query side is the --gff2 genome; "
                "its sides were transposed to match --gff/--gff2"
            )
    return bed1, bed2, blast_pd


def _cmd_ks(args: argparse.Namespace) -> int:
    from pancake.ks import (
        CdsSource,
        KsConfig,
        build_cds_source,
        read_coll_pairs,
        run_ks,
    )

    if args.min_codons < 1:
        raise SystemExit("--min-codons must be >= 1")
    for path in args.coll:
        if not Path(path).is_file():
            raise SystemExit(f"--coll {path!r} is not a readable file")
    pairs = read_coll_pairs(args.coll)
    if not pairs:
        raise SystemExit("--coll files contain no anchor pairs")

    wanted = {pair.id1 for pair in pairs} | {pair.id2 for pair in pairs}

    def build_side(cds, fasta, gff, second: bool) -> CdsSource:
        suffix = "2" if second else ""
        for flag, value in (("--cds", cds), ("--fasta", fasta), ("--gff", gff)):
            if value and not Path(value).is_file():
                raise SystemExit(
                    f"{flag}{suffix} {value!r} is not a readable file"
                )
        if cds and (fasta or gff):
            raise SystemExit(
                f"--cds{suffix} replaces --fasta{suffix}/--gff{suffix}"
            )
        if cds:
            return build_cds_source(cds=cds, wanted_ids=wanted)
        if fasta and gff:
            return build_cds_source(fasta=fasta, gff=gff, wanted_ids=wanted)
        raise SystemExit(
            f"genome{' 2' if second else ' 1'}: provide --cds{suffix} or "
            f"both --fasta{suffix} and --gff{suffix}"
        )

    source1 = build_side(args.cds, args.fasta, args.gff, second=False)
    second_requested = bool(args.cds2 or args.fasta2 or args.gff2)
    if second_requested:
        source2 = build_side(args.cds2, args.fasta2, args.gff2, second=True)
    else:
        source2 = source1

    summary = run_ks(
        args.coll,
        source1,
        source2,
        args.out,
        config=KsConfig(min_codons=args.min_codons),
    )
    median = summary["median_ks"]
    median_text = f"{median:.4f}" if median == median else "na"
    print(
        f"ks: {summary['pairs']} pairs, {summary['computed']} with finite Ks "
        f"(median {median_text}"
        + (", sides transposed to match the inputs" if summary["swapped"] else "")
        + ")"
    )
    if summary["notes"]:
        print(
            "ks notes: "
            + ", ".join(f"{key}={value}" for key, value in summary["notes"].items())
        )
    print(f"wrote {summary['out']}")
    return 0


def _cmd_coll(args: argparse.Namespace) -> int:
    from pancake.coll import power3, powercoll, suncoll

    out_prefix = Path(args.out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    grading = tuple(int(v) for v in args.grading.split(","))
    mg = tuple(int(v) for v in args.mg.split(","))

    if args.impl == "power" and args.tandem_window:
        raise SystemExit(
            "--tandem-window applies to --impl power3; the power engine "
            "keeps the frozen WGDI-twin semantics"
        )
    if args.fdr != "none" and args.impl != "power3":
        raise SystemExit("--fdr applies to --impl power3 only")
    if args.calibrate is not None and args.impl != "power3":
        raise SystemExit("--calibrate applies to --impl power3 only")
    if args.continuous_scoring and args.impl != "power3":
        raise SystemExit("--continuous-scoring applies to --impl power3 only")
    if args.coverage_report and args.impl == "sun":
        raise SystemExit("--coverage-report applies to --impl power/power3 only")
    if args.coverage_report and args.calibrate is not None:
        raise SystemExit(
            "--coverage-report has no single run to report under --calibrate"
        )
    for flag in ("depth_report", "gfa_export"):
        if getattr(args, flag) and args.impl == "sun":
            raise SystemExit(
                f"--{flag.replace('_', '-')} applies to --impl power/power3 only"
            )
        if getattr(args, flag) and args.calibrate is not None:
            raise SystemExit(
                f"--{flag.replace('_', '-')} has no single run under --calibrate"
            )
    if args.transposed_report and args.impl == "sun":
        raise SystemExit("--transposed-report applies to --impl power/power3 only")
    if args.tandem_length is not None and args.impl == "sun":
        raise SystemExit(
            "--tandem-length applies to --impl power/power3 only; the sun "
            "reference engine writes no .blockinfo"
        )
    if args.tandem_length is not None and args.calibrate is not None:
        raise SystemExit(
            "--tandem-length sets the .blockinfo tandem-ratio radius; "
            "--calibrate writes no .blockinfo"
        )
    if args.transposed_report and (args.gff2 or args.bed2):
        raise SystemExit(
            "--transposed-report classifies within-genome duplicates; it "
            "requires self-collinearity mode (no --gff2/--bed2)"
        )
    if args.transposed_report and args.calibrate is not None:
        raise SystemExit(
            "--transposed-report has no single run to report under --calibrate"
        )

    bed1, bed2, blast_pd = _load_coll_inputs(args)

    # The tandem-ratio statistic reads within-genome paralogous hits;
    # cross-genome comparisons have none, so the column reads nan.
    cross_genome = bool(args.gff2 or args.bed2)
    tandem_length = (
        0
        if cross_genome
        else (200 if args.tandem_length is None else args.tandem_length)
    )

    common = dict(
        multiple=args.multiple,
        over_gap=args.over_gap,
        comparison=args.comparison,
        position=args.position,
        grading=grading,
        mg=mg,
        gap_penalty=args.gap_penalty,
        pvalue_min=args.pvalue_min,
    )

    if args.calibrate is not None:
        from pancake.coll.calibrate import run_calibration

        report = run_calibration(
            bed1=bed1,
            bed2=bed2,
            blast=blast_pd,
            n=args.calibrate,
            seed=args.seed,
            engine_params={
                "repeat_number": args.repeat_number,
                "tandem_window": (
                    5 if args.tandem_window is None else args.tandem_window
                ),
                "tandem_length": 0,
                "fdr_method": args.fdr,
                "continuous_scoring": args.continuous_scoring,
                **common,
            },
        )
        report_path = Path(str(out_prefix) + ".calibration.json")
        report_path.write_text(json.dumps(report, indent=2) + "\n")
        s = report["summary"]
        print(
            f"calibration: n={args.calibrate} seed={args.seed} "
            f"fdr={args.fdr} q<={args.pvalue_min} "
            f"tandem_window={report['tandem_window_collapsed']}"
        )
        print(
            f"FP rate: {s['fp_rate']:.4f} ({s['replicates_with_blocks']}/"
            f"{args.calibrate} replicates with blocks); "
            f"blocks mean {s['mean_blocks']:.2f} max {s['max_blocks']}; "
            f"anchors total {s['total_anchors']}"
        )
        print(f"report: {report_path}")
        return 0

    def _report_flags(engine, impl: str) -> None:
        """Write the optional report artefacts of a finished engine run."""
        if args.coverage_report:
            engine.coverage_report().write_csv(
                Path(str(out_prefix) + ".coverage.tsv"),
                separator="\t",
                float_precision=4,
            )
            print(f"wrote {out_prefix}.coverage.tsv")
        if args.depth_report:
            engine.depth_report().write_csv(
                Path(str(out_prefix) + ".depth.tsv"),
                separator="\t",
                float_precision=4,
            )
            print(f"wrote {out_prefix}.depth.tsv")
        if args.gfa_export:
            Path(str(out_prefix) + ".gfa").write_text(engine.gfa_export())
            print(f"wrote {out_prefix}.gfa")
        if args.transposed_report:
            from pancake.coll.transposed import run_transposed

            window = 5 if args.tandem_window is None else args.tandem_window

            def make_engine(blast_pl):
                if impl == "power3":
                    return power3.Collinearity(
                        bed1=io.to_power_bed(io.bed_to_polars(bed1)),
                        bed2=io.to_power_bed(io.bed_to_polars(bed2)),
                        blast=blast_pl,
                        repeat_number=args.repeat_number,
                        tandem_window=window,
                        fdr_method="none",
                        coverage_ratio=args.coverage_ratio,
                        continuous_scoring=args.continuous_scoring,
                        **common,
                    )
                return powercoll.Collinearity(
                    bed1=io.to_power_bed(io.bed_to_polars(bed1)),
                    bed2=io.to_power_bed(io.bed_to_polars(bed2)),
                    blast=blast_pl,
                    repeat_number=args.repeat_number,
                    **common,
                )

            report = run_transposed(make_engine, engine, window)
            report.write_csv(
                Path(str(out_prefix) + ".transposed.tsv"),
                separator="\t",
                float_precision=4,
            )
            counts: dict[str, int] = {}
            for row in report.iter_rows(named=True):
                key = f"{row['class']}/{row['epoch']}"
                counts[key] = counts.get(key, 0) + 1
            print(
                "transposed: "
                + ", ".join(f"{k}={v}" for k, v in sorted(counts.items()))
                if counts
                else "transposed: no uncovered duplicate pairs"
            )
            print(f"wrote {out_prefix}.transposed.tsv")

    if args.impl == "power":
        import polars as pl

        engine = powercoll.Collinearity(
            bed1=io.to_power_bed(io.bed_to_polars(bed1)),
            bed2=io.to_power_bed(io.bed_to_polars(bed2)),
            blast=pl.from_dicts(blast_pd.to_dict(orient="records")),
            repeat_number=args.repeat_number,
            tandem_length=tandem_length,
            skip_identity_blocks=not cross_genome,
            **common,
        )
        engine.run()
        engine.export(out_prefix.name, str(out_prefix.parent))
        print(f"wrote {out_prefix}.coll and {out_prefix}.blockinfo")
        _report_flags(engine, "power")
    elif args.impl == "power3":
        import polars as pl

        engine = power3.Collinearity(
            bed1=io.to_power_bed(io.bed_to_polars(bed1)),
            bed2=io.to_power_bed(io.bed_to_polars(bed2)),
            blast=pl.from_dicts(blast_pd.to_dict(orient="records")),
            repeat_number=args.repeat_number,
            tandem_window=5 if args.tandem_window is None else args.tandem_window,
            tandem_length=tandem_length,
            fdr_method=args.fdr,
            coverage_ratio=args.coverage_ratio,
            continuous_scoring=args.continuous_scoring,
            skip_identity_blocks=not cross_genome,
            **common,
        )
        engine.run()
        engine.export(out_prefix.name, str(out_prefix.parent))
        print(f"wrote {out_prefix}.coll and {out_prefix}.blockinfo")
        _report_flags(engine, "power3")
    else:
        engine = suncoll.Collinearity(
            bed1=bed1.copy(),
            bed2=bed2.copy(),
            blast=blast_pd.copy(),
            savefile_name=str(out_prefix),
            coverage_ratio=args.coverage_ratio,
            processes_num=args.processes_num,
            **common,
        )
        # repeat_number is a plain class attribute in the reference
        # engine (not a dataclass field), so set it on the instance.
        engine.repeat_number = args.repeat_number
        engine.run()
        print(f"wrote {out_prefix}.coll")
    return 0


def _cmd_report_atlas(args: argparse.Namespace) -> int:
    from pancake.report import render_atlas

    summary = render_atlas(
        args.run_dir, args.out, template=args.template
    )
    print(
        json.dumps(
            {
                "out": str(args.out),
                "families": summary["families"],
                "instances": summary["instances"],
                "median_columns": summary["median_columns"],
                "plain_fraction": summary["plain_fraction"],
                "span_n50_genes": summary["span_n50_genes"],
            },
            indent=2,
        )
    )
    return 0


def _cmd_report_evolution(args: argparse.Namespace) -> int:
    from pancake.report import render_evolution_report

    tree_newick = _load_tree_text(args.tree) if args.tree else None
    outgroups = _resolve_outgroup_arg(args.outgroup, args.no_outgroup)
    summary = render_evolution_report(
        args.run_dir,
        args.out,
        tree_newick=tree_newick,
        ploidy_path=args.ploidy,
        evidence_dir=args.evidence_dir,
        bed_dir=args.bed_dir,
        spanning_coll_dir=args.spanning_coll_dir,
        outgroup_recovery=args.outgroup_recovery,
        min_block_columns=args.min_block_columns,
        min_locus_columns=args.min_locus_columns,
        scaffold_genomes=tuple(args.scaffold_genomes or ()),
        scaffold_auto_detect=args.scaffold_auto_detect,
        outgroups=outgroups,
        downweight_noisy_genomes=args.downweight_noisy_genomes,
        noisy_genome_scatter_threshold=args.noisy_genome_scatter_threshold,
        satellite_interleaving_filter=args.satellite_interleaving_filter,
        sequence_evidence_tiebreak=args.sequence_evidence_tiebreak,
        evidence_permutation_seed=args.evidence_permutation_seed,
        refine_nodes=tuple(args.refine_nodes or ()),
        color_frame=args.color_frame,
        include_intermediates=not args.no_intermediates,
        panel_leaves=args.panel_leaves,
        skeleton=args.skeleton,
        skeleton_view=args.skeleton_view,
        ancestral_out=args.ancestral_out,
        root_node=args.root_node,
        svg=args.svg,
        png=args.png,
        template=args.template,
    )
    print(json.dumps(summary, indent=2))
    return 0


def _cmd_report_filmstrip(args: argparse.Namespace) -> int:
    from pancake.report import render_filmstrip

    out = render_filmstrip(args.report, args.out, template=args.template)
    print(json.dumps({"out": str(out)}, indent=2))
    return 0


def _cmd_viz(args: argparse.Namespace) -> int:
    from pancake.viz import plot_ks_histogram

    if args.kind == "ks":
        if not args.ks:
            raise SystemExit("viz ks expects at least one --ks LABEL=PATH")
        for spec in args.ks:
            if "=" not in spec:
                raise SystemExit(f"--ks expects LABEL=PATH, got {spec!r}")
            label, path = spec.split("=", 1)
            if not label or not Path(path).is_file():
                raise SystemExit(f"--ks {spec!r}: empty label or unreadable path")
        out = plot_ks_histogram(
            args.ks,
            args.out,
            ks_col=args.ks_col,
            bins=args.bins,
            min_ks=args.min_ks,
            max_ks=args.max_ks,
            log_scale=not args.linear,
            peaks=args.peaks,
            peak_prominence=args.peak_prominence,
            summary=args.summary,
            title=args.title,
            dpi=args.dpi,
            figwidth=args.figwidth,
            figheight=args.figheight,
        )
    else:  # pragma: no cover - argparse restricts choices
        raise SystemExit(f"unknown viz kind {args.kind!r}")
    print(f"wrote {out}")
    return 0


def _cmd_sim(args: argparse.Namespace) -> int:
    from pancake.sim.engine import EvolutionConfig
    from pancake.sim.observation import ObservationConfig
    from pancake.sim.run import run_scenario
    from pancake.sim.sequence import SequenceConfig

    cfg = EvolutionConfig(
        num_species=args.species,
        num_ancestor_chromosomes=args.chromosomes,
        min_genes_per_chr=args.min_genes,
        max_genes_per_chr=args.max_genes,
        inversion_prob=args.inversion_prob,
        rct_prob=args.rct_prob,
        ncf_prob=args.ncf_prob,
        eej_prob=args.eej_prob,
        fission_prob=args.fission_prob,
        its_prob=args.its_prob,
        wgd_probability=args.wgd_prob,
        force_wgd_nodes=args.force_wgd or [],
        outgroup=not args.no_outgroup,
        centromere=not args.no_centromere,
    )
    seq_cfg = SequenceConfig(
        gene_len_mean=args.gene_len,
        spacer_mean=args.spacer_len,
        telomere_motif=args.telomere_motif,
        telomere_repeats=args.telomere_repeats,
    )
    obs_cfg = ObservationConfig(
        divergence_rate=args.divergence,
        its_loss_prob=args.its_loss,
        its_degrade_prob=args.its_degrade,
        telomere_trim_prob=args.telomere_trim,
        its_noise_count=args.its_noise,
        gene_missing_rate=args.gene_missing,
        fragment_breaks_per_mbp=args.fragment_breaks,
        chimera_rate=args.chimera,
        telomere_motif=args.telomere_motif,
    )
    summary = run_scenario(cfg, seq_cfg, args.seed, args.out, obs_cfg=obs_cfg)
    edits = sum(summary["observation_edits"].values())
    print(
        f"sim: {summary['root_chromosomes']} protochromosomes, "
        f"{summary['root_genes']} root genes, "
        f"{len(summary['leaves'])} species, "
        f"{summary['n_events']} events "
        f"({', '.join(f'{k}={v}' for k, v in sorted(summary['event_counts'].items()))}), "
        f"WGD at {summary['wgd_nodes'] or 'none'}, "
        f"observation edits {edits}"
    )
    print(f"wrote scenario to {args.out}/ (truth channel in {args.out}/truth/)")
    return 0


def _cmd_mockblast(args: argparse.Namespace) -> int:
    from pancake.sim.mockblast import (
        gene_sequences,
        homology_pairs,
        homology_pairs_fuzzy,
        write_blast_tsv,
    )

    seqs_a = gene_sequences(args.fasta, args.gff)
    if args.fasta2 and args.gff2:
        seqs_b = gene_sequences(args.fasta2, args.gff2)
    else:
        seqs_b = None
    if args.fuzzy:
        pairs = homology_pairs_fuzzy(
            seqs_a, seqs_b, min_shared=args.min_shared
        )
    else:
        pairs = homology_pairs(seqs_a, seqs_b)
    write_blast_tsv(args.out, pairs)
    mode = "self" if seqs_b is None else f"{args.fasta} vs {args.fasta2}"
    suffix = " (fuzzy)" if args.fuzzy else ""
    print(f"mockblast: {len(pairs)} pairs ({mode}){suffix} -> {args.out}")
    return 0


def _cmd_evidence(args: argparse.Namespace) -> int:
    from pancake.contracts import write_run_manifest
    from pancake.evidence import (
        CENTROMERE_COLUMNS,
        ITS_COLUMNS,
        EvidenceConfig,
        scan_genome,
        write_arrays_tsv,
        write_assembly_qc,
        write_telomeres_bed,
    )

    cfg = EvidenceConfig(
        telomere_motif=args.telomere_motif,
        telomere_min_units=args.telomere_min_units,
        its_min_units=args.its_min_units,
        its_min_exact_units=args.its_min_exact_units,
        its_max_unit_mismatch=args.its_max_unit_mismatch,
        its_min_purity=args.its_min_purity,
        its_degraded=not args.no_its_degraded,
        de_novo_h2h=not args.no_de_novo_h2h,
        cen_monomer=args.cen_monomer.upper() if args.cen_monomer else None,
        cen_de_novo=not args.no_cen_de_novo,
        cen_period_min=args.cen_period_min,
        cen_period_max=args.cen_period_max,
        assembly_level=args.assembly_level,
        genome_label=args.label,
    )
    report = scan_genome(
        args.fasta,
        cfg,
        bed_path=args.bed,
        chr_map=args.chr_map,
        bed_chromosomes_only=bool(args.bed_chromosomes_only),
    )
    write_telomeres_bed(report, str(args.out_prefix) + ".telomeres.bed")
    write_arrays_tsv(
        report.its(), str(args.out_prefix) + ".its_candidates.tsv", ITS_COLUMNS, args.label
    )
    write_arrays_tsv(
        report.centromeres(),
        str(args.out_prefix) + ".centromere_candidates.tsv",
        CENTROMERE_COLUMNS,
        args.label,
    )
    write_assembly_qc(report, str(args.out_prefix) + ".assembly_qc.tsv")
    manifest_inputs = [args.fasta]
    if args.bed:
        manifest_inputs.append(args.bed)
    if args.chr_map:
        manifest_inputs.append(args.chr_map)
    write_run_manifest(
        str(args.out_prefix) + ".manifest.json",
        command="pancake evidence",
        params={k: v for k, v in vars(args).items() if k != "func"},
        inputs=manifest_inputs,
        outputs=[
            str(args.out_prefix) + suffix
            for suffix in (
                ".telomeres.bed",
                ".its_candidates.tsv",
                ".centromere_candidates.tsv",
                ".assembly_qc.tsv",
            )
        ],
    )
    print(
        f"evidence: {args.label} — telomeres {len(report.telomeres())}, "
        f"ITS {len(report.its())}, centromere candidates "
        f"{len(report.centromeres())}, chromosomes {len(report.qc)}"
    )
    print(f"wrote {args.out_prefix}.{{telomeres.bed,its_candidates,centromere_candidates,assembly_qc}}.*")
    return 0


def _cmd_kar_bridge(args: argparse.Namespace) -> int:
    from pancake.ancestral import (
        reconstruct_multigenome_karyotypes,
        write_multigenome_ancestral,
    )

    outgroups = _resolve_outgroup_arg(args.outgroup, args.no_outgroup)
    tree_newick = _load_tree_text(args.tree) if args.tree else None
    result = reconstruct_multigenome_karyotypes(
        args.run_dir,
        tree_newick=tree_newick,
        ploidy_path=args.ploidy,
        evidence_dir=args.evidence_dir,
        bed_dir=args.bed_dir,
        spanning_coll_dir=args.spanning_coll_dir,
        outgroup_recovery=args.outgroup_recovery,
        color_frame=args.color_frame,
        min_msu_columns=args.min_block_columns,
        min_locus_msu_columns=args.min_locus_columns,
        min_locus_msu_fraction=args.min_locus_msu_fraction,
        scaffold_genomes=tuple(args.scaffold_genomes or ()),
        scaffold_auto_detect=args.scaffold_auto_detect,
        outgroups=outgroups,
        downweight_noisy_genomes=args.downweight_noisy_genomes,
        noisy_genome_scatter_threshold=args.noisy_genome_scatter_threshold,
        satellite_interleaving_filter=args.satellite_interleaving_filter,
        sequence_evidence_tiebreak=args.sequence_evidence_tiebreak,
        evidence_permutation_seed=args.evidence_permutation_seed,
        refine_nodes=tuple(args.refine_nodes or ()),
        include_intermediates=args.include_intermediates,
        panel_leaves=args.panel_leaves,
        skeleton=args.skeleton,
        skeleton_view=args.skeleton_view,
    )
    written = write_multigenome_ancestral(result, args.out)
    for name, path in written.items():
        print(f"{name}\t{path}")
    skeleton = result.meta.get("skeleton")
    if skeleton:
        print(
            f"skeleton\tview={skeleton['view_node_id']}\t"
            f"evidence={skeleton['evidence']}\t"
            f"blocks={skeleton['audit']['alphabet_size']}\t"
            f"unassessed_leaves={len(skeleton['unassessed_leaves'])}"
        )
    return 0


def _cmd_provenance(args: argparse.Namespace) -> int:
    from pancake.contracts import (
        count_verified_manifest_records,
        format_run_manifest,
        verify_run_manifest,
    )

    path = Path(args.manifest)
    try:
        manifest = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        print(f"provenance: cannot read {path}: {exc}", file=sys.stderr)
        return 2
    if not isinstance(manifest, dict):
        print(f"provenance: {path} is not a manifest object", file=sys.stderr)
        return 2
    print(format_run_manifest(manifest))
    if args.verify:
        issues = verify_run_manifest(manifest, base_dir=path.resolve().parent)
        if issues:
            print("\nverification: FAILED")
            for issue in issues:
                print(f"  {issue}")
            return 1
        checked_inputs, checked_outputs = count_verified_manifest_records(manifest)
        print(
            f"\nverification: OK ({checked_inputs} inputs, "
            f"{checked_outputs} outputs matched)"
        )
    return 0


def _attach_threads_option(
    parser: argparse.ArgumentParser, *, is_root: bool = False
) -> None:
    """Attach global ``-t/--threads`` to a parser and all nested subparsers.

    Subparsers use ``default=argparse.SUPPRESS`` so a value passed before
    the subcommand (``pancake -t 8 ks ...``) is preserved unless overridden
    after the subcommand (``pancake ks -t 8 ...``).
    """
    help_text = (
        f"worker threads (0 = all available CPUs; default: "
        f"{ENV_THREADS} env var or min({DEFAULT_MAX_THREADS}, available CPUs))"
    )
    parser.add_argument(
        "-t",
        "--threads",
        type=int,
        default=None if is_root else argparse.SUPPRESS,
        metavar="N",
        help=help_text,
    )
    for action in parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            for subparser in action.choices.values():
                _attach_threads_option(subparser, is_root=False)


def _attach_verbose_option(
    parser: argparse.ArgumentParser, *, is_root: bool = False
) -> None:
    """Attach repeatable ``-v/--verbose`` to a parser and all nested subparsers.

    Mirrors ``_attach_threads_option``: subparsers use
    ``default=argparse.SUPPRESS`` so a value passed before the subcommand
    (``pancake -vv multigenome ...``) is preserved unless overridden after it.
    """
    parser.add_argument(
        "-v",
        "--verbose",
        action="count",
        default=0 if is_root else argparse.SUPPRESS,
        help=(
            "diagnostics on stderr; repeat for detail: -v stage summaries, "
            "-vv counters and RSS, -vvv per-pair/per-file trace"
        ),
    )
    for action in parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            for subparser in action.choices.values():
                _attach_verbose_option(subparser, is_root=False)


def _add_ancestral_common_args(parser: argparse.ArgumentParser) -> None:
    """Attach shared ancestral-reconstruction options to kar-bridge and report evolution."""
    parser.add_argument("--run-dir", required=True, help="multigenome run directory")
    parser.add_argument(
        "--tree",
        "--tree-newick",
        dest="tree",
        help="species tree Newick file or literal Newick string (default: run manifest)",
    )
    parser.add_argument("--ploidy", help="ploidy annotation TSV")
    parser.add_argument("--evidence-dir", help="sequence-evidence directory")
    parser.add_argument(
        "--bed-dir",
        help=(
            "simplified-GFF bed directory for sequence-evidence coordinate mapping "
            "(auto-discovered when omitted)"
        ),
    )
    parser.add_argument(
        "--sequence-evidence-tiebreak",
        action=argparse.BooleanOptionalAction,
        default=False,
        help=(
            "polarize exact D1 fission|eej Sankoff ties when composite "
            "ITS+telomere fusion-scar evidence certifies a derived EEJ (opt-in)"
        ),
    )
    parser.add_argument(
        "--spanning-coll-dir",
        help="coll directory for positive-only directed outgroup spanning arbitration",
    )
    parser.add_argument(
        "--outgroup-recovery",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="recover raw directed adjacencies only through strict node-relative outgroup spanning",
    )
    parser.add_argument(
        "--min-block-columns",
        "--min-msu-columns",
        dest="min_block_columns",
        type=int,
        default=120,
        help="minimum total reference columns per macro-block (default: 120)",
    )
    parser.add_argument(
        "--min-locus-columns",
        "--min-locus-msu-columns",
        dest="min_locus_columns",
        type=int,
        default=None,
        help=(
            "minimum columns per leaf locus "
            "(default: auto-coupled min(45, max(5, min_block_columns // 2)))"
        ),
    )
    parser.add_argument(
        "--scaffold-genomes",
        "--draft-genomes",
        dest="scaffold_genomes",
        nargs="+",
        default=None,
        help="genome labels explicitly treated as scaffold/draft assemblies (contiguous route)",
    )
    parser.add_argument(
        "--scaffold-auto-detect",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="automatically detect fragmented scaffold assemblies (default: on)",
    )
    parser.add_argument(
        "--outgroup",
        nargs="+",
        default=None,
        help="explicit basal outgroup genome label(s), overriding tree-asymmetry inference",
    )
    parser.add_argument(
        "--no-outgroup",
        action="store_true",
        default=False,
        help="disable basal outgroup inference (treat all leaves as ingroup)",
    )
    parser.add_argument(
        "--downweight-noisy-genomes",
        action="store_true",
        default=False,
        help="downweight misassembled pseudo-chromosome drafts flagged by structural assembly QC (opt-in)",
    )
    parser.add_argument(
        "--noisy-genome-scatter-threshold",
        type=float,
        default=0.15,
        help="conserved-block inter-chromosomal scatter rate threshold for noisy pseudo-chromosome QC (default: 0.15)",
    )
    parser.add_argument(
        "--satellite-interleaving-filter",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="abstract small A-B-A micro-inversion satellites from conserved trunks (contiguous route, default: on)",
    )
    parser.add_argument(
        "--refine-nodes",
        nargs="+",
        default=None,
        help="internal node label(s) for node-scoped alphabet refinement (contiguous route)",
    )
    parser.add_argument(
        "--evidence-permutation-seed",
        type=int,
        default=0,
        help="RNG seed for non-breakpoint sequence-evidence permutation calibration (default: 0)",
    )
    parser.add_argument("--color-frame", default="auto")
    parser.add_argument(
        "--panel-leaves",
        nargs="+",
        help="restrict the reconstruction to these leaf genomes (panel view)",
    )
    parser.add_argument(
        "--skeleton",
        choices=["contiguous", "msu", "hierarchical"],
        default="contiguous",
        help=(
            "reconstruction route: contiguous (directed macro-blocks, default), "
            "msu (frozen legacy), or hierarchical (legacy + top-down skeleton)"
        ),
    )
    parser.add_argument(
        "--skeleton-view",
        default="root",
        help='hierarchical-block view id: "root" or internal node name',
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="pancake", description="PAN-Chromosome Ancestor Karyotype Engine"
    )
    sub = parser.add_subparsers(dest="command", required=True)

    coll = sub.add_parser(
        "coll", help="genome collinearity blocks from GFF3 + BLAST tabular hits"
    )
    source = coll.add_mutually_exclusive_group(required=True)
    source.add_argument("--gff", help="annotation GFF3 path")
    source.add_argument("--bed", help="pre-built simplified-GFF bed TSV")
    source2 = coll.add_mutually_exclusive_group(required=False)
    source2.add_argument("--gff2", help="second genome GFF3 path (default: --gff)")
    source2.add_argument("--bed2", help="second genome bed TSV (default: --bed)")
    coll.add_argument(
        "--blast-file",
        required=True,
        help="BLAST outfmt-6 tabular file (query, subject, ..., evalue, bitscore)",
    )
    coll.add_argument(
        "--impl",
        choices=["power", "power3", "sun"],
        default="power",
        help=(
            "power: Polars fast engine with frozen WGDI-twin semantics; "
            "power3: MCScanX-style tandem contraction + reference "
            "p-value semantics; sun: WGDI-compatible reference"
        ),
    )
    coll.add_argument(
        "--out-prefix",
        required=True,
        help="output path prefix; .coll (and .blockinfo for --impl power/power3) follow it",
    )
    _add_engine_params(coll)
    coll.set_defaults(func=_cmd_coll)

    ks = sub.add_parser(
        "ks",
        help=(
            "pairwise Ks/Ka (Nei-Gojobori 1986) for collinear anchor "
            "pairs; writes a WGDI -ks compatible id1/id2/ka_NG86/ks_NG86 "
            "table for multigenome and viz ks"
        ),
    )
    ks.add_argument("--fasta", help="genome 1 FASTA (CDS extracted with --gff)")
    ks.add_argument("--gff", help="genome 1 GFF3/annotation")
    ks.add_argument(
        "--cds",
        help="genome 1 CDS FASTA keyed by gene id (alternative to --fasta/--gff)",
    )
    ks.add_argument("--fasta2", help="genome 2 FASTA (default: genome 1)")
    ks.add_argument("--gff2", help="genome 2 GFF3/annotation")
    ks.add_argument(
        "--cds2",
        help="genome 2 CDS FASTA (default: --cds, or --fasta2/--gff2)",
    )
    ks.add_argument(
        "--coll",
        action="append",
        required=True,
        help=".coll file whose anchor pairs are measured; repeatable",
    )
    ks.add_argument(
        "--min-codons",
        type=int,
        default=30,
        help=(
            "minimum usable codon pairs after gap/stop removal "
            "(default 30; shorter pairs keep counts but report NaN)"
        ),
    )
    ks.add_argument("--out", required=True, help="output Ks table TSV")
    ks.set_defaults(func=_cmd_ks)

    kbridge = sub.add_parser(
        "kar-bridge",
        help=(
            "reconstruct per-node ancestral karyotypes and branch events from "
            "a pancake multigenome run (default: contiguous directed macro-blocks), "
            "writing karyotype_evolution.json, node/branch TSVs, and run_manifest.json"
        ),
    )
    _add_ancestral_common_args(kbridge)
    kbridge.add_argument("--out", required=True, help="output directory")
    kbridge.add_argument("--min-locus-msu-fraction", type=float, default=0.25)
    kbridge.add_argument(
        "--include-intermediates",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="include branch-intermediate states in output (default: on)",
    )
    kbridge.add_argument(
        "--no-intermediates",
        action="store_false",
        dest="include_intermediates",
        default=argparse.SUPPRESS,
        help=argparse.SUPPRESS,
    )
    kbridge.set_defaults(func=_cmd_kar_bridge)

    report = sub.add_parser(
        "report",
        help=(
            "write native self-contained HTML reports from a multigenome "
            "run: backbone QC atlas, karyotype evolution, and the branch "
            "intermediate filmstrip"
        ),
    )
    report_sub = report.add_subparsers(dest="report_kind", required=True)

    report_atlas = report_sub.add_parser(
        "atlas",
        help=(
            "anchor-block QC atlas; also writes <out>.summary.json and "
            "<out>.coverage_gaps.tsv next to the HTML"
        ),
    )
    report_atlas.add_argument("--run-dir", required=True)
    report_atlas.add_argument("--out", required=True, help="output HTML path")
    report_atlas.add_argument(
        "--template", help="custom template containing __ATLAS_DATA__"
    )
    report_atlas.set_defaults(func=_cmd_report_atlas)

    report_evolution = report_sub.add_parser(
        "evolution",
        help=(
            "interactive karyotype-evolution report; ancestral TSVs/JSON "
            "default to <run-dir>/ancestral"
        ),
    )
    _add_ancestral_common_args(report_evolution)
    report_evolution.add_argument("--out", required=True, help="output HTML path")
    report_evolution.add_argument(
        "--no-intermediates",
        action="store_true",
        help="omit branch-intermediate states from the report",
    )
    report_evolution.add_argument(
        "--ancestral-out",
        help="ancestral output dir (default: <run-dir>/ancestral)",
    )
    report_evolution.add_argument(
        "--root-node", help="node name to place at the centre of static figures"
    )
    report_evolution.add_argument("--svg", help="also write a static SVG tree")
    report_evolution.add_argument("--png", help="also write a static PNG tree")
    report_evolution.add_argument(
        "--template", help="custom template containing __KARYO_DATA__"
    )
    report_evolution.set_defaults(func=_cmd_report_evolution)

    report_filmstrip = report_sub.add_parser(
        "filmstrip",
        help=(
            "event-choreographed karyotype-evolution animation built from an "
            "evolution HTML report or karyotype_evolution.json"
        ),
    )
    report_filmstrip.add_argument(
        "--report",
        required=True,
        help="evolution HTML report or karyotype_evolution.json to read",
    )
    report_filmstrip.add_argument(
        "--out", required=True, help="output HTML path"
    )
    report_filmstrip.add_argument(
        "--template", help="custom template containing __KARYO_DATA__"
    )
    report_filmstrip.set_defaults(func=_cmd_report_filmstrip)

    viz = sub.add_parser(
        "viz",
        help="render Ks-histogram figures",
    )
    viz.add_argument("kind", choices=["ks"], help="which figure kind to render")
    viz.add_argument(
        "--ks",
        action="append",
        metavar="LABEL=PATH",
        help="Ks table for the ks histogram (repeatable)",
    )
    viz.add_argument("--ks-col", default="ks_NG86", help="Ks column (default ks_NG86)")
    viz.add_argument("--bins", type=int, default=100, help="histogram bins (default 100)")
    viz.add_argument("--min-ks", type=float, default=1e-3, help="lower Ks bound (default 0.001)")
    viz.add_argument("--max-ks", type=float, default=10.0, help="upper Ks bound (default 10)")
    viz.add_argument("--linear", action="store_true", help="linear Ks scale instead of log10")
    viz.add_argument("--peaks", type=int, default=1, help="peaks annotated per label (default 1)")
    viz.add_argument("--peak-prominence", type=float, default=0.05)
    viz.add_argument("--summary", help="write the per-label peak summary TSV")
    viz.add_argument("--title", help="figure title (ks kind)")
    viz.add_argument("--figwidth", type=float, default=7.0)
    viz.add_argument("--figheight", type=float, default=4.5)
    viz.add_argument("--out", required=True, help="output PNG path")
    viz.add_argument("--dpi", type=int, default=200)
    viz.set_defaults(func=_cmd_viz)

    sim = sub.add_parser(
        "sim",
        help=(
            "simulate a karyotype radiation and realize it as FASTA/GFF3 "
            "genomes with telomere/centromere motifs (ground truth included)"
        ),
    )
    sim.add_argument("--out", required=True, help="scenario output directory")
    sim.add_argument("--seed", type=int, default=7, help="RNG seed (default 7)")
    sim.add_argument(
        "--species", type=int, default=6, help="number of extant species (default 6)"
    )
    sim.add_argument(
        "--chromosomes",
        type=int,
        default=7,
        help="number of protochromosomes at the root (default 7)",
    )
    sim.add_argument("--min-genes", type=int, default=40, help="min genes per protochromosome")
    sim.add_argument("--max-genes", type=int, default=120, help="max genes per protochromosome")
    sim.add_argument("--inversion-prob", type=float, default=0.8)
    sim.add_argument("--rct-prob", type=float, default=0.4)
    sim.add_argument("--ncf-prob", type=float, default=0.2)
    sim.add_argument("--eej-prob", type=float, default=0.3)
    sim.add_argument("--fission-prob", type=float, default=0.1)
    sim.add_argument(
        "--its-prob",
        type=float,
        default=0.5,
        help="probability that a fusion junction keeps an interstitial "
        "telomere scar (default 0.5)",
    )
    sim.add_argument("--wgd-prob", type=float, default=0.15)
    sim.add_argument(
        "--force-wgd",
        action="append",
        help="node name to force a WGD on (repeatable)",
    )
    sim.add_argument("--no-outgroup", action="store_true")
    sim.add_argument("--no-centromere", action="store_true")
    sim.add_argument("--gene-len", type=int, default=1000, help="mean gene length bp")
    sim.add_argument("--spacer-len", type=int, default=300, help="mean spacer length bp")
    sim.add_argument("--telomere-motif", default="TTTAGGG", help="telomere repeat motif")
    sim.add_argument(
        "--telomere-repeats", type=int, default=300, help="telomere array repeat count"
    )
    # ---- observation-error layer (§2.2 layer 2) ----
    sim.add_argument(
        "--divergence",
        type=float,
        default=0.0,
        help="per-base substitution rate in gene bodies, per genome",
    )
    sim.add_argument(
        "--its-loss",
        type=float,
        default=0.0,
        help="probability a true fusion scar is wiped from the sequence",
    )
    sim.add_argument(
        "--its-degrade",
        type=float,
        default=0.0,
        help="probability a true fusion scar is shortened to a 3-unit remnant",
    )
    sim.add_argument(
        "--telomere-trim",
        type=float,
        default=0.0,
        help="probability a terminal array collapses below calling threshold",
    )
    sim.add_argument(
        "--its-noise",
        type=int,
        default=0,
        help="non-fusion internal telomere arrays inserted per genome",
    )
    sim.add_argument(
        "--gene-missing",
        type=float,
        default=0.0,
        help="annotation dropout rate (sequence stays, mRNA row gone)",
    )
    sim.add_argument(
        "--fragment-breaks",
        type=float,
        default=0.0,
        help="expected scaffold breaks per Mb (fragmented assembly)",
    )
    sim.add_argument(
        "--chimera",
        type=float,
        default=0.0,
        help="probability of one chimeric head-to-tail join per genome",
    )
    sim.set_defaults(func=_cmd_sim)

    mb = sub.add_parser(
        "mockblast",
        help=(
            "exact-sequence homology table for simulated genomes (BLAST "
            "outfmt-6 shape; closed-loop testing only)"
        ),
    )
    mb.add_argument("--fasta", required=True, help="first genome FASTA")
    mb.add_argument("--gff", required=True, help="first genome GFF3")
    mb.add_argument("--fasta2", help="second genome FASTA (default: self mode)")
    mb.add_argument("--gff2", help="second genome GFF3 (default: self mode)")
    mb.add_argument("--out", required=True, help="output outfmt-6 tabular path")
    mb.add_argument(
        "--fuzzy",
        action="store_true",
        help="sampled k-mer voting for diverged sequences (observation layer)",
    )
    mb.add_argument(
        "--min-shared",
        type=int,
        default=2,
        help="--fuzzy: min shared sampled k-mers per pair (default 2)",
    )
    mb.set_defaults(func=_cmd_mockblast)
    ev = sub.add_parser(
        "evidence",
        help=(
            "scan one genome for terminal telomere arrays, interstitial "
            "telomere candidates, centromere candidates and assembly QC "
            "(observations only — never event verdicts)"
        ),
    )
    ev.add_argument("--fasta", required=True, help="genome FASTA (plain or .gz)")
    ev.add_argument("--label", default="genome", help="genome label for reports")
    ev.add_argument("--bed", help="simplified-GFF bed TSV (adds gene counts to QC)")
    ev.add_argument(
        "--chr-map",
        help=(
            "optional 2-column TSV or NCBI assembly_report.txt mapping raw "
            "FASTA sequence IDs to canonical BED chromosome labels"
        ),
    )
    ev.add_argument(
        "--bed-chromosomes-only",
        action="store_true",
        help=(
            "scan only chromosomes present in --bed (or mapped targets in "
            "--chr-map), skipping unplaced scaffolds and organellar contigs"
        ),
    )
    ev.add_argument(
        "--telomere-motif",
        default="TTTAGGG",
        help=(
            "telomere repeat motif, preset (plant|vertebrate|animal|insect|nematode|ciliate), "
            "or 'auto' for N-cap-tolerant inference with de novo 5–12 bp terminal repeat fallback "
            "(default: TTTAGGG)"
        ),
    )
    ev.add_argument(
        "--telomere-min-units",
        type=int,
        default=5,
        help="min total units for a terminal array to count as present (default: 5)",
    )
    ev.add_argument(
        "--its-min-units",
        type=int,
        default=4,
        help="min total units for an internal ITS candidate (default: 4)",
    )
    ev.add_argument(
        "--its-min-exact-units",
        type=int,
        default=2,
        help="min exact motif units required inside an internal ITS candidate (default: 2)",
    )
    ev.add_argument(
        "--its-max-unit-mismatch",
        type=int,
        default=1,
        help="mismatches tolerated per unit when extending degenerate ITS (default: 1)",
    )
    ev.add_argument(
        "--its-min-purity",
        type=float,
        default=0.50,
        help="min exact-unit fraction for internal ITS candidates (default: 0.50)",
    )
    ev.add_argument(
        "--no-its-degraded",
        action="store_true",
        help="disable indel-tolerant degraded ITS recovery and fragment stitching",
    )
    ev.add_argument(
        "--no-de-novo-h2h",
        action="store_true",
        help="disable motif-free de novo head-to-head inverted repeat scar discovery",
    )
    ev.add_argument(
        "--cen-monomer",
        help="known centromeric satellite monomer (e.g. CEN180); optional when "
        "de novo satellite discovery is enabled",
    )
    ev.add_argument(
        "--no-cen-de-novo",
        action="store_true",
        help="disable genome-wide de novo tandem-satellite discovery",
    )
    ev.add_argument(
        "--cen-period-min",
        type=int,
        default=50,
        help="minimum monomer length (bp) for de novo satellite discovery",
    )
    ev.add_argument(
        "--cen-period-max",
        type=int,
        default=400,
        help="maximum monomer length (bp) for de novo satellite discovery",
    )
    ev.add_argument(
        "--assembly-level",
        choices=["chromosome", "complete_genome", "scaffold", "contig"],
        help=(
            "assembly level: a missing terminal array is 'absent' only at "
            "chromosome/complete_genome level, otherwise 'unknown'"
        ),
    )
    ev.add_argument("--out-prefix", required=True, help="output path prefix")
    ev.set_defaults(func=_cmd_evidence)

    prov = sub.add_parser(
        "provenance",
        help=(
            "print a run manifest as plain text (no JSON braces); "
            "--verify also checks recorded input/output sha256 digests"
        ),
    )
    prov.add_argument("manifest", help="run manifest JSON path")
    prov.add_argument(
        "--verify",
        action="store_true",
        help="verify recorded input/output sha256 digests",
    )
    prov.set_defaults(func=_cmd_provenance)

    pairs_p = sub.add_parser(
        "pairs",
        help=(
            "plan or audit sparse/full pairwise comparison graphs from BED "
            "contiguity stats, optional species tree, and optional ploidy table"
        ),
    )
    pairs_p.add_argument(
        "--beds-dir",
        help="directory of <genome>.bed simplified-GFF files",
    )
    pairs_p.add_argument(
        "--panel-tsv",
        help="panel TSV with 'label' and 'bed' columns (literal text labels)",
    )
    pairs_p.add_argument(
        "--bed",
        action="append",
        default=[],
        metavar="LABEL=PATH",
        help="explicit genome BED mapping (repeatable)",
    )
    pairs_p.add_argument(
        "--strategy",
        choices=["auto", "full", "no_scaff_noself", "clade_hub", "tree_free_hub_knn"],
        default="auto",
        help=(
            "pairing strategy (default auto: no_scaff_noself for N<=12, "
            "clade_hub with --tree or tree_free_hub_knn without for N>12)"
        ),
    )
    pairs_p.add_argument(
        "--tree",
        help="rooted species tree Newick file or string (required for clade_hub)",
    )
    pairs_p.add_argument(
        "--ploidy",
        help="ploidy/WGD annotation TSV (preserves self-pairs for polyploid genomes)",
    )
    pairs_p.add_argument(
        "--wgd-genome",
        action="append",
        default=[],
        help="explicit polyploid/WGD genome label whose self-pair is preserved (repeatable)",
    )
    pairs_p.add_argument(
        "--scaffold-threshold",
        type=int,
        default=60,
        help="BED L95 sequence-count threshold above which an assembly is classified as scaffold (default 60)",
    )
    pairs_p.add_argument(
        "--scaffold-genomes",
        "--draft-genomes",
        dest="scaffold_genomes",
        nargs="+",
        default=None,
        help="explicit genome labels treated as scaffold/draft assemblies",
    )
    pairs_p.add_argument(
        "--panel-scaffold-detect",
        action="store_true",
        default=False,
        help="additionally apply unified panel-level contiguity scaffold detection over diploid BED counts",
    )
    pairs_p.add_argument(
        "--outgroup",
        nargs="+",
        default=None,
        help="explicit basal outgroup genome label(s) for spanning-edge protection",
    )
    pairs_p.add_argument(
        "--no-outgroup",
        action="store_true",
        default=False,
        help="disable automatic basal outgroup inference when planning/auditing pairs",
    )
    pairs_p.add_argument(
        "--local-k",
        type=int,
        default=2,
        help="clade_hub local chr-level phylogenetic neighbors per non-hub (default 2)",
    )
    pairs_p.add_argument(
        "--target-hubs",
        type=int,
        default=None,
        help="clade_hub target hub clique size (default adaptive)",
    )
    pairs_p.add_argument(
        "--no-universal-anchor",
        action="store_true",
        help="clade_hub: omit universal H0 star (allows Diam<=3 instead of Diam<=2)",
    )
    pairs_p.add_argument(
        "--span-reps",
        type=int,
        default=2,
        help="clade_hub: chr-level reps per sister clade for stem outgroup spanning (default 2)",
    )
    pairs_p.add_argument(
        "--stage2-coll-dir",
        help=(
            "tree_free_hub_knn Stage 2: directory of Stage-1 H0 .coll files "
            "(computes synteny-Jaccard kNN + farthest-point landmark clique)"
        ),
    )
    pairs_p.add_argument(
        "--stage2-k",
        type=int,
        default=3,
        help="tree_free_hub_knn Stage 2 nearest chr-level neighbors (default 3)",
    )
    pairs_p.add_argument(
        "--n-landmarks",
        type=int,
        default=None,
        help="tree_free_hub_knn Stage 2 farthest-point landmark count (default adaptive)",
    )
    pairs_p.add_argument(
        "--hub-genome",
        default=None,
        help="explicit H0 hub genome label for tree_free_hub_knn (default highest contiguity)",
    )
    pairs_p.add_argument(
        "--audit-pairs",
        help="audit an existing pair plan TSV/JSON instead of generating a new plan",
    )
    pairs_p.add_argument(
        "--out",
        help="output pair plan path (.tsv or .json)",
    )
    pairs_p.add_argument(
        "--out-json",
        help="optional companion JSON audit/plan path when --out is TSV",
    )
    pairs_p.set_defaults(func=_cmd_pairs)

    dmnd = sub.add_parser(
        "diamond",
        help=(
            "fast Arch-A balanced target-batched 4-col streaming DIAMOND "
            "protein search producing blast_from_tsv-compatible {A}__{B}.tsv files"
        ),
    )
    dmnd.add_argument(
        "--proteins-dir",
        help="directory of per-genome protein FASTAs (<genome>.faa/.fa/.pep[.gz])",
    )
    dmnd.add_argument(
        "--panel-tsv",
        help="panel TSV with 'label' and 'protein' columns (literal text labels)",
    )
    dmnd.add_argument(
        "--protein",
        action="append",
        default=[],
        metavar="LABEL=PATH",
        help="explicit genome protein FASTA mapping (repeatable)",
    )
    dmnd.add_argument(
        "--pairs",
        help=(
            "pair plan TSV/JSON (e.g. from 'pancake pairs'); when omitted, "
            "runs all pairs A <= B (use --no-diploid-self to skip diploid self-pairs)"
        ),
    )
    dmnd.add_argument(
        "--no-diploid-self",
        action="store_true",
        help="when --pairs is omitted, drop self-pairs for non-WGD genomes",
    )
    dmnd.add_argument(
        "--out-dir",
        required=True,
        help="output directory for atomic {A}__{B}.tsv alignment files",
    )
    dmnd.add_argument(
        "--preset",
        choices=["fast", "mid-sensitive", "sensitive"],
        default="fast",
        help=(
            "DIAMOND sensitivity preset (default fast: -k 5 diploid / auto -k 10 WGD; "
            "mid-sensitive/sensitive: -k 10)"
        ),
    )
    dmnd.add_argument(
        "-k",
        "--max-target-seqs",
        type=int,
        default=None,
        help="explicit -k max target seqs per query (default: auto 5 diploid fast, 10 WGD/mid-sensitive/sensitive)",
    )
    dmnd.add_argument(
        "--has-wgd",
        action="store_true",
        help="panel has WGD/polyploidy (auto-upgrades fast preset -k to 10)",
    )
    dmnd.add_argument(
        "--wgd-genome",
        action="append",
        default=[],
        help="polyploid/WGD genome label (auto-upgrades batches touching it to -k 10; repeatable)",
    )
    dmnd.add_argument(
        "--ploidy",
        help="optional ploidy/WGD TSV to auto-detect WGD genomes for -k 10 upgrade",
    )
    dmnd.add_argument(
        "--tree",
        help="optional species tree Newick file or string to propagate --ploidy events to leaves",
    )
    dmnd.add_argument(
        "-e",
        "--evalue",
        type=float,
        default=1e-5,
        help="maximum e-value threshold (default 1e-5)",
    )
    dmnd.add_argument(
        "--orientation",
        choices=["target", "balanced"],
        default="target",
        help="target batch grouping orientation (target: group by B for A<=B; balanced: load-balanced undirected orientation)",
    )
    dmnd.add_argument(
        "--workers",
        type=int,
        default=None,
        help="concurrent target-batch workers (default auto from -t/--threads)",
    )
    dmnd.add_argument(
        "--threads-per-worker",
        type=int,
        default=None,
        help="DIAMOND threads per worker (default auto from -t/--threads)",
    )
    dmnd.add_argument(
        "--tmpdir",
        default=None,
        help="fast local temporary directory (default writable /tmp)",
    )
    dmnd.add_argument(
        "--twelve-col",
        action="store_true",
        help="request full 12-column DIAMOND output instead of the faster lossless 4-col score-only path",
    )
    dmnd.add_argument(
        "--overwrite",
        action="store_true",
        help="re-run pairs even if non-empty {A}__{B}.tsv already exists",
    )
    dmnd.add_argument(
        "--log-dir",
        default=None,
        help="optional directory to save per-target DIAMOND stderr logs",
    )
    dmnd.add_argument(
        "--manifest",
        default=None,
        help="optional JSON run summary output path",
    )
    dmnd.add_argument(
        "--dry-run",
        action="store_true",
        help="plan target batches and print LPT schedule without invoking diamond",
    )
    dmnd.add_argument(
        "--diamond-bin",
        default="diamond",
        help="path to diamond executable (default 'diamond')",
    )
    dmnd.set_defaults(func=_cmd_diamond)

    mg = sub.add_parser(
        "multigenome",
        help=(
            "build multi-genome homology columns and backbone anchor-block atoms "
            "(mainline: coll -> multigenome -> kar-bridge -> report)"
        ),
    )
    mg.add_argument(
        "--beds-dir",
        help="directory of per-genome simplified BEDs (<genome>.bed)",
    )
    mg.add_argument(
        "--panel-tsv",
        help="panel TSV with 'label' and 'bed' columns (literal text labels)",
    )
    mg.add_argument(
        "--bed",
        action="append",
        default=[],
        metavar="LABEL=PATH",
        help="explicit genome BED mapping (repeatable)",
    )
    mg.add_argument(
        "--coll-dir",
        required=True,
        help="directory containing pairwise {A}__{B}.coll (and optional .blockinfo) files",
    )
    mg.add_argument(
        "--pairs",
        help="optional pair plan TSV/JSON (e.g. from 'pancake pairs'); auto-discovers available .coll pairs when omitted",
    )
    mg.add_argument(
        "--pair-strategy",
        choices=["auto", "all_pairs", "sparse"],
        default="auto",
        help="pair graph validation mode (default auto: all_pairs if complete, else sparse)",
    )
    mg.add_argument(
        "--tree",
        help="rooted species tree Newick file or literal Newick string",
    )
    mg.add_argument(
        "--ploidy",
        help="optional ploidy/WGD annotation TSV",
    )
    mg.add_argument(
        "--wgd-genome",
        action="append",
        default=[],
        help="explicit polyploid/WGD genome label (repeatable)",
    )
    mg.add_argument(
        "--cds-dir",
        help="optional directory of per-genome CDS FASTAs (<genome>.cds/.fna/.fa[.gz]) for NG86 Ks stratification",
    )
    mg.add_argument(
        "--cds",
        action="append",
        default=[],
        metavar="LABEL=PATH",
        help="explicit genome CDS FASTA mapping (repeatable)",
    )
    mg.add_argument(
        "--use-ks",
        action=argparse.BooleanOptionalAction,
        default=None,
        help="enable NG86 Ks stratification (default: on when --cds/--cds-dir is provided, else off)",
    )
    mg.add_argument(
        "--block-filter",
        choices=["orthology_quota", "density"],
        default="orthology_quota",
        help="raw-block filtering mode (default: orthology_quota)",
    )
    mg.add_argument(
        "--min-block-density",
        type=float,
        default=0.5,
        help="minimum raw-block anchor density (default: 0.5)",
    )
    mg.add_argument(
        "--min-block-anchors",
        type=int,
        default=8,
        help="minimum anchors per collinear block (default: 8)",
    )
    mg.add_argument(
        "--scale",
        "--min-segment-columns",
        dest="min_segment_columns",
        type=int,
        default=8,
        help="backbone scale / minimum segment columns K (default: 8)",
    )
    mg.add_argument(
        "--cut-rule",
        choices=["backbone", "order"],
        default="backbone",
        help="atomization cut rule (default: backbone)",
    )
    mg.add_argument(
        "--isolate-basal-outgroups",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="isolate basal outgroups from refuting ingroup synteny when --tree is provided (default: on)",
    )
    mg.add_argument(
        "--outgroup",
        nargs="+",
        default=None,
        help="explicit basal outgroup genome label(s)",
    )
    mg.add_argument(
        "--no-outgroup",
        action="store_true",
        default=False,
        help="disable basal outgroup isolation",
    )
    mg.add_argument(
        "--filter-spanned-ends",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="enable self-spanned breakpoint end filtering (default: off)",
    )
    mg.add_argument(
        "--allow-copies",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="retain multi-copy/WGD homoeologs in column profiles (default: on)",
    )
    mg.add_argument(
        "--max-rounds",
        type=int,
        default=0,
        help="profile expansion rounds (default: 0 for frozen backbone protocol)",
    )
    mg.add_argument(
        "--export-adjacency",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="also export <out>/adjacency_plain extremity transitions for kar-bridge (default: on)",
    )
    mg.add_argument(
        "--gzip",
        action="store_true",
        default=False,
        help="gzip TSV/JSON outputs",
    )
    mg.add_argument(
        "--out",
        required=True,
        help="output multigenome run directory",
    )
    mg.set_defaults(func=_cmd_multigenome)

    _attach_threads_option(parser, is_root=True)
    _attach_verbose_option(parser, is_root=True)
    return parser


def _resolve_outgroup_arg(
    outgroup_list: list[str] | None, no_outgroup: bool
) -> tuple[str, ...] | None:
    if no_outgroup and outgroup_list:
        raise SystemExit("--outgroup and --no-outgroup are mutually exclusive")
    if no_outgroup:
        return ()
    if outgroup_list:
        return tuple(outgroup_list)
    return None


def _load_tree_text(spec: str | None) -> str | None:
    if spec is None:
        return None
    candidate = Path(spec)
    if candidate.is_file():
        return candidate.read_text(encoding="utf-8").strip()
    stripped = spec.strip()
    if "(" in stripped and ";" in stripped:
        return stripped
    raise SystemExit(f"--tree: file not found and not a Newick string: {spec}")


def _resolve_wgd_copies(
    labels: set[str],
    ploidy_path: str | None,
    tree_newick: str | None,
    explicit_wgd: list[str],
) -> dict[str, int]:
    copies: dict[str, int] = {g: 1 for g in labels}
    if ploidy_path is not None:
        from pancake.family.epoch import load_ploidy_annotations

        model = load_ploidy_annotations(ploidy_path)
        if tree_newick is not None:
            propagated = model.genome_copies(tree_newick)
            for g, mult in propagated.items():
                if g in copies:
                    copies[g] = max(copies[g], int(mult))
        else:
            for ev in model.events:
                if ev.child_node in copies:
                    copies[ev.child_node] *= max(1, int(ev.copies))
    for g in explicit_wgd:
        if g not in copies:
            raise SystemExit(f"--wgd-genome: unknown genome label {g!r}")
        copies[g] = max(copies[g], 2)
    return copies


def _load_labeled_paths(
    *,
    panel_tsv: str | None,
    tsv_col: str,
    directory: str | None,
    suffixes: tuple[str, ...],
    explicit: list[str],
    kind: str,
) -> dict[str, Path]:
    import csv as _csv

    resolved: dict[str, Path] = {}
    if panel_tsv is not None:
        p = Path(panel_tsv)
        if not p.is_file():
            raise SystemExit(f"--panel-tsv: file not found: {p}")
        with p.open("r", encoding="utf-8") as fh:
            reader = _csv.DictReader(fh, delimiter="\t")
            for row in reader:
                label = (row.get("label") or "").strip()
                target = (row.get(tsv_col) or "").strip()
                if not label or not target:
                    raise SystemExit(
                        f"--panel-tsv {p}: missing 'label' or '{tsv_col}' value in row {row}"
                    )
                resolved[label] = Path(target)
    if directory is not None:
        d = Path(directory)
        if not d.is_dir():
            raise SystemExit(f"--{kind}s-dir: directory not found: {d}")
        for entry in sorted(d.iterdir()):
            if not entry.is_file():
                continue
            name = entry.name
            matched = None
            for suf in suffixes:
                if name.endswith(suf):
                    matched = name[: -len(suf)]
                    break
            if matched:
                resolved[matched] = entry
    for item in explicit:
        if "=" not in item:
            raise SystemExit(f"--{kind}: expected LABEL=PATH, got {item!r}")
        label, raw_path = item.split("=", 1)
        label = label.strip()
        if not label:
            raise SystemExit(f"--{kind}: empty label in {item!r}")
        resolved[label] = Path(raw_path.strip())
    if not resolved:
        raise SystemExit(
            f"no {kind} inputs provided; specify --{kind}s-dir, --panel-tsv, or --{kind} LABEL=PATH"
        )
    return dict(sorted(resolved.items()))


def _cmd_pairs(args: argparse.Namespace) -> int:
    from pancake.multigenome.pairing import (
        plan_pairs,
        plan_tree_free_stage2,
        read_pair_plan,
        summarize_beds,
        validate_pair_graph,
        write_pair_plan,
    )

    beds = _load_labeled_paths(
        panel_tsv=args.panel_tsv,
        tsv_col="bed",
        directory=args.beds_dir,
        suffixes=(".bed",),
        explicit=args.bed,
        kind="bed",
    )
    tree_newick = _load_tree_text(args.tree)
    outgroups = _resolve_outgroup_arg(args.outgroup, args.no_outgroup)
    copies = _resolve_wgd_copies(set(beds), args.ploidy, tree_newick, args.wgd_genome)
    summaries = summarize_beds(
        beds,
        genome_copies=copies,
        scaffold_genomes=args.scaffold_genomes,
        scaffold_seq_threshold=args.scaffold_threshold,
        tree_newick=tree_newick,
        panel_scaffold_detect=bool(args.panel_scaffold_detect),
    )

    if args.audit_pairs is not None:
        loaded = read_pair_plan(
            args.audit_pairs,
            genomes=sorted(summaries),
            summaries=summaries,
            tree_newick=tree_newick,
        )
        audit = validate_pair_graph(
            sorted(summaries),
            loaded.pairs,
            summaries=summaries,
            tree_newick=tree_newick,
            outgroups=outgroups,
        )
        print(
            f"pairs audit: {audit.n_pairs}/{audit.n_pairs_full} pairs "
            f"({audit.pct_pairs_saved:.1f}% saved, {audit.pair_reduction_factor:.2f}x) "
            f"connected={audit.is_connected} diam={audit.diameter} "
            f"clustering={audit.avg_clustering:.3f} spanning={audit.spanning_coverage_status}"
        )
        for w in audit.warnings:
            print(f"WARNING: {w}", file=sys.stderr)
        if args.out is not None:
            write_pair_plan(loaded, args.out)
        if args.out_json is not None:
            write_pair_plan(loaded, args.out_json, fmt="json")
        return 0 if audit.is_valid else 1

    if args.stage2_coll_dir is not None:
        plan = plan_tree_free_stage2(
            summaries,
            args.stage2_coll_dir,
            h0=args.hub_genome,
            k=args.stage2_k,
            n_landmarks=args.n_landmarks,
            tree_newick=tree_newick,
            outgroups=outgroups,
        )
    else:
        plan = plan_pairs(
            summaries,
            strategy=args.strategy,
            tree_newick=tree_newick,
            local_k=args.local_k,
            target_hubs=args.target_hubs,
            include_universal_anchor=not args.no_universal_anchor,
            span_reps=args.span_reps,
            hub_genome=args.hub_genome,
            outgroups=outgroups,
        )

    audit = plan.audit
    n_scaff = sum(s.is_scaffold for s in summaries.values())
    n_poly = sum(s.is_polyploid for s in summaries.values())
    print(
        f"pairs[{plan.strategy}/{plan.stage}]: {audit.n_genomes} genomes "
        f"({audit.n_genomes - n_scaff} chr, {n_scaff} scaff, {n_poly} polyploid) -> "
        f"{audit.n_pairs}/{audit.n_pairs_full} pairs "
        f"({audit.pct_pairs_saved:.1f}% saved, {audit.pair_reduction_factor:.2f}x) "
        f"connected={audit.is_connected} diam={audit.diameter} "
        f"clustering={audit.avg_clustering:.3f} spanning={audit.spanning_coverage_status}"
    )
    for w in audit.warnings:
        print(f"WARNING: {w}", file=sys.stderr)
    if args.out is not None:
        out_p = write_pair_plan(plan, args.out)
        print(f"wrote: {out_p}")
    if args.out_json is not None:
        json_p = write_pair_plan(plan, args.out_json, fmt="json")
        print(f"wrote: {json_p}")
    return 0


def _cmd_diamond(args: argparse.Namespace) -> int:
    import itertools as _itertools

    from pancake.diamond import (
        DiamondConfig,
        count_fasta_sequences,
        plan_target_batches,
        run_diamond_pairs,
    )
    from pancake.multigenome.pairing import read_pair_plan

    proteins = _load_labeled_paths(
        panel_tsv=args.panel_tsv,
        tsv_col="protein",
        directory=args.proteins_dir,
        suffixes=(
            ".faa.gz",
            ".fa.gz",
            ".pep.gz",
            ".fasta.gz",
            ".faa",
            ".fa",
            ".pep",
            ".fasta",
        ),
        explicit=args.protein,
        kind="protein",
    )
    tree_newick = _load_tree_text(args.tree)
    copies = _resolve_wgd_copies(set(proteins), args.ploidy, tree_newick, args.wgd_genome)
    wgd_genomes = tuple(sorted(g for g, c in copies.items() if c > 1))

    if args.pairs is not None:
        pair_list = read_pair_plan(args.pairs).pairs
    else:
        labels = sorted(proteins)
        pair_list = tuple(
            (a, b)
            for a, b in _itertools.combinations_with_replacement(labels, 2)
            if (a != b) or (not args.no_diploid_self) or (copies.get(a, 1) > 1)
        )

    cfg = DiamondConfig(
        preset=args.preset,
        max_target_seqs=args.max_target_seqs,
        has_wgd=args.has_wgd,
        wgd_genomes=wgd_genomes,
        evalue=args.evalue,
        minimal_outfmt=not args.twelve_col,
        orientation=args.orientation,
        workers=args.workers,
        threads_per_worker=args.threads_per_worker,
        tmpdir=args.tmpdir,
        overwrite=args.overwrite,
        diamond_bin=args.diamond_bin,
    )

    if args.dry_run:
        active = sorted({g for p in pair_list for g in p})
        counts = {g: count_fasta_sequences(proteins[g]) for g in active}
        batches, workers, per_t = plan_target_batches(pair_list, counts, config=cfg)
        print(
            f"diamond dry-run: {len(pair_list)} pairs -> {len(batches)} target batches "
            f"({workers}w x {per_t}t, preset={cfg.preset}, 4col={cfg.minimal_outfmt}, "
            f"orientation={cfg.orientation})"
        )
        for idx, b in enumerate(batches, start=1):
            print(
                f"  [{idx:02d}] target={b.target} queries={len(b.queries)} "
                f"q_prots={b.query_protein_count} -k={b.max_target_seqs} worker={b.worker_slot}"
            )
        if args.manifest is not None:
            payload = {
                "dry_run": True,
                "preset": cfg.preset,
                "minimal_outfmt": cfg.minimal_outfmt,
                "workers": workers,
                "threads_per_worker": per_t,
                "n_pairs": len(pair_list),
                "batches": [b.to_dict() for b in batches],
            }
            Path(args.manifest).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        return 0

    result = run_diamond_pairs(
        proteins,
        pair_list,
        args.out_dir,
        config=cfg,
        log_dir=args.log_dir,
    )
    print(
        f"diamond[{result.preset}]: {len(result.executed_pairs)} executed, "
        f"{len(result.skipped_pairs)} skipped, {len(result.batches)} target batches "
        f"({result.workers}w x {result.threads_per_worker}t), "
        f"total={result.timings.get('total_sec', 0.0):.2f}s -> {result.out_dir}"
    )
    if args.manifest is not None:
        mpath = Path(args.manifest)
        mpath.parent.mkdir(parents=True, exist_ok=True)
        mpath.write_text(json.dumps(result.to_dict(), indent=2) + "\n", encoding="utf-8")
        print(f"manifest: {mpath}")
    return 0


def _cmd_multigenome(args: argparse.Namespace) -> int:
    import itertools as _itertools
    import resource as _resource
    import time as _time

    from pancake.family.epoch import load_ploidy_annotations
    from pancake.multigenome.adjacency_export import write_adjacency_export
    from pancake.multigenome.model import Gene, Panel, read_coll
    from pancake.multigenome.pairing import read_pair_plan
    from pancake.multigenome.pipeline import run_multigenome

    t0 = _time.perf_counter()
    beds = _load_labeled_paths(
        panel_tsv=args.panel_tsv,
        tsv_col="bed",
        directory=args.beds_dir,
        suffixes=(".bed.gz", ".bed"),
        explicit=args.bed,
        kind="bed",
    )
    labels = sorted(beds)
    genes: list[Gene] = []
    for label, bed_path in beds.items():
        bed_df = io.read_bed(bed_path)
        for chrom, gid, order in zip(
            bed_df["chr"].tolist(),
            bed_df["gene_id"].tolist(),
            bed_df["order"].tolist(),
        ):
            genes.append(
                Gene(
                    genome=label,
                    gene_id=str(gid),
                    chromosome=str(chrom),
                    order=int(order),
                )
            )
    panel = Panel(genes, bed_sources={g: str(p) for g, p in beds.items()})

    coll_dir = Path(args.coll_dir)
    if not coll_dir.is_dir():
        raise SystemExit(f"--coll-dir: directory not found: {coll_dir}")

    if args.pairs is not None:
        requested = read_pair_plan(args.pairs).pairs
        pair_candidates = [(a, b) for a, b in requested]
        strict_pairs = True
    else:
        pair_candidates = list(_itertools.combinations_with_replacement(labels, 2))
        strict_pairs = False

    loaded_pairs: list[tuple[str, str]] = []
    blocks = []
    seen_canonical: set[tuple[str, str]] = set()
    for a, b in pair_candidates:
        canon = (a, b) if a <= b else (b, a)
        if canon in seen_canonical:
            continue
        p_ab = coll_dir / f"{a}__{b}.coll"
        p_ba = coll_dir / f"{b}__{a}.coll"
        if p_ab.is_file():
            coll_path, g1, g2 = p_ab, a, b
        elif a != b and p_ba.is_file():
            coll_path, g1, g2 = p_ba, b, a
        elif strict_pairs:
            raise SystemExit(
                f"missing .coll file for pair ({a}, {b}) in {coll_dir}"
            )
        else:
            continue
        seen_canonical.add(canon)
        loaded_pairs.append(canon)
        blocks.extend(read_coll(coll_path, g1, g2, panel, allow_order_mismatch=True))

    if not loaded_pairs:
        raise SystemExit(f"no matching .coll files found in {coll_dir} for panel {labels}")

    present_pairs = set(loaded_pairs)
    all_cross = set(_itertools.combinations(labels, 2))
    all_self = {(g, g) for g in labels}
    if args.pair_strategy == "auto":
        if present_pairs == all_cross:
            resolved_strategy, require_self = "all_pairs", False
        elif present_pairs == (all_cross | all_self):
            resolved_strategy, require_self = "all_pairs", True
        else:
            resolved_strategy, require_self = "sparse", False
    elif args.pair_strategy == "all_pairs":
        resolved_strategy = "all_pairs"
        require_self = bool(present_pairs & all_self)
    else:
        resolved_strategy = "sparse"
        require_self = False

    tree_newick = _load_tree_text(args.tree)
    outgroups = _resolve_outgroup_arg(args.outgroup, args.no_outgroup)
    ploidy_model = load_ploidy_annotations(args.ploidy) if args.ploidy else None
    genome_copies = (
        _resolve_wgd_copies(set(beds), args.ploidy, tree_newick, args.wgd_genome)
        if args.wgd_genome
        else None
    )

    cds_paths: dict[str, Path] | None = None
    if args.cds_dir or args.cds:
        cds_paths = _load_labeled_paths(
            panel_tsv=None,
            tsv_col="cds",
            directory=args.cds_dir,
            suffixes=(
                ".cds.gz",
                ".fna.gz",
                ".fa.gz",
                ".fasta.gz",
                ".cds",
                ".fna",
                ".fa",
                ".fasta",
            ),
            explicit=args.cds,
            kind="cds",
        )
    use_ks = bool(args.use_ks) if args.use_ks is not None else bool(cds_paths)
    isolate_og = bool(
        args.isolate_basal_outgroups and (tree_newick is not None or outgroups is not None)
    )

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)

    result = run_multigenome(
        panel,
        blocks,
        loaded_pairs,
        min_block_anchors=args.min_block_anchors,
        min_block_density=args.min_block_density,
        block_filter=args.block_filter,
        genome_copies=genome_copies,
        ploidy_model=ploidy_model,
        cut_rule=args.cut_rule,
        min_segment_columns=args.min_segment_columns,
        filter_spanned_ends=args.filter_spanned_ends,
        max_rounds=args.max_rounds,
        require_self=require_self,
        pair_strategy=resolved_strategy,
        allow_copies=args.allow_copies,
        copy_genomes=(labels if args.allow_copies else None),
        tree_newick=tree_newick,
        isolate_basal_outgroups=isolate_og,
        outgroups=outgroups,
        use_ks=use_ks,
        cds_paths=cds_paths,
        outdir=outdir,
        gzip_outputs=args.gzip,
    )

    if args.export_adjacency:
        adjacency = result.export_adjacency(channel="plain")
        write_adjacency_export(
            adjacency, outdir / "adjacency_plain", gzip_outputs=args.gzip
        )

    bed_parents = {p.resolve().parent for p in beds.values()}
    resolved_bed_dir = (
        str(Path(args.beds_dir).resolve())
        if args.beds_dir
        else (str(next(iter(bed_parents))) if len(bed_parents) == 1 else None)
    )
    tree_path_meta = (
        str(Path(args.tree).resolve())
        if args.tree and Path(args.tree).is_file()
        else None
    )
    ploidy_path_meta = (
        str(Path(args.ploidy).resolve())
        if args.ploidy and Path(args.ploidy).is_file()
        else None
    )
    elapsed = _time.perf_counter() - t0
    peak_rss_mb = _resource.getrusage(_resource.RUSAGE_SELF).ru_maxrss / 1024.0
    atlas_meta = {
        "bed_dir": resolved_bed_dir,
        "beds": {g: str(p.resolve()) for g, p in sorted(beds.items())},
        "coll_dir": str(coll_dir.resolve()),
        "tree_path": tree_path_meta,
        "ploidy_path": ploidy_path_meta,
        "pair_strategy": resolved_strategy,
        "n_pairs": len(loaded_pairs),
        "block_filter": args.block_filter,
        "min_block_density": args.min_block_density,
        "scale": args.min_segment_columns,
        "cut_rule": args.cut_rule,
        "isolate_basal_outgroups": isolate_og,
        "outgroups": (list(outgroups) if outgroups is not None else None),
        "use_ks": use_ks,
        "wall_sec": round(elapsed, 3),
        "peak_rss_mb": round(peak_rss_mb, 2),
    }
    (outdir / "atlas_meta.json").write_text(
        json.dumps(atlas_meta, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(
        f"multigenome[{resolved_strategy}/{args.cut_rule}]: {len(labels)} genomes, "
        f"{len(loaded_pairs)} pairs, {len(result.active_blocks)}/{len(blocks)} active blocks, "
        f"{len(result.atoms.families)} atoms -> {outdir} ({elapsed:.2f}s)"
    )
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if getattr(args, "verbose", 0):
        setup_verbose_logging(args.verbose)
    if args.threads is not None:
        try:
            with use_threads(args.threads):
                return args.func(args)
        except ValueError as exc:
            raise SystemExit(f"--threads: {exc}") from exc
    return args.func(args)


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
