#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Branch event classification, intermediate trajectories, and sequence evidence (§2.6)."""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterable
import math
from pathlib import Path
import random
import re

from pancake.ancestral.nodes import (
    BranchEvent,
    DirectedAdjacency,
    NodesResult,
    canonical_directed_adjacency,
)
from pancake.ancestral.skeleton import _read_tsv
from pancake.ancestral.views import (
    BranchTrajectory,
    KaryotypeNode,
    _build_chrom_views_from_msu_lists,
)
from pancake.evidence.scanner import load_evidence_chr_map
from pancake.sim.tree import TreeNode


def _count_centromere_loci(msu_order: list[str], cen_msus: set[str]) -> tuple[int, list[str]]:
    found = [m for m in msu_order if m in cen_msus]
    loci, in_run = 0, False
    for m in msu_order:
        if m in cen_msus:
            if not in_run:
                loci += 1
                in_run = True
        else:
            in_run = False
    return loci, found


def _centromere_status_from_loci(n_loci: int) -> str:
    return "monocentric" if n_loci == 1 else ("dicentric_candidate" if n_loci > 1 else "unknown")


def ancestral_centromere_status(
    msu_order: list[str],
    seq_ev: dict,
    *,
    telomere_left: str = "unknown",
    telomere_right: str = "unknown",
) -> tuple[str, list[str], int]:
    """Evaluate ancestral chromosome centromere status while honoring ``absent != unknown``.

    Returns ``(centromere_status, centromere_msus, n_centromere_loci)``.
    Absence of conserved satellite-repeat loci is always reported as ``unknown``
    rather than ``acentric_fragment`` (Hard Rule #4), protecting holocentric,
    retrotransposon-based, and satellite-free neocentromere chromosomes.
    """
    if not seq_ev.get("loaded"):
        return "unknown", [], 0
    conserved_cen: set[str] = seq_ev.get("conserved_cen_msus", set())
    n_loci, cen_msus = _count_centromere_loci(msu_order, conserved_cen)
    if n_loci == 1:
        return "monocentric", cen_msus, 1
    if n_loci > 1:
        return "dicentric_candidate", cen_msus, n_loci
    return "unknown", [], 0


def resolve_panel_bed_dirs(
    run_dir: Path,
    manifest: dict,
    atlas_meta: dict,
    explicit_bed_dir: str | Path | Iterable[str | Path] | None = None,
) -> list[Path]:
    """Discover candidate simplified-BED directories for a multigenome run."""
    candidates: list[Path] = []
    if explicit_bed_dir is not None:
        if isinstance(explicit_bed_dir, (str, Path)):
            candidates.append(Path(explicit_bed_dir))
        else:
            candidates.extend(Path(p) for p in explicit_bed_dir)
    for key in ("bed_dir", "beds_dir"):
        val = atlas_meta.get(key)
        if val:
            p = Path(val)
            candidates.append(p if p.is_absolute() else (run_dir / p))
    panel_val = atlas_meta.get("panel")
    if panel_val:
        p_root = Path(panel_val)
        if not p_root.is_absolute() and not p_root.exists():
            p_root = run_dir / p_root
        for sub in ("beds_dedup", "beds_main", "beds"):
            candidates.append(p_root / sub)
        candidates.append(p_root)
    for inp in manifest.get("inputs", ()) or ():
        raw_p = inp.get("path") if isinstance(inp, dict) else inp
        if not raw_p:
            continue
        p = Path(str(raw_p))
        if not p.is_absolute() and not p.exists():
            p = run_dir / p
        if p.suffix == ".bed":
            candidates.append(p.parent)
        parent2 = p.parent.parent
        for sub in ("beds_dedup", "beds_main", "beds"):
            candidates.append(parent2 / sub)
    for anc in (run_dir.parent, run_dir.parent.parent):
        for sub in ("beds_dedup", "beds_main", "beds"):
            candidates.append(anc / sub)

    out: list[Path] = []
    seen: set[str] = set()
    for cand in candidates:
        try:
            if not cand.is_dir():
                continue
            key = str(cand.resolve())
        except OSError:
            continue
        if key not in seen:
            seen.add(key)
            out.append(cand)
    return out


_RE_NORM_CHR = re.compile(
    r"^(?:[A-Za-z]{1,4}[_.-]?)?(?:chromosome|chrom|chr|contig|ctg|lg)[_.-]?0*([1-9][0-9]*|[IVXLCDM]+|[XYZW])$"
    r"|^(?:[A-Za-z]{2,3})0*([1-9][0-9]*)$"
    r"|^0*([1-9][0-9]*|[IVXLCDM]+|[XYZW])$",
    re.IGNORECASE,
)
_ORGANELLAR_TOKENS = frozenset({"MT", "MITO", "CHRM", "PT", "CP", "PLTD", "M"})


def _normalize_chr_token(label: str) -> str | None:
    s = label.strip()
    if not s or s.upper() in _ORGANELLAR_TOKENS:
        return None
    if re.match(r"^(?:NW_|NT_|NC_|CM\d|CP\d|J[A-Z]{3}\d|A[A-Z]{3}\d|super[_.-]|scaf)", s, re.IGNORECASE):
        return None
    m = _RE_NORM_CHR.match(s)
    if not m:
        return None
    tok = (m.group(1) or m.group(2) or m.group(3) or "").upper()
    return tok if tok and tok not in _ORGANELLAR_TOKENS else None


def _resolve_evidence_chr_map(
    bed_path: Path,
    qc_rows: list[dict[str, str]],
    *,
    chr_map_path: Path | None = None,
) -> dict[str, str]:
    """Map ``assembly_qc.tsv`` FASTA chromosome IDs -> literal BED chromosome IDs."""
    bed_max: dict[str, int] = defaultdict(int)
    for row in _read_tsv(bed_path):
        c = (row.get("chr") or row.get("chrom") or "").strip()
        if c and row.get("end"):
            bed_max[c] = max(bed_max[c], int(row["end"]))
    fa_lens = {
        r["chr"].strip(): int(r["length"])
        for r in qc_rows
        if r.get("chr") and r.get("length")
    }
    if not bed_max or not fa_lens:
        return {}

    # 1. Exact literal chromosome-label subset (covers pre-mapped --chr-map scans too)
    if set(bed_max) <= set(fa_lens):
        return (
            {c: c for c in bed_max}
            if all(bed_max[c] <= fa_lens[c] for c in bed_max)
            else {}
        )

    # 2. Explicit sidecar chr_map TSV / NCBI assembly_report.txt
    if chr_map_path is not None and chr_map_path.is_file():
        explicit = load_evidence_chr_map(chr_map_path)
        mapped = {
            fc: bc
            for fc, bc in explicit.items()
            if fc in fa_lens and bc in bed_max and bed_max[bc] <= fa_lens[fc]
        }
        if len(set(mapped.values())) == len(bed_max):
            return mapped

    # 3. Unambiguous normalized chromosome-number / sex-chromosome crosswalk
    #    (e.g. Os01..Os12 <-> 1..12, Ac01..Ac25 <-> contig1..contig25, chr1 <-> Chr1)
    bed_tokens: dict[str, str] = {}
    tok_collision = False
    for bc in bed_max:
        tok = _normalize_chr_token(bc)
        if tok is None or tok in bed_tokens.values():
            tok_collision = True
            break
        bed_tokens[bc] = tok
    if not tok_collision and len(bed_tokens) == len(bed_max):
        fa_by_tok: dict[str, list[str]] = defaultdict(list)
        for fc in fa_lens:
            ftok = _normalize_chr_token(fc)
            if ftok is not None:
                fa_by_tok[ftok].append(fc)
        norm_map: dict[str, str] = {}
        ok = True
        for bc, tok in bed_tokens.items():
            be = bed_max[bc]
            cands = [
                fc
                for fc in fa_by_tok.get(tok, ())
                if fa_lens[fc] >= be
                and (fa_lens[fc] - be) <= max(20_000_000, int(0.30 * fa_lens[fc]))
            ]
            if len(cands) != 1 or cands[0] in norm_map:
                ok = False
                break
            norm_map[cands[0]] = bc
        if ok and len(norm_map) == len(bed_max):
            return norm_map

    # 4. Sorted physical-length isomorphism (exact count, or filtering minor unplaced/organellar contigs)
    b_sorted = sorted(bed_max.items(), key=lambda kv: (kv[1], kv[0]))
    min_be = min(bed_max.values())
    candidate_fa_sets = [fa_lens]
    if len(fa_lens) > len(bed_max):
        fa_major = {fc: fl for fc, fl in fa_lens.items() if fl >= 0.5 * min_be}
        if len(fa_major) == len(bed_max):
            candidate_fa_sets.append(fa_major)
    for fa_sub in candidate_fa_sets:
        if len(fa_sub) != len(b_sorted):
            continue
        f_sorted = sorted(fa_sub.items(), key=lambda kv: (kv[1], kv[0]))
        mapping: dict[str, str] = {}
        matched = True
        for (bc, be), (fc, fl) in zip(b_sorted, f_sorted):
            if be <= fl and (fl - be) <= max(2_000_000, int(0.10 * fl)):
                mapping[fc] = bc
            else:
                matched = False
                break
        if matched:
            return mapping
    return {}


def _load_sequence_evidence(
    evidence_dir: Path | None,
    panel_root: Path | None,
    genomes: list[str],
    by_locus_raw: dict[tuple[str, str], list[dict]],
    leaf_comp_by_genome: dict[str, dict[str, list[str]]],
    *,
    its_min_units: int = 10,
    junction_flank_bp: int = 250_000,
) -> dict:
    if evidence_dir is None or not evidence_dir.is_dir():
        return {"loaded": False}
    bed_dir = (panel_root / "beds_main") if panel_root is not None else None
    compatible, skipped = [], {}
    leaf_qc: dict[tuple[str, str], dict[str, str]] = {}
    leaf_cen_counts: dict[tuple[str, str], int] = {}
    msu_cen_votes: dict[str, set[str]] = defaultdict(set)
    msu_telo_votes: dict[str, set[str]] = defaultdict(set)
    pair_its_hits: dict[frozenset[str], list[dict]] = defaultdict(list)
    pair_cen_hits: dict[frozenset[str], list[dict]] = defaultdict(list)
    total_n_gaps = 0

    for sp in sorted(genomes):
        qc_path = evidence_dir / f"{sp}.assembly_qc.tsv"
        bed_path = (bed_dir / f"{sp}.bed") if bed_dir is not None else None
        if not qc_path.is_file():
            skipped[sp] = "missing_evidence"
            continue
        if bed_path is None or not bed_path.is_file():
            skipped[sp] = "missing_bed"
            continue
        qc_rows = _read_tsv(qc_path)
        cmap = _resolve_evidence_chr_map(bed_path, qc_rows)
        if not cmap:
            skipped[sp] = "assembly_mismatch"
            continue
        compatible.append(sp)
        ord_bp: dict[str, list[tuple[int, int, int]]] = defaultdict(list)
        for r in _read_tsv(bed_path):
            c = r.get("chr") or r.get("chrom")
            if c and r.get("order") and r.get("start") and r.get("end"):
                ord_bp[c].append((int(r["order"]), int(r["start"]), int(r["end"])))
        for rows in ord_bp.values():
            rows.sort()

        def _ord_bp(chrom: str, val: int) -> int:
            rows = ord_bp[chrom]
            return rows[max(0, min(len(rows) - 1, val - 1))][1]

        for r in qc_rows:
            if bc := cmap.get(r["chr"]):
                leaf_qc[(sp, bc)] = r
                total_n_gaps += int(r.get("n_n_gaps") or 0)

        cens_by_chr: dict[str, list[tuple[int, int, int]]] = defaultdict(list)
        if (cen_path := evidence_dir / f"{sp}.centromere_candidates.tsv").is_file():
            for r in _read_tsv(cen_path):
                if r.get("source") in ("de_novo_satellite", "monomer_scan") and (bc := cmap.get(r["chr"])):
                    cens_by_chr[bc].append((int(r["start"]), int(r["end"]), int(r["n_units"])))

        its_by_chr: dict[str, list[tuple[int, int, int]]] = defaultdict(list)
        if (its_path := evidence_dir / f"{sp}.its_candidates.tsv").is_file():
            for r in _read_tsv(its_path):
                nu = int(r.get("n_units") or 0)
                if (
                    nu >= its_min_units
                    or r.get("source")
                    in ("fasta_scan_approximate", "fasta_scan_degraded", "de_novo_h2h")
                ) and (bc := cmap.get(r["chr"])):
                    its_by_chr[bc].append((int(r["start"]), int(r["end"]), nu))

        for bc, msu_ord in leaf_comp_by_genome.get(sp, {}).items():
            if bc not in ord_bp:
                continue
            if msu_ord and (qc_row := leaf_qc.get((sp, bc))):
                if qc_row.get("telomere_left") == "present":
                    msu_telo_votes[msu_ord[0]].add(sp)
                if qc_row.get("telomere_right") == "present":
                    msu_telo_votes[msu_ord[-1]].add(sp)
            ordered_blocks = []
            for rr in sorted(by_locus_raw.get((sp, bc), ()), key=lambda r: (r["start"], r["end"])):
                if rr["msu_id"] == "unknown":
                    continue
                sbp, ebp = _ord_bp(bc, int(rr["start"])), _ord_bp(bc, int(rr["end"]))
                ordered_blocks.append((min(sbp, ebp), max(sbp, ebp), rr["msu_id"]))
            chr_cens = cens_by_chr.get(bc, [])
            leaf_cen_counts[(sp, bc)] = 1 if chr_cens else 0
            if chr_cens and ordered_blocks:
                top_cen = max(chr_cens, key=lambda x: x[2])
                cmid = 0.5 * (top_cen[0] + top_cen[1])
                best_d, best_m = min(
                    ((0 if sbp <= cmid <= ebp else min(abs(cmid - sbp), abs(cmid - ebp)), mid) for sbp, ebp, mid in ordered_blocks),
                    key=lambda x: x[0],
                )
                if best_d <= 2_000_000:
                    msu_cen_votes[best_m].add(sp)
            for (_, e1, m1), (s2, _, m2) in zip(ordered_blocks, ordered_blocks[1:]):
                if m1 == m2:
                    continue
                jlo, jhi, pair = min(e1, s2) - junction_flank_bp, max(e1, s2) + junction_flank_bp, frozenset((m1, m2))
                for is_, ie_, nu in its_by_chr.get(bc, ()):
                    if ie_ >= jlo and is_ <= jhi:
                        pair_its_hits[pair].append({"genome": sp, "chr": bc, "n_units": nu, "pos_bp": (is_ + ie_) // 2})
                for cs_, ce_, nu in chr_cens:
                    if ce_ >= jlo and cs_ <= jhi:
                        pair_cen_hits[pair].append({"genome": sp, "chr": bc, "n_units": nu})

    min_votes = 2 if len(compatible) >= 2 else 1
    return {
        "loaded": bool(compatible), "evidence_dir": str(evidence_dir),
        "compatible_genomes": compatible, "skipped_genomes": skipped,
        "leaf_qc": leaf_qc, "leaf_cen_counts": leaf_cen_counts,
        "msu_cen_votes": {m: sorted(s) for m, s in sorted(msu_cen_votes.items())},
        "msu_telo_votes": {m: sorted(s) for m, s in sorted(msu_telo_votes.items())},
        "conserved_cen_msus": {m for m, s in msu_cen_votes.items() if len(s) >= min_votes},
        "conserved_telo_msus": {m for m, s in msu_telo_votes.items() if len(s) >= min_votes},
        "pair_its_hits": dict(pair_its_hits), "pair_cen_hits": dict(pair_cen_hits),
        "total_n_gaps": total_n_gaps,
    }


def _merge_centromere_loci(
    raw_cens: list[tuple[int, int, int, str]],
    *,
    merge_gap_bp: int = 2_500_000,
    min_primary_units: int = 20,
) -> list[tuple[int, int, int, str]]:
    """Merge adjacent satellite arrays on one chromosome into physical centromere loci."""
    if not raw_cens:
        return []
    ordered = sorted(raw_cens, key=lambda x: (x[0], x[1]))
    merged: list[list] = [
        [ordered[0][0], ordered[0][1], ordered[0][2], ordered[0][3], ordered[0][2]]
    ]
    for s, e, nu, motif in ordered[1:]:
        cur = merged[-1]
        if s - cur[1] <= merge_gap_bp:
            cur[1] = max(cur[1], e)
            cur[2] += nu
            if nu > cur[4]:
                cur[3] = motif
                cur[4] = nu
        else:
            merged.append([s, e, nu, motif, nu])
    primary_units = max(item[2] for item in merged)
    if primary_units < min_primary_units:
        return []
    sec_floor = max(80, int(0.25 * primary_units))
    out: list[tuple[int, int, int, str]] = []
    for s, e, nu, motif, _best_u in merged:
        if nu == primary_units or (nu >= sec_floor and (e - s) >= 15_000):
            out.append((int(s), int(e), int(nu), str(motif)))
    return out


def _expected_h2h_strands(motif: str) -> tuple[str, str]:
    """Return the strand-invariant ``(left, right)`` strand pair of a head-to-head fusion scar.

    For G-rich canonical motifs (``TTTAGGG``, ``TTAGGG``, ``TTAGG``, ``TTAGGC``),
    a 3'-to-5' telomere-to-telomere fusion produces ``5'-(G-rich)_n ... (C-rich)_n-3'``,
    i.e. ``("+", "-")`` on *both* strands (palindromic under reverse complement);
    the opposite ``("-", "+")`` orientation is tail-to-tail.  For explicitly
    supplied C-rich motifs (``C > G``), the roles swap to ``("-", "+")``.
    """
    up = (motif or "").upper()
    return ("-", "+") if up.count("C") > up.count("G") else ("+", "-")


def _canonical_motif_key(motif: str) -> str:
    up = (motif or "").strip().upper()
    if len(up) <= 1:
        return up
    doubled = up + up
    return min(doubled[i : i + len(up)] for i in range(len(up)))


def _build_its_features(
    raw_its: list[tuple[int, int, int, str, str] | tuple[int, int, int, str, str, str]],
    *,
    its_min_units: int = 10,
    h2h_min_units: int = 5,
    h2h_max_gap_bp: int = 5_000,
    motif: str = "TTTAGGG",
) -> list[dict]:
    """Extract interstitial telomere scar features, flagging true head-to-head ``+``→``-`` pairs."""
    if not raw_its:
        return []
    norm_rows: list[tuple[int, int, int, str, str, str, str]] = []
    for item in raw_its:
        mot_raw = str(item[5]) if len(item) >= 6 else motif
        norm_rows.append((
            int(item[0]),
            int(item[1]),
            int(item[2]),
            str(item[3]),
            str(item[4]),
            mot_raw.strip().upper(),
            _canonical_motif_key(mot_raw),
        ))
    ordered = sorted(norm_rows, key=lambda x: (x[0], x[1], x[3], x[6]))
    n = len(ordered)
    h2h_flags = [False] * n
    h2h_partner_units = [0] * n
    for i in range(n):
        si, ei, ui, strand_i, _src_i, mot_i, mkey_i = ordered[i]
        if ui < h2h_min_units or strand_i not in ("+", "-"):
            continue
        exp_left, exp_right = _expected_h2h_strands(mot_i)
        if strand_i != exp_left:
            continue
        for j in range(i + 1, n):
            sj, ej, uj, strand_j, _src_j, _mot_j, mkey_j = ordered[j]
            if sj - ei > h2h_max_gap_bp:
                break
            if uj >= h2h_min_units and strand_j == exp_right and mkey_j == mkey_i:
                h2h_flags[i] = True
                h2h_flags[j] = True
                h2h_partner_units[i] = max(h2h_partner_units[i], uj)
                h2h_partner_units[j] = max(h2h_partner_units[j], ui)

    features: list[dict] = []
    used_in_pair: set[int] = set()
    for i, (s, e, nu, strand, src, mot_i, mkey_i) in enumerate(ordered):
        exp_left, exp_right = _expected_h2h_strands(mot_i)
        if h2h_flags[i] and i not in used_in_pair and strand == exp_left:
            # Collapse adjacent true head-to-head components of the same motif into one locus
            best_j = None
            best_j_key: tuple[int, int] | None = None
            for j in range(i + 1, n):
                sj, ej, uj, strand_j, _, _, mkey_j = ordered[j]
                if sj - e > h2h_max_gap_bp:
                    break
                if (
                    j not in used_in_pair
                    and uj >= h2h_min_units
                    and strand_j == exp_right
                    and mkey_j == mkey_i
                ):
                    cand_key = (-uj, max(0, sj - e))
                    if best_j_key is None or cand_key < best_j_key:
                        best_j_key = cand_key
                        best_j = j
            if best_j is not None:
                sj, ej, uj, _sj_st, src_j, _, _ = ordered[best_j]
                used_in_pair.update((i, best_j))
                srcs = {src, src_j}
                feat_src = (
                    "de_novo_h2h"
                    if "de_novo_h2h" in srcs
                    else (
                        "fasta_scan_degraded"
                        if "fasta_scan_degraded" in srcs
                        else src
                    )
                )
                features.append({
                    "start": min(s, sj),
                    "end": max(e, ej),
                    "n_units": nu + uj,
                    "strand": f"{exp_left}/{exp_right}",
                    "head_to_head": True,
                    "orientation_pair": "head_to_head",
                    "source": feat_src,
                    "motif": mot_i,
                    "motif_key": mkey_i,
                    "de_novo_h2h": feat_src == "de_novo_h2h",
                })
                continue
        if i in used_in_pair:
            continue
        if nu >= its_min_units or src in ("fasta_scan_approximate", "fasta_scan_degraded"):
            features.append({
                "start": s,
                "end": e,
                "n_units": nu,
                "strand": strand,
                "head_to_head": False,
                "orientation_pair": "single",
                "source": src,
                "motif": mot_i,
                "motif_key": mkey_i,
                "de_novo_h2h": src == "de_novo_h2h",
            })
    return features


def _junction_corridors(
    e1_bp: int,
    s2_bp: int,
    *,
    flank_bp: int = 100_000,
    max_full_gap_bp: int = 1_000_000,
    shoulder_bp: int = 250_000,
    chr_len: int = 0,
) -> list[tuple[int, int]]:
    eff_flank = (
        min(flank_bp, max(10_000, int(0.02 * chr_len)))
        if chr_len > 0
        else flank_bp
    )
    eff_shoulder = (
        min(shoulder_bp, max(eff_flank, int(0.05 * chr_len)))
        if chr_len > 0
        else shoulder_bp
    )
    gap_lo, gap_hi = min(e1_bp, s2_bp), max(e1_bp, s2_bp)
    hi_cap = chr_len if chr_len > 0 else None
    if gap_hi - gap_lo <= max_full_gap_bp:
        lo = max(0, gap_lo - eff_flank)
        hi = gap_hi + eff_flank
        if hi_cap is not None:
            hi = min(hi_cap, hi)
        return [(lo, max(lo, hi))]
    c1_lo, c1_hi = max(0, gap_lo - eff_flank), gap_lo + eff_shoulder
    c2_lo, c2_hi = max(0, gap_hi - eff_shoulder), gap_hi + eff_flank
    if hi_cap is not None:
        c1_hi = min(hi_cap, c1_hi)
        c2_hi = min(hi_cap, c2_hi)
    return [(c1_lo, max(c1_lo, c1_hi)), (c2_lo, max(c2_lo, c2_hi))]


def _merge_bp_intervals(intervals: Iterable[tuple[int, int]]) -> list[tuple[int, int]]:
    ordered = sorted((int(a), int(b)) for a, b in intervals if int(b) >= int(a))
    if not ordered:
        return []
    merged = [list(ordered[0])]
    for s, e in ordered[1:]:
        if s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return [(a, b) for a, b in merged]


def _complement_intervals(
    chr_len: int, excluded: list[tuple[int, int]]
) -> list[tuple[int, int]]:
    if chr_len <= 0:
        return []
    if not excluded:
        return [(0, chr_len)]
    out: list[tuple[int, int]] = []
    cur = 0
    for s, e in excluded:
        if s > cur:
            out.append((cur, min(s, chr_len)))
        cur = max(cur, e)
    if cur < chr_len:
        out.append((cur, chr_len))
    return out


def _corridor_background_permutation_test(
    corridor_specs: list[tuple[str, str, int, list[tuple[int, int]]]],
    chr_lengths: dict[tuple[str, str], int],
    its_by_sp_chr: dict[tuple[str, str], list[dict]],
    cen_by_sp_chr: dict[tuple[str, str], list[tuple[int, int, int, str]]],
    *,
    seed: int = 0,
    n_permutations: int = 200,
) -> dict:
    """Seeded same-genome non-breakpoint corridor permutation test (Hard Rule #3, Discipline #5).

    ``corridor_specs`` lists unique junction evaluations as
    ``(genome, chr, total_width_bp, observed_corridors)``.
    For each permutation, each junction corridor is placed uniformly inside
    non-breakpoint regions of the *same* chromosome (falling back to the full
    chromosome only when no non-breakpoint span fits ``width``), yielding
    empirical fold-enrichment and one-sided p-values for ITS, H2H-ITS, and
    centromere overlap.
    """
    if not corridor_specs or n_permutations < 1:
        return {
            "status": "unknown",
            "permutation_seed": int(seed),
            "n_permutations": int(n_permutations),
            "n_junctions_evaluated": len(corridor_specs),
        }

    # Build merged observed junction intervals per (sp, chr)
    excl_by_loc: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
    for sp, bc, _w, corrs in corridor_specs:
        excl_by_loc[(sp, bc)].extend(corrs)
    bg_spans_by_loc: dict[tuple[str, str], list[tuple[int, int]]] = {}
    for loc, raw_excl in excl_by_loc.items():
        merged = _merge_bp_intervals(raw_excl)
        clen = chr_lengths.get(loc, 0)
        bg_spans_by_loc[loc] = _complement_intervals(clen, merged)

    obs_its = 0
    obs_h2h = 0
    obs_cen = 0
    loc_specs: list[tuple[tuple[str, str], int, list[tuple[int, int]]]] = []
    for sp, bc, width, corrs in corridor_specs:
        loc = (sp, bc)
        clen = chr_lengths.get(loc, 0)
        if clen <= 0:
            continue
        feats = its_by_sp_chr.get(loc, ())
        if any(
            any(f["end"] >= clo and f["start"] <= chi for clo, chi in corrs)
            for f in feats
        ):
            obs_its += 1
        if any(
            f.get("head_to_head")
            and any(f["end"] >= clo and f["start"] <= chi for clo, chi in corrs)
            for f in feats
        ):
            obs_h2h += 1
        cens = cen_by_sp_chr.get(loc, ())
        if any(
            any(ce >= clo and cs <= chi for clo, chi in corrs)
            for cs, ce, _cu, _cm in cens
        ):
            obs_cen += 1
        eff_w = min(max(1, width), clen)
        fit_spans = [
            (a, b - eff_w) for a, b in bg_spans_by_loc.get(loc, ()) if b - a >= eff_w
        ]
        if not fit_spans:
            fit_spans = [(0, max(0, clen - eff_w))]
        loc_specs.append((loc, eff_w, fit_spans))

    if not loc_specs:
        return {
            "status": "unknown",
            "permutation_seed": int(seed),
            "n_permutations": int(n_permutations),
            "n_junctions_evaluated": 0,
        }

    rng = random.Random(int(seed))
    null_its: list[int] = []
    null_h2h: list[int] = []
    null_cen: list[int] = []
    for _ in range(n_permutations):
        p_its = 0
        p_h2h = 0
        p_cen = 0
        for loc, eff_w, fit_spans in loc_specs:
            # Uniformly sample start position across the union of valid background spans
            total_choices = sum(hi - lo + 1 for lo, hi in fit_spans)
            pick = rng.randrange(total_choices)
            r_lo = fit_spans[0][0]
            for lo, hi in fit_spans:
                span_n = hi - lo + 1
                if pick < span_n:
                    r_lo = lo + pick
                    break
                pick -= span_n
            r_hi = r_lo + eff_w
            feats = its_by_sp_chr.get(loc, ())
            if feats:
                hit_any = False
                hit_h2h = False
                for f in feats:
                    if f["end"] >= r_lo and f["start"] <= r_hi:
                        hit_any = True
                        if f.get("head_to_head"):
                            hit_h2h = True
                            break
                if hit_any:
                    p_its += 1
                if hit_h2h:
                    p_h2h += 1
            cens = cen_by_sp_chr.get(loc, ())
            if cens and any(ce >= r_lo and cs <= r_hi for cs, ce, _cu, _cm in cens):
                p_cen += 1
        null_its.append(p_its)
        null_h2h.append(p_h2h)
        null_cen.append(p_cen)

    def _summarize(obs: int, null: list[int]) -> dict:
        mean_null = sum(null) / len(null)
        emp_p = (1 + sum(1 for x in null if x >= obs)) / (1 + len(null))
        fold = (obs / mean_null) if mean_null > 0 else (float("inf") if obs > 0 else 1.0)
        return {
            "observed_junctions": obs,
            "null_mean_junctions": round(mean_null, 4),
            "fold_enrichment": (round(fold, 4) if math.isfinite(fold) else None),
            "empirical_p_value": round(emp_p, 6),
        }

    return {
        "status": "evaluated",
        "permutation_seed": int(seed),
        "n_permutations": int(n_permutations),
        "n_junctions_evaluated": len(loc_specs),
        "its": _summarize(obs_its, null_its),
        "h2h_its": _summarize(obs_h2h, null_h2h),
        "centromere": _summarize(obs_cen, null_cen),
    }


def _load_contiguous_sequence_evidence(
    evidence_dir: Path | None,
    bed_dirs: list[Path],
    genomes: list[str],
    leaf_runs_by_loc: dict[tuple[str, str], list[dict]],
    leaf_order_by_loc: dict[tuple[str, str], list[tuple[str, str]]],
    *,
    intra_clsb_splits: dict[str, list[dict]] | None = None,
    its_min_units: int = 10,
    junction_flank_bp: int = 100_000,
    max_junction_gap_bp: int = 1_000_000,
    permutation_seed: int = 0,
    n_permutations: int = 200,
    certification_fdr: float = 0.05,
) -> dict:
    """Load and project ``pancake evidence`` tables onto ``contiguous`` signed extremities."""
    if evidence_dir is None or not evidence_dir.is_dir():
        return {"loaded": False, "mode": "contiguous"}

    compatible: list[str] = []
    skipped: dict[str, str] = {}
    leaf_qc: dict[tuple[str, str], dict[str, str]] = {}
    leaf_cen_counts: dict[tuple[str, str], int] = {}
    leaf_cen_blocks: dict[tuple[str, str], list[str]] = defaultdict(list)
    msu_cen_votes: dict[str, set[str]] = defaultdict(set)
    msu_telo_votes: dict[str, set[str]] = defaultdict(set)
    ext_telo_votes: dict[tuple[str, str], set[str]] = defaultdict(set)
    ext_free_genomes: dict[tuple[str, str], set[str]] = defaultdict(set)
    leaf_terminal_telo_blocks: dict[tuple[str, str], dict[str, str]] = {}
    cen_informative_genomes: set[str] = set()
    block_cen_assessed_genomes: dict[str, set[str]] = defaultdict(set)
    pair_its_hits: dict[frozenset[str], list[dict]] = defaultdict(list)
    pair_cen_hits: dict[frozenset[str], list[dict]] = defaultdict(list)
    directed_its_hits: dict[DirectedAdjacency, list[dict]] = defaultdict(list)
    directed_cen_hits: dict[DirectedAdjacency, list[dict]] = defaultdict(list)
    directed_carriers: dict[DirectedAdjacency, set[str]] = defaultdict(set)
    seen_dir_its: set[tuple] = set()
    seen_pair_its: set[tuple] = set()
    seen_dir_cen: set[tuple] = set()
    seen_pair_cen: set[tuple] = set()
    chr_lengths_by_loc: dict[tuple[str, str], int] = {}
    its_by_sp_chr: dict[tuple[str, str], list[dict]] = {}
    cen_by_sp_chr: dict[tuple[str, str], list[tuple[int, int, int, str]]] = {}
    corridor_specs: list[tuple[str, str, int, list[tuple[int, int]]]] = []
    seen_corridor_key: set[tuple[str, str, int, int]] = set()
    observed_corridors_by_sp: dict[str, dict[str, list[tuple[int, int]]]] = defaultdict(lambda: defaultdict(list))
    total_n_gaps = 0

    split_blocks_by_sp: dict[str, set[str]] = {
        sp: {str(rec["block_id"]) for rec in recs}
        for sp, recs in (intra_clsb_splits or {}).items()
    }

    for sp in sorted(genomes):
        qc_path = evidence_dir / f"{sp}.assembly_qc.tsv"
        if not qc_path.is_file():
            skipped[sp] = "missing_evidence"
            continue
        bed_path = next(
            (bd / f"{sp}.bed" for bd in bed_dirs if (bd / f"{sp}.bed").is_file()),
            None,
        )
        if bed_path is None:
            skipped[sp] = "missing_bed"
            continue
        chr_map_sidecar = next(
            (
                p
                for p in (
                    evidence_dir / f"{sp}.chr_map.tsv",
                    evidence_dir / f"{sp}.assembly_report.txt",
                )
                if p.is_file()
            ),
            None,
        )
        qc_rows = _read_tsv(qc_path)
        cmap = _resolve_evidence_chr_map(
            bed_path, qc_rows, chr_map_path=chr_map_sidecar
        )
        if not cmap:
            skipped[sp] = "assembly_mismatch"
            continue
        compatible.append(sp)

        ord_exact: dict[str, dict[int, tuple[int, int]]] = defaultdict(dict)
        ord_sorted: dict[str, list[tuple[int, int, int]]] = defaultdict(list)
        for r in _read_tsv(bed_path):
            c = (r.get("chr") or r.get("chrom") or "").strip()
            if c and r.get("order") and r.get("start") and r.get("end"):
                o_i, s_i, e_i = int(r["order"]), int(r["start"]), int(r["end"])
                lo_bp, hi_bp = min(s_i, e_i), max(s_i, e_i)
                ord_exact[c][o_i] = (lo_bp, hi_bp)
                ord_sorted[c].append((o_i, lo_bp, hi_bp))
        for rows in ord_sorted.values():
            rows.sort()

        def _order_span_bp(chrom: str, start_ord: int, end_ord: int) -> tuple[int, int]:
            ex = ord_exact[chrom]
            rows = ord_sorted[chrom]
            if start_ord in ex:
                s_lo, s_hi = ex[start_ord]
            else:
                idx = max(0, min(len(rows) - 1, start_ord - 1))
                s_lo, s_hi = rows[idx][1], rows[idx][2]
            if end_ord in ex:
                e_lo, e_hi = ex[end_ord]
            else:
                idx = max(0, min(len(rows) - 1, end_ord - 1))
                e_lo, e_hi = rows[idx][1], rows[idx][2]
            return min(s_lo, e_lo), max(s_hi, e_hi)

        for r in qc_rows:
            if bc := cmap.get(r["chr"].strip()):
                leaf_qc[(sp, bc)] = r
                total_n_gaps += int(r.get("n_n_gaps") or 0)

        raw_cens_by_chr: dict[str, list[tuple[int, int, int, str]]] = defaultdict(list)
        if (cen_path := evidence_dir / f"{sp}.centromere_candidates.tsv").is_file():
            for r in _read_tsv(cen_path):
                if (
                    r.get("status", "present") == "present"
                    and r.get("source") in ("de_novo_satellite", "monomer_scan")
                    and (bc := cmap.get(r["chr"].strip()))
                ):
                    raw_cens_by_chr[bc].append((
                        int(r["start"]),
                        int(r["end"]),
                        int(r.get("n_units") or 0),
                        str(r.get("motif") or ""),
                    ))
        cen_loci_by_chr: dict[str, list[tuple[int, int, int, str]]] = {
            bc: _merge_centromere_loci(recs)
            for bc, recs in raw_cens_by_chr.items()
        }

        raw_its_by_chr: dict[str, list[tuple[int, int, int, str, str, str]]] = defaultdict(list)
        if (its_path := evidence_dir / f"{sp}.its_candidates.tsv").is_file():
            for r in _read_tsv(its_path):
                if r.get("status", "present") != "present":
                    continue
                if bc := cmap.get(r["chr"].strip()):
                    raw_its_by_chr[bc].append((
                        int(r["start"]),
                        int(r["end"]),
                        int(r.get("n_units") or 0),
                        str(r.get("strand") or "+"),
                        str(r.get("source") or "fasta_scan"),
                        str(r.get("motif") or "TTTAGGG"),
                    ))
        its_by_chr: dict[str, list[dict]] = {
            bc: _build_its_features(recs, its_min_units=its_min_units)
            for bc, recs in raw_its_by_chr.items()
        }
        for bc, feats in its_by_chr.items():
            its_by_sp_chr[(sp, bc)] = feats
        for bc, loci in cen_loci_by_chr.items():
            cen_by_sp_chr[(sp, bc)] = loci

        sp_chrs = [bc for (g, bc) in leaf_runs_by_loc if g == sp and bc in ord_sorted]
        sp_cen_chr_count = 0
        sp_blocks_present: set[str] = set()
        split_here = split_blocks_by_sp.get(sp, set())

        for bc in sorted(sp_chrs):
            runs = leaf_runs_by_loc.get((sp, bc), [])
            if not runs:
                continue
            qc_row = leaf_qc.get((sp, bc))
            chr_len = int(qc_row["length"]) if (qc_row and qc_row.get("length")) else 0
            if chr_len > 0:
                chr_lengths_by_loc[(sp, bc)] = chr_len
            term_window = max(3_000_000, int(0.15 * chr_len)) if chr_len > 0 else 3_000_000

            phys_runs: list[tuple[int, int, str, str]] = []
            for rr in runs:
                sbp, ebp = _order_span_bp(bc, int(rr["start"]), int(rr["end"]))
                bid = str(rr["block_id"])
                ori = str(rr.get("orientation") or "unknown")
                phys_runs.append((sbp, ebp, bid, ori))
                sp_blocks_present.add(bid)

            if qc_row is not None and phys_runs:
                s0, _e0, b0, o0 = phys_runs[0]
                _sk, ek, bk, ok_ori = phys_runs[-1]
                telo_tips: dict[str, str] = {}
                if s0 <= term_window:
                    if o0 in ("+", "-") and b0 not in split_here:
                        ext_l = (b0, "h" if o0 == "+" else "t")
                        ext_free_genomes[ext_l].add(sp)
                        if qc_row.get("telomere_left") == "present":
                            ext_telo_votes[ext_l].add(sp)
                    if qc_row.get("telomere_left") == "present":
                        if b0 not in split_here:
                            msu_telo_votes[b0].add(sp)
                        telo_tips["left"] = b0
                if chr_len <= 0 or (chr_len - ek) <= term_window:
                    if ok_ori in ("+", "-") and bk not in split_here:
                        ext_r = (bk, "t" if ok_ori == "+" else "h")
                        ext_free_genomes[ext_r].add(sp)
                        if qc_row.get("telomere_right") == "present":
                            ext_telo_votes[ext_r].add(sp)
                    if qc_row.get("telomere_right") == "present":
                        if bk not in split_here:
                            msu_telo_votes[bk].add(sp)
                        telo_tips["right"] = bk
                if telo_tips:
                    leaf_terminal_telo_blocks[(sp, bc)] = telo_tips

            chr_loci = cen_loci_by_chr.get(bc, [])
            leaf_cen_counts[(sp, bc)] = len(chr_loci)
            if chr_loci:
                sp_cen_chr_count += 1
                for cs, ce, cu, _cmotif in chr_loci:
                    cmid = 0.5 * (cs + ce)
                    best_d, best_b = min(
                        (
                            (
                                0.0
                                if (sbp <= cmid <= ebp or max(sbp, cs) <= min(ebp, ce))
                                else float(min(abs(cs - ebp), abs(sbp - ce))),
                                bid,
                            )
                            for sbp, ebp, bid, _ori in phys_runs
                        ),
                        key=lambda x: x[0],
                    )
                    if best_d <= 2_500_000:
                        msu_cen_votes[best_b].add(sp)
                        if best_b not in leaf_cen_blocks[(sp, bc)]:
                            leaf_cen_blocks[(sp, bc)].append(best_b)

            # Build both physical-run transitions (catches A_left~B~A_right NCF flanks)
            # and trunk-order transitions (catches trunk A~B across micro-satellites).
            trunk_order = leaf_order_by_loc.get((sp, bc), [])
            trunk_set = {b for b, _ in trunk_order}
            trunk_runs: list[tuple[int, int, str, str]] = []
            for sbp, ebp, bid, ori in phys_runs:
                if trunk_set and bid not in trunk_set:
                    continue
                if trunk_runs and trunk_runs[-1][2] == bid:
                    prev_s, prev_e, _pb, prev_o = trunk_runs[-1]
                    trunk_runs[-1] = (min(prev_s, sbp), max(prev_e, ebp), bid, prev_o)
                else:
                    trunk_runs.append((sbp, ebp, bid, ori))

            transitions: list[tuple[int, int, str, str, str, str]] = []
            for seq_runs in (phys_runs, trunk_runs):
                for (_s1, e1, b1, o1), (s2, _e2, b2, o2) in zip(seq_runs, seq_runs[1:]):
                    if b1 != b2:
                        transitions.append((e1, s2, b1, o1, b2, o2))

            chr_its = its_by_chr.get(bc, ())
            for e1, s2, b1, o1, b2, o2 in transitions:
                pair = frozenset((b1, b2))
                da: DirectedAdjacency | None = None
                if o1 in ("+", "-") and o2 in ("+", "-"):
                    ea = (b1, "t" if o1 == "+" else "h")
                    eb = (b2, "h" if o2 == "+" else "t")
                    da = canonical_directed_adjacency(ea, eb)
                    directed_carriers[da].add(sp)
                corridors = _junction_corridors(
                    e1,
                    s2,
                    flank_bp=junction_flank_bp,
                    max_full_gap_bp=max_junction_gap_bp,
                    chr_len=chr_len,
                )
                corr_width = sum(max(1, chi - clo) for clo, chi in corridors)
                ck = (sp, bc, min(e1, s2), max(e1, s2))
                if ck not in seen_corridor_key:
                    seen_corridor_key.add(ck)
                    corridor_specs.append((sp, bc, corr_width, corridors))
                    observed_corridors_by_sp[sp][bc].extend(corridors)
                for feat in chr_its:
                    fs, fe = feat["start"], feat["end"]
                    if any(fe >= clo and fs <= chi for clo, chi in corridors):
                        hit = {
                            "genome": sp,
                            "chr": bc,
                            "n_units": int(feat["n_units"]),
                            "pos_bp": (fs + fe) // 2,
                            "head_to_head": bool(feat["head_to_head"]),
                            "strand": str(feat["strand"]),
                            "corridor_bp": corr_width,
                            "source": str(feat.get("source") or "fasta_scan"),
                            "motif": str(feat.get("motif") or ""),
                            "motif_key": str(feat.get("motif_key") or ""),
                            "de_novo_h2h": bool(feat.get("de_novo_h2h")),
                        }
                        pk = (pair, sp, bc, hit["pos_bp"])
                        if pk not in seen_pair_its:
                            seen_pair_its.add(pk)
                            pair_its_hits[pair].append(hit)
                        if da is not None:
                            dk = (da, sp, bc, hit["pos_bp"])
                            if dk not in seen_dir_its:
                                seen_dir_its.add(dk)
                                directed_its_hits[da].append(hit)
                for cs, ce, cu, cmotif in chr_loci:
                    if any(ce >= clo and cs <= chi for clo, chi in corridors):
                        chit = {
                            "genome": sp,
                            "chr": bc,
                            "n_units": cu,
                            "pos_bp": (cs + ce) // 2,
                            "motif_len": len(cmotif),
                        }
                        cpk = (pair, sp, bc, chit["pos_bp"])
                        if cpk not in seen_pair_cen:
                            seen_pair_cen.add(cpk)
                            pair_cen_hits[pair].append(chit)
                        if da is not None:
                            cdk = (da, sp, bc, chit["pos_bp"])
                            if cdk not in seen_dir_cen:
                                seen_dir_cen.add(cdk)
                                directed_cen_hits[da].append(chit)

        if sp_chrs and sp_cen_chr_count >= max(1, min(2, len(sp_chrs))) and (
            sp_cen_chr_count >= math.ceil(0.35 * len(sp_chrs))
        ):
            cen_informative_genomes.add(sp)
            for bid in sp_blocks_present:
                block_cen_assessed_genomes[bid].add(sp)

    min_votes = 2 if len(compatible) >= 2 else 1
    min_cen_votes = 2 if len(cen_informative_genomes) >= 2 else 1
    conserved_cen_msus = (
        {m for m, s in msu_cen_votes.items() if len(s) >= min_cen_votes}
        if cen_informative_genomes or msu_cen_votes
        else set()
    )
    conserved_telo_extremities = {
        ext for ext, s in ext_telo_votes.items() if len(s) >= min_votes
    }
    conserved_telo_msus = {
        m for m, s in msu_telo_votes.items() if len(s) >= min_votes
    } | {ext[0] for ext in conserved_telo_extremities}

    # Background permutation calibration across all observed junction corridors
    background_null = _corridor_background_permutation_test(
        corridor_specs,
        chr_lengths_by_loc,
        its_by_sp_chr,
        cen_by_sp_chr,
        seed=permutation_seed,
        n_permutations=n_permutations,
    )

    # Precompute per-genome (and motif-stratified) non-breakpoint background densities for qualifying ITS tiers
    sp_genome_len: dict[str, int] = defaultdict(int)
    sp_bg_len: dict[str, int] = defaultdict(int)
    sp_bg_h2h_count: dict[str, int] = defaultdict(int)
    sp_bg_long_count: dict[str, int] = defaultdict(int)
    sp_bg_h2h_by_motif: dict[tuple[str, str], int] = defaultdict(int)
    sp_bg_long_by_motif: dict[tuple[str, str], int] = defaultdict(int)
    for (sp, bc), clen in chr_lengths_by_loc.items():
        sp_genome_len[sp] += clen
        merged_corrs = _merge_bp_intervals(observed_corridors_by_sp.get(sp, {}).get(bc, ()))
        corr_bp = sum(e - s for s, e in merged_corrs)
        sp_bg_len[sp] += max(0, clen - corr_bp)
        for feat in its_by_sp_chr.get((sp, bc), ()):
            in_corr = any(feat["end"] >= s and feat["start"] <= e for s, e in merged_corrs)
            if in_corr:
                continue
            mkey = str(feat.get("motif_key") or "")
            if feat.get("head_to_head"):
                sp_bg_h2h_count[sp] += 1
                if mkey:
                    sp_bg_h2h_by_motif[(sp, mkey)] += 1
            if int(feat.get("n_units", 0)) >= 15:
                sp_bg_long_count[sp] += 1
                if mkey:
                    sp_bg_long_by_motif[(sp, mkey)] += 1

    # Positive composite fusion-scar candidates for optional D1 Sankoff tie-breaking:
    # join (e1, e2) must carry head-to-head (or >=15-unit) ITS scar in carrier genomes,
    # both joined extremities must be observed as terminal telomeres in unfused genomes,
    # AND the ITS hit must pass background-density FDR calibration (Discipline #5).
    candidate_eej_pvals: list[tuple[DirectedAdjacency, float, dict]] = []
    for da, hits in sorted(directed_its_hits.items()):
        qual_hits = [
            h for h in hits if h.get("head_to_head") or h.get("n_units", 0) >= 15
        ]
        if not qual_hits:
            continue
        carriers = directed_carriers.get(da, set())
        e1, e2 = da
        u1 = ext_telo_votes.get(e1, set()) - carriers
        u2 = ext_telo_votes.get(e2, set()) - carriers
        if not (u1 and u2):
            continue
        best_p_by_genome: dict[str, float] = {}
        bg_densities: dict[str, float] = {}
        for h in qual_hits:
            sp = str(h["genome"])
            w = max(1, int(h.get("corridor_bp") or (2 * junction_flank_bp)))
            tot_len = max(1, sp_genome_len.get(sp, 0))
            bg_len = max(1, sp_bg_len.get(sp, tot_len))
            mkey = str(h.get("motif_key") or "")
            if h.get("head_to_head"):
                bg_n = (
                    sp_bg_h2h_by_motif.get((sp, mkey), 0)
                    if mkey
                    else sp_bg_h2h_count.get(sp, 0)
                )
            else:
                bg_n = (
                    sp_bg_long_by_motif.get((sp, mkey), 0)
                    if mkey
                    else sp_bg_long_count.get(sp, 0)
                )
            bg_rate = bg_n / bg_len
            bg_densities[sp] = round(bg_rate * 1_000_000.0, 4)
            if bg_n > 0:
                p_hit = 1.0 - math.exp(-bg_rate * w)
            else:
                p_hit = min(1.0, w / tot_len)
            prev_p = best_p_by_genome.get(sp)
            if prev_p is None or p_hit < prev_p:
                best_p_by_genome[sp] = p_hit
        combined_p = 1.0
        for p_val in best_p_by_genome.values():
            combined_p *= p_val
        candidate_eej_pvals.append((
            da,
            combined_p,
            {
                "join": f"{da[0][0]}:{da[0][1]}~{da[1][0]}:{da[1][1]}",
                "n_carrier_genomes_with_hit": len(best_p_by_genome),
                "p_value": round(combined_p, 6),
                "bg_density_per_mb": bg_densities,
            },
        ))

    # Benjamini-Hochberg FDR across all candidate joins
    certified_derived_eej_joins: set[DirectedAdjacency] = set()
    per_join_calibration: list[dict] = []
    if candidate_eej_pvals:
        ranked_cands = sorted(candidate_eej_pvals, key=lambda item: (item[1], item[0]))
        m_tests = len(ranked_cands)
        fdrs = [0.0] * m_tests
        running_min = 1.0
        for idx in range(m_tests - 1, -1, -1):
            raw_fdr = ranked_cands[idx][1] * m_tests / (idx + 1)
            running_min = min(running_min, min(1.0, raw_fdr))
            fdrs[idx] = running_min
        for (da, _pval, info), fdr in zip(ranked_cands, fdrs):
            certified = fdr <= certification_fdr
            info["fdr"] = round(fdr, 6)
            info["certified"] = certified
            per_join_calibration.append(info)
            if certified:
                certified_derived_eej_joins.add(da)
    background_null["certification_fdr_threshold"] = float(certification_fdr)
    background_null["per_join_calibration"] = per_join_calibration

    return {
        "loaded": bool(compatible),
        "mode": "contiguous",
        "evidence_dir": str(evidence_dir),
        "compatible_genomes": compatible,
        "skipped_genomes": skipped,
        "cen_informative_genomes": sorted(cen_informative_genomes),
        "block_cen_assessed_genomes": dict(block_cen_assessed_genomes),
        "leaf_qc": leaf_qc,
        "leaf_cen_counts": leaf_cen_counts,
        "leaf_cen_blocks": {k: list(v) for k, v in leaf_cen_blocks.items()},
        "leaf_terminal_telo_blocks": leaf_terminal_telo_blocks,
        "msu_cen_votes": {m: sorted(s) for m, s in sorted(msu_cen_votes.items())},
        "msu_telo_votes": {m: sorted(s) for m, s in sorted(msu_telo_votes.items())},
        "ext_telo_votes": {ext: sorted(s) for ext, s in sorted(ext_telo_votes.items())},
        "ext_free_genomes": {ext: sorted(s) for ext, s in sorted(ext_free_genomes.items())},
        "conserved_cen_msus": conserved_cen_msus,
        "conserved_telo_msus": conserved_telo_msus,
        "conserved_telo_extremities": conserved_telo_extremities,
        "pair_its_hits": dict(pair_its_hits),
        "pair_cen_hits": dict(pair_cen_hits),
        "directed_its_hits": dict(directed_its_hits),
        "directed_cen_hits": dict(directed_cen_hits),
        "directed_carriers": {da: sorted(s) for da, s in directed_carriers.items()},
        "certified_derived_eej_joins": sorted(certified_derived_eej_joins),
        "background_null": background_null,
        "total_n_gaps": total_n_gaps,
    }


def _apply_fissions(chromosomes: list[list[str]], fission_pairs: list[tuple[str, str]]) -> tuple[list[list[str]], set[int], set[str]]:
    cut_set = {frozenset(p) for p in fission_pairs}
    out, highlighted, changed = [], set(), set()
    for chain in chromosomes:
        pieces, cur, was_cut = [], ([chain[0]] if chain else []), False
        for a, b in zip(chain, chain[1:]):
            if frozenset((a, b)) in cut_set:
                pieces.append(cur)
                cur, was_cut = [b], True
                changed.update((a, b))
            else:
                cur.append(b)
        if cur:
            pieces.append(cur)
        for piece in pieces:
            if was_cut:
                highlighted.add(len(out))
            out.append(piece)
    return out, highlighted, changed


def _apply_fusions(chromosomes: list[list[str]], fusion_pairs: list[tuple[str, str]]) -> tuple[list[list[str]], set[int], set[str], int]:
    chains = [list(c) for c in chromosomes if c]
    hi, changed, applied = set(), set(), 0
    for a, b in fusion_pairs:
        ia = next((i for i, c in enumerate(chains) if c and (c[0] == a or c[-1] == a)), None)
        ib = next((i for i, c in enumerate(chains) if i != ia and c and (c[0] == b or c[-1] == b)), None)
        if ia is None or ib is None:
            continue
        ca = chains[ia] if chains[ia][-1] == a else list(reversed(chains[ia]))
        cb = chains[ib] if chains[ib][0] == b else list(reversed(chains[ib]))
        chains[ia], chains[ib] = ca + cb, []
        hi.add(ia)
        changed.update((a, b))
        applied += 1
    compact, compact_hi = [], set()
    for i, c in enumerate(chains):
        if c:
            if i in hi:
                compact_hi.add(len(compact))
            compact.append(c)
    return compact, compact_hi, changed, applied


def _classify_coupled_branch_events(
    parent_chrs: list[list[str]], fissions: list[tuple[str, str]], fusions: list[tuple[str, str]]
) -> tuple[list[dict], str]:
    edge_chroms: dict[frozenset[str], set[int]] = defaultdict(set)
    end_chroms: dict[str, set[int]] = defaultdict(set)
    for idx, chain in enumerate(parent_chrs):
        if not chain:
            continue
        end_chroms[chain[0]].add(idx)
        end_chroms[chain[-1]].add(idx)
        for a, b in zip(chain, chain[1:]):
            edge_chroms[frozenset((a, b))].add(idx)

    fis_sorted = sorted({tuple(sorted(p)) for p in fissions})
    fus_set = {frozenset(p) for p in fusions}
    used_fis, used_fus, coupled = set(), set(), []
    for i, p1 in enumerate(fis_sorted):
        k1 = frozenset(p1)
        if k1 in used_fis:
            continue
        a, b = p1
        for p2 in fis_sorted[i + 1 :]:
            k2 = frozenset(p2)
            if k2 in used_fis or len({a, b, *p2}) != 4:
                continue
            c, d = p2
            matched = next(
                ((q1, q2) for q1, q2 in ((frozenset((a, c)), frozenset((b, d))), (frozenset((a, d)), frozenset((b, c))))
                 if q1 in fus_set and q2 in fus_set and q1 not in used_fus and q2 not in used_fus),
                None,
            )
            if matched is None:
                continue
            q1, q2 = matched
            used_fis.update((k1, k2))
            used_fus.update((q1, q2))
            c1, c2 = edge_chroms.get(k1, set()), edge_chroms.get(k2, set())
            kind = "inversion_2break" if (c1 and c1 == c2 and len(c1) == 1) else "rct"
            coupled.append({"kind": kind, "broken": [list(p1), list(p2)], "gained": [sorted(q1), sorted(q2)]})
            break

    rem_fis = [p for p in fis_sorted if frozenset(p) not in used_fis]
    rem_fus = sorted({tuple(sorted(p)) for p in fusions if frozenset(p) not in used_fus})
    broken_msus = {m for p in rem_fis for m in p}
    for a, b in rem_fus:
        ca, cb = end_chroms.get(a, set()), end_chroms.get(b, set())
        is_eej = bool(ca) and bool(cb) and ca != cb and a not in broken_msus and b not in broken_msus
        coupled.append({"kind": "eej" if is_eej else "fusion", "broken": [], "gained": [[a, b]]})
    for a, b in rem_fis:
        coupled.append({"kind": "fission", "broken": [[a, b]], "gained": []})

    counts = Counter(ev["kind"] for ev in coupled)
    parts = [
        lbl for key, lbl in (
            ("rct", f"{counts['rct']} RCT"), ("inversion_2break", f"{counts['inversion_2break']} INV"),
            ("eej", f"{counts['eej']} EEJ"), ("fission", f"-{counts['fission']} FIS"), ("fusion", f"+{counts['fusion']} FUS"),
        ) if counts[key]
    ]
    return coupled, " · ".join(parts)


_RE_DIR_EDGE = re.compile(r"([A-Za-z0-9_.-]+):([ht])~([A-Za-z0-9_.-]+):([ht])")


def _detect_physical_ncf_flanks(
    parent_chrs: list[list[str]],
    child_node: KaryotypeNode | None,
    desc_leaf_nodes: list[KaryotypeNode],
    *,
    satellite_exclusions: dict[str, set[tuple[str, str]]] | None = None,
    min_flank_cols: int = 20,
    min_flank_frac: float = 0.10,
) -> dict[frozenset[str], dict]:
    """Detect ``A_left - B - A_right`` Nested Chromosome Fusion flanking in physical blocks.

    Single-block ancestral chromosomes (such as grass ``AGK12`` protochromosomes
    in Murat 2010) collapse ``A_left - B - A_right`` to a single centroid edge
    ``A~B`` in the directed adjacency graph.  Inspecting physical ``ChromosomeView``
    block runs recovers the exact flanking signature where distinct parent
    chromosome ``A`` flanks inserted parent chromosome ``B`` on both sides.
    """
    if child_node is None or not parent_chrs:
        return {}
    p_chr_of: dict[str, int] = {}
    p_chr_blocks: dict[int, list[str]] = {}
    for ci, ch in enumerate(parent_chrs):
        p_chr_blocks[ci] = sorted(set(ch))
        for bid in ch:
            p_chr_of[bid] = ci

    child_cooccur: set[frozenset[int]] | None = None
    if child_node.kind == "leaf":
        inspect_targets = [(child_node.node_id, child_node.chromosomes)]
    else:
        child_cooccur = set()
        for cv in child_node.chromosomes:
            c_set = {p_chr_of[m] for m in cv.msu_order if m in p_chr_of}
            c_list = sorted(c_set)
            for i, ca in enumerate(c_list):
                for cb in c_list[i + 1 :]:
                    child_cooccur.add(frozenset((ca, cb)))
        if not child_cooccur:
            return {}
        inspect_targets = [(lf.node_id, lf.chromosomes) for lf in desc_leaf_nodes]

    sat_excl = satellite_exclusions or {}
    cooccur_genomes_by_pair: dict[frozenset[int], set[str]] = defaultdict(set)
    by_chr_pair: dict[tuple[int, int], dict] = {}
    for genome_id, chrom_views in inspect_targets:
        excl_here = sat_excl.get(genome_id, set())
        for cv in chrom_views:
            runs: list[tuple[str, int, int]] = []
            for blk in cv.blocks:
                if blk.status != "present":
                    continue
                bid = blk.msu_id
                if (cv.chr_id, bid) in excl_here:
                    continue
                ci = p_chr_of.get(bid)
                if ci is None:
                    continue
                w = blk.n_columns if blk.n_columns > 0 else max(1, blk.end - blk.start + 1)
                if runs and runs[-1][0] == bid and runs[-1][2] == ci:
                    runs[-1] = (bid, runs[-1][1] + w, ci)
                else:
                    runs.append((bid, w, ci))
            if len(runs) < 2:
                continue
            present_cis = sorted({ci for _, _, ci in runs})
            if len(present_cis) < 2:
                continue
            for idx_a, ca in enumerate(present_cis):
                for cb in present_cis[idx_a + 1 :]:
                    cooccur_genomes_by_pair[frozenset((ca, cb))].add(genome_id)
            if len(runs) < 3:
                continue
            for ca in present_cis:
                tot_a = sum(w for _, w, ci in runs if ci == ca)
                floor_a = max(min_flank_cols, min_flank_frac * tot_a)
                for cb in present_cis:
                    if ca == cb:
                        continue
                    if child_cooccur is not None and frozenset((ca, cb)) not in child_cooccur:
                        continue
                    cb_idxs = [idx for idx, (_, _, ci) in enumerate(runs) if ci == cb]
                    if not cb_idxs:
                        continue
                    first_b, last_b = cb_idxs[0], cb_idxs[-1]
                    left_a = sum(w for idx, (_, w, ci) in enumerate(runs) if ci == ca and idx < first_b)
                    right_a = sum(w for idx, (_, w, ci) in enumerate(runs) if ci == ca and idx > last_b)
                    if left_a >= floor_a and right_a >= floor_a:
                        ca_blks = sorted({b for b, _, ci in runs if ci == ca})
                        cb_blks = sorted({b for b, _, ci in runs if ci == cb})
                        rec = by_chr_pair.setdefault(
                            (ca, cb),
                            {
                                "outer_blocks": ca_blks,
                                "inner_blocks": cb_blks,
                                "left_cols": left_a,
                                "right_cols": right_a,
                                "chrom": cv.chr_id,
                                "genomes": [],
                            },
                        )
                        if genome_id not in rec["genomes"]:
                            rec["genomes"].append(genome_id)
                        if min(left_a, right_a) > min(rec["left_cols"], rec["right_cols"]):
                            rec["left_cols"] = left_a
                            rec["right_cols"] = right_a
                            rec["chrom"] = cv.chr_id
                            rec["outer_blocks"] = ca_blks
                            rec["inner_blocks"] = cb_blks

    pair_map: dict[frozenset[str], dict] = {}
    for (ca, cb), rec in sorted(by_chr_pair.items()):
        rec["genomes"] = sorted(rec["genomes"])
        # For internal branches, require majority consensus among descendant
        # leaves where (ca, cb) co-occur so a single leaf-private inversion
        # cannot fabricate an ancestral NCF on a deep internal branch.
        if child_node.kind != "leaf":
            n_co = len(cooccur_genomes_by_pair.get(frozenset((ca, cb)), ()))
            if n_co >= 2 and 2 * len(rec["genomes"]) < n_co:
                continue
        for ba in p_chr_blocks.get(ca, ()):
            for bb in p_chr_blocks.get(cb, ()):
                if ba != bb:
                    pair_map.setdefault(frozenset((ba, bb)), rec)
    return pair_map


def _fmt_dir_adj(da: DirectedAdjacency) -> str:
    (b1, s1), (b2, s2) = da
    return f"{b1}:{s1}~{b2}:{s2}"


def _parse_dir_adj(token: str) -> DirectedAdjacency | None:
    ms = _RE_DIR_EDGE.findall(token)
    if not ms:
        return None
    b1, s1, b2, s2 = ms[0]
    return canonical_directed_adjacency((b1, s1), (b2, s2))


def _classify_directed_coupled_events(
    parent_oriented: list[list[tuple[str, str]]],
    edge_evs: list[BranchEvent],
    *,
    physical_ncf_flanks: dict[frozenset[str], dict] | None = None,
    damped_pairs: set[frozenset[str]] | None = None,
) -> tuple[list[dict], str]:
    """Classify directed branch events using exact signed-extremity DCJ patterns and NCF flanking."""
    ext_chrom: dict[tuple[str, str], int] = {}
    free_end_chrom: dict[tuple[str, str], int] = {}
    edge_chrom: dict[tuple[tuple[str, str], tuple[str, str]], int] = {}
    edge_side_free: dict[
        tuple[tuple[tuple[str, str], tuple[str, str]], tuple[str, str]],
        tuple[str, str],
    ] = {}
    for ci, ch in enumerate(parent_oriented):
        if not ch:
            continue
        for b, _ in ch:
            ext_chrom[(b, "h")] = ci
            ext_chrom[(b, "t")] = ci
        b0, o0 = ch[0]
        b1, o1 = ch[-1]
        left_free = (b0, "h" if o0 == "+" else "t")
        right_free = (b1, "t" if o1 == "+" else "h")
        free_end_chrom[left_free] = ci
        free_end_chrom[right_free] = ci
        for (ba, oa), (bb, ob) in zip(ch, ch[1:]):
            ea = (ba, "t" if oa == "+" else "h")
            eb = (bb, "h" if ob == "+" else "t")
            ce = canonical_directed_adjacency(ea, eb)
            edge_chrom[ce] = ci
            edge_side_free[(ce, ea)] = left_free
            edge_side_free[(ce, eb)] = right_free

    ncf_flanks = physical_ncf_flanks or {}
    damped = damped_pairs or set()
    coupled: list[dict] = []
    lost_joins: list[tuple[tuple[str, str], tuple[str, str]]] = []
    gained_joins: list[tuple[tuple[str, str], tuple[str, str]]] = []

    for ev in edge_evs:
        if ev.kind in ("rct", "inversion"):
            before, _, after = ev.detail.partition(" -> ")
            b_dir = [
                canonical_directed_adjacency((m[0], m[1]), (m[2], m[3]))
                for m in _RE_DIR_EDGE.findall(before)
            ]
            g_dir = [
                canonical_directed_adjacency((m[0], m[1]), (m[2], m[3]))
                for m in _RE_DIR_EDGE.findall(after)
            ]
            b_pairs = [sorted((da[0][0], da[1][0])) for da in b_dir]
            g_pairs = [sorted((da[0][0], da[1][0])) for da in g_dir]
            if ev.kind == "inversion" and (
                ev.detail.startswith("1-break") or (len(b_pairs) == 1 and len(g_pairs) == 1)
            ):
                kind = "inversion_terminal"
            elif ev.kind == "inversion":
                kind = "inversion_2break"
            else:
                kind = "rct"
            coupled.append({
                "kind": kind,
                "broken": b_pairs,
                "gained": g_pairs,
                "broken_directed": [_fmt_dir_adj(da) for da in b_dir],
                "gained_directed": [_fmt_dir_adj(da) for da in g_dir],
            })
        elif ev.kind == "fission":
            ms = _RE_DIR_EDGE.findall(ev.detail)
            if ms:
                m = ms[0]
                dj = canonical_directed_adjacency((m[0], m[1]), (m[2], m[3]))
                if frozenset((dj[0][0], dj[1][0])) not in damped:
                    lost_joins.append(dj)
        elif ev.kind == "fusion":
            ms = _RE_DIR_EDGE.findall(ev.detail)
            if ms:
                m = ms[0]
                dj = canonical_directed_adjacency((m[0], m[1]), (m[2], m[3]))
                if frozenset((dj[0][0], dj[1][0])) not in damped:
                    gained_joins.append(dj)

    lost_joins = sorted(set(lost_joins))
    gained_joins = sorted(set(gained_joins))
    used_l: set[int] = set()
    used_g: set[int] = set()

    # Map extremity -> indices in gained_joins
    g_by_ext: dict[tuple[str, str], list[int]] = defaultdict(list)
    for gi, (e1, e2) in enumerate(gained_joins):
        g_by_ext[e1].append(gi)
        g_by_ext[e2].append(gi)

    # 1. Nested Chromosome Fusion (NCF / NCI): 1L (a~b on C1) + 2G (a~c, b~d) where c,d are free ends of SAME C2
    for li, l_edge in enumerate(lost_joins):
        if li in used_l:
            continue
        ci = edge_chrom.get(l_edge)
        if ci is None:
            continue
        a, b = l_edge
        matched_ncf = None
        for g1_i in g_by_ext.get(a, ()):
            if g1_i in used_g:
                continue
            g1 = gained_joins[g1_i]
            c = g1[1] if g1[0] == a else g1[0]
            c_chr = free_end_chrom.get(c)
            if c_chr is None or c_chr == ci:
                continue
            for g2_i in g_by_ext.get(b, ()):
                if g2_i in used_g or g2_i == g1_i:
                    continue
                g2 = gained_joins[g2_i]
                d = g2[1] if g2[0] == b else g2[0]
                if d != c and free_end_chrom.get(d) == c_chr:
                    matched_ncf = (g1_i, g2_i, c, d)
                    break
            if matched_ncf is not None:
                break
        if matched_ncf is not None:
            g1_i, g2_i, c, d = matched_ncf
            used_l.add(li)
            used_g.update((g1_i, g2_i))
            g1, g2 = gained_joins[g1_i], gained_joins[g2_i]
            coupled.append({
                "kind": "ncf",
                "detection_mode": "directed_graph",
                "outer_blocks": sorted((a[0], b[0])),
                "inner_blocks": sorted({c[0], d[0]}),
                "donor_extremities": [f"{c[0]}:{c[1]}", f"{d[0]}:{d[1]}"],
                "broken": [sorted((a[0], b[0]))],
                "gained": [sorted((g1[0][0], g1[1][0])), sorted((g2[0][0], g2[1][0]))],
                "broken_directed": [_fmt_dir_adj(l_edge)],
                "gained_directed": [_fmt_dir_adj(g1), _fmt_dir_adj(g2)],
            })

    # 2. 1-break Terminal Inversion fallback (when called with raw fission+fusion events):
    #    1L (a~b on C) + 1G (anchor~c) where c is the outer free end on the SAME side of the cut as `other`.
    for li, l_edge in enumerate(lost_joins):
        if li in used_l:
            continue
        ci = edge_chrom.get(l_edge)
        if ci is None:
            continue
        a, b = l_edge
        matched_ti = None
        for anchor, other in ((a, b), (b, a)):
            expected_free = edge_side_free.get((l_edge, other))
            for gi in g_by_ext.get(anchor, ()):
                if gi in used_g:
                    continue
                g = gained_joins[gi]
                c = g[1] if g[0] == anchor else g[0]
                if c != other and (
                    c == expected_free
                    if expected_free is not None
                    else free_end_chrom.get(c) == ci
                ):
                    matched_ti = gi
                    break
            if matched_ti is not None:
                break
        if matched_ti is not None:
            used_l.add(li)
            used_g.add(matched_ti)
            g = gained_joins[matched_ti]
            coupled.append({
                "kind": "inversion_terminal",
                "broken": [sorted((a[0], b[0]))],
                "gained": [sorted((g[0][0], g[1][0]))],
                "broken_directed": [_fmt_dir_adj(l_edge)],
                "gained_directed": [_fmt_dir_adj(g)],
            })

    # 3. Segment Excision: 2L (a~x, y~b on SAME C) + 1G (a~b)
    for gi, g_edge in enumerate(gained_joins):
        if gi in used_g:
            continue
        a, b = g_edge
        ca, cb = ext_chrom.get(a), ext_chrom.get(b)
        if ca is None or ca != cb:
            continue
        l_a = next((li for li, le in enumerate(lost_joins) if li not in used_l and edge_chrom.get(le) == ca and a in le), None)
        l_b = next((li for li, le in enumerate(lost_joins) if li not in used_l and li != l_a and edge_chrom.get(le) == ca and b in le), None)
        if l_a is not None and l_b is not None:
            used_l.update((l_a, l_b))
            used_g.add(gi)
            la, lb = lost_joins[l_a], lost_joins[l_b]
            coupled.append({
                "kind": "excision",
                "broken": [sorted((la[0][0], la[1][0])), sorted((lb[0][0], lb[1][0]))],
                "gained": [sorted((a[0], b[0]))],
                "broken_directed": [_fmt_dir_adj(la), _fmt_dir_adj(lb)],
                "gained_directed": [_fmt_dir_adj(g_edge)],
            })

    # 4. Unbalanced / Terminal Translocation (uRTA): 1L (a~b on C1) + 1G (a~c) where c is free end of C2 != C1
    for li, l_edge in enumerate(lost_joins):
        if li in used_l:
            continue
        ci = edge_chrom.get(l_edge)
        if ci is None:
            continue
        a, b = l_edge
        matched_ut = None
        for anchor in (a, b):
            for gi in g_by_ext.get(anchor, ()):
                if gi in used_g:
                    continue
                g = gained_joins[gi]
                c = g[1] if g[0] == anchor else g[0]
                c_chr = free_end_chrom.get(c)
                if c_chr is not None and c_chr != ci:
                    matched_ut = gi
                    break
            if matched_ut is not None:
                break
        if matched_ut is not None:
            used_l.add(li)
            used_g.add(matched_ut)
            g = gained_joins[matched_ut]
            coupled.append({
                "kind": "translocation",
                "broken": [sorted((a[0], b[0]))],
                "gained": [sorted((g[0][0], g[1][0]))],
                "broken_directed": [_fmt_dir_adj(l_edge)],
                "gained_directed": [_fmt_dir_adj(g)],
            })

    # 5. Physical-flanking NCF vs clean EEJ vs remaining FUS / FIS
    rem_lost_exts = {e for li, le in enumerate(lost_joins) if li not in used_l for e in le}
    for gi, (e1, e2) in enumerate(gained_joins):
        if gi in used_g:
            continue
        pair = frozenset((e1[0], e2[0]))
        c1_ext, c2_ext = ext_chrom.get(e1), ext_chrom.get(e2)
        if pair in ncf_flanks and c1_ext is not None and c2_ext is not None and c1_ext != c2_ext:
            flank_info = ncf_flanks[pair]
            coupled.append({
                "kind": "ncf",
                "detection_mode": "physical_flanking",
                "outer_blocks": list(flank_info["outer_blocks"]),
                "inner_blocks": list(flank_info["inner_blocks"]),
                "flanking_evidence": dict(flank_info),
                "broken": [],
                "gained": [sorted((e1[0], e2[0]))],
                "broken_directed": [],
                "gained_directed": [_fmt_dir_adj((e1, e2))],
            })
            continue
        c1, c2 = free_end_chrom.get(e1), free_end_chrom.get(e2)
        is_eej = (
            c1 is not None and c2 is not None and c1 != c2
            and e1 not in rem_lost_exts and e2 not in rem_lost_exts
        )
        coupled.append({
            "kind": "eej" if is_eej else "fusion",
            "broken": [],
            "gained": [sorted((e1[0], e2[0]))],
            "broken_directed": [],
            "gained_directed": [_fmt_dir_adj((e1, e2))],
        })
    for li, (e1, e2) in enumerate(lost_joins):
        if li in used_l:
            continue
        coupled.append({
            "kind": "fission",
            "broken": [sorted((e1[0], e2[0]))],
            "gained": [],
            "broken_directed": [_fmt_dir_adj((e1, e2))],
            "gained_directed": [],
        })

    return coupled, _format_coupled_summary(coupled)


def _format_coupled_summary(coupled: list[dict]) -> str:
    """Format a concise deterministic summary label for coupled branch events."""
    counts = Counter(ev["kind"] for ev in coupled)
    n_inv = (
        counts["inversion_2break"]
        + counts["inversion_terminal"]
        + counts["inversion_satellite"]
    )
    n_ncf = counts["ncf"] + counts["nci"]
    n_fis = counts["fission"] + counts["fission_intra_block"]
    parts = [
        lbl for cnt, lbl in (
            (counts["rct"], f"{counts['rct']} RCT"),
            (n_inv, f"{n_inv} INV"),
            (counts["inversion_ambiguous"], f"{counts['inversion_ambiguous']} INV?"),
            (n_ncf, f"{n_ncf} NCF"),
            (counts["translocation"], f"{counts['translocation']} uRTA"),
            (counts["excision"], f"{counts['excision']} EXC"),
            (counts["eej"], f"{counts['eej']} EEJ"),
            (n_fis, f"-{n_fis} FIS"),
            (counts["fusion"], f"+{counts['fusion']} FUS"),
        ) if cnt
    ]
    return " · ".join(parts)


def _audit_intra_clsb_leaf_fissions(
    pname: str,
    cname: str,
    karyo_nodes: dict[str, KaryotypeNode],
    nodes_result: NodesResult,
    *,
    scaffold_set: set[str],
    intra_clsb_splits: dict[str, list[dict]] | None = None,
    seq_ev: dict | None = None,
) -> list[dict]:
    """Detect private leaf fissions inside CLSB-merged single-copy blocks."""
    c_kn = karyo_nodes.get(cname)
    if c_kn is None or c_kn.kind != "leaf" or cname in scaffold_set:
        return []
    p_st = nodes_result.nodes.get(pname)
    c_st = nodes_result.nodes.get(cname)
    p_fams = p_st.families if p_st is not None else set()

    split_records: list[dict] = []
    if intra_clsb_splits is not None and cname in intra_clsb_splits:
        for rec in intra_clsb_splits[cname]:
            bid = str(rec["block_id"])
            if p_fams and bid not in p_fams:
                continue
            chrs = list(rec.get("chromosomes", ()))
            copy_c = max(1, int(rec.get("copy_count", 1)))
            n_extra = max(0, int(rec.get("n_extra_fissions", len(chrs) - copy_c)))
            if n_extra <= 0 or len(chrs) < 2:
                continue
            split_records.append({
                "block_id": bid,
                "chromosomes": chrs,
                "copy_count": copy_c,
                "n_extra": n_extra,
            })
    else:
        chr_cols_by_block: dict[str, list[tuple[str, int]]] = defaultdict(list)
        for cv in c_kn.chromosomes:
            cols_here: Counter[str] = Counter()
            for blk in cv.blocks:
                if blk.status == "present":
                    cols_here[blk.msu_id] += (
                        blk.n_columns if blk.n_columns > 0 else max(1, blk.end - blk.start + 1)
                    )
            for bid in sorted(set(cv.msu_order)):
                if bid in cols_here or bid in cv.msu_order:
                    chr_cols_by_block[bid].append((cv.chr_id, cols_here.get(bid, 0)))
        for bid, chrs in sorted(chr_cols_by_block.items()):
            if p_fams and bid not in p_fams:
                continue
            copy_c = max(1, c_st.copy_counts.get(bid, 1) if c_st is not None else 1)
            if len(chrs) > copy_c:
                split_records.append({
                    "block_id": bid,
                    "chromosomes": [{"chr_id": c, "n_columns": nc} for c, nc in chrs],
                    "copy_count": copy_c,
                    "n_extra": len(chrs) - copy_c,
                })

    ev_loaded = bool(seq_ev and seq_ev.get("loaded") and seq_ev.get("mode") == "contiguous")
    compatible_set = set(seq_ev.get("compatible_genomes", ())) if ev_loaded else set()
    leaf_cen_blocks = (seq_ev or {}).get("leaf_cen_blocks", {})
    leaf_telo_tips = (seq_ev or {}).get("leaf_terminal_telo_blocks", {})
    conserved_cen = (seq_ev or {}).get("conserved_cen_msus", set())

    emitted: list[dict] = []
    for rec in split_records:
        bid = rec["block_id"]
        chr_desc = ", ".join(
            f"{item['chr_id']} ({item.get('n_columns', 0)} cols)"
            for item in rec["chromosomes"]
        )
        chr_ids = [str(item["chr_id"]) for item in rec["chromosomes"]]
        ev_dict: dict = {
            "mechanism_hint": "intra_clsb_leaf_fission",
            "chromosomes": chr_ids,
            "copy_count": rec["copy_count"],
            "centromere_proximity": "unknown",
            "telomere_healing": "unknown",
        }
        if ev_loaded and cname in compatible_set:
            cen_chrs = [
                cid for cid in chr_ids if bid in leaf_cen_blocks.get((cname, cid), ())
            ]
            has_cen = bool(cen_chrs) or (bid in conserved_cen)
            telo_tip_count = sum(
                1
                for cid in chr_ids
                for side_bid in leaf_telo_tips.get((cname, cid), {}).values()
                if side_bid == bid
            )
            # Pigeonhole principle: `copy_count` unsplit copies of `bid` expose at
            # most `2 * copy_count` ancestral ends; > 2*copy_count telomere-capped
            # `bid` termini across the split daughters proves >=1 healed cut end.
            healed = telo_tip_count > 2 * rec["copy_count"]
            ev_dict["centromere_proximity"] = "present" if has_cen else "unknown"
            ev_dict["cen_hits"] = len(cen_chrs)
            ev_dict["telomere_healing"] = "present" if healed else "unknown"
            ev_dict["telo_capped_daughter_tips"] = telo_tip_count
            if has_cen and healed:
                ev_dict["mechanism_hint"] = "centric_fission_supported"
            elif has_cen:
                ev_dict["mechanism_hint"] = "centric_fission_candidate"
            elif healed:
                ev_dict["mechanism_hint"] = "fission_telomere_healed"
            ev_dict["genomes"] = [cname] if (has_cen or healed) else []
        for split_idx in range(rec["n_extra"]):
            emitted.append({
                "kind": "fission",
                "subtype": "intra_clsb_leaf_fission",
                "families": [bid],
                "chromosomes": chr_ids,
                "split_index": split_idx + 1,
                "detail": f"intra-block leaf fission: {bid} split across chromosomes {chr_desc}",
                "evidence": dict(ev_dict),
            })
    return emitted


def _detect_internal_node_oscillations(
    tree_root: TreeNode,
    events_by_edge: dict[tuple[str, str], list[BranchEvent]],
    nodes_result: NodesResult,
) -> dict[tuple[str, str], set[frozenset[str]]]:
    """Identify spurious ``fission -> re-fusion`` oscillations at internal nodes.

    When an unpolarized intrachromosomal inversion or extremity degree conflict
    causes an internal node ``N`` to leave a block pair ``{a, b}`` broken on
    ``parent -> N`` (or disconnected at ``N``) while *every* child of ``N``
    carrying ``{a, b}`` immediately gains a fusion on the exact same unordered
    pair ``{a, b}`` (with opposite directed extremities across children), mark
    those edges so event reporting damps the spurious oscillation instead of
    counting synthetic child EEJs.
    """
    damped_by_edge: dict[tuple[str, str], set[frozenset[str]]] = defaultdict(set)
    for node in tree_root.traverse("preorder"):
        if node.is_root() or not node.children or len(node.children) < 2:
            continue
        nid = node.name
        pname = node.parent.name
        p_edge = (pname, nid)
        parent_fissions = {
            frozenset(ev.families)
            for ev in events_by_edge.get(p_edge, ())
            if ev.kind == "fission" and len(ev.families) == 2
        }
        node_conflict_pairs = {
            frozenset((str(c["adjacency"][0][0]), str(c["adjacency"][1][0])))
            for c in (nodes_result.nodes[nid].adjacency_conflicts if nid in nodes_result.nodes else ())
            if isinstance(c.get("adjacency"), list) and len(c["adjacency"]) == 2
        }
        wgd_children = {
            ch.name
            for ch in node.children
            if any(ev.kind == "wgd" for ev in events_by_edge.get((nid, ch.name), ()))
            or (ch.name in nodes_result.nodes and nodes_result.nodes[ch.name].multiplicity > 1)
        }
        child_fusion_dir: dict[frozenset[str], dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
        for ch in node.children:
            if ch.name in wgd_children:
                continue
            for ev in events_by_edge.get((nid, ch.name), ()):
                if ev.kind == "fusion" and len(ev.families) == 2:
                    pair = frozenset(ev.families)
                    ms = _RE_DIR_EDGE.findall(ev.detail)
                    sig = f"{ms[0][0]}:{ms[0][1]}~{ms[0][2]}:{ms[0][3]}" if ms else ev.detail
                    child_fusion_dir[pair][ch.name].add(sig)

        for pair, by_ch in child_fusion_dir.items():
            a_b = tuple(sorted(pair))
            eligible_children = [
                ch.name for ch in node.children
                if ch.name not in wgd_children
                and (st := nodes_result.nodes.get(ch.name)) is not None
                and a_b[0] in st.families
                and a_b[1] in st.families
            ]
            if len(eligible_children) < 2:
                continue
            if not all(ch_name in by_ch for ch_name in eligible_children):
                continue
            distinct_dirs = {sig for sigs in by_ch.values() for sig in sigs}
            if pair in parent_fissions or (pair in node_conflict_pairs and len(distinct_dirs) >= 2):
                if pair in parent_fissions:
                    damped_by_edge[p_edge].add(pair)
                for ch_name in eligible_children:
                    damped_by_edge[(nid, ch_name)].add(pair)
    return dict(damped_by_edge)


def _cross_validate_contiguous_coupled_event(
    ce: dict,
    seq_ev: dict,
    desc_leaf_set: set[str],
    karyo_nodes: dict[str, KaryotypeNode],
) -> dict:
    """Cross-validate one ``contiguous`` coupled branch event against sequence evidence."""
    kind = ce.get("kind", "")
    if not seq_ev.get("loaded") or seq_ev.get("mode") != "contiguous":
        hint = (
            "ncf_flanking_supported"
            if kind == "ncf" and ce.get("detection_mode") == "physical_flanking"
            else ("ncf_graph_topology" if kind == "ncf" else "unknown")
        )
        return {
            "its_scar": "unknown",
            "its_head_to_head": False,
            "centromere_proximity": "unknown",
            "telomere_ends_consumed": "unknown",
            "telomere_healing": "unknown",
            "donor_centromere": "unknown",
            "mechanism_hint": hint,
        }

    compatible_set = set(seq_ev.get("compatible_genomes", ()))
    desc_compat = desc_leaf_set & compatible_set
    dir_its: dict[DirectedAdjacency, list[dict]] = seq_ev.get("directed_its_hits", {})
    dir_cen: dict[DirectedAdjacency, list[dict]] = seq_ev.get("directed_cen_hits", {})
    pair_its: dict[frozenset[str], list[dict]] = seq_ev.get("pair_its_hits", {})
    pair_cen: dict[frozenset[str], list[dict]] = seq_ev.get("pair_cen_hits", {})
    dir_carriers: dict[DirectedAdjacency, list[str]] = seq_ev.get("directed_carriers", {})
    ext_telo: dict[tuple[str, str], list[str]] = seq_ev.get("ext_telo_votes", {})
    conserved_cen: set[str] = seq_ev.get("conserved_cen_msus", set())
    leaf_cen_blocks: dict[tuple[str, str], list[str]] = seq_ev.get("leaf_cen_blocks", {})

    gained_das = [
        da
        for tok in ce.get("gained_directed", ())
        if (da := _parse_dir_adj(tok)) is not None
    ]
    broken_das = [
        da
        for tok in ce.get("broken_directed", ())
        if (da := _parse_dir_adj(tok)) is not None
    ]

    if kind == "ncf":
        outer_set = {str(b) for b in ce.get("outer_blocks", ())}
        inner_set = {str(b) for b in ce.get("inner_blocks", ())}
        its_hits: list[dict] = []
        cen_hits: list[dict] = []
        seen_i: set[tuple] = set()
        seen_c: set[tuple] = set()
        for da in gained_das:
            for h in dir_its.get(da, ()):
                if h["genome"] in desc_compat:
                    k = (h["genome"], h["chr"], h["pos_bp"])
                    if k not in seen_i:
                        seen_i.add(k)
                        its_hits.append(h)
            for h in dir_cen.get(da, ()):
                if h["genome"] in desc_compat:
                    k = (h["genome"], h["chr"], h["pos_bp"])
                    if k not in seen_c:
                        seen_c.add(k)
                        cen_hits.append(h)
        for ba in outer_set:
            for bb in inner_set:
                p = frozenset((ba, bb))
                for h in pair_its.get(p, ()):
                    if h["genome"] in desc_compat:
                        k = (h["genome"], h["chr"], h["pos_bp"])
                        if k not in seen_i:
                            seen_i.add(k)
                            its_hits.append(h)
                for h in pair_cen.get(p, ()):
                    if h["genome"] in desc_compat:
                        k = (h["genome"], h["chr"], h["pos_bp"])
                        if k not in seen_c:
                            seen_c.add(k)
                            cen_hits.append(h)

        # Check whether inserted inner_blocks supplies active centromere on carrier chromosomes
        donor_cen_genomes: set[str] = set()
        for sp in sorted(desc_compat):
            kn = karyo_nodes.get(sp)
            if kn is None:
                continue
            for cv in kn.chromosomes:
                mset = set(cv.msu_order)
                if (mset & outer_set) and (mset & inner_set):
                    cblks = set(leaf_cen_blocks.get((sp, cv.chr_id), ()))
                    if cblks & inner_set:
                        donor_cen_genomes.add(sp)
        donor_cen_present = bool(donor_cen_genomes) or bool(inner_set & conserved_cen)

        # Donor telomere ends in non-NCF relatives
        donor_telo_ok = False
        donor_exts_raw = ce.get("donor_extremities", ())
        if len(donor_exts_raw) == 2:
            parsed_d: list[tuple[str, str]] = []
            for tok in donor_exts_raw:
                b_id, sep, side = str(tok).partition(":")
                if sep and side in ("h", "t"):
                    parsed_d.append((b_id, side))
            if len(parsed_d) == 2:
                u1 = set(ext_telo.get(parsed_d[0], ())) - desc_leaf_set
                u2 = set(ext_telo.get(parsed_d[1], ())) - desc_leaf_set
                donor_telo_ok = bool(u1 and u2)
        elif len(inner_set) == 1:
            ib = next(iter(inner_set))
            u1 = set(ext_telo.get((ib, "h"), ())) - desc_leaf_set
            u2 = set(ext_telo.get((ib, "t"), ())) - desc_leaf_set
            donor_telo_ok = bool(u1 and u2)

        h2h = any(h.get("head_to_head") for h in its_hits)
        if donor_cen_present and its_hits:
            hint = "ncf_cen_and_its_supported"
        elif its_hits:
            hint = "ncf_its_supported"
        elif donor_cen_present:
            hint = "ncf_donor_centromere_supported"
        elif ce.get("detection_mode") == "physical_flanking":
            hint = "ncf_flanking_supported"
        else:
            hint = "ncf_graph_topology" if desc_compat else "unknown"
        return {
            "its_scar": "present" if its_hits else "unknown",
            "its_head_to_head": h2h,
            "its_de_novo_h2h": any(h.get("de_novo_h2h") for h in its_hits),
            "its_sources": sorted({str(h.get("source") or "fasta_scan") for h in its_hits}),
            "its_hits": len(its_hits),
            "its_max_units": max((h["n_units"] for h in its_hits), default=0),
            "centromere_proximity": "present" if (donor_cen_present or cen_hits) else "unknown",
            "cen_hits": len(cen_hits),
            "donor_centromere": "present" if donor_cen_present else "unknown",
            "donor_centromere_genomes": sorted(donor_cen_genomes),
            "telomere_ends_consumed": "present" if donor_telo_ok else "unknown",
            "telomere_healing": "unknown",
            "mechanism_hint": hint,
            "genomes": sorted(
                {h["genome"] for h in its_hits}
                | {h["genome"] for h in cen_hits}
                | donor_cen_genomes
            ),
        }

    if kind in ("eej", "fusion"):
        its_hits = []
        cen_hits = []
        telo_both = False
        telo_unfused_genomes: set[str] = set()
        telo_ext_detail: dict[str, list[str]] = {}
        if gained_das:
            da = gained_das[0]
            its_hits = [h for h in dir_its.get(da, ()) if h["genome"] in desc_compat]
            cen_hits = [h for h in dir_cen.get(da, ()) if h["genome"] in desc_compat]
            carriers = set(dir_carriers.get(da, ())) | desc_leaf_set
            e1, e2 = da
            u1 = sorted(set(ext_telo.get(e1, ())) - carriers)
            u2 = sorted(set(ext_telo.get(e2, ())) - carriers)
            telo_ext_detail = {f"{e1[0]}:{e1[1]}": u1, f"{e2[0]}:{e2[1]}": u2}
            if u1 and u2:
                telo_both = True
                telo_unfused_genomes.update(u1)
                telo_unfused_genomes.update(u2)
        elif ce.get("gained"):
            p = frozenset(ce["gained"][0])
            its_hits = [h for h in pair_its.get(p, ()) if h["genome"] in desc_compat]
            cen_hits = [h for h in pair_cen.get(p, ()) if h["genome"] in desc_compat]
        h2h = any(h.get("head_to_head") for h in its_hits)
        if its_hits and cen_hits:
            hint = "centromeric_fusion_supported"
        elif h2h:
            hint = "eej_head_to_head_its_supported"
        elif its_hits:
            hint = "eej_supported"
        elif cen_hits:
            hint = "ncf_or_centric_candidate"
        elif telo_both:
            hint = "eej_telomere_ends_candidate"
        else:
            hint = "untyped" if desc_compat else "unknown"
        return {
            "its_scar": "present" if its_hits else "unknown",
            "its_head_to_head": h2h,
            "its_de_novo_h2h": any(h.get("de_novo_h2h") for h in its_hits),
            "its_sources": sorted({str(h.get("source") or "fasta_scan") for h in its_hits}),
            "its_hits": len(its_hits),
            "its_max_units": max((h["n_units"] for h in its_hits), default=0),
            "centromere_proximity": "present" if cen_hits else "unknown",
            "cen_hits": len(cen_hits),
            "telomere_ends_consumed": "present" if telo_both else "unknown",
            "telomere_extremities": telo_ext_detail,
            "telomere_healing": "unknown",
            "mechanism_hint": hint,
            "genomes": sorted(
                {h["genome"] for h in its_hits}
                | {h["genome"] for h in cen_hits}
                | telo_unfused_genomes
            ),
        }

    if kind == "fission":
        cen_hits = []
        healed_genomes: set[str] = set()
        healed_exts: dict[str, list[str]] = {}
        if broken_das:
            da = broken_das[0]
            # Intact relatives show whether the broken ancestral join sat at a centromere
            cen_hits = list(dir_cen.get(da, ()))
            e1, e2 = da
            h1 = sorted(set(ext_telo.get(e1, ())) & desc_compat)
            h2 = sorted(set(ext_telo.get(e2, ())) & desc_compat)
            healed_exts = {f"{e1[0]}:{e1[1]}": h1, f"{e2[0]}:{e2[1]}": h2}
            healed_genomes.update(h1)
            healed_genomes.update(h2)
        elif ce.get("broken"):
            p = frozenset(ce["broken"][0])
            cen_hits = list(pair_cen.get(p, ()))
        has_cen = bool(cen_hits)
        has_heal = bool(healed_genomes)
        if has_cen and has_heal:
            hint = "centric_fission_supported"
        elif has_cen:
            hint = "centric_fission_candidate"
        elif has_heal:
            hint = "fission_telomere_healed"
        else:
            hint = "untyped" if desc_compat else "unknown"
        return {
            "its_scar": "unknown",
            "its_head_to_head": False,
            "its_hits": 0,
            "its_max_units": 0,
            "centromere_proximity": "present" if has_cen else "unknown",
            "cen_hits": len(cen_hits),
            "telomere_ends_consumed": "unknown",
            "telomere_healing": "present" if has_heal else "unknown",
            "healed_extremities": healed_exts,
            "mechanism_hint": hint,
            "genomes": sorted({h["genome"] for h in cen_hits} | healed_genomes),
        }

    if kind in ("rct", "inversion_2break", "inversion_terminal", "translocation", "excision"):
        its_hits = [
            h
            for da in gained_das
            for h in dir_its.get(da, ())
            if h["genome"] in desc_compat
        ]
        cen_hits = [
            h for da in broken_das for h in dir_cen.get(da, ())
        ] + [
            h
            for da in gained_das
            for h in dir_cen.get(da, ())
            if h["genome"] in desc_compat
        ]
        if cen_hits:
            hint = (
                "whole_arm_centric_rct_candidate"
                if kind == "rct"
                else "pericentromeric_inversion_candidate"
            )
        elif its_hits:
            hint = "its_breakpoint_corroborated"
        else:
            hint = "untyped" if desc_compat else "unknown"
        return {
            "its_scar": "present" if its_hits else "unknown",
            "its_head_to_head": any(h.get("head_to_head") for h in its_hits),
            "its_de_novo_h2h": any(h.get("de_novo_h2h") for h in its_hits),
            "its_sources": sorted({str(h.get("source") or "fasta_scan") for h in its_hits}),
            "its_hits": len(its_hits),
            "its_max_units": max((h["n_units"] for h in its_hits), default=0),
            "centromere_proximity": "present" if cen_hits else "unknown",
            "cen_hits": len(cen_hits),
            "telomere_ends_consumed": "unknown",
            "telomere_healing": "unknown",
            "mechanism_hint": hint,
            "genomes": sorted({h["genome"] for h in its_hits} | {h["genome"] for h in cen_hits}),
        }

    return {"mechanism_hint": "unknown"}


def _annotate_intermediate_node_evidence(kn: KaryotypeNode, seq_ev: dict) -> None:
    if not seq_ev.get("loaded"):
        return
    conserved_telo_msus: set[str] = seq_ev.get("conserved_telo_msus", set())
    n_mono = 0
    n_acen = 0
    n_telo = 0
    is_contig = seq_ev.get("mode") == "contiguous"
    for cv in kn.chromosomes:
        if cv.msu_order:
            tl = "present" if cv.msu_order[0] in conserved_telo_msus else "unknown"
            tr = "present" if cv.msu_order[-1] in conserved_telo_msus else "unknown"
        else:
            tl, tr = "unknown", "unknown"
        if is_contig:
            cstat, cmsus, nloci = ancestral_centromere_status(
                cv.msu_order, seq_ev, telomere_left=tl, telomere_right=tr
            )
        else:
            nloci, cmsus = _count_centromere_loci(
                cv.msu_order, seq_ev.get("conserved_cen_msus", set())
            )
            cstat = _centromere_status_from_loci(nloci)
        cv.telomere_left = tl
        cv.telomere_right = tr
        cv.centromere_status = cstat
        cv.centromere_msus = cmsus
        cv.n_centromere_loci = nloci
        if cstat == "monocentric":
            n_mono += 1
        elif cstat == "acentric_fragment":
            n_acen += 1
        n_telo += (1 if tl == "present" else 0) + (1 if tr == "present" else 0)
    kn.n_monocentric = n_mono
    kn.n_acentric_fragments = n_acen
    kn.n_telomere_capped_ends = n_telo


def build_branch_trajectories(
    tree_root: TreeNode,
    nodes_result: NodesResult,
    karyo_nodes: dict[str, KaryotypeNode],
    node_msu_lists: dict[str, list[list[str]]],
    msu_spans: dict[str, int],
    primary_msu_to_color: dict[str, str],
    amb_by_branch: dict[tuple[str, str], list[dict]],
    seq_ev: dict,
    *,
    include_intermediates: bool,
    satellite_micro_inversions: dict[str, list[dict]] | None = None,
    scaffold_genomes: Iterable[str] | None = None,
    intra_clsb_splits: dict[str, list[dict]] | None = None,
) -> list[BranchTrajectory]:
    ev_loaded = bool(seq_ev.get("loaded"))
    is_contig_ev = ev_loaded and seq_ev.get("mode") == "contiguous"
    conserved_telo = seq_ev.get("conserved_telo_msus", set()) if ev_loaded else set()
    scaffold_set = {str(g) for g in (scaffold_genomes or ())}
    sat_by_genome = satellite_micro_inversions or {}
    sat_exclusions: dict[str, set[tuple[str, str]]] = {
        g: {(str(rec["chromosome"]), str(rec["satellite_block_id"])) for rec in recs}
        for g, recs in sat_by_genome.items()
    }
    events_by_edge: dict[tuple[str, str], list[BranchEvent]] = defaultdict(list)
    for ev in nodes_result.events:
        events_by_edge[(ev.parent, ev.child)].append(ev)
    damped_by_edge = _detect_internal_node_oscillations(tree_root, events_by_edge, nodes_result)

    def _event_payload(
        ev: BranchEvent,
        *,
        ncf_flanks: dict[frozenset[str], dict] | None = None,
        damped_pairs: set[frozenset[str]] | None = None,
        coupled_by_dir_edge: dict[tuple[str, DirectedAdjacency], dict] | None = None,
        desc_leaf_set: set[str] | None = None,
    ) -> dict:
        base: dict = {"kind": ev.kind, "families": list(ev.families), "detail": ev.detail}
        pair = frozenset(ev.families) if len(ev.families) == 2 else None
        if pair is not None and damped_pairs and pair in damped_pairs and ev.kind in ("fusion", "fission"):
            base["oscillation_damped"] = True
            base["damping_reason"] = "internal_node_inversion_conflict"
        if ev.kind in ("rct", "inversion") and is_contig_ev and desc_leaf_set is not None:
            before, _, after = ev.detail.partition(" -> ")
            b_dir = [
                _fmt_dir_adj(canonical_directed_adjacency((m[0], m[1]), (m[2], m[3])))
                for m in _RE_DIR_EDGE.findall(before)
            ]
            g_dir = [
                _fmt_dir_adj(canonical_directed_adjacency((m[0], m[1]), (m[2], m[3])))
                for m in _RE_DIR_EDGE.findall(after)
            ]
            base["evidence"] = _cross_validate_contiguous_coupled_event(
                {
                    "kind": "rct" if ev.kind == "rct" else "inversion_2break",
                    "broken_directed": b_dir,
                    "gained_directed": g_dir,
                },
                seq_ev,
                desc_leaf_set,
                karyo_nodes,
            )
            return base
        if ev.kind not in ("fusion", "fission") or len(ev.families) != 2:
            return base
        assert pair is not None
        flank_info = ncf_flanks.get(pair) if (ncf_flanks and ev.kind == "fusion") else None
        da = _parse_dir_adj(ev.detail)
        matched_ce = (
            coupled_by_dir_edge.get((ev.kind, da))
            if (coupled_by_dir_edge and da is not None)
            else None
        )
        if matched_ce is not None:
            base["coupled_kind"] = matched_ce["kind"]
        if not ev_loaded:
            hint = (
                "ncf_flanking_supported"
                if flank_info
                else (
                    "ncf_graph_topology"
                    if matched_ce is not None and matched_ce["kind"] == "ncf"
                    else "unknown"
                )
            )
            base["evidence"] = {
                "its_scar": "unknown",
                "centromere_proximity": "unknown",
                "telomere_ends_consumed": "unknown",
                "mechanism_hint": hint,
            }
            if flank_info:
                base["ncf_flanking"] = dict(flank_info)
            return base
        if is_contig_ev and desc_leaf_set is not None:
            if matched_ce is not None and "evidence" in matched_ce:
                base["evidence"] = dict(matched_ce["evidence"])
            else:
                synth_ce = {
                    "kind": "eej" if ev.kind == "fusion" else "fission",
                    "broken": [sorted(pair)] if ev.kind == "fission" else [],
                    "gained": [sorted(pair)] if ev.kind == "fusion" else [],
                    "broken_directed": [_fmt_dir_adj(da)] if (ev.kind == "fission" and da) else [],
                    "gained_directed": [_fmt_dir_adj(da)] if (ev.kind == "fusion" and da) else [],
                }
                base["evidence"] = _cross_validate_contiguous_coupled_event(
                    synth_ce, seq_ev, desc_leaf_set, karyo_nodes
                )
            if flank_info:
                base["ncf_flanking"] = dict(flank_info)
            return base
        its_hits, cen_hits = seq_ev["pair_its_hits"].get(pair, []), seq_ev["pair_cen_hits"].get(pair, [])
        both_telo = all(f in conserved_telo for f in ev.families)
        if ev.kind == "fusion":
            hint = (
                "ncf_flanking_supported" if flank_info
                else "centromeric_fusion_supported" if its_hits and cen_hits
                else "eej_supported" if its_hits
                else "ncf_or_centric_candidate" if cen_hits
                else "eej_telomere_ends_candidate" if both_telo else "untyped"
            )
        else:
            hint = "centric_fission_candidate" if cen_hits else "untyped"
        base["evidence"] = {
            "its_scar": "present" if its_hits else "unknown", "its_hits": len(its_hits),
            "its_max_units": max((h["n_units"] for h in its_hits), default=0),
            "centromere_proximity": "present" if cen_hits else "unknown", "cen_hits": len(cen_hits),
            "telomere_ends_consumed": "present" if (ev.kind == "fusion" and both_telo) else "unknown",
            "mechanism_hint": hint,
            "genomes": sorted({h["genome"] for h in its_hits} | {h["genome"] for h in cen_hits}),
        }
        if flank_info:
            base["ncf_flanking"] = dict(flank_info)
        return base

    branches: list[BranchTrajectory] = []
    for node in tree_root.traverse("preorder"):
        if node.is_root():
            continue
        pname, cname = node.parent.name, node.name
        edge_evs = events_by_edge.get((pname, cname), [])
        rcts = [ev for ev in edge_evs if ev.kind == "rct"]
        invs = [ev for ev in edge_evs if ev.kind == "inversion"]
        fusions = [tuple(ev.families) for ev in edge_evs if ev.kind == "fusion"]
        fissions = [tuple(ev.families) for ev in edge_evs if ev.kind == "fission"]
        losses = [ev for ev in edge_evs if ev.kind == "family_loss"]
        wgd_evs = [ev for ev in edge_evs if ev.kind == "wgd"]
        amb_chars = amb_by_branch.get((pname, cname), [])
        fusions_ranked = sorted(fusions, key=lambda p: (-(msu_spans.get(p[0], 0) + msu_spans.get(p[1], 0)), p))

        inter_ids: list[str] = []
        if include_intermediates:
            cur_chrs, prev_id = [list(c) for c in node_msu_lists[pname]], pname
            n_parent, n_child = len(cur_chrs), len(node_msu_lists[cname])
            if wgd_evs:
                declared = karyo_nodes[cname].multiplicity
                eff_mult = min(declared, max(2, round(n_child / max(1, n_parent)))) if n_parent > 0 and n_child > n_parent else max(2, min(declared, 2))
                doubled, hi_set = [], set()
                for c in cur_chrs:
                    for ci in range(eff_mult):
                        if ci > 0:
                            hi_set.add(len(doubled))
                        doubled.append(list(c))
                iid = f"{cname}__post_wgd"
                views = _build_chrom_views_from_msu_lists(iid, doubled, msu_spans, primary_msu_to_color, role="intermediate", highlighted_indices=hi_set)
                karyo_nodes[iid] = KaryotypeNode(
                    iid, f"{karyo_nodes[cname].label} [post-WGD {eff_mult}×]", "intermediate", views,
                    eff_mult, prev_id, "post_wgd", f"WGD {eff_mult}×", "parsimonious_trajectory",
                    karyo_nodes[pname].n_msus, karyo_nodes[pname].n_adjacencies, changed_msus=sorted({m for c in cur_chrs for m in c}),
                )
                if ev_loaded:
                    _annotate_intermediate_node_evidence(karyo_nodes[iid], seq_ev)
                inter_ids.append(iid)
                cur_chrs, prev_id = doubled, iid
            if fissions and fusions_ranked:
                cut_chrs, hi_set, chg = _apply_fissions(cur_chrs, fissions)
                if hi_set:
                    iid = f"{cname}__post_fission"
                    views = _build_chrom_views_from_msu_lists(iid, cut_chrs, msu_spans, primary_msu_to_color, role="intermediate", highlighted_indices=hi_set)
                    karyo_nodes[iid] = KaryotypeNode(
                        iid, f"{karyo_nodes[cname].label} [post-fission]", "intermediate", views,
                        karyo_nodes[prev_id].multiplicity, prev_id, "post_fission", f"-{len(fissions)} FIS", "parsimonious_trajectory",
                        len({m for c in cut_chrs for m in c}), max(0, karyo_nodes[prev_id].n_adjacencies - len(fissions)), changed_msus=sorted(chg),
                    )
                    if ev_loaded:
                        _annotate_intermediate_node_evidence(karyo_nodes[iid], seq_ev)
                    inter_ids.append(iid)
                    cur_chrs, prev_id = cut_chrs, iid
            if len(fusions_ranked) >= 4 and not fissions and not wgd_evs:
                mid_chrs, hi_set, chg, applied = _apply_fusions(cur_chrs, fusions_ranked[: max(2, len(fusions_ranked) // 2)])
                if applied > 0 and len(mid_chrs) != len(cur_chrs):
                    iid = f"{cname}__mid_fusion"
                    views = _build_chrom_views_from_msu_lists(iid, mid_chrs, msu_spans, primary_msu_to_color, role="intermediate", highlighted_indices=hi_set)
                    karyo_nodes[iid] = KaryotypeNode(
                        iid, f"{karyo_nodes[cname].label} [mid-fusion]", "intermediate", views,
                        karyo_nodes[prev_id].multiplicity, prev_id, "mid_fusion", f"+{applied} FUS", "parsimonious_trajectory",
                        len({m for c in mid_chrs for m in c}), karyo_nodes[prev_id].n_adjacencies + applied, applied_fusions=applied, changed_msus=sorted(chg),
                    )
                    if ev_loaded:
                        _annotate_intermediate_node_evidence(karyo_nodes[iid], seq_ev)
                    inter_ids.append(iid)

        desc_leaf_names = {
            lf.name for lf in node.traverse("preorder") if lf.is_leaf()
        }
        desc_leaves = [
            karyo_nodes[lf.name]
            for lf in node.traverse("preorder")
            if lf.is_leaf() and lf.name in karyo_nodes and lf.name not in scaffold_set
        ]
        ncf_flanks = _detect_physical_ncf_flanks(
            node_msu_lists.get(pname, []),
            karyo_nodes.get(cname),
            desc_leaves,
            satellite_exclusions=sat_exclusions,
        )
        damped_here = damped_by_edge.get((pname, cname), set())
        intra_leaf_fissions = _audit_intra_clsb_leaf_fissions(
            pname, cname, karyo_nodes, nodes_result,
            scaffold_set=scaffold_set,
            intra_clsb_splits=intra_clsb_splits,
            seq_ev=seq_ev,
        )
        sat_recs = list(sat_by_genome.get(cname, ())) if node.is_leaf() else []
        sat_event_payloads = [
            {
                "kind": "inversion",
                "subtype": "satellite_micro_inversion",
                "families": sorted({str(rec["host_block_id"]), str(rec["satellite_block_id"])}),
                "detail": rec.get("detail")
                or (
                    f"local satellite micro-inversion: {rec['satellite_block_id']} "
                    f"inside {rec['host_block_id']} on {rec['chromosome']}"
                ),
                "satellite": dict(rec),
                "evidence": {"mechanism_hint": "satellite_micro_inversion"},
            }
            for rec in sat_recs
        ]

        n_eff_fusions = sum(
            1 for p in fusions if frozenset(p) not in damped_here
        )
        n_eff_fissions = sum(
            1 for p in fissions if frozenset(p) not in damped_here
        ) + len(intra_leaf_fissions)
        n_eff_invs = len(invs) + len(sat_event_payloads)

        parts = [
            p for cond, p in (
                (wgd_evs, "WGD"),
                (rcts, f"{len(rcts)} RCT"),
                (n_eff_invs, f"{n_eff_invs} INV"),
                (n_eff_fissions, f"-{n_eff_fissions} FIS"),
                (n_eff_fusions, f"+{n_eff_fusions} FUS"),
                (losses, f"-{len(losses)} LOSS"),
                (amb_chars, f"?{len(amb_chars)} ambig"),
            ) if cond
        ]
        p_state = nodes_result.nodes.get(pname)
        if p_state is not None and p_state.oriented_chromosomes:
            coupled_events, _ = _classify_directed_coupled_events(
                p_state.oriented_chromosomes,
                edge_evs,
                physical_ncf_flanks=ncf_flanks,
                damped_pairs=damped_here,
            )
        else:
            undir_fis = [p for p in fissions if frozenset(p) not in damped_here]
            undir_fus = [p for p in fusions if frozenset(p) not in damped_here]
            coupled_events, _ = _classify_coupled_branch_events(
                node_msu_lists[pname], undir_fis, undir_fus
            )
            for ce in coupled_events:
                if ce["kind"] in ("eej", "fusion") and ce.get("gained"):
                    gpair = frozenset(ce["gained"][0])
                    if gpair in ncf_flanks:
                        ce["kind"] = "ncf"
                        ce["detection_mode"] = "physical_flanking"
                        ce["outer_blocks"] = list(ncf_flanks[gpair]["outer_blocks"])
                        ce["inner_blocks"] = list(ncf_flanks[gpair]["inner_blocks"])

        unpolarized_root_joins: set[DirectedAdjacency] = set()
        for item in amb_chars:
            if item.get("reason") != "unpolarized_root_tie":
                continue
            ch_tok = str(item.get("character", ""))
            if ch_tok.startswith("directed:"):
                ch_tok = ch_tok[len("directed:"):]
            if (da_amb := _parse_dir_adj(ch_tok)) is not None:
                unpolarized_root_joins.add(da_amb)

        coupled_by_dir_edge: dict[tuple[str, DirectedAdjacency], dict] = {}
        for ce in coupled_events:
            if (
                unpolarized_root_joins
                and ce.get("kind") in ("eej", "fusion")
                and not ce.get("broken_directed")
                and ce.get("gained_directed")
            ):
                ce_gained = [
                    da
                    for tok in ce.get("gained_directed", ())
                    if (da := _parse_dir_adj(tok)) is not None
                ]
                if ce_gained and all(da in unpolarized_root_joins for da in ce_gained):
                    ce["status"] = "ambiguous"
                    ce["ambiguity_reason"] = "unpolarized_root_tie"
            if is_contig_ev:
                ce["evidence"] = _cross_validate_contiguous_coupled_event(
                    ce, seq_ev, desc_leaf_names, karyo_nodes
                )
            for tok in ce.get("broken_directed", ()):
                if (da := _parse_dir_adj(tok)) is not None:
                    coupled_by_dir_edge[("fission", da)] = ce
            for tok in ce.get("gained_directed", ()):
                if (da := _parse_dir_adj(tok)) is not None:
                    coupled_by_dir_edge[("fusion", da)] = ce

        for ifis in intra_leaf_fissions:
            bid = ifis["families"][0]
            ce_ifis: dict = {
                "kind": "fission_intra_block",
                "broken": [[bid, bid]],
                "gained": [],
                "block": bid,
                "chromosomes": list(ifis["chromosomes"]),
            }
            if is_contig_ev and "evidence" in ifis:
                ce_ifis["evidence"] = dict(ifis["evidence"])
            coupled_events.append(ce_ifis)
        for rec in sat_recs:
            coupled_events.append({
                "kind": "inversion_satellite",
                "broken": [],
                "gained": [],
                "host_block": str(rec["host_block_id"]),
                "satellite_block": str(rec["satellite_block_id"]),
                "chromosome": str(rec["chromosome"]),
            })
        for dpair in sorted(tuple(sorted(p)) for p in damped_here):
            coupled_events.append({
                "kind": "inversion_ambiguous",
                "status": "ambiguous",
                "blocks": list(dpair),
                "broken": [],
                "gained": [],
                "reason": "internal_node_inversion_conflict",
            })

        coupled_core = _format_coupled_summary(coupled_events)
        cparts = [p for cond, p in ((wgd_evs, "WGD"), (coupled_core, coupled_core), (losses, f"-{len(losses)} LOSS"), (amb_chars, f"?{len(amb_chars)} ambig")) if cond]
        event_payloads = [
            _event_payload(
                ev,
                ncf_flanks=ncf_flanks,
                damped_pairs=damped_here,
                coupled_by_dir_edge=coupled_by_dir_edge,
                desc_leaf_set=desc_leaf_names,
            )
            for ev in edge_evs
        ]
        event_payloads.extend(intra_leaf_fissions)
        event_payloads.extend(sat_event_payloads)
        branches.append(
            BranchTrajectory(
                pname, cname, event_payloads, inter_ids, amb_chars,
                n_eff_fusions, n_eff_fissions, len(losses), bool(wgd_evs),
                wgd_evs[0].detail if wgd_evs else "", " · ".join(parts) if parts else "conserved",
                coupled_events, " · ".join(cparts) if cparts else "conserved",
            )
        )
    return branches
