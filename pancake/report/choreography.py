#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Event-level rearrangement choreography compiler for the dynamic filmstrip (§2.6).

Decomposes each species-tree branch (parent -> child) in a ``window.KARYO``
payload into an ordered sequence of atomic, topologically verified chromosomal
rearrangement steps (WGD, 180-degree inversion, reciprocal translocation / RTA,
end-to-end joining / fusion, fission, segment loss, and honest residual
reconcile when unresolved complexity remains).

Works on both directed payloads (carrying explicit ``+/-`` block orientations
and signed-extremity 2-break details) and legacy unsigned payloads.
"""

from __future__ import annotations

import re
from collections import Counter
from dataclasses import dataclass, field
from typing import Any

Extremity = tuple[str, str]  # (msu_id, "h" | "t")
DirJoin = tuple[Extremity, Extremity]

_RE_2BREAK = re.compile(
    r"2-break\s+(rct|inversion):\s*"
    r"([A-Za-z0-9_.-]+):([ht])~([A-Za-z0-9_.-]+):([ht])\s*\+\s*"
    r"([A-Za-z0-9_.-]+):([ht])~([A-Za-z0-9_.-]+):([ht])\s*->\s*"
    r"([A-Za-z0-9_.-]+):([ht])~([A-Za-z0-9_.-]+):([ht])\s*\+\s*"
    r"([A-Za-z0-9_.-]+):([ht])~([A-Za-z0-9_.-]+):([ht])"
)
_RE_DIR_JOIN = re.compile(
    r"(?:new|broken)\s+directed\s+join\s+"
    r"([A-Za-z0-9_.-]+):([ht])~([A-Za-z0-9_.-]+):([ht])"
)
_RE_BARE_DIR_JOIN = re.compile(
    r"([A-Za-z0-9_.-]+):([ht])~([A-Za-z0-9_.-]+):([ht])"
)


def _canon_join(e1: Extremity, e2: Extremity) -> DirJoin:
    return (e1, e2) if e1 <= e2 else (e2, e1)


def _flip_ori(ori: str) -> str:
    return "-" if ori == "+" else "+"


@dataclass
class SimBlock:
    """One oriented block instance tracked across rearrangement steps."""

    uid: str
    msu_id: str
    color_key: str
    span: int
    ori: str = "+"  # "+" (h top, t bottom) or "-" (t top, h bottom)
    ori_known: bool = False
    status: str = "present"
    start: int = 1
    end: int = 1
    parent_uid: str | None = None
    origin: str = "present"  # "present" | "split_segment" | "clade_gain" | "unknown"

    def top_ext(self) -> Extremity:
        return (self.msu_id, "h" if self.ori == "+" else "t")

    def bot_ext(self) -> Extremity:
        return (self.msu_id, "t" if self.ori == "+" else "h")

    def flipped(self) -> SimBlock:
        return SimBlock(
            uid=self.uid,
            msu_id=self.msu_id,
            color_key=self.color_key,
            span=self.span,
            ori=_flip_ori(self.ori),
            ori_known=self.ori_known,
            status=self.status,
            start=self.start,
            end=self.end,
            parent_uid=self.parent_uid,
            origin=self.origin,
        )

    def clone(self, uid: str | None = None) -> SimBlock:
        return SimBlock(
            uid=self.uid if uid is None else uid,
            msu_id=self.msu_id,
            color_key=self.color_key,
            span=self.span,
            ori=self.ori,
            ori_known=self.ori_known,
            status=self.status,
            start=self.start,
            end=self.end,
            parent_uid=self.parent_uid,
            origin=self.origin,
        )


@dataclass
class SimChrom:
    """One linear chromosome in a choreography state."""

    slot_id: str
    chr_id: str
    blocks: list[SimBlock]
    total_span: int = 1
    telomere_left: str = "unknown"
    telomere_right: str = "unknown"
    centromere_msus: list[str] = field(default_factory=list)
    display_reversed: bool = False
    use_explicit_coords: bool = False

    def recompute_coords(self) -> None:
        if self.use_explicit_coords and self.blocks:
            self.total_span = max(
                self.total_span,
                max((b.end for b in self.blocks), default=1),
                1,
            )
            return
        cursor = 1
        for b in self.blocks:
            sp = max(1, int(b.span))
            b.start = cursor
            b.end = cursor + sp - 1
            cursor += sp
        self.total_span = max(1, cursor - 1)

    def reverse_in_place(self) -> None:
        self.blocks = [b.flipped() for b in reversed(self.blocks)]
        self.telomere_left, self.telomere_right = (
            self.telomere_right,
            self.telomere_left,
        )
        if self.use_explicit_coords:
            tot = max(1, self.total_span)
            for b in self.blocks:
                ns = max(1, tot - b.end + 1)
                ne = max(ns, tot - b.start + 1)
                b.start, b.end = ns, ne
        else:
            self.recompute_coords()

    def clone(self) -> SimChrom:
        return SimChrom(
            slot_id=self.slot_id,
            chr_id=self.chr_id,
            blocks=[b.clone() for b in self.blocks],
            total_span=self.total_span,
            telomere_left=self.telomere_left,
            telomere_right=self.telomere_right,
            centromere_msus=list(self.centromere_msus),
            display_reversed=self.display_reversed,
            use_explicit_coords=self.use_explicit_coords,
        )


def _serialize_state(
    state_idx: int,
    label: str,
    role: str,
    chroms: list[SimChrom],
) -> dict[str, Any]:
    out_chroms = []
    for ch in chroms:
        ch_copy = ch.clone()
        ch_copy.recompute_coords()
        out_chroms.append({
            "slot_id": ch_copy.slot_id,
            "chr_id": ch_copy.chr_id,
            "total_span": ch_copy.total_span,
            "telomere_left": ch_copy.telomere_left,
            "telomere_right": ch_copy.telomere_right,
            "centromere_msus": list(ch_copy.centromere_msus),
            "display_reversed": ch_copy.display_reversed,
            "blocks": [
                {
                    "uid": b.uid,
                    "msu_id": b.msu_id,
                    "color_key": b.color_key,
                    "start": b.start,
                    "end": b.end,
                    "span": b.span,
                    "ori": b.ori,
                    "ori_known": b.ori_known,
                    "status": b.status,
                    "parent_uid": b.parent_uid,
                    "origin": b.origin,
                }
                for b in ch_copy.blocks
            ],
        })
    return {
        "state_idx": state_idx,
        "label": label,
        "role": role,
        "n_chromosomes": len(out_chroms),
        "chromosomes": out_chroms,
    }


def _parse_branch_directed_joins(
    events: list[dict],
) -> tuple[list[dict], list[dict], list[dict], list[dict], list[dict]]:
    """Extract directed 2-breaks, fissions, fusions, wgd, and losses."""
    two_breaks: list[dict] = []
    fissions: list[dict] = []
    fusions: list[dict] = []
    wgds: list[dict] = []
    losses: list[dict] = []

    for ev in events:
        kind = ev.get("kind", "")
        detail = str(ev.get("detail") or "")
        fams = list(ev.get("families") or [])
        evidence = ev.get("evidence") or {}

        if kind in ("rct", "inversion"):
            m = _RE_2BREAK.search(detail)
            if m:
                l1 = _canon_join((m.group(2), m.group(3)), (m.group(4), m.group(5)))
                l2 = _canon_join((m.group(6), m.group(7)), (m.group(8), m.group(9)))
                g1 = _canon_join((m.group(10), m.group(11)), (m.group(12), m.group(13)))
                g2 = _canon_join((m.group(14), m.group(15)), (m.group(16), m.group(17)))
                two_breaks.append({
                    "kind": kind,
                    "directed": True,
                    "broken": [l1, l2],
                    "gained": [g1, g2],
                    "families": fams,
                    "detail": detail,
                    "evidence": evidence,
                })
            elif kind == "inversion" and " -> " in detail:
                before, _, after = detail.partition(" -> ")
                m_l = _RE_BARE_DIR_JOIN.search(before)
                m_g = _RE_BARE_DIR_JOIN.search(after)
                if m_l and m_g:
                    l_dj = _canon_join((m_l.group(1), m_l.group(2)), (m_l.group(3), m_l.group(4)))
                    g_dj = _canon_join((m_g.group(1), m_g.group(2)), (m_g.group(3), m_g.group(4)))
                    fissions.append({
                        "dir_join": l_dj,
                        "pair": tuple(sorted((l_dj[0][0], l_dj[1][0]))),
                        "detail": detail,
                        "evidence": evidence,
                    })
                    fusions.append({
                        "dir_join": g_dj,
                        "pair": tuple(sorted((g_dj[0][0], g_dj[1][0]))),
                        "detail": detail,
                        "evidence": evidence,
                    })
        elif kind == "fission":
            m = _RE_DIR_JOIN.search(detail)
            dj = _canon_join((m.group(1), m.group(2)), (m.group(3), m.group(4))) if m else None
            pair = tuple(sorted(fams[:2])) if len(fams) >= 2 else None
            if dj is not None or pair is not None:
                fissions.append({
                    "dir_join": dj,
                    "pair": pair or tuple(sorted((dj[0][0], dj[1][0]))),
                    "detail": detail,
                    "evidence": evidence,
                })
        elif kind == "fusion":
            m = _RE_DIR_JOIN.search(detail)
            dj = _canon_join((m.group(1), m.group(2)), (m.group(3), m.group(4))) if m else None
            pair = tuple(sorted(fams[:2])) if len(fams) >= 2 else None
            if dj is not None or pair is not None:
                fusions.append({
                    "dir_join": dj,
                    "pair": pair or tuple(sorted((dj[0][0], dj[1][0]))),
                    "detail": detail,
                    "evidence": evidence,
                })
        elif kind == "wgd":
            wgds.append({"families": fams, "detail": detail})
        elif kind == "family_loss":
            losses.append({"families": fams, "detail": detail})

    return two_breaks, fissions, fusions, wgds, losses


def _infer_node_chroms(
    node: dict,
    *,
    uid_prefix: str,
    known_dir_joins: list[DirJoin] | None = None,
    preserve_explicit_coords: bool = False,
) -> list[SimChrom]:
    """Build SimChrom list from a payload node, inferring orientations if needed."""
    # Map unordered block pairs to directed joins observed at this node
    pair_to_joins: dict[frozenset[str], list[DirJoin]] = {}
    for dj in known_dir_joins or ():
        key = frozenset((dj[0][0], dj[1][0]))
        pair_to_joins.setdefault(key, []).append(dj)

    chroms: list[SimChrom] = []
    uid_counter = 0
    for ci, ch in enumerate(node.get("chromosomes") or []):
        blocks: list[SimBlock] = []
        raw_blocks = ch.get("blocks") or []
        for b in raw_blocks:
            msu = str(b.get("msu_id") or "unknown")
            ck = str(b.get("color_key") or "unknown")
            st = int(b.get("start") or 1)
            en = int(b.get("end") or st)
            span = max(1, en - st + 1)
            raw_ori = b.get("orientation")
            if raw_ori in ("+", "-"):
                ori, known = raw_ori, True
            else:
                ori, known = "+", False
            status = str(b.get("status") or ("unknown" if msu == "unknown" else "present"))
            blocks.append(
                SimBlock(
                    uid=f"{uid_prefix}{uid_counter}",
                    msu_id=msu,
                    color_key=ck,
                    span=span,
                    ori=ori,
                    ori_known=known,
                    status=status,
                    start=st,
                    end=en,
                )
            )
            uid_counter += 1

        # Infer missing block orientations from known directed joins along the chromosome
        present_indices = [idx for idx, blk in enumerate(blocks) if blk.status == "present" and blk.msu_id != "unknown"]
        for p1, p2 in zip(present_indices, present_indices[1:]):
            b1, b2 = blocks[p1], blocks[p2]
            if b1.msu_id == b2.msu_id:
                continue
            cands = pair_to_joins.get(frozenset((b1.msu_id, b2.msu_id)))
            if not cands:
                continue
            # Prefer a join consistent with already-known orientations
            chosen = None
            for e_a, e_b in cands:
                e1, e2 = (e_a, e_b) if e_a[0] == b1.msu_id else (e_b, e_a)
                o1 = "+" if e1[1] == "t" else "-"
                o2 = "+" if e2[1] == "h" else "-"
                if (not b1.ori_known or b1.ori == o1) and (not b2.ori_known or b2.ori == o2):
                    chosen = (o1, o2)
                    break
            if chosen is None:
                e_a, e_b = cands[0]
                e1, e2 = (e_a, e_b) if e_a[0] == b1.msu_id else (e_b, e_a)
                chosen = ("+" if e1[1] == "t" else "-", "+" if e2[1] == "h" else "-")
            if not b1.ori_known:
                b1.ori, b1.ori_known = chosen[0], True
            if not b2.ori_known:
                b2.ori, b2.ori_known = chosen[1], True

        sc = SimChrom(
            slot_id=f"s{ci}",
            chr_id=str(ch.get("chr_id") or f"C{ci + 1:02d}"),
            blocks=blocks,
            total_span=max(1, int(ch.get("total_span") or 1)),
            telomere_left=str(ch.get("telomere_left") or "unknown"),
            telomere_right=str(ch.get("telomere_right") or "unknown"),
            centromere_msus=list(ch.get("centromere_msus") or []),
            use_explicit_coords=preserve_explicit_coords,
        )
        sc.recompute_coords()
        chroms.append(sc)
    return chroms


def _find_edge_cut(
    chroms: list[SimChrom],
    *,
    dir_join: DirJoin | None = None,
    pair: tuple[str, str] | None = None,
    exclude_chrom: int | None = None,
) -> tuple[int, int] | None:
    """Locate an internal cut index (between block i and i+1) matching a join."""
    # Exact directed extremity match first
    if dir_join is not None:
        target = _canon_join(dir_join[0], dir_join[1])
        for ci, ch in enumerate(chroms):
            if exclude_chrom is not None and ci == exclude_chrom:
                continue
            for bi in range(len(ch.blocks) - 1):
                b1, b2 = ch.blocks[bi], ch.blocks[bi + 1]
                if _canon_join(b1.bot_ext(), b2.top_ext()) == target:
                    return (ci, bi)
    # Fallback to unordered block pair match
    target_pair = frozenset(pair) if pair is not None else (
        frozenset((dir_join[0][0], dir_join[1][0])) if dir_join is not None else None
    )
    if target_pair is not None:
        for ci, ch in enumerate(chroms):
            if exclude_chrom is not None and ci == exclude_chrom:
                continue
            for bi in range(len(ch.blocks) - 1):
                b1, b2 = ch.blocks[bi], ch.blocks[bi + 1]
                if frozenset((b1.msu_id, b2.msu_id)) == target_pair:
                    return (ci, bi)
    return None


def _find_free_end(
    chroms: list[SimChrom],
    msu: str,
    *,
    ext: str | None = None,
    exclude_chrom: int | None = None,
) -> tuple[int, str] | None:
    """Find a chromosome where ``msu`` sits at 'top' or 'bot' end."""
    # Exact extremity match first (if ext given and orientation known)
    if ext is not None:
        for ci, ch in enumerate(chroms):
            if exclude_chrom is not None and ci == exclude_chrom or not ch.blocks:
                continue
            if ch.blocks[-1].msu_id == msu and (not ch.blocks[-1].ori_known or ch.blocks[-1].bot_ext() == (msu, ext)):
                return (ci, "bot")
            if ch.blocks[0].msu_id == msu and (not ch.blocks[0].ori_known or ch.blocks[0].top_ext() == (msu, ext)):
                return (ci, "top")
    for ci, ch in enumerate(chroms):
        if exclude_chrom is not None and ci == exclude_chrom or not ch.blocks:
            continue
        if ch.blocks[-1].msu_id == msu:
            return (ci, "bot")
        if ch.blocks[0].msu_id == msu:
            return (ci, "top")
    return None


def _orientation_cost(
    blocks: list[SimBlock],
    n_flipped_blocks: int,
    target_ori: dict[str, str],
) -> tuple[int, int]:
    """Score a gauge-equivalent chromosome orientation (lower is better)."""
    mismatch = sum(
        1
        for b in blocks
        if b.ori_known and b.msu_id in target_ori and b.ori != target_ori[b.msu_id]
    )
    return (mismatch, n_flipped_blocks)


def _precompute_target_orientations(
    parent_chroms: list[SimChrom],
    child_chroms: list[SimChrom],
) -> dict[str, str]:
    """Align each child chromosome's global display strand to parent and collect unique target orientations."""
    p_by_msu: dict[str, list[tuple[int, int, SimBlock]]] = {}
    for pi, ch in enumerate(parent_chroms):
        for bi, b in enumerate(ch.blocks):
            if b.status == "present" and b.msu_id != "unknown":
                p_by_msu.setdefault(b.msu_id, []).append((pi, bi, b))

    ori_votes: dict[str, set[str]] = {}
    for ch in child_chroms:
        c_blocks = [b for b in ch.blocks if b.status == "present" and b.msu_id != "unknown"]
        if not c_blocks or not any(b.ori_known for b in c_blocks):
            continue
        # Score child strand against all parent chromosomes it overlaps
        overlap_p: Counter[int] = Counter()
        for b in c_blocks:
            for pi, _, _ in p_by_msu.get(b.msu_id, ()):
                overlap_p[pi] += 1
        if not overlap_p:
            continue
        fwd_total = 0.0
        rev_total = 0.0
        rev_blocks = [b.flipped() for b in reversed(c_blocks)]
        for pi in overlap_p:
            s_blocks = [b for b in parent_chroms[pi].blocks if b.status == "present" and b.msu_id != "unknown"]
            fwd_total += _strand_alignment_score(s_blocks, c_blocks)
            rev_total += _strand_alignment_score(s_blocks, rev_blocks)
        chosen_blocks = rev_blocks if rev_total > fwd_total else c_blocks
        for b in chosen_blocks:
            if b.ori_known:
                ori_votes.setdefault(b.msu_id, set()).add(b.ori)

    return {m: next(iter(oset)) for m, oset in ori_votes.items() if len(oset) == 1}


def _try_apply_two_break(
    chroms: list[SimChrom],
    ev: dict,
    *,
    target_ori: dict[str, str] | None = None,
) -> tuple[list[SimChrom], dict] | None:
    """Apply a 2-break (inversion or RCT) to ``chroms``, returning new state & step metadata."""
    directed = bool(ev.get("directed"))
    if directed:
        l1, l2 = ev["broken"]
        g1, g2 = ev["gained"]
        cut1 = _find_edge_cut(chroms, dir_join=l1)
        cut2 = _find_edge_cut(chroms, dir_join=l2)
    else:
        p1, p2 = ev["broken"]
        q1, q2 = ev["gained"]
        l1 = l2 = g1 = g2 = None
        cut1 = _find_edge_cut(chroms, pair=tuple(p1))
        cut2 = _find_edge_cut(chroms, pair=tuple(p2))

    if cut1 is None or cut2 is None or cut1 == cut2:
        return None

    c1, i1 = cut1
    c2, i2 = cut2
    gained_dir = {_canon_join(g1[0], g1[1]), _canon_join(g2[0], g2[1])} if directed else None
    gained_undir = (
        {frozenset((g1[0][0], g1[1][0])), frozenset((g2[0][0], g2[1][0]))}
        if directed
        else {frozenset(ev["gained"][0]), frozenset(ev["gained"][1])}
    )

    if c1 == c2:
        # Intra-chromosomal 2-break -> Inversion!
        lo, hi = (i1, i2) if i1 < i2 else (i2, i1)
        ch = chroms[c1]
        left = [b.clone() for b in ch.blocks[: lo + 1]]
        mid = [b.clone() for b in ch.blocks[lo + 1 : hi + 1]]
        right = [b.clone() for b in ch.blocks[hi + 1 :]]
        if not mid:
            return None
        inv_mid = [b.flipped() for b in reversed(mid)]

        # Verify topological match of the two new joins
        j_top = _canon_join(left[-1].bot_ext(), inv_mid[0].top_ext())
        j_bot = _canon_join(inv_mid[-1].bot_ext(), right[0].top_ext())
        u_top = frozenset((left[-1].msu_id, inv_mid[0].msu_id))
        u_bot = frozenset((inv_mid[-1].msu_id, right[0].msu_id))

        if directed:
            if {j_top, j_bot} != gained_dir and {u_top, u_bot} != gained_undir:
                return None
        else:
            if {u_top, u_bot} != gained_undir:
                return None

        new_chroms = [c.clone() for c in chroms]
        new_chroms[c1].blocks = left + inv_mid + right
        new_chroms[c1].use_explicit_coords = False
        new_chroms[c1].recompute_coords()

        mid_msus = [b.msu_id for b in mid]
        seg_txt = mid_msus[0] if len(mid_msus) == 1 else f"{mid_msus[0]}..{mid_msus[-1]} ({len(mid_msus)} blocks)"
        step_info = {
            "kind": "inversion",
            "title": "180° Chromosomal Inversion",
            "short_label": "INV",
            "subtitle": f"{ch.chr_id}: rotating [{seg_txt}] 180° between {left[-1].msu_id} and {right[0].msu_id}",
            "detail": ev.get("detail") or f"2-break inversion of [{', '.join(mid_msus)}] on {ch.chr_id}",
            "active_msus": sorted({left[-1].msu_id, right[0].msu_id, *mid_msus}),
            "evidence": ev.get("evidence") or {},
            "choreo": {
                "chrom_from_idx": c1,
                "chrom_to_idx": c1,
                "left_uids": [b.uid for b in left],
                "mid_uids": [b.uid for b in mid],
                "right_uids": [b.uid for b in right],
                "break_top": [left[-1].msu_id, mid[0].msu_id],
                "break_bot": [mid[-1].msu_id, right[0].msu_id],
                "is_single_block": len(mid) == 1,
                "is_terminal": False,
            },
        }
        return new_chroms, step_info

    # Inter-chromosomal 2-break -> Reciprocal Translocation (RCT / RTA)!
    if c1 > c2:
        c1, i1, c2, i2 = c2, i2, c1, i1

    ch_a = chroms[c1]
    ch_b = chroms[c2]
    a_top = [b.clone() for b in ch_a.blocks[: i1 + 1]]
    a_bot = [b.clone() for b in ch_a.blocks[i1 + 1 :]]
    b_top_raw = [b.clone() for b in ch_b.blocks[: i2 + 1]]
    b_bot_raw = [b.clone() for b in ch_b.blocks[i2 + 1 :]]

    # Option 1: standard arm swap (no flip of Chr B)
    j1_std = _canon_join(a_top[-1].bot_ext(), b_bot_raw[0].top_ext())
    j2_std = _canon_join(b_top_raw[-1].bot_ext(), a_bot[0].top_ext())
    u1_std = frozenset((a_top[-1].msu_id, b_bot_raw[0].msu_id))
    u2_std = frozenset((b_top_raw[-1].msu_id, a_bot[0].msu_id))

    # Option 2: Chr B flips 180° in synapsis -> b_top = rev(b_bot_raw), b_bot = rev(b_top_raw)
    b_top_flip = [b.flipped() for b in reversed(b_bot_raw)]
    b_bot_flip = [b.flipped() for b in reversed(b_top_raw)]
    j1_flp = _canon_join(a_top[-1].bot_ext(), b_bot_flip[0].top_ext())
    j2_flp = _canon_join(b_top_flip[-1].bot_ext(), a_bot[0].top_ext())
    u1_flp = frozenset((a_top[-1].msu_id, b_bot_flip[0].msu_id))
    u2_flp = frozenset((b_top_flip[-1].msu_id, a_bot[0].msu_id))

    flip_b = None
    if directed:
        if {j1_std, j2_std} == gained_dir:
            flip_b = False
        elif {j1_flp, j2_flp} == gained_dir:
            flip_b = True
        elif {u1_std, u2_std} == gained_undir:
            flip_b = False
        elif {u1_flp, u2_flp} == gained_undir:
            flip_b = True
    else:
        if {u1_std, u2_std} == gained_undir:
            flip_b = False
        elif {u1_flp, u2_flp} == gained_undir:
            flip_b = True

    if flip_b is None:
        return None

    t_ori = target_ori or {}
    if flip_b:
        # Antiparallel synapsis: flipping ch_a instead of ch_b gives the exact reverse-complement
        # of both recombinant chromosomes. Choose the gauge that minimizes target strand mismatch
        # and number of rotated blocks.
        a_top_flip = [b.flipped() for b in reversed(a_bot)]
        a_bot_flip = [b.flipped() for b in reversed(a_top)]
        opt_b = _orientation_cost(a_top + b_bot_flip + b_top_flip + a_bot, len(ch_b.blocks), t_ori)
        opt_a = _orientation_cost(b_top_raw + a_bot_flip + a_top_flip + b_bot_raw, len(ch_a.blocks), t_ori)
        if opt_a < opt_b:
            c1, c2 = c2, c1
            ch_a, ch_b = ch_b, ch_a
            a_top, a_bot = b_top_raw, b_bot_raw
            b_top_raw, b_bot_raw = [b.clone() for b in ch_b.blocks[: i1 + 1]], [b.clone() for b in ch_b.blocks[i1 + 1 :]]
            b_top_flip, b_bot_flip = a_top_flip, a_bot_flip

    b_top = b_top_flip if flip_b else b_top_raw
    b_bot = b_bot_flip if flip_b else b_bot_raw

    new_chroms = [c.clone() for c in chroms]
    new_chroms[c1].blocks = a_top + b_bot
    new_chroms[c1].use_explicit_coords = False
    new_chroms[c1].recompute_coords()
    new_chroms[c2].blocks = b_top + a_bot
    new_chroms[c2].use_explicit_coords = False
    new_chroms[c2].recompute_coords()

    step_info = {
        "kind": "rct",
        "title": "Reciprocal Translocation (RTA)",
        "short_label": "RCT",
        "subtitle": (
            f"{ch_a.chr_id} ({a_top[-1].msu_id}|{a_bot[0].msu_id}) × "
            f"{ch_b.chr_id} ({b_top_raw[-1].msu_id}|{b_bot_raw[0].msu_id}) → arm exchange"
        ),
        "detail": ev.get("detail") or (
            f"Reciprocal arm exchange between {ch_a.chr_id} and {ch_b.chr_id}"
        ),
        "active_msus": sorted({
            a_top[-1].msu_id, a_bot[0].msu_id,
            b_top_raw[-1].msu_id, b_bot_raw[0].msu_id,
            *(b.msu_id for b in a_bot), *(b.msu_id for b in b_bot),
        }),
        "evidence": ev.get("evidence") or {},
        "choreo": {
            "chr_a_from": c1,
            "chr_b_from": c2,
            "chr_a_to": c1,
            "chr_b_to": c2,
            "a_top_uids": [b.uid for b in a_top],
            "a_bot_uids": [b.uid for b in a_bot],
            "b_top_uids": [b.uid for b in b_top],
            "b_bot_uids": [b.uid for b in b_bot],
            "flip_b_synapsis": flip_b,
            "break_a": [a_top[-1].msu_id, a_bot[0].msu_id],
            "break_b": [b_top_raw[-1].msu_id, b_bot_raw[0].msu_id],
            "new_join_1": [a_top[-1].msu_id, b_bot[0].msu_id],
            "new_join_2": [b_top[-1].msu_id, a_bot[0].msu_id],
        },
    }
    return new_chroms, step_info


def _try_apply_terminal_inversion(
    chroms: list[SimChrom],
    fis: dict,
    fus: dict,
) -> tuple[list[SimChrom], dict] | None:
    """Detect & apply a 1-break terminal inversion (broken & gained join on same 2 blocks)."""
    if fis["pair"] != fus["pair"]:
        return None
    if not fis.get("dir_join") or not fus.get("dir_join"):
        return None
    if fis["dir_join"] == fus["dir_join"]:
        return None

    cut = _find_edge_cut(chroms, dir_join=fis["dir_join"])
    if cut is None:
        return None
    ci, bi = cut
    ch = chroms[ci]
    top_seg = [b.clone() for b in ch.blocks[: bi + 1]]
    bot_seg = [b.clone() for b in ch.blocks[bi + 1 :]]
    target_g = _canon_join(fus["dir_join"][0], fus["dir_join"][1])

    # Try flipping top_seg (terminal top inversion)
    inv_top = [b.flipped() for b in reversed(top_seg)]
    if _canon_join(inv_top[-1].bot_ext(), bot_seg[0].top_ext()) == target_g:
        new_chroms = [c.clone() for c in chroms]
        new_chroms[ci].blocks = inv_top + bot_seg
        new_chroms[ci].use_explicit_coords = False
        new_chroms[ci].recompute_coords()
        seg_msus = [b.msu_id for b in top_seg]
        seg_txt = seg_msus[0] if len(seg_msus) == 1 else f"{seg_msus[0]}..{seg_msus[-1]}"
        return new_chroms, {
            "kind": "inversion",
            "title": "180° Terminal Inversion",
            "short_label": "INV",
            "subtitle": f"{ch.chr_id}: rotating terminal [{seg_txt}] 180° above {bot_seg[0].msu_id}",
            "detail": f"{fis['detail']} -> {fus['detail']}",
            "active_msus": sorted({*seg_msus, bot_seg[0].msu_id}),
            "evidence": fus.get("evidence") or {},
            "choreo": {
                "chrom_from_idx": ci,
                "chrom_to_idx": ci,
                "left_uids": [],
                "mid_uids": [b.uid for b in top_seg],
                "right_uids": [b.uid for b in bot_seg],
                "break_top": None,
                "break_bot": [top_seg[-1].msu_id, bot_seg[0].msu_id],
                "is_single_block": len(top_seg) == 1,
                "is_terminal": True,
            },
        }

    # Try flipping bot_seg (terminal bottom inversion)
    inv_bot = [b.flipped() for b in reversed(bot_seg)]
    if _canon_join(top_seg[-1].bot_ext(), inv_bot[0].top_ext()) == target_g:
        new_chroms = [c.clone() for c in chroms]
        new_chroms[ci].blocks = top_seg + inv_bot
        new_chroms[ci].use_explicit_coords = False
        new_chroms[ci].recompute_coords()
        seg_msus = [b.msu_id for b in bot_seg]
        seg_txt = seg_msus[0] if len(seg_msus) == 1 else f"{seg_msus[0]}..{seg_msus[-1]}"
        return new_chroms, {
            "kind": "inversion",
            "title": "180° Terminal Inversion",
            "short_label": "INV",
            "subtitle": f"{ch.chr_id}: rotating terminal [{seg_txt}] 180° below {top_seg[-1].msu_id}",
            "detail": f"{fis['detail']} -> {fus['detail']}",
            "active_msus": sorted({top_seg[-1].msu_id, *seg_msus}),
            "evidence": fus.get("evidence") or {},
            "choreo": {
                "chrom_from_idx": ci,
                "chrom_to_idx": ci,
                "left_uids": [b.uid for b in top_seg],
                "mid_uids": [b.uid for b in bot_seg],
                "right_uids": [],
                "break_top": [top_seg[-1].msu_id, bot_seg[0].msu_id],
                "break_bot": None,
                "is_single_block": len(bot_seg) == 1,
                "is_terminal": True,
            },
        }
    return None


def _try_apply_eej_or_fusion(
    chroms: list[SimChrom],
    fus: dict,
    *,
    is_eej: bool,
    target_ori: dict[str, str] | None = None,
) -> tuple[list[SimChrom], dict] | None:
    """Join two chromosomes end-to-end using the gauge orientation minimizing flips."""
    dj = fus.get("dir_join")
    a, b = (dj[0][0], dj[1][0]) if dj is not None else fus["pair"]
    ext_a = dj[0][1] if dj is not None else None
    ext_b = dj[1][1] if dj is not None else None

    fa = _find_free_end(chroms, a, ext=ext_a)
    if fa is None:
        return None
    ca, end_a = fa
    fb = _find_free_end(chroms, b, ext=ext_b, exclude_chrom=ca)
    if fb is None:
        return None
    cb, end_b = fb

    t_ori = target_ori or {}

    def _build_layout(
        top_idx: int,
        top_end: str,
        top_ext: str | None,
        bot_idx: int,
        bot_end: str,
        bot_ext: str | None,
    ) -> tuple[tuple[int, int, int], SimChrom, SimChrom, bool, bool]:
        ch_t = chroms[top_idx].clone()
        ch_b = chroms[bot_idx].clone()
        flip_t = top_end == "top"
        if len(ch_t.blocks) == 1 and top_ext is not None:
            want_ori = "+" if top_ext == "t" else "-"
            flip_t = ch_t.blocks[0].ori != want_ori
        flip_b = bot_end == "bot"
        if len(ch_b.blocks) == 1 and bot_ext is not None:
            want_ori = "+" if bot_ext == "h" else "-"
            flip_b = ch_b.blocks[0].ori != want_ori
        if flip_t:
            ch_t.reverse_in_place()
        if flip_b:
            ch_b.reverse_in_place()
        n_flp = (len(ch_t.blocks) if flip_t else 0) + (len(ch_b.blocks) if flip_b else 0)
        mis, flp = _orientation_cost(ch_t.blocks + ch_b.blocks, n_flp, t_ori)
        tie = 0 if top_idx < bot_idx else 1
        return (mis, flp, tie), ch_t, ch_b, flip_t, flip_b

    cand1 = _build_layout(ca, end_a, ext_a, cb, end_b, ext_b)
    cand2 = _build_layout(cb, end_b, ext_b, ca, end_a, ext_a)
    if cand1[0] <= cand2[0]:
        _, ch_top, ch_bot, flip_a, flip_b = cand1
        top_idx, bot_idx, top_msu, bot_msu = ca, cb, a, b
    else:
        _, ch_top, ch_bot, flip_a, flip_b = cand2
        top_idx, bot_idx, top_msu, bot_msu = cb, ca, b, a

    dst_idx = min(top_idx, bot_idx)
    rm_idx = max(top_idx, bot_idx)
    new_chroms: list[SimChrom] = []
    for idx, ch in enumerate(chroms):
        if idx == dst_idx:
            merged = SimChrom(
                slot_id=ch.slot_id,
                chr_id=ch.chr_id,
                blocks=ch_top.blocks + ch_bot.blocks,
                telomere_left=ch_top.telomere_left,
                telomere_right=ch_bot.telomere_right,
                centromere_msus=list(dict.fromkeys(ch_top.centromere_msus + ch_bot.centromere_msus)),
            )
            merged.recompute_coords()
            new_chroms.append(merged)
        elif idx == rm_idx:
            continue
        else:
            new_chroms.append(ch.clone())

    chr_to = dst_idx
    kind = "eej" if is_eej else "fusion"
    title = "End-to-End Joining (EEJ)" if is_eej else "Chromosome Fusion"
    short = "EEJ" if is_eej else "FUS"
    step_info = {
        "kind": kind,
        "title": title,
        "short_label": short,
        "subtitle": f"{chroms[top_idx].chr_id} ({top_msu}) + {chroms[bot_idx].chr_id} ({bot_msu}) → fused chromosome",
        "detail": fus.get("detail") or f"End-to-end fusion {top_msu}–{bot_msu}",
        "active_msus": sorted({top_msu, bot_msu}),
        "evidence": fus.get("evidence") or {},
        "choreo": {
            "chr_a_from": top_idx,
            "chr_b_from": bot_idx,
            "chr_to": chr_to,
            "a_uids": [blk.uid for blk in chroms[top_idx].blocks],
            "b_uids": [blk.uid for blk in chroms[bot_idx].blocks],
            "flip_a": flip_a,
            "flip_b": flip_b,
            "join_pair": [top_msu, bot_msu],
            "is_eej": is_eej,
        },
    }
    return new_chroms, step_info


def _try_apply_directed_two_break(
    chroms: list[SimChrom],
    l1: DirJoin,
    l2: DirJoin,
    target_g1: DirJoin,
    target_g2: DirJoin | None,
    *,
    target_ori: dict[str, str] | None = None,
    detail: str = "",
    evidence: dict | None = None,
) -> tuple[list[SimChrom], dict, list[DirJoin]] | None:
    """Apply an exact directed linear 2-break (closed 4-cycle OR chained DCJ step).

    Never creates circular chromosomes: intra-chromosomal 2-breaks are accepted
    only when the resulting linear inversion forms ``target_g1`` (and ``target_g2``
    if provided).
    """
    cut1 = _find_edge_cut(chroms, dir_join=l1)
    cut2 = _find_edge_cut(chroms, dir_join=l2)
    if cut1 is None or cut2 is None or cut1 == cut2:
        return None
    c1, i1 = cut1
    c2, i2 = cut2
    # Verify exact directed cuts (not merely unordered pair match)
    if _canon_join(chroms[c1].blocks[i1].bot_ext(), chroms[c1].blocks[i1 + 1].top_ext()) != l1:
        return None
    if _canon_join(chroms[c2].blocks[i2].bot_ext(), chroms[c2].blocks[i2 + 1].top_ext()) != l2:
        return None

    t_ori = target_ori or {}
    if c1 == c2:
        lo, hi = (i1, i2) if i1 < i2 else (i2, i1)
        ch = chroms[c1]
        left = [b.clone() for b in ch.blocks[: lo + 1]]
        mid = [b.clone() for b in ch.blocks[lo + 1 : hi + 1]]
        right = [b.clone() for b in ch.blocks[hi + 1 :]]
        if not mid:
            return None
        inv_mid = [b.flipped() for b in reversed(mid)]
        j_top = _canon_join(left[-1].bot_ext(), inv_mid[0].top_ext())
        j_bot = _canon_join(inv_mid[-1].bot_ext(), right[0].top_ext())
        if target_g2 is not None:
            if {j_top, j_bot} != {target_g1, target_g2}:
                return None
        elif target_g1 not in (j_top, j_bot):
            return None

        new_chroms = [c.clone() for c in chroms]
        new_chroms[c1].blocks = left + inv_mid + right
        new_chroms[c1].use_explicit_coords = False
        new_chroms[c1].recompute_coords()
        mid_msus = [b.msu_id for b in mid]
        seg_txt = mid_msus[0] if len(mid_msus) == 1 else f"{mid_msus[0]}..{mid_msus[-1]} ({len(mid_msus)} blocks)"
        return new_chroms, {
            "kind": "inversion",
            "title": "180° Chromosomal Inversion",
            "short_label": "INV",
            "subtitle": f"{ch.chr_id}: rotating [{seg_txt}] 180° between {left[-1].msu_id} and {right[0].msu_id}",
            "detail": detail or f"2-break inversion of [{', '.join(mid_msus)}] on {ch.chr_id}",
            "active_msus": sorted({left[-1].msu_id, right[0].msu_id, *mid_msus}),
            "evidence": evidence or {},
            "choreo": {
                "chrom_from_idx": c1,
                "chrom_to_idx": c1,
                "left_uids": [b.uid for b in left],
                "mid_uids": [b.uid for b in mid],
                "right_uids": [b.uid for b in right],
                "break_top": [left[-1].msu_id, mid[0].msu_id],
                "break_bot": [mid[-1].msu_id, right[0].msu_id],
                "is_single_block": len(mid) == 1,
                "is_terminal": False,
            },
        }, [j_top, j_bot]

    if c1 > c2:
        c1, i1, c2, i2 = c2, i2, c1, i1
    ch_a, ch_b = chroms[c1], chroms[c2]
    a_top = [b.clone() for b in ch_a.blocks[: i1 + 1]]
    a_bot = [b.clone() for b in ch_a.blocks[i1 + 1 :]]
    b_top_raw = [b.clone() for b in ch_b.blocks[: i2 + 1]]
    b_bot_raw = [b.clone() for b in ch_b.blocks[i2 + 1 :]]

    j1_std = _canon_join(a_top[-1].bot_ext(), b_bot_raw[0].top_ext())
    j2_std = _canon_join(b_top_raw[-1].bot_ext(), a_bot[0].top_ext())
    b_top_flip = [b.flipped() for b in reversed(b_bot_raw)]
    b_bot_flip = [b.flipped() for b in reversed(b_top_raw)]
    j1_flp = _canon_join(a_top[-1].bot_ext(), b_bot_flip[0].top_ext())
    j2_flp = _canon_join(b_top_flip[-1].bot_ext(), a_bot[0].top_ext())

    flip_b: bool | None = None
    if target_g2 is not None:
        if {j1_std, j2_std} == {target_g1, target_g2}:
            flip_b = False
        elif {j1_flp, j2_flp} == {target_g1, target_g2}:
            flip_b = True
    else:
        if target_g1 in (j1_std, j2_std):
            flip_b = False
        elif target_g1 in (j1_flp, j2_flp):
            flip_b = True
    if flip_b is None:
        return None

    created = [j1_flp, j2_flp] if flip_b else [j1_std, j2_std]
    if flip_b:
        a_top_flip = [b.flipped() for b in reversed(a_bot)]
        a_bot_flip = [b.flipped() for b in reversed(a_top)]
        opt_b = _orientation_cost(a_top + b_bot_flip + b_top_flip + a_bot, len(ch_b.blocks), t_ori)
        opt_a = _orientation_cost(b_top_raw + a_bot_flip + a_top_flip + b_bot_raw, len(ch_a.blocks), t_ori)
        if opt_a < opt_b:
            c1, c2 = c2, c1
            ch_a, ch_b = ch_b, ch_a
            a_top, a_bot = b_top_raw, b_bot_raw
            b_top_raw = [b.clone() for b in ch_b.blocks[: i1 + 1]]
            b_bot_raw = [b.clone() for b in ch_b.blocks[i1 + 1 :]]
            b_top_flip, b_bot_flip = a_top_flip, a_bot_flip

    b_top = b_top_flip if flip_b else b_top_raw
    b_bot = b_bot_flip if flip_b else b_bot_raw

    new_chroms = [c.clone() for c in chroms]
    new_chroms[c1].blocks = a_top + b_bot
    new_chroms[c1].use_explicit_coords = False
    new_chroms[c1].recompute_coords()
    new_chroms[c2].blocks = b_top + a_bot
    new_chroms[c2].use_explicit_coords = False
    new_chroms[c2].recompute_coords()

    return new_chroms, {
        "kind": "rct",
        "title": "Reciprocal Translocation (RTA)",
        "short_label": "RCT",
        "subtitle": (
            f"{ch_a.chr_id} ({a_top[-1].msu_id}|{a_bot[0].msu_id}) × "
            f"{ch_b.chr_id} ({b_top_raw[-1].msu_id}|{b_bot_raw[0].msu_id}) → arm exchange"
        ),
        "detail": detail or f"Reciprocal arm exchange between {ch_a.chr_id} and {ch_b.chr_id}",
        "active_msus": sorted({
            a_top[-1].msu_id, a_bot[0].msu_id,
            b_top_raw[-1].msu_id, b_bot_raw[0].msu_id,
            *(b.msu_id for b in a_bot), *(b.msu_id for b in b_bot),
        }),
        "evidence": evidence or {},
        "choreo": {
            "chr_a_from": c1,
            "chr_b_from": c2,
            "chr_a_to": c1,
            "chr_b_to": c2,
            "a_top_uids": [b.uid for b in a_top],
            "a_bot_uids": [b.uid for b in a_bot],
            "b_top_uids": [b.uid for b in b_top],
            "b_bot_uids": [b.uid for b in b_bot],
            "flip_b_synapsis": flip_b,
            "break_a": [a_top[-1].msu_id, a_bot[0].msu_id],
            "break_b": [b_top_raw[-1].msu_id, b_bot_raw[0].msu_id],
            "new_join_1": [a_top[-1].msu_id, b_bot[0].msu_id],
            "new_join_2": [b_top[-1].msu_id, a_bot[0].msu_id],
        },
    }, created


def _try_apply_nci(
    chroms: list[SimChrom],
    l_host: DirJoin,
    g1: DirJoin,
    g2: DirJoin,
    *,
    detail: str = "",
    evidence: dict | None = None,
) -> tuple[list[SimChrom], dict] | None:
    """Apply a Nested Chromosome Insertion (NCI / NCF): guest inserts into cleaved host."""
    cut = _find_edge_cut(chroms, dir_join=l_host)
    if cut is None:
        return None
    c_host, bi = cut
    ch_host = chroms[c_host]
    host_top = [b.clone() for b in ch_host.blocks[: bi + 1]]
    host_bot = [b.clone() for b in ch_host.blocks[bi + 1 :]]
    if not host_top or not host_bot:
        return None
    ext_top = host_top[-1].bot_ext()
    ext_bot = host_bot[0].top_ext()
    if _canon_join(ext_top, ext_bot) != l_host:
        return None

    # Identify which gained join attaches to ext_top vs ext_bot
    if ext_top in g1 and ext_bot in g2:
        gt_ext = g1[1] if g1[0] == ext_top else g1[0]
        gb_ext = g2[1] if g2[0] == ext_bot else g2[0]
    elif ext_top in g2 and ext_bot in g1:
        gt_ext = g2[1] if g2[0] == ext_top else g2[0]
        gb_ext = g1[1] if g1[0] == ext_bot else g1[0]
    else:
        return None

    # Locate guest chromosome whose two telomeric ends are gt_ext and gb_ext
    c_guest = None
    flip_guest = False
    for ci, ch in enumerate(chroms):
        if ci == c_host or not ch.blocks:
            continue
        t_ext = ch.blocks[0].top_ext()
        b_ext = ch.blocks[-1].bot_ext()
        if t_ext == gt_ext and b_ext == gb_ext:
            c_guest, flip_guest = ci, False
            break
        if b_ext == gt_ext and t_ext == gb_ext:
            c_guest, flip_guest = ci, True
            break
    if c_guest is None:
        return None

    guest_ch = chroms[c_guest].clone()
    if flip_guest:
        guest_ch.reverse_in_place()
    if (
        _canon_join(host_top[-1].bot_ext(), guest_ch.blocks[0].top_ext()) not in (g1, g2)
        or _canon_join(guest_ch.blocks[-1].bot_ext(), host_bot[0].top_ext()) not in (g1, g2)
    ):
        return None

    new_chroms: list[SimChrom] = []
    chr_to = 0
    for idx, ch in enumerate(chroms):
        if idx == c_host:
            chr_to = len(new_chroms)
            merged = SimChrom(
                slot_id=ch.slot_id,
                chr_id=ch.chr_id,
                blocks=host_top + guest_ch.blocks + host_bot,
                telomere_left=ch.telomere_left,
                telomere_right=ch.telomere_right,
                centromere_msus=list(dict.fromkeys(ch.centromere_msus + guest_ch.centromere_msus)),
            )
            merged.recompute_coords()
            new_chroms.append(merged)
        elif idx == c_guest:
            continue
        else:
            new_chroms.append(ch.clone())

    guest_msus = [b.msu_id for b in chroms[c_guest].blocks]
    g_txt = guest_msus[0] if len(guest_msus) == 1 else f"{guest_msus[0]}..{guest_msus[-1]}"
    return new_chroms, {
        "kind": "nci",
        "title": "Nested Chromosome Insertion (NCI)",
        "short_label": "NCI",
        "subtitle": f"{chroms[c_guest].chr_id} [{g_txt}] inserts into {ch_host.chr_id} ({host_top[-1].msu_id}|{host_bot[0].msu_id})",
        "detail": detail or f"Nested insertion of {chroms[c_guest].chr_id} into {ch_host.chr_id} between {host_top[-1].msu_id} and {host_bot[0].msu_id}",
        "active_msus": sorted({host_top[-1].msu_id, host_bot[0].msu_id, *guest_msus}),
        "evidence": evidence or {},
        "choreo": {
            "chr_host_from": c_host,
            "chr_guest_from": c_guest,
            "chr_to": chr_to,
            "host_top_uids": [b.uid for b in host_top],
            "host_bot_uids": [b.uid for b in host_bot],
            "guest_uids": [b.uid for b in chroms[c_guest].blocks],
            "flip_guest": flip_guest,
            "break_host": [host_top[-1].msu_id, host_bot[0].msu_id],
            "join_top": [host_top[-1].msu_id, guest_ch.blocks[0].msu_id],
            "join_bot": [guest_ch.blocks[-1].msu_id, host_bot[0].msu_id],
        },
    }


def _try_apply_directed_terminal_inversion(
    chroms: list[SimChrom],
    l_edge: DirJoin,
    g_edge: DirJoin,
    *,
    detail: str = "",
    evidence: dict | None = None,
) -> tuple[list[SimChrom], dict] | None:
    """Apply a 1-break terminal inversion of ANY length (1 block or multi-block arm)."""
    cut = _find_edge_cut(chroms, dir_join=l_edge)
    if cut is None:
        return None
    ci, bi = cut
    ch = chroms[ci]
    top_seg = [b.clone() for b in ch.blocks[: bi + 1]]
    bot_seg = [b.clone() for b in ch.blocks[bi + 1 :]]
    if not top_seg or not bot_seg:
        return None
    if _canon_join(top_seg[-1].bot_ext(), bot_seg[0].top_ext()) != l_edge:
        return None

    inv_top = [b.flipped() for b in reversed(top_seg)]
    if _canon_join(inv_top[-1].bot_ext(), bot_seg[0].top_ext()) == g_edge:
        new_chroms = [c.clone() for c in chroms]
        new_chroms[ci].blocks = inv_top + bot_seg
        new_chroms[ci].use_explicit_coords = False
        new_chroms[ci].recompute_coords()
        seg_msus = [b.msu_id for b in top_seg]
        seg_txt = seg_msus[0] if len(seg_msus) == 1 else f"{seg_msus[0]}..{seg_msus[-1]} ({len(seg_msus)} blocks)"
        return new_chroms, {
            "kind": "inversion",
            "title": "180° Terminal Inversion",
            "short_label": "INV",
            "subtitle": f"{ch.chr_id}: rotating terminal [{seg_txt}] 180° above {bot_seg[0].msu_id}",
            "detail": detail or f"1-break terminal inversion of [{', '.join(seg_msus)}] on {ch.chr_id}",
            "active_msus": sorted({*seg_msus, bot_seg[0].msu_id}),
            "evidence": evidence or {},
            "choreo": {
                "chrom_from_idx": ci,
                "chrom_to_idx": ci,
                "left_uids": [],
                "mid_uids": [b.uid for b in top_seg],
                "right_uids": [b.uid for b in bot_seg],
                "break_top": None,
                "break_bot": [top_seg[-1].msu_id, bot_seg[0].msu_id],
                "is_single_block": len(top_seg) == 1,
                "is_terminal": True,
            },
        }

    inv_bot = [b.flipped() for b in reversed(bot_seg)]
    if _canon_join(top_seg[-1].bot_ext(), inv_bot[0].top_ext()) == g_edge:
        new_chroms = [c.clone() for c in chroms]
        new_chroms[ci].blocks = top_seg + inv_bot
        new_chroms[ci].use_explicit_coords = False
        new_chroms[ci].recompute_coords()
        seg_msus = [b.msu_id for b in bot_seg]
        seg_txt = seg_msus[0] if len(seg_msus) == 1 else f"{seg_msus[0]}..{seg_msus[-1]} ({len(seg_msus)} blocks)"
        return new_chroms, {
            "kind": "inversion",
            "title": "180° Terminal Inversion",
            "short_label": "INV",
            "subtitle": f"{ch.chr_id}: rotating terminal [{seg_txt}] 180° below {top_seg[-1].msu_id}",
            "detail": detail or f"1-break terminal inversion of [{', '.join(seg_msus)}] on {ch.chr_id}",
            "active_msus": sorted({top_seg[-1].msu_id, *seg_msus}),
            "evidence": evidence or {},
            "choreo": {
                "chrom_from_idx": ci,
                "chrom_to_idx": ci,
                "left_uids": [b.uid for b in top_seg],
                "mid_uids": [b.uid for b in bot_seg],
                "right_uids": [],
                "break_top": [top_seg[-1].msu_id, bot_seg[0].msu_id],
                "break_bot": None,
                "is_single_block": len(bot_seg) == 1,
                "is_terminal": True,
            },
        }
    return None


def _try_apply_excision(
    chroms: list[SimChrom],
    l1: DirJoin,
    l2: DirJoin,
    g_edge: DirJoin,
    next_slot_id: str,
    *,
    detail: str = "",
    evidence: dict | None = None,
) -> tuple[list[SimChrom], dict] | None:
    """Apply an intra-chromosomal segment excision (2 breaks + outer re-ligation)."""
    cut1 = _find_edge_cut(chroms, dir_join=l1)
    cut2 = _find_edge_cut(chroms, dir_join=l2)
    if cut1 is None or cut2 is None or cut1[0] != cut2[0] or cut1[1] == cut2[1]:
        return None
    ci = cut1[0]
    lo, hi = (cut1[1], cut2[1]) if cut1[1] < cut2[1] else (cut2[1], cut1[1])
    ch = chroms[ci]
    if _canon_join(ch.blocks[cut1[1]].bot_ext(), ch.blocks[cut1[1] + 1].top_ext()) != l1:
        return None
    if _canon_join(ch.blocks[cut2[1]].bot_ext(), ch.blocks[cut2[1] + 1].top_ext()) != l2:
        return None
    left = [b.clone() for b in ch.blocks[: lo + 1]]
    mid = [b.clone() for b in ch.blocks[lo + 1 : hi + 1]]
    right = [b.clone() for b in ch.blocks[hi + 1 :]]
    if not left or not mid or not right:
        return None
    if _canon_join(left[-1].bot_ext(), right[0].top_ext()) != g_edge:
        return None

    host_ch = SimChrom(
        slot_id=ch.slot_id,
        chr_id=ch.chr_id,
        blocks=left + right,
        telomere_left=ch.telomere_left,
        telomere_right=ch.telomere_right,
        centromere_msus=[m for m in ch.centromere_msus if any(b.msu_id == m for b in left + right)],
    )
    host_ch.recompute_coords()
    exc_ch = SimChrom(
        slot_id=next_slot_id,
        chr_id=f"{ch.chr_id}_exc",
        blocks=mid,
        telomere_left="unknown",
        telomere_right="unknown",
        centromere_msus=[m for m in ch.centromere_msus if any(b.msu_id == m for b in mid)],
    )
    exc_ch.recompute_coords()

    new_chroms: list[SimChrom] = []
    for idx, c in enumerate(chroms):
        if idx == ci:
            new_chroms.append(host_ch)
            new_chroms.append(exc_ch)
        else:
            new_chroms.append(c.clone())

    mid_msus = [b.msu_id for b in mid]
    seg_txt = mid_msus[0] if len(mid_msus) == 1 else f"{mid_msus[0]}..{mid_msus[-1]} ({len(mid_msus)} blocks)"
    return new_chroms, {
        "kind": "excision",
        "title": "Segment Excision",
        "short_label": "EXC",
        "subtitle": f"{ch.chr_id}: excising [{seg_txt}] and rejoining {left[-1].msu_id}–{right[0].msu_id}",
        "detail": detail or f"Excision of [{', '.join(mid_msus)}] from {ch.chr_id}; {left[-1].msu_id} rejoins {right[0].msu_id}",
        "active_msus": sorted({left[-1].msu_id, right[0].msu_id, *mid_msus}),
        "evidence": evidence or {},
        "choreo": {
            "chr_from": ci,
            "chr_host_to": ci,
            "chr_exc_to": ci + 1,
            "left_uids": [b.uid for b in left],
            "mid_uids": [b.uid for b in mid],
            "right_uids": [b.uid for b in right],
            "break_top": [left[-1].msu_id, mid[0].msu_id],
            "break_bot": [mid[-1].msu_id, right[0].msu_id],
            "rejoin_pair": [left[-1].msu_id, right[0].msu_id],
        },
    }


def _try_apply_unbalanced_rta(
    chroms: list[SimChrom],
    l_edge: DirJoin,
    g_edge: DirJoin,
    *,
    target_ori: dict[str, str] | None = None,
    detail: str = "",
    evidence: dict | None = None,
) -> tuple[list[SimChrom], dict] | None:
    """Apply a 1-break terminal translocation (uRTA): cleave Chr A and transfer one arm onto Chr B's telomere."""
    cut = _find_edge_cut(chroms, dir_join=l_edge)
    if cut is None:
        return None
    c_a, bi = cut
    ch_a = chroms[c_a]
    a_top = [b.clone() for b in ch_a.blocks[: bi + 1]]
    a_bot = [b.clone() for b in ch_a.blocks[bi + 1 :]]
    if not a_top or not a_bot:
        return None
    ext_top = a_top[-1].bot_ext()
    ext_bot = a_bot[0].top_ext()
    if _canon_join(ext_top, ext_bot) != l_edge:
        return None

    if ext_top in g_edge:
        u = ext_top
        v = g_edge[1] if g_edge[0] == u else g_edge[0]
        move_seg, stay_seg, move_is_top = a_top, a_bot, True
    elif ext_bot in g_edge:
        u = ext_bot
        v = g_edge[1] if g_edge[0] == u else g_edge[0]
        move_seg, stay_seg, move_is_top = a_bot, a_top, False
    else:
        return None

    fb = _find_free_end(chroms, v[0], ext=v[1], exclude_chrom=c_a)
    if fb is None:
        return None
    c_b, end_b = fb
    ch_b = chroms[c_b]
    # Verify exact free extremity v on ch_b
    if end_b == "top" and ch_b.blocks[0].top_ext() != v:
        if len(ch_b.blocks) == 1 and ch_b.blocks[0].bot_ext() == v:
            end_b = "bot"
        else:
            return None
    elif end_b == "bot" and ch_b.blocks[-1].bot_ext() != v:
        if len(ch_b.blocks) == 1 and ch_b.blocks[0].top_ext() == v:
            end_b = "top"
        else:
            return None

    t_ori = target_ori or {}

    def _build_transfer(move_on_top: bool):
        m_blocks = [b.clone() for b in move_seg]
        # In move_seg, u is at the bottom if move_is_top else at the top
        if move_on_top:
            flip_m = not move_is_top
        else:
            flip_m = move_is_top
        if flip_m:
            m_blocks = [b.flipped() for b in reversed(m_blocks)]

        b_ch = ch_b.clone()
        if move_on_top:
            # b must enter top with v
            flip_b = end_b == "bot"
            if len(b_ch.blocks) == 1:
                flip_b = b_ch.blocks[0].top_ext() != v
        else:
            # b must exit bottom with v
            flip_b = end_b == "top"
            if len(b_ch.blocks) == 1:
                flip_b = b_ch.blocks[0].bot_ext() != v
        if flip_b:
            b_ch.reverse_in_place()

        joined = (m_blocks + b_ch.blocks) if move_on_top else (b_ch.blocks + m_blocks)
        join_check = (
            _canon_join(m_blocks[-1].bot_ext(), b_ch.blocks[0].top_ext())
            if move_on_top
            else _canon_join(b_ch.blocks[-1].bot_ext(), m_blocks[0].top_ext())
        )
        if join_check != g_edge:
            return None
        n_flp = (len(m_blocks) if flip_m else 0) + (len(b_ch.blocks) if flip_b else 0)
        mis, flp = _orientation_cost(joined, n_flp, t_ori)
        return (mis, flp, 0 if not flip_b else 1), joined, flip_m, flip_b, move_on_top

    opts = [opt for opt in (_build_transfer(True), _build_transfer(False)) if opt is not None]
    if not opts:
        return None
    opts.sort(key=lambda x: x[0])
    _, joined_blocks, flip_m, flip_b, move_on_top = opts[0]

    new_chroms = [c.clone() for c in chroms]
    new_chroms[c_a].blocks = [b.clone() for b in stay_seg]
    new_chroms[c_a].use_explicit_coords = False
    new_chroms[c_a].recompute_coords()
    new_chroms[c_b].blocks = joined_blocks
    new_chroms[c_b].use_explicit_coords = False
    new_chroms[c_b].recompute_coords()

    move_msus = [b.msu_id for b in move_seg]
    m_txt = move_msus[0] if len(move_msus) == 1 else f"{move_msus[0]}..{move_msus[-1]}"
    return new_chroms, {
        "kind": "translocation",
        "title": "Terminal Translocation (uRTA)",
        "short_label": "uRTA",
        "subtitle": f"{ch_a.chr_id} [{m_txt}] transfers across ({a_top[-1].msu_id}|{a_bot[0].msu_id}) → {ch_b.chr_id} ({v[0]})",
        "detail": detail or f"Terminal arm transfer [{', '.join(move_msus)}] from {ch_a.chr_id} onto {ch_b.chr_id} ({u[0]}–{v[0]})",
        "active_msus": sorted({a_top[-1].msu_id, a_bot[0].msu_id, v[0], *move_msus}),
        "evidence": evidence or {},
        "choreo": {
            "chr_a_from": c_a,
            "chr_b_from": c_b,
            "chr_stay_to": c_a,
            "chr_joined_to": c_b,
            "stay_uids": [b.uid for b in stay_seg],
            "move_uids": [b.uid for b in move_seg],
            "b_uids": [b.uid for b in ch_b.blocks],
            "move_is_top": move_is_top,
            "move_on_top": move_on_top,
            "flip_move": flip_m,
            "flip_b": flip_b,
            "break_a": [a_top[-1].msu_id, a_bot[0].msu_id],
            "join_pair": [u[0], v[0]],
        },
    }


def _try_apply_fission(
    chroms: list[SimChrom],
    fis: dict,
    next_slot_id: str,
) -> tuple[list[SimChrom], dict] | None:
    """Cleave one chromosome into two at an internal breakpoint."""
    cut = _find_edge_cut(chroms, dir_join=fis.get("dir_join"), pair=fis.get("pair"))
    if cut is None:
        return None
    ci, bi = cut
    ch = chroms[ci]
    top_blocks = [b.clone() for b in ch.blocks[: bi + 1]]
    bot_blocks = [b.clone() for b in ch.blocks[bi + 1 :]]
    if not top_blocks or not bot_blocks:
        return None

    top_ch = SimChrom(
        slot_id=ch.slot_id,
        chr_id=f"{ch.chr_id}a",
        blocks=top_blocks,
        telomere_left=ch.telomere_left,
        telomere_right="unknown",
        centromere_msus=[m for m in ch.centromere_msus if any(b.msu_id == m for b in top_blocks)],
    )
    top_ch.recompute_coords()
    bot_ch = SimChrom(
        slot_id=next_slot_id,
        chr_id=f"{ch.chr_id}b",
        blocks=bot_blocks,
        telomere_left="unknown",
        telomere_right=ch.telomere_right,
        centromere_msus=[m for m in ch.centromere_msus if any(b.msu_id == m for b in bot_blocks)],
    )
    bot_ch.recompute_coords()

    # Insert the cleaved lower arm right beside the upper arm for intuitive visual splitting
    new_chroms: list[SimChrom] = []
    for idx, c in enumerate(chroms):
        if idx == ci:
            new_chroms.append(top_ch)
            new_chroms.append(bot_ch)
        else:
            new_chroms.append(c.clone())

    a, b = top_blocks[-1].msu_id, bot_blocks[0].msu_id
    step_info = {
        "kind": "fission",
        "title": "Chromosome Fission",
        "short_label": "FIS",
        "subtitle": f"{ch.chr_id} cleaves at {a} | {b} into 2 chromosomes",
        "detail": fis.get("detail") or f"Chromosome cleavage between {a} and {b}",
        "active_msus": sorted({a, b}),
        "evidence": fis.get("evidence") or {},
        "choreo": {
            "chr_from": ci,
            "chr_top_to": ci,
            "chr_bot_to": ci + 1,
            "top_uids": [blk.uid for blk in top_blocks],
            "bot_uids": [blk.uid for blk in bot_blocks],
            "break_pair": [a, b],
        },
    }
    return new_chroms, step_info


def _apply_wgd(
    chroms: list[SimChrom],
    factor: int,
    detail: str,
    slot_counter: list[int],
) -> tuple[list[SimChrom], dict]:
    """Duplicate every chromosome into ``factor`` sister copies side-by-side."""
    factor = max(2, min(4, int(factor)))
    new_chroms: list[SimChrom] = []
    pairs: list[dict] = []
    for ci, ch in enumerate(chroms):
        to_indices: list[int] = []
        uid_map: dict[str, list[str]] = {b.uid: [] for b in ch.blocks}
        for copy_i in range(factor):
            if copy_i == 0:
                c_copy = ch.clone()
                c_copy.chr_id = f"{ch.chr_id}·1"
            else:
                slot_counter[0] += 1
                c_copy = SimChrom(
                    slot_id=f"s{slot_counter[0]}",
                    chr_id=f"{ch.chr_id}·{copy_i + 1}",
                    blocks=[b.clone(uid=f"{b.uid}_c{copy_i + 1}") for b in ch.blocks],
                    total_span=ch.total_span,
                    telomere_left=ch.telomere_left,
                    telomere_right=ch.telomere_right,
                    centromere_msus=list(ch.centromere_msus),
                )
                c_copy.recompute_coords()
            for orig_b, new_b in zip(ch.blocks, c_copy.blocks):
                uid_map[orig_b.uid].append(new_b.uid)
            to_indices.append(len(new_chroms))
            new_chroms.append(c_copy)
        pairs.append({"from_idx": ci, "to_indices": to_indices, "uid_map": uid_map})

    step_info = {
        "kind": "wgd",
        "title": f"Whole-Genome Duplication ({factor}×)",
        "short_label": f"WGD {factor}×",
        "subtitle": f"All {len(chroms)} chromosomes replicate into {len(new_chroms)} paralogous copies",
        "detail": detail or f"{factor}× whole-genome duplication",
        "active_msus": sorted({b.msu_id for ch in chroms for b in ch.blocks if b.msu_id != "unknown"}),
        "evidence": {},
        "choreo": {
            "factor": factor,
            "pairs": pairs,
        },
    }
    return new_chroms, step_info


def _try_apply_losses(
    chroms: list[SimChrom],
    loss_fams: list[str],
    *,
    is_unobserved: bool = False,
) -> tuple[list[SimChrom], dict] | None:
    """Excise lost or below-threshold unobserved MSU blocks from current chromosomes."""
    loss_set = set(loss_fams)
    lost_uids: list[str] = []
    affected: list[int] = []
    new_chroms: list[SimChrom] = []
    for ci, ch in enumerate(chroms):
        kept = []
        hit = False
        for b in ch.blocks:
            if b.msu_id in loss_set:
                lost_uids.append(b.uid)
                hit = True
            else:
                kept.append(b.clone())
        if hit:
            affected.append(ci)
        if kept:
            nc = ch.clone()
            nc.blocks = kept
            nc.use_explicit_coords = False
            nc.recompute_coords()
            new_chroms.append(nc)

    if not lost_uids:
        return None

    sorted_fams = sorted(loss_set)
    lbl = ", ".join(sorted_fams[:4]) + (f" +{len(sorted_fams) - 4}" if len(sorted_fams) > 4 else "")
    step_info = {
        "kind": "loss",
        "title": "Unobserved / Below-Threshold Block(s)" if is_unobserved else "Segment / Block Loss",
        "short_label": "UNOBS" if is_unobserved else "LOSS",
        "subtitle": f"Unobserved in child assembly: {lbl}" if is_unobserved else f"Loss of {lbl}",
        "detail": (
            f"Below-threshold / unobserved blocks in child: {', '.join(sorted_fams)}"
            if is_unobserved
            else f"Lost blocks: {', '.join(sorted_fams)}"
        ),
        "active_msus": sorted_fams,
        "evidence": {},
        "choreo": {
            "lost_uids": lost_uids,
            "affected_from_chroms": affected,
            "is_unobserved": is_unobserved,
        },
    }
    return new_chroms, step_info


def _pair_remaining_two_breaks(
    chroms: list[SimChrom],
    fissions: list[dict],
    fusions: list[dict],
) -> tuple[list[dict], list[dict], list[dict]]:
    """Pair remaining fissions + fusions into 2-break INV / RCT events on ``chroms``."""
    edge_chrom: dict[frozenset[str], int] = {}
    for ci, ch in enumerate(chroms):
        for b1, b2 in zip(ch.blocks, ch.blocks[1:]):
            edge_chrom[frozenset((b1.msu_id, b2.msu_id))] = ci

    used_fis: set[int] = set()
    used_fus: set[int] = set()
    paired: list[dict] = []

    for i, f1 in enumerate(fissions):
        if i in used_fis:
            continue
        p1 = f1["pair"]
        a, b = p1
        for j in range(i + 1, len(fissions)):
            if j in used_fis:
                continue
            f2 = fissions[j]
            p2 = f2["pair"]
            if len({a, b, *p2}) != 4:
                continue
            c, d = p2
            matched_fus = None
            for q1, q2 in (
                (frozenset((a, c)), frozenset((b, d))),
                (frozenset((a, d)), frozenset((b, c))),
            ):
                k1 = next(
                    (idx for idx, fu in enumerate(fusions) if idx not in used_fus and frozenset(fu["pair"]) == q1),
                    None,
                )
                k2 = next(
                    (idx for idx, fu in enumerate(fusions) if idx not in used_fus and idx != k1 and frozenset(fu["pair"]) == q2),
                    None,
                )
                if k1 is not None and k2 is not None:
                    matched_fus = (k1, k2)
                    break
            if matched_fus is None:
                continue
            k1, k2 = matched_fus
            fu1, fu2 = fusions[k1], fusions[k2]
            c1 = edge_chrom.get(frozenset(p1))
            c2 = edge_chrom.get(frozenset(p2))
            kind = "inversion" if (c1 is not None and c1 == c2) else "rct"

            directed = bool(
                f1.get("dir_join") and f2.get("dir_join") and fu1.get("dir_join") and fu2.get("dir_join")
            )
            if directed:
                # Never fabricate an undirected 2-break when directed extremities conflict
                b_exts = {f1["dir_join"][0], f1["dir_join"][1], f2["dir_join"][0], f2["dir_join"][1]}
                g_exts = {fu1["dir_join"][0], fu1["dir_join"][1], fu2["dir_join"][0], fu2["dir_join"][1]}
                if b_exts != g_exts:
                    continue

            used_fis.update((i, j))
            used_fus.update((k1, k2))
            paired.append({
                "kind": kind,
                "directed": directed,
                "broken": [f1["dir_join"], f2["dir_join"]] if directed else [list(p1), list(p2)],
                "gained": [fu1["dir_join"], fu2["dir_join"]] if directed else [list(fu1["pair"]), list(fu2["pair"])],
                "families": sorted({a, b, c, d}),
                "detail": f"Coupled {kind}: {a}–{b} + {c}–{d} → {fu1['pair'][0]}–{fu1['pair'][1]} + {fu2['pair'][0]}–{fu2['pair'][1]}",
                "evidence": fu1.get("evidence") or fu2.get("evidence") or {},
            })
            break

    rem_fis = [f for idx, f in enumerate(fissions) if idx not in used_fis]
    rem_fus = [f for idx, f in enumerate(fusions) if idx not in used_fus]
    return paired, rem_fis, rem_fus


def _align_child_to_sim(
    sim_chroms: list[SimChrom],
    child_chroms: list[SimChrom],
) -> tuple[list[SimChrom], bool]:
    """Align child chromosome display strand & column order to ``sim_chroms``.

    Returns ``(aligned_child_chroms, exact_topological_match)``.
    Untouched chromosomes keep their parent column and strand orientation so
    arbitrary FASTA/CAR strand flips and accession sorting never cause fake motion.
    """
    sim_seqs = [[b.msu_id for b in ch.blocks if b.status == "present" and b.msu_id != "unknown"] for ch in sim_chroms]
    sim_sets = [set(s) for s in sim_seqs]

    child_work = [c.clone() for c in child_chroms]
    used_sim: set[int] = set()
    # Greedily match each child chromosome to its best-matching sim chromosome
    pairs: list[tuple[float, int, int, bool]] = []
    for cj, ch in enumerate(child_work):
        c_seq = [b.msu_id for b in ch.blocks if b.status == "present" and b.msu_id != "unknown"]
        c_set = set(c_seq)
        if not c_set:
            continue
        for si, s_set in enumerate(sim_sets):
            if not s_set:
                continue
            inter = len(c_set & s_set)
            if not inter:
                continue
            jacc = inter / len(c_set | s_set)
            # Score forward vs reversed alignment against sim_chroms[si]
            s_blocks = [b for b in sim_chroms[si].blocks if b.status == "present" and b.msu_id != "unknown"]
            c_blocks = [b for b in ch.blocks if b.status == "present" and b.msu_id != "unknown"]
            fwd_score = _strand_alignment_score(s_blocks, c_blocks)
            rev_blocks = [b.flipped() for b in reversed(c_blocks)]
            rev_score = _strand_alignment_score(s_blocks, rev_blocks)
            should_rev = rev_score > fwd_score
            pairs.append((jacc * 100.0 + max(fwd_score, rev_score), si, cj, should_rev))

    pairs.sort(key=lambda x: (-x[0], x[1], x[2]))
    assigned_sim_to_child: dict[int, int] = {}
    used_child: set[int] = set()
    for _, si, cj, should_rev in pairs:
        if si in used_sim or cj in used_child:
            continue
        used_sim.add(si)
        used_child.add(cj)
        if should_rev:
            child_work[cj].reverse_in_place()
            child_work[cj].display_reversed = True
        child_work[cj].slot_id = sim_chroms[si].slot_id
        assigned_sim_to_child[si] = cj

    # Order aligned child chromosomes in sim column order, appending any unmatched child chroms
    aligned: list[SimChrom] = []
    sim_to_aligned_idx: dict[int, int] = {}
    for si in range(len(sim_chroms)):
        if si in assigned_sim_to_child:
            cj = assigned_sim_to_child[si]
            sim_to_aligned_idx[si] = len(aligned)
            aligned.append(child_work[cj])
    for cj, ch in enumerate(child_work):
        if cj not in used_child:
            aligned.append(ch)

    # Transfer matching UIDs from sim_chroms -> aligned child chroms using
    # best-first global scoring (same chromosome > syntenic neighbors > span
    # size > relative position) so tiny interleaved leaf micro-runs NEVER steal
    # the primary block's UID and cause fake block-jumping animations.
    sim_by_msu: dict[str, list[tuple[int, int, SimBlock]]] = {}
    for si, ch in enumerate(sim_chroms):
        for bi, b in enumerate(ch.blocks):
            if b.status == "present" and b.msu_id != "unknown":
                sim_by_msu.setdefault(b.msu_id, []).append((si, bi, b))

    aligned_to_sim = {a_idx: si for si, a_idx in sim_to_aligned_idx.items()}

    def _present_neighbors(blocks: list[SimBlock], idx: int) -> tuple[str | None, str | None]:
        prev_m = next(
            (blocks[k].msu_id for k in range(idx - 1, -1, -1) if blocks[k].status == "present" and blocks[k].msu_id != "unknown"),
            None,
        )
        next_m = next(
            (blocks[k].msu_id for k in range(idx + 1, len(blocks)) if blocks[k].status == "present" and blocks[k].msu_id != "unknown"),
            None,
        )
        return prev_m, next_m

    sim_neighbors: dict[tuple[int, int], tuple[str | None, str | None]] = {
        (si, bi): _present_neighbors(ch.blocks, bi)
        for si, ch in enumerate(sim_chroms)
        for bi in range(len(ch.blocks))
    }

    cand_matches: list[tuple[float, int, int, int, int, SimBlock, SimBlock]] = []
    for ai, ch in enumerate(aligned):
        matched_si = aligned_to_sim.get(ai)
        tot_c = max(1, ch.total_span)
        for bi, b in enumerate(ch.blocks):
            if b.status != "present" or b.msu_id == "unknown":
                continue
            c_prev, c_next = _present_neighbors(ch.blocks, bi)
            c_frac = ((b.start + b.end) * 0.5) / tot_c
            for si, sbi, sb in sim_by_msu.get(b.msu_id, ()):
                tot_s = max(1, sim_chroms[si].total_span)
                s_frac = ((sb.start + sb.end) * 0.5) / tot_s
                s_prev, s_next = sim_neighbors[(si, sbi)]
                same_chr = 10_000.0 if (si == matched_si) else 0.0
                # Count matching flanking neighbors in exact order (strongest synteny anchor)
                nbr_score = 0.0
                if s_prev is not None and c_prev == s_prev:
                    nbr_score += 400.0
                if s_next is not None and c_next == s_next:
                    nbr_score += 400.0
                # Span ratio / size bonus: primary copy beats tiny micro-run fragments
                span_ratio = min(b.span, sb.span) / max(1, max(b.span, sb.span))
                span_score = 500.0 * span_ratio + min(200.0, b.span * 0.25)
                ori_score = 30.0 if (sb.ori == b.ori) else 0.0
                pos_score = -150.0 * abs(s_frac - c_frac)
                total_score = same_chr + nbr_score + span_score + ori_score + pos_score
                cand_matches.append((total_score, ai, bi, si, sbi, sb, b))

    cand_matches.sort(key=lambda item: (-item[0], item[1], item[2], item[3], item[4]))
    used_uids: set[str] = set()
    assigned_child_pos: set[tuple[int, int]] = set()
    for _, ai, bi, _, _, sb, cb in cand_matches:
        if sb.uid in used_uids or (ai, bi) in assigned_child_pos:
            continue
        used_uids.add(sb.uid)
        assigned_child_pos.add((ai, bi))
        cb.uid = sb.uid
        cb.parent_uid = None
        cb.origin = "present"
        if not cb.ori_known:
            cb.ori = sb.ori
            cb.ori_known = sb.ori_known

    # Assign explicit split-segment or clade-gain provenance to any remaining
    # present child blocks so already-numbered blocks never materialize from thin air.
    for ai, ch in enumerate(aligned):
        matched_si = aligned_to_sim.get(ai)
        tot_c = max(1, ch.total_span)
        for bi, cb in enumerate(ch.blocks):
            if cb.status != "present" or cb.msu_id == "unknown":
                cb.origin = "unknown"
                continue
            if (ai, bi) in assigned_child_pos:
                continue
            cands = sim_by_msu.get(cb.msu_id)
            if cands:
                c_frac = ((cb.start + cb.end) * 0.5) / tot_c
                best_sb = min(
                    cands,
                    key=lambda item: (
                        0 if item[0] == matched_si else 1,
                        abs((((item[2].start + item[2].end) * 0.5) / max(1, sim_chroms[item[0]].total_span)) - c_frac),
                        item[0],
                        item[1],
                    ),
                )[2]
                cb.parent_uid = best_sb.uid
                cb.origin = "split_segment"
                if not cb.ori_known:
                    cb.ori = best_sb.ori
                    cb.ori_known = best_sb.ori_known
            else:
                cb.parent_uid = None
                cb.origin = "clade_gain"

    # Check if sim_chroms and aligned child_chroms are topologically identical
    exact_match = len(sim_chroms) == len(aligned)
    if exact_match:
        for sc, ac in zip(sim_chroms, aligned):
            s_pres = [(b.msu_id, b.ori if b.ori_known else None) for b in sc.blocks if b.status == "present" and b.msu_id != "unknown"]
            a_pres = [(b.msu_id, b.ori if b.ori_known else None) for b in ac.blocks if b.status == "present" and b.msu_id != "unknown"]
            has_unknown_gap = any(b.status != "present" or b.msu_id == "unknown" for b in ac.blocks)
            if has_unknown_gap or len(s_pres) != len(a_pres):
                exact_match = False
                break
            for (sm, so), (am, ao) in zip(s_pres, a_pres):
                if sm != am or (so is not None and ao is not None and so != ao):
                    exact_match = False
                    break
            if not exact_match:
                break

    return aligned, exact_match


def _strand_alignment_score(s_blocks: list[SimBlock], c_blocks: list[SimBlock]) -> float:
    """Score how well ``c_blocks`` aligns in order and orientation with ``s_blocks``."""
    s_pos = {b.msu_id: i for i, b in enumerate(s_blocks)}
    s_ori = {b.msu_id: (b.ori if b.ori_known else None) for b in s_blocks}
    score = 0.0
    common = [(s_pos[b.msu_id], b) for b in c_blocks if b.msu_id in s_pos]
    for idx_a in range(len(common)):
        pa, ba = common[idx_a]
        so = s_ori.get(ba.msu_id)
        if so is not None and ba.ori_known:
            score += 2.0 if so == ba.ori else -2.0
        for idx_b in range(idx_a + 1, len(common)):
            pb, _ = common[idx_b]
            score += 1.0 if pa < pb else -1.0
    # Bonus for exact adjacent pairs in the same direction
    s_adj = {(b1.msu_id, b2.msu_id) for b1, b2 in zip(s_blocks, s_blocks[1:])}
    for b1, b2 in zip(c_blocks, c_blocks[1:]):
        if (b1.msu_id, b2.msu_id) in s_adj:
            score += 3.0
    return score


def _compile_branch(
    branch_idx: int,
    branch: dict,
    nodes: dict[str, dict],
) -> dict[str, Any]:
    """Compile one parent -> child branch into an atomic rearrangement storyboard."""
    pid = branch["parent"]
    cid = branch["child"]
    pnode = nodes.get(pid)
    cnode = nodes.get(cid)
    if pnode is None or cnode is None:
        return {
            "branch_idx": branch_idx,
            "parent": pid,
            "child": cid,
            "parent_label": pid,
            "child_label": cid,
            "summary_label": branch.get("summary_label") or "",
            "coupled_summary_label": branch.get("coupled_summary_label") or "",
            "has_wgd": bool(branch.get("has_wgd")),
            "event_counts": {},
            "states": [],
            "steps": [],
        }

    events = list(branch.get("events") or [])
    two_breaks, fissions, fusions, wgds, losses = _parse_branch_directed_joins(events)

    # Collect known parent & child directed joins for orientation inference on legacy payloads
    parent_dir_joins: list[DirJoin] = []
    child_dir_joins: list[DirJoin] = []
    for tb in two_breaks:
        if tb.get("directed"):
            parent_dir_joins.extend(tb["broken"])
            child_dir_joins.extend(tb["gained"])
    for f in fissions:
        if f.get("dir_join"):
            parent_dir_joins.append(f["dir_join"])
    for f in fusions:
        if f.get("dir_join"):
            child_dir_joins.append(f["dir_join"])

    parent_chroms = _infer_node_chroms(
        pnode,
        uid_prefix="b",
        known_dir_joins=parent_dir_joins,
        preserve_explicit_coords=(pnode.get("kind") == "leaf"),
    )
    child_chroms = _infer_node_chroms(
        cnode,
        uid_prefix="c",
        known_dir_joins=child_dir_joins,
        preserve_explicit_coords=(cnode.get("kind") == "leaf"),
    )

    cur_chroms = [c.clone() for c in parent_chroms]
    slot_counter = [len(cur_chroms) + 10]
    states: list[dict[str, Any]] = [
        _serialize_state(0, str(pnode.get("label") or pid), "parent", cur_chroms)
    ]
    steps: list[dict[str, Any]] = []
    target_ori = _precompute_target_orientations(parent_chroms, child_chroms)

    def _record_step(next_chroms: list[SimChrom], info: dict) -> None:
        nonlocal cur_chroms
        from_idx = len(states) - 1
        to_idx = len(states)
        cur_chroms = next_chroms
        states.append(
            _serialize_state(
                to_idx,
                f"After {info['short_label']}",
                "intermediate",
                cur_chroms,
            )
        )
        steps.append({
            "step_idx": len(steps),
            "from_state": from_idx,
            "to_state": to_idx,
            **info,
        })

    # 1. WGD first (before post-WGD rearrangements)
    if wgds or branch.get("has_wgd"):
        declared = int(cnode.get("multiplicity") or 2)
        n_par = max(1, len(cur_chroms))
        n_chi = len(child_chroms)
        eff_mult = (
            min(declared, max(2, round(n_chi / n_par)))
            if n_chi > n_par
            else max(2, min(declared, 2))
        )
        detail = wgds[0]["detail"] if wgds else str(branch.get("wgd_detail") or "")
        next_ch, info = _apply_wgd(cur_chroms, eff_mult, detail, slot_counter)
        _record_step(next_ch, info)

    # Check whether we can run exact directed DCJ sorting (all events have directed joins
    # and all present parent blocks carry known orientations).
    has_directed_events = (
        all(tb.get("directed") for tb in two_breaks)
        and all(f.get("dir_join") is not None for f in fissions)
        and all(f.get("dir_join") is not None for f in fusions)
    )
    all_parent_ori_known = all(
        b.ori_known
        for ch in cur_chroms
        for b in ch.blocks
        if b.status == "present" and b.msu_id != "unknown"
    )
    use_dcj = has_directed_events and all_parent_ori_known and bool(two_breaks or fissions or fusions)

    if use_dcj:
        pending_L: list[DirJoin] = []
        pending_G: list[DirJoin] = []
        temp_L: list[DirJoin] = []
        meta_L: dict[DirJoin, dict] = {}
        meta_G: dict[DirJoin, dict] = {}
        for tb in two_breaks:
            for lj in tb["broken"]:
                pending_L.append(lj)
                meta_L.setdefault(lj, {"detail": tb.get("detail") or "", "evidence": tb.get("evidence") or {}})
            for gj in tb["gained"]:
                pending_G.append(gj)
                meta_G.setdefault(gj, {"detail": tb.get("detail") or "", "evidence": tb.get("evidence") or {}})
        for fis in fissions:
            lj = fis["dir_join"]
            pending_L.append(lj)
            meta_L.setdefault(lj, {"detail": fis.get("detail") or "", "evidence": fis.get("evidence") or {}})
        for fus in fusions:
            gj = fus["dir_join"]
            pending_G.append(gj)
            meta_G.setdefault(gj, {"detail": fus.get("detail") or "", "evidence": fus.get("evidence") or {}})

        orig_free_ends: set[Extremity] = set()
        for ch in cur_chroms:
            if ch.blocks:
                orig_free_ends.add(ch.blocks[0].top_ext())
                orig_free_ends.add(ch.blocks[-1].bot_ext())

        def _consume_L(dj: DirJoin) -> None:
            if dj in temp_L:
                temp_L.remove(dj)
            elif dj in pending_L:
                pending_L.remove(dj)

        def _consume_G(dj: DirJoin) -> None:
            if dj in pending_G:
                pending_G.remove(dj)

        for _ in range(128):
            active_L = pending_L + temp_L
            if not active_L and not pending_G:
                break
            progressed = False

            # Phase A: Exact closed 4-cycle 2-breaks (INV first, then RCT)
            for want_same_chr in (True, False):
                for i in range(len(active_L)):
                    l1 = active_L[i]
                    cut1 = _find_edge_cut(cur_chroms, dir_join=l1)
                    if cut1 is None:
                        continue
                    for j in range(i + 1, len(active_L)):
                        l2 = active_L[j]
                        if l1 == l2:
                            continue
                        cut2 = _find_edge_cut(cur_chroms, dir_join=l2)
                        if cut2 is None or cut1 == cut2:
                            continue
                        if (cut1[0] == cut2[0]) != want_same_chr:
                            continue
                        e1, e2 = l1
                        e3, e4 = l2
                        if len({e1, e2, e3, e4}) != 4:
                            continue
                        for g1, g2 in (
                            (_canon_join(e1, e3), _canon_join(e2, e4)),
                            (_canon_join(e1, e4), _canon_join(e2, e3)),
                        ):
                            if g1 in pending_G and g2 in pending_G and g1 != g2:
                                ev_m = meta_G.get(g1) or meta_G.get(g2) or {}
                                res = _try_apply_directed_two_break(
                                    cur_chroms, l1, l2, g1, g2,
                                    target_ori=target_ori,
                                    detail=ev_m.get("detail", ""),
                                    evidence=ev_m.get("evidence"),
                                )
                                if res is not None:
                                    nc, info, _ = res
                                    _record_step(nc, info)
                                    _consume_L(l1)
                                    _consume_L(l2)
                                    _consume_G(g1)
                                    _consume_G(g2)
                                    progressed = True
                                    break
                        if progressed:
                            break
                    if progressed:
                        break
                if progressed:
                    break
            if progressed:
                continue

            # Phase B: Nested Chromosome Insertion (NCI / NCF)
            for l_edge in list(active_L):
                a, b = l_edge
                g_a = [g for g in pending_G if a in g]
                g_b = [g for g in pending_G if b in g]
                for g1 in g_a:
                    for g2 in g_b:
                        if g1 == g2:
                            continue
                        ev_m = meta_G.get(g1) or meta_G.get(g2) or {}
                        res = _try_apply_nci(
                            cur_chroms, l_edge, g1, g2,
                            detail=ev_m.get("detail", ""),
                            evidence=ev_m.get("evidence"),
                        )
                        if res is not None:
                            _record_step(*res)
                            _consume_L(l_edge)
                            _consume_G(g1)
                            _consume_G(g2)
                            progressed = True
                            break
                    if progressed:
                        break
                if progressed:
                    break
            if progressed:
                continue

            # Phase C: 1-Break Terminal Inversion (single-block OR multi-block arm)
            for l_edge in list(active_L):
                l_exts = set(l_edge)
                for g_edge in list(pending_G):
                    if not (l_exts & set(g_edge)):
                        continue
                    ev_m = meta_G.get(g_edge) or {}
                    res = _try_apply_directed_terminal_inversion(
                        cur_chroms, l_edge, g_edge,
                        detail=ev_m.get("detail", ""),
                        evidence=ev_m.get("evidence"),
                    )
                    if res is not None:
                        _record_step(*res)
                        _consume_L(l_edge)
                        _consume_G(g_edge)
                        progressed = True
                        break
                if progressed:
                    break
            if progressed:
                continue

            # Phase D: Chained linear 2-break (resolves 6-cycles & longer alternating paths without shattering)
            pending_G_exts = {e for gj in pending_G for e in gj}
            for g_edge in list(pending_G):
                u, v = g_edge
                l_u = [l for l in active_L if u in l]
                l_v = [l for l in active_L if v in l]
                for l1 in l_u:
                    u_other = l1[1] if l1[0] == u else l1[0]
                    for l2 in l_v:
                        if l1 == l2:
                            continue
                        v_other = l2[1] if l2[0] == v else l2[0]
                        if u_other not in pending_G_exts and v_other not in pending_G_exts:
                            continue
                        ev_m = meta_G.get(g_edge) or {}
                        res = _try_apply_directed_two_break(
                            cur_chroms, l1, l2, g_edge, None,
                            target_ori=target_ori,
                            detail=ev_m.get("detail", ""),
                            evidence=ev_m.get("evidence"),
                        )
                        if res is not None:
                            nc, info, created = res
                            _record_step(nc, info)
                            _consume_L(l1)
                            _consume_L(l2)
                            _consume_G(g_edge)
                            for cj in created:
                                if cj == g_edge:
                                    continue
                                if cj in pending_G:
                                    _consume_G(cj)
                                else:
                                    temp_L.append(cj)
                            progressed = True
                            break
                    if progressed:
                        break
                if progressed:
                    break
            if progressed:
                continue

            # Phase E: Intra-chromosomal Segment Excision (2L/1G on same chromosome)
            for g_edge in list(pending_G):
                u, v = g_edge
                l_u = [l for l in active_L if u in l]
                l_v = [l for l in active_L if v in l]
                for l1 in l_u:
                    for l2 in l_v:
                        if l1 == l2:
                            continue
                        slot_counter[0] += 1
                        ev_m = meta_G.get(g_edge) or {}
                        res = _try_apply_excision(
                            cur_chroms, l1, l2, g_edge, f"s{slot_counter[0]}",
                            detail=ev_m.get("detail", ""),
                            evidence=ev_m.get("evidence"),
                        )
                        if res is not None:
                            _record_step(*res)
                            _consume_L(l1)
                            _consume_L(l2)
                            _consume_G(g_edge)
                            progressed = True
                            break
                    if progressed:
                        break
                if progressed:
                    break
            if progressed:
                continue

            # Phase F: Clean standalone EEJ (untouched ancestral telomeres, so guest chroms assemble before uRTA)
            active_L_exts = {e for lj in active_L for e in lj}
            for g_edge in list(pending_G):
                u, v = g_edge
                if u in active_L_exts or v in active_L_exts:
                    continue
                if u not in orig_free_ends or v not in orig_free_ends:
                    continue
                ev_m = meta_G.get(g_edge) or {}
                fus_dict = {
                    "dir_join": g_edge,
                    "pair": tuple(sorted((u[0], v[0]))),
                    "detail": ev_m.get("detail", ""),
                    "evidence": ev_m.get("evidence") or {},
                }
                res = _try_apply_eej_or_fusion(cur_chroms, fus_dict, is_eej=True, target_ori=target_ori)
                if res is not None:
                    _record_step(*res)
                    _consume_G(g_edge)
                    progressed = True
                    break
            if progressed:
                continue

            # Phase G: 1-Break Terminal Translocation (uRTA: 1L/1G across two chromosomes)
            for l_edge in list(active_L):
                l_exts = set(l_edge)
                for g_edge in list(pending_G):
                    if not (l_exts & set(g_edge)):
                        continue
                    ev_m = meta_G.get(g_edge) or {}
                    res = _try_apply_unbalanced_rta(
                        cur_chroms, l_edge, g_edge,
                        target_ori=target_ori,
                        detail=ev_m.get("detail", ""),
                        evidence=ev_m.get("evidence"),
                    )
                    if res is not None:
                        _record_step(*res)
                        _consume_L(l_edge)
                        _consume_G(g_edge)
                        progressed = True
                        break
                if progressed:
                    break
            if progressed:
                continue

            # Phase H: Remaining EEJ or post-cleavage FUS
            for g_edge in list(pending_G):
                u, v = g_edge
                is_eej = (u in orig_free_ends and v in orig_free_ends)
                ev_m = meta_G.get(g_edge) or {}
                fus_dict = {
                    "dir_join": g_edge,
                    "pair": tuple(sorted((u[0], v[0]))),
                    "detail": ev_m.get("detail", ""),
                    "evidence": ev_m.get("evidence") or {},
                }
                res = _try_apply_eej_or_fusion(cur_chroms, fus_dict, is_eej=is_eej, target_ori=target_ori)
                if res is not None:
                    _record_step(*res)
                    _consume_G(g_edge)
                    progressed = True
                    break
            if progressed:
                continue

            # Phase I: Pure Chromosome Fission (only genuine remaining breaks)
            for l_edge in list(active_L):
                u, v = l_edge
                slot_counter[0] += 1
                ev_m = meta_L.get(l_edge) or {}
                fis_dict = {
                    "dir_join": l_edge,
                    "pair": tuple(sorted((u[0], v[0]))),
                    "detail": ev_m.get("detail", ""),
                    "evidence": ev_m.get("evidence") or {},
                }
                res = _try_apply_fission(cur_chroms, fis_dict, f"s{slot_counter[0]}")
                if res is not None:
                    _record_step(*res)
                    _consume_L(l_edge)
                    progressed = True
                    break
            if progressed:
                continue

            break
    else:
        # Legacy unsigned / partial-orientation fallback path
        rem_fissions = list(fissions)
        rem_fusions = list(fusions)
        term_invs: list[tuple[dict, dict]] = []
        used_fi: set[int] = set()
        used_fu: set[int] = set()
        for fi_i, fis in enumerate(rem_fissions):
            for fu_i, fus in enumerate(rem_fusions):
                if fu_i in used_fu:
                    continue
                if fis["pair"] == fus["pair"] and fis.get("dir_join") and fus.get("dir_join") and fis["dir_join"] != fus["dir_join"]:
                    used_fi.add(fi_i)
                    used_fu.add(fu_i)
                    term_invs.append((fis, fus))
                    break
        rem_fissions = [f for i, f in enumerate(rem_fissions) if i not in used_fi]
        rem_fusions = [f for i, f in enumerate(rem_fusions) if i not in used_fu]

        extra_2breaks, rem_fissions, rem_fusions = _pair_remaining_two_breaks(
            cur_chroms, rem_fissions, rem_fusions
        )
        pending_2breaks = two_breaks + extra_2breaks

        orig_end_chroms: dict[str, set[int]] = {}
        for ci, ch in enumerate(cur_chroms):
            if ch.blocks:
                orig_end_chroms.setdefault(ch.blocks[0].msu_id, set()).add(ci)
                orig_end_chroms.setdefault(ch.blocks[-1].msu_id, set()).add(ci)
        broken_msus = {m for f in rem_fissions for m in f["pair"]}

        pending_term = list(term_invs)
        pending_fis = list(rem_fissions)
        pending_fus = list(rem_fusions)

        for _ in range(128):
            progressed = False

            for idx, (fis, fus) in enumerate(list(pending_term)):
                res = _try_apply_terminal_inversion(cur_chroms, fis, fus)
                if res is not None:
                    _record_step(*res)
                    pending_term.pop(idx)
                    progressed = True
                    break
            if progressed:
                continue

            for want_kind in ("inversion", "rct"):
                for idx, tb in enumerate(list(pending_2breaks)):
                    if tb["kind"] != want_kind:
                        continue
                    res = _try_apply_two_break(cur_chroms, tb, target_ori=target_ori)
                    if res is not None:
                        _record_step(*res)
                        pending_2breaks.pop(idx)
                        progressed = True
                        break
                if progressed:
                    break
            if progressed:
                continue

            for idx, fus in enumerate(list(pending_fus)):
                a, b = fus["pair"]
                ca, cb = orig_end_chroms.get(a, set()), orig_end_chroms.get(b, set())
                is_eej = bool(ca and cb and ca != cb and a not in broken_msus and b not in broken_msus)
                if not is_eej:
                    continue
                res = _try_apply_eej_or_fusion(cur_chroms, fus, is_eej=True, target_ori=target_ori)
                if res is not None:
                    _record_step(*res)
                    pending_fus.pop(idx)
                    progressed = True
                    break
            if progressed:
                continue

            for idx, fis in enumerate(list(pending_fis)):
                slot_counter[0] += 1
                res = _try_apply_fission(cur_chroms, fis, f"s{slot_counter[0]}")
                if res is not None:
                    _record_step(*res)
                    pending_fis.pop(idx)
                    progressed = True
                    break
            if progressed:
                continue

            for idx, fus in enumerate(list(pending_fus)):
                res = _try_apply_eej_or_fusion(cur_chroms, fus, is_eej=False, target_ori=target_ori)
                if res is not None:
                    _record_step(*res)
                    pending_fus.pop(idx)
                    progressed = True
                    break
            if progressed:
                continue

            for idx, tb in enumerate(list(pending_2breaks)):
                res = _try_apply_two_break(cur_chroms, tb, target_ori=target_ori)
                if res is not None:
                    _record_step(*res)
                    pending_2breaks.pop(idx)
                    progressed = True
                    break
            if progressed:
                continue

            break

    # 4. Explicit family losses, followed by unobserved/below-threshold leaf blocks
    loss_fams = [f for lv in losses for f in lv["families"]]
    if loss_fams:
        res = _try_apply_losses(cur_chroms, loss_fams, is_unobserved=False)
        if res is not None:
            _record_step(*res)

    cur_msus = {b.msu_id for ch in cur_chroms for b in ch.blocks if b.status == "present" and b.msu_id != "unknown"}
    child_msus = {b.msu_id for ch in child_chroms for b in ch.blocks if b.status == "present" and b.msu_id != "unknown"}
    unobs_fams = sorted(cur_msus - child_msus)
    if unobs_fams:
        res = _try_apply_losses(cur_chroms, unobs_fams, is_unobserved=True)
        if res is not None:
            _record_step(*res)

    # 5. Align child chromosomes (strand + column order) and finalize
    aligned_child, exact_match = _align_child_to_sim(cur_chroms, child_chroms)
    child_label = str(cnode.get("label") or cid)

    if exact_match and steps:
        # Topology matches 100%! Adopt true child chr_ids, spans, and evidence on the final state.
        for sc, ac in zip(cur_chroms, aligned_child):
            sc.chr_id = ac.chr_id
            sc.telomere_left = ac.telomere_left
            sc.telomere_right = ac.telomere_right
            sc.centromere_msus = list(ac.centromere_msus)
            sc.display_reversed = ac.display_reversed
            if ac.use_explicit_coords and len(sc.blocks) == len(ac.blocks):
                sc.use_explicit_coords = True
                sc.total_span = ac.total_span
                for sb, ab in zip(sc.blocks, ac.blocks):
                    sb.start, sb.end, sb.span = ab.start, ab.end, ab.span
        states[-1] = _serialize_state(len(states) - 1, child_label, "child", cur_chroms)
    elif exact_match and not steps:
        # Conserved branch: single clean step with zero movement!
        for sc, ac in zip(cur_chroms, aligned_child):
            sc.chr_id = ac.chr_id
            sc.telomere_left = ac.telomere_left
            sc.telomere_right = ac.telomere_right
            sc.centromere_msus = list(ac.centromere_msus)
            sc.display_reversed = ac.display_reversed
            if ac.use_explicit_coords and len(sc.blocks) == len(ac.blocks):
                sc.use_explicit_coords = True
                sc.total_span = ac.total_span
                for sb, ab in zip(sc.blocks, ac.blocks):
                    sb.start, sb.end, sb.span = ab.start, ab.end, ab.span
        states.append(_serialize_state(1, child_label, "child", cur_chroms))
        steps.append({
            "step_idx": 0,
            "from_state": 0,
            "to_state": 1,
            "kind": "conserved",
            "title": "Conserved Karyotype",
            "short_label": "CONSERVED",
            "subtitle": f"No structural rearrangements between {pnode.get('label') or pid} and {child_label}",
            "detail": "Chromosome count, block order, and orientations are conserved.",
            "active_msus": [],
            "evidence": {},
            "choreo": {},
        })
    else:
        # Distinguish genuine residual structural rearrangements vs clean assembly coordinate/sub-block projection vs clade block gain
        from_idx = len(states) - 1
        to_idx = len(states)
        states.append(_serialize_state(to_idx, child_label, "child", aligned_child))
        from_by_uid = {
            b["uid"]: (ci, bi, ch["slot_id"], b)
            for ci, ch in enumerate(states[from_idx]["chromosomes"])
            for bi, b in enumerate(ch["blocks"])
        }
        to_chroms = states[to_idx]["chromosomes"]
        real_moved_msus: set[str] = set()
        same_chr_split_msus: set[str] = set()
        cross_chr_split_msus: set[str] = set()
        clade_gain_msus: set[str] = set()
        seen_from_uids: set[str] = set()

        for ci, ch in enumerate(to_chroms):
            to_slot = ch["slot_id"]
            # Track primary block relative order on this homologous chromosome
            prev_primary_bi = -1
            for bi, b in enumerate(ch["blocks"]):
                if b["msu_id"] == "unknown":
                    continue
                prev = from_by_uid.get(b["uid"])
                if prev is not None:
                    seen_from_uids.add(b["uid"])
                    p_ci, p_bi, p_slot, p_blk = prev
                    if p_slot != to_slot or p_blk["ori"] != b["ori"] or p_bi < prev_primary_bi:
                        real_moved_msus.add(b["msu_id"])
                    if p_slot == to_slot:
                        prev_primary_bi = p_bi
                elif b.get("origin") == "split_segment" and b.get("parent_uid") in from_by_uid:
                    p_slot = from_by_uid[b["parent_uid"]][2]
                    if p_slot == to_slot:
                        same_chr_split_msus.add(b["msu_id"])
                    else:
                        cross_chr_split_msus.add(b["msu_id"])
                        real_moved_msus.add(b["msu_id"])
                elif b.get("origin") == "clade_gain":
                    clade_gain_msus.add(b["msu_id"])
                else:
                    real_moved_msus.add(b["msu_id"])

        for uid, (_, _, _, b) in from_by_uid.items():
            if uid not in seen_from_uids and b["msu_id"] != "unknown":
                real_moved_msus.add(b["msu_id"])

        if not real_moved_msus and clade_gain_msus and not same_chr_split_msus:
            g_sorted = sorted(clade_gain_msus)
            lbl = ", ".join(g_sorted[:4]) + (f" +{len(g_sorted) - 4}" if len(g_sorted) > 4 else "")
            steps.append({
                "step_idx": len(steps),
                "from_state": from_idx,
                "to_state": to_idx,
                "kind": "gain",
                "title": "Clade Block Recruitment",
                "short_label": "GAIN",
                "subtitle": f"Clade-specific block(s) recruited in {child_label}: {lbl}",
                "detail": f"Newly recruited clade-partial block(s): {', '.join(g_sorted)}",
                "active_msus": g_sorted,
                "evidence": {},
                "choreo": {"moved_count": 0, "gain_count": len(g_sorted), "split_count": 0},
            })
        elif not real_moved_msus and not clade_gain_msus:
            split_sorted = sorted(same_chr_split_msus)
            steps.append({
                "step_idx": len(steps),
                "from_state": from_idx,
                "to_state": to_idx,
                "kind": "reconcile",
                "title": "Observed Assembly Coordinates",
                "short_label": "ALIGN",
                "subtitle": (
                    f"Projecting onto {child_label} coordinates ({len(split_sorted)} local boundary sub-run(s))"
                    if split_sorted
                    else f"Projecting onto observed {child_label} chromosome coordinates"
                ),
                "detail": (
                    f"Macro-block order and orientations conserved; projecting onto {child_label} assembly coordinates"
                    + (f" with {len(split_sorted)} local split sub-run(s): {', '.join(split_sorted[:6])}" if split_sorted else "")
                ),
                "active_msus": split_sorted,
                "evidence": {},
                "choreo": {"moved_count": 0, "split_count": len(split_sorted), "gain_count": 0},
            })
        else:
            all_active = sorted(real_moved_msus | clade_gain_msus)
            detail_parts = [f"{len(real_moved_msus)} block(s) undergo residual rearrangement or copy-number change"]
            if cross_chr_split_msus:
                detail_parts.append(f"{len(cross_chr_split_msus)} inter-chromosomal split block(s)")
            if clade_gain_msus:
                detail_parts.append(f"{len(clade_gain_msus)} clade-recruited block(s)")
            steps.append({
                "step_idx": len(steps),
                "from_state": from_idx,
                "to_state": to_idx,
                "kind": "reconcile",
                "title": "Residual Complex Rearrangement",
                "short_label": "COMPLEX",
                "subtitle": f"Reconciling remaining multi-break / split differences into {child_label}",
                "detail": "; ".join(detail_parts) + f" into {child_label}",
                "active_msus": all_active,
                "evidence": {},
                "choreo": {
                    "moved_count": len(real_moved_msus),
                    "split_count": len(same_chr_split_msus) + len(cross_chr_split_msus),
                    "gain_count": len(clade_gain_msus),
                },
            })

    counts = Counter(st["kind"] for st in steps)
    return {
        "branch_idx": branch_idx,
        "parent": pid,
        "child": cid,
        "parent_label": str(pnode.get("label") or pid),
        "child_label": child_label,
        "summary_label": str(branch.get("summary_label") or ""),
        "coupled_summary_label": str(branch.get("coupled_summary_label") or ""),
        "has_wgd": bool(branch.get("has_wgd")),
        "event_counts": dict(sorted(counts.items())),
        "states": states,
        "steps": steps,
    }


def build_filmstrip_storyboard(payload: dict) -> dict[str, Any]:
    """Compile all branches in a ``window.KARYO`` payload into animated scenes."""
    nodes = payload.get("nodes") or {}
    branches = payload.get("branches") or []
    scenes = [
        _compile_branch(idx, branch, nodes)
        for idx, branch in enumerate(branches)
    ]

    # Pick the most illustrative default branch: prefer clean branches showcasing
    # RCT / Inversion / EEJ / WGD diversity.
    def _branch_interest(sc: dict) -> tuple[int, int, int, int, int]:
        ec = sc.get("event_counts") or {}
        has_rct_or_inv = 1 if (ec.get("rct", 0) or ec.get("inversion", 0)) else 0
        distinct_hero = sum(
            1 for k in ("rct", "inversion", "eej", "wgd") if ec.get(k, 0) > 0
        )
        hero_score = (
            4 * ec.get("rct", 0)
            + 4 * ec.get("inversion", 0)
            + 2 * ec.get("eej", 0)
            + 2 * ec.get("wgd", 0)
        )
        clean = 1 if (hero_score > 0 and ec.get("reconcile", 0) == 0) else 0
        moderate = 1 if 1 <= len(sc.get("steps") or []) <= 6 else 0
        return (clean, has_rct_or_inv, distinct_hero, moderate, hero_score)

    default_branch = (
        max(scenes, key=_branch_interest)["branch_idx"] if scenes else 0
    )
    return {
        "version": 2,
        "default_branch": default_branch,
        "scenes": scenes,
    }


__all__ = ["build_filmstrip_storyboard"]
