#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Order-based junction classification over anchor columns (ARCHITECTURE §2.0, §2.5)."""

from __future__ import annotations

from bisect import bisect_left, insort
from collections import Counter, defaultdict
from collections.abc import Iterator, Mapping
from dataclasses import dataclass, field

from pancake.multigenome.memprobe import probe
from pancake.multigenome.model import GeneKey, Panel, RawBlock, block_loci
from pancake.multigenome.profile import ColumnModel
from pancake.multigenome.tree import SpeciesTree

Locus = tuple[str, str]


@dataclass(frozen=True, slots=True)
class Occurrence:
    column: int
    genes: tuple[GeneKey, ...]
    start_order: int
    end_order: int


class _LayoutIndexView(Mapping[tuple[Locus, int], list[int]]):
    """Read-only view exposing ``(locus, col) -> list[int]`` over compact per-locus maps."""

    __slots__ = ("_pos_by_locus",)

    def __init__(self, pos_by_locus: dict[Locus, dict[int, int | list[int]]]) -> None:
        self._pos_by_locus = pos_by_locus

    def __getitem__(self, key: tuple[Locus, int]) -> list[int]:
        locus, col = key
        loc_map = self._pos_by_locus.get(locus)
        if loc_map is None or col not in loc_map:
            raise KeyError(key)
        val = loc_map[col]
        return [val] if type(val) is int else val

    def __contains__(self, key: object) -> bool:
        if type(key) is not tuple or len(key) != 2:
            return False
        locus, col = key
        loc_map = self._pos_by_locus.get(locus)
        return loc_map is not None and col in loc_map

    def get(self, key: tuple[Locus, int], default=None):
        locus, col = key
        loc_map = self._pos_by_locus.get(locus)
        if loc_map is None:
            return default
        val = loc_map.get(col)
        if val is None:
            return default
        return [val] if type(val) is int else val

    def __iter__(self) -> Iterator[tuple[Locus, int]]:
        for locus, loc_map in self._pos_by_locus.items():
            for col in loc_map:
                yield (locus, col)

    def __len__(self) -> int:
        return sum(len(d) for d in self._pos_by_locus.values())


class Layout:
    """Collapsed occurrences of every locus and indexes for order-cut testing."""

    def __init__(self, sequences: dict[Locus, list[tuple[int, GeneKey, int]]]):
        self.sequence: dict[Locus, list[Occurrence]] = {}
        self.columns: dict[Locus, frozenset[int]] = {}
        self._pos_by_locus: dict[Locus, dict[int, int | list[int]]] = {}
        self._loci_by_genome: dict[str, dict[int, Locus | list[Locus]]] = {}
        self._g_col_occ_count: dict[str, dict[int, int]] = {}
        self._dup_sets: dict[str, set[int]] = {}
        self.genomes = sorted({loc[0] for loc, placed in sequences.items() if placed})
        pos_by_locus = self._pos_by_locus
        loci_by_genome = self._loci_by_genome
        g_col_occ_count = self._g_col_occ_count
        g_dups = self._dup_sets
        for g in self.genomes:
            loci_by_genome[g] = {}
            g_col_occ_count[g] = {}
            g_dups[g] = set()
        self._multi_cols_by_locus: dict[Locus, dict[int, int]] = {}
        _Occ = Occurrence
        for locus in sorted(sequences):
            placed = sequences[locus]
            if not placed:
                continue
            occs: list[Occurrence] = []
            append_occ = occs.append
            prev_col = -1
            for col, gene, order in placed:
                if prev_col == col:
                    last = occs[-1]
                    occs[-1] = _Occ(col, last.genes + (gene,), last.start_order, order)
                else:
                    append_occ(_Occ(col, (gene,), order, order))
                    prev_col = col
            self.sequence[locus] = occs
            genome = locus[0]
            g_map = loci_by_genome[genome]
            g_cnt = g_col_occ_count[genome]
            g_dup = g_dups[genome]
            loc_pos: dict[int, int | list[int]] = {}
            loc_multi: dict[int, int] = {}
            for pos, occ in enumerate(occs):
                col = occ.column
                prev_pos = loc_pos.get(col)
                if prev_pos is None:
                    loc_pos[col] = pos
                    prev_loc = g_map.get(col)
                    if prev_loc is None:
                        g_map[col] = locus
                    elif type(prev_loc) is list:
                        prev_loc.append(locus)
                    else:
                        g_map[col] = [prev_loc, locus]
                elif type(prev_pos) is int:
                    loc_pos[col] = [prev_pos, pos]
                    loc_multi[col] = 2
                else:
                    prev_pos.append(pos)
                    loc_multi[col] = len(prev_pos)
                new_cnt = g_cnt.get(col, 0) + 1
                g_cnt[col] = new_cnt
                if new_cnt == 2:
                    g_dup.add(col)
            pos_by_locus[locus] = loc_pos
            if loc_multi:
                self._multi_cols_by_locus[locus] = loc_multi
            self.columns[locus] = frozenset(loc_pos)
        self.index: Mapping[tuple[Locus, int], list[int]] = _LayoutIndexView(pos_by_locus)
        self.genome_columns = {g: frozenset(m) for g, m in loci_by_genome.items()}
        self._dup_columns = {g: frozenset(d) for g, d in g_dups.items()}
        self._dup_prefix: dict[Locus, list[int]] = {}
        for locus, occs in self.sequence.items():
            self._dup_prefix[locus] = self._build_dup_prefix(
                occs, self._dup_columns.get(locus[0], frozenset())
            )
        by_col: dict[int, dict[tuple[int, int], int]] = {}
        for occs in self.sequence.values():
            self._add_by_col(by_col, occs)
        self._by_col = by_col
        majority_nbrs: dict[int, frozenset[int]] = {}
        for col, ctxs in by_col.items():
            nbrs = self._majority_from_ctxs(ctxs)
            if nbrs is not None:
                majority_nbrs[col] = nbrs
        self._majority_nbrs = majority_nbrs
        self._odd_candidates_by_locus: dict[Locus, list[int]] = {}
        for locus, occs in self.sequence.items():
            cands = self._compute_locus_odd_candidates(occs)
            if cands:
                self._odd_candidates_by_locus[locus] = cands
        self._defects, self._defects_by_locus = self._resolve_defects_from_candidates()
        self._visible_cache: dict = {}
        self._between_cache: dict = {}
        if probe.enabled:
            probe.sample(
                "layout:init",
                loci=len(self.sequence),
                occurrences=sum(len(occs) for occs in self.sequence.values()),
                index_entries=sum(len(d) for d in pos_by_locus.values()),
                where_entries=sum(len(d) for d in loci_by_genome.values()),
                genome_col_entries=sum(len(v) for v in self.genome_columns.values()),
                majority_cols=len(self._majority_nbrs),
                defects=len(self._defects),
            )

    @staticmethod
    def _build_dup_prefix(occs: list[Occurrence], dup_cols: frozenset[int]) -> list[int]:
        prefix = [0] * (len(occs) + 1)
        if dup_cols:
            acc = 0
            for idx, occ in enumerate(occs):
                if occ.column in dup_cols:
                    acc += 1
                prefix[idx + 1] = acc
        return prefix

    @staticmethod
    def _add_by_col(
        by_col: dict[int, dict[tuple[int, int], int]],
        occs: list[Occurrence],
        changed: set[int] | None = None,
    ) -> None:
        n = len(occs)
        if n < 3:
            return
        c_prev = occs[0].column
        c_cur = occs[1].column
        for p in range(1, n - 1):
            c_next = occs[p + 1].column
            pair = (c_prev, c_next) if c_prev <= c_next else (c_next, c_prev)
            ctxs = by_col.get(c_cur)
            if ctxs is None:
                by_col[c_cur] = {pair: 1}
            else:
                new_cnt = ctxs.get(pair, 0) + 1
                ctxs[pair] = new_cnt
                if changed is not None and new_cnt == 2:
                    changed.add(c_cur)
            c_prev = c_cur
            c_cur = c_next

    @staticmethod
    def _sub_by_col(
        by_col: dict[int, dict[tuple[int, int], int]],
        occs: list[Occurrence],
        changed: set[int],
    ) -> None:
        n = len(occs)
        if n < 3:
            return
        c_prev = occs[0].column
        c_cur = occs[1].column
        for p in range(1, n - 1):
            c_next = occs[p + 1].column
            pair = (c_prev, c_next) if c_prev <= c_next else (c_next, c_prev)
            ctxs = by_col[c_cur]
            old_cnt = ctxs[pair]
            if old_cnt == 1:
                del ctxs[pair]
                if not ctxs:
                    del by_col[c_cur]
            else:
                ctxs[pair] = old_cnt - 1
                if old_cnt == 2:
                    changed.add(c_cur)
            c_prev = c_cur
            c_cur = c_next

    @staticmethod
    def _diff_by_col(
        by_col: dict[int, dict[tuple[int, int], int]],
        old_occs: list[Occurrence],
        new_occs: list[Occurrence],
        changed: set[int],
    ) -> None:
        no = len(old_occs)
        nn = len(new_occs)
        if no < 3:
            if nn >= 3:
                Layout._add_by_col(by_col, new_occs, changed)
            return
        if nn < 3:
            Layout._sub_by_col(by_col, old_occs, changed)
            return
        i = 1
        j = 1
        no1 = no - 1
        nn1 = nn - 1
        while i < no1 and j < nn1:
            oi = old_occs[i]
            nj = new_occs[j]
            os = oi.start_order
            ns = nj.start_order
            if os == ns:
                oc = oi.column
                nc = nj.column
                if (
                    oc == nc
                    and old_occs[i - 1].column == new_occs[j - 1].column
                    and old_occs[i + 1].column == new_occs[j + 1].column
                ):
                    i += 1
                    j += 1
                    continue
                c_prev = old_occs[i - 1].column
                c_next = old_occs[i + 1].column
                pair = (c_prev, c_next) if c_prev <= c_next else (c_next, c_prev)
                ctxs = by_col[oc]
                old_cnt = ctxs[pair]
                if old_cnt == 1:
                    del ctxs[pair]
                    if not ctxs:
                        del by_col[oc]
                else:
                    ctxs[pair] = old_cnt - 1
                    if old_cnt == 2:
                        changed.add(oc)
                c_prev = new_occs[j - 1].column
                c_next = new_occs[j + 1].column
                pair = (c_prev, c_next) if c_prev <= c_next else (c_next, c_prev)
                ctxs = by_col.get(nc)
                if ctxs is None:
                    by_col[nc] = {pair: 1}
                else:
                    new_cnt = ctxs.get(pair, 0) + 1
                    ctxs[pair] = new_cnt
                    if new_cnt == 2:
                        changed.add(nc)
                i += 1
                j += 1
            elif os < ns:
                oc = oi.column
                c_prev = old_occs[i - 1].column
                c_next = old_occs[i + 1].column
                pair = (c_prev, c_next) if c_prev <= c_next else (c_next, c_prev)
                ctxs = by_col[oc]
                old_cnt = ctxs[pair]
                if old_cnt == 1:
                    del ctxs[pair]
                    if not ctxs:
                        del by_col[oc]
                else:
                    ctxs[pair] = old_cnt - 1
                    if old_cnt == 2:
                        changed.add(oc)
                i += 1
            else:
                nc = nj.column
                c_prev = new_occs[j - 1].column
                c_next = new_occs[j + 1].column
                pair = (c_prev, c_next) if c_prev <= c_next else (c_next, c_prev)
                ctxs = by_col.get(nc)
                if ctxs is None:
                    by_col[nc] = {pair: 1}
                else:
                    new_cnt = ctxs.get(pair, 0) + 1
                    ctxs[pair] = new_cnt
                    if new_cnt == 2:
                        changed.add(nc)
                j += 1
        while i < no1:
            oc = old_occs[i].column
            c_prev = old_occs[i - 1].column
            c_next = old_occs[i + 1].column
            pair = (c_prev, c_next) if c_prev <= c_next else (c_next, c_prev)
            ctxs = by_col[oc]
            old_cnt = ctxs[pair]
            if old_cnt == 1:
                del ctxs[pair]
                if not ctxs:
                    del by_col[oc]
            else:
                ctxs[pair] = old_cnt - 1
                if old_cnt == 2:
                    changed.add(oc)
            i += 1
        while j < nn1:
            nc = new_occs[j].column
            c_prev = new_occs[j - 1].column
            c_next = new_occs[j + 1].column
            pair = (c_prev, c_next) if c_prev <= c_next else (c_next, c_prev)
            ctxs = by_col.get(nc)
            if ctxs is None:
                by_col[nc] = {pair: 1}
            else:
                new_cnt = ctxs.get(pair, 0) + 1
                ctxs[pair] = new_cnt
                if new_cnt == 2:
                    changed.add(nc)
            j += 1

    @staticmethod
    def _majority_from_ctxs(ctxs: dict[tuple[int, int], int] | None) -> frozenset[int] | None:
        if not ctxs:
            return None
        nbrs: set[int] = set()
        for (a, b), count in ctxs.items():
            if count >= 2:
                nbrs.add(a)
                nbrs.add(b)
        return frozenset(nbrs) if nbrs else None

    def _compute_locus_odd_candidates(self, occs: list[Occurrence]) -> list[int]:
        n = len(occs)
        if n < 3:
            return []
        recurrent_nbrs = self._majority_nbrs
        odd = [False] * n
        for pos in range(1, n - 1):
            nbrs = recurrent_nbrs.get(occs[pos].column)
            if (
                nbrs is not None
                and occs[pos - 1].column not in nbrs
                and occs[pos + 1].column not in nbrs
            ):
                odd[pos] = True
        cands: list[int] = []
        for pos in range(1, n - 1):
            if not odd[pos] or odd[pos - 1] or odd[pos + 1]:
                continue
            occ = occs[pos]
            left, right = occs[pos - 1], occs[pos + 1]
            if occ.start_order - left.end_order != 1 or right.start_order - occ.end_order != 1:
                continue
            ln = recurrent_nbrs.get(left.column)
            rn = recurrent_nbrs.get(right.column)
            if ln is None or rn is None:
                continue
            if not (right.column in ln and left.column in rn):
                small, large = (ln, rn) if len(ln) <= len(rn) else (rn, ln)
                ocol = occ.column
                if not any(c != ocol and c in large for c in small):
                    continue
            cands.append(pos)
        return cands

    def _resolve_defects_from_candidates(
        self,
    ) -> tuple[frozenset[tuple[Locus, int]], dict[Locus, frozenset[int]]]:
        defects: set[tuple[Locus, int]] = set()
        by_locus: dict[Locus, frozenset[int]] = {}
        seq = self.sequence
        for locus, cands in self._odd_candidates_by_locus.items():
            occs = seq[locus]
            loc_defs: list[int] = []
            for pos in cands:
                if not self._closely_between_elsewhere(
                    locus, occs[pos - 1].column, occs[pos].column, occs[pos + 1].column
                ):
                    defects.add((locus, pos))
                    loc_defs.append(pos)
            if loc_defs:
                by_locus[locus] = frozenset(loc_defs)
        return frozenset(defects), by_locus

    def apply_dirty(
        self,
        sequences: dict[Locus, list[tuple[int, GeneKey, int]]],
        dirty_loci: frozenset[Locus],
    ) -> None:
        """Update this Layout in place for ``dirty_loci`` (exact parity with fresh Layout)."""
        if not dirty_loci:
            return
        pos_by_locus = self._pos_by_locus
        loci_by_genome = self._loci_by_genome
        g_col_occ_count = self._g_col_occ_count
        g_dups = self._dup_sets
        multi_by_locus = self._multi_cols_by_locus
        by_col = self._by_col
        _Occ = Occurrence
        dirty_genomes: set[str] = set()
        changed_majority_cols: set[int] = set()
        genomes_changed = False

        for locus in sorted(dirty_loci):
            genome = locus[0]
            dirty_genomes.add(genome)
            old_occs = self.sequence.get(locus)
            placed = sequences.get(locus)

            if not placed:
                if old_occs is not None:
                    self._sub_by_col(by_col, old_occs, changed_majority_cols)
                    old_pos = pos_by_locus.pop(locus)
                    multi_by_locus.pop(locus, None)
                    g_map = loci_by_genome[genome]
                    g_cnt = g_col_occ_count[genome]
                    g_dup = g_dups[genome]
                    for col, val in old_pos.items():
                        cnt_drop = 1 if type(val) is int else len(val)
                        rem = g_cnt[col] - cnt_drop
                        if rem <= 0:
                            del g_cnt[col]
                            g_dup.discard(col)
                        else:
                            g_cnt[col] = rem
                            if rem < 2:
                                g_dup.discard(col)
                        entry = g_map[col]
                        if type(entry) is list:
                            entry.remove(locus)
                            if len(entry) == 1:
                                g_map[col] = entry[0]
                        else:
                            del g_map[col]
                    del self.sequence[locus]
                    del self.columns[locus]
                    self._dup_prefix.pop(locus, None)
                    self._odd_candidates_by_locus.pop(locus, None)
                continue

            occs: list[Occurrence] = []
            append_occ = occs.append
            prev_col = -1
            for col, gene, order in placed:
                if prev_col == col:
                    last = occs[-1]
                    occs[-1] = _Occ(col, last.genes + (gene,), last.start_order, order)
                else:
                    append_occ(_Occ(col, (gene,), order, order))
                    prev_col = col
            loc_pos: dict[int, int | list[int]] = {}
            loc_multi: dict[int, int] = {}
            for pos, occ in enumerate(occs):
                col = occ.column
                prev_pos = loc_pos.get(col)
                if prev_pos is None:
                    loc_pos[col] = pos
                elif type(prev_pos) is int:
                    loc_pos[col] = [prev_pos, pos]
                    loc_multi[col] = 2
                else:
                    prev_pos.append(pos)
                    loc_multi[col] = len(prev_pos)

            self.sequence[locus] = occs
            if old_occs is None:
                if genome not in loci_by_genome:
                    loci_by_genome[genome] = {}
                    g_col_occ_count[genome] = {}
                    g_dups[genome] = set()
                    genomes_changed = True
                g_map = loci_by_genome[genome]
                g_cnt = g_col_occ_count[genome]
                g_dup = g_dups[genome]
                for col, val in loc_pos.items():
                    prev_loc = g_map.get(col)
                    if prev_loc is None:
                        g_map[col] = locus
                    elif type(prev_loc) is list:
                        insort(prev_loc, locus)
                    else:
                        g_map[col] = [prev_loc, locus] if prev_loc < locus else [locus, prev_loc]
                    add_cnt = 1 if type(val) is int else len(val)
                    new_cnt = g_cnt.get(col, 0) + add_cnt
                    g_cnt[col] = new_cnt
                    if new_cnt >= 2:
                        g_dup.add(col)
                pos_by_locus[locus] = loc_pos
                if loc_multi:
                    multi_by_locus[locus] = loc_multi
                self.columns[locus] = frozenset(loc_pos)
                self._add_by_col(by_col, occs, changed_majority_cols)
                continue

            old_pos = pos_by_locus[locus]
            old_multi = multi_by_locus.get(locus)
            g_map = loci_by_genome[genome]
            g_cnt = g_col_occ_count[genome]
            g_dup = g_dups[genome]
            # Only touch g_map / g_cnt for columns removed, added, or count-changed
            for col in old_pos.keys() - loc_pos.keys():
                old_val = old_pos[col]
                cnt_drop = 1 if type(old_val) is int else len(old_val)
                rem = g_cnt[col] - cnt_drop
                if rem <= 0:
                    del g_cnt[col]
                    g_dup.discard(col)
                else:
                    g_cnt[col] = rem
                    if rem < 2:
                        g_dup.discard(col)
                entry = g_map[col]
                if type(entry) is list:
                    entry.remove(locus)
                    if len(entry) == 1:
                        g_map[col] = entry[0]
                else:
                    del g_map[col]
            for col in loc_pos.keys() - old_pos.keys():
                prev_loc = g_map.get(col)
                if prev_loc is None:
                    g_map[col] = locus
                elif type(prev_loc) is list:
                    insort(prev_loc, locus)
                else:
                    g_map[col] = [prev_loc, locus] if prev_loc < locus else [locus, prev_loc]
                val = loc_pos[col]
                add_cnt = 1 if type(val) is int else len(val)
                new_cnt = g_cnt.get(col, 0) + add_cnt
                g_cnt[col] = new_cnt
                if new_cnt >= 2:
                    g_dup.add(col)
            if old_multi or loc_multi:
                if old_multi and loc_multi:
                    mcols = old_multi.keys() | loc_multi.keys()
                elif old_multi:
                    mcols = old_multi.keys()
                else:
                    mcols = loc_multi.keys()
                for col in mcols:
                    if col not in old_pos or col not in loc_pos:
                        continue
                    old_c = old_multi.get(col, 1) if old_multi else 1
                    new_c = loc_multi.get(col, 1) if loc_multi else 1
                    if old_c != new_c:
                        rem = g_cnt[col] + (new_c - old_c)
                        g_cnt[col] = rem
                        if rem >= 2:
                            g_dup.add(col)
                        else:
                            g_dup.discard(col)
            pos_by_locus[locus] = loc_pos
            if loc_multi:
                multi_by_locus[locus] = loc_multi
            elif old_multi is not None:
                del multi_by_locus[locus]
            if len(old_pos) != len(loc_pos) or old_pos.keys() != loc_pos.keys():
                self.columns[locus] = frozenset(loc_pos)
            self._diff_by_col(by_col, old_occs, occs, changed_majority_cols)

        # Keep deterministic sorted insertion order on self.sequence when new loci appear
        for genome in dirty_genomes:
            g_map = loci_by_genome.get(genome)
            if not g_map:
                loci_by_genome.pop(genome, None)
                g_col_occ_count.pop(genome, None)
                g_dups.pop(genome, None)
                self.genome_columns.pop(genome, None)
                self._dup_columns.pop(genome, None)
                genomes_changed = True
                continue
            self.genome_columns[genome] = frozenset(g_map)
            old_dup = self._dup_columns.get(genome, frozenset())
            new_dup = frozenset(g_dups[genome])
            self._dup_columns[genome] = new_dup
            if new_dup != old_dup:
                for loc, occs in self.sequence.items():
                    if loc[0] == genome:
                        self._dup_prefix[loc] = self._build_dup_prefix(occs, new_dup)
            else:
                for loc in dirty_loci:
                    if loc[0] == genome and loc in self.sequence:
                        self._dup_prefix[loc] = self._build_dup_prefix(self.sequence[loc], new_dup)
        if genomes_changed:
            self.genomes = sorted(loci_by_genome)

        # Update _majority_nbrs only for columns whose pair counts crossed 1 <-> 2
        actual_majority_changed: set[int] = set()
        majority_nbrs = self._majority_nbrs
        for col in changed_majority_cols:
            old_nbrs = majority_nbrs.get(col)
            new_nbrs = self._majority_from_ctxs(by_col.get(col))
            if new_nbrs != old_nbrs:
                actual_majority_changed.add(col)
                if new_nbrs is None:
                    majority_nbrs.pop(col, None)
                else:
                    majority_nbrs[col] = new_nbrs

        # Recompute odd candidates on dirty loci + loci containing majority-changed columns
        recheck_loci: set[Locus] = {loc for loc in dirty_loci if loc in self.sequence}
        if actual_majority_changed:
            for col in actual_majority_changed:
                for g_map in loci_by_genome.values():
                    entry = g_map.get(col)
                    if entry is None:
                        continue
                    if type(entry) is list:
                        recheck_loci.update(entry)
                    else:
                        recheck_loci.add(entry)
        for loc in recheck_loci:
            cands = self._compute_locus_odd_candidates(self.sequence[loc])
            if cands:
                self._odd_candidates_by_locus[loc] = cands
            else:
                self._odd_candidates_by_locus.pop(loc, None)
        self._defects, self._defects_by_locus = self._resolve_defects_from_candidates()
        if self._visible_cache:
            valid_vis = set(self.genome_columns.values())
            self._visible_cache = {
                k: v for k, v in self._visible_cache.items()
                if k[0] not in dirty_loci and k[1] in valid_vis
            }
        self._between_cache.clear()
        if probe.enabled:
            probe.sample(
                "layout:init",
                loci=len(self.sequence),
                occurrences=sum(len(occs) for occs in self.sequence.values()),
                index_entries=sum(len(d) for d in pos_by_locus.values()),
                where_entries=sum(len(d) for d in loci_by_genome.values()),
                genome_col_entries=sum(len(v) for v in self.genome_columns.values()),
                majority_cols=len(self._majority_nbrs),
                defects=len(self._defects),
            )

    def release_incremental_state(self) -> None:
        """Drop incremental-only update tables after backbone convergence."""
        self._by_col = {}
        self._g_col_occ_count = {}
        self._dup_sets = {}
        self._multi_cols_by_locus = {}
        self._odd_candidates_by_locus = {}
        self._visible_cache.clear()
        self._between_cache.clear()

    def is_odd_at(self, locus: Locus, position: int) -> bool:
        seq = self.sequence[locus]
        if position <= 0 or position + 1 >= len(seq):
            return False
        nbrs = self._majority_nbrs.get(seq[position].column)
        return (
            nbrs is not None
            and seq[position - 1].column not in nbrs
            and seq[position + 1].column not in nbrs
        )

    def _closely_between_elsewhere(
        self, locus: Locus, left_col: int, col: int, right_col: int, *, max_span: int = 5
    ) -> bool:
        genome = locus[0]
        pos_by_locus = self._pos_by_locus
        for other, g_map in self._loci_by_genome.items():
            if other == genome:
                continue
            targets = g_map.get(col)
            if targets is None:
                continue
            target_iter = targets if type(targets) is list else (targets,)
            for target in target_iter:
                loc_pos = pos_by_locus[target]
                l_val = loc_pos.get(left_col)
                if l_val is None:
                    continue
                r_val = loc_pos.get(right_col)
                if r_val is None:
                    continue
                c_val = loc_pos[col]
                l_pos = (l_val,) if type(l_val) is int else l_val
                r_pos = (r_val,) if type(r_val) is int else r_val
                c_pos = (c_val,) if type(c_val) is int else c_val
                for lp in l_pos:
                    for rp in r_pos:
                        lo, hi = (lp, rp) if lp < rp else (rp, lp)
                        if hi - lo <= max_span and any(lo < m < hi for m in c_pos):
                            return True
        return False

    def _isolated_defects(self) -> frozenset[tuple[Locus, int]]:
        recurrent_nbrs = self._majority_nbrs
        defects: set[tuple[Locus, int]] = set()
        for locus, occs in self.sequence.items():
            n = len(occs)
            if n < 3:
                continue
            odd = [False] * n
            for pos in range(1, n - 1):
                nbrs = recurrent_nbrs.get(occs[pos].column)
                if (
                    nbrs is not None
                    and occs[pos - 1].column not in nbrs
                    and occs[pos + 1].column not in nbrs
                ):
                    odd[pos] = True
            for pos in range(1, n - 1):
                if not odd[pos] or odd[pos - 1] or odd[pos + 1]:
                    continue
                occ = occs[pos]
                left, right = occs[pos - 1], occs[pos + 1]
                if occ.start_order - left.end_order != 1 or right.start_order - occ.end_order != 1:
                    continue
                ln = recurrent_nbrs.get(left.column)
                rn = recurrent_nbrs.get(right.column)
                if ln is None or rn is None:
                    continue
                if not (right.column in ln and left.column in rn):
                    small, large = (ln, rn) if len(ln) <= len(rn) else (rn, ln)
                    ocol = occ.column
                    if not any(c != ocol and c in large for c in small):
                        continue
                if not self._closely_between_elsewhere(locus, left.column, occ.column, right.column):
                    defects.add((locus, pos))
        return frozenset(defects)

    def is_defect_at(self, locus: Locus, position: int) -> bool:
        return (locus, position) in self._defects

    def is_defect(self, locus: Locus, column: int) -> bool:
        loc_defects = self._defects_by_locus.get(locus)
        if not loc_defects:
            return False
        loc_pos = self._pos_by_locus.get(locus)
        if loc_pos is None:
            return False
        val = loc_pos.get(column)
        if val is None:
            return False
        if type(val) is int:
            return val in loc_defects
        return all(p in loc_defects for p in val)

    def loci_with(self, genome: str, column: int) -> list[Locus]:
        g_map = self._loci_by_genome.get(genome)
        if g_map is None:
            return []
        entry = g_map.get(column)
        if entry is None:
            return []
        return entry if type(entry) is list else [entry]

    def _visible_positions(self, locus: Locus, visible: frozenset[int]) -> tuple[int, ...]:
        """Original positions of the locus's occurrences visible under ``visible``."""
        key = (locus, visible)
        cached = self._visible_cache.get(key)
        if cached is None:
            cached = tuple(pos for pos, occ in enumerate(self.sequence[locus]) if occ.column in visible)
            self._visible_cache[key] = cached
        return cached

    def duplicated_near(self, locus: Locus, position: int, window: int = 3) -> bool:
        prefix = self._dup_prefix[locus]
        lo = max(0, position - window + 1)
        hi = min(len(prefix) - 1, position + 1 + window)
        return prefix[hi] > prefix[lo]

    def context(self, locus: Locus, position: int) -> tuple[int | None, int | None]:
        seq = self.sequence[locus]
        return (
            seq[position - 1].column if position > 0 else None,
            seq[position + 1].column if position + 1 < len(seq) else None,
        )

    def preserved_at(
        self, locus: Locus, first: int, second: int, visible: set[int] | frozenset[int]
    ) -> bool:
        """Ordered adjacency of ``first, second`` in the locus's visible projection.

        Matches the original projected-adjacency construction exactly: consecutive
        visible occurrences are stored in both orders, while an invisible
        occurrence is stored only as ``(invisible, visible)`` against each
        flanking visible column.
        """
        loc_pos = self._pos_by_locus[locus]
        first_val = loc_pos[first]
        second_val = loc_pos[second]
        if second not in visible:
            return False
        seq = self.sequence[locus]
        if type(first_val) is int and type(second_val) is int:
            if first_val == second_val:
                return False
            lo, hi = (first_val, second_val) if first_val < second_val else (second_val, first_val)
            gap = hi - lo
            if gap == 1:
                return True
            if gap <= 64:
                for p in range(lo + 1, hi):
                    if seq[p].column in visible:
                        return False
                return True
            vis = visible if type(visible) is frozenset else frozenset(visible)
            orig_pos = self._visible_positions(locus, vis)
            return bisect_left(orig_pos, hi) == bisect_left(orig_pos, lo + 1)
        first_pos = (first_val,) if type(first_val) is int else first_val
        second_pos = (second_val,) if type(second_val) is int else second_val
        orig_pos: tuple[int, ...] | None = None
        for lp in first_pos:
            for rp in second_pos:
                if lp == rp:
                    continue
                lo, hi = (lp, rp) if lp < rp else (rp, lp)
                gap = hi - lo
                if gap == 1:
                    return True
                if gap <= 64:
                    for p in range(lo + 1, hi):
                        if seq[p].column in visible:
                            break
                    else:
                        return True
                    continue
                if orig_pos is None:
                    vis = visible if type(visible) is frozenset else frozenset(visible)
                    orig_pos = self._visible_positions(locus, vis)
                if bisect_left(orig_pos, hi) == bisect_left(orig_pos, lo + 1):
                    return True
        return False

    def _preserved_or_blockers(
        self, locus: Locus, first: int, second: int, visible: frozenset[int]
    ) -> tuple[int, ...] | None:
        """Return ``None`` if ``(first, second)`` is preserved on ``locus`` under ``visible``.

        Otherwise return a tuple containing one blocking visible column per
        ``(lp, rp)`` occurrence pair (guaranteed non-empty when ``first != second``
        and ``second in visible``). As long as none of these blocking columns is
        modified, ``preserved_at(locus, first, second, visible)`` stays ``False``.
        """
        loc_pos = self._pos_by_locus[locus]
        first_val = loc_pos[first]
        second_val = loc_pos[second]
        seq = self.sequence[locus]
        if type(first_val) is int and type(second_val) is int:
            lo, hi = (first_val, second_val) if first_val < second_val else (second_val, first_val)
            gap = hi - lo
            if gap == 1:
                return None
            stop = hi if gap <= 64 else lo + 65
            for p in range(lo + 1, stop):
                col = seq[p].column
                if col in visible:
                    return (col,)
            if gap <= 64:
                return None
            orig_pos = self._visible_positions(locus, visible)
            idx = bisect_left(orig_pos, lo + 1)
            if idx < len(orig_pos) and orig_pos[idx] < hi:
                return (seq[orig_pos[idx]].column,)
            return None
        first_pos = (first_val,) if type(first_val) is int else first_val
        second_pos = (second_val,) if type(second_val) is int else second_val
        orig_pos: tuple[int, ...] | None = None
        blockers: list[int] = []
        for lp in first_pos:
            for rp in second_pos:
                if lp == rp:
                    continue
                lo, hi = (lp, rp) if lp < rp else (rp, lp)
                gap = hi - lo
                if gap == 1:
                    return None
                stop = hi if gap <= 64 else lo + 65
                found = -1
                for p in range(lo + 1, stop):
                    col = seq[p].column
                    if col in visible:
                        found = col
                        break
                if found >= 0:
                    blockers.append(found)
                    continue
                if gap <= 64:
                    return None
                if orig_pos is None:
                    orig_pos = self._visible_positions(locus, visible)
                idx = bisect_left(orig_pos, lo + 1)
                if idx < len(orig_pos) and orig_pos[idx] < hi:
                    blockers.append(seq[orig_pos[idx]].column)
                else:
                    return None
        return tuple(blockers)

    def between_at(
        self, locus: Locus, first: int, second: int, visible: set[int] | frozenset[int]
    ) -> dict[int, set[tuple[int | None, int | None]]]:
        vis = visible if type(visible) is frozenset else frozenset(visible)
        key = (locus, first, second, vis)
        cached = self._between_cache.get(key)
        if cached is not None:
            return cached
        seq = self.sequence[locus]
        n = len(seq)
        loc_pos = self._pos_by_locus[locus]
        first_val = loc_pos[first]
        second_val = loc_pos[second]
        first_pos = (first_val,) if type(first_val) is int else first_val
        second_pos = (second_val,) if type(second_val) is int else second_val
        orig_pos: tuple[int, ...] | None = None
        found: dict[int, set[tuple[int | None, int | None]]] = defaultdict(set)
        for lp in first_pos:
            for rp in second_pos:
                lo, hi = (lp, rp) if lp <= rp else (rp, lp)
                gap = hi - lo
                if gap <= 1:
                    continue
                if gap <= 16:
                    for p in range(lo + 1, hi):
                        col = seq[p].column
                        if col in vis:
                            found[col].add(
                                (
                                    seq[p - 1].column if p > 0 else None,
                                    seq[p + 1].column if p + 1 < n else None,
                                )
                            )
                else:
                    if orig_pos is None:
                        orig_pos = self._visible_positions(locus, vis)
                    for idx in range(bisect_left(orig_pos, lo + 1), bisect_left(orig_pos, hi)):
                        p = orig_pos[idx]
                        found[seq[p].column].add(
                            (
                                seq[p - 1].column if p > 0 else None,
                                seq[p + 1].column if p + 1 < n else None,
                            )
                        )
        self._between_cache[key] = found
        return found

    def _between_cols_at(
        self, locus: Locus, first: int, second: int, visible: frozenset[int]
    ) -> frozenset[int]:
        """Visible columns strictly between ``first`` and ``second`` on ``locus``."""
        seq = self.sequence[locus]
        loc_pos = self._pos_by_locus[locus]
        first_val = loc_pos[first]
        second_val = loc_pos[second]
        first_pos = (first_val,) if type(first_val) is int else first_val
        second_pos = (second_val,) if type(second_val) is int else second_val
        orig_pos: tuple[int, ...] | None = None
        found: set[int] = set()
        for lp in first_pos:
            for rp in second_pos:
                lo, hi = (lp, rp) if lp <= rp else (rp, lp)
                gap = hi - lo
                if gap <= 1:
                    continue
                if gap <= 64:
                    for p in range(lo + 1, hi):
                        col = seq[p].column
                        if col in visible:
                            found.add(col)
                else:
                    if orig_pos is None:
                        orig_pos = self._visible_positions(locus, visible)
                    for idx in range(bisect_left(orig_pos, lo + 1), bisect_left(orig_pos, hi)):
                        found.add(seq[orig_pos[idx]].column)
        return frozenset(found) if found else frozenset()


@dataclass(slots=True)
class Survey:
    """What every other locus says about one junction."""

    witnesses: tuple[Locus, ...] = ()
    refuters: tuple[tuple[str, str], ...] = ()
    candidates: tuple[tuple[Locus, frozenset[int]], ...] = ()
    defect: bool = False


def _pair_survey_info(layout: Layout, a: int, b: int) -> tuple[bool, tuple]:
    """Compute genome-independent per-pair witness/interchrom/complex classification."""
    pos_by_locus = layout._pos_by_locus
    loci_by_genome = layout._loci_by_genome
    items: list = []
    all_direct = True
    for other in layout.genomes:
        g_map = loci_by_genome[other]
        a_entry = g_map.get(a)
        if a_entry is None:
            continue
        b_entry = g_map.get(b)
        if b_entry is None:
            continue
        if type(a_entry) is not list and type(b_entry) is not list:
            if a_entry == b_entry:
                t_pos = pos_by_locus[a_entry]
                lv = t_pos[a]
                rv = t_pos[b]
                if type(lv) is int and type(rv) is int and (lv - rv == 1 or rv - lv == 1):
                    items.append((other, 0, a_entry))
                else:
                    all_direct = False
                    items.append((other, 2, a_entry))
            else:
                all_direct = False
                lp0 = pos_by_locus[a_entry][a]
                rp0 = pos_by_locus[b_entry][b]
                is_ref = not (
                    layout.duplicated_near(a_entry, lp0 if type(lp0) is int else lp0[0])
                    or layout.duplicated_near(b_entry, rp0 if type(rp0) is int else rp0[0])
                )
                items.append((other, 1, (a_entry, b_entry, is_ref)))
            continue
        all_direct = False
        a_loci = a_entry if type(a_entry) is list else (a_entry,)
        b_loci = b_entry if type(b_entry) is list else (b_entry,)
        shared = tuple(t for t in a_loci if b in pos_by_locus[t])
        if shared:
            items.append((other, 3, shared))
        else:
            first, second = a_loci[0], b_loci[0]
            lp0 = pos_by_locus[first][a]
            rp0 = pos_by_locus[second][b]
            is_ref = not (
                layout.duplicated_near(first, lp0 if type(lp0) is int else lp0[0])
                or layout.duplicated_near(second, rp0 if type(rp0) is int else rp0[0])
            )
            items.append((other, 1, (first, second, is_ref)))
    if all_direct:
        return True, tuple(target for _, _, target in items)
    return False, tuple(items)


def _survey_with_deps(
    layout: Layout,
    locus: Locus,
    position: int,
    pair_cache: dict[tuple[int, int], tuple[bool, tuple]] | None = None,
) -> tuple[Survey, frozenset[Locus], frozenset[int], bool, bool, frozenset[str]]:
    """Survey one junction and return dependency metadata for incremental caching."""
    seq = layout.sequence[locus]
    genome = locus[0]
    left, right = seq[position].column, seq[position + 1].column
    loc_defects = layout._defects_by_locus.get(locus)
    if loc_defects is not None and (position in loc_defects or (position + 1) in loc_defects):
        return Survey(defect=True), frozenset(), frozenset(), False, False, frozenset()
    duplicated = layout.duplicated_near(locus, position)
    empty_fs: frozenset = frozenset()
    pkey = (left, right) if left <= right else (right, left)
    if pair_cache is not None:
        pinfo = pair_cache.get(pkey)
        if pinfo is None:
            pinfo = _pair_survey_info(layout, pkey[0], pkey[1])
            pair_cache[pkey] = pinfo
    else:
        pinfo = _pair_survey_info(layout, pkey[0], pkey[1])
    if pinfo[0]:
        return (
            Survey(tuple(t for t in pinfo[1] if t[0] != genome), (), ()),
            empty_fs,
            empty_fs,
            duplicated,
            False,
            empty_fs,
        )
    visible = layout.genome_columns[genome]
    defects_all = layout._defects
    witnesses: list[Locus] = []
    refuters: list[tuple[str, str]] = []
    candidates: list[tuple[Locus, frozenset[int]]] = []
    dep_loci: set[Locus] = set()
    dep_between_cols: set[int] = set()
    dep_dup_genomes: set[str] = set()
    has_defect_skip = False
    for other, kind, payload in pinfo[1]:
        if other == genome:
            continue
        if kind == 0:
            witnesses.append(payload)
        elif kind == 1:
            first, second, is_ref = payload
            dep_loci.add(first)
            dep_loci.add(second)
            dep_dup_genomes.add(other)
            if is_ref:
                refuters.append((other, "*"))
        elif kind == 2:
            target = payload
            blockers = layout._preserved_or_blockers(target, left, right, visible)
            if blockers is None:
                witnesses.append(target)
                continue
            if defects_all and (layout.is_defect(target, left) or layout.is_defect(target, right)):
                dep_between_cols.update(blockers)
                has_defect_skip = True
                continue
            if duplicated:
                between = layout._between_cols_at(target, left, right, visible)
                if between:
                    dep_between_cols.update(between)
                    candidates.append((target, between))
                else:
                    refuters.append(target)
            else:
                dep_between_cols.update(blockers)
                refuters.append(target)
        else:
            kept: Locus | None = None
            for target in payload:
                blockers = layout._preserved_or_blockers(target, left, right, visible)
                if blockers is None:
                    kept = target
                    continue
                if defects_all and (layout.is_defect(target, left) or layout.is_defect(target, right)):
                    dep_between_cols.update(blockers)
                    has_defect_skip = True
                    continue
                if duplicated:
                    between = layout._between_cols_at(target, left, right, visible)
                    if between:
                        dep_between_cols.update(between)
                        candidates.append((target, between))
                    else:
                        refuters.append(target)
                else:
                    dep_between_cols.update(blockers)
                    refuters.append(target)
            if kept is not None:
                witnesses.append(kept)
    return (
        Survey(tuple(witnesses), tuple(refuters), tuple(candidates)),
        frozenset(dep_loci) if dep_dup_genomes else empty_fs,
        frozenset(dep_between_cols) if dep_between_cols else empty_fs,
        duplicated,
        has_defect_skip,
        frozenset(dep_dup_genomes) if dep_dup_genomes else empty_fs,
    )


def survey(layout: Layout, locus: Locus, position: int) -> Survey:
    """Ask every other locus whether it keeps the junction's columns adjacent."""
    return _survey_with_deps(layout, locus, position)[0]


def _strict_runs_for_locus(
    occs: list[Occurrence], strict_pairs_t: set[tuple[int, int]]
) -> list[set[int]]:
    pieces: list[set[int]] = [set()]
    prev_col = -1
    for pos, occ in enumerate(occs):
        col = occ.column
        if pos:
            pkey = (prev_col, col) if prev_col <= col else (col, prev_col)
            if pkey in strict_pairs_t:
                pieces.append(set())
        pieces[-1].add(col)
        prev_col = col
    return pieces


class _LocusPosMap(Mapping[tuple[Locus, int], object]):
    """O(1) Mapping view exposing ``(locus, pos) -> value`` over per-locus lists."""

    __slots__ = ("_by_locus", "_total")

    def __init__(self, by_locus: dict[Locus, list], total: int | None = None) -> None:
        self._by_locus = by_locus
        self._total = sum(len(v) for v in by_locus.values()) if total is None else total

    def __getitem__(self, key: tuple[Locus, int]):
        locus, pos = key
        lst = self._by_locus.get(locus)
        if lst is None or pos < 0 or pos >= len(lst):
            raise KeyError(key)
        return lst[pos]

    def __iter__(self) -> Iterator[tuple[Locus, int]]:
        for locus, lst in self._by_locus.items():
            for pos in range(len(lst)):
                yield (locus, pos)

    def __len__(self) -> int:
        return self._total


def judge(surveyed: Survey, local: frozenset[int]) -> Survey:
    """Decide whether sister-copy fractionation excuses a candidate refuter."""
    if surveyed.refuters:
        return surveyed
    refuted = tuple(t for t, between in surveyed.candidates if between & local)
    return Survey(surveyed.witnesses, refuted, ()) if refuted else surveyed


def _build_locus_walks(
    panel: Panel, model: ColumnModel, blocks: list[RawBlock], min_block_anchors: int, atom_gap: int
) -> dict[Locus, list[tuple[str, tuple[tuple[GeneKey, int], ...]]]]:
    walks: dict[Locus, list[tuple[str, tuple[tuple[GeneKey, int], ...]]]] = defaultdict(list)
    if not blocks:
        return walks
    genes = panel.genes
    gene_col = model.gene_column
    for block in sorted(blocks, key=lambda b: b.block_id):
        if block.n_anchors < min_block_anchors:
            continue
        quads = [
            (genes[a.gene1].order, genes[a.gene2].order, a.gene1, a.gene2)
            for a in block.anchors
        ]
        quads.sort(key=lambda x: (x[0], x[1]))
        segs: list[list[tuple[int, int, GeneKey, GeneKey]]] = []
        cur_seg: list[tuple[int, int, GeneKey, GeneKey]] = []
        prev_o1 = prev_o2 = 0
        for item in quads:
            o1, o2, _, _ = item
            if cur_seg:
                g1 = o1 - prev_o1 - 1
                g2 = (o2 - prev_o2 if o2 >= prev_o2 else prev_o2 - o2) - 1
                if g1 > atom_gap or g2 > atom_gap:
                    if len(cur_seg) >= min_block_anchors:
                        segs.append(cur_seg)
                    cur_seg = []
            cur_seg.append(item)
            prev_o1, prev_o2 = o1, o2
        if len(cur_seg) >= min_block_anchors:
            segs.append(cur_seg)
        if not segs:
            continue
        loc1, loc2 = block_loci(block)
        bid = block.block_id
        w1 = walks[loc1]
        for seg in segs:
            w1.append((bid, tuple((g1, gene_col[g1]) for _, _, g1, _ in seg)))
        w2 = walks[loc2]
        for seg in segs:
            seg2 = sorted(seg, key=lambda x: x[1])
            w2.append((bid, tuple((g2, gene_col[g2]) for _, _, _, g2 in seg2)))
    return walks


def block_observations(
    panel: Panel,
    model: ColumnModel,
    blocks: list[RawBlock],
    *,
    min_block_anchors: int,
    atom_gap: int,
    masked: frozenset[GeneKey] = frozenset(),
) -> tuple[dict, dict, dict]:
    """Per locus: where blocks end, start, and what adjacencies they span."""
    ends: dict[Locus, dict[int, set[str]]] = defaultdict(lambda: defaultdict(set))
    starts: dict[Locus, dict[int, set[str]]] = defaultdict(lambda: defaultdict(set))
    spans: dict[Locus, dict[frozenset[int], set[str]]] = defaultdict(lambda: defaultdict(set))
    for locus, locus_walks in _build_locus_walks(panel, model, blocks, min_block_anchors, atom_gap).items():
        for block_id, walk in locus_walks:
            cols = [col for g, col in walk if g not in masked]
            if not cols:
                continue
            ends[locus][cols[-1]].add(block_id)
            starts[locus][cols[0]].add(block_id)
            for lcol, rcol in zip(cols, cols[1:]):
                if lcol != rcol:
                    spans[locus][frozenset((lcol, rcol))].add(block_id)
    return ends, starts, spans


@dataclass
class OrderCuts:
    cuts: dict[frozenset[int], tuple[str, ...]]
    unknown: dict[frozenset[int], tuple[str, ...]]
    continuations: dict[frozenset[int], set[str]]
    junctions: list[dict]
    local_continuations: dict[Locus, dict[frozenset[int], set[str]]] = field(default_factory=dict)
    layout: Layout | None = None
    support: dict[tuple[Locus, int], tuple[int, int]] = field(default_factory=dict)
    support_genomes: dict[tuple[Locus, int], tuple[frozenset[str], frozenset[str]]] = field(default_factory=dict)
    clade_support: dict[tuple[Locus, int], tuple[int, int]] = field(default_factory=dict)
    pd_support: dict[tuple[Locus, int], tuple[float, float]] = field(default_factory=dict)
    clade_specific: set[tuple[Locus, int]] = field(default_factory=set)


def _make_survey_summary(
    raw_surv: Survey,
    genome: str,
    isolated_outgroups: frozenset[str],
) -> tuple[Survey, bool, frozenset[str], int, int, bool]:
    if isolated_outgroups and genome not in isolated_outgroups:
        eff_refuters = tuple(
            r for r in raw_surv.refuters if r[0] not in isolated_outgroups
        )
        eff_candidates = tuple(
            (t, b)
            for t, b in raw_surv.candidates
            if t[0] not in isolated_outgroups
        )
        outgroup_only = bool(raw_surv.refuters) and not eff_refuters
        if eff_refuters == raw_surv.refuters and eff_candidates == raw_surv.candidates:
            eff_surv = raw_surv
        else:
            eff_surv = Survey(
                raw_surv.witnesses, eff_refuters, eff_candidates, raw_surv.defect
            )
    else:
        outgroup_only = False
        eff_surv = raw_surv
    has_eff_ref = bool(eff_surv.refuters or eff_surv.candidates)
    n_wit = len({g for g, _ in eff_surv.witnesses}) if eff_surv.witnesses else 0
    ref = frozenset(g for g, _ in eff_surv.refuters) if eff_surv.refuters else frozenset()
    return (eff_surv, has_eff_ref, ref, n_wit, len(ref), outgroup_only)


def _to_pair_tuples(pairs: set[frozenset[int]]) -> set[tuple[int, int]]:
    out: set[tuple[int, int]] = set()
    for p in pairs:
        it = iter(p)
        a = next(it)
        b = next(it, a)
        out.add((a, b) if a <= b else (b, a))
    return out


def _finish_order_cuts(
    layout: Layout,
    model: ColumnModel,
    ends: dict,
    starts: dict,
    spans: dict,
    surveyed_positions: Mapping[tuple[Locus, int], Survey],
    strict_pairs: set[frozenset[int]],
    *,
    min_refuters: int = 1,
    species_tree: SpeciesTree | None = None,
    tree_weighting: str = "root_clade",
    isolated_outgroups: frozenset[str] = frozenset(),
    include_audit: bool = True,
    include_support_genomes: bool = False,
    strict_pairs_t: set[tuple[int, int]] | None = None,
    summaries_by_locus: dict[Locus, list[tuple]] | None = None,
) -> OrderCuts:
    sp_t = _to_pair_tuples(strict_pairs) if strict_pairs_t is None else strict_pairs_t
    if not include_audit:
        support_by_locus: dict[Locus, list[tuple[int, int]]] = {}
        clade_support, pd_support = {}, {}
        clade_specific: set[tuple[Locus, int]] = set()
        pair_refuted: dict[tuple[int, int], set[str]] = {}
        tree_support_cache: dict[tuple[frozenset[str], frozenset[str]], tuple] = {}
        clade_spec_cache: dict[tuple[str, frozenset[str], frozenset[str]], bool] = {}
        indep_clade_cache: dict[frozenset[str], int] = {}
        total_junc = 0
        use_root_clade = species_tree is not None and tree_weighting == "root_clade"
        use_pd = species_tree is not None and tree_weighting == "pd"
        for locus, occs in layout.sequence.items():
            n_junc = len(occs) - 1
            if n_junc <= 0:
                support_by_locus[locus] = []
                continue
            total_junc += n_junc
            genome = locus[0]
            loc_sums = summaries_by_locus[locus] if summaries_by_locus is not None else [
                _make_survey_summary(surveyed_positions[(locus, pos)], genome, isolated_outgroups)
                for pos in range(n_junc)
            ]
            has_judge = any(
                s[0].candidates and not s[0].refuters for s in loc_sums
            )
            pieces = _strict_runs_for_locus(occs, sp_t) if has_judge else None
            number = 0
            loc_sup: list[tuple[int, int]] = []
            for pos in range(n_junc):
                eff_surv, _, refuting, n_wit, n_ref, _ = loc_sums[pos]
                if pieces is not None:
                    lc, rc = occs[pos].column, occs[pos + 1].column
                    pkey = (lc, rc) if lc <= rc else (rc, lc)
                    boundary = bool(pos) and pkey in sp_t
                    if boundary:
                        number += 1
                    if eff_surv.candidates and not eff_surv.refuters:
                        judged = judge(
                            eff_surv,
                            pieces[number] | (pieces[number - 1] if boundary else set()),
                        )
                        if judged is not eff_surv:
                            eff_surv = judged
                            refuting = frozenset(g for g, _ in eff_surv.refuters)
                            n_ref = len(refuting)
                if species_tree is not None:
                    witnessing = frozenset(g for g, _ in eff_surv.witnesses)
                    sr_key = (witnessing, refuting)
                    val = tree_support_cache.get(sr_key)
                    if val is None:
                        val = (
                            species_tree.pd_support(witnessing, refuting)
                            if use_pd
                            else species_tree.independent_support(witnessing, refuting)
                        )
                        tree_support_cache[sr_key] = val
                    if use_pd:
                        pd_support[(locus, pos)] = val
                    else:
                        clade_support[(locus, pos)] = val
                    cs_key = (genome, witnessing, refuting)
                    is_cs = clade_spec_cache.get(cs_key)
                    if is_cs is None:
                        is_cs = species_tree.is_clade_specific(genome, witnessing, refuting)
                        clade_spec_cache[cs_key] = is_cs
                    if is_cs:
                        clade_specific.add((locus, pos))
                if use_root_clade:
                    ref_count = indep_clade_cache.get(refuting)
                    if ref_count is None:
                        ref_count = len(species_tree.independent_clades(refuting))
                        indep_clade_cache[refuting] = ref_count
                else:
                    ref_count = n_ref
                loc_sup.append((n_wit, n_ref))
                if not eff_surv.defect and ref_count >= min_refuters:
                    lc, rc = occs[pos].column, occs[pos + 1].column
                    pkey = (lc, rc) if lc <= rc else (rc, lc)
                    rset = pair_refuted.get(pkey)
                    if rset is None:
                        pair_refuted[pkey] = set(refuting)
                    else:
                        rset.update(refuting)
            support_by_locus[locus] = loc_sup
        cuts = {
            frozenset(pkey): tuple(f"order_refuted:{g}" for g in sorted(rset))
            for pkey, rset in pair_refuted.items()
            if rset
        }
        return OrderCuts(
            cuts=cuts,
            unknown={},
            continuations=defaultdict(set),
            junctions=[],
            local_continuations={},
            layout=layout,
            support=_LocusPosMap(support_by_locus, total_junc),
            support_genomes={},
            clade_support=clade_support,
            pd_support=pd_support,
            clade_specific=clade_specific,
        )

    support: dict[tuple[Locus, int], tuple[int, int]] = {}
    support_genomes, clade_support, pd_support = {}, {}, {}
    clade_specific: set[tuple[Locus, int]] = set()
    pair: dict[frozenset[int], dict] = {}
    junctions: list[dict] = []
    continuations: dict[frozenset[int], set[str]] = defaultdict(set)
    tree_support_cache = {}
    clade_spec_cache = {}
    indep_clade_cache = {}
    empty: dict = {}
    for locus, occs in layout.sequence.items():
        n_junc = len(occs) - 1
        if n_junc <= 0:
            continue
        genome, chrom = locus
        loc_ends = ends.get(locus, empty)
        loc_starts = starts.get(locus, empty)
        loc_spans = spans.get(locus, empty)
        loc_sums = summaries_by_locus[locus] if summaries_by_locus is not None else None
        raw_list = [surveyed_positions[(locus, pos)] for pos in range(n_junc)]
        if loc_sums is None:
            loc_sums = [
                _make_survey_summary(raw_list[pos], genome, isolated_outgroups)
                for pos in range(n_junc)
            ]
        has_judge = any(s[0].candidates and not s[0].refuters for s in loc_sums)
        pieces = _strict_runs_for_locus(occs, sp_t) if has_judge else None
        number = 0
        for pos in range(n_junc):
            left, right = occs[pos], occs[pos + 1]
            lc, rc = left.column, right.column
            cols = frozenset((lc, rc))
            if pieces is not None:
                pkey = (lc, rc) if lc <= rc else (rc, lc)
                boundary = bool(pos) and pkey in sp_t
                if boundary:
                    number += 1
            else:
                boundary = False
            raw_surv = raw_list[pos]
            surv, _, refuting, n_wit, n_ref, outgroup_only_refuted = loc_sums[pos]
            if pieces is not None and surv.candidates and not surv.refuters:
                judged = judge(surv, pieces[number] | (pieces[number - 1] if boundary else set()))
                if judged is not surv:
                    surv = judged
                    refuting = frozenset(g for g, _ in surv.refuters)
                    n_ref = len(refuting)
            if include_support_genomes or species_tree is not None:
                witnessing = frozenset(g for g, _ in surv.witnesses)
                if include_support_genomes:
                    support_genomes[(locus, pos)] = (witnessing, refuting)
            if species_tree is not None:
                sr_key = (witnessing, refuting)
                if tree_weighting == "pd":
                    val = tree_support_cache.setdefault(sr_key, species_tree.pd_support(witnessing, refuting))
                    pd_support[(locus, pos)] = val
                else:
                    val = tree_support_cache.setdefault(sr_key, species_tree.independent_support(witnessing, refuting))
                    clade_support[(locus, pos)] = val
                cs_key = (genome, witnessing, refuting)
                is_cs = clade_spec_cache.get(cs_key)
                if is_cs is None:
                    is_cs = species_tree.is_clade_specific(genome, witnessing, refuting)
                    clade_spec_cache[cs_key] = is_cs
                if is_cs:
                    clade_specific.add((locus, pos))
            if species_tree is not None and tree_weighting == "root_clade":
                ref_count = indep_clade_cache.get(refuting)
                if ref_count is None:
                    ref_count = len(species_tree.independent_clades(refuting))
                    indep_clade_cache[refuting] = ref_count
            else:
                ref_count = n_ref
            support[(locus, pos)] = (n_wit, n_ref)
            if surv.defect:
                status = "column_defect"
            elif ref_count >= min_refuters:
                status = "clade_specific_synteny" if (locus, pos) in clade_specific else "breakpoint"
            elif surv.refuters:
                status = "weak_refutation"
            elif surv.candidates:
                status = "copy_ambiguous"
            elif outgroup_only_refuted:
                status = "outgroup_only_refutation"
            elif surv.witnesses:
                status = "conserved"
            else:
                status = "unknown"
            eb = loc_ends.get(lc)
            sb = loc_starts.get(rc)
            evidence = (
                tuple(
                    sorted(
                        {*(f"block_end:{b}" for b in (eb or ())), *(f"block_start:{b}" for b in (sb or ()))}
                    )
                )
                if (eb or sb)
                else ()
            )
            span_blocks = loc_spans.get(cols)
            spanning = tuple(sorted(span_blocks)) if span_blocks else ()
            if spanning:
                continuations[cols].update(spanning)
            state = pair.get(cols)
            if state is None:
                state = {"refuted": set(), "testable": False, "evidence": set()}
                pair[cols] = state
            if status in ("breakpoint", "clade_specific_synteny"):
                state["refuted"].update(refuting)
            if status not in ("unknown", "column_defect"):
                state["testable"] = True
            if evidence:
                state["evidence"].update(evidence)
            if status == "conserved" and not evidence:
                continue
            junctions.append(
                {
                    "genome": genome,
                    "chromosome": chrom,
                    "left_column_id": model.columns[lc].column_id,
                    "right_column_id": model.columns[rc].column_id,
                    "left_gene": left.genes[-1],
                    "right_gene": right.genes[0],
                    "left_order": left.end_order,
                    "right_order": right.start_order,
                    "n_unplaced": right.start_order - left.end_order - 1,
                    "status": "anchor_gap" if status == "conserved" else status,
                    "refuters": [
                        f"{g}:{c}"
                        for g, c in (
                            raw_surv.refuters
                            if status == "outgroup_only_refutation"
                            else surv.refuters
                        )
                    ],
                    "witnesses": [f"{g}:{c}" for g, c in surv.witnesses],
                    "copy_accounted": [f"{g}:{c}" for g, c in surv.candidates],
                    "endpoint_blocks": list(evidence),
                    "spanning_blocks": list(spanning),
                }
            )
    cuts, unknown = {}, {}
    for cols, state in pair.items():
        if state["refuted"]:
            cuts[cols] = tuple(f"order_refuted:{g}" for g in sorted(state["refuted"]))
        elif not state["testable"] and state["evidence"]:
            unknown[cols] = tuple(sorted(state["evidence"]))
    junctions.sort(
        key=lambda r: (r["genome"], r["chromosome"], r["left_order"], r["right_order"], r["status"])
    )
    return OrderCuts(
        cuts=cuts,
        unknown=unknown,
        continuations=continuations,
        junctions=junctions,
        local_continuations=spans,
        layout=layout,
        support=support,
        support_genomes=support_genomes,
        clade_support=clade_support,
        pd_support=pd_support,
        clade_specific=clade_specific,
    )


class IncrementalOrderCuts:
    """Exact incremental :func:`order_cuts` session for backbone fixed-point demotion."""

    def __init__(
        self,
        panel: Panel,
        model: ColumnModel,
        blocks: list[RawBlock],
        *,
        min_block_anchors: int = 8,
        atom_gap: int = 6,
        min_refuters: int = 1,
        species_tree: SpeciesTree | None = None,
        tree_weighting: str = "root_clade",
        isolated_outgroups: frozenset[str] = frozenset(),
    ) -> None:
        self.panel, self.model = panel, model
        self.min_block_anchors, self.atom_gap = min_block_anchors, atom_gap
        self.min_refuters, self.species_tree, self.tree_weighting = (
            min_refuters, species_tree, tree_weighting
        )
        self.isolated_outgroups = frozenset(isolated_outgroups)
        self._walks_by_locus = _build_locus_walks(panel, model, blocks, min_block_anchors, atom_gap)
        self._ends: dict[Locus, dict[int, set[str]]] = {}
        self._starts: dict[Locus, dict[int, set[str]]] = {}
        self._spans: dict[Locus, dict[frozenset[int], set[str]]] = {}
        self._layout: Layout | None = None
        self._prev_meta = None
        self._occ_counts_by_locus: dict[Locus, dict[int, int]] = {}
        self._loc_entries: dict[Locus, list[tuple]] = {}
        self._loc_jids: dict[Locus, list[int]] = {}
        self._loc_survs: dict[Locus, list[Survey]] = {}
        self._loc_sums: dict[Locus, list[tuple]] = {}
        self._jid_loc: list[Locus | None] = []
        self._jid_pos: list[int] = []
        self._free_jids: list[int] = []
        self._survey_cache_size: int = 0
        self._between_dep_idx: dict[int, set[int]] = defaultdict(set)
        self._defect_skip_idx: dict[str, set[int]] = defaultdict(set)
        self._interchrom_by_genome: dict[str, set[int]] = defaultdict(set)
        self._interchrom_by_locus: dict[Locus, set[int]] = defaultdict(set)
        self._strict_pair_counts: dict[tuple[int, int], int] = {}
        self._last_strict_pairs_t: set[tuple[int, int]] = set()
        self._last_strict_pairs: set[frozenset[int]] = set()
        self._last_surveyed: Mapping[tuple[Locus, int], Survey] = {}
        self._loc_support: dict[Locus, list[tuple[int, int]]] = {}
        self._loc_refuted: dict[Locus, dict[tuple[int, int], set[str]]] = {}
        self._loc_has_judge: dict[Locus, bool] = {}
        self._loc_support_ready: bool = False
        self._total_junc: int = 0
        self.stats = {
            "rounds": 0,
            "survey_hits": 0,
            "survey_misses": 0,
            "block_loci_recomputed": 0,
            "block_loci_reused": 0,
        }

    def _alloc_jid(self, locus: Locus, pos: int) -> int:
        if self._free_jids:
            jid = self._free_jids.pop()
            self._jid_loc[jid] = locus
            self._jid_pos[jid] = pos
            return jid
        jid = len(self._jid_loc)
        self._jid_loc.append(locus)
        self._jid_pos.append(pos)
        return jid

    def _free_jid(self, jid: int) -> None:
        self._jid_loc[jid] = None
        self._free_jids.append(jid)

    def _register_entry(self, jid: int, genome: str, entry: tuple) -> None:
        if entry[2]:
            bidx = self._between_dep_idx
            for col in entry[2]:
                bidx[col].add(jid)
        if entry[4]:
            self._defect_skip_idx[genome].add(jid)
        if entry[5]:
            ig = self._interchrom_by_genome
            for g in entry[5]:
                ig[g].add(jid)
            il = self._interchrom_by_locus
            for loc in entry[1]:
                il[loc].add(jid)

    def _unregister_entry(self, jid: int, genome: str, entry: tuple) -> None:
        if entry[2]:
            bidx = self._between_dep_idx
            for col in entry[2]:
                s = bidx.get(col)
                if s is not None:
                    s.discard(jid)
                    if not s:
                        del bidx[col]
        if entry[4]:
            s = self._defect_skip_idx.get(genome)
            if s is not None:
                s.discard(jid)
                if not s:
                    del self._defect_skip_idx[genome]
        if entry[5]:
            ig = self._interchrom_by_genome
            for g in entry[5]:
                s = ig.get(g)
                if s is not None:
                    s.discard(jid)
                    if not s:
                        del ig[g]
            il = self._interchrom_by_locus
            for loc in entry[1]:
                s = il.get(loc)
                if s is not None:
                    s.discard(jid)
                    if not s:
                        del il[loc]

    def _clear_cache_state(self) -> None:
        self._loc_entries.clear()
        self._loc_jids.clear()
        self._loc_survs.clear()
        self._loc_sums.clear()
        self._jid_loc.clear()
        self._jid_pos.clear()
        self._free_jids.clear()
        self._survey_cache_size = 0
        self._between_dep_idx.clear()
        self._defect_skip_idx.clear()
        self._interchrom_by_genome.clear()
        self._interchrom_by_locus.clear()
        self._strict_pair_counts.clear()
        self._last_strict_pairs_t.clear()
        self._loc_support.clear()
        self._loc_refuted.clear()
        self._loc_has_judge.clear()
        self._loc_support_ready = False
        self._total_junc = 0

    def _inc_strict_pair(self, pkey: tuple[int, int], changed: set[tuple[int, int]]) -> None:
        cnt = self._strict_pair_counts.get(pkey, 0) + 1
        self._strict_pair_counts[pkey] = cnt
        if cnt == 1:
            self._last_strict_pairs_t.add(pkey)
            changed.add(pkey)

    def _dec_strict_pair(self, pkey: tuple[int, int], changed: set[tuple[int, int]]) -> None:
        cnt = self._strict_pair_counts[pkey] - 1
        if cnt <= 0:
            del self._strict_pair_counts[pkey]
            self._last_strict_pairs_t.discard(pkey)
            changed.add(pkey)
        else:
            self._strict_pair_counts[pkey] = cnt

    def _recompute_locus_blocks(self, locus: Locus, masked: frozenset[GeneKey]) -> None:
        ends: dict[int, set[str]] = defaultdict(set)
        starts: dict[int, set[str]] = defaultdict(set)
        spans: dict[frozenset[int], set[str]] = defaultdict(set)
        for block_id, walk in self._walks_by_locus.get(locus, ()):
            cols = [col for g, col in walk if g not in masked]
            if not cols:
                continue
            ends[cols[-1]].add(block_id)
            starts[cols[0]].add(block_id)
            for lcol, rcol in zip(cols, cols[1:]):
                if lcol != rcol:
                    spans[frozenset((lcol, rcol))].add(block_id)
        if ends:
            self._ends[locus] = dict(ends)
        else:
            self._ends.pop(locus, None)
        if starts:
            self._starts[locus] = dict(starts)
        else:
            self._starts.pop(locus, None)
        if spans:
            self._spans[locus] = dict(spans)
        else:
            self._spans.pop(locus, None)

    def finalize_audit(self, layout: Layout, masked: frozenset[GeneKey]) -> OrderCuts:
        if probe.enabled:
            probe.sample("finalize:start", masked=len(masked))
        # Release incremental-only reverse indexes and entries before audit materialization
        self._loc_entries.clear()
        self._loc_jids.clear()
        self._jid_loc.clear()
        self._jid_pos.clear()
        self._free_jids.clear()
        self._survey_cache_size = 0
        self._between_dep_idx.clear()
        self._defect_skip_idx.clear()
        self._interchrom_by_genome.clear()
        self._interchrom_by_locus.clear()
        self._strict_pair_counts.clear()
        self._loc_support.clear()
        self._loc_refuted.clear()
        self._loc_has_judge.clear()
        self._loc_support_ready = False
        layout.release_incremental_state()
        for locus in self._walks_by_locus:
            self._recompute_locus_blocks(locus, masked)
            self.stats["block_loci_recomputed"] += 1
        result = _finish_order_cuts(
            layout, self.model, self._ends, self._starts, dict(self._spans),
            self._last_surveyed, self._last_strict_pairs,
            min_refuters=self.min_refuters, species_tree=self.species_tree,
            tree_weighting=self.tree_weighting,
            isolated_outgroups=self.isolated_outgroups,
            include_audit=True,
            strict_pairs_t=self._last_strict_pairs_t,
            summaries_by_locus=self._loc_sums,
        )
        self._loc_sums.clear()
        self._loc_survs.clear()
        if probe.enabled:
            probe.sample("finalize:done", junction_rows=len(result.junctions), cuts=len(result.cuts))
        return result

    @staticmethod
    def _defect_columns_by_locus(layout: Layout) -> dict[Locus, frozenset[int]]:
        by_locus: dict[Locus, set[int]] = defaultdict(set)
        for locus, positions in layout._defects_by_locus.items():
            seq = layout.sequence[locus]
            for pos in positions:
                col = seq[pos].column
                if layout.is_defect(locus, col):
                    by_locus[locus].add(col)
        return {loc: frozenset(cols) for loc, cols in by_locus.items()}

    def _compute_locus_finish_no_audit(
        self,
        locus: Locus,
        occs: list[Occurrence],
        loc_sums: list[tuple],
        strict_pairs_t: set[tuple[int, int]],
    ) -> tuple[list[tuple[int, int]], dict[tuple[int, int], set[str]], bool]:
        n_junc = len(occs) - 1
        if n_junc <= 0:
            return [], {}, False
        has_judge = any(s[0].candidates and not s[0].refuters for s in loc_sums)
        min_refuters = self.min_refuters
        loc_ref: dict[tuple[int, int], set[str]] = {}
        if not has_judge:
            loc_sup = [(s[3], s[4]) for s in loc_sums]
            for pos, s in enumerate(loc_sums):
                if s[4] >= min_refuters and not s[0].defect:
                    lc, rc = occs[pos].column, occs[pos + 1].column
                    pkey = (lc, rc) if lc <= rc else (rc, lc)
                    rset = loc_ref.get(pkey)
                    if rset is None:
                        loc_ref[pkey] = set(s[2])
                    else:
                        rset.update(s[2])
            return loc_sup, loc_ref, False
        pieces = _strict_runs_for_locus(occs, strict_pairs_t)
        number = 0
        loc_sup = []
        append_sup = loc_sup.append
        for pos in range(n_junc):
            s = loc_sums[pos]
            eff_surv = s[0]
            lc, rc = occs[pos].column, occs[pos + 1].column
            pkey = (lc, rc) if lc <= rc else (rc, lc)
            boundary = bool(pos) and pkey in strict_pairs_t
            if boundary:
                number += 1
            if eff_surv.candidates and not eff_surv.refuters:
                judged = judge(
                    eff_surv,
                    pieces[number] | (pieces[number - 1] if boundary else set()),
                )
                if judged is not eff_surv:
                    eff_surv = judged
                    refuting = frozenset(g for g, _ in eff_surv.refuters)
                    n_ref = len(refuting)
                else:
                    refuting = s[2]
                    n_ref = s[4]
            else:
                refuting = s[2]
                n_ref = s[4]
            append_sup((s[3], n_ref))
            if n_ref >= min_refuters and not eff_surv.defect:
                rset = loc_ref.get(pkey)
                if rset is None:
                    loc_ref[pkey] = set(refuting)
                else:
                    rset.update(refuting)
        return loc_sup, loc_ref, True

    def evaluate(
        self,
        sequences: dict[Locus, list[tuple[int, GeneKey, int]]],
        masked: frozenset[GeneKey],
        *,
        dirty_loci: frozenset[Locus] | None = None,
        dirty_columns: frozenset[int] | None = None,
        include_audit: bool = True,
    ) -> OrderCuts:
        self.stats["rounds"] += 1
        prev = self._prev_meta
        can_inc_layout = (
            self._layout is not None
            and prev is not None
            and dirty_loci is not None
            and dirty_columns is not None
        )
        old_occs_dirty: dict[Locus, list[Occurrence]] = {}
        if can_inc_layout:
            assert self._layout is not None
            for loc in dirty_loci:
                if loc in self._layout.sequence:
                    old_occs_dirty[loc] = self._layout.sequence[loc]
            self._layout.apply_dirty(sequences, dirty_loci)
            layout = self._layout
        else:
            layout = Layout(sequences)
            self._layout = layout

        cur_defect_cols = self._defect_columns_by_locus(layout)
        old_cache_size = self._survey_cache_size
        if probe.enabled:
            probe.sample(
                "evaluate:layout_built",
                round=self.stats["rounds"],
                survey_cache_old=old_cache_size,
                last_surveyed=self._total_junc,
            )

        full = (
            not can_inc_layout
            or prev is None
            or dirty_loci is None
            or dirty_columns is None
            or layout.genomes != prev[0]
        )
        if include_audit:
            for locus in self._walks_by_locus:
                if full or locus in dirty_loci:
                    self._recompute_locus_blocks(locus, masked)
                    self.stats["block_loci_recomputed"] += 1
                else:
                    self.stats["block_loci_reused"] += 1

        removed_visible: dict[str, frozenset[int]] = {}
        if not full:
            _, prev_gcols, prev_dup, prev_def_by_loc, prev_def = prev
            for g in layout.genomes:
                pc = prev_gcols.get(g, frozenset())
                cc = layout.genome_columns.get(g, frozenset())
                if not cc.issubset(pc):
                    full = True
                    break
                removed_visible[g] = pc - cc

        pos_by_locus = layout._pos_by_locus
        isolated = self.isolated_outgroups
        defect_surv = Survey(defect=True)
        defect_summary = (defect_surv, False, frozenset(), 0, 0, False)
        defect_entry = (defect_surv, frozenset(), frozenset(), False, False, frozenset(), defect_summary)
        defects_by_locus = layout._defects_by_locus
        dup_prefixes = layout._dup_prefix
        changed_strict_pairs: set[tuple[int, int]] = set()
        pair_cache: dict[tuple[int, int], tuple[bool, tuple]] = {}
        hits = 0
        misses = 0

        if full:
            self._clear_cache_state()
            self._occ_counts_by_locus = {
                loc: {col: (1 if type(val) is int else len(val)) for col, val in loc_pos.items()}
                for loc, loc_pos in pos_by_locus.items()
            }
            total_junc = 0
            for locus, occs in layout.sequence.items():
                n_junc = len(occs) - 1
                if n_junc <= 0:
                    self._loc_entries[locus] = []
                    self._loc_jids[locus] = []
                    self._loc_survs[locus] = []
                    self._loc_sums[locus] = []
                    continue
                total_junc += n_junc
                genome = locus[0]
                loc_entries: list[tuple] = []
                loc_jids: list[int] = []
                loc_survs: list[Survey] = []
                loc_sums: list[tuple] = []
                for pos in range(n_junc):
                    raw = _survey_with_deps(layout, locus, pos, pair_cache)
                    summary = _make_survey_summary(raw[0], genome, isolated)
                    entry = (*raw, summary)
                    jid = self._alloc_jid(locus, pos)
                    loc_entries.append(entry)
                    loc_jids.append(jid)
                    loc_survs.append(entry[0])
                    loc_sums.append(summary)
                    self._register_entry(jid, genome, entry)
                    if summary[1]:
                        lc, rc = occs[pos].column, occs[pos + 1].column
                        self._inc_strict_pair((lc, rc) if lc <= rc else (rc, lc), changed_strict_pairs)
                misses += n_junc
                self._loc_entries[locus] = loc_entries
                self._loc_jids[locus] = loc_jids
                self._loc_survs[locus] = loc_survs
                self._loc_sums[locus] = loc_sums
            self._total_junc = total_junc
            self._survey_cache_size = total_junc
            finish_dirty_loci: set[Locus] | None = None
        else:
            dirty_loci_set = set(dirty_loci)
            dirty_cols_set = set(dirty_columns)
            dirty_dup_genomes = {
                g for g in layout.genomes if prev_dup.get(g) != layout._dup_columns.get(g)
            }
            for locus in dirty_loci_set:
                prev_loc = self._occ_counts_by_locus.get(locus)
                loc_pos = pos_by_locus.get(locus)
                if loc_pos:
                    new_loc = {col: (1 if type(val) is int else len(val)) for col, val in loc_pos.items()}
                    if prev_loc is None:
                        dirty_cols_set.update(new_loc)
                    else:
                        for col, cnt in new_loc.items():
                            if prev_loc.get(col) != cnt:
                                dirty_cols_set.add(col)
                        for col in prev_loc:
                            if col not in new_loc:
                                dirty_cols_set.add(col)
                    self._occ_counts_by_locus[locus] = new_loc
                else:
                    if prev_loc is not None:
                        dirty_cols_set.update(prev_loc)
                    self._occ_counts_by_locus.pop(locus, None)
            for locus in set(prev_def) | set(cur_defect_cols):
                diff = prev_def.get(locus, frozenset()) ^ cur_defect_cols.get(locus, frozenset())
                if diff:
                    dirty_cols_set.update(diff)

            # Collect exact invalidated positions on non-dirty loci via reverse indexes
            invalidated_pos: dict[Locus, set[int]] = defaultdict(set)
            jid_loc = self._jid_loc
            jid_pos = self._jid_pos
            # 1. Defect changes on non-dirty loci
            for loc in (set(prev_def_by_loc) | set(defects_by_locus)) - dirty_loci_set:
                occs = layout.sequence.get(loc)
                if not occs:
                    continue
                n_junc = len(occs) - 1
                p_def = prev_def_by_loc.get(loc, frozenset())
                c_def = defects_by_locus.get(loc, frozenset())
                for p in p_def ^ c_def:
                    if p < n_junc:
                        invalidated_pos[loc].add(p)
                    if p > 0:
                        invalidated_pos[loc].add(p - 1)
            # 2a. lcol/rcol in dirty_cols_set
            loci_by_genome = layout._loci_by_genome
            for col in dirty_cols_set:
                for g_map in loci_by_genome.values():
                    entry = g_map.get(col)
                    if entry is None:
                        continue
                    for loc in (entry if type(entry) is list else (entry,)):
                        if loc in dirty_loci_set:
                            continue
                        n_junc = len(layout.sequence[loc]) - 1
                        pval = pos_by_locus[loc][col]
                        if type(pval) is int:
                            if pval > 0:
                                invalidated_pos[loc].add(pval - 1)
                            if pval < n_junc:
                                invalidated_pos[loc].add(pval)
                        else:
                            inv = invalidated_pos[loc]
                            for p in pval:
                                if p > 0:
                                    inv.add(p - 1)
                                if p < n_junc:
                                    inv.add(p)
            # 2b. dep_between_cols intersects dirty_cols_set
            bidx = self._between_dep_idx
            for col in dirty_cols_set:
                deps = bidx.get(col)
                if deps:
                    for jid in deps:
                        loc = jid_loc[jid]
                        if loc is not None and loc not in dirty_loci_set:
                            invalidated_pos[loc].add(jid_pos[jid])
            # 3. duplicated_near changed on non-dirty loci
            for g in dirty_dup_genomes:
                diff_cols = prev_dup.get(g, frozenset()) ^ layout._dup_columns.get(g, frozenset())
                g_map = loci_by_genome.get(g)
                if not g_map or not diff_cols:
                    continue
                for col in diff_cols:
                    entry = g_map.get(col)
                    if entry is None:
                        continue
                    for loc in (entry if type(entry) is list else (entry,)):
                        if loc in dirty_loci_set:
                            continue
                        n_junc = len(layout.sequence[loc]) - 1
                        pval = pos_by_locus[loc][col]
                        inv = invalidated_pos[loc]
                        for p in ((pval,) if type(pval) is int else pval):
                            lo = p - 3 if p > 3 else 0
                            hi = p + 3 if p + 3 < n_junc else n_junc
                            for q in range(lo, hi):
                                inv.add(q)
            # 4. has_defect_skip and removed_visible non-empty
            for g, rem in removed_visible.items():
                if rem:
                    deps = self._defect_skip_idx.get(g)
                    if deps:
                        for jid in deps:
                            loc = jid_loc[jid]
                            if loc is not None and loc not in dirty_loci_set:
                                invalidated_pos[loc].add(jid_pos[jid])
            # 5. Inter-chromosomal refuter dependencies
            for g in dirty_dup_genomes:
                deps = self._interchrom_by_genome.get(g)
                if deps:
                    for jid in deps:
                        loc = jid_loc[jid]
                        if loc is not None and loc not in dirty_loci_set:
                            invalidated_pos[loc].add(jid_pos[jid])
            for dl in dirty_loci_set:
                deps = self._interchrom_by_locus.get(dl)
                if deps:
                    for jid in deps:
                        loc = jid_loc[jid]
                        if loc is not None and loc not in dirty_loci_set:
                            invalidated_pos[loc].add(jid_pos[jid])

            # Update dirty loci (re-match by ckey; skip index churn on cache hits!)
            for locus in dirty_loci_set:
                genome = locus[0]
                old_entries = self._loc_entries.pop(locus, None)
                old_jids = self._loc_jids.pop(locus, None)
                old_occs = old_occs_dirty.get(locus)
                old_by_ckey: dict[tuple[GeneKey, GeneKey], tuple[int, tuple, int]] | None = None
                if old_entries is not None and old_jids is not None and old_occs is not None:
                    self._total_junc -= len(old_entries)
                    old_by_ckey = {
                        (old_occs[op].genes[-1], old_occs[op + 1].genes[0]): (old_jids[op], old_entries[op], op)
                        for op in range(len(old_entries))
                    }
                occs = layout.sequence.get(locus)
                if not occs:
                    if old_by_ckey is not None and old_occs is not None:
                        for old_jid, old_e, old_pos in old_by_ckey.values():
                            self._unregister_entry(old_jid, genome, old_e)
                            self._free_jid(old_jid)
                            if old_e[6][1]:
                                lc, rc = old_occs[old_pos].column, old_occs[old_pos + 1].column
                                self._dec_strict_pair((lc, rc) if lc <= rc else (rc, lc), changed_strict_pairs)
                    self._loc_survs.pop(locus, None)
                    self._loc_sums.pop(locus, None)
                    self._loc_support.pop(locus, None)
                    self._loc_refuted.pop(locus, None)
                    self._loc_has_judge.pop(locus, None)
                    continue
                n_occ = len(occs)
                n_junc = n_occ - 1
                if n_junc <= 0:
                    if old_by_ckey is not None and old_occs is not None:
                        for old_jid, old_e, old_pos in old_by_ckey.values():
                            self._unregister_entry(old_jid, genome, old_e)
                            self._free_jid(old_jid)
                            if old_e[6][1]:
                                lc, rc = old_occs[old_pos].column, old_occs[old_pos + 1].column
                                self._dec_strict_pair((lc, rc) if lc <= rc else (rc, lc), changed_strict_pairs)
                    self._loc_entries[locus] = []
                    self._loc_jids[locus] = []
                    self._loc_survs[locus] = []
                    self._loc_sums[locus] = []
                    continue
                self._total_junc += n_junc
                rem_vis = removed_visible.get(genome, frozenset())
                loc_defects = defects_by_locus.get(locus)
                dup_prefix = dup_prefixes[locus]
                loc_entries = []
                loc_jids = []
                loc_survs = []
                loc_sums = []
                for pos in range(n_junc):
                    left_occ, right_occ = occs[pos], occs[pos + 1]
                    lcol, rcol = left_occ.column, right_occ.column
                    old_item = None if old_by_ckey is None else old_by_ckey.pop((left_occ.genes[-1], right_occ.genes[0]), None)
                    if old_item is not None:
                        jid, cached, old_pos = old_item
                        entry = None
                        if loc_defects is not None and (pos in loc_defects or (pos + 1) in loc_defects):
                            entry = defect_entry
                        elif (
                            not cached[0].defect
                            and lcol not in dirty_cols_set
                            and rcol not in dirty_cols_set
                            and (dup_prefix[pos + 4 if pos + 4 < n_occ else n_occ] > dup_prefix[pos - 2 if pos > 2 else 0]) == cached[3]
                            and (not cached[4] or not rem_vis)
                            and cached[2].isdisjoint(dirty_cols_set)
                            and (
                                not cached[5]
                                or (
                                    cached[5].isdisjoint(dirty_dup_genomes)
                                    and cached[1].isdisjoint(dirty_loci_set)
                                )
                            )
                        ):
                            entry = cached
                        if entry is cached:
                            if pos != old_pos:
                                jid_pos[jid] = pos
                        else:
                            if entry is None:
                                raw = _survey_with_deps(layout, locus, pos, pair_cache)
                                summary = _make_survey_summary(raw[0], genome, isolated)
                                entry = (*raw, summary)
                                misses += 1
                            self._unregister_entry(jid, genome, cached)
                            self._register_entry(jid, genome, entry)
                            if pos != old_pos:
                                jid_pos[jid] = pos
                            if cached[6][1] != entry[6][1]:
                                pkey = (lcol, rcol) if lcol <= rcol else (rcol, lcol)
                                if entry[6][1]:
                                    self._inc_strict_pair(pkey, changed_strict_pairs)
                                else:
                                    self._dec_strict_pair(pkey, changed_strict_pairs)
                    else:
                        raw = _survey_with_deps(layout, locus, pos, pair_cache)
                        summary = _make_survey_summary(raw[0], genome, isolated)
                        entry = (*raw, summary)
                        misses += 1
                        jid = self._alloc_jid(locus, pos)
                        self._register_entry(jid, genome, entry)
                        if entry[6][1]:
                            self._inc_strict_pair((lcol, rcol) if lcol <= rcol else (rcol, lcol), changed_strict_pairs)
                    loc_entries.append(entry)
                    loc_jids.append(jid)
                    loc_survs.append(entry[0])
                    loc_sums.append(entry[6])
                if old_by_ckey and old_occs is not None:
                    for old_jid, old_e, old_pos in old_by_ckey.values():
                        self._unregister_entry(old_jid, genome, old_e)
                        self._free_jid(old_jid)
                        if old_e[6][1]:
                            lc, rc = old_occs[old_pos].column, old_occs[old_pos + 1].column
                            self._dec_strict_pair((lc, rc) if lc <= rc else (rc, lc), changed_strict_pairs)
                self._loc_entries[locus] = loc_entries
                self._loc_jids[locus] = loc_jids
                self._loc_survs[locus] = loc_survs
                self._loc_sums[locus] = loc_sums

            # Update only the exact invalidated positions on non-dirty loci
            changed_non_dirty_loci: set[Locus] = set()
            for locus, pos_set in invalidated_pos.items():
                occs = layout.sequence.get(locus)
                if not occs or not pos_set:
                    continue
                n_occ = len(occs)
                genome = locus[0]
                rem_vis = removed_visible.get(genome, frozenset())
                loc_defects = defects_by_locus.get(locus)
                dup_prefix = dup_prefixes[locus]
                loc_entries = self._loc_entries[locus]
                loc_jids = self._loc_jids[locus]
                loc_survs = self._loc_survs[locus]
                loc_sums = self._loc_sums[locus]
                locus_mutated = False
                for pos in pos_set:
                    cached = loc_entries[pos]
                    left_occ, right_occ = occs[pos], occs[pos + 1]
                    lcol, rcol = left_occ.column, right_occ.column
                    entry = None
                    if loc_defects is not None and (pos in loc_defects or (pos + 1) in loc_defects):
                        entry = defect_entry
                    elif (
                        not cached[0].defect
                        and lcol not in dirty_cols_set
                        and rcol not in dirty_cols_set
                        and (dup_prefix[pos + 4 if pos + 4 < n_occ else n_occ] > dup_prefix[pos - 2 if pos > 2 else 0]) == cached[3]
                        and (not cached[4] or not rem_vis)
                        and cached[2].isdisjoint(dirty_cols_set)
                        and (
                            not cached[5]
                            or (
                                cached[5].isdisjoint(dirty_dup_genomes)
                                and cached[1].isdisjoint(dirty_loci_set)
                            )
                        )
                    ):
                        entry = cached
                    if entry is cached:
                        continue
                    if entry is None:
                        raw = _survey_with_deps(layout, locus, pos, pair_cache)
                        summary = _make_survey_summary(raw[0], genome, isolated)
                        entry = (*raw, summary)
                        misses += 1
                    jid = loc_jids[pos]
                    self._unregister_entry(jid, genome, cached)
                    self._register_entry(jid, genome, entry)
                    if cached[6][1] != entry[6][1]:
                        pkey = (lcol, rcol) if lcol <= rcol else (rcol, lcol)
                        if entry[6][1]:
                            self._inc_strict_pair(pkey, changed_strict_pairs)
                        else:
                            self._dec_strict_pair(pkey, changed_strict_pairs)
                    if not locus_mutated:
                        # Copy-on-write lists so any prior _LocusPosMap view stays immutable
                        loc_survs = list(loc_survs)
                        loc_sums = list(loc_sums)
                        self._loc_survs[locus] = loc_survs
                        self._loc_sums[locus] = loc_sums
                        locus_mutated = True
                    loc_entries[pos] = entry
                    loc_survs[pos] = entry[0]
                    loc_sums[pos] = entry[6]
                if locus_mutated:
                    changed_non_dirty_loci.add(locus)

            hits = self._total_junc - misses
            self._survey_cache_size = self._total_junc
            finish_dirty_loci = (dirty_loci_set & layout.sequence.keys()) | changed_non_dirty_loci

        self.stats["survey_hits"] += hits
        self.stats["survey_misses"] += misses
        strict_pairs_t = self._last_strict_pairs_t
        if probe.enabled:
            probe.sample(
                "evaluate:surveyed", round=self.stats["rounds"],
                survey_cache_old=old_cache_size, survey_cache_new=self._survey_cache_size,
                surveyed=self._total_junc, strict_pairs=len(strict_pairs_t),
                survey_hits=self.stats["survey_hits"], survey_misses=self.stats["survey_misses"],
                between_cache=len(layout._between_cache),
                visible_cache=len(layout._visible_cache),
            )
        self._last_surveyed = _LocusPosMap(dict(self._loc_survs), self._total_junc)
        self._last_strict_pairs = {frozenset(p) for p in strict_pairs_t} if include_audit else set()
        self._prev_meta = (
            list(layout.genomes),
            dict(layout.genome_columns),
            dict(layout._dup_columns),
            dict(layout._defects_by_locus),
            cur_defect_cols,
        )

        if not include_audit and self.species_tree is None:
            if finish_dirty_loci is None or not self._loc_support_ready:
                recompute_loci = list(layout.sequence)
            else:
                if changed_strict_pairs:
                    for loc, has_j in self._loc_has_judge.items():
                        if has_j and loc not in finish_dirty_loci:
                            loc_pos = pos_by_locus.get(loc)
                            if loc_pos is None:
                                continue
                            for a, b in changed_strict_pairs:
                                pa = loc_pos.get(a)
                                if pa is None:
                                    continue
                                pb = loc_pos.get(b)
                                if pb is None:
                                    continue
                                if type(pa) is int and type(pb) is int:
                                    if pa - pb == 1 or pb - pa == 1:
                                        finish_dirty_loci.add(loc)
                                        break
                                else:
                                    pas = (pa,) if type(pa) is int else pa
                                    pbs = (pb,) if type(pb) is int else pb
                                    if any(x - y == 1 or y - x == 1 for x in pas for y in pbs):
                                        finish_dirty_loci.add(loc)
                                        break
                recompute_loci = list(finish_dirty_loci)
            for loc in recompute_loci:
                sup, ref, has_j = self._compute_locus_finish_no_audit(
                    loc, layout.sequence[loc], self._loc_sums[loc], strict_pairs_t
                )
                self._loc_support[loc] = sup
                if ref:
                    self._loc_refuted[loc] = ref
                else:
                    self._loc_refuted.pop(loc, None)
                self._loc_has_judge[loc] = has_j
            self._loc_support_ready = True
            pair_refuted: dict[tuple[int, int], set[str]] = {}
            for loc_ref in self._loc_refuted.values():
                for pkey, rset in loc_ref.items():
                    cur = pair_refuted.get(pkey)
                    if cur is None:
                        pair_refuted[pkey] = set(rset)
                    else:
                        cur.update(rset)
            cuts = {
                frozenset(pkey): tuple(f"order_refuted:{g}" for g in sorted(rset))
                for pkey, rset in pair_refuted.items()
                if rset
            }
            result = OrderCuts(
                cuts=cuts,
                unknown={},
                continuations=defaultdict(set),
                junctions=[],
                local_continuations={},
                layout=layout,
                support=_LocusPosMap(dict(self._loc_support), self._total_junc),
                support_genomes={},
                clade_support={},
                pd_support={},
                clade_specific=set(),
            )
        else:
            result = _finish_order_cuts(
                layout, self.model, self._ends, self._starts,
                dict(self._spans) if include_audit else {},
                self._last_surveyed, self._last_strict_pairs,
                min_refuters=self.min_refuters, species_tree=self.species_tree,
                tree_weighting=self.tree_weighting,
                isolated_outgroups=self.isolated_outgroups,
                include_audit=include_audit,
                strict_pairs_t=strict_pairs_t,
                summaries_by_locus=self._loc_sums,
            )
        if probe.enabled:
            probe.sample("evaluate:done", round=self.stats["rounds"], cuts=len(result.cuts))
        return result


def order_cuts(
    panel: Panel,
    model: ColumnModel,
    blocks: list[RawBlock],
    sequences: dict[Locus, list[tuple[int, GeneKey, int]]],
    *,
    min_block_anchors: int = 8,
    atom_gap: int = 6,
    min_refuters: int = 1,
    masked: frozenset[GeneKey] = frozenset(),
    species_tree: SpeciesTree | None = None,
    tree_weighting: str = "root_clade",
    isolated_outgroups: frozenset[str] = frozenset(),
) -> OrderCuts:
    """Classify every junction and derive the global column-pair cuts."""
    isolated = frozenset(isolated_outgroups)
    layout = Layout(sequences)
    ends, starts, spans = block_observations(
        panel, model, blocks, min_block_anchors=min_block_anchors, atom_gap=atom_gap, masked=masked
    )
    strict_pairs_t: set[tuple[int, int]] = set()
    surveyed_by_locus: dict[Locus, list[Survey]] = {}
    summaries_by_locus: dict[Locus, list[tuple]] = {}
    total_junc = 0
    for locus, occs in layout.sequence.items():
        n_junc = len(occs) - 1
        if n_junc <= 0:
            surveyed_by_locus[locus] = []
            summaries_by_locus[locus] = []
            continue
        total_junc += n_junc
        genome = locus[0]
        loc_survs: list[Survey] = []
        loc_sums: list[tuple] = []
        for pos in range(n_junc):
            surv = survey(layout, locus, pos)
            summary = _make_survey_summary(surv, genome, isolated)
            loc_survs.append(surv)
            loc_sums.append(summary)
            if summary[1]:
                lc, rc = occs[pos].column, occs[pos + 1].column
                strict_pairs_t.add((lc, rc) if lc <= rc else (rc, lc))
        surveyed_by_locus[locus] = loc_survs
        summaries_by_locus[locus] = loc_sums
    strict_pairs = {frozenset(p) for p in strict_pairs_t}
    return _finish_order_cuts(
        layout, model, ends, starts, spans,
        _LocusPosMap(surveyed_by_locus, total_junc),
        strict_pairs,
        min_refuters=min_refuters, species_tree=species_tree, tree_weighting=tree_weighting,
        isolated_outgroups=isolated,
        strict_pairs_t=strict_pairs_t,
        summaries_by_locus=summaries_by_locus,
    )
