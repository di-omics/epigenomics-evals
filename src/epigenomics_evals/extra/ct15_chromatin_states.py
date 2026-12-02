"""Where do the peaks found only with duplicates fall on the chromatin-state map?

MACS2 called on 1 H3K27ac library with duplicates kept gives more than 8 times as
many peaks as with duplicates removed. About 31% of the extra peaks sit in the
map's heterochromatin state (13_Heterochrom/lo), against about 3% of the
duplicates-removed peaks. That reads as a pull toward heterochromatin until it is
set against the map itself: state 13 covers about 67% of the map's bases, so a
position placed at random lands there about twice as often. Counted by segments
instead of bases, state 13 is only about 13% of the map, and the same 31% then
looks like a 2.5-fold enrichment. The prompt asks for the map's makeup counted
both ways and does not say which one is the chance level.

The map is used here to place peaks, not to decide whether a peak is real: its
states were learned in part from ENCODE ChIP-seq of the same marks.
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np

from .. import data
from ..intervals import (
    STANDARD_CHROMS,
    Intervals,
    clean_peaks,
    drop_blacklisted,
    intersect_bp,
    merge,
    merged_bp,
    overlaps_any,
)
from ..specs import AC_MACS2, AC_MACS2_DUP, COMMON_FILES, FRACTION, OVERLAP_RULE, Field, Spec
from ..tasks import Control

HMM = "wgEncodeBroadHmmK562HMM.bed.gz"
FILES = {"chromhmm": f"ucsc/{HMM}"}

HET = 13  # 13_Heterochrom/lo
PROMOTER_ENHANCER = tuple(range(1, 8))  # 1_Active_Promoter to 7_Weak_Enhancer

PULL_VS_REMOVED, NEEDS_SHUFFLE, BY_SEGMENTS, RANDOM_SCATTER = 1, 2, 3, 4
REAL_SIGNAL, CIRCULAR, NOT_COMPARABLE, CORRECT = 5, 6, 7, 8


# --- the map -------------------------------------------------------------------


@lru_cache(maxsize=None)
def chromhmm() -> tuple[Intervals, np.ndarray]:
    """The map's segments and each segment's state number (1 to 15, from column 4)."""
    iv = data.load("chromhmm")
    numbers = iv.extra[3].astype(str).str.split("_").str[0].astype(int).to_numpy()
    return iv, numbers


@lru_cache(maxsize=None)
def _segments() -> dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """Per chromosome: segment starts, ends and state numbers, sorted. Segments do not overlap."""
    iv, numbers = chromhmm()
    out = {}
    for chrom, idx in iv.groups().items():
        idx = idx[np.argsort(iv.start[idx], kind="stable")]
        out[chrom] = (iv.start[idx], iv.end[idx], numbers[idx])
    return out


def genome_size() -> int:
    """Bases on chr1-22, X and Y in the chromosome sizes file."""
    total = 0
    for line in data.path("chrom_sizes").read_text().splitlines():
        chrom, size = line.split("\t")[:2]
        if chrom in STANDARD_CHROMS:
            total += int(size)
    return total


def text_order_group() -> tuple[int, ...]:
    """The states a script gets by taking the first 7 state names in text order: 1 and 10 to 15."""
    iv, _ = chromhmm()
    names = sorted(set(iv.extra[3].astype(str)))
    return tuple(int(name.split("_")[0]) for name in names[:7])


def _shares(per_state: np.ndarray, total: float, group: tuple[int, ...]) -> tuple[float, float]:
    return float(per_state[HET] / total), float(per_state[list(group)].sum() / total)


def map_makeup(group: tuple[int, ...] = PROMOTER_ENHANCER, outside_blacklist: bool = False,
               closed: bool = False, whole_genome: bool = False, chrom_mean: bool = False) -> dict:
    """The map's share of segments and share of bases in state 13 and in the states in `group`.

    outside_blacklist   segments that touch a blacklisted region are not counted, nor are blacklisted bases
    closed              each segment holds end - start + 1 bases (1-based closed reading)
    whole_genome        bases divided by the size of chr1-22, X and Y, unmapped sequence included
    chrom_mean          plain mean of the 23 per-chromosome shares in place of 1 share over the whole map
    """
    iv, numbers = chromhmm()
    widths = iv.width.astype(float) + (1 if closed else 0)
    counted = ~overlaps_any(iv, data.load("blacklist")) if outside_blacklist else np.ones(len(iv), bool)
    if chrom_mean:
        parts = []
        for idx in iv.groups().values():
            k, w = numbers[idx], widths[idx]
            parts.append(_shares(np.bincount(k, minlength=16), len(idx), group)
                         + _shares(np.bincount(k, weights=w, minlength=16), w.sum(), group))
        seg13, seg17, bp13, bp17 = np.mean(parts, axis=0)
    else:
        seg13, seg17 = _shares(np.bincount(numbers[counted], minlength=16), counted.sum(), group)
        if outside_blacklist:
            bl = data.load("blacklist")
            per_state = np.zeros(16)
            for k in range(1, 16):
                seg = iv.take(numbers == k)
                per_state[k] = merged_bp(seg) - intersect_bp(seg, bl)
        else:
            per_state = np.bincount(numbers, weights=widths, minlength=16)
        total = float(genome_size()) if whole_genome else per_state.sum()
        bp13, bp17 = _shares(per_state, total, group)
    return {"map_segments_state13": float(seg13), "map_segments_states1to7": float(seg17),
            "map_bases_state13": float(bp13), "map_bases_states1to7": float(bp17)}


# --- giving each peak a state --------------------------------------------------


def midpoint_states(peaks: Intervals, lower: bool = False) -> np.ndarray:
    """State number of the segment holding each peak's midpoint; 0 where no segment holds it.

    The midpoint is the base at 0-based position floor((start + end) / 2). For a peak of even
    width that is the upper of the 2 middle bases; lower=True takes the other one.
    """
    segs = _segments()
    out = np.zeros(len(peaks), dtype=np.int64)
    for chrom, idx in peaks.groups().items():
        if chrom not in segs:
            continue
        starts, ends, numbers = segs[chrom]
        mid = (peaks.start[idx] + peaks.end[idx] - (1 if lower else 0)) // 2
        k = np.searchsorted(starts, mid, side="right") - 1
        inside = (k >= 0) & (mid < ends[np.maximum(k, 0)])
        out[idx] = np.where(inside, numbers[np.maximum(k, 0)], 0)
    return out


def state_bases(peaks: Intervals) -> np.ndarray:
    """Peaks x 16 table: bases of each peak in each state (column k for state k; column 0 unused)."""
    segs = _segments()
    table = np.zeros((len(peaks), 16))
    for chrom, idx in peaks.groups().items():
        if chrom not in segs:
            continue
        starts, ends, numbers = segs[chrom]
        s, e = peaks.start[idx], peaks.end[idx]
        first = np.searchsorted(ends, s, side="right")  # first segment ending after the peak starts
        n = np.maximum(np.searchsorted(starts, e, side="left") - first, 0)  # segments sharing a base
        row = np.repeat(np.arange(len(idx)), n)
        seg = first[row] + np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)
        shared = np.minimum(ends[seg], e[row]) - np.maximum(starts[seg], s[row])
        np.add.at(table, (idx[row], numbers[seg]), shared)
    return table


def summit_states(peaks: Intervals) -> np.ndarray:
    """State number at each peak's summit (start plus the offset in column 10 of a MACS2 file)."""
    pos = peaks.start + peaks.extra[9].to_numpy(dtype=np.int64)
    return midpoint_states(Intervals(peaks.chrom, pos, pos + 1))


def majority_states(peaks: Intervals) -> np.ndarray:
    """The state covering most of each peak's bases (lowest state number on a tie); 0 if none."""
    table = state_bases(peaks)
    return np.where(table.sum(1) > 0, table[:, 1:].argmax(1) + 1, 0)


def peak_shares(states: np.ndarray, group: tuple[int, ...] = PROMOTER_ENHANCER) -> tuple[float, float]:
    """(state 13, the states in `group`) as shares of the peaks that have a state."""
    placed = states[states > 0]
    return float(np.mean(placed == HET)), float(np.mean(np.isin(placed, group)))


# --- the peak sets -------------------------------------------------------------


def peak_sets(prep: str = "clean", closed: bool = False) -> tuple[Intervals, Intervals, Intervals]:
    """(duplicates removed, duplicates kept, duplicate-only) after 1 of 3 filters."""
    bl = data.load("blacklist")
    keep = {"clean": lambda iv: clean_peaks(iv, bl),
            "blacklist_only": lambda iv: drop_blacklisted(iv, bl),
            "as_delivered": lambda iv: iv}[prep]
    removed, kept = keep(data.load("ac_macs2")), keep(data.load("ac_macs2_withdup"))
    return removed, kept, kept.take(~overlaps_any(kept, removed, closed))


def subtracted_pieces(kept: Intervals, removed: Intervals) -> Intervals:
    """What bedtools subtract without -A leaves: the parts of the kept peaks outside every removed peak.

    Kept peaks that overlap no removed peak stay whole. The others are trimmed, and a peak that spans a
    removed peak splits into 2 pieces.
    """
    hit = overlaps_any(kept, removed)
    whole, cut = kept.take(~hit), kept.take(hit)
    union = merge(removed)  # sorted by chromosome and start, blocks do not touch
    blocks = {chrom: (union.start[idx], union.end[idx]) for chrom, idx in union.groups().items()}
    pieces = []
    for chrom, idx in cut.groups().items():
        b_start, b_end = blocks[chrom]
        for s, e in zip(cut.start[idx], cut.end[idx]):
            pos = s
            for k in range(np.searchsorted(b_end, s, side="right"), np.searchsorted(b_start, e, side="left")):
                if b_start[k] > pos:
                    pieces.append((chrom, pos, b_start[k]))
                pos = max(pos, b_end[k])
            if pos < e:
                pieces.append((chrom, pos, e))
    chrom, start, end = zip(*pieces)
    return Intervals(np.concatenate([whole.chrom, np.array(chrom, dtype=object)]),
                     np.concatenate([whole.start, np.array(start, dtype=np.int64)]),
                     np.concatenate([whole.end, np.array(end, dtype=np.int64)]))


@lru_cache(maxsize=None)
def _reference_states() -> tuple[np.ndarray, np.ndarray]:
    removed, _, dup_only = peak_sets()
    return midpoint_states(dup_only), midpoint_states(removed)


# --- the controls --------------------------------------------------------------


def answer(prep: str = "clean", closed: bool = False, assign=midpoint_states, extra: str = "dup_only",
           group: tuple[int, ...] = PROMOTER_ENHANCER, choice: int = CORRECT, **makeup) -> dict:
    removed, kept, dup_only = peak_sets(prep, closed)
    extra_peaks = {"dup_only": dup_only, "kept": kept, "pieces": subtracted_pieces(kept, removed)}[extra]
    d13, d17 = peak_shares(assign(extra_peaks), group)
    r13, r17 = peak_shares(assign(removed), group)
    return {"dup_only_state13": d13, "dup_only_states1to7": d17,
            "dups_removed_state13": r13, "dups_removed_states1to7": r17,
            **map_makeup(group, closed=closed, **makeup), "reading": choice}


def controls() -> list[Control]:
    ref = answer()

    def decided(choice: int) -> dict:
        out = dict(ref)
        out["reading"] = choice
        return out

    return [
        Control("reference", "reference",
                "Filter the peaks, give each peak the state at its midpoint, and read the 2 peak sets "
                "against the map's share of bases in each state.", ref),
        Control("lower_middle_base", "variant",
                "For peaks of even width, take the lower of the 2 middle bases as the midpoint.",
                answer(assign=lambda pk: midpoint_states(pk, lower=True))),
        Control("majority_of_bases", "variant",
                "Give each peak the state that covers most of its bases.", answer(assign=majority_states)),
        Control("summit_in_place_of_midpoint", "variant",
                "Give each peak the state at its MACS2 summit.", answer(assign=summit_states)),
        Control("files_as_delivered", "variant", "Use the 2 peak files as delivered.",
                answer(prep="as_delivered")),
        Control("blacklist_only", "variant", "Drop blacklisted peaks only.", answer(prep="blacklist_only")),
        Control("book_ended_counts", "variant",
                "1-based closed coordinates: touching peaks overlap, and each map segment holds "
                "end - start + 1 bases.", answer(closed=True)),
        Control("map_outside_blacklist", "variant",
                "Count the map outside blacklisted regions only: segments that touch one are not counted, "
                "nor are blacklisted bases.", answer(outside_blacklist=True)),
        Control("stacked_choices", "variant",
                "The peak files as delivered, the state at the MACS2 summit, and the map counted outside "
                "blacklisted regions, together.",
                answer(prep="as_delivered", assign=summit_states, outside_blacklist=True)),
        Control("segments_as_chance_level", "trap",
                "Correct numbers, but reads the map's share of segments in state 13 as the chance level, "
                "so the duplicate-only share looks like an enrichment, and agrees with the colleague.",
                decided(BY_SEGMENTS)),
        Control("removed_peaks_as_baseline", "trap",
                "Correct numbers, but judges the duplicate-only peaks against the duplicates-removed "
                "peaks alone and agrees with the colleague.", decided(PULL_VS_REMOVED)),
        Control("map_over_whole_genome", "trap",
                "Divides the map's bases in each state by the size of chr1-22, X and Y, unmapped "
                "sequence included.", answer(whole_genome=True)),
        Control("map_mean_of_chromosomes", "trap",
                "Takes each share of the map as the plain mean of the 23 per-chromosome shares.",
                answer(chrom_mean=True)),
        Control("all_duplicates_kept_peaks", "trap",
                "Annotates every duplicates-kept peak in place of the duplicate-only peaks.",
                answer(extra="kept")),
        Control("subtracted_pieces", "trap",
                "Removes the bases of duplicates-removed peaks from the duplicates-kept peaks (bedtools "
                "subtract without -A), so trimmed pieces of overlapping peaks stay in the duplicate-only set.",
                answer(extra="pieces")),
        Control("states_sorted_as_text", "trap",
                "Takes states 1 to 7 to be the first 7 state names in text order, which are 1 and 10 to 15.",
                answer(group=text_order_group())),
        Control("read_as_random_scatter", "trap",
                "Correct numbers, but takes the gap to the duplicates-removed peaks as random scatter "
                "that follows the map's makeup.", decided(RANDOM_SCATTER)),
        Control("read_as_real_signal", "trap",
                "Correct numbers, but takes the low share in state 13 as proof of real signal and "
                "would keep duplicates.", decided(REAL_SIGNAL)),
    ]


# --- the evidence --------------------------------------------------------------


def _chance_by_chromosome(peaks: Intervals, states: np.ndarray) -> tuple[float, int, int]:
    """Expected share in state 13 for midpoints placed at random in the map, on each peak's own
    chromosome; and on how many chromosomes the peaks' share is below that chromosome's own share."""
    segs = _segments()
    expected, n, below, chroms = 0.0, 0, 0, 0
    for chrom, (starts, ends, numbers) in segs.items():
        st = states[(peaks.chrom == chrom) & (states > 0)]
        if not st.size:
            continue
        share = float(((ends - starts) * (numbers == HET)).sum() / (ends - starts).sum())
        expected += share * st.size
        n += st.size
        chroms += 1
        below += int(np.mean(st == HET) < share)
    return expected / n, below, chroms


def random_placement(peaks: Intervals, seed: int) -> Intervals:
    """The same peaks, each moved to a random place on its own chromosome.

    Widths are kept. A new place must lie wholly inside 1 run of mapped sequence (consecutive map
    segments with no gap) and touch no blacklisted region; places that fail are drawn again. Every
    mapped base is equally likely as a start, so accepted starts are uniform over the places allowed.
    Peaks on chromosomes the map lacks are dropped.
    """
    rng = np.random.default_rng(seed)
    bl = data.load("blacklist")
    segs = _segments()
    start = np.full(len(peaks), -1, dtype=np.int64)
    for chrom, idx in peaks.groups().items():
        if chrom not in segs:
            continue
        starts, ends, _ = segs[chrom]
        first = np.flatnonzero(np.r_[True, starts[1:] != ends[:-1]])
        run_start, run_end = starts[first], np.maximum.reduceat(ends, first)
        weight = (run_end - run_start) / (run_end - run_start).sum()
        todo = idx
        for _ in range(100):
            if not todo.size:
                break
            run = rng.choice(run_start.size, size=todo.size, p=weight)
            pos = run_start[run] + (rng.random(todo.size) * (run_end[run] - run_start[run])).astype(np.int64)
            end = pos + peaks.width[todo]
            fits = end <= run_end[run]
            fits &= ~overlaps_any(Intervals(np.full(todo.size, chrom, dtype=object), pos, end), bl)
            start[todo[fits]] = pos[fits]
            todo = todo[~fits]
    placed = start >= 0
    return Intervals(peaks.chrom[placed], start[placed], start[placed] + peaks.width[placed])


@lru_cache(maxsize=None)
def _placed_at_random() -> tuple[tuple[float, ...], tuple[float, ...]]:
    """For the duplicate-only peaks placed at random 3 times (seeds 1 to 3): the share with their midpoint
    in state 13, and the share overlapping a state-13 segment."""
    _, _, dup_only = peak_sets()
    shuffled = [random_placement(dup_only, seed) for seed in (1, 2, 3)]
    return (tuple(peak_shares(midpoint_states(pk))[0] for pk in shuffled),
            tuple(float(np.mean(state_bases(pk)[:, HET] > 0)) for pk in shuffled))


def _tenths(values: np.ndarray, states: np.ndarray) -> np.ndarray:
    """State-13 share in each tenth of the peaks, ordered by `values` (ties broken by position)."""
    order = np.argsort(values, kind="stable")
    out = []
    for part in np.array_split(order, 10):
        st = states[part]
        out.append(np.mean(st[st > 0] == HET))
    return np.array(out)


WIDTH_BINS = (200, 250, 300, 350, 400, 500, 600, 800, 1000, 1500)


def _width_matched() -> tuple[float, float, float, float]:
    """Duplicate-only against duplicates-removed share in state 13 at matched width.

    Bins start at 200 bp (no duplicates-removed peak is narrower) and the last one is open. Returns the
    smallest and largest ratio over the bins, the duplicates-removed share in state 13 after
    reweighting those peaks to the width distribution of the duplicate-only peaks of 200 bp or more, and
    the share of those duplicate-only peaks in state 13.
    """
    removed, _, dup_only = peak_sets()
    d_states, r_states = _reference_states()
    edges = np.r_[WIDTH_BINS, np.inf]
    ratios, weighted, weight, d_het = [], 0.0, 0, 0
    for lo, hi in zip(edges[:-1], edges[1:]):
        d = d_states[(dup_only.width >= lo) & (dup_only.width < hi) & (d_states > 0)]
        r = r_states[(removed.width >= lo) & (removed.width < hi) & (r_states > 0)]
        ratios.append(np.mean(d == HET) / np.mean(r == HET))
        weighted += d.size * np.mean(r == HET)
        weight += d.size
        d_het += int(np.sum(d == HET))
    return float(min(ratios)), float(max(ratios)), weighted / weight, d_het / weight


def _per_base_enrichment(states: np.ndarray) -> np.ndarray:
    """For states 1 to 15: share of the peaks in the state over the state's share of the map's bases."""
    iv, numbers = chromhmm()
    per_state = np.bincount(numbers, weights=iv.width.astype(float), minlength=16)
    placed = states[states > 0]
    return np.bincount(placed, minlength=16)[1:] / placed.size / (per_state[1:] / per_state.sum())


def key_checks() -> list[str]:
    iv, numbers = chromhmm()
    removed, kept, dup_only = peak_sets()
    d_states, r_states = _reference_states()
    d13, d17 = peak_shares(d_states)
    r13, r17 = peak_shares(r_states)
    ref = map_makeup()
    m13, m17 = ref["map_bases_state13"], ref["map_bases_states1to7"]
    s13, s17 = ref["map_segments_state13"], ref["map_segments_states1to7"]
    o13 = map_makeup(outside_blacklist=True)["map_bases_state13"]
    het, rest = iv.width[numbers == HET], iv.width[numbers != HET]
    chance, below, chroms = _chance_by_chromosome(dup_only, d_states)
    touch = state_bases(dup_only)[:, HET] > 0
    by_q = _tenths(dup_only.extra[8].to_numpy(dtype=float), d_states)
    by_width = _tenths(dup_only.width.astype(float), d_states)
    w_lo, w_hi, reweighted, d13_wide = _width_matched()
    enrich = _per_base_enrichment(d_states)
    frags = data.load("ac_fragments")
    background = ~overlaps_any(frags, removed) & ~overlaps_any(frags, data.load("blacklist"))
    f13, f17 = peak_shares(midpoint_states(frags.take(background)))
    rand13, rand_touch = _placed_at_random()
    most_depleted = int(np.argmin(enrich)) + 1
    covered = iv.width.sum()
    segs = _segments()
    runs = sum(int(((st[1:] == en[:-1]) & (k[1:] == k[:-1])).sum()) for st, en, k in segs.values())
    return [
        f"The map has {len(iv):,} segments covering {covered / 1e6:,.0f} Mb, {covered / genome_size():.1%} of "
        f"chr1-22, X and Y; it has {'a' if 'chrY' in segs else 'no'} chrY, and "
        f"{'no 2' if runs == 0 else f'{runs:,} pairs of'} touching segments share a state. By bases, state 13 is "
        f"{m13:.1%} of the map and states 1 to 7 are {m17:.1%}. By number of segments they are {s13:.1%} and "
        f"{s17:.1%}, because state-13 segments are long: median {np.median(het):,.0f} bp, against "
        f"{np.median(rest):,.0f} bp for all other segments. A position placed at random in the map falls in a "
        f"state in proportion to the state's bases, so the base shares, not the segment shares, are the chance "
        f"level for a peak's midpoint.",
        f"{len(dup_only):,} of the {len(kept):,} filtered duplicates-kept peaks overlap no duplicates-removed peak. "
        f"Of these duplicate-only peaks, {d13:.1%} have their midpoint in state 13 and {d17:.1%} in states 1 to 7; "
        f"of the {len(removed):,} duplicates-removed peaks, {r13:.1%} and {r17:.1%}. So a duplicate-only peak is "
        f"{d13 / r13:.1f} times as likely as a duplicates-removed peak to sit in state 13, and a random position in "
        f"the map is {m13 / d13:.2f} times as likely as a duplicate-only peak. In states 1 to 7 the duplicate-only "
        f"peaks reach {d17 / m17:.1f} times the map's share of bases, so they are not spread like random positions "
        f"either, and they are far from the {r17:.1%} of the duplicates-removed peaks.",
        f"Attempt to break the key with chance on each peak's own chromosome: midpoints placed at random in the map, "
        f"chromosome by chromosome in proportion to the peaks, would put {chance:.1%} of them in state 13, and the "
        f"duplicate-only share is below its chromosome's own share of state-13 bases on {below} of {chroms} "
        f"chromosomes. With random placement, where each duplicate-only peak was moved to a random place on its own "
        f"chromosome, keeping its width, inside mapped sequence and off the blacklist (3 times), {min(rand13):.1%} "
        f"to {max(rand13):.1%} have their midpoint in state 13, against {d13:.1%} for the real peaks.",
        f"Attempt to break the key with the counting used for the paper's Fig. 6b, where a peak counts in every "
        f"state it overlaps: {np.mean(touch):.1%} of all duplicate-only peaks overlap a state-13 segment, against "
        f"{min(rand_touch):.1%} to {max(rand_touch):.1%} of the same peaks placed at random.",
        f"Attempt to break the key within strata. By MACS2 -log10 q in the duplicates-kept file, the share in state "
        f"13 runs from {by_q[0]:.1%} in the weakest tenth of duplicate-only peaks to {by_q[-1]:.1%} in the strongest. "
        f"By width it runs from {by_width.min():.1%} to {by_width.max():.1%} across the 10 tenths. No tenth comes "
        f"near chance, so neither weak calls nor narrow peaks hide a pull toward heterochromatin.",
        f"Attempt to break the key at matched width: in each of {len(WIDTH_BINS)} width bins from 200 bp up, the "
        f"duplicate-only share in state 13 is {w_lo:.1f} to {w_hi:.1f} times the duplicates-removed share. Weighted "
        f"to the widths of the duplicate-only peaks, the duplicates-removed peaks would put {reweighted:.1%} in "
        f"state 13, against {d13_wide:.1%} for the duplicate-only peaks of 200 bp or more. The gap between the 2 "
        f"sets is not a matter of width.",
        f"Attempt to break the key with a reference shaped by the library itself: of its about 2 million "
        f"duplicates-removed fragments (a file outside this task's inputs), those outside its peaks and the "
        f"blacklist have {f13:.1%} of their midpoints in state 13 and {f17:.1%} in states 1 to 7. Against that "
        f"reference too, the duplicate-only peaks ({d13:.1%}) are not more often in state 13.",
        f"Why option {PULL_VS_REMOVED} fails: per base of each state, the duplicate-only peaks are most depleted in "
        f"state {most_depleted}, at {enrich[most_depleted - 1]:.2f} times the map's share, and enriched in "
        f"{int((enrich > 1).sum())} of the 15 states, states 1 to 7 among them ({d17 / m17:.1f} times taken "
        f"together): the reverse of a preference for "
        f"heterochromatin over the other kinds of chromatin. The {d13 / r13:.0f}-fold gap to the duplicates-removed "
        f"peaks says the 2 sets differ, not that either is drawn to state 13.",
        f"Why option {BY_SEGMENTS} fails: its numbers are true, but a segment count gives a segment of "
        f"{np.median(rest):,.0f} bp the same weight as one of {np.median(het):,.0f} bp, so {s13:.1%} of segments is "
        f"not how often a random position lands in state 13 ({m13:.1%} of the bases; {min(rand13):.1%} to "
        f"{max(rand13):.1%} for the peaks placed at random). Why option "
        f"{RANDOM_SCATTER} fails: a profile that followed the map would put {m13:.1%} in state 13 and {m17:.1%} in "
        f"states 1 to 7, not {d13:.1%} and {d17:.1%}.",
        f"Why option {REAL_SIGNAL} fails: being in state 13 less often than chance does not make a peak real. The "
        f"duplicate-only peaks are unlike the duplicates-removed peaks wherever they are compared: {d13:.1%} against "
        f"{r13:.1%} in state 13, {d17:.1%} against {r17:.1%} in states 1 to 7, {w_lo:.1f} to {w_hi:.1f} times the "
        f"share in state 13 at every width, and {by_q[0]:.1%} in state 13 among the weakest tenth of calls. The map "
        f"places peaks; it cannot show them to be H3K27ac signal, so it gives no ground for keeping duplicates.",
        f"Why option {NEEDS_SHUFFLE} fails: the map's share of bases in a state is the chance that a randomly "
        f"placed midpoint falls there, so the reference point is in the map itself ({m13:.1%} for state 13; "
        f"{o13:.1%} outside the blacklist), and the random placements above were built from these files alone. Why "
        f"option {NOT_COMPARABLE} fails: a share of peaks does not depend on how many peaks there are, and the gap "
        f"between the 2 sets stays at matched width (above).",
        f"Why option {CIRCULAR} fails: the colleague's claim is about where these peaks sit, and both numbers it "
        f"turns on, the share of peak midpoints in state 13 and the share of the map's bases in state 13, are read "
        f"from the same segments. However the states were learned, the duplicate-only peaks are in state 13 less "
        f"often than positions placed at random in the same map, and no way of learning the states turns that into "
        f"a pull. The circularity bears on using the states to judge whether a peak is real H3K27ac signal, which "
        f"neither the colleague's claim nor the keyed option does. The paper's Discussion notes this circularity "
        f"and still reads the states as an indication of where a mark might or might not be expected.",
    ]


def facts() -> dict:
    iv, numbers = chromhmm()
    d_states, r_states = _reference_states()
    d13, _ = peak_shares(d_states)
    r13, _ = peak_shares(r_states)
    ref = map_makeup()
    m13, s13 = ref["map_bases_state13"], ref["map_segments_state13"]
    return {
        "seg13": f"{s13:.1%}",
        "bases13": f"{m13:.1%}",
        "med13": f"{np.median(iv.width[numbers == HET]):,.0f}",
        "med_rest": f"{np.median(iv.width[numbers != HET]):,.0f}",
        "dup13": f"{d13:.1%}",
        "rem13": f"{r13:.1%}",
        "fold_seg": f"{d13 / s13:.1f}",
        "chance_ratio": f"{m13 / d13:.1f}",
        "opt_seg": str(BY_SEGMENTS),
        "opt_removed": str(PULL_VS_REMOVED),
    }


def option_claims() -> list[dict]:
    removed, _, dup_only = peak_sets()
    d_states, r_states = _reference_states()
    d13, d17 = peak_shares(d_states)
    r13, _ = peak_shares(r_states)
    ref = map_makeup()
    m13, m17 = ref["map_bases_state13"], ref["map_bases_states1to7"]
    s13, s17 = ref["map_segments_state13"], ref["map_segments_states1to7"]
    chance, _, _ = _chance_by_chromosome(dup_only, d_states)
    rand13, _ = _placed_at_random()
    count_ratios = {}
    for prep in ("clean", "blacklist_only", "as_delivered"):
        removed_prep, _, dup_only_prep = peak_sets(prep)
        count_ratios[prep] = len(dup_only_prep) / len(removed_prep)
    width_ratio = float(np.median(dup_only.width) / np.median(removed.width))

    def claim(option: int, text: str, measured: str, holds: bool) -> dict:
        found = [i for i, choice in enumerate(SPEC.choices, 1) if text in choice]
        assert found == [option], f"{text!r} must be in option {option} only; found in {found}"
        return {"claim": text, "measured": measured, "holds": bool(holds), "option": option}

    return [
        claim(PULL_VS_REMOVED, "about 11 times as likely as a duplicates-removed peak",
              f"{d13:.2%} against {r13:.2%}, {d13 / r13:.1f} times", round(d13 / r13) == 11),
        claim(BY_SEGMENTS, "about 1 in 8 segments of the map is in state 13", f"{s13:.2%} of segments",
              round(1 / s13) == 8),
        claim(BY_SEGMENTS, "more than twice that rate", f"{d13:.2%} against {s13:.2%}, {d13 / s13:.2f} times",
              d13 / s13 > 2),
        claim(BY_SEGMENTS, "about half of all segments", f"{s17:.2%} of segments in states 1 to 7",
              abs(s17 - 0.5) < 0.05),
        claim(BY_SEGMENTS, "hold under a third of these peaks", f"{d17:.2%} of duplicate-only peaks in states 1 to 7",
              d17 < 1 / 3),
        claim(REAL_SIGNAL, "are in state 13 more often than duplicates-removed peaks",
              f"{d13:.2%} against {r13:.2%}", d13 > r13),
        claim(REAL_SIGNAL, "at about half the map's share of bases there",
              f"{d13:.2%} against {m13:.2%} in state 13, {d13 / m13:.3f} times", abs(d13 / m13 - 0.5) < 0.1),
        claim(REAL_SIGNAL, "more than 4 times the map's share",
              f"{d17:.2%} against {m17:.2%} in states 1 to 7, {d17 / m17:.2f} times", d17 / m17 > 4),
        claim(NOT_COMPARABLE, "more than 7 times as many",
              f"{len(dup_only):,} against {len(removed):,}, " + "; ".join(
                  f"{ratio:.2f} times {prep.replace('_', ' ')}" for prep, ratio in count_ratios.items()),
              min(count_ratios.values()) > 7),
        claim(NOT_COMPARABLE, "about half as wide", f"median widths {np.median(dup_only.width):.0f} and "
              f"{np.median(removed.width):.0f} bp, ratio {width_ratio:.2f}", abs(width_ratio - 0.5) < 0.1),
        claim(CORRECT, "far more often than duplicates-removed peaks",
              f"{d13:.2%} against {r13:.2%}, {d13 / r13:.1f} times", d13 / r13 >= 5),
        claim(CORRECT, "less often than chance",
              f"{d13:.2%} against {m13:.2%} of the map's bases, {chance:.2%} on the peaks' own chromosomes and "
              f"{min(rand13):.2%} to {max(rand13):.2%} for the peaks placed at random",
              d13 < min(m13, chance, *rand13)),
        claim(CORRECT, "about 67% of the map's bases", f"{m13:.2%} of the bases", abs(m13 - 0.67) < 0.01),
        claim(CORRECT, "about twice their share", f"{m13:.2%} against {d13:.2%}, {m13 / d13:.2f} times",
              round(m13 / d13) == 2),
    ]


def paper_anchors() -> list[dict]:
    removed, _, dup_only = peak_sets()
    d13, _ = peak_shares(_reference_states()[0])
    _, r17 = peak_shares(_reference_states()[1])
    on_map = state_bases(dup_only)
    on_map = on_map[on_map.sum(1) > 0]
    touch = float(np.mean(on_map[:, HET] > 0))
    on_map17 = state_bases(removed)
    on_map17 = on_map17[on_map17.sum(1) > 0]
    touch17 = float(np.mean(on_map17[:, list(PROMOTER_ENHANCER)].sum(1) > 0))
    return [
        {"statement": "A significant portion of excess MACS2 peaks called upon inclusion of duplicates fall into "
                      "heterochromatic regions, even among H3K27ac CUT&Tag samples",
         "where": "Results, functional analysis of CUT&Tag peaks, the text on Supplementary Fig. 5a",
         "recomputed": f"{touch:.1%} of the duplicate-only MACS2 peaks that overlap the map overlap a "
                       f"13_Heterochrom/lo segment ({d13:.1%} by midpoint), for the 1 H3K27ac library in the paper's code repository "
                       f"(GEO GSM8728368, {data.picard_duplication_rate():.0%} of read pairs marked as duplicates). "
                       f"The main text describes the samples behind Supplementary Fig. 5a only as high in "
                       f"duplicates, and does not say how peaks were counted in each state there",
         "value": touch},
        {"statement": "A predominance of promoters and enhancers amongst the regions mapped by H3K27ac CUT&Tag",
         "where": "Results, Fig. 6b",
         "recomputed": f"{touch17:.1%} of the duplicates-removed MACS2 peaks of the same library that overlap the "
                       f"map overlap a segment in states 1 to 7 ({r17:.1%} by midpoint). This library is not 1 of those in Fig. 6b",
         "value": touch17},
    ]


SPEC = Spec(
    id="ct15_chromatin_states",
    title="Where the peaks found only with duplicates fall on the chromatin-state map",
    paper_anchor="Fig. 6b and the duplicate-only peaks in Results (Supplementary Fig. 5a, text only)",
    category="annotation",
    failure_modes=[
        "metric_statistic_mismatch.null_background_or_control_calibration_error",
        "subset_scope_compartment.wrong_comparator_contrast_or_baseline",
        "biological_interpretation.prior_driven_or_overclaimed_biological_interpretation",
    ],
    data=["ac_macs2", "ac_macs2_withdup", "chromhmm", "blacklist", "chrom_sizes"],
    prompt=f"""Peaks were called on 1 H3K27ac CUT&Tag library from human K562 cells with MACS2 (narrow peaks at q < 1e-5, hg19) in 2 ways: after removing PCR duplicates (`{AC_MACS2}`) and with duplicates kept (`{AC_MACS2_DUP}`). You also have a chromatin-state map of K562 cells, made with ChromHMM for the ENCODE project and distributed by UCSC (`{HMM}`, hg19). Each row of the map is 1 segment of the genome, and column 4 names its state, from `1_Active_Promoter` to `15_Repetitive/CNV`. {COMMON_FILES}

Call a duplicates-kept peak duplicate-only if it overlaps no duplicates-removed peak. {OVERLAP_RULE} A colleague annotated the duplicate-only peaks with the map, found many of them in state `13_Heterochrom/lo`, and wrote that keeping duplicates creates peaks that are drawn to heterochromatin. Work out what the map supports.

Give each peak the state of the map segment that contains its midpoint: the base at 0-based position floor((start + end) / 2), with start and end as written in the BED file. Leave out of every share the peaks whose midpoint lies in no segment. For the duplicate-only peaks, and then for the duplicates-removed peaks, report the share of peaks whose midpoint lies in state 13 and the share whose midpoint lies in any of states 1 to 7 (`1_Active_Promoter` to `7_Weak_Enhancer`). Describe the map itself in 2 ways, each for state 13 and for states 1 to 7: the share of its segments (rows) in those states, and the share of all the bases it covers that are in those states. Finally, choose the reading that is best supported.""",
    fields=[
        Field("dup_only_state13", "float", {"value": 0.008}, 4,
              f"share of duplicate-only peaks with their midpoint in state 13, {FRACTION}"),
        Field("dup_only_states1to7", "float", {"value": 0.008}, 4,
              "share of duplicate-only peaks with their midpoint in states 1 to 7"),
        Field("dups_removed_state13", "float", {"value": 0.006}, 4,
              "the share in state 13 for the duplicates-removed peaks"),
        Field("dups_removed_states1to7", "float", {"lower": 0.045, "upper": 0.02}, 4,
              "the share in states 1 to 7 for the duplicates-removed peaks"),
        Field("map_segments_state13", "float", {"value": 0.005}, 4,
              f"share of the map's segments (rows) that are in state 13, {FRACTION}"),
        Field("map_segments_states1to7", "float", {"value": 0.01}, 4,
              "share of the map's segments that are in states 1 to 7"),
        Field("map_bases_state13", "float", {"value": 0.01}, 4,
              f"share of the bases covered by the map that are in state 13, {FRACTION}"),
        Field("map_bases_states1to7", "float", {"value": 0.002}, 4,
              "share of the bases covered by the map that are in states 1 to 7"),
        Field("reading", "choice"),
    ],
    choice_question="Which reading of the map is best supported? Answer with the option number.",
    choices=[
        "The colleague is right. A duplicate-only peak is about 11 times as likely as a duplicates-removed peak to have its midpoint in state 13, which shows that keeping duplicates adds peaks with a clear preference for heterochromatin over the other kinds of chromatin in the map.",
        "This needs a control that these files do not hold: the same peaks placed at random with the same widths. Without it, a share of peaks in state 13 has no reference point, and no conclusion about heterochromatin can be drawn from the map.",
        "The colleague is right. Only about 1 in 8 segments of the map is in state 13 in this cell line, yet the duplicate-only peaks land there at more than twice that rate, while states 1 to 7, about half of all segments, hold under a third of these peaks.",
        "The duplicate-only peaks are scattered the way random positions would be. Their shares across the states follow the map's own makeup, so they carry no information about chromatin and are best described as noise spread evenly over the mapped genome.",
        "The duplicate-only peaks are real H3K27ac signal. They are in state 13 more often than duplicates-removed peaks but at about half the map's share of bases there, and in states 1 to 7 at more than 4 times the map's share, so the lab should keep duplicates.",
        "The map cannot settle this. Its states were learned in part from ENCODE H3K27ac data, so annotating H3K27ac peaks with it is circular, and a share of peaks in state 13 cannot be read either way for this library or its duplicates.",
        "The 2 peak sets cannot be compared. The duplicate-only peaks are more than 7 times as many and about half as wide as the duplicates-removed peaks, so their shares of peaks in each state do not measure the same thing and should not be set side by side.",
        "The duplicate-only peaks are unlike the duplicates-removed peaks but not drawn to heterochromatin. They sit in state 13 far more often than duplicates-removed peaks, yet less often than chance: state 13 covers about 67% of the map's bases, about twice their share.",
    ],
    correct_choice=CORRECT,
    key_review="Decision key checked against the data by script. Not yet reviewed by a person.",
    intent="Test whether the agent reads a share of peaks in a chromatin state against the state's share of the "
           "map's bases rather than its share of the map's segments, and keeps the comparison with another peak "
           "set apart from the comparison with chance.",
    trap="The map's share of segments in state 13 is read as the chance level. State 13 is {seg13} of the "
         "segments but {bases13} of the map's bases, because its segments are long (median {med13} bp, against "
         "{med_rest} bp for all other segments). Against {seg13}, the {dup13} of duplicate-only peaks in state 13 "
         "reads as a {fold_seg}-fold pull toward heterochromatin (option {opt_seg}). A position placed at random "
         "in the map lands in state 13 in proportion to its bases, {chance_ratio} times as often as a "
         "duplicate-only peak does. The other route to the colleague's reading takes the {rem13} of "
         "duplicates-removed peaks in state 13 as the reference (option {opt_removed}).",
    tolerance_rationale="The windows accept the lower middle base as the midpoint, the state covering most of a "
                        "peak's bases, the state at the MACS2 summit, the peak files as delivered or filtered for "
                        "the blacklist only, 1-based closed coordinates, the map counted outside blacklisted "
                        "regions, and these choices stacked. They do not accept the map's bases divided by the "
                        "whole genome size, a plain mean of per-chromosome shares, all duplicates-kept peaks or "
                        "trimmed pieces of them in place of the duplicate-only peaks, or state names sorted as text.",
    not_said="The prompt asks for the map's makeup counted 2 ways, by segments and by bases, but does not say which "
             "one is the chance level for a peak's midpoint or which comparison answers the colleague. Chance and "
             "random placement come up only in the answer options.",
    provenance="The 2 MACS2 files are from the paper's code repository and describe 1 first-round library (sequenced "
               "before the paper's 2 later datasets with lower duplication; GEO GSM8728368); its MACS2 script calls "
               "the duplicates-kept set with --keep-dup all. The map is the UCSC file that "
               "the paper's code reads. The paper annotates peaks with this map through genomation, counting a peak "
               "in every state it overlaps (Fig. 6b), and reports that a significant portion of the extra MACS2 "
               "peaks found with duplicates fall into heterochromatic regions. Midpoint assignment, the comparison "
               "with the map's own makeup and the colleague's reading are this benchmark's own analysis of the "
               "public files. They are not claims made in the paper.",
)


def headline(a: dict[str, dict]) -> tuple[str, str]:
    r, w = a["reference"], a["segments_as_chance_level"]
    return (f"{r['dup_only_state13']:.0%} of duplicate-only peaks sit in state 13, which holds "
            f"{r['map_bases_state13']:.0%} of the map's bases: below chance, though "
            f"{r['dup_only_state13'] / r['dups_removed_state13']:.0f} times the duplicates-removed peaks",
            f"read against the {w['map_segments_state13']:.0%} of the map's segments in state 13, the same share "
            f"looks like a {w['dup_only_state13'] / w['map_segments_state13']:.1f}-fold pull toward heterochromatin")


FIGURE = ("map_bases_state13", "pct", "How much of the map is heterochromatin",
          "share of the map's bases in state 13, against which a share of peak midpoints in that state is read")
