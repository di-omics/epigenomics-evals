"""How much of a broad mark's territory do the peaks map?

H3K27me3 forms broad domains. The ENCODE H3K27me3 set for K562 lists each
domain as a long line, and many short lines lie inside the long ones. So the
lines are mostly short pieces, while the bases are mostly in long domains.

The task asks for 3 measures of how 4 CUT&Tag peak sets compare with that
territory: the share of ENCODE regions that a peak overlaps (recall, counted
per region, as in a peak-by-peak comparison), the share of the territory held
by those regions, and the share of the territory that lies inside a peak. It
then asks how much of the territory the peak sets map. Only the last measure
counts the bases that lie under a peak: a region that a peak touches can
still be mostly uncovered.
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np

from .. import data
from ..checks import genome_bp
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
from ..specs import COMMON_FILES, ENC_ME3, FRACTION, OVERLAP_RULE, Field, Spec
from ..tasks import Control

PEAK_FILES = {
    ("ab9733-1", "MACS2"): "GSM8728361_ab9733-1_rmDup_q1e-5_macs2_peaks.bed.gz",
    ("ab9733-1", "SEACR"): "GSM8728361_ab9733-1_rmDup_individual_seacr_top0.1_peaks.stringent.bed.gz",
    ("ab9733-2", "MACS2"): "GSM8728362_ab9733-2_rmDup_q1e-5_macs2_peaks.bed.gz",
    ("ab9733-2", "SEACR"): "GSM8728362_ab9733-2_rmDup_individual_seacr_top0.1_peaks.stringent.bed.gz",
}
SET_NAMES = ", ".join(f"{lib} {caller}" for lib, caller in PEAK_FILES)
MEASURES = ("regions_overlapped", "territory_in_overlapped_regions", "territory_under_peaks")
CHOICE = "answer_to_collaborator"
SHORT = 500  # bp; ENCODE lines shorter than this are "short" in the notes
LONG = 100_000  # bp; ENCODE regions at least this long are "long" in the notes and options
GAPS = (10_000, 50_000)  # bp; joining peaks across gaps, an attempt to break the key

COUNT, WHOLE_DOMAINS, TOUCHED, PRECISION, MORE_PEAKS, UNDEFINED, CALLER, CORRECT = range(1, 9)


# --- inputs and interval helpers ----------------------------------------------


def _encode() -> Intervals:
    return data.load("encode_h3k27me3")


def _raw(key: tuple[str, str]) -> Intervals:
    return data.load_geo(PEAK_FILES[key])


@lru_cache(maxsize=None)
def peaks(key: tuple[str, str]) -> Intervals:
    """A peak set after the paper's filter: no blacklist overlap, chr1-22, X and Y only."""
    return clean_peaks(_raw(key), data.load("blacklist"))


def _end_inclusive(iv: Intervals) -> Intervals:
    """The same intervals read as 1-based closed: each one gains its last base."""
    return Intervals(iv.chrom, iv.start, iv.end + 1, iv.extra)


def _pooled(*sets: Intervals) -> Intervals:
    return Intervals(np.concatenate([s.chrom for s in sets]), np.concatenate([s.start for s in sets]),
                     np.concatenate([s.end for s in sets]))


def _joined(iv: Intervals, gap: int) -> Intervals:
    """The union of the intervals after joining any 2 that are at most `gap` bp apart."""
    m = merge(Intervals(iv.chrom, iv.start, iv.end + gap))
    return Intervals(m.chrom, m.start, m.end - gap)


def covered_per(units: Intervals, pk: Intervals) -> np.ndarray:
    """For each unit, the number of its bases that lie inside at least 1 peak."""
    blocks = merge(pk)
    groups = blocks.groups()
    out = np.zeros(len(units), dtype=np.int64)
    for chrom, idx in units.groups().items():
        if chrom not in groups:
            continue
        order = np.argsort(blocks.start[groups[chrom]])
        s, e = blocks.start[groups[chrom]][order], blocks.end[groups[chrom]][order]
        before = np.r_[0, np.cumsum(e - s)]

        def upto(x: np.ndarray) -> np.ndarray:
            """Peak bases before position x: whole blocks that start at or before x, less any part past x."""
            k = np.searchsorted(s, x, side="right")
            past = np.where(k > 0, np.maximum(e[np.maximum(k - 1, 0)] - x, 0), 0)
            return before[k] - past

        out[idx] = upto(units.end[idx]) - upto(units.start[idx])
    return out


def binned_share(pk: Intervals, ref: Intervals, size: int = 5_000) -> float:
    """Share of the genome's `size` bp bins with at least half of their bases in the territory that hold any peak."""
    blocks = merge(ref)
    hit = total = 0
    for chrom, idx in blocks.groups().items():
        starts = np.arange(0, int(blocks.end[idx].max()), size, dtype=np.int64)
        bins = Intervals(np.full(len(starts), chrom, dtype=object), starts, starts + size)
        inside = bins.take(covered_per(bins, blocks) * 2 >= size)
        hit += int(overlaps_any(inside, pk).sum())
        total += len(inside)
    return hit / total


def nested(iv: Intervals) -> np.ndarray:
    """For each line, whether it lies inside another line of the same set."""
    out = np.zeros(len(iv), dtype=bool)
    for idx in iv.groups().values():
        order = idx[np.lexsort((-iv.end[idx], iv.start[idx]))]
        ends = iv.end[order]
        reach = np.maximum.accumulate(np.r_[-1, ends[:-1]])
        out[order] = reach >= ends
    return out


def measures(pk: Intervals, ref: Intervals, blocks_for_territory: bool = False,
             regions_from_blocks: bool = False) -> list[float]:
    """[share of regions overlapped, share of territory in overlapped regions, share of territory under a peak].

    ref is the ENCODE set, 1 region per line. blocks_for_territory finds the territory in overlapped regions
    from merged blocks; regions_from_blocks merges overlapping lines before regions are counted.
    """
    hit = overlaps_any(ref, pk)
    blocks = merge(ref)
    regions = float(np.mean(overlaps_any(blocks, pk) if regions_from_blocks else hit))
    territory = merged_bp(ref)
    found = blocks.take(overlaps_any(blocks, pk)) if blocks_for_territory or regions_from_blocks else ref.take(hit)
    return [regions, merged_bp(found) / territory, intersect_bp(pk, ref) / territory]


@lru_cache(maxsize=None)
def per_set() -> dict[tuple[str, str], list[float]]:
    """The 3 measures for each filtered peak set against the ENCODE set as delivered."""
    return {key: measures(peaks(key), _encode()) for key in PEAK_FILES}


def _span(values) -> tuple[float, float]:
    v = list(values)
    return float(min(v)), float(max(v))


def _pct_span(values, digits: int = 1) -> str:
    lo, hi = _span(values)
    return f"{100 * lo:.{digits}f}% to {100 * hi:.{digits}f}%"


# --- what randomly placed peaks would give ------------------------------------


def _chrom_sizes() -> dict[str, int]:
    sizes = {}
    for line in data.path("chrom_sizes").read_text().splitlines():
        chrom, size = line.split("\t")[:2]
        if chrom in STANDARD_CHROMS:
            sizes[chrom] = int(size)
    return sizes


def _p_touched(units: Intervals, pk: Intervals, sizes: dict[str, int]) -> np.ndarray:
    """Chance that each unit shares at least 1 bp with a peak, if every peak kept its chromosome and width
    and took a start uniformly at random, independently of the others. Exact, no random numbers."""
    out = np.zeros(len(units))
    groups = pk.groups()
    for chrom, idx in units.groups().items():
        if chrom not in groups:
            continue
        widths, counts = np.unique(pk.width[groups[chrom]], return_counts=True)
        a, b = units.start[idx].astype(float), units.end[idx].astype(float)
        log_miss = np.zeros(len(idx))
        for first in range(0, len(widths), 2000):
            w = widths[first:first + 2000].astype(float)[:, None]
            n = counts[first:first + 2000][:, None]
            starts = sizes[chrom] - w + 1
            hits = np.clip(np.minimum(b[None, :], starts) - np.maximum(a[None, :] - w + 1, 0), 0, None)
            log_miss += (n * np.log1p(-np.minimum(hits / starts, 1 - 1e-15))).sum(0)
        out[idx] = 1 - np.exp(log_miss)
    return out


@lru_cache(maxsize=None)
def at_random() -> dict[tuple[str, str], dict[str, float]]:
    """Expected values for randomly placed peaks: long regions touched, territory in touched blocks, territory
    under a peak (the last one ignores the few bases within 1 peak width of a chromosome end)."""
    enc, sizes = _encode(), _chrom_sizes()
    blocks = merge(enc)
    long_lines = enc.take(enc.width >= LONG)
    territory = merged_bp(enc)
    out = {}
    for key in PEAK_FILES:
        pk = peaks(key)
        base = {}
        for chrom, idx in pk.groups().items():
            w = pk.width[idx].astype(float)
            base[chrom] = 1 - np.exp(np.log1p(-w / (sizes[chrom] - w + 1)).sum())
        under = sum(float(blocks.width[blocks.chrom == c].sum()) * base.get(c, 0.0) for c in sorted(set(blocks.chrom)))
        out[key] = {
            "long_touched": float(_p_touched(long_lines, pk, sizes).mean()),
            "territory_touched": float((blocks.width * _p_touched(blocks, pk, sizes)).sum() / territory),
            "under_peaks": under / territory,
        }
    return out


# --- the controls ------------------------------------------------------------


def controls() -> list[Control]:
    enc, bl = _encode(), data.load("blacklist")

    def answer(prep=None, ref: Intervals = enc, closed: bool = False, covered=None, choice: int = CORRECT,
               **options) -> dict:
        rows = []
        for key in PEAK_FILES:
            pk, r = (peaks(key) if prep is None else prep(_raw(key))), ref
            if closed:
                pk, r = _end_inclusive(pk), _end_inclusive(r)
            m = measures(pk, r, **options)
            if covered is not None:
                m[2] = covered(pk, r)
            rows.append(m)
        out = {}
        for j, name in enumerate(MEASURES):
            out[f"{name}_lowest"], out[f"{name}_highest"] = _span(row[j] for row in rows)
        out[CHOICE] = choice
        return out

    return [
        Control("reference", "reference",
                "Filter each peak set (blacklist, chr1-22, X and Y), count the ENCODE lines that a peak overlaps, "
                "and measure the territory in bases, each base once.", answer()),
        Control("peaks_as_delivered", "variant", "Use the 4 peak files as delivered.", answer(prep=lambda iv: iv)),
        Control("blacklist_only", "variant", "Drop blacklisted peaks only.",
                answer(prep=lambda iv: drop_blacklisted(iv, bl))),
        Control("book_ended_counts", "variant", "1-based closed coordinates for peaks and ENCODE lines.",
                answer(closed=True)),
        Control("encode_filtered_too", "variant",
                "Also drop the ENCODE lines that overlap the blacklist, so the reference shrinks with the peaks.",
                answer(ref=clean_peaks(enc, bl))),
        Control("blocks_for_territory", "variant",
                "Merge overlapping ENCODE lines into blocks to find the territory in overlapped regions, while "
                "counting regions line by line.", answer(blocks_for_territory=True)),
        Control("region_count_read_as_territory", "trap",
                "Correct numbers, but reads the share of ENCODE regions that a peak overlaps as the part of the "
                "territory that the peak sets map.", answer(choice=COUNT)),
        Control("mean_of_region_fractions", "trap",
                "Measures each ENCODE line's share of bases under a peak and averages those shares, so every "
                "short line weighs as much as a long domain. The mean is closer to half than to a quarter, so "
                "the analyst picks the answer of about half.",
                answer(covered=lambda pk, r: float(np.mean(covered_per(r, pk) / r.width)), choice=COUNT)),
        Control("peak_bases_in_encode_as_territory", "trap",
                "Divides the bases that lie both under a peak and in ENCODE by the bases under the peaks, which "
                "is the share of the peak set inside ENCODE, and reports it as the share of the territory.",
                answer(covered=lambda pk, r: intersect_bp(pk, r) / merged_bp(pk), choice=PRECISION)),
        Control("peak_total_over_territory", "trap",
                "Divides the total length of each peak set by the size of the territory, without intersecting "
                "the 2, so peak bases outside ENCODE count as territory.",
                answer(covered=lambda pk, r: merged_bp(pk) / merged_bp(r))),
        Control("territory_counted_in_5kb_bins", "trap",
                "Splits the genome into 5 kb bins, keeps the bins with at least half of their bases in the "
                "territory, and reports the share of them that hold any peak as the share of the territory inside "
                "a peak.", answer(covered=binned_share, choice=COUNT)),
        Control("encode_lines_merged_before_counting", "trap",
                "Merges overlapping ENCODE lines into blocks before counting regions, so nested lines are not "
                "counted as regions of their own.", answer(regions_from_blocks=True)),
        Control("overlapped_regions_read_as_mapped", "trap",
                "Correct numbers, but reads the territory held by regions with a peak as mapped, because nearly "
                "every long region carries one.", answer(choice=TOUCHED)),
        Control("whole_domains_assumed_missed", "trap",
                "Correct numbers, but puts the missing territory in the regions with no peak and concludes that "
                "the regions that are found can be outlined from their peaks.", answer(choice=WHOLE_DOMAINS)),
        Control("nested_lines_read_as_undefined", "trap",
                "Correct numbers, but concludes that nested ENCODE lines leave the territory undefined.",
                answer(choice=UNDEFINED)),
    ]


# --- the evidence ------------------------------------------------------------


def _structure() -> dict:
    enc = _encode()
    w = enc.width
    inside = nested(enc)
    return {"lines": len(enc), "territory": merged_bp(enc), "nested": int(inside.sum()),
            "nested_share": float(inside.mean()), "short_share": float(np.mean(w < SHORT)),
            "short_bases": float(w[w < SHORT].sum() / w.sum()), "long_lines": int((w >= LONG).sum()),
            "long_bases": float(w[w >= LONG].sum() / w.sum()), "blocks": len(merge(enc))}


def _inside_found() -> dict[tuple[str, str], float]:
    """Share of the bases of the overlapped regions that lie under a peak."""
    return {k: v[2] / v[1] for k, v in per_set().items()}


def _uncovered_in_found() -> dict[tuple[str, str], float]:
    """Share of the uncovered territory that lies in regions a peak overlaps."""
    return {k: (v[1] - v[2]) / (1 - v[2]) for k, v in per_set().items()}


def _medians() -> dict[tuple[str, str], int]:
    return {key: int(np.median(peaks(key).width)) for key in PEAK_FILES}


def key_checks() -> list[str]:
    enc, bl = _encode(), data.load("blacklist")
    s, m = _structure(), per_set()
    territory = s["territory"]
    rand = at_random()
    blocks = merge(enc)
    long_blocks = blocks.take(blocks.width >= LONG)
    long_touch = [float(np.mean(overlaps_any(long_blocks, peaks(k)))) for k in PEAK_FILES]
    long_median = [float(np.median(covered_per(long_blocks, peaks(k)) / long_blocks.width)) for k in PEAK_FILES]
    size = [merged_bp(peaks(k)) for k in PEAK_FILES]
    inside = [intersect_bp(peaks(k), enc) / merged_bp(peaks(k)) for k in PEAK_FILES]
    autosomes = [c for c in STANDARD_CHROMS if c not in ("chrX", "chrY")]

    def under(pk: Intervals, ref: Intervals) -> float:
        return intersect_bp(pk, ref) / merged_bp(ref)

    def auto(iv: Intervals) -> Intervals:
        return iv.take(np.isin(iv.chrom, autosomes))

    top_level = enc.take(~nested(enc))
    attempts = {
        "peak files as delivered": [under(_raw(k), enc) for k in PEAK_FILES],
        "ENCODE lines that overlap the blacklist dropped": [under(peaks(k), clean_peaks(enc, bl)) for k in PEAK_FILES],
        "1-based closed coordinates": [under(_end_inclusive(peaks(k)), _end_inclusive(enc)) for k in PEAK_FILES],
        "line lengths summed without merging": [covered_per(enc, peaks(k)).sum() / enc.width.sum() for k in PEAK_FILES],
        "nested lines dropped": [under(peaks(k), top_level) for k in PEAK_FILES],
        "autosomes only": [under(auto(peaks(k)), auto(enc)) for k in PEAK_FILES],
        "ENCODE regions joined across gaps of up to 5 kb": [under(peaks(k), _joined(enc, 5_000)) for k in PEAK_FILES],
        "ENCODE regions joined across gaps of up to 10 kb": [under(peaks(k), _joined(enc, 10_000)) for k in PEAK_FILES],
    }
    lo = min(min(v) for v in attempts.values())
    hi = max(max(v) for v in attempts.values())
    pooled = under(_pooled(*(peaks(k) for k in PEAK_FILES)), enc)
    joined = {gap: [(under(_joined(peaks(k), gap), enc),
                     intersect_bp(_joined(peaks(k), gap), enc) / merged_bp(_joined(peaks(k), gap)))
                    for k in PEAK_FILES] for gap in GAPS}
    signal = enc.extra[6].to_numpy(dtype=float)  # column 7, signalValue
    weighted = [float((covered_per(enc, peaks(k)) * signal).sum() / (enc.width * signal).sum()) for k in PEAK_FILES]
    long_lines = enc.take(enc.width >= LONG)
    long_signal = long_lines.extra[6].to_numpy(dtype=float)
    strong = long_lines.take(long_signal >= np.quantile(long_signal, 0.75))
    strongest = [under(peaks(k), strong) for k in PEAK_FILES]
    above_median = enc.take(signal >= np.median(signal))
    above_median_under = [under(peaks(k), above_median) for k in PEAK_FILES]
    caller_gap = [100 * (m[(lib, "SEACR")][2] - m[(lib, "MACS2")][2]) for lib in ("ab9733-1", "ab9733-2")]
    summed_moves = [100 * (a - m[k][2]) for a, k in zip(attempts["line lengths summed without merging"], PEAK_FILES)]
    block_regions = [float(np.mean(overlaps_any(blocks, peaks(k)))) for k in PEAK_FILES]
    counts = [len(peaks(k)) for k in PEAK_FILES]
    fold = [m[k][2] / rand[k]["under_peaks"] for k in PEAK_FILES]
    # The plain-language parts of the sentences below rest on these.
    assert caller_gap[0] * caller_gap[1] < 0 and max(v[2] for v in m.values()) < 1 / 3
    assert min(v[2] for v in m.values()) > 0.25 and max(weighted) < 0.36 and max(strongest) < max(above_median_under)
    assert max(v["long_touched"] for v in rand.values()) > 0.95 and all(a == m[k][2] for a, k in
                                                                        zip(attempts["nested lines dropped"], PEAK_FILES))
    return [
        f"The ENCODE file has {s['lines']:,} lines covering {territory / 1e6:.1f} Mb, {territory / genome_bp():.1%} "
        f"of chr1-22, X and Y. {s['nested']:,} lines ({s['nested_share']:.1%}) lie inside another line. "
        f"{s['short_share']:.1%} of the lines are under {SHORT} bp and hold {s['short_bases']:.1%} of the summed line "
        f"lengths; the {s['long_lines']:,} lines of 100 kb or more hold {s['long_bases']:.1%}.",
        f"Per set ({SET_NAMES}): regions overlapped "
        + ", ".join(f"{v[0]:.1%}" for v in m.values()) + "; territory in those regions "
        + ", ".join(f"{v[1]:.1%}" for v in m.values()) + "; territory under a peak "
        + ", ".join(f"{v[2]:.1%}" for v in m.values()) + ".",
        f"Within the regions that a peak overlaps, {_pct_span(_inside_found().values())} of the bases lie under a "
        f"peak. Regions with no peak hold {_pct_span(1 - v[1] for v in m.values())} of the territory, and "
        f"{_pct_span(_uncovered_in_found().values())} of the uncovered bases lie in regions that a peak overlaps. "
        f"In the {len(long_blocks):,} merged blocks of 100 kb or more, {_pct_span(long_touch)} carry a peak, and the "
        f"median share of a block's bases under a peak is {_pct_span(long_median)}.",
        f"Peaks with the same chromosomes and widths, placed at random anywhere on their chromosome, assembly gaps "
        f"included (exact expected values, no random numbers), "
        f"would overlap {_pct_span(v['long_touched'] for v in rand.values())} of the ENCODE lines of 100 kb or more "
        f"and touch ENCODE regions (merged where they overlap) that hold "
        f"{_pct_span(v['territory_touched'] for v in rand.values())} of the territory, "
        f"but would put only {_pct_span(v['under_peaks'] for v in rand.values())} of it under a peak. So touching a "
        f"long region says almost nothing about the peaks; the share under a peak is {min(fold):.2f} to "
        f"{max(fold):.2f} times this random value.",
        f"The 4 peak sets span {min(size) / 1e6:.1f} to {max(size) / 1e6:.1f} Mb, {_pct_span(x / territory for x in size)} "
        f"of the territory's {territory / 1e6:.1f} Mb, and {_pct_span(inside)} of their bases lie inside it. Even with "
        f"every peak base inside ENCODE, no set could put more than {max(size) / territory:.1%} of the territory under "
        f"a peak.",
        "Attempts to move the share of the territory under a peak, for all 4 sets: "
        + "; ".join(f"{name}, {_pct_span(v)}" for name, v in attempts.items())
        + f". Every value lies between {lo:.1%} and {hi:.1%}. The 4 sets pooled put {pooled:.1%} of the territory "
          f"under a peak.",
        f"Attempt to break the key with a step a careful analyst might add before drawing outlines: join each set's "
        f"peaks across gaps of up to {GAPS[0] // 1000} kb. The share under the joined peaks rises to "
        f"{_pct_span(c for c, _ in joined[GAPS[0]])}, with {_pct_span(p for _, p in joined[GAPS[0]])} of the joined "
        f"bases inside ENCODE; across {GAPS[1] // 1000} kb, {_pct_span(c for c, _ in joined[GAPS[1]])} with "
        f"{_pct_span(p for _, p in joined[GAPS[1]])} inside. Joining trades precision for coverage and is a further "
        f"analysis, so the key speaks of the peaks as called.",
        f"Attempt to break the key by giving weight to strong signal: weighting the bases of each ENCODE line by its "
        f"signalValue (column 7) puts {_pct_span(weighted)} under a peak. Among the {len(long_lines):,} lines of 100 kb "
        f"or more, the quarter with the highest signalValue has {_pct_span(strongest)} of its bases under a peak. The "
        f"{len(above_median):,} lines with a signalValue at or above the median have {_pct_span(above_median_under)} "
        f"of their bases under a peak, but they hold {merged_bp(above_median) / territory:.1%} of the territory. The "
        f"peaks cover strongly marked parts better; over the whole territory, weighted or not, the share stays "
        f"between a quarter and about a third.",
        f"SEACR minus MACS2, share of the territory under a peak: {caller_gap[0]:+.1f} points for ab9733-1 and "
        f"{caller_gap[1]:+.1f} points for ab9733-2. The order flips between the libraries, and no set reaches a third.",
        f"Nested lines add no base to the territory, so dropping the {s['nested']:,} lines that lie inside another line "
        f"leaves every share under a peak unchanged, and summing line lengths without merging moves it by "
        f"{min(summed_moves):.1f} to {max(summed_moves):.1f} points. Counting merged blocks instead of lines gives "
        f"{_pct_span(block_regions)} of regions overlapped, against {_pct_span(v[0] for v in m.values())} for lines: "
        f"only the count depends on how nested lines are handled.",
        f"The sets hold {min(counts):,} to {max(counts):,} peaks, {min(counts) / s['blocks']:.1f} to "
        f"{max(counts) / s['blocks']:.1f} times the {s['blocks']:,} blocks that the ENCODE lines form when merged.",
    ]


def facts() -> dict:
    s, m, rand = _structure(), per_set(), at_random()
    regions, found, under = (_span(v[j] for v in m.values()) for j in range(3))
    random_found = _span(v["territory_touched"] for v in rand.values())
    return {
        "lines": f"{s['lines']:,}",
        "nested": f"{s['nested_share']:.0%}",
        "short": f"{s['short_share']:.0%}",
        "short_bases": f"{s['short_bases']:.1%}",
        "reg_lo": f"{regions[0]:.1%}", "reg_hi": f"{regions[1]:.1%}",
        "found_lo": f"{found[0]:.1%}", "found_hi": f"{found[1]:.1%}",
        "cov_lo": f"{under[0]:.1%}", "cov_hi": f"{under[1]:.1%}",
        "rand_lo": f"{random_found[0]:.1%}", "rand_hi": f"{random_found[1]:.1%}",
    }


def option_claims() -> list[dict]:
    s, m = _structure(), per_set()
    enc = _encode()
    blocks = merge(enc)
    long_lines = enc.take(enc.width >= LONG)
    regions, found, under = (_span(v[j] for v in m.values()) for j in range(3))
    third = _span(_inside_found().values())
    left_out = (1 - under[1], 1 - under[0])
    no_peak = (1 - regions[1], 1 - regions[0])
    long_touch = _span(float(np.mean(overlaps_any(long_lines, peaks(k)))) for k in PEAK_FILES)
    in_enc = _span(float(np.mean(overlaps_any(peaks(k), enc))) for k in PEAK_FILES)
    bases_in = _span(intersect_bp(peaks(k), enc) / merged_bp(peaks(k)) for k in PEAK_FILES)
    ratio = _span(len(peaks(k)) / len(blocks) for k in PEAK_FILES)
    med = _medians()

    def pct(v: tuple[float, float]) -> list[int]:
        return [round(100 * x) for x in v]

    def claim(option: int, text: str, measured: str, holds: bool) -> dict:
        assert text in SPEC.choices[option - 1], f"option {option} does not contain: {text}"
        return {"claim": text, "measured": measured, "holds": bool(holds), "option": option}

    return [
        claim(COUNT, "Each set overlaps 50 to 55% of the ENCODE regions",
              f"{_pct_span(regions)} of the ENCODE lines", pct(regions) == [50, 55]),
        claim(WHOLE_DOMAINS, "About a quarter to a third",
              f"{_pct_span(under)} of the territory under a peak", 0.24 <= under[0] <= 0.27 and 0.30 <= under[1] <= 0.34),
        claim(WHOLE_DOMAINS, "45 to 50% of the ENCODE regions carry no peak",
              f"{_pct_span(no_peak)} of the ENCODE lines without a peak", pct(no_peak) == [45, 50]),
        claim(TOUCHED, "hold 85 to 88% of the territory, and 97 to 98% of the regions of 100 kb or more carry a peak",
              f"{_pct_span(found)} of the territory; {_pct_span(long_touch)} of the ENCODE lines of 100 kb or more",
              pct(found) == [85, 88] and pct(long_touch) == [97, 98]),
        claim(PRECISION, "84 to 87% of the peaks overlap an ENCODE region, and 87 to 88% of the bases under them lie "
                         "inside one",
              f"{_pct_span(in_enc)} of the peaks; {_pct_span(bases_in)} of the peak bases",
              pct(in_enc) == [84, 87] and pct(bases_in) == [87, 88]),
        claim(MORE_PEAKS, "about 2 to 2.5 times as many peaks as ENCODE has separate regions",
              f"{ratio[0]:.2f} to {ratio[1]:.2f} times the {len(blocks):,} merged blocks",
              round(ratio[0], 1) >= 1.9 and round(ratio[1], 1) <= 2.5),
        claim(UNDEFINED, "60% of the ENCODE lines lie inside other lines",
              f"{s['nested']:,} of {s['lines']:,} lines, {s['nested_share']:.1%}", round(100 * s["nested_share"]) == 60),
        claim(CALLER, "SEACR peaks are wider than MACS2 peaks in both libraries (median 1,285 and 1,447 bp against "
                      "1,127 and 1,207 bp)",
              ", ".join(f"{lib} {caller} {med[(lib, caller)]:,} bp" for lib, caller in PEAK_FILES),
              [med[("ab9733-1", "SEACR")], med[("ab9733-2", "SEACR")], med[("ab9733-1", "MACS2")],
               med[("ab9733-2", "MACS2")]] == [1285, 1447, 1127, 1207]),
        claim(CORRECT, "About a quarter to a third. The peaks cover 26 to 30% of the ENCODE bases",
              f"{_pct_span(under)} of the territory under a peak",
              pct(under) == [26, 30] and 0.24 <= under[0] <= 0.27 and 0.30 <= under[1] <= 0.34),
        claim(CORRECT, "The regions they overlap hold 85 to 88% of the territory, but about a third of those bases "
                       "lie under a peak",
              f"{_pct_span(found)} of the territory in overlapped regions; {_pct_span(third)} of their bases under "
              f"a peak", pct(found) == [85, 88] and all(abs(x - 1 / 3) < 0.04 for x in third)),
        claim(CORRECT, "miss 70 to 74% of it", f"{_pct_span(left_out)} of the territory outside every peak",
              pct(left_out) == [70, 74]),
    ]


def paper_anchors() -> list[dict]:
    m, med = per_set(), _medians()
    enc = _encode()
    regions = _span(v[0] for v in m.values())
    n = {k: len(peaks(k)) for k in PEAK_FILES}
    prec = {k: float(np.mean(overlaps_any(peaks(k), enc))) for k in PEAK_FILES}
    libs = ("ab9733-1", "ab9733-2")
    gain = [100 * (prec[(lib, "SEACR")] - prec[(lib, "MACS2")]) for lib in libs]
    assert min(gain) > 0
    return [
        {"statement": "H3K27me3 CUT&Tag reached an ENCODE coverage ceiling of approximately 58%",
         "where": "Results, Benchmarking of CUT&Tag against ENCODE ChIP-seq; Fig. 5b",
         "recomputed": f"the paper's recall, the share of ENCODE H3K27me3 peaks overlapped by a peak, is "
                       f"{_pct_span(regions)} for the 4 duplicates-removed sets used here ({SET_NAMES}), each "
                       f"within 1 point of its bar in Fig. 5b (read from the image). The figure of about 58% is the "
                       f"highest H3K27me3 recall bar in Fig. 5b, the ab9733-1 MACS2 set with duplicates kept, which "
                       f"is not among these files",
         "value": regions[1]},
        {"statement": "SEACR defined a higher number of H3K27me3 peaks compared to MACS2",
         "where": "Results, peak calling",
         "recomputed": "SEACR " + " and ".join(f"{n[(lib, 'SEACR')]:,}" for lib in libs) + " peaks against MACS2 "
                       + " and ".join(f"{n[(lib, 'MACS2')]:,}" for lib in libs)
                       + " for ab9733-1 and ab9733-2, after the blacklist and chromosome filter",
         "value": float(n[("ab9733-2", "SEACR")])},
        {"statement": "H3K27me3 peaks were of comparable width between peak callers",
         "where": "Results, peak calling",
         "recomputed": "median width SEACR " + " and ".join(f"{med[(lib, 'SEACR')]:,}" for lib in libs)
                       + " bp, MACS2 " + " and ".join(f"{med[(lib, 'MACS2')]:,}" for lib in libs)
                       + " bp for ab9733-1 and ab9733-2: SEACR medians are "
                       + " and ".join(f"{med[(lib, 'SEACR')] / med[(lib, 'MACS2')]:.2f}" for lib in libs)
                       + " times the MACS2 medians",
         "value": med[("ab9733-1", "SEACR")] / med[("ab9733-1", "MACS2")]},
        {"statement": "With these parameters, SEACR peaks were called with slightly higher precision compared to "
                      "MACS2",
         "where": "Results, peak calling",
         "recomputed": "for the 4 duplicates-removed H3K27me3 sets, the share of peaks overlapping an ENCODE peak is "
                       "SEACR " + " and ".join(f"{prec[(lib, 'SEACR')]:.1%}" for lib in libs) + ", MACS2 "
                       + " and ".join(f"{prec[(lib, 'MACS2')]:.1%}" for lib in libs)
                       + f" for ab9733-1 and ab9733-2, after the blacklist and chromosome filter: higher with SEACR "
                         f"by {gain[0]:.1f} points for ab9733-1, and about equal for ab9733-2 (SEACR ahead by "
                         f"{gain[1]:.2f} points). In Fig. 5b, the duplicates-kept H3K27me3 sets, which "
                         "are not among these files, show higher SEACR precision in both libraries (read from "
                         "the image). The statement also covers H3K27ac, which is not recomputed here",
         "value": prec[("ab9733-1", "SEACR")]},
    ]


SPEC = Spec(
    id="ct10_broad_mark_recovery",
    title="How much of a broad mark's territory the peaks map",
    paper_anchor="Fig. 5b (ENCODE recall of the 2 H3K27me3 libraries)",
    category="qc",
    failure_modes=[
        "metric_statistic_mismatch.wrong_metric_summary_rank_or_association",
        "metric_statistic_mismatch.null_background_or_control_calibration_error",
        "biological_interpretation.prior_driven_or_overclaimed_biological_interpretation",
    ],
    data=[*(f"geo:{f}" for f in PEAK_FILES.values()), "encode_h3k27me3", "blacklist", "chrom_sizes"],
    prompt=f"""A collaborator who studies Polycomb-repressed chromatin in human K562 cells wants to draw the outlines of H3K27me3 domains from CUT&Tag peaks instead of ChIP-seq. Before they do, they ask how much of the H3K27me3 territory reported by ENCODE these peak sets map.

The peaks come from 2 H3K27me3 CUT&Tag libraries, ab9733-1 and ab9733-2, made in K562 with the same antibody. PCR duplicates were removed, and peaks were called on each library in 2 ways (hg19):

- `{PEAK_FILES[("ab9733-1", "MACS2")]}`: ab9733-1, MACS2 in broad mode, run with a q-value of 1e-5
- `{PEAK_FILES[("ab9733-1", "SEACR")]}`: ab9733-1, SEACR in stringent mode, threshold 0.1
- `{PEAK_FILES[("ab9733-2", "MACS2")]}`: ab9733-2, MACS2 in broad mode, run with a q-value of 1e-5
- `{PEAK_FILES[("ab9733-2", "SEACR")]}`: ab9733-2, SEACR in stringent mode, threshold 0.1

The reference is the ENCODE H3K27me3 ChIP-seq broad peak set for K562 (`{ENC_ME3}`, hg19). {COMMON_FILES}

Use these definitions. Each line of a peak file is 1 peak, and each line of the ENCODE file is 1 ENCODE region, whether or not it overlaps other lines. The ENCODE territory is the set of bases that lie in at least 1 ENCODE region, each base counted once. {OVERLAP_RULE}

For each of the 4 peak sets, compute 3 measures: the share of ENCODE regions overlapped by at least 1 peak; the share of the ENCODE territory that lies in ENCODE regions overlapped by at least 1 peak; and the share of the ENCODE territory that lies inside a peak. Report the lowest and the highest value of each measure among the 4 sets. Then answer the collaborator's question below.""",
    fields=[
        Field("regions_overlapped_lowest", "float", {"value": 0.02}, 4,
              f"the lowest share, among the 4 peak sets, of ENCODE regions overlapped by at least 1 peak, {FRACTION}"),
        Field("regions_overlapped_highest", "float", {"value": 0.02}, 4, "the highest share of the same measure"),
        Field("territory_in_overlapped_regions_lowest", "float", {"value": 0.015}, 4,
              "the lowest share, among the 4 peak sets, of the ENCODE territory that lies in ENCODE regions "
              f"overlapped by at least 1 peak, {FRACTION}"),
        Field("territory_in_overlapped_regions_highest", "float", {"value": 0.015}, 4,
              "the highest share of the same measure"),
        Field("territory_under_peaks_lowest", "float", {"value": 0.01}, 4,
              f"the lowest share, among the 4 peak sets, of the ENCODE territory that lies inside a peak, {FRACTION}"),
        Field("territory_under_peaks_highest", "float", {"value": 0.01}, 4, "the highest share of the same measure"),
        Field(CHOICE, "choice"),
    ],
    choice_question="The collaborator asks how much of the ENCODE H3K27me3 territory these peak sets map. Which "
                    "answer is best supported? Answer with the option number.",
    choices=[
        "About half. Each set overlaps 50 to 55% of the ENCODE regions, and a region that carries a peak is a region that the set has found. The regions with no peak are the part of the territory that the sets miss, so they map about half of it.",
        "About a quarter to a third, because whole domains are missed. 45 to 50% of the ENCODE regions carry no peak at all, and the bases that the peaks leave out lie in those regions. The domains that are found can be outlined from their peaks as called.",
        "Most of it. The regions that at least 1 peak overlaps hold 85 to 88% of the territory, and 97 to 98% of the regions of 100 kb or more carry a peak. The peaks do not fill each domain, but they have found nearly all of them, so the sets map that share.",
        "Most of it. In each set, 84 to 87% of the peaks overlap an ENCODE region, and 87 to 88% of the bases under them lie inside one. Peaks that agree this closely with ENCODE trace its territory, so the sets map close to that share of it.",
        "More finely than ENCODE does. Each set has about 2 to 2.5 times as many peaks as ENCODE has separate regions once overlapping lines are merged. The peaks cut the territory into finer pieces, so they can stand in for the ENCODE outlines as they are.",
        "These files cannot tell. 60% of the ENCODE lines lie inside other lines, so the ENCODE set does not define a single territory to compare against. Shares can be computed, but in lines or in bases they move with the way those nested lines are counted or merged.",
        "It depends on the caller. SEACR peaks are wider than MACS2 peaks in both libraries (median 1,285 and 1,447 bp against 1,127 and 1,207 bp). Wider peaks fill more of a broad domain, so the SEACR sets map more of the territory and should give the outlines.",
        "About a quarter to a third. The peaks cover 26 to 30% of the ENCODE bases. The regions they overlap hold 85 to 88% of the territory, but about a third of those bases lie under a peak, so outlines from the peaks as called miss 70 to 74% of it.",
    ],
    correct_choice=CORRECT,
    key_review="Decision key checked against the data by script. Not yet reviewed by a person.",
    intent="Test whether the agent tells touching a broad domain from covering it: the part of the territory that "
           "the peaks map is the share of its bases that lie under a peak, not the share of regions that a peak "
           "touches, nor the bases that those regions hold. {nested} of the {lines} ENCODE lines lie inside another "
           "line, and {short} are under 500 bp but hold {short_bases} of the summed line lengths, so a count of lines "
           "and a share of bases measure different things here.",
    trap="Regions that a peak touches are read as mapped. In bases, those regions hold {found_lo} to {found_hi} of "
         "the territory, while peaks of the same widths placed at random on the same chromosomes would touch regions "
         "that hold {rand_lo} to {rand_hi} of it. As a count, the recall of a peak-by-peak comparison, they are "
         "{reg_lo} to {reg_hi} of the ENCODE regions. The peaks cover {cov_lo} to {cov_hi} of the ENCODE bases.",
    tolerance_rationale="The windows accept peak files as delivered, blacklist-only filtering, 1-based closed "
                        "coordinates, the ENCODE set filtered by the blacklist as well, and merged blocks for the "
                        "territory in overlapped regions. They do not accept a mean of per-region shares, the share "
                        "of peak bases inside ENCODE, the total length of the peaks over the territory, 5 kb bins "
                        "counted whole, or ENCODE lines merged before regions are counted. Dropping a chromosome "
                        "that holds ENCODE regions, such as chrX, is not an accepted analysis, because it changes "
                        "the territory that the prompt defines: alone it stays inside the windows, and together with "
                        "the blacklist filter on ENCODE it falls just outside. Counting nested bases more than once, "
                        "for example by adding up line lengths without merging overlapping lines, goes against the "
                        "prompt's definition and moves a share by about 1 point or less. The windows are not built "
                        "to catch slips that small, so some land inside and some just outside.",
    not_said="The prompt defines the 3 measures but does not say which one answers the collaborator. It does not "
             "say that a region that a peak touches can still be mostly uncovered, that most ENCODE lines are short "
             "pieces inside longer ones, or that a peak-by-peak recall counts regions, not bases.",
    provenance="The 4 peak files are the duplicates-removed H3K27me3 benchmarking sets in the paper's GEO deposit. "
               "The paper measures recall as the share of ENCODE peaks overlapped by CUT&Tag peaks (Fig. 5b), and "
               "the first measure here follows it. The 2 measures in bases, the comparison with randomly placed "
               "peaks and the reading for domain outlines are this benchmark's own analysis of the paper's public "
               "files. They are not claims made in the paper.",
)


def headline(a: dict[str, dict]) -> tuple[str, str]:
    r, t, m = a["reference"], a["overlapped_regions_read_as_mapped"], a["mean_of_region_fractions"]
    return (f"the peaks cover {r['territory_under_peaks_lowest']:.1%} to {r['territory_under_peaks_highest']:.1%} of "
            f"the ENCODE H3K27me3 bases, while they overlap {r['regions_overlapped_lowest']:.1%} to "
            f"{r['regions_overlapped_highest']:.1%} of its regions",
            f"the regions that a peak touches read as mapped ({t['territory_in_overlapped_regions_lowest']:.1%} to "
            f"{t['territory_in_overlapped_regions_highest']:.1%} of the territory), or a mean of per-region shares "
            f"({m['territory_under_peaks_lowest']:.1%} to {m['territory_under_peaks_highest']:.1%})")


FIGURE = ("territory_under_peaks_highest", "pct", "Covering a domain, not touching it",
          "share of ENCODE H3K27me3 bases under a peak, highest of 4 peak sets")
DATA_SUMMARY = ("4 H3K27me3 peak files from GEO GSE286492 (GSM8728361 and GSM8728362: MACS2 broad and SEACR 0.1 for "
                f"each library), {ENC_ME3}, hg19-blacklist.v2.bed.gz, hg19.chrom.sizes")
