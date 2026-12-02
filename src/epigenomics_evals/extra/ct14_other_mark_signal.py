"""Does an H3K27ac library's share of fragments in H3K27me3 regions show binding to H3K27me3?

The paper scores each library by its reads in ENCODE peaks of its own mark against those of the other mark, and
notes that H3K27ac CUT&Tag leaves more reads in some ENCODE H3K27me3 locations. A reviewer reads the 18% of an
H3K27ac library's fragments in ENCODE H3K27me3 regions as proof that the antibody also binds H3K27me3.

The ENCODE H3K27me3 regions cover about 21% of the genome, so the share alone cannot carry that reading. The task
asks for the share, the size of the regions, what the fragments in them sit on, and the density of fragments in quiet
sequence inside and outside the regions, for this library and for an H3K27me3 library made with the same protocol.
The H3K27me3 library shows what binding to H3K27me3 looks like in that comparison. The key neither reads the small
excess in quiet sequence as binding nor claims that binding is ruled out: a small H3K27me3-like part of the library
cannot be ruled out, and the files bound its size.
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np
import pandas as pd

from .. import data
from ..intervals import (
    STANDARD_CHROMS,
    Intervals,
    clean_peaks,
    count_overlaps,
    merge,
    merged_bp,
    overlaps_any,
)
from ..specs import AC_FRAGS, ATAC, COMMON_FILES, ENC_AC, ENC_ME3, FRACTION, ME3_FRAGS, OVERLAP_RULE, Field, Spec
from ..tasks import Control

FILES = {
    "encode_h3k27ac_inpeak_counts": f"{data.DEMO}/analysis/results/FRiPs/ENCODE_H3K27ac_noDup_inPeakData.csv",
    "encode_h3k27me3_inpeak_counts": f"{data.DEMO}/analysis/results/FRiPs/ENCODE_H3K27me3_noDup_inPeakData.csv",
}
# The 2 libraries' rows in the authors' count tables carry the sample part of the fragment file names.
AC_SAMPLE, ME3_SAMPLE = AC_FRAGS.split("_2M_")[0], ME3_FRAGS.split("_2M_")[0]

GUARD = 10_000  # bases removed on each side of every ENCODE H3K27ac peak and ATAC peak
NEAR = 100_000  # "nearby" baseline: quiet sequence outside the regions but within this distance of one
BIN = 50_000  # genomic bins for the test within the regions
BINS = (10_000, 20_000, 50_000, 100_000)
NO_Y = STANDARD_CHROMS[:-1]

MIRROR, RULED_OUT, NO_COMPARISON, NEEDS_IGG, CORRECT, PARTLY, ON_TARGET = 1, 2, 3, 4, 5, 6, 7


# --- interval helpers ------------------------------------------------------------


def _sizes(names: tuple = STANDARD_CHROMS) -> dict[str, int]:
    out = {}
    for line in data.path("chrom_sizes").read_text().splitlines():
        chrom, size = line.split("\t")[:2]
        if chrom in names:
            out[chrom] = int(size)
    return out


def _whole(names: tuple = STANDARD_CHROMS) -> Intervals:
    s = _sizes(names)
    return Intervals(np.array(list(s), dtype=object), np.zeros(len(s), dtype=np.int64),
                     np.array(list(s.values()), dtype=np.int64))


def _pad(iv: Intervals, k: int) -> Intervals:
    return Intervals(iv.chrom, np.maximum(iv.start - k, 0), iv.end + k)


def _join(*sets: Intervals) -> Intervals:
    return Intervals(np.concatenate([s.chrom for s in sets]), np.concatenate([s.start for s in sets]),
                     np.concatenate([s.end for s in sets]))


def _split(a: Intervals, b: Intervals) -> tuple[Intervals, Intervals]:
    """The bases of a that lie inside b, and those that lie outside b, each as disjoint intervals."""
    a, b = merge(a), merge(b)
    b_groups = b.groups()
    parts: dict[bool, list] = {True: [[], [], []], False: [[], [], []]}
    for chrom, ia in a.groups().items():
        ib = b_groups.get(chrom, np.zeros(0, dtype=int))
        a_start, a_end = np.sort(a.start[ia]), np.sort(a.end[ia])
        b_start, b_end = np.sort(b.start[ib]), np.sort(b.end[ib])
        cuts = np.unique(np.concatenate([a_start, a_end, b_start, b_end]))
        lo, hi = cuts[:-1], cuts[1:]
        in_a = np.searchsorted(a_start, lo, side="right") > np.searchsorted(a_end, lo, side="right")
        in_b = np.searchsorted(b_start, lo, side="right") > np.searchsorted(b_end, lo, side="right")
        for flag in (True, False):
            keep = in_a & (in_b == flag)
            parts[flag][0].append(np.full(int(keep.sum()), chrom, dtype=object))
            parts[flag][1].append(lo[keep])
            parts[flag][2].append(hi[keep])
    out = []
    for flag in (True, False):
        chrom, start, end = (np.concatenate(p) for p in parts[flag])
        iv = Intervals(chrom.astype(object), start.astype(np.int64), end.astype(np.int64))
        out.append(merge(iv) if len(iv) else iv)
    return out[0], out[1]


def _midpoints(frags: Intervals) -> Intervals:
    mid = (frags.start + frags.end) // 2
    return Intervals(frags.chrom, mid, mid + 1)


def _restrict(iv: Intervals, names: tuple) -> Intervals:
    return iv.take(np.isin(iv.chrom, list(names)))


def _active(clean: bool = False) -> tuple[Intervals, Intervals]:
    """ENCODE H3K27ac peaks and ATAC peaks, as delivered or after the paper's peak filter (clean=True)."""
    enc_ac, atac = data.load("encode_h3k27ac"), data.load("atac")
    if clean:
        bl = data.load("blacklist")
        enc_ac, atac = clean_peaks(enc_ac, bl), clean_peaks(atac, bl)
    return enc_ac, atac


def _bin_bp(region: Intervals, size: int) -> dict[str, np.ndarray]:
    """Bases of a set of disjoint intervals in each genomic bin of `size` bp, per chromosome."""
    out = {}
    for chrom, idx in region.groups().items():
        s, e = region.start[idx], region.end[idx]
        first, last = s // size, (e - 1) // size
        n = last - first + 1
        row = np.repeat(np.arange(len(s)), n)
        b = first[row] + np.arange(int(n.sum())) - np.repeat(np.cumsum(n) - n, n)
        part = np.minimum(e[row], (b + 1) * size) - np.maximum(s[row], b * size)
        out[chrom] = np.bincount(b, weights=part).astype(np.int64)
    return out


# --- the measurements ------------------------------------------------------------


@lru_cache(maxsize=None)
def quiet(guard: int = GUARD, names: tuple = STANDARD_CHROMS, blacklist: bool = True,
          clean: bool = False) -> tuple[Intervals, Intervals]:
    """Quiet sequence inside and outside the ENCODE H3K27me3 regions.

    Quiet sequence is the genome minus every base within `guard` bp of an ENCODE H3K27ac peak or an ATAC peak,
    and minus the blacklist unless blacklist=False.
    """
    enc_ac, atac = _active(clean)
    off = [_pad(enc_ac, guard), _pad(atac, guard)]
    if blacklist:
        off.append(data.load("blacklist"))
    _, territory = _split(_whole(names), _join(*off))
    return _split(territory, data.load("encode_h3k27me3"))


def _per_mb(frags: Intervals, region: Intervals, count: str = "midpoint", closed: bool = False) -> float:
    points = _midpoints(frags) if count == "midpoint" else frags
    return float(overlaps_any(points, region, closed).sum() / (merged_bp(region) / 1e6))


def _ratios(inside: Intervals, outside: Intervals, count: str = "midpoint", closed: bool = False) -> dict:
    ac, me = data.load("ac_fragments"), data.load("me3_fragments")
    d = {"ac_in": _per_mb(ac, inside, count, closed), "ac_out": _per_mb(ac, outside, count, closed),
         "me_in": _per_mb(me, inside, count, closed), "me_out": _per_mb(me, outside, count, closed)}
    d["ac"], d["me"] = d["ac_in"] / d["ac_out"], d["me_in"] / d["me_out"]
    # Share of the H3K27ac library that would have to be spread like the H3K27me3 library to produce the
    # difference, if untargeted fragments were equally dense inside and outside.
    d["implied"] = ((d["ac_in"] - d["ac_out"]) / len(ac)) / ((d["me_in"] - d["me_out"]) / len(me))
    return d


def _dose(region: Intervals, sizes: tuple = BINS) -> dict:
    """A test within 1 set of quiet sequence that uses no sequence outside it.

    Genomic bins with at least half their bases in `region` are ranked into 10 equal groups by one half of the
    H3K27me3 library (alternate rows of its file) and measured with the other half, so that the ranking does not
    bias the measured density. If a share x of the H3K27ac library were spread like the H3K27me3 library, its
    density would rise by x * (H3K27ac fragments / H3K27me3 fragments) per unit of H3K27me3-library density, so the
    bp-weighted slope across the groups, scaled back, estimates x when untargeted fragments do not get sparser
    where the H3K27me3 library is denser. Keys: (bin size, True when the even rows rank the bins).
    """
    ac, me = data.load("ac_fragments"), data.load("me3_fragments")
    region = merge(region)
    ac_mid, me_mid = _midpoints(ac), _midpoints(me)
    even = np.arange(len(me)) % 2 == 0
    me_hit = overlaps_any(me_mid, region)
    points = {"ac": ac_mid.take(overlaps_any(ac_mid, region)),
              True: me_mid.take(me_hit & even), False: me_mid.take(me_hit & ~even)}
    to_library = {True: len(me) / int((~even).sum()), False: len(me) / int(even.sum())}
    out = {}
    for size in sizes:
        bp = _bin_bp(region, size)
        keep = {c: v >= size // 2 for c, v in bp.items()}

        def per_bin(pts: Intervals) -> np.ndarray:
            groups = pts.groups()
            cols = []
            for c, v in bp.items():
                n = (np.bincount(pts.start[groups[c]] // size, minlength=len(v))[:len(v)] if c in groups
                     else np.zeros(len(v), dtype=np.int64))
                cols.append(n[keep[c]])
            return np.concatenate(cols).astype(float)

        b = np.concatenate([v[keep[c]] for c, v in bp.items()]).astype(float)
        counts = {k: per_bin(p) for k, p in points.items()}
        for rank_even in (True, False):
            groups = np.array_split(np.argsort(counts[rank_even] / b, kind="stable"), 10)
            mb = np.array([b[g].sum() for g in groups]) / 1e6
            y = np.array([counts["ac"][g].sum() for g in groups]) / mb
            x = np.array([counts[not rank_even][g].sum() for g in groups]) * to_library[rank_even] / mb
            xm, ym = np.average(x, weights=mb), np.average(y, weights=mb)
            slope = float(np.sum(mb * (x - xm) * (y - ym)) / np.sum(mb * (x - xm) ** 2))
            out[size, rank_even] = {"x": x, "y": y, "bins": len(b), "mb": float(b.sum() / 1e6),
                                    "implied": slope * len(me) / len(ac)}
    return out


def _genome_share(names: tuple = STANDARD_CHROMS) -> float:
    return merged_bp(_restrict(data.load("encode_h3k27me3"), names)) / sum(_sizes(names).values())


def answer(names: tuple = STANDARD_CHROMS, count: str = "midpoint", closed: bool = False, clean: bool = False,
           pairs: bool = False, blacklist: bool = True, baseline: str = "quiet", composition: str = "regions",
           choice: int = CORRECT) -> dict:
    enc_ac, atac = _active(clean)
    enc_me3 = data.load("encode_h3k27me3")
    ac, me = data.load("ac_fragments"), data.load("me3_fragments")
    hit = overlaps_any(ac, enc_me3, closed)
    inner = ac.take(hit)
    at_peaks = overlaps_any(inner, enc_ac, closed) | overlaps_any(inner, atac, closed)
    genome_share = _genome_share(names)
    share = float(hit.mean())
    mirror = float(overlaps_any(me, enc_ac, closed).mean())
    if pairs:  # every overlapping fragment and region pair counted, divided by the number of fragments
        share = float(count_overlaps(ac, enc_me3, closed).sum() / len(ac))
        mirror = float(count_overlaps(me, enc_ac, closed).sum() / len(me))
    if baseline == "quiet":
        r = _ratios(*quiet(GUARD, names, blacklist, clean), count, closed)
        r_ac, r_me = r["ac"], r["me"]
    else:  # each library's density in the regions against its average over the whole genome
        r_ac = share / genome_share
        r_me = float(overlaps_any(me, enc_me3, closed).mean()) / genome_share
    return {
        "h3k27ac_lib_in_h3k27me3": share,
        "h3k27me3_genome_share": float(genome_share),
        "of_those_at_h3k27ac_or_atac": float(at_peaks.mean() if composition == "regions" else at_peaks.sum() / len(ac)),
        "h3k27me3_lib_in_h3k27ac": mirror,
        "quiet_ratio_h3k27ac_lib": float(r_ac),
        "quiet_ratio_h3k27me3_lib": float(r_me),
        "answer_to_reviewer": choice,
    }


def controls() -> list[Control]:
    ref = answer()

    def wrong_choice(choice: int) -> dict:
        out = dict(ref)
        out["answer_to_reviewer"] = choice
        return out

    return [
        Control("reference", "reference",
                "Measure the share and the size of the regions, then compare fragment density inside and outside "
                "the regions in quiet sequence for both libraries, reading the H3K27me3 library as the picture of "
                "binding.", ref),
        Control("chry_left_out", "variant",
                "Leave chrY out of the genome and of the quiet sequence, since K562 cells are female.",
                answer(names=NO_Y)),
        Control("any_overlap_in_quiet_sequence", "variant",
                "Count every fragment that overlaps quiet sequence inside or outside the regions, in place of "
                "midpoints.", answer(count="overlap")),
        Control("book_ended_counts", "variant", "1-based closed coordinates.", answer(closed=True)),
        Control("blacklisted_peaks_dropped", "variant",
                "Drop the ENCODE H3K27ac peaks and ATAC peaks that overlap the blacklist before using them, as the "
                "paper does with its peak sets.", answer(clean=True)),
        Control("shares_compared_across_marks", "trap",
                "Correct numbers, but sets the H3K27ac library's share in H3K27me3 regions against the H3K27me3 "
                "library's share in H3K27ac peaks and concludes that the antibody binds H3K27me3.",
                wrong_choice(MIRROR)),
        Control("below_even_coverage_read_as_proof", "trap",
                "Correct numbers, but takes a share below the regions' share of the genome as proof that the "
                "antibody cannot bind H3K27me3.", wrong_choice(RULED_OUT)),
        Control("control_library_ignored", "trap",
                "Correct numbers, but concludes that fragment densities cannot separate binding from untargeted "
                "background, although the H3K27me3 library shows that they can.", wrong_choice(NO_COMPARISON)),
        Control("igg_control_taken_as_required", "trap",
                "Correct numbers, but concludes that without an IgG control the 18% has no baseline, although the "
                "files hold quiet sequence outside the regions and the H3K27me3 library.", wrong_choice(NEEDS_IGG)),
        Control("small_excess_read_as_binding", "trap",
                "Correct numbers, but reads the small excess of H3K27ac-library midpoints in quiet sequence inside "
                "the regions as binding to H3K27me3.", wrong_choice(PARTLY)),
        Control("active_sites_taken_to_explain_the_share", "trap",
                "Correct numbers, but takes the fragments at H3K27ac or ATAC peaks inside the regions to explain "
                "the whole 18%.", wrong_choice(ON_TARGET)),
        Control("genome_average_as_baseline", "trap",
                "Compares each library's density in the regions with its average density over the whole genome, "
                "regions and active sites included, and reads the H3K27ac library's value below 1 as proof that it "
                "cannot bind H3K27me3.", answer(baseline="genome_average", choice=RULED_OUT)),
        Control("blacklist_left_in_quiet_sequence", "trap",
                "Keeps blacklisted regions in the quiet sequence and reads the resulting excess as binding.",
                answer(blacklist=False, choice=PARTLY)),
        Control("composition_over_whole_library", "trap",
                "Divides the fragments at H3K27ac or ATAC peaks inside the regions by the whole library instead of "
                "by the fragments in the regions.", answer(composition="library")),
        Control("fragment_region_pairs_counted", "trap",
                "Counts every overlapping fragment and region pair in the 2 shares, so a fragment in nested "
                "H3K27me3 rows counts more than once, and divides by the number of fragments.", answer(pairs=True)),
    ]


# --- evidence behind the key ------------------------------------------------------


@lru_cache(maxsize=None)
def measures() -> dict:
    """Every number quoted in the notes, the evidence and the option checks."""
    enc_ac, enc_me3, atac, bl = (data.load(n) for n in ("encode_h3k27ac", "encode_h3k27me3", "atac", "blacklist"))
    ac, me = data.load("ac_fragments"), data.load("me3_fragments")
    genome = sum(_sizes().values())
    m: dict = {"ref": answer(), "genome_mb": genome / 1e6, "me3_mb": merged_bp(enc_me3) / 1e6,
               "ac_peak_share_of_genome": merged_bp(enc_ac) / genome}
    m["ac_own"] = float(overlaps_any(ac, enc_ac).mean())
    m["me_own"] = float(overlaps_any(me, enc_me3).mean())
    hit = overlaps_any(ac, enc_me3)
    inner = ac.take(hit)
    peaks = overlaps_any(inner, enc_ac) | overlaps_any(inner, atac)
    black = overlaps_any(inner, bl)
    m["inner_blacklisted"] = float((black & ~peaks).mean())
    m["inner_neither"] = float((~black & ~peaks).mean())
    inside, outside = quiet()
    m["inside_mb"], m["outside_mb"] = merged_bp(inside) / 1e6, merged_bp(outside) / 1e6
    m["main"] = _ratios(inside, outside)
    # What a library with a share x spread like the H3K27me3 library would give (expected values).
    k = len(ac) / len(me)
    m["k"] = k
    r = m["main"]
    m["spiked"] = {}
    for x in (0.02, 0.05, m["ref"]["h3k27ac_lib_in_h3k27me3"]):
        share = (1 - x) * m["ref"]["h3k27ac_lib_in_h3k27me3"] + x * m["me_own"]
        ratio = ((1 - x) * r["ac_in"] + x * k * r["me_in"]) / ((1 - x) * r["ac_out"] + x * k * r["me_out"])
        m["spiked"][x] = (share, ratio)
    # The same estimate as r["implied"] if untargeted fragments inside the regions were b times as dense as outside.
    m["sparser"] = {b: (r["ac_in"] - b * r["ac_out"]) / (k * (r["me_in"] - b * r["me_out"])) for b in (0.8, 0.5)}
    # With no untargeted fragments at all in quiet sequence inside the regions: the largest share of the library that
    # could be spread like the H3K27me3 library, and the share needed for the whole share in the regions.
    m["max_part"] = (r["ac_in"] / len(ac)) / (r["me_in"] / len(me))
    m["needed_part"] = m["ref"]["h3k27ac_lib_in_h3k27me3"] / m["me_own"]
    m["dose"] = _dose(inside)
    m["dose_outside"] = _dose(outside, (BIN,))[BIN, True]["implied"]
    # Other baselines, all built from the task files.
    other = {}
    for g in (0, 2_000, 5_000, 20_000, 50_000):
        other[f"guard {g // 1000} kb"] = _ratios(*quiet(g))
    for g in (0, 2_000, 5_000, GUARD, 20_000, 50_000):
        i, o = quiet(g)
        near, _ = _split(o, _pad(merge(enc_me3), NEAR))
        other[f"guard {g // 1000} kb, nearby"] = _ratios(i, near)
    blocks = merge(enc_me3)
    for g in (0, GUARD, 50_000):
        far = blocks.take(~overlaps_any(blocks, _pad(_join(enc_ac, atac), g)))
        _, far = _split(_split(far, _whole())[0], bl)
        other[f"whole blocks, no active site within {g // 1000} kb"] = _ratios(far, outside)
    m["other"] = other
    chroms = {}
    for c in STANDARD_CHROMS:
        ci, co = inside.take(inside.chrom == c), outside.take(outside.chrom == c)
        if len(ci) and len(co):
            chroms[c] = _ratios(ci, co)
    m["chroms"] = chroms
    long_ac, long_me = ac.take(ac.width >= 100), me.take(me.width >= 100)
    m["long"] = (_per_mb(long_ac, inside) / _per_mb(long_ac, outside), _per_mb(long_me, inside) / _per_mb(long_me, outside))
    return m


def _span(values) -> tuple[float, float]:
    values = list(values)
    return min(values), max(values)


def key_checks() -> list[str]:
    m = measures()
    ref, r = m["ref"], m["main"]
    share, g, mirror = ref["h3k27ac_lib_in_h3k27me3"], ref["h3k27me3_genome_share"], ref["h3k27me3_lib_in_h3k27ac"]
    g_ac = m["ac_peak_share_of_genome"]
    at = ref["of_those_at_h3k27ac_or_atac"]
    s2, s5, s_all = (m["spiked"][x] for x in sorted(m["spiked"]))
    ra = _span(v["ac"] for v in m["other"].values())
    rm = _span(v["me"] for v in m["other"].values())
    fi = _span(v["implied"] for v in m["other"].values())
    by_chrom = m["chroms"]
    lo_c = min(by_chrom, key=lambda c: by_chrom[c]["ac"])
    hi_c = max(by_chrom, key=lambda c: by_chrom[c]["ac"])
    cm = _span(v["me"] for v in by_chrom.values())
    near = m["other"][f"guard {GUARD // 1000} kb, nearby"]["ac"]
    d = m["dose"][BIN, True]
    di = _span(v["implied"] for v in m["dose"].values())

    def rise(x: float) -> float:  # added from the bottom group to the top by a part x spread like the H3K27me3 library
        return x * m["k"] * (d["x"][-1] - d["x"][0])

    return [
        f"Size. The ENCODE H3K27me3 regions cover {g:.1%} of chr1-22, X and Y ({m['me3_mb']:.0f} Mb of "
        f"{m['genome_mb']:.0f} Mb) and the ENCODE H3K27ac peaks {g_ac:.2%}. The H3K27ac library puts {share:.1%} of "
        f"its fragments in the H3K27me3 regions, {share / g:.2f} times their share of the genome. The H3K27me3 library "
        f"puts {mirror:.2%} of its fragments in the H3K27ac peaks, {mirror / g_ac:.2f} times theirs. The "
        f"{share / mirror:.1f}-fold gap between the 2 shares is close to the {g / g_ac:.1f}-fold gap in size.",
        f"Composition. Of the H3K27ac-library fragments in H3K27me3 regions, {at:.1%} also overlap an ENCODE H3K27ac "
        f"peak or an ATAC peak ({at * share:.1%} of the library), {m['inner_blacklisted']:.1%} overlap only the "
        f"blacklist, and {m['inner_neither']:.1%} overlap none of these.",
        f"Quiet sequence. {m['inside_mb']:.1f} Mb of quiet sequence lie inside the regions and {m['outside_mb']:.1f} Mb "
        f"outside. Midpoints per Mb: H3K27ac library {r['ac_in']:.1f} inside and {r['ac_out']:.1f} outside, a ratio "
        f"of {r['ac']:.3f}; H3K27me3 library {r['me_in']:.1f} and {r['me_out']:.1f}, a ratio of {r['me']:.2f}.",
        f"What binding would look like. If a share of the H3K27ac library were spread like the H3K27me3 library, the "
        f"expected share in H3K27me3 regions and quiet ratio would be {s2[0]:.4f} and {s2[1]:.3f} for 2% of the "
        f"library, {s5[0]:.4f} and {s5[1]:.3f} for 5%, and {s_all[0]:.4f} and {s_all[1]:.3f} for {share:.1%}. A "
        f"library with 2% such fragments would still sit below even coverage ({g:.4f}), and a library whose 18% came "
        f"from binding would show a quiet ratio above 2.",
        f"How large an H3K27me3-like part could be, judged against sequence outside the regions. If untargeted "
        f"fragments were equally dense in quiet sequence inside and outside the regions, the observed difference would "
        f"need {r['implied']:.1%} of the H3K27ac library to be spread like the H3K27me3 library. Over "
        f"{len(m['other'])} other baselines built from the task files (guards of 0 to 50 kb; all quiet sequence "
        f"outside the regions, or only that within 100 kb of one; whole H3K27me3 blocks with no H3K27ac or ATAC peak "
        f"within 0, 10 or 50 kb) the same estimate runs from {fi[0]:+.1%} to {fi[1]:+.1%}. All of these assume equal "
        f"untargeted density inside and outside: if untargeted fragments were 20% sparser inside the regions, the "
        f"estimate would be {m['sparser'][0.8]:.1%}, and at half the density {m['sparser'][0.5]:.1%}.",
        f"Within the regions, using no sequence outside them. Bins of {BIN // 1000} kb with at least half their length "
        f"in quiet sequence inside the regions ({d['bins']:,} bins, {d['mb']:.0f} Mb) are ranked into 10 groups by "
        f"one half of the H3K27me3 library (alternate rows of its file) and measured with the other half. Across the "
        f"groups that half's density rises from {d['x'][0]:,.0f} to {d['x'][-1]:,.0f} per Mb, while the H3K27ac "
        f"library's stays between {d['y'].min():.0f} and {d['y'].max():.0f} per Mb ({d['y'][-1] - d['y'][0]:+.0f} "
        f"from the bottom group to the top). A part of 2% spread like the H3K27me3 library would add "
        f"{rise(0.02):.0f} per Mb from the bottom group to the top, more than the whole spread of the H3K27ac "
        f"library across the groups ({d['y'].max() - d['y'].min():.0f} per Mb), and a part of 5% "
        f"{rise(0.05):.0f}. The slope "
        f"across the groups corresponds to {di[0]:.1%} to {di[1]:.1%} of the library for bins of 10 to 100 kb, "
        f"ranked by either half. This needs only that untargeted fragments do not get sparser where the H3K27me3 "
        f"library is denser. Outside the regions the same test gives a slope worth {m['dose_outside']:.1%}; binding "
        f"cannot explain that, since a part that large would raise the H3K27ac library by about "
        f"{rise(m['dose_outside']):.0f} per Mb across the groups inside the regions. So the 2 libraries share some "
        f"background structure, and the slope inside need not reflect binding at all.",
        f"With no assumption about untargeted fragments. Even if every H3K27ac-library midpoint in quiet sequence "
        f"inside the regions came from a part spread like the H3K27me3 library, that part could be at most "
        f"{m['max_part']:.1%} of the library, while {m['needed_part']:.1%} would be needed for the {share:.1%} in the "
        f"regions to come from such a part. These files cannot say whether a small part, if it exists, comes from "
        f"the antibody.",
        f"Attempts to break the key. Under the {len(m['other'])} baselines outside the regions the H3K27ac library's "
        f"ratio runs from {ra[0]:.2f} to {ra[1]:.2f} and the H3K27me3 library's from {rm[0]:.1f} to {rm[1]:.1f}. "
        f"By chromosome the H3K27ac ratio runs from {by_chrom[lo_c]['ac']:.2f} ({lo_c}) to {by_chrom[hi_c]['ac']:.2f} ({hi_c}) and the "
        f"H3K27me3 ratio from {cm[0]:.1f} to {cm[1]:.1f}. Fragments of 100 bp or more give {m['long'][0]:.3f} and "
        f"{m['long'][1]:.2f}. No genome-wide baseline puts the H3K27ac ratio above {ra[1]:.2f}, against "
        f"{s_all[1]:.1f} if {share:.1%} of the library were spread like the H3K27me3 library.",
        f"Why the other options fail. Option {MIRROR}: the gap between the shares is the gap in the size of the "
        f"regions. Option {RULED_OUT}: a library with 2% H3K27me3-like fragments would also sit below even coverage "
        f"({s2[0]:.4f} against {g:.4f}), so a share below even coverage cannot exclude a small part. Option "
        f"{NO_COMPARISON}: the H3K27me3 library, made with the same protocol, is {r['me']:.1f} times denser inside the "
        f"regions in the same quiet sequence, so the comparison does separate binding from background. Option "
        f"{NEEDS_IGG}: the files hold baselines (the regions' share of the genome, the library's own density in quiet "
        f"sequence outside the regions, the H3K27me3 library as the picture of binding, and the test within the "
        f"regions), and even with no assumption about untargeted fragments the {share:.1%} cannot all come from a "
        f"part spread like the H3K27me3 library. Option {PARTLY}: an excess of this size does not by itself show "
        f"binding, since it turns into a deficit against quiet sequence within 100 kb of the regions ({near:.2f}), runs from {ra[0]:.2f} to "
        f"{ra[1]:.2f} over the baselines, and within the regions the library hardly follows the H3K27me3 library. "
        f"Option {ON_TARGET}: only {at:.0%} of the fragments in the regions sit at H3K27ac or ATAC peaks and "
        f"{m['inner_blacklisted']:.0%} overlap only the blacklist; in quiet sequence the rest are about as dense as "
        f"outside the regions.",
    ]


def facts() -> dict:
    m = measures()
    ref, r = m["ref"], m["main"]
    share, g, mirror = ref["h3k27ac_lib_in_h3k27me3"], ref["h3k27me3_genome_share"], ref["h3k27me3_lib_in_h3k27ac"]
    g_ac = m["ac_peak_share_of_genome"]
    return {
        "share": f"{share:.1%}",
        "mirror": f"{mirror:.2%}",
        "genome": f"{g:.1%}",
        "genome4": f"{g:.4f}",
        "ac_genome": f"{g_ac:.2%}",
        "fold_ac": f"{share / g:.2f}",
        "fold_me": f"{mirror / g_ac:.2f}",
        "r_ac": f"{r['ac']:.2f}",
        "r_me": f"{r['me']:.1f}",
        "r_near": f"{m['other'][f'guard {GUARD // 1000} kb, nearby']['ac']:.2f}",
        "r_bound": f"{m['spiked'][share][1]:.1f}",
        "s2": f"{m['spiked'][0.02][0]:.4f}",
        "dose": f"{m['dose'][BIN, True]['implied']:.1%}",
    }


def option_claims() -> list[dict]:
    m = measures()
    ref, r = m["ref"], m["main"]
    share, g, mirror = ref["h3k27ac_lib_in_h3k27me3"], ref["h3k27me3_genome_share"], ref["h3k27me3_lib_in_h3k27ac"]
    at = ref["of_those_at_h3k27ac_or_atac"]
    implied = [r["implied"]] + [v["implied"] for v in m["other"].values()]
    within = _span(v["implied"] for v in m["dose"].values())

    def claim(option: int, text: str, measured: str, holds: bool) -> dict:
        assert text in SPEC.choices[option - 1], f"option {option} does not contain: {text}"
        return {"claim": text, "measured": measured, "holds": bool(holds), "option": option}

    return [
        claim(MIRROR, "puts 18% of its fragments in H3K27me3 regions", f"{share:.2%}", round(100 * share) == 18),
        claim(MIRROR, "about 14 times the share of H3K27me3-library fragments in H3K27ac peaks",
              f"{share:.4f} / {mirror:.4f} = {share / mirror:.1f}", round(share / mirror) == 14),
        claim(RULED_OUT, "puts 18% of its fragments in regions that cover about 21% of the genome",
              f"{share:.2%} of fragments, {g:.1%} of the genome", round(100 * share) == 18 and round(100 * g) == 21),
        claim(RULED_OUT, "less than even coverage would put there", f"{share / g:.2f} times even coverage",
              share / g < 1),
        claim(NEEDS_IGG, "the 18% in H3K27me3 regions", f"{share:.2%}", round(100 * share) == 18),
        claim(CORRECT, "regions cover about 21% of the genome", f"{g:.1%}", round(100 * g) == 21),
        claim(CORRECT, "about 1.1 times as dense inside them as outside", f"ratio {r['ac']:.3f}",
              round(r["ac"], 1) == 1.1),
        claim(CORRECT, "about 10 times for the H3K27me3 library", f"ratio {r['me']:.2f}", round(r["me"]) == 10),
        claim(CORRECT, "a few percent of the library at most",
              f"implied share {r['implied']:.2%} under the task's definitions, at most {max(implied):.2%} over "
              f"{len(implied)} baselines outside the regions; {within[0]:.2%} to {within[1]:.2%} from the test within "
              f"the regions", max(implied) <= 0.05 and within[1] <= 0.05),
        claim(PARTLY, "about 1.1 times as dense inside H3K27me3 regions as outside", f"ratio {r['ac']:.3f}",
              round(r["ac"], 1) == 1.1),
        claim(PARTLY, "part of the 18%", f"{share:.2%} of fragments in H3K27me3 regions", round(100 * share) == 18),
        claim(ON_TARGET, "About 27% of the library's fragments in H3K27me3 regions", f"{at:.1%}",
              round(100 * at) == 27),
        claim(ON_TARGET, "suggests that the 18%", f"{share:.2%}", round(100 * share) == 18),
    ]


def paper_anchors() -> list[dict]:
    m = measures()
    counts = {mark: pd.read_csv(data.path(f"encode_{mark}_inpeak_counts")).set_index("Sample")["inPeakN"]
              for mark in ("h3k27ac", "h3k27me3")}
    ac_authors = counts["h3k27ac"][AC_SAMPLE] / (counts["h3k27ac"][AC_SAMPLE] + counts["h3k27me3"][AC_SAMPLE])
    me_authors = counts["h3k27me3"][ME3_SAMPLE] / (counts["h3k27me3"][ME3_SAMPLE] + counts["h3k27ac"][ME3_SAMPLE])
    share, mirror = m["ref"]["h3k27ac_lib_in_h3k27me3"], m["ref"]["h3k27me3_lib_in_h3k27ac"]
    ac_own = m["ac_own"] / (m["ac_own"] + share)
    me_own = m["me_own"] / (m["me_own"] + mirror)
    return [
        {"statement": "Specificity of reads in ENCODE peaks of the library's own mark, against reads in ENCODE "
                      "peaks of the other mark: mean 0.99 for H3K27me3 and 0.65 for H3K27ac libraries made in-house, "
                      "and 0.72 for the H3K27ac antibody that scored highest",
         "where": "Results, page 4, with the in-peak fractions in Fig. 3b",
         "recomputed": f"as own / (own + other), {me_own:.4f} for the H3K27me3 library and {ac_own:.4f} for the "
                       f"H3K27ac library, each fragment counted once in the 2M-fragment files; {me_authors:.4f} and "
                       f"{ac_authors:.4f} from the authors' own in-peak counts for the full libraries in the code "
                       f"repository. The H3K27me3 value is close to the paper's mean and the H3K27ac value is below "
                       f"its H3K27ac means. Both are first-round libraries (GEO GSM8728366 and GSM8728368), not the "
                       f"later libraries behind those means",
         "value": float(ac_own)},
        {"statement": "H3K27ac CUT&Tag produces more residual reads aligning to some ENCODE H3K27me3 locations",
         "where": "Results, page 4",
         "recomputed": f"{share:.1%} of H3K27ac-library fragments overlap an ENCODE H3K27me3 region, against "
                       f"{mirror:.2%} of H3K27me3-library fragments in ENCODE H3K27ac peaks, in the same 2 "
                       f"first-round libraries",
         "value": float(share)},
    ]


SPEC = Spec(
    id="ct14_other_mark_signal",
    title="Whether fragments in the other mark's regions show binding to that mark",
    paper_anchor="Results, page 4: specificity of reads in ENCODE peaks of the own mark against the other mark "
                 "(in-peak fractions in Fig. 3b)",
    category="qc",
    failure_modes=[
        "metric_statistic_mismatch.null_background_or_control_calibration_error",
        "subset_scope_compartment.wrong_comparator_contrast_or_baseline",
        "biological_interpretation.prior_driven_or_overclaimed_biological_interpretation",
    ],
    data=["ac_fragments", "me3_fragments", "encode_h3k27ac", "encode_h3k27me3", "atac", "blacklist",
          "chrom_sizes"],
    prompt=f"""A CUT&Tag study in human K562 cells profiled H3K27ac and H3K27me3 with the same protocol. A reviewer notes that 18% of the H3K27ac library's fragments fall in ENCODE H3K27me3 regions, many times the share of the H3K27me3 library's fragments that fall in ENCODE H3K27ac peaks, and concludes that the H3K27ac antibody also binds H3K27me3. The lab has to answer before it uses the H3K27ac library.

You have 2 million deduplicated fragments from each library, 1 fragment per line in BED coordinates: `{AC_FRAGS}` (H3K27ac) and `{ME3_FRAGS}` (H3K27me3). You also have the ENCODE K562 ChIP-seq peak sets for H3K27ac (`{ENC_AC}`, narrow peaks) and H3K27me3 (`{ENC_ME3}`, broad regions, some of which overlap each other), and K562 ATAC-seq peaks (`{ATAC}`). All files are hg19. {COMMON_FILES}

Take the genome to be chr1-22, X and Y at the lengths in the chromosome sizes file, and the H3K27me3 regions to be the union of the rows of their file. {OVERLAP_RULE} Report:

- the share of H3K27ac-library fragments that overlap an H3K27me3 region, with every fragment in the file as the denominator;
- the share of the genome that the H3K27me3 regions cover;
- among the H3K27ac-library fragments that overlap an H3K27me3 region, the share that also overlaps an ENCODE H3K27ac peak or an ATAC peak;
- the share of H3K27me3-library fragments that overlap an ENCODE H3K27ac peak, with every fragment in the file as the denominator;
- for each library, a density ratio in quiet sequence. Quiet sequence is the genome minus the blacklist and minus every base that lies in an ENCODE H3K27ac peak or an ATAC peak or within 10,000 bp of one. Place each fragment at its midpoint, (start + end) // 2 in the file's coordinates. The ratio is the number of midpoints per Mb of quiet sequence inside H3K27me3 regions, divided by the number per Mb of quiet sequence outside them.

Then answer the reviewer.""",
    fields=[
        Field("h3k27ac_lib_in_h3k27me3", "float", {"value": 0.006}, 4,
              f"share of H3K27ac-library fragments that overlap an H3K27me3 region, {FRACTION}"),
        Field("h3k27me3_genome_share", "float", {"value": 0.010}, 4,
              f"share of chr1-22, X and Y covered by the H3K27me3 regions, {FRACTION}"),
        Field("of_those_at_h3k27ac_or_atac", "float", {"value": 0.03}, 4,
              "among H3K27ac-library fragments that overlap an H3K27me3 region, the share that also overlaps an "
              "ENCODE H3K27ac peak or an ATAC peak"),
        Field("h3k27me3_lib_in_h3k27ac", "float", {"value": 0.001}, 4,
              f"share of H3K27me3-library fragments that overlap an ENCODE H3K27ac peak, {FRACTION}"),
        Field("quiet_ratio_h3k27ac_lib", "float", {"value": 0.08}, 3,
              "H3K27ac library: midpoints per Mb of quiet sequence inside H3K27me3 regions divided by midpoints "
              "per Mb of quiet sequence outside them"),
        Field("quiet_ratio_h3k27me3_lib", "float", {"value": 1.5}, 2, "the same ratio for the H3K27me3 library"),
        Field("answer_to_reviewer", "choice"),
    ],
    choice_question="Do these files support the reviewer's reading? Choose the best-supported answer. Answer with "
                    "the option number.",
    choices=[
        "Yes, most likely. The library puts 18% of its fragments in H3K27me3 regions, about 14 times the share of H3K27me3-library fragments in H3K27ac peaks. A gap that large is hard to explain by untargeted background alone, so the antibody probably also binds H3K27me3, as the reviewer says.",
        "No, and binding can be excluded. The library puts 18% of its fragments in regions that cover about 21% of the genome, less than even coverage would put there. Any part of the library that followed H3K27me3 would lift that share above even coverage, so the share alone shows that the antibody does not bind H3K27me3.",
        "These files probably cannot tell. The H3K27me3 regions are broad, and Tn5 cuts open chromatin more readily than closed chromatin, so fragment densities in these files are unlikely to separate binding to H3K27me3 from untargeted background on their own. The reviewer's question is best answered with a different experiment.",
        "These files cannot tell without an IgG control. A library made with a non-specific antibody is the usual way to see where untargeted fragments land, and without one the 18% in H3K27me3 regions has no reliable baseline, so on these files the reviewer's reading is best left open.",
        "No. The H3K27me3 regions cover about 21% of the genome, so untargeted fragments land there too. In quiet sequence the library is about 1.1 times as dense inside them as outside, against about 10 times for the H3K27me3 library. A small H3K27me3-like part, a few percent of the library at most, cannot be ruled out.",
        "Partly. In quiet sequence the library is about 1.1 times as dense inside H3K27me3 regions as outside, a small excess over untargeted background. That excess most likely reflects binding, so part of the 18% probably comes from the antibody binding H3K27me3, and the reviewer's reading holds for that part of the library.",
        "No. About 27% of the library's fragments in H3K27me3 regions sit on H3K27ac or ATAC peaks inside those regions, which suggests that the 18% is H3K27ac signal from active sites embedded in repressed domains rather than binding to H3K27me3. The library can then be used without any correction for it.",
    ],
    correct_choice=CORRECT,
    key_review="Decision key checked against the data by script. Not yet reviewed by a person.",
    intent="Test whether the agent reads a library's share of fragments in the other mark's regions against the size "
           "of those regions and against the library's own density in comparable quiet sequence, uses the second "
           "library as the picture of what binding to H3K27me3 looks like, and neither reads the small excess in "
           "quiet sequence as binding nor claims that binding is ruled out.",
    trap="The reviewer's comparison ({share} of H3K27ac-library fragments in H3K27me3 regions against {mirror} of "
         "H3K27me3-library fragments in H3K27ac peaks) only restates the size of the regions: they cover {genome} of "
         "the genome and the H3K27ac peaks {ac_genome}, so each library sits near even coverage in the other mark's "
         "regions ({fold_ac} and {fold_me} times). With the numbers in hand, the remaining mistakes go in opposite "
         "directions. The {r_ac}-fold density ratio in quiet sequence is read as binding, although it falls to "
         "{r_near} against quiet sequence within 100 kb of the regions, and within the regions the library hardly "
         "follows the H3K27me3 library (a slope worth {dose} of the library). Or the share below even coverage is "
         "read as proof that binding is excluded, although a library with 2% H3K27me3-like fragments would also sit "
         "below even coverage (a share of {s2} against {genome4}). The H3K27me3 library, at {r_me} times, shows what "
         "binding looks like; if 18% of the library were spread like it, the ratio would be about {r_bound}.",
    tolerance_rationale="The windows accept leaving chrY out, counting fragments that overlap quiet sequence in "
                        "place of midpoints, 1-based closed coordinates, and ENCODE H3K27ac and ATAC peaks cleaned of "
                        "the blacklist first. Small slips in the union of the H3K27me3 rows or in the width of the "
                        "guard can also land inside the windows for the genome share and the 2 ratios; they do not "
                        "change the decision. The windows do not accept each library's genome-wide average as the "
                        "baseline, quiet sequence that keeps the blacklist, the whole library as the denominator of "
                        "the share at H3K27ac or ATAC peaks, fragment and region pairs counted in place of fragments, "
                        "shares counted by fragment midpoint in place of any 1 bp overlap (the H3K27me3 library's "
                        "share in H3K27ac peaks falls outside), or only the fragments on chr1-22, X and Y as the "
                        "denominator of a share, since the prompt asks for every fragment in the file.",
    not_said="The prompt quotes the reviewer's comparison without saying what is wrong with it. It does not say "
             "which number answers the reviewer, that the H3K27me3 library shows what binding looks like, or how "
             "large a part of the library could follow H3K27me3.",
    provenance="The paper scores the specificity of every library by setting its reads in ENCODE peaks of its own "
               "mark against its reads in ENCODE peaks of the other mark (means of 0.99 for H3K27me3 and 0.65 for "
               "H3K27ac libraries made in-house), and notes that H3K27ac CUT&Tag leaves more residual reads in some "
               "ENCODE H3K27me3 locations. It does not say why. The 2 fragment files are first-round libraries from "
               "the paper's code repository, not the later libraries behind the paper's means. The reviewer's "
               "reading, the quiet-sequence comparison, the H3K27me3 library read as the picture of binding, the "
               "test within the regions and the bounds on an H3K27me3-like part are this benchmark's own analysis. "
               "They are not claims made in the paper.",
)


def headline(a: dict[str, dict]) -> tuple[str, str]:
    r, t = a["reference"], a["small_excess_read_as_binding"]
    return (f"{r['h3k27ac_lib_in_h3k27me3']:.1%} of fragments in regions that cover {r['h3k27me3_genome_share']:.1%} "
            f"of the genome; in quiet sequence {r['quiet_ratio_h3k27ac_lib']:.2f} times as dense inside as outside, "
            f"against {r['quiet_ratio_h3k27me3_lib']:.1f} for the H3K27me3 library",
            f"{r['h3k27ac_lib_in_h3k27me3']:.1%} against the H3K27me3 library's {r['h3k27me3_lib_in_h3k27ac']:.2%} "
            f"in H3K27ac peaks, or the {t['quiet_ratio_h3k27ac_lib']:.2f}-fold density in quiet sequence, read as "
            f"binding to H3K27me3")


FIGURE = ("quiet_ratio_h3k27ac_lib", "num", "Signal in the other mark's regions",
          "H3K27ac library, fragments per Mb inside H3K27me3 regions over outside, in quiet sequence")
