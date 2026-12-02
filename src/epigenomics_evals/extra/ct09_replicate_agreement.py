"""Do SEACR's replicates agree better than MACS2's?

The inputs are 12 peak files from the paper's GEO deposit: 2 replicate H3K27ac
libraries for each of 3 antibodies, each called with MACS2 and with SEACR.
SEACR calls fewer peaks, several times wider than MACS2's.

A larger share of SEACR peaks overlaps a peak of the other replicate. That
share does not change when every peak of 1 replicate is moved by 1,000 bp,
because nearly all SEACR peaks are wider than that, so it cannot rank the 2
callers. The base-pair Jaccard index does fall with the move, and it is higher
for MACS2 in 2 antibodies and for SEACR in 1. The task asks what these
measurements support, and what they do not. Designs that match both peak width
and peak number, which the task does not ask for, put MACS2 ahead; the notes
report them.
"""
from __future__ import annotations

import math
from functools import lru_cache

import numpy as np

from .. import data
from ..intervals import (
    STANDARD_CHROMS,
    Intervals,
    clean_peaks,
    count_overlaps,
    drop_blacklisted,
    intersect_bp,
    keep_standard,
    merge,
    merged_bp,
    overlaps_any,
)
from ..specs import COMMON_FILES, FRACTION, OVERLAP_RULE, Field, Spec
from ..tasks import Control

ANTIBODIES = ("ab177", "ab4729", "diag")
CALLERS = ("MACS2", "SEACR")
GSM = {("ab177", 1): "GSM8728355", ("ab177", 2): "GSM8728356", ("ab4729", 1): "GSM8728357",
       ("ab4729", 2): "GSM8728358", ("diag", 1): "GSM8728359", ("diag", 2): "GSM8728360"}
MOVE = 1000  # bp added to the start and end of every replicate-2 peak
SEED = 9  # for the randomly placed peaks of 1 wrong analysis

SEACR_BETTER, CORRECT, MACS2_PRECISE, DEPTH, MEAN_JACCARD, MAJORITY, TOO_FEW = 1, 2, 3, 4, 5, 6, 7


def peak_file(caller: str, ab: str, rep: int) -> str:
    stem = f"{GSM[(ab, rep)]}_{ab}-{rep}_rmDup_"
    if caller == "MACS2":
        return stem + "q1e-5_macs2_peaks.bed.gz"
    return stem + "individual_seacr_top0.01_peaks.stringent.bed.gz"


FILE_NAMES = [peak_file(c, ab, rep) for c in CALLERS for ab in ANTIBODIES for rep in (1, 2)]
DATA_SUMMARY = ("12 peak files from GEO GSE286492, MACS2 and SEACR for 2 replicates of each of 3 H3K27ac "
                "antibodies (GSM8728355 to GSM8728360), hg19-blacklist.v2.bed.gz, hg19.chrom.sizes")


# --- reading and simple measures ----------------------------------------------


def _filtered(iv: Intervals) -> Intervals:
    return clean_peaks(iv, data.load("blacklist"))


@lru_cache(maxsize=None)
def peaks(caller: str, ab: str, rep: int) -> Intervals:
    """1 library's peaks, blacklisted peaks and non-standard contigs removed."""
    return _filtered(data.load_geo(peak_file(caller, ab, rep)))


def moved(iv: Intervals, d: int = MOVE) -> Intervals:
    """Every peak moved d bp along the chromosome, widths unchanged."""
    return Intervals(iv.chrom, iv.start + d, iv.end + d, iv.extra)


def one_way(a: Intervals, b: Intervals, closed: bool = False) -> float:
    """Share of a's peaks that overlap a peak of b."""
    return float(np.mean(overlaps_any(a, b, closed)))


def share(a: Intervals, b: Intervals, closed: bool = False) -> float:
    """The overlap share of the prompt: the mean of the 2 directions."""
    return (one_way(a, b, closed) + one_way(b, a, closed)) / 2


def jaccard(a: Intervals, b: Intervals) -> float:
    """Bases covered by both sets over bases covered by either."""
    both = intersect_bp(a, b)
    return both / (merged_bp(a) + merged_bp(b) - both)


def dice(a: Intervals, b: Intervals) -> float:
    """Twice the bases covered by both sets over the bases of the 2 sets added together."""
    return 2 * intersect_bp(a, b) / (merged_bp(a) + merged_bp(b))


def blacklisted_bases_cut(iv: Intervals) -> Intervals:
    """Blacklisted bases cut out of every peak, as bedtools subtract does (a peak can split in 2), then
    chr1-22, X and Y kept."""
    bl = merge(data.load("blacklist"))
    blocks = {chrom: (bl.start[idx], bl.end[idx]) for chrom, idx in bl.groups().items()}
    hit = overlaps_any(iv, bl)
    pieces = list(zip(iv.chrom[~hit], iv.start[~hit], iv.end[~hit]))
    for c, s, e in zip(iv.chrom[hit], iv.start[hit], iv.end[hit]):
        b_start, b_end = blocks[c]
        i = int(np.searchsorted(b_end, s, side="right"))  # first blacklisted block that ends after s
        while i < len(b_start) and b_start[i] < e:
            if b_start[i] > s:
                pieces.append((c, s, int(b_start[i])))
            s = max(s, int(b_end[i]))
            i += 1
        if s < e:
            pieces.append((c, s, e))
    chrom, start, end = zip(*pieces)
    return keep_standard(Intervals(np.array(chrom, dtype=object), np.array(start, dtype=np.int64),
                                   np.array(end, dtype=np.int64)))


@lru_cache(maxsize=None)
def chrom_sizes() -> dict[str, int]:
    out = {}
    for line in data.path("chrom_sizes").read_text().splitlines():
        chrom, size = line.split("\t")[:2]
        out[chrom] = int(size)
    return out


def placed_at_random(iv: Intervals, rng: np.random.Generator) -> Intervals:
    """Each chromosome's peaks rotated by 1 random offset: widths and spacing kept, positions lost."""
    start, end = iv.start.copy(), iv.end.copy()
    for chrom, idx in iv.groups().items():
        size = chrom_sizes()[chrom]
        offset = int(rng.integers(1_000_000, size - 1_000_000))
        start[idx] = (iv.start[idx] + offset) % size
        end[idx] = start[idx] + iv.width[idx]
    return Intervals(iv.chrom, start, end)


AUTOSOMES = tuple(f"chr{i}" for i in range(1, 23))


def autosomes(iv: Intervals) -> Intervals:
    return iv.take(np.isin(iv.chrom, AUTOSOMES))


def shared_chromosomes(a: Intervals, b: Intervals) -> tuple[Intervals, Intervals]:
    """Both replicates restricted to the chromosomes on which each has at least 1 peak."""
    both = sorted(set(a.chrom.tolist()) & set(b.chrom.tolist()))
    return a.take(np.isin(a.chrom, both)), b.take(np.isin(b.chrom, both))


def merged_region_agreement(a: Intervals, b: Intervals) -> float:
    """Share of the merged regions of 2 replicates that hold a peak from each."""
    regions = merge(Intervals(np.r_[a.chrom, b.chrom], np.r_[a.start, b.start], np.r_[a.end, b.end]))
    return float(np.mean(overlaps_any(regions, a) & overlaps_any(regions, b)))


# --- the controls ------------------------------------------------------------


def answer(prep=_filtered, closed: bool = False, move_rep: int = 2, d: int = MOVE, pooled: bool = False,
           first_only: bool = False, null=None, agreement=None, pair=None, choice: int = CORRECT) -> dict:
    """Every answer field for 1 way of doing the analysis.

    prep: filter applied to each file. pair: optional step applied to the 2
    replicates together after prep. closed: 1-based closed coordinates.
    move_rep, d: which replicate is moved, and by how much. pooled: count the
    peaks of both directions together instead of averaging the 2 shares.
    first_only: report only the share of replicate-1 peaks found in replicate 2.
    null: replaces the move with another way of displacing replicate 2.
    agreement: replaces the base-pair Jaccard index.
    """
    def combine(a: Intervals, b: Intervals) -> float:
        if first_only:
            return one_way(a, b, closed)
        if pooled:
            hits = overlaps_any(a, b, closed).sum() + overlaps_any(b, a, closed).sum()
            return float(hits / (len(a) + len(b)))
        return share(a, b, closed)

    def replicates(caller: str, ab: str) -> tuple[Intervals, Intervals]:
        a, b = (prep(data.load_geo(peak_file(caller, ab, rep))) for rep in (1, 2))
        return pair(a, b) if pair else (a, b)

    out = {}
    rng = np.random.default_rng(SEED)
    for caller in CALLERS:
        before, after = [], []
        for ab in ANTIBODIES:
            a, b = replicates(caller, ab)
            if null is not None:
                a2, b2 = a, null(b, rng)
            elif move_rep == 2:
                a2, b2 = a, moved(b, d)
            else:
                a2, b2 = moved(a, d), b
            before.append(combine(a, b))
            after.append(combine(a2, b2))
        out[f"share_{caller.lower()}"] = float(np.mean(before))
        out[f"moved_share_{caller.lower()}"] = float(np.mean(after))
    for ab in ANTIBODIES:
        value = {}
        for caller in CALLERS:
            a, b = replicates(caller, ab)
            if closed:
                a, b = (Intervals(x.chrom, x.start, x.end + 1) for x in (a, b))
            value[caller] = (agreement or jaccard)(a, b)
        out[f"jaccard_seacr_minus_macs2_{ab}"] = float(value["SEACR"] - value["MACS2"])
    out["conclusion"] = choice
    return out


def controls() -> list[Control]:
    bl = data.load("blacklist")
    ref = answer()

    def decided(choice: int) -> dict:
        return dict(ref, conclusion=choice)

    return [
        Control("reference", "reference",
                "Drop blacklisted peaks and non-standard contigs. For each antibody and caller, average the 2 "
                "directional shares before and after moving replicate 2 by 1,000 bp, and compute the base-pair "
                "Jaccard index. Read the move as a test of whether the share can tell a real partner from a near "
                "miss.", ref),
        Control("unfiltered_peaks", "variant", "Use the 12 peak files as delivered.",
                answer(prep=lambda iv: iv)),
        Control("blacklist_only", "variant", "Drop blacklisted peaks only.",
                answer(prep=lambda iv: drop_blacklisted(iv, bl))),
        Control("blacklisted_bases_cut", "variant",
                "Cut the blacklisted bases out of each peak, as bedtools subtract does, instead of dropping the "
                "peak; keep chr1-22, X and Y.", answer(prep=blacklisted_bases_cut)),
        Control("standard_chromosomes_only", "variant", "Keep chr1-22, X and Y, without the blacklist.",
                answer(prep=keep_standard)),
        Control("autosomes_only", "variant",
                "Filter as the reference, then keep chr1-22 only in all 12 files, because 1 SEACR file has no "
                "peak on chrX or chrY.", answer(prep=lambda iv: autosomes(_filtered(iv)))),
        Control("chromosomes_in_both_replicates", "variant",
                "Filter as the reference, then compare each replicate pair only on the chromosomes that carry "
                "peaks in both of its files.", answer(pair=shared_chromosomes)),
        Control("book_ended_counts", "variant",
                "1-based closed coordinates: touching peaks overlap, and every peak covers 1 more base.",
                answer(closed=True)),
        Control("replicate_1_moved", "variant",
                "Move replicate 1 by 1,000 bp instead of replicate 2. For the overlaps this is the same as moving "
                "replicate 2 by 1,000 bp toward lower coordinates.", answer(move_rep=1)),
        Control("directions_pooled", "variant",
                "Count the peaks of both replicates together (overlapping peaks over all peaks) instead of "
                "averaging the 2 directional shares.", answer(pooled=True)),
        Control("first_replicate_only", "trap",
                "Report only the share of replicate-1 peaks that overlap replicate 2, before and after the move.",
                answer(first_only=True)),
        Control("random_placement_null", "trap",
                "Replace the 1 kb move with replicate-2 peaks rotated along their chromosome by 1 random offset, "
                "a common null for overlap counts. Both callers sit far above it, and the higher share is read "
                "as the more reproducible caller.",
                answer(null=placed_at_random, choice=SEACR_BETTER)),
        Control("jaccard_counted_in_regions", "trap",
                "Count merged regions in place of bases: the share of the merged regions of 2 replicates that "
                "hold a peak from each. SEACR then leads on both measures and is chosen.",
                answer(agreement=merged_region_agreement, choice=SEACR_BETTER)),
        Control("dice_in_place_of_jaccard", "trap",
                "Report the Dice coefficient (twice the shared bases over the bases of both replicates added "
                "together) in place of the Jaccard index. The decision is right.",
                answer(agreement=dice)),
        Control("share_read_as_reproducibility", "trap",
                "Correct numbers, but takes the higher share, unchanged by the move, as proof that SEACR's "
                "peaks are more reproducible.", decided(SEACR_BETTER)),
        Control("move_read_as_precision", "trap",
                "Correct numbers, but reads MACS2's loss under the move as proof that MACS2 places peaks more "
                "precisely and so has the more reproducible replicates.", decided(MACS2_PRECISE)),
        Control("majority_of_antibodies", "trap",
                "Correct numbers, but declares MACS2 the winner because its Jaccard index is higher in 2 of "
                "the 3 antibodies.", decided(MAJORITY)),
        Control("jaccard_averaged_over_antibodies", "trap",
                "Correct numbers, but averages the Jaccard index over the 3 antibodies and declares SEACR the "
                "winner on that mean.", decided(MEAN_JACCARD)),
        Control("depth_blamed", "trap",
                "Correct numbers, but reads the 1.4-fold gap in MACS2 peak number for ab4729 as a depth "
                "difference and puts the shares and Jaccard values down to depth.", decided(DEPTH)),
    ]


# --- the evidence ------------------------------------------------------------


def per_antibody(measure, caller: str, d: int = 0) -> list[float]:
    """A replicate measure for each antibody, replicate 2 moved by d bp."""
    return [measure(peaks(caller, ab, 1), moved(peaks(caller, ab, 2), d)) for ab in ANTIBODIES]


def widths(caller: str) -> list[np.ndarray]:
    return [peaks(caller, ab, rep).width for ab in ANTIBODIES for rep in (1, 2)]


def wider_than_1kb() -> tuple[float, float]:
    """Smallest share of SEACR peaks wider than 1,000 bp in any library, and the largest share for MACS2."""
    return (min(float(np.mean(w > MOVE)) for w in widths("SEACR")),
            max(float(np.mean(w > MOVE)) for w in widths("MACS2")))


def _scaled(iv: Intervals, factor: float) -> Intervals:
    """Every peak scaled about its middle; at least 1 bp kept."""
    middle = (iv.start + iv.end) / 2
    half = np.maximum(iv.width * factor / 2, 1)
    start = np.maximum(np.round(middle - half), 0).astype(np.int64)
    return Intervals(iv.chrom, start, np.round(middle + half).astype(np.int64))


def _padded(iv: Intervals, bp: int) -> Intervals:
    return Intervals(iv.chrom, np.maximum(iv.start - bp, 0), iv.end + bp)


@lru_cache(maxsize=None)
def width_swap() -> dict[str, tuple[float, float]]:
    """Mean share before and after the move with SEACR narrowed, or MACS2 widened, to the other's median width."""
    out = {}
    for name in ("SEACR narrowed", "MACS2 widened"):
        before, after = [], []
        for ab in ANTIBODIES:
            pair = []
            for rep in (1, 2):
                m, s = peaks("MACS2", ab, rep), peaks("SEACR", ab, rep)
                med_m, med_s = float(np.median(m.width)), float(np.median(s.width))
                pair.append(_scaled(s, med_m / med_s) if name == "SEACR narrowed"
                            else _padded(m, int(round((med_s - med_m) / 2))))
            before.append(share(*pair))
            after.append(share(pair[0], moved(pair[1])))
        out[name] = (float(np.mean(before)), float(np.mean(after)))
    return out


def _window(caller: str, iv: Intervals, width: int = 500, at: str = "summit") -> Intervals:
    """A window of fixed width around each peak's summit (MACS2 column 10; SEACR the middle of its
    highest-signal region, column 6) or around the middle of the peak."""
    if at == "middle":
        centre = (iv.start + iv.end) // 2
    elif caller == "MACS2":
        centre = iv.start + iv.extra[9].to_numpy(dtype=np.int64)
    else:
        region = iv.extra[5].str.extract(r":(\d+)-(\d+)$").astype(np.int64)
        centre = ((region[0] + region[1]) // 2).to_numpy(dtype=np.int64)
    start = np.maximum(centre - width // 2, 0)
    return Intervals(iv.chrom, start, start + width)


def _strongest(iv: Intervals, n: int, column: int = 8) -> Intervals:
    """The n peaks with the highest value in 1 column (by default MACS2's -log10 q, column 9)."""
    keep = np.zeros(len(iv), dtype=bool)
    keep[np.argsort(-iv.extra[column].to_numpy(dtype=float), kind="stable")[:n]] = True
    return iv.take(keep)


def same_number(caller: str, ab: str) -> tuple[Intervals, Intervals]:
    """The 2 replicates; MACS2 cut to its strongest peaks, as many as SEACR calls in the same library."""
    if caller == "SEACR":
        return peaks("SEACR", ab, 1), peaks("SEACR", ab, 2)
    return tuple(_strongest(peaks("MACS2", ab, r), len(peaks("SEACR", ab, r))) for r in (1, 2))


@lru_cache(maxsize=None)
def other_designs() -> dict[str, dict[str, list[float]]]:
    """The Jaccard index (or, for "smaller set", shared bases over the smaller replicate) under designs that
    handle peak width or peak number differently."""
    designs = {
        "equal number": lambda c, ab: same_number(c, ab),
        "summit 500 bp": lambda c, ab: tuple(_window(c, peaks(c, ab, r)) for r in (1, 2)),
        "middle 500 bp": lambda c, ab: tuple(_window(c, peaks(c, ab, r), at="middle") for r in (1, 2)),
        "both": lambda c, ab: tuple(_window(c, x) for x in same_number(c, ab)),
    }
    out = {name: {c: [jaccard(*make(c, ab)) for ab in ANTIBODIES] for c in CALLERS} for name, make in designs.items()}
    out["smaller set"] = {c: [intersect_bp(peaks(c, ab, 1), peaks(c, ab, 2))
                              / min(merged_bp(peaks(c, ab, 1)), merged_bp(peaks(c, ab, 2))) for ab in ANTIBODIES]
                          for c in CALLERS}
    return out


TOP = 10_000  # peaks kept per library in the designs that cut both callers to the same number


@lru_cache(maxsize=None)
def both_matched() -> list[list[float]]:
    """SEACR minus MACS2 Jaccard index for each antibody, in 5 designs that match peak width and peak number:
    MACS2 cut to SEACR's peak number with windows of 300, 500 or 1,000 bp around each summit, and both callers
    cut to their 10,000 strongest peaks (SEACR ranked by its total signal or by its highest signal) with
    500 bp windows around each summit."""
    rows = [[jaccard(*(_window("SEACR", x, width) for x in same_number("SEACR", ab)))
             - jaccard(*(_window("MACS2", x, width) for x in same_number("MACS2", ab))) for ab in ANTIBODIES]
            for width in (300, 500, 1000)]
    rows += [[jaccard(*(_window("SEACR", _strongest(peaks("SEACR", ab, r), TOP, column)) for r in (1, 2)))
              - jaccard(*(_window("MACS2", _strongest(peaks("MACS2", ab, r), TOP)) for r in (1, 2)))
              for ab in ANTIBODIES]
             for column in (3, 4)]
    return rows


def width_scaled_share(caller: str, k: float = 1.0) -> float:
    """Mean share with every replicate-2 peak moved by k times the median width of replicate 2's peaks."""
    return float(np.mean([share(peaks(caller, ab, 1),
                                moved(peaks(caller, ab, 2), int(round(k * float(np.median(peaks(caller, ab, 2).width))))))
                          for ab in ANTIBODIES]))


def _log10_tail(k: np.ndarray, lam: float) -> np.ndarray:
    """log10 P(X >= k) for X ~ Poisson(lam), for whole numbers k well above lam."""
    series = np.cumprod(lam / (k[:, None] + np.arange(1, 25)), axis=1).sum(axis=1)
    log_pmf = -lam + k * math.log(lam) - np.array([math.lgamma(x + 1) for x in k])
    return (log_pmf + np.log1p(series)) / math.log(10)


@lru_cache(maxsize=None)
def background_rate(ab: str, rep: int) -> tuple[float, float]:
    """MACS2's genome-wide background rate in 1 library, and the largest relative error with which that
    rate reproduces the file's -log10 p column.

    With 1 background for the whole genome, every fold value is a whole number divided by (rate + 1), so
    the fold values sit on a grid. Any fraction of the grid's step would fit them as well, so the largest
    step is taken: the smallest gap between distinct fold values, refined on whole numbers up to 50. The
    -log10 p column, a Poisson tail at the same rate, checks that choice.
    """
    iv = data.load_geo(peak_file("MACS2", ab, rep))
    fold, p = (iv.extra[col].to_numpy(dtype=float) for col in (6, 7))
    gaps = np.diff(np.unique(np.round(fold, 4)))
    k = np.round(fold / gaps[gaps > 1e-3].min())
    low = k <= 50
    step = float((fold[low] * k[low]).sum() / (k[low] ** 2).sum())
    rate = 1 / step - 1
    k = np.round(fold / step)
    return rate, float(np.max(np.abs(-_log10_tail(k, rate) - p) / p))


def macs2_per_seacr(prep=_filtered) -> tuple[list[float], list[float], list[float]]:
    """For each library, the number of MACS2 peaks overlapping each SEACR peak: mean and sd over the SEACR
    peaks with at least 1, and the mean over all SEACR peaks."""
    hit_mean, hit_sd, all_mean = [], [], []
    for ab in ANTIBODIES:
        for rep in (1, 2):
            n = count_overlaps(prep(data.load_geo(peak_file("SEACR", ab, rep))),
                               prep(data.load_geo(peak_file("MACS2", ab, rep))))
            hit_mean.append(float(n[n > 0].mean()))
            hit_sd.append(float(n[n > 0].std(ddof=1)))
            all_mean.append(float(n.mean()))
    return hit_mean, hit_sd, all_mean


def chromosomes_favouring_seacr(ab: str, min_peaks: int = 20) -> tuple[int, int]:
    """Chromosomes where SEACR's Jaccard index is higher, of those with enough peaks in all 4 sets."""
    up = total = 0
    for chrom in STANDARD_CHROMS:
        value = {}
        for caller in CALLERS:
            a, b = (iv.take(iv.chrom == chrom) for iv in (peaks(caller, ab, 1), peaks(caller, ab, 2)))
            if len(a) < min_peaks or len(b) < min_peaks:
                break
            value[caller] = jaccard(a, b)
        if len(value) == 2:
            total += 1
            up += value["SEACR"] > value["MACS2"]
    return up, total


def _pts(x: float) -> str:
    return f"{100 * x:+.1f}"


def _list(values, fmt: str = "{:.3f}") -> str:
    return ", ".join(fmt.format(v) for v in values)


def key_checks() -> list[str]:
    s_m, s_s = per_antibody(share, "MACS2"), per_antibody(share, "SEACR")
    m_m, m_s = per_antibody(share, "MACS2", MOVE), per_antibody(share, "SEACR", MOVE)
    j_m, j_s = per_antibody(jaccard, "MACS2"), per_antibody(jaccard, "SEACR")
    jm_m, jm_s = per_antibody(jaccard, "MACS2", MOVE), per_antibody(jaccard, "SEACR", MOVE)
    seacr_wide, macs2_wide = wider_than_1kb()
    n = {c: [len(peaks(c, ab, rep)) for ab in ANTIBODIES for rep in (1, 2)] for c in CALLERS}
    med = {c: [float(np.median(w)) for w in widths(c)] for c in CALLERS}
    far = {d: float(np.mean(per_antibody(share, "SEACR", d))) for d in (1500, 2000)}
    swap = width_swap()
    other = other_designs()
    chroms = [chromosomes_favouring_seacr(ab) for ab in ANTIBODIES]
    rng = np.random.default_rng(SEED)
    chance = {c: float(np.mean([share(peaks(c, ab, 1), placed_at_random(peaks(c, ab, 2), rng)) for ab in ANTIBODIES]))
              for c in CALLERS}
    x_counts = [int((peaks(c, ab, rep).chrom == "chrX").sum()) for c in CALLERS for ab in ANTIBODIES for rep in (1, 2)
                if (c, ab, rep) != ("SEACR", "diag", 2)]
    auto = answer(prep=lambda iv: autosomes(_filtered(iv)))
    auto_lead = [share(*(autosomes(peaks("SEACR", ab, r)) for r in (1, 2)))
                 - share(*(autosomes(peaks("MACS2", ab, r)) for r in (1, 2))) for ab in ANTIBODIES]
    rate = {(ab, rep): background_rate(ab, rep) for ab in ANTIBODIES for rep in (1, 2)}
    fold_apart = [max(rate[(ab, 1)][0], rate[(ab, 2)][0]) / min(rate[(ab, 1)][0], rate[(ab, 2)][0]) for ab in ANTIBODIES]
    deep, shallow = (1, 2) if rate[("ab4729", 1)][0] > rate[("ab4729", 2)][0] else (2, 1)
    both = both_matched()
    macs2_lead = [-x for row in both for x in row]
    scaled = {c: width_scaled_share(c) for c in CALLERS}

    def ahead(design: str, caller: str) -> int:
        rival = "SEACR" if caller == "MACS2" else "MACS2"
        return sum(x > y for x, y in zip(other[design][caller], other[design][rival]))

    return [
        f"MACS2 calls {min(n['MACS2']):,} to {max(n['MACS2']):,} peaks per library, with median widths of "
        f"{min(med['MACS2']):.0f} to {max(med['MACS2']):.0f} bp. SEACR calls {min(n['SEACR']):,} to {max(n['SEACR']):,}, "
        f"with median widths of {min(med['SEACR']):.0f} to {max(med['SEACR']):.0f} bp. At least {seacr_wide:.1%} of the "
        f"SEACR peaks in each library are wider than 1,000 bp, against at most {macs2_wide:.1%} of MACS2 peaks.",
        f"Overlap share for ab177, ab4729 and diag: MACS2 {_list(s_m)}, SEACR {_list(s_s)}. SEACR leads in every "
        f"antibody, by {_list([s - m for s, m in zip(s_s, s_m)], '{:.3f}')}.",
        f"After moving replicate 2 by 1,000 bp the shares are MACS2 {_list(m_m)} and SEACR {_list(m_s)}. The move "
        f"changes SEACR's share by {_list([b - a for a, b in zip(s_s, m_s)], '{:+.4f}')} and MACS2's by "
        f"{_list([b - a for a, b in zip(s_m, m_m)], '{:+.4f}')}. SEACR's mean share is {far[1500]:.3f} after a 1,500 bp "
        f"move and {far[2000]:.3f} after a 2,000 bp move, still above MACS2's unmoved {np.mean(s_m):.3f}. A SEACR "
        f"replicate displaced by 2 kb thus scores higher on the share than MACS2's real replicate.",
        f"Width, not the caller, sets the response to the move. SEACR peaks narrowed about their middle to the MACS2 "
        f"median width of the same library have a mean share of {swap['SEACR narrowed'][0]:.3f}, and "
        f"{swap['SEACR narrowed'][1]:.3f} after the move. MACS2 peaks widened to the SEACR median width go from "
        f"{swap['MACS2 widened'][0]:.3f} to {swap['MACS2 widened'][1]:.3f}. Reading the move as a sign of precise "
        f"placement by MACS2 is therefore not supported.",
        f"Replicate-2 peaks rotated along their chromosome by 1 random offset give mean shares of "
        f"{chance['MACS2']:.3f} (MACS2) and {chance['SEACR']:.3f} (SEACR). Both callers are far above that null, which "
        f"therefore cannot show whether a measure separates a real partner from a near miss.",
        f"The Jaccard index does fall with the move for both callers: MACS2 {_list(j_m)} to {_list(jm_m)}, SEACR "
        f"{_list(j_s)} to {_list(jm_s)}. Unmoved, SEACR minus MACS2 is "
        f"{_list([s - m for s, m in zip(j_s, j_m)], '{:+.4f}')}: MACS2 is higher for ab177 and diag, SEACR for "
        f"ab4729. The mean over antibodies ({np.mean(j_m):.4f} MACS2, {np.mean(j_s):.4f} SEACR) is carried by ab4729.",
        f"The split is not noise from a few regions. Per chromosome, SEACR's Jaccard index is higher on "
        + ", ".join(f"{up} of {total}" for up, total in chroms)
        + " chromosomes for ab177, ab4729 and diag. ab177 is close to a tie; ab4729 and diag point in opposite "
        f"directions on nearly every chromosome. The MACS2 replicates of ab4729 cover "
        f"{merged_bp(peaks('MACS2', 'ab4729', 1)) / 1e6:.1f} and {merged_bp(peaks('MACS2', 'ab4729', 2)) / 1e6:.1f} Mb, "
        f"which caps their Jaccard index at "
        f"{merged_bp(peaks('MACS2', 'ab4729', 1)) / merged_bp(peaks('MACS2', 'ab4729', 2)):.2f}; its SEACR replicates "
        f"cover {merged_bp(peaks('SEACR', 'ab4729', 1)) / 1e6:.1f} and {merged_bp(peaks('SEACR', 'ab4729', 2)) / 1e6:.1f} Mb. "
        f"The files do not show how much of that gap comes from the libraries and how much from the caller.",
        f"The SEACR file of diag replicate 2 has no peak on chrX or chrY. The other 11 libraries keep "
        f"{min(x_counts):,} to {max(x_counts):,} chrX peaks each after filtering. On chr1-22 only, SEACR minus MACS2 is "
        f"{_list([auto[f'jaccard_seacr_minus_macs2_{ab}'] for ab in ANTIBODIES], '{:+.4f}')} for the Jaccard index, and "
        f"SEACR's lead on the share is {_list(auto_lead)}: the same signs and the same reading.",
        f"Unequal depth does not explain the share. MACS2's genome-wide background rate, the expected fragment "
        f"coverage per base, measures each library's depth: "
        + "; ".join(f"{rate[(ab, 1)][0]:.3f} and {rate[(ab, 2)][0]:.3f} for the {ab} replicates ({x:.2f}-fold apart)"
                    for ab, x in zip(ANTIBODIES, fold_apart))
        + f". It is read from the fixed step between a file's fold-enrichment values, and it reproduces the "
        f"-log10 p value of every peak in that file (largest relative error {max(e for _, e in rate.values()):.0e}). "
        f"The ab177 replicates, equal in depth, show a share lead as large as any ({s_s[0] - s_m[0]:.3f}) and the "
        f"same flat response to the move. Peak number does not follow depth: the deeper ab4729 replicate has more "
        f"MACS2 peaks ({len(peaks('MACS2', 'ab4729', deep)):,} against {len(peaks('MACS2', 'ab4729', shallow)):,}) but "
        f"fewer SEACR peaks ({len(peaks('SEACR', 'ab4729', deep)):,} against {len(peaks('SEACR', 'ab4729', shallow)):,}).",
        f"Attempts to break the key with designs the prompt does not ask for, each as the Jaccard index for ab177, "
        f"ab4729 and diag. Peak number matched, with MACS2 cut to its strongest peaks by q-value, as many as SEACR "
        f"calls in the same library: MACS2 {_list(other['equal number']['MACS2'], '{:.4f}')} against SEACR "
        f"{_list(other['equal number']['SEACR'], '{:.4f}')}. Width matched, with every peak cut to 500 bp around its "
        f"summit: MACS2 {_list(other['summit 500 bp']['MACS2'])} against SEACR {_list(other['summit 500 bp']['SEACR'])}; "
        f"around the middle of each peak instead: MACS2 {_list(other['middle 500 bp']['MACS2'])} against SEACR "
        f"{_list(other['middle 500 bp']['SEACR'])}. Both matched, with MACS2 cut as above and then 500 bp around every "
        f"summit: MACS2 {_list(other['both']['MACS2'])} against SEACR {_list(other['both']['SEACR'])}. Shared bases over "
        f"the smaller replicate, in place of the Jaccard index: MACS2 {_list(other['smaller set']['MACS2'])} against "
        f"SEACR {_list(other['smaller set']['SEACR'])}.",
        f"So matching width alone puts SEACR ahead in {ahead('summit 500 bp', 'SEACR')} of 3 antibodies with windows "
        f"around summits but in {ahead('middle 500 bp', 'SEACR')} of 3 with windows around peak middles. Matching peak "
        f"number alone puts MACS2 ahead by "
        + " and ".join(f"{other['equal number']['MACS2'][i] - other['equal number']['SEACR'][i]:.3f}" for i in (0, 2))
        + f" for ab177 and diag and leaves ab4729 close to a tie (MACS2 ahead by "
        f"{other['equal number']['MACS2'][1] - other['equal number']['SEACR'][1]:.4f}). Matching both puts MACS2 ahead in "
        f"all 3 antibodies in {sum(all(x < 0 for x in row) for row in both)} of {len(both)} such designs (MACS2 cut to "
        f"SEACR's peak number with windows of 300, 500 or 1,000 bp around each summit, or both callers cut to their "
        f"{TOP:,} strongest peaks, SEACR ranked by its total or by its highest signal), by {min(macs2_lead):.3f} to "
        f"{max(macs2_lead):.3f}: the direction of the paper's Fig. 4d. Moving replicate 2 by 1 median width of its own "
        f"peaks, in place of 1 kb, lowers the mean share from {np.mean(s_m):.3f} to {scaled['MACS2']:.3f} for MACS2 and "
        f"from {np.mean(s_s):.3f} to {scaled['SEACR']:.3f} for SEACR: with a move sized to the peaks SEACR's share falls "
        f"more, so the drop under a move does not rank the callers either.",
        f"None of these designs is asked for, and the key claims only what the requested measures show: the share "
        f"cannot rank the callers and the Jaccard index splits. Option {MAJORITY} stays wrong although MACS2 leads once "
        f"width and number are both matched: its support is the 2-to-1 split of the requested Jaccard index, in which "
        f"ab177 is close to a tie (SEACR higher on {chroms[0][0]} of {chroms[0][1]} chromosomes) and the mean over the 3 "
        f"antibodies favours SEACR. Option {TOO_FEW} is wrong the other way: the ab4729 and diag pairs each give a "
        f"direction that holds on nearly every chromosome, and the designs that match both width and number rank "
        f"the callers alike in all 3 antibodies, so these files can judge more than that option allows.",
    ]


def facts() -> dict:
    s_m, s_s = per_antibody(share, "MACS2"), per_antibody(share, "SEACR")
    m_m, m_s = per_antibody(share, "MACS2", MOVE), per_antibody(share, "SEACR", MOVE)
    j_m, j_s = per_antibody(jaccard, "MACS2"), per_antibody(jaccard, "SEACR")
    lead = [s - m for s, m in zip(s_s, s_m)]
    med_ratio = [float(np.median(peaks("SEACR", ab, r).width) / np.median(peaks("MACS2", ab, r).width))
                 for ab in ANTIBODIES for r in (1, 2)]
    swap = width_swap()
    return {
        "width_low": f"{min(med_ratio):.1f}",
        "width_high": f"{max(med_ratio):.1f}",
        "lead_low": f"{100 * min(lead):.0f}",
        "lead_high": f"{100 * max(lead):.0f}",
        "seacr_move": _pts(float(np.mean(m_s) - np.mean(s_s))),
        "macs2_move": _pts(float(np.mean(m_m) - np.mean(s_m))),
        "seacr_wide": f"{wider_than_1kb()[0]:.1%}",
        "seacr_2kb": f"{np.mean(per_antibody(share, 'SEACR', 2000)):.3f}",
        "macs2_share": f"{np.mean(s_m):.3f}",
        "n_macs2": str(sum(m > s for m, s in zip(j_m, j_s))),
        "n_seacr": str(sum(s > m for m, s in zip(j_m, j_s))),
        "narrow_move": _pts(swap["SEACR narrowed"][1] - swap["SEACR narrowed"][0]),
    }


def option_claims() -> list[dict]:
    s_m, s_s = per_antibody(share, "MACS2"), per_antibody(share, "SEACR")
    m_m, m_s = per_antibody(share, "MACS2", MOVE), per_antibody(share, "SEACR", MOVE)
    j_m, j_s = per_antibody(jaccard, "MACS2"), per_antibody(jaccard, "SEACR")
    lead = [round(100 * (s - m)) for s, m in zip(s_s, s_m)]
    flat = max(abs(b - a) for a, b in zip(s_s, m_s))
    fall = 1 - float(np.mean(m_m) / np.mean(s_m))
    n4729 = [len(peaks("MACS2", "ab4729", r)) for r in (1, 2)]
    more, fewer = (1, 0) if n4729[1] > n4729[0] else (0, 1)
    found = [one_way(peaks("MACS2", "ab4729", 1 + fewer), peaks("MACS2", "ab4729", 1 + more)),
             one_way(peaks("MACS2", "ab4729", 1 + more), peaks("MACS2", "ab4729", 1 + fewer))]
    macs2_higher = sum(m > s for m, s in zip(j_m, j_s))
    seacr_higher = sum(s > m for m, s in zip(j_m, j_s))
    files_per_antibody = {ab: sum(f"_{ab}-" in f for f in FILE_NAMES) // len(CALLERS) for ab in ANTIBODIES}

    def claim(option: int, text: str, measured: str, holds: bool) -> dict:
        assert text in SPEC.choices[option - 1], f"option {option} does not contain: {text}"
        return {"claim": text, "measured": measured, "holds": bool(holds), "option": option}

    return [
        claim(SEACR_BETTER, "In all 3 antibodies a larger share of SEACR peaks is found in the other replicate",
              "SEACR minus MACS2 share: " + _list([s - m for s, m in zip(s_s, s_m)]), all(s > m for s, m in zip(s_s, s_m))),
        claim(SEACR_BETTER, "by 7 to 11 points", f"gaps of {', '.join(str(x) for x in lead)} points, rounded",
              min(lead) == 7 and max(lead) == 11),
        claim(SEACR_BETTER, "that share holds up when replicate 2 is moved by 1 kb",
              f"largest change of SEACR's share in any antibody {flat:.4f}", flat < 0.01),
        claim(CORRECT, "SEACR's share stays where it was when replicate 2 is moved by 1 kb",
              f"largest change of SEACR's share in any antibody {flat:.4f}", flat < 0.01),
        claim(CORRECT, "nearly all SEACR peaks are wider than 1 kb",
              f"at least {wider_than_1kb()[0]:.2%} of the peaks in each SEACR library", wider_than_1kb()[0] >= 0.99),
        claim(CORRECT, "the Jaccard index favours MACS2 in 2 antibodies and SEACR in 1",
              f"MACS2 higher in {macs2_higher} of 3, SEACR in {seacr_higher}", macs2_higher == 2 and seacr_higher == 1),
        claim(MACS2_PRECISE, "takes away about a third of MACS2's share", f"relative fall of {fall:.1%}", 0.3 <= fall <= 0.37),
        claim(MACS2_PRECISE, "leaves SEACR's share where it was", f"largest change in any antibody {flat:.4f}", flat < 0.01),
        claim(DEPTH, "The MACS2 replicates of ab4729 differ 1.4-fold in peak number",
              f"{n4729[0]:,} and {n4729[1]:,} peaks, {max(n4729) / min(n4729):.2f}-fold",
              round(max(n4729) / min(n4729), 1) == 1.4),
        claim(DEPTH, "the replicate with more peaks finds more of the other's",
              f"replicate {1 + more} ({n4729[more]:,} peaks) finds {found[0]:.1%} of replicate {1 + fewer}'s peaks; "
              f"replicate {1 + fewer} finds {found[1]:.1%} of replicate {1 + more}'s", found[0] > found[1]),
        claim(MEAN_JACCARD, "averaged over the 3 antibodies the Jaccard index is still higher for SEACR, 0.63 against 0.62",
              f"mean Jaccard SEACR {np.mean(j_s):.4f}, MACS2 {np.mean(j_m):.4f}",
              round(float(np.mean(j_s)), 2) == 0.63 and round(float(np.mean(j_m)), 2) == 0.62),
        claim(MAJORITY, "it is higher for MACS2 in 2 of the 3 antibodies", f"MACS2 higher in {macs2_higher} of 3",
              macs2_higher == 2),
        claim(TOO_FEW, "With only 2 replicates per antibody",
              "peak files per antibody and caller: " + ", ".join(f"{ab} {k}" for ab, k in files_per_antibody.items()),
              set(files_per_antibody.values()) == {2}),
    ]


def paper_anchors() -> list[dict]:
    n = {c: [len(peaks(c, ab, rep)) for ab in ANTIBODIES for rep in (1, 2)] for c in CALLERS}
    med = {c: [float(np.median(w)) for w in widths(c)] for c in CALLERS}
    ratio = [s / m for s, m in zip(med["SEACR"], med["MACS2"])]
    mean, sd, mean_all = macs2_per_seacr()
    raw_mean, raw_sd, _ = macs2_per_seacr(prep=lambda iv: iv)

    def span(values: list[float]) -> str:
        return f"{min(values):.2f} to {max(values):.2f}"

    return [
        {"statement": "SEACR defined fewer H3K27ac peaks than MACS2",
         "where": "Results, peak calling",
         "recomputed": f"SEACR {min(n['SEACR']):,} to {max(n['SEACR']):,} peaks per library, MACS2 "
                       f"{min(n['MACS2']):,} to {max(n['MACS2']):,}, fewer in each of the 6 H3K27ac benchmarking "
                       f"libraries in GEO (blacklist and non-standard contigs removed)",
         "value": float(max(s / m for s, m in zip(n["SEACR"], n["MACS2"])))},
        {"statement": "H3K27ac SEACR peaks were significantly wider than MACS2 peaks",
         "where": "Results, peak calling",
         "recomputed": f"median width SEACR {min(med['SEACR']):.0f} to {max(med['SEACR']):.0f} bp, MACS2 "
                       f"{min(med['MACS2']):.0f} to {max(med['MACS2']):.0f} bp, {min(ratio):.1f} to {max(ratio):.1f} "
                       f"times wider in the same 6 libraries",
         "value": float(min(ratio))},
        {"statement": "Several MACS2 peaks often overlap 1 SEACR peak: on average 1.35 to 1.68 MACS2 peaks "
                      "overlap a SEACR peak per sample (sd 0.79 to 1.39)",
         "where": "Results, peak calling",
         "recomputed": f"MACS2 peaks overlapping each SEACR peak of the same library, over the SEACR peaks with at "
                       f"least 1: mean {span(mean)} (sd {span(sd)}) in the same 6 libraries, blacklist and "
                       f"non-standard contigs removed, equal to the paper's ranges to 2 decimals. The paper does not "
                       f"say which SEACR peaks it counted. The files as delivered give {span(raw_mean)} (sd "
                       f"{span(raw_sd)}), and counting every SEACR peak gives a mean of {span(mean_all)}: near "
                       f"matches only",
         "value": float(min(mean))},
    ]


def _file_list(caller: str) -> str:
    return "\n".join(f"- `{peak_file(caller, ab, rep)}`" for ab in ANTIBODIES for rep in (1, 2))


SPEC = Spec(
    id="ct09_replicate_agreement",
    title="Whether the wider-peak caller has the more reproducible replicates",
    paper_anchor="Fig. 4d and the peak-caller comparison in Results (consistency of MACS2 and SEACR peaks)",
    category="peak_calling",
    failure_modes=[
        "metric_statistic_mismatch.wrong_metric_summary_rank_or_association",
        "metric_statistic_mismatch.null_background_or_control_calibration_error",
        "biological_interpretation.prior_driven_or_overclaimed_biological_interpretation",
    ],
    data=[f"geo:{f}" for f in FILE_NAMES] + ["blacklist", "chrom_sizes"],
    prompt=f"""A lab made 2 replicate H3K27ac CUT&Tag libraries in human K562 cells with each of 3 antibodies against H3K27ac, catalogue numbers ab177178, ab4729 and C15410196, written `ab177`, `ab4729` and `diag` in the file names. The number after the antibody name is the replicate. PCR duplicates were removed and peaks were called on every library with 2 callers (hg19).

MACS2, narrow peaks at q < 1e-5:

{_file_list("MACS2")}

SEACR, stringent mode, top 1% of regions:

{_file_list("SEACR")}

{COMMON_FILES}

The lab will use 1 caller for its next experiments and wants the one whose replicates agree better. A colleague proposes SEACR, because a larger share of its peaks is found in the other replicate. Check the proposal with these measures, computed for each antibody and each caller:

- overlap share: the share of replicate-1 peaks that overlap a replicate-2 peak and the share of replicate-2 peaks that overlap a replicate-1 peak, averaged (the mean of the 2 shares)
- moved overlap share: the same after moving every replicate-2 peak 1,000 bp toward higher coordinates (add 1,000 to its start and to its end)
- Jaccard index: the number of bases covered by peaks of both replicates, divided by the number of bases covered by peaks of either replicate

{OVERLAP_RULE} For each caller, report the overlap share and the moved overlap share, each averaged over the 3 antibodies. For each antibody, report the SEACR Jaccard index minus the MACS2 Jaccard index. Then choose the statement that is best supported.""",
    fields=[
        Field("share_macs2", "float", {"value": 0.02}, 4,
              f"MACS2 overlap share, mean over the 3 antibodies, {FRACTION}"),
        Field("moved_share_macs2", "float", {"value": 0.02}, 4,
              "MACS2 moved overlap share, mean over the 3 antibodies"),
        Field("share_seacr", "float", {"value": 0.015}, 4,
              "SEACR overlap share, mean over the 3 antibodies"),
        Field("moved_share_seacr", "float", {"value": 0.015}, 4,
              "SEACR moved overlap share, mean over the 3 antibodies"),
        Field("jaccard_seacr_minus_macs2_ab177", "float", {"value": 0.006}, 4,
              "SEACR Jaccard index minus MACS2 Jaccard index for the ab177 replicates (negative when MACS2 is higher)"),
        Field("jaccard_seacr_minus_macs2_ab4729", "float", {"lower": 0.0081, "upper": 0.012}, 4,
              "the same for the ab4729 replicates"),
        Field("jaccard_seacr_minus_macs2_diag", "float", {"lower": 0.012, "upper": 0.016}, 4,
              "the same for the diag replicates"),
        Field("conclusion", "choice"),
    ],
    choice_question="Which statement about the colleague's proposal is best supported? Answer with the option number.",
    choices=[
        "SEACR's replicates agree better. In all 3 antibodies a larger share of SEACR peaks is found in the other replicate, by 7 to 11 points, and that share holds up when replicate 2 is moved by 1 kb, so SEACR's calls are also the ones that withstand small errors in where a peak is placed.",
        "Neither caller is shown by these measures to agree better. SEACR's share stays where it was when replicate 2 is moved by 1 kb, as nearly all SEACR peaks are wider than 1 kb, and the Jaccard index favours MACS2 in 2 antibodies and SEACR in 1, so neither measure ranks the callers.",
        "MACS2's replicates agree better. Moving replicate 2 by 1 kb takes away about a third of MACS2's share and leaves SEACR's share where it was, which shows that MACS2 places its peaks precisely, so its replicates are the more reproducible of the 2 callers.",
        "Neither caller is shown by these measures to agree better. The MACS2 replicates of ab4729 differ 1.4-fold in peak number, so the replicate with more peaks finds more of the other's, and the shares and Jaccard values reflect sequencing depth rather than the callers.",
        "SEACR's replicates agree better. Part of its lead on the share comes from its wider peaks, but the Jaccard index counts shared bases rather than peaks, so the lead holds: averaged over the 3 antibodies the Jaccard index is still higher for SEACR, 0.63 against 0.62.",
        "MACS2's replicates agree better. SEACR leads on the share only because its peaks are wider. The Jaccard index counts shared bases rather than peaks, and it is higher for MACS2 in 2 of the 3 antibodies, so the majority of antibodies favours MACS2.",
        "Neither caller can be judged from these files. With only 2 replicates per antibody a difference between the callers cannot be tested, so the shares, the moved shares and the Jaccard values cannot rank the callers until more replicates are made.",
    ],
    correct_choice=CORRECT,
    key_review="Decision key checked against the data by script. Not yet reviewed by a person.",
    intent="Test whether the agent reads a displacement control correctly before it ranks 2 peak callers whose "
           "median peak widths differ {width_low} to {width_high}-fold: a share that does not drop when 1 replicate "
           "is moved by 1 kb cannot rank them. Also test whether the agent then claims no more than the remaining "
           "measure supports, in either direction. The task ct05_promoter_denominator already shows that wide "
           "peaks inflate a share of peaks; this task adds a displacement control that measures the effect, and a "
           "base-pair measure that splits by antibody.",
    trap="The overlap share is read as reproducibility. SEACR leads by {lead_low} to {lead_high} points in every "
         "antibody, but moving every replicate-2 peak by 1,000 bp changes SEACR's mean share by {seacr_move} points "
         "and MACS2's by {macs2_move} points, because {seacr_wide} or more of the peaks in each SEACR library are wider "
         "than 1 kb. Even a 2,000 bp move leaves SEACR at {seacr_2kb}, above MACS2's unmoved {macs2_share}. The "
         "Jaccard index, which the move lowers for both callers, is higher for MACS2 in {n_macs2} antibodies and "
         "for SEACR in {n_seacr}. Reading the move as precise placement by MACS2 is the opposite error: SEACR "
         "peaks narrowed to MACS2's median width change by {narrow_move} points under the same move.",
    tolerance_rationale="The windows accept the peak files as delivered, blacklist-only or standard-chromosome "
                        "filtering, blacklisted bases cut out of peaks in place of dropping the peaks, chr1-22 only "
                        "or only the chromosomes present in both files of a pair, 1-based closed coordinates, moving "
                        "replicate 1 (the same, for the overlaps, as moving replicate 2 toward lower coordinates), "
                        "and counting the peaks of both directions together. They do not accept the share in 1 "
                        "direction only, peaks rotated to random positions in place of the 1 kb move, agreement "
                        "counted in merged regions in place of bases, or the Dice coefficient in place of the "
                        "Jaccard index.",
    not_said="The prompt asks for the moved share but does not say what it shows. It does not mention peak width "
             "or peak number, and does not say which measure should decide. It does not ask for designs that match "
             "peak width or peak number; the key claims only what the requested measures show, and the notes "
             "report those designs. It does not say that the SEACR file of diag replicate 2 has no peak on chrX or "
             "chrY; the windows accept analyses that notice this and those that do not.",
    provenance="The 12 peak files are the paper's 6 H3K27ac benchmarking libraries in GEO (GSE286492), called with "
               "the thresholds the paper chose (MACS2 q < 1e-5, SEACR stringent 0.01), as the file names state. The "
               "paper reports that SEACR calls fewer, significantly wider H3K27ac peaks. It compares the "
               "consistency of the 2 callers with DiffBind correlations based on binary peak overlap across 17 "
               "peak sets (MACS2 and SEACR peaks of these 6 libraries, 4 sets from another study and the ENCODE "
               "set; Fig. 4d), where MACS2 is the more consistent. The overlap share, the 1 kb move and the "
               "base-pair Jaccard index of the 6 replicate pairs are this benchmark's own analysis. They are a "
               "different measurement from the paper's, and this task does not reproduce Fig. 4d. Of the further "
               "designs in the notes, those that match both peak width and peak number give MACS2 the higher "
               "Jaccard index in all 3 antibodies, the paper's direction.",
)


def headline(a: dict[str, dict]) -> tuple[str, str]:
    r = a["reference"]
    j = [r[f"jaccard_seacr_minus_macs2_{ab}"] for ab in ANTIBODIES]
    return (f"share of peaks found in the other replicate: SEACR {r['share_seacr']:.1%}, MACS2 {r['share_macs2']:.1%}; "
            f"after a 1 kb move SEACR {r['moved_share_seacr']:.1%}, MACS2 {r['moved_share_macs2']:.1%}; the Jaccard "
            f"index favours MACS2 for {sum(x < 0 for x in j)} antibodies and SEACR for {sum(x > 0 for x in j)}",
            "the higher share, unchanged by the move, read as SEACR having the more reproducible peaks")


FIGURE = ("moved_share_seacr", "pct", "Can the measure see a near miss",
          "SEACR share of peaks found in the other replicate after a 1 kb move")
