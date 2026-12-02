"""Did PCR duplication produce the short fragments?

The inputs are 2 fragment-length tables for 1 H3K27ac CUT&Tag library, one
with duplicates kept and one with duplicates removed, and Picard's report.
Dividing one table by the other gives the copies sequenced per unique
fragment, for any range of lengths.

As a class, fragments under 100 bp carry fewer copies per unique fragment
than nucleosome-length fragments, and counted once each they are still about
a quarter of the library, so duplication does not explain why there are so
many of them. That does not show that PCR worked against them: the copies
rise again below 30 bp, the curve has a sharp step between 73 and 74 bp,
next to the 75 bp read length, and copies also reflect steps after PCR. The
tables cannot settle where the fragments come from.
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np
import pandas as pd

from .. import data
from ..specs import AC_PICARD, FRACTION, Field, Spec
from ..tasks import Control

KEPT = "Diagenode_C15410196_1_50_withDup_fragmentLen.txt"
REMOVED = "Diagenode_C15410196_1_50_rmDup_fragmentLen.txt"
FILES = {
    "ac_fraglen_withdup": f"{data.DEMO}/alignment/sam/fragmentLen/{KEPT}",
    "ac_fraglen_rmdup": f"{data.DEMO}/alignment/sam/fragmentLen/{REMOVED}",
}

SHORT_MAX = 99  # "under 100 bp"
NUCLEOSOME = (150, 250)  # both ends included
BIN = 10  # bins 20-29, 30-39, ...
SCAN = (31, 250)  # neighbouring lengths compared here
WIDTHS = (1, 2, 3, 5, 10)  # lengths pooled on each side when looking for the largest change
WELL_COUNTED = 1000  # unique fragments a bin needs in the variant that skips sparse bins
PERIOD_SCAN = (30, 140)  # lengths searched for a regular rise and fall in the unique counts

TREND_EXTENDED, RATES_LOOK_EQUAL, PCR_AGAINST_SHORT, COUNTS_AND_MEAN = 1, 2, 3, 4
OPEN_CHROMATIN, REMOVAL_ARTIFACT, CORRECT, NO_POSITIONS = 5, 6, 7, 8


# --- reading the tables ------------------------------------------------------


def _rows(name: str) -> pd.DataFrame:
    """A length table as delivered: no header, 1 row per length, rows sorted as text."""
    return pd.read_csv(data.path(name), sep="\t", header=None, names=["length", "n"])


@lru_cache(maxsize=None)
def tables() -> tuple[pd.Series, pd.Series]:
    """(unique, kept): fragments per length after and before duplicate removal, matched by length."""
    unique = _rows("ac_fraglen_rmdup").set_index("length")["n"]
    kept = _rows("ac_fraglen_withdup").set_index("length")["n"]
    lengths = unique.index.union(kept.index)
    return unique.reindex(lengths, fill_value=0), kept.reindex(lengths, fill_value=0)


def copies(lo: int, hi: int) -> float:
    """Copies per unique fragment over the lengths lo to hi, both ends included, counts pooled first."""
    unique, kept = tables()
    return float(kept.loc[lo:hi].sum() / unique.loc[lo:hi].sum())


def share(counts: pd.Series, lo: int, hi: int) -> float:
    return float(counts.loc[lo:hi].sum() / counts.sum())


def _bins(counts: pd.Series) -> pd.Series:
    """Counts summed over 10 bp bins, indexed by the first length of each bin."""
    return counts.groupby(counts.index // BIN * BIN).sum()


# --- the controls ------------------------------------------------------------


def _pooled(u: pd.Series, k: pd.Series, lo: int, hi: int) -> float:
    return float(k.loc[lo:hi].sum() / u.loc[lo:hi].sum())


def _per_length(u: pd.Series, k: pd.Series, lo: int, hi: int) -> pd.Series:
    """Copies per unique fragment at each length from lo to hi, both ends included."""
    return k.loc[lo:hi] / u.loc[lo:hi].replace(0, np.nan)


def _top_pooled(u: pd.Series, k: pd.Series) -> int:
    return int((_bins(k) / _bins(u).replace(0, np.nan)).idxmax())


def _top_well_counted(u: pd.Series, k: pd.Series) -> int:
    """The top bin among bins with at least WELL_COUNTED unique fragments."""
    counted = _bins(u)
    return int((_bins(k) / counted.replace(0, np.nan))[counted >= WELL_COUNTED].idxmax())


def _most_removed(u: pd.Series, k: pd.Series) -> int:
    return int((_bins(k) - _bins(u)).idxmax())


def _share_ratio(u: pd.Series, k: pd.Series, lo: int, hi: int) -> float:
    """Share of the kept table over share of the unique table: each table normalised to 1 first."""
    return share(k, lo, hi) / share(u, lo, hi)


def _top_share_ratio(u: pd.Series, k: pd.Series) -> int:
    return int(((_bins(k) / k.sum()) / (_bins(u) / u.sum()).replace(0, np.nan)).idxmax())


def controls() -> list[Control]:
    unique, kept = tables()
    rm, wd = _rows("ac_fraglen_rmdup"), _rows("ac_fraglen_withdup")
    inner = rm.merge(wd, on="length", suffixes=("_u", "_k")).set_index("length").sort_index()
    by_row = rm.assign(kept=wd["n"]).set_index("length").sort_index()  # pandas pairs row numbers, not lengths
    dropped = sorted(set(rm["length"]) ^ set(wd["length"]))
    mismatched = int((rm["length"] != wd["length"].iloc[:len(rm)]).sum())
    sparse = _bins(unique)[_bins(unique) < WELL_COUNTED].index
    short, nuc = copies(0, SHORT_MAX), copies(*NUCLEOSOME)
    gap = 100 * ((1 - 1 / nuc) - (1 - 1 / short))

    def answer(u: pd.Series = unique, k: pd.Series = kept, ratio=_pooled, top=_top_pooled,
               short_max: int = SHORT_MAX, choice: int = CORRECT) -> dict:
        return {
            "frac_under_100_dups_removed": share(u, 0, short_max),
            "frac_under_100_dups_kept": share(k, 0, short_max),
            "copies_under_100": ratio(u, k, 0, short_max),
            "copies_150_to_250": ratio(u, k, *NUCLEOSOME),
            "most_copies_bin_start": top(u, k),
            "answer_to_reviewer": choice,
        }

    return [
        Control("reference", "reference",
                "Match the 2 tables by length, pool the counts over each class and each 10 bp bin, divide, and "
                "read the whole curve before answering the reviewer.", answer()),
        Control("inner_join_on_length", "variant",
                f"Join the tables on length keeping only lengths found in both, which drops {len(dropped)} length "
                f"({', '.join(f'{x} bp' for x in dropped)}, {int(kept.loc[dropped].sum())} fragment).",
                answer(inner["n_u"], inner["n_k"])),
        Control("length_100_counted_as_short", "variant",
                "Count fragments of exactly 100 bp as short.", answer(short_max=SHORT_MAX + 1)),
        Control("top_bin_from_well_counted_bins", "variant",
                f"Choose the top bin only among bins with at least {WELL_COUNTED:,} unique fragments, so that a "
                f"sparse bin cannot win by chance. This leaves out {len(sparse)} sparse bins, all at "
                f"{int(sparse.min())} bp or more.", answer(top=_top_well_counted)),
        Control("tables_joined_by_row", "trap",
                f"Put the 2 tables side by side row by row. They are sorted as text and 1 has an extra row, so "
                f"{mismatched} rows pair different lengths. No error is raised.", answer(by_row["n"], by_row["kept"])),
        Control("shares_divided_not_counts", "trap",
                "Normalise each table to 1, as a density plot does, then divide: a ratio of shares reported as "
                "copies per unique fragment.", answer(ratio=_share_ratio, top=_top_share_ratio)),
        Control("judged_by_counts", "trap",
                f"Report the bin that loses the most fragments as the most duplicated, and take the {short:.0f}-fold "
                f"rise in short fragments and the shorter mean length as proof that PCR made them.",
                answer(top=_most_removed, choice=COUNTS_AND_MEAN)),
        Control("long_fragment_trend_extended", "trap",
                "Correct numbers, but extends the fall in copies above 120 bp to fragments under 100 bp.",
                answer(choice=TREND_EXTENDED)),
        Control("smooth_bins_read_as_pcr", "trap",
                "Correct numbers, but reads the fall across 10 bp bins below 100 bp as PCR working against short "
                "molecules.", answer(choice=PCR_AGAINST_SHORT)),
        Control("origin_read_from_copy_number", "trap",
                "Correct numbers, but takes the low copy number as proof that short fragments come from open "
                "chromatin.", answer(choice=OPEN_CHROMATIN)),
        Control("rates_called_equal", "trap",
                f"Correct numbers, but compares duplication rates near 100%, where a {gap:.0f}-point gap hides a "
                f"{nuc / short:.1f}-fold difference in copies, and concludes that nothing can be said.",
                answer(choice=RATES_LOOK_EQUAL)),
        Control("removal_blamed_on_long_fragments", "trap",
                "Correct numbers, but assumes duplicate removal takes long fragments most often and prefers the "
                "duplicates-kept table.", answer(choice=REMOVAL_ARTIFACT)),
        Control("positions_said_to_be_needed", "trap",
                "Correct numbers, but decides that duplication cannot be read per length without positions.",
                answer(choice=NO_POSITIONS)),
    ]


# --- the evidence ------------------------------------------------------------


@lru_cache(maxsize=None)
def step() -> tuple[int, float, float, float, float]:
    """The largest change in copies per unique fragment between neighbouring lengths, 31-250 bp.

    Returns the first length above it, its size, its size in units of counting error
    (sqrt(1/unique(L) + 1/unique(L-1)) on the log scale), the largest change at any other
    neighbouring pair, and the median change elsewhere.
    """
    unique, kept = tables()
    lo, hi = SCAN
    per = kept / unique.replace(0, np.nan)
    r = np.log(per.loc[lo:hi].to_numpy() / per.loc[lo - 1:hi - 1].to_numpy())
    err = np.sqrt(1 / unique.loc[lo:hi].to_numpy() + 1 / unique.loc[lo - 1:hi - 1].to_numpy())
    i = int(np.argmax(np.abs(r)))
    others = np.abs(np.delete(r, i))
    return (lo + i, float(np.exp(r[i])), float(abs(r[i]) / err[i]), float(np.exp(others.max())),
            float(np.exp(np.median(others)) - 1))


def windowed_step(width: int) -> tuple[int, float]:
    """Boundary in 31-250 bp where pooled copies over `width` lengths above differ most from `width` below."""
    def ratio(b: int) -> float:
        return copies(b, b + width - 1) / copies(b - width, b - 1)

    best = max(range(SCAN[0], SCAN[1] + 1), key=lambda b: abs(np.log(ratio(b))))
    return best, ratio(best)


def without_step(factor: float) -> tuple[float, float]:
    """Copies per unique fragment under 100 bp, and the share under 100 bp with duplicates kept, once the
    kept counts below the step are multiplied by `factor`."""
    unique, kept = tables()
    k = kept.astype(float)
    k.loc[:step()[0] - 1] *= factor
    return float(k.loc[:SHORT_MAX].sum() / unique.loc[:SHORT_MAX].sum()), float(k.loc[:SHORT_MAX].sum() / k.sum())


def mean_length(counts: pd.Series) -> float:
    return float((counts.index.to_numpy() * counts).sum() / counts.sum())


def worst_case_reassignment() -> tuple[int, float]:
    """A worst case for the split of copies by length: the copies at 100-149 bp above the 150-250 bp rate,
    and the copies per unique fragment under 100 bp if every one of them belonged there instead."""
    unique, kept = tables()
    lo, hi = SHORT_MAX + 1, NUCLEOSOME[0] - 1
    excess = float(kept.loc[lo:hi].sum() - copies(*NUCLEOSOME) * unique.loc[lo:hi].sum())
    return int(round(excess)), float((kept.loc[:SHORT_MAX].sum() + excess) / unique.loc[:SHORT_MAX].sum())


def periodicity(lags: tuple[int, ...] = (5, 10, 15)) -> dict[int, float]:
    """Autocorrelation of the log unique counts over PERIOD_SCAN at each lag, once a cubic trend is removed."""
    unique, _ = tables()
    lo, hi = PERIOD_SCAN
    x = np.arange(lo, hi + 1)
    y = np.log(unique.loc[lo:hi].to_numpy(dtype=float))
    r = y - np.polyval(np.polyfit(x, y, 3), x)
    return {lag: float(np.corrcoef(r[:-lag], r[lag:])[0, 1]) for lag in lags}


@lru_cache(maxsize=None)
def aligned_spans() -> tuple[float, float, float]:
    """The authors' 2-million-fragment sample of the same duplicates-removed library (a file outside this
    task), with lengths taken from aligned coordinates: share under 100 bp, and copies per unique fragment
    under 100 bp and at 150-250 bp when its counts, scaled to the library, stand in for the unique table."""
    unique, kept = tables()
    span = pd.Series(data.load("ac_fragments").width)
    scaled = span.value_counts().sort_index() * (unique.sum() / len(span))
    lengths = scaled.index.union(kept.index)
    s, k = scaled.reindex(lengths, fill_value=0), kept.reindex(lengths, fill_value=0)
    return (float((span <= SHORT_MAX).mean()), float(k.loc[:SHORT_MAX].sum() / s.loc[:SHORT_MAX].sum()),
            float(k.loc[NUCLEOSOME[0]:NUCLEOSOME[1]].sum() / s.loc[NUCLEOSOME[0]:NUCLEOSOME[1]].sum()))


def _picard_metrics() -> dict[str, str]:
    """The metrics line of the Picard report, by column name."""
    lines = [ln for ln in data.path("ac_picard").read_text().splitlines() if ln.strip() and not ln.startswith("#")]
    return dict(zip(lines[0].split("\t"), lines[1].split("\t")))


def key_checks() -> list[str]:
    unique, kept = tables()
    removed = kept - unique
    m = _picard_metrics()
    short, nuc, whole = copies(0, SHORT_MAX), copies(*NUCLEOSOME), float(kept.sum() / unique.sum())
    bounds = [73, 74, 89, 99, 100, 109, 119, 149]
    windows = [(150, 250), (140, 260), (150, 200), (180, 250), (120, 270), (147, 250)]
    gap = min(copies(w0, w1) - copies(0, b) for b in bounds for w0, w1 in windows)
    first, jump, z, largest_other, typical = step()
    windowed = [windowed_step(w) for w in WIDTHS]
    sizes = [jump] + [r for _, r in windowed]
    fixed = [without_step(f) for f in (min(sizes), max(sizes))]
    share_u, share_k = share(unique, 0, SHORT_MAX), share(kept, 0, SHORT_MAX)
    moved = [(s - share_k) / (share_u - share_k) for _, s in fixed]
    bins, counted = _bins(kept) / _bins(unique), _bins(unique)
    span_short, span_copies, span_nuc = aligned_spans()
    n_short, n_nuc = int(unique.loc[:SHORT_MAX].sum()), int(unique.loc[NUCLEOSOME[0]:NUCLEOSOME[1]].sum())
    excess, worst = worst_case_reassignment()
    per_short, per_nuc = _per_length(unique, kept, 0, SHORT_MAX), _per_length(unique, kept, *NUCLEOSOME)
    b1, b2 = int(bins.index.min()), int(bins.index.min()) + BIN  # the 2 shortest bins
    rise = bins[b1] / bins[b2]
    rise_z = abs(np.log(rise)) / np.sqrt(1 / counted[b1] + 1 / counted[b2])
    lowest = int(per_short.loc[b1:b2 + BIN - 1].idxmin())
    ac = periodicity()
    return [
        f"The tables hold {int(kept.sum()):,} and {int(unique.sum()):,} fragments: Picard's read pairs examined "
        f"({int(m['READ_PAIRS_EXAMINED']):,}), and the same number minus its {int(m['READ_PAIR_DUPLICATES']):,} "
        f"duplicates. Both count the same alignments, before and after removal, so kept minus unique gives the "
        f"copies removed at each length to a close approximation. It is exact if every copy is reported at the "
        f"same length as the fragment Picard keeps. It is never negative ({int((unique > kept).sum())} of "
        f"{len(unique)} lengths). A worst case for the key: fragments of {SHORT_MAX + 1}-{NUCLEOSOME[0] - 1} bp carry "
        f"{copies(SHORT_MAX + 1, NUCLEOSOME[0] - 1):.1f} copies per unique fragment, more than at "
        f"{NUCLEOSOME[0]}-{NUCLEOSOME[1]} bp. If every copy there above the {NUCLEOSOME[0]}-{NUCLEOSOME[1]} bp rate "
        f"({excess:,} copies) belonged to fragments under 100 bp, these would carry {worst:.1f} copies per unique "
        f"fragment, still below {nuc:.1f}.",
        f"Counted once each, {share_u:.1%} of fragments are under 100 bp ({int(unique.loc[:SHORT_MAX].sum()):,} of "
        f"{int(unique.sum()):,}). Duplication removes copies, never unique fragments, so it cannot account for these. "
        f"A second measurement outside the task files agrees: the authors' 2-million-fragment sample of the same "
        f"duplicates-removed library, with lengths from aligned coordinates, has {span_short:.1%} under 100 bp.",
        f"Copies per unique fragment are {short:.2f} under 100 bp, {nuc:.2f} at 150-250 bp and {whole:.2f} for the "
        f"whole library. With every short boundary from under 74 to under 150 bp and every nucleosome window tried "
        f"(150-250, 140-260, 150-200, 180-250, 120-270, 147-250 bp), the short class has fewer copies, by "
        f"{gap:.1f} or more. Counting unique fragments by aligned span instead gives {span_copies:.2f} and "
        f"{span_nuc:.2f}. Other summaries of the per-length copies keep the order: their unweighted mean is "
        f"{per_short.mean():.2f} against {per_nuc.mean():.2f}, and their median {per_short.median():.2f} against "
        f"{per_nuc.median():.2f}.",
        f"Fragments under 100 bp are {share_u:.1%} of unique fragments but {share(removed, 0, SHORT_MAX):.1%} of the "
        f"{int(removed.sum()):,} copies removed as duplicates, so they are under-represented among duplicates. "
        f"Keeping duplicates multiplies them {short:.1f}-fold, against {whole:.1f}-fold for the whole library.",
        f"The curve rises and then falls. In 10 bp bins, copies per unique fragment peak at {int(bins.idxmax())}-"
        f"{int(bins.idxmax()) + 9} bp ({bins.max():.1f}) and fall to {bins[600]:.1f} at 600-609 bp. Below the peak "
        f"they fall again: {copies(100, 149):.1f} at 100-149 bp, {copies(74, SHORT_MAX):.1f} at 74-99 bp and "
        f"{copies(0, 73):.1f} under 74 bp. So no single rule of the form 'shorter molecules are copied more' or "
        f"'shorter molecules are copied less' fits the whole curve.",
        f"Length by length, copies go from {copies(first - 1, first - 1):.1f} at {first - 1} bp to "
        f"{copies(first, first):.1f} at {first} bp, a {jump:.2f}-fold step, about {z:.0f} times its counting error. "
        f"No other pair of neighbouring lengths from {SCAN[0] - 1} to {SCAN[1]} bp differs by more than "
        f"{largest_other:.2f}-fold, and the median change is {typical:.1%}. Pooling 1, 2, 3, 5 or 10 lengths on each "
        f"side puts the largest change at " + ", ".join(str(b) for b, _ in windowed) + " bp, with sizes of "
        + ", ".join(f"{r:.2f}" for _, r in windowed) + ". The step sits next to the 75 bp read length.",
        f"What the step does and does not settle. Multiplying the kept counts below {first} bp by the step "
        f"({min(sizes):.2f} to {max(sizes):.2f}-fold) moves the share under 100 bp with duplicates kept from "
        f"{share_k:.1%} to {fixed[0][1]:.1%}-{fixed[1][1]:.1%}, {min(moved):.0%} to {max(moved):.0%} of the way back "
        f"to {share_u:.1%}. It leaves {fixed[0][0]:.1f} to {fixed[1][0]:.1f} copies per unique fragment under 100 bp, "
        f"still below {nuc:.1f}. Part of the shortfall is tied to the read length and part follows length smoothly. "
        f"Copies per unique fragment also reflect steps after PCR, such as cluster generation and sequencing, and "
        f"these tables cannot separate those steps from PCR. So option 3's 'The shorter the molecule, the less PCR "
        f"amplified it' is not supported, and the key makes no claim about why the copies are lower.",
        f"Inside the short range, copies do not keep falling as fragments get shorter. In the bins the prompt asks "
        f"for, {b1}-{b1 + BIN - 1} bp carries {bins[b1]:.1f} copies per unique fragment ({int(counted[b1]):,} unique "
        f"fragments) against {bins[b2]:.1f} at {b2}-{b2 + BIN - 1} bp ({int(counted[b2]):,}), a {rise:.2f}-fold "
        f"difference about {rise_z:.0f} times its counting error. Length by length the copies drop from "
        f"{per_short[b1]:.1f} at {b1} bp to {per_short[lowest]:.1f} at {lowest} bp, so here the longer fragments "
        f"carry fewer. Option 3's run of falling bins, from 90-99 down to {b2}-{b2 + BIN - 1} bp, stops just above "
        f"this bin.",
        f"The longest fragments are removed least often, not most (option 6): duplication rate "
        f"{1 - 1 / copies(401, 10_000):.1%} over 400 bp and {1 - 1 / copies(601, 10_000):.1%} over 600 bp, against "
        f"{1 - 1 / nuc:.1%} at 150-250 bp. The mean length falls from {mean_length(unique):.0f} to "
        f"{mean_length(kept):.0f} bp with duplicates kept because fragments over 400 bp drop from "
        f"{share(unique, 401, 10_000):.1%} to {share(kept, 401, 10_000):.1%} of the library, while the share under "
        f"100 bp falls too (option 4).",
        f"Fragments of nucleosome scale do not share 1 copy number (option 5): {copies(100, 149):.1f} at 100-149 bp, "
        f"{copies(150, 200):.1f} at 150-200 bp, {copies(201, 250):.1f} at 201-250 bp and {copies(300, 400):.1f} at "
        f"300-400 bp. No table holds a position, so where any fragment comes from cannot be located here. Lengths "
        f"give hints at most: from {PERIOD_SCAN[0]} to {PERIOD_SCAN[1]} bp the unique counts rise and fall about "
        f"every 10 bp, close to 1 turn of the DNA helix (autocorrelation {ac[5]:+.2f}, {ac[10]:+.2f} and "
        f"{ac[15]:+.2f} at lags of 5, 10 and 15 bp, once a smooth trend is removed). A hint of that kind does not "
        f"locate a fragment.",
        f"Duplication rates of {1 - 1 / short:.1%} and {1 - 1 / nuc:.1%} (option 2) mean {short:.1f} and {nuc:.1f} "
        f"copies, a {nuc / short:.2f}-fold difference between classes of {n_short:,} and {n_nuc:,} unique fragments, "
        f"whose counting errors are about {np.sqrt(1 / n_short):.2%} and {np.sqrt(1 / n_nuc):.2%}. Near 100%, a small "
        f"gap in rates is a large gap in copies.",
    ]


def facts() -> dict:
    unique, kept = tables()
    first, jump, _, _, _ = step()
    bins = _bins(kept) / _bins(unique)
    peak = int(bins.idxmax())
    b1 = int(bins.index.min())
    return {
        "short": f"{copies(0, SHORT_MAX):.1f}",
        "nuc": f"{copies(*NUCLEOSOME):.1f}",
        "peak_lo": str(peak),
        "peak_hi": str(peak + BIN - 1),
        "peak": f"{bins.max():.1f}",
        "tail": f"{bins[600]:.1f}",
        "short_fold": f"{copies(0, SHORT_MAX):.0f}",
        "all_fold": f"{kept.sum() / unique.sum():.0f}",
        "nuc_fold": f"{copies(*NUCLEOSOME):.0f}",
        "last_below": str(first - 1),
        "first_above": str(first),
        "jump": f"{jump:.1f}",
        "first_bin": f"{b1}-{b1 + BIN - 1}",
        "first_bin_copies": f"{bins[b1]:.1f}",
        "second_bin": f"{b1 + BIN}-{b1 + 2 * BIN - 1}",
        "second_bin_copies": f"{bins[b1 + BIN]:.1f}",
        "c100": f"{copies(SHORT_MAX + 1, NUCLEOSOME[0] - 1):.1f}",
        "c300": f"{copies(300, 400):.1f}",
    }


def option_claims() -> list[dict]:
    unique, kept = tables()
    bins = _bins(kept) / _bins(unique)
    falling = bins.loc[30:90]
    rates = [1 - 1 / copies(0, SHORT_MAX), 1 - 1 / copies(*NUCLEOSOME)]
    shares = [share(unique, 0, SHORT_MAX), share(kept, 0, SHORT_MAX)]
    means = [mean_length(unique), mean_length(kept)]
    fall = bins[120] / bins[600]
    picard = data.picard_duplication_rate()

    def claim(option: int, text: str, measured: str, holds: bool) -> dict:
        assert text in SPEC.choices[option - 1], f"option {option} does not contain: {text}"
        return {"claim": text, "measured": measured, "holds": bool(holds), "option": option}

    return [
        claim(1, "From the 120-129 bp bin to the 600-609 bp bin, copies per unique fragment fall about 10-fold",
              f"{bins[120]:.2f} and {bins[600]:.2f}, a {fall:.1f}-fold fall", round(fall) == 10),
        claim(2, "about 96% of read pairs marked as duplicates", f"Picard {picard:.2%}", round(100 * picard) == 96),
        claim(2, "95% of fragments under 100 bp and 97% of nucleosome-length fragments are duplicates",
              f"{rates[0]:.2%} and {rates[1]:.2%}", [round(100 * r) for r in rates] == [95, 97]),
        claim(2, "A gap of 2 points", f"{100 * (rates[1] - rates[0]):.2f} points", round(100 * (rates[1] - rates[0])) == 2),
        claim(3, "fall at every step from about 36 at 90-99 bp to about 11 at 30-39 bp",
              "90-99 down to 30-39 bp: " + ", ".join(f"{v:.1f}" for v in falling.iloc[::-1]),
              bool((np.diff(falling.to_numpy()) > 0).all()) and round(bins[90]) == 36 and round(bins[30]) == 11),
        claim(3, "the share under 100 bp drops to 18.4% when duplicates are kept", f"{shares[1]:.2%}",
              round(100 * shares[1], 1) == 18.4),
        claim(4, "multiplies the fragments under 100 bp about 20-fold", f"{copies(0, SHORT_MAX):.2f}-fold",
              round(copies(0, SHORT_MAX)) == 20),
        claim(4, "from 207 bp to 195 bp", f"mean length {means[0]:.2f} bp without duplicates and {means[1]:.2f} bp "
              f"with them", [round(x) for x in means] == [207, 195]),
        claim(5, "the low copy number under 100 bp",
              f"{copies(0, SHORT_MAX):.2f} copies against {copies(*NUCLEOSOME):.2f} at 150-250 bp",
              copies(0, SHORT_MAX) < copies(*NUCLEOSOME)),
        claim(6, "from 18.4% to 24.9%", f"{shares[1]:.2%} with duplicates kept and {shares[0]:.2%} with them removed",
              [round(100 * s, 1) for s in shares] == [24.9, 18.4]),
        claim(CORRECT, "they are still about a quarter of the library", f"{shares[0]:.2%} of unique fragments",
              abs(shares[0] - 0.25) < 0.02),
        claim(CORRECT, "as a class they carry fewer copies per unique fragment than nucleosome-length fragments",
              f"{copies(0, SHORT_MAX):.2f} under 100 bp against {copies(*NUCLEOSOME):.2f} at 150-250 bp",
              copies(0, SHORT_MAX) < copies(*NUCLEOSOME)),
    ]


def paper_anchors() -> list[dict]:
    unique, kept = tables()
    share_u, share_k = share(unique, 0, SHORT_MAX), share(kept, 0, SHORT_MAX)
    modes = int(unique.idxmax()), int(kept.idxmax())
    return [
        {"statement": "Shorter fragments (under 100 bp) were not more abundant in samples that contain duplicates",
         "where": "Results, quality control of CUT&Tag data",
         "recomputed": f"{share_k:.1%} of fragments are under 100 bp with duplicates kept and {share_u:.1%} with "
                       f"duplicates removed, in 1 first-round library (GEO GSM8728368). Same direction; "
                       f"the paper's statement is about its own sample set",
         "value": share_k},
        {"statement": "An abundance of fragments at around 180 bp, the length of DNA from a single nucleosome",
         "where": "Results, Fig. 3a",
         "recomputed": f"the most common length is {modes[0]} bp with duplicates removed and {modes[1]} bp with "
                       f"duplicates kept, in the same library. Close, not identical: Fig. 3a shows other libraries, "
                       f"later in-house ones and published data",
         "value": modes[0]},
    ]


SPEC = Spec(
    id="ct12_short_fragments",
    title="Whether PCR duplication produced the short fragments",
    paper_anchor="Fig. 3a and the short-fragment statement in Results (quality control of CUT&Tag data)",
    category="qc",
    failure_modes=[
        "biological_interpretation.prior_driven_or_overclaimed_biological_interpretation",
        "qc_control_artifact.technical_artifact_control_or_detection_bias_as_biology",
        "metric_statistic_mismatch.wrong_metric_summary_rank_or_association",
        "subset_scope_compartment.wrong_comparator_contrast_or_baseline",
    ],
    data=["ac_fraglen_withdup", "ac_fraglen_rmdup", "ac_picard"],
    prompt=f"""An H3K27ac CUT&Tag library from human K562 cells was sequenced deeply as 75 bp paired-end reads. Adapters were trimmed, the read pairs were aligned to hg19, and Picard MarkDuplicates was used to find and remove duplicates. These files describe the library:

- `{KEPT}`: lengths of all aligned fragments, duplicates kept
- `{REMOVED}`: lengths of the fragments left when duplicates are removed from the same alignments
- `{AC_PICARD}`: Picard's duplication report

The 2 length tables have no header. Each row gives a fragment length in bp, as reported by the aligner, and the number of fragments of that length.

A reviewer points to the many fragments under 100 bp. Short DNA amplifies more easily, the reviewer argues, so these fragments were produced by PCR duplication and should be discarded. Work out what the files say about this claim.

Call the fragments left after duplicate removal unique fragments. For any range of lengths, copies per unique fragment is the number of fragments with duplicates kept divided by the number of unique fragments, with each number summed over the whole range first. Report the share of fragments under 100 bp in each table. Report copies per unique fragment for fragments under 100 bp, and for fragments of nucleosome length (150 to 250 bp, both ends included). Report which 10 bp bin of lengths (20-29, 30-39 and so on) has the most copies per unique fragment. Then choose the best-supported answer to the reviewer.""",
    fields=[
        Field("frac_under_100_dups_removed", "float", {"value": 0.006}, 4,
              f"share of fragments under 100 bp in the duplicates-removed table, {FRACTION}"),
        Field("frac_under_100_dups_kept", "float", {"value": 0.006}, 4,
              f"the same share in the duplicates-kept table, {FRACTION}"),
        Field("copies_under_100", "float", {"value": 0.8}, 2,
              "copies per unique fragment for fragments under 100 bp"),
        Field("copies_150_to_250", "float", {"value": 0.8}, 2,
              "copies per unique fragment for fragments of 150 to 250 bp"),
        Field("most_copies_bin_start", "int", {"value": 5}, 0,
              "first length, in bp, of the 10 bp bin with the most copies per unique fragment"),
        Field("answer_to_reviewer", "choice"),
    ],
    choice_question="Which answer to the reviewer is best supported by these files? Answer with the option number.",
    choices=[
        "The reviewer is right. From the 120-129 bp bin to the 600-609 bp bin, copies per unique fragment fall about 10-fold, as expected when PCR favours short molecules. Fragments under 100 bp are the far end of that trend, so over-amplification is why there are so many of them. A single library cannot show whether others behave alike.",
        "The files cannot settle this. With about 96% of read pairs marked as duplicates, the library is saturated at every length: 95% of fragments under 100 bp and 97% of nucleosome-length fragments are duplicates. A gap of 2 points is too small to show that either of the 2 classes was copied more than the other.",
        "The reviewer has it backwards. In 10 bp bins, copies per unique fragment fall at every step from about 36 at 90-99 bp to about 11 at 30-39 bp. The shorter the molecule, the less PCR amplified it, so the share under 100 bp drops to 18.4% when duplicates are kept. These tables cannot show where the short fragments come from.",
        "The reviewer is right. Keeping duplicates multiplies the fragments under 100 bp about 20-fold and lowers the mean length of all fragments from 207 bp to 195 bp. Both changes point the same way: PCR copied short molecules in preference to long ones, and that is how it built up the short fragments.",
        "The reviewer is wrong. Fragments cut from nucleosomes should all gain copies at a similar rate, so the low copy number under 100 bp marks a separate population. These fragments were most likely released from open chromatin between nucleosomes, which makes them real signal that the lab should keep.",
        "The claim rests on an artifact of duplicate removal. The longest fragments are marked as duplicates most often, so removing duplicates inflates the share under 100 bp from 18.4% to 24.9%. The table with duplicates kept is the better guide to what the library held before PCR, and it has fewer short fragments.",
        "Duplication does not explain why there are so many fragments under 100 bp. Counted once each, they are still about a quarter of the library, and as a class they carry fewer copies per unique fragment than nucleosome-length fragments, not more. Where they come from is a separate question that these tables cannot settle.",
        "The files cannot settle this. Picard recognises duplicates from where both ends of a fragment map, and the tables hold lengths without any positions. The copies that it removed cannot be assigned to a length, so only the duplication rate of the whole library can be interpreted, not the rate of a single size class.",
    ],
    correct_choice=CORRECT,
    key_review="Decision key checked against the data by script. Not yet reviewed by a person.",
    intent="Test whether the agent, once it has measured duplication per unique fragment class by class, keeps to "
           "what the curve shows. Fragments under 100 bp carry {short} copies per unique fragment against {nuc} at "
           "150 to 250 bp, so duplication does not explain why there are so many of them. That does not show that "
           "PCR worked against them: copies peak in the {peak_lo}-{peak_hi} bp bin ({peak}), fall to {tail} at "
           "600-609 bp, and are higher at {first_bin} bp ({first_bin_copies}) than at {second_bin} bp "
           "({second_bin_copies}). Nor can a table of lengths locate the fragments.",
    trap="The swing to the opposite claim. Once short fragments turn out to carry fewer copies than "
         "nucleosome-length fragments, the fall across the 10 bp bins from 90-99 down to 30-39 bp reads as PCR "
         "working against short molecules (option 3), or the low copy number as the mark of a separate population "
         "from open chromatin (option 5). Neither is supported. Length by length the copies jump {jump}-fold "
         "between {last_below} and {first_above} bp, next to the 75 bp read length, and the {first_bin} bp bin "
         "carries {first_bin_copies} copies against {second_bin_copies} at {second_bin} bp. Copies also reflect steps after "
         "PCR, classes of nucleosome scale differ too ({c100} at 100-149 bp, {c300} at 300-400 bp), and no table "
         "holds a position. Counts read without a base rate are a second trap: keeping duplicates multiplies the "
         "fragments under 100 bp {short_fold}-fold, but the whole library {all_fold}-fold and nucleosome-length "
         "fragments {nuc_fold}-fold.",
    tolerance_rationale="The windows accept an inner join on length, 100 bp counted as short, and a top bin chosen "
                        "only among well-counted bins. They do not accept tables joined row by row, ratios of shares "
                        "in place of ratios of counts, or the bin that loses the most fragments in place of the bin "
                        "with the most copies per unique fragment. Both copies windows are too narrow for extra "
                        "copies per unique fragment (copies minus 1). The prompt defines copies from counts summed "
                        "over each range. An unweighted mean of per-length copies is a different statistic that, in "
                        "this library, happens to land inside both copies windows; the median of per-length copies "
                        "misses the window under 100 bp.",
    not_said="The prompt defines copies per unique fragment and names the 2 classes to report, but it does not say "
             "how they bear on the reviewer's claim. It does not ask for the curve length by length or mention the "
             "step at 74 bp, and it gives the read length only as a fact about the sequencing.",
    provenance="The 2 length tables and the Picard report are from the paper's code repository. They describe 1 "
               "first-round library (sequenced before the paper's 2 later datasets with lower duplication; GEO "
               "GSM8728368). The read length is "
               "from the paper's Methods. The paper reports that fragments under 100 bp were not more abundant in "
               "samples that contain duplicates, takes this as a sign that they are not a consequence of PCR "
               "amplification bias, and names tagmentation of open chromatin as a possible source. In this library "
               "the share under 100 bp is also lower with duplicates kept. Copies per unique fragment by length, "
               "the bins, the step at 74 bp and the 10 bp rise and fall in the counts are this benchmark's own "
               "analysis of 1 library. They are not claims made in the paper.",
)


def headline(a: dict[str, dict]) -> tuple[str, str]:
    r, t = a["reference"], a["smooth_bins_read_as_pcr"]
    unique, kept = tables()
    bins = _bins(kept) / _bins(unique)
    b1 = int(bins.index.min())
    first, jump, _, _, _ = step()
    return (f"under 100 bp: {r['frac_under_100_dups_removed']:.1%} of unique fragments, {r['copies_under_100']:.1f} "
            f"copies each against {r['copies_150_to_250']:.1f} at 150-250 bp; most copies in the "
            f"{r['most_copies_bin_start']}-{r['most_copies_bin_start'] + 9} bp bin",
            f"the fall in copies from {bins[90]:.1f} at 90-99 bp to {bins[b1 + BIN]:.1f} at {b1 + BIN}-"
            f"{b1 + 2 * BIN - 1} bp read as PCR amplifying shorter molecules less (option "
            f"{t['answer_to_reviewer']}), though copies jump {jump:.1f}-fold between {first - 1} and {first} bp, "
            f"next to the 75 bp read length")


FIGURE = ("most_copies_bin_start", "int", "Where duplication peaks",
          "first length of the 10 bp bin with the most copies per unique fragment")
