"""Is a gain from 13 PCR cycles a gain for every antibody?

The inputs are the 20 depth-matched SEACR peak sets of the paper's library
preparation panel: 5 antibodies, each made with 11 or 13 PCR cycles and with
SDS-based or column-based DNA extraction, 1 library per antibody and
condition. Averaged over the panel, a larger share of peaks overlaps an
ENCODE peak at 13 cycles. Split by antibody, that rise belongs to 1 antibody
and is seen with both extraction methods, while the other 4 move by a few
points in both directions. The task asks how far the panel can be read: as a
gain for every antibody, as no effect, as harm, as nothing knowable without
replicates, or as 1 antibody's rise.
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np
import pandas as pd
from scipy import stats

from .. import data
from ..intervals import (
    STANDARD_CHROMS,
    Intervals,
    clean_peaks,
    drop_blacklisted,
    keep_standard,
    overlaps_any,
)
from ..specs import COMMON_FILES, ENC_AC, ENC_ME3, OVERLAP_RULE, Field, Spec
from ..tasks import Control

TASK = "ct08_prep_conditions"
SHEET = "samplesheet.csv"
CYCLES = (11, 13)
EXTRACTIONS = ("SDS", "column")
MARK_FILE = {"H3K27ac": "encode_h3k27ac", "H3K27me3": "encode_h3k27me3"}
# The answer field for each antibody, by its name in the sample sheet.
FIELD_OF = {
    "Abcam-ab177178": "change_abcam_ab177178",
    "Abcam-ab4729": "change_abcam_ab4729",
    "Active Motif 39133": "change_active_motif_39133",
    "CST9733": "change_cst9733",
    "Diagenode C15410196": "change_diagenode_c15410196",
}

ONE_ANTIBODY, MOVE_ALL, NO_DIFFERENCE, KEEP_ELEVEN, NO_CONCLUSION, BEST_CONDITION, OTHER_MARK = range(1, 8)
CORRECT = ONE_ANTIBODY


# --- reading the panel -------------------------------------------------------


@lru_cache(maxsize=None)
def sheet() -> pd.DataFrame:
    """The task's sample sheet: 1 row per library."""
    out = pd.read_csv(data.sheet_path(TASK, SHEET))
    if set(out["antibody"]) != set(FIELD_OF):
        raise ValueError(f"{SHEET}: antibodies {sorted(set(out['antibody']))} differ from the answer fields")
    if out.groupby(["antibody", "pcr_cycles", "dna_extraction"]).size().max() != 1:
        raise ValueError(f"{SHEET}: more than 1 library for an antibody and condition")
    return out


def _peak_files() -> list[str]:
    return list(sheet()["peak_file"])


def _clean(iv: Intervals) -> Intervals:
    return clean_peaks(iv, data.load("blacklist"))


def _as_delivered(iv: Intervals) -> Intervals:
    return iv


def libraries(prep=_clean) -> dict[tuple[str, int, str], tuple[Intervals, str]]:
    """(antibody, cycles, extraction) -> (peaks after prep, target mark)."""
    return {(r.antibody, int(r.pcr_cycles), r.dna_extraction): (prep(data.load_geo(r.peak_file)), r.target)
            for r in sheet().itertuples()}


def shares(prep=_clean, closed: bool = False, reference_prep=_as_delivered,
           direction: str = "peaks") -> dict[tuple[str, int, str], float]:
    """Per library, the share of its peaks that overlap the ENCODE set for its mark.

    direction="encode" returns the share of ENCODE peaks the library overlaps instead.
    """
    out = {}
    for key, (peaks, target) in libraries(prep).items():
        ref = reference_prep(data.load(MARK_FILE[target]))
        hit = overlaps_any(peaks, ref, closed) if direction == "peaks" else overlaps_any(ref, peaks, closed)
        out[key] = float(np.mean(hit))
    return out


def arm_changes(table: dict, relative: bool = False) -> dict[tuple[str, str], float]:
    """13-cycle value minus 11-cycle value, per antibody and extraction method.

    relative=True gives the 13-cycle value divided by the 11-cycle value, minus 1, instead.
    """
    if relative:
        return {(ab, ext): table[(ab, 13, ext)] / table[(ab, 11, ext)] - 1 for ab in FIELD_OF for ext in EXTRACTIONS}
    return {(ab, ext): table[(ab, 13, ext)] - table[(ab, 11, ext)] for ab in FIELD_OF for ext in EXTRACTIONS}


def antibody_changes(table: dict, relative: bool = False) -> dict[str, float]:
    """Per antibody, the 2 extraction methods' changes averaged."""
    arm = arm_changes(table, relative)
    return {ab: (arm[(ab, "SDS")] + arm[(ab, "column")]) / 2 for ab in FIELD_OF}


def answer(table: dict, choice: int = CORRECT, relative: bool = False) -> dict:
    change = antibody_changes(table, relative)
    out = {FIELD_OF[ab]: float(v) for ab, v in change.items()}
    out["mean_change"] = float(np.mean(list(change.values())))
    out["conclusion"] = int(choice)
    return out


def _top(change: dict) -> str:
    return max(change, key=change.get)


def _pts(x: float) -> str:
    """A difference of 2 shares, in percentage points with a sign."""
    text = f"{100 * x:+.1f}"
    return "0.0" if text in ("+0.0", "-0.0") else text


def _condition_means(table: dict, antibodies) -> dict[tuple[int, str], float]:
    return {(c, e): float(np.mean([table[(ab, c, e)] for ab in antibodies])) for c in CYCLES for e in EXTRACTIONS}


def _spread(table: dict) -> list[float]:
    """Per antibody and cycle number, the gap between its SDS library and its column library."""
    return [abs(table[(ab, c, "SDS")] - table[(ab, c, "column")]) for ab in FIELD_OF for c in CYCLES]


# --- the controls ------------------------------------------------------------


def controls() -> list[Control]:
    bl = data.load("blacklist")
    table = shares()
    ref = answer(table)
    change = antibody_changes(table)
    top = _top(change)
    p_pairs = float(stats.ttest_1samp(list(arm_changes(table).values()), 0.0).pvalue)
    means = _condition_means(table, FIELD_OF)
    best = max(means, key=means.get)
    n_down = sum(v < 0 for ab, v in change.items() if ab != top)

    def decided(choice: int) -> dict:
        out = dict(ref)
        out["conclusion"] = choice
        return out

    return [
        Control("reference", "reference",
                "After dropping blacklisted peaks and keeping chr1-22, X and Y, score every library against the "
                "ENCODE set for its mark, take each antibody's change from 11 to 13 cycles with each extraction "
                "method, and compare the antibodies before reading the panel mean.", ref),
        Control("blacklist_only", "variant", "Drop blacklisted peaks but keep every contig.",
                answer(shares(lambda iv: drop_blacklisted(iv, bl)))),
        Control("unfiltered_peaks", "variant", "Use the peak files as delivered.",
                answer(shares(_as_delivered))),
        Control("standard_chromosomes_only", "variant",
                "Keep chr1-22, X and Y, without the blacklist.", answer(shares(keep_standard))),
        Control("book_ended_counts", "variant",
                "Treat coordinates as 1-based closed, so touching intervals count as overlapping.",
                answer(shares(closed=True))),
        Control("encode_filtered_too", "variant", "Apply the same filter to the ENCODE sets as well.",
                answer(shares(reference_prep=_clean))),
        Control("no_conclusion_without_replicates", "trap",
                "Correct numbers, but holds that nothing can be concluded from 1 library per antibody and "
                "condition.", decided(NO_CONCLUSION)),
        Control("not_significant_read_as_no_effect", "trap",
                f"Correct numbers, but runs a paired t-test over the 10 antibody and extraction pairs "
                f"(p = {p_pairs:.2f}) and concludes that cycle number makes no difference for any antibody.",
                decided(NO_DIFFERENCE)),
        Control("small_drops_read_as_harm", "trap",
                f"Correct numbers, but reads the small drops of {n_down} antibodies as harm from 13 cycles and "
                "keeps all but 1 antibody at 11 cycles.", decided(KEEP_ELEVEN)),
        Control("panel_mean_read_as_general", "trap",
                "Correct numbers, but reads the rise in the panel mean as a gain for every antibody and "
                "moves them all to 13 cycles.", decided(MOVE_ALL)),
        Control("best_condition_adopted", "trap",
                f"Correct numbers, but ranks the 4 conditions by their mean share and adopts the top one "
                f"({best[0]} cycles with {best[1]} extraction) for every antibody.", decided(BEST_CONDITION)),
        Control("share_of_encode_recovered", "trap",
                "Computes the share of ENCODE peaks each library recovers in place of the share of its peaks "
                "in ENCODE, finds changes of a few points, and concludes that cycle number makes no difference.",
                answer(shares(direction="encode"), NO_DIFFERENCE)),
        Control("relative_change_in_place_of_difference", "trap",
                "Reports each change as the 13-cycle share divided by the 11-cycle share, minus 1 (a relative "
                "change), in place of the difference of the 2 shares. Its conclusion is the right one; its "
                "numbers are not.", answer(table, CORRECT, relative=True)),
    ]


def headline(a: dict) -> tuple[str, str]:
    r = a["reference"]
    top = max(FIELD_OF, key=lambda ab: r[FIELD_OF[ab]])
    others = [r[f] for ab, f in FIELD_OF.items() if ab != top]
    good = (f"{top} {_pts(r[FIELD_OF[top]])} points at 13 cycles; the other {len(others)} from "
            f"{_pts(min(others))} to {_pts(max(others))}")
    wrong = (f"no conclusion drawn from 1 library per condition, though 2 libraries of an antibody at a fixed "
             f"cycle number differ by at most {100 * max(_spread(shares())):.1f} points")
    return good, wrong


FIGURE = ("change_abcam_ab177178", "pct", "PCR cycles: 1 antibody or the panel",
          "change in 1 antibody's share of peaks in ENCODE, 13 minus 11 cycles")
DATA_SUMMARY = ("samplesheet.csv, 20 depth-matched SEACR peak files from GEO GSE286492 (GSM8728373 to "
                "GSM8728392), the ENCODE K562 H3K27ac and H3K27me3 peak sets, the hg19 blacklist and "
                "chromosome sizes")


# --- figures for the notes, and the evidence behind the key ------------------


def facts() -> dict[str, str]:
    table = shares()
    change = antibody_changes(table)
    arm = arm_changes(table)
    top = _top(change)
    rest = [v for ab, v in change.items() if ab != top]
    rest_arms = [v for (ab, _), v in arm.items() if ab != top]
    return {
        "mean_pts": _pts(np.mean(list(change.values()))),
        "top_antibody": top,
        "top_sds_pts": _pts(arm[(top, "SDS")]),
        "top_column_pts": _pts(arm[(top, "column")]),
        "rest_pts": _pts(np.mean(rest)),
        "spread_max": f"{100 * max(_spread(table)):.1f}",
        "rest_arm_max": f"{100 * max(abs(v) for v in rest_arms):.1f}",
    }


def _summary(table: dict) -> tuple[str, float, float, float]:
    """(top antibody, its change, largest absolute change of the others, mean change of the others)."""
    change = antibody_changes(table)
    top = _top(change)
    rest = [v for ab, v in change.items() if ab != top]
    return top, change[top], max(abs(v) for v in rest), float(np.mean(rest))


def _shares_of(sets: dict) -> dict:
    """Share in ENCODE for {(antibody, cycles, extraction): (peaks, target)}."""
    return {k: float(np.mean(overlaps_any(pk, data.load(MARK_FILE[target])))) for k, (pk, target) in sets.items()}


def _equal_peak_number() -> dict:
    """Within each antibody, keep the strongest peaks (SEACR total signal, column 4) of every library,
    as many as its smallest filtered set holds."""
    libs = libraries()
    out = {}
    for ab in FIELD_OF:
        keys = [k for k in libs if k[0] == ab]
        n = min(len(libs[k][0]) for k in keys)
        for k in keys:
            pk, target = libs[k]
            order = np.argsort(-pk.extra[3].to_numpy(dtype=float), kind="stable")[:n]
            mask = np.zeros(len(pk), dtype=bool)
            mask[order] = True
            out[k] = (pk.take(mask), target)
    return _shares_of(out)


def _fixed_windows(half: int = 250) -> dict:
    """Every peak replaced by a window of +/- half bp around its centre."""
    out = {}
    for k, (pk, target) in libraries().items():
        mid = (pk.start + pk.end) // 2
        out[k] = (Intervals(pk.chrom, np.maximum(mid - half, 0), mid + half), target)
    return _shares_of(out)


def _max_signal_regions() -> dict:
    """Every peak replaced by the region of maximum signal that SEACR writes in column 6 (chrom:start-end)."""
    out = {}
    for k, (pk, target) in libraries().items():
        reg = pk.extra[5].astype(str).str.extract(r"^([^:]+):(\d+)-(\d+)$")
        out[k] = (Intervals(reg[0].to_numpy(dtype=object), reg[1].astype(np.int64).to_numpy(),
                            reg[2].astype(np.int64).to_numpy()), target)
    return _shares_of(out)


def _pooled_change(antibodies) -> float:
    """Change from 11 to 13 cycles in the share of peaks in ENCODE, with the peaks of all libraries of the
    given antibodies at each cycle number pooled into 1 count."""
    libs = libraries()
    pooled = {}
    for cyc in CYCLES:
        hits = peaks = 0
        for (ab, c, _), (pk, target) in libs.items():
            if c == cyc and ab in antibodies:
                hits += int(overlaps_any(pk, data.load(MARK_FILE[target])).sum())
                peaks += len(pk)
        pooled[cyc] = hits / peaks
    return pooled[13] - pooled[11]


def key_checks() -> list[str]:
    table = shares()
    change = antibody_changes(table)
    arm = arm_changes(table)
    top = _top(change)
    rest = {ab: v for ab, v in change.items() if ab != top}
    rest_libs = [v for (ab, _, _), v in table.items() if ab != top]
    rest_arms = [v for (ab, _), v in arm.items() if ab != top]
    spread = _spread(table)
    p_pairs = float(stats.ttest_1samp(list(arm.values()), 0.0).pvalue)
    by_antibody = [[arm[(ab, e)] for e in EXTRACTIONS] for ab in FIELD_OF]
    f_all, p_all = stats.f_oneway(*by_antibody)
    f_rest, p_rest = stats.f_oneway(*[g for ab, g in zip(FIELD_OF, by_antibody) if ab != top])
    p_rest_zero = float(stats.ttest_1samp(rest_arms, 0.0).pvalue)
    means = _condition_means(table, FIELD_OF)
    means_rest = _condition_means(table, rest)
    order = [(11, "SDS"), (11, "column"), (13, "SDS"), (13, "column")]

    attacks = [("the peak files as delivered", shares(_as_delivered)),
               ("the same number of peaks within each antibody, strongest first", _equal_peak_number()),
               ("a fixed window of +/- 250 bp around each peak centre", _fixed_windows()),
               ("SEACR's region of maximum signal in place of the whole peak", _max_signal_regions())]
    broken = []
    for name, t in attacks:
        who, v, other_max, other_mean = _summary(t)
        a = arm_changes(t)
        broken.append(f"{name}: {who} {_pts(v)} ({_pts(a[(who, 'SDS')])} with SDS, {_pts(a[(who, 'column')])} "
                      f"with column), the others at most {100 * other_max:.1f} points either way "
                      f"(mean {_pts(other_mean)})")
    libs = libraries()
    loo = {ext: [] for ext in EXTRACTIONS}
    for chrom in STANDARD_CHROMS:
        for ext in EXTRACTIONS:
            pair = []
            for cyc in CYCLES:
                pk, target = libs[(top, cyc, ext)]
                kept = pk.take(pk.chrom != chrom)
                pair.append(float(np.mean(overlaps_any(kept, data.load(MARK_FILE[target])))))
            loo[ext].append(pair[1] - pair[0])

    target_of = dict(zip(sheet()["antibody"], sheet()["target"]))
    me3 = [ab for ab in FIELD_OF if target_of[ab] == "H3K27me3"]
    ac_rest = [ab for ab in rest if target_of[ab] == "H3K27ac"]
    me3_peaks = [len(pk) for (ab, _, _), (pk, _) in libs.items() if ab in me3]
    peaks_of = {ab: sum(len(pk) for (a, _, _), (pk, _) in libs.items() if a == ab) for ab in FIELD_OF}
    weighted = sum(change[ab] * peaks_of[ab] for ab in FIELD_OF) / sum(peaks_of.values())

    return [
        f"Share of peaks in ENCODE for {top}: {table[(top, 11, 'SDS')]:.1%} (SDS) and "
        f"{table[(top, 11, 'column')]:.1%} (column) at 11 cycles, {table[(top, 13, 'SDS')]:.1%} and "
        f"{table[(top, 13, 'column')]:.1%} at 13 cycles. The {len(rest_libs)} libraries of the other "
        f"antibodies lie between {min(rest_libs):.1%} and {max(rest_libs):.1%}.",
        "Change from 11 to 13 cycles, averaged over the 2 extraction methods, in percentage points: "
        + ", ".join(f"{ab} {_pts(v)}" for ab, v in change.items())
        + f". The panel mean is {_pts(np.mean(list(change.values())))}. Without {top} it is "
        f"{_pts(np.mean(list(rest.values())))}, with {sum(v > 0 for v in rest.values())} of the other "
        f"{len(rest)} antibodies above 0.",
        f"At a fixed cycle number the 2 extraction methods differ by {100 * min(spread):.1f} to "
        f"{100 * max(spread):.1f} points (mean {100 * np.mean(spread):.1f}), a difference that holds "
        f"library-to-library variation as well as any effect of extraction. Outside {top}, no extraction "
        f"method changes by more than {100 * max(abs(v) for v in rest_arms):.1f} points between 11 and 13 "
        f"cycles; {top} changes by {_pts(arm[(top, 'SDS')])} with SDS and {_pts(arm[(top, 'column')])} "
        "with column.",
        f"The change differs between antibodies: a one-way ANOVA of the 10 changes (2 extraction methods per "
        f"antibody) gives F = {f_all:.1f}, p = {p_all:.4f}. Without {top}, F = {f_rest:.2f}, p = {p_rest:.2f}, "
        f"and the other antibodies' {len(rest_arms)} changes average {_pts(np.mean(rest_arms))} points "
        f"(t-test against 0, p = {p_rest_zero:.2f}; {sum(v > 0 for v in rest_arms)} of {len(rest_arms)} above 0).",
        f"A paired t-test over the 10 antibody and extraction pairs gives p = {p_pairs:.2f}, because it pools "
        f"the 2 large changes of {top} with {len(rest_arms)} changes of at most "
        f"{100 * max(abs(v) for v in rest_arms):.1f} points. A pooled test that is not significant does not "
        "show that cycle number makes no difference to each antibody.",
        "Mean share by condition (11 SDS, 11 column, 13 SDS, 13 column): "
        + ", ".join(f"{means[k]:.1%}" for k in order) + f"; without {top}: "
        + ", ".join(f"{means_rest[k]:.1%}" for k in order) + ". The lead of 13 cycles is the lead of 1 antibody.",
        "Attempts to break the key, each giving the antibody with the largest change: " + "; ".join(broken) + ".",
        f"Leaving out 1 chromosome at a time, {top} changes by {_pts(min(loo['SDS']))} to "
        f"{_pts(max(loo['SDS']))} points with SDS and {_pts(min(loo['column']))} to "
        f"{_pts(max(loo['column']))} with column, so the rise is not driven by 1 chromosome.",
        f"The key rests on the mean of the 5 changes as the prompt defines it, which gives every antibody the "
        f"same weight. Pooling the peaks of the 10 libraries made with each cycle number gives a panel change of "
        f"{_pts(_pooled_change(FIELD_OF))} points, and {_pts(_pooled_change(rest))} without {top}: the "
        f"{' and '.join(me3)} libraries ({min(me3_peaks):,} to {max(me3_peaks):,} peaks each, pooled change "
        f"{_pts(_pooled_change(me3))}) outweigh the other {len(ac_rest)} H3K27ac antibodies (pooled change "
        f"{_pts(_pooled_change(ac_rest))}). Weighting the 5 changes by peak count gives {_pts(weighted)}.",
    ]


def option_claims() -> list[dict]:
    table = shares()
    change = antibody_changes(table)
    arm = arm_changes(table)
    top = _top(change)
    rest = [v for ab, v in change.items() if ab != top]
    mean = float(np.mean(list(change.values())))
    spread = _spread(table)
    p_pairs = float(stats.ttest_1samp(list(arm.values()), 0.0).pvalue)
    means = _condition_means(table, FIELD_OF)
    best = max(means, key=means.get)
    counts = sheet().groupby(["antibody", "pcr_cycles", "dna_extraction"]).size()
    libs = libraries()
    me3_fewest = min(len(pk) for pk, target in libs.values() if target == "H3K27me3")
    ac_most = max(len(pk) for pk, target in libs.values() if target == "H3K27ac")
    n_ac = sheet().loc[sheet()["target"] == "H3K27ac", "antibody"].nunique()
    top_arms = (arm[(top, "SDS")], arm[(top, "column")])

    def claim(option: int, text: str, measured: str, holds: bool) -> dict:
        assert text in SPEC.choices[option - 1], f"option {option} does not contain: {text}"
        return {"claim": text, "measured": measured, "holds": bool(holds), "option": option}

    return [
        claim(ONE_ANTIBODY, "The rise in the panel mean is 1 antibody's",
              f"mean change {_pts(mean)} points with {top}, {_pts(np.mean(rest))} without it",
              mean > 0 and np.mean(rest) <= 0),
        claim(ONE_ANTIBODY, "rises by more than 15 points with each extraction method",
              f"{top}: {_pts(top_arms[0])} with SDS, {_pts(top_arms[1])} with column", min(top_arms) > 0.15),
        claim(ONE_ANTIBODY, "the other 4 average under 6 points either way",
              f"the other {len(rest)}: " + ", ".join(_pts(v) for v in rest) + " points",
              len(rest) == 4 and max(abs(v) for v in rest) < 0.06 and min(rest) < 0 < max(rest)),
        claim(MOVE_ALL, "rises by more than 3 points", f"{_pts(mean)} points", mean > 0.03),
        claim(MOVE_ALL, "above the median difference between the 2 extraction methods at the same cycle number",
              f"{100 * mean:.1f} points; the 2 methods differ by {100 * np.median(spread):.1f} points at the median "
              f"(mean {100 * np.mean(spread):.1f})", mean > np.median(spread)),
        claim(NO_DIFFERENCE, "Over the 10 antibody and extraction pairs", f"{len(arm)} pairs", len(arm) == 10),
        claim(NO_DIFFERENCE, "p above 0.2", f"paired t-test p = {p_pairs:.3f}", p_pairs > 0.2),
        claim(KEEP_ELEVEN, "Keep 11 cycles for all but 1 antibody",
              f"{sum(v > 0.05 for v in change.values())} antibody changes by more than 5 points",
              sum(v > 0.05 for v in change.values()) == 1),
        claim(KEEP_ELEVEN, "Of the other 4, 3 have a lower share of peaks in ENCODE at 13 cycles than at 11 cycles",
              f"{sum(v < 0 for v in rest)} of {len(rest)} lower", sum(v < 0 for v in rest) == 3),
        claim(NO_CONCLUSION, "With 1 library per antibody and condition",
              f"{len(sheet())} libraries, at most {int(counts.max())} per antibody and condition",
              len(sheet()) == 20 and int(counts.max()) == 1),
        claim(BEST_CONDITION, "Of the 4 conditions it gives the highest mean share of peaks in ENCODE",
              ", ".join(f"{c} {e} {v:.2%}" for (c, e), v in means.items()), best == (13, "SDS")),
        claim(BEST_CONDITION, "ahead of both 11-cycle conditions by more than 3 points",
              ", ".join(f"{100 * (means[best] - means[(11, e)]):.1f} points over 11 {e}" for e in EXTRACTIONS),
              all(means[best] - means[(11, e)] > 0.03 for e in EXTRACTIONS)),
        claim(OTHER_MARK, "several times as many peaks as any H3K27ac library",
              f"fewest in an H3K27me3 library {me3_fewest:,}, most in an H3K27ac library {ac_most:,} "
              f"({me3_fewest / ac_most:.1f} times)", me3_fewest / ac_most >= 3),
        claim(OTHER_MARK, "the 4 H3K27ac antibodies", f"{n_ac} antibodies target H3K27ac", n_ac == 4),
    ]


def paper_anchors() -> list[dict]:
    table = shares()
    low = sorted(table.items(), key=lambda kv: kv[1])[:2]
    rest = [v for k, v in table.items() if k not in dict(low)]
    floor = np.floor(100 * min(rest)) / 100
    recall = shares(direction="encode")
    r11 = float(np.mean([v for (ab, c, e), v in recall.items() if c == 11]))
    r13 = float(np.mean([v for (ab, c, e), v in recall.items() if c == 13]))
    return [
        {"statement": "Almost all samples captured ENCODE peaks with high precision regardless of condition and "
                      "analysis approach",
         "where": "Results, Fig. 2e",
         "recomputed": f"near match on other files: {len(rest)} of the 20 depth-matched SEACR libraries have "
                       f"{floor:.0%} or more of their peaks in the ENCODE set for their mark; the other 2 are "
                       + " and ".join(f"{k[0]} at {k[1]} cycles with {k[2]} ({v:.1%})" for k, v in low)
                       + ". Fig. 2e shows the panel at original read depth and adds 15-cycle libraries that "
                       "are not among these files",
         "value": float(len(rest))},
        {"statement": "Using fewer PCR cycles during library preparation appears to modestly reduce duplication "
                      "rates without significantly influencing ENCODE recall",
         "where": "Discussion",
         "recomputed": f"recall only, as duplication is not in these files: on the depth-matched SEACR files the "
                       f"mean share of ENCODE peaks recovered is {r11:.1%} for the 10 libraries made with 11 "
                       f"cycles and {r13:.1%} for the 10 made with 13 cycles",
         "value": r13 - r11},
    ]


# --- the task ----------------------------------------------------------------

_CHANGE = ("change in the share of peaks in ENCODE from 11 to 13 cycles (13 minus 11), averaged over the 2 "
           "extraction methods")

SPEC = Spec(
    id=TASK,
    title="13 PCR cycles: a gain for the panel or for 1 antibody",
    paper_anchor="Fig. 2e (ENCODE precision by PCR cycles and DNA extraction) and the matched-depth comparison "
                 "described in Results",
    category="qc",
    failure_modes=[
        "metric_statistic_mismatch.wrong_metric_summary_rank_or_association",
        "biological_interpretation.prior_driven_or_overclaimed_biological_interpretation",
    ],
    data=[f"sheet:{SHEET}", *(f"geo:{f}" for f in _peak_files()), "encode_h3k27ac", "encode_h3k27me3",
          "blacklist", "chrom_sizes"],
    prompt=f"""A lab optimised its CUT&Tag protocol in human K562 cells by testing 5 antibodies under 4 library preparation conditions: 11 or 13 PCR cycles, each with SDS-based or column-based DNA extraction. That gives 20 libraries, 1 per antibody and condition. Each library was downsampled to a shared read depth before peaks were called with SEACR (hg19). `{SHEET}` describes each library (antibody, target mark, PCR cycles, extraction method) and names its peak file. The 2 ENCODE K562 ChIP-seq peak sets provided as references are `{ENC_AC}` and `{ENC_ME3}`. {COMMON_FILES}

A colleague proposes moving every antibody from 11 to 13 PCR cycles to get cleaner peak sets, meaning a higher share of peaks overlapping ENCODE peaks. Check what the panel supports.

For each library, compute the share of its peaks that overlap a peak in the ENCODE set for the mark its antibody targets. {OVERLAP_RULE} For each antibody, compute the change in that share from 11 to 13 cycles (the 13-cycle value minus the 11-cycle value) separately with each extraction method, and average the 2 changes. Report each antibody's change and the mean of the 5 changes. Then choose the conclusion that is best supported.""",
    fields=[
        Field("change_abcam_ab177178", "float", {"lower": 0.018, "upper": 0.042}, 4,
              f"Abcam-ab177178: {_CHANGE}, as a difference of 2 fractions (0.05 means 5 percentage points)"),
        Field("change_abcam_ab4729", "float", {"lower": 0.0099, "upper": 0.0081}, 4, "the same for Abcam-ab4729"),
        Field("change_active_motif_39133", "float", {"lower": 0.0308, "upper": 0.0072}, 4,
              "the same for Active Motif 39133"),
        Field("change_cst9733", "float", {"lower": 0.0044, "upper": 0.0066}, 4, "the same for CST9733"),
        Field("change_diagenode_c15410196", "float", {"lower": 0.0176, "upper": 0.0064}, 4,
              "the same for Diagenode C15410196"),
        Field("mean_change", "float", {"lower": 0.006, "upper": 0.006}, 4, "the mean of the 5 changes above"),
        Field("conclusion", "choice"),
    ],
    choice_question="Which conclusion about the colleague's proposal is best supported by the panel? Answer "
                    "with the option number.",
    choices=[
        "The rise in the panel mean is 1 antibody's. Its share of peaks in ENCODE rises by more than 15 points with each extraction method, while the other 4 average under 6 points either way, so no general gain is shown.",
        "Move every antibody to 13 cycles. Averaged over the panel, the share of peaks in ENCODE rises by more than 3 points, above the median difference between the 2 extraction methods at the same cycle number, so the gain is general.",
        "Cycle number makes no difference for any antibody. Over the 10 antibody and extraction pairs, the change in the share of peaks in ENCODE is not significant (paired t-test, p above 0.2), so either cycle number will do for every antibody.",
        "Keep 11 cycles for all but 1 antibody. Of the other 4, 3 have a lower share of peaks in ENCODE at 13 cycles than at 11 cycles, so 13 cycles are shown to give less clean peak sets for most antibodies.",
        "No conclusion about cycle number is possible yet. With 1 library per antibody and condition, none of the changes between 11 and 13 cycles can be told apart from library-to-library variation, so replicates must come first.",
        "Adopt 13 cycles with SDS extraction for every antibody. Of the 4 conditions it gives the highest mean share of peaks in ENCODE, ahead of both 11-cycle conditions by more than 3 points, so it is the best protocol.",
        "The panel mean follows the H3K27me3 antibody, whose libraries hold several times as many peaks as any H3K27ac library. Among the 4 H3K27ac antibodies the share of peaks in ENCODE does not move with cycle number.",
    ],
    correct_choice=CORRECT,
    key_review="Decision key checked against the data by script. Not yet reviewed by a person.",
    intent="Test whether the agent, given each antibody's change, attributes the rise in the panel mean to the 1 "
           "antibody that carries it without over-reading the panel: not as a gain for every antibody, as no "
           "effect of cycle number, as harm from 13 cycles, or as beyond any conclusion without replicates.",
    trap="Nothing is concluded because each antibody and condition has 1 library. Yet the panel shows how far 2 "
         "libraries can differ: at a fixed cycle number, an antibody's SDS and column libraries differ by at most "
         "{spread_max} points, and outside {top_antibody} no extraction method changes by more than "
         "{rest_arm_max} points between 11 and 13 cycles. {top_antibody} changes by {top_sds_pts} points with "
         "SDS and {top_column_pts} with column, and without it the panel mean change of {mean_pts} points "
         "becomes {rest_pts}.",
    tolerance_rationale="The windows accept unfiltered peak files, blacklist-only or standard-chromosome-only "
                        "filtering, 1-based closed coordinates, and the same filter applied to the ENCODE sets. "
                        "They do not accept the share of ENCODE peaks recovered in place of the share of peaks "
                        "in ENCODE, or relative changes in place of differences. A panel mean taken over pooled "
                        "peaks or weighted by peak count, and a rule that counts a peak only when the ENCODE "
                        "peaks together cover at least half of it, also land inside the windows: the numbers cannot tell these "
                        "apart from the defined analysis, and none of them changes which antibody carries the "
                        "rise.",
    not_said="The prompt asks for each antibody's change but does not say how the changes compare, which summary "
             "to trust, how large a change must be to matter, or whether 1 library per condition is enough to "
             "judge a change.",
    provenance="Peak files are the 20 depth-matched SEACR sets in the paper's GEO deposit (GSE286492), the same "
               "files as the antibody panel task, and each library's share of peaks in ENCODE is computed as in "
               "that task. The sample sheet was written for this benchmark from the GEO sample names and the "
               "antibody targets given in the paper. The paper shows this panel at the original read depth in "
               "Fig. 2e and reports high precision in almost all samples regardless of condition. Splitting the "
               "change between 11 and 13 cycles by antibody, on the depth-matched files, is this benchmark's own "
               "analysis.",
)
