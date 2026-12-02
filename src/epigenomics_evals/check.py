"""Check 1 task module from `extra` against every acceptance rule.

    python -m epigenomics_evals.check ct08_prep_conditions           # rules and a table
    python -m epigenomics_evals.check ct08_prep_conditions --prompt  # also print the prompt and notes

Reads the input data, writes nothing, and does not need the task to be listed
in extra.MODULES. The exit status is 0 only when every rule holds.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

from . import build, data, extra, grading, registry
from .specs import full_prompt

MIN_VARIANTS, MIN_TRAPS, MIN_CHOICES, EDGE = 2, 2, 5, 0.03


def problems(name: str) -> tuple[list[str], dict]:
    """Every broken rule, and what was computed along the way."""
    module = extra.load(name)
    registry.EXTRA.setdefault(name, module)
    spec = module.SPEC
    bad: list[str] = []

    def rule(ok: bool, message: str) -> None:
        if not ok:
            bad.append(message)

    missing = [p for p in data.input_paths(spec) if not p.exists()]
    rule(not missing, f"input files missing: {[str(p) for p in missing]}")
    if missing:
        return bad, {}

    controls = module.controls()
    names = [c.name for c in controls]
    kinds = [c.kind for c in controls]
    rule(len(set(names)) == len(names), "control names must be unique")
    rule(kinds.count("reference") == 1 and names[0] == "reference", "the first control must be the only reference")
    rule(kinds.count("variant") >= MIN_VARIANTS, f"needs at least {MIN_VARIANTS} variants")
    rule(kinds.count("trap") >= MIN_TRAPS, f"needs at least {MIN_TRAPS} traps")
    fields = [f.name for f in spec.fields]
    for c in controls:
        rule(set(c.answer) == set(fields), f"{c.name}: answer fields {sorted(c.answer)} differ from the spec")
        rule(all(isinstance(v, (int, float)) and v == v for v in c.answer.values()),
             f"{c.name}: every answer value must be a finite number")

    grader, graded = build.grade_controls(spec, controls)
    windows = grading.windows(grader)
    for g in graded:
        verdict = "pass" if g["own"]["passed"] else "fail"
        rule(g["own"]["passed"] == g["expect_pass"], f"{g['name']} ({g['kind']}): own grader says {verdict}")
        rule(g["latch"] is not None, "latch-eval-tools is not installed; install the [grade] extra")
        if g["latch"] is not None:
            rule(g["latch"]["passed"] == g["own"]["passed"], f"{g['name']}: the 2 graders disagree")
        if g["expect_pass"]:
            for field, (lo, hi) in windows.items():
                if hi > lo:
                    margin = min(g["answer"][field] - lo, hi - g["answer"][field]) / (hi - lo)
                    rule(margin >= EDGE, f"{g['name']}.{field} is within {EDGE:.0%} of the window edge ({margin:.1%})")

    choice = [f for f in spec.fields if f.kind == "choice"]
    rule(len(choice) <= 1, "at most 1 choice field")
    if choice:
        rule(len(spec.choices) >= MIN_CHOICES, f"needs at least {MIN_CHOICES} options")
        rule(spec.correct_choice is not None and 1 <= spec.correct_choice <= len(spec.choices),
             "correct_choice must point at an option")
        lengths = [len(c) for c in spec.choices]
        keyed = lengths[spec.correct_choice - 1]
        rule(min(lengths) < keyed < max(lengths), f"the keyed option stands out by length ({keyed} of {sorted(lengths)})")
        rule("Not yet reviewed by a person" in spec.key_review, "key_review must say the key awaits review by a person")
        rule(bool(registry.key_checks(name)), "a decision key needs key_checks() that back it")
    claims = [c for c in registry.option_claims() if c["task"] == name]
    for c in claims:
        rule(c["holds"], f"an answer option states something the data does not show: {c['claim']} ({c['measured']})")
        rule(any(c["claim"] in option for option in spec.choices), f"option_claims text is in no option: {c['claim']}")

    facts = registry.facts(name)
    rule(all(isinstance(v, str) and v for v in facts.values()), "facts() values must be non-empty strings")
    notes = build.notes(spec, graded, grader)
    rule("{" not in notes and "}" not in notes, "unfilled placeholder in the notes")
    rule(all(n in notes for n in names), "every control must be named in the notes")
    prompt = full_prompt(spec)
    for entry in spec.data:
        base = entry.split(":", 1)[1] if ":" in entry else (None if entry == "panel" else data.path(entry).name)
        if base and not entry.startswith("geo:"):
            rule(base in prompt, f"the prompt never names the input file {base}")
    rule(name not in prompt and spec.title not in prompt, "the prompt must not contain the task id or title")
    block = re.search(r"<EVAL_ANSWER>\s*(\{.*?\})\s*</EVAL_ANSWER>", prompt, re.S)
    rule(bool(block) and set(re.findall(r'"([a-z0-9_]+)":', block.group(1))) == set(fields),
         "the answer block and the graded fields differ")

    anchors = registry._optional(name, "paper_anchors", [])
    rule(all({"statement", "where", "recomputed", "value"} <= set(a) for a in anchors), "paper_anchors() keys")
    answers = {g["name"]: g["answer"] for g in graded}
    good, wrong = module.headline(answers)
    rule(bool(good) and bool(wrong), "headline() must return 2 non-empty strings")
    field, kind, title, caption = module.FIGURE
    rule(field in windows and windows[field][0] < windows[field][1], "FIGURE must name a numeric answer field")
    rule(kind in ("pct", "int", "num"), "FIGURE kind must be pct, int or num")
    rule(any(not g["expect_pass"] and not g["own"]["fields"][field]["ok"] for g in graded),
         f"no trap misses the window of the FIGURE field {field}")

    text = Path(module.__file__).read_text() + json.dumps([notes, prompt, good, wrong, title, caption], ensure_ascii=False)
    rule(all(ord(ch) < 128 for ch in text), "non-ASCII character")
    rule("cut" + "tag" not in text.lower(), "the name must not be spelled that way; write CUT&Tag")
    return bad, {"spec": spec, "grader": grader, "graded": graded, "notes": notes, "prompt": prompt,
                 "windows": windows, "headline": (good, wrong), "anchors": anchors}


def report(name: str, show_prompt: bool) -> int:
    bad, got = problems(name)
    if got:
        print(f"{name}: {got['spec'].title}\n")
        print("Accepted windows: " + "; ".join(f"{k} {build._fmt(lo)} to {build._fmt(hi)}" for k, (lo, hi) in got["windows"].items()))
        for g in got["graded"]:
            out = {k: build._fmt(d["value"]) for k, d in g["own"]["fields"].items() if not d["ok"]}
            verdict = "pass" if g["own"]["passed"] else "fail"
            print(f"  {g['kind']:9s} {g['name']:34s} {verdict}   outside: {out or '-'}")
            print(f"            {g['description']}")
            print("            " + ", ".join(f"{k}={build._fmt(v)}" for k, v in g["answer"].items()))
        print("\nHeadline: " + " | ".join(got["headline"]))
        for a in got["anchors"]:
            print(f"Anchor: {a['statement']} ({a['where']}) -> {a['recomputed']}")
        if show_prompt:
            print("\n===== PROMPT =====\n" + got["prompt"] + "\n\n===== NOTES =====\n" + got["notes"])
    print("\n" + ("ALL RULES HOLD" if not bad else f"{len(bad)} RULE(S) BROKEN:"))
    for b in bad:
        print("  - " + b)
    return 1 if bad else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("task")
    ap.add_argument("--prompt", action="store_true", help="also print the full prompt and notes")
    args = ap.parse_args()
    return report(args.task, args.prompt)


if __name__ == "__main__":
    sys.exit(main())
