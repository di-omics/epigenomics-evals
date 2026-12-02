"""Tasks added after the first 6, 1 module per task.

Each module in this package is 1 task and holds everything about it: the
prompt and answer fields, the reference, variant and trap analyses, the
evidence behind its key, and the figures quoted in its notes. The build, the
tests and the documents pick a task up from `MODULES` below.

A task module defines:

    SPEC              a specs.Spec. Its `data` list may name a logical file
                      (data.FILES or the module's own FILES), "geo:<file>" for a
                      peak file from the GEO deposit, or "sheet:<file>" for a
                      table kept next to the task's eval.json.
    controls()        a list of tasks.Control: exactly 1 reference, at least
                      2 variants and at least 2 traps. The reference and every
                      variant pass, every trap fails.
    headline(a)       (what the correct analysis finds, what the named wrong
                      analysis reports), from {control name: answer}.
    FIGURE            (answer field, "pct" | "int" | "num", title, caption) for
                      the task's row in the README figure.

and may define:

    FILES             {logical name: path under the data root} for inputs no
                      other task uses.
    DATA_SUMMARY      1 phrase for the data section of the notes, when listing
                      every file would be too long.
    facts()           {name: formatted string} for the {placeholders} in SPEC's
                      intent and trap sentences. No figure in them is typed by hand.
    key_checks()      sentences, each with computed numbers, that back the key.
    option_claims()   [{"claim", "measured", "holds"}]: every quantity stated in
                      an answer option, checked against the data.
    paper_anchors()   [{"statement", "where", "recomputed", "value"}]: statements
                      in the paper, recomputed here.

Check 1 task while writing it, without touching any file:

    python -m epigenomics_evals.check ct08_prep_conditions
"""
from __future__ import annotations

import importlib
from types import ModuleType

# The order here is the order in every table and figure.
MODULES: tuple[str, ...] = (
    "ct08_prep_conditions",
    "ct09_replicate_agreement",
    "ct10_broad_mark_recovery",
    "ct12_short_fragments",
    "ct14_other_mark_signal",
    "ct15_chromatin_states",
)


def load(name: str) -> ModuleType:
    """Import 1 task module and add its input files to the shared table."""
    from .. import data

    module = importlib.import_module(f"{__name__}.{name}")
    for logical, rel in getattr(module, "FILES", {}).items():
        if data.FILES.get(logical, rel) != rel:
            raise ValueError(f"{name}: the file name {logical!r} is already used for {data.FILES[logical]}")
        data.FILES[logical] = rel
    if module.SPEC.id != name:
        raise ValueError(f"{name}: SPEC.id is {module.SPEC.id!r}; it must equal the module name")
    return module
