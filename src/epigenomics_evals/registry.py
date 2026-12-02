"""Every task in one place: the first 6 and the modules in `extra`.

The build, the tests and the documents read tasks through this module, so a
task is listed, graded and documented the same way wherever it is defined.
"""
from __future__ import annotations

from types import ModuleType

from . import checks, extra, specs, tasks
from .specs import Spec
from .tasks import Control

EXTRA: dict[str, ModuleType] = {name: extra.load(name) for name in extra.MODULES}
SPECS: dict[str, Spec] = {**specs.SPECS, **{name: m.SPEC for name, m in EXTRA.items()}}


def controls(task_id: str) -> list[Control]:
    if task_id not in EXTRA:
        return tasks.controls(task_id)
    out = EXTRA[task_id].controls()
    for c in out:
        c.task_id = task_id
    return out


def _optional(task_id: str, name: str, default):
    fn = getattr(EXTRA[task_id], name, None)
    return fn() if fn else default


def facts(task_id: str) -> dict:
    return _optional(task_id, "facts", {}) if task_id in EXTRA else checks.facts(task_id)


def key_checks(task_id: str) -> list[str]:
    return _optional(task_id, "key_checks", []) if task_id in EXTRA else checks.key_checks(task_id)


def option_claims() -> list[dict]:
    out = list(checks.option_claims())
    for task_id in EXTRA:
        out += [{"task": task_id, **claim} for claim in _optional(task_id, "option_claims", [])]
    return out


def paper_anchors() -> list[dict]:
    out = list(checks.paper_anchors())
    for task_id in EXTRA:
        out += _optional(task_id, "paper_anchors", [])
    return out


def data_summary(task_id: str) -> str | None:
    return getattr(EXTRA[task_id], "DATA_SUMMARY", None) if task_id in EXTRA else None
