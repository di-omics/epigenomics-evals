"""Each task module in `extra` follows its contract and holds every acceptance rule."""
from pathlib import Path

import pytest

from epigenomics_evals import check, data, extra, registry

PACKAGE = Path(extra.__file__).parent


def test_every_module_is_listed_once_and_exists():
    on_disk = {p.stem for p in PACKAGE.glob("ct*.py")}
    assert len(set(extra.MODULES)) == len(extra.MODULES)
    assert set(extra.MODULES) == on_disk, "a task module is missing from extra.MODULES, or listed without a file"


def test_new_tasks_come_after_the_first_six():
    assert list(registry.SPECS)[6:] == list(extra.MODULES)


@pytest.mark.parametrize("name", extra.MODULES)
def test_module_holds_every_rule(name):
    if not all(p.exists() for p in data.input_paths(registry.SPECS[name])):
        pytest.skip("input data not fetched")
    pytest.importorskip("latch_eval_tools.graders")
    broken, _ = check.problems(name)
    assert not broken, "\n".join(broken)
