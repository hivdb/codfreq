"""Compare the codon counts with those of the released version.

The expected results are described in ``tests/regression/generate.py``.
"""

import functools
import json
from pathlib import Path

import pytest

from .regression.common import READ_SETS, load_xz, run_sam
from .regression.crafted_cases import build_cases
from .regression.pipeline import PIPELINES, load_expected, missing_programs, run_pipeline

CRAFTED = build_cases()


@functools.cache
def expected_crafted() -> dict[str, list[str]]:
    return json.loads(load_xz('crafted.json.xz'))


@pytest.mark.parametrize('name', READ_SETS)
def test_read_sets(name: str, tmp_path: Path) -> None:
    profile, _ = READ_SETS[name]
    codfreq, untrans = run_sam(load_xz(f'{name}.sam.xz'), profile, str(tmp_path))
    assert codfreq.splitlines() == load_xz(f'{name}.codfreq.xz').splitlines()
    assert json.loads(untrans) == json.loads(load_xz(f'{name}.untrans.json.xz'))


@pytest.mark.parametrize('name', CRAFTED)
def test_crafted_cases(name: str, tmp_path: Path) -> None:
    case = CRAFTED[name]
    codfreq, untrans = run_sam(case.text, case.profile, str(tmp_path))
    expected_codfreq, expected_untrans = expected_crafted()[name]
    assert codfreq.splitlines() == expected_codfreq.splitlines()
    assert json.loads(untrans) == json.loads(expected_untrans)


def test_every_crafted_case_has_a_result() -> None:
    assert set(CRAFTED) == set(expected_crafted())


@pytest.mark.pipeline
@pytest.mark.parametrize('name', PIPELINES)
def test_pipeline(name: str, tmp_path: Path) -> None:
    if missing := missing_programs():
        pytest.skip(f'not installed: {", ".join(missing)}')
    assert run_pipeline(name, tmp_path).splitlines() == load_expected()[name].splitlines()
