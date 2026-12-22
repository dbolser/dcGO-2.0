"""The release index labels a cell by the stage flags its manifest records.

``scripts/build_domain2ontology.py`` used to call a cell ``paper-parity``
whenever ``propagate_annotations`` was true. A cell may carry that label only
if it ran the ``paper-model`` configuration (all three hierarchy stages), and
``baseline`` only if it ran ``overall-test`` (none of them).
"""

from __future__ import annotations

import importlib.util
import shlex
import sys
from pathlib import Path

import pytest

SCRIPT_PATH = (
    Path(__file__).resolve().parents[2] / "scripts" / "build_domain2ontology.py"
)


@pytest.fixture(scope="module")
def build():
    spec = importlib.util.spec_from_file_location(
        "build_domain2ontology_config", SCRIPT_PATH
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["build_domain2ontology_config"] = module
    spec.loader.exec_module(module)
    return module


def _params(propagate: bool, relative: bool, true_path: bool, **extra) -> dict:
    return {
        "propagate_annotations": propagate,
        "enable_relative_inference": relative,
        "enable_true_path": true_path,
        **extra,
    }


def test_all_three_stages_are_paper_parity(build) -> None:
    assert build.config_label(_params(True, True, True)) == "paper-parity"


def test_no_stage_is_baseline(build) -> None:
    assert build.config_label(_params(False, False, False)) == "baseline"


@pytest.mark.parametrize(
    "stages",
    [
        (True, False, False),  # what the old rule called paper-parity
        (True, False, True),
        (True, True, False),
        (False, True, True),
        (False, False, True),
        (False, True, False),
    ],
)
def test_any_other_mix_is_custom(build, stages: tuple[bool, bool, bool]) -> None:
    assert build.config_label(_params(*stages)) == "custom"


def test_the_ic_floor_is_not_part_of_the_label(build) -> None:
    assert build.config_label(_params(True, True, True, min_ic=1.0)) == (
        build.config_label(_params(True, True, True, min_ic=0.0))
    )
    assert build.config_label(_params(False, False, False, min_ic=1.0)) == "baseline"


def test_a_flag_an_older_manifest_does_not_record_was_not_on(build) -> None:
    assert build.config_label({"ontology": "go"}) == "baseline"
    assert build.config_label({"propagate_annotations": True}) == "custom"


def test_the_index_explains_the_labels(build, tmp_path: Path) -> None:
    build.write_index([], tmp_path, {"deadbeef"})
    index = (tmp_path / "INDEX.md").read_text(encoding="utf-8")
    assert "`overall-test`" in index
    assert "`paper-model`" in index


def test_the_index_names_the_production_directory_it_was_built_from(
    build, tmp_path: Path
) -> None:
    source = Path("results/production_2026-12-22")
    build.write_index([], tmp_path, {"deadbeef"}, source)
    index = (tmp_path / "INDEX.md").read_text(encoding="utf-8")
    assert "`results/production_2026-12-22/`" in index
    assert "`results/production/`" not in index
    output = shlex.quote(tmp_path.as_posix())
    assert (
        f"--production-dir=results/production_2026-12-22 --output-dir={output}`"
        in index
    )


def test_the_regenerate_command_quotes_a_directory_with_a_space(
    build, tmp_path: Path
) -> None:
    build.write_index([], tmp_path, set(), Path("my runs/production"))
    index = (tmp_path / "INDEX.md").read_text(encoding="utf-8")
    assert "--production-dir='my runs/production'" in index


def test_the_regenerate_command_keeps_a_directory_starting_with_a_hyphen(
    build, tmp_path: Path
) -> None:
    build.write_index([], tmp_path, set(), Path("-runs"))
    index = (tmp_path / "INDEX.md").read_text(encoding="utf-8")
    assert "--production-dir=-runs" in index
