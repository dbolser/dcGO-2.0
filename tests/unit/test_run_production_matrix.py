"""Production-matrix cells: reuse of finished cells, and what a name promises.

The matrix driver is resumable; a cell whose manifest records another command
(e.g. a changed ``--paperparity-flags``) must be neither silently kept nor
overwritten.

A cell's name suffix states the ``run_dcgo_human.py`` configuration it runs:
``baseline`` is ``overall-test``, ``paperparity`` is ``paper-model``, and
anything else is ``custom``. The suffix is derived from the cell's flags, so a
``paperparity`` cell can never be something other than the paper model.
"""

import importlib.util
import json
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.unit

_ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location(
    "run_production_matrix", _ROOT / "scripts" / "run_production_matrix.py"
)
matrix = importlib.util.module_from_spec(_spec)
sys.modules["run_production_matrix"] = matrix
_spec.loader.exec_module(matrix)

CELL = "go_allspecies_experimental_paperparity"


#: The supra-domain settings a run made today records by default.
SUPRA_DEFAULTS = {
    "supra_mode": "bag",
    "supra_source": "pfam",
    "supra_duplicates": "drop",
}


def _finish(root, command, parameters=SUPRA_DEFAULTS):
    """A finished cell's manifest: its command and the parameters it records."""
    (root / CELL).mkdir(parents=True)
    (root / CELL / "run_manifest_go.json").write_text(
        json.dumps(
            {"status": "completed", "command": command, "parameters": parameters}
        )
    )


def _command(root, flags):
    return [
        sys.executable,
        "run_dcgo_human.py",
        "--ontology",
        "go",
        "--species",
        "allspecies",
        "--evidence-filter",
        "experimental",
        *flags,
        "--num-cores",
        "8",
        "--output-dir",
        str(root / CELL),
        "--domain-key",
        "interpro",
    ]


@pytest.fixture
def no_runs(monkeypatch):
    calls = []
    monkeypatch.setattr(matrix.subprocess, "run", lambda *a, **k: calls.append(a))
    return calls


def test_a_cell_made_with_the_same_flags_is_skipped(tmp_path, no_runs):
    _finish(tmp_path, _command(tmp_path, matrix.PAPER_PARITY_FLAGS))
    argv = ["--output-root", str(tmp_path), "--only", CELL, "--num-cores", "2"]
    assert matrix.main(argv) == 0
    assert no_runs == []


def test_an_interrupted_cell_is_run_again(tmp_path, monkeypatch, capsys):
    # Same command, but the manifest was never finalised: partial outputs.
    no_runs = []

    def run(*args, **kwargs):
        no_runs.append(args)
        return matrix.subprocess.CompletedProcess(args, 0)

    monkeypatch.setattr(matrix.subprocess, "run", run)
    _finish(tmp_path, _command(tmp_path, matrix.PAPER_PARITY_FLAGS))
    manifest = tmp_path / CELL / "run_manifest_go.json"
    data = json.loads(manifest.read_text())
    manifest.write_text(json.dumps({**data, "status": "running"}))
    argv = ["--output-root", str(tmp_path), "--only", CELL, "--num-cores", "2"]
    assert matrix.main(argv) == 0
    assert len(no_runs) == 1
    assert "interrupted" in capsys.readouterr().out


@pytest.mark.parametrize(
    "parameters,reason",
    [
        # Before --supra-source/--supra-duplicates: the cells of 2026-10.
        ({"supra_mode": "bag"}, "run supra_source=all (not recorded"),
        # Before --supra-mode as well.
        ({}, "run supra_mode=contiguous (not recorded"),
        # Recorded, but another rule than this command's default.
        ({**SUPRA_DEFAULTS, "supra_duplicates": "keep"}, "run supra_duplicates=keep,"),
    ],
)
def test_a_cell_made_under_other_supra_settings_is_stale_though_its_command_is_the_same(
    tmp_path, no_runs, capsys, parameters, reason
):
    """The defaults changed and the command line did not: the recorded
    command still matches, and the cell must not pass for today's."""
    _finish(tmp_path, _command(tmp_path, matrix.PAPER_PARITY_FLAGS), parameters)
    argv = ["--output-root", str(tmp_path), "--only", CELL, "--num-cores", "2"]
    assert matrix.main(argv) == 1
    assert no_runs == []
    printed = capsys.readouterr().out
    assert f"{CELL}: STALE" in printed and reason in printed
    assert "records another command" not in printed


def test_under_a_signature_key_only_the_duplicate_rule_makes_an_old_cell_stale(
    tmp_path, no_runs, capsys
):
    """--supra-source does not apply under --domain-key ssf: an old cell and
    today's both combined every SUPERFAMILY match."""
    command = _command(tmp_path, matrix.PAPER_PARITY_FLAGS)
    command[-1] = "ssf"
    _finish(tmp_path, command, {"supra_mode": "bag"})
    argv = ["--output-root", str(tmp_path), "--only", CELL, "--domain-key", "ssf"]
    assert matrix.main(argv) == 1
    printed = capsys.readouterr().out
    assert "supra_duplicates=keep" in printed and "supra_source" not in printed

    (tmp_path / CELL / "run_manifest_go.json").unlink()
    (tmp_path / CELL).rmdir()
    _finish(tmp_path, command, {**SUPRA_DEFAULTS, "supra_source": "all"})
    assert matrix.main(argv) == 0
    assert no_runs == []


def test_a_cell_made_with_other_flags_is_reported_not_reused(tmp_path, no_runs):
    _finish(tmp_path, _command(tmp_path, matrix.PAPER_PARITY_FLAGS))
    argv = [
        "--output-root",
        str(tmp_path),
        "--only",
        CELL,
        "--paperparity-flags",
        # Still the paper model, so still this cell — but another IC floor.
        "--propagate-annotations --enable-relative-inference "
        "--enable-true-path --min-ic 2",
    ]
    assert matrix.main(argv) == 1
    assert no_runs == []


STAGE_FLAGS = {
    "--propagate-annotations",
    "--enable-relative-inference",
    "--enable-true-path",
}


def _stages(flags):
    return STAGE_FLAGS & set(flags)


class TestCellNamesFollowTheFlags:
    def test_default_hierarchical_flags_are_the_explicit_paper_model(self):
        """Spelled out, in this order: finished cells recorded this command.

        Emitting ``--paper-model`` instead would make every finished
        paperparity cell on disk look stale to ``same_command``.
        """
        assert list(matrix.PAPER_PARITY_FLAGS) == [
            "--propagate-annotations",
            "--enable-relative-inference",
            "--enable-true-path",
            "--min-ic",
            "1",
        ]

    def test_default_matrix_names_and_flags_agree(self):
        cells = matrix.build_matrix()
        suffixes = {name.rsplit("_", 1)[-1] for name, _ in cells}
        assert suffixes == {"baseline", "paperparity"}
        for name, flags in cells:
            if name.endswith("_paperparity"):
                assert _stages(flags) == STAGE_FLAGS, name
            else:
                assert _stages(flags) == set(), name

    def test_known_cell_names_are_unchanged(self):
        """On-disk results are addressed by these directory names."""
        cells = dict(matrix.build_matrix())
        assert "mp_mouse_paperparity" in cells
        assert "disease_paperparity" not in cells  # flat: no hierarchy
        # The all-species GO cells run the command they ran before D9, so
        # the finished cells on disk are reused, not rerun.
        assert cells["go_allspecies_baseline"] == [
            "--ontology",
            "go",
            "--species",
            "allspecies",
        ]
        assert cells["go_allspecies_paperparity"] == [
            "--ontology",
            "go",
            "--species",
            "allspecies",
            *matrix.PAPER_PARITY_FLAGS,
        ]

    def test_go_trains_on_all_species_and_keeps_a_human_cell(self):
        """D9 (2026-12-22): GO's own cells are all-species; human-only GO is
        kept under a name that says so, and no cell is called plain ``go_*``
        (before D9 ``go_baseline`` was the human cell)."""
        cells = dict(matrix.build_matrix())
        go = {name: flags for name, flags in cells.items() if name.startswith("go_")}
        assert set(go) == {
            "go_allspecies_baseline",
            "go_allspecies_paperparity",
            "go_human_baseline",
            "go_human_paperparity",
            "go_allspecies_experimental_baseline",
            "go_allspecies_experimental_paperparity",
        }
        assert go["go_human_baseline"] == ["--ontology", "go", "--species", "human"]
        assert go["go_allspecies_experimental_baseline"] == [
            "--ontology",
            "go",
            "--species",
            "allspecies",
            "--evidence-filter",
            "experimental",
        ]

    def test_only_go_changes_species(self):
        """The UniProt, disease, HPO and other human layers keep training on
        human proteins: no --species, so run_dcgo_human.py's default."""
        model_organisms = {"mp", "wbphenotype", "wbbt", "zfa", "fbcv", "fbbt"}
        assert set(matrix.SPECIES_FOR_ONTOLOGY) == {"go"} | model_organisms
        for name, flags in matrix.build_matrix():
            ontology = flags[flags.index("--ontology") + 1]
            if ontology not in matrix.SPECIES_FOR_ONTOLOGY:
                assert "--species" not in flags, name
                assert not name.startswith(f"{ontology}_human"), name

    def test_cell_names_cover_every_matrix_and_nothing_retired(self):
        names = matrix.cell_names()
        custom = {name for name, _ in matrix.build_matrix(["--enable-true-path"])}
        assert {name for name, _ in matrix.build_matrix()} <= names
        assert custom <= names
        assert names == {name for name, _ in matrix.build_matrix()} | custom
        for retired in (
            "go_baseline",
            "go_paperparity",
            "go_experimental_baseline",
            "go_experimental_paperparity",
        ):
            assert retired not in names

    def test_other_flags_do_not_keep_the_paperparity_name(self):
        flags = ["--propagate-annotations", "--enable-true-path", "--min-ic", "1"]
        cells = matrix.build_matrix(flags)
        names = [name for name, _ in cells]
        assert not any(name.endswith("_paperparity") for name in names)
        assert "go_allspecies_custom" in names
        assert "go_allspecies_experimental_custom" in names
        assert "go_human_custom" in names
        assert dict(cells)["ec_custom"] == ["--ontology", "ec", *flags]
        # The overall-test cells are untouched by the override.
        assert dict(cells)["ec_baseline"] == ["--ontology", "ec"]

    def test_the_paper_model_flag_alone_keeps_the_paperparity_name(self):
        cells = dict(matrix.build_matrix(["--paper-model"]))
        assert cells["ec_paperparity"] == ["--ontology", "ec", "--paper-model"]

    def test_the_min_ic_floor_is_not_part_of_the_name(self):
        flags = [*matrix.PAPER_PARITY_FLAGS[:3]]  # the three stages, no floor
        assert "ec_paperparity" in dict(matrix.build_matrix(flags))

    def test_flags_with_no_stage_are_refused(self):
        """They would duplicate each layer's overall-test (baseline) cell."""
        with pytest.raises(ValueError, match="overall-test"):
            matrix.build_matrix(["--min-ic", "1"])

    def test_the_cli_names_custom_cells_and_filters_on_them(self, capsys):
        argv = [
            "--list",
            "--paperparity-flags",
            "--propagate-annotations --enable-true-path",
            "--configs",
            "custom",
        ]
        assert matrix.main(argv) == 0
        listed = capsys.readouterr().out.splitlines()
        assert listed
        assert all(line.split("\t")[0].endswith("_custom") for line in listed)

    def test_the_cli_refuses_stage_free_hierarchical_flags(self, capsys):
        with pytest.raises(SystemExit) as excinfo:
            matrix.main(["--list", "--paperparity-flags", "--min-ic 1"])
        assert excinfo.value.code == 2
        assert "--paperparity-flags" in capsys.readouterr().err

    @pytest.mark.parametrize(
        "extra", ["--enable-true-path", "--propagate-annotations", "--paper-model"]
    )
    def test_extra_args_may_not_turn_a_stage_on(self, extra, capsys):
        """Otherwise every baseline cell would not be the overall-test run."""
        with pytest.raises(SystemExit) as excinfo:
            matrix.main(["--list", f"--extra-arg={extra}"])
        assert excinfo.value.code == 2
        assert "--extra-arg" in capsys.readouterr().err

    def test_extra_args_that_touch_no_stage_are_passed_through(self, capsys):
        argv = [
            "--list",
            "--extra-arg=--fdr-threshold",
            "--extra-arg=0.001",
            "--only",
            "go_allspecies_baseline",
        ]
        assert matrix.main(argv) == 0
        assert capsys.readouterr().out.split("\t")[0] == "go_allspecies_baseline"
