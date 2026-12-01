"""Tests for machine-readable run provenance."""

import gzip
import hashlib
import json
import subprocess
from pathlib import Path

from src.run_manifest import (
    H_SCORE_HYPERGEOMETRIC_Z,
    UNRECORDED_PARAMETERS,
    RunManifest,
    dependency_lock_metadata,
    describe_file,
    embedded_release_metadata,
    git_metadata,
    json_parameters,
    manifest_filename,
    manifest_for_output,
    parameter_mismatches,
    same_command,
    sha256_file,
)


def test_sha256_and_file_description(tmp_path):
    path = tmp_path / "input.txt"
    path.write_text("dcGO\n", encoding="utf-8")

    expected = hashlib.sha256(b"dcGO\n").hexdigest()
    assert sha256_file(path) == expected
    record = describe_file(path, role="test", source_url="https://example.test/x")
    assert record["role"] == "test"
    assert record["size_bytes"] == 5
    assert record["sha256"] == expected
    assert record["source_url"] == "https://example.test/x"


def test_extracts_gaf_release_metadata_from_gzip(tmp_path):
    path = tmp_path / "goa.gaf.gz"
    with gzip.open(path, "wt") as handle:
        handle.write("!gaf-version: 2.2\n")
        handle.write("!date-generated: 2026-07-01\n")
        handle.write("!generated-by: UniProt\n")
        handle.write("UniProtKB\tP1\n")

    assert embedded_release_metadata(path) == {
        "gaf_version": "2.2",
        "date_generated": "2026-07-01",
        "generated_by": "UniProt",
    }


def test_extracts_obo_data_version(tmp_path):
    path = tmp_path / "ontology.obo"
    path.write_text(
        "format-version: 1.2\ndata-version: releases/2026-07-01\n\n[Term]\n",
        encoding="utf-8",
    )
    assert embedded_release_metadata(path) == {
        "format_version": "1.2",
        "data_version": "releases/2026-07-01",
    }


def test_extracts_uniprot_vocabulary_release(tmp_path):
    """UniProt's keywlist.txt / subcell.txt state their release in a header."""
    path = tmp_path / "subcell.txt"
    path.write_text(
        "Description: Controlled vocabulary of subcellular locations\n"
        "Name:        subcell.txt\n"
        "Release:     2026_02 of 10-Jun-2026\n",
        encoding="utf-8",
    )
    assert embedded_release_metadata(path) == {"release": "2026_02 of 10-Jun-2026"}


def test_extracts_expasy_colonless_release(tmp_path):
    """Expasy enzyme.dat writes 'CC   Release of <date>' with no colon."""
    path = tmp_path / "enzyme.dat"
    path.write_text(
        "CC   -------------------------------------------------------------\n"
        "CC   ENZYME nomenclature database\n"
        "CC   Release of 10-Jun-2026\n"
        "CC   Email: enzyme@expasy.org\n"
        "ID   1.1.1.1\n",
        encoding="utf-8",
    )
    # The e-mail line has a colon but is not a release field, so it is dropped.
    assert embedded_release_metadata(path) == {"release": "10-Jun-2026"}


def test_release_metadata_is_empty_for_unrecognized_formats(tmp_path):
    path = tmp_path / "relations.tsv"
    path.write_text("R-HSA-1\tR-HSA-2\n", encoding="utf-8")
    assert embedded_release_metadata(path) == {}


def test_json_parameters_stringifies_non_json_values(tmp_path):
    parameters = {
        "output_dir": Path("results"),
        "fdr_threshold": 0.01,
        "enable_true_path": False,
        "aspects": {"P"},
        "hierarchy_needs": ("go_obo",),
        "nested": {"path": Path("a/b")},
        "missing": None,
    }
    converted = json_parameters(parameters)
    assert converted["output_dir"] == "results"
    assert converted["aspects"] == ["P"]
    assert converted["hierarchy_needs"] == ["go_obo"]
    assert converted["nested"] == {"path": "a/b"}
    assert converted["missing"] is None
    # The whole point is that the manifest always serialises.
    json.dumps(converted)


def test_dependency_lock_is_hashed_when_present(tmp_path):
    lock = tmp_path / "uv.lock"
    lock.write_text("version = 1\n", encoding="utf-8")
    metadata = dependency_lock_metadata(tmp_path)
    assert metadata["available"] is True
    assert metadata["sha256"] == sha256_file(lock)

    assert dependency_lock_metadata(tmp_path / "elsewhere") == {
        "available": False,
        "path": "uv.lock",
    }


def test_manifest_filename_is_per_ontology():
    assert manifest_filename("go") == "run_manifest_go.json"
    assert manifest_filename("ec") == "run_manifest_ec.json"


def test_manifest_transitions_from_running_to_completed(tmp_path):
    input_path = tmp_path / "input.tsv"
    output_path = tmp_path / "output.tsv"
    input_path.write_text("input", encoding="utf-8")
    output_path.write_text("output", encoding="utf-8")
    (tmp_path / "uv.lock").write_text("version = 1\n", encoding="utf-8")
    manifest_path = tmp_path / "results" / "run_manifest_go.json"

    manifest = RunManifest(
        manifest_path,
        repository=tmp_path,
        parameters={"output_dir": Path("results"), "fdr_threshold": 0.01},
        inputs=[describe_file(input_path, role="annotations")],
        analysis={"ontology": {"key": "go"}, "thresholds": {"fdr_threshold": 0.01}},
        command=["dcgo", "--fdr-threshold", "0.01"],
    )
    running = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert running["status"] == "running"
    assert running["parameters"]["output_dir"] == "results"
    assert running["analysis"]["ontology"]["key"] == "go"
    assert running["software"]["dependency_lock"]["sha256"] == sha256_file(
        tmp_path / "uv.lock"
    )
    assert running["outputs"] == []

    manifest.complete(
        outputs=[describe_file(output_path, role="associations")],
        summary={"significant_associations": 4},
    )
    completed = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert completed["status"] == "completed"
    assert completed["summary"]["significant_associations"] == 4
    assert completed["outputs"][0]["sha256"] == sha256_file(output_path)
    assert completed["started_at"] <= completed["completed_at"]


def test_manifest_overwrites_a_previous_completed_manifest(tmp_path):
    """A new run must not inherit the previous run's 'completed' status."""
    manifest_path = tmp_path / "run_manifest_ec.json"
    first = RunManifest(
        manifest_path, repository=tmp_path, parameters={}, inputs=[], command=["dcgo"]
    )
    first.complete(outputs=[], summary={"significant_associations": 1})
    assert json.loads(manifest_path.read_text())["status"] == "completed"

    RunManifest(
        manifest_path, repository=tmp_path, parameters={}, inputs=[], command=["dcgo"]
    )
    assert json.loads(manifest_path.read_text())["status"] == "running"


def test_git_metadata_is_explicit_when_not_a_repository(tmp_path):
    assert git_metadata(tmp_path) == {"available": False}


def test_git_metadata_separates_tracked_changes_from_untracked_files(tmp_path):
    """`dirty` must mean "the code differs from `commit`", nothing else."""

    def git(*args):
        subprocess.run(
            ["git", "-C", str(tmp_path), *args], check=True, capture_output=True
        )

    git("init", "--initial-branch=main")
    git("config", "user.email", "test@example.test")
    git("config", "user.name", "Test")
    (tmp_path / "tracked.py").write_text("x = 1\n", encoding="utf-8")
    git("add", "tracked.py")
    git("commit", "-m", "initial")

    clean = git_metadata(tmp_path)
    assert clean["dirty"] is False
    assert clean["untracked_files"] == 0
    assert clean["branch"] == "main"

    # Scratch output next to the checkout is not a change to the code.
    (tmp_path / "scratch.tsv").write_text("noise\n", encoding="utf-8")
    with_scratch = git_metadata(tmp_path)
    assert with_scratch["dirty"] is False
    assert with_scratch["untracked_files"] == 1

    # Editing a tracked file is.
    (tmp_path / "tracked.py").write_text("x = 2\n", encoding="utf-8")
    assert git_metadata(tmp_path)["dirty"] is True


class TestParameterMismatches:
    def _manifest(self, tmp_path, **params):
        path = tmp_path / "run_manifest_go.json"
        path.write_text(json.dumps({"parameters": params}))
        return path

    def test_differing_recorded_parameter_is_reported(self, tmp_path):
        path = self._manifest(tmp_path, domain_key="ssf", supra_mode="bag")
        got = parameter_mismatches(
            path, {"domain_key": "interpro", "supra_mode": "bag"}
        )
        assert got == ["run domain_key=ssf, evaluator interpro"]

    def test_unrecorded_parameter_is_not_checked(self, tmp_path):
        # Runs from before a parameter existed must still be scoreable.
        path = self._manifest(tmp_path, supra_mode="bag")
        assert parameter_mismatches(path, {"domain_key": "interpro"}) == []

    def test_a_run_from_before_the_supra_options_was_made_the_old_way(self, tmp_path):
        """Not "unrecorded, so unchecked": such a run combined every entry in
        positional windows and kept repeats, and must not pass for a run made
        under today's defaults."""
        path = self._manifest(tmp_path, domain_key="interpro")
        today = {
            "supra_mode": "bag",
            "supra_source": "pfam",
            "supra_duplicates": "drop",
        }
        note = " (not recorded: the run predates the option)"
        assert parameter_mismatches(path, today) == [
            f"run supra_mode=contiguous{note}, evaluator bag",
            f"run supra_source=all{note}, evaluator pfam",
            f"run supra_duplicates=keep{note}, evaluator drop",
        ]
        assert UNRECORDED_PARAMETERS == {
            "supra_mode": "contiguous",
            "supra_source": "all",
            "supra_duplicates": "keep",
        }

    def test_the_old_way_is_what_such_a_run_matches(self, tmp_path):
        path = self._manifest(tmp_path, domain_key="interpro")
        old = {
            "supra_mode": "contiguous",
            "supra_source": "all",
            "supra_duplicates": "keep",
        }
        assert parameter_mismatches(path, old) == []

    def test_a_bag_run_from_before_the_source_rule_is_still_an_all_run(self, tmp_path):
        """The runs of 2026-10: supra_mode recorded, the two newer options not."""
        path = self._manifest(tmp_path, domain_key="interpro", supra_mode="bag")
        today = {
            "supra_mode": "bag",
            "supra_source": "pfam",
            "supra_duplicates": "drop",
        }
        assert len(parameter_mismatches(path, today)) == 2
        assert parameter_mismatches(path, {**today, "supra_source": "all"}) == [
            "run supra_duplicates=keep (not recorded: the run predates the "
            "option), evaluator drop"
        ]

    def test_recorded_supra_settings_are_compared_as_recorded(self, tmp_path):
        path = self._manifest(
            tmp_path, supra_mode="bag", supra_source="pfam", supra_duplicates="drop"
        )
        today = {
            "supra_mode": "bag",
            "supra_source": "pfam",
            "supra_duplicates": "drop",
        }
        assert parameter_mismatches(path, today) == []
        assert parameter_mismatches(path, {"supra_source": "all"}) == [
            "run supra_source=pfam, evaluator all"
        ]

    def test_the_reader_is_named_in_the_message(self, tmp_path):
        path = self._manifest(tmp_path, supra_source="all")
        assert parameter_mismatches(
            path, {"supra_source": "pfam"}, reader="this run"
        ) == ["run supra_source=all, this run pfam"]

    def test_a_run_from_before_paper_model_existed_is_not_a_mismatch(self, tmp_path):
        """New manifests record ``paper_model``; older ones simply lack it."""
        path = self._manifest(
            tmp_path,
            domain_key="interpro",
            supra_mode="bag",
            propagate_annotations=True,
            enable_relative_inference=True,
            enable_true_path=True,
        )
        expected = {"domain_key": "interpro", "supra_mode": "bag", "paper_model": True}
        assert parameter_mismatches(path, expected) == []

    def test_only_the_parameters_are_compared(self, tmp_path):
        """analysis.h_score is not a parameter: recording it changes no check."""
        older = tmp_path / "older.json"
        older.write_text(json.dumps({"parameters": {"fdr_threshold": 0.01}}))
        newer = tmp_path / "newer.json"
        newer.write_text(
            json.dumps(
                {
                    "parameters": {"fdr_threshold": 0.01},
                    "analysis": {"h_score": H_SCORE_HYPERGEOMETRIC_Z},
                }
            )
        )
        for expected in ({"fdr_threshold": 0.01}, {"fdr_threshold": 0.001}):
            assert parameter_mismatches(older, expected) == parameter_mismatches(
                newer, expected
            )


class TestManifestForOutput:
    """Which run wrote this file? Only a manifest that lists its bytes says."""

    def _run(self, directory, status="completed", recorded_dir=None, **analysis):
        directory.mkdir(parents=True, exist_ok=True)
        output = directory / "domain_go_annotations_propagated.tsv"
        output.write_text("domain\tgo_term\nD1\tGO:1\n", encoding="utf-8")
        record = describe_file(output, role="propagated_annotations")
        if recorded_dir is not None:
            record["path"] = f"{recorded_dir}/{output.name}"
        (directory / manifest_filename("go")).write_text(
            json.dumps({"status": status, "outputs": [record], "analysis": analysis})
        )
        return output

    def test_the_run_that_listed_the_file_is_found(self, tmp_path):
        output = self._run(tmp_path, h_score=H_SCORE_HYPERGEOMETRIC_Z)
        manifest = manifest_for_output(output)
        assert manifest is not None
        assert manifest["analysis"]["h_score"] == H_SCORE_HYPERGEOMETRIC_Z

    def test_a_moved_run_directory_is_still_found(self, tmp_path):
        # The recorded path is relative to where the run was started.
        output = self._run(tmp_path, recorded_dir="results/elsewhere")
        assert manifest_for_output(output) is not None

    def test_a_file_changed_since_the_run_is_not_vouched_for(self, tmp_path):
        output = self._run(tmp_path)
        output.write_text("domain\tgo_term\nD1\tGO:2\n", encoding="utf-8")
        assert manifest_for_output(output) is None

    def test_a_run_still_in_progress_vouches_for_nothing(self, tmp_path):
        # A re-run replaces the manifest first; the old outputs are still there.
        output = self._run(tmp_path, status="running")
        assert manifest_for_output(output) is None

    def test_a_file_the_manifest_does_not_list_has_no_manifest(self, tmp_path):
        self._run(tmp_path)
        other = tmp_path / "domain_go_associations_significant.tsv"
        other.write_text("domain\tgo_term\n", encoding="utf-8")
        assert manifest_for_output(other) is None

    def test_a_directory_without_manifests_has_none(self, tmp_path):
        output = tmp_path / "domain_go_annotations_propagated.tsv"
        output.write_text("domain\tgo_term\n", encoding="utf-8")
        assert manifest_for_output(output) is None

    def test_another_ontologys_manifest_beside_it_is_passed_over(self, tmp_path):
        output = self._run(tmp_path, h_score=H_SCORE_HYPERGEOMETRIC_Z)
        (tmp_path / manifest_filename("ec")).write_text(
            json.dumps({"status": "completed", "outputs": []})
        )
        (tmp_path / manifest_filename("broken")).write_text("{not json")
        manifest = manifest_for_output(output)
        assert manifest is not None and manifest["analysis"]["h_score"]


class TestSameCommand:
    def _manifest(self, tmp_path, command):
        path = tmp_path / "run_manifest_go.json"
        path.write_text(json.dumps({"command": command}))
        return path

    def test_interpreter_and_core_count_are_not_compared(self, tmp_path):
        path = self._manifest(
            tmp_path, ["/a/python", "run.py", "--num-cores", "8", "--x", "1"]
        )
        assert same_command(
            path, ["/b/python", "run.py", "--num-cores", "2", "--x", "1"]
        )

    def test_a_different_flag_does_not_match(self, tmp_path):
        path = self._manifest(tmp_path, ["py", "run.py", "--min-ic", "1"])
        assert not same_command(path, ["py", "run.py", "--min-ic", "2"])
        assert not same_command(path, ["py", "run.py"])

    def test_only_the_command_is_compared(self, tmp_path):
        """Manifest fields added later cannot make a finished run look stale."""
        command = ["py", "run.py", "--ontology", "go", "--min-ic", "1"]
        older = tmp_path / "older.json"
        older.write_text(
            json.dumps({"command": command, "analysis": {}, "parameters": {}})
        )
        newer = tmp_path / "newer.json"
        newer.write_text(
            json.dumps(
                {
                    "command": command,
                    "analysis": {
                        "configuration": "overall-test",
                        "h_score": H_SCORE_HYPERGEOMETRIC_Z,
                    },
                    "parameters": {"paper_model": False},
                }
            )
        )
        assert same_command(older, command)
        assert same_command(newer, command)

    def test_a_shorthand_and_its_expansion_are_different_commands(self, tmp_path):
        """Why the production matrix keeps spelling out the three stage flags."""
        explicit = [
            "py",
            "run.py",
            "--propagate-annotations",
            "--enable-relative-inference",
            "--enable-true-path",
        ]
        path = self._manifest(tmp_path, explicit)
        assert same_command(path, explicit)
        assert not same_command(path, ["py", "run.py", "--paper-model"])

    def test_no_recorded_command_never_matches(self, tmp_path):
        path = tmp_path / "m.json"
        path.write_text(json.dumps({"status": "completed"}))
        assert not same_command(path, ["py", "run.py"])
