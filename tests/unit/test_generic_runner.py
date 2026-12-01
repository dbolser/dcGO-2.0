"""Tests for the live species/ontology-generic input-resolution stage."""

from __future__ import annotations

import json
from dataclasses import FrozenInstanceError
from pathlib import Path

import pytest

from src.runner import parse_run_request, resolve_inputs, reuse_problems


def test_run_request_captures_generic_identity_and_input_fields(tmp_path: Path) -> None:
    enzyme_dat = tmp_path / "enzyme.dat"
    enzyme_dat.write_text("//\n")
    request = parse_run_request(
        [
            "--species",
            "mouse",
            "--ontology",
            "ec",
            "--domain-key",
            "ssf",
            "--enzyme-dat",
            str(enzyme_dat),
            "--output-dir",
            "mouse-ec",
            "--enable-true-path",
            "--disable-supra-domains",
        ]
    )

    assert request.species == "mouse"
    assert request.ontology == "ec"
    assert request.domain_key == "ssf"
    assert request.output_dir == Path("mouse-ec")
    assert request.enzyme_dat == enzyme_dat
    assert request.enable_true_path is True
    assert request.enable_supra_domains is False


def test_input_resolution_consumes_request_and_registry(tmp_path: Path) -> None:
    enzyme_dat = tmp_path / "enzyme.dat"
    enzyme_dat.write_text("//\n")
    request = parse_run_request(["--ontology", "ec", "--enzyme-dat", str(enzyme_dat)])

    resolved = resolve_inputs(request)

    assert resolved.ontology_entry.key == "ec"
    assert resolved.ontology_label == "ec"
    assert resolved.ontology_paths["enzyme_dat"] == enzyme_dat
    assert resolved.missing_inputs == ()
    assert resolved.true_path_unsupported is False


def test_xref_identity_uses_selected_database_label() -> None:
    request = parse_run_request(["--ontology", "xref", "--xref-db", "KEGG"])

    assert resolve_inputs(request).ontology_label == "kegg"


def test_run_request_is_immutable() -> None:
    request = parse_run_request([])

    with pytest.raises(FrozenInstanceError):
        request.species = "mouse"  # type: ignore[misc]


def test_gaf_and_interpro_default_to_the_species_files() -> None:
    resolved = resolve_inputs(parse_run_request(["--species", "mouse"]))

    assert resolved.ontology_paths["gaf"] == Path(
        "data/raw/goa_annotations/goa_mouse.gaf.gz"
    )
    assert resolved.interpro_file == Path("data/interim/protein2ipr_mouse.dat.gz")


def test_gaf_and_interpro_overrides_replace_the_species_files(tmp_path: Path) -> None:
    """The temporal benchmark trains on archived files, not the species' current ones."""
    gaf = tmp_path / "goa_human.gaf.205.gz"
    gaf.write_text("!gaf-version: 2.2\n")
    interpro = tmp_path / "protein2ipr_human_t0.dat.gz"

    resolved = resolve_inputs(
        parse_run_request(["--gaf", str(gaf), "--interpro", str(interpro)])
    )

    assert resolved.ontology_paths["gaf"] == gaf
    assert resolved.interpro_file == interpro
    assert resolved.missing_inputs == ()


def test_a_missing_gaf_override_is_caught_by_the_early_input_check(
    tmp_path: Path,
) -> None:
    resolved = resolve_inputs(
        parse_run_request(["--gaf", str(tmp_path / "absent.gaf.gz")])
    )

    assert any("absent.gaf.gz" in missing for missing in resolved.missing_inputs)


class TestSupraSettings:
    """What a command does about supra-domains, whatever it spells out."""

    def test_the_defaults_of_a_command_that_names_none(self) -> None:
        assert parse_run_request([]).supra_settings == {
            "supra_mode": "bag",
            "supra_source": "pfam",
            "supra_duplicates": "drop",
        }

    def test_the_options_as_given(self) -> None:
        request = parse_run_request(
            [
                "--supra-mode",
                "contiguous",
                "--supra-source",
                "all",
                "--supra-duplicates",
                "keep",
            ]
        )
        assert request.supra_settings == {
            "supra_mode": "contiguous",
            "supra_source": "all",
            "supra_duplicates": "keep",
        }

    @pytest.mark.parametrize("domain_key", ["ssf", "pfam"])
    def test_the_source_in_force_under_a_signature_key(self, domain_key: str) -> None:
        request = parse_run_request(["--domain-key", domain_key])
        assert request.supra_source == "all"
        assert request.supra_duplicates == "drop"


class TestReuseProblems:
    """A finished run is reused only if it is the run the command makes today."""

    COMMAND = ["python", "run_dcgo_human.py", "--ontology", "go", "--num-cores", "8"]

    def _manifest(self, tmp_path: Path, command: list[str], **parameters: str) -> Path:
        path = tmp_path / "run_manifest_go.json"
        path.write_text(json.dumps({"command": command, "parameters": parameters}))
        return path

    def test_the_same_command_under_the_same_settings_is_reusable(
        self, tmp_path: Path
    ) -> None:
        manifest = self._manifest(
            tmp_path,
            self.COMMAND,
            supra_mode="bag",
            supra_source="pfam",
            supra_duplicates="drop",
        )
        assert reuse_problems(manifest, self.COMMAND) == []
        # The interpreter and --num-cores are not part of the comparison.
        other = ["/usr/bin/python3", *self.COMMAND[1:-1], "2"]
        assert reuse_problems(manifest, other) == []

    def test_a_manifest_without_the_supra_fields_is_never_reusable_by_default(
        self, tmp_path: Path
    ) -> None:
        """The command is word for word the recorded one; the run is not the
        one it makes now."""
        manifest = self._manifest(tmp_path, self.COMMAND, supra_mode="bag")
        note = " (not recorded: the run predates the option)"
        assert reuse_problems(manifest, self.COMMAND) == [
            f"run supra_source=all{note}, this run pfam",
            f"run supra_duplicates=keep{note}, this run drop",
        ]

    def test_another_command_is_named_first(self, tmp_path: Path) -> None:
        manifest = self._manifest(tmp_path, self.COMMAND, supra_mode="bag")
        asked = [*self.COMMAND, "--supra-source", "all", "--supra-duplicates", "keep"]
        # The settings now agree with the old run; the command line does not,
        # and the reuse rule compares it as spelled.
        assert reuse_problems(manifest, asked) == ["it records another command"]
