"""The two hierarchy post-processing stages are selected independently.

`--enable-true-path` and `--enable-relative-inference` are two different steps
of the dcGO paper — Step 3 (propagate to ancestors, only ever *adds*
annotations) and Step 2's relative inference (a parental-background Fisher
test, only ever *removes* associations). The current factorial ablation evaluates them independently.

These tests pin the CLI contract and the request translation. The numerical
behaviour of each stage is covered by `test_ontology_processor.py` (filter) and
`test_hierarchy.py` (propagation).
"""

from __future__ import annotations

import argparse

import pytest

from run_dcgo_human import build_argument_parser, parse_arguments, validate_arguments
from src.runner import (
    CONFIGURATION_DESCRIPTIONS,
    CUSTOM,
    OVERALL_TEST,
    PAPER_MODEL,
    configuration_name,
    parse_run_request,
)


def _args(**overrides) -> argparse.Namespace:
    defaults = dict(
        fdr_threshold=0.01,
        batch_size=50000,
        num_cores=8,
        species="human",
        min_support=0,
        min_ic=0.0,
        ontology="go",
        enable_relative_inference=False,
        propagate_annotations=False,
    )
    defaults.update(overrides)
    return argparse.Namespace(**defaults)


class TestFlagsAreIndependent:
    def test_both_flags_exist_and_default_off(self) -> None:
        args, _ = parse_arguments([])
        assert args.enable_true_path is False
        assert args.enable_relative_inference is False

    @pytest.mark.parametrize(
        "argv, true_path, relative",
        [
            (["--enable-true-path"], True, False),
            (["--enable-relative-inference"], False, True),
            (["--enable-true-path", "--enable-relative-inference"], True, True),
        ],
    )
    def test_each_combination_is_reachable(
        self, argv: list[str], true_path: bool, relative: bool
    ) -> None:
        args, _ = parse_arguments(argv)
        assert args.enable_true_path is true_path
        assert args.enable_relative_inference is relative

    def test_true_path_alone_no_longer_implies_the_filter(self) -> None:
        """The behaviour change this split exists for.

        Before the split, `--enable-true-path` on `--ontology go` silently also
        ran the parental-background filter, discarding roughly half the
        associations. It now propagates and nothing else.
        """
        args, _ = parse_arguments(["--enable-true-path"])
        assert args.enable_relative_inference is False

    def test_help_states_that_true_path_is_propagation_only(self) -> None:
        help_text = build_argument_parser().format_help()
        assert "--enable-relative-inference" in help_text
        assert "only" in help_text


class TestRelativeInferenceNeedsAHierarchy:
    """The filter ranges over a term's *direct parents*, so it needs a hierarchy.

    It is no longer GO-only: every registry ontology supplying ``build_parents``
    can run it. Only the flat cross-reference layers are rejected.
    """

    @pytest.mark.parametrize(
        "ontology",
        ["go", "ec", "reactome", "keyword", "doid", "tcdb", "subcellular", "ligand"],
    )
    def test_hierarchical_ontologies_are_accepted(self, ontology: str) -> None:
        parser = argparse.ArgumentParser(prog="dcgo")
        validate_arguments(
            _args(ontology=ontology, enable_relative_inference=True), parser
        )

    @pytest.mark.parametrize("ontology", ["disease", "complex", "rhea", "xref"])
    def test_flat_vocabularies_are_rejected(self, ontology: str) -> None:
        parser = argparse.ArgumentParser(prog="dcgo")
        with pytest.raises(SystemExit) as excinfo:
            validate_arguments(
                _args(ontology=ontology, enable_relative_inference=True), parser
            )
        assert excinfo.value.code == 2

    def test_a_flat_vocabulary_without_the_flag_is_unaffected(self) -> None:
        parser = argparse.ArgumentParser(prog="dcgo")
        validate_arguments(
            _args(ontology="disease", enable_relative_inference=False), parser
        )

    def test_direct_parents_accompany_every_hierarchy(self) -> None:
        """``build_ancestors`` is not a substitute; pin the two to each other."""
        from src.ontology_registry import ONTOLOGIES

        for key, entry in ONTOLOGIES.items():
            assert entry.supports_true_path == entry.supports_relative_inference, key


class TestRunRequestCarriesBothStages:
    def test_request_records_the_two_flags_separately(self) -> None:
        request = parse_run_request(["--enable-relative-inference"])
        assert request.enable_relative_inference is True
        assert request.enable_true_path is False

    def test_relative_inference_alone_still_requires_the_hierarchy_input(self) -> None:
        """The filter reads the same OBO propagation does, so it is mandatory."""
        from src.runner import resolve_inputs

        request = parse_run_request(
            ["--enable-relative-inference", "--go-ontology", "does-not-exist.obo"]
        )
        assert "go_obo" in " ".join(resolve_inputs(request).missing_inputs)


class TestInputPropagationIsAThirdIndependentStage:
    """`--propagate-annotations` is the True Path Rule on the *input* map.

    An annotation to a child term implies its parents by definition, so this is
    not a method choice about the domain associations — it is the correct reading
    of the protein annotation data, applied before any test is built. It is
    distinct from `--enable-true-path`, which propagates the *inferred*
    associations afterwards.
    """

    def test_it_defaults_off_and_is_independent(self) -> None:
        args, _ = parse_arguments([])
        assert args.propagate_annotations is False

        args, _ = parse_arguments(["--propagate-annotations"])
        assert args.propagate_annotations is True
        assert args.enable_relative_inference is False
        assert args.enable_true_path is False

    @pytest.mark.parametrize(
        "ontology", ["go", "ec", "reactome", "doid", "subcellular", "ligand"]
    )
    def test_hierarchical_ontologies_are_accepted(self, ontology: str) -> None:
        parser = argparse.ArgumentParser(prog="dcgo")
        validate_arguments(_args(ontology=ontology, propagate_annotations=True), parser)

    @pytest.mark.parametrize("ontology", ["disease", "rhea", "xref"])
    def test_a_flat_vocabulary_is_rejected(self, ontology: str) -> None:
        """Without a hierarchy a child annotation implies nothing."""
        parser = argparse.ArgumentParser(prog="dcgo")
        with pytest.raises(SystemExit) as excinfo:
            validate_arguments(
                _args(ontology=ontology, propagate_annotations=True), parser
            )
        assert excinfo.value.code == 2

    def test_it_alone_requires_the_hierarchy_input(self) -> None:
        from src.runner import resolve_inputs

        request = parse_run_request(
            ["--propagate-annotations", "--go-ontology", "does-not-exist.obo"]
        )
        assert "go_obo" in " ".join(resolve_inputs(request).missing_inputs)

    def test_the_request_carries_all_three_stages_separately(self) -> None:
        request = parse_run_request(
            [
                "--propagate-annotations",
                "--enable-relative-inference",
                "--enable-true-path",
            ]
        )
        assert request.propagate_annotations is True
        assert request.enable_relative_inference is True
        assert request.enable_true_path is True


class TestEngagesHierarchyPredicate:
    """One shared answer to "does this run read the hierarchy?".

    Input resolution, the manifest's hierarchy_inputs record, and the
    ic_source decision must never disagree, so they all read
    RunRequest.engages_hierarchy rather than re-spelling the disjunction.
    """

    def test_a_bare_run_does_not_engage_the_hierarchy(self) -> None:
        assert parse_run_request([]).engages_hierarchy is False

    @pytest.mark.parametrize(
        "argv",
        [
            ["--enable-true-path"],
            ["--enable-relative-inference"],
            ["--propagate-annotations"],
            # The floor alone: its frequencies are estimated over the
            # propagated map, so it too must pull in the hierarchy inputs.
            ["--min-ic", "1"],
        ],
    )
    def test_each_engaging_option_flips_it(self, argv: list[str]) -> None:
        assert parse_run_request(argv).engages_hierarchy is True

    def test_min_ic_alone_requires_the_hierarchy_input(self) -> None:
        from src.runner import resolve_inputs

        request = parse_run_request(
            ["--min-ic", "1", "--go-ontology", "does-not-exist.obo"]
        )
        assert "go_obo" in " ".join(resolve_inputs(request).missing_inputs)


STAGE_FLAGS = [
    "--propagate-annotations",
    "--enable-relative-inference",
    "--enable-true-path",
]


class TestConfigurationName:
    """Every run has one of three names, decided by the three stages alone."""

    @pytest.mark.parametrize(
        "propagate, relative, true_path, expected",
        [
            (False, False, False, OVERALL_TEST),
            (True, True, True, PAPER_MODEL),
            (True, False, False, CUSTOM),
            (False, True, False, CUSTOM),
            (False, False, True, CUSTOM),
            (True, True, False, CUSTOM),
            (True, False, True, CUSTOM),
            # Relative inference plus output propagation is not the paper's
            # model: its tests are built on the unpropagated input map.
            (False, True, True, CUSTOM),
        ],
    )
    def test_all_eight_stage_mixes(
        self, propagate: bool, relative: bool, true_path: bool, expected: str
    ) -> None:
        assert (
            configuration_name(
                propagate_annotations=propagate,
                enable_relative_inference=relative,
                enable_true_path=true_path,
            )
            == expected
        )

    def test_the_names_are_spelled_as_documented(self) -> None:
        assert (OVERALL_TEST, PAPER_MODEL, CUSTOM) == (
            "overall-test",
            "paper-model",
            "custom",
        )
        assert set(CONFIGURATION_DESCRIPTIONS) == {OVERALL_TEST, PAPER_MODEL, CUSTOM}

    def test_the_no_flag_run_is_overall_test(self) -> None:
        assert parse_run_request([]).configuration == OVERALL_TEST

    def test_the_three_explicit_flags_are_the_paper_model(self) -> None:
        assert parse_run_request(STAGE_FLAGS).configuration == PAPER_MODEL

    @pytest.mark.parametrize("flag", STAGE_FLAGS)
    def test_one_stage_alone_is_custom(self, flag: str) -> None:
        assert parse_run_request([flag]).configuration == CUSTOM

    @pytest.mark.parametrize(
        "argv",
        [["--min-ic", "1"], ["--min-support", "3"], ["--disable-supra-domains"]],
    )
    def test_reporting_floors_and_other_options_do_not_change_the_name(
        self, argv: list[str]
    ) -> None:
        assert parse_run_request(argv).configuration == OVERALL_TEST
        assert parse_run_request(STAGE_FLAGS + argv).configuration == PAPER_MODEL


class TestPaperModelFlag:
    """`--paper-model` is one flag for the three stages, and nothing else."""

    def test_it_defaults_off_and_the_default_run_is_unchanged(self) -> None:
        args, _ = parse_arguments([])
        assert args.paper_model is False
        assert args.propagate_annotations is False
        assert args.enable_relative_inference is False
        assert args.enable_true_path is False

    def test_it_turns_on_exactly_the_three_stages(self) -> None:
        plain, _ = parse_arguments([])
        args, _ = parse_arguments(["--paper-model"])
        assert args.propagate_annotations is True
        assert args.enable_relative_inference is True
        assert args.enable_true_path is True
        changed = {
            key for key, value in vars(args).items() if vars(plain)[key] != value
        }
        assert changed == {
            "paper_model",
            "propagate_annotations",
            "enable_relative_inference",
            "enable_true_path",
        }
        # In particular the IC floor is separate: it is not part of the name.
        assert args.min_ic == 0.0

    def test_it_is_the_same_request_as_the_three_flags(self) -> None:
        assert parse_run_request(["--paper-model"]) == parse_run_request(STAGE_FLAGS)
        assert parse_run_request(["--paper-model"]).configuration == PAPER_MODEL

    @pytest.mark.parametrize("flag", STAGE_FLAGS)
    def test_repeating_a_stage_flag_alongside_it_is_allowed(self, flag: str) -> None:
        """Redundant, not an error: no flag can turn a stage back off."""
        assert parse_run_request(["--paper-model", flag]) == parse_run_request(
            ["--paper-model"]
        )

    def test_it_requires_the_hierarchy_input(self) -> None:
        from src.runner import resolve_inputs

        request = parse_run_request(
            ["--paper-model", "--go-ontology", "does-not-exist.obo"]
        )
        assert "go_obo" in " ".join(resolve_inputs(request).missing_inputs)

    @pytest.mark.parametrize("ontology", ["go", "ec", "reactome", "doid"])
    def test_hierarchical_ontologies_are_accepted(self, ontology: str) -> None:
        assert (
            parse_run_request(["--paper-model", "--ontology", ontology]).configuration
            == PAPER_MODEL
        )

    @pytest.mark.parametrize("ontology", ["disease", "complex", "rhea"])
    def test_a_flat_vocabulary_is_rejected_by_name(
        self, ontology: str, capsys: pytest.CaptureFixture
    ) -> None:
        """Fails at parse time, and the message names the flag that was passed."""
        with pytest.raises(SystemExit) as excinfo:
            parse_arguments(["--paper-model", "--ontology", ontology])
        assert excinfo.value.code == 2
        message = capsys.readouterr().err
        assert "--paper-model is not available" in message
        assert f"--ontology {ontology}" in message

    def test_help_names_both_configurations(self) -> None:
        help_text = build_argument_parser().format_help()
        assert "--paper-model" in help_text
        assert OVERALL_TEST in help_text
        assert PAPER_MODEL in help_text
        assert "the overall" in help_text and "Fisher test alone" in help_text
        # "baseline" means the CAFA naive predictor in this project's documents.
        assert "baseline" not in help_text.lower()

    def test_it_leaves_the_fdr_threshold_alone_and_its_help_says_so(self) -> None:
        """The paper's stages, not the paper's threshold (0.001)."""
        plain, _ = parse_arguments([])
        args, parser = parse_arguments(["--paper-model"])
        assert args.fdr_threshold == plain.fdr_threshold == 0.01
        flag_help = next(
            action.help for action in parser._actions if action.dest == "paper_model"
        )
        assert "--fdr-threshold keeps its default of 0.01" in flag_help
