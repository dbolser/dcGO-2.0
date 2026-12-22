"""Unit tests for the ablation ladder's pure parts (VALIDATION_PLAN §4).

The driver's I/O is deliberately untested (it needs a 90-minute pipeline run and
an 8 GB GAF); what is testable — and what a reviewer would actually challenge —
is the selection-stage accounting, because the review's specific objection was
that IC thresholds silently change the evaluation cohort.
"""

import importlib.util
import json
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.unit

_ROOT = Path(__file__).resolve().parents[2]


def _load(name):
    spec = importlib.util.spec_from_file_location(
        name, _ROOT / "validation" / f"{name}.py"
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


tb = _load("temporal_benchmark")
ab = _load("ablation")


IC = {"GO:generic": 0.5, "GO:mid": 2.5, "GO:rare": 6.0}

T0 = {"P1": {"GO:generic"}, "P2": {"GO:mid"}}
T1 = {"P3": {"GO:generic"}, "P4": {"GO:rare"}, "P5": {"GO:mid"}}

BENCH_ALL = {
    "BP": {"P3": {"GO:generic"}, "P4": {"GO:rare"}, "P5": {"GO:mid"}},
    "MF": {},
    "CC": {},
}
# P5 has no InterPro domain, so it never reaches the scored cohort.
BENCH_DOM = {
    "BP": {"P3": {"GO:generic"}, "P4": {"GO:rare"}},
    "MF": {},
    "CC": {},
}


def _rows(**kwargs):
    return ab.selection_stage_counts(
        T0,
        T1,
        ["P1", "P2", "P3", "P4"],
        BENCH_ALL,
        BENCH_DOM,
        IC,
        [0.0, 2.0, 4.0],
        **kwargs,
    )


class TestLadder:
    def test_every_rung_after_the_first_declares_its_parent(self):
        names = {r.name for r in ab.LADDER}
        assert ab.LADDER[0].parent is None
        for rung in ab.LADDER[1:]:
            assert rung.parent in names, rung.name

    def test_rung_names_are_unique(self):
        names = [r.name for r in ab.LADDER]
        assert len(names) == len(set(names))

    def test_output_propagation_rungs_read_the_propagated_file(self, tmp_path):
        by_name = {r.name: r for r in ab.LADDER}
        assert (
            ab.rung_prediction_file(tmp_path, by_name["supra_output"]).name
            == "domain_go_annotations_propagated.tsv"
        )
        assert (
            ab.rung_prediction_file(tmp_path, by_name["supra"]).name
            == "domain_go_associations_significant.tsv"
        )

    def test_non_default_domain_key_is_baked_into_the_stem(self, tmp_path):
        """SSF runs write domain_ssf_go_* files, mirroring run_dcgo_human."""
        by_name = {r.name: r for r in ab.LADDER}
        assert (
            ab.rung_prediction_file(tmp_path, by_name["supra"], "ssf").name
            == "domain_ssf_go_associations_significant.tsv"
        )
        assert (
            ab.rung_prediction_file(tmp_path, by_name["supra_output"], "ssf").name
            == "domain_ssf_go_annotations_propagated.tsv"
        )

    def test_every_factorial_configuration_is_a_separate_pipeline_run(self):
        run_dirs = [r.run_dir for r in ab.LADDER]
        assert len(run_dirs) == len(set(run_dirs))

    def test_component_edges_change_exactly_one_stage(self):
        stages = {
            "supra": frozenset(),
            "supra_input": frozenset({"input"}),
            "supra_relative": frozenset({"relative"}),
            "supra_output": frozenset({"output"}),
            "supra_input_relative": frozenset({"input", "relative"}),
            "supra_input_output": frozenset({"input", "output"}),
            "supra_relative_output": frozenset({"relative", "output"}),
            "full": frozenset({"input", "relative", "output"}),
        }
        for method_a, method_b in ab.COMPONENT_EDGES[1:]:
            assert len(stages[method_a] ^ stages[method_b]) == 1


# leaf and leaf2 under mid; other on its own. All BP.
ANCESTORS = {
    "GO:leaf": {"GO:mid", tb.BP_ROOT},
    "GO:leaf2": {"GO:mid", tb.BP_ROOT},
    "GO:mid": {tb.BP_ROOT},
    "GO:other": {tb.BP_ROOT},
}


def _ancestors(term):
    return ANCESTORS.get(term, set())


class _Association:
    """What ``src.hierarchy.propagate_via_ancestors`` reads off an association."""

    def __init__(self, domain, go_term, p_value, q_value, hyper_score):
        self.domain, self.go_term = domain, go_term
        self.p_value, self.q_value, self.hyper_score = p_value, q_value, hyper_score


def _write_pipeline_run(directory, associations):
    """One run's two files, formatted as ``run_dcgo_human.py`` writes them, the
    propagated one built by the pipeline's own True Path engine."""
    from src.hierarchy import propagate_via_ancestors

    directory.mkdir(parents=True, exist_ok=True)
    with open(directory / "domain_go_associations_significant.tsv", "w") as f:
        f.write("domain\tgo_term\tp_value\tadj_p_value\thyper_score\n")
        for a in associations:
            f.write(
                f"{a.domain}\t{a.go_term}\t{a.p_value:.6e}\t{a.q_value:.6e}\t"
                f"{a.hyper_score:.2f}\n"
            )
    with open(directory / "domain_go_annotations_propagated.tsv", "w") as f:
        f.write(
            "domain\tgo_term\tq_value\tassociation_score\tannotation_type\t"
            "direct_source_term\n"
        )
        for ann in propagate_via_ancestors(associations, _ancestors):
            f.write(
                f"{ann.domain}\t{ann.go_term}\t{ann.q_value:.6e}\t"
                f"{ann.association_score:.2f}\t{ann.annotation_type}\t"
                f"{ann.direct_source_term}\n"
            )


# h-score and q-value disagree on purpose: D1's leaf has the best q but the
# weakest h-score, so a transfer fed the wrong column gives another answer.
RUN = [
    _Association("D1", "GO:leaf", 1e-12, 1e-9, 2.004),
    _Association("D1", "GO:leaf2", 1e-7, 1e-5, 12.3456),
    _Association("D2", "GO:mid", 1e-6, 1e-4, 3.14159),
    _Association("D2", "GO:other", 1e-5, 1e-3, 7.891),
    _Association("D1,D2", "GO:leaf2", 1e-4, 5e-3, 20.005),
]
ARCHITECTURES = {"P1": ["D1", "D2", "D1,D2"], "P2": ["D1"], "P3": ["D2", "D2"]}


def _benchmark_inputs():
    return ab.BenchmarkInputs(
        get_ancestors=_ancestors,
        term_aspect={term: "BP" for term in ANCESTORS} | {tb.BP_ROOT: "BP"},
        alt_id_map={},
        replaced_by_map={},
        t0_map={},
        t1_exp_map={},
        protein_domains=ARCHITECTURES,
        cohort_proteins=set(ARCHITECTURES),
        benchmark_all={},
        benchmark={},
        eval_proteins=set(ARCHITECTURES),
        ic={},
        term_freq={"GO:mid": 0.5},
    )


class TestTransferScore:
    BY_NAME = {r.name: r for r in ab.LADDER}

    def test_the_primary_score_is_the_h_score_in_both_files(self):
        primary = ab.TRANSFER_SCORES[ab.PRIMARY_SCORE]
        assert primary.name == "h-score"
        assert primary.column(self.BY_NAME["supra"]) == "hyper_score"
        assert primary.column(self.BY_NAME["supra_output"]) == "association_score"
        # Both columns are ones the loader treats as the h-score.
        assert {primary.associations, primary.propagated} == set(tb.H_SCORE_COLUMNS)

    def test_the_sensitivity_score_is_neg_log10_q_in_both_files(self):
        sensitivity = ab.TRANSFER_SCORES[ab.SENSITIVITY_SCORE]
        assert sensitivity.name == "-log10(q)"
        assert sensitivity.column(self.BY_NAME["supra"]) == "adj_p_value"
        assert sensitivity.column(self.BY_NAME["supra_output"]) == "q_value"

    def test_a_rung_loads_on_the_h_score_unless_told_otherwise(self, tmp_path):
        _write_pipeline_run(tmp_path, RUN)
        direct = tmp_path / "domain_go_associations_significant.tsv"
        rung = self.BY_NAME["supra"]
        assert ab.load_rung_scores(direct, rung)["D1"] == {
            "GO:leaf": 2.0,
            "GO:leaf2": 12.35,
        }
        assert ab.load_rung_scores(direct, rung, "q")["D1"] == pytest.approx(
            {"GO:leaf": 9.0, "GO:leaf2": 5.0}
        )

    @pytest.mark.parametrize("score", sorted(ab.TRANSFER_SCORES))
    def test_a_runs_two_files_transfer_identically(self, tmp_path, score):
        # The propagated file is the profile the transfer derives from the
        # significant table, so output propagation moves no protein score.
        _write_pipeline_run(tmp_path, RUN)
        predictions = [
            tb.transfer_predictions_pscore(
                ARCHITECTURES,
                ab.load_rung_scores(
                    ab.rung_prediction_file(tmp_path.parent, rung), rung, score
                ),
                _ancestors,
            )
            for rung in (
                ab.Rung("direct", "", "", tmp_path.name, "associations", None),
                ab.Rung("output", "", "", tmp_path.name, "propagated", None),
            )
        ]
        assert predictions[0] == predictions[1]
        assert set(predictions[0]) == set(ARCHITECTURES)


class TestBuildMethods:
    @pytest.fixture
    def run_root(self, tmp_path):
        for rung in ab.LADDER:
            _write_pipeline_run(tmp_path / rung.run_dir, RUN)
        return tmp_path

    def test_every_rung_is_transferred_on_the_h_score(self, run_root):
        methods, provenance, rung_scores = ab.build_methods(
            run_root, _benchmark_inputs()
        )
        by_rung = {row["rung"]: row for row in provenance}
        for rung in ab.LADDER:
            column = "association_score" if rung.kind == "propagated" else "hyper_score"
            assert by_rung[rung.name]["score"] == "h-score"
            assert by_rung[rung.name]["score_column"] == column
            # P2 carries D1 alone: leaf2 (h 12.35) leads leaf (h 2.00).
            assert methods[rung.name]["P2"] == pytest.approx(
                {"GO:leaf": 0.0, "GO:leaf2": 1.0, "GO:mid": 1.0}
            )
        # The permutation null shuffles the scores the rung was transferred on.
        assert rung_scores["supra"]["D1"]["GO:leaf2"] == 12.35

    def test_neg_log10_q_is_scored_beside_every_rung(self, run_root):
        methods, provenance, _ = ab.build_methods(run_root, _benchmark_inputs())
        by_rung = {row["rung"]: row for row in provenance}
        assert set(methods) == (
            {r.name for r in ab.LADDER}
            | {f"{r.name}__q" for r in ab.LADDER}
            | {"naive"}
        )
        for rung in ab.LADDER:
            column = "q_value" if rung.kind == "propagated" else "adj_p_value"
            assert by_rung[f"{rung.name}__q"]["score"] == "-log10(q)"
            assert by_rung[f"{rung.name}__q"]["score_column"] == column
            # On q the order within D1 flips: leaf (q 1e-9) leads leaf2 (1e-5).
            assert methods[f"{rung.name}__q"]["P2"] == pytest.approx(
                {"GO:leaf": 1.0, "GO:leaf2": 0.0, "GO:mid": 1.0}
            )

    def test_output_rungs_duplicate_their_parent_when_the_runs_agree(self, run_root):
        methods, _, _ = ab.build_methods(run_root, _benchmark_inputs())
        for output, parent in (
            ("supra_output", "supra"),
            ("supra_input_output", "supra_input"),
            ("supra_relative_output", "supra_relative"),
            ("full", "supra_input_relative"),
        ):
            assert methods[output] == methods[parent]
            assert methods[f"{output}__q"] == methods[f"{parent}__q"]

    def test_a_table_scored_on_q_alone_can_be_rebuilt(self, run_root):
        methods, provenance, rung_scores = ab.build_methods(
            run_root, _benchmark_inputs(), score="q"
        )
        assert set(methods) == {r.name for r in ab.LADDER} | {"naive"}
        # The provenance table says so: the score, and the column of each
        # rung's own file it was read from.
        by_rung = {row["rung"]: row for row in provenance}
        assert set(by_rung) == set(methods)
        for rung in ab.LADDER:
            column = "q_value" if rung.kind == "propagated" else "adj_p_value"
            assert by_rung[rung.name]["score"] == "-log10(q)"
            assert by_rung[rung.name]["score_column"] == column
            assert by_rung[rung.name]["label"] == rung.label
        assert methods["supra"]["P2"] == pytest.approx(
            {"GO:leaf": 1.0, "GO:leaf2": 0.0, "GO:mid": 1.0}
        )
        # The permutation null shuffles -log10(q), not the h-score.
        assert rung_scores["supra"]["D1"] == pytest.approx(
            {"GO:leaf": 9.0, "GO:leaf2": 5.0}
        )

    def test_a_run_on_the_old_h_score_scale_is_refused(self, run_root):
        legacy = [
            _Association("D1", "GO:leaf", 1e-12, 1e-9, 100.0),
            _Association("D1", "GO:leaf2", 1e-7, 1e-5, 70.0),
        ]
        _write_pipeline_run(run_root / "full", legacy)
        with pytest.raises(ValueError, match="old 1-100 scale") as refusal:
            ab.build_methods(run_root, _benchmark_inputs())
        # The way out is an option every driver built on build_methods has,
        # not temporal_benchmark.py's --score-column.
        assert "--score q" in str(refusal.value)
        assert "--score-column" not in str(refusal.value)
        # Its q-values are still usable.
        methods, _, _ = ab.build_methods(run_root, _benchmark_inputs(), score="q")
        assert methods["full"]["P2"] == pytest.approx(
            {"GO:leaf": 1.0, "GO:leaf2": 0.0, "GO:mid": 1.0}
        )

    def test_provenance_records_each_rungs_fdr_threshold(self, run_root):
        for rung in ab.LADDER[:-1]:
            _write_manifest(run_root, rung, fdr_threshold=0.001)
        _, provenance, _ = ab.build_methods(run_root, _benchmark_inputs())
        by_rung = {row["rung"]: row["fdr_threshold"] for row in provenance}
        assert by_rung["single"] == by_rung["single__q"] == "0.001"
        # "full" has no manifest: said, not left blank or guessed.
        assert by_rung["full"] == by_rung["full__q"] == "not recorded"
        assert by_rung["naive"] == "-"


#: How run_dcgo_human.py forms supra-domains by default, as it records it. A
#: manifest that records none of these was made the old way (contiguous
#: windows over every entry) and is refused by the evaluator.
SUPRA_DEFAULTS = {
    "supra_mode": "bag",
    "supra_source": "pfam",
    "supra_duplicates": "drop",
}


def _write_manifest(root, rung, inputs=(), **params):
    (root / rung.run_dir).mkdir(parents=True, exist_ok=True)
    (root / rung.run_dir / "run_manifest_go.json").write_text(
        json.dumps({"parameters": {**SUPRA_DEFAULTS, **params}, "inputs": list(inputs)})
    )


class TestTableScore:
    """Which --score reproduces a metrics table is readable off the table."""

    Q_ERA = ["single", "single__p", "supra", "supra__p", "full", "naive"]
    TODAY = ["single", "single__q", "supra", "supra__q", "full", "full__q", "naive"]

    def test_only_a_table_scored_on_the_h_score_has_q_rows(self):
        assert ab.table_score(self.TODAY) == "h"
        assert ab.table_score(self.Q_ERA) == "q"
        # What --score q writes today: bare rung names, nothing beside them.
        assert ab.table_score(["single", "supra", "full", "naive"]) == "q"

    def test_build_methods_writes_the_layout_it_is_read_back_as(self, tmp_path):
        for rung in ab.LADDER:
            _write_pipeline_run(tmp_path / rung.run_dir, RUN)
        for score in sorted(ab.TRANSFER_SCORES):
            methods, _, _ = ab.build_methods(tmp_path, _benchmark_inputs(), score=score)
            assert ab.table_score(methods) == score

    def test_the_matching_score_is_no_problem(self):
        table = Path("validation/ablation_metrics.tsv")
        assert ab.score_choice_problem(self.Q_ERA, "q", table) is None
        assert ab.score_choice_problem(self.TODAY, "h", table) is None

    @pytest.mark.parametrize(
        "methods, chosen, right", [(Q_ERA, "h", "q"), (TODAY, "q", "h")]
    )
    def test_the_wrong_score_names_the_option_and_the_right_value(
        self, methods, chosen, right
    ):
        table = Path("validation/ablation_metrics.tsv")
        problem = ab.score_choice_problem(methods, chosen, table)
        assert problem is not None
        assert str(table) in problem
        assert problem.endswith(f"pass --score {right}")


class TestFdrThresholds:
    """Rungs cut at different FDR thresholds are not one ablation."""

    def test_each_rungs_recorded_threshold_is_read(self, tmp_path):
        single, supra, third = ab.LADDER[:3]
        _write_manifest(tmp_path, single, fdr_threshold=0.01)
        _write_manifest(tmp_path, supra)  # a manifest that records none
        assert ab.recorded_fdr_thresholds(tmp_path, [single, supra, third]) == {
            single.name: 0.01,
            supra.name: None,
            third.name: None,  # no manifest
        }

    def test_one_shared_threshold_is_no_problem(self):
        assert ab.fdr_threshold_mismatches({"single": 0.01, "supra": 0.01}) == []
        assert ab.fdr_threshold_mismatches({}) == []

    def test_differing_thresholds_name_the_rungs_and_values(self):
        problems = ab.fdr_threshold_mismatches(
            {"single": 0.01, "supra": 0.01, "full": 0.001}
        )
        assert problems == [
            "rungs were trained at different FDR thresholds: "
            "0.001 (full); 0.01 (single, supra)"
        ]

    def test_thresholds_are_spelled_exactly(self, tmp_path):
        # A six-significant-figure format printed these two as one value, in
        # the refusal and in the provenance table alike.
        near = {"single": 0.0123456789, "supra": 0.0123456788}
        (problem,) = ab.fdr_threshold_mismatches(near)
        assert "0.0123456788 (supra); 0.0123456789 (single)" in problem
        for rung in ab.LADDER:
            _write_pipeline_run(tmp_path / rung.run_dir, RUN)
            _write_manifest(tmp_path, rung, fdr_threshold=0.0123456789)
        _, provenance, _ = ab.build_methods(tmp_path, _benchmark_inputs())
        assert {row["fdr_threshold"] for row in provenance} == {"0.0123456789", "-"}

    def test_an_unrecorded_threshold_is_not_a_mismatch(self):
        # As for every other setting a manifest does not record.
        assert ab.fdr_threshold_mismatches({"single": 0.01, "supra": None}) == []

    def test_the_evaluation_refuses_rungs_at_different_thresholds(self, tmp_path):
        for rung in ab.LADDER:
            _write_manifest(
                tmp_path, rung, fdr_threshold=0.001 if rung.name == "full" else 0.01
            )
        problems = ab.run_setting_mismatches(tmp_path, ab.LADDER, {})
        assert len(problems) == 1
        assert "0.001 (full)" in problems[0]
        assert "0.01 (single, supra, " in problems[0]

    def test_rungs_at_one_threshold_pass(self, tmp_path):
        for rung in ab.LADDER:
            _write_manifest(tmp_path, rung, fdr_threshold=0.001)
        assert ab.run_setting_mismatches(tmp_path, ab.LADDER, {}) == []


class TestDocstring:
    def test_supra_domains_are_described_as_the_mode_that_is_scored(self):
        """The evaluator scores bag-mode runs only (SUPRA_MODE): unordered
        combinations, not the contiguous windows of --supra-mode contiguous."""
        assert ab.SUPRA_MODE == "bag"
        assert "contiguous" not in ab.__doc__
        assert "unordered combination" in ab.__doc__


class TestSelectionStageCounts:
    def test_reports_the_input_stages(self):
        rows = {r["stage"]: r for r in _rows() if r["aspect"] == "-"}
        assert rows["t0_annotated_proteins"]["n_proteins"] == 2
        assert rows["t1_experimental_proteins"]["n_proteins"] == 3
        assert rows["proteins_with_domains"]["n_proteins"] == 4

    def test_shows_the_proteins_lost_to_the_has_a_domain_filter(self):
        rows = _rows()
        candidates = next(
            r
            for r in rows
            if r["stage"] == "no_knowledge_candidates" and r["aspect"] == "BP"
        )
        scored = next(
            r
            for r in rows
            if r["stage"] == "no_knowledge_with_domains" and r["aspect"] == "BP"
        )
        assert candidates["n_proteins"] == 3
        assert scored["n_proteins"] == 2  # P5 has no domains

    def test_ic_floors_change_the_cohort_and_that_is_reported(self):
        """The whole point of this ledger: IC>=0 and IC>=4 are different proteins."""
        rows = [
            r
            for r in _rows()
            if r["stage"] == "cohort_at_ic_floor" and r["aspect"] == "BP"
        ]
        by_floor = {r["min_ic"]: r for r in rows}
        assert by_floor["0"]["n_proteins"] == 2  # P3 (generic) + P4 (rare)
        assert by_floor["2"]["n_proteins"] == 1  # P3's only term drops out
        assert by_floor["4"]["n_proteins"] == 1  # only P4's GO:rare survives
        # ...and the ledger says how much of the IC>=0 cohort each floor loses.
        assert by_floor["0"]["n_dropped_vs_ic0"] == 0
        assert by_floor["4"]["n_dropped_vs_ic0"] == 1
        assert by_floor["4"]["pct_of_ic0"] == pytest.approx(50.0)

    def test_one_row_per_aspect_and_floor(self):
        rows = [r for r in _rows() if r["stage"] == "cohort_at_ic_floor"]
        assert len(rows) == 3 * 3  # BP/MF/CC x three floors

    def test_cohort_proteins_without_transfer_architectures_are_counted(self):
        # A cohort fixed by another protein2ipr: P4 has no domain in the one
        # the transfer step reads, so it is scored with no prediction.
        rows = _rows(transfer_proteins=["P1", "P2", "P3"])
        missing = {
            r["aspect"]: r["n_proteins"]
            for r in rows
            if r["stage"] == "no_knowledge_without_transfer_architectures"
        }
        assert missing == {"BP": 1, "MF": 0, "CC": 0}

    def test_the_cohort_and_transfer_files_are_counted_separately(self):
        # The domain row is the cohort file's; the transfer file gets its own.
        rows = {
            r["stage"]: r
            for r in _rows(transfer_proteins=["P1", "P2", "P3"])
            if r["aspect"] == "-"
        }
        assert rows["proteins_with_domains"]["n_proteins"] == 4
        assert "--cohort-interpro" in rows["proteins_with_domains"]["note"]
        assert rows["transfer_proteins_with_domains"]["n_proteins"] == 3

    def test_no_transfer_row_when_the_cohort_is_the_transfer_file(self):
        stages = {r["stage"] for r in _rows()}
        assert "no_knowledge_without_transfer_architectures" not in stages
        assert "transfer_proteins_with_domains" not in stages

    def test_empty_aspects_are_still_reported_as_zero(self):
        rows = [
            r
            for r in _rows()
            if r["stage"] == "no_knowledge_with_domains" and r["aspect"] == "MF"
        ]
        assert rows[0]["n_proteins"] == 0


class TestAssociationCount:
    def test_excludes_the_header(self, tmp_path):
        path = tmp_path / "assoc.tsv"
        path.write_text("domain\tgo_term\n" + "IPR1\tGO:1\n" * 5)
        assert ab.association_count(path) == 5

    def test_header_only_file_is_zero(self, tmp_path):
        path = tmp_path / "assoc.tsv"
        path.write_text("domain\tgo_term\n")
        assert ab.association_count(path) == 0

    def test_empty_file_is_zero(self, tmp_path):
        path = tmp_path / "assoc.tsv"
        path.write_text("")
        assert ab.association_count(path) == 0


class TestRunSettingMismatches:
    def _write(self, root, rung, inputs=(), **params):
        """A run manifest of today; ``key=None`` leaves that parameter out."""
        params = {
            k: v for k, v in {**SUPRA_DEFAULTS, **params}.items() if v is not None
        }
        (root / rung.run_dir).mkdir(parents=True, exist_ok=True)
        (root / rung.run_dir / "run_manifest_go.json").write_text(
            json.dumps({"parameters": params, "inputs": list(inputs)})
        )

    @staticmethod
    def _domains(sha256, gaf_sha256="f" * 64):
        return [
            {"role": "domain_annotations", "sha256": sha256},
            {"role": "gaf", "sha256": gaf_sha256},
        ]

    def test_matching_runs_pass(self, tmp_path):
        # An ssf run records the source in force there: all.
        for rung in ab.LADDER:
            self._write(
                tmp_path,
                rung,
                evidence_filter="all",
                domain_key="ssf",
                supra_source="all",
            )
        expected = {"evidence_filter": "all", "domain_key": "ssf"}
        assert ab.run_setting_mismatches(tmp_path, ab.LADDER, expected) == []

    def test_a_run_made_under_another_source_rule_is_refused(self, tmp_path):
        # The evaluator gives a target protein the combinations its own
        # --supra-source forms; they must be the ones training formed.
        rung = ab.LADDER[0]
        self._write(tmp_path, rung, domain_key="interpro", supra_source="all")
        assert ab.run_setting_mismatches(tmp_path, [rung], {}) == [
            f"{rung.name}: run supra_source=all, evaluator pfam"
        ]
        told = {"domain_key": "interpro", "supra_source": "all"}
        assert ab.run_setting_mismatches(tmp_path, [rung], told) == []

    def test_a_run_from_before_the_source_rule_is_an_all_run(self, tmp_path):
        """The committed cells' rungs: supra_mode recorded, the source not.
        Refused under the default, scored with --supra-source all."""
        rung = ab.LADDER[0]
        self._write(tmp_path, rung, supra_source=None, supra_duplicates=None)
        assert ab.run_setting_mismatches(tmp_path, [rung], {}) == [
            f"{rung.name}: run supra_source=all (not recorded: the run "
            "predates the option), evaluator pfam"
        ]
        assert (
            ab.run_setting_mismatches(tmp_path, [rung], {"supra_source": "all"}) == []
        )

    def test_a_run_from_before_supra_modes_was_contiguous(self, tmp_path):
        """Not skipped as unrecorded: its keys are positional windows, which
        the bag-mode architectures rebuilt here do not match."""
        rung = ab.LADDER[0]
        self._write(
            tmp_path, rung, supra_mode=None, supra_source=None, supra_duplicates=None
        )
        problems = ab.run_setting_mismatches(tmp_path, [rung], {"supra_source": "all"})
        assert problems == [
            f"{rung.name}: run supra_mode=contiguous (not recorded: the run "
            "predates the option), evaluator bag"
        ]

    def test_the_duplicate_rule_is_not_the_evaluators_business(self, tmp_path):
        """Scoring looks a target protein's features up in the rung's table;
        whether training tested the repeats does not change the lookup."""
        rung = ab.LADDER[0]
        self._write(tmp_path, rung, supra_duplicates="keep")
        assert ab.run_setting_mismatches(tmp_path, [rung], {}) == []

    def test_evidence_filter_mismatch_is_reported(self, tmp_path):
        # The bug this guards: an IEA-trained cell scored with a manual-evidence cohort.
        rung = ab.LADDER[0]
        self._write(tmp_path, rung, evidence_filter="all", domain_key="interpro")
        problems = ab.run_setting_mismatches(
            tmp_path, [rung], {"evidence_filter": "manual"}
        )
        assert problems == [f"{rung.name}: run evidence_filter=all, evaluator manual"]

    def test_a_non_bag_supra_mode_run_is_refused(self, tmp_path):
        # The evaluator rebuilds bag-mode supra-domains; a contiguous run's
        # ordered keys would not match them, so it must not be scored.
        rung = ab.LADDER[0]
        self._write(tmp_path, rung, supra_mode="contiguous")
        problems = ab.run_setting_mismatches(tmp_path, [rung], {})
        assert problems == [f"{rung.name}: run supra_mode=contiguous, evaluator bag"]

    def test_runs_without_a_manifest_are_skipped(self, tmp_path):
        assert (
            ab.run_setting_mismatches(
                tmp_path, ab.LADDER, {"evidence_filter": "manual"}
            )
            == []
        )

    def test_protein2ipr_mismatch_is_reported(self, tmp_path):
        # The bug this guards: t0-trained associations transferred through
        # today's architectures (or the reverse).
        rung = ab.LADDER[0]
        self._write(tmp_path, rung, inputs=self._domains("a" * 64))
        problems = ab.run_setting_mismatches(
            tmp_path, [rung], {}, input_sha256={"domain_annotations": "b" * 64}
        )
        assert problems == [
            f"{rung.name}: run protein2ipr sha256={'a' * 64}, evaluator {'b' * 64}"
        ]

    def test_training_gaf_mismatch_is_reported(self, tmp_path):
        # The bug this guards: a committed command replayed without --gaf reads
        # the current GAF at the default path — the held-out labels.
        rung = ab.LADDER[0]
        self._write(tmp_path, rung, inputs=self._domains("a" * 64, "c" * 64))
        problems = ab.run_setting_mismatches(
            tmp_path,
            [rung],
            {},
            input_sha256={"domain_annotations": "a" * 64, "gaf": "d" * 64},
        )
        assert problems == [
            f"{rung.name}: run GAF sha256={'c' * 64}, evaluator {'d' * 64}"
        ]

    def test_matching_inputs_pass(self, tmp_path):
        for rung in ab.LADDER:
            self._write(tmp_path, rung, inputs=self._domains("a" * 64))
        given = {"domain_annotations": "a" * 64, "gaf": "f" * 64}
        assert (
            ab.run_setting_mismatches(tmp_path, ab.LADDER, {}, input_sha256=given) == []
        )

    def test_protein2ipr_is_checked_only_when_given(self, tmp_path):
        rung = ab.LADDER[0]
        self._write(tmp_path, rung, inputs=self._domains("a" * 64))
        assert ab.run_setting_mismatches(tmp_path, [rung], {}) == []

    def test_a_manifest_without_domain_annotations_is_not_checked(self, tmp_path):
        rung = ab.LADDER[0]
        self._write(tmp_path, rung)
        assert (
            ab.run_setting_mismatches(
                tmp_path, [rung], {}, input_sha256={"domain_annotations": "b" * 64}
            )
            == []
        )


class TestTrainingInputs:
    """A cell trained on another universe than it is scored on (all species,
    scored on human proteins) names its training files apart."""

    BASE = ["--t0-gaf", "human_t0.gaf.gz", "--t1-gaf", "human_t1.gaf.gz"]
    BASE += ["--interpro", "human_t0.dat.gz"]

    WIDE = ["--training-interpro", "wide.dat.gz", "--training-gaf", "wide.gaf.gz"]

    @staticmethod
    def _files(argv):
        return ab.EvaluationFiles.from_args(ab.build_parser().parse_args(argv))

    @staticmethod
    def _sha(path):
        return f"sha:{path}"

    def test_by_default_training_read_the_evaluation_files(self):
        files = self._files(self.BASE)
        assert files.training_interpro == Path("human_t0.dat.gz")
        assert files.training_gaf == Path("human_t0.gaf.gz")
        assert files.cohort == Path("human_t0.dat.gz")
        used = files.inputs_used(self._sha)
        assert ab.EvaluationFiles.manifest_sha256(used) == {
            "domain_annotations": "sha:human_t0.dat.gz",
            "gaf": "sha:human_t0.gaf.gz",
        }

    def test_training_files_are_checked_apart_from_the_evaluation(self):
        argv = [*self.BASE, *self.WIDE, "--evidence-filter", "manual_htp"]
        argv += ["--cohort-interpro", "cohort.dat.gz"]
        argv += ["--interpro2go-t0", "i2g_t0", "--interpro2go-t1", "i2g_t1"]
        args = ab.build_parser().parse_args(argv)
        files = ab.EvaluationFiles.from_args(args)
        # The evaluation keeps its own files: transfer, cohort, t0/t1, GO.
        assert files.interpro == Path("human_t0.dat.gz")
        assert files.cohort_interpro == Path("cohort.dat.gz")
        assert files.t0_gaf == Path("human_t0.gaf.gz")
        assert args.evidence_filter == "manual_htp"
        used = files.inputs_used(self._sha)
        assert used["interpro_sha256"] == "sha:human_t0.dat.gz"
        assert used["t0_gaf_sha256"] == "sha:human_t0.gaf.gz"
        assert used["cohort_interpro_sha256"] == "sha:cohort.dat.gz"
        assert used["interpro2go_t0_sha256"] == "sha:i2g_t0"
        assert used["interpro2go_t1_sha256"] == "sha:i2g_t1"
        assert used["go_ontology_file"] == str(args.go_ontology)
        # The rung manifests are checked against the training files only.
        assert ab.EvaluationFiles.manifest_sha256(used) == {
            "domain_annotations": "sha:wide.dat.gz",
            "gaf": "sha:wide.gaf.gz",
        }
        assert set(files.paths()) >= {Path("wide.gaf.gz"), Path("i2g_t1")}

    def test_each_file_is_hashed_once(self):
        calls = []
        self._files(self.BASE).inputs_used(lambda p: calls.append(p) or "x")
        assert len(calls) == len(set(calls))

    def test_without_interpro2go_no_columns_are_recorded_for_it(self):
        used = self._files(self.BASE).inputs_used(self._sha)
        assert not [key for key in used if key.startswith("interpro2go")]

    def test_a_rung_trained_on_the_training_files_passes(self, tmp_path):
        rung = ab.LADDER[0]
        manifest = tmp_path / rung.run_dir / "run_manifest_go.json"
        manifest.parent.mkdir(parents=True)
        manifest.write_text(
            json.dumps(
                {
                    "parameters": {"evidence_filter": "manual"},
                    "inputs": [
                        {"role": "domain_annotations", "sha256": "wide-ipr"},
                        {"role": "gaf", "sha256": "wide-gaf"},
                    ],
                }
            )
        )
        expected = {"evidence_filter": "manual", "supra_source": "all"}
        trained = {"domain_annotations": "wide-ipr", "gaf": "wide-gaf"}
        human = {"domain_annotations": "human-ipr", "gaf": "human-gaf"}
        assert not [
            p
            for p in ab.run_setting_mismatches(tmp_path, [rung], expected, trained)
            if "sha256" in p
        ]
        problems = ab.run_setting_mismatches(tmp_path, [rung], expected, human)
        assert sum("sha256" in p for p in problems) == 2


class TestTrainingInputProblems:
    """Training files named apart are still tied to t0."""

    BASE = TestTrainingInputs.BASE

    @staticmethod
    def _problems(argv, dates, sources):
        files = TestTrainingInputs._files(argv)
        return ab.training_input_problems(
            files, lambda p: dates.get(str(p)), lambda p: sources.get(str(p))
        )

    def test_the_human_cell_needs_no_check(self):
        assert self._problems(self.BASE, {}, {}) == []

    def test_same_release_and_no_later_date_passes(self):
        dates = {
            "wide.gaf.gz": "2021-04-21 13:14",
            "human_t0.gaf.gz": "2021-04-21 13:14",
        }
        sources = {"wide.dat.gz": "ipr85", "human_t0.dat.gz": "ipr85"}
        assert (
            self._problems([*self.BASE, *TestTrainingInputs.WIDE], dates, sources) == []
        )

    def test_a_training_gaf_after_t0_is_refused(self):
        dates = {
            "wide.gaf.gz": "2021-11-09 10:00",
            "human_t0.gaf.gz": "2021-04-21 13:14",
        }
        argv = [*self.BASE, "--training-gaf", "wide.gaf.gz"]
        (problem,) = self._problems(argv, dates, {})
        assert "after the t0 GAF" in problem

    def test_an_undated_gaf_is_refused(self):
        argv = [*self.BASE, "--training-gaf", "wide.gaf.gz"]
        (problem,) = self._problems(argv, {"human_t0.gaf.gz": "2021-04-21"}, {})
        assert "no date-generated in wide.gaf.gz" in problem

    def test_transfer_architectures_from_another_release_are_refused(self):
        # A hand-run evaluation pointing --interpro at the current release.
        argv = [*self.BASE, "--training-interpro", "wide.dat.gz"]
        sources = {"wide.dat.gz": "ipr85", "human_t0.dat.gz": "current"}
        (problem,) = self._problems(argv, {}, sources)
        assert "different protein2ipr files" in problem

    def test_architectures_without_a_provenance_record_are_refused(self):
        argv = [*self.BASE, "--training-interpro", "wide.dat.gz"]
        (problem,) = self._problems(argv, {}, {"wide.dat.gz": "ipr85"})
        assert "no provenance record" in problem and "human_t0.dat.gz" in problem


class TestTrainingLabelLeaks:
    ASPECT = {"GO:b": "BP", "GO:b1": "BP", "GO:m": "MF", "GO:c": "CC"}
    PARENTS = {"GO:b1": {"GO:b"}}

    def _ancestors(self, term):
        return self.PARENTS.get(term, set())

    def test_a_held_out_protein_annotated_in_its_aspect_leaks(self):
        benchmark = {"BP": {"P1": {"GO:b"}, "P2": {"GO:b"}}, "MF": {"P1": {"GO:m"}}}
        training = {"P1": {"GO:b1"}, "P2": {"GO:c"}, "P3": {"GO:b"}}
        leaks = ab.training_label_leaks(
            training, benchmark, self.ASPECT, self._ancestors
        )
        # P1 has a BP label (through its child term); P2 only one in CC; P1's
        # MF is still unknown to training.
        assert leaks == {"BP": ["P1"]}

    def test_no_overlap_no_leak(self):
        benchmark = {"BP": {"P1": {"GO:b"}}, "MF": {}, "CC": {}}
        assert (
            ab.training_label_leaks(
                {"P2": {"GO:b"}}, benchmark, self.ASPECT, self._ancestors
            )
            == {}
        )


class TestMatchCell:
    COLUMNS = ("rung", "interpro_sha256", "t1_gaf_sha256")

    def _cell(self, tmp_path, rows, budgets=None, ranking=None):
        ranking = ab.tdc.RANKING if ranking is None else ranking
        cell = tmp_path / "cell"
        cell.mkdir()
        lines = ["\t".join(self.COLUMNS)] + ["\t".join(row) for row in rows]
        (cell / "ablation_provenance.tsv").write_text("\n".join(lines) + "\n")
        if budgets is not None:
            body = "rung\tmetric\tbudget\tranking\n" + "".join(
                f"single\tprecision\t{b}\t{ranking}\n" for b in budgets
            )
            (cell / "ablation_domain_centric.tsv").write_text(body)
        return cell

    def test_the_same_evaluation_inputs_match(self, tmp_path):
        cell = self._cell(tmp_path, [("single", "a", "t1"), ("supra", "a", "t1")])
        used = {
            "interpro_sha256": "a",
            "t1_gaf_sha256": "t1",
            "go_ontology_sha256": "g",
        }
        problems, unchecked = ab.match_cell_problems(cell, used)
        assert problems == []
        # Recorded by this evaluation only, or by neither: said, not refused.
        assert "go_ontology_sha256" in unchecked and "t0_gaf_sha256" in unchecked

    def test_a_changed_truth_is_refused(self, tmp_path):
        cell = self._cell(tmp_path, [("single", "a", "t1")])
        problems, _ = ab.match_cell_problems(
            cell, {"interpro_sha256": "a", "t1_gaf_sha256": "downloaded-since"}
        )
        assert len(problems) == 1 and problems[0].startswith("t1_gaf_sha256")

    def test_a_missing_cell_is_refused(self, tmp_path):
        problems, _ = ab.match_cell_problems(tmp_path / "nowhere", {})
        assert problems and "does not exist" in problems[0]

    def test_the_budget_is_the_cells(self, tmp_path):
        cell = self._cell(tmp_path, [("single", "a", "t1")], budgets=[3937, 3937])
        assert ab.match_cell_budget(cell) == 3937

    def test_no_table_no_budget(self, tmp_path):
        assert ab.match_cell_budget(self._cell(tmp_path, [])) is None

    def test_no_table_is_refused_when_the_budget_is_needed(self, tmp_path):
        # Scoring the endpoint with no budget given would fall back to this
        # cell's own smallest rung, not the equal-budget comparison.
        with pytest.raises(ValueError, match="no ablation_domain_centric.tsv"):
            ab.match_cell_budget(self._cell(tmp_path, []), required=True)

    def test_two_budgets_are_refused(self, tmp_path):
        cell = self._cell(tmp_path, [], budgets=[3937, 4024])
        with pytest.raises(ValueError, match="not one"):
            ab.match_cell_budget(cell)

    def test_a_cell_ranked_another_way_gives_no_budget(self, tmp_path):
        # The rule before 2026-12-21 counted a propagated file's ancestor rows
        # in the default budget: its budget is not this rule's.
        cell = self._cell(tmp_path, [], budgets=[3937], ranking="")
        with pytest.raises(ValueError, match="before 2026-12-21"):
            ab.match_cell_budget(cell)

    def test_the_committed_v3_cell_is_refused_as_a_match(self):
        cell = _ROOT / "validation/ablation_cells/ipr_manual_t0interpro_v3"
        problems, _ = ab.match_cell_problems(cell, {})
        assert problems == []  # its evaluation inputs still read ...
        with pytest.raises(ValueError, match="ranks precision_at_budget"):
            ab.match_cell_budget(cell)  # ... but not its budget
