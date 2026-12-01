"""Unit tests for the temporal CAFA-style benchmark metrics (VALIDATION_PLAN §2).

The metric maths is exercised on tiny synthetic fixtures — a 3-level ontology and
a handful of proteins — so the CAFA conventions (precision averaged over
predicted proteins, recall over all benchmark proteins, IC-weighted S_min,
max-propagated prediction scores) are pinned exactly.
"""

import importlib.util
import json
import math
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.unit

# validation/ is not a package; load temporal_benchmark.py by path (mirrors the
# §1 test bootstrap in test_validation_metrics.py).
_TB = Path(__file__).resolve().parents[2] / "validation" / "temporal_benchmark.py"
_spec = importlib.util.spec_from_file_location("temporal_benchmark", _TB)
tb = importlib.util.module_from_spec(_spec)
sys.modules["temporal_benchmark"] = tb
_spec.loader.exec_module(tb)


# A tiny biological-process ontology: leaf -> mid -> BP_ROOT
ANCESTORS = {
    "GO:leaf": {"GO:mid", tb.BP_ROOT},
    "GO:mid": {tb.BP_ROOT},
    tb.BP_ROOT: set(),
    "GO:other": {tb.BP_ROOT},
}


def anc(go):
    return ANCESTORS.get(go, set())


class TestPropagateTerms:
    def test_expands_to_ancestor_closure(self):
        assert tb.propagate_terms({"GO:leaf"}, anc) == {"GO:leaf", "GO:mid", tb.BP_ROOT}

    def test_empty(self):
        assert tb.propagate_terms(set(), anc) == set()


# All the BP-ontology terms map to BP; add an MF term for the aspect-split test.
TERM_ASPECT = {
    "GO:leaf": "BP",
    "GO:mid": "BP",
    tb.BP_ROOT: "BP",
    "GO:other": "BP",
    "GO:mf1": "MF",
    tb.MF_ROOT: "MF",
}


class TestRemapRetiredIds:
    def test_alt_id_then_replaced_by_then_passthrough(self):
        out = tb.remap_retired_ids(
            {"P1": {"GO:merged", "GO:obsolete", "GO:live"}},
            alt_id_map={"GO:merged": "GO:survivor"},
            replaced_by_map={"GO:obsolete": "GO:successor"},
        )
        assert out == {"P1": {"GO:survivor", "GO:successor", "GO:live"}}

    def test_alt_id_wins_over_replaced_by(self):
        out = tb.remap_retired_ids(
            {"P1": {"GO:x"}},
            alt_id_map={"GO:x": "GO:alt"},
            replaced_by_map={"GO:x": "GO:rep"},
        )
        assert out == {"P1": {"GO:alt"}}


class TestRemapRetiredScores:
    ALT = {"GO:merged": "GO:leaf"}
    REPLACED = {"GO:obsolete": "GO:other"}

    def test_retired_ids_move_and_unknown_ids_go(self):
        out = tb.remap_retired_scores(
            {"D1": {"GO:merged": 2.0, "GO:obsolete": 3.0, "GO:dead": 9.0}},
            self.ALT,
            self.REPLACED,
            ANCESTORS,
        )
        assert out == {"D1": {"GO:leaf": 2.0, "GO:other": 3.0}}

    def test_collision_keeps_the_higher_score(self):
        out = tb.remap_retired_scores(
            {"D1": {"GO:merged": 2.0, "GO:leaf": 5.0}}, self.ALT, {}, ANCESTORS
        )
        assert out == {"D1": {"GO:leaf": 5.0}}

    def test_domain_left_with_nothing_is_dropped(self):
        assert (
            tb.remap_retired_scores({"D1": {"GO:dead": 1.0}}, {}, {}, ANCESTORS) == {}
        )

    def test_merged_id_prediction_is_scored_and_propagated(self):
        # Regression: a table trained without input cleanup names the merged id.
        # Unmapped, the prediction had no ancestors and no aspect, so scoring
        # dropped it; CAFA-evaluator scores it under the live id.
        scores = tb.remap_retired_scores(
            {"D1": {"GO:merged": 4.0, "GO:other": 1.0}}, self.ALT, {}, ANCESTORS
        )
        pred = tb.transfer_predictions_pscore({"P1": ["D1"]}, scores, anc)
        assert pred["P1"] == {"GO:leaf": 1.0, "GO:mid": 1.0, "GO:other": 0.0}


class TestTrainingInputMismatches:
    @pytest.fixture
    def manifest(self, tmp_path):
        path = tmp_path / "run_manifest_go.json"
        path.write_text(
            json.dumps(
                {
                    "inputs": [
                        {"role": "domain_annotations", "sha256": "a" * 64},
                        {"role": "gaf", "sha256": "b" * 64},
                        {"role": "go_obo", "sha256": "c" * 64},
                    ]
                }
            )
        )
        return path

    def test_matching_inputs_pass(self, manifest):
        given = {"domain_annotations": "a" * 64, "gaf": "b" * 64}
        assert tb.training_input_mismatches(manifest, given) == []

    def test_each_differing_input_is_named(self, manifest):
        given = {"domain_annotations": "x" * 64, "gaf": "y" * 64}
        assert tb.training_input_mismatches(manifest, given) == [
            f"run protein2ipr sha256={'a' * 64}, evaluator {'x' * 64}",
            f"run GAF sha256={'b' * 64}, evaluator {'y' * 64}",
        ]

    def test_only_the_roles_given_are_checked(self, manifest):
        # go_obo differs from nothing: the evaluator did not say what it reads.
        assert tb.training_input_mismatches(manifest, {"gaf": "b" * 64}) == []

    def test_a_role_the_manifest_does_not_record_is_not_checked(self, tmp_path):
        manifest = tmp_path / "run_manifest_go.json"
        manifest.write_text(json.dumps({"inputs": [{"role": "gaf"}]}))
        given = {"domain_annotations": "x" * 64, "gaf": "y" * 64}
        assert tb.training_input_mismatches(manifest, given) == []


class TestBuildNKBenchmark:
    def test_truth_is_full_t1_not_delta(self):
        # t0 experimental has nothing in BP; t1 adds leaf. Truth is the FULL
        # propagated t1 BP set (leaf + mid), NOT just the delta — a correct
        # prediction of an already-general term must count, not be penalised.
        t0_exp = {"P1": set()}
        t1_exp = {"P1": {"GO:leaf"}}
        bench = tb.build_nk_benchmark_by_aspect(
            t0_exp, t1_exp, TERM_ASPECT, anc, predictable_proteins={"P1"}
        )
        assert bench["BP"] == {"P1": {"GO:leaf", "GO:mid"}}  # BP_ROOT excluded

    def test_no_knowledge_gate_excludes_prior_experimental(self):
        # P1 already had experimental BP annotation at t0 -> excluded from BP.
        t0_exp = {"P1": {"GO:mid"}}
        t1_exp = {"P1": {"GO:leaf"}}
        bench = tb.build_nk_benchmark_by_aspect(
            t0_exp, t1_exp, TERM_ASPECT, anc, predictable_proteins={"P1"}
        )
        assert "P1" not in bench["BP"]

    def test_roots_are_dropped(self):
        t0_exp = {"P1": set()}
        t1_exp = {"P1": {"GO:mid"}}
        bench = tb.build_nk_benchmark_by_aspect(
            t0_exp, t1_exp, TERM_ASPECT, anc, predictable_proteins={"P1"}
        )
        assert bench["BP"] == {"P1": {"GO:mid"}}

    def test_unpredictable_proteins_excluded(self):
        t0_exp = {"P1": set(), "P2": set()}
        t1_exp = {"P1": {"GO:leaf"}, "P2": {"GO:leaf"}}
        bench = tb.build_nk_benchmark_by_aspect(
            t0_exp, t1_exp, TERM_ASPECT, anc, predictable_proteins={"P1"}
        )
        assert set(bench["BP"]) == {"P1"}

    def test_aspects_are_independent(self):
        # P1 had BP experimental at t0 (blocks BP) but nothing in MF: gains an MF
        # term at t1 -> appears only in the MF benchmark.
        t0_exp = {"P1": {"GO:mid"}}
        t1_exp = {"P1": {"GO:leaf", "GO:mf1"}}
        bench = tb.build_nk_benchmark_by_aspect(
            t0_exp, t1_exp, TERM_ASPECT, anc, predictable_proteins={"P1"}
        )
        assert "P1" not in bench["BP"]
        assert bench["MF"] == {"P1": {"GO:mf1"}}


class TestInformationContent:
    def test_marginal_ic_from_frequencies(self):
        # 4 proteins; leaf appears in 1 (=> mid,root also via propagation in all
        # that have leaf). Build so P(mid)=1/2, P(leaf)=1/4.
        ann = {
            "P1": {"GO:leaf"},  # -> leaf, mid, root
            "P2": {"GO:mid"},  # -> mid, root
            "P3": {"GO:other"},  # -> other, root
            "P4": {"GO:other"},  # -> other, root
        }
        ic = tb.information_content(ann, anc)
        assert ic["GO:leaf"] == pytest.approx(-math.log2(1 / 4))
        assert ic["GO:mid"] == pytest.approx(-math.log2(2 / 4))
        # root present in all 4 => P=1 => IC 0 (carries no information)
        assert ic[tb.BP_ROOT] == pytest.approx(0.0)

    def test_empty(self):
        assert tb.information_content({}, anc) == {}


class TestTransferPredictions:
    def test_max_propagation_over_domains(self):
        # P1 has domains D1 (leaf@80) and D2 (other@50).
        protein_domains = {"P1": ["D1", "D2"]}
        domain_go = {"D1": {"GO:leaf": 80.0}, "D2": {"GO:other": 50.0}}
        pred = tb.transfer_predictions(protein_domains, domain_go, anc)
        # leaf propagates to mid+root@80; other@50 (root excluded).
        assert pred["P1"]["GO:leaf"] == 80.0
        assert pred["P1"]["GO:mid"] == 80.0
        assert pred["P1"]["GO:other"] == 50.0
        assert tb.BP_ROOT not in pred["P1"]

    def test_conflicting_scores_take_max(self):
        protein_domains = {"P1": ["D1", "D2"]}
        # Both domains imply mid (D1 via leaf@30, D2 directly@70) -> max 70.
        domain_go = {"D1": {"GO:leaf": 30.0}, "D2": {"GO:mid": 70.0}}
        pred = tb.transfer_predictions(protein_domains, domain_go, anc)
        assert pred["P1"]["GO:mid"] == 70.0
        assert pred["P1"]["GO:leaf"] == 30.0


class TestTransferPscore:
    def test_sums_scores_and_minmax_normalises_per_protein(self):
        # P1: D1 gives leaf@2 (=> leaf,mid each +2), D2 gives mid@3 (=> mid +3).
        # sums: leaf=2, mid=5. min-max over {2,5}: leaf->0.0, mid->1.0.
        protein_domains = {"P1": ["D1", "D2"]}
        domain_go = {"D1": {"GO:leaf": 2.0}, "D2": {"GO:mid": 3.0}}
        pred = tb.transfer_predictions_pscore(protein_domains, domain_go, anc)
        assert pred["P1"]["GO:mid"] == pytest.approx(1.0)
        assert pred["P1"]["GO:leaf"] == pytest.approx(0.0)

    def test_single_term_normalises_to_one(self):
        protein_domains = {"P1": ["D1"]}
        domain_go = {"D1": {"GO:leaf": 7.0}}
        pred = tb.transfer_predictions_pscore(protein_domains, domain_go, anc)
        # leaf and mid both get sum 7 (constant) -> all map to 1.0
        assert pred["P1"]["GO:leaf"] == pytest.approx(1.0)
        assert pred["P1"]["GO:mid"] == pytest.approx(1.0)

    # mid has two children, leaf and leaf2.
    TWO_CHILDREN = {
        "GO:leaf": {"GO:mid", tb.BP_ROOT},
        "GO:leaf2": {"GO:mid", tb.BP_ROOT},
        "GO:mid": {tb.BP_ROOT},
    }

    def test_a_domain_scores_an_ancestor_by_its_best_child_not_their_sum(self):
        # D1 has two significant children of mid (4 and 2): mid takes max 4,
        # so raw leaf 4, mid 4, leaf2 2 -> min-max leaf 1, mid 1, leaf2 0.
        # (Summing gave mid 6 and read leaf at 0.5 below it.)
        pred = tb.transfer_predictions_pscore(
            {"P1": ["D1"]},
            {"D1": {"GO:leaf": 4.0, "GO:leaf2": 2.0}},
            lambda t: self.TWO_CHILDREN.get(t, set()),
        )
        assert pred["P1"] == pytest.approx(
            {"GO:leaf": 1.0, "GO:mid": 1.0, "GO:leaf2": 0.0}
        )

    def test_two_domains_still_sum(self):
        # D1 leaf@4 (-> mid 4) and D2 leaf2@2 (-> mid 2): mid = 4 + 2 = 6,
        # so raw leaf 4, leaf2 2, mid 6 -> min-max leaf 0.5, leaf2 0, mid 1.
        pred = tb.transfer_predictions_pscore(
            {"P1": ["D1", "D2"]},
            {"D1": {"GO:leaf": 4.0}, "D2": {"GO:leaf2": 2.0}},
            lambda t: self.TWO_CHILDREN.get(t, set()),
        )
        assert pred["P1"] == pytest.approx(
            {"GO:leaf": 0.5, "GO:leaf2": 0.0, "GO:mid": 1.0}
        )

    def test_domain_profile_is_max_propagated_without_roots(self):
        profile = tb.propagate_domain_profile(
            {"GO:leaf": 4.0, "GO:leaf2": 2.0, "GO:mid": 1.0},
            lambda t: self.TWO_CHILDREN.get(t, set()),
        )
        assert profile == {"GO:leaf": 4.0, "GO:leaf2": 2.0, "GO:mid": 4.0}

    def test_k_descendants_in_one_domain_count_once_at_their_max(self):
        # D1 has two significant descendants of mid (4 and 2); D2 has mid
        # itself at 1. mid = max(4, 2) + 1 = 5, not 4 + 2 + 1 = 7, so
        # raw leaf 4, leaf2 2, mid 5 -> min-max leaf 2/3 (0.4 if summed).
        pred = tb.transfer_predictions_pscore(
            {"P1": ["D1", "D2"]},
            {"D1": {"GO:leaf": 4.0, "GO:leaf2": 2.0}, "D2": {"GO:mid": 1.0}},
            lambda t: self.TWO_CHILDREN.get(t, set()),
        )
        assert pred["P1"] == pytest.approx(
            {"GO:leaf": 2 / 3, "GO:leaf2": 0.0, "GO:mid": 1.0}
        )

    def test_a_negative_score_does_not_lower_another_domains_evidence(self):
        # D2's z-score for leaf is below zero: leaf stays at D1's 4 (not 1)
        # and other, which D2 alone supports at 6, is still the strongest.
        pred = tb.transfer_predictions_pscore(
            {"P1": ["D1", "D2"]},
            {"D1": {"GO:leaf": 4.0}, "D2": {"GO:leaf": -3.0, "GO:other": 6.0}},
            anc,
        )
        # raw leaf 4, mid 4, other 6 -> min-max 0, 0, 1
        assert pred["P1"] == pytest.approx(
            {"GO:leaf": 0.0, "GO:mid": 0.0, "GO:other": 1.0}
        )

    @pytest.mark.parametrize("score", [0.0, -2.5, float("nan"), float("inf")])
    def test_a_term_with_no_finite_positive_score_is_not_predicted(self, score):
        # Zero is no evidence, a negative z-score evidence against, and NaN or
        # infinity cannot be summed: none of them predicts the term.
        pred = tb.transfer_predictions_pscore(
            {"P1": ["D1", "D2"], "P2": ["D2"]},
            {"D1": {"GO:leaf": 4.0}, "D2": {"GO:other": score}},
            anc,
        )
        assert pred == {"P1": {"GO:leaf": 1.0, "GO:mid": 1.0}}

    @pytest.mark.parametrize("score", [float("nan"), float("inf"), float("-inf")])
    def test_an_unusable_score_does_not_hide_a_sibling_from_their_ancestor(self, score):
        # leaf cannot be summed, but leaf2 (4) still supports mid: an infinity
        # must not win mid's max and then take the whole term out with it.
        pred = tb.transfer_predictions_pscore(
            {"P1": ["D1"]},
            {"D1": {"GO:leaf": score, "GO:leaf2": 4.0}},
            lambda t: self.TWO_CHILDREN.get(t, set()),
        )
        assert pred == {"P1": {"GO:leaf2": 1.0, "GO:mid": 1.0}}

    def test_equal_sums_normalise_to_one_whatever_order_they_were_added_in(self):
        # Both terms sum 0.1 + 0.2 + 0.3, in different orders: 0.6000000000000001
        # and 0.6 in floating point. That is one value, not a range to stretch.
        assert (0.1 + 0.2) + 0.3 != (0.2 + 0.3) + 0.1
        pred = tb.transfer_predictions_pscore(
            {"P1": ["D1", "D2", "D3"]},
            {
                "D1": {"GO:a": 0.1, "GO:b": 0.2},
                "D2": {"GO:a": 0.2, "GO:b": 0.3},
                "D3": {"GO:a": 0.3, "GO:b": 0.1},
            },
            lambda _term: set(),
        )
        assert pred["P1"] == {"GO:a": 1.0, "GO:b": 1.0}


@pytest.fixture
def warnings_logged():
    """Messages the code under test logs at WARNING or above."""
    from loguru import logger

    messages: list[str] = []
    sink = logger.add(lambda m: messages.append(m.record["message"]), level="WARNING")
    yield messages
    logger.remove(sink)


def _table(path, header, rows):
    path.write_text(
        "\t".join(header) + "\n" + "".join("\t".join(r) + "\n" for r in rows)
    )
    return path


SIGNIFICANT = ["domain", "go_term", "p_value", "adj_p_value", "hyper_score"]
PROPAGATED = ["domain", "go_term", "q_value", "association_score", "annotation_type"]


class TestLoadDomainGoScores:
    """What a driver's default feeds the transfer: the h-score, as exported."""

    def test_default_is_hyper_score_of_the_significant_table(self, tmp_path):
        path = _table(
            tmp_path / "domain_go_associations_significant.tsv",
            SIGNIFICANT,
            [
                ("D1", "GO:leaf", "1.000000e-08", "1.000000e-05", "42.33"),
                ("D1", "GO:mid", "1.000000e-20", "1.000000e-17", "7.93"),
            ],
        )
        assert tb.load_domain_go_scores(path) == {
            "D1": {"GO:leaf": 42.33, "GO:mid": 7.93}
        }

    def test_default_is_association_score_of_the_propagated_file(self, tmp_path):
        path = _table(
            tmp_path / "domain_go_annotations_propagated.tsv",
            PROPAGATED,
            [
                ("D1", "GO:leaf", "1.000000e-05", "135.72", "direct"),
                ("D1", "GO:mid", "1.000000e-05", "135.72", "propagated"),
            ],
        )
        assert tb.load_domain_go_scores(path) == {
            "D1": {"GO:leaf": 135.72, "GO:mid": 135.72}
        }

    def test_a_file_with_no_h_score_column_is_refused(self, tmp_path):
        path = _table(
            tmp_path / "t.tsv",
            ["domain", "go_term", "p_value"],
            [("D1", "GO:leaf", "1e-8")],
        )
        with pytest.raises(ValueError, match="h-score column"):
            tb.load_domain_go_scores(path)

    def test_a_probability_column_is_ranked_as_neg_log10(self, tmp_path):
        path = _table(
            tmp_path / "t.tsv",
            SIGNIFICANT,
            [
                ("D1", "GO:leaf", "1e-8", "1e-5", "42.33"),
                ("D1", "GO:mid", "0", "0", "9"),
            ],
        )
        by_q = tb.load_domain_go_scores(path, "adj_p_value")
        assert by_q["D1"]["GO:leaf"] == pytest.approx(5.0)
        assert by_q["D1"]["GO:mid"] == pytest.approx(320.0)  # p == 0 is floored
        assert tb.load_domain_go_scores(path, "p_value")["D1"][
            "GO:leaf"
        ] == pytest.approx(8.0)
        # Either choice can be overridden.
        raw = tb.load_domain_go_scores(path, "adj_p_value", neg_log10=False)
        assert raw["D1"]["GO:leaf"] == pytest.approx(1e-5)

    def test_duplicate_rows_keep_the_higher_score(self, tmp_path):
        path = _table(
            tmp_path / "t.tsv",
            ["domain", "go_term", "hyper_score"],
            [("D1", "GO:leaf", "3.5"), ("D1", "GO:leaf", "8.25")],
        )
        assert tb.load_domain_go_scores(path) == {"D1": {"GO:leaf": 8.25}}

    def test_unscored_rows_are_dropped_and_said(self, tmp_path, warnings_logged):
        # The pipeline writes "nan" for a table it could not score.
        path = _table(
            tmp_path / "t.tsv",
            ["domain", "go_term", "hyper_score"],
            [
                ("D1", "GO:leaf", "nan"),
                ("D1", "GO:mid", "inf"),
                ("D2", "GO:mid", "6.5"),
            ],
        )
        assert tb.load_domain_go_scores(path) == {"D2": {"GO:mid": 6.5}}
        assert any("2 rows" in m and "non-finite" in m for m in warnings_logged)

    def test_non_positive_h_scores_are_kept_and_said(self, tmp_path, warnings_logged):
        # Kept for the ranking transfers; the p-score transfer does not sum them.
        path = _table(
            tmp_path / "t.tsv",
            ["domain", "go_term", "hyper_score"],
            [
                ("D1", "GO:leaf", "0.00"),
                ("D1", "GO:other", "-1.20"),
                ("D2", "GO:mid", "6.5"),
            ],
        )
        scores = tb.load_domain_go_scores(path)
        assert scores == {
            "D1": {"GO:leaf": 0.0, "GO:other": -1.2},
            "D2": {"GO:mid": 6.5},
        }
        assert any("2 rows" in m and "non-positive" in m for m in warnings_logged)
        pred = tb.transfer_predictions_pscore({"P1": ["D1", "D2"]}, scores, anc)
        assert pred == {"P1": {"GO:mid": 1.0}}

    def test_one_domains_k_descendants_count_once_from_a_file(self, tmp_path):
        # The whole default path: hyper_score in, max per domain, sum across.
        path = _table(
            tmp_path / "domain_go_associations_significant.tsv",
            SIGNIFICANT,
            [
                ("D1", "GO:leaf", "1e-9", "1e-6", "4.00"),
                ("D1", "GO:leaf2", "1e-30", "1e-27", "2.00"),
                ("D2", "GO:mid", "1e-12", "1e-9", "1.00"),
            ],
        )
        pred = tb.transfer_predictions_pscore(
            {"P1": ["D1", "D2"]},
            tb.load_domain_go_scores(path),
            lambda t: TestTransferPscore.TWO_CHILDREN.get(t, set()),
        )
        # mid = max(4, 2) + 1 = 5; ranked on p instead, leaf2 would lead.
        assert pred["P1"] == pytest.approx(
            {"GO:leaf": 2 / 3, "GO:leaf2": 0.0, "GO:mid": 1.0}
        )


class TestLegacyHScoreScale:
    """Before it was a z-score the same column held min(100, max(1, -10 log10 p))."""

    OLD_ROWS = [
        ("D1", "GO:leaf", "1.065824e-28", "1.092481e-23", "100.00"),
        ("D1", "GO:mid", "9.389637e-08", "9.194125e-04", "70.27"),
        ("D2", "GO:mid", "2.500000e-07", "1.000000e-03", "66.02"),
    ]
    # The same associations as the pipeline scores them now.
    NEW_ROWS = [
        ("D1", "GO:leaf", "1.065824e-28", "1.092481e-23", "142.33"),
        ("D1", "GO:mid", "9.389637e-08", "9.194125e-04", "7.93"),
        ("D2", "GO:mid", "2.500000e-07", "1.000000e-03", "100.00"),
    ]

    def _significant(self, directory, rows):
        return _table(
            directory / "domain_go_associations_significant.tsv", SIGNIFICANT, rows
        )

    def _propagated(self, directory, rows):
        return _table(
            directory / "domain_go_annotations_propagated.tsv",
            PROPAGATED,
            [(d, t, q, h, "direct") for d, t, _p, q, h in rows],
        )

    def test_the_formula_is_recognised(self):
        assert tb.reproduces_legacy_h_score([1e-28, 9.389637e-08], [100.0, 70.27])
        assert not tb.reproduces_legacy_h_score([1e-28, 9.389637e-08], [142.33, 7.93])
        assert not tb.reproduces_legacy_h_score([], [])

    def test_an_old_scale_significant_table_is_refused(self, tmp_path):
        path = self._significant(tmp_path, self.OLD_ROWS)
        with pytest.raises(ValueError, match="old 1-100 scale"):
            tb.load_domain_go_scores(path)
        with pytest.raises(ValueError, match="old 1-100 scale"):
            tb.load_domain_go_scores(path, "hyper_score", neg_log10=False)

    def test_an_old_scale_table_still_ranks_on_its_q_values(self, tmp_path):
        path = self._significant(tmp_path, self.OLD_ROWS)
        scores = tb.load_domain_go_scores(path, "adj_p_value")
        assert scores["D2"]["GO:mid"] == pytest.approx(3.0)

    def test_z_scores_are_accepted_even_at_exactly_100(self, tmp_path):
        # Decided by the p-values, so a z-score of 100.00 is no false alarm.
        path = self._significant(tmp_path, self.NEW_ROWS)
        assert tb.load_domain_go_scores(path)["D2"]["GO:mid"] == 100.0

    def test_an_old_scale_propagated_file_is_refused_by_its_own_run(self, tmp_path):
        # No p_value column here: the table the run wrote beside it is tested.
        # (Scores below the ceiling, so only that table can give it away.)
        rows = self.OLD_ROWS[1:]
        self._significant(tmp_path, rows)
        path = self._propagated(tmp_path, rows)
        with pytest.raises(ValueError, match="written by the same run"):
            tb.load_domain_go_scores(path)

    def test_an_old_scale_propagated_file_on_its_own_is_refused(self, tmp_path):
        path = self._propagated(tmp_path, self.OLD_ROWS)
        with pytest.raises(ValueError, match=r"lies in \[1, 100\]"):
            tb.load_domain_go_scores(path)

    def test_a_z_score_propagated_file_is_accepted(self, tmp_path):
        self._significant(tmp_path, self.NEW_ROWS)
        path = self._propagated(tmp_path, self.NEW_ROWS)
        assert tb.load_domain_go_scores(path)["D1"]["GO:leaf"] == 142.33

    def test_its_own_runs_table_clears_a_propagated_file_topping_out_at_100(
        self, tmp_path
    ):
        # Strongest z-score exactly 100.00 and nothing below 1: on its own the
        # file looks like the old ceiling, but its run's p-values say z-score.
        rows = self.NEW_ROWS[1:]
        self._significant(tmp_path, rows)
        path = self._propagated(tmp_path, rows)
        assert tb.load_domain_go_scores(path)["D2"]["GO:mid"] == 100.0

    def test_another_runs_table_does_not_clear_an_old_scale_file(self, tmp_path):
        # The table beside it holds none of these scores, so it is not this
        # file's run and its z-scores say nothing about the file.
        self._significant(tmp_path, self.NEW_ROWS)
        path = self._propagated(tmp_path, self.OLD_ROWS)
        with pytest.raises(ValueError, match=r"lies in \[1, 100\]"):
            tb.load_domain_go_scores(path)


class TestRunManifestDecidesTheHScoreScale:
    """A run that recorded its scale is not second-guessed from its numbers:
    the manifest vouches for the file by SHA-256, and its record is taken."""

    # Nothing below 1, the strongest exactly 100.00: on its own this
    # propagated file is taken for the old 1-100 ceiling.
    LOOKS_OLD = TestLegacyHScoreScale.NEW_ROWS[1:]
    # Old-scale scores that never reach 100: on its own the file passes.
    LOOKS_NEW = TestLegacyHScoreScale.OLD_ROWS[1:]

    def _propagated(self, directory, rows):
        return _table(
            directory / "domain_go_annotations_propagated.tsv",
            PROPAGATED,
            [(d, t, q, h, "direct") for d, t, _p, q, h in rows],
        )

    def _manifest(self, path, status="completed", **analysis):
        from src.run_manifest import describe_file, manifest_filename

        (path.parent / manifest_filename("go")).write_text(
            json.dumps(
                {
                    "status": status,
                    "outputs": [describe_file(path, role="propagated_annotations")],
                    "analysis": analysis,
                }
            )
        )

    def test_a_lone_propagated_file_is_read_as_its_run_recorded(self, tmp_path):
        path = self._propagated(tmp_path, self.LOOKS_OLD)
        with pytest.raises(tb.LegacyHScoreError, match=r"lies in \[1, 100\]"):
            tb.load_domain_go_scores(path)
        self._manifest(path, h_score="hypergeometric_z")
        assert tb.recorded_h_score(path) == "hypergeometric_z"
        assert tb.load_domain_go_scores(path)["D2"]["GO:mid"] == 100.0

    def test_a_scale_this_evaluator_does_not_know_is_refused(self, tmp_path):
        # The data test would have let this file through.
        path = self._propagated(tmp_path, self.LOOKS_NEW)
        assert tb.load_domain_go_scores(path)["D1"]["GO:mid"] == 70.27
        self._manifest(path, h_score="minus_ten_log10_p_clipped_1_100")
        with pytest.raises(tb.LegacyHScoreError, match="run manifest records"):
            tb.load_domain_go_scores(path)

    def test_a_manifest_from_before_the_field_leaves_it_to_the_data(self, tmp_path):
        path = self._propagated(tmp_path, self.LOOKS_OLD)
        self._manifest(path, configuration="paper-model")
        assert tb.recorded_h_score(path) is None
        with pytest.raises(tb.LegacyHScoreError, match=r"lies in \[1, 100\]"):
            tb.load_domain_go_scores(path)

    @pytest.mark.parametrize("why", ["another file", "still running"])
    def test_a_manifest_that_is_not_this_files_does_not_clear_it(self, tmp_path, why):
        path = self._propagated(tmp_path, self.LOOKS_OLD)
        self._manifest(
            path,
            status="running" if why == "still running" else "completed",
            h_score="hypergeometric_z",
        )
        if why == "another file":
            # The file on disk is no longer the one the manifest hashed.
            self._propagated(tmp_path, TestLegacyHScoreScale.OLD_ROWS)
        assert tb.recorded_h_score(path) is None
        with pytest.raises(tb.LegacyHScoreError, match=r"lies in \[1, 100\]"):
            tb.load_domain_go_scores(path)

    def _significant_with_manifest(self, directory, rows, **analysis):
        from src.run_manifest import describe_file, manifest_filename

        path = _table(
            directory / "domain_go_associations_significant.tsv", SIGNIFICANT, rows
        )
        (directory / manifest_filename("go")).write_text(
            json.dumps(
                {
                    "status": "completed",
                    "outputs": [describe_file(path, role="significant_associations")],
                    "analysis": analysis,
                }
            )
        )
        return path

    def test_a_recorded_z_score_is_not_tested_against_the_old_formula(self, tmp_path):
        # (10, 0, 0, 9991): z is exactly 100.00 and p = 3.64e-34, which is
        # also what the old min(100, -10 log10 p) gives. With no record the
        # one-row table reads as the old scale; the run's record settles it.
        row = [("D1", "GO:leaf", "3.64e-34", "1e-30", "100.00")]
        path = _table(
            tmp_path / "domain_go_associations_significant.tsv", SIGNIFICANT, row
        )
        with pytest.raises(tb.LegacyHScoreError, match="reproduces"):
            tb.load_domain_go_scores(path)
        path = self._significant_with_manifest(
            tmp_path, row, h_score="hypergeometric_z"
        )
        assert tb.load_domain_go_scores(path)["D1"]["GO:leaf"] == 100.0

    def test_the_refusal_states_the_fact_and_leaves_the_remedy_to_the_caller(
        self, tmp_path
    ):
        # Each driver has its own option for ranking on q instead.
        path = self._propagated(tmp_path, TestLegacyHScoreScale.OLD_ROWS)
        with pytest.raises(tb.LegacyHScoreError) as refusal:
            tb.load_domain_go_scores(path)
        assert isinstance(refusal.value, ValueError)
        assert "old 1-100 scale" in str(refusal.value)
        assert "--score" not in str(refusal.value)
        assert "probability column" not in str(refusal.value)


class TestRestrictToCoveredProteins:
    def test_keeps_only_proteins_the_reference_predicts_for(self):
        naive = {p: {"GO:leaf": 0.5} for p in ("P1", "P2", "P3")}
        reference = {"P1": {"GO:other": 1.0}, "P2": {}}
        got = tb.restrict_to_covered_proteins(naive, reference)
        assert got == {"P1": {"GO:leaf": 0.5}}
        got["P1"]["GO:leaf"] = 9.0  # a copy, not a view of the naive table
        assert naive["P1"]["GO:leaf"] == 0.5

    def test_a_protein_scored_only_below_the_sweep_floor_is_not_covered(self):
        # After an IC floor, P1's only dcGO term may be its min-max 0.0: the
        # F_max sweep (tau >= CAFA_MIN_TAU) can never predict it.
        naive = {p: {"GO:leaf": 0.5} for p in ("P1", "P2")}
        reference = {"P1": {"GO:other": 0.0}, "P2": {"GO:other": 0.001}}
        got = tb.restrict_to_covered_proteins(naive, reference)
        assert got == {"P2": {"GO:leaf": 0.5}}
        assert set(tb.restrict_to_covered_proteins(naive, reference, 0.0)) == {
            "P1",
            "P2",
        }


class TestPrecisionRecall:
    def test_cafa_averaging_conventions(self):
        # Two eval proteins. P1 predicts {leaf(90), mid(90)}; true {leaf, mid}.
        # P2 predicts nothing above tau; true {other}.
        pred = {"P1": {"GO:leaf": 90.0, "GO:mid": 90.0}}
        true = {"P1": {"GO:leaf", "GO:mid"}, "P2": {"GO:other"}}
        p, r, m = tb.precision_recall_at_threshold(pred, true, tau=50.0)
        # precision averaged over m=1 predicted protein: 2/2 = 1.0
        assert p == pytest.approx(1.0)
        assert m == 1
        # recall averaged over BOTH benchmark proteins: (1.0 + 0.0)/2 = 0.5
        assert r == pytest.approx(0.5)

    def test_threshold_filters_predictions(self):
        pred = {"P1": {"GO:leaf": 40.0}}
        true = {"P1": {"GO:leaf"}}
        p, r, m = tb.precision_recall_at_threshold(pred, true, tau=50.0)
        assert m == 0 and p == 0.0 and r == 0.0


class TestFmax:
    def test_perfect_prediction_reaches_one(self):
        pred = {"P1": {"GO:leaf": 100.0}}
        true = {"P1": {"GO:leaf"}}
        fmax, tau = tb.f_max(pred, true)
        assert fmax == pytest.approx(1.0)

    def test_partial_prediction(self):
        # Predict leaf correctly but also a wrong term at same score: precision 1/2.
        pred = {"P1": {"GO:leaf": 90.0, "GO:other": 90.0}}
        true = {"P1": {"GO:leaf"}}
        fmax, _ = tb.f_max(pred, true)
        # best F: precision 0.5, recall 1.0 -> F = 2*.5*1/(1.5) = 0.667
        assert fmax == pytest.approx(2 / 3, abs=1e-6)

    def test_reads_only_cutoffs_at_or_above_the_cafa_floor(self):
        # The p-score's min-max scaling puts a protein's weakest term at 0.
        # Predicting it (tau = 0) is the best operating point here (P 1/2,
        # R 1 -> F 2/3); CAFA-evaluator's grid starts at 0.001 and cannot see
        # it, and at 0.4 only the wrong term is predicted (F 0).
        pred = {"P1": {"GO:leaf": 0.0, "GO:other": 0.4}}
        true = {"P1": {"GO:leaf"}}
        assert tb.CAFA_MIN_TAU == 0.001
        assert tb.f_max(pred, true) == (0.0, 0.0)
        assert tb.f_max(pred, true, min_tau=0.0) == (pytest.approx(2 / 3), 0.0)


class TestSmin:
    def test_perfect_prediction_zero_distance(self):
        pred = {"P1": {"GO:leaf": 100.0}}
        true = {"P1": {"GO:leaf"}}
        ic = {"GO:leaf": 2.0}
        smin, _ = tb.s_min(pred, true, ic)
        assert smin == pytest.approx(0.0)

    def test_missed_term_contributes_remaining_uncertainty(self):
        # Predict nothing above any tau -> ru = IC(leaf), mi = 0.
        pred = {"P1": {}}
        true = {"P1": {"GO:leaf"}}
        ic = {"GO:leaf": 3.0}
        smin, _ = tb.s_min(pred, true, ic)
        assert smin == pytest.approx(3.0)


class TestCandidateThresholds:
    def test_includes_predict_nothing_sentinel_above_max(self):
        pred = {"P1": {"GO:leaf": 5.0, "GO:mid": 9.0}}
        taus = tb._candidate_thresholds(pred)
        assert max(taus) > 9.0  # a threshold above the max => empty prediction set
        # every real score appears as a candidate cutoff (small case: all of them)
        assert 5.0 in taus and 9.0 in taus

    def test_smin_can_choose_predict_nothing(self):
        # All predictions are high-scoring false positives; the true term is
        # unpredicted. S_min should be able to pick "predict nothing" (mi=0),
        # giving ru = IC(true) rather than being forced to carry misinformation.
        pred = {"P1": {"GO:other": 100.0}}
        true = {"P1": {"GO:leaf"}}
        ic = {"GO:leaf": 3.0, "GO:other": 3.0}
        smin, tau = tb.s_min(pred, true, ic)
        assert smin == pytest.approx(3.0)  # ru only, no misinformation term
        assert tau > 100.0  # achieved at the predict-nothing sentinel

    def test_sparse_upper_tail_is_resolved(self):
        # The naive baseline's shape: a mass of low scores and the few terms
        # that matter far above it. The best cutoff lies in the empty gap, where
        # score quantiles alone put no threshold (they found F = 0.25 here).
        low = {f"GO:low{i}": 0.001 + 0.049 * i / 999 for i in range(1000)}
        high = {"GO:t1": 0.6, "GO:t2": 0.7, "GO:t3": 0.8, "GO:top": 0.95}
        pred = {"P1": {**low, **high}}
        true = {"P1": {"GO:t1", "GO:t2", "GO:t3"}}
        every_score = sorted({*low.values(), *high.values()})
        exact, _ = tb.f_max(pred, true, every_score)
        assert exact == pytest.approx(6 / 7)  # cut at 0.6: P = 3/4, R = 1
        assert tb.f_max(pred, true)[0] == pytest.approx(exact)


class TestAUPRC:
    # points are (threshold, precision, recall, coverage)
    def test_constant_precision(self):
        # precision 1.0 across recall 0->1 => area 1.0
        curve = [(0.0, 1.0, 1.0, 1.0), (1.0, 1.0, 0.0, 1.0)]
        assert tb.auprc(curve) == pytest.approx(1.0)

    def test_single_point_is_zero(self):
        assert tb.auprc([(0.0, 0.5, 0.5, 1.0)]) == 0.0

    def test_predict_nothing_point_is_out_unless_anchored(self):
        # The sweep's sentinel predicts nothing: recall 0, precision 0,
        # coverage 0. Both real cutoffs sit at recall 1 (precision 1/2 and 1).
        pred = {"P1": {"GO:a": 0.9, "GO:b": 0.5}}
        true = {"P1": {"GO:a"}}
        curve = tb.pr_curve(pred, true)
        assert curve[-1][1:] == (0.0, 0.0, 0.0)
        # Default (CAFA-evaluator drops zero-coverage rows): one recall value
        # left, no area.
        assert tb.auprc(curve) == 0.0
        # Pre-2026-10-15: the trapezoid runs from the strictest real cutoff
        # to the sentinel at the origin, a triangle of r_top * p_top / 2.
        assert tb.auprc(curve, anchor_origin=True) == pytest.approx(1.0 * 1.0 / 2)

    def test_evaluate_aspect_takes_both_conventions(self):
        pred = {"P1": {"GO:a": 0.9, "GO:b": 0.5}}
        true = {"P1": {"GO:a"}}
        ic = {"GO:a": 1.0, "GO:b": 1.0}
        assert tb.evaluate_aspect(pred, true, ic)["auprc"] == 0.0
        legacy = tb.evaluate_aspect(pred, true, ic, min_tau=0.0, anchor_origin=True)
        assert legacy["auprc"] == pytest.approx(0.5)


class TestShuffleDeterminism:
    def test_seed_is_deterministic(self):
        dg = {"D1": {"GO:leaf": 1.0}, "D2": {"GO:mid": 2.0}, "D3": {"GO:other": 3.0}}
        a = tb.shuffle_domain_go(dg, seed=42)
        b = tb.shuffle_domain_go(dg, seed=42)
        assert a == b
        # keys preserved, association sets permuted among them
        assert set(a) == set(dg)


class TestFilterByIC:
    def test_drops_low_information_terms_from_truth_and_preds(self):
        ic = {"GO:leaf": 5.0, "GO:mid": 1.0}  # mid is near-universal, low IC
        true = {"P1": {"GO:leaf", "GO:mid"}}
        preds = {"P1": {"GO:leaf": 9.0, "GO:mid": 9.0}}
        assert tb.filter_by_ic(true, ic, min_ic=2.0) == {"P1": {"GO:leaf"}}
        assert tb.filter_by_ic(preds, ic, min_ic=2.0) == {"P1": {"GO:leaf": 9.0}}

    def test_zero_floor_is_noop(self):
        ic = {"GO:leaf": 5.0}
        true = {"P1": {"GO:leaf"}}
        assert tb.filter_by_ic(true, ic, min_ic=0.0) == true

    def test_protein_emptied_by_filter_is_dropped(self):
        ic = {"GO:mid": 1.0}
        true = {"P1": {"GO:mid"}}
        assert tb.filter_by_ic(true, ic, min_ic=2.0) == {}


class TestRestrictToAspect:
    def test_splits_predictions_and_truesets(self):
        term_aspect = {"GO:leaf": "BP", "GO:mf1": "MF"}
        preds = {"P1": {"GO:leaf": 5.0, "GO:mf1": 9.0}}
        true = {"P1": {"GO:leaf", "GO:mf1"}}
        assert tb.restrict_to_aspect(preds, "BP", term_aspect) == {
            "P1": {"GO:leaf": 5.0}
        }
        assert tb.restrict_to_aspect(true, "MF", term_aspect) == {"P1": {"GO:mf1"}}
