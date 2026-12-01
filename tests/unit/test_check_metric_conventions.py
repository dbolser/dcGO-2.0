"""Unit tests for the evaluator-convention check (VALIDATION_PLAN §4).

The committed numbers are only comparable with the alternatives if the
alternatives are computed on the same curves and the same bootstrap
resamples, so that is what these pin: the committed metrics come back
unchanged, the AUPRC anchor is exactly the triangle the predict-nothing point
adds, the CAFA floor only removes thresholds, and the chunked exact curve is
the one-panel curve.
"""

import importlib.util
import sys
from pathlib import Path

import numpy as np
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
rs = _load("resampling")
cm = _load("check_metric_conventions")

TRUTH = {"P1": {"GO:a", "GO:b"}, "P2": {"GO:b", "GO:c"}, "P3": {"GO:a"}}
# p-score-like: each protein's weakest term scaled to exactly 0.
PREDS = {
    "P1": {"GO:a": 1.0, "GO:b": 0.4, "GO:z": 0.0},
    "P2": {"GO:x": 1.0, "GO:b": 0.0005, "GO:c": 0.0},
    "P3": {"GO:a": 0.7, "GO:c": 0.0},
}
IC = {"GO:a": 1.0, "GO:b": 2.0, "GO:c": 3.0, "GO:x": 5.0, "GO:z": 6.0}


def _panel(pred=PREDS):
    return rs.build_panel(pred, TRUTH, IC, tb._candidate_thresholds(pred))


class TestConventionMetrics:
    def test_committed_metrics_come_back_unchanged(self):
        panel = _panel()
        got = cm.convention_metrics(panel)
        ref = rs.panel_metrics(panel, min_tau=0.0, anchor_origin=True)
        assert got["f_max"] == ref["f_max"]
        assert got["auprc"] == ref["auprc"]

    def test_the_alternatives_are_panel_metrics_current_defaults(self):
        panel = _panel()
        got, ref = cm.convention_metrics(panel, th_step=0.001), rs.panel_metrics(panel)
        assert got["f_max_cafa_floor"] == ref["f_max"]
        assert got["f_max_tau_cafa_floor"] == ref["f_max_tau"]
        assert got["auprc_no_anchor"] == ref["auprc"]

    def test_anchor_is_the_triangle_to_the_strictest_cutoff(self):
        panel = _panel()
        curve = rs.panel_curve(panel)
        # The sentinel predicts nothing: recall 0, precision 0.
        assert curve.coverage[-1] == 0.0 and curve.recall[-1] == 0.0
        top = np.nonzero(curve.coverage > 0)[0][-1]
        got = cm.convention_metrics(panel)
        assert got["auprc_anchor"] == pytest.approx(
            curve.recall[top] * curve.precision[top] / 2
        )
        assert got["auprc_no_anchor"] == pytest.approx(
            got["auprc"] - got["auprc_anchor"]
        )

    def test_cafa_floor_drops_only_the_thresholds_below_th_step(self):
        panel = _panel()
        curve = rs.panel_curve(panel)
        got = cm.convention_metrics(panel, th_step=0.001)
        reachable = panel.thresholds >= 0.001
        assert got["f_max_cafa_floor"] == pytest.approx(curve.f[reachable].max())
        assert got["f_max_tau_cafa_floor"] >= 0.001
        # Here the best cutoff is 0 (predict every scored term), below the grid.
        assert got["f_max"] > got["f_max_cafa_floor"]
        assert (
            cm.convention_metrics(panel, th_step=0.0)["f_max_cafa_floor"]
            == (got["f_max"])
        )

    def test_resampled_rows(self):
        panel = _panel()
        idx = np.array([0, 0, 2])
        got = cm.convention_metrics(panel, idx)
        ref = rs.panel_metrics(panel, idx, min_tau=0.0, anchor_origin=True)
        assert got["f_max"] == ref["f_max"] and got["auprc"] == ref["auprc"]


class TestSweeps:
    def test_exact_thresholds_are_every_score_plus_the_sentinel(self):
        taus = cm.exact_thresholds(PREDS)
        scores = sorted({s for t in PREDS.values() for s in t.values()})
        assert taus[:-1] == scores
        assert taus[-1] == tb._candidate_thresholds(PREDS)[-1] > scores[-1]

    def test_quantile_sweep_has_no_even_grid(self):
        many = {"P1": {f"GO:t{i}": (i / 999) ** 4 for i in range(1000)}}
        taus = cm.quantile_sweep(many)
        assert len(taus) == 52  # 51 quantiles + the sentinel
        assert set(taus[:-1]) <= set(many["P1"].values())

    def test_chunked_curve_equals_one_panel(self):
        taus = cm.exact_thresholds(PREDS)
        ref = rs.panel_metrics(
            rs.build_panel(PREDS, TRUTH, IC, taus), min_tau=0.0, anchor_origin=True
        )
        got = cm.sweep_metrics(PREDS, TRUTH, IC, taus, chunk=2)
        for key in ("f_max", "auprc", "s_min"):
            assert got[key] == pytest.approx(ref[key], abs=1e-15), key


class TestSameResamples:
    def test_bootstrap_seed_matches_the_former_inline_derivation(self):
        rng = np.random.default_rng(0)
        per_aspect = {a: int(rng.integers(0, 2**31 - 1)) for a in ("BP", "MF", "CC")}
        for aspect in ("BP", "MF", "CC"):
            for min_ic in (0.0, 2.0, 4.0):
                assert cm.abl.bootstrap_seed(0, aspect, min_ic) == (
                    per_aspect[aspect] + int(min_ic * 1000)
                )

    def test_another_evaluate_scores_the_same_resamples(self):
        panels = {"a": _panel(), "b": _panel({"P1": {"GO:a": 0.9}})}
        # panel_metrics' defaults are the conventions convention_metrics calls
        # f_max_cafa_floor / auprc_no_anchor, so the same resamples must agree.
        ref = rs.paired_bootstrap(panels, ("f_max", "auprc"), n_replicates=25, seed=5)
        got = rs.paired_bootstrap(
            panels,
            ("f_max_cafa_floor", "auprc_no_anchor"),
            n_replicates=25,
            seed=5,
            evaluate=cm.convention_metrics,
        )
        for name in panels:
            np.testing.assert_array_equal(
                got[f"{name}::f_max_cafa_floor"], ref[f"{name}::f_max"]
            )
            np.testing.assert_array_equal(
                got[f"{name}::auprc_no_anchor"], ref[f"{name}::auprc"]
            )


def _committed_methods(table):
    """The ``method`` column of a committed ablation_metrics.tsv."""
    with open(table) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        return {
            line.rstrip("\n").split("\t")[header.index("method")] for line in handle
        }


class TestDefaultScore:
    """The tool reproduces a committed cell before it measures anything, so
    its default score must be the one its default cell was scored on."""

    TABLE = cm._HERE / "ablation_metrics.tsv"

    def test_the_default_is_the_score_of_the_default_committed_cell(self):
        committed = _committed_methods(self.TABLE)
        assert cm.abl.table_score(committed) == cm.DEFAULT_SCORE
        assert (
            cm.abl.score_choice_problem(committed, cm.DEFAULT_SCORE, self.TABLE) is None
        )

    def test_every_method_scored_by_default_has_a_committed_row(self):
        # What _score_cell looks up per method: the h-score layout's
        # <rung>__q names are not in a cell scored on -log10(q), and were a
        # KeyError while the h-score was the only choice.
        committed = _committed_methods(self.TABLE)
        scored = {r.name for r in cm.abl.LADDER} | {"naive"}
        assert cm.DEFAULT_SCORE == "q"  # so build_methods adds no __q variants
        assert scored <= committed
        assert not any(f"{name}__q" in committed for name in scored)

    def test_the_other_score_is_refused_by_name(self):
        committed = _committed_methods(self.TABLE)
        problem = cm.abl.score_choice_problem(committed, "h", self.TABLE)
        assert problem is not None and problem.endswith("pass --score q")
