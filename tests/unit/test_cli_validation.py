"""The runner rejects nonsensical parameters instead of running on them.

`ENGINEERING_SCIENTIFIC_REVIEW_TODOS.md` (P0): "Validate CLI parameters: FDR
range, positive batch size and core count, shrinkage range, supported
input/species selection …". argparse checks types, not ranges, so before this
an `--fdr-threshold 5` accepted every test as significant and a
`--shrinkage-strength 2` extrapolated past the prior — both of them silently,
and an hour into a run.

Also covers `calculate_hypergeometric_score`'s failure value. It used to return
50.0, which was a plausible medium-confidence score on the 1–100 scale the
function reports genuine results on, so a numerical failure was
indistinguishable from a real answer in the exported column.
"""

from __future__ import annotations

import argparse
import math

import pytest

import numpy as np
from scipy.stats import hypergeom

from run_dcgo_human import (
    calculate_hypergeometric_score,
    combined_hyper_score,
    validate_arguments,
)


def _args(**overrides) -> argparse.Namespace:
    """A parameter set that passes validation, with fields overridable."""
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


@pytest.fixture
def parser() -> argparse.ArgumentParser:
    """A parser whose .error() raises SystemExit(2), as argparse's does."""
    return argparse.ArgumentParser(prog="dcgo")


class TestAcceptsValidArguments:
    def test_defaults_pass(self, parser: argparse.ArgumentParser) -> None:
        validate_arguments(_args(), parser)

    @pytest.mark.parametrize("threshold", [1e-12, 0.01, 0.05, 1.0])
    def test_fdr_boundaries(
        self, threshold: float, parser: argparse.ArgumentParser
    ) -> None:
        validate_arguments(_args(fdr_threshold=threshold), parser)


class TestRejectsInvalidArguments:
    @pytest.mark.parametrize(
        "overrides, expected",
        [
            ({"fdr_threshold": 5.0}, "--fdr-threshold"),
            ({"fdr_threshold": 0.0}, "--fdr-threshold"),
            ({"fdr_threshold": -0.1}, "--fdr-threshold"),
            ({"batch_size": 0}, "--batch-size"),
            ({"batch_size": -1}, "--batch-size"),
            ({"min_support": -1}, "--min-support"),
            ({"min_ic": -0.5}, "--min-ic"),
            # NaN passes every plain comparison and would write invalid JSON
            # into the manifest; infinity would drop every association.
            ({"min_ic": float("nan")}, "--min-ic"),
            ({"min_ic": float("inf")}, "--min-ic"),
            ({"num_cores": 0}, "--num-cores"),
            ({"num_cores": -4}, "--num-cores"),
            ({"species": ""}, "--species"),
            ({"species": "../etc/passwd"}, "--species"),
        ],
    )
    def test_exits_two_and_names_the_option(
        self,
        overrides: dict,
        expected: str,
        parser: argparse.ArgumentParser,
        capsys: pytest.CaptureFixture,
    ) -> None:
        with pytest.raises(SystemExit) as excinfo:
            validate_arguments(_args(**overrides), parser)
        assert excinfo.value.code == 2
        assert expected in capsys.readouterr().err

    def test_fdr_above_one_explains_why(
        self, parser: argparse.ArgumentParser, capsys: pytest.CaptureFixture
    ) -> None:
        """The message should say what goes wrong, not just that it is invalid."""
        with pytest.raises(SystemExit):
            validate_arguments(_args(fdr_threshold=5.0), parser)
        assert "every test significant" in capsys.readouterr().err


class TestHypergeometricScoreFailureValue:
    def test_returns_nan_not_a_plausible_score(self) -> None:
        """A failure must be visibly missing, not mid-range.

        Negative cell counts are not a reachable contingency table; they stand
        in for whatever numerical failure trips the except branch.
        """
        score = calculate_hypergeometric_score(-1, -1, -1, -1)
        assert math.isnan(score), f"expected NaN for an unusable table, got {score}"

    def test_empty_margin_is_zero_not_nan(self) -> None:
        """A null with no variance is a real answer of zero, not a failure."""
        assert calculate_hypergeometric_score(0, 0, 10, 100) == 0.0
        assert calculate_hypergeometric_score(0, 10, 0, 100) == 0.0

    def test_is_the_hypergeometric_z_score(self) -> None:
        """(observed - expected) / sd under Hypergeometric(n, k, m)."""
        a, b, c, d = 30, 5, 5, 200
        n, k, m = a + b + c + d, a + c, a + b
        mean = k * m / n
        var = k * m * (n - k) * (n - m) / (n**2 * (n - 1))
        expected = (a - mean) / math.sqrt(var)
        assert calculate_hypergeometric_score(a, b, c, d) == pytest.approx(expected)
        assert expected > 1.0

    def test_is_unbounded_and_signed(self) -> None:
        """No 1-100 clipping: strong tables exceed 100, depletion goes negative."""
        assert calculate_hypergeometric_score(2000, 10, 10, 50000) > 100.0
        assert calculate_hypergeometric_score(0, 10, 10, 100) < 0.0

    @pytest.mark.parametrize(
        "a, b, c, d",
        [
            (30, 5, 5, 200),
            (3, 0, 0, 20000),  # a rare, perfectly associated pair
            (2, 40, 7, 900),
            (0, 10, 10, 100),  # depletion
            (2000, 10, 10, 50000),
            (1, 1, 1, 1),
        ],
    )
    def test_matches_scipy_hypergeom_mean_and_sd(
        self, a: int, b: int, c: int, d: int
    ) -> None:
        """Independent of the function's own algebra.

        scipy's ``hypergeom(M, n, N)``: population ``M`` = all proteins, ``n``
        of them successes = domain carriers (a + c), ``N`` draws = term
        carriers (a + b); the statistic is the overlap ``a``.
        """
        dist = hypergeom(M=a + b + c + d, n=a + c, N=a + b)
        expected = (a - dist.mean()) / dist.std()
        assert calculate_hypergeometric_score(a, b, c, d) == pytest.approx(
            expected, rel=1e-9
        )


class TestCombinedHyperScore:
    """The exported h-score is the smaller of the overall and relative scores."""

    OVERALL = (60, 0, 0, 90)  # a perfect association in a universe of 150
    #: The same pair inside its parental background of 90 proteins: still
    #: perfect, but a smaller population, so a smaller z-score.
    RELATIVE = [[60, 0], [0, 30]]

    def _tables(self, *tables: list[list[int]]) -> np.ndarray:
        return np.array(tables, dtype=np.int32)

    def test_relative_inference_off_gives_the_overall_score(self) -> None:
        overall = calculate_hypergeometric_score(*self.OVERALL)
        assert combined_hyper_score(0, *self.OVERALL, None) == overall

    def test_the_smaller_relative_score_governs(self) -> None:
        overall = calculate_hypergeometric_score(*self.OVERALL)
        relative = calculate_hypergeometric_score(60, 0, 0, 30)
        assert relative < overall
        score = combined_hyper_score(0, *self.OVERALL, self._tables(self.RELATIVE))
        assert score == relative

    def test_the_smaller_overall_score_governs(self) -> None:
        """min, not "always the relative one"."""
        weak_overall = (5, 20, 20, 200)
        overall = calculate_hypergeometric_score(*weak_overall)
        assert calculate_hypergeometric_score(60, 0, 0, 30) > overall
        score = combined_hyper_score(0, *weak_overall, self._tables(self.RELATIVE))
        assert score == overall

    def test_an_untested_relative_table_falls_back_to_the_overall_score(self) -> None:
        """All zeros means the relative test was never run (e.g. a root term)."""
        overall = calculate_hypergeometric_score(*self.OVERALL)
        untested = [[0, 0], [0, 0]]
        assert combined_hyper_score(0, *self.OVERALL, self._tables(untested)) == overall

    def test_the_index_selects_the_pairs_own_relative_table(self) -> None:
        tables = self._tables([[0, 0], [0, 0]], self.RELATIVE)
        overall = calculate_hypergeometric_score(*self.OVERALL)
        assert combined_hyper_score(0, *self.OVERALL, tables) == overall
        assert combined_hyper_score(1, *self.OVERALL, tables) < overall

    def test_a_tested_relative_table_with_no_variance_scores_zero(self) -> None:
        """Every background protein carries both: tested, and uninformative."""
        tables = self._tables([[60, 0], [0, 0]])
        assert combined_hyper_score(0, *self.OVERALL, tables) == 0.0


class TestOddsRatioInterval:
    """The interval published beside each association's contingency cells."""

    def test_brackets_the_point_estimate(self) -> None:
        from run_dcgo_human import odds_ratio_interval

        a, b, c, d = 30, 5, 5, 200
        low, high = odds_ratio_interval(a, b, c, d)
        point = (a * d) / (b * c)
        assert low < point < high

    def test_a_sparse_table_gives_a_wide_interval(self) -> None:
        """The whole point: FDR significance alone hides fragility."""
        from run_dcgo_human import odds_ratio_interval

        sparse_low, sparse_high = odds_ratio_interval(2, 1, 1, 100)
        dense_low, dense_high = odds_ratio_interval(200, 100, 100, 10000)
        # Same odds ratio, two orders of magnitude apart in support.
        assert (sparse_high / sparse_low) > (dense_high / dense_low)

    def test_zero_cell_is_haldane_corrected_not_infinite(self) -> None:
        from run_dcgo_human import odds_ratio_interval

        low, high = odds_ratio_interval(10, 0, 5, 100)
        assert math.isfinite(low) and math.isfinite(high)
        assert low > 0

    def test_negative_cells_are_nan(self) -> None:
        from run_dcgo_human import odds_ratio_interval

        low, high = odds_ratio_interval(-1, 5, 5, 100)
        assert math.isnan(low) and math.isnan(high)

    def test_cells_reconstruct_the_reported_odds_ratio(self) -> None:
        """Publishing a/b/c/d is only useful if they reproduce the row.

        `fisher_exact_vectorized_batch` computes the odds ratio as (a*d)/(b*c);
        a reader recomputing from the exported cells must land on the same
        number, or the columns are decoration.
        """
        import numpy as np

        from src.vectorized_fisher import fisher_exact_vectorized_batch

        tables = np.array([[[30, 5], [5, 200]], [[7, 2], [3, 88]]], dtype=np.int32)
        odds_ratios, _pvalues = fisher_exact_vectorized_batch(tables)
        for table, reported in zip(tables, odds_ratios):
            a, b = int(table[0, 0]), int(table[0, 1])
            c, d = int(table[1, 0]), int(table[1, 1])
            assert (a * d) / (b * c) == pytest.approx(reported)
