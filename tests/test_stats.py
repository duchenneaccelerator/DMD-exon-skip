"""Tests for the shared rank statistics.

These guard one specific failure, because it has now bitten this project
twice. Ranking by sort position instead of by average rank turns a column of
repeated values into the input order. Correlate that against anything that
also follows the input order and a strong correlation appears from nothing.

It produced rho +0.917 in the MFASS window test, where most windows had a
splice-disrupting-variant rate of exactly zero. It produced rho +0.689
between exon number and measured skipping, because 45% of the measurements
are tied on percent-skipping and the export is 97.7% sorted by exon number
within each source; tie-averaged that figure is -0.341.
"""

from __future__ import annotations

import math

import pytest

from dmdskip.stats import partial_spearman, ranks, spearman


class TestRanks:
    def test_distinct_values_rank_in_order(self):
        assert ranks([10.0, 30.0, 20.0]) == [0.0, 2.0, 1.0]

    def test_tied_values_share_the_mean_position(self):
        assert ranks([5.0, 5.0]) == [0.5, 0.5]
        assert ranks([1.0, 7.0, 7.0, 7.0, 9.0]) == [0.0, 2.0, 2.0, 2.0, 4.0]

    def test_an_all_tied_column_ranks_flat(self):
        assert ranks([3.0] * 6) == [2.5] * 6

    def test_ranks_do_not_depend_on_input_order(self):
        a = ranks([0.0, 0.0, 0.0, 1.0])
        b = ranks([1.0, 0.0, 0.0, 0.0])
        assert sorted(a) == sorted(b)
        assert a[:3] == [1.0, 1.0, 1.0] and b[1:] == [1.0, 1.0, 1.0]


class TestSpearman:
    def test_monotone_relationships(self):
        a = [1.0, 2.0, 3.0, 4.0]
        assert spearman(a, [2.0, 4.0, 6.0, 8.0]) == pytest.approx(1.0)
        assert spearman(a, [8.0, 6.0, 4.0, 2.0]) == pytest.approx(-1.0)

    def test_a_constant_column_correlates_with_nothing(self):
        # The regression this module exists for. Index tie-breaking would
        # return +1.0 here.
        assert math.isnan(spearman([0.0] * 8, [float(i) for i in range(8)]))

    def test_a_mostly_tied_column_does_not_track_input_order(self):
        mostly_tied = [0.0] * 9 + [1.0]
        position = [float(i) for i in range(10)]
        assert abs(spearman(mostly_tied, position)) < 0.60

    def test_known_value_with_ties(self):
        # Ranks are [0.5, 0.5, 2, 3] and [0, 1.5, 1.5, 3].
        assert spearman([1.0, 1.0, 2.0, 3.0], [1.0, 2.0, 2.0, 3.0]) == pytest.approx(
            0.8333333333, abs=1e-6
        )

    def test_too_short_is_nan_not_an_error(self):
        assert math.isnan(spearman([1.0, 2.0], [3.0, 4.0]))

    def test_length_mismatch_raises(self):
        with pytest.raises(ValueError):
            spearman([1.0, 2.0, 3.0], [1.0, 2.0])


class TestPartialSpearman:
    def test_it_shrinks_a_correlation_a_third_variable_drives(self):
        driver = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
        a = [1.0, 2.0, 3.0, 4.0, 6.0, 5.0]
        b = [2.0, 1.0, 3.0, 4.0, 5.0, 6.0]
        assert partial_spearman(a, b, driver) < spearman(a, b)

    def test_an_unrelated_control_leaves_the_correlation_alone(self):
        a = [1.0, 2.0, 3.0, 4.0, 5.0]
        b = [1.0, 2.0, 3.0, 4.0, 5.0]
        control = [3.0, 1.0, 4.0, 1.5, 2.0]
        raw = spearman(a, b)
        assert partial_spearman(a, b, control) == pytest.approx(raw, abs=1e-9)

    def test_a_perfectly_collinear_control_is_nan_not_zero(self):
        shared = [1.0, 2.0, 3.0, 4.0, 5.0]
        assert math.isnan(partial_spearman(list(shared), list(shared), shared))
