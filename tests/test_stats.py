"""Unit tests for statistical estimators (offline, deterministic)."""

from __future__ import annotations

import pytest

from tair12audit.stats import (
    clopper_pearson_ci,
    cluster_bootstrap_ci,
    logistic_year_trend,
    wilson_ci,
)


def test_wilson_ci_bounds_and_extremes() -> None:
    zero = wilson_ci(0, 50)
    assert zero.proportion == 0.0
    assert zero.ci_low == 0.0
    assert 0.05 < zero.ci_high < 0.09

    full = wilson_ci(50, 50)
    assert full.proportion == 1.0
    assert 0.91 < full.ci_low < 0.95
    assert full.ci_high == 1.0

    mid = wilson_ci(10, 40)
    assert mid.proportion == pytest.approx(0.25)
    assert 0.14 < mid.ci_low < 0.25 < mid.ci_high < 0.41

    empty = wilson_ci(0, 0)
    assert empty.proportion == 0.0


def test_wilson_ci_rejects_invalid_counts() -> None:
    with pytest.raises(ValueError):
        wilson_ci(6, 5)
    with pytest.raises(ValueError):
        wilson_ci(-1, 5)


def test_clopper_pearson_exact_ci() -> None:
    res = clopper_pearson_ci(49, 50)
    assert res.proportion == pytest.approx(0.98)
    assert 0.89 < res.ci_low < 0.98 < res.ci_high < 1.0

    all_ok = clopper_pearson_ci(50, 50)
    assert all_ok.ci_high == 1.0
    assert all_ok.ci_low == pytest.approx(0.025 ** (1 / 50), rel=1e-4)


def test_cluster_bootstrap_deterministic_and_seeded() -> None:
    clusters = {
        "PMC1": [1, 1, 1],
        "PMC2": [0, 0],
        "PMC3": [0, 1],
        "PMC4": [0, 0, 0],
    }
    r1 = cluster_bootstrap_ci(clusters, n_boot=2000, seed=20261130)
    r2 = cluster_bootstrap_ci(clusters, n_boot=2000, seed=20261130)
    assert r1 == r2
    assert r1.total == 10
    assert r1.successes == 4
    assert r1.proportion == pytest.approx(0.4)
    assert 0.0 <= r1.ci_low <= r1.proportion <= r1.ci_high <= 1.0


def test_logistic_year_trend_direction() -> None:
    years = [2010, 2011, 2012, 2013, 2022, 2023, 2024, 2025] * 5
    # Older papers have higher staleness than recent papers
    outcomes = [1, 1, 1, 0, 0, 0, 0, 0] * 5
    fit = logistic_year_trend(years, outcomes)
    assert fit["n"] == 40
    assert fit["slope_log_odds_per_year"] is not None
    assert fit["slope_log_odds_per_year"] < 0.0
    assert fit["odds_ratio_per_year"] is not None
    assert fit["odds_ratio_per_year"] < 1.0
    assert fit["p_value"] is not None
    assert fit["p_value"] < 0.01
