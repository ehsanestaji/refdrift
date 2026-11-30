"""Statistical estimators for proportions, clustered lists, hand checks, and year trends."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass

import numpy as np
from scipy import optimize, stats


@dataclass(frozen=True)
class ProportionInterval:
    """Point estimate and confidence interval for a binomial proportion."""

    successes: int
    total: int
    proportion: float
    ci_low: float
    ci_high: float
    method: str


def wilson_ci(successes: int, total: int, alpha: float = 0.05) -> ProportionInterval:
    """Compute Wilson score confidence interval for a proportion."""
    if total < 0 or successes < 0 or successes > total:
        raise ValueError(f"Invalid counts: successes={successes}, total={total}")
    if total == 0:
        return ProportionInterval(0, 0, 0.0, 0.0, 0.0, "wilson")

    z = float(stats.norm.ppf(1.0 - alpha / 2.0))
    z2 = z * z
    p = successes / total
    denom = 1.0 + z2 / total
    center = (p + z2 / (2.0 * total)) / denom
    half = (z / denom) * float(np.sqrt((p * (1.0 - p) / total) + (z2 / (4.0 * total * total))))
    low = max(0.0, center - half)
    high = min(1.0, center + half)
    return ProportionInterval(successes, total, p, low, high, "wilson")


def clopper_pearson_ci(successes: int, total: int, alpha: float = 0.05) -> ProportionInterval:
    """Compute exact Clopper-Pearson binomial confidence interval."""
    if total < 0 or successes < 0 or successes > total:
        raise ValueError(f"Invalid counts: successes={successes}, total={total}")
    if total == 0:
        return ProportionInterval(0, 0, 0.0, 0.0, 0.0, "clopper_pearson")

    p = successes / total
    low = (
        0.0
        if successes == 0
        else float(stats.beta.ppf(alpha / 2.0, successes, total - successes + 1))
    )
    high = (
        1.0
        if successes == total
        else float(stats.beta.ppf(1.0 - alpha / 2.0, successes + 1, total - successes))
    )
    return ProportionInterval(successes, total, p, low, high, "clopper_pearson")


def cluster_bootstrap_ci(
    clusters: Mapping[str, Sequence[int]],
    n_boot: int = 10000,
    seed: int = 20261130,
    alpha: float = 0.05,
) -> ProportionInterval:
    """Cluster bootstrap confidence interval resampling papers with replacement."""
    non_empty = [np.asarray(vals, dtype=np.float64) for vals in clusters.values() if len(vals) > 0]
    if not non_empty:
        return ProportionInterval(0, 0, 0.0, 0.0, 0.0, "cluster_bootstrap")

    totals = np.array([arr.size for arr in non_empty], dtype=np.float64)
    hits = np.array([arr.sum() for arr in non_empty], dtype=np.float64)
    total_lists = int(totals.sum())
    total_hits = int(hits.sum())
    point = float(total_hits / total_lists)

    n_clusters = len(non_empty)
    if n_clusters == 1:
        w = wilson_ci(total_hits, total_lists, alpha=alpha)
        return ProportionInterval(
            total_hits,
            total_lists,
            point,
            w.ci_low,
            w.ci_high,
            "cluster_bootstrap_single",
        )

    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n_clusters, size=(n_boot, n_clusters))
    boot_hits = hits[idx].sum(axis=1)
    boot_totals = totals[idx].sum(axis=1)
    boot_props = boot_hits / boot_totals
    low = float(np.quantile(boot_props, alpha / 2.0))
    high = float(np.quantile(boot_props, 1.0 - alpha / 2.0))
    return ProportionInterval(total_hits, total_lists, point, low, high, "cluster_bootstrap")


def logistic_year_trend(
    years: Sequence[int],
    outcomes: Sequence[int],
    base_year: int = 2010,
) -> dict[str, float | int | None]:
    """Fit logistic regression of binary outcome on (year - base_year) with LRT p-value."""
    if len(years) != len(outcomes):
        raise ValueError("years and outcomes must have equal length")
    n = len(years)
    if n < 3:
        return {
            "n": n,
            "slope_log_odds_per_year": None,
            "se": None,
            "odds_ratio_per_year": None,
            "lrt_chi2": None,
            "p_value": None,
        }

    x = np.asarray(years, dtype=np.float64) - float(base_year)
    y = np.asarray(outcomes, dtype=np.float64)
    if np.all(y == 0.0) or np.all(y == 1.0) or np.all(x == x[0]):
        return {
            "n": n,
            "slope_log_odds_per_year": 0.0,
            "se": None,
            "odds_ratio_per_year": 1.0,
            "lrt_chi2": 0.0,
            "p_value": None,
        }

    design = np.column_stack([np.ones_like(x), x])

    def neg_log_lik(beta: np.ndarray) -> float:
        eta = design @ beta
        return float(np.sum(np.logaddexp(0.0, eta) - y * eta))

    def grad(beta: np.ndarray) -> np.ndarray:
        eta = design @ beta
        p = stats.logistic.cdf(eta)
        return design.T @ (p - y)

    p0 = float(np.clip(y.mean(), 1e-6, 1.0 - 1e-6))
    null_nll = float(-np.sum(y * np.log(p0) + (1.0 - y) * np.log(1.0 - p0)))
    init = np.array([np.log(p0 / (1.0 - p0)), 0.0], dtype=np.float64)
    res = optimize.minimize(neg_log_lik, init, jac=grad, method="BFGS")
    beta_hat = res.x
    full_nll = float(res.fun)

    lrt_chi2 = max(0.0, 2.0 * (null_nll - full_nll))
    p_val = float(stats.chi2.sf(lrt_chi2, df=1))

    probs = stats.logistic.cdf(design @ beta_hat)
    weights = probs * (1.0 - probs)
    fisher = design.T @ (design * weights[:, None])
    try:
        cov = np.linalg.inv(fisher)
        se_slope = float(np.sqrt(max(cov[1, 1], 0.0)))
    except np.linalg.LinAlgError:
        se_slope = None

    slope = float(beta_hat[1])
    odds_ratio = float(np.exp(np.clip(slope, -20.0, 20.0)))
    return {
        "n": n,
        "intercept_log_odds": float(beta_hat[0]),
        "slope_log_odds_per_year": slope,
        "se": se_slope,
        "odds_ratio_per_year": odds_ratio,
        "lrt_chi2": lrt_chi2,
        "p_value": p_val,
    }


def _fit_logit(design: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, float]:
    def nll(beta: np.ndarray) -> float:
        eta = design @ beta
        return float(np.sum(np.logaddexp(0.0, eta) - y * eta))

    def grad(beta: np.ndarray) -> np.ndarray:
        return design.T @ (stats.logistic.cdf(design @ beta) - y)

    res = optimize.minimize(nll, np.zeros(design.shape[1]), jac=grad, method="BFGS")
    return res.x, float(res.fun)


def logistic_multi(
    covariates: Mapping[str, Sequence[float]],
    outcomes: Sequence[int],
) -> dict[str, dict[str, float]]:
    """Multivariable logistic regression with per-covariate odds ratio and drop-one LRT p-value."""
    y = np.asarray(outcomes, dtype=np.float64)
    names = list(covariates)
    cols = [np.asarray(covariates[k], dtype=np.float64) for k in names]
    design = np.column_stack([np.ones_like(y), *cols])
    beta, full_nll = _fit_logit(design, y)
    probs = stats.logistic.cdf(design @ beta)
    fisher = design.T @ (design * (probs * (1.0 - probs))[:, None])
    se = np.sqrt(np.clip(np.diag(np.linalg.pinv(fisher)), 0.0, None))
    out: dict[str, dict[str, float]] = {}
    for i, name in enumerate(names, start=1):
        _, reduced_nll = _fit_logit(np.delete(design, i, axis=1), y)
        chi2 = max(0.0, 2.0 * (reduced_nll - full_nll))
        b = float(beta[i])
        out[name] = {
            "log_odds": round(b, 6),
            "odds_ratio": round(float(np.exp(b)), 4),
            "or_ci_low": round(float(np.exp(b - 1.96 * se[i])), 4),
            "or_ci_high": round(float(np.exp(b + 1.96 * se[i])), 4),
            "lrt_p_value": float(stats.chi2.sf(chi2, df=1)),
        }
    return out
