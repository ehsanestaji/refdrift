import math

import numpy as np

from tair12audit.a1_robustness import list_category
from tair12audit.enrich_null import compare_profiles
from tair12audit.stats import logistic_multi


def test_logistic_multi_recovers_size_effect() -> None:
    rng = np.random.default_rng(1)
    x = rng.uniform(1, 4, 2000)
    noise = rng.normal(size=2000)
    p = 1 / (1 + np.exp(-(-6 + 2.0 * x)))
    y = (rng.uniform(size=2000) < p).astype(int)
    fit = logistic_multi({"x": x.tolist(), "noise": noise.tolist()}, y.tolist())
    assert abs(math.log(fit["x"]["odds_ratio"]) - 2.0) < 0.3
    assert fit["x"]["lrt_p_value"] < 1e-10
    assert fit["noise"]["lrt_p_value"] > 0.001


def test_list_category_screens() -> None:
    base = {"frac": 0.9, "header": "Gene ID", "n": 120}
    assert list_category(base) == "arabidopsis_gene_list"
    assert list_category({**base, "frac": 0.2}) == "description_column"
    assert list_category({**base, "header": "Best hit (Vitis vinifera)"}) == "cross_species_homolog"
    assert list_category({**base, "n": 9000}) == "genome_scale_table"


def test_compare_profiles_identity_and_shift() -> None:
    a = {"GO:1": (1e-6, 1e-4), "GO:2": (1e-3, 0.04), "GO:3": (0.2, 0.6)}
    same = compare_profiles(a, dict(a))
    assert not same["any_shift"] and same["sig_jaccard"] == 1.0 and same["n_crossing"] == 0
    b = {**a, "GO:2": (2e-3, 0.06)}
    shifted = compare_profiles(a, b)
    assert shifted["any_shift"] and shifted["n_crossing"] == 1
    assert shifted["n_crossing_q_0p01_to_0p05"] == 1
    assert shifted["sig_jaccard"] == 0.5
