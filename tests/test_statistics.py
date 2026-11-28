import numpy as np
import pandas as pd

from src import statistics as S


def test_sign_flip_exact():
    p, m = S.sign_flip_pvalue(np.array([1.0, 1.0, 1.0]))
    assert m == "exact" and abs(p - 2 / 8) < 1e-12
    assert S.sign_flip_pvalue(np.zeros(5))[0] == 1.0
    p2, _ = S.sign_flip_pvalue(np.array([1.0, -1.0, 2.0, -2.0]))
    assert p2 == 1.0


def test_holm():
    adj = S.holm([0.01, 0.04, 0.03, 0.5])
    assert np.allclose(adj, [0.04, 0.09, 0.09, 0.5])


def test_bootstrap_ci_deterministic():
    x = np.arange(10.0)
    assert S.bootstrap_ci(x, seed=1) == S.bootstrap_ci(x, seed=1)
    lo, hi = S.bootstrap_ci(x, seed=1)
    assert lo < x.mean() < hi


def test_paired_differences_requires_pairs():
    df = pd.DataFrame({"reference_id": ["a", "b", "a"], "condition": ["X", "X", "Y"], "source_group": "g",
                       "length": 10, "neutrality": [0.1, 0.2, 0.3]})
    import pytest
    with pytest.raises(ValueError):
        S.paired_differences(df, [{"name": "c", "group": "g", "a": "X", "b": "Y"}], ["neutrality"])
    ok = df[df.reference_id == "a"]
    d = S.paired_differences(ok, [{"name": "c", "group": "g", "a": "X", "b": "Y"}], ["neutrality"])
    assert np.isclose(d.diff_b_minus_a.iloc[0], 0.2)
