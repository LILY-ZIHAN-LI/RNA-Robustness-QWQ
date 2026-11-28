"""Reference-level statistics.

The observational unit is the reference sequence. The 3L mutant neighbourhood is a finite
census conditional on the sequence and model, so no binomial / per-mutant inference is done.
Inference (where n permits) uses paired sign-flip permutation tests over reference units and
percentile bootstrap CIs over reference units; Holm correction is applied across the family
of predeclared primary tests listed in the config.
"""
from __future__ import annotations

import itertools
import math

import numpy as np
import pandas as pd
from scipy import stats as sstats


def sign_flip_pvalue(d: np.ndarray, n_mc: int = 200_000, seed: int = 0) -> tuple[float, str]:
    """Two-sided paired sign-flip permutation p-value for H0: distribution of d symmetric about 0.
    Statistic: |mean(d)|. Exact enumeration for n <= 20, Monte Carlo otherwise."""
    d = np.asarray(d, float)
    d = d[~np.isnan(d)]
    n = len(d)
    if n == 0:
        return float("nan"), "none"
    obs = abs(d.mean())
    if np.all(d == 0):
        return 1.0, "exact"
    if n <= 20:
        signs = np.array(list(itertools.product([1.0, -1.0], repeat=n)))
        stats_ = np.abs((signs * d).mean(axis=1))
        return float(np.mean(stats_ >= obs - 1e-12)), "exact"
    rng = np.random.default_rng(seed)
    signs = rng.choice([1.0, -1.0], size=(n_mc, n))
    stats_ = np.abs((signs * d).mean(axis=1))
    return float((np.sum(stats_ >= obs - 1e-12) + 1) / (n_mc + 1)), f"monte_carlo_{n_mc}"


def bootstrap_ci(x: np.ndarray, func=np.mean, n_boot: int = 10_000, seed: int = 0, alpha: float = 0.05):
    x = np.asarray(x, float)
    x = x[~np.isnan(x)]
    if len(x) < 2:
        return float("nan"), float("nan")
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(x), size=(n_boot, len(x)))
    b = np.apply_along_axis(func, 1, x[idx])
    return float(np.quantile(b, alpha / 2)), float(np.quantile(b, 1 - alpha / 2))


def holm(pvals: list[float]) -> list[float]:
    p = np.asarray(pvals, float)
    m = len(p)
    order = np.argsort(p)
    adj = np.empty(m)
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, min(1.0, (m - rank) * p[i]))
        adj[i] = running
    return adj.tolist()


def paired_differences(summary: pd.DataFrame, comparisons: list[dict], metrics: list[str]) -> pd.DataFrame:
    rows = []
    for c in comparisons:
        a = summary[(summary.condition == c["a"]) & (summary.source_group == c["group"])].set_index("reference_id")
        b = summary[(summary.condition == c["b"]) & (summary.source_group == c["group"])].set_index("reference_id")
        common = sorted(set(a.index) & set(b.index))
        missing = sorted(set(a.index) ^ set(b.index))
        if missing:
            raise ValueError(f"comparison {c['name']}: unpaired references {missing}")
        for rid in common:
            for m in metrics:
                rows.append({"comparison": c["name"], "group": c["group"], "condition_a": c["a"], "condition_b": c["b"],
                             "reference_id": rid, "length": int(a.loc[rid, "length"]), "metric": m,
                             "value_a": float(a.loc[rid, m]), "value_b": float(b.loc[rid, m]),
                             "diff_b_minus_a": float(b.loc[rid, m]) - float(a.loc[rid, m])})
    return pd.DataFrame(rows)


def summarize_differences(diffs: pd.DataFrame, primary: list[tuple[str, str]], seed: int) -> pd.DataFrame:
    """primary: list of (comparison, metric) pairs predeclared for inference (Holm family)."""
    out = []
    for (comp, metric), g in diffs.groupby(["comparison", "metric"], sort=True):
        d = g["diff_b_minus_a"].to_numpy()
        lo, hi = bootstrap_ci(d, np.mean, seed=seed)
        mlo, mhi = bootstrap_ci(d, np.median, seed=seed)
        is_primary = (comp, metric) in primary
        p, method = sign_flip_pvalue(d, seed=seed) if is_primary else (float("nan"), "")
        sd = float(np.std(d, ddof=1)) if len(d) > 1 else float("nan")
        out.append({"comparison": comp, "metric": metric, "n_references": len(d),
                    "mean_a": float(g.value_a.mean()), "mean_b": float(g.value_b.mean()),
                    "mean_diff": float(d.mean()), "median_diff": float(np.median(d)), "sd_diff": sd,
                    "cohens_dz": float(d.mean() / sd) if sd and sd > 0 else float("nan"),
                    "boot95_mean_lo": lo, "boot95_mean_hi": hi, "boot95_median_lo": mlo, "boot95_median_hi": mhi,
                    "n_pos": int((d > 0).sum()), "n_neg": int((d < 0).sum()), "n_zero": int((d == 0).sum()),
                    "inference": "primary" if is_primary else "descriptive", "perm_p": p, "perm_method": method})
    df = pd.DataFrame(out)
    mask = df.inference == "primary"
    df["perm_p_holm"] = float("nan")
    if mask.any():
        df.loc[mask, "perm_p_holm"] = holm(df.loc[mask, "perm_p"].tolist())
    return df


def context_differences(summary: pd.DataFrame, condition: str) -> pd.DataFrame:
    """Within-reference contrast: neutrality at unpaired minus paired reference sites."""
    s = summary[summary.condition == condition].copy()
    s["diff_unpaired_minus_paired_neutrality"] = s.neutrality_unpaired_sites - s.neutrality_paired_sites
    s["diff_unpaired_minus_paired_hamming"] = s.mean_hamming_norm_unpaired_sites - s.mean_hamming_norm_paired_sites
    return s[["reference_id", "source_group", "condition", "length", "neutrality_paired_sites",
              "neutrality_unpaired_sites", "diff_unpaired_minus_paired_neutrality",
              "mean_hamming_norm_paired_sites", "mean_hamming_norm_unpaired_sites",
              "diff_unpaired_minus_paired_hamming"]]


def spearman_table(summary: pd.DataFrame, pairs: list[tuple[str, str]], by=("source_group", "condition"),
                   seed: int = 0, n_boot: int = 5000) -> pd.DataFrame:
    rows = []
    for key, g in summary.groupby(list(by), sort=True):
        for x, y in pairs:
            a, b = g[x].to_numpy(float), g[y].to_numpy(float)
            ok = ~(np.isnan(a) | np.isnan(b))
            a, b = a[ok], b[ok]
            n = len(a)
            if n < 4 or np.all(a == a[0]) or np.all(b == b[0]):
                rho, p, lo, hi = (float("nan"),) * 4
            else:
                r = sstats.spearmanr(a, b)
                rho, p = float(r.statistic), float(r.pvalue)
                rng = np.random.default_rng(seed)
                bs = []
                for _ in range(n_boot):
                    i = rng.integers(0, n, n)
                    if np.all(a[i] == a[i][0]) or np.all(b[i] == b[i][0]):
                        continue
                    bs.append(sstats.spearmanr(a[i], b[i]).statistic)
                lo, hi = (float(np.nanquantile(bs, 0.025)), float(np.nanquantile(bs, 0.975))) if bs else (float("nan"),) * 2
            rows.append({**dict(zip(by, key)), "x": x, "y": y, "n": n, "spearman_rho": rho, "p_unadjusted": p,
                         "boot95_lo": lo, "boot95_hi": hi, "status": "exploratory"})
    return pd.DataFrame(rows)


def group_summary(summary: pd.DataFrame, metrics: list[str]) -> pd.DataFrame:
    """Equal-weight across-reference summaries per group x condition."""
    rows = []
    for (grp, cond), g in summary.groupby(["source_group", "condition"], sort=True):
        for m in metrics:
            v = g[m].to_numpy(float)
            rows.append({"source_group": grp, "condition": cond, "metric": m, "n_references": len(v),
                         "mean_of_refs": float(np.nanmean(v)), "median_of_refs": float(np.nanmedian(v)),
                         "min": float(np.nanmin(v)), "max": float(np.nanmax(v)),
                         "sd_of_refs": float(np.nanstd(v, ddof=1)) if len(v) > 1 else float("nan")})
    return pd.DataFrame(rows)
