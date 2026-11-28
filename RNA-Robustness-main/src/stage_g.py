"""Stage G analysis (predeclared in configs/stage_g.yaml and docs/methods.md §8).

Family R  replication of Stage B/C/F tests on NEW references only (Holm over 13 tests);
          pooled original+new estimates are descriptive.
Family A  site sensitivity vs Rfam SEED conservation (Holm over 2 tests).
GB        robustness vs neighbourhood evolvability (descriptive).
Family C  model-uncertainty factorial: main-effect contrasts (Holm over 10 tests) and a
          balanced sum-of-squares decomposition with bootstrap CIs (estimation).
Holm families are separate and declared in advance.
"""
from __future__ import annotations

import itertools
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats as sstats

from . import statistics as S
from .data import parse_fasta
from .stage_f import BASE_COLS, _same, parent_of, spearman_perm

REPO = Path(__file__).resolve().parent.parent
CORE = [c for c in BASE_COLS]


def _signflip(d, seed, n_mc):
    d = np.asarray(d, float)
    d = d[~np.isnan(d)]
    if len(d) <= 20:
        return S.sign_flip_pvalue(d, seed=seed)
    return S.sign_flip_pvalue(d, n_mc=n_mc, seed=seed)


def _diff_row(test, family, d, a_vals, b_vals, seed, n_mc, primary=True, extra=None):
    d = np.asarray(d, float)
    p, meth = _signflip(d, seed, n_mc) if len(d) else (float("nan"), "")
    lo, hi = S.bootstrap_ci(d, np.mean, seed=seed)
    sd = float(np.std(d, ddof=1)) if len(d) > 1 else float("nan")
    return {"test": test, "family": family, "n": len(d), "mean_a": float(np.mean(a_vals)), "mean_b": float(np.mean(b_vals)),
            "mean_diff": float(d.mean()), "median_diff": float(np.median(d)), "boot95_lo": lo, "boot95_hi": hi,
            "cohens_dz": float(d.mean() / sd) if sd and sd > 0 else float("nan"),
            "n_pos": int((d > 0).sum()), "n_neg": int((d < 0).sum()), "n_zero": int((d == 0).sum()),
            "inference": "primary" if primary else "descriptive", "p": p, "p_method": meth, **(extra or {})}


def _spear_row(test, family, x, y, seed, n_perm, primary=True):
    rho, p = spearman_perm(x, y, n_perm, seed)
    lo, hi = _boot_spearman(x, y, seed)
    return {"test": test, "family": family, "n": len(x), "mean_a": float("nan"), "mean_b": float("nan"),
            "mean_diff": rho, "median_diff": float("nan"), "boot95_lo": lo, "boot95_hi": hi, "cohens_dz": float("nan"),
            "n_pos": "", "n_neg": "", "n_zero": "", "inference": "primary" if primary else "descriptive", "p": p,
            "p_method": f"permutation_{n_perm}", "statistic": "spearman_rho"}


def _boot_spearman(x, y, seed, n_boot=5000):
    x, y = np.asarray(x, float), np.asarray(y, float)
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n_boot):
        i = rng.integers(0, len(x), len(x))
        if np.all(x[i] == x[i][0]) or np.all(y[i] == y[i][0]):
            continue
        vals.append(sstats.spearmanr(x[i], y[i]).statistic)
    return float(np.quantile(vals, 0.025)), float(np.quantile(vals, 0.975))


def _holm_in_place(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df["p_holm"] = float("nan")
    m = df.inference == "primary"
    if m.any():
        df.loc[m, "p_holm"] = S.holm(df.loc[m, "p"].tolist())
    df["holm_family_size"] = int(m.sum())
    return df


# ---------------------------------------------------------------------------
def consistency(g: pd.DataFrame, root: Path) -> pd.DataFrame:
    """(i) original biological refs: G_T25_linear_main base metrics == Stage B T25_linear;
    (ii) every biological ref: G_T25_linear_main == C_turner2004_d2_lp0_T25 (extras change nothing);
    (iii) original synthetic refs: Stage G T25/T37 lin/circ rows == Stages B/C."""
    t = root / "tables" / "runs"
    prior = pd.concat([pd.read_csv(t / f"{s}_summary.csv") for s in ("main", "sensitivity")]).drop_duplicates(
        ["reference_id", "condition"])
    checks = [("G_T25_linear_main", prior, "T25_linear"), ("G_T25_linear_main", g, "C_turner2004_d2_lp0_T25")]
    checks += [(c, prior, c) for c in ("T25_linear", "T25_circular", "T37_linear", "T37_circular")]
    rows = []
    for gc, other, oc in checks:
        a = g[g.condition == gc].set_index("reference_id")
        b = other[other.condition == oc].set_index("reference_id")
        for rid in sorted(set(a.index) & set(b.index)):
            for c in CORE:
                if not _same(a.loc[rid, c], b.loc[rid, c]):
                    rows.append({"condition": gc, "compared_with": oc, "reference_id": rid, "column": c,
                                 "value": a.loc[rid, c], "other": b.loc[rid, c]})
    return pd.DataFrame(rows, columns=["condition", "compared_with", "reference_id", "column", "value", "other"])


# ---------------------------------------------------------------------------
def factorial_matrix(g: pd.DataFrame, cfg: dict, group: str, metric: str) -> tuple[np.ndarray, list[str], list[tuple]]:
    """Array Y[ref, param, dangles, noLP, temperature] for one metric (balanced, complete)."""
    fac = cfg["factorial"]
    levels = [fac["param_set"], fac["dangles"], [bool(x) for x in fac["noLP"]], [float(x) for x in fac["temperature"]]]
    cells = list(itertools.product(*levels))
    names = [f"{fac['name_prefix']}_{ps}_d{d}_lp{int(lp)}_T{t:g}" for ps, d, lp, t in cells]
    sub = g[(g.source_group == group) & g.condition.isin(names)]
    piv = sub.pivot(index="reference_id", columns="condition", values=metric)[names]
    if piv.isna().any().any():
        raise SystemExit(f"factorial incomplete for {group}/{metric}")
    Y = piv.to_numpy(float).reshape((len(piv),) + tuple(len(x) for x in levels))
    return Y, list(piv.index), cells


FACTORS = ["param_set", "dangles", "noLP", "temperature"]


def ss_decomposition(Y: np.ndarray) -> dict:
    """Balanced fixed-effects decomposition of Y[ref, f1..f4] (one observation per cell).
    Returns shares of the total sum of squares."""
    n_ref = Y.shape[0]
    n_cell = int(np.prod(Y.shape[1:]))
    gm = Y.mean()
    tot = float(((Y - gm) ** 2).sum())
    ss_ref = n_cell * float(((Y.mean(axis=tuple(range(1, Y.ndim))) - gm) ** 2).sum())
    cell_means = Y.mean(axis=0)
    ss_cell = n_ref * float(((cell_means - gm) ** 2).sum())
    out = {"ss_total": tot, "reference": ss_ref}
    main_sum = 0.0
    for k, name in enumerate(FACTORS):
        axes = tuple(i for i in range(cell_means.ndim) if i != k)
        m = cell_means.mean(axis=axes)
        ss = n_ref * (n_cell / len(m)) * float(((m - gm) ** 2).sum())
        out[name] = ss
        main_sum += ss
    out["model_interactions"] = ss_cell - main_sum
    out["reference_x_model"] = tot - ss_ref - ss_cell
    shares = {k: (v / tot if tot > 0 else float("nan")) for k, v in out.items() if k != "ss_total"}
    shares["model_total"] = (ss_cell + out["reference_x_model"]) / tot if tot > 0 else float("nan")
    return shares


def contrasts(Y: np.ndarray, cells_levels: list[list]) -> dict[str, np.ndarray]:
    """Per-reference main-effect contrasts averaged over the other factors."""
    ps = list(cells_levels[0])
    m_ps = Y.mean(axis=(2, 3, 4))
    m_d = Y.mean(axis=(1, 3, 4))
    m_lp = Y.mean(axis=(1, 2, 4))
    m_t = Y.mean(axis=(1, 2, 3))
    d_levels, lp_levels, t_levels = list(cells_levels[1]), list(cells_levels[2]), list(cells_levels[3])
    return {
        "C1_turner1999_minus_turner2004": m_ps[:, ps.index("turner1999")] - m_ps[:, ps.index("turner2004")],
        "C2_andronescu2007_minus_turner2004": m_ps[:, ps.index("andronescu2007")] - m_ps[:, ps.index("turner2004")],
        "C3_dangles0_minus_dangles2": m_d[:, d_levels.index(0)] - m_d[:, d_levels.index(2)],
        "C4_noLP_on_minus_off": m_lp[:, lp_levels.index(True)] - m_lp[:, lp_levels.index(False)],
        "C5_37C_minus_25C": m_t[:, t_levels.index(37.0)] - m_t[:, t_levels.index(25.0)],
    }


# ---------------------------------------------------------------------------
def analyze(root: Path, cfg: dict, log=print) -> dict:
    a = cfg["analysis_g"]
    seed, n_perm, n_mc = a["bootstrap_seed"], a["n_perm_spearman"], a["n_mc_signflip"]
    t = root / "tables"
    g = pd.read_csv(t / "runs" / "stage_g_summary.csv")
    # descriptive: distinct new structures per non-neutral mutant (evolvability_exact <= 1 - neutrality by
    # construction, so this removes the part of the robustness-evolvability relation that is definitional)
    if "evolvability_exact" in g:
        nn = 1.0 - g.neutrality
        g["evolvability_per_nonneutral"] = np.where(nn > 0, g.evolvability_exact / nn.where(nn > 0, 1.0), np.nan)
    mism = consistency(g, root)
    mism.to_csv(root / "qc" / "stage_g_consistency_mismatches.csv", index=False)
    log(f"[stage_g] consistency checks: {len(mism)} mismatching values")
    if len(mism):
        raise SystemExit("Stage G base metrics differ from earlier stages / between equivalent conditions - stop")

    orig_bio = {r.id for r in parse_fasta(REPO / cfg["rfam"]["original_panel_fasta"])}
    fam = {f"RF_{f['accession']}_{f['short']}": f for f in cfg["rfam"]["families"]}
    main = g[g.condition == "G_T25_linear_main"].set_index("reference_id")
    main["batch"] = ["original" if r in orig_bio else "new" for r in main.index]
    main["clan"] = [fam[r]["clan"] or r for r in main.index]
    main["rfam_family"] = [fam[r]["accession"] for r in main.index]
    new_bio = sorted(main.index[main.batch == "new"])
    log(f"[stage_g] biological references: {len(main)} ({len(new_bio)} new, {len(main) - len(new_bio)} original)")

    # ------------------------------------------------------------ Family R
    R = []
    nb = main.loc[new_bio]
    d = nb.neutrality_unpaired_sites - nb.neutrality_paired_sites
    R.append(_diff_row("R1_site_context_bio_new", "R", d, nb.neutrality_paired_sites, nb.neutrality_unpaired_sites,
                       seed, n_mc, extra={"metric": "neutrality unpaired - paired"}))
    syn = g[(g.source_group == "synthetic")]
    syg = syn[syn.reference_id.str.startswith("SYG_")]
    s25 = syg[syg.condition == "T25_linear"].set_index("reference_id").sort_index()
    d = s25.neutrality_unpaired_sites - s25.neutrality_paired_sites
    R.append(_diff_row("R2_site_context_synthetic_new", "R", d, s25.neutrality_paired_sites,
                       s25.neutrality_unpaired_sites, seed, n_mc, extra={"metric": "neutrality unpaired - paired"}))
    null = g[g.condition == "G_T25_linear_null"].copy()
    null["parent"] = null.reference_id.map(parent_of)
    null_per = []
    for rid in new_bio:
        sub = null[null.parent == rid]
        for m in ("neutrality", "mean_hamming_norm", "evolvability_exact", "evolvability_per_nonneutral",
                  "ref_mfe_per_nt"):
            v = sub[m].to_numpy(float)
            null_per.append({"reference_id": rid, "metric": m, "k": len(v), "observed": float(main.loc[rid, m]),
                             "null_mean": float(v.mean()), "null_sd": float(v.std(ddof=1)),
                             "diff_obs_minus_null_mean": float(main.loc[rid, m]) - float(v.mean())})
    null_per = pd.DataFrame(null_per)
    null_per.to_csv(t / "stage_g_null_per_reference.csv", index=False)
    for i, m in ((3, "neutrality"), (4, "mean_hamming_norm")):
        q = null_per[null_per.metric == m]
        R.append(_diff_row(f"R{i}_null_{m}_bio_new", "R", q.diff_obs_minus_null_mean, q.null_mean, q.observed,
                           seed, n_mc, extra={"metric": f"{m}: observed - shuffle mean"}))
    R.append({**_spear_row("R5_congruence_bio_new", "R", nb.env_robustness_window, nb.mean_hamming_norm, seed, n_perm),
              "metric": "Spearman(env_robustness_window, mean_hamming_norm)"})
    k = 6
    for c in a["replication_comparisons"]:
        A_ = syg[syg.condition == c["a"]].set_index("reference_id").sort_index()
        B_ = syg[syg.condition == c["b"]].set_index("reference_id").sort_index()
        for m in a["primary_metrics"]:
            R.append(_diff_row(f"R{k}_{c['name']}_{m}_synthetic_new", "R", B_[m] - A_[m], A_[m], B_[m], seed, n_mc,
                               extra={"metric": f"{m}: {c['b']} - {c['a']}"}))
            k += 1
    R = _holm_in_place(pd.DataFrame(R))
    if R.holm_family_size.iloc[0] != 13:
        raise SystemExit(f"family R has {R.holm_family_size.iloc[0]} tests, 13 predeclared")
    R.to_csv(t / "stage_g_replication_tests.csv", index=False)

    # descriptive: the same estimates on the original sample and pooled (original + new)
    P = []
    ob = main.loc[sorted(main.index[main.batch == "original"])]
    for label, df in (("original", ob), ("pooled", main)):
        d = df.neutrality_unpaired_sites - df.neutrality_paired_sites
        P.append(_diff_row(f"site_context_bio_{label}", label, d, df.neutrality_paired_sites,
                           df.neutrality_unpaired_sites, seed, n_mc, primary=False))
        P.append({**_spear_row(f"congruence_bio_{label}", label, df.env_robustness_window, df.mean_hamming_norm,
                               seed, n_perm, primary=False)})
    syn_all = syn[syn.reference_id.str.startswith(("SYN_", "SYG_"))]
    syo = syn_all[syn_all.reference_id.str.startswith("SYN_")]
    for label, df in (("original", syo), ("pooled", syn_all)):
        x = df[df.condition == "T25_linear"].set_index("reference_id").sort_index()
        d = x.neutrality_unpaired_sites - x.neutrality_paired_sites
        P.append(_diff_row(f"site_context_synthetic_{label}", label, d, x.neutrality_paired_sites,
                           x.neutrality_unpaired_sites, seed, n_mc, primary=False))
        for c in a["replication_comparisons"]:
            A_ = df[df.condition == c["a"]].set_index("reference_id").sort_index()
            B_ = df[df.condition == c["b"]].set_index("reference_id").sort_index()
            for m in a["primary_metrics"]:
                P.append(_diff_row(f"{c['name']}_{m}_synthetic_{label}", label, B_[m] - A_[m], A_[m], B_[m], seed,
                                   n_mc, primary=False))
    f_null = t / "stage_f_null_per_reference.csv"
    if f_null.exists():  # original refs: Stage F null (K = 20); pooled with the new refs (K = 10)
        fo = pd.read_csv(f_null)
        for m in ("neutrality", "mean_hamming_norm"):
            o = fo[fo.metric == m]
            P.append(_diff_row(f"null_{m}_bio_original", "original", o.diff_obs_minus_null_mean, o.null_mean,
                               o.observed, seed, n_mc, primary=False))
            q = pd.concat([o[["diff_obs_minus_null_mean", "null_mean", "observed"]],
                           null_per[null_per.metric == m][["diff_obs_minus_null_mean", "null_mean", "observed"]]])
            P.append(_diff_row(f"null_{m}_bio_pooled", "pooled", q.diff_obs_minus_null_mean, q.null_mean, q.observed,
                               seed, n_mc, primary=False))
    P = pd.DataFrame(P)
    P["note"] = "descriptive (not part of any Holm family); p shown for orientation only"
    P.to_csv(t / "stage_g_original_and_pooled.csv", index=False)

    # ------------------------------------------------------------ Family A
    minn = cfg["conservation"]["min_other_sequences"]
    cons = main[["batch", "clan", "rfam_family", "length", "cons_n_other_sequences", "cons_n_sites", "cons_n_paired",
                 "cons_n_unpaired", "cons_rho_all", "cons_rho_paired", "cons_rho_unpaired", "cons_z_strat",
                 "cons_mean_paired", "cons_mean_unpaired", "cons_n_consensus_pairs", "cons_ss_sensitivity",
                 "cons_ss_ppv", "neutrality", "mean_hamming_norm", "paired_fraction"]].copy()
    cons["eligible"] = (cons.cons_n_other_sequences >= minn) & cons.cons_rho_all.notna() & cons.cons_z_strat.notna()
    cons["z_all"] = np.arctanh(np.clip(cons.cons_rho_all, -0.999999, 0.999999))
    cons.reset_index().to_csv(t / "stage_g_conservation_per_reference.csv", index=False)
    el = cons[cons.eligible]
    A = []
    for name, col in (("A1_conservation_all_sites", "z_all"), ("A2_conservation_within_site_class", "cons_z_strat")):
        z = el[col].to_numpy(float)
        r = _diff_row(name, "A", z, np.zeros(len(z)), z, seed, n_mc,
                      extra={"metric": f"Fisher z of Spearman(site sensitivity, conservation) [{col}]",
                             "mean_rho_backtransformed": float(np.tanh(z.mean())),
                             "median_rho": float(np.median(np.tanh(z)))})
        A.append(r)
    for name, col in (("rho_paired_sites", "cons_rho_paired"), ("rho_unpaired_sites", "cons_rho_unpaired")):
        z = np.arctanh(np.clip(el[col].dropna().to_numpy(float), -0.999999, 0.999999))
        A.append(_diff_row(name, "A", z, np.zeros(len(z)), z, seed, n_mc, primary=False,
                           extra={"metric": f"Fisher z [{col}]", "mean_rho_backtransformed": float(np.tanh(z.mean()))}))
    d = (el.cons_mean_unpaired - el.cons_mean_paired).dropna()
    A.append(_diff_row("conservation_unpaired_minus_paired", "A", d, el.cons_mean_paired, el.cons_mean_unpaired,
                       seed, n_mc, primary=False, extra={"metric": "mean column conservation (bits)"}))
    clan = el.groupby("clan")[["z_all", "cons_z_strat"]].mean()
    for col in ("z_all", "cons_z_strat"):
        z = clan[col].to_numpy(float)
        A.append(_diff_row(f"clan_collapsed_{col}", "A", z, np.zeros(len(z)), z, seed, n_mc, primary=False,
                           extra={"metric": f"clan means of {col} (n = clans)",
                                  "mean_rho_backtransformed": float(np.tanh(z.mean()))}))
    for col in ("cons_ss_sensitivity", "cons_ss_ppv"):
        v = cons[col].dropna().to_numpy(float)
        lo, hi = S.bootstrap_ci(v, np.mean, seed=seed)
        A.append({"test": f"consensus_agreement_{col}", "family": "A", "n": len(v), "mean_b": float(v.mean()),
                  "median_diff": float(np.median(v)), "boot95_lo": lo, "boot95_hi": hi, "inference": "descriptive",
                  "metric": "agreement of the reference MFE pairs with Rfam SS_cons pairs (all biological refs)"})
    A = _holm_in_place(pd.DataFrame(A))
    A["n_excluded_lt_min_other"] = int((~cons.eligible).sum())
    A.to_csv(t / "stage_g_conservation_tests.csv", index=False)
    log(f"[stage_g] family A: {len(el)} eligible references ({int((~cons.eligible).sum())} excluded)")

    # ------------------------------------------------------------ GB evolvability (descriptive)
    B = []
    for label, df in (("biological_all", main), ("shuffled_new", g[g.condition == "G_T25_linear_null"])):
        r = _spear_row(f"spearman_neutrality_evolvability_{label}", "B", df.neutrality, df.evolvability_exact, seed,
                       20000, primary=False)
        r2 = _spear_row(f"spearman_length_evolvability_{label}", "B", df.length, df.evolvability_exact, seed, 20000,
                        primary=False)
        B += [r, r2]
    for m, name in (("evolvability_exact", "evolvability_obs_minus_null_bio_new"),
                    ("evolvability_per_nonneutral", "evolvability_per_nonneutral_obs_minus_null_bio_new")):
        q = null_per[null_per.metric == m]
        B.append(_diff_row(name, "B", q.diff_obs_minus_null_mean, q.null_mean, q.observed, seed, n_mc, primary=False))
    for label, df in (("biological_all", main), ("shuffled_new", g[g.condition == "G_T25_linear_null"])):
        B.append(_spear_row(f"spearman_neutrality_evolvability_per_nonneutral_{label}", "B", df.neutrality,
                            df.evolvability_per_nonneutral, seed, 20000, primary=False))
    B = pd.DataFrame(B)
    B["note"] = "descriptive"
    B.to_csv(t / "stage_g_evolvability.csv", index=False)

    # ------------------------------------------------------------ Family C
    fac = cfg["factorial"]
    levels = [fac["param_set"], fac["dangles"], [bool(x) for x in fac["noLP"]], [float(x) for x in fac["temperature"]]]
    C, dec, rank_rows, refchg = [], [], [], []
    for group in ("biological", "synthetic"):
        for m in a["factorial_metrics"]:
            Y, refs, cells = factorial_matrix(g, cfg, group, m)
            con = contrasts(Y, levels)
            for cname, v in con.items():
                C.append(_diff_row(f"{cname}_{m}_{group}", "C", v, np.zeros(len(v)), v, seed, n_mc,
                                   primary=(group == "biological"), extra={"metric": m, "group": group}))
            sh = ss_decomposition(Y)
            rng = np.random.default_rng(seed)
            boots = [ss_decomposition(Y[rng.integers(0, len(refs), len(refs))]) for _ in range(10_000)]
            for k_, v in sh.items():
                bv = np.array([b[k_] for b in boots])
                dec.append({"group": group, "metric": m, "component": k_, "share": v, "n_references": len(refs),
                            "n_cells": int(np.prod(Y.shape[1:])), "boot95_lo": float(np.quantile(bv, 0.025)),
                            "boot95_hi": float(np.quantile(bv, 0.975))})
            flat = Y.reshape(len(refs), -1)
            rho = sstats.spearmanr(flat).statistic
            iu = np.triu_indices(flat.shape[1], 1)
            base = cells.index(("turner2004", 2, False, 25.0))
            rank_rows.append({"group": group, "metric": m, "n_references": len(refs),
                              "mean_pairwise_spearman": float(np.mean(rho[iu])),
                              "min_pairwise_spearman": float(np.min(rho[iu])),
                              "mean_spearman_vs_default_cell": float(np.mean(np.delete(rho[base], base))),
                              "min_spearman_vs_default_cell": float(np.min(np.delete(rho[base], base)))})
        # how often the reference MFE structure itself changes relative to the default cell
        prefix = fac["name_prefix"]
        sub = g[(g.source_group == group) & g.condition.str.startswith(prefix + "_")]
        piv = sub.pivot(index="reference_id", columns="condition", values="ref_structure")
        dflt = f"{prefix}_turner2004_d2_lp0_T25"
        for col in piv.columns:
            if col == dflt:
                continue
            refchg.append({"group": group, "condition": col, "n_references": len(piv),
                           "frac_ref_structure_changed": float((piv[col] != piv[dflt]).mean())})
    C = _holm_in_place(pd.DataFrame(C))
    if C.holm_family_size.iloc[0] != 10:
        raise SystemExit(f"family C has {C.holm_family_size.iloc[0]} tests, 10 predeclared")
    C.to_csv(t / "stage_g_factorial_contrasts.csv", index=False)
    pd.DataFrame(dec).to_csv(t / "stage_g_variance_decomposition.csv", index=False)
    pd.DataFrame(rank_rows).to_csv(t / "stage_g_rank_stability.csv", index=False)
    pd.DataFrame(refchg).to_csv(t / "stage_g_reference_structure_changes.csv", index=False)

    # panel description
    panel = main.reset_index()[["reference_id", "batch", "rfam_family", "clan", "length", "gc_fraction", "neutrality",
                                "mean_hamming_norm", "paired_fraction", "env_robustness_window", "evolvability_exact"]]
    panel.to_csv(t / "stage_g_biological_panel.csv", index=False)
    log("[stage_g] wrote stage_g_*.csv")
    return {"R": R, "A": A, "C": C}


# ---------------------------------------------------------------------------
def plot(root: Path, cfg: dict) -> list[str]:
    from .plotting import AQUA, BLUE, INK2, ORANGE, _save, plt
    t = root / "tables"
    out = root / "figures"
    made: list[str] = []

    # fig11: replication forest plot (original vs new, same estimand)
    R = pd.read_csv(t / "stage_g_replication_tests.csv")
    P = pd.read_csv(t / "stage_g_original_and_pooled.csv")
    pairs = [("R1_site_context_bio_new", "site_context_bio_original", "Site context, bio\n(unpaired − paired neutrality)"),
             ("R2_site_context_synthetic_new", "site_context_synthetic_original", "Site context, synthetic"),
             ("R3_null_neutrality_bio_new", "null_neutrality_bio_original", "Neutrality − shuffle mean, bio"),
             ("R4_null_mean_hamming_norm_bio_new", "null_mean_hamming_norm_bio_original", "Mean d_H/L − shuffle mean, bio"),
             ("R5_congruence_bio_new", "congruence_bio_original", "Congruence ρ, bio"),
             ("R6_topology_at_25C_neutrality_synthetic_new", "topology_at_25C_neutrality_synthetic_original",
              "Circular − linear, 25 °C\n(neutrality, synthetic)"),
             ("R8_topology_at_37C_neutrality_synthetic_new", "topology_at_37C_neutrality_synthetic_original",
              "Circular − linear, 37 °C"),
             ("R10_temperature_linear_neutrality_synthetic_new", "temperature_linear_neutrality_synthetic_original",
              "37 − 25 °C, linear"),
             ("R12_temperature_circular_neutrality_synthetic_new", "temperature_circular_neutrality_synthetic_original",
              "37 − 25 °C, circular")]
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    for i, (rn, on, lab) in enumerate(pairs):
        r = R[R.test == rn].iloc[0]
        o = P[P.test == on]
        y = len(pairs) - 1 - i
        if len(o):
            o = o.iloc[0]
            ax.errorbar(o.mean_diff, y + 0.17, xerr=[[o.mean_diff - o.boot95_lo], [o.boot95_hi - o.mean_diff]], fmt="s",
                        color=ORANGE, ms=5, capsize=2, lw=1.5, label="original sample" if i == 0 else None)
        ax.errorbar(r.mean_diff, y - 0.17, xerr=[[r.mean_diff - r.boot95_lo], [r.boot95_hi - r.mean_diff]], fmt="o",
                    color=BLUE, ms=5, capsize=2, lw=1.5, label="new sample (confirmatory)" if i == 0 else None)
        ax.text(1.02, y - 0.17, f"n={int(r.n)}, Holm p={r.p_holm:.2g}", transform=ax.get_yaxis_transform(), fontsize=7,
                va="center", color=INK2)
    ax.axvline(0, color=INK2, lw=1)
    ax.set_yticks(range(len(pairs)))
    ax.set_yticklabels([p[2] for p in pairs][::-1], fontsize=7.5)
    ax.set_xlabel("effect estimate (mean difference or Spearman ρ) with bootstrap 95% CI")
    ax.legend(loc="lower right", frameon=False)
    ax.set_title("Replication on new references (Stage G, family R)", loc="left")
    _save(fig, out, "fig11_replication", (
        "Figure 11. Replication of the predeclared Stage B/C/F effects on references not used before (blue; Holm over "
        "13 tests in family R) next to the original-sample estimate (orange; Stage B/C/F data, descriptive here). "
        "Biological: new Rfam families selected with the unchanged rule v2; synthetic: 32 new seeded random RNAs. "
        "Neutrality rows only for the topology/temperature comparisons (mean d_H/L in "
        "stage_g_replication_tests.csv). Bars: percentile bootstrap 95% CI over references."), made)

    # fig12: conservation
    cons = pd.read_csv(t / "stage_g_conservation_per_reference.csv")
    el = cons[cons.eligible]
    fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.4))
    ax = axs[0]
    cols = [("cons_rho_all", "all sites"), ("cons_rho_paired", "paired sites"), ("cons_rho_unpaired", "unpaired sites")]
    rng = np.random.default_rng(0)
    for i, (c, lab) in enumerate(cols):
        v = el[c].dropna().to_numpy()
        ax.scatter(i + rng.uniform(-0.12, 0.12, len(v)), v, s=14, color=[BLUE, ORANGE, AQUA][i], alpha=0.85,
                   edgecolor="white", lw=0.5)
        ax.plot([i - 0.25, i + 0.25], [np.median(v)] * 2, color="#191919", lw=2)
    ax.axhline(0, color=INK2, lw=1)
    ax.set_xticks(range(3))
    ax.set_xticklabels([c[1] for c in cols])
    ax.set_ylabel("Spearman ρ (site sensitivity, conservation)")
    ax.set_title(f"A  per reference (n = {len(el)}); bar = median", loc="left")
    ax = axs[1]
    ax.scatter(el.cons_mean_paired, el.cons_mean_unpaired, s=16, color=BLUE, edgecolor="white", lw=0.5)
    lim = [0, 2]
    ax.plot(lim, lim, color=INK2, lw=1, ls="--")
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("mean conservation, paired sites (bits)")
    ax.set_ylabel("mean conservation, unpaired sites (bits)")
    ax.set_title("B  conservation by site class", loc="left")
    fig.tight_layout()
    _save(fig, out, "fig12_conservation", (
        f"Figure 12. Thermodynamic site sensitivity (mean d_H/L of the 3 substitutions at a position; never stored) vs "
        f"evolutionary conservation (2 − H bits, Henikoff-weighted, other Rfam SEED sequences) for {len(el)} "
        f"biological references with ≥ {cfg['conservation']['min_other_sequences']} other SEED sequences. "
        "(A) Per-reference Spearman ρ over all usable positions and within site class (paired/unpaired in the "
        "reference MFE structure). (B) Mean column conservation of paired vs unpaired positions; dashed line = equality."),
        made)

    # fig13: variance decomposition + contrasts
    dec = pd.read_csv(t / "stage_g_variance_decomposition.csv")
    C = pd.read_csv(t / "stage_g_factorial_contrasts.csv")
    comps = [("reference", "reference (sequence)", BLUE), ("param_set", "parameter set", ORANGE),
             ("temperature", "temperature", AQUA), ("dangles", "dangles", "#8e44ad"), ("noLP", "noLP", "#c0392b"),
             ("model_interactions", "model × model", "#7f8c8d"), ("reference_x_model", "reference × model", "#bdc3c7")]
    fig, axs = plt.subplots(1, 2, figsize=(8.2, 3.8), gridspec_kw={"width_ratios": [1.1, 1]})
    ax = axs[0]
    bars = [(g_, m) for g_ in ("biological", "synthetic") for m in ("neutrality", "mean_hamming_norm")]
    for i, (g_, m) in enumerate(bars):
        left = 0.0
        for k_, lab, col in comps:
            v = float(dec[(dec.group == g_) & (dec.metric == m) & (dec.component == k_)].share.iloc[0])
            ax.barh(i, v, left=left, color=col, edgecolor="white", lw=1, label=lab if i == 0 else None, height=0.65)
            if v > 0.06:
                ax.text(left + v / 2, i, f"{v:.0%}", ha="center", va="center", fontsize=7, color="white")
            left += v
    n_b = int(dec[dec.group == "biological"].n_references.iloc[0])
    n_s = int(dec[dec.group == "synthetic"].n_references.iloc[0])
    ax.set_yticks(range(len(bars)))
    ax.set_yticklabels([f"{'bio' if g_ == 'biological' else 'synthetic'} (n={n_b if g_ == 'biological' else n_s})\n"
                        f"{'neutrality' if m == 'neutrality' else 'mean d_H/L'}" for g_, m in bars], fontsize=7.5)
    ax.invert_yaxis()
    ax.set_xlim(0, 1)
    ax.set_xlabel("share of total sum of squares")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3, frameon=False, fontsize=7)
    ax.set_title("A  variance decomposition (24 model cells)", loc="left")
    ax = axs[1]
    cb = C[(C.group == "biological")]
    labs = {"C1": "Turner 1999 − 2004", "C2": "Andronescu − Turner 2004", "C3": "dangles 0 − 2", "C4": "noLP on − off",
            "C5": "37 − 25 °C"}
    for j, m in enumerate(("neutrality", "mean_hamming_norm")):
        sub = cb[cb.metric == m].reset_index(drop=True)
        for i, r in sub.iterrows():
            y = i + (-0.17 if j == 0 else 0.17)
            ax.errorbar(r.mean_diff, y, xerr=[[r.mean_diff - r.boot95_lo], [r.boot95_hi - r.mean_diff]], fmt="o" if j == 0 else "s",
                        color=BLUE if j == 0 else ORANGE, ms=4.5, capsize=2, lw=1.4,
                        label=("neutrality" if j == 0 else "mean d_H/L") if i == 0 else None)
    ax.axvline(0, color=INK2, lw=1)
    ax.set_yticks(range(5))
    ax.set_yticklabels([labs[k_] for k_ in ("C1", "C2", "C3", "C4", "C5")], fontsize=7.5)
    ax.invert_yaxis()
    ax.set_xlabel("main-effect contrast (mean over refs, 95% CI)")
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, fontsize=7)
    ax.set_title(f"B  model contrasts, biological (n={n_b})", loc="left")
    fig.tight_layout()
    _save(fig, out, "fig13_model_uncertainty", (
        "Figure 13. How much of the variation in estimated robustness is due to the sequence and how much to modelling "
        "choices. Full factorial: 3 energy parameter sets (Turner 2004, Turner 1999, Andronescu 2007) × dangles {0, 2} × "
        "noLP {off, on} × 25/37 °C, linear folding. (A) Balanced sum-of-squares shares; 'reference × model' = "
        "reference-specific response to model choices (CIs in stage_g_variance_decomposition.csv). (B) Per-reference "
        "main-effect contrasts averaged over the other factors (Holm family C, 10 tests: stage_g_factorial_contrasts.csv)."),
        made)

    # fig14: evolvability
    main = pd.read_csv(t / "stage_g_biological_panel.csv")
    g = pd.read_csv(t / "runs" / "stage_g_summary.csv")
    nul = g[g.condition == "G_T25_linear_null"]
    fig, ax = plt.subplots(figsize=(4.6, 3.6))
    ax.scatter(nul.neutrality, nul.evolvability_exact, s=8, color=ORANGE, alpha=0.45, lw=0,
               label=f"shuffled controls (n={len(nul)})")
    ax.scatter(main.neutrality, main.evolvability_exact, s=18, color=BLUE, edgecolor="white", lw=0.5,
               label=f"biological (n={len(main)})")
    ax.set_xlabel("neutrality (exact MFE structure)")
    ax.set_ylabel("evolvability: distinct new structures / 3L")
    ax.legend(frameon=False, fontsize=7)
    ax.set_title("Robustness vs one-step evolvability (25 °C)", loc="left")
    _save(fig, out, "fig14_evolvability", (
        "Figure 14. Neighbourhood evolvability (number of distinct mutant MFE structures that differ from the reference "
        "structure, divided by 3L) vs neutrality, for all biological references and the shuffled controls of the new "
        "references (25 °C, linear, Turner 2004). Descriptive only (stage_g_evolvability.csv)."), made)
    return made
