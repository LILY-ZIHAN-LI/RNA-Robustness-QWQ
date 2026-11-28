"""Stage F analysis and figures (predeclared in configs/stage_f.yaml and docs/methods.md §7).

F1  composition-matched null: biological references vs their dinucleotide shuffles.
F2  structural representation (exact vs abstract shapes vs ensemble) and environmental
    robustness / plastogenetic congruence.
Holm correction across the 4 predeclared primary tests (F1a, F1b, F2a, F2b).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats as sstats

from . import statistics as S

BASE_COLS = ["expected_count", "successful_count", "failed_count", "mean_hamming_norm", "median_hamming_norm",
             "neutrality", "mean_bp_norm", "mean_delta_mfe", "ref_mfe", "ref_structure", "paired_fraction",
             "neutrality_paired_sites", "neutrality_unpaired_sites"]
# Stage F condition -> equivalent Stage B/C condition (same fold settings, no extras)
EQUIV = {"F_T25_linear_ens": "T25_linear", "F_T25_circular_shapes": "T25_circular",
         "F_T37_linear_shapes": "T37_linear", "F_T37_circular_shapes": "T37_circular"}


def parent_of(rid: str) -> str:
    # SHUF_RF00005_tRNA_k01 -> RF_RF00005_tRNA
    return "RF_" + rid[len("SHUF_"):].rsplit("_k", 1)[0]


def _same(va, vb) -> bool:
    if isinstance(va, str) or isinstance(vb, str):
        return str(va) == str(vb)
    fa, fb = float(va), float(vb)
    return (np.isnan(fa) and np.isnan(fb)) or abs(fa - fb) < 1e-12


def consistency_check(f: pd.DataFrame, prior: pd.DataFrame) -> pd.DataFrame:
    # units shared between Stage B and C appear twice in `prior`: they must be identical
    dup = prior[prior.duplicated(["reference_id", "condition"], keep=False)]
    for _, g in dup.groupby(["reference_id", "condition"]):
        if not all(_same(g.iloc[0][c], g.iloc[1][c]) for c in BASE_COLS):
            raise SystemExit(f"shared Stage B/C unit differs: {g.iloc[0].reference_id} {g.iloc[0].condition}")
    prior = prior.drop_duplicates(["reference_id", "condition"])
    rows = []
    for fc, pc in EQUIV.items():
        a = f[f.condition == fc].set_index("reference_id")
        b = prior[prior.condition == pc].set_index("reference_id")
        for rid in sorted(set(a.index) & set(b.index)):
            for c in BASE_COLS:
                va, vb = a.loc[rid, c], b.loc[rid, c]
                if not _same(va, vb):
                    rows.append({"stage_f_condition": fc, "prior_condition": pc, "reference_id": rid, "column": c,
                                 "stage_f": va, "prior": vb})
    return pd.DataFrame(rows, columns=["stage_f_condition", "prior_condition", "reference_id", "column", "stage_f", "prior"])


def spearman_perm(x, y, n_perm: int, seed: int):
    x, y = np.asarray(x, float), np.asarray(y, float)
    rho = sstats.spearmanr(x, y).statistic
    rx, ry = sstats.rankdata(x), sstats.rankdata(y)
    rng = np.random.default_rng(seed)
    cnt = 0
    chunk = 20000
    done = 0
    while done < n_perm:
        m = min(chunk, n_perm - done)
        perm = np.argsort(rng.random((m, len(ry))), axis=1)
        ryp = ry[perm]
        rr = np.array([np.corrcoef(rx, r)[0, 1] for r in ryp])
        cnt += int(np.sum(np.abs(rr) >= abs(rho) - 1e-12))
        done += m
    return float(rho), (cnt + 1) / (n_perm + 1)


def analyze(root: Path, cfg: dict, log=print) -> dict:
    a = cfg["analysis_f"]
    seed = a["bootstrap_seed"]
    t = root / "tables"
    f = pd.read_csv(t / "runs" / "stage_f_summary.csv")
    prior = pd.concat([pd.read_csv(t / "runs" / f"{st}_summary.csv") for st in ("main", "sensitivity")
                       if (t / "runs" / f"{st}_summary.csv").exists()])
    mism = consistency_check(f, prior)
    mism.to_csv(root / "qc" / "stage_f_consistency_mismatches.csv", index=False)
    n_compared = sum(len(set(f[f.condition == fc].reference_id) & set(prior[prior.condition == pc].reference_id))
                     for fc, pc in EQUIV.items())
    log(f"[stage_f] consistency vs Stages B/C: {n_compared} units compared, {len(mism)} mismatching values")
    if len(mism):
        raise SystemExit("Stage F base metrics differ from Stages B/C - stop")

    # ---------------- F1: null model ----------------
    obs = f[(f.condition == "F_T25_linear_ens") & (f.source_group == "biological")].set_index("reference_id")
    null = f[(f.condition == "F_T25_linear_null")].copy()
    null["parent"] = null.reference_id.map(parent_of)
    metrics = a["null_primary_metrics"] + a["null_descriptive_metrics"]
    per = []
    for rid in sorted(obs.index):
        g = null[null.parent == rid]
        for m in metrics:
            v = g[m].to_numpy(float)
            o = float(obs.loc[rid, m])
            sd = float(v.std(ddof=1))
            per.append({"reference_id": rid, "metric": m, "k": len(v), "observed": o, "null_mean": float(v.mean()),
                        "null_sd": sd, "null_min": float(v.min()), "null_max": float(v.max()),
                        "z": (o - v.mean()) / sd if sd > 0 else float("nan"),
                        "frac_null_ge_observed": float(np.mean(v >= o)), "frac_null_le_observed": float(np.mean(v <= o)),
                        "diff_obs_minus_null_mean": o - float(v.mean())})
    per = pd.DataFrame(per)
    per.to_csv(t / "stage_f_null_per_reference.csv", index=False)
    tests = []
    for m in metrics:
        d = per[per.metric == m].diff_obs_minus_null_mean.to_numpy()
        z = per[per.metric == m].z.to_numpy()
        primary = m in a["null_primary_metrics"]
        p, meth = S.sign_flip_pvalue(d, seed=seed) if primary else (float("nan"), "")
        lo, hi = S.bootstrap_ci(d, np.mean, seed=seed)
        tests.append({"test": f"F1_{m}", "family": "null_model", "metric": m, "n": len(d),
                      "mean_observed": float(per[per.metric == m].observed.mean()),
                      "mean_null": float(per[per.metric == m].null_mean.mean()),
                      "mean_diff": float(d.mean()), "median_diff": float(np.median(d)),
                      "boot95_lo": lo, "boot95_hi": hi, "mean_z": float(np.nanmean(z)), "median_z": float(np.nanmedian(z)),
                      "n_pos": int((d > 0).sum()), "n_neg": int((d < 0).sum()),
                      "inference": "primary" if primary else "descriptive", "p": p, "p_method": meth})

    # ---------------- F2: congruence ----------------
    c = a["congruence"]
    cc = f[f.condition == c["condition"]]
    cong_rows = []
    for grp in ("biological", "synthetic"):
        g = cc[cc.source_group == grp]
        rho, p = spearman_perm(g[c["x"]], g[c["y"]], a["n_perm_spearman"], seed)
        tests.append({"test": f"F2_congruence_{grp}", "family": "congruence", "metric": f"spearman({c['x']},{c['y']})",
                      "n": len(g), "mean_observed": rho, "mean_null": float("nan"), "mean_diff": float("nan"),
                      "median_diff": float("nan"), "boot95_lo": float("nan"), "boot95_hi": float("nan"),
                      "mean_z": float("nan"), "median_z": float("nan"), "n_pos": "", "n_neg": "",
                      "inference": "primary", "p": p, "p_method": f"permutation_{a['n_perm_spearman']}"})
        for x in (c["x"], "ref_ensemble_defect", "ref_ens_mean_bp_norm"):
            for y in ("mean_hamming_norm", "neutrality", "mean_delta_ed"):
                xs, ys = g[x].to_numpy(float), g[y].to_numpy(float)
                r = sstats.spearmanr(xs, ys).statistic
                lo, hi = _boot_spearman(xs, ys, seed)
                cong_rows.append({"group": grp, "x": x, "y": y, "n": len(g), "spearman_rho": float(r),
                                  "boot95_lo": lo, "boot95_hi": hi,
                                  "status": "primary" if (x == c["x"] and y == c["y"]) else "exploratory"})
    pd.DataFrame(cong_rows).to_csv(t / "stage_f_congruence.csv", index=False)
    tests = pd.DataFrame(tests)
    mask = tests.inference == "primary"
    tests["p_holm"] = float("nan")
    tests.loc[mask, "p_holm"] = S.holm(tests.loc[mask, "p"].tolist())
    tests["holm_family_size"] = int(mask.sum())
    tests.to_csv(t / "stage_f_tests.csv", index=False)

    # ---------------- F2: representation ----------------
    lv = a["representation_levels"]
    rep = f.groupby(["source_group", "condition"])[lv + ["mean_hamming_norm"]].agg(["mean", "median", "min", "max"])
    rep.columns = ["_".join(x) for x in rep.columns]
    rep.reset_index().to_csv(t / "stage_f_representation.csv", index=False)
    # rank agreement across references between representation levels (descriptive)
    ra = []
    for (grp, cond), g in f.groupby(["source_group", "condition"]):
        for l2 in lv[1:]:
            r = sstats.spearmanr(g["neutrality"], g[l2]).statistic if g[l2].nunique() > 1 else float("nan")
            ra.append({"source_group": grp, "condition": cond, "x": "neutrality", "y": l2, "n": len(g), "spearman_rho": float(r)})
    pd.DataFrame(ra).to_csv(t / "stage_f_representation_rank_agreement.csv", index=False)
    # paired topology / temperature contrasts on synthetic at each representation level (descriptive)
    comps = [("topology_at_25C", "F_T25_linear_ens", "F_T25_circular_shapes"),
             ("topology_at_37C", "F_T37_linear_shapes", "F_T37_circular_shapes"),
             ("temperature_linear", "F_T25_linear_ens", "F_T37_linear_shapes"),
             ("temperature_circular", "F_T25_circular_shapes", "F_T37_circular_shapes")]
    syn = f[f.source_group == "synthetic"]
    rc = []
    for name, ca, cb in comps:
        A = syn[syn.condition == ca].set_index("reference_id")
        B = syn[syn.condition == cb].set_index("reference_id")
        ids = sorted(set(A.index) & set(B.index))
        for m in lv:
            d = (B.loc[ids, m] - A.loc[ids, m]).to_numpy(float)
            lo, hi = S.bootstrap_ci(d, np.mean, seed=seed)
            rc.append({"comparison": name, "metric": m, "n": len(d), "mean_a": float(A.loc[ids, m].mean()),
                       "mean_b": float(B.loc[ids, m].mean()), "mean_diff": float(d.mean()), "boot95_lo": lo,
                       "boot95_hi": hi, "n_pos": int((d > 0).sum()), "n_neg": int((d < 0).sum()),
                       "n_zero": int((d == 0).sum()), "inference": "descriptive"})
    pd.DataFrame(rc).to_csv(t / "stage_f_representation_comparisons.csv", index=False)
    # ensemble summaries (descriptive)
    ens_cols = ["ref_ensemble_defect", "ref_prob_mfe_structure", "ref_ens_mean_bp_norm", "mean_delta_ed",
                "median_delta_ed", "frac_ref_structure_infeasible", "median_log10_prob_ratio",
                "mean_log10_prob_ratio_feasible", "spearman_hamming_delta_ed", "env_robustness_window",
                "env_n_structures_window"]
    e = f[f.condition == "F_T25_linear_ens"]
    ens = e.groupby("source_group")[ens_cols].agg(["mean", "median", "min", "max"])
    ens.columns = ["_".join(x) for x in ens.columns]
    ens.reset_index().to_csv(t / "stage_f_ensemble_summary.csv", index=False)
    log(f"[stage_f] wrote stage_f_* tables; Holm family size {int(mask.sum())}")
    return {"tests": tests}


def _boot_spearman(x, y, seed, n_boot=5000):
    rng = np.random.default_rng(seed)
    n = len(x)
    bs = []
    for _ in range(n_boot):
        i = rng.integers(0, n, n)
        if np.all(x[i] == x[i][0]) or np.all(y[i] == y[i][0]):
            continue
        bs.append(sstats.spearmanr(x[i], y[i]).statistic)
    return (float(np.nanquantile(bs, 0.025)), float(np.nanquantile(bs, 0.975))) if bs else (float("nan"),) * 2


# ---------------------------------------------------------------------------
def plot(root: Path, made: list) -> list[str]:
    from .plotting import plt, _save, BLUE, ORANGE, AQUA, INK, INK2, GROUP_COLOR, GROUP_MARKER
    t = root / "tables"
    out = root / "figures"
    f = pd.read_csv(t / "runs" / "stage_f_summary.csv")
    per = pd.read_csv(t / "stage_f_null_per_reference.csv")
    tests = pd.read_csv(t / "stage_f_tests.csv").set_index("test")

    # Fig 8: null model
    null = f[f.condition == "F_T25_linear_null"].copy()
    null["parent"] = null.reference_id.map(parent_of)
    obs = f[(f.condition == "F_T25_linear_ens") & (f.source_group == "biological")].set_index("reference_id")
    order = obs.sort_values("length").index.tolist()
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 3.9), sharey=True)
    panels = [("neutrality", "structural neutrality", "F1_neutrality"),
              ("mean_hamming_norm", "mean d$_H$/L", "F1_mean_hamming_norm"),
              ("ref_mfe_per_nt", "reference MFE / L (kcal/mol/nt)", "F1_ref_mfe_per_nt")]
    for ax, (m, lab, tk) in zip(axes, panels):
        for yi, rid in enumerate(order):
            v = null[null.parent == rid][m].to_numpy(float)
            ax.scatter(v, np.full(len(v), yi) + np.linspace(-0.18, 0.18, len(v)), s=6, color=INK2, alpha=0.5, lw=0)
            ax.plot([v.mean()] * 2, [yi - 0.3, yi + 0.3], color=INK2, lw=1.5)
            ax.scatter([obs.loc[rid, m]], [yi], marker="D", s=30, color=BLUE, edgecolor="white", lw=0.8, zorder=3)
        r = tests.loc[tk]
        ptxt = f"Holm p={r.p_holm:.2g}" if r.inference == "primary" else "descriptive"
        ax.set_title(f"mean z = {r.mean_z:.2f}\n{int(r.n_pos)}/{int(r.n)} above null mean\n{ptxt}", fontsize=7, loc="left")
        ax.set_xlabel(lab, fontsize=7.5)
    axes[0].set_yticks(range(len(order)), [f"{x.split('_', 2)[-1]} ({int(obs.loc[x, 'length'])} nt)" for x in order], fontsize=7)
    axes[0].scatter([], [], marker="D", color=BLUE, label="observed (biological)")
    axes[0].scatter([], [], s=6, color=INK2, label="20 dinucleotide shuffles (bar = mean)")
    axes[0].legend(frameon=False, fontsize=6.5, loc="upper left", bbox_to_anchor=(0, -0.2), ncol=2)
    fig.subplots_adjust(left=0.2, right=0.98, wspace=0.12, top=0.85, bottom=0.22)
    _save(fig, out, "fig8_null_model",
          "Figure 8 (Stage F1). Each biological reference (blue diamond) versus 20 dinucleotide-preserving shuffles of "
          "the same sequence (grey dots; bar = null mean), 25 °C linear, Turner 2004. Titles: mean z-score over the 10 "
          "references, number of references above their null mean, Holm-adjusted exact sign-flip p over references "
          "(Stage F family of 4 primary tests; MFE/L is descriptive). References ordered by length.", made)

    # Fig 9: representation + ensemble
    fig, axes = plt.subplots(1, 3, figsize=(7.8, 3.2), gridspec_kw={"width_ratios": [1.0, 1.25, 1.0]})
    lv = ["neutrality", "neutrality_shape1", "neutrality_shape3", "neutrality_shape5"]
    labs = ["exact", "shape level 1", "shape level 3", "shape level 5"]
    ax = axes[0]
    e = f[f.condition == "F_T25_linear_ens"]
    for k, grp in enumerate(("biological", "synthetic")):
        g = e[e.source_group == grp]
        x = np.arange(4) + (k - 0.5) * 0.12
        for _, r in g.iterrows():
            ax.plot(x, r[lv].to_numpy(float), color=GROUP_COLOR[grp], lw=0.6, alpha=0.35)
        ax.plot(x, g[lv].mean().to_numpy(), color=GROUP_COLOR[grp], marker=GROUP_MARKER[grp], ms=5, lw=2,
                label=f"{grp} (n={len(g)})")
    ax.set_xticks(range(4), ["exact", "L1", "L3", "L5"], fontsize=7.5)
    ax.set_xlabel("representation (abstract-shape level)", fontsize=7.5)
    ax.set_ylabel("neutrality")
    ax.set_title("A  representation, 25 °C linear", loc="left", fontsize=8.5)
    ax.legend(frameon=False, fontsize=6.5)
    ax = axes[1]
    rc = pd.read_csv(t / "stage_f_representation_comparisons.csv")
    comps = ["topology_at_25C", "topology_at_37C", "temperature_linear", "temperature_circular"]
    for j, (m, col, mk) in enumerate(zip(lv, [INK, BLUE, AQUA, ORANGE], ["o", "s", "^", "D"])):
        r = rc[rc.metric == m].set_index("comparison").loc[comps]
        y = np.arange(len(comps))[::-1] + (j - 1.5) * 0.15
        ax.errorbar(r.mean_diff, y, xerr=[r.mean_diff - r.boot95_lo, r.boot95_hi - r.mean_diff], fmt=mk, color=col,
                    ms=4, lw=1, capsize=1.5, label=labs[j])
    ax.axvline(0, color=INK2, lw=0.8)
    ax.set_yticks(range(len(comps))[::-1], ["topology 25 °C", "topology 37 °C", "temp. linear", "temp. circular"], fontsize=7)
    ax.set_xlabel("mean paired Δ neutrality (b − a)", fontsize=7.5)
    ax.set_title(f"B  synthetic, n={int(rc.n.iloc[0])} (descriptive)", loc="left", fontsize=8.5)
    ax.legend(frameon=False, fontsize=6, loc="upper left", bbox_to_anchor=(0, -0.28), ncol=4, handletextpad=0.2, columnspacing=0.8)
    ax = axes[2]
    for grp in ("biological", "synthetic"):
        g = e[e.source_group == grp]
        ax.scatter(g.mean_delta_ed, g.neutrality, s=26, marker=GROUP_MARKER[grp], color=GROUP_COLOR[grp],
                   edgecolor="white", lw=0.8, label=grp)
    ax.set_xlabel("mean ΔED of reference MFE structure\n(mutant vs reference ensemble)", fontsize=7.5)
    ax.set_ylabel("exact neutrality")
    ax.set_title("C  ensemble vs MFE view", loc="left", fontsize=8.5)
    ax.legend(frameon=False, fontsize=6.5)
    fig.tight_layout()
    _save(fig, out, "fig9_representation_ensemble",
          "Figure 9 (Stage F2, descriptive). (A) Neutrality of the 3L mutants under exact dot-bracket identity and "
          "under abstract-shape identity (levels 1, 3, 5; ViennaRNA abstract_shapes), per reference (thin) and group "
          "mean (thick), 25 °C linear. (B) Paired topology and temperature contrasts on the 16 synthetic references at "
          "each representation level, mean and percentile bootstrap 95% CI. (C) Reference-level mean shift of the "
          "ensemble defect of the reference MFE structure in mutant vs reference ensembles (partition function) "
          "against exact neutrality.", made)

    # Fig 10: congruence
    cg = pd.read_csv(t / "stage_f_congruence.csv")
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0))
    for ax, x, xl in zip(axes, ["env_robustness_window", "ref_ensemble_defect"],
                         ["environmental robustness s(d$_{i,opt}$)\n(subopt window 0.5 kcal/mol)",
                          "ensemble defect of reference MFE structure"]):
        for grp in ("biological", "synthetic"):
            g = e[e.source_group == grp]
            r = cg[(cg.group == grp) & (cg.x == x) & (cg.y == "mean_hamming_norm")].iloc[0]
            lab = f"{grp}: ρ={r.spearman_rho:.2f} [{r.boot95_lo:.2f}, {r.boot95_hi:.2f}]"
            if x == "env_robustness_window":
                lab += f", Holm p={tests.loc[f'F2_congruence_{grp}', 'p_holm']:.2g}"
            ax.scatter(g[x], g.mean_hamming_norm, s=26, marker=GROUP_MARKER[grp], color=GROUP_COLOR[grp],
                       edgecolor="white", lw=0.8, label=lab)
        ax.set_xlabel(xl, fontsize=7.5)
        ax.set_ylabel("mutational effect: mean d$_H$/L")
        ax.legend(frameon=False, fontsize=6.2, loc="upper left", bbox_to_anchor=(0, -0.3))
    axes[0].set_title("A  primary (paper's definition)", loc="left", fontsize=8.5)
    axes[1].set_title("B  full-ensemble analogue (exploratory)", loc="left", fontsize=8.5)
    fig.tight_layout()
    _save(fig, out, "fig10_congruence",
          "Figure 10 (Stage F2). Environmental vs mutational robustness per reference, 25 °C linear. (A) Environmental "
          "robustness as defined by Sanjuán et al. (2006): Boltzmann-weighted mean Hamming distance/L of all structures "
          "within 0.5 kcal/mol of the MFE (weights normalized within the window); Spearman ρ with bootstrap 95% CI and "
          "Holm-adjusted permutation p (Stage F family). (B) Exploratory full-ensemble analogue (ensemble defect).", made)
    return made
