"""Figures generated exclusively from saved result tables (noninteractive Agg backend).

Every figure is written as 300-dpi PNG and vector PDF to <root>/figures/, with a caption
file (<name>.caption.txt) stating sample sizes and settings. If the tables needed for a
figure are missing, the figure is skipped and the reason is written to figures/SKIPPED.txt.
"""
from __future__ import annotations

import os
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Arc, FancyBboxPatch  # noqa: E402

from . import metrics as M  # noqa: E402

# Palette: first three categorical slots of the validated reference palette (all-pairs safe).
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
GROUP_COLOR = {"biological": BLUE, "synthetic": ORANGE}
GROUP_MARKER = {"biological": "o", "synthetic": "s"}
TOPO_COLOR = {"linear": BLUE, "circular": ORANGE}

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "legend.fontsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "text.color": INK, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.axisbelow": True, "axes.spines.top": False, "axes.spines.right": False,
    "lines.linewidth": 2, "savefig.dpi": 300, "pdf.fonttype": 42, "font.family": "DejaVu Sans",
})


def _save(fig, outdir: Path, name: str, caption: str, made: list):
    outdir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"{name}.{ext}", bbox_inches="tight", dpi=300)
    (outdir / f"{name}.caption.txt").write_text(caption.strip() + "\n")
    plt.close(fig)
    made.append(str(outdir / f"{name}.png"))


def _arc_diagram(ax, structure: str, color: str, title: str, circular: bool):
    L = len(structure)
    pairs = M.pair_set(structure)
    ax.plot([1, L], [0, 0], color=INK2, lw=1)
    for i, j in pairs:  # 1-based display coordinates
        ax.add_patch(Arc(((i + j) / 2 + 1, 0), j - i, (j - i) * 0.9, theta1=0, theta2=180, color=color, lw=0.8))
    ax.set_xlim(-1, L + 2)
    ax.set_ylim(-0.08 * L, 0.5 * L)
    ax.set_yticks([])
    ax.grid(False)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("position (nt, 1-based)" + ("  [circular: positions L and 1 are adjacent]" if circular else ""), fontsize=7.5)
    ax.set_title(title, loc="left")


def fig1_examples_workflow(summ: pd.DataFrame, outdir: Path, made: list):
    # Deterministic example choice: shortest biological reference (25 C linear) and the first
    # synthetic L=80 replicate under linear and circular folding at 25 C.
    bio = summ[(summ.source_group == "biological") & (summ.condition == "T25_linear")].sort_values(["length", "reference_id"])
    syn_id = "SYN_L080_R1"
    syn = summ[(summ.reference_id == syn_id) & (summ.condition.isin(["T25_linear", "T25_circular"]))]
    if bio.empty or len(syn) < 2:
        return f"fig1: missing example rows (bio={len(bio)}, synthetic={len(syn)})"
    b = bio.iloc[0]
    sl = syn[syn.condition == "T25_linear"].iloc[0]
    sc = syn[syn.condition == "T25_circular"].iloc[0]
    fig = plt.figure(figsize=(7.2, 7.4))
    gs = fig.add_gridspec(4, 1, height_ratios=[1, 1, 1, 0.9], hspace=1.0)
    for k, (row, col, circ) in enumerate([(b, BLUE, False), (sl, ORANGE, False), (sc, ORANGE, True)]):
        ax = fig.add_subplot(gs[k])
        _arc_diagram(ax, row.ref_structure, col,
                     f"{'ABC'[k]}  {row.reference_id} ({row.source_group}), L={row.length} nt, {row.temperature_c:g} °C, "
                     f"{row.topology}: MFE = {row.ref_mfe:.2f} kcal/mol, {int(row.ref_n_pairs)} bp", circ)
    ax = fig.add_subplot(gs[3])
    ax.axis("off")
    steps = ["Inputs\nRfam SEED\n(allow-list)\n+ synthetic", "QC +\nmanifest\n(ACGU, SHA256,\nexclusions)",
             "Fold reference\nViennaRNA 2.8.0\nTurner 2004\nT, topology set", "Fold all 3L\nsingle-\nsubstitution\nmutants",
             "Aggregate\nper reference\nd_H/L, neutrality\nd_BP/L, ΔMFE", "Reference-level\nstatistics\n(paired tests,\nHolm)"]
    n = len(steps)
    for i, s in enumerate(steps):
        x = i / n + 0.005
        ax.add_patch(FancyBboxPatch((x, 0.1), 1 / n - 0.03, 0.8, boxstyle="round,pad=0.01,rounding_size=0.02",
                                    fc="#f4f4f4", ec=INK2, lw=0.8, transform=ax.transAxes))
        ax.text(x + (1 / n - 0.03) / 2, 0.5, s, ha="center", va="center", fontsize=6.2, transform=ax.transAxes)
        if i < n - 1:
            ax.annotate("", xy=(x + 1 / n - 0.002, 0.5), xytext=(x + 1 / n - 0.028, 0.5), xycoords="axes fraction",
                        arrowprops=dict(arrowstyle="->", color=INK2, lw=1))
    ax.set_title("D  Workflow (schematic of the computation, not data)", loc="left")
    _save(fig, outdir, "fig1_examples_workflow",
          f"Figure 1. (A-C) Arc diagrams of predicted MFE secondary structures (ViennaRNA 2.8.0, Turner 2004, "
          f"dangles=2, 25 °C) for {b.reference_id} (linear) and synthetic fixture {syn_id} folded as linear and as "
          f"circular. Arcs connect paired positions. (D) Workflow schematic.", made)
    return None


def _mean_density(hist: pd.DataFrame, metric: str, keys: list[str]) -> pd.DataFrame:
    h = hist[hist.metric == metric].copy()
    tot = h.groupby(keys + ["reference_id"])["count"].transform("sum")
    h["frac"] = h["count"] / tot
    return h


def _ccdf(h: pd.DataFrame) -> pd.DataFrame:
    """Per-reference survival P(d >= bin_left), exact at bin edges, from fixed-bin counts."""
    out = []
    for keys, g in h.groupby(["condition", "source_group", "reference_id"], sort=True):
        g = g.sort_values("bin_left")
        c = g["count"].to_numpy(float)
        surv = c[::-1].cumsum()[::-1] / c.sum()
        out.append(pd.DataFrame({"condition": keys[0], "source_group": keys[1], "reference_id": keys[2],
                                 "x": g.bin_left.to_numpy(), "surv": surv}))
    return pd.concat(out, ignore_index=True)


def fig2_hamming_distributions(hist: pd.DataFrame, summ: pd.DataFrame, outdir: Path, made: list):
    h = hist[hist.metric == "hamming_norm"]
    if h[h.condition == "T25_linear"].empty:
        return "fig2: no T25_linear histograms"
    cc = _ccdf(h)
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.1), sharey=True)
    ax = axes[0]
    base = cc[cc.condition == "T25_linear"]
    ns = {}
    for grp in ("biological", "synthetic"):
        g = base[base.source_group == grp]
        if g.empty:
            continue
        ns[grp] = g.reference_id.nunique()
        for _, r in g.groupby("reference_id"):
            ax.step(r.x, r.surv.where(r.surv > 0), where="post", color=GROUP_COLOR[grp], alpha=0.25, lw=0.7)
        m = g.groupby("x")["surv"].mean()
        ax.step(m.index, m.values, where="post", color=GROUP_COLOR[grp], lw=2.2, label=f"{grp} mean (n={ns[grp]})")
    ax.set_yscale("log")
    ax.set_ylim(1e-3, 1.05)
    ax.set_xlim(0, 0.6)
    ax.set_xlabel("normalized Hamming distance x = d$_H$/L")
    ax.set_ylabel("fraction of 3L mutants with d$_H$/L ≥ x")
    ax.set_title("A  25 °C, linear", loc="left")
    ax.legend(frameon=False)
    ax = axes[1]
    syn = cc[cc.source_group == "synthetic"]
    styles = {"T25_linear": (BLUE, "-"), "T37_linear": (BLUE, ":"), "T25_circular": (ORANGE, "-"), "T37_circular": (ORANGE, ":")}
    have = [c for c in styles if c in set(syn.condition)]
    n_syn = syn.reference_id.nunique()
    if len(have) < 2:
        ax.set_visible(False)
    for c in have:
        m = syn[syn.condition == c].groupby("x")["surv"].mean()
        col, ls = styles[c]
        t, topo = c.split("_")
        ax.step(m.index, m.values, where="post", color=col, ls=ls, lw=2.2, label=f"{t[1:]} °C, {topo}")
    ax.set_xlim(0, 0.6)
    ax.set_xlabel("normalized Hamming distance x = d$_H$/L")
    ax.set_title(f"B  synthetic (n={n_syn}): equal-weight means", loc="left")
    ax.legend(frameon=False)
    fig.tight_layout()
    _save(fig, outdir, "fig2_hamming_distributions",
          f"Figure 2. Complementary cumulative distribution of normalized Hamming distance d_H/L between each "
          f"single-substitution mutant's MFE structure and the reference MFE structure: fraction of the 3L mutants "
          f"with d_H/L ≥ x, evaluated exactly at fixed bin edges (width 0.01); log y-axis; x-axis truncated at 0.6. Thick lines: equal-weight "
          f"means over references; thin lines: individual references. (A) 25 °C, linear folding: biological "
          f"n={ns.get('biological', 0)}, synthetic n={ns.get('synthetic', 0)} references. (B) Synthetic fixtures "
          f"(n={n_syn}) under 25/37 °C × linear/circular folding. ViennaRNA 2.8.0, Turner 2004, dangles=2. "
          f"Structural neutrality (d_H = 0) per reference is shown in Fig. 3.", made)
    return None


def fig3_neutrality_vs_distance(summ: pd.DataFrame, spear: pd.DataFrame, outdir: Path, made: list):
    s = summ[summ.condition == "T25_linear"]
    if s.empty:
        return "fig3: no T25_linear rows"
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2))
    for grp in ("biological", "synthetic"):
        g = s[s.source_group == grp]
        r = spear[(spear.source_group == grp) & (spear.condition == "T25_linear") & (spear.x == "mean_hamming_norm") & (spear.y == "neutrality")]
        lab = f"{grp} (n={len(g)})"
        if not r.empty and np.isfinite(r.spearman_rho.iloc[0]):
            lab += f", ρ={r.spearman_rho.iloc[0]:.2f} [{r.boot95_lo.iloc[0]:.2f}, {r.boot95_hi.iloc[0]:.2f}]"
        axes[0].scatter(g.mean_hamming_norm, g.neutrality, s=36, marker=GROUP_MARKER[grp], color=GROUP_COLOR[grp],
                        edgecolor="white", linewidth=1, label=lab, zorder=3)
        axes[1].scatter(g.length, g.neutrality, s=36, marker=GROUP_MARKER[grp], color=GROUP_COLOR[grp],
                        edgecolor="white", linewidth=1, label=f"{grp} (n={len(g)})", zorder=3)
    for k, (_, r) in enumerate(s[s.source_group == "biological"].sort_values("neutrality").iterrows()):
        axes[0].annotate(r.reference_id.split("_", 2)[-1], (r.mean_hamming_norm, r.neutrality), fontsize=6, color=INK2,
                         xytext=(4, 3 if k % 2 else -8), textcoords="offset points")
    axes[0].set_xlabel("mean normalized Hamming distance (per reference)")
    axes[0].set_ylabel("structural neutrality\n(fraction of 3L mutants, identical MFE structure)")
    axes[0].set_title("A  neutrality vs mean structural distance", loc="left")
    axes[0].legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(0, -0.22), ncol=1)
    axes[1].set_xlabel("sequence length L (nt)")
    axes[1].set_title("B  neutrality vs length", loc="left")
    axes[1].legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(0, -0.22))
    _save(fig, outdir, "fig3_neutrality_vs_distance",
          "Figure 3. Reference-level structural neutrality versus (A) mean normalized Hamming distance and (B) sequence "
          "length, 25 °C, linear folding. One point per reference sequence. ρ: Spearman correlation with percentile "
          "bootstrap 95% CI over references (exploratory; no causal interpretation).", made)
    return None


def fig4_paired_effects(diffs: pd.DataFrame, cstats: pd.DataFrame, outdir: Path, made: list):
    if diffs is None or diffs.empty:
        return "fig4: no paired condition comparisons (sensitivity stage not run)"
    comps = ["topology_at_25C", "topology_at_37C", "temperature_linear", "temperature_circular"]
    comps = [c for c in comps if c in set(diffs.comparison)]
    metrics = [("neutrality", "neutrality"), ("mean_hamming_norm", "mean d$_H$/L")]
    fig, axes = plt.subplots(len(metrics), len(comps) + 1, figsize=(7.6, 5.0),
                             gridspec_kw={"width_ratios": [1] * len(comps) + [1.6]})
    short = {"topology_at_25C": "topology\nat 25 °C", "topology_at_37C": "topology\nat 37 °C",
             "temperature_linear": "temperature\nlinear", "temperature_circular": "temperature\ncircular"}
    for i, (m, mlab) in enumerate(metrics):
        allv = diffs[diffs.metric == m]
        lo, hi = min(allv.value_a.min(), allv.value_b.min()), max(allv.value_a.max(), allv.value_b.max())
        pad = 0.05 * (hi - lo)
        for j, c in enumerate(comps):
            ax = axes[i, j]
            d = diffs[(diffs.comparison == c) & (diffs.metric == m)]
            for _, r in d.iterrows():
                ax.plot([0, 1], [r.value_a, r.value_b], color=INK2, lw=0.7, alpha=0.6)
            ca = BLUE if "linear" in d.condition_a.iloc[0] else ORANGE
            cb = BLUE if "linear" in d.condition_b.iloc[0] else ORANGE
            ax.scatter(np.zeros(len(d)), d.value_a, color=ca, s=14, zorder=3, marker="o")
            ax.scatter(np.ones(len(d)), d.value_b, color=cb, s=14, zorder=3, marker="s")
            ax.set_xticks([0, 1], [d.condition_a.iloc[0].replace("_", "\n"), d.condition_b.iloc[0].replace("_", "\n")], fontsize=6.5)
            ax.set_xlim(-0.3, 1.3)
            ax.set_ylim(lo - pad, hi + pad)
            if j == 0:
                ax.set_ylabel(mlab)
            else:
                ax.set_yticklabels([])
            if i == 0:
                ax.set_title(short.get(c, c), fontsize=7.5)
        ax = axes[i, -1]
        st = cstats[(cstats.metric == m) & (cstats.comparison.isin(comps))].set_index("comparison").loc[comps]
        y = np.arange(len(comps))[::-1]
        ax.axvline(0, color=INK2, lw=0.8)
        ax.errorbar(st.mean_diff, y, xerr=[st.mean_diff - st.boot95_mean_lo, st.boot95_mean_hi - st.mean_diff],
                    fmt="o", color=INK, ms=4, capsize=2, lw=1)
        ax.set_yticks(y, [f"{short.get(c, c).replace(chr(10), ' ')}\nHolm p={st.loc[c, 'perm_p_holm']:.2g}" for c in comps], fontsize=6.3)
        ax.yaxis.tick_right()
        ax.set_ylim(-0.6, len(comps) - 0.4)
        ax.set_xlabel("mean paired difference (b − a)", fontsize=7)
        if i == 0:
            ax.set_title("mean difference\n(bootstrap 95% CI)", fontsize=7.5)
    n = diffs.reference_id.nunique()
    fig.tight_layout()
    _save(fig, outdir, "fig4_paired_effects",
          f"Figure 4. Paired sensitivity of reference-level robustness to topology and temperature on the same n={n} "
          f"synthetic fixtures. Left: per-reference values under condition a (circle) and b (square), lines connect the "
          f"same reference (blue = linear, orange = circular). Right: mean paired difference (b − a) with percentile "
          f"bootstrap 95% CI over references and Holm-adjusted exact sign-flip permutation p-values (Holm family = all "
          f"predeclared primary tests). ViennaRNA 2.8.0, Turner 2004, dangles=2.", made)
    return None


def fig5_metric_agreement(summ: pd.DataFrame, hist: pd.DataFrame, ctx: pd.DataFrame, outdir: Path, made: list):
    s = summ[summ.condition == "T25_linear"]
    if s.empty:
        return "fig5: no T25_linear rows"
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.0))
    ax = axes[0, 0]
    for grp in ("biological", "synthetic"):
        g = summ[summ.source_group == grp]
        ax.scatter(g.mean_hamming_norm, g.mean_bp_norm, s=22, marker=GROUP_MARKER[grp], color=GROUP_COLOR[grp],
                   edgecolor="white", linewidth=0.8, label=f"{grp} ({len(g)} reference×condition rows)", zorder=3)
    mx = max(summ.mean_hamming_norm.max(), summ.mean_bp_norm.max()) * 1.05
    ax.plot([0, mx], [0, mx / 2], color=INK2, lw=0.8, ls="--", label="lower bound d$_{BP}$ = d$_H$/2")
    ax.set_xlabel("mean d$_H$/L")
    ax.set_ylabel("mean d$_{BP}$/L")
    ax.set_title("A  Hamming vs base-pair distance", loc="left")
    ax.legend(frameon=False, fontsize=6.5)
    ax = axes[0, 1]
    data = [summ[summ.source_group == g].spearman_hamming_bp.dropna() for g in ("biological", "synthetic")]
    data2 = [summ[summ.source_group == g].spearman_hamming_absdmfe.dropna() for g in ("biological", "synthetic")]
    pos = [1, 2, 4, 5]
    bp = ax.boxplot(data + data2, positions=pos, widths=0.6, patch_artist=True, showfliers=True)
    for patch, col in zip(bp["boxes"], [BLUE, ORANGE, BLUE, ORANGE]):
        patch.set_facecolor(col)
        patch.set_alpha(0.5)
    for med in bp["medians"]:
        med.set_color(INK)
    ax.set_xticks([1.5, 4.5], ["ρ(d$_H$, d$_{BP}$)", "ρ(d$_H$, |ΔMFE|)"])
    ax.set_ylabel("within-reference Spearman ρ\nacross 3L mutants")
    ax.set_title("B  metric agreement (blue bio, orange syn)", loc="left")
    ax = axes[1, 0]
    h = _mean_density(hist, "delta_mfe", ["condition"])
    h = h[h.condition == "T25_linear"]
    for grp in ("biological", "synthetic"):
        g = h[h.source_group == grp]
        m = g.groupby("bin_left")["frac"].mean()
        ax.step(m.index, m.values, where="post", color=GROUP_COLOR[grp], lw=2, label=f"{grp} (n={g.reference_id.nunique()})")
    ax.axvline(0, color=INK2, lw=0.8)
    ax.set_xlim(-6, 10)
    ax.set_xlabel("ΔMFE = MFE(mutant) − MFE(reference) (kcal/mol; bin 0.5)")
    ax.set_ylabel("fraction of mutants (equal-weight mean)")
    ax.set_title("C  ΔMFE distribution, 25 °C linear", loc="left")
    ax.legend(frameon=False, fontsize=7)
    ax = axes[1, 1]
    c = ctx[ctx.condition == "T25_linear"]
    for k, grp in enumerate(("biological", "synthetic")):
        g = c[c.source_group == grp].dropna(subset=["neutrality_paired_sites", "neutrality_unpaired_sites"])
        for _, r in g.iterrows():
            ax.plot([2 * k, 2 * k + 1], [r.neutrality_paired_sites, r.neutrality_unpaired_sites], color=GROUP_COLOR[grp], lw=0.8, alpha=0.6)
        ax.scatter(np.full(len(g), 2 * k), g.neutrality_paired_sites, color=GROUP_COLOR[grp], s=12, marker="o", zorder=3)
        ax.scatter(np.full(len(g), 2 * k + 1), g.neutrality_unpaired_sites, color=GROUP_COLOR[grp], s=12, marker="s", zorder=3)
    ax.set_xticks([0, 1, 2, 3], ["bio\npaired", "bio\nunpaired", "syn\npaired", "syn\nunpaired"])
    ax.set_ylabel("neutrality of mutants at\nreference-paired / unpaired sites")
    ax.set_title("D  site context, 25 °C linear", loc="left")
    fig.tight_layout()
    nb, ns = (s.source_group == "biological").sum(), (s.source_group == "synthetic").sum()
    _save(fig, outdir, "fig5_metric_agreement_dmfe",
          f"Figure 5. (A) Reference-level mean normalized Hamming vs base-pair distance, all reference × condition rows "
          f"(dashed: d_BP = d_H/2, a strict lower bound - every differing dot-bracket position belongs to at least one pair "
          f"of the symmetric difference and each such pair covers at most two positions; excess above the line reflects "
          f"partner shifts that change pairs without changing the bracket character). "
          f"(B) Within-reference Spearman correlations between per-mutant metrics (all conditions). (C) Equal-weight mean "
          f"distribution of ΔMFE (difference of separately optimized MFEs; not a fixed-structure perturbation), 25 °C linear, "
          f"biological n={nb}, synthetic n={ns}. (D) Neutrality of mutants at positions paired vs unpaired in the reference "
          f"MFE structure, lines connect the same reference.", made)
    return None


def fig6_benchmark(bench: pd.DataFrame, outdir: Path, made: list):
    b = bench[bench.kind == "serial_throughput"] if bench is not None else pd.DataFrame()
    if b.empty:
        return "fig6: no benchmark rows"
    fig, ax = plt.subplots(figsize=(4.2, 3.0))
    for cond, g in b.groupby("condition"):
        g = g.sort_values("length")
        col = ORANGE if "circular" in cond else BLUE
        ls = ":" if "37" in cond else "-"
        ax.plot(g.length.astype(float), g.folds_per_s.astype(float), color=col, ls=ls, marker="o", ms=4, lw=1.5,
                label=f"{cond} ({g.stage.iloc[0]})")
    ax.set_yscale("log")
    ax.set_xlabel("sequence length (nt)")
    ax.set_ylabel("MFE folds per second (1 process)")
    ax.legend(frameon=False, fontsize=6)
    _save(fig, outdir, "fig6_benchmark",
          "Figure S1. Measured single-process MFE folding throughput (fold + energy re-evaluation) on manifest sequences "
          "(shortest, median and longest per benchmarked condition). ViennaRNA 2.8.0 Python API.", made)
    return None


def fig7_temperature_series(summ: pd.DataFrame, outdir: Path, made: list):
    syn = summ[(summ.source_group == "synthetic") & (summ.param_set == "turner2004")]
    temps = sorted(syn.temperature_c.unique())
    if len(temps) < 3:
        return "fig7: fewer than 3 temperatures available (extension not run)"
    fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.8))
    for ax, (m, lab) in zip(axes, [("neutrality", "structural neutrality"), ("mean_hamming_norm", "mean d$_H$/L"),
                                   ("ref_mfe_per_nt", "reference MFE / L (kcal/mol/nt)")]):
        for topo, mk in (("linear", "o"), ("circular", "s")):
            g = syn[syn.topology == topo]
            for _, r in g.groupby("reference_id"):
                r = r.sort_values("temperature_c")
                ax.plot(r.temperature_c, r[m], color=TOPO_COLOR[topo], lw=0.5, alpha=0.25)
            mm = g.groupby("temperature_c")[m].mean()
            ax.plot(mm.index, mm.values, color=TOPO_COLOR[topo], marker=mk, ms=5, lw=2, label=f"{topo} mean")
        ax.set_xlabel("folding temperature (°C)")
        ax.set_title(lab, fontsize=8.5, loc="left")
        ax.set_xticks(temps)
    axes[0].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    n = syn.reference_id.nunique()
    _save(fig, outdir, "fig7_temperature_series",
          f"Figure S2 (optional extension, descriptive). Reference-level neutrality, mean normalized Hamming distance and "
          f"reference MFE per nucleotide of the n={n} synthetic fixtures at {', '.join(f'{t:g}' for t in temps)} °C, linear "
          f"(blue, circles) and circular (orange, squares) folding. Thin lines: individual references; thick: "
          f"equal-weight means. Turner 2004, dangles=2. No inferential tests.", made)
    return None


def make_all(root: Path, cfg: dict, processed_dir: Path) -> list[str]:
    t = root / "tables"
    out = root / "figures"
    made, skipped = [], []
    summ = pd.read_csv(t / "reference_summary.csv")
    hist = pd.read_csv(t / "histograms.csv")
    spear = pd.read_csv(t / "spearman_exploratory.csv")
    ctx = pd.read_csv(t / "context_differences.csv")
    diffs = pd.read_csv(t / "condition_comparison.csv") if (t / "condition_comparison.csv").exists() else None
    cstats = pd.read_csv(t / "comparison_statistics.csv")
    bench = pd.read_csv(t / "benchmark.csv") if (t / "benchmark.csv").exists() else None
    for res in (fig1_examples_workflow(summ, out, made), fig2_hamming_distributions(hist, summ, out, made),
                fig3_neutrality_vs_distance(summ, spear, out, made), fig4_paired_effects(diffs, cstats, out, made),
                fig5_metric_agreement(summ, hist, ctx, out, made), fig6_benchmark(bench, out, made),
                fig7_temperature_series(summ, out, made)):
        if res:
            skipped.append(res)
    (out / "SKIPPED.txt").write_text("\n".join(skipped) + ("\n" if skipped else "none\n"))
    return made
