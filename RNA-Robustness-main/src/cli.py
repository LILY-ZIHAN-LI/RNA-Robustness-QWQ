"""Command-line interface.

    python -m src.cli env        --config configs/main.yaml
    python -m src.cli fetch      --config configs/main.yaml     # Rfam + synthetic raw inputs
    python -m src.cli prepare    --config configs/main.yaml     # normalized manifest + exclusions
    python -m src.cli validate   --config configs/smoke.yaml    # pytest + smoke e2e + stage QC
    python -m src.cli benchmark  --config configs/main.yaml
    python -m src.cli run        --config configs/main.yaml [--workers N]
    python -m src.cli analyze    --config configs/main.yaml
    python -m src.cli plot       --config configs/main.yaml
    python -m src.cli report     --config configs/main.yaml
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MPLBACKEND", "Agg")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402

from . import data as D  # noqa: E402
from . import experiment as E  # noqa: E402

REPO = Path(__file__).resolve().parent.parent


def load_config(path: str) -> dict:
    p = Path(path)
    raw = p.read_bytes()
    cfg = yaml.safe_load(raw)
    cfg["_path"] = str(p)
    cfg["_config_sha256"] = hashlib.sha256(raw).hexdigest()
    expand_conditions(cfg)
    return cfg


def expand_conditions(cfg: dict) -> None:
    """Stage G helpers: (i) append the full-factorial conditions declared under `factorial`;
    (ii) replace `extras.conservation: true` by {file, sha256} of the conservation table, so the
    configuration hash covers its content (left as `true` until the table exists)."""
    fac = cfg.get("factorial")
    if fac:
        import itertools
        conds = cfg.setdefault("conditions", [])
        for ps, d, lp, t in itertools.product(fac["param_set"], fac["dangles"], fac["noLP"], fac["temperature"]):
            c = {"name": f"{fac['name_prefix']}_{ps}_d{d}_lp{int(bool(lp))}_T{t:g}", "temperature": float(t),
                 "circular": bool(fac["circular"]), "dangles": int(d), "noLP": bool(lp), "param_set": ps,
                 "groups": list(fac["groups"])}
            if fac.get("id_prefixes"):
                c["id_prefixes"] = list(fac["id_prefixes"])
            conds.append(c)
    cons = cfg.get("conservation")
    if cons:
        path = REPO / cons["output"]
        for c in cfg.get("conditions", []):
            ex = c.get("extras") or {}
            if ex.get("conservation") is True and path.exists():
                ex["conservation"] = {"file": cons["output"], "sha256": D.sha256_file(path)}


def _check_conservation_ready(cfg: dict) -> None:
    for c in cfg.get("conditions", []):
        if (c.get("extras") or {}).get("conservation") is True:
            raise SystemExit(f"condition {c['name']} needs the conservation table: run `conserve` first")


def P(cfg, key) -> Path:
    v = Path(cfg[key])
    return v if v.is_absolute() else REPO / v


def root_of(cfg, override=None) -> Path:
    r = Path(override) if override else P(cfg, "output_root")
    return r if r.is_absolute() else REPO / r


def log_to(root: Path, stage: str):
    lp = root / "logs" / f"{stage}_cli.log"
    lp.parent.mkdir(parents=True, exist_ok=True)

    def _log(msg):
        line = f"{time.strftime('%H:%M:%S')} {msg}"
        print(line, flush=True)
        with open(lp, "a") as fh:
            fh.write(line + "\n")
    return _log


# ---------------------------------------------------------------------------
def environment_record(cfg: dict) -> dict:
    import importlib.metadata as md
    import psutil
    import RNA

    pk = {}
    for name in ["ViennaRNA", "numpy", "pandas", "scipy", "matplotlib", "pytest", "biopython", "PyYAML",
                 "statsmodels", "psutil", "requests"]:
        try:
            pk[name] = md.version(name)
        except md.PackageNotFoundError:
            pk[name] = None
    try:
        commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO, capture_output=True, text=True).stdout.strip() or None
    except Exception:  # noqa: BLE001
        commit = None
    rnafold = rnafold_bin()
    rnafold_v = subprocess.run([rnafold, "--version"], capture_output=True, text=True).stdout.strip() if rnafold else None
    du = shutil.disk_usage(REPO)
    return {
        "time": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "os": platform.platform(), "python": sys.version,
        "cpu_count_logical": os.cpu_count(), "cpu_affinity": len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None,
        "ram_total_gb": round(psutil.virtual_memory().total / 2**30, 2),
        "ram_available_gb": round(psutil.virtual_memory().available / 2**30, 2),
        "disk_free_gb": round(du.free / 2**30, 2), "packages": pk, "viennarna_module": RNA.__version__,
        "energy_parameters": "Turner 2004 (RNA.params_load_RNA_Turner2004) unless a condition states otherwise",
        "rnafold_cli": rnafold_v, "rnafold_path": rnafold, "git_commit": commit,
        "config": cfg["_path"], "config_sha256": cfg["_config_sha256"], "seed": cfg.get("seed"),
        "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS"),
    }


def rnafold_bin() -> str | None:
    cand = os.environ.get("RNAFOLD_BIN") or shutil.which("RNAfold")
    if not cand:
        local = REPO / ".rnafold-env" / "bin" / "RNAfold"
        cand = str(local) if local.exists() else None
    return cand


def cmd_env(cfg, args):
    root = root_of(cfg, args.output_root)
    rec = environment_record(cfg)
    D.atomic_write_text(root / "logs" / f"environment_{cfg['stage']}.json", json.dumps(rec, indent=2))
    print(json.dumps(rec, indent=2))


def cmd_fetch(cfg, args):
    raw = P(cfg, "raw_dir")
    log = log_to(root_of(cfg, args.output_root), cfg["stage"])
    if "synthetic" in cfg:
        f, m = D.write_synthetic(cfg, raw)
        log(f"[fetch] synthetic panel {f} (verified against seed; existing raw files are never rewritten)")
    if "rfam" in cfg:
        rf = cfg["rfam"]
        if rf.get("organism_allowlist_from"):  # reuse the allow-list of another config verbatim
            rf["organism_allowlist"] = load_config(str(REPO / rf["organism_allowlist_from"]))["rfam"]["organism_allowlist"]
        panel = rf.get("panel_name", "rfam_panel")
        if (raw / f"{panel}.fasta").exists() and not args.force:
            log(f"[fetch] {panel}.fasta exists (immutable raw input); use --force to re-fetch")
        else:
            D.fetch_rfam_panel(cfg, raw, log=log)
        if rf.get("original_panel_fasta"):  # the expanded panel must reproduce the original references
            orig = {r.id: r.sequence for r in D.parse_fasta(REPO / rf["original_panel_fasta"])}
            new = {r.id: r.sequence for r in D.parse_fasta(raw / f"{panel}.fasta")}
            bad = [k for k, v in orig.items() if new.get(k) != v]
            if bad:
                raise SystemExit(f"[fetch] expanded panel does not reproduce original references: {bad}")
            log(f"[fetch] expanded panel reproduces all {len(orig)} original references exactly; "
                f"{len(new) - len(orig)} new references")
    if "shuffle" in cfg:
        sh = cfg["shuffle"]
        src = REPO / sh.get("source_fasta", "data/raw/rfam_panel.fasta")
        excl = {r.id for r in D.parse_fasta(REPO / sh["exclude_ids_fasta"])} if sh.get("exclude_ids_fasta") else None
        f, m = D.write_shuffled(cfg, raw, src, exclude_ids=excl)
        log(f"[fetch] shuffled controls {f} (deterministic; never rewritten)")
    sums = {p.name: D.sha256_file(p) for p in sorted(raw.glob("*")) if p.is_file()}
    D.atomic_write_text(raw / "SHA256SUMS.json", json.dumps(sums, indent=2, sort_keys=True))


def cmd_prepare(cfg, args):
    root = root_of(cfg, args.output_root)
    inputs = [{**i, "fasta": REPO / i["fasta"], "metadata": REPO / i["metadata"]} for i in cfg["inputs"]]
    lr = tuple(cfg["length_range"]) if cfg.get("length_range") else None
    man, exc = D.build_manifest(inputs, lr, P(cfg, "processed_dir"), root / "qc", cfg["manifest_name"])
    log = log_to(root, cfg["stage"])
    log(f"[prepare] manifest {cfg['manifest_name']}: {len(man)} accepted, {len(exc)} excluded")
    for e in exc:
        log(f"   excluded {e['reference_id']}: {e['reason']} {e['detail']}")


def _manifest(cfg):
    return D.load_manifest(P(cfg, "processed_dir"), cfg["manifest_name"])


# ---------------------------------------------------------------------------
def cmd_run(cfg, args):
    root = root_of(cfg, args.output_root)
    log = log_to(root, cfg["stage"])
    man = _manifest(cfg)
    _check_conservation_ready(cfg)
    workers = args.workers or cfg.get("workers", 1)
    rec = E.execute(man, cfg["conditions"], root, cfg["stage"], workers=workers,
                    check_degeneracy_groups=tuple(cfg.get("check_degeneracy_groups", [])), log=log,
                    max_units=args.max_units)
    log(f"[run] {json.dumps({k: v for k, v in rec.items() if k != 'tables'})}")
    if rec["complete"]:
        problems = qc_stage(pd.read_csv(rec["tables"]["summary"]), man, cfg["conditions"])
        fails = [p for p in problems if p[1] == "FAIL"]
        for p in problems:
            log(f"   QC {p[1]} {p[0]} {p[2]}")
        D.write_csv_atomic(root / "qc" / f"{cfg['stage']}_qc.csv",
                           [{"check": a, "result": b, "detail": c} for a, b, c in problems], ["check", "result", "detail"])
        if fails:
            log(f"[run] QC FAILED ({len(fails)} checks) - stage is NOT complete")
            sys.exit(2)
        log("[run] QC passed")
    else:
        log("[run] stage incomplete (not all units checkpointed)")


def qc_stage(summary: pd.DataFrame, manifest: list[dict], conditions: list[dict]) -> list[tuple[str, str, str]]:
    """Reconcile counts and value ranges of a stage summary against the manifest."""
    out = []

    def check(name, ok, detail=""):
        out.append((name, "PASS" if ok else "FAIL", detail))

    by_id = {m["reference_id"]: m for m in manifest}
    expected_units = sum(1 for c in conditions for m in manifest
                         if m["source_group"] in c["groups"]
                         and ("circular" if c["circular"] else "linear") in m["modeled_topologies"].split(";")
                         and (not c.get("id_prefixes") or m["reference_id"].startswith(tuple(c["id_prefixes"]))))
    check("unit_count", len(summary) == expected_units, f"{len(summary)} rows vs {expected_units} expected")
    dup = summary.duplicated(["reference_id", "condition"]).sum()
    check("no_duplicate_rows", dup == 0, f"{dup} duplicates")
    exp3L = summary.apply(lambda r: 3 * by_id[r.reference_id]["length"], axis=1)
    check("expected_count_eq_3L", bool((summary.expected_count == exp3L).all()))
    check("successful_plus_failed_eq_expected",
          bool((summary.successful_count + summary.failed_count == summary.expected_count).all()))
    check("no_failed_folds", int(summary.failed_count.sum()) == 0, f"total failed={int(summary.failed_count.sum())}")
    num = summary.select_dtypes("number").drop(columns=["ref_mfe_degeneracy"], errors="ignore")
    # NaN is legitimate only for (a) correlation/skew when a metric is constant and
    # (b) site-class metrics when the reference has no sites of that class
    allowed = {"spearman_hamming_bp", "spearman_hamming_absdmfe", "skew_hamming_norm"}
    nan_cols = []
    for c in [c for c in num.columns if c not in E.EXTRA_FIELDS]:
        bad = num[c].isna()
        if "paired_sites" in c and "unpaired" not in c:
            bad &= summary.n_mut_paired_sites > 0
        elif "unpaired_sites" in c:
            bad &= summary.n_mut_unpaired_sites > 0
        if bad.any() and c not in allowed:
            nan_cols.append(c)
    check("no_nan_core_metrics", not nan_cols, ",".join(nan_cols))
    check("neutrality_eq_zero_hamming_fraction", bool(np.allclose(summary.neutrality, summary.zero_hamming_fraction)))
    check("neutrality_eq_zero_bp_fraction", bool(np.allclose(summary.neutrality, summary.zero_bp_fraction)))
    for m in ("mean_hamming_norm", "max_hamming_norm", "mean_bp_norm", "q95_bp_norm", "neutrality", "paired_fraction"):
        check(f"range_0_1_{m}", bool(summary[m].between(0, 1).all()))
    check("length_matches_manifest", bool(summary.apply(lambda r: r.length == by_id[r.reference_id]["length"], axis=1).all()))
    check("sequence_hash_matches_manifest",
          bool(summary.apply(lambda r: r.sequence_sha256 == by_id[r.reference_id]["sequence_sha256"], axis=1).all()))
    check("site_class_counts_sum", bool((summary.n_mut_paired_sites + summary.n_mut_unpaired_sites == summary.successful_count).all()))
    check("ref_structure_length", bool(summary.apply(lambda r: len(r.ref_structure) == r.length, axis=1).all()))
    check("topology_label_consistent", bool(summary.apply(
        lambda r: r.topology == ("circular" if {c["name"]: c for c in conditions}[r.condition]["circular"] else "linear"), axis=1).all()))
    for c in conditions:  # Stage F extras must be present (non-NaN) exactly where requested
        ex = c.get("extras") or {}
        rows = summary[summary.condition == c["name"]]
        req = [f"neutrality_shape{lv}" for lv in ex.get("shapes") or []]
        if ex.get("ensemble"):
            req += ["ref_ensemble_defect", "mean_delta_ed", "frac_ref_structure_infeasible"]
        if ex.get("env_delta") is not None:
            req += ["env_robustness_window"]
        if ex.get("evolvability"):
            req += ["evolvability_exact", "n_distinct_mut_structures"]
        if ex.get("conservation"):
            req += ["cons_n_sites", "cons_n_other_sequences"]
        missing = [k for k in req if k not in rows.columns or rows[k].isna().any()]
        if req:
            check(f"extras_present_{c['name']}", not missing, ",".join(missing))
    return out


# ---------------------------------------------------------------------------
def cmd_benchmark(cfg, args):
    """Measure fold throughput on real manifest sequences, then extrapolate stage wall time."""
    import resource
    from .folding import FoldConfig, Folder
    from . import metrics as M
    from .bench import parallel_efficiency

    root = root_of(cfg, args.output_root)
    log = log_to(root, cfg["stage"])
    man = _manifest(cfg)
    n_folds = cfg["benchmark"]["n_folds"]
    conds = {c["name"]: c for c in cfg["conditions"]}
    rows = []
    workers = args.workers or cfg.get("workers", 1)
    for cname in cfg["benchmark"]["conditions"]:
        c = conds[cname]
        eligible = [m for m in man if m["source_group"] in c["groups"]
                    and ("circular" if c["circular"] else "linear") in m["modeled_topologies"]]
        eligible.sort(key=lambda m: (m["length"], m["reference_id"]))
        picks = [eligible[0], eligible[len(eligible) // 2], eligible[-1]]  # deterministic: min, median, max length
        fcfg = FoldConfig(c["temperature"], c["circular"], c["dangles"], c["noLP"], c["param_set"])
        folder = Folder(fcfg)
        for m in picks:
            muts = [x[3] for x in M.substitution_neighbors(m["_sequence"])][:n_folds]
            use_ens = bool((c.get("extras") or {}).get("ensemble"))
            ref_struct = folder.fold(m["_sequence"])[0]
            t0 = time.perf_counter()
            for s in muts:
                if use_ens:  # time the same work as the real unit: MFE + partition function
                    st, e, fc = folder.fold(s, return_fc=True)
                    folder.ensemble_vs(fc, e, ref_struct, s)
                else:
                    folder.fold(s)
            dt = time.perf_counter() - t0
            rows.append({"kind": "serial_throughput", "condition": cname, "reference_id": m["reference_id"],
                         "length": m["length"], "count": len(muts), "workers": 1, "elapsed_s": round(dt, 4),
                         "folds_per_s": round(len(muts) / dt, 2),
                         "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
                         "output_bytes": "", "note": "fold (+ partition function if ensemble extras), single process"})
            log(f"[bench] {cname} {m['reference_id']} L={m['length']}: {len(muts)/dt:.1f} folds/s")
    # parallel efficiency with the configured worker count on the longest sequence, first condition
    c = conds[cfg["benchmark"]["conditions"][0]]
    longest = max((m for m in man if m["source_group"] in c["groups"]), key=lambda m: (m["length"], m["reference_id"]))
    eff = parallel_efficiency(longest["_sequence"], c, n_folds, workers)
    rows.append({"kind": "parallel_efficiency", "condition": c["name"], "reference_id": longest["reference_id"],
                 "length": longest["length"], "count": n_folds * workers, "workers": workers,
                 "elapsed_s": round(eff["parallel_s"], 4), "folds_per_s": round(n_folds * workers / eff["parallel_s"], 2),
                 "peak_rss_mb": round(eff["peak_rss_children_mb"], 1), "output_bytes": "",
                 "note": f"efficiency={eff['efficiency']:.3f} (serial {eff['serial_s']:.2f}s; includes spawn overhead)"})
    log(f"[bench] parallel efficiency with {workers} workers: {eff['efficiency']:.3f}")
    # projection: fit time-per-fold ~ a * L^b per condition, sum over planned units
    proj_total = 0.0
    bench = pd.DataFrame(rows)
    from .folding import viennarna_version
    planned = E.plan_units(man, cfg["conditions"], viennarna_version(), root)
    done_paths = {u[3] for u in planned if E.load_checkpoint(u[3], u[0], u[2]) is not None}
    seen_proj: set = set()
    for cname in conds:
        b = bench[(bench.kind == "serial_throughput") & (bench.condition == cname)]
        if b.empty:
            b = bench[bench.kind == "serial_throughput"]  # fall back to all measured conditions (labelled)
        x, y = np.log(b.length.astype(float)), np.log(b.elapsed_s / b["count"])
        bcoef, acoef = np.polyfit(x, y, 1) if len(b) >= 2 else (2.0, float(y.mean() - 2 * x.mean()))
        c = conds[cname]
        # only units that still have to be computed (checkpoints shared with earlier stages are reused)
        units = [u[0] for u in planned if u[1]["name"] == cname and u[3] not in done_paths
                 and not (u[3] in seen_proj or seen_proj.add(u[3]))]
        t = sum((3 * m["length"] + 1) * np.exp(acoef) * m["length"] ** bcoef for m in units)
        proj_total += t
        rows.append({"kind": "projection", "condition": cname, "reference_id": f"{len(units)} units",
                     "length": "", "count": sum(3 * m["length"] + 1 for m in units), "workers": 1,
                     "elapsed_s": round(t, 2), "folds_per_s": "", "peak_rss_mb": "", "output_bytes": "",
                     "note": f"power-law fit exponent={bcoef:.2f}; serial estimate"})
    par = proj_total / (workers * max(eff["efficiency"], 1e-3))
    rows.append({"kind": "projection_total", "condition": "ALL", "reference_id": "", "length": "",
                 "count": "", "workers": workers, "elapsed_s": round(par, 2), "folds_per_s": "",
                 "peak_rss_mb": "", "output_bytes": "",
                 "note": f"serial {proj_total:.1f}s / ({workers} workers x eff {eff['efficiency']:.2f}); budget {cfg.get('time_budget_hours', 2)} h"})
    log(f"[bench] projected stage wall time: {par:.1f} s with {workers} workers (serial {proj_total:.1f} s)")
    if par > cfg.get("time_budget_hours", 2.0) * 3600:
        log("[bench] WARNING projected time exceeds budget: apply the predeclared reduction rule in the config")
    out = root / "tables" / f"benchmark_{cfg['stage']}.csv"
    D.write_csv_atomic(out, rows, list(rows[0].keys()))
    log(f"[bench] wrote {out}")


# ---------------------------------------------------------------------------
def combined_summary(root: Path, stages: list[str]) -> pd.DataFrame:
    frames = []
    for st in stages:
        p = root / "tables" / "runs" / f"{st}_summary.csv"
        if p.exists():
            f = pd.read_csv(p)
            f["stage"] = st
            frames.append(f)
    if not frames:
        raise SystemExit("no stage summaries found; run the experiments first")
    df = pd.concat(frames, ignore_index=True)
    # identical (reference, config_hash) units may appear in several stages: verify identity, keep one
    key = ["reference_id", "config_hash"]
    stages_col = df.groupby(key)["stage"].apply(lambda s: ";".join(sorted(set(s)))).rename("stages")
    vals = df.drop(columns=["stage", "elapsed_s", "folds_per_s"])
    nuniq = vals.groupby(key).nunique(dropna=False).max(axis=1)
    if (nuniq > 1).any():
        raise SystemExit(f"inconsistent duplicated units across stages: {nuniq[nuniq > 1].index.tolist()}")
    df = df.drop_duplicates(key).drop(columns=["stage"]).merge(stages_col.reset_index(), on=key)
    return df.sort_values(["source_group", "condition", "reference_id"]).reset_index(drop=True)


def cmd_analyze(cfg, args):
    from . import statistics as S
    root = root_of(cfg, args.output_root)
    log = log_to(root, "analyze")
    a = cfg["analysis"]
    seed = a["bootstrap_seed"]
    summ = combined_summary(root, a["stages"])
    tdir = root / "tables"
    out_cols = [c for c in E.SUMMARY_FIELDS if c in summ.columns] + ["stages"]
    summ[out_cols].to_csv(tdir / "reference_summary.csv", index=False)
    log(f"[analyze] reference_summary.csv: {len(summ)} rows; conditions={sorted(summ.condition.unique())}")
    # histograms: combine stage histogram tables with identical de-duplication
    hs = []
    for st in a["stages"]:
        p = tdir / "runs" / f"{st}_histograms.csv"
        if p.exists():
            hs.append(pd.read_csv(p))
    hist = pd.concat(hs).drop_duplicates(["reference_id", "config_hash", "metric", "bin_left"])
    hist.sort_values(["source_group", "condition", "reference_id", "metric", "bin_left"]).to_csv(
        tdir / "histograms.csv", index=False)

    metrics = a["primary_metrics"] + a["descriptive_metrics"]
    gs = S.group_summary(summ, ["mean_hamming_norm", "median_hamming_norm", "neutrality", "mean_bp_norm",
                                "mean_delta_mfe", "median_delta_mfe", "mean_abs_delta_mfe", "ref_mfe_per_nt",
                                "paired_fraction", "length", "gc_fraction", "neutrality_paired_sites",
                                "neutrality_unpaired_sites", "spearman_hamming_bp", "spearman_hamming_absdmfe"])
    gs.to_csv(tdir / "group_summary.csv", index=False)

    comps = [c for c in a["comparisons"] if {c["a"], c["b"]} <= set(summ.condition)]
    skipped = [c["name"] for c in a["comparisons"] if c not in comps]
    if skipped:
        log(f"[analyze] comparisons skipped (conditions not run): {skipped}")
    diffs = S.paired_differences(summ, comps, metrics) if comps else pd.DataFrame()
    primary = [(c["name"], m) for c in comps if not c.get("descriptive") for m in a["primary_metrics"]]
    stats_ = S.summarize_differences(diffs, primary, seed) if comps else pd.DataFrame()
    # context contrast (unpaired - paired site neutrality), per group, primary
    ctx = S.context_differences(summ, a["context_condition"])
    ctx.to_csv(tdir / "context_differences.csv", index=False)
    crow = []
    ctx_cols = {"diff_unpaired_minus_paired_neutrality": ("neutrality_paired_sites", "neutrality_unpaired_sites"),
                "diff_unpaired_minus_paired_hamming": ("mean_hamming_norm_paired_sites", "mean_hamming_norm_unpaired_sites")}
    for grp, g in ctx.groupby("source_group", sort=True):
        for col in ("diff_unpaired_minus_paired_neutrality", "diff_unpaired_minus_paired_hamming"):
            d = g[col].to_numpy()
            is_primary = col == "diff_unpaired_minus_paired_neutrality"
            p, meth = S.sign_flip_pvalue(d, seed=seed) if is_primary else (float("nan"), "")
            lo, hi = S.bootstrap_ci(d, np.mean, seed=seed)
            mlo, mhi = S.bootstrap_ci(d, np.median, seed=seed)
            sd = float(np.std(d, ddof=1))
            crow.append({"comparison": f"site_context_{grp}_{a['context_condition']}", "metric": col,
                         "n_references": len(d),
                         "mean_a": float(g[ctx_cols[col][0]].mean()), "mean_b": float(g[ctx_cols[col][1]].mean()),
                         "mean_diff": float(d.mean()), "median_diff": float(np.median(d)),
                         "sd_diff": sd, "cohens_dz": float(d.mean() / sd) if sd > 0 else float("nan"),
                         "boot95_mean_lo": lo, "boot95_mean_hi": hi, "boot95_median_lo": mlo, "boot95_median_hi": mhi,
                         "n_pos": int((d > 0).sum()), "n_neg": int((d < 0).sum()), "n_zero": int((d == 0).sum()),
                         "inference": "primary" if is_primary else "descriptive", "perm_p": p, "perm_method": meth})
    allstats = pd.concat([stats_, pd.DataFrame(crow)], ignore_index=True)
    mask = allstats.inference == "primary"
    allstats["perm_p_holm"] = float("nan")
    allstats.loc[mask, "perm_p_holm"] = S.holm(allstats.loc[mask, "perm_p"].tolist())
    allstats["holm_family_size"] = int(mask.sum())
    if not diffs.empty:
        diffs.to_csv(tdir / "condition_comparison.csv", index=False)
    # descriptive: does the reference MFE structure itself change between conditions?
    from . import metrics as Mx
    rs_rows = []
    for c in comps:
        a_ = summ[(summ.condition == c["a"]) & (summ.source_group == c["group"])].set_index("reference_id")
        b_ = summ[(summ.condition == c["b"]) & (summ.source_group == c["group"])].set_index("reference_id")
        for rid in sorted(set(a_.index) & set(b_.index)):
            sa, sb = a_.loc[rid, "ref_structure"], b_.loc[rid, "ref_structure"]
            L = int(a_.loc[rid, "length"])
            rs_rows.append({"comparison": c["name"], "reference_id": rid, "length": L,
                            "identical_ref_structure": sa == sb, "ref_hamming_norm": Mx.hamming(sa, sb) / L,
                            "ref_bp_norm": Mx.bp_distance(sa, sb) / L,
                            "ref_mfe_a": float(a_.loc[rid, "ref_mfe"]), "ref_mfe_b": float(b_.loc[rid, "ref_mfe"]),
                            "ref_mfe_b_minus_a": float(b_.loc[rid, "ref_mfe"]) - float(a_.loc[rid, "ref_mfe"])})
    if rs_rows:
        pd.DataFrame(rs_rows).to_csv(tdir / "reference_structure_changes.csv", index=False)
    allstats.to_csv(tdir / "comparison_statistics.csv", index=False)
    log(f"[analyze] {len(allstats)} comparison rows; Holm family size {int(mask.sum())}")
    sp = S.spearman_table(summ, [tuple(x) for x in a["spearman_pairs"]], seed=seed)
    sp.to_csv(tdir / "spearman_exploratory.csv", index=False)
    # exclusions combined (spec: results/qc/exclusions.csv)
    ex = [pd.read_csv(p) for p in sorted((root / "qc").glob("exclusions_*.csv"))]
    ex = [e.assign(manifest=p.stem.replace("exclusions_", "")) for e, p in zip(ex, sorted((root / "qc").glob("exclusions_*.csv")))]
    (pd.concat(ex) if ex else pd.DataFrame(columns=D.EXCLUSION_FIELDS)).to_csv(root / "qc" / "exclusions.csv", index=False)
    # benchmark combined
    bs = [pd.read_csv(p).assign(stage=p.stem.replace("benchmark_", "")) for p in sorted(tdir.glob("benchmark_*.csv"))]
    if bs:
        b = pd.concat(bs, ignore_index=True)
        for st in a["stages"]:
            lp = root / "logs" / f"{st}_run.jsonl"
            if lp.exists():
                for line in lp.read_text().splitlines():
                    r = json.loads(line)
                    if r["units_computed"] > 0:
                        b.loc[len(b)] = {"kind": "actual_run", "condition": "ALL", "reference_id": f"{r['units_computed']} units",
                                         "length": "", "count": "", "workers": r["workers"], "elapsed_s": r["wall_s"],
                                         "folds_per_s": "", "peak_rss_mb": max(r["peak_rss_self_mb"], r["peak_rss_children_mb"]),
                                         "output_bytes": dir_bytes(root), "note": f"measured at {r['time']}", "stage": st}
        b.to_csv(tdir / "benchmark.csv", index=False)
    log("[analyze] done")


def dir_bytes(p: Path) -> int:
    return sum(f.stat().st_size for f in p.rglob("*") if f.is_file())


# ---------------------------------------------------------------------------
def cmd_plot(cfg, args):
    from . import plotting
    root = root_of(cfg, args.output_root)
    made = plotting.make_all(root, cfg, P(cfg, "processed_dir"))
    for m in made:
        print("[plot]", m)


def cmd_report(cfg, args):
    from .report import write_report_numbers
    root = root_of(cfg, args.output_root)
    rec = environment_record(cfg)
    D.atomic_write_text(root / "logs" / "environment_report.json", json.dumps(rec, indent=2))
    path = write_report_numbers(root, cfg, rec)
    print("[report] wrote", path)


def cmd_conserve(cfg, args):
    """Stage G: per-reference conservation table from the Rfam SEED alignments (no folding)."""
    from .conservation import build_conservation_table
    root = root_of(cfg, args.output_root)
    log = log_to(root, cfg["stage"])
    c = cfg["conservation"]
    out = REPO / c["output"]
    table = build_conservation_table(_manifest(cfg), P(cfg, "raw_dir") / "rfam_seed", c["min_nongap_weight_fraction"])
    text = json.dumps(table, sort_keys=True)
    if out.exists() and out.read_text() != text:
        raise SystemExit(f"{out} exists and differs from a fresh computation; refusing to overwrite")
    D.atomic_write_text(out, text)
    n_ok = sum(1 for v in table.values() if v["n_other_sequences"] >= c["min_other_sequences"])
    log(f"[conserve] {len(table)} biological references; {n_ok} with >= {c['min_other_sequences']} other SEED "
        f"sequences; wrote {out} (sha256 {D.sha256_file(out)[:16]})")


def cmd_analyze_g(cfg, args):
    from . import stage_g
    root = root_of(cfg, args.output_root)
    stage_g.analyze(root, cfg, log=log_to(root, "analyze_g"))


def cmd_plot_g(cfg, args):
    from . import stage_g
    root = root_of(cfg, args.output_root)
    for m in stage_g.plot(root, cfg):
        print("[plot_g]", m)


def cmd_analyze_f(cfg, args):
    from . import stage_f
    root = root_of(cfg, args.output_root)
    stage_f.analyze(root, cfg, log=log_to(root, "analyze_f"))


def cmd_plot_f(cfg, args):
    from . import stage_f
    root = root_of(cfg, args.output_root)
    for m in stage_f.plot(root, []):
        print("[plot_f]", m)


def cmd_validate(cfg, args):
    from .validate import run_validation
    ok = run_validation(cfg, args, REPO, root_of(cfg, args.output_root))
    sys.exit(0 if ok else 1)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m src.cli")
    ap.add_argument("command", choices=["env", "fetch", "prepare", "validate", "benchmark", "run", "analyze", "plot", "report",
                                        "analyze_f", "plot_f", "conserve", "analyze_g", "plot_g"])
    ap.add_argument("--config", required=True)
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--output-root", default=None, help="override output_root from config")
    ap.add_argument("--max-units", type=int, default=None, help="compute at most N units (for resume testing)")
    ap.add_argument("--force", action="store_true", help="fetch: re-download raw inputs")
    ap.add_argument("--report-path", default=None, help="validate: report path (default results/qc/validation_report.md)")
    ap.add_argument("--stage-configs", nargs="*", default=None, help="validate: stage configs to QC-reconcile")
    args = ap.parse_args(argv)
    cfg = load_config(args.config)
    globals()[f"cmd_{args.command}"](cfg, args)


if __name__ == "__main__":
    main()
