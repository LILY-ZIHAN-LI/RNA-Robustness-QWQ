"""Neighbourhood robustness experiment: fold every single-substitution mutant of each
reference under one model condition and keep only aggregate sufficient statistics.

Unit of work = (reference, condition). Each unit's result is checkpointed atomically as
JSON keyed by (reference_id, sequence_sha256, condition config_hash) so reruns resume
without duplicate rows. No per-mutant results are written to disk.
"""
from __future__ import annotations

import hashlib
import json
import multiprocessing as mp
import os
import platform
import resource
import sys
import time
from pathlib import Path

import numpy as np
from scipy import stats as sstats

from . import metrics as M
from .data import atomic_write_text, write_csv_atomic

METRIC_VERSION = "1.0"  # bump if metric definitions change (invalidates checkpoints)

HIST_BINS = {
    "hamming_norm": np.round(np.linspace(0.0, 1.0, 101), 4).tolist(),  # width 0.01
    "bp_norm": np.round(np.linspace(0.0, 1.0, 101), 4).tolist(),
    # delta MFE (kcal/mol): width 0.5 from -10 to +20; values outside go to edge bins
    "delta_mfe": np.round(np.arange(-10.0, 20.0001, 0.5), 2).tolist(),
}

SUMMARY_FIELDS = [
    "reference_id", "source_group", "length", "gc_fraction", "topology", "temperature_c", "dangles",
    "noLP", "param_set", "condition", "model_version", "expected_count", "successful_count", "failed_count",
    "mean_hamming_norm", "median_hamming_norm", "sd_hamming_norm", "q05_hamming_norm", "q25_hamming_norm",
    "q75_hamming_norm", "q95_hamming_norm", "max_hamming_norm", "skew_hamming_norm",
    "neutrality", "zero_hamming_fraction", "zero_bp_fraction",
    "mean_bp_norm", "median_bp_norm", "q95_bp_norm",
    "mean_delta_mfe", "median_delta_mfe", "q05_delta_mfe", "q95_delta_mfe", "mean_abs_delta_mfe",
    "frac_delta_mfe_negative",
    "n_mut_paired_sites", "n_mut_unpaired_sites", "neutrality_paired_sites", "neutrality_unpaired_sites",
    "mean_hamming_norm_paired_sites", "mean_hamming_norm_unpaired_sites",
    "spearman_hamming_bp", "spearman_hamming_absdmfe",
    "ref_mfe", "ref_mfe_per_nt", "paired_fraction", "ref_n_pairs", "ref_mfe_degeneracy", "ref_structure",
    "sequence_sha256", "config_hash", "elapsed_s", "folds_per_s",
]


EXTRA_FIELDS = [
    "neutrality_shape1", "neutrality_shape3", "neutrality_shape5", "ref_shape1", "ref_shape3", "ref_shape5",
    "ref_ensemble_defect", "ref_prob_mfe_structure", "ref_ens_mean_bp_norm", "mean_ed_mut", "mean_delta_ed",
    "median_delta_ed", "frac_ref_structure_infeasible", "median_log10_prob_ratio", "mean_log10_prob_ratio_feasible",
    "spearman_hamming_delta_ed", "env_robustness_window", "env_n_structures_window",
    # Stage G extras
    "n_distinct_mut_structures", "evolvability_exact",
    "cons_n_other_sequences", "cons_n_sites", "cons_n_paired", "cons_n_unpaired", "cons_rho_all",
    "cons_rho_paired", "cons_rho_unpaired", "cons_z_strat", "cons_mean_paired", "cons_mean_unpaired",
    "cons_n_consensus_pairs", "cons_ss_sensitivity", "cons_ss_ppv",
]

_CONS_CACHE: dict[str, dict] = {}


def _load_conservation(spec: dict) -> dict:
    """Load (and verify) the per-reference conservation table referenced by a condition's extras."""
    key = spec["sha256"]
    if key not in _CONS_CACHE:
        from .data import sha256_file
        path = Path(spec["file"])
        if sha256_file(path) != spec["sha256"]:
            raise ValueError(f"conservation file {path} changed since the condition was planned")
        _CONS_CACHE[key] = json.loads(path.read_text())
    return _CONS_CACHE[key]


def _fisher_z(r: float) -> float:
    return float(np.arctanh(np.clip(r, -0.999999, 0.999999)))


def conservation_summary(pos_sens: np.ndarray, paired_pos: np.ndarray, ref_pairs: set, cons: dict) -> dict:
    """Aggregate GA statistics for one reference: Spearman(site sensitivity, conservation) overall
    and within site class, plus agreement of the MFE pairs with the consensus pairs. Per-site
    values stay in memory only."""
    c = np.array([np.nan if v is None else v for v in cons["conservation"]], float)
    ok = ~np.isnan(c) & ~np.isnan(pos_sens)

    def rho(mask):
        a, b = pos_sens[mask], c[mask]
        if mask.sum() < 4 or np.all(a == a[0]) or np.all(b == b[0]):
            return float("nan")
        return float(sstats.spearmanr(a, b).statistic)

    r_all, r_p, r_u = rho(ok), rho(ok & paired_pos), rho(ok & ~paired_pos)
    zs, ws = [], []
    for r, n_ in ((r_p, int((ok & paired_pos).sum())), (r_u, int((ok & ~paired_pos).sum()))):
        if not np.isnan(r) and n_ > 3:
            zs.append(_fisher_z(r))
            ws.append(n_ - 3)
    cp = {tuple(x) for x in cons["consensus_pairs"]}
    return {
        "cons_n_other_sequences": cons["n_other_sequences"], "cons_n_sites": int(ok.sum()),
        "cons_n_paired": int((ok & paired_pos).sum()), "cons_n_unpaired": int((ok & ~paired_pos).sum()),
        "cons_rho_all": r_all, "cons_rho_paired": r_p, "cons_rho_unpaired": r_u,
        "cons_z_strat": float(np.average(zs, weights=ws)) if zs else float("nan"),
        "cons_mean_paired": float(c[ok & paired_pos].mean()) if (ok & paired_pos).any() else float("nan"),
        "cons_mean_unpaired": float(c[ok & ~paired_pos].mean()) if (ok & ~paired_pos).any() else float("nan"),
        "cons_n_consensus_pairs": len(cp),
        "cons_ss_sensitivity": len(cp & ref_pairs) / len(cp) if cp else float("nan"),
        "cons_ss_ppv": len(cp & ref_pairs) / len(ref_pairs) if ref_pairs else float("nan"),
    }


def condition_hash(cond: dict, model_version: str) -> str:
    payload = {"fold": {k: cond[k] for k in ("temperature", "circular", "dangles", "noLP", "param_set")},
               "model_version": model_version, "metric_version": METRIC_VERSION, "hist_bins": HIST_BINS}
    if cond.get("extras"):  # Stage F extras; absent for Stages A-C so their hashes are unchanged
        payload["extras"] = cond["extras"]
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()[:16]


def _hist(values: np.ndarray, edges: list[float]) -> list[int]:
    e = np.asarray(edges)
    clipped = np.clip(values, e[0], e[-1])
    counts, _ = np.histogram(clipped, bins=e)
    return counts.astype(int).tolist()


def _q(a, q):
    return float(np.quantile(a, q)) if len(a) else float("nan")


def run_unit(ref: dict, cond: dict, check_degeneracy: bool = False) -> dict:
    """Fold reference + all 3L mutants; return aggregate statistics (no per-mutant rows)."""
    from .folding import FoldConfig, Folder, viennarna_version, abstract_shape  # import in worker

    cfg = FoldConfig(float(cond["temperature"]), bool(cond["circular"]), int(cond["dangles"]),
                     bool(cond["noLP"]), cond["param_set"])
    folder = Folder(cfg)
    seq = ref["_sequence"]
    L = len(seq)
    t0 = time.perf_counter()
    ref_s, ref_e = folder.fold(seq)
    ref_pt = M.pair_table(ref_s)
    ref_pairs = M.pair_set(ref_s)

    extras = cond.get("extras") or {}
    levels = list(extras.get("shapes") or [])
    use_ens = bool(extras.get("ensemble"))
    ref_shapes = {lv: abstract_shape(ref_s, lv) for lv in levels}
    shape_neutral = {lv: [] for lv in levels}
    ens_ref = None
    if use_ens:
        _, _, ref_fc = folder.fold(seq, return_fc=True)
        ens_ref = folder.ensemble_vs(ref_fc, ref_e, ref_s, seq)
    ed_mut, p_mut, infeas = [], [], []
    ham, bp, dmfe, neutral, site_paired, site_pos = [], [], [], [], [], []
    use_evo = bool(extras.get("evolvability"))
    mut_structs: set[str] = set()
    failed, failures = 0, []
    expected = 0
    for pos, rb, ab, mut in M.substitution_neighbors(seq):
        expected += 1
        try:
            if use_ens:
                s, e, fc = folder.fold(mut, return_fc=True)
                em = folder.ensemble_vs(fc, e, ref_s, mut)
            else:
                s, e = folder.fold(mut)
        except Exception as exc:  # noqa: BLE001 - counted explicitly
            failed += 1
            failures.append(f"{type(exc).__name__}: {exc}"[:200])
            continue
        for lv in levels:
            shape_neutral[lv].append(abstract_shape(s, lv) == ref_shapes[lv])
        if use_ens:
            ed_mut.append(em["ed"])
            p_mut.append(em["p"])
            infeas.append(em["infeasible"])
        ham.append(M.hamming(ref_s, s))
        bp.append(len(ref_pairs ^ M.pair_set(s)))
        dmfe.append(round(e - ref_e, 2))
        neutral.append(s == ref_s)
        site_paired.append(ref_pt[pos] >= 0)
        site_pos.append(pos)
        if use_evo and s != ref_s:
            mut_structs.add(s)
    elapsed = time.perf_counter() - t0

    ham = np.asarray(ham, float)
    bp = np.asarray(bp, float)
    dmfe = np.asarray(dmfe, float)
    neutral = np.asarray(neutral, bool)
    sp = np.asarray(site_paired, bool)
    hn, bn = ham / L, bp / L
    n = len(hn)

    def safe_spearman(a, b):
        if n < 3 or np.all(a == a[0]) or np.all(b == b[0]):
            return float("nan")
        return float(sstats.spearmanr(a, b).statistic)

    degeneracy = ""
    if check_degeneracy:
        dg = folder.mfe_degeneracy(seq)
        degeneracy = "undetermined" if dg is None else dg
    summary = {
        "reference_id": ref["reference_id"], "source_group": ref["source_group"], "length": L,
        "gc_fraction": round((seq.count("G") + seq.count("C")) / L, 6),
        "topology": "circular" if cfg.circular else "linear", "temperature_c": cfg.temperature,
        "dangles": cfg.dangles, "noLP": cfg.noLP, "param_set": cfg.param_set, "condition": cond["name"],
        "model_version": f"ViennaRNA {viennarna_version()}",
        "expected_count": expected, "successful_count": n, "failed_count": failed,
        "mean_hamming_norm": float(hn.mean()) if n else float("nan"),
        "median_hamming_norm": _q(hn, 0.5), "sd_hamming_norm": float(hn.std(ddof=1)) if n > 1 else float("nan"),
        "q05_hamming_norm": _q(hn, 0.05), "q25_hamming_norm": _q(hn, 0.25), "q75_hamming_norm": _q(hn, 0.75),
        "q95_hamming_norm": _q(hn, 0.95), "max_hamming_norm": float(hn.max()) if n else float("nan"),
        "skew_hamming_norm": float(sstats.skew(hn, bias=False)) if n > 2 and hn.std() > 0 else float("nan"),
        "neutrality": float(neutral.mean()) if n else float("nan"),
        "zero_hamming_fraction": float((ham == 0).mean()) if n else float("nan"),
        "zero_bp_fraction": float((bp == 0).mean()) if n else float("nan"),
        "mean_bp_norm": float(bn.mean()) if n else float("nan"), "median_bp_norm": _q(bn, 0.5),
        "q95_bp_norm": _q(bn, 0.95),
        "mean_delta_mfe": float(dmfe.mean()) if n else float("nan"), "median_delta_mfe": _q(dmfe, 0.5),
        "q05_delta_mfe": _q(dmfe, 0.05), "q95_delta_mfe": _q(dmfe, 0.95),
        "mean_abs_delta_mfe": float(np.abs(dmfe).mean()) if n else float("nan"),
        "frac_delta_mfe_negative": float((dmfe < 0).mean()) if n else float("nan"),
        "n_mut_paired_sites": int(sp.sum()), "n_mut_unpaired_sites": int((~sp).sum()),
        "neutrality_paired_sites": float(neutral[sp].mean()) if sp.any() else float("nan"),
        "neutrality_unpaired_sites": float(neutral[~sp].mean()) if (~sp).any() else float("nan"),
        "mean_hamming_norm_paired_sites": float(hn[sp].mean()) if sp.any() else float("nan"),
        "mean_hamming_norm_unpaired_sites": float(hn[~sp].mean()) if (~sp).any() else float("nan"),
        "spearman_hamming_bp": safe_spearman(hn, bn),
        "spearman_hamming_absdmfe": safe_spearman(hn, np.abs(dmfe)),
        "ref_mfe": ref_e, "ref_mfe_per_nt": round(ref_e / L, 6), "paired_fraction": M.paired_fraction(ref_s),
        "ref_n_pairs": len(ref_pairs), "ref_mfe_degeneracy": degeneracy, "ref_structure": ref_s,
        "sequence_sha256": ref["sequence_sha256"], "elapsed_s": round(elapsed, 4),
        "folds_per_s": round((expected + 1) / elapsed, 2) if elapsed > 0 else float("nan"),
    }
    # ---- Stage F extras (aggregates only) ----
    for lv in levels:
        summary[f"neutrality_shape{lv}"] = float(np.mean(shape_neutral[lv])) if n else float("nan")
        summary[f"ref_shape{lv}"] = ref_shapes[lv]
    if use_ens:
        edm = np.asarray(ed_mut, float)
        dED = edm - ens_ref["ed"]
        pm = np.asarray(p_mut, float)
        with np.errstate(divide="ignore"):
            lr = np.log10(pm) - np.log10(ens_ref["p"])
        feas = ~np.asarray(infeas, bool)
        summary.update({
            "ref_ensemble_defect": ens_ref["ed"], "ref_prob_mfe_structure": ens_ref["p"],
            "ref_ens_mean_bp_norm": ens_ref["mean_bp_distance"] / L,
            "mean_ed_mut": float(edm.mean()), "mean_delta_ed": float(dED.mean()),
            "median_delta_ed": float(np.median(dED)),
            "frac_ref_structure_infeasible": float((~feas).mean()),
            "median_log10_prob_ratio": float(np.median(lr)),
            "mean_log10_prob_ratio_feasible": float(lr[feas].mean()) if feas.any() else float("nan"),
            "spearman_hamming_delta_ed": safe_spearman(hn, dED),
        })
    if extras.get("env_delta") is not None:
        env, nwin = folder.env_robustness(seq, ref_s, ref_e, float(extras["env_delta"]))
        summary["env_robustness_window"] = env
        summary["env_n_structures_window"] = nwin
    if use_evo:
        summary["n_distinct_mut_structures"] = len(mut_structs)
        summary["evolvability_exact"] = len(mut_structs) / expected if expected else float("nan")
    if extras.get("conservation"):
        table = _load_conservation(extras["conservation"])
        cons = table.get(ref["reference_id"])
        if cons is None or cons["sequence_sha256"] != ref["sequence_sha256"]:
            raise ValueError(f"no matching conservation record for {ref['reference_id']}")
        pos_arr = np.asarray(site_pos, int)
        pos_sens = np.full(L, np.nan)
        for i in range(L):
            sel = pos_arr == i
            if sel.any():
                pos_sens[i] = hn[sel].mean()
        paired_pos = np.array([ref_pt[i] >= 0 for i in range(L)])
        summary.update(conservation_summary(pos_sens, paired_pos, ref_pairs, cons))
    hists = {k: _hist(v, HIST_BINS[k]) for k, v in (("hamming_norm", hn), ("bp_norm", bn), ("delta_mfe", dmfe))}
    return {"summary": summary, "histograms": hists, "failures": failures[:20],
            "effective_settings": {"temperature": cfg.temperature, "circular": cfg.circular}}


def _worker_init():
    os.environ["OMP_NUM_THREADS"] = "1"


def _task(args):
    ref, cond, check_deg, ckpt_path, chash = args
    out = run_unit(ref, cond, check_deg)
    out["summary"]["config_hash"] = chash
    out["checkpoint_meta"] = {"reference_id": ref["reference_id"], "sequence_sha256": ref["sequence_sha256"],
                              "config_hash": chash, "condition": cond, "pid": os.getpid()}
    atomic_write_text(ckpt_path, json.dumps(out, sort_keys=True))
    return ckpt_path


def checkpoint_path(root: Path, chash: str, ref: dict) -> Path:
    return root / "checkpoints" / chash / f"{ref['reference_id']}__{ref['sequence_sha256'][:12]}.json"


def plan_units(manifest: list[dict], conditions: list[dict], model_version: str, root: Path) -> list[tuple]:
    units = []
    for cond in conditions:
        chash = condition_hash(cond, model_version)
        for ref in manifest:
            if ref["source_group"] not in cond["groups"]:
                continue
            topo = "circular" if cond["circular"] else "linear"
            if topo not in ref["modeled_topologies"].split(";"):
                continue  # e.g. biological references are only modelled as linear
            if cond.get("id_prefixes") and not ref["reference_id"].startswith(tuple(cond["id_prefixes"])):
                continue
            units.append((ref, cond, chash, checkpoint_path(root, chash, ref)))
    units.sort(key=lambda u: (u[1]["name"], u[0]["source_group"], u[0]["reference_id"]))
    return units


def load_checkpoint(path: Path, ref: dict, chash: str) -> dict | None:
    if not path.exists():
        return None
    try:
        d = json.loads(path.read_text())
    except json.JSONDecodeError:
        return None  # partial file cannot exist with atomic writes, but be safe: recompute
    m = d.get("checkpoint_meta", {})
    if m.get("sequence_sha256") != ref["sequence_sha256"] or m.get("config_hash") != chash:
        return None
    return d


def execute(manifest, conditions, root: Path, stage: str, workers: int = 1, check_degeneracy_groups=(),
            log=print, max_units: int | None = None) -> dict:
    """Run all planned units (resuming from checkpoints), then assemble stage tables."""
    from .folding import viennarna_version
    mv = viennarna_version()
    units = plan_units(manifest, conditions, mv, root)
    todo, seen_paths = [], set()
    for u in units:  # conditions with identical configuration hashes share one checkpoint: compute once
        if u[3] not in seen_paths and load_checkpoint(u[3], u[0], u[2]) is None:
            todo.append(u)
        seen_paths.add(u[3])
    if max_units is not None:
        todo = todo[:max_units]
    log(f"[run:{stage}] {len(units)} units planned, {len(units) - len(todo)} already checkpointed, "
        f"{len(todo)} to compute with {workers} worker(s)")
    t0 = time.perf_counter()
    args = [(u[0], u[1], u[0]["source_group"] in check_degeneracy_groups, u[3], u[2]) for u in todo]
    if workers <= 1:
        for a in args:
            _task(a)
            log(f"  done {a[0]['reference_id']} {a[1]['name']}")
    else:
        ctx = mp.get_context("spawn")
        with ctx.Pool(workers, initializer=_worker_init) as pool:
            for p in pool.imap_unordered(_task, args):
                log(f"  done {Path(p).name}")
    wall = time.perf_counter() - t0
    self_ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    child_ru = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    complete = all(load_checkpoint(u[3], u[0], u[2]) is not None for u in units)
    tables = assemble(units, root, stage) if complete else None
    rec = {"stage": stage, "units_planned": len(units), "units_computed": len(todo), "workers": workers,
           "wall_s": round(wall, 3), "peak_rss_self_mb": round(self_ru / 1024, 1),
           "peak_rss_children_mb": round(child_ru / 1024, 1), "complete": complete,
           "python": sys.version.split()[0], "platform": platform.platform(), "time": time.strftime("%Y-%m-%dT%H:%M:%S")}
    logp = root / "logs" / f"{stage}_run.jsonl"
    logp.parent.mkdir(parents=True, exist_ok=True)
    with open(logp, "a") as fh:
        fh.write(json.dumps(rec) + "\n")
    rec["tables"] = tables
    return rec


def assemble(units, root: Path, stage: str) -> dict:
    """Assemble stage tables from checkpoints in deterministic order."""
    rows, hrows, frows = [], [], []
    for ref, cond, chash, path in units:
        d = load_checkpoint(path, ref, chash)
        # identical configuration hash = identical computation; label with this stage's condition name
        s = {**d["summary"], "condition": cond["name"]}
        rows.append(s)
        for metric, counts in d["histograms"].items():
            edges = HIST_BINS[metric]
            for i, c in enumerate(counts):
                hrows.append({"reference_id": s["reference_id"], "source_group": s["source_group"],
                              "condition": s["condition"], "config_hash": chash, "metric": metric,
                              "bin_left": edges[i], "bin_right": edges[i + 1], "count": c})
        for f in d.get("failures", []):
            frows.append({"reference_id": s["reference_id"], "condition": s["condition"], "error": f})
    tdir = root / "tables" / "runs"
    sp = tdir / f"{stage}_summary.csv"
    hp = tdir / f"{stage}_histograms.csv"
    extra = [f for f in EXTRA_FIELDS if any(f in r for r in rows)]
    unknown = sorted({k for r in rows for k in r} - set(SUMMARY_FIELDS) - set(EXTRA_FIELDS))
    if unknown:
        raise ValueError(f"unexpected summary fields: {unknown}")
    rows = [{**{f: "" for f in extra}, **r} for r in rows]
    write_csv_atomic(sp, rows, SUMMARY_FIELDS + extra)
    write_csv_atomic(hp, hrows, ["reference_id", "source_group", "condition", "config_hash", "metric",
                                 "bin_left", "bin_right", "count"])
    write_csv_atomic(root / "qc" / f"{stage}_fold_failures.csv", frows, ["reference_id", "condition", "error"])
    return {"summary": str(sp), "histograms": str(hp)}
