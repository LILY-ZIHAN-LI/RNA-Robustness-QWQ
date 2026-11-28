"""Validation gate: unit tests + smoke end-to-end checks + stage QC reconciliation.

Writes results/qc/validation_report.md. Every check is PASS / FAIL / SKIP with the command
that produced it. A SKIP is never counted as a pass.
"""
from __future__ import annotations

import json
import re
import shutil
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd

from . import data as D
from . import experiment as E


def _pytest(repo: Path, out_xml: Path) -> dict:
    cmd = [sys.executable, "-m", "pytest", "-q", "-rs", f"--junitxml={out_xml}"]
    t0 = time.perf_counter()
    p = subprocess.run(cmd, cwd=repo, capture_output=True, text=True, env={**__import__("os").environ, "OMP_NUM_THREADS": "1"})
    dt = time.perf_counter() - t0
    root = ET.parse(out_xml).getroot()
    ts = root if root.tag == "testsuite" else root.find("testsuite")
    counts = {k: int(ts.get(k, 0)) for k in ("tests", "failures", "errors", "skipped")}
    skipped = [f"{tc.get('classname')}::{tc.get('name')}: {tc.find('skipped').get('message')}"
               for tc in ts.iter("testcase") if tc.find("skipped") is not None]
    return {"cmd": " ".join(cmd[1:]), "returncode": p.returncode, "elapsed_s": round(dt, 2), **counts,
            "passed": counts["tests"] - counts["failures"] - counts["errors"] - counts["skipped"],
            "skipped_list": skipped, "tail": p.stdout.strip().splitlines()[-3:]}


def run_validation(cfg: dict, args, repo: Path, root: Path) -> bool:
    from .cli import cmd_fetch, cmd_prepare, qc_stage, load_config, root_of, _manifest, dir_bytes
    checks: list[tuple[str, str, str, str]] = []  # (section, check, result, detail)

    def add(section, name, ok, detail="", skip=False):
        checks.append((section, name, "SKIP" if skip else ("PASS" if ok else "FAIL"), detail))

    qc_dir = repo / "results" / "qc"
    qc_dir.mkdir(parents=True, exist_ok=True)
    # 1. unit tests
    pt = _pytest(repo, qc_dir / "pytest_junit.xml")
    add("unit tests", "pytest", pt["returncode"] == 0 and pt["failures"] == 0 and pt["errors"] == 0,
        f"{pt['passed']} passed, {pt['failures']} failed, {pt['errors']} errors, {pt['skipped']} skipped in {pt['elapsed_s']} s")
    for s in pt["skipped_list"]:
        add("unit tests", "skipped test", False, s, skip=True)

    # 2. smoke end-to-end (Stage A)
    stage = cfg["stage"]
    cmd_fetch(cfg, args)
    cmd_prepare(cfg, args)
    man = _manifest(cfg)
    add("smoke", "manifest_loaded_hashes_verified", len(man) > 0, f"{len(man)} sequences")
    w = max(2, int(cfg.get("workers", 2)))
    roots = {"w1": root / "w1", f"w{w}": root / f"w{w}"}
    for r in roots.values():
        shutil.rmtree(r, ignore_errors=True)
    logf = lambda *_: None
    timings = {}
    t0 = time.perf_counter()
    part = E.execute(man, cfg["conditions"], roots["w1"], stage, workers=1,
                     check_degeneracy_groups=tuple(cfg.get("check_degeneracy_groups", [])), log=logf, max_units=1)
    add("smoke", "interrupted_run_marked_incomplete", not part["complete"], f"{part['units_computed']} unit computed")
    full = E.execute(man, cfg["conditions"], roots["w1"], stage, workers=1,
                     check_degeneracy_groups=tuple(cfg.get("check_degeneracy_groups", [])), log=logf)
    timings["w1"] = time.perf_counter() - t0
    add("smoke", "resume_completes_remaining_units", full["complete"] and full["units_computed"] == full["units_planned"] - 1,
        f"{full['units_computed']} of {full['units_planned']} computed on resume")
    t1 = pd.read_csv(full["tables"]["summary"])
    again = E.execute(man, cfg["conditions"], roots["w1"], stage, workers=1, log=logf,
                      check_degeneracy_groups=tuple(cfg.get("check_degeneracy_groups", [])))
    t1b = pd.read_csv(again["tables"]["summary"])
    add("smoke", "rerun_recomputes_nothing", again["units_computed"] == 0)
    add("smoke", "rerun_identical_and_no_duplicates", t1.equals(t1b) and not t1b.duplicated(["reference_id", "condition"]).any())
    t0 = time.perf_counter()
    mw = E.execute(man, cfg["conditions"], roots[f"w{w}"], stage, workers=w, log=logf,
                   check_degeneracy_groups=tuple(cfg.get("check_degeneracy_groups", [])))
    timings[f"w{w}"] = time.perf_counter() - t0
    tw = pd.read_csv(mw["tables"]["summary"])
    drop = ["elapsed_s", "folds_per_s"]
    try:
        pd.testing.assert_frame_equal(t1.drop(columns=drop), tw.drop(columns=drop), check_exact=False, rtol=1e-12)
        same = True
    except AssertionError as e:
        same = False
        add("smoke", "one_vs_multi_worker_detail", False, str(e)[:300])
    add("smoke", f"one_vs_{w}_workers_identical", same)
    for name, res, detail in qc_stage(t1, man, cfg["conditions"]):
        add("smoke", f"qc:{name}", res == "PASS", detail)
    h = pd.read_csv(full["tables"]["histograms"])
    tot = h[h.metric == "hamming_norm"].groupby(["reference_id", "condition"])["count"].sum().sort_index()
    exp = t1.set_index(["reference_id", "condition"])["successful_count"].sort_index()
    add("smoke", "histogram_totals_eq_successful_counts", bool((tot == exp).all()))
    expected_folds = sum(3 * m["length"] + 1 for c in cfg["conditions"] for m in man if m["source_group"] in c["groups"])
    add("smoke", "expected_aggregate_fold_count", int(t1.expected_count.sum() + len(t1)) == expected_folds,
        f"{int(t1.expected_count.sum() + len(t1))} folds (mutants + references) vs {expected_folds} expected")
    deg = t1.ref_mfe_degeneracy.astype(str).tolist()
    add("smoke", "mfe_degeneracy_recorded", all(d != "nan" for d in deg), f"values: {deg}")
    smoke_meta = {"wall_s_1worker_incl_resume": round(timings["w1"], 3), f"wall_s_{w}workers": round(timings[f"w{w}"], 3),
                  "peak_rss_children_mb": mw["peak_rss_children_mb"], "peak_rss_self_mb": mw["peak_rss_self_mb"],
                  "output_bytes": dir_bytes(root)}
    D.atomic_write_text(root / "logs" / "smoke_resources.json", json.dumps(smoke_meta, indent=2))

    # 3. stage QC for already-run stages (main / sensitivity / extension)
    for sc in (args.stage_configs or []):
        c2 = load_config(sc)
        r2 = root_of(c2)
        sp = r2 / "tables" / "runs" / f"{c2['stage']}_summary.csv"
        if not sp.exists():
            add(f"stage {c2['stage']}", "summary_present", False, f"{sp} missing (stage not run)", skip=True)
            continue
        m2 = _manifest(c2)
        for name, res, detail in qc_stage(pd.read_csv(sp), m2, c2["conditions"]):
            add(f"stage {c2['stage']}", name, res == "PASS", detail)
        errlog = r2 / "logs" / f"{c2['stage']}_stderr.log"
        if errlog.exists():
            n_err = len(re.findall(r"\[ERROR\]", errlog.read_text(errors="replace")))
            add(f"stage {c2['stage']}", "no_viennarna_error_lines_in_stderr", n_err == 0, f"{n_err} '[ERROR]' lines in {errlog.name}")
        else:
            add(f"stage {c2['stage']}", "stderr_log_scanned", False, f"{errlog.name} not found", skip=True)

    ok = all(c[2] != "FAIL" for c in checks)
    report = args.report_path or str(repo / "results" / "qc" / "validation_report.md")
    lines = ["# Validation report", "",
             f"Generated: {time.strftime('%Y-%m-%d %H:%M:%S')} by `python -m src.cli validate --config {cfg['_path']}"
             + (f" --stage-configs {' '.join(args.stage_configs)}" if args.stage_configs else "") + "`", "",
             f"**Overall: {'PASS' if ok else 'FAIL'}** "
             f"({sum(c[2]=='PASS' for c in checks)} pass, {sum(c[2]=='FAIL' for c in checks)} fail, "
             f"{sum(c[2]=='SKIP' for c in checks)} skip)", "",
             f"pytest command: `{pt['cmd']}` -> {pt['passed']} passed / {pt['tests']} collected, "
             f"{pt['skipped']} skipped, {pt['failures']} failed, {pt['errors']} errors ({pt['elapsed_s']} s).", "",
             f"Smoke resources (measured): `{json.dumps(smoke_meta)}`", "",
             "| Section | Check | Result | Detail |", "|---|---|---|---|"]
    lines += [f"| {a} | {b} | {c} | {d.replace('|', '/')} |" for a, b, c, d in checks]
    lines += ["", "## Known limitations of the validation", "",
              "- RNAfold CLI cross-check uses bioconda `viennarna=2.8.0` (same version as the Python module); "
              "it would be SKIPPED (not passed) if the CLI were unavailable.",
              "- Circular-rotation checks are run on synthetic fixtures only; degenerate optima are verified by "
              "re-evaluating the mapped structure, not by requiring identical dot-brackets.",
              "- ViennaRNA 2.8.0 `subopt` fails to backtrack in circular mode when the MFE is the open chain; "
              "the MFE-degeneracy diagnostic is then recorded as `undetermined` (diagnostic only).",
              "- Validation shows internal consistency of the computation; it cannot validate the biological "
              "accuracy of thermodynamic MFE predictions."]
    D.atomic_write_text(report, "\n".join(lines) + "\n")
    print(f"[validate] {'PASS' if ok else 'FAIL'} -> {report}")
    return ok
