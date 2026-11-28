"""End-to-end checks of the experiment pipeline on tiny synthetic fixtures."""
import numpy as np
import pandas as pd
import pytest

from src import data as D
from src import experiment as E
from src import metrics as M
from src.cli import qc_stage
from src.folding import FoldConfig, Folder

CONDS = [{"name": "T25_linear", "temperature": 25.0, "circular": False, "dangles": 2, "noLP": False,
          "param_set": "turner2004", "groups": ["synthetic"]},
         {"name": "T25_circular", "temperature": 25.0, "circular": True, "dangles": 2, "noLP": False,
          "param_set": "turner2004", "groups": ["synthetic"]}]


def manifest(seed=5, lengths=(18, 24, 30)):
    out = []
    for p in D.generate_synthetic_panel(list(lengths), 1, seed, "T"):
        out.append({"reference_id": p["id"], "source_group": "synthetic", "length": p["length"],
                    "sequence_sha256": D.sha256_text(p["sequence"]), "modeled_topologies": "linear;circular",
                    "_sequence": p["sequence"]})
    return out


def test_run_unit_matches_bruteforce():
    ref = manifest()[1]
    res = E.run_unit(ref, CONDS[0])["summary"]
    L = ref["length"]
    f = Folder(FoldConfig(25.0, False))
    rs, re_ = f.fold(ref["_sequence"])
    ham, neu, dm = [], [], []
    for *_, m in M.substitution_neighbors(ref["_sequence"]):
        s, e = f.fold(m)
        ham.append(M.hamming(rs, s) / L)
        neu.append(s == rs)
        dm.append(round(e - re_, 2))
    assert res["expected_count"] == res["successful_count"] == 3 * L and res["failed_count"] == 0
    assert np.isclose(res["mean_hamming_norm"], np.mean(ham))
    assert np.isclose(res["neutrality"], np.mean(neu))
    assert np.isclose(res["neutrality"], res["zero_hamming_fraction"])
    assert np.isclose(res["mean_delta_mfe"], np.mean(dm))
    assert res["ref_structure"] == rs


def _run(root, workers, max_units=None):
    return E.execute(manifest(), CONDS, root, "t", workers=workers, check_degeneracy_groups=("synthetic",),
                     log=lambda *_: None, max_units=max_units)


def _table(root):
    return pd.read_csv(root / "tables" / "runs" / "t_summary.csv").drop(columns=["elapsed_s", "folds_per_s"])


def test_resume_and_workers_identical(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    r1 = _run(a, 1, max_units=2)          # interrupted run
    assert not r1["complete"]
    r2 = _run(a, 1)                       # resume
    assert r2["complete"] and r2["units_computed"] == 4
    t_a = _table(a)
    r3 = _run(a, 1)                       # full rerun -> nothing recomputed, identical table
    assert r3["units_computed"] == 0
    pd.testing.assert_frame_equal(_table(a), t_a)
    _run(b, 2)                            # multi-worker
    pd.testing.assert_frame_equal(_table(b), t_a, check_exact=False, rtol=1e-12)
    assert not t_a.duplicated(["reference_id", "condition"]).any()
    assert len(t_a) == 6
    problems = qc_stage(pd.read_csv(a / "tables" / "runs" / "t_summary.csv"), manifest(), CONDS)
    assert all(p[1] == "PASS" for p in problems), problems
    h = pd.read_csv(a / "tables" / "runs" / "t_histograms.csv")
    tot = h[h.metric == "hamming_norm"].groupby(["reference_id", "condition"])["count"].sum()
    exp = t_a.set_index(["reference_id", "condition"])["successful_count"]
    assert (tot.sort_index() == exp.sort_index()).all()


def test_checkpoint_invalidated_by_config_change(tmp_path):
    _run(tmp_path, 1)
    changed = [dict(c, temperature=37.0) for c in CONDS]
    plan = E.plan_units(manifest(), changed, "x", tmp_path)
    assert all(E.load_checkpoint(u[3], u[0], u[2]) is None for u in plan)
