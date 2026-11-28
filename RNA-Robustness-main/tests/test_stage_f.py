"""Stage F extras: shapes, ensemble metrics, environmental robustness."""
import math
import subprocess

import numpy as np
import pytest

from src import data as D
from src import experiment as E
from src.cli import rnafold_bin
from src.folding import FoldConfig, Folder

BASE = {"name": "T25_linear", "temperature": 25.0, "circular": False, "dangles": 2, "noLP": False,
        "param_set": "turner2004", "groups": ["synthetic"]}
EXTRAS = {**BASE, "name": "F", "extras": {"shapes": [1, 3, 5], "ensemble": True, "env_delta": 0.5}}


def ref(L=40, seed=11):
    p = D.generate_synthetic_panel([L], 1, seed, "T")[0]
    return {"reference_id": p["id"], "source_group": "synthetic", "length": L,
            "sequence_sha256": D.sha256_text(p["sequence"]), "modeled_topologies": "linear", "_sequence": p["sequence"]}


def test_hash_unchanged_without_extras():
    assert E.condition_hash(BASE, "v") == E.condition_hash({**BASE, "extras": {}}, "v")
    assert E.condition_hash(BASE, "v") != E.condition_hash(EXTRAS, "v")


@pytest.mark.parametrize("seed", [11, 12, 13])
def test_extras_do_not_change_base_metrics(seed):
    r = ref(seed=seed)
    a = E.run_unit(r, BASE)["summary"]
    b = E.run_unit(r, EXTRAS)["summary"]
    for k in E.SUMMARY_FIELDS:
        if k in ("elapsed_s", "folds_per_s", "condition", "config_hash"):
            continue
        va, vb = a.get(k), b.get(k)
        if isinstance(va, float) and math.isnan(va):
            assert math.isnan(vb)
        else:
            assert va == vb, k
    # shape-level neutrality can only be >= exact neutrality
    for lv in (1, 3, 5):
        assert b[f"neutrality_shape{lv}"] >= b["neutrality"] - 1e-12
    assert b["neutrality_shape5"] >= b["neutrality_shape3"] - 1e-12 >= b["neutrality_shape1"] - 2e-12
    assert 0 <= b["ref_ensemble_defect"] <= 1 and 0 < b["ref_prob_mfe_structure"] <= 1
    assert 0 <= b["frac_ref_structure_infeasible"] <= 1
    assert b["env_robustness_window"] >= 0 and b["env_n_structures_window"] >= 1


def test_env_robustness_zero_when_only_mfe_in_window():
    f = Folder(FoldConfig(25.0, False))
    seq = "GGGGGGCGCAAAAGCGCCCCCC"
    s, e = f.fold(seq)
    env, n = f.env_robustness(seq, s, e, 0.0)
    assert env == 0.0 and n >= 1


@pytest.mark.skipif(rnafold_bin() is None, reason="RNAsubopt CLI not available: cross-check SKIPPED")
@pytest.mark.parametrize("seed", [21, 22, 23])
def test_env_robustness_matches_rnasubopt_cli(seed):
    r = ref(L=60, seed=seed)
    seq = r["_sequence"]
    f = Folder(FoldConfig(25.0, False))
    s, e = f.fold(seq)
    env, n = f.env_robustness(seq, s, e, 0.5)
    exe = rnafold_bin().replace("RNAfold", "RNAsubopt")
    out = subprocess.run([exe, "-T25", "-d2", "-e", "0.5", "--sorted"], input=seq + "\n",
                         capture_output=True, text=True, check=True).stdout.splitlines()[1:]
    rows = [(l.split()[0], float(l.split()[1])) for l in out if l.strip()]
    kT = 0.0019872 * (25 + 273.15)
    e0 = min(x[1] for x in rows)
    w = np.array([math.exp(-(x[1] - e0) / kT) for x in rows])
    d = np.array([sum(a != b for a, b in zip(x[0], s)) / len(seq) for x in rows])
    assert len(rows) == n
    assert abs((w * d).sum() / w.sum() - env) < 2e-3  # CLI prints energies to 0.01 kcal/mol


def test_noncanonical_reference_pair_is_infeasible_with_zero_probability():
    from src.folding import structure_feasible
    f = Folder(FoldConfig(25.0, False))
    seq, mut = "GGGGAAAACCCC", "AGGGAAAACCCC"  # pair (1,12) becomes A-C
    s, e = f.fold(seq)
    assert s == "((((....))))"
    assert structure_feasible(seq, s) and not structure_feasible(mut, s)
    s2, e2, fc = f.fold(mut, return_fc=True)
    em = f.ensemble_vs(fc, e2, s, mut)
    assert em["infeasible"] and em["p"] == 0.0 and 0 <= em["ed"] <= 1
    s3, e3, fc3 = f.fold(seq, return_fc=True)
    assert not f.ensemble_vs(fc3, e3, s, seq)["infeasible"]
