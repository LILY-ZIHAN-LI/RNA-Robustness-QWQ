"""Stage G: conservation from Stockholm alignments, evolvability/conservation extras,
factorial expansion, variance decomposition and contrasts."""
import itertools
import json
import math

import numpy as np
import pytest
from scipy import stats as sstats

from src import conservation as C
from src import data as D
from src import experiment as E
from src import metrics as M
from src import stage_g as G
from src.cli import expand_conditions
from src.folding import FoldConfig, Folder

STO = """# STOCKHOLM 1.0
s1/1-10   GGGAAACCC-U
s2/1-10   GGGAAACCCAU
s3/1-10   GGCAAAGCCAU
s4/1-10   GGGAUACCC.U
#=GC SS_cons <<<...>>>..
//
"""


def test_parse_stockholm_and_consensus_pairs():
    aln, ss = C.parse_stockholm(STO)
    assert [n for n, _ in aln] == ["s1/1-10", "s2/1-10", "s3/1-10", "s4/1-10"]
    assert C.consensus_pairs(ss) == [(0, 8), (1, 7), (2, 6)]
    assert C.consensus_pairs("<(..)>[.]") == [(0, 5), (1, 4), (6, 8)]
    with pytest.raises(ValueError):
        C.consensus_pairs("<<..>")


def test_henikoff_weights_downweight_duplicates():
    w = C.henikoff_weights(["AAAA", "AAAA", "CCCC"])
    assert np.isclose(w.sum(), 1) and np.isclose(w[0], w[1]) and w[2] > w[0]
    assert np.allclose(C.henikoff_weights(["ACGU", "CGUA"]), [0.5, 0.5])


def test_column_conservation_limits():
    w = np.full(4, 0.25)
    assert np.isclose(C.column_conservation(list("AAAA"), w)[0], 2.0)
    assert np.isclose(C.column_conservation(list("ACGU"), w)[0], 0.0)
    v, f = C.column_conservation(list("AA--"), w)
    assert np.isclose(v, 2.0) and np.isclose(f, 0.5)
    assert C.column_conservation(list("T"), np.ones(1))[0] == 2.0  # T -> U


def test_reference_conservation_maps_ungapped_positions_and_excludes_self():
    rec = C.reference_conservation(STO, "s1/1-10", "GGGAAACCCU", min_nongap_fraction=0.5)
    assert rec["length"] == 10 and rec["n_other_sequences"] == 3
    # column 2 (0-based): G, C, G among others -> not fully conserved; column 0 all G -> 2 bits
    assert rec["conservation"][0] == 2.0 and rec["conservation"][2] < 2.0
    assert rec["consensus_pairs"] == [[0, 8], [1, 7], [2, 6]]
    with pytest.raises(ValueError):
        C.reference_conservation(STO, "s1/1-10", "GGGAAACCCA")
    # s4 has a gap at column 9: its consensus mapping skips it
    rec4 = C.reference_conservation(STO, "s4/1-10", "GGGAUACCCU")
    assert rec4["length"] == 10


def _ref(seq, rid="RF_X"):
    return {"reference_id": rid, "source_group": "biological", "length": len(seq),
            "sequence_sha256": D.sha256_text(seq), "modeled_topologies": "linear", "_sequence": seq}


BASE = {"name": "B", "temperature": 25.0, "circular": False, "dangles": 2, "noLP": False, "param_set": "turner2004",
        "groups": ["biological"]}


def test_conservation_and_evolvability_extras(tmp_path):
    seq = D.generate_synthetic_panel([45], 1, 3, "T")[0]["sequence"]
    rng = np.random.default_rng(1)
    cons = [None if i % 9 == 0 else float(rng.uniform(0, 2)) for i in range(len(seq))]
    table = {"RF_X": {"sequence_sha256": D.sha256_text(seq), "n_other_sequences": 12, "conservation": cons,
                      "consensus_pairs": [[0, 44], [1, 43]]}}
    p = tmp_path / "cons.json"
    p.write_text(json.dumps(table))
    cond = {**BASE, "extras": {"evolvability": True, "conservation": {"file": str(p), "sha256": D.sha256_file(p)}}}
    r = _ref(seq)
    a = E.run_unit(r, BASE)["summary"]
    b = E.run_unit(r, cond)["summary"]
    for k in E.SUMMARY_FIELDS:
        if k in ("elapsed_s", "folds_per_s", "config_hash"):
            continue
        va, vb = a[k], b[k]
        assert (isinstance(va, float) and math.isnan(va) and math.isnan(vb)) or va == vb, k
    # brute-force recomputation of the aggregates
    f = Folder(FoldConfig(25.0, False))
    rs, _ = f.fold(seq)
    L = len(seq)
    per = [[] for _ in range(L)]
    structs = set()
    for pos, _, _, m in M.substitution_neighbors(seq):
        s, _ = f.fold(m)
        per[pos].append(M.hamming(rs, s) / L)
        if s != rs:
            structs.add(s)
    sens = np.array([np.mean(v) for v in per])  # same arithmetic as run_unit (ties preserved)
    assert b["n_distinct_mut_structures"] == len(structs)
    assert np.isclose(b["evolvability_exact"], len(structs) / (3 * L))
    c = np.array([np.nan if v is None else v for v in cons])
    ok = ~np.isnan(c)
    assert b["cons_n_sites"] == ok.sum()
    assert np.isclose(b["cons_rho_all"], sstats.spearmanr(sens[ok], c[ok]).statistic)
    pt = M.pair_table(rs)
    paired = np.array([x >= 0 for x in pt])
    if (ok & paired).sum() >= 4:
        assert np.isclose(b["cons_rho_paired"], sstats.spearmanr(sens[ok & paired], c[ok & paired]).statistic)
    ps = M.pair_set(rs)
    cp = {(0, 44), (1, 43)}
    assert np.isclose(b["cons_ss_sensitivity"], len(cp & ps) / 2)
    # changed conservation file must be detected
    p.write_text(json.dumps({**table, "x": 1}))
    E._CONS_CACHE.clear()
    with pytest.raises(ValueError):
        E.run_unit(r, cond)


def test_factorial_expansion_and_id_prefix_filter():
    cfg = {"conditions": [], "factorial": {"name_prefix": "C", "param_set": ["turner2004", "turner1999"],
                                          "dangles": [0, 2], "noLP": [False, True], "temperature": [25.0, 37.0],
                                          "circular": False, "groups": ["synthetic"], "id_prefixes": ["SYN_"]}}
    expand_conditions(cfg)
    names = [c["name"] for c in cfg["conditions"]]
    assert len(names) == 16 and len(set(names)) == 16 and "C_turner1999_d0_lp1_T37" in names
    man = [{"reference_id": rid, "source_group": "synthetic", "modeled_topologies": "linear;circular",
            "sequence_sha256": "x" * 64} for rid in ("SYN_1", "SYG_1")]
    units = E.plan_units(man, cfg["conditions"], "v", __import__("pathlib").Path("/tmp/x"))
    assert {u[0]["reference_id"] for u in units} == {"SYN_1"}
    # the default cell has the same hash as a plain Stage B condition (checkpoint reuse)
    dflt = [c for c in cfg["conditions"] if c["name"] == "C_turner2004_d2_lp0_T25"][0]
    plain = {k: v for k, v in dflt.items() if k not in ("name", "id_prefixes")}
    assert E.condition_hash(dflt, "v") == E.condition_hash(plain, "v")


def _toy(n_ref=6, seed=0, ref_sd=1.0, effects=(0.5, 0.0, 0.2, 0.0), noise=0.0):
    rng = np.random.default_rng(seed)
    Y = np.zeros((n_ref, 3, 2, 2, 2))
    r = rng.normal(0, ref_sd, n_ref)
    for i, p, d, lp, t in itertools.product(range(n_ref), range(3), range(2), range(2), range(2)):
        Y[i, p, d, lp, t] = r[i] + effects[0] * p + effects[1] * d + effects[2] * lp + effects[3] * t
    return Y + rng.normal(0, noise, Y.shape)


def test_ss_decomposition_sums_to_one_and_recovers_structure():
    Y = _toy(noise=0.1)
    sh = G.ss_decomposition(Y)
    parts = ["reference"] + G.FACTORS + ["model_interactions", "reference_x_model"]
    assert np.isclose(sum(sh[k] for k in parts), 1.0)
    assert sh["dangles"] < 0.01 and sh["temperature"] < 0.01 and sh["param_set"] > 0.05
    # purely additive, noise-free: no interactions at all
    sh0 = G.ss_decomposition(_toy(noise=0.0))
    assert abs(sh0["model_interactions"]) < 1e-12 and abs(sh0["reference_x_model"]) < 1e-12
    assert np.isclose(sh0["model_total"], 1 - sh0["reference"])


def test_contrasts_recover_main_effects():
    Y = _toy(effects=(0.5, -0.3, 0.2, 0.1))
    levels = [["turner2004", "turner1999", "andronescu2007"], [0, 2], [False, True], [25.0, 37.0]]
    c = G.contrasts(Y, levels)
    assert np.allclose(c["C1_turner1999_minus_turner2004"], 0.5)
    assert np.allclose(c["C2_andronescu2007_minus_turner2004"], 1.0)
    assert np.allclose(c["C3_dangles0_minus_dangles2"], 0.3)
    assert np.allclose(c["C4_noLP_on_minus_off"], 0.2)
    assert np.allclose(c["C5_37C_minus_25C"], 0.1)


def test_shuffle_exclusion_keeps_seed_index(tmp_path):
    bio = tmp_path / "bio.fasta"
    seqs = {"RF_A_x": "GGGAAACCCUUUGGGAAACCCAGCU" * 2, "RF_B_y": "ACGUACGUAGCUAGCUAGGCAUCGA" * 2}
    D.write_fasta(bio, [(k, k, v) for k, v in seqs.items()])
    cfg = {"shuffle": {"name": "s_all", "k": 2, "seed": 7, "max_attempts": 100}}
    D.write_shuffled(cfg, tmp_path, bio)
    cfg2 = {"shuffle": {"name": "s_ex", "k": 2, "seed": 7, "max_attempts": 100}}
    D.write_shuffled(cfg2, tmp_path, bio, exclude_ids={"RF_A_x"})
    a = {r.id: r.sequence for r in D.parse_fasta(tmp_path / "s_all.fasta")}
    b = {r.id: r.sequence for r in D.parse_fasta(tmp_path / "s_ex.fasta")}
    assert set(b) == {"SHUF_B_y_k01", "SHUF_B_y_k02"}
    assert all(a[k] == v for k, v in b.items())  # same shuffles as without the exclusion
