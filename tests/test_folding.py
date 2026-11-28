import math
import random
import subprocess

import pytest
import RNA

from src import metrics as M
from src.folding import FoldConfig, Folder, FoldingError, effective_settings, fold, model_provenance
from src.cli import rnafold_bin

SEQS = ["GGGAAAUCCCGCGCAAAGCGCAUUU", "ACGUACGUAGCUAGCUAGGCUAGCUAGCGAUCGAUCG",
        "GCGCUUCGGCGCAAAAGGGCCCUUUUGGGCCCAAAAA", "AUGCUAGCUAGGAUCGAUCGGAUCCGAUCGAUGCAUGC"]


def rnd(L, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGU") for _ in range(L))


@pytest.mark.parametrize("circ", [False, True])
@pytest.mark.parametrize("seq", SEQS)
def test_fold_legal(seq, circ):
    s, e = fold(seq, FoldConfig(25.0, circ))
    assert isinstance(e, float) and math.isfinite(e)
    assert len(s) == len(seq)
    M.validate_dot_bracket(s)


def test_reproducible():
    cfg = FoldConfig(25.0, True)
    a = [fold(s, cfg) for s in SEQS]
    b = [Folder(cfg).fold(s) for s in SEQS]
    assert a == b


@pytest.mark.parametrize("T,circ", [(25.0, False), (25.0, True), (37.0, False), (37.0, True), (55.0, True)])
def test_effective_settings_read_back(T, circ):
    f = Folder(FoldConfig(T, circ))
    fc = RNA.fold_compound(SEQS[0], f.md)
    eff = effective_settings(fc)
    assert eff["temperature"] == T and eff["circular"] == circ and eff["dangles"] == 2 and eff["noLP"] is False
    prov = model_provenance(FoldConfig(T, circ))
    assert prov["effective"]["temperature"] == T and prov["effective"]["circular"] == circ


def test_not_default_settings():
    # sanity: 25 C energies must differ from the 37 C default for a stable hairpin
    s = "GGGGCGCAAAAGCGCCCCC"
    assert fold(s, FoldConfig(25.0, False))[1] < fold(s, FoldConfig(37.0, False))[1]


def test_invalid_param_set_rejected():
    with pytest.raises(FoldingError):
        Folder(FoldConfig(25.0, False, param_set="nonexistent"))


def _rnafold_cli(seqs, T, circ):
    exe = rnafold_bin()
    fasta = "".join(f">s{i}\n{s}\n" for i, s in enumerate(seqs))
    cmd = [exe, "--noPS", f"-T{T}", "-d2"] + (["--circ"] if circ else [])
    out = subprocess.run(cmd, input=fasta, capture_output=True, text=True, check=True).stdout.splitlines()
    res = []
    for i in range(len(seqs)):
        line = out[3 * i + 2]
        struct, energy = line.split(" ", 1)
        res.append((struct, float(energy.strip().strip("()"))))
    return res


@pytest.mark.skipif(rnafold_bin() is None, reason="RNAfold CLI not available: cross-check SKIPPED (not passed)")
@pytest.mark.parametrize("T,circ", [(25.0, False), (25.0, True), (37.0, False), (37.0, True)])
def test_cross_check_rnafold_cli(T, circ):
    seqs = SEQS + [rnd(L, k) for k, L in enumerate([60, 80, 120, 150])]
    cli = _rnafold_cli(seqs, T, circ)
    cfg = FoldConfig(T, circ)
    for s, (cs, ce) in zip(seqs, cli):
        ps, pe = fold(s, cfg)
        assert abs(pe - ce) <= 0.01
        assert ps == cs


@pytest.mark.parametrize("seed", range(6))
def test_circular_rotation_invariance(seed):
    """Rotate sequence, fold circular, map pairs back modulo L. Energies must agree; structures
    may only differ when the MFE is degenerate (checked by evaluating the mapped structure)."""
    seq = rnd(70 + 10 * seed, 100 + seed)
    L = len(seq)
    f = Folder(FoldConfig(25.0, True))
    s0, e0 = f.fold(seq)
    for k in (1, L // 3, L // 2, L - 1):
        sk, ek = f.fold(M.rotate(seq, k))
        assert abs(ek - e0) <= 0.01
        mapped = M.unrotate_pairs(M.pair_set(sk), k, L)
        if mapped != M.pair_set(s0):
            # tie: mapped structure must be an alternative optimum on the original sequence
            db = ["."] * L
            for i, j in mapped:
                db[i], db[j] = "(", ")"
            assert abs(f.eval_structure(seq, "".join(db)) - e0) <= 0.01
            assert f.mfe_degeneracy(seq) >= 2


def test_degeneracy_circular_open_chain_is_undetermined_not_wrong():
    # ViennaRNA 2.8.0: circular subopt backtracking fails when MFE is the open chain;
    # wrapper must report None (undetermined) rather than a wrong count.
    f = Folder(FoldConfig(25.0, True))
    s, e = f.fold("UUGCACCAAUGACUUUCC")
    assert s == "." * 18 and e > 0
    assert f.mfe_degeneracy("UUGCACCAAUGACUUUCC") in (None, 1)


def test_mfe_degeneracy_counts():
    f = Folder(FoldConfig(25.0, False))
    assert f.mfe_degeneracy("AAAAAAAAAA") == 1  # only the open chain
    assert f.mfe_degeneracy(SEQS[0]) >= 1
