import random

import pytest
import RNA

from src import metrics as M


@pytest.mark.parametrize("seq", ["A", "ACGU", "GGGAAAUCC", "UUUUUUUUUUUUUUUUUUUU"])
def test_neighbors_exactly_3L_unique(seq):
    nb = list(M.substitution_neighbors(seq))
    assert len(nb) == 3 * len(seq)
    muts = [m for *_, m in nb]
    assert len(set(muts)) == len(muts)
    assert seq not in muts
    for pos, ref, alt, mut in nb:
        assert seq[pos] == ref and mut[pos] == alt and ref != alt
        assert sum(a != b for a, b in zip(seq, mut)) == 1
        assert mut[:pos] == seq[:pos] and mut[pos + 1:] == seq[pos + 1:]


def test_neighbors_stable_order():
    nb = [(p, a) for p, _, a, _ in M.substitution_neighbors("AC")]
    assert nb == [(0, "C"), (0, "G"), (0, "U"), (1, "A"), (1, "G"), (1, "U")]
    assert list(M.substitution_neighbors("GAU")) == list(M.substitution_neighbors("GAU"))


def test_neighbors_reject_non_acgu():
    with pytest.raises(ValueError):
        list(M.substitution_neighbors("ACN"))


def test_known_example():
    assert M.hamming("((..))", "......") == 4
    assert M.bp_distance("((..))", "......") == 2
    assert RNA.bp_distance("((..))", "......") == 2


def test_hamming_identity_symmetry():
    s, t = "((..)).", "(....)."
    assert M.hamming(s, s) == 0
    assert M.hamming(s, t) == M.hamming(t, s) == 2


def test_pair_set_extraction():
    assert M.pair_set("((..)).()") == frozenset({(0, 5), (1, 4), (7, 8)})
    assert M.pair_set("....") == frozenset()
    assert M.pair_table("(.)") == [2, -1, 0]


@pytest.mark.parametrize("bad", ["((.)", "())(", ")(", "(.x)", "(()"])
def test_unbalanced_fail(bad):
    with pytest.raises(M.StructureError):
        M.pair_set(bad)


def _random_structures(n, L, seed):
    rng = random.Random(seed)
    out = []
    for _ in range(n):
        seq = "".join(rng.choice("ACGU") for _ in range(L))
        out.append(RNA.fold(seq)[0])
    return out


def test_bp_distance_matches_viennarna_on_fixtures():
    structs = _random_structures(30, 60, seed=3) + ["." * 60, "(" * 30 + ")" * 30]
    for a in structs:
        for b in structs[:8]:
            assert M.bp_distance(a, b) == RNA.bp_distance(a, b)
            assert M.hamming(a, b) == RNA.hamming_distance(a, b)


def test_bp_norm_range():
    L = 20
    a, b = "(" * 10 + ")" * 10, "." * 20
    assert 0 <= M.bp_distance(a, b) / L <= 1
    # maximal: disjoint full pairings -> |P|+|Q| = L
    c = "()" * 10
    assert M.bp_distance(a, c) == 20 and M.bp_distance(a, c) / L == 1.0


def test_rotation_helpers():
    s = "ABCDEFG"
    assert M.rotate(s, 2) == "CDEFGAB"
    assert M.rotate(M.rotate(s, 3), 4) == s
    # pair between rotated positions 0 and 4 corresponds to original 2 and 6
    assert M.unrotate_pairs(frozenset({(0, 4)}), 2, 7) == frozenset({(2, 6)})
    assert M.unrotate_pairs(frozenset({(3, 6)}), 2, 7) == frozenset({(1, 5)})  # (5, 8 mod 7) sorted


def test_bp_distance_lower_bound_half_hamming():
    """d_BP >= d_H / 2 for any two structures of equal length (used in Fig. 5A)."""
    structs = _random_structures(25, 50, seed=9) + ["." * 50, "(" * 25 + ")" * 25, "()" * 25]
    for a in structs:
        for b in structs:
            assert 2 * M.bp_distance(a, b) >= M.hamming(a, b)
    # partner shift: position 1 keeps "(" (no Hamming contribution) but its partner moves 3 -> 2
    assert M.hamming("((.))()", "(().)()") == 2 and M.bp_distance("((.))()", "(().)()") == 2
