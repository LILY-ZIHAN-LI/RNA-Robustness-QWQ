"""Structure metrics and single-substitution enumeration (pure Python, no ViennaRNA).

Definitions (L = sequence length):
* Hamming distance d_H(S,T): number of positions where the dot-bracket strings differ.
  Normalized: d_H/L in [0, 1].
* Base-pair distance d_BP(S,T) = |P(S) symmetric-difference P(T)|, P = set of (i,j) pairs.
  Normalized: d_BP/L. Since |P(S)| <= L/2, d_BP <= |P(S)|+|P(T)| <= L, so d_BP/L in [0,1].
* Structural neutrality: indicator S == T (identical dot-bracket strings).
Coordinates are 0-based internally; reported positions (aggregate only) are 1-based.
"""
from __future__ import annotations

from typing import Iterator

NUCLEOTIDES = "ACGU"
DOT_BRACKET_CHARS = frozenset("().")


class StructureError(ValueError):
    pass


def validate_dot_bracket(s: str) -> None:
    bad = set(s) - DOT_BRACKET_CHARS
    if bad:
        raise StructureError(f"invalid dot-bracket characters: {''.join(sorted(bad))}")
    depth = 0
    for i, c in enumerate(s):
        if c == "(":
            depth += 1
        elif c == ")":
            depth -= 1
            if depth < 0:
                raise StructureError(f"unbalanced ')' at position {i}")
    if depth != 0:
        raise StructureError(f"{depth} unclosed '('")


def pair_set(s: str) -> frozenset[tuple[int, int]]:
    """Set of 0-based (i, j), i < j, base pairs. Raises StructureError if unbalanced."""
    validate_dot_bracket(s)
    stack, pairs = [], []
    for j, c in enumerate(s):
        if c == "(":
            stack.append(j)
        elif c == ")":
            pairs.append((stack.pop(), j))
    return frozenset(pairs)


def pair_table(s: str) -> list[int]:
    """pt[i] = partner index of i or -1."""
    pt = [-1] * len(s)
    for i, j in pair_set(s):
        pt[i] = j
        pt[j] = i
    return pt


def hamming(s: str, t: str) -> int:
    if len(s) != len(t):
        raise StructureError("Hamming distance requires equal lengths")
    return sum(1 for a, b in zip(s, t) if a != b)


def bp_distance(s: str, t: str) -> int:
    if len(s) != len(t):
        raise StructureError("base-pair distance requires equal lengths")
    return len(pair_set(s) ^ pair_set(t))


def paired_fraction(s: str) -> float:
    return (len(s) - s.count(".")) / len(s)


def substitution_neighbors(seq: str) -> Iterator[tuple[int, str, str, str]]:
    """Yield all 3L single-nucleotide substitutions in a stable order:
    position ascending (0-based), alternative base in ACGU order skipping the reference.

    Yields (pos0, ref_base, alt_base, mutant_sequence)."""
    for i, ref in enumerate(seq):
        if ref not in NUCLEOTIDES:
            raise ValueError(f"non-ACGU symbol {ref!r} at {i}")
        for alt in NUCLEOTIDES:
            if alt != ref:
                yield i, ref, alt, seq[:i] + alt + seq[i + 1:]


# --- circular rotation helpers (used for coordinate checks) -------------------

def rotate(seq: str, k: int) -> str:
    """Left rotation by k: rotated[i] = seq[(i + k) % L]."""
    k %= len(seq)
    return seq[k:] + seq[:k]


def unrotate_pairs(pairs: frozenset[tuple[int, int]], k: int, L: int) -> frozenset[tuple[int, int]]:
    """Map pairs of a sequence left-rotated by k back to original coordinates."""
    out = set()
    for i, j in pairs:
        a, b = (i + k) % L, (j + k) % L
        out.add((min(a, b), max(a, b)))
    return frozenset(out)
