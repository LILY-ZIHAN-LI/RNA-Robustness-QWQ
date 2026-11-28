"""Per-position evolutionary conservation of a reference from its Rfam SEED alignment (Stage G, GA).

Conservation at an alignment column = 2 - H (bits), H = Shannon entropy of the weighted nucleotide
distribution over A/C/G/U of the *other* SEED sequences (the reference itself is excluded), with
Henikoff & Henikoff (1994) position-based sequence weights. Gaps and non-ACGU characters do not
contribute to the distribution. A reference position is usable only when the non-gap weight of its
column is >= min_nongap_weight_fraction. The Rfam SS_cons consensus base pairs are mapped onto the
reference (pairs with both columns occupied by reference residues).

This module only describes alignments; it never touches folding results.
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from .data import GAP_CHARS, normalize_sequence, sha256_text

NUC = "ACGU"
OPEN, CLOSE = "<([{", ">)]}"


def parse_stockholm(text: str) -> tuple[list[tuple[str, str]], str]:
    """Return ([(name, aligned_seq)], SS_cons) - interleaved blocks supported."""
    order, seqs, ss = [], {}, []
    for line in text.splitlines():
        if line.startswith("#=GC SS_cons"):
            ss.append(line.split(None, 2)[2].strip())
            continue
        if not line.strip() or line.startswith("#") or line.startswith("//"):
            continue
        parts = line.split()
        if len(parts) != 2:
            continue
        name, s = parts
        if name not in seqs:
            order.append(name)
            seqs[name] = []
        seqs[name].append(s)
    aln = [(n, "".join(seqs[n])) for n in order]
    ss_cons = "".join(ss)
    width = {len(a) for _, a in aln}
    if len(width) != 1 or (ss_cons and len(ss_cons) != width.pop()):
        raise ValueError("ragged Stockholm alignment")
    return aln, ss_cons


def consensus_pairs(ss_cons: str) -> list[tuple[int, int]]:
    """Column pairs from SS_cons using the bracket types <>, (), [], {} (pseudoknot letters ignored)."""
    stacks = {o: [] for o in OPEN}
    pairs = []
    for i, c in enumerate(ss_cons):
        if c in OPEN:
            stacks[c].append(i)
        elif c in CLOSE:
            o = OPEN[CLOSE.index(c)]
            if not stacks[o]:
                raise ValueError(f"unbalanced SS_cons at column {i}")
            pairs.append((stacks[o].pop(), i))
    if any(stacks.values()):
        raise ValueError("unbalanced SS_cons")
    return sorted(pairs)


def _canon(c: str) -> str | None:
    c = c.upper().replace("T", "U")
    return c if c in NUC else None


def henikoff_weights(aligned: list[str]) -> np.ndarray:
    """Position-based weights: w_s = sum_columns 1/(r_c * n_{c,x_s}), r_c = number of distinct
    residues (A/C/G/U) in column c, over columns where s has a residue; normalized to sum 1."""
    n = len(aligned)
    if n == 0:
        return np.zeros(0)
    w = np.zeros(n)
    for col in zip(*aligned):
        res = [_canon(x) for x in col]
        present = [r for r in res if r is not None]
        if not present:
            continue
        counts = {r: present.count(r) for r in set(present)}
        r_c = len(counts)
        for i, r in enumerate(res):
            if r is not None:
                w[i] += 1.0 / (r_c * counts[r])
    if w.sum() == 0:
        return np.full(n, 1.0 / n)
    return w / w.sum()


def column_conservation(col: list[str], w: np.ndarray) -> tuple[float, float]:
    """(2 - H in bits, non-gap weight fraction) for one column."""
    p = dict.fromkeys(NUC, 0.0)
    for c, wi in zip(col, w):
        r = _canon(c)
        if r is not None:
            p[r] += wi
    tot = sum(p.values())
    if tot <= 0:
        return float("nan"), 0.0
    h = -sum((v / tot) * math.log2(v / tot) for v in p.values() if v > 0)
    return 2.0 - h, tot / w.sum()


def reference_conservation(sto_text: str, seed_name: str, ref_sequence: str,
                           min_nongap_fraction: float = 0.5) -> dict:
    """Conservation vector aligned to the reference's ungapped positions."""
    aln, ss_cons = parse_stockholm(sto_text)
    names = [n for n, _ in aln]
    if seed_name not in names:
        raise KeyError(f"{seed_name} not in alignment")
    ref_aln = dict(aln)[seed_name]
    others = [a for n, a in aln if n != seed_name]
    ungapped = "".join(c for c in ref_aln if c not in GAP_CHARS)
    norm, _ = normalize_sequence(ungapped)
    if norm != ref_sequence:
        raise ValueError(f"{seed_name}: alignment row does not match the reference sequence")
    w = henikoff_weights(others)
    col_of_pos, cons, nongap = [], [], []
    for ci, c in enumerate(ref_aln):
        if c in GAP_CHARS:
            continue
        col_of_pos.append(ci)
        if len(others):
            v, f = column_conservation([o[ci] for o in others], w)
        else:
            v, f = float("nan"), 0.0
        cons.append(v if f >= min_nongap_fraction else None)
        nongap.append(round(f, 6))
    pos_of_col = {c: i for i, c in enumerate(col_of_pos)}
    cpairs = [(pos_of_col[a], pos_of_col[b]) for a, b in consensus_pairs(ss_cons) if a in pos_of_col and b in pos_of_col] \
        if ss_cons else []
    return {"seed_name": seed_name, "n_other_sequences": len(others), "length": len(norm),
            "sequence_sha256": sha256_text(norm),
            "conservation": [None if v is None or (isinstance(v, float) and math.isnan(v)) else round(v, 6) for v in cons],
            "nongap_weight_fraction": nongap, "consensus_pairs": [list(p) for p in cpairs]}


def build_conservation_table(manifest: list[dict], seed_dir: Path, min_nongap_fraction: float) -> dict:
    """{reference_id: reference_conservation(...)} for biological manifest entries."""
    out = {}
    for m in manifest:
        if m["source_group"] != "biological":
            continue
        acc, name = m["source_identifier"].split(" ")[0].split(":", 1)
        sto = (seed_dir / f"{acc}.seed.sto").read_text(encoding="utf-8")
        out[m["reference_id"]] = {"family": acc, **reference_conservation(sto, name, m["_sequence"], min_nongap_fraction)}
    return out
