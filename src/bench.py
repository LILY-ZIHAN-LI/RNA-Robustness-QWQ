"""Benchmark helpers: measure multi-process efficiency including worker start-up overhead."""
from __future__ import annotations

import multiprocessing as mp
import os
import resource
import time


def _chunk(args):
    seq, cond, n_folds, offset = args
    os.environ["OMP_NUM_THREADS"] = "1"
    from .folding import FoldConfig, Folder
    from . import metrics as M
    f = Folder(FoldConfig(cond["temperature"], cond["circular"], cond["dangles"], cond["noLP"], cond["param_set"]))
    muts = [x[3] for x in M.substitution_neighbors(seq)]
    for i in range(n_folds):
        f.fold(muts[(offset + i) % len(muts)])
    return n_folds


def parallel_efficiency(seq: str, cond: dict, n_folds: int, workers: int) -> dict:
    chunks = [(seq, cond, n_folds, k * n_folds) for k in range(workers)]
    t0 = time.perf_counter()
    for c in chunks:
        _chunk(c)
    serial = time.perf_counter() - t0
    t0 = time.perf_counter()
    with mp.get_context("spawn").Pool(workers) as pool:
        pool.map(_chunk, chunks)
    par = time.perf_counter() - t0
    return {"serial_s": serial, "parallel_s": par, "efficiency": serial / (workers * par),
            "peak_rss_children_mb": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024}
