"""Single ViennaRNA folding wrapper used by every experiment.

All model settings are explicit; nothing relies on ViennaRNA defaults (37 C, linear).
After building the fold compound we read back the model details actually in effect and
refuse to fold if they differ from the request (no silent fallback).
"""
from __future__ import annotations

import math
import os
from dataclasses import dataclass, asdict

os.environ.setdefault("OMP_NUM_THREADS", "1")

import RNA  # noqa: E402

from .metrics import validate_dot_bracket  # noqa: E402

PARAM_LOADERS = {
    "turner2004": "params_load_RNA_Turner2004",
    "turner1999": "params_load_RNA_Turner1999",
    "andronescu2007": "params_load_RNA_Andronescu2007",
}

_LOADED_PARAM_SET: str | None = None


@dataclass(frozen=True)
class FoldConfig:
    temperature: float
    circular: bool
    dangles: int = 2
    noLP: bool = False
    param_set: str = "turner2004"

    def label(self) -> str:
        topo = "circ" if self.circular else "lin"
        return f"T{self.temperature:g}_{topo}_d{self.dangles}{'_noLP' if self.noLP else ''}_{self.param_set}"

    def as_dict(self) -> dict:
        return asdict(self)


class FoldingError(RuntimeError):
    pass


def viennarna_version() -> str:
    return RNA.__version__


def ensure_params(param_set: str) -> None:
    """Load an energy parameter set explicitly (process-global in ViennaRNA)."""
    global _LOADED_PARAM_SET
    if _LOADED_PARAM_SET == param_set:
        return
    if param_set not in PARAM_LOADERS:
        raise FoldingError(f"unknown param_set {param_set!r}")
    ok = getattr(RNA, PARAM_LOADERS[param_set])()
    if not ok:
        raise FoldingError(f"failed to load parameter set {param_set}")
    _LOADED_PARAM_SET = param_set


def make_model(cfg: FoldConfig) -> "RNA.md":
    ensure_params(cfg.param_set)
    md = RNA.md()
    md.temperature = float(cfg.temperature)
    md.circ = int(bool(cfg.circular))
    md.dangles = int(cfg.dangles)
    md.noLP = int(bool(cfg.noLP))
    return md


def effective_settings(fc) -> dict:
    m = fc.params.model_details
    return {"temperature": float(m.temperature), "circular": bool(m.circ), "dangles": int(m.dangles),
            "noLP": bool(m.noLP)}


def check_settings(fc, cfg: FoldConfig) -> None:
    eff = effective_settings(fc)
    want = {"temperature": float(cfg.temperature), "circular": bool(cfg.circular), "dangles": int(cfg.dangles),
            "noLP": bool(cfg.noLP)}
    if abs(eff["temperature"] - want["temperature"]) > 1e-9 or any(eff[k] != want[k] for k in ("circular", "dangles", "noLP")):
        raise FoldingError(f"effective model settings {eff} differ from requested {want}")


class Folder:
    """Reusable folder for one condition. Builds the model once; checks settings on first fold."""

    def __init__(self, cfg: FoldConfig):
        self.cfg = cfg
        self.md = make_model(cfg)
        self._checked = False

    def fold(self, seq: str, return_fc: bool = False):
        ensure_params(self.cfg.param_set)
        fc = RNA.fold_compound(seq, self.md)
        if not self._checked:
            check_settings(fc, self.cfg)
            self._checked = True
        structure, mfe = fc.mfe()
        validate_fold(seq, structure, mfe)
        # energy self-consistency: re-evaluate the returned structure (guards against
        # silent backtracking errors); tolerance 0.01 kcal/mol
        ev = fc.eval_structure(structure)
        if abs(ev - mfe) > 0.01:
            raise FoldingError(f"eval_structure {ev:.2f} != mfe {mfe:.2f}")
        if return_fc:
            return structure, round(float(mfe), 2), fc
        return structure, round(float(mfe), 2)

    @staticmethod
    def ensemble_vs(fc, mfe: float, target: str, seq: str) -> dict:
        """Partition-function metrics of `fc`'s ensemble relative to a target structure.

        ED = normalized ensemble defect of target (RNA ensemble_defect); p = Boltzmann
        probability of target; infeasible = target contains a non-canonical pair for `seq`.
        NOTE: ViennaRNA's eval_structure/pr_structure silently assign a finite energy to
        non-canonical pairs, although such structures are excluded from the partition function;
        feasibility is therefore checked explicitly and p := 0 for infeasible targets."""
        fc.exp_params_rescale(mfe)
        fc.pf()
        ed = float(fc.ensemble_defect(target))
        infeasible = not structure_feasible(seq, target)
        p = 0.0 if infeasible else float(fc.pr_structure(target))
        if not (0.0 <= ed <= 1.0 + 1e-9):
            raise FoldingError(f"ensemble defect out of range: {ed}")
        return {"ed": ed, "p": p, "infeasible": infeasible, "mean_bp_distance": float(fc.mean_bp_distance())}

    def env_robustness(self, seq: str, mfe_structure: str, mfe: float, delta_kcal: float) -> tuple[float, int]:
        """Environmental robustness as defined by Sanjuan et al. (2006): Boltzmann-weighted mean
        Hamming distance (divided by L) between the MFE structure and all structures within
        delta_kcal of the MFE, weights normalized within the window. Linear folding only (the
        circular subopt backtracking issue in ViennaRNA 2.8.0 is avoided)."""
        if self.cfg.circular:
            raise FoldingError("env_robustness is only defined here for linear folding")
        md = make_model(self.cfg)
        md.uniq_ML = 1
        fc = RNA.fold_compound(seq, md)
        s0, e0 = fc.mfe()
        if s0 != mfe_structure:
            raise FoldingError("MFE structure mismatch in env_robustness")
        sols, err = _capture_c_stderr(lambda: fc.subopt(int(round(delta_kcal * 100)), sorted=1))
        if "ERROR" in err:
            raise FoldingError(f"subopt error: {err.strip()[:200]}")
        kT = 0.0019872 * (self.cfg.temperature + 273.15)  # kcal/mol (gas constant R * T)
        L = len(seq)
        w = [math.exp(-(x.energy - e0) / kT) for x in sols]
        d = [sum(1 for a, b in zip(x.structure, s0) if a != b) / L for x in sols]
        Z = sum(w)
        return sum(wi * di for wi, di in zip(w, d)) / Z, len(sols)


    def mfe_degeneracy(self, seq: str, max_structures: int = 1000) -> int | None:
        """Number of distinct structures with energy equal to the MFE (subopt, delta = 0).

        ViennaRNA energies are integers in dcal/mol, so ties are exact. Every structure that
        subopt returns is re-evaluated with eval_structure; if subopt's energies are
        inconsistent with the MFE (observed in ViennaRNA 2.8.0 for circular sequences whose
        MFE is the open chain: "Error while backtracking!"), None is returned
        (= undetermined) instead of a possibly wrong count."""
        md = make_model(self.cfg)
        md.uniq_ML = 1
        fc = RNA.fold_compound(seq, md)
        s_mfe, e_mfe = fc.mfe()
        sols, err = _capture_c_stderr(lambda: fc.subopt(0, sorted=1))
        if "ERROR" in err:
            return None
        structs = {x.structure for x in sols}
        for x in sols:
            if abs(fc.eval_structure(x.structure) - e_mfe) > 0.01 or abs(x.energy - e_mfe) > 0.01:
                return None
        if s_mfe not in structs:
            return None
        return min(len(structs), max_structures)

    def eval_structure(self, seq: str, structure: str) -> float:
        fc = RNA.fold_compound(seq, self.md)
        return round(float(fc.eval_structure(structure)), 2)


def _capture_c_stderr(fn):
    """Run fn while capturing C-level writes to file descriptor 2."""
    import tempfile
    import sys
    sys.stderr.flush()
    with tempfile.TemporaryFile(mode="w+b") as tf:
        saved = os.dup(2)
        os.dup2(tf.fileno(), 2)
        try:
            res = fn()
        finally:
            os.dup2(saved, 2)
            os.close(saved)
        tf.seek(0)
        return res, tf.read().decode(errors="replace")


def fold(seq: str, cfg: FoldConfig) -> tuple[str, float]:
    return Folder(cfg).fold(seq)


def validate_fold(seq: str, structure: str, mfe: float) -> None:
    if not isinstance(mfe, float) or not math.isfinite(mfe):
        raise FoldingError(f"non-finite MFE {mfe!r}")
    if len(structure) != len(seq):
        raise FoldingError(f"structure length {len(structure)} != sequence length {len(seq)}")
    validate_dot_bracket(structure)


def model_provenance(cfg: FoldConfig) -> dict:
    """Machine-readable record of the model actually used."""
    f = Folder(cfg)
    fc = RNA.fold_compound("GGGGAAAACCCC", f.md)
    return {"viennarna_version": viennarna_version(), "requested": cfg.as_dict(),
            "effective": effective_settings(fc),
            "param_set_loader": f"RNA.{PARAM_LOADERS[cfg.param_set]}()"}


def abstract_shape(structure: str, level: int) -> str:
    return RNA.abstract_shapes(structure, level)


CANONICAL_PAIRS = frozenset({"AU", "UA", "GC", "CG", "GU", "UG"})


def structure_feasible(seq: str, structure: str) -> bool:
    """True if every base pair of `structure` is canonical (Watson-Crick or GU) in `seq`."""
    from .metrics import pair_set
    return all(seq[i] + seq[j] in CANONICAL_PAIRS for i, j in pair_set(structure))
