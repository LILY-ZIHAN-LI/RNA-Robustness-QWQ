# STATUS — RNA secondary-structure robustness project

Running log. Times are container local (UTC). Every entry describes something that was
actually executed; failures are recorded, not hidden.

## Completed

### 2026-11-27 — environment
- Hardware (measured): 12 logical CPUs, 31 GB RAM, ~32 GB free disk, Ubuntu 24.04.5, no GPU use.
  Project caps used: 4 workers (max 8).
- Fresh venv `.venv` (uv, Python 3.11.18); `pip` ViennaRNA 2.8.0 + numpy/pandas/scipy/matplotlib/
  pytest/biopython/pyyaml/statsmodels/psutil/requests. Lock: `requirements.lock.txt`.
- PyPI wheel has no `RNAfold` binary → separate bioconda env `.rnafold-env` with `viennarna=2.8.0`
  (first attempt installed 2.7.0; replaced to match the Python module version).
- `/workspace` is **not** a persistent volume on this instance (`workspace_is_volume=false`):
  results must be copied off-box (git remote / download) before the instance is recycled.

### 2026-11-27 — literature audit (`docs/literature_audit.md`)
- Crossref + Europe PMC metadata verified for all 3 papers.
- Sanjuán et al. 2006 full text: publisher HTML/PDF and institutional repository returned HTTP 403
  (bot protection) from this instance; WebFetch refused. A group member supplied the publisher PDF
  manually (`/workspace/private_refs/`, not in repo); Methods verified from it
  (ViennaRNA v1.5 RNAfold, 25 °C, RNAdistance Hamming / L, all 3L mutants, neutrality = fraction of
  mutants with identical MFE structure). **Circular mode, dangles, parameter file are not stated.**
- ViennaRNA API URL in the project specification (`api_python.html`) is 404; API verified by introspection of 2.8.0.

### 2026-11-27 — code + tests (Stage A prerequisites)
- `src/{data,folding,metrics,experiment,statistics,cli,bench,validate}.py`, configs, tests written
  before any full run.
- `pytest -q`: 68 passed, 0 skipped (incl. RNAfold 2.8.0 CLI vs Python API cross-check, 4 conditions,
  8 sequences, tolerance 0.01 kcal/mol; circular rotation checks).
- **Finding:** ViennaRNA 2.8.0 `subopt` (and `RNAsubopt -c`) prints `Error while backtracking!` and
  reports energy 0.00 for the open chain of a circular sequence whose MFE is the open chain
  (true circular open-chain energy +2.57 kcal/mol at 25 °C for `UUGCACCAAUGACUUUCC`).
  Mitigation: MFE-degeneracy diagnostic returns `undetermined` in that case (stderr captured);
  every `fold()` now re-evaluates the returned structure (`eval_structure`) and fails loudly if it
  differs from the MFE by > 0.01 kcal/mol.

### 2026-11-27 — Stage A smoke (`python -m src.cli validate --config configs/smoke.yaml`)
- PASS: 29 pass / 0 fail / 0 skip (`results/qc/validation_report.md`). 3 synthetic sequences
  (20/30/40 nt), 25 °C linear + circular, 546 folds. Interrupted run → resume → rerun identical,
  1 vs 2 workers identical, counts reconciled. Wall 0.22 s (1 worker), 0.85 s (2 workers, spawn
  overhead dominates), peak RSS ≈ 157 MB, output 275 kB.

### 2026-11-27 — data (Stage B input)
- Selection rule v1 (exclude viral/non-cellular taxonomy only) selected sequences from pathogenic
  bacteria (P. aeruginosa, A. pleuropneumoniae, S. pyogenes) → violates "exclude pathogen-derived
  sequences". **Protocol amendment v2 before any biological fold**: organism must be on a
  predeclared allow-list of 38 non-pathogenic model/environmental organisms (taxids verified
  against ENA). v1 outputs archived in `data/raw/superseded_v1/` (not used).
- ENA portal batch lookups return HTTP 400 for some WGS accessions → per-accession fallback.

- Rule v2 result (`data/raw/rfam_selection_scan.csv`): all 10 families yielded a sequence
  (tRNA *Natronomonas pharaonis* 72 nt; 5S *Mus musculus* 119; SAM *B. subtilis* 92; FMN
  *S. coelicolor* 129; TPP *Bdellovibrio bacteriovorus* 97; purine *B. subtilis* 100; lysine
  *E. coli K-12* 197; cobalamin *Rhodobacter capsulatus* 217; SRP *Thermus thermophilus* 102;
  RNase P A *T. thermophilus* 369). Rejections logged (ambiguity codes, length, allow-list).
- `prepare`: manifest `main` = 10 biological + 16 synthetic, 0 exclusions, no T→U conversions needed.

### 2026-11-27 — Stage B main (`python -m src.cli run --config configs/main.yaml`)
- Benchmark (`results/tables/benchmark_main.csv`): 444 / 83 / 12.6 folds/s at L = 72 / 150 / 369
  (single process, 25 °C linear); 4-worker efficiency 0.945; projected 148 s.
- Actual: 26 units, 4 workers, **wall 168 s**, peak RSS ≈ 143 MB per process; 0 failed folds;
  QC 19/19 PASS; 0 `[ERROR]` lines in `results/logs/main_stderr.log`.

### 2026-11-27 — Stage C sensitivity (`run --config configs/sensitivity.yaml`)
- Started only after Stage B QC passed. Benchmark projected 508 s for 64 units; 16 units (25 °C
  linear) reused from Stage B checkpoints (identical config hash). Actual: 48 units, **368 s**,
  QC PASS, 0 failed folds, 0 `[ERROR]` stderr lines.

### 2026-11-27 — optional extension (`run --config configs/extension.yaml`)
- 15/45/55 °C × linear/circular + Turner 1999 at 25 °C × linear/circular, synthetic only,
  descriptive. Projected 1,054 s; actual 128 units **962 s**; QC PASS; 0 errors.

### 2026-11-27 — Stage D/E
- `analyze`: 202 reference × condition rows, 124,002 mutant folds total, 0 failed; Holm family = 10
  predeclared primary tests; extension comparisons descriptive only. Added (descriptive)
  `reference_structure_changes.csv` (does the reference MFE structure itself change?).
- `plot`: fig1–fig5 + fig6 (benchmark) + fig7 (temperature series); none skipped. Layout issues
  found by viewing the PNGs (overlapping legends/labels, noisy log histograms) were fixed; Fig. 2
  now shows exact CCDFs from fixed-bin counts. Fig. 5A caption corrected: d_BP ≥ d_H/2 is a strict
  lower bound (new unit test).
- `validate --stage-configs main sensitivity extension`: **89 pass / 0 fail / 0 skip**, pytest 69/69.
- `report`: `results/report_numbers.md`; `docs/report.md` and `docs/presentation.md` drafted and every
  quoted number cross-checked against the generated tables (two draft errors corrected: total
  mutant count, mean>median claim).
- Key results (25 °C linear unless stated): neutrality biological 0.310 (0.226–0.412), synthetic
  0.258 (0.138–0.382); unpaired − paired site neutrality +0.51 (bio, 10/10, Holm p = 0.018) and
  +0.40 (syn, 16/16, Holm p = 3e-4); no topology/temperature (25 vs 37 °C) test significant after
  Holm (smallest Holm p = 0.15); reference structures change in 9–13/16 sequences per switch;
  Turner 1999 vs 2004 changes all 16 reference structures, neutrality −0.046.
- Disk: results 13 MB (incl. checkpoints), data 1.8 MB, .venv 475 MB, .rnafold-env 498 MB.

### 2026-11-27 — reproducibility checks
- `scripts/run_all.sh` full re-execution: 6 min 46 s wall (benchmarks dominate), all 218 units resumed
  from checkpoints (0 recomputed), QC PASS, validation PASS.
- Independent from-scratch recomputation of Stage B into a separate output root (169 s): summary
  (26 × 51) and histogram (6,760 rows) tables identical to the official run.
- Fix: `fetch` no longer rewrites existing synthetic raw files (verifies the seeded regeneration
  matches, refuses to overwrite otherwise; new test). pytest now 70/70; validation 89/0/0.
- `pgrep -f` wait loops matched their own command line (shell tooling issue only; no effect on results).

### 2026-11-27 — Stage F predeclared (user requested extension: null model + representation/ensemble)
- `configs/stage_f.yaml` and `docs/methods.md` §7 written BEFORE any Stage F computation:
  F1 dinucleotide-shuffle null (K=20 per biological reference), F2 shape-level / ensemble
  representation + environmental robustness (paper definition, δ = 0.5 kcal/mol) and congruence.
  Separate Holm family of 4 primary tests.

### 2026-11-27 — Stage F executed
- Implementation: dinucleotide shuffle (Altschul–Erickson; tests for exact counts, determinism,
  uniformity), shape/ensemble/env-robustness extras (env robustness cross-checked vs RNAsubopt CLI),
  cross-stage consistency check, `analyze_f`/`plot_f`. Shuffles: 200, 0 redraws.
- Benchmark projected 1,873 s; actual 274 units **1,622 s**, 133,962 mutant folds, 0 failures, QC PASS,
  0 stderr errors. Base metrics re-computed in Stage F identical to Stages B/C (74 units, 0 mismatches).
- **Bug found and fixed after the first run:** ViennaRNA `eval_structure`/`pr_structure` give finite
  energies/probabilities to structures with non-canonical pairs (e.g. A-C), so the descriptive
  metrics `frac_ref_structure_infeasible`, `median_log10_prob_ratio`, `mean_log10_prob_ratio_feasible`
  were wrong (infeasible fraction reported 0). Fix: explicit canonical-pair check (new test);
  `ensemble_metric_version: 2` added to the ensemble condition so only its 26 units were recomputed
  (597 s). Column-by-column comparison v1 vs v2: only those 3 columns changed. Primary tests unaffected.
- Debug-script pitfalls (shell tooling only): spawn pool hangs when run from `python -` stdin; `pkill -f`
  matched its own shell. No effect on results.
- Results (Stage F Holm family of 4): F1a neutrality obs 0.310 vs shuffles 0.246, 9/10, Holm p = 0.018;
  F1b mean d_H/L 0.091 vs 0.158, 10/10, Holm p = 0.0078; F2a congruence biological ρ = 0.56, Holm p = 0.097;
  F2b synthetic ρ = 0.65, Holm p = 0.018. Representation: neutrality exact→L1→L3→L5 0.31→0.42→0.51→0.72 (bio).
- Final validation: 114 pass / 0 fail / 0 skip; pytest 86/86. Report, presentation, README, limitations updated.

### 2026-11-27/28 — Stage G (user requested: larger sample + further directions)
- Predeclared in `configs/stage_g.yaml` + `docs/methods.md` §8 (commit a783a96) BEFORE any Stage G
  folding. Code/inputs committed in 004a160.
- Panels: 54 families (10 original + 44 new; clans verified via Rfam API) → 48 references
  (original 10 re-selected exactly); dropped (no eligible SEED sequence): RF00014, RF00018,
  RF00021, RF00035, RF00080, RF01831. 32 new synthetic (SYG, seed 20261129); 380 new shuffles.
- Conservation table (`conserve`): all 48 refs with ≥ 10 other SEED sequences (12–953); usable
  positions 85–100%.
- Run: 2,156 units (122 reused by config hash), 1,174,740 mutant folds, 0 failures, 8,303 s on 8
  workers (projection 7,771 s), QC PASS, 0 stderr errors; consistency vs Stages B/C: 0 mismatches.
- Results: R (Holm 13) — site context 38/38 and 32/32; vs shuffles neutrality +0.033 (Holm p = 0.011),
  d_H/L −0.057 (1.1e-4); bio congruence ρ = 0.52 (0.009); topology/temperature all n.s.
  A (Holm 2) — conservation vs sensitivity mean ρ = 0.003 (0.90), stratified 0.049 (0.11).
  C (Holm 10) — all 5 factors shift bio neutrality (|Δ| 0.011–0.022, Holm p ≤ 0.035); mean d_H/L
  only temperature. Variance: reference 59%, ref×model 34%, model main effects 7% (bio neutrality).
  B (descriptive) — evolvability vs neutrality ρ = −0.75; bio < own shuffles 32/38.
- Post-hoc descriptive addition (flagged in report): evolvability per non-neutral mutant
  (evolvability ≤ 1 − neutrality by construction). Primary results unchanged (verified).
- `stage_g_histograms.csv` (51 MB) committed as `.csv.gz` only (raw CSV gitignored).
- fig13 legend moved below panel B (overlapped a point). Final validation: 136 pass / 0 fail /
  0 skip; pytest 95/95. Report §3.8–3.11, discussion, Table 2, refs 6–9, presentation,
  limitations, README updated.

## In progress
- none

## Next steps / unresolved
1. Group: fill author names, check report wording against course template, rehearse talk.
2. Push the repository to GitHub / copy it off this instance (not a persistent volume).

## Known issues / limitations (running)
- Historical ViennaRNA 1.5 energy parameters / dangles not reproduced (unknown, and 2.x uses Turner 2004).
- The non-pathogen allow-list is a project judgement, not an external standard.
- ViennaRNA 2.8.0 circular `subopt` open-chain backtracking bug (diagnostic handled as `undetermined`).
- See docs/limitations.md.
