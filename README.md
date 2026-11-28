# RNA-Robustness

How robust is a predicted RNA secondary structure to single point mutations, and how much does
the answer depend on choices we make when we compute it?

This is our group project for CMU 02-512/02-712 (Fall 2026). We start from the approach Sanjuán,
Forment & Elena (2006, *Mol Biol Evol* 23:1427) used for viroids: fold every one of the 3L
single-nucleotide mutants of a sequence and measure how far the predicted structure moves. We
re-run that idea with ViennaRNA 2.8.0 on non-infectious RNAs from Rfam plus random synthetic
sequences. We are not trying to reproduce their numbers. The software version, energy model and
sequences are all different, and we deliberately use no viroid or other pathogen sequences.
Instead we look at how the estimate changes with:

- the distance metric,
- the folding temperature,
- linear vs. circular folding,
- the energy model.

Everything runs on an ordinary CPU. We only report summary numbers per sequence, never lists of
individual mutations.

## What we found (short version)

- **Position matters most.** A mutation at an unpaired position leaves the structure unchanged far
  more often than one inside a helix: about 0.57 vs 0.11 of mutants across 48 biological RNAs.
- **Real RNAs are more robust than shuffled ones.** Biological RNAs beat shuffled versions of
  themselves that keep the same dinucleotide composition.
- **Temperature and circular folding change individual structures, not averages.** Going from 25
  to 37 °C, or from linear to circular folding, changes the predicted structure of most single
  sequences but hardly moves the averages over the panel.
- **Model settings mostly reorder the sequences.** Changing the energy parameters, the dangles
  setting or the lonely-pair rule shifts average neutrality by only 0.01–0.02. It does change which
  sequences look most robust: the sequence × model interaction is about a third of the variance.
- **Predicted sensitivity is unrelated to conservation.** How sensitive a position is under the
  model has essentially no relation to how conserved that position is in the Rfam alignment.
- **The results held up on new sequences.** We expanded the panels and re-tested the main results
  on 38 new biological and 32 new synthetic sequences only.

The full write-up is in `docs/report.md`. Caveats are in `docs/limitations.md`.

## Running it

You need Python 3.11. We used `uv`, but plain `pip` works too:

```bash
uv venv --python 3.11 .venv && source .venv/bin/activate
uv pip install -r requirements.lock.txt
```

One test compares our folds against the `RNAfold` command-line tool. If you want it to run instead
of being skipped, also install the CLI:

```bash
mamba create -p .rnafold-env -c conda-forge -c bioconda viennarna=2.8.0
```

Then:

```bash
pytest -q              # tests
scripts/run_all.sh     # the whole pipeline
```

The full pipeline took us roughly 3.5 hours (4–8 worker processes). Most of that time is the
last extension (Stage G). Every run is checkpointed, so you can stop it and start it again
without losing work.

To run steps one at a time, every command has the form
`python -m src.cli <command> --config <file>`:

| Command | What it does |
|---|---|
| `env` | records the machine and package versions |
| `fetch`, `prepare` | download the Rfam alignments, pick the sequences, check and normalize them |
| `conserve` | builds the per-position conservation table (Stage G only) |
| `benchmark` | times a few folds and estimates how long a stage will take |
| `run` | runs a stage; stops with an error if any quality check fails |
| `analyze`, `plot` | statistics and figures for the main experiments |
| `analyze_f`/`plot_f`, `analyze_g`/`plot_g` | the same for the two extension stages |
| `validate` | tests, a small end-to-end smoke run, and the quality checks of every stage |
| `report` | collects all numbers used in the report into `results/report_numbers.md` |

The experiments are split into stages, each with its own config file in `configs/`:

| Stage | Config | What it covers |
|---|---|---|
| B | `main.yaml` | 25 °C |
| C | `sensitivity.yaml` | 37 °C and circular folding |
| extra | `extension.yaml` | wider temperature range, older energy parameters |
| F | `stage_f.yaml` | shuffled controls, coarser structure representations, environmental robustness |
| G | `stage_g.yaml` | bigger panels, conservation, a grid of model settings |

For each stage, we wrote the analysis plan into `docs/methods.md` before running it.

## What's where

```
configs/          one YAML file per stage
data/raw/         downloaded Rfam alignments, the selected sequences, synthetic sequences, checksums
data/processed/   cleaned sequence tables
src/              the code (folding, metrics, statistics, plotting, command line)
tests/            pytest tests
results/figures/  figures 1–14, each with a caption file
results/tables/   all result tables (raw per-stage tables in runs/)
results/qc/       quality-check and validation reports
docs/             methods, report, limitations, talk outline, literature notes
STATUS.md         our running log of what was done and when
```

A few practical notes:

- **Raw data is never overwritten.** Files in `data/raw/` are never rewritten once downloaded, and
  their checksums are in `data/raw/SHA256SUMS.json`.
- **One big table is stored compressed.** `results/tables/runs/stage_g_histograms.csv` is 51 MB,
  so the repository only holds the compressed `.csv.gz`. Run `gzip -dk` on it if you need the CSV;
  `run` also regenerates it.
- **Some files are not in the repository.** Checkpoints (`results/checkpoints/`) and the virtual
  environment are excluded, so a fresh clone recomputes everything.
