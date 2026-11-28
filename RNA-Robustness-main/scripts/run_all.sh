#!/usr/bin/env bash
# One-command reproduction of the full pipeline (Unix; on Windows run the same python
# commands from PowerShell/WSL). Requires the .venv described in README.md.
set -euo pipefail
cd "$(dirname "$0")/.."
PY="${PY:-.venv/bin/python}"
export OMP_NUM_THREADS=1 MPLBACKEND=Agg
mkdir -p results/logs

$PY -m src.cli env       --config configs/main.yaml
# Stage A: unit tests + smoke end-to-end (gate)
$PY -m src.cli validate  --config configs/smoke.yaml 2> results/logs/smoke_stderr.log
# Stage B: data (raw inputs are immutable; fetch skips existing Rfam panel), manifest, benchmark, run
$PY -m src.cli fetch     --config configs/main.yaml
$PY -m src.cli prepare   --config configs/main.yaml
$PY -m src.cli benchmark --config configs/main.yaml
$PY -m src.cli run       --config configs/main.yaml        2> results/logs/main_stderr.log
# Stage C: sensitivity (only reached if Stage B QC passed: `run` exits non-zero on QC failure)
$PY -m src.cli benchmark --config configs/sensitivity.yaml
$PY -m src.cli run       --config configs/sensitivity.yaml 2> results/logs/sensitivity_stderr.log
# Optional extension (descriptive)
if [[ "${RUN_EXTENSION:-1}" == "1" ]]; then
  $PY -m src.cli run     --config configs/extension.yaml   2> results/logs/extension_stderr.log
fi
# Stage F (predeclared extension): shuffled null model, representation/ensemble, env. robustness
$PY -m src.cli fetch     --config configs/stage_f.yaml
$PY -m src.cli prepare   --config configs/stage_f.yaml
$PY -m src.cli benchmark --config configs/stage_f.yaml
$PY -m src.cli run       --config configs/stage_f.yaml     2> results/logs/stage_f_stderr.log
# Stage G (predeclared extension): expanded panels/replication, conservation, evolvability, model factorial
$PY -m src.cli fetch     --config configs/stage_g.yaml
$PY -m src.cli prepare   --config configs/stage_g.yaml
$PY -m src.cli conserve  --config configs/stage_g.yaml
$PY -m src.cli benchmark --config configs/stage_g.yaml
$PY -m src.cli run       --config configs/stage_g.yaml     2> results/logs/stage_g_stderr.log
gzip -nkf results/tables/runs/stage_g_histograms.csv   # 51 MB; the .gz copy is what is version-controlled
# Stage D: analysis, figures; re-validate including stage QC + stderr scan
$PY -m src.cli analyze   --config configs/main.yaml
$PY -m src.cli plot      --config configs/main.yaml
$PY -m src.cli analyze_f --config configs/stage_f.yaml
$PY -m src.cli plot_f    --config configs/stage_f.yaml
$PY -m src.cli analyze_g --config configs/stage_g.yaml
$PY -m src.cli plot_g    --config configs/stage_g.yaml
$PY -m src.cli validate  --config configs/smoke.yaml --stage-configs configs/main.yaml configs/sensitivity.yaml configs/extension.yaml configs/stage_f.yaml configs/stage_g.yaml 2>> results/logs/smoke_stderr.log
# Stage E: numeric summary for the report
$PY -m src.cli report    --config configs/main.yaml
echo "done"
