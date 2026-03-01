#!/usr/bin/env bash
set -euo pipefail

# Minimal runner for the two scenarios shown in Figure 2 of the
# Quantitative Plant Biology review manuscript.

SLIM_SCRIPT="sim_selfing_transition_WF.slim"
PLOT_SCRIPT="plot_tmrca_review_figure2.py"

command -v slim >/dev/null 2>&1 || { echo "ERROR: slim is not in PATH" >&2; exit 1; }
command -v python3 >/dev/null 2>&1 || { echo "ERROR: python3 is not in PATH" >&2; exit 1; }

if [[ ! -f "${SLIM_SCRIPT}" ]]; then
    echo "ERROR: ${SLIM_SCRIPT} not found in current directory" >&2
    exit 1
fi
if [[ ! -f "${PLOT_SCRIPT}" ]]; then
    echo "ERROR: ${PLOT_SCRIPT} not found in current directory" >&2
    exit 1
fi

echo "Running scenario A: constant outcrossing-like regime (s = 0.001)"
slim \
  -d "OFFSET=0" \
  -d "RECR=5e-8" \
  -d "N=10000" \
  -d "TOTGEN=60000" \
  -d "REP=1" \
  "${SLIM_SCRIPT}"

echo "Running scenario B: recent selfing transition, high selfing for the last 20,000 generations"
slim \
  -d "OFFSET=20000" \
  -d "RECR=5e-8" \
  -d "N=10000" \
  -d "TOTGEN=60000" \
  -d "REP=1" \
  "${SLIM_SCRIPT}"

echo "Generating TMRCA plots"
python3 "${PLOT_SCRIPT}" --pattern 'Self_off*.trees'

echo "Done. Expected outputs include:"
echo "  - Self_off0_self0.001-0.95_r5e-08_N10000_rep1.trees"
echo "  - Self_off20000_self0.001-0.95_r5e-08_N10000_rep1.trees"
echo "  - tmrca_self_0.001_0.95_off0_r5e-08_N10000.png/.pdf"
echo "  - tmrca_self_0.001_0.95_off20000_r5e-08_N10000.png/.pdf"
