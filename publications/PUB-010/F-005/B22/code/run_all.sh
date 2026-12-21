#!/usr/bin/env bash
# Full reproduction of the Claude audit of B22-FJ.  Usage:  bash code/run_all.sh <path/to/author/package>
# Needs: python3 >= 3.8, numpy.  Total wall time ~ 10-20 min on 2 cores (the full sweep dominates).
set -euo pipefail
PKG="$(cd "$1" && pwd)"; HERE="$(cd "$(dirname "$0")/.." && pwd)"; cd "$HERE"; mkdir -p results
W="$PKG/logs/stage23_witnesses_17g.json"
python3 -I code/run_dp.py authors            | tee results/01_dp_exact_authors.log
python3 -I code/run_dp.py tight              | tee results/01_dp_exact_tight.log
python3 -I code/compare_dp_with_authors.py "$PKG/code" | tee results/02_compare_dp_with_authors.log
python3 -I code/verify_witnesses_exact.py "$W" authors | tee results/03_witnesses_exact.log
python3 -I code/tail_aggregation_check.py "$W"         | tee results/04_tail_aggregation.log
python3 -I code/intermediate_claims.py "$W"            | tee results/05_intermediate_claims.log
python3 -I code/verify_all_configs.py "$W" rigorous    | tee results/06_full_config_sweep_rigorous.log
python3 -I code/certificates.py                        | tee results/07_certificates.log
