#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
here="$PWD"
out="${1:?provide empty destination}"
mkdir -p "$out"
test -z "$(ls -A "$out")"
cp -r code author independent.py "$out/"
cd "$out"
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1
mkdir -p results
bash code/run_all.sh author >replay.log 2>&1
python3 -I code/verify_lstar_exact.py >results/lstar.log
python3 -I code/lstar_adversarial_lp.py 2000 >results/lp.log
python3 -I independent.py --compare | tee results/independent.log
for f in certificates_exact.json independent_exact.json; do cmp "$here/results/$f" "results/$f"; done
cat results/07_certificates.log
