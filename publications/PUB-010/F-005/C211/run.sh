#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
here="$PWD"
out="${1:?provide empty destination}"
mkdir -p "$out"
cd "$out"
test -z "$(ls -A)"
unset PYTHONOPTIMIZE
unzip -qo "$here"/../originals/200_core.zip
sha256sum -c SHA256SUMS >original-check.txt
bash run.sh >replay.txt 2>&1
for f in 24.hex 25.hex exact.tsv index.tsv; do cmp "$f" "$here/fresh/$f"; done
python3 -I "$here/bounds.py" work/raw | tee bounds.log
g++ -std=c++17 -O3 "$here/flat.cpp" -o work/flat
work/flat exact.tsv <work/raw | tee flat.log
tail -2 summary.log
