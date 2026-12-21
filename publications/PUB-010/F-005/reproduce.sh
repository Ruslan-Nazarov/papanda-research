#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
out=$(mktemp -d)
echo "Output $out"
sha256sum -c MANIFEST.sha256 >"$out/hash-check.log"
bash C211/run.sh "$out/C211" &
pid=$!
bash B22/run.sh "$out/B22" || { wait "$pid"; exit 1; }
wait "$pid"
echo "PASS $out"
