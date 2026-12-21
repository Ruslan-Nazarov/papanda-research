#!/bin/bash
set -eu
cd "$(dirname "$0")"
mkdir -p ../logs
[ "$#" -gt 0 ] || set -- RU EN Research Research_EN
for i in "$@";do
[ -n "$i" ] || continue
pandoc -s --mathml --metadata pagetitle="$i · F-005" -V document-css=false -H style.html "$i.md" -o "$i.html"
pandoc -s -t latex -V mainfont="DejaVu Serif" -V monofont="DejaVu Sans Mono" -V papersize=a4 -V geometry:margin=22mm -H preamble.tex "$i.md" -o "$i.tex"
for t in 1 2; do xelatex -interaction=nonstopmode -halt-on-error "$i.tex" > "../logs/$i.$t.log" || { tail -22 "../logs/$i.$t.log"; exit 1; }; done
mv "$i.log" ../logs/
rm -f "$i.aux" "$i.out"
done
