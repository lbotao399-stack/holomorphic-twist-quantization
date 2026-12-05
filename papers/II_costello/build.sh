#!/bin/sh
# Build Paper II: bibliography of the cited keys, then main.pdf (and supplement.pdf when present).
cd "$(dirname "$0")"
python3 mkbib.py
mkdir -p xr
for p in I:../I_dr/main III:../III_twist/main IIIS:../III_twist/supplement; do
  k=${p%%:*}; f=${p#*:}.aux
  if [ -f "$f" ] && tail -n 1 "$f" | grep -q 'abspage@last'; then cp "$f" "xr/$k.aux"; fi
done
/Library/TeX/texbin/latexmk -g -pdf -interaction=nonstopmode -halt-on-error main.tex > build.log 2>&1
[ -f supplement.tex ] && /Library/TeX/texbin/latexmk -pdf -interaction=nonstopmode supplement.tex >> build.log 2>&1
grep -c "^!" main.log; grep -c "Overfull" main.log; grep "Output written" main.log
