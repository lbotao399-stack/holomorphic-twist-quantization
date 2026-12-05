#!/bin/zsh
# Build Paper I. One TeX process at a time.
# Usage: ./build.sh            (re-assemble the sections from src/*.tpl, then three pdflatex passes)
cd "$(dirname "$0")"
python3 src/assemble.py > /dev/null && python3 src/split_soup.py && python3 src/make_bib.py
run() { /Library/TeX/texbin/pdflatex -interaction=nonstopmode "$1" > /dev/null 2>&1; echo "pdflatex $1: exit $?"; }
run main.tex; run main.tex; run main.tex
echo "== main.log"
grep -nE "^! |Overfull|LaTeX Warning: (Reference|Citation|There were undefined|Label\(s\))|multiply defined" main.log | head -40
grep -c "Unresolved pointer" main.log | sed 's/^/unresolved companion pointers (resolved in the cross-build): /'
pdfinfo main.pdf 2>/dev/null | grep Pages
