#!/bin/zsh
# Test-build one section alone: ./build_one.sh s09_general  -> build/s09_general/one.pdf
# References into other sections stay undefined here; the full build (./build.sh) resolves them.
cd "$(dirname "$0")"
s=$1; d=build/$s; mkdir -p $d
export max_print_line=10000 TEXINPUTS=.:$PWD:$PWD/figures:
printf '%s\n' '\input{preamble}' '\begin{document}' "\\input{sections/$s}" '\begin{proseexempt}\input{bibliography}\end{proseexempt}' '\end{document}' > $d/one.tex
for i in 1 2; do /Library/TeX/texbin/pdflatex -interaction=nonstopmode -output-directory=$d $d/one.tex > /dev/null 2>&1; done
grep -nE "^! |Overfull|Undefined control" $d/one.log | head -30
grep -c "LaTeX Warning: Reference" $d/one.log | sed 's/^/undefined references (other sections): /'
python3 ~/.codex/skills/axiomatic-formula-paper/scripts/prose_report.py $d/one.log $d/one.pdf | tail -4
pdfinfo $d/one.pdf 2>/dev/null | grep Pages
