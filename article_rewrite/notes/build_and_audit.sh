#!/bin/zsh
# Build the rewrite and run all checks. Usage: notes/build_and_audit.sh
cd "$(dirname "$0")/.."
rm -f test_*.tex(N) test_*.aux(N) test_*.log(N) test_*.pdf(N) test_*.out(N) test_*.toc(N)
/usr/bin/time -l /Library/TeX/texbin/latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex > notes/build.log 2>&1
echo "latexmk exit: $?"; grep -E "maximum resident" notes/build.log
grep -nE "^! |Undefined control|undefined on input|Citation .* undefined|Overfull|There were undefined" main.log | sort | uniq -c | sort -rn | head -40
python3 notes/check.py
python3 ~/.gemini/config/skills/article-write-and-score/scripts/score_article.py main.tex --signature euclidean \
  --missing-bg bv,costello,paqft,twist,sdr,bmhv --primer-files ch02_symmetry.tex --vault ~/.gemini/antigravity/scratch/knowledge-vault | head -40
python3 ~/.gemini/config/skills/article-write-and-score/scripts/strict_audit.py main.tex --story notes/story.json \
  --math-files ch08 --skip-files appendix_a --max-items 120
