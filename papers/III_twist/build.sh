#!/bin/zsh
# Build Paper III and its Supplementary Material (one TeX process at a time).
#   1. preamble_common.tex = the preamble of main.tex up to the marker line (shared with the supplement);
#   2. bib_main.tex / bib_supp.tex = the entries of bibliography.tex cited in the main text / in the supplement;
#   3. supplement, main (three passes), supplement again: the main text resolves Supplementary Section S.x through
#      xr-hyper (prefix S:), the supplement resolves main-text labels through mainlabels.aux, and both resolve the
#      companion papers through ../I_dr/main.aux (prefix I:) and ../II_costello/main.aux (prefix II:).
cd "$(dirname "$0")"
sed -n '1,/^%% ---- END SHARED PREAMBLE/p' main.tex > preamble_common.tex
python3 - <<'PY'
import re, pathlib
bib = pathlib.Path("bibliography.tex").read_text()
items = re.split(r"(?m)^(?=\\bibitem\{)", bib)
entries = {re.match(r"\\bibitem\{([^}]*)\}", it).group(1): it for it in items if it.startswith("\\bibitem")}
def cited(master):
    files = re.findall(r"(?m)^\\input\{([^}]*)\}", pathlib.Path(master).read_text())
    keys = []
    for f in files:
        p = pathlib.Path(f + ".tex")
        if not p.exists() or f.startswith(("bib", "preamble", "repo_links")):
            continue
        txt = re.sub(r"(?<!\\)%.*", "", p.read_text())
        for m in re.finditer(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", txt):
            keys += [k.strip() for k in m.group(1).split(",") if k.strip()]
    return keys
for master, out in (("main.tex", "bib_main.tex"), ("supplement.tex", "bib_supp.tex")):
    keys = cited(master)
    missing = sorted(set(keys) - set(entries))
    if missing:
        print(f"{master}: keys without an entry: {missing}")
    order = [k for k in entries if k in set(keys)]
    pathlib.Path(out).write_text("".join(entries[k] if entries[k].endswith("\n") else entries[k] + "\n" for k in order))
    print(f"{out}: {len(order)} entries")
PY
labels() { grep '^\\newlabel' main.aux > mainlabels.aux 2>/dev/null; }
# The companion papers may be rebuilding at the same time: start each pass only when their .aux files are complete
# (they end with \gdef\@abspage@last) and have not changed for 3 seconds.
wait_aux() {
  for f in ../I_dr/main.aux ../II_costello/main.aux; do
    [ -f "$f" ] || continue
    n=0
    until tail -c 60 "$f" | grep -q 'abspage@last' && [ $(( $(date +%s) - $(stat -f %m "$f") )) -ge 3 ]; do
      perl -e 'select(undef,undef,undef,0.5)'; n=$((n+1)); [ $n -gt 600 ] && break
    done
  done
}
run() { wait_aux; /Library/TeX/texbin/pdflatex -interaction=nonstopmode "$1" > /dev/null 2>&1; echo "pdflatex $1: exit $?"; }
labels; run supplement.tex
run main.tex; run main.tex; run main.tex
labels; run supplement.tex; run supplement.tex
for f in main supplement; do
  echo "== $f.log"
  grep -nE "^! " $f.log | head -20
  echo "Overfull: $(grep -c Overfull $f.log)   undefined references: $(grep -oE "Reference .[^']*' on page" $f.log | sort -u | wc -l | tr -d ' ')   multiply defined: $(grep -c 'multiply defined' $f.log)   unresolved companion pointers: $(grep -c 'Unresolved pointer' $f.log)"
  /opt/homebrew/bin/pdfinfo $f.pdf 2>/dev/null | grep Pages
done
