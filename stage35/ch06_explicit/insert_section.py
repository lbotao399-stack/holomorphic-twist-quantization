#!/usr/bin/env python3
"""insert tex/allpairs_section.tex into article_rewrite/ch06_one_loop.tex between markers (before the three-leg section)"""
from pathlib import Path
HERE = Path(__file__).resolve().parent
ch = HERE.parents[1] / "article_rewrite" / "ch06_one_loop.tex"
s = ch.read_text()
sec = (HERE / "tex" / "allpairs_section.tex").read_text().strip()
B, E = "% === BEGIN all-pairs section (generated from the per-graph evaluation) ===", "% === END all-pairs section ==="
block = B + "\n" + sec + "\n" + E + "\n\n"
if B in s:
    i, j = s.index(B), s.index(E) + len(E)
    s = s[:i] + block.rstrip("\n") + s[j:]
else:
    anchor = "%======================================================================\n\\subsection{Three-leg gauge-field diagrams"
    assert s.count(anchor) == 1
    s = s.replace(anchor, block + anchor)
ch.write_text(s)
print("inserted", len(sec))
