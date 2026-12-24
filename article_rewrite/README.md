# Rewrite of the article (2026-11-29)

`article_rewrite.pdf` is the compiled rewrite; `main.tex` inputs `ch00_abstract.tex` … `ch10_conclusion.tex` and
`appendix_a_conventions.tex`, `appendix_b_two_loop.tex`, `appendix_c_enumeration.tex`, and
[`appendix_d_graphs.tex`](appendix_d_graphs.tex). [Appendix D](chapters/appD_graphs.pdf)
contains the graph calculations and all diagram plates. The [electronic supplement](../stage37/README.md)
links the individual Wick contractions and subtractions.

Built from `article_current/` (as of commit bbb6007) plus the stage-28/29/30 reports, under the author's writing
skill (`../writing_score/`, a synced copy of `article-write-and-score`).

- `notes/outline.md` — chapter plan and label map; `notes/argument_map.md` — dependency map and open points;
  `notes/story.json` — the story elements the strict audit checks; `notes/brief_*.md` — writer briefs.
- `notes/build_and_audit.sh` — build plus `check.py`, the 24-axis scorer and the strict reader audit.
- `feynarts/` — the figure-generation scripts (headless Wolfram), including the relabelled vertex S_{λ𝔠′} and the
  physically named gauge-dressing panels.

Scores at release: 24-axis scorer 1000/1000 (all gates pass); strict reader audit 98.5/100 (the remaining two
findings sit in Proposition `prop:letter-grading-invariance`, whose grading statement awaits the author's decision).
