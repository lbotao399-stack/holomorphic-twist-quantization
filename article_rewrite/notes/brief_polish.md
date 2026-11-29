# Polishing brief (second pass), common to all polishing agents

The rewrite in `article_rewrite/` is assembled: `main.tex` inputs ch00…ch10 and the appendices, and the whole paper
compiles (`latexmk -pdf main.tex`, 156 pp). Each chapter was drafted by a separate writer under
`notes/brief_common.md` (still binding — reread its "Hard rules"). Your job is a second pass on YOUR files only.

## Read first
1. `notes/brief_common.md` (hard rules), `notes/outline.md` (chapter order and labels).
2. `~/.gemini/config/skills/article-write-and-score/references/comment-evolution-log.md`, especially the newest
   author comments C82–C93 (C87–C93 were written by the author today on the old manuscript; they apply to the
   rewrite too, and C90 says: when a leak is flagged, sweep the whole file, not just the flagged line).
3. `~/.gemini/config/skills/article-write-and-score/SKILL.md` §5 (strict reader audit).

## Tools (run from `article_rewrite/`)
- Full-paper 24-axis scorer (read-only, uses the existing `main.log`; do NOT run latexmk on main.tex — other agents
  work in parallel):
  `python3 ~/.gemini/config/skills/article-write-and-score/scripts/score_article.py main.tex --signature euclidean --missing-bg bv,costello,paqft,twist,sdr,bmhv --vault ~/.gemini/antigravity/scratch/knowledge-vault`
  Fix every deduction and gate violation located in YOUR files.
- Strict audit (article-agnostic):
  `python3 ~/.gemini/config/skills/article-write-and-score/scripts/strict_audit.py main.tex --story notes/story.json --math-files ch08 --skip-files appA --max-items 400`
  Fix every finding located in YOUR files: word walls (≥380 prose words with no display, figure, table or formal
  block), inline-math soup, enumeration-size details, forward macro use, long parenthetical asides, jargon.
- Banned tokens: `python3 notes/check.py`.
- Compile check: build a standalone `test_<yourtag>.tex` = preamble of main.tex (up to `\begin{document}`) +
  `\input` of your files + the bibliography of main.tex; run `latexmk -pdf -interaction=nonstopmode` on it. 0 errors,
  0 Overfull boxes in your files; undefined refs to other chapters are expected. Delete your test files at the end.
  Memory: one latexmk at a time, nothing else heavy.

## How to fix (author's priorities)
- **Figure + equation ≫ figure ≈ equation > inline math + words ≫ words.** Break a word wall by promoting the key
  relation of the passage into a display equation (with a ≥8-word lead-in sentence that says what it is and why it
  comes now), by splitting a list-like paragraph into an `enumerate`, or — when a mechanism is described in words — by
  a small TikZ figure in the preamble's line styles placed right after the paragraph that first cites it, with the
  equation it illustrates cited in the caption. Inline-math soup: promote the defining relation(s) to a display.
- **Physically meaningful names (C89).** No opaque diagram/vertex names (`\mathrm{S}_1..S_4`, `A_1, A_2, B, C`,
  `H_1..H_3`, `D_1..D_4`, `A_1` mixing vertex, `U_1` primitive). Use self-documenting names, e.g.
  `\Gamma^{\mathrm{std}}_{\mathcal{O},\psi_+}`, `\Gamma^{\mathrm{split}}_{\mathcal{O},\bar F^\ddagger}`,
  `\Gamma^{\mathrm{hol}}_{\mathcal{O},\beta^{(0)}}`, `\Gamma_{\mathrm{box},\bar\lambda}`, `S_{\lambda\ghc'}`. Rename
  consistently in text, displays, figures and captions of your files (labels may stay).
- **No undefined shorthands (C90, C91, C93).** No `T_2 = \{r_1+r_2\le1\}` / `\int_{T_2}` without defining
  $(r_1,r_2)\in\RR^2_{\ge0}$ and the interpolated points in place; no slot shorthands `U_1V_2`, `\ghc_1\ghc_2`,
  `\ff_1\ghc_2`, `\hat\psi_{+,1}` — write `(\partial_{+\dot a}U|_{x_1})(\partial_+{}^{\dot a}V|_{x_2})` or momentum
  arguments `\ghc(u)\ghc(v)`; no `\Pi_1\Pi_2`, `P^{(2)}_{\mathrm{ac},0}` unless defined beforehand via tensor products.
- **Full generality (C92).** Theorems, propositions, displayed results and tables are stated for the general theory
  $(\fg,\cR,W,\Wb)$. A specific theory (e.g. $\mathfrak{gl}_N$, $\Wb = \frac{\bar y}{3}\tr\bar\phi^3$,
  $\bar y\tr(\bar\Phi_3[\bar\Phi_1,\bar\Phi_2])$) may appear only inside an explicitly titled `\begin{example}` block
  ("Example (benchmark: …)"), never in a theorem/proposition statement or a general table.
- Every `\sum` carries `\substack{...\\\mathrm{label}}`. No `\paragraph`. No banned tokens.
- Do not weaken or strengthen any claim; do not change numbers; keep labels; keep the author's own primer wording
  (Ch. 2 Ward/scale primer, Ch. 3 DR, Ch. 4 Costello primer) except for the minimal edits above.

## Report
Files changed; for each scorer/audit finding in your files: fixed how (one line); anything you could not fix and why;
new figures/labels; any doubt about correctness you noticed (do not silently change mathematics).
