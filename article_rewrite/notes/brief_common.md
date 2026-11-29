# Common brief for every chapter writer

You are rewriting one chapter of a theoretical-physics article (holomorphic twist of 4d N=1 gauge theories, quantum
supercharge on composite operators, BMHV dimensional regularization, Costello's BV formalism, pAQFT). The author is a
physicist; the target reader is a quantum field theorist who does NOT know BV/Costello/twists. Write for that reader.

## Read first (all of them, completely)
1. `~/.gemini/config/skills/write-article/SKILL.md` and its `references/argument-forms.md`, `references/notation-and-appendices.md`, `references/physical-meaning.md`.
2. `~/.gemini/config/skills/article-write-and-score/SKILL.md` and `references/comment-evolution-log.md` (the author's own
   comments C1–C81 — these are binding) and `references/zettelkasten-notation-ledger.md` (binding notation).
3. `article_rewrite/notes/outline.md` (chapter plan, source map, labels) and the preamble of `article_rewrite/main.tex`
   (macros, TikZ styles, environments). Use only these macros; if you truly need a new macro, define it with
   `\providecommand` at the top of your file and list it in your report.
4. Your source files in `article_rewrite/source/` (read them completely before writing).

## Output
- Write ONLY your assigned file(s) in `article_rewrite/` (e.g. `ch05_twist_map.tex`). Do not edit `main.tex`, other
  chapters, or anything outside `article_rewrite/`. Start with `\section{...}\label{new}\label{old aliases}`.
- Compile check: you may compile a standalone test by creating `article_rewrite/test_<yourfile>.tex` that copies the
  preamble of `main.tex` (everything before `\begin{document}`) and `\input`s your file, plus `\begin{thebibliography}`
  copied from `main.tex`. Fix every LaTeX error and every Overfull hbox in YOUR file. Undefined references to labels that
  live in other chapters are expected in the standalone test; undefined references to labels that should be in YOUR file
  are not allowed. Delete your test files and their aux/log/pdf when done.
- If you need a bibliography entry that is not in `main.tex`, put it in a comment block at the top of your file:
  `% BIBITEM: \bibitem{key} ...` with complete, verified metadata (authors, title, journal/year or arXiv id). Never invent.
- Final report (your last message): file name; chapter outline (headings); list of formal blocks with labels; list of
  figures/tables with labels; labels you reference from other chapters; new macros; new bibitems; anything from the
  source you deliberately moved elsewhere or dropped and why; any doubt about a statement.

## Preserve content and the author's voice
- Keep every result, theorem, proof, calculation, table and figure of your sources unless the outline moves it. Do not
  weaken or strengthen claims; keep hypotheses and scope exactly.
- Some passages were written by the author himself — especially the dimensional-regularization chapter and the
  pedagogical primers (Ward identities, scale-invariance warm-up, Costello primer). Keep their wording; edit only for the
  rules below, for the new chapter order, and for flow.
- Keep existing `\label`s on moved content so cross-references survive. Add a new label only for new material.

## Hard rules (the author's scoring gates — violations block release)
- Banned anywhere in prose, captions and headings: `\sim`, `\approx`, `\propto`, the words "only", "does not", "do not",
  "proportional to", Markdown `**`. Rephrase positively ("vanishes", "is independent of", "equals c times", "the sole").
- Do not write the word "Euclidean" (the signature is stated once in Ch. 1 and App. A). No "untwisted"; say "physical".
  No "Euclidean BV/QME", no "antifield-independent", no "scale-$L$" without saying what $L$ is at that point.
- No software/package names (FeynArts, FormCalc, Mathematica, SymPy, Python, ...) in headings, captions, theorem titles
  or prose. No repository/stage/script/file names (stage25, .py, .json, engine, ...). No rubric/prompt words
  ("physics-first", "problem-first", "front-door", "non-defensive", "In-Situ" in titles).
- Zero forward leaks: no paper-defined operator, map, space, letter or parameter before its defining equation or card in
  reading order of the WHOLE paper (chapter order in outline.md). E.g. $\Qstd,\Qsplit,\PacZ,\iota,\pi,\pi_\infty,\Ttwist,
  \Ehol,\Ihol,\hat\psi_+,\chi,\BPS_r,\Wmarg,\SPG,(t,t')$ must not appear before they are defined. A pointer like
  "(Section~\ref{...})" to a later section is fine when it names no undefined symbol.
- Mathematical background (SDR, HPL, Kan complex, ...) enters as a `summaryblock{Background Card: ...}` IMMEDIATELY
  before its first use, not earlier, not later.
- Every formal block (Definition/Proposition/Theorem/Lemma/Corollary/Example) is preceded by at least one sentence (≥ 8
  words) saying what is done and why the previous step forces it. No two formal blocks back to back.
- Paragraphs ≤ 265 words, one topic each. Short sentences. Concrete subjects, accurate verbs.
- Proofs: `\begin{proof}...\end{proof}` (already boxed by the preamble), complete step-by-step derivations (integrands,
  shifts, proper-time integrals), not one-line sketches.
- Heading hierarchy: `\section` (your chapter), `\subsection`, `\subsubsection`; no `\paragraph` headings.
- Figures/tables: every figure and table has `\caption` and `\label`, is referenced in prose, and sits IMMEDIATELY after
  the paragraph of its first `\ref` (use `[H]`; within ≤ 38 source lines of the first mention). Captions define line
  styles and link panels to equation numbers. Figures carry minimal text (no prose boxes, ≤ 5 words per node), true
  stripped Feynman-rule factors (never Lagrangian monomials or bare names like "gluon loop"), momenta labelled on the
  graph (never prose edge labels e1,e2,e3), loop radii ≥ 0.36 cm, no \resizebox on text. The single text-box logic chart
  of the paper is Figure 1.1 (lead's job) — do not create other box-and-arrow flowcharts of words.
- The order of preference: figure + formula > display equation > inline math + text > pure prose. Add figures where a
  mechanism, a gauge's Feynman rules, a loop topology, or a contraction is explained. Reuse the TikZ styles of the
  preamble so all diagrams share one visual language (crimson double-rail slashed line = BV cut; black solid arrowed =
  fermion; dashed arrowed = scalar; coiled = gauge boson; dotted = ghost; RoyalBlue dashed = contact; PineGreen = Dolbeault).
- Notation: Euclidean conventions without `_E`; $s\mathcal O:=\{S,\mathcal O\}$; $\QBV:=\{\SfreeBV,-\}$ intrinsic;
  antifields with `\ddagger`, placed to the right of their variations; $\delta_{\mathrm{gauge}}\phi^I=-\ii g\ghc^A(t_A)^I{}_J\phi^J$;
  Weinberg spinor conventions, no spinor transpose `^T`; regulator subscript vs scale bracket: $S_{\mathrm{int},\eps}[L]$,
  $\mathcal O_\eps[L]$; every discrete sum `\sum_{\substack{...\\\mathrm{label}}}` with a semantic label; no ad-hoc
  abbreviations like $c_2:=g^2C_2$.
- Do not leak details: say what an object is for and what the calculation establishes; put long component algebra,
  convention catalogues and confirming checks in appendices or keep them inside proofs. Do not be weirdly specific
  (no raw counts like "716 components", no internal test names). State scope by what results cover (positively).
