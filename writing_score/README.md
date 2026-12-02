# Article Writing & Dual-Scorer Audit System (`writing_score/`)

> [!NOTE]
> **Scope disclaimer:** This audit and its `1000 / 1000` + `100 / 100` scores are purely an experimental writing aid I am exploring to help make the manuscript easier to read (checking exposition flow, notation economy, figure placement, and prompt/jargon hygiene). They have **nothing to do with fact-checking, mathematical proof verification, or scientific correctness** (which are handled separately by the symbolic/analytic scripts in `stage1/`–`stage32/` and tracked in [`SCORE.md`](../SCORE.md)).

This directory archives the quantitative manuscript writing, zero-leak & notation-economy exposition, complete verbatim author review history (`C1–C136`), and unified dual-ceiling automated readability audit accompanying [`article_current/main.pdf`](../article_current/main.pdf), its 13 standalone per-chapter review PDFs [`article_current/chapters/`](../article_current/chapters/), and [`article_rewrite/article_rewrite.pdf`](../article_rewrite/article_rewrite.pdf).

## Components

- [`USER_REVIEW_COMMENTS_HISTORY.md`](USER_REVIEW_COMMENTS_HISTORY.md): **Complete verbatim chronological archive of all 70 author review rounds (`299` inline PDF annotations + chat directives)** with exact quoted manuscript passages and an Executive Checklist of mathematical, physical, notational, and pedagogical corrections (`C1–C136`) for all AI agents (`Codex`, `Claude`, `Antigravity`) working on `article_current/` or `article_rewrite/`.
- [`SKILL.md`](SKILL.md): Complete specification of the 24-axis 1000-point rubric + integrated 100-point Strict Reader Audit, 4 mandatory pass/fail hard gates (`Gates A–D`), dual-ceiling saturation mandate (`1000.0/1000.0` + `100.0/100.0`), and reader-first zero-leak, unconditional first-appearance symbol definition, pedagogical analogy isolation, epistemic order, and notation-economy rules (`C1–C136`).
- [`scripts/score_article.py`](scripts/score_article.py): Unified 24-axis scorer enforcing Gates A–C (`S^{\mu\nu}`, minus-sign BRST variation $s_{\mathrm{BRST}}V_\mu{}^A = -(\nabla_\mu\ghc)^A$, zero `"Weinberg–Srednicki"` prompt-label leaks, clean build with zero `Overfull \hbox`, bibliographic citation integrity) and automatically executing & cross-deducting [`scripts/strict_audit.py`](scripts/strict_audit.py).
- [`scripts/strict_audit.py`](scripts/strict_audit.py): Article-agnostic second reader audit across five pillars:
  - `[L]` Detail leaks (`25` pts): provenance/tooling talk, internal negative-contrast jargon (`unmarked`, `untwisted`), combinatorial/slot/canonicalization leaks (`ordered BPS`, `slot order`, `largest free index`, `normal-form network`, `LIM`), premature presuppositions (`defined as they are`, `why define ... this way`), unexplained `algebraic retraction`, raw and `$N$`-wrapped enumeration counts, defensive hedges, overlong parentheticals/footnotes, symbol-local front-matter & body forward macro uses, and prose forward `\eqref` jumps;
  - `[N]` Notation economy (`20` pts): total custom-notation budget (`:=` symbols + custom preamble macros), colliding redefinitions of core symbols, reducible single-letter/momentum/skew aliases, dead one-off `:=` shorthands, and local shorthands escaping local proof scope (`<= 45` lines);
  - `[M]` Communication mode (`25` pts): display equations vs. word walls, inline-math density, figure-to-equation pairing, and visual coverage;
  - `[S]` Story (`15` pts): verification that required physical claims (including physical coupling shifts vs. exact coordinate redefinitions and natural $\hbar^n\delta S_n, \mathcal{O}_n$ variations) appear in reader language where needed (configured via [`story_article.json`](story_article.json));
  - `[J]` Jargon placement (`15` pts): keeping formal homotopy/pAQFT vocabulary inside the foundations chapter and `Background Card` / summary blocks.
- [`references/comment-evolution-log.md`](references/comment-evolution-log.md): Chronological rule-evolution ledger (`C1–C136`) distilled from author review comments.
- [`references/zettelkasten-notation-ledger.md`](references/zettelkasten-notation-ledger.md): Canonical symbol, index-variance, and sign ledger synchronized between the manuscript and the Zettelkasten vault.

## Running Both Audits (`article_current/`)

From the repository root:

```bash
python3 writing_score/scripts/score_article.py article_current/main.tex
python3 writing_score/scripts/strict_audit.py article_current/main.tex \
  --story writing_score/story_article.json \
  --math-files sec5_paqft_transfer,appendix_def \
  --skip-files appendix_conventions
```

Current scores on [`article_current/main.tex`](../article_current/main.tex):
- **24-Axis Quality Score:** `1000.0 / 1000.0 [PASS]` (`Gates A, B, C: PASS (0)`)
- **Strict Reader Audit:** `100.0 / 100.0` (`0 findings` — `L: 25.0/25`, `N: 20.0/20`, `M: 25.0/25`, `S: 15.0/15`, `J: 15.0/15`)

## Running Both Audits (`article_rewrite/`)

[`article_rewrite/article_rewrite.pdf`](../article_rewrite/article_rewrite.pdf) uses [`story_rewrite.json`](story_rewrite.json):

```bash
cd article_rewrite
python3 ../writing_score/scripts/score_article.py main.tex
python3 ../writing_score/scripts/strict_audit.py main.tex --story ../writing_score/story_rewrite.json \
  --math-files ch08 --skip-files appendix_a
```
