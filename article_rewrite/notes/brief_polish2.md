# Polishing brief, round 3 (author's comments C97–C121), common to all agents

The rewrite (`article_rewrite/`, `main.tex`, 180 pp) must now satisfy the author's newest writing rules C97–C121 and reach
the ceilings of the author's scorer: **1000/1000 [PASS] with all gates, and the integrated strict audit 100/100 with
0 findings** (C112). Currently 842/1000, strict 42.4 (130 findings). Correctness of the mathematics comes first:
never change a result, a coefficient or a hypothesis to please a scorer; if a finding can only be removed by damaging
content, leave it and justify it in your report.

## Read first (all binding)
1. `~/.gemini/config/skills/article-write-and-score/SKILL.md` (whole; note the [N] notation-economy pillar and C112).
2. `~/.gemini/config/skills/article-write-and-score/references/comment-evolution-log.md` — read C82–C121 IN FULL (the
   table rows are long; read the complete cells). These are the author's own comments; understand the reason behind
   each (C102: "you must understand all my comments and the nature of each error").
3. `notes/brief_common.md` (earlier hard rules, still binding) and `notes/outline.md`.

## Sources: port the author's own edits
The author's other agent has already applied C97–C121 to the old-structure article. Our chapters were rewritten from
the OLD version of those files. For each of your chapters:
- old source: `article_rewrite/source/<file>.tex`  (the version our chapter was written from)
- new source: `article_rewrite/source_new/<file>.tex` (the author's current version, with C97–C121 applied)
Run `diff source/<file>.tex source_new/<file>.tex`, understand every change, and port each one into the corresponding
place of our chapter: new remarks/subsections/figures (e.g. C115–C121 in the primer), notation changes, removed leaks,
corrected formulas, sign-convention changes. Keep our structure and our own corrections that are newer than both
sources (Chapter 6 Konishi lemma: no one-loop log at W=W̄=0; the cube-integral constant −(3/2)log2 and c_VV; the new
chapters ch07a/ch07b; the printed Q_1 sign is CORRECT — do not flip it, see stage31/konishisign/README.md). Where the
author's new text and ours conflict on mathematics, report it instead of choosing silently.

## Global conventions (every agent applies them identically)
- C108: spin generator S^{μν} := −(i/4)[γ^μ, γ^ν]_− (S^{MN} in d dims); never Σ^{μν}.
- C111: s_BRST V_μ^A = −(∇_μ c)^A = −∂_μc^A + g C^A_{BC} V_μ^B c^C ; δ_gauge φ^I = +i g c^A (t_A)^I_J φ^J ; this is the
  involution (c, c^‡, c', c'^‡, B', B'^‡) ↦ −(…) and (c_hol, b) ↦ −(c_hol, b); every formula is transformed by it
  (terms odd in these fields flip sign). In particular the letter dictionary becomes π_∞(λ̄_ȧ^A) = −½ ∂_{+ȧ}c^{(0)A}
  (so ∂c ↦ −2λ̄ in output rules). Take every exact sign from the new sources (appendix_conventions.tex,
  sec3_action_gauges.tex, sec2_primer.tex, sec3_dr_oneloop.tex in source_new) and cross-check that our formulas
  transform consistently (e.g. Q_0 on letters, the S_X tensors, the one-loop kernel eq:all-16-general, Konishi values).
- C98: finite action counterterms are ħ^n δS_n and operator finite counterterms 𝒪_n (or δ𝒪_n); no ad-hoc letters
  z, ζ, 𝒵, ζ_L for variations of already-named objects.
- C99: no momentum aliases u, v for p_1, p_2 and no wrapper ε_+(u,v); write with p_1, p_2 or position-space ∂_{+ȧ}.
- C100/[N]: minimize newly coined symbols; every new symbol must be needed, defined at first use, and used more than
  locally; remove reducible aliases.
- C101 no "unmarked"; C104 no combinatorial/data-structure/canonicalization leaks ("ordered pairs", "network by
  network", "20 of the 64", "slot", counts in math); C105 gloss "algebraic" as (local, non-propagating);
  C106/C113 no presupposition or negative prompt echoes; C107 no coined notation-system names ("Weinberg–Srednicki");
  C114 no K_0 / heat-kernel symbols in the DR chapters before Chapter 4 defines them.

## Tools (run from article_rewrite/)
- Scorer (integrates the strict audit): `python3 ~/.gemini/config/skills/article-write-and-score/scripts/score_article.py main.tex --signature euclidean --missing-bg bv,costello,paqft,twist,sdr,bmhv --vault ~/.gemini/antigravity/scratch/knowledge-vault`
- Strict audit alone: `python3 ~/.gemini/config/skills/article-write-and-score/scripts/strict_audit.py main.tex --story notes/story.json --math-files ch08 --skip-files appendix_a`
- The scorer reads the existing `main.log`; do NOT run latexmk on main.tex (other agents work in parallel). Compile your
  chapters in a standalone `test_<tag>.tex` (main.tex preamble + your files + bibliography), 0 errors and 0 Overfull in
  your files; delete test files at the end.
- `python3 notes/check.py` (banned tokens).
- MEMORY (hard rule): ≤ 2 heavy processes, ≤ 3 GB total; measure first; never kill or touch processes you did not start.

## Report
Files changed; ported changes (by source diff hunk); findings fixed; findings left with justification; conflicts
between the author's new text and ours; any mathematical doubt.
