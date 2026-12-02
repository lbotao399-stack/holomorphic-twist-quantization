# Polishing brief, round 4 (author's comments C123–C134), common to all agents

The rewrite (`article_rewrite/`, `main.tex`) must satisfy the author's newest rules C123–C134 and return to the ceilings
of the author's scorer: **1000/1000 [PASS] with all gates, and the integrated strict audit 100/100 with 0 findings**.
Current state (commit b26a29a): 880/1000 (B1 0/60, B4 0/40, C1 10/30), strict 55.0/100 with 213 findings, all from
C129/C130 (ch03 142, ch02 47, appendix_b 17, ch06 6, ch01/ch04/ch07/ch09 one each). Full outputs:
`notes/score_pre_c134.txt`, `notes/strict_pre_c134.txt`.

Correctness of the mathematics comes first: never change a result, coefficient or hypothesis to please a scorer.
If a finding can only be removed by damaging content, leave it and justify it in your report.

## Read first (all binding)
1. `~/.gemini/config/skills/article-write-and-score/SKILL.md` (whole).
2. `~/.gemini/config/skills/article-write-and-score/references/comment-evolution-log.md`: read C123–C134 IN FULL
   (long table cells; read the complete cells, the author's Chinese quotes included) and skim C97–C122 for continuity.
   Understand the reason behind each comment.
3. `notes/brief_polish2.md` (round 3, still binding) and `notes/brief_common.md`.

## Sources: port the author's own edits
The author's other agent has applied C123–C134 to the old-structure article. For each of your chapters:
- old source: `article_rewrite/source_new/<file>.tex` (the author's version at C122, which our chapters already match)
- new source: `article_rewrite/source_c134/<file>.tex` (the author's version at C134, commit 902a43b); new figures in
  `article_rewrite/source_c134/figs/` and generators in `../article_current/feynarts/`.
Run `diff source_new/<file>.tex source_c134/<file>.tex`, understand every hunk, and port each one into the
corresponding place of our chapter (new subsections, proofs, figures, tables, notation changes, removed leaks).
Map (from notes/outline.md): sec1_intro→ch01; sec2_primer lines ≤238 (old numbering)→ch02, the DR part→ch03;
sec3_dr_oneloop→ch03; sec4_costello_primer→ch04; sec3_action_gauges→ch05; sec4_diagrams→ch06;
sec6_existence + sec7_supercharge→ch07; sec5_paqft_transfer→ch04/ch05/ch08; appendix_dr_higherloop→appendix_b.
Copy any new author figure you need into `article_rewrite/` (keep the file name) and reference it there.
Keep our structure and our own results newer than both sources: the chapters ch07a_workflow, ch07b_two_loop,
ch08a_brackets, ch08b_ring; the chain-level thm:ren-bracket in ch08; the Konishi lemma (no one-loop log at W=W̄=0 in
the standard gauge, σ-family formula); the printed Q_1 sign (correct). Where the author's new text and ours conflict on
mathematics, report it instead of choosing silently.

## Global conventions (every agent applies them identically in its own files)
- C129: no 1PI / one-particle-irreducible / effective-action Γ (`\cdot\Gamma`, `\Gamma^{(1,2)}`, `\{\Gamma,\Gamma\}`)
  anywhere; use separated-point BV correlators and bridgeless graphs. (Γ as the name of a GRAPH, e.g. Γ_box, is fine.)
  Integer subscripts on s_n, S_n^CT, δS_n mean loop order only: s_0 := {S,−}, the d-dimensional bracket {S_d,−}_d,
  never s_4, S_4, s_d, and no dimension subscript 𝒪_d, f̂_{d,A}. "Slavnov–Taylor" appears exactly once in the whole
  article, at eq:ren-qme-criterion (ch02). No "action principle", no ad-hoc E_𝒪. [ŝ𝒪] is defined uniformly at all
  loops through ⟨Φ_1⋯Φ_m [ŝ𝒪](x)⟩_ren = lim_{ε→0}⟨Φ_1⋯Φ_m ({S_tot,[𝒪](x)}_d − ħ^{-1}(½{S_tot,S_tot}_d)[𝒪](x))⟩ — take
  the author's exact wording from source_c134. Keep external antifields nonzero; set them to zero only at the final Q_n
  readout.
- C130: (1) explicit singular-part cancellation proof; (2) λ̄ ≡ −½∇₊c in a dedicated place, not ad hoc; (3) full-g
  (covariant ∇) results; (4) explicit external ξ legs on EVERY ξ-carrying Feynman diagram in every chapter and
  appendix (TikZ or FeynArts); (5)-(7) diagram-by-diagram results, no generic 𝒳, 𝒴 placeholders in the DR chapters,
  non-BPS / ∇₋ letters.
- C131: no sterile partners anywhere: a single Majorana spinor with chiral-γ5 gauge coupling (BMHV) for every chiral
  multiplet in any representation; port the author's derivation and figures.
- C132: every comment / reader's note / side remark is a true `\footnote{...}`, never an inline "Comment (...):" or
  "Reader's note:" label.
- C133, C134: as in the log (ch04).
- Earlier rules unchanged: C108 S^{μν}, C111 signs (λ̄ = −½∂c ↦ ∂c ↦ −2λ̄), C98 ħ^nδS_n / 𝒪_n, C99, C100 minimal symbols,
  C104 no data-structure leaks, C106/C113 no prompt echoes, C114 no heat-kernel symbols before Chapter 4, banned words.

## Tools (run from article_rewrite/)
- Do NOT run latexmk on main.tex (four agents work in parallel; the main session rebuilds at the end). Compile your
  chapters in a standalone `test_<tag>.tex` (main.tex preamble + your files + bibliography): 0 errors, 0 undefined refs,
  0 Overfull in your files. Delete test files at the end.
- Strict audit (per-file findings): `python3 ~/.gemini/config/skills/article-write-and-score/scripts/strict_audit.py main.tex --story notes/story.json --math-files ch08 --skip-files appendix_a`
  (it reads the .tex sources, so it reflects your edits without a rebuild).
- Scorer: `python3 ~/.gemini/config/skills/article-write-and-score/scripts/score_article.py main.tex --signature euclidean --missing-bg bv,costello,paqft,twist,sdr,bmhv --vault ~/.gemini/antigravity/scratch/knowledge-vault --primer-files ch02_symmetry.tex`
  (reads main.log for build hygiene; use it for the per-axis messages about your files).
- `python3 notes/check.py` (banned tokens).
- MEMORY (hard rule): ≤ 2 processes of yours, ≤ 2.5 GB total; at most ONE Mathematica kernel per agent and only the
  ch03 and ch06 agents may run one; measure first; never kill or touch processes you did not start.
- Edit ONLY your assigned files (plus new figure files you copy in). If another chapter needs a change, report it.

## Report
Files changed; ported hunks (by source diff); findings fixed; findings left with justification; conflicts between the
author's new text and ours; any mathematical doubt.

## UPDATE (mid-run): sync with the author's LIVE folder and the new rule C135
The author's live article (`~/.gemini/antigravity/scratch/holomorphic-twist-article`) is newer than GitHub. Its
snapshot is `article_rewrite/source_live/` (+ `source_live/figs/`). For each of your source files ALSO run
`diff source_c134/<file>.tex source_live/<file>.tex` and port those hunks (changed: appendix_conventions +22,
appendix_dr_higherloop +12, sec1_intro +2, sec2_primer +34, sec3_action_gauges +195, sec3_dr_oneloop +82,
sec4_diagrams +36, sec5_paqft_transfer +10, sec6_existence +14). The live version wins over source_c134.

New rule C135 (read its full row in the comment log; enforced by Gate A of score_article.py):
- Standard covariant derivative ∇_μ = ∂_μ − i g V_μ: (∇φ)^I = ∂φ^I − i g V^A (t_A)^I_J φ^J,
  (∇c)^A = ∂c^A + g C^A_BC V^B c^C, f_μν^A = ∂_μV_ν − ∂_νV_μ + g C^A_BC V_μ^B V_ν^C;
  δ_gauge V = −∇c, δ_gauge φ = −i g c^A t_A φ, s_BRST c^A = +(g/2) C^A_BC c^B c^C.
- Relation to C111: C135 is C111 with g ↦ −g in every formula. Equivalently, flip the whole vector multiplet and the
  ghost sector (V, λ, λ̄, D, c, c', B' and their antifields) with g fixed; both give the same signs on every
  perturbative formula (each term's power of g has the parity of its net number of vector-multiplet/ghost fields).
  Consequences: λ̄ = −½∂c (the letter dictionary) is unchanged; everything even in g (g², g²W̄ … e.g. the Konishi
  anomaly i√2 g²/16π² tr λ̄λ̄, the g² two-site kernels) is unchanged; terms odd in g flip sign (gW̄ entries, g³ terms of
  Q_2, the order-g marked primitive of the ring chapter, single-g transformation rules and vertices).
  Take exact formulas from the author's live sec3_action_gauges.tex (the chapter the author already converted); where
  the author's other live chapters still carry C111 signs, convert them yourself with the rule above and list every
  formula whose sign you changed in your report.
- No two-index σ^{μν}, σ̄^{μν} anywhere: only (S^{μν})_α^β = diag((S_L^{μν})_a^b, (S_R^{μν})^ȧ_ḃ).
- Mixed propagators such as ⟨V_μ D⟩_σ drawn as one half-wavy + midpoint dot + half-dashed line; say "pole-free contact
  propagator" and explain it; write "Dolbeault (holomorphic)".
