# Stage 34 — closing the gaps in Q_1 of a general N=1 theory (Costello heat-kernel BV), common brief

The author asked (2026-12-02) to develop the four gaps below, "especially the Costello BV heat kernel computation"
(non-renormalizable couplings are out of scope):
1. Other covariant gauges: s_1 for EVERY letter pair across the covariant-gauge family (σ-family), with the explicit
   gauge-dependent pieces, not only the theorem that they are s-exact. Today only Konishi is computed across σ
   (article_rewrite/ch06_one_loop.tex, item "Konishi operator across the covariant gauges":
   𝒪_Kon,1,div^CT,σ = −(1−σ)(g²C₂(R)/16π²)log(εμ²)𝒪_Kon).
2. Direct standard-gauge heat-kernel runs for general and COMPLEX representations (today: SYM and SYM + adjoint chiral;
   general R rests on the transport theorem plus an independent DR-BMHV computation, stage26/chiral).
3. U(1) factors: Fayet–Iliopoulos terms and kinetic mixing; the physical theorems assume semisimple 𝔤
   (ch07_all_loop.tex thm:physical-existence-full; ch06 thm:bridge-bare).
4. Chain-level operator renormalization with W ≠ 0: a complete table of the one-loop operator counterterms (divergent
   logs and finite parts) of the two-letter operators, e.g. the Yukawa log of Konishi and the σ-dependent logs, with the
   proof that each is a field redefinition / s_0-exact / derivation invisible to d_1.

## Standard of work
- Computations in Costello's heat-kernel BV formalism (regulator ε, scale L, propagator P(ε,L), cut K_ε), exactly as the
  article defines s_1: article_rewrite/ch04_costello.tex, ch06_one_loop.tex (the one-loop formula, the three
  composite-operator counterterms lem around line 270, prop:s1-decomposition, prop:allentries with the kernel
  eq:all-16-general and Table tab:all-16-pairs, prop:gauge-dressing), ch07a_workflow.tex (Steps 0–5).
- Exact arithmetic wherever possible (rationals, log 2, log 3, log(3/2), π); state precision otherwise.
- Every claimed equality checked independently (two methods or an analytic proof + a numeric check). Hypotheses proved
  (author's standard: general N=1, regularized ε→L level for action and operators).
- Conventions: C111 (s V = −∇c, δφ = +igc tφ, λ̄ = −½∂c), C108, the article's normalizations. IMPORTANT sign lesson
  (stage31/konishisign/README.md): engines use exp(+S/ħ) with a compensating source sign; the printed Q_1 sign is correct;
  check source normalization before trusting any engine sign.
- Reuse engines: stage31/oneloop (ol_engine.py, standard gauge, heat kernel, exact), stage33/checks/oneloop_product
  (open-index kernels, standard and split gauge, transport U, analysis), stage24/stage26 (kernels, matter in Majorana
  form; complex R via sterile partners in DR — note the author now prefers a single Majorana with chiral-γ5 coupling,
  rule C131, for DR; the heat-kernel computation is in 4d and needs no γ5 continuation).

## Memory and processes (HARD RULE — the machine has 25.8 GB and other agents are running)
- At most ONE heavy process of yours at a time, ≤ 1.5 GB resident (the cap your brief states). Measure on a small case
  first (`/usr/bin/time -l`), then scale. Stream / chunk; no giant symbolic expansions (sympy factor on large residuals
  hangs). Check `memory_pressure` before each heavy run; if free memory < 25 %, wait (use a background run + polling of
  its own output file, never foreground sleep) or shrink the job.
- Never kill or touch processes you did not start.

## Deliverables (in your own subfolder of stage34/)
- scripts, outputs (JSON), README.md with: what was computed, exact results (tables), checks, status of each claim
  (proved / computed / open), and how it changes the article's statements.
- a LaTeX draft `<topic>.tex` in the article's style (macros of article_rewrite/main.tex; author's writing rules in
  ~/.gemini/config/skills/article-write-and-score/SKILL.md: figure+equation preferred, no banned words, C98 ħ^nδS_n /
  𝒪_n, C129: no 1PI/Γ effective action, no s_4/S_4/𝒪_d, no "Slavnov–Taylor", no "action principle"; C132 footnotes).
- Do NOT edit article_rewrite/ (four other agents are polishing it). Do not commit or push.
