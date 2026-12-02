# Stage 36 / ch6_2_4_5 — answers to audit items Ch6-2, Ch6-4, Ch6-5

Author's request: `CLAUDE_CALCULATION_AUDIT_AND_HELP_REQUEST.md`, Part II.2 and II.4 (tags `% [CLAUDE-AUDIT: Ch6-2]`,
`Ch6-4`, `Ch6-5` in `article_current/sec4_diagrams.tex`). Common brief: `stage36/brief.md`.

## Verdicts at a glance

| item | verdict | one line |
|---|---|---|
| Ch6-2 | **corrected + completed** | A Ǩ_ε-cut graph never carries log ε (exact proper-time homogeneity: any gauge of the path, any derivative order). In Q_std the q₋q′₊ contractions give power poles in single Lorentz/spinor components only; summed over the components of each line, every cut graph is pole-free on all 9 derivative patterns. The log ε of Q_std sits in the operator counterterms (non-covariant mixing of ∂₊ into V₊λ̄ and V₊c), and eq:three-ct-two-leg holds exactly. The finite remainder equals the simplex moments of eq:all-deriv-shift attachment by attachment, and Q_std − Q_split = (Q_BV+δ_susy)U with U local carrying every log(3/2). |
| Ch6-4 | **partly completed** | CH64_LINE |
| Ch6-5 | **completed (proof + check)** | The contact propagator P_ac joins letters of supp P_ac,0 (11 letters, 7 pairings). Every monomial of S_int carries ≤ 1 such letter and no BPS letter carries any, so contact lines form a matching and every (K_L, P_ac, …, P_ac) cycle with m ≥ 3 cubic vertices vanishes before integration. |

## Setting and conventions

* Action and gauges: Chapter 5 of `article_current` (eqs. (5.2)–(5.5), path (σ,t,t′,t″)), as implemented in the
  validated engine stack (stage23 `manuscript_cubic`, stage24 `q1_pairs` data, stage31 `ol_engine`). Standard gauge
  G0 = Q_std (σ = 1, t = t′ = 0), split gauge GS = Π G0 Π + q² h = Q_split.
* Benchmark: double-line gl(2) (u(2)), adjoint chiral multiplet, W = W̄ = 0 ("gauge" theory); externals E01 at p₁ = b,
  E10 at p₂ = c. All numbers are exact in Q(i,√2) (+ log(3/2), log(4/3)), units 1/(16π²).
* Engine conventions are C111 (the article uses C135 = C111 with g ↦ −g on odd orders). Every relation checked here is
  homogeneous in g (order g² or g³ throughout one identity), so it holds verbatim in C135; absolute order-g³ entries flip
  sign under C111 → C135. Sign normalization of s₁: stage31 (`s_1 = −(engine triangle)`, source convention of
  `stage31/konishisign`).
* Derivative letters: ∂_{+a} ↔ i p_{+a} on the letter's leg (engine index a = 1, 2 is the dotted index, 1 = +̇).

RESULTS_CH62

RESULTS_CH64

RESULTS_CH65


## Resources and reproducibility

* One engine process at a time under `guard.py` (cap 1450 MB, waits while free memory < 25 %); every run with its peak
  RSS and wall time is in `out/guard.log`. Largest completed run: 1271 MB ((s₀O)^CT of tr(D₁c D₂f̂), 593 s); typical
  op runs 90–600 MB, 1.5–7 min. Seven runs were stopped by the guard at 1.46–1.50 GB: (s₀O)^CT of tr(D₁φ̄ D₂f̂) (also
  in colour chunks), the raw order-g² density of (f̂,f̂) for δ₁U⁽²⁾, and the first Ch6-5 polygon run with full split
  propagators (replaced by the sequential contact-only contraction). One early unguarded Ch6-5 test reached 0.96 GB
  and was stopped by hand. Nothing else of other agents was touched.
* Re-run: `./run_ch62.sh`, `./run_ch64.sh` (+ `run_ch64.sh_b`), `python3 ch65_pac_cycles.py --polygons-only` then
  `python3 ch65_pac_cycles.py`, `./run_extra.sh`, `./run_pg.sh`; then `python3 ch62_analysis.py`, `python3 ch62_report.py`,
  `python3 ch64_closed.py X Y`, `python3 summarize_extra.py`, `python3 assemble_readme.py`. Python 3.13, sympy 1.14,
  scipy (numerical check only), exact arithmetic elsewhere; fixed seed 36 in `check_cut_scaling.py`.
* Not edited: `article_rewrite/`, `article_current/`, other stages (engines imported read-only; modified copies live here).

## Files

| file | content |
|---|---|
| `allorders.py` | all-order (ε → 0) cut parts of one-loop polygons; asserts no log ε; self-test vs stage12 tables |
| `check_cut_scaling.py` → `out/check_cut_scaling.json` | numerical check (exact Gaussian, scipy dblquad, fixed seed) of the no-log statement |
| `ch62_op.py` → `out/op_{G0,GS}_<pair>_gauge.json` | graphs through tr(∂^{m₁}X ∂^{m₂}Y): cut triangles per attachment and cut line to all orders, quartic and 2→1 bubbles, unmarked logs/poles (O^CT, A₁) |
| `ch62_s0ct.py` → `out/s0ct_G0_<pair>_gauge.json` | (s₀O)^CT with 1/ε² (copy of stage31 `step13_s0ct.py`; `--spec/--ca` chunking) |
| `ch62_analysis.py` → `out/ch62_analysis.json` | locks (L), (D), (D2), (K), class, transport, simplex checks |
| `ch62_report.py`, `spinor_form.py` → `out/ch62_tables.md` | tables and counterterms in spinor components |
| `ch62_pergraph.py` → `out/pg_*.json` | graph-by-graph (species) poles to all orders (copy of stage35 `pergraph.py`) |
| `ch64_gauge3.py` → `out/ch64_<X>_<Y>_A[...].json` | order-g³ external-V graphs (boxes, quartic triangles, f_quad on X and Y) in G0/GS, raw order-g² transport U^(2) and δ₁U^(2) |
| `ch64_closed.py` → `out/ch64_closed_<X>_<Y>.json` | closed-word sums over the two gaps, comparison with δ₁U^(2) and with the ∂→∇ completion |
| `ch65_pac_cycles.py`, `ch65_species.py` → `out/ch65_*.json` | contact edges/support from the article tables and from the engine, vertex scan, polygon contractions |
| `guard.py`, `run_*.sh` | one-process memory guard (cap 1450 MB) and the run queues; `out/guard.log` = every run, peak RSS, wall time |
| `ch6_2_lemma.tex`, `ch6_2.tex`, `ch6_4.tex`, `ch6_5.tex` | LaTeX fragments for `sec4_diagrams.tex` |
