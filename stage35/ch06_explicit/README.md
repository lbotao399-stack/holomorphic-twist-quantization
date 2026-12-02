# Stage 35 / ch06_explicit — every letter pair graph by graph in Q_std and Q_split (ch06 §"Every pair of letters")

Author's request (2026-12-02): chapter 6 must show, graph by graph, the one-loop s_1 on all pairs of letters in the
standard gauge Q_std (σ = 1, t = t' = 0) and the split gauge Q_split (t = t' = 1, t'' = 0), with derivatives,
counterterms and covariant derivatives. This folder produces every number printed in the new ch06 section
`subsec:all-pairs` (generated LaTeX in `tex/`, inserted between markers by `insert_section.py`).

## Method
* Engine: the validated Stage 23/24/31/33 machinery (manuscript component action, Costello heat kernel, exact
  Q(i,√2) arithmetic, gl(N) double line, adjoint chiral multiplet, W = y tr φ³/3, W̄ = ȳ tr φ̄³/3), single attachment
  X(k1) Y(−k3) with open colour (stage33 `kernels.py` config B), every field on every line and leg.
* `pergraph.py`: splits the triangle computation by the field at each of the six internal leg ends and by the cut
  line m ∈ {1,2,3}. **Check `total_check`**: the sum over graphs equals the unsplit `MK.triangle` total, exactly, for
  every run (all True). Bubbles (quartic, 2→1) computed in the same run: all zero.
* `aggregate.py`: a physical graph = (gauge, cut line, species on the six leg ends); Lorentz components merged
  (V0..V3 → V, dotted components of λ̄, ψ̄), uncut operator legs merged into the letter (ψ̂ = ψ₊ & F̄‡ on an uncut
  line, as the article's P(ψ̂,ψ̄) = −ik₊D), cut operator legs keep the component (Γ_{O,ψ₊} vs Γ_{O,F̄}).
* `analyze_pairs.py`: class of each graph = engine projector π on both output legs, holomorphic momenta; written as
  a multiple of the two-site structure; **weight** w_Γ = class / (split-gauge class total of the same kernel line).
  Every graph feeds exactly one line of eq:all-16-general (checked).
* Colour universality: for fixed pair and kernel line every graph has the same colour tensor (vertex types t_A or
  C^A_BC, line representations fixed by letters and outputs), so the weights are representation independent.
* Conventions: weights are ratios, hence identical in C111 (engines) and C135 (article): even and odd orders in g
  are never mixed within one kernel line. Absolute entries are those of eq:all-16-general (ch03); the gW̄ lines flip
  sign C111 → C135 (g ↦ −g), which affects only the absolute entries, not the weights.

## Results (all exact)
| item | result | file |
|---|---|---|
| 16 ordered pairs, both gauges | per-graph weights; per kernel line Σ w = 1 in each gauge; split weights rational; std log(3/2) cancel in the sum; class(std) = class(split) on every pair | `out/analysis_*_matter_B.json`, `tex/table_*.tex` |
| vanishing pairs | (c,c),(c,φ̄),(φ̄,c),(c,ψ̂),(ψ̂,c): no graph in either gauge; (φ̄,φ̄): 4 std graphs of order gW, zero class, none in split | same |
| W graphs | std only: gW on (φ̄,φ̄),(φ̄,f̂),(f̂,φ̄); WW̄ on (φ̄,ψ̂),(ψ̂,φ̄); all zero class (outputs F) | same |
| no 1/ε | every graph | `out/pg_*.json` |
| transport | R_std − R_split = M U, U = K(R_std − R_split) local (tensor homotopy), every log(3/2) of the difference in U; M R = 0 in both gauges; π π(R_std − R_split) = 0 — all pairs incl. gaugino | `transport.py` → `out/transport.json` |
| split raw = ι(class) | exact on every pair except (f̂,f̂) and (λ̄,f̂), where R_split − ιπR_split = M U' (outputs V with c or λ̄) | same |
| raw std decomposition | (c,f̂), (f̂,c), (φ̄,ψ̂), (ψ̂,φ̄): exact fit on (∂c)(∂c), (∂c)(−2λ̄), c(−2∂λ̄), (−2λ̄)(∂c), (2∂λ̄)c, (−2λ̄)(−2λ̄); Konishi reproduces eq:amp-S1–S4 exactly | `raw_decomp.py` → `out/raw_decomp.json` |
| derivatives | (∂c,f̂),(c,∂f̂),(φ̄,∂ψ̂),(∂φ̄,ψ̂),(φ̄,∂∂ψ̂),(∂φ̄,∂ψ̂),(∂∂φ̄,ψ̂): every split graph = w_m × sector average of the shifted-momentum density (k1* = (1−r1)p1+(1−r1−r2)p2, −k3* = r1p1+(r1+r2)p2); totals = R1 averages; std graphs add log(3/2) multiples of p1+p2 or one momentum that cancel | `fan_check.py` → `out/fan_check.json`, `deriv_tex.py` |
| gaugino letter | (λ̄,c),(λ̄,φ̄),(φ̄,λ̄),(λ̄,ψ̂),(λ̄,λ̄): zero class both gauges; (λ̄_ȧ,f̂) = ½ (∂_ȧc,f̂); split contact graph λ̄–V‡⁺ + ghost graph = cut-1 sector of (∂c,f̂) | `analyze_general.py` |
| counterterms Q_std | from stage31 (traced gl(2) benchmark with W, W̄): per pair fields of M A_O, {A_S,O}_0, A_P; lock (L'), (D), (K) all hold; B_O = B_P = 0, no 1/ε² | `ct_tex.py` |
| counterterms Q_split | A_O = 0 and B_O = 0 on every two-letter trace (W, W̄ included); A_P, bulk: see `out/run_ct.log` | `ct_step13_operator.py` (copy of stage31 with gauge key GKEY), `out/ct_GS/` |

## Cross-checks
* Std totals = stage31 traced runs (op_*.json classes) after the colour factor −2N (single + swapped attachment):
  tr(c f̂) −4ig², Konishi 2√2ig², tr(f̂f̂) 4ig² and 4√2ig² (ψ̂ outputs / 3). The engine totals were validated
  against eq:all-16-general in stage24 (q1_density) and stage33 (T2).
* stage34/complex_rep (independent, complex R: u(2) with 2⊕2̄⊕1, su(3) with 3⊕3̄⊕1): all colour components of
  eq:all-16-general in both gauges, class(std) = class(split), W-terms exact in std only — consistent with the W-graph
  findings here.
* stage34/gauge_family: its σ = 1 baseline is the stage31 standard-gauge data used here (checkzero at σ = 1).

## Article fixes made with this stage (ch06)
* C136: (σ, t, t', t'') path, \hchg on parameter-dependent factors, Q_- preserving standard gauge, piecewise triple removed.
* lem:composite-ct-trio(2): Yukawa log = Konishi-family mixing γ(J_I) = (W̄W)^I_I J_I + 2Σ_{K,L}W̄^{IKL}W_{IKL}J_K,
  γ_Kon = 6Σγ_I J_I (from stage34/complex_rep; N=4 value 3g²N/4π²).
* eq:three-ct-two-leg: M A_O + s^(1)(A_1) − {A_S,O}_0 = A_P (one-letter 2→1 log).
* Live-text port: tabcolsep 3.0pt and the t'' wording of tab:all-16-pairs.

## Runs and resources
One process at a time, `/usr/bin/time -l` in `out/*.time`. pergraph runs 40–120 s, 80–310 MB; analysis scripts
< 200 MB; GS operator counterterms 85–860 MB. Drivers: `run_pairs.sh`, `run_ct.sh`, `run_covd.sh`.

## Notes added during the run
* **1/ε inside a graph.** Single Lorentz components of a graph (one dotted component of λ̄ or ψ̄, one V_μ) can carry
  1/ε on the f̂ pairs; after summing the components of each internal line (the physical graph) every 1/ε cancels,
  graph by graph (checked on all 33 runs). The proposition's "every graph is free of 1/ε" refers to physical graphs.
* **Split-gauge operator counterterms.** A_O = B_O = 0 on all ten two-letter traces with W, W̄ (std: Yukawa logs
  −4yȳ on Konishi etc.). The Yukawa anomalous dimensions of Q_std therefore live, in Q_split, outside the operator
  counterterm (bulk and transport); (s_0 O)^CT in Q_split computed where Q_std has A_P ≠ 0 (see `out/run_covd3.log`).
* **Order g³ (external V).** `covd_pairs.py` = stage24 `covd_check.py` with the letter pair as a parameter (and the
  source η skipped when reading odd operators). Split gauge: every box, quartic triangle and f_quad triangle is
  exactly zero at rational momenta on the pairs run. Standard gauge (stage24 run on (φ̄, f̂), this run on Konishi):
  V_− parts zero, V_+ parts with log(3/2), and the sum is **not** the naive ∂ → ∇ completion of the raw g² output;
  the covariant form is a class statement (exact terms 𝒦 of prop:gauge-dressing(1)). The per-pair exact primitive at
  order g³ in Q_std (U^(3)) was not computed.
* **Author's live text at 02:39** restructured sec4_diagrams (colour-open Konishi O_{Kon,I}^J, a subsection "all BPS
  pairs and derivative towers" with eq:all-deriv-shift, the counterterm lemma moved to sec4_costello_primer). Its
  derivative-tower formula agrees with eq:shifted-letter-momenta here; the Dirichlet moment formula was ported. Its
  letter pairing reads {ψ̂^M, φ̄_N}_hol = +i√2δ = −{φ̄_N, ψ̂^M}, {c^M, f̂_N}_hol = +4δ, opposite to ch06's
  {φ̄_I, ψ̂^J} = i√2δ, {c^A, f̂_B} = −4δ (ch06 Step 4 of prop:allentries) — a sign-convention question for the kernel
  owners; the weights here are ratios and do not depend on it.

## Final status of the order-g³ and split-gauge counterterm runs
* Order g³ (external V, projected outputs, config A rational momenta): split gauge, every graph exactly 0 on
  (φ̄,f̂), (φ̄,ψ̂), (c,f̂), (ψ̂,f̂), (ψ̂,ψ̂), (f̂,f̂). Standard gauge: Konishi (φ̄,ψ̂) every graph type 0 after the sum over
  cut placements (prop:gauge-dressing(2)); (φ̄,f̂) (stage24 run, same program) V₋ parts 0, V₊ parts with log(3/2), not
  the naive ∂→∇ completion. Not run: standard gauge on the other pairs; per-pair U^(3).
* Split-gauge (s_0 O)^CT: A_P = B_P = 0 on tr(φ̄ψ̂) (W = W̄ = 0 and with W, W̄), tr(c f̂), tr(f̂ φ̄), tr(f̂ ψ̂).
  Split-gauge bulk counterterm not computed (the GS bubble run was stopped to stay within the one-process rule).
* Peak memory: 1.40 GB (order g³ on (f̂,f̂), split gauge); all other runs ≤ 0.86 GB.
