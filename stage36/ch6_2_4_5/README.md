# Stage 36 / ch6_2_4_5 — answers to audit items Ch6-2, Ch6-4, Ch6-5

Author's request: `CLAUDE_CALCULATION_AUDIT_AND_HELP_REQUEST.md`, Part II.2 and II.4 (tags `% [CLAUDE-AUDIT: Ch6-2]`,
`Ch6-4`, `Ch6-5` in `article_current/sec4_diagrams.tex`). Common brief: `stage36/brief.md`.

## Verdicts at a glance

| item | verdict | one line |
|---|---|---|
| Ch6-2 | **corrected + completed** | A Ǩ_ε-cut graph never carries log ε (exact proper-time homogeneity: any gauge of the path, any derivative order). In Q_std the q₋q′₊ contractions give power poles in single Lorentz/spinor components only; summed over the components of each line, every cut graph is pole-free on all 9 derivative patterns. The log ε of Q_std sits in the operator counterterms (non-covariant mixing of ∂₊ into V₊λ̄ and V₊c), and eq:three-ct-two-leg holds exactly. The finite remainder equals the simplex moments of eq:all-deriv-shift attachment by attachment, and Q_std − Q_split = (Q_BV+δ_susy)U with U local carrying every log(3/2). |
| Ch6-4 | **partly completed** | Q_std order-g³ external-V graphs computed on (c,f̂), (f̂,c) (all sectors) and (f̂,f̂) (pure SYM), incl. the f₊₊⁽²⁾ triangle on the first letter (missing in stage35): all Q_split graphs vanish; on (c,f̂), (f̂,c) every Q_std graph type vanishes after the sum over cut placements; on (f̂,f̂) boxes are rational and the f₊₊⁽²⁾ triangles carry log(3/2), which cancels in the closed-word class tr(EE′V). Exact structure: G0 − GS = δ₁U⁽²⁾ (nonlinear variation of the explicit order-g² transport primitive, all log(3/2)) + κ·Cov (∂→∇ completion, itself π-exact via 𝒦(V₊,J) of eq:rosetta-K): κ = 1/2 (tr φ̄ψ̂₊), 1/4 − log(3/2) (tr c f̂), exact in both cyclic classes; tr(φ̄f̂): one class only. Open: δ₁U⁽²⁾ for (f̂,f̂) (memory), the class tr(EVE′) of tr(φ̄f̂), order-g⁴ pentagons. |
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

## Answer to audit Ch6-2 (standard-gauge derivative towers and the counterterm lock)

**What the audit text says and what holds.** The request states that in Q_std the antiholomorphic loop momenta
q₋ of ⟨V₊V₋⟩, ⟨λ₋λ̄⟩, ⟨ψ₋ψ̄⟩ contract with external holomorphic derivatives and produce "UV-divergent log ε (and
power-divergent) Ǩ_ε-cut integrals" that must cancel against higher-derivative counterterms. One part is incorrect
(log ε in cut graphs), one needs a qualification (power poles occur component-wise only), and the cancellation
holds, but entirely among the three counterterms:

1. **No cut graph ever carries log ε** (Lemma `lem:cut-scaling`, `ch6_2_lemma.tex`). With Ǩ_ε = [e^{−τ_m k²}]_{τ_m=0}^{τ_m=ε}
   and P(ε,L) = Q^GF ∫_ε^L K_τ dτ (ε-independent Q^GF: every point of the (σ,t,t′,t″) path), the Gaussian integral makes
   every term homogeneous of degree j − n − 2 in the proper times (n Wick pairs, including q′₋q′₊, j powers of Δ_τ).
   The rescaling τ_m = ε, τ_e = εu_e gives exactly ε^{−k}, k = n + 3 − E − j, times ∫_{[1,∞)^{E−1}}[f(1,u) − f(0,u)]du,
   which converges for k ≥ 1 and leaves log(E/(E−1)) at k = 0; terms with k < 0 are O(ε log ε). So a q′₋q′₊ contraction
   raises the order of a **power** pole, never produces a logarithm. Checks: `allorders.py` (asserts no log at every
   order; equals the stage12 tables at k = 0, 1 on every coefficient of every run, `cut parts cross-checked = True`);
   `check_cut_scaling.py` (21 integrals with the exact Gaussian, ε from 10⁻² to 3·10⁻⁴: fitted log ε coefficient
   ≤ 5.5·10⁻⁴ against C_k of order 10⁻¹, the poles 1/ε, 1/ε² predicted exactly, remainder → C₀).
2. **Power poles occur in single components and cancel within each graph.** Summed over the Lorentz/spinor components
   of the lines (the physical graph, per cut line and attachment), no cut graph has any pole on any of the 9 patterns
   below, in either gauge (`out/op_*`: only `eps^-0` entries). Component-level poles: on the single-attachment graph-by-graph runs (open colour, `ch62_pergraph.py`, species on every leg end): (c1, b2) G0: 36 component graphs (9 physical graphs), 32 graphs with 1/eps^1; poles after merging the components of each line: none; sum over the graphs of each cut line = 0; e.g. cut 2, lines ['c@O', 'cprime@I1'] / ['V0@I1', 'V0^ddagger@I2'] / ['V0@I2', 'V0@O']: 1/eps^1 = -85*I*b1**2*g**2/10368 - 85*b1*b2*g**2/5184 - 65*I*b1*c1*g**2/5184 - 65*b1*c2*g**2/5184 + 85*I*b2**2*g**2/10368 - 65*b2*c1*g**2/5184 + 65*I*b2*c2*g**2/5184 - 37*I*c1**2*g**2/10368 - 37*c1*c2*g**2/5184 + 37*I*c2**2*g**2/10368 x c(p1) c(p2) eta | (c1, b2) GS: 12 component graphs (3 physical graphs), no graph with a pole; poles after merging the components of each line: none; sum over the graphs of each cut line = 0 | (c, b1) G0: 36 component graphs (9 physical graphs), 16 graphs with 1/eps^1; poles after merging the components of each line: none; sum over the graphs of each cut line = 0; e.g. cut 2, lines ['c@O', 'cprime@I1'] / ['V0@I1', 'V0^ddagger@I2'] / ['V0@I2', 'V0@O']: 1/eps^1 = 11*b1*g**2/864 - 11*I*b2*g**2/864 + 7*c1*g**2/864 - 7*I*c2*g**2/864 x c(p1) c(p2) eta | (c, b1) GS: 12 component graphs (3 physical graphs), no graph with a pole; poles after merging the components of each line: none; sum over the graphs of each cut line = 0 | (g, b1) G0: 58 component graphs (15 physical graphs), 24 graphs with 1/eps^1; poles after merging the components of each line: none; sum over the graphs of each cut line = 0; e.g. cut 2, lines ['bar_phi@O', 'phi@I1'] / ['V0@I1', 'V0^ddagger@I2'] / ['V0@I2', 'V0@O']: 1/eps^1 = 11*b1*g**2/864 - 11*I*b2*g**2/864 + 7*c1*g**2/864 - 7*I*c2*g**2/864 x bar_phi(p1) c(p2) | (g, b1) GS: 24 component graphs (7 physical graphs), no graph with a pole; poles after merging the components of each line: none; sum over the graphs of each cut line = 0
3. **The logarithms are those of the counterterms** and lock among themselves, eq:three-ct-two-leg:
   Q_BV A_O + s⁽¹⁾(A₁) − {A_S, O}₀ = A_P, with no contribution of the cut graphs (by 1). A_O ≠ 0 on every derivative
   pattern: the non-covariant ∂₊ of the letter mixes logarithmically into V₊λ̄ and V₊c (V₊φ̄ for (φ̄, f̂)); A₁ = 0,
   B_O = B₂_O = B_P = B₂_P = 0 (no power counterterm).

**Computation.** Operators tr(∂^{m₁}X ∂^{m₂}Y), (X,Y) ∈ {(φ̄, ψ̂₊), (c, f̂), (φ̄, f̂)}, (m₁,m₂) ∈ {(1,0), (0,1), (1,1)}
(the (1,1) case with D₁ on X and D₂ on Y), plus the (0,0) baselines; every field on every line and leg, both
attachments, three cut lines, quartic and 2→1 bubbles; unmarked graphs for O^CT and A₁; bubbles of s₀O with a
spectator for (s₀O)^CT; bulk A_S, B_S and the finite QME-restoring F₁ from stage31 `step0_bubbles_matter.json`.

| pair | cut-graph poles (line sums) | A_O fields | A_P fields | (L) | (D) 1/ε | (D2) 1/ε² | {F₁,O} = 0 | class G0 = GS | G0 − GS = M U | simplex att1, att2 |
|---|---|---|---|---|---|---|---|---|---|---|
| (φ̄, D1ψ̂₊) | none | Vλ̄₁, Vλ̄₂, λ̄₁V, λ̄₂V | cλ̄₁, cλ̄₂, λ̄₁c, λ̄₂c | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓, ✓ |
| (D1φ̄, ψ̂₊) | none | Vλ̄₁, Vλ̄₂, λ̄₁V, λ̄₂V | cλ̄₁, cλ̄₂, λ̄₁c, λ̄₂c | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓, ✓ |
| (D1φ̄, D2ψ̂₊) | none | Vλ̄₁, Vλ̄₂, λ̄₁V, λ̄₂V | cλ̄₁, cλ̄₂, λ̄₁c, λ̄₂c | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓, ✓ |
| (c, D1f̂) | none | Vc, Vλ̄₁, Vλ̄₂, cV, λ̄₁V, λ̄₂V | cc, cλ̄₁, cλ̄₂, λ̄₁c, λ̄₁λ̄₂, λ̄₂c, λ̄₂λ̄₁ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓, ✓ |
| (D1c, f̂) | none | Vc, Vλ̄₁, Vλ̄₂, cV, λ̄₁V, λ̄₂V | cc, cλ̄₁, cλ̄₂, λ̄₁c, λ̄₁λ̄₂, λ̄₂c, λ̄₂λ̄₁ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓, ✓ |
| (D1c, D2f̂) | none | Vc, Vλ̄₁, Vλ̄₂, cV, λ̄₁V, λ̄₂V | cc, cλ̄₁, cλ̄₂, λ̄₁c, λ̄₁λ̄₂, λ̄₂c, λ̄₂λ̄₁ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓, ✓ |
| (φ̄, D1f̂) | none | Vφ̄, φ̄V | cφ̄, λ̄₁φ̄, λ̄₂φ̄, φ̄c, φ̄λ̄₁, φ̄λ̄₂ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓, ✓ |
| (D1φ̄, f̂) | none | Vφ̄, φ̄V | cφ̄, λ̄₁φ̄, λ̄₂φ̄, φ̄c, φ̄λ̄₁, φ̄λ̄₂ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓, ✓ |
| (D1φ̄, D2f̂) | none | Vφ̄, φ̄V | — | — | — | — | ✓ | ✓ | ✓ | ✓, ✓ |
| (φ̄, ψ̂₊) | none | 0 | — | — | — | — | ✓ | ✓ | ✓ | —, — |
| (c, f̂) | none | Vc, Vλ̄₁, Vλ̄₂, cV, λ̄₁V, λ̄₂V | — | — | — | — | ✓ | ✓ | ✓ | —, — |
| (φ̄, f̂) | none | Vφ̄, φ̄V | — | — | — | — | ✓ | ✓ | ✓ | —, — |

(L), (D), (D2): the three components of eq:three-ct-div-lock (log ε, 1/ε, 1/ε²), exact; "—": (s₀O)^CT not run for the
(0,0) baselines (they are stage31's). For (D₁φ̄, D₂f̂) the bubbles of s₀O exceed the 1.45 GB cap even in eighths of
the colour sum (killed at 1.5 GB, `out/guard.log`), so its lock is **not evaluated**; its cut graphs, O^CT, class,
transport and simplex checks are done.

**Explicit counterterms** (spinor components, all patterns: `out/ch62_tables.md`). Example, Konishi with one derivative,
tr(φ̄ ∂₊₁ψ̂₊) in the u(2) benchmark (coefficient of log ε, units g²/16π², k = momentum of the field):

    A_O = 2√2 [ (k_V + k_λ)_{+2} V_{+1} λ̄_1 − (k_λ)_{+1} V_{+1} λ̄_2 − (k_V)_{+1} V_{+2} λ̄_1 ]
        = 2√2 i [ V_{+1} (∂_{+ȧ} λ̄^ȧ) + λ̄_1 f^{(1)}_{++} ]        (ε^{12} = +1, ∂ ↔ ik)

i.e. A_O(tr(φ̄∂_{+ċ}ψ̂₊)) = 2√2 i g² tr(V_{+ċ}∂_{+ȧ}λ̄^ȧ + λ̄_ċ f_{++}): the non-covariant derivative of the Konishi current
mixes with the gauge-variant partner whose Q_BV-variation gives the c λ̄ terms of A_P + {A_S, O}₀.

**Finite remainder = simplex moments.** For each attachment the class of s₁O (π on both legs, holomorphic momenta)
equals i^{m₁+m₂}⟨f⟩_{R₁} times the (0,0) class, with f the product of (1−r₁)p_{1,+} + (1−r₁−r₂)p_{2,+} (derivatives of X)
and r₁p_{1,+} + (r₁+r₂)p_{2,+} (derivatives of Y), exchanged for the second attachment — e.g. i⟨f⟩ = i(2b+c)/3 for one
derivative on X, i²⟨f⟩ = −(2b₁b₂ + 5b₁c₂ + b₂c₁ + 2c₁c₂)/12 for D₁ on X and D₂ on Y (b = p_{1,+}, c = p_{2,+}). The class is the same in G0 and GS,
free of log(3/2), and R_G0 − R_GS = M U with U = K(R_G0 − R_GS) local (tensor homotopy), all log(3/2) inside U.

**Discrepancies with the author's text.**
* Audit request Ch6-2 and the comment `% [CLAUDE-AUDIT: Ch6-2]` (sec4_diagrams.tex after lem:simplex-sectors): "producing
  UV-divergent log ε Ǩ_ε sub-integrals" should read "producing power poles ε^{−k} in single components of the cut
  graphs, which cancel in the sum over the components of each line; no Ǩ_ε-cut graph carries log ε (Lemma
  lem:cut-scaling); the logarithms of Q_std at (m₁,m₂) ≥ 1 are the non-covariant operator counterterms A_O and obey
  eq:three-ct-two-leg". Insert `ch6_2_lemma.tex` + `ch6_2.tex` at that place.
* lem:simplex-sectors(2) is correct as stated (holomorphic numerators); its proof's "zero UV divergences" uses
  ε_{++} = 0, which is unavailable in Q_std — Lemma lem:cut-scaling is the statement that covers Q_std.
* eq:three-ct-div-lock is correct; at derivative order its log component has zero right-hand side (Lemma
  lem:cut-scaling), so it reduces to eq:three-ct-two-leg (with s⁽¹⁾(A₁) = 0 on all patterns here).

**Konishi with W, W̄** (adjoint benchmark with W = y tr φ³/3, W̄ = ȳ tr φ̄³/3; `out/op_G0_g1_be{,2}_matter.json`, `out/ch62_analysis_g1_be{,2}_matter.json`): at (1,0) and (1,1) the cut graphs (including the W W̄ triangle) have no pole; A_O adds the Yukawa logarithm on φ̄ψ₊ (e.g. −2i yȳ b₊₁ φ̄(p₁)ψ₊(p₂)-type terms at (1,0)) to the gauge mixing V₊λ̄; A_P adds F φ̄; (L), (D), (D2) and {F₁,O} = 0 hold exactly.


## Answer to audit Ch6-4 (order-g³ gluon legs on (f̂_A, f̂_B) and (c^A, f̂_B) in Q_std; covariant completion; U⁽³⁾)

**Verdict: partly completed.** Object: the planar two-site density of two adjacent letters X(k₁)Y(−k_last) of a single-trace
word (the set-up of stage24 `covd_check.py` / stage35 `covd_pairs.py`, reused), outputs E (p₁), E′ (p₂) projected by π,
V_μ (p₃) raw, V in the three boundary positions left (VEE′), middle (EVE′), right (EE′V); graphs: boxes, triangles with
a quartic vertex, and the triangle of f₊₊⁽²⁾ = (g/2)C V₊V₊ on Y **and on X** (the X-side triangle was missing in
`covd_pairs.py`, needed whenever X = f̂). Every graph to all orders in 1/ε (allorders), configuration A (numerical
momenta). Script `ch64_gauge3.py`, outputs `out/ch64_*.json`; closed words `ch64_closed.py`.

**(1) Q_split.** Every order-g³ graph is exactly zero on (c,f̂), (f̂,c), (f̂,f̂) (and on (φ̄,f̂), (f̂,φ̄), (φ̄,ψ̂₊), (ψ̂₊,φ̄)),
including both f₊₊⁽²⁾ triangles — prop:gauge-dressing(2) confirmed on these pairs.

**(2) Q_std, per graph.** No graph has a pole after the sum over the components of its lines; V₋ components vanish.
* (c, f̂) and (f̂, c) (all sectors, adjoint matter): **every graph type vanishes** after summing its three cut placements,
  in all three positions (boxes, quartic triangles, f₊₊⁽²⁾ triangle) — as for O_Kon in prop:gauge-dressing(3)(a).
  Order-g² class: (c,c) with D = i g²/2 per ε(b,c) (both orders).
* (f̂, f̂) (pure SYM, `--pure`): quartic triangles vanish; boxes are rational (the log(4/3) cancels in the sum over cut
  placements), e.g. middle position, V₊ components (V₊₁, V₊₂): (c,f̂): (5/84, 1/18) g³, (f̂,c): (1/60, −1/16) g³;
  f₊₊⁽²⁾ triangles carry log(3/2): left (X-side), (c,f̂): ((5/14)L − 5/42, L/3 − 1/9) g³ (box included), and the right
  (Y-side) values are their negatives, so the class tr(E E′ V) (left + right) of the closed word tr(f̂f̂) **vanishes**
  and the class tr(E V E′) is rational. Order-g² class: (c,f̂) −ig²/2, (f̂,c) +ig²/2 per ε(b,c).
* Comparison with the naive ∂→∇ completion of the order-g² class (as stage35 found for (φ̄,f̂)): **not equal graph by
  graph or position by position** on any of these pairs (`comparison (*)` in the JSON files).

**(3) Exact primitive.** U⁽²⁾ := K(R⁽²⁾_G0 − R⁽²⁾_GS) (tensor homotopy of the raw order-g² planar density, all fields on
both legs; checked M-closed difference, zero class, M U⁽²⁾ = difference, at the split momenta (p₁+p₃, p₂) and
(p₁, p₂+p₃)); δ₁U⁽²⁾ := {S⁽³⁾, U⁽²⁾}: one leg split by the cubic vertex into V(p₃) and a letter in the planar order of the
position. Position by position G0 − GS ≠ δ₁U⁽²⁾: the remaining terms are U⁽²⁾ acting on s₀(XY) with one letter of s₀(XY)
outside the loop (the matches appear with E ↔ E′ exchanged in the left and right positions), which telescope between
neighbouring pairs of a word. Summing the two gaps of the closed words (`out/ch64_closed_*.json`):

| closed word | Σ gaps (G0 − GS) − Σ gaps δ₁U⁽²⁾ | holds in |
|---|---|---|
| tr(φ̄ψ̂₊) (Konishi) | (1/2)·Cov⁽³⁾ | both cyclic classes, all V components (exact) |
| tr(c f̂) (G0 graphs = 0) | (1/4 − log(3/2))·Cov⁽³⁾ | both cyclic classes (exact) |
| tr(φ̄ f̂) | (3/8 − (5/4)log(3/2))·Cov⁽³⁾ in tr(EE′V); in tr(EVE′) the rational part is (3/8)Cov⁽³⁾ and a log(3/2) remainder is left | one class |
| tr(f̂ f̂) (pure) | δ₁U⁽²⁾ not evaluated (raw order-g² density of (f̂,f̂) exceeds 1.45 GB) | — |

Cov⁽³⁾ is the ∂→∇ completion of the order-g² class of the closed word. By eq:rosetta-K, s₀𝒦(V₊,J) = −(∂c)(∂J) −
2λ̄(∇J) to all orders, and with π λ̄ = −½∂c its order-g² projection vanishes while its order-g³ projection is the
∇-completion of the J-factor (the ∇ on the ∂c factor is exact through ∇c = −s₀V₊). So κ·Cov⁽³⁾ is a class-zero exact
term at the projected level, and on Konishi and tr(c f̂):

    R_std ≡ Cov + s₀( U⁽²⁾ + κ′𝒦(V₊,J) )   (projected letters, through order g³),   U⁽³⁾ = κ′ (g/2) C^B_{AE} V₊^A V₊^E J_B,

with every log(3/2) of the raw Q_std output inside δ₁U⁽²⁾ and κ. This is the covariant completion at class level; the
identification of κ·Cov⁽³⁾ with s₀(κ′𝒦)⁽³⁾ is derived from eq:rosetta-K, not separately evaluated on the engine.
For tr(φ̄ f̂) the class tr(EVE′) keeps a log(3/2) remainder, which we attribute to the graphs outside the two-site
densities (the loop through both V₊ of f₊₊⁽²⁾ with φ̄ outside the loop), not computed here.

**Not done.** Order-g⁴ (two external V, pentagons); δ₁U⁽²⁾ and the closed-word identity for (f̂,f̂); the one-letter
f₊₊⁽²⁾ loops. Discrepancy with the author's text: prop:gauge-dressing(3) presents the Q_std three-leg graphs as
assembling ∂→∇ graph-wise "in the 2:1 coboundary ratio"; on (c,f̂), (f̂,c), (f̂,f̂), (φ̄,f̂) the graphs do not reproduce the
∂→∇ completion graph by graph or position by position; the statement holds at class level, through δ₁U⁽²⁾ plus a
multiple of the π-exact term s₀𝒦, as above (fragment `ch6_4.tex`, Proposition prop:g3-fieldstrength).


## Answer to audit Ch6-5 (pure-contact cycles with m ≥ 3 cubic vertices)

**Verdict: completed — a self-contained algebraic proof, checked on the explicit tables two ways.**
(`ch6_5.tex`: Lemma `lem:contact-matching`, Figure `fig:contact-matching`.)

*Statement.* The contact propagator P_ac(ε,L) = Δ_{ε,L}P_ac,0 joins two letters x, y exactly when ω(P_ac,0 x, y) ≠ 0, so
both ends lie in supp P_ac,0, which by eqs. (h0-chiral), (h0-vector) is the set of 11 letters
{ψ₋, φ^‡, F, F̄, ψ^{‡+}, λ̄_ȧ, V^{‡+ȧ}, D, λ^{‡+}, B′, c′^‡}, with the 7 pairings ⟨ψ₋,φ^‡⟩, ⟨F,F̄⟩, ⟨F,ψ^{‡+}⟩,
⟨λ̄,V^{‡+}⟩, ⟨D,λ^{‡+}⟩, ⟨λ^{‡+},λ^{‡+}⟩, ⟨B′,c′^‡⟩. (1) Every monomial of S_int (eqs. (5.2)–(5.5), any (g, R, W, W̄))
contains at most one letter of supp P_ac,0; the quartic monomials contain none. (2) No BPS letter c, φ̄, ψ̂₊ = ψ₊ − i√2 F̄^‡,
f̂ = f₊₊ + 2iκλ^{‡−} (with its nonlinear tail and any ∇₊ derivatives) contains one. Hence in every bare Q_split graph
each vertex meets at most one contact line: the contact lines form a **matching** (each vertex has contact-degree ≤ 1,
so the "directed im P_ac,0 → vertex graph" has no path of length 2, let alone a cycle). A cycle through m cubic
vertices with one K_L line has m − 1 consecutive contact lines; for m ≥ 3 two of them meet at a vertex, and the graph
vanishes identically at every (ε, L), before integration, for every colour structure and derivative order.

*Checks.*
* (A) article tables by hand (`ch65_pac_cycles.py`, part A): supp P_ac,0 and the 7 pairings read off eqs. (h0-chiral),
  (h0-vector); the 35 monomial types of (5.2)–(5.5) transcribed with their letters: max number of supp letters per
  monomial = 1.
* (B) engine: the contact edges are read off the engine propagator with gauge-fixing matrix DATA['h'] (and
  GS = GH + q² h is confirmed edge by edge): 21 component edges, end set = the article's 11 letters (V^{‡+} appears through
  its four μ-components, a conservative over-count); all cubic monomials for all 64 gl(2) colour assignments of the
  vertex (5760 monomials, all sectors incl. W, W̄) and all quartic monomials (4536): max 1 resp. 0 supp letters
  (`ch65_species.py`: the species list, including the three gauge-fixing-shifted vertices g D c c′, g ξV λ̄ c′,
  g V c c′ of the engine's coordinates, which carry D, λ̄ and none); BPS letters (iota columns with D₊ derivatives):
  no supp letter.
* (C) explicit contractions (`ch65_pac_cycles.py`, part C): m = 2: 4 colour assignments with all vertices nonzero, 0 nonzero (K_L, P_ac, …, P_ac) contractions; m = 3: 3 colour assignments with all vertices nonzero, 0 nonzero (K_L, P_ac, …, P_ac) contractions, first contact contraction P_ac(v₁v₂) nonzero in 3; m = 4: 3 colour assignments with all vertices nonzero, 0 nonzero (K_L, P_ac, …, P_ac) contractions, first contact contraction P_ac(v₁v₂) nonzero in 3. End sets, article vs engine: agree = True.

*Discrepancy with the author's text.* The proof of thm:bridge-bare(1) and of prop:quartic-vertex-check(2) lists
"im P_ac,0 = span{c′, D′, λ̄′, ψ′₋, F̄^‡ − i√2ψ₊, F^‡}" as the letters entering vertices; the relevant set is the
**support** of P_ac,0 (both ends of a contact line lie in it), eq. (pac-support) of `ch6_5.tex`, which differs from that
span (it contains φ^‡, ψ^{‡+}, F̄, V^{‡+}, λ^{‡+}, B′, c′^‡ and not c′, F̄^‡ − i√2ψ₊, F^‡). The conclusion (≤ 1 per cubic
monomial) is correct for the support. The sentence "since each acyclic cubic vertex has ≤ 1 P_ac,0-endpoint, no cycle
of ≥ 3 vertices can form through P_ac" should cite Lemma lem:contact-matching. Scope note (footnote in `ch6_5.tex`):
bilinear counterterm vertices with two supp letters (e.g. D D) are outside the lemma; the bare graphs of thm:bridge-bare
contain S_int vertices only.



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
