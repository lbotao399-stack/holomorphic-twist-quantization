# Stage 34 / abelian — gap 3: reductive gauge algebras (U(1) factors, Fayet–Iliopoulos terms, kinetic mixing)

Brief: `stage34/brief.md`, item 3. Draft: `abelian.tex` (+ `abelian_computation.tex`, generated `abelian_tables.tex`),
standalone build `main_abelian.tex` → `main_abelian.pdf`. Scripts and outputs below. Nothing in `article_rewrite/` was
edited; nothing committed.

**Conventions (C135, author's rule of 2026-12-02).** All formulas in this README and in `abelian.tex` use
∇_μ = ∂_μ − igV_μ, δV = −∇c, δφ = −igc^A t_A φ, s c = +(g/2) C c c, ∇φ = ∂φ − ig q V φ for a U(1) of charge q, and
S_L/S_R spin generators (no σ^{μν}). The engines (stage23/24/31) use C111. **Conversion: C111 → C135 is g ↦ −g in every
formula**: terms even in g (all g² entries of the kernel, λ̄ = −½∂c, the Konishi coefficient) are unchanged; terms odd in g
(the g·W̄ entries of eq:all-16-general, the D-tadpole and FI counterterm, the gC VVV term of Ω^anom) flip sign. The engine
comparison (`ab_article.py`) is done entirely in C111: the engine (C111) against the C111 form of eq:all-16-general, i.e.
the kernel now printed in article_rewrite/ch03 (already converted to C135 by the polishing agents: +4√2g W̄t, −4√2g tW̄,
−2ig tW̄ entries) with g ↦ −g. Table ab:tab-kernel of the draft and every formula below are C135.

## 1. Where the article uses semisimplicity, and what replaces it (theory, status)

g = g_ss ⊕ a, a = u(1)^k, invariant form κ = κ_ss ⊕ K (K_ab = kinetic matrix incl. mixing), abelian charges
t_a ∈ End_g(R) (diagonal, (t_a)^I_J = q_{a,I} δ), FI parameters ζ ∈ a*, a_0 := ker(t|_a) (free abelian factors).

| place (article_rewrite, label) | what semisimplicity gives | reductive statement | status |
|---|---|---|---|
| ch06 cut formula (`eq:check-Keps-derivation`, "Laplacian terms… vanish for semisimple g") and ch04 primer | Δ_ε S_int tadpoles tr_R(t_A)K_ε(0)c^A, C^B_{BA}K_ε(0)c^A vanish | vanish for **every compact g**: C^B_{BA} = tr ad = 0 (unimodular); matter terms cancel pairwise φ/φ̄, F/F̄, ψ/ψ̄ and bosons/fermions, for every R | proved (Lemma ab:lem-tadpole(1)) |
| ch06 Konishi selection rule (`subsec:konishi`, "bubble … carries tr_R(t_A)=0") | 2→1 bubble on φ̄ψ̂ vanishes | vanishes by the **twisted degree**: output would need tdeg 2, adjoint letters have tdeg ≤ 1 | proved (Lemma ab:lem-tadpole(3)); engine: all B1 bubbles zero |
| ch06 `thm:bridge-bare` ("for semisimple g") | split-gauge tadpoles/bubbles vanish | holds for compact g: ⟨φφ̄⟩_split = 0 kills the D-tadpole; K_L tadpoles cancel as above; FI vertex decouples | proved |
| App C `lem:enum` ((g*)^g = 0), `thm:def`(1) Step 2 ([g,g]=g, Whitehead H²(g,g)=0, H¹(g,End R)=0) | H^{-2}=0; H^{-1}=Stab_f(W̄); H^0 = W_marg/f·W̄ | **H^{-2} ≅ a_0; H^{-1} ≅ Hom(a,a_0) ⊕ Stab_f(W̄)/t(a); H^0 ≅ W_marg/f·W̄ ⊕ Hom(a,f)^{W̄}/t∘End(a) ⊕ Hom(Λ²a,a_0)** (charge deformations; non-abelian brackets of free U(1)s) | proved (Theorem ab:thm-def) |
| ch07 `thm:comparison`(2) | matched coupling W̄(ħ) | matched data (W̄(ħ), τ(ħ), λ(ħ)); τ_n ∈ ker(linearized anomaly); counterterms can set τ(ħ)=λ(ħ)=0 | proved (Cor. ab:cor-match) |
| ch07 `thm:transfer`(2) ("g semisimple in (2)") | anomaly criterion κ^R_(ABC)=0 | same criterion read on all of g; adjoint wheel tr ad³ = 0 for any compact g; wheel class injective for abelian components | proved (Theorem ab:thm-anom) |
| ch07 `thm:physical-existence-full` Step 3 (Brandt, semisimple list), Step 4 (Adler–Bardeen), Step 5 (MPW stability) | anomaly candidates = chiral d_ABC only; couplings (g, W, W̄) | Brandt §7 adds (7.9)–(7.11) [free U(1)s], (7.13)/(7.23) [C^{[a}D^{b]}, dim 2], (7.30) [dim 1], (7.15) [C^a × SUSY invariants]; all excluded; couplings (g_ss, K, ζ, q-deformations, W, W̄) | proved in the massless marginal sector, except the completion terms of the D-term members of (7.15), which are sketched (see §4) |
| ch07 `prop:one-loop-wbar`, Fig. `fig:one-loop-wbar`(c) ("vanishes because g is semisimple") | one-point loop with single adjoint index | the one-point loop is the D^a tadpole, attached by a D line at zero momentum: zero in Costello's regularization; Casimir identity Σ_{i<j}Ω_ij W̄ = −½Σ C^(i) W̄ holds with κ^{-1} = κ_ss^{-1} ⊕ K^{-1} | proved |
| ch01 intro "any compact semisimple gauge algebra" | — | "any compact reductive gauge algebra" | wording |
| ch09 (N=4; Whitehead for su(4)_R etc.) | — | not affected (N=4 with U(N): the free U(1) decouples) | n/a |

## 2. The new couplings and their twist (proved)

* **FI term** ζ_a∫D^a. With s λ_+^a = −D^a + i f_{+−}^a (abelian; f_{+−} total derivative):
  ζ_a∫D^a = s(−ζ_a∫λ_+^a) + total derivative. S is linear in λ^{‡+}_a, so
  **S_{K,ζ}(φ,φ^‡) = S_{K,0}(φ,φ^‡)|_{λ^{‡+}_a → λ^{‡+}_a − ζ_a}**: a constant antifield shift. In the twist, ζ∫D = ζ∫D' with
  D' the contractible partner of λ_+ (Table contractible-pairs), so π_∞(ζ∫D) = 0 and T_twist(S_{K,ζ}) ≃ T_twist(S_{K,0}).
  **Twisted theory: Q-exact, no deformation.** Untwisted (ξ, ξ̄ ghosts): s_ext∫λ produces ξ∫D, so ζ is a genuine coupling.
* **Kinetic mixing** χ_ab: Ψ_χ = ∫[(i/2)χ_ab f_{++}^a λ_−^b − ½χ_ab(D^a + i f_{+−}^a)λ_+^b] (κ-part of Ψ_tw) gives
  sΨ_χ = −χ_ab∫[¼f^a f^b − iλ̄^aσ̄∂λ^b − ½D^aD^b] + (1/8)χ_ab∫εff. **Twisted: exact**; the holomorphic theory sees t_a only.
  Stronger, in Costello's standard gauge: the linear symplectomorphism Φ_M (M^tM = K) maps (K, t_a, ζ) to (1, t_b(M^{-1})^b_a, ζM^{-1}),
  preserves the gauge fermion c'_a(∂V^a + iD^a) and K_t, and intertwines the quantizations at finite ε, L. In the letters
  (c^a, f̂_a := K_ab f_{++}^b + 2iλ^{‡−}_a, φ̄, ψ̂_+) every s_n is the same function of t_a for every K.
* **Abelian θ-terms**: total derivatives, zero in O_loc.

## 3. Perturbation theory with an FI term (proved)

* Costello regularization keeps the D zero mode out of every line: P(ε,L)(k) = Q^GF(k)D_{ε,L}(k), D_{ε,L}(0) = L − ε, and
  Q^GF(0) has **no entry in the rows/columns of D, D^‡** (standard gauge: only V^‡→V, c^‡↔c', φ^‡↔φ̄; split gauge: Q^GF(0) = 0)
  — checked from the engine's matrices (`fi_check.py` → `out/fi_check.json`). Along the t′-path the contact ⟨D, λ^{‡+}⟩ is
  nonzero at k = 0, but λ^{‡+}_a occurs in no interaction vertex (C^a_{BC} = 0).
* Hence **S_ζ[L] = S[L] + ζ_a∫D^a exactly** (all orders in ħ, exactly in ζ), the QME of S_ζ[L] is that of S[L]
  ({∫D^a, S[L]}_L = ∫δS[L]/δD^‡_a = 0: D^‡_a occurs only in the S_susy two-point term −iξσ^μ(∂_μλ̄^a)D^‡_a, zero at zero momentum), counterterms are ζ-independent, and **ŝ, every s_n, Q_n and the
  pages are ζ-independent** (Proposition ab:prop-inert). No ζ in s_1: no one-point vertex survives, tadpole graphs with the FI
  vertex vanish.
* Other schemes: in DR the D line is a momentum-independent contact, so ζ inserts the masses m²_I on scalar lines; an insertion
  lowers the superficial degree of a (at most log-divergent) two-site triangle by two, leaving no pole for the Dirac-delta cut:
  the BMHV kernel is ζ-independent too (power counting; remark, not computed). In every scheme the pages are ζ-independent
  (FI is a canonical transformation in the twist).
* D-tadpole (standard gauge, C135, with ∂_P(φ̄_Jφ^I) = ⟨φ^Iφ̄_J⟩ = δ D_{ε,L}):
  S_{int,1}[L] ∋ g tr_R(t_a)(1/16π²)(1/ε − 1/L)∫D^a → FI counterterm −ħ g tr_R(t_a)/(16π²ε)∫D^a, effective
  ζ_a[L] = ζ_a − ħ g tr_R(t_a)/(16π² L) (power running; FNPRS 1981). Needed iff Σ_I q_{a,I} ≠ 0 (the mixed U(1)–gravity
  trace). Zero in the split gauge. Harmless for the QME and s_n by the inertness.
* Vacuum: V_D = ½(ζ + gφ̄tφ)K^{-1}(ζ + gφ̄tφ), masses at the origin m²_I = g(K^{-1})^{ab}ζ_a q_{b,I} (one sign tachyonic);
  true vacua: Higgs branch g φ̄t_aφ = −ζ_a, or SUSY breaking (Fayet). **Decision: the article's statements hold as formal
  perturbation theory around φ = 0, with ζ_a a coupling of weight 2 in the interaction (like a superpotential mass), and
  the expansion in ζ terminates at first order at every finite L.** The D zero mode is integrated only at L → ∞, where ζ
  selects the vacuum; ŝ, s_n, Q_n and pages are local and ζ-independent. Twisted picture: ζ is the GIT stability parameter
  of crit(W̄)/G_C (Kempf–Ness/King), a global datum invisible in the formal neighbourhood of γ = 0. Expanding around the
  Higgs vacuum is a massive setup outside the article's weight grading (not treated).

## 4. Anomalies in BV form (proved)

* Twisted tower nonempty ⇔ κ^R_(ABC) = ½tr_R(t_A{t_B,t_C}) = 0 for **all A, B, C ∈ g**: G_ss³: tr_R(t_(A t_B t_C)) = 0;
  U(1)³ incl. mixed U(1)_aU(1)_b²: Σ_I q_{a,I}q_{b,I}q_{c,I} = 0; U(1)_a–G_ss²: tr_R(t_a t_B t_C) = 0; U(1)²–G: automatic.
  One-loop obstruction = r^(1) κ^R_(ABC) Ω^anom (eq:Omega-anom-explicit with d = κ^R; cubic gCVVV term in C135 sign; absent
  on abelian components); twisted image = wheel class ∫Ω∧[κ^R c∂c∂c]_(0,2), injective for every nonzero symmetric κ^R.
  The gaugino never contributes (tr ad³ = 0; abelian ad = 0). Tr Q_a (mixed gravitational) is not a gauge anomaly in flat
  space; it is the coefficient of the FI counterterm.
* Generalized Konishi (from the kernel): Q_1(φ̄_I m^I_J ψ_+^J) = (i√2 g²/16π²) tr_R(m t_A t_B) λ̄^A λ̄^B for m ∈ f. m = 1:
  Konishi; **m = t_c: the U(1)_c current multiplet is Q-closed at one loop iff κ^R_(cAB) = 0** — the SUSY descendant of the
  gauge anomaly.
* Extra abelian candidates of Brandt §7 (verified in the PDF, pp. 18–21): (7.9)–(7.11) need abelian factors with neutral
  matter → those fields are in no vertex → coefficients 0. (7.23) [constant member of (7.13), k_[ab](−iC^aDλ^b + …), dim 2] and (7.30) [dim 1]:
  excluded by power counting (massless marginal sector: O_{n+1} is dimension 4; ζ inert). The Noether members of (7.13),
  k_[ab]C^aV^b_μ j^μ_m (dim 4, two abelian factors), restrict at ξ^- to the holomorphic class ∫Ω∧[m_ab c^a c^b γβ]; the
  holomorphic one-loop obstruction is a wheel, and a wheel is purely gauge or purely matter (a β-line cannot end on a b c c
  vertex), so its external legs are all c: contents (c,c,γ,β) and (c,γ,γ,γ) never occur ⇒ these coefficients vanish. (7.15) [C^a × SUSY invariants]:
  modulo trivial terms = C^a × chiral F-terms P_a(Φ) + C^a × antichiral F-terms P̄_a(Φ̄) + abelian chiral anomalies; the
  ξ^- restriction maps C^aP̄_a to ∫Ω∧[c^a P̄_a(γ)] (exact iff P̄_a = τ_a·W̄) and the holomorphic obstruction is the wheel
  alone ⇒ removed by a charge-deformation counterterm; the conjugate (Q̄_+̇) twist does the same for P_a. The D-term members
  C^a D²D̄²(Φ̄ m_a Φ) reduce to F-terms of m_a·W, m_a·W̄ because the rescaling generator N_m = ∫(φ^‡mφ + ψ^‡mψ + F^‡mF) + barred
  has s_ext N_m = c·D-term(Φ̄mΦ) + F-terms(m·W, m·W̄), c ≠ 0 (variation of the action under the rescaling); **sketched step:** the terms carrying s_ext C^a (ξσξ̄V, translation
  ghosts) that complete the cocycle are asserted, not written out.
* Example (i): U(1), (S, φ_+, φ_−), charges (0, 1, −1): Σq = Σq³ = 0, no FI counterterm. The classical charge deformation
  τ = (−2, 1, 1) (with W̄ = ȳ S̄φ̄_+φ̄_−) has linearized anomaly 3Σq²τ = 6 ≠ 0 → obstructed; quantum charge-deformation space 0.

## 5. Q_1 for reductive g (proved + computed)

**Statement (Theorem ab:thm-q1).** The class of s_1 on every pair of letters is eq:all-16-general with the structure
constants and generators of the reductive g; **no ζ-dependence, no K-dependence** (in the letters c^a, f̂_a lower), **no new
term**. On abelian indices C^a_{BC} = C^A_{aC} = 0, (t_a)^I_J = q_{a,I}δ: every term with an internal gauge line and an abelian
external index vanishes; matter-line terms become charge-weighted (Table ab:tab-kernel in the draft, C135 signs).
U(1) Konishi: Q_1(φ̄_Iψ_+^I) = (i√2g²/16π²)(Σ_I q_{a,I}q_{b,I}) λ̄^a λ̄^b + (g_ss terms); cross terms vanish (tr_R(t_a t_B) = 0).
In the `u1` truncation (tr_R(t_{E00}t_{E00}) = tr_R(t_{E11}t_{E11}) = 2, tr_R(t_{E00}t_{E11}) = −2):
Q_1(tr φ̄ψ_+) = (i√2g²/16π²)·2·(λ̄^{00} − λ̄^{11})_ȧ(λ̄^{00} − λ̄^{11})^ȧ — the photino of the decoupled u(1)_tr drops out.
Gauge-current descendant: Q_1(φ̄ t_c ψ_+) = (i√2g²/16π²) tr_R(t_c t_A t_B) λ̄^Aλ̄^B = 0 iff κ^R_(cAB) = 0 (here: adjoint, vanishes).
Abelian glueball: Q_1(f_{++}^a f_{++}^b)|_{two letters} = −(i√2g²/4π²)(K^{-1})^{ac}(K^{-1})^{bd}Σ_I q_{c,I}q_{d,I}(∇_+ψ_+^I)(∇_+φ̄_I)
(the C_2(g) term is absent on a).

**Computation (Costello heat kernel, standard gauge G0 and split gauge GS, exact).** Engine: stage31 `ol_engine.py`
(stage23/24 manuscript action, gl(N) double line), all four sectors (g, y, ȳ formal). Reductive theories are realized as
**consistent truncations**: for h ⊂ gl(N) spanned by matrix units, set every vector-multiplet field/antifield with colour ∉ h
to zero → the BV action of gauge algebra h with matter gl(N)|_h. Graphs = the gl(N) graphs whose vector lines carry colours in
h. `ab_kernels.py` computes each two-site graph resolved by the colour K and multiplet ('v'/'c') of the line k2 between the
two cubic vertices, for the single attachment X(k1)Y(−k3) with fixed external colours; models are sums over allowed lines:

| model | gauge algebra | matter |
|---|---|---|
| `full2` | gl(2) | adjoint (control: reproduces stage24/31/33) |
| `u1` (theory (i)) | u(1) ⊕ u(1)_tr = span(E00, E11) ⊂ gl(2) | φ01, φ10 charges ±1, two neutral singlets φ00, φ11; W̄ ∋ ȳ(φ̄00+φ̄11)φ̄01φ̄10 |
| `full3` | gl(3) | adjoint (control) |
| `su2u1` (theory (ii)) | su(2) ⊕ u(1) ⊕ u(1)_tr = gl(2)⊕gl(1) ⊂ gl(3) | adjoint, singlets, doublet pair (2, ±1): anomaly free |
| `u1sq` (theory (ii′)) | u(1)² ⊕ u(1)_tr = Cartan of gl(3) | charge vectors e_i − e_j; kinetic matrix [[2,−1],[−1,2]] in the basis h1 = E00−E11, h2 = E11−E22 (kinetic mixing = basis change, Prop. ab:prop-twist(3)) |

<!-- RESULTS START -->
**Computed results** (exact; units 1/16π², engine letters, C111 inside the comparison):

| model | (pair, config) runs | nonzero classes | checks (A): G0 = GS class (gl(2) models; gl(3) runs are G0 only), no log(3/2) in class, no 1/ε raw, bubbles zero |
|---|---|---|---|
| `full2` | 97 | 61 | pass |
| `u1` | 55 | 15 | pass |
| `full3` | 28 | 20 | pass |
| `su2u1` | 28 | 16 | pass |
| `u1sq` | 20 | 9 | pass |

* (A') the chiral superpotential W (coupling y) decouples: no class contains y: **True**.
* (B) colour locality (one constant per internal-line structure, all K, configs, gl(2) and gl(3)): **holds**.
* (C) comparison with eq:all-16-general evaluated with each model's colour tensors: one λ per (pair, channel) for all configurations and all models: **holds for every row**. Pairs identically zero in every model and configuration: (be, c), (c, be), (c, c), (c, g), (g, c), (g, g) (as printed).
* (D) the λ's factorize into one dictionary λ = U a_X a_Y/(a_E1 a_E2) τ^{n_t} γ^{n_C} ω^{n_W} (20 equations; magnitudes solvable: True; phases solvable over Z/4: True; one phase solution {'U': 0, 'a_c': 0, 'a_b': 1, 'a_be': 2, 'tau': 0, 'gam': 3, 'om': 1}, i.e. C_art/t_art = −i·(real structure): the article's t_A = i C on the adjoint).

| pair X Y | output (p1, p2) | internal line | λ | rows (nonzero) | models |
|---|---|---|---|---|---|
| b b | b c | gauge | -I/8 | 9 (8) | full2, full3 |
| b b | be g | matter | 1/16 | 14 (13) | full2, full3, su2u1, u1, u1sq |
| b b | c b | gauge | -I/8 | 9 (8) | full2, full3 |
| b b | g be | matter | 1/16 | 14 (13) | full2, full3, su2u1, u1, u1sq |
| b be | be c | matter | I/8 | 13 (12) | full2, full3, su2u1, u1, u1sq |
| b be | c be | gauge | 1/8 | 9 (8) | full2, full3 |
| b be | g g | W̄ vertex | 1/8 | 15 (14) | full2, full3, su2u1, u1, u1sq |
| b c | c c | gauge | -I/8 | 9 (8) | full2, full3 |
| b g | c g | gauge | 1/8 | 9 (8) | full2, full3 |
| b g | g c | matter | I/8 | 13 (12) | full2, full3, su2u1, u1, u1sq |
| be b | be c | gauge | 1/8 | 10 (8) | full2, full3, u1 |
| be b | c be | matter | I/8 | 13 (12) | full2, full3, su2u1, u1, u1sq |
| be b | g g | W̄ vertex | 1/8 | 16 (13) | full2, full3, su2u1, u1, u1sq |
| be be | c g | W̄ vertex | I/4 | 14 (13) | full2, full3, su2u1, u1, u1sq |
| be be | g c | W̄ vertex | I/4 | 16 (13) | full2, full3, su2u1, u1, u1sq |
| be g | c c | matter | -1/4 | 13 (12) | full2, full3, su2u1, u1, u1sq |
| c b | c c | gauge | -I/8 | 9 (8) | full2, full3 |
| g b | c g | matter | I/8 | 13 (12) | full2, full3, su2u1, u1, u1sq |
| g b | g c | gauge | 1/8 | 10 (8) | full2, full3, u1 |
| g be | c c | matter | -1/4 | 13 (12) | full2, full3, su2u1, u1, u1sq |

Coverage of the comparison (nonzero engine channels, all equal to λ × printed term): gl(2) 118, u1 20, gl(3) 40, su2u1 24,
u1sq 13. In the truncations the nonzero rows are the matter-line and W̄-vertex terms (charge-weighted) and the gauge-line terms
with non-abelian indices; every gauge-line term with an abelian external index is zero in the engine and in the printed kernel.
The nonzero gauge-line rows themselves are exercised in gl(2), gl(3) (their su(2) restriction is the same tensor).
Letters: c = ghost, b = f̂ (λ^‡_- column), g = φ̄, be = ψ̂_+. Abelian specialization, explicit: in `u1` every vector-line term with Cartan external gauge indices is zero and the matter-line terms carry the charges ±1; no channel outside the printed kernel appears in any model. FI: `fi_check.py` confirms Q^GF(0) has no D/D^‡ entry in G0 and GS(0) = 0.

**Peak memory**: 290 MB resident (max over 125 engine runs, one process at a time); total engine wall time 1.2 h.
<!-- RESULTS END -->

## 6. What changes in the article's statements

1. `thm:physical-existence-full`, `thm:transfer`(2), `thm:def`, `thm:bridge-bare`, ch01 intro: "compact semisimple" →
   "compact reductive" (g = g_ss ⊕ u(1)^k); eq:sum-anomaly read on all of g (components listed in §4).
2. `thm:physical-existence-full` Step 3–5: add Brandt §7 abelian candidates and their exclusion (§4); stability: couplings
   (g_ss, K_ab, ζ_a, charge deformations in ker(linearized anomaly)/t∘End(a), W, W̄) + field/antifield redefinitions; FI
   counterterm iff tr_R(t_a) ≠ 0.
3. `thm:def`(1) and `lem:enum`: add H^{-2} ≅ a_0, the Hom(a, a_0) summand of H^{-1} and the quotient by t(a), and the two
   new H^0 summands; `thm:comparison`(2): matched data (W̄(ħ), τ(ħ), λ(ħ)).
4. Cut formula (ch06) and Konishi selection rule: replace "tr_R(t_A) = 0 for semisimple g" by the pairwise cancellation and
   the twisted-degree argument (Lemma ab:lem-tadpole).
5. `lem:sdr-weights`: π_∞ annihilates FI terms along with superpotential mass terms.
6. `prop:one-loop-wbar`/Fig. (c): the one-point loop vanishes because it is a D line at zero momentum.
7. eq:all-16-general / Table tab:all-16-pairs: valid verbatim for reductive g, ζ, K (Table ab:tab-kernel = abelian form).
8. New statements available: FI inertness (Prop. ab:prop-inert), FI/mixing exactness in the twist (Prop. ab:prop-twist),
   generalized Konishi / gauge-current descendant of the anomaly (eq. ab:eq-gen-konishi).

## 7. Open points

* (7.15) D-term members: the reduction C^aD²D̄²(Φ̄m_aΦ) → F-terms via s_ext N_m is given; the completion terms carrying
  s_ext C^a are asserted, not written out.
* With superpotential mass terms the dimension-2 candidate (7.23) k_[ab]C^{[a}D^{b]} could carry m m̄; at one loop its
  colour factor tr_R(q_aq_b) is symmetric, so k_[ab]^(1) = 0; higher loops not settled (the theorem is stated in the
  massless marginal sector).
* Whether graph-generated counterterms produce charge deformations τ_n (abelian Ward identity in the heat-kernel scheme) is
  not settled; the matched-coupling statement is a coordinate statement and τ(ħ) = 0 can always be chosen.
* Perturbation theory around the Higgs vacuum (massive, weight grading broken) is outside this stage.

## Files

| file | content |
|---|---|
| `ab_kernels.py` | per-internal-line two-site kernels; `python3 ab_kernels.py X Y CONFIG` → `out/kern_X_Y_CONFIG.json` |
| `run_kernels.sh` | sequential runner, all 16 pairs per configuration (used for gl(2) c1–c4 and part of c5) |
| `run_rest.sh` | sequential runner for c5–c8 on the ten pairs with a nonzero printed kernel (G0, GS) and the gl(3) list (G0); the six identically-zero pairs are covered by c1–c5 and d3 |
| `ab_analysis.py` | model totals, checks (A), colour locality fits (B) → `out/analysis.json` |
| `ab_article.py` | comparison with eq:all-16-general in each model's colour tensors → `out/article_compare.json` |
| `ab_dictionary.py` | factorization of the constants λ into one dictionary → `out/dictionary.json` |
| `fi_check.py` | zero-momentum entries of the gauge-fixing operators; D tadpole integral → `out/fi_check.json` |
| `gen_tables.py` | LaTeX tables `abelian_tables.tex`, `out/summary.json` |
| `abelian.tex`, `abelian_computation.tex`, `main_abelian.tex`, `preamble_abelian.tex` | draft (C135) |
