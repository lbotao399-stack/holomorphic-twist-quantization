# Stage 33 / brackets: higher brackets of the physical theory and their quadratic identities

Author's request (2026-12-01): "the quadratic identity and higher bracket description of s_n in the physical theory".
This folder gives a proved higher-bracket description of the loop corrections s_n of the physical (heat-kernel,
Costello) theory, its quadratic identities, the action of finite renormalizations, the identities for several
insertions used by the ring construction in `../ring.tex`, and one new check.

## Files

| file | content |
|---|---|
| `brackets.tex` | the LaTeX draft (one section, article style, article macros) |
| `main_brackets.tex`, `preamble_brackets.tex` | standalone wrapper; `preamble_brackets.tex` is a copy of the article preamble plus `xr-hyper`; cross-references go to `../../article_rewrite/main.aux` and `../main.aux` (ring) |
| `main_brackets.pdf` | 15 pages; clean build (0 errors, 0 overfull boxes, 0 undefined references or citations; the remaining warnings are bibliography keys that also occur in the two external aux files) |
| `checks/binary_integrated.py` | the check of Section 1.8 (Proposition 1.17); output `checks/out/binary_integrated.{json,log,time}` |
| `checks/koszul_exact.py` | an earlier check of the Koszul exactness Phi_2^(1)(A,B) in im s_0; see "Coordination note" below |

Build: `latexmk -pdf main_brackets.tex` in this folder (needs `../../article_rewrite/main.aux` and `../main.aux`).
Numbers below are those of `main_brackets.pdf`.

## Statements and status

Everything uses the article's Inputs (`inp:costello` (1)–(3) over pro-nilpotent dg bases, `inp:main-thm`) and its
results: `prop:amwi_op`, `lem:costello-shat`, `prop:wf-master`, `thm:wf-recursion`, `prop:wf-letter-bound`,
`eq:costello-dg-check`, `prop:spg-covariance`, `eq:ren-conj`, `lem:homotopy-operators`, `thm:obs`, `prop:connection`,
`prop:q2-standard`, `eq:q2-other-schemes`, `def:bps-pages`. From LLC (arXiv:2611.24160, numbering of the local v2
source): Def. 3.4, eqs. (3.53), (3.61), Lemma 6.1 with (6.6)–(6.7), Thm. 6.3 with (6.11)–(6.13), (6.2), (6.17)–(6.18),
Thm. 6.4, (6.31). From `../ring.tex`: Definition ring:def-aux, Lemmas ring:lem-aux, ring:lem-JA, ring:lem-separated
(Step 4), Propositions ring:prop-descent, ring:prop-deform, ring:prop-common-root, Theorem ring:thm-marked,
Corollary ring:cor-d1.

| # | statement | status |
|---|---|---|
| Prop 1.1 | **Multi-source master identity** D_L(S_ε[L;t]) = Fl^t_{ε,L}(D_ε(V_t)) over A_k = C[t_1..t_k]/(t_i^2), with seven insertion classes: (I)–(V) as in eq:wf-five-insertions for every source vertex, (VI) cut between two sources (its K_0 part is the classical antibracket {O_i,O_j}), (VII) contact-counterterm vertices O^CT_I, \|I\| ≥ 2 (local in the smearing functions, absent when the supports have no common point) | proved |
| Thm 1.2 | **Local defect**: unique odd local D_loc(V) with D_L(S_int[L;V]) = D_loc(V)_R[L;V] for V = S_int + Σ t_i O_i (any dg base); multilinear, L-independent, tree part QV + ½{V,V}, t_I-part supported on the small diagonal of the sources, k = 1 gives t ŝO, extends to all local series. Proof: induction on k through the dg partner source t'_k (eq:dg-source-pair), forgetting t'_k afterwards; support from the parametrix form of Input (2) | proved |
| Def 1.3 | **Higher brackets** {X_1..X_k}_ħ = Σ_n ħ^n {..}^(n): Taylor coefficients of D_loc at V = 0 (free background, graded symmetric, odd); **dressed brackets** {..}_{S_int} = Σ_m 1/m! {S_int^m, ..}_ħ | definition |
| Prop 1.4 | **Graph formula and recursion** (eq 1.12): bracket = lim_{ε→0} [graphs on X_1^B..X_k^B and their contact counterterms with exactly one defect insertion (cut line K_ε, cut self-loop −ħΔ_ε, or Q on a vertex), other lines P(ε,L)] minus lower brackets inserted and joined to the remaining entries; finite, local, L-independent; dressed version with T_L | proved |
| Thm 1.5 | **Bracket formula**: ŝO = {O}_{S_int} = Σ_m 1/m! {S_int^m, O}_ħ and s_n O = Σ_m 1/m! Σ_{ℓ+j_1+…+j_m=n} {δS_{j_1},…,δS_{j_m},O}^(ℓ), δS_0 = S_cl; ℓ counts loops with a singular counterterm of order ħ^j as j loops; 1/m! is the symmetry of identical entries; finite sum at fixed n and field content. One loop: eq 1.15 (classes (I)–(V) per bracket); resummation reproduces eq:wf-master; the subtraction of thm:wf-recursion is eq 1.16 (collapsed strata, inner brackets {S^a,O} dressed by the remaining vertices). Twist: Q_n O = 1/(n+1)!{I^{n+1},O} (LLC (3.61)) | proved |
| Thm 1.6 | **Quadratic identities**: D_loc'(V)[D_loc(V)] = 0 for all V, i.e. the L∞ relations (1.18) and their loop-order form (1.19); dressed brackets of a QME solution form an L∞ algebra with unary bracket ŝ. Proof: ŝ_F D_L(F) = 0 at scale L; compute the defect of V + λD_loc(V) two ways; the double insertion of the odd D_loc with itself vanishes; injectivity of insertions | proved |
| §1.4.1 | **L∞, not BV∞**: self-loops −ħΔ_ε are unary at the bare level ((Q − ħΔ_ε, {,}_ε) is a dgLa) and sit inside the bracket graphs; the would-be BV∞ term is the double insertion of D_loc, zero because D_loc is odd (one cut per graph). BV∞ is the property of the single operator ŝ on the commutative algebra F (s_n of order ≤ n+1, prop:wf-letter-bound); its Koszul brackets are Prop 1.15 | proved (argument) |
| §1.4.2 | **Where renormalization enters**: (i) UV strata = inner-bracket collapses, finite in the twist (Wang Thm 7, BGKWY §3.2), divergent in the physical theory and handled by the recursion's subtraction; (ii) singular and contact counterterm vertices inside the brackets, finite ħ^j δS_j as entries, finite O_n through the prescription map; (iii) scheme changes act by L∞ isomorphisms | proved / explanatory |
| Thm 1.7 | **Finite renormalizations act by L∞ isomorphisms**: Z'(V)[D̃_loc(V)] = D_loc(Z(V)); MC elements correspond; the twisted map Z(S̃+V) − Z(S̃) is an L∞ isomorphism of the dressed brackets whose linear part gives ŝ̃ = (dZ)^{-1} ŝ dZ (eq:ren-conj, prop:spg-covariance); an exact ħ^n s_0F is a gauge transformation (flow of ħ^n D_loc'(·)[F], an inner symmetry of the homological vector field), a non-exact δS_n a coupling change | proved |
| §1.4.4 | **pAQFT dictionary** (Table 1.1, eq 1.21): anomaly map ↔ D_loc; interacting anomalies Â_n / quantum brackets ↔ dressed brackets; consistency condition ↔ (1.17) with all entries equal, term by term the three terms of Hollands (364) | structural identification (verified numbers, see below) |
| Lemma 1.8 | **One source over a dg base** (prop:amwi_op with Q + d_B) | proved |
| Cor 1.9 | **Ward identity at separated points, any k** (eq 1.23): no contact counterterm, D_loc = Σ t_i ŝO_i, ŝ_L (O_1⋯O_k)_R = Σ_j ± (O_1⋯ŝO_j⋯O_k)_R; general-k form of ring:lem-separated | proved |
| Cor 1.10 | **Deformation by r integrated entries**: δ_{J_I}ŝ(Y) := {J_{a_1},…,J_{a_p},Y}_{S_int}; the N = r+1 identity (1.25); r = 1 is ring:eq-deform (ŝδ_Jŝ + (−1)^{\|J\|}δ_Jŝ ŝ = −δ_{ŝJ}ŝ up to the source sign convention); r = 2 with closed J's is ring:eq-quadratic with E = {J_1,J_2}_{S_int} = the u_1u_2 coefficient of D_loc = E_AD | proved |
| Lemma 1.11 | **Parallel marks, r lines**: an integrated vertex reaching Z = b_1^(0)⋯b_r^(0)B through r ≥ 2 marked lines gives no auxiliary-free term (r ≥ 3 by form degree, r = 2 by ω∧ω = 0); general-r form of ring:lem-parallel | proved |
| Prop 1.12 | **One-mark identities and Leibniz rule**: binary identity (1.27) (case N = 2 of the dressed L∞ relations); with the auxiliary pair of ring:def-aux and the integrated descendant J_A, ŝ(A⋆B) = (ŝA)⋆B ± A⋆ŝB; order-ħ^n form (1.29) through m_j = [A⋆B]_{ħ^j}; at one loop Φ_2^(1)(A,B) = −s_0 m_1(A,B) | proved given (M1)–(M3), which ring.tex establishes (Lemma ring:lem-aux, Prop ring:prop-descent) |
| Lemma 1.13 | marked lines need descendants (scalar conjugate pairs are not closed; zero forms pair with top forms) | proved |
| Cor 1.14 | **Pages are rings, d_r derivations** for every r, via thm:obs + LLC Thm 6.4 (independent of ring.tex; at r = 1 it is ring:cor-d1); in particular Φ_2^(1)(A,B) ∈ s_0(F) for s_0-closed A, B | proved |
| Prop 1.15 | **Koszul brackets**: Φ_k^(n)(a_1..a_k) = graphs of (1.14) whose cut component reaches every factor (Möbius inversion over attached sets); Φ_k^(n) = 0 for k > n+1 by loop counting; {δS_j,−} contributes to Φ_1 alone; at one loop Φ_2^(1) = cut self-loop + one-vertex bubbles + triangles touching both factors (twist: the triangle, LLC (6.2)) | proved |
| §1.7.2 | **ŝ² = 0 as shadow** (1.31); the stage31 closure {Q0,Q2}+Q1² = 0 tests the ħ² identity with one operator entry, which by the Laman count is the single identity with entries I,I,I,I,O, at one coupling; it leaves untested the identities with two or more non-interaction entries (binary, one-mark), contact counterterms, and coupling derivatives | proved / analysis |
| Thm 1.16 | **Twist as an L∞ quasi-isomorphism** extending T_twist,ħ (linear part = thm:obs) | **sketched**: base-naturality and locality of each twist step for multi-source families with contact counterterms are asserted, proved in the article for one source |
| §1.7.3 | Q_2 = fan worked example: the three-letter kernel Φ_3^(2) is carried by 1/3!{S_cl,S_cl,S_cl,O}^(2) (fans); bubble and quartic graphs (in ½{S,S,O}^(2), {S^(4),S^(3),O}^(2)) vanish on it (prop:q2-standard); the ħ² identity on letters is the closure | proved, using the article |

## The check (Section 1.8, Proposition 1.17)

Identity: the binary identity with one integrated entry (Cor 1.10(1)) for J = ∫ W̄_1, the integrated deformation of the
antichiral superpotential, W̄ ↦ W̄ + w W̄_1 with W̄_1 gauge invariant (so ŝJ = 0): [ŝ, ∂_w ŝ] = 0, i.e. eq (1.32):

    R_1 := Q0 ∂Q1 + ∂Q1 Q0 + Q1 ∂Q0 + ∂Q0 Q1 = 0
    R_2 := Q0 ∂Q2 + ∂Q2 Q0 + Q1 ∂Q1 + ∂Q1 Q1 + Q2 ∂Q0 + ∂Q0 Q2 = 0

R_1 = 0 is also the two-loop closure in the scheme with the finite coupling counterterm ħW̄_1 (W̄(ħ) = W̄ + ħW̄_1,
eq:q2-other-schemes), the image of the twist-adapted scheme under an L∞ isomorphism (Thm 1.7) with a non-exact counterterm.
Neither line follows from the closure at one coupling (the stage31 closure was run at one random W̄ per theory).

Engine: stage31/q2general (Q0; Q1 = chain B_1 = S M S on R_1, equal to eq:all-16-general; Q2 = fan B_2 on R_2), twist-adapted
scheme, C111 convention, common factors (32π²)^{-n} dropped; ∂_w by the five-point stencil (exact for the polynomial
w-dependence, degree ≤ 3). Words carry random coefficient tensors (the identities are linear).

| theory (W̄ generic invariant, W̄_1 generic invariant) | R_1 words (2-, 3-letter with ≤ 1 derivative per letter, 30 four-letter) | max rel. R_1 | R_2 words | max rel. R_2 |
|---|---|---|---|---|
| su(2), 2⊕2⊕3 | 220 | 2.8e-15 (scale 12.1) | 158 (all triples with ≤ 1 derivative, all triples underived, 30 four-letter) | 2.3e-15 (scale 10.6) |
| su(2)⊕u(1), 2₊₁⊕2₋₁⊕1₀ | 220 | 8.0e-15 (scale 7.3) | 64 (triples, underived) | 1.4e-14 (scale 1.0) |
| u(1), charges (1,−1,0) | 220 | 1.1e-15 (scale 5.7) | 64 (triples, underived) | 4.6e-16 (scale 0.65) |
| control: non-invariant W̄_1 (ŝJ ≠ 0), su(2) 2⊕2⊕3 | 32 | **1.55 (fails)** | – | – |
| control: R_2 without Q1∂Q1 + ∂Q1Q1, su(2) 2⊕2⊕3 | – | – | 64 | **1.0 (fails)** |

Run: `python3 checks/binary_integrated.py` (one process, 47 s). **Memory: peak RSS 1.65 GB** (`checks/out/binary_integrated.time`),
slightly above the 1.5 GB cap, reached briefly in the four-letter R_2 words; a rerun with the chain-cache limit in
`Family.Q` lowered from 1e8 to 3e7 bytes and without the four-letter R_2 words should stay below the cap.

## Coordination note (earlier check, superseded)

Before the coordinator's message of 2026-12-01 (a separate agent runs the Φ_2^(1)(A,K) collision check of ring:ex-check),
`checks/koszul_exact.py` tested Φ_2^(1)(A,B) ∈ im s_0 on all pairs of two-letter s_0-cocycles (Cor 1.14 at r = 1) with the
B_1 kernel. Two theories completed: pure su(2) (257 pairs with Φ ≠ 0, derivative patterns (0,0),(1,0),(1,1)) and su(2)
with an adjoint chiral, W̄ = 0 (188 pairs): max relative residual 1.9e-14 and 1.4e-14, random targets in the same graded
pieces not exact (residual ≥ 0.55). A third theory (su(3), 3⊕3̄) was killed at **3.3 GB RSS**, above the memory cap, and the
script was not run again; per the coordinator it is not the designated check and should not be rerun. The script now has
a memory guard and caches the Q0 matrix per graded piece. These numbers are consistent with Theorem ring:thm-marked(4).

## Literature (verified by reading the sources; versions stated)

- Brennecke–Dütsch arXiv:0705.3160 v4: Thm 7, eqs (5.11) (unique linear symmetric Δ_A on T F_loc), (5.12) (anomalous MWI,
  retarded products); (5.13) is property (v) only; T-product form Lemma 11 (5.48).
- Hollands arXiv:0705.3340 v4: Prop 3 eq (337) (anomalous Ward identity), Prop 5 eq (364) (consistency condition). The v3
  numbers (333), (360) were **not** verified; the draft cites v4.
- Fredenhagen–Rejzner arXiv:1110.5232 v3: Prop 4.1 (68)–(69), (70) (MWI with the derivative of the anomaly; the
  definition of Δ_V(X) itself is unnumbered), (71), (72), (73)–(74), (84).
- Taslimi Tehrani arXiv:1703.04148 v3: Def 20 (127)–(130) (q̂O = ŝO + Â_1(O), quantum antibracket), Cor 21 (134)–(136)
  ((136): Jacobi identity of the quantum antibracket up to Â_3 terms).
- Fröb arXiv:1803.10235 (v3): Thm 7 (consistency; the formula is unnumbered), Thm 11 ("L∞ structure of the quantum BRST
  operator, the quantum antibracket, and higher-order anomalies", from the paper's own summary). **Not verified**: Def 1 /
  (203a–d), (204), (210)–(211), (186), (222)–(223) (the rendering available was truncated); the draft cites Fröb by
  theorem number only.
- GKW arXiv:2403.13049 v1: §4.3 "Composite BRST anomalies and regularized products" (auxiliary theory, marked edges γ,
  (4.18), quadratic axioms (4.19)); (4.42) is in §4.4.3 (generalized Jacobi); §4.5 "Interacting brackets" (4.44)–(4.45).
- BGKWY arXiv:2207.14321 (Budzik, Gaiotto, Kulp, Wu, Yu; Williams is **not** an author): §3.1 (3.7), §3.2 (3.13) — the
  quadratic relation comes from a double-cover/endpoint argument on fibres of Schwinger space (the word "Stokes" does not
  appear there). The brief's author list for this paper was wrong; the draft's bibitem is correct.
- Wang arXiv:2401.08113 v4: Thm 6 (4.5) (anomaly integrals of Laman graphs), Thm 7 (4.8) (quadratic relations, proved by
  Stokes on Schwinger space); Remark 14 relates them to L∞ relations.
- LLC: the local v2 source and its compiled aux.

Not opened, therefore not cited: Costello's book (used through the article's Input), Kravchenko / Braun–Lazarev (BV∞ is
defined in the text without attribution), Zwiebach.

## Open points

1. Theorem 1.16 (twist as an L∞ quasi-isomorphism) is sketched: base-naturality of the dressing, transport and pushforward
   steps for multi-source families with contact counterterms, and locality of the image series, remain to be written out.
2. Signs: the b-picture Koszul conventions of the brackets and the source conventions of ring.tex (δ_Aŝ, ring:eq-deform,
   ring:eq-quadratic) agree up to source signs, stated as such; a single sign table for both drafts is still to be made.
3. The graph formula (1.12) is stated with the free background; an explicit evaluation of a physical bracket with two
   non-interaction entries (e.g. the one-loop quantum antibracket {X,Y}^(1)_{S_int} of two separated composite operators in
   the standard gauge, and the derivation identity (1.27) for it) is the natural next check; it needs new graph integrals
   with two operator vertices and was not run.
4. The first nonvanishing contact counterterms of a product (O^CT_{12} at one loop) have not been computed in any gauge.
5. Memory: both check runs exceeded the 1.5 GB cap at some point (1.65 GB and 3.3 GB); see above.
