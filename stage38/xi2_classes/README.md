# Stage 38 / xi2_classes: the ξ² one-loop subgraphs of ½{S_0,S_0}_d that table `s05:eq:subgraphs` does not list

Pure N=1 SYM in BV form, BMHV dimensional regularisation, Feynman gauge. All conventions are those of Paper I
(`papers/I_dr_axiomatic`, eq:S0, s02:eq:prop, s04:eq:dsusy). Units: α_g = g²/8π², and C^M_{BN}κ^{NV}C_{MVC} = −C₂κ_{BC}.

## 1. Result

**Value of the table: unchanged.** The ξ² part of `s05:eq:qmesum`, its {S_cl, X} form, and S_1^susy are all unchanged.

**Graph list of the table: incomplete in one place.** Of the classes that the table does not list, every one has Fin = 0
except P1″. P1″ is nonzero, and it is *needed*: it is part of the gauge completion ∇_μλ of row (m5). Without P1″, the
λ‡ graphs alone give the V part of (m5) with weight 5/4 instead of 1, and the result is not covariant.

Write W := ∫(γ5ξ)_αλ^{‡α}{}_A ξ̄γ5γ̄^μ gC^A{}_{BC}V^B_μλ^C, which is the V part of the (m5) structure. The units are
ħC₂α_g. Here R(n) is the coefficient of ħN_loop, with N_loop → 1/(16π²ε) and n = d − 4. The finite part is
Fin = −2R_1/(16π²) = −(R_1/C₂)ħC₂α_g, which is legitimate only when R_0 = 0; that condition was checked in every case.

| class | graph (ring) | externals | ω | R_0 | R_1 | Fin | verdict |
|---|---|---|---|---|---|---|---|
| P1 | Δ_SUSY → S_{λc'} → c'c → gCcλλ‡ → λ → Δ_SUSY | λλ‡ξξ | 1 | 0 | 0 | 0 | (a) vanishes identically (every n, every p) |
| P2 | Δ_SUSY → gC(ξ̄γ5γ^Mλ)V_MD‡ → V → ½gCλ̄γλV → λ → Δ_SUSY | λλD‡ξξ | 0 | 0 | 0 after ξ-sym. | 0 | (a) vanishes |
| P3 (new) | Δ_0\|_{D‡} → λ → λ̄Vλ → V → λ̄Vλ → λ → Δ_0\|_{D‡} | λλD‡ξξ | 0 | 0 | 0 after ξ-sym. | 0 | (a) vanishes |
| P4 (new) | Δ_0\|_{λ‡} → V → ghost–gluon (ext. c) → c'c → gCcλλ‡ → λ → Δ_0\|_{λ‡} | λ‡λ‡cξξ | 0 | 0 | 0 | 0 | (a) vanishes |
| P1′ (new) | P1 with an external gluon on the ghost line | λλ‡Vξξ | 0 | 0 | 0 | 0 | (a) vanishes identically |
| **P1″ (new)** | P1 with an external gluon on a gaugino line | λλ‡Vξξ | 0 | 0 | −¼(C₂/2)·W | **+⅛ W** | **(b) part of row (m5)**: −¼ of its V part |
| Q1 | Δ_0\|_{λ‡} + two λ̄Vλ | λλ‡Vξξ | 0 | 0 | ½(C₂/2)·W | −¼ W | (b) row (m5), V part |
| Q2 | Δ_0\|_{λ‡} + VVV + λ̄Vλ | λλ‡Vξξ | 0 | 0 | ¾(C₂/2)·W | −⅜ W | (b) row (m5), V part |
| **Q1+Q2+P1′+P1″** | the whole λλ‡V channel | λλ‡Vξξ | | 0 | 1·(C₂/2)·W | **−½ W** | = V part of the (m5) value −½ħC₂α_g(γ5ξλ‡)ξ̄γ5γ̄^μ∇_μλ, exactly |
| P5 (new) | Δ_SUSY → S_{λc'} → c'c → ghost–gluon (ext. c') → V → λ̄Vλ → λ | λλc'ξξ | 0 (eff. −1) | – | – | 0 | (a) convergent: ∂ sits on the external c' |

The other ω ≥ 0 classes of the census (Section 3) are table rows:
- Δ_0|_{D‡} with n = 1, 2, 3 gauge vertices is row (m7).
- Δ_0|_{λ‡} with one gauge vertex is row (m5), the ∂_μλ part; the engine reproduces it exactly.

### Paper-ready statement

> **Completeness of the ξ² subgraphs.** Besides (m5)–(m7), the one-loop subgraphs of ½{S_0,S_0}_d at order ξ² with
> ω ≥ 0 are the following.
> - (i) Δ_SUSY closed through S_{λc'} and gCcλλ‡: externals λλ‡ξξ, or λλ‡Vξξ with the gluon on the ghost line or on a
>   gaugino line.
> - (ii) Δ_SUSY closed through the D‡ vertex and λ̄Vλ: externals λλD‡ξξ.
> - (iii) The D‡ vertex of Δ_0|_{ξ²} with two gauge vertices: externals λλD‡ξξ.
> - (iv) The λ‡ vertex of Δ_0|_{ξ²} closed through the ghost line: externals λ‡λ‡cξξ.
> - (v) Δ_SUSY with S_{λc'}, the ghost–gluon vertex and λ̄Vλ: externals λλc'ξξ. This graph is convergent.
>
> Classes (ii)–(v) and the first two cases of (i) have Fin = 0, for these reasons:
> - **λλ‡ and gluon on the ghost line.** S_{λc'} followed by the gaugino propagator collapses to ξ, since
>   ξ̄q̸q̸ = q²ξ̄ in d dimensions. The bar part then vanishes by `s04:eq:fierz`, and the hat part has one Γ̂ between u's.
> - **(ii), (iii).** R_0 = 0, and every power of n vanishes after ξ-symmetrisation.
> - **(iv).** The n¹ part is n(γ5ξλ‡_A)(γ5ξλ‡_B), contracted with C^{AEB}c_E, which is antisymmetric in A and B.
>
> The gluon-on-gaugino graph of (i) gives Fin = +⅛ħC₂α_g W. It belongs to the gauge completion of (m5):
>
>   Q1 + Q2 + (i)_{V} = (−¼ − ⅜ + ⅛)ħC₂α_g W = −½ħC₂α_g W.
>
> Here Q1 and Q2 are the λ‡-vertex graphs with two gauge vertices and with VVV. The sum is exactly the V part of
> −½ħC₂α_g(γ5ξλ‡)ξ̄γ5γ̄^μ∇_μλ.
>
> Hence the values of `s05:eq:subgraphs` and `s05:eq:qmesum`, and S_1^susy, are unchanged. The subgraph list of row (m5)
> should include the Δ_SUSY graph (i)_V.

Suggested edit of the table, which changes no value:
- Row (m5) graph list: `hat gluon, λ‡→λ {(m5)}; with one gluon: λ‡ graphs and Δ_SUSY→S_{λc'}→λ‡ with a gluon on the
  gaugino line`.
- Extra zero row: `ξ² & Δ_SUSY→S_{λc'}→λ‡;\ Δ_SUSY→D‡;\ D‡λλ;\ λ‡→c & 0: ξ̄q̸q̸=q²ξ̄ + Fierz; ξ-symmetrisation;
  symmetric × antisymmetric colour`.

## 2. Rules and method

**Engine: `engine38.py` and `vertices38.py`.** This is an exact one-loop BMHV ring engine. It re-implements the design of
`stage25/bmhv.py` using exact Gaussian rationals and treats ξ as a general commuting spinor.
- Spinors are d-dimensional, in C⁴ ⊗ Ŝ, with γ̄ = γ⊗1, γ̂^m = γ5⊗Γ^m and C_d = C⊗Ĉ. The 4×4 matrices are those of
  `s02_axioms.tex`.
- The Ŝ factor is formal. Every chain ends on u (ξ and the external λ, λ‡, D‡), u^TĈWu is the metric part of W, and
  every closed hat cycle gives one factor n.
- The weight is e^{−S_0/ħ}. The insertion Y = Δ_0 enters with +1, each S_0 vertex with −1/ħ, and each propagator with ħ.
  The propagators are ⟨VV⟩ = κg/p², ⟨cc'⟩ = 1/p², ⟨λλ⟩ = −i p̸C_low/p², ⟨DD⟩ = −κ.
- Every Wick contraction is generated exactly once, with labelled vertex copies and 1/m! for m equal S_0 vertices. The
  ξ slots get one canonical assignment.
- The Grassmann sign comes from the order of the slots. Colour uses explicit su(2) (C = ε, C₂ = 2). Every ring colour is
  C₂ times a single invariant, by the Jacobi identity, so the coefficient per C₂ holds for any 𝔤.
- UV part: ∫k^{M1…M2j}/(k²)^{j+2} → (sum over pairings)/(2^j (j+1)!) N_loop, which is exact in d.

**Vertices.**
- Insertions (sign +1): Δ_SUSY (`Y_susy`) and the four λ‡ terms of Δ_0|_{ξ²} with ∇λ → gCVλ (`Y_Ld`). The D‡ term
  (`Y_Dd`) is −igC^A_{BC}(ξ̄γ_Mλ^B)(ξ̄γ5γ^Mλ^C)D‡_A.
- S_0 vertices (sign −1):
  - ½gC λ̄γ^MλV_M
  - S_{λc'} = −iξ̄γ_νλ^A∂^νc'_A
  - gC^A_{BC}c^Bλ^Cλ‡_A
  - gC^A_{BC}(ξ̄γ5γ^Mλ^C)V^B_M D‡_A
  - −gC^A_{BC}V^B_M c^C∂^Mc'_A

**Calibration (`calib_m5_m6.py`).** The engine reproduces table rows (m5) and (m6) exactly:
- (m5): R_1 = (C₂/2)·[(γ5ξλ‡)ξ̄γ5γ̄^μ∂_μλ], hence Fin = −½ħC₂α_g(…), as in the table.
- (m6): the same for (γ5ξλ‡)(ξ̄γ̄^μξ)∂_μD‡.
- In both rows R_0 = 0 after ξ-symmetrisation.

## 3. Census of classes (`enumerate_classes.py`)

The census covers every ring with one Δ_0 insertion and any number of S_0 vertices that have at least two propagating legs.
- Insertions: Δ_SUSY, Δ_0|_{λ‡} and Δ_0|_{D‡}. By `s04:eq:dsusy`, Δ_0 has no V‡, c‡, c'‡ or a‡ part at any d.
- S_0 vertices:
  - λ̄Vλ, VVV, VVVV, ghost–gluon
  - the BRST vertices of λ, D, V and c
  - S_{λc'}
  - the F part of sλ (ξS^{MN}gCVVλ‡)
  - the D‡ vertex
- Antifields, ξ and a never propagate.
- The census keeps rings with external ξ-count 2 and ω = 4 − ΣΔ(ext) ≥ 0, where Δ is 3/2 for λ, 1 for V, 0 for c, 2 for
  c', 2 for D‡, 5/2 for λ‡, 3 for V‡, 4 for c‡ and −1/2 for ξ.
- The search is depth-first and pruned. The output is the same at depth 6 and depth 9 (`enum_d6.txt`, `enum_d9.txt`).
- Result: 13 classes, all listed in Section 1. None contains the BRST vertex of V (g[V,c]V‡): an external V‡ (Δ = 3) plus
  the second ξ-vertex already exceeds ω = 0.

## 4. P1: Δ_SUSY → S_{λc'} → gCcλλ‡ (ω = 1)

```
   λ(ext) ──[Δ_SUSY]── λ ──────────── λ ──[gC c λ λ‡]── λ‡(ext)
               ξ         \                 / c
                          λ ──[S_λc']── c'                  (ring: Y - mix - BRST)
                                ξ
```
- **Engine (`run_P.py`).** The run includes all 3! leg assignments of Y, both orientations and all branches, up to
  external momentum p¹. There are 24 contraction×branch records with a nonzero UV part. Their sum is identically zero at
  n⁰ and n¹ and at p⁰ and p¹, even before ξ-symmetrisation.
- **Analytic route (`analytic_P1.py`).**
  1. The mixing vertex and the gaugino line give (ξ̄q̸)(q̸C)/q² = ξ̄ exactly in d dimensions: q̸̄q̸̄ = q̄², q̸̂q̸̂ = q̂², and
     the cross terms cancel because {γ5, γ̄^μ} = 0. One Y leg is therefore ξ⊗u.
  2. The vertex Y = C_{ABC}λ^Aλ^Bλ^C T^{αβγ} only sees T^{(αβγ)}. With two legs (ext λ and ξ) along u, the Ŝ factor is the
     same in all assignments. The bar part is then the Fierz identity (Cγ̄^μ)^{(αβ}(Cγ̄_μ)^{γ)δ} = 0, checked with exact
     random spinors and the su(2) weights −C₂, +C₂, −C₂.
  3. In the hat part (Γ^m⊗Γ_m), the bilinear that does not contain the propagator leg has a single Γ between u's, so its
     metric part is 0.
- The same argument covers P1′ and the part of P1″ in which the gluon sits between the BRST vertex and Y.

## 5. P2 and P3 (externals λ^Bλ^C D‡_A ξξ, ω = 0)

```
 P2:  λ(ext) ──[Δ_SUSY]── λ ───[gC(ξ̄γ5γ^Mλ)V_M D‡]── D‡(ext)        P3:  [Y_D‡]=λ──[λ̄Vλ]──λ(ext)
                 ξ  \                    | V                                 ║ λ       | V
                     λ ─────[½gCλ̄γλV]────┘                                   ╚═λ──[λ̄Vλ]──λ(ext)
                             λ(ext)
```
- **Engine (`run_P.py`, `analyze_P.py`).**
  - P2 before ξ-symmetrisation: n⁰ = 0, n¹ ≠ 0, n² ≠ 0 (16 entries each).
  - P3 before ξ-symmetrisation: n⁰ ≠ 0, n¹ ≠ 0.
  - After ξ-symmetrisation, every n-power vanishes for both P2 and P3.
  - Decomposition on the complete Lorentz basis F(G1,G2) = ∫C^A_{BC}(ξ̄G1λ^B)(ξ̄G2λ^C)D‡_A with G ∈ {P₊, P₋}: R_1(P2) =
    R_1(P3) = (0, 0, 0), with an exact fit (zero residual).
  - Checks of the basis: the Δ_0 D‡ structure gives (0, 0, 0) (Fierz), and (λ̄γ^μλ)(ξ̄γ_μξ) = −8F₊₋.
  - Colour (A, B, C) = (0, 1, 1) gives 0.
- **Analytic route (`analytic_P2P3.py`).** This route is independent of the ring traversal. It uses closed formulas
  obtained by turning one Y leg into an effective spinor through the S_0 vertex:
  - In P2, λ^X → −iħq̸γ^Mγ5ξD‡ and λ^Z → −iħq̸γ_Nλ^E.
  - Y(λ + Ψ1 + Ψ2) is taken at order Ψ1Ψ2, using the Majorana symmetry of C_dγ^R and ∫q^Pq^Q/q⁶ → g^{PQ}N_loop/4.
  - P2 is the sum of three chain products T1–T3. P3 is the symmetric pair of (ξ̄γ_Mγ^Pγ^Nλ)(ξ̄γ5γ^Mγ_Pγ_Nλ) chains.
  - The chains are evaluated with explicit BMHV splitting of every index and the metric-part rule.
  - Result: the analytic expressions equal the engine output entry by entry, before ξ-symmetrisation and with ξ_Y, ξ_D
    kept distinct. This holds for P2 at n⁰, n¹ and n² and separately for each of the groups T1, T2, T3, and for P3 at n⁰
    and n¹. After ξ-symmetrisation every piece is zero.
- **What this establishes.** The vanishing comes from the ξ-symmetrisation, i.e. from contracting with one commuting ξ.
  It holds for every n-power separately, so the pole, the evanescent part and the O(ε) part are all zero. No
  structure-by-structure explanation beyond this exact computation is claimed.

## 6. P4, P1′, P1″, P5 (found by the census) and the V part of (m5)

- **P4** (λ‡λ‡cξξ, ω = 0).
  - Engine (`run_extra.py`): n⁰ and n¹ have 24 nonzero entries each before ξ-symmetrisation; both are exactly 0 after it (`analyze_extra.py`).
    Colours (1, 1, 0) give 0.
  - Analytic route (`analytic_P4.py`). At zero external momenta the loop turns the V index of Δ_0|_{λ‡} = λ‡K^M∇_Mλ into
    the γ_M of the gaugino line, giving P4 ∝ C^{A1}_{BC}C^F_{BE}C^{A2}_{FC} c^E λ‡_{A1}^T(K^Mγ_M)C_low λ‡_{A2}. Exactly:
    1. (K^Mγ_M)|_{n⁰} = 0 by the 4d Fierz identity.
    2. (K^Mγ_M)C_low|_{n¹} = n(γ5ξ)(γ5ξ)^T, which is symmetric. The two contributions (γ̂^mγ̂^nξξ̄γ̂_nγ̂_m and
       −ξξ̄γ̂^mγ̂_m) cancel, and the γ5ξξ̄γ5γ̂^mγ̂_m term survives.
    3. The ring colour equals (C₂/2)C^{A1EA2} and is antisymmetric. With λ‡ commuting, the n¹ part is therefore zero, and
       Fin(P4) = 0.
  - This is exactly the {S_cl, X} prediction: the λ‡λ‡c part of {S_cl, κ(γ5ξλ‡)(γ5ξλ‡)} comes from sλ ∋ gCcλ and is
    proportional to C_{DEB}c^E(γ5ξλ‡^B)(γ5ξλ‡^D) = 0.
- **P1′** (λλ‡Vξξ): the engine gives identically 0 at n⁰ and n¹ before ξ-symmetrisation. The analytic argument of
  Section 4 applies unchanged, because the collapse does not depend on what happens on the ghost line.
- **P1″** (λλ‡Vξξ, ω = 0).
  - Engine (`run_extra.py`, `analyze_extra.py`, `basis_LLdV.py`), at colours (E, A, G) = (1, 2, 0):
    - R_0 = 0.
    - R_1 = −¼·S1 and R_2 = −1/24·S1, with an exact fit on the 4-dimensional Fierz-reduced basis {S1, S2, S3, S5}.
    - S1 = (γ5ξ)^a(ξ̄γ5γ^μλ)V_μ is the (m5) structure.
    - In general colour: R_1 = −(C₂/8)C^A{}_{GE}S1, so Fin = +⅛ħC₂α_g W.
  - Where the value comes from. If the gluon sits between gCcλλ‡ and Δ_SUSY, the collapse argument of Section 4 applies
    and the contribution is 0. The whole value therefore comes from the gluon between S_{λc'} and Δ_SUSY. There the leg
    entering Δ_SUSY is q̸γ^μξ/q² ⊗ (Γ̂ word), not ξ⊗u, so the Fierz argument fails.
  - Cross-check by gauge covariance (`run_m5V.py`, with the cubic gluon vertex added to `vertices38.py`). The whole
    λλ‡Vξξ channel is Q1 + Q2 + P1′ + P1″ with R_1 = (½ + ¾ + 0 − ¼)S1 = 1·S1 = (C₂/2)C^A{}_{GE}S1 and R_0 = 0. This is
    exactly the V part of the covariant (m5) value, whose ∂ part (C₂/2) the engine reproduces independently from the
    one-gluon graph. A wrong P1″ would break this equality, so the identity checks P1″ against three independent graph
    sets.
  - A separate closed-formula evaluation of P1″, like `analytic_P2P3.py`, was not done.
- **P5** (λλc'ξξ): the ghost–gluon vertex carries ∂c' on the external antighost, so ω_eff = −1. The graph is convergent and
  its evanescent vertex gives no finite local term.
- **Q1, Q2**, the V part of (m5) (`run_m5V.py`), at colours (1, 2, 0):
  - Q1 = Δ_0|_{λ‡} + two λ̄Vλ: R_0 = 0, R_1 = ½S1, R_2 = ¼S1.
  - Q2 = Δ_0|_{λ‡} + VVV + λ̄Vλ: R_0 = 0, R_1 = ¾S1.
  - The cubic vertex is gC_{ABC}(∂_MV^A_N)V^{MB}V^{NC}, taken from ¼F² with F = ∂V − ∂V + gCVV, in all four bar/hat
    branches.

## 7. Check against the {S_cl, X} form

The ξ² part of `s05:eq:qmesum` is −{S_cl, (ħg²C₂/32π²)∫κ(γ5ξλ‡)(γ5ξλ‡)}. Its component sectors are:
- λ‡λ and λ‡λV through the gaugino kinetic term: row (m5). The λ‡λV part equals Q1 + Q2 + P1″, verified exactly.
- λ‡λ‡c through sλ ∋ gCcλ: zero by symmetry, matching Fin(P4) = 0.
- λ‡D‡ at ξ³ through sD: row (m6).
- λ‡V‡ through sV = ξ̄γλ: (ξ̄γ5γ^μξ) = 0.

There is no λλD‡ξξ component, matching Fin(P2) = Fin(P3) = 0, and no extra λλ‡ξξ component, matching P1 = 0. The
λλ‡V channel, P1″ included, is exactly the covariant completion. So the {S_cl, X} form holds with the stated coefficient,
and S_1^susy (Proposition `s05:prop:ct`) is unchanged.

## 8. Files, runs and memory

Every engine process ran alone and was measured with `/usr/bin/time -l`. All runs stayed far below the 3 GB cap per process.

| script | role | time | peak memory |
|---|---|---|---|
| `engine38.py`, `vertices38.py` | ring engine, vertices (library) | – | – |
| `calib_m5_m6.py` | calibration against (m5), (m6) | 11 s | ≈ 28 MB |
| `run_P.py` → `out_P.pkl` | engine: P1, P2, P3 | 203 s | ≈ 94 MB |
| `analyze_P.py` → `out_P_analysis.pkl` | ξ-symmetrisation and Lorentz-basis fit, P2 and P3 | < 5 s | < 60 MB |
| `analytic_P2P3.py` → `out_analytic.pkl` | independent closed formulas, P2 and P3 | 0.8 s | 53 MB |
| `analytic_P1.py` | collapse and Fierz checks, P1 | < 2 s | < 60 MB |
| `enumerate_classes.py` → `enum_d6.txt`, `enum_d9.txt` | census of classes | 0.2 s | 8 MB |
| `run_extra.py` → `out_extra_P4_P1p_P1pp.pkl`, `log_extra.txt` | engine: P4, P1′, P1″ | 1273 s | 169 MB |
| `analytic_P4.py` | independent operator check, P4 | 0.2 s | 23 MB |
| `analyze_extra.py` | ξ-symmetrisation, P4, P1′, P1″ | 0.1 s | 24 MB |
| `basis_LLdV.py` | Lorentz basis of the λλ‡Vξξ channel (Fierz-reduced, 4 structures) | < 1 s | < 40 MB |
| `run_m5V.py` → `out_m5V.pkl`, `log_m5V.txt` | engine: Q1, Q2; sum of the λλ‡V channel | 391 s | 87 MB |
