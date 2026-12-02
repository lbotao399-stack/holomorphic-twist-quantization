# Stage 33 — the quantum BPS ring of the physical theory

Author's request (2026-12-01): "you haven't proven the BPS ring structure in the physical theory! That will be very
important!"

## Files

- `ring.tex` — drop-in section (labels prefixed `ring:`), article macros and conventions (C98, C111), physical
  language first, three TikZ figures each paired with its equation, one table. Comments `% general k: stage33/brackets`
  mark the places where the multi-insertion identities of the parallel `stage33/brackets/` work take over.
- `main.tex` + `preamble.tex` — standalone wrapper (preamble copied from Stage 32). Cross-references to the article
  resolve through `article-labels.aux`, a copy of `../article_rewrite/main.aux` without its `\bibcite` lines
  (regenerate with `grep -v '^\\bibcite' ../article_rewrite/main.aux > article-labels.aux`; the filter removes the
  duplicate bibliography labels that `xr-hyper` would otherwise import).
- `main.pdf` — 16 pages. Build: `latexmk -pdf main.tex`; 0 errors, 0 undefined references, 0 overfull boxes, 0
  multiply-defined labels. Banned tokens (`only`, `does not`, `do not`, `proportional to`, `\sim`, `\approx`,
  `\propto`, `unmarked`, `untwisted`) absent from the prose. The 24-axis scorer was not run on this draft.
- `checks/bm_normalization.py` → `checks/bm_normalization.json` — exact check that `Ω∧ω_BM`,
  `ω_BM = -x^-_ȧ dx^{-ȧ}/(8π²|x|⁴)`, is closed on C²∖0 with unit flux through every S³_r in the article's
  coordinates (eq. z-coords) and with rotation-invariant density. 62 MB, < 1 s.

Status labels: **[P]** proved in the draft (complete argument at the article's level of rigour, i.e. using its
Inputs); **[PS]** proof sketched (argument given, one step not written out); **[O]** open; **[C]** computed.

## What is used from the article

Prop. `amwi_op` (ŝ, injectivity of O ↦ O_R[L], flow argument), Lemma `costello-shat`, Input `costello` (over dg
bases), eqs. `dg-source-pair`/`costello-dg-check`, Def. `bps-pages`, Prop. `wf-letter-bound` (Koszul brackets
Φ^(n)_k, at most n+1 letters), Lemma `ren-two-site`, Thm. `ren-bracket`, Thm. `physical-existence-full` and eq.
`dA-explicit` (super-Poincaré constant ghosts, d a^μ = 2iξσ^μξ̄), Prop. `rigid-ghost-restriction`, Thm. `obs` (twist
on operators, page isomorphisms, order-ħ relations), Prop. `connection`(2) (prescription with T = π_∞), Thm.
`physical-shortcut`(1) and eq. `matched-qsection` (normalized lift ι_{∞,ħ}, P_{ac,∞,ħ}), eq. `pi-infty-def` and the
multiplicativity of π_∞, Prop. `bps-letter-dict`, eq. `prescription-conj`, Lemma `homotopy-operators`, Prop.
`spg-covariance`, Thm. `ct-independence`, Input `williams`, Prop. `hol-source-finite`, Background Cards of
Subsections `costello-input` and `obs-comp`.

From the published paper [LLC, arXiv:2611.24160, §6]: marked product eq. (6.11), Leibniz Thm. 6.3, ring Thm. 6.4,
order-by-order eq. (6.17), finiteness Cor. 6.5, one-loop triangle eq. (6.31), normal ordering Thm. 6.6, descendant
eq. (6.37), BM residue eq. (6.39), associator Example 6.7, Cor. 4.12. (Numbers identical in the v1 and v2 sources.)

## Statements and status

### Setting and Ward identities
- **Lemma `ring:lem-point` [P].** Translation covariance: (∂_μA)_R(x) = ∂_{x^μ}A_R(x); ŝ, π_∞, ι_∞, P_{ac,∞}, T_twist,ħ,
  ι_{∞,ħ}, P_{ac,∞,ħ} act on point operators F[[ħ]] and commute with ∂_μ; T ŝ = ŝ^hol T, ŝι = ιŝ^hol, Tι = id,
  ŝP + Pŝ = id − ιT, **TP = 0**. (Point form of Thms. obs(1), physical-shortcut(1); proofs verbatim.)
- **Def. `ring:def-joint`, Lemma `ring:lem-separated` [P; smoothness PS].** Joint insertion of k = 2, 3 operators at
  separated points; no joint counterterms; ŝ_L acts as a graded derivation (separated-point Ward identity), proved
  from the QME over the dg base ⊗_j C[t_j, t'_j] with disjointly supported sources. Smoothness of the kernel on
  Conf_k is argued graph by graph [PS, standard].

### Antiholomorphic translations are exact (the descent identity)
- **Prop. `ring:prop-descent` [P].** (1) Holomorphic: η_ȧ (derivation induced by the contraction ι_{∂/∂x^{-ȧ}};
  = ¼∂/∂θ̄^ȧ of LLC eq. (6.37)) satisfies ŝ^hol η_ȧ + η_ȧ ŝ^hol = ∂/∂x^{-ȧ} **exactly, all orders** (η is skew for
  the BV pairing, commutes with ∂̄* and K_t, annihilates every ∫Ω∧[·]_{(0,2)}). (2) Physical:
  **Ĝ_ȧ := ι_{∞,ħ} η_ȧ T_twist,ħ + P_{ac,∞,ħ} ∂/∂x^{-ȧ}** satisfies ŝĜ_ȧ + Ĝ_ȧŝ = ∂/∂x^{-ȧ}, commutes with
  translations, and **T Ĝ_ȧ = η_ȧ T exactly**. This needs Q_- alone: it holds for every quantization of S(ξ_0),
  with or without the Ward identities of Q̄_ȧ.
- **Prop. `ring:prop-ward` [P as a conditional statement].** The super-Poincaré Ward identity: from Thm.
  physical-existence-full restricted to the d_A-stable quotient by (ξ^+, ω), at ξ^- = 1, the point-operator
  differential ŝ_ext = d + ŝ + ξ̄^ȧ D̂_ȧ + a^μ T̂_μ + … obeys ŝD̂_ȧ + D̂_ȧŝ = −2i(σ^μ)_{-ȧ}T̂_μ, [ŝ, T̂_μ] = 0. If
  the translation Ward identity T̂_μ − ∂_μ = ŝY_μ + Y_μŝ holds, Ĝ^SP_ȧ = −(i/4)(D̂_ȧ + 2iσ^μ_{-ȧ}Y_μ) is a second
  descent homotopy, and Ĝ^SP − Ĝ is an odd chain map commuting with translations.
  **[O]**: (i) the translation Ward identity in this BV form with the a^μ ghost; (ii) whether Ĝ^SP − Ĝ is
  null-homotopic (equivalently: odd translation-invariant chain maps with the quantum numbers of Q̄_ȧ are trivial
  up to homotopy). Nothing below depends on (i)–(ii): the draft uses Ĝ.
- **Def. `ring:def-descendant`, Lemma `ring:lem-descent` [P].** 𝐀 = exp(dx^{-ȧ}Ĝ_ȧ)A = A^(0) + A^(1) + A^(2);
  (ŝ + ∂̄)𝐀 = exp(dx Ĝ)(ŝA); descent equations; T𝐀 = exp(dx η)(TA). The descent uses [ŝ,Ĝ] = ∂̄ and [∂,Ĝ] = 0
  alone; {Ĝ_ȧ, Ĝ_ḃ} never enters (A^(2) contains the commutator). Table of form degrees.

### (a) The point-split product
- **eq. `ring:eq-BM` [C], Def. `ring:def-split`.** (A⋆_r B)[L] = ∫_{S³_r} Ω∧ω_BM(x) (A(x)B(0))_R[L].
- **Lemma `ring:lem-hartogs` [P]** (Hartogs, chain form): for a (δ+∂̄)-closed form on a punctured ball and a smooth
  ∂̄-closed (0,1)-form θ = ∂̄h, ∫_{S_ρ} Ω∧θ F^(0) = δ∫_{S_ρ} hΩ∧F^(1).
- **Thm. `ring:thm-split` [P].** (1) ŝ_L-closed; (2) r-independence with explicit annulus primitive
  −ŝ_L∫_V Ω∧ω_BM∧(A^(1)B)_R, and invariance under homologous 3-cycles (Stokes on C²∖0); (3) exact if A or B is
  exact; (4) BM reproduction: the class of (A(y)B(0))_R extends holomorphically across y = 0 with value the
  point-split product (no singular OPE terms on cohomology — the Hartogs phenomenon of [BGWW §2.2]).

### (b) The coincident product, its collision term, the correction
- **eq. `ring:eq-collision`, `ring:eq-collision-one` [P, from the article].** ŝ(AB) − (ŝA)B − (−1)^{|A|}AŝB =
  Σ ħ^n Φ^(n)_2(A,B) (Koszul brackets of the article's eq. wf-koszul); Φ^(n)_2 touches ≤ n+1 letters, ≥ 1 in each
  factor; at one loop Φ^(1)_2 is the biderivation of cross two-site kernels (open colour indices).
- **Def. `ring:def-aux`, Lemma `ring:lem-aux` [PS].** Decoupled free holomorphic pair (a_aux, b_aux) [GKW §4.3, LLC
  (6.11)]; independent auxiliary scale L' ∈ (0, ∞]; classical differential on F_aux; scale-L' line b^(0) → a^(1)
  is ω_BM(x)(1 + |x|²/4L')e^{−|x|²/4L'}.
- **Lemma `ring:lem-JA` [P].** Integrated descendant 𝒥_A = ∫Ω∧[𝐀 𝐚_aux]_{(0,2)}; ŝ_tot𝒥_A = 𝒥_{ŝA};
  T𝒥_A = 𝒥^hol_{TA}.
- **Prop. `ring:prop-deform` [P].** S + t𝒥_A + t'𝒥_{ŝA} is a quantization over (C[t,t'], dt' = ±t); its
  point-operator differential ŝ_tot + tδ_Aŝ + t'δ_{ŝA}ŝ obeys [ŝ, δ_Aŝ] = δ_{ŝA}ŝ; insertion identity
  (δ_AŝY)_R = (−1)^{|A|}ŝ_L𝒴_A + {𝒥_{A,R}, Y_R}_L − 𝒴_{ŝY}.
- **Def. `ring:def-marked`.** **A⋆B := [δ_Aŝ(b^(0)_aux B)]_{aux=0}**, {A,B}^{(n),γ} := its ħ^n part. Physically:
  switch on the integrated supersymmetric descendant of A coupled to the auxiliary field and record how the
  quantum differential acting on b^(0)_aux B changes; the auxiliary-contracted part is A⋆B.
- **Thm. `ring:thm-marked` [P for (1)–(4); PS for the Ĝ-part of (5)].** (1) local, {A,B}^{(0),γ} = AB;
  (2) **exact Leibniz rule** ŝ(A⋆B) = (ŝA)⋆B + (−1)^{|A|}A⋆ŝB for all A, B; (3) **strict units** 1⋆B = B = B⋆1;
  (4) s{A,B}^{(1),γ} = −Φ^(1)_2(A,B) for s-closed A, B (the one-loop repair of the coincident product);
  (5) finite collision counterterms (the "finite counterterm choice" of the coincident product) and changes of Ĝ
  by ŝ-commutators change ⋆ by [ŝ, h].
- **Cor. `ring:cor-d1` [P] — finding for the article.** d_1 is a graded derivation of BPS_1. Hence the one-loop
  Koszul bracket ⟨X,Y⟩_1 of Thm. `ren-bracket` (eq. `ren-bracket`), as stated on BPS_1 × BPS_1, is identically
  zero; its universal content is the open-index two-site kernel on letters (Lemma `ren-two-site`), which enters d_1
  through words of non-closed letters. **Recommendation:** restate Thm. `ren-bracket` on the letter algebra (open
  colour indices) rather than on BPS_1; the consequences (i)–(iv) listed after it already use letters.

### (a) = (b)
- **Thm. `ring:thm-compare` [P].** For ŝ-closed A, B:
  (A⋆B)_R(0)[L] = (A⋆_rB)[L] + ŝ_L ∫_{B_r} Ω∧ω_BM∧(A^(1)(x)B(0))^coll_R[L]
  (physical counterpart of LLC Thm. 6.6). Proof: the insertion identity of Prop. `ring:prop-deform` at auxiliary
  scale ∞ gives (A⋆B)_R = ŝ_L∫_{C²}Ω∧ω_BM∧(A^(1)B)^coll_R; Stokes outside the ball gives the sphere term; the
  overall sign is fixed by the tree level. No explicit collision analysis is needed — the locality of the collision
  term is the locality of δ_Aŝ (Input costello(3) over the dg base). Primitive supported in B_r up to Gaussian
  tails at scale L. Consequence: the point-split products obey the ring axioms in the scale-L cohomology of
  observables on balls (paragraph after Thm. `ring:thm-ring`).

### Ring axioms
- **Lemma `ring:lem-parallel` [P].** Parallel auxiliary lines vanish: both lines b^(0) → a^(1) are
  f(|x|) x^-_ȧ dx^{-ȧ} at the same displacement; their wedge is zero (form-degree count excludes every other
  pairing). Physical form of LLC eq. (6.25), independent of the physical lines.
- **Prop. `ring:prop-common-root` [P].** A⋆(D⋆B) − (−1)^{|A||D|}D⋆(A⋆B) = ŝH(A,D,B), from the doubly deformed
  quantization over 𝔹 = C[t_1,t_2,u], du = t_1t_2, where u absorbs the t_1t_2 QME defect E_AD (the dressed bracket of
  the two integrated descendants); Prop. amwi_op over 𝔹 gives the quadratic identity eq. `ring:eq-quadratic`.
- **Thm. `ring:thm-ring` [P].** (1) H(F[[ħ]], ŝ) with [A][B] = [A⋆B] is associative, graded-commutative, unital;
  (2) on every page BPS_r the product is the classical product of leading representatives, associative,
  graded-commutative, unital, d_r is a graded derivation, BPS_{r+1} = H(BPS_r, d_r) as algebras; (3) independence
  of choices.

### Comparison with the holomorphic twist
- **Lemma `ring:lem-twist-aux` [P at the article's level].** Thm. obs(1) over the dg bases with auxiliary pairs; T
  acts as T⊗id; the deformed physical quantization goes to the holomorphic one at W̄(ħ) deformed by 𝒥^hol_{TA}.
- **Thm. `ring:thm-twist` [P; 𝒯^⋆ = O(ħ) PS].** (1) T(A⋆B) − TA ⋆_hol TB = ŝ^hol 𝒯^⋆(A,B) for closed A, B, with
  the explicit homotopy 𝒯^⋆(A,B) = (−1)^{|A|}[T'_A(b^(0)_aux B)]_{aux=0} (bilinear part of the twist; general case
  [ŝ,𝒯^⋆]); ⋆_hol is the published marked product (LLC eq. (6.11)) — the holomorphic deformation by 𝒥^hol
  reproduces LLC's {Aa, b_aux B}_I via LLC eq. (6.3). (2) **T is an isomorphism of graded-commutative algebras
  H(F[[ħ]], ŝ^phys) ≅ H(F_hol[[ħ]], ŝ^hol(W̄(ħ))), and on every page (BPS_r^phys, ·, d_r) ≅ (BPS_r^hol(W̄(ħ)), ·,
  d_r).** The page statement holds unconditionally (both page products are classical, the page map is induced by
  the multiplicative π_∞).
- **Prop. `ring:prop-transfer` [P].** Closed formula for a homotopic representative of the corrected coincident
  product:
  A⋆'B = AB − P_{ac,∞,ħ} Φ_2(A,B) + ι_{∞,ħ}(TA ⋆_hol TB − T(AB)); exact Leibniz; T(A⋆'B) = TA⋆_hol TB exactly;
  ⋆ − ⋆' = [ŝ, ι𝒯^⋆ + P(⋆ − ⋆')]. One-loop term eq. `ring:eq-transfer-one`: −P_{ac,∞}Φ^(1)_2 + ι_∞(LLC triangle −
  Koszul bracket of T^(1)).
- **Cor. `ring:cor-cdsw` [P].** In the prescription of Prop. connection(2) (T = π_∞), products of ŝ-closed operators
  built from φ̄, λ̄ and holomorphic covariant derivatives have twist equal to the classical product modulo exact
  terms at every loop order (LLC Cor. 6.5) — the semi-chiral counterpart of [CDSW §2.1, eqs. (2.1)–(2.3)]; quantum
  corrections act through relations (d_r), as the generalized Konishi anomaly does in [CDSW §3].

### One loop
- **Prop. `ring:prop-one-loop` [P].** For s-closed A, B: s{A,B}^{(1),γ} = −Φ^(1)_2(A,B);
  π_∞{A,B}^{(1),γ} = {S_hol,int, π_∞A, π_∞B}^{γ,0} − K_{T^(1)}(A,B) + s_hol𝒯^⋆_1(A,B) with
  K_{T^(1)}(A,B) = T^(1)(AB) − T^(1)(A)π_∞B − π_∞A T^(1)(B) (zero in the prescription of Prop. connection(2));
  π_∞Φ^(1)_2(A,B) = −s_hol{S_hol,int, π_∞A, π_∞B}^{γ,0} + s_hol K_{T^(1)}(A,B).
  Graph classes (Figure `ring:fig-marked`): marked bubble, marked triangle (+ counterterm vertices), one cut per graph;
  collision graphs = one-loop s_1 graphs on AB touching one letter of each factor.

## The proposed one-loop check (Example `ring:ex-check`) — not run here

Theory: N=1 SYM with one adjoint chiral multiplet at W = W̄ = 0 (the `y = ybar = 0` setting of
`stage31/oneloop/ol_engine.py`; the Stage 24 machinery `stage24/q1_pairs.py`, `stage24/q1_transport.py` supplies the
open-index two-site kernels and the one-loop transport U_1 between the standard and the split gauge).
Operators: A = tr(φ̄φ̄) = κ^{XY}φ̄_Xφ̄_Y and K = tr(φ̄ψ̂_+) (Q_+-descendant of the Konishi superfield), both s-closed.

Expected:
1. s_1 A is s-exact; d_r[A] = 0 for all r (no ψ̂_+ / f̂ letters; LLC Cor. 4.12).
2. d_1[K] = (i√2 g²/16π²) T(adj) [κ_{CD} λ̄_ȧ^C λ̄^{ȧD}] (article, consequence (iii) of Thm. ren-bracket).
3. **Product rule for the anomaly (scheme-, gauge-, counterterm-independent): d_1[A K] = [A] d_1[K] in BPS_1.** The
   cross graphs between ψ̂_+ ∈ K and either φ̄ ∈ A (which join the two traces into one) must add an s-exact term.
4. Chain-level: Φ^(1)_2(A,K) = s_1(AK) − (s_1A)K − A(s_1K) = −s{A,K}^{(1),γ}, and (eq. `ring:eq-check`)
   π_∞Φ^(1)_2(A,K) + s_hol[ i√2 (g/32π²) C_{EX}^Y (∂_{+ȧ}c^E)(∂_+^ȧ γ^X) γ_Y ] = s_hol K_{T^(1)}(A,K),
   where the bracket is LLC's one-loop marked triangle (eq. (6.31) / proof of Example 6.7) with π_∞K = i√2 γ_Xβ^X;
   K_{T^(1)} vanishes in the split gauge on completed letters and is the Koszul bracket of the Stage 24 transport
   U_1 in the standard gauge. Physical primitive (via π_∞λ̄ = −½∂_+c):
   {A,K}^{(1),γ} ≐ −i√2 (g/16π²) C_{EX}^Y λ̄_ȧ^E (∇_+^ȧ φ̄)^X φ̄_Y (mod s-closed + lift of the right side);
   Φ^(1)_2(A,K) is a single-trace g²/16π² combination λ̄λ̄φ̄φ̄ with colour tensor C_{EX}^Y C^X_{FZ} symmetrized in (E,F).
   The numerical prefactor and overall sign are transcribed from LLC's N=4 superfield normalization restricted to one
   flavour; the engine run fixes the sign in the article's C111 conventions.
Cost: s_1 on a three-letter word with open colour indices across two traces (pairs only, one loop), plus U_1 on the
same pairs — light by the Stage 31 timings (≤ 1.5 GB per run). N=4 alternative: A = tr(φ̄_1φ̄_2),
D = tr(φ̄_3ψ̂_+^2) (LLC Example 6.7), which also tests the nonzero chain-level associator.

## Bracket identities used (for merging with `stage33/brackets/`)

Notation as agreed: k-ary bracket at loop order n {𝒪_1,…,𝒪_k}^{(n)}; marked {…}^{(n),γ}; nilpotent sources t_i
(plus dg partners t'_i and, for two deformations, u with du = t_1t_2).
1. One-source master identity (article Prop. amwi_op / wf-master), used over dg bases.
2. **Separated-point two- and three-source identity** (Lemma `ring:lem-separated`): ŝ_L acts as a derivation on joint
   insertions with disjoint supports — the k-source identity with all mixed brackets vanishing by locality.
3. **One integrated + one point insertion (the binary dressed bracket with one integrated entry):**
   δ_Aŝ(Y) = Σ_n ħ^n {𝒥_A, Y}^{(n)} (dressed by interaction vertices), with [ŝ, δ_Aŝ] = δ_{ŝA}ŝ (eq.
   `ring:eq-deform`) — the two-input quadratic (L∞) identity; marked product {A,B}^{(n),γ} = aux-free part of
   {𝒥_A, b^(0)_aux B}^{(n)}.
4. **Two integrated + one point insertion with two marked lines** (eq. `ring:eq-quadratic`):
   (−1)^{(|A|+1)|D|}δ_Aδ_D + (−1)^{|A|}δ_Dδ_A + (−1)^{|A|+|D|}ŝδ_{AD} + δ_{AD}ŝ − δ_{E_AD} = 0,
   with E_AD = Σħ^n{𝒥_A, 𝒥_D}^{(n)} the binary bracket of the two integrated descendants and
   δ_{AD}(Y) the ternary bracket {𝒥_A, 𝒥_D, Y}; this is the three-input quadratic identity (LLC eq. (6.23)).
5. Parallel-mark vanishing (Lemma `ring:lem-parallel`) — form-degree statement on the auxiliary lines.
6. The twisted counterparts are LLC eqs. (6.3), (6.11), (6.13), (6.23), (6.25).
General k and the full L∞ relations: `stage33/brackets`.

## Open points

1. **[O]** Translation Ward identity with the a^μ ghost and identification of the Q̄-built homotopy Ĝ^SP with Ĝ up
   to homotopy (Prop. `ring:prop-ward`). Physically: is the quantum descendant built with the antichiral supercharges
   the same, up to homotopy, as the one transported from the twist? Classically both reduce to the antichiral
   variation; the products built from either agree in the scale-L ball cohomology (the point-split product uses
   A^(0) alone), but a local-operator statement needs (ii) above.
2. **[PS]** Smoothness of separated joint insertions on Conf_k (Lemma `ring:lem-separated`(1)) and the
   independence of the auxiliary scale (Lemma `ring:lem-aux`(1)) are argued, not written out graph by graph.
3. **[PS]** 𝒯^⋆ = O(ħ) (Thm. `ring:thm-twist`) rests on a loop-counting argument for the bilinear part of the
   twist; nothing on cohomology or pages depends on it (it enters Prop. `ring:prop-one-loop`(2) at order ħ).
4. **[O]** Local-operator version of the purely physical Hartogs argument: the point-split ring axioms are proved
   in the cohomology of observables on balls; the passage to local operators goes through the marked product (done)
   rather than through an injectivity statement F[[ħ]] → H(Obs^q(B)) (not proved; it would be the
   factorization-algebra form of the state–operator map for the twisted theory [CG2]).
5. **[O]** Higher operations: λ-brackets (secondary products of degree −1, ∮ e^{λ·z} Ω∧A^(1)B, [BGKWWY eq. (2.18)],
   [BGWW §2.2]) in the physical theory are defined by the same descent; their Jacobi/compatibility relations with ⋆
   and a physical statement of the A∞/L∞ structure are not treated here.
6. The chain-level associator is nonzero (LLC Example 6.7); only its class vanishes. The draft proves associativity
   on H(ŝ) and on pages.

## Citations checked against primary sources (2026-12-01)

- Gaiotto–Kulp–Wu, *Higher Operations in Perturbation Theory*, arXiv:2403.13049 — §4.3 "Composite BRST Anomalies and
  Regularized Products" (auxiliary theory, modified brackets {…}^{γ,z} eq. (4.18), quadratic axioms (4.19), the
  regularized product as the segment graph), §4.5 "Interacting Brackets" (eqs. (4.44)–(4.45)); footnote 15: BRST
  symmetry need not obey the Leibniz rule on regularized products. The JHEP 05 (2025) 230 reference is taken from the
  article's bibliography; the arXiv abstract page lists no journal reference.
- **Correction to the request:** arXiv:2207.14321 is Budzik–Gaiotto–Kulp–**Wu–Yu** (no Williams), *Feynman Diagrams
  in Four-Dimensional Holomorphic Theories and the Operatope*, JHEP 07 (2023) 127 (§3 quadratic identity, §5
  operations). The paper with Williams is Budzik–Gaiotto–Kulp–Williams–Wu–Yu, *Semi-Chiral Operators in 4d N=1 Gauge
  Theories*, arXiv:2306.01039, JHEP 05 (2024) 245: §2.2 eq. (2.7) O[θ̄] = e^{θ̄^αQ̄_α}O^(0), descent (2.9)–(2.12);
  §2.3 modes in H^{n,•}(C^n∖0), BM kernel, regularized products, footnote 16 eq. (2.17) (BM formula, Q-exact
  correction), λ-bracket (2.18); footnote 28 (Leibniz for the loop-corrected product, non-associativity). Both are
  cited correctly in `ring.tex`.
- Bomans–Garner–Williams–Wu, *Unravelling the Holomorphic Twist II: Anomalies and Extended Supersymmetry*,
  arXiv:2509.16737 — §2.2 "Higher operations": Hartogs forbids singular OPE terms of Q-closed operators; secondary
  brackets (2.10) with ρ ∈ H^{0,•}(C²∖0), BM kernel (2.9), λ-bracket (2.11).
- Cachazo–Douglas–Seiberg–Witten, arXiv:hep-th/0211170, JHEP 12 (2002) 071 — §2.1 "The Chiral Ring", eqs.
  (2.1)–(2.3): ∂O = {Q̄, [Q, O]}, position independence, factorization, no contact terms; §3 "The Generalized Konishi
  Anomaly".
- Fröb, CMP 372 (2019) 281, arXiv:1803.10235 — abstract: quantum BRST differential, quantum antibracket and higher
  anomalies form an L∞ algebra; contact terms making multi-insertion time-ordered products well defined on cohomology.
  Cited at the separated-point Ward identity. Every bibliography entry of `main.tex` is cited in `ring.tex`.
- Costello–Gwilliam vol. 2 — cited without locators (no local copy found).
