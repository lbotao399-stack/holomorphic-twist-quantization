# Stage 32 — deformations of general N=1 theories, the loop corrections s_n, and the twist

Author's request (2026-11-30): study the deformation freedom (the full δS allowed by the QME) and how
deformations of the original theory are transformed into the twisted one, for general theories
(arbitrary Kähler potential, gauge kinetic function, superpotentials of any degree, higher-derivative
terms), and relate it to s_n.

Files
- `deformations.tex` — drop-in section (labels prefixed `dfm:`), article macros; can be `\input` after
  `article_rewrite/ch07_all_loop.tex`.
- `main.tex` + `preamble.tex` — standalone wrapper; `xr-hyper` resolves references to
  `article_rewrite/main.aux` and (prefix `W-`) `stage31/report/main.aux`. `main.pdf`: 15 pages, clean build
  (0 errors, 0 undefined references, 0 overfull boxes).
- `checks/jacobian_ring.py` → `checks/jacobian_ring.json` — exact linear algebra (Fractions) for the
  Jacobian-ring benchmark. Peak RSS 19 MB, 0.1 s.

Labels used below: **[P]** proved in the draft (complete argument), **[PS]** proof sketch (argument given,
one step not fully written out), **[C]** computed (script), **[Conj]** conjecture / open.
Conventions: article signs (`e^{-S/ħ}`, `S_hol ⊃ -∫Ω∧[W̄(γ)]`), `ξ := ξ^-`, `w = ½∂_+c`.

## 1. Deformations and s_n (Section 1.1)

- **Def. 1.1 / Prop. 1.2 [P].** A first-order deformation δS = Σ ħ^k δS_k of a quantization is an
  integrated operator such that `S_int + δ·δS` (δ²=0, constant source) is a quantization. This holds
  precisely when `ŝ δS = 0`, i.e. the hierarchy
  `s_0 δS_0 = 0, s_0 δS_k = -Σ_{m=1}^k s_m δS_{k-m}` — identical to Fröb CMP 372 (2019) eq. (222)
  (𝗌 = s_0, 𝗊^(ℓ) = s_ℓ). Equivalence (homotopy constant mod δ) ⇔ difference is ŝ-exact; so the tangent
  space is `Def(S) = H^0(Oloc[[ħ]], ŝ)`. Proof: QME over C[δ]/δ² + Prop. amwi_op (injectivity), explicit
  homotopy `S + δ(δS + tŝΨ)_R + δ dt Ψ_R`.
- **Thm 1.3 [P].** Obstructions are page differentials of ŝ on integrated operators: δS_0 extends through
  ħ^N iff it is an (N+1)-cycle; the obstruction at each step is `d_r[δS_0] ∈ E_r^1`; all orders via the
  Milnor sequence (Weibel §3.5).
- **Cor. 1.4 [P].** Step 0 of the stage-31 workflow refined: the action freedom z_n ∈ H^0 at order ħ^n
  extends through order ħ^{n+r} (r ≤ n−1) iff z_n is an (r+1)-cycle; obstruction d_r[z_n].

## 2. The constant ghost: Q_- -exact = ξ-torsion (Section 1.2)

- **Lemma 1.5 [P] (localization).** `S_ξ = S_phys + ∫((s_BRST + ξQ_-)φ)φ^‡` is linear in ξ for any
  Q_- -invariant off-shell Lagrangian (transformations Lagrangian-independent: Brandt 2003 §9(a), §10(i)).
  `φ(X) = Σ ξ^{-k} X^{(k)}` is an isomorphism `(Oloc, s_{ξ=1}) ≅ (C_ξ[ξ^{-1}]^0, ξ^{-1}s_ξ)`; hence
  `H(C_tw) ≅ colim(H^0 →ξ H^1 →ξ …)` and `ker(H^0(C_ξ) → H(C_tw)) = ξ-torsion`. Same for ŝ and all pages.
- **Thm 1.6 [P] (classical classification, general N=1).**
  (1) Any D-term ∫d⁴θ K (K any gauge-invariant superfield, covariant derivatives allowed) and any chiral
  F-term ∫d²θ F obey `ξ δS = s_ξ(−Ψ_{K,F})`, `Ψ_{K,F} = ∫[∫dθ^+d²θ̄ K + ∫dθ^+ F]_{θ^-=0}` (article eq.
  app-half-superspace, published eq. (3.2)). (2) Antichiral F-terms ∫d²θ̄ P(Φ̄, W̄_ȧ) are closed and map to
  `−∫Ω∧[P(γ,w)]_(0,2)` (published eqs. (3.8), (3.11), (3.19)–(3.20), App. D (D.2)).
  (3) For semisimple g (no linear multiplets) every Lorentz-invariant N=1 deformation is Brandt's (7.6)
  `D²[A_1(φ,λ)+D̄²B_1(T)] + D̄²[Ā_2(φ̄,λ̄)+D²B̄_2(T)]` (comment m) of §7; general Lagrangians §10); all
  terms except D̄²Ā_2 are ξ-torsion, and D̄²Ā_2 ↦ −∫Ω∧[Ā_2(γ,w)].
- Dictionary table (Table 1.1): Kähler, higher-derivative D-terms, chiral W, chiral τ(Φ)WW, FI terms → 0;
  antichiral W̄ → potential; τ̄(Φ̄)W̄W̄ → `−∫Ω∧[τ̄(γ) w w]` (zero for constant τ̄; published eq. (3.21)).

## 3. The twist of deformations (Section 1.3)

- **Lemma 1.7 [PS].** The twist map exists for general theories with canonical quadratic part: dressing
  (with a finite Stückelberg–Petermann Z_dress instead of id), transport, pushforward are stated for
  arbitrary local interactions; π_∞ is the HPL transfer; π_∞(S_cl) is homotopic to S_hol[W̄(γ,w)]
  (published canonical transformation (3.2)–(3.6) + uniqueness of transfer up to canonical transformation).
- **Thm 1.8 [P given Lemma 1.7].** `T_twist,ħ` on integrated operators is a filtered quasi-isomorphism
  `(Oloc(E)[[ħ]], ŝ^phys) ≃ (Oloc(E_hol)[[ħ]], ŝ^hol)`; identifies H^{-1}, H^0, H^1 and all pages; composed
  with localization gives the dictionary `Def_ξ → H(hol)` with kernel = ξ-torsion. A classical deformation
  whose twisted class is a potential extends to all orders (explicit cocycle construction).
  The identification of the classical part with the letter dictionary is [PS] for non-polynomial P.
- **Prop. 1.9 [P] (twisted non-renormalization).** Out-degree: vertices of any potential
  `∫Ω∧[P(γ,w)]` (incl. W̄(γ,w) of any degree, w-dependence) have out-degree 0, so every connected graph
  containing one is a tree. Hence: S_hol[W̄] needs no counterterms, is one-loop exact, its one-loop part
  (gauge/matter wheels) is W̄-independent; `ŝ^hol ∫Ω∧[P] = 0` (potential deformations unobstructed,
  d_r = 0); out-degree-one operators have `ŝ^hol M = s_hol M + ħ s_1^hol M`.
- **Cor. 1.10 [P given Lemma 1.7].** A general N=1 theory (any K, τ, W, W̄, higher derivatives, linear
  matter) has quantizations to all orders if κ^R = 0; necessary as well when W̄ has no pure-w part.
- **Prop. 1.11 [P] (Euler–Lagrange test / Jacobian ring).** A derivative-free, w-free potential
  ∫Ω∧[P(γ)] exact ⇒ P ∈ J + K (J Jacobian ideal of W̄^0, K = {Q : ∂Q ∈ J}); W̄^0 quasi-homogeneous ⇒
  K ⊂ J + C ⇒ P ∈ J^G + C; conversely J^G is exact when W̄ is w-independent. Classes = (C[[R*]]/J)^G / C.
  Marginal sector reproduces Thm def(1) `W_R/(f·W̄)`.
- **[C] Table 1.2** (`checks/jacobian_ring.py`, exact, truncation m^14 and m^16 agree):
  γ³: μ=2; γ⁴: μ=3; γ⁶: μ=5; D4 γ1³+γ2³: μ=4; D5 γ1²γ2+γ2⁴: μ=5; E6 γ1³+γ2⁴: μ=6 — all with
  τ=μ and gap dim(J+K+C)/(J+C) = 0, so μ−1 derivative-free classes. Non-quasi-homogeneous
  γ1⁵+γ2⁵+γ1²γ2²: μ=11, τ=10, gap = 1 (the direction of W̄ itself stays undecided).
- **Prop. 1.12 [P] (field-dependent gauge kinetic function, abelian + neutral moduli).** Twisted image
  `−∫Ω∧[τ̄(γ)w w] = ¼∫Ω∧[∂τ̄ ∂_+γ c ∂_+c]`; exact iff τ̄ ∈ J + K (qh: τ̄ ∈ J + C); for W̄=0 iff τ̄ const.
  Answer to "which part survives": never τ(Φ), never constants; the field dependence of τ̄(Φ̄) modulo
  chiral-ring relations. Non-abelian with charged matter: [Conj].

## 4. Quantum statements (Section 1.4)

- **Thm 1.13 [P given Lemma 1.7]** (generalizes Prop. delta-s / Thm ct-independence / Lemma
  first-order-variation): first differing order δS is s_0-closed, `ŝ'−ŝ = ħ^n({δS,−}+[s_0,ζ_n])`;
  twisted quantizations differ by the class `R_tw[δS]`: D-terms, chiral F-terms, constant gauge couplings,
  redefinitions invisible; antichiral terms shift the potential; pages agree for r<n, d_n' = d_n at the
  shifted holomorphic theory.
- **Prop. 1.14 (group of redefinitions).** (1) [P] `M_f = −∫Ω∧[f_I(γ,w)β^I]`,
  `s_hol M_f = −∫Ω∧[f·∂W̄]`, `ŝ^hol M_f = s_hol M_f + ħ s_1^hol M_f` exactly. (2) [PS] twisted
  generalized Konishi anomaly `s_1^hol M_f = −(g²/16π²)∫Ω∧[∂^J f_I (t_A t_B)^I_J w^A·w^B]` (+exact); trace
  normalization from article eq. konishi-coincident (s_1[γβ] = (g²/16π²) tr_R(w w)); spectator structure as
  CDSW §3.1 eqs. (3.13)–(3.14). (3) [P] linear f (flavour rotations): total derivative, no anomaly →
  recovers exp(ħ f) of Thm def(2). Consequence: the redefinition group acts on W̄(γ,w) by
  `W̄ ↦ W̄ + ε(f·∂W̄ + ħ(g²/16π²)∂f·tt·ww)`: anomalous shift of the field-dependent antichiral gauge
  kinetic function, one-loop exact by out-degree.
- **Thm 1.15 [P given Lemma 1.7] (twisted non-renormalization, general).**
  `[T_twist(ρ_λ S)] = D_λ^*[T_twist(S)]` (classical scaling of couplings, any choice of R-charges for the
  dilation weights). Scale dependence of all counterterms = classical scaling of the antichiral potential +
  homotopy (field redefinition of the twisted theory). If the homotopy is generated by M_f:
  `β_W̄ = β^cl + f^rg·∂W̄ + ħ(g²/16π²)∂f^rg·tt·ww` (generalized anomalous dimension f^rg); marginal sector
  → `β_W̄ = γ_Φ̄·W̄` of Thm rg-wbar(3).
- **Prop. 1.16 [P].** Q_- -exact couplings move by homotopy: `S_t = S + tX`, X = D-term + chiral F-term
  (no quadratic part) satisfies `S_t = exp(t{Ψ_{K,F},−})S_0` exactly; quantizations transport along t
  (Costello Ch. 5, as Thm path), ŝ conjugated, matched holomorphic theory constant.

## 5. Benchmarks (Section 1.5)

- **Konishi rescaling.** Twisted side [P]: rescaling of antichiral letters = M(1); `s_hol M(1) = −∫γ∂W̄`;
  `ŝ^hol M(1) = s_hol M(1)` since the integrated local bracket `⟨γ,β⟩_1 = (g²/16π²)tr_R(w w)` is a
  holomorphic total derivative. Physical side [PS]: in H^0(C_ξ[[ħ]], ŝ_ξ),
  `[∫d⁴θ J + ∫d²θ̄ Φ̄∂W̄] = −(ħ g² T(R)/4π²)[∫d²θ̄ K̄]`, K̄ = −¼κW̄W̄: the classical rescaling of (K, W̄)
  equals at one loop the shift K̄ ↦ (1 − εħg²T/4π²)K̄ of the antichiral gauge kinetic term; lowest
  component = Prop. konishi-norm (CDSW normalization); the passage lowest→top component is the sketched
  step. All three classes are ξ-torsion, consistent with the twisted side.
- **Kähler deformation** K = Φ̄Φ + (c/4)(Φ̄Φ)² [P]: ξ-torsion; quantizations at c and 0 correspond,
  pages/Q_n/chiral ring c-independent at all loops; the D-term runs, but as a homotopy.
- **Higher-degree W̄ = (λ/k)Φ̄^k** [P,C]: twisted deformations γ,…,γ^{k−2} (k−2 classes), no loop
  corrections; effect on local-operator s_n: `d/dε Q_n O[I+εγ^j] = (1/n!){γ^j, I,…,I, O}` (published
  eq. (2.4)) = spider graphs with body γ^j (published §7). Relevant deformations break U(1)_R, hence the
  Z/2 grading.
- **τ̄(Φ̄_0) for u(1) + neutral modulus** [P]: τ̄ = Φ̄_0 nontrivial; with W̄ = (λ/3)Φ̄_0³, τ̄ = Φ̄_0² becomes
  trivial while τ̄ = Φ̄_0 stays nontrivial.

## 6. Open (Section 1.6, "Further calculations")

1. [Conj] For semisimple g, linear matter: H^0(Oloc(E_hol), s_hol)^{SU(2)_-} is spanned by out-degree-0
   functionals (potentials in γ, w and holomorphic jets). Proved in the marginal sector (App. C). With it,
   every quantization is matched to a counterterm-free holomorphic theory at a potential W̄(ħ)(γ,w), unique
   modulo the anomalous redefinition group; without it, "matched holomorphic theory" is the homotopy class.
2. Non-quasi-homogeneous W̄: is ∫Ω∧[W̄^0] exact when W̄^0 ∉ J? (gap = 1 in Table 1.2.)
3. τ̄-test for non-abelian g with charged matter (linearized gauge action enters the EL test).
4. Direct open-index computation of the M_f triangle (would promote Prop. 1.14(2) to [P]).
5. Abelian factors: twisted images of Brandt's (7.5) Noether/Chern–Simons-type couplings.
6. Konishi top-component step in a scheme preserving Q_- alone (operator mixing of ∫d⁴θJ with ∫d²θ̄K̄ is a ξ-torsion
   freedom).

## 7. Citations (verified this stage by reading the source)

- Barnich–Brandt–Henneaux, Phys. Rept. 338 (2000) 439–569, hep-th/0002245 (v3): Thm 4.1 (EL derivative
  ⇔ total derivative), §2.3 item 2 and §12.2 (H^{0,n}(s|d) = deformations/counterterms, trivial = field
  redefinitions; semisimple ⇒ antifield-independent representatives), §4.7 (effective theories). arXiv
  abstract page + PDF text.
- Barnich–Henneaux, PLB 311 (1993) 123–129, hep-th/9304057 (abstract page): deformations of the master
  equation ↔ local BRST cohomology (cited without locator).
- Brandt, JHEP 04 (2003) 035, hep-th/0212070 (v2): §7 (deformations ↔ H^{0,4}(s_ext|d), eq. (7.6) generic
  invariants, (7.8) anomaly, comment f) off-shell form, comment m) semisimple exhaustion "to all
  orders!"), §9(a) auxiliary fields, §10 (general/effective Lagrangians, (10.1) incl. field-dependent
  G_ij(φ)λλ, items (i)–(ix)), Lemma 3.1, Lemma 6.6 (H(s_susy,T_inv), QDS). PDF text read.
- Brandt, Supersymmetry algebra cohomology I, J. Math. Phys. 51 (2010) 122302, arXiv:0911.2118;
  III, J. Math. Phys. 52 (2011) 052301, arXiv:1005.2102 (abstract pages; listed for the general framework,
  no theorem locators used).
- Piguet–Sorella, Algebraic Renormalization, Lecture Notes in Physics Monographs m28, Springer 1995
  (bibliographic data confirmed; Springer TOC behind login, so no chapter locators are cited).
- Fröb, CMP 372 (2019) 281–341, arXiv:1803.10235 v3: eqs. (222), (223), Thm 11 (210)–(211) — from the
  stage-31 verified note `stage31/notes/paqft_mwi.md`.
- Cachazo–Douglas–Seiberg–Witten, JHEP 12 (2002) 071, hep-th/0211170: §3.1 eqs. (3.13)–(3.14)
  (generalized Konishi anomaly, spectator argument). PDF text read.
- Li–Liu–Chang, arXiv:2611.24160 (local v2 source/aux): eqs. (2.2), (2.4), (3.2)–(3.8), (3.11), (3.19)–(3.21),
  §7 (spiders), App. D (D.2), (D.6). Equation numbers from the compiled `main.aux` of the local v2.
- Not cited (could not be read): Brandt NPB 392 (1993) 428 (not on arXiv).
