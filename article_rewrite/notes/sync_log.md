# Sync log with the author's live article (~/.gemini/antigravity/scratch/holomorphic-twist-article)

The live folder is the reference; GitHub article_current/ can lag behind it. Before every refinement round, and
again before committing, snapshot the live folder and port every hunk since the last ported snapshot.

| snapshot dir | taken | covers | ported into rewrite |
|---|---|---|---|
| source_new/ | 2026-11-30 | author C97–C122 | 44136a8 |
| source_c134/ | 2026-12-02 | GitHub article_current 902a43b (C123–C134) | ported |
| source_live/ | 2026-12-02, newest live .tex mtime: Dec 1 23:55 (sec3_action_gauges) | live folder incl. C135 (partly applied by the author) | ported |
| source_live2/ | 2026-12-02 00:36 (sec3_action_gauges 00:35, main.tex 00:18) | C136 (σ,t,t′,t″ affine path, \hchg red for parameter-dependent factors) | ch05 ported up to live 01:23:10 |
| source_live3/ | 2026-12-02 03:30 (sec4_diagrams 03:06; = GitHub 3b685d2) | C137 (Ch6–10 rewritten by the author, CT-trio lemma and −K_0 footnote to Ch4, colour-open Konishi) | ported; live re-checked 2026-12-02 04:45, unchanged |
| (no snapshot) | 2026-12-05 04:17 | live folder unchanged since Dec 2 03:07; origin/main = 78765cb (author's lecture_monograph, pulled) | nothing to port (three-paper split round) |
| (no snapshot) | 2026-12-05 08:38 | live folder unchanged since Dec 2 03:07; origin/main = d6e714a | nothing to port (reader tooling commit) |
| (no snapshot) | 2026-12-08 20:32 | live folder unchanged since Dec 2 03:07; origin/main = 24705dd | nothing to port (ordinary-cut / cut-forest round: Papers I–III, readers spliced) |
| (no snapshot) | 2026-12-08 21:41 | live folder unchanged since Dec 2 03:07; origin/main = 35e4b15 | nothing to port (page limit raised to about 60 by the author) |
| (no snapshot) | 2026-12-09 06:34 | live folder unchanged since Dec 2 03:07; origin/main = 30f597f | nothing to port (Paper I axiomatic edition, papers/I_dr_axiomatic; skill axiomatic-formula-paper) |
| (no snapshot) | 2026-12-09 06:58 | live folder unchanged since Dec 2 03:07; origin/main = 1bbf380 | nothing to port (sign checks for the Paper I axiomatic edition, papers/I_dr_axiomatic/checks) |
| (no snapshot) | 2026-12-09 07:48 | live folder unchanged since Dec 2 03:07; origin/main = 4cf65b3 | nothing to port (Paper I axiomatic round 2: origin names, leak audit, alpha_g) |
| (no snapshot) | 2026-12-09 09:11 | live folder unchanged since Dec 2 03:07; origin/main = 5b8f4f9 | nothing to port (Papers II and III axiomatic editions, papers/II_costello_axiomatic, papers/III_twist_axiomatic) |
| (no snapshot) | 2026-12-09 15:57 | live folder unchanged since Dec 2 03:07; origin/main = 71e1f13 | nothing to port (Paper I sign corrections in papers/I_dr via src/assemble.py SIGN_FIXES; Figure 3.2 label) |
| (no snapshot) | 2026-12-09 18:05 | live folder unchanged since Dec 2 03:07; origin/main = 7f6021e | nothing to port (Paper I axiomatic notation: S_0, S_cl, s_0={S_cl,-}, finite S_n, regularized Bianchi, change-of-prescription master equation; Paper II ghost-number phrase) |
- 2026-12-09: live folder checked before the II/III S'_n-S_n commit: no file newer than the previous check; no changes to merge.
| (no snapshot) | 2026-12-09 21:40 | live folder unchanged since Dec 2 03:07 (only .DS_Store); origin/main = 3f89804 | nothing to port (Paper I: d-dimensional lift and lift defect E_sharp, d-dimensional letters, no-symmetric-regulator section; papers/I_dr Lemma bmhv-pp D clause via assemble.py) |
| (no snapshot) | 2026-12-10 07:08 | live folder unchanged since Dec 2 03:07 (only .DS_Store); origin/main = 23d5de7 | nothing to port (Paper I both editions: whole-system d->4 limit, no four-dimensional external legs; 51 figures in the axiomatic edition) |
| (no snapshot) | 2026-12-10 18:55 | live folder unchanged since Dec 2 03:07 (only .DS_Store); origin/main = 17adee0 | nothing to port (Papers II and III axiomatic editions: figure density about one per two blocks) |

## 2026-12-10 — Paper I axiomatic: author corrections in blue
- Live author folder checked: no files newer than the previous entry.
- Paper I: σ⁰=i, γ=−iσ, γ₅=−γ⁰γ¹γ²γ³, λ=(λ,−λ̄) (ABJ sign follows); κ normalization, f_ab and f̄; no T_A; Ψ_LF/B′ elimination;
  𝔈_♯; 𝒪,𝒪′; F_d((ε)); ε^{−k}; RG-flow figure; Z_δ graded basis change; graded RME; Prop. 3.11 (continuations = finite renormalizations);
  abstract Q_1 sentence; one equation per map block. Papers II, III rebuilt for cross-references.

## 2026-12-10 — Papers II and III axiomatic: spinor convention of Paper I, in blue
- Live author folder checked: no files newer than the previous entry; origin/main = e66b2e4.
- II, III: σ⁰=i, σ̄=(i,−σ_j), ∂_{+\dot+}=∂₃+i∂₀, ∂_{−\dot−}=−∂₃+i∂₀; III: γ=−i(0 σ; σ̄ 0), x^{+\dot+}=−(x³−ix⁰), x^{−\dot−}=x³+ix⁰.
- III orientation: Ω∧d²x⁻=+8dx⁰∧dx¹∧dx²∧dx³ in the new labels; C² keeps the orientation of −Ω∧d²x⁻, so ∫_{C²}Ω∧d²x⁻f=−8∫d⁴x f,
  S_hol, the twist map and ∫_{S³}Ω∧ω_BM=1 are unchanged (checked numerically); d(Ω∧ω_BM)=−⅛δ⁽⁴⁾Ω∧d²x⁻.
- II, III: κ normalization line (C₂=h^∨; su_N: κ=2tr_N=δ); II §8: T_A^{(𝒳)} → t_A^{(𝒳)}.

## 2026-12-10 — Paper I axiomatic: f_ab lowering, explicit R_1, lift at hbar^0, change-of-prescription identity
- Live author folder checked: no files newer than the previous entry; origin/main = 2564d20.
- f_ab := −i(S_L)_a^c ε_{bc} f (indices lowered with the latter index of ε; value and right side unchanged, checked numerically).
- R_1 (pure SYM, Feynman gauge) = C₂α_g{S_cl, ⅓S_V − ¼∫κ((γ5ξ)λ‡)((γ5ξ)λ‡)} from s05:eq:qmesum; s_0S_1 = −R_1.
- [O]'|_{ħ⁰} = [O]|_{ħ⁰} = O^♯ (one lift); S'_tot = S_tot ⇒ id + Σħ^k(·)_k = Z_δ^{-1}Z_δ'.
- Prop 3.9 written with ½{S'_tot,S'_tot}_d, {S_tot, S'_tot − S_tot}_d; no σ_ε, no X.
- 2026-12-10 (later): live folder unchanged. Paper I Prop 3.9 rows merged (s_0(S'_k−S_k)=R_k−R'_k for k≥n; k=n: R'_n=R_n ⇒ s_0(S'_n−S_n)=0); one-loop announcement before Prop 4.5.

## 2026-12-11 — Paper I axiomatic: BPS_r preservation kinds, Z derivation, complete §5 graph lists, §6 to appendix
- Live author folder checked before commit: no files newer than the axiomatic Paper I sources.
- Def 3.8 / Prop 3.10: exact vs weak preservation of (BPS_r, d_r); Cor 4.7 split into coupling relabeling (weak) + s_0-commutator (exact).
- §5: four-step derivation of (5.10) Z factors with vertex graphs (c1),(c2); BRST graphs (t1),(t2),(u1)-(u5); all 12 Ward graphs; subgraphs (m1)-(m7). Glueball example moved to Appendix A.

## 2026-12-11 (later) — Paper I axiomatic: absorbing redefinitions, open-colour orders, §7 scope, no new notation
- Live author folder checked before commit: no files newer than the axiomatic Paper I sources; origin/main = 05ac396.
- §6: s_1(c^A f̃_B) red-boxed (6.10); order-by-order table (finitely many fields per letter/pair); δ_1 on words (one-site + pair);
  δ_1 f̃ = (ig²C₂/8π²)λ‡⁻ (λ‡ part of f̃ rescaled by 1+½C₂α_għ) ⇒ s_1'(f̃)=0 exactly; s_1'(c f̃) = −(g²/4π²)CCλ̄λ̄ exactly;
  s_1'(f̃f̃) via the Wch cancellation at g³, g⁴ (stage38/s0_algebra, stage38/ff_g4_open: 588 graphs, residual 1e-14).
- Prop 6.7: δ_1(s_0(cλ_+)) := s_1(cλ_+) ⇒ s_1'(cλ_+) = s_1'(s_0(cλ_+)) = 0.
- Glueball corollaries (old 6.6, 9.7) to Appendix A, Θ_i written out; θ′ → w; §9 without 𝔐, N_δ, N_c, (·|·), 𝓜, 𝓤.
- §7: k-letter decomposition; two-letter part at all g proved; k≥3 parts as graph data (m+n=1 from stage38/deriv_g3).
- §5 Calc 5.4: ξ² census of all rings with ω ≥ 0 (stage38/xi2_classes): (m8) Δ_SUSY–S_{λc'}–gCcλλ‡ = 0 (collapse + Fierz), with a gluon
  on the ghost line = 0, on λ = +⅛ħC₂α_g W; (m9), (m10) λλD‡ = 0; (m11) λ‡λ‡c = 0; ext. c' convergent. New eq (5.24):
  −¼ − ⅜ + ⅛ = −½ = V part of ∇_μλ in (m5). Values of (5.23), (5.25), S_1^susy unchanged.

## 2026-12-11 (ghost channels) — Paper I axiomatic: m+n=1 open-colour row after redefinitions
- Live author folder checked before commit: no files newer than this log (newest content 2026-12-02); origin/main = 78ba71e.
- §7 Prop 7.4(5), m+n=1 open colour (g², g³, Φ‡ = 0): s₁′[(∂₊ḃf̃)_A f̃_B] ≡ lift (7.9) − gC_{AXU}V₊ḃ^X × (6.15)|_{A→U},
  the connection term of ∇₊ḃ on A; A ↔ B for f̃_A(∂₊ḃf̃)_B. New eq (7.12): [∂₊ḃ, δ₁] = 0 and the (𝔠, ∂f̃) pair term
  −(g²/48π²)C^U_{EG}κ^{GH}C_{XDH}[(∂₊ḃV₊ȧ^E)λ̄^{ȧD} + 2V₊ȧ^E∂₊ḃλ̄^{ȧD} + 6(∂₊ȧV₊^{ȧE})λ̄_ḃ^D] at Φ‡ = 0, which removes every
  λ̄_ḃf₊₊f₊₊ term. Proof (5): exact on su(3), every Φ‡ = 0 channel (key dr-ghost → stage38/deriv_g3/ghost/verdict.py, 26 PASS).
- Independent check stage38/deriv_g3/ghost/jet_check.py (exact jets, c = 0, six colour pairs): coefficient of the connection
  term 1.000000000000, residual ≤ 7e-15; not removable by covariant F/δ-coloured P, Z, W pair terms (0.58–0.74).
- Not in the PDF (open): covariant word (∇f̃)_A f̃_B not run; Φ‡ ≠ 0 and ξ² channels; δ₁ on letters + pairs only; d-tensor δ₁; ḃ = 0.
- §7 equations after (7.11) renumber by +1 (new (7.12)).

## 2026-12-11 (fan kernel in DR) — Paper I axiomatic §10.1: every loop order in dimensional regularization
- Live author folder checked before commit: no files newer than this log (newest content 2026-12-02); origin/main = 06a3782.
- New blue subsection §10.1 (s11:sec:drfan): Axiom 10.11 (split gauge, fans, heat-kernel value, cited II, III, LLC, BGKWY),
  Def 10.12 (Dolbeault lines with d-dim denominators, hat cut −q̂²/q², contact line), Lemma 10.13 (hat Gaussian
  εU^ε∂_c log U, Euler Σ_c t_c∂_c log U = L), Lemma 10.14 (Ohm's law: every cut = t_c × one common factor; chain
  saturation; contact line 0; all-n form of II (5.21)), Prop 10.15 (red box 10.23: lim_{d→4} of every fan = fan kernel
  on R_n, via Kirchhoff map and Γ(1+nε)), Calc 10.16 (Γ_2, eight cotrees, 1/24), Cor 10.17 (HK vs DR partitions of unity;
  Feynman parameters at n = 1), Cor 10.18 (Paper I's scheme: n = 1, 2 exact; every n under III Prop S.5.6(2)).
- Figures 10.5 (fan, cuts, saturation), 10.6 (cotrees), 10.7 (R_1 chambers vs DR weights). Results-table row added.
- Checks stage39/dr_fan (closed_form, cramer, forms, flat: exact, n ≤ 4; weights_n Monte Carlo). main.pdf 60 pages.
- Not in the PDF (open): Feynman-gauge BMHV graphs at n ≥ 3; d-dim acZ lines; hat-odd remainder of the Feynman-gauge cut;
  a local d-dim action producing split-gauge lines; III grading item (2) status (Remark S.5.7).

## 2026-12-11 — Paper I axiomatic: evanescent singular counterterms; Cor 10.18 restated (stage40)

- Live folder checked: unchanged since 2026-12-02 03:07; origin/main fetched, no new commits.
- Section 8 (end, blue): Calculation 8.11, the one-loop pole of the matter two-point function with open indices,
  graphs (a) bar gluon, (b) hat gluon, (c) gaugino–scalar, (d) Yukawa; Figure 8.6. The pbar and phat coefficients
  differ (U(1) charges ±q, W = 0: s_1 = (g²q²/16π²)(Ψ̄γ^M∂_MΨ − 2Ψ̄γ̂∂̂Ψ)); (c), (d) give zero phat part for every
  representation, (a) adds one for complex R. Proposition 8.12: fates of an evanescent singular counterterm
  (tree Fin 0; one loop Prop 4.5; order n a forest vertex of C_n; another choice = finite local T, conjugation).
- Cor 10.18 every-n row: Q_n|_{n+1→2} + [Σ_{a+m+b=n, m<n} T_a Q_m (T⁻¹)_b]_{n+1→2} = III (6.4) = DR fan sum, with
  Z' = Z∘T the twist-adapted scheme (Axiom 2.11, II §3.3 gauge homotopy). The τ_BPS grading hypothesis is dropped.
- Results table: new row; fan-kernel row reworded. Bibliography: Machacek–Vaughn added. main.pdf 62 pages
  (last page: 7 bibliography lines; ten uncited bibliography entries left in place).
- Checks: stage40/evanescent/matter_pole.py (Clifford identities for 1 ≤ d−4 ≤ 4, projector identity, instances).
- Not in the PDF (open): the (c), (d) pbar values are the four-dimensional Machacek–Vaughn values, not recomputed in
  Paper I's conventions; gauge completion of the counterterm; the finite two-loop terms the evanescent poles produce;
  T for n ≥ 3 (Feynman-gauge sub-fans) not evaluated.

## 2026-12-16 — stage 41: covariant fan at every n, exact no-go (Paper I axiomatic edition)

- Live folder checked: no file newer than 2026-12-11. Remote had c218b1a (papers/I_dr_arxiv, the user's); no overlap with the files edited here.
- §12 (s12b_fan, the user's fan section): Lemma 12.16 covariant letters split the jets (closure (12.26), contractible pairs,
  ev quasi-isomorphism), Theorem 12.17 covariant fan with straight plus-direction lines and covariant page representatives;
  the sentence after (12.23) now points to Theorem 12.17. Figure 12.6.
- §11 (s12a_nogo): Lemma 11.2 one kernel for bracket and measure (Δ² obstruction of field-dependent kernels), Theorem 11.4
  defect expansion of s_1 in every regularization, Corollary 11.11 where the Konishi value sits (lift or master defect;
  Fujikawa / Konishi–Shizuya covariant regulators outside Definition 11.1). Figure 11.2. Fujikawa and KonishiShizuya now cited.
- Results table: five blue rows; map: "covariant" in the fan row; notation: F_∇.
- Build: 74 pages, 0 overfull, prose check passed, first-use and label checks clean.
- Checks: stage41/covariant/letters.py, stage41/kernel/bv_kernel*.py.
- Not in the PDF (open): no n ≥ 2 graph computation with external gluons; k ≥ 3 letter words undetermined; the ker ev
  remainder is fixed only up to the acyclic ideal; papers/I_dr_arxiv (sec06_nogo, sec07_allloops) not updated.

## 2026-12-16 (arXiv edition) — stage 41 carried into papers/I_dr_arxiv

- Live folder checked: nothing newer than this morning. Remote main = 63b3db4, no new commits.
- papers/I_dr_arxiv (the user's arXiv monograph, c218b1a), all additions in blue:
  - §6: Lemma 6.3 one kernel for bracket and measure (Fig. 6.1), Theorem 6.4 defect expansion of s_1 in every
    regularization, Corollary 6.8 where the Konishi value sits, Table 6.1 regulator kernels, remark on covariant and
    superspace heat-kernel regulators; Fig. 6.2 corrected (measure arrow dashed; caption no longer routes 𝔎 through
    Fujikawa's measure).
  - §7.5 new: Lemma 7.8 covariant letters split the jet algebra, Fig. 7.4, Theorem 7.9 covariant fan at every order
    and covariant page representatives; pointers from Theorem 7.6(ii), its proof, and the zig-zag card.
  - Abstract, intro items, conclusion items, ancillary paragraph: one blue sentence each.
  - anc/verify_covariant_letters.py, anc/verify_bv_kernel.py (standard library; both exit 0); 00README.json and
    anc/README.md list them; tarball regenerated and compiled standalone (64 pp, 0 errors, 0 overfull, no undefined).
- papers/I_dr_axiomatic Cor 11.11: hypotheses stated as a display, (F̄^‡, φ̄) pair and antifields λ̄^‡♯, c^‡♯ named;
  proof reduces {Δ_ε K^♯, λ̄^‡♯}_ε = 0 by ρ_ε instead of a field-derivative statement. 74 pp, prose check passed.
- Not in the PDFs (open): no n ≥ 2 graph computation with external gluons; k ≥ 3 letter words undetermined;
  ker ev remainder fixed only up to the acyclic ideal.
