# Response to `CLAUDE_CALCULATION_AUDIT_AND_HELP_REQUEST.md` (2026-12-02)

**Text audited.** `article_current/` at GitHub 3b685d2. It is byte-identical to the live folder
`~/.gemini/antigravity/scratch/holomorphic-twist-article` (all 14 `.tex` files compared on 2026-12-02), and origin/main is still
14c6324. Line numbers below refer to that text.

**Conventions.**
- Everything is stated in **C135**: ∇ = ∂ − igV, δφ = −igc t φ, s c = +(g/2)Ccc, S_L/S_R.
- The older engines compute in C111. C135 = C111 with g ↦ −g, so every number below was either produced in C135 directly or
  checked to be even in g, or it is a ratio in which that sign cancels. Each item says which.
- Units are 1/(16π²) per loop unless stated otherwise, and L := log(3/2). J is the odd source of eq:source-scale-L-def.

**How each item is organised.**
- **Verdict**: confirmed, corrected, completed, partly completed, or open.
- **Key exact results.**
- **Corrections to the author's text**, in the form `file:label (line) — current → correct (reason; how verified)`.
- **Scripts.**
- **Open**: what remains to be done.

Every number is quoted from the README or JSON named in the item. Nothing in `article_current/` was edited.

## Verdicts at a glance

| item | verdict | where the work is |
|---|---|---|
| Ch6-0 | **corrected**. All graph values, weights, t-scalings, the census and the Yukawa counterterm trio are confirmed; there are 4 text corrections (D1–D4), and the 16-pair routine of `verify_ch06_all_pairs.py` asserts nothing (D5) | `stage36/ch6_0_3/` |
| Ch6-1 | **completed**, with 2 corrections to eq:konishi-O-ct and 1 to the premise of the audit item | `stage34/gauge_family/` (README_ch61.md) |
| Ch6-2 | **corrected and completed**. No Ǩ_ε-cut graph carries log ε; the Q_std logarithms are operator counterterms and the counterterm lock holds | `stage36/ch6_2_4_5/` |
| Ch6-3 | **completed**. All 16 pairs computed graph by graph along (t, t′), with primitives; 1 correction (D6) | `stage36/ch6_0_3/` |
| Ch6-4 | **partly completed**. Order-g³ external-V graphs computed on (c,f̂), (f̂,c), (f̂,f̂); covariant completion holds at class level only | `stage36/ch6_2_4_5/` |
| Ch6-5 | **completed**. Self-contained proof (Lemma lem:contact-matching) and two checks | `stage36/ch6_2_4_5/` |
| Ch3-1 | **confirmed with corrections**. Exact single-Majorana replay on all 16 pairs, every derivative order; Δ_BRST and the r-orientation corrected; the O(ξ²) box density made explicit | `stage36/ch3_1_4/` |
| Ch3-2 | **completed and corrected**. 𝓑_glue coefficient g/2 (not g/6), no explicit ghost term, eq:bmhv-ff sign, per-graph weights, (V,V,V) pole resolved | `stage36/ch3_2_3_5/` |
| Ch3-3 | **corrected and completed**. Master integrals are off by a factor 2; at general off-shell momenta every output is free of p₋, V₋, λ_a | `stage36/ch3_2_3_5/` |
| Ch3-4 | **adjoint confirmed; sign and −¼ corrected; complex R closed for one multiplet and for block bases, open for mixed bases** | `stage36/ch3_1_4/` |
| Ch3-5/6 | **(1) confirmed explicitly; (2) not run** (the requirements are stated) | `stage36/ch3_2_3_5/` |
| Ch7-1 | **completed at the integrand level**. u₂ graph formula, the ħ² relation proved, s₂ class gauge independent along the whole path; eight fan integrals not evaluated; 1 sign correction | `stage36/ch7_1/` |
| Ch8-1 | **completed (integrated)**. Drop-in summary theorem plus Appendix D, with 3 corrections | `stage36/ch8_1/` |
| Ch9-1 | **completed (integrated)**. Physical quantum BPS ring, descent Ĝ_ȧ, and twist = ring isomorphism; 2 corrections; the Q̄-built descent is open | `stage33/`, our `article_rewrite/ch08b_ring.tex` |

---

# Part I

## Ch6-0 — audit of `checks/enumerate_konishi_open.py`, `checks/verify_ch06_all_pairs.py` and §6.1

**Verdict: corrected.**

**Method.** A new one-loop engine was written from scratch in C135, directly from eqs. (5.2)–(5.5); it reuses no stage23–35 code.
- **Vertices.** 38 vertex types: 36 cubic and 2 quartic (V⁴ and φ̄VVφ).
- **Operators.** Q_BV + δ_susy is derived as {S₂, ·}, and 39 operator and propagator checks pass.
- **Propagator.** ⟨Φ₁(−k)Φ₂(k)⟩ = (−1)^{|Φ₁|+1}{conj Φ₂, Φ₂}[QGF Φ₁(−k)]_{conj Φ₂} D(k). It reproduces the printed σ-atlas (49 entries at σ = 1), and ⟨(Q_BV+δ)(ab)⟩ = (−1)^{|a|}{a,b}(K_ε − K_L) holds for Q_std, Q_mid, Q_split and both families.
- **Grassmann signs** are computed on explicit ordered monomials. Proper-time integrals are exact closed forms.
- **Colour** is symbolic, and is checked numerically in two models: su(2) with R = 2⊕2⊕1 and W = εφ₁φ₂S, and su(2) with R = 3⊕3⊕3 and W = εφ₁φ₂φ₃.
- **Negative controls** fail as they should.

**Confirmed (exact).**
- **The scripts.** Both scripts exit 0.
  - `enumerate_konishi_open.py` is a genuine enumeration. Its 38 vertices equal the engine's term for term. Its 31 propagator-support pairs equal the union of the engine's supports along QGF_{t,0} and QGF_{1,t′}. Its 15 contractions are the engine's 15 component graphs on O_Kon, one to one.
- **Census.**
  - There are 0 two-vertex cut bubbles and 0 gluon or quartic cut triangles on O_Kon.
  - Every f₊₊^{(2)} bubble numerator vanishes component by component, on all 16 pairs, along both families (with a positive control).
- **Signs.**
  - {F̄_K, F̄^{‡J}}₀ = −δ_K^J and (Q_BV+δ_susy)ψ₊ = +i√2 F.
  - σ^μ_{aȧ}σ_{μbḃ} = −2ε_{ab}ε_{ȧḃ}, so the Gaussian-nullity identity (σ^μ)_{+ė₁}(σ_μ)_{+ė₂} = 0 is correct.
- **Proper time.**
  - The measure 1/(16π²τ_tot²) is correct.
  - The masters 1/6, −L and −½L − 1/12 are correct; they were recomputed independently and the author's sympy was also run.
  - ∫d⁴q/(2π)⁴ q²D³ = −log(εμ²)/16π² is correct.
- **Konishi graphs.**
  - eq:amp-S1–S4 are reproduced exactly, graph by graph, as A(Γ) = −J G, including all p₁/p₂ distributions and L constants.
  - The split weights 1/9, 2/9, 1/3, 1/3 are reproduced, and so are the t-laws t(3−2t)/9, 2t²/9, t/3, t/3.
  - The (1−t) and (1−t)² scalings hold. This needs both components of ψ̂ on the uncut line k₃ summed, and the cF̄F̄‡ vertex counted in Γ_{O,ψ₊} for 0 < t < 1.
  - Θ_split = −J s₁^split, with s₁^split(φ̄_Iψ̂^J) = +(i√2g²/64π²)(t_C)^K_I(t_E)^J_K ∂c∂c.
  - The amplitudes are constant in t′, and the class equals ¼K_hol in both colour models.
- **Yukawa counterterm trio (eq:konishi-O-ct).**
  - s₀(O^CT) + {S^CT,O}₀ − (s₀O)^CT = 0 exactly, on both tensor structures.
  - The uncut WW̄ triangle has log(L/ε) coefficient −(1−t)²/16π² on W_{ILM}W̄^{JMN}ψ₊^Lφ̄_N, which is exactly the printed Yukawa line.
  - S^CT|_{FF̄} and (s₀O)^CT were checked by hand.
- **Remaining Konishi formulas.** eq:konishi-brst-shift and the final (Q₀+ħQ₁)(φ̄ψ₊) = … + ħ(i√2g²/16π²)tr λ̄λ̄ are correct.

**Corrections.**
1. **D1 — sign of the WW̄ triangle.**
   - **Where:** `sec4_diagrams.tex`: eq:amp-S5-WWb (l.285), the WW̄ term of Θ_std (l.288), and the last line of eq:S14-finite-epsL (l.340).
   - **Current → correct:** A(Γ^std_{O,WW̄}) = **+**J(i√2/16π²)L W_{ILM}W̄^{JMN}F^Lφ̄_N → **−**J(i√2/16π²)L W_{ILM}W̄^{JMN}F^Lφ̄_N. Likewise I_{ε,t}: −(1−t)²J i√2 … → **+**(1−t)²J i√2 WW̄Fφ̄∫DDǨ.
   - **Reason:** the proof (l.333) places +½WFφφ at I₁, which is the −S rule, but −½W̄F̄φ̄φ̄ at I₂, which is the S rule.
   - **Verified:** the engine gives G_S5 = +i√2L, which matches only the flipped value; a hand recomputation agrees.
2. **D2 — the primitive ℋ_Kon (the Koszul sign of J).**
   - **Where:** prop:konishi(1), ℋ_Kon (l.293–295), and eq:Theta-t-affine (l.305).
   - **Current → correct:** the printed primitive fails under either reading of J (tested exactly on two-site outputs). The correct primitive is
     ℋ_{Kon,I}^J(t) = J h_I^J(t), with
     h = −(i√2g²/64π²)(1−t)(t_C)^K_I(t_E)^J_K[(½+L)(∂_{+ȧ}c^C)V₊^{ȧE} − (½−L)V_{+ȧ}^C(∂₊^ȧc^E)] + (i√2/16π²)(1−t)² L W_{ILM}W̄^{JMN}P_ac0(F^L)φ̄_N.
     The **gauge line flips sign**. The WW̄ line keeps its sign, because D1 flips with it.
   - **Reason:** the proof (Step 1, after eq:amp-St) applies Q_BV + δ_susy through the odd source J without the sign (−1)^{|J|}, i.e. it uses Q(JX) = J QX implicitly.
   - **Verified:** h(t) equals h^{(2)}_{ac,0}Θ_{t,0} term by term (eq:ch63-h-kon).
3. **D3 — spinor contraction and the ψ̄ψ̂ propagator.**
   - **Where:** `sec4_diagrams.tex`, text above eq:konishi-O-ct (l.17); also request Part II.2.
   - **Current → correct:** "q_{−ȧ}q₊^ȧ = +q²" → q_{+ȧ}q₋^ȧ = +q² = −q_{−ȧ}q₊^ȧ (i.e. −∇² = ∂_{+ȧ}∂₋^ȧ on plane waves). Correspondingly ⟨ψ̄^ȧ(−q)ψ̂₊(q)⟩_t = **−**iq₊^ȧD (printed: +iq₊^ȧD).
   - **Reason:** Appendix A index conventions. The printed counterterms are nevertheless right, because the two slips compensate.
   - **Verified:** `out/ch6_0_audit.json` ("q_{-a}q_+^a = −q²"; the t-propagator list).
4. **D4 — the "15 contractions".**
   - **Where:** request Part I.1 and the PASS line of `enumerate_konishi_open.py`.
   - **Current → correct:** "4 Yukawa–BRST + 1 WW̄ + 4 split" adds up to 9, not 15. The 15 are **component** graphs, with the ψ₊ and −i√2F̄‡ parts of ψ̂ kept separate: 8 Yukawa–BRST, 1 WW̄ and 6 BRST–BRST.
     - 5 of them are alive in Q_std.
     - The four Yukawa–BRST graphs with an F̄‡ leg exist only for 0 < t < 1 and are ∝ t(1−t).
     - The 6 BRST–BRST graphs recombine into the 4 graphs of eq:amp-split-four.
5. **D5 — what the script checks.**
   - **Where:** `checks/verify_ch06_all_pairs.py`.
   - **Finding:** `verify_holomorphic_all_16_pairs` has 2 executable statements, both prints, and 0 asserts. `verify_colour_open_konishi` hard-codes the cut weights and Q-images, then asserts consistency only (3 asserts). So the J sign (D2) and the WW̄ sign (D1) are inputs, not checks.
   - **Status:** the 16-pair claim itself is true (Ch6-3).
6. The vertex list in Step 1 of the proof mixes two sign rules; see O16 in the last section.

**Scripts** (`stage36/ch6_0_3/`). `c135_core.py`, `c135_action.py`, `c135_checks.py` (→ `out/checks_operators.json`), `c135_integrals.py`,
`c135_graphs.py`, `c135_twosite.py`, `ch6_0_audit.py` (→ `out/ch6_0_audit.json`). The LaTeX fragment is `Ch6-0.tex`, with labels
eq:q-plus-minus-contraction, eq:amp-S5-WWb-corrected and eq:H-Kon-corrected. Python 3.13.2, sympy 1.14.0, peak 88 MB.

**Open.** The t″ contraction eq:amp-Atp is not implemented in this engine. σ < 1 is item Ch6-1.

---

# Part II — Chapter 6

## Ch6-1 — open-index Konishi across the covariant family σ ∈ [0,1]

**Verdict: completed, with two corrections to eq:konishi-O-ct and one to the premise of the request.**
- Every σ-dependent quantity is of order g² and even in g. This was checked on all 1253 σ-dependent coefficients (`scan_g_parity.py`), so the C111 engine numbers hold verbatim in C135.
- s₀ itself is written directly in C135.

**Key results.**
- **Which graphs depend on σ** (proved; `sigma_free.py`, exact).
  - In Ψ₁-coordinates only three lines carry σ: ⟨V_μD⟩, ⟨cD‡⟩ (∝ 1−σ), and the δ_susy insertion line c → λ₊. All three are vector lines.
  - On O_I^J = φ̄_Iψ̂₊^J the only σ-dependent graphs are therefore the **uncut** V–D exchange triangles, with colour κ^{AB}(t_A)^N_I(t_B)^J_L.
  - A Ǩ_ε cut on k₁ or k₃ forces the vertex φ̄‡cφ̄, whose ghost line can reach D‡ only. D‡ has no vertex with a matter field, so the graph is zero before integration.
- **Counterterm.** O^{CT,σ}_{Kon,I,1}{}^J − O^{CT,1}_{Kon,I,1}{}^J = **+**(1−σ)(g²κ^{AB}(t_A)^N_I(t_B)^J_L/16π²) log(εμ²) φ̄_N **ψ̂₊**^L. There is no 1/ε part and no one-field output.
- **Group factor check.** gl(2) with R = 2⊕2̄⊕1 and open doublet indices (`cr_sigma.py`, `ch61_open.py` → `out/ch61_open.json`).
  - Fit: α (identity structure) = 0 and β (trace structure) = 1 − σ, as predicted by Fierz for gl(N).
  - The trace gives C₂(fund) = 2, against C₂(adj) = 4 in the adjoint benchmark. So the group factor is C₂(R), confirmed on a representation other than the adjoint.
- **eq:three-ct-div-lock on two-field outputs.** The σ-parts vanish one by one:
  - (Q_BV+δ_susy)(δO^CT) = 0, since M δA_O = 0 was computed;
  - {δS^CT, O_I^J} = 0, since δA_S contains no conjugate of φ̄, ψ₊ or F̄‡;
  - δ(s₀O_I^J)^CT = 0 (computed).
  So the σ-part of the identity reads 0 = 0, at log ε and at 1/ε.
- **Finite remainder.** s₁^σ O_I^J = s₁^1 O_I^J for all σ, so **Θ_{cov,σ,I}^J = Θ_{std,I}^J** and U_σ(O_I^J) = 0. The σ-dependence of O_Kon lives entirely in the scale logarithm.

**Corrections.**
1. **Sign of the gauge counterterm.**
   - **Where:** `sec4_diagrams.tex:eq:konishi-O-ct` (l.20), first line.
   - **Current → correct:** −(1−σ)(g²κ^{AB}(t_A)^N_I(t_B)^J_L/16π²) log(εμ²) φ̄_Nψ₊^L → **+**(1−σ)(…) log(εμ²) φ̄_N**ψ̂₊**^L. Two changes: the overall sign, and ψ̂₊ in place of ψ₊ (both ψ₊ and F̄‡ components carry the same coefficient).
   - **Reason:** the gluon-exchange integrand is +g²κ(t_A)(t_B)δ₊ q²D³ and the V–D exchange is −g²σ(…)q²D³. Their relative sign is right, but the overall sign is not. The sign enters at the Clifford contraction k_μk_ρσ^ρσ̄^μ → (k²/4)σ^μσ̄_μ = −k², combined with i·i = −1.
   - **Verified:** the engine, in the article's convention O^CT = +A log(εμ²) when the graphs are A log(L/ε). The engine's propagator-to-cut sign is fixed by the bulk 1/ε lock, whose control with the opposite sign fails. Independently, the integrand was checked by hand without any engine (`konishi_sign_check.py`).
2. **Premise of the request (Ch6-1).** "UV poles of the σ < 1 gluon-exchange Ǩ_ε-cut Konishi triangles" do not exist: the σ-dependent cut triangles are zero at integrand level. This agrees with the author's own census (0 gluon cut triangles).

**Scripts** (`stage34/gauge_family/`). `sigma_free.py`, `sigma_engine.py`, `op_sigma.py`, `s0ct_sigma.py`, `cr_sigma.py`,
`ch61_open.py`, `konishi_sign_check.py`, `scan_g_parity.py` and `run_open.sh` (4 op + 4 s₀ runs, ≤ 79 MB). The LaTeX fragment is `ch6_1.tex`
(prop:gf-open-konishi, fig:gf-open-konishi, tab:gf-open-konishi). Full σ-family results on all pairs are in `README.md`: (s₀O)^CT, A_S, U_σ, and the
σ-logs r_XY(σ).

**Open.**
- The three-field output c φ̄ ψ̂ of the lock is partly done. s₀(δO^CT)|_{cφ̄ψ̂} equals the V–D exchange with c as spectator (proved). The other σ-dependent three-field pieces are not computed: graphs of s₀O with the ghost line in the loop, the σ-dependent cubic BRST counterterms of S^CT, and the W̄ sector.
- The transport U_σ on tr(f̂f̂) needs U on the three-letter s₀O.

## Ch6-2 — standard-gauge derivative towers and the counterterm lock

**Verdict: corrected and completed.**

**Key results.**
1. **No Ǩ_ε-cut graph carries log ε** (Lemma lem:cut-scaling, `ch6_2_lemma.tex`). This holds in every gauge of the (σ, t, t′, t″) path and at every derivative order.
   - With τ_m = ε and τ_e = εu_e, each term scales as ε^{−k}, k = n + 3 − E − j, times ∫_{[1,∞)^{E−1}}[f(1,u) − f(0,u)]du.
   - This integral converges for k ≥ 1 and gives log(E/(E−1)) at k = 0. Terms with k < 0 are O(ε log ε).
   - So a q′₋q′₊ contraction raises a power pole and never produces a logarithm.
   - **Checks.**
     - `allorders.py` asserts the absence of logs and reproduces the stage12 tables at k = 0, 1.
     - `check_cut_scaling.py` evaluates 21 integrals with exact Gaussians, ε from 10⁻² to 3·10⁻⁴. The fitted log ε coefficient is ≤ 5.5·10⁻⁴, against C_k of order 10⁻¹.
2. **Power poles occur only in single Lorentz/spinor components.**
   - On all 9 derivative patterns, in both G0 = Q_std and GS = Q_split, no cut graph has a pole once the components of each line are summed (`out/op_*`).
   - Patterns: tr(∂^{m₁}X ∂^{m₂}Y) with (X,Y) ∈ {(φ̄,ψ̂₊), (c,f̂), (φ̄,f̂)} and (m₁,m₂) ∈ {(1,0), (0,1), (1,1)}, plus the (0,0) baselines.
3. **The logarithms of Q_std are operator counterterms** and lock among themselves:
   M A_O + s^{(1)}(A₁) − {A_S,O}₀ = A_P,
   with A₁ = 0, B_O = B₂_O = B_P = B₂_P = 0. The (L), (D) and (D2) components hold exactly on all patterns except one: for (D₁φ̄, D₂f̂) the lock was not evaluated, because the s₀O bubbles exceed the 1.45 GB cap.
   - Example: the non-covariant derivative of Konishi mixes into the gauge-variant partner, A_O(tr(φ̄∂_{+ċ}ψ̂₊)) = 2√2 i g² tr(V_{+ċ}∂_{+ȧ}λ̄^ȧ + λ̄_ċ f₊₊). This is the coefficient of log ε, u(2) benchmark.
4. **Finite remainder = simplex moments, attachment by attachment.** The class is i^{m₁+m₂}⟨f⟩_{R₁} times the (0,0) class. Examples:
   - i(2b+c)/3 for one derivative on X;
   - −(2b₁b₂ + 5b₁c₂ + b₂c₁ + 2c₁c₂)/12 for D₁ on X and D₂ on Y.
   The class is the same in G0 and GS, and free of L. R_G0 − R_GS = M U with U local; every L sits in U.
5. **Konishi with W, W̄** (adjoint, W = y tr φ³/3): at (1,0) and (1,1) the cut graphs, including the WW̄ triangle, are pole-free, and all locks hold.

**Corrections.**
1. **"log ε sub-integrals".**
   - **Where:** `sec4_diagrams.tex`, the comment after lem:simplex-sectors (l.472); also request Part II.2.
   - **Current → correct:** "producing UV-divergent log ε Ǩ_ε sub-integrals that must cancel against higher-derivative counterterms" → "producing power poles ε^{−k} in single components of cut graphs, which cancel in the sum over the components of each line. No Ǩ_ε-cut graph carries log ε (lem:cut-scaling). The logarithms of Q_std at (m₁,m₂) ≥ 1 are the non-covariant operator counterterms A_O, obeying M A_O + s^{(1)}(A₁) − {A_S,O}₀ = A_P."
   - **Verified:** items 1–3 above.
2. **Scope of lem:simplex-sectors(2).**
   - **Where:** `sec4_diagrams.tex:lem:simplex-sectors(2)`, proof (l.466).
   - **Finding:** the statement is correct as stated, for holomorphic numerators. Its "zero UV divergences" uses ε₊₊ = 0, which is unavailable in Q_std, so for Q_std cite lem:cut-scaling.
3. **Reduction of the lock.**
   - **Where:** `sec4_costello_primer.tex:eq:three-ct-div-lock` (l.452).
   - **Finding:** correct. At derivative order its log component has a zero right-hand side, so it reduces to the two-leg form above.
   - **Suggested sentence:** whenever O^CT has a one-letter (2→1) part A₁, s₀(O^CT) contributes s^{(1)}(A₁). This is needed on gauge-charged components (`stage34/complex_rep` §3.3).

**Scripts** (`stage36/ch6_2_4_5/`). `allorders.py`, `check_cut_scaling.py` (seed 36), `ch62_op.py`, `ch62_s0ct.py`, `ch62_analysis.py`,
`ch62_pergraph.py`, `ch62_report.py` (→ `out/ch62_tables.md`), `run_ch62.sh`, and `guard.py` (cap 1450 MB). The LaTeX fragments are `ch6_2_lemma.tex`
and `ch6_2.tex` (prop:std-derivative-towers).

**Open.** The lock on (D₁φ̄, D₂f̂) (memory). Orders above (1,1).

## Ch6-3 — all vector-bearing pairs graph by graph in Q_std, with primitives

**Verdict: completed.**
- All 16 ordered pairs were computed graph by graph in Q_std, Q_mid and Q_split, and along QGF_{t,0} and QGF_{1,t′} with symbolic t and t′.
- All computations use the C135 engine of Ch6-0 (`ch6_3_allpairs.py` → `out/pairs/*.json`, `out/allpairs_summary.json`; 602 s, 88 MB).

**Key results.**
- **Graphs.**
  - No physical graph has a 1/ε part once line components are summed, and no graph anywhere has 1/ε².
  - Θ_{t,0} has degree ≤ 2 in t. Θ_{1,t′} is constant in t′, except for (f̂,f̂), where it is affine.
- **Closure and class.**
  - (Q_BV+δ)Θ = 0.
  - (ιπ⊗ιπ)Θ_{t,t′} = ¼K_hol(X,Y) of eq:all-16-general, with the **printed absolute signs**, in both colour models, independent of t and t′, with no L.
  - eq:two-leg-Theta-homotopy holds exactly and unsymmetrised.
- **Zero pairs.** (c,c), (c,φ̄), (φ̄,c), (c,ψ̂), (ψ̂,c) have no cut triangle. (φ̄,φ̄) has 4 order-gW graphs in Q_std, which sum to 0.
- **Physical-graph counts** (Q_std / along t / Q_split; mirror pairs give the same counts):

  | pair | Q_std | along t | Q_split |
  |---|---|---|---|
  | (c,f̂) | 11 | 20 | 3 |
  | (φ̄,ψ̂) | 5 | 15 | 6 |
  | (φ̄,f̂) | 14 | 38 | 7 |
  | (ψ̂,f̂) | 19 | 67 | 29 |
  | (ψ̂,ψ̂) | 6 | 24 | 20 |
  | (f̂,f̂) | 36 | 194 | 32 |

- **Per-graph weights** on every line of eq:all-16-general are in `out/graph_tables.md` and in `Ch6-3.tex` (tab:ch63-*). Each column sums to 1, and the L parts cancel.
  - Example, (c^A,f̂_B) in Q_std on −4C^A_{FC}C^F_{BE}∂c^C∂c^E. The 11 graphs give 1/6, 1/6, 1/12+L/2, 1/12−L/2, 1/6, 1/12+L/2, −1/12−L/2, 1/6+L, −L, 1/12+L/2, 1/12−L/2, which sum to 1.
  - The raw sum is Θ_std = −T[(½+L)∂_{+ȧ}c∂₊^ȧc + (L−½)(∂_{+ȧ}c)λ̄^ȧ + (½+L)λ̄^ȧ(∂_{+ȧ}c) − 4Lλ̄_ȧλ̄^ȧ], with T = C^A_{FC}C^F_{BE} and class −T∂c∂c.
- **Explicit primitives h^{(2)}_{ac,0}Θ.** These are eq:ch63-h-kon, -cf, -phif, -psif, -psipsi, -ff and -ff-tp (`Ch6-3.tex`).
  - Each term contains exactly one P_ac0 image: V₊ = −2P_ac0λ̄, or P_ac0(F) = ⅓F̄‡ − (i√2/3)ψ₊.
  - Along QGF_{t,0} the primitives vanish at t = 1, except for (f̂,f̂).
  - Along QGF_{1,t′}, h^{(2)}Θ = 0, except for (f̂,f̂), which is affine in t′. It is continuous with the t-family at Q_mid, with coefficients 1/54, (36L+49)/216 and (5−36L)/108.
- **Pairing signs.** {c^M,f̂_N}_hol = +4δ = −{f̂_N,c^M} and {ψ̂^M,φ̄_N}_hol = +i√2δ = −{φ̄_N,ψ̂^M} (prop:allentries(1), l.543), with the author's Leibniz rule (right derivative on slot 1, left on slot 2).
  - This combination gives **16/16** correct classes against the 4D action. The transposed rule is wrong on 7 pairs; the opposite pairing is wrong on all 10 nonzero pairs (`pairing_sign.py`).
  - The author's text is correct here.
- **Reconciliation.**
  - With stage35/ch06_explicit (C111): 16/16 pairs agree graph by graph (160 mapped rows, G0 and GS, every L), via `reconcile_stage35.py`.
  - With stage24 `paths_amplitudes.tex`: the four X-piece entries match exactly under b = ip₁, c = ip₂.

**Corrections.**
1. **D6 — raw versus class in the split gauge.**
   - **Where:** `sec4_diagrams.tex:prop:allentries(2)` (l.545–549) and the "rational split gauge" reading around lem:simplex-sectors.
   - **Current → correct:** "(ιπ⊗ιπ)Θ_{t,t′} ≡ Θ_split" is true when Θ_split means the class ¼K_hol. The **raw** split amplitude of (f̂,f̂) is ¼K_hol + (Q_BV+δ)h^{(2)}Θ_{1,1}, with a nonzero primitive that contains L, and Θ_{1,t′}(f̂,f̂) is affine in t′.
   - **Reason:** these graphs use the contact propagator k²P_ac0, whose numerator is not holomorphic, so they lie outside the hypothesis of lem:simplex-sectors(2).
   - **Verified:** this engine, and independently stage35 (raw_has_log32 = True in the GS cut-2 graphs V–V‡ and λ₊–λ₊‡ of (f̂,f̂)). All other pairs have raw = class at Q_split.

**Scripts.** `stage36/ch6_0_3/`: `ch6_3_allpairs.py`, `pairing_sign.py`, `reconcile_stage35.py`, `bubbles_census.py`, `render_primitives.py`, `make_tables.py`,
`write_tex.py`. The LaTeX fragment is `Ch6-3.tex` (prop:ch63-std-all-pairs, fig:ch63-cut-placements, tab:ch63-*).

**Open.** General interior points of [0,1]² are not part of lem:gauges and were not run. The t″ family is not run.

## Ch6-4 — order-g³ gluon legs on (f̂,f̂) and (c,f̂) in Q_std; m ≥ 3 cycles (part 2 is Ch6-5)

**Verdict: partly completed.**
- **Benchmark:** u(2) double line with adjoint matter, W = W̄ = 0; (f̂,f̂) in pure SYM.
- **Graphs:** boxes, quartic triangles, and the f₊₊^{(2)} triangle on Y **and on X**. The X-side triangle was missing in stage35 `covd_pairs.py`. All graphs are computed to all orders in 1/ε.
- **Conventions:** engine C111. Every identity below is homogeneous in g; absolute order-g³ entries flip sign in C135.

**Key results.**
- **Q_split.** Every order-g³ graph is exactly zero on (c,f̂), (f̂,c), (f̂,f̂), (φ̄,f̂), (f̂,φ̄), (φ̄,ψ̂₊) and (ψ̂₊,φ̄). This confirms prop:gauge-dressing(2) on these pairs.
- **Q_std, (c,f̂) and (f̂,c).** Every graph type vanishes after the sum over its three cut placements, in all three V positions.
- **Q_std, (f̂,f̂).**
  - Quartic triangles are 0.
  - Boxes are rational (log(4/3) cancels). Middle position, (V₊₁,V₊₂): (5/84, 1/18)g³ for (c,f̂) and (1/60, −1/16)g³ for (f̂,c).
  - The f₊₊^{(2)} triangles carry L. The left values are ((5/14)L − 5/42, L/3 − 1/9)g³ and the right values are their negatives, so the class tr(EE′V) of tr(f̂f̂) vanishes and tr(EVE′) is rational.
- **Structure.** G0 − GS = δ₁U^{(2)} + κ·Cov^{(3)}. Here δ₁U^{(2)} is the cubic variation of the explicit order-g² transport primitive and carries every L. Cov^{(3)} is the ∂→∇ completion, π-exact via s₀𝒦(V₊,J) of eq:rosetta-K. Values of κ:
  - κ = 1/2 on tr(φ̄ψ̂₊) (exact, both cyclic classes);
  - κ = 1/4 − L on tr(c f̂) (exact, both cyclic classes);
  - on tr(φ̄f̂), κ = 3/8 − (5/4)L in tr(EE′V) only, and tr(EVE′) keeps an L remainder.

**Corrections.**
1. **Graph-wise versus class-level covariantization.**
   - **Where:** `sec4_diagrams.tex:prop:gauge-dressing(3)` (from l.690), i.e. the Q_std three-leg graphs presented as assembling ∂→∇ graph-wise in the 2:1 coboundary ratio.
   - **Finding:** on (c,f̂), (f̂,c), (f̂,f̂) and (φ̄,f̂) the graphs do **not** reproduce the ∂→∇ completion graph by graph or position by position. The statement holds at class level, through δ₁U^{(2)} plus κ·s₀𝒦, as above.
   - **Verified:** `comparison (*)` in `out/ch64_*.json`, and `out/ch64_closed_*.json`.
   - **Fix:** fragment `ch6_4.tex`, Proposition prop:g3-fieldstrength.

**Scripts** (`stage36/ch6_2_4_5/`). `ch64_gauge3.py` (→ `out/ch64_<X>_<Y>_A*.json`), `ch64_closed.py`, `run_ch64.sh`.

**Open.**
- δ₁U^{(2)} and the closed-word identity for (f̂,f̂): the raw order-g² density exceeds 1.45 GB.
- The tr(EVE′) remainder of tr(φ̄f̂), which we attribute to loops through both V₊ of f₊₊^{(2)} with φ̄ outside the loop.
- Order g⁴ pentagons. The identification κ·Cov^{(3)} = s₀(κ′𝒦)^{(3)} is derived from eq:rosetta-K, not separately evaluated.

## Ch6-5 — pure-contact (K_L, P_ac0, …, P_ac0) cycles with m ≥ 3 cubic vertices

**Verdict: completed, with a self-contained algebraic proof and two checks** (`ch6_5.tex`: Lemma lem:contact-matching, fig:contact-matching).

**Statement.** A contact line joins x and y only if ω(P_ac0 x, y) ≠ 0, so both ends lie in **supp P_ac0**. This support has 11 letters,
{ψ₋, φ‡, F, F̄, ψ^{‡+}, λ̄_ȧ, V^{‡+ȧ}, D, λ^{‡+}, B′, c′‡}, with 7 pairings:
⟨ψ₋,φ‡⟩, ⟨F,F̄⟩, ⟨F,ψ^{‡+}⟩, ⟨λ̄,V^{‡+}⟩, ⟨D,λ^{‡+}⟩, ⟨λ^{‡+},λ^{‡+}⟩, ⟨B′,c′‡⟩.

1. Every monomial of S_int (eqs. (5.2)–(5.5), any (g, R, W, W̄)) contains at most one support letter; the quartic monomials contain none.
2. No BPS letter (c, φ̄, ψ̂₊, f̂, including nonlinear tails and ∇₊ derivatives) contains a support letter.

Hence the contact lines form a **matching**. A cycle through m ≥ 3 cubic vertices with one K_L line has two contact lines meeting at a vertex, so it vanishes identically at every (ε, L), before integration.

**Checks.**
- **(A)** By hand from the article tables (eqs. h0-chiral and h0-vector, 35 monomial types): at most 1 support letter per monomial.
- **(B)** From the engine propagator: 21 component edges, whose end set equals the 11 letters. All cubic monomials (5760, every gl(2) colour assignment, all sectors including W and W̄) carry at most 1 support letter, and all quartic monomials (4536) carry 0.
- **(C)** Explicit contractions for m = 2, 3, 4 give 0 nonzero (K_L, P_ac, …) contractions.

**Corrections.**
1. **Image versus support of P_ac0.**
   - **Where:** `sec4_diagrams.tex`, proof of prop:quartic-vertex-check(2) (l.795) and proof of thm:bridge-bare(1) (l.824).
   - **Current → correct:** "im P_ac0 = span{c′, D′, λ̄′, ψ′₋, F̄‡ − i√2ψ₊, F‡} enters each cubic monomial at most linearly" → the relevant set is the **support** of P_ac0 (eq:pac-support). The support differs from that span: it contains φ‡, ψ^{‡+}, F̄, V^{‡+}, λ^{‡+}, B′, c′‡, and not c′, F̄‡ − i√2ψ₊, F‡.
   - **Status:** the conclusion (≤ 1 per cubic monomial) is correct for the support. "No cycle of ≥ 3 vertices can form through P_ac" should cite lem:contact-matching.
   - **Scope note:** bilinear counterterm vertices with two support letters (for example D D) are outside the lemma; the bare graphs of thm:bridge-bare contain S_int vertices only.

**Scripts.** `stage36/ch6_2_4_5/ch65_pac_cycles.py` and `ch65_species.py` (→ `out/ch65_*.json`).

---

# Part III — Chapter 3

## Ch3-1 — standalone single-Majorana chiral-γ5 BMHV replay (no sterile partners)

**Verdict: confirmed, with one systematic correction (r-orientation), one correction to Δ_BRST, and the O(ξ²) box made explicit.**

**Model.**
- `majmodel.py` implements def:bmhv-general literally on the validated stage25/26 ring engine:
  - one Majorana field Ψ^I = (ψ_a^I, δ^{IJ}ψ̄^ȧ_J) per chiral multiplet;
  - the δ_IJ reference pairing in the barred and hat kinetic terms;
  - the chiral-γ5 gauge coupling, barred only;
  - the full propagator ∝ (p̸̄ + p̸̂)C;
  - Δ_SUSY and Δ_BRST built as s_d S_d.
- Two variants: **A** = the Definition as written; **H** = A plus the antisymmetric hat-gluon coupling of lem:bmhv-general(b).
- Colour is symbolic, so non-covariant δ_IJ networks stay visible. Engine C111; every quoted number is a convention-free ratio.

**Key results.**
- **Free action.** With the author's d-dimensional continuation the free matter action is exactly invariant (16 quadratic terms of s_dS_d sum to 5.6·10⁻¹⁶), so Δ_SUSY has no quadratic part.
- **All 16 pairs against eq:all-16-general.** Network by network, symbolic in (g, R, W, W̄), all orders in the derivative generators, pointwise or after integration by parts on R₁ (306 jobs per variant):

  | variant | pairs equal | non-covariant networks left |
  |---|---|---|
  | A | 16/16 | 0 |
  | H | 16/16 | 1 per ψ̂₊f̂ orientation, IBP-zero |

  W, masses and linear terms drop out graph by graph, and both variants agree with the sterile-partner classes of stage26/chiral. **There is no coefficient difference.**
- **Per-diagram weights** (`out/diagrams_{A,H}.txt`).
  - Every colour attribution, every non-covariant δ_IJ cancellation and every merge to 1 of eq:bmhv-pure-matter-diag and eq:bmhv-mixed-matter-diag is reproduced.
  - Example: Konishi (a1) −1 and (a2)+(a3) +1 on δ_KL(t_C)^K_I(t_E)^L_J; and 1 on (t_C)^K_I(t_E)^J_K.
- **Derivative orders (m₁,m₂) ≥ 1.**
  - Exact for all orders at once (generating functions).
  - Independent Taylor check up to total order 4 on all 16 pairs, seeds 1 and 2: max |DR − HK| ≤ 1.9·10⁻¹⁵.
  - Explicit (m₁,m₂) ≤ (2,2) tables: 72 entries for φ̄ψ̂ and 144 for ψ̂f̂.

**Corrections.**
1. **Δ_BRST for the Definition as written.**
   - **Where:** `sec3_dr_oneloop.tex`: lem:bmhv-general(b), eq:bmhv-delta-brst (l.777) and its proof (l.792).
   - **Current → correct:** for def:bmhv-general without the hat-gluon coupling,
     Δ_BRST = (eq:bmhv-delta-brst) − s_BRST(L_hĝ)|_{V̂→∂̂c}, with L_hĝ = −(ig/4)(δ_IL t^L_J − δ_JL t^L_I)Ψ̄^Iγ̂^mV̂_mΨ^J.
     So:
     - "vanishes identically whenever R is real" holds **only with** the hat-gluon coupling;
     - the proof's "cancels the antisymmetric generator part by integration by parts and charge-conjugation symmetry" is incorrect, because integration by parts removes **half** of it;
     - either add this term to eq:bmhv-delta-brst, or make the hat-gluon coupling part of the Definition.
   - **Verified:** `t1_delta_brst.py`, the exact (c,Ψ,Ψ) vertex at 3 random momenta, residuals ≤ 1.3·10⁻¹⁵. On the basis B_S = c S Ψ̄γ̂γ5∂̂Ψ and B_A = (∂̂c)Ψ̄γ̂AΨ:

     | variant and representation | B_S | B_A |
     |---|---|---|
     | A, **3** and **3**⊕**3̄** | −g | −g/2 |
     | A, adjoint | 0 | −g/2 |
     | H, all representations | −g (0 for the adjoint) | 0 |

   - **Why the term matters:** in variant A it supplies half of the covariant ghost-triangle weight (r₁/4 + r₁/4) and half of the box weight on ψ̂₊f̂, and it cancels pointwise the transposed contraction F_{BDx}ρ(x)_{CA} (+r₁/4 and −r₁/4) left by B_S.
2. **Mechanism of lem:bmhv-general(b).**
   - **Where:** the same item, last sentence, and its proof.
   - **Finding:** the class statement is **confirmed** (variant H equals variant A on all 16 pairs). The mechanism is not "paired hat-gluon vertices whose UV poles cancel identically" but a finite redistribution on ψ̂₊f̂:
     - E∘(gg,Pg): 1 − r₁ → 1 − 3r₁/4;
     - new Δ_SUSY∘gg triangles: r₁/4;
     - ghost triangle: r₁/2 → r₁/4.
     The transposed contraction then cancels after integration by parts on R₁, not pointwise.
3. **r-orientation of the densities.**
   - **Where:** eq:bmhv-pure-matter-diag (l.831), eq:bmhv-mixed-matter-diag (l.854), tab:bmhv-general-mechanisms (l.898) and the captions of fig:bmhv-matter-pure and fig:bmhv-matter-mixed.
   - **Current → correct:** with the author's own x₁ = x′ + r₁(x″−x′) and x₂ = x′ + (r₁+r₂)(x″−x′), the printed r-densities are the true ones after (r₁,r₂) → (1−r₁−r₂, r₂). Either replace r₁ by 1−r₁−r₂ in these places, or define x₁ = x″ + r₁(x′−x″).
   - **Status:** classes are unaffected.
   - **Verified:** `diagrams.py`; the orientation is the one validated in stage26 against the gaugino-letter kernel densities.
4. **The O(ξ²) box density.**
   - **Where:** the sentence after eq:bmhv-mixed-matter-diag (l.870), about the box on line 4.
   - **Current → correct:** "2r₂(1−r₁−r₂) differs from ½(1−r₁−r₂) by a boundary-vanishing divergence" is true **only for the full density with its momentum terms**. In the author's coordinates (δ = θ₁ − θ₂, ψ̂^K at x₁, ghost at x₂):
     W_box = 2r₂(1−r₁−r₂) − (i/2) r₂(1−r₁−r₂)[(1−r₁−r₂) δ·p_K − r₁ δ·p_E].
     This is IBP-equal to ½(1−r₁−r₂) at every derivative order. The momentum-free part alone differs from ½(1−r₁−r₂) by a term with zero integral on R₁ but nonzero first moments (½r₁(4r₂−1) in definition-faithful coordinates). Display the momentum part.
   - **Verified:** `t4_box_ibp.py` → `out/t4_box_ibp.json`.

**Scripts** (`stage36/ch3_1_4/`). `majmodel.py`, `majrun.py`, `guard36.py`, `t0_free.py`, `t1_delta_brst.py`, `majcompare.py`, `diagrams.py`,
`t4_box_ibp.py`, `t5_taylor.py`. Seeds: 5 (t1); 1 and 2 (Taylor); 3 (majcompare); 11 (random basis). The LaTeX fragment is `ch3_1_4.tex` (lem:bmhv-dbrst-36,
prop:bmhv-perdiagram-36, eq:bmhv-box-36).

**Open.** None for Ch3-1.

## Ch3-2 — open-index f̂_Af̂_B boxes, the O(c) terms of 𝓑_glue, and the g³ weights

**Verdict: completed and corrected.**
- **Engine:** stage25 BMHV ring engine, plus the quartic gluon vertex, plus the BRST antifield vertices.
- **New off-shell reader:** all components of every external Λ, V and momentum.
- **Dictionary to C135:** derived, not assumed. It is confirmed in one stroke by the g² glueball fit (6, 2, −1) = −¼·(−6)·(4, 4/3, −2/3).

**Key results.**
- **Order g², open index.** 16π² s₁(f̂_Af̂_B) = g²(c₄+c₅)[2(∂₊ȧf)^xλ̄^{ȧy} + (8/3)f^xE^y − (1/3)V_{+ȧ}^x(∂₊^ȧE)^y] − 2g²C₂(E_Af_B + f_AE_B).
  The class part is −(g²/8π²)[C^E_{AF}C^F_{BG}(∂_{+ȧ}f̂_E)λ̄^{ȧG} **+** C^F_{AE}C^G_{BF}λ̄^{ȧE}(∂_{+ȧ}f̂_G)].
- **Order g³, channel (λ̄,V,V).** 110 graphs in five families. No graph carries V₋, λ_a or ∂₋.
  - The one-site part is −¼[s₁(f̂_A)f̂_B + f̂_As₁(f̂_B)], with eq:bmhv-s1-fhat including its residual (g³C₂/32π²)C_{BDE}V^Eλ̄^D (ratio 1).
  - The two-site part is the covariant completion of the g² result plus two explicit chain-coloured terms (README §(1)).
- **𝓑_glue^{(1)}: the coefficient is g/2, not g/6.**
  - At g³ the 110 graphs sum to 3𝒯₁ − (2/3)𝒯₂ + (1/3)𝒯₃ = 4𝒯₁ + (4/3)𝒯₂ − (2/3)𝒯₃ + **½**𝒯₄. This uses the exact two-field identity 𝒯₁ + 2𝒯₂ − 𝒯₃ + ½𝒯₄ = total derivative (`chk_fierz.py`). The residual is 1.4 with g/6 and 10⁻¹⁴ with g/2.
  - At g⁴, 588 graphs give best coefficient ½ (residual 10⁻¹⁴; g/6 gives 4). In the article's normalization they give −3/8 = −½ + ⅛, and ⅛ is what g/2 gives (g/6 would give 1/24). The split (7/18, −19/18, 5/3) reproduces −7/48, 19/48, −30/48.
- **No explicit ghost term.**
  - Channel (c,λ‡) at g² (4 graphs) and channel (c,V,λ‡) at g³ (24 graphs) are exactly the ghost terms of s₀𝓑_glue with β = ½.
  - Channel (c,V,V,λ‡) at g⁴: 104 graphs, sum 2·10⁻¹⁵.
  - Channel (c,V‡,Λ): no graph survives.
- **Per-graph weights** (𝒯₁, 𝒯₂, 𝒯₃), in units gⁿC₂/16π² (`out/g2split.json`):
  - g²: (a1) Γ_tri,gg (4/3, 8/3, 0); (a2) Γ_tri,3g (8/3, 8/3, −2/3); (b1) hat-gluon bubble (0, −4, 0); sum (4, 4/3, −2/3).
  - g³: boxes (0, −4/3, 4/3), (2/3, 2, −1), (2/3, 7/3, −1); quartic triangles (3, 4, −1); curvature triangles (2, 6, −2) and (−7/3, −20/3, 3); hat-gluon triangles (−2, −6, 2) and (−3, −9, 3); bubbles (4, 8, −4); sum (3, −2/3, 1/3).
- **(V,V,V) pole "6 vs −10": resolved.** The engine Casimir is F_{acd}F_{bcd} = −6δ_{ab}, not +6. This gives π₂ = −4, π₃ = −3 and π₃ − π₂ = +1, as the singular identity predicts. The closed part is 3ε̂κf̂f̂ = (b₀/C₂)ε̂κf̂f̂.
- **c f̂ boxes, in units of the covariant completion of (∇λ̄)c.** Gaugino-line box +1 and three-gluon-line box −1. Two-ghost-vertex box +1/6 with the barred gluon and −1/6 with the hat gluon (1/96 = (1/6)/16 is a units slip).

**Corrections.**
1. **𝓑_glue and the first line of eq:bmhv-glueball-fullg.**
   - **Where:** `sec3_dr_oneloop.tex:eq:bmhv-glueball-fullg` (l.299–304).
   - **Current → correct:** +(g/6)C^E_{CD}V_{+ȧ}^CV₊^{ȧD}λ‡⁻_E → **+(g/2)**C^E_{CD}V_{+ȧ}^CV₊^{ȧD}λ‡⁻_E. Delete "+ O(c)". In the first line write κ(∇_{+ȧ}**f̂**)^Aλ̄^{ȧB} (f̂, not f₊₊).
   - **Reason:** with Φ‡ ≠ 0, κ(∇₊f̂)λ̄ is s₀-closed off shell while κ(∇₊f)λ̄ is not.
   - **Verified:** g³ and g⁴ fits and the ghost channels above.
2. **Relative sign in eq:bmhv-ff.**
   - **Where:** `sec3_dr_oneloop.tex:eq:bmhv-ff` (l.294–297).
   - **Current → correct:** the relative sign of the two terms is **+**. Equivalently, keep "−" and write λ̄_ȧ(∂₊^ȧf̂_G).
   - **Reason:** as printed, the κ-contraction kills the glueball class. eq:bmhv-alld and prop:bmhv-gaugino-equiv already have the right sign.
   - **Verified:** open-index g² fit (`ana_open.py`, residual 4·10⁻¹⁵).
3. **Box weights in Step 2.**
   - **Where:** thm:bmhv-vs-hk(2) (l.281) and proof Step 2 (l.334).
   - **Current → correct:** gaugino- and three-gluon-attachment boxes +½, −½ → **+1, −1**. Two-ghost-vertex box −1/96 (barred), +1/96 (hat) → **+1/6 (barred), −1/6 (hat)**, in units of the covariant completion. The cancellation statement itself stands.
   - **Verified:** `run_cf.py` and `ana_cf.py`, residuals ≤ 10⁻¹⁵.
4. **Attributions in Step 3.**
   - **Where:** proof Step 3 (l.337) and tab:bmhv-classes.
   - **Current → correct:** "Γ_tri,gg … with zero EOM" → it carries (4/3)𝒯₁ + (8/3)𝒯₂. "Γ_tri,3g … fixing +4/3 and −2/3" → 4/3 = 8/3 + 8/3 − 4 comes from (a1)+(a2)+(b1), and −2/3 from (a2) alone. "fix the +g/6 coefficient" → g/2. The class shares 1/3 and 2/3 are right. Rows (a1), (a2) of the table should be as above, and the (b3) per-graph weights are now available.
5. **Direction of the 𝒩_Φ rescaling.**
   - **Where:** `sec2_primer.tex:rem:bmhv-zv-zlam-zd-canonical` (l.690).
   - **Current → correct:** "{S, z_Φ𝒩_Φ} rescales Φ ↦ (1+ħz_Φ)Φ, Φ‡ ↦ (1−ħz_Φ)Φ‡" → **Φ ↦ (1−ħz_Φ)Φ, Φ‡ ↦ (1+ħz_Φ)Φ‡**.
   - **Status:** eq:bmhv-sct-full (Z_V = 1+ε̂ with −½ε̂𝒩_V) and eq:bmhv-ab-general (a = −2z_V) are right as printed.
   - **Verified:** `nphi_sign.py` (Grassmann toy with the article's bracket: {S,𝒩_V} = −2kV² + V‡c).
6. **thm:bmhv-vs-hk(2), the counterterm shift** (found during the sync and consistent with the one-site g³ fit above).
   - **Where:** l.288.
   - **Current → correct:** "sets s₁′(f̂_B) = 0" → with 𝒪₁(f̂_B) = (ig²C₂/8π²)λ‡⁻_B, s₀𝒪₁ removes only the order-g² term (∇λ̄)_B. So s₁′(f̂_B) equals the order-g³ residual of eq:bmhv-s1-fhat, which is nonzero. State eq:bmhv-flb modulo im s₀.

**Scripts** (`stage36/ch3_2_3_5/`). `lib36.py`, `ops36.py`, `run_ff.py`, `run_ff4.py`, `run_cdd.py`, `run_cdd4.py`, `run_cvd.py`, `run_cf.py`,
`run_ct.py`, `ana_*.py`, `chk_fierz.py`, `chk_rank.py`, `chk_rank2.py`, `nphi_sign.py` (seed 36). The LaTeX fragment is `ch3_2.tex`
(prop:bmhv-glue-explicit, eq:bmhv-glueball-corrected, tab:bmhv-g3-weights, prop:bmhv-ff-open, rem:bmhv-cf-boxes).

**Open.**
- The O(ξ²) channels with antifields ((λ̄,λ‡), (V,V‡), D‡) and the antighost channels.
- What is known without them: R := s₁(κf̂f̂) − (g²C₂/4π²)κ(∇f̂)λ̄ − s₀𝓑_glue is s₀-closed and vanishes on every O(ξ¹) channel. If R also vanishes on the antifield-free O(ξ²) channels, 𝓑_glue can at most need (Φ‡)² terms.

## Ch3-3 — master integrals and general off-shell momenta at (m₁,m₂) ≥ 1

**Verdict: corrected and completed.**

**Key results.**
- **Master integrals.**
  - ∫ℓ̂²/(ℓ²+Δ)³ = **−1/(32π²)**;
  - ∫ℓ̂²ℓ̄_μℓ̄_ν/(ℓ²+Δ)⁴ = **−ḡ_μν/(192π²)**.
  - Their ratio is 1/6, not 1/24.
  - **Verified** by Γ-functions and by the engine rule (`master_integrals.py` → `out/master_integrals.json`), and analytically once more for this response: ⟨ℓ̂²⟩ = (d−4)ℓ²/d gives (d−4)/2·Γ(ε)/(2·16π²) → −1/32π²; ⟨ℓ̂²ℓ̄_μℓ̄_ν⟩ gives (d−4)/24·Γ(ε)/16π² → −1/192π².
  - The chapter's per-graph values come from the full computation and are unaffected.
- **General momenta** (p₁·p₂ ≠ 0, all components).
  - Operators: f̂_Af̂_B and c^Af̂_B at O(ξ¹) and O(ξ²).
  - Patterns: (0,0), (1,0), (0,1) and (1,1), in both index orders.
  - **Every output is independent of p₋ and free of V₋ and λ_a** (norms exactly 0).
  - The on-shell parts equal the stage35 holomorphic-plane values (`chk_stage35_deriv.py`: identical polynomials).
- **Why, to all orders.**
  - J_L is conserved graph by graph, because Spin(4)-bar is unbroken by the BMHV split.
  - The output of (∂₊^{m₁}f̂)(∂₊^{m₂}f̂) needs J_L = 3/2 + (m₁+m₂)/2, and power counting saturates it with V₊ and p₊ only. The same saturation holds for c f̂.
  - So the ḡ_μν remainders cancel identically at any momenta.
- **The non-class part** is the λ₋ EOM: X^{(m₁,m₂)}·(∂₊^kE) = s₀(iX^{(m₁,m₂)}·∂₊^kλ‡⁻) at c = Φ‡ = 0. These are s₀-exact higher-derivative λ‡⁻ counterterm shifts (eq:working-ambiguity), and no other operator occurs.

**Corrections.**
1. **Master integrals.**
   - **Where:** `sec3_dr_oneloop.tex`, proof of thm:bmhv-vs-hk (l.313–316).
   - **Current → correct:** −1/(16π²) → **−1/(32π²)**; −ḡ_μν/(384π²) → **−ḡ_μν/(192π²)**.
2. **Holomorphic restriction in lem:bmhv-feynman-cell.**
   - **Where:** `sec3_dr_oneloop.tex:lem:bmhv-feynman-cell` (l.506–521).
   - **Current → correct:** the restriction p_{i,−ȧ} = 0 is unnecessary; the ḡ remainders cancel identically at general momenta (J_L saturation).

**Scripts.** `stage36/ch3_2_3_5/`: `master_integrals.py`, `run_deriv.py` (peak 651 MB), `ana_deriv.py` (→ `out/deriv_fit.json`), `chk_stage35_deriv.py`. The LaTeX fragment is `ch3_3.tex` (rem:bmhv-offshell-cell).

**Open.** Patterns of total derivative order 3 (the run was stopped there).

## Ch3-4 — order g³ for complex R

**Verdict: adjoint control confirmed graph by graph; two corrections to prop:bmhv-matter-fullg(1); complex R closed for a single multiplet in any basis and for block bases, open for mixed bases.**
- **Engine:** Taylor-mode, at zero external momentum.
- **Vertex set:** the full set, including the 4-gluon vertex and the seagull.
- **Breakings:** Δ_SUSY cubic and quartic (55 quartic terms), and Δ_BRST exactly cubic.
- **Mixing:** the O(ξ) mixing.

**Key results.**
- **Adjoint control, κ^{AB}φ̄_Af̂_B, λ̄ channel** (`out/g3kappa_A.json`), in units of the completion of (∂φ̄)λ̄:
  - (a1) 1/6, 1/12, 1/12;
  - (a2) 3/8;
  - (a3) −1/8, −1/8;
  - (a4) 1/4;
  - (b1) 3/8;
  - (b2) 1/12, −1/12, −1/12;
  - (b3) 1/4.
  The **total is 5/4** (residual 7·10⁻¹⁵), all 23 graphs. No Δ_BRST, quartic-Δ or mixing graph contributes to this channel.
- **Complex R.** An invariant η^{IB} pairing R* with the adjoint exists only if R ⊃ adj, so for **3** and **3**⊕**3̄**⊕**1** the operator η^{IB}φ̄_If̂_B **does not exist**.
  - The cases tested are therefore the adjoint in a random unitary basis (ρ′ᵀ ≠ −ρ′) and 8⊕3, 8⊕3⊕3̄ in block and mixed bases.
  - In every case exactly four graphs carry non-covariant δ_IJ pieces: E∘(Y1,Pg,Y2), E∘(Y2,Pg,Y1), Δ∘(Pg,Y2) and Δ∘(Y2,Pg), all with the chiral vertex inside the matter loop. The ghost channel (φ̄,c,V) is **empty** at order g³, so no Δ_BRST graph can cancel them.
- **Restoring counterterm.** The order-g³ BRST defect is D = D₀p₀ + D₁p₁ with D₀ = D₁ exactly, i.e. a pure λλ̄∂c structure. It is cancelled by a non-invariant λ₋λ̄V counterterm with amplitude G = −iD₀. Checked by the regularized Ward identity D(P) − D(δ) = s_BRST(Γ₃(P) − Γ₃(δ)), ratio 1.000000, residual 6·10⁻¹⁵.
- **Closure** (graphs + bracket {δS_fin^{(1)}, O}, compared with the covariant completion):
  - adjoint in a complex basis: ratio 1.000000, residual 8·10⁻¹⁵;
  - 8⊕3⊕3̄ in block basis, with the one-site antifield-EOM graph of the complex blocks: 5·10⁻¹⁵ modulo the invariant gaugino EOM;
  - mixed bases: **not closed**. Residues after removing derivation patterns are 0.49 (8⊕3⊕3̄) and 0.56 (8⊕3, anomalous).

**Corrections.**
1. **Sign and the −¼ term of the order-g² expression.**
   - **Where:** `sec3_dr_oneloop.tex:prop:bmhv-matter-fullg(1)` (l.961) and eq:bmhv-matter-fullg-op (l.977).
   - **Current → correct:** (g²C₂/4π²)[(∂₊^ȧφ̄^C)λ̄_ȧ^C + ¼φ̄^C(∂₊^ȧλ̄_ȧ^C)] → **−**(g²C₂/4π²)[(∂₊^ȧφ̄^C)λ̄_ȧ^C **−** ¼φ̄^C(∂₊^ȧλ̄_ȧ^C)]. Likewise eq:bmhv-matter-fullg-op → −(g²C₂/4π²)κ_CD[(∇₊^ȧφ̄)^Cλ̄_ȧ^D − ¼φ̄^C(∇₊^ȧλ̄_ȧ)^D], or drop the ¼ term modulo the EOM, since it is a gaugino-EOM term.
   - **Reason:** the kernel contracted with κ gives the "−" overall sign. With +¼ the completion would be 1 − ¼ = 3/4, not the 5/4 the graphs give: C^C_{EF}V^Eφ̄^Fλ̄^C = −φ̄^CC^C_{EF}V^Eλ̄^F, and conn′/conn = +0.25 exactly.
   - **Verified:** `t3_kernel_fhat_phib.py` (su(2), su(3)) and `g3kappa.py`. The DR off-shell output is 12ε(p_φ̄,λ̄) − 3ε(p_λ̄,λ̄).
2. **Sign of the C-term in the η-invariance condition.**
   - **Where:** prop:bmhv-matter-fullg(1), l.961.
   - **Current → correct:** for η = κ with (t_A)^B_C = −iC^C_{AB}, invariance reads (t_A)^J_D + iC^J_{DA} = 0, not (t_A)^J_D + iC^D_{JA} = 0.
3. **What cancels at order g³ for complex R.**
   - **Where:** prop:bmhv-matter-fullg(2) (l.981) and its proof (l.991).
   - **Current → correct:** the order-g³ non-covariant δ_IJ contractions do **not** cancel among the Δ_SUSY, Δ_BRST and {S_d,O}_d graphs. They cancel only after the bracket with δS_fin^{(1)} is added, and that counterterm contains the non-invariant λ₋λ̄V term fixed by the BRST defect. Display that counterterm, and state the complex-block case with its one-site antifield-EOM bookkeeping.
   - **Verified:** the closure figures above.

**Scripts** (`stage36/ch3_1_4/`). `g3run.py`, `g3analyze.py`, `g3kappa.py`, `g3basis.py`, `g3class.py`, `t3_kernel_fhat_phib.py`, `fincount.py`, `g3fin.py`,
`g3eom.py`, `g3fin_decomp.py`, `g3antifield.py`. All runs ≤ 0.11 GB. The LaTeX fragment is `ch3_1_4.tex` (prop:bmhv-fullg-sign-36, prop:bmhv-g3-restoring-36).

**Open.**
- Mixed bases (residues 0.49 and 0.56). What is needed is a definition of s₁ that counts the one-loop gaugino EOM carried by the antifield in f̂ exactly once when δ_IJ joins the adjoint block to complex blocks.
- The order-g³ Wilson-line and derivative graphs of φ̄_I(𝒰_ptψ̂₊)^I. At coincident points the Konishi operator has no order-g³ (λ̄,λ̄,V) output, by dimension.

## Ch3-5 & Ch3-6 — non-BPS composite at one loop; two-loop words

**Verdict: (1) confirmed explicitly; (2) not run.**

**Key results for (1).** 𝒲 = φ̄_I∇₋ȧφ^I, adjoint matter (Δ_BRST = 0), W = W̄ = 0, order g², Feynman gauge.
- Both operator cuts vanish: {S_d,𝒲}_d = s₀𝒲 and {S_d,s₀𝒲}_d = 0.
- Channel (φ̄,ψ₋): 41 graphs, of which 10 are nonzero, each ±√2/24 or ±√2/12 × κφ̄_A(p_φ̄ + 2p_ψ)₋ȧψ₋B. They cancel.
- Channel (λ̄,V₋): 45 graphs, including the quartic-Δ₀ bubbles that stage26 lacked; 8 are nonzero, each ±(i/12) × κελ̄V₋(p_λ̄ + 2p_V)₋ȧ. They cancel.
- s₁(s₀𝒲) gets no graph in any channel allowed by J_L.
- **Result:**
  - s₁𝒲 = {δS₁,𝒲} = z_φs₀𝒲 = s₀(z_φ𝒲), with the **explicit primitive z_φ𝒲**;
  - s₁(s₀𝒲) = 0 = −s₀(s₁𝒲);
  - {δS_recover^part, 𝒲} = 0.
  - At the article's choice (all z = 0) both sides of eq:bmhv-nonbps-exact vanish sum by sum.

**Corrections.** None. thm:bmhv-nonbps is confirmed on this composite.

**Requirements for (2)** (stage26/twoloop/eng2.py has every ingredient for tr(f̂f̂f̂)):
- ghost words need the O(ξ) ghost–gaugino mixing vertex inside two-loop graphs, which roughly doubles the 26 544 contractions;
- derivative words on R₂ need derivative letters and a Taylor degree raised to 4 + m;
- pure-SYM λ̄ words need the [Δ₀⊗O] graphs;
- insertions of δS_fin^{(1)} and 𝒪₁ are needed (g/2 in 𝓑_glue).
At ≈ 7 CPU-hours per numeric point under the 1.5 GB cap, this was not attempted.

**Scripts.** `stage36/ch3_2_3_5/`: `run_nonbps.py`, `ana_nonbps.py` (→ `out/nonbps_fit.json`). The LaTeX fragment is `ch3_5.tex` (ex:bmhv-nonbps-phi).

**Open.**
- Complex R, W ≠ 0, and the antifield channels on 𝒲.
- All of (2).

---

# Part IV — Chapters 7–9

## Ch7-1 — the two-loop gauge-homotopy primitive u₂ (thm:path)

**Verdict: completed at the integrand level; the integrated values are open.**

**Key results.**
- **Kernels of the family.** Costello's family over Ω*([0,1]) has
  K̃_ℓ = K_ℓ − dt R_t(ℓ) with R_t(ℓ) = dG ℓK_ℓ,
  P̃ = P_t + dt P′_t with P′_t = QGF_t dG∫_ε^L ℓK_ℓdℓ.
  The local quantum differential is ŝ_fam = dt∂_t + ŝ_t + dt u_t, and ŝ_fam² = 0 gives ∂_tŝ_t = [ŝ_t, u_t].
- **u₂ as graphs.**
  - Two-loop graphs with one P′_t on an uncut line or −R_t(ε) on the cut line;
  - minus the one-loop dressings of u_{1,t}O and of s_{1,t}O;
  - plus the dt-parts of the counterterms;
  - **plus {J^loc_{2,t},·}**, where J^loc is the local dt-action, i.e. the defect O′_u of the proof of thm:path.
- **Transport.** T_path = P exp(−∫u) = 1 − ħU₁ + ħ²(−U₂ + ∫₀¹u_{1,t}U₁(t)dt) + O(ħ³), with ŝ_split T_path = T_path ŝ_std.
- **The ħ² relation** is **proved in general**: s₂^split − s₂^std = ∫₀¹[s_{1,t},u_{1,t}]dt + [s₀,U₂].
- **Three-letter words, segment 2 (t′).** Every marked numerator on projected outputs vanishes. The proof is a block argument: E_ac-subgraphs in 3→2 topologies are forests with leaves, and a cubic vertex with one E_ac leg vanishes. It was checked on 75 rows. So π⊗π u₂^{3→2} = 0 along t′.
- **Three-letter words, segment 1 (t).**
  - The only nonzero marked numerators are the fan with P′ on a rail and the cut on a spoke (6 channels), and R on a rail (2 channels). The output is (𝔣,𝔣), and every one of them is **exactly linear in δ** (8/8).
  - Their ε → 0 limit is a single-pairing proper-time integral, written explicitly.
  - These pieces drop out of the ħ² relation and of the class of s₂.
- **Gauge independence of the class of s₂, pointwise along the whole path.**
  - The projected numerator of every two-loop graph on tr(𝔣𝔣𝔣), tr(c𝔣𝔣) and tr(φ̄𝔣Ψ) is independent of t and t′: 90 rows, 66 of them nonzero.
  - By the stage31 saddle lemma, the fan Q₂ therefore holds at every point of both segments.
- **One loop, from graphs.**
  - The log(3/2) part of ∂_tΘ_t = Q u₁^{22} − u₁^{22}(Qx) holds exactly on 30 ordered pairs (all except (f̂,f̂), both segments), and u₁^{22}(Qx) = 0.
  - Example: u₁^{21}(c^Af̂_B) = −(5/4)C_{AB}{}^E∂_{+ȧ}λ̄_E^ȧ (P′-mark bubble +3/2, R-cut bubble −1/4; index placement as in the engine).

**Corrections.**
1. **Relative sign in eq:Pt-prime-homotopy.**
   - **Where:** `sec5_paqft_transfer.tex:eq:Pt-prime-homotopy` (l.150–152).
   - **Current → correct:** [Q_BV+δ_susy, ∂_{P′_t}] = ∂_t(∂_{P_t}) − ∂_{R_t(ε)} + ∂_{R_t(L)} → **σ(∂_t∂_{P_t} + ∂_{R_t(ε)} − ∂_{R_t(L)})**, with one convention sign σ fixed by eq:costello-QdP.
   - **Reason:** all three terms carry dG times a proper-time weight, and k²∫ℓe^{−ℓk²} = ∫e^{−ℓk²} + εe^{−εk²} − Le^{−Lk²}. This is the proof's own integration by parts (l.157).
   - **Verified:** in both engines (`marked_lines.py`; check_k2 with c = −1 uniformly).
2. **Wording of thm:path.**
   - **Where:** `sec5_paqft_transfer.tex:thm:path` (l.153).
   - **Current → correct:** "unique up to BV homotopy via single-P′_t-marked graphs" → "… through graphs with a single P′_t-marked edge or R_t(ε)-marked cut, together with the canonical transformation generated by the local defect O′_u".
   - **Reason:** u₁^{11} = {J^loc_{1,t},·} ≠ 0 on ψ̂ and f̂ along Q_std → Q_mid (`single_letter.py`). On ψ̂ it is ∝ (1−t)WW̄·F; on f̂ it is ∝ C₂(∂λ̄).
3. **Scope of SCORE D4.** The s₀-exact part of s₂^std is [s₀,U₂] + ∫[s_{1,t},u_{1,t}]. On three-letter words with BPS outputs it vanishes, so it lives in the acyclic-sector outputs and on two-letter words.

**Scripts** (`stage36/ch7_1/`). `marked_lines.py`, `scan_marked.py`, `run_queue.sh` (≈ 2.5 h, peak 1.34 GB), `oneloop_u1.py`, `oneloop_run.py`,
`oneloop_bubbles.py`, `logcheck.py`, `single_letter.py`, `assemble.py` (→ `out/summary.json`). The LaTeX fragment is `Ch7-1.tex` (prop:ch71-explicit,
eq:ch71-u-graphs, eq:ch71-hbar2).

**Open.**
1. The eight single-pairing fan integrals (the value of π⊗π u₂^{3→2} on tr(𝔣𝔣𝔣) along segment 1), about 8 h of engine time.
2. Marked graphs on the other three-letter words.
3. u₂^{2→2} and the acyclic outputs.
4. J^loc_{1,t}, which is needed to close the rational one-loop relation.
5. The two-letter term ∫u_{1,t}U₁(t).

## Ch8-1 — general N=1 deformation cohomology (Kähler K, f_AB(Φ), higher derivatives)

**Verdict: completed (integrated).**
- `stage36/ch8_1/deformations_for_author.tex` is a drop-in for the live article, in C135.
  - **PART A** is the summary Theorem thm:gen-def-summary, for §8.2 right after ex:n4-stabilizer (`sec6_existence.tex:138`).
  - **PART B** is Appendix D (`app:gen-def`), with full proofs.
- Every reference resolves against the live `main.aux`, and the standalone build in the live preamble has 0 errors, 0 Overfull and 0 undefined (`build/fragment_test.pdf`, `check_fragment_refs.py`).
- The Jacobian-ring table was re-run and is identical; the non-quasi-homogeneous Milnor number 11 also follows from Kouchnirenko's formula.

**Statements.** Proved:
- deformations are quantum cocycles; obstructions are page differentials;
- D-terms and chiral F-terms are ξ-torsion, and antichiral F-terms map to −∫Ω∧[P(γ,−½∂₊c)];
- twisted non-renormalization of arbitrary potentials;
- T_twist,ħ is a quasi-isomorphism of deformation complexes, and supersymmetric deformations are unobstructed;
- the Jacobian ring; the field-dependent antichiral gauge kinetic function;
- holomorphic redefinitions, with ŝ^hol𝓜(m) = −∫[m·W̄(ħ)] exactly;
- Q₋-exact couplings move by a homotopy;
- FI terms and kinetic mixing; reductive admissible cohomology.

Sketched (labelled as remarks): the one-loop anomaly of nonlinear redefinitions (coefficient −g²/64π²), and non-renormalizable base theories.

**Corrections.** These are listed in full in the last section as O19–O21.
- the thm:def footnote sign;
- the 𝓜(m) sign mismatch between appendix_def and sec6;
- eq:app-master-balance.

A fourth point concerns our own stage32 (Prop 1.9(2)); it is fixed inside the fragment.

**Open.** The seven calculations of `subsec:dfm-open`:
1. potentials span the twisted deformations;
2. the twist of a non-renormalizable base;
3. the open-index anomaly;
4. non-quasi-homogeneous superpotentials;
5. charged matter in the gauge-kinetic test;
6. Abelian couplings beyond the admissible sector;
7. the integrated Konishi relation.

## Ch9-1 — separated-point physical quantum BPS ring and antiholomorphic descent Ĝ_ȧ

**Verdict: completed (integrated in our rewrite as `article_rewrite/ch08b_ring.tex`, with `ch08a_brackets.tex`).**
- The author-facing drop-in is `stage33/ring.tex` (16 pp; labels `ring:*`; built standalone, 0 errors, 0 undefined), together with `stage33/brackets/brackets.tex`.

**Key results** (status [P] proved, [PS] proof sketched, [O] open).
- **Descent [P]: ring:prop-descent / prop:ring-descent.**
  - On the twisted side, η_ȧ (the contraction with ∂/∂x^{−ȧ}) satisfies ŝ^holη_ȧ + η_ȧŝ^hol = ∂/∂x^{−ȧ} exactly, to all orders.
  - On the physical side, **Ĝ_ȧ := ι_{∞,ħ}η_ȧT_twist,ħ + P_{ac,∞,ħ}∂/∂x^{−ȧ}** satisfies ŝĜ_ȧ + Ĝ_ȧŝ = ∂/∂x^{−ȧ} and TĜ_ȧ = η_ȧT exactly.
  - This needs Q₋ only, not the Ward identities of Q̄_ȧ.
  - Descendants: 𝐀 = exp(dx^{−ȧ}Ĝ_ȧ)A.
- **Point-split product.** (A⋆_rB) = ∫_{S³_r}Ω∧ω_BM (A(x)B(0))_R. It is ŝ-closed and independent of r and of the 3-cycle; it is exact if A or B is exact; and by Hartogs it has no singular OPE terms on cohomology. [P]
- **Coincident product.** Marked product A⋆B := [δ_Aŝ(b_aux^{(0)}B)]_{aux=0}, with an exact Leibniz rule and strict units. At one loop s{A,B}^{(1),γ} = −Φ₂^{(1)}(A,B). Point-split = coincident + ŝ-exact (thm:ring-compare). [P]
- **Ring.** H(F[[ħ]], ŝ) is associative, graded-commutative and unital. On every page the product is classical and d_r is a derivation.
- **Twist [P; 𝒯^⋆ = O(ħ) is PS].** **T is an isomorphism of graded-commutative algebras** onto the holomorphic quantum BPS ring at W̄(ħ) (the published marked product), on cohomology and on every page.
- **Check** (`stage33/checks/oneloop_product/`). Φ₂^{(1)}(tr φ̄φ̄, tr φ̄ψ̂₊) is s-exact at g², in Q_std and Q_split, for SU(2) and SU(3), by exact linear algebra. So d₁[AK] = [A]d₁[K]. The primitive matches the predicted marked triangle with the printed coefficient (in C135: +i√2g/16π² and −i√2g/32π² in eq:ring-check-primitive).

**Corrections.**
1. **The separated-point footnote of thm:obs.**
   - **Where:** `sec7_supercharge.tex`, footnote of thm:obs(2) (l.35).
   - **Current → correct:** "antiholomorphic translation descent ∂₋ȧÔ_i = ŝ^physG_{i,ȧ} via the extended super-Poincaré algebra … separated-point correlators … match the holomorphic factorization-algebra correlators of T Ô_i" → descent holds **unconditionally through the twist** with Ĝ_ȧ = ι_{∞,ħ}η_ȧT + P_{ac,∞,ħ}∂/∂x^{−ȧ}.
   - **Reasons:**
     - The super-Poincaré route (ring:prop-ward) is conditional on the translation Ward identity with the a^μ ghost, which is open.
     - The correlator-matching claim for several insertions is not proved. What is proved is the ring isomorphism on cohomology and pages (thm:ring-twist), and the point-split ring axioms in ball cohomology.
2. **thm:ren-bracket on BPS₁.**
   - **Where:** `sec5_paqft_transfer.tex:thm:ren-bracket` (l.318).
   - **Current → correct:** the one-loop Koszul bracket ⟨X,Y⟩₁ defined on BPS₁ × BPS₁ is **identically zero**, because d₁ is a graded derivation of BPS₁ (ring:cor-d1). Restate it on the letter algebra with open colour indices, or at chain level, as our ch08 does. Consequences (i)–(iv) already use letters.

**Open.**
- [O] The translation Ward identity with a^μ, and whether Ĝ^SP − Ĝ is null-homotopic (the Q̄-built descendant versus the transported one).
- [PS] Smoothness of separated insertions on Conf_k, and independence of the auxiliary scale.
- [PS] 𝒯^⋆ = O(ħ).
- [O] A local-operator version of the physical Hartogs argument.
- [O] λ-brackets and the full A∞/L∞ structure.

---

# Other discrepancies found while syncing (not in the request)

These were found by the agents that ported C123–C137 into our rewrite. Each was re-located in the current text (3b685d2 = live).
"Status" says whether the author has already fixed it.

| # | where (file:label, line) | current → correct | reason / check | status |
|---|---|---|---|---|
| O1 | `sec3_dr_oneloop.tex`, proof of thm:bmhv-vs-hk (l.313–316) | master integrals −1/16π², −ḡ_μν/384π² → **−1/32π²**, **−ḡ_μν/192π²** | Γ-functions + engine (Ch3-3) | open |
| O2 | `sec3_dr_oneloop.tex:eq:bmhv-ff` (l.294) | relative sign − → **+** (or λ̄_ȧ∂₊^ȧf̂) | as printed the κ-contraction kills the glueball class (Ch3-2) | open |
| O3 | `sec3_dr_oneloop.tex:thm:bmhv-vs-hk(2)` (l.288) | "sets s₁′(f̂_B) = 0" → s₁′(f̂_B) = the order-g³ residual of eq:bmhv-s1-fhat; state eq:bmhv-flb **modulo im s₀** | s₀𝒪₁ removes only the g² term (Ch3-2 one-site g³ fit, ratio 1) | open |
| O4 | `sec3_dr_oneloop.tex:prop:bmhv-matter-fullg(1)`, eq:bmhv-matter-fullg-op (l.961, 977) | overall sign → **−**; relative +¼ → **−¼** (gaugino-EOM term) | kernel κ-contraction; 5/4 = 1 + ¼ needs −¼ (Ch3-4) | open |
| O5 | `sec3_dr_oneloop.tex:eq:bmhv-mixed-matter-diag`, line 4 and l.870 | 2r₂(1−r₁−r₂) ≡ ½(1−r₁−r₂) only with the momentum terms of the box density (displayed in Ch3-1) | `t4_box_ibp.py` | open |
| O6 | Konishi-family mixing: formerly lem:composite-ct-trio(2), "the Yukawa log is a multiple of yȳO_Kon" | **The author already removed this item.** The C137 lemma (`sec4_costello_primer.tex:444`) has no item (2), and the open-index eq:konishi-O-ct (`sec4_diagrams.tex:18`) is correct for O_I^J (Ch6-0). Caveat for any traced statement: at I = J the Yukawa line gives W_{ILM}W̄^{IMN}φ̄_Nψ₊^L. This is a multiple of O_Kon only if W_{ILM}W̄^{IMN} ∝ δ_L^N, and the diagonal family J_I = φ̄_Iψ̂^I closes only if W_{ILM}W̄^{IMN} is diagonal. The computed one-loop matrix is γ(J_I) = (W̄W)^I_I J_I + 2Σ_K(Σ_L\|W_{IKL}\|²)J_K and γ_Kon = 3Σ_I(W̄W)^I_I J_I = 6Σ_Iγ_I J_I, a multiple of O_Kon only when (W̄W)^I_I is I-independent | `stage34/complex_rep` §3.4: u(2), R = 2⊕2̄⊕1, W = ySQ̃Q + (y/3)S³; N=4 limit γ_K = 3g²N/4π² (EJSS); no g² part (AGJ) | fixed in the lemma; caveat applies to any traced use |
| O7 | Θ identity Koszul sign: `sec4_diagrams.tex:prop:konishi(1)` ℋ_Kon (l.293) and eq:Theta-t-affine (l.305) | gauge line of ℋ_Kon flips sign; ℋ = J h with h of Ch6-0 D2 | "Q(JX) = JQX" drops (−1)^{\|J\|} (Ch6-0) | open |
| O8 | Pairing signs: `sec4_diagrams.tex:prop:allentries(1)` (l.543), fig:all-pairs-atlas (l.501) | **confirmed**: {c^M,f̂_N}_hol = +4δ, {ψ̂^M,φ̄_N}_hol = +i√2δ, with the author's Leibniz rule | 16/16 classes from the literal action (`pairing_sign.py`) | no change |
| O9 | C133 fibre integration: `sec4_costello_primer.tex`, l.58 and l.77, eq:primer-bv-observable-closure (l.72–75) | (i) "ker H = ker Q_BV ∩ ker QGF ≅ H^•(𝓔,Q_BV)" needs the hypothesis Q_BV = 0 on ker H (for example QGF adjoint to Q_BV); it fails for constant auxiliary-field modes on a torus. (ii) ŝ-exact insertions integrate to a **Δ_{ker H}-exact** functional, not a "Q_BV-exact" one, and vanish once ker H is also integrated over a Lagrangian (or ker H = 0). (iii) The gauge-fermion variation carries (−1)^{\|O\|}/ħ | fibre integration intertwines Δ_BV with Δ_{ker H}; stated with hypotheses in our ch04 lem:costello-fibre | open |
| O10 | C134 ∂_P sign: `sec4_costello_primer.tex:eq:primer-P-def` (l.87–93, the ∂_P line is l.90) | drop (−1)^{\|Φ^A\|}: ∂_PF := ½∫P^{AB}δ_l/δΦ^B δ_lF/δΦ^A | with the factor, ∂_P(Φ^CΦ^D) = −P^{CD} for odd Φ^C, Φ^D (graded-symmetric P), contradicting ∂_P^tree(Φ^C,Φ^D) = +P^{CD} of l.91–92 and "∂_P(z₁z₂) = ∂_P^tree(z₁,z₂)" of l.95 | open |
| O11 | `sec4_costello_primer.tex:eq:check-Keps-derivation` (l.308) and eq:Meps-allorders-split (l.324) | (i) at finite ε the left side ŝ_{L,ε}O_ε[L] differs from the exact conjugation identity by (1/ħ)E_L(S_ε[L])O_ε[L]: add −(1/ħ)E_L(S_ε[L])O_ε[L] on the left, or take the O-connected projection. (ii) the E_bulk,ε split keeps −ħΔ_εS^CT only → −ħΔ_εS^B_{int,ε}, which reduces to the printed form when Δ_εS_int = 0 | expand (Q−ħΔ_L)e^{ħ∂_P} = e^{ħ∂_P}(Q−ħΔ_ε) on S^B + JO^B to order J; our ch04 keeps the exact version | open |
| O12 | Obstacle figure `sec3_action_gauges.tex:fig:sec3-two-obstacles` (l.263–286, panel (a)) | the middle vertex has legs (λ̄, V_μ, ghost), i.e. a (c,λ,V) vertex that eqs. (5.2)–(5.5) do not contain → ghost–gluon vertex → ⟨cc′⟩ → two-point (∂₋λ̄)c′ insertion → ⟨λλ̄⟩ → gaugino–gluon vertex. Each line carries at most one insertion. In panel (b2), name one W and one W̄ vertex (a massless fermion loop with two W vertices vanishes) | vertex table Part II; GΔGΔG = 0 (`stage34/gauge_family/sigma_free.py`) | open |
| O13 | Gauge-path figure `sec3_action_gauges.tex:fig:sec3-gauge-path`, track 3 (l.56–61) | ⟨φφ̄⟩ is drawn alive until the split gauge → it vanishes at the **intermediate gauge** Q_mid (t = 1), like ⟨VV⟩ and ⟨cc′⟩ on track 1; split the track (⟨λ₊λ̄⟩ continues) | the author's own P_t(φ,φ̄) = (1−t)D (`sec4_diagrams.tex`, Step 1, l.333) and "Q_mid = Q_split on chiral matter" (l.33) | open |
| O14 | `sec3_action_gauges.tex`, vertex atlas Part II (l.601, l.605) | "fermion mass if deg W ≥ 2" → "if W has a quadratic part (∂_I∂_JW\|₀ ≠ 0)", likewise for W̄ | a cubic W has deg ≥ 2 and no mass term; the F rows already say "if W carries mass terms" | open |
| O15 | Planar two-loop value: `appendix_dr_higherloop.tex:prop:bmhv-s2`, eq:bmhv-s2 (l.73–76, 84; table l.98–99) | −(N/16π²)²g³/6 in matrix letters with T_A = −it_A (`appendix_conventions.tex:6`) → **+(N/16π²)²g³/6**. The value −1/6 holds in components, or with T_A = +it_A | `stage31/q2general/fff_planar.py` with Q2_SIGNS=C135: Hermitian-basis (c f̂) coefficient +i/6 (C111: −i/6), which converts to +1/6 with T = −it (README §0b) | open: state the basis |
| O16 | Konishi vertex list: `sec4_diagrams.tex`, proof of prop:konishi, Step 1 (l.333) | the five vertices −igcφ̄tφ̄‡, +igctφφ‡, +i√2gψ̄tλ̄φ, −igcψ̄tψ̄‡, +igctψψ‡ have the C111 action signs, i.e. the C135 −S_int/ħ vertex factors of the Part II atlas. +igcF̄tF̄‡ and −½W̄F̄φ̄φ̄ have the C135 **action** signs. Use one rule: under −S, write −igcF̄tF̄‡ and +½W̄F̄φ̄φ̄; under S, write +igcφ̄tφ̄‡, −igctφφ‡, −i√2gψ̄tλ̄φ, +igcψ̄tψ̄‡, −igctψψ‡ (eqs. L-mat, L-bv-xi) | the mixed W̄ rule is the cause of D1. The four g² amplitudes (even in g) and eq:amp-St are confirmed by the engine | open |
| O17 | Split-tier momentum labels: `sec4_diagrams.tex:fig:konishi-combined` (l.147 versus l.178, 193) | the ψ̄ψ₊ line is labelled −(i/3)k₂₊D (drawn I₁→I₂, from ψ̄ to ψ₊), but the ψ̄ψ̂₊ lines are labelled +ik₃₊D (drawn I₂→O, also from ψ̄ to ψ̂). Label every line with one stated orientation, e.g. ⟨ψ̄^ȧ(−k)ψ̂₊(k)⟩ = −ik₊^ȧD (engine t-propagators, `out/ch6_0_audit.json`; Ch6-0 D3) | flagged, not resolved by a separate computation; the amplitudes of eq:amp-split-four and eq:amp-At are confirmed by the engine (Ch6-0) | open (labels only) |
| O18 | Γ^split_{O,ψ₊}: earlier figure Θ/18 versus eq:amp-split-four Θ/9 | **fixed by the author**: the figure (l.151) and eq:amp-split-four (l.299) both read 1/9 | engine: ψ₊ cut-3 component −2t²/9 + t/3 → 1/9 at t = 1 (`out/ch6_0_audit.json`, part E) | fixed |
| O19 | `sec6_existence.tex`, footnote of thm:def (l.127) | "project onto ∫Ω∧[δW̄(γ)]" → "**−**∫Ω∧[δW̄(γ)]" | S_hol ⊃ −∫Ω∧[W̄]; appendix_def's s_W̄ = {−∫Ω∧[W̄],−} (Ch8-1) | open |
| O20 | 𝓜(m): `sec6_existence.tex:eq:flavour-cochain` (l.112) versus `appendix_def.tex:eq:app-deg-minus1` (l.26) | 𝓜(m) = −∫Ω∧[mγβ] in sec6 versus +∫Ω∧[mγβ] in the appendix; eq:app-swbar-action uses −𝓜 and is consistent once tracked → **use one definition** | Ch8-1 | open |
| O21 | `appendix_def.tex:eq:app-master-balance` (l.15–18) | "ν_sum + d₊ + 2d_∂̄ = 2" → "**ν_sum + d₊ = 2**" | subtracting the equation's own two equalities cancels d_∂̄; the printed form would exclude the ∂̄-kinetic terms that lem:enum(2) lists, and the proof's "∂̄ preserves ν" (l.35–37) uses the corrected form (Ch8-1) | open |

---

# Index of corrections by file (article_current at 3b685d2)

| file | items |
|---|---|
| `sec2_primer.tex` | Ch3-2(5) rem:bmhv-zv-zlam-zd-canonical |
| `sec3_action_gauges.tex` | O12 obstacle figure; O13 gauge-path figure; O14 "deg W ≥ 2" |
| `sec3_dr_oneloop.tex` | O1 (= Ch3-3(1)) master integrals; O2 (= Ch3-2(2)) eq:bmhv-ff; Ch3-2(1) eq:bmhv-glueball-fullg g/2, no O(c), f̂; Ch3-2(3) Step 2 box weights; Ch3-2(4) Step 3 attributions and tab:bmhv-classes; O3 thm:bmhv-vs-hk(2); Ch3-3(2) lem:bmhv-feynman-cell; Ch3-1(1)(2) lem:bmhv-general(b), eq:bmhv-delta-brst and proof; Ch3-1(3) r-orientation; O5/Ch3-1(4) box density; O4/Ch3-4(1) prop:bmhv-matter-fullg sign and −¼; Ch3-4(2) η-invariance sign; Ch3-4(3) prop:bmhv-matter-fullg(2) |
| `sec4_costello_primer.tex` | O9 C133 fibre integration; O10 ∂_P sign; O11 eq:check-Keps-derivation and eq:Meps-allorders-split; Ch6-2(3) one sentence on s^{(1)}(A₁) |
| `sec4_diagrams.tex` | Ch6-1(1) eq:konishi-O-ct sign and ψ̂₊; Ch6-0 D3 l.17; D1 eq:amp-S5-WWb, Θ_std, eq:S14-finite-epsL; D2/O7 ℋ_Kon; O16 vertex list; O17 split-tier labels; Ch6-2(1)(2) l.466 and l.472; D6 prop:allentries(2); Ch6-4 prop:gauge-dressing(3); Ch6-5 l.795 and l.824 |
| `sec5_paqft_transfer.tex` | Ch7-1(1) eq:Pt-prime-homotopy; Ch7-1(2) thm:path wording; Ch9-1(2) thm:ren-bracket |
| `sec6_existence.tex` | O19 thm:def footnote; O20 eq:flavour-cochain |
| `sec7_supercharge.tex` | Ch9-1(1) footnote of thm:obs |
| `appendix_def.tex` | O20 eq:app-deg-minus1; O21 eq:app-master-balance |
| `appendix_dr_higherloop.tex` | O15 eq:bmhv-s2 sign and basis |
| `checks/` | D4 the "15" breakdown; D5 `verify_ch06_all_pairs.py` asserts nothing on the 16 pairs |
| request text | Ch6-1(2) premise; Ch6-2(1) "log ε"; D3 q₋q₊ sign; D4 the 4+1+4 count |

**Resources.**
- All runs used one engine process at a time, under memory guards (≤ 1.5 GB). The peaks were 1.49 GB (Ch3-1, chunked) and 1.34 GB (Ch7-1); everything else was below 1.3 GB.
- No Mathematica was used.
- Python 3.13.2, sympy 1.14.0, numpy 2.2.6.
- Each folder's README gives the exact run order.
