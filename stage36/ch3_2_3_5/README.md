# Stage 36 / Ch3-2, Ch3-3, Ch3-5: one-loop BMHV graphs behind Chapter 3, evaluated off shell

Audit items `[CLAUDE-AUDIT: Ch3-2]`, `[CLAUDE-AUDIT: Ch3-3]` and `[CLAUDE-AUDIT: Ch3-5 & Ch3-6]` of
`CLAUDE_CALCULATION_AUDIT_AND_HELP_REQUEST.md` (Part III.2, III.3, III.5), on `article_current/sec3_dr_oneloop.tex`
(= GitHub 3b685d2). Drop-in LaTeX: [`ch3_2.tex`](ch3_2.tex), [`ch3_3.tex`](ch3_3.tex), [`ch3_5.tex`](ch3_5.tex).

## Summary of verdicts

| item | verdict |
|---|---|
| Ch3-2 (1) open-index f̂_A f̂_B at g³, channel (λ̄,V,V) | **completed**: 110 graphs, five families; one-site part = s_1(f̂_A)f̂_B + f̂_A s_1(f̂_B) with eq:bmhv-s1-fhat exactly; two-site part = covariant completion of the g² two-site result + two explicit chain-coloured terms (below). No graph carries V₋, λ_a or ∂₋. |
| Ch3-2 (1) eq:bmhv-ff | **corrected**: the second term has the wrong relative sign (should be `+`, or λ̄_ȧ ∂^ȧ instead of λ̄^ȧ ∂_ȧ); eq:bmhv-alld and prop:bmhv-gaugino-equiv already have the right relative sign. |
| Ch3-2 (2) B_glue^(1) | **corrected and completed**: the explicit term is **+(g/2)** C^E_CD V_+ȧ^C V_+^{ȧD} λ^‡⁻_E, not +(g/6) (three independent checks: g³ λ̄VV, g⁴ λ̄VVV, g³ ghost–antifield channel). **No explicit ghost term** is needed: the "+O(c)" should be deleted. The first line must carry f̂ (not f₊₊) for the identity to hold with antifields. |
| Ch3-2 (3) per-graph rational weights, panel (b3) / Table 3.1 | **completed** (table below), plus the g² split: Γ_tri,gg does carry an EOM term (8/3 𝒯₂), so "0 EOM" in the proof is wrong; the class shares 1/3, 2/3 are right. |
| Ch3-2 discrepancy (V,V,V) glueball pole 6 vs −10 | **resolved: sign error in the conversion, no closed operators needed.** The engine Casimir is F_acd F_bcd = −6 δ_ab (F = tr t[t,t] is imaginary), not +6. With it, π₂ = −4, π₃ = −3 and π₃ − π₂ = +1 = the singular-identity prediction. The off-shell poles have no V₋ or p₋ part; the closed part of O^CT is 3 ε̂ κ f̂ f̂ = (b₀/C₂) ε̂ κ f̂ f̂. |
| Ch3-2 flag: c f̂ boxes ±1 vs ±½; ghost box +1/6 / −1/6 vs −1/96 / +1/96 | **confirmed**: gaugino-line box +1, three-gluon-line box −1, two-ghost-vertex box +1/6 (barred) and −1/6 (hat), in units where the covariant completion of (∇λ̄)c is 1. 1/96 = (1/6)/16 (units g³/π² instead of g³/16π²). |
| Ch3-2 flag: {S, z𝒩_Φ} rescaling | **the text is wrong, the counterterms are right**: with the article's antibracket (sec2_primer eq. primer-bv-ops), {S, z𝒩_Φ} rescales Φ ↦ (1 − ħz)Φ and Φ^‡ ↦ (1 + ħz)Φ^‡; this is what Z_V = 1 + ε̂ ⇔ z_V = −ε̂/2 (eq:bmhv-sct-full) and a = −2z_V (eq:bmhv-ab-general) use. |
| Ch3-3 master integrals | **corrected**: ∫ℓ̂²/(ℓ²+Δ)³ = −1/(32π²) (article: −1/(16π²)); ∫ℓ̂²ℓ̄_μℓ̄_ν/(ℓ²+Δ)⁴ = −ḡ_μν/(192π²) (article: −ḡ/(384π²)). Both off by 2, in opposite directions. |
| Ch3-3 general off-shell momenta, (m₁,m₂) ≥ 1 | **completed**: at general 4D momenta (p₁·p₂ ≠ 0) every output is free of p₋, V₋, λ_a (exact, all graphs, patterns (0,0),(1,0),(0,1),(1,1)); proof for all orders by J_L-charge saturation; the ḡ_μν remainders therefore cancel identically, and the non-class part is the λ₋ EOM, i.e. s₀-exact higher-derivative λ^‡⁻ counterterm shifts. Cross-checked against the independent Stage 35 reading. |
| Ch3-5 (1) φ̄_I ∇₋ȧ φ^I (adjoint matter, g²) | **confirmed explicitly**: both operator cuts vanish; the bulk-cut graphs on 𝒲 (41 + 45, of which 10 + 8 non-zero, quartic Δ₀ included) cancel exactly, and s₀𝒲 has no non-vanishing graph in any channel allowed by J_L; so s₁𝒲 = {δS₁,𝒲} = z_φ s₀𝒲 = s₀(z_φ𝒲) and s₁(s₀𝒲) = 0 = −s₀(s₁𝒲). Explicit primitive z_φ𝒲; {δS_recover^part, 𝒲} = 0. |
| Ch3-5 (2) two loops | **not run**; precise requirements stated |


## Conventions and method (read first)

- **Engine.** The Stage 25 one-loop BMHV ring engine (`stage25/bmhv.py`, `model.py`; explicit 4d spinor components,
  formal hat Clifford algebra reduced to its metric part, Taylor expansion in external momenta, finite part −2R₁) plus
  the quartic gluon vertex of `stage35/ch03_explicit/mext.py`, the BRST antifield vertices −g[c,Λ]·Λ^‡ and g[V,c]·V^‡
  (new, `lib36.py`), and for Ch3-5 the Stage 26 adjoint-matter Majorana model (`stage26/mmodel.py`, `mvertices.py`),
  completed here by the **quartic part of Δ₀** (Stage 26 builds the cubic part only; `run_nonbps.delta_quartic`).
- **New reader (`lib36.full_poly`).** Every output is read **off shell**: all four components of each external Λ
  (λ₊, λ₋, λ̄₊̇, λ̄₋̇), of each V (V₊ȧ, V₋ȧ) and of each momentum (p₊ȧ, p₋ȧ). Stage 25/35 kept only λ̄, V₊ and
  holomorphic momenta. Colour is evaluated numerically on su(3) (600 sampled entries of the open-index tensors) and all
  fits are least squares with exact rational read-off (residuals ≤ 4·10⁻¹⁴ unless stated).
- **Dictionary to the article (C135), derived, not assumed.** Engine: weight e^{S}, ∇ = ∂ + g[V,·], colour
  F_abc = tr(t_a[t_b,t_c]) with tr t_a t_b = δ_ab, letter 𝔣 = (i/2)f̂. Article identities are polynomial in
  (g, C, κ) and hold verbatim under C^A_BC ↔ F_abc, κ ↔ δ, **C₂ ↔ F_acd F_bcd/δ_ab = −6** (su(3)), with the intrinsic
  letters λ̄_N := −½ Q V₊ (= Λ_{2+ȧ} exactly) and f_N defined by Q f_N = −2∇₊ȧλ̄^ȧ (ε^{01} = +1; the article's own sign of
  ε drops out of every identity checked, all being bilinear in ε). The engine computes s₁(𝔣_A𝔣_B) = −¼ s₁(f̂_A f̂_B).
  The g² glueball fit returns exactly (6, 2, −1) = −¼·(−6)·(4, 4/3, −2/3): the dictionary, the overall sign and the
  article's coefficients 4, 4/3, −2/3 are confirmed in one stroke.
- **Structures used throughout (article notation).** E^B := (∇₊ȧλ̄^ȧ)^B (λ₋ EOM, s₀λ^‡⁻_B = −iE_B at c = Φ^‡ = 0) and
  𝒯₁ = κ(∇₊ȧ f)λ̄^ȧ, 𝒯₂ = κ f·E, 𝒯₃ = V₊ȧ·(∇₊^ȧE), 𝒯₄ = g C^E_CD V₊ȧ^C V₊^{ȧD} E_E.
  The article's eq:bmhv-glueball-fullg at c = Φ^‡ = 0 reads (g²C₂/16π²)[4𝒯₁ + (4/3)𝒯₂ − (2/3)𝒯₃ + (1/6)𝒯₄].
- **Exact identity found here** (`chk_fierz.py`, residual 0): 𝒯₁ + 2𝒯₂ − 𝒯₃ + ½𝒯₄ = ∂₊ȧ(κ(∂₊ḃV₊^ḃ)λ̄^ȧ + V₊^ȧ·∂₊ḃλ̄^ḃ),
  a two-field total derivative. So at three and more fields the four structures are dependent (rank 3 at g³, rank 1 at
  g⁴), and the order-g³ data fix the 𝒯₄ coefficient once g² fixes those of 𝒯₁,₂,₃.

## Answer to audit Ch3-2

### (1) Open-colour-index f̂_A f̂_B at order g³, channel (λ̄, V, V) — diagram by diagram

Census (`run_ff.py`, off shell): 110 graphs in five families (Figure in `ch3_2.tex`): boxes with three cubic vertices;
triangles with the quartic gluon vertex; curvature triangles (one external gluon from f^{(2)}); hat-gluon triangles
(internal V̂ from the nonlinear part of E_f); bubbles (both nonlinear parts). No Δ₀ double-insertion graph and no ghost
loop exists in this channel. **No graph, individually, carries V₋, λ_a or ∂₋**, at general off-shell momenta.

Colour splits into one-site graphs (ring closed on one letter) and two-site graphs (colour chain A–X–Z–Y–B). With the
chain notation [p|m|q] := C_{Apu} C_m^{uv} C_{Bqv} and c₄(x,y) = C_{Axu}C^u_{By}, c₅(x,y) = C_{Ayu}C^u_{Bx}
(x on the first factor, y on the second), in units 1/(16π²):

- **order g²** (`ana_open.py`, exact, residual 4·10⁻¹⁵):
  16π² s₁(f̂_A f̂_B) = g²(c₄+c₅)[2(∂₊ȧf)^x λ̄^{ȧy} + (8/3) f^x E^y − (1/3) V₊ȧ^x (∂₊^ȧE)^y] − 2g²C₂ (E_A f_B + f_A E_B).
  The one-site part is eq:bmhv-s1-fhat at g² on each letter. The class part is
  −(g²/8π²)[C^E_AF C^F_BG (∂₊ȧf̂_E)λ̄^{ȧG} **+** C^F_AE C^G_BF λ̄^{ȧE}(∂₊ȧf̂_G)].
- **order g³, one-site** (`ana_open3.py`): equals −¼[s₁(f̂_A)f̂_B + f̂_A s₁(f̂_B)] with eq:bmhv-s1-fhat at order g³
  **including its residual (g³C₂/32π²) C_BDE V^E λ̄^D** — ratio 1, residual 2·10⁻¹⁴. Per family: bubbles
  (−3 𝒯₂-type + 3 W-type), hat-gluon triangles (−15/4 W-type), engine units, W := [V₊ȧ, λ̄^ȧ]·f.
- **order g³, two-site** (`ana_open3.py`, residual 1.4·10⁻¹⁵): the covariant completion (∂ → ∇, f with f^{(2)}, E
  covariant) of the g² two-site result **plus**
  −(g³/32π²)([V^x|V^y|E] − [E|V^y|V^x]) V₊ȧ^x V₊^{ȧy} E^z − (g³/16π²)([f|V|λ̄] − [λ̄|V|f]) V₊ȧ^x λ̄^{ȧy} f^z.
  The first is s₀ of a chain-coloured VVλ^‡⁻ operator; the second is the two-site counterpart of the single-letter
  residual of eq:bmhv-s1-fhat.
- **per family** (`ana_open3_fam.py`, `ana_tables.py` → `out/open3_families.json`, `out/tables.json`): the boxes and the
  sum (curvature triangles + quartic triangles) each lie in the 13-dimensional span {𝒯₁,₂,₃ × c₄,c₅; chain 𝒯₄; chain W};
  the curvature and quartic triangles separately do not (residual norm 2.04 each, equal and opposite). Exact rational
  coefficient vectors per family are in the JSON.
- **"VVVc"**: at O(ξ¹), c = Φ^‡ = 0 there is no external-ghost graph on f̂f̂ (an external c needs a c̄ line ending on an
  antifield vertex). The VV c and VVV c terms of the request are the ghost representative λ̄ ≡ −½∇₊c of the λ̄VV terms
  above, i.e. the order-g³ and g⁴ terms of (∇₊f̂)(∇₊c) in prop:bmhv-gaugino-equiv.

### (2) The O(c) terms of B_glue^(1), and s₀B_glue with c ≠ 0 and Φ^‡ ≠ 0

- **The explicit coefficient is g/2, not g/6.** At c = Φ^‡ = 0 the 110 graphs at g³ sum to exactly
  3𝒯₁ − (2/3)𝒯₂ + (1/3)𝒯₃ (three fields), which by the identity above equals 4𝒯₁ + (4/3)𝒯₂ − (2/3)𝒯₃ + **½**𝒯₄;
  with 1/6 one would need 11/3, 2/3, −1/3 (`ana_tables.py`, `chk_rank.py`: residual 1.4 with g/6, 10⁻¹⁴ with g/2).
  Independent check at **g⁴** (`run_ff4.py`, 588 pentagon/box graphs, `ana_glue4.py`): the best coefficient is again
  ½ (residual 10⁻¹⁴; g/6 gives residual 4). In the article's own g⁴ normalization the 588 graphs give
  −3/8 = −½ (class) + ⅛ (s₀B) — exactly the article's numbers — and ⅛ is what g/2 gives; g/6 would give 1/24.
  The insertion split (lin·lin, lin·nl, nl·nl) = (7/18, −19/18, 5/3) of the total reproduces −7/48, 19/48, −30/48.
- **Ghost dependence (antifield number 1): no explicit ghost term is needed.** s₀B_glue has ghost terms only through
  s₀V₊ = −∇₊c − 2λ̄ and the BRST rotation of λ^‡⁻, all ∝ λ^‡⁻:
  (ig²C₂/16π²)[(2/3)(∂₊ȧc)·(∂₊^ȧλ^‡⁻) + (2/3 − 2β) g C^E_CD (∂₊ȧc^C) V₊^{ȧD} λ^‡⁻_E], β the explicit coefficient.
  The graphs with the BRST antifield vertex gC c λ λ^‡ and the ghost–gluon vertex give (`run_cdd.py`, `ana_cdd.py`):
  channel (c, λ^‡) at g²: exactly the first term (4 graphs); channel (c, V, λ^‡) at g³: exactly the second **with β = ½**
  (24 graphs; β = 1/6 would flip its sign); no λ^{‡+} or λ̄^‡ component. Channel (c, V, V, λ^‡) at g⁴: 104 graphs,
  sum 2·10⁻¹⁵ (prediction 0). Channel (c, V^‡, Λ) at g³ (`run_cvd.py`): no graph survives (e.g. through the holomorphic
  numerator σ^μ₊ȧσ_μ₊ḃ = 0). No other ghost channel exists at O(ξ¹). So the "+O(c)" in eq:bmhv-glueball-fullg should be **deleted**.
- **First line must carry f̂.** κ(∇₊ȧf̂)λ̄^ȧ is s₀-closed off shell (s₀∇₊f̂ = gC c ∇₊f̂ − 2gC λ̄ f̂ and the last term
  drops by symmetry of κλ̄λ̄); κ(∇₊ȧf)λ̄^ȧ is not (s₀f = ... − 2E). With Φ^‡ ≠ 0 the identity needs f̂.
- **Not computed:** the O(ξ²) channels — with antifields, (λ̄, λ^‡), (V, V^‡), D^‡, which involve the antifield lines of
  Δ₀ (eq:bmhv-cme-defect, lines 2–3) and the λ^‡λ^‡ part of κf̂f̂, and the antighost channels (c̄, λ̄, λ̄) from the
  Feynman-gauge mixing vertex. What can be said without them: R := s₁(κf̂f̂) − (g²C₂/4π²)κ(∇f̂)λ̄ − s₀B_glue is s₀-closed
  and vanishes on every O(ξ¹) channel, with and without ghosts and λ^‡ (all computed above). If it also vanishes on the
  antifield-free O(ξ²) channels, acyclicity of the Koszul–Tate differential on local forms at positive antifield number
  gives R = s₀X with X of antifield number ≥ 2 (c V^‡ λ^‡-, (λ^‡)²-type), so B_glue^(1) could at most need (Φ^‡)² terms.

**Corrected eq:bmhv-glueball-fullg:**
s₁(κf̂f̂) = (g²C₂/4π²) κ(∇₊ȧ **f̂**)^A λ̄^{ȧB} + s₀B, B = (ig²C₂/16π²)[(4/3)f^Bλ^‡⁻_B − (2/3)V₊ȧ^B(∇₊^ȧλ^‡⁻)_B + **(g/2)** C^E_CD V₊ȧ^C V₊^{ȧD} λ^‡⁻_E], no ghost term.

### (3) Individual rational weights (panel (b3), Table 3.1) — `ana_g2split.py`, `out/g2split.json`

κf̂f̂, c = Φ^‡ = 0, general off-shell momenta, coefficients of (𝒯₁, 𝒯₂, 𝒯₃) in units gⁿC₂/16π² (unique: 𝒯₁,₂,₃ are
independent at two and at three fields; the identity above eliminates 𝒯₄ at three fields):

| order | panel | graph | 𝒯₁ | 𝒯₂ | 𝒯₃ |
|---|---|---|---|---|---|
| g² | (a1) | two-gaugino triangle Γ_tri,gg | 4/3 | 8/3 | 0 |
| g² | (a2) | three-gluon triangle Γ_tri,3g | 8/3 | 8/3 | −2/3 |
| g² | (b1) | hat-gluon bubble | 0 | −4 | 0 |
| g² | | **sum** | **4** | **4/3** | **−2/3** |
| g³ | (b3) | boxes, 3 gaugino vertices | 0 | −4/3 | 4/3 |
| g³ | (b3) | boxes, 2 gaugino + 1 three-gluon | 2/3 | 2 | −1 |
| g³ | (b3) | boxes, 1 gaugino + 2 three-gluon | 2/3 | 7/3 | −1 |
| g³ | (b3) | quartic-vertex triangles | 3 | 4 | −1 |
| g³ | (b3) | curvature triangles, 2 gaugino vertices | 2 | 6 | −2 |
| g³ | (b3) | curvature triangles, gaugino + three-gluon | −7/3 | −20/3 | 3 |
| g³ | (b1) | hat-gluon triangles, 2 gaugino vertices | −2 | −6 | 2 |
| g³ | (b1) | hat-gluon triangles, gaugino + three-gluon | −3 | −9 | 3 |
| g³ | (b1) | bubbles (both nonlinear parts) | 4 | 8 | −4 |
| g³ | | **sum** = (4𝒯₁ + (4/3)𝒯₂ − (2/3)𝒯₃ + ½𝒯₄) at 3 fields | **3** | **−2/3** | **1/3** |

Family sums are gauge covariant (boxes (4/3, 3, −2/3); curvature (−1/3, −2/3, 1); hat-gluon (−5, −15, 5)); single
graphs are not: the 110 graphs span a 6-dimensional space, the T-structures 3 (`chk_rank2.py`).
**Discrepancy with the proof of thm:bmhv-vs-hk, Step 3:** "Γ_tri,gg ... with zero EOM" is wrong (it carries 8/3 𝒯₂);
"Γ_tri,3g ... fixing +4/3 and −2/3" is wrong as attribution: 4/3 = 8/3 + 8/3 − 4 is the sum of (a1), (a2), (b1);
−2/3 comes from (a2) alone. The class shares 1/3, 2/3 are right.

### Discrepancy left open by stage35/ch03_explicit: the (V,V,V) pole — resolved

`run_ct.py`, `ana_ct.py`. Stage 35 divided engine poles by C₂ = +6. The engine's colour gives F_acd F_bcd = −6δ_ab
(F = tr t[t,t] is imaginary for Hermitian t). With the correct sign: pole_VV = π₂·tree, π₂ = −4; pole_VVV = π₃·(full
order-g part of κff), π₃ = −3. The singular identity (eq:bmhv-sing-cancel with eq:bmhv-sct-full and the article's
bracket) gives O^CT = −(3/2)ε̂ g∂_g O + ½ε̂ V∂_V O + (closed), hence **π₃ − π₂ = +1**: satisfied exactly. In Stage 35's
units "6 vs −10" was this sign (π₃′ = 2 + 2π₂ with π₂ = −4 gives −6 = the computed value). Off shell, the poles have no
V₋ or p₋ part: there are no EOM operators to find. The closed part is 3ε̂ κf̂f̂ = (b₀/C₂)ε̂ κf̂f̂ (b₀ = 3C₂ for N=1 SYM).

### Flags settled

- **c f̂ boxes** (`run_cf.py`, `ana_cf.py`): with [p|m|q] as above and Lorentz structure V₊ȧλ̄^ȧc,
  gaugino-line box = +1·[c|λ̄|V], three-gluon-line box = −1·[c|V|λ̄], two-ghost-vertex box = +1/6·[V|c|λ̄] (barred
  gluon), −1/6·[V|c|λ̄] (hat gluon), each residual ≤ 10⁻¹⁵; their sum is the covariant completion of (∇λ̄)^D c^E,
  = [c|λ̄|V] − [c|V|λ̄] (Jacobi). **Confirmed: ±1 (not ±½) and ±1/6 (not ∓1/96)**; 1/96 = (1/6)/16. The λ̄^{ȧD}∂₊ȧc^E
  term of eq:bmhv-cf-raw gets no g³ completion (coefficient 0), consistent with the article's ∂ there.
- **{S, z𝒩_Φ}** (`nphi_sign.py`, Grassmann toy with the article's bracket): {S, z𝒩_V} = −2k V² + V^‡c, i.e.
  Φ ↦ (1 − ħz)Φ, Φ^‡ ↦ (1 + ħz)Φ^‡. rem:bmhv-zv-zlam-zd-canonical (sec2_primer) states the opposite and must be
  corrected; eq:bmhv-sct-full (Z_V = 1 + ε̂ with −½ε̂𝒩_V) and eq:bmhv-ab-general (a = −2z_V) are right as printed.

## Answer to audit Ch3-3

- **Master integrals** (`master_integrals.py`, Γ-functions and the engine rule agree):
  ∫ℓ̂²/(ℓ²+Δ)³ = **−1/(32π²)** (article: −1/(16π²)); ∫ℓ̂²ℓ̄_μℓ̄_ν/(ℓ²+Δ)⁴ = **−ḡ_μν/(192π²)** (article: −ḡ/(384π²)).
  The ratio is 1/6, not 1/24. The per-graph values of the chapter come from the full computation and are unaffected.
- **General off-shell momenta, (m₁,m₂) ≥ 1** (`run_deriv.py`, `ana_deriv.py`, `out/deriv_fit.json`): full one-loop
  finite parts at general 4d momenta (p₁·p₂ ≠ 0, all components of every external field) for
  (m₁,m₂) ∈ {(0,0),(1,0),(0,1),(1,1) in both index orders} on f̂_A f̂_B, c^A f̂_B at O(ξ¹) and at O(ξ²):
  **every output is independent of p₋ȧ and free of V₋, λ_a** (norms exactly 0). The on-shell parts equal the
  holomorphic-plane values verified graph by graph in Stage 35 (`chk_stage35_deriv.py`: identical polynomials).
- **Why, to all orders** (J_L saturation): Spin(4)_bar is unbroken by the BMHV split, so J_L (+½ per lower +, −½ per
  lower −) is conserved graph by graph; Q₋ carries −½. On (∂₊^{m₁}f̂)(∂₊^{m₂}f̂) the output needs J_L = 3/2 + (m₁+m₂)/2,
  and power counting gives λ̄, one V and m₁+m₂+2 momenta whose maximal J_L is exactly that: every V is V₊, every momentum
  p₊, so neither p₋ nor any J_L-neutral p_i·p_j can appear. The same count saturates for c f̂ at O(ξ¹) (λ̄, c, m+1
  momenta) and O(ξ²) (λ̄λ̄, m momenta). Hence the ḡ_μν Δ(x) remainders of ∫ℓ̂²ℓ̄ℓ̄/(ℓ²+Δ)ⁿ cancel identically at any
  momenta, and the ḡ contractions of a ∂₊ index with a barred propagator index stay holomorphic. The restriction
  p_{i,−ȧ} = 0 in lem:bmhv-feynman-cell can be dropped.
- **What the non-class part is**: the off-shell output minus its on-shell (class) part vanishes at λ̄ = u p₊, i.e. it is
  proportional to the λ₋ EOM: X^{(m₁,m₂)}·(∂₊^k E) = s₀(i X^{(m₁,m₂)}·∂₊^kλ^‡⁻) at c = Φ^‡ = 0 — s₀-exact shifts by
  higher-derivative λ^‡⁻ operator counterterms (eq:working-ambiguity). No other operator occurs.

## Answer to audit Ch3-5

### (1) Explicit one-loop evaluation on 𝒲 = φ̄_I ∇₋ȧ φ^I

Setting (`run_nonbps.py`, `ana_nonbps.py`, `out/nonbps_fit.json`): adjoint chiral multiplet (real R, Δ_BRST = 0),
W = W̄ = 0, order g², Feynman gauge, both ȧ. 𝒲 is not s₀-closed; s₀𝒲 = −i√2 κ φ̄ ∇₋ȧ ψ₋ (c = 0).

- Both operator cuts vanish identically: {S_d, 𝒲}_d = s₀𝒲 and {S_d, s₀𝒲}_d = 0 (φ and ψ₋ enter through constant
  spinors; the rank-one hat bilinear vanishes, lem:bmhv-pp). So s₁ = [bulk cut −Δ₀/ħ] + {δS₁, ·}.
- s₁𝒲, channel (φ̄, ψ₋): 41 graphs; 10 non-zero, each ±(√2/24) or ±(√2/12) × κφ̄_A(p_φ̄ + 2p_ψ)₋ȧ ψ₋B (units g²C₂/16π²),
  cancelling within the Yukawa graphs (hat-gluon vs D-term part of Δ₀) and within the scalar–gluon graphs.
  Channel (λ̄, V₋): 45 graphs (incl. 3 quartic-Δ₀ bubbles); 8 non-zero, each ±(i/12)×κ ε λ̄ V₋ (p_λ̄ + 2p_V)₋ȧ,
  cancelling within the Yukawa graphs. Finite parts and poles sum to 0 in both channels. J_L puts one ψ₋ or V₋ and one
  p₋ in every output; these are the two populated two-leg channels.
- s₁(s₀𝒲): every two-leg channel compatible with J_L and power counting — (λ̄,λ̄), (λ̄,ψ), (ψ,ψ) — and also (φ̄,F),
  (φ̄,φ̄) receive no non-vanishing graph.
- **Result:** at c = Φ^‡ = 0, s₁𝒲 = {δS₁, 𝒲} = z_φ s₀𝒲 = s₀(z_φ 𝒲) and s₁(s₀𝒲) = {δS₁, s₀𝒲} = 0. The identity
  s₁(s₀𝒲) = −s₀(s₁𝒲) of eq:bmhv-nonbps-exact holds term by term; the **explicit s₀-primitive is z_φ 𝒲**.
- **{δS_fin^(1), 𝒲}:** δS_recover^part (V_μ and λ^{‡+} only) gives 0; z_g g∂_gS gives 0 (no antifields);
  {{S, z_Φ𝒩_Φ}, 𝒲} = z_φ s₀𝒲 at c = 0 (s₀φ̄ = 0, Q₋V₋ = 0); {{S, z_Φ𝒩_Φ}, s₀𝒲} = 0. At the article's choice
  (z's = 0) both sides of eq:bmhv-nonbps-exact vanish graph-sum by graph-sum.
- Not covered: complex R (needs the single-Majorana Δ_BRST, item Ch3-1/3-4 of the sibling folder), W ≠ 0, the matter
  sector's own finite restoration counterterm (not given in the article), antifield channels.

### (2) Two loops (Appendix B) — not run; what it takes

stage26/twoloop/eng2.py already contains every ingredient for tr(f̂f̂f̂) at derivative order 0 (26 544 contractions,
IR rearrangement, BPHZ with the finite n×pole parts; 13 processes × 32 min per numeric point). The requested words need:
(i) ghost words tr(c f̂ f̂) etc.: the O(ξ) ghost–gaugino mixing vertex inside two-loop graphs (`sequences` with
`MD.mixing()`), roughly doubling the contraction count, and external c legs; (ii) derivative words on R₂: derivative
letters e^{α·∇₊} in `ops3.py` with the Taylor degree raised from 4 to 4 + m and a fit in (α, β) or several numeric points
per bidegree; (iii) pure-SYM words with λ̄ letters: λ̄ letters (closed exactly, no E) and the corresponding [Δ₀ ⊗ O]
two-loop graphs; (iv) one-loop counterterm insertions δS_fin^(1) and 𝒪₁ (here g/2, not g/6, in B_glue). Under the
1.5 GB single-process cap the tr(f̂f̂f̂) run alone is ≈ 7 CPU-hours per point; each item above multiplies this.

## Discrepancies with the author's text (equation label → what it should say)

1. **eq:bmhv-glueball-fullg**: explicit term +(g/2)C^E_CD V₊ȧ^C V₊^{ȧD}λ^‡⁻_E (not g/6); delete "+O(c)"; first line
   κ(∇₊ȧ f̂)^A λ̄^{ȧB} (f̂, not f₊₊) for the identity with antifields.
2. **eq:bmhv-ff**: relative sign of the two terms is +; equivalently keep − and write λ̄_ȧ(∂₊^ȧ f̂_G).
3. **Proof of thm:bmhv-vs-hk, master integrals**: −1/(32π²) and −ḡ_μν/(192π²).
4. **Proof of thm:bmhv-vs-hk, Step 2**: box weights +1 and −1 (not +½, −½); two-ghost-vertex box +1/6 and −1/6 in the
   same units (not −1/96, +1/96).
5. **Proof of thm:bmhv-vs-hk, Step 3**: Γ_tri,gg carries (4/3)𝒯₁ + (8/3)𝒯₂ (not "zero EOM"); 4/3 and −2/3 come from
   (a1)+(a2)+(b1) and from (a2) respectively; the g³ statement "fix the +g/6 coefficient" should read g/2.
6. **Table tab:bmhv-classes**: rows (a1), (a2) as in the table above; (b3) per-graph weights now available.
7. **lem:bmhv-feynman-cell**: the restriction p_{i,−ȧ} = 0 is unnecessary (J_L saturation); the ḡ remainders cancel
   identically at general momenta.
8. **rem:bmhv-zv-zlam-zd-canonical** (sec2_primer): {S, z_Φ𝒩_Φ} rescales Φ ↦ (1 − ħz_Φ)Φ, Φ^‡ ↦ (1 + ħz_Φ)Φ^‡.
9. **thm:bmhv-nonbps** is confirmed on φ̄∇₋φ (adjoint matter, g²), with explicit primitive z_φ𝒲.

## Files

| script | what | output |
|---|---|---|
| `lib36.py` | off-shell reader, colour, fits, antifield vertices (Λ^‡, V^‡) | — |
| `ops36.py` | tree matrix elements of candidate operators in engine language | — |
| `run_ff.py` | f̂_A f̂_B: g² (Λ,V), g³ (Λ,V,V), Δ₀ part | `out/ff_offshell.json` |
| `run_ff4.py` | g⁴ (Λ,V,V,V) | `out/ff4_offshell.json` |
| `run_cdd.py`, `run_cdd4.py`, `run_cvd.py` | ghost–antifield channels | `out/cdd*_offshell.json`, `out/cvd_offshell.json` |
| `run_cf.py` | c f̂: g² (Λ,c), (Λ,Λ) ξ², g³ (Λ,V,c) | `out/cf_offshell.json` |
| `run_ct.py` | poles of κff, (V,V), (V,V,V) | `out/ct_offshell.json` |
| `run_deriv.py` | derivative patterns off shell (ff, cf ξ, cf ξ²) | `out/deriv_offshell.json` |
| `run_nonbps.py` | φ̄∇₋φ and s₀ of it, adjoint matter, quartic Δ₀ | `out/nonbps_offshell.json` |
| `ana_glue.py`, `ana_tables.py`, `ana_g2split.py`, `ana_glue4.py` | glueball fits, per-graph tables, g⁴ | `out/glue_fit.json`, `tables.json`, `g2split.json`, `glue4_fit.json` |
| `ana_open.py`, `ana_open3.py`, `ana_open3_fam.py` | open index g², g³, per family | `out/open_fit.json`, `open3_fit.json`, `open3_families.json` |
| `ana_cdd.py`, `ana_cf.py`, `ana_ct.py`, `ana_deriv.py`, `ana_nonbps.py` | the corresponding analyses | `out/*_fit.json` |
| `chk_fierz.py`, `chk_rank.py`, `chk_rank2.py` | the 𝒯-identity and the rank tests | `out/fierz.json` |
| `chk_stage35_deriv.py` | cross-check with the Stage 35 reader | `out/chk_stage35_deriv.json` |
| `master_integrals.py`, `nphi_sign.py` | Ch3-3 integrals, 𝒩_Φ sign | `out/master_integrals.json`, `out/nphi_sign.json` |
| `ch3_2.tex`, `ch3_3.tex`, `ch3_5.tex` | drop-in LaTeX (compiled standalone with the article preamble: 0 errors, 0 overfull) | — |

Run: `python3 run_ff.py && python3 ana_glue.py && python3 ana_tables.py && python3 ana_g2split.py`, then the others in
any order (each `run_*` before its `ana_*`). Python 3.13.2, numpy 2.2.6, sympy 1.14.0; fixed colour sample seed 36.

## Resources

One engine process at a time. Peak resident memory: `run_deriv.py` 651 MB (EMAX 4, (1,1) patterns; stopped before the
order-3 patterns), `run_ff4.py` 142 MB, all others ≤ 113 MB. Total engine time ≈ 35 min.
