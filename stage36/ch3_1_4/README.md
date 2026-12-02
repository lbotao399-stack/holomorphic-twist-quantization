# Stage 36 / Ch3-1 and Ch3-4: single-Majorana chiral-γ5 BMHV, replayed graph by graph

Audit items `[CLAUDE-AUDIT: Ch3-1]` and `[CLAUDE-AUDIT: Ch3-4]` of `CLAUDE_CALCULATION_AUDIT_AND_HELP_REQUEST.md`
(Part III.1 and III.4), on `article_current/sec3_dr_oneloop.tex` §3.4 (= GitHub 3b685d2).
Drop-in LaTeX: [`ch3_1_4.tex`](ch3_1_4.tex). No sterile partners anywhere.

## Summary of verdicts

| item | verdict |
|---|---|
| Ch3-1 (1) per-diagram weights of eq:bmhv-pure-matter-diag, eq:bmhv-mixed-matter-diag, Table tab:bmhv-general-mechanisms | **confirmed, with one systematic correction**: colour attributions, the non-covariant δ_IJ cancellations and every merge to 1 are exact. The r-dependent densities hold after the reflection (r1, r2) → (1−r1−r2, r2), i.e. x′ ↔ x″, relative to the author's own definition of R_1. |
| Ch3-1 (1) the O(ξ²) box 2r2(1−r1−r2) on ψ̂₊f̂ | **settled**: the box density carries momentum terms, eq. (B) below. With them it is integration-by-parts equal to ½(1−r1−r2) at every derivative order. Without them it is not: the earlier flag was right. |
| Ch3-1 (2) lem:bmhv-general(b) and eq:bmhv-delta-brst | **corrected**: in Definition def:bmhv-general (no hat-gluon coupling), Δ_BRST = eq:bmhv-delta-brst + an antisymmetric part. That part is non-zero also for real R and is needed: it supplies half of the ghost-triangle and box weights on ψ̂₊f̂. The claim that the class is the same with the hat-gluon coupling is **confirmed** for all 16 pairs, but the mechanism differs (finite redistributions, not "cancelling UV poles"). |
| Ch3-1 (3) higher derivatives (m1, m2) ≥ 1, all 16 pairs, complex R | **confirmed**: exact for every derivative order (symbolic generating functions, cell densities, integration by parts). Independent pattern-by-pattern Taylor check to total order 4 and an explicit (m1, m2) ≤ (2, 2) table. |
| Ch3-1 comparison with eq:all-16-general and stage26/chiral (sterile) | **agree on classes** for all 16 pairs, network by network, symbolic in (g, R, W, W̄), in both single-Majorana variants. No coefficient difference. |
| Ch3-4 adjoint control 13/12 + 1/6 = 5/4 | **confirmed graph by graph** (all 23 graphs). |
| Ch3-4 flag on prop:bmhv-matter-fullg | **both flags confirmed**: the order-g² expression has the wrong overall sign, and its relative +¼ must be −¼. The 5/4 = 1 + ¼ assembly is then the covariant completion. |
| Ch3-4 complex R at order g³ | **Closed for one multiplet and for block bases; open for mixed bases.**
- **Counterterm.** I computed the order-g³ restoring counterterm (a non-invariant λ₋λ̄V term) from the BRST defect and checked it with the regularized Ward identity.
- **Complex-basis adjoint.** Rings + bracket = 5/4 completion exactly.
- **8⊕3⊕3̄ in block basis.** Rings + bracket + the one-site antifield-EOM graph of the complex blocks closes to 5·10⁻¹⁵ modulo the invariant gaugino EOM.
- **3 and 3⊕3̄⊕1.** η^{IB}φ̄_I f̂_B does not exist.
- **Mixed bases.** Residues 0.49 and 0.56 remain after removing derivation patterns. The cause is the double-counting bookkeeping between the rings and the antifield-EOM graph.
- **Wilson-line graphs.** Not computed. |

## Answer to audit Ch3-1

### Engine and model (standalone single-Majorana scheme)

`majmodel.py` implements Definition def:bmhv-general literally on the validated Stage 25/26 BMHV ring engine
(`stage25/bmhv.py`, `stage26/fp.py`; explicit 4d spinor components, formal hat Clifford algebra reduced to its metric part):

- one Majorana field per chiral multiplet, Ψ^I = (ψ_a^I, δ^{IJ} ψ̄^ȧ_J);
- a d-dimensional kinetic term with the reference pairing δ_IJ in both the barred and the hat part;
- the chiral γ5 gauge coupling (eq:bmhv-chiral-cov), barred only;
- the scalar kinetic term covariant in d dimensions (hat gluon and seagull included);
- four-dimensional chiral-projected Yukawas, and W, W̄ with symbolic y_IJK, W̄^IJK;
- the O(ξ) variations eq:bmhv-majorana-susy with d-dimensional γ^M; ∇̂ acting on φ̄ carries V̂, ∇̂ acting on Ψ is ∂̂;
- the gauge multiplet as in §3.2.

The full propagator ⟨ΨΨ⟩ ∝ (p̸̄ + p̸̂)C carries both the chirality-flipping barred part and the chirality-preserving δ^{IJ} hat part.

Δ_SUSY and Δ_BRST are built symbolically as s_d S_d, term by term. Two variants are run:
- **A**: the author's Definition as written;
- **H**: A plus the antisymmetric hat-gluon coupling of lem:bmhv-general(b).

The colour stays symbolic: networks of structure constants, ρ(a)_IJ (t = iρ), y, W̄ and δ.
Reference pairings appear as row–row or column–column contractions. They are reduced only by the representation property,
Jacobi and W, W̄ invariance (`stage26/chiral/gcompare.reduce`), so non-covariant contractions remain visible as separate networks.

Engine conventions are C111 (∇ = ∂ + gVρ, weight e^{+S}). Every number quoted against the article is a ratio:
a graph over the kernel network it contributes to. Such ratios carry no convention dependence.

**Check 0** (`t0_free.py` → `out/t0_free.json`). With the author's d-dimensional continuation, the free matter action is
exactly invariant (sum of the 16 quadratic terms of s_d S_d = 0 to 5.6·10⁻¹⁶), so Δ_SUSY has no quadratic part. For
contrast, the barred-only continuation of `stage26/chiral/cmodel.py` leaves a quadratic breaking.

### (2) The BRST defect and the hat-gluon coupling

**Check 1** (`t1_delta_brst.py` → `out/t1_delta_brst.json`). This check uses the exact vertex function (c, Ψ, Ψ) of s_d S_d, with explicit spinor
components, the formal hat factor and numeric colour (su(3): **3**, **3**⊕**3̄** and the adjoint), at 3 random momenta.
The result is decomposed on
B_S = c^C S_C Ψ̄ γ̂^m γ5 ∂̂_m Ψ (with S = (ρ+ρᵀ)/2) and B_A = (∂̂_m c^C) Ψ̄ γ̂^m A_C Ψ (with A = (ρ−ρᵀ)/2):

| | coefficient of B_S | coefficient of B_A | barred part |
|---|---|---|---|
| variant A (Definition as written), **3** and **3**⊕**3̄** | −g | −g/2 | 10⁻¹⁶ |
| variant A, adjoint (real) | 0 | **−g/2** | 10⁻¹⁶ |
| variant H (with hat-gluon coupling), all reps | −g (0 for the adjoint) | 0 | 10⁻¹⁶ |

The residuals are ≤ 1.3·10⁻¹⁵. Analytically, δ L_hat = Ψ̄γ̂∂̂(δΨ) after one integration by parts.
- The (∂̂ω) term keeps the antisymmetric generator.
- In the ω term the antisymmetric generator is ½∂̂(Ψ̄γ̂AΨ), which cancels **one half** of the first term.
- The symmetric generator gives eq:bmhv-delta-brst exactly.

**Discrepancy 1 (lem:bmhv-general(b), eq:bmhv-delta-brst, its proof).** For Definition def:bmhv-general as written,

  Δ_BRST = (eq:bmhv-delta-brst) − s_BRST(L_hĝ)|_{V̂→∂̂c},  with L_hĝ = −(ig/4)(δ_IL t^L_J − δ_JL t^L_I) Ψ̄^I γ̂^m V̂_m Ψ^J

(this is the lin. part of the optional coupling's variation, i.e. the term ∝ (∂̂_m c^A)(δt − δtᵀ)Ψ̄γ̂^mΨ). Three statements in the text need correcting:
- the claim that Δ_BRST "vanishes identically whenever R is real" holds **only with** the hat-gluon coupling;
- the proof sentence "cancels the antisymmetric generator part by integration by parts and charge-conjugation symmetry" is incorrect, because integration by parts removes half of it;
- either eq:bmhv-delta-brst must gain this term, or the hat-gluon coupling must be part of the Definition.

This term is not harmless. In variant A it provides, on ψ̂₊^I f̂_B:
- half of the covariant ghost-triangle weight (B_S: r1/4, B_A: r1/4);
- half of the covariant O(ξ²) box weight;
- in both graphs, the pointwise cancellation of the transposed (non-covariant) contraction F_{BDx}ρ(x)_{CA} left by B_S, whose DR weights are +r1/4 and −r1/4 (`out/diagrams_A.txt`).

With B_S alone, the Δ_BRST graphs of eq:bmhv-mixed-matter-diag line 4 would give half the covariant weight plus an equal
non-covariant piece.

**lem:bmhv-general(b) class statement: confirmed.** Variant H, with the hat-gluon coupling and Δ_BRST = −gB_S, gives the
same class as variant A on all 16 pairs, exactly (table below). The mechanism stated in the proof ("paired hat-gluon
vertices whose UV poles cancel identically") is not what happens. In H, Δ_SUSY gains the variation of the hat coupling, and on
ψ̂₊f̂ the weights move between graphs:
- E∘(gg, Pg): 1 − r1 → 1 − 3r1/4;
- new Δ_SUSY∘gg triangles: r1/4;
- ghost triangle: r1/2 → r1/4.

The transposed contraction then cancels only after integration by parts on R_1, not pointwise (`out/diagrams_H.txt`).

### (1) All 16 pairs against eq:all-16-general, and per-diagram weights

**Exact comparison** (`majrun.py` jobs under `guard36.py`, `majcompare.py` → `out/majcompare_{A,H}.json`).
- **Scope.** The 306 jobs per variant cover 16 pairs × all output channels, including both ghost representatives (c and λ̄) × parts E, Δ_SUSY, Δ_BRST, each with and without the O(ξ) gauge-fixing mixing.
- **Method.** Every graph is pushed forward to the fan cells (Dirichlet), and the cell densities are compared with the kernel eq:all-16-general (C135 signs, as encoded in `stage26/chiral/gcompare.hk_networks`, W̄ sign `WB_SIGN`). The comparison is network by network, symbolic in θ1, θ2 and the momenta, pointwise or after integration by parts in θ1 − θ2.

| variant | pairs equal to eq:all-16-general (symbolic colour, every derivative order) | non-covariant networks in the summed DR result |
|---|---|---|
| A (Definition) | 16/16 | 0 |
| H (+ hat-gluon coupling) | 16/16 | 1 per ψ̂₊f̂ orientation, IBP-zero |

The six vanishing pairs vanish identically. W(φ), masses and linear terms drop out graph by graph: no y_IJK network appears in
any graph. Both variants therefore agree with the kernel and with the sterile-partner results of stage26/chiral on every
class, so **there is no coefficient difference** to report.

**Per-diagram weights** (`diagrams.py` → `out/diagrams_{A,H}.{json,txt}`). These are grouped as channel | part | vertex sequence.
Coordinates are definition-faithful: on R_1, x1 = x′ + r1(x″−x′), x2 = x′ + (r1+r2)(x″−x′), output leg at x1 first.
Weights are in units of the kernel network.

| pair, network (author's notation) | graph (author's label) | this computation | author (eq.) |
|---|---|---|---|
| φ̄ψ̂ (Konishi), δ_KL t_C^K_I t_E^L_J (non-cov.) | Δ_SUSY∘Y2, λ̄λ̄ channel (a1) | −1 | −1 ✓ |
| | Δ_BRST(B_S)∘Y2, λ̄c and cλ̄ channels (a2+a3) | +1 | +1 ✓ |
| φ̄ψ̂, t_C^K_I t_E^J_K (cov.) | Δ_BRST(B_S)∘Y2 | 1 | 1 ✓ |
| ψ̂ψ̂ (b1–b3), (t_E)^I_M W̄^{MJK} | Δ_SUSY,2(W̄)∘Y2 / Δ_BRST∘W | 1−r1−r2 / r1+r2 | r1 / 1−r1 (reflected ✓) |
| ψ̂ψ̂, W̄^{IKM}(t_E)^J_M | same | r1 / 1−r1 | 1−r1−r2 / r1+r2 (reflected ✓) |
| ψ̂ψ̂, non-cov. δ^{IL}δ_MN t W̄ | Δ_SUSY,3∘W / Δ_BRST∘W | ∓(1−r1), ∓(r1+r2) | ∓(r1+r2), ∓(1−r1) (reflected ✓) |
| φ̄f̂, (t_E)^L_I(t_B)^K_L | E∘Y1Y2 (a2) / Δ_SUSY∘Y2 (a3) | 1−r1−r2 / r1+r2 | r1 / 1−r1 (reflected ✓) |
| φ̄f̂, i(t_F)^K_I C^F_BE | E∘(gg, sg) (a1) | 1 | 1 ✓ |
| f̂f̂ → ψ̂^Kφ̄_L, (t_A)^M_K(t_B)^L_M | E∘ψgY1 / E∘φgY1 / Δ_SUSY∘ψg | 1−r1−r2 / r1 / r2 | r1 / 1−r1−r2 / r2 (reflected ✓) |
| ψ̂f̂ (g²), (t_E)^I_L(t_B)^L_K | E∘Y1Y2 / Δ_BRST cov. | 1−r1−r2 / r1+r2 | r1 / 1−r1 (reflected ✓) |
| ψ̂f̂ (g²), non-cov. | Δ_SUSY∘Pg / Δ_BRST∘Pg | +(r1+r2) / −(r1+r2) | −(1−r1) / +(1−r1) (reflected ✓) |
| ψ̂f̂ (g²), i(t_F)^I_K C^F_BE | E∘(Pg, gg) / Δ_BRST∘gh (B_S + B_A) / box (B_S + B_A) | 1−r1 / r1/4 + r1/4 / eq. (B) | r1+r2 / ½(1−r1−r2) / 2r2(1−r1−r2) (reflected ✓) |
| ψ̂f̂ (gW̄), W̄^{IKM}(t_B)^L_M | E∘W̄Y1 (c1) / Δ_SUSY,3∘W (c2) / Δ_SUSY,2∘sg (c3) | 1−r1−r2 / r2 / r1 | r1 / r2 / 1−r1−r2 (reflected ✓) |

Every row sums to 1 (covariant) or 0 (non-covariant), as stated by the author.

**Discrepancy 2 (eq:bmhv-pure-matter-diag, eq:bmhv-mixed-matter-diag, Table tab:bmhv-general-mechanisms, Figure captions).**
The polynomials as printed are the true densities under (r1, r2) → (1−r1−r2, r2), the reflection of R_1 that exchanges x′ and x″.
- **Origin of the orientation.** In this computation the corner (r1, r2) = (0, 0), where both outputs sit at x′, is the Feynman-simplex corner whose phase sends the whole output momentum through the x′ letter. The orientation of the cells is the one validated in stage26 against the gaugino-letter kernel densities, which depend on (r1, r2).
- **Effect.** Classes are unaffected, because the kernel density is constant for closed letters.
- **Fix.** Either replace r1 by 1 − r1 − r2 in these equations, or define x1 = x″ + r1(x′ − x″).

### (1) The O(ξ²) box 2r2(1−r1−r2): settled

`t4_box_ibp.py` → `out/t4_box_ibp.json`. The sum of the four Δ_BRST × S_{λc′} box graphs (B_S and B_A, both orientations) on the network
i(t_F)^I_K C^F_BE gives the following. Here ψ̂^K is at x1 with momentum p_K, the ghost is at x2 with momentum p_E, and δ = θ1 − θ2 (definition-faithful coordinates):

  (B)  W_box = 2 r1 r2 − (i/2) r1 r2 [ r1 δ·p_K − (1 − r1 − r2) δ·p_E ]

In the author's coordinates this reads 2r2(1−r1−r2) − (i/2) r2(1−r1−r2)[(1−r1−r2) δ·p_K − r1 δ·p_E]. The momentum part depends only on θ1 − θ2.
- **With the momentum terms**, W_box ≡ ½r1 (author: ½(1−r1−r2)) after integration by parts on the cell, edges and corners, for every derivative pattern (exact).
- **The momentum-free part 2r1r2 alone is not equivalent.** It differs from ½r1 by ½r1(4r2 − 1), which has zero integral on R_1 but non-zero first moments.

So the sentence after eq:bmhv-mixed-matter-diag ("differs … by a boundary-vanishing divergence on R_1") is true only for the full density (B). The text should display the momentum part. The same holds in variant H (only the B_S boxes).

### (3) Higher derivatives (m1, m2) ≥ 1

- **Exact.** All comparisons above are symbolic in the derivative generators e^{θ1·∇}, e^{θ2·∇}, i.e. for every (m1, m2) at once.
- **Independent second method** (`t5_taylor.py` → `out/t5_taylor_{A,H}_N4.json`). Dense Taylor arrays, at random complex holomorphic momenta (seeds 1, 2), for every pattern of total order ≤ 4 on all 16 pairs: equal, with max |DR − HK| ≤ 1.9·10⁻¹⁵ (A and H).
- **Explicit (m1, m2) ≤ (2, 2) coefficients.** They are tabulated for φ̄ψ̂ (72 entries) and ψ̂f̂ (144 entries), DR equal to the kernel.
- **Gamma traces.** These are the hat-Clifford metric reductions of the engine (normalized-trace matching, cycles across chains).

## Answer to audit Ch3-4

Order g³ is done with the Taylor-mode engine at zero external momentum (`g3run.py`, `g3analyze.py`, `g3kappa.py`, `g3basis.py`, `g3class.py`). The operators are the coincident products O1 = φ̄_A f̂_B and O2 = φ̄_A ψ̂^B with open colour. The graph set:
- the full vertex set, with the 4-gluon vertex of stage35/mext.py and the scalar seagull;
- Δ_SUSY cubic and quartic (55 quartic terms, built as s_lin of the quartic action plus s_nl of the cubic action);
- Δ_BRST, which is exactly cubic in A;
- the O(ξ) mixing.

### (1) Adjoint control: 13/12 + 1/6 = 5/4, graph by graph (`out/g3kappa_A.json`)

For κ^{AB} φ̄_A f̂_B, the λ̄ channel (φ̄, λ̄, V) is given in units of the completion of (∂φ̄)λ̄:

| author's group | graphs (both orientations) | value |
|---|---|---|
| (a1) Yukawa boxes | E∘(Y1, Pg, Y2); E∘(gg, Y1, Y2); E∘(sg, Y2, Y1) | 1/6, 1/12, 1/12 ✓ |
| (a2) seagull | E∘(gg, sea) | 3/8 ✓ |
| (a3) boxes | E∘(gg, 3g, sg); E∘(gg, gg, sg) | −1/8, −1/8 ✓ |
| (a4) V̂-gg | E∘(gg, gg) | 1/4 ✓ |
| (b1) V̂-3g | E∘(gg, 3g) | 3/8 ✓ |
| (b2) Δ_SUSY,3 boxes | Δ∘(Pg, Y2); Δ∘(3g, Y2); Δ∘(Y2, sg) | 1/12, −1/12, −1/12 ✓ |
| (b3) Δ_SUSY,3 triangle | Δ∘Y2 | 1/4 ✓ |
| total | | **5/4** (residual 7·10⁻¹⁵) ✓ |

No Δ_BRST, quartic-Δ or mixing graph contributes to this channel. Order g² has no c-channel or mixing contribution either.

### (2) The flags on prop:bmhv-matter-fullg

- `t3_kernel_fhat_phib.py`: kernel eq:all-16-general in manuscript conventions, su(2) and su(3).
- `g3kappa.py`: DR off-shell output.

Contracted with κ at coincident points, the two (φ̄, f̂) entries of the kernel give +4C₂ (∂_{+ȧ}c)(∂_+^ȧφ̄) and
−4C₂ (∂_{+ȧ}φ̄)(∂_+^ȧ c). These add, since X_ȧY^ȧ = −X^ȧY_ȧ. With the area ½ of R_1 and ∂c ↦ −2λ̄:

  s_1(κ^{AB} φ̄_A f̂_B) = **−** (g²C₂/4π²) (∂_+^ȧ φ̄^C) λ̄_ȧ^C  (mod im s_0).

The DR off-shell output (κ-contracted, coefficient of δ_CD) is 12 ε(p_φ̄, λ̄) − 3 ε(p_λ̄, λ̄). This is the representative
−(g²C₂/4π²)[(∂_+^ȧφ̄)λ̄_ȧ **− ¼** φ̄ ∂_+^ȧλ̄_ȧ], whose second term is an EOM term invisible on the BPS shell. Its order-g³ completion has weight **+¼**
relative to the first, because C^C_{EF}V^E φ̄^F λ̄^C = −φ̄^C C^C_{EF}V^E λ̄^F (conn′/conn = +0.25 exactly in `g3kappa_A.json`).
The g³ total is exactly 1 + ¼ = 5/4 of the first completion.

**Discrepancy 3 (prop:bmhv-matter-fullg(1), eq:bmhv-matter-fullg-op).**
- (i) The overall sign of the order-g² expression must be "−" relative to eq:all-16-general as printed.
- (ii) The relative coefficient of φ̄ ∂_+^ȧ λ̄_ȧ must be −¼, equivalently +¼ φ̄ ∂_{+ȧ}λ̄^ȧ. With +¼ the completion would be 1 − ¼ = 3/4, not the 5/4 that the graphs give.
- (iii) The ¼ term is a gaugino-EOM term. eq:bmhv-matter-fullg-op should therefore read −(g²C₂/4π²)κ_CD[(∇φ̄)^C λ̄^D − ¼ φ̄^C (∇λ̄)^D] with the same index placement, or drop the ¼ term mod EOM.

Minor: the η-invariance condition stated in prop:bmhv-matter-fullg(1) has the sign of its C-term reversed. For η = κ with
(t_A)^B_C = −iC^C_{AB}, invariance reads (t_A)^J_D + i C^J_{DA} = 0, not (t_A)^J_D + i C^D_{JA}.

### (3) Complex representations at order g³

An invariant η^{IB} pairing R* with the adjoint exists only if R ⊃ adj. We therefore test two cases: (a) the adjoint written in a random unitary basis, ρ′ = UρU†, where ρ′ᵀ ≠ −ρ′, so the reference pairing δ_IJ is not invariant; (b) su(3) **3** and **3**⊕**3̄**⊕**1** with open indices.

The symbolic networks of the open-index run evaluated at ρ′ are exactly the single-Majorana scheme with δ_IJ in that basis.

- **λ̄ channel only** (`g3basis.py` → `out/g3basis_A.json`, η′-contracted gauge-invariant operator).
  - 19 of the 23 graphs keep exactly the weights of (1), rescaled by 4/5 to the full completion.
  - The four graphs with the chiral Ψ–gluon vertex inside the matter loop, E∘(Y1, Pg, Y2), E∘(Y2, Pg, Y1), Δ∘(Pg, Y2) and Δ∘(Y2, Pg), acquire non-covariant δ_IJ pieces (max 0.26, 0.26, 0.51, 0.51), which do not cancel among the O(ξ) λ̄-channel graphs (total 1.54).
  - The λ̄-channel total is then 0.76 of the completion, with residual 1.38.
  - The same four graphs are the only non-covariant ones for **3** and **3**⊕**3̄**⊕**1** (open indices, non-covariant total 0.54).
- **Class level** (`g3class.py` → `out/g3class_A.json`). This sums the λ̄ and ghost representatives: λ̄ ↦ ½∇c in engine conventions, so s_0(N φ̄V₊V₊) pieces drop out.
  - The ghost channel (φ̄, c, V) is **empty** at order g³ for E, Δ_SUSY (cubic and quartic) and Δ_BRST, each with and without the mixing vertex (`g3_A_O1_3_c*.pkl`: 0 graphs, 2207 + 8546 sequences).
  - The O(ξ²) λ̄ channel is empty (8546 sequences).
  - The order-g² output carries no non-covariant network.
  - So the non-covariant part of the order-g³ class is that of the four graphs above. In ghost language its max is 0.27 for **3** and **3**⊕**3̄**⊕**1**, 0.46 for the adjoint in the complex basis, and 0 (numerically covariant) for the adjoint in its real basis.
  - Variant H gives identical numbers (`g3kappa_H.json`, `g3basis_H.json`): the hat-gluon coupling does not enter these graphs.

**Mechanism.** The four graphs carry two matter-fermion propagators around the barred chiral vertex. In the two E graphs no Δ is inserted, so the δ^{IJ} pairing comes from the chirality-preserving hat part of the Majorana propagator, which turns the coupling P_R(−δ t_Aᵀ δ) into a δ-transposed contraction. At order g² the analogous pieces are cancelled by Δ_BRST graphs, Konishi (a2)/(a3) being an example. At order g³ a Δ_BRST graph would need its ghost leg external, i.e. the ghost channel, and that channel is empty.

### (4) Closing discrepancy 4: the finite symmetry-restoring counterterm at order g³

Files: `fincount.py` → `out/fincount_A.json`; `g3fin.py` → `out/g3fin_A.json`; `g3eom.py`, `g3fin_decomp.py`. Every run stayed below 0.11 GB.

**Where the bracket can act.** {δS_fin, η^{IB}φ̄_I f̂_B} reaches the order-g³ channel (φ̄, λ̄, V_+) at zero momentum by power counting (dimension ≤ 4, ghost number 0), and only in two ways:
- through the antifield of λ₋ in f̂ (engine: f̂ = f₊₊ + KS λ^{‡}_{L−}, the same normalization as E_f), which picks up the λ₋λ̄V part of δS_fin;
- through the nonlinear term g[V₊, ·] of f₊₊, which picks up a V^‡ξλ̄ correction of Q V.

The first is fixed by BRST restoration of the gaugino sector in the matter loops. The matter loops integrate out matter in a gaugino and gluon background, so they form a gauge-invariant subset.

1. **Pole check.** The pole parts satisfy the Ward identity Γ₃(λλ̄V) = covariant completion of Γ₂(λλ̄) with ratio 1.000000 for all nine representations.
2. **Defect.** The order-g³ BRST defect D = [Δ_BRST·Γ]_{(c,λ,λ̄)} was computed from the insertions of B_S and B_A with the two Yukawas.
   - The ring routes no momentum through the inserted vertex, so D depends on the gaugino momenta p₀ and p₁ with p_c = −(p₀+p₁).
   - The result is D = D₀p₀ + D₁p₁ with **D₀ = D₁ exactly** for every representation. So D = −D₀p_c is a pure λλ̄∂c structure.
3. **Counterterm.** The restoring counterterm is therefore a non-invariant λλ̄V term with amplitude G = −iD₀ (from s V_μ = i p_{c,μ} c). It vanishes for real representations in a real basis (adjoint; 8⊕(3⊕3̄) in its real basis). Its size (max |G|) is 1.41 for **3**, 2.83 for **3**⊕**3̄**⊕**1**, 5.95 for the complex-basis adjoint, 1.41 for 8⊕3 and 2.83 for 8⊕3⊕3̄.
4. **Check by the regularized Ward identity (two ways).** D(P) − D(δ) = s_BRST(Γ₃(P) − Γ₃(δ)), comparing a non-invariant pairing P with the invariant one, holds with ratio 1.000000 and residual 6·10⁻¹⁵. This was tested on the complex-basis adjoint against the real basis, and on mixed-basis 8⊕3 against block 8⊕3.
   - The pairing-dependent part of the bulk λλ̄V vertex comes from double-hat matter propagators. It is exactly what the counterterm removes.
   - The local evanescent part of Γ₃ is not by itself a breaking: it is 3× the gaugino-gluon vertex for the real adjoint, where D = 0.
5. **Bracket added to the order-g³ λ̄-channel output** of η^{IB}φ̄_I f̂_B, compared with the covariant completion of the off-shell order-g² output:

| R (η invariant) | graphs alone: residual | graphs + bracket: ratio | graphs + bracket: residual |
|---|---|---|---|
| adjoint, real basis | 7·10⁻¹⁵ | 1.000000 | 7·10⁻¹⁵ |
| **adjoint, complex basis** (ρ′ = UρU†, ρ′ᵀ ≠ −ρ′) | 1.38 (0.46 in ghost language) | **1.000000** | **8·10⁻¹⁵** |
| 8⊕(3⊕3̄), real basis | 7·10⁻¹⁵ | 1.000000 | 7·10⁻¹⁵ |
| 8⊕3, block basis (anomalous) | 7·10⁻¹⁵ | 1.0417 | 0.88 |
| 8⊕3⊕3̄, block basis | 7·10⁻¹⁵ | 1.0833 | 1.77 |
| 8⊕3, mixed basis | 1.21 | 1.0384 | 0.64 |
| 8⊕3⊕3̄, mixed basis | 0.99 | 1.0739 | 0.62 |
| **3**, **3**⊕**3̄**⊕**1** | no invariant η^{IB}: R contains no adjoint | — | — |

**Result.**
- **Discrepancy 4 is closed for the complex-basis adjoint.** Here every matter loop sees the same non-invariant pairing. The bracket cancels the 0.46 (ghost language) / 3.77 (absolute) non-covariant remainder of the four Pg graphs to machine precision, and the class becomes exactly the covariant completion with the 5/4 = 1 + ¼ assembly of (1)–(2). The author's statement in prop:bmhv-matter-fullg(2) holds there, provided δS_fin^{(1)} is included as the proposition assumes, and not graph by graph.
- **The coordinator's cases 3 and 3⊕3̄⊕1 cannot be done as asked.** η^{IB}φ̄_I f̂_B requires an invariant pairing of R* with the adjoint, which these representations do not have. Their counterterm amplitudes are recorded in `g3fin_A.json`.

**Test of the antifield reading** (`g3antifield.py` → `out/g3antifield_A.json`; peak 0.11 GB).

I computed the term in which the antifield of λ₋ in f̂ (engine KS λ^{‡}_{L−}; C135 2iλ^{‡−}) is contracted with the one-loop effective action:
- **Graph.** It is one-site: φ̄ × KS × ∂Γ₁/∂λ₋. The λλ̄V matter-loop function covers all blocks, takes the finite part −2R₁, and has its λ₋ leg amputated. The outputs are (λ̄, V₊) at order g³.
- **Δ_BRST.** Δ_BRST contains no λ, so it enters this term only through the counterterm, which it fixes.

Three bookkeepings, each compared with the covariant completion. "Remainder" is the largest deviation. "Mod EOM" is the deviation left after removing the invariant gaugino-EOM structure η_{CX}F_{XED}, which vanishes on the BPS shell up to matter terms:

| R | (I) rings + bracket: remainder / mod EOM | (II) + antifield EOM, all blocks: remainder / mod EOM | (III) + antifield EOM, complex blocks only: remainder / mod EOM |
|---|---|---|---|
| adjoint, real basis | 7·10⁻¹⁵ / 4·10⁻¹⁵ | 4.24 / 4·10⁻¹⁵ | — |
| **adjoint, complex basis** | **7·10⁻¹⁵ / 7·10⁻¹⁵** | 1.54 / 1.38 | — |
| 8⊕(3⊕3̄), real basis | 7·10⁻¹⁵ / 4·10⁻¹⁵ | 5.66 / 7·10⁻¹⁵ | — |
| **8⊕3⊕3̄, block basis** | 2.83 / 1.77 | 5.66 / **7·10⁻¹⁵** | 1.41 / **5·10⁻¹⁵** |
| 8⊕3, block basis (anomalous) | 1.41 / 0.88 | 4.95 / 0.41 | 0.71 / 0.41 |
| 8⊕3, mixed basis (anomalous) | 0.84 / 0.64 | 1.26 / 1.21 | — |
| 8⊕3⊕3̄, mixed basis | 1.12 / 0.62 | 1.43 / 0.99 | — |

**What the numbers show (exact identities).** Below, ΔT(X) is the pairing-dependent part of the antifield-EOM term from matter X.
1. The bracket of the restoring counterterm equals −ΔT for all the matter. This is the regularized Ward identity on scheme differences, at ratio 1.000000.
2. The non-covariant remainder of the ring graphs equals +ΔT for the matter that the ring through φ̄ can reach.
   - For the adjoint in a complex basis this is all the matter, which is why (I) closes exactly.
   - In block bases the ring stays in the real adjoint block, so the ring remainder is 0.
3. Hence the complex blocks' own ΔT is needed exactly once:
   - it is supplied by the rings when φ̄ shares the multiplet (I);
   - it must be added as the one-site antifield-EOM graph when it does not (III).
   With that bookkeeping the anomaly-free 8⊕3⊕3̄ in block basis closes to 5·10⁻¹⁵ modulo the invariant gaugino EOM. The anomalous 8⊕3 keeps 0.41, as expected, because a lone **3** carries the gauge anomaly and the bulk master equation cannot be restored there.
4. **Mixed bases.** Here the δ_IJ pairing joins the adjoint block to the complex blocks, so the ring reaches the complex blocks partially. Neither (I) nor (II) closes. The leftover decomposes as follows:
   - s₀-exact part: zero. In ghost language s₀(Nφ̄V₊V₊) drops out, and the ghost channel of the graphs is empty.
   - Derivation part, fitted with arbitrary matrices over the patterns (i) φ̄N[V₊, λ̄] (gaugino EOM) and (iii) φ̄ηg[V₊, N_Qλ̄] (Q V correction): the largest deviation drops from 1.12 to 0.49 for 8⊕3⊕3̄ mixed, and from 0.84 to 0.56 for 8⊕3 mixed.
   - Genuinely non-covariant remainder: 0.49 (8⊕3⊕3̄ mixed), 0.56 (8⊕3 mixed, anomalous).

**What remains open.** A definition of s₁ that contains the one-loop gaugino EOM carried by the antifield in f̂ without counting it twice. The ring graphs with the hat EOM E_f already contain the pairing-dependent EOM contribution of the matter they reach. The two-letter ring formalism does not say which part of the one-site antifield-EOM graph to add when the reference pairing joins the adjoint block to complex blocks (mixed bases). For a single multiplet (I) is complete, and for block bases (III) is complete. For mixed bases neither bookkeeping closes. Their residues, 0.49 and 0.56 after removing derivation patterns, are the open quantity.

**Discrepancy 4 for the text (prop:bmhv-matter-fullg(2) and its proof).** The order-g³ non-covariant δ_IJ contractions do **not** cancel among the Δ_SUSY, Δ_BRST and {S_d, O}_d graphs. They cancel only after the bracket with the finite counterterm δS_fin^{(1)} (non-invariant λ₋λ̄V term, fixed by the BRST defect above) is added. That counterterm should be displayed, and the complex-block case stated with its one-site bookkeeping.

**φ̄_I(U_pt ψ̂₊)^I (Wilson-line graphs).** Not computed in this round (open). At coincident points the Konishi operator has no order-g³ (λ̄, λ̄, V) output: g3run gives 0 graphs, by dimension. The
Wilson-line content of φ̄(x′)U(x′,x″)ψ̂(x″) is its derivative tower. Order g² is verified to all derivative orders in Ch3-1. The order-g³
Duhamel/Wilson-line graphs with derivative letters were **not** computed (open).

## Files

| file | role |
|---|---|
| `majmodel.py` | the single-Majorana scheme (variants A, H); Δ_SUSY, Δ_BRST; B_S, B_A basis; tagged insertion vertices |
| `majrun.py` | one engine job, results kept per vertex sequence (diagram); chunking and merge for memory |
| `guard36.py` | sequential memory-guarded runner (cap 1.5 GB, waits below 25 % free memory) |
| `jobs_A.txt`, `jobs_H_chunk.txt`, `jobs_g3_A.txt`, `jobs_g3c.txt`, `jobs_g3_H.txt` | job lists; `guard_*.log` with peak memory per job |
| `t0_free.py`, `t1_delta_brst.py` | free-action invariance; exact Δ_BRST vertex function |
| `majcompare.py` | exact all-order comparison with eq:all-16-general, non-covariance classification (index positions) |
| `diagrams.py` | per-diagram densities on R_1 |
| `t2_coincident.py` | coincident order-g² class of κφ̄f̂ from the DR cell densities and from the kernel (both 6 = 2C₂ for su(3), engine units) |
| `t3_kernel_fhat_phib.py` | coincident kernel on κφ̄f̂ in manuscript conventions |
| `t4_box_ibp.py` | the O(ξ²) box density and its integration by parts |
| `t5_taylor.py` | pattern-by-pattern Taylor comparison, explicit (m1,m2) ≤ (2,2) table |
| `g3run.py`, `g3analyze.py`, `g3kappa.py`, `g3basis.py`, `g3class.py` | order g² (off shell) and g³; completion tests |
| `fincount.py`, `g3fin.py`, `g3eom.py`, `g3fin_decomp.py`, `g3antifield.py` | gaugino-sector BRST defect, restoring counterterm, regularized-Ward-identity check, bracket and closure test, span tests |
| `out/*.json`, `out/*.txt` | results (the `out/*.pkl` engine outputs (about 0.6 GB, gitignored) are regenerable) |
| `ch3_1_4.tex` | LaTeX fragment for §3.4 |

Rerun (each step under one process, ≤ 1.5 GB):
```
python3 t0_free.py; python3 t1_delta_brst.py
python3 guard36.py jobs_A.txt guard_A.log; python3 guard36.py jobs_H_chunk.txt guard_H.log
python3 majrun.py merge A f f L.V DS 4; python3 majrun.py merge H f f L.V DS 4
python3 majcompare.py A; python3 majcompare.py H; python3 diagrams.py A; python3 diagrams.py H
python3 t3_kernel_fhat_phib.py; python3 t4_box_ibp.py; python3 t5_taylor.py A 4; python3 t5_taylor.py H 4
python3 guard36.py jobs_g3_A.txt guard_g3.log --script g3run.py; python3 guard36.py jobs_g3c.txt guard_g3c.log --script g3run.py
python3 guard36.py jobs_g3_H.txt guard_g3H.log --script g3run.py; python3 t2_coincident.py A
python3 fincount.py A; python3 g3fin.py A; python3 g3eom.py A; python3 g3fin_decomp.py A; python3 g3antifield.py A
python3 g3analyze.py A O1; python3 g3kappa.py A; python3 g3basis.py A; python3 g3class.py A; python3 g3kappa.py H; python3 g3basis.py H
```
Versions: Python 3.13.2, numpy 2.2.6, sympy 1.14.0. Seeds: 5 (t1), 1 and 2 (Taylor), 3 (majcompare numeric), 11 (random basis).

**Memory:** the peak was 1.49 GB in the chunked job f f L.V DS (one chunk of four; the unchunked job was capped at 1.51 GB and rerun
in 4 chunks). Every other job stayed ≤ 0.66 GB, and the order-g³ runs ≤ 0.1 GB. One heavy process ran at a time.
