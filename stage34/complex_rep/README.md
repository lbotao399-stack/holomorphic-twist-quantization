# Stage 34 / complex_rep — gap 2 (complex representations) and gap 4 with W ≠ 0

Brief: `stage34/brief.md`. Items handled here: **gap 2** (direct standard-gauge heat-kernel runs for complex
representations with nonzero W̄) and the **W ≠ 0 part of gap 4** (one-loop operator counterterms of two-letter
operators). Everything is Costello's heat-kernel BV (regulator ε, scale L, P(ε,L), cut K̃_ε), standard gauge
Q_std = G0 and split gauge Q_split = GS, exact arithmetic over Q(i, √2) with log 2, log(3/2) kept as symbols.
Units: every number is a coefficient of 1/(16π²). The covariant-gauge (σ) family is handled in `../gauge_family`.

## 0. Conventions: C111 (engines) → C135 (author's live text)

The engines compute in C111 (s c = −(g/2)Ccc, δφ = +igc t φ). All final formulas are stated in **C135** (live
`~/.gemini/antigravity/scratch/holomorphic-twist-article/sec3_action_gauges.tex`: ∇_μ = ∂_μ − igV_μ, δV = −∇c,
δφ = −igc^A t_A φ, s c = +(g/2)C c c). With the same letters and the same tensors t, C, κ, W̄, W:

> **C135 formula = C111 formula with g ↦ −g.** g-even terms (every g² and y ȳ term, λ̄ = −½∂_+c) are unchanged;
> g-odd terms (the g W̄ entries of the kernel, the O(g) 2→1 logs, the O(g y) chain-level terms) flip sign.

Checked: the C111 form of eq:all-16-general in `article_rewrite/ch03_dr.tex` becomes, entry by entry under g ↦ −g, the
C135 form of the live `sec3_dr_oneloop.tex` (its g W̄ entries read +4√2 g W̄^{IKM}(t_B)^L_M, −4√2 g (t_A)^K_M W̄^{MJL},
−2ig (t_E)^I_M W̄^{MJK}, −2ig W̄^{IKM}(t_E)^J_M); the live eq:bv-completed-q-action is the C111 one under g ↦ −g
(s_0ψ̂ = −igctψ̂ − i√2∂W̄, s_0 f̂ = +gCcf̂ − 2√2gκφ̄tψ̂). No σ^{μν} is used anywhere (S_L/S_R only, in the tex).

## Summary
* **Gap 2 closed for vector-like complex matter.** A direct heat-kernel computation (Q_std and Q_split, exact) for
  u(2) with R = 2 ⊕ 2̄ ⊕ 1, W = y S Q̃·Q + (y/3)S³, W̄ likewise, on all 16 ordered letter pairs and every allowed
  colour component, plus su(3) with 3 ⊕ 3̄ ⊕ 1 on (φ̄, ψ̂_+) and (ψ̂_+, ψ̂_+), the gaugino family (λ̄, f̂) and
  derivative patterns, reproduces eq:all-16-general **entry by entry, including every g W̄ entry and sign**. No
  mismatch. Classes are W-free; the chain-level W-dependence is an explicit Q_lin-exact log(3/2) term in Q_std only.
* **Gap 4 with W ≠ 0.** Bulk log = exact field redefinition; operator logs satisfy the three-counterterm relation on
  every component (with the 2→1 variation term); the Yukawa anomalous dimensions have the superspace structure,
  γ(φ̄_Iψ̂^I family) = (W̄W)_I J_I + 2Σ|W_IKL|² J_K, γ_Konishi = 6 Σ γ_I J_I, chiral composites γ_I + γ_J; via
  N=4 this gives γ_K = 3g²N/4π² (Eden–Jarczak–Sokatchev–Stanev), and no g² part for Konishi (Anselmi–Grisaru–Johansen).
  Every log is a field redefinition, an s_0-exact term or a derivation; d_1 (indeed s_1 on two legs) is unaffected.
* Peak memory 445 MB (one process at a time).

## 1. The theory and how the engine computes it (gap 2)

**Theory.** g = u(N) (complexified gl(N)), R = **N** ⊕ **N̄** ⊕ **1** (one flavour Q, Q̃ and a singlet S),
W = y S Q̃·Q + (y/3) S³, W̄ = ȳ S̄ Q̃̄·Q̄ + (ȳ/3) S̄³ (cubic; mass/linear terms: §2.6). N and N̄ are complex irreps; the
cubic anomaly cancels between them and tr_R t_A = 0 (no tadpole, no FI term). N = 2 on all pairs and all colour
components; **su(3) with 3 ⊕ 3̄ ⊕ 1** on the matter pairs (internal gauge line projected onto su(3), see §2.2).
In the article's normalization y = −y_eng and ȳ = ȳ_eng (engine couplings y_eng, ȳ_eng of W_eng = (y_eng/3)tr φ³); on the
physical slice ȳ = y^* this means |y|² = −y_eng ȳ_eng, the variable used in the tables (y ȳ written there is y_eng ȳ_eng).

**Embedding (`cr_engine.py`).** The Stage 23/24/31 engine realizes colour by gl(N_T) double lines with one adjoint chiral
multiplet and W = (y/3)tr φ³. With N_T = N + 1 the vector multiplet is kept on the block (i,j), i,j < N, and the chiral
multiplet on the complementary entries: φ = [[0, Q],[Q̃, S]], (1/3)tr φ³ = S Q̃·Q + S³/3. Every u(N) generator preserves
the blocks ([V,φ] = VQ on Q, −Q̃V on Q̃, 0 on S), so the restricted action **is** the general N=1 action of (u(N), R, W, W̄)
with the article's normalizations, gauge fermion and twist. The filter acts in `field()`, so vertices, quartic vertices,
letters and propagators see only allowed fields.

**CME of the restricted action (`cme_checks.py`, `cme_w_check.py`).** M S_3 = 0 for all 62 (colour triple, sector)
vertices (pure gauge 12, gauge–matter 24, W 13, W̄ 13); M S_4 + ½{S_3,S_3} = 0 with all three channels on gauge,
gauge–matter and Yukawa external colourings (288, 288, 40, 40 terms cancel; the opposite bracket sign leaves all of them);
on the leg set (Q, S, Q̃, gauge) the brackets {S_3^W, S_3^gauge–matter} are nonzero in the s and u channels (9 + 9 terms, W̄: 22 + 22)
and cancel in the sum: the restricted W, W̄ are gauge invariant (`out/cme_w_check.json`).

**Tree-level dictionary (`tree_dict.py`, `art.py`).** Basis T_A = E_ij (i,j<N) of g, e_I = E_ij (other entries) of R:
κ_AB = −tr(T_A T_B), [T_B,T_C] = −C^A_BC T_A, [T_A, e_J] = i (t_A)^I_J e_I; letters c^A = −c_eng^A,
φ̄_I = κ_IJ φ̄^J_eng (= −φ̄_eng at the transposed colour: the conjugate of φ^I), ψ̂_+^I = Ψ^I_eng (engine `be`),
**f̂^A = −2i f_eng^A** (engine `b`), λ̄_ȧ^A = λ̄^A_eng (engine `bar_lambda_dot±`),
**W̄^{IJK} = +ȳ (tr(E_{rI}E_{rJ}E_{rK}) + tr(E_{rI}E_{rK}E_{rJ}))**, r = transposed colour. The two normalizations
(f̂ and W̄) were solved from the engine's tree-level s_0 and then the engine's s_0 on **every letter and every colour
component** equals eq:bv-completed-q-action term by term (`out/tree_dict_NG2_NT3.json`). The W̄ sign is the known
pitfall (stage26: manuscript W̄ = −engine Ȳ): as functionals, W̄_article = −(ȳ/3)tr φ̄_eng³. The same follows from
the live L-pot (−F^I∂_IW − F̄_I∂^IW̄) against the engine F-terms, which also fixes
W_{IJK} = −y (tr(E_I E_J E_K) + tr(E_I E_K E_J)). Hence (W̄W)^I_J := W̄^{IKL}W_{JKL} = −yȳ × (non-negative integers);
the physical slice W̄ = W^† is ȳ_eng = −conj(y_eng), on which −yȳ = |y|². For N = 2: C_2(**2**) = C_2(**2̄**) = 2,
C_2(**1**) = 0, tr_R(t_A t_B) = 2κ_AB in this κ; (W̄W)^Q_Q = (W̄W)^Q̃_Q̃ = −2yȳ, (W̄W)^S_S = −(2N+4)yȳ = −8yȳ.

**Graphs (`cr_kernels.py`).** Single attachment X^{cX}(k1)Y^{cY}(−k3) with open colours (output of X's side at p1, the
point x1 of eq:segment-points); every field on every line: gluon exchange, D-term contact, gaugino Yukawas, W and W̄
Yukawas, ghost/BRST vertices, V–D mixing of G0; triangle with K̃_ε on each of the three lines (G0 and GS), quartic
bubbles, 2→1 bubbles (cut, G0/GS) and the unmarked triangle/bubbles (G0) for the counterterms; internal colour and all
output colours summed/enumerated. Sign and weight conventions of stage33/oneloop_product/kernels.py and
stage31/oneloop/step13_operator.py.

**Comparison (`compare.py`).** Engine class = π⊗π of the two legs on holomorphic momenta; prediction = the printed
kernel eq:all-16-general (C111 form of article_rewrite/ch03_dr.tex) through the dictionary, with
(1/32π²)∫_{R_1}, ∂_{+ȧ}A ∂_+^ȧB = ∂_1A∂_2B − ∂_2A∂_1B, ∂ → i p, input derivatives ∂' → (1−r1)ip1 + (1−r1−r2)ip2,
∂'' → r1 ip1 + (r1+r2) ip2, gaugino inputs λ̄_ȧ = −½∂_{+ȧ}c.

## 2. Results, gap 2: s_1 for complex representations, entry by entry

### 2.1 Per-pair comparison (u(2), R = 2 ⊕ 2̄ ⊕ 1, W, W̄ ≠ 0), `compare.py` → `out/compare_*.json`, table `out/summary.md`

Every allowed colour component (cX, cY) of the single attachment; for (f̂, f̂) one per orbit of the relabelling 0↔1.
"agree" = the class equals the printed eq:all-16-general (C111 form; = live C135 form under g ↦ −g) on **every output
colour pair**; "≠0" = components with a nonzero predicted class.

| pair (X, Y) | comp. | ≠0 | agree Q_std | agree Q_split | class Q_std = Q_split | class log(3/2)-free, no 1/ε | quartic & 2→1 cut bubbles 0 | y in class |
|---|---|---|---|---|---|---|---|---|
| (φ̄, ψ̂_+) | 25 | 8 | 25 | 25 | 25 | 25 | 25 | 0 |
| (ψ̂_+, φ̄) | 25 | 8 | 25 | 25 | 25 | 25 | 25 | 0 |
| (ψ̂_+, ψ̂_+) [g W̄] | 25 | 16 | 25 | 25 | 25 | 25 | 25 | 0 |
| (φ̄, φ̄) [zero] | 25 | 0 | 25 | 25 | 25 | 25 | 25 | 0 |
| (φ̄, f̂) | 20 | 16 | 20 | 20 | 20 | 20 | 20 | 0 |
| (f̂, φ̄) | 20 | 16 | 20 | 20 | 20 | 20 | 20 | 0 |
| (ψ̂_+, f̂) [g², g W̄] | 20 | 20 | 20 | 20 | 20 | 20 | 20 | 0 |
| (f̂, ψ̂_+) [g², g W̄] | 20 | 20 | 20 | 20 | 20 | 20 | 20 | 0 |
| (c, f̂) | 16 | 16 | 16 | 16 | 16 | 16 | 16 | 0 |
| (f̂, c) | 16 | 16 | 16 | 16 | 16 | 16 | 16 | 0 |
| (f̂, f̂) [gauge + matter loops] | 8 | 8 | 8 | 8 | 8 | 8 | 8 | 0 |
| (c, c), (c, φ̄), (φ̄, c), (c, ψ̂_+), (ψ̂_+, c) [zero] | 16+20+20+20+20 | 0 | all | all | all | all | all | 0 |

No fitted constant enters: the two normalizations (f̂ = −2i f_eng, sign of W̄) are fixed at tree level (§1). The (f̂, f̂)
check includes the matter-loop entries ±8√2 i g² (t_A t_B)(ψ̂ φ̄); (φ̄, f̂), (f̂, φ̄) include the mixed 4i g² t C entries;
(ψ̂, f̂), (f̂, ψ̂), (ψ̂, ψ̂) include the g W̄ entries with the tree-fixed W̄. In C135 the g W̄ entries read
(ψ̂^I, f̂_B): +4√2 g W̄^{IKM}(t_B)^L_M ∂φ̄_K ∂φ̄_L; (f̂_A, ψ̂^J): −4√2 g (t_A)^K_M W̄^{MJL} ∂φ̄_K ∂φ̄_L;
(ψ̂^I, ψ̂^J): −2ig[(t_E)^I_M W̄^{MJK} ∂c^E ∂φ̄_K + W̄^{IKM}(t_E)^J_M ∂φ̄_K ∂c^E] — exactly the live text.

### 2.2 SU(3) with 3 ⊕ 3̄ ⊕ 1 (`cr_kernels.py 3 4 ... --su`)
Engine on gl(4) with N = 3 (Q_i = (i,3), Q̃_i = (3,i), S = (3,3)); the internal gauge line of the triangle is projected
onto su(3) (a line on a diagonal colour (i,i) also joins (j,j) with weight −1/3, the trace part of the u(3) propagator);
gauge outputs are projected onto traceless components on both sides (`compare.su_project`). The tree-level dictionary
holds on u(3) with the same f̂ and W̄ normalizations (`out/tree_dict_NG3_NT4.json`).

| pair | comp. | ≠0 | agree Q_std | agree Q_split | class Q_std = Q_split | log(3/2)-free, no 1/ε | y in class |
|---|---|---|---|---|---|---|---|
| (φ̄, ψ̂_+), su(3) | 49 | 18 | 49 | 49 | 49 | 49 | 0 |
| (ψ̂_+, ψ̂_+) [g W̄], su(3) | 49 | 30 | 49 | 49 | 49 | 49 | 0 |
| (φ̄, ψ̂_+), su(2) control | 25 | 8 | 25 | 25 | 25 | 25 | 0 |

On these matter pairs the su(N) projection of the internal line changes nothing: the raw outputs of u(2) and su(2)
are identical on all 260 output blocks (the internal line of every contributing triangle is a matter line or the
diagonal gauge pieces cancel); u(N) and su(N) differ here through the external projection of the ghost outputs only.

### 2.3 Gaugino letters and derivative patterns (u(2))
λ̄_ȧ enters as λ̄_ȧ = −½∂_{+ȧ}c (engine letter `bar_lambda_dot±` directly); input derivatives act through the segment
points: ∂' → (1−r1)∂^{(1)} + (1−r1−r2)∂^{(2)}, ∂'' → r1∂^{(1)} + (r1+r2)∂^{(2)} under ∫_{R_1}.

| pair | comp. | ≠0 | agree Q_std | agree Q_split | log(3/2)-free, no 1/ε |
|---|---|---|---|---|---|
| (λ̄_{+̇}, f̂) | 16 (all) | 16 | 16 | 16 | 16 |
| (f̂, λ̄_{+̇}) | 8 (orbit reps) | 8 | 8 | 8 | 8 |
| (∂_{+1} φ̄, ψ̂_+) | 4 | 3 | 4 | 4 | 4 |
| (φ̄, ∂_{+2} ψ̂_+) | 4 | 3 | 4 | 4 | 4 |
| (∂_{+1} ψ̂_+, ψ̂_+) [g W̄] | 5 | 4 | 5 | 5 | 5 |
| (ψ̂_+, ∂_{+2} f̂) [g², g W̄] | 4 | 4 | 4 | 4 | 4 |
| (∂_{+1} f̂, φ̄) | 3 | 3 | 3 | 3 | 3 |
| (λ̄_{+̇}, φ̄) [zero] | 5 | 0 | 5 | 5 | 5 |
| (λ̄_{+̇}, ψ̂_+) [zero] | 5 | 0 | 5 | 5 | 5 |
| (λ̄_{+̇}, c) [zero] | 4 | 0 | 4 | 4 | 4 |
| (λ̄_{+̇}, λ̄_{−̇}) [zero] | 4 | 0 | 4 | 4 | 4 |

**Grand total (all files, `out/summary.md`): 501 colour components, 241 with a nonzero predicted class; all agree in
Q_std and Q_split; 0 with y in the class; 0 with log(3/2) in the class; 0 with 1/ε.**

### 2.4 W-independence and the chain-level W-dependence (`wdep.py`, `wfit.py` → `out/wdep.json`, `out/wfit.json`)

* **Classes:** no class contains y (0 of all components, both gauges): W decouples, as thm:bridge-bare(2) states.
* **Chain level:** y enters the raw output only in Q_std, only in the log(3/2) part, at two places (187 output blocks,
  all checked):
  * (φ̄_J, ψ̂^I) and mirror, order y ȳ: **Δ_y = −√2 i log(3/2) W̄^{IKL} W_{JML} F^M(x_1) φ̄_K(x_2)** (one constant fits
    every component and output colour; also for su(3));
  * (φ̄, f̂) and mirror, order g y: Δ_y = √2 g y log(3/2) F · Ψ (F times the letter ψ̂_+).
  In every case Q_lin Δ_y = 0, π⊗π Δ_y = 0 and **Δ_y = Q_lin U_y** with U_y = h2 Δ_y; for the first,
  U_y = (2/3) log(3/2) W̄^{IKL}W_{JML} (ψ_+^M − (i/√2) F̄^{‡M}) φ̄_K (engine normalization), a π = 0 combination.
  Q_split has no y at all on these pairs. So W reaches s_1 only through Q_lin-exact terms, which the transport
  Q_std → Q_split removes.

### 2.5 Other checks
* CME of the restricted action (§1); tree-level dictionary on u(2) and u(3) (`out/tree_dict_NG3_NT4.json`: same
  f̂ and W̄ normalizations, all letters and colours).
* No 1/ε in any cut graph; no log(3/2) in any class; class(Q_std) = class(Q_split) everywhere.
* Quartic bubbles (−g²/4 tr[V,V]², −g² tr([V,φ̄][V,φ])) vanish in both gauges on all pairs (prop:allentries(2)).

### 2.6 Mass and linear terms of W̄ (argument, not computed)
The engine has cubic W, W̄ only. For the singlet, W̄(S̄) → W̄(S̄ + v̄) generates the mass terms ȳv̄ Q̃̄·Q̄ + ȳv̄ S̄² and the
linear term ȳv̄² S̄. The constant shift S̄ → S̄ + v̄ (S̄^‡ fixed) is canonical and leaves every other term of the
restricted action invariant (S is a gauge singlet; S̄ enters L_BV only through ∂S̄). Every two-site output of
eq:all-16-general carries ∂_{+ȧ} on each output letter, so the shift is invisible on the outputs, and on the inputs
it adds only single-letter terms. Hence the two-site kernel is unchanged by these mass and linear terms. General
mass terms enter s_hol ψ̂ as a one-letter term and only feed 2 → 1 outputs (not part of the 2 → 2 kernel).


## 3. Results, gap 4: one-loop operator counterterms with W, W̄ ≠ 0 (heat kernel, Q_std)

Conventions: O^CT_1(ε) = A_O log(εμ²) − B_O/ε, S^CT_1(ε) = −A_S log(εμ²) + B_S/ε, (s_0O)^CT_1 = A_P log(εμ²) − B_P/ε,
A = coefficient of log(L/ε) of the uncut graphs; O[L] = O + ħ A_O log(Lμ²) + …; units 1/16π². Everything in this
section is even in g or in y ȳ, hence **identical in C111 and C135**, except the O(g) 2→1 logs (sign flips in C135).
Engine slice |y|² := −yȳ (§1).

### 3.1 Bulk counterterms on the matter bilinear (`cr_bulk.py`, `bulk_redef.py` → `out/bulk_*.json`, `out/bulk_redef_*.json`)

| colour | A_S (log) | B_S (1/ε) | F_1 (finite, restores the QME) | A_S = M G_S exactly, G_S = |
|---|---|---|---|---|
| Q_i, Q̃_i (C_2 = 2) | φ̄φ: −yȳ b²; ψ̄ψ: (4g² − yȳ)σ̄·b; F̄F: +yȳ; φ̄ψ̄^‡, ψ̄F̄^‡: ±4√2 g² | 4g² φ̄φ | −3g² ∂φ̄·∂φ | (W̄W)_I/4 · (N_Φ + N_Φ̄) + 2C_2(R) g² N_ψ̄ + a₇(N_Φ̄ − N_Φ) |
| S (singlet) | −4yȳ × kinetic | 0 | 0 | (W̄W)_S/4 · (N_Φ + N_Φ̄) + a₇(N_Φ̄ − N_Φ) |

N_f = f^‡ f (single-field rescaling, canonical with the antifield), N_Φ = N_φ + N_ψ + N_F. In general
**A_S|_bilinear = M Σ_I [¼(W̄W)^I_I (N_{Φ^I} + N_{Φ̄_I}) + 2C_2(R_I) g² N_{ψ̄_I}]**, B_S = 2C_2(R) g² φ̄φ,
F_1 = −(3/2)C_2(R) g² ∂φ̄·∂φ (C_2 → C_2(adj) = 4 reproduces Stage 31: 8g², −6g²). The only freedom is the M-closed
U(1)_K rotation a₇(N_Φ̄ − N_Φ) (a symmetry of the free action); the Yukawa part is fixed by the hermitian split
a_Φ = a_Φ̄. (The tensor homotopy of cr_bulk.py reports a nonzero "class" of A_S: its Π is a chain projector only on
holomorphic momenta; the explicit solve in bulk_redef.py is the exactness proof.) {F_1, letter} = 0 for φ̄ and ψ̂_+.

### 3.2 Census of operator counterterms on all open-index monomials (`ao_table.py` → `out/ao_table.md`)
B_O (1/ε) = 0 and no 1/ε² on every monomial of every pair. Log orders: g² (gauge-variant V-mixings on non-invariant
monomials: VV, Vλ̄, Vψ, Vφ̄), y ȳ on (φ̄, ψ̂_+), g ȳ on (ψ̂_+, ψ̂_+) (into Vφ̄), g y on (φ̄, f̂); 2 → 1 logs:
(φ̄_J, φ̄_K) → W_{JKM}F^M (order y), (φ̄, ψ̂_+), (c, f̂), (f̂, c) → ∂λ̄ (order g; zero after colour sums for su(N) and on
Konishi). (c,c), (c,φ̄), (φ̄,c): no log at all.

### 3.3 Three-counterterm relation (`cr_s0ct.py`, `ct_analysis.py` → `out/ct_analysis_NG2NT3.json`)
On every component of every family (13 open-index monomials, all output colours), exactly:
**(L) M A_O + s^(1)(A_1) − {A_S, O}_0 = A_P** at log ε, and **(D)** at 1/ε (all terms 0). Here A_1 is the 2→1 (one-letter)
log and s^(1)(A_1) its order-g classical variation onto two legs: it is part of s_0(O^CT) and is needed whenever A_1 is
gauge-charged (K_Q, K_Q̃: the u(1) gaugino); without it (L) fails on those components by a total derivative ∂(c λ̄).

### 3.4 The table: logs, their decomposition, and the one-loop anomalous dimensions (`ct_fit.py`, `gap4_table.py`)

Families (sums over the gauge index): K_Q = φ̄_{Q_i}ψ̂^{Q_i}, K_Q̃ = φ̄_{Q̃_i}ψ̂^{Q̃_i}, K_S = φ̄_Sψ̂^S, Konishi
K = φ̄_Iψ̂^I = K_Q + K_Q̃ + K_S, baryon current B = K_Q − K_Q̃; M̄ = φ̄_{Q_i}φ̄_{Q̃_i}, φ̄_S²; ψ̂^{Q_i}ψ̂^{Q̃_i}.
A_O = vertex part; field part = the derivation {G_S, −} (letter rescalings); γ = −2 × (log-L coefficient on the
physical component φ̄ψ_+, φ̄φ̄, ψ_+ψ_+), units 1/16π², N = 2:

| operator | basis | vertex A_O | field part | **γ (one loop)** | superspace prediction | lock, 1/ε |
|---|---|---|---|---|---|---|
| K_Q | (K_Q, K_Q̃, K_S) | (0, 2, 4)|y|² | (2, 0, 0)|y|² | **(2, 2, 4)|y|²** | (2, 2, 4)|y|² | ✓ ✓ |
| K_Q̃ | (K_Q, K_Q̃, K_S) | (2, 0, 4)|y|² | (0, 2, 0)|y|² | **(2, 2, 4)|y|²** | (2, 2, 4)|y|² | ✓ ✓ |
| K_S | (K_Q, K_Q̃, K_S) | (2, 2, 8)|y|² | (0, 0, 8)|y|² | **(2, 2, 16)|y|²** | (2, 2, 16)|y|² | ✓ ✓ |
| **Konishi K** | (K_Q, K_Q̃, K_S) | (4, 4, 16)|y|² | (2, 2, 8)|y|² | **(6, 6, 24)|y|² = 3(W̄W)^I_I J_I** | (6, 6, 24)|y|² | ✓ ✓ |
| B = K_Q − K_Q̃ | (K_Q, K_Q̃, K_S) | (−2, 2, 0)|y|² | (2, −2, 0)|y|² | **0** (conserved U(1)_B) | 0 | ✓ ✓ |
| M̄ = φ̄_Q·φ̄_Q̃ | (M̄, φ̄_S²) | 0 | (2, 0)|y|² | **2|y|² = γ_Q + γ_Q̃** | 2|y|² | ✓ ✓ |
| φ̄_S² | (M̄, φ̄_S²) | 0 | (0, 8)|y|² | **8|y|² = 2γ_S** | 8|y|² | ✓ ✓ |
| ψ̂^Q·ψ̂^Q̃ | itself (ψ_+ψ_+) | 0 | 2|y|² | **2|y|² = γ_Q + γ_Q̃** | 2|y|² | ✓ ✓ |

with γ_I := ½(W̄W)^I_I (γ_Q = γ_Q̃ = |y|², γ_S = 4|y|²). The engine reproduces, component by component, the structure
* chiral-ring operators (φ̄φ̄, ψ̂ψ̂): **no vertex log** (non-renormalization), γ = γ_I + γ_J;
* Konishi family J_I = φ̄_Iψ̂^I (no sum): **γ(J_I) = (W̄W)^I_I J_I + 2 Σ_K (Σ_L |W_{IKL}|²) J_K**, i.e. the vertex part
  mixes J_I into the fields it shares a Yukawa vertex with, with twice the weight of the field part; on Konishi
  **γ_K = 3 Σ_I (W̄W)^I_I J_I = 6 Σ_I γ_I J_I**; the classically conserved U(1)_B current has γ = 0.
* **g² part: zero** for all of these in Q_std (vertex logs cancel between gluon and V–D-mixing exchange, as for
  Konishi in ch06; the gauge part of the bulk field log rescales ψ̄ only, which is not a letter).

**Literature check (sources opened):**
* EJSS = Eden, Jarczak, Sokatchev, Stanev, *Operator mixing in N=4 SYM: the Konishi anomaly revisited*,
  Nucl. Phys. B722 (2005) 119, hep-th/0501077: N=4 viewed as N=1 with W = (g/3)ε_{IJK}Tr(Φ^IΦ^JΦ^K) (their eq. (1)
  and text below it); one-loop Konishi anomalous dimension γ₁ = 3M, M = N/4π² (their eqs. (106)–(107), m₁₁ = 3M/2 = γ₁/2),
  i.e. **γ_K = 3g²N/4π²**.
* AGJ = Anselmi, Grisaru, Johansen, Nucl. Phys. B491 (1997) 221, hep-th/9601023: eq. (2.12) the one-loop matter
  superfield anomalous dimension γ = −(N_c²−1)/(2N_c)·α/π with Δ_Q = 1 + γ/2 (their (3.4) and text), i.e. in
  dimension-shift units the gauge part is −2g²C_2(R)/16π²; eq. (2.9) (SQED) and the text after (2.15) (SQCD): z_J = β(g₀²)/β₁(g₀²) for the Konishi current
  without superpotential ⇒ its anomalous dimension starts at O(g⁴).
* Comparison: our Yukawa structure gives, for N=4 (three adjoints, all equivalent), γ_K = 6γ_Φ^Yuk; N=4 finiteness
  γ_Φ = 0 with AGJ's gauge part fixes γ_Φ^Yuk = +2g²C_2(adj)/16π² = 2g²N/16π², hence **γ_K = 12g²N/16π² = 3g²N/4π²,
  equal to EJSS**. The absence of a g² term for Konishi agrees with AGJ (2.9). The ratio "vertex : field = 2 : 1" that
  produces the factor 6 is computed, not assumed (Konishi-family rows above, three independent entries).
* Normalization cross-check inside the project: Stage 31 adjoint gl(2), W = (y/3)tr φ³: A_O(K) = −4yȳ K = (W̄W)·K
  (vertex, (W̄W) = −4yȳ) and A_S(φ̄φ) = −2yȳ b² — the same coefficients as here.

**The gauge part for U(1)_K-charged operators (an honest caveat).** For φ̄φ̄ and ψ̂ψ̂ (charge ±2 under the free
U(1)_K rotation N_Φ̄ − N_Φ) the field part depends on the M-closed freedom a₇ of §3.1; for the Konishi family (charge 0)
it does not. The y ȳ part of a₇ is fixed by the hermitian split (W ↔ W̄ symmetric logs), which gives the table above.
At order g², Q_std's gauge fermion c'(∂·V + iD) is not hermitian and puts the whole gauge log of the matter
multiplets on ψ̄ (2C_2 g²): the split a_φ = a_φ̄ gives γ^{g²}(φ̄φ̄) = 0, the split a_ψ = a_ψ̄ (a₇ = −C_2 g²) gives
the familiar γ_I ∋ −2g²C_2(R_I) (MV/AGJ). The physical anomalous dimension of a charged operator is the sum over O and
O^† (two-point function), in which a₇ cancels; the antichiral side alone (all BPS letters are antichiral) does not
fix it. **Open:** the g² part of γ for chiral-ring composites is not determined by the two-letter logs on antichiral
letters in Q_std; it needs the conjugate (chiral) operator or a hermitian gauge (σ-family, ../gauge_family).

### 3.5 What each logarithm is
| log | nature | why |
|---|---|---|
| A_S (bulk, bilinear) | **field and antifield redefinition** | A_S = M G_S exactly (§3.1), single-field rescalings + U(1)_K rotation |
| {G_S, O} part of A_O | **derivation** (letter rescaling) | {G_S, −} is a derivation (checked: {G,ηφ̄Ψ} = {G,φ̄}ηΨ + φ̄{G,ηΨ}) |
| 2→1 logs on φ̄φ̄ (W F) | **s_0-exact** | A_1 = M Y_1 with Y_1 one letter (solved); O^CT − s_0(Y_1) has no one-leg part, M Â' = A_P |
| 2→1 logs on K_Q, K_Q̃, B (∂λ̄_{u(1)}) | genuine mixing with the u(1) gaugino current | not M-exact; cancels in K, absent for su(N) |
| gauge-variant g², g ȳ, g y logs on non-invariant monomials | **Q_lin-exact / cancel in invariants** | lock with A_P; zero class in every family fit (residual 0) |
| Â (vertex) on non-BPS families (K's, ψ̂ψ̂) | the anomalous-dimension matrix above | these operators are not s_0-closed when W̄ ≠ 0, so they are not in BPS_1 |

**d_1 is unaffected.** On two-leg outputs the counterterms enter s_1 as s_0(O^CT) + {S^CT, O}_0 − (s_0O)^CT, which by
the relation (L) of §3.3 cancels identically at log(εμ²); so neither the logs nor a change of μ change s_1 (not only
d_1) on two legs. The finite QME counterterm F_1 has {F_1, letter} = 0. On BPS_1 the field-redefinition part acts as
the derivation {G_S, −} = [s_0, ·]-conjugation (canonical transformation), which by prop:s1-decomposition(4) and
thm:rg-wbar(1),(2) induces isomorphic pages. The Yukawa logs of Konishi live on non-closed operators (s_0 K ∝ φ̄∂W̄ ≠ 0
when W̄ ≠ 0), i.e. outside BPS_1; at W̄ = 0 they vanish.

### 3.6 Finite parts
Costello's minimal scheme with log(εμ²): O^CT_fin = 0 for every operator, B_O = 0. The only finite counterterm needed
is the bulk F_1 = −(3/2)C_2(R) g² ∂φ̄·∂φ (QME restoration), invisible on all letters. The finite, scheme-independent
one-loop content is the cut-graph class of §2 (the kernel). A change of μ shifts O^CT by A_O log(μ'²/μ²), a
field-redefinition derivation plus Â (§3.4), with no effect on s_1 (§3.5).


## 4. Mismatches with the article
* **Kernel eq:all-16-general: none.** Every entry, including the g W̄ entries, agrees for complex R (u(2), su(3)) in
  both gauges, after the tree-level dictionary. C111 (article_rewrite) ↔ C135 (live) differ exactly by g ↦ −g.
* **ch06 lem:composite-ct-trio(2), last sentences:** "the operator counterterm is the Yukawa logarithm, a multiple of
  y ȳ O_Kon". For a general (and complex) R this is not a multiple of O_Kon: the Yukawa log mixes the Konishi family,
  A_O(J_I) = 2Σ_{K,L}|W_{IKL}|² J_K-structure (vertex) and Â = (W̄W)^I_I J_I + 2Σ|W_{IKL}|²J_K; on Konishi itself
  Â(K) = 3Σ_I(W̄W)^I_I J_I, a multiple of K only when (W̄W)^I_I is I-independent (adjoint with tr φ³, N=4).
  Suggested wording: "a y ȳ mixing of φ̄_Iψ̂^I into φ̄_Kψ̂^K with weight W̄^{IKL}W_{IKL}".
* **eq:three-ct-div-lock:** correct as written (s_0(O^CT) is the full variation); when O^CT has a one-letter (2→1) part
  the variation contributes s^(1)(A_1) to the two-leg lock (§3.3). Worth one sentence in the proof.
* W̄ sign pitfall reproduced: the article's W̄ is minus the engine's ȳ tr φ̄³/3 as a functional (stage26 note).


## 4b. How this changes the article's statements
* Gap 2 closes for the vector-like complex case: the "general R" claim of prop:allentries no longer rests only on the
  transport theorem and the BMHV computation; a direct heat-kernel Q_std/Q_split computation with complex irreps
  (u(2) with 2 ⊕ 2̄ ⊕ 1 on all 16 pairs, su(3) with 3 ⊕ 3̄ ⊕ 1 on the matter pairs including the g W̄ entries) reproduces
  eq:all-16-general entry by entry. Suggested sentence for ch06 after prop:allentries: "A direct evaluation for
  u(2) with 2 ⊕ 2̄ ⊕ 1 and su(3) with 3 ⊕ 3̄ ⊕ 1, W = y S Q̃Q + (y/3)S³, reproduces every entry, both gauges."
* thm:bridge-bare(2) gets an explicit chain-level form: the W-dependence of s_1 in Q_std is
  −√2 i log(3/2) W̄^{IKL}W_{JML} F^M φ̄_K (and an O(gy) F·ψ̂_+ term), Q_lin-exact, absent in Q_split.
* Gap 4 (W ≠ 0): the operator-counterterm table of §3.4, the field-redefinition form of the bulk log (§3.1), and the
  refined lock with s^(1)(A_1) (§3.3). The Konishi sentence of lem:composite-ct-trio(2) should state the mixing
  structure (§4).

## 5. Status of each claim
| claim | status |
|---|---|
| restricted action = general N=1 action of (u(N), N ⊕ N̄ ⊕ 1, W, W̄); CME | **proved** (block argument) + **computed** (cubic and quartic CME, exact) |
| tree-level dictionary (t, C, κ, W̄, f̂ normalization) for u(2), u(3) | **computed**, exact, every letter and colour |
| s_1 class = eq:all-16-general for complex R, all 16 pairs, both gauges | **computed**, exact, all allowed colour components (u(2)); su(3) on (φ̄,ψ̂), (ψ̂,ψ̂) |
| W drops out of classes; chain-level W terms are log(3/2), Q_std only, Q_lin-exact with explicit U_y | **computed**, exact |
| bulk log = field/antifield redefinition on the matter bilinear | **computed** (exact solve), unique up to the U(1)_K rotation |
| three-counterterm relation incl. the 2→1 variation term | **computed**, exact, 13 components |
| γ structure (Konishi family, chiral-ring composites), g² part 0 for Konishi | **computed**; agrees with EJSS (N=4, via γ_K = 6γ_Φ) and AGJ (2.9), (2.12) |
| gauge part of γ for U(1)_K-charged chiral-ring composites in Q_std | **open** (fixed only with the conjugate operator; Remark in tex) |
| mass/linear W̄ terms drop out of the 2→2 kernel | **argued** (singlet shift + output derivatives), not computed |
| su(N) for gauge pairs; symbolic N; N_f > 1 | **not done** (gl(N) double line needs an explicit N; the su(N) projection is implemented for internal gauge lines only) |

## 6. Files (all in this folder)
| file | what |
|---|---|
| `cr_engine.py` | block-restricted engine: gl(N_T) double line, vector multiplet on gl(N), matter on the complement |
| `cme_checks.py`, `cme_w_check.py` | CME of the restricted action (cubic, quartic, W gauge invariance) |
| `art.py`, `tree_dict.py` | article tensors in the engine basis; tree-level dictionary (solves f̂, W̄ normalizations, checks all letters) |
| `cr_kernels.py` | open-index one-loop graphs on a letter pair: cut (G0, GS), uncut (G0), quartic and 2→1 bubbles; `--su` projects the internal gauge line onto su(N) |
| `compare.py`, `summarize.py`, `tex_tables.py` | comparison with eq:all-16-general; tables |
| `wdep.py`, `wfit.py` | chain-level W-dependence, exactness, tensor fit |
| `cr_bulk.py`, `bulk_redef.py` | bulk bilinear counterterms (A_S, B_S, F_1); A_S = M G_S by single-field rescalings |
| `cr_s0ct.py` | (s_0 O)^CT on open-colour two-letter monomials |
| `ct_analysis.py`, `ct_fit.py`, `gap4_table.py`, `ao_table.py` | counterterm locks, decomposition, family fits, physical γ table, census |
| `run_jobs.sh`, `jobs/*.txt` | one-process-at-a-time job queues (memory rule) |
| `main.tex`, `complex_rep.tex`, `pairs_table.tex`, `preamble.tex` | LaTeX draft (C135), compiles cleanly (`main.pdf`) |
| `out/` | all JSON outputs, `out/logs/*.time` (peak RSS per job) |

## 7. Resources
One engine process at a time (`run_jobs.sh`), each under `/usr/bin/time -l` (`out/logs/*.time`). Peak resident set size
445 MB ((f̂, f̂), u(2)); typical 80–160 MB; SU(3) runs 80–85 MB. Wall time per colour component 2–90 s. Memory
pressure stayed ≥ 33 % free. The cubic CME check 92 s; bulk runs 7–14 s; s_0O counterterms 70–180 s per file.
