# Stage 31 / signaudit: the overall sign of `s_1` (hence of `Q_1` and of every `s_n` up to `(-1)^n`)

> **Superseded (2026-11-30).** The sign question is settled in `stage31/konishisign/README.md`: the printed Q_1 sign is correct in the article's conventions. The engines' exp(+S/ħ) weight is compensated by their −tr source normalization; do not apply the flip list below.


Question: in the article's stated conventions (Boltzmann weight `exp(-S/hbar)`, `S = -i S_Lor`,
`shat_L = Q + {S[L],-}_L - hbar Delta_L`, the intertwining identity of Ch. 4 and the one-loop formula
`eq:s1-master-workflow` of Ch. 6), with which sign does a cut graph enter `s_1`, and do the printed formulas and the
Stage 23-27 engines agree with it?

## 0. Verdict

1. **In the article's conventions a one-loop cut graph enters `s_1` as**
   `(cut bracket) x (-S_int/hbar per vertex) x (hbar d_P per line)`, where `d_P` is the Gaussian contraction of
   `exp(-S_free/hbar)` (`[Q, d_P] = -(Delta_eps - Delta_L)`). For the triangle this is
   `s_1 = - Delta_cut d_P d_P (O I1 I2)`.
2. **Every engine of Stages 23-27 evaluates the same literal action with the opposite weight `exp(+S/hbar)`**:
   the heat-kernel engine uses vertices `+S_int` and the propagator `physical_propagator = -d_P` (checked numerically,
   section 3a); the BMHV engine states "weight e^{S/hbar}" (`stage25/model.py`, `stage26/mmodel.py`) and implements it.
   Hence `s_1(article) = -(engine)`, for HK and DR alike. DR and HK "agree" because they share this weight; the only
   sign in `stage25/compare.py`/`letter_check.py` is the legitimate odd-source parity `s_1(eta O) = -eta s_1(O)`.
   No sign was absorbed there.
3. **Nature of the discrepancy: exactly `hbar -> -hbar`.** `exp(+S/hbar) = exp(-S/(-hbar))`, so the engines compute
   `s_n^eng = (-1)^n s_n`. All printed one-loop coefficients (`s_1`, `Q_1`, `d_1` values, Konishi `i sqrt2 g^2/16pi^2`,
   glueball, kernels' coefficients) carry the wrong overall sign relative to the article's own definitions;
   `Q_2`, two-loop `d_2`, all pages, ranks, kernels-as-subspaces and images are unaffected.
4. **Open conflict.** The literature comparison of Ch. 8 (`prop:konishi-norm`) asserts the *printed* sign. With the
   corrected sign it fails. Either its translation of CDSW contains a sign error or the article's formalism does; I
   verified the formalism exactly (sections 1-3) and every step of the Ch. 8 chain I could check (section 5), and did
   not find the error. Physical-positivity checks (section 4) show that `exp(-S/hbar)` with the article's `S` is the
   physical weight and the engines' `exp(+S/hbar)` is not (the Stage 25 engine's own self-energy poles have the
   signs of the `g^2 -> -g^2` theory), so the weight of evidence is: printed sign wrong, Ch. 8 chain wrong. This last
   point is not settled by this audit.

## 1. Conventions used (article_rewrite)

| object | statement | where |
|---|---|---|
| weight | `exp(-S/hbar)`, `S = -i S_Lor`, `L_vec = 1/4 kappa f f + ...`, `L_mat = (nabla phibar)(nabla phi) + ...`, `kappa` positive | `ch01_intro.tex:11`, `ch05_twist_map.tex` `def:n1-bv-action` |
| matrix normalization | `T_A` anti-Hermitian, `tr(T_A T_B) = -delta_AB = -kappa_AB` | `ch03_dr.tex` `ex:bmhv-matrix-normalization` |
| Laplacian | `Delta = sum (-1)^{|phi|+1} d_l/dphi d_l/dphi^dd` | `eq:costello-Delta-tau` |
| bracket | derived from `Delta`; gives `Q phi^dd = -(-nabla^2) phi` | `eq:costello-free-scalar` |
| propagator | `d_P(z1 z2) = {z1, h z2}`, `[Q, d_P] = -(Delta_eps - Delta_L)` | `eq:costello-QdP` |
| quantum differential | `shat_L Y = e^{S[L]/hbar}(Q - hbar Delta_L)(e^{-S[L]/hbar} Y)` | `lem:costello-shat` |
| one-loop rule | cut adjacent to `O` with sign of `+{S,O}_Kcheck`, vertex-vertex cut with sign of `-1/2{S,S}_Kcheck`, remaining vertices `-S_int/hbar` | `eq:s1-master-workflow`, `lem:one-source` |

## 2. Decisive toy (`toy_sign.py` -> `out/toy_sign.json`, exact sympy, 64 MB, seconds)

**T1, zero dimensions, exact Gaussian moments to `O(g^4)`.** One boson `x`, antifield `X`, `S = a x^2/2 + g x^3/6`,
article `Delta = -d_x d_X`, derived bracket. For `X f(x)`, `f = x, x^2, x^3`:

| | result |
|---|---|
| `{S, X x}` | `-x^2(2a+gx)/2 = -S'(x) x` (so `Q x^dd = -a x`, as `eq:costello-free-scalar`) |
| `< {S,X f} - hbar Delta(X f) >`, vertex `-S/hbar` | **0** for all three `f` (Schwinger-Dyson) |
| `< {S,X f} + hbar Delta(X f) >`, vertex `-S/hbar` | `-2hbar`, `2g hbar^2/a^2 + ...`, `-6hbar^2/a - ...` (fails) |
| `< {S,X f} - hbar Delta(X f) >`, vertex `+S/hbar` | `-5g^2hbar^2/(2a^3) - ...` etc. (fails) |

So for the weight `exp(-S/hbar)` the quantum differential is `{S,-} - hbar Delta` with the article's `Delta`, and
the interaction vertices carry `-S/hbar`; flipping either sign alone breaks the Ward identity.

**T2, propagator sign.** For `S_free = a x^2/2` and the Gaussian contraction `d_G = (1/2a) d_x^2` of
`exp(-S_free/hbar)`: `[Q, d_G](X x) = -Delta(X x)` for *both* overall sign conventions of `(bracket, Delta)`.
Hence `[Q, d_G] = -Delta` characterizes the Gaussian of `exp(-S/hbar)` convention-independently, and an operator
`P` with `[M, P] = +q^2 Delta` (Stage 23 interval identity, `stage31/oneloop/check_conventions.py` (ii)) is
`P = -d_G`, the Gaussian of `exp(+S/hbar)`.

**T3, the one-loop cut triangle in 4d.** Free massless `phi, chi` with antifields, `S_int = (g/2) int phi chi^2`,
`O = int phi^dd chi` (`Delta_eps O = 0`). The cut adjacent to `O` is `+{S_int,O}_Kcheck = -(g/2) int chi^2 Kcheck chi`
(`{S, phi^dd} = -dS/dphi`); the loop closes through one vertex `-S_int/hbar` and two lines `hbar d_P`
(4 contractions, `(hbar d_P)^2/2!` times 2 orders). At zero external momentum
`int d^4q/(2pi)^4 Kcheck_eps D_{eps,L}^2 -> (1/16pi^2) int_{[1,oo)^2}[(1+u+v)^-2 - (u+v)^-2] = -(1/16pi^2) log(3/2)`.

| rule | contribution to `s_1(int phi^dd chi)` |
|---|---|
| article (`eq:s1-master-workflow`) | `-(g^2/16pi^2) log(3/2) int phi chi` |
| engine (vertex `+S`, lines `-d_P`, `s_1 = +graph`) | `+(g^2/16pi^2) log(3/2) int phi chi` |

General rule: a one-loop graph with `V` vertices from `exp(-S/hbar)` and `V+1` lines has sign `(-1)^V (d_P)^{V+1}`;
the engine computes `(+1)^V (-d_P)^{V+1}`; the ratio is `-1` for every topology (bubbles, triangles, `{S,S}`-cuts).
For the Stage 23 triangle the exact Wick expansion gives
`hbar s_1 = e^{hbar d_P}(-hbar Delta)(O e^{-S/hbar})|_{hbar, 2 vertices} = -hbar Delta_c d_a d_b (O I1 I2)`,
while `stage23/manuscript_konishi.py:triangle` computes `+Delta_phys P_phys P_phys (O I1 I2)` with
`P_phys^2 = d_P^2`.

## 3. Engine by engine (`engine_checks.py` -> `out/engine_checks.json`, 84 MB)

**(a) Stage 23/24 heat kernel** (`stage23/manuscript_cubic.py`, `manuscript_konishi.py`, `stage24/q1_pairs.py`).
- `Delta_phys = -superpoly.laplacian(1)` is literally `eq:costello-Delta-tau`; `physical_heat` is literally the
  article's bracket; `M = {S_free, -}_heat` (gate in `manuscript_cubic.run`), `M V_+ = d c - 2 lambdabar` (soldering).
- Vertices: `MC.vertices = +S_int`, the literal transcription of `L-vec, L-mat, L-pot, L-bv-xi` with `tr = -kappa`
  (e.g. `-1/4 tr(f f) = +1/4 kappa f f`, `-tr(d phibar d phi) = + d phibar_A d phi^A`): the article's action, positive body.
- Propagator, measured on the engine's own quadratic action `build(md)["free"]`:

  | pair | `S_free` coefficient `c` | `physical_propagator` | `(P/q^2) c` |
  |---|---|---|---|
  | `phi(k) phibar(-k)` | `-q^2` | `1` | **`-1`** |
  | `phibar(k) phi(-k)` | `-q^2` | `1` | **`-1`** |
  | `F(k) Fbar(-k)` | `1` | `-q^2` | **`-1`** |

  The Gaussian of `exp(-S/hbar)` would give `+1`. So `physical_propagator = -d_P` = Gaussian of `exp(+S/hbar)`.
- Declared: `s_1(eta O) = +triangle` (`manuscript_konishi.json`: "defect(eta O) = -eta s1(O)"), Noether coefficient
  `+i sqrt2` (units `g^2/16pi^2 tr_R(lbar lbar)`, `tr_R(t(E01)t(E10)) = -4`, the article's `tr_R`). Stage 24 uses the
  same functions. **Article sign: `s_1 = -(Stage 23/24)`**, as `stage31/oneloop` found (raw outputs `= -(Stage 24 raw)`
  for all 10 pairs).

**(b) Stage 25/26 BMHV dimensional regularization** (`stage25/bmhv.py, model.py, run_s1.py`; `stage26/fp.py, mmodel.py`).
- `model.py`: "Action (d dimensions, weight e^{S/hbar}, tr over gl(N) with tr(t_a t_b) = delta_ab ...):
  S = tr[-1/4 F F - 1/2 (d.V)^2 + 1/2 Lambda^T C gamma nabla Lambda + 1/2 D D + ...]"; `conventions.py` builds this
  from the same literal manuscript Lagrangian `tr[-1/4 FF + i sigbar lbar nabla lambda + 1/2 DD]`; `mmodel.py`:
  "Manuscript action (stage23/manuscript_cubic.py ...), Euclidean, weight e^S". The `Ring` multiplies `+S` vertex
  tensors, `<V^a V^b> = +delta/p^2` in the basis `analyze.glN` (Hermitian, `tr(t_a t_b) = +delta`), i.e.
  `<V_ij V_kl> = +delta_il delta_jk/p^2`; the article's physical propagator is `kappa^{AB}/p^2` in the anti-Hermitian
  basis, i.e. `<V_ij V_kl> = -delta_il delta_jk/p^2`. Same flip as (a).
- **Does the action principle fix the sign independently?** No. `thm:bmhv-s1` fixes `s_1` once the weight is fixed:
  for `exp(-S_d/hbar)` it is `LIM{[E_O].Gamma^(1) - [Delta_0 (x) O].Gamma^(1)}` with `Gamma^(1)` built from `-S` vertices.
  Stage 25 implemented the `exp(+S)` version (its README formula has `+[Delta_0 (x) O]`); the article copied the
  `exp(-S)` form of the formula and the `exp(+S)` numbers. DR therefore carries the same flip as HK.
- **Convention-free symptom.** In the `glN` basis `F_abc = tr(t_a[t_b,t_c])` is purely imaginary and
  `F_acd F_bcd = -2N delta_ab` (checked for gl(2,3,4)). Stage 25's validation "in units `g^2 F F/16pi^2 eps`"
  (`results.json`: gaugino pole/tree `+1`, ghost `-1/2`, gluon `+1`) therefore means, with `k = g^2N/16pi^2eps`,
  `Z_lambda - 1 = +2k`, `Z_c - 1 = -k`, `Z_V - 1 = -2k`. A compact gauge theory with real coupling in Feynman gauge has
  the opposite signs, which is what the article itself prints in Sec. 3.1 (`Z_V = 1 + eps_hat`, `Z_lambda = 1 - eps_hat`,
  `eps_hat ~ g^2 C_2(g) > 0`). The engine is the `g^2 -> -g^2` (= `hbar -> -hbar` at one loop) theory; the printed
  Sec. 3.1 values agree with it only formally, through the unit `g^2 F F`.
- **`compare.py` / `letter_check.py`.** DR = HK exactly (ratio 1 on 11 pairs), with one sign: `hk(...)` returns
  `-h` for odd operators ("s_1 = -(eta coefficient) for odd operators"). This is the parity `s_1(eta O) = -eta s_1(O)`,
  identical to Stage 23's, and DR computes odd `O` without `eta`. Nothing else is absorbed; DR = HK because both use
  `exp(+S/hbar)`. The same holds for `stage26/mcompare.py` (matter) and `stage26/chiral` (general N = 1).

**(c) Other engines.** `stage31/oneloop/ol_engine` uses the article's sign (`[M, propagate] = -q^2 Delta`, vertex
`-1`). The N = 4 engine W2 (`n4/`, "Euclidean, weight e^{-S}") uses the article's weight; its `D_1(Konishi) = 2 gamma_K`
with `gamma_K = +3g^2N/4pi^2` is physical; Ch. 9 data are not affected.

## 4. Physical checks of the weight (not of the Konishi sign)

- T1: `exp(-S/hbar)` with `shat = {S,-} - hbar Delta` is the Ward identity of a convergent integral.
- Stage 25 self-energies (3b): `Z_lambda`, `Z_c`, `Z_V` of the `exp(+S)` engine all have the signs of the
  `g^2 -> -g^2` theory (the vertex `Z_1` was not computed there, so `Z_g` is not quoted).
- Källén-Lehmann on `stage31/oneloop` data (article sign): `A_S(phibar phi) = -2 y ybar b^2`,
  `S^CT = -A_S log eps`, classical coefficient `-b^2`. On the physical slice of the engine's own action
  (`phibar = -phi^dagger`, where `-tr(d phibar d phi) >= 0`), positivity of the F-term potential
  `-y ybar tr(phibar phibar phi phi)` forces `y ybar = -|y|^2`. Then `CT/classical = -2|y|^2|log eps|/16pi^2 < 0`,
  i.e. `Z_phi < 1` as required; the engines' weight gives `Z_phi > 1`.

## 5. The Ch. 8 literature comparison (unresolved conflict)

`prop:konishi-norm` derives `[phibar dWbar] = +(hbar g^2/16pi^2)[tr_R(lbar lbar)]`, equivalent to the printed
`Q_1 = +i sqrt2 g^2/16pi^2 tr_R(lbar lbar)`. With the corrected sign the relation reads
`[phibar dWbar] = -(hbar g^2/16pi^2)[tr_R(lbar lbar)]`. Steps of the Ch. 8 chain verified here: the conjugation
arithmetic (`-2 pi i taubar = -8pi^2/g^2`); `Kbar = -1/4 kappa Wbar Wbar` has the physical Euclidean D-term
`-1/4 kappa D^2`; `Wbar|` is the BV `lbar` (from `V_WZ`: `Q_- V_+ = -2 lbar` and `-1/4 D^2 Dbar V` gives `lbar - thetabar D`);
superspace `Q_-` equals the BV `s` on the chiral (`s psi_a = -i sqrt2 xi_a F`) and antichiral (`s psibar = sqrt2 d_- phibar`,
`s Fbar = -sqrt2 d_- psibar`) multiplets once Koszul signs for the commuting ghost are kept; `s_0(phibar psihat_+) =
-i sqrt2 phibar dWbar` from `L-pot`, `L-bv-xi`; and `[Phi dW] = 2T[S]` with `S = K_phys/(2 pi i tau)`, re-derived from
holomorphy (VY superpotential, `Lambda_L^{3N} = m^N Lambda^{2N}`, `<m dW/dm> = dW_eff/dlog m`). I did not find the
error. One of the two chains is wrong; the article cannot keep both. The remark that the homogeneous relation is
"invariant under overall action signs" is true only for rewritings that keep the physics; it cannot detect a weight
flip. Decisive follow-ups: (i) the relative sign of the classical `Wbar` term and the anomaly in a component ABJ
computation in the article's conventions; (ii) the N = 1 Konishi sub-sector with the N = 4 engine W2, which already
uses `exp(-S/hbar)`.

## 6. Article formulas that change sign (if the article's conventions and formalism are kept)

Every one-loop value obtained from the Stage 23-27 engines flips; formulas, integrals and structural statements do not.

`ch03_dr.tex` (BMHV, from Stages 25/26): `thm:bmhv-vs-hk` (item (1) one-site `s_1 f` and two-site class, item (2) values
`g^2/24(2u+5v)`, `-g^2 v/24`, `g^2/12`, `g^2/6`, item (3) pole mixing `i g/(96 pi^2 eps)`), `eq:bmhv-ff`, `eq:bmhv-flb`,
`tab:bmhv-classes` (= `tab:bmhv-split`), `eq:bmhv-rho`, `eq:bmhv-alld`, `eq:bmhv-alld-gen`, `tab:bmhv-split-density`
and the mechanism weights quoted at line 658, `thm:bmhv-matter` / `eq:bmhv-adjoint-densities`, `thm:bmhv-general`:
`eq:all-16-general` (all entries, including the `g Wbar` terms), `eq:glueball-q1`, `tab:bmhv-general-mechanisms`.
Unchanged: `eq:bmhv-s1` (correct as a formula for `exp(-S)`), `eq:bmhv-hat-master`, `eq:bmhv-feynman-cell` as
integrals. To re-check rather than flip: Sec. 3.1 (`eq:bmhv-vv-four`, `eq:bmhv-sct-msbar`, `eq:bmhv-vlam-sum`,
`tab:bmhv-vlam-classes`, `eq:bmhv-s-recover`, `eq:bmhv-full-finite-ct`, `eq:bmhv-ab-collapse`): the printed Z-factors
are the physical ones, opposite to what the Stage 25 engine computes in `N` units, so they must be confirmed by hand.

`ch06_one_loop.tex` (from Stages 23/24): line 15 (`Q_1(phibar psihat_+) = i sqrt2 g^2/16pi^2 ...`), `eq:Theta-defs`
(`C_std`, `Theta_std`, `Theta_split`), `eq:amp-S1`-`eq:amp-S4`, `eq:amp-split-four`, `eq:konishi-brst-shift` and
`prop:konishi` item (3), `eq:S14-finite-epsL` (the `-Chat`/`+Chat` prefactors: the stated `-S_int/hbar` vertex is not
reflected there), Step 7 (line 880), `eq:amp-St`, `eq:amp-At`, `eq:Theta-t-affine`, `eq:amp-Atp`, `prop:allentries` /
`eq:hol-kernel` (normalization `+1/32pi^2`), `tab:all-16-pairs`, `ex:benchmark-adjoint-path`, `prop:gauge-dressing`
values (`eq:box-proper-time`, `eq:O12-std-2leg`, `eq:O12-std-3leg`, `eq:mix-triple-integral`). Unchanged:
`eq:s1-master-workflow`, `lem:one-source`, `eq:check-Keps-def`, `eq:bridge-vs-loop`, `eq:three-master-uv-ints`.

`ch07_all_loop.tex`: the example at lines 572-574 (`Q_hbar(phibar psihat_+) = hbar i sqrt2 g^2/16pi^2 ...` and the
rescaled series, whose n-th term acquires `(-1)^n`).

`ch08_foundations.tex`: `eq:konishi-coincident`, `eq:konishi-norm`, `eq:konishi-norm-superfield` and the literature
step of the proof of `prop:konishi-norm` (section 5); `eq:Q1-simplex` (`s_1^hol` normalization `+1/32pi^2`),
`prop:sn-fan` / `eq:sum-fan` and `eq:qn-matrix-chain` (factor `(-1)^n` on `(32pi^2)^{-n}` resp. `(N/16pi^2)^n`).
Unchanged: `rem:konishi-bk` (absolute values only), `thm:ren-bracket` (structural).

`appendix_b_two_loop.tex`: `eq:bmhv-s2` (two loops) unchanged, provided its one-loop inputs come from the same
`exp(+S)` engine (then `s_2^eng = s_2`). `ch02_symmetry.tex` (dilatation example) and `ch09_n4.tex` (W2, `exp(-S)`):
unchanged.

## 7. Files

| file | content |
|---|---|
| `toy_sign.py` | T1 (0d Schwinger-Dyson), T2 (propagator sign), T3 (4d cut triangle) -> `out/toy_sign.json` |
| `engine_checks.py` | Stage 23 propagator vs engine action; Stage 25 colour basis and implied Z-factors -> `out/engine_checks.json` |
| `out/*.time` | `/usr/bin/time -l`: 64 MB and 84 MB peak |
