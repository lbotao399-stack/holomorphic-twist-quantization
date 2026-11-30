# Stage 31 / konishisign: the sign of the one-loop Konishi coefficient in the article's conventions

Question (from `stage31/signaudit`): with the article's stated weight `exp(-S/hbar)`, is the printed
`Q_1(phibar_I psihat_+^I) = + i sqrt2 g^2/(16 pi^2) tr_R(lbar_adot lbar^adot)` right, or is every printed one-loop
coefficient off by `hbar -> -hbar`, as `signaudit/README.md` concludes?

## 0. Verdict

**The printed sign is correct.** With the printed component action (ch05 `def:n1-bv-action`) and weight
`exp(-S/hbar)`,

    hbar s_1(phibar_I psihat_+^I) = + i sqrt2 hbar g^2/(16 pi^2) tr_R(lbar_adot lbar^adot)    (mod s_0-exact),
    equivalently  [phibar_I d^I Wbar] = + (hbar g^2/16 pi^2) [tr_R(lbar lbar)]   (eq:konishi-norm).

Five computations agree (three regularizations of one Ward identity, the article's BV rule, and the Ch. 8 chain):

| # | method | weight | result |
|---|---|---|---|
| D1 | Ward identity of `Q_-` on the gauge-covariantly point-split operator `phibar(y) U(y,x) psi_+(x)` | `exp(-S)` | `+i sqrt2 hbar g^2/16pi^2 tr_R(lbar lbar)`, exact for every split direction |
| D2 | the same, with covariant heat-kernel smearing `phibar e^{eps nabla^2} psi_+` | `exp(-S)` | same |
| D3 | the same, with the non-covariant split `phibar(y) psi_+(x)` (BRST form) | `exp(-S)` | `+i sqrt2 hbar g^2/32pi^2 tr_R((d_+ c) lbar)` = the article's standard-gauge `s_1` exactly; soldering `d_+c -> 2 lbar` gives D1 |
| E | the article's BV rule `eq:s1-master-workflow` on the four standard-gauge triangles, every sign re-derived from the action and `exp(-S)` | `exp(-S)` | integrands identical to `eq:S14-finite-epsL`; total `+i sqrt2 g^2/32pi^2 tr_R((d_+c) lbar)` |
| Ch. 8 | CDSW/holomorphy, and independently the rescaling (screening) argument, translated with superspace checks S1-S5 | `exp(-S)` | `[Phibar dWbar] = -(hbar g^2 T/4pi^2)[Kbar]`, lowest component as above |

With `exp(+S/hbar)` the same code gives the opposite sign (negative control), and the same Feynman rules give the
physical sign `Z_phi < 1` of the one-loop gaugino-matter self-energy (F).

The signaudit is right that the Stage 23 heat-kernel engine contracts with the Gaussian of `exp(+S_eng)` (reproduced
here for bosons and fermions). It missed a second sign: the engine's Konishi source is `eta tr(phibar psihat)`
written with `+tr`, while the same engine writes every field-field pairing of the action with `-tr`
(`phibar_I X^I = -tr(phibar X)`, `kappa = -tr`). So the engine's source is `-phibar_I psihat_+^I`, and the two signs
cancel in the printed number (section 6). `stage31/oneloop/ol_engine` fixed only the weight and kept the `+tr`
source, which is why it finds `-(Stage 24)`.

**Article formulas to change for this sign: none** (section 7). The flip list in `signaudit/README.md` section 6
should not be applied.

## 1. Conventions used (article_rewrite, nothing else)

| object | value | source |
|---|---|---|
| weight | `exp(-S/hbar)`, `S` positive on the physical slice `phibar_I = (phi^I)^*`, `kappa > 0` | ch05 `def:n1-bv-action` |
| matter | `L_mat = (nabla phibar)(nabla phi) - i psibar_adot sigmabar^{mu adot b} nabla_mu psi_b - Fbar F - i sqrt2 g phibar t lambda psi + i sqrt2 g psibar_adot t lbar^adot phi - g D phibar t phi`, `nabla psi = d psi + i g V t psi` | `eq:L-mat`, `eq:sum-cov` |
| auxiliary, superpotential | `-Fbar F - Fbar dWbar` so `F = -dWbar` on shell | `eq:L-mat`, `eq:L-pot` |
| `Q_-` on fields (`xi^- = 1`, `xi_+ = -1`) | `Q_- V_mu = -(sigma_mu)_{- cdot} lbar^cdot` (so `Q_- V_{+adot} = -2 lbar_adot`), `Q_- psi_+ = +i sqrt2 F`, `Q_- phi = -i sqrt2 psi_-`, `Q_- psibar_adot = sqrt2 (sigma^mu)_{- adot} nabla_mu phibar`, `Q_- D = -i sigma^mu_{- cdot} nabla_mu lbar^cdot`, `Q_- phibar = Q_- lbar = 0` | `eq:L-bv-xi` |
| BRST | `s phibar = i g c phibar t`, `s psi = -i g c t psi`, `s V_+ = d_+ c`, hence `(s+Q_-) V_+ = d_+ c - 2 lbar` | `eq:L-bv-xi`, `eq:Vplus-soldering` |
| classical term | `s_0(phibar_I psihat_+^I) = -i sqrt2 phibar_I d^I Wbar`, `psihat_+ = psi_+ - i sqrt2 Fbar^dd` | `eq:bv-completed-q-action` |
| spinors | `sigma^mu = (-i, sigma_vec)`, `sigmabar^mu = (-i, -sigma_vec)`, `eps^{+-} = 1 = -eps_{+-}`, `k_{a adot} = i sigma^mu_{a adot} k_mu`, `d_{a adot} = sigma^mu_{a adot} d_mu` | App. A |
| colour | `tr_R(t_A t_B) = T(R) kappa_AB`, `tr_R(lbar lbar) := tr_R(t_A t_B) lbar_adot^A lbar^{adot B}` | ch08 `prop:konishi-norm` |
| quantum differential | `shat = s + hbar s_1 + ...`, Ward identity `<shat(Y) X> = 0` for closed `X` | ch04, ch06 `eq:s1-master-workflow` |

Derived propagators of `exp(-S/hbar)` (section B of `konishi_ward.py`): `<phi^I(x) phibar_J(y)> = hbar delta^I_J f(x-y)`,
`f = 1/(4pi^2 x^2) > 0`; `<psi_b(x) psibar_adot(y)> = hbar G_{b adot}(x-y)`, `G = i sigma^nu d_nu f`
(`G(k) = -sigma.k/k^2`, `M(k) G(k) = 1` with `M = sigmabar.k`). The free SUSY Ward identity
`<Q_-(phi psibar)> = 0` holds with exactly these signs, so `G` is fixed by `f` and supersymmetry.
`int_w G(x-w) f(w-y) = -(i/8pi^2) sigma.(x-y)/(x-y)^2`.

## 2. The decisive computation: the Ward identity of `Q_-` (sections C, D of `konishi_ward.py`)

`Q_-` is a symmetry of the regularized theory, so for any well-defined (possibly non-local) operator `Y` and closed
probes `X`, `<Q_-(Y) X> = 0`. Take a gauge-invariant regularization `O_r` of `phibar_I psi_+^I`. As the regulator is
removed, `Q_-(O_r) -> i sqrt2 phibar F + A tr_R(lbar lbar) = -i sqrt2 phibar dWbar + A tr_R(lbar lbar)` (the EOM
`F = -dWbar` holds in correlators without contact terms here, and `phibar F` has no `lbar lbar` OPE term at
`W = Wbar = 0`). Subtractions of `O_r` (the singular mixing into `lbar`) are `Q_-`-closed and do not change this.
Comparing with `shat(O) = -i sqrt2 phibar dWbar + hbar s_1 O` gives `hbar [s_1 O] = A [tr_R(lbar lbar)]`, a
scheme-independent class statement.

**D1, covariant point splitting.** `O_r = phibar_I(y) U(y,x)^I_K psi_+^K(x)`, `U = 1 - i g r^mu V_mu t + ...`,
`r = y - x` (gauge invariant for `nabla psi = d psi + i g V t psi`). `Q_- U = + i g r^mu (sigma_mu)_{- cdot} lbar^cdot t`.
The term `phibar (Q_- U) psi_+` has one `lbar`; the other comes from contracting `phibar(y) psi_+(x)` through one
Yukawa vertex `-(1/hbar) int i sqrt2 g psibar t lbar phi` with `hbar G` and `hbar f`:

    <psi_+^K(x) phibar_I(y)>_lbar = -i sqrt2 g hbar (t_B)^K_I [int G f]_{+adot}(x-y) lbar^{adot B}
    A = (i sqrt2 g^2 hbar/8pi^2) (r^mu r^nu/r^2)(sigma_mu)_{- cdot}(sigma_nu)_{+ adot} tr(t_A t_B) lbar^{cdot A} lbar^{adot B}
      = + (i sqrt2 hbar g^2/16 pi^2) tr_R(lbar_cdot lbar^cdot)          for every direction r.

(The Grassmann sign of the Wick pattern is computed by permutation in the script; the traceless part of
`r^mu r^nu` drops out identically because `tr(t_A t_B) lbar^A lbar^B` is antisymmetric in the spinor indices.)

**D2, covariant heat-kernel smearing.** `O_eps = phibar [e^{eps nabla^2} psi_+]`,
`Q_- e^{eps nabla^2} = 2 i g eps (Q_- V_mu) t d_mu e^{eps d^2} + ...`; with
`e^{eps d^2} d_mu (w_nu/w^2)|_0 = delta_{mu nu}/(8 eps)` the coefficient is again `+i sqrt2 hbar g^2/16pi^2`.

**D3, non-covariant point splitting.** `O_r = phibar(y) psi_+(x)`; now the BRST part of `s_0` breaks the
regularization: `(s + Q_-) O_r ⊃ i g (c(y) - c(x)) phibar t psi_+`. After the symmetric direction average,
`(s+Q_-) O_r -> -i sqrt2 phibar dWbar + (i sqrt2 hbar g^2/32 pi^2) tr_R((d_{+adot} c) lbar^adot)`, which is the
article's standard-gauge `s_1 O_Kon` of `prop:konishi` Step 7 including its normalization. Soldering
`d_+ c = 2 lbar + (s+Q_-)V_+` gives D1. D1 and D3 use different parts of `s_0` (`Q_- V` vs the BRST variation of
matter); their agreement checks the relative sign of `Q_- V_+ = -2 lbar` and `s V_+ = d_+ c`.

**Inputs checked (section C).** `Q_-` invariance of the printed action in the three sectors that feed D1-D3:
`psibar lbar psi` (gauge coupling of `psi` + Yukawa via `Q_- phi`), `phibar lbar d phi` (scalar gauge coupling +
Yukawa via `Q_- psibar` + D-coupling via `Q_- D`), `psibar F` (fermion kinetic term with `Q_- psi_+ = i sqrt2 F` +
`-Fbar F`). Each has a negative control that fails (Yukawa `-i sqrt2 g`; no D-term; `Q_- psi_+ = -i sqrt2 F`).
Consequently the anomaly depends only on `f > 0`, the vertex factor `-S_int/hbar` and supersymmetry: the Yukawa phase
is tied to `Q_- V`, so `A` is quadratic in `Q_- V_+` and insensitive to the sign convention of `lbar`.

## 3. The article's BV rule, re-derived (section E)

Rule (ch06 `lem:one-source`, `eq:s1-master-workflow`, `exp(-S/hbar)`): a cut next to `O` carries `+{S_int, O}_Kcheck`,
a cut between vertices `-(1/hbar)(1/2){S_int,S_int}_Kcheck O`; uncut vertices `-S_int/hbar`, lines `hbar D`.
With `{S, phi} = s phi` (the article's bracket), the standard-gauge vertices (`-i g c t psi psi^dd`,
`+i g c phibar t phibar^dd`, `+i g c psibar t psibar^dd`, `-i g c t phi phi^dd`, Yukawa `+i sqrt2 g psibar t lbar phi`),
Fourier `X(x) = int_k e^{ikx} X(k)`, momentum `k` on a line `A -> B` meaning `e^{ik(x_A - x_B)}`, external
`c ~ e^{i p1 x}`, `lbar ~ e^{i p2 x}`, and the routing `(q, q-p1, q-p1-p2)` of the article, I obtain

    s_1 O ∋ -i sqrt2 g^2 C int (k2)_+ D23(k1; k2, k3)   [O, psi_+]      +i sqrt2 g^2 C int (k1)_+ D13(k2; k1, k3)  [QME, psibar]
            -i sqrt2 g^2 C int (k3)_+ D23(k1; k2, k3)   [O, phibar]     +i sqrt2 g^2 C int (k3)_+ D13(k2; k1, k3)  [QME, phi]
    C = tr_R(t_A t_B) c^A(p1) lbar^{adot B}(p2).

These are exactly the integrands of `eq:S14-finite-epsL` after its stated extraction
"`J`-coefficient of `Theta` = `-s_1 O`" (`Chat = -J i sqrt2 g^2 ...`). The `-S_int/hbar` vertex **is** reflected
there: for `[O, psi_+]` the prefactor is `(-i g)(-i sqrt2 g/hbar)(hbar^2)(+i) = -i sqrt2 g^2 hbar`; with `+S_int/hbar`
it would be `+`. The Schwinger integrals (exact, sympy) reproduce the table of Step 4 (`1/6`, `1/2 log(3/2) + 1/12`,
...); the `(p1)_+` column sums to `+1/2`, the `(p2)_+` column to `0`, so
`s_1 O_Kon = + i sqrt2 g^2/(32 pi^2) tr_R((d_+ c) lbar)`, identical to D3.

## 4. Validation on a physical sign (section F)

Same propagators, vertices and weight: the one-loop `phibar phi` term of `Gamma` from the gaugino-matter Yukawa loop,
`Gamma ⊃ -(1/hbar) <Y1 Y2>` with `Y1 = i sqrt2 g psibar t lbar phi`, `Y2 = -i sqrt2 g phibar t lambda psi`. With
`sigma^nu_{c ddot} sigma^rho_{b adot} eps^{bc} eps^{adot ddot} = -2 delta^{nu rho}` and
`FT(1/r^6) = (pi^2/8) p^2 log p^2 + local`:
`Gamma_{phibar phi}(p) = p^2 [1 - (g^2 hbar C_2/8pi^2) log p^2 + ...]`, i.e. `p^2[1 + c log(Lambda^2/p^2)]` with
`c > 0`: `Z_phi < 1`, the Kallen-Lehmann sign (positive two-particle spectral weight). With `exp(+S/hbar)` the
coefficient flips (`Z_phi > 1`). Together with `f > 0` and the SUSY Ward identity of section 1, this fixes every sign
entering D1-D3.

## 5. Chapter 8 chain, step by step (`superspace_chain.py`, S1-S5)

1. **CDSW** (hep-th/0211170, Wess-Bagger conventions, Lorentzian, weight `e^{i S_L}`): tree action
   `int d^2theta (2 pi i tau S + W) + c.c.`, `S = -(1/32pi^2) Tr W W`, `tau = theta/2pi + 4 pi i/g^2`, `Im tau > 0`
   being the positive-kinetic-energy sign; `Dbar^2 J = Phi W' - 2T(R) S`, so `[Phi W'] = 2T(R)[S]`. The only
   convention-carrying input is that `W` and `K := 2 pi i tau S` sit in **one** F-term of the action with the same
   sign. Metric signature, `d^2theta` normalization, `S = -i S_Lor` (which multiplies both by the same factor) and
   the sign of `Q_-` (the statement is `Q_-`-exactness) drop out.
2. **Independent re-derivation of step 1** (no CDSW, no VY): the Jacobian of `Phi -> e^a Phi` with a holomorphic
   (fixed-mass) Pauli-Villars regulator equals the change of the matter cutoff, hence by the matter one-loop running
   (screening, `b_0 ⊃ -T(R)`: `8pi^2/g^2(mu) ⊃ +T log(M/mu)`) it shifts `1/g^2 -> 1/g^2 + 2aT/8pi^2`; holomorphy
   splits this as `h -> h + 2aT/8pi^2` for the chiral and `hbar -> hbar + 2abar T/8pi^2` for the antichiral
   coefficient. The Schwinger-Dyson identity of `Phibar -> e^{abar} Phibar` under `exp(-S/hbar)` then reads
   `[Phibar dWbar] = -(hbar g^2 T/4 pi^2)[Kbar]` modulo `D`-exact terms, with `Kbar` the gauge part of the antichiral
   F-term entering `S` with the same sign as `Wbar` (consistent with NSVZ: `1/g_c^2 = Re 1/g_h^2 - sum T ln Z/8pi^2`).
   This is `eq:konishi-norm-superfield` with `2T[Sbar] = 2T[Kbar/(-2 pi i taubar)]`, `-2 pi i taubar = -8pi^2/g^2`.
3. **The article's action has this F-term structure** (S2, S5, S4): `S_phys ⊃ int d^2thetabar (Kbar + Wbar)` with
   `Kbar = -1/4 kappa Wbar Wbar`; `int d^2thetabar Wbar(Phibar) = -Fbar dWbar + 1/2 d^2Wbar psibar psibar` (= `L_pot`);
   `int d^2thetabar Kbar ⊃ -1/4 D^2`, chiral half the same, total `-1/2 kappa D^2` = `L_vec`, the same (physical,
   Euclidean auxiliary) sign as `-Fbar F` from `int d^4theta Phibar Phi` (checked). So `Kbar` has the physical sign.
4. **Lowest components** (S1, S3, S4): `Wbar_adot := -(1/8g) D^2(e^{-2gV} Dbar e^{2gV})` has
   `Wbar| = lbar_adot` and thetabar component `-thetabar_adot D + (f-terms)`; `Kbar| = -1/4 lbar_adot lbar^adot`.
   The **same** `lbar` appears in `Q_- V_{+cdot} = -2 lbar_cdot` (superspace `Q_-` on `V_WZ`, = `L_BV`) and in the
   Yukawa `+i sqrt2 g psibar lbar phi` and `-g D phibar phi` obtained from `int d^4theta Phibar e^{-2gV} Phi` at
   `O(g)` (= `L_mat`); superspace `Q_-` on `Phi` gives `Q_- phi = -i sqrt2 psi_-`, `Q_- psi_+ = +i sqrt2 F` (= `L_BV`,
   with `s` anticommuting with theta).
5. **Lowest component of the relation:** `[phibar dWbar] = -(hbar g^2 T/4pi^2)(-1/4)[kappa lbar lbar]
   = +(hbar g^2/16pi^2)[tr_R(lbar lbar)]`; with `s_0(phibar psihat_+) = -i sqrt2 phibar dWbar` this is
   `hbar s_1 = +i sqrt2 hbar g^2/16pi^2 tr_R(lbar lbar)`. No step of the Ch. 8 proof flips a sign.

## 6. Where the signaudit went wrong

* **Correct observation.** `engine_propagators.py`: both propagator routines of the Stage 23 triangle
  (`MC.physical_propagator`, `MK.cross_propagator`) equal `-(Gaussian of exp(-S_eng))` on `phi phibar` and on the
  `psi psibar` entries (Grassmann order accounted for). In the engine's matrix dictionary its action is the article's
  (`(nabla phibar)_I(nabla phi)^I -> -tr`, `-Fbar_I F^I -> +tr(Fbar F)`, `-i psibar_I sigmabar d psi^I -> +i tr(psibar sigmabar d psi)`,
  `manuscript_cubic.py` lines 159-176: the dictionary `X_I Y^I = -tr(X Y)`, `kappa = -tr`), and its vertices are `+S_int`.
* **Missed sign.** The Konishi source of `manuscript_konishi.py` (`operator()`, coefficient `+1` on
  `eta phibar psihat`, summed over colour = `+eta tr(phibar psihat)`) is, in that same dictionary,
  `-eta phibar_I psihat_+^I`. The BV letter itself is translated faithfully: `engine_letter.py` shows that the
  engine's free differential closes `psi_+ + i sqrt2 Fbar^dd` and not `psi_+ - i sqrt2 Fbar^dd`, because the
  engine's canonical matrix antifield is `-Fbar^dd` of the article (`M Fbar^dd = -F`, article `Q Fbar^dd = +F`), and
  `psi_+ - i sqrt2 Fbar^dd_article = psi_+ + i sqrt2 Fbar^dd_engine`. The target is converted with the article's
  `tr_R(t(E01)t(E10)) = -4`. Net: (weight `-1`) x (source `-1`) = `+1`, which accounts for the engine's reported
  `+i sqrt2 g^2/16pi^2` being the correct `exp(-S)` value (established independently in sections 2-5; the full engine
  triangle was not re-run with a `-tr` source). `stage31/oneloop/ol_engine` corrected the weight but kept the
  `+tr` source (`tr(phibar Psi)`), hence its `-(Stage 24)`.
* **False claim in signaudit section 6:** "`eq:S14-finite-epsL` (the `-Chat/+Chat` prefactors: the stated
  `-S_int/hbar` vertex is not reflected there)". Section 3 above derives those prefactors with the `-1`.
* **Global flip not justified.** The audit's `s_n^eng = (-1)^n s_n` assumed the engine source equals the article's
  operator. The compensation found here acts on the source normalization, so it is not automatically uniform:
  results anchored to the Konishi normalization (the kernel constant `1/32pi^2` of `eq:hol-kernel`, fixed in
  `prop:allentries` Step 4 from Konishi, hence `eq:all-16-general` and `eq:glueball-q1`) inherit the correct sign.
  A number obtained from an engine with source and target both transcribed through the same `tr` rule, or from a
  one-letter source, should be re-checked on its own before anyone changes it; nothing here supports flipping it.
* **Not re-examined:** the signaudit's Stage 25 Z-factor argument (`F F = -2N`, the DR Hermitian basis) and the
  printed Sec. 3.1 Z-factors; the Konishi coefficient does not depend on them.

## 7. Article formulas to change

For the sign of the one-loop Konishi coefficient: **none.** In particular keep, unchanged,
`ch06` line 15, `eq:Theta-defs` (`Theta_std`, `Theta_split`), `eq:amp-S1`-`eq:amp-S4`, `eq:amp-split-four`,
`eq:konishi-brst-shift`, `prop:konishi` (3), `eq:S14-finite-epsL`; `ch03` `eq:all-16-general`, `eq:glueball-q1`;
`ch08` `eq:konishi-coincident`, `eq:konishi-norm`, `eq:konishi-norm-superfield` and the proof of `prop:konishi-norm`;
`ch07` lines 572-574.

Optional clarity fix (no change of any result): `fig:konishi-combined` labels every `psi_+ psibar` line
`-i k_+ D`. With one orientation convention the lines running from the `psi_+` end to the `psibar` end along the
routing (`Gamma^std_{O,psi_+}`: `I_1 -> I_2`; `Gamma^std_{QME,psibar}`: `O -> I_1`) carry `+i k_+ D`, those running
from `psibar` to `psi_+` (`Gamma^std_{O,phibar}`, `Gamma^std_{QME,phi}`: `I_2 -> O`) carry `-i k_+ D`; Step 1 could
state `P_{psi_+ psibar}(k) = -i k_+ D` for `k` flowing from the `psibar` end to the `psi_+` end. The integrands
`eq:S14-finite-epsL` are already correct.

Repository notes outside the article: `signaudit/README.md` sections 0, 3, 6 and `oneloop/README.md` "Sign note"
are superseded by this file.

## 8. Why not the N = 4 engine W2

W2 (`n4/engine_w2`, `exp(-S)`) works in an SO(6)-covariant, ten-dimensional notation (letters `A_I`, `Lambda_0(xi)`,
`rho(e_I) xi`) with its own field, `xi` and colour normalizations, and records the Konishi `Q_1` only as the class
coefficient `beta = gamma_K/2` of `B_V`. Restricting it to `tr(phibar psihat_+)` and mapping `B_V` to the article's
`tr_R(lbar lbar)` needs a full dictionary that does not exist; the sign of `beta` relative to the N = 1 classical term
is not fixed by `gamma_K > 0` alone. Following the task's fallback, sections 2-4 are an independent minimal computation
in `exp(-S/hbar)`, validated on a physical sign.

## 9. Files and runs

| file | content | peak RSS, time |
|---|---|---|
| `grass.py` | exact Grassmann algebra; Appendix A spinor matrices | - |
| `konishi_ward.py` -> `out/konishi_ward.json` | A spinor identities; B propagators and SUSY Ward identity; C `Q_-` invariance of three sectors (+ negative controls); D1-D3 anomaly in `exp(-S)` and `exp(+S)`; E BV triangles and integrals; F `Z_phi` | 75-87 MB, 4-40 s |
| `superspace_chain.py` -> `out/superspace_chain.json` | S1-S5 superspace components of `Wbar`, `W`, `Kbar`, `Q_- V_WZ`, `Q_- Phi`, `int d^4theta Phibar e^{-2gV} Phi` (`O(g^0)`, `O(g)`), `int d^2thetabar Wbar` | 65 MB, 1 s |
| `engine_propagators.py` -> `out/engine_propagators.json` | Stage 23 propagator routines vs Gaussian of `exp(-S_eng)` | 72 MB, 4 s |
| `engine_letter.py` -> `out/engine_letter.json` | which BV letter the Stage 23 free differential closes; `M psi_+`, `M Fbar^dd` | 70 MB, 4 s |

`out/*.time` hold the `/usr/bin/time -l` records. One process at a time; all gates in `konishi_ward.json` and
`superspace_chain.json` pass (`assert` at the end of each script).
