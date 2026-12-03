# BMHV one-loop \(bb\) insertion: the gaugino-antifield mixing channel

> **Superseded calculation.** The mixing sign was reversed when ordering the antighost, and the ordinary rigid-curvature antifield triangle was missing. The [corrected calculation and restored local check](bmhv-bb-xi2-curvature-terminal.md) replace this historical subtotal.

Use \(O_b(t)=\kappa^{AB}\widehat f_A(t)\widehat f_B(t)/16\),
\(\widehat f_A(t)=\kappa_{AB}\bar f_{++}^B+2it\lambda_A^{\ddagger-}\),
and \(\xi=t\xi_0\), with \(\xi_0\) the fixed commuting chiral
spinor. Work at \(g^2t^2\), off shell, with external
\(\theta(p)=\lambda^{\ddagger-}(p)\) and the projected gaugino
\(\bar\lambda(q)\). Both \(p,q\) are barred momenta and
\(\rho=p+q\) is the transfer to the local mark. Use the
[shifted BMHV action](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec2_primer.tex)
with weight \(e^{-S_d/\hbar}\), \(\partial\mapsto+ik\),
\(\{\gamma^M,\gamma^N\}=2g^{MN}\), \(d=4-2\epsilon\).
We write \(C_{\rm adj}\) for \(C_{ABC}C_{FBC}/\delta_{AF}\)
in an orthonormal colour basis. An unsubscripted slash uses the
full \(d\)-dimensional Clifford algebra.

## Which vertices actually occur

Define the linear curvature mark by \(f^{(1)}(r)=iL_\mu(r)V^\mu(r)\);
\(L_\mu\) is linear and barred. With \(e_+\) the projected
\(\lambda_+\) row, the marked variation is
\(H^{(1)}_f(k)=2e_+\Gamma^m\hat k_m\lambda(k)\), omitting the
overall \(t\). The source is \(H^{(1)}_f f^{(1)}\) with two
equivalent markings. When the external antifield is not on the
source, it must be on the cubic \(gC\,c\lambda\lambda^\ddagger\)
action vertex; the \(t\)-linear \(V\lambda^\ddagger\) terminal
would be a bridge. The second power of \(t\) then comes from the
quadratic mixing \(-i(\partial_M c')\bar\xi\gamma^M\lambda\)
in the shifted action. The external gaugino cannot sit on
the mark, mixing, or BRST vertex: each of these would then
have fewer than two internal ends. It lies on the ordinary
\(V\lambda\lambda\) current. A nonlinear mark at this order
would exhaust the remaining \(g\) without providing a valid
gaugino output terminal; it also leaves a barred and a hatted
vector with no available ordinary vector endpoint. The ghost
current has no gaugino terminal. This exhausts the primitive
one-mixing graphs in this exterior projection.

## Ordered contractions

The two cycle orders have the same vector edge. In the first,
read the following rows as action slots, not as already signed
Feynman rules. All momenta in a row sum to zero, except at the
local source:

| Vertex | Ordered slots |
|---|---|
| \(H_f^{(1)}f^{(1)}\) | \(\lambda_A(k),V_A(\rho-k)\) |
| \(g C\,c\lambda\lambda^\ddagger\) | \(c_B(k-p),\lambda_A(-k),\Theta_D(p)\) |
| \(-it(\partial c')\bar\xi_0\gamma\lambda\) | \(c'_B(p-k),\lambda_B(k-p)\) |
| ordinary barred current | \(\lambda_B(p-k),V_A(k-\rho),\lambda_F(q)\) |

\(\Theta\) is the column representing the external gaugino
antifield with only its projected minus component turned on.
For clarity the cubic action coefficients here are **positive**
\(gC_{DBA}\) and \(gC_{BAF}\), with spinor matrix \(C_d\bar\gamma^\mu\)
in the current; both are taken with a minus in \(e^{-S_d/\hbar}\).
The corresponding connection term of the marked variation is
\(-2ig\,C_{ABC}\widehat V_m^B e_+\Gamma^m\lambda^C\) when the
covariant derivative is written \(+\!gC V X\). The preceding
bubble note had the signs of its current and connection vertices simultaneously reversed. The bubble product and signed amplitude are unchanged; the individual rules have been corrected there.

Pair in the displayed vertex order. The first internal
gaugino pair crosses \(c\), giving a minus; the ghost pair
\(c\,c'\) and the second gaugino pair have positive Wick
permutation sign in that order. Multiplying the extra minus
from the three action insertions gives plus. The mixing vertex
has Fourier coefficient \(-t\bar\xi_0\slashed{k-p}\);
the two ordered fermion covariances each have numerator
\(-i\slashed\ell C_d^{-1}\), so their phases remove that
Fourier minus. Linearizing the Majorana current in the exterior
fermion cancels its action factor \(1/2\). Finally
\(C_{DBA}C_{BAF}=C_{\rm adj}\delta_{DF}\).

With these signs included, the marked numerator after spin
reduction is
\[
 2i\chi g^2 C_{\rm adj}\,t^2\,
 \frac{\hat k^2 L_\mu(\rho-k)}
 {k^2(k-p)^2(k-\rho)^2}\,
 (e_+C_d^{-1}\Theta_D(p))\,(\bar\xi_0\bar\gamma^\mu\lambda_D(q)),
 \qquad \gamma_5\xi_0=\chi\xi_0 .
\]
Here \(\slashed{k-p}\slashed{k-p}=(k-p)^2\) canceled the
fermion denominator between the mixing and current; the
remaining \((k-p)^2\) is the ghost denominator.
In the other fermion routing the mixing lies next to the mark.
The same square collapses the mark-to-mixing propagator and
leaves \(e_+\Gamma^m\hat k_m\xi_0\) on the common reference
hat spinor. This is zero by the manuscript's rank-one hat
antisymmetry identity, before taking the dimensional limit.

## Finite integral and bare subtotal

For the surviving graph use simplex weights
\(x_1,x_2\ge0,\ x_1+x_2\le1\), the shift
\(k=u+x_1 p+x_2\rho\), and the effective positive Euclidean
mass parameter \(\Delta=x_0x_1p^2+x_0x_2\rho^2+x_1x_2 q^2\)
with \(x_0=1-x_1-x_2\). Odd \(u\) terms vanish. The radial
factor is exactly
\[
 \int\frac{d^d u}{(2\pi)^d}\frac{\hat u^2}{(u^2+\Delta)^3}
 =\frac{d-4}{4}\frac{\Gamma(\epsilon)}{(4\pi)^{d/2}}\Delta^{-\epsilon}
 \longrightarrow -\frac{1}{2(4\pi)^2}.
\]
The normalized simplex measure \(2\,dx_1dx_2\) averages
\(L_\mu(\rho-x_1p-x_2\rho)\) to \(L_\mu((p+2q)/3)\).
Write \(E(r;\bar\lambda(q))=i r_{+\dot a}\bar\lambda^{\dot a}(q)\)
for the linear gaugino equation-of-motion symbol with the
derivative argument shown explicitly. The manuscript conventions
give \(C_{-,+}=-\chi\) for the **action pairing**
\(C\), by the \(C\gamma_5\) identity defining the mark.
On the matching two-component block, the covariance uses
\((C^{-1})_{+,-}=1/C_{-,+}=-\chi\), not \(C_{+,-}\).
Thus \(\chi e_+C_d^{-1}\Theta=-\theta\), and
\(L_\mu(r)\bar\xi_0\bar\gamma^\mu\lambda(q)=-2E(r;\bar\lambda(q))\)
from \(Q_- f^{(1)}=-2E\). With the two source markings and \(1/16\),
the mixed contribution to \([t^2]s_1(O_b)\) is
\[
 \boxed{\mathcal A_{\rm mix}(p,q)=
 -\frac{i g^2 C_{\rm adj}}{12(4\pi)^2}
 \theta_D(p) E^D(p+2q;\bar\lambda(q)).}
\]

The [source-antifield bubble](bmhv-bb-xi2-bulk-and-bubble.md)
is \(-i g^2 C_{\rm adj}\theta_D E^D(q)/(2(4\pi)^2)\)
and the primitive bulk term is zero in this exterior row.
The **bare primitive subtotal** at fixed transfer is consequently
\[
 -\frac{i g^2 C_{\rm adj}}{12(4\pi)^2}
 \theta_D(p) E^D(p+8q;\bar\lambda(q)).
\]
In particular the mixing correction is **not** a scalar multiple of
the bubble at general \(p,q\). No integration by parts discarding
total derivatives of the local source, and no on-shell substitution,
was used. This is not yet the off-shell renormalized \(s_1(bb)\):
finite bulk restoration, source transport and other exterior
rows are not included. The separate [replay](replay-bmhv-bb-xi2-mixing.js)
checks the two cycle pairings, ordered Wick signs, the SU(2) colour
normalization and the arithmetic of the rational weights; it does
not replace the Clifford and radial derivation above.
