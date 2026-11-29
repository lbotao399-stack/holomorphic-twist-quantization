# Independent integration of four original bulk-Yukawa-triangle source classes

This review independently integrates the four original open Clifford
words supplied by `chiral_bulk_vertex_sources.py`. It imports only the
separate Gaussian boundary/master evaluator in
`chiral_primitive_review.py`. The primary angular polynomials and
integral-reduction routines are not imported. The primary JSON is read
after the independent integrations to compare every angular coefficient
and every exact Gamma quotient.

All results concern the original source
\(\bar\phi_i(\psi_+^j+i\sqrt2\bar F^{\star j})\), with output
\(\phi^k(0),\Psi^\ell_\alpha(p)\),
\(p^2=\bar p^2+\hat p^2>0\). The external spinor index \(\alpha\)
remains open. The class numbers are the zero-based indices of the
four-Yukawa pool in the Stage 30 census.

## 1. Four complete finite kernels

For class 2, the full finite coefficient is

\[
\boxed{
\frac{\displaystyle\sum_{a,b,c,d}
 \bar y^{abc}y_{\ell ia}y_{bdj}y_{cdk}}{(16\pi^2)^2}
\frac1{12}\left(1-\frac{\hat p^2}{p^2}\right)^2
\bigl[s_0^TC_{\widehat{\ }}\bigr]_\alpha.
}
\tag{1}
\]

Class 14 has the same scalar coefficient and its different complete
flavour tensor:

\[
\boxed{
\frac{\displaystyle\sum_{a,b,c,d}
 \bar y^{abj}y_{\ell ic}y_{acd}y_{bdk}}{(16\pi^2)^2}
\frac1{12}\left(1-\frac{\hat p^2}{p^2}\right)^2
\bigl[s_0^TC_{\widehat{\ }}\bigr]_\alpha.
}
\tag{2}
\]

For class 3, the full finite coefficient retains a mixed hatted/barred
open spinor word:

\[
\boxed{
\frac{\displaystyle\sum_{a,b,c,d}
 \bar y^{\ell ab}y_{iac}y_{bcd}y_{djk}}{(16\pi^2)^2}
\frac{1+12\zeta(3)+(12\zeta(3)-9)\hat p^2/p^2}{60}
\frac{\bigl[s_0^TC_{\widehat{\ }}
       (\hat p_M\Gamma^M)(\bar p_\mu\gamma^\mu)\bigr]_\alpha}{p^2}.
}
\tag{3}
\]

For class 8, the full finite coefficient is

\[
\boxed{
\frac{\displaystyle\sum_{a,b,c,d}
 \bar y^{abc}y_{\ell ad}y_{ibd}y_{cjk}}{(16\pi^2)^2}
\left[-\frac1{12}
 +\frac{7-36\zeta(3)}{60}\frac{\hat p^2}{p^2}
 +\frac{12\zeta(3)-9}{60}\frac{(\hat p^2)^2}{(p^2)^2}\right]
\bigl[s_0^TC_{\widehat{\ }}\bigr]_\alpha.
}
\tag{4}
\]

The source row and Clifford generators are the original ones used in
the Stage 30 source calculation. No source row is closed against an
external state in obtaining (1)–(4). Every Laurent pole vanishes in each
full original class. The proper logarithmic triangle has zero strict
counterterm, as derived below; its full finite mixed tensor remains in
these integrals.

## 2. Original integral inputs and independent momentum check

The four source words, before either loop is integrated, are

\[
\begin{aligned}
\text{class 2}:&\quad
 -s_0^TC_{\widehat{\ }}
  (\hat k_M\Gamma^M)(\hat\ell_N\Gamma^N)
  (\bar\ell_\mu\gamma^\mu)(\bar k_\nu\gamma^\nu),\\
\text{class 14}:&\quad
 -s_0^TC_{\widehat{\ }}
  (\bar k_\mu\gamma^\mu)(\bar\ell_\nu\gamma^\nu)
  (\hat\ell_M\Gamma^M)(\hat k_N\Gamma^N),\\
\text{class 3}:&\quad
 +\hat k^2s_0^TC_{\widehat{\ }}
  (\hat\ell_M\Gamma^M)
  \bigl(\overline{\ell-k-p}_\mu\gamma^\mu\bigr),\\
\text{class 8}:&\quad
 -s_0^TC_{\widehat{\ }}
  (\bar k_\mu\gamma^\mu)(\bar\ell_\nu\gamma^\nu)
  (\hat k_M\Gamma^M)
  \bigl(\widehat{\ell-k-p}_N\Gamma^N\bigr).
\end{aligned}
\tag{5}
\]

For classes 2 and 14, the successive open-chain momenta are
\(k,\ell,\ell,k\), and the denominator is

\[
(k^2)^2(\ell^2)^2(k-\ell)^2(k+p)^2.
\tag{6}
\]

For classes 3 and 8, the successive momenta are
\(k,k,\ell,\ell-k-p\), and the denominator is

\[
(k^2)^2(k+p)^2\ell^2(k-\ell)^2(\ell-k-p)^2.
\tag{7}
\]

The review checks momentum conservation at all five vertices for both
routes. Substituting \(r=k-\ell\) in (7) gives the independent
scalar-integral basis with denominators
\(k^2,(k+p)^2,r^2,(r+p)^2,(k-r)^2\).

The literal sum of 96 original contractions per class, including the
original Majorana signs and vertex halves, is verified in
`chiral_bulk_vertex_sources.py`. This review takes (5) as its original
tensor input and independently evaluates it. It does not attribute
those 384 Wick replays to the integration reviewer.

## 3. Independent full tensor integration

The code derives every scalar product and every momentum component
along \(p\) from a single Gram matrix for \(k,r,p\). It then solves
the three rank-four rotational trace equations. Their coefficient
matrix has diagonal entries \((3-2\epsilon)^2\) and off-diagonal
entries \(3-2\epsilon\). The dimension is the full transverse
dimension in \(4-2\epsilon\), not the barred dimension.

All barred/hatted metric traces and all external hatted products are
inserted only after this system has been solved. The scalar classes
retain both barred and hatted pairs. With one external momentum, the
integrated tensor is symmetric within each such pair, so their
antisymmetric Clifford parts vanish as complete tensor identities.
Class 3 instead retains the full coefficient of
\(\hat p_M\bar p_\mu\); no external spinor component is selected to
extract it.

The resulting independent polynomials contain

| Original class | Angular monomials | Positive-power five-propagator master terms |
|---|---:|---:|
| 2 | 46 | 0 |
| 14 | 46 | 0 |
| 3 | 60 | 1 |
| 8 | 60 | 1 |

The two 46-term angular polynomials agree exactly before integration.
The distinct open flavour tensors in (1),(2) are retained. Each scalar
boundary integral is evaluated using Gaussian heat-polynomial moments.
The one positive-power master is reduced using its explicit difference
of two bubble products; its finite value is \(6\zeta(3)\).

The full Gamma expressions have one factor of

\[
\frac{\Gamma(1+2\epsilon)\Gamma(1-\epsilon)^3}
     {\Gamma(1-3\epsilon)}
\tag{8}
\]

for classes 2 and 14. Classes 3 and 8 contain (8) and

\[
\frac{\Gamma(1+\epsilon)^2\Gamma(1-\epsilon)^4}
     {\Gamma(1-2\epsilon)^2}.
\tag{9}
\]

The certificate contains every exact rational coefficient of these
Gamma products, every scalar-integral exponent tuple, and every
angular coefficient. They agree individually with the primary
calculation. The normalized common measure contributes
\(e^{2\gamma_{\rm E}\epsilon}(\mu^2/p^2)^{2\epsilon}/(16\pi^2)^2\).
Exact rational coefficient division through the needed Laurent order
then gives (1)–(4) and zero for all poles.

### Negative central powers

These kernels introduce central propagators in the numerator. They are
not passed to an evaluator that assumes positive central power. For
\((k-r)^2\), the code first expands

\[
(k-r)^2=k^2+r^2-2k\cdot r.
\tag{10}
\]

The two loops factorize. Their vector means are retained using
\(2k\cdot p=(k+p)^2-k^2-p^2\), and similarly for \(r\).
An independently checked boundary is

\[
\begin{aligned}
&\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^{2\epsilon}
\int\frac{d^{4-2\epsilon}k\,d^{4-2\epsilon}r}
         {(2\pi)^{8-4\epsilon}}
\frac{(k-r)^2}{k^2(k+p)^2r^2[(r+p)^2]^2}\\
&\qquad=
\frac{e^{2\gamma_{\rm E}\epsilon}}{(16\pi^2)^2}
\left(\frac{\mu^2}{p^2}\right)^{2\epsilon}
\frac{1-\epsilon}{\epsilon^2(1-2\epsilon)^2}
\frac{\Gamma(1+\epsilon)^2\Gamma(1-\epsilon)^4}
     {\Gamma(1-2\epsilon)^2}.
\end{aligned}
\tag{11}
\]

The separate source-triangle reviewer independently obtained the same
boundary by a Feynman-parameter vector-moment ratio.

## 4. Independent exact local period for classes 2 and 14

The constant term \(1/12\) also follows from a direct ultraviolet
Schwinger-parameter calculation. Let \(A\) be the sum of the two
parameters on the \(k\) path, \(B\) the parameter for the squared
\(\ell\) propagator, and \(C\) the central parameter. Their Gaussian
determinant is \(AB+AC+BC\). The squared \(k\)-propagator weight
integrates to \(A^2/2\); the squared \(\ell\)-propagator weight is
\(B\).

The complete ultraviolet covariance part of the original numerator is

\[
-4(-2\epsilon)
\left[\frac{C}{2(AB+AC+BC)}\right]^2
=\frac{2\epsilon C^2}{(AB+AC+BC)^2}.
\tag{12}
\]

The radial integral supplies \(\Gamma(2\epsilon)\), and
\(\epsilon\Gamma(2\epsilon)\) has finite coefficient \(1/2\).
Setting the common projective scale by \(C=1\) gives the convergent
period

\[
\begin{aligned}
\frac12\int_0^\infty dA\int_0^\infty dB\,
\frac{A^2B}{(AB+A+B)^4}
&=\frac1{12}\int_0^\infty\frac{dA}{(1+A)^2}\\
&=\frac1{12}.
\end{aligned}
\tag{13}
\]

The executable evaluates both integrals exactly. This is an additional
check of the constant coefficient; the full independent calculation
retains every hatted ratio in (1)–(4).

## 5. Actual proper pole and convergence

The proper Yukawa triangle in each class has superficial degree zero
and one barred and one hatted open slash. Its local logarithmic pole
can contain only the mixed angular tensor
\(\bar g_{\mu\nu}\hat g^{\nu M}=0\). Therefore its complete strict
counterterm is exactly zero. Its shifted Gaussian mean is generally
nonzero, and the finite mixed triangle remains in (5)–(7).

The review enumerates all compatible finite soft hyperplanes and their
intersections. For classes 2 and 14, the most restrictive simultaneous
soft point has radial power \(1-4\epsilon\). For classes 3 and 8,
the simultaneous \(k=r=0\) point has radial power
\(2-4\epsilon\). Every single-soft power is at least
\(1-2\epsilon\). The logarithmic proper ultraviolet region has
radial power \(-1-2\epsilon\), and the overall ultraviolet region
has \(-1-4\epsilon\). All other proper ultraviolet regions converge
more strongly.

Consequently the original full integrals admit the common domain
\(0<\operatorname{Re}\epsilon<1/2\) with \(p^2>0\), before
meromorphic continuation to \(\epsilon=0\). Individual scalar
terms created by tensor reduction may have infrared poles; their
meromorphic identities are combined before expansion. No such pole is
assigned to a source counterterm.

No additional independent finite Yukawa normalization is inserted in
this review. These are four ordinary source classes at the stated
momentum assignment. Complete actual-partner contributions, general
external scalar momentum, physical-current matching and full
\(Q_2,Q_3\) remain separate calculations.

```bash
python stage31/chiral_bulk_vertex_review.py --check
```
