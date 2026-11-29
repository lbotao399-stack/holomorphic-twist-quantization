# Independent exchanged-momentum primitive and Ward-tensor review

The ordinary source with output \(\phi(p)\psi_+(0)\) has a
different finite continued coefficient from its previously evaluated
\(\phi(0)\psi_+(p)\) routing. For the same original flavour tensor,
the exchanged result is

\[
\begin{aligned}
&\frac{\phi^k(p)\psi_+^\ell(0)}{(16\pi^2)^2}
\sum_{a,b,c,d}\bar y^{jab}y_{\ell ac}y_{icd}y_{kbd}\\
&\quad\times\left[
\frac16+
\left(\frac3{40}-\frac{\zeta(3)}{10}\right)\frac{\hat p^2}{p^2}
+\left(\frac{47}{120}-\frac{3\zeta(3)}{10}\right)
  \frac{(\hat p^2)^2}{(p^2)^2}\right].
\end{aligned}
\tag{1}
\]

The full original source row is retained, and \(p^2>0\) with
unrestricted hatted momentum. All three pole coefficients vanish.
Subtracting the preceding ordinary coefficient gives exactly

\[
\frac{19-12\zeta(3)}{120}
\frac{\hat p^2}{p^2}\left(3-\frac{\hat p^2}{p^2}\right).
\tag{2}
\]

This difference is not identically zero. For example,
\(\zeta(3)<1+1/8+\int_2^\infty x^{-3}dx=5/4\), so
\(19-12\zeta(3)>4\). The momentum-independent local coefficients
of the two routings are both \(1/6\).

## 1. Original momentum balance and source sign

The canonical fermion chain runs from the source through the
antiholomorphic Yukawa vertex, the scalar-output vertex, the middle
holomorphic vertex, and the fermion-output vertex. Its scalar chords
join the middle vertex to the source, and the antiholomorphic vertex
to the fermion-output vertex.

| Original propagator | Scalar output zero | Fermion output zero |
|---|---|---|
| First fermion | \(k\) | \(k\) |
| Second fermion | \(r\) | \(r\) |
| Third fermion | \(r\) | \(r+p\) |
| Fourth fermion | \(r-k-p\) | \(r-k\) |
| Source scalar chord | \(k+p\) | \(k+p\) |
| Other scalar chord | \(k-r\) | \(k-r\) |

With outgoing source momentum \(p\), the exchanged external scalar
momentum is \(-p\). The five vertex balances are

\[
\begin{gathered}
k-(k+p)+p=0,\qquad
-k+r+(k-r)=0,\qquad
-r+(r+p)-p=0,\\
-(r+p)+(r-k)+(k+p)=0,\qquad
-(r-k)-(k-r)=0.
\end{gathered}
\tag{3}
\]

The source coefficient uses the corresponding incoming output-momentum
convention of the original packet. Its denominator and complete open
numerator are

\[
\frac{-s_+\bar{\slashed k}\bar{\slashed r}
       \widehat{\slashed{r+p}}\widehat{\slashed{r-k}}}
 {k^2(k+p)^2r^2(r+p)^2[(k-r)^2]^2}.
\tag{4}
\]

Here \(s_+\) is the original source row selecting \(\psi_+\)
from the continued Majorana field. Its output column remains open.
The original action weight is \(e^S\). There are \(3!\) labellings
of the three holomorphic vertices and \(2^4\) fermion-slot choices.
Each fermion-slot interchange changes both the original Majorana
vertex and the Wick sign, leaving their product unchanged. Thus the
canonical normalization is

\[
\frac{3!\,2^4}{3!}
(-i)^4(-1)\left(\frac12\right)^4=-1.
\tag{5}
\]

The minus sign comes from the one antiholomorphic Yukawa vertex.
The four original chiral factors give the exact chain identity

\[
\begin{aligned}
&s_+\slashed k\frac{1-\gamma_5}{2}
 \slashed r\frac{1+\gamma_5}{2}
 \slashed{r+p}\frac{1+\gamma_5}{2}
 \slashed{r-k}\frac{1+\gamma_5}{2}\\
&\qquad=
s_+\bar{\slashed k}\bar{\slashed r}
\widehat{\slashed{r+p}}\widehat{\slashed{r-k}}.
\end{aligned}
\tag{6}
\]

Equation (6) follows from the BMHV commutation rules and the original
input row. It is checked with every output column retained in exact
eight- and sixteen-dimensional Clifford realizations and two source
states. The complete literal 96-graph enumeration remains the
responsibility of the independently rerun original-source certificate;
this review checks its canonical normalization and chain reduction.

## 2. Independent full tensor integration

The four vectors in (4) are \(k,r,r+p,r-k\). The independent
program derives all six pairwise dot products and solves the three
rank-four metric-contraction equations before contracting the original
barred and hatted factors. Their metric traces are \(4\) and
\(-2\epsilon\). The full tensor average produces **60** scalar
monomials in

\[
k^2,\quad(k+p)^2,\quad r^2,\quad(r+p)^2,\quad(k-r)^2.
\]

All sixty coefficients agree individually with the primary exchanged
calculation. Every scalar boundary is evaluated using the separate
Gaussian/beta-integral implementation in
[the primitive integral review](chiral_primitive_review.py).
The only all-positive master has five unit propagator powers; its
independent exact identity is stated in that review. The primary
integral evaluator is never imported.

With the common factor
\(e^{2\gamma_{\rm E}\epsilon}(\mu^2/p^2)^{2\epsilon}/(16\pi^2)^2\)
removed, the exact scalar answer is

\[
\begin{aligned}
&\frac{\Gamma(1+2\epsilon)\Gamma(1-\epsilon)^3}
      {\Gamma(1-3\epsilon)}
\\[-2pt]
&\times
\frac{
\begin{aligned}
&32\epsilon^6-144\epsilon^5+136\epsilon^4
 +90\epsilon^3-63\epsilon^2-6\epsilon\\
&+(-64\epsilon^6+312\epsilon^5-428\epsilon^4
  +48\epsilon^3+210\epsilon^2-63\epsilon-6)
  \frac{\hat p^2}{p^2}\\
&+(32\epsilon^6-168\epsilon^5+292\epsilon^4
  -186\epsilon^3-3\epsilon^2+57\epsilon-18)
  \frac{(\hat p^2)^2}{(p^2)^2}
\end{aligned}
}{
12\epsilon^3(\epsilon+1)(2\epsilon-5)(2\epsilon-3)
(2\epsilon-1)(3\epsilon-2)(3\epsilon-1)}
\\[4pt]
&-\frac{\Gamma(1+\epsilon)^2\Gamma(1-\epsilon)^4}
       {\Gamma(1-2\epsilon)^2}
\\[-2pt]
&\times
\frac{
\begin{aligned}
&-4\epsilon^3+12\epsilon^2+\epsilon\\
&+(4\epsilon^3-14\epsilon^2+12\epsilon+1)
   \frac{\hat p^2}{p^2}
+(2\epsilon^2-5\epsilon+3)
   \frac{(\hat p^2)^2}{(p^2)^2}
\end{aligned}
}{
4\epsilon^3(2\epsilon-5)(2\epsilon-3)(2\epsilon-1)^2}.
\end{aligned}
\tag{7}
\]

Thus the positive epsilon orders remain available for further sewing.
An independent coefficient-by-coefficient polynomial division expands
the rational factors; short Gamma-series multiplication then gives

\[
[\epsilon^{-3}]=[\epsilon^{-2}]=[\epsilon^{-1}]=0
\]

and the finite coefficient in (1). No logarithm of \(p^2/\mu^2\)
survives, since the complete poles vanish before the scale factor is
expanded. The certificate records both exact Gamma quotients and every
scalar numerator coefficient.

## 3. Original infrared and ultraviolet domains

The following are radial powers of the complete original integral (4),
with arbitrary external hatted momentum.

| Soft region | Radial power |
|---|---|
| \(k=0\) or \(r=0\) | \(2-2\epsilon\) |
| \(k=-p\) | \(1-2\epsilon\) |
| \(r=-p\) | \(2-2\epsilon\) |
| \(k=r\) | \(-2\epsilon\) |
| \((k,r)=(0,0)\) | \(2-4\epsilon\) |
| \((k,r)=(-p,-p)\) | \(1-4\epsilon\) |
| \((k,r)=(0,-p)\) | \(5-4\epsilon\) |
| \((k,r)=(-p,0)\) | \(4-4\epsilon\) |

The three proper large-momentum regions have powers
\(-3-2\epsilon,-2-2\epsilon,-2-2\epsilon\).
The overall ultraviolet power is \(-1-4\epsilon\).
The original integral therefore has the common convergence strip

\[
0<\operatorname{Re}\epsilon<\frac12.
\tag{8}
\]

Its finite local \(1/6\) is the primitive ultraviolet residue, not an
infrared pole reinterpreted as ultraviolet data. Scalar integrals
created by the tensor reduction are combined meromorphically before
their epsilon limit.

## 4. Correct complete open two-fermion comparison in this channel

The original row \(s_-\) is fixed by
\(Q_0\phi=-i\sqrt2s_-\Psi\). The exact variation

\[
Q_0(\phi^k s_+\Psi^\ell)
=i\sqrt2\left[
\phi^kF^\ell+(s_+\Psi^\ell)(s_-\Psi^k)\right]
\tag{9}
\]

requires both ordinary momentum routings when its two fermions are
amputated. Their symmetric original flavour tensor and the separately
evaluated classical partner give

\[
\begin{aligned}
&\frac{i\sqrt2}{(16\pi^2)^2}
\sum_{a,b,c,d}\bar y^{jab}y_{\ell ac}y_{icd}y_{kbd}
\\
&\times\Bigg\{
\left[\frac16+
 \left(\frac3{40}-\frac{\zeta(3)}{10}\right)\frac{\hat p^2}{p^2}
+\left(\frac{47}{120}-\frac{3\zeta(3)}{10}\right)
 \frac{(\hat p^2)^2}{(p^2)^2}\right]s_+^Ts_-
\\
&\qquad-
\left[\frac16+
 \left(\frac{\zeta(3)}5-\frac25\right)\frac{\hat p^2}{p^2}
+\left(\frac{11}{20}-\frac{2\zeta(3)}5\right)
 \frac{(\hat p^2)^2}{(p^2)^2}\right]s_-^Ts_+
\\
&\qquad-
\left(\frac14-\frac{\hat p^2}{2p^2}\right)
C_d\frac{1+\gamma_5}{2}\Bigg\}_{\alpha\beta}.
\end{aligned}
\tag{10}
\]

The two source-row products remain distinct from the original complete
charge-conjugation matrix. Equation (10) is the calculated two-fermion
part of \((S,R^{(2)}\mathcal O)-R^{(2)}s_0\mathcal O\) in this
flavour channel at output momenta \(0,p\).

Fermion exchange reverses **both** output indices and momentum labels.
Exchanging the momenta interchanges the two source coefficients in
(10). Its transpose then gives the negative of (10), since
\([C_d(1+\gamma_5)/2]^T=-C_d(1+\gamma_5)/2\).
At fixed ordered momenta its matrix plus its transpose is instead

\[
\frac{19-12\zeta(3)}{120}
\frac{\hat p^2}{p^2}\left(3-\frac{\hat p^2}{p^2}\right)
(s_+^Ts_-+s_-^Ts_+),
\tag{11}
\]

with the common flavour and loop factor of (10). The nonzero result
in (11) is a negative control against prematurely using one finite
coefficient for both orderings. Its Majorana density carries the
usual factor \(1/2\).

The momentum-independent local matrix remains

\[
\frac16(s_+^Ts_--s_-^Ts_+)
-\frac14 C_d\frac{1+\gamma_5}{2}.
\tag{12}
\]

This review establishes the exchanged original kernel and the corrected
comparison of these specific source and partner terms. It does not
supply uncalculated terms of the full source Ward identity or the
physical-current normalization, and does not establish a complete
physical \(Q_2\) or \(Q_3\).

## Reproduction and independence

    python stage31/chiral_primitive_exchange_review.py --check

The momentum balances, open chain identity, angular polynomial,
Gamma polynomial division, convergence audit and joint fermion exchange
are independently derived here. Scalar boundaries reuse the separate
independent primitive reviewer. The primary JSON is only a comparison
target after the new tensor and integral calculation. This is an internal
analytic and computational review.
