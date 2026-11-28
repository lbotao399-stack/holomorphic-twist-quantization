# Independent two-loop fermion-edge integral and forest calculation

The original graph calculation supplies the numerator
\(-\hat k^2\bar k^2/2\), its original ordered Yukawa tensor and
open source spinor row. The external scalar momentum is zero; the
other output carries full continued \(p\), with \(p^2>0\).
This review independently integrates that numerator and its strict
proper counterterm. It imports neither chiral two-loop graph module.

In units \((16\pi^2)^{-2}\), the result before overall source
subtraction is exactly

\[
\boxed{
-\frac1{12\epsilon}
+\frac1{72}
+\left[\frac{\hat p^2}{6p^2}
 -\frac{(\hat p^2)^2}{12(p^2)^2}\right]\log\frac{p^2}{\mu^2}
+\frac{11(\hat p^2)^2}{72(p^2)^2}
-\frac{19\hat p^2}{72p^2}}
\]

through Laurent degree zero. This is the complete scalar coefficient
for each original flavour orientation with the displayed numerator.
The separate graph calculation determines those flavour tensors,
Majorana signs, partner contributions and lower source operations.

## Both original hatted moments

The exact identity

\[
\frac{\hat k^2\bar k^2}{(k^2)^{3+r\epsilon}(k+p)^2}
=\frac{\hat k^2}{(k^2)^{2+r\epsilon}(k+p)^2}
-\frac{(\hat k^2)^2}{(k^2)^{3+r\epsilon}(k+p)^2}
\]

retains both moments. Here \(r=1\) in the original graph and
\(r=0\) after the inner counterterm contraction.

Use the original Feynman-parameter shift
\(k=\ell-(1-x)p\). At Schwinger scale \(u\), the continued
Gaussian has covariance \(g_{MN}/(2u)\). Its exact hatted moments are

\[
\begin{aligned}
\left\langle\widehat{\ell-(1-x)p}^{\,2}\right\rangle
&=-\frac{\epsilon}{u}+(1-x)^2\hat p^2,\\
\left\langle
 \left(\widehat{\ell-(1-x)p}^{\,2}\right)^2
\right\rangle
&=-\frac{\epsilon(1-\epsilon)}{u^2}
+\frac{2(1-\epsilon)}u(1-x)^2\hat p^2
+(1-x)^4(\hat p^2)^2.
\end{aligned}
\]

These follow from the three Wick pairings and the original hatted
metric dimension \(-2\epsilon\). No output spinor index is traced.

For the numerator \((\hat k^2)^m\), \(m=1,2\), the coefficients
at mean-power \(l=0,\ldots,m\), before the variance factors
\((2u)^{-m+l}\), are respectively

\[
(-2\epsilon,1),\qquad
(-4\epsilon(1-\epsilon),4(1-\epsilon),1).
\]

Each displayed coefficient multiplies the exact radial/parameter factor

\[
\frac1{2^{m-l}}
\left(\frac{\hat p^2}{p^2}\right)^l
\frac{\Gamma(l+(r+1)\epsilon)
      \Gamma(m+1-l-\epsilon)\Gamma(l+1-(r+1)\epsilon)}
     {\Gamma(m+1+r\epsilon)\Gamma(m+2-(r+2)\epsilon)}.
\]

For \(r=1\), multiply by

\[
-\frac12 e^{2\gamma_{\mathrm E}\epsilon}
\left(\frac{\mu^2}{p^2}\right)^{2\epsilon}
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)}.
\]

For \(r=0\), multiply by

\[
\frac1{2\epsilon}e^{\gamma_{\mathrm E}\epsilon}
\left(\frac{\mu^2}{p^2}\right)^\epsilon.
\]

Subtract the \(m=2\) contribution from the \(m=1\) contribution
in each of the two forests. These are the actual rank-two and rank-four
outer moments; the second is not discarded at an inner contraction.

## Separate ultraviolet poles and finite terms

The bare and proper-counterterm poles are

\[
\frac1{12\epsilon}
\left(\frac{\hat p^2}{p^2}-1\right)^2,
\qquad
-\frac1{12\epsilon}
\left[\frac{(\hat p^2)^2}{(p^2)^2}
-2\frac{\hat p^2}{p^2}+2\right].
\]

Their sum is the local \(-1/(12\epsilon)\). The bare finite term is

\[
-\frac16\left(\frac{\hat p^2}{p^2}-1\right)^2
 \log\frac{p^2}{\mu^2}
+\frac{10(\hat p^2)^2}{24(p^2)^2}
-\frac{17\hat p^2}{24p^2}+\frac{10}{24}.
\]

The proper-counterterm finite term is

\[
\frac1{12}\left[\frac{(\hat p^2)^2}{(p^2)^2}
-2\frac{\hat p^2}{p^2}+2\right]\log\frac{p^2}{\mu^2}
-\frac{19(\hat p^2)^2}{72(p^2)^2}
+\frac{32\hat p^2}{72p^2}-\frac{29}{72}.
\]

Their coefficients without external hatted factors therefore add as

\[
\left[-\frac16\log\frac{p^2}{\mu^2}+\frac5{12}\right]
+\left[\frac16\log\frac{p^2}{\mu^2}-\frac{29}{72}\right]
=\frac1{72}.
\]

There is no fermion finite restoring insertion in the stated one-loop
bulk normalization. The overall source counterterm is the opposite
local pole and has no independently assigned finite part.

Omitting the rank-four moment instead gives the pole
\(-1/(8\epsilon)\). The executable verifies this nonzero error
as a negative control.

## Infrared domain and scope

After exact meromorphic integration of the original inner fermion
self-energy, the outer radial powers are \(1-4\epsilon\) at
\(k=0\) and \(1-2\epsilon\) at \(k=-p\). The contracted
graph has power \(1-2\epsilon\) at both endpoints. Thus the
displayed reduced representations have a common interval
\(0<\operatorname{Re}\epsilon<1/2\), with no infrared pole at
\(\epsilon=0\). This is not an absolute-convergence claim for
the unsplit inner tensor numerator.

The calculation proves the complete scalar forest kernel at the stated
external momenta. It does not replace the separate original graph
census, establish a general external-momentum form factor, or supply
the remaining coefficients of the full \(Q_2\).

## Reproduction

```bash
python stage30/chiral_fermion_edge_integral_review.py --check
```

The certificate records all four separate forest moments, both
full hatted-momentum poles and finite terms, their exact local sum,
and the omitted-rank-four negative control.
