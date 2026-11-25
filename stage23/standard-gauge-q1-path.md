# Exact one-loop comparison on the entire standard-to-split gauge path

This calculation uses the conventions and four closed letters of
[`stage12/entries.py`](../stage12/entries.py), with no change of normalization.
The variables `q0,...,q3`, `b0,...,b3`, `c0,...,c3` are its existing loop and
external momentum components. Its letters `c`, `b`, `g`, `be` label the
minimal representatives of the gauge ghost, gauge antifield, antichiral
scalar and matter antifield. The common amplitude factor is the existing
`1/(16 pi^2)`. These engine coordinates are not silently identified with the
different manuscript coordinates; the direct manuscript-action check is a
separate certificate in this directory.

## 1. Why three exact values prove a whole segment

Keep the physical interaction, the operator insertion, the Laplacian, the
marked heat kernel and the external projection fixed. On either affine
segment of the gauge path of Stage 19, each ordinary propagator is affine in
the path parameter. Each marked one-loop triangle contains exactly two
ordinary propagators. Its numerator, the integrated local part and the
power-divergent part therefore have degree at most two in that parameter.

For each of these answers, denoted by the existing defect symbol
$\Theta$, the identity is

$$
\Theta_t
=\Theta_0
+t\bigl(4\Theta_{1/2}-3\Theta_0-\Theta_1\bigr)
+t^2\bigl(2\Theta_0-4\Theta_{1/2}+2\Theta_1\bigr).
$$

This is a polynomial identity, not an inference from numerical samples.
The script separately computes the three coefficients over the Gaussian
rationals and the formal coefficient of $\log(3/2)$.

For every one of the 16 ordered pairs of closed letters, both nonconstant
coefficients vanish after the Stage 12 class projection, and the constant
coefficient equals the independently calculated direct holomorphic answer.
The statement holds for every point of both segments
$G_0\to G_{\mathrm{mid}}$ and
$G_{\mathrm{mid}}\to G_{\mathrm{split}}$.

## 2. A full component output, with its exact homotopy witness

For the ordered `b,b` insertion, the script also retains all physical field
and antifield outputs and all eight independent external momentum
components. It records the coefficients of each segment polynomial, rather
than only recording whether projected answers agree.

The two-output tensor homotopy is exactly the one already used in Stage 12:

$$
h^{(2)}
=\frac12\bigl(h_1+h_2+\Pi_1h_2+h_1\Pi_2\bigr).
$$

The script verifies, coefficient by coefficient in the path parameter and
separately for the rational, $\log(3/2)$, and $1/\varepsilon$ parts,

$$
Q_{\mathrm{lin}}\Theta_t=0,
\qquad
\Theta_t
=\Pi_1\Pi_2\Theta_t
+Q_{\mathrm{lin}}h^{(2)}\Theta_t.
$$

The JSON contains the entire sparse raw coefficient, its
$\Pi_1\Pi_2$ projection and its $h^{(2)}$ primitive. In the standard
gauge the finite `b,b` answer has 34 rational components and 30 components
carrying $\log(3/2)$. A reader can reconstruct it as an actual original
engine Wick calculation, including the terms that disappear from the
holomorphic-letter class. In this output the quadratic path coefficients
actually vanish, the full retained projections are constant on both
segments, and every power-divergent coefficient vanishes. Hence, for this
entire unprojected triangle channel, the stronger identity holds:

$$
\Theta_t-\Theta_0
=Q_{\mathrm{lin}}h^{(2)}(\Theta_t-\Theta_0)
$$

on either segment. The exact primitive has 24 rational and 24 logarithmic
field components on the first segment, and 16 of each on the second.
These are the coefficients of the path parameter; their complete momentum
polynomials are included in the JSON.

Projection to the full retained Dolbeault complex is distinct from
projection to its zero-form holomorphic-jet class. The script checks both
operations in their proper order. It does not assume that every raw
difference along the gauge path has zero $\Pi_1\Pi_2$ projection. Nor does
it identify a $Q_{\mathrm{lin}}$-exact term with a BRST-exact physical
operator. For the full physical interpretation one needs the operator
matching and quantum section in
[`physical-shortcut-theorem.md`](physical-shortcut-theorem.md).

## 3. The integration formulas are exact

The numerical midpoint checker in the historical Stage 12 entry point is
not called. The new certificate uses only its closed-form integral
functions. Here is their analytic justification.

With the existing proper-time integral notation $H(i,j,m)$, shift the two
proper times by one and expand their integer powers. For every nonnegative
integer $a,b$ and $m>a+b+2$,

$$
\begin{aligned}
\int_0^\infty\!du\int_0^\infty\!dv\,
\frac{u^av^b}{(c+u+v)^m}
&=\frac1{(m-1)!}
\int_0^\infty\!d\lambda\,
\lambda^{m-1}e^{-c\lambda}
\frac{a!}{\lambda^{a+1}}
\frac{b!}{\lambda^{b+1}}\\
&=\frac{a!b!(m-a-b-3)!}
{(m-1)!\,c^{m-a-b-2}}.
\end{aligned}
$$

Consequently, with $i+j\le m-3$,

$$
H(i,j,m)
=\frac1{(m-1)!}
\sum_{k=0}^{i}\sum_{l=0}^{j}
\frac{i!j!}{k!l!}
\frac{(m-3-i-j+k+l)!}
{3^{m-2-i-j+k+l}}.
$$

For the subtracted integral $J(i,j)$, where $m=i+j+2$, the leading
term is obtained from

$$
\int_0^\infty\frac{e^{-3\lambda}-e^{-2\lambda}}{\lambda}\,d\lambda
=-\int_2^3dc\int_0^\infty e^{-c\lambda}\,d\lambda
=-\int_2^3\frac{dc}{c}
=-\log\frac32.
$$

The remaining terms have positive integer powers of $\lambda$, so the
same Gamma integral gives

$$
J(i,j)
=\frac{i!j!}{(i+j+1)!}
\left[
-\log\frac32
+\sum_{\substack{0\le k\le i,\ 0\le l\le j\\k+l>0}}
\frac{(k+l-1)!}{k!l!}
\left(\frac1{3^{k+l}}-\frac1{2^{k+l}}\right)
\right].
$$

The $1/\varepsilon$ coefficients use the convergent $H$ formula with
the two bases 3 and 2. Thus every coefficient entering the certificate is
an exact rational number or an exact rational multiple of
$\log(3/2)$.

## 4. Reproduction and scope

From the repository root:

```bash
python -u stage23/standard_gauge_q1_path.py > stage23/standard_gauge_q1_path.log 2>&1
```

The output is
[`standard_gauge_q1_path.json`](standard_gauge_q1_path.json).
This is a complete coefficient certificate for the stated one-loop
triangle channels. It is not a substitute for the separate colour sum,
higher-point operator contact terms, or the all-order local-source
comparison theorem. Its advance over Stage 19 is the exact whole-path
identity and the explicit unprojected component witnesses.
