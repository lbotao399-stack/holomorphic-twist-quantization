# Every ordered derivative in the mass-quadratic completed-fermion pair

Use the original renormalizable superpotential

\[
W=\ell_i\phi^i+\frac12m_{ij}\phi^i\phi^j
 +\frac16y_{ijk}\phi^i\phi^j\phi^k.
\]

Keep the two source flavours \(i,j\) unsummed. For every pair of
ordered derivative words of lengths \(r,s\), the one-loop coefficient
with one holomorphic cubic coupling and exactly two mass factors is

\[
\boxed{
\begin{aligned}
&s_1\!\left[
\left\{D_{+\dot a_1}\cdots D_{+\dot a_r}
 (\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right\}
\left\{D_{+\dot b_1}\cdots D_{+\dot b_s}
 (\psi_+^j+i\sqrt2\bar F^{\ddagger j})\right\}
\right]_{g=0,\;\text{one }y,\;\text{two masses}}
\\[2pt]
&=-\frac{i\sqrt2\,r!s!}{16\pi^2(r+s+2)!}
\sum_{m,n,k}y_{kmn}
\left[
 (r+1)\bar m^{im}m_{jn}
 -(s+1)\bar m^{jm}m_{in}
 +(r-s)\bar m^{im}\bar m^{jn}
\right]
\\
&\hspace{1cm}\times
\partial_{+\dot a_1}\cdots\partial_{+\dot a_r}
\partial_{+\dot b_1}\cdots\partial_{+\dot b_s}\psi_+^k .
\end{aligned}}
\tag{1}
\]

Equation (1) is the local coefficient without an external hatted
tensor. The complete continued kernel, including its nonlocal hatted
term and every positive power of \(\epsilon\), is given in (9).
At zero gauge coupling the displayed covariant derivatives supply
their ordinary derivative terms. No connection term of positive gauge
degree is included in this coefficient.

The convention is strict original source poles, the calculated finite
bulk restoration, and zero additional homogeneous finite source or
partner terms. The output is the original physical \(\psi_+^k\).
It has no auxiliary-antifield completion.

## 1. Original classical partner and ordinary source graphs

The part of the classical partner with one mass is exactly

\[
\begin{aligned}
-i\sqrt2\sum_m\Bigl[&
\bar m^{im}
(\partial_{+\dot a_1}\cdots\partial_{+\dot a_r}\bar\phi_m)
\partial_{+\dot b_1}\cdots\partial_{+\dot b_s}
(\psi_+^j+i\sqrt2\bar F^{\ddagger j})
\\
&-\bar m^{jm}
(\partial_{+\dot b_1}\cdots\partial_{+\dot b_s}\bar\phi_m)
\partial_{+\dot a_1}\cdots\partial_{+\dot a_r}
(\psi_+^i+i\sqrt2\bar F^{\ddagger i})
\Bigr].
\end{aligned}
\tag{2}
\]

Each ordinary insertion in (2) is the previously calculated original
one-mass Majorana triangle. Its propagator and mass matrices are the
original continued matrices in
[q3_massive_source.md](q3_massive_source.md), including both mass
chiralities and every output spinor entry. The exact derivative
weights follow from the source momenta \(p-k,k\).

There is also an ordinary insertion of the two-fermion source itself.
The original species census must be checked before using (2). At this
coefficient, its only possible one-loop cycles have the two source
fermions, one Yukawa vertex with its scalar external, and two original
fermion mass vertices. Every scalar/auxiliary mass vertex and both
original auxiliary cubic vertices are included in the census; none can
close that cycle. The certificate enumerates all 160 cubic, bilinear,
and external-boson choices.

The remaining ordinary one-scalar insertion is zero for every word.
This is an open Clifford-tensor identity. After Gaussian integration,
each barred vector in its four-propagator numerator is either the
external barred momentum or one of the original derivative vectors
\(\sigma^\mu_{+\dot a}\). All source-derivative pairings vanish:

\[
\sum_{\mu=0}^{3}\sigma^\mu_{+\dot a}
\sigma_{\mu+\dot b}=0.
\tag{3}
\]

For the two original plus-spinor ends, the complete row and column
identities are

\[
\sum_{\mu=0}^{3}
 (\bar\gamma^\mu)_{+b}\sigma_{\mu+\dot a}=0,
\qquad
\sum_{\mu=0}^{3}
 (\bar\gamma^\mu C_4^{-1})_{b+}\sigma_{\mu+\dot a}=0.
\tag{4}
\]

All even barred words have at most four letters. The scalar part has
\((C_4^{-1})_{++}=0\). Every two-form containing a derivative vector
vanishes by (4); a two-form built from the single external momentum is
zero. Every four-form is zero because its vectors lie in the span of
that momentum and the two derivative vectors. Odd barred words have
the opposite original chirality at their ends. These statements hold
separately for every untouched hatted word, including arbitrary
external hatted momentum. The certificate checks all 91 even words
with generic four-component external momentum, as well as all four
null pairings in (3).

The original effective-action antibracket cannot add a mass-quadratic
term here. The required \(\bar F\) tadpole would contain an
antiscalar-antiscalar covariance. Keep the full original boson and
auxiliary Gaussian Hessian, ordered as
\((\phi,\bar F\mid\bar\phi,F)\). Its diagonal blocks and the
diagonal blocks of its exact inverse vanish. Thus that covariance is
zero for arbitrary noncommuting masses, with no auxiliary equation
used. The finite scalar bulk restoration has no \(\bar F\)
derivative. Original antifield vertices have a single dynamical leg
and cannot form another one-particle-irreducible cycle.

Consequently the full source Ward difference at the stated coefficient
is the negative of the ordinary insertion of (2). This conclusion uses
the actual ordinary source and auxiliary graphs, not a quantum
Leibniz assumption.

## 2. Complete nonlocal cancellation and exact integration

In the first term of (2), the ordinary source numerator is

\[
\sum_n y_{kmn}
\left[-\bar m^{jn}k^2
 +(m_{jn}+\bar m^{jn})\hat k^2\right]
\frac{1}{(k^2)^2(k-p)^2}.
\tag{5}
\]

Its original open hatted output row is retained. The full Majorana
matrix calculation of (5) includes all symmetric off-diagonal
barred/hatted momentum coefficients; no hatted output component is
closed into a trace.

For the first term in (5), the denominator reduces to a scalar bubble.
Its two source-word factors have exact beta integral

\[
\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)
\Gamma(r+1-\epsilon)\Gamma(s+1-\epsilon)}
{\Gamma(r+s+2-2\epsilon)}
\prod_{u=1}^{r}(ip_{+\dot a_u})
\prod_{v=1}^{s}(ip_{+\dot b_v}).
\tag{6}
\]

Equation (6) is symmetric under \(r\leftrightarrow s\).
The flavour coefficient
\(\sum_{m,n}y_{kmn}\bar m^{im}\bar m^{jn}\)
is symmetric under \(i\leftrightarrow j\). The two terms of
(2) therefore cancel this entire ordinary bubble before Laurent
expansion. Its pole, finite nonlocal part, and all higher
\(\epsilon\) coefficients cancel together.

For the hatted term in (5), give \((k-p)^2\) parameter \(x\)
and shift \(k\) by \(xp\). Every barred source-loop factor
must pair with another source derivative, and (3) makes that pairing
zero. The remaining parameter integral is exactly

\[
\begin{aligned}
\int_0^1 dx\,(1-x)^{r+1}x^s
\Bigl[&-\epsilon\Gamma(\epsilon)
\{x(1-x)p^2\}^{-\epsilon}
\\
&+x^2\hat p^2\Gamma(1+\epsilon)
\{x(1-x)p^2\}^{-1-\epsilon}\Bigr].
\end{aligned}
\tag{7}
\]

Using the beta integral, (7) equals

\[
(p^2)^{-\epsilon}
\frac{\Gamma(1+\epsilon)
\Gamma(r+1-\epsilon)\Gamma(s+1-\epsilon)}
{\Gamma(r+s+3-2\epsilon)}
\left[-(r+1-\epsilon)
 +(s+1-\epsilon)\frac{\hat p^2}{p^2}\right].
\tag{8}
\]

Combining both original source orders, the complete continued
one-loop kernel is

\[
\boxed{
\begin{aligned}
&\frac{i\sqrt2e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(1+\epsilon)
\Gamma(r+1-\epsilon)\Gamma(s+1-\epsilon)}
{\Gamma(r+s+3-2\epsilon)}
\sum_{m,n,k}y_{kmn}
\\
&\quad\times\Biggl\{
\bar m^{im}m_{jn}
 \left[-(r+1-\epsilon)
       +(s+1-\epsilon)\frac{\hat p^2}{p^2}\right]
\\
&\qquad-\bar m^{jm}m_{in}
 \left[-(s+1-\epsilon)
       +(r+1-\epsilon)\frac{\hat p^2}{p^2}\right]
\\
&\qquad+(s-r)\bar m^{im}\bar m^{jn}
 \left(1+\frac{\hat p^2}{p^2}\right)
\Biggr\}
\prod_{u=1}^{r}(ip_{+\dot a_u})
\prod_{v=1}^{s}(ip_{+\dot b_v})
\bigl(s_0^TC_{\widehat{\ }}\bigr)_{\hat a}
\psi_{+,\hat a}^k(p).
\end{aligned}}
\tag{9}
\]

Here the displayed \(s_0^TC_{\widehat{\ }}\) is the original
source row on the open hatted spinor index, as in the original mass
calculation. It has not been replaced by a trace. The term
\(\hat p^2/p^2\) is nonlocal continued data. It remains part
of (9) when the insertion is sewn into a higher-loop graph.

Taking the finite coefficient of (9) gives

\[
\begin{aligned}
&\frac{i\sqrt2\,r!s!}{16\pi^2(r+s+2)!}
\sum_{m,n,k}y_{kmn}
\Biggl\{
\bar m^{im}m_{jn}
 \left[-(r+1)+(s+1)\frac{\hat p^2}{p^2}\right]
\\
&\qquad-\bar m^{jm}m_{in}
 \left[-(s+1)+(r+1)\frac{\hat p^2}{p^2}\right]
 +(s-r)\bar m^{im}\bar m^{jn}
 \left(1+\frac{\hat p^2}{p^2}\right)
\Biggr\}
\\
&\quad\times
\prod_{u=1}^{r}(ip_{+\dot a_u})
\prod_{v=1}^{s}(ip_{+\dot b_v})
\bigl(s_0^TC_{\widehat{\ }}\bigr)_{\hat a}
\psi_{+,\hat a}^k(p).
\end{aligned}
\tag{10}
\]

Its polynomial term is (1); its hatted nonlocal term is displayed
explicitly in (10). No equation of motion removes either summand.

## 3. Independent original breaking calculation at one derivative

For one derivative on the first source factor, the local result is

\[
\begin{aligned}
&s_1\!\left[
\partial_{+\dot a}(\psi_+^i+i\sqrt2\bar F^{\ddagger i})
(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\right]
 _{g=0,\;\text{one }y,\;\text{two masses}}
\\
&=-\frac{i\sqrt2}{96\pi^2}\sum_{m,n,k}y_{kmn}
\left[2\bar m^{im}m_{jn}
 -\bar m^{jm}m_{in}+\bar m^{im}\bar m^{jn}\right]
\partial_{+\dot a}\psi_+^k.
\end{aligned}
\tag{11}
\]

The executable recomputes every original action-breaking family.
It retains both source derivative placements, both dotted indices,
all four output spinor entries, and all four external barred momentum
coordinates. The exact denominator expansion is kept through first
external degree, with angular ranks separated before taking the
finite limit.

For a derivative on the first factor, the nonzero coefficients are
as follows. The table entries multiply the original Fourier derivative
and \(\sqrt2/(16\pi^2)\).

| Original family | \(\sum y_{kmn}m_{im}\bar m^{jn}\) | \(\sum y_{kmn}\bar m^{im}m_{jn}\) | \(\sum y_{kmn}\bar m^{im}\bar m^{jn}\) |
| --- | ---: | ---: | ---: |
| Holomorphic mass breaking, holomorphic Yukawa, antiholomorphic mass | \(i/12\) | \(-i/4\) | \(0\) |
| Antiholomorphic mass breaking, holomorphic Yukawa, holomorphic mass | \(i/12\) | \(-i/12\) | \(0\) |
| Antiholomorphic mass breaking, holomorphic Yukawa, antiholomorphic mass | \(0\) | \(0\) | \(-i/6\) |
| All three cubic-fermion breaking families | \(0\) | \(0\) | \(0\) |
| Holomorphic mass breaking with holomorphic mass | \(0\) | \(0\) | \(0\) |
| Total | \(i/6\) | \(-i/3\) | \(-i/6\) |

Every family has zero ordinary pole at each separate angular rank.
Only the rank-four numerator survives. Consequently no cancellation
between unequal radial finite terms is assumed. The full hatted-word
reduction is the original primitive identity of
[chiral_completed_pair.md](chiral_completed_pair.md): all hatted
vectors in this local numerator are the same loop vector, while the
barred external Taylor tensor remains complete. This reduction is
not used in obtaining the unrestricted continued kernel (9).

The first-derivative result is therefore checked both by original
breaking graphs and by the complete ordinary source Ward recovery.

## 4. Exchange, translation, and antifield checks

Exchanging the two source factors sends
\((i,r,\dot a)\leftrightarrow(j,s,\dot b)\).
The entire expression (9) changes sign, as required for two odd
factors. At equal word lengths, the symmetric
\(\bar m\bar m\) term vanishes. At unequal word lengths it
is a calculated new coefficient, not an independent source choice.

Summing every placement of \(r+s\) total derivatives gives the
total derivative of the undifferentiated result. At the finite level,
the exact identity is

\[
\sum_{k=0}^{r+s}\binom{r+s}{k}
\frac{(k+1)!(r+s-k)!}{(r+s+2)!}=\frac12.
\tag{12}
\]

For clarity, (12) sums the first word length while holding its sum
with the second word length fixed. The proof of the full meromorphic
identity is the binomial identity inside (7), before integration.
The executable separately verifies the gamma-function recurrence
through total derivative degree eight.

Replacing a completed-source factor in (2) by its explicit
\(\bar F^\ddagger\) term leaves only one dynamical leg.
It supports no ordinary one-particle-irreducible loop. The source's
explicit antifield terms also have fewer than two dynamical legs;
the original auxiliary inverse excludes an additional tadpole.
Thus there is no output proportional to
\(\bar F^{\ddagger k}\) in this coefficient.

```bash
python stage30/chiral_completed_pair_derivatives.py --check
```

This calculation closes the stated one-Yukawa, mass-quadratic
coefficient for every ordered derivative word. Other mass and
coupling degrees, more external fields, positive gauge coupling,
and the jointly normalized full physical \(Q_1,Q_2,Q_3\) remain
separate calculations.
