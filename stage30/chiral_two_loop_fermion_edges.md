# Four original two-loop fermion-edge source coefficients

The input is the original completed source

\[
\bar\phi_i(\psi_+^j+i\sqrt2\bar F^{\ddagger j}).
\]

The scalar output has momentum **zero**.  The other output has full
continued momentum \(p\), with \(p^2>0\) and independent barred
and hatted components.  At zero gauge coupling and zero masses,
the four original fermion-edge classes give the following ordinary
renormalized insertion:

\[
\boxed{\begin{aligned}
&R^{(2)}\!\left[
\bar\phi_i(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\right]
\big|_{\text{four fermion-edge classes},\,\phi(0)\psi(p)}
\\
&=\frac{\phi^k(0)\psi_+^\ell(p)}{(16\pi^2)^2}
\Bigg[
\sum_{a,b,r,s}y_{kja}y_{\ell ib}y_{ars}\bar y^{brs}
+\sum_{a,b,r,s}y_{kja}y_{\ell ib}\bar y^{ars}y_{brs}
\\[-2pt]
&\hspace{58pt}
+\sum_{a,n,r,s}y_{kan}y_{\ell in}y_{jrs}\bar y^{ars}
+\sum_{a,n,r,s}y_{kan}y_{\ell in}\bar y^{jrs}y_{ars}
\Bigg]
\\
&\quad\times
\left[
\frac1{72}
+\left(\frac{\hat p^2}{6p^2}
        -\frac{(\hat p^2)^2}{12(p^2)^2}\right)
 \log\frac{p^2}{\mu^2}
+\frac{11(\hat p^2)^2}{72(p^2)^2}
-\frac{19\hat p^2}{72p^2}
\right].
\end{aligned}}
\tag{1}
\]

Each of the four displayed flavour tensors has its own coefficient
\(+1/72\).  No flavour symmetry identifies them.  Equation (1)
retains the complete hatted momentum dependence at the stated
kinematics; it does not assert a general-momentum form factor or the
full \(Q_2\).

The convention is the original action weight \(e^S\), strict
source, partner, and proper bulk pole subtraction, the already fixed
one-loop finite bulk restoration, and zero independent homogeneous
finite source, partner, or superpotential-coupling changes.

## 1. Original contractions and four separate flavour orders

The complete census in `chiral_two_loop_source.json.gz` contains
exactly one ordinary topology/open-flavour class for each tensor in
(1).  Each class has 96 labelled contractions of the original source,
three holomorphic Yukawa vertices, and one antiholomorphic Yukawa
vertex.  The common interaction expansion factor is \(1/3!\).
Every original Yukawa vertex half and every Majorana reversal sign
is retained before combining the contractions.

The first two tensors insert the opposite-chirality fermion
self-energy on the fermion edge joining the two original holomorphic
source-triangle vertices.  The last two insert it on the original
source fermion edge.  In each case the two possible assignments of
the holomorphic and antiholomorphic inner vertex produce the two
separate flavour tensors shown in (1).

The edge-subgraph enumeration finds exactly one proper ultraviolet
subgraph in each class: that original fermion self-energy.  There
is no source-containing proper ultraviolet subgraph and no auxiliary
graph with the same open-flavour tensor.  Thus each proper forest
is either empty or contains the one fermion self-energy.

Route the three outer fermion propagators with momentum \(k\),
the inner fermion with momentum \(l\), the inner scalar with
momentum \(k-l\), and the outer scalar with momentum \(k+p\).
The original propagators are

\[
\frac1{k^2},\qquad -1,\qquad
-\frac{i\slashed k C_d^{-1}}{k^2},
\]

and the two original Yukawa blocks are
\(C_d(1+\gamma_5)/4\) and
\(-C_d(1-\gamma_5)/4\).  Summing the original contractions
gives, before integrating the inner loop,

\[
\begin{array}{c|c}
\text{first or third flavour tensor in (1)}
&+\hat k^2\,s_+\bar{\slashed l}\bar{\slashed k}\\[2pt]
\text{second or fourth flavour tensor in (1)}
&+\hat k^2\,s_+\bar{\slashed k}\bar{\slashed l}.
\end{array}
\tag{2}
\]

Here \(s_+\) is the original source row selecting
\(\psi_+\), including its original constant hatted spinor row.
It remains an open row throughout.  The two expressions in (2)
have different barred bivectors.  Their equality after integration
does not permit identifying their unintegrated matrices.

The inner hatted slash vanishes by the actual opposite-chirality
matrix product at its two Yukawa vertices.  The full outer hatted
slashes remain; they give the explicit \(\hat k^2\) in (2).
There is no closed fermion loop in these four classes and no trace
normalization on the open output.

The exact original vector bubble is

\[
\int\frac{d^{4-2\epsilon}l}{(2\pi)^{4-2\epsilon}}
\frac{l_\mu}{l^2(k-l)^2}
=\frac{k_\mu}{2}
\int\frac{d^{4-2\epsilon}l}{(2\pi)^{4-2\epsilon}}
\frac1{l^2(k-l)^2}.
\tag{3}
\]

Using the original negative Clifford convention
\(\bar{\slashed k}^{\,2}=-\bar k^2\), either row in (2)
therefore gives

\[
-\frac12\hat k^2\bar k^2\,s_+
\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{k^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
 {\Gamma(2-2\epsilon)}.
\tag{4}
\]

The executable independently re-enumerates all 384 original
matchings.  For each of the four classes it replays every independent
inner momentum component in one- and three-hat Clifford realizations,
with two original constant states, and compares every open output
entry with (2).  The exact vector integration (3) and the complete
word at \(l=k\) are checked separately.  No external spinor or
external hatted momentum condition is imposed.

## 2. Exact tensor integration and proper subtraction

The bare outer integral from (4) is

\[
-\frac12\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{\hat k^2\bar k^2}
 {(k^2)^3(k+p)^2}
\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{k^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
 {\Gamma(2-2\epsilon)}.
\tag{5}
\]

The original strict fermion self-energy counterterm replaces the
last bubble coefficient by \(-1/\epsilon\), so its contracted
source graph is

\[
\frac1{32\pi^2\epsilon}
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{\hat k^2\bar k^2}{(k^2)^3(k+p)^2}.
\tag{6}
\]

The fixed one-loop fermion finite restoring counterterm is zero.
All nonzero kinetic restoring terms of `chiral_quadratic.md` are
scalar terms and have other open-flavour assignments in this source
census.

To integrate (5),(6), retain the identity

\[
\hat k^2\bar k^2=\hat k^2 k^2-(\hat k^2)^2.
\tag{7}
\]

After shifting \(k=l-xp\), the even rank-four numerator is

\[
(\hat l^2)^2
+2x^2\hat p^2\hat l^2
+4x^2(\hat l\mathbin\cdot\hat p)^2
+x^4(\hat p^2)^2.
\tag{8}
\]

The complete Gaussian coefficients of its first, second, and third
terms are \((-2\epsilon)(2-2\epsilon)/4\),
\(-2\epsilon/2\), and \(1/2\), respectively.  Applying
their exact beta integrals, the bare answer (5) equals

\[
\begin{aligned}
&\frac{e^{2\gamma_{\rm E}\epsilon}}{(16\pi^2)^2}
\left(\frac{\mu^2}{p^2}\right)^{2\epsilon}
\frac{\Gamma(1+2\epsilon)\Gamma(1-\epsilon)^3}
 {2\epsilon^2(1-2\epsilon)(1-3\epsilon)\Gamma(1-3\epsilon)}
\\
&\quad\times
\frac{\epsilon}{3(1+\epsilon)(2+\epsilon)(3\epsilon-2)}
\left[
2(\epsilon^2-1)
+(4-3\epsilon-10\epsilon^2)\frac{\hat p^2}{p^2}
+(8\epsilon^2-2)\frac{(\hat p^2)^2}{(p^2)^2}
\right].
\end{aligned}
\tag{9}
\]

The strict contracted graph (6) equals

\[
\begin{aligned}
&\frac{e^{\gamma_{\rm E}\epsilon}}{(16\pi^2)^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(1+\epsilon)\Gamma(1-\epsilon)^2}
 {\epsilon(1-2\epsilon)\Gamma(1-2\epsilon)}
\\
&\quad\times\frac1{8(3-2\epsilon)}
\left[
\epsilon^2+\epsilon-4
+(4-2\epsilon^2)\frac{\hat p^2}{p^2}
+(\epsilon^2-\epsilon-2)\frac{(\hat p^2)^2}{(p^2)^2}
\right].
\end{aligned}
\tag{10}
\]

These meromorphic expressions retain every positive power of
\(\epsilon\) needed when the open source is sewn further.

The separate simple poles, in units \((16\pi^2)^{-2}\), are

\[
\frac1{12\epsilon}
\left(\frac{\hat p^2}{p^2}-1\right)^2,
\qquad
-\frac1{12\epsilon}
\left[\frac{(\hat p^2)^2}{(p^2)^2}
-2\frac{\hat p^2}{p^2}+2\right].
\tag{11}
\]

Their sum is the local \(-1/(12\epsilon)\).  No double pole
or nonlocal hatted pole remains.  The overall strict source
counterterm is consequently \(+1/(12\epsilon)\) times
**each** displayed flavour tensor and \(\phi^k\psi_+^\ell\),
in the same loop units.  Its finite part is zero by the prescribed
strict convention.  The finite part of (9)+(10) is exactly (1).

## 3. Exceptional-momentum infrared check

The zero scalar-output momentum is retained explicitly.  Before the
inner integration, the denominator is

\[
(k^2)^3(k+p)^2\,l^2(k-l)^2,
\tag{12}
\]

and (2) has numerator degree three in \(k\) and one in
\(l\).  A radial integration is convergent when its radial
power is greater than \(-1\).

| Soft region | Radial power |
|---|---:|
| \(k\to0\), with the inner momentum away from its endpoints | \(-2\epsilon\) |
| \(k,l\to0\) together | \(1-4\epsilon\) |
| \(l\to0\), with \(k\ne0\) | \(2-2\epsilon\) |
| \(l\to k\), with \(k\ne0\) | \(1-2\epsilon\) |
| \(k+p\to0\) | \(1-2\epsilon\) |
| Either soft endpoint of the strict cograph | \(1-2\epsilon\) |

All these regions are integrable near \(\epsilon=0\), in the
common open strip \(0<\operatorname{Re}\epsilon<1/2\).
There is no exceptional-momentum infrared pole at zero epsilon.
The original unsplit inner vector integral has a superficial linear
ultraviolet divergence and is defined meromorphically before (3).
The stated common strip concerns the soft regions and the exact
reduced Gamma representation; it is not an assertion of absolute
convergence of that unsplit ultraviolet integral.  The source pole
in (11) is ultraviolet.

## 4. The actual source Ward and lower-operation audit

The exact second-order source recovery is

\[
\begin{aligned}
s_2\mathcal O={}&(\Gamma^{(2)},\mathcal O)
+(\Gamma^{(1)},R^{(1)}\mathcal O)
+(S,R^{(2)}\mathcal O)\\
&-R^{(1)}s_1\mathcal O-R^{(2)}s_0\mathcal O.
\end{aligned}
\tag{13}
\]

The actual classical partner is

\[
-\frac{i\sqrt2}{2}\sum_{m,n}\bar y^{jmn}
\bar\phi_i\bar\phi_m\bar\phi_n.
\tag{14}
\]

The complete original species and flavour census excludes all four
tensors in (1) from both its \(\phi F\) and two-fermion
ordinary two-loop outputs.  This exclusion is checked by complete
dummy-index canonicalization; in particular, the fourth tensor is
not excluded merely because the fixed \(j\) occurs in its barred
Yukawa factor.  Its full contraction pattern is compared with all
six actual two-fermion partner classes.

The calculated lower source operation has \(\phi F\),
\(\psi_+\psi_-\), and \(\bar\phi F\) outputs.  Its
original one-loop insertion classes are retained and their flavour
coefficients are composed before comparison with (1).  None of the
four tensors occurs.  The continuing one-field evanescent source
pole has one dynamical leg, hence produces a bridge in a larger
connected insertion; it has no missing one-particle-irreducible
contribution to these classes.

The direct bulk bracket retains the source's explicit
\(\bar\phi_i\), so it cannot give \(\phi F\) or two
fermions.  The gaugeless original supersymmetry-antifield vertices,
and the explicit completed-source antifield term, have one dynamical
leg and no one-particle-irreducible loop insertion.  The complete
proper bulk effect which survives is exactly the original fermion
self-energy and its strict counterterm in (4),(6).

Thus, after this separate audit, the local coefficient without
external hatted tensors supplied by the four classes to (13) is

\[
\boxed{\begin{aligned}
&\frac{i\sqrt2}{72(16\pi^2)^2}
\Bigg[
\sum_{a,b,r,s}y_{kja}y_{\ell ib}y_{ars}\bar y^{brs}
+\sum_{a,b,r,s}y_{kja}y_{\ell ib}\bar y^{ars}y_{brs}
\\[-2pt]
&\hspace{50pt}
+\sum_{a,n,r,s}y_{kan}y_{\ell in}y_{jrs}\bar y^{ars}
+\sum_{a,n,r,s}y_{kan}y_{\ell in}\bar y^{jrs}y_{ars}
\Bigg]
\\
&\quad\times
\left[\phi^k(0)F^\ell(p)
+\psi_+^\ell(p)\psi_-^k(0)\right].
\end{aligned}}
\tag{15}
\]

The fermion order follows from
\(Q_0\phi^k=-i\sqrt2\psi_-^k\) and
\(Q_0\psi_+^\ell=i\sqrt2F^\ell\).  There is no extra
identical-fermion half, no auxiliary equation of motion, and no
output antifield completion.  Equation (15) is an isolated recovered
contribution at the evaluated momentum configuration.  The other
two-loop source classes, their genuine partner and lower-operation
terms, and nonzero scalar-output momentum remain separate.

## 5. Exact replay

```
python stage30/chiral_two_loop_fermion_edges.py --check
```

The compressed certificate records all four open-flavour tensors,
their actual original graph and proper-subgraph data, the complete
partner and composed lower-operation comparisons, independent
rank-two and rank-four Gamma integrations, every Laurent
coefficient, the infrared powers, and 28 full open-matrix replays.
The original 384 labelled contractions are replayed in each
appropriate momentum/component test, with all output entries kept.
