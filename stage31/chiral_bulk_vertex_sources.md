# Four original two-loop chiral sources with bulk Yukawa triangles

This calculation completes classes 2, 3, 8 and 14 of the original
four-Yukawa census in [Stage 30](../stage30/chiral_two_loop_source.md).
The source is

\[
\bar\phi_i(\psi_+^j+i\sqrt2\bar F^{\ddagger j}).
\]

The scalar output has momentum zero. The fermion output has full
continued momentum \(p\), with \(p^2>0\). Every hatted momentum is
retained until its original integral is performed. The theory in this
packet is massless and has zero gauge coupling. The coupling degree is
\(y^3\bar y\).

The results are **ordinary source coefficients**, including their
strict proper forests. They are not a physical-supercharge identification.

## 1. Complete finite coefficients

The original plus-source row, already used in the preceding packets,
obeys \((s_+)_{\alpha}\Psi^{\ell\alpha}=\psi_+^\ell\).
It retains the original hatted source state. Its open index is not
contracted with a new output-state functional.

Class 2 gives

\[
\boxed{
\frac{1}{12(16\pi^2)^2}
\sum_{a,b,c,d}
\bar y^{abc}y_{\ell ia}y_{bdj}y_{cdk}
\left(1-\frac{\hat p^2}{p^2}\right)^2
\phi^k(0)\psi_+^\ell(p).
}
\tag{1}
\]

Class 14 gives

\[
\boxed{
\frac{1}{12(16\pi^2)^2}
\sum_{a,b,c,d}
\bar y^{abj}y_{\ell ic}y_{acd}y_{bdk}
\left(1-\frac{\hat p^2}{p^2}\right)^2
\phi^k(0)\psi_+^\ell(p).
}
\tag{2}
\]

Class 3 has a different full spinor tensor:

\[
\boxed{\begin{aligned}
&\frac{1}{(16\pi^2)^2}
\sum_{a,b,c,d}
\bar y^{\ell ab}y_{iac}y_{bcd}y_{djk}
\phi^k(0)
\left[
\frac{1+12\zeta(3)}{60}
+\left(\frac{\zeta(3)}5-\frac3{20}\right)
\frac{\hat p^2}{p^2}
\right]
\\[-2pt]
&\hspace{16mm}\times
\frac{(s_+)_{\alpha}
 (\widehat{\slashed p})^{\alpha}{}_{\beta}
 (\bar{\slashed p})^{\beta}{}_{\gamma}
 \Psi^{\ell\gamma}(p)}{p^2}.
\end{aligned}}
\tag{3}
\]

Class 8 gives

\[
\boxed{\begin{aligned}
&\frac{1}{(16\pi^2)^2}
\sum_{a,b,c,d}
\bar y^{abc}y_{\ell ad}y_{ibd}y_{cjk}
\phi^k(0)\psi_+^\ell(p)
\\[-2pt]
&\quad\times\left[
-\frac1{12}
+\left(\frac7{60}-\frac{3\zeta(3)}5\right)\frac{\hat p^2}{p^2}
+\left(\frac{\zeta(3)}5-\frac3{20}\right)
 \frac{(\hat p^2)^2}{(p^2)^2}
\right].
\end{aligned}}
\tag{4}
\]

Here \(\zeta(3)=\sum_{n=1}^{\infty}n^{-3}\). All Laurent pole
coefficients vanish in each complete graph class. Consequently the
finite answers (1)–(4) have no scale logarithm. The hat-free local
ordinary coefficients are respectively \(1/12,1/12,0,-1/12\);
the third entry has the nonzero full open tensor in (3).

## 2. Original Wick contractions and routing

All four classes have 96 labelled original Majorana contractions.
There are three holomorphic Yukawa vertices and one antiholomorphic
Yukawa vertex. Every contraction uses the original matrices

\[
\frac12 C_d\frac{1+\gamma_5}{2},
\qquad
-\frac12 C_d\frac{1-\gamma_5}{2},
\]

and propagator \(-i\slashed k C_d^{-1}/k^2\), together with the
original expansion factor \(1/3!\). The summed coefficient is
obtained from these factors and all original Wick signs.

Follow the unique fermion path from the original source to the
external fermion. For classes 2 and 14 the successive propagator
momenta are

\[
(k,\ell,\ell,k).
\]

The scalar output is at the middle vertex. The remaining scalar
propagators have momenta \(k+p\) and \(k-\ell\). The complete
denominator is

\[
(k^2)^2(\ell^2)^2(k+p)^2(k-\ell)^2.
\tag{5}
\]

The complete open numerator rows are

\[
\begin{array}{c|l}
\text{class}&\text{original summed numerator}\\ \hline
2&-s_+\widehat{\slashed k}\widehat{\slashed\ell}
                \bar{\slashed\ell}\bar{\slashed k}\\
14&-s_+\bar{\slashed k}\bar{\slashed\ell}
                \widehat{\slashed\ell}\widehat{\slashed k}.
\end{array}
\tag{6}
\]

For classes 3 and 8 the successive momenta are

\[
(k,k,\ell,\ell-k-p).
\]

The scalar output is at the first vertex after the source. The scalar
propagators again have momenta \(k+p\) and \(k-\ell\). Therefore

\[
(k^2)^2(k+p)^2\ell^2(k-\ell)^2(\ell-k-p)^2
\tag{7}
\]

is the complete denominator. The numerators are

\[
\begin{array}{c|l}
3&+\hat k^2 s_+\widehat{\slashed\ell}
                            \overline{\slashed{\ell-k-p}}\\
8&-s_+\widehat{\slashed k}\bar{\slashed k}\bar{\slashed\ell}
                            \widehat{\slashed{\ell-k-p}}.
\end{array}
\tag{8}
\]

The plus sign in the first line follows from
\(\widehat{\slashed k}^{,2}=-\hat k^2\). The second line can
equivalently be ordered as
\(-s_+\bar{\slashed k}\bar{\slashed\ell}
\widehat{\slashed k}\widehat{\slashed{\ell-k-p}}\), because
moving the first hatted slash across both barred slashes gives two
minus signs.

The source certificate reenumerates all 384 contractions. It derives
the unique fermion path, verifies the scalar chords and the proper
subgraph at the original labelled slots, and compares every open
matrix entry with (6),(8). It does this with one and three independent
hatted Clifford directions, two original source states each, for 16
complete class replays. All momenta in these tests have nonzero barred
and hatted components.

## 3. The proper ultraviolet counterterms vanish

Each class has exactly one proper ultraviolet candidate: the
one-loop triangle with two holomorphic Yukawa vertices and one
antiholomorphic Yukawa vertex. Its superficial degree is zero; its
external fields are \(\phi\Psi\Psi\).

The original chiral matrices make its two numerator slashes one
barred and one hatted slash. At the degree-zero Taylor term, its full
open loop-momentum tensor is

\[
\int\frac{d^{4-2\epsilon}\ell}{(2\pi)^{4-2\epsilon}}
\frac{\bar\ell_{\mu}\hat\ell_M}{(\ell^2)^3}
=
\frac{\bar g_{\mu\nu}\hat g_M{}^{\nu}}{4-2\epsilon}
\int\frac{d^{4-2\epsilon}\ell}{(2\pi)^{4-2\epsilon}}
\frac{1}{(\ell^2)^2}
=0.
\tag{9}
\]

Equation (9) is the local ultraviolet angular identity. The strict
counterterm is zero before sewing its open spinor indices to the
original cograph. The proper-subgraph forest is retained explicitly
with this zero counterterm.

This does **not** set the full triangle to zero. After Feynman
parameterization its mixed covariance is zero, whereas the product
of its barred and hatted shifted means is nonzero. The full tensor
is finite at nonexceptional external momenta and contains the hatted
external momentum of the subgraph. Those external momenta are
integrated loop momenta in (5),(7).

For example the repeated-momentum triangle in (5) is exactly

\[
\begin{aligned}
&\mu^{2\epsilon}e^{\gamma_E\epsilon}(4\pi)^{-\epsilon}
\int\frac{d^{4-2\epsilon}\ell}{(2\pi)^{4-2\epsilon}}
\frac{\hat\ell_M\bar\ell_{\mu}}
     {(\ell^2)^2(k-\ell)^2}
\\
&\quad=
\frac{\mu^{2\epsilon}e^{\gamma_E\epsilon}}{16\pi^2}
\frac{\Gamma(1+\epsilon)\Gamma(1-\epsilon)^2}
     {2\Gamma(2-2\epsilon)}
\frac{\hat k_M\bar k_{\mu}}{(k^2)^{1+\epsilon}}.
\end{aligned}
\tag{10}
\]

The zero local pole and the nonzero finite expression (10) are
different statements. Substituting the former for the latter would
incorrectly erase (1),(2).

## 4. Exact integration

The code retains \(\bar g_{\mu}{}^{\mu}=4\),
\(\hat g_M{}^M=-2\epsilon\) and all hatted momentum powers.
It solves the three rotational rank-four trace equations, expands
the exact tensor numerator in the five denominator polynomials, and
integrates each scalar term by exact dimensionally continued
identities. Every scalar reduction term and the complete normalized
Gamma rational functions are stored in
[the integral certificate](chiral_bulk_vertex_integrals.json).

For (5), the 46 scalar terms reduce to the single Gamma product
\(\Gamma(1+2\epsilon)\Gamma(1-\epsilon)^3/
\Gamma(1-3\epsilon)\). With the common factor
\(e^{2\gamma_E\epsilon}(\mu^2/p^2)^{2\epsilon}/(16\pi^2)^2\)
removed, the exact scalar coefficient is

\[
\frac{\Gamma(1+2\epsilon)\Gamma(1-\epsilon)^3}
     {\Gamma(1-3\epsilon)}
\frac{
2\left(1-\frac{\hat p^2}{p^2}\right)^2
+3\epsilon\frac{\hat p^2}{p^2}
-2\epsilon^2\left[
4\frac{(\hat p^2)^2}{(p^2)^2}-5\frac{\hat p^2}{p^2}+1\right]
}{
6(1+\epsilon)(2+\epsilon)(1-2\epsilon)
 (2-3\epsilon)(1-3\epsilon)}.
\tag{11}
\]

An independent calculation first uses (10) and then directly
integrates the complete outer \(\hat k^2\bar k^2\) tensor. The
two covariance, one covariance and zero covariance terms are all
kept. Their exact Gamma sum agrees with (11), before expanding in
\(\epsilon\).

For (7), put \(r=k-\ell\) only as a change of integration
variables. The denominator powers for
\(k^2,(k+p)^2,r^2,(r+p)^2,(k-r)^2\) are
\((2,1,1,1,1)\). Each numerator in (8) produces 60 scalar terms.
Their exact sum has the two Gamma products

\[
\frac{\Gamma(1+2\epsilon)\Gamma(1-\epsilon)^3}
     {\Gamma(1-3\epsilon)},
\qquad
\frac{\Gamma(1+\epsilon)^2\Gamma(1-\epsilon)^4}
     {\Gamma(1-2\epsilon)^2}.
\tag{12}
\]

The certificate gives every rational coefficient of (12). Their
\(1/\epsilon^3\), \(1/\epsilon^2\) and \(1/\epsilon\)
terms cancel exactly. The finite coefficients are (3),(4).

The sums are ordinary meromorphic dimensional integrals. Individual
terms introduced by scalar reduction can have infrared poles;
those poles are not used to define ultraviolet counterterms.

## 5. Infrared convergence and the forest prescription

The following entries are radial powers including the integration
measure. A single soft variable is integrable when its power is
greater than \(-1\). Two-variable corners use the joint radial
measure in \(8-4\epsilon\) dimensions.

| Original region | Classes 2,14 | Classes 3,8 |
|---|---:|---:|
| \(k=0\) | \(1-2\epsilon\) | \(1-2\epsilon\) |
| \(k=-p\) | \(1-2\epsilon\) | \(1-2\epsilon\) |
| \(\ell=0\) | \(1-2\epsilon\) | \(2-2\epsilon\) |
| \(k=\ell\) | \(1-2\epsilon\) | \(1-2\epsilon\) |
| \(\ell=k+p\) | regular | \(2-2\epsilon\) |
| \((k,\ell)=(0,0)\) | \(1-4\epsilon\) | \(2-4\epsilon\) |
| \((k,\ell)=(-p,0)\) | \(3-4\epsilon\) | \(3-4\epsilon\) |
| \((k,\ell)=(-p,-p)\) | \(3-4\epsilon\) | \(3-4\epsilon\) |
| \((k,\ell)=(0,p)\) | regular | \(4-4\epsilon\) |
| Proper triangle: \(\ell\) large, \(k\) fixed | \(-1-2\epsilon\) | \(-1-2\epsilon\) |
| \(k\) large, \(\ell\) fixed | \(-3-2\epsilon\) | \(-4-2\epsilon\) |
| Both large with \(k-\ell\) fixed | \(-3-2\epsilon\) | \(-2-2\epsilon\) |
| Overall ultraviolet | \(-1-4\epsilon\) | \(-1-4\epsilon\) |

All original integrals have a common absolute-convergence strip

\[
0<\operatorname{Re}\epsilon<\frac12.
\tag{13}
\]

The zero scalar-output momentum introduces no unresolved infrared
pole in the original tensor integrals. Their meromorphic
continuations from (13) define the displayed Laurent coefficients.
The proper ultraviolet counterterm is determined separately by
(9); it is not inferred from a cancellation among reduced poles.

The forest table for each class is

| Forest contribution | Exact result |
|---|---|
| Empty proper forest | The full ordinary amplitude (1), (2), (3), or (4) |
| One proper bulk Yukawa triangle | Zero strict pole counterterm times the original cograph |
| Overall source counterterm | Zero |

In the inherited fixed convention, scalar and fermion two-point
restoring insertions have the other census flavour tensors. A
finite four-scalar restoring vertex cannot form a one-particle-
irreducible graph with this bilinear source: its fermion has no
second fermion endpoint. The mixed Yukawa triangle has no local
ultraviolet tensor or local hat-free finite remainder. Its complete
finite continued tensor is already included above. Independent
finite source, partner and superpotential-coupling changes remain
zero in the specified convention.

## 6. Reproduction and scope

Run

```sh
python stage31/chiral_bulk_vertex_integrals.py --check
python stage31/chiral_bulk_vertex_sources.py --check
```

Both commands regenerate the exact certificates and compare their
bytes, failing on a discrepancy. The integral program checks the
three full kernels, all Laurent poles, and the independent exact
nested-bubble identity. The source program checks the entire
384-contraction Wick sum, all open matrix entries in the stated
Clifford realizations, routing, proper forests and infrared regions.

The four classes are ordinary-source entries in a particular
massless, zero-gauge-coupling census. Their actual classical
partners, composed lower-source operations, general two-output
momenta, arbitrary derivative words, and physical-supercharge
identification require their own calculations. None is inferred
from the ordinary finite numbers in (1)–(4).
