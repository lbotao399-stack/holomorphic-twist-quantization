# Both original two-loop proper-source triangle classes

The original input is
\(\bar\phi_i(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\).
This packet evaluates the two remaining classes with a proper source
triangle in the massless, zero-gauge-coupling, degree-\(y^3\bar y\)
ordinary census. The output scalar has momentum zero and the output
fermion has full continued momentum \(p\), with \(p^2>0\).
The original source row \(s_+\), its output Majorana column, and all
external hatted momentum remain.

The first complete finite ordinary insertion is

\[
\begin{aligned}
&\frac{\phi^k(0)}{(16\pi^2)^2}
\sum_{a,b,c,d}\bar y^{\ell ab}y_{icd}y_{acj}y_{bdk}
\frac{s_+\hat{\slashed p}\bar{\slashed p}\Psi^\ell(p)}{p^2}
\\
&\qquad\times\left[
\frac{12\zeta(3)-29}{60}
+\frac{12\zeta(3)-9}{60}\frac{\hat p^2}{p^2}\right].
\end{aligned}
\tag{1}
\]

Here \(\zeta(3)=\sum_{n=1}^{\infty}n^{-3}\).
Its proper source pole and its overall source pole are both zero.
The complete open hatted tensor in (1) is nevertheless nonzero.

The second complete finite ordinary insertion is

\[
\begin{aligned}
&\frac{\phi^k(0)\psi_+^\ell(p)}{(16\pi^2)^2}
\sum_{a,b,c,d}\bar y^{abj}y_{\ell ac}y_{ibd}y_{cdk}
\\
&\quad\times\left[
\frac1{24}
+\frac{\hat p^2}{2p^2}\log\frac{p^2}{\mu^2}
+\frac{24\zeta(3)-73}{60}\frac{\hat p^2}{p^2}
+\frac{12\zeta(3)-9}{60}\frac{(\hat p^2)^2}{(p^2)^2}
\right].
\end{aligned}
\tag{2}
\]

The second class has a nonzero proper source counterterm and a
remaining overall source counterterm. Both are included below.
The convention is the original action weight \(e^S\), strict
proper and overall source poles, the previously fixed finite bulk
restoration, and zero independent homogeneous finite source changes.
Equations (1),(2) are ordinary insertions, before the separate actual
partner, lower-source and physical-current matching.

## 1. Original labelled graphs and open numerators

These are classes 0 and 13 in the sorted sixteen-class four-Yukawa
pool of [Stage 30](../stage30/chiral_two_loop_source.md).
Each class has exactly 96 original labelled contractions, with
three holomorphic Yukawa vertices, one antiholomorphic Yukawa vertex,
and the interaction factor \(1/3!\). The original vertex matrices
are \(C_d(1+\gamma_5)/4\) and
\(-C_d(1-\gamma_5)/4\); the fermion propagator is
\(-i\slashed k C_d^{-1}/k^2\).

Follow the complete open fermion chain from the source to its output.
The four line momenta are

\[
k,\qquad\ell,\qquad\ell-k-p,\qquad\ell-k-p.
\]

The two scalar chords have momenta \(k+p\) and \(k-\ell\).
The scalar output is at the penultimate chain vertex. The complete
denominator is therefore

\[
k^2(k+p)^2\ell^2(k-\ell)^2[(\ell-k-p)^2]^2.
\tag{3}
\]

The source-adjacent vertex is holomorphic in the first class and
antiholomorphic in the second. Their exact summed open numerators are

\[
\begin{aligned}
&-s_+\hat{\slashed k}\hat{\slashed\ell}
      \widehat{\slashed{\ell-k-p}}
      \overline{\slashed{\ell-k-p}},
\\
&+\widehat{(\ell-k-p)}^{\,2}
  s_+\bar{\slashed k}\bar{\slashed\ell}.
\end{aligned}
\tag{4}
\]

The literal program re-enumerates every original slot matching,
retains every Majorana sign and vertex half, and checks every open
entry in four exact Clifford replays: one and three hatted directions,
each with two independent source states. The original dimension
dependence is derived analytically, without fitting those realizations.
The five vertex momentum balances are checked separately.

## 2. Full tensor integration

Set \(r=k-\ell\) only as a change of integration variables.
The five denominators
\(k^2,(k+p)^2,r^2,(r+p)^2,(k-r)^2\) have powers
\((1,1,1,2,1)\). Both numerator reductions have exactly sixty
scalar monomials in these five denominators.

The three invariant rank-four metric coefficients are determined
by their full trace equations. The trace matrix has diagonal
\((3-2\epsilon)^2\) and off-diagonal \(3-2\epsilon\).
The program solves and verifies all three equations before
contracting the barred and hatted factors, whose traces are
\(4\) and \(-2\epsilon\).

The first numerator in (4) retains three hatted slashes and one
barred slash. Its Clifford reduction has three metric terms and
a fully antisymmetric rank-three hatted term. The latter integrates
to zero: with only one external vector, every invariant rank-three
tensor contains a symmetric metric pair or repeated copies of that
vector. The three metric terms give the complete mixed tensor
\(\hat p_M\bar p_\mu\), and hence the open word in (1).
No external spinor is contracted to establish this result.

The second numerator has a scalar and a barred bivector. The
integrated bivector vanishes by the same one-vector tensor
classification; its complete scalar numerator is

\[
-\widehat{(\ell-k-p)}^{\,2}\,
 \bar k\cdot\bar\ell.
\tag{5}
\]

The exact total-derivative recurrence and Gaussian boundary integrals
are those independently checked in the
[primitive integral calculation](chiral_primitive_integrals.py).
Every integral is evaluated. The
[complete source-triangle certificate](chiral_source_triangle_sources.json)
records all 120 angular monomials and every rational coefficient of
the two normalized Gamma products

\[
\frac{\Gamma(1+2\epsilon)\Gamma(1-\epsilon)^3}
     {\Gamma(1-3\epsilon)},\qquad
\frac{\Gamma(1+\epsilon)^2\Gamma(1-\epsilon)^4}
     {\Gamma(1-2\epsilon)^2}.
\tag{6}
\]

Together with
\(e^{2\gamma_{\rm E}\epsilon}(\mu^2/p^2)^{2\epsilon}/(16\pi^2)^2\),
these are full meromorphic answers, including the positive epsilon
terms needed in subsequent loops. Their finite expansions give
(1),(2) after the following strict subtractions.

## 3. Actual proper source counterterms

Each graph has exactly one proper ultraviolet candidate: the source
and its first two Yukawa vertices. The superficial degree is zero.
The external subgraph species are a fermion and a scalar in class 0,
and a fermion and an antiscalar in class 13.

For class 0, the large inner momentum gives two hatted slashes.
Its scalar angular numerator carries \(-2\epsilon\), so the
coefficient of its simple pole is exactly zero. This does not remove
its finite continued triangle from (3),(4).

For class 13, hold the outer momentum \(\ell-k-p\) fixed and
take \(k\) large. The barred product gives
\(\bar{\slashed k}^{\,2}=-\bar k^2\).
The original two-Yukawa source normalization includes the four
fermion-slot choices, both halves, both propagator phases, and the
antiholomorphic minus:

\[
2^2\left(\frac12\right)^2(-i)^2(-1)=1.
\]

Thus the pole of the complete source triangle is
\(-1/(16\pi^2\epsilon)\) times its original source row and
two-Yukawa flavour tensor. Its strict counterterm has coefficient
\(+1/(16\pi^2\epsilon)\). This is a one-fermion source vertex;
no Majorana action half is introduced.

Sewing this counterterm into the actual remaining graph gives

\[
\begin{aligned}
&\frac1{16\pi^2\epsilon}
\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}\ell}{(2\pi)^{4-2\epsilon}}
\frac{\hat\ell^2}{(\ell^2)^2(\ell+p)^2}
\\
&=\frac{e^{\gamma_{\rm E}\epsilon}}{(16\pi^2)^2}
 \left(\frac{\mu^2}{p^2}\right)^\epsilon
 \frac{\Gamma(1+\epsilon)\Gamma(1-\epsilon)^2}
      {\Gamma(1-2\epsilon)}
 \frac{\hat p^2/p^2-1}{2\epsilon(1-2\epsilon)}.
\end{aligned}
\tag{7}
\]

The common flavour tensor and source row of (2) multiply (7).
The exact numerator in this cograph retains its hatted momentum.

## 4. Pole locality and complete finite coefficient

For class 13, the bare and strict proper-cograph poles are

\[
\frac{1-2\hat p^2/p^2}{4\epsilon},\qquad
\frac{\hat p^2/p^2-1}{2\epsilon}.
\]

Their sum is the local, momentum-independent pole

\[
\frac{1-2\hat p^2/p^2}{4\epsilon}
+\frac{\hat p^2/p^2-1}{2\epsilon}
=-\frac1{4\epsilon}.
\tag{8}
\]

The overall strict source counterterm is consequently

\[
+\frac1{4\epsilon(16\pi^2)^2}
\sum_{a,b,c,d}\bar y^{abj}y_{\ell ac}y_{ibd}y_{cdk}
\phi^k\psi_+^\ell.
\tag{9}
\]

All double and triple poles vanish. The complete bare finite coefficient
of the output in (2), with its common loop and flavour factors removed,
is

\[
\begin{aligned}
&\frac{25}{24}
+\left(\frac{\hat p^2}{p^2}-\frac12\right)\log\frac{p^2}{\mu^2}
+\frac{24\zeta(3)-133}{60}\frac{\hat p^2}{p^2}
+\frac{12\zeta(3)-9}{60}\frac{(\hat p^2)^2}{(p^2)^2}.
\end{aligned}
\tag{10}
\]

The complete finite coefficient of (7) is

\[
\left(\frac{\hat p^2}{p^2}-1\right)
\left(1-\frac12\log\frac{p^2}{\mu^2}\right).
\tag{11}
\]

Adding (10),(11) gives precisely (2). The overall counterterm (9)
has no finite part in the stated prescription.

No additional fixed finite bulk insertion has either flavour tensor
in (1),(2). Every quadratic scalar restoration has a double internal
index connection between two Yukawa factors; neither new flavour graph
has such a connection. A scalar quartic restoration has no fermion
endpoint and cannot give a one-particle irreducible graph with this
source and these outputs. The original pure-superpotential finite
Yukawa restoration is zero, as calculated in
[Stage 30](../stage30/q3_massive_superpotential.md).
Independent finite source changes are fixed to zero here.

## 5. Infrared domain and verification

The individual soft loci in the five-denominator routing are
\(k=0,k=-p,r=0,r=-p,k=r\). Their radial powers are respectively

\[
2-2\epsilon,\quad1-2\epsilon,\quad1-2\epsilon,
\quad1-2\epsilon,\quad2-2\epsilon.
\]

At the four overlapping corners \((k,r)=(0,0),(-p,-p),(0,-p),(-p,0)\),
the powers are

\[
3-4\epsilon,\quad2-4\epsilon,\quad4-4\epsilon,
\quad3-4\epsilon.
\]

The source-containing proper ultraviolet direction has power
\(-1-2\epsilon\); the other two proper loop directions have
powers at most \(-2-2\epsilon\). The joint ultraviolet power is
\(-1-4\epsilon\). Both original integrals and the nonzero cograph
have the common absolute-convergence strip

\[
0<\operatorname{Re}\epsilon<\frac12.
\]

Every scalar reduction is continued meromorphically from this full
integral. Separate artificial infrared poles are combined before
identifying the original local counterterm (9).

```bash
python stage31/chiral_source_triangle_sources.py --check
```

The certificate checks all 192 original contractions, all open matrix
entries, both actual proper source poles, the full trace system, every
finite and pole coefficient, momentum locality, and the stated soft
regions. These two ordinary classes do not by themselves give their
complete source Ward operation or the physical \(Q_2\).
