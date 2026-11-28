# An integrated original two-loop chiral source coefficient

For the original source

\[
\bar\phi_i(\psi_+^j+i\sqrt2\bar F^{\ddagger j}),
\]

this calculation enumerates the complete original massless,
zero-gauge-coupling graph families at total Yukawa degree four and
integrates one open-flavour coefficient.  The scalar output has
momentum **zero**, and the other output has arbitrary full continued
momentum \(p\), with \(p^2>0\).  This is an explicit kinematic
restriction.  The hatted component of \(p\) remains independent.

The strictly renormalized **ordinary** source coefficient in the
specified flavour tensor is

\[
\boxed{\begin{aligned}
&R^{(2)}\!\left[
\bar\phi_i(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\right]
\big|_{\text{displayed flavour tensor},\,\phi(0)\psi(p)}
\\
&=\frac1{(16\pi^2)^2}
\sum_{a,n,r,s}
y_{kjn}y_{\ell an}y_{irs}\bar y^{ars}\,
\phi^k(0)
\Bigg[
\frac1{27}
+\left(\frac{11\hat p^2}{36p^2}
       -\frac{(\hat p^2)^2}{36(p^2)^2}\right)
 \log\frac{p^2}{\mu^2}
+\frac{(\hat p^2)^2}{24(p^2)^2}
-\frac{65\hat p^2}{72p^2}
\Bigg]\psi_+^\ell(p).
\end{aligned}}
\tag{1}
\]

The finite local coefficient without external hatted tensors is
\(+1/27\).  This number first belongs to the ordinary insertion
\(R^{(2)}\).  Section 6 separately audits its use in the source
Ward identity and identifies the corresponding \(\phi F\) and
ordered two-fermion contribution.  Equation (1) is not the full
two-loop form factor or the full \(Q_2\).

The convention is the original action weight \(e^S\), strict
original source and partner poles, the previously calculated finite
bulk restoration, and zero independent homogeneous finite source,
partner, or superpotential-coupling changes.  All original auxiliary
fields, Majorana reversal signs, and hatted output rows are retained.

## 1. Complete original graph census

The four original action vertices have species

\[
\begin{array}{c|c}
\text{vertex}&\text{original fields}\\ \hline
\text{holomorphic Yukawa}&\phi\Psi\Psi\\
\text{antiholomorphic Yukawa}&\bar\phi\Psi\Psi\\
\text{holomorphic auxiliary}&F\phi\phi\\
\text{antiholomorphic auxiliary}&\bar F\bar\phi\bar\phi.
\end{array}
\tag{2}
\]

The two Yukawa matrices remain
\(C_d(1+\gamma_5)/2\) and
\(-C_d(1-\gamma_5)/2\), with the original vertex halves.
The propagators are \(1/k^2\), \(-1\), and
\(-i\slashed kC_d^{-1}/k^2\).  A graph is kept precisely when
it is connected and remains connected after deletion of any internal
propagator.  No chirality rule is used to remove a Majorana pairing
from this species census.

For the ordinary \(\phi^k\Psi^\ell\) output, scalar and
auxiliary species balance leaves only total degree
\(y^3\bar y\), with two original vertex pools:

| Four original action vertices | Disconnected | Connected, reducible | One-particle irreducible | Topology and open-flavour classes |
|---|---:|---:|---:|---:|
| Three holomorphic Yukawa, one antiholomorphic Yukawa | 1062 | 3168 | 1440 | 16 |
| Two holomorphic Yukawa, one auxiliary vertex of each chirality | 108 | 188 | 64 | 2 |

All slots are labelled before counting.  The first pool has the
original expansion factor \(1/3!\), and the second \(1/2!\),
in addition to all original vertex halves.  The counts alone are
not amplitude weights.  The exact Wick signs, open-flavour factors,
representative slot matchings, and all proper ultraviolet candidates
are stored in the certificate.

The source/action-breaking census is independently performed with
the original cubic-fermion breaking, holomorphic scalar-derivative
breaking, and antiholomorphic scalar-derivative breaking.  The
nonzero one-particle-irreducible counts are

| Original breaking insertion | Three additional original action vertices | \(\phi F\) matchings | Two-Majorana matchings |
|---|---|---:|---:|
| Holomorphic three-fermion | Holomorphic Yukawa, antiholomorphic Yukawa, holomorphic auxiliary | 72 | 0 |
| Holomorphic three-fermion | Two holomorphic Yukawa, antiholomorphic Yukawa | 0 | 4608 |
| Holomorphic three-fermion | Holomorphic Yukawa, holomorphic auxiliary, antiholomorphic auxiliary | 0 | 96 |
| Holomorphic scalar-derivative | Holomorphic Yukawa, antiholomorphic Yukawa, holomorphic auxiliary | 72 | 0 |
| Holomorphic scalar-derivative | Two holomorphic auxiliary, antiholomorphic auxiliary | 64 | 0 |
| Holomorphic scalar-derivative | Two holomorphic Yukawa, antiholomorphic Yukawa | 0 | 992 |
| Holomorphic scalar-derivative | Holomorphic Yukawa, holomorphic auxiliary, antiholomorphic auxiliary | 0 | 48 |
| Antiholomorphic scalar-derivative | Two holomorphic Yukawa, holomorphic auxiliary | 64 | 0 |
| Antiholomorphic scalar-derivative | Three holomorphic Yukawa | 0 | 1536 |

Thus the raw \(\phi F\) census has 272 matchings in 18
topology/flavour classes, and the two-Majorana census has 7280
matchings in 147 classes.  The latter retains both complete output
spinors.  These are census data; the remaining classes have not been
assigned integrals by this table.

A superficially divergent candidate is not automatically a nonzero
counterterm.  The census retains source-containing triangles, bulk
three-point candidates, scalar and fermion self-energies, and the
genuine two-loop graphs with no proper ultraviolet candidate.  Their
actual tensor poles must be evaluated before a forest contraction.

## 2. The selected complete open-flavour class

Among all ordinary classes, precisely two have the tensor

\[
\sum_{a,n,r,s}y_{kjn}y_{\ell an}y_{irs}\bar y^{ars}.
\tag{3}
\]

The first consists of 48 labelled contractions.  Insert the full
original mixed scalar self-energy on the scalar edge of the
one-loop pure-holomorphic source triangle.  The second consists of
32 contractions with the original auxiliary/scalar self-energy on
the same edge.  Its inner loop is exactly

\[
-\int\frac{d^{4-2\epsilon}l}{(2\pi)^{4-2\epsilon}}
\frac1{(l-q)^2}=0
\tag{4}
\]

in the original massless dimensional prescription.  No auxiliary
field is eliminated to obtain (4).

For the nonzero class, route the two outer fermion propagators with
momentum \(k\), and the scalar edge with momentum \(k+p\).
The complete original outer open word is

\[
-s_0^TC_{\widehat{\ }}
(\hat k_M\Gamma^M)(\hat k_N\Gamma^N)
=\hat k^2s_0^TC_{\widehat{\ }}.
\tag{5}
\]

This is an exact full Clifford identity.  Its output row remains
open; it is not replaced by a trace.  The original inner
Majorana loop, with momenta \(l,k+p-l\), gives
\(-\bar l\cdot\overline{k+p-l}\).  Hence all 48 literal
contractions, with their \(1/3!\) and four vertex halves, give

\[
-\hat k^2\,
\bar l\cdot\overline{k+p-l}\;s_0^TC_{\widehat{\ }}.
\tag{6}
\]

The executable independently replays (6) with one and three hatted
Clifford directions and two original constant states.  It compares
every output row entry.  The normalization \(\operatorname{Tr}1=4\)
is applied only to the genuine closed Majorana loop.  No open output
row is normalized or traced.  The continued dimension dependence is
derived analytically below, not fitted to these matrix realizations.

The edge-subgraph census gives exactly one proper ultraviolet
subgraph: the full mixed scalar self-energy.  The two proper forests
are therefore the empty forest and that scalar subgraph.  There is
no proper source divergence in this selected class.

## 3. The full inner tensor and exact outer integration

The calculated inner amplitude, its strict counterterm, and its
finite restoring insertion are respectively

\[
\begin{aligned}
&-\sum_{r,s}y_{irs}\bar y^{ars}
\frac{(3-\epsilon)q^2-(1-\epsilon)\hat q^2}{2(3-2\epsilon)}
\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{q^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)},
\\
&\frac{\sum_{r,s}y_{irs}\bar y^{ars}}{16\pi^2\epsilon}
\left(\frac{q^2}{2}-\frac{\hat q^2}{6}\right),
\qquad
\frac{\sum_{r,s}y_{irs}\bar y^{ars}}{96\pi^2}
(q^2-\hat q^2).
\end{aligned}
\tag{7}
\]

Here \(q=k+p\), so its hatted momentum is an outer loop
variable.  It cannot be set to zero before sewing.

The two exact nested outer ratios needed for (7) are

\[
\begin{aligned}
&\frac{\displaystyle\int d^{4-2\epsilon}k\,
 \frac{\hat k^2}{(k^2)^2[(k+p)^2]^{1+\epsilon}}}
 {\displaystyle\int d^{4-2\epsilon}k\,
 \frac1{k^2[(k+p)^2]^{1+\epsilon}}}
\\
&\qquad=
\frac{\epsilon}{2-3\epsilon}
\left[-(1-2\epsilon)
 +2(1-\epsilon)\frac{\hat p^2}{p^2}\right],
\\[4pt]
&\frac{\displaystyle\int d^{4-2\epsilon}k\,
 \frac{\hat k^2\widehat{(k+p)}^{\,2}}
 {(k^2)^2[(k+p)^2]^{2+\epsilon}}}
 {\displaystyle\int d^{4-2\epsilon}k\,
 \frac1{k^2[(k+p)^2]^{1+\epsilon}}}
\\
&\qquad=
\frac{\epsilon}{3(1+\epsilon)(2-3\epsilon)}
\left[-(1-\epsilon)(1-2\epsilon)
 -2(2-5\epsilon^2)\frac{\hat p^2}{p^2}
 +2(1-4\epsilon^2)\frac{(\hat p^2)^2}{(p^2)^2}\right].
\end{aligned}
\tag{8}
\]

For the strict and restoring cographs, the corresponding ratios are

\[
\begin{aligned}
&\frac{\displaystyle\int d^{4-2\epsilon}k\,
 \frac{\hat k^2}{(k^2)^2(k+p)^2}}
 {\displaystyle\int d^{4-2\epsilon}k\,
 \frac1{k^2(k+p)^2}}
=\frac\epsilon2\left(\frac{\hat p^2}{p^2}-1\right),
\\[4pt]
&\frac{\displaystyle\int d^{4-2\epsilon}k\,
 \frac{\hat k^2\widehat{(k+p)}^{\,2}}
 {(k^2)^2[(k+p)^2]^2}}
 {\displaystyle\int d^{4-2\epsilon}k\,
 \frac1{k^2(k+p)^2}}
\\
&\qquad=
\frac{\epsilon}{2(3-2\epsilon)}
\left[-(1-\epsilon)^2
 -2(1+\epsilon-\epsilon^2)\frac{\hat p^2}{p^2}
 +(1-\epsilon^2)\frac{(\hat p^2)^2}{(p^2)^2}\right].
\end{aligned}
\tag{9}
\]

To derive the second ratios, shift \(k=l-xp\).  The exact
even numerator of the product of hatted squares is

\[
(\hat l^2)^2
 +[x^2+(1-x)^2]\hat p^2\hat l^2
 -4x(1-x)(\hat l\cdot\hat p)^2
 +x^2(1-x)^2(\hat p^2)^2.
\tag{10}
\]

Its complete Gaussian coefficients are
\((-2\epsilon)(2-2\epsilon)/4\),
\((-2\epsilon)/2\), and \(1/2\) for the rank-four,
rank-two scalar, and rank-two momentum contraction, respectively.
The remaining beta integrals give (8),(9).  The executable derives
them independently from their unreduced Gamma-function expressions.

The scalar bubble product multiplying (8) is exactly

\[
\frac{e^{2\gamma_{\rm E}\epsilon}}{(16\pi^2)^2}
\left(\frac{\mu^2}{p^2}\right)^{2\epsilon}
\frac{\Gamma(1+2\epsilon)\Gamma(1-\epsilon)^3}
 {2\epsilon^2(1-2\epsilon)(1-3\epsilon)\Gamma(1-3\epsilon)}.
\tag{11}
\]

For each cograph ratio in (9), its scalar bubble is

\[
\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(1+\epsilon)\Gamma(1-\epsilon)^2}
 {\epsilon(1-2\epsilon)\Gamma(1-2\epsilon)}.
\tag{12}
\]

Equations (7)--(12), including the stated loop normalizations,
are exact meromorphic expressions for every forest term.  In the
bare term, multiply (11) by minus \(1/[2(3-2\epsilon)]\)
times \((3-\epsilon)\) times the first ratio of (8), minus
\((1-\epsilon)\) times its second ratio.  In the strict
cograph multiply (12) by \(1/(16\pi^2\epsilon)\)
times one half of the first ratio of (9), minus one sixth of its
second ratio.  In the restoring cograph multiply (12) by
\(1/(96\pi^2)\) times the difference of those two ratios.
All three multiply the explicit tensor (3) and the ordinary
\(\phi^k(0)\psi_+^\ell(p)\) output.

## 4. Proper forests, overall source pole, and finite restoration

The exact bare coefficient has no double pole.  Its simple pole,
in units of (3) divided by \((16\pi^2)^2\), is

\[
\frac1{36\epsilon}
\left[4-11\frac{\hat p^2}{p^2}
             +\frac{(\hat p^2)^2}{(p^2)^2}\right].
\tag{13}
\]

The strict proper-counterterm contribution has simple pole

\[
\frac1{36\epsilon}
\left[-8+11\frac{\hat p^2}{p^2}
              -\frac{(\hat p^2)^2}{(p^2)^2}\right].
\tag{14}
\]

All nonlocal hatted poles cancel between (13),(14).  The remaining
pole is the local \(-1/(9\epsilon)\).  After strict proper
subtraction the finite coefficient is

\[
\frac5{54}
+\left(\frac{11\hat p^2}{36p^2}
       -\frac{(\hat p^2)^2}{36(p^2)^2}\right)\log\frac{p^2}{\mu^2}
+\frac{5(\hat p^2)^2}{72(p^2)^2}
-\frac{25\hat p^2}{24p^2}.
\tag{15}
\]

The calculated finite scalar restoring insertion contributes

\[
-\frac1{18}+\frac{5\hat p^2}{36p^2}
-\frac{(\hat p^2)^2}{36(p^2)^2}.
\tag{16}
\]

It has no overall pole.  Adding (16) to (15) gives the finite
continued coefficient in (1).  The required overall original source
counterterm is

\[
\frac1{9\epsilon(16\pi^2)^2}
\sum_{a,n,r,s}y_{kjn}y_{\ell an}y_{irs}\bar y^{ars}\,
\phi^k\psi_+^\ell.
\tag{17}
\]

Its strict prescription adds no independent finite term.  The local
ordinary finite coefficient therefore is
\(5/54-1/18=1/27\).

There are no hidden same-flavour counterterms.  The complete
ordinary graph census finds only the two classes of Section 2.
The finite four-scalar restoring vertex has no fermion leg and
cannot form a one-particle-irreducible insertion with the original
bilinear source.  The one-field one-loop source counterterm has one
dynamical leg; inserting it into a larger connected graph creates
a bridge.  The two-field mixed one-loop source counterterm carries
the original source flavour \(j\) in its antiholomorphic Yukawa
factor, unlike (3), whose antiholomorphic factor has only summed
indices.  Its complete contractions are other open-flavour classes.
The remaining scalar and fermion bulk two-point counterterms have
the corresponding other flavour assignments already present in the
census.  No independent homogeneous finite source term is introduced.

As a negative control, replacing the full inner momentum by its
barred value before sewing gives, in the same test,

\[
-\frac1{8\epsilon}
+\frac1{48}
+\frac{\hat p^2}{4p^2}\log\frac{p^2}{\mu^2}
-\frac{7\hat p^2}{8p^2}.
\tag{18}
\]

It would change the local pole by \(1/(72\epsilon)\) and
the finite local coefficient by

\[
\frac1{27}-\frac1{48}=\frac7{432}.
\tag{19}
\]

Thus the inner hatted tensor changes an ordinary two-loop source
counterterm and its finite restored coefficient.

## 5. Infrared audit at the stated momentum configuration

Zero momentum at the scalar output produces two identical outer
fermion denominators.  Their complete numerator in (5) supplies
\(\hat k^2\).  It must remain during the infrared check.
With \(p^2>0\), the original nonzero graph has denominator

\[
(k^2)^2[(k+p)^2]^2\,l^2(k+p-l)^2
\tag{20}
\]

and numerator (6).  The radial power means the exponent of the
soft radial integration variable, so integrability requires a value
strictly greater than \(-1\).

| Original soft region | Radial power |
|---|---:|
| \(k\to0\), with the inner momentum away from its soft endpoints | \(1-2\epsilon\) |
| \(l\to0\) or \(l\to k+p\), with \(k+p\ne0\) | \(2-2\epsilon\) |
| \(k+p\to0\) and \(l\to0\) simultaneously | \(1-4\epsilon\) |
| \(k\to0\) and one inner endpoint simultaneously | \(4-4\epsilon\) |
| Either finite soft endpoint of a strict cograph | \(1-2\epsilon\) |
| Either finite soft endpoint of a restoring cograph | \(1-2\epsilon\) |

The simultaneous \(k+p,l\) region is the strongest condition.
All these regions are integrable in
\(0<\operatorname{Re}\epsilon<1/2\), and none produces an
infrared pole at \(\epsilon=0\).  For the strict and restoring
cographs, their \(q^2\) or \(\hat q^2\) numerator cancels
two powers at the \(q=k+p\) endpoint; the original
\(\hat k^2\) similarly controls the other endpoint.

The unsplit original fermion scalar-self-energy integrand is
quadratically ultraviolet divergent near \(\epsilon=0\).
Its tensor integral is defined meromorphically before using (7);
one does not claim absolute convergence of that unsplit bare
subintegral in the preceding strip.  After its exact dimensional
tensor reduction, the scalar bubble in (7) and all beta/Gamma
representations (8)--(12) have the common strip
\(0<\operatorname{Re}\epsilon<1/2\).  This distinguishes
ordinary analytic continuation of the inner ultraviolet divergence
from an exceptional-momentum infrared pole.  The source poles
(13),(14),(17) are ultraviolet poles.  No infrared pole is used to
normalize the source.

## 6. What the source recovery establishes, separately from (1)

The exact second-order recovery is

\[
\begin{aligned}
s_2\mathcal O={}&(\Gamma^{(2)},\mathcal O)
 +(\Gamma^{(1)},R^{(1)}\mathcal O)
 +(S,R^{(2)}\mathcal O)\\
&-R^{(1)}s_1\mathcal O-R^{(2)}s_0\mathcal O.
\end{aligned}
\tag{21}
\]

The actual completed-source partner is

\[
-\frac{i\sqrt2}{2}\sum_{m,n}\bar y^{jmn}
\bar\phi_i\bar\phi_m\bar\phi_n.
\tag{22}
\]

For the \(\phi F\) output its only compatible ordinary pool
is one holomorphic auxiliary and two holomorphic Yukawa vertices.
All 60 connected matchings are reducible; the other 12 are
disconnected.  Therefore its ordinary two-loop
one-particle-irreducible \(\phi F\) insertion is zero.  For
the two-fermion output, however, (22) has **288 nonzero candidate
one-particle-irreducible matchings** with three holomorphic Yukawa
vertices, in six open-flavour classes.  They are retained.  Every
one contains the fixed \(j\) in its antiholomorphic factor;
none has the tensor (3).

The three local first-order source types are the calculated
\(\phi^C F^D\), \(\psi_+^D\psi_-^C\), and
\(\bar\phi_C F^D\) terms, with their full original Yukawa
coefficients.  The complete one-loop census of their ordinary
insertions gives no one-particle-irreducible \(\phi F\)
graph at this total coupling degree.  The two-fermion source does
have 16 candidate one-particle-irreducible two-fermion insertions in
four classes.  The executable composes their actual flavour tensors
with the full coefficients of \(s_1\mathcal O\).  None is
(3).  It does not set the entire lower operation to zero.

The direct bulk bracket retains the explicit \(\bar\phi_i\)
of the source and cannot give either of the two-field outputs
\(\phi F\) or two fermions.  The original gaugeless
supersymmetry-antifield vertices have one dynamical leg, and no
one-particle-irreducible loop correction.  An explicit source
\(\bar F^\ddagger\) also leaves one dynamical leg.  Hence
\((\Gamma^{(1)},R^{(1)}\mathcal O)\) has no missing
antifield contribution in the selected two-field flavour class.
The complete inner bulk pole and finite restoring term which do
contribute are already included in (7).

Consequently, in this isolated open-flavour class and at this
momentum configuration, the local coefficient without external
hatted tensors supplied to (21) is the actual \(Q_0\) variation
of the ordinary coefficient \(+1/27\).  Using
\(Q_0\phi^k=-i\sqrt2\psi_-^k\) and
\(Q_0\psi_+^\ell=i\sqrt2F^\ell\), it is

\[
\boxed{\begin{aligned}
\frac{i\sqrt2}{27(16\pi^2)^2}
\sum_{a,n,r,s}y_{kjn}y_{\ell an}y_{irs}\bar y^{ars}
\left[
\phi^k(0)F^\ell(p)+\psi_+^\ell(p)\psi_-^k(0)
\right].
\end{aligned}}
\tag{23}
\]

The displayed fermion order comes from the actual Grassmann
reordering of \(-\psi_-^k\psi_+^\ell\).  There is no
extra identical-fermion half and no assumed symmetry in \(k,\ell\).
The original auxiliary output remains off shell.  Adding an
antifield to the output would change (21) and is not part of this
calculation.

Equation (23) is a recovered contribution in this one open-flavour
class at the evaluated configuration.  It is not a declaration that
all other open-flavour terms, the full continued evanescent
source operation, or the general-momentum \(s_2\) vanish.
The finite hatted momentum terms in (1) remain available for further
sewing.  The other 16 ordinary topology/flavour classes, their
actual source and bulk forests, and the other nonzero partner and
lower-operation classes remain to be integrated.

## 7. Exact replay

```
python stage30/chiral_two_loop_source.py --check
```

The deterministic compressed certificate contains the complete
original species census, every topology/open-flavour class, all
proper ultraviolet candidates, the same-flavour counterterm audit,
the full partner and lower-operation flavour composition, all four
independent outer Gamma ratios, every Laurent coefficient, the
infrared region powers, the hatted-momentum negative control, and
four full open-Majorana replays of the 48 selected original
matchings.  The exact tensor integrals retain all positive powers
of \(\epsilon\) needed in later forests.
