# Three original primitive two-loop chiral source classes

This packet evaluates all **three primitive ordinary classes** in the
specific massless, zero-gauge-coupling, Yukawa-degree-four census of
[Stage 30](../stage30/chiral_two_loop_source.md). There are two classes
with four Yukawa vertices and one class with two Yukawa vertices plus
the original holomorphic and antiholomorphic auxiliary vertices.
The other fifteen topology/flavour classes in that census are separate.

The original input is

\[
\bar\phi_i(\psi_+^j+i\sqrt2\bar F^{\ddagger j}).
\]

The three ordinary classes are first evaluated with output scalar
momentum **exactly zero**. The other output has full continued momentum
\(p\), with \(p^2>0\); both \(\bar p\) and \(\hat p\)
remain independent. The class in (1) is also independently evaluated
with the exchanged scalar/fermion assignment. The convention is the inherited
original action weight \(e^S\), strict source and partner poles, the
already calculated finite bulk restoration, and zero independent
homogeneous finite source or partner changes. No auxiliary equation
of motion is used.

## 1. Complete finite continued ordinary coefficients

Here \(\zeta(3)=\sum_{n=1}^{\infty}n^{-3}\). The first primitive
ordinary insertion is

\[
\begin{aligned}
&\frac{\phi^k(0)\psi_+^\ell(p)}{(16\pi^2)^2}
\sum_{a,b,c,d}\bar y^{jab}y_{\ell ac}y_{icd}y_{kbd}
\\[-2pt]
&\quad\times\left[
\frac16
+\left(\frac{\zeta(3)}5-\frac25\right)\frac{\hat p^2}{p^2}
+\left(\frac{11}{20}-\frac{2\zeta(3)}5\right)
 \frac{(\hat p^2)^2}{(p^2)^2}\right].
\end{aligned}
\tag{1}
\]

Its local coefficient without an external hatted tensor is \(+1/6\).
Its output flavour tensor is symmetric in \(k,\ell\), as follows
by the simultaneous dummy-index exchanges \(a\leftrightarrow b\)
and \(c\leftrightarrow d\).

For the second primitive, \(s_+\) is the same complete source row
that selects \(\psi_+\) in the original continued Majorana field
\(\Psi\). This includes the original constant hatted spinor row.
The full output is

\[
\begin{aligned}
&\frac{\phi^k(0)}{(16\pi^2)^2}
\sum_{a,b,c,d}\bar y^{\ell ab}y_{iac}y_{jbd}y_{kcd}
\frac{s_+\hat{\slashed p}\bar{\slashed p}\Psi^\ell(p)}{p^2}
\\[-2pt]
&\quad\times\left[
\frac{\zeta(3)}{10}-\frac3{40}
+\left(\frac{11}{20}-\frac{2\zeta(3)}5\right)
 \frac{\hat p^2}{p^2}\right].
\end{aligned}
\tag{2}
\]

The open hatted slash in (2) remains. The coefficient is not zero
as a continued insertion, and cannot be replaced by zero in another
loop. There is no finite local coefficient without an external
hatted tensor in this class.

The primitive auxiliary class gives

\[
\begin{aligned}
&\frac{\phi^k(0)\psi_+^\ell(p)}{(16\pi^2)^2}
\sum_{a,b,c,d}\bar y^{abc}y_{\ell ad}y_{ibk}y_{jcd}
\\[-2pt]
&\quad\times\left[
\frac14+\left(\frac16-2\zeta(3)\right)\frac{\hat p^2}{p^2}
\right].
\end{aligned}
\tag{3}
\]

Its local ordinary coefficient is \(+1/4\). The internal
\(F\)-\(\bar F\) propagator is its original constant \(-1\).
Both original auxiliary vertices and all four of their scalar slots
are included before their contractions are summed.

Each of (1)--(3) has zero complete \(1/\epsilon^3\),
\(1/\epsilon^2\), and \(1/\epsilon\) coefficient.
Thus no overall strict source counterterm is generated in these
three classes. No finite logarithm remains. The positive powers of
\(\epsilon\) needed for further insertions are supplied by the
exact Gamma expressions described in Section 4 and stored in the
[integral certificate](chiral_primitive_integrals.json).

## 2. Original contractions, propagators, and complete open numerators

The actual original Yukawa matrices, including their vertex halves,
are

\[
\frac14 C_d(1+\gamma_5),\qquad
-\frac14 C_d(1-\gamma_5).
\]

The fermion propagator is \(-i\slashed k C_d^{-1}/k^2\), the
scalar propagator is \(1/k^2\), and the auxiliary propagator is
\(-1\). Every Majorana permutation sign is calculated from the
labelled original slots. No open row uses a trace normalization.

| Original class | Labelled contractions | Original interaction expansion | Proper ultraviolet subgraphs |
|---|---:|---:|---:|
| (1), four Yukawa vertices | 96 | \(1/3!\) | 0 |
| (2), four Yukawa vertices | 96 | \(1/3!\) | 0 |
| (3), two Yukawa and two auxiliary vertices | 32 | \(1/2!\) | 0 |

The complete original census contains exactly one topology/flavour
class for each tensor in (1)--(3). There is no omitted same-flavour
self-energy, vertex, or source-counterterm class. The fixed one-loop
scalar kinetic restoring insertions have different flavour contractions;
the fixed quartic scalar restoring vertex cannot give a one-particle
irreducible insertion with this bilinear source and these outputs.

For the two four-Yukawa primitives, route the four consecutive
fermion lines along the open source chain with momenta
\(k,\ell,\ell,\ell-k-p\). The denominator is

\[
k^2(k+p)^2(\ell^2)^2(k-\ell)^2(k-\ell+p)^2.
\tag{4}
\]

The full numerators of the original sums are respectively

\[
\begin{aligned}
&-s_+\bar{\slashed k}\bar{\slashed\ell}
       \hat{\slashed\ell}\widehat{\slashed{\ell-k-p}},
\\
&+\hat\ell^2\,s_+\hat{\slashed k}
       \overline{\slashed{\ell-k-p}}.
\end{aligned}
\tag{5}
\]

For (3), the two original fermion lines have momenta \(k,\ell\).
The full original sum has numerator and denominator

\[
\frac{s_+\hat{\slashed k}\hat{\slashed\ell}}
 {k^2(k+p)^2\ell^2(\ell+p)^2(k-\ell)^2}.
\tag{6}
\]

The constant internal auxiliary propagator and the two auxiliary
vertex halves give \(-1/4\) before the Majorana contractions and
the interaction expansion are combined. The final sign in (6) is
independently reproduced by the literal original-slot calculation.

### Independently calculated exchanged ordinary routing

Moving the nonzero external momentum in (1) from the fermion to the
scalar changes the four consecutive original fermion momenta to
\(k,\ell,\ell+p,\ell-k\). The two scalar chords have momenta
\(k+p,k-\ell\). Thus the denominator and full numerator become

\[
\frac{-s_+\bar{\slashed k}\bar{\slashed\ell}
       \widehat{\slashed{\ell+p}}\widehat{\slashed{\ell-k}}}
 {k^2(k+p)^2\ell^2(\ell+p)^2[(k-\ell)^2]^2}.
\tag{6a}
\]

The original 96 contractions are replayed with these routed momenta,
without assuming a symmetry of the finite insertion. Their fully
integrated result is

\[
\begin{aligned}
&\frac{\phi^k(p)\psi_+^\ell(0)}{(16\pi^2)^2}
\sum_{a,b,c,d}\bar y^{jab}y_{\ell ac}y_{icd}y_{kbd}
\\
&\quad\times\left[
\frac16+\left(\frac3{40}-\frac{\zeta(3)}{10}\right)
                  \frac{\hat p^2}{p^2}
+\left(\frac{47}{120}-\frac{3\zeta(3)}{10}\right)
                  \frac{(\hat p^2)^2}{(p^2)^2}
\right].
\end{aligned}
\tag{6b}
\]

Its scalar coefficient minus the scalar coefficient in (1) is exactly

\[
\frac{19-12\zeta(3)}{120}\,
\frac{\hat p^2}{p^2}
\left(3-\frac{\hat p^2}{p^2}\right).
\tag{6c}
\]

The difference is nonzero: \(\zeta(3)<5/4\), obtained directly
by bounding the series tail with \(\int_2^\infty x^{-3}dx\),
implies \(19-12\zeta(3)>4\). The two continued kernels
therefore cannot be identified by the symmetry of their flavour
tensor. Their identical local constants are separately reproduced.

The exchanged numerator yields 60 scalar monomials in the same
five-denominator family. Every pole cancels, and its two exact Gamma
quotients are included in the integral certificate. Its independent
review reconstructs all 60 moments and the Gamma reduction without
using the primary scalar integral evaluator.

All open output entries in (5),(6),(6a) are replayed with one and three
hatted Clifford directions and two independent normalized original
constant states. These are checks of the exact open words. The
continued-dimensional dependence of the integrals is derived from
the complete Gaussian moments, not fitted to these realizations.

## 3. The actual classical partner is nonzero

The genuine classical partner of the completed source is

\[
-\frac{i\sqrt2}{2}\sum_{m,n}\bar y^{jmn}
\bar\phi_i\bar\phi_m\bar\phi_n.
\tag{7}
\]

Its complete census contains **96** primitive two-Majorana
contractions with the flavour tensor in (1). They form two
48-contraction slot classes which agree after the complete dummy-index
canonicalization. There is no such partner class for the tensor in
(3), and no partner \(\phi F\) class for either tensor.

For the matching two-fermion vertex, the two external momenta are
\(0,p\). Its original denominator and open numerator are

\[
\frac{i\sqrt2 C_d(1+\gamma_5)
                 \hat{\slashed k}\hat{\slashed\ell}/2}
 {(k^2)^2\ell^2(\ell+p)^2(k-\ell)^2}.
\tag{8}
\]

The original source coefficient in (7), three original Yukawa halves,
the \(1/3!\) expansion, and every Majorana sign give precisely
(8). Both fermion output indices remain open.

Integrating the vector bubble first gives

\[
\begin{aligned}
&\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
 \frac{k_M}{(k^2)^2(k-\ell)^2}
\\
&=\frac{e^{\gamma_{\rm E}\epsilon}\mu^{2\epsilon}}{16\pi^2}
 \frac{\Gamma(1+\epsilon)\Gamma(1-\epsilon)^2}
      {\Gamma(2-2\epsilon)}
 \frac{\ell_M}{(\ell^2)^{1+\epsilon}}.
\end{aligned}
\tag{9}
\]

The hatted component of \(\ell\) in (9) is an outer integration
variable and is retained. The second exact bubble yields the complete
partner vertex

\[
\begin{aligned}
&\frac{i\sqrt2}{(16\pi^2)^2}
\sum_{a,b,c,d}\bar y^{jab}y_{\ell ac}y_{icd}y_{kbd}
\left[C_d\frac{1+\gamma_5}{2}\right]_{\alpha\beta}
\\
&\quad\times e^{2\gamma_{\rm E}\epsilon}
 \left(\frac{\mu^2}{p^2}\right)^{2\epsilon}
 \frac{\Gamma(1+2\epsilon)\Gamma(1-\epsilon)^3}
      {\Gamma(1-3\epsilon)}
\\
&\quad\times
\frac{(1-\epsilon)-2(1-2\epsilon)\hat p^2/p^2}
 {2(1+\epsilon)(1-2\epsilon)(1-3\epsilon)(2-3\epsilon)}.
\end{aligned}
\tag{10}
\]

Here \(\alpha,\beta\) are the complete original Majorana output
indices. Its exact finite scalar coefficient is

\[
\frac14-\frac{\hat p^2}{2p^2}.
\tag{11}
\]

Equation (10) is the two-fermion **vertex**. The corresponding
Majorana density has its usual factor \(1/2\). The complete charge
conjugation tensor in (10) is different from the product of the
original source and rigid-supersymmetry spinor rows in the variation
of (1). They are not identified in this calculation.

## 4. Exact integration, including the finite zeta terms

For (4), use \(r=k-\ell\). The five squared denominators are
\(k^2,(k+p)^2,r^2,(r+p)^2,(k-r)^2\), with powers
\((1,1,1,1,2)\). Every barred/hatted numerator is integrated with

\[
\operatorname{tr}\bar g=4,\qquad
\operatorname{tr}\hat g=-2\epsilon,\qquad
p^2=\bar p^2+\hat p^2.
\tag{12}
\]

The full rotational rank-four moment is fixed by its three distinct
metric contractions. The two equal scalar contractions have
coefficient

\[
\frac{(3-2\epsilon)
 (k_{\perp}\cdot\ell_{\perp})(\ell_{\perp}\cdot(\ell-k)_{\perp})
 -(k_{\perp}\cdot(\ell-k)_{\perp})\ell_{\perp}^2}
 {(3-2\epsilon)(2-2\epsilon)(5-2\epsilon)}.
\tag{13}
\]

The subscript in (13) denotes the part orthogonal to the full
external vector \(p\); it is used only to evaluate the full tensor
integral. It does not remove any field or output tensor. The third
coefficient is independently fixed by the remaining contraction.
The executable checks all three tensor equations symbolically in
\(\epsilon\).

The resulting ordinary tensors each give 71 exact scalar monomials
in the five denominators for (5), ten for (6), and sixty for (6a).
For scalar powers \((a,b,c,d,f)\),
integration of the original total derivative with respect to \(k\)
against \(k-r\) gives the following exact recurrence: multiply the
integral by \(4-2\epsilon-a-b-2f\); the result is the sum of

\[
\begin{array}{c|c}
\text{coefficient}&\text{powers after the total derivative}\\ \hline
a&(a+1,b,c,d,f-1)\\
b&(a,b+1,c,d,f-1)\\
-a&(a+1,b,c-1,d,f)\\
-b&(a,b+1,c,d-1,f).
\end{array}
\tag{14}
\]

Every step lowers \(c+d+f\), so the recursion terminates. A zero
or negative power is evaluated by its exact Gaussian numerator
moment followed by two beta integrals. No unevaluated master is
left. The remaining two normalized Gamma products are exactly

\[
\frac{\Gamma(1+2\epsilon)\Gamma(1-\epsilon)^3}
     {\Gamma(1-3\epsilon)},\qquad
\frac{\Gamma(1+\epsilon)^2\Gamma(1-\epsilon)^4}
     {\Gamma(1-2\epsilon)^2}.
\tag{15}
\]

The [complete certificate](chiral_primitive_integrals.json) gives
every rational coefficient multiplying (15), by each power of
\(\hat p^2/p^2\), for all three ordinary classes. The displayed
Gamma factors, these finite rational functions, and the common
factor \(e^{2\gamma_{\rm E}\epsilon}(\mu^2/p^2)^{2\epsilon}
/(16\pi^2)^2\) are exact all-\(\epsilon\) answers.

The pole cancellation is performed before expansion of any external
scale factor. Expanding the two complete Gamma products then gives
(1)--(3), including every \(\zeta(3)\) term. As a separate
integral control, the same exact recurrence gives \(6\zeta(3)\)
for the finite five-unit-power massless two-loop propagator integral
in its usual dimensionless normalization.

### Independent local residue calculations

At \(\hat p=0\), the local term of (1) can also be obtained
without the tensor reduction or recurrence. The complete Gaussian
numerator supplies \(2\epsilon\), and the radial integral
supplies \(\Gamma(2\epsilon)\). Their product tends to one.
The remaining projective Schwinger integral is

\[
\begin{aligned}
\int_0^\infty da\int_0^\infty db\,
\frac{a^2b}{[a+(a+1)b]^4}
&=\int_0^\infty\frac{da}{6(a+1)^2}
=\frac16.
\end{aligned}
\tag{16}
\]

The partner and auxiliary primitive have the independent local
period

\[
\frac12\int_0^\infty da\int_0^\infty db\,
\frac{ab}{[a+(a+1)b]^3}
=\frac12\int_0^\infty\frac{da}{2(a+1)^2}
=\frac14.
\tag{17}
\]

Equations (16),(17) are ultraviolet residues of the full original
numerators. They are not values obtained by setting the hatted
momentum of an internal subgraph to zero.

## 5. Infrared and ultraviolet domains of the original integrals

The following numbers are radial exponents; soft convergence requires
an exponent greater than \(-1\). The estimates retain arbitrary
external \(\hat p\). Regions with \(\hat p=0\) can have
additional numerator zeros and therefore do not give worse bounds.

| Original soft region | Four-Yukawa primitives (4),(5) | Partner (8) | Auxiliary primitive (6) |
|---|---:|---:|---:|
| \(k=0\), other lines nonzero | \(2-2\epsilon\) | \(-2\epsilon\) | \(2-2\epsilon\) |
| \(\ell=0\), other lines nonzero | \(1-2\epsilon\) | \(2-2\epsilon\) | \(2-2\epsilon\) |
| A single remaining zero scalar denominator | \(1-2\epsilon\) | \(1-2\epsilon\) | \(1-2\epsilon\) |
| \(\ell-k-p=0\) alone | \(2-2\epsilon\) | not a denominator | not a denominator |
| \((k,\ell)=(0,0)\) | \(2-4\epsilon\) | \(1-4\epsilon\) | \(3-4\epsilon\) |
| \((k,\ell)=(-p,0)\) | \(2-4\epsilon\) | not an overlapping soft corner | \(4-4\epsilon\) |
| \((k,\ell)=(-p,-p)\) | \(3-4\epsilon\) | \(3-4\epsilon\) | \(1-4\epsilon\) |
| \((k,\ell)=(0,p)\) | \(5-4\epsilon\) | not an overlapping soft corner | not an overlapping soft corner |
| \((k,\ell)=(0,-p)\) | not an overlapping soft corner | \(2-4\epsilon\) | \(4-4\epsilon\) |

These are all nonempty intersections of the original soft
hyperplanes at \(p^2>0\). In the alternative routing
\(r=k-\ell\), the locus \(r=0\) is \(k=\ell\),
\(r=-p\) is \(\ell=k+p\), and \(k=r\) is \(\ell=0\).
Thus the doubled central-line region is included explicitly.

All proper one-loop ultraviolet radial powers are at most
\(-2-2\epsilon\); the complete two-loop ultraviolet radial
power is \(-1-4\epsilon\). The original integrals therefore
have the common convergence domain

\[
0<\operatorname{Re}\epsilon<\frac12.
\tag{18}
\]

The tensor reduction can produce separate scalar integrals with
infrared poles. They are used as meromorphic identities, with their
sum taken before the four-dimensional limit. They are not individually
assigned ultraviolet counterterms. The original graph power counting
and empty proper-forest census establish that no infrared pole is
being used to normalize these source coefficients. In particular,
the absence of poles in (1)--(3) is not the sole infrared argument.

For the exchanged graph (6a), the single soft loci
\(k=0,\ell=0,k=-p,\ell=-p,k=\ell\) have radial powers
\(2-2\epsilon,2-2\epsilon,1-2\epsilon,2-2\epsilon,
-2\epsilon\), respectively. Its overlapping corners
\((0,0),(-p,-p),(0,-p),(-p,0)\) have powers
\(2-4\epsilon,1-4\epsilon,5-4\epsilon,4-4\epsilon\).
Its proper ultraviolet powers obey the same strict bounds, and
(18) remains a common convergence domain.

## 6. What enters the source Ward recovery

The original second-order recovery is

\[
\begin{aligned}
s_2\mathcal O={}&(\Gamma^{(2)},\mathcal O)
+(\Gamma^{(1)},R^{(1)}\mathcal O)
+(S,R^{(2)}\mathcal O)\\
&-R^{(1)}s_1\mathcal O-R^{(2)}s_0\mathcal O.
\end{aligned}
\tag{19}
\]

The complete actual partner and composed lower-source flavour census
is performed before using (19). Neither tensor in (1),(3) occurs
in the composed \(R^{(1)}s_1\) outputs. Neither has an actual
partner \(\phi F\) graph. The direct bulk bracket retains the
source's explicit \(\bar\phi_i\), so it cannot give these
unbarred \(\phi^kF^\ell\) outputs. The gaugeless original
supersymmetry-antifield vertices have one dynamical leg and no
one-particle irreducible loop correction; the explicit source
\(\bar F^\ddagger\) term obeys the same counting.

Using the inherited original transformation
\(Q_0\psi_+^\ell=i\sqrt2F^\ell\), the two isolated local
\(\phi F\) contributions supplied to (19) are consequently

\[
\begin{aligned}
&\frac{i\sqrt2\,\phi^k(0)F^\ell(p)}{(16\pi^2)^2}
\sum_{a,b,c,d}\left[
\frac16\bar y^{jab}y_{\ell ac}y_{icd}y_{kbd}
+\frac14\bar y^{abc}y_{\ell ad}y_{ibk}y_{jcd}
\right].
\end{aligned}
\tag{20}
\]

The external \(F^\ell\) in (20) remains off shell. The ordinary
two-fermion variations retain the source-row/rigid-ghost-row tensor.
For (1), the **nonzero** partner (10) must also be subtracted; its
local density coefficient is \(-i\sqrt2/[8(16\pi^2)^2]\)
times the displayed flavour tensor and
\(\Psi^k{}^T C_d(1+\gamma_5)\Psi^\ell/2\).
This expression retains the distinct complete open charge tensor.
No scalar replacement of that tensor is made.

For an explicit common output basis, let \(s_-\) be the original
row in \(Q_0\phi=-i\sqrt2s_-\Psi\); \(s_+\) is the original
source row already used in (2). The exact off-shell variation is

\[
Q_0(\phi^k s_+\Psi^\ell)
=i\sqrt2\left[\phi^kF^\ell+
 (s_+\Psi^\ell)(s_-\Psi^k)\right].
\tag{21}
\]

The momentum-independent local ordinary coefficient \(1/6\) is the
primitive overall ultraviolet residue in (16); its value is independent
of the external momentum routing. The actual local partner coefficient
is \(1/4\). Because the flavour tensor is symmetric in its output
indices, these local contributions have the common open two-Majorana
vertex

\[
\begin{aligned}
&\frac{i\sqrt2}{(16\pi^2)^2}
\sum_{a,b,c,d}\bar y^{jab}y_{\ell ac}y_{icd}y_{kbd}
\\
&\quad\times\left[
\frac16(s_+^Ts_--s_-^Ts_+)
-\frac14 C_d\frac{1+\gamma_5}{2}
\right]_{\alpha\beta}.
\end{aligned}
\tag{22}
\]

This local matrix is nonzero, with both original output indices open.
The source-row tensor and the complete charge conjugation tensor remain
different matrices. Four exact exterior-derivative replays compare all
open entries and verify the Majorana density factor \(1/2\).

The separate calculation (6b) now supplies the additional ordinary
routing required for the full finite comparison. For output fields
\(\Psi^k_\alpha(0),\Psi^\ell_\beta(p)\), the calculated
two-fermion part of \((S,R^{(2)}\mathcal O)-R^{(2)}s_0\mathcal O\)
is the following complete open vertex:

\[
\begin{aligned}
&\frac{i\sqrt2}{(16\pi^2)^2}
\sum_{a,b,c,d}\bar y^{jab}y_{\ell ac}y_{icd}y_{kbd}
\\
&\quad\times\Bigg\{
\left[\frac16+\left(\frac3{40}-\frac{\zeta(3)}{10}\right)
                   \frac{\hat p^2}{p^2}
+\left(\frac{47}{120}-\frac{3\zeta(3)}{10}\right)
                   \frac{(\hat p^2)^2}{(p^2)^2}\right]
 (s_+^T)_\alpha(s_-)_\beta
\\
&\qquad-
\left[\frac16+\left(\frac{\zeta(3)}5-\frac25\right)
                   \frac{\hat p^2}{p^2}
+\left(\frac{11}{20}-\frac{2\zeta(3)}5\right)
                   \frac{(\hat p^2)^2}{(p^2)^2}\right]
 (s_-^T)_\alpha(s_+)_\beta
\\
&\qquad-
\left(\frac14-\frac{\hat p^2}{2p^2}\right)
 \left[C_d\frac{1+\gamma_5}{2}\right]_{\alpha\beta}
\Bigg\}.
\end{aligned}
\tag{23}
\]

Both momentum assignments in (23) were independently calculated.
Fermion antisymmetry exchanges the momenta as well as the two indices:
the vertex at \((0,p)\) is minus the transpose of the vertex at
\((p,0)\). It is not an antisymmetric matrix at the fixed asymmetric
assignment \((0,p)\). The certificate checks the correct exchanged
identity and rejects that stronger, incorrect fixed-momentum identity.
The source-row tensor and the complete charge conjugation tensor remain
distinct throughout. This provides an explicit finite open Ward
difference without replacing it by a scalar subtraction.

The three ordinary coefficients, the actual partner, and the isolated
source-Ward outputs are explicit new inputs. They do not exhaust the
other source classes, arbitrary derivative words, nonzero scalar
output momentum, gauge interactions, or physical-current matching.
They are not a complete physical \(Q_2\) or \(Q_3\).

## Reproduction

```bash
python stage31/chiral_primitive_integrals.py --check
python stage31/chiral_primitive_sources.py --check
```

Both commands regenerate their certificates and compare their complete
contents byte for byte. The source audit reconstructs all 224 ordinary
and 96 matching-partner contractions, the actual proper-subgraph
census, every selected open-flavour class, and all fourteen complete matrix
replays. The separate integral certificate evaluates every scalar
reduction and all Laurent coefficients, with the independent
Schwinger checks (16),(17).
