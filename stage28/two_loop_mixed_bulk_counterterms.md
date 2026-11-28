# Bulk counterterms in the leading mixed two-loop channel

For the original completed source
\(\mathfrak f^A\mathfrak f^B\bar\lambda^E_{\dot a}\) and its full
ordered \(\Lambda^C(p),\Lambda^D(v)\) output at coupling degree three,
the finite one-loop bulk terms contribute **zero after their ordinary
source-pole contact is included**, in the normalization
\(b_{\rm fin}(0)=r_{V,{\rm fin}}(0)=0\).
Both input dotted indices and all sixteen original output entries remain.

The nonzero intermediate topology is retained below. The result uses a
new mixed species census; it does not transfer the cubic-field-strength
statement to a different input. Singular bulk coefficients remain in
the separate complete source/partner matching.

## 1. Counterterm class and coupling count

Use the original massless BMHV continuation, Feynman gauge, exact ordinary
gauge BRST and local renormalizable counterterms covariant under the barred
and hatted rotation groups. Finite restoring coefficients are regular in
\(\epsilon\) in the complete open metric/Clifford basis. Singular
evanescent coefficients remain pole counterterms in that basis.

The ordinary finite tensors that can enter are:

| Fields | Relevant complete tensor possibilities |
|---|---|
| Two gauginos | Barred kinetic, hatted kinetic, and hatted axial kinetic |
| Two vectors | All seven symmetric split-rotation-covariant tensors below |
| Ghost or auxiliary pair | Independent barred/hatted ghost kinetics and \(D^2\) |
| Two gauginos and one vector | Barred/hatted vector Clifford tensors; the zeros also allow axial partners |
| Three vectors or ghost pair and vector | All local tensors of the original valence; species exclusion is independent of their numerator |

The barred axial Majorana kinetic matrix is antisymmetric, hence its
derivative action is a total derivative. Its hatted analogue need not be
antisymmetric and is separately included. Closed hatted words change
scalar coefficients without adding independent open tensors at these
dimensions. Topological gauge terms have zero local action variation.
The declared massless prescription excludes mass terms and
nonrenormalizable higher derivatives.

For vector momentum \(k\), the seven tensors are
\[
\begin{aligned}
(\bar\mu,\bar\nu):\;&
\bar k^2\bar\delta_{\mu\nu},\
\hat k^2\bar\delta_{\mu\nu},\
\bar k_\mu\bar k_\nu,\\
(\bar\mu,\hat n):\;&\bar k_\mu\hat k_n,\\
(\hat m,\hat n):\;&
\bar k^2\hat\delta_{mn},\
\hat k^2\hat\delta_{mn},\
\hat k_m\hat k_n .
\end{aligned}
\tag{1}
\]
Symmetry fixes the transpose mixed block. An auxiliary-mass metric
tensor introduced during infrared rearrangement obeys the same
reductions. Original massless source-only tadpoles vanish before that
rearrangement; a massive tadpole is not separately assigned their value.

The possible coupling allocations are exactly
\[
(\text{source},\text{finite bulk},\text{ordinary cubic})
=(0,2,1),\ (0,3,0),\ (1,2,0).
\tag{2}
\]
A loop-two bulk term of valence two, three or four begins at coupling
degree four, five or six. Two loop-one bulk coefficients together begin
at degree four.

## 2. Ordinary-action insertions

The linear evanescent source has ordered fields
\((\Lambda_{E_{\mathfrak f}},V_{\mathfrak f},\bar\lambda)\).
Every connected one-loop graph without a bridge has internal degree
two at every vertex. The new exact slot census gives:

| Finite term and other vertex | Ordered attachments | External source fermion |
|---|---:|---|
| Gaugino kinetic and gaugino–vector vertex | 16 | Exactly one |
| Vector kinetic and gaugino–vector vertex | 16 | Exactly one |
| Gaugino–vector finite vertex | 8 | Exactly one |
| Other quadratic/cubic species | 0 | None |
| Each nonlinear source and vector kinetic | 4 | Both |

An external linear \(E_{\mathfrak f}\) has a hatted derivative on
physical external momentum and is zero. When the original barred
gaugino is external, the remaining graph is the original
\(E_{\mathfrak f}\mathfrak f\) bubble with a counterterm on its line
or vertex.

Let \(H_\mu(k)=\delta\mathfrak f_{\rm lin}(k)/\delta V^\mu(k)\),
the original linear field-strength vector already used in the
original-vertex packets. Its exact identities are
\[
k^\mu H_\mu(k)=0,\qquad
[C_d\gamma^\mu]_{\lambda_-,a}H_\mu(k)=0,
\tag{3}
\]
with the spinor index \(a\) left open. Each tensor (1) gives either
zero or a scalar times \(H\). The nonlinear evanescent source also gives
\[
\hat k_m\bar k_\nu H^\nu(k)=0.
\tag{4}
\]

The complete open kinetic insertions obey
\[
\begin{aligned}
(\bar{\slashed k}+\hat{\slashed k})
\bar{\slashed k}
(\bar{\slashed k}+\hat{\slashed k})
&=(\hat k^2-\bar k^2)\bar{\slashed k}
 -2\bar k^2\hat{\slashed k},\\
(\bar{\slashed k}+\hat{\slashed k})
\hat{\slashed k}
(\bar{\slashed k}+\hat{\slashed k})
&=(\bar k^2-\hat k^2)\hat{\slashed k}
 -2\hat k^2\bar{\slashed k}.
\end{aligned}
\tag{5}
\]
After multiplication by the source hatted slash, every even-hatted
term contains the zero row (3); the remaining terms are odd in the
complete hatted loop momentum. The hatted axial kinetic and the
barred vector/axial cubic insertions are checked separately.
The additional hatted axial identity is exact:
\[
(\bar{\slashed k}+\hat{\slashed k})
\hat{\slashed k}\gamma_5
(\bar{\slashed k}+\hat{\slashed k})
=-(\bar k^2+\hat k^2)\hat{\slashed k}\gamma_5.
\]
It follows from the same Clifford relations, the anticommutation of
\(\gamma_5\) with barred gamma matrices, and its commutation with
hatted gamma matrices. Thus its zero also holds in formal dimension,
independently of the matrix realizations.

The nonlinear field-strength source has its linear evanescence external.
The nonlinear evanescent source gives (4). In the \(\Delta_0\) family,
no quadratic ordinary counterterm connects the original \(VV\Lambda\)
source to the \(\Lambda^3\) breaking vertex in a one-loop
one-particle-irreducible graph with the requested output.

All these zeros hold before the Laurent expansion, including arbitrary
pole coefficients. No open hatted spinor word is deleted.

## 3. The separate action-breaking counterterm

The insertion
\[
[(S_d,S_{\rm ct}^{(1)})\otimes
  \mathfrak f^A\mathfrak f^B\bar\lambda^E_{\dot a}]
\tag{6}
\]
has the following independent mixed census:

| Breaking vertex | Other vertex | Ordered attachments |
|---|---|---:|
| \(V\Lambda\), degree two | \(\Lambda V\Lambda\) | 8 |
| \(VV\Lambda\), degree three | None | 4 |
| \(D\Lambda,DV\Lambda,\Lambda^3,\bar c c\Lambda\) | Any allowed vertex | 0 |
| Nonlinear field strength and quadratic breaking | None | 0 |

Every surviving attachment has the **original barred-gaugino source
leg external**. Its two internal vectors therefore give the same
original tensors as
[two_loop_delta_counterterms.md](two_loop_delta_counterterms.md).
The statement follows from the new mixed census, without replacing
the spectator by a vector.

After attaching the quadratic vector index to \(H(k)\), the complete
basis is
\[
\slashed H(k)\bar k^2,\quad
\slashed H(k)\hat k^2,\quad
(\bar k\cdot H(k))\bar{\slashed k},\quad
(\bar k\cdot H(k))\hat{\slashed k},\quad
\slashed H(k)\bar{\slashed k}\hat{\slashed k}.
\tag{7}
\]
The auxiliary-mass term is \(\slashed H(k)m^2\).
Their even-hatted sewing between \(\Xi^TC_d\) and
\((\bar{\slashed k}+\hat{\slashed k})\slashed H(p-k)\)
vanishes entry by entry; odd branches integrate to zero.

The complete barred cubic basis is
\[
\begin{gathered}
\gamma_\mu k_\nu,\ \gamma_\mu q_\nu,\
\gamma_\nu k_\mu,\ \gamma_\nu q_\mu,\
\delta_{\mu\nu}\slashed k,\ \delta_{\mu\nu}\slashed q,\\
\gamma_{[\mu}\gamma_\nu\gamma_{\rho]}k^\rho,\qquad
\gamma_{[\mu}\gamma_\nu\gamma_{\rho]}q^\rho .
\end{gathered}
\tag{8}
\]
Each full matrix vanishes after the Gaussian average at \(q=p-k\);
the mean and covariance are kept separately. A hatted-derivative
partner has one odd hatted momentum. Its unintegrated matrix is
nonzero and retained. The fixed original chirality of \(\Xi\) makes
the \(\gamma_5\) partners redundant.

Antifield terms producing a field tensor under (6) obey the same
dimension/covariance classification. Thus (6) vanishes for arbitrary
Laurent coefficients. No finite gauge-kinetic or gaugino-transformation
coefficient is fixed by this argument.

## 4. Direct brackets with the completed source

The completed field strengths contain their original gaugino
antifield. Their physical direct kinetic row has coefficient
\[
b_{\rm fin}(\epsilon)-r_{V,{\rm fin}}(\epsilon),
\tag{9}
\]
since
\[
Q_-\mathfrak f^{\rm field}_{++}
=-(C\gamma^\mu\partial_\mu\Lambda)_{\lambda_-}.
\tag{10}
\]
All sixteen original momentum/spinor coefficients of this sign are checked.

If the varied field strength is internal, the remaining bubble gives
(3), including an independent hatted kinetic coefficient. If it is
external, the other \(\mathfrak f\bar\lambda\) pair has a **nonzero**
ordinary bubble, computed in section 5.

A finite gaugino–vector term or nonlinear field-strength bracket gives
a source-only massless tadpole. The barred \(V^\ddagger QV\) term
supplies (9), while no hatted vector occurs in the original source.

A finite \(\Lambda^\ddagger Q\Lambda\) term can act on the barred
gaugino and therefore requires an actual tensor check. Barred curvature
and auxiliary terms have the wrong chirality. Mixed and hatted
curvature terms have, respectively, a rank-one hatted Clifford word
or an antisymmetric rank-two word between the two original commuting
constant spinors. Both words are antisymmetric under transpose, so both
bilinears vanish. Dimension two allows no higher independent rank.
Every barred, mixed and hatted curvature component is checked in
complete eight- and sixteen-dimensional Clifford realizations.

There is no paired \(D\) in the source. The ordinary gauge-BRST
derivative-of-ghost term is transverse; its first nonzero source has
species \(cVV\Lambda\), with no one-particle-irreducible graph using
the rigid mixing. A nonminimal rigid mixing acting on a completed
field-strength antifield has the wrong rigid-ghost degree. Two
antifields leave an antifield after one bracket.

## 5. Nonzero topology and exact pole cancellation

The independent original-vertex calculation
[chiral_mixed_open_pole.md](chiral_mixed_open_pole.md) gives
\[
\begin{aligned}
[\mathfrak f^B\bar\lambda^E_{\dot a}]_{\Lambda^D(v)}
={}&\frac{i gF_{BED}}{16\pi^2}
\frac{1-\epsilon}{2(3-2\epsilon)}
e^{\gamma_E\epsilon}
\left(\frac{\mu^2}{v^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
     {\Gamma(2-2\epsilon)}\\
&\hspace{6mm}\times
[e_{\bar\lambda_{\dot a}}^T
 \bar{\slashed v}\slashed H(v)]_b .
\end{aligned}
\tag{11}
\]
The row \(e_{\bar\lambda_{\dot a}}^T\) selects the original source
component; the output index \(b\) runs over all Majorana components.
The full open pole also contains the hatted external slash.
It is retained in the ordinary source counterterm and vanishes in
(11) only because \(v\) is physical external momentum.
Here \(\gamma_E\) is Euler's constant and \(\Gamma\) is the Euler
gamma function, in the same modified minimal-subtraction measure as
the original one-loop calculation. Its exact pole-subtracted limit is
\[
\lim_{\epsilon\to0}\left[
\frac{1-\epsilon}{2(3-2\epsilon)}
e^{\gamma_E\epsilon}
\left(\frac{\mu^2}{v^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
     {\Gamma(2-2\epsilon)}
-\frac1{6\epsilon}\right]
=\frac5{18}-\frac16\log\frac{v^2}{\mu^2}.
\]

The direct finite cograph has the nonzero numerator
\[
[iC\bar{\slashed p}]_{\lambda_-,a}
[i e_{\bar\lambda_{\dot a}}^T
 \bar{\slashed v}\slashed H(v)]_b
\tag{12}
\]
with colour
\(\delta_{AC}F_{BED}+\delta_{BC}F_{AED}\).
Subtract the term obtained by exchanging
\((C,p,a)\) with \((D,v,b)\). This gives the ordered fermionic
output. An invariant quadratic finite-counterterm matrix can replace
each delta; the argument holds coefficientwise without contracting
the free source colours. All entries of (12), for both dotted inputs,
are recorded and checked to be nonzero.

The independently completed source-pole result in
[chiral_mixed_source_matching.py](chiral_mixed_source_matching.py)
is the sum of the two completed spectator field strengths times the
full open pair pole. All additional original antifield, ghost and
gauge-fixing-mixing graphs are zero. Hence
\[
(S_{\rm fin}^{(1)},\delta\mathcal O^{(1)})
\tag{13}
\]
is exactly the negative pole part of (11)–(12), multiplied by the
**same full** regular coefficient (9). This contact is part of the
source identity.

For the exact polynomial coefficient
\(a_0+\epsilon a_1+\epsilon^2a_2\), the finite part means the
coefficient of \(\epsilon^0\) after
the complete open tensor is assembled. For every original colour
and spinor coefficient,
\[
\begin{aligned}
\operatorname{FP}\!\left[
(a_0+\epsilon a_1+\epsilon^2a_2)
\left(\frac1{6\epsilon}+\frac5{18}
-\frac16\log\frac{v^2}{\mu^2}\right)\right]
&=
a_0\left(\frac5{18}-\frac16\log\frac{v^2}{\mu^2}\right)
+\frac{a_1}{6},\\
\operatorname{FP}\!\left[
-(a_0+\epsilon a_1+\epsilon^2a_2)\frac1{6\epsilon}\right]
&=-\frac{a_1}{6}.
\end{aligned}
\tag{14}
\]
Their sum vanishes at \(a_0=0\).
For an arbitrary regular finite coefficient, combine the complete
meromorphic bubble and its source pole first. Their limit is exactly
\[
\begin{aligned}
&\lim_{\epsilon\to0}
\bigl(b_{\rm fin}(\epsilon)-r_{V,{\rm fin}}(\epsilon)\bigr)
\left[
\frac{1-\epsilon}{2(3-2\epsilon)}
e^{\gamma_E\epsilon}
\left(\frac{\mu^2}{v^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
     {\Gamma(2-2\epsilon)}
-\frac1{6\epsilon}\right]\\
&\qquad=
\bigl(b_{\rm fin}(0)-r_{V,{\rm fin}}(0)\bigr)
\left(\frac5{18}-\frac16\log\frac{v^2}{\mu^2}\right)=0 .
\end{aligned}
\]
Thus the normalization at \(\epsilon=0\) suffices; no positive-epsilon
normalization has been imposed.

This argument applies to regular finite-restoring coefficients.
A pole coefficient multiplying the finite ordinary bubble is **not**
assigned zero. Its full contact and source/partner pole extraction
remain in the mixed quantum-action-principle proof.

## 6. Result and replay

The ordinary finite action insertions, the full action-breaking
counterterm insertion and the internal-varied-field-strength source
bracket vanish before Laurent expansion. The external-varied-field-strength
finite bracket vanishes after its ordinary source-pole contact is
included and the stated finite normalization is applied.

Independent finite source/partner changes, the remaining ordinary
source-pole matching, other inputs, derivative sources, higher
coupling degrees and antifield outputs are outside this result.

```bash
python stage28/two_loop_mixed_bulk_counterterms.py --check
```

The certificate contains 2,011 exact checks: the new ordered species
census, complete open Clifford tensors, all possible barred-gaugino
curvature variations, the eight breaking Gaussian tensors, and the
nonzero cograph with its positive-epsilon contact cancellation.

