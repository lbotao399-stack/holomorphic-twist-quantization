# Source and partner matching for the leading cubic-source coefficient

This note identifies the source terms needed to pass from the prepared
direct \(E\) and \(\Delta_0\) graphs to the selected-rigid-ghost,
antifield-degree-zero \(\Lambda,V\) coefficient of
\(s_2(\mathfrak f^A\mathfrak f^B\mathfrak f^C)\) at coupling degree
three. All three colour labels remain free. The source has no added
derivatives. The calculation uses the original massless theory and the
regular local BMHV metric/Clifford basis.

The source prescription is the one used in the derivative calculation:
the full restored bulk action is normalized by \(b=r_V=0\); independent
finite changes of the original source and its classical partner are
zero. The ordinary source poles, including antifield terms, are retained.
Pole extraction is performed on complete open tensors before sewing.

Under these conditions the source/partner matching contributes no
additional finite coefficient beyond the prepared direct graph sum and
its specified lower-insertion subtraction. The statement is limited to
this input, coupling degree, rigid-ghost degree and output. It does not
compute other components of the two-loop charge or fix an independent
Noether-current normalization.

The proof has two nontrivial parts: pole extraction commutes with the
dimensionally continued variation on the relevant **ordinary source
counterterms**, and the extra finite evanescent terms selected by the
forest prescription have zero remaining physical graphs. These are not
general properties of dimensional regularization.

## 1. Keep the nonzero coloured classical partner

Let \(P=s_0\mathcal O\), with
\(\mathcal O=\mathfrak f^A\mathfrak f^B\mathfrak f^C\).
Its ordinary gauge-BRST rotation is retained; it is not set to zero.
Use the same original source and partner insertions on both sides of
the exact quantum-action-principle identity. With the bare source and
partner written as

\[
\begin{aligned}
\mathcal O_B&=\mathcal O_d+\hbar\delta\mathcal O^{(1)}
                         +\hbar^2\delta\mathcal O^{(2)},\\
P_B&=P_d+\hbar\delta P^{(1)}+\hbar^2\delta P^{(2)},
\end{aligned}
\]

the source identity is

\[
(\Gamma,R\mathcal O)-RP
=\bigl[(\Sigma_d,\mathcal O_B)-P_B\bigr]\cdot\Gamma
 +[\Delta\otimes\mathcal O_B]\cdot\Gamma.
\tag{1}
\]

Here \(R\) denotes the ordinary renormalized insertion with its complete
source/contact counterterms, as in [recovery.md](recovery.md). The
right-hand brackets are the original graph insertions of the displayed
bare densities with their proper contact subtractions. The counterterms
already contained in \(\mathcal O_B,P_B\) are not inserted a second
time. The
ordinary \(P\) graphs, including the rigid-ghost
\(\bar c\,\partial\Lambda\) mixing in the gauge-fixed action, cancel
in (1) as the **identical insertion** \(RP\). This cancellation does
not require a colour trace.

The local source differences at the next two orders are exactly

\[
\begin{aligned}
&(S_{{\rm ct},d}^{(1)},\mathcal O_d)
 +(S_d,\delta\mathcal O^{(1)})-\delta P^{(1)},\\
&(S_{{\rm ct},d}^{(2)},\mathcal O_d)
 +(S_{{\rm ct},d}^{(1)},\delta\mathcal O^{(1)})
 +(S_d,\delta\mathcal O^{(2)})-\delta P^{(2)}.
\end{aligned}
\tag{2}
\]

The first line is inserted at one further loop; the second is a local
tree insertion. These are the terms that must be matched to the source
forests. Dropping them merely because the requested output has no
antifield would be incorrect.

## 2. Complete ordinary source-pole basis

Restore the constant chiral rigid ghost as a spurion when counting
dimension and Lorentz spin. The antifield term in the completed
\(\mathfrak f_{++}\) is its original \(\xi\lambda_-^\ddagger\)
term, with the fixed value of \(\xi\) understood in the repository's
component formulas. It has dimension two and maximal undotted spin
one, like the field-strength term. Thus the cubic source has dimension
six and maximal undotted spin three. Only rigid-ghost degrees zero
and one can contribute to the selected field output.

All original fields, ordinary ghosts, the nonminimal pair and their
antifields are included. Their dimensions are the original action's
four-dimensional engineering dimensions; the coupling and common
dimensional-regularization scale factors are kept outside the local
tensor basis. A barred derivative carries spin \((1/2,1/2)\), while a
hatted derivative and a hatted vector component are scalars under the
barred rotation group. Antifields have dimension four minus that of
their paired field, the dual Lorentz representation, opposite parity
and ghost number minus one minus that of the field. The rigid ghost
has dimension \(-1/2\), spin \((1/2,0)\) and ghost number one.

For these original renormalizable vertices, including the antifield
vertices, the number of external original field/antifield legs is

\[
\text{source factors}+\text{coupling degree}
-2\,\text{loop degree}.
\tag{3}
\]

Consequently \(\delta\mathcal O^{(1)}\) at degree \(g^2\) has
three legs, and \(\delta\mathcal O^{(2)}\) at degree \(g^3\) has
two. Requiring dimension six, ghost number zero, even parity and
undotted spin three gives precisely these possible families:

| source pole | original fields | rigid ghost degree | barred derivatives | hatted derivatives |
|---|---|---:|---:|---:|
| \(\delta\mathcal O^{(1)}\), degree \(g^2\) | \(VVV\) | 0 | 3 | 0 |
| same | \(\lambda^\ddagger VV\) | 1 | 2 | 0 |
| \(\delta\mathcal O^{(2)}\), degree \(g^3\) | \(VV\) | 0 | 4 | 0 |
| same | \(\lambda^\ddagger V\) | 1 | 3 | 0 |

Every vector in this table is barred. Every surviving family saturates
its maximum undotted spin: every free undotted field and derivative
index is the original \(+\) index. The corresponding derivative
placements, dotted contractions and unreduced colour coefficients are
unrestricted.

The executable enumeration tests 399 and 162 candidate rows for the
first two source-pole cases, respectively. It includes hatted vectors,
both Weyl components, \(D,c,\bar c,B\), all their antifields, and every
distribution of barred/hatted derivatives allowed by dimension. It
uses only necessary spin bounds and tensor-product parity; the surviving
superset is already exactly the table above. Thus no omitted candidate
is removed by assuming an equation of motion or a cohomology class.

For the ordinary one- and two-site subcounterterms the same count gives

\[
\begin{array}{c|c}
\text{one-site, dimension two}&
\partial_{+\dot a}V_+{}^{\dot a},\quad \xi\lambda_-^\ddagger\\
\text{two-site, dimension four}&
VV\text{ with two barred derivatives},\quad
\xi\lambda^\ddagger V\text{ with one barred derivative}.
\end{array}
\tag{4}
\]

These are families of local tensors, not assignments of their
counterterm coefficients. In particular the ordinary two-site source
has no local two-fermion or hatted-vector counterterm at this degree.

### No hidden hatted Clifford scalar is being discarded

The field families have no spinor index. The antifield families have
exactly one external antifield spinor and one rigid spinor. There is no
free hatted vector or momentum with which a non-scalar antisymmetric
hatted Clifford word could contract. In the original metric/Clifford
basis, a fully contracted hatted word therefore reduces to the identity
times a scalar polynomial in \(d-4\). A hatted Levi-Civita tensor or
a singular inverse-dimensional change of basis is not introduced.

Such scalar dimension dependence belongs to the Laurent coefficient.
It is not a separate evanescent ordinary-source tensor.

### Auxiliary-mass source terms are excluded independently

An auxiliary mass is a Lorentz scalar. A factor of its square replaces
two derivative dimensions and supplies no undotted spin. The same
complete enumeration has no allowed source tensor with any positive
power of the auxiliary mass squared, through dimension six, for the
ordinary three-field and two-field source poles above. It also has no
allowed such tensor for the three-field, four-field or overall two-field
source variations that can enter this coefficient. All fifteen cases
are recorded explicitly in the certificate.

Thus an auxiliary-mass rearrangement does not introduce a missing
highest-spin source counterterm here. A source-only four-field tadpole
also has at most two external derivatives, so it cannot supply the
requested mass-independent external-degree-four coefficient. Ordinary
bulk auxiliary-mass counterterms retain the separate zero-remaining-graph
proof in the bulk packets.

## 3. Pole extraction and the continued variation commute here

Denote complete minimal pole extraction by \(K\). On each local basis
element in the table, \(S_d\) has coefficients independent of
\(\epsilon\). Varying a barred vector uses the original barred
supersymmetry transformation. Varying the single gaugino antifield
introduces the full equation of motion, including

\[
\left[C_d\hat\gamma^m\hat\partial_m\Lambda\right]_{\lambda_-}
\quad\text{and its covariant-derivative completion}.
\tag{5}
\]

Equation (5) is an **open** hatted tensor. The input basis had no hatted
word with which it could form a closed factor \(d-4\). It must remain
in the pole counterterm and be sewn into the remaining graph. Introducing
it does not introduce an epsilon-dependent coefficient into the linear
map on the local basis.

It follows, coefficient by coefficient in the complete local tensor
space, that

\[
K(S_d,\text{ordinary source amplitude})
=(S_d,K\,\text{ordinary source amplitude})
\tag{6}
\]

on the source-pole sectors just classified. With double poles retained,
the possible extra finite terms would be the coefficient of
\(\epsilon\) in that linear map acting on a simple pole, or its
coefficient of \(\epsilon^2\) acting on a double pole. Both coefficients
are zero here.
In particular, the physical three-vector source pole has no
epsilon-dependent variation coefficient. The antifield-containing
three-field pole adds the open tensor (5), not an internal dimension
trace.

This conclusion is not inferred from a four-dimensional external-state
limit. The open term (5) survives in (6). The certificate includes a
negative control: multiplication by an explicit \(\epsilon\) does
not commute with pole extraction on \(1/\epsilon\), and would give a
nonzero finite difference. The basis proof excludes precisely that
mechanism in the present ordinary source sectors.

### The one-loop source pole is the direct source-forest pole

Apply the unrenormalized one-loop source action-principle identity and
take its complete local pole. The ordinary source, bulk and partner
counterterms are minus their respective poles. Equation (6) therefore
gives

\[
\begin{aligned}
&(S_d,\delta\mathcal O^{(1)})
 +(S_{{\rm ct},d,\rm sing}^{(1)},\mathcal O_d)
 -\delta P^{(1)}\\
&\hspace{8mm}
=-K\left\{
 G_{E_{\mathcal O}}^{(1)}
 +G_{\Delta_0\otimes\mathcal O}^{(1)}
\right\}
\end{aligned}
\tag{7}
\]

in the relevant source-pole sector, with all original open indices.
The superscript labels the ordinary one-loop graphs, before their
source pole is subtracted. The fixed original-source antibracket in
the bulk term does not close a hatted word: at this ghost degree it
differentiates at most one source antifield or a barred vector. Finite
bulk restoration is kept separately, and its remaining graphs were
calculated in [chiral_finite_bulk.md](chiral_finite_bulk.md) and
[two_loop_delta_counterterms.md](two_loop_delta_counterterms.md).

Thus the first line of (2), inserted at one further loop, is reproduced
by the complete open source poles in the direct \(E/\Delta_0\) forest
sum, together with the separately retained bulk terms. This is a pole
identity of sums of original graphs; it need not hold for an individual
Wick contraction considered in isolation.

The low-coupling source calculation in
[two_loop_source_low_order.py](two_loop_source_low_order.py) proves
\(\delta\mathcal O^{(1)}\) at degrees zero and one in \(g\) is zero.
Hence \((S_{{\rm ct},d}^{(1)},\delta\mathcal O^{(1)})\) cannot
contribute at degree three. A loop-two bulk counterterm starts at
degree four. In the remaining second line of (2), \(\delta\mathcal
O^{(2)}\) and \(\delta P^{(2)}\) are pure poles in the zero-finite-source
prescription. Equation (6), now including double poles, produces no
additional finite local term. Their role is the remaining overall
minimal subtraction.

## 4. The finite source-forest subtraction is the lower insertion

At one loop a connected one-particle-irreducible graph has two internal
half-edges at its source vertex. Otherwise a vertex of degree one,
and hence a bridge, would be necessary. A source-only loop is a
polynomial tadpole. Therefore a non-tadpole degree-two one-loop source
kernel touches at most two original factors. The third factor is an
untouched original spectator.

If a nonlinear spectator uses one power of \(g\), the interacting
two-site kernel would have degree one. That kernel is zero: the
ordinary source case is the low-order calculation cited above, and
the evanescent source case is the original scalar-weighted bubble
identity in [two_loop_bulk_forests.md](two_loop_bulk_forests.md).
Thus every nonzero local degree-two one-loop variation is the
one-site or two-site kernel times original **linear** spectators.

For a proper subgraph containing the actual evanescent variation,
its physical finite term comes from an internal \((d-4)/\epsilon\).
The original one-loop calculation, with \(b=r_V=0\) and zero finite
source/partner changes, identifies the sum of these physical terms
with \(s_1\mathcal O\). The direct action-breaking family at this
one-loop coupling degree has no compatible \(\mathfrak f^3\) field
graph. Consequently inserting the negative physical finite term in
the remaining graph is exactly the required
\(-R^{(1)}s_1\mathcal O\).

There are two possible differences between that physical lower
insertion and the engine's broader rule. Both have zero remaining
graphs at the requested coefficient.

### Finite open-hat source continuations

The field-variation enumeration below is at rigid-ghost degree one.
At rigid-ghost degree zero, the original pure-SYM BMHV action preserves
ordinary gauge BRST exactly. Minimal subtraction and the gauge-covariant
field/source normalization preserve that identity, so there is no
quantum deformation of the ordinary gauge transformation to sew to a
rigid-ghost gauge-fixing vertex. The nonzero classical coloured gauge
partner is still retained as the identical \(RP\) in (1).

The complete dimension/spin count of a one-site field variation gives
the physical barred-gaugino derivative and an open hatted derivative
of the undotted gaugino. For a two-site field variation it gives exactly

| field output | barred derivatives | hatted derivatives |
|---|---:|---:|
| \(\bar\lambda V\) | 2 | 0 |
| \(\lambda_+ V\) | 1 | 1 |
| \(\lambda_+\hat V\) | 2 | 0 |

All barred vectors and derivatives again have their maximal original
\(+\) index. The hatted derivative term, including every possible
derivative placement, has a remaining gaugino–vector bubble whose
even-hatted numerator contains

\[
\sum_\mu
[C\gamma^\mu]_{\lambda_-,a}\sigma^\mu_{+\dot a}=0
\qquad (\dot a=\dot+,\dot-).
\tag{8}
\]

Its remaining branch is odd in the hatted loop momentum. Both complete
original rows in (8) are checked explicitly.

For the hatted-vector case, maximal spin and the two dotted derivative
indices force a unique momentum polynomial. If the original pair
momenta are \(u,v\), it is

\[
\varepsilon^{\dot a\dot b}u_{+\dot a}v_{+\dot b}
\left[C_d\hat\gamma^m\Lambda\right]_{\lambda_-}\hat V_m,
\tag{9}
\]

times an arbitrary unreduced colour coefficient. Two derivatives on
the same momentum give zero by antisymmetry. Higher closed hatted
words only change the scalar coefficient of (9).

In the remaining graph \(u=k\), \(v=p-k\). The complete hatted-vector
sewing is

\[
\sum_m\hat\gamma^m
 (\bar{\slashed k}+\hat{\slashed k})\hat\gamma_m
=(d-4)\bar{\slashed k}+(d-6)\hat{\slashed k}.
\tag{10}
\]

The second term is odd in \(\hat k\). In the first, the scalar
polynomial is \(\varepsilon(k_+,p_+)\). Its product of Gaussian
means is zero. Its covariance is the original row

\[
2[C\gamma^\mu]_{\lambda_-,a}
\frac{\delta\mathfrak f_{\rm lin}(p)}{\delta V^\mu(p)}=0.
\tag{11}
\]

Thus the full remaining graph of (9) vanishes as well. The program
checks (10) in complete eight- and sixteen-dimensional Clifford
matrices, retains every open output spinor, and independently evaluates
the Gaussian mean and covariance in (11). The numerator before that
integration is nonzero; its vanishing is not presumed at the open
subgraph stage.

Every finite open-hat continuation selected by the local source rule
is therefore irrelevant to this physical coefficient. This conclusion
is special to the present zero-derivative input and leading coupling
degree; it is not a general permission to remove evanescent sources.

### A source subloop with the actual evanescence outside it

The engine marks a subgraph containing the composite source as special
even when the \(E_{\mathfrak f}\) factor is external to that inner
loop. Such an ordinary one- or two-site source loop may have an
internal dimension scalar multiplying its pole. It must not be
identified with a physical one-loop anomaly merely from that scalar.

The ordinary source basis (4) shows that its vector indices and
derivatives are entirely barred and have the original \(+\) index.
When it is sewn to the remaining \(E_{\mathfrak f}\) bubble, the
even-hatted term is (8) times a scalar polynomial; the other term is
odd in the hatted loop momentum. Its remaining graph is zero for any
coefficient, including an arbitrary internal-dimension finite tail.
An external linear \(E_{\mathfrak f}\) has zero physical hatted
momentum. An external nonlinear \(E_{\mathfrak f}\) instead leaves
a hatted/barred source tadpole, which is zero.

In the \(\Delta_0\) family, an ordinary source subcounterterm has
no compatible remaining field-species graph at this coupling degree.
A proper subloop containing the breaking but no composite source
produces a local quadratic or cubic breaking counterterm. The complete
tensor calculation in [two_loop_delta_counterterms.md](two_loop_delta_counterterms.md)
shows that its remaining graph is zero, for arbitrary singular or
finite scalar coefficients.

Hence the broad special guard does not introduce an extra physical
finite term here.

## 5. Identification and limits

Equations (1), (6) and (7) retain the nonzero coloured partner and all
source-antifield contacts appearing in its Batalin–Vilkovisky variation.
The low-order source result removes the mixed
\((S_{{\rm ct},d}^{(1)},\delta\mathcal O^{(1)})\) term at degree
three. The ordinary, finite-restoring and action-breaking bulk
remaining graphs have been separately calculated to be zero. The
second-order local source difference has no finite pole-extraction
commutator. Finally, the physical finite source subtraction is
\(-R^{(1)}s_1\mathcal O\), while its additional evanescent terms have
zero remaining graphs by (8)–(11).

The complete prepared direct \(E/\Delta_0\) graph sum, followed by
overall minimal subtraction, therefore gives the stated component of
\(s_2\mathcal O\) in this original source prescription. There is no
additional uncomputed finite source/partner coefficient in this
component under the declared assumptions.

This conclusion requires the **complete** original graph sum and its
full open tensor forests. The present certificate does not substitute
for that amplitude calculation or assign its numerical value. It does
not identify arbitrary source schemes, other derivative words, other
outputs, higher powers of \(g\), or the complete two-loop Noether
charge. The joint physical-current identification remains the one
specified in [recovery.md](recovery.md) and Stage 23.

```bash
python stage28/chiral_source_matching.py --check
```

The certificate contains 473 exact checks, the complete local field
enumerations, the open Clifford replays, a nonzero unintegrated
evanescent negative control, and the explicit pole-commutator negative
control.
