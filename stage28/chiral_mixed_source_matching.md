# Source and partner matching for the leading mixed two-loop coefficient

This note concerns the original completed source
\(\mathfrak f^A\mathfrak f^B\bar\lambda^E_{\dot a}\), without
added derivatives, at coupling degree three and loop degree two.
Both input dotted indices, all three input colours, both output
colours, and all sixteen original Majorana output entries are retained.
Physical external momenta are arbitrary four-vectors. Subgraph-external
hatted momenta and complete open hatted words remain until sewing.

The source and its nonzero classical partner have zero independent
finite counterterms. The full restored bulk action has
\(b_{\rm fin}(0)=r_{V,{\rm fin}}(0)=0\), as in
[finite_normalization.md](finite_normalization.md). Regular positive
powers of \(\epsilon\) in those finite bulk coefficients are retained.
All pole extractions use the same regular local metric/Clifford basis
and modified minimal-subtraction scale convention as the original
graph calculation.

Under these conditions, the complete prepared direct graph sum, with
its stated lower-insertion subtraction and overall minimal
subtraction, gives this **full original-index component** of
\(s_2\). There is no additional finite source/partner coefficient in
this channel. The result requires the complete graph sum and the
separate mixed bulk-counterterm proof; the present note assigns no
numerical two-loop amplitude.

The mixed source requires its own argument. Its ordinary one-loop
counterterm at coupling degree one is nonzero, and genuine evanescent
ordinary source tensors occur. Neither fact occurs in the corresponding
cubic-field-strength argument.

## 1. The coloured partner remains present

Write \(\mathcal O=\mathfrak f^A\mathfrak f^B
\bar\lambda^E_{\dot a}\) and retain \(P=s_0\mathcal O\).
The exact original source identity is

\[
(\Gamma,R\mathcal O)-RP
=\bigl[(\Sigma_d,\mathcal O_B)-P_B\bigr]\cdot\Gamma
 +[\Delta\otimes\mathcal O_B]\cdot\Gamma.
\tag{1}
\]

The brackets on the right denote original bare-density graph insertions
with their proper contact counterterms. The source counterterms already
inside \(\mathcal O_B,P_B\) are not inserted again. The odd breaking
precedes the odd source in the second insertion; the equivalent
source-first engine family has its explicit minus sign.

Ordinary partner graphs, including the rigid-ghost
\(\bar c\,\partial_M\Lambda\) mixing, cancel as the identical
renormalized insertion \(RP\). They are not declared zero and no
colour trace is imposed. At rigid-ghost degree zero the ordinary
gauge-BRST identity is exact in pure-SYM BMHV and in the prescribed
gauge-covariant source normalization. Its quantum deformation is zero;
the nonzero classical coloured partner still appears in (1).

The local differences at the next two loop orders are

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

The first line is evaluated at one further loop. The second is a local
tree insertion. In particular the mixed bracket in the second line
cannot be discarded here.

## 2. The complete ordinary source pole at degree one

The independent original-vertex computation in
[chiral_mixed_open_pole.md](chiral_mixed_open_pole.md) gives

\[
\left[\mathfrak f^A\bar\lambda^E_{\dot a}
\right]^{(1)}_{\Lambda^C(p),\,\rm pole}
=\frac{i g F_{AEC}}{6(16\pi^2)\epsilon}
\left[\slashed p\slashed H(p)\Lambda^C(p)\right]_{\bar\lambda_{\dot a}}.
\tag{3}
\]

Here \(H_\mu(p)=\delta\mathfrak f_{\rm lin}(p)/\delta V^\mu(p)\)
is the original linear curvature tensor, and \(p\) in the first
slash contains **both** barred and hatted components. The field
subscript means the original source spinor row, not a restriction on
the output spinor.

The four additional possible one-loop source families are evaluated
explicitly:

| Original family | Complete reason its pole vanishes |
|---|---|
| Gauge ghost vertex and rigid gauge-fixing mixing | The mixing slash cancels its adjacent full fermion propagator; the original barred source row then annihilates the chiral rigid spinor. |
| Vector-antifield gauge vertex and the same mixing | The identical full-slash cancellation applies. |
| Auxiliary-antifield supersymmetry vertex | The barred part of (3), evaluated on the original rigid spinor, has zero chirality block. The hatted part contains one antisymmetric hatted gamma matrix between the same commuting constant spinor. |
| Nonlinear source-only vector tadpole | The complete antisymmetric curvature tensor has zero metric trace. |

The complete source-antifield pair has only one propagating field leg
and therefore cannot form a one-particle-irreducible loop. The same
argument excludes free action-antifield vertices with one propagating
leg. The certificate enumerates all twenty-five allowed degree-one
source/action/mixing families before applying these tensor zeros.

For the mixing cancellation the full identity is

\[
(\bar{\slashed k}+\hat{\slashed k})^2=-k^2,
\tag{4}
\]

with every hatted component retained. For the auxiliary-antifield
case, the remaining hatted bilinear is zero because
\((\hat C\Gamma^m)^T=-\hat C\Gamma^m\), for any commuting
constant spinor satisfying the original prescription.

In the three-factor source, a one-loop graph touches at most two
factors. The ordinary \(\mathfrak f\mathfrak f\) degree-one kernel
is exactly zero by
[two_loop_source_low_order.md](two_loop_source_low_order.md).
Consequently the complete degree-one pole of \(\mathcal O\) is the
sum of (3) times the untouched **completed** other field strength,
once for each of the two field-strength positions. Its counterterm is
the negative of this pole. No additional ghost or antifield term is
missing from this statement.

## 3. Ordinary source tensors and pole extraction

The source has engineering dimension \(11/2\), undotted spin two,
dotted spin \(1/2\), ghost number zero and odd parity. Restoring the
rigid ghost as a spurion gives dimension \(-1/2\), undotted spin
\(1/2\), ghost number one and even parity for that ghost.

The certificate includes every original field, ordinary ghost,
nonminimal field and antifield. For each candidate it checks dimension,
ghost number, parity, both spin bounds and tensor-product parity,
including every possible barred/hatted derivative distribution. Its
necessary superset has the following sizes:

| Ordinary source-pole sector | Surviving field/derivative families |
|---|---:|
| \(\mathfrak f\bar\lambda\), one loop, degree one | 7 |
| \(\mathfrak f\bar\lambda\), one loop, degree two | 14 |
| \(\mathfrak f\mathfrak f\bar\lambda\), one loop, degree one | 16 |
| Same source, one loop, degree two | 23 |
| Same source, two loops, degree two, one output field | 7 |
| Same source, two loops, degree three | 16 |

The lists are stored without deleting the genuine evanescent families.
At one loop the cycle has exactly two internal half-edges at its source.
Thus the actual counterterms factor through a one-site or two-site
kernel and untouched original factors. This excludes, for example, a
putative three-undotted-fermion counterterm inferred only from the
coarse three-field spin bound. A nonlinear spectator is retained: it
multiplies the nonzero ordinary degree-one pole (3).

The relevant ordinary two-site field tensors are

\[
\begin{array}{c|cc}
\text{fields}&\text{barred derivatives}&\text{hatted derivatives}\\
V\bar\lambda&1&0\\
V\lambda_+&0&1\\
\hat V\lambda_+&1&0 .
\end{array}
\tag{5}
\]

The last two rows contain a genuine open hatted gamma matrix. The
antifield and ghost families are retained separately in the full list.

### Actual antifield paths, not a scalar trace assumption

For the two-loop overall ordinary source pole, the only antifield whose
free variation can yield two output fermions is the gaugino antifield.
The complete degree-three source/action census gives:

| Antifield origin | Non-tadpole labelled attachments | Bound on its open hatted word |
|---|---:|---:|
| Completed source factor | 314 | 0 |
| Original supersymmetry curvature vertex | 520 | 2 |
| Gauge-antifield vertex and rigid mixing | 120 | 2 after (4) |

All source nonlinearities at this degree are included. In the last
row, the actual bounds zero, one and two occur in four, sixty-eight
and forty-eight attachments. The twenty-four possible hatted
three-vector branches have numerator
\(H(k)\cdot H(q)\,(k-q)_{\hat m}=0\) and are recorded separately.
The 120 source/bulk polynomial tadpoles are also recorded separately.
There are forty-two source/action families in this enumeration.

A completed source antifield is an untouched rigid-spinor pairing.
An action supersymmetry antifield has the original
\(\Sigma^{MN}\xi\), hence at most two hatted gamma matrices.
For the gauge-antifield possibility the exact mixing cancellation (4)
is performed before counting the remaining open path. Its vector
attachments are forced barred except for the explicitly zero
three-vector branches just described. These are graph and matrix
statements, not an assumed supersymmetry Ward identity.

The rank-one and rank-two hatted bilinears are antisymmetric between
the same commuting constant spinor. They vanish whenever that
antifield path becomes a physical external fermion after the free
barred equation-of-motion variation. Its hatted equation-of-motion
piece has a physical external hatted derivative and is zero there.
Closed scalar hatted words are first reduced into their full Laurent
coefficients. They are not a new evanescent operator basis element.

In particular, a rank-three tensor is **not** being removed by a
general trace identity. Such an identity is false, as the exact
quartic counterexample in
[chiral_hat_state.md](chiral_hat_state.md) demonstrates. The actual
ordinary-source antifield path bound excludes that ambiguity in the
present pole matching.

### The continued variation does not create an extra finite commutator

On the physical local source tensors, the original barred variation
has coefficients independent of \(\epsilon\). On the evanescent
rows of (5), varying a hatted vector introduces a second **open**
fermion path. It does not close an internal hatted dimension trace.
Varying a fermion or antifield appends the original derivative or
curvature matrix at an open endpoint. All original hatted momenta,
vector indices and cross-path words remain explicit in that operation.
No dimension-dependent Fierz change of basis is applied.

The degree-one hatted pole in (3) is equally important. Its linear
curvature variation contains an apparent rank-three word. The two
hat momenta are identical, so the exact Clifford identity reduces it
to rank one:

\[
\hat{\slashed p}\,
\frac{\hat{\slashed p}\hat{\slashed V}
      -\hat{\slashed V}\hat{\slashed p}}2
=-\hat p^2\hat{\slashed V}
 +(\hat p\cdot\hat V)\hat{\slashed p}.
\tag{6}
\]

The resulting constant-spinor bilinear is zero. The nonlinear
two-hatted-vector curvature need not be zero; it is retained. At this
coupling it gives a three-boson source, which has no one-loop
one-particle-irreducible two-fermion remaining graph with the sole
allowed gaugino–vector vertex.

Complete pole extraction therefore matches the one-loop source QAP
without a missing finite local term in the requested original-index
coefficient:

\[
\begin{aligned}
&(S_d,\delta\mathcal O^{(1)})
 +(S_{{\rm ct},d,\rm sing}^{(1)},\mathcal O_d)
 -\delta P^{(1)}\\
&\hspace{5mm}=-K\left\{
G_{E_{\mathcal O}}^{(1)}+
G_{\Delta_0\otimes\mathcal O}^{(1)}\right\}.
\end{aligned}
\tag{7}
\]

All open evanescent poles on the right are kept for the remaining
loop. Equation (7) concerns the sum of original graphs and contact
terms; it is not asserted for each isolated Wick contraction.
The ordinary gauge sector cancels in its exact source/partner
identity before it can be combined with a rigid mixing vertex.

For the two-loop local terms in the second line of (2),
\(\delta\mathcal O^{(2)}\) and \(\delta P^{(2)}\) are pure poles.
The physical source variation has no epsilon-dependent coefficient.
Every additional hatted tree tensor either has a physical external
hatted momentum or one of the rank-one/two constant-state bilinears
just classified. Thus simple and double poles supply overall minimal
subtraction, with no additional finite commutator.

The singular part of
\((S_{{\rm ct},d}^{(1)},\delta\mathcal O^{(1)})\) is also retained.
At degree three it acts on the complete degree-one pole in section 2.
Its physical free kinetic/vector-antifield part is a product of pure
poles with epsilon-independent original spinor tensors. Its hatted
pieces have the external hatted derivatives or zero constant-state
bilinears described above. It adds no uncomputed finite tree term.
It is not declared zero as a meromorphic local insertion.

There is also a lower-coupling overall source pole:
\(\delta\mathcal O^{(2)}\) at degree two can have one output field,
whose nonlinear classical variation costs the remaining power of
\(g\). This case is enumerated separately. Its complete possible
families are

\[
\begin{array}{c|cc}
\text{ordinary source field}&\text{barred derivatives}&\text{hatted derivatives}\\
\lambda&3&1\\
\bar\lambda&4&0\\
\xi\bar c&3&1\\
\xi V^\ddagger&2&1\\
\xi\hat V^\ddagger&3&0\\
\xi D^\ddagger&3&1\\
\xi B^\ddagger&3&1 .
\end{array}
\tag{7a}
\]

Every coefficient in the last five rows is a bilinear of the two
original fixed commuting spinors, with exactly one free hatted vector
index or hatted derivative. There is only one external momentum.
Metric/Clifford reduction therefore leaves a single antisymmetric
hatted gamma matrix, times scalar coefficients. Its constant-spinor
bilinear is identically zero, before varying the antifield. In
particular the possible nonlinear gaugino-current variation of a
vector antifield has no source coefficient to multiply. The first
two rows can vary nonlinearly into bosons or ordinary-ghost fields,
but cannot give the requested two-fermion tree output. Thus this
lower-coupling overall sector adds no finite or pole term to the
coefficient under discussion.
Adding any positive power of an auxiliary mass squared lowers the
maximum possible undotted spin in this one-field list to at most
\(3/2\), below the required spin two. It cannot restore an omitted
one-field antifield coefficient.

## 4. Finite source forests and the lower insertion

The physical finite internal-dimension tails of proper subgraphs
containing the actual evanescent variation give the original
\(s_1\mathcal O\), in the fixed one-loop source and full-action
normalization. Their negative remaining graphs are exactly
\(-R^{(1)}s_1\mathcal O\). The one-loop kernels used here retain
every original spinor output and both one-site equation-of-motion
terms, as in [derivative_theorem.md](derivative_theorem.md).

The degree-one physical one-loop variation is zero. The possible
rank-three numerator with one external hatted vector is
\(\hat k\wedge\hat p\wedge\hat V\); its full one-momentum
Gaussian mean is zero since the mean of \(\hat k\) is a scalar
multiple of \(\hat p\). This is a tensor-integration identity,
not the deletion of an odd Clifford word. Its nonlinear source-only
tadpole is zero. A degree-one ordinary pole with the actual evanescence
outside the subgraph remains present, as in (3).

There are three possible differences from the physical lower insertion.

### 4.1 Finite open-hatted source continuations

A two-site two-fermion variation has exactly the following field and
derivative families:

\[
\begin{array}{c|cc}
\text{fields}&\text{barred derivatives}&\text{hatted derivatives}\\
\lambda\lambda&1&0\\
\lambda\bar\lambda&0&1\\
\bar\lambda\bar\lambda&1&0 .
\end{array}
\tag{8}
\]

The physical coefficients, including the zero undotted entries, are
the complete one-loop result. For an additional hatted continuation,
the remaining one-loop graph has one original spectator field strength
and one gaugino–vector vertex. Exactly one source fermion must remain
external.

If that external path carries a rank-one or rank-two hatted blade,
its constant-state bilinear is zero. If the only hatted derivative
is on the internal undotted fermion, the complete even-hatted
remaining row is

\[
\left[
C_d\hat{\slashed k}
(\bar{\slashed k}+\hat{\slashed k})
\slashed H(p-k)\right]_{\lambda_-,a}^{\rm even\ in\ \hat k}=0.
\tag{9}
\]

The odd-hatted part integrates to zero. Every derivative placement is
covered because the physical external hatted momenta vanish and the
only remaining hatted derivative is the same internal momentum up to
sign. The saturated undotted spin in the middle row of (8) fixes the
original \(\lambda_-\) row in (9). The identity keeps the output
index \(a\) open and is checked in all eight and sixteen original
open-spinor entries of the explicit Clifford realizations.

A possible rank-three pair is not excluded by dimension alone.
It is excluded by the independent complete leading-graph certificate
[two_loop_mixed_hat_certificate.py](two_loop_mixed_hat_certificate.py).
All 3,724 propagator branches per input dotted index are checked.
Each of the eight possible rank-three pairs has the literal adjacent
source/propagator product
\(\hat{\slashed k}\hat{\slashed k}=-\hat k^2\).
Its rank-three exterior coefficient is zero before Taylor expansion,
pole extraction or integration. If both matrices are inside a proper
subgraph, the identity holds before its Taylor expansion and pole
selection. If the source vertex is inside but its adjacent propagator
is outside, the source hatted slash is an open external-momentum
matrix independent of epsilon. It factors through the inner Taylor
operation and \(K\), then remains adjacent to the outside propagator
in the remaining graph. The exact identity is therefore preserved
also across this subgraph boundary.

Other unmatched higher blades cannot make a scalar after complete
hatted integration: the only invariant contraction tensors are
metrics, and an antisymmetric blade cannot contract its own indices
with those metrics. This is separate from the pointwise equal-momentum
identity. No additional state or trace prescription is imposed.

### 4.2 The evanescent factor is outside an ordinary source subloop

At degree one the ordinary \(\mathfrak f\bar\lambda\) bubble has
one fermion propagator and a barred vector vertex. Its hatted term is
the single open subgraph-external slash in (3). There is **no closed
internal hatted dimension trace**. The exact scalar coefficient
\((d-2)/(4(d-1))\) has a regular epsilon expansion, but that regular
expansion is not the engine's finite internal-dimension subtraction.
In particular its ordinary finite bubble is not removed.

At degree two an ordinary physical two-site source pole is a barred
highest-undotted-spin tensor. Sewn to the external evanescent factor,
its even-hatted part contains the original zero row
\([C\gamma^\mu]_{\lambda_-,a}\sigma^\mu_{+\dot b}=0\).
Its odd-hatted part integrates to zero. The genuine evanescent rows
of (5) either have the zero remaining row (9), a physical external
hatted derivative, or a rank-one external constant-spinor bilinear.
Thus any finite internal-dimension scalar selected by the broader
source guard has zero remaining graph here.

In the action-breaking family, a degree-one ordinary source subloop
likewise has no such internal trace. A degree-two ordinary source
subloop has no compatible remaining field-species graph with only the
degree-one breaking left. A breaking subloop without the source gives
a local quadratic or cubic breaking counterterm; its complete mixed
remaining graph is zero by
[two_loop_mixed_bulk_counterterms.md](two_loop_mixed_bulk_counterterms.md).

### 4.3 Higher local source contacts and auxiliary masses

A degree-three one-loop source contact has four fields. Its only
possible remaining one-loop graph is a source-only tadpole. A contact
with a two-fermion remainder has at most one external derivative and
cannot produce the requested
mass-independent external-degree-three coefficient.

The complete ordinary three-field and two-field source-pole bases
admit no positive power of an auxiliary mass squared. At the two-site
variation level an auxiliary-mass term can have fields \(V\hat V\),
but no two-fermion family. With the untouched field-strength spectator,
the resulting three-boson source has no target one-particle-irreducible
remaining graph. Bulk auxiliary-mass terms retain the separate exact
mixed bulk proof. No massive tadpole is assigned the value of a
massless original source graph.

## 5. Positive-epsilon finite bulk coefficients

The nonzero finite bulk topology has the varied field strength
external and the ordinary pair (3) in the loop. Its coefficient is
\(b_{\rm fin}(\epsilon)-r_{V,{\rm fin}}(\epsilon)\).
The complete degree-one source counterterm in section 2 supplies
the negative pole of that very pair through
\((S_{{\rm ct},d,\rm fin}^{(1)},\delta\mathcal O^{(1)})\).

Therefore one must combine the bare pair and its source pole before
taking the limit:

\[
\begin{aligned}
&\bigl[b_{\rm fin}(\epsilon)-r_{V,{\rm fin}}(\epsilon)\bigr]
 \left\{\text{ordinary pair amplitude}
       -\text{its complete source pole}\right\}\\
&\hspace{30mm}\xrightarrow[\epsilon\to0]{}0.
\end{aligned}
\tag{10}
\]

The braces are finite, while the bracket tends to zero. Positive
epsilon coefficients multiplying the unrenormalized pair pole cancel
exactly against the mixed local source term. No normalization of all
positive epsilon coefficients is required.

This cancellation applies to regular finite-restoring coefficients.
A singular bulk coefficient multiplying the finite ordinary pair is
not zero and remains in the full pole/QAP matching (7). The certificate
contains both negative controls: the isolated regular cograph would
give a spurious finite residue, and a singular coefficient cannot be
removed by the finite normalization.

The full original-index bulk computation, its \(b-r_V\) sign,
the original source-pole contact, and every other finite action,
antifield and action-breaking remaining graph are independently
evaluated in
[two_loop_mixed_bulk_counterterms.md](two_loop_mixed_bulk_counterterms.md).
Its 2,011 exact checks have been replayed independently here.

## 6. Identification and boundary

Equations (1)–(10) retain the nonzero coloured partner, the nonzero
degree-one ordinary source pole, its full open hatted continuation,
all mixed bulk/source contacts, and every original output index.
The only physical finite proper-source subtraction is
\(-R^{(1)}s_1\mathcal O\). The extra evanescent source tails have
zero full remaining graphs. The second-order local source terms
supply overall minimal subtraction without an additional finite
pole-extraction commutator. Regular finite bulk coefficients contribute
zero after their source-pole contact is included.

The complete prepared original \(E/\Delta_0\) graph sum thus
identifies the specified full original-index \(s_2\) coefficient.
A global zero of any undotted output tensor established in that graph
sum is preserved by this matching; no output is discarded to obtain
the conclusion.

This statement is limited to the original zero-derivative mixed word,
the leading coupling degree, the selected rigid ghost and field
outputs. It is not a universal rule for hatted spinor states, arbitrary
finite source changes, additional derivatives, higher coupling degrees,
antifield outputs or the full two-loop Noether charge. The common
physical-current identification remains the one specified in
[recovery.md](recovery.md) and Stage 23.

```bash
python stage28/chiral_mixed_source_matching.py --check
```

The packet contains 479 exact checks, all ordinary local family lists,
the complete degree-one and degree-two pair species censuses, the
actual degree-three two-loop antifield-path census, open Clifford
identities and the finite-counterterm negative controls. The amplitude,
the leading-graph hatted-rank certificate and the mixed bulk packet are
separate required inputs; they are not numerical assumptions in this
certificate.
