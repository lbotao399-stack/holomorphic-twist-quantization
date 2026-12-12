# Direct BMHV checks of the remaining chiral gaugino packets

The setup is the fixed physical Lorenz–Feynman
Majorana BMHV projection on \(\xi=t\xi_0\),
\(d=4-2\epsilon\), and
\(bb=\kappa(f_{++}+2it\lambda^{\ddagger-},
f_{++}+2it\lambda^{\ddagger-})/16\).
The source is local with independent insertion transfer.
The graphs here are primitive graphs containing the
source. An integrated bulk core attached by a bridge is
not counted again as a primitive graph.

## Three new direct checks

- At rigid degree one, the coefficient after removing \(t\)
  has dimension \(9/2\), left weight \(3/2\), and ordinary
  ghost number zero. The fields-only sector can contain
  either one dotted gaugino dressed by vector/derivative
  jets, or three highest-left-weight gauginos. To see the
  latter possibility, each highest-left-weight gaugino costs
  \(1/4\) in half-dimension minus left weight; one alone
  cannot fill the budget \(3/4\) with vector or derivative
  jets, whose increments are integral. One dotted gaugino
  consumes \(3/4\), and was covered in the earlier
  [vector-sector reintegration](bmhv-bb-marked-simplex-reintegration.md).
  The three-gaugino graphs need a one-curvature
  evanescent equation-of-motion cut and two or three
  ordinary \(V\lambda\lambda\) vertices (depending on the
  nonlinear source slot), or the ordinary two-curvature
  source and two ordinary \(V\lambda\lambda\) vertices
  joined by the integrated three-gaugino master defect
  *on the same cycle as the source*. The entire full
  four-component exterior spin tensor is kept.

- At rigid degree two the local dotted-gaugino-antifield
  packet is \(\bar\lambda^\ddagger\lambda_+\) with one
  derivative or one plus vector. The dotted antifield
  of dimension \(5/2\) and weight zero requires an
  undotted gaugino of weight \(1/2\) and the remaining
  vector or derivative of weight \(1/2\).
  The dotted antifield couples through its ordinary gauge
  vertex; the rigid curvature vertex has zero dotted
  projection, since the only chirality-flipping Clifford
  term has one hat gamma between identical physical hat
  spinors. The direct rigid-degree-two bulk gaugino
  defect also has zero dotted projection. The live
  operator-cut diagrams require the shifted rigid
  antighost–gaugino mixing once. The independent
  cubic bulk-defect insertion with the same exterior
  packet was enumerated as well; its species constraints
  leave no candidate attachments at either order.

- At rigid degree three the gauge-ghost antifield
  \(c^\ddagger\) and one highest-left-weight gaugino
  exhaust the dimension and ghost budgets. The ordinary
  \(c^\ddagger[c,c]\) vertex connects to two shifted
  antighost–gaugino mixings. It can lie on the marked
  source cycle with an ordinary \(V\lambda\lambda\)
  vertex, at \(g^2\). The rigid chiral translation
  bilinear in the ghost-antifield vertex vanishes.
  There is no cycle with these external states
  and the one-rigid-ghost three-gaugino bulk defect.

For these cycles the sum of the dynamical valences minus
two is the number of propagating exterior field slots.
The ordinary cubic vertices and the ordinary or marked
source supply precisely their dynamical valence minus two
powers of \(g\); a gauge antifield vertex adds one further
\(g\), and a shifted mixing adds none. This fixes the
coupling orders below. A quartic ordinary pure-vector
vertex cannot contribute to the dotted two- or three-leg
packet: it would have at least two exterior vector slots.

| Rigid degree | Exterior packet | Order | Ordered attachments |
|---|---|---:|---:|
| 1 | Three gauginos, operator cut | \(g^3\) | 576 |
| 1 | Three gauginos, bulk mark on the source cycle | \(g^3\) | 576 |
| 2 | Dotted gaugino antifield and gaugino, one derivative | \(g^2\) | 64 |
| 2 | Dotted gaugino antifield, gaugino and vector | \(g^3\) | 1,024 |
| 3 | Gauge-ghost antifield and gaugino | \(g^2\) | 64 |

All 2,304 attachments have zero ordinary UV pole and
zero finite evanescent residue before color summation.
The Taylor-expanded and shifted-simplex integrations
agree per attachment after exact Gaussian-rational
recognition, including both dotted antifield rows and
both independent exterior momenta in the derivative
packet.

## Relation to the source census

With the [auxiliary-antifield](bmhv-bb-higher-rigid-auxiliary.md)
and [antighost](bmhv-bb-antighost.md) checks separated out,
the remaining nonstandard two-rigid-ghost local term
with two minus gaugino antifields and an ordinary ghost
does not contribute in pure adjoint perturbation theory.
Its dimension is already exhausted by the two
\(\lambda^{\ddagger-}\) factors, so it is a three-slot
color tensor with those two commuting slots symmetric.
The cubic vertices and invariant pairings of any
connected one-loop color graph reduce to adjoint trace
words: absorb each attached tree as a nested commutator.
At three slots the only nonzero word is proportional
to \(\operatorname{tr}_{\rm adj}(T_A[T_B,T_C])\), since
the adjoint generators are skew with respect to the
invariant metric. This is antisymmetric under exchanging
the two antifield labels, so its contribution is zero.
Disconnected vacuum components are not primitive.
At rigid degree two a physical vector antifield has
dimension three and left weight at most \(1/2\).
A remaining pair of vector/derivative factors has
integer left weight and cannot supply the missing
half unit; a single auxiliary field has weight zero.
A second negative slot could only be scalar at the
remaining dimension two. None gives a vector-antifield
packet with weight one.
At degree three, two gaugino antifields leave an
unfillable half dimension; the vector–dotted pair
was checked in the antighost analysis. At degree four
the three negative ghost units already cost the full
dimension six, so without a dimension-two auxiliary
antifield or antighost nothing remains. The bound
\(2(n-1)>4+n/2\) removes higher degrees.
At degree zero the physical source is the ordinary
gauge-invariant curvature square, and the pure-adjoint
BMHV gauge differential is exact already in \(d\)
dimensions, so neither the operator nor the bulk
evanescent mark contributes there.

Combined with the separate checks, this leaves the
previously recorded \(V^k\bar\lambda\),
ordinary-ghost/minus-antifield and rigid
minus-antifield/gaugino sectors for the contracted source.

This classification is about the local primitive
polynomial. It is not a proof of the independent
finite source-partner subtraction, the complete bulk
BV Ward restoration, or the open-color derivative
calculation.

[Replay](replay-bmhv-bb-residual-local-packets.py) and
[receipt](bmhv-bb-residual-local-packets-receipt.json).
