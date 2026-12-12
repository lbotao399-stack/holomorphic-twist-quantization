# Antighost and vector-antifield checks for the marked two-b insertion

Use the physical Majorana BMHV Lorenz–Feynman projection
on \(\xi=t\xi_0\), with \(d=4-2\epsilon\).
The classical contracted source is
\(bb=\kappa(\widehat f,\widehat f)/16\), where
\(\widehat f=f_{++}+2it\lambda^{\ddagger-}\).
This calculation checks the projected local primitive
terms, not the independent finite source-partner subtraction.

## The antighost derivative

The antighost \(c'\) appears in the shifted vector
antifield \(V^{\ddagger M}+\partial^M c'\) of the integrated
gauge-fixed action. All interactions with an external
antighost in this calculation have a derivative on that
leg: the ordinary ghost–vector vertex and the shifted
rigid antighost–gaugino mixing both do.
The master-equation defect and the two-curvature source
do not themselves contain \(c'\).
As a result the local amputated term has a factor of
the independent exterior antighost momentum. This
is a statement about a local UV polynomial; it does not
allow setting the source transfer to zero or discarding
inverse momenta in a reducible graph.

At rigid degree two the source coefficient after removing
\(t^2\) has dimension five, left weight one and ordinary
ghost number \(-1\). The only local exterior packet containing
\(c'\) with these numbers is \(c'\lambda\lambda\), which has
no room for a derivative. Three vector or derivative
factors have half-integral rather than integral left
weight, and including an auxiliary or another negative
slot leaves at most one dimension, insufficient for weight
one. The same argument with weight \(-1\) holds for
the integrated bulk defect at rigid degree two. Thus the
absence of a local \(c'\lambda\lambda\) term is expected,
but we checked the independent primitive source and bulk
diagrams rather than imposing it during the spin sums.

At degree three a source coefficient with \(c'\) has
dimension \(11/2\) and needs one more negative ghost unit.
With a second dimension-two negative field the remaining
gaugino leaves no derivative on \(c'\). With a vector
antifield there is an unfillable half dimension.
With a gaugino antifield there is room for one derivative.
The antifield must be dotted to give left weight \(1/2\)
after including the derivative, as an undotted antifield
would give integer weight. Therefore the remaining
nontrivial test is \((\partial c')\bar\lambda^\ddagger\).
We also compare its vector-antifield partner
\(V^\ddagger\bar\lambda^\ddagger\).
Degrees zero and one cannot accommodate the antighost's
cost in half-dimension minus weight. At degree four the
minimum dimensions of the three negative units exhaust
the budget, without a derivative. Higher degrees exceed
the budget altogether.

## Diagrams and independent check

At rigid degree two the integrated defect contributes
via the one-rigid-ghost three-gaugino defect with one
shifted ghost–gaugino mixing, one ordinary ghost–vector
vertex and one ordinary gaugino–vector vertex.
The same bulk mark on the cycle containing the ordinary
source is a different family. The operator-cut family has
a hatted equation-of-motion mark on either curvature, one
rigid mixing, and the ordinary ghost and gaugino vertices
allowed by the exterior species and valence. The derivative
on the \(c'\) leg is kept in all these vertices.

At rigid degree three the operator-cut diagrams contain
two rigid mixings and the ordinary dotted antifield
gauge vertex \(\bar\lambda^\ddagger[c,\bar\lambda]\),
with the ghost–vector or vector-antifield gauge vertex
to supply the second exterior leg. The rigid-linear
terminal vector-antifield vertex cannot have two
dynamical legs on the cycle. The rigid curvature
gaugino-antifield term has no dotted component on the
physical ray, and the doubly rigid direct defect also
has zero dotted row. A one-rigid-ghost bulk defect with
two mixings and both ordinary vertices would carry
\(g^3\), whereas the primitive two-exterior-packet
power count allows only \(g^2\) for those vertices.

| Marked or integrated diagram family | Coupling order | Ordered attachments |
|---|---:|---:|
| Integrated bulk \(c'\lambda\lambda\) | \(g^3\) | 384 |
| Marked \(bb\), \(c'\lambda\lambda\), operator cut | \(g^3\) | 512 |
| Marked \(bb\), \(c'\lambda\lambda\), bulk defect on the source cycle | \(g^3\) | 384 |
| Marked \(bb\), \((\partial c')\bar\lambda^\ddagger\), both dotted rows | \(g^2\) | 64 |
| Marked \(bb\), \(V^\ddagger\bar\lambda^\ddagger\), both dotted rows | \(g^2\) | 64 |

The Taylor-expanded UV and shifted-simplex residues agree
before color contraction on all 1,408 attachments.
Every ordinary pole and finite evanescent residue is zero
individually. In the degree-three derivative calculation
the momenta on the two exterior legs remain independent.
As a nonzero check of the shifted-antifield substitution,
both integrations also evaluate the ordinary ghost bubble
with the external antighost on a specified vertex.
Replacing the external \(V^{\ddagger\mu}\) at that same
vertex by \(i p^\mu c'\) reproduces the four nonzero
ordinary pole entries of the bubble exactly; the other
antighost placement is not used as part of that comparison.

This closes the local primitive antighost outputs on the
fixed ray and checks the indicated vector-antifield partner,
not every exterior vector-antifield or ghost-antifield
packet. The integrated result is for the doubly rigid
antighost channel, not a claim about all BV restoration.

[Replay](replay-bmhv-bb-antighost.py) and
[receipt](bmhv-bb-antighost-receipt.json).
