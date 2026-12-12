# Independent action counterterm bracket at the order-five projection

Use the same uniform MS-bar prescription with strictly barred local
pole tensors as for the order-four relative two-b projection. The
coupling, vector, vector antifield and Majorana rescalings are
\(-3/2,+1/2,-1/2,-1/2\), respectively, in units of the common
one-loop pole times the adjoint Casimir. The two-point Euler and
rigid vertices each receive relative coefficient \(-1\); the cubic
Majorana Euler vertex receives relative coefficient \(-2\).
This step uses those action counterterms, not a fit to the loop
subtotal.

Independently contract these local tree vertices against the full
order-five relative source in the fixed open-color SU(2) projection.
The seven projections from the two-point and cubic vertices give
three nonzero coefficients:

| Action vertex | Spectator slots in gluino-first order (zero-based) | Literal residue |
| --- | --- | ---: |
| Cubic Majorana Euler vertex | 123 | \(-1\) |
| Bilinear rigid vector-antifield vertex | 1234 | \(+1\) |
| Cubic Majorana Euler vertex | 134 | \(-3-3i\) |
| Sum | | \(-3-3i\) |

The units are \(g^5/[(4\pi)^2\epsilon]\). Comparing *after* computing
the tree contraction, all seven signed coefficients are the opposites
of the previously calculated individual ordinary bulk poles.
A local Euler vertex with a Majorana pair and at least two vectors
has dimension at least five. The projected rigid vertex with a vector
antifield, a Majorana field, its rigid ghost and at least one vector
also has dimension at least five. Hence no additional local
dimension-four action counterterm with those exterior legs is
available in these projected channels.

The particular finite restoring action has only vector and Majorana
antifield dependence, just as the two-b source does. Neither depends
on a conjugate variable of the other, so their *direct* antibracket
vanishes. This excludes neither separate bridge graphs nor source-side
counterterms. In particular \(-3-3i\) is an action residue, not the
finite one-loop differential.

Replay after the original two- and three-field bulk integrals:
```sh
python check-open-derivative-g5-projected-action-counterterm.py \
  out/g5-bulk-lower.json out/g5-projected-action-counterterm.json
```
