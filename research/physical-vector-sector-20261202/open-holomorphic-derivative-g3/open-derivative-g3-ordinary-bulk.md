# Ordinary one-loop bulk bracket for the relative derivative

Use the [same open-color probe and signed source normalization](open-derivative-g3-outgoing-generic-probe.md).
Here the tree source is inserted into an ordinary one-loop *bulk*
vertex. This is distinct from the source-dependent one-loop graphs
with a rigid-curvature antifield vertex.

## Wick and sewing calculation

In the sewing of the quadratic tree source into a bulk three-point
vertex, the spectator can only be vector 1: it has input color A
and does not belong to the bulk loop. A spectator of color 3 cannot
contract into the quadratic source with open input colors (1,2).
The active gluino and vector 2 enter a bulk vertex with ordered
colors (2,1,3), giving minus the canonical (1,2,3) component.
Its three squared route differences are (6,6,20). Its two Euler
families originate in the cubic Majorana action, and its three rigid
families contain the vector-antifield vertex. The Euler projection
is on the minus spinor. The ordered vector-antifield coefficient
carries the opposite BV sign. The replay differentiates the actual
relative derivative source with both insertion positions; all four
Cartesian curvature components give the same scalar sewing factor.

The other topology sews an ordinary bulk two-point vertex into the
cubic tree source. The rigid replacement of the vector yields
partial and connection entries (-11+3i)/2 and -9-2i. The kinetic
Euler replacement of the gluino antifield yields 0 and 7+3i.
The corresponding two-point factors in this convention are
2(1/epsilon + log(mu^2/6) + 2) and
2(1/epsilon + log(mu^2/6) + 1).

| Independently sewn bulk term | Barred pole | Explicit hatted finite |
|---|---:|---:|
| Euler, fermion exchange | (11-3i)/2 | -11+3i |
| Euler, vector exchange | (33-9i)/2 | -11+3i |
| Rigid, two gluino-gluon vertices | 0 | 0 |
| Rigid, gluino-gluon and three-vector vertices | 0 | 0 |
| Rigid, gluino-gluon and ghost-gluon vertices | 0 | 0 |
| Bulk two-point insertion into cubic source | -15+5i | 0 |
| **Total** | **7-i** | **-22+6i** |

The finite *barred* bulk part, including dimensional angular averages
but no explicit hatted numerator, is

    (7-i) log(mu^2) - (213/2-32i) triangle(6,6,20)
    - (23/2-3i/4) log(6) + (9/2+i/4) log(20) + 11-11i.

The [source contribution](open-derivative-g3-nonlinear-lower.md)
cancels its pole, triangle, and logarithms separately. The exact
combined barred result is (6407-4277i)/480. This number is only
the barred ordinary Ward sum on the pinned off-shell projection:
it is not the finite BMHV differential. The full ordinary result
requires all explicit hatted terms. The minimally prescribed
finite counterterm audit and independent comparison to the
marked and same-cycle amplitudes are separate.

The common units are g³/(4 pi)² and unit rigid coefficient.
Multiply the amplitudes above by -1/4 for the literal relative
two-b operator in the original normalization.

## Replay

```sh
OPENBLAS_NUM_THREADS=1 python replay-open-derivative-g3-ordinary-bulk.py
```

The [replay data](out/open-relative-g3-ordinary-bulk.json) retain the
routed numerators, integrated coefficients, parameter-first replay
deviations, and independent hatted Taylor-angular checks. The
tree source is also checked under exchange of the two vector slots.
