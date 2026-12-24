# Higher coupling orders of the open first relative derivative

Use the signed completed-curvature source of the
[first two probes](open-derivative-g3-second-probe.md).
The physical source is
`(nabla_(+ dot1) b)_A b_B - b_A (nabla_(+ dot1) b)_B`
with `b_A=-(fbar_(++,A)+2i lambda_A^(antifield,-))/4`
at unit rigid coefficient. Convert the engine result to this
literal source by multiplying by -1/4. This note treats the
sector with one dotted gluino and barred vector exterior legs.
It does not give a bound on all antifield/ghost channels.

## Why the primitive census includes g⁵

With the rigid ghost kept as a constant, each contributing
canonical action vertex with n slots carries g^(n-2). The
two-letter insertion starts at valence two: each nonlinear
curvature, nonlinear hatted equation term or extra connection
field increases the valence and the power of g by exactly one.
Replacing a letter with its linear antifield completion
changes neither count. Thus, summing valence minus two over
all vertices including the insertion, a connected one-loop
graph with E exterior slots has coupling power E: total
valence is E plus twice the number of internal edges, and
the number of internal edges equals the number of vertices.
In the local coefficient, after removing the rigid ghost
of dimension -1/2, the dimension is 11/2. One gluino has
dimension 3/2 and each vector has dimension 1. This permits
one gluino and four vectors at g⁵, with no exterior derivative.
At g⁴ the local coefficient of one gluino and three vectors
is first degree in exterior derivatives. This is a local
primitive census, not a bound on arbitrary nonlocal form
factors or the complete BV complex.

For source valence s and a ordinary cubic and b ordinary
quartic vertices on the primitive cycle, the possible
geometries satisfy a+2b=E+2-s:

| Source valence | g⁴ candidate (a,b) | g⁵ candidate (a,b) |
|---|---|---|
| 2 | (4,0), (2,1), (0,2) | (5,0), (3,1), (1,2) |
| 3 | (3,0), (1,1) | (4,0), (2,1), (0,2) |
| 4 | (2,0), (0,1) | (3,0), (1,1) |
| 5 | (1,0) | (2,0), (0,1) |

The pure marked source has no ghost slots. A primitive
Faddeev-Popov ghost cycle cannot enter it when there are
no exterior ghosts. Independently, the same-cycle bulk
three-gluino defect is excluded in this exterior channel
at both coupling orders: its single gluino exterior leg
and the two separate transitions from gluino propagators
to the all-vector source would require at least three
gluino exterior legs. This does not remove other ordinary
bulk or reducible diagrams.

## Explicit computation

The terminal *single quartic bubble* is zero in both columns,
before a color or spin projection. The marked linear equation
carries a hatted derivative of the gluino, which is zero if
that gluino is exterior, as it must be when the other vertex
is purely Yang-Mills. The remaining marked source has precisely
one hatted vector, which must be internal. With barred
exterior vectors the quartic vertex has either zero or two
hatted internal legs and cannot sew to it. The replay checks
this compatible-slot census explicitly.

The next geometry, an ordinary gluino-gluon vertex and a
quartic Yang-Mills vertex on the same marked cycle, is not
zero. The two inputs and exterior slots are colored in order,
first the gluino and then the vectors. The g⁴ probe uses
(1,2;1,2,3,3); the g⁵ probe uses (1,2;1,2,3,1,2).
The Cartesian polarizations and nonexceptional external
momenta are in the [receipt](out/open-relative-g4-g5-marked-mixed.json).
The partial and connection rows separately retain both
placements of the hatted Majorana equation and subtract the
two differentiated input sites. The two orientations below
are separate ordered sequences with the ring symmetry factor
already included.

| Source row | Ordinary vertex sequence | g⁴ finite | g⁵ finite |
|---|---|---:|---:|
| Partial derivative | gluino-gluon, quartic | 1/3+5i/3 | 0 |
| Partial derivative | quartic, gluino-gluon | 1/3+5i/3 | 0 |
| Connection | gluino-gluon, quartic | 21/8+47i/24 | 9/4+5i/2 |
| Connection | quartic, gluino-gluon | 21/8+47i/24 | 9/4+5i/2 |
| **Sum of this subset** | | **71/12+29i/4** | **9/2+5i** |

The units for each column are g to that power divided by
(4 pi)². The literal relative two-b subsets are
**-71/48-29i/16** at g⁴ and **-9/8-5i/4** at g⁵.
Cartesian Taylor-angular integration and denominator-first
Dirichlet integration independently give the same exact residues
for each row. The barred pole in these marked graphs is zero;
the finite parts are from one power of the hatted dimension.
Neither subset is the full marked coefficient or the
renormalized differential at its coupling order. In particular
the nonzero g⁵ subset could still cancel against other families.

```sh
OPENBLAS_NUM_THREADS=1 python replay-open-derivative-g4-g5-marked-mixed.py
```
