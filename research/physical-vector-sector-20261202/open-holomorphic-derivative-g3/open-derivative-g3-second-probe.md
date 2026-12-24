# Noncommuting g³ relative derivative: a second independent projection

Use the same literal insertion
`(nabla_(+ dot1) b)_A b_B - b_A (nabla_(+ dot1) b)_B`
and the same open colors as in the
[first completed projection](open-derivative-g3-projected-counterterms.md).
Keep the vector momenta and polarizations, but change the
gluino's Cartesian momentum from (1,2,0,1) to (2,2,1,-1) and
its polarization from the first to the second dotted spinor.
The new source transfer is (-1,-4,-2,-1). This is not a vector
exchange, a rescaling, or a test with an exceptional momentum.
The Gram determinant of the three exterior momenta is 324.

The parametrized runner reroutes all vertex numerators and
re-evaluates the linear Majorana sewing. In original mode it
reproduces every independently stored primary pole and barred
coefficient. At the second probe the primary ordinary incoming
and outgoing calculations give the following numbers in
signed-curvature units of g³/(4 pi)²:

| Primary ordinary amplitude | Barred pole | Explicit hatted finite term |
|---|---:|---:|
| Incoming three-vector derivative | -63/4 + 121i/6 | -247/120 + 61i/40 |
| Incoming connection | -7/8 + 611i/8 | -43/48 + 51i/16 |
| Incoming linear minus-antifield | -41/8 - 1711i/24 | 1/4 - 3i/4 |
| Outgoing rigid connection, before subtraction | 11/4 - 13i/4 | -5/6 + 17i/6 |
| Outgoing ordinary gauge, before subtraction | 7/12 - 17i/4 | -1/32 + 89i/32 |

For the 104 primary routed groups, independent parameter-first
integration agrees with the master reduction to within 2.32e-11,
and the scale variation checks match the independently determined
poles. Exchanging the exterior vectors, along with their momenta,
polarizations and colors, leaves both outgoing amplitudes exact.

The nonlinear 10-group input calculation agrees with parameter
integration to within 1.30e-10. The bulk bracket is generated
independently at the new probe. Its 18 cubic route groups agree
to within 2.25e-15. Its pole is -6+8i and the only triangle has
squared differences (6,10,14). The bulk explicit hatted sum is
12-16i. None of these bulk terms are assigned by cancellation.

## Full sum

For the six additional linear rows the barred calculation has
42 nonzero route groups; the independent pole and explicit-hat
extractions agree on 595 ordered runs. Each of those six rows
has zero summed pole and zero explicit hatted finite coefficient,
not necessarily zero barred amplitude. The two scalar box
coefficients vanish separately in the complete linear incoming
minus outgoing sum. The nonlinear incoming sewings independently
cancel the triangles with squared differences (10,10,22)
and (6,14,22). The bulk bracket cancels the remaining (6,10,14)
triangle; the scale logarithms and all rationally weighted
kinematic logarithms then cancel exactly.

| Signed ordinary Ward contribution | Pole | Explicit hatted finite |
|---|---:|---:|
| Linear incoming minus outgoing | -301/12+131i/4 | (-883-793i)/480 |
| Nonlinear incoming | 373/12-163i/4 | 0 |
| Bulk | -6+8i | 12-16i |
| **Sum** | **0** | **(4877-8473i)/480** |

The final barred finite value is (-3197-2207i)/480. Adding the
hatted term gives **7/2 - 89i/4**. This is exactly the value of the
previously independently calculated [marked tensor](relative-general-jets.md)
at the second probe; the marked value was not used in any ordinary
integral or subtraction.

The separately reconstructed action counterterm is 6-8i,
from the two quadratic terms -5+25i and -1-17i and the Euler
cubic term 12-16i. The signed input and output counterterms
are -28/3+31i/2 and 10/3-15i/2. Their sum with the action term
is zero. As at the first probe, strictly barred pole lifts leave
no finite tree remainder, and the particular finite restoring
action has zero direct bracket with this source. The literal
relative two-b projected result in this fixed MS-bar convention
is therefore **(-7/8 + 89i/16) g³/(4 pi)²** at unit rigid coefficient.
The second test changes spacetime kinematics and spin, not the
open color tuple. Two independent projections are not a proof
of the full tensor or the other BV channels.

## Replay

Use the pinned Stage 25/35/36 engine and run the following from this
directory. The independent integrations retain the full numerators
locally; the [compact primary table](out/open-relative-g3-second-probe-amplitudes.json)
and the [exact assembly receipt](out/open-relative-g3-second-probe-assembly.json)
are committed.

```sh
export OPENBLAS_NUM_THREADS=1
python replay-open-derivative-g3-second-probe.py out/open-relative-g3-second-probe.json
python replay-open-derivative-g3-second-probe-upper.py
python replay-open-derivative-g3-second-probe-lower.py
python replay-open-derivative-g3-second-probe-bulk.py
python replay-open-derivative-g3-second-probe-hats.py
python assemble-open-derivative-g3-second-probe.py

python replay-open-derivative-g3-second-probe.py /tmp/original.json --probe original
python check-open-derivative-g3-second-probe-regression.py --original /tmp/original.json
```
