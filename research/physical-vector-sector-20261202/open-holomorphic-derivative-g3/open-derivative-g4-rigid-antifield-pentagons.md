# Two ordinary gaugino-antifield pentagon families at g⁴

Use the open SU(2) sample of the [ordinary incoming vector
pentagons](open-derivative-g4-ordinary-vector-pentagon-finite.md).
The insertion on the cycle is the linear part of the first
relative derivative
`(∇_{+dot1} b)_A b_B − b_A (∇_{+dot1} b)_B`.
In each of these two new families, one of the four ordinary
cycle vertices is the term of the rigid BV transformation
with one gaugino antifield and two barred vector fields.
Its antifield is an external inert slot sewn to the exterior
gluino by the free Euler equation, not a propagating edge.
The other three ordinary vertices are Yang–Mills cubics.

The two orientations of the vector sockets in the antifield
vertex give the tensor minus its transpose, with the relative
minus from the color factor. The open linear-source chain is
then summed with the two derivative placements and the two
input colors kept distinct. The Euler factors at this probe
are `i` and `−2i` for the plus and minus antifield
components respectively. Two direct Wick replays, one for
each spin component, match the corresponding chain exactly
(with 864 color-surviving assignments in each sampled
orientation). At the earlier g³ probe, both signed box
coefficients for each spin component reproduce the previous
independent Wick results exactly.

| Exterior antifield replaced by free Euler equation | Ordinary barred pole | Explicit hat finite term | Nonzero boxes | Nonzero triangles |
|---|---:|---:|---:|---:|
| Plus component | 0 | 0 | 21 | 24 |
| Minus component | −29/12 + 29i/12 | 0 | 21 | 24 |

The pole and finite part use the signed curvature-source
normalization and the common factor `g⁴/(4 pi)²`; the pole
also multiplies `1/epsilon`. To convert to the literal
two-b source multiply by `−1/4`. In both families the
explicit hat numerator's finite term vanishes on every
ordered route at this probe, not merely after summation;
the numerator itself need not vanish. The two calculations
include 12 oriented cycles per component. Twelve independent
route representatives over both components have the
same pole under direct tensor reduction and UV Taylor
integration. In each component all 60 maximal cuts agree
with the full tensor reduction on the resulting box
coefficients. All nonlocal and local finite terms are
recorded in the [finite amplitude receipt](out/open-relative-g4-rigid-antifield-pentagon-finite.json).

Combining **only these two and the earlier pure-vector
incoming family**, the pole is `−47/12 + 13i/4`, the
explicit hat finite term is `11/80 − 23i/240`, and all 21
box and 24 triangle coefficients remain nonzero. This
partial incoming sum neither tests Ward cancellation nor
determines the renormalized off-shell differential.
It leaves, among others, the ordinary gluino-pair,
gauge-antifield, vector-antifield, antighost, nonlinear
source, bulk and outgoing terms to calculate.

```sh
export OPENBLAS_NUM_THREADS=1
python replay-open-derivative-g4-rigid-antifield-pentagons.py 3 /tmp/g3-control.json
python replay-open-derivative-g4-rigid-antifield-pentagons.py 4 /tmp/g4-local.json --wick
python check-open-derivative-g4-rigid-antifield-pentagon-finite.py /tmp/g4-finite.json --journal /tmp/g4-finite.jsonl --workers 6
```
