# Ordinary outgoing vertices at the fixed order-five probe

This is a census for the physical, untwisted BMHV calculation of the
open-color relative insertion
`(nabla_(+dot1) b)_1 b_2 - b_1 (nabla_(+dot1) b)_2`,
with `b_A = -(fbar_(++,A) + 2 i lambda_A^(ddagger-))/4`.
It concerns only the rigid and classical-gauge **outgoing curvature
representatives**, not the incoming partners, the separate bulk insertion,
or the combined one-loop differential.

The outgoing field packet is one physical gluino of color 1 and four
vectors of colors 2, 3, 1, 2. Every ordered word is enumerated by its
coupling degree and valence, using the actual rigid or gauge source terms.
The gauge family includes the quadratic ghost–gluino mixing at coupling
degree zero. A species filter then requires a source-anchored cycle with
four exterior vectors and one exterior gluino. A surviving word can still
vanish after contracting colors or Lorentz indices. Hatted and barred
assignments are both allowed by this filter.

| Family | Original denominators | Candidate words | Pass the species filter | Distinct routes in passing words |
|---|---:|---:|---:|---:|
| Rigid | 2 | 1 | 1 | 2 |
| Rigid | 3 | 16 | 9 | 3 |
| Rigid | 4 | 54 | 15 | 4 |
| Rigid | 5 | 81 | 8 | 5 |
| Gauge | 3 | 8 | 2 | 2 |
| Gauge | 4 | 48 | 8 | 3 |
| Gauge | 5 | 216 | 20 | 4 |
| Gauge | 6 | 405 | 20 | 5 |

The six-denominator gauge sector is therefore a **singly repeated
pentagon**, not a six-distinct-denominator hexagon. Before any soft or
Laurent calculation, the exact geometry audit finds 300 repeated
pentagon packets up to translation and reversal (60 geometries after
forgetting the doubled route). It checks every possible exterior
assignment in the species census. At the original point and at the
second point, where the last coordinate of the third exterior leg
increases by one, each family has the same 30 two-route, 75 three-route,
120 four-route, and 60 five-route subgeometries. Each has full affine
rank and a nonsingular massless distance matrix. Thus no affine
denominator pinch is needed in these outgoing upper geometries.

Every outgoing insertion term has at least three legs (its valence is
its coupling degree plus two). The single cycle uses two of them, so
the insertion carries at least one exterior leg. This also holds
term by term in the exact species census. Consequently no difference of two loop routes
can carry the **true full insertion transfer**: it sums a proper subset
of the exterior legs. Scalar reduction in the route basis only deletes
routes. A true-full-transfer box or triangle from the incoming side
cannot be removed by these outgoing packets in this basis. The
original point has an accidental equality of a proper-subset norm
and the full-transfer norm; this conclusion uses route labels, not
that numerical norm. On the second point the two are distinct.

This census does **not** decide whether the repeated-line soft numerator
vanishes; that is a separate check after the contractions.

Run from the relative-derivative replay directory:

```sh
python census-open-derivative-g5-ordinary-outgoing.py /tmp/g5-outgoing-census.json
python check-open-derivative-g5-outgoing-route-geometry.py /tmp/g5-outgoing-census.json /tmp/g5-outgoing-geometry.json
```

The coupling/valence word lists match the archived order-three and
order-four outgoing lists in the two families (13/46 rigid and 35/161
gauge, before filtering). The cubic rigid Wick control reproduced all
7 archived nonzero words,
14 nonzero word-route rows and 28 exterior tensor checks. The
three-denominator cubic gauge control reproduced both archived nonzero
words, both word-route rows and 8 exterior tensor checks. In these
controls the species-rejected words were empty. The exact receipts are
for this projected curvature representative only, not a general-color or full BV theorem.
