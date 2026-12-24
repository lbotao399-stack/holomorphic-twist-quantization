# Ordinary open-color g³ Ward boxes: exact cancellation on the probe

The [previous incoming calculation](open-derivative-g3-incoming-generic-probe.md)
included the ordinary three-vector source (partial and connection)
and the minus-antifield source. Here the four-route check is
extended to the linear curvature variation of an exterior gluino
in the two-gluino source, the linear Euler variation of the
exterior **plus** gluino antifield, and both shifted
vector-antifield and antighost source diagrams. Exterior momenta,
polarizations, open input and output colors, and branches of
the signed source are kept fixed.

Each loop family is separately generated with the pinned component
Wick rules. In the two-gluino, vector-antifield and antighost
branches both choices of which vector is obtained from the
tree variation are included, with the graded sign before
combining their colors. The original minus source-antifield
term and both gauge gluino-antifield terms have no eligible
four-distinct-route Wick attachment in this census. A repeated
route in a shifted diagram is retained for the maximal residue,
not counted as a fifth independent inverse momentum. The
maximal residues include the derivative of the radial
four-dimensional measure for such a double pole, as in the
[contracted calculation](../bmhv-bb-g3-ordinary-box-cuts.md).

| Canonical squared differences | Box coefficient, original subset | Box coefficient, with additional families |
|---|---:|---:|
| (6,6,10,14,6,26) | -500659/625 + 2171267i/2500 | 0 (exact) |
| (6,6,14,20,6,26) | -439562/625 + 80263i/1250 | 0 (exact) |

All coefficients are in the engine's signed-curvature units
with unit rigid coefficient, g³/(4 pi)². Multiply by -1/4
for the literal two-b source. The partial-derivative vector
and minus-antifield coefficients reappear individually. The
connection source and the ordinary outgoing insertions have
no box in these masters, by direct integration and route count.

Both scalar-box coefficients cancel **exactly** when all relevant
linear incoming variations are included. Their cancellation is
between incoming source families. A one-loop bulk vertex connected
by one BV bracket to the quadratic tree source leaves an exterior
spectator and has too few independent shifts; so does a nonlinear
tree variation of a two-exterior source loop. No bulk or lower
coefficient is inferred from the cancellation.

## Exchange sign and controls

The contracted replay shortcuts the exchange of vectors by a
minus sign for its fixed antisymmetric three-index trace. When
the exterior colors are exchanged explicitly, multiplying by
that extra sign again is wrong. The open replay undoes only
that shortcut; the original Euler/ghost phase and the sign of
the odd variation in the ordered source remain in place.
Keeping both color exchange and its old sign gives the
incorrect residuals 56703/500 + 321537i/500 and
-39184/125 - 9712i/125 in the two masters above. With the
correct exchange the exact table is invariant under exchanging
the two exterior vector labels, including polarizations and
momenta. The overlapping vector and bulk-minus terms match the
previous independent full scalar-master integrations. As a
second check, at least one routing in each nonzero family is
reduced to scalar masters independently of the maximal residue.

This is the two-box cancellation at a single noncommuting
kinematic and color probe. It does not yet determine the
triangle, bubble, finite local, or counterterm parts of the
three-field Ward sum, any additional exterior field content,
or the full one-loop differential.

## Replay

```sh
export OPENBLAS_NUM_THREADS=1
python check-open-derivative-g3-complete-box-cuts.py /tmp/open-boxes.json --check-reduction
python check-open-derivative-g3-complete-box-cuts.py /tmp/open-boxes-exchanged.json --exchange-vectors
python check-open-derivative-g3-box-cut-comparison.py \
  /tmp/open-boxes.json /tmp/open-boxes-exchanged.json \
  out/open-relative-g3-incoming-generic-probe-amplitudes.json \
  out/open-relative-g3-outgoing-generic-probe-amplitudes.json
```
