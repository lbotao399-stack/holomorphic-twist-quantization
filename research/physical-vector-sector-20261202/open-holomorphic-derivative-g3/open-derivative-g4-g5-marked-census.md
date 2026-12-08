# Typed cycle census for the higher marked relative derivative

Fix the actual first relative derivative source and the
[physical one-dotted-gluino channel](open-derivative-g4-g5-marked-mixed.md).
This census replaces a product of all vertex-slot choices by a
walk along the primitive cycle. Vertices must match propagating
species and the barred/hatted vector projector at every edge;
exterior hats and hatted derivatives on exterior momenta
are rejected. A ghost cycle is impossible because the source
has no ghost leg, so the ordinary vertices in these cycles
are gluino-gluon cubic, Yang–Mills cubic and Yang–Mills quartic.
The same-cycle bulk three-gluino mark requires three external
gluinos and does not enter this channel. Ordinary Ward partners
and bulk brackets are separate.

An independent transfer-matrix computation counts the ordered
slot choices before any color projection. The matrix rows and
columns are the incoming and outgoing field species; its
coefficient also records whether this vertex supplies an
exterior gluino. The trace of the ordered product with the
source matrix, selecting exactly one supplied exterior gluino,
counts compatible oriented paths. Multiplying by the factorial
of the number of exterior vectors labels their distinct slots.
Derivative placements remain separate terms in these counts.

| Coupling | Ordered source-kind/source-order/vertex rows | Typed nonempty rows | Typed labeled assignments |
|---|---:|---:|---:|
| g⁴ | 65 | 40 | 108360 |
| g⁵ | 157 | 77 | 3367488 |

The integration runner precontracts the external vector slots
before forming the ring tensor. It never relabels the external
gluino, because its Majorana hat algebra must retain the open
spinor endpoint. Both shifted-simplex and Cartesian Taylor
integrations reproduce the earlier separately evaluated mixed
triangle rows. A new example is the g⁴ pentagon with four
ordered gluino-gluon vertices and two-slot partial derivative
source. At the same g⁴ probe it has 128 color-surviving
assignments and finite amplitude **3/2+2i/3** in the signed
curvature source normalization. The literal two-b amplitude
of this row is **-3/8-i/6**, in units g⁴/(4 pi)².
This is one ordered row of the marked contribution, not a
renormalized s₁ value.

```sh
export OPENBLAS_NUM_THREADS=1
python audit-open-derivative-g4-g5-marked-census.py 4
python audit-open-derivative-g4-g5-marked-census.py 5
python replay-open-derivative-g4-complete-marked.py 4 taylor /tmp/pentagon-taylor.json --only gg/gg/gg/gg
python replay-open-derivative-g4-complete-marked.py 4 simplex /tmp/pentagon-simplex.json --only gg/gg/gg/gg
diff /tmp/pentagon-taylor.json /tmp/pentagon-simplex.json
```

Omit `--only` to run the full ordered census for the given
coupling order. The [g⁴](out/open-relative-g4-marked-typed-census.json)
and [g⁵](out/open-relative-g5-marked-typed-census.json) census
receipts list every ordered family.
