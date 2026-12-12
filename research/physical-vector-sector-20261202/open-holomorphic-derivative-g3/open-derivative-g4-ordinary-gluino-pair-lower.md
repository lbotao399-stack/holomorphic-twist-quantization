# Lower-topology ordinary two-gluino incoming amplitudes

The insertion is the same relative holomorphic covariant derivative of two BV-completed (b)'s, at the original fixed open-color SU(2) probe. The two exterior gluinos are ordered with the surviving physical gluino first and the linear Majorana replacement of one exterior vector second. All three possible vector replacements are computed with the actual vector color moving with its polarization. The calculation acts on the physical external slots and introduces no trace-order exchange sign.

The two-slot source with four ordinary cubic vertices was already integrated. Here both the partial and connection terms of the source are retained at the allowed coupling orders. We evaluate the triangles and boxes with two gluino–gluon vertices, allowing additional cubic and quartic interactions. A two-vertex bubble cannot occur in this intrinsic two-gluino channel because the two exterior gluinos require two distinct ordinary gluino–gluon vertices in addition to the source.

With (s) the source order in (g) and (c,f,q) the numbers of cubic Yang–Mills, gluino–gluon, and quartic Yang–Mills vertices, the source gives at most (3-s) loop momenta and the (f-1) internal gluino lines each give one. The total loop degree is at most (3-s+c+f-1), which is (2n-4) using (s+c+f+2q=4) and (n=1+c+f+q) propagators on the cycle. This also bounds the total barred plus hatted degree. The raw numerators satisfy the bound term by term, so the UV pole uses only the leading homogeneous part, without a momentum-shift correction.

## Result and checks

The [three exact finite amplitudes](out/open-relative-g4-ordinary-gluino-pair-lower-sums.json) have 14, 12, and 12 grouped momentum routes respectively. In all three placements the barred pole and explicit evanescent finite part are zero route by route, whereas ordinary barred finite terms are nonzero. At this fixed point the sum of the three placements retains 10 box and 22 triangle master coefficients.

The bar and explicit hat pieces agree between direct Wick–Taylor and independent angular extraction from the unintegrated polynomial. There are 68 exact reversals before geometry merging. The 32 native box residues and six native triangle residues are independently checked. For a native triangle, solving the three cut equations leaves a two-dimensional transverse average; only the first and second moments are needed because the polynomial has degree at most two. The earlier cubic open-color probe reproduces both box coefficients separately for each sewing placement. The external-axis check compares full uncompressed Wick tensors with contraction of the exterior vector axis before integration.

The [new partial incoming sum](open-derivative-g4-ordinary-gluino-pair-levels.json), including the previous five-route families and the lower vector and gaugino-antifield pieces, retains 21 box and 24 triangle master coefficients. Its signed curvature pole is (55/3-16i/3) and its explicit evanescent finite part is (439/120-299i/120), in units of (g^4/(4pi)^2). Multiply by (-1/4) for the literal relative two-(b) source. These are not the full Ward identity or the renormalized (s_1).

## Replay

```sh
mkdir -p out
export OPENBLAS_NUM_THREADS=1
python replay-open-derivative-g4-ordinary-gluino-pair-lower.py 4 out/pair4-raw.json --journal out/pair4-raw.jsonl
python check-open-derivative-g4-ordinary-vector-lower-reversal.py out/pair4-raw.json
python check-open-derivative-g4-ordinary-gluino-pair-exterior-axes.py
python check-open-derivative-g4-ordinary-gluino-pair-lower.py out/pair4-raw.json out/pair4-amplitudes.json
python combine-open-derivative-g4-ordinary-gluino-pair-levels.py open-derivative-g4-ordinary-gaugino-antifield-levels.json out/pair4-amplitudes.json out/pair4-combined.json

python replay-open-derivative-g4-ordinary-gluino-pair-lower.py 3 out/pair3-top.json --journal out/pair3-top.jsonl --top
python check-open-derivative-g4-ordinary-gluino-pair-lower.py out/pair3-top.json --g3-reference out/open-relative-g3-gluino-pair-box-reference.json
```
