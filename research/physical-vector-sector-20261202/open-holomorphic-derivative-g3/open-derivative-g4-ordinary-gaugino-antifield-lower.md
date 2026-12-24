# Intrinsic gaugino-antifield partners with two to four routes

This is the same open-color relative two-b source and fixed nonexceptional SU(2) projection as the preceding ordinary vector and rigid-antifield pentagons. The signed curvature convention gives units (g^4/(4pi)^2); multiply by (-1/4) for the literal relative source. The external antifield is evaluated through its linear Majorana Euler factor. For the two chiral components these factors are (i) and (-2i), respectively, at this probe.

The channels with an explicit rigid interaction have the ordinary gaugino-antifield coupling to the commutator of two gauge fields. Their operators retain both the partial derivative and the connection. The third channel has the minus gaugino antifield directly in the relative source and no additional ordinary rigid vertex. The antifield is never a propagating socket. Its scalar bookkeeping is used only after selecting the fixed rigid coefficient; it is not an auxiliary field. A one-vertex massless tadpole with all transfer absorbed at the source is scaleless in dimensional regularization.

## Result

| Incoming channel | Grouped routes | Barred UV pole | Explicit evanescent finite |
| --- | ---: | --- | --- |
| Rigid plus gaugino antifield | 36 | (0) | (0) |
| Rigid minus gaugino antifield | 37 | (71/6-71i/6) | (0) |
| Explicit minus gaugino antifield in the source | 19 | (17/4-17i/4) | (7/6-7i/6) |

The ordinary finite terms are nonzero. The [family amplitudes and checks](out/open-relative-g4-ordinary-gaugino-antifield-lower-sums.json) preserve the bubble, triangle, and box sums. The exact Cartesian Wick–Taylor and denominator-first angular computations agree by word and route. Before merging scalar geometries there are 206 verified orientation reversals; all 52 four-route residues independently reproduce their box coefficients. For the earlier cubic probe the new Wick driver matches the independent ordered matrix-chain numerator in both rigid channels. The lower incoming source-minus and rigid-minus amplitudes separately reproduce their earlier (g^3) scalar reductions.

Adding these amplitudes to the earlier vector lower terms and the five-route incoming packets gives [a partial incoming sum](open-derivative-g4-ordinary-gaugino-antifield-levels.json) with pole (55/3-16i/3) and explicit evanescent finite term (439/120-299i/120). It still has 21 box and 24 triangle master coefficients. This does not test locality of the full Ward difference: the lower two-gluino, vector-antifield and shifted-antighost diagrams, nonlinear exterior sewings, outgoing and bulk diagrams, and counterterms have not been added here.

## Reproduce

```sh
mkdir -p out
export OPENBLAS_NUM_THREADS=1
python replay-open-derivative-g4-ordinary-gaugino-antifield-lower.py 4 out/anti4-raw.json --journal out/anti4-raw.jsonl
python check-open-derivative-g4-ordinary-vector-lower-reversal.py out/anti4-raw.json
python check-open-derivative-g4-ordinary-gaugino-antifield-lower.py out/anti4-raw.json out/anti4-amplitudes.json
python combine-open-derivative-g4-ordinary-gaugino-antifield-levels.py open-derivative-g4-ordinary-vector-levels.json out/anti4-amplitudes.json out/anti4-combined.json

python replay-open-derivative-g4-ordinary-gaugino-antifield-lower.py 3 out/anti3-top.json --journal out/anti3-top.jsonl --top
python check-open-derivative-g4-ordinary-gaugino-antifield-lower.py out/anti3-top.json out/anti3-top-check.json --top-control 3
python replay-open-derivative-g4-ordinary-gaugino-antifield-lower.py 3 out/anti3-raw.json --journal out/anti3-raw.jsonl
python check-open-derivative-g4-ordinary-gaugino-antifield-lower.py out/anti3-raw.json out/anti3-amplitudes.json --g3-lower-reference out/open-relative-g3-gaugino-antifield-lower-reference.json
```
