# Physical ordinary bulk Ward graphs at the open-color g⁴ probe

This packet evaluates the bulk term before adding the action, input-source and outgoing-source renormalization counterterms. It uses the same literal relative holomorphic covariant derivative of two BV-completed `b` insertions, external polarizations, nonexceptional momentum transfer and open SU(2) colors as the [primitive marked calculation](open-derivative-g4-complete-primitive-marked.md). Results from the independent marked calculation are loaded only after the ordinary Ward sum has been assembled.

## Tree sewings and loop census

The four-field loop has one exterior vector as a spectator on the quadratic tree source. The adjoint color of the joining leg is summed, and its momentum on the loop is minus the sum of the three active external momenta. The open-color tree operation evaluates both differentiated sites. The slot-by-slot derivative of the two-letter tree source agrees with the independent product rule evaluated on the external polarizations, including every zero color assignment. At this probe only spectator slot 1 survives. The two loop channels have a gluino entering the Majorana Euler term or a vector antifield entering the rigid variation term. The calculation keeps their relative BV sign. Both cubic and quartic Yang–Mills vertices are included at the four-field endpoint.

For the lower-valence bulk graphs, two and three exterior vectors can sit on the tree simultaneously. The source order is then one or two, respectively. The remaining loop is evaluated in both Euler and rigid channels, using all source partial-derivative and connection terms of the relevant valence. This gives six nonzero tree-sewing packets. The lower loop restores terms the four-field endpoint cannot supply. As calibrations, the older cubic-order three-field bulk amplitude is reproduced with the same three Laurent components, and the two-field amplitude agrees after adding the explicitly hatted part, which was already included in the older closed formula.

Each grouped Laurent pole and explicit evanescent term is independently checked by Wick–Taylor and shifted simplex integrations. A doubled massless propagator is tested for soft suppression in the barred and rank-zero-hat numerator before its Laurent expansion. Maximal triangle and box cuts, differentiated for repeated propagators, agree exactly with the finite master reduction. Ten separately integrated finite samples agree within an absolute difference of `8e-12`.

## Ordinary sum before counterterms

The independently computed four-field bulk endpoints cancel both remaining boxes after the [ordinary incoming minus outgoing sum](open-derivative-g4-ordinary-outgoing-gauge.md). The four-field endpoints and lower-valence bulk graphs together cancel every remaining triangle coefficient, all logarithms and the pole. No counterterm or twisted result is used in these cancellations.

| Quantity | Signed curvature-source normalization, units of g⁴/(4π)² |
|---|---:|
| Remaining pole | 0 |
| Barred finite part | 4669/480 + 1057i/160 |
| Explicit hatted finite part | 1637/160 + 4649i/480 |
| Total finite part | 479/24 + 391i/24 |

The literal two-`b` insertion scales the signed calculation by `-1/4`. Its ordinary Ward result **`-479/96 - 391i/96`** agrees exactly with the independent primitive marked result at this projection. This is a finite bare ordinary/marked equality in this field projection. It is not a claim about the renormalized differential, arbitrary open colors or momenta, or the other BV components.

## Replay

```sh
mkdir -p out
export OPENBLAS_NUM_THREADS=1
python replay-open-derivative-g4-ordinary-bulk-endpoints.py 3 out/bulk-ep-control.json \
  --calibrate out/open-relative-g3-ordinary-bulk.json
python replay-open-derivative-g4-ordinary-bulk-lower.py 3 out/bulk-low-control.json \
  --calibrate out/open-relative-g3-ordinary-bulk.json
python replay-open-derivative-g4-ordinary-bulk-endpoints.py 4 out/bulk-ep.json
python replay-open-derivative-g4-ordinary-bulk-lower.py 4 out/bulk-low.json
python combine-open-derivative-g4-ordinary-bulk.py open-derivative-g4-ordinary-outgoing-gauge.json \
  out/bulk-ep.json out/bulk-low.json out/g4-bare-ward.json \
  --compare-marked out/open-relative-g4-complete-marked-verified.json
```

The [verification receipt](open-derivative-g4-ordinary-bulk.json) records the tree sewings, unbarred and barred residues, scalar-master coefficients and independent finite checks.
