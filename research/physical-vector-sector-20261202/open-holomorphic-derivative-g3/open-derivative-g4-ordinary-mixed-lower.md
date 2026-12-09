# Lower ordinary vector-antifield and shifted-antighost amplitudes

This is the fixed open-color SU(2) projection of the physical, untwisted BMHV one-loop Ward calculation for the relative holomorphic covariant derivative of two BV-completed `b` insertions. The insertion carries nonzero momentum transfer; the colors, momenta and spin projection agree with the earlier [ordinary five-distinct-denominator packet](open-derivative-g4-mixed-pentagons.md). The surviving gluino stays in physical slot zero. Each of the other three slots is replaced separately by the linear Euler vector-antifield term or by the shifted antighost term. The latter vanishes identically in slot two because the exterior polarization is transverse.

The Wick sum includes each admissible ordering of the mandatory vector-antifield (or ghost–gluon) vertex, the gluino–gluon vertex and the order-zero two-valent mixing vertex. Additional ordinary cubic and quartic vertices are kept where allowed. At fixed total order `g^4`, the relative source supplies the remaining power; its partial-derivative and connection terms are both included. The two-valent vertex gives one doubled massless denominator. The actual lower packet has three or four **distinct** denominators, not three or four propagator factors.

## Exact checks and result

- The projected Wick numerator and the direct Wick–Taylor pole agree on 138 word/route checks. There are 138 exact orientation-reversal checks before geometric master merging, and 15 explicit full-tensor checks of the exterior indices across the five nonzero placements.
- The maximum barred-plus-hatted numerator degree is at most two times the propagator count (including the doubled factor) minus five on every word/route. Thus the UV pole and explicit hatted finite contribution vanish termwise in the local Taylor extraction. The grouped barred soft numerator also vanishes when the loop momentum is the negative of the doubled-line shift, excluding a hidden soft pole in this reduction. Hat monomials either carry positive hat degree or pass the same soft check.
- The finite tensor reduction passes all 66 differentiated maximal box cuts and all 10 differentiated maximal triangle cuts before summing the projected channels. For the triangle cut the four-dimensional transverse space has dimension two: the radial measure is constant, so the derivative acts only on the affine solution of the inverse-propagator differences and on the radial powers in the angular numerator. For the box cut the one-dimensional transverse measure contributes a radial power of minus one-half. Neither check is inferred from a Ward cancellation.

The [exact finite amplitudes and combined sum](open-derivative-g4-ordinary-mixed-levels.json) are nonzero. The sum of the new lower amplitudes alone has 10 nonzero scalar box coefficients and 22 triangle coefficients. Adding them to the previously checked linear incoming graphs leaves **19 boxes and 24 triangles**, down from 21 boxes and 24 triangles. The combined signed-curvature pole and explicit hatted finite coefficient are unchanged: `55/3 - 16i/3` and `439/120 - 299i/120`, in units of `g^4/(4π)^2`. Multiply by `-1/4` for the literal two-`b` insertion. These are linear incoming results at one projection, not the full Ward sum or the renormalized `s_1`. Nonlinear exterior sewings, outgoing and bulk insertions, and counterterms are still separate.

## Replay

```sh
mkdir -p out
export OPENBLAS_NUM_THREADS=1
python replay-open-derivative-g4-ordinary-mixed-lower.py 4 out/mixed4-lower-raw.json --journal out/mixed4-lower-wick.jsonl
python check-open-derivative-g4-ordinary-mixed-lower-axes.py
python check-open-derivative-g4-ordinary-mixed-lower.py out/mixed4-lower-raw.json out/mixed4-lower-amplitudes.json
python combine-open-derivative-g4-ordinary-mixed-levels.py open-derivative-g4-ordinary-gluino-pair-levels.json out/mixed4-lower-amplitudes.json out/mixed4-linear-incoming.json
```
