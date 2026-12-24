# Nonlinear ordinary incoming sewings at the open-color g⁴ probe

The source is the relative holomorphic covariant derivative of two BV-completed `b` insertions in untwisted Majorana DR–BMHV. The momenta, polarizations and open SU(2) colors are those of the [original four-exterior probe](open-derivative-g4-complete-primitive-marked.md). No exactness, cohomological projection or twisted answer is used. This calculation adds nonlinear tree sewings to the [linear incoming packet](open-derivative-g4-ordinary-mixed-levels.json), before subtracting the outgoing and separate bulk Ward amplitudes or imposing counterterms.

## Exterior maps

Number exterior slots 0–3, with slot 0 the surviving gluino. The nonlinear Majorana Euler derivative combines slot 0 with each vector separately. The effective antifield carries the sum of the two momenta, the actual structure constant times the Majorana bilinear, and the remaining two vectors stay in their original order. The loop evaluation includes the explicit source antifield and both rigid and gauge spin projections. The term labeled `bulk-plus` or `bulk-minus` in the packet means the rigid antifield vertex **inside the ordinary incoming source loop**, not the separate full Ward bulk subtraction.

A pair of exterior vectors enters either the second gluino slot through the rigid curvature variation or the vector-antifield slot through the cubic Yang–Mills Euler derivative. The vectors in slots 2 and 3 have the same color, so their quadratic sewing vanishes. The cubic exterior sewing from the quartic Yang–Mills term combines all three vectors, with two exterior legs remaining on the source loop. The vector at the combined slot has color 2 and projector `(0,1,0,-2)`. Its coefficient agrees between the sum over permutations of the signed `4g` vertex and the direct commutator square. The shifted antighost Euler map is linear and supplies no additional pair sewing here. In all cases the source transfer is unchanged.

## Verification

The Wick calculation uses full (uncompressed) exterior tensors. It preserves the order of odd external slots. The Laurent pole and explicit hatted finite term are evaluated separately by Cartesian Taylor expansion and by shifted radial and Feynman-simplex moments. The latter keeps all radial orders with a pole, including superficial power divergences in the lower-source graph. Barred finite amplitudes are reduced to scalar masters and checked by independent maximal triangle and box cuts; doubled lines are differentiated on the cut. The soft numerator is checked before reducing any doubled line. All seven earlier cubic-order nonlinear amplitudes, including their finite barred and explicit hatted pieces, are reproduced as a calibration.

The [exact packet sums](open-derivative-g4-nonlinear-incoming.json) retain the three parts of each amplitude and the remaining master coefficients of the combined incoming result. These use the signed completed-curvature normalization in units of `g^4/(4π)^2`; multiply by `-1/4` to obtain the literal relative two-`b` insertion. They are not a renormalized value of the one-loop differential.

## Result at the original probe

The 17 packets give 93 grouped routed residue checks, 38 maximal box checks, and 44 maximal triangle checks. The 5 gauge-antifield packets have no surviving contraction on this probe. In the signed source convention the nonlinear subtotal has pole `-35/6 + 58i/3` and explicit evanescent finite term `2/3 + 3i`. The full incoming subtotal has pole `25/2 + 14i` and explicit evanescent finite term `173/40 + 61i/120`.

The insertion transfer has squared norm 23. All **11 box** and **7 triangle** coefficients having this invariant in their master label cancel exactly between linear and nonlinear terms on this probe. The nonlinear packet has no other box coefficients, but it also changes 14 triangle coefficients without the transfer invariant. **8 box and 17 triangle** coefficients still survive in the incoming sum. The outgoing and separate bulk Ward amplitudes must be computed before this can be tested for locality. Cancellation of these 18 coefficients at the fixed probe does not establish a generic tensor identity.

## Replay

```sh
export OPENBLAS_NUM_THREADS=1
mkdir -p out
python replay-open-derivative-g4-nonlinear-incoming.py out/nonlinear-g4.json \
   --calibrate out/open-relative-g3-nonlinear-lower.json \
   --calibrate-hats out/open-relative-g3-nonlinear-lower-hat.json
python combine-open-derivative-g4-nonlinear-incoming.py \
   open-derivative-g4-ordinary-mixed-levels.json out/nonlinear-g4.json out/incoming-g4.json
```
