# Open relative source: incoming vector-antifield and shifted-antighost cycles

This packet uses the fixed SU(2) colors, barred polarizations, nonexceptional transfer and relative-derivative source of the ordinary vector pentagon calculation. It keeps the two-slot, linear-curvature term. It replaces each of the three exterior vector slots in turn by either a vector antifield or a shifted antighost. The external gluino remains in the first slot. For the vector antifield the sewing uses the ordinary vector Euler factor `-p^2 V`; for the shifted antighost the factor is `-i p·V`. The vector color moves with the replaced leg; neither sewing introduces a trace-order exchange sign. The second chosen vector is transverse to its own momentum, so the shifted-antighost sewing at that slot vanishes, independent of the Wick sum.

Both families have a valence-two, zeroth-order ghost–gluino mixing insertion on the cycle. Its repeated momentum gives six propagators on five distinct routes. There are 90 nonzero barred numerator packets after grouping by exterior slot and the multiset of routes. No diagram in this packet is treated as a simple five-denominator pentagon. The Weyl slots are the barred projection of the same ordinary BMHV Majorana vertices. The vector antifield remains odd even after its polarization axis is contracted.

## Exact checks

- The open-color vector-antifield and antighost amplitudes reproduce both earlier, corrected `g^3` four-route master coefficients, without fitting the Ward sum.
- The ordered `g^4` Wick scan checks 3,780 channel/sequence/external-slot/regulator combinations, including typed zeros. It computes the barred numerator and evanescent projection separately. The [local receipt](open-derivative-g4-mixed-pentagons-local.json) lists the pole, explicit evanescent finite term, and numerator size for each placement.
- On every nonzero barred route the numerator at the soft momentum of the doubled line vanishes. This is required before interpreting its Laurent pole as UV. The Cartesian UV expansion of the unintegrated numerator independently agrees with the explicit Wick–Taylor computation.
- Both the barred logarithmic UV pole and the explicit evanescent finite term vanish on every route in these two incoming families. This does not imply that their barred finite amplitudes vanish.

In the scalar reduction, solving the four independent differences of denominators fixes the barred loop vector as an affine polynomial in the inverse propagators. To check the terms still containing all five denominators, differentiate the numerator times the radial measure at the doubled propagator. At four dimensions the radial measure contributes its inverse first power. The resulting derivative check is for the five-denominator contribution only; pinches in the full tensor reduction also produce boxes, triangles and bubble logarithms.

The files use the signed curvature normalization of the earlier ordinary pentagon packets. Multiply any nonzero amplitude by `-1/4` for the literal relative two-b source. This calculation does not include higher-valence source terms, outgoing or bulk Ward diagrams, or counterterms. It is not a renormalized value of the one-loop differential.

## Reproduce

From this directory, with NumPy and SymPy:

```sh
mkdir -p out
export OPENBLAS_NUM_THREADS=1
python replay-open-derivative-g4-ordinary-mixed-pentagons.py 3 out/mixed-g3.json --journal out/mixed-g3.jsonl
python check-open-derivative-g4-ordinary-mixed-pentagons.py out/mixed-g3.json out/mixed-g3-check.json --reference open-derivative-g3-mixed-box-reference.json
python replay-open-derivative-g4-ordinary-mixed-pentagons.py 4 out/mixed-g4.json --journal out/mixed-g4.jsonl
python check-open-derivative-g4-ordinary-mixed-pentagons.py out/mixed-g4.json out/mixed-g4-local.json --local-only
```

The `g^4` per-word numerator archive has SHA-256 `b6c4c9acce284981ebd7a706279c9a154c66220616311416263bbbc447170a91`. The full barred finite reduction has SHA-256 `c7b6a7f4eb5aea9093fb336c8446bbdcb68762ac6f38e0675c352a5ca1555bdd`. The [finite sums](out/open-relative-g4-mixed-pentagons-finite-sums.json) include all 90 verified doubled routes. Each of the five nonzero placements has 21 box and 24 triangle master geometries. The differentiated cut independently agrees with the five-denominator part of the reduction on each route.

Adding these amplitudes to the ordinary linear-source vector, rigid gaugino-antifield, and two-gluino channels still leaves 21 nonzero box and 24 nonzero triangle master coefficients. The [combined incoming sum](open-derivative-g4-ordinary-upper-pentagons-sum.json) has pole `-47/12+13i/4` and explicit evanescent finite term `11/80-23i/240` in the signed curvature units. This is not the full Ward sum. The next calculation must include lower-valence source and nonlinear sewing terms before those nonlocal coefficients can test closure.

After replaying the numerators, use the same checker without `--local-only` to reconstruct the complete finite routing receipt. To assemble the published family sums, run:

```sh
python combine-open-derivative-g4-ordinary-upper-pentagons.py out open-derivative-g4-ordinary-upper-pentagons-sum.json
```
