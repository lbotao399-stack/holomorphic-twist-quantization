# Highest bare Ward variation with two relative holomorphic derivatives

Use the ordinary derivative in the `+ dot+` direction and let its slot
actions be `partial_1` and `partial_2`. The input is
`(partial_1 - partial_2)^2 (f-tilde_A f-tilde_B)`, where
`f-tilde_A = f_{++A} + 2 i lambda_A^{ddagger -}`.
This is the projected curvature Ward identity, not the off-shell
covariant derivative of the two b letters. We retain only the
zero-exterior-derivative component with two antigluinos and four vectors.

For the first source slot the projected Ward insertion is `-g C^W_{AU}`
times the split pair `f_{++W} s'_1(c^U f-tilde_B)`; the other term
exchanges the source colors. Translation of the product gives, in the
first term, the combinations
`partial^2(f_{++W} s'_1(c^U f-tilde_B))`,
`-4 partial(f_{++W} s'_1(c^U partial f-tilde_B))), and
`4 f_{++W} s'_1(c^U partial^2 f-tilde_B)`.
Here a derivative outside the whole product is a total derivative.
For the second source slot the same combination applies with exchanged
colors because the input has even relative degree. This also gives
highest-power split factors `1, -1, 1` before taking the relative
combination. The ghost is removed after the cuts. This calculation
keeps fixed ordinary exterior jets; it does not use equations of motion
to trade their derivatives for nonlinear terms.

At `g^6` only the last term contributes: use the previously calculated
[bare g^4 mixed row](TWO_DERIVATIVE_BARE.md) and the quadratic
`g [V_{+ dot+},V_{+ dot-}]` part of the remaining curvature. This
gives the bare contribution after both source slots are included.
It is not identically zero for SU(2). For example, for source colors
`A = B = 1`, the coefficient of the ordered local monomial
`bar(lambda)^1_{dot+} bar(lambda)^1_{dot-}
 (V^1_{+ dot+})^2 V^2_{+ dot+} V^2_{+ dot-}`
is `-12`, in units `g^6/(4 pi)^2`. This is a local polynomial
coefficient, not an ordered amputated four-vector amplitude.

The [receipt](cdd0-bare-ward-su2.json) contains 72 nonzero source-color
and antigluino-mode rows. It checks 11,340 coefficients exactly by two
assemblies: first recover local bilinear/quadratic coefficients and
multiply by the remaining curvature; then independently distribute the
four labelled vector slots between the curvature and the loop. The
second sum uses distinct ordered assignments for a repeated external
mode and restores the factor of two between the loop's two-vector
amputated coefficient and its local polynomial.

No new finite pair counterterm has been chosen. In particular the
nonzero bare Ward contribution does not establish a nonzero
renormalized Ward variation, let alone close the two-derivative
sector or the full one-loop differential.

```sh
python stage40/ghost/assemble_two_derivative_bare_ward.py \
  stage40/ghost/cdd0-su2.json stage40/ghost/cdd0-bare-ward-su2.json
```

## Independent derivative-direction check

For two operator and two bulk Wick words, directly replace the input
by one derivative in each dotted direction. Compare against half the
first variation of the pure-direction result under the infinitesimal
dotted-spin rotation of the exterior polarizations. The [receipt](cddmixed-test.json)
agrees for all 208 graph and color pole/finite entries,
including 104 nonzero entries. This check precedes color evaluation;
it is not a direct enumeration of the entire mixed-direction row.

```sh
OPENBLAS_NUM_THREADS=1 python stage40/ghost/check_two_derivative_mixed_rotation.py \
  stage40/ghost/cdd0.json stage40/ghost/cddmixed-test.json
```
