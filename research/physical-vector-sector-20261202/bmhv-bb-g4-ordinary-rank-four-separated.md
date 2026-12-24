# Channel-separated rank-four Ward probe for the contracted `bb` insertion

This is a second off-shell Euclidean test for the physical Majorana BMHV computation of the one-loop contracted `bb` row. It is not an all-kinematics result, and it does not cover the remaining BV exterior species.

Ordered exterior slots are the dotted gluino, then three vectors. The momenta and spin/polarization choices are

| Slot | Momentum | Exterior component |
| --- | --- | --- |
| 0 | `(1,0,2,0)` | `(0,0,1,0)` |
| 1 | `(0,1,0,0)` | `(1,0,0,1)` |
| 2 | `(1,-1,1,0)` | `(0,1,1,-1)` |
| 3 | `(0,1,0,4)` | `(0,0,1,1)` |

The momentum rows have determinant `-4`. The gluino Euler components are `(i,-2i)`, so the minus sewing that vanished on the prior rank-three probe has to be computed as well. In binary mask order from 1 to 15 the squared subset momenta are

```text
5, 1, 6, 3, 14, 2, 13, 17, 22, 20, 25, 18, 29, 19, 30
```

A triangle route selects two disjoint nonempty subsets, up to exchanging them. There are `(3^4 - 2*2^4 + 1)/2 = 25` pairs. Its three virtualities encode the subsets and their union, with the union the unique maximal mask under inclusion. Distinct subset scales make the map injective here. At the prior proposed rank-four point, the partitions `0|2` and `0|12` gave the same scalar key `(3,5,14)`; here their keys are `(3,5,14)` and `(2,5,13)`, respectively. The 18 interior boxes and 12 endpoint boxes have distinct canonical scalar keys. The unordered triples of opposite-edge products, taken up to common scale, are also pairwise distinct.

The finite reduction tags each logarithm by its subset mask, not by the prime factorization of its integer squared scale. Thus a cancellation in this basis cannot use, for example, an accidental numerical relation between the logarithms of squared scales at this point. The common scale logarithm is still kept separately and its coefficient is checked against the pole.

The independent marked Wick sum for exterior colors `(1,1,2,2)`, `(1,2,1,2)`, and `(1,2,2,1)` gives literal projected coefficients `3/2`, `-3/4`, and `-3/4`, in units of the rigid ghost times `g^4/(4π)^2`. This reprojects the momentum-degree-zero four-field marked tensor, not an inference from the ordinary Ward terms. The ordinary replay is performed first on `(1,1,2,2)`.

## Replay

- `replay-bb-g4-ordinary-rank-four-upper.py` prints the exact geometry check with no arguments. With `--family`, it computes and checkpoints the direct four-field Ward-source numerators and independently replays the local terms.
- `replay-bb-g4-ordinary-rank-four-sewings.py` runs the remaining separately defined contributions and performs the master reduction in the subset-labelled basis. Use `tag --upper FAMILY` after running the corresponding upper family. The ordinary replay outputs are isolated under `out/rank-four-separated/`.
- `check-bb-g4-ordinary-rank-four-separated.py` audits the available contributions against the independent marked tensor; `--require-complete` requires a cancellation with matching finite coefficient. The raw marked tensor is the same pinned input documented in [the first Ward probe](bmhv-bb-g4-ordinary-full-ward-probe.md).

## Verified partial ordinary checkpoint

The four-field minus source partner has ten nonzero routed barred numerators. Its independent local replay gives zero pole and zero explicit evanescent finite term. Its finite barred term is not zero: it contains two scalar boxes, six triangles, and seven subset logarithms. Replacing the tagged logarithms by their numerical-scale symbols reproduces the untagged evaluation exactly. This is why the original rank-three projection, where this whole partner vanished, did not test its cancellation.

All six ordinary four-field bulk sewings have been integrated, including the quartic contacts, and each has zero pole. The sum of the lower-valence ordinary bulk sewings has pole `8` and explicit evanescent finite contribution `-12` in the signed source-engine normalization. The independent quartic tree coefficient is `-4`, so the pure-vector upper pole benchmark is `16` in that same normalization. The checked partial sums and remaining inputs are listed in the checkpoint JSON. None of these intermediate finite expressions is the full ordinary rank-four result.

All eleven nonlinear source sewings are now directly integrated. Their total pole is `-24` and their explicit evanescent finite contribution is `-2`, also in the signed source-engine normalization. Both poles are obtained before summing the upper graph families. Together with the lower-valence bulk result, the classical four-field bulk result, and the independent quartic tree, the required total upper pole is `16`. The checkpoint records each nonzero nonlocal coefficient the upper sum must cancel; these are **targets**, not reverse-inferred upper measurements.

For the ten actually occurring minus-source numerators, all superficial UV degrees are `-1` and all inverse routes in each numerator are distinct. Independent Cartesian simplex quadrature without pinching any propagator agrees with the scalar reduction route by route (maximum absolute numerical difference `1.94e-10`, at 42 nodes per sector coordinate). The quadrature check is numerical, alongside the exact rational coefficients and the separate local pole replay.

## Independent integration of two actual pentagon numerators

A separate Cartesian simplex quadrature checks the ultraviolet-convergent part (loop-momentum degree at most five) of two actual all-cubic vector pentagon numerators, with exterior orders `(0,1,2,3)` and `(0,2,3,1)`. Each part has 125 monomials. The polynomial is integrated without pinches: for five unit-power denominators, the coefficient multiplying the (j)-fold Laplacian of the shifted numerator is (Gamma(3-j)/(4^j j!)), divided by the Feynman quadratic to power (3-j). Summing the ordered simplex sectors with a smooth endpoint substitution gives agreements of `1.99e-10` and `6.95e-8` against the scalar reduction, respectively. This numerical test does not integrate the degree-six logarithmically divergent part. The full barred tensor reduction, including that part, gives pure-vector upper pole `16`, matching the independent quartic tree benchmark.

    OPENBLAS_NUM_THREADS=1 python check-bb-g4-rank-four-vector-degree-five-direct.py

## Complete ordinary Ward sum at colors (1,1,2,2)

All 28 separately computed graph packets are present. The ordinary sum cancels the pole, all 30 allowed box keys, all 25 allowed triangle keys, and all 15 independent subset logarithms and the subtraction-scale logarithm. Of the allowed box and triangle keys, 18 and 23, respectively, survive in at least one of the four grouped contributions before the final sum. Neither the marked result nor assuming the cancellation was used to fix a coefficient of an ordinary graph.

| Ordinary contribution | Pole, signed source engine | Explicit evanescent finite |
| --- | ---: | ---: |
| Four-field upper-source Ward terms | 16 | 25/4 |
| Lower-source Ward terms | -24 | -2 |
| Four-field bulk loops | 0 | 0 |
| Lower-valence bulk loops | 8 | -12 |
| Sum | 0 | -31/4 |

The pure-vector upper finite reduction and the independent local replay both give pole 16. They use 124,416 and 139,520 Wick attachments, respectively, in addition to 16 ordered five-route chains. Each of the independently computed upper rigid-curvature partners, the minus-source partner, and the gluino-pair and transverse antifield sewings has zero pole and zero explicit evanescent finite contribution. The two previously untested minus sewings are included; each individually contributes a nonzero finite expression.

The total barred finite residue is $7/4$, and the explicit evanescent finite residue is $-31/4$. The signed-source sum is therefore $-6$, giving literal $bb$ coefficient $3/2$ in units of the rigid ghost times $g^4/(4\pi)^2$. The independent marked replay gives $3/2$ on exactly this projection. The other two listed color targets have not been checked by the complete ordinary calculation at this point. This is not a general-kinematics or complete BV statement.

[Exact assembled receipt](out/bb-g4-ordinary-rank-four-separated.json) · [Independent finite pentagon quadrature](out/bb-g4-rank-four-vector-degree-five-direct-quadrature.json)

    OPENBLAS_NUM_THREADS=1 python check-bb-g4-ordinary-rank-four-separated.py --require-complete
