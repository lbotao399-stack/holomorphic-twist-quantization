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
