# Complete SU(2) color tensor of the marked order-five primitive at fixed kinematics

The relative insertion is `(∇_{+dot1}b)_A b_B − b_A(∇_{+dot1}b)_B`
with `b_A = −(bar f_{++,A} + 2 i lambda_A^{‡−})/4`. The external
gaugino and four vector momenta and polarizations are fixed as in the
ordinary fixed-color closure. The loop calculation is in physical
Majorana BMHV. This note completes the color dependence of the
**marked primitive** at that configuration; it does not complete
open-color ordinary Ward subtraction.

We evaluated all 157 ordered marked words on 36 independent coordinates
of the unrestricted invariant tensor. Eighty have no typed Wick path;
the other 77 were evaluated directly, including reflected words rather
than replacing them by their reflections. The barred pole vanishes
word by word as required for the independently marked primitive.
Every historic-color entry matches the earlier independent scalar
replay. The earlier denominator-first calculations independently
check the historic configuration for every word and extra color
coordinates for the three nonzero marked triangles. The general color
replay uses the angular calculation with integer color networks.

The sum is antisymmetric in the two input colors: all 343,359
word-by-word color antisymmetry checks are exact. In SU(2), applying
the adjoint bracket to the first two colors reduces the description
to 15 rank-six coefficients. Equality of the two representations
was checked in all 2,187 full components. The coefficient vector and
evaluation coordinates are in `g5-marked-all-su2-compressed.json`.

In the following table, colors are ordered as two inputs, then the
exterior gaugino and four vectors. The tree column is for the
ordinary incoming pure-vector tree and uses signed curvature-source
normalization; the primitive is literal in `g^5/(4 pi)^2`. The
contrast subtracts the historical primitive times the tree coefficient
ratio, which is independent of the tree normalization.

| Colors | Tree | Marked primitive | Difference from tree scaling |
| --- | ---: | ---: | ---: |
| `(1,2;1,2,3,1,2)` | `2` | `−943/192 − 187i/32` | Reference |
| `(2,3;1,1,1,1,1)` | `0` | `0` | `0` |
| `(2,3;1,1,1,2,2)` | `−12` | `81/16` | `−781/32 − 561i/16` |
| `(2,3;1,1,2,1,2)` | `20+16i` | `−761/96 − 1247i/192` | `−89/16 + 5839i/64` |

At the tree-null color every one of the 157 reconstructed marked words
is individually zero. All 28 incoming pure-vector and 83 outgoing
ordinary words also give zero separately in their pole and local
explicit evanescent finite slots; the sewn bulk input is absent.
This is a useful null control, not a prediction about the remaining
mixed or antifield graphs or the ordinary barred finite part.
The two other colors show that the marked result is **not** a
scalar multiple of the pure-vector tree color tensor. This comparison
does not assign the discrepancy to any missing graph or prove it
survives passage to the full off-shell BV result.
