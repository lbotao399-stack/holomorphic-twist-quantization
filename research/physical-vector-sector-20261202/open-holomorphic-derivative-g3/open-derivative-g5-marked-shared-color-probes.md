# Shared-contraction color checks for the order-five marked differential

These checks extend the order-five marked, same-kinematics
calculation beyond a single SU(2) color projection. For each Wick
contraction the color graph is first evaluated as an integer tensor
network of adjoint deltas and structure constants. Its entire probe
vector multiplies a single computation of the Lorentz and spinor
numerator. In the leading Taylor path, the integrated vector is
accumulated in Gaussian integers with a proven accumulator bound.
The normalization is divided out only after taking the sum.

The original projection is replayed exactly for each processed
vertex word, independently of the construction of the new color
test. For three nonzero oriented gauge/gluino triangles, all 108
color-projected coefficients agree between the blocked Taylor
calculation and the denominator-first simplex calculation. An
independent invocation of the original scalar Wick evaluator
also reproduced all three coefficients with colors
(1,2,1,1,2,2,3), which differ from the calibration projection. The
additional sample includes a higher-valence word containing a
quartic Yang-Mills vertex. These are marked local contributions,
not color-general checks of the ordinary Ward cancellation.

## Antisymmetric two-input color space

Let the first two adjoint arguments be the two insertion colors.
The relative covariant-derivative operator is antisymmetric in
them. In SU(2) their antisymmetric square is another adjoint, mapped
by the Lie bracket. The rank-seven tensor thus corresponds to a
rank-six tensor with one bracket color followed by the five exterior
colors. Its invariant dimension is 15, not the unrestricted
rank-seven dimension 36.

The [antisymmetric basis receipt](su2-antisymmetric-g5-color-basis.json)
gives 15 explicit physical color probes and an integer inverse.
The original fixed probe is the first of these. The reconstruction
was checked over 78,732 components of the antisymmetric projections
of the unrestricted invariant basis, without fitting any loop data.
The three sample marked words were separately checked for source
antisymmetry, before applying this compression.

The [gauge original-integral receipt](g5-color-fixed-gauge-direct-check.json)
also checks three finite integrals from the earlier, now closed
fixed-color ordinary calculation, including a six-propagator
geometry. The largest difference at quadrature order 22 is
3.52e-13. That test does not replace either exact color reconstruction
or the exact finite Ward algebra.
