# Barred spin selection at the logarithmic threshold

This note concerns the ordinary incoming loop before sewing its
exterior tree vertex. It uses the pure-curvature part of
`(nabla_{+ dot 1} b)_A b_B - b_A (nabla_{+ dot 1} b)_B`,
with `b_A = -(bar f_{++,A} + 2 i lambda_A^{ddagger -})/4`.
The two relevant channels are the effective-order-three vector
antifield loop (subsequently sewn to the quartic vector equation
of motion) and the effective-order-four two-gluino loop
(subsequently sewn to the nonlinear rigid antifield term).

In the latter loop there are two fixed Majorana--vector vertices,
no Majorana--antighost mixing, and two external Majorana legs.
With operator degree `p`, `q` additional quartic vertices and
`r` additional cubic vertices, the exterior count is
`m = p + 2 + 2q + r` and the number of propagators is
`N = 3 + q + r`. If `a` of the additional cubics are
Majorana--vector vertices, there are `1+a` Majorana numerators.
The maximum loop degree is `(3-p) + (r-a) + (1+a) = 4-p+r`;
the deficit from `2N-4` is `m-4`. Thus at effective order
four the two-gluino loop is at most logarithmic. The companion
[rank proof](open-derivative-g5-nonlinear-vector-antifield-degree.md)
puts the effective-order-three vector antifield loop at most
logarithmic as well. The mixed repeated soft denominator is
integrable by that proof; the two-gluino loop has no repeated
denominator at nonexceptional exterior kinematics.

A logarithmic UV residue is independent of exterior momenta before
the tree sewing; this includes the pole that generates a finite
evanescent contribution. The four-dimensional barred rotations
remain exact in the BMHV Wick algebra and angular averages.
Restore the rigid ghost spinor in the mixing vertex as an
external spurion before restricting to its chosen component.
Under the left barred spin group, a vector, a vector antifield,
a Majorana field, and a rigid ghost spinor each have spin at
most one-half. The logarithmic two-gluino loop has two vectors
and two gluinos. The logarithmic vector antifield loop has a
vector, a vector antifield, a gluino and the rigid ghost spurion.
The maximum total left spin in each case is two.

The left spin of the source component is five-halves: both
`bar f_{++}` factors carry left weight one, and the derivative
`nabla_{+ dot 1}` carries left weight one-half. This remains
true of the connection part of the derivative. There is no
weight-five-halves component of either momentum-independent
output space. Hence neither UV pole nor explicitly evanescent
finite term from its pole survives, independently of Lie algebra
or the exterior polarizations. This argument does not set the
barred finite amplitudes to zero: those amplitudes retain external
momenta and may carry the missing spin.

The [rank replay](check-open-derivative-g5-nonlinear-fermion-degree.py)
checks 30,464 oriented sites in the effective-order-four
two-gluino loop, including 12,224 sites at the logarithmic
threshold. The [unprojected angular replay](check-open-derivative-g5-nonlinear-triple-unprojected.py)
independently tests all 544 logarithmic sites of the triple.
Both angular slots vanish at every site with the Lorentz indices
and color networks left open. This check does not use the two
historical exterior color projections. The
[raw numerator control](g5-nonlinear-triple-su2-uv-control.json)
checks an additional non-historical sewn polarization at eight
distinct denominator routes by direct Feynman-parameter residues.
