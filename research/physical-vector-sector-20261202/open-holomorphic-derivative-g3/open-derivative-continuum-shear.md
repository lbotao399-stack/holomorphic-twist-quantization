# Finite BMHV Ward equality over the active one-parameter shear

This strengthens the [exact four-node reduction](open-derivative-scalar-masters.md)
in the fixed SU(3) first-relative-holomorphic-derivative, one-gluino,
two-vector projection. Hold the colors and polarizations fixed and put
$q(s)=(1,s,2,2s)$, $p_1=(0,1,0,2)$, and $p_2=(1,-1,1,0)$.
The first vector is longitudinal. No claim is made for the general
color or off-shell tensor.

The Wick numerators are recovered as polynomials in the shear variable
from eleven Gaussian-rational node reconstructions and rechecked on a
twelfth node. For each aggregate family and routed denominator list,
the reconstruction includes zero coefficients and missing layouts.
A conservative bound of ten follows by counting one possible momentum
per propagator numerator, the explicit momentum slots of the
interaction and source terms, and the Euler/curvature sewing factors.
The reconstructed polynomials have maximal degree five. The previously
vanishing extra upper gauge-antifield and lower additional-antifield
packets were separately checked coefficient by coefficient across all
nodes, with the same conservative bound.

The scalar-master reduction is then performed **with a formal shear
parameter**. It does not interpolate finite amplitudes or compare
numerical logarithms. Every distance between surviving routes is one
of $5$, $5(1+s^2)$, and $5(1+(s+1)^2)$ throughout the family. The
plane Gram determinant stays positive and constant for real $s$.
The reducer represents the logarithms of 5, $1+s^2$,
$1+(s+1)^2$, and $\mu^2$ by independent variables. This excludes
accidental arithmetic cancellation where routed invariants coincide
or have common prime factors.

After the already verified lower source and quadratic bulk bubbles
are included, the pole, simple scalar triangle and all four formal
logarithmic coefficients cancel as rational functions of $s$.
The finite ordinary barred source plus barred cubic and full
quadratic bulk remainder is exactly
$$
 -\frac{83+28s}{16}-\frac{153i}{32}.
$$
Include the ordinary explicit hatted source term
$(20s-5)/16-127i/32$ and the cubic bulk hatted term $12(s+1)$.
The additional upper/lower hatted antifield packets vanish by the
earlier symbolic-color contractions. The complete compared finite
ordinary value is then
$$
 \frac{13+23s}{2}-\frac{35i}{4}.
$$
Direct substitution in the separately Wick-contracted marked local
polynomial proves equality with that expression on the entire shear.
The ordinary and marked calculations are two evaluations of the same
projected breaking, not terms to be added together. This result leaves
the remaining general finite contact, spin, color, momentum, and
coupling sectors open.

## Reproduce

Run from the Stage 36 work directory containing the earlier replays
and exact tables:
```sh
python replay-open-derivative-continuum-shear.py
for s in $(python replay-open-derivative-continuum-shear.py --range); do
  python replay-open-derivative-continuum-shear.py --omitted --node "$s"
done
python check-open-derivative-continuum-shear.py
```

The bundled numerator certificate is
`open-derivative-continuum-shear-numerators.json`, SHA-256
`b4bde37a5d714b7dae864e2d9bc40134ea1105c5cdb6546afefc4d7d2eb4fbc5`.
Use `--certificate open-derivative-continuum-shear-numerators.json`
to replay the formal master reduction without rerunning Wick samples.
The separate node commands certify the denominator/layout census and
reconstruct that file independently.
