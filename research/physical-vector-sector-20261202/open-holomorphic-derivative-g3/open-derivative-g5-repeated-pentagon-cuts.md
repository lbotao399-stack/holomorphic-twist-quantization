# Independent four-cuts of the order-five outgoing gauge pentagon

The calculation concerns the original fixed SU(2) probe of the gauge
variation of the relative holomorphic derivative of two BV-completed
b factors. A zero-exterior-momentum ghost–Majorana mixing vertex makes
one propagator occur twice. The top gauge word therefore has six
denominators but only five distinct inverse propagators.

For chosen four distinct inverse propagators, subtract one of them
from the other three. These three linear equations fix the component
of the loop momentum in the span of the three shift differences.
The remaining component has two roots. The derivative of the
four-denominator Jacobian divided by the Jacobian is one half the
logarithmic derivative of the square of that remaining component.
When the doubled propagator belongs to the cut, the residue
differentiates both the numerator and the entire uncut denominator,
and subtracts this logarithmic Jacobian contribution. When the
doubled propagator does not belong to the cut, it is left squared in
the uncut denominator. Average over the two roots and normalize
against the simple scalar box. All operations are rational after
taking that average.

This test is independent of the tensor recurrence, not of the Wick
numerator. As an artificial control it reproduces the standard
four-denominator result for a simple box and for each doubled
denominator slot. It also agrees with direct cancellation of a
doubled inverse propagator against the numerator in all five cuts
of a synthetic pentagon.

For an actual gauge route with 232 numerator monomials, the five
independently evaluated box residues all agree exactly with the
tensor recurrence. See
[g5-gauge-repeated-pentagon-first-cut.json](g5-gauge-repeated-pentagon-first-cut.json).
The checking program also supports comparison of multiple original
routes after the full gauge contraction. Neither this route check
nor the vanishing of the gauge sextagon UV residues by power counting
implies cancellation of the full ordinary finite Ward sum.

The compact fixture includes all 232 exact polynomial coefficients
and the expected recurrence coefficients. To replay its independent
cut without the raw Wick journals:

```sh
python check-open-derivative-g5-gauge-repeated-pentagon-cuts.py \
  --fixture g5-gauge-repeated-pentagon-first-cut.json
```
