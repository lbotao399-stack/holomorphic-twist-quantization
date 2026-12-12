# Sensitivity of the highest bare Ward example to a finite pair change

This is a test in the projected algebra, not a new BMHV
renormalization condition. It uses the same source, spin and
color conventions as [the bare Ward assembly](TWO_DERIVATIVE_BARE_WARD.md).
In particular, use SU(2), with orthonormal colors, and
`Q_- V^A_{+ dot a} = -2 bar(lambda)^A_{dot a}`.

Consider adding a finite pair seed for
`c^U partial_{+ dot+}^2 (f_{++B} + 2 i lambda_B^{ddagger -})`.
In units of `g^4/(4 pi)^2`, take its retained odd polynomial to be
```text
V^U_{+ dot+} V^B_{+ dot+} sum_X (
    V^X_{+ dot+} bar(lambda)^X_{dot-}
  - V^X_{+ dot-} bar(lambda)^X_{dot+}
).
```
It is globally color-equivariant; the symmetric product of the
first two vectors gives the two-dotted-index extension. Set its
order-zero and order-one relative values to zero. At total derivative
order two the three split changes, with zero, one and two derivatives
on the ghost, must be this polynomial times `1, -1, 1`, respectively.
Both differentiated order-one products then vanish, as required by
translation compatibility. The change to the retained mixed row is
the `Q_-` variation of the displayed polynomial.

For source colors `A = B = 1` and the ordered antigluino modes
`(1,dot+),(1,dot-)`, direct exterior-algebra expansion of the
two Ward terms gives the coefficient `+48` of
`(V^1_{+ dot+})^2 V^2_{+ dot+} V^2_{+ dot-}`, in units of
`g^6/(4 pi)^2`. The [exact check](cdd0-finite-shift-test.json)
finds that one quarter of this particular finite shift cancels
the entire four-vector polynomial at these fixed source colors
and antigluino modes, not just the single coefficient `-12`.

This does not cancel the generic tensor or establish that this
seed extends to the required off-shell BV renormalization.
It shows concretely why the bare projected coefficient cannot
be interpreted as prescription-independent, even with the
lower relative pair data held fixed.

```sh
python stage40/ghost/check_two_derivative_finite_shift.py \
  stage40/ghost/cdd0-bare-ward-su2.json stage40/ghost/cdd0-finite-shift-test.json
```
