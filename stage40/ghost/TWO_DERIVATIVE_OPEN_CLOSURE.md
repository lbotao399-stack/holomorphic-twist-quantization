# Open-color closure of the higher bare mixed coefficients

The input is
`c^U partial_{+ dot+}^2 (f_{++B} + 2 i lambda_B^{ddagger -})`.
This note checks the complete open-color
[bare g^3](TWO_DERIVATIVE_G3.md) and
[bare g^4](TWO_DERIVATIVE_BARE.md) finite coefficients for this
projected row. The transformation is the classical projected
`Q_- V_{+ dot a} = -2 bar(lambda)_{dot a}`,
`Q_- bar(lambda) = 0`, commuting with ordinary derivatives.

Each recorded color contraction is a trivalent tree: at g^3
there are five exterior colors and at g^4 six. Root it at the
ghost color. Cyclic invariance of the invariant pairing moves the
rootward index of each structure constant into its first
slot, leaving the ordered bracket of its two other slots.
Expand that bracket as the commutator in the associative
algebra on the remaining exterior color labels.

For the variation, replace each vector by an antigluino of
the corresponding spin and momentum. Sum the signed assignments
of the three ordered exterior antigluinos to the two original
antigluino slots and the new one; keep the leftover vector fixed.
At g^4 sum both choices of varied vector. Divide by the input
vector factorial, which restores the local-polynomial convention.
Sort all terms by their associative color word before summing
their projected polarization and momentum polynomials.

The [exact replay](cdd0-open-qminus.json) gives zero separately
at each of the 24 associative words at g^3 and each of the
120 at g^4. Removing the direct assignment on one varied leg
makes all 24 and 120 coefficients nonzero, so the sums are
sensitive to the signed assignments. No equations of motion
or color dimensions were substituted. Embedding of the free
Lie algebra into its tensor algebra makes these color identities
valid for every gauge Lie algebra with the invariant form used
in the marked-cut calculation.

Consequently the classical doublet homotopy applied in the
[SU(2) replay](TWO_DERIVATIVE_PROJECTED_PRIMITIVE.md) also
constructs a projected finite pair change for the same open
color tensors, preserving the lower powers and relative
derivative data if applied only to these two orders.
This is not an off-shell BV extension, a claim that the bare
contributions were zero, or a determination of the original
BMHV finite source counterterm.

```sh
python stage40/ghost/check_two_derivative_open_qminus.py \
  stage40/ghost/cdd0-g3-sum.json stage40/ghost/cdd0-sum.json stage40/ghost/cdd0-open-qminus.json
```
