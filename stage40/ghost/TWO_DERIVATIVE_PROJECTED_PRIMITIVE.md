# A finite primitive for all SU(2) projected g^3 and g^4 bare coefficients

Use the insertion
`c^U partial_{+ dot+}^2 (f_{++B} + 2 i lambda_B^{ddagger -})`.
Apply the projected classical variation
`Q_- V_{+ dot a} = -2 bar(lambda)_{dot a}`,
`Q_- bar(lambda) = 0`, commuting it with retained ordinary
derivatives. This test concerns the complete fixed-direction
SU(2) exterior polynomials of the [g^3](TWO_DERIVATIVE_G3.md)
and [g^4](TWO_DERIVATIVE_BARE.md) bare mixed rows,
not just the selected projection in the [finite-shift example](TWO_DERIVATIVE_FINITE_SHIFT.md).

The two tables are converted to local polynomial coefficients by
ordering the two antigluino modes and dividing by the factorial
of the number of vector legs. A mode retains its color, its
dotted component, and its two derivative degrees. A Fourier
component is converted to a derivative by dividing by `i`.
Expanding the variation includes the exterior-algebra sign
for inserting the new antigluino. At `g^3) there are 231
nonzero local monomial coefficients, and at `g^4` there
are 162. Their variations vanish separately, before using
an equation of motion or trading a derivative for a nonlinear
term. The `g^2` local row is also closed under this diagnostic,
trivially, since it has no vector field.

On a monomial with only these
retained exterior fields, let the total number of field factors
be fixed. Replace each odd factor in turn by its corresponding
vector jet, keeping the sign from the preceding odd factors,
and divide by twice the total number of fields. The
anticommutator of this replacement with `Q_-` is minus the
identity: same-slot contributions give minus the field count
before division by it, and different-slot terms cancel in pairs.
This positive-sign version of the replacement thus gives a
finite seed whose variation is **minus** the bare coefficient.
The [exact replay](cdd0-bare-qminus.json) constructs 276 and 180
nonzero seed entries at `g^3` and `g^4` and verifies the
variation coefficient by coefficient. It leaves the `g^2`
row and all lower relative derivative degrees untouched.

As with the earlier example, this is a projected pair-scheme
change. It does not pick the original BMHV finite source
prescription, claim an off-shell BV lift, or replace any
diagram calculation. It does show that the complete
SU(2) projected higher-power bare mixed row at fixed dotted
direction is in the image of the classical variation, rather
than demonstrating that only one polynomial coefficient
can be shifted. Other gauge algebras and the full
covariant-derivative completion are not included in this test.

```sh
OPENBLAS_NUM_THREADS=1 python stage40/ghost/check_two_derivative_bare_qminus.py \
  stage40/ghost/cdd0-g3-su2.json stage40/ghost/cdd0-su2.json stage40/ghost/cdd0-bare-qminus.json
```
Pass `--include-seed` to include the explicit canonical seed rows.
