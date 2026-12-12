# Complete upper mixed numerator census and a second direct finite audit

At the fixed open-color SU(2) projection used for the
[ordinary vector incoming result](open-derivative-g5-ordinary-vector-complete.md),
the upper **linear** vector-antifield and shifted-antighost Wick scan
is complete. The surviving gluino is physical. All terms are for the
relative two-\(b\) operator, with the signed curvature-source
normalization used in earlier notes; multiply by \(-1/4\) for the
literal source. Six distinct denominators occur in each nonzero
upper route, with one denominator squared at the mixing insertion.

The scan consists of 22,080 typed jobs after the transverse
shifted-antighost placement is excluded. Jobs with no admissible
field matching are counted as typed zeros. The degree check
covers hatted numerators that do not require a direct Wick sum.
There are 226 nonzero ordered barred word records.
The [integer census](open-derivative-g5-mixed-upper-complete-numerators-receipt.json)
checks the numerator reflection and the doubled-line soft zero on all
448 nonzero ordered routes, with a common denominator of eight.
There are 64 grouped routes in each of the seven nonzero placements.
The 32 distinct nonzero shift sets all admit a nonzero constant affine
relation. None requires cancelling one power of the duplicated line
except by the explicit denominator pinch. This closes the numerator
scan, **not** the sum of the integrated mixed amplitudes.

    python check-open-derivative-g5-mixed-upper-integer.py out/mixed.json out/integer-census.json

A second independently integrated sample uses the first
shifted-antighost replacement. It has 416 numerator monomials
and the shifts
\[
(0,0,0,0),\ (1,0,2,0),\ (1,1,2,2),\ (2,0,3,2),\
(2,1,3,3),\ (3,2,1,4),
\]
with power two on the second denominator. The signed barred finite
value is about \(-0.0084202332-0.0074354036i\) in units of \(g^5/(4\pi)^2\).
Direct Schwinger simplex integration of the original doubled
denominator agrees with separate quadrature of the 15 boxes and
20 triangles at absolute deviation below \(3.85\times10^{-10}\)
(direct order 15, master order 32).
The [self-contained exact input](open-derivative-g5-antighost-upper-finite-sample.json)
gives the entire polynomial and reduced expression.
The [numerical replay](open-derivative-g5-antighost-upper-finite-numerical-receipt.json)
is just this one route. The
[earlier independently checked vector-antifield sample](open-derivative-g5-mixed-upper-direct-parameter.md)
uses a different doubled shift and numerator, and both samples have
nonzero finite amplitudes despite their vanishing local contributions.

No complete mixed finite sum or locality conclusion for the Ward identity
is claimed at this stage.

## Exact sparse Laurent replay

The optional sparse accumulator stores Gaussian-rational coefficients
separately from constant, logarithm, and scalar-master symbols. The
same affine pinches and the same dimensional scalar recurrences are
used. It gives exactly the same pole and finite expression as the
earlier reduction for both independently integrated samples (11
pinch pieces and 35 scalar masters each). See the
[exact comparison receipt](open-derivative-g5-mixed-upper-sparse-laurent-receipt.json).

    python check-open-derivative-g5-mixed-sparse-laurent.py out/controls.json open-derivative-g5-mixed-upper-finite-sample.json open-derivative-g5-antighost-upper-finite-sample.json
