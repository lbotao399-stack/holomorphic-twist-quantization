# Barred finite part of the ordinary incoming vector pentagons

This completes the barred finite integration of the
[single ordinary incoming family](open-derivative-g4-ordinary-vector-pentagons.md)
at the same fixed SU(2) color and Lorentz probe. The signed
curvature-source answer contains 21 nonzero scalar box
masters and 24 nonzero scalar triangle masters. The exact
expression (including logarithms and the rational term) and
all scalar-master routes are in the
[finite receipt](out/open-relative-g4-ordinary-vector-finite-audit.json).
The coefficient of `log(mu²)` is the ordinary pole
`−3/2 + 5i/6`, in units `g⁴/(4 pi)²`. The explicit
evanescent term to add is separately `11/80 − 23i/240`
before the literal two-b factor of `−1/4`.

## Two checks of the box coefficients

The full tensor reduction uses four independent route differences
to express the barred loop components in terms of the five
denominators. It computes both lower masters and local terms.
The twelve oriented numerator polynomials obey exact loop
reversal, including the derivative and the open-color weight:
replace the loop variable by its negative minus the total
exterior momentum, and reverse the list of exterior attachments.
Reduction of six independent representatives reproduces the
ordinary UV pole on each route.

An independent maximal-cut calculation isolates each of the
five four-route pinches, before adding contributions with the
same box geometry. The constant term of the pentagon numerator
contributes through the scalar pentagon recurrence. The remaining
contribution to a given four-route box comes only from numerator
monomials in its omitted denominator alone: a monomial containing
two distinct denominators can leave at most three propagators.
To obtain the single-denominator polynomial, set the other
four denominators to zero in the affine expressions for the
barred loop components, then subtract the constant and divide
by the remaining denominator. On that box cut its denominator
is an affine function of one transverse loop component, whose
square is fixed by the on-cut norm. The exact even moments give
the box coefficient directly. For example, the coefficient
with canonical six distance entries `2,3,6,3,12,5`
is `−9869095/224 + 10266535i/336` in the signed source.
All 21 nonzero coefficients (including contributions from
both orientations) agree with the full tensor reduction.
The [direct-cut receipt](out/open-relative-g4-ordinary-vector-pentagon-direct-boxes.json)
separates the scalar-pentagon and one-denominator terms
on all 60 ordered cuts.

Neither this family nor any single scalar master is the
renormalized off-shell differential. The remaining incoming
families, outgoing and bulk terms and counterterms must still
be computed. The current fixed point has coinciding triangle
geometries for two distinct subsets of exterior channels;
equality after summing by scalar geometry alone does not
prove cancellation for general kinematics.

## Replay

```sh
export OPENBLAS_NUM_THREADS=1
python check-open-derivative-g4-ordinary-vector-pentagon-masters.py /tmp/pentagon-finite.json --journal /tmp/pentagon-finite.jsonl --workers 6
python check-open-derivative-g4-ordinary-vector-pentagon-cuts.py /tmp/pentagon-finite.json /tmp/pentagon-cuts.json
```
