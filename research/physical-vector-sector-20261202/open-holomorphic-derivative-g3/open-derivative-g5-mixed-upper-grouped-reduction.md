# Grouped Laurent reduction of the upper mixed BMHV incoming sector

This is the fixed open-color SU(2) projection of the
[linear vector-antifield and shifted-antighost inputs](open-derivative-g5-mixed-upper-complete-numerators.md).
It is not the full Ward identity. The six distinct shifts appear in a
seven-factor product because the valence-two mixing duplicates one
factor.

## Grouping before integration

Start from the dyadic-integer numerator export, preserve the two
replacement channels, and identify the same denominator **multiset**
under a translation or a reversal of the loop momentum. Transform the
numerator by the corresponding change of variable. Combining exterior
placements gives 120 channel-resolved nonzero products before pinching.
For each six-shift product the exact coefficients satisfy
\[
\sum_i c_i=0,\qquad \sum_i c_i r_i=0,\qquad
\sum_i c_i |r_i|^2=1 .
\]
Here \(r_i\) are the six distinct Euclidean shifts and \(c_i\) are
the coefficients of the corresponding complete inverse propagators.
The identity pinches one factor at a time, including at the doubled
denominator where it removes only one power. For the independently
integrated antighost and vector-antifield samples, respectively, an
independent integer check gives
\[
(3,1,-8,-5,10,-1)/40,\qquad (9,-13,8,-5,-2,3)/58 .
\]
Their doubled shifts are the second and fifth in the sorted lists
in the respective certificates.

Combining again after the pinch produces 700 channel-resolved
products and 368 shared scalar geometries. The two channels share
332 of the geometries. The canonical grouping is performed in exact
integers with a separately tracked denominator, before tensor
integration. The combined integer export is small enough for a local
replay but is not needed in the repository.

## Independent checks

The shifted-antighost sample independently reproduces its entire
Laurent expression after the new grouping and variable changes,
including all 11 pinch pieces ([exact comparison](open-derivative-g5-mixed-upper-grouped-direct-control.json)). In the full packet, 532 pinched
products still have a doubled line. Its soft zero was verified on
all 532, and all 700 grouped UV poles were calculated independently
from the numerator Taylor expansion. The individual pinch poles
need not vanish. Their exact sums vanish separately in each of the
two channels, consistent with the convergence proof before pinching.
The grouped input digest and the 700 coefficients are in the
[UV receipt](open-derivative-g5-mixed-upper-grouped-uv-receipt.json).
These checks do not require any Ward cancellation against a different
diagram family.

## Replay

From the pinned replay directory:

    python check-open-derivative-g5-mixed-upper-integer.py out/mixed.json out/integer-census.json --polynomials out/integer-polynomials.json
    python group-open-derivative-g5-mixed-upper-integer.py out/integer-polynomials.json out/grouped-pinches.json
    python integrate-open-derivative-g5-mixed-upper-grouped.py out/grouped-pinches.json out/grouped-masters.json out/grouped-masters.jsonl
    python check-open-derivative-g5-mixed-grouped-uv.py out/grouped-pinches.json out/grouped-uv.json --journal out/grouped-masters.jsonl
    python audit-open-derivative-g5-mixed-upper-grouped-journal.py out/grouped-pinches.json out/grouped-uv.json out/grouped-masters.jsonl out/grouped-audit.json

The grouped run can be resumed from its journal. A partial journal
must not be interpreted as the mixed finite sum.
