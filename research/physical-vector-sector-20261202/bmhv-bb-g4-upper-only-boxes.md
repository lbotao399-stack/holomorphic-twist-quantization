# Six upper-source-only box coefficients in the rank-three probe

This diagnostic concerns the fixed physical momenta
$e_1,e_2,e_3,(1,2,3,0)$ in surviving gluino/vector/vector/vector
order, with external colors $(1,1,2,2)$. It is a test of the
ordinary upper one-loop source, not of the complete Ward sum.

## Selecting the six coefficients

Enumerating all 24 orders of the four exterior slots yields five
cumulative shifts for each order. Four-route pinches obtained by
deleting an endpoint have ten distinct distance keys and no
squared distance 29. Interior pinches have 18 distance keys,
each containing squared distance 29 from the full source transfer.
Every proper subset of the exterior momenta has squared norm at most
26. At this geometry the unordered ratios formed from the three
opposite-edge products are also distinct across the 28 keys. This
excludes pairwise cross-ratio coincidences; no assertion of functional
linear independence for arbitrary scalar boxes is needed for the
following test in the chosen reduction basis.

For clarity, number the exterior slots 0 through 3. Each interior
pinch merges two neighboring exterior momenta, with a uniquely
determined merged pair for each distance key and exactly three keys
per pair. A lower one-loop source contribution can reach such a
key only when one classical quadratic sewing merges that pair.
Two-slot loops, including repeated shift routes, do not reach
four distinct propagators. A bulk sewing leaves an exterior spectator
on the source and cannot supply this full-transfer distance. The
two pairs $(0,1)$ and $(2,3)$ have identical adjoint colors within
the pair, so their single-commutator classical sewings vanish.
Their six box coefficients therefore furnish an upper-source-only
test. This color simplification does not apply on arbitrary color
probes.

## Maximal cut and reference values

The fast replay first reduces any five-route numerator to affine
pinches using the full inverse denominators. For four distinct
routes the three differences fix the in-plane loop components at
the simultaneous cut. The squared fourth component is then
fixed by the first inverse denominator. Averaging the two signs of
the fourth component keeps precisely its even powers. On this probe
there are no doubled lines in the remaining upper vector and
gluino-antifield pieces. The original transverse-antifield packet
does have doubled lines; its coefficients are read from the
independently computed finite reduction rather than from the
unit-line cut. As a separate regression, all six exact cut
coefficients of each of the three ordinary gluino-pair sewings
agree with its full tensor reduction.

The two previously integrated upper families already have nonzero
coefficients on all six keys. The exact signed-engine values
are listed in
[out/bb-g4-upper-only-box-targets.json](out/bb-g4-upper-only-box-targets.json).
They are reference targets for the missing upper contributions, not
input to the direct Wick calculations.

    OPENBLAS_NUM_THREADS=1 python check-bb-g4-upper-only-boxes.py --targets

## Observed cancellation, including the other twelve classes

The two missing nonzero upper terms on this probe are the ordinary
pure-vector source graphs and the linear sewing of the plus gluino
antifield. The minus antifield sewing factor is identically zero
for the chosen gluino momentum and component. The upper
matrix-chain replay explicitly sums the cubic gauge, quartic gauge,
and plus-antifield vertices. A two-quartic vector ring has only
three distinct routes and is absent from this four-route test.
All 5,818 pure-vector and 2,594 plus-antifield numerator
coefficients on the full-transfer four- or five-route rings
agree exactly with the independent Wick enumerator. In particular
the cancellations do not require a fitted sign for either family.
Adding the two newly calculated upper terms cancels **all six**
same-color-excluded box coefficients exactly. See
[out/bb-g4-upper-only-box-chains.json](out/bb-g4-upper-only-box-chains.json).

For the twelve other full-transfer keys, evaluate the lower source
by the unique merged pair. For a gluino and a vector, insert the
nonlinear gluino-antifield Euler variation. For two vectors, include
both the nonlinear rigid curvature substitution on the gluino
and the vector-antifield Euler variation. Their adjoint structure
constants are evaluated with the actual exterior colors before
contracting the three-field ordinary source. The lower replay uses
the direct Wick numerator and the four-route maximal cut, including
its differentiated version for the doubled shift line. It does not
use the negative of the upper coefficient as the value of a sewing.

All twelve independently evaluated lower-source coefficients are
the exact negatives of the corresponding upper coefficients.
Thus **all 18 full-transfer scalar box coefficients cancel** at
this probe. The values and the zero residuals are stored in
[out/bb-g4-upper-full-transfer-targets.json](out/bb-g4-upper-full-transfer-targets.json)
and [out/bb-g4-full-transfer-lower-sewings.json](out/bb-g4-full-transfer-lower-sewings.json).
This result does not include the endpoint boxes, triangles,
bubble logarithms, local rational terms, pole and counterterm
assembly, or other physical BV components. It is not the complete
one-loop differential.

    export OPENBLAS_NUM_THREADS=1
    for family in vector source-minus bulk-plus bulk-minus; do
      python check-bb-g4-ordinary-remaining-upper.py --family "$family" --stage raw --interior
    done
    python check-bb-g4-upper-linear-source-chain.py --calibrate
    python compare-bb-g4-linear-source-chain.py
    python check-bb-g4-upper-only-boxes.py --chains
    python check-bb-g4-upper-only-boxes.py --chains --all-interior
    python check-bb-g4-full-transfer-lower-sewings.py

## Endpoint target ledger (not a bulk calculation)

The complete barred upper Wick numerators, including the exterior
spectators at a nonlinear source, fix all ten endpoint box targets.
At this probe each endpoint distance key identifies a unique
spectator. The three keys whose spectator would be the barred
gluino vanish in the upper sum; that spectator is not a field of
the tree source used in the ordinary bulk bracket. Among the seven
vector-spectator keys, five upper coefficients are nonzero and two
vanish. No lower-source graph can add an endpoint box: a lower loop
has at most three effective exterior slots, and reaching four
distinct denominators uses all three without a source spectator,
giving the full-transfer classes already checked above.

The required bulk coefficients and the spectator assignments are
recorded in
[out/bb-g4-upper-endpoint-targets.json](out/bb-g4-upper-endpoint-targets.json).
Those entries are predictions for the independent bulk replay,
not computed bulk amplitudes. The full pure-vector Wick pass uses
124,416 non-pentagon Wick attachments and 16 ordered primitive
vector chains; the plus-antifield pass uses 34,560 Wick attachments.
The matrix-chain reduction is used only for the no-spectator tests,
not as a shortcut for this complete endpoint ledger.

    OPENBLAS_NUM_THREADS=1 python check-bb-g4-ordinary-remaining-upper.py --family vector --stage raw
    OPENBLAS_NUM_THREADS=1 python check-bb-g4-ordinary-remaining-upper.py --family bulk-plus --stage raw
    OPENBLAS_NUM_THREADS=1 python check-bb-g4-upper-only-boxes.py --endpoints
