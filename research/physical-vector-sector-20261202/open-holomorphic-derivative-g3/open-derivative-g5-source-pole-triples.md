# Signed subtraction slots at fixed order-five SU(2) kinematics

For the relative holomorphic covariant derivative of two BV-completed
b letters, keep the incoming source subtraction, action counterterm,
and minus the outgoing source subtraction separate. Use uniform
MS-bar with physically barred local pole tensors. The incoming
column is computed from its pure-vector, explicit minus-source and
rigid-minus exterior sewing pole banks; the remaining incoming
sectors have the independent UV zeros of the bare-pole calculation.
The action column uses the independently contracted local tree
vertices. The outgoing column uses the independently integrated
rigid and gauge/ghost banks. No unknown residue is obtained by
solving a Ward identity.

For example, in units of `g^5/[(4 pi)^2 epsilon]`:

| Color tuple | Incoming subtraction | Action | Minus outgoing subtraction |
| --- | ---: | ---: | ---: |
| (1,2; 1,2,3,1,2) | 179/48 + 127i/32 | -3 - 3i | -35/48 - 31i/32 |
| (2,3; 1,1,1,2,2) | 1/3 | 2 | -7/3 |

The [15-row receipt](g5-source-pole-triples.json) gives an exact zero
sum in every row. The minor in the first two columns for the rows
above is `203/24 + 143i/16`, so the column rank is exactly two.
Consequently, among changes obtained by multiplying each entire
pole slot by its own constant `1 + epsilon times a scalar`, only
equal scalars leave this full fixed-kinematics color tensor
unchanged. This is not a classification of general local finite
counterterms or of evanescent lifts with new tensor structures.

The particular finite bulk restoration in the pinned manuscript
depends only on the vector and gluino antifield, with the rigid
ghost as a coefficient. The specified two-b insertion and its
iterated holomorphic covariant derivatives depend on the same
variables and not on their BV conjugates. Their direct antibracket
is therefore identically zero at every color and derivative order:
every term contains a functional derivative with respect to a
variable absent from one factor. This does not discard separate
bridge graphs or finite source redefinitions, or determine the
barred finite loop amplitudes.

Replay: `python audit-open-derivative-g5-source-pole-triples.py out out/g5-source-pole-triples.json`.
