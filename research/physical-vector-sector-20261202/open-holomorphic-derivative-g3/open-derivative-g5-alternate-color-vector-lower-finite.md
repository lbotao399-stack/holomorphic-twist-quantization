# Finite lower incoming pure-vector amplitude at the alternate SU(2) color

The insertion is
`(nabla_{+ dot 1} b)_A b_B - b_A (nabla_{+ dot 1} b)_B`,
where `b_A = -(bar f_{++,A} + 2 i lambda_A^{ddagger -})/4`.
Use the original nonexceptional off-shell kinematics and the colors
`(2,3; 1,1,1,2,2)` in source, exterior gluino, and four exterior
vector order. The exterior gluino enters this particular incoming
channel through the linear supersymmetry variation of the vector.

All 27 lower ordered words have been evaluated at this color,
not rescaled from the historical color. The grouped reduction
covers 546 routes with two to five internal lines. It verifies
852 exact raw orientation relations, 426 regular box-route
cut checks and all 54 independent word-level pole and
explicit hatted coefficients. With literal units of
`g^5/(4 pi)^2`, the pole coefficient is `-43/4`,
and the explicit hatted finite contribution is `-69/16`.
The scale logarithm carries the same coefficient as the pole.
At unit squared subtraction scale the total finite part is
`12.0024939249711 + 31.0863064159181 i` numerically. The
[exact scalar coefficients](g5-alternate-vector-lower-summary.json)
are retained, including the 139 box and 82 triangle coefficients
and the bubble logarithms; those coefficients, not the displayed
decimal, are used in Ward assembly.

The packed raw input and route-reduced output have SHA-256
`9fadf52d12cc3c5ccdb1f304f81a01b64cfabbbfc39412e775d0fbb9559e9df4`
and `5101ed9adb95aaae439b8c2d0ceb998a35f88b4248bfe25564f7cb1cb4f92aa7`.
The six-line incoming word is separate, as are the mixed,
nonlinear, bulk, and counterterm packets. Nothing is filled in
by a Ward cancellation or a marked result.

A [direct simplex replay](g5-alternate-vector-lower-direct.json)
of selected original box and pentagon numerators reproduces the
barred Laurent finite parts without scalar reduction: the two
absolute errors are `7.651e-13` and `1.350e-10`, respectively,
at order 24. Both selected routes have nonzero complex poles,
also reproduced to better than `2e-15`.
