# Exact finite Ward match at the fixed order-five probe

The probe is the literal relative holomorphic covariant derivative
of two BV-completed b letters in pure N=1 SU(2) SYM. The input colors
are (1,2); the exterior gluino and four vector colors are
(1,2,3,1,2), at the original fixed nonexceptional momenta and
polarizations. The calculation below uses the corrected outgoing
projection and the stated strict barred subtraction convention.

The corrected outgoing gauge and ghost packet contains all 50 live
vertex words and 276 grouped routes. Its own pole is
-41/48 - 37i/32 and its explicit hatted finite term is 23/64 +
179i/384, both before the outgoing minus sign in the assembled Ward
sum. At unit squared scale its full finite term is
1.04015717167278 - 2.36806171115882 i. The difference between the
two highest numerical orders is less than 2e-13. The corresponding
[exact outgoing master coefficients](g5-color-fixed-gauge-summary.json)
are used in the subsequent algebra, not this decimal approximation.

The [finite Ward certificate](g5-color-fixed-ordinary-complete-local-matching.json)
was formed by replacing each legacy outgoing packet exactly once
with its complete corrected counterpart. The other ordinary input
and bulk packets are unchanged and checked against their recorded
hashes. An [independent packet replay](g5-color-fixed-ordinary-residual-trace.json)
reassembles all 26 ordinary packets and reproduces the exact finite
expression. The bare pole and strict barred singular counterterm
bracket each vanish. Every scalar box, triangle, and prime-bubble
logarithm coefficient vanishes separately. In literal units of
g^5/(4 pi)^2 the surviving finite terms are:

| Part | Exact value |
| --- | --- |
| Barred rational | -127/120 - 685i/384 |
| Explicit hatted | -1233/320 - 1559i/384 |
| Total | -943/192 - 187i/32 |
| Ordinary minus separately computed primitive | 0 |

The primitive marked result was computed independently from 157
ordered terms; it was not an input to the ordinary graphical
calculation. The full gauge Wick journal also passes [affine
reflection](g5-color-fixed-gauge-word-reflection-full.json) across
25 word pairs, 138 route pairs and 28,507 polynomial terms,
including the repeated-denominator hatted checks.

This establishes the finite match in the selected fixed-color and
kinematic component. It does not establish the full color and
kinematic tensor, all BV output components, or all-orders-in-g
matching for arbitrary derivative words.
