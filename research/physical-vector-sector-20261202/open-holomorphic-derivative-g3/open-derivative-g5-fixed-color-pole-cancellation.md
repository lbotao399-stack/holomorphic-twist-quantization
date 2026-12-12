# The fixed-color order-five bare Ward pole cancels

Take the original SU(2) field projection of the two-`b) relative
holomorphic covariant derivative, with input colors `(1,2)` and
exterior colors `(1,2,3,1,2)` in gluino-first order. The entries below
are the literal coefficients multiplying
`g^5 / ((4 pi)^2 epsilon)`. Outgoing terms are displayed before the
minus sign in the Ward combination.

| Contribution | Pole coefficient |
| --- | --- |
| Incoming | -179/48 - 127i/32 |
| Bulk | 3 + 3i |
| Outgoing rigid | 1/8 + 3i/16 |
| Outgoing gauge and ghost | -41/48 - 37i/32 |

Thus incoming plus bulk minus both outgoing terms is **exactly zero**,
before adding any counterterms. The separately assembled strict
barred singular counterterm bracket is also zero in this projection.

The [exact pole certificate](g5-color-fixed-pole-certificate.json)
uses a new replay with every exterior color pinned. It covers the
30 live gauge words with three, four or five propagators directly.
The other 20 live words have six propagators and maximal numerator
degree seven, below the degree-eight logarithmic threshold. Their
local poles and explicit hatted finite terms vanish independently of
the external color assignment. No value was fitted to the Ward sum.

This result does not yet establish cancellation of the **finite**
scalar masters. Those need the gauge finite integrals of the
six-propagator words as well. The remaining finite Ward comparison
is separate from the cancellation of the bare pole.

As a lower-order regression, both outgoing packets for the
original four-field probe have been re-evaluated with all exterior
colors fixed. All 128 routed numerator records and both complete
Laurent packets [agree with the archived values](g4-color-fixed-archive-comparison.json).
This is consistent with the adjoint sign-flip selection rule: only
the originally intended value of the last exterior color is supported
for that particular four-field probe.
