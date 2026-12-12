# Last valence-five bulk spectator at the original relative-derivative probe

This note concerns the literal operator
`(∇_{+dot1} b)_1 b_2 − b_1 (∇_{+dot1} b)_2`,
with `b_A=−(bar f_{++,A}+2i λ_A^{‡−})/4` and unit rigid
coefficient. It uses the original fixed SU(2) exterior gluino and four
barred vectors. All numbers below are in units of `g^5/(4 pi)^2`
at unit subtraction scale.

| Valence-five packet, exterior vector slot 4 | UV pole | Explicit hat finite | Finite amplitude (numerical evaluation of exact reduction) |
|---|---:|---:|---:|
| Euler | 0 | 0 | +0.09983668514159977 + 0.1557218324330687i |
| Rigid | 0 | 0 | +0.7931920341761364 − 0.20814172662005476i |

The independent original Euler pentagon and rigid squared pentagon
differ from the reduced representation by at most `7.20e-14`
and `7.89e-15`, respectively, in the final quadratures.
The UV and explicit hat entries are exact zeros; quadrature is not
used to establish either of them. The receipt includes the unreordered
denominator multiplicities and basis coefficients.

With these two packets, all six valence-five endpoint packets are in
the projected ordinary Ward sum. The new partial finite evaluation is
`−9.318846166339203 − 9.782840455093776i`. Its pole
`−65/48 − (31/32)i` and explicit hat finite
`−1777/480 − 4i` are unchanged. These are **not** the renormalized
coefficient: canonical outgoing gauge terms with five or six
denominators have not been included yet. There are 110 box, 68 triangle,
and nine prime bubble-log coefficients still present; all have
kinematic support among those outgoing terms. This is a necessary
condition, not a numerator calculation. The independent primitive
marked contribution is not used to fill any of these coefficients.

The [spectator receipt](g5-bulk-upper-spectator-four-check.json),
[ordinary subtotal](g5-verified-partial-full-rigid-all-pairs-all-bulk-ward.json),
[remaining support](g5-residual-master-support-after-all-bulk.json) and
[pole ledger](g5-all-bulk-partial-physical-pole-ledger.json) pin the calculation.
The [matching checker](check-open-derivative-g5-local-ward-matching.py)
reports the exact remaining scalar coefficients. It only reports an
ordinary-minus-primitive local difference once both the full outgoing
gauge receipt and exact coefficient-by-coefficient locality are
available. It does not presume that a residual scalar basis is
independent. The scope remains the single fixed projection, not the
full off-shell BV differential.
