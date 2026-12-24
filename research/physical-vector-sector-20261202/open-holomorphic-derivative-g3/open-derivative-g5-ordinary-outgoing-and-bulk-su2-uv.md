# The open-color ordinary outgoing and bulk ultraviolet packets

This is the physical Majorana BMHV calculation for the relative
insertion `(∇_{+dot1}b)_A b_B − b_A(∇_{+dot1}b)_B`, with
`b_A = −(bar f_{++,A} + 2 i lambda_A^{‡−})/4`. It retains both input
colors and the colors of the exterior gaugino and four vectors. Momenta
and polarizations are the same fixed nonexceptional values as in the
fixed-color closure; this is not a general kinematic tensor. At fixed
kinematics, the invariant SU(2) color tensor of this antisymmetric
insertion has 15 independent coordinates.

## Direct outgoing replay

All 83 species-allowed ordered words were evaluated before the Ward
subtraction: 33 rigid and 50 gauge/ghost words, including 20 original
six-line gauge/ghost words. The calculation independently retains the
barred pole and the local explicit hatted finite part. Each word and
each of these two coefficients agrees at the historical color with the
previous independent scalar archive (166 exact comparisons). Across
37 directly computed pairs of reversed ordinary words, all 1,110
complex coordinates agree; reversal was not used to fill any word.
The exact 15-coefficient invariant expansions are recorded in
`g5-outgoing-su2-uv-invariants.json`.

## Direct bulk replay

The upper bulk UV terms are absent by the independent degree proof,
not by comparison with a projected twisted amplitude. The two-leg
Euler and rigid kernels and three-leg Euler kernel were computed with
the appropriate tree vertex and then summed. All 14 packet entries in
the historical probe agree exactly, including structural zeros. At
the nonhistorical color `(2,3,1,1,1,2,2)`, the six-route Euler triangle
packet and two-route rigid bubble packet also agree with
denominator-first integration before summing each packet.

The table gives literal coefficients in `g^5/(4 pi)^2` at the
historical color `(1,2,1,2,3,1,2)`. The sign for moving the outgoing
terms across the Ward comparison is not included in the two outgoing
rows.

| Amplitude | Coefficient of (1/\epsilon) | Local explicit hatted finite |
| --- | ---: | ---: |
| Rigid outgoing | `1/8 + 3i/16` | `−17/48 − 13i/32` |
| Gauge/ghost outgoing | `−41/48 − 37i/32` | `23/64 + 179i/384` |
| Bulk | `3 + 3i` | `−7/2 − 3i` |

At the second color above, the entire literal bulk packet is
`(−2,5)` for pole and explicit hatted finite respectively; the two
independent integration controls are individual sewn packets, not this
sum. No barred finite Ward matching at all colors is asserted. The
ordinary incoming amplitudes at open color must still be evaluated
directly; they are not filled in by imposing the desired Ward
cancellation.
