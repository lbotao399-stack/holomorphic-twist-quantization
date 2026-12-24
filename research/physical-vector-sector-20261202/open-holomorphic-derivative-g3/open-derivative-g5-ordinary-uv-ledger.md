# Direct order-five outgoing gauge pole and ordinary UV ledger

> **Projection correction:** the old higher-valence outgoing code summed physical exterior colors. The resulting numbers in this note are superseded. See the [fixed-color audit](open-derivative-outgoing-exterior-color-correction.md).

This is the original fixed SU(2) component of the relative operator
`(∇_{+dot1} b)_1 b_2 − b_1 (∇_{+dot1} b)_2`,
with `b_A=−(bar f_{++,A}+2i λ_A^{‡−})/4`. The external projection
contains one dotted gluino and four barred vectors. Values are literal,
in units of `g^5/(4 pi)^2`; `epsilon=(4-d)/2`.

The high outgoing gauge census contains 20 five-denominator words and
20 six-denominator words (counting the evanescent two-point insertion
as a separate vertex, even where a denominator repeats). All 160
exterior partitions were evaluated with the direct angular numerator
engine. Of these, 84 also agree exactly with the separately integrated
local residues from the raw polynomial bank.

A separate species/slot enumeration bounds angular degree before
contracting any Lorentz tensor. Numerator derivatives on exterior
legs have degree zero; internal derivatives and each Majorana
propagator contribute at most one. For a product of `N` propagator
denominators in four dimensions the UV logarithm needs degree at
least `2N−4`; denominator shifts can only lower the radial degree.
All 20 six-denominator words have degree at most seven, and eight
five-denominator words have degree at most five. The other twelve
words have degree at most six and are evaluated rather than inferred
from a Ward relation. This bound does not set the finite barred
integrals to zero.

| Ordinary term, before the signs of the Ward bracket | Pole coefficient | Explicit hat finite |
|---|---:|---:|
| Incoming | −179/48 − 127i/32 | −167/480 − i |
| Bulk | 3 + 3i | −7/2 − 3i |
| Outgoing rigid | −1/8 | 5/48 |
| Outgoing gauge, five and six denominators only | −7/48 | 7/192 |
| Outgoing gauge, all denominators | 29/48 | −41/192 |

With signs incoming + bulk − outgoing rigid − outgoing gauge, the
ordinary projected UV pole and explicit hat finite are respectively
`−29/24 − 31i/32` and `−3589/960 − 4i`. Thus unlike the prior
order-four example, the **bare ordinary sum does not have zero
pole**. The uniform strictly barred MS-bar bracket adds the negative
incoming pole, the separately evaluated action pole `−3−3i`, and the
outgoing pole: it has coefficient `29/24 + 31i/32`. This removes
the ordinary UV pole in this prescription. It is not a finite
matching result. The remaining barred integration and the check of
the resulting finite Ward sum against the separately computed
primitive marked contribution are open.

The [direct angular receipt](g5-outgoing-gauge-uv-guarded.json),
[degree bound](g5-outgoing-gauge-uv-degree-bound.json), and
[separated pole ledger](g5-all-bulk-exact-gauge-uv-pole-ledger.json)
can be replayed with the corresponding Python files. No primitive
marked datum was used as an input to these UV or counterterm sums.
