# Independent review of the three-gaugino terminal-rank census

I reviewed the original-path classification, the actual barred-matrix
support checks, the complete rank-four numerator replay and the compressed
packet in `high_rank_gaugino_census.py`. I also independently regenerated
the 23,040 original propagator branches using the original hatted-chain
representation, without using the census program's category totals.

The independently recovered disjoint counts are:

| Exact class | Branches |
| --- | ---: |
| Even original constant-pair word | 11,712 |
| Odd closed hatted trace | 192 |
| Odd total hatted Gaussian degree | 5,568 |
| Remaining rank-one open word | 5,148 |
| Surviving rank-three capacity | 420 |
| **Total** | **23,040** |

The 432 branches summed in `high_rank_gaugino.py` contain all 420 survivors.
The twelve additional branches all have the nonempty word pattern
`(2,3,3)` with an even constant-to-constant path. They are original barred
chirality zeros. This is harmless overinclusion in the explicit moment
calculation; no surviving branch is omitted.

## Rank-four and scalar terms

I independently found the same 48 `(4,4)` branches. Their zero follows
from the original four-dimensional matrix support on a path between two
constant endpoints. The propagator count is one greater than the number
of internal interaction matrices. Combining the original chirality
support of these matrices therefore gives incompatible endpoint support
when the hatted word has even length.

The program checks the actual propagator matrices and all original local
vertex supports for all eight source dotted assignments. Its separate
full numerator replay contains exactly 384 cases: all 48 branches at all
eight assignments, with eight independent barred momentum variables and
all 16 original output entries. Every recorded numerator polynomial is
identically zero. I checked the complete replay coverage and stored
zeros. The rank-four state tensor itself remains explicitly nonzero in
the negative control.

A scalar-state contribution would require an even terminal word on
every open path. The compulsory constant-pair path would then have the
same original barred chirality obstruction. Thus it does not leave an
uncalculated scalar-state complement to the rank-three sum.

## Why the zeros survive strict pole preparation

The rank-four zero is a local barred-matrix support identity independent
of epsilon and of all loop and external momenta. Extracting a pole from
an open subgraph preserves that support; the original cograph cannot
change the endpoint chirality mismatch. This reasoning does not replace
an evanescent open tensor by a terminal trace and does not move a
dimension factor through the pole selector.

The other discarded classes also remain zero after strict preparation:
an odd closed Clifford trace remains odd after metric contractions;
Gaussian integration removes hatted loop momenta in pairs, so an odd
total degree cannot become an even cograph degree; and a length-one
open word has the exact antisymmetric commuting-state pairing. The
original hatted metric network has no free external hatted momentum,
and denominator Taylor factors add hatted momentum nodes in pairs.

The sole surviving formal state coefficient is therefore contained in
the separately computed 432-branch packet. Its raw and strict forest
moment sums vanish for all eight dotted assignments. This combined
conclusion concerns the original leading-`g^3`, mass-independent,
quadratic local term. It does not infer finite symmetry-restoring
source/partner matching or the complete physical `Q_2`.

The deterministic complete census audit inspected here has uncompressed
SHA256
`ca620044a28f0915eab48a4f1a5de26910882f37fce9b2586779db7ed6df9d5b`.
This is an internal independent computational review, not external peer
review.
