# Three-gaugino source: exhaustive chirality and rank-four audit

For the original order-`g^3` source
`barlambda^A barlambda^B barlambda^E` with two original gaugino
outputs, the only branches surviving the exact original chirality and
terminal-rank tests are contained in the independently calculated
[rank-three packet](high_rank_gaugino.md). Its zero sum therefore has
no uncomputed scalar-state or rank-four complement in this original
vertex family.

The statement concerns the mass-independent, total barred momentum
degree two local term and its strict open-tensor proper pole forests.
Finite symmetry-restoring insertions, lower source/partner matching,
chiral-matter corrections, and the physical `Q_2` remain separate.

## Complete disjoint census

For each of the eight source dotted assignments, the original action
breaking gives 11,520 Wick contractions, 1,440 canonical graphs and
23,040 propagator branches. The independent exhaustive classification is:

| Exact reason or retained class | Branches |
| --- | ---: |
| Even constant-to-constant word with forbidden original barred chirality | 11,712 |
| Odd closed hatted trace | 192 |
| Odd total hatted Gaussian degree | 5,568 |
| Rank-one or unmatched odd terminal capacity | 5,148 |
| Surviving rank-three capacity | 420 |
| **Total** | **23,040** |

The calculation in `high_rank_gaugino.py` conservatively evaluates
432 branches. Its exact branch set contains all 420 survivors and
twelve additional original chirality zeros. The independent census
verifies that set inclusion and the complete selected-branch identity,
rather than assuming equal counts. The additional even chain in the
word pattern `(2,3,3)` is retained in the integrated calculation.

## Why the scalar and rank-four sectors vanish

Every graph has three original open spinor paths and at least one path
between original constant endpoints. Such a path has one more
propagator than internal interaction matrix. The exact original barred
gamma matrices and their hatted gamma-five factors give incompatible
endpoint chirality when that constant-to-constant hatted word has even
length. This is a zero of the original barred matrix tensor before
Gaussian integration or evaluation of a hatted state bilinear.

The program verifies the actual propagator matrix support and every
original local vertex support at all eight source dotted assignments.
It checks the path counting relation independently against the full
original path representation. No field equation or external-spinor
choice enters.

All 48 branches with nonempty word lengths `(4,4)` have the forbidden
even constant-pair path. For every one of them and every source dotted
assignment, the original numerator is regenerated with eight independent
barred momentum variables and all 16 original output spinor entries:
**384 complete numerator replays, all identically zero**.

The original rank-four state invariant itself is kept as a nonzero
formal tensor in a separate negative control. Thus the result does not
impose a dimensional continuation that makes that invariant vanish.

The local chirality obstruction is independent of loop momenta and
dimension. Linear open-tensor pole extraction preserves the original
local matrix support, and its original cograph cannot repair the
forbidden endpoint assignment. These 48 branches consequently vanish
in the strictly prepared term as well. The remaining disjoint zero
classes are exact closed-trace, Gaussian parity, or terminal-rank
identities. The only remaining rank-three coefficients are precisely
the ones summed, with all three chains, in the separate calculation.

## Audit and reproduction

[The summary](high_rank_gaugino_census.json) records 134,866 exact
checks, the complete rank census, selected-branch counts, hashes and
byte sizes. [The complete compressed audit](high_rank_gaugino_census.json.gz)
preserves every rank-four original graph/path record and all 384
numerator replay records. Compression is deterministic.

```bash
python stage29/high_rank_gaugino_census.py --check
```

The command repeats the complete original census, actual matrix
support checks and all 384 numerator replays, then compares both the
full compressed audit and the summary exactly. This is an internal
computational review of the original rules, not external peer review.


The [independent census review](high_rank_gaugino_census_review.md)
regenerates the full branch classification and checks the twelve extra
zero branches, all rank-four metadata, and the strict-pole inference.
