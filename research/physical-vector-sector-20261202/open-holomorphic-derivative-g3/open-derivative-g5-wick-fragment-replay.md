# Restartable Wick-word replay at order five

The high-valence ordinary linear gaugino-antifield words can be split
by the actual monomial in the relative insertion that is attached to
the cycle. The replay writes each completed monomial separately. It
merges the numerator coefficients in exact Gaussian rational
arithmetic, preserving the barred terms, powers of hatted momentum,
hatted dimension factors, route and original Wick multiplicities.
A whole-word journal entry is produced only once all its monomials
have finished.

The optional prefix traversal generates oriented Wick cycles by
extending only compatible propagator paths. It checks the physical
exterior field species at each step instead of first forming the
Cartesian product of all vertex terms. It neither identifies different
cuts nor drops evanescent terms.

The complete old and split/prefix replays agree on these controls:

| Control | Wick sites or typed words | Nonzero routed rows |
|---|---:|---:|
| Quintic incoming rigid-plus connection, short word | 1,728 sites | 4 |
| Quintic incoming rigid-plus connection, five-denominator word | 17,760 sites | 10 |
| Cubic ordinary rigid outgoing | 7 words | 14 |
| Cubic ordinary gauge outgoing | 8 words | 12 |

The two outgoing controls reproduce the archived rational numerators
and local pole checks word by word. The controls do not use a marked
differential as input. The six-denominator quintic amplitudes are
not thereby established; the replay only records directly computed
fragments.

For especially long words the optional \`--parts 4\` divides the
external vector permutations according to the exterior label
assigned to the first available vector position. These partition
classes are disjoint and exhaust the permutations; a monomial is
emitted only once its four partitions have finished. Its exact
coefficients are unchanged, including compared with archives
already journaled without this option. A two-monomial quintic
control reproduced the four routed rows and all 1,728 sites from
eight separately computed partition receipts.
