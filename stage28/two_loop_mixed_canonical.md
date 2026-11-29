# Exact source-factor transport for the mixed two-loop channel

The source is the original ordered product
\(f^A f^B\bar\lambda^E_{\dot a}\). The two original external fields
are ordered as \(\Lambda^C(p)\Lambda^D(v)\). Both input dotted indices
are calculated independently.

The source is odd. With the source inserted first, the double insertion
of the odd action breaking therefore carries a minus sign. Its two
evanescent-source terms are

\[
 E_{f^A}\,f^B\bar\lambda^E_{\dot a}
 +f^A E_{f^B}\,\bar\lambda^E_{\dot a}.
\]

The source construction includes the nonlinear terms of each original
field strength and of each evanescent field-strength variation. The
pool contains the original gaugino-vector, three-vector, ghost-vector,
and four-vector action vertices.

The ordinary-vertex equivalence is the same exact dummy-variable
relabelling proved in
[two_loop_exact_canonical_review.md](two_loop_exact_canonical_review.md):
permutations of identical even action vertices and exchange of the two
Majorana slots of a gaugino-vector vertex, with the complete barred and
hatted Clifford signs. The source and pinned action-breaking vertices
are fixed. An independent generator-closure computation checks every
orbit minimum and every original contraction multiplicity for this
mixed channel.

The additional source symmetry exchanges only the two field-strength
blocks. Both are even in the ordinary source. In an evanescent-source
term an odd \(E_f\) crosses only the other even \(f\). The fixed barred
gaugino block is never moved. There is therefore no additional
Grassmann sign. The original full source tensor, field species,
hatted-derivative labels, and ordered Clifford words are checked
directly under this block exchange.

The exchange relabels the free colours \(A\leftrightarrow B\), while
\(C,D,E\) remain fixed. Canonicalization of the literal antisymmetric
structure constants records its sign and renames only summed indices.
No Jacobi, trace, representation-rank, or external-colour relation is
used. Every transported full original tensor is multiplied by the exact
ratio of its original Wick multiplicity to that of the representative.

For each source dotted index, the exact counts are

| Family | Original contractions | Surviving source orbits |
| --- | ---: | ---: |
| Evanescent source | 7,752 | 256 |
| Negative source-first action breaking | 2,016 | 180 |

There are 1,616 ordinary-action representatives. Of these, 384 have an
explicit hatted derivative on a physical external leg and 360 contain
an original massless polynomial self-edge. Every remaining source
orbit has exactly two members with equal Wick multiplicity. Evaluating
436 representatives per dotted index therefore retains all 9,768
original contractions per dotted index.

The bound on each proper inner Taylor expansion is checked directly
from the routed numerator momenta and propagator count. The maximum
degree is four, attained four times per dotted index. The exact
denominator helper consequently includes every required binomial term,
including its outer hatted momentum.

The source symmetry and local spinor-tensor certificate has 6,721 exact
checks. Its local chirality identities do not assume that all odd open
hatted words vanish. The separate
[full hatted-spinor certificate](two_loop_mixed_hat_certificate.md)
supplies the necessary leading-order justification for terminal
constant-spinor contraction.

```bash
python stage28/two_loop_mixed_canonical.py --check
```
