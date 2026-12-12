# Lower incoming pure-vector BMHV cycles at \(g^5\): local coefficients

This is the same fixed open SU(2) projection as the
[ordinary vector hexagons](open-derivative-g5-ordinary-vector-hexagon-finite.md).
The source is
\(-[(\nabla_{+\dot1}\widehat f)_A\widehat f_B-
\widehat f_A(\nabla_{+\dot1}\widehat f)_B]/4\), with
\(\widehat f_A=\bar f_{++,A}+2i\lambda_A^{\ddagger-}\).
The first physical dotted-gluino polarization is sewn with the
linear rigid variation of the exterior vector. No other BV sewing is
included.

We keep both source derivative placements, the gauge connection, and
every ordered cubic/quartic Yang–Mills word that gives overall \(g^5\)
and fewer than six denominators. There are 27 source/vertex words
including the two zero partial-derivative slots at source order three.
The two linear-curvature slots and five cubic interactions are
excluded from the table below, then added separately.

| Distinct denominators | Nonzero oriented word/route rows | Barred pole | Explicit-hat finite term |
| --- | ---: | ---: | ---: |
| 2 | 10 | \(-24\) | \(0\) |
| 3 | 176 | \(25\) | \(-4\) |
| 4 | 382 | \(-33/2\) | \(8/3\) |
| 5 | 224 | \(25/3\) | \(-37/24\) |
| Lower sum | 792 | \(-43/6\) | \(-23/8\) |

These coefficients are in signed curvature-source units \(g^5/(4\pi)^2\).
Adding the six-denominator topology gives the complete **linear
pure-vector incoming** pole \(-28/3\) and explicit-hat finite term
\(-293/120\). In the literal relative two-\(b\) normalization they
are \(7/3\) and \(293/480\). The ordinary finite parts of the lower
topologies are not tabulated here. Neither subtotal is a result for
the full \(s_1\).

## Direct contraction and controls

The local factorization groups labeled exterior slots at a fixed
vertex before summing over its internal choices. Each local action
or source tensor retains the two open propagator colors and Lorentz
indices, all permutations of its assigned exterior slots, and every
loop/exterior momentum term. The oriented cyclic contraction is the
matrix trace with the original Wick factor \(1/2\). Thus color
contraction, momentum substitution, and the numerator product
remain independent of scalar-integral reduction.

Both source ends are barred. A hatted segment must enter and leave
through the hatted loop vector, so the single formal internal hat
direction carries powers of the hatted loop norm without adding a
free hatted trace. In computing the raw coefficients used for
comparison to the old Wick runner, a hatted power \(2m\) carries
the coefficient \(2^{m-1}(m-1)!\) of \(d-4\) in the hatted spherical
moment. Only the first power of \(d-4=-2\epsilon\) affects the
finite result. For the local terms, Cartesian UV expansion and
the denominator-first simplex shift agree on every nonzero row.

The same factorized code reproduced all 145 barred/hatted numerator
routes and 125 nonzero local routes checked with the ungrouped Wick
driver at \(g^4\), and all 32 routed pure-vector hexagon numerators
and local terms at \(g^5\). At \(g^5\), 100 full lower routed
numerators and 91 nonzero local routes matched the independent
ungrouped runs used as controls. The additional selected routes in
the receipt include source-connection pentagons and boxes,
and a quartic-action pentagon. Both orientations of all
792 nonzero routed word numerators give the identical polynomial
after reversing and shifting the loop variable.

The calculation never uses a twisted amplitude. The labels and exact
local values for each source/vertex word, and the SHA-256 of the
full numerator packet, are in
[the compact receipt](open-derivative-g5-ordinary-vector-lower-local-receipt.json).

## Replay

The full ungrouped driver may take considerably longer than needed
for the selected controls. From the repository directory with the
pinned Wick engine:

    python replay-open-derivative-g5-ordinary-vector-lower.py 5 out/control.json --journal out/control.jsonl --workers 6
    python replay-open-derivative-g5-ordinary-vector-lower-local.py 5 out/local.json --journal out/local.jsonl --from-journal out/control.jsonl --complete
    python check-open-derivative-g5-ordinary-vector-lower-selected-wick.py out/local.json out/selected.json
    python check-open-derivative-g5-vector-factorization.py out/hexagons.json

The selected-route test uses the unmodified Wick evaluation for the
stated ordered partitions. The finite master reduction is journaled
separately.
