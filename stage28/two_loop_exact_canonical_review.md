# Exact graph symmetries, massless zeros and source-colour transport

The leading original field-output calculation contains 26,544 labelled
Wick contractions: 25,968 from
\(E_{\mathfrak f\mathfrak f\mathfrak f}\) and 576 from
\(\Delta_0\otimes\mathfrak f\mathfrak f\mathfrak f\).
The following exact operations reduce the remaining integrations to
269 source representatives and 72 breaking-insertion representatives.
Every original contraction, multiplicity and free colour index is retained.

The executable
[two_loop_exact_canonical_review.py](two_loop_exact_canonical_review.py)
and its [certificate](two_loop_exact_canonical_review.json) contain
17,189 exact checks. They do not use previously saved amplitudes as input.
They do not calculate or identify the complete physical \(Q_2\).

## 1. Ordinary action vertices

At each gaugino-gauge vertex, exchanging its two Majorana integration
variables exchanges the first and third structure-constant arguments.
The colour sign and Grassmann sign are both \(-1\). Their product is \(1\).
The remaining complete spinor bilinear is symmetric:

\[
(C_d\gamma_M)^{\mathsf T}=C_d\gamma_M.
\]

The executable verifies this from the actual original tensors for both
branches. For a hatted gauge index, the four-dimensional factor
\(C\gamma_5\) is antisymmetric, while reversing the one-letter hatted
Clifford word gives a second minus sign. Retaining only the first factor
would give the wrong canonicalization.

Each ordinary action vertex is Grassmann even. Therefore identical
ordinary vertices can exchange their integration variables without
a sign. Their tensor-branch labels move with the vertices. The source,
the pinned breaking insertion and both physical external labels are
held fixed. Sorting graph edges changes only their enumeration; each
edge is an even propagator contraction.

The driver searches these relabellings directly. The independent review
instead constructs each orbit by breadth-first closure of adjacent
identical-vertex exchanges and the individual Majorana slot exchanges.
For **all 7,362 representatives**, it independently verifies the minimum
representative and the exact number of original Wick contractions in
the orbit:

| Ordinary orbit size | Number of representatives |
| ---: | ---: |
| 1 | 1,980 |
| 2 | 2,148 |
| 4 | 828 |
| 6 | 2,022 |
| 8 | 333 |
| 24 | 12 |
| 48 | 39 |

Thus the ordinary symmetry factors remain the original
\(1/\prod m!\), multiplied by the enumerated orbit size. No new
division by a graph automorphism factor is introduced.

## 2. Literal self-edges are massless polynomial tadpoles

A line whose two ends belong to the same local vertex carries an
independent loop momentum. Its momentum enters that vertex as \(k,-k\);
it does not enter any other denominator. All original vertices are
polynomials in their momenta. A fermion propagator adds a polynomial
slash numerator, and all its barred and hatted parts remain open.
After expanding the polynomial numerator, each term therefore contains
one of the massless integrals

\[
\int\frac{\mathrm d^{\,4-2\varepsilon}k}{(2\pi)^{4-2\varepsilon}}\,
\frac{k_{M_1}\cdots k_{M_r}}{k^2}=0,
\qquad r\geq0.
\]

This is a scaleless dimensional integral. This use of zero does not
remove an open hatted tensor before a subdivergence is subtracted.
There is only one propagator in this independent loop; with a
nonnegative polynomial numerator, every nonzero ultraviolet pole
obtained by inserting an auxiliary mass carries a positive power of
that mass. It is not a massless physical counterterm.

The same zero holds for the complete proper-forest preparation.
A proper one-loop one-particle-irreducible subgraph containing the
self-edge is the tadpole itself: adjoining any other vertex without
creating a second loop introduces a bridge. A different proper
one-loop subgraph leaves the self-edge in its contracted graph.
Its counterterm is local and polynomial, including a finite
evanescent source counterterm, so the remaining integral again has
the displayed one-propagator form.

Consequently the entire original massless prepared graph is zero.
An auxiliary-mass implementation must reproduce this zero after
its auxiliary counterterms. The analytic prepass may set the complete
graph to zero before that rearrangement; it must not claim that
each massive bare and counterterm term vanishes separately.

There are **1,335** such representatives, containing **1,788**
original Wick contractions. Their complete record is retained in
the helper's zero list.

## 3. An explicit external hatted derivative

The original linear evanescent source contains
\(C_d\hat{\slashed\partial}\Lambda\).
If this particular fermion slot is assigned the physical external
gaugino, its derivative equals the external hatted momentum, which is
exactly zero. This is an external-momentum factor, not a factor
\(4-2\varepsilon-4\), so multiplying poles cannot turn it into a
finite contribution.

After excluding the self-edge graphs already counted, this removes
**4,341** further representatives, containing **16,272** original
Wick contractions. The test is applied to the explicit
original \(\hat{\partial}\) slot; it does not infer zero merely
from the presence of a hatted Clifford letter.

## 4. Permuting the three source factors with free indices retained

The source is the sum of the three placements of
\(E_{\mathfrak f}\) in
\(\mathfrak f^A\mathfrak f^B\mathfrak f^E\).
There is one odd factor and two even factors, so permuting the
three whole factors introduces no Grassmann sign. Each factor
retains its internal field-slot order. Its original linear or
nonlinear term, momentum derivative and hatted word move with it.

All 24 original source terms and all six permutations are compared
directly. The checks compare the exact tensor after its field and
momentum axes are permuted, every field species and barred/hatted
flag, the original colour expressions and the full open
Clifford-word endpoints. No assertion is inferred from an evaluated
momentum fixture.

Crucially, moving factor \(i\) to position \(j\) also transports its
free source colour from the corresponding member of \((A,B,E)\)
to the corresponding member at position \(j\). The external
gaugino colour \(C\), the external vector colour \(D\), and all
spinor and vector output entries remain fixed.
Each structure constant is then returned to the existing literal
index-order convention, including its exact antisymmetry sign.
Dummy indices are renamed by exhaustive comparison.
No Jacobi relation, trace relation, large-rank limit, equation of
motion or external-index identification is used.

The surviving **1,614** source representatives form exactly
**269 orbits of size six**. Each member has the same original
Wick multiplicity as its representative; the helper nevertheless
exposes that multiplicity separately and supports its exact ratio.
Every member occurs once. Permutations in a stabilizer are never
counted as additional contractions.

Source permutation maps the bare graph, all its proper subgraphs
and their local subtraction tensors together. It therefore
commutes with the original forest prescription, including the
finite internal-dimension subtraction. A reused auxiliary-mass
calculation transports the representative's entire regulated
prescription. If a separate member is independently rerouted
and given a different infrared rearrangement, the comparison is
of its complete prepared sum; separately routed bare and
counterterm pieces need not coincide.

The functions exported for the remainder runner are:

- `zero_reason(data, key)`: a proved graph-level zero or `None`.
- `source_orbit_groups(data, tasks)`: groups, zero records and
  the unchanged breaking-insertion jobs.
- `transport_colour(colour, permutation)`: exact free-index
  relabelling and literal structure-constant sign.
- `transport_result(result, permutation, weight)`: transport of
  every complete tensor, Laurent order and scalar/logarithm
  coefficient with an exact rational weight.

## 5. Independent bound on the inner Taylor expansion

For each proper one-loop subtraction routing, the review counts
one inner momentum for each original momentum factor whose
substituted inner coefficient is nonzero. It counts the hatted
derivative factors as well as barred derivatives. Each internal
fermion propagator with a nonzero inner coefficient contributes
one additional possible numerator momentum.

If this count is \(r\) and there are \(I\) inner propagators,
the upper bound on the superficial degree is

\[
4+r-2I.
\]

This is a bound before any tensor zero, parity cancellation,
projection or equation of motion. The review enumerates all
14,724 proper subtraction routings of the complete set:

| Inner degree bound | Number of proper routings |
| ---: | ---: |
| \(-2\) | 72 |
| \(-1\) | 708 |
| \(0\) | 3,170 |
| \(1\) | 5,926 |
| \(2\) | 4,401 |
| \(3\) | 432 |
| \(4\) | 15 |

Thus binomial expansion through order four is sufficient for
every inner ultraviolet subtraction. A binomial term of order
greater than four has external inner-subgraph degree greater
than four because every factor of the denominator shift has
at least one such degree. The hatted cross and square terms
remain present through the required order, using
[two_loop_exact_denominator.py](two_loop_exact_denominator.py).

The overall physical external Taylor degree is four for this
specified leading source channel. The bound does not authorize
degree-four truncation in other source channels or at higher
coupling order.

## Reproduction and scope

```bash
python stage28/two_loop_exact_canonical_review.py --check
```

This certificate supplies safe exact reuse and exact zero records.
It does not replace the integrations of the 269 surviving source
orbits or the 72 breaking-insertion representatives. It also does
not resolve the separate full-source and contact matching needed
to identify a completed graph sum with the physical \(Q_2\).
