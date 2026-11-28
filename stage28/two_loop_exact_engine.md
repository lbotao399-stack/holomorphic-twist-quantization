# Exact original-field two-loop engine

`two_loop_exact_engine.py` evaluates the original BMHV action and source
vertices with exact Gaussian-rational coefficients.  Its output has all
four original Majorana indices and all four original vector indices.
The physical external momenta are complete rational four-vectors.  The
structure constants and source colour labels remain explicit.

The implemented target is the leading, order \(g^3\), two-loop field
coefficient of \(f^Af^Bf^E\) with external \(\Lambda^C,V^D\).  The engine
also accepts the original one-loop contractions used below.  The graph
preparation and the remaining finite action/source normalization are
separate calculations.  A graph enumeration is not by itself a proof of
the complete restored \(Q_2\).

## Exact arithmetic and original vertices

The original kinetic matrices, Majorana propagator numerators, cubic
vertices, quartic gauge vertex, Faddeev–Popov vertices, nonlinear field
strength, evanescent source and action breaking insertion are rebuilt
from the exact manuscript matrices.  The `Tensor` backend stores the real
and imaginary integer arrays and an exact positive denominator.  It
checks an integer range bound before every primitive contraction.

The original graph enumerator, Wick sign convention, colour canonicalizer,
formal hatted Clifford words and exact Schwinger integrals are retained
from `stage26/twoloop/eng2.py`.  Its SHA-256 is asserted.  An explicit AST
edit reuses its slot-attachment procedure after removing the numeric
momentum conversion and the optional two-component output branch.
Neither the incoming floating polynomial products nor its floating
amplitude evaluator are called.

The denominator products use complete key rows and lexicographic sorting.
They do not encode the rows in an overflowing fixed radix.  Each batch
has an exact common denominator.  The code bounds the scaled input
integers, products and maximum duplicate-group sum before the machine
integer operations.  A rational dictionary implementation remains for
independent exact product comparison.  Final Laurent coefficients use
unbounded Gaussian-rational integers.  Worker transfer serializes the
four integers in a Gaussian rational, without changing its arithmetic.

## The complete inner denominator

Let the momentum of an inner line be \(k+q+p\), where \(k\) is the inner
loop momentum, \(q\) is the outer loop momentum and \(p\) is a physical
external momentum.  The Taylor increment is

\[
 2\bar k\cdot(\bar q+p)+(\bar q+p)^2
 +2\widehat k\cdot\widehat q+\widehat q^{\,2}.
\]

Both hatted terms are retained.  This corrects the incoming inner
denominator, which included the barred terms alone.  The helper
`two_loop_exact_denominator.py` implements the exact binomial expansion
and has independent full-polynomial comparisons with `forest_taylor.py`.

The polynomial key records three denominator powers, eight barred loop
momentum powers, the separate degrees of all physical external legs and
two hatted powers for each original denominator line.  Every occurrence
of \(\widehat k\cdot\widehat q\) becomes two momentum nodes with vectors

\[
 (1,0),\quad(0,1),
\]

joined by a metric edge.  Every occurrence of \(\widehat q^{\,2}\)
becomes two nodes with vectors \((0,1),(0,1)\), joined by a metric edge.
Their owner is the original denominator line.  These nodes enter the
global numerator metric/Clifford graph before its Wick pairings.  The
original numerator momentum vectors are transformed once to the forest
basis; the newly added denominator nodes already use that basis.

An outer Gaussian pairing is flagged outer even when both nodes are
owned by an inner denominator line.  Consequently an outer trace cannot
be misidentified as an internal dimension trace.  The inner UV-degree
bound includes one additional inner momentum for every hatted cross
factor and none for a hatted outer square.  It also retains a conservative
upper bound on all inner numerator hat momenta and the denominator powers
of the remaining inner lines.

## Proper source forests and Laurent coefficients

Each original one-loop proper subgraph contributes its complete pole.
For a subgraph containing the source or the action breaking insertion,
the prescription additionally subtracts the local finite term generated
by an internal factor of \(d-4\) multiplying its UV pole.  Open hatted
words and outer dimension factors are retained until the cograph is
sewn.  The exact vertex names `Delta_bar` and `Delta_hat` are recognized
as the same breaking insertion called `D0_*` by the incoming numeric
model.

The inner and outer Gaussian cycle counts are kept separate through this
subtraction.  Only afterwards are their dimension factors replaced by

\[
 d-4=-2\epsilon.
\]

The Schwinger integrals retain the required Laurent coefficients,
including products of evanescent factors with double poles.  The code
asserts that the finite Laurent order is known before accumulating it.
Every pole and finite coefficient, including the coefficient of the mass
logarithm, remains an original \(4\times4\) tensor.  The common loop
normalization is \(1/(16\pi^2)^2\).

The independently solved source forest in
`two_loop_source_forest.md` supplies a full regression.  For that labelled
contraction, the prepared coefficients are

\[
 \frac{19}{864},\qquad\frac1{96},
\]

times its two displayed original tensors and its original factor

\[
 -\frac{g^3}{48(16\pi^2)^2}
 \sum_{x,y}F_{ADx}F_{Bxy}F_{CEy}.
\]

The complete tensors, pole coefficients and logarithms agree exactly.
The separate massless and mixed-mass bare finite constants differ, as
their individual infrared prescriptions differ; their prepared local
sum agrees.  The driver does not equate the separate bare constants.

## Exact action-vertex relabellings

Every original contraction is counted.  Equivalent integration-variable
labellings are collected with their exact rational multiplicities before
choosing a loop routing.  Only the following action identities are used:

1. Identical ordinary action vertices may permute.  Every ordinary
   vertex has even Grassmann parity, including the ghost vertex.
2. The two Majorana integration variables of an ordinary
   gaugino–gluon vertex may interchange.  Their Wick sign is \(-1\), and
   \(F_{xyz}\mapsto F_{zyx}=-F_{xyz}\) gives another \(-1\).
   The complete \(C_d\gamma_M\) bilinear is symmetric.  For a barred
   index this is the exact symmetry of \(C\gamma_\mu\).  For a hatted
   index, \((C\gamma_5)^T=-C\gamma_5\), and reversal of the one-letter
   formal hatted Clifford word supplies the compensating minus sign.

The source slots, pinned breaking vertices, physical external labels and
all unreduced source colours are fixed.  No gauge-field slot symmetry,
equation of motion, external polarization condition or Jacobi reduction
is used to collect contractions.

The local identities and complete barred/hatted cographs have a separate
311-check certificate.  The barred fixture is nonzero and reproduces the
independently solved prepared tensor after the Majorana interchange.
The hatted-vertex fixture has a nonzero original numerator and visits
the complete denominator-hat terms, but its complete local tensor
cancels; both its original and interchanged full tensors are recorded.

The exhaustive original census is

| Insertion family | Vertex-term jobs | Original Wick contractions |
| --- | ---: | ---: |
| \(E_{fff}\) | 1,227 | 25,968 |
| \(\Delta_0 fff\) | 150 | 576 |

The certified action relabellings give 7,362 decorated representatives.
Every representative retains its original contraction multiplicity in
the final enumeration audit.

## Reproduction and current gates

```bash
python stage28/two_loop_exact_denominator.py --check
python stage28/two_loop_exact_run.py --check
python stage28/two_loop_exact_run.py --symmetry --check
python stage28/two_loop_exact_one_loop.py --check
python stage28/two_loop_exact_canonical_review.py --check
python stage28/two_loop_exact_orbits.py --check --workers 4
python stage28/two_loop_exact_reconstruct.py --check
```

The selected two-loop graph has 1,243 exact checks.  The independent
one-loop comparison regenerates all 76 original \(E_{ff}\) contractions
at order \(g^2\), at

\[
 p=(1,2,-1,3),\qquad v=(2,-1,3,2).
\]

All 16 original output entries agree with the independent exact
Feynman-simplex calculation for all four unreduced colour structures and
every external bidegree.  All poles and logarithms cancel.  Its
certificate has 200 exact checks.  These gates establish the exact port
and the specified forest machinery.  Completion of the full graph sum
is recorded separately in `two_loop_exact_all.json.gz`; no partial
enumeration is a complete \(Q_2\) coefficient.

## Complete graph result

The full exact graph sum has now completed. Its original spinor formula,
six unreduced colour factors, poles, zero channels and scope are given in
[two_loop_exact_result.md](two_loop_exact_result.md). The lossless complete
audit uses 269 source orbits and 72 direct action-breaking representatives
after the independently proved zero census and source-colour transport.

The completed [source/partner theorem](chiral_source_matching.md) now identifies
the complete prepared cubic-source sum with its stated component of the
renormalized source differential. It includes the open source poles,
the lower-insertion subtraction and the finite evanescent remaining graphs.
The [exact result](two_loop_exact_result.md) states the full tensor and its
remaining input, derivative, antifield and current-normalization limits.
