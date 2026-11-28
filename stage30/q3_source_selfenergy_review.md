# Independent review of the original three-loop source family

Reviewer: the root calculation agent, separately from the author of
`q3_source_selfenergy.py`. This is an internal mathematical/computational
review, not external peer review.

## Findings

The calculation is a genuine family of original ordinary-source graphs.
It is correctly described as input to the three-loop Ward calculation,
not as a complete value of \(Q_3\). Its zero total source momentum and
opposite nonzero external momenta are explicit restrictions. No field
equation or external spinor condition is used.

The original graph has the source triangle and two one-loop self-energy
insertions. The original self-energy is proportional to the full
continued momentum slash, so sewing it into a line leaves that line's
complete spinor numerator. The positive multiplier follows directly
from three factors of \(-i\) and \(\slashed k^2=-k^2\). Thus the two
line placements are scalar analytic factors only after the complete
open Clifford sewing, not by a four-dimensional replacement.

The proper-subgraph census is complete for this graph family. Any source
cycle that does not include a self-energy vector has two extra external
vector endpoints and negative ultraviolet degree. A path joining two
self-energy bubbles has a bridge. Hence the only proper ultraviolet
subgraphs are the two disjoint original bubbles. The four forests per
placement and twelve forests over the three placements are correct.

The full hatted and barred kinetic numerator in the subgraph is required.
Its counterterm is a local momentum-linear vertex; replacing a subgraph
by its scalar pole before confirming this open identity would not be
valid for a general source graph. The author confirms the identity here.

## Independent integration

The review program rederives the normalized metric coefficient directly
from the two beta integrals. It uses the literal degree-three polynomial
of \(e^{\gamma_{\rm E}z}\Gamma(1+z)\), independently of the author's
logarithm/exponential coefficient recurrence. For each uncontracted
bubble count it retains the complete rational prefactor before adding
the counterterm forests.

It reproduces the three-loop metric poles

\[
\frac1{12\epsilon^3}+\frac1{24\epsilon^2}-\frac1{16\epsilon},
\]

and finite coefficient

\[
-\frac1{12}\log^3\frac{p^2}{\mu^2}
+\frac38\log^2\frac{p^2}{\mu^2}
-\frac98\log\frac{p^2}{\mu^2}
+\frac{91}{96}+\frac16\zeta(3).
\]

The independent beta-moment ratio gives the momentum-direction finite
coefficient

\[
\frac12\log^2\frac{p^2}{\mu^2}
-\frac12\log\frac{p^2}{\mu^2}+\frac34,
\]

with no momentum-direction poles. All local metric poles are independent
of the momentum logarithm.

The complete open tensor decomposition has also been checked on all
4,096 entries of an independent Clifford representation, including both
hatted directions, with no external state contraction. Its scalar term
is the formal hatted dimension \(-2\epsilon\). Consequently its finite
coefficient after strict subtraction is

\[
(-2)\left(-\frac1{16}\right)=\frac18.
\]

This term follows from an explicit dimension factor, not an assumed
continuation of a product of distinct constant-spinor bilinears.

## All-loop statement and colour normalization

The finite-difference proof in the main note is valid. After multiplying
the metric integral with \(r\) remaining bubbles by
\(4(r+1)\epsilon^{r+1}\), each coefficient at epsilon degree \(j\)
is a polynomial in \(r\) of degree at most \(j\). Division by
\(r+1\) leaves the value at \(r=-1\); the binomial forest sum kills
the lower-degree quotient. Direct substitution gives exactly the
Gamma-function residue in the main note. For the leading quotient
coefficient, retaining \(r\epsilon\) formally fixed gives the generating
function written there. This establishes the finite formulas for the
specified family at arbitrary loop order, rather than extrapolating
three-loop numbers.

The six-structure-constant colour words retain the order of the two
self-energy matrices on the original fermion line. The mixed placement
has one on each line. The crossed external-fermion term is the literal
external exchange with its Grassmann minus sign. Serial insertions have
no additional factorial because the inverse propagator expansion orders
them along the line.

The author's inherited sixteen original source contractions provide the
outer normalization; the review did not reinterpret that as a complete
three-loop Wick census of the entire theory.

## Verification and limitations

```bash
python stage30/q3_source_selfenergy_review.py --check
```

The 23 independent checks pass. The result still lacks every other
three-loop source graph, the action/source-breaking insertions, finite
restoring vertices, classical-partner insertions, and current
normalization needed by the full Ward identity. The nonlocal logarithms
of this ordinary-source family must not be called local supercharge
coefficients.
