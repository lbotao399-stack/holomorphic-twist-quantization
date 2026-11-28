# Independent review of the raw rank-three family sum

## Result and exact scope

I reviewed [high_rank_sum.py](high_rank_sum.py), its original graph
enumerator and exact numerator/denominator engines, and the four completed
polynomial outputs for the source \(\mathfrak f^A\bar\lambda^B\bar\lambda^E\)
into the original gaugino and barred vector. The two meaningful source
dotted indices take all four possible assignments. The first digit in
the stored three-digit source label is unused for this source.

The coefficient of the explicit rank-three constant-spinor invariant
cancels separately in the raw source-defect family and the raw
action-breaking family, through epsilon degree zero, in the calculated
mass-independent local Taylor term of external momentum degree three.
All eight independent barred external momentum components and all
sixteen original output spinor/vector entries are retained.

This is a raw two-loop calculation. No proper subgraph counterterm is
computed by this packet. It is not a restored source differential or a
complete \(Q_2\) coefficient.

## 1. Clifford capacity and terminal contraction

The screening enumerates 9,340 original propagator branches. Ninety-four
branches in 51 canonical graphs can contain the required pair of
rank-three state bilinears: 80 belong to the action-breaking family and
14 to the source-defect family. Their nonempty open word lengths are
either \((3,3)\) or \((3,5)\).

An antisymmetric expansion preserves each word's length parity. A
length-three word between the original commuting endpoints retains only
rank three: ranks one and two vanish by transpose symmetry. In the
length-five partner, rank three remains possible and must not be omitted.
At full terminal contraction the two surviving antisymmetric ranks must
match. Consequently the selected branches contain the rank-three state
invariant times a polynomial in the hatted dimension.

The implementation calls the complete terminal Clifford expansion before
extracting this invariant's coefficient. It does not replace the two
state bilinears by the scalar of a same-chain matrix product. Independent
terminal controls gave

\[
\sum_{a,b,c}
(s_0^{\mathsf T}\widehat C\Gamma_a\Gamma_b\Gamma_c s_0)
(s_0^{\mathsf T}\widehat C\Gamma_a\Gamma_b\Gamma_c s_0)
=\text{the rank-three state invariant},
\]

with the opposite sign when the second three-letter word is reversed.
Appending the adjacent contracted pair \(\Gamma_d\Gamma_d\) to the
second word multiplies this result by \(-(d-4)\). Placing the pair as
\(\Gamma_a\Gamma_b\Gamma_d\Gamma_c\Gamma_d\) instead multiplies
it by \((d-4)-2\). All four exact comparisons passed.

There are also eight rank-four-capable branches of word lengths
\((4,4)\) in the full original census. Their different state invariant
is outside this coefficient calculation. Neither its coefficient nor
the complete original tensor amplitude is set to zero by the result
reviewed here.

## 2. The momentum variables are independent

The polynomial mode replaces each original routing coefficient pair
\((a,b)\) by \((a,a,a,a,b,b,b,b)\), and supplies the four Cartesian
basis vectors twice to the exact momentum engine. The eight distinct
polynomial exponents then multiply the eight separate barred components
of the two original external momenta. The repeated basis vectors do not
identify those polynomial variables.

I independently checked all 51 graph routings and all 612 routed slots.
Expanding from two formal external momenta to eight component variables
commutes exactly with the change to the original two-loop momentum
basis. Thus denominator shifts and numerator momenta use the same
unrestricted polynomial.

As a separate nonzero control, I evaluated the first graph's complete
component polynomial at the original rational momentum fixture and
recombined its exponents into the original two momentum-scaling
variables. All 112 stored scalar/tensor comparisons agree with the
separately calculated fixture graph, including 28 nonzero entries.

The word "complete" here concerns barred external momentum components.
The original requested output uses the physical external fields. The
inherited census omits explicit hatted derivatives on those fields; it
does not enumerate the full collection of source tensors with independent
external hatted momenta or external hatted vectors.

## 3. Independent summation of the original graph records

I did not use the stored family totals or the engine's merge function
for the following check. Every individual graph tensor was parsed into
a separate exact SymPy accumulator keyed by its family, scalar integral
group, unreduced colour tensor, eight momentum exponents, epsilon order,
scalar logarithm/zeta monomial, and original output indices.

| Source label | Distinct summed tensor slots | Nonzero graph input slots | Nonzero total slots |
|---|---:|---:|---:|
| 000 | 4,032 | 3,136 | 0 |
| 001 | 4,480 | 7,552 | 0 |
| 010 | 4,480 | 7,552 | 0 |
| 011 | 4,032 | 3,136 | 0 |

Thus the zero is an actual cancellation among nonzero graph coefficients.
It holds before a colour identity or external polarization is chosen.
The stored zero tensor rows are useful evidence and should not be
mistaken for nonzero results merely because the encoded list has entries.

## 4. Proper poles and the boundary of the zero statement

The raw evaluator explicitly restricts the scheme list to the original
raw integral groups. Its hatted contraction routine asserts that no
proper inner subgraph has been supplied. Assigning all dimension cycles
to the final scalar coefficient is therefore appropriate for this raw
calculation.

It would not be appropriate to reuse that terminal operation for a
proper source or action counterterm. A proper pole must retain its full
open Clifford tensor, distinguish internally closed dimension factors
from subsequent sewing, and include its original source/partner
normalization. The source-pole and single-kite calculations elsewhere in
Stage 29 exhibit this distinction explicitly.

Even a cancellation before the final radial integration does not by
itself prove that the sum of proper forests vanishes. Different original
graphs can have different source and action subgraph placements. Their
open counterterms must be calculated and matched before a prepared
rank-three coefficient is inferred.

The calculation also uses the declared massive Taylor rearrangement and
retains its mass-independent degree-three coefficient. It is not the
complete nonlocal off-shell two-loop amplitude. No dimensional
continuation of the explicit rank-three state invariant has been
chosen. With these boundaries, I found no unresolved error in the
reported raw cancellation.
