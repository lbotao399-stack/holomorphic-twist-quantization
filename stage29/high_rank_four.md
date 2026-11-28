# Rank-four branch zeros and the remaining original tensor census

## Result

All eight rank-four-capable branches of the original leading-\(g^3\)
two-loop \(f\bar\lambda^2\to\Lambda,V\) family have an identically zero
original four-dimensional spinor numerator. This zero precedes every
loop integral, hatted Clifford contraction, and pole extraction. It
therefore also holds in their strict prepared graphs.

The scalar-state coefficient is zero by the same original chirality
argument. The only branches not eliminated by the complete algebraic
census are the 94 odd rank-three-capable branches calculated in
[high_rank_sum.md](high_rank_sum.md) and
[high_rank_forests.md](high_rank_forests.md). Those two calculations give
zero for the complete mass-independent cubic coefficient, separately
in each original source-defect and action-breaking family.

These statements concern the original graphs and their strict proper
pole insertions. Independent finite symmetry-restoring insertions and
the complete recovered source/partner identity remain separate.

## 1. Original local chirality identities

The original four-dimensional chirality matrix has entries
\((1,1,-1,-1)\). The exact original propagator matrices are

\[
-i\gamma^\mu C_4^{-1},\qquad -i\gamma_5 C_4^{-1},
\]

for a barred or hatted fermion numerator respectively. The first flips
four-dimensional chirality and the second preserves it. Every original
nonconstant vertex bilinear with \(r\) hatted letters obeys the same
support rule: the product of its two endpoint chiralities is
\(-(-1)^r\). A constant endpoint with \(r\) hatted letters has
chirality \(-(-1)^r\). The certificate checks these statements on every
entry of the actual original tensors, including the source,
source defect, both action-breaking terms, and both gaugino-vector
vertices, for every literal source dotted assignment.

Every surviving graph has a constant-to-constant fermion path. Along
such a path the number of propagators is one greater than the number
of nonconstant vertices. If the two constant endpoint words have
lengths \(r_1,r_2\), and the remaining path has \(r\) hatted letters,
the endpoint support requires

\[
(-1)^{r_1+r_2}=-(-1)^r.
\]

Consequently its complete word length must be odd. An even complete
word has no allowed assignment of original spinor indices at all.
This is a zero of the original matrix coefficients, independent of
the hatted Clifford algebra. In particular, it eliminates both a
scalar terminal state contribution and a possible rank-four state
contribution on that path.

## 2. The eight rank-four branches

The complete graph census contains precisely eight branches with open
word lengths \((4,4)\). All have the linear curvature source, the
original hatted action-breaking vertex, two hatted gaugino-vector
vertices, and four hatted fermion propagators. Their canonical graph
numbers are

\[
372,\ 383,\ 387,\ 398,\ 402,\ 404,\ 406,\ 407.
\]

Each has original Wick multiplicity eight. In every case one path
joins a literal original \(\bar\lambda\) source endpoint to the
original rigid-spinor row of the action-breaking vertex. The source
endpoint has dotted chirality, while

\[
\xi^{\mathsf T}C_4\gamma_5
\]

has only undotted entries. All intervening matrices preserve
chirality. Thus that entire original path is exactly zero.

As a separate implementation check, the certificate evaluates all eight
original numerator tensors for all four source dotted assignments. It
keeps eight independent barred external momentum components and every
one of the \(4\times4\) original gaugino/vector output entries.
All 32 complete numerator polynomials have no nonzero monomial.

No rule setting the rank-four state invariant to zero is used. The
negative control passes the terminal product of two equal four-letter
words to the full Clifford reducer and verifies that the coefficient
of its independent rank-four state invariant is exactly one.

## 3. Exhaustive remaining tensor census

The following categories are disjoint. They cover all 9,340 original
propagator branches after the already certified original graph zeros.

| Exact reason or remaining capacity | Branches |
|---|---:|
| Even constant-pair word: original barred matrix tensor is zero | 4,670 |
| Odd closed hatted Clifford trace | 152 |
| Odd total hatted Gaussian degree | 2,654 |
| At least one rank-one open word after the preceding exclusions | 1,770 |
| Two rank-three-capable odd words, calculated separately | 94 |
| **Total** | **9,340** |

There are two open paths in every case, and the total original hatted
letter count is at most eight. Once the first four rows have been
removed, the only possible word lengths are \((3,3)\) and \((3,5)\).
The complete reducer retains their rank-three invariant explicitly;
there is no additional higher-rank capacity. In particular no
uncomputed scalar-state coefficient remains in this original output
family.

## 4. Why proper pole extraction preserves the algebraic zeros

The even constant-pair zero is a local support obstruction on the
original four-dimensional spinor indices. It is not a cancellation
between integrated coefficients, between distinct routings, or between
different hatted state invariants. Linear extraction of an open
subgraph pole commutes with its contractions against the original
four-dimensional matrices. Contracting pairs of hatted letters can
change a word's length by an even integer but cannot alter the
chirality obstruction. Thus every proper insertion originating from
one of these eight rank-four branches still has zero original
numerator after its genuine cograph is attached.

The other algebraic exclusions likewise survive the original
rotation-invariant pole operation: no extra Clifford letters are
created, odd closed traces stay odd, and an odd total hatted tensor
has no terminal contraction at zero external hatted momentum.
This statement does not identify a finite restoring source term with
an original graph pole; such terms require their own matching.

## 5. Reproduction

[high_rank_four.py](high_rank_four.py) records 53,521 exact checks,
the complete word-pattern census, all eight original graph keys and
paths, and all 32 unrestricted numerator replays. Its certificate is
[high_rank_four.json](high_rank_four.json).

```bash
python stage29/high_rank_four.py --check
```
