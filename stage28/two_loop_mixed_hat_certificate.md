# Full hatted-spinor contraction for the leading mixed source

The leading two-loop graph coefficient considered here is

\[
 f^A f^B\bar\lambda^E_{\dot a}
 \longrightarrow \Lambda^C(p)\Lambda^D(v),
 \qquad g^3,\qquad \dot a=\dot+,\dot-.
\]

The two external Majorana indices each range over all four original
components. This note justifies the terminal hatted-spinor contraction
for these graphs. It does not identify their prepared sum with the
restored source differential; the latter also requires the mixed-source
and partner counterterms.

## 1. The constant-state issue is real

Stage25 defines the continuation of a physical spinor using a common
commuting hatted spinor, with symmetric hatted charge conjugation. The
normalization of its scalar bilinear does **not** imply that every
non-scalar bilinear vanishes. In the conventions already used there,

\[
 \left(\widehat C\Gamma^{[m_1\cdots m_r]}\right)^T
 =(-1)^{r(r+1)/2}
   \widehat C\Gamma^{[m_1\cdots m_r]}.
\]

Thus the rank-one and rank-two bilinears between the same commuting
spinor vanish, whereas the rank-three matrix is symmetric. The exact
counterexample in [chiral_hat_state.md](chiral_hat_state.md) shows that
replacing every open chain by its normalized trace is not a consequence
of the original scalar normalization. No such general replacement is
assumed below.

The original source and the insertion each supply one constant spinor,
or the evanescent source supplies both. With the two original external
fermions there are exactly four open fermion endpoints. Every graph has
two open fermion chains, possibly together with closed fermion loops.
The pairing of endpoints can connect a constant to an external field,
the two constants to each other, or the two external fields to each
other. All these possibilities are retained.

## 2. Which additional invariant could occur?

Expand each open Clifford word into metrics and its full antisymmetric
words, using the algebra implemented in
[recovery_clifford.py](recovery_clifford.py). No antisymmetric word is
removed during this expansion. All external momenta have zero hatted
components. After the hatted loop integrations, the available invariant
index contractions are products of hatted metrics; there is no hatted
epsilon tensor in the BMHV vertices or Gaussian measure.

A metric joining two indices of one antisymmetric word gives zero.
Consequently every index of a nonzero antisymmetric word must be joined
to the other open word. The two surviving ranks must be equal. This
also disposes of a single rank-four, rank-five, or rank-six word paired
with a scalar: all its indices would have to be contracted internally.
It does not assert that such an open word was zero before integration.

Ranks one and two vanish by the exact commuting-spinor transpose
identity above. The next possible invariant therefore contains rank
three on **both** open chains:

\[
 (s_0^T\widehat C\Gamma^{[mnr]}s_0)
 (s_0^T\widehat C\Gamma_{[mnr]}s_0).
\]

No value, dimension expansion, or normalization is assigned to this
invariant. Its graph coefficient is calculated below.

## 3. Exhaustive numerator census and exact cancellation

[two_loop_mixed_hat_certificate.py](two_loop_mixed_hat_certificate.py)
uses every original canonical graph and every allowed barred/hatted
fermion-propagator branch. It uses the complete original source and
action vertices, including the nonlinear source, four-vector vertices,
ghost vertices, and the negative source-first double insertion for the
odd source. The graph-level zeros are the explicit hatted derivative on
a physical external leg and the original massless polynomial self-edge;
their existing proofs do not use a hatted-spinor trace rule.

For **each** input dotted index the exact census is:

| Quantity | Count |
| --- | ---: |
| Original Wick contractions | 9,768 |
| Ordinary-action canonical graphs | 1,616 |
| Graphs zero by an external hatted derivative | 384 |
| Graphs zero by a massless polynomial self-edge | 360 |
| Remaining canonical graphs | 872 |
| All propagator Clifford branches of those graphs | 3,724 |
| Branches unable to support two rank-three words | 3,716 |
| Candidate rank-three/rank-three branches | 8 |

Every branch has at most six Clifford letters, counting **all** open
and closed chains. Hence the eight candidates must have exactly three
letters in each open chain and no letter in any closed chain. All eight
are the linear \(E_f f\bar\lambda\) source with three ordinary
gaugino-vector vertices, exactly two of those vector vertices hatted,
and all three fermion propagators hatted. No action-breaking or
nonlinear-source branch passes this rank bound.

In every candidate, the hatted derivative in the linear \(E_f\) acts on
the fermion leg of the first adjacent propagator. The original routing
therefore gives exactly the same full hatted momentum, up to the
orientation sign, in the two adjacent Clifford factors. Before a
denominator expansion or loop integral,

\[
 \widehat{\slashed k}\,\widehat{\slashed k}
 =-\widehat k^2\,\mathbf 1.
\]

Equivalently, the rank-three coefficient has two equal exterior-product
arguments and vanishes identically. The certificate verifies the actual
adjacency and equality up to sign of the exact routed momentum pair in
each of the eight branches. It does not infer them from a diagram
picture or from a numerical momentum value. This works also when the
source endpoint belongs to a constant-to-constant chain.

The full coefficient of the displayed rank-three/rank-three invariant is
therefore **zero as an original rational integrand**. A choice of its
constant-state value is unnecessary.

## 4. Proper forests and scope

The adjacent-slash identity is an identity of the full open Clifford
algebra. Taylor expansion of the complete rational numerator/denominator
and minimal pole extraction are linear operations on this identity.
Their proper-forest terms therefore retain the same zero. Hatted outer
momenta in inner denominators are still retained by the exact engine.
The rank argument for unequal surviving words uses complete hatted
metric contraction after the cograph has been sewn; it does not
interchange an independent trace of each inner chain with pole
extraction.

For this leading graph family, the full terminal constant-state
contraction consequently equals the metric contribution computed by the
frozen exact engine. This is a theorem about these vertices, this
coupling order, these external species, and the full prepared graphs.
It is not a rule for arbitrary sources, higher coupling orders, or
intermediate counterterms with unresolved open hatted spinor indices.

The driver [two_loop_mixed_all.py](two_loop_mixed_all.py) recomputes this
bounded certificate before any amplitude evaluation and requires an
exact match to its committed result. All 32 original output entries
across the two input dotted indices are still evaluated, including both
undotted external components. The complete twenty-tensor Lorentz
basis provides a separate check of those outputs. It includes the two
left-spin-five-halves covariants in addition to the eighteen
left-spin-three-halves covariants.

The exact replay command is

```bash
python stage28/two_loop_mixed_hat_certificate.py --check
```

It verifies **15,027** exact statements.

## 5. Consequence for the original external spinor blocks

There is also a useful algebraic consequence, restricted to the same
prepared graph family. The local matrix identities checked in
[two_loop_mixed_canonical.py](two_loop_mixed_canonical.py) say that a
constant endpoint with \(h\) initial hatted Clifford letters has
four-dimensional chirality \(-(-1)^h\). Each fermion propagator and
each two-fermion vertex has the product of its two spinor chiralities
equal to \(-(-1)^h\), with \(h\) the word length on that edge. This
includes the two-fermion part of the original action breaking.

Once Sections 2–4 have removed the additional non-scalar two-chain
invariants, every surviving open chain has even total word length. A
constant-to-external chain has equally many propagators and
two-fermion vertex edges. Multiplying the displayed local identities
therefore forces its external chirality to be \(-1\), the barred
gaugino block. A constant-to-constant chain has one additional
propagator; its endpoint identities would instead require two opposite
effective endpoint chiralities. Both actual endpoints have the same
effective chirality, so that chain is zero.

Thus every physical field-output tensor of this complete prepared graph
family has two barred external gauginos. This is an identity of the
original matrices and full hatted contractions, independent of the
physical momentum values. It uses neither an R-current Ward identity
nor an external state equation. The raw evaluator nevertheless retains
and checks all original undotted and mixed-chirality entries. Finite
restoring and source-matching terms remain subject to their own audit.

The all-momentum original-path certificate
[two_loop_mixed_chirality.py](two_loop_mixed_chirality.py) checks this
consequence in 13,602 exact statements, after recomputing the local
matrix and complete hatted-rank certificates. The independent mixed
[source matching](chiral_mixed_source_matching.md) and
[bulk counterterm](two_loop_mixed_bulk_counterterms.md) proofs preserve
these global zero blocks in the identified field-output coefficient
of the restored two-loop source map.
