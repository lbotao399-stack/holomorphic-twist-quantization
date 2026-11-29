# Exact tensor attachment order for reproducible mixed evaluation

The reference numerator builder attaches the already specified vertices
in their original list order. Some action-breaking graphs temporarily
form large outer products before the adjacent propagators are
contracted. This is a memory cost of evaluating the tensor network; it
does not create a new graph or a new amplitude term.

[two_loop_mixed_contraction_order.py](two_loop_mixed_contraction_order.py)
changes only that attachment iteration. It inspects every permutation
of the non-source attachment order and minimizes the largest temporary
number of original tensor axes, then the sum of the corresponding
array sizes. The original source remains the first tensor.

The original vertex list and each original slot remain unchanged. The
Wick sign is computed before attachment from that same original slot
list. Propagator orientations, external assignments, colour factors,
momentum routing, denominator roles, hatted-node ownership, and forest
operators are all the original ones. The final original external axes
are put back in the same order by the unchanged numerator builder.

The implementation transforms precisely one abstract-syntax-tree
statement: the outer loop over the order of vertex attachment. It then
uses the frozen exact engine's original asserted conversion routine for
every exact tensor operation. It does not replace any spinor matrix or
contract any external index with a selected state.

This is ordinary associativity of exact finite tensor contractions in
the polynomial ring truncated above the required nonnegative external
degree. All numerical coefficients remain Gaussian rationals. The
integer-overflow guards and denominator expansion are unchanged.

The complete mixed one-loop regression is repeated with the altered
attachment order. All **14,376** checks pass and the complete original
one-loop certificate is byte-identical, including its 64 original
external entries for each source dotted index, every colour, every
external degree, poles, and scalar logarithms. The heavy two-loop
action-breaking fixture additionally agrees in every original tensor
entry of \(G\) and every proper-forest term separately, through the
complete retained Laurent/logarithm coefficients.

[two_loop_mixed_ordered_reproduce.py](two_loop_mixed_ordered_reproduce.py)
is the fresh full replay entry point. It does not import a reference
amplitude or a reference checkpoint. Its optional new checkpoint
records both wrapper hashes. Its final check compares the complete
compressed-audit contents, after decompression, with the reference
result:

```bash
python stage28/two_loop_mixed_ordered_reproduce.py --check --workers 4
```

The full-rank hatted-spinor certificate is recomputed before that
evaluation. The attachment optimization does not expand the scientific
scope of the prepared graph coefficient or replace its independent
source-matching proof.

The fresh full evaluation has been completed independently of the
reference checkpoint. All 872 prepared graph tensors agree exactly.
For the 323 reference records which retained separate bare and
proper-forest arrays, those complete arrays also agree separately.
The complete 7,291,997-byte decompressed output agrees byte for byte,
with SHA-256

    70fda437c276f9c4a11e0cf97b518023c6cce71988bbcc2d2bb58c90d76dee35

This comparison includes every zero entry, original colour, momentum
bidegree, Laurent order and scalar-logarithm monomial. No coefficient
recovery is used in the comparison.
