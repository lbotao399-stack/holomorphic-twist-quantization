# Stage 26: source comparison and dimensional regularization

Two independent contributions used the name Stage 26 before their
branches were combined. Both sets of proofs, calculations and recorded
outputs are retained. Their original guides are preserved below;
[SCORE.md](../SCORE.md) preserves both branches' recorded assessments
without adding overlapping credit or assigning a new combined score.

## Source locality, superpotential and original g-cubed channels

[Original source-comparison guide](source_comparison_README.md).

- Arbitrary coefficientwise finite-jet source renormalization and
  local counterterms: [source_locality.md](source_locality.md).
- Manuscript-normalized superpotential primitive and constructive
  positive-charge contraction: [superpotential_proof.md](superpotential_proof.md).
- Contact-chain reduction at every length, including nonzero raw
  original contact terms: [audit_contact_chains.md](audit_contact_chains.md).
- Full nonzero order-g-cubed BMHV field-strength/gaugino source tensors,
  with original output components and finite restoring prescription:
  [audit_dr_g3_f.md](audit_dr_g3_f.md).

Replay this contribution's eleven certificates from the repository root:

```bash
python stage26/run_all.py --check
```

## Derivative generating functions and the adjoint matter multiplet

[Original dimensional-regularization guide](dr_derivatives_README.md).

This contribution supplies the Feynman-parameter engine, derivative
generating functions, pointwise density comparisons, and the adjoint
chiral-multiplet calculation with antichiral cubic superpotential.
Its proof and output locations include:

- [report/dr_allorders.tex](report/dr_allorders.tex), including the
  two-letter covariant-class proposition and representation restrictions.
- [density.json](density.json).
- [dcompare_gauge_N4.json](dcompare_gauge_N4.json) and
  [dcompare_ghost_N6.json](dcompare_ghost_N6.json).
- [mcompare.json](mcompare.json).

The preserved guide records this contribution's claims and
reproduction commands, including its subsequent two-loop addition.
The integrated review distinguishes vanishing
of the evanescent source variation from closure with nonzero antichiral
superpotential, and records the missing channels and rational
reconstruction in the broader matter calculation. The two engines have
distinct filenames; their internal conventions have not been silently
replaced or identified.

## Concurrent two-loop contribution and the open-tensor correction

Upstream commit `c73b405ef38a0dd90b6e3d5e982b6d0fd74729f1` adds
[twoloop/README.md](twoloop/README.md), its general two-loop Wick engine,
closed scalar integrals, graphwise subtraction and the two recorded
momentum-point results. All original source and output files are
preserved. The dimensional-regularization guide above is the exact
version of that upstream commit.

[Stage 28's executable audit](../stage28/chiral_forest_audit.md) finds a
specific gap in the counterterm denominator expansion: the outer loop
momentum enters there through its four barred components, omitting its
hatted cross term and square. The open gaugino self-energy pole is then
incorrect in its hatted component although its physical component passes.
This is distinct from the engine's retained global hatted-cycle
combinatorics. The audit does not assert that the omission changes the
particular reported on-shell class; its complete effect there has not
been calculated. It prevents treating the current forest implementation
as a complete unrestricted two-loop certificate.

The corrected open self-energy and the exact counterexample are in
[chiral_open_selfenergy.md](../stage28/chiral_open_selfenergy.md) and
[chiral_forest_audit.md](../stage28/chiral_forest_audit.md). The current
score keeps E4 partial until the complete exact source forest is checked.

## Subsequent unrestricted source result

[Stage 27](../stage27/README.md) constructs full formal flavour matching,
arbitrary-source comparison with an explicit remainder, and an independent
uncontracted BMHV check of the completed adjoint Konishi source. Its
[independent review](../stage27/independent_review.md#concurrent-upstream-integration)
records the reconciliation and the research branch's recorded score of **76.5/100**.

[Stage 28](../stage28/README.md) additionally supplies exact unrestricted
derivative tensors, the complex-representation source-restoring term,
and new original two-loop calculations.

The completed [Stage 28 exact sum](../stage28/two_loop_exact_result.md) now incorporates both missing inner-denominator hatted terms and evaluates all original leading cubic-source contractions, with a fresh byte-identical replay. Its [source/partner theorem](../stage28/chiral_source_matching.md) identifies the selected field coefficient in the stated normalization. The concurrent files and historical guide above remain unchanged; other two-loop inputs and full antifield/current data remain separate.

The subsequent [mixed Stage 28 result](../stage28/two_loop_mixed_result.md)
also completes the leading zero-derivative
\(\mathfrak f\mathfrak f\bar\lambda\to\bar\lambda\bar\lambda\)
coefficient. All 19,536 original contractions, complete ordinary and
evanescent source matching, the nonzero action-breaking contribution,
the full twenty-covariant classification and a fresh byte-identical
replay are included. Its separate hatted-chain theorem is needed:
[the original scalar spinor normalization alone](../stage28/chiral_hat_state.md)
does not justify replacing every open chain by a normalized trace at
arbitrary loop order. The original concurrent source files are preserved.


## Concurrent general-matter class calculation

The main-branch contribution through
`eae8488c6bf7c5b484f70ae1739fe1240148445c` is retained in full. Its updated
[dimensional-regularization guide](dr_derivatives_eae8488.md) and
[general-matter guide](chiral/README.md) describe the sterile-partner
continuation, the symbolic network colours, and the exact cell-density
and integration-by-parts comparison for all derivative patterns. The
historical guide at the common ancestor remains linked above.

These calculations concern the declared closed-letter classes and
representative identifications. [Stage 29](../stage29/README.md)
separately calculates ordinary source and partner insertions with their
full specified field outputs. The two continuations and source
normalizations remain explicit in their respective derivations.

The upstream Feynman-parameter optimizer is preserved for its original
calculation. The unrestricted exact engine uses the
[frozen original Wick enumerator](../stage28/original_fp_wick.py), whose
source hash and exact transformations remain those of the common
ancestor. This retains the shifted-denominator terms required by that
engine and lets its previous certificates replay unchanged.
