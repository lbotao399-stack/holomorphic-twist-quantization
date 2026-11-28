# Stage 26: source comparison and dimensional regularization

Two independent contributions used the name Stage 26 before their
branches were combined. Both sets of proofs, calculations and recorded
outputs are retained. Their original guides are preserved below;
[SCORE.md](../SCORE.md) gives the reconciled assessment without adding
overlapping credit twice.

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

The preserved guide records this contribution's original claims and
reproduction commands. Its proposed two-loop directory was not present
in the incoming commit. The integrated review distinguishes vanishing
of the evanescent source variation from closure with nonzero antichiral
superpotential, and records the missing channels and rational
reconstruction in the broader matter calculation. The two engines have
distinct filenames; their internal conventions have not been silently
replaced or identified.

## Subsequent unrestricted source result

[Stage 27](../stage27/README.md) constructs full formal flavour matching,
arbitrary-source comparison with an explicit remainder, and an independent
uncontracted BMHV check of the completed adjoint Konishi source. Its
[independent review](../stage27/independent_review.md#concurrent-upstream-integration)
records the reconciliation and the current score of **76.5/100**.
