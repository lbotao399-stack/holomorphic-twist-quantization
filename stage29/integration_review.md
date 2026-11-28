# Concurrent-main integration and exact engine compatibility

## Inputs and preservation

The research result was committed as
`88237178e414fc356c82382827179f884ec8fad2`. Concurrent main advanced to
`eae8488c6bf7c5b484f70ae1739fe1240148445c`; their common ancestor is
`c73b405ef38a0dd90b6e3d5e982b6d0fd74729f1`.

Only three existing paths have distinct changes on both sides:
`README.md`, `SCORE.md`, and `stage26/README.md`. The merge keeps the
new class-calculation sources and outputs from main, the existing exact
source calculations from the research branch, and the Stage 29 packet.

The two score tables are preserved as their exact original Git blobs:
[SCORE_main_eae8488.md](../SCORE_main_eae8488.md) and
[SCORE_research_88237178.md](../SCORE_research_88237178.md).
The score index does not silently choose a grade or compute a new total.
The full incoming Stage 26 guide is also preserved as its exact original
blob in [dr_derivatives_eae8488.md](../stage26/dr_derivatives_eae8488.md).
The integrated guides link the distinct calculation scopes.

## Concrete compatibility failure

A fresh run against the incoming four engine files failed immediately in
`stage28/exact_fp_engine.py`: its structural guard found no occurrence
of the original full `E.mul(Rb, lfac)` multiplication.

The upstream optimizer makes three connected changes:

1. It traverses propagator choices depth first.
2. It restricts loop-momentum degree before integration.
3. It groups the generating factor and applies a logarithmic-degree
   scalar integration rule directly to the separate products.

The unrestricted exact engine retains terms with positive powers of the
shifted denominator. Replacing its integration path by the incoming
logarithmic-degree filter would drop those terms. Removing the structural
assertion would therefore conceal a change of mathematical scope.

## Compatibility fix

[original_fp_wick.py](../stage28/original_fp_wick.py) freezes the
142-line original `FPRing.evaluate` function from the common ancestor.
Its dedented source has SHA256

```text
9809e987742132a8317e4672107dc6a37fa4c91cb5058c2c7bb3740d8a202e7a
```

This is a copy of original Wick rules, not an amplitude checkpoint.
[exact_fp_engine.py](../stage28/exact_fp_engine.py) now reads that function
as the input to its existing exact transformations. The checked
replacement counts, exact Gaussian-rational constants, unrestricted
denominator integration, and raw-degree instrumentation are unchanged.
Its evaluation namespace still comes from the current upstream module;
the preserved function does not call the new truncated integration path.

The incoming `stage25/bmhv.py`, `stage26/fp.py`,
`stage26/dpost.py`, and `stage26/mmodel.py` remain the upstream blobs.
The historical source hash recorded by the exact derivative engine
therefore remains unchanged while both calculations keep their intended
integration rules.

## Fresh verification

In an isolated checkout containing the incoming engine files and the
compatibility fix:

```bash
python stage29/run_all.py --check
```

passes all eight default lanes. This includes complete regeneration of
the five analytic certificates (4,578; 204; 142; 6 verification groups;
and 134 checks), deterministic raw-audit packaging, the 21-check
independent graph/routing review, and independent entrywise reaggregation
of all four pre-integration moment ledgers.

The review verifies code compatibility and preservation. It does not
upgrade either branch's class-level results to unrestricted physical
charges or supply the remaining source/current normalization.

