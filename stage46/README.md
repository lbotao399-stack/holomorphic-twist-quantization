# Stage 46. One-loop superconformal Ward identities in four dimensions

[Rubric](../SCORE.md) · [N=4 inputs](../n4/README.md) · [Definitions](../n4/definitions.md)

**F2 moves from 2 to 3.** The remaining adjoint is derived on gauge cohomology in the flat interacting theory with constant rigid ghosts. In the unbarred direction of W2 its sign is $Q^\dagger=-S$. The barred direction has the opposite sign. The numerical matrices test this result in a fixed representative.

| Question | Calculation | Check |
|---|---|---|
| Which rigid breakings survive a one-loop action insertion? | [ACTION](ACTION.md) | [Clifford output](clifford.log) |
| Can the individual transformations close simultaneously? | [ALGEBRA](ALGEBRA.md) | [Cubic and weight checks](algebra.log) |
| Where does the logarithmic endpoint of the $K$ cochain enter? | [RADIAL](RADIAL.md) | Local homotopy at finite endpoint, separated shell estimate and independent $S,\bar S$ argument |
| How are both scalar primary norms fixed? | [SCALAR](SCALAR.md) | [Subtracted graphs](scalar.log) |
| How does $K_1$ act on $W_1,W_2$? | [MATRICES §1](MATRICES.md#1-mixed-special-conformal-insertion) | [Direct W2 replay](mixed_k.log) |
| Does the special-supercharge matrix agree with the two-point calculation? | [MATRICES §§2–3](MATRICES.md) | [All 24 Poincaré equations and nine radial entries](gram.log) |

Run with Python 3.13.2, NumPy 2.2.6 and SymPy 1.14.0.

~~~sh
python3 stage46/check.py
python3 stage46/check.py --graphs
python3 stage42/score.py
~~~

The first command reads the new W2 graph log. The second builds a private cache and repeats the mixed graphs. Both use the original W2 recorded scalar $K$, dilatations and supercharge kernels. These paths are fixed relative to this folder. No original machine paths are required. The matrix script leaves the two scalar primary norms symbolic to test independence of their values. The scheme-specific absolute numbers are in [scalar.log](scalar.log).

The action and adjoint proofs use the local anomaly and source framework, including the hypotheses on physical representatives, weight and real structure specified in each file. The BMHV conclusion here is by finite source comparison. The printed matrices are heat-regulated. The sector tests do not constitute an enumeration of every composite or a second full-profile evaluation.
