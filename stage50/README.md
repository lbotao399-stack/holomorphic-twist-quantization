# Stage 50. Four-dimensional dynamical supergravity in BMHV

[Three-dimensional supergravity](../stage49/README.md) · [Gauge and matter operators](../stage43/README.md) · [Score](../SCORE.md)

**Theorem in the local perturbative theory.** Pure massless old minimal four-dimensional $\mathcal N=1$ supergravity without gauged R admits a formal flat-background BMHV quantization. At the constant chiral value of the local supersymmetry ghost, its BV theory with local sources is equivalent by local changes of fields, gauge and subtraction, and elimination of contractible pairs, to the holomorphic cotangent theory of vector fields preserving a volume form on the complex two-plane. The volume condition is resolved by a scalar. In this resolution there is a nonzero triangle and an explicit restoring vertex. The bare physical and holomorphic subtraction prescriptions are not identified.

| Step | Derivation | Independent calculation within this stage |
|---|---|---|
| 1 | [Physical action, shifted ghost, Bianchi coefficients, Euler resolution](PHYSICAL.md) | [Pauli matrices and jet ranks](spin.log) |
| 2 | [Nonlinear reduction of every curvature jet and the residual Lorentz ghost](JETS.md) | [Graded products](jets.log) |
| 3 | [Local superfields and parent equations with the coframe background](PARENT.md) | [Projection and chain checks](pages.log) |
| 4 | [Symplectic splitting and Planck normalization](PAIRING.md) | [Einstein Hessian at two null polarizations](null.log) |
| 5 | [Untwisted BMHV inverse, Ward defects, power counting and restoration](BMHV.md) | [Gravitino and sterile symbols](symbols.log) |
| 6 | [Existence, uniqueness in the physical loop weights, transport and source map](QUANTUM.md) | [Zero-momentum kernel](torsion.log) |
| 7 | [Directed triangle and counterterm](TRIANGLE.md) | [All component signs](cut_signs.log) and [integrals](triangle.log) |
| 8 | [All loop coefficients on point words](FANS.md) | [Executable differential](fans.py) and [mixed squares](check_fans.log) |
| 9 | [An infinite family of first obstructions and a completed cycle](PAGES.md) | [Actual small matrices](pages.log) and [polynomial certificates](all_powers.log) |

Work with unscaled derivative jets and the formal fluctuation and loop completions. The physical input is [Brandt (5.2)](https://arxiv.org/pdf/hep-th/9609192#page=23). The numerical discrepancy in Table C.3 is resolved directly in [PHYSICAL §2](PHYSICAL.md#2-a-source-coefficient-that-needs-checking). The quantum proof uses the local BRST classification, local parent reduction, and the [source recursion](../stage43/SOURCES.md). It concerns compactly tested local coefficients near an invertible coframe. There is no global path integral, new-minimal claim, or nonrenormalization claim for the untwisted action. The exceptional seventh power in step 9 has zero first differential. [Stage 53](../stage53/README.md) computes its nonzero second differential and proves that only power zero lifts.

Run with Python 3.13.2 and SymPy 1.14.0 from the repository root. Only [the ordered moments](../stage42/eft/period.py) are imported from another stage.

~~~sh
python3 stage50/check.py
~~~

This stage adds no score to a row already counted. The calculations are part of the research branch, with no paper changes.
