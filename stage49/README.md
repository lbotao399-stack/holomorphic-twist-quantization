# Stage 49. Local quantum twists of dynamical three-dimensional supergravity

[Compact matter and background supergravity](../stage48/README.md) · [Score](../SCORE.md)

The twisting parameter in gravity is a background for a commuting **local gauge ghost**. The calculation uses the gravitational Chern–Simons action with invertible background coframe. A twist of a rigid matter charge on a prescribed metric is a different operation.

| Calculation | Proof | Exact check |
|---|---|---|
| $\mathcal N=(2,0)$ Poincaré supergravity, including the two Abelian gauge fields | [Physical supersymmetry, pairing and translation classes](GRAVITY.md) | [All Jacobi and metric entries](supergravity.log) |
| Nonlinear field and dual-source map at all orders | [Ghost doublet and moving frame](GRAVITY.md#3-an-explicit-nonlinear-substitution) | [Constant Jacobian and residual differential](ghosts.log) |
| BMHV dimensional regularization on both sides | [Open line, Taylor coefficient at every cut and transport](QUANTUM.md) | [154,644 cut routings](cuts.log) |
| Bulk point operators in every degree | [Exterior algebra and contraction](QUANTUM.md#4-every-degree-of-perturbative-point-operators) | [Ranks](ghosts.log) |
| Single isotropic root in each of the seven extended anti-de Sitter series | [Cyclic elimination, table, projective exception](ADS.md) | [Defining matrices and root counts](ads.log) |
| Holomorphic currents in the chiral boundary condition | [Mode proof](ADS.md#5-chiral-boundary-operators) | [Exact rational ranks through mode weight four](boundary.log) |

The flat Poincaré twist leaves $[H,E]=E$, $[H,M_1]=-M_1$, $[E,M_1]=-4iZ$. The latter central term is required by invariance. The bulk theory is topological in a local parallel frame. Its holomorphic–topological presentation keeps the original holomorphic derivative. In the anti-de Sitter case the boundary result concerns the universal current algebra with the first boundary condition of HMS. No asymptotic Hamiltonian reduction, compact level convention or claim about higher-dimensional supergravity is implicit.

Run with Python 3.13.2 and SymPy 1.14.0.

~~~sh
python3 stage49/check.py
~~~

The cut script enumerates labelled simple bridgeless graphs at fixed ordered valence sectors up to three loops. It checks a null vector for each routing and exact top determinants on the sample specified in the code. The all-order argument is in [QUANTUM §2](QUANTUM.md#2-a-cut-cannot-produce-a-local-correction). This stage makes no additional score change.
