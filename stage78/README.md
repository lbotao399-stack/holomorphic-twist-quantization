# Local effective interactions and their composite operators

[Off-shell projection](PROJECTOR.md) · [All density relations](RELATIONS.md) · [All-loop source change](TRANSPORT.md) · [Tests](check.log)

**Input.** Local scalar superspace integrands polynomial in the covariant tensor jets of four-dimensional off-shell $\mathcal N=1$ chiral and vector multiplets. Take a compact gauge group and no explicit superspace coordinates. Work at fixed formal coupling order around the [massless free complex](../stage42/eft/REDUCTION.md). The quantum comparison uses its anomaly condition and the [restored single-supercharge prescription](../stage43/SHIFT.md).

**Calculation.**

1. For an antichiral scalar solve the two spinor equations in increasing tensor degree. [The inverse](PROJECTOR.md#3-the-scalar-inverse) gives an explicit $K^\dagger$ with
$$
 \bar W=\bar W(\bar\Phi,\bar{\mathcal W}_{\dot a})+\tfrac14\nabla^2 K^\dagger.
$$
2. Among invariant scalar polynomials in the bottom components of $\bar\Phi,\bar{\mathcal W}_{\dot a}$, the whole projector kernel is the invariant scalar part of
$$
 (g\bar\phi_J(t_A)^J{}_I\bar\lambda_{\dot a}{}^A,\
   g C^A{}_{BC}\bar\lambda_{\dot a}{}^B\bar\lambda_{\dot b}{}^C).
$$
This holds for densities before spacetime integration or field equations. [The two primitives](RELATIONS.md#1-the-exact-ideal) keep the factor $g$.
3. Integrate the projector into full superspace. Apply [the physical half-superspace variation](../stage43/EXTENSIONS.md#1-full-superspace-and-chiral-vertices) to full and chiral terms. For the ordinary antichiral polynomial calculate the [retained charge](../stage43/EXTENSIONS.md#3-all-degrees-in-the-kinetic-function). Moving an ideal term from this charge to the source gives [the finite, loop-dependent change](TRANSPORT.md#2-compute-the-finite-change-on-point-operators). This supplies the equivalence between different choices made in step 1.
4. In BMHV retain the continued master and source defects at every change of variables. For fixed counterterms use [the sourced comparison](../stage43/SOURCES.md). The all-loop formulas here give matched coefficients.

**Run.**

```sh
python3 -B research.py check 78
python3 -B stage78/source.py --full | diff -u stage78/full.log -
```

[components.py](components.py) checks the two linear chiral variations. [jets.py](jets.py) checks their independent jet coordinates through order ten. [projector.py](projector.py) solves the scalar kernel by linear algebra and compares its 85 directions with the inverse formula. [source.py](source.py) checks the finite change, inverse and commutator. The [longer run](full.log) reaches six loops for the charged generator, five for the charged commutator and three for the nonabelian one.

In [flow.py](flow.py), pass structure constants with $g$, representation matrices with $ig$, and the monomial dictionary of an odd invariant $G$ with differentiated ghosts only. Jet letters have species, component and two derivative counts. `Flow(C,rho,G).P` gives the induced density, `R(n,word)` the generator, and `transport(n,{word:1},t)` the coefficient of the finite change. Restore $(32\pi^2)^{-n}$ in both operations. The [charged example](TRANSPORT.md#3-all-derivative-distributions-for-a-charged-pair) extracts common powers of $ig$ in addition.

No points added to the rubric. The results strengthen the effective-theory and source comparison.
