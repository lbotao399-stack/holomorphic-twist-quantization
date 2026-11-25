# $\mathcal N=4$ super Yang–Mills as an $\mathcal N=1$ theory

$\mathcal N=4$ super Yang–Mills is the $\mathcal N=1$ vector multiplet with three adjoint chiral multiplets $\Phi_i$ and superpotential $g\operatorname{tr}\Phi_1[\Phi_2,\Phi_3]$. Only the $\mathcal N=1$ subalgebra is realized off shell. Any single supercharge can be placed in such a subalgebra, so the cohomology of one supercharge — the $\tfrac1{16}$-BPS problem — is a holomorphic-twist question of the kind treated in Stages 1–6. Conventions of Stage 1, $\xi_0=(1,0)$.

## 1. The action

The free part is the vector complex plus three copies of the chiral complex, so every free-level result of Stages 1–3 applies as it stands. The interaction was written with unknown coefficients:

- fifteen matter–gauge structures: the cubic master equation has a one-dimensional solution space;
- the quartic master equation, on all terms with a matter antifield, fixes their normalization relative to the gauge sector to $1$;
- the chiral and antichiral superpotential vertices: each fixed up to its coupling.

With $D_\mu=\partial_\mu+[V_\mu,\cdot\,]$ the solution is the covariantization of the free chiral action and of its supersymmetry source terms, together with

$$
\operatorname{tr}\Big[-i\,\bar F^+[\xi\lambda,\bar\phi]+i\,\bar\phi[\lambda,\psi]+2i\,\phi[\bar\lambda,\bar\psi]-i\,D[\bar\phi,\phi]+\Phi^+[\Phi,c]\Big]
$$

per flavour, and $g\,\epsilon^{ijk}\operatorname{tr}(F_i\phi_j\phi_k+\phi_i\psi_j\psi_k)$ with its antichiral counterpart. The full cubic master equation holds.

## 2. The reduced theory

Restricting the gauge-fixed cubic interaction to the holomorphic fields gives exactly three families of vertices:

| family | components present | flavour |
|---|---|---|
| $\langle B,[A,A]\rangle$ | $B^{2,2}cc$, $B^{2,1}cA^{0,1}$, $B^{2,0}A^{0,1}A^{0,1}$, $B^{2,0}cA^{0,2}$ | — |
| $\langle\beta^i,[A,\gamma_i]\rangle$ | all six with form degrees adding to $(2,2)$: $\beta^{2,2}c\gamma^{0,0}$, $\beta^{2,1}c\gamma^{0,1}$, $\beta^{2,0}c\gamma^{0,2}$, $\beta^{2,1}A^{0,1}\gamma^{0,0}$, $\beta^{2,0}A^{0,1}\gamma^{0,1}$, $\beta^{2,0}A^{0,2}\gamma^{0,0}$ | diagonal |
| $\bar g\,\epsilon^{ijk}\operatorname{tr}(\gamma_i\gamma_j\gamma_k)$ | $\gamma^{0,0}\gamma^{0,0}\gamma^{0,2}$, $\gamma^{0,0}\gamma^{0,1}\gamma^{0,1}$ | three distinct |

The chiral superpotential restricts to zero. No other type occurs: no vertex joins a $B$ of the gauge sector to matter, and none has two $\beta$'s. The reduced vertex is closed under the twisted differential and satisfies Jacobi on the colour-ordered four-point sector.

So the classical limit of the pushforward is holomorphic BF theory coupled to three adjoint $\beta\gamma$ systems with potential $\bar g\,\epsilon^{ijk}\operatorname{tr}\gamma_i\gamma_j\gamma_k$. This is the theory identified in the literature as the holomorphic twist of $\mathcal N=4$, holomorphic Chern–Simons theory on $\mathbb C^{2|3}$ (Costello, *Notes on supersymmetric and holomorphic field theories in dimensions 2 and 4*; Elliott–Safronov–Williams; Saberi–Williams); I have checked the field content, the vertices and Jacobi, not the identification with a single superfield.

*Higher vertices.* The weight count of Stage 4 extends with $R(\Phi_i)=\tfrac23$: $w(A)=1$, $w(\gamma)=\tfrac43$, $w(\beta)=\tfrac53$, $w(B)=2$, and a vertex needs total weight four with a non-negative number of derivatives. Arity five is impossible; arity four allows only $A^4$, which the rotation charge excludes as before. This is the argument; the reduced quartic vertex with matter was not computed separately.

## 3. The chain for $\mathcal N=4$

Steps 1–4 of *Super Yang–Mills to holomorphic BF* apply with matter: their hypotheses concern the free complexes only. So, given an equivariant quantization for the one supercharge, "quantize then twist" yields a quantization of the reduced theory of §2 in the gauge $\bar\partial^*$.

Uniqueness is not established for this theory. The deformation complex now contains matter, and the superpotential can be deformed: marginal cubics $h^{ijk}\operatorname{tr}\gamma_i\gamma_j\gamma_k$ are closed, so $H^0\ne0$ unless the $SU(3)$ flavour symmetry is imposed. With it, rescaling $\gamma$ against $\beta$ makes the surviving coefficient exact, as for the BF action in Stage 5; I expect $H^0=0$ in that sector but have not computed it.

The gauge anomaly vanishes for adjoint matter; by Stage 6 the relevant coefficient is that of the full multiplet, three times the naive one.

## 4. Bridge to the on-shell formulation

Your $\mathcal N=4$ volumes work on shell, with terms quadratic in antifields. The link is the ultralocal pushforward of Stage 3, applied to the *untwisted* theory.

**Lemma.** In the untwisted free complexes, the auxiliary coordinates $\{F,\bar F,F^+,\bar F^+\}$ of a chiral multiplet, and $\{D,D^+\}$ of a vector multiplet in Lorenz–Feynman gauge, form a block that neither the free differential nor the gauge fixing operator mixes with the rest, and on which $G=q^2h$ with $h$ a constant contracting homotopy.

Hence that gauge is a split gauge for the splitting "on-shell fields $\oplus$ auxiliaries", and $Z_{\rm on}[L]=R\,e^{\hbar\kappa_L\partial_h}Z[L]$ is an exact map from off-shell to on-shell effective families at every scale. The rigid ghosts enter as vertices: the linear supercharge has auxiliary legs, and contracting two of its source terms through the auxiliary propagator produces the terms quadratic in antifields. In the half-supersymmetric gauge the block for $D$ is not split, because there $D$ plays the role of the multiplier; the elimination must be done in Lorenz–Feynman gauge.

Consequence for the open point in *Tadpoles and two-point functions* ("the full finite master equation at unrestricted rigid ghosts remains open"): for the four supercharges of an $\mathcal N=1$ subalgebra, the on-shell master equation follows from the off-shell one by this map. For the other twelve it does not, since they are not realized off shell in this formulation.

## Checks

| File | What |
|---|---|
| `check_n4.py` | free part against Stage 1; solution spaces of dimension one; relative normalization; cubic master equation; reduced vertex types; closure and Jacobi |
| `check_aux.py` | the Lemma, for the chiral multiplet and for the vector multiplet in both gauges |

## Proof boundary

Established: the action and its coefficients; the reduced cubic vertex and its consistency; the Lemma; the applicability of the chain.

Not established here:

- uniqueness of the quantization of the reduced theory, i.e. the deformation complex with matter;
- the reduced quartic vertex with matter, beyond the weight argument;
- the identification with holomorphic Chern–Simons theory on $\mathbb C^{2|3}$ as a single superfield, and the action of the remaining supercharges on it;
- anything about the twelve supercharges outside the $\mathcal N=1$ subalgebra, the superconformal ghosts, or loop computations in $\mathcal N=4$;
- nonperturbative effects.
