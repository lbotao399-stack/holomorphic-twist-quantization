# Physical supersymmetry before choosing a charge

[Physical fields](PHYSICAL.md) · [Dimensional prescription](BMHV.md) · [Translation calculation](ward.py) · [Output](ward.log)

**Claim.** The flat perturbative theory of §1 of [PHYSICAL](PHYSICAL.md) with compact gauge group, nondegenerate Chern–Simons form, chiral charges $R=1/2$ and invariant quartic $W$ admits a local master equation for the entire three-dimensional $\mathcal N=2$ supertranslation algebra. This includes the indicated subalgebra of ABJM for every rank. Work at zero background flavour and R connections and in the trivial flux sector. The claim is about infinitesimal Ward identities. The integral choice of levels under large gauge transformations is separate.

## 1. The gauge resolution

Use right antifields and constant commuting supersymmetry ghosts. The classical off-shell starting action is the standard $\mathcal N=2$ vector and chiral action. Its supertranslation algebra is [CDG (2.1)](https://arxiv.org/pdf/2005.00083#page=13). One construction of the classical BV lift starts with the ordinary four-dimensional off-shell transformations and sets the fourth derivative to zero, with the fourth connection component the real adjoint scalar. The commutator on a covariant field is a covariant translation. The omitted covariant derivative is a gauge transformation by the scalar. On a connection use
$$
 b^\nu F_{\nu\mu}=b^\nu\partial_\nu A_\mu-D_\mu(b^\nu A_\nu)
$$
for the constant translation bilinear $b$ of the two spinors, including the reduced direction. Add the opposite field-dependent gauge parameter to the variation of the gauge ghost. The mixed terms cancel by gauge covariance. The remaining three-spinor term vanishes by the symmetric Pauli identity, or directly by writing $b_{\alpha\dot\alpha}$ as the dyad of the two commuting spinors and contracting a repeated spinor with the antisymmetric spin form. This off-shell lift is independent of the kinetic term for the vector. The Chern–Simons completion (2.1) of ABJM is invariant, and the chiral integrals and D-term are superspace top components.

Add $i_w\mathbf c=w$ on the undifferentiated gauge ghost, with $w$ a constant even adjoint of ghost number two. Use the nonminimal compensator $(R_w\text{antighost})\text{multiplier}^\ddagger$ of [Stage 43](../stage43/SHIFT.md#1-the-curvature-of-the-shifted-equation). Work on simultaneous constant invariants. The square before restriction is the constant transformation $R_w$. The new bilinear in the variation of the gauge ghost contains no gauge ghost, so its shift derivative vanishes. Always compute this equation on the full physical variables before restricting the rigid ghosts.

At zero rigid ghosts the resulting point-jet complex has cohomology in gauge degree zero only. Here is the reduction specialized to this kinetic term.

* Filter by the count of $\mathbf c$ without derivatives and $w$. On the leading terms they pair by $i_w$, with homotopy $\mathbf c^A\partial/\partial w^A$ divided by the positive count. The nonminimal variables pair separately.
* At the linear equations the two algebraic vector auxiliaries $D,\sigma$ pair by the invertible level matrix. Both gaugino equations are also algebraic with that matrix. Remove the chiral auxiliaries. Use the kinetic scalar equation to solve for the second time derivative, and the free Dirac equation for the first time derivative. Keep their differential prolongations. The three curvature components of the gauge potential are set to zero by the Chern–Simons equation. For each spatial index $i=1,2$ use $\partial_t A_i$ and all derivatives as pivots. In the spatial curvature use $\partial_1 A_2$ and its **spatial** derivatives. The identity $\partial_t F_{12}-\partial_1 F_{t2}+\partial_2 F_{t1}=0$ at linear order accounts for exactly the omitted prolongations. The corresponding antifield combinations pair with the ghost antifield jets. The pair reversal on the independent equations and antifields, divided by the positive count, contracts this resolution.
* Fully symmetric connection jets pair with the positive gauge-ghost derivatives. On shell only the matter solution jets remain. Take invariants on them. Haar averaging commutes with the differential. With interactions the same equations are triangular in field degree. Replace the curvature by its gauge-current value, and the linear identities by the gauge Noether identity. The highest time derivative of the Gauss equation still has a unit coefficient in this identity. Inverting the leading changes recursively therefore gives the interacting result. In the ordinary unshifted complex the undifferentiated ghost can have positive cohomology, but it does not change degree zero.

The Chern–Simons coupling is kept nonzero in this calculation. No division by the chiral potential is used. In every homogeneous step the remaining on-shell matter jets satisfy
$$
 |R|\le\Delta_{\rm can}.
$$
Indeed each scalar has absolute charge $1/2$ and dimension $1/2$, each spinor has absolute charge $1/2$ and dimension one, and derivatives add dimension only.

## 2. The relevant supertranslation cohomology

Let $x,y$ denote the components of the commuting ghost multiplying $\bar Q_+,\bar Q_-$ and $u,v$ those multiplying $Q_+,Q_-$. The former have $R=-1$, the latter $R=1$. They have dimension $-1/2$ and ghost number one. The exterior translation ghosts $a^{\bar z},a^t,a^z$ have dimension $-1$, ghost number one and zero $R$. The differential of a translation ghost is minus the corresponding coefficient in the square, so in the order displayed it is
$$
 2i xu,\qquad -i(xv+yu),\qquad -2i yv.
$$
These are [CDG (2.1)](https://arxiv.org/pdf/2005.00083#page=13), with no rescaling of the physical charges.

Filter the point differential by the commuting ghost count plus twice the translation count. At weight zero it is the sum of the gauge resolution of §1 and the above differential on the translation ghosts. The latter is the Koszul differential on three quadratic polynomials, meaning exterior deletion with multiplication by the corresponding polynomial. Compute its ranks after removing the three nonzero scalar factors in the matrices only. We need total ghost number four, engineering dimension zero and $R=0$.

* At translation degree zero one divides the polynomials by $(xu,xv+yu,yv)$. Every mixed monomial of degree at least three vanishes. Indeed $xv=-yu$, and multiplying this mixed class by any one variable gives zero. The surviving degree-four monomials have pure chirality and absolute charge four.
* At degree one, coefficients have polynomial degree three. The map by the three quadrics has domain dimension $3\binom63=60$. In degree five its image has dimension $\binom83-12=44$ by the preceding calculation. The kernel has dimension 16. In it the degree-one boundaries from translation degree two have dimension 12. In fact a triple with zero cross product against $(xu,xv+yu,yv)$ is a polynomial multiple of that triple, since their greatest common divisor is one. There is no such multiple with linear coefficients. The four remaining cycles are
$$
 x(y^2,-xy,x^2),\quad y(y^2,-xy,x^2),\quad
 u(v^2,-uv,u^2),\quad v(v^2,-uv,u^2).
$$
They are independent modulo boundaries, since a boundary at degree one is mixed. They have absolute charge three.
* At translation degree two the coefficient degree is two. The cross-product calculation leaves the single triple itself, the boundary of the product of the three translation ghosts. At translation degree three multiplication by the triple is injective.

For translation degrees zero and one the matter dimension required is respectively $2,5/2$, smaller than $4,3$ respectively. Section 1 precludes a compensating matter charge. The leading cohomology therefore vanishes in this entire bidegree. The higher terms of the point differential cannot create a class. To construct a primitive subtract the leading primitive, then treat the next weight. At fixed ghost number and dimension the filtration ends. For instance $\Delta_{\rm can}+3\,\mathrm{gh}/4$ is positive on the commuting ghosts, gauge ghost, shift, chiral and vector multiplet fields and antifields. The exterior translations are bounded separately. Use dimension one for the antighost and multiplier in the Chern–Simons Landau gauge.

## 3. Descent and restoration

Apply the local Wick subtraction construction of [BMHV](BMHV.md). Suppose the integrated equation holds through order $n-1$ in $\hbar$. Its order-$n$ residual of ghost number one, dimension three and zero $R$ is closed under the classical shifted differential modulo a divergence, by the square identity. Rigid rotations and the constant phase symmetry preserve the vertices and are enforced in the subtractions. Perturbative constant R transformations require no Ward identity with a local background R connection.

Multiply the density by $a^{\bar z}a^t a^z$ and complete it downwards in translation degree. On a positive-field coefficient use the horizontal contraction of [Stage 43](../stage43/DESCENT.md#2-integrated-counterterms), now with denominator $m+3-p$ for total momentum degree $m$ and horizontal form degree $p<3$. The last unsolved coefficient at each step is horizontally closed by the previous one. A possible field-independent obstruction has total ghost number five and dimension zero. No spinor or translation ghost can occur because their dimensions are negative and all couplings are dimensionless. Powers of $w$ have even ghost number. Thus every such obstruction is zero. The polynomial is now a point cocycle in precisely the sector of §2.

Take the coefficient of $a^{\bar z}a^t a^z$ in the point primitive. It is an integrated primitive because horizontal differentiation at the top is a divergence. Subtract it at order $n$. This proves the induction and gives a polynomial rigid-ghost family. Translation and constant rotations are restored with their Hamiltonians as in [Stage 43](../stage43/FULL.md#4-detecting-all-constants-and-constructing-the-primitive). Set $w=0$ for the ordinary Ward identity. Differentiate at **zero** rigid ghost to obtain the physical supercharge. Its local-current normalization follows by extracting the test momentum as in [OPERATORS §1](../stage43/OPERATORS.md#1-two-expansions), in three dimensions.

The proof permits the invariant changes of the action matched in [MATCHING](MATCHING.md). It proves neither an identity for local $\mathcal N=6$ backgrounds nor the absence of parity anomalies at arbitrary compact levels.
