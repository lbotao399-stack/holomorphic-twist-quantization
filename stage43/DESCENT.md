# Polynomial restoration without a renormalizability bound

[Shift equation](SHIFT.md) · [Physical operators](OPERATORS.md) · [Weight check](tests/check_shift.py)

## 1. Point jets at zero supersymmetry ghost

Use $\mathrm{gh}$ for gauge ghost number including $\mathrm{gh}(w)=2$, before counting the commuting supersymmetry ghost $\xi^-$. On polynomials invariant under simultaneous constant gauge rotations, the classical degree-one part at $\xi^-=0$ of the tangent in [SHIFT §4](SHIFT.md) is
$$
 D_0^{(0)}=\{S_{\rm phys,BRST}+\chi_{w,\rm nm},-\}+i_w,\qquad
 \chi_{w,\rm nm}=\int d^4x\,(R_w\mathfrak c')_A B'^{\ddagger A}.
$$
Here $S_{\rm phys,BRST}$ contains the physical action and the gauge and nonminimal BV variations in unshifted coordinates. The square is $R_w$, hence zero on the stated algebra. Work with polynomial jets at a point, without integration by parts.

**Claim.** This complex has cohomology only at ghost number zero. There it is the invariant on-shell jet space. Setting $w=0$ induces an isomorphism in degree zero to ordinary gauge BRST cohomology on constant invariants.

**Proof.** Filter by the total number of factors of the undifferentiated $\mathfrak c$ and $w$, counting either once. All other coordinates have filtration zero. On the associated graded the first differential is
$$
 w^A\frac{\partial^L}{\partial\mathfrak c^A}+
 \left.\{S_{\rm phys,BRST},-\}\right|_{\mathfrak c^{(0)}=0}
$$
on the remaining variables, with all strictly positive derivatives of $\mathfrak c$ retained. In this formula $\mathfrak c^{(0)}$ denotes only the undifferentiated ordinary ghost. Indeed the ghost bracket is quadratic, and derivatives of that bracket either contain a bare ghost or two strictly differentiated ghosts. The term from $\chi_{w,\rm nm}$ raises the filtration. The homotopy on a monomial of positive count is
$$
 \frac{\mathfrak c^A\partial/\partial w^A}
 {\#\mathfrak c^{(0)}+\#w}.
$$
Its anticommutator with the first differential is the identity there. Both maps commute with constant rotations. Thus every positive filtration degree is acyclic. The degree-zero calculation is as follows.

1. Remove the nonminimal pairs and their duals by reversing each arrow and dividing the resulting derivation by the pair count.
2. Filter the remaining complex by antifield number. Count the ghost antifield twice. The part lowering this number sends field antifields to the Euler equations and the ghost antifield to the gauge Noether identity. One can select independent leading derivatives explicitly. Use the algebraic auxiliary equations, the first time derivative in each fermion equation, the second time derivative in each scalar equation and $\partial_0^2 V_i$ in the spatial gauge equations, $i=1,2,3$. In the time equation take only spatial prolongations of the Gauss constraint. Its linear part up to an overall sign is
$$
 \sum_{\substack{1\le i\le3\\\mathrm{spatial\ metric}}}
 (\partial_i\partial_0 V_i-\partial_i^2 V_0).
$$
Choose $\partial_1\partial_0 V_1$ and its spatial derivatives as pivots. These have no overlap with the spatial equations' time pivots. Every positive time derivative of the Gauss constraint is removed by the differentiated gauge identity, whose coefficient on the first time derivative is a unit. The corresponding dependent antifield jets are replaced by the images of the ghost-antifield jets. The free changes are triangular. Interactions are lower in differential order for canonical kinetic terms and a polynomial potential. For formal higher-derivative insertions invert the free changes successively in their coefficients. At each order this uses only finitely many derivatives. Gauge invariance supplies the deformed Noether relation with the same leading coefficient. The result is a polynomial Koszul resolution by pairs. Its homotopy reverses the pairs and divides by their positive count. No inverse differential operator occurs.
3. On shell use the fully symmetrized connection derivatives and their actual images, omitting the constant rotation. The leading images are
$$
 -\partial_{\mu_1}\cdots\partial_{\mu_k}\mathfrak c,\qquad k\ge1.
$$
The other directions in the connection jet are curvature derivatives. Indeed subtract the fully symmetric part. Each remaining difference interchanges a derivative slot with the connection slot, giving a curvature derivative plus lower products. Replace ordinary derivatives on covariant tensors by covariant derivatives in decreasing jet order. Bianchi identities and the covariant equations remove dependent curvature and matter jets. Equivalently the formal gauge transformation with unit constant term sets all symmetric connection jets to zero successively, by the same unit pivots. This is a slice also on shell, since the Euler ideal is gauge invariant. The remaining relative differential is zero there. The symmetric connection jets and their images contract as above.
4. Take invariants. Haar averaging is exact on each finite polynomial module and preserves the pairs. At $w=0$ the same calculation leaves the undifferentiated-ghost Lie algebra complex instead of the first contraction. It has no negative degrees and has the same invariant cohomology at degree zero. This proves the comparison in the stated degree. No vanishing of the higher **absolute** ghost cohomology was used.

The filtrations here can be implemented one coefficient at a time. Write $J_L$ for the Cartan weight of undotted rotations with $J_L(Q_-)=-1/2$. At fixed $\Delta_{\rm can}+J_L$, all jet factors except the undifferentiated ghost and $w$ have strictly positive weight, and the bare ghost is exterior. This bounds the negative ghost number. At fixed ghost number it also bounds the degree in $w$. First fix the monomial in dimensionful coefficients when applying the bound. In perturbation theory invert maps in the positive interaction parameters before increasing their orders. This avoids applying a dimension inequality to a negative-dimensional coefficient.

## 2. Integrated counterterms

Use the dimension and spin of a homogeneous **action** term in the fixed-ghost prescription. For ghost number $r$ its density satisfies
$$
 \Delta_{\rm can}+r/2=4,\qquad J_L-r/2=0 .
$$
The ghost $\xi^-$ has dimension $-1/2$ and $J_L=1/2$. The antifield of a field of dimension $d$ has dimension $4-d$ and opposite spin in the dual pairing. Thus both the gauge differential and $Q_-$ raise the first balance by $1/2$ and lower the second by $1/2$. The same holds for $i_w$. The lifted propagators obey the balances on physical slots, including the mixed line linear in $\xi^-$. The pole subtractions preserve the spin balance and the engineering degree with the assigned coupling dimensions. The shear and the triangular generator have balances $7/2,1/2$ as densities. Choose subtraction covariant under dotted rotations. Only the spin balance and dotted invariance will be needed for the following vanishing.

**Claim.** A translation-invariant, dotted-rotation-invariant integrated cocycle for $D_0^{(0)}$ of ghost number $r>0$ and $J_L=r/2$ has an invariant local primitive. The interactions may include formal Lorentz-scalar coefficients of negative dimension.

**Proof.** Use the horizontal exterior derivative $d$ on spacetime jets. At positive field arity the horizontal complex has no cohomology below form degree four. Polarize. On a slot of arity $N\ge1$ change the last momentum to the total momentum. Exterior multiplication by the four independent total momentum components is the Koszul cochain differential. Contract it below top degree by interior multiplication composed with differentiation in total momentum, divided on a monomial of momentum degree $m$ in those components and form degree $p$ by $m+4-p$. Restore the statistics by graded averaging. This proof leaves coefficients polynomial in $w$.

Starting with the four-form density, descend whenever $D_0^{(0)}$ of the current form is a divergence. At descent length $\ell$ its ghost number is $r+\ell$, form degree $4-\ell$, and total left weight including the form slots is $r/2$. The only obstruction to continuing is a **field-independent** horizontal class in the variation of that form. Its ghost number would be $r+\ell+1$ and it would be a polynomial in $w$ times a constant form. All couplings are ghostless Lorentz scalars. The dotted-invariant constant forms are the scalars in degrees zero and four, and the undotted spin-one summand in degree two. The first two have zero left weight. The only positive possibility is
$$
 4-\ell=2,\qquad r/2=1,\qquad r+\ell+1=5 .
$$
Every polynomial in $w$ has even ghost number. Thus this possibility is absent too. This checks the otherwise exceptional constant term produced by $i_w\mathfrak c=w$.

The bottom now closes on point jets in positive degree. By §1 it is exact. Subtract the derivative of its primitive one step up, and repeat. This supplies the integrated primitive. The contraction can be projected onto the required weights and averaged over the compact rotations. The argument concerns the restoration **counterterm**. An anomaly of total ghost number one would have a different balance. For example a ghost-one, spin-zero anomaly can descend to form degree zero with $1+4+1=6$, allowing a cubic in $w$.

## 3. Reconstructing the polynomial Ward family

Use the fixed solution from [SHIFT §4](SHIFT.md). Induct on loop order. At the classical endpoint every term has nonpositive ghost number before counting $\xi^-$. Suppose this holds through order $n-1$. A term of ghost number $j\le0$ is restored by multiplication by $(\xi^-)^{-j}$. At variable ghost the original linear inverse on the physical slots depends polynomially on $\xi^-$, as can be seen by inverting the ghost and gaugino block. Its only new entry is the mixed line. The sourced forest recursion, including its tangent inverse, therefore preserves polynomiality for those lower terms. In particular their breaking at order $n$ has ordinary ghost number at most one.

If $r>0$ is the highest ghost number in the order-$n$ counterterm, the degree $r+1$ equation at that order is
$$
 D_0^{(0)}(S_n)_{\mathrm{gh}=r}=0\quad\text{modulo }d.
$$
Section 2 gives a primitive of ghost number $r-1$. Use its negative times $\hbar^n$ as generator in the shifted flow. This removes the highest component. The remaining tree variation by $Q_-$ has ghost number $r-1$. Iterate downwards. Finiteness at a fixed perturbative coefficient follows from the bounds in §1 and the fixed action balances. In particular $w$ contributes one unit to $\Delta_{\rm can}+\mathrm{gh}/2$. The shifts with higher powers of $w$ have not been discarded. At each order they enter the next equation.

Put the restored powers into every vertex and the free inverse. Each ordinary ghost-number-$j$ part of the master equation now carries exactly $(\xi^-)^{1-j}$. The coefficient vanishes at one, so the entire polynomial vanishes. Finally evaluate $w=0$. The shift and its Hamiltonian drop out and no derivative with respect to $w$ was used in the equation. This is the original gauge and single-supercharge Ward family. A change to the full hatted interaction in Paper I uses [the finite source comparison](SOURCES.md) at **variable** $\xi^-$. Both maps are polynomial by the same recursion. Intermediate canonical generators at fixed ghost need not be polynomial in it.

The construction keeps the gauge representation fixed. It does not require division by the gauge coupling, a conserved $R$-current, a vanishing trace of a single Abelian generator, or an invariant finite jet cutoff.
