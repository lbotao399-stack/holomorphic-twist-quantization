# Quantum comparison for pure old minimal supergravity

[Untwisted BMHV restoration](BMHV.md) · [Canonical reduction](PAIRING.md) · [Rank tests](torsion.log)

## 1. The two potential quantum rows

Use the massless, flat, homogeneous prescription of [BMHV §3](BMHV.md#3-action-and-insertion-power-counting). Let $L>0$ be the total loop order. Examine translation-invariant integrated densities of degree $g=0$ (action difference) or $g=1$ (master-equation breaking), where degree is ghost number minus R weight. Retain dotted rotations and the other two weights of [PAIRING §1](PAIRING.md#1-possible-local-forms). The density dimension including half the R weight is $2+2L$ and the doubled undotted spin minus R weight is zero. The Planck power $M_{\rm Pl}^{2-2L}$ has been stripped.

We first prove that the **integrated cohomology is zero in both cases**. Filter in field number, so that the leading differential is the linear part of [PARENT §1](PARENT.md#1-explicit-holomorphic-theory). Compute its antiholomorphic part first. In a polarization with $r$ ordered fields, quotient their momenta by the two total plus and two total minus momenta. The differential on exterior component symbols is contraction with the minus momenta. Express the last minus momentum through the others. The remaining $2(r-1)$ independent components give the polynomial Koszul complex. Its contraction differentiates in these variables, wedges their symbols, and divides by the sum of polynomial and exterior degrees in the paired variables. Thus representatives are products of plus jets in a common exterior component of degree $j=0,1,2$. In particular the surviving symbols are the sums of the corresponding exterior symbols of all slots. Integration by parts in the two holomorphic directions remains. The holomorphic linear equations are still imposed. The two calculations can be separated since the latter differential acts on the internal slots and plus momenta only.

Let $N_c,N_b,N_n$ count the indicated fields, with arbitrary $h$ slots, and let $d_+$ count plus derivatives. The three equations are
$$
 g=N_c+N_n-j,\qquad
 2+2L=-N_c+N_b+j+d_+,\qquad
 0=-N_c+3N_b+2N_n-j+d_+.
$$
Eliminating gives
$$
 N_c=N_b+1+L+g,\quad
 j=N_b+N_n+1+L,\quad
 d_+=2+2L+g-N_b-N_n .
$$
Hence $L=1$, $N_b=N_n=0$, $j=2$. The only rows are $N_c=2,d_+=4$ and $N_c=3,d_+=5$. Vacuum terms have been divided out. The absence of dual slots reduces the remaining differential to
$$
 h\longmapsto \partial_{\dot\alpha}c^{\dot\alpha},\qquad c\longmapsto0.
$$

## 2. Total momentum and the zero-momentum kernel

For one slot write $p=(p_1,p_2)$ for its plus momentum and $\mathbb C[p]$ for its polynomial ring. The preceding two-term complex resolves the ideal $(p_1,p_2)$ by
$$
 0\longrightarrow\mathbb C[p]
 \xrightarrow{(p_1,p_2)^{\mathsf T}}\mathbb C[p]^2
 \xrightarrow{(-p_2,p_1)} (p_1,p_2)\longrightarrow0.
$$
In particular the image of a vector symbol has one extra momentum. For $r$ distinct ordered slots tensor the resolutions over $\mathbb C$. In the full polynomial ring $R$ of the $2r$ independent components this resolves the product $M$ of the ideals of the individual slots. The product equals their intersection because it consists of the monomials involving every slot. Denote by $P_1,P_2$ the two total momenta. Imposing integration by parts on this free resolution computes the homology of the two-generator Koszul complex on $P_1,P_2$ with coefficients in $M$. This follows by taking the tensor product of the two free resolutions and reducing in either order.

For $r\ge2$ the top homology vanishes by injectivity of multiplication by $P_1$. A first syzygy in $R$ has entries $(-P_2 f,P_1 f)$ because the two total momenta are relatively prime. If both entries belong to $M$, set the two coordinates of any given slot to zero. The remaining total momentum is still a nonzero polynomial, forcing $f$ to vanish there. Thus $f$ lies in every slot ideal and belongs to $M$. There is no higher homology. Consequently all classes are represented with **every** slot a $c$ and $r=N_c$. This removes arbitrary powers and derivatives of $h$.

The surviving space $M/(P_1,P_2)M$ need not inject into $R/(P_1,P_2)R$. To justify the evaluation of momenta we check the kernel. It is first Koszul homology on $R/M$, by the exact sequence with $M$ and $R$. Resolve $R/M$ by the alternating restriction complex of the coordinate planes on which at least one entire slot vanishes. Its term in cochain degree $j$ is the direct sum of polynomial rings obtained by setting $j+1$ slots to zero. Exactness follows monomial by monomial from the augmented simplex on the missing slots. On every summand except the last, $P_1,P_2$ are independent linear coordinates, so positive Koszul homology vanishes. In the last cochain degree $r-1$ the ring is $\mathbb C$. Its two-generator homology has homological degrees at most two. Total homological degree is the Koszul degree minus the restriction degree. The only possible kernel at $r\ge2$ therefore occurs for $r=2$ at Koszul degree two, internal polynomial degree two. In that degree the determinant of the two momenta gives an actual kernel element. This checks that specialization alone would have failed in a lower degree.

* For $g=0$ we have $r=2$ and polynomial degree $4+2=6$. The kernel is absent. After imposing total momentum there is a single doublet. No positive-degree scalar is invariant under dotted $\mathrm{SL}_2$, which acts transitively on the nonzero doublets.
* For $g=1$ we have $r=3$ and degree $5+3=8$. The two remaining doublets have just their determinant as polynomial invariant. On the dense set where they are independent, two matrices of the same determinant differ by a left $\mathrm{SL}_2$ transformation. Evaluation at a diagonal matrix with entries $1,t$ proves polynomial dependence on the determinant. Degree eight gives its fourth power, symmetric under exchange of the first two slots. The three $c$ slots are odd, so their alternating projection vanishes.

Taking invariants and projecting the ordered slots to their statistics are exact over $\mathbb C$. Removing a leading exact term using the full differential raises the remaining field arity. The series converges in the formal fluctuation topology. This proves the assertion in §1. [torsion.py](torsion.py) computes the ideal, divergence and specialized-image ranks separately, including the nonzero degree-two control.

## 3. Direct quantization and gauge comparison

The holomorphic system has the cotangent Hamiltonian in [PAIRING §2](PAIRING.md#2-rigidity-of-the-two-remaining-rows) times $M_{\rm Pl}^2$. Use the contraction of $-\bar\partial$ by its signed metric adjoint over the positive scalar Dolbeault Laplacian. The internal arrows $h\mapsto\partial_{\dot\alpha}c^{\dot\alpha}$ and $b_{\dot\alpha}\mapsto\partial_{\dot\alpha}n$ anticommute with it by exterior parity. Thus it is a contraction of the full linear differential, pairing the two cotangent blocks with $M_{\rm Pl}^{-2}$. Continue the denominator using the same ratio of the physical Laplacian to $\bar p^2$, with $\bar p^2$ replaced by $p^2$. The missing contact is $-\hat p^2/p^2$. For an explicit realization use the tensor product with the sterile exterior differential as in [Stage 49 §1](../stage49/QUANTUM.md#1-continue-the-actual-cotangent-propagator) with the Dolbeault differential on the physical slots. Keep the internal arrows with the graded tensor sign. They are odd and anticommute with both contractions. No alternating tensor is continued to nonphysical dimension.

Every first breaking in this direct calculation vanishes in cohomology by $g=1$ of §2. To compute a restoring vertex use the primitive given by the ordered polynomial resolution, or solve the homogeneous finite linear system at the current arity, and subtract it. The filtration proof guarantees consistency. Every difference of two such solutions at the next unmatched loop order is exact by $g=0$. Flow by minus its primitive using the tangent of the master field. The square identity transports the solution. This proves existence and uniqueness **up to local quantum canonical transformations** in the stated weights. It does not require individual unrenormalized triangle graphs to vanish.

Here are the steps identifying the shifted physical prescription with a direct solution.

1. Transport the constant and polynomial linear canonical maps of [PAIRING §4](PAIRING.md#4-local-symplectic-splitting) on both fields and free kernels. A triangular derivative map has a polynomial inverse. Differences of hatted lifts enter the local comparison of [Stage 43 §2](../stage43/SOURCES.md#2-local-master-field-from-separated-tests). For a nonlinear canonical map tangent to identity use the formal Hamiltonian flows in increasing arity. The generator exists by contracting the closed field-space one-form of its symplectic vector field with field scaling. At the quantum level the tangent of $D_{\rm loc}$ on this generator gives the flow, including its contact terms. At tree order it is the original BV Hamiltonian flow. The recursive solution is finite at fixed arity and loop order. Applying the same vector field with arbitrary test-source parameters transports their contacts.
2. Interpolate the physical Gaussian contraction $h_0$ and the direct one plus the free pair reversal $h_1$ after the linear change. In using a nonminimal sector transport it too and put it in the acyclic summand. For the physical linear differential $Q$ let $h=(1-t)h_0+t h_1$ and set
$$
 h_t=h Q h,\qquad \widetilde h=h_t+dt\,h_t\partial_t h_t .
$$
The contraction identity $Qh+hQ=1$ gives complementary projectors $Qh,hQ$. Thus $h_t^2=0$ and $Qh_t+h_t Q=1$. Differentiating gives $[Q,h_t\partial_t h_t]=\partial_t h_t$. This proves the family identity including the one-form and preserves the required transpose symmetry as in [Stage 47 §3](../stage47/BMHV.md#3-transport-of-the-gauge). The choice of acyclic reversal may be made on a Lagrangian complement to the linear image of $Q$ in the acyclic summand, using its constant paired normal form.
3. All these physical symbols are rational over powers of $\bar p^2$. For the infrared bound an entry on two slots of adjusted dimensions $d_1,d_2$ has degree $d_1+d_2-2$, also for the one-form coefficient. In the physical gauge the only slots of adjusted dimension $-1$ are $C^\mu,\bar\xi$ with adjusted ghost degrees one and two. All remaining slots have adjusted dimension at least zero, including duals and nonminimal fields. Two dimension-$-1$ slots cannot pair since the total degree on paired slots is zero for the ordinary kernel and one for the one-form kernel. This remains true in the transported homogeneous basis. Each entry has degree greater than $-4$, so its Euclidean symbol is locally integrable at zero. Use compact tests throughout. At high momentum the finite scaling degrees give Taylor forests. The family proof of [Stage 45 §2](../stage45/GAUGE.md#2-graph-formula-on-every-column-before-any-projection) gives the local transport from one gauge to the other. Equivalently use physical full pairings in that proof, where the family commutator gives the canonical delta and no one-form delta. At each endpoint compare the subtractions with the BMHV prescription having that same physical kernel. No continuation of a physical supersymmetry identity to an evanescent direction is assumed.
4. At the direct endpoint adjoin the free acyclic pairs with no interacting vertices. They contribute only a divided-out Gaussian. For the pulled physical solution, at the first unmatched loop order the difference is a closed integrated density in the same weights. Remove terms involving the pairs by their contraction, then apply §2 to the remaining density. Lift the primitive to the full direct system and use the local quantum flow to remove that order. Repeat. This is the comparison of actions. In particular none of the invariant higher-curvature choices allowed before twisting supplies a new essential coupling in these loop weights after twisting.

## 4. Composite operators in every degree

For the fixed untwisted BMHV prescription, let $\mathcal V$ be the restored bulk interaction, including its loop coefficients. For any point insertion $\mathcal O$ coupled to a compact test $J$, the physical coefficient is
$$
 s_L\mathcal O
 =[\hbar^L J]\,D_{\rm loc}(\mathcal V+J\mathcal O).
$$
In this formula extract a single test after integrating its derivatives onto the operator. The contraction and subtractions are those of [BMHV §2](BMHV.md#2-local-sterile-continuation), with the inverse tree dressing and lower insertions of [Stage 43 §4](../stage43/SOURCES.md#4-all-orders-and-the-remainder-at-finite-scale). In gravity local supersymmetry already belongs to this BRST differential. There is no extra action of a rigid charge on the absolute local gauge cohomology to assume.

Translate the ghost as in [BMHV §5](BMHV.md#5-shifting-the-renormalized-answer). For each flow in §3 solve the same flow with sources, and differentiate once for the point map. At the free-pair projection choose the graph prescription with the acyclic Gaussian factored out. Normal order its self-contractions by the local single-insertion subtraction, so the projection at one source is evaluation at zero on those pairs. Higher contacts are the corresponding connected contractions. These maps intertwine the insertion differentials by differentiating the bulk identity. The inverse tree map is the one of [PARENT §3](PARENT.md#3-constructing-the-map-in-either-direction) up to the indicated pair homotopies. The local comparisons between prescriptions start with identity. Thus the filtered quantum map is a quasi-isomorphism.

More explicitly, on direct point jets let $\pi,\iota,H$ be the classical projection, lift and pair reversal to [JETS §3](JETS.md#3-every-nonlinear-coefficient), so that $sH+Hs=1-\iota\pi$. Include the antiholomorphic pairs by the Taylor contraction and correct the linear splitting as in [PARENT](PARENT.md). With $\delta$ the positive-loop insertion correction obtained by the same source rule, the map to the surviving jets and their differential are
$$
 \pi(1+\delta H)^{-1},\qquad
 s_{\rm jets}+\pi(1+\delta H)^{-1}\delta\iota .
$$
The inverse series is finite at each loop index. Its coefficient with $r$ appearances of $\delta$ sums the ordered compositions of that index into $r$ positive loop orders, with sign $(-1)^{r-1}$ in the differential. This follows by multiplying the geometric series by $1+\delta H$ and using the displayed homotopy identity. The formulas are on the entire completed point complex. The assertion does not equate a renormalized multi-insertion product with multiplication of individual projected symbols.
