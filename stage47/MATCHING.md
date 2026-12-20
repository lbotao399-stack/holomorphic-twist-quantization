# The comparison on sources and on physical operators

[Classical map](PHYSICAL.md) · [Physical existence](WARD.md) · [Continuation and gauge transport](BMHV.md) · [Graph coefficients](CUTS.md)

## 1. Match the invariant couplings

Choose the physical solution of [WARD](WARD.md) and retain its extension by the constant adjoint $w$. Restrict to $\bar Q_+$ and apply the forward transformations of [BMHV](BMHV.md). This gives one shifted quantization of the reduced theory. Another is the graph prescription of [CUTS](CUTS.md). Here is a classification of the first difference at any loop order. It avoids assuming that matching a fixed supercharge automatically matches a physical family.

Use $\mathrm{gh}$ for gauge ghost number, including $w$, and $J=R/2-J_0$ for the twisted spin. At fixed chiral ghost the three preserved quantities on action densities are
$$
 R+\mathrm{gh}=0,\qquad J=0,\qquad \Delta_{\rm can}+\mathrm{gh}/2=3 .
$$
Indeed the physical charge has $(R,J_0,\Delta_{\rm can})=(1,1/2,1/2)$ and its commuting ghost has the negatives of those charges. The action of the fixed-ghost differential increases $R+\mathrm{gh}$ by one and $\Delta_{\rm can}+\mathrm{gh}/2$ by $1/2$, and preserves $J$. The point weights at the bottoms are

| slot | parity | $R+\mathrm{gh}$ | $J$ | $\Delta_{\rm can}+\mathrm{gh}/2$ |
|---|---|---:|---:|---:|
| $\mathbf c$ | odd | 1 | 0 | $1/2$ |
| $\mathbf B$ | even | 0 | 1 | 1 |
| $\boldsymbol\phi$ | even | $1/2$ | $1/4$ | $1/2$ |
| $\boldsymbol\psi$ | odd | $1/2$ | $3/4$ | 1 |
| $w$ | even | 2 | 0 | 1 |
| $\partial_z$ | even | 0 | 1 | 1 |

Extracting a $du$ component subtracts one from the total degree and adds $1/2$ to the last column. A $d\bar z$ component does the same and also subtracts one from $J$. Here $u=t$ is physical time.

At the first unequal loop coefficient the difference is a classical shifted cocycle, modulo divergences. Remove the pair sectors by the count contraction in [PHYSICAL §3](PHYSICAL.md#3-the-two-surviving-field-densities), also reversing their cotangent pairs. Filter by the sum of the field count and the number of $w$ factors. The linear differential on the remaining densities is the sum of $-d'$, $i_w$ and $\mathbf B_A\mapsto\mathsf k_{AB}\partial\mathbf c^B$. To compute it, take $-d'$ first. The remaining two pieces are triangular, lowering the pair of counts $(\#\mathbf B,\#\mathbf c)$ in lexicographic order.

Polarize a density, remove its total momentum, and use the time and antiholomorphic momenta on every slot except the last as independent variables. The $d'$ complex in each such variable pairs the corresponding exterior component with multiplication by that momentum. Its contraction is wedge with the exterior symbol followed by momentum differentiation, divided by the sum of exterior degree and momentum degree on the noncommon variables. Only the two common exterior symbols remain, namely the components of a product of superfields. The surviving polynomials use holomorphic jets modulo total holomorphic derivatives. A $w$ coefficient has neither momentum nor exterior slots. These representatives are closed for the integrated $d'$ before passing to cohomology. Both other pieces act on the representatives by their superfield substitutions, and preserve the same representative subspace. Thus their induced linear complex computes the answer. Equivalently remove a leading $d'$ boundary and then repeat with smaller triangular counts. The indicated point weights bound the filtration.

Let $c,b,p,q,l,d$ count respectively $\mathbf c,\mathbf B,\boldsymbol\phi,\boldsymbol\psi,w,\partial_z$ in a representative. Let $x,y$ indicate the presence of the common $d\bar z,du$ slots, each zero or one. For an action variation take $g=0$, for a primitive $g=-1$. The table gives
$$
\begin{aligned}
 c+(p+q)/2+2l&=x+y+g,\\
 b+(p+3q)/4+d&=x,\\
 c/2+b+p/2+q+l+d+(x+y)/2&=3+g/2 .
\end{aligned}
$$
Subtracting gives $2x+y=3$. Thus only the top component occurs. [The exact count](ward.log) gives the following positive-field contents after removing total derivatives.

| degree | possible contents |
|---|---|
| $0$ | $w\mathbf B,\ \mathbf c\partial\mathbf c,\ \mathbf B\mathbf c\mathbf c,\ \boldsymbol\psi\mathbf c\boldsymbol\phi,\ \boldsymbol\phi^4$ |
| $-1$ | $\mathbf c\mathbf B,\ \boldsymbol\psi\boldsymbol\phi$ |

Remove $w\mathbf B$ by the linear differential of $\mathbf c\mathbf B$ with its actual invariant tensor. Its other contribution changes the level form. Integration by parts makes the latter symmetric since the two ghosts are odd. The remaining quadratic correction is exactly $\delta\mathsf k_{AB}\mathbf c^A\partial\mathbf c^B/2$. It has an interacting completion with the unchanged gauge vertices since $\delta\mathsf k$ is invariant. Subtract that completion. The shift of the remaining cubic contents gives independent $w\mathbf c\mathbf B$ and $w\boldsymbol\psi\boldsymbol\phi$ coefficients. They have no derivatives and cannot be divergences. Each original cubic coefficient is therefore zero. This proves rigidity of the bracket and matter action with the constant group action fixed. The remaining quartic is an invariant potential. There are no higher contents. Finite primitive flows can act on the chiral coordinates, so the couplings just found are in the transported basis.

Both identified deformations extend in the direct theory. The proof of [CUTS §4](CUTS.md#4-bulk-and-relative-complex) applies with their corrected coefficients. At each loop order subtract the two deformations from the mismatch and use the invariant primitive of the exact part in the shifted flow. The procedure terminates in field order at fixed weight. Positive loop order makes the accumulated changes invertible. In the original theory the level correction is realized by the supersymmetric Chern–Simons term and the potential by the ordinary chiral integral, with their tree images from [PHYSICAL §3](PHYSICAL.md#3-the-two-surviving-field-densities). [WARD §3](WARD.md#3-descent-and-restoration) extends the resulting lower physical solution further. Hence these coefficients can also be prescribed in the complex perturbative scheme. On a fixed real or compact theory use its actual matched coefficients. This last qualification matters for the parity shift of a level and for additional symmetry requirements on $W$.

## 2. The operator chain map

In the direct prescription the bottom algebra on holomorphic jets is preserved by the tangent by [CUTS](CUTS.md). Its inclusion is a quasi-isomorphism. At tree order contract the algebraic pairs and the independent time and antiholomorphic derivatives at a point as above, now **without** removing total momentum. The common exterior symbols are absent at a point. The level substitution preserves the bottom subcomplex and is triangular in $\#\mathbf B$, so the complement remains acyclic. The interaction terms raise field number, bounded at fixed weights. Repeat on the quotient in increasing loop order. For the shift extension, filter the algebra by the count of bare ghosts and $w$ as in [WARD §1](WARD.md#1-the-gauge-resolution). At positive count the operator $\mathbf c^A\partial/\partial w^A$ divided by the count reverses $i_w$. The other leading terms on relative variables commute with this reversal.

At tree order the relative invariant subcomplex includes into the shifted invariant one, since ordinary gauge rotations cancel. Its quotient is acyclic by the positive-count contraction. The graph corrections preserve the relative subcomplex by the zero-source bivalent calculation in [CUTS §4](CUTS.md#4-bulk-and-relative-complex), independently of their action on the other inputs. The quotient therefore remains acyclic in increasing $\hbar$ order. This proves the desired inclusion without any count assertion on a quantum graph with bare ghost input.

Write $\iota_{\infty,\hbar}$ for this inclusion followed by all inverse changes of §1 and [BMHV §§2–4](BMHV.md#2-ward-insertion-and-comparison), on the derivatives of the sourced functionals. This is an explicit choice of map from the relative word complex to the fixed-charge physical BV complex. At higher source multiplicity each derivative of a composition is the sum over partitions of the independent test labels into nonempty blocks. A block is acted on by one derivative of its inner map, with the Koszul sign from collecting the chosen tests. This determines the contact maps. The single-insertion map by itself need not multiply representatives.

On the physical side let $\xi$ be the single commuting ghost multiplying $\bar Q_+$. Let $\mathbf D(\xi)$ be the tangent to the restored master equation on shifted invariants. With $D_j$ the coefficient of $\xi^j$ and $s_n$ that of $\hbar^n$, the increment of $[\xi^j]s_n$ is
$$
 (\mathrm{gh},R,J_0,\Delta_{\rm can})=(1-j,j,j/2,j/2).
$$
The operator is odd also for half-integral R-charges. The physical degree-zero gauge space is the invariant on-shell matter jet space of [WARD §1](WARD.md#1-the-gauge-resolution). Use the explicit pair contraction $(\iota,\pi,h)$ there with $1-\iota\pi=D_0^{(0)}h+hD_0^{(0)}$. Correct it first by $\delta=D_0-D_0^{(0)}$ as in [Stage 43 §2](../stage43/OPERATORS.md#2-a-contraction-that-survives-the-quantum-correction), multiplying the inclusion on the left by $(1+h\delta)^{-1}$, and the projection and homotopy on the right by $(1+\delta h)^{-1}$. Denote these three maps by the subscript $\mathrm{BRST}$.

The transfer of $\mathbf D(1)-D_0$ through the corrected homotopy is finite at each weight. A term with positive ghost powers $j_1,\ldots,j_a$ and $a-1$ homotopies changes the gauge degree by $1-j_1-\cdots-j_a$. Only $a=j_1=1$ reaches the physical gauge space. Thus on all its degrees
$$
\begin{aligned}
 Q_n&=\sum_{\substack{i+j+l=n\\\mathrm{loop\ partitions}}}
   \pi_{\mathrm{BRST}}^{(i)}[\xi]s_j\,\iota_{\mathrm{BRST}}^{(l)},\\
 \Pi_{{\rm comp},\hbar}
 &=\pi_{\mathrm{BRST}}
 \left(1+(\mathbf D(1)-D_0)h_{\mathrm{BRST}}\right)^{-1}
 \iota_{\infty,\hbar}.
\end{aligned}
$$
The homotopy equation gives the chain identity for this map and contracts its complement. A fixed physical scheme may give odd-loop columns by a finite change of basis even though the matched bottom differential has only even corrections. The result identifies the physical tangent **before** taking the cohomology of the chosen charge.

## 3. Eliminating the remaining Chern–Simons pairs

There is a shorter representative for the bottom relative gauge directions. Put
$$
 \mu_A=\boldsymbol\psi_i\rho_A{}^i{}_j\boldsymbol\phi^j,\qquad
 \nabla=\partial-\rho_A(\mathsf k^{-1})^{AB}\mathbf B_B
$$
on fundamental matter, with the corresponding action on every tensor. The gauge-covariant derivatives agree with the physical ones by [PHYSICAL §4](PHYSICAL.md#4-the-bottom-differential-and-the-gauge-connection). Work first before passing to invariants. On a covariant expression $X$ let the subscript $\mathrm{cov}$ on its tree variation mean removal of the ordinary undifferentiated ghost rotation. Direct differentiation gives
$$
 (Q_0\nabla X)_{\rm cov}
 =\nabla(Q_0 X)_{\rm cov}+
        \rho_A(\mathsf k^{-1})^{AB}\mu_B X .
$$
In fact the derivative of the ghost rotation cancels the level term, and the commutator with the connection cancels the coadjoint rotation. Iterating gives every derivative without an ordinary connection in the new variables.

Use the matter variables $\nabla^j\boldsymbol\phi,\nabla^j\boldsymbol\psi$ and the connection pairs
$$
 \partial^j\mathbf B_A,\qquad
 \partial^j(\mathsf k_{AB}\partial\mathbf c^B-\mu_A),\quad j\ge0 .
$$
This change is triangular with invertible leading level. On noninvariants the relative differential is the full classical variation at zero bare ghost, which squares to zero on the remaining original slots because the ideal of bare ghosts is stable. It sends the first entries to the second and kills the second. The covariant matter variation is independent of the pairs. Reverse the arrows and divide by positive pair count, then take invariants. The projection sets the connection to zero and replaces $\partial\mathbf c$ by $\mathsf k^{-1}\mu$ and its derivatives accordingly. With the positive even-loop graph operations as perturbation, the same geometric inverses compute the corrected matter differential. In particular its two-loop coefficient is the classical projection of $Q_2$ on the covariant inclusion. At four loops the term with two $Q_2$ operations and an intervening homotopy must also be included.
