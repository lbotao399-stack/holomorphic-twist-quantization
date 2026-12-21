# Compact magnetic sectors and the superconformal index

[Determinant theorem](CONIFOLD.md) · [Physical complex](README.md) · [Integer checks](flux.py)

## 1. What is imported

Take the product $U(N)_k\times U(N)_{-k}$, with $k$ a nonzero integer in the compact theory. Use [CMZ (4.3), (4.42)–(4.48)](https://arxiv.org/pdf/1607.05728#page=42) for the scalar monopole prescription. In that prescription a magnetic disorder insertion $V_{m,\widetilde m}$ of integral fluxes is dressed by polynomial semi-invariants of the zero magnetic weight fields modulo their F-terms, with the electric character opposite to the bare one. This is the physical input for the **four-scalar** character below. Equation (4.50) of that paper is proved [here](CONIFOLD.md), not assumed. Section 3 obtains a **two-scalar** count directly from the superconformal index without the prescription for scalar monopoles.

The sign of the magnetic charge is [the one of Stage 48](../stage48/COMPACT.md#3-flux-and-the-composite-operator). The one-loop electric weight shift cancels in pairs. For every bifundamental weight $\rho$ and its negative, the contribution to the sum of electric weights weighted by absolute magnetic weight is
$$
 \rho\,|\rho(m,\widetilde m)|+(-\rho)\,|-\rho(m,\widetilde m)|=0.
$$
Both orientations occur twice. Opposite roots cancel too. This uses the compact levels in (4.3). Fixing these levels in perturbation theory requires matching the integer contact term. A perturbative calculation at the trivial connection alone does not specify the global form or the contact term.

## 2. Four scalar letters

For a fixed integer $m$ appearing among the fluxes let $r,\widetilde r$ be its two multiplicities. Only arrows between equal fluxes remain. The residual simultaneous central rotation acts trivially on them. The bare character requires
$$
 km(r-\widetilde r)=0 .
$$
Thus nonzero fluxes match with multiplicities. For equal ranks the multiplicities at zero match as well. The bare R charge from (4.42) vanishes. For each matched block use the determinant weight $B=km$, which cancels the bare character $(\det g/\det h)^{-km}$.

A rank-one word with exponent tuple $(i,j,l,s)$ in the order $A_1,A_2,B_1,B_2$ has
$$
 B=i+j-l-s,\qquad
 t^{i+j+l+s}x^{i-j}y^{l-s}z^m,\qquad B=km.
$$
Here $z$ counts total monopole number, and $t,x,y$ have the meanings of [§1 of the determinant proof](CONIFOLD.md#1-statement-on-the-f-term-quotient). In a block of size $r$, take $r$ such words with this same $B$ and use [the polarized determinant](CONIFOLD.md#4-a-polynomial-map-on-one-brane-words). Multiply the block polynomials and dress $V_{m,\widetilde m}$ by the result. Here in the subscript of $V$ the two arguments are the full lists. Sort the fluxes once. The independent conjugations inside one block have already been divided out. Permuting distinct blocks adds no factorial.

In detail let $r_m$ denote the multiplicity of flux $m$. The character is
$$
 \begin{aligned}
 H_{N,k}
 &= \sum_{\substack{(r_m)_{m\in\mathbb Z},\ \sum_{\text{fluxes }m}r_m=N\\
                      \text{flux multiplicities}}}
     \prod_{m:r_m>0} z^{m r_m}
     \operatorname{Sym}^{r_m}\big(g_1(t,x,y;km)\big)\\
 &=\operatorname{Sym}^N\left(
   \sum_{\substack{m\in\mathbb Z\\\text{magnetic flux}}} z^m g_1(t,x,y;km)\right).
 \end{aligned}
$$
The second equality partitions an unordered list of $N$ words by its common-flux sublists. Equivalently multiply the series of (4.51) for the separate $m$ and take degree $N$ in the rank fugacity. At degree $d$ in $t$, $|km|r_m\le d$ on a nonempty block. The formula is coefficientwise finite.

For ABJ with unequal admissible ranks $N_1,N_2$, under [the same prescription, CMZ §4.2.1](https://arxiv.org/pdf/1607.05728#page=45), only the zero block can be rectangular. An excess zero on one side adds the sum of the absolute nonzero fluxes to both the cross term and the same-side subtraction in (4.54), so the net change is zero. A neutral invariant of the rectangular block is a product or sum of traces of closed paths. Cycle each nonempty trace to the smaller space. There the neutral relations of [§2](CONIFOLD.md#2-moving-around-a-path) still hold. Use the neutral determinant on the smaller space and evaluate on diagonal arrows extended by zeros. The neutral argument of [§5](CONIFOLD.md#5-exhaustion-of-the-matrix-polynomials) proves the same isomorphism, with the smaller multiplicity. If that multiplicity is zero the only polynomial is constant. This gives the same character with $N=\min(N_1,N_2)$.

For example at $N=k=2$, the exponent tuple $(2,2,0,0)$ gives three dressings. Flux $(2,0)$ has one. Flux $(1,1)$ has the two distinct assignments up to interchange of colours
$$
 \{A_1^2,A_2^2\},\qquad \{A_1 A_2,A_1 A_2\}.
$$
Their polynomials are $(\operatorname{Tr}((\operatorname{adj} A_1) A_2))^2-2\det A_1\det A_2$ and $\det A_1\det A_2$. Here $\operatorname{adj}$ is the classical adjugate. Both have determinant weight two. The first polynomial follows by taking the mixed coefficient of the companion determinant. The coincident assignment in the second has multiplicity divisor $2!$.

This computes the dressing spaces and total graded count. Multiplication of disorder fields with different specified fluxes involves their operator product. A graded count by itself does not identify that product.

## 3. An unsigned sector from the compact index

Use [Kim (2.12), (2.13) and Table 1](https://arxiv.org/pdf/0903.4172#page=8). In this section only, $\epsilon$ is radial energy, $j_3$ a spin component, $h_1,h_2,h_3$ the orthogonal $SO(6)$ Cartans, and $x$ the index variable for $\epsilon+j_3$. The chosen supercharge has adjoint $S$ and anticommutator $\epsilon-h_3-j_3$. A Weyl rotation identifies this choice with the chiral pair of [Stage 47](../stage47/PHYSICAL.md#1-physical-input), with the spin axis reversed if needed. On each positive eigenvalue of the anticommutator the contracting homotopy is $S/(\epsilon-h_3-j_3)$. Harmonic states have $\epsilon=h_3+j_3$. By a spin rotation and an R-symmetry rotation in the corresponding positive anticommutator,
$$
 \epsilon\ge h_3-j_3,\qquad
 \epsilon\ge h_1+j_3,\qquad
 (\epsilon+j_3)-h_1\ge 2j_3\ge0 .
$$
Select $\epsilon+j_3=h_1$. Then $j_3=0$ and $\epsilon=h_3=h_1$. No state of nonzero spin can occur here. A positive spin multiplet would contain a higher component at the same $\epsilon,h_3$, violating the bound. By spin-statistics the local states in this slice are even. Thus the signed trace gives their actual dimension at each remaining weight.

In [Kim (2.30)–(2.38)](https://arxiv.org/pdf/0903.4172#page=13) call the two flux lists $n,\widetilde n$. For a threshold $l\in\mathbb Z$ write $r_l$ and $\widetilde r_l$ for the respective numbers of entries strictly greater than $l$ in this paragraph. Use
$|i-j|=\sum_{\substack{l\in\mathbb Z\\\text{thresholds}}}|\mathbf1_{i>l}-\mathbf1_{j>l}|$.
The bare exponent is
$$
 \begin{aligned}
 \epsilon_0
 &=\sum_{\substack{l\in\mathbb Z\\\text{thresholds}}}
   \big(r_l(N-\widetilde r_l)+\widetilde r_l(N-r_l)
              -r_l(N-r_l)-\widetilde r_l(N-\widetilde r_l)\big)\\
 &=\sum_{\substack{l\in\mathbb Z\\\text{thresholds}}}(r_l-\widetilde r_l)^2.
 \end{aligned}
$$
It vanishes precisely for identical sorted lists. Every term in the one-letter expansion has nonnegative $(\epsilon+j_3)-h_1$. A derivative costs two, a fermion at least one, a broken root at least one. A scalar of the favourable flavour costs exactly $|n_i-\widetilde n_j|$. The equal-flux vector factors are precisely the residual Haar measures including the two Weyl divisors. Thus only two opposite arrows between equal fluxes remain, with weights
$$
 x^{1/2}(y_1/y_2)^{1/2} e^{i(\widetilde\alpha_j-\alpha_i)},
 \qquad
 x^{1/2}(y_1 y_2)^{1/2} e^{i(\alpha_i-\widetilde\alpha_j)} .
$$
Here $\alpha,\widetilde\alpha$ are the two gauge holonomies and $y_1,y_2$ count the first two Cartans. In the original Table 1 these are $\bar B^{\dot 2},\bar A^2$. Reversing both $h_3$ and $h_2$ is an $SO(6)$ Weyl transformation and gives the $A_1,B_1$ weights in the chiral convention. In (2.38) the Chern–Simons phase therefore requires the same $B=km$ as above.

Count both selected letters with $t$ and keep $z$ as in §2. In a size-$r$ block the scalar contribution excluding $z^{mr}$ is
$$
 \boxed{\frac{t^{r|km|}}{\prod_{j=1}^r(1-t^{2j})}.}
$$
Indeed a one-colour word is the required $|km|$ letters of one orientation times $(A_1 B_1)^l$, $l\ge0$. In a list of $r$ such words sort the $l$'s. Their successive differences contribute degrees $2r,2(r-1),\ldots,2$. This also follows directly from the two Haar integrals. The degree-$i$ functions of one matrix decompose by Schur–Weyl into equal Young diagrams on its two slots, one dualized. The opposite matrix must have a diagram differing by a rectangle of $r$ rows and width $|km|$ by the determinant character. Each pair has multiplicity one, leaving a free partition with at most $r$ rows. No F-term relation occurs for two arrows.

Summing these blocks as in §2 gives the **unsigned** compact supercharge cohomology in the specified slice, with the compact index and unitarity as inputs. The argument does not remove the fermionic cancellations elsewhere in the index.
