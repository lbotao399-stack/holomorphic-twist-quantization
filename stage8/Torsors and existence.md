# Torsors and existence: proofs of H3 and H1, and Theorems A–C

> **Stage 22 correction.** The current existence proof starts with the full extended physical BRST algebra and only then restricts to the chosen supercharge. The former chiral-only anomaly argument below does not replace that full theorem. Formal coupling ambiguity is a formal flavour/BV equivalence with a tangent quotient, not independent quotient coordinates at every loop order. See [Stage 22](../stage22/README.md).

Notation of *Regularized transfer*. $Z=e^{I/\hbar}$. For an order-$n$ quantization the **obstruction** is defined by $(Q+\hbar\Delta_L)Z=\hbar^n\,O[L]\,Z$ modulo $\hbar^{n+1}Z$, and a **first-order deformation** is $J[L]$ with $(Q+\hbar\Delta_L)(JZ)=0$ and $(JZ)[L']=e^{\hbar\partial_P}(JZ)[L]$. By Costello's theory both are the tree-level flow of local functionals $O\in\mathcal O^1_{\rm loc}$, $J\in\mathcal O^0_{\rm loc}$, closed for $s=Q+\{I_{\rm cl},\cdot\}$; lifts to order $n+1$ exist iff $[O]=0$ and then form a torsor for the deformation complex ${\rm Def}=(\mathcal O_{\rm loc},s)$.

## 1. H3: the transfer respects torsors and obstructions

**The classical map.** For $F\in\mathcal O_{\rm loc}(\mathcal E)$ let $\rho(F)$ be the sum of trees with one vertex $F$, any number of vertices of $I^{\ge3}$, and every edge the constant matrix $h'$, restricted to $\mathcal E_{\rm hol}$. Since $h'$ is constant, $\rho(F)$ is local.

**Lemma 1.** $\rho:{\rm Def}(\mathcal E,Q_{\rm tw},I^{\ge3})\to{\rm Def}(\mathcal E_{\rm hol},\bar\partial,I_{\rm hol})$ is a chain map and a quasi-isomorphism, also on local functionals that are not translation invariant.

*Proof.* The pushforward theorem is linear over $\mathbb C[\delta]/\delta^2$ with $\delta$ of either parity; its classical limit applied to $I^{\ge3}+\delta F$ is $I_{\rm hol}+\delta\rho(F)$, and the classical master equation for the latter is the chain-map property. A tree with a vertex of $I^{\ge3}$ has more legs than $F$, so $\rho=R+$ (terms raising the arity). On the associated graded of the arity filtration $\rho$ is $R$, a quasi-isomorphism $(\mathcal O_{\rm loc}(\mathcal E),Q_{\rm tw})\to(\mathcal O_{\rm loc}(\mathcal E_{\rm hol}),\bar\partial)$ by the constant homotopy $\mathsf h'$ (Stage 5, Lemma 1, whose proof does not use translation invariance). The filtration is complete. $\square$

**Proposition (H3).** Let $Z$ be an order-$n$ quantization in the split gauge and $Z_{\rm hol}=\mathcal P_LZ$.

1. For $F\in\mathcal O(\mathcal E)[[\hbar]]$ put $\rho_L(F)=\mathcal P_L(FZ)/\mathcal P_L(Z)$. It is a power series in $\hbar$: the sum over connected graphs containing the vertex $F$.
2. If $J$ is a first-order deformation of $Z$ then $\rho_L(J)$ is one of $Z_{\rm hol}$.
3. $O_{\rm hol}[L]=\rho_L(O[L])$ modulo $\hbar$.
4. Modulo $\hbar$, $\rho_L$ of the tree-level flow of a local $F$ is the tree-level flow of $\rho(F)$, exactly.

Hence the pushforward maps obstruction class to obstruction class by $\rho$ and is a map of torsors along $\rho$.

*Proof.* (1) is the linked-cluster expansion. (2) $\mathcal P_L$ is linear and intertwines both the flow and the operators $Q+\hbar\Delta_L$, $\bar\partial+\hbar\Delta^H_L$. (3) Apply $\mathcal P_L$ to the defining relation of $O$ and use (1) to see that the remainder stays of order $\hbar^{n+1}$. (4) On an acyclic edge the propagator from $0$ to $L$ and the pushforward edge add up to $(1-\kappa_L)h'+\kappa_Lh'=h'$; on a holomorphic edge only the propagator $P^H_{0,L}$ appears. Trees have no divergence, so this is an identity. $\square$

**Dressing and paths.** $\mathcal D_L$ is an algebra automorphism times $e^{-q/\hbar}$, so it sends $O[L]$ to $\Upsilon_LO[L]$, and $\Upsilon_L\to1$: on local representatives it is the identity of ${\rm Def}=(\mathcal O_{\rm loc},Q_{\rm tw}+\{I^{\ge3},\cdot\})$. Transport along a path is compatible with torsors by construction (*Gauge paths*, formula (5) and the uniqueness argument).

## 2. Proof of Theorem A

(1) is §2 of *Regularized transfer*. (3) and the second half of (2) are the Proposition. For the equivalence, induct on $n$. $\mathcal Q^{(0)}$ is a point on both sides and $\tau$ sends the classical theory to its transfer. The maps $\mathcal Q^{(n+1)}\to\mathcal Q^{(n)}$ are fibrations whose fibre over a vertex is empty or a torsor for the simplicial abelian group of ${\rm Def}$, with $\pi_k=H^{-k}$. $\tau$ commutes with the projections, matches the obstruction classes, and is equivariant along the quasi-isomorphism $\rho$; so it is an equivalence on each fibre and, by the long exact sequences, at order $n+1$. The case $n=\infty$ is the limit of the towers. (4) Every map is linear over the base ring. $\square$

## 3. The direct quantization

**Lemma 2 (one loop).** Every vertex of $I_{\rm hol}$ has at most one leg of type $B$ or $\beta$, and every edge of $P^H$ joins such a leg to a leg of type $A$ or $\gamma$. So a connected graph with $V$ vertices has at most $V$ edges: $W(P^H,I_{\rm hol})$ consists of trees and one-loop graphs, and a vertex of $\bar W$ never lies on the loop.

**Lemma 3.** $D$ exists if and only if $d_{\mathcal R}=0$, and then $I^{(1)}_{\rm hol}=0$.

*Proof.* By Williams, Thm 3.4, the one-loop graphs converge as $\varepsilon\to0$ with no counterterm. By his Prop. 4.4 the failure of the master equation is the sum of wheels with three vertices. Each vertex on the wheel is $\langle B,[A,A]\rangle$ or $\langle\beta,A\gamma\rangle$, so the external legs are three fields $A$ and the Lie-algebra factor is the trace of three generators over $\mathfrak g\oplus\mathcal R$. The analytic factor multiplies $\operatorname{tr}(A\,\partial A\,\partial A)$, in which $\partial A\,\partial A$ is symmetric, so only the symmetrized trace enters: the wheel is a nonzero number times $j(d_{\mathfrak g}+d_{\mathcal R})$, $j(d)=\int d(A,\partial A,\partial A)$, and $d_{\mathfrak g}=0$ for the adjoint. The number is nonzero (Stage 6, with the count of orderings corrected in Stage 11: $4X/16\pi^2$ for one charged chiral multiplet). If $d_{\mathcal R}\ne0$ the class of $j(d_{\mathcal R})$ is not zero: the differential preserves the number of $B,\beta$ legs except for $\{\bar W,\cdot\}$, which removes a $\beta$ and adds at least one $\gamma$ when $\bar W$ has no linear term; so a primitive would restrict to a primitive in the pure gauge complex without $B$ legs, where $j$ is injective (Williams, §4.2; Stage 5 for the single trace). $\square$

## 4. Proof of Theorem B (H1)

**At $\xi_0$.** If $d_{\mathcal R}=0$, $D\in\mathcal Q^{\rm adm}_{\rm hol}$ by Lemma 3, and $\tau$ is surjective on components by Theorem A, so $\mathcal Q^{\rm adm}_{\rm phys}\ne\emptyset$: there are counterterms for which the physical family at $\xi_0$ satisfies the master equation to all orders. If $d_{\mathcal R}\ne0$, the classical theory has no lift to order one on the holomorphic side, hence none on the physical side. $\square$

This is an all-order statement obtained from a one-loop computation: the holomorphic theory has no higher loops. No assumption on $\mathfrak g$ beyond compactness is used; Abelian factors are allowed.

**Equivariance in $\xi$.** Let $\mathcal G=SL(2,\mathbb C)_L\times\mathbb C^*_R$ and $\mathcal P\subset\mathcal G$ the stabilizer of $\xi_0$, the product of the complexified $U(1)'$ and a one-parameter unipotent group.

**Lemma 4.** Evaluation at $\xi_0$ identifies $\mathcal G$-invariant families polynomial in $\xi$ with $\mathcal P$-invariant elements at $\xi_0$.

*Proof.* A $\mathcal P$-invariant element extends uniquely to a $\mathcal G$-equivariant algebraic function on the orbit $\mathbb C^2\setminus\{0\}$, and a regular function on $\mathbb C^2\setminus\{0\}$ is a polynomial. $\square$

So a Lorentz- and $R$-invariant quantization polynomial in $\xi$ is the same as a quantization at $\xi_0$ invariant under $\mathcal P$. The unipotent generator is not compact, so invariance cannot be obtained by averaging; this is where a cohomology theorem is needed. On cohomology the difference between the two sides is the local cohomology at $\xi=0$ of the $\mathbb C[\xi]$-module $H^\bullet({\rm Def}[\xi])$: classes supported at $\xi=0$, invisible to the twist.

**Proposition.** Let $\mathfrak g$ be semisimple, $d_{\mathcal R}=0$, and assume (S): $H^0({\rm Def}^{\rm adm}_{\rm hol})$ is spanned by marginal deformations of $\bar W$. Then a quantization equivariant for the chiral supercharges exists to all orders.

*Proof.* Induct. By Brandt (Lemmas 6.6, 6.9, §§7, 9–10, as used in your *Semisimple induction*), the obstruction of an equivariant order-$n$ quantization is $\sum_dr_d[\mathcal A_d]$ over the cubic invariants. Its value at $\xi_0$ has leading term $j(d)$, so by the injectivity in Lemma 3 it vanishes only if all $r_d=0$. By Theorem A it equals the obstruction of $\tau(I)$, and by Theorem C(3) $\tau(I)$ is homotopic to $D(\bar W(\hbar))$, which exists to all orders by Lemmas 2–3 for any $\bar W(\hbar)$. So $r_d=0$. $\square$

Two cases are thereby settled: $(\operatorname{Sym}^3\mathfrak g^*)^{\mathfrak g}=0$ with any matter (your theorem, transported to the gauge $\Psi_\xi$ by path (b)); and any semisimple $\mathfrak g$ with $d_{\mathcal R}=0$ when (S) holds, which includes pure super Yang–Mills with $SU(N)$, $N\ge3$. This second case is an Adler–Bardeen statement and does not use a finite symmetry.

## 5. Proof of Theorem C

$\tau(I)$ and $D$ have the same classical limit $I_{\rm hol}$ (Stage 4; Stage 7 with matter). Suppose they are homotopic modulo $\hbar^n$. Both lift to order $n$, so by the torsor structure their classes differ by $j_n\in H^0({\rm Def}^{\rm adm}_{\rm hol})$, defined up to the action of $H^{-1}$. If $H^0=0$ they are homotopic at every order, and a homotopy is a family $Z_u+du\,Y_u$ over an interval with $\partial_uZ_u[L]=(\bar\partial+\hbar\Delta^H_L)Y_u[L]$; integrating gives (3) with $\Lambda=\int_0^1Y_u\,du$. Under (S), $j_n=[\delta\bar W_n]$; replace $D$ by $D(\bar W+\hbar^n\delta\bar W_n)$, which exists by Lemmas 2–3, and continue. $\square$

## Proof boundary

Proved: the Proposition (H3); Lemmas 1, 2, 4; Theorem A given Costello's fibration and torsor structure for each fixed gauge and H2; Theorem B at $\xi_0$ and Theorem C, given in addition Williams' two statements.

Conditional: equivariance in $\xi$ uses Brandt's classification and hypothesis (S). (S) is computed only for pure super Yang–Mills, where $H^0=0$.

Update (Stage 9): hypothesis (S) is settled, see `stage9/Deformation cohomology with matter.md` and Section 5 of the article. $H^0$ is the space of marginal antichiral superpotentials modulo flavour rotations, so the conditional statements above hold without (S) for semisimple gauge algebras.

Not proved: the vanishing of the classes $j_n$ when $H^0\ne0$; the injectivity of $j$ beyond the cited statement and the single-trace computation.

**On (S).** Filter ${\rm Def}_{\rm hol}$ by the number $b$ of legs of type $B,\beta$; the differential is $\delta_0+\{\bar W,\cdot\}$, where $\delta_0$ preserves $b$ and the second term lowers it. For $R$-charges strictly between $0$ and $2$ every field has weight above one except $A$, and a hand count, not machine-checked, gives as admissible degree-zero functionals: with $b=0$, the cubic functions of $\gamma$ of weight four and the gauge terms of Stage 5; with $b=1$, the terms of the shape of the action. So (S) reduces to the rigidity of the pair ($\mathfrak g$, its action on $\mathcal R$) inside the local complex, the analogue with matter of the Stage 5 computation. That computation is not done.

