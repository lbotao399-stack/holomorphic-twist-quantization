# Operators and sources

> **Stage 22 correction.** The current local-source hypotheses, completion proof, statistical-parity signs and quantum-exactness recursion are in [quantum-comparison-repairs.tex](../stage22/quantum-comparison-repairs.tex). The historical source-finiteness claim below is not a proof for arbitrary composite insertions.

Composite operators are treated as part of an enlarged action: sources are formal parameters, and the renormalization of operators is the renormalization of the source-dependent action. Every statement of *Regularized transfer* is linear over a pro-nilpotent graded base ring, so it applies verbatim. This note spells out what that gives.

## 1. The enlarged action

Let $\mathbb A$ be a pro-nilpotent graded-commutative algebra with maximal ideal $\mathfrak m$, possibly with a differential $d_{\mathbb A}$ (needed when sources are attached to operators that are not closed). Typical cases: $\mathbb C[J]/J^2$ for one operator, $\mathbb C[J_1,J_2]/(J_1^2,J_2^2)$ for a product of two, formal power series in a finite set of sources. The sources multiply smooth compactly supported functions $f_a(x)$:

$$
I_{\rm cl}(J)=I_{\rm cl}+\sum_aJ_a\!\int\!f_a\,O_a+O(\mathfrak m^2),
$$

a local functional that is not translation invariant. The terms of higher order in $\mathfrak m$ are the classical contact terms. A source-extended quantization is a quantization over $\mathbb A$ reducing to the given one modulo $\mathfrak m$.

**Regularized operators.** The bare action is $I^B(\varepsilon;J)=I_{\rm cl}(J)-I^{CT}(\varepsilon;J)$. The part of $I^{CT}$ linear in $J_a$ is the mixing of $O_a$ with operators of lower or equal dimension; the part bilinear in $J_a,J_b$ is the contact counterterm of the product. The renormalized operator at scale $L$ is the derivative of the effective action:

$$
[O_a]_{\varepsilon,L}\,Z[\varepsilon,L]=e^{\hbar\partial_{P_{\varepsilon,L}}}\Big(O^B_a(\varepsilon)\,e^{I^B(\varepsilon)/\hbar}\Big),\qquad O^B_a(\varepsilon)=\partial_{J_a}I^B(\varepsilon;J)\big|_0,\qquad [O_a]_L=\lim_{\varepsilon\to0}[O_a]_{\varepsilon,L}.
$$

It is an element of the complex of observables at scale $L$, $\big(\mathcal O(\mathcal E)[[\hbar]],\,Q+\{I[L],\cdot\}_L+\hbar\Delta_L\big)$.

## 2. The transfer of operators

Apply the three steps of the transfer to $Z(J)$ and differentiate. With $\rho_L(F)=\mathcal P_L(FZ)/\mathcal P_L(Z)$ as in *Torsors and existence*:

| step | action on an observable at scale $L$ | at the cutoff |
|---|---|---|
| dressing | $[O]_L\mapsto\Upsilon_L[O]_L$ | $O^B(\varepsilon)\mapsto\Upsilon_\varepsilon O^B(\varepsilon)$ |
| change of gauge | transport along the family over the interval; the generator has one marked edge $R_t$, which may end on the operator | counterterms linear in $J$ along the path, fixed by formula (5) of *Gauge paths* |
| pushforward | $[O]_L\mapsto\rho_L([O]_L)$: connected graphs through the operator, edges $\kappa_Lh'$, restricted to $\mathcal E_{\rm hol}$ | $O^B(\varepsilon)\mapsto\rho_\varepsilon(O^B(\varepsilon))$ |

The first and third commute with the flow between any two scales:

$$
\Upsilon_L[O]_{\varepsilon,L}=[\Upsilon_\varepsilon O^B]^{\rm tw}_{\varepsilon,L},\qquad
\rho_L\big([O]_{\varepsilon,L}\big)\,Z_{\rm hol}[\varepsilon,L]=e^{\hbar\partial_{P^H_{\varepsilon,L}}}\,\mathcal P_\varepsilon\big(O^B(\varepsilon)e^{I^B(\varepsilon)/\hbar}\big).
$$

So the operator with all its mixing counterterms is transferred at the cutoff, and its flow on the holomorphic side has a limit without any further subtraction.

**Theorem D.** Let $I$ be a quantization at $\xi_0$.

1. The transfer is a quasi-isomorphism from the observables of the physical theory at $\xi_0$ to those of $\tau(I)$, at every scale, compatible with the flow, with the filtration by powers of $\hbar$ and with the base ring. Modulo $\hbar$ and on local representatives it is $\rho$.
2. Consequently the spectral sequences of the $\hbar$-filtration agree from $E_1$ on: $E_1$ is the classical cohomology of local operators (the holomorphic, or semi-chiral, operators), and $d_1,d_2,\dots$ are the loop corrections to the supercharge.
3. Let $O$ be a classical cocycle. Any two renormalizations of $O$ in the physical theory (different schemes, finite counterterms, mixings) have transfers that differ by an exact observable plus $\hbar$ times a cocycle. In cohomology the only freedom is a finite, upper-triangular, $\hbar$-dependent mixing among classes.
4. An operator whose classical image is exact admits a choice of quantum-exact completion. A specified quantum lift need not have an exact transfer: its primitive must solve the order-by-order obstruction equations in Stage 22.

*Proof.* (1) Theorem A over $\mathbb C[J]/J^2$ with $J$ of either parity, and Lemma 1 of *Torsors and existence* for functionals that are not translation invariant. (2) follows because the map is filtered and a quasi-isomorphism modulo $\hbar$. (3) Two source-extended quantizations with the same reduction modulo $\mathfrak m$ differ, at the first order in $\hbar$ where they differ, by a class in $H^0$ of the deformation complex over $\mathbb A$, which for $\mathbb C[J]/J^2$ is the cohomology of local operators. (4) requires the corrected completion/obstruction argument in Stage 22; it does not follow for an arbitrary quantum lift from (1). $\square$

**Products.** Over $\mathbb C[J_1,J_2]/(J_1^2,J_2^2)$ the coefficient of $J_1J_2$ is the renormalized product with its contact terms, and Theorem A(4) gives its transfer. For disjoint supports the pushforward edges $\kappa_Lh'$ between the two operators are Gaussians of width $\sqrt L$ and vanish as $L\downarrow0$, so the transfer is compatible with the factorization product. I state this; the estimate is not written out.

## 3. What happens to the counterterms

On the holomorphic side the source vertices can carry several $\beta$ or $B$ legs, so graphs with more than one loop occur. Two cited results say they need no counterterm: Williams, Thm 3.4, at one loop, and Wang, *Feynman graph integrals on $\mathbb C^d$* (arXiv:2401.08113), for all graphs built from holomorphic vertices and the $\bar\partial^*$ propagator. Stage 22 now checks Wang v4, Theorem 5 and Corollary 4 explicitly for finite smeared BPS-letter insertions with arbitrary finite holomorphic derivative order and compact bulk switching functions; see [source-realization-note.tex](../stage22/source-realization-note.tex). This establishes distributional UV convergence for those graphs, not a diagonal pullback defining a coincident product.

On the physical side each of the following is a class of counterterms, and each is exact in the twisted complex:

| physical counterterm | reason it is exact at $\xi_0$ |
|---|---|
| wave-function renormalization | generated by a rescaling of fields against antifields |
| gauge coupling, i.e. the $\beta$ function | the Yang–Mills action is $Q_{\rm tw}$-exact; on the holomorphic side $S_{\rm BF}=\delta N$ (Stage 5) |
| chiral superpotential couplings | the chiral vertex is $Q_s$-exact (Stage 3) |
| $D$-term (Kähler) operators | top components of real multiplets are $Q_s$-exact |
| mixing among operators in long multiplets | they are not in the cohomology |

What remains are classes in the cohomology: antichiral superpotential couplings in the action, and finite mixing among holomorphic operators.

## 4. Example already computed

The anomaly of a charged chiral multiplet (Stage 6) is the instance of Theorem D(2) with $d_1\ne0$. The physical computation needs four families of graphs, a subtraction at the cutoff, and regulator-dependent constants $\log\tfrac32$ that cancel only in the sum; the holomorphic computation is one finite wheel. Both give $4X/16\pi^2$ (the first version said $8X$: the six orderings of a wheel count every graph twice; see Stage 11).

## Proof boundary

Current status: the finite-cutoff formulas in §§1–2 are algebraic. The quantum quasi-isomorphism additionally uses compatible local source renormalization and complete filtrations. Theorem D(4) has been corrected above; see Stage 22 for the full argument.

Stated without a written estimate: compatibility with the factorization product.

Cited: the all-loop finiteness on the holomorphic side.

Not done: an explicit $d_1$ on a named composite operator of a gauge theory; the table of §3 beyond the reasons given (no loop computation of a specific counterterm and its primitive).

