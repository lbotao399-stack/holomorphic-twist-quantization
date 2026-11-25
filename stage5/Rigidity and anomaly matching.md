# Rigidity and anomaly matching

Pure $\mathcal N=1$ super Yang–Mills on flat Euclidean four-space, notation of Stages 1–4. $\mathcal E=\mathcal E_{\rm hol}\oplus\mathcal E_{\rm ac}$, $h'$ the constant contracting homotopy, $R$ restriction to $\mathcal E_{\rm hol}$. The reduced classical theory is holomorphic BF theory with fields $A=(c,A^{0,1},A^{0,2})$, $B=(B^{2,0},B^{2,1},B^{2,2})$.

Stage 4 showed that "quantize then twist" produces *a* quantization of holomorphic BF theory in the gauge $\bar\partial^*$. This note shows that, within the natural class, there is only one, and identifies the obstruction class.

## 1. Deformation complexes

The deformation complex of a classical theory is ${\rm Def}=(\mathcal O_{\rm loc},\,Q+\{I,\cdot\})$, translation-invariant local functionals modulo constants.

**Lemma 1 (free part).** Let $N_{\rm ac}$ be the derivation induced by $1-\Pi$, the number of acyclic legs. Then $[Q_{\rm tw},\mathsf h']=N_{\rm ac}$ on $\mathcal O_{\rm loc}(\mathcal E)$, and $R$ is a deformation retraction of $(\mathcal O_{\rm loc}(\mathcal E),Q_{\rm tw})$ onto $(\mathcal O_{\rm loc}(\mathcal E_{\rm hol}),\bar\partial)$ with homotopy $\mathsf h'N_{\rm ac}^{-1}$ on the part of positive acyclic arity.

*Proof.* The identity is $Mh'+h'M=1-\Pi$ (Stage 1). $\mathsf h'$ is a constant-coefficient derivation, so it commutes with translations and acts on local functionals modulo total derivatives. It preserves acyclic arity, on which $N_{\rm ac}$ is invertible away from zero. $\square$

**Lemma 2 (interacting).** ${\rm Def}(\mathcal E_{\rm tw})$ and ${\rm Def}(\mathcal E_{\rm hol})$ are quasi-isomorphic.

*Proof.* $\{I,\cdot\}$ raises the number of fields. The filtration by arity is complete and Lemma 1 is a retraction on the associated graded, so the homological perturbation lemma applies. The transferred differential is the one of the transferred $L_\infty$ structure, which by Stage 4 is $\bar\partial+\{I_{\rm BF},\cdot\}$. $\square$

This is the statement that contractible pairs drop out of local BRST cohomology (Barnich–Brandt–Henneaux), with an explicit constant homotopy. All maps commute with the three gradings of Stage 4, so the statement holds sector by sector.

## 2. The symmetric marginal complex of holomorphic BF

Restrict to local functionals that are translation invariant, invariant under the rotations fixing $\xi_0$, of twisted degree $k$, and of weight $w=4+k$ (marginal). With the table of Stage 4 the possible types are:

| degree | types |
|---|---|
| $-1$ | $B^{2,2}c$, $B^{2,1}\!\cdot\!A^{0,1}$, $B^{2,0}A^{0,2}$ |
| $0$ | $B^{2,0}\,\bar\partial A^{0,1}$, $B^{2,1}\,\bar\partial c$, $(\partial^*\!A^{0,1})^2$; $B^{2,2}cc$, $B^{2,1}cA^{0,1}$ (two orderings), $B^{2,0}A^{0,1}A^{0,1}$, $B^{2,0}cA^{0,2}$ (two orderings) |
| $1$, no $B$ leg | $c\,\partial A\,\partial A$ in its rotation-invariant contractions, $c\,\partial c\,\partial A^{0,2}$, $c\,\Box\,\partial^*\!A$ |

So $\dim C^{-1}=3$ and $\dim C^{0}=9$ for single-trace functionals of a matrix Lie algebra. Each is realised as $R$ of a functional of the original fields, and the differential is the bracket with the reduced action.

**Proposition (machine computation).**

1. $\delta:C^{-1}\to C^0$ is injective and $\ker(\delta|_{C^0})$ is three-dimensional. Hence
$$H^{-1}=0,\qquad H^{0}=0 .$$
2. The reduced action is exact: $S_{\rm BF}=\delta(N)$ for a combination $N$ of the three generators of degree $-1$.
3. Among degree-one functionals without $B$ legs the closed ones form a two-dimensional space: $\delta\big((\partial^*\!A)^2\big)$ and
$$\mathcal A=\epsilon^{\mu\nu\rho\sigma}\operatorname{tr}\big(c\,\partial_\mu V_\nu\partial_\rho V_\sigma\big)\Big|_{\rm hol}-\tfrac i2\,(\sigma^{\mu\nu})_{12}\operatorname{tr}\big(c\,\partial_\mu c\,\partial_\nu\lambda_2\big)\Big|_{\rm hol},$$
so $H^1$ without $B$ legs is one-dimensional, spanned by $[\mathcal A]$. The first term alone is not closed.

Item 2 is the infinitesimal form of a familiar fact: $S_{\rm BF}$ is linear in $B$, and the rescaling that it generates is a symmetry of the BV pairing, so multiplying the action by a constant is a trivial deformation. Consequently there is no freedom to renormalize the overall coefficient, and no coupling to run.

The enumeration of types is by hand (weights and charges); the completeness of the degree-zero basis is supported by two machine checks: $\delta(C^{-1})$ and $S_{\rm BF}$ lie in its span.

## 3. Uniqueness

Call a quantization of holomorphic BF theory in the gauge $\bar\partial^*$ **admissible** if it is translation invariant, invariant under the rotations fixing $\xi_0$, of twisted degree zero, and almost homogeneous of weight four (finite powers of scale logarithms allowed, no dimensionful constants — the normalization of *Strictly marginal central ghosts*).

**Theorem (uniqueness).** Any two admissible quantizations are homotopic.

*Proof.* By Costello–Gwilliam II, Theorem 7.5.0.1, the lifts of an order-$n$ quantization to order $n+1$ form a torsor for the deformation complex; in the admissible class this is the symmetric marginal complex, tensored with polynomials in the scale logarithm. Its $H^0$ vanishes by the Proposition, so two lifts of homotopic quantizations are homotopic. Induct on $n$, starting from the common classical theory. $\square$

**The direct quantization is admissible and exists.** Every vertex of $S_{\rm BF}$ has one $B$ leg and every propagator joins an $A$ leg to a $B$ leg, so connected graphs have at most one loop. By Williams, *Renormalization for holomorphic field theories*, Theorem 3.4, the one-loop effective interaction in the gauge $\bar\partial^*$ exists with no counterterms, hence is exactly homogeneous. By his Proposition 4.4 the obstruction is the sum of wheels with three vertices. It has no external $B$ leg, so its class lies in the span of $[\mathcal A]$, with coefficient the symmetric trace of the adjoint representation, which vanishes.

## 4. Anomaly matching

By Lemma 2 and the naturality of the obstruction, the obstruction class of the twisted theory on $\mathcal E$ corresponds to that of the holomorphic theory. The Proposition identifies where it can live: without $B$ legs there is exactly one class, and its representative is forced. Its leading term is the restriction of the consistent gauge anomaly $\epsilon\operatorname{tr}(c\,dV\,dV)$; on $(0,1)$-forms $dV\wedge dV$ reduces to $\partial A\wedge\partial A$, the form found by Williams (§4.2.1: the holomorphic anomaly is $\int\operatorname{Tr}_V(\alpha\,\partial A\,\partial A)$, cohomologous to $\operatorname{Tr}(\alpha F_AF_A)$). The second term of $\mathcal A$ contains the gaugino component $A^{0,2}$; it is the image of the $\xi$-dependent part of the supersymmetrized anomaly and is required for closure.

With chiral matter in a representation $\mathcal R$ the coefficient of $[\mathcal A]$ in the gauge sector is the one of *Chiral anomaly*: the leading term carries $-\,i\operatorname{tr}_{\mathcal R}(t^3)/24\pi^2$ in that note's normalization. I have not compared this number with a holomorphic computation: Williams' paper gives the class, not a prefactor, and the matter sector of the reduced theory is not built here.

## 5. The statement for super Yang–Mills

**Theorem.** Let $\mathfrak g$ be a matrix Lie algebra. Assume

- (H1) an equivariant quantization of $\mathcal N=1$ super Yang–Mills exists in Lorenz–Feynman gauge, admissible in the sense above;
- (H2) Costello–Gwilliam's fibration theorem applies along the three explicit paths of gauge fixing operators of Stage 1, with $\xi$ as a parameter and within the admissible class;
- (H3) the pushforward of Stage 3 is compatible with the torsor structure of that theorem.

Then the quantization of holomorphic BF theory obtained from it by the chain of Stage 4 is homotopic to the direct, counterterm-free, one-loop quantization in the gauge $\bar\partial^*$. In this sense quantization commutes with the holomorphic twist.

*Proof.* By Stage 4 the chain yields a quantization of holomorphic BF theory in the gauge $\bar\partial^*$ with the scalar heat kernel. All maps in the chain preserve the gradings and the scaling, so it is admissible. Apply the uniqueness theorem. $\square$

| Link | Status |
|---|---|
| half-supersymmetric gauge, paths of gauge fixing operators | proved for the free complexes, machine-checked (Stage 1) |
| twist is specialization | proved; operator identities machine-checked (Stage 2) |
| ultralocal pushforward | proved; machine-checked (Stage 3) |
| classical limit is holomorphic BF | proved by symmetry; machine-checked through arity four (Stage 4) |
| $H^{-1}=H^0=0$, $S_{\rm BF}$ exact, $H^1$ without $B$ legs | machine computation; type enumeration by hand (this note) |
| deformation complexes agree | proved by the perturbation lemma, using a standard fact on transferred structures |
| transport along paths; torsor structure; (H3) | cited or assumed |
| existence (H1) | assumed; *All-order QME* |

## Checks

`check_def.py`: exact linear algebra on colour-ordered momentum modes. A functional is recorded by its part of arity $\le3$ on a three-point mode set and by the arity-four part of its differential on the colour-ordered sector of a four-point set.

- nine independent degree-zero and three independent degree-$(-1)$ functionals;
- rank of $\delta$ on $C^{-1}$ is $3$; kernel of $\delta$ on $C^0$ has dimension $3$;
- control: dropping one generator from $C^{-1}$ gives $\dim H^0=1$;
- six independent $B$-free degree-one functionals, two closed, one of them $\delta$ of a degree-zero functional.

## Proof boundary

Established: Lemmas 1–2; the Proposition as a computation in the stated sector for single-trace functionals of matrix Lie algebras; the uniqueness theorem given the cited torsor structure; the Theorem given (H1)–(H3).

Not established here:

- (H1)–(H3). In particular (H3) and the admissible version of the fibration theorem are not re-derived;
- $H^1$ with $B$ legs, which needs five-point mode sets; it matters for existence at higher orders, not for uniqueness;
- that admissibility is preserved by each map of the chain, beyond the remark that all of them are homogeneous;
- the numerical comparison of the anomaly coefficient with a holomorphic computation;
- matter, and observables (Stage 6).
