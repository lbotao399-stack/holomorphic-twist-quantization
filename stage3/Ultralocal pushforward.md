# Ultralocal pushforward along the acyclic sector

Flat Euclidean four-space, constant coefficients, weight $e^{I/\hbar}$, notation of *Twist as specialization*. This note is general: it applies to any free complex that splits as in Stage 1, R3, and is used for the Wess–Zumino model here and for gauge theory in Stage 4.

## Setting

$(\mathcal E,Q)$ is a free BV complex; $M$ is the matrix of $Q$ on linear functionals. A **split gauge** consists of

- a projector $\Pi$ on linear functionals, $[M,\Pi]=0$, self-adjoint for the BV pairing; write $\mathcal E=\mathcal E_{\rm hol}\oplus\mathcal E_{\rm ac}$ for the dual decomposition, so $\Pi$ is restriction of linear functionals to $\mathcal E_{\rm hol}$;
- a **constant** matrix $h'$ of degree $-1$ with $Mh'+h'M=1-\Pi$, $h'^2=0$, $h'\Pi=\Pi h'=0$, self-adjoint;
- a gauge fixing operator $G_H=\Pi G_H\Pi$ of the minimal part: $G_H^2=0$, $[M,G_H]=q^2\Pi$.

Then $G_{\rm split}=G_H+q^2h'$ is a gauge fixing operator of $(\mathcal E,Q)$, and its propagator is the sum

$$
P_{L,L'}=P^{H}_{L,L'}+P^{\rm ac}_{L,L'},\qquad P^{\rm ac}_{L,L'}=(\kappa_L-\kappa_{L'})\,h',\qquad P^{\rm ac}_{L,\infty}=\kappa_L\,h' .
$$

The acyclic propagator from scale $L$ to infinity is the constant matrix $h'$ times the heat kernel at time $L$: a smooth Gaussian of width $\sqrt L$.

Operators on $\mathcal O(\mathcal E)$: $\partial_{h'}=-\tfrac12\{\mathsf h',\Delta_0\}$ and $\partial_{G_H}=-\tfrac12\{\mathsf G_H,\Delta_0\}$ are the contraction operators; $N_H$ is the derivation induced by $\Pi$; $\Delta^H=-\tfrac12[N_H,\Delta_0]$ and $\Delta^{\rm ac}=\Delta_0-\Delta^H$ are the two parts of the BV Laplacian; $R$ is the algebra map induced by $\Pi$, i.e. restriction of functionals to $\mathcal E_{\rm hol}$.

## Lemma

1. $[Q,\partial_{h'}]=\Delta^{\rm ac}$ and $[Q,\partial_{G_H}]=q^2\Delta^H$.
2. $RQ=QR$, $R\Delta^H=\Delta^HR=\Delta_0R$, $R\,\partial_{G_H}=\partial_{G_H}R$.
3. $\partial_{h'}$ commutes with $\partial_{G_H}$ and with $\Delta^H$; $\partial_{G_H}$ commutes with $\Delta^{\rm ac}$.

*Proof.* (1) $[Q,\mathsf h']$ is the derivation induced by $1-\Pi$, the number operator $N_{\rm ac}$ of acyclic legs, and $[N_{\rm ac},\Delta_0]=-2\Delta^{\rm ac}$ because $\Pi$ is self-adjoint; $[Q,\Delta_0]=0$. The second identity is the same with $[Q,\mathsf G_H]=q^2N_H$. (2) $\Pi$ commutes with $M$; for a second-order operator with kernel $k$, restricting after applying it replaces $k$ by $(\Pi\otimes\Pi)k$, which is the kernel of $\Delta^H$, respectively leaves the kernel of $\partial_{G_H}$ unchanged. (3) The kernels live in complementary blocks. $\square$

## Theorem

Let $\{I[L]\}$ be a quantization in the gauge $G_{\rm split}$: $Z[L']=e^{\hbar\partial_{P_{L,L'}}}Z[L]$, $(Q+\hbar\Delta_L)Z[L]=0$. Define

$$
Z_{\rm hol}[L]=R\,e^{\hbar\kappa_L\partial_{h'}}Z[L],\qquad I_{\rm hol}[L]=\hbar\log Z_{\rm hol}[L]\in\mathcal O(\mathcal E_{\rm hol})[[\hbar]] .
$$

Then

1. $Z_{\rm hol}[L']=e^{\hbar\partial_{P^H_{L,L'}}}Z_{\rm hol}[L]$;
2. $(Q+\hbar\Delta^H_L)Z_{\rm hol}[L]=0$;
3. modulo $\hbar$ and as $L\downarrow0$, $I_{\rm hol}[L]$ tends to the classical interaction with the acyclic variables eliminated by the tree sum with propagator $h'$;
4. the construction is linear over any base ring.

*Proof.* (1) $P^{\rm ac}_{L,L'}+P^{\rm ac}_{L',\infty}=P^{\rm ac}_{L,\infty}$ and Lemma (3) give $e^{\hbar\kappa_{L'}\partial_{h'}}Z[L']=e^{\hbar\partial_{P^H_{L,L'}}}e^{\hbar\kappa_L\partial_{h'}}Z[L]$; apply $R$ and Lemma (2). (2) By Lemma (1), $(Q+\hbar\Delta_L-\hbar\Delta^{\rm ac}_L)\,e^{\hbar\kappa_L\partial_{h'}}=e^{\hbar\kappa_L\partial_{h'}}(Q+\hbar\Delta_L)$, so $(Q+\hbar\Delta^H_L)$ annihilates $e^{\hbar\kappa_L\partial_{h'}}Z[L]$; apply $R$ and Lemma (2). (3) is the tree part of the definition. (4) is clear. $\square$

## Remarks

**No new divergence.** $\kappa_Lh'$ is a smooth kernel for $L>0$, so the contraction is finite on the scale-$L$ functional. Nothing is renormalized again; the statement is exact at each $L$.

**Locality.** Every acyclic edge is a Gaussian of width $\sqrt L$ times a constant matrix. Expanding the external inputs about a common point gives a small-$L$ asymptotic expansion of $I_{\rm hol}[L]$ in local functionals. Acyclic loops contribute coefficients like $L^{-2}$, which Costello's locality axiom allows. This argument is standard but is not written out in detail here.

**Why $h'$ must be constant.** If the gauge fixing operator on the acyclic part were not divisible by $q^2$, the propagator to infinite scale would be long-range and the result would not be asymptotically local. By Stage 1, $h'$ is constant for chiral and vector multiplets.

**What is not said.** That the map is an equivalence of quantization spaces needs the comparison of deformation complexes (contractible pairs drop out of local BRST cohomology, Barnich–Brandt–Henneaux); that is Stage 5.

## Checks

`check_push.py`, exact arithmetic on the two-mode split complexes at a generic rational momentum:

| What | How |
|---|---|
| Lemma (1), (2) | all monomials of degree $\le2$ (545 chiral, 1201 vector) |
| Lemma (3) | random quartics |
| $R\,\partial_{h'}R=0$ | all monomials of degree $\le2$ |
| Theorem (1), (2) | random closed $Z$ at scale $L$, flowed to $L'$ in the split gauge, pushed forward at both scales |

## Proof boundary

Established: the theorem as stated, for any split gauge with constant $h'$; the hypotheses for the free chiral and Abelian vector multiplets with the splitting of Stage 1.

Not established here: the locality remark in full detail (now proved in Stage 13, in the parametrix form of the definition of a theory); the equivalence statement; anything about which classical holomorphic theory results in the gauge case (Stage 4).
