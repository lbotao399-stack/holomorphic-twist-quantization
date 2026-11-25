# Stage 1 — free-level algebra of the holomorphic twist

Flat Euclidean four-space, free theories, one commuting chiral supersymmetry ghost $\xi$ (undotted), all other rigid ghosts zero. Two models: the free chiral multiplet $(\phi,\psi,F;\bar\phi,\bar\psi,\bar F)$ and the free Abelian vector multiplet $(V_\mu,\lambda,\bar\lambda,D)$ with ghost $c$, antighost $c'$ and multiplier $B$. The free non-Abelian complex is the Abelian one tensored with the Lie algebra, so nothing changes at this level.

Every statement below is a polynomial matrix identity over $\mathbb C[q_1,\dots,q_4]$ and was checked exactly with sympy. Logs: `check_a.json`, `check_bc.json`, `controls.json`.

## Conventions

Two-component spinors, $\sigma^\mu=(\vec\sigma,i)$, $\bar\sigma^\mu=(-\vec\sigma,i)$, the same as in the $\mathcal N=4$ volumes. The supersymmetry coefficients are not assumed: each model is written with undetermined coefficients and the classical master equation $(S,S)=0$ is solved for them. The solution is

$$
\begin{aligned}
&\text{chiral:}&& S_0=\partial\bar\phi\,\partial\phi+i\bar\psi\bar\sigma^\mu\partial_\mu\psi+\bar FF,\quad
\delta\phi=\xi\psi,\ \ \delta\psi=\xi F,\ \ \delta\bar\psi=i\,\bar\sigma^\mu\xi\,\partial_\mu\bar\phi,\ \ \delta\bar F=-i\,(\bar\sigma^\mu\xi)\,\partial_\mu\bar\psi,\\
&\text{vector:}&& S_0=\tfrac14F_{\mu\nu}F_{\mu\nu}+i\bar\lambda\bar\sigma^\mu\partial_\mu\lambda-\tfrac12D^2,\quad
\delta V_\mu=\partial_\mu c+\xi\sigma^\mu\bar\lambda,\ \ \delta\lambda=-iF_{\mu\nu}\sigma^{\mu\nu}\xi+D\xi,\ \ \delta D=i\,\xi\sigma^\mu\partial_\mu\bar\lambda .
\end{aligned}
$$

$M$ denotes the matrix of $(S,\cdot)$ on linear coordinate functions at momentum $q$; $M=M_{\rm BV}+M_s$ with $M_s$ the part linear in $\xi$. A gauge fixing operator is a polynomial matrix $G$ of twisted degree $-1$ with $G^2=0$, $[M,G]=q^2$, self-adjoint for the BV pairing (Costello–Gwilliam II, Def. 4.4.0.5).

For the splitting fix $\xi=(1,0)$ and put $w=\bar\sigma^\mu q_\mu\,\xi$, i.e. $w_1=-q_3+iq_4$, $w_2=-(q_1+iq_2)$, with partners $v_1=-(q_3+iq_4)$, $v_2=-(q_1-iq_2)$, so $q^2=w_1v_1+w_2v_2$.

## Results

**R1. A half-supersymmetric Lorenz gauge.** With gauge fermion $\Psi=c'(\partial\!\cdot\!V+\kappa D-\tfrac{b}{2}B)$, the twist adds the field–field term $(\kappa-i)\,c'\,\xi\sigma^\mu\partial_\mu\bar\lambda$ to the gauge-fixed Hessian. It vanishes exactly at $\kappa=i$, and $q^2H_0^{-1}$ is then polynomial exactly at $b=0$:

$$
\Psi_\xi=c'\,(\partial\!\cdot\!V+iD),\qquad G_\xi=\begin{pmatrix}0&0\\ q^2H_0^{-1}&0\end{pmatrix}.
$$

No $B^2$ term is needed: the auxiliary $D$ supplies the Feynman smearing. For this $G_\xi$: polynomial of order two, $G_\xi^2=0$, $[M_{\rm BV},G_\xi]=q^2$, and $[M_s,G_\xi]=0$. In ordinary Lorenz–Feynman gauge ($\kappa=0$, $b=1$) the last identity fails. The two are joined by the family $\Psi_s=c'(\partial\!\cdot\!V+isD-\tfrac{1-s^2}{2}B)$, polynomial for every $s$. For the chiral multiplet $G=q^2H_0^{-1}$ commutes with $M_s$ with no choice to make.

**R2. Dressing identity.** With $C=(1-e^{-Lq^2})/q^2$ and $\kappa_L=e^{-Lq^2}$,

$$
(M_{\rm BV}+M_s)\,U_L=U_L\,(M_{\rm BV}+\kappa_LM_s),\qquad U_L=1-C\,G_\xi M_s,\quad U_L^{-1}=1+C\,G_\xi M_s ,
$$

and $(G_\xi M_s)^2=0$. This is the free-level core of "twist = specialization": it is the Translation Ward operator argument with $\partial_\mu$ replaced by the linear chiral supercharge.

**R3. Splitting.** By the perturbation lemma (four constant unit pairs in the chiral case, eight in the vector case) the twisted complex splits as complexes of free $\mathbb C[q]$-modules,

$$
(W,M)=(\mathcal H,D_{\mathcal H})\oplus(\mathcal A,M|_{\mathcal A}),\qquad \operatorname{rank}\mathcal H=8 ,
$$

with a projector $\Pi$ that commutes with $M$ and is self-adjoint for the BV pairing; the induced pairing on $\mathcal H$ is constant and nondegenerate. $D_{\mathcal H}$ is linear in $(w_1,w_2)$ alone and $\mathcal H$ is free of rank two over the exterior algebra they generate: two Koszul complexes, with no map between them. The contracting homotopy $h'$ of $\mathcal A$ is a constant matrix.

Leading coordinates of the minimal generators (twisted degree):

| | $-2$ | $-1$ | $0$ | $+1$ |
|---|---|---|---|---|
| vector | $c^+$ | $\lambda_2$; $V^+_{1}-iV^+_{2}$, $V^+_{3}+iV^+_{4}$ | $V_1+iV_2$, $V_3-iV_4$; $\lambda_2^+$ | $c$ |
| chiral | $\bar F-\psi_1^+$ | $\bar\psi_{1,2}$; $\bar\phi^+$ | $\bar\phi$; $\bar\psi^+_{1,2}$ | $\psi_1+\bar F^+$ |

So the field $B^{2,0}$ of holomorphic BF theory is the antifield $\lambda_2^+$ of a gaugino component.

**R4. The physical gauge induces $\bar\partial^*$.** Compressing the physical gauge fixing operator to the minimal part gives exactly the Dolbeault adjoint:

$$
\pi'\,G_\xi\,\iota'=\bar\partial^*\quad(\text{linear in }v_1,v_2\text{ only, square zero}).
$$

**R5. Path of gauge fixing operators to the split gauge.** Put

$$
G_{\rm mid}=\Pi G_\xi\Pi+(1-\Pi)G_\xi(1-\Pi),\qquad G_{\rm split}=\iota'\bar\partial^*\pi'+q^2h' .
$$

All three are gauge fixing operators of order two. $G_\xi$ and $G_{\rm mid}$ anticommute, and $G_{\rm mid}$ and $G_{\rm split}$ anticommute, so both straight segments

$$
(1-s)G_\xi+sG_{\rm mid},\qquad(1-s)G_{\rm mid}+sG_{\rm split}
$$

consist of gauge fixing operators for all $s$. For the chiral multiplet $G_\xi$ and $G_{\rm split}$ anticommute directly. For the vector multiplet they do not, and $q^2\nmid\{G_\xi,G_{\rm split}\}M$, so the one-step square-zero path does not exist; the two-step path does.

A general fact used here: for two gauge fixing operators $G_0,G_1$ with $N=\{G_0,G_1\}$, the operator $(1-s)G_0+sG_1-s(1-s)NM/q^2$ squares to zero and has commutator $q^2$ with $M$; it is polynomial iff $q^2\mid NM$.

## What this changes in the plan

- Step 1 holds as planned, with the sharper statement $b=0$.
- Step 3 no longer has an open point at free level: the path is explicit, piecewise linear, and stays inside Costello–Gwilliam's definition, so their fibration theorem applies without relaxing $(Q^{\rm GF})^2=0$.
- Step 4 is cleaner than expected: the acyclic propagator in the split gauge is $h'e^{-Lq^2}$ with constant $h'$.
- R4 was not anticipated. It says the first leg only switches off the propagators between $\mathcal H$ and $\mathcal A$.

## Proof boundary

Established: R1–R5 as exact identities for the two free models, at $\xi=(1,0)$ for R3–R5 (no loss by rotation covariance), with the splitting produced by the Moore–Penrose homotopy of the constant part of $M$.

Not established here:
- anything interacting; the tree-level reduction to holomorphic BF is stage 4;
- that the one-step path fails for every splitting of the vector multiplet (I have a hand argument from the ghost sector, not a machine check);
- the translation of $\Psi_\xi$ to Weinberg's four-component conventions (there $\delta D=i\bar\alpha\gamma_5\slashed\partial\lambda$, so the sign of $i$ is fixed by the chirality of $\xi$);
- charged matter in the gauge sector (enters only through interactions).

## Reproduce

```
python3 check_a.py     # R1, R2
python3 check_bc.py    # R3, R4, R5
python3 controls.py    # negative controls
```

`bvlin.py` is the graded engine (two-mode truncation, antibracket with left/right derivatives), `models.py` builds the actions and solves the master equation, `split.py` does the perturbation-lemma splitting.
