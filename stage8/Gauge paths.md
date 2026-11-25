# Gauge paths: proof of H2

H2 was: "Costello–Gwilliam's fibration theorem applies along the explicit paths of gauge fixing operators." This note replaces the citation by a direct proof in the constant-coefficient setting, with the homotopy written at finite cutoff. Notation of *Twist as specialization*: for a matrix $X$ on linear functionals, $\partial_X$ is the contraction operator with kernel $(X\otimes1)K_0$, so $\partial_{P_{L,L'}}=\partial_{GC_{L,L'}}$ and $\Delta_L=\partial_{\kappa_L}$. The parity of $\partial_X$ is opposite to that of $X$. Brackets are graded commutators: $[Q,\partial_X]=\partial_{[M,X]}$, and all contraction operators graded-commute.

## 1. Setting

$(\mathcal E,Q)$ is a constant-coefficient free BV complex with matrix $M$. A **path** is a family $G_t$, $t\in[0,1]$, polynomial in $t$, of odd self-adjoint constant-coefficient operators with

$$
G_t^2=0,\qquad[M,G_t]=q^2\qquad\text{for all }t .
$$

Then $[M,\dot G_t]=0$ and $G_t\dot G_t+\dot G_tG_t=0$. Put

$$
T_{L,L'}=\int_L^{L'}l\,\kappa_l\,dl,\qquad R_t(L,L')=G_t\dot G_t\,T_{L,L'},\qquad \Delta^{\dot G}_L=\partial_{\dot G_t\kappa_L},\qquad \nabla_t=\partial_t-\hbar L\,\Delta^{\dot G}_L .
$$

**The paths used.** (a) $G_\xi\to G_{\rm mid}\to G_{\rm split}$ on the twisted complex, each leg a straight line between anticommuting operators; for chiral multiplets $G_{\rm mid}=G_{\rm split}$. (b) $\Psi_s=c'(\partial\!\cdot\!V+isD-\tfrac{1-s^2}2B)$ on the untwisted complex, from Lorenz–Feynman gauge to $G_\xi$ (Stage 1, R1). `check_paths.py` verifies for (a), symbolically in the momenta and in $t$: $G_t^2=0$, $[M,G_t]=q^2$, $[M,\dot G]=0$, $[M,G_t\dot G]=q^2\dot G$, the adjointness of $G_t$ and of $G_t\dot G$, and homogeneity of weight one.

## 2. The identity

**Lemma 1.** $\ \partial_t\,\partial_{P_t(L,L')}=[Q,\partial_{R_t(L,L')}]+L'\Delta^{\dot G}_{L'}-L\,\Delta^{\dot G}_L .$ Here $\partial_{R_t}$ is odd, so the bracket is an anticommutator, and $\Delta^{\dot G}_L$ is even.

*Proof.* $[M,G_t\dot G_t]=q^2\dot G_t$, and $\int_L^{L'}l\,q^2\kappa_l\,dl=L\kappa_L-L'\kappa_{L'}+C_{L,L'}$ by parts. Hence $\dot G_tC_{L,L'}=[M,G_t\dot G_tT_{L,L'}]+L'\kappa_{L'}\dot G_t-L\kappa_L\dot G_t$; apply $X\mapsto\partial_X$. $\square$

The derivative of the propagator along the path is exact up to two boundary terms, one at each scale. The primitive $R_t$ is a smooth kernel with one more power of the proper time than the propagator, so it is less singular. This is the $dt$-component of the propagator of the family over $\Omega^*([0,1])$: the generalized Laplacian is $[Q+d_t,G_t]=q^2+dt\,\dot G_t$, its heat kernel is $(1-l\,dt\,\dot G_t)\kappa_l$, and $\Delta^{\dot G}_L$ is the $dt$-component of the scale-$L$ BV Laplacian.

## 3. Families over the interval, at finite cutoff

**Definition.** A family over the interval is a pair $Z_t[L]=e^{I_t[L]/\hbar}$, $Y_t[L]=\hbar^{-1}H_t[L]\,Z_t[L]$ with

$$
\begin{aligned}
&Z_t[L']=e^{\hbar\partial_{P_t(L,L')}}Z_t[L],\qquad Y_t[L']=e^{\hbar\partial_{P_t(L,L')}}Y_t[L]+\hbar\,\partial_{R_t(L,L')}Z_t[L'],\\
&(Q+\hbar\Delta_L)Z_t[L]=0,\qquad \nabla_tZ_t[L]=(Q+\hbar\Delta_L)Y_t[L],
\end{aligned}
$$

and asymptotic locality of $I_t[L]$, $H_t[L]$ as $L\downarrow0$. This is a one-simplex of theories in the sense of Costello. Its content: along the path the effective weight changes by the Gaussian operator $\hbar L\Delta^{\dot G}_L$ and a BV-exact term with generator $H_t[L]$.

**Lemma 2 (regularized homotopy formula).** Let $Z^B_t(\varepsilon)$, $Y^B_t(\varepsilon)$ be any bare data and

$$
Z_t[\varepsilon,L]=e^{\hbar\partial_{P_t(\varepsilon,L)}}Z^B_t(\varepsilon),\qquad Y_t[\varepsilon,L]=e^{\hbar\partial_{P_t(\varepsilon,L)}}Y^B_t(\varepsilon)+\hbar\,\partial_{R_t(\varepsilon,L)}Z_t[\varepsilon,L].
$$

With the cutoff defects $\Theta_t=(Q+\hbar\Delta_\varepsilon)Z^B_t$ and $\Xi_t=\nabla_tZ^B_t-(Q+\hbar\Delta_\varepsilon)Y^B_t$,

$$
(Q+\hbar\Delta_L)Z_t[\varepsilon,L]=e^{\hbar\partial_P}\Theta_t,\qquad
\nabla_tZ_t[\varepsilon,L]-(Q+\hbar\Delta_L)Y_t[\varepsilon,L]=e^{\hbar\partial_P}\Xi_t+\hbar\,\partial_{R_t(\varepsilon,L)}e^{\hbar\partial_P}\Theta_t . \tag{4}
$$

*Proof.* The first is $(Q+\hbar\Delta_L)e^{\hbar\partial_P}=e^{\hbar\partial_P}(Q+\hbar\Delta_\varepsilon)$. For the second differentiate $Z_t[\varepsilon,L]$ in $t$, use Lemma 1 and that the even contraction operators commute with everything:
$\nabla_tZ_t[\varepsilon,L]=e^{\hbar\partial_P}\nabla_tZ^B_t+\hbar[Q,\partial_R]Z_t[\varepsilon,L]$. Then $[Q,\partial_R]Z=Q\partial_RZ+\partial_RQZ=(Q+\hbar\Delta_L)\partial_RZ+\partial_R(Q+\hbar\Delta_L)Z$ because $\partial_R$ is odd and anticommutes with $\Delta_L$. Subtract $(Q+\hbar\Delta_L)Y_t[\varepsilon,L]$. $\square$

`check_homotopy.py` verifies $[Q,\partial_{G_t\dot G}]=q^2\partial_{\dot G}$ on all monomials of degree at most two, and formula (4) itself on random bare data that solve no equation, for each nontrivial leg of path (a).

So at finite cutoff the generator of the change of gauge is explicit. For bare data independent of $t$ and $Y^B=0$ it is

$$
H_t[\varepsilon,L]=\hbar^2\,e^{-I_t/\hbar}\,\partial_{R_t(\varepsilon,L)}\,e^{I_t/\hbar}\Big|_{[\varepsilon,L]}:
$$

the sum of the graphs of the theory with one marked edge carrying $R_t(\varepsilon,L)$ in place of the propagator. The defects on the right of (4) live at the cutoff; they are what the counterterms along the path must cancel.

## 4. Path lifting

**Theorem (H2).** Let $G_t$ be a path and $\{I_0[L]\}$ a quantization in the gauge $G_0$, at order $n\le\infty$, over a nilpotent or pro-nilpotent base ring. Then there is a family over the interval restricting to it at $t=0$, unique up to homotopy. Its bare data are $I_{\rm cl}-I^{CT}_t(\varepsilon)$ and $-H^{CT}_t(\varepsilon)$ with local counterterms, and at each order the finite part is fixed by formula (5). If the path is homogeneous and invariant under a compact group, the family can be taken admissible.

*Proof.* Induction on the order in $\hbar$. At order zero $I_{\rm cl}$, $H=0$ is a family: trees have no cutoff defect and $I_{\rm cl}$ does not depend on $t$.

Suppose a family is given modulo $\hbar^{n+1}$, restricting to the given one at $t=0$. Extend it to order $n+1$ by the $t$-independent local term of the given quantization and no new $H$; counterterms for the two components exist and are unique for the scheme, because every edge kernel is a differential operator applied to $l^k$ times a Gaussian, the class covered by Costello's counterterm theorem. By (4) and its limit, the failure of the two equations at order $n+1$ is a pair $(O_t[L],O'_t[L])$ compatible with the tree-level flow, with local limits $O_t\in\mathcal O^1_{\rm loc}$, $O'_t\in\mathcal O^0_{\rm loc}$ as $L\downarrow0$. Here $O'$ is the order-$(n+1)$ part of $\partial_tI-\tfrac12L\{I,I\}^{\dot G}_L-\hbar L\Delta^{\dot G}_LI-(Q+\{I,\cdot\}_L+\hbar\Delta_L)H$. Since $(Q+\hbar\Delta_L)^2=0$ and $[\nabla_t,Q+\hbar\Delta_L]=0$, the pair satisfies at scale $L$

$$
s_LO_t[L]=0,\qquad \partial_tO_t[L]=s_LO'_t[L]\ \pm\{H_0[L],O_t[L]\}_L\pm L\{I_0[L],O_t[L]\}^{\dot G}_L ,
$$

with $s_L=Q+\{I_0[L],\cdot\}_L$. The tree-level generator $H_0[L]$ contains an edge $R_t(0,L)$ and the last bracket carries an explicit factor $L$; both vanish as $L\downarrow0$. So the local limits obey, with $s=Q+\{I_{\rm cl},\cdot\}$,

$$
sO_t=0,\qquad \partial_tO_t=s\,O'_t,\qquad O_0=0 .
$$

The last holds because the given quantization solves the master equation. Therefore $O_t=s\int_0^tO'_u\,du$, and the correction

$$
I^{(n+1)}_t\ \mapsto\ I^{(n+1)}_t-\int_0^tO'_u\,du,\qquad H^{(n+1)}_t\ \text{unchanged} \tag{5}
$$

removes both defects and vanishes at $t=0$. Uniqueness: two lifts first differ at some order by a pair $(J_t,J'_t)$ with $sJ_t=0$, $\partial_tJ_t=sJ'_t$, $J_0=0$, which is the boundary of $(\int_0^tJ'_u\,du,0)$; this gives the homotopy. Every step is linear over the base ring, commutes with translations and with a compact group acting on all the data, and is homogeneous when the path is. $\square$

**Corollary.** For the paths (a) and (b), transport along the path is a homotopy equivalence between the simplicial sets of quantizations at the two ends, compatible with the identification of deformation complexes, which do not depend on the gauge. For (b) the base ring is the ring of formal rigid ghosts, so an equivariant quantization in Lorenz–Feynman gauge is carried to one in the gauge $\Psi_\xi$.

## Proof boundary

Proved here: Lemmas 1–2 (algebraic, and machine-checked for the paths (a), both as matrix identities and on functionals); the theorem, given two inputs from Costello's book that are not re-derived: the existence of local counterterms for edge kernels of the stated class, and the existence and locality of the small-$L$ limit of the obstruction.

Not checked by machine: path (b) in the new scripts (its identities are in Stage 1, R1); the induction of §4, which is an argument, not a computation.
