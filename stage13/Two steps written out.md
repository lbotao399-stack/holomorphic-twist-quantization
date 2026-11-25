# Two steps written out

Two steps of the proof were argued in a few lines. Both are now proved in full. They are Proposition 7 with Corollary 8, and Lemma 20, of the article (`article/main.pdf`); this note gives the same proofs.

## 1. The pushed-forward family is local

**What was missing.** The pushforward $Z_{\rm hol}[L]=R\,e^{\hbar\kappa_L\partial_{h'}}Z[L]$ satisfies the flow and the master equation (Stage 3). To be a quantization it must also be local at small scales. The earlier text said only that the acyclic edge is a Gaussian of width $\sqrt L$.

**Formulation.** Locality is a statement about supports, and it is cleanest in the parametrix form of the definition of a theory (Costello–Gwilliam II, Definition 7.2.9.1), which is equivalent to the heat-kernel form. A parametrix $\Phi$ replaces the scale; $P(\Phi)=\tfrac12(G\otimes1+1\otimes G)\Phi$ is its propagator and $K_\Phi=K_{\rm Id}-QP(\Phi)$ its smooth BV kernel. The locality axiom: $I_{i,k}[\Phi]$ is supported on $k$-tuples of points lying pairwise in $\mathrm{Supp}(\Phi)^{c(i,k)}$. In the split gauge $G_{\rm split}=G_H+q^2h'$, $G_H=\iota'\bar\partial^*\pi'$.

**Proposition.** Let $\{I[\Phi]\}$ be a theory in the split gauge. Put

$$
C=(h'\otimes1)K_{\rm Id},\qquad H_\Phi=C-(1-\Pi\otimes\Pi)P(\Phi),\qquad\Phi^H=(\pi'\otimes\pi')\Phi .
$$

1. $\Phi^H$ is a parametrix of $(\mathcal E_{\rm hol},\bar\partial,\bar\partial^*)$, with $(\iota'\otimes\iota')P(\Phi^H)=(\Pi\otimes\Pi)P(\Phi)$ and $(\iota'\otimes\iota')K_{\Phi^H}=(\Pi\otimes\Pi)K_\Phi$; every parametrix of $\mathcal E_{\rm hol}$ arises so.
2. $H_\Phi$ is smooth, supported in $\mathrm{Supp}\,\Phi$, and $QH_\Phi=(1-\Pi\otimes\Pi)K_\Phi$.
3. $I_{\rm hol}[\Phi^H]=\hbar\log\big(R\,e^{\hbar\partial_{H_\Phi}}e^{I[\Phi]/\hbar}\big)$ depends only on $\Phi^H$, satisfies the flow and the master equation on $\mathcal E_{\rm hol}$, and $(I_{\rm hol})_{i,k}[\Phi^H]$ is supported on tuples lying pairwise in $\mathrm{Supp}(\Phi)^{9i+4k}$. So it is a theory, and a quantization of $\rho(I_{\rm cl})$.
4. For a scalar parametrix $H_\Phi=k\,h'$; for the heat kernel it is $\kappa_Lh'$ and the family is that of Stage 3.

**Proof.**

*(1)* $\pi'$ is a constant-coefficient differential operator commuting with $q^2$, and $(\pi'\otimes\pi')K_{\rm Id}=K^H_{\rm Id}$ because the splitting is compatible with the pairing. Since $\pi'h'=0$, $\pi'G_{\rm split}=\bar\partial^*\pi'$, so $P(\Phi^H)=(\pi'\otimes\pi')P(\Phi)$. Conversely $\Phi=(\iota'\otimes\iota')\Psi^H+\tfrac12((1-\Pi)\otimes1+1\otimes(1-\Pi))(f\varphi K_0)$ lifts a given $\Psi^H$.

*(2)* With $S=K_{\rm Id}-(q^2\otimes1)\Phi$ smooth, and $\Pi h'=h'\Pi=0$, $\Pi G_H=G_H$,

$$
H_\Phi=-\tfrac12\big(G_H\otimes(1-\Pi)+(1-\Pi)\otimes G_H\big)\Phi+\text{smooth}.
$$

Applying the elliptic operator $q^2\otimes1+1\otimes q^2$ to $(G_H\otimes(1-\Pi))\Phi$ gives $2(G_H(1-\Pi)\otimes1)K_{\rm Id}=0$ up to smooth terms, because $\Phi$ is symmetric, $\Pi$ is self-adjoint and $\pi'(1-\Pi)=0$. By elliptic regularity it is smooth. Then $QC=((1-\Pi)\otimes1)K_{\rm Id}=(1-\Pi\otimes\Pi)K_{\rm Id}$ and $QP(\Phi)=K_{\rm Id}-K_\Phi$ give $QH_\Phi=(1-\Pi\otimes\Pi)K_\Phi$.

*(3)* $H_\Phi+P(\Phi)=C+(\iota'\otimes\iota')P(\Phi^H)$, so

$$
R\,e^{\hbar\partial_{H_\Phi}}e^{\hbar\partial_{P(\Phi)-P(\Psi)}}=e^{\hbar\partial_{P(\Phi^H)-P(\Psi^H)}}\,R\,e^{\hbar\partial_{H_\Psi}} ,
$$

which is the flow and the independence of the lift. By (2), $e^{\hbar\partial_{H_\Phi}}(Q+\hbar\Delta_\Phi)=(Q+\hbar\partial_{(\Pi\otimes\Pi)K_\Phi})e^{\hbar\partial_{H_\Phi}}$, and restriction turns this into the master equation on $\mathcal E_{\rm hol}$.

*Support.* $(I_{\rm hol})_{i,k}$ is a finite sum over connected graphs with vertices $I_{i_v,k_v}[\Phi]$ and edges $H_\Phi$. Two external legs are joined by a path, so they lie in $\mathrm{Supp}(\Phi)^N$ with $N\le\sum_v(3i_v+k_v)+E=3i+k+3(V-1)$. Counting legs, with vertices at order $\hbar^0$ at least trivalent, gives $V\le2i+k-2$, so $N\le9i+4k$.

*Classical limit.* Modulo $\hbar$ the edges are $H_\Phi+P(\Phi)=C+(\iota'\otimes\iota')P(\Phi^H)$: trees with propagator $P(\Phi^H)$ whose vertices are the trees of $I_{\rm cl}$ with the ultralocal edge $h'$. $\square$

**Corollary (observables and products).** Define $\rho$ on observables by the pushforward over $\mathbb C[\delta]/\delta^2$. Then $\rho$ is a cochain map, preserves supports, and $\rho(O\cdot O')=\rho(O)\cdot\rho(O')$ for observables on disjoint open sets: it is a map of prefactorization algebras.

*Proof.* Supports: the same counting with one vertex $O$. Products: in the sense of Costello–Gwilliam II, §8.5, for small $\Phi$ the product is the product of functionals; a connected graph containing both $O$ and $O'$ would join two disjoint compact sets by at most $12i+4k+9$ steps in $\mathrm{Supp}\,\Phi$, impossible for small $\Phi$. $\square$

So the earlier limitation "compatibility with the factorization product has no written estimate" is removed for the pushforward. The dressing is an algebra automorphism at each scale; the change of gauge is covered by the cited construction for families.

**Machine check.** `check_parametrix.py`: the identities (i) $[Q,\partial_H]=\Delta_\Phi-\Delta^H_\Phi$, (ii) the intertwining of the flows, (iii) dependence on $\Phi^H$ only, with independent kernels on $\mathcal E_{\rm hol}$ and $\mathcal E_{\rm ac}$, for the chiral and the vector multiplet. All hold.

## 2. The pure-gauge deformation cohomology for a general semisimple algebra

**What was missing.** Part (a) of the theorem on the deformation cohomology, $H^{-1}=H^0=0$ for the piece with one $B$ leg and no matter, was computed for matrix algebras and extended to a general simple algebra by an argument about which identities are used.

**Lemma (rigidity of the bracket).** Let $\mathfrak g$ be any finite-dimensional complex Lie algebra, $Z=\operatorname{End}_{\mathfrak g}(\mathfrak g)$. For the pure-gauge piece $C_{\rm g}$,

$$
H^{-1}(C_{\rm g})\cong\{m\in Z:\ m[\mathfrak g,\mathfrak g]=0\},\qquad H^0(C_{\rm g})\cong Z^2(\mathfrak g,\mathfrak g)^{\mathfrak g}\big/\{m\circ[\ ,\ ]:\ m\in Z\},
$$

with $Z^2(\mathfrak g,\mathfrak g)$ the Chevalley–Eilenberg two-cocycles with values in the adjoint. Both vanish for semisimple $\mathfrak g$.

**Proof.**

*Vector fields.* With $A=c+A_k\theta^k+a\,\theta^1\theta^2$, a functional with one $B$ leg is $\int\langle B,X(A)\rangle$ for a vector field $X$, and the differential is $[Q,X]$ with

$$
Qc=\tfrac12[c,c],\qquad QA_k=-\partial_{\bar k}c+[c,A_k],\qquad Qa=\epsilon^{kl}\partial_{\bar k}A_l+[c,a]+\tfrac12\epsilon^{kl}[A_k,A_l].
$$

*Enumeration.* Degree $-1$: $E_m$: $c\mapsto m_0c$, $A_k\mapsto m_1A_k$, $a\mapsto m_2a$, $m_q\in Z$. Degree $0$: $Xc=\tfrac12T_{00}(c,c)$, $XA_k=-K_0\partial_{\bar k}c+T_{01}(c,A_k)$, $Xa=K_1\epsilon^{kl}\partial_{\bar k}A_l+T_{02}(c,a)+\tfrac12\epsilon^{kl}T_{11}(A_k,A_l)$ with $K_q\in Z$ and invariant bilinear maps $T$.

*Image.* $[Q,E_m]$ is $X$ with $K_0=m_1-m_0$, $K_1=m_2-m_1$, $T_{00}=T_{01}=T_{02}=-m_0[\ ,\ ]$, $T_{11}=(m_2-2m_1)[\ ,\ ]$. It vanishes iff $m_0=m_1=m_2$ and $m_0[\ ,\ ]=0$.

*Kernel.* The terms of $[Q,X]$ with one derivative vanish iff $T_{01}=T_{02}=T_{00}=:t$ and $T_{11}=t+(K_1-K_0)[\ ,\ ]$. The terms without derivative are then the Chevalley–Eilenberg coboundary of $t$, plus a term that vanishes by the Jacobi identity. So closed elements are $(K_0,K_1,t)$ with $t$ an invariant cocycle, and the image is $(m_1-m_0,\,m_2-m_1,\,-m_0[\ ,\ ])$.

*Semisimple.* $[\mathfrak g,\mathfrak g]=\mathfrak g$ gives $H^{-1}=0$. Whitehead's second lemma gives $H^2(\mathfrak g,\mathfrak g)=0$, and by complete reducibility an invariant cocycle is $\delta u$ with $u\in Z$, that is $u\circ[\ ,\ ]$. So $H^0=0$. $\square$

The lemma says what the pure-gauge part of the comparison is: deformations of the Lie bracket. Semisimple algebras are rigid.

**Machine check.** `check_gauge_piece.py` repeats the computation from structure constants alone; the invariant maps are found by linear algebra, not assumed.

| algebra | $\dim Z$ | $\dim\operatorname{Hom}_{\mathfrak g}(\mathfrak g\otimes\mathfrak g,\mathfrak g)$ | $\dim C^{-1}$ | $\dim C^0$ | rank | $\dim\ker$ | $H^{-1}$ | $H^0$ |
|---|---|---|---|---|---|---|---|---|
| $\mathfrak{sl}_2$ | 1 | 1 | 3 | 6 | 3 | 3 | 0 | 0 |
| $\mathfrak{sl}_2\oplus\mathfrak{sl}_2$ | 2 | 2 | 6 | 12 | 6 | 6 | 0 | 0 |
| $\mathfrak{sl}_3$ | 1 | 2 | 3 | 8 | 3 | 3 | 0 | 0 |
| $\mathfrak{so}_5$ | 1 | 1 | 3 | 6 | 3 | 3 | 0 | 0 |
| $\mathfrak{sl}_2\oplus\mathfrak u_1$ (control) | 2 | 5 | 6 | 18 | 5 | 5 | 1 | 0 |

In every case the formula for $[Q,E_m]$, the relations on closed elements and $\dim\ker=2\dim Z+\dim Z^2(\mathfrak g,\mathfrak g)^{\mathfrak g}$ hold. The control shows that the computation detects cohomology when the algebra is not semisimple.

## What changes in the claim

The two caveats "argued in a few lines" are removed, and so is the caveat on the factorization product for the pushforward. What remains: the cited foundations, now including the equivalence of the heat-kernel and parametrix forms of a theory and Whitehead's lemma; the scope (semisimple gauge algebra, $R$-charges in $(0,2)$, flat space, perturbation theory); and that no second reader has checked the proof.
