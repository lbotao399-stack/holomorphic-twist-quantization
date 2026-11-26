# $\mathrm{Gram}_1$ at $N=0$ from the one-loop graphs

Result: $m_W-m_V=8L-\tfrac{27}4$ (units $u=-g^2N/32\pi^2$, $L=\log\tfrac32$). This is the value that $Q^\dagger=S$ requires ([`gram1.md`](gram1.md) §2).

Script: [`gram1_graphs.py`](gram1_graphs.py). Units below: $U=g^2N/16\pi^2=-2u$.

## 1. Setting

- Euclidean, weight $e^{-S}$, Feynman gauge, 10d notation reduced to $\mathbb R^4$.
- Action:
$$
S=\int\tfrac14F^a_{MN}F^a_{MN}+\tfrac12(\partial_\mu A^a_\mu)^2+\tfrac12\lambda^{aT}\bar s^M(D_M\lambda)^a .
$$
- $\bar s^M,s^M$ are the engine's chiral blocks (`cliff.py`): symmetric, $\bar s^Ms^N+\bar s^Ns^M=2\delta^{MN}$.
- $Z=A_8+iA_9$, $\psi=\mathrm{PSI}\cdot\lambda$. $V_0=\operatorname{tr}ZZ$, $W_0=\operatorname{tr}Z\psi$.
- For two-letter traces the planar result is exact: every graph has colour factor $f^{acd}f^{bcd}=N\delta^{ab}$.

$\mathrm{Gram}_1$ is the one-loop part of the reflection two-point function (inputs, §5). For $D_1=0$ operators its relative value $m_O$ is independent of $|x|$.

## 2. Reduction to local constants

The planar one-loop graphs are:

| | $V_0$ | $W_0$ |
|---|---|---|
| lines | self-energy on two $Z$ lines | self-energy on the $Z$ line and the $\psi$ line |
| at each operator | gluon triangle; quartic scalar bubble | gluon triangle; Yukawa triangle (fermion exchange) |

The s-channel graphs $ZZ\to A$ and $Z\psi\to\psi$ vanish by colour ($f^{abc}\delta^{ab}=0$). Tadpoles are pure $\varepsilon^{-1}$ in the heat kernel and zero in DRED. The counterterm $\tfrac94u\,\varepsilon^{-1}\int(A,A)$ cancels them, together with the $\varepsilon^{-1}$ part of the bubbles, exactly.

Each divergent subgraph is a one-loop subgraph at a single point, and the divergent regions are disjoint. Hence, for each graph,
$$
G^{\rm HK}-G^{\rm DRED}=\sum_\gamma c_\gamma\,G^{\rm tree},
$$
with the same regulator-independent remainder on both sides. The constants of the map $-\log\varepsilon\leftrightarrow1/\epsilon$ multiply the total log coefficient of each operator, which is zero because $D_1=0$.

DRED preserves Poincaré supersymmetry at one loop. Take $W_0=Q^3V_0$ and $\bar W_0\propto\bar Q_3\bar V_0$, with $\bar Q_3V_0=0$. Then $\langle\bar W_0W_0\rangle\propto\langle\bar V_0\{\bar Q_3,Q^3\}V_0\rangle\propto\partial\langle\bar V_0V_0\rangle$, so $m_W^{\rm DRED}=m_V^{\rm DRED}$.

## 3. Local constants

Schwinger form of a one-loop subgraph with $E$ edges: $t_e=\lambda a_e$ with $a$ on the simplex, and $v(a)$ the external invariant.
- Heat kernel: $t_e\ge\varepsilon$ for all $e$, that is $\lambda\ge\varepsilon/m(a)$ with $m(a)=\min_ea_e$.
- DRED: $\lambda^{\epsilon}$, and $\langle\ell_\mu\ell_\nu\rangle=\hat g_{\mu\nu}/2\lambda$ with $\hat g$ the $d$-dimensional metric.

| term | heat kernel | DRED | HK − DR |
|---|---|---|---|
| $N_0\int\frac{d\lambda}\lambda e^{-\lambda v}$ | $N_0(-\log\varepsilon-\log v+\log m-\gamma)$ | $N_0(\frac1\epsilon-\gamma-\log v)+N_0'$ | $N_0\log m-N_0'$ |
| $C\int\frac{d\lambda}{\lambda^2}e^{-\lambda v}$ | $C(\frac m\varepsilon+v\log\varepsilon+v\log v-v\log m+(\gamma-1)v)$ | $Cv(-\frac1\epsilon-1+\gamma+\log v)-C'v$ | $-Cv\log m+C'v$ |

Here $X'=dX/d\epsilon$, $d=4-2\epsilon$. The universal simplex integrals are:
$$
\int_0^1\log\min(a,1-a)\,da=-1-\log2,\qquad 2\int_{\Delta^2}\log\min(a_1,a_2,a_3)=-\tfrac32-\log3 .
$$

- **Triangle at an operator** (gluon $ZZ$, gluon $Z\psi$, Yukawa $Z\psi$).
  - Only $\ell_\mu\ell_\nu$ terms diverge, with an $a$-independent coefficient.
  - Its symmetric part is $\propto\delta_{\mu\nu}$, by the Clifford identities checked in the script: $\bar s^{(r}s^{n)}=\delta^{rn}$ and $s^{(m}\bar s^Ms^{n)}=-\delta^{mn}s^M$. Hence $C^{(d)}=\tfrac d4C$.
  - Result: $c_3=-\tfrac32-\log3+\tfrac12=-1-\log3$ per unit log coefficient.
- **Quartic bubble at $\operatorname{tr}ZZ$.** The numerator is constant, so $c_2=-1-\log2$.
- **Fermion self-energy.**
  - $\Sigma=8ig^2N\int(k_f\cdot\bar s)/(k_f^2k_b^2)$. It uses $\sum_M\bar s^Ms^n\bar s^M=-8\bar s^n$ over all 10 components, which is $d$-independent.
  - $\langle k_f\rangle=a_bp$, and $\int a_b\log m/\int a_b=-1-\log2$.
  - Relative line correction: $a_\psi=-4U=8u$, with HK − DR $=a_\psi c_2$.
- **Scalar self-energy.** $\Pi=-g^2N\,I_B-8g^2N\,I_F$, with
$$
I_B=\int\frac{(k-2p)^2}{k^2(k-p)^2},\qquad I_F=\int\frac{k\cdot(k-p)}{k^2(k-p)^2}.
$$
  - The signs come from $\tfrac12\mathrm{Tr}\log H_B$ and $-\tfrac12\mathrm{Tr}\log K_F$.
  - With $k=\ell+ap$: $I_B$ has $N_0=(2-a)^2$, $I_F$ has $N_0=-a(1-a)$, and both have $C^{(d)}=\tfrac d2$, $v=a(1-a)p^2$.
  - Results: $I_B$: $a=2$, HK − DR $=-\tfrac{19}8-2\log2$. $I_F$: $a=-\tfrac12$, HK − DR $=\tfrac18+\tfrac12\log2$.
  - Line $-\Pi/p^2$: $a_Z=-2U=4u$, and HK − DR $=(-\tfrac{11}8+2\log2)U=(\tfrac{11}4-4\log2)u$.
  - The expansion of $I_B$ and $I_F$ is checked against direct integration over $t_1,t_2\ge\varepsilon$ at $\varepsilon=10^{-3},10^{-4}$.
- **Quartic bubble, log coefficient.**
  - $S_4=\tfrac{g^2}4f^{abe}f^{cde}\phi^a_M\phi^b_N\phi^c_M\phi^d_N$, contracted exactly for su(2) and su(3).
  - Per operator end: $A_q=U=-2u$ (20′) and $-5U$ (Konishi).
  - So $\gamma_K=-2(-5-1)U=\tfrac{3g^2N}{4\pi^2}$ ✓.

The triangle log coefficients follow from $D_1=0$, since the log coefficients of each operator sum to zero:
$$
2a_Z+2(A_{gV}+A_q)=0\Rightarrow A_{gV}=-2u,\qquad a_Z+a_\psi+2(A_{gW}+A_Y)=0\Rightarrow A_{gW}+A_Y=-6u .
$$

## 4. Assembly

$$
m_V^{\rm HK}-m_V^{\rm DR}=2F_Z+2A_{gV}c_3+2A_qc_2=\tfrac{27}2+4L,
$$
$$
m_W^{\rm HK}-m_W^{\rm DR}=F_Z+a_\psi c_2+2(A_{gW}+A_Y)c_3=\tfrac{27}4+12L,
$$
$$
m_W-m_V=8L-\tfrac{27}4 .
$$

In closed form, $m_W-m_V=L(a_\psi-a_Z-2A_q)-(r_Z+a_Z)$, where $r_Z=\tfrac{11}4u$ is the rational part of the $Z$-line constant:
- the $L$ coefficient $8$ comes from the field log coefficients and the quartic bubble;
- the $-\tfrac{27}4$ comes from the scalar self-energy alone.

The gluon triangles drop out.

**Cross-checks with the engine.** $a_Z=4u$ and $a_\psi=8u$ are the log counterterm $\log\varepsilon\,u[-(dA,dA)+4(\lambda,\not d\lambda)]$ of `engine_w2`, divided by the kinetic terms $-\tfrac14(dA,dA)$ and $\tfrac12(\lambda,\not d\lambda)$. Of these, only the bosonic kinetic normalisation was read from `gauge_fixing/gf.tex`.

**Negative controls**, each giving a different value:
- $c_2$ in place of $c_3$ for the triangles: $-\tfrac{27}4$;
- no DRED evanescent term: $8L-\tfrac{11}4$;
- fermion-loop sign flipped in $\Pi$: $24L+\tfrac{21}4$.

## 5. Inputs and boundary

1. DRED preserves Poincaré supersymmetry at one loop. This is standard and not re-derived.
2. The one-loop radial conjugation $e^{-\frac\pi4\delta^\hbar}[(e^{\frac\pi4\delta^\hbar}O)^{\Theta_n}]$ is assumed to reduce to the reflection pairing on $V_0$, $W_0$. The $K_1$ terms vanish when $K_1(O_x)=-(b,x)D_1(O)$, which is known for scalar bilinears (an E2-gate in the README) and assumed for $W_0$.
3. $\theta^\eta=\overline{\theta^\xi}$, the reflection-compatible scheme, is used in the target.
4. Only $N=0$ is done, and only one cutoff profile ($e^{-v}$). For $N\ge1$ the operator-local constants carry derivatives, and $R_V$, $R_W$ become matrices.
