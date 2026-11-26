# One loop: the Gram-form identity and the one-loop Gram matrix

Units $u=-g^2N/(32\pi^2)$, $L=\log\frac32$. Families $V_N$, $W_N$ as in [`tree_level.md`](tree_level.md). The Gram-form identity (definitions §5), for $X=\xi_w$, $X^\dagger=-\eta_w$, with $R=\mathrm{Gram}_{\rm tree}^{-1}\mathrm{Gram}_1$:
$$
S_1=-Q_1^{\rm adj}+S_0R_W-R_VS_0,\qquad D_1=D_1^{\rm adj}.
$$

## 1. The dilatation line: done ([`d1_selfadjoint.py`](d1_selfadjoint.py))

On a family of one classical weight $\{S^{(1)}(\Delta),-\}$ is a multiple of $1$, so $\mathrm{Gram}_1$ drops out:
$$
\mathrm{Gram}_{\rm tree}D_1\ \text{Hermitian}.
$$

| family | $D_1$ (engine, columns = inputs) | spectrum | $\mathrm{Gram}_{\rm tree}D_1$ Hermitian |
|---|---|---|---|
| $V_2$ | $\begin{pmatrix}-16&16\\32&-32\end{pmatrix}$ | $0,-48$ | ✓ |
| $V_3$ | $\begin{pmatrix}-24&8\\72&-24\end{pmatrix}$ | $0,-48$ | ✓ |
| $W_1$ | $\begin{pmatrix}-16&16\\32&-32\end{pmatrix}$ | $0,-48$ | ✓ |
| $W_2$ | $\begin{pmatrix}-24&8&8\\48&-32&16\\24&8&-40\end{pmatrix}$ | $0,-48,-48$ | ✓ |

$V_0$, $V_1$ and $W_0$ have $D_1=0$, so the check is trivial there. Negative controls fail as they must:
- the transposed $D_1$, on $V_2$, $V_3$, $W_1$, $W_2$;
- scalar norms $a!^2$ in place of $a!(a+1)!$ for $\psi$, on $W_2$.

The $\psi$ norms of [`tree_level.md`](tree_level.md) are therefore tested again at one loop.

## 2. The supercharge line at $N=0$: the target for $\mathrm{Gram}_1$

$V_0=\operatorname{tr}ZZ$ (a 20′ state), $W_0=\operatorname{tr}Z\psi$, $\mathrm{Gram}_{\rm tree}=(2,\,8)$, $R_V=m_V$, $R_W=m_W$ (relative one-loop norms).

Engine data (`engine_w2/out.nosync/w2/S5_tw2_kern.json`, one-body terms from `w2s5_tw2.py`):
$$
Q_1V_0=\big(-8L-4c_\xi\big)W_0,\qquad S_1W_0=\big(-32L-\tfrac{64}3+16c_\eta\big)V_0,
$$
$$
c_\xi=\theta^\xi_\perp+L-\tfrac{79}{12},\qquad c_\eta=\theta^\eta_\perp-3L+\tfrac32 .
$$

Consistency with the $\{Q,S\}$ relation: $S_0Q_1+S_1Q_0=64(\theta^\xi+\theta^\eta)-128L-\tfrac{1232}3$. This is $0=D_1(V_0)$ exactly when $\theta^\xi+\theta^\eta=\tfrac{77}{12}+2L$, which is the engine's arity-two condition $(\xi_+,\eta_+)$.

Gram-form identity, with $Q_1^{\rm adj}W_0=\overline a\cdot\frac82\,V_0$ for $Q_1V_0=aW_0$, and $s=-16$:
$$
16\theta^\eta-80L+\tfrac83=16\,\overline{\theta^\xi}+48L-\tfrac{316}3-16(m_W-m_V).
$$
With the reflection condition $\theta^\eta=\overline{\theta^\xi}$ (scheme compatible with $\Theta_n$):
$$
\boxed{\ m_W-m_V=8L-\tfrac{27}4\ }\qquad(\text{units }u).
$$
This is the target. The one-loop norms of $\operatorname{tr}ZZ$ and $\operatorname{tr}Z\psi$ in this scheme are scheme-dependent finite parts, but their difference must be this number if $Q^\dagger=S$ holds at one loop:
- heat-kernel cutoff with profile $e^{-v}$;
- square-zero gauge fixing in frame $\Psi$;
- minimal operator scheme $\psi=0$;
- $P_1=0$.

A second, independent condition is $\theta^\eta=\overline{\theta^\xi}$ itself. It is not an input of the identity: it follows if the scheme is reflection compatible, a property the old work assumed. With it, $\mathrm{Re}\,\theta^\xi=\frac{77}{24}+L$. Script: [`gram1_target.py`](gram1_target.py).

## 3. $\mathrm{Gram}_1$ from the graphs: $m_W-m_V=8L-\tfrac{27}4$ ✓

Script: [`gram1_graphs.py`](gram1_graphs.py) → `gram1_graphs.json` (ALL PASS). The derivation is in [`gram1_graphs.md`](gram1_graphs.md).

**Reduction to local constants.** At one loop, every divergent subgraph of $\langle\bar O(x)O(0)\rangle$ is a one-loop subgraph sitting at a single point:
- a self-energy bubble on a line;
- a triangle or bubble at an operator.

These regions are disjoint. So, graph by graph, the heat-kernel value and the DRED value differ by (local constant) × (tree), and the regulator-independent remainder is the same in both schemes. In DRED, Poincaré supersymmetry gives $\langle\bar W_0W_0\rangle\propto\partial\langle\bar V_0V_0\rangle$, hence $m_W=m_V$. Therefore
$$
m_W-m_V\big|_{\rm HK}=\sum_{\gamma\in W}c_\gamma-\sum_{\gamma\in V}c_\gamma .
$$

**Local constants (Schwinger form).**
- The heat-kernel cutoff $t_e\ge\varepsilon$ on every edge means $\lambda\ge\varepsilon/\min_e a_e$ on the simplex. DRED gives $\lambda^{\epsilon}$, with tensor moments in $d$ dimensions.
- Log term: HK − DR $=N_0\log\min a-N_0'$. Power term: HK − DR $=-Cv\log\min a+C'v$.
- Triangle at an operator: $c_3=-1-\log3$. This holds for the gluon triangles and the Yukawa triangle, because the divergent numerator is $\ell_\mu\ell_\nu$ with a symmetric part $\propto\delta_{\mu\nu}$, so $C^{(d)}=\tfrac d4C$. The Clifford identities are checked.
- Bubble with a constant numerator, and the fermion self-energy: $c_2=-1-\log2$.

**Pieces** (units $u$; $a$ = coefficient of $-\log\varepsilon$):

| piece | $a$ | HK − DRED |
|---|---|---|
| $Z$ line (gauge + fermion loop) | $4$ | $\tfrac{11}4-4\log2$ |
| $\psi$ line (gauge + scalar loop) | $8$ | $8(-1-\log2)$ |
| quartic bubble at $\operatorname{tr}ZZ$ | $-2$ | $-2\,c_2$ |
| triangles at $\operatorname{tr}ZZ$ (gluon) | $-2$ (from $D_1(V_0)=0$) | $-2\,c_3$ |
| triangles at $\operatorname{tr}Z\psi$ (gluon + Yukawa) | $-6$ (from $D_1(W_0)=0$) | $-6\,c_3$ |

Assembled:
$$
m_V^{\rm HK}-m_V^{\rm DRED}=\tfrac{27}2+4L,\qquad m_W^{\rm HK}-m_W^{\rm DRED}=\tfrac{27}4+12L,\qquad
\boxed{\ m_W-m_V=8L-\tfrac{27}4\ }
$$
This equals the target of §2 exactly. So at $N=0$ the Gram-form identity holds: $S_1=-Q_1^{\rm adj}+[S_0,R]$ with $\mathrm{Gram}_1$ computed from the graphs.

**Checks inside the script.**
- The line log coefficients $a_Z=4u$ and $a_\psi=8u$ agree with the engine's log counterterm $\log\varepsilon\,u[-(dA,dA)+4(\lambda,\not d\lambda)]$.
- The quartic bubble gives $\gamma_{\rm Konishi}=\tfrac{3g^2N}{4\pi^2}$. Its colour × flavour factor was contracted for su(2) and su(3).
- The heat-kernel expansion of both self-energy loops agrees with direct 2D integration at $\varepsilon=10^{-3},10^{-4}$; the difference falls like $\varepsilon\log\varepsilon$.
- Negative controls fail: triangle constant $c_2$ in place of $c_3$; no DRED evanescent term; fermion loop sign flipped.

**Inputs not proved here.**
- DRED preserves Poincaré supersymmetry at one loop. This is standard.
- The one-loop radial conjugation reduces to the reflection pairing on $V_0$, $W_0$, that is, the $K_1$ terms of $e^{\pm\frac\pi4\delta^\hbar}$ drop out. For scalar bilinears $K_1(O_x)=-(b,x)D_1(O)=0$ (README); for $W_0$ this is assumed.
- $\theta^\eta=\overline{\theta^\xi}$ in the target.
- The fermion kinetic normalisation $\tfrac12(\lambda,\not d\lambda)$ is used when comparing $a_\psi$ with the engine's counterterm.

Next: the same at $N=1,2$, where $R_V$, $R_W$ are matrices and two-body local constants with derivatives enter.
