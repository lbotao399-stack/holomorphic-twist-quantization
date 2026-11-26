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

## 3. Computing $\mathrm{Gram}_1$ (plan)

$\langle\bar O_a(x)O_b(0)\rangle$ at one loop, planar, separated points, edges $P(\varepsilon,\infty)$:
$$
P_\varepsilon(x)=\frac{1-e^{-x^2/4\varepsilon}}{4\pi^2x^2}\times(\text{line numerator: }A\otimes A=2,\ \lambda\otimes\lambda=i\rho(-i\partial)).
$$

Graphs for $V_0$, $W_0$:
1. **Self-energy on each line.** Gauge loop, fermion loop (Yukawa), seagull and quartic tadpoles, with the counterterm $\tfrac94u\,\varepsilon^{-1}\int(A,A)$. Only the loop's two regulators matter as $\varepsilon\to0$; the outer lines are integrable.
2. **Exchange between the two lines.** Gluon exchange with two cubic vertices; the quartic scalar contact on $V_0$; the Yukawa exchange $Z\psi\to\psi Z$ on $W_0$. The vertex subdivergences, where both interaction points approach $x$ or $0$, involve three regulated edges. This is where $\log3$, hence $L$, enters.
3. **Composite-line graphs.** None in the square-zero gauge.

Method: the $\varepsilon\to0$ expansion $A\log(x^2/\varepsilon)+B$ graph by graph, from the regulated position-space integrals near each coincidence. Constants of the form $\int_0^\infty[(1-e^{-v})^k-\theta(v>1)]\frac{dv}v$ produce $\gamma_E$, $\log2$ and $\log3$.

$m_V$, $m_W$ are the sums of $B$ relative to the tree at $|x|=\ell$. For the 20′ multiplet the $\log$ coefficients sum to $D_1=0$, and $\gamma_E$ must cancel. Vertex normalisations are those of the engine's action (`engine_w2`, `definitions.md` §1), so that $m_V$, $m_W$ are in the same scheme as $Q_1$, $S_1$.

Then: the same for $N=1,2$ (matrices $R_V$, $R_W$), and the identity as a matrix equation.
