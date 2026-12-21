# Physical gauge lines on two matter ends

[Kernel and hypotheses](README.md) · [Open vertices](vertices.py) · [Line contraction](matter.py) · [Independent heat moments](test_kernel.py)

## 1. Which Hessians enter?

Use the [Stage 23 fields](../stage81/DRESS.md) and $\rho_A=-it_A$. Strip one $g$ and the generator on the representation line from each cubic vertex. The scalar background $\gamma$ is on the left of that generator, the completed fermion background $\Psi$ on the right. Take the matter and vector fluctuation slots in that order, with the remaining background placed last. Use $p$ for the outgoing background momentum and $q$ for the matter momentum on the insertion, hence $-q$ at the vertex. The projected vertices, including ghosts, are as follows.

| Background | Matter slot | Vector slot | Coefficient |
|---|---|---|---|
| $\gamma$ | $\phi$ | $V_\mu$ | $-i(p+q)^\mu$ |
| $\gamma$ | $\bar\psi^{\ddagger\dot a}$ | $V_\mu$ | $-\sqrt2(\sigma^\mu)_{-\dot a}$ |
| $\gamma$ | $\phi$ | $D$ | $-i$ |
| $\gamma$ | $\bar\phi^\ddagger$ | $\mathfrak c$ | $-1$ |
| $\gamma$ | $\psi_+$ | $\lambda_-$ | $-\sqrt2$ |
| $\gamma$ | $\psi_-$ | $\lambda_+$ | $\sqrt2$ |
| $\gamma$ | $\bar F^\ddagger$ | $\lambda_-$ | $-2i$ |
| $\Psi$ | $\bar\psi_{\dot a}$ | $V_\mu$ | $i(\bar\sigma^\mu)^{\dot a+}$ |
| $\Psi$ | $\bar\phi$ | $\lambda_-$ | $\sqrt2$ |
| $\Psi$ | $\psi^{\ddagger+}$ | $\mathfrak c$ | $-1/3$ |
| $\Psi$ | $\bar F$ | $\mathfrak c$ | $-i\sqrt2/3$ |

For instance the two scalar kinetic derivatives give $-ip^\mu-iq^\mu$. On the $\Psi$ row the projections of $\psi_+$ and $\bar F^\ddagger$ give respectively $1/3$ and $2/3$ of the spinor kinetic coefficient, since $\bar\psi^{\dot a}(\sigma^\mu)_{-\dot a}=-\bar\psi_{\dot a}(\bar\sigma^\mu)^{\dot a+}$. Moving the two odd slots of the $\gamma$ ghost row into the stipulated order gives its minus sign. [vertices.py](vertices.py) extracts the rows from the independent action builder with arbitrary momenta and checks all entries, including the vanishing ones. Colour enters only through the indicated generator, or its dual. There is no trace identity special to an adjoint representation in the contraction.

Use $P_t,B_t,-R_t$ from the [two gauge intervals](../stage45/GAUGE.md#1-which-marked-lines-compute-transport). For a term with both the canonical cut and the one-form line contract the odd cut first and the odd $B_t$ second, with $dt$ extracted on the left. To contract two slots bring them in momentum order to the front, using $-1$ per interchange of odd slots, then remove them. A boundary $-R_t$ by itself is even. The two orientations cancel the $1/2$ of the marked Hessian. Count unordered pairs of actual slots once, or equivalently include both orders of the Hessian with its factor $1/2$.

## 2. The two matter slots of the insertion

Take outgoing momenta $p,k$ in the order of the two sites. Label the three lines $0,1,2$ by their respective momenta $q,q-p,p+k-q$. The first and third momenta are on the insertion, the second on the first vertex. Use $(j,j)$ for the short boundary on line $j$ and $(j,l)$ with $j\ne l$ for $K_\varepsilon-K$ on $j$ and $B_t$ on $l$. Strip the scalar heat factors, including the explicit short time in $-R_t$, and $2(t-1)$ on the first interval. Define $p_{-\dot a}=(\sigma^\mu)_{-\dot a}p_\mu$, and likewise for the other momenta.

| Ordered sites | Placement | Remaining numerator |
|---|---|---|
| $\gamma,\gamma$ | $(0,0)$ | $p_{-\dot a} k_+{}^{\dot a}+k_{-\dot a}(p-q)_+{}^{\dot a}$ |
| | $(1,1)$ | $p_{-\dot a}(p+k-q)_+{}^{\dot a}+k_{-\dot a}q_+{}^{\dot a}$ |
| | $(2,2)$ | $p_{-\dot a}(q-p)_+{}^{\dot a}+k_{-\dot a}p_+{}^{\dot a}$ |
| | $(2,1)$ | $p_{-\dot a}(q-p)_+{}^{\dot a}$ |
| | $(0,1)$ | $k_{-\dot a}(p-q)_+{}^{\dot a}$ |
| $\gamma,\Psi$ | $(0,0),(1,1)$ separately | $-p_{-\dot a}(p+k-q)_+{}^{\dot a}$ |
| | $(2,1)$ | $p_{-\dot a}(p-q)_+{}^{\dot a}$ |
| $\Psi,\gamma$ | $(1,1),(2,2)$ separately | $-k_{-\dot a}q_+{}^{\dot a}$ |
| | $(0,1)$ | $k_{-\dot a}(q-p)_+{}^{\dot a}$ |

All other placements, both $\Psi,\Psi$ rows and the entire second interval are zero. To reproduce the products, put the two input slots first, then the two pairs of internal slots in vertex order. Moving an outgoing first $\Psi$ across the second vertex's internal pair only changes the sign if the second output is also $\Psi$. The [code](matter.py) uses the entire polynomial $K,P_t,B_t,-R_t$ matrices. The [second calculation](test_kernel.py) checks each row on twelve independent momentum components. For example, the two occurrences of $\gamma,\Psi$ in the first of its rows are equal.

Only $q_{+\dot a}$ occurs on the loop after summing the species. Any number of plus derivatives on the two incoming matter slots preserves this property. Since $(\sigma^\mu)_{+\dot a}(\sigma_\mu)_{+\dot b}=0$, every Gaussian contraction of two loop momenta vanishes. Replace every occurrence by the shifted mean, bounded at fixed $p,k$ throughout the heat interval. For two ordinary heat times $\ell,\tau$, the short boundary is bounded by a constant times
$$
 \varepsilon\int_\varepsilon^L\int_\varepsilon^L
 \frac{d\ell\,d\tau}{(\varepsilon+\ell+\tau)^2}
 =\varepsilon\log\frac{(2\varepsilon+L)^2}{3\varepsilon(\varepsilon+2L)}
 \longrightarrow 0 .
$$
With the one-form line at $\ell$ the two terms of $K_\varepsilon-K$ agree pointwise in the limit at positive times. Each is bounded by a constant times $\ell/(\ell+\tau)^2$, integrable on $[0,L]^2$. Thus every triangle is zero after the lower Ward subtraction. This argument works with arbitrary independent plus jets.

## 3. The vector at the operator

Take the active vector to be $V_{+\dot a}$ at the insertion. Denote the outgoing matter momentum by $p$, the matter momentum at the insertion by $q$, and the vector momentum there by $r=p-q$. The label 0 now denotes the matter line and 1 the vector. The entries on the first interval, in the **same** stripped representation action $\gamma\rho_A$ or $\rho_A\Psi$ as §1, are

| Other input | $(0,0)$ | $(1,1)$ | $(0,1)$ |
|---|---|---|---|
| $\gamma$ | $-2i r_{+\dot a}$ | $-2i q_{+\dot a}$ | $-2i r_{+\dot a}$ |
| $\Psi$ | $0$ | $2i q_{+\dot a}$ | $2i r_{+\dot a}$ |

Here no $2(t-1)$ was removed. These entries are independent of $t$. For the cut on $\Psi$, the two ghost rows contribute the factor $-1/3+(-i\sqrt2)(-i\sqrt2/3)=-1$. The $B_t$ contraction of the vector with the ghost supplies the remaining momentum. The other possible double mark and the second interval give zero. The integral in $t$ is therefore just the first interval's value.

Every remaining derivative factor is a polynomial in $q_+,r_+$, so the mean substitution still holds. Write the mean as $q_+=u p_+$, $r_+=(1-u)p_+$. For the short cut on the matter line set $u=\ell/(\varepsilon+\ell)$ with $\ell$ the time of the vector. The factor $\varepsilon d\ell/(\varepsilon+\ell)^2$ becomes $du$ on the limiting interval $[1/2,1]$. For the vector boundary use $u=\varepsilon/(\varepsilon+\ell)$ with $\ell$ on the matter line. Its interval is $[0,1/2]$ after reversing orientation. The exponential is $e^{-\varepsilon\ell p^2/(\varepsilon+\ell)}$ in both cases.

For $(0,1)$ the canonical subtraction with zero matter time gives zero because the vector momentum has zero mean and all the differentiations are plus. The positive-time term has measure $\ell\,d\ell/(\varepsilon+\ell)^2=u\,du/(1-u)$ on $[1/2,1]$. The numerator contains $(1-u)p_+$, cancelling the apparent endpoint pole. Omitting this term would change the scalar coefficient of $i p_+$ from $-5/4$ to $-1/2$.

For any polynomial of the remaining jet momenta, the weights after extracting $2i p_{+\dot a}/(16\pi^2)$ are therefore
$$
 \begin{array}{c|cc}
 & 0<u<1/2 & 1/2<u<1\\ \hline
 \gamma\rho_A & -u & -(1-u)-u=-1\\
 \rho_A\Psi & u & u
 \end{array}
$$
Moving to the actual dual action $-\gamma\rho_A$ gives the two positive weights of [equation (1)](README.md#1-the-kernel). Both are independent of the gauge group and of the number of spectator slots.
