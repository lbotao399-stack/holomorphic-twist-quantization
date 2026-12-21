# The curvature correction to a derivative

[Charge and examples](README.md) · [Both translations at all loops](TRANSFER.md) · [Coefficient procedure](SPLIT.md)

## 1. What the tree map does

Use the [Paper I curvature](../papers/I_dr_axiomatic/sections/s04_origins.tex#L12-L13) with the invariant form $\kappa$ on the compact Lie algebra. As in [Stage 72](../stage72/README.md) suppress the undotted plus on derivatives and connections. The fixed dotted components in the chosen frame are $\dot 0,\dot 1$. The commutator has the real structure constants $C^A{}_{BC}$ on abstract Lie slots. On a column of chiral matter $V_{\dot a}$ acts by $-iV_{\dot a}{}^A t_A$. On the linear dual use the negative transpose. Write $F_{\dot a\dot b}$ for the curvature in this plane, so that
$$
 [\nabla_{\dot a},\nabla_{\dot b}]X=g[F_{\dot a\dot b},X],
 \qquad
 F_{\dot0\dot1}=f_{++}=\partial_{\dot0}V_{\dot1}-\partial_{\dot1}V_{\dot0}
                      +g[V_{\dot0},V_{\dot1}]
$$
on the adjoint. The corresponding action replaces the bracket on other representations. The field projection of $\widetilde f_{++A}$ is $\kappa_{AB} f_{++}{}^B$. In this calculation $X$ is any of $f_{++},\bar\phi,\psi_+$. Dotted component indices in polynomial arguments are contracted with a commuting polarization $z^{\dot a}$.

For $X(z)$ the exponential generating function of symmetric plus jets, [the classical map](../stage43/OPERATORS.md#3-which-composite-represents-a-holomorphic-word) sends
$$
 X(z)\longmapsto e^{z^{\dot a}\nabla_{\dot a}}X,\qquad
 \mathfrak c(z)\longmapsto
 -2\int_0^1 z^{\dot a}e^{t z^{\dot b}\nabla_{\dot b}}\bar\lambda_{\dot a}\,dt .
$$
Here $\mathfrak c(z)$ has zero constant term. Each exponential is its formal Taylor series with $1/j!$ in order $j$. Only invariant words are used in taking the physical map. Use the [tree differential $s_0$ in these letters](../stage69/ordinary.py#L63-L94), with the bare ghost dropped after constant rotations have cancelled. The field equations give, on the plus projection,
$$
 Q_-V_{\dot a}=-2\bar\lambda_{\dot a},\qquad
 Q_-\bar\lambda_{\dot a}=0,\qquad
 Q_- f_{++}{}^A=-2\nabla_{\dot a}\bar\lambda^{\dot a A}
 =-2\sqrt2\,g\kappa^{AB}\bar\phi_I(t_B)^I{}_J\psi_+{}^J .
$$
The last equality uses the gaugino equation with the canonical matter kinetic term. The matter slots $I,J$ are contracted with their duals. The barred scalar is annihilated by $Q_-$ and the matter fermion maps to $-i\sqrt2\,\partial\bar W/\partial\bar\phi_I$. These signs refer to the completed physical letters, before the conversion to $\mathfrak b,\beta$.

For a power of $\nabla$ use the derivative-of-exponential identity
$$
 [Q_-,e^{z^{\dot a}\nabla_{\dot a}}]X
 =-2g\int_0^1
 \big[z^{\dot a}e^{t z^{\dot b}\nabla_{\dot b}}\bar\lambda_{\dot a},
                          e^{z^{\dot c}\nabla_{\dot c}}X\big]\,dt .
$$
Indeed differentiating a product inserts the variation at each of its positions, and $\int_0^1 t^j(1-t)^k dt=j!k!/(j+k+1)!$. Applying this identity to the integrated gaugino gives an integral over $0\le u\le t\le1$. The bracket of the two odd entries is symmetric, giving $g[\mathfrak c(z),\mathfrak c(z)]/2$. Thus the map is a chain map on shell.

## 2. Differentiate the base point

Denote by $T_{\dot a}$ the action of a physical derivative on these symmetric covariant words. On an invariant product the connection terms of the simultaneous rotation sum to zero. Compute with $\nabla_{\dot a}$ on the individual factors.

Define the odd derivation $H_{\dot a}$ by its value on the ghost jets. It is zero on every other generator. In the jet algebra,
$$
 H_{\dot a}\mathfrak c(z)
 =\int_0^1 (1-t)\,z^{\dot b} F_{\dot a\dot b}(tz)\,dt .
$$
In particular the [two-component rule](translation.py) on $\partial_{\dot0}^p\partial_{\dot1}^q\mathfrak c$ for $p+q>0$ is
$$
 \frac{q\,\partial_{\dot0}^p\partial_{\dot1}^{q-1} f_{++}}{(p+q)(p+q+1)},
 \qquad
 -\frac{p\,\partial_{\dot0}^{p-1}\partial_{\dot1}^{q} f_{++}}{(p+q)(p+q+1)} .
$$
A term with vanishing numerator is omitted. This follows by integrating $t^{p+q-1}(1-t)$. In a nonorthonormal Lie basis use $\kappa^{AB}\widetilde f_{++B}$ for the curvature jet with upper index.

**Claim.** On invariant words with no bare ghost,
$$
 \boxed{T_{\dot a}=\partial_{\dot a}+s_0H_{\dot a}+H_{\dot a}s_0 .}
$$
Here the first term differentiates the word in the **commuting** holomorphic jets. In particular it acts on $\mathfrak c(z)$ by $\partial_{z^{\dot a}}\mathfrak c(z)-\partial_{\dot a}\mathfrak c(0)$.

**Calculation for $X$.** Moving the derivative through the exponential gives
$$
 \nabla_{\dot a} X(z)
 = e^{z^{\dot b}\nabla_{\dot b}}\nabla_{\dot a}X
 +g\left[\int_0^1 z^{\dot b}F_{\dot a\dot b}(tz)\,dt, X(z)\right].
$$
Differentiating the exponential with respect to $z^{\dot a}$ gives the same first term and gives $t\,dt$ in the commutator. Their difference is $g[H_{\dot a}\mathfrak c(z),X(z)]=H_{\dot a}s_0X(z)$. A term from a potential or the gaugino equation contains no ghost.

**Calculation for the integrated gaugino.** Write $L_{\dot a}=-2\bar\lambda_{\dot a}$ in this calculation, and let $(\nabla_{\dot a}L_{\dot b})(tz)$ denote the parallel translate of the derivative. The same two identities at $tz$ give the following difference between the base and the jet derivative:
$$
\begin{aligned}
 (T_{\dot a}-\partial_{\dot a})\mathfrak c(z)
 &=\int_0^1 (1-t)z^{\dot b}
       (\nabla_{\dot a}L_{\dot b}-\nabla_{\dot b}L_{\dot a})(tz)\,dt\\
 &\quad+g\int_0^1(1-u)
 \left[z^{\dot b}F_{\dot a\dot b}(uz),
              \mathfrak c(z)-\mathfrak c(uz)\right]du.
\end{aligned}
$$
For the first line use $\int_0^1 (L_{\dot a}(tz)-L_{\dot a}(0))dt
=\int_0^1(1-t) z^{\dot b}(\nabla_{\dot b}L_{\dot a})(tz)\,dt$.
For the second interchange $0\le u\le t\le1$. The curl is $Q_-F_{\dot a\dot b}$. Together with the bracket containing $-\mathfrak c(uz)$ this gives $s_0H_{\dot a}\mathfrak c(z)$. The other bracket gives $H_{\dot a}s_0\mathfrak c(z)$. This proves the claim. In particular, already on the first jet
$$
 (T_{\dot a}-\partial_{\dot a})\partial_{\dot b}X
 =\frac g2 [F_{\dot a\dot b},X].
$$

## 3. Two derivative directions

The two $T$ commute on invariants since their commutator is a common gauge rotation by $g f_{++}$. Their homotopies obey
$$
\begin{aligned}
 [\partial_{\dot0},H_{\dot1}]-[\partial_{\dot1},H_{\dot0}]&=0,\\
 [H_{\dot0},s_0H_{\dot1}+H_{\dot1}s_0]&=0 .
\end{aligned}
$$
Both are derivations. In the first line the coefficient on a ghost of order $d=p+q>0$ is $-1/(d+1)+(d+2)/((d+1)(d+2))$. For the second, the action on $X$ vanishes because the correction contains no ghost. On $\mathfrak c(z)$ the two terms with curvature jets in the bracket cancel, since
$$
 [H_{\dot0}\mathfrak c(tz), z^{\dot b}F_{\dot1\dot b}(tz)]
 =
 [H_{\dot1}\mathfrak c(tz), z^{\dot b}F_{\dot0\dot b}(tz)] .
$$
Both have the same factor $-z^{\dot0} z^{\dot1}$. The remaining bracket of $H_{\dot0}\mathfrak c(z)$ and $H_{\dot1}\mathfrak c(z)$ vanishes because the two even entries are scalar multiples of the same Lie element. Consequently
$$
 T_{\dot0}H_{\dot1}-H_{\dot1}\partial_{\dot0}
 -T_{\dot1}H_{\dot0}+H_{\dot0}\partial_{\dot1}
 =s_0 H_{\dot0}H_{\dot1}-H_{\dot0}H_{\dot1}s_0.
$$
The corresponding identity with the entire quantum differential has an additional term. [The six nonzero coefficients](README.md#2-a-one-loop-test) give a test of this distinction.
