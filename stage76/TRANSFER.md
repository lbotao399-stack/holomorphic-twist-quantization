# A composite map compatible with both plus translations

[Tree calculation](RADIAL.md) · [Two linear solves](SPLIT.md) · [Ward insertions](../stage43/SOURCES.md) · [Examples](README.md)

## 1. Translation of a subtracted insertion

Work under [the physical restoration and matching hypotheses](../stage43/README.md), with a compact reductive group, vanishing symmetric cubic gauge trace, canonical kinetic terms and invariant polynomial potentials of valence at least two. Treat masses as interactions. Work on the invariant extension by the constant gauge variable $w$. Let $D=\mathbf D(1)$ be the restored differential on the untwisted BV jets, $s=s_\hbar^{\rm rel}$ the differential on relative holomorphic words and $\iota_{\infty,\hbar}$ the [transported inclusion before gauge projection](../stage43/OPERATORS.md#3-which-composite-represents-a-holomorphic-word). Then
$$
 D\iota_{\infty,\hbar}=\iota_{\infty,\hbar}s .
$$

Use the integration-by-parts prescription for linear sources. For instance, insert $(\partial_{\dot a}\mathcal O)J$ as $-\mathcal O\partial_{\dot a}J$ under the integral. This is possible in ordinary BMHV. With a single marked root the full derivative inserts $i$ times the physical component of the total momentum entering the fields at the root. It can be pulled through the forest recursion:

1. In a subgraph containing the root, conserve momentum at all the other vertices. The factor is the component of its external momentum sum, including bypass legs of the root. It has no dependence on a loop momentum internal to that subgraph.
2. Laurent projection on the subgraph commutes with this polynomial. If a Taylor calculation of the pole is used, multiplication by one momentum increases the subtraction degree by one. In particular the constant pole of the differentiated graph vanishes. The factor commutes with open hatted tensors before closing any external index.
3. A subgraph away from the insertion leaves the derivative untouched. Induct on the number of subgraphs, then apply the same calculation to a varied source, an integrated breaking and each subtracted lower insertion. Constant integrated generators in the source flows carry zero total transfer.

This also proves the derivative property of the single-source change of prescription obtained by such subtractions. An independently chosen finite change must respect integration by parts or conjugate the translation with the charge. Translation invariance of a list of independent mixing coefficients alone would not suffice. Denote physical-plane differentiation in the full complex by $P_{\dot a}$. We have
$$
 [D,P_{\dot a}]=0,\qquad
 P_{\dot a}\iota_{\infty,\hbar}=\iota_{\infty,\hbar}\partial_{\dot a},
 \qquad [s,\partial_{\dot a}]=0.
$$
The last identity also follows from conservation at all the vertices of each slot kernel.

## 2. The two homotopies on physical classes

Use the gauge contraction after the perturbation by the positive powers of the commuting ghost, denoted here by $\iota,\pi,h$ respectively for inclusion, projection and homotopy. Their source or target is the physical BRST space, with differential $Q=Q_\hbar$. Thus
$$
 \pi\iota=1,\qquad 1-\iota\pi=Dh+hD,\qquad
 D\iota=\iota Q,\qquad \pi D=Q\pi .
$$
The [geometric series for the contraction](../stage43/OPERATORS.md#2-a-contraction-that-survives-the-quantum-correction) shows that $\iota$ has gauge ghost numbers at most zero, $\pi$ kills negative numbers and $h$ lowers them by at least one. Consequently
$$
 T_{\dot a}^{\rm phys}=\pi P_{\dot a}\iota
 =\pi_{\rm BRST} P_{\dot a}\iota_{\rm BRST},\qquad
 \pi P_{\dot a}h P_{\dot b}\iota=0 .
$$
In particular the physical translations commute. They are the action of ordinary translations on $D_0$ classes. Write $\Pi=\pi\iota_{\infty,\hbar}$. For maps from the relative words use $dX=QX-(-1)^{|X|}Xs$ and $\delta_{\dot a}X=T_{\dot a}^{\rm phys}X-X\partial_{\dot a}$.

The first and second homotopies are
$$
\begin{aligned}
 K_{\dot a}&=-\pi P_{\dot a}h\,\iota_{\infty,\hbar},\\
 K_{\dot0\dot1}&=\pi(P_{\dot0}h P_{\dot1}h-P_{\dot1}h P_{\dot0}h)\iota_{\infty,\hbar}.
\end{aligned}
$$
Indeed $\delta_{\dot a}\Pi=-\pi P_{\dot a}(Dh+hD)\iota_{\infty,\hbar}=dK_{\dot a}$. For the next equation expand
$$
\begin{aligned}
 \delta_{\dot0}K_{\dot1}
 &=-\pi P_{\dot0}(1-Dh-hD)P_{\dot1}h\iota_{\infty,\hbar}
     +\pi P_{\dot1}hP_{\dot0}\iota_{\infty,\hbar},\\
 h D P_{\dot1}h&=hP_{\dot1}(1-\iota\pi-hD).
\end{aligned}
$$
Subtract the expression with the two indices interchanged. The two-translation terms and single-homotopy terms cancel. The term with $\iota\pi$ vanishes by ghost number. This leaves
$$
 \delta_{\dot0}K_{\dot1}-\delta_{\dot1}K_{\dot0}=dK_{\dot0\dot1}.
$$

Solve for $Z,Y$ by [the two recursions](SPLIT.md#2-a-linear-equation-on-maps), taking $A_{\dot a}=K_{\dot a}-dZ_{\dot a}$. Use the same rotation averaging on the resulting map at all orders, with invariant tree splittings of the field spaces. The two equations for $\Pi-dY$ are
$$
 Q(\Pi-dY)=(\Pi-dY)s,\qquad
 T_{\dot a}^{\rm phys}(\Pi-dY)=(\Pi-dY)\partial_{\dot a}.
$$
These are linear in the map. If necessary choose the higher contractions covariantly by taking equivariant complements for the compact dotted rotation group. Formal inverses then remain equivariant. The subtracted map is homotopic to $\Pi$, including after averaging.

## 3. Fixing the leading map

Here is a tree contraction for which the constant term of $\Pi-dY$ in $\hbar$ equals the literal symmetric tree inclusion followed on its **input** by $U$ of [SPLIT](SPLIT.md#2-a-linear-equation-on-maps).

First remove nonminimal pairs and project to the stationary surface, setting antifields to zero. The projection is a chain map since the off-shell rigid transformations preserve the equations and close for this single supercharge. Its kernel is acyclic for the gauge differential by [the Euler resolution](../stage43/DESCENT.md#1-point-jets-at-zero-supersymmetry-ghost), and remains so by ghost lowering for the total differential. The kernel is translation stable. In the contraction of the kernel the projection of a subsequent derivative is therefore zero. More explicitly, choose any graded section $j$ of the quotient and a contracting homotopy $h$ on the kernel. Replacing $j$ by $j-h(Dj-jD_{\rm quotient})$ makes it a chain section. Use the homotopy of the kernel on its summand and the section of the quotient homotopy on the other. This realizes the quotient calculation even in strings $P h P h$. The same construction can start at gauge ghost degree and be perturbed by lower degrees.

On constant invariants independent of the bare ghost and $w$, the gauge rotations containing the bare ghost cancel. A derivative of $w$ vanishes. This subspace of the quotient is a subcomplex and is preserved by translations. Its complement, the ideal of the bare ghost and $w$, is contractible as in [Stage 43](../stage43/DESCENT.md#1-point-jets-at-zero-supersymmetry-ghost). Take the contraction preserving the subcomplex. The bare ghost and $w$ are absent from the tree inputs after field projection. In particular no derivative in the calculation is taken on a discarded bare ghost.

Use symmetric connection coordinates $u$ and their actual variations $v=D u$, together with on-shell covariant jets. For all four directions use fully symmetric connection jets. In the plus plane their generating function at the base $x$ is
$$
 u(z)=z^{\dot a}V_{\dot a}(x+z),\qquad
 v(z)=-z^{\dot a}\partial_{z^{\dot a}}\mathfrak c(z)
      -g[u(z),\mathfrak c(z)]-2z^{\dot a}\bar\lambda_{\dot a}(x+z).
$$
Here $\mathfrak c(z)$ on the right denotes the differentiated gauge ghost before projection. The coefficient of its order-$j$ term is $-j$. This triangular change has a polynomial inverse at every finite jet order. The remaining covariant jets vary independently of $u,v$, by their rigid transformation on shell. On this subcomplex $D v=0$. For open coordinates in this calculation set the constant ghost and $w$ to zero and then take simultaneous invariants. On a monomial with $N>0$ factors of $u,v$, take $h$ to be the odd derivation $v\mapsto u$, $u\mapsto0$, divided by $N$. Indeed $Dh+hD=1$ there. The projection sets $u=v=0$. As $v$ has top gauge ghost number one and all its lower terms have number zero, the ghost bounds in §2 hold. At positive loop order perturb this tree contraction by $D-D^{(0)}$ using the series of Stage 43. Each perturbation raises ghost number by at most one and each intervening $h$ lowers it by at least one. Thus the bounds continue to hold.

With $u=0$ the relation above gives
$$
 \mathfrak c(z)=-2\int_0^1 z^{\dot a}\bar\lambda_{\dot a}(x+tz)\,dt
                 -\int_0^1 v(tz)\,\frac{dt}{t}.
$$
The radial condition makes each field on this ray its covariant translate. Differentiating $z^{\dot b}V_{\dot b}(x+z)=0$ with respect to $z^{\dot a}$ and integrating the field strength on the ray gives
$$
 \left.P_{\dot a}u(z)\right|_{u=0}=-V_{\dot a}(x+z)
 =\int_0^1 t z^{\dot b}F_{\dot a\dot b}(tz)\,dt .
$$
Here $P$ differentiates the **base** of the ordinary field jets before the substitution. The linear $v$ term in $\mathfrak c$ gives, after $-\pi P_{\dot a}h$,
$$
 \int_0^1\frac{dt}{t}\int_0^1 r t z^{\dot b} F_{\dot a\dot b}(rtz)\,dr
 =\int_0^1(1-r) z^{\dot b}F_{\dot a\dot b}(rz)\,dr.
$$
It is exactly $H_{\dot a}\mathfrak c(z)$. An ordinary field jet has no $v$ dependence. For the two-homotopy expression both derivations $v\mapsto u$ must act and both $u$ factors must be removed by the two derivatives. Terms initially containing $u$ cannot contribute, since $P u$ involves no $v$ and base derivatives on a covariant field introduce no $v$. Only the quadratic $v$ term of the input remains. The two homotopy denominators are $2,1$. Antisymmetrizing the derivatives gives $(H_{\dot0}H_{\dot1}-H_{\dot1}H_{\dot0})/2=H_{\dot0}H_{\dot1}$. Thus both tree homotopies in §2 are the symmetric inclusion of the word homotopies, and the same is true of their linear solves.

It follows that the composite with literal symmetric leading term is
$$
 \boxed{\displaystyle \Pi_{\rm comp,\hbar}^{\nabla}
     =(\Pi-dY)U^{-1},\qquad
      Q_\hbar\Pi_{\rm comp,\hbar}^{\nabla}
      =\Pi_{\rm comp,\hbar}^{\nabla} U s U^{-1},\qquad
      T_{\dot a}^{\rm phys}\Pi_{\rm comp,\hbar}^{\nabla}
      =\Pi_{\rm comp,\hbar}^{\nabla} T_{\dot a}.}
$$
The rotation average in this formula is performed on $\Pi-dY$ and on $U$ **before** forming the inverse. The leading map is injective by the [symmetric symbol test](../stage43/OPERATORS.md#3-which-composite-represents-a-holomorphic-word). A linear finite mixing has been fixed here. No multiplication rule for coincident renormalized insertions follows from a linear change alone. Use [the higher source contacts](../stage43/CONTACTS.md) for those.

## 4. A single central ghost

For a central direction a single positive ghost jet forms a direct summand of the word complex. Its differential is zero and no other word maps to it. For the absence of an incoming term use the length count of [§1 of SPLIT](SPLIT.md#1-which-derivative-modules-are-free). As a translation module it has two generating letters $\partial_{\dot a}\mathfrak c$ and one relation
$$
 \partial_{\dot0}(\partial_{\dot1}\mathfrak c)
 -\partial_{\dot1}(\partial_{\dot0}\mathfrak c)=0 .
$$
Their physical images with the prescribed leading term have curl $Q_- f_{++}$, which need not vanish as a polynomial on shell. For the [two oppositely charged doublets](../stage69/compare.py) the four terms of this curl have coefficients $-2\sqrt2 g,-2\sqrt2 g,2\sqrt2 g,2\sqrt2 g$ on $\bar\phi_I\psi_+{}^I$ read by species. No positive loop correction cancels a nonzero tree coefficient.

For ordinary point operators keep $\Pi$ and the two homotopies on this summand. If both translations must intertwine as equalities, use the free resolution
$$
 0\longrightarrow R\xrightarrow{(-p_{\dot1},p_{\dot0})}
 R^2\xrightarrow{(p_{\dot0},p_{\dot1})}
 (p_{\dot0},p_{\dot1})\longrightarrow0 .
$$
Exactness follows from relative primality. Map the two odd generators of $R^2$ to $\Pi(\partial_{\dot a}\mathfrak c)$, and the even relation generator to
$$
 K_{\dot0}(\partial_{\dot1}\mathfrak c)-K_{\dot1}(\partial_{\dot0}\mathfrak c).
$$
Its $Q$ is the curl by §2. Its leading term is $f_{++}$ by §3. Extend by physical translations. This is a strict chain map on the resolution of this linear summand. On cohomology it induces the original map, since translations of the original cycles agree up to the displayed homotopies. No extra physical degree of freedom was added.
