# Local equivalence of the field complexes

[Jet calculation](JETS.md) · [Physical normalization](PAIRING.md) · [Checks](jets.log)

## 1. Explicit holomorphic theory

Use coordinates dual to the four flat derivatives in [PHYSICAL §1](PHYSICAL.md#1-shift-before-eliminating-anything). Denote the two plus derivatives by $\partial_{\dot\alpha}$ and write $\bar\partial$ for the exterior differential along the two minus directions. Use antiholomorphic forms of degrees zero, one and two. The coefficient at form degree $p$ has ghost number minus R weight equal to the bottom degree minus $p$. Forms stand on the left and the odd vertical differential $s$ anticommutes with their differentials.

Resolve the divergence constraint by allowing an unrestricted odd vector $c$ and a scalar $h$ with bottom degrees one and zero. The scalar describes the logarithm of the holomorphic volume density in the flat frame. The duals are the one-form density $b$ and the scalar density $n$ of bottom degrees zero and one. On a fixed holomorphic volume their components are those of [JETS §4](JETS.md#4-the-one-form-and-its-gauge-ghost). The equations on full antiholomorphic superfields are
$$
\begin{aligned}
 (s+\bar\partial)c^{\dot\alpha}
    &=c^{\dot\beta}\partial_{\dot\beta}c^{\dot\alpha},\\
 (s+\bar\partial)h
    &=c^{\dot\beta}\partial_{\dot\beta}h+\partial_{\dot\beta}c^{\dot\beta},\\
 (s+\bar\partial)n
    &=\partial_{\dot\beta}(c^{\dot\beta}n),\\
 (s+\bar\partial)b_{\dot\alpha}
    &=\partial_{\dot\beta}(c^{\dot\beta} b_{\dot\alpha})
       +(\partial_{\dot\alpha}c^{\dot\beta})b_{\dot\beta}
       +\partial_{\dot\alpha}n-n\partial_{\dot\alpha}h .
\end{aligned}
$$
For instance $(s+\bar\partial)e^h=\partial_{\dot\alpha}(c^{\dot\alpha}e^h)$. The last two terms in the last line are $e^h\partial_{\dot\alpha}(e^{-h}n)$. Thus the latter transform as a one-form density, which checks the mixed sign. The square is zero by the vector bracket and its action on scalar and one-form densities.

On holomorphic point jets pair each derivative of $h$ with its image. The linear pivots are the independent divergence jets of $c$. On the quotient one has $h=0$, $\partial_{\dot\alpha}c^{\dot\alpha}=0$ with their derivatives. The remaining dual reduction is [JETS §4](JETS.md#4-the-one-form-and-its-gauge-ghost). All these projections have algebraic inverses up to homotopy on formal jets. For example, on homogeneous degree $j$ a right inverse to the divergence sends a scalar polynomial $f(z)$ to $z^{\dot\alpha} f(z)/(j+2)$. This formula concerns Taylor polynomials at a point. It is **not** an inverse spatial derivative on the dynamical fields.

## 2. Why the point calculation gives a local field map

Use the parent construction of [Barnich and Grigoriev, 1009.0190, Propositions 2.3, 2.4 and 2.6](https://arxiv.org/pdf/1009.0190#page=13). We detail the backgrounds and finiteness because both matter here.

For every field, ghost and antifield introduce independent formal jets, now with components in exterior forms along the base. On a jet $\Phi_I$ of multi-order $I$ let $D_\mu^{\rm jet}\Phi_I=\Phi_{I+\mu}$. The physical parent equation uses, on the right, the jet prolongation of the physical differential together with $dx^\mu D_\mu^{\rm jet}$, and on the left the parent vertical differential plus $d_x$. Identifying the jets with ordinary derivatives and setting positive auxiliary form components to zero gives the original system. To see the reverse elimination, the part $dx^\mu\partial/\partial y^\mu$ on the formal Taylor series in $y$ anticommutes with $y^\mu\partial/\partial(dx^\mu)$ to the sum of Taylor and exterior degrees. Divide the latter operator by this sum in positive degree. The transpose gives the reversal on coordinate functions. In solving for the images of these pairs, the $x$ derivative and the prolonged field differential raise the degree relative to this contraction as in Proposition 2.4. Equivalently, the reversal on coordinates raises the auxiliary form degree, and replacing a jet by the ordinary derivative lowers its positive Taylor order. At fixed polynomial order only boundedly many form degrees occur. The solution for the surviving degree-zero jet has all its higher zero-form jets equal to the ordinary derivatives. Only finitely many ordinary derivatives enter a given coordinate. The holomorphic theory uses the identical construction in the **two plus directions**, with $\bar\partial$ already on the left.

In the physical system the only undifferentiated $C^\mu$ in the variation of any jet occurs as $C^\mu D_\mu^{\rm jet}$. For duals this follows by integrating the diffeomorphism action by parts, which adds the density term with a derivative on the ghost. Absorb $dx^\mu D_\mu^{\rm jet}$ in $C^\mu+dx^\mu$. The full parent is now the point differential on superfields with $d_x$ on the left. In the holomorphic system the corresponding substitution is $c^{\dot\alpha}+dz^{\dot\alpha}$, where $dz^{\dot\alpha}$ is dual to $\partial_{\dot\alpha}$. It includes the $h,b,n$ equations exactly. Both use the same $d_x$.

On the physical side the generalized vector connection at the parent background has **both** the plus coframe $dz^{\dot\alpha}$ and the minus coframe, denoted by $d\bar z^{\dot\alpha}$. The point reduction sets $v^{-\dot\alpha}=0$. It is necessary to identify the two background completions. On the on-shell connection and tensor target of [PHYSICAL §3](PHYSICAL.md#3-removing-the-equations-and-the-connection-jets), use the vector field
$$
 [s,\partial/\partial\widetilde\xi^{\dot\alpha}].
$$
It commutes in the graded sense with $s$ and at the flat background differentiates $v^{-\dot\beta}$ by $-2i\delta_{\dot\alpha}^{\dot\beta}$ by the first equation of [JETS](JETS.md). Its other components at that background are zero, also in the presence of the constant vector coframe. Indeed the auxiliary, tensor and Lorentz entries there vanish. Exponentiate the vector field multiplied on the left by $d\bar z^{\dot\alpha}/(2i)$. This even substitution commutes with $s$ and $d_x$ and sends the minus background to zero. It terminates after the quadratic term in the two exterior generators. This step uses the commuting dotted ghost, not a gauge transformation with a nonconstant spacetime parameter. The surviving plus background is exactly the one in the holomorphic parent. The residual ghost $n+cb$ and curvature have zero background.

It remains to justify use of the point contractions on superfields. A target pair $u,su$ provides one pair per form component after replacing the second entry by the actual parent variation of the first. The extra $d_x$ term is triangular in form degree. Changing the constant plus coframe in an algebraic target substitution amounts to inserting $dz$ in the vector ghost. Such insertions are nilpotent in exterior degree and give a finite triangular correction. In particular, eliminating the symmetric jets of $b$ with the full background is legitimate even though the term $dz^{\dot\alpha}\partial_{\dot\alpha}b$ is present. These reductions identify the two parent systems through exactly the same superfield version of [JETS §3](JETS.md#3-every-nonlinear-coefficient).

## 3. Constructing the map in either direction

Here is an algorithm for each arrow, including arrows needed in the direction opposite to a quotient. Work with local differential substitutions and formal series in the fluctuations. After the pair changes above, use coordinates $u,v=su,x$, where $x$ survives. The quotient variation is $f(x)$ and $s x-f(x)$ belongs to the pair ideal.

At linear order the off-diagonal map from $x$ to pair coordinates is closed for the differential on linear maps, by $s^2=0$. Compose with the pair reversal to make it exact, and subtract the primitive from $x$. At order $j>1$ require $sX=f(X)$ for the corrected $X=x+\cdots$. The current order-$j$ residual belongs to the pair ideal. Squaring the two differentials gives its closure for the linear differential on maps. Reverse pairs on its outputs, dividing by the positive total pair count on each monomial. This is a primitive because the reversal anticommutes with the linear differential on the other arguments. Subtract it at order $j$ and prolong to ordinary derivatives. In this step all ordinary derivatives of a pair are pairs. Thus the reversal commutes with total derivatives. This is a multiplicative change of field coordinates. A linear homotopy on products alone would not establish that fact.

Take a lift across the holomorphic parent, the common tensor quotient, the inverse coframe displacement, then a lift across the physical parent, using these substitutions or their projections in the direction needed. Each finite output coefficient uses finitely many Taylor slots. The two final field spaces have finitely many components. The resulting map from the holomorphic system into the physical one intertwines the full differentials. Its linear term has a polynomial homotopy inverse in ordinary momentum. In particular evaluation at zero momentum and at any fixed complex momentum gives inverse maps on linear cohomology. The construction is equivariant for dotted rotations and the three preserved gradings of [PHYSICAL §1](PHYSICAL.md#1-shift-before-eliminating-anything). Choose equivariant splittings in the finite symbol spaces. The substitutions do not remove the plus derivatives of a point operator by integration by parts.

This proves equivalence of the local field complexes. A Lagrangian comparison additionally needs the pulled-back two-form, computed in [PAIRING](PAIRING.md).
