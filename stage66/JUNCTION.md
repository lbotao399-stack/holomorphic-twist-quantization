# The fermion path and its gauge variation

[Statement](README.md) · [Chiral kinetic vertices](../stage26/chiral/smodel.py) · [Exact contractions](spinor.py) · [Ordered trees](chains.py)

## 1. Open the marked graph

Use the [Stage 25 frame](../stage25/conventions.py), weight $e^{S/\hbar}$, $\rho_A=-it_A$ and the [Stage 64 spinors](../stage64/SCALAR.md). Apply the [root count](../stage62/TREES.md#1-open-the-root). The incoming fermion, outgoing fermion and outgoing ghost have a unique common vertex in the opened tree. Matter lines join the fermion ends. The ghost arm includes the dotted gaugino test $i b_{+\dot a}/2$. An insertion with three odd legs must be at the common vertex, since every other odd degree is two. A marked curvature or a single-spinor variation converts one arm into an even line. Each further attachment away from the three arms is a pure curvature tree.

A scalar seagull would pair two minus polarizations, or a minus polarization with a zero-plus vector. A four-vector vertex off the matter line has the same zero as [Stage 62 §2](../stage62/TREES.md#2-currents). A remaining quartic action variation has only barred vector ends, so its sum vanishes by the ordinary covariant variation. An internal $D$ line would close a cycle along the matter line. With no superpotential an $F$ slot can only reach the auxiliary dual at the endpoint considered below. The quadratic insertion between two propagators with physical matter ends cancels by [Stage 64 §2](../stage64/SCALAR.md#2-quadratic-defect-on-a-matter-propagator).

At the common vertex let $r$ enter from the ghost, $s$ from the fermion output and $-q$ from the input, $q=r+s$. Write $\det(p,k)=p_{+\dot+}k_{+\dot-}-p_{+\dot-}k_{+\dot+}$. Take the external hat test $u$ with $uu^{\mathsf T}=1$, $u\Gamma^m u^{\mathsf T}=0$, $u\Gamma^m\Gamma^l u^{\mathsf T}=-\hat g^{ml}$, and $\hat{\not p}=\hat p_m\Gamma^m$. In spinor order $+,-,\dot+,\dot-$ let $e_+=(u,0,0,0)^{\mathsf T}$, with each block transposed to a column. Use the physical numerator with only the four-dimensional slash and the mixed sterile numerator with only the hat slash. Both have denominator $p^2$ in $d=4-2\epsilon$.

## 2. Currents before the common vertex

Divide out the [pure branch factors](../stage62/TREES.md#2-currents) and the ordinary weights of the three arms. All divisions below are at generic momentum. The [matrix test](chains.py) restores them and evaluates polynomial expressions throughout.

**Input.** On a propagator of momentum $p$ from the physical input, the physical and sterile rows are
$$
 X=(0,0,-p_{+\dot+}u,-p_{+\dot-}u),\qquad Z=(0,i u\hat{\not p},0,0).
$$
Let $P(k)=(0,-k_+,0)$ be the ordinary curvature current of momentum $-k$ at a vertex. Multiplication by the dotted-to-undotted block of $C_d\gamma(P(k))$ sends $X$ to $i\det(p,k)e_+^{\mathsf T}$. Hence a merger propagates these same two rows at $p+k$, with the common factor $i\det(p,k)$. An operator insertion on the curvature branch at this merger gives $X Y_2 E(k)^{\mathsf T}=0$, since the dotted Yukawa block $Y_2$ pairs one hat letter with $u$. The variation on $\phi,\Psi,V$ has the opposite tensor before the spinor test and is zero here as well. No other marked input merger can reach the vertex.

**Ghost.** From [Stage 62 §2–3](../stage62/TREES.md#2-currents) the normalized ordinary components are $1,iL(r)/2$ and the marked vector is $iJ_r$, with
$$
 L(r)=(0,-iu\hat{\not r},r_{+\dot+}u,r_{+\dot-}u),\quad
 J_r=(0,j_r,-\hat r/2),\qquad \det(r,j_r)=-\hat r^2.
$$
Both the direct ghost and the gaugino-to-ghost mixed line enter the coefficient $1$.

**Fermion output.** Starting at the output of momentum $c$, let $p$ be the old momentum, $k$ the spoke, $s=p-k$. The physical column has components $(u^{\mathsf T},B u^{\mathsf T},0,0)$ with $B=0$ initially. The second component drops out of the next transport. The sterile column has only the dotted block $-i z_p\,\hat{\not p}u^{\mathsf T}$. Initially $z_c=0$. Multiplying the physical column by the gauge matrix gives the dotted pair $i(-k_{+\dot-},k_{+\dot+})u^{\mathsf T}$. Propagating with both numerators gives the first physical component and the updated sterile column with common weight $i\det(p,k)$, where
$$
 z_s=\frac{k_+}{\det(p,k)},\qquad \det(s,z_s)=1 .
$$
For the marked path let the scalar coefficient be $-i\sqrt2 A_p$, initially zero. The scalar gauge step, the new operator cut and the new action cut give, respectively,
$$
\begin{aligned}
 i\det(p,k)(-i\sqrt2 A_p),\qquad
 -\sqrt2\hat k^2,\qquad
 \sqrt2\hat p^2\det(k,z_p).
\end{aligned}
$$
The last entry uses the mixed propagator at $p$. The purely physical cubic variation is zero. Consequently
$$
 \begin{aligned}
 A_s&=A_p+\frac{\hat p^2\det(k,z_p)-\hat k^2}{\det(p,k)},\\
 j_s&=A_s s_+-\hat s^2 z_s
 =\frac{-(\det(k,j_p)+\hat k^2)s_+-\hat s^2 k_+}{\det(p,k)}.
 \end{aligned}
$$
This is the same recurrence as for the ghost arm. The identity $\hat s^2\det(s,z_s)=\hat s^2$ also holds at the endpoint $s=c$.

## 3. The central contractions

Order the outputs ghost then fermion. Put the odd cut before the input fermion. A cut on the ghost arm is followed by the physical input contraction and then the output spinor. At the dotted Yukawa vertex the scalar mark on the other arm crosses the input contraction once. The two terms are
$$
 -\det(j_r,q),\qquad
 -(-i\sqrt2 A_s)\frac{i\sqrt2}{2}\det(s,r)=-A_s\det(s,r).
$$
The variation of the gauge vertex and the variation of $\phi$ in the dotted Yukawa coupling give opposite three-fermion terms. Their only supported triples in the order dotted matter, dotted gaugino, undotted matter are $(\dot+,\dot-,-)$ and $(\dot-,\dot+,-)$. The first array has entries $-2i,2i$ and the second $2i,-2i$. Both spin pairings reduce to the same unit matrix element on these columns.

For the gauge variation, write the ordered physical and sterile blocks at the source end as $X,Z$ above with $p=q$. The barred variation of the kinetic term cancels the variation of the gauge field in the gauge vertex. Vary both mixed kinetic terms. With the ghost, physical spinor and sterile spinor at a fixed vertex, permute the odd slots into input, ghost, output, then multiply by $-1$ for the reversed input Wick pair. The contributions of the two mixed placements are
$$
\begin{array}{c|c|c}
\text{input}&\text{output}&\text{contraction}\\ \hline
 Z &\text{physical}& i^2 u\hat{\not q}\hat{\not q}u^{\mathsf T}=\hat q^2\\
 X &\text{sterile}& u\hat{\not s}\hat{\not s}u^{\mathsf T}\det(q,z_s)
 =-\hat s^2\det(q,z_s).
\end{array}
$$
In both terms the derivative on the physical spinor and the derivative on the ghost sum to minus the sterile momentum. Transposition of the hatted gamma compensates the reversed kinetic order. This adds the two halves. [The array calculation](spinor.py) retains all three momentum slots before applying conservation.

Putting the four contributions together,
$$
\begin{aligned}
 &-\det(j_r,q)-A_s\det(s,r)+\hat q^2-\hat s^2\det(q,z_s)\\
 &=-\det(j_r,s)-\hat r^2-\det(j_s,r)-\hat s^2\det(z_s,r)
   +\hat q^2-\hat s^2+\hat s^2\det(z_s,r)\\
 &=-\det(j_r,s)-\det(j_s,r)+2\hat r\cdot\hat s .
\end{aligned}
$$
Dropping the gauge variation would remove both the cross term and the compensation of the last sterile column.

**Auxiliary dual.** If the output arm is nonempty, its first vertex is multiplied by $i\sqrt2$ on replacing the external fermion by the [Stage 25 right dual](../stage65/README.md#2-the-auxiliary-dual-and-the-change-of-frame). If the dual itself is at the common vertex, the gauge variation in the table is replaced by a different diagram. The gauge row $g c^A\bar F_J(\rho_A)^J{}_K\bar F^{\ddagger K}$ reaches the $F$ slot of the quadratic action breaking. The physical $F,\Psi$ variation is zero. For momentum $q$ on $F$, the $F,Z$ row has second component $+\sqrt2 u\hat{\not q}$. Pair it with the incoming sterile row using the reversed Wick sign and the auxiliary line $-1$. The result is $i\sqrt2\hat q^2$. The two cubic variations containing $F$ vanish independently after summing their terms. This restores the full dual coefficient also at $j=n$.

## 4. Projection, subtractions and frame

The central expression is minus [Stage 63 (3)](../stage63/JOINT.md#3-signs-and-contraction-at-the-common-vertex) for unit input coefficient. On the reversed fermion arm each $i\det(p,k)$ is $-i$ times the corresponding forward path minor. All off-path attachments have merger determinants. Thus the only unmerged numerator is minus [Stage 62 (4)](../stage62/TREES.md#3-a-marked-prefix-of-the-path). No divided coefficient is needed on the boundary.

The second physical component $B$ cancels before any integration. Every surviving contraction has only plus components and one hatted pair. Each such pair at the cubic variation is on an incident sterile edge, or at an operator cut has one factor on the marked leaf. In a proper subgraph avoiding the mark the corresponding edge momentum is fixed. If the mark is inside, apply both the open pole and the lower insertion from a closed trace. These are the [linear replacements of Stage 62](../stage62/FORESTS.md#1-take-the-pole-on-open-indices). The auxiliary line in §3 has constant propagator and is contracted first. The quadratic physical cancellation between equal denominators is unchanged on a bridgeless subgraph. Parallel means kill an off-path merger. The only other possible inner variance belongs to a path interval. Its exterior first or last minor remains, with parallel plus means. A further variance is impossible. This proves the same full-scale restriction for both columns and all input jets.

The fermion normalizations cancel. Converting the differential and ghost, the curvatures, the negative central sign, the path phases, the structure constants and the matter generators gives
$$
 -(-2i)^n(-1)(-i)^n(-1)^j(-i)^{n-j+1}
 =-2^n i^{n-j+1}.
$$
For the [Paper I chain](../papers/I_dr_axiomatic/sections/s12b_fan.tex#L525-L537) the corresponding calculation is $(-4)^j(-i)(-4i)^{n-j}(-1/2)^n$, giving the same coefficient.

## 5. Test before collapsing the mixing

In the one-loop archive the ghost–gaugino product has two denominators before cancellation. Of 28 nonzero insertion entries, four differ as polynomials in the simplex variables. For input positions $\alpha,\beta$ let $X=i(\alpha-\beta)\cdot U$ and $Y=i(\alpha-\beta)\cdot V$ with $(U,V)$ the ordered two momenta of the simplex. The exact test uses
$$
 \int_0^1 d y_C\int_0^{1-y_C}d y_W\,
 e^{Xy_C+(X+Y)y_W}
 =\frac1{X(X+Y)}-\frac{e^X}{XY}
    +\frac{e^{X+Y}}{Y(X+Y)} .
$$
Generate each monomial $y_C^i y_W^j$ by $(\partial_X-\partial_Y)^i\partial_Y^j$. Apply the displacement coefficients afterwards. In [all four comparisons](one.log) the three rational coefficients of the difference vanish separately. The original integrals are entire. Equality therefore holds for every input derivative, including when the displayed denominator is zero.
