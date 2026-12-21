# Ordinary graphs on the scalar line

[Coefficient](README.md) · [Vertices](action.py) · [Tree enumeration](scalar.py) · [Proper residues](subtractions.py)

## 1. Open the operator

Use the [Stage 25 frame](../stage44/FRAME.md), weight $e^{S/\hbar}$, and the [Stage 26 chiral action](../stage26/chiral/smodel.py). The supersymmetry parameter is the unit one used there. A momentum enters the vertex at its displayed slot. Strip $g$ at each cubic vertex. On the scalar line the colour is $(\rho_A)^J{}_I$ with $J$ on $\bar\phi$ and $I$ on $\phi$, where $\nabla=\partial+gV^A\rho_A$. Write $F_{IJK}$ for the alternating gauge vertex in the trace metric.

The [root count](../stage62/TREES.md#1-open-the-root) leaves a tree with $n+1$ single inputs and two outputs. For the present row these are one $\bar\phi$ and $n$ curvatures in, one ghost and one $\bar\phi$ out. The bound on a single tested output removes the nonlinearities of the input letters. The scalar has zero operator defect. Retain both the curvature defect $E_{\mathfrak f}$ and the action defect $s_d S_d$.

Every matter vertex has two matter ends at the specified coupling order. Thus they lie on the unique path between the two scalar ends. A $D$ line ending at two scalar vertices closes a cycle. A single $F$ or $\bar F$ line cannot end on the other auxiliary without a superpotential vertex or a second defect. The purely gauge variation reduces to the three-gaugino defect as in [Stage 44](../stage44/FORESTS.md#1-untwisted-action-and-cut-vertices). There is only one ordinary odd end, the ghost output including its barred gaugino realization. A trivalent odd subgraph of a tree needs at least three ends. This removes that defect, the matter three-spinor defect and the BRST defect $c\Psi Z$, where $Z$ is the sterile partner. It also leaves a unique junction of the two scalar arms and the ghost arm.

Off these arms the only branches are pure curvature trees. For momentum $k$ use their vector and marked spinor currents from [Stage 62 §2](../stage62/TREES.md#2-currents),
$$
 P(k)=(0,-k_+,0),\qquad
 E(k)=i\hat{\not k} L(k),\qquad
 L(k)=(0,-i\hat{\not k},k_{+\dot+},k_{+\dot-}).
$$
The vector slots are $V_+,V_-,\hat V$. The spinor order is $+,-,\dot+,\dot-$. A common branch factor multiplies both currents after summing its possible marks. Here $\hat{\not k}=\hat k_m\Gamma^m$ and $\{\Gamma^m,\Gamma^l\}=-2\hat g^{ml}$. For two momenta write $\det(r,k)=r_{+\dot+}k_{+\dot-}-r_{+\dot-}k_{+\dot+}$. An ordinary four-vector vertex vanishes by the same argument as in Stage 62. The scalar seagull pairs two $P$'s or one $P$ with a marked vector of zero plus component. Each pairing is zero. At a quartic defect all other branches are ordinary, so every attached vector is barred. The quartic variation then vanishes by the four-dimensional covariant action identity, as in [Stage 52](../stage52/README.md). No hatted vector can be supplied by an unmarked off-path branch.

## 2. Quadratic defect on a matter propagator

Let $u$ be the external unit row in the hatted spin space with $u\Gamma^m u^{\mathsf T}=0$ and $u\Gamma^m\Gamma^l u^{\mathsf T}=-\hat g^{ml}$. For an incoming $\bar\phi(p)$ the quadratic variation has the following rows, first on $\Psi(-p)$, then on $Z(-p)$,
$$
 (0,i\sqrt2\,\hat p^2u,0,0),\qquad
 \sqrt2(0,0,p_{-\dot-}u\hat{\not p},-p_{-\dot+}u\hat{\not p}) .
$$
The two barred terms of the spinor kinetic variation cancel the barred part of the scalar kinetic variation. The remaining scalar term comes from the hatted kinetic term. Varying the two mixed kinetic terms gives the second row with the two factors $1/2$ added.

To propagate to an ordinary matter vertex multiply the first row by the barred numerator at $-p$ and the second by the hatted numerator there. Their dotted blocks are
$$
 i\sqrt2\,\hat p^2(p_{-\dot+}u,p_{-\dot-}u),\qquad
 -i\sqrt2\,\hat p^2(p_{-\dot+}u,p_{-\dot-}u).
$$
Their undotted blocks vanish. This removes the bivalent insertion before division by the two equal denominators. No other vertex has a sterile leg without using a second defect.

## 3. Scalar and spinor propagation

For incoming momenta $x,z$ at $\bar\phi,\phi$, respectively, the four scalar gauge terms give $i(z-x)\cdot V$. Since $p\cdot P(k)=\det(p,k)/2$, the ordinary step is $-i\det(p,k)$ on either arm,
$$
 i(-2p-k)\cdot P(k)=-i\det(p,k),\qquad
 i(k-2p)\cdot P(k)=-i\det(p,k).
$$
The first has $x=p+k,z=-p$ on the input arm. The second has $x=p,z=k-p$ on the output arm.

The Yukawa matrices in the order $(\lambda,\psi)$ at $\bar\phi$ and $(\bar\psi,\bar\lambda)$ at $\phi$ are both $-\sqrt2\varepsilon$ on the indicated two components, with $\varepsilon^{12}=1$. On the input arm the $E(k)$ insertion contracts the second odd slot of the dotted Yukawa vertex. Passing the first slot gives $-1$ and transposing the alternating matrix gives a second $-1$. Its dotted coefficient and the variation of that same vertex on the vector branch are
$$
 i\sqrt2\,(k_{+\dot-},-k_{+\dot+})u\hat{\not k},
 \qquad -i\sqrt2\,(k_{+\dot-},-k_{+\dot+})u\hat{\not k}.
$$
They cancel before the matter line is propagated. These are precisely the field contents $\phi,\Psi,V$ in [the varied action](action.py). Induction from the scalar input therefore leaves only the ordinary scalar on its arm. Each additional merger has a determinant.

On the output arm let $p$ be the momentum before a curvature attachment and $s=p-k$ after it. Strip earlier ordinary factors. Write the marked dotted matter row as $i\sqrt2\,j_p u$, initially zero. The divergence of the current is fixed by $\det(p,j_p)=-\hat p^2$. The new dotted numerator **before** stripping $-i\det(p,k)$ is
$$
\begin{array}{c|c}
 \text{contraction}&\text{coefficient of }\sqrt2\,u\\ \hline
 \bar\psi\,V\,\psi\ \text{on the old row, physical propagator}&-\det(k,j_p)s_+\\
 E(k)\ \text{in the undotted Yukawa vertex, physical propagator}&-\hat k^2s_+\\
 s_d S_d\ \text{on }(\bar\phi,V,\Psi),\ \text{physical propagator}&0\\
 s_d S_d\ \text{on }(\bar\phi,V,Z),\ \text{mixed propagator}&-\hat s^2 k_+
\end{array}
$$
Indeed the first term uses the dotted-to-undotted gauge block, the second the component $E_-(k)=-\hat k^2u$. The last term before propagation is $i\sqrt2\,(-k_{+\dot-},k_{+\dot+})u\hat{\not s}$. The hatted block at $-s$ squares the slash. The [component test](action.py) contracts both orders of the sterile kinetic variation explicitly.

Consequently
$$
 j_s=\frac{-(\det(k,j_p)+\hat k^2)s_+-\hat s^2 k_+}{\det(p,k)},\qquad
 \det(s,j_s)=-\hat s^2.
$$
This is exactly [the gauge recurrence](../stage62/TREES.md#3-a-marked-prefix-of-the-path). The divided expressions are used on generic momenta. Restoring the factors gives polynomial identities also when a minor vanishes.

## 4. Junction

The ghost arm supplies $iL(r)/2$ or $iJ_r$ with $J_r=(0,j_r,-\hat r/2)$ and $r\cdot J_r=0$. The ghost component alone has no scalar vertex. Write $s$ for the momentum from the scalar output, $-q$ for that from the scalar input, $q=r+s$. The three alternatives at the junction are
$$
\begin{aligned}
 i(-q-s)\cdot iJ_r&=\det(j_r,s)-\hat r\cdot\hat s,\\
 -\sqrt2\det(i\sqrt2\,j_s,i r_+/2)&=\det(j_s,r),\\
 (0,-2u\hat{\not s},0,0)\,(iL(r)/2)^{\mathsf T}&=-\hat r\cdot\hat s.
\end{aligned}
$$
The last row is the complete $(\bar\phi,\lambda,\phi)$ cubic action defect. The four scalar gauge terms, the two variations of $D$ and the variation of the dotted Yukawa vertex are summed in [cubic](action.py). The order of the odd legs on the second line is the matter fermion followed by the gaugino. There is no odd input.

Their sum is
$$
 \det(j_r,s)+\det(j_s,r)-2\hat r\cdot\hat s .
$$
It agrees with [Stage 63 (3)](../stage63/JOINT.md#3-signs-and-contraction-at-the-common-vertex) for input factor one. In the ordered unbranched path let $r_0=b,\ r_{i+1}=r_i-q_i,\ r_{n+1}=-c$. At the scalar site $r=r_j,\ s=-r_{j+1}$. Each reversed scalar step has minor $-\det(r_i,q_i)$. It carries its matrix in the order of the scalar line, with no alternating gauge sign. Thus the numerator is $(-1)^{n-j}$ times [Stage 62 (4)](../stage62/TREES.md#3-a-marked-prefix-of-the-path).

## 5. Subtraction and frame

The cancellation in §2 holds on both sides of every proper subtraction. A bridgeless subgraph containing one edge of the bivalent insertion contains both. If neither is internal its momentum is fixed. If both are internal take the pole and the finite lower insertion from the internal hatted trace together. Both operations are linear on the displayed sum. The minus momentum therefore disappears before any remaining Gaussian contraction.

The marked rows of §3 either carry the hat of the marked leaf or a hatted momentum on an incident edge at the marked action vertex. The two hats in the last row of §4 lie on different arms. A piece avoiding the mark cannot close an internal trace on the marked pair. Thus the [open subtraction argument](../stage62/FORESTS.md#1-take-the-pole-on-open-indices) applies. With one free port, parallel spoke means kill an off-path determinant, including the scalar mergers of §3. For two ports the inner variance omits only minors in its interval. On the nonempty exterior side a first or last minor vanishes. A nested contraction has no second variance. The remaining full-scale integral gives $(16\pi^2)^{-n}$ times the ordered chamber measure and the determinant to power $n$. The numerical tests keep the left, right, sterile and central terms separate in [each proper interval](subtractions.py).

In the [change of frame](../stage44/FRAME.md) the two scalar normalizations cancel, and the change from differential to ghost gives $-1$. The $n$ curvatures give $(-2i)^n$. Replacing each of the first $j$ alternating tensors with a raised structure constant contributes $(-1)^j$. The suffix and junction have $\rho_A=-it_A$. Hence the complete phase is
$$
 -(-2i)^n(-i)^n(-1)^{n-j}(-1)^j(-i)^{n-j+1}
 =2^n i(-i)^{n-j}.
$$
Independently the [Paper I pairing](../papers/I_dr_axiomatic/sections/s12b_fan.tex#L525-L535) gives $(-4)^j i[(-i\sqrt2)(-2\sqrt2)]^{n-j}$. Passing from $(32\pi^2)^{-n}$ to $(16\pi^2)^{-n}$ and applying $2n$ Fourier derivatives multiplies this by $(-1)^n/2^n$, with the same answer.
