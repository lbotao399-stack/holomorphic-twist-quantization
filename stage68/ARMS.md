# From the sterile action to the arm current

[Coefficient](README.md) · [Source arrays](arms.py) · [Excess ghost test](exceptional.py) · [Subtractions](FORESTS.md)

## 1. Matter ends

Use [Stage 25](../stage25/model.py) with weight $e^{S/\hbar}$. Open the insertion as in [Stage 62 §1](../stage62/TREES.md#1-open-the-root). Count explicit loop orders as well as independent graph cycles. Touching $n+1$ inputs at order $n$ leaves a tree, one line per input, after separation of products at the root. A connection on a jet or nonlinear ordinary curvature would leave a $V_+$ spectator. This field has zero projection on the scalar and ghost outputs. Antifield spectators vanish as well.

The exception to check is the two-line defect $-\Gamma^m[\hat V_m,\lambda_+]$ at a curvature. If both lines are used it splits the opened graph into two components. The component without the potential has only two-ended matter vertices. All matter ends in this calculation have the same orientation, an incoming $\psi$ or an outgoing $\bar\phi$. Such a component cannot pair any of them. With only curvature spokes its vector current has no hat component. With one ghost output the spinor has zero first component, and the pure ghost cannot attach. Two unmarked ghost currents give zero at their first meeting, as checked below. The direct projections of $\hat V$ and $\lambda_+$ vanish. This removes the nonlinear defect.

The single potential has $K$ matter ends. Every other ordinary matter vertex has two. Exactly $h+1+K-1-h=K$ exposed ends have the orientation opposite to the potential. Each reaches it on a separate matter line. A $D$ line joining matter vertices would close a cycle. A scalar seagull contracts two minus polarizations or one minus polarization with a marked vector with zero plus component. A four-vector vertex vanishes by [Stage 62 §2](../stage62/TREES.md#2-currents). At a quartic gauge or matter variation every other current is unmarked. Its vector inputs are barred, so the ordinary covariant variation cancels. For two barred matter propagator ends the [two quadratic variations](../stage64/SCALAR.md#2-quadratic-defect-on-a-matter-propagator) sum to zero before integration. Retain the auxiliary case in §3.

For the barred potential let $Y$ denote the symmetric tensor obtained by differentiating its monomials at the specified slots. Invariance means that acting by one generator in turn on every index of $Y$ gives zero in sum. The gauge variation and the two connection terms of the rigid variation cancel by this identity. The remaining variation differentiates $\partial^I\bar W\,\bar\psi_{I\dot a}$ as a whole in a barred direction. In the cubic test the two assignments of the scalar pair in the auxiliary vertex and both varied fermion positions give the same spin matrix on the three incoming momenta, whose sum is zero. For any degree, choosing the differentiated scalar in $\partial^I\bar W$ gives $\partial^J\partial^I\bar W$ by the ordinary product rule. The [sterile variation of $\bar F$](../stage26/chiral/cmodel.py#L145-L155) contains only the barred derivative of the fermion. Its undifferentiated gaugino term acts by the gauge generator on all scalar slots of $\bar W$ and vanishes by the same invariance.

## 2. From a tip to the potential

Write $\det(p,k)=p_{+\dot+}k_{+\dot-}-p_{+\dot-}k_{+\dot+}$, $p_+$ for the two plus components, and $\hat p$ for the extra-dimensional part. The normalized hat spinor $u$ obeys $uu^{\mathsf T}=1$, $u\Gamma^m u^{\mathsf T}=0$ and $u\Gamma^m\Gamma^l u^{\mathsf T}=-\hat g^{ml}$. Write $\hat{\not p}=\hat p_m\Gamma^m$. Use spinor order $+,-,\dot+,\dot-$.

At a site let $p$ enter from the tip and $-k$ from the operator, $s=p-k$ leave towards the potential and $d=\det(p,k)$. Strip $-i d$ per earlier site. For a curvature spoke the ordinary current is $P(k)=(0,-k_+,0)$ in vector order $V_+,V_-,\hat V$. For a ghost tip the unmarked components are $1,iL(p)/2$ and the marked vector is $iJ_p$ with
$$
 L(p)=(0,-i u\hat{\not p},p_{+\dot+}u,p_{+\dot-}u),\qquad
 J_p=(0,j_p,-\hat p/2).
$$
For a scalar tip the unmarked current is $1$ and the marked dotted pair is $i\sqrt2\,j_p u$. The two [gauge histories](../stage62/TREES.md#2-currents) and the [four matter rows](../stage64/SCALAR.md#3-scalar-and-spinor-propagation) give the same transport
$$
 j_{\rm tip}=0,\qquad
 d j_s=-(\det(k,j_p)+\hat k^2)s_+-\hat s^2 k_+,\qquad
 \det(s,j_s)=-\hat s^2 . \tag{1}
$$
The tip is physical. The two equalities used below are polynomial after multiplying back the stripped weights.

For the conversion of a ghost arm by a fermion input the two incoming rows on the physical and sterile numerators are
$$
 X=(0,0,-k_{+\dot+}u,-k_{+\dot-}u),\qquad
 Z=(0,i u\hat{\not k},0,0).
$$
The dotted Yukawa block $Y_2=-\sqrt2\varepsilon$ gives $X Y_2(iL(p)/2)^{\mathsf T}=-i d/\sqrt2$. For the marked row order the outgoing ghost before the open spinor. Use $C_d\bar\gamma$ for the physical gauge matrix and the [ordered kinetic variations](../stage66/JUNCTION.md#3-the-central-contractions) with momenta $-k,p,-s$. The last numerator has argument $-s$. The three rows in the dotted pair before moving the odd mark are
$$
\begin{array}{c|c}
\text{contraction}&\text{dotted pair}\\ \hline
 X C_d\bar\gamma(iJ_p)\ \text{then physical numerator}&
       \det(k,j_p)s_+ u\\
 Z\ \text{then gauge variation and physical numerator}&
       \hat k^2 s_+ u\\
 X\ \text{then gauge variation and sterile numerator}&
       \hat s^2 k_+ u .
\end{array}
$$
The first uses the dotted-to-undotted block. In each of the other two, the two differentiated physical slots sum to minus the sterile momentum. The two half-vertices add after transposition of the hat slash. The two slash squares give $u\hat{\not k}\hat{\not k}u^{\mathsf T}=-\hat k^2$ and $u\hat{\not s}\hat{\not s}u^{\mathsf T}=-\hat s^2$. The physical three-spinor variation cancels by the two opposite rows of [Stage 66](../stage66/spinor.py). The [raw contraction](arms.py) tests all sixteen output entries before dropping zero blocks.

Order the distinguished fermion first and the other fermions $1,\ldots,h$ in arm order. A mark at conversion $i$ crosses $i$ odd inputs. In moving the ghosts before the pair it crosses the distinguished spinor with $h$ ghosts and the newly emitted spinor with the last $h-i$. The product $(-1)^{i+h+h-i}$ is $1$. The order of the two slots is then distinguished spinor, emitted spinor. A mark on a scalar arm has the opposite order, emitted spinor, distinguished spinor, because its odd insertion precedes the input. Exchanging the odd lines supplies the relative minus. Thus the effective row from the table is $d j_s u$, precisely $(-i d/\sqrt2)i\sqrt2\,j_s u$. Every subsequent step is a scalar step. Equivalently one may keep the occurrence of this conversion at the end of the ghost transport and put it first in the reversed matter transport. The two one-loop placements check the sign separately before any momentum integration.

## 3. Central pair

A fermion input with no attached ghost propagates to the centre as $X,Z$. A curvature merger multiplies it by $i\det(p,k)$. A new operator mark gives $X Y_2 E(k)^{\mathsf T}=0$ with $E(k)=i\hat{\not k}L(k)$, and the varied $\phi,\Psi,V$ vertex is zero on the same incoming row. This is the [input calculation](../stage66/JUNCTION.md#2-currents-before-the-common-vertex). There is at least one such ghost-free fermion arm because there are $h+1$ fermions and $h$ ghost tips.

Suppose first there is exactly one. Each other fermion arm then has one ghost. Each scalar arm has none. Let $q_0$ be the incoming distinguished spoke current, $s_i$ the rail current at the last site before the centre of arm $i$. The term $\bar F_I\partial^I\bar W$ receives the quadratic breaking with $F,Z$ row $(0,\sqrt2 u\hat{\not q}_0,0,0)$. Pair it with $Z$ at $q_0$. The reversed Wick sign and the auxiliary propagator $-1$ cancel. The result is $i\sqrt2\,\hat q_0^2$. Both possible cubic variations with $F$ vanish by [the auxiliary test](../stage66/spinor.py).

On the fermion pair the differentiated potential gives the dotted block $-\varepsilon$. In the scalar-mark convention, the reverse Wick pairing and the antisymmetry give
$$
 (0,0,-q_{0,+}u)(-\varepsilon)_{\rm dotted}
 (0,0,i\sqrt2\,j_{s_i}u)^{\mathsf T}=i\sqrt2\det(q_0,j_{s_i}).
$$
The factor $1/2$ of the two identical fermions is gone after the two assignments. Apart from colour and the potential tensor the full unmerged result is
$$
 \frac{i\sqrt2}{2^{h/2}}
 \prod_{\substack{i,j\\\mathrm{arm\ sites}}}(-i d_{ij})
 \left(\hat q_0^2+\sum_{\substack{i\\\mathrm{arms}}}\det(q_0,j_{s_i})\right). \tag{2}
$$

## 4. Remaining ways of assigning the ghosts

At most two ghost-free fermion arms can reach the centre. They require dotted fermion slots there, except for the single auxiliary mark already used in §3. With two such arms, the centre uses both dotted slots and contains $-\det(q_1,q_2)$ on their momenta. If either arm has an additional spoke its first merger already gives a determinant. Otherwise $q_1,q_2$ are parallel spokes of the same vertex. It remains to check that a minus momentum elsewhere cannot pair with either plus momentum.

One ghost remains after assigning at least one to every other fermion arm. The arm with this extra ghost must carry the mark, since it must end at a scalar slot.

1. For a scalar output with a ghost, the first meeting of the ghost with the scalar uses [the three scalar junction terms](../stage64/SCALAR.md#4-junction). At incoming ghost and scalar momenta $r,s$ they give $\det(j_r,s)+\det(j_s,r)-2\hat r\cdot\hat s$. The outgoing scalar is off shell here. Without a mark that meeting gives the dotted pair $(r+s)_+ u\hat{\not r}/\sqrt2$ from $(iL(r)/2)Y_1$ followed by the physical numerator. Here $Y_1$ is the undotted Yukawa matrix. It transports by $-i d$. A later $E(k)Y_2$ cancels the action variation on $\phi,\Psi,V$ as an open row. It cannot produce an extra minus momentum.
2. For a fermion input with two ghosts meeting it successively, use §2 at the first meeting and case 1 at the second. If two ghost branches meet first, the unmarked vector between $L(r)$ and $L(s)$ is zero on all components. The first spinor component is zero, a dotted-dotted hat coupling gives $u\Gamma^m u^{\mathsf T}=0$, and the second undotted component paired with a dotted one gives the same zero. Neither branch supplies an antighost. For a mark in this gauge subtree test its open end with the row $X Y_2$ and the intervening gaugino numerator. This is the [merged calculation](../stage67/README.md#3-merged-inputs-and-proper-poles) with the outgoing scalar momentum left free. The second spinor component cancels in the two [three-gaugino contractions](../stage63/JOINT.md#3-signs-and-contraction-at-the-common-vertex). The remaining terms have one hat pair and plus components only.

All other mergers of curvature branches have the [common determinant](../stage62/TREES.md#2-currents). Thus in every case with an extra merger or two distinguished arms a parallel determinant remains under the [linear forest operations](FORESTS.md).
