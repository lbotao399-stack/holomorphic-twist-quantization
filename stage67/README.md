# Stage 67. A scalar, a fermion and arbitrarily many curvatures

[Chiral spinors](../stage66/JUNCTION.md) · [Odd gauge current](../stage63/JOINT.md) · [Graphs](join.py) · [Physical BRST transfer](../stage43/OPERATORS.md)

## 1. Ordered coefficient

In the same [ordinary sterile BMHV prescription](../stage66/README.md) take the $(n+1)\to2$ term of $s_n$ of gauge degree $n+1$ without superpotential vertices. Place $\widetilde\psi_+{}^I$ at site $j$, $\bar\phi_J$ at site $k$, $0\le j<k\le n$. All other inputs are $\widetilde f_{A_i}$. Orient the path from the ghost $\mathfrak c^C(b)$ on the side of the fermion to the ghost $\mathfrak c^D(c)$ on the side of the scalar. Each tagged order then occurs once.

In [Paper I variables](../papers/I_dr_axiomatic/sections/s09_general.tex#L61-L70) use the generators $[t_A,t_B]=i C^U{}_{AB}t_U$. Start the two adjoint transports at $U_0=C$ and $V_{n+1}=D$. For the polynomial $P$ of the ordered input plus derivatives, put $q_i=\alpha_i b+\beta_i c$. The contribution is
$$
\begin{aligned}
 &\frac{g^{n+1}}{(16\pi^2)^n}
 \left(-\frac12\right)^n(-4)^j\,i\sqrt2\,(-4i)^{k-j-1}4^{n-k}\\
 &\quad{}\times C^{U_1}{}_{A_0 C}\cdots C^{U_j}{}_{A_{j-1}U_{j-1}}
 C^{V_n}{}_{A_n D}\cdots C^{V_{k+1}}{}_{A_{k+1}V_{k+2}}
 (t_{U_j}t_{A_{j+1}}\cdots t_{A_{k-1}}t_{V_{k+1}})^I{}_J\\
 &\quad{}\times (b_{+\dot a}c_+{}^{\dot a})^n
 \int_{R_n}d^n\alpha\,d^n\beta\
 P(iq_0,\ldots,iq_n)\,\mathfrak c^C(b)\mathfrak c^D(c).
\end{aligned}
$$
Empty transports have no structure constants. For adjacent $j,k$ only two matrices remain. Integrate on the two unit simplices with decreasing $\alpha_i/\beta_i$, deleting the last coordinate in each. Sum the tagged orders satisfying $j<k$. In a polarized output interchange the two ghosts with a minus sign.

For $n=1$, $P=1$ the coefficient before the momentum determinant and $g^2/(16\pi^2)$ is $-i(t_Ct_D)^I{}_J/(2\sqrt2)$. Contraction with the matter identity gives the Konishi trace. On two linear physical representatives each derivative of a ghost becomes $-2\bar\lambda_{\dot a}$ in Paper I. For the word $\bar\phi_I\widetilde\psi_+{}^I$ this gives
$$
 \frac{i\sqrt2\,g^2}{16\pi^2}
 \operatorname{tr}_{\mathcal R}(t_Ct_D)
 \bar\lambda_{\dot a}{}^C\bar\lambda^{\dot a D} .
$$
The conversion uses two Fourier derivatives and the volume $1/2$. The general operator inclusion includes its own [higher terms](../stage43/OPERATORS.md#3-which-composite-represents-a-holomorphic-word).

## 2. Distinct attachments

Open the operator as in [Stage 62 §1](../stage62/TREES.md#1-open-the-root). In the absence of a potential the matter line joins the two matter inputs. Each matter vertex has two matter ports. A $D$ line cannot connect two of these vertices without a cycle. The two matter inputs either meet in a branch or reach separate sites on the path between the ghost outputs. At separate sites use [the fermion junction](../stage66/JUNCTION.md#3-the-central-contractions) at $j$. The only change is the right column supplied by the other ghost arm at $k$.

Use Stage 25 quantities until §4. Let $p$ arrive from the second ghost arm, $q$ from the scalar spoke with incoming momentum $-q$, $s=p-q$ leave toward the fermion junction. Write $d=\det(p,q)$ for $p_{+\dot+}q_{+\dot-}-p_{+\dot-}q_{+\dot+}$ in this calculation. The ghost arm supplies $iL(p)/2$ and $iJ_p$ as in [Stage 66 §2](../stage66/JUNCTION.md#2-currents), with $J_p=(0,j_p,-\hat p/2)$ and $\det(p,j_p)=-\hat p^2$. Strip its preceding ordinary weights. The dotted Yukawa block $Y_2=-\sqrt2\varepsilon$ gives the column
$$
 Y_2(iL(p)/2)^{\mathsf T}
 =\frac{i}{\sqrt2}(-p_{+\dot-},p_{+\dot+})^{\mathsf T}\otimes u^{\mathsf T}
$$
in the dotted slots, where $u$ is the normalized hat spinor. Multiplication by the physical numerator at $s$ gives first component $i d\,u^{\mathsf T}/\sqrt2$ and zero dotted part. The second undotted component drops out as in Stage 66. Multiplication by the sterile numerator at $s$ gives the dotted pair $p_+\hat{\not s}u^{\mathsf T}/\sqrt2$. Here $\hat{\not s}$ is the hat Clifford contraction. Thus the ordinary weight is $i d/\sqrt2$, with sterile parameter $z_s=p_+/d$.

For one earlier mark the scalar gauge vertex is $i(s-q)\cdot iJ_p$. For a mark at this vertex use the [variation on $\bar\phi,\lambda,\phi$](../stage64/SCALAR.md#4-junction) with scalar momentum $-s$. Their sum is
$$
 \begin{aligned}
 i(s-q)\cdot iJ_p+\hat p\cdot\hat s
 &=\det(j_p,q)-\hat p\cdot\hat q+\hat p\cdot\hat s\\
 &=-\det(q,j_p)+\hat p^2-2\hat p\cdot\hat q .
 \end{aligned}
$$
With the scalar column $-i\sqrt2 A_s$ after stripping $i d/\sqrt2$, this yields
$$
 d A_s=-\det(q,j_p)-\hat q^2+\hat s^2,\qquad
 d(A_s s_+-\hat s^2 z_s)
 =-(\det(q,j_p)+\hat q^2)s_+-\hat s^2 q_+ .
$$
The term $\hat s^2$ compensates the use of $p_+$ in the sterile column. Subsequent matter transports and the central spinor calculation therefore give minus the [curvature polynomial](../stage62/TREES.md#3-a-marked-prefix-of-the-path) with relative factor $1/\sqrt2$ and the reversed-gauge-arm sign. This derivation keeps the two orientations of the mixed kinetic variation.

## 3. Merged inputs and proper poles

At a merger with only input ends, the scalar arm has just its scalar current by [Stage 64 §3](../stage64/SCALAR.md#3-scalar-and-spinor-propagation). The fermion arm has just the two ordinary rows of [Stage 66 §2](../stage66/JUNCTION.md#2-currents). Let their momenta be $q,p$ respectively. At the merger the physical incoming row $X=(0,0,-p_{+\dot+}u,-p_{+\dot-}u)$ gives
$$
 \begin{aligned}
 X Y_2&=(0,0,-\sqrt2 p_{+\dot-}u,\sqrt2 p_{+\dot+}u),\\
 \big(XY_2\operatorname{prop}(p+q)\big)_+&=-\sqrt2\det(p,q)u,\qquad
 XY_2(iu,0,0,0)^{\mathsf T}=0 .
 \end{aligned}
$$
Here $\operatorname{prop}$ is the full gaugino numerator. The physical variation on $\phi,\Psi,V$ vanishes on $X$ for every vector component. Its hatted matrix gives $u\Gamma^m u^{\mathsf T}=0$. There is no sterile vertex with this scalar orientation. With no antighost component, the [three-arm formula](../stage63/JOINT.md#3-signs-and-contraction-at-the-common-vertex) reads the plus component times $-i/2$, giving $i\det(p,q)/\sqrt2$. Every extra merger gives another determinant. A later mark on the merged arm has zero plus vector component as in that proof. The untested second spinor component cancels against itself at the three-gaugino variation.

Hence every merger has a determinant after the cut sum. The two parallel spoke means annihilate it. For the proper subtractions retain the poles on open indices and the finite lower insertion from an internal hat trace. For separate attachments the additional cubic variation in §2 uses momenta incident to the mark. For merged attachments the two hats in a possible central three-gaugino term are on distinct arms. An unmarked piece has no internal trace on this pair. The open residue therefore acts linearly on the preceding sums, including the reduction of the spinor component. With only one covariance, the [proper interval and nested merger argument](../stage62/FORESTS.md#2-proper-subgraphs) leaves only the integral over the full path.

## 4. Phase and finite tests

The ordinary spans on the right outside the matter sites have reversed minor signs when both adjoint products are written inward. The [frame change](../stage65/README.md#2-the-auxiliary-dual-and-the-change-of-frame) cancels the two powers of the spinor phase with the ghost pair. The two computations of the remaining factor are
$$
 -\frac{(-2i)^{n-1}(-i)^n(-1)^{n-k}(-1)^{j+n-k}(-i)^{k-j+1}}{\sqrt2}
 =\left(-\frac12\right)^n(-4)^j i\sqrt2(-4i)^{k-j-1}4^{n-k}.
$$
The right side follows from the [ordered Hessians](../papers/I_dr_axiomatic/sections/s12b_fan.tex#L525-L537). At one loop the two sterile terms alone give the full answer. At two loops the operator cut is nonzero at each of the three pairs of positions. The rigid breaking is nonzero at two.

Run `python3 stage67/check.py` from the root with NumPy and SymPy.

| Calculation | Output |
|---|---|
| [Two input orders and commutator reduction](one.py) | [Six one-loop entries and 1,540 phase comparisons](one.log) |
| [Separated and merged matter paths](join.py) | [Symbolic momenta through three loops, all labelled trees through three loops and fixed order through five](join.log) |
| [All polarizations of the inner hat pair](intervals.py) | [1,135 variance cases and 153 parallel insertions](intervals.log) |
