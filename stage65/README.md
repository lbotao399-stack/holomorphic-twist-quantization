# Stage 65. Matter outputs of the ordinary curvature graphs

[Seed and transport](../stage64/SCALAR.md) · [Proper residues](../stage62/FORESTS.md) · [Physical map](../stage43/OPERATORS.md) · [Endpoint calculation](endpoint.py)

Take the sterile BMHV action, Lorenz–Feynman gauge and open-index subtractions of [Stage 64](../stage64/README.md). At loop number $n\ge1$ select the $g^{n+1}$ term with $n+1$ completed curvature inputs and two matter outputs, without potential vertices. The same symbol also has the [gauge outputs](../stage62/README.md).

For the ordered curvatures $\widetilde f_{A_0},\ldots,\widetilde f_{A_n}$ of [Paper I](../papers/I_dr_axiomatic/sections/s09_general.tex#L64-L71), read from the scalar to the fermion, let $P$ be the polynomial of the input plus derivatives. Take plus momenta $b,c$ on $\bar\phi,\widetilde\psi_+$ respectively. With $q_i=\alpha_i b+\beta_i c$ and $R_n$ the two positive unit simplices restricted to decreasing $\alpha_i/\beta_i$, the contribution to $s_n$ is
$$
\begin{aligned}
 &\frac{-2\sqrt2(2i)^n g^{n+1}}{(16\pi^2)^n}
 (t_{A_0}\cdots t_{A_n})^I{}_J
 (b_{+\dot a}c_+{}^{\dot a})^n\\
 &\qquad{}\times
 \int_{R_n}d^n\alpha\,d^n\beta\
 P(iq_0,\ldots,iq_n)\,
 \bar\phi_I(b)\widetilde\psi_+{}^J(c).
\end{aligned}
$$
Here $[t_A,t_B]=iC^E{}_{AB}t_E$ on the chiral representation. Eliminate the last coordinate of each simplex. Sum all permutations of tagged inputs, including their derivatives. For example, with three ordered curvatures, no derivatives and the common $g^3/(16\pi^2)^2$ stripped, the coefficient of the squared momentum determinant is $\sqrt2(t_{A_0}t_{A_1}t_{A_2})^I{}_J/3$.

## 1. The two ends of the path

Use the [Stage 25 weight](../stage25/model.py) $e^{S/\hbar}$ and $\rho_A=-it_A$. Open the root by [Stage 62 §1](../stage62/TREES.md#1-open-the-root). Matter number fixes a single line between the external matter fields. Every attached tree consists of curvatures. Two hatted-free minus vectors have zero scalar product, so no scalar seagull survives. The three-odd-leg variation needs three odd ends, whereas there is just one. For an internal matter propagator the bivalent variations on the physical and sterile ends cancel by [Stage 64 §2](../stage64/SCALAR.md#2-quadratic-defect-on-a-matter-propagator). The remaining bulk insertions are the cubic variations on the path. A variation of a quartic with one spinor has no hat vector available, and its purely physical sum vanishes by gauge covariance. A $D$ line between matter vertices would close a cycle.

Let $r$ enter from the scalar side. For a branch with spoke momentum $k$ put $s=r-k$. A common factor for a merger of momenta $p,k$ is $i\det(p,k)$ in the ordered gauge tensor, where $\det(p,k)=p_{+\dot+}k_{+\dot-}-p_{+\dot-}k_{+\dot+}$. Strip those factors. Further strip $-i\det(r,k)$ for each preceding path site. Before the last vertex the ordinary scalar coefficient is $1$. The incoming dotted matter coefficient with one earlier insertion is $i\sqrt2\,j_r$ on the normalized spinor test. From [the four rows of the matter transport](../stage64/SCALAR.md#3-scalar-and-spinor-propagation),
$$
 j_b=0,\qquad
 \det(r,j_r)=-\hat r^2,\qquad
 \det(r,k)j_s=-(\det(k,j_r)+\hat k^2)s_+-\hat s^2 k_+ .
$$
The hat denotes the extra-dimensional projection. The last term comes from the mixed sterile propagator. The displayed divided currents are used on generic momenta only.

At the last vertex $s=-c$. In the spinor order $+,-,\dot+,\dot-$ put $e_+=(1,0,0,0)^{\mathsf T}$ with the same external hat test. Write $P(k)=(0,-k_+,0)$ for the vector polarization there, $E(k)$ for the propagated curvature cut, and $Y_1$ for the Yukawa matrix with undotted block $-\sqrt2\,\varepsilon$, $\varepsilon^{12}=1$. The letter $P$ with the single argument $k$ here is the polarization of Stage 62. The [barred gauge matrix](../stage26/chiral/cmodel.py#L84-L94) is the dotted-to-undotted block of $C_d\gamma(V)$. Multiplication gives
$$
\begin{aligned}
 (0,0,i\sqrt2\,j_r) C_d\gamma(P(k))e_+&=-\sqrt2\det(k,j_r),\\
 E(k)Y_1 e_+&=-\sqrt2\hat k^2,\qquad
 (s_dS_d)_{\bar\phi V\Psi}(P(k))e_+=0 .
\end{aligned}
$$
There is no sterile external spinor. Thus the answer is $\sqrt2$ times $-\det(k,j_r)-\hat k^2$, precisely [the curvature-dual endpoint](../stage62/TREES.md#3-a-marked-prefix-of-the-path). In particular this equality includes earlier sterile contributions.

## 2. The auxiliary dual and the change of frame

The right-antifield action of [Stages 23–25](../stage23/manuscript_cubic.py#L166-L193) gives $s_{25}\bar F_{25}^{\ddagger I}=-F_{25}^I$ on the free fields and $s_{25}\psi_{+,25}^I=i\sqrt2 F_{25}^I$. The completed input in this action is $\psi_{+,25}^I+i\sqrt2\bar F_{25}^{\ddagger I}$. The [two nonlinear rigid rows of the auxiliary variation](../stage26/chiral/cmodel.py#L145-L155) give exactly
$$
 \begin{aligned}
 -\Xi_{\bar F}^{\mathsf T} C_d\bar\gamma(V)\big|_{\rm dotted}
 &= i\sqrt2\,\big(C_d\bar\gamma(V)e_+\big)^{\mathsf T}\big|_{\rm dotted},\\
 (0,2i,0,0)^{\mathsf T}&=i\sqrt2\,Y_1e_+ .
 \end{aligned}
$$
Here $\Xi_{\bar F}$ is the fixed spinor in the derivative term of $s_{25}\bar F$. The first equality uses the symmetric barred vertex. Both equalities have the dual on the right. They hold before any polarization is imposed. The free linear row has a bridge. The gauge row would require an auxiliary $F$ end on the matter line. Without a potential the only possibility is the quadratic defect at this end. Its single odd edge would then have to rejoin the ghost edge at the same dual vertex, producing a cycle in the opened tree. The fixed-charge closure term vanishes since the variation of $\bar F$ involves only $\nabla_{-\dot a}$, the barred matter variation and $\lambda_-$, all with the four-dimensional closure relations of [Stage 44](../stage44/FORESTS.md#1-untwisted-action-and-cut-vertices).

In the [Stage 44 frame](../stage44/FRAME.md) take $a=(1-i)/\sqrt2$ and $s_{\rm I}=a^{-1}s_{25}$ on the substituted fields. Keeping both scalars fixed, the variations of $\phi,\psi_+$ and the auxiliary pairing give
$$
 \psi_{\rm I}=a^{-1}\psi_{25},\quad F_{\rm I}=a^{-2}F_{25},
 \quad \bar F_{\rm I}=a^2\bar F_{25},\quad
 \bar F_{\rm I}^{\ddagger}=-a^{-1}\bar F_{25}^{\ddagger}.
$$
The dual sign comes from the change in action sign. Consequently $\widetilde\psi_{+,{\rm I}}=a^{-1}(\psi_{+,25}+i\sqrt2\bar F_{25}^{\ddagger})$. The spinor and differential factors cancel. With each curvature supplying $-2i$, the phase is
$$
 \sqrt2(-i)^n(-2i)^{n+1}(-i)^{n+1}
 =-2\sqrt2(2i)^n .
$$
Independently, the [ordered pairing](../papers/I_dr_axiomatic/sections/s12b_fan.tex#L525-L537) from $\widetilde\psi_+$ to $\bar\phi$ is $i\sqrt2$. Each additional matter vertex contributes $-2\sqrt2$ and each derivative pair contributes $-1/2$ on conversion to Fourier variables and the displayed denominator. This gives the same phase.

## 3. Residues and comparison

After restoring the ordinary and merger factors, the tridiagonal polynomial of [Stage 62 (4)](../stage62/TREES.md#3-a-marked-prefix-of-the-path) is multiplied by $\sqrt2$. For a proper cut, a hat pair either contains a marked leaf or the hatted momentum on the sterile line incident to the variation. A piece avoiding the variation keeps that momentum fixed. Retain open poles and the finite lower insertion for an internal trace. With these two linear operations the preceding polynomial identity applies also to the first inner covariance. A merged pair gives parallel plus means. In a proper path interval the internal covariance leaves the first or last exterior minor. Its two mean momenta are collinear. There is only one pair to contract, so no further covariance can remove the surviving minor. This gives the same [nested subtraction and scale integral](../stage62/FORESTS.md) with either endpoint.

At one loop let $q_0=y_C b+y_W(b+c)$ on the chamber with $y_C,y_W>0$, $y_C+y_W<1$. In units of $g^2/(16\pi^2)$, with the common $\rho_{A_0}\rho_{A_1}$ and momentum determinant removed, the earlier operator, sterile and last operator entries are
$$
 -i\sqrt2(1-y_C-y_W),\quad -i\sqrt2\,y_C,\quad -i\sqrt2\,y_W .
$$
In the opposite chamber use the reversed matrix product. The additional tensor in the archived table is $C^E{}_{AB}\rho_E=\rho_A\rho_B-\rho_B\rho_A$. Resolving this tensor gives the two operator and action sums separately.

Run `python3 stage65/check.py` at the root with NumPy and SymPy. The [endpoint replay](endpoint.log) uses symbolic momenta through three loops, labelled trees through four loops, and fixed-order trees at five. The [residue replay](residue.log) uses 196 interval polarizations through six loops and 20 parallel mergers. The [one-loop comparison](compare.log) tests both ordered words, both output assignments and both chambers of [the raw table](../stage52/densities.json).
