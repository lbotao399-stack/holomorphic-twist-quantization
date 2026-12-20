# Untwisted Chern–Simons matter to the holomorphic–topological fields

[Ward identities](WARD.md) · [BMHV](BMHV.md) · [Matching](MATCHING.md) · [Checks](components.py)

## 1. Physical input

Work in three dimensions, first locally about the trivial connection. Use the off-shell $\mathcal N=2$ Chern–Simons action of [Aharony, Bergman, Jafferis and Maldacena (ABJM), (2.1)–(2.5)](https://arxiv.org/pdf/0806.1218#page=4), ordinary chiral kinetic terms, and a gauge-invariant quartic superpotential $W$. Use [Costello, Dimofte and Gaiotto (CDG), (3.4)–(3.14)](https://arxiv.org/pdf/2005.00083#page=25) for the complex spin components of the physical multiplets. We select their $\bar Q_+$, of $R$ charge one and spin $J_0=1/2$. Its anticommutators with the two opposite supercharges span the $t,\bar z$ translations. The surviving complex translation is $\partial=\partial_z$. This is the holomorphic–topological twist in three dimensions.

For ABJM the two gauge groups are $U(N)$, the trace is fundamental, the levels are $k,-k$ with $k\ne0$. Two matrices $A_1,A_2$ map the second fundamental space to the first and $B_1,B_2$ map the first to the second. These four fields have $R=1/2$. With the two auxiliary adjoint chirals of ABJM (2.4), stationarity gives
$$
 \varphi_{(1)}=\frac{4\pi}{k}(A_1B_1+A_2B_2),\qquad
 \varphi_{(2)}=-\frac{4\pi}{k}(B_1A_1+B_2A_2).
$$
The two quadratic completions leave
$$
 W=\frac{2\pi}{k}\operatorname{Tr}\big((A_1B_1+A_2B_2)^2-(B_1A_1+B_2A_2)^2\big)
 =\frac{4\pi}{k}\operatorname{Tr}(A_1B_1A_2B_2-A_1B_2A_2B_1).
$$
Thus for instance the trace-dual derivative in $A_1$ is $4\pi(B_1A_2B_2-B_2A_2B_1)/k$. All four derivatives are obtained by cutting the indicated occurrence in the cyclic word. The Gaussian for the auxiliary fields has constant determinant.

Use the Hermitian connection of $D_\mu=\partial_\mu-iA_\mu$ and write $c$ for its physical gauge ghost. The infinitesimal transformation on a fundamental column is $ic$ with $\delta A_\mu=D_\mu c$. Write $Q$ for the **left** odd differential including this gauge variation. Then $Qc=ic^2$ by $Q^2\phi=0$ on the scalar column $\phi$. In the [graph convention](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/161510fc9cf27b8c80154e87cbb3b6e01074f167/explore/physics/3dN2-supercharge/REPORT.md#0-letters-interaction-q_0) the Lie algebra acts by $t_A=-iT_A$ where $T_A$ is Hermitian. With $[t_A,t_B]=f_{AB}{}^C t_C$ and $\rho_A$ the action of $t_A$ on the chiral representation, the bottom ghost is therefore $\mathbf c^A=-c^A$. In particular $\mathbf c^A\rho_A=ic^AT_A$ on a fundamental. The connection, ghost, and moment map signs below belong to this single left convention.

## 2. A local coordinate change

Temporarily suppress the homogeneous gauge terms on covariant fields. With $\mathcal A_t=A_t-i\sigma$ and $\mathcal D_t=\partial_t-i\mathcal A_t$, CDG gives
$$
\begin{aligned}
 &\bar Q_+ A_{\bar z}=\bar Q_+\mathcal A_t=0,\quad
 \bar Q_+\sigma=-i\lambda_+/2,\quad
 \bar Q_+ A_z=\lambda_-/2,\quad
 \bar Q_+\bar\lambda_+=2i\mathcal F_{\bar zt},\\
 &\bar Q_+\bar\lambda_-=-i(2F_{z\bar z}-iD_t\sigma-D),\qquad
 \mathcal F_{\bar zt}=i[D_{\bar z},\mathcal D_t],\\
 &\bar Q_+\phi=0,\quad \bar Q_+\bar\phi=-i\bar\psi_+,\quad
 \bar Q_+\psi_+=-2D_{\bar z}\phi,\quad
 \bar Q_+\psi_-=\mathcal D_t\phi .
\end{aligned}
$$
Here $D$ without a subscript is the vector auxiliary. Keep the chiral top $F$ and its opposite auxiliary. Before its equation of motion, $\bar Q_+\bar\psi_-$ is an invertible multiple of the opposite auxiliary. After that equation it is $-i\,\partial W/\partial\phi$ as in (3.12). The top component is the coefficient $\psi^*_{t\bar z}$ of CDG (3.35)–(3.36), fixed by the term $-F^i\partial_i W$ in that component expansion.

Restore the gauge terms. Replace the following slots by the actual variations of the entries on the left.

| $u$ | slot solved from $v=Qu$ | reason |
|---|---|---|
| $\sigma$ | $\lambda_+$ | coefficient $-i/2$ |
| $A_z$ | $\lambda_-$ | $QA_z=\lambda_-/2+D_zc$ |
| $\bar\lambda_-$ | $D$ | coefficient $i$ |
| $\bar\phi$ | $\bar\psi_+$ | coefficient $-i$ |
| $\bar\psi_-$ | opposite auxiliary | algebraic chiral auxiliary equation |
| antighost | multiplier | nonminimal pair |

All pivots are constant. Invert the first two and then the third. The variation of each second entry is zero off shell at this one supercharge. Equivalently the variations of the two auxiliaries are determined by $Qv=0$. The term $D_z c$ has the **opposite** class to $\lambda_-/2$ in the Abelian complex by CDG (3.20). The following sentence there has a sign conflict. In the non-Abelian case only the sum is automatically closed.

Let $d'=dt\,\partial_t+d\bar z\,\partial_{\bar z}$ with the two odd form variables on the left. On superfields $Q$ anticommutes with them. The retained odd gauge field and even chiral field are
$$
\begin{aligned}
 \mathbf c^A_{\rm super}&=-c^A-dt\,\mathcal A_t^A-d\bar z\,A_{\bar z}^A
                   +dt\,d\bar z\,i\bar\lambda_+^A/2,\\
 \boldsymbol\phi^i_{\rm super}&=\phi^i+dt\,\psi_-^i-d\bar z\,\psi_+^i/2
                   +dt\,d\bar z\,F^i .
\end{aligned}
$$
Below the bold letters stand for the superfields inside densities and for their bottom components on words. The chiral one-form is $-\psi_-dt+\psi_+d\bar z/2$ with the coefficients on the left. Direct expansion gives
$$
 Q\mathbf c^A=-d'\mathbf c^A+\tfrac12 f_{BC}{}^A\mathbf c^B\mathbf c^C,\qquad
 Q\boldsymbol\phi^i=-d'\boldsymbol\phi^i+\mathbf c^A\rho_A{}^i{}_j\boldsymbol\phi^j .
$$
For the top gauge entry, the part independent of the ordinary ghost is $\mathcal F_{t\bar z}$. For the chiral top, the same part is
$$
 \bar Q_+F=\tfrac12\mathcal D_t\psi_+ +D_{\bar z}\psi_-+\tfrac12\bar\lambda_+\phi
$$
using the Hermitian action on the last term. Indeed applying $\bar Q_+$ once more gives $[D_{\bar z},\mathcal D_t]\phi+i\mathcal F_{\bar zt}\phi=0$. The relative derivative coefficients are also fixed by the variation of the chiral density in §3. Neither retained equation involves a removed variable.

Lift the change to the BV (Batalin–Vilkovisky) cotangent variables by the inverse transpose of its derivative, with graded signs and integration by parts. Write $\mathbf B,\boldsymbol\psi$ for the dual superfields, using the right-antifield coefficients of the two displayed transformations. Their components in complementary form degrees pair to the top form. In particular the bottom $\boldsymbol\psi$ is minus the right antifield of $F$ and $\mathbf B$ is the right antifield of $i\bar\lambda_+/2$. The minus sign moves the odd dual of the even field through the odd coefficient of its variation. This describes a change on fields **and** sources even when the physical gaugino is algebraic.

## 3. The two surviving field densities

Restrict the ordinary action to $u=v=0$. This sets $A_z=\sigma=\bar\lambda_-=\lambda_+=\bar\phi=\bar\psi_+=\bar\psi_-=0$ and $\lambda_-=-2\partial c$. The anti-chiral density and the matter kinetic density vanish. In components their terms have a conjugate scalar or spinor, the eliminated opposite auxiliary, or a derivative thereof. The D-term coupled to $\sigma$ vanishes too. In the chiral term the top of $-W(\boldsymbol\phi)$ is
$$
 -F^i\partial_i W-\tfrac12\psi_-^i\psi_+^j\partial_i\partial_j W .
$$
In fact the two odd factors acquire a minus when the two form variables are put on the left. Varying the first term, integrating by parts, and using gauge invariance gives
$\partial_i\partial_j W(\psi_+^i\mathcal D_t\phi^j/2+\psi_-^i D_{\bar z}\phi^j)$.
The gaugino term vanishes by invariance. Varying the second cancels the displayed two contributions. This checks the physical Yukawa coefficient in the component convention of (3.36).

With $\mathsf k_{AB}=k\operatorname{Tr}(T_A T_B)/(2\pi)$ on the first factor, use $-k$ on the second. The ordinary gauge Chern–Simons form in component order $t,z,\bar z$, after integrating the $A_z$ derivatives by parts, gives
$$
 \mathsf k_{AB}\left(A_t^A\partial A_{\bar z}^B-A_z^A F_{t\bar z}^B\right).
$$
The term involving $\bar\lambda_+\lambda_-$ in that convention is $i\mathsf k_{AB}\bar\lambda_+^A\lambda_-^B/4$. To check its coefficient take $\sigma=\lambda_+=\bar\lambda_-=0$ in the variation. The variation $-\mathsf k_{AB}\lambda_-^A F_{t\bar z}^B/2$ is canceled by $i(2i)\mathsf k_{AB}F_{\bar zt}^A\lambda_-^B/4$. The other gaugino component and the $D\sigma$ term do not contribute to this test. Thus on the slice the integrated result is
$$
 \mathsf k_{AB}\left(\mathcal A_t^A\partial A_{\bar z}^B
             -\tfrac i2\bar\lambda_+^A\partial c^B\right)
 =\left[\tfrac12\mathsf k_{AB}\mathbf c^A\partial\mathbf c^B\right]_{t\bar z}
 \quad\bmod\ \text{divergences}.
$$
The square brackets extract the coefficient of $dt\,d\bar z$. This also fixes the relative sign of the gauge and gaugino terms without choosing a normalization of a Chern–Simons propagator.

There is an explicit canonical transformation for the discarded action. In the changed coordinates, the field variation is the sum of the two retained variations and $v\,\partial^L/\partial u$ on the pairs. On each positive homogeneous pair count use
$$
 h=\frac{1}{\#u+\#v}
 \sum_{\substack{J\\\mathrm{jet\ multiindices,\ pair\ slots}}}
 (\partial_Ju)\,\frac{\partial^L}{\partial(\partial_Jv)} .
$$
The two odd derivations $Q,h$ obey $Qh+hQ=1$ on this part. They commute with spacetime derivatives. The discarded physical density is closed modulo a divergence and has positive count. Its primitive is $h$ applied to that difference. Translating the antifields by the derivative of the primitive removes the difference exactly, since two field-only functionals have zero bracket. On the eliminated pairs the remaining Hamiltonian is just the cotangent lift of $Qu=v$. Their dual arrows contract in the reverse direction.

## 4. The bottom differential and the gauge connection

Read the nonlinear density with the paired slots of [the three-dimensional bracket](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/161510fc9cf27b8c80154e87cbb3b6e01074f167/papers/unified/sections/s13_three.tex#L131-L155).
$$
 \mathcal I=
 \tfrac12\mathbf B_A f_{BC}{}^A\mathbf c^B\mathbf c^C
 +\boldsymbol\psi_i\mathbf c^A\rho_A{}^i{}_j\boldsymbol\phi^j
 -W(\boldsymbol\phi)
 +\tfrac12\mathsf k_{AB}\mathbf c^A\partial\mathbf c^B .
$$
The last term is quadratic and may be put in the free differential. The pairings of $\mathbf c^A,\mathbf B_B$ and of $\boldsymbol\phi^i,\boldsymbol\psi_j$ are respectively $\delta^A{}_B$ and $\delta^i{}_j$ in either order. Moving the paired slots to the front, including the permutation of odd slots, gives
$$
\begin{aligned}
 Q_0\mathbf c^A&=\tfrac12 f_{BC}{}^A\mathbf c^B\mathbf c^C,&
 Q_0\boldsymbol\phi^i&=\mathbf c^A\rho_A{}^i{}_j\boldsymbol\phi^j,\\
 Q_0\boldsymbol\psi_i&=-\mathbf c^A\boldsymbol\psi_j\rho_A{}^j{}_i-\partial_i W,&
 Q_0\mathbf B_A&=\mathsf k_{AB}\partial\mathbf c^B+
     f_{AB}{}^C\mathbf c^B\mathbf B_C-
      \boldsymbol\psi_i\rho_A{}^i{}_j\boldsymbol\phi^j .
\end{aligned}
$$
The two gauge terms square to zero by the representation identity. The Hessian identity for $Q_0^2\boldsymbol\psi$ follows by differentiating $\partial_i W\,\rho_A{}^i{}_j\phi^j=0$. In $Q_0^2\mathbf B$ the derivative cancels by invariance of $\mathsf k$, the quadratic ghost by Jacobi and the potential by the same undifferentiated identity.

The antifield translation also determines the physical representatives. At zero gauge ghost write the coefficient of $F^i$ in the matter kinetic density as $Y_i$, so $Y_i=\partial_i W$ by stationarity. It is the opposite auxiliary with the kinetic coefficient included. Then $\bar Q_+\bar\psi_{-,i}=-iY_i$ by the linear auxiliary transformation and (3.12). Call $T^A=i\bar\lambda_+^A/2$ the top component just in the next calculation. In the two terms that can contribute to the indicated primitive derivatives,
$$
 h(F^iY_i)=iF^i\bar\psi_{-,i},\qquad
 h(\mathsf k_{AB}T^A QA_z^B)=-\mathsf k_{AB}T^A A_z^B .
$$
In the second term $T$ is odd. The other Yukawa term containing $T$ is linear in $\bar\psi_-$ and $\phi$ and contains no second pair entry. It has zero $h$. The triangular replacements involve neither $T$ nor $F$ as a translated variable. The new right antifield is the old one plus the left derivative of the primitive, because the resulting change in the Hamiltonian is $(QX)\partial_X^L$ applied to the primitive. Hence after setting antifields and ghosts to zero,
$$
 \boldsymbol\psi_i=-i\bar\psi_{-,i},\qquad
 \mathbf B_A=-\mathsf k_{AB}A_z^B,\qquad
 \partial-\rho_A(\mathsf k^{-1})^{AB}\mathbf B_B=\partial-iA_z .
$$
The first variation is $(-i)^2\partial_i W$, giving the negative of the CDG odd letter whose variation is $+\partial_i W$. The second identification agrees with the completion (3.37). For composites containing duals use the entire inverse cotangent transformation and the antifield translation of §3, followed by the gauge projection. The quantum version is in [MATCHING](MATCHING.md).
