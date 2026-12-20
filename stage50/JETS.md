# Exact reduction of all jets

[Physical input](PHYSICAL.md) · [Field equations](PARENT.md) · [Check](jets.py)

## 1. The ghost slice

Resolve the vector ghost into its spinor coefficients $v^{\alpha\dot\alpha}$ by
$$
 \widetilde\xi^a D_a = v^{\alpha\dot\alpha} D_{\alpha\dot\alpha},
 \qquad
 v^{\alpha\dot\alpha}=\tfrac12\widetilde\xi^a\bar\sigma_a^{\dot\alpha\alpha}.
$$
Write the Lorentz rows as $\widetilde C_\alpha{}^\beta=\widetilde C^I g_{I\alpha}{}^\beta$ and $\widetilde C_{\dot\alpha}{}^{\dot\beta}=\widetilde C^I g_{I\dot\alpha}{}^{\dot\beta}$. Both are traceless. From (2.16),
$$
 s v^{\alpha\dot\alpha}=
 \widetilde C_\beta{}^\alpha v^{\beta\dot\alpha}
 +\widetilde C_{\dot\beta}{}^{\dot\alpha}v^{\alpha\dot\beta}
 +2i\widetilde\xi^\alpha\widetilde\xi^{\dot\alpha}.
$$
Set $\widetilde\xi^\alpha-q^\alpha$, $v^{-\dot\alpha}$ **and their images** equal to zero. Also impose the tensor conditions in §2. The resulting ghost equations are
$$
 \widetilde C_-{}^\alpha=0,\qquad
 \widetilde C_+{}^+=0,\qquad
 \widetilde\xi^{\dot\alpha}=-(2i)^{-1}\widetilde C_+{}^-v^{+\dot\alpha}.
$$
Indeed the translation-translation term in $s\widetilde\xi^\alpha$ is the chiral torsion at two plus indices, which vanishes on the slice. The other torsion terms contain auxiliaries. The four pairs have linear pivots $1,1,2i,2i$. Keeping the bilinear dotted ghost is essential even though its action on the remaining tensors will be zero.

## 2. Tensor pairs and their nonlinear stability

Remove all $W_j,\bar X_j$. Remove the components of $X_j,\bar W_j$ containing at least one lower $-$. The surviving components have only $+$ in the undotted slots. To see the linear pivots, the symmetric part of $D_-$ on $W_j$ inserts a $-$ in $-X_j/2$, and on $\bar X_j$ inserts a $-$ in $-4i\bar W_{j+1}$. All contraction parts vanish at linear order by the on-shell identities in [PHYSICAL §2](PHYSICAL.md#2-a-source-coefficient-that-needs-checking) and Brandt (3.8)–(3.12). For derivative order $j$ these two ranks are $(j+4)(j+1)$ and $(j+1)(j+5)$. They leave $j+1$ components of $X_j$ and $j+5$ of $\bar W_{j+1}$, in addition to the four components of $\bar W_0$.

We check the **unmodified** ideal, including nonlinearities. For a coefficient involving only the survivors, let $m$ count $X$ factors, $k$ count $\bar W$ factors. R weight and dimension minus doubled undotted spin are
$$
 -k,\qquad -2m+\tfrac32 k .
$$
For a tensor containing $r$ lower minus slots these same weights are

| tensor | R | dimension minus doubled spin |
|---|---|---|
| $W_j$ | $1$ | $-3/2+2r$ |
| $X_j$ | $0$ | $-2+2r$ |
| $\bar W_j$ | $-1$ | $3/2+2r$ |
| $\bar X_j$ | $0$ | $2+2r$ |

The classical equations with their overall $M_{\rm Pl}^2$ removed contain no other dimensionful coefficient. $D_-$ adds $(-1,3/2)$, $D_{+\dot\alpha}$ adds $(0,0)$ and $\bar D_{\dot\alpha}$ adds $(1,1/2)$.

* On $W_j$, $D_-$ would require $k=0,m=-r$. A constant has the wrong dimension. On $\bar X_j$, it would require $k=1,m=-1-r$.
* On $X_j$ with $r>0$, $D_-$ requires $k=1,m=1-r$. The sole remaining possibility at $r=1$ is a linear $\bar W_{j+1}$. It has $j+4$ symmetric dotted slots and there are only $j$ on the input. No contraction of two symmetric slots with the alternating tensor survives.
* On $\bar W_j$ with $r>0$, $D_-$ requires $k=2,m=-r$. The plus vector derivative on the discarded tensors is excluded by the same table, with the possible constant again of wrong dimension. The dotted spinor derivative on **all** tensors requires either negative $k$ or $k=0,m=-1-r$.
* The remaining undotted Lorentz row replaces a lower plus with a minus. The dotted Lorentz transformations preserve the ideal. For the connection equations the curvature at two plus vector slots has only the row $(+,-)$ by (3.3). The mixed curvature from the dotted supersymmetry ghost contains $W$ and vanishes. The other mixed curvature is purely dotted by [PHYSICAL §2](PHYSICAL.md#2-a-source-coefficient-that-needs-checking). The spinor-spinor curvature contains auxiliaries. Thus the constrained Lorentz entries stay zero. The constrained spinor and translation entries were imposed together with their images, so nilpotence supplies their remaining equations.

The ideal is stable and its linear part consists entirely of the stated pairs. The projection is a quasi-isomorphism by the fluctuation filtration. This proof also shows that $D_{+\dot\alpha}$ on either surviving tensor is precisely the next symmetric jet. Its weights allow only that single tensor and its dimension fixes the derivative order. On $D_-X_j$ only $X_\ell\bar W_{j-1-\ell}$ is possible. On $D_-\bar W_j$ only $\bar W_\ell\bar W_{j-1-\ell}$ is possible.

## 3. Every nonlinear coefficient

Use $c^{\dot\alpha}$ for the odd holomorphic vector ghost, with $\partial_{\dot\alpha}$ the flat plus derivative. The map on the first three jet orders is
$$
 c^{\dot\alpha}=v^{+\dot\alpha},\qquad
 \partial_{\dot\beta}c^{\dot\alpha}=-\widetilde C_{\dot\beta}{}^{\dot\alpha},
 \qquad
 \partial_{\dot\beta}\partial_{\dot\gamma}c^{\dot\alpha}
  =2i\varepsilon^{\dot\alpha\dot\eta}
       \bar W_{\dot\beta\dot\gamma\dot\eta}.
$$
For higher derivatives take the next symmetric tensor jets of the last expression. The divergence vanishes, and conversely a divergence-free jet of order $j+2$ lowered with the alternating tensor has $j+3$ symmetric dotted slots. The trace-free first jet has three components. This proves bijectivity.

For the other two rows use the curvature two-form $F$ and the remaining Lorentz ghost $\widetilde C_+{}^-$. The two-form here is the stated projection of Brandt's curvature,
$$
 F_{\dot\alpha\dot\beta}
 =F_{+\dot\alpha,+\dot\beta}{}^I g_{I+}{}^-,
 \qquad F_{\dot1\dot2}=-X_{++++}/2.
$$
Use the same projection on the symmetric plus jets for all its derivatives.

The reduced equations are
$$
 \begin{aligned}
 sc^{\dot\alpha}&=c^{\dot\beta}\partial_{\dot\beta}c^{\dot\alpha},
 &sF_{\dot1\dot2}&=c^{\dot\beta}\partial_{\dot\beta}F_{\dot1\dot2},\\
 s\widetilde C_+{}^-&=\tfrac12 c^{\dot\alpha}c^{\dot\beta}F_{\dot\alpha\dot\beta},
 &\partial_{\dot\alpha}c^{\dot\alpha}&=0 .
 \end{aligned}
$$
All derivatives on the first line obey the prolonged equations. There are no independent derivatives of $\widetilde C_+{}^-$.

For signs, (2.17) gives
$$
 s\widetilde C_{\dot\gamma}{}^{\dot\alpha}
 =-\widetilde C_{\dot\gamma}{}^{\dot\beta}
      \widetilde C_{\dot\beta}{}^{\dot\alpha}
  -v^{+\dot\beta} F_{-,+\dot\beta}{}^I g_{I\dot\gamma}{}^{\dot\alpha}.
$$
The two terms are exactly $-s\partial_{\dot\gamma}c^{\dot\alpha}$. The purely vector curvature in the undotted row has a plus sign since $F_{BA}=-F_{AB}$ for two vector slots. On $X_0$ the table excludes every $D_-$ term by dimension and there are no dotted slots to rotate. This proves the base equations.

To verify prolongation, in the differential of any surviving jet the coefficient of the undifferentiated $c^{\dot\beta}$ is exactly the next jet with that appended index, by §2. All remaining terms are independent of $c$ without derivatives. Suppose the equations agree through one given jet. Apply $s^2=0$ there, and subtract the square of the proposed prolonged equations. The only difference is minus $c^{\dot\beta}$ times the difference of the next two jet equations. Each difference is independent of bare $c$. Independence of the two exterior generators forces both differences to vanish. The proposed square is zero by the graded product rule, $\partial_{\dot\alpha}c^{\dot\alpha}=0$, and the absence of a third exterior generator in $c^{\dot1}c^{\dot2}c^{\dot\alpha}$. Induction fixes every coefficient. This gives the nonlinear algebra directly, without linearizing the space of solutions.

## 4. The one-form and its gauge ghost

For a holomorphic one-form $b_{\dot\alpha}$ and its odd exact-shift ghost $n$ take
$$
 \begin{aligned}
 sb_{\dot\alpha}&=c^{\dot\beta}\partial_{\dot\beta}b_{\dot\alpha}
       +(\partial_{\dot\alpha}c^{\dot\beta}) b_{\dot\beta}
       +\partial_{\dot\alpha}n,\qquad
 sn=c^{\dot\beta}\partial_{\dot\beta}n,\\
 F_{\dot\alpha\dot\beta}
 &=\partial_{\dot\alpha}b_{\dot\beta}-\partial_{\dot\beta}b_{\dot\alpha}.
 \end{aligned}
$$
These are equations on jets with divergence-free $c$. The map on the unsymmetrized ghost is
$$
 \begin{aligned}
 \widetilde C_+{}^- &= n+c^{\dot\alpha}b_{\dot\alpha},\\
 s(n+c^{\dot\alpha}b_{\dot\alpha})
 &=c^{\dot\beta}\partial_{\dot\beta}n+
   c^{\dot\beta}\partial_{\dot\beta}c^{\dot\alpha} b_{\dot\alpha}
     -c^{\dot\alpha}sb_{\dot\alpha}
 =\tfrac12c^{\dot\alpha}c^{\dot\beta}F_{\dot\alpha\dot\beta}.
 \end{aligned}
$$
Thus the curvature term cannot be dropped. At order $j\ge1$, the $2(j+1)$ derivatives of $b$ split into $j+2$ fully symmetric components and $j$ derivatives of $F$. The order-zero components of $b$ are both symmetric. Pair the symmetric components with their actual images, whose leading coordinates are the positive-order derivatives of $n$. The undifferentiated combination above is independent of these pairs. The curl transforms by the Lie derivative, whose divergence term vanishes. This proves equivalence with §3 on products and in every ghost degree.
