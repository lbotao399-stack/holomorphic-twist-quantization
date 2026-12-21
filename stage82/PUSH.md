# One-loop elimination of the acyclic fields

[Exact heat identity](../stage81/README.md) · [Common Gaussian](GAUSSIAN.md) · [The gauge step](CUT.md) · [Finite parts and mixed example](RADIAL.md)

## 1. Retain the external tree

Take the split inputs $I_S^{(0)}=I$, $I_S^{(1)}$ from the gauge step, with corresponding insertion $\mathcal O,\mathcal O_S^{(1)}$. Write $J$ for the local retained interaction at tree order. The transpose $\pi^{\mathsf T}$ on configurations is specified by $(\pi f)(z)=f(\pi^{\mathsf T}z)$ on linear functions. For a retained field $z$ use the acyclic contact $A=A_0$ of [Stage 81](../stage81/README.md#1-the-same-edge-at-the-two-ends-of-a-heat-interval) at zero heat time **in trees only**:
$$
 y=\pi^{\mathsf T}z+A I'(y),\qquad
 J(z)=I(y)-\tfrac12\langle I'(y),A I'(y)\rangle,\qquad
 \mathcal O_H^{(0)}(z)=\mathcal O(y).
$$
These are local differential substitutions at every coefficient. With $V=I''(y)$, let $T$ be the derivative of the tree field in $z$ and $G_A$ the response to a force on the eliminated legs:
$$
 T=(1-A V)^{-1}\pi^{\mathsf T},\qquad G_A=(1-A V)^{-1}A.
$$
In particular $J'=\pi I'(y)$ and $J''=\pi V T$. The source variation at fixed $z$ is $\delta y=G_A\mathcal O'(y)$ and
$$
 \delta J''=T^{\mathsf T}\big(\mathcal O''(y)+I'''(y)[G_A\mathcal O'(y)]\big)T .
$$
Indeed the differential of $V(1-A V)^{-1}$ is $(1-V A)^{-1}\delta V(1-A V)^{-1}$. The squared tree response has a distinct incoming and outgoing factor. This identity does not assume commuting colour matrices.

## 2. The subtracted ring

Write $Q=P_H(\varepsilon,L)$ in retained coordinates and
$$
 P=\pi^{\mathsf T} Q\pi + A_\varepsilon,\qquad
 G_P=(1-PV)^{-1}P,\qquad G_Q=(1-QJ'')^{-1}Q .
$$
Here $Q$ denotes a heat line only in this calculation. For the signed one-loop subtraction functionals of the two theories write $C^S_\varepsilon,C^H_\varepsilon$. Then the retained one-loop bulk at **fixed $z$** is
$$
\begin{aligned}
 J^{(1)}(z)=I_S^{(1)}(y)+\lim_{\varepsilon\downarrow0}\Big[
 &C_\varepsilon^S(I)(y)-\tfrac12\operatorname{STr}\log(1-PV)\\
 &-C_\varepsilon^H(J)(z)+\tfrac12\operatorname{STr}\log(1-QJ'')\Big].
\end{aligned}                                                         \tag{1}
$$
To verify it evaluate the two effective actions of the split identity at external field $x=z-P_H(0,L)J'(z)$. In the limit the solution of the retained tree equation is $z$. In the full one it is $y$, because $\pi I'(y)=J'(z)$. Before the limit the arguments differ from $z,y$. Apply [GAUSSIAN §2](GAUSSIAN.md#2-where-one-may-replace-a-background-by-its-limit) to each **subtracted** line of (1). The difference of tree dressings is zero at the limit. There is no unknown bulk variation left on the right.

In minimal heat subtraction each $C$ is purely singular. Differentiate (1) at fixed $z$. Combining the two traces gives
$$
\boxed{\begin{aligned}
 \mathcal O_H^{(1)}(z)
 &=\mathcal O_S^{(1)}(y)
    +\big\langle (I_S^{(1)})'(y),G_A\mathcal O'(y)\big\rangle\\
 &\quad+\tfrac12\operatorname{FP}\operatorname{STr}
 \left[(G_P-T G_QT^{\mathsf T})
       \left(\mathcal O''(y)+I'''(y)[G_A\mathcal O'(y)]\right)\right].
\end{aligned}}                                                        \tag{2}
$$
For finite parts $C^S_{\rm fin},C^H_{\rm fin}$ add
$$
 (d C^S_{\rm fin}|_I\mathcal O)(y)
 +\left\langle(C^S_{\rm fin}(I))'(y),G_A\mathcal O'(y)\right\rangle
 -(d C^H_{\rm fin}|_J\,\mathcal O_H^{(0)})(z).
$$
If an input is already in these explicit finite vertices, omit it from the independent $I_S^{(1)},\mathcal O_S^{(1)}$. This separates data given by a prescription from data given as new couplings. The singular counterterm of the insertion is the derivative of its own prescription in (1). Independent source prescriptions can equivalently be evaluated by differentiating (1) on the enlarged set of labelled source coefficients. Equation (2) concerns the local map into the retained theory. If one uses a different restored retained action, its local matching must also be applied.

## 3. Why a single replaced edge suffices

In finite matrix algebra, or as formal operator identities before any coincident trace, put $P_0=\pi^{\mathsf T}Q\pi+A$ with the **same** retained $Q$. Block elimination gives
$$
\begin{aligned}
 1-P_0 V&=(1-\pi^{\mathsf T}Q\pi V(1-A V)^{-1})(1-A V),\\
 (1-P_0V)^{-1}P_0&=G_A+T G_Q T^{\mathsf T}.
\end{aligned}
$$
Subtracting this resolvent from $G_P$ exposes the one replacement
$$
 (1-PV)^{-1}(A_\varepsilon-A)(1-VP_0)^{-1}.
$$
The purely acyclic term with $A$ alone has no regulated coincident trace. Separate it first. Explicitly set $T_\varepsilon=(1-A_\varepsilon V)^{-1}\pi^{\mathsf T}$ and $J_\varepsilon''=\pi V T_\varepsilon$ at the same background. Then
$$
 G_P-T G_QT^{\mathsf T}
 = G_{A_\varepsilon}+
 T_\varepsilon(1-QJ_\varepsilon'')^{-1}Q T_\varepsilon^{\mathsf T}
 -T(1-QJ'')^{-1}Q T^{\mathsf T}.
$$
Every mixed word has a retained line. Its last two terms differ only in the short profiles on acyclic segments. Telescoping these profiles from left to right places $A_\varepsilon-A$ once, with short profiles before it and zero-time profiles after it. The same grouping of the rings in (1) follows from the first factorization and cyclicity of the formal trace. For a ring with $m$ retained and $r$ complementary edges this compares heat rates $m+r$ and $m$. For $m=0$ keep the full pure acyclic ring. This gives the finite evaluation in [RADIAL](RADIAL.md). It is precisely the difference that is lost by treating a heat-regulated contact as an algebraic delta inside a divergent loop.
