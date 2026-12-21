# One-loop map in a specified physical basis

[Route](README.md) · [Physical matrices](JETS.md) · [Short-boundary formula](../stage82/CUT.md) · [Two subtracted rings](../stage82/PUSH.md)

Superscripts $(0),(1)$ denote the coefficients of $1,\hbar$. Every tree coefficient below includes **all** classical interactions. For a linear map $A$ acting on $\mathcal O+\hbar\mathcal O^{(1)}$ use $A^{(1)}\mathcal O+A^{(0)}\mathcal O^{(1)}$ for the answer at order one.

## 1. Physical lift and current

Insert the restored physical variation $D^{(1)}$ at $\xi^-=1$ in [the total tree contraction](JETS.md#1-physical-projection). Expanding its geometric series gives
$$
 \begin{aligned}
 J_{\rm phys}^{(1)}&=-H_{\rm phys}^{(0)}D^{(1)}J_{\rm phys}^{(0)},&
 P_{\rm phys}^{(1)}&=-P_{\rm phys}^{(0)}D^{(1)}H_{\rm phys}^{(0)},\\
 H_{\rm phys}^{(1)}&=-H_{\rm phys}^{(0)}D^{(1)}H_{\rm phys}^{(0)},&
 Q_1&=P_{\rm phys}^{(0)} D^{(1)}J_{\rm phys}^{(0)} .
 \end{aligned}                                                       \tag{1}
$$
For the current, expand instead at zero rigid ghost. Denote just the **tree gauge** contraction by $\pi_{\rm BRST}^{(0)},\iota_{\rm BRST}^{(0)},h_{\rm BRST}^{(0)}$. Then
$$
 \begin{aligned}
 Q_1=\pi_{\rm BRST}^{(0)}
 \Big(&D_1^{(1)}
 -D_0^{(1)}h_{\rm BRST}^{(0)}D_1^{(0)}
 -D_1^{(0)}h_{\rm BRST}^{(0)}D_0^{(1)}\Big)\iota_{\rm BRST}^{(0)} .
 \end{aligned}
$$
Indeed the ends of (1) allow rigid degree one in total. The positive-loop vertex consumes that degree or one of the two tree lifts does. An insertion at rigid power two cannot contribute to this row. It can contribute to $J_{\rm phys}^{(1)}$ on the first line.

## 2. One evaluation on the lifted input

Use the actual signed action and operator lifts and the [standard dressing](../stage81/DRESS.md). For the following calculation choose common minimal subtraction. Any extra prescribed local changes enter on the corresponding input, including the [finite counterterm derivative](../stage82/CUT.md#1-which-cut-remains-after-the-subtraction). Let $I$ be the standard classical interaction. For the physical input $\mathcal O$ write
$$
 X=J_{\rm phys}^{(0)}\mathcal O,\qquad
 X^{(1)}=J_{\rm phys}^{(0)}\mathcal O^{(1)}
             -H_{\rm phys}^{(0)}D^{(1)} X .
$$
Both equations are in the standard coordinates, with any nontrivial dressing tangent composed by the product rule. Write $U$ for the integrated one-form tangent and $I_S^{(1)}$ for the transported bulk. With $D_1^t(I)$ now denoting the **loop-one family master field** of [Stage 82 (3)](../stage82/CUT.md), and $dt$ on the left, use
$$
 U X=\int_{\rm path}[dt]\,d(D_1^t)_I X,\qquad
 I_S^{(1)}=I_{\rm std}^{(1)}-\int_{\rm path}[dt]\,D_1^t(I).
$$
Here $D^{(1)}$ in (1) uses the ordinary form component at the physical endpoint, the variation of the actual order-one bulk and any finite terms. In particular the minimal new cut in $D^{(1)}$ and in $U$ is evaluated by the **same** opened kernel
$$
 \tfrac12\operatorname{FP}\operatorname{STr}
 \left[X''\left(\widetilde K_\varepsilon+
  (1-P I'')^{-1}(\widetilde K_\varepsilon-K)(1-I''P)^{-1}
   -(\widetilde K_\varepsilon-K)\right)\right].
$$
In this line $P$ is the family propagator, $K$ the canonical BV pairing and $\widetilde K_\varepsilon$ the short heat boundary. $\operatorname{FP}$ takes the finite coefficient **after** subtracting the zero-propagator term in the resolvent difference. $\operatorname{STr}$ is the graded trace. For a covariant input differentiate the actual connections in $X$.

Now take the retained external argument $z$. With $A$ the zero-time acyclic tree line and $\pi$ the free split projection on linear functions solve
$$
 y=\pi^{\mathsf T}z+A I'(y),\qquad
 G_A=(1-AI''(y))^{-1}A,\qquad T=(1-AI''(y))^{-1}\pi^{\mathsf T}.
$$
Write $G_P,G_Q$ for the **split and retained responses of [Stage 82 §2](../stage82/PUSH.md#2-the-subtracted-ring)**. In that trace $P=\pi^{\mathsf T}P_H\pi+A_\varepsilon$, with $P_H$ the retained heat line. Unlike the tree, it contains the short profile. The retained output before matching is
$$
 \begin{aligned}
 Y^{(0)}&=X(y),\\
 Y^{(1)}&=(X^{(1)}-U X)(y)
          +\langle (I_S^{(1)})'(y),G_A X'(y)\rangle\\
 &\quad+\tfrac12\operatorname{FP}\operatorname{STr}
 \left[(G_P-TG_Q T^{\mathsf T})
 \left(X''(y)+I'''(y)[G_A X'(y)]\right)\right].
 \end{aligned}                                                       \tag{2}
$$
An independent finite split subtraction contributes [both its source derivative and the variation of its tree argument](../stage82/PUSH.md). Subtract the retained finite source derivative as well. If those terms were absorbed into a finite chart, apply that chart once.

Denote the tangent taking this induced interaction to the chosen retained prescription by $C$. It includes the action normal form and the finite source change. For example if $\mathcal Z'=\mathcal Z\circ Z$ and the output uses the prime, take $(dZ)^{-1}$ at the matched input. Let $P_{\rm rel}^{(0)},H_{\rm rel}^{(0)}$ project and contract the retained tree complex by [JETS §2](JETS.md#2-retained-projection). The answer in point words is
$$
 \boxed{\begin{aligned}
 F^{(0)}\mathcal O&=P_{\rm rel}^{(0)}C^{(0)}Y^{(0)},\\
 F^{(1)}\mathcal O+F^{(0)}\mathcal O^{(1)}
 &=P_{\rm rel}^{(0)}
 \left(C^{(0)}Y^{(1)}+C^{(1)}Y^{(0)}
       -s_{\rm ret}^{(1)} H_{\rm rel}^{(0)} C^{(0)}Y^{(0)}\right).
 \end{aligned}}                                                       \tag{3}
$$
The last term is necessary when the matched tree input has discarded slots. If the tree input is already a relative bottom word it vanishes. On the [covariant matter component](../stage83/README.md) the gauge term $-U X$ gives the explicit ordered-pair integral there. Equations (1)–(3) also cover antifield completions, exact inputs, hatted-scheme comparisons after a specified finite change, and descendants outside the bottom sector. A single numerical matrix cannot simultaneously realize independent finite operator schemes.

## 3. Reverse map and homotopies

For a projection, section and homotopy use (1) with the respective tree row and its input differential. At the split step the projection is fixed independently by (2) with no gauge transport. Use $p^{(1)}$ from that formula. For its section $j$ and homotopy $H$ insert the actual split variation $s_S^{(1)}$:
$$
 \begin{aligned}
 j^{(1)}&=-(j^{(0)}p^{(1)}+H^{(0)}s_S^{(1)})j^{(0)},\\
 H^{(1)}&=-(j^{(0)}p^{(1)}+H^{(0)}s_S^{(1)})H^{(0)} .
 \end{aligned}
$$
These are the derivatives of [the source inverse](../stage81/HOMOTOPY.md#2-homotopy-for-all-contacts-and-one-operator). The reverse of $1-\hbar U$ has $+U$ at one loop. For any invertible tangent $C$ use $(C^{-1})^{(1)}=-(C^{(0)})^{-1} C^{(1)}(C^{(0)})^{-1}$. For consecutive homotopies use
$$
 H_{21}^{(1)}=H_1^{(1)}
 +J_1^{(1)}H_2^{(0)}P_1^{(0)}
 +J_1^{(0)}H_2^{(1)}P_1^{(0)}
 +J_1^{(0)}H_2^{(0)}P_1^{(1)} .
$$
In particular with the assembled rows of [the point comparison](README.md#2-both-lost-terms-on-any-input),
$$
 \begin{aligned}
 G^{(1)}&=P_{\rm phys}^{(1)}J_H^{(0)}+P_{\rm phys}^{(0)}J_H^{(1)},\\
 K_{\rm phys}^{(1)}&=P_{\rm phys}^{(1)}H_H^{(0)}J_{\rm phys}^{(0)}
 +P_{\rm phys}^{(0)}H_H^{(1)}J_{\rm phys}^{(0)}
 +P_{\rm phys}^{(0)}H_H^{(0)}J_{\rm phys}^{(1)} .
 \end{aligned}
$$
Exchange $\rm phys$ and $H$ to obtain $K_H^{(1)}$. Thus the correction includes the differentiated section and the differentiated complement even on a closed input. The check is the coefficient identity
$$
 -G^{(1)}F^{(0)}-G^{(0)}F^{(1)}
 =Q_1 K_{\rm phys}^{(0)}+Q_0 K_{\rm phys}^{(1)}
   +K_{\rm phys}^{(1)} Q_0+K_{\rm phys}^{(0)} Q_1 .
$$
