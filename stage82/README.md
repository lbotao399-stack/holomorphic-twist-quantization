# The physical to holomorphic operator at one loop

[Exact graph reduction](../stage81/README.md) · [Inverse and homotopy](../stage81/HOMOTOPY.md) · [Tests](check.log)

## 1. Evaluation order

Use the given action and a test for any finite-jet composite, including ghosts and antifields. Use independent tests for collision coefficients. Keep the classical interactions formal, including masses or higher derivatives. Take the free heat split of [Stage 81](../stage81/DRESS.md), with both gauges and both finite source prescriptions specified. The following map ends in the retained Dolbeault theory with the induced couplings. Identifying it with a separately normalized holomorphic theory also requires matching those couplings.

| Input | Calculation | Output |
|---|---|---|
| Standard fields and physical sources | [Dressing](../stage81/DRESS.md#2-sum-over-the-quadratic-supersymmetry-vertices) | Free differential including the linear supersymmetry |
| Local action $I$ and insertion $\mathcal O$ | [Equations (3) and (4)](CUT.md#2-open-the-ring-at-the-composite), ordinary and one-form cuts of the background inverse | The master column and the two gauge generators |
| Both intervals in order | [Negative path integral](CUT.md#3-the-integrated-sign) | Split local bulk $I_S$ and source $\mathcal O_S$ |
| Split interaction and any marked operator | [Tree, then equations (1) and (2)](PUSH.md) | Retained local action $J$ and insertion $\mathcal O_H$ |
| A short-boundary trace in any of these equations | [Angular and radial coefficient](RADIAL.md), [code](radial.py) | Finite local jet, including mixed acyclic and retained cycles |
| Retained operator or prescribed split input | [Section $j$ and homotopy $H$ through one loop](../stage81/HOMOTOPY.md#2-homotopy-for-all-contacts-and-one-operator) | Its lift or its full complement |

In the following displayed formula take minimal subtraction with the same dressing at the two ends. Let $y$ be the acyclic tree at the retained background $z$ and $G_A$ its response. Use $T,G_P,G_Q$ as in [PUSH §1–2](PUSH.md#1-retain-the-external-tree). For $\mathcal O_{\rm std}^{(1)}$ the given local one-loop input, the entire result is
$$
\begin{aligned}
 \mathcal O_H^{(0)}(z)&=\mathcal O(y),\\
 \mathcal O_H^{(1)}(z)
 &=\mathcal O_{\rm std}^{(1)}(y)
    -\int_{\rm path}[dt]\,(d(D_1)_I\mathcal O)(y)\\
 &\quad+\Big\langle\Big(I_{\rm std}^{(1)}-\int_{\rm path}[dt]D_1(I)\Big)'(y),
                                 G_A\mathcal O'(y)\Big\rangle\\
 &\quad+\tfrac12\operatorname{FP}\operatorname{STr}
 \left[(G_P-TG_QT^{\mathsf T})
  \left(\mathcal O''(y)+I'''(y)[G_A\mathcal O'(y)]\right)\right].
\end{aligned}
$$
The integrals take the $dt$ coefficient. The first uses a bilinear kernel on the two opened slots of the composite, the second the corresponding bulk ring. The prime is a field derivative. $D_1$ here is the one-loop family master field, distinct from the rigid-ghost coefficient in the physical supercharge. For finite choices add the terms of [CUT §1](CUT.md#1-which-cut-remains-after-the-subtraction) and [PUSH §2](PUSH.md#2-the-subtracted-ring). The formula for the effective observable at positive heat time before local reduction is [GAUSSIAN (2)](GAUSSIAN.md).

The new minimal term on a composite has at most two field derivatives. It is determined on arbitrary words by its value on one slot and the cross term on pairs. A slot such as $\nabla_\mu X$ contributes its **own** first and second variations, including variations of the connection. For instance, for two even-polarized independent variations of elementary $V,X$ and $\rho(V)=-i V^A t_A$,
$$
 (\nabla_\mu X)''[\eta,\zeta]=
 g\rho(\eta_{V_\mu})\,\zeta_X+g\rho(\zeta_{V_\mu})\,\eta_X .
$$
A projection onto invariant on-shell representatives is a separate operation. The preceding two-slot assertion concerns elementary BV coordinates before that projection. An unrestricted finite mixing on composite sources need not have differential order two.

## 2. Reproduce

Run `python3 -B research.py check 82`. [gaussian.py](gaussian.py) expands independent Wick moments with a paired odd sector and both kinds of counterterms. The matrix test keeps two retained slots, one complementary and a different short profile inside the trace. [moments.py](moments.py) reads the actual chiral matrices and evaluates [three physical coefficients](RADIAL.md#2-a-mixed-physical-contact), including two loop routings. Its scalar checks cover null jets through degree eight and logarithmic and positive moments at eight heat rates. The code evaluates ordered scalar words with their numerators provided. The proofs of the background formulas are independent of the number of slots or a choice of gauge group.
