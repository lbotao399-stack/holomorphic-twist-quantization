# From physical gauge classes to holomorphic words and back

[One-loop evaluation](LOOP.md) · [How to build the two contractions](JETS.md) · [Free physical matrices](jets.py) · [Interacting test](route.py)

## 1. Which spaces enter?

Use the flat off-shell vector and chiral multiplets of [Stage 43](../stage43/FULL.md), with compact reductive group, fixed action on matter, invariant interactions and vanishing symmetric cubic gauge trace. Work coefficientwise about the massless quadratic theory. For the [effective interactions](../stage43/EXTENSIONS.md) use the same formal filtration. Keep a restored solution, its actual source prescription and the finite matching of its top potential. With a defect the cut formulas still compute variations, but the chain equations below use square zero. Use [Stage 81's signs](../stage81/DRESS.md) throughout the heat steps and undo its substitution on physical outputs.

The common input is the space of point BV jets invariant under constant gauge transformations with the even shift $w$ of ghost number two. Use the commuting chiral supersymmetry ghost $\xi^-$ first as a variable. At $\xi^-=1$ denote the full local differential by $D=\mathbf D(1)$. A point insertion always carries one independent test, with all derivatives of that test integrated onto its coefficient at the end. Write $Q=Q_\hbar$ on the physical gauge classes and $s=s_\hbar^{\rm rel}$ on relative holomorphic words. The latter are invariant polynomials in plus jets independent of the undifferentiated ghost. Both spaces include the unit.

For each row below let $P$ go from the common input to the indicated space, $J$ return and $H$ act on the common input.

| Output | Projection in order of application | Section in reverse order |
|---|---|---|
| Physical on-shell gauge classes | [Gauge contraction, then perturb by the rigid terms](JETS.md#1-physical-projection) | Correct the representatives by the same contraction |
| Relative holomorphic words | [Dress](../stage81/DRESS.md), [transport the gauge](../stage45/GAUGE.md), [sum the split lines](../stage81/README.md), [match](../stage43/NORMAL.md), [reduce point jets](JETS.md#2-retained-projection) | Include the words, undo matching, [lift at the split endpoint](../stage81/HOMOTOPY.md), undo both transports and dressing |

The physical row has subscripts $\rm phys$, the holomorphic row $H$. Each row satisfies, with $d$ the output differential,
$$
 PD=dP,\qquad DJ=Jd,\qquad PJ=1,\qquad 1-JP=DH+HD,\qquad
 HJ=PH=H^2=0.
$$
For two consecutive reductions numbered in application order use
$$
 P_{21}=P_2P_1,\qquad J_{21}=J_1J_2,\qquad
 H_{21}=H_1+J_1H_2P_1 .
$$
Indeed $1-J_{21}P_{21}=(1-J_1P_1)+J_1(1-J_2P_2)P_1$. The side conditions remove the mixed products. An isomorphism has $H=0$. These rules apply also when the endpoints are related by finite local source changes, using their tangents at the corresponding actions.

## 2. Both lost terms on any input

Use the physical-to-word map $F$ and the reverse map $G$ given by
$$
 \boxed{\begin{aligned}
 F&=P_H J_{\rm phys},& G&=P_{\rm phys}J_H,\\
 K_{\rm phys}&=P_{\rm phys} H_H J_{\rm phys},&
 K_H&=P_H H_{\rm phys} J_H .
 \end{aligned}}
$$
These are explicit operations on point polynomials. They obey
$$
 FQ=sF,\qquad Gs=QG,\qquad
 1-GF=QK_{\rm phys}+K_{\rm phys}Q,\qquad
 1-FG=sK_H+K_Hs .
$$
For example, insert $1-J_HP_H$ between $P_{\rm phys}$ and $J_{\rm phys}$. This gives the third identity including the sign of the term on a noncycle. Reversing the rows gives the fourth. Hence for **any** physical $\mathcal O$,
$$
 \mathcal O=GF\mathcal O+Q K_{\rm phys}\mathcal O+K_{\rm phys}Q\mathcal O,
 \qquad Q\mathcal O=G s F\mathcal O+Q K_{\rm phys} Q\mathcal O .
$$
No basis of exact quantum operators has to be chosen. The complement is computed by the marked heat integrals and the free pair reversals.

## 3. A strict section keeping the graph projection fixed

If the prescribed reverse map is required, keep §2. To obtain a strict section of the **same** forward map put $B=FG$. At zero interaction and zero loop order $s=0$, so §2 gives $B=1$. Thus $B^{-1}$ exists as a filtered geometric series and commutes with $s$. For $\widehat G=GB^{-1}$ and $R=1-\widehat G F$,
$$
 F\widehat G=1,\quad R^2=R,\quad RQ=QR,\quad
 G-\widehat G=-Q\widehat G K_H-\widehat G K_Hs .
$$
The last equation uses $\widehat G(B-1)$. In particular the change of section is a specified homotopy. With $K=RK_{\rm phys}R$,
$$
 QK+KQ=R,\qquad
 \widehat K=KQK,\qquad
 Q\widehat K+\widehat K Q=R,\qquad
 \widehat K^2=\widehat K\widehat G=F\widehat K=0 .
$$
Indeed $RG=FR=0$, $QK$ and $KQ$ are complementary idempotents on $R$, and $(QK)(KQ)=0$. This procedure leaves every unprojected counterterm in the forward calculation unchanged.

The heat identity at finite scale and its [explicit homotopy](../stage84/SCALE.md) end in effective BV functionals. [All collision coefficients](../stage81/HOMOTOPY.md#2-homotopy-for-all-contacts-and-one-operator) use the full source series there and locally. Only **after** local reduction to one point label use the two jet rows. Neither the gauge homotopy on point jets nor the contraction of antiholomorphic momenta defines multiplication of coincident on-shell classes.

Run `python3 -B research.py check 85`. [Recorded results](check.log).

[jets.py](jets.py) checks every free linear column in the indicated weights, with colour modules open. [route.py](route.py) uses the charged one-loop bottom block of Stage 43 with algebraic changes of representatives. It has a nonzero $1-FG$ and checks its primitive, the strict section and the normalized homotopy through order eight. The higher coefficients here come from the changes of basis. They are not eight-loop physical integrals.
