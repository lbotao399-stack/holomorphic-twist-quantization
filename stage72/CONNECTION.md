# Reinsert the connection

[Graphs](connection.py) · [First component](vf0.json) · [Second component](vf1.json) · [Polynomial check](covariant.py)

The [Stage 38 open question](../stage38/deriv_g3/README.md) concerns a product of three fields. At one loop a one-particle-irreducible graph with one marked local vertex has two internal half-edges at that vertex. Indeed deleting bridges leaves a cycle. In the connection insertion $g[V_{\dot b},\widetilde f]\,\widetilde f$, one of the three factors is a spectator if two distinct factors are hit. Thus the extra pair computation is $V_{\dot b}\widetilde f$. Here $\widetilde f$ is the [antifield-completed curvature](../papers/I_dr_axiomatic/sections/s03_definitions.tex#L175-L179). Project to zero antifields after the variation.

## 1. The seven entries

Use [the field and colour conventions](README.md#1-fix-the-two-field-answer-first) of the curvature calculation. The $V$ insertion has no hatted defect. Before the finite source change, the two insertions to compute are
$$
 V_{\dot b}\mathfrak E_\sharp(\mathfrak f),\qquad
 \Delta_0\otimes V_{\dot b}\mathfrak f .
$$
Use all ordered sequences of total coupling degree two including the order already in the insertion. Leg 0 is the gaugino and leg 1 the vector. Each label in the first column is a vertex list in [the engine](../stage25/model.py). The two possible orders in each row give the **same** displayed amplitude per order. The entries below already include the factor $i/2$ converting the second input to curvature-pair units. In the colour $c_4$ the first slot carries $V$ and the second $\bar\lambda$. The undifferentiated gaugino components below are $\bar\lambda_{\dot b}$. For the first three derivative structures use
$$
 \alpha=(\partial_{\dot b}V_{\dot a})\bar\lambda^{\dot a},\quad
 \beta=V_{\dot a}\partial_{\dot b}\bar\lambda^{\dot a},\quad
 \gamma=(\partial_{\dot a}V^{\dot a})\bar\lambda_{\dot b}.
$$
With $E_{\rm lin}=\partial_{\dot a}\bar\lambda^{\dot a}$, the two-site contributions at this order are

| Internal vertices | Number | Colour | Amplitude per order |
|---|---:|---|---|
| `gg_bar,gg_bar` | 2 | $c_5$ | $-\gamma/4$ |
| `gg_bar,3g_bbb` | 2 | $c_4$ | $-\alpha/24-\beta/24-5\gamma/24-V_{\dot b}E_{\rm lin}/24$ |
| `gg_hat,3g_bhb` | 2 | $c_4$ | $-\alpha/24-\gamma/24-V_{\dot b}E_{\rm lin}/12$ |

The seventh entry has the external vector on the insertion, both internal half-edges on $\mathfrak E_\sharp(\mathfrak f)$ and the vertex `gg_hat`. It is the one-site tensor $\kappa_{AD}F_{B}{}^{ij}F_{Cij}$ multiplying $V_{\dot b}^{D}E_{\rm lin}^{C}/2$ in these units. The double insertion vanishes in these channels. The one-field and the external-ghost tables are empty.

## 2. Fix the finite pair

Denote the connected two-site variation by $D$ as in the [curvature calculation](README.md). The first slot here is $V_{\dot b}$. Summing the six terms gives
$$
 \tfrac i2 D(V_{\dot b},\mathfrak f)
 =c_4\left[-\tfrac16\alpha-\tfrac1{12}\beta-\tfrac12\gamma
                 -\tfrac14 V_{\dot b}E_{\rm lin}\right]-\tfrac12 c_5[\gamma].
$$
Square brackets after a colour tensor indicate the two ordered fields inside it. In the manuscript ghost convention $s_0 V_{\dot b}=-\partial_{\dot b}c-2\bar\lambda_{\dot b}+g[c,V_{\dot b}]$. For the finite pairs below include the factor $-1/4$ on the manuscript source change, as for two curvatures. The total derivative rule fixes the $(\partial c,\widetilde f)$ pair to
$$
 \tfrac14\partial_{\dot b}P-Z
 =c_4\left[\tfrac16\alpha+\tfrac1{12}\beta-\tfrac12\gamma\right].
$$
Take the $(V,\widetilde f)$ finite pair zero. Since $s_1'=s_1+s_0\delta_1-\delta_1s_0$, the remaining $(\bar\lambda_{\dot b},\widetilde f)$ pair enters with coefficient $+2$. Choose its two-field part to be
$$
 c_4\left[\tfrac12\gamma+\tfrac18 V_{\dot b}E_{\rm lin}\right]
 +\tfrac14 c_5[\gamma].
$$
The three displayed terms with coefficients $1,1,2$ now sum to zero before imposing $E=0$.

The $V$ spectator on the other two factors gives the rotation of the zero-jet lift, modulo completed equations of motion. It cancels the [negative rotation](README.md#3-reconstruct-the-full-residual) on the differentiated index. This proves the covariant pair formula through $g^3$ in this projection. Higher powers require the cubic finite pairs. The same choice of the two-field pair is used on both open colours.
