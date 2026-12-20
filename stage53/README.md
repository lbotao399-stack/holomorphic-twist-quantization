# Stage 53. The exceptional seventh power in four-dimensional supergravity

[Physical action](../stage50/PHYSICAL.md) · [BMHV graphs](../stage50/FANS.md) · [Classical classes and first differential](../stage50/PAGES.md) · [Lifting calculation](LIFT.md) · [Rational certificate](#2-exact-matrix-test)

## 1. Classification

Work in the matched, formal, flat point complex of [pure old minimal supergravity](../stage50/README.md), with local supersymmetry shifted by the constant chiral ghost. Use the odd vector ghost $c$, log volume $h$, one-form density $b$ and odd density $n$ of [the parent equations](../stage50/PARENT.md#1-explicit-holomorphic-theory). The two derivatives are the plus derivatives. Of the classical classes
$$
 \mathcal O_k=c^{\dot1}c^{\dot2}n\, e^{-2kh}
 \big(\partial_{\dot1} b_{\dot2}-\partial_{\dot2} b_{\dot1}
       -(\partial_{\dot1}h)b_{\dot2}+(\partial_{\dot2}h)b_{\dot1}\big)^k,
 \qquad k\in\mathbb Z_{\ge0},
$$
**only $k=0$ has a quantum lift**.

| Power | Decisive coefficient in the insertion differential |
|---|---|
| $0$ | [Chern–Simons primitive and all-order cycle](../stage50/PAGES.md#5-the-all-order-class-at-power-zero) |
| $k>0,\ k\ne7$ | [Nonzero first differential](../stage50/PAGES.md#2-first-differential) |
| $7$ | First differential zero. Second differential below |

Let $d_2$ be the coefficient of $\hbar^2$ after correcting through first order and passing to the second page. Use the symmetric Weyl spinor $X$, the odd gravitino curvature $\bar W$ and the Planck mass $M_{\rm Pl}$ with the normalization of [Stage 50](../stage50/PHYSICAL.md#2-a-source-coefficient-that-needs-checking). The repeated plus labels indicate fixed spinor components. The plus covariant derivatives $D_{+\dot\alpha}$ act on $X_{++++}$ as symmetric jets in the reduced complex. Raise dotted slots with $\varepsilon^{\dot1\dot2}=1$. The result is
$$
\begin{aligned}
 d_2[\mathcal O_7]
 &=\frac{105}{512(16\pi^2 M_{\rm Pl}^2)^2}
 \Big[c^{\dot1}c^{\dot2}X_{++++}^{\,4}\Big(
   (D_{+\dot\alpha}D_{+\dot\beta}X_{++++}
                 \bar W_{\dot1}{}^{\dot\alpha\dot\beta})
   (D_{+\dot\gamma}D_{+\dot\delta}X_{++++}
                 \bar W_{\dot2}{}^{\dot\gamma\dot\delta})\\
 &\hspace{37mm}
   +\tfrac14(D_{+\dot\alpha}D_{+\dot\beta}X_{++++})
             (D_+{}^{\dot\alpha}D_+{}^{\dot\beta}X_{++++})
             \bar W_{\dot\gamma\dot\delta\dot\eta}
             \bar W^{\dot\gamma\dot\delta\dot\eta}
       \Big)\Big]\ne0 .
\end{aligned}
$$
The two odd factors occur in the displayed order. This is an obstruction on the shifted complex. The original gauge theory has local supersymmetry, as in [the physical source map](../stage50/QUANTUM.md#4-composite-operators-in-every-degree).

For the component calculation let $F_{ij}$ be the jet with $i,j$ derivatives of the single component $F_{\dot1\dot2}=-X_{++++}/2$. In this notation $F_{00}$ is that component. Use $H_{ij}$ for the same derivatives of the odd Hamiltonian, with $c^{\dot1}=H_{01},c^{\dot2}=-H_{10}$. Its rank-three jet is $2i\bar W$ by [the jet map](../stage50/JETS.md#3-every-nonlinear-coefficient). The eight-term target in [certificate.py](certificate.py) is
$$
\begin{aligned}
 T={}&-c^{\dot1}c^{\dot2}F_{00}^{4}\Big(
 (F_{02}H_{30}-2F_{11}H_{21}+F_{20}H_{12})
 (F_{02}H_{21}-2F_{11}H_{12}+F_{20}H_{03})\\
 &\hspace{33mm}+(F_{20}F_{02}-F_{11}^2)
 (H_{30}H_{03}-3H_{21}H_{12})\Big).
\end{aligned}
$$
A symmetric Hessian contracted with itself gives twice its determinant, and the contracted odd cubic gives twice $H_{30}H_{03}-3H_{21}H_{12}$. Thus $T$ is the displayed physical word divided by $16$, since $-(-1/2)^6(2i)^2=1/16$. The code contracts all component indices a second way.

## 2. Exact matrix test

Take $s_L$ in this calculation with $(16\pi^2 M_{\rm Pl}^2)^{-L}$ removed, as in [the graph code](../stage50/fans.py). For a first correction $-P$ the two equations are
$$
 s_0P=s_1\mathcal O_7,\qquad
 z=\pi\big(s_2\mathcal O_7-s_1P\big),
$$
where $\pi$ eliminates the classical pairs. [LIFT](LIFT.md) constructs the two vectors $z$ without discarding the pair dependence of $P$.

On the quotient the remaining ghost $\widetilde C_+{}^-$ is written `n00`. Its variation is $c^{\dot1}c^{\dot2}F_{00}$. Its degree, dimension and dual count are $(1,0,1)$. Those triples on $H_{ij}$ and $F_{ij}$ are $(1,i+j-2,0)$ and $(0,i+j+2,1)$. At order $L$ the dual count is $8-L$ and dimension $14+2L$ by the graph rule. At degree $g$, subtracting twice the dual count gives
$$
 \sum_{\substack{\text{jet occurrences}\\ H,F}} (i+j) = 2g+4(L-1).
$$
Here the undifferentiated ghost has zero derivative labels. The two label totals are equal at dotted Cartan weight zero. A boundary of weight zero can always be tested there. In fact the graded commutator of the reduced $s_0$ with the left derivative in $H_{11}$ is the difference of the two label totals, up to sign. Directly from $s_0H_{ij}=(H_{01}H_{10})_{ij}$ and $s_0F_{ij}=(H_{01}F_{10}-H_{10}F_{01})_{ij}$ its eigenvalue is $i-j$ on both jet types and zero on the residual ghost. Thus every nonzero weight contracts.

* At $L=-1,g=2$ the sum is $-4$. No incoming first differential hits the initial class.
* At $L=1,g=3$ there are $86$ monomials. The incoming rank is $22$, the outgoing rank $64$. Thus there is no first-order choice in classical cohomology. Changing $P$ by $s_0$ of a word changes $z$ by a boundary since $s_0s_1+s_1s_0=0$. This also excludes an incoming first differential on the target.
* At $L=2$ take every monomial with six duals and totals $(g+2,g+2)$. Allow all derivatives and use no integration by parts. The order-two square and $s_0P=s_1\mathcal O_7$ imply $s_0z=0$. The next square gives $s_1(s_2\mathcal O_7-s_1P)=s_0(s_2P-s_3\mathcal O_7)$, so the target is in the kernel of the first differential.

[quotient.py](quotient.py) gives the binomial matrix by the two displayed jet variations and the left graded product rule. Denote its degree-three matrix here by $D$. [certificate.py](certificate.py) compares all its columns against the repeated-derivative implementation and verifies the following identities over the rationals for each lift,
$$
 fD=0,\qquad fz=1,\qquad fT=\frac{32}{105},
 \qquad z-\frac{105}{32}T=D\,u .
$$
The exact coefficients of $f$ are in [row.json](row.json). Each entry is a sorted monomial of triples `[field,i,j]` followed by a rational string. Odd generators are in increasing lexicographic order. The two right primitives $u$ have $957$ and $1196$ terms. They are generated from the graph calculation, then differentiated to check the equation. The left functional has $635$ entries. No reduction modulo a prime is used for any of these equalities.

For completeness [rank.py](rank.py) computes lower bounds on rational ranks by nonzero pivots modulo the prime $1009$.

| Degree | Dimension | Outgoing rank at least | Cohomology dimension at most |
|---:|---:|---:|---:|
|0|9|9|0|
|1|108|99|0|
|2|633|534|0|
|3|2240|1706|0|
|4|5262|3555|1|

Since $s_0^2=0$ and $T$ is a cycle with $fT\ne0$, all listed bounds are equalities. In particular the target space at classical degree four in these weights has dimension one. The rational identity gives the second differential, with the two removed Planck factors restored in §1.

## 3. Replay

Run `python3 stage53/check.py` at the repository root. Python 3.13 was used. The replay checks the coordinate change, both graph lifts, both rational decompositions, the stored row and the rank bounds. [Coordinate log](paired.log) · [Two lifts](exception.log) · [Rational identities](certificate.log) · [Minor ranks](rank.log).
