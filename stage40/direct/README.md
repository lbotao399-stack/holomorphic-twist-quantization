# Direct check of the first open-colour discrepancy

We compare two calculations of the $Q_-$ variation of the physical output for
$(\partial_{+\dot+}\tilde f_{++1})\tilde f_{++2}$. One uses the [ghost pair](../ghost/README.md) and nilpotence. The other uses the curvature insertion in the BMHV Wick engine. Both use the finite terms in [Paper I, Sections 6–7](../../papers/I_dr_axiomatic/sections/s08_allorders.tex), without a cubic addition to the ghost pair. We also evaluate the proposed simple lift independently.

## A local test on $\mathfrak{su}(2)$

Use Paper I's $\kappa_{AB}=\delta_{AB}$ and $C_{123}=1$ with total antisymmetry. In this calculation $0,1$ on spinors denote $\dot+,\dot-$ and $\partial_0,\partial_1$ denote the corresponding $\partial_+$ derivatives. The colour indices are $1,2,3$. Take independent odd components $\zeta,\eta$ in the order $\zeta\eta$ and even values $v,f$. At the marked point take

$$
V_{+0}{}^3=v,\quad f_{++}{}^3=f,\quad
\bar\lambda_0{}^1=\zeta,\quad \bar\lambda_1{}^2=\eta,
\quad \nabla_+ f_{++}=\nabla_+\bar\lambda=0
$$

with all other undifferentiated components zero. To realize the required jets introduce local Taylor coordinates with $\partial_a x_b=\delta_{ab}$. Take the only nonzero connection to be $V_{+0}{}^3=v-x_1 f$. In the adjoint colour basis $e_1,e_2,e_3$, with $(\operatorname{ad}_3)^A{}_B=C^A{}_{3B}$, take

$$
\bar\lambda_0=\exp(-g x_0 v\,\operatorname{ad}_3)e_1\zeta,\qquad
\bar\lambda_1=\exp[-g x_0(v-x_1 f)\operatorname{ad}_3]e_2\eta .
$$

Then $\nabla_{+0}\bar\lambda_1=\nabla_{+1}\bar\lambda_0=0$ as power series. Every derivative of the divergence vanishes. The curvature is constant in colour $3$, so all its positive covariant derivatives vanish. The nonzero first derivatives of the gaugino at the point are $\partial_0\bar\lambda_0{}^2=-g v\zeta$ and $\partial_0\bar\lambda_1{}^1=g v\eta$. In the table and equations below extract the common factor $g^4vf\zeta\eta/(16\pi^2)$ from the **variation**. This is a test in the projected image quotient, not a gauge-invariant matrix element.

## Mixed-row route

Use $T$ and $T_{\dot b}$ from [equation (1)](../README.md). At this point $C^3{}_{12}=1$, $C^3{}_{21}=-1$ and $\partial_0 f_{++}=0$. The right side of (1) is

$$
gf\big(-\partial_0 T^2{}_2+T_{\dot+}{}^2{}_2+T_{\dot+}{}^1{}_1\big).
$$

In units $g^3v\zeta\eta/(16\pi^2)$ the first derivative is $4(1+1)=8$. The two quadratic differentiated rows give $4/3+8/3-4=0$ and $-4/3-8/3+0=-4$. The last term of the first row uses $(\partial_0\bar\lambda_1{}^1)\bar\lambda_0{}^1=gv\eta\zeta=-gv\zeta\eta$. For the cubic terms the chains of the ghost calculation evaluate as follows.

| Mixed indices | $[123]$ | $[213]$ | $[312]$ | $[321]$ | $[132]$ | $[231]$ | Cubic sum |
|---|---:|---:|---:|---:|---:|---:|---:|
| $1,1$ | 0 | 1 | −1 | 0 | 0 | 0 | $-1/3$ |
| $2,2$ | −1 | 0 | 0 | 1 | 0 | 0 | $1/3$ |

The dotted contraction of two odd gauginos is symmetric in their colours. The two cubic sums cancel. The total is

$$
-8+0-4-1/3+1/3=-12 .
$$

For the raw two-site part use the ghost graphs before the finite pair change. The undifferentiated coefficient is $2$ in place of $4$ and the first derivative coefficients are $(2/3,4/3,0)$. Thus the raw variation is $-4+2-2=-4$. The finite pair change contributes $-4+(2-4)-2=-8$. One-site terms are already removed since $s'_1\tilde f_{++}=0$.

## Direct curvature route

[check.py](check.py) evaluates the original [quadratic](../../stage38/deriv_g3/out/g2_0_-.json) and [cubic](../../stage38/deriv_g3/out/g3_0_-.json) Wick sums. [probe.py](probe.py) computes the missing order-$g^4$ component directly from the differentiated insertion of [Stage 38](../../stage38/deriv_g3/lib38.py), keeping its nonlinear curvature and hat-gluon defect. No mixed pair is used to obtain the raw number. The graph families use the common [Stage 25 engine](../../stage25/bmhv.py).

For the two-site $\bar\lambda V^j$ row a bulk insertion $\Delta_{\rm SUSY}$ would have to supply the external gaugino and join two internal fermion lines. With the only external fermion already used, no ordinary vertex can change an internal gaugino into a gluon. The two curvature slots carry gluons, so the ring cannot close. Ghost loops likewise have no transition at the insertion. On the operator cut with the gaugino internal at the defect the adjacent vertex on that side must be a gaugino–gluon vertex. If the defect supplies the external gaugino only gluon vertices remain.

The three orders combine in the same $g^4$ coefficient because the test jets depend on $g$. For example, at the origin

$$
\partial_0^n\partial_1^m\bar\lambda_1
=(-g)^n(-f)^m\frac{n!}{(n-m)!}\,v^{n-m}(\operatorname{ad}_3)^ne_2\eta
\quad (0\le m\le n),
$$

and the jet is zero for $m>n$. For $\bar\lambda_0$ only $m=0$ contributes. The code varies each $V$ leg by $-2\bar\lambda$, with the minus from moving through the odd leg to its left, and extracts the coefficient of $\zeta\eta$. The Stage 38 differentiated amplitudes include all permutations of their labelled gluons, so the lower-order check divides by $(k-1)!$ for the $g^k$ row. The conversion factor for two curvature insertions is $1/(i/2)^2=-4$.

At $g^4$ the three labelled gluon slots are occupied by the variation, the constant connection and its first derivative. The six assignments exhaust the factorial, so there is no further $1/6$. Only $\partial_1 V_{+0}{}^3=-f$ can carry a derivative at this order. The [stored data](probe.json) contain the two fermion assignments by ordered vertex components. In the angular average the largest radial denominator is $4\cdot6\cdot8\cdot10$ because a five-line graph at Taylor degree one can acquire one extra inverse square. Clearing these factors and checking dyadic integrality at extraction avoids fitting colour coefficients. The underlying tensor contractions still use complex arrays. This tests a second channel of the same regularization and engine.

| Raw two-site contribution | Coefficient |
|---|---:|
| $g^2$, two gaugino–gluon vertices | $7/3$ |
| $g^2$, gaugino–gluon and three-gluon, both orders | $9/4+9/4$ |
| $g^3$, two bulk vertices, including the quartic vertex and insertion nonlinearities | $-8-2(2/3)-2(5/6)$ |
| $g^3$, three bulk vertices | $1-2(5/12)+2(3/2)$ |
| $g^4$, pentagons, 54 nonzero groups | $-5/6$ |
| $g^4$, boxes, 26 nonzero groups | $-13/6$ |

$$
\begin{aligned}
g^2 &: 7/3+9/4+9/4=41/6,\\
g^3 &: -8-4/3-5/3+1-5/6+3=-47/6,\\
g^4 &: -5/6-13/6=-3,\\
\text{raw} &: 41/6-47/6-3=-4,\qquad
\text{with the finite pair term}:\ -4-8=-12 .
\end{aligned}
$$

## Why the uncorrected extrapolation fails

The projected variation of the symmetrized one-derivative lift vanishes here. Each term contains $\nabla_+ f_{++}$, $\nabla_+\bar\lambda$ or $\nabla_+\nabla_+ f_{++}$, also after varying the connections. For the connection subtraction only $+gv Q_- K_{22}$ survives. The colour factor of $(\nabla_{+\dot a} f_{++})^1\bar\lambda^{\dot a1}$ in $K_{22}$ is $2(C_{213}C_{321}+C_{213}C_{321})=4$. Therefore

$$
gv Q_- K_{22}
=\frac{g^3v}{16\pi^2}\,4(-2g) C^1{}_{23}f\,\bar\lambda_{\dot a}{}^2\bar\lambda^{\dot a1}
=-\frac{8g^4vf\zeta\eta}{16\pi^2}.
$$

The candidate minus the BMHV result has variation $(-8)-(-12)=4$ in the extracted units. An exact difference would have zero variation on these jets. Equation (3) of the [main note](../README.md) supplies the correction in this prescription. The change of finite mixed pair described there leaves the closed colour result unchanged.

## Replay

```sh
python stage40/direct/check.py
OPENBLAS_NUM_THREADS=1 python stage40/direct/probe.py
OPENBLAS_NUM_THREADS=1 python stage40/direct/three_gauginos.py
```

The first command checks the stored raw data. The second replays the quartic coefficient. The third is a separate numerical check of a possible channel outside the single-$arlambda$ calculation. With $Delta_{m can}-2J_L=3/2$ for the physical output, $lambda_+$ has weight $1/2$ and three copies cannot be excluded by this weight alone. At one input derivative there is room for either one derivative with $lambda_+^3$ or one gluon with $lambda_+^3$. The off-shell Stage 36 reader finds zero surviving rows from both cuts in both tests, and in the undifferentiated control. This last check uses the reader's numerical zero threshold. It is separate from the proof in the projected sector.
