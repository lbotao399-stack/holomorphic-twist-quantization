# Stage 54. Every hatted line separately in BMHV

[Pointwise weights](NETWORK.md) · [All derivative moments](MOMENTS.md) · [Rational evaluator](cuts.py) · [Operator by line](lines.py) · [Numbers](lines.log)

## 1. Result for a chain

Use the [ordered fan of Stage 39](../stage39/dr_fan/README.md) at $n\ge1$ loops. There are $n+1$ spokes $t_j$ from the point operator and $n$ rails $u_j$ joining consecutive vertices. The positive Schwinger parameters use the same names as the lines. For the first Symanzik polynomial $U$ the share of a line $e$ at fixed fractions is
$$
 \frac1n t_e\partial_{t_e}\log U .
$$
It comes from the cut $-\hat q_e^2/q_e^2$ in the retained BMHV pairing of [Stage 42](../stage42/eft/PERIOD.md#3-every-line-cut-including-the-central-spoke). External hatted momenta are set to zero **after** taking the finite local coefficient. The statements below concern this split prescription. They do not identify individual cuts in different gauges or regulators.

For a constant input polynomial on the ordered cell $R_n$ of volume $1/((n!)^2(n+1)!)$, the averaged shares are
$$
 \boxed{\displaystyle
 \frac{\int_{R_n} t_j\partial_{t_j}\log U}{n\,\operatorname{vol}R_n}
   =\frac{1}{n+2},\qquad
 \frac{\int_{R_n} u_j\partial_{u_j}\log U}{n\,\operatorname{vol}R_n}
   =\frac{1}{n(n+2)} .}
$$
This proves the [Stage 39 numerical observation](../stage39/dr_fan/README.md#monte-carlo-shares-per-line-as-fractions-of-vol-r_n) for every $n$. It applies to the coefficient multiplying the common determinant and the ordered interaction tensors. The result changes for input derivatives.

Here is a short proof. Use $\alpha_j,\beta_j$ for the fractions of the two end momenta in the $j$th spoke. Normalize independent positive exponential variables separately on the two simplices, then order the pairs by decreasing $\alpha_j/\beta_j$. All weights are invariant under the two independent rescalings. Before normalization write each ordered pair as $(r x,r(1-x))$. Its joint measure is $r e^{-r}dr\,dx$. At the selected spoke $j$ hold $x$ fixed. In a pair to the left divide the second component by $1-x$. In a pair to the right divide the first component by $x$. Denote these variables by $X_i$. The independent unordered variables in either group have density $e^{-X_i}dX_i$ since their complementary fraction within the allowed interval is uniform. In particular their group sums have that same law as sums of independent exponentials after ordering.

By [the inverse matrix](NETWORK.md#1-a-chain),
$$
 1-t_j\partial_{t_j}\log U
 =\frac{r}{r+\sum_{\substack{i\ne j\\\mathrm{other\ spokes}}}X_i}.
$$
The numerator has the law of two exponential variables added together. By exchangeability the mean is $2/(n+2)$. The rail expression is the difference of two such fractions with the entire left group included at the preceding spoke and only that group at the next spoke. Their means are $(j+1)/(n+2)$ and $j/(n+2)$, respectively. Dividing by $n$ proves both formulas. The sum is $(n+1)/(n+2)+1/(n+2)=1$.

## 2. Derivatives and effective vertices

For the two-loop input $\alpha_0\beta_1^2\beta_2$ the five integrals in order $t_0,t_1,t_2,u_1,u_2$ are
$$
 \frac{1}{403200}(83,72,106,67,40),
 \qquad \frac{83+72+106+67+40}{403200}=\frac{23}{25200}.
$$
[MOMENTS](MOMENTS.md) computes every monomial on a chain or on a potential vertex with any number of arms. The integral includes the central Jacobian when present. Multiplying by the jet polynomials and summing the Wick tensors uses [the original operator](../stage42/eft/charge.py) including [derivatives on the potential](../stage43/derivative.py).

For example, use the three-loop $U(1)$ quartic coefficient of [Stage 42](../stage42/eft/check_charge.py) with charges $(1,2,-1,-2)$ and unit potential coefficient in the test variables. The additional neutral spectator in [lines.py](lines.py) never enters this calculation. The two derivative labels on each slot indicate counts in the two dotted directions. On the input and output
$$
 \begin{aligned}
 &(\partial_{+\dot1}\beta^0)(\partial_{+\dot2}\beta^1)\beta^2\beta^3,\\
 &(\partial_{+\dot2}\mathfrak c)
  (\partial_{+\dot2}^{\,3}\mathfrak c)
  (\partial_{+\dot1}^{\,4}\mathfrak c)
 \end{aligned}
$$
the central spoke followed by each spoke and incoming rail gives
$$
 \frac{1}{77760}(-18,-18,-6,-37,13,18,-42),
 \qquad \frac{-18-18-6-37+13+18-42}{77760}=-\frac1{864}.
$$
The removed factor is $(32\pi^2)^{-3}$. The signed entries are sums of tensor components. The underlying scalar weights on the cell are positive. For the physical conversion use [physical_row](../stage42/eft/charge.py) and the [composite map](../stage43/OPERATORS.md#3-which-composite-represents-a-holomorphic-word).

## 3. Use and replay

From `stage54`, the code for the second example is

~~~python
from functools import partial
from lines import Charge, beta, c, edges, marked

rho = {(0,i,i): q for i,q in enumerate((1,2,-1,-2))}
make = partial(Charge, {}, rho, {(0,1,2,3): 1})
word = (beta(0,1), beta(1,0,1), beta(2), beta(3))
out = (c(0,0,1), c(0,0,3), c(0,4))
shape = (1,1,1)
for line in edges(shape):
    print(line, marked(make, shape, line).act(3, word)[out])
~~~

The shape lists arm lengths in the order used by `charge.paths`. A chain is a single arm, oriented in each ordered selection before division by reversal. The central spoke is `('t',0)`. Other keys are `('t',arm,vertex)` or `('u',arm,vertex)`, counted from one. `marked` accepts a factory for a fresh `Charge` or `JetCharge`. Each call returns the contribution at the specified shape and line. A marked term by itself need not define a square-zero charge.

At repository root run `python3 stage54/check.py`. It first verifies the three preexisting output logs and then the following calculations.

| Test | What is compared |
|---|---|
| [network](network.log) | 3841 line derivatives against determinants of triangle cycle matrices through eight loops |
| [moments](moments.log) | 840 denominator cancellations, 864 changes of chart and orientation, 381 closed-form comparisons and 63 weighted sums |
| [lines](lines.log) | All output coefficients on quartic, quintic, kinetic-function and pure gauge words against the undivided operator |
