# Ordinary BMHV cuts as a response of the untwisted fields

[The two marks](CUT.md) · [Covariant derivatives](COVARIANT.md) · [Where to put the defect](LIFT.md) · [Code checks](check.log)

Work with [Paper I's gauge-fixed action and bracket](../papers/I_dr_axiomatic/sections/s02_axioms.tex) and its restored sourced Ward identity, a compact anomaly-free gauge theory with off-shell chiral and vector multiplets. The couplings are fixed, including finite bulk normalizations. Use the open subtraction on point insertions or a specified finite change preserving the input order in [RESPONSE §2](RESPONSE.md#2-loop-and-input-orders). Allow local effective vertices order by order in their coefficients. Gauge restoration and the [invariant ghost extension](../stage43/DESCENT.md) are needed when taking physical classes. The calculation of the ordinary cuts requires no twisted action.

## 1. What to compute

| Quantity | Formula |
|---|---|
| Strict lift of field variations, obstruction on antifields | [The free scalar test and the sourced master defect](LIFT.md) |
| $r$ touched inputs of $s_n$ | [Logarithm of a point insertion, $\ell=n+1-r$ fluctuation loops, triangular subtraction](RESPONSE.md) |
| All $n+1$ touched inputs and **any number of outputs** | [Classical forced field and both marks](CUT.md#3-the-whole-maximal-symbol-from-classical-response) |
| One fewer input | [Difference of background fluctuation determinants](CUT.md#4-remaining-input-degrees) |
| Covariant jets and noncommuting connections | [Variation of every incoming line](COVARIANT.md#2-every-derivative-on-an-incoming-letter), [operator symbol of the marked pair](RESIDUE.md) |
| Physical $Q_n$ on an invariant word | [Gauge lift and projection of the exponential](PHYSICAL.md#2-physical-insertion-without-a-choice-for-each-product), [one-loop pair](PHYSICAL.md#4-one-loop-pair-before-imposing-field-equations) |

For the maximal symbol let $\eta$ be the classical response to the local source, $X$ the original background and $\Delta_0$ the classical master defect. The bulk marking is
$$
 -\Delta_0(X+\eta)+\Delta_0(X)+D_\Phi\Delta_0(X)[\eta]
 =-\int_0^1(1-t)\,D_\Phi^2\Delta_0(X+t\eta)[\eta,\eta]\,dt .
$$
Its value and the term linear in the response have been removed by fixing the mean field. The operator mark varies the local source. Taking the physical limit of their sum still requires the lower-insertion subtraction. The bulk cut therefore starts with two response branches. The full nonlinear response comes from solving one classical equation. Identifying the source vertices restores $r-1$ momentum integrations. An expression using a classical background inverse can still contain a nonzero $n$-loop ultraviolet residue.

These formulas include all powers of the background in a given theory, without asserting that gauge covariance determines a transverse curvature tensor from its flat value. [The physical fan and potential kernels](../stage69/README.md) evaluate the leading projected degrees. [The ordered matter line](../stage58/README.md) evaluates an entire background sector. For arbitrary field content and degree the formulas above are an evaluation procedure.

## 2. Reproduce the algebra

Run `python3 -B research.py check 80`.

* [response.py](response.py) independently expands Gaussian moments about a fixed mean and compares the two Legendre equations through source degree four and two fluctuation loops. It also checks every stationary and one-determinant coefficient there. The finite test includes the actual divergence of the change of variables in one dimension. Only the dimensionally regulated application drops scaleless contact integrals.
* [gauge.py](gauge.py) uses two auxiliary pairs to test the gauge corrections. In the test $d y=\eta$, $d u=v$ and $q=\theta((x+v)\partial_x+\partial_y)$, where $\eta,u,\theta$ are odd. Simultaneously conjugate by $\exp(\hbar T)$, $T=(x+2y)\partial_x^2+\partial_v\partial_x$, placing the inverse on the left. The rigid pair and three gauge columns have coefficients $\theta(2-2x),-\theta,-\theta,4\theta$ on $(x,x)$. The answer is $-2\theta x$. The normalized lift of $\exp(px/\hbar)$ is $\exp((p x-2y p^2/(1-p))/\hbar)$ by applying $\exp(-\hbar T)\exp(\hbar x\partial_x^2)$. For the second exponential the exponent coefficient solves $\dot p=p^2$. For the first use $x+2y$ as the variable and reverse time. The contraction calculation checks the lift and the transferred charge $\theta(x\partial_x-\hbar x\partial_x^2)$ through degree seven.
* [jets.py](jets.py) compares direct ordered differentiation and the segment formula in the free associative algebra. It checks endpoint covariance through eight derivatives. Of the 1,024 terms at the last order, eight remain when the background along the ray vanishes. Setting its variation to zero would lose all eight.

These algebra tests check signs and subtractions. The physical inputs for the pole computation are the [continued inverse and radial measure](../stage52/POLE.md).
