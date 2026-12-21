# One background equation for the linked diagrams

[Cut in the gauge family](CUT.md) · [Eliminating fields](PUSH.md) · [Direct Wick check](gaussian.py)

Use $+I^B/\hbar$ and the signed action and operator counterterms of [Stage 81](../stage81/README.md). On a smooth finite heat interval let $P$ be the Wick line. It can be degenerate and may have differential form coefficients. Sources are on the right. Multiply odd directions by odd test parameters so that each perturbation is even. Primes denote derivatives in the background fields, with the background first in a Hessian pairing. For the graded trace $\operatorname{STr}$ use the trace on even slots minus that on odd slots. In these conventions $\operatorname{STr}(P I'')/2=\partial_P I$. All transpose operations below are graded and include integration by parts.

## 1. The unmarked and the marked functional

Put $I^B=I_0+\hbar I_1^B+\cdots$ and $W=\hbar\log(e^{\hbar\partial_P}e^{I^B/\hbar})$. For an external field $x$ solve in interaction order
$$
 y=x+P I_0'(y),\qquad V=I_0''(y),\qquad
 G=(1-PV)^{-1}P=P(1-VP)^{-1}.
$$
The rooted tree ends either on an external field or on an edge and the derivative of one vertex. These are the two summands of $y$. Additional bivalent insertions with their remaining legs evaluated on $y$ give $G$. A tree with a distinguished vertex contributes $I_0(y)$ and one with a distinguished edge contributes $\langle I_0'(y),P I_0'(y)\rangle/2$. Their difference counts each unrooted tree once. A connected graph of loop degree one has either one loop-labelled vertex on a tree or a unique cycle. Between successive edges of that cycle place $V$ with the remaining trees already attached. Dividing the pointed oriented cycle by its $2m$ choices of origin and direction at length $m$ also gives the tadpole and double-edge factors. Thus
$$
\begin{aligned}
 W_0(x)&=I_0(y)-\tfrac12\langle I_0'(y),P I_0'(y)\rangle,\\
 W_1(x)&=I_1^B(y)-\tfrac12\operatorname{STr}\log(1-PV).
\end{aligned}                                                        \tag{1}
$$
The logarithm means its formal series. The sign of a closed odd slot is the Koszul sign of returning it through the trace.

For the coefficient $\mathcal O_0+\hbar\mathcal O_1^B$ of one right test in $I^B$, varying the tree equation gives $\delta y=G\mathcal O_0'(y)$. Hence
$$
\boxed{\begin{aligned}
 \mathcal O[L]_0(x)&=\mathcal O_0(y),\\
 \mathcal O[L]_1(x)&=\mathcal O_1^B(y)
  +\tfrac12\operatorname{STr}(G\mathcal O_0''(y))\\
 &\quad+\left\langle\mathcal O_0'(y),
 G\left((I_1^B)'(y)+\tfrac12\operatorname{STr}(G I_0'''(y))\right)\right\rangle .
\end{aligned}}                                                        \tag{2}
$$
The third derivative in the last line leaves one covector slot free. The first term includes the operator counterterm, the second opens two slots on the operator, the third one. An action counterterm on a tree is part of the third term. The vacuum factor has cancelled by the logarithm. The formulas at positive cutoff give the regularized effective insertion. The renormalized one is their joint limit.

## 2. Where one may replace a background by its limit

Let $C_\varepsilon(I_0)$ be the signed one-loop subtraction. It includes prescribed finite terms in this paragraph. At fixed field argument $y$ put
$$
 R_\varepsilon(y)=C_\varepsilon(I_0)(y)
      -\tfrac12\operatorname{STr}\log(1-P I_0''(y)).
$$
With **all open arguments** the renormalized one-loop amplitude converges on smooth tests. Equation (1) evaluated at $x=y-P I_0'(y)$ shows that $R_\varepsilon$ also converges with all field derivatives. Indeed the inverse substitution has no loop. At fixed perturbative order each of its kernels maps smooth inputs with compact vertices continuously to smooth inputs, uniformly at the short endpoint. This follows by commuting spacetime derivatives to those inputs in the heat convolution. Its limit exists even for contact lines. Distributional convergence gives uniform bounds on bounded sets of those tests by uniform boundedness. One can also polarize the external fields before the substitution.

If $y_\varepsilon\to y$ with all derivatives there, the full $R_\varepsilon(y_\varepsilon)$ has the same limit as $R_\varepsilon(y)$. This statement is used **after** combining the counterterm and the complete ring. It does not permit that replacement in an individual factor of the trace. For $P=P_H+A_\varepsilon$ the same assertion follows from the smooth long-tail projection of [Stage 81 §1](../stage81/README.md#1-the-same-edge-at-the-two-ends-of-a-heat-interval), on the full space before the final projection. For the gauge family use the component of form degree zero or one of the same estimate.
