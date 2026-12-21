# Stage 66. One matter fermion among curvature inputs

[Wick calculation](JUNCTION.md) · [Raw BMHV graphs at one loop](../stage52/densities.json) · [Ghost and spinor conventions](../stage44/FRAME.md) · [Physical charge and operator map](../stage43/OPERATORS.md)

In the sterile BMHV theory in Lorenz–Feynman gauge, take the maximal $(n+1)\to 2$ symbol of the composite variation $s_n$ with $n\ge1$ and $n+1$ gauge couplings. Use the [open pole and lower insertion](../stage62/FORESTS.md#1-take-the-pole-on-open-indices). Place the [Paper I fermion](../papers/I_dr_axiomatic/sections/s09_general.tex#L61-L70) $\widetilde\psi_+{}^I$ at position $j$ of the ordered path, with $\widetilde f_{A_i}$ everywhere else. Orient from the ghost $\mathfrak c^C(b)$ to the fermion $\widetilde\psi_+{}^K(c)$, with $b,c$ the output plus momenta. Put $U_0=C$. The Lie bracket is $[t_A,t_B]=iC^E{}_{AB}t_E$.

For the polynomial $P$ of the ordered plus derivatives the contribution is
$$
\begin{aligned}
 &\frac{-2^n i^{n-j+1}g^{n+1}}{(16\pi^2)^n}
 C^{U_1}{}_{A_0 C}\cdots C^{U_j}{}_{A_{j-1} U_{j-1}}
 (t_{U_j}t_{A_{j+1}}\cdots t_{A_n})^I{}_K\\
 &\qquad{}\times(b_{+\dot a}c_+{}^{\dot a})^n
 \int_{R_n}d^n\alpha\,d^n\beta\
 P(iq_0,\ldots,iq_n)\,\mathfrak c^C(b)\widetilde\psi_+{}^K(c),
 \qquad q_i=\alpha_i b+\beta_i c .
\end{aligned}
$$
Omit the structure constants at $j=0$ and the matrices after $t_{U_j}$ at $j=n$. Integrate over positive unit simplices of length $n+1$ with decreasing $\alpha_i/\beta_i$, eliminating the last coordinate in each. Sum over every permutation of the tagged inputs. Reversing the two odd outputs costs a sign.

For $n=2$ at $P=1$ the three coefficients after removing $g^3(b_{+\dot a}c_+{}^{\dot a})^2/(16\pi^2)^2$ are
$$
 \frac{i}{6}(t_C t_{A_1} t_{A_2})^I{}_K,\qquad
 \frac16 C^U{}_{A_0 C}(t_Ut_{A_2})^I{}_K,\qquad
 -\frac i6 C^U{}_{A_0 C}C^E{}_{A_1 U}(t_E)^I{}_K .
$$

Run `python3 stage66/check.py` from the root with Python 3.13, NumPy and SymPy.

| Test | Recorded output |
|---|---|
| [Action variation and propagation](spinor.py) | [Physical cancellation and both nonzero sterile blocks](spinor.log) |
| [One-loop comparison with uncombined ghost mixing](one.py) | [24 pointwise and 4 integrated agreements](one.log) |
| [Ordinary and mixed lines ending on both right columns](chains.py) | [Symbolic through three loops, all tagged trees through three and fixed order through five](chains.log) |
| [Proper variances and parallel mergers](intervals.py) | [497 variance tests and 68 parallel mergers](intervals.log) |

The formula computes an absolute BV coefficient. Its identification with the physical $Q_n$ on invariant operators uses the [BRST projection and source inclusion](../stage43/OPERATORS.md#3-which-composite-represents-a-holomorphic-word).
