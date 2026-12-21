# Stage 64. One scalar and any number of curvature inputs in sterile BMHV

[Open trees](SCALAR.md) · [Single-loop network data](../stage52/densities.json) · [Gauge currents](../stage62/TREES.md) · [Physical transfer](../stage43/OPERATORS.md)

In the ordinary Lorenz–Feynman gauge take the massless theory with [sterile matter partners](../stage26/chiral/smodel.py). The following is the $g^{n+1}$ term without a superpotential vertex in the $(n+1)\to2$ symbol of $s_n$, $n\ge1$. The gauge group can act on the matter by any finite-dimensional unitary representation. Use the open-index pole and lower Ward insertion of [Stage 62](../stage62/FORESTS.md#1-take-the-pole-on-open-indices).

In [Paper I variables](../papers/I_dr_axiomatic/sections/s09_general.tex), the scalar $\bar\phi_I$ occupies position $j$ in the ordered path. The other $n$ inputs are the completed curvatures $\widetilde f_{A_i}$. The first output is the ghost of colour $C$ and plus momentum $b$, the other a scalar with momentum $c$. In each of the first $j$ steps use the structure constants $C^{U_{i+1}}{}_{A_i U_i}$, starting at $U_0=C$. The generators $t_A$ of the matter representation satisfy $[t_A,t_B]=i C^D{}_{AB}t_D$. With $P$ the polynomial of the ordered input derivatives, the coefficient is
$$
\begin{aligned}
 &\frac{2^n i(-i)^{n-j}g^{n+1}}{(16\pi^2)^n}
 C^{U_1}{}_{A_0 C}\cdots C^{U_j}{}_{A_{j-1} U_{j-1}}
 (t_{A_n}\cdots t_{A_{j+1}}t_{U_j})^K{}_I\\
 &\quad\times (b_{+\dot a}c_+{}^{\dot a})^n
 \int_{R_n}d^n\alpha\,d^n\beta\
 P(iq_0,\ldots,iq_n)\,\mathfrak c^C(b)\bar\phi_K(c),
 \qquad q_i=\alpha_i b+\beta_i c .
\end{aligned}
$$
For $j=0$ the structure constants are absent and the rightmost generator is $t_C$. For $j=n$ there is just one generator. The region $R_n$ is the product of positive unit simplices with the ratios $\alpha_i/\beta_i$ decreasing. Eliminate the last coordinate of each simplex. Sum over all orders of the tagged inputs keeping the ghost output first. The coefficient of $P=1$ uses volume $1/((n!)^2(n+1)!)$. The anti-Hermitian generators in the covariant derivative are $-i t_A$.

The [proof](SCALAR.md) uses the full scalar gauge vertex, both chiral Yukawa couplings and the variation of the sterile kinetic mixing. It does not require the uniqueness argument from the Ward equation. For one loop the Fourier coefficients before the common integral and $g^2/(16\pi^2)$ are $2(t_{A_1}t_C)^K{}_I$ and $2i C^U{}_{A_0 C}(t_U)^K{}_I$, in agreement with [Paper I, the two scalar rows](../papers/I_dr_axiomatic/sections/s09_general.tex#L238-L239).

Run `python3 stage64/check.py` from the repository root.

| Calculation | Recorded result |
|---|---|
| [All coefficients from the matter action](action.py) | [Spinor, sterile and scalar identities](action.log) |
| [Tree contractions with separate operator and action insertions](scalar.py) | [All positions symbolically through three loops, fixed order through five](scalar.log) |
| [Polarized proper residues](subtractions.py) | [497 interval tests and 68 parallel mergers](subtractions.log) |
| [Network order, both output labels, Fourier phase](open.py) | [12 one-loop cuts separately and 230 colour phases](open.log) |
