# Stage 62. Ordinary BMHV curvature graphs at every loop order

[Component proof](TREES.md) · [Proper subtractions and integral](FORESTS.md) · [Two-loop Wick sum](../stage44/FORESTS.md) · [Physical operator transfer](../stage43/OPERATORS.md) · [Replay](check.py)

Use the ordinary Lorenz–Feynman propagators of [Stage 25](../stage25/model.py) in $d=4-2\epsilon$ and the open subtraction prescription of [Stage 44](../stage44/FORESTS.md#4-proper-forests). In pure $\mathcal N=1$ super Yang–Mills take the polarized $(n+1)\to2$ symbol of the order-$\hbar^n$ composite variation $s_n$, at $g^{n+1}$, $n\ge1$. Its inputs are arbitrary plus jets of the completed curvature. Both the vector and the antifield evaluation give the following ordered coefficient.

In [Paper I variables](../stage44/FRAME.md) let $\widetilde f$ be $f_{++}$ completed by $2i\lambda^{\ddagger-}$ with raised colour, $\mathfrak c$ the ghost. For an input-derivative polynomial $P$ and output plus momenta $b,c$, put $\epsilon(b,c)=b_{+\dot a}c_+{}^{\dot a}$. In $R_n$ take $\alpha,\beta$ in the positive unit simplices of length $n+1$ with $\alpha_i/\beta_i$ decreasing. Eliminate their last entries. On an ordered planar segment of the fundamental trace the answer is
$$
\begin{aligned}
 &g^{n+1}\left(-\frac{N}{16\pi^2}\right)^n\epsilon(b,c)^n
 \int_{R_n}d^n\alpha\,d^n\beta\
 P\big(i(\alpha_0 b+\beta_0 c),\ldots,i(\alpha_n b+\beta_n c)\big)\\
 &\hspace{22mm}\times
 \big(\mathfrak c(b)\widetilde f(c)-\widetilde f(b)\mathfrak c(c)\big).
\end{aligned}
$$
Here $N$ is the fundamental dimension. For open indices and the order of inputs $I_0,\ldots,I_n$ the $\mathfrak c^C(b)\widetilde f_D(c)$ coefficient uses
$$
 \frac{2^n g^{n+1}}{(16\pi^2)^n}
 C^{U_1}{}_{I_0 C} C^{U_2}{}_{I_1 U_1}\cdots C^D{}_{I_n U_n}
$$
in place of the planar prefactor. The $C^D{}_{IJ}$ are the structure constants. Sum over the permutations of the tagged inputs, permuting the polynomial with them. This counts each graph once with the ghost output first. The reversed term on the planar segment comes from the opposite path. The integral of $1$ is $1/((n!)^2(n+1)!)$. For all Taylor moments see [the exact moment algorithm](../stage42/eft/period.py#L13-L32).

The derivation uses the original component vertices. The matrix of the hatted quadratic polynomial at stationary plus momenta is the full cycle matrix divided by the common scale, with a minus sign. This gives a direct Wick derivation independent of the homogeneous Ward equation in [Paper I](../papers/I_dr_axiomatic/sections/s12b_fan.tex#L806-L875). The statement is a projected coefficient. To take it to the physical charge or to a different finite source basis use [the two maps](../stage43/OPERATORS.md). No equality of all unprojected graphs is required.

Run `python3 stage62/check.py` from the repository root with Python, NumPy and SymPy.

| Input to the test | Saved result |
|---|---|
| [Stage 25 slots and all six permutations at the gluon vertex](vertices.py) | [Local identities](vertices.log) |
| [Open cubic trees with a specified insertion and ghost route](trees.py) | [Arbitrary momenta through three loops, 945 distinct four-loop trees including bridges, fixed order through six loops](trees.log) |
| [Bridgeless subsets, inner variances before summing the marks](forests.py) | [Port census through six loops and individual subtractions through five](forests.log) |
| [Differentiate the stationary equations in the original resistances, polarize the entire quadratic form, contract the colour traces](network.py) | [Rational tests up to twenty loops and all input orders through five loops in colour](network.log) |
