# Individual line weights

[Integral](MOMENTS.md) · [Cycle determinant check](network.py) · [Output](network.log)

Use $t_e$ for a resistance of either type, with $u_j$ reserved for rails. Ground the point operator. The incidence column of an edge $e$ with the grounded row omitted is $B_e$. Let $L$ be the grounded conductance matrix and $G=L^{-1}$. By [the determinant identity](../stage42/eft/PERIOD.md#2-inverse-and-jacobian),
$$
 L=\sum_{\substack{e\\\mathrm{lines}}}\frac{B_e B_e^{\mathsf T}}{t_e},
 \qquad U=\left(\prod_{\substack{e\\\mathrm{lines}}}t_e\right)\det L,\qquad
 t_e\partial_{t_e}\log U=1-\frac{B_e^{\mathsf T}G B_e}{t_e}.
$$
Here $\partial_{t_e}L=-B_e B_e^{\mathsf T}/t_e^2$. All derivatives precede the choice of overall scale.

## 1. A chain

Number the vertices $0,\dots,n$. Put the endpoint-to-endpoint transfer resistance equal to one. With decreasing $\alpha_j/\beta_j$, the common fractions and physical resistances of [Stage 39](../stage39/dr_fan/wsym.py) obey
$$
\begin{aligned}
 a_j&=\sum_{\substack{j\le k\le n\\\mathrm{spokes}}}\alpha_k,
 &b_j&=\sum_{\substack{0\le k<j\\\mathrm{spokes}}}\beta_k,
 &\nu_j&=a_j\beta_j+b_j\alpha_j,\\
 t_j&=\frac1{\nu_j},
 &u_j&=\frac{\alpha_{j-1}\beta_j-\alpha_j\beta_{j-1}}{\nu_{j-1}\nu_j}
 \quad(1\le j\le n).
\end{aligned}
$$
In particular $\nu_0=\beta_0,\ \nu_n=\alpha_n$. The endpoint columns of $G$ are $t_i\alpha_i$ and $t_i\beta_i$, since a spoke current is its potential divided by $t_i$. For $i\le j$,
$$
 G_{ij}=(t_i\beta_i)(t_j\alpha_j).
$$
Indeed to the left of $j$ the column with unit source at $j$ obeys the same homogeneous recursion and left boundary equation as the last column. Its initial value is $G_{0j}=t_j\alpha_j$, and $G_{0n}=1$. This determines it through $j$. The case $j=0$ follows directly.

The two diagonal entries give the spoke weights and the neighboring principal block gives the rail weight,
$$
\begin{aligned}
 t_j\partial_{t_j}\log U&=1-\beta_j\,\frac{\alpha_j}{\nu_j},\\
 u_j\partial_{u_j}\log U
 &=1-\frac{t_{j-1}^2\alpha_{j-1}\beta_{j-1}
     +t_j^2\alpha_j\beta_j-2t_{j-1}t_j\beta_{j-1}\alpha_j}{u_j}\\
 &=b_j\left(\frac{\alpha_{j-1}}{\nu_{j-1}}-\frac{\alpha_j}{\nu_j}\right).
\end{aligned}
$$
For the last equality use $\nu_{j-1}=a_j\beta_{j-1}+b_j\alpha_{j-1}$ and $\nu_j=a_j\beta_j+b_j\alpha_j$. In the first term on the final line $b_j$ contains the selected $\beta_{j-1}$, whereas it excludes $\beta_j$ in the second.

## 2. A potential with several arms

Fix arm $i$ of length $m=\ell_i$ and suppress $i$ on its variables. Use [the arm coordinates](../stage42/eft/PERIOD.md#1-the-variables). Thus $b_j=\beta_0+\beta_1+\cdots+\beta_{j-1}$, $a_j$ sums the $\alpha$'s on this arm from $j$ to its tip, and $\alpha_0$ is shared by **all** arms. Set $\tau=1$. The central potential at unit injection there is one. Its spoke current is $\alpha_0$, and the central spoke weight is $1-\alpha_0$.

For a marked line strictly on the arm eliminate the other vertices by the Schur complement of $L$ outside the centre and that arm. The eliminated branches change only the central diagonal. At central potential one their current, including the central spoke, is $1-a_1$. The reduced chain therefore has a single central resistance $1/(1-a_1)$. Its two endpoint injections give the following effective chain fractions, in order from the centre,
$$
 \begin{array}{c|cc}
 &\text{first injection}&\text{second injection}\\ \hline
 0 & 1-a_1&\beta_0(1-a_1)\\
 j>0 & \alpha_j&\beta_j+\beta_0\alpha_j .
 \end{array}
$$
For the second injection first ground the centre. Current $\beta_0$ reaches it. Releasing it adds that multiple of the first injection. Thus the two columns follow by superposition. The new chain has the same $a_j$, $b_j-\beta_0a_j$ in place of $b_j$, and unchanged $\nu_j$ at $j>0$. Its overall scale changes by $\beta_0$, which leaves the resistance ratios in the weights unchanged. The inverse of the Schur complement is the restricted $G$, so the formulas apply to each original arm edge,
$$
\begin{aligned}
 t_j\partial_{t_j}\log U
 &=1-(\beta_j+\beta_0\alpha_j)\frac{\alpha_j}{\nu_j},
 \\
 u_j\partial_{u_j}\log U
 &=(b_j-\beta_0a_j)
   \left(\frac{\alpha_{j-1}}{\nu_{j-1}}-\frac{\alpha_j}{\nu_j}\right).
\end{aligned}
$$
In the rail formula at $j=1$ the first ratio is $1/\beta_0$ from the effective chain. Its multiplication by $b_1-\beta_0a_1$ gives $1-a_1$.

In [network.py](network.py) the determinant is computed on the **full** graph, taking one triangle cycle per rail. Its first Symanzik polynomial is affine in each resistance by the rank-one determinant formula. Hence $U(2t_e)/U(t_e)-1$ with all other entries fixed is precisely the desired weight. The test makes no elimination of the other arms.
