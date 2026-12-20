# Heat-kernel calculation on the two gauge intervals

[Component action](../stage23/manuscript_cubic.py) · [Two gauge intervals](../stage24/feynman_paths.py) · [Family identity in Paper III](../papers/III_twist_axiomatic/sections/s04_twistmap.tex#L376-L413) · [Complete cubic example](CUBIC.md) · [All-loop example](PARALLEL.md)

## 1. Which marked lines compute transport?

Use the Stage 23 sign with interaction in the exponent $+I/\hbar$ and its free differential $M$ on linear functions. On an ordered pair $x(q),y(-q)$ the matrix $K$ of the physical BV Laplacian pairs a field of parity $p$ with its dual by $(-1)^{p+1}$ in either order. This is minus the Laplacian of the legacy polynomial code. Write $K_\ell=e^{-\ell q^2}K$. Let $G_t$ be the gauge-fixing operator. Use a fresh unit parameter $t$ on each of the intervals of [Stage 24](../stage24/report/paths.tex#L38-L62), with the following order
$$
 G_t=H+A_0+(1-t)X,\qquad
 G_t=H+(1-t)A_0+t A_h .
$$
Here $H=\Pi G_0\Pi$, $X$ is the sum of the two mixed blocks, $A_0=(1-\Pi)G_0(1-\Pi)$ and $A_h=q^2 h$ from the free contraction $(\Pi,h)$. The final deletion of $A_h$ is a different operation, treated in [Stage 42](../stage42/split/README.md).

Write $P_t,B_t$ for the ordinary and one-form line kernels, and $R_t$ for the boundary in the family heat kernel. With $\dot G_t=\partial_t G_t$ and infinitesimal $dt$ on the left, the four line evaluations are
$$
\begin{aligned}
 P_t(x,y)&=-K(G_t x,y)\int_\varepsilon^L e^{-\ell q^2}\,d\ell,\\
 B_t(x,y)&=K(G_t\dot G_t x,y)\int_\varepsilon^L \ell e^{-\ell q^2}\,d\ell,\\
 -R_t(\ell)(x,y)&=\ell K(\dot G_t x,y)e^{-\ell q^2},\\
 \widetilde P&=P_t+dt\, B_t,\qquad
 \widetilde K_\ell=K_\ell-dt\,R_t(\ell).
\end{aligned}
$$
$B_t$ is $P'_t$ in Paper III. The first sign comes from the action on *functions* in [the Wick operator](../stage23/manuscript_cubic.py#L215-L233). The two kernels containing $dt$ have different parity before multiplication by $dt$. Square-zero $dt$ permits a single insertion. In particular a change of the propagator $\partial_t P_t$ alone has the wrong parity for $B_t$.

Let $\partial_P$ denote contraction using the indicated matrix, with the Koszul sign for bringing the selected slot pair to the left. A check on quadratic monomials suffices because the commutators are constant second-order operators. With the heat factors suppressed, the identities needed are
$$
\begin{aligned}
 K(Mx,y)+(-1)^{|x|}K(x,My)&=0,\\
 [M,G_t\dot G_t]&=q^2\dot G_t,\qquad [M,G_t]=q^2,\qquad G_t^2=0,\\
 [M,\partial_{P_t}]&=\Delta_{K_\varepsilon}-\Delta_{K_L},\\
 [M,\partial_{B_t}]&=\partial_{\partial_t P_t}+
    \partial_{R_t(\varepsilon)}-\partial_{R_t(L)} .
\end{aligned}
$$
The first bracket on the second line is ordinary, the next one graded. For the last line use
$$
 \int_\varepsilon^L \ell q^2 e^{-\ell q^2}\,d\ell
 =\int_\varepsilon^L e^{-\ell q^2}\,d\ell+
 \varepsilon e^{-\varepsilon q^2}-L e^{-Lq^2}.
$$
This proves $[M+dt\,\partial_t,\partial_{\widetilde P}]=\Delta_{\widetilde K_\varepsilon}-\Delta_{\widetilde K_L}$. [lines.py](lines.py) checks every entry, including both directions of each line and all 40 BV coordinates, symbolically in the momentum and parameter. On the second interval the matter derivative is zero. The vector one-form line has 16 nonzero ordered entries there.

## 2. Graph formula on every column, before any projection

Use independent compact tests on the vertices, right-ordered source parameters and the bulk plus source interaction $I$ of [Stage 43](../stage43/SOURCES.md). Keep the Stage 23 exponent sign throughout this section. At any specified order take the connected graphs of
$$
 W_L(I)=\hbar\log\lim_{\varepsilon\downarrow0}
 \exp(\hbar\partial_{\widetilde P})
 \exp((I+I^{\rm CT}(\varepsilon))/\hbar).
$$
Allow $dt$ in both the interaction and counterterms. In the minimal prescription, remove negative powers of $\varepsilon$ and the nonconstant polynomials in $\log\varepsilon$ at power zero, inside out. At a subgraph, use the negative of the singular coefficient of the sum including all its proper subtractions. This is the recursion by the number of vertices of the full connected expansion. It includes contractions of one vertex. Other finite normalizations enter as explicit local vertices. Normal order a single vertex in the massless full propagator when using the explicit examples below.

For fixed input $I$, form the following connected expression at scale $L$,
$$
 F_L(I)=\hbar e^{-W_L(I)/\hbar}
       (M+dt\,\partial_t+\hbar\Delta_{\widetilde K_L})e^{W_L(I)/\hbar}.
$$
The partial derivative here holds the input fixed. Write $T_j=[\hbar^j]\,dW_{L,I}$, the derivative in the interaction. $T_0$ is the identity plus terms raising interaction order, and its inverse is the geometric series in $1-T_0$. At fixed powers of the interactions all sums below terminate in this filtration. For $F_j=[\hbar^j]F_L(I)$ put
$$
\begin{aligned}
 D_0&=T_0^{-1}F_0,\\
 D_1&=T_0^{-1}(F_1-T_1D_0),\\
 D_2&=T_0^{-1}(F_2-T_1T_0^{-1}F_1+
          T_1T_0^{-1}T_1T_0^{-1}F_0-T_2T_0^{-1}F_0),\\
 D_n&=T_0^{-1}\left(F_n-\sum_{\substack{1\le j\le n\\\mathrm{loop\ partitions}}}
                    T_j D_{n-j}\right).
\end{aligned}
$$
In this section $D_n$ denotes the loop coefficient of the **family master field**, before taking a derivative in the source. In [OPERATORS](../stage43/OPERATORS.md) the subscript on $D_k$ instead counts powers of the rigid ghost. The recursion uses only ordinary Wick graphs with the displayed line replacements and local vertices. It does not require $s_2^{\rm std}$ or its primitive as input.

Equivalently commute the differential past the Gaussian. There is just one commutator by §1. The short-distance expression consists of the free variation and $dt\,\partial_t$ of the bare vertices, and one $\widetilde K_\varepsilon$ cut. The one-form coefficient uses the $-R_t(\varepsilon)$ cut, or one $B_t$ with an ordinary cut, or one local one-form vertex, including differentiated subtractions. The lower dressings $T_j D_{n-j}$ use the **same** lines. In particular $T_1 D_1$ contains the one-form coefficient of $T_1$ multiplying the ordinary part of $D_1$. Moving $dt$ to the left fixes its sign.

The proof of locality is the separated-support induction of [SOURCES §2](../stage43/SOURCES.md) with the identity in §1. The additional short boundary $R_t(\varepsilon)$ tends to zero on smooth tests and vanishes off the diagonal in the limit. At separated points the variation of the ordinary lines cancels the commutator with the one-form lines. The smooth long boundary is accounted for by $\Delta_{\widetilde K_L}$. Thus the remainder at each arity is supported on the total diagonal. Extra powers of $\ell$ and the polynomial numerators of the new lines still have finite scaling degree. Subtractions are local also at the endpoints. Injectivity in the tree and interaction filtrations gives independence of $L$ and the square-zero identity for $dt\,\partial_t+D$. Indeed the scale differential squares to zero by §1 and $M^2=0$, and two derivatives on the same odd tangent cancel. In the scale calculation one can therefore use any fixed $L>0$.

Write $D=D^{t}+dt\,A^t$. At tree level $A^t=0$ because the short $R$ cut has zero distributional limit, and the one-form dressings of the tree bracket cancel. Transport the bulk $I_t$ by $\dot I_t=-A^t(I_t)$ from a restored endpoint. The zero-form equation $D^{t}(I_t)=0$ propagates by the square-zero identity. This choice sets the local bulk one-form input to zero. If a prescribed bulk one-form is present, take the full tangent at that family instead. For a constant test column $\mathcal O$,
$$
 s_{n,t}\mathcal O=[\hbar^n]\,dD^{t}_{I_t}(\mathcal O),\qquad
 u_{n,t}\mathcal O=[\hbar^n]\,dA^t_{I_t}(\mathcal O).
$$
Every term of $I_t$ through that order enters. For example, with $I^{(j)}=[\hbar^j]I_t$ and derivatives evaluated at $I^{(0)}$, the one-form column at order two is $dA_2^t(\mathcal O)+d^2 A_1^t(I^{(1)},\mathcal O)$. All source coefficients are on point jets. Derivatives of a source are integrated onto its coefficient before reading the answer. Finite changes of this source prescription can move the exact answer.

## 3. Coefficients of the actual heat integrals

Here is an explicit evaluation of §2 by rational series, including overlapping proper subtractions. [heat.py](heat.py) implements the scalar step. It applies also to the vector, quartic and connection terms.

Choose oriented independent loop momenta. If line $e$ carries $q_e=C_{e i} k_i+p_e$, the array $C$ is the integer cycle matrix and $p_e$ is the shift by the external momenta. Write $A=C^{\mathsf T}\operatorname{diag}(\ell)C$ and $U=\det A$. In the Gaussian use
$$
 \langle k\rangle=-A^{-1} C^{\mathsf T}\operatorname{diag}(\ell)p,\qquad
 \langle(k-\langle k\rangle)(k-\langle k\rangle)^{\mathsf T}\rangle
 =\tfrac12 A^{-1}\otimes g^{-1}.
$$
The remaining exponential is $\exp(-\sum_{\substack{e\\\mathrm{lines}}}\ell_e\langle q_e\rangle^2)$. The scalar factor is $(16\pi^2)^{-n}U^{-2}$ at $n$ loops. At a fixed external Taylor coefficient, adjugates reduce every term to a time monomial divided by $U^r$, $r$ a positive integer. Use all external momenta of each proper subgraph, including the momenta on lines later closed. The external Taylor coefficients at finite $L$ are entire at fixed cutoff. After subtraction they give the jet of the local master field by §2. In applying $T_0^{-1}$ at a given external order no negative momentum degrees occur at finite $L$. In nested subtractions take the required internal Taylor jets first. The finite bound follows by counting the actual line and vertex degrees as in SOURCES §1.

Factor the overall power of $L$ and put $z=\varepsilon/L$. A marked short line has time $z$, a long boundary line time one. The other $m$ ordered times in a sector satisfy $z=a_0\le a_1\le\cdots\le a_m\le a_{m+1}=1$. To take the Mellin transform in $z$ put $r_j=a_{j-1}/a_j$. Then
$$
 z=\prod_{j=1}^{m+1}r_j,\quad
 a_i=\prod_{j=i+1}^{m+1}r_j,\quad
 z^s\frac{dz}{z}\prod_{i=1}^m da_i
 =\prod_{j=1}^{m+1}r_j^s\frac{dr_j}{r_j}\prod_{i=1}^m a_i
$$
in absolute measures. The order and bounds on these products are the order of the proper times. Cauchy–Binet gives $U$ as a sum of time monomials with weights the squared maximal minors. Selecting independent rows greedily, starting at the largest time, maximizes the number chosen from every terminal subset. Hence a single monomial realizes the least exponent of every $r_j$. Divide out that monomial and call the quotient $U_0$. With $N=U_0(1,\ldots,1)$, the sum of these integer weights, one has $1\le U_0\le N$.

Include the measure factors and the removed monomial in the net integer exponents $b_j$. For multi-index $v$ use $r^v$ for the corresponding monomial. The Mellin integral is
$$
 \sum_{\substack{k\ge0\\\mathrm{binomial\ orders}}}
 \frac{\binom{k+r-1}{k}}{N^{k+r}}
 \sum_{\substack{v\\\mathrm{monomials\ of}\ (N-U_0)^k}}
 [r^v](N-U_0)^k
 \prod_{j=1}^{m+1}\frac1{s+b_j+v_j}.
$$
Here $r$ without a subscript in the binomial coefficient is the denominator power. Group the terms at each $k$. Extract the coefficient of $z^d(\log z)^j$ by taking the coefficient of $(s+d)^{-j-1}$ and multiplying by $(-1)^j/j!$. Multiply any earlier local powers and logarithms before retaining the finite part. Positive powers at a substep cannot be dropped against a singular factor.

For convergence on a compact Mellin contour avoiding the integer poles, Taylor-subtract each variable at zero to any depth making its remainder integrable there. Only finitely many derivatives act. At total derivative count $h$ the normalized binomial polynomial is bounded by a constant times $(1+k)^h(1-1/N)^{k-h}$ for $k\ge h$. This follows by the product rule and the bounds of the fixed polynomial $U_0$. For $N=1$ the series terminates. Thus Taylor subtraction commutes with summation, including each Laurent coefficient. Equivalently, iterating the same one-variable Taylor integrals gives the power-log asymptotics. This evaluates the general path graphs without assuming a known class or fitting finite parts. [The scalar checks](heat.log) include three logarithmic orders and an enclosure of the independent two-loop contact value.

## 4. Endpoint and sign

With $s_{\hbar,t}$ and $u_t$ the loop series just computed, the source tangent squares to zero over the interval. Thus
$$
 \dot s_{\hbar,t}=[s_{\hbar,t},u_t],\qquad
 \dot{\mathcal T}_t=-u_t\mathcal T_t,\qquad
 s_{\hbar,t}\mathcal T_t=\mathcal T_t s_{\hbar,0}.
$$
Use path order from standard to split. With $U_j$ the integrals of $u_{j,t}$ along both successive segments,
$$
\begin{aligned}
 \mathcal T&=1-\hbar U_1+
 \hbar^2\left(-U_2+\int_{\rm path}dt\int_{v<t}dv\,u_{1,t}u_{1,v}\right)
 \pmod{\hbar^3},\\
 \boxed{\displaystyle
 s_2^{\rm std}
 =s_2^{\rm split}-[s_0,U_2]-\int_{\rm path}[s_{1,t},u_{1,t}]\,dt.}
\end{aligned}
$$
Here $s_{1,t}=s_1^{\rm std}+[s_0,\int_{v<t} u_{1,v}dv]$. Integrating from the split end instead uses the opposite time orientation. All parameter integrals in a fixed perturbative order are polynomial on each segment. The convention $\dot s=[s,u]$ requires the **minus** sign in the ordered exponential, as in Paper III. The positive exponential written with the same commutator in [Stage 24 T1](../stage24/README.md#1-structural-results-that-replace-brute-force) would give the opposite chain identity.
