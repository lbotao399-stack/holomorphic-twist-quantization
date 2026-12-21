# Stage 74. Two-loop gauge transport on three curvatures with arbitrary derivatives

[All placements](vertices.py) · [Numerators](symbols.json) · [Gaussian reduction](cone.py) · [Finite part](period.py) · [Independent triangles](triangle.py) · [Proof of the period formula](PERIOD.md)

## 1. Which coefficient?

Take the [Stage 36 heat-kernel paths](../stage36/ch7_1/README.md#2-the-transport-from-the-family-of-gauges) and the [Stage 31 ordered planar colours and relative vertex signs](../stage31/twoloop/graphs.py). Compute the two-output contribution to the infinitesimal change of source along the path, with one marked line and the two lower one-loop dressings. The input is three consecutive linear curvature letters $\mathfrak f$ in a trace with the [spectator of Stage 24](../stage24/q2_fan.py#L1-L24). The external legs are projected to $\mathfrak f,\mathfrak f$. The output momenta $p_1,p_2$ are independent in the plus plane. Write $\varepsilon(p_1,p_2)$ for the determinant of their two plus columns in the Stage 24 order.

Let $q,b$ denote the first and second incoming momenta, with third $p_1+p_2-q-b$. The jet polynomial $F$ is the multiplier on these slots. In particular each ordinary derivative $\partial_{+\dot\alpha}$ multiplies by $i$ times the corresponding plus momentum. In $F$ substitute
$$
 q_+=q_0 p_1+q_1 p_2,\qquad b_+=b_0 p_1+b_1 p_2 .
$$
Here $q_0,q_1,b_0,b_1$ are the four scalar coordinates in [the evaluator](cone.py). For the gauge parameter $t$ on the first interval and coupling $g$, the result per fixed inner face labelling, with [the kernel signs](../stage45/GAUGE.md#1-which-marked-lines-compute-transport), is
$$
 \frac{i g^3(t-1)}{(16\pi^2)^2}\,
 \varepsilon(p_1,p_2)\,
 \operatorname{total}(F).
$$
On the second interval it is zero. Integration over $0\le t\le1$ replaces $t-1$ by $-1/2$. A transport solving $\partial_t T=-u_tT$ has an additional minus sign on its integrated generator and includes the ordered product of lower generators. The result above is for the specified marked graph contribution. It omits independent local choices for the bulk action and the composite basis. This calculation uses the heat kernels. For ordinary dimensional regularization see [Stage 44](../stage44/README.md) and [Stages 62–69](../stage69/README.md).

Here `total` is [the finite integral](period.py) after both lower graphs are subtracted. The table gives the scalar coefficient stripped as above. The last column multiplies $\operatorname{Li}_2(-1/2)-\operatorname{Li}_2(-1/3)$, with $\operatorname{Li}_2(x)=\sum_{\substack{j\ge1\\\mathrm{Taylor\ orders}}}x^j/j^2$ for these arguments.

| $F$ | rational | $\log 2$ | $\log 3$ | dilogarithm difference |
|---|---:|---:|---:|---:|
| $1$ | $5/3$ | $103/3$ | $-68/3$ | $2$ |
| $q_0$ | $317/216$ | $3391/108$ | $-2237/108$ | $4/3$ |
| $q_1 b_0$ | $62467/116640$ | $255023/19440$ | $-169861/19440$ | $0$ |

**Every polynomial.** The four columns suffice for every degree over the coefficient field of $F$. In this reduction the last column equals
$$
 8\int_0^1\!\!dz\int_0^1\!\!dw\,
 (1-z)(1-w)\,F(1-z,0,z,w).
$$
In particular a factor $q_1$ or $1-q_0-b_0$ kills this term. This is a statement about the displayed decomposition, independent of any transcendence conjecture. [PERIOD §§2–3](PERIOD.md) gives the derivation and the other three columns at every degree.

## 2. Component calculation

Use $K$ for the physical BV cut and $P$ for the ordinary line. On a line with spatial numerator $B$ of the one-form propagator insert its time. A second possibility replaces the cut itself by $-R$ on the short boundary. In [Stage 36 code](../stage36/ch7_1/scan_marked.py#L145-L174) these operations are `Pp` and `R`. Keep $dt$ on the left. The sign of `Pp` changes when its operator is applied before the odd cut.

[vertices.py](vertices.py) multiplies the actual coefficient of each ordered field monomial in the interaction. For each new vertex it contracts pairs of modes whose endpoints are now both present. If the ordered monomial has homogeneous parities $p_j$ and positions $i<j$ are being paired, the sign is
$$
 (-1)^{
  p_i\sum_{\substack{l<i\\\mathrm{slots}}}p_l+
  p_j\sum_{\substack{l<j,\ l\ne i\\\mathrm{slots}}}p_l}.
$$
Each pair has the four matrix elements $P,K,B,-R$. Keep precisely one $K$ and one $B$ or one $-R$. For $E$ lines this gives $E^2$ assignments. With both intervals the three cubic diagrams and four diagrams with a quartic vertex give $2(3\cdot25+4\cdot16)=278$ assignments. [The symbolic calculation](vertices.log) finds eight nonzero, all on the first fan. The quartic calculation uses the quartic vertex itself.

Take plus momenta $p_1=(1,0),p_2=(0,1)$ for the calculation. In [symbols.json](symbols.json) the variables $q_2,q_3,b_2,b_3$ are the minus components of $q,b$ in this frame. Each polynomial is linear in the four minus components. For a matrix with independent columns $p_1,p_2$, transform plus components by this matrix and minus components by the matrix divided by its determinant. This preserves the momentum pairing. Each numerator has three plus components and one minus, contracted by two dotted alternating tensors. Hence the single determinant in §1. Polynomial continuation in the original momenta gives the dependent-column case after expansion.

## 3. Gaussian with all input derivatives

The momenta on $L0,\ldots,L4$ are respectively
$$
 q,\quad b,\quad p_1+p_2-q-b,\quad q-p_1,\quad p_1-q-b.
$$
For positive proper times $u_0,\ldots,u_4$ in units of the lower cutoff put $A=u_0+u_3$, $B=u_2+u_4$, $C=u_1$, where $B$ here is a time sum. The determinant of the loop quadratic form is $U=AB+(A+B)C$. Use inverse times $x=1/A,y=1/B,s=1/C$ and fractions $z=u_0/A,w=u_2/B$. With $H=x+y$, $\rho=x/H$, $u=s/(H+s)$, the stationary values are
$$
 q_+=(1-z)p_1+\rho(1-u)(zp_1+wp_2),\qquad b_+=u(zp_1+wp_2).
$$
They follow by completing the squares in $A(q-(1-z)p_1)^2+B(p_1+wp_2-q-b)^2+Cb^2$. The remaining exponential is one because the external plane is isotropic. The inverse loop matrix, divided by $H$, is
$$
 \begin{pmatrix}\rho(1-\rho+\rho u)&-\rho u\\-\rho u&u\end{pmatrix}.
$$
Denote this matrix by $M^{ij}$ with loop labels $1,2$ and take $k_1=q,k_2=b$. For a numerator $N$ of §2 the only Gaussian pairing is the following polynomial evaluated at the stated means with zero minus components,
$$
 G=\left.
 M^{ij}\big(
 \partial_{k_{i,1}}\partial_{k_{j,2}}-
 \partial_{k_{i,0}}\partial_{k_{j,3}}
 \big)(N F)\right|_{\rm mean}.
$$
The index after the comma is the coordinate number in the file. The factors $+1,-1$ include half the spin metric. Differentiation acts on $F$ as well as $N$. This step is essential for derivative inputs.

The full Gaussian measure before the cut is
$$
 \frac{dx\,dy\,ds\,dz\,dw}{xy(H+s)^2}\ H G
 =\frac{dx\,dy\,du\,dz\,dw}{xy}\,G .
$$
A mark on $L3$ or $L4$ multiplies by $(1-z)/x$ or $(1-w)/y$ respectively. A boundary $R$ has weight one. For an uncut pair $0<x\le1/2,\ x\le z\le1-x$ and likewise for $y,w$. Integrate $u$ from $0$ to $1/(1+H)$ except for a cut on $L1$.

| Cut | Change relative to this measure |
|---|---|
| $L0,L2$ | Replace $dz$ by $x$ at $z=x$ or $dw$ by $y$ at $w=y$. Subtract the evaluation at zero, which vanishes by the factors below. |
| $L3,L4$ as boundary | Replace $dz$ by $x$ at $z=1-x$ or $dw$ by $y$ at $w=1-y$. |
| $L1$ | For the monomial $u^j$ replace its integral by $H((1+H)^{-j-2}-1)=-H^2\sum_{\substack{i=1\\\mathrm{geometric\ series}}}^{j+2}(1+H)^{-i}$. |

The last row follows by fixing $C=1$ and subtracting $C=0$ before expansion. For the other cuts the extension to the upper endpoint $u_i=\infty$ needs the [boundary calculation](PERIOD.md#1-the-two-lower-graphs).

| Cut and mark | Divisor of $G$ | Cut and mark | Divisor of $G$ |
|---|---|---|---|
| $L0/L3$ | $uz$ | $L0/L4$ | $(1-\rho)uz$ |
| $L1/L3$ | $\rho$ | $L1/L4$ | $1-\rho$ |
| $L2/L3$ | $\rho u w$ | $L2/L4$ | $uw$ |
| $L3/R$ | $u$ | $L4/R$ | $u$ |

For any multiplier $F$, $G$ is linear in its value and four first partials at the saddle. Testing $1,q_0,q_1,b_0,b_1$ determines the five polynomial coefficients. [check.py](check.py) verifies each divisibility in the polynomial ring. Thus the identities hold for every jet.

## 4. Run

```sh
python3 -B stage74/check.py
python3 -B stage74/check.py --graphs
python3 -B stage74/period.py 1 0
```

The last invocation uses $q_1b_0$. A string per source slot specifies the list of $0,1$ coordinates to multiply. For a combination of monomials call `period.total` on a polynomial in `cone.P`. The [log](check.log) covers the archived numerical momentum **with rational arithmetic**, 40 polynomial tests, the zero-jet entries and 1,120 lower-face comparisons through jet degree four. The graph option regenerates all 278 assignments first.

The earlier [fixed-frame calculation](https://github.com/lbotao399-stack/holomorphic-twist-quantization/tree/772d81cd2c396ecaa52f33fd35b63e546c4c5a92/stage37) provides the eight reference numerators and zero-jet finite parts. The present calculation uses all placements, a separate two-sector integration and the derivative of the arbitrary incoming polynomial.
