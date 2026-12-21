# Boundary reduction before momentum integration

[Physical result](README.md) · [Scalar implementation](moments90.py) · [Opened matrices](opened.py)

## 1. The cut and its finite support

The ordinary one-loop primitive on an insertion is [the dressed cut](../stage82/CUT.md#2-open-the-ring-at-the-composite). Keep its zero-form part. For $n\ge1$ background Hessians, put the mark on the $j$th of the $n+1$ successive lines. The scalar heat difference on it is $e^{-\varepsilon(q-s_j)^2}-1$ in four-momentum variables. Every other time runs from $\varepsilon$ to $L$. The term with no Hessians has a homogeneous tadpole with zero finite part. Use [the physical matrices](../stage88/matrices.py), the [additional potential Hessians](../stage89/critical.py) and the exact bottom tree.

The [transverse-degree argument](../stage89/DEGREE.md#2-transverse-degree-of-the-opened-cut) now has no factor from a one-form time. For polynomial degree $d$ in the minus loop variables, absolute integration near zero total time $S$ is bounded by a constant times $S^{n-3-d}dS$. Thus for $d<n-2$ the two cut terms cancel by dominated convergence. Run the same backward degree bound with just `P` of mask zero, `K` of mask one, and threshold $-2$. Initial rows are the six ordered source components of Stage 88. The counts in [opened.py](opened.py) are

| Gauge | $n$ | Incoming prefixes | Eligible complete rows | After summing species |
|---|---:|---:|---:|---:|
| Standard | 1 | 19 | 0 | 0 |
| | 2 | 102 | 176 | 176 |
| | 3 | 218 | 290 | 90 |
| | 4 | 128 | 120 | 0 |
| | 5 | 0 | 0 | 0 |
| Split | 1 | 13 | 0 | 0 |
| | 2 | 53 | 60 | 60 |
| | 3 | 0 | 0 | 0 |

Every eligible row has upper bound $d=n-2$ exactly. Thus only the highest homogeneous transverse degree can contribute. At $n=2$ the surviving polynomial is independent of both minus variables. At $n=3$ write $x,y$ for the loop plus symbols, $l,m$ for the minus symbols as in Stage 89, and $T$ for total heat time. On the product of numerator and insertion polynomial the surviving Gaussian contraction is
$$
 \frac1T\left(\partial_m\partial_x-\partial_l\partial_y\right).
$$
After these operations only the plus variables remain, including on the external fields. Below $q=(x,y)$ and $s_i$ refer just to these components. Use $F(q)$ for the resulting polynomial without the scalar heat-time denominator.

## 2. One integral for each marked position

Let $t_i$ be the heat times, $T$ their sum, and $\bar q$ the mean of the shifts $s_i$ weighted by $t_i/T$. After the contractions the integrand is $T^{-n}F(\bar q)$ in units $1/(16\pi^2)$. The remaining external Gaussian exponential can be dropped in this difference by the bound of [Stage 89 §2](../stage89/TRIANGLE.md#2-mean-and-one-fluctuation). In any $n$ the two means at fixed other times differ by a bounded vector times $\varepsilon/T$, and the exponential difference contributes at most a constant times $\varepsilon(1+|\log(\varepsilon/L)|)$.

Use $[\,\cdot\,]_{t_j=0}^{t_j=\varepsilon}$ for positive cut minus zero cut. With $d^n t_{\ne j}$ the measure on all other times the integral is
$$
 \mathcal I^{(n)}_j(F;s)
 =\lim_{\varepsilon\downarrow0}
   \int_{[\varepsilon,L]^n}
      \left[T^{-n}F(\bar q)\right]_{t_j=0}^{t_j=\varepsilon}\,
              d^n t_{\ne j}.
$$
At positive cut use $\alpha_i=t_i/T$ as barycentric coordinates, of which $\alpha_j$ is smallest. At zero cut retain the same integration variables. Write $r=1-\alpha_j$, $\beta_i=\alpha_i/r$ for $i\ne j$ and $x_*=\sum_{\substack{i\ne j\\\mathrm{remaining\ lines}}}\beta_i s_i$. Then the mean at positive time is $s_j+r(x_*-s_j)$, at zero it is $x_*$. The Jacobian on the $n$ other times is $\varepsilon^n/\alpha_j^{n+1}$. With $r_0=(1+\min_{i\ne j}\beta_i)^{-1}$,
$$
 \mathcal I^{(n)}_j(F;s)
 =\int_{\Delta_{n-1}}\int_{r_0}^1
 \frac{r^{n-1}F(s_j+r(x_*-s_j))-r^{-1}F(x_*)}{1-r}\,dr\,d^{n-1}\beta.
$$
Here $\Delta_{n-1}$ is the simplex of the nonnegative $\beta_i$ with sum one, of volume $1/(n-1)!$. For a term of degree $h$ in $r$ the radial factor is
$$
 \log r_0-
 \sum_{\substack{1\le a\le n-1+h\\\mathrm{geometric\ series}}}
       \frac{1-r_0^a}{a}.
$$
In each sector where $\beta_i$ is minimal put $\beta_i=z$ and $\beta_l=z+(1-nz)u_l$ for $l\ne i,j$. The measure is $(1-nz)^{n-2}dz\,d^{n-2}u$ for $0\le z\le1/n$. The $u$ integral of a monomial of powers $b_l$ is $\prod_l b_l!/(n-2+\sum_{\substack{l\ne i,j\\\mathrm{residual\ simplex}}}b_l)!$. The remaining integral is a polynomial times a power of $1+z$ or its logarithm. In particular,
$$
 \mathcal I^{(n)}_j(1;s)=-\frac{\log((n+1)/n)}{(n-1)!}.
$$
For this last equality one can also integrate the original difference by introducing a Laplace parameter for $T^{-n}$. Each other time gives $(e^{-\varepsilon u}-e^{-Lu})/u$. Rescaling the parameter by $\varepsilon$ leaves the difference of exponentials of rates $n+1,n$, divided by $u(n-1)!$.

## 3. Removing one more line

For distinct $j,k$ use
$$
 F_k(q)=(n-1)J(q)+(q-s_k)\cdot\partial_qJ(q).
$$
The heat equation needed here is just differentiation of the Gaussian mean:
$$
 \partial_{t_k}\bar q=(s_k-\bar q)/T,\qquad
 T^{-n}F_k(\bar q)=-\partial_{t_k}
                  \big[T^{-(n-1)}J(\bar q)\big].
$$
Integrate $t_k$ in $\mathcal I_j^{(n)}(F_k;s)$ and subtract the expression with $j,k$ exchanged. The two contributions at $t_j=t_k=\varepsilon$ cancel exactly. At a long endpoint the cut difference tends to zero uniformly since $T\ge L$. The two terms with one time zero survive. Insert and subtract the same common value with **both** times zero before taking the limit. Writing $s_{\ne k}$ for the remaining ordered list with its inherited line labels,
$$
 \boxed{\displaystyle
 \mathcal I_j^{(n)}(F_k;s)-\mathcal I_k^{(n)}(F_j;s)
 =
 \mathcal I_j^{(n-1)}(J;s_{\ne k})
 -\mathcal I_k^{(n-1)}(J;s_{\ne j}) .}                                   \tag{1}
$$
The two right-hand cuts have identical zero-time integrals. The large-time boundary in this proof vanishes also with the finite common long cutoff. No unregulated individual loop integral has been assigned a value.

For $n=3$ every four-line row without a vector end has numerator at cut $j$ equal to
$$
 \sum_{\substack{k\in\{0,1,2,3\}\\\mathrm{lines}}}
 M_{jk}\big[m(x-s_{k,\dot0})-l(y-s_{k,\dot1})\big],
 \qquad M_{jk}=-M_{kj}.
$$
The routine `skew` extracts $M$ from coefficients of the three independent partial shifts and of $mx$, then checks the full polynomial, including $ly$, and antisymmetry. After Gaussian contraction the bracket becomes $F_k$ with $n-1=2$. Apply (1) to every $j<k$. For example in the `fg` to `cDY` row one has $M_{01}=-1$. At $J=q_{\dot\alpha}$ the result is the first outgoing momentum component divided by six, as follows directly by inserting a linear polynomial into (1). For $J=1$ these antisymmetric pairs vanish. With a vector end the actual remaining numerators are multiples of $m$ or $l$ and give the corresponding first derivative of $J$ under §2.

The [tests](check.py) compare unreduced integrals and (1) on simplices through $n=6$, check every four-line antisymmetric matrix at general external momenta, and compare the Cartesian radial evaluation on all 266 physical marked placements.
