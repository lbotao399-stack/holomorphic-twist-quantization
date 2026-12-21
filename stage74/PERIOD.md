# Two proper subgraphs and the finite part

[Gaussian integrand](README.md#3-gaussian-with-all-input-derivatives) · [Sector polynomials](cone.py) · [Primitives](period.py) · [Lower graph check](triangle.py)

## 1. The two lower graphs

Use the short time $\varepsilon$ and long time $L$ of [Stage 45](../stage45/GAUGE.md#2-graph-formula-on-every-column-before-any-projection). With $\delta=\varepsilon/L$, the uncut times of the rescaled graph run from $1$ to $1/\delta$. Denote by $(r,v)$ the larger inverse pair time and the ratio of the smaller to the larger. Thus $(x,y)=(r,rv)$ or $(rv,r)$. The area element is $r\,dr\,dv$.

The two logarithmic faces have outer pairs $(2,4)$ and $(0,3)$. In the first sector retain the fraction $w$ on the long pair. In the second retain $z$. Denote the retained fraction by $\zeta$. If the pair includes the cut its fraction is already fixed. Such a pair has no logarithmic outer integral.

**Bounds.** For a spoke cut the divisor $z$ or $w$ of [§3](README.md#3-gaussian-with-all-input-derivatives) cancels the inverse time in the same-pair mark. For a mark on the opposite pair the factors are $x(1-\rho)/y^2=x/(yH)$ or $y\rho/x^2=y/(xH)$. A rail boundary contributes at most a simple pole in the opposite inverse time. For the middle cut the combined time factor is $H^2$. The two possible extra factors are
$$
 \frac{H^2\rho}{x^2y}=\frac{H}{xy},
 \qquad
 \frac{H^2(1-\rho)}{xy^2}=\frac{H}{xy}.
$$
The remaining factors are bounded polynomials in $z,w,\rho,u$. After the Jacobian the bound is a constant times $1+1/v$, uniformly down to $r=0$. In particular the simultaneous corner has no independent logarithm. The middle time when free can be extended to infinity. The omitted segment $0<u<\delta/(H+\delta)$ has an extra factor $u$ in the integrand. On $r\ge\delta/2,\ v\ge\delta/(2r)$ its contribution is bounded by a constant times
$$
 \int_{\delta/2}^{1/2}\frac{\delta^2}{r^2}
 \left(1+\log(2r/\delta)\right)dr
 \ \le\ 4\delta .
$$
The bounds on the other time of a cut pair replace $\delta$ by $\delta/(1+\delta)$ at its lower inverse endpoint. There is no pole on that face. The resulting difference tends to zero.

After integration over the pair fractions let the sector integrand including the Jacobian be $D(r,v)$. Its only possible singularity is a simple pole in $v$. Write $A(r,\zeta)$ for the coefficient of $1/v$ **before** integration over the long fraction and $A(r)=\int_0^1 A(r,\zeta)d\zeta$. Restricting that fraction to $rv\le\zeta\le1-rv$ changes only a bounded remainder after subtracting the pole. In [code](cone.py) the formal bound `hold` retains the long fraction. The bounds `spoke` and `rail` implement the time faces.

With $h=1/2$, the integral over the square $x,y\ge\delta$ has logarithmic part $-\log\delta\int_0^h A(r)dr$ and finite part
$$
 \int_0^h\!\!dr\int_0^1\!\!dv
       \left(D(r,v)-\frac{A(r)}v\right)
    +\int_0^h\!\!A(r)\log r\,dr .
$$
Indeed the angular lower bound is $\delta/r$. The actual upper bound on each original line changes this lower bound to $\delta\max(\zeta,1-\zeta)/r$. Only the pole sees the change in the limit. The added finite term is $-\int_0^h dr\int_0^1d\zeta\, A(r,\zeta)\log\max(\zeta,1-\zeta)$.

**Factorization and subtraction.** Before the outer integral, hold its momentum $l$ fixed. For an outer pair $(2,4)$ the inner loop variable is $k=q$, $b=p_1+p_2-k-l$. The inner triangle is $(0,1,3)$, with respective momentum shifts $0,p_1+p_2-l,p_1$. For outer pair $(0,3)$ take $q=l,\ b=k$. The inner triangle is $(1,2,4)$ with shifts $0,p_1+p_2-l,p_1-l$.

For inner times $\tau_i$ and shifts $d_i$ write $T=\sum_{\substack{i\\\mathrm{triangle\ lines}}}\tau_i$, $\beta=\sum_{\substack{i\\\mathrm{triangle\ lines}}}\tau_i d_i$ and $\eta=\beta^2/T-\sum_{\substack{i\\\mathrm{triangle\ lines}}}\tau_i d_i^2$. Put $P=NF$ after the indicated substitutions and use the pairing $\mathcal D_k=\partial_{k_1}\partial_{k_2}-\partial_{k_0}\partial_{k_3}$ in the component numbering of [the symbols](symbols.json). The inner Gaussian is exactly
$$
 T^{-2}\left(P+\frac{\mathcal D_kP}T\right)_{k=\beta/T}e^\eta .
$$
There is at most one minus component. With the mark inside the triangle take its time times $T^{-3}\mathcal D_k P$ at the mean, with time one on an $R$ boundary. This is the term of homogeneous degree zero after both time integrals. For an outer mark take $T^{-2}(P+\eta\mathcal D_k P/T)$ and apply $\mathcal D_l$ with the outer mark fraction. In these four outer-mark cases the minus component lies on the outer pair, so $\mathcal D_k P=0$. Set $l=(1-\zeta)p_2$ or $(1-\zeta)p_1$ respectively. These rules also follow by completing the outer square with the inner integral fixed and extracting the coefficient of the inverse outer time. The covariance between the loops is retained by differentiating the inner mean in $l$.

For either ordering of the two free inner times expand $(1+t_1)^i(1+t_2)^j$ after translation by one. For the term $t_1^a t_2^b$, denominator power $m$, and cut time $c$, the integral for $m>a+b+2$ is
$$
 \frac{a!b!(m-a-b-3)!}{(m-1)!}(2+c)^{2+a+b-m}.
$$
At equality subtract the two times $c=1,0$ first. The value is $-a!b!\log(3/2)/(m-1)!$. A positive power of the cut time removes the contact, and the boundary has no contact. These are [the same triangle moments](../stage24/oneloop_int.py#L30-L64) evaluated independently in [triangle.py](triangle.py).

The outer density thus obtained is $\int_0^h A(r,\zeta)dr$. Its scale integral in the lower graph runs from $1/\min(\zeta,1-\zeta)$ to $1/(\delta\max(\zeta,1-\zeta))$, with measure $dS/S$. Endpoint regions on which the interval is empty have vanishing limit since the density is polynomial in $\zeta$. Subtracting this dressing cancels both the logarithm and the upper-bound correction. The answer per sector is therefore
$$
\boxed{\displaystyle
 \int_0^h dr\int_0^1dv\left(D-\frac{A(r)}v\right)
 +\int_0^h dr\int_0^1 d\zeta\,
       A(r,\zeta)\left(\log r-\log\min(\zeta,1-\zeta)\right).}
$$
This prescription computes the marked fan with its two lower dressings. The other cycle through all four vertices leaves a self-contraction after collapse. In the massless single-vertex normal ordering of [Stage 45](../stage45/CUBIC.md) it gives no finite local column. An uncut proper triangle has three time integrations, determinant degree $-2$ and at most one covariance. Its singular part is at worst a pure logarithm. Minimal subtraction of that logarithm has no constant term in this projection. Finite changes of source prescription act separately.

## 2. Primitive integrations

Each sector after [the time substitutions](README.md#3-gaussian-with-all-input-derivatives) is a rational linear combination of
$$
 \frac{r^a v^b}{(1+v)^c(1+r+rv)^d},\qquad a\ge0,\quad b\ge-1 .
$$
[collect](cone.py) cancels apparent $v^{-2}$ terms using $((1+v)^{-c}-1)/v=-\sum_{\substack{j=1\\\mathrm{geometric\ series}}}^{c}(1+v)^{-j}$ for $c>0$ and the reversed geometric identity for $c<0$. The bounds in §1 prove that no double pole is left. First integrate $r$. With $e=1+i-d$ the result is
$$
 \frac{v^b}{(1+v)^{a+c+1}}
 \sum_{\substack{i=0\\\mathrm{binomial\ expansion}}}^a
 (-1)^{a-i}\binom ai
 \begin{cases}
  (((3+v)/2)^e-1)/e,&e\ne0,\\
  \log((3+v)/2),&e=0 .
 \end{cases}
$$
In the first integral of the box the subtracted term is implemented by taking the finite part at $v=0$, so $\mathrm{FP}\int_0^1 dv/v=0$. Rational primitives have poles only at $0,-1,-3$. With the logarithm only the simple poles at $0,-1$ require a dilogarithm. Their primitives give
$$
\begin{aligned}
 \int_0^1\frac{\log(1+v/3)}v\,dv&=-\operatorname{Li}_2(-1/3),\\
 \int_0^1\frac{\log((3+v)/2)}{1+v}\,dv
 &=\operatorname{Li}_2(-1/2)+\pi^2/12.
\end{aligned}
$$
The coefficient of the second line cancels between sectors. In the first sector the coefficient of the angular logarithm is the residue of $D(r,v)dr$ at $r=-1/(1+v)$. Call it $J(v)$. Since the two parametrizations are related by $r=r'v',\,v=1/v'$, the other sector has coefficient $J(1/v')/(v')^2$. The one-forms differ by a minus sign under inversion, and the point $-1$ is fixed. Their residues there sum to zero.

The remaining pole at $v=0$ gives the coefficient of $\log(3/2)$ in $\int_0^h A(r)dr$. Indeed both are obtained by first taking the angular residue at zero, then the radial residue at $r=-1$. In the last integral of the box,
$$
 \int_0^h\frac{\log r}{1+r}dr=-\log2\log(3/2)+\operatorname{Li}_2(-1/2).
$$
After splitting $\zeta$ at $1/2$, each integral of $\zeta^j\log\min(\zeta,1-\zeta)$ equals $-\log2/(j+1)$ plus a rational number. Thus the log product cancels. The coefficient of the dilogarithm difference is the total coefficient of $\log(3/2)$ in the two outer logarithmic densities after integration over their fractions. This proves the four-column reduction in [the table](README.md#1-which-coefficient).

## 3. Evaluate that coefficient for every jet

A triangle logarithm needs both free inner times at leading homogeneous order with the cut time zero. The spoke contacts vanish by the factors in §3 of [the Gaussian calculation](README.md#3-gaussian-with-all-input-derivatives). A boundary has no logarithmic inner integral because its fixed time replaces the growing mark. Only a cut on $L1$ survives.

For a mark on $L3$, the stored numerator is
$$
 -2q_1\big((b_0+q_0-1)q_3+(1-b_1-q_1)q_2\big).
$$
With $(2,4)$ long, the contact values are $q_+=(1-z,0)$, $b_+=(z,w)$ and $l_+=(0,1-w)$. The first bracket coefficient is zero and the second is $1-w$. Differentiating $q_1 q_2$ by the inner pairing gives $-2(1-w)F(1-z,0,z,w)$. Any derivative on $F$ leaves a factor $q_1=0$. The mark contributes $1-z$. With $(0,3)$ long the inner mean is $b=p_1+w p_2-q$, now with $q=l$ held arbitrary. The outer pairing gives the same value, including its rail fraction $1-z$. The subtraction of the two cut times supplies the minus sign in §1.

For $L4$ the numerator is $2(b_0+q_0-1)(-b_2q_1+b_3q_0+q_0q_3-q_1q_2)$. Exchanging the outer pairs, the two external directions and the first and third spokes gives the same product. Explicitly with $(0,3)$ long, $q=(1-z,0,0,0)$ and differentiation of $(b_0+q_0-1)b_3$ contributes $-2(1-z)$ before the mark. With $(2,4)$ long, $q=p_1-zp_1$ in the inner saddle at the contact, $b=p_1+p_2-q-l$, so the relevant term is $2l_0(1-z)l_3$. Its outer pairing also contributes $-2(1-z)$. Thus each of four terms gives $2(1-z)(1-w)F$.

For the monomial $q_0^i q_1^j b_0^k b_1^l$, the final coefficient is
$$
 \mathbf1_{j=0}\,
 \frac{8(i+1)!\,k!}{(i+k+2)!(l+1)(l+2)} .
$$
[The test](check.py) compares the two faces before fraction integration, and the last formula after all integrations.
