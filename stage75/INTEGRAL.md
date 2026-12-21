# Integration on all three planar shapes

[Rows and signs](README.md) · [Gaussian](channel.py) · [Short time and contact](moments.py) · [Fixed-momentum lower integral](lower.py) · [Primitives](PERIODS.md)

## 1. Coordinates and Gaussian

As in [Stage 74](../stage74/README.md#3-gaussian-with-all-input-derivatives) use outgoing plus vectors $p_1=(1,0),p_2=(0,1)$ and zero minus components. Write $q,b,p_1+p_2-q-b$ for the three incoming momenta. The labels on the lines are those in [the matching](../stage31/twoloop/topologies.py). In shapes 2 and 4 reverse the incoming and outgoing orders to obtain 1 and 3. In the transformed frame the substitution into the old variables is
$$
 (q_0,q_1,q_2,q_3,b_0,b_1,b_2,b_3)
 \longleftarrow (1-q_1-b_1,1-q_0-b_0,q_3+b_3,q_2+b_2,b_1,b_0,-b_3,-b_2).
$$
Coordinates 0,1 are plus and 2,3 minus. The minus signs preserve $q^2=q_1 q_2-q_0 q_3$. For 1 and 3 we may also exchange the two parallel spokes by $b\leftarrow p_1+p_2-q-b$ and labels $1\leftrightarrow2$. Use it if the cut is on spoke 2 or if the cut is elsewhere than spoke 1 and the mark is on spoke 1. Transform the jet polynomial by the same substitutions. Neither change permutes field factors.

Write $\tau_i$ for line time divided by the short cutoff $\varepsilon$. Group the lines into three paths. $A,B,C$ denote the time sums along them. $C=\tau_1$ in all rows. The first two columns list the line numbers. The last column is the original measure after the Gaussian and time substitution, with $dx\,dy\,du$ and fraction measures suppressed and before fixing the cut and mark.

| Shape | $A$ | $B$ | $z$ | $w$ | Scalar weight |
|---|---|---|---|---|---|
| 0 | 0,3 | 2,4 | $\tau_0/A$ | $\tau_2/B$ | $1/(xy)$ |
| 1 | 0,3,4 | 2 | $\tau_0/A$ | $1-\tau_4/A$ | $1/x^2$ |
| 3 | 0,3 | 2 | $\tau_0/A$ | $1$ | $1/(xH)$ |

Take $x=1/A,\ y=1/B,\ H=x+y,\ \rho=x/H,\ u=1/(1+HC)$. Let $U=AB+AC+BC$. For the fan, the quadratic form to complete is
$$
 A(q-(1-z)p_1)^2+B(p_1+wp_2-q-b)^2+Cb^2 .
$$
In shape 1 replace the centre of $q$ by $(1-z)p_1+(1-w)p_2$ and use $B(p_1+p_2-q-b)^2$. In shape 3 set $w=1$ in either formula. The remaining external squares vanish. With $\delta_{h1}$ the indicator that the shape number $h$ is 1, the mean and inverse loop matrix are
$$
\begin{aligned}
 q_+&=(1-z)p_1+\delta_{h1}(1-w)p_2+\rho(1-u)(zp_1+wp_2),\\
 b_+&=u(zp_1+wp_2),\\
 H^{-1}\begin{pmatrix}A+B&B\\B&B+C\end{pmatrix}^{-1}
 &=\begin{pmatrix}
 \rho(1-\rho+\rho u)&-\rho u\\-\rho u&u
 \end{pmatrix}.
\end{aligned}
$$
The shift $(1-w)p_2$ in shape 1 is needed even for a single derivative. Denote the displayed right matrix by $M^{ij}$ and take $k_1=q,k_2=b$. Let $N$ be the momentum polynomial of a marked row and $F$ the product of the incoming plus derivatives with the Fourier factors removed. The Gaussian after removing $U^{-2}$ is $H G$ for the cubic graphs and $G$ for the quartic graphs, where
$$
 G=
 \begin{cases}
 M^{ij}(\partial_{k_{i,1}}\partial_{k_{j,2}}
        -\partial_{k_{i,0}}\partial_{k_{j,3}})(NF)|_{\rm mean},&h=0,1,\\
 (NF)|_{\rm mean},&h=3 .
 \end{cases}
$$
The [full polynomial product](catalog.py) checks one minus component in the first case and zero in the second. With $d_A,d_B$ the line counts, the measure is obtained from $A^{d_A-1}B^{d_B-1}dA\,dB\,dC/U^2$ times the ordinary flat measures of the two simplices. Indeed $U=1/(xyu)$ and $|dC/du|=1/(Hu^2)$. Under any external basis change act on the minus components by the same change divided by its determinant. The dotted contractions give one external determinant, since three plus components and one minus occur for a cubic graph, two plus and no minus for a quartic graph. The substitution is polynomial after returning the jet factors to the original external momenta.

## 2. Short time and contact

The numerator uses the cut line $c$ and marked propagator $m$. For a marked boundary $R$ there is no separate $m$. Use $K_\varepsilon-K_0$ for the ordinary cut and $-R(\varepsilon)$ without contact for the marked boundary. This follows from subtracting the tree bracket in [Stage 45 §2](../stage45/GAUGE.md#2-graph-formula-on-every-column-before-any-projection). The signs have already been inserted in [the component coefficients](README.md#3-component-signs-and-the-scope-of-the-enumeration).

* A marked propagator multiplies by its time. On $A$ and $B$ use its fraction divided by $x$ or $y$. On $C$ use $(1-u)/(Hu)$. A boundary has weight one.
* For $c$ on $A$, evaluate its fraction at $\sigma x$ and multiply by $x$. Use $\sigma=1$ and subtract $\sigma=0$ unless this is a boundary. The other fractions are at least $x$, so $0<x\le 1/(d_A-1+\sigma)$. On $B$ use $y$ instead. In particular a nonzero contact extends the integration range. A free path has all fractions at least its inverse time.
* For a monomial $u^j$, after including the mark, use
$$
 \begin{array}{c|l}
 C\ \text{free}&(1+H)^{-j-1}/(j+1)\\
 C\ \text{boundary}&H(1+H)^{-j-2}\\
 C\ \text{ordinary cut}&H((1+H)^{-j-2}-1)
 =-H^2\displaystyle\sum_{\substack{i=1\\\mathrm{geometric\ expansion}}}^{j+2}(1+H)^{-i}.
 \end{array}
$$
The cut factors use $|du/dC|=Hu^2$. The free integral includes the limit $C=\infty$, justified below.

For the fraction integrals subtract the lower bound from each free fraction. If $n$ free fractions remain and their translated sum is $s$, a monomial with powers $j_i$ integrates to
$$
 s^{n-1+\sum_{\substack{i\\\mathrm{free\ fractions}}}j_i}
 \frac{\prod_{\substack{i\\\mathrm{free\ fractions}}}j_i!}
 {(n-1+\sum_{\substack{i\\\mathrm{free\ fractions}}}j_i)!}.
$$
[The binomial expansion](moments.py) keeps each power of the lower bound separately.

## 3. Singular faces and subtractions

The following divisibilities of $G$ hold for arbitrary $F$. Conditions in one row multiply when they apply together. In the table, $m$ on a path refers to a separate propagator. $R$ means a boundary.

| Shape | Condition | Factor |
|---|---|---|
| All | $c=0$ | $z$ |
| 0 | $c=2$ | $w$ |
| 0 | $m$ on $A$ with $c$ outside $A$, or $m$ on $B$ with $c$ outside $B$ | $\rho$ or $1-\rho$, respectively |
| 0 | $m=1$ | $u$ |
| 1 | $c=3$ and ordinary cut | $w-z$ |
| 1 | $m$ on $A$, or $R$, or $c=1$ | $\rho$ |
| 1 | $m=2$ | $1-\rho$ |
| 1 | $c=1,m=2$ | $1-u$ |
| 3 | $c=3$ | $1-z$ |
| 3 | $c=1$ or $m=2$ | $(1-\rho)(1-u)$ |

There are two additional zeros in shape 0. For $(c,m)=(3,0)$ set $\rho=0,z=1$. For $(4,2)$ set $\rho=1,w=1$. The [division test](check.py) is exhaustive. It checks all 717 distinct triples of shape, placement and signed polynomial after the changes of variables. If the operator on $F$ has the form $aF+d^i\partial_iF$ at the mean, $F=1$ determines $a$ and the four linear polynomials determine the four $d^i$. This proves the tests for every jet.

**Bound.** Apply the factors before integration in the free fractions. On a cut path $A$, an ordinary cut difference of a smooth polynomial in the fixed fraction and its remaining translated simplex gains $x$ on the common domain. The extra strip has $x$ bounded away from zero. For shape 0 with $c$ on $A$, the marked time on $A,B,C$ therefore gives respectively bounds by multiples of $1/y,\ x/(yH),\ x/(yH)$, and $R$ gives $1/y$. Exchange $x,y$ on the other path. With $c=1$, the middle row or last row of §2 gives $H/(xy)$ using the factors on the opposite mark. For shape 1 with $c$ on $A$ the bound is $1/H$, using $\rho=x/H$ or $1-\rho=y/H$. With $c=1$ it is $1/x$. For shape 3 the corresponding bounds are $1/H$ and $1/x$.

Let $\delta=\varepsilon/L$, with $L$ the upper cutoff. The only singularities are simple poles on free paths. There is no independent simultaneous divergence. Extending a free $C$ to infinity has error bounded by a constant times
$$
 \int_{\delta/3}^{1}dx\int_{\delta/3}^{1}dy\,
    (x^{-1}+y^{-1})\frac{\delta}{H+\delta}
 \le 2\delta\log^2(3/\delta).
$$
The estimate follows by bounding $1/(H+\delta)$ by the inverse of the other variable. The cut path itself has no logarithmic pole. Its upper line bounds can affect only inverse times at most $\delta$. For a single remaining fraction the displacement between the short and contact endpoints is at most $\delta^2$. For two remaining fractions their clipped interval lengths change by at most a constant times $x$ at fixed $x$. Before the difference the bound on this region is a constant times $1/(xy)$, so both errors vanish. A free path of fractions $\zeta_i$ has actual lower inverse time $\delta\max_i\zeta_i$.

**Proper subgraphs.** A cycle contains two of the three paths. For an uncut cycle the inner Gaussian has at most one covariance. A power subtraction could only come from the two parallel spokes of shape 1 with the cut and mark outside. Its leading term at fixed outer plus momentum is obtained by setting $\rho=0$ at fixed inner times. It vanishes by the factor $\rho$, including the derivative of $F$. An inner mark supplies one further time, and the quartic has no covariance. Uncut logarithmic subtractions in the minimal prescription carry a factor $\log\varepsilon$ at fixed $L=1$ and give no log-free constant. This uses the power and log expansion of [Stage 45 §3](../stage45/GAUGE.md#3-coefficients-of-the-actual-heat-integrals). There is no logarithmic outer term on a single line. In particular shape 1 with $m=2$ has its $1/y$ cancelled by $1-\rho$. The only outer graphs left are the free two- or three-line paths. They are the one-loop dressings with the same mark assignment.

Hold the free outer fractions fixed. Let $A(\zeta)$ denote the coefficient of its inverse-time pole after the inner integration. The two-loop graph contributes
$$
 \int d\zeta\,A(\zeta)(-\log\delta-\log\max_i\zeta_i)
$$
in addition to the finite part taken with rectangular lower limits $\delta$. The dressing integrates $dS/S$, with $S$ the outer time sum, from $1/\min_i\zeta_i$ to $1/(\delta\max_i\zeta_i)$. The region where the interval is empty has vanishing contribution in the limit by polynomiality of $A(\zeta)$. Subtraction leaves
$$
 \mathrm{FP}_{x,y=0}\int dx\,dy\,(\text{density})
  -\sum_{\substack{\text{free paths}\\\text{with logarithmic face}}}
     \int d\zeta\,A(\zeta)\log\min_i\zeta_i .
$$
Here $\mathrm{FP}$ takes the constant term after removing powers of the lower cutoffs and logarithms. The sum of the short and contact expressions obeys the bound above. Each term with one pole has smooth dependence on the angular variable in either sector $x\ge y$ or $y\ge x$ after its pole is removed. Consequently the two iterated finite parts agree. The order must be common across the contact difference.

If the integral of $A(\zeta)$ over $\zeta_i\ge v$ on the unit simplex is $\sum_{\substack{j\ge0\\\mathrm{polynomial\ powers}}}a_jv^j$, its logarithmic moment is
$$
 a_0\log(1/n)+\sum_{\substack{j>0\\\mathrm{polynomial\ powers}}}\frac{a_j}{j n^j}.
$$
Indeed integrate the difference from the constant $a_0$ against $dv/v$ up to $1/n$. This is [the correction used in the evaluator](moments.py).

## 4. Independent contraction of each lower loop

[lower.py](lower.py) holds the outer four-vector $r$ arbitrary. For outer $A$ set $q=r,b=k$. The short shifts in lines 1,2 and optionally 4 are $0,p_1+p_2-r,p_1-r$. For outer $B$ set $q=k,b=p_1+p_2-k-r$. The shifts in lines 0,1,3 and optionally 4 are $0,p_1+p_2-r,p_1,p_1+p_2$. Use $T,\beta,\eta$ and the pairing $\mathcal D$ of [Stage 74](../stage74/PERIOD.md#1-the-two-lower-graphs), so the short Gaussian on $P=NF$ equals
$$
 T^{-2} e^\eta\left(P+\frac{\mathcal D_k P}{T}\right)_{k=\beta/T},
\quad
 \mathcal D_k=\partial_{k_1}\partial_{k_2}-\partial_{k_0}\partial_{k_3},
\quad
 \eta=\frac{\beta^2}{T}-
 \sum_{\substack{i\\\mathrm{short\ lines}}}\tau_i d_i^2 ,
$$
where $T$ is the short time sum and $\beta$ is the sum of shifts $d_i$ weighted by these times.

For an outer path of $n$ lines the time density is $S^{n-3}dS$. A mark on it supplies one further $S$. Thus the required number of outer pairings is $n-2+\mathbf1_{m\ \mathrm{outer}}$. For a cubic graph use $\mathcal D_kP/T$ for zero outer pairings and $\mathcal D_r(P+\eta\mathcal D_kP/T)$ for one, differentiating the inner mean as well. For a quartic use $P$ and zero pairings. All other cases vanish. Multiply by the inner mark time or the outer mark fraction as applicable.

Translate each of the $l$ free inner times by one. For a translated monomial of powers $j_i$ write $d=m-l-\sum_{\substack{i\\\mathrm{free\ inner\ times}}}j_i$ where $m$ here is the denominator power of $T$. The integral at cut time $\sigma$ is
$$
 \frac{\prod_{\substack{i\\\mathrm{free\ inner\ times}}}j_i!}{(m-1)!}
 \begin{cases}
 (d-1)!(l+\sigma)^{-d},&d>0,\\
 -\log((l+1)/l),&d=0\ \text{after the cut difference}.
 \end{cases}
$$
This follows by inserting the elementary exponential integral for $T^{-m}$. For the outer logarithmic moment the independent code partitions the simplex according to the smallest fraction $v$ and translates the others by $v$. It integrates $v^j(1-nv)^k\log v$ by differentiating the beta integral. Both the unweighted and weighted lower integrals agree in all 8,604 comparisons of [the test](check.log).
